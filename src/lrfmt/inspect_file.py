"""`lrfmt inspect`: identify a file and summarise its header.

Privacy rule: only headers are reported. Where records must be read
(BAM tag types, VCF SV encoding), only aggregated counts leave this
module - never read names, positions, genotypes or sequences.
"""

import gzip
import pathlib
import re
from collections import Counter, defaultdict

import pysam

pysam.set_verbosity(0)  # keep htslib warnings out of the report

from .references import infer_build, naming_style

TAG_TYPES = {
    "A": "char", "c": "int8", "C": "uint8", "s": "int16", "S": "uint16",
    "i": "int32", "I": "uint32", "f": "float", "d": "double",
    "Z": "string", "H": "hex", "B": "array",
}
ONT_NAME = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$")
PACBIO_NAME = re.compile(r"^m\d+[a-z]?_\d{6}_\d{6}(_s\d+)?/\d+/(ccs|\d+_\d+)")


# ---------------------------------------------------------------- detection

def _head(path, n=4096):
    with open(path, "rb") as fh:
        raw = fh.read(n)
    if raw[:2] == b"\x1f\x8b":  # gzip / BGZF
        try:
            with gzip.open(path, "rb") as fh:
                return fh.read(n), True
        except OSError:
            return b"", True
    return raw, False


def detect(path):
    """Return a short format label based on content, not the file extension."""
    head, compressed = _head(path)
    if head.startswith(b"BAM\x01"):
        return "BAM"
    if head.startswith(b"CRAM"):
        return "CRAM"
    if head.startswith(b"BCF\x02"):
        return "BCF"
    if head.startswith(b"##fileformat=VCF"):
        return "VCF"
    text = head.decode("utf-8", errors="replace")
    if "SequenceEdge" in text or "BreakpointEdge" in text:
        return "AA_GRAPH"  # AmpliconArchitect/CoRAL breakpoint graph
    if re.search(r"^Interval\t", text, re.M) and "Cycle=" in text:
        return "AA_CYCLES"  # AmpliconArchitect/CoRAL cycles file
    if re.search(r"^Interval\t", text, re.M):
        return "AA_CYCLES"
    if _looks_like_bed(text):
        return "BED"
    return "UNKNOWN"


def _looks_like_bed(text):
    rows = [l for l in text.splitlines()[:-1]
            if l and not l.startswith(("#", "track", "browser"))]
    if not rows:
        return False
    for l in rows[:20]:
        f = l.split("\t")
        if len(f) < 3 or not (f[1].isdigit() and f[2].isdigit()):
            return False
    return True


# ---------------------------------------------------------------- BAM / CRAM

def inspect_alignment(path, n_reads=1000, reference=None):
    mode = "rc" if detect(path) == "CRAM" else "rb"
    with pysam.AlignmentFile(path, mode, reference_filename=reference,
                             check_sq=False) as af:
        hdr = af.header.to_dict()
        contigs = {sq["SN"]: sq.get("LN") for sq in hdr.get("SQ", [])}

        read_groups = [
            {k: rg[k] for k in ("ID", "SM", "PL", "PM", "DS") if k in rg}
            for rg in hdr.get("RG", [])
        ]
        programs = [
            {"id": pg.get("ID"), "name": pg.get("PN"), "version": pg.get("VN")}
            for pg in hdr.get("PG", [])
        ]

        tag_types = defaultdict(Counter)
        tag_reads = Counter()
        platforms = Counter()
        seen = 0
        for read in af.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            seen += 1
            name = read.query_name or ""
            platforms["ONT" if ONT_NAME.match(name)
                      else "PacBio" if PACBIO_NAME.match(name) else "other"] += 1
            for tag, _, vtype in read.get_tags(with_value_type=True):
                tag_types[tag][vtype] += 1
                tag_reads[tag] += 1
            if seen >= n_reads:
                break

    tags = {
        tag: {
            "types": {t: TAG_TYPES.get(t, t) for t in sorted(types)},
            "in_reads": f"{tag_reads[tag]}/{seen}",
        }
        for tag, types in sorted(tag_types.items())
    }
    return {
        "format": "CRAM" if mode == "rc" else "BAM",
        "sort_order": hdr.get("HD", {}).get("SO"),
        "reference": infer_build(contigs),
        "contigs": naming_style(contigs),
        "_contig_names": list(contigs),
        "samples": sorted({rg["SM"] for rg in read_groups if "SM" in rg}),
        "read_groups": read_groups,
        "platform_from_read_names": dict(platforms),
        "programs": programs,
        "tags_sampled_reads": seen,
        "tags": tags,
        "notes": _tag_notes(tags) + ([] if any("SM" in rg for rg in read_groups) else
                  ["No SM (sample name) in @RG: the sample can't be matched to its VCFs by name."]),
    }


def _tag_notes(tags):
    notes = []
    hp = tags.get("HP")
    if hp and set(hp["types"]) != {"C"}:
        kinds = ", ".join(f"'{t}' ({d})" for t, d in hp["types"].items())
        notes.append(
            f"HP is stored as {kinds}. samtools shows every integer as HP:i, "
            "but some tools (e.g. MethBat 1.1.0) only accept 'C' (uint8)."
        )
    if "MM" in tags and "ML" not in tags:
        notes.append("MM present without ML: base-modification probabilities missing.")
    if "Mm" in tags or "Ml" in tags:
        notes.append("Old-style Mm/Ml modification tags; newer tools expect MM/ML.")
    return notes


# ---------------------------------------------------------------- VCF / BCF

SOURCE_KEYS = re.compile(r"(source|version|command|cmdline|program)", re.I)


def inspect_vcf(path, n_records=1000):
    with pysam.VariantFile(path) as vf:
        hdr = vf.header
        contigs = {name: c.length for name, c in hdr.contigs.items()}
        meta = defaultdict(list)
        for rec in hdr.records:
            if rec.type == "GENERIC" and rec.key and rec.key != "fileformat":
                meta[rec.key].append(rec.value)

        info_ids = set(hdr.info.keys())
        sv = _scan_sv(vf, n_records)

    if not contigs and sv["chroms_seen"]:
        contig_note = "no ##contig lines; naming taken from records, build unknown"
        contigs_for_style = sv["chroms_seen"]
    else:
        contig_note = None
        contigs_for_style = contigs

    callers = {k: v[0] if len(v) == 1 else v for k, v in meta.items()
               if SOURCE_KEYS.search(k)}
    reference = {k: v[0] for k, v in meta.items() if k.lower() in ("reference", "ref", "assembly")}

    build = infer_build(contigs)
    notes = []
    if contig_note:
        notes.append(contig_note)
    if reference and build["build"]:
        ref_text = " ".join(reference.values()).lower()
        named = ("38" in ref_text, "19" in ref_text or "37" in ref_text)
        if (named[0] and "38" not in build["build"]) or (named[1] and "38" in build["build"]):
            notes.append(f"##reference says {list(reference.values())[0]!r} but contig "
                         f"lengths say {build['build']}")
    notes.extend(sv.pop("notes"))

    return {
        "format": "VCF",
        "vcf_version": hdr.version,
        "caller": callers or None,
        "reference_line": reference or None,
        "reference": build,
        "contigs": naming_style(contigs_for_style),
        "_contig_names": list(contigs_for_style),
        "samples": list(hdr.samples),
        "sv_info_fields": sorted(info_ids & {"SVTYPE", "SVLEN", "END", "CHR2", "MATEID",
                                             "STRANDS", "CIPOS", "CIEND", "PRECISE", "IMPRECISE"}),
        "sv_encoding": sv if _has_svs(sv) else None,
        "notes": notes,
    }


def _has_svs(sv):
    named = set(sv["svtypes"]) - {"none"}
    shaped = sv["alt_style"].get("symbolic <...>") or sv["alt_style"].get("breakend [ ]")
    return bool(named or shaped)


def _scan_sv(vf, n):
    svtypes = Counter()
    alt_style = Counter()
    style_by_type = defaultdict(Counter)
    del_svlen_sign = Counter()
    end_present = 0
    bnd_with_mate = bnd_total = 0
    mate_keys = Counter()
    chroms = []
    seen = 0
    for rec in vf.fetch() if vf.index else vf:
        seen += 1
        if rec.chrom not in chroms:
            chroms.append(rec.chrom)
        info = rec.info
        svtype = info.get("SVTYPE") if "SVTYPE" in info else None
        if isinstance(svtype, tuple):
            svtype = svtype[0]
        svtypes[svtype or "none"] += 1
        alt = (rec.alts or ("",))[0] or ""
        if alt.startswith("<"):
            style = "symbolic <...>"
        elif "[" in alt or "]" in alt:
            style = "breakend [ ]"
        elif len(alt) >= 50 or len(rec.ref or "") >= 50:
            style = "sequence-resolved"
        else:
            style = "short/other"
        alt_style[style] += 1
        style_by_type[svtype or "none"][style] += 1
        if style == "breakend [ ]":
            bnd_total += 1
            key = "MATEID" if "MATEID" in info else "MATE_ID" if "MATE_ID" in info else None
            bnd_with_mate += key is not None
            if key:
                mate_keys[key] += 1
        # pysam moves INFO/END into rec.stop and hides it from rec.info,
        # so an END is present when stop differs from POS + len(REF).
        if rec.stop != rec.start + len(rec.ref or "N"):
            end_present += 1
        if svtype == "DEL" and "SVLEN" in info:
            v = info["SVLEN"]
            v = v[0] if isinstance(v, tuple) else v
            del_svlen_sign["negative" if v < 0 else "positive"] += 1
        if seen >= n:
            break

    notes = []
    if len(del_svlen_sign) > 1:
        notes.append("Deletions use both negative and positive SVLEN in the same file.")
    if svtypes.get("INV") and alt_style.get("breakend [ ]"):
        notes.append("Inversions appear as INV records and as breakends: check how the caller writes them.")
    if mate_keys.get("MATE_ID"):
        notes.append("Breakend mates are linked with MATE_ID (non-standard); the VCF spec and most "
                     "SV tools (merging, benchmarking) expect MATEID, so mates won't be paired.")
    if bnd_total and bnd_with_mate < bnd_total:
        notes.append(f"{bnd_total - bnd_with_mate}/{bnd_total} breakends have no MATEID.")
    return {
        "records_scanned": seen,
        "svtypes": dict(svtypes),
        "alt_style": dict(alt_style),
        "alt_style_by_svtype": {k: dict(v) for k, v in style_by_type.items()},
        "end_in_info": f"{end_present}/{seen}",
        "deletion_svlen_sign": dict(del_svlen_sign) or None,
        "breakend_mate_field": dict(mate_keys) or None,
        "chroms_seen": chroms,
        "notes": notes,
    }


# ---------------------------------------------------------------- text formats

def inspect_text(path, fmt):
    chroms = Counter()
    opener = gzip.open if _head(path)[1] else open
    with opener(path, "rt") as fh:
        for line in fh:
            if fmt == "BED":
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                chroms[line.split("\t", 1)[0]] += 1
            elif fmt == "AA_CYCLES" and line.startswith("Interval\t"):
                chroms[line.split("\t")[2]] += 1
            elif fmt == "AA_GRAPH" and line.startswith(("sequence", "discordant", "concordant", "source")):
                for m in re.finditer(r"([A-Za-z0-9_.]+):\d+[-+]", line):
                    chroms[m.group(1)] += 1
    return {
        "format": fmt,
        "contigs": naming_style(chroms),
        "_contig_names": list(chroms),
        "reference": {"build": None,
                      "evidence": "text format carries no contig lengths; pair it with its BAM/VCF in `check`",
                      "mito": None},
        "notes": [],
    }


# ---------------------------------------------------------------- entry point

def inspect(path, n=1000, reference=None):
    fmt = detect(path)
    if fmt in ("BAM", "CRAM"):
        out = inspect_alignment(path, n_reads=n, reference=reference)
    elif fmt in ("VCF", "BCF"):
        out = inspect_vcf(path, n_records=n)
        out["format"] = fmt
    elif fmt in ("BED", "AA_GRAPH", "AA_CYCLES"):
        out = inspect_text(path, fmt)
    else:
        out = {"format": "UNKNOWN", "notes": ["format not recognised from content"]}
    out["path"] = str(path)
    if fmt != "UNKNOWN":
        out["storage"] = _storage(path, fmt)
        names = out.get("_contig_names") or []
        if 0 < len(names) <= 6:
            out["contigs"]["names"] = names
    return out


def _storage(path, fmt):
    """Compression and index presence: many tools refuse unindexed input."""
    p = str(path)
    compressed = _head(path)[1] or fmt in ("BAM", "CRAM", "BCF")
    if fmt in ("BAM", "CRAM"):
        candidates = [p + ".bai", p + ".csi", p + ".crai", p[:-4] + ".bai"]
    elif fmt in ("VCF", "BCF"):
        candidates = [p + ".tbi", p + ".csi"]
    else:
        candidates = [p + ".tbi", p + ".csi"] if compressed else []
    indexed = any(pathlib.Path(c).exists() for c in candidates)
    return {"compressed": compressed, "indexed": indexed}
