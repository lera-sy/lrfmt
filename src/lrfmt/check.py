"""`lrfmt check`: will these files work together?

Runs `inspect` on every file, then compares them. Each rule returns
findings with a severity and a suggested fix. Fixes call existing tools.
"""

from collections import defaultdict

ERROR, WARN, OK = "ERROR", "WARN", "OK"

# What downstream tools need from their input. Extend as cases come in.
TARGETS = {
    "methbat": {
        "description": "MethBat 1.1.0 pileup",
        "bam_tag_types": {"HP": {"C"}},
        "bam_tags_required": ["MM", "ML"],
    },
}


def _f(severity, rule, message, files=(), fix=None, details=()):
    return {"severity": severity, "rule": rule, "message": message,
            "files": list(files), "fix": fix, "details": list(details)}


def _short(r):
    return r["path"].rsplit("/", 1)[-1]


def _build_key(build):
    if not build:
        return None
    if "CHM13" in build:
        return "T2T-CHM13"
    if "38" in build:
        return "GRCh38"
    if "37" in build or "19" in build:
        return "GRCh37"
    return build


# ---------------------------------------------------------------- rules

def rule_build(results):
    groups = defaultdict(list)
    unknown = []
    for r in results:
        key = _build_key((r.get("reference") or {}).get("build"))
        (groups[key] if key else unknown).append(r)
    if len(groups) > 1:
        details = [f"{b}: {', '.join(_short(r) for r in rs)}" for b, rs in groups.items()]
        return [_f(ERROR, "reference build", "Files are on different reference builds.",
                   [r["path"] for rs in groups.values() for r in rs],
                   "Use inputs made on one reference. To move coordinates between builds: "
                   "CrossMap (VCF/BED/BAM) with the matching chain file.", details)]
    out = []
    if groups:
        (build, rs), = groups.items()
        out.append(_f(OK, "reference build", f"All files with contig lengths are {build}.",
                      [r["path"] for r in rs]))
    text_unknown = [r for r in unknown if r["format"] in ("BED", "AA_GRAPH", "AA_CYCLES")]
    other_unknown = [r for r in unknown if r not in text_unknown]
    if other_unknown:
        out.append(_f(WARN, "reference build",
                      "Build can't be determined for some files (no contig lengths in header).",
                      [r["path"] for r in other_unknown],
                      "Add ##contig lines: bcftools reheader --fai reference.fa.fai"))
    return out


def rule_naming(results):
    styles = defaultdict(list)
    out = []
    for r in results:
        style = (r.get("contigs") or {}).get("style")
        if not style or style == "unknown":
            continue
        if style.startswith("MIXED"):
            out.append(_f(ERROR, "contig naming", "A file mixes 'chr1' and '1' naming.", [r["path"]]))
        styles[style.split(" (")[0]].append(r)
    if len(styles) > 1:
        details = [f"{s}: {', '.join(_short(r) for r in rs)}" for s, rs in styles.items()]
        out.append(_f(ERROR, "contig naming", "Contig naming differs between files.",
                      [r["path"] for rs in styles.values() for r in rs],
                      "Rename to one style: bcftools annotate --rename-chrs map.txt (VCF), "
                      "samtools reheader (BAM), sed on column 1 (BED).", details))
    elif styles:
        (s, rs), = styles.items()
        out.append(_f(OK, "contig naming", f"All files use {s} naming.", [r["path"] for r in rs]))
    return out


def rule_contig_sets(results):
    """Contigs used by a file but missing from the alignment/reference header."""
    refs = [r for r in results if r["format"] in ("BAM", "CRAM")] or \
           [r for r in results if r["format"] in ("VCF", "BCF") and len(r.get("_contig_names", [])) >= 20]
    if not refs:
        return []
    known = set().union(*(r.get("_contig_names", []) for r in refs))
    out = []
    for r in results:
        if r in refs:
            continue
        missing = [c for c in r.get("_contig_names", []) if c not in known]
        if missing:
            out.append(_f(WARN, "contig set",
                          f"{len(missing)} contig(s) not in the reference header: {', '.join(missing[:5])}"
                          + (" ..." if len(missing) > 5 else ""), [r["path"]],
                          "Check the file was made against the same reference FASTA."))
    return out


def rule_samples(results):
    owners = defaultdict(list)
    for r in results:
        for s in r.get("samples") or []:
            owners[s].append(r)
    if len(owners) <= 1:
        return []
    details = [f"{s}: {', '.join(_short(r) for r in rs)}" for s, rs in owners.items()]
    no_sm = [r for r in results if r["format"] in ("BAM", "CRAM") and not r.get("samples")]
    msg = "Sample names differ between files; tools that match samples by name will not pair them."
    if no_sm:
        details.append("no SM in @RG: " + ", ".join(_short(r) for r in no_sm))
    return [_f(WARN, "sample names", msg, [r["path"] for rs in owners.values() for r in rs],
               "Rename VCF samples: bcftools reheader --samples names.txt", details)]


def _sv_profile(r):
    sv = r.get("sv_encoding") or {}
    by_type = sv.get("alt_style_by_svtype", {})

    def main_style(t):
        styles = by_type.get(t)
        return max(styles, key=styles.get) if styles else None

    return {
        "deletions": ("DEL records, " + main_style("DEL")) if "DEL" in by_type
                     else "breakend pairs only" if "BND" in by_type else "none",
        "insertions": main_style("INS") or "none",
        "breakend mate field": ", ".join(sv.get("breakend_mate_field") or {}) or
                               ("none" if "BND" in by_type else "n/a"),
        "deletion SVLEN sign": ", ".join(sv.get("deletion_svlen_sign") or {}) or "n/a",
    }


def rule_sv_encoding(results):
    svs = [r for r in results if r.get("sv_encoding")]
    out = []
    for r in svs:
        if "MATE_ID" in ((r["sv_encoding"].get("breakend_mate_field")) or {}):
            out.append(_f(WARN, "SV encoding",
                          "Breakends are linked with MATE_ID; spec-following tools expect MATEID.",
                          [r["path"]], "Minda reads this caller's format; for other tools rename the "
                          "INFO key (bcftools annotate --rename-annots)."))
    if len(svs) < 2:
        return out
    profiles = {r["path"]: _sv_profile(r) for r in svs}
    differing = [k for k in next(iter(profiles.values()))
                 if len({p[k] for p in profiles.values()} - {"n/a"}) > 1]
    if differing:
        details = [f"{k}: " + "; ".join(f"{p[k]} ({_short({'path': f})})" for f, p in profiles.items())
                   for k in differing]
        vcfs = " ".join(r["path"] for r in svs)
        out.append(_f(WARN, "SV encoding",
                      "SV VCFs write the same event types differently; counts, overlaps and "
                      "merges by SVTYPE will be wrong without normalising.",
                      list(profiles), f"Normalise and compare with Minda: minda.py ensemble --vcfs {vcfs} "
                      "--out_dir minda_out", details))
    else:
        out.append(_f(OK, "SV encoding", "SV VCFs use the same encoding.", list(profiles)))
    return out


def rule_storage(results):
    out = []
    for r in results:
        st = r.get("storage") or {}
        if r["format"] in ("VCF", "BCF") and not st.get("compressed"):
            out.append(_f(WARN, "storage", "Plain-text VCF: can't be indexed or region-queried.",
                          [r["path"]], f"bgzip {_short(r)} && tabix -p vcf {_short(r)}.gz"))
        elif r["format"] in ("VCF", "BCF", "BAM", "CRAM") and not st.get("indexed"):
            fix = f"samtools index {_short(r)}" if r["format"] in ("BAM", "CRAM") \
                else f"tabix -p vcf {_short(r)}"
            out.append(_f(WARN, "storage", "No index found next to the file.", [r["path"]], fix))
    return out


def rule_target(results, target):
    spec = TARGETS[target]
    out = []
    for r in results:
        if r["format"] not in ("BAM", "CRAM"):
            continue
        tags = r.get("tags") or {}
        for tag, allowed in spec.get("bam_tag_types", {}).items():
            if tag in tags and not set(tags[tag]["types"]) <= allowed:
                have = ", ".join(f"'{t}' ({d})" for t, d in tags[tag]["types"].items())
                want = ", ".join(f"'{t}'" for t in sorted(allowed))
                out.append(_f(ERROR, f"target {target}",
                              f"{tag} tag stored as {have}; {spec['description']} needs {want}.",
                              [r["path"]], f"Rewrite the tag type: lrfmt convert --target {target}"))
        for tag in spec.get("bam_tags_required", []):
            if tag not in tags:
                out.append(_f(ERROR, f"target {target}",
                              f"{tag} tag missing in sampled reads; {spec['description']} needs it.",
                              [r["path"]]))
    if not out and any(r["format"] in ("BAM", "CRAM") for r in results):
        out.append(_f(OK, f"target {target}", f"BAM tags fit {spec['description']}."))
    return out


RULES = [rule_build, rule_naming, rule_contig_sets, rule_samples, rule_sv_encoding, rule_storage]


def check(results, target=None):
    readable = [r for r in results if r["format"] != "UNKNOWN"]
    findings = [_f(ERROR, "unreadable", "; ".join(r.get("notes", [])), [r["path"]])
                for r in results if r["format"] == "UNKNOWN"]
    for rule in RULES:
        findings.extend(rule(readable))
    if target:
        findings.extend(rule_target(readable, target))
    order = {ERROR: 0, WARN: 1, OK: 2}
    return sorted(findings, key=lambda f: order[f["severity"]])
