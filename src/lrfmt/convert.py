"""`lrfmt convert`: turn `check` findings into a reviewable shell script.

Fixes call existing tools (bcftools, bgzip/tabix, samtools, Minda,
CrossMap); only the BAM tag-type rewrite is lrfmt's own. Originals are
never modified: every output goes to --outdir.
"""

import datetime
import shlex
import sys
from collections import Counter

from . import __version__
from .check import TARGETS, _build_key

q = shlex.quote

PRIMARY = [str(i) for i in range(1, 23)] + ["X", "Y"]


def _rename_map(to_style):
    """Primary contigs only; alt/unplaced names differ between builds and are left alone."""
    if to_style == "ensembl":
        pairs = [(f"chr{c}", c) for c in PRIMARY] + [("chrM", "MT")]
    else:
        pairs = [(c, f"chr{c}") for c in PRIMARY] + [("MT", "chrM")]
    return "\n".join(f"{a}\t{b}" for a, b in pairs) + "\n"


def _style_of(r):
    s = ((r.get("contigs") or {}).get("style") or "")
    return "ucsc" if s.startswith("UCSC") else "ensembl" if s.startswith("Ensembl") else None


def _stem(path):
    name = path.rsplit("/", 1)[-1]
    for ext in (".vcf.gz", ".vcf.bgz", ".vcf", ".bcf", ".bam", ".cram", ".bed.gz", ".bed", ".txt"):
        if name.endswith(ext):
            return name[: -len(ext)], ext
    return name, ""


class Plan:
    def __init__(self, outdir):
        self.outdir = outdir
        self.lines = []
        self.todo = []
        self.outputs = {}
        self._stems = {}

    def out(self, r, suffix):
        """Output path for an input file; one stable stem per input, unique across inputs."""
        path = r["path"]
        if path not in self._stems:
            stem, _ = _stem(path)
            parent = path.rsplit("/", 2)[-2] if path.count("/") else ""
            if stem in self._stems.values() and parent:
                stem = f"{parent}.{stem}"
            self._stems[path] = stem
        return f"{self.outdir}/{self._stems[path]}{suffix}"

    def add(self, comment, *cmds):
        self.lines.append(f"\n# {comment}")
        self.lines.extend(cmds)


def build_plan(results, findings, outdir, target=None, chr_style=None, sample=None, minda=None):
    import os
    # The script may run elsewhere (e.g. a Slurm job), so every input path must be absolute.
    results = [dict(r, path=os.path.abspath(r["path"])) for r in results]
    plan = Plan(os.path.abspath(outdir))
    outdir = plan.outdir
    rules = {f["rule"] for f in findings if f["severity"] != "OK"}

    # naming target: explicit, else the majority style among the inputs
    styles = Counter(s for s in (_style_of(r) for r in results) if s)
    rename_to = chr_style or (styles.most_common(1)[0][0] if len(styles) > 1 else None)
    if rename_to:
        plan.add(f"contig rename map (primary contigs -> {rename_to})",
                 f"cat > {q(outdir + '/chr_rename.map')} << 'EOF'\n{_rename_map(rename_to)}EOF")

    # sample target: explicit, else the single SM shared by the BAMs
    bam_sm = {s for r in results if r["format"] in ("BAM", "CRAM") for s in r.get("samples") or []}
    sample_to = sample or (next(iter(bam_sm)) if len(bam_sm) == 1 else None)
    if "sample names" in rules and not sample_to:
        plan.todo.append("Sample names differ but there is no single BAM SM to match; "
                         "rerun with --sample NAME.")

    # quick fixes (VCF, BED) before slow BAM copies, so a failed copy doesn't block them
    results = sorted(results, key=lambda r: r["format"] in ("BAM", "CRAM"))
    for r in results:
        fmt, path = r["format"], r["path"]
        st = r.get("storage") or {}
        if fmt in ("VCF", "BCF"):
            _plan_vcf(plan, r, st, rename_to, sample_to)
        elif fmt in ("BAM", "CRAM"):
            _plan_bam(plan, r, st, target, rename_to)
        elif fmt == "BED" and rename_to and _style_of(r) not in (None, rename_to):
            dst = plan.out(r, ".bed")
            plan.add(f"{path}: rename contigs",
                     f"awk -v OFS='\\t' 'NR==FNR{{m[$1]=$2;next}} ($1 in m){{$1=m[$1]}} 1' "
                     f"{q(outdir + '/chr_rename.map')} {q(path)} > {q(dst)}")
            plan.outputs[path] = dst
        elif fmt in ("AA_GRAPH", "AA_CYCLES") and rename_to and _style_of(r) not in (None, rename_to):
            plan.todo.append(f"{path}: CoRAL/AA files use other naming; rerun CoRAL on renamed inputs "
                             "rather than editing graph/cycles files.")

    if "SV encoding" in rules:
        svs = [plan.outputs.get(r["path"], r["path"]) for r in results if r.get("sv_encoding")]
        if len(svs) > 1:
            cmd = (f"{minda or 'minda.py'} ensemble --vcfs {' '.join(q(s) for s in svs)} "
                   f"--min_support 2 --out_dir {q(outdir + '/minda')}")
            plan.add("SV callers encode events differently: normalise and build an ensemble with Minda"
                     + ("" if minda else " (pass --minda /path/to/minda.py to enable)"),
                     cmd if minda else "# " + cmd)

    if "reference build" in {f["rule"] for f in findings if f["severity"] == "ERROR"}:
        plan.todo.append("Reference builds differ. Converting means lifting coordinates over (CrossMap "
                         "with a chain file) or, better, rerunning on one reference. Not done "
                         "automatically.")
    return plan


def _plan_vcf(plan, r, st, rename_to, sample_to):
    path = r["path"]
    cur, steps, temps, did = path, [], [], []
    samples = r.get("samples") or []
    if sample_to and len(samples) == 1 and samples[0] != sample_to:
        names, tmp = plan.out(r, ".samples.txt"), plan.out(r, ".tmp_reheader.vcf")
        steps += [f"echo {q(sample_to)} > {q(names)}",
                  f"bcftools reheader --samples {q(names)} -o {q(tmp)} {q(cur)}"]
        cur = tmp
        temps += [names, tmp]
        did.append(f"rename sample {samples[0]} -> {sample_to}")
    elif sample_to and len(samples) > 1:
        plan.todo.append(f"{path}: multi-sample VCF; rename samples by hand.")
    if rename_to and _style_of(r) not in (None, rename_to):
        tmp = plan.out(r, ".tmp_renamed.vcf")
        steps.append(f"bcftools annotate --rename-chrs {q(plan.outdir + '/chr_rename.map')} "
                     f"-o {q(tmp)} {q(cur)}")
        cur = tmp
        temps.append(tmp)
        did.append(f"rename contigs -> {rename_to}")

    final = plan.out(r, ".vcf.gz")
    if steps or not st.get("compressed"):
        if not st.get("compressed"):
            did.append("bgzip")
        steps += [f"bcftools view -Oz -o {q(final)} {q(cur)}",  # compresses whatever came before
                  f"tabix -f -p vcf {q(final)}"]
        if temps:
            steps.append("rm -f " + " ".join(q(t) for t in temps))
        plan.add(f"{path}: " + ", ".join(did + ["index"]), *steps)
        plan.outputs[path] = final
    elif not st.get("indexed"):
        plan.add(f"{path}: index (via a link, so nothing is written next to the original)",
                 f"ln -sf {q(_abs(path))} {q(final)}",
                 f"tabix -f -p vcf {q(final)}")
        plan.outputs[path] = final


def _plan_bam(plan, r, st, target, rename_to):
    path = r["path"]
    if rename_to and _style_of(r) not in (None, rename_to):
        plan.todo.append(f"{path}: BAM contig names differ; renaming a BAM header safely needs the "
                         "matching reference FASTA. Prefer renaming the VCF/BED side.")
    fixes = {}
    if target:
        tags = r.get("tags") or {}
        for tag, allowed in TARGETS[target].get("bam_tag_types", {}).items():
            if tag in tags and not set(tags[tag]["types"]) <= allowed:
                fixes[tag] = sorted(allowed)[0]
    final = plan.out(r, ".bam")
    if fixes:
        tag_args = " ".join(f"--tag {t}:{v}" for t, v in fixes.items())
        plan.add(f"{path}: rewrite tag types for {target} ({', '.join(fixes)}); writes a full copy "
                 f"(about the size of the original; check free space first)",
                 f"{q(sys.executable)} -m lrfmt.fixtags {q(path)} {q(final)} {tag_args} --threads 8")
        plan.outputs[path] = final
    elif not st.get("indexed"):
        plan.add(f"{path}: index (via a link)",
                 f"ln -sf {q(_abs(path))} {q(final)}",
                 f"samtools index {q(final)}")
        plan.outputs[path] = final


def _abs(p):
    import os
    return os.path.abspath(p)


def render_script(plan, results, findings, argv):
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    head = [
        "#!/usr/bin/env bash",
        f"# Generated by lrfmt {__version__} on {now}",
        f"# Command: lrfmt {' '.join(argv)}",
        "# Review before running. Originals are never modified; all outputs go to the folder below.",
        "#",
        "# Findings from lrfmt check (see the steps below for what is fixed):",
    ]
    head += [f"#   [{f['severity']}] {f['rule']}: {f['message']}" for f in findings if f["severity"] != "OK"]
    head += ["", "set -euo pipefail", f"OUT={q(plan.outdir)}", 'mkdir -p "$OUT"']
    body = plan.lines or ["\n# Nothing to convert."]
    tail = []
    if plan.todo:
        tail = ["\n# Not handled automatically:"] + [f"#   - {t}" for t in plan.todo]
    tail.append('\necho "lrfmt convert: done. Outputs in $OUT"')
    return "\n".join(head + body + tail) + "\n"
