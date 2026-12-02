"""Command-line entry point: `lrfmt inspect FILE [FILE ...]`."""

import argparse
import json
import sys

from . import __version__
from .check import TARGETS, check
from .convert import build_plan, render_script
from .inspect_file import inspect

MARK = {"ERROR": "✗ ERROR", "WARN": "! WARN ", "OK": "✓ OK   "}


def _public(r):
    return {k: v for k, v in r.items() if not k.startswith("_")}


def _render_findings(findings):
    out = []
    for f in findings:
        files = ", ".join(p.rsplit("/", 1)[-1] for p in f["files"][:4])
        if len(f["files"]) > 4:
            files += f" +{len(f['files']) - 4} more"
        out.append(f"{MARK[f['severity']]}  [{f['rule']}] {f['message']}")
        if f["severity"] != "OK" or not f["details"]:
            if files and f["severity"] != "OK":
                out.append(f"           files: {files}")
        for d in f["details"]:
            out.append(f"           - {d}")
        if f.get("fix"):
            out.append(f"           fix: {f['fix']}")
    n = {s: sum(f["severity"] == s for f in findings) for s in ("ERROR", "WARN", "OK")}
    out.append(f"\n{n['ERROR']} error(s), {n['WARN']} warning(s), {n['OK']} ok")
    return "\n".join(out)


def _inspect_all(files, n, reference):
    results = []
    for f in files:
        try:
            results.append(inspect(f, n=n, reference=reference))
        except Exception as e:  # keep going over the other files
            results.append({"path": f, "format": "UNKNOWN", "notes": [f"could not read: {e}"]})
    return results


def _render(r):
    out = [f"== {r['path']}", f"  format:     {r['format']}"]
    if r["format"] == "UNKNOWN":
        out += [f"  ! {n}" for n in r.get("notes", [])]
        return "\n".join(out)

    ref = r.get("reference") or {}
    out.append(f"  reference:  {ref.get('build') or 'unknown'}  ({ref.get('evidence')})")
    if ref.get("mito"):
        out.append(f"  mito:       {ref['mito']}")
    if r.get("reference_line"):
        out.append(f"  ##reference: {r['reference_line']}")
    c = r.get("contigs") or {}
    other = ", ".join(f"{v} {k}" for k, v in c.get("other_contigs", {}).items())
    out.append(f"  contigs:    {c.get('style')}, {c.get('n_contigs')} total"
               + (f" ({other})" if other else "")
               + (f": {', '.join(c['names'])}" if c.get("names") else ""))
    st = r.get("storage")
    if st and r["format"] in ("VCF", "BCF", "BAM", "CRAM"):
        out.append(f"  storage:    {'compressed' if st['compressed'] else 'plain text'}, "
                   f"{'indexed' if st['indexed'] else 'NO INDEX'}")

    if r.get("samples") is not None:
        out.append(f"  samples:    {', '.join(r['samples']) or '(none in header)'}")
    if r.get("caller"):
        for k, v in r["caller"].items():
            v = str(v)
            out.append(f"  {k + ':':<11} {v if len(v) <= 100 else v[:97] + '...'}")
    if r.get("programs"):
        progs = ", ".join(f"{p['name'] or p['id']} {p['version'] or ''}".strip()
                          for p in r["programs"])
        out.append(f"  programs:   {progs}")
    if r.get("platform_from_read_names"):
        out.append(f"  read names: {r['platform_from_read_names']}")

    if r.get("tags"):
        out.append(f"  tags (first {r['tags_sampled_reads']} primary reads):")
        for tag, t in r["tags"].items():
            types = ", ".join(f"{k}={v}" for k, v in t["types"].items())
            out.append(f"    {tag}  {types:<22} in {t['in_reads']}")

    sv = r.get("sv_encoding")
    if r["format"] in ("VCF", "BCF") and not sv:
        out.append("  SV encoding: no structural variants (small-variant VCF)")
    if sv:
        out.append(f"  SV encoding (first {sv['records_scanned']} records):")
        out.append(f"    SVTYPE:   {sv['svtypes']}")
        out.append(f"    ALT:      {sv['alt_style']}")
        out.append(f"    END:      {sv['end_in_info']} records")
        if sv.get("deletion_svlen_sign"):
            out.append(f"    DEL SVLEN sign: {sv['deletion_svlen_sign']}")
        out.extend(f"    ! {n}" for n in sv.get("notes", []))

    out.extend(f"  ! {n}" for n in r.get("notes", []))
    return "\n".join(out)


def main(argv=None):
    p = argparse.ArgumentParser(prog="lrfmt", description=__doc__)
    p.add_argument("--version", action="version", version=f"lrfmt {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    pi = sub.add_parser("inspect", help="identify files and summarise their headers")
    pi.add_argument("files", nargs="+")
    pi.add_argument("-n", type=int, default=1000,
                    help="reads/records to sample for tag types and SV encoding (default 1000)")
    pi.add_argument("--reference", help="FASTA, needed only for CRAM")
    pi.add_argument("--json", action="store_true", help="machine-readable output")

    pc = sub.add_parser("check", help="check that files will work together")
    pc.add_argument("files", nargs="+")
    pc.add_argument("--target", choices=sorted(TARGETS),
                    help="also check what this downstream tool requires")
    pc.add_argument("-n", type=int, default=1000)
    pc.add_argument("--reference", help="FASTA, needed only for CRAM")
    pc.add_argument("--json", action="store_true")

    pv = sub.add_parser("convert", help="write a script that fixes what `check` finds")
    pv.add_argument("files", nargs="+")
    pv.add_argument("--outdir", required=True, help="where converted files go (never next to the originals)")
    pv.add_argument("--target", choices=sorted(TARGETS))
    pv.add_argument("--chr-style", choices=["ucsc", "ensembl"],
                    help="contig naming to convert to (default: the most common among the inputs)")
    pv.add_argument("--sample", help="sample name to give the VCFs (default: the BAM's SM)")
    pv.add_argument("--minda", help="path to minda.py; enables the SV normalisation step")
    pv.add_argument("--run", action="store_true", help="run the script after writing it")
    pv.add_argument("-n", type=int, default=1000)
    pv.add_argument("--reference", help="FASTA, needed only for CRAM")

    argv = list(sys.argv[1:] if argv is None else argv)
    a = p.parse_args(argv)
    results = _inspect_all(a.files, a.n, a.reference)

    if a.cmd == "convert":
        return _convert(a, results, argv)

    if a.cmd == "check":
        findings = check(results, target=a.target)
        if a.json:
            json.dump(findings, sys.stdout, indent=2)
            print()
        else:
            print(_render_findings(findings))
        return 1 if any(f["severity"] == "ERROR" for f in findings) else 0

    if a.json:
        pub = [_public(r) for r in results]
        json.dump(pub if len(pub) > 1 else pub[0], sys.stdout, indent=2, default=str)
        print()
    else:
        print("\n\n".join(_render(r) for r in results))
    return 0


def _convert(a, results, argv):
    import os
    import subprocess

    findings = check(results, target=a.target)
    outdir = os.path.abspath(a.outdir)
    srcdirs = {os.path.dirname(os.path.abspath(r["path"])) for r in results}
    if outdir in srcdirs:
        print("lrfmt convert: --outdir must not be a folder that holds the input files.", file=sys.stderr)
        return 2
    plan = build_plan(results, findings, outdir, target=a.target, chr_style=a.chr_style,
                      sample=a.sample, minda=a.minda)
    os.makedirs(outdir, exist_ok=True)
    script = os.path.join(outdir, "lrfmt_convert.sh")
    with open(script, "w") as fh:
        fh.write(render_script(plan, results, findings, argv))
    os.chmod(script, 0o755)

    steps = [l[3:] for l in plan.lines if l.startswith("\n# ")]
    print(f"Wrote {script}")
    print(f"  {len(steps)} step(s):")
    for st in steps:
        print(f"    - {st}")
    for t in plan.todo:
        print(f"  ! not automatic: {t}")
    if a.run:
        print("Running it now ...")
        return subprocess.call(["bash", script])
    print(f"Review it, then run:  bash {script}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
