import shutil
import subprocess
import sys

import pysam
import pytest

from conftest import _bam, HG38
from test_check import CHM13, chm13_bam, clairs, savana, severus  # noqa: F401  (fixtures)
from lrfmt.check import check
from lrfmt.cli import main
from lrfmt.convert import build_plan, render_script
from lrfmt.fixtags import fix_tags
from lrfmt.inspect_file import inspect

HAVE_TOOLS = all(shutil.which(t) for t in ("bcftools", "tabix", "samtools"))


def _script(paths, outdir, **kw):
    results = [inspect(p) for p in paths]
    findings = check(results, target=kw.get("target"))
    plan = build_plan(results, findings, str(outdir), **kw)
    return plan, render_script(plan, results, findings, ["convert"])


def test_fixtags_rewrites_type_keeps_values(tmp_path):
    src = _bam(tmp_path / "in.bam", HG38, [f"m84000_240101_000000_s1/{i}/ccs" for i in range(12)], "i",
               [], {"ID": "rg1", "SM": "S"})
    dst = tmp_path / "out.bam"
    n = fix_tags(str(src), str(dst), {"HP": "C"})
    assert n == 9  # 3 of 12 reads are unphased in the fixture
    before = [(r.query_name, r.get_tag("HP") if r.has_tag("HP") else None) for r in pysam.AlignmentFile(str(src))]
    after = list(pysam.AlignmentFile(str(dst)))
    assert [(r.query_name, r.get_tag("HP") if r.has_tag("HP") else None) for r in after] == before
    assert {r.get_tag("HP", with_value_type=True)[1] for r in after if r.has_tag("HP")} == {"C"}
    assert {r.get_tag("PS", with_value_type=True)[1] for r in after if r.has_tag("PS")} == {"i"}
    assert (tmp_path / "out.bam.bai").exists()


def test_cohort_plan(severus, savana, clairs, chm13_bam, tmp_path):
    plan, script = _script([severus, savana, clairs, chm13_bam], tmp_path / "out",
                           target="methbat", sample="SAMPLE1")
    assert "-m lrfmt.fixtags" in script and "--tag HP:C" in script
    assert script.count("bcftools reheader --samples") == 2      # severus + savana, not clairs
    assert "rename sample SAMPLE1_tumor -> SAMPLE1, bgzip, index" in script  # savana
    assert "# minda.py ensemble" in script                        # commented without --minda
    assert "set -euo pipefail" in script


def test_minda_enabled(severus, savana, tmp_path):
    _, script = _script([severus, savana], tmp_path / "out", minda="/opt/minda/minda.py")
    line = next(l for l in script.splitlines() if "minda.py ensemble" in l)
    assert line.startswith("/opt/minda/minda.py") and "savana" not in line.split("--vcfs")[1].split()[1]


def test_build_mismatch_is_not_converted(severus, tmp_path):
    hg = _bam(tmp_path / "ccs.bam", HG38, ["m84000_240101_000000_s1/1/ccs"], "C", [], {"ID": "r", "SM": "SAMPLE1_tumor"})
    plan, script = _script([hg, severus], tmp_path / "out")
    assert any("Reference builds differ" in t for t in plan.todo)
    assert "CrossMap" in script


def test_outdir_cannot_be_input_folder(savana, capsys):
    assert main(["convert", str(savana), "--outdir", str(savana.parent)]) == 2


@pytest.mark.skipif(not HAVE_TOOLS, reason="bcftools/tabix/samtools not installed")
def test_script_runs_and_check_is_clean_afterwards(severus, savana, chm13_bam, tmp_path):
    out = tmp_path / "out"
    rc = main(["convert", str(severus), str(savana), str(chm13_bam), "--outdir", str(out),
               "--target", "methbat", "--sample", "SAMPLE1"])
    assert rc == 0
    env = {"PATH": f"{sys.executable.rsplit('/', 1)[0]}:/usr/bin:/bin"}
    res = subprocess.run(["bash", str(out / "lrfmt_convert.sh")], capture_output=True, text=True, env=env)
    assert res.returncode == 0, res.stderr

    converted = [out / "severus_somatic.vcf.gz", out / "SAMPLE1.classified.somatic.vcf.gz",
                 out / "SAMPLE1_tumor.bam"]
    findings = check([inspect(p) for p in converted], target="methbat")
    bad = {(f["rule"], f["message"]) for f in findings if f["severity"] == "ERROR"}
    assert not bad
    rules = {f["rule"] for f in findings if f["severity"] == "WARN"}
    assert "storage" not in rules and "sample names" not in rules
    assert "SV encoding" in rules  # still different: that's Minda's job, not a rename
    # originals untouched
    assert inspect(savana)["storage"]["compressed"] is False
    assert inspect(chm13_bam)["tags"]["HP"]["types"] == {"i": "int32"}


def test_script_uses_absolute_paths(savana, tmp_path, monkeypatch):
    monkeypatch.chdir(savana.parent)
    _, script = _script([savana.name], "out")
    body = [l for l in script.splitlines() if l.startswith("bcftools")]
    assert body and all(f" {savana.name}" not in l for l in body)
    assert all(str(savana.parent) in l for l in body)


def test_vcf_steps_come_before_bam_copy(severus, savana, chm13_bam, tmp_path):
    _, script = _script([chm13_bam, severus, savana], tmp_path / "out", target="methbat")
    assert script.index("bcftools") < script.index("lrfmt.fixtags")


def test_fixtags_leaves_no_finished_looking_file_on_failure(tmp_path, monkeypatch):
    src = _bam(tmp_path / "in.bam", HG38, ["m84000_240101_000000_s1/1/ccs"], "i", [], {"ID": "r", "SM": "S"})
    dst = tmp_path / "out.bam"
    import lrfmt.fixtags as ft
    real = pysam.AlignmentFile

    class Boom(Exception):
        pass

    def failing(path, mode="r", **kw):
        f = real(path, mode, **kw)
        if "w" in mode:
            def write(_r):
                raise Boom()
            f.write = write
        return f
    monkeypatch.setattr(ft.pysam, "AlignmentFile", failing)
    with pytest.raises(Exception):
        fix_tags(str(src), str(dst), {"HP": "C"})
    assert not dst.exists()
