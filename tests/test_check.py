"""check() on synthetic files shaped like a T2T-CHM13 tumour sample and a GRCh38 test sample."""

import pysam
import pytest

from conftest import HG38, _bam
from lrfmt.check import check
from lrfmt.cli import main
from lrfmt.inspect_file import inspect

CHM13 = {"chr1": 248387328, "chr2": 242696752, "chrX": 154259566, "chrY": 62460029, "chrM": 16569}
CONTIGS = "".join(f"##contig=<ID={n},length={L}>\n" for n, L in CHM13.items())
INFO = "".join(f'##INFO=<ID={i},Number=1,Type={t},Description="x">\n' for i, t in
               [("SVTYPE", "String"), ("SVLEN", "Integer"), ("END", "Integer"),
                ("MATE_ID", "String"), ("MATEID", "String")])


def _vcf(path, header, sample, records, gz=False):
    text = ("##fileformat=VCFv4.2\n" + header + CONTIGS + INFO +
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n" +
            "".join(r + "\tGT\t0/1\n" for r in records))
    path.write_text(text)
    if gz:
        pysam.tabix_index(str(path), preset="vcf", force=True)
        return path.with_name(path.name + ".gz")
    return path


@pytest.fixture
def severus(tmp_path):
    ins = "A" * 80
    return _vcf(tmp_path / "severus_somatic.vcf", "##source=Severus_v1.7\n", "SAMPLE1_tumor", [
        "chr1\t1000\ts1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=500;END=1500",
        f"chr1\t3000\ts2\tA\t{ins}\t.\tPASS\tSVTYPE=INS;SVLEN=79",
        "chr1\t5000\ts3\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;SVLEN=800;END=5800",
        "chr1\t9000\ts4_1\tN\tN[chr2:3000[\t.\tPASS\tSVTYPE=BND;MATE_ID=s4_2",
        "chr2\t3000\ts4_2\tN\t]chr1:9000]N\t.\tPASS\tSVTYPE=BND;MATE_ID=s4_1",
    ], gz=True)


@pytest.fixture
def savana(tmp_path):
    return _vcf(tmp_path / "SAMPLE1.classified.somatic.vcf",
                "##source=SAVANAv1.3.8\n##reference=chm13v2.0_maskedY_rCRS.fa\n", "SAMPLE1_tumor", [
        "chr1\t1000\tv1_1\tN\tN[chr1:1500[\t.\tPASS\tSVTYPE=BND;MATEID=v1_2",
        "chr1\t1500\tv1_2\tN\t]chr1:1000]N\t.\tPASS\tSVTYPE=BND;MATEID=v1_1",
        "chr1\t3000\tv2\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=80",
    ])


@pytest.fixture
def clairs(tmp_path):
    return _vcf(tmp_path / "somatic_smallvariants.vcf", "##source=ClairS-TO\n", "SAMPLE1",
                ["chr1\t100\t.\tA\tG\t.\tPASS\t."], gz=True)


@pytest.fixture
def cycles(tmp_path):
    p = tmp_path / "SAMPLE1_amplicon1_cycles.txt"
    p.write_text("Interval\t1\tchr1\t1000\t50000\nInterval\t2\tchr12_alt\t10\t90\n"
                 "Cycle=1;Copy_count=12.5;Segments=1+\n")
    return p


@pytest.fixture
def chm13_bam(tmp_path):
    return _bam(tmp_path / "SAMPLE1_tumor.bam", CHM13,
                [f"m84000_240101_000000_s1/{i}/ccs" for i in range(8)], "i",
                [{"ID": "longphase", "PN": "longphase", "VN": "2.0.1"}], {"ID": "rg1"})


@pytest.fixture
def hg38_bam(tmp_path):
    return _bam(tmp_path / "TEST-PB_tumor.bam", HG38,
                [f"m84000_240101_000000_s1/{i}/ccs" for i in range(8)], "C", [], {"ID": "rg1", "SM": "TEST"})


def _run(*paths, target=None):
    return check([inspect(p) for p in paths], target=target)


def _rules(findings, severity):
    return {f["rule"] for f in findings if f["severity"] == severity}


def test_cohort_files_agree_on_build_and_naming(severus, savana, clairs, chm13_bam):
    f = _run(severus, savana, clairs, chm13_bam)
    assert {"reference build", "contig naming"} <= _rules(f, "OK")
    assert "reference build" not in _rules(f, "ERROR")


def test_severus_vs_savana_encoding_points_to_minda(severus, savana):
    f = _run(severus, savana)
    enc = next(x for x in f if x["rule"] == "SV encoding" and "differently" in x["message"])
    text = " ".join(enc["details"])
    assert "DEL records, symbolic" in text and "breakend pairs only" in text
    assert "sequence-resolved" in text and "symbolic <...>" in text
    assert "MATE_ID" in text and "MATEID" in text
    assert "minda.py ensemble" in enc["fix"]
    assert any("MATE_ID" in x["message"] for x in f)


def test_plain_savana_vcf_needs_bgzip(savana):
    f = _run(savana)
    assert any(x["rule"] == "storage" and "bgzip" in x["fix"] for x in f)


def test_sample_name_mismatch_clairs_vs_severus(severus, clairs, chm13_bam):
    f = _run(severus, clairs, chm13_bam)
    s = next(x for x in f if x["rule"] == "sample names")
    text = " ".join(s["details"])
    assert "SAMPLE1_tumor" in text and "SAMPLE1:" in text and "no SM" in text


def test_test_data_vs_cohort_build_mismatch(hg38_bam, severus):
    f = _run(hg38_bam, severus)
    err = next(x for x in f if x["severity"] == "ERROR" and x["rule"] == "reference build")
    assert any("GRCh38" in d for d in err["details"]) and any("T2T-CHM13" in d for d in err["details"])


def test_cycles_contig_not_in_bam(cycles, chm13_bam):
    f = _run(cycles, chm13_bam)
    assert any(x["rule"] == "contig set" and "chr12_alt" in x["message"] for x in f)


def test_methbat_target(chm13_bam, hg38_bam):
    bad = _run(chm13_bam, target="methbat")
    assert any(x["severity"] == "ERROR" and "HP tag stored as 'i'" in x["message"] for x in bad)
    good = _run(hg38_bam, target="methbat")
    assert "target methbat" in _rules(good, "OK")


def test_cli_exit_codes(severus, savana, hg38_bam, capsys):
    assert main(["check", str(severus), str(savana)]) == 0       # warnings only
    assert main(["check", str(hg38_bam), str(severus)]) == 1     # build mismatch
    out = capsys.readouterr().out
    assert "✗ ERROR" in out and "error(s)" in out
