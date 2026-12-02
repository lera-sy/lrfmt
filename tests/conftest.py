"""Synthetic test files that mimic the situations seen in the lab data.

No real data: contig lengths are the real assembly lengths, everything
else is made up.
"""

import array

import pysam
import pytest

HG38 = {"chr1": 248956422, "chr2": 242193529, "chrX": 156040895, "chrM": 16569,
        "chr1_KI270706v1_random": 175055, "chrUn_GL000195v1": 182896}
B37 = {"1": 249250621, "2": 243199373, "X": 155270560, "MT": 16569}


def _bam(path, contigs, names, hp_type, programs, rg):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": n, "LN": L} for n, L in contigs.items()],
        "RG": [rg],
        "PG": programs,
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, name in enumerate(names):
            r = pysam.AlignedSegment(out.header)
            r.query_name = name
            r.reference_id = 0
            r.reference_start = 1000 + i * 100
            r.query_sequence = "ACGT" * 25
            r.cigartuples = [(0, 100)]
            r.mapping_quality = 60
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            r.set_tag("RG", rg["ID"], value_type="Z")
            if i % 4 != 3:  # some reads unphased, like real data
                r.set_tag("HP", 1 + i % 2, value_type=hp_type)
                r.set_tag("PS", 10108, value_type="i")
            r.set_tag("MM", "C+m?,0,1;", value_type="Z")
            r.set_tag("ML", array.array("B", [200, 10]))
            out.write(r)
    pysam.index(str(path))
    return path


@pytest.fixture
def pacbio_bam_hp_int32(tmp_path):
    names = [f"m84000_240101_000000_s1/{1000 + i}/ccs" for i in range(20)]
    return _bam(tmp_path / "pb_tumor.bam", HG38, names, "i",
                [{"ID": "minimap2", "PN": "minimap2", "VN": "2.28"},
                 {"ID": "haplotag", "PN": "haplotagger", "VN": "1.0", "PP": "minimap2"}],
                {"ID": "rg1", "SM": "TUMOUR1", "PL": "PACBIO"})


@pytest.fixture
def ont_bam_hp_uint8(tmp_path):
    names = ["00000000-0000-4000-8000-%012x" % i for i in range(20)]
    return _bam(tmp_path / "ont_tumor.bam", B37, names, "C",
                [{"ID": "minimap2", "PN": "minimap2", "VN": "2.26"}],
                {"ID": "rg1", "SM": "TUMOUR1", "PL": "ONT"})


def _write(path, text):
    path.write_text(text)
    return path


@pytest.fixture
def vcf_symbolic_hg38(tmp_path):
    contigs = "".join(f"##contig=<ID={n},length={L}>\n" for n, L in HG38.items())
    return _write(tmp_path / "callerA.vcf", (
        "##fileformat=VCFv4.2\n"
        "##source=CallerA v1.1\n"
        "##reference=/refs/GRCh38.fa\n" + contigs +
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n'
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
        '##INFO=<ID=MATEID,Number=1,Type=String,Description="m">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOUR1\n"
        "chr1\t1000\tsv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-500;END=1500\tGT\t0/1\n"
        "chr1\t5000\tsv2\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;SVLEN=800;END=5800\tGT\t0/1\n"
        "chr1\t9000\tsv3_1\tN\tN[chr2:3000[\t.\tPASS\tSVTYPE=BND;MATEID=sv3_2\tGT\t0/1\n"
        "chr2\t3000\tsv3_2\tN\t]chr1:9000]N\t.\tPASS\tSVTYPE=BND;MATEID=sv3_1\tGT\t0/1\n"
    ))


@pytest.fixture
def vcf_breakend_nocontigs(tmp_path):
    return _write(tmp_path / "callerB.vcf", (
        "##fileformat=VCFv4.2\n"
        "##source=CallerB\n"
        "##callerBVersion=0.9.2\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n'
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1000\tb1\tN\tN]1:1500]\t.\tPASS\tSVTYPE=DEL;SVLEN=500\n"
        "1\t7000\tb2\tN\tN[X:200[\t.\tPASS\tSVTYPE=BND\n"
        "1\t9000\tb3\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-300\n"
    ))


@pytest.fixture
def vcf_reference_mismatch(tmp_path):
    contigs = "".join(f"##contig=<ID={n},length={L}>\n" for n, L in B37.items())
    return _write(tmp_path / "mislabelled.vcf", (
        "##fileformat=VCFv4.2\n##reference=hg38\n" + contigs +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t100\t.\tA\tG\t.\tPASS\t.\n"
    ))


@pytest.fixture
def bed_chr(tmp_path):
    return _write(tmp_path / "regions.bed", "track name=x\nchr1\t100\t200\nchr2\t300\t400\tname\n")


@pytest.fixture
def aa_cycles(tmp_path):
    return _write(tmp_path / "sample_cycles.txt", (
        "Interval\t1\tchr1\t1000\t50000\n"
        "List of cycle segments\n"
        "Segment\t1\tchr1\t1000\t20000\n"
        "Cycle=1;Copy_count=12.5;Segments=1+\n"
    ))
