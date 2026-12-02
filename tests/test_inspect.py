import json

from lrfmt.cli import main
from lrfmt.inspect_file import detect, inspect
from lrfmt.references import infer_build, naming_style


def test_build_from_lengths():
    assert infer_build({"chr1": 248956422})["build"] == "GRCh38/hg38"
    assert infer_build({"1": 249250621, "MT": 16569})["build"] == "GRCh37/b37 (rCRS MT)"
    assert infer_build({"chr1": 249250621, "chrM": 16571})["build"] == "hg19 (UCSC chrM)"
    assert infer_build({"chr1": 123})["build"] is None


def test_naming_style():
    assert naming_style(["chr1", "chr2", "chrX"])["style"].startswith("UCSC")
    assert naming_style(["1", "2", "X", "MT"])["style"].startswith("Ensembl")
    assert naming_style(["chr1", "2"])["style"].startswith("MIXED")


def test_detects_by_content_not_extension(pacbio_bam_hp_int32, vcf_symbolic_hg38, bed_chr, aa_cycles, tmp_path):
    assert detect(pacbio_bam_hp_int32) == "BAM"
    assert detect(vcf_symbolic_hg38) == "VCF"
    assert detect(bed_chr) == "BED"
    assert detect(aa_cycles) == "AA_CYCLES"
    renamed = tmp_path / "actually_a_vcf.txt"
    renamed.write_bytes(vcf_symbolic_hg38.read_bytes())
    assert detect(renamed) == "VCF"


def test_bam_reports_hp_int32_like_lrsomatic(pacbio_bam_hp_int32):
    r = inspect(pacbio_bam_hp_int32)
    assert r["reference"]["build"] == "GRCh38/hg38"
    assert r["contigs"]["style"].startswith("UCSC")
    assert r["samples"] == ["TUMOUR1"]
    assert r["platform_from_read_names"] == {"PacBio": 20}
    assert r["tags"]["HP"]["types"] == {"i": "int32"}
    assert r["tags"]["HP"]["in_reads"] == "15/20"
    assert any("MethBat" in n for n in r["notes"])
    assert {p["name"] for p in r["programs"]} == {"minimap2", "haplotagger"}


def test_bam_hp_uint8_is_quiet(ont_bam_hp_uint8):
    r = inspect(ont_bam_hp_uint8)
    assert r["tags"]["HP"]["types"] == {"C": "uint8"}
    assert r["platform_from_read_names"] == {"ONT": 20}
    assert r["contigs"]["style"].startswith("Ensembl")
    assert not any("HP" in n for n in r["notes"])


def test_vcf_symbolic(vcf_symbolic_hg38):
    r = inspect(vcf_symbolic_hg38)
    assert r["caller"]["source"] == "CallerA v1.1"
    assert r["reference"]["build"] == "GRCh38/hg38"
    assert r["contigs"]["other_contigs"] == {"random/unplaced": 2}
    sv = r["sv_encoding"]
    assert sv["svtypes"] == {"DEL": 1, "DUP": 1, "BND": 2}
    assert sv["alt_style"] == {"symbolic <...>": 2, "breakend [ ]": 2}
    assert sv["deletion_svlen_sign"] == {"negative": 1}


def test_vcf_breakend_without_contigs(vcf_breakend_nocontigs):
    r = inspect(vcf_breakend_nocontigs)
    assert r["reference"]["build"] is None
    assert r["contigs"]["style"].startswith("Ensembl")
    assert "callerBVersion" in r["caller"]
    notes = " ".join(r["notes"])
    assert "no ##contig lines" in notes
    assert "both negative and positive SVLEN" in notes
    assert "have no MATEID" in notes


def test_vcf_reference_line_contradicts_lengths(vcf_reference_mismatch):
    r = inspect(vcf_reference_mismatch)
    assert r["reference"]["build"].startswith("GRCh37")
    assert any("##reference says 'hg38'" in n for n in r["notes"])


def test_cycles_naming(aa_cycles):
    r = inspect(aa_cycles)
    assert r["contigs"]["style"].startswith("UCSC")


def test_cli_text_and_json(pacbio_bam_hp_int32, vcf_symbolic_hg38, capsys):
    assert main(["inspect", str(pacbio_bam_hp_int32), str(vcf_symbolic_hg38)]) == 0
    text = capsys.readouterr().out
    assert "HP  i=int32" in text and "GRCh38/hg38" in text
    # names of reads never appear in the output
    assert "m84000" not in text

    main(["inspect", "--json", str(pacbio_bam_hp_int32)])
    data = json.loads(capsys.readouterr().out)
    assert data["tags"]["HP"]["types"] == {"i": "int32"}


def test_unreadable_file_does_not_crash(tmp_path, capsys):
    bad = tmp_path / "junk.bin"
    bad.write_bytes(b"\x00\x01garbage")
    assert main(["inspect", str(bad)]) == 0
    assert "UNKNOWN" in capsys.readouterr().out


def test_end_is_detected_despite_pysam_hiding_it(vcf_symbolic_hg38):
    sv = inspect(vcf_symbolic_hg38)["sv_encoding"]
    assert sv["end_in_info"] == "2/4"  # DEL and DUP carry END, breakends do not


def test_contig_categories_do_not_overlap():
    c = naming_style(["chr1", "chrUn_JTFH01000001v1_decoy", "chrUn_KI270302v1",
                      "HLA-A*01:01:01:01", "chr1_KI270762v1_alt", "chrEBV"])
    assert c["other_contigs"] == {"decoy": 2, "random/unplaced": 1, "HLA": 1, "alt": 1}


def test_small_variant_vcf_has_no_sv_section(vcf_reference_mismatch):
    assert inspect(vcf_reference_mismatch)["sv_encoding"] is None


def test_bam_without_sample_name_is_flagged(tmp_path):
    from conftest import _bam, HG38
    b = _bam(tmp_path / "nosm.bam", HG38, ["m84000_240101_000000_s1/1/ccs"], "C", [], {"ID": "rg1"})
    assert any("No SM" in n for n in inspect(b)["notes"])


def test_severus_style_mate_id(tmp_path):
    v = tmp_path / "sev.vcf"
    v.write_text(
        "##fileformat=VCFv4.2\n##source=Severus_v1.7\n##contig=<ID=chr1,length=248387328>\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n'
        '##INFO=<ID=MATE_ID,Number=1,Type=String,Description="m">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\ta\tN\tN[chr1:900[\t.\tPASS\tSVTYPE=BND;MATE_ID=b\n"
        "chr1\t900\tb\tN\t]chr1:100]N\t.\tPASS\tSVTYPE=BND;MATE_ID=a\n")
    r = inspect(v)
    assert r["reference"]["build"] == "T2T-CHM13"
    assert r["sv_encoding"]["breakend_mate_field"] == {"MATE_ID": 2}
    notes = " ".join(r["notes"])
    assert "MATE_ID (non-standard)" in notes and "have no MATEID" not in notes
