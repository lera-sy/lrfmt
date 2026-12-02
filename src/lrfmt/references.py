"""Reference-build fingerprints and contig-naming detection.

Builds are inferred from contig *lengths*, not names: a header can say
"hg38" in a filename or ##reference line and still carry hg19 contigs.
"""

import re
from collections import Counter

# chr1 length uniquely identifies the common assemblies.
CHR1_LENGTHS = {
    249250621: "GRCh37/hg19",
    248956422: "GRCh38/hg38",
    248387328: "T2T-CHM13",
    195471971: "GRCm38/mm10",
    195154279: "GRCm39/mm39",
}

# Mitochondrion separates UCSC hg19 (old chrM, 16571 bp) from GRCh37/b37 (rCRS, 16569 bp).
MITO_NAMES = {"chrM", "chrMT", "MT", "M"}
HG19_UCSC_CHRM = 16571

PRIMARY = re.compile(r"^(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$", re.IGNORECASE)
REFSEQ = re.compile(r"^NC_0000\d\d\.\d+$")


def _is_chr1(name):
    return name in ("chr1", "1") or name.startswith("NC_000001.")


def infer_build(contigs):
    """contigs: dict name -> length (length may be None). Returns dict."""
    result = {"build": None, "evidence": None, "mito": None}
    chr1 = next(((n, L) for n, L in contigs.items() if _is_chr1(n) and L), None)
    if chr1:
        build = CHR1_LENGTHS.get(chr1[1])
        if build:
            result["build"] = build
            result["evidence"] = f"{chr1[0]} length {chr1[1]:,}"
        else:
            result["evidence"] = f"{chr1[0]} length {chr1[1]:,} matches no known assembly"
    else:
        result["evidence"] = "no chr1 with a length in the header"

    mito = next(((n, L) for n, L in contigs.items() if n in MITO_NAMES and L), None)
    if mito:
        result["mito"] = f"{mito[0]} {mito[1]:,} bp"
        if result["build"] == "GRCh37/hg19":
            result["build"] = "hg19 (UCSC chrM)" if mito[1] == HG19_UCSC_CHRM else "GRCh37/b37 (rCRS MT)"
    return result


def naming_style(names):
    """Classify contig naming: 'chr1' (UCSC), '1' (Ensembl/NCBI), RefSeq accessions, or mixed."""
    names = list(names)
    primary = [n for n in names if PRIMARY.match(n)]
    refseq = [n for n in names if REFSEQ.match(n)]
    with_chr = sum(n.lower().startswith("chr") for n in primary)
    without = len(primary) - with_chr

    if refseq and not primary:
        style = "RefSeq accessions (NC_000001.11)"
    elif with_chr and without:
        style = "MIXED (both 'chr1' and '1')"
    elif with_chr:
        style = "UCSC ('chr1')"
    elif without:
        style = "Ensembl/NCBI ('1')"
    else:
        style = "unknown"

    kinds = Counter(_contig_kind(n) for n in names if n not in primary)
    kinds.pop("other", None)
    return {
        "style": style,
        "n_contigs": len(names),
        "n_primary": len(primary),
        "other_contigs": dict(kinds),
    }


def _contig_kind(n):
    """One category per contig, so the counts add up."""
    if "decoy" in n or n.startswith("chrEBV") or n == "hs37d5":
        return "decoy"
    if n.startswith("HLA"):
        return "HLA"
    if "_alt" in n:
        return "alt"
    if "_random" in n or n.startswith(("chrUn", "Un", "GL", "KI", "JH")):
        return "random/unplaced"
    return "other"
