# lrfmt

Catch file-format mismatches in long-read genomics *before* they break an analysis.

Long-read pipelines chain many tools (aligners, phasers, SV callers, methylation and ecDNA tools), and each one writes its outputs a little differently: a different reference build, `chr1` vs `1`, breakends vs symbolic SVs, a BAM tag stored with an unexpected type. These mismatches rarely raise an error where they happen; they surface hours later as a crashed job or, worse, as silently wrong results. `lrfmt` reads file headers, finds those mismatches across a set of files, and writes a script that fixes them with existing tools.

Status: v0.3.2, three commands: `inspect`, `check` and `convert`.

## Install

Requires Python 3.9+ and [pysam](https://github.com/pysam-developers/pysam).

```bash
git clone https://github.com/lera-sy/lrfmt.git
pip install -e lrfmt
lrfmt --version
```

`convert` writes scripts that call [bcftools](https://samtools.github.io/bcftools/), `bgzip`/`tabix` (htslib) and [samtools](https://www.htslib.org/), and optionally [Minda](https://github.com/KolmogorovLab/minda) for SV normalisation. Install those where the script will run, for example `conda install -c bioconda bcftools samtools htslib`.

## inspect

```bash
lrfmt inspect FILE [FILE ...]      # readable summary
lrfmt inspect --json FILE          # for pipelines
lrfmt inspect -n 5000 FILE         # sample more reads/records (default 1000)
```

The format is detected from the file content, not the extension. Supported: BAM, CRAM (`--reference` FASTA needed), VCF/BCF, BED, and AmpliconArchitect/CoRAL graph and cycles files.

For each file it reports:

| | |
|---|---|
| Reference build | from contig **lengths** (chr1, chrM), not names. Flags a `##reference` line that contradicts them |
| Contig naming | `chr1` vs `1` vs RefSeq, mixed naming, alt/decoy/unplaced contigs |
| Samples | `@RG SM` (BAM) or VCF sample columns |
| Caller / programs | VCF `##source` and version/command lines; BAM `@PG` chain with versions |
| BAM tag types | the **stored** type of every tag in the first N reads (`samtools view` shows all integers as `:i:`) |
| SV encoding | SVTYPEs, symbolic `<DEL>` vs breakend vs sequence-resolved ALTs, END presence, SVLEN sign, breakends without MATEID |

## check

```bash
lrfmt check FILE [FILE ...]                 # do these files work together?
lrfmt check --target methbat BAM [...]      # also check what a downstream tool needs
lrfmt check --json FILE [...]               # findings as JSON
```

Runs `inspect` on every file, then compares them. Exit code 1 if there is any ERROR, so it can guard a pipeline step.

| Rule | Catches | Suggested fix |
|---|---|---|
| reference build | files on different builds (e.g. GRCh38 test data vs T2T-CHM13 cohort) | rerun on one reference / CrossMap |
| contig naming | `chr1` vs `1`, mixed naming in one file | `bcftools annotate --rename-chrs`, `samtools reheader` |
| contig set | contigs in a VCF/BED/cycles file that the BAM doesn't have | check the reference FASTA |
| sample names | `SAMPLE_tumor` (Severus, SAVANA) vs `SAMPLE` (ClairS-TO); BAMs without `SM` | `bcftools reheader --samples` |
| SV encoding | `<DEL>` vs breakend pairs, sequence vs symbolic insertions, `MATE_ID` vs `MATEID`, SVLEN sign | normalise with Minda |
| storage | plain-text VCFs, missing indexes | `bgzip` + `tabix`, `samtools index` |
| target (`--target methbat`) | `HP` not stored as `C`, missing `MM`/`ML` | `lrfmt convert --target methbat` |

## convert

```bash
lrfmt convert FILES --outdir DIR [--target methbat] [--sample NAME] [--chr-style ucsc|ensembl] [--minda /path/minda.py] [--run]
```

Writes `DIR/lrfmt_convert.sh`: a commented bash script with one block per fix. Read it, then `bash DIR/lrfmt_convert.sh` (or add `--run`). Originals are never modified, and `--outdir` may not be a folder that holds an input.

| Problem | What the script does |
|---|---|
| BAM tag type for a target tool | `python -m lrfmt.fixtags` (full copy, values unchanged) |
| plain VCF / no index | `bcftools view -Oz` + `tabix`; existing BAM/VCF are indexed through a link in DIR |
| sample names | `bcftools reheader --samples` (default name: the BAM's `SM`) |
| contig naming (VCF, BED) | `bcftools annotate --rename-chrs`, `awk` with the generated map |
| SV encoding | `minda.py ensemble` (enabled with `--minda`) |
| reference build | not automatic: listed at the end of the script |

### Privacy

Only header information and aggregated counts are reported. Read names, positions, genotypes and sequences never appear in the output, so the output is safe to paste into a chat or an issue.

## Why

The tool grew out of real pipeline problems. One example: lrsomatic writes the `HP` haplotype tag as int32 (`i`), and MethBat 1.1.0 rejects anything except uint8 (`C`). In `samtools view` both look like `HP:i:2`, so the problem took an evening to find. `lrfmt inspect` shows it in its tag summary, and `lrfmt check --target methbat` flags it before a job is submitted.

## Tests

```bash
pip install -e "lrfmt[test]" && pytest lrfmt/tests
```

The tests use synthetic files with real assembly lengths and no real data.

## License

MIT, see [LICENSE](LICENSE).
