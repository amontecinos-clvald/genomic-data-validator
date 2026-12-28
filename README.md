# Genomic Data Validator

## Demonstrated results

4/4 files structurally passed; 0 errors, 0 warnings; paired-end and checksum checks passed.

**[Browse actual demonstration outputs](evidence/README.md)** · [Technical validation](docs/VALIDATION.md) · [Source code and examples](#quick-start)


> **Development preview — v0.1.0.** Server validation: 23/23 unit tests passed. Synthetic intake demonstration passed; real FASTA audit exercised. BAM/BCF adapters and the VCF edge case remain pending. See [validation evidence](docs/VALIDATION.md).


**Read-only intake audit for research sequencing datasets.**

Version **0.1.0** · Portfolio project P01 · Development preview; not a certified clinical tool.

Genomic data transfers can contain truncated reads, mispaired FASTQ files, mismatched checksums and inconsistent sample sheets. This command-line tool creates a reproducible inventory and reports structural problems before downstream processing. It does not change input files or replace sequencing quality assessment.

## Workflow

```mermaid
flowchart LR
    A[Input directory] --> B[Inventory and SHA-256]
    B --> C[Format checks]
    C --> D[Optional sample sheet and expected checksums]
    D --> E[TSV, JSON and HTML audit]
```

## Quick start

Linux, Bash, Python 3.10+; the core uses only the Python standard library. Optional `samtools` and `bcftools` enable binary checks. No network access is required at runtime.

```bash
bash scripts/run_demo.sh "$HOME/gdv_demo_01"
python3 -m unittest discover -s tests -v
```

The demo contains four small **synthetic** genomic files and one sample sheet. Expected: four structural passes, four checksum matches, one paired-end sample with two pairs, zero errors and zero warnings. The demo variants are illustrative, not inferred from the reads.

## Audit a real dataset

```bash
bash scripts/genomic-data-validator \
    --root /path/to/input_data \
    --out /path/to/new_audit_directory \
    --samples /path/to/samples.tsv \
    --expected /path/to/expected.tsv
```

`--samples` and `--expected` are optional. Output must be a **new directory outside the input directory**. The root is traversed recursively, including hidden regular files; symlinks and special files are skipped and reported. Use stable, trusted input directories, and do not modify files during a run. No input files are copied, removed or rewritten. This tool is sequential to limit I/O contention; hashing and validation read files separately. Paired checks require an additional pass. FASTA IDs are retained in memory; reports retain one row per file. This is not a sandbox for untrusted concurrently modified directory trees.

| Format | Check in v0.1.0 |
|---|---|
| FASTA, FASTA.gz | Header, unique IDs, nonempty records, alphabet; `--fasta-alphabet auto` treats `.faa` as protein and other FASTA as nucleotide. Use `--fasta-alphabet protein` for protein files with general extensions. Gaps/dots allowed in FASTA. |
| FASTQ, FASTQ.gz | Wrapped sequence/quality support, headers, nucleotide alphabet, printable quality, length agreement, complete gzip decoding. Optional repeated `+` header must match the full original header (conservative policy). |
| VCF, VCF.gz | Basic VCFv4 header, field count, unique sample names, numeric position, basic CHROM and REF checks. Header-only VCF is allowed. Not full specification conformance. |
| BAM | If `samtools` is available: `quickcheck` plus sequential `view -c`. Diagnostic messages cause a warning rather than an unsupported pass. |
| BCF | If `bcftools` is available: sequential decode to text VCF discarded to `/dev/null`. Diagnostic messages cause a warning. |
| Indexes, CRAM, SAM, BED, GFF/GTF | Inventory and hash only; warning, not validated. |
| Other files, CSV/TSV | Inventory and hash only. Only explicitly supplied metadata tables are checked. |

Recognized text formats also support `.bgz` and `.bgzf` through gzip decoding. This does not establish valid BGZF block structure or index compatibility. Structural PASS does not prove biological accuracy. Binary adapters require independent real-tool testing before a production release; the included core tests do not require these tools.

## Metadata and checksum schemas

`--samples`: UTF-8 TSV with `sample_id`, `read1`, `read2` columns. Leave read2 empty for single-end. One row per sample, unique sample IDs and non-reused FASTQ paths. Paths must be relative to the input root. For paired-end data, read names/order/counts must match (standard `/1`, `/2` and Illumina mate labels recognized if present). Multi-lane, interleaved and nonstandard read naming are not supported directly. Extra metadata columns are not interpreted. VCF samples are not cross-checked against this sheet in this release.

`--expected`: UTF-8 TSV with `path`, `sha256` columns. Use a trusted baseline generated at source, not a checksum computed only after transfer. A missing or different file is an error; an extra file is a warning. Without a baseline, checksums are recorded for future comparison, not proof of integrity relative to source. File names and paths may be sensitive: review reports before sharing.

## Output files

| File | Purpose |
|---|---|
| `inventory.tsv` | Relative paths, format, bytes, SHA-256, structural status and record count where available. |
| `checksums.tsv` | Reusable SHA-256 baseline for readable regular files. A checksum does not imply structural validity. |
| `issues.tsv` | All detected errors and warnings. |
| `sample_validation.tsv` | Single-end or paired-end checks, if requested. |
| `checksum_comparison.tsv` | Expected vs observed hashes, if requested. |
| `summary.json` | Run status, counts, selected options and software versions. |
| `report.html` | Offline human-readable report, first 200 rows per table; full data in TSV. |

Exit codes: **0** no errors or warnings from requested checks; **1** warnings (review required); **2** errors or invalid invocation. A global PASS can include ordinary files which are inventoried only. Never treat PASS as certification or as proof that all optional checks were requested. Report creation errors return 2; discard partial output and retry in a new directory. An unsupported genomic format or missing optional binary dependency is explicitly marked `NOT_VALIDATED` and generates a warning.

## Validation and limitations

The included 23 automated tests cover valid and malformed inputs, paired reads, checksums, sample metadata, symlinks, output isolation and CLI behavior. The core is intended for Linux. GitHub Actions configuration is supplied but has not been run on GitHub. There is no benchmark on production-size data yet. No adapter/contamination assessment, PHRED distribution, alignment reference concordance, index validation, VCF genotype/INFO semantics, or clinical certification is provided. For FASTQ QC use a dedicated tool such as FastQC/MultiQC. For the VCF/BCF specifications see [HTS specifications](https://samtools.github.io/hts-specs/); see [samtools quickcheck](https://www.htslib.org/doc/samtools-quickcheck.html) for the limitations of that check alone.

## Provenance and publication

The tool is a standalone implementation of general genomic dataset inventory and validation methods. All distributed demonstration datasets are synthetic; no private research data or project-specific historical scripts are distributed. See `CONTRIBUTORS.md` and `docs/PROVENANCE.md`. This is a review draft; confirm rights, actual contributions and license before creating a public repository. No open-source license has been assigned yet.
