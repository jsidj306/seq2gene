# seq2gene

[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A small command-line tool that takes a batch of candidate nucleic-acid sequences and turns
each one into a gene annotation with an evidence grade:

```
input FASTA -> sequence QC -> homology search (BLAST) -> annotation (Ensembl) -> evidence table (TSV)
```

It is built around a simple question that comes up often when working with sequences from
sequencing, assembly, or experiments: *which of these sequences are trustworthy, what gene
are they most likely to be, and how confident can we be?* The tool standardises that process
with threshold filtering and a four-level evidence scheme.

## Status

**v0.1.0 — prototype.** The QC, BLAST parsing, and annotation modules are implemented and
individually testable, but the main pipeline currently runs on a built-in mock BLAST table
(`pipeline.py`) rather than calling the real `blastn` / Ensembl path. Outputs in `results/`
are therefore demonstrative, not biological conclusions. The gap between what is wired up
and what is stubbed is documented honestly in the
[technical report](technical_report.md) (Section 7), along with the reasoning for each
limitation.

## Install

```bash
pip install -r requirements.txt
```

Dependencies: `biopython`, `pandas`, `pyyaml`, `requests`. No BLAST binary is needed for the
mock path; to use the real alignment path, install `blast+` and make `blastn` available on
`PATH`.

## Usage

```bash
python -m seq2gene -i data/candidate_sequences.fasta -c config.yaml -o results
```

Arguments:

- `-i, --input` — input FASTA (required)
- `-c, --config` — YAML config path (default `config.yaml`)
- `-o, --output` — output directory (default `results`)

Three files are written to the output directory: `clean.fasta` (sequences that passed QC),
`temp_blast.tsv` (alignment output), and `evidence_table.tsv` (the final annotated table).

> **v0.1.0 runs in mock mode.** The main pipeline currently uses a built-in mock BLAST table
> rather than calling `blastn` / the Ensembl API, and prints a `[PROTOTYPE MOCK MODE]` banner to
> make this explicit. The mock Ensembl IDs look like `MOCK_ENSG000001`, so the expected output
> starts:
>
> ```text
> Query_ID        Status   Reason      Gene_Symbol  Ensembl_ID      Coordinates                  Identity%  Coverage%  Evidence_Level
> seq_01_tp53     MATCHED  Hit found   TP53         MOCK_ENSG000001  Chr17:7668402-7687550(-)     99.5       100.0      Confident_Ortholog
> seq_02_egfr_domain NO_HIT No match above threshold  NA   NA  NA  NA  NA  Unmapped
> seq_03_too_short QC_FAIL 长度过短 (37 < 50)  NA      NA      NA      NA      NA      Rejected
> ```
>
> The real `blastn` / Ensembl paths are implemented in `align.py` / `annotate.py` but not yet
> wired into `run_pipeline` — see [technical_report.md](technical_report.md) Section 7.

## How it works

**QC** (`seq2gene/qc.py`) — parses each FASTA record and rejects sequences that are shorter
than `min_length` or contain characters outside `allowed_bases`. GC content is recorded per
record, and every rejected sequence keeps a reason so nothing is silently dropped.

**BLAST** (`seq2gene/align.py`) — provides two paths: `run_blast` shells out to `blastn`
(`-outfmt 6`) and `parse_blast_tab` reads tabular output, computing query coverage and
applying three filters (`pident >= min_identity`, `qcov >= min_coverage`,
`evalue <= max_evalue`), keeping the top hit per query.

**Annotation** (`seq2gene/annotate.py`) — `fetch_ensembl_annotation` queries the Ensembl REST
API, with a timeout and an offline fallback so the pipeline does not crash when the network
is unavailable. `run_annotation` adds a per-gene cache and version-number cleanup.

**Evidence grading** (`seq2gene/annotate.py`) — `assess_evidence_status` assigns one of four
levels (`Confident_Ortholog`, `Partial_Domain_Match`, `Putative_Homolog`,
`Ambiguous_Low_Quality`) from the alignment statistics, plus a `Status` field
(`QC_FAIL` / `NO_HIT` / `MATCHED`) describing how far each sequence got through the pipeline.

## Configuration

```yaml
qc:
  min_length: 50
  allowed_bases: "ATGCN"
blast:
  min_identity: 80.0
  min_coverage: 70.0
  max_evalue: 1e-5
annotation:
  species: "human"
```

## Documentation

The full design, module responsibilities, worked example (7 test sequences), and a
prioritised list of current limitations are in [technical_report.md](technical_report.md)
(Chinese).

## License

MIT — see [LICENSE](LICENSE).
