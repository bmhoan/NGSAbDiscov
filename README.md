# NGSAbDiscov

NGSAbDiscov converts paired-end antibody-display sequencing data into ranked,
traceable candidate sets for each target. It follows Fab, VHH, or mixed
libraries across selection rounds, identifies CDR sequences, quantifies clones,
and compares their abundance across targets and selection conditions.

NGSAbDiscov ranks leads using experimental selection evidence, repertoire
context, campaign history, and optional Delphi PSR and SEC scores. The final
workbooks retain frequencies, sequences, flags, and model scores so each
candidate can be reviewed before ordering.

## Main workflow

Library selections and any controls are sequenced together. The sample sheet
keeps every sample linked to its target, block, round, arm, condition, and
library type. NGSAbDiscov uses those fields to compare like with like and to
keep different libraries or experimental blocks separate during aggregation.

```mermaid
flowchart TD
    L["Display library"] --> R["Selection rounds<br/>R1 to R2 to later rounds"]
    R --> N["Paired-end MiSeq<br/>sample sheet + FASTQ"]
    N --> Q["Read QC, filtering, and merging<br/>fastp"]
    Q --> A["Library-aware sequence parsing<br/>CDR extraction + ANARCI/IMGT"]
    A --> C["Per-sample clones<br/>counts + frequencies"]
    C --> G["Combine by target, block, and library<br/>align rounds + conditions"]
    G --> E["Selection evidence<br/>frequency + enrichment by condition"]
    E --> P["Preselected leads"]
    P --> H["Campaign history<br/>repeat + cross-target checks"]
    H --> M{"Delphi enabled?"}
    M -->|Yes| S["Sequence scoring<br/>PSR + SEC + mean score"]
    M -->|No| O["Final lead workbooks"]
    S --> O
    G --> D["Repertoire analysis<br/>diversity + CDR clusters + sequence logos"]
    D --> V["Review outputs<br/>plots + HTML/PDF + Dash app"]
    O --> V
```

The workflow keeps distinct questions visible in the final review:

| Evidence | What it tells the reviewer |
| --- | --- |
| Frequency and enrichment | Which clones expand across rounds or under stronger selection conditions. |
| Shannon, inverse Simpson, and rarefaction | Whether the repertoire is narrowing and whether sequencing depth supports richness comparisons. These are campaign QC measures, not lead scores. |
| CDR sequence and clustering | Which candidates belong to related sequence families and which representatives preserve sequence diversity. |
| Repeat and cross-target checks | Whether a clone has appeared in earlier campaigns or occurs across several targets. |
| Delphi PSR and SEC scores | Optional sequence-based developability evidence for comparing candidates that already have selection support. |

The main outputs are:

- `sample_qc_table.csv`, with read-processing and repertoire QC for every sample
- `*_clones.csv`, with per-sample clone counts and frequencies
- `by_protein/*_final_leads.xlsx`, with ranked leads for each target
- `data_summary.csv` and `ml_summary.csv`, with campaign-level summaries
- `plots/*.png`, plus `report.html` and optionally `report.pdf`
- `run_manifest.json`, which records the completed run

## MiSeq 121 overview

MiSeq 121 is the current completed VHH production example.

| Measure | MiSeq 121 result |
| --- | ---: |
| Samples | 54 |
| Targets | 20 |
| Input read pairs | 9,454,218 |
| Merged reads | 9,020,354 |
| Median per-sample merge rate | 95.375% |
| Distinct CDR1 amino-acid sequences | 3,120 |
| Distinct CDR2 amino-acid sequences | 15,115 |
| Distinct CDR3 amino-acid sequences | 30,590 |
| Sample-level unique CDR1 observations | 27,280 |
| Sample-level unique CDR2 observations | 96,037 |
| Sample-level unique CDR3 observations | 150,046 |
| Final-lead workbooks | 20 |
| Rows with valid Delphi output | 9,893 |

The distinct CDR counts deduplicate amino-acid sequences across all 20
target-level clone tables. The sample-level values sum unique counts within
each sample, so a sequence observed in several samples contributes more than
once.

## MiSeq 121 figures

The figures below come from the completed MiSeq 121 `report.html`.

Compact source tables are available in
[the MiSeq 121 example directory](example/miseq121/README.md).

<p align="center">
  <img src="images/miseq121/sequencing_depth.png" alt="Raw and merged read counts for the 54 MiSeq 121 samples" width="900">
</p>

<p align="center">
  <img src="images/miseq121/diversity_by_target_shannon.png" alt="Shannon diversity by target for MiSeq 121" width="900">
</p>

<p align="center">
  <img src="images/miseq121/rarefaction_100nM_samples.png" alt="Rarefaction curves for MiSeq 121 samples selected at 100 nM" width="900">
</p>

### Delphi score distributions

<p align="center">
  <img src="images/miseq121/delphi_psr_score_distribution.png" alt="Delphi PSR score distributions for MiSeq 121" width="900">
</p>

<p align="center">
  <img src="images/miseq121/delphi_sec_score_distribution.png" alt="Delphi SEC score distributions for MiSeq 121" width="900">
</p>

### Pre-selected clone distribution

<p align="center">
  <img src="images/miseq121/preselected_clone_distribution.png" alt="Pre-selected clone distribution by target for MiSeq 121" width="900">
</p>

### Representative log2 fold-change plots

These plots compare clone frequency at 4 nM with 20 nM. Green points have a
Delphi mean score above 0.5.

<p align="center">
  <img src="images/miseq121/fold_change_SLIK2_HUMAN_338-580-hFc_Hole-St-Avi_Block215AFFMAT_4nM_vs_20nM.png" alt="SLIK2 clone log2 fold change from 20 nM to 4 nM" width="900">
</p>

<p align="center">
  <img src="images/miseq121/fold_change_DLL4_HUMAN_25-251-hFc_Hole-St-Avi_Block215AFFMAT_4nM_vs_20nM.png" alt="DLL4 clone log2 fold change from 20 nM to 4 nM" width="900">
</p>

<p align="center">
  <img src="images/miseq121/fold_change_HA-hMRGPRX2_cAV5TSRho_Block218_4nM_vs_20nM.png" alt="MRGPRX2 clone log2 fold change from 20 nM to 4 nM" width="900">
</p>

### Representative SLIK2 sequence logos

The all-clone heavy-chain logo is followed by the CDR1, CDR2, and CDR3 logos
for selected SLIK2 leads.

<p align="center">
  <img src="images/miseq121/sequence_logo_all_clones_SLIK2_HUMAN_338-580-hFc_Hole-St-Avi_Block215AFFMAT_CHAIN_imgt.png" alt="All-clone heavy-chain sequence logo for the MiSeq 121 SLIK2 target" width="900">
</p>

<p align="center">
  <img src="images/miseq121/sequence_logo_lead_SLIK2_HUMAN_338-580-hFc_Hole-St-Avi_Block215AFFMAT_CDR1_imgt.png" alt="Lead CDR1 sequence logo for the MiSeq 121 SLIK2 target" width="900">
</p>

<p align="center">
  <img src="images/miseq121/sequence_logo_lead_SLIK2_HUMAN_338-580-hFc_Hole-St-Avi_Block215AFFMAT_CDR2_imgt.png" alt="Lead CDR2 sequence logo for the MiSeq 121 SLIK2 target" width="900">
</p>

<p align="center">
  <img src="images/miseq121/sequence_logo_lead_SLIK2_HUMAN_338-580-hFc_Hole-St-Avi_Block215AFFMAT_CDR3_imgt.png" alt="Lead CDR3 sequence logo for the MiSeq 121 SLIK2 target" width="900">
</p>

The [MiSeq 121 figure catalog](images/miseq121/README.md) links all 107 figures
embedded in the completed `report.html`: campaign QC, diversity, rarefaction,
Delphi results, fold-change plots, and sequence logos for every reported
target.

## Features

- Paired-end FASTQ quality control, filtering, and merging
- Fab and VHH library definitions with configurable barcode regions
- Mixed-run validation with one library type per target and block
- Primer-bounded amino-acid counting for non-antibody inserts such as ALFA tags
- CDR extraction, ANARCI annotation, clone counting, and frequency calculation
- Target-level aggregation across rounds and selection conditions
- Lead ranking with frequency, enrichment, liability, and repeat checks
- Cross-target clone detection and sample-level contamination summaries
- Shannon, evenness, inverse Simpson, rarefaction, sequence-logo, and
  fold-change plots
- Optional Delphi-based sequence scoring when the model environment is
  available
- HTML and PDF campaign reports plus an interactive Dash review app

## Installation

Clone the repository and create a dedicated Python environment:

```bash
git clone https://github.com/proteininnovation/NGSAbDiscov.git
cd NGSAbDiscov
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Install the command-line tools used by the processing step and set their paths
in `config.yaml`:

```bash
conda install -c bioconda fastp mafft hmmer=3.3.2
```

ANARCI must also be available in the same environment. See the
[ANARCI repository](https://github.com/oxpig/ANARCI) for installation options.

## Input files

Each run needs paired FASTQ files and a sample sheet. New sample sheets require
these columns:

| Column | Description |
| --- | --- |
| `TubeBarcode` | FASTQ tube or index identifier. FASTQ filenames should start with this value. |
| `Sample_Name` | Sample identifier in `target__block__round__arm__condition` format. |
| `library` | Library alias or configured library name, such as `fab`, `fab4`, `vhh`, `standard_fab`, or `vhh_full`. |

Legacy `Sample_ID` and `Description` columns are accepted with a conversion
warning. A sequencing run may contain both Fab and VHH samples, but every
`target + block` group must use one library type.

## Configuration

Start from `config.yaml` or `config_VHH.yaml` and update at least:

- `general.base_dir`
- `general.fastp_path`
- `general.mafft_path`
- `general.previous_antibodies_db`
- `general.output_folder`
- the barcode definitions for the libraries used in the run

Processing, aggregation, lead-selection, repeat-check, reporting, and optional
ML settings live in the same YAML file. Relative paths are resolved from
`general.base_dir`.

## Run the pipeline

Validate the sample sheet and FASTQ pairing before starting a full run:

```bash
python __main__.py validate-sample-sheet \
  --config config.yaml \
  --sample-sheet /path/to/SampleSheet.xlsx \
  --fastq-folder /path/to/Fastq \
  --lib mixed
```

Run all processing, aggregation, lead selection, optional ML scoring, and
report generation in one command:

```bash
python __main__.py run-all \
  --config config.yaml \
  --sample-sheet /path/to/SampleSheet.xlsx \
  --fastq-folder /path/to/Fastq \
  --output-folder results \
  --lib mixed \
  --report-format both
```

Use `--skip-ml` when the optional model environment is unavailable. Use
`--lib fab` or `--lib vhh` to force one library type for the run.

The stages can also be run separately:

```bash
python __main__.py process --config config.yaml --sample-sheet SampleSheet.xlsx --fastq-folder Fastq
python __main__.py combine --config config.yaml --folder results
python __main__.py pick-leads --config config.yaml --folder results
python __main__.py check-repeats --config config.yaml --folder results
python __main__.py ml-prediction --config config.yaml --folder results
python __main__.py generate-plots --folder results --report-format both
```

## Primer-bounded amplicons

Non-antibody inserts should bypass ANARCI, antibody scaffold assignment, repeat
filtering, and Delphi. The configured `alfa_tag` workflow extracts the insert
between the two B216 primers, translates in-frame inserts, and reports
amino-acid counts and frequencies.

```bash
python __main__.py run-amplicon \
  --config config.yaml \
  --sample-sheet /path/to/SampleSheet.xlsx \
  --fastq-folder /path/to/Fastq \
  --workflow alfa_tag \
  --block Block216 \
  --output-folder results_alfa_tag
```

The outputs include `amino_acid_frequencies_long.csv`,
`amino_acid_frequency_matrix.csv`, `amplicon_qc.csv`, and per-sample
nucleotide and amino-acid tables.

## Interactive clone review

Launch the Dash application after generating the target-level lead workbooks:

```bash
python __main__.py clone-app --results-folder /path/to/results
```

The app reads `by_protein/*_final_leads.xlsx` and provides filters, plots, and
tables for reviewing candidate clones.
