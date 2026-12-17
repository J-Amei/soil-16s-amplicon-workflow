---
name: soil-16s-amplicon-workflow
description: Run soil 16S rRNA amplicon analyses with EasyAmplicon and microeco from paired or single-end FASTQ (or existing feature tables), covering ASV/OTU inference, RDP 16S taxonomy, alpha/beta diversity, differential abundance, soil environmental-factor associations, publication figures, and a Markdown summary report. Use for soil, rhizosphere, or other 16S amplicon datasets that need an EasyAmplicon-based reproducible workflow.
---

# Soil 16S Amplicon Workflow

Turn FASTQ files plus sample metadata into an analyzed, reproducible result directory. Carry the work through validation and a readable summary rather than stopping after setup or a single command.

## Preconditions

- Run `pwsh -NoProfile -File <skill-dir>/scripts/check_environment.ps1 -ProjectHome <workspace>` first (or `scripts\check_environment.ps1` when running inside the full project workspace). If it fails, read `references/environment.md` and fix the missing component before running data.
- `<workspace>` is the directory containing `workflows/EasyMicrobiome` (scripts, `win/*.exe`), `databases/usearch/rdp_16s_v18.fa`, and `runtime/R` (or set `AMPLICON_HOME` / `AMPLICON_WORK_ROOT`, `AMPLICON_RSCRIPT`, `AMPLICON_R_LIB`, `AMPLICON_BIN_DIR`, `AMPLICON_RDP_DB`). When installed as a skill, the wrappers live under `<skill-dir>/scripts/`; `-ProjectHome` points them to the analysis workspace.
- `run_microeco_downstream.R`, `summarize_results.R`, and `check_environment.ps1` must sit next to `run_easyamplicon_core.ps1` (they do in this skill).
- On Windows, avoid non-ASCII paths for R, vsearch/usearch, and PNG devices. Use the ASCII junction described in `references/environment.md`; the wrapper already prefers `C:\Users\25075\amplicon-project` when it exists.

## Input contract

- Raw reads: paired `input/raw/{SampleID}_1.fq.gz` + `{SampleID}_2.fq.gz` (also `_R1/_R2`, `_R1_001`, etc.) or single `{SampleID}.fq.gz`.
- Metadata: tab-delimited `input/metadata/metadata.txt`, first column `SampleID`, a required `Group` column, optional `Description` and numeric soil properties (pH, SOC, TN, TP, AP, moisture, etc.).
- Sample IDs must match FASTQ prefixes and may contain only letters, digits, `_`, `-`; no dots, spaces, or non-ASCII characters.
- Confirm these before running: paired vs single, primer/barcode lengths to strip from the 5' ends (0 if already trimmed), ASV vs OTU, grouping column, requested comparison pairs, and rarefaction depth (0 = minimum sample depth). Never guess strip lengths; derive them from the primer/barcode design or sequencing report.

## Run the workflow

1. Inspect input files and metadata; reject duplicate IDs, missing mates, or malformed sample names early.
2. Run the core pipeline and microeco downstream analysis (`<skill-dir>` is the installed skill folder; inside the full project workspace use `scripts\run_easyamplicon_core.ps1` without `-ProjectHome`):

```powershell
pwsh -NoProfile -File <skill-dir>\scripts\run_easyamplicon_core.ps1 `
  -ProjectHome <workspace> `
  -RawDir input\raw `
  -MetadataFile input\metadata\metadata.txt `
  -OutDir output\EasyAmplicon `
  -Layout paired -FeatureMethod asv `
  -StripLeft 0 -StripRight 0 `
  -RarefyDepth 0 -WithMicroeco
```

Useful switches: `-Layout single`, `-FeatureMethod otu`, `-Comparisons "NPK-CK","M-CK"`, `-SkipRefChimera`, `-SkipPlots`, `-SkipCompare`, `-KeepTemp`.

3. If the user already has a feature table, taxonomy table, and metadata, skip FASTQ processing and run only:

```powershell
$env:R_LIBS_USER = 'C:\Users\25075\amplicon-lib'
& 'C:\Users\25075\amplicon-runtime\R\bin\Rscript.exe' <skill-dir>\scripts\run_microeco_downstream.R `
  --input output\EasyAmplicon\result --output output\EasyAmplicon\result\microeco
```

4. Confirm that `result/otutab.txt`, `result/otus.fa`, `result/taxonomy.txt`, `result/alpha/vegan.txt`, `result/beta/`, `result/tax/`, and (with `-WithMicroeco`) `result/microeco/microeco_summary.txt` exist and are non-empty. `-WithMicroeco` also writes `result/结果摘要.md` via `summarize_results.R`.

## Validation and reporting

- Report the run parameters actually used (layout, strip lengths, ASV/OTU, rarefaction depth, taxonomy database) alongside the results.
- Treat `result/alpha/vegan.txt` as rarefied EasyAmplicon diversity and `microeco/alpha_diversity.csv` as unrarefied microeco diversity; label which one you quote.
- Distinguish edgeR ASV-level hits (default FDR threshold in `level` is 0.2; report strict FDR < 0.05 counts from `compare/*.txt`) from microeco genus-level Wilcoxon results.
- Check `logs/` for real errors. Startup locale warnings (`Setting LC_* failed`) and vsearch merge-failure summaries are expected noise; failed R scripts or missing outputs are not.
- Deliver a concise summary with key numbers, the Markdown report path, figure paths, and any skipped step or limitation.

## Important invariants

- `result/otutab_filter_nonBac.R` keeps Bacteria and Archaea and removes chloroplast/mitochondria; this is for 16S, not fungal ITS. ITS needs UNITE and a different filter.
- `beta_pcoa.R` needs at least 4 samples, `beta_cpcoa.R` at least 3 groups, and edgeR comparisons need at least 2 biological replicates per group. The wrapper skips those cases and reports why.
- Do not overwrite raw data; write to a new `-OutDir` for each run.
- Preserve raw FASTQ and metadata when cleaning intermediate files; `-KeepTemp` keeps large merged/intermediate files.

## Supporting references

- `references/environment.md`: verified software versions, installation and Windows path setup.
- `references/workflow.md`: step-by-step algorithm, parameter meanings, output file schema, and troubleshooting.
- `references/demo_results.md`: benchmark results on the official EasyAmplicon CRA002352 data and microeco `soil_microb` data.

## Scripts

- `scripts/run_easyamplicon_core.ps1`: end-to-end FASTQ-to-results workflow and optional microeco/summary handoff.
- `scripts/run_microeco_downstream.R`: alpha/beta diversity, PERMANOVA, phylum composition, genus Wilcoxon, and soil environmental-factor analysis (Mantel, db-RDA, Spearman heatmap).
- `scripts/summarize_results.R`: builds a Markdown summary from EasyAmplicon and microeco outputs.
- `scripts/check_environment.ps1`: verifies R, packages, external binaries, and RDP database.
- `scripts/install_R_packages.R`: reference installation list for R packages.
