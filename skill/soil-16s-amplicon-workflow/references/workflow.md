# Workflow Details and Output Schema

## Core pipeline steps

The PowerShell wrapper implements the EasyAmplicon 2 short-read workflow with explicit logging:

1. Validate metadata (`SampleID` first column, required `Group`, unique ASCII IDs) and resolve FASTQ mates.
2. Merge paired-end reads with `vsearch --fastq_mergepairs` (or relabel single-end reads with `usearch -fastx_relabel`) and concatenate to `temp/all.fq`.
3. Strip 5' bases with `vsearch --fastx_filter --fastq_stripleft/--fastq_stripright` and filter by `--fastq_maxee_rate` (default 0.01) to `temp/filtered.fa`.
4. Dereplicate with `vsearch --derep_fulllength --minuniquesize 10`, then infer ASVs with `usearch -unoise3` (or cluster 97% OTUs with `usearch -cluster_otus`).
5. Optional reference-based chimera check with `vsearch --uchime_ref` against RDP 16S v18 (default on).
6. Build the feature table with `vsearch --usearch_global --id 0.97`.
7. Assign taxonomy with `vsearch --sintax` against RDP 16S v18 (cutoff 0.1).
8. Filter to Bacteria/Archaea and remove chloroplast/mitochondria with `otutab_filter_nonBac.R`; subset representative sequences and taxonomy accordingly.
9. Rarefy with `otutab_rare.R` (vegan), compute alpha diversity with `usearch -alpha_div`, rarefaction curves with `usearch -alpha_div_rare`, and Bray-Curtis/Jaccard/Euclidean/UniFrac matrices with `usearch -beta_div`.
10. Build 2-column and 8-column taxonomy tables and per-rank summaries (`sum_p/c/o/f/g.txt`) with `usearch -sintax_summary`.
11. Run EasyAmplicon R plots (`otu_mean.R`, `alpha_boxplot.R`, `alpha_barplot.R`, `alpha_rare_curve.R`, `beta_pcoa.R`, `beta_cpcoa.R`, `tax_stackplot.R`) and edgeR differential analysis (`compare.R`, `compare_volcano.R`) as best-effort steps with per-step logs.

`-WithMicroeco` then runs `run_microeco_downstream.R` and `summarize_results.R`.

## Parameter guide

| Parameter | Default | Notes |
| --- | --- | --- |
| `-Layout` | `paired` | `single` reads must be `.fq.gz` named `{SampleID}.fq.gz` |
| `-FeatureMethod` | `asv` | `otu` uses 97% `cluster_otus` |
| `-StripLeft` / `-StripRight` | `0` | Bases to remove from both ends after merging (include barcode if present on left). For the CRA002352 test data: `29` and `18` |
| `-MaxEeRate` | `0.01` | vsearch expected-error filter |
| `-MinUniqueSize` | `10` | Minimum dereplicated abundance; lower for shallow data |
| `-Threads` | `4` | vsearch threads |
| `-RarefyDepth` | `0` (auto = min sample depth) | Must not exceed the smallest library; typical soil studies use a round value near the minimum |
| `-Comparisons` | auto | e.g. `"NPK-CK","M-CK"`; auto uses two-group comparison or all pairs up to 5 groups |
| `-WithMicroeco` | off | Runs microeco downstream analysis and Chinese Markdown summary |

## Output structure

```text
<OutDir>/
  logs/                          per-step logs (check for real errors)
  temp/                          intermediate files (large .fq/.fa removed unless -KeepTemp)
  result/
    metadata.txt                 cleaned metadata used by all R steps
    otutab.txt                   count table (first col feature ID)
    otutab_rare.txt              rarefied count table
    otus.fa / otus.sintax        representative sequences / SINTAX output
    taxonomy.txt / taxonomy2.txt 8-column / 2-column taxonomy
    alpha/vegan.txt              rarefied alpha indices
    alpha/alpha_rare.txt         rarefaction richness
    alpha/*.pdf                  alpha plots and Tukey HSD table
    beta/*.txt                   distance matrices
    beta/*.pcoa.pdf / *.cpcoa.pdf
    tax/sum_p|c|o|f|g.txt        per-rank summaries
    compare/<pair>.txt           edgeR results (log2FC, FDR, level, means)
    compare/<pair>.volcano.pdf
    microeco/                    alpha_diversity.csv, beta_PERMANOVA.csv, plots, diff_genus_wilcox.csv, env_*.csv/png/pdf
    结果摘要.md                  generated Markdown report
```

## Troubleshooting signals

- `候选特征数: 0` or empty `otutab.txt`: wrong strip lengths, too few reads, or too strict `MinUniqueSize`.
- `保留特征数` is very low relative to candidates: check whether the amplicon is bacterial 16S (the filter requires Bacteria/Archaea).
- `beta_pcoa.R` fails with `k must be in {1, 2, .. n-1}`: fewer than 4 samples; `beta_cpcoa.R` reports fewer than 3 groups.
- `compare.R` fails with `rowMeans(A_norm)` or edgeR dispersion errors: fewer than 2 replicates in a group.
- R/PNG errors mentioning invalid path: run through the ASCII junction or set the `AMPLICON_*` environment variables.
- Locale startup warnings (`Setting LC_COLLATE=C.UTF-8 failed`) do not affect results.

## Soil-specific reminders

- Check extraction/PCR negative controls and sequencing depth; `decontam` is not part of the default core script and should be added for low-biomass soil/rhizosphere samples.
- Combine alpha/beta metrics with treatment design and soil properties; avoid claiming causality from correlation/Mantel tests alone.
- Rarefaction is a sensitivity choice: report unrarefied/CLR-based robustness checks for differential abundance when appropriate.
