# Benchmark Results on Official Demo Datasets

These runs validate the workflow end to end; full figures and tables are published on the GitHub Pages site at https://j-amei.github.io/soil-16s-amplicon-workflow/ and stored in `demo/` of the workspace. Source repository: https://github.com/J-Amei/soil-16s-amplicon-workflow

## 1. EasyAmplicon official test data — GSA CRA002352

- Source: Genome Sequence Archive `CRA002352` ("A simple 16S amplicon project for pipeline test", EasyAmplicon / EasyMicrobiome paper).
- Design: 18 Illumina HiSeq 2500 paired-end 250 bp samples, 50,000 read pairs per sample; groups WT, KO, OE with 6 replicates each.
- Run: paired, ASV (UNOISE3), `-StripLeft 29 -StripRight 18`, `MaxEeRate=0.01`, RDP 16S v18, rarefaction depth 10,000.
- Key outputs: 761,435 filtered reads; 2,920 candidate ASVs; 2,607 retained ASVs; minimum sample depth 31,506 reads.
- Alpha diversity means (microeco, unrarefied): Observed KO 1971.5 / OE 2242.5 / WT 2138; Shannon KO 5.84 / OE 6.237 / WT 5.922; Kruskal-Wallis P = 0.0043 (Observed), 0.0222 (Shannon).
- Beta diversity: Bray-Curtis PERMANOVA group R² = 0.2848, F = 2.987, P = 0.001; PCo1 25.6%, PCo2 11.9%.
- Differential ASVs (edgeR, FDR < 0.05): OE-KO 29 (10 enriched, 19 decreased); WT-KO 15 (5 enriched, 10 decreased); WT-OE 4 (0 enriched, 4 decreased).
- Genus Wilcoxon (microeco, 447 genera): 0 significant at FDR < 0.05.
- Outputs: `demo/official_CRA002352/output/result/` (see `结果摘要.md`).

## 2. microeco built-in farmland dataset — `soil_microb`

- Source: `microeco` R package dataset `soil_microb` (maize field soil/rhizosphere, crop rotation and fertilization trial, DOI: 10.1007/s11104-024-06847-9).
- Design: 90 prokaryotic 16S samples, 1,245 features; 3 compartments (Bulk soil, Rhizosphere, Endophyte) × 3 fertilizations (CK, NPK, NPKS) × 2 croppings (CC, RC).
- Alpha Shannon means: Bulk soil 6.40 > Rhizosphere 5.82 >> Endophyte 2.62 (Kruskal-Wallis P = 1.8e-17).
- PERMANOVA: Compartment R² = 64.9%, P = 0.001; within Bulk soil, Fertilization R² = 46.3%, P = 0.001, Cropping R² = 2.3%, P = 0.618.
- Genus Wilcoxon (FDR < 0.05): 72 differential genera for Bulk soil–Rhizosphere, 79 for Bulk soil–Endophyte, 79 for Rhizosphere–Endophyte.
- Outputs: `demo/microeco_soil_microb/output/`.

These numbers are benchmark expectations, not values to force on new user data; rerun the scripts for each dataset and report its own parameters and results.
