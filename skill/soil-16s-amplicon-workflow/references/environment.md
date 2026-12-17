# Environment Setup and Troubleshooting

## Verified environment

The workflow was developed and tested on Windows 11 with PowerShell 7.6, R 4.6.2, and the following components:

| Component | Version / location |
| --- | --- |
| EasyAmplicon | v2.2 (`workflows/EasyAmplicon`) |
| EasyMicrobiome | `workflows/EasyMicrobiome` (Windows binaries in `win/`: usearch 10.0.240, vsearch, seqkit 2.8.0, csvtk 0.30.0) |
| R | 4.6.2 (`runtime/R`), called via ASCII junction `C:\Users\25075\amplicon-runtime` |
| R library | `C:\Users\25075\amplicon-lib` (ASCII path required on Windows) |
| Key R packages | amplicon 2.2.0, microeco 2.5.0, file2meco 1.0.0, phyloseq 1.58.0, vegan 2.7.8, dada2 1.42.0, microbiome 1.36.0, DESeq2 1.54.1, edgeR 5.0.0, ggplot2 4.0.5 |
| Taxonomy database | RDP 16S v18, decompressed to `databases/usearch/rdp_16s_v18.fa` (31.9 MB) |
| Functional reference | Greengenes 97% OTUs, `databases/greengenes/97_otus.fa` (136.6 MB) |

## Windows path handling

R's Windows build and the PNG graphics device fail on absolute paths containing Chinese characters, and native bioinformatics binaries can also mis-handle them. Keep the real files inside the project and create ASCII junctions:

```powershell
cmd /c mklink /J C:\Users\25075\amplicon-project "D:\path\to\16S project"
cmd /c mklink /J C:\Users\25075\amplicon-runtime "D:\path\to\16S project\runtime"
mkdir C:\Users\25075\amplicon-lib
```

Set environment variables if your paths differ from the defaults used by the wrapper:

```powershell
$env:AMPLICON_HOME       = 'C:\Users\25075\amplicon-project'
$env:AMPLICON_WORK_ROOT  = 'C:\Users\25075\amplicon-project'
$env:AMPLICON_RSCRIPT    = 'C:\Users\25075\amplicon-runtime\R\bin\Rscript.exe'
$env:AMPLICON_R_LIB      = 'C:\Users\25075\amplicon-lib'
$env:AMPLICON_BIN_DIR    = 'C:\Users\25075\amplicon-project\workflows\EasyMicrobiome\win'
$env:AMPLICON_RDP_DB     = 'C:\Users\25075\amplicon-project\databases\usearch\rdp_16s_v18.fa'
```

## Reproducing the setup

1. Clone repositories:

```powershell
git clone --depth 1 https://github.com/YongxinLiu/EasyAmplicon.git workflows/EasyAmplicon
git clone --depth 1 https://github.com/YongxinLiu/EasyMicrobiome.git workflows/EasyMicrobiome
git clone --depth 1 https://github.com/ChiLiubio/microeco.git workflows/microeco
git clone --depth 1 https://github.com/ChiLiubio/file2meco.git workflows/file2meco
git clone --depth 1 https://github.com/microbiota/amplicon.git workflows/amplicon
```

2. Decompress `workflows/EasyMicrobiome/usearch/rdp_16s_v18.fa.gz` to `databases/usearch/rdp_16s_v18.fa` and `workflows/EasyMicrobiome/gg/97_otus.fasta.gz` to `databases/greengenes/97_otus.fa`.
3. Install R 4.6.2 for Windows from the CRAN mirror. Install it into an ASCII path, or install to a default path and copy to `runtime/R` behind an ASCII junction. Set `R_LIBS_USER` to an ASCII library directory.
4. Install packages with `scripts/install_R_packages.R` (CRAN mirror `https://mirrors.tuna.tsinghua.edu.cn/CRAN/`, Bioconductor mirror `https://mirrors.tuna.tsinghua.edu.cn/bioconductor`). The script installs Bioconductor packages as Windows binaries where available.
5. Install the two local GitHub packages (`amplicon`, `file2meco`). On Windows, `remotes::install_local()` fails when the source path contains non-ASCII characters; copy the source folders to an ASCII path such as `C:\Users\25075\amplicon-src\` and run installation from there. `file2meco` needs Bioconductor package `rhdf5` first.
6. Verify with `pwsh -NoProfile -File scripts/check_environment.ps1`.

## Non-Windows notes

The orchestration script is PowerShell 7 (`pwsh`) and uses Windows `.exe` binaries from EasyMicrobiome. On Linux or macOS, run the equivalent EasyMicrobiome shell commands or install R, vsearch/usearch, sequencing tools, and the R packages natively; `run_microeco_downstream.R` and `summarize_results.R` are plain R scripts and work unchanged when the paths are ASCII.
