<#
Check the runtime environment for the soil 16S rRNA workflow.
Usage: pwsh -File scripts/check_environment.ps1
#>
[CmdletBinding()]
param(
  [string]$ProjectHome = $env:AMPLICON_HOME,
  [string]$WorkRoot = $env:AMPLICON_WORK_ROOT,
  [string]$RscriptPath = $env:AMPLICON_RSCRIPT,
  [string]$RLibPath = $env:AMPLICON_R_LIB,
  [string]$BinDir = $env:AMPLICON_BIN_DIR,
  [string]$RdpDb = $env:AMPLICON_RDP_DB
)

$ErrorActionPreference = 'Continue'
$ProjectRoot = if ($ProjectHome) { (Resolve-Path -LiteralPath $ProjectHome).Path } else { (Resolve-Path (Join-Path $PSScriptRoot '..')).Path }
if (-not $WorkRoot) {
  $WorkRoot = $ProjectRoot
  $Junction = 'C:\Users\25075\amplicon-project'
  if (Test-Path -LiteralPath $Junction) { $WorkRoot = $Junction }
}
if (-not $RscriptPath) {
  $RscriptPath = 'C:\Users\25075\amplicon-runtime\R\bin\Rscript.exe'
  if (-not (Test-Path -LiteralPath $RscriptPath)) { $RscriptPath = Join-Path $WorkRoot 'runtime\R\bin\Rscript.exe' }
}
if (-not $RLibPath) {
  $RLibPath = 'C:\Users\25075\amplicon-lib'
  if (-not (Test-Path -LiteralPath $RLibPath)) { $RLibPath = Join-Path $WorkRoot 'runtime\R-library' }
}
if (-not $BinDir) { $BinDir = Join-Path $WorkRoot 'workflows\EasyMicrobiome\win' }
if (-not $RdpDb) { $RdpDb = Join-Path $WorkRoot 'databases\usearch\rdp_16s_v18.fa' }

$rows = New-Object System.Collections.Generic.List[object]
function Add-Check([string]$Name, [bool]$Ok, [string]$Detail) {
  $rows.Add([pscustomobject]@{ Component = $Name; Status = if ($Ok) { 'OK' } else { 'MISSING' }; Detail = $Detail })
}

Add-Check 'PowerShell' ($PSVersionTable.PSVersion.Major -ge 7) $PSVersionTable.PSVersion.ToString()
Add-Check 'ProjectRoot' (Test-Path -LiteralPath $ProjectRoot) $ProjectRoot
Add-Check 'Rscript' (Test-Path -LiteralPath $RscriptPath) $RscriptPath
foreach ($exe in 'vsearch.exe', 'usearch.exe', 'seqkit.exe', 'csvtk.exe') {
  $p = Join-Path $BinDir $exe
  Add-Check $exe (Test-Path -LiteralPath $p) $p
}
Add-Check 'RDP_16S_db' (Test-Path -LiteralPath $RdpDb) $RdpDb
Add-Check 'EasyMicrobiome_scripts' (Test-Path -LiteralPath (Join-Path $WorkRoot 'workflows\EasyMicrobiome\script\otutab_filter_nonBac.R')) (Join-Path $WorkRoot 'workflows\EasyMicrobiome\script')

if (Test-Path -LiteralPath $RscriptPath) {
  $env:R_LIBS_USER = $RLibPath
  $old = $ErrorActionPreference
  $ErrorActionPreference = 'Continue'
  $pkgOut = & $RscriptPath -e 'pkgs <- c("amplicon","microeco","file2meco","phyloseq","vegan","ggplot2","dada2"); for (p in pkgs) cat(p, if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "MISSING", "\n")' 2>$null
  $ErrorActionPreference = $old
  foreach ($line in $pkgOut) {
    $parts = ($line.Trim() -split '\s+', 2)
    if ($parts.Count -eq 2) { Add-Check ("R_pkg_" + $parts[0]) ($parts[1] -ne 'MISSING') $parts[1] }
  }
} else {
  Add-Check 'R_packages' $false 'Rscript not found'
}

$rows | Format-Table -AutoSize
$missing = @($rows | Where-Object Status -eq 'MISSING')
if ($missing.Count -gt 0) {
  Write-Host "环境不完整，缺失项: $(($missing | ForEach-Object Component) -join ', ')"
  exit 1
}
Write-Host '环境检查通过。'
