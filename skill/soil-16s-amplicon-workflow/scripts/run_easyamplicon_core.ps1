<#
EasyAmplicon core 16S workflow for this project (Windows PowerShell 7).

Usage examples:
  pwsh -File scripts/run_easyamplicon_core.ps1
  pwsh -File scripts/run_easyamplicon_core.ps1 -Layout single -StripLeft 19 -StripRight 20
  pwsh -File scripts/run_easyamplicon_core.ps1 -RawDir "input\raw" -MetadataFile "input\metadata\metadata.txt"

Input conventions:
  metadata.txt: tab-delimited, first column = SampleID, must contain a "Group" column.
  paired: input/raw/{SampleID}_1.fq.gz and {SampleID}_2.fq.gz (other R1/R2 names also supported).
  single: input/raw/{SampleID}.fq.gz
#>
[CmdletBinding()]
param(
  [string]$RawDir = 'input\raw',
  [string]$MetadataFile = 'input\metadata\metadata.txt',
  [string]$OutDir = 'output\EasyAmplicon',
  [ValidateSet('paired','single')][string]$Layout = 'paired',
  [ValidateSet('asv','otu')][string]$FeatureMethod = 'asv',
  [int]$StripLeft = 0,
  [int]$StripRight = 0,
  [double]$MaxEeRate = 0.01,
  [int]$MinUniqueSize = 10,
  [int]$Threads = 4,
  [int]$RarefyDepth = 0,
  [string[]]$Comparisons = @(),
  [string]$ProjectHome = $env:AMPLICON_HOME,
  [string]$WorkRoot = $env:AMPLICON_WORK_ROOT,
  [string]$RscriptPath = $env:AMPLICON_RSCRIPT,
  [string]$RLibPath = $env:AMPLICON_R_LIB,
  [string]$BinDir = $env:AMPLICON_BIN_DIR,
  [string]$RdpDb = $env:AMPLICON_RDP_DB,
  [switch]$SkipRefChimera,
  [switch]$SkipPlots,
  [switch]$SkipCompare,
  [switch]$WithMicroeco,
  [switch]$KeepTemp
)

$ErrorActionPreference = 'Stop'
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
$Rscript = $RscriptPath
if (-not $RLibPath) {
  $RLibPath = 'C:\Users\25075\amplicon-lib'
  if (-not (Test-Path -LiteralPath $RLibPath)) { $RLibPath = Join-Path $WorkRoot 'runtime\R-library' }
}
$env:R_LIBS_USER = $RLibPath

function Resolve-ProjectPath([string]$p) {
  if ([IO.Path]::IsPathRooted($p)) { return $p }
  return (Join-Path $WorkRoot $p)
}

$rawAbs = Resolve-ProjectPath $RawDir
$metaAbs = Resolve-ProjectPath $MetadataFile
$outAbs = Resolve-ProjectPath $OutDir
if (-not $BinDir) { $BinDir = Join-Path $WorkRoot 'workflows\EasyMicrobiome\win' }
$binDir = $BinDir
$scriptDir = Join-Path $WorkRoot 'workflows\EasyMicrobiome\script'
$vsearch = Join-Path $binDir 'vsearch.exe'
$usearch = Join-Path $binDir 'usearch.exe'
if (-not $RdpDb) { $RdpDb = Join-Path $WorkRoot 'databases\usearch\rdp_16s_v18.fa' }
$rdpDb = $RdpDb

foreach ($exe in @($vsearch, $usearch, $Rscript)) {
  if (-not (Test-Path -LiteralPath $exe)) { throw "找不到程序: $exe" }
}
if (-not (Test-Path -LiteralPath $rawAbs)) { throw "找不到原始数据目录: $rawAbs" }
if (-not (Test-Path -LiteralPath $metaAbs)) { throw "找不到元数据文件: $metaAbs`n请参考 input\metadata\metadata_template.txt 准备" }
if (-not $SkipRefChimera -and -not (Test-Path -LiteralPath $rdpDb)) {
  throw "找不到 RDP 数据库: $rdpDb （可加 -SkipRefChimera 跳过参考去嵌合）"
}

$utf8NoBom = New-Object System.Text.UTF8Encoding($false)
function Write-TextLf([string]$Path, [string]$Text) {
  $Text = $Text.Replace("`r`n", "`n").Replace("`r", "`n")
  [IO.File]::WriteAllText($Path, $Text, $utf8NoBom)
}
function Convert-ToLf([string]$Path) {
  $t = [IO.File]::ReadAllText($Path)
  Write-TextLf $Path $t
}
function Join-BinaryFiles([string[]]$Files, [string]$Dest) {
  $out = [IO.File]::Create($Dest)
  try {
    foreach ($f in $Files) {
      $in = [IO.File]::OpenRead($f)
      try { $in.CopyTo($out) } finally { $in.Dispose() }
    }
  } finally { $out.Dispose() }
}
function Expand-GzipFile([string]$Src, [string]$Dest) {
  $in = [IO.File]::OpenRead($Src)
  $out = [IO.File]::Create($Dest)
  $gz = New-Object IO.Compression.GZipStream($in, [IO.Compression.CompressionMode]::Decompress)
  try {
    $buf = New-Object byte[] 1048576
    while (($n = $gz.Read($buf, 0, $buf.Length)) -gt 0) { $out.Write($buf, 0, $n) }
  } finally { $gz.Dispose(); $out.Dispose(); $in.Dispose() }
}
function Resolve-ReadFile([string]$Dir, [string]$Id, [string]$Read) {
  if ($Read -eq 'single') {
    $cands = @("$Id.fq.gz", "$Id.fastq.gz", "$Id.fq", "$Id.fastq")
  } elseif ($Read -eq 'r1') {
    $cands = @("${Id}_1.fq.gz", "${Id}_1.fastq.gz", "${Id}_R1.fq.gz", "${Id}_R1.fastq.gz", "${Id}_R1_001.fastq.gz", "${Id}_R1_001.fq.gz", "${Id}_1.fq", "${Id}_1.fastq")
  } else {
    $cands = @("${Id}_2.fq.gz", "${Id}_2.fastq.gz", "${Id}_R2.fq.gz", "${Id}_R2.fastq.gz", "${Id}_R2_001.fastq.gz", "${Id}_R2_001.fq.gz", "${Id}_2.fq", "${Id}_2.fastq")
  }
  foreach ($c in $cands) {
    $p = Join-Path $Dir $c
    if (Test-Path -LiteralPath $p) { return $p }
  }
  return $null
}

# ---------- 0. Prepare output directories ----------
foreach ($sub in @('logs','temp','result','result\raw','result\alpha','result\beta','result\tax','result\compare')) {
  New-Item -ItemType Directory -Force -Path (Join-Path $outAbs $sub) | Out-Null
}
$logDir = Join-Path $outAbs 'logs'

function Run-Tool {
  param([string]$Exe, [string[]]$ToolArgs, [string]$LogName)
  $logPath = Join-Path $logDir $LogName
  $display = "$Exe $($ToolArgs -join ' ')"
  Add-Content -LiteralPath $logPath -Value "`n### CMD: $display" -Encoding UTF8
  $old = $ErrorActionPreference
  $ErrorActionPreference = 'Continue'
  & $Exe @ToolArgs *>> $logPath
  $code = $LASTEXITCODE
  $ErrorActionPreference = $old
  if ($code -ne 0) { throw "命令失败 (exit $code): $display`n日志: $logPath" }
}
function Run-Rscript {
  param([string]$ScriptName, [string[]]$ScriptArgs, [string]$LogName, [switch]$BestEffort)
  $scriptPath = Join-Path $scriptDir $ScriptName
  try {
    Run-Tool -Exe $Rscript -ToolArgs (@($scriptPath) + $ScriptArgs) -LogName $LogName
    return $true
  } catch {
    if ($BestEffort) {
      Add-Content -LiteralPath (Join-Path $logDir $LogName) -Value "`nWARN: $($_.Exception.Message)" -Encoding UTF8
      Write-Host "  [warn] $ScriptName 失败，已跳过（详见 logs\$LogName）"
      return $false
    }
    throw
  }
}

Push-Location $outAbs
try {
  # ---------- 1. Metadata & raw files ----------
  Write-Host '[1/11] 检查元数据与原始数据 ...'
  $rawLines = @([IO.File]::ReadAllLines($metaAbs, [Text.Encoding]::UTF8) | Where-Object { $_.Trim() -ne '' })
  if ($rawLines.Count -lt 2) { throw 'metadata.txt 至少需要表头和一行样本' }
  $header = $rawLines[0].TrimStart([char]0xFEFF).TrimEnd("`r") -split "`t"
  $groupIdx = -1
  for ($i = 0; $i -lt $header.Count; $i++) { if ($header[$i].Trim() -ieq 'Group') { $groupIdx = $i; break } }
  if ($groupIdx -lt 0) { throw 'metadata.txt 中必须包含名为 Group 的分组列（第一列为 SampleID）' }

  $rows = @()
  foreach ($line in ($rawLines | Select-Object -Skip 1)) {
    $cols = $line.TrimEnd("`r") -split "`t"
    if ($cols.Count -lt 2) { continue }
    $rows += ,@($cols)
  }
  if ($rows.Count -lt 1) { throw 'metadata.txt 没有有效样本行' }
  $ids = @($rows | ForEach-Object { $_[0].Trim() })
  if (($ids | Sort-Object -Unique).Count -ne $ids.Count) { throw 'metadata.txt 中存在重复的 SampleID' }
  foreach ($id in $ids) {
    if ($id -notmatch '^[A-Za-z0-9_-]+$') { throw "样本名 '$id' 不合规：只能包含字母、数字、下划线和短横线，不能有小数点、空格或中文" }
  }
  $groups = @($rows | ForEach-Object { if ($_.Count -gt $groupIdx) { $_[$groupIdx].Trim() } else { '' } })
  if (($groups | Where-Object { $_ -eq '' }).Count -gt 0) { throw '存在空的 Group 值' }

  $cleanLines = @()
  $cleanLines += ($header -join "`t")
  foreach ($r in $rows) { $cleanLines += ($r -join "`t") }
  Write-TextLf (Join-Path $outAbs 'result\metadata.txt') (($cleanLines -join "`n") + "`n")

  $rawMap = @()
  foreach ($id in $ids) {
    if ($Layout -eq 'paired') {
      $r1 = Resolve-ReadFile $rawAbs $id 'r1'
      $r2 = Resolve-ReadFile $rawAbs $id 'r2'
      if (-not $r1 -or -not $r2) { throw "样本 $id 缺少双端 FASTQ（期望 ${id}_1.fq.gz 和 ${id}_2.fq.gz）" }
      $rawMap += [pscustomobject]@{ Id = $id; R1 = $r1; R2 = $r2 }
    } else {
      $f = Resolve-ReadFile $rawAbs $id 'single'
      if (-not $f) { throw "样本 $id 缺少单端 FASTQ（期望 ${id}.fq.gz）" }
      $rawMap += [pscustomobject]@{ Id = $id; R1 = $f; R2 = $null }
    }
  }
  Write-Host "  样本数: $($ids.Count); 分组: $(($groups | Sort-Object -Unique) -join ', '); 布局: $Layout"

  # ---------- 2. Merge / relabel ----------
  Write-Host '[2/11] 合并双端 / 重命名序列 ...'
  $mergedFiles = @()
  foreach ($item in $rawMap) {
    $id = $item.Id
    $mergedRel = "temp/$id.merged.fq"
    if ($Layout -eq 'paired') {
      Run-Tool $vsearch @('--fastq_mergepairs', $item.R1, '--reverse', $item.R2, '--fastqout', $mergedRel, '--relabel', "$id.") "merge_$id.log"
    } else {
      $tmpFq = Join-Path $outAbs "temp\$id.fq"
      if ($item.R1 -match '\.gz$') { Expand-GzipFile $item.R1 $tmpFq } else { Copy-Item -LiteralPath $item.R1 -Destination $tmpFq -Force }
      Run-Tool $usearch @('-fastx_relabel', "temp/$id.fq", '-fastqout', $mergedRel, '-prefix', "$id.") "relabel_$id.log"
      if (-not $KeepTemp) { Remove-Item -LiteralPath $tmpFq -Force -ErrorAction SilentlyContinue }
    }
    $mf = Join-Path $outAbs $mergedRel
    if (-not (Test-Path -LiteralPath $mf) -or (Get-Item -LiteralPath $mf).Length -eq 0) { throw "样本 $id 合并/重命名失败，输出为空" }
    $mergedFiles += $mf
  }
  $allFq = Join-Path $outAbs 'temp\all.fq'
  Join-BinaryFiles $mergedFiles $allFq
  Write-Host "  合并完成: $([math]::Round((Get-Item $allFq).Length/1MB,1)) MB"

  # ---------- 3. Primer trim & quality filter ----------
  Write-Host '[3/11] 去引物与质量过滤 ...'
  $qcArgs = @('--fastx_filter', 'temp/all.fq', '--fastq_maxee_rate', "$MaxEeRate", '--fastaout', 'temp/filtered.fa')
  if ($StripLeft -gt 0) { $qcArgs += @('--fastq_stripleft', "$StripLeft") }
  if ($StripRight -gt 0) { $qcArgs += @('--fastq_stripright', "$StripRight") }
  Run-Tool $vsearch $qcArgs 'qc_filter.log'
  $filteredPath = Join-Path $outAbs 'temp\filtered.fa'
  if (-not (Test-Path -LiteralPath $filteredPath) -or (Get-Item -LiteralPath $filteredPath).Length -eq 0) { throw '质量过滤后没有序列，检查引物长度/数据质量' }
  $filteredSeqs = (Select-String -LiteralPath $filteredPath -Pattern '^>' -SimpleMatch:$false | Measure-Object).Count
  if ($filteredSeqs -eq 0) { $filteredSeqs = ([IO.File]::ReadAllLines($filteredPath) | Where-Object { $_ -like '>*' }).Count }
  Write-Host "  过滤后序列数: $filteredSeqs"

  # ---------- 4. Dereplicate + ASV/OTU ----------
  Write-Host "[4/11] 去冗余并生成 $($FeatureMethod.ToUpper()) ..."
  Run-Tool $vsearch @('--derep_fulllength', 'temp/filtered.fa', '--minuniquesize', "$MinUniqueSize", '--sizeout', '--relabel', 'Uni_', '--output', 'temp/uniques.fa') 'derep.log'
  if ($FeatureMethod -eq 'asv') {
    Run-Tool $usearch @('-unoise3', 'temp/uniques.fa', '-minsize', "$MinUniqueSize", '-zotus', 'temp/zotus.fa') 'unoise3.log'
    $zotus = [IO.File]::ReadAllText((Join-Path $outAbs 'temp\zotus.fa'))
    Write-TextLf (Join-Path $outAbs 'temp\otus.fa') $zotus.Replace('Zotu', 'ASV_')
  } else {
    Run-Tool $usearch @('-cluster_otus', 'temp/uniques.fa', '-minsize', "$MinUniqueSize", '-otus', 'temp/otus.fa', '-relabel', 'OTU_') 'cluster_otus.log'
  }
  $featureSeqs = ([IO.File]::ReadAllLines((Join-Path $outAbs 'temp\otus.fa')) | Where-Object { $_ -like '>*' }).Count
  if ($featureSeqs -eq 0) { throw '未获得任何 ASV/OTU，检查数据量或降低 -MinUniqueSize' }
  Write-Host "  候选特征数: $featureSeqs"

  # ---------- 5. Reference chimera check ----------
  Write-Host '[5/11] 参考去嵌合 ...'
  if (-not $SkipRefChimera) {
    Run-Tool $vsearch @('--uchime_ref', 'temp/otus.fa', '-db', $rdpDb, '--nonchimeras', 'result/raw/otus.fa') 'uchime_ref.log'
    Convert-ToLf (Join-Path $outAbs 'result\raw\otus.fa')
  } else {
    Copy-Item -LiteralPath (Join-Path $outAbs 'temp\otus.fa') -Destination (Join-Path $outAbs 'result\raw\otus.fa') -Force
  }

  # ---------- 6. Feature table ----------
  Write-Host '[6/11] 构建特征表 ...'
  Run-Tool $vsearch @('--usearch_global', 'temp/filtered.fa', '--db', 'result/raw/otus.fa', '--id', '0.97', '--threads', "$Threads", '--otutabout', 'result/raw/otutab.txt') 'otutab.log'
  Convert-ToLf (Join-Path $outAbs 'result\raw\otutab.txt')

  # ---------- 7. Taxonomy ----------
  Write-Host '[7/11] SINTAX 物种注释（RDP 16S） ...'
  Run-Tool $vsearch @('--sintax', 'result/raw/otus.fa', '--db', $rdpDb, '--sintax_cutoff', '0.1', '--tabbedout', 'result/raw/otus.sintax') 'sintax.log'
  Convert-ToLf (Join-Path $outAbs 'result\raw\otus.sintax')

  # ---------- 8. Remove non-Bacteria/Archaea, chloroplast, mitochondria ----------
  Write-Host '[8/11] 过滤非细菌/古菌、叶绿体、线粒体 ...'
  Run-Rscript 'otutab_filter_nonBac.R' @('--input', 'result/raw/otutab.txt', '--taxonomy', 'result/raw/otus.sintax', '--output', 'result/otutab.txt', '--stat', 'result/raw/otutab_nonBac.stat', '--discard', 'result/raw/otus.sintax.discard') 'filter_nonBac.log' | Out-Null
  $otutabPath = Join-Path $outAbs 'result\otutab.txt'
  if (-not (Test-Path -LiteralPath $otutabPath)) { throw 'otutab_filter_nonBac.R 未生成 result/otutab.txt' }
  $tabLines = @([IO.File]::ReadAllLines($otutabPath) | Where-Object { $_.Trim() -ne '' })
  $featureIds = @($tabLines | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[0].TrimStart('#') })
  if ($featureIds.Count -eq 0) { throw '过滤后特征表为空（可能读长/数据库不适配或注释为 None）' }
  Write-TextLf (Join-Path $outAbs 'result\otutab.id') (($featureIds -join "`n") + "`n")

  Run-Tool $usearch @('-fastx_getseqs', 'result/raw/otus.fa', '-labels', 'result/otutab.id', '-fastaout', 'result/otus.fa') 'otus_filter.log'
  $sintaxMap = @{}
  foreach ($l in [IO.File]::ReadAllLines((Join-Path $outAbs 'result\raw\otus.sintax'))) {
    if ($l.Trim() -eq '') { continue }
    $p = $l -split "`t"
    $sintaxMap[$p[0]] = $l
  }
  $filteredSintax = @($featureIds | ForEach-Object { if ($sintaxMap.ContainsKey($_)) { $sintaxMap[$_] } })
  Write-TextLf (Join-Path $outAbs 'result\otus.sintax') (($filteredSintax -join "`n") + "`n")
  Run-Tool $usearch @('-otutab_stats', 'result/otutab.txt', '-output', 'result/otutab.stat') 'otutab_stats.log'
  Write-Host "  保留特征数: $($featureIds.Count)"

  # ---------- 9. Rarefaction, alpha & beta diversity ----------
  Write-Host '[9/11] 抽平、α/β 多样性 ...'
  $sampleTotals = @()
  $hdr = $tabLines[0] -split "`t"
  for ($c = 1; $c -lt $hdr.Count; $c++) {
    $sum = 0L
    foreach ($l in ($tabLines | Select-Object -Skip 1)) {
      $vals = $l -split "`t"
      if ($c -lt $vals.Count -and $vals[$c] -ne '') { $sum += [long]$vals[$c] }
    }
    $sampleTotals += $sum
  }
  $minDepth = ($sampleTotals | Measure-Object -Minimum).Minimum
  if ($minDepth -le 0) { throw '存在测序深度为 0 的样本' }
  $depthUsed = $RarefyDepth
  if ($depthUsed -le 0) { $depthUsed = [int]$minDepth }
  if ($depthUsed -gt $minDepth) { throw "RarefyDepth=$depthUsed 超过最小样本深度 $minDepth" }
  Write-Host "  抽平深度: $depthUsed (最小样本深度 $minDepth)"

  Run-Rscript 'otutab_rare.R' @('--input', 'result/otutab.txt', '--depth', "$depthUsed", '--seed', '1', '--normalize', 'result/otutab_rare.txt', '--output', 'result/alpha/vegan.txt') 'rarefy.log' | Out-Null
  Run-Tool $usearch @('-otutab_stats', 'result/otutab_rare.txt', '-output', 'result/otutab_rare.stat') 'otutab_rare_stats.log'
  Run-Tool $usearch @('-alpha_div', 'result/otutab_rare.txt', '-output', 'result/alpha/alpha.txt') 'alpha_div.log'
  Run-Tool $usearch @('-alpha_div_rare', 'result/otutab_rare.txt', '-output', 'result/alpha/alpha_rare.txt', '-method', 'without_replacement') 'alpha_rare.log'
  $alphaRarePath = Join-Path $outAbs 'result\alpha\alpha_rare.txt'
  if (Test-Path -LiteralPath $alphaRarePath) {
    $lines = ([IO.File]::ReadAllText($alphaRarePath)).Replace("`r", '').TrimEnd("`n") -split "`n"
    $fixed = foreach ($l in $lines) { (($l -split "`t") | ForEach-Object { if ($_ -eq '-') { '0.0' } else { $_ } }) -join "`t" }
    Write-TextLf $alphaRarePath (($fixed -join "`n") + "`n")
  }
  Run-Tool $usearch @('-cluster_agg', 'result/otus.fa', '-treeout', 'result/otus.tree') 'cluster_agg.log'
  Run-Tool $usearch @('-beta_div', 'result/otutab_rare.txt', '-tree', 'result/otus.tree', '-filename_prefix', 'result/beta/') 'beta_div.log'

  # ---------- 10. Taxonomy summary tables ----------
  Write-Host '[10/11] 物种注释汇总表 ...'
  $tax2 = New-Object System.Collections.Generic.List[string]
  $tax8 = New-Object System.Collections.Generic.List[string]
  $tax8.Add("OTUID`tKingdom`tPhylum`tClass`tOrder`tFamily`tGenus`tSpecies")
  foreach ($l in $filteredSintax) {
    $p = $l -split "`t"
    if ($p.Count -lt 4) { continue }
    $id = $p[0]
    $rawTax = $p[3].Trim()
    $t = $rawTax
    if ($t -match '^d:') { $t = 'k:' + $t.Substring(2) }
    $t = $t.Replace(':', '__').Replace(',', ';').Replace('"', '')
    $tax2.Add("$id`t$t")
    $vals = @{ k = 'Unassigned'; p = 'Unassigned'; c = 'Unassigned'; o = 'Unassigned'; f = 'Unassigned'; g = 'Unassigned'; s = 'Unassigned' }
    foreach ($seg in ($t -split ';')) {
      if ($seg -match '^([kpcofgs])__(.*)$') { $vals[$Matches[1]] = $Matches[2] }
    }
    $tax8.Add((@($id, $vals.k, $vals.p, $vals.c, $vals.o, $vals.f, $vals.g, $vals.s) -join "`t"))
  }
  Write-TextLf (Join-Path $outAbs 'result\taxonomy2.txt') (($tax2 -join "`n") + "`n")
  Write-TextLf (Join-Path $outAbs 'result\taxonomy.txt') (($tax8 -join "`n") + "`n")
  foreach ($rank in 'p','c','o','f','g') {
    $sumRel = "result/tax/sum_${rank}.txt"
    Run-Tool $usearch @('-sintax_summary', 'result/otus.sintax', '-otutabin', 'result/otutab_rare.txt', '-rank', $rank, '-output', $sumRel) "sintax_summary_$rank.log"
    $sumPath = Join-Path $outAbs $sumRel
    if (Test-Path -LiteralPath $sumPath) {
      $txt = [IO.File]::ReadAllText($sumPath)
      $txt = $txt.Replace('(', '').Replace(')', '').Replace('"', '').Replace('#', '').Replace('/Chloroplast', '').Replace('/Mitochondria', '')
      Write-TextLf $sumPath $txt
    }
  }

  # ---------- 11. R downstream plots & comparisons ----------
  if (-not $SkipPlots) {
    Write-Host '[11/11] R 多样性与物种组成作图 ...'
    Run-Rscript 'otu_mean.R' @('--input', 'result/otutab.txt', '--metadata', 'result/metadata.txt', '--group', 'Group', '--thre', '0', '--scale', 'TRUE', '--zoom', '100', '--all', 'TRUE', '--type', 'mean', '--output', 'result/otutab_mean.txt') 'otu_mean.log' -BestEffort | Out-Null

    $veganPath = Join-Path $outAbs 'result\alpha\vegan.txt'
    if (Test-Path -LiteralPath $veganPath) {
      $firstLine = (Get-Content -LiteralPath $veganPath -TotalCount 1) -split "`t"
      for ($i = 1; $i -lt $firstLine.Count; $i++) {
        $idx = $firstLine[$i].Trim()
        if (-not $idx) { continue }
        Run-Rscript 'alpha_boxplot.R' @('--alpha_index', $idx, '--input', 'result/alpha/vegan.txt', '--design', 'result/metadata.txt', '--group', 'Group', '--output', 'result/alpha/', '--width', '89', '--height', '59') "alpha_boxplot_$idx.log" -BestEffort | Out-Null
      }
      $tukey = Join-Path $outAbs 'alpha_boxplot_TukeyHSD.txt'
      if (Test-Path -LiteralPath $tukey) { Move-Item -LiteralPath $tukey -Destination (Join-Path $outAbs 'result\alpha\alpha_boxplot_TukeyHSD.txt') -Force }
    }
    Run-Rscript 'alpha_barplot.R' @('--alpha_index', 'richness', '--input', 'result/alpha/vegan.txt', '--design', 'result/metadata.txt', '--group', 'Group', '--output', 'result/alpha/', '--width', '89', '--height', '59') 'alpha_barplot.log' -BestEffort | Out-Null
    if (Test-Path -LiteralPath (Join-Path $outAbs 'result\alpha\alpha_rare.txt')) {
      Run-Rscript 'alpha_rare_curve.R' @('--input', 'result/alpha/alpha_rare.txt', '--design', 'result/metadata.txt', '--group', 'Group', '--output', 'result/alpha/', '--width', '120', '--height', '59') 'alpha_rare_curve.log' -BestEffort | Out-Null
    }

    $bray = Join-Path $outAbs 'result\beta\bray_curtis.txt'
    $uniqGroupCount = @($groups | Sort-Object -Unique).Count
    if ((Test-Path -LiteralPath $bray) -and ($ids.Count -ge 4)) {
      Run-Rscript 'beta_pcoa.R' @('--input', 'result/beta/bray_curtis.txt', '--design', 'result/metadata.txt', '--group', 'Group', '--label', 'FALSE', '--width', '89', '--height', '59', '--output', 'result/beta/bray_curtis.pcoa.pdf') 'beta_pcoa.log' -BestEffort | Out-Null
      $pcoaStat = Join-Path $outAbs 'beta_pcoa_stat.txt'
      if (Test-Path -LiteralPath $pcoaStat) { Move-Item -LiteralPath $pcoaStat -Destination (Join-Path $outAbs 'result\beta\beta_pcoa_stat.txt') -Force }
    } else {
      Write-Host '  [info] 样本数不足 4 个，跳过 PCoA（脚本需要至少 4 个样本）'
    }
    if ((Test-Path -LiteralPath $bray) -and ($uniqGroupCount -ge 3)) {
      Run-Rscript 'beta_cpcoa.R' @('--input', 'result/beta/bray_curtis.txt', '--design', 'result/metadata.txt', '--group', 'Group', '--output', 'result/beta/bray_curtis.cpcoa.pdf', '--width', '89', '--height', '59') 'beta_cpcoa.log' -BestEffort | Out-Null
    } elseif ($uniqGroupCount -lt 3) {
      Write-Host '  [info] 分组少于 3 组，跳过 CPCoA（CPCoA 脚本要求至少 3 个分组）'
    }
    foreach ($rank in 'p','c','o','f','g') {
      $sumPath = Join-Path $outAbs "result\tax\sum_$rank.txt"
      if (Test-Path -LiteralPath $sumPath) {
        Run-Rscript 'tax_stackplot.R' @('--input', "result/tax/sum_$rank.txt", '--design', 'result/metadata.txt', '--group', 'Group', '--output', "result/tax/sum_$rank.stackplot", '--legend', '8', '--width', '89', '--height', '59') "tax_stackplot_$rank.log" -BestEffort | Out-Null
      }
    }
  } else {
    Write-Host '[11/11] 已跳过作图（-SkipPlots）'
  }

  if (-not $SkipCompare) {
    $uniqGroups = @($groups | Sort-Object -Unique)
    $pairs = @()
    if ($Comparisons.Count -gt 0) { $pairs = $Comparisons }
    elseif ($uniqGroups.Count -eq 2) { $pairs = @("$($uniqGroups[1])-$($uniqGroups[0])") }
    elseif ($uniqGroups.Count -gt 2 -and $uniqGroups.Count -le 5) {
      for ($i = 0; $i -lt $uniqGroups.Count; $i++) { for ($j = $i + 1; $j -lt $uniqGroups.Count; $j++) { $pairs += "$($uniqGroups[$j])-$($uniqGroups[$i])" } }
    } elseif ($uniqGroups.Count -gt 5) { $pairs = @("$($uniqGroups[1])-$($uniqGroups[0])") }
    $groupCounts = @{}
    foreach ($g in $groups) { if ($groupCounts.ContainsKey($g)) { $groupCounts[$g]++ } else { $groupCounts[$g] = 1 } }
    foreach ($pair in $pairs) {
      $parts = $pair -split '-', 2
      if ($parts.Count -ne 2 -or -not $groupCounts.ContainsKey($parts[0]) -or -not $groupCounts.ContainsKey($parts[1])) {
        Write-Host "  [info] 跳过比较 $pair：无法解析组名或组不存在"
        continue
      }
      if ($groupCounts[$parts[0]] -lt 2 -or $groupCounts[$parts[1]] -lt 2) {
        Write-Host "  [info] 跳过比较 $pair：edgeR 要求每组至少有 2 个生物学重复"
        continue
      }
      $ok = Run-Rscript 'compare.R' @('--input', 'result/otutab.txt', '--design', 'result/metadata.txt', '--group', 'Group', '--compare', $pair, '--threshold', '0.1', '--method', 'edgeR', '--pvalue', '0.05', '--fdr', '0.2', '--output', 'result/compare/') "compare_$($pair -replace '[^A-Za-z0-9_-]','_').log" -BestEffort
      $cmpFile = Join-Path $outAbs "result\compare\$pair.txt"
      if ($ok -and (Test-Path -LiteralPath $cmpFile)) {
        Run-Rscript 'compare_volcano.R' @('--input', "result/compare/$pair.txt", '--output', "result/compare/$pair.volcano.pdf", '--width', '89', '--height', '59') "compare_volcano_$($pair -replace '[^A-Za-z0-9_-]','_').log" -BestEffort | Out-Null
      }
    }
  }

  # ---------- Summary ----------
  $summary = @()
  $summary += "EasyAmplicon core 分析摘要"
  $summary += "运行时间: $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')"
  $summary += "布局: $Layout; 特征方法: $FeatureMethod; 去引物长度: left=$StripLeft right=$StripRight; MaxEE_rate=$MaxEeRate"
  $summary += "样本数: $($ids.Count); 分组: $(($groups | Sort-Object -Unique) -join ', ')"
  $summary += "过滤后序列数: $filteredSeqs"
  $summary += "保留特征数(ASV/OTU): $($featureIds.Count)"
  $summary += "抽平深度: $depthUsed (最小样本深度 $minDepth)"
  $summary += ""
  $summary += "主要结果文件:"
  $summary += "  result/otutab.txt          特征表 (reads counts)"
  $summary += "  result/otutab_rare.txt     抽平特征表"
  $summary += "  result/otus.fa             代表序列 FASTA"
  $summary += "  result/otus.sintax         SINTAX 注释"
  $summary += "  result/taxonomy.txt        8列物种表"
  $summary += "  result/alpha/vegan.txt     α多样性指数"
  $summary += "  result/alpha/*.pdf         α多样性图"
  $summary += "  result/beta/               距离矩阵与 PCoA 图"
  $summary += "  result/tax/sum_*.txt       各分类级汇总"
  $summary += "  result/compare/            差异分析结果"
  Write-TextLf (Join-Path $outAbs 'result\analysis_summary.txt') (($summary -join "`n") + "`n")
  Write-Host ''
  Write-Host (($summary -join "`n"))

  if ($WithMicroeco) {
    Write-Host ''
    Write-Host 'Running microeco downstream analysis ...'
    $microScript = Join-Path $PSScriptRoot 'run_microeco_downstream.R'
    $microInput = (Join-Path $outAbs 'result') -replace '\\', '/'
    $microOutput = (Join-Path $outAbs 'result\microeco') -replace '\\', '/'
    $microLog = Join-Path $logDir 'microeco_downstream.log'
    $env:R_LIBS_USER = $RLibPath
    $old = $ErrorActionPreference
    $ErrorActionPreference = 'Continue'
    & $Rscript $microScript --input $microInput --output $microOutput *> $microLog
    $microCode = $LASTEXITCODE
    $ErrorActionPreference = $old
    if ($microCode -ne 0) {
      Write-Host "[warn] microeco 下游分析失败，详见 $microLog"
    } else {
      Write-Host "microeco 结果目录: $(Join-Path $outAbs 'result\microeco')"
      $summaryScript = Join-Path $PSScriptRoot 'summarize_results.R'
      $summaryTmp = (Join-Path $outAbs 'result\summary_zh.md') -replace '\\', '/'
      $summaryLog = Join-Path $logDir 'summarize_results.log'
      $ErrorActionPreference = 'Continue'
      & $Rscript $summaryScript --input $microInput --output $summaryTmp *> $summaryLog
      $summaryCode = $LASTEXITCODE
      $ErrorActionPreference = $old
      if ($summaryCode -eq 0 -and (Test-Path -LiteralPath (Join-Path $outAbs 'result\summary_zh.md'))) {
        Move-Item -LiteralPath (Join-Path $outAbs 'result\summary_zh.md') -Destination (Join-Path $outAbs 'result\结果摘要.md') -Force
        Write-Host "中文结果摘要: $(Join-Path $outAbs 'result\结果摘要.md')"
      } else {
        Write-Host "[warn] 结果摘要生成失败，详见 $summaryLog"
      }
    }
  }

  if (-not $KeepTemp) {
    Get-ChildItem -LiteralPath (Join-Path $outAbs 'temp') -File -ErrorAction SilentlyContinue | Where-Object { $_.Extension -in '.fq','.fa' } | Remove-Item -Force -ErrorAction SilentlyContinue
  }
  Write-Host ''
  Write-Host "完成。结果目录: $outAbs"
} catch {
  Write-Host ''
  Write-Host "分析失败: $($_.Exception.Message)"
  exit 1
} finally {
  Pop-Location
}
