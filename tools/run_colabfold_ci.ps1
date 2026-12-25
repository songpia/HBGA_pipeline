#!/usr/bin/env pwsh
<#
.SYNOPSIS
  在本地驱动 GitHub Actions 上的 ColabFold 建模流水线，无需打开网页、无需本机 GPU。

.DESCRIPTION
  run      触发 colabfold-fold.yml（workflow_dispatch）并记住 run id
  status   查看指定/最近一次 run 的 job 状态
  logs     下载各 job 日志到 .ci_logs/run-<id>/
  download 下载各株 artifact 到 .ci_artifacts/run-<id>/ 并解包
  all      run -> 等待 -> logs -> download -> 本地 ingest（pLDDT 统计 + 模型落位）

.EXAMPLE
  powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_colabfold_ci.ps1 -Action all -Strain 23511021

.EXAMPLE
  powershell -NoProfile -ExecutionPolicy Bypass -File tools\run_colabfold_ci.ps1 -Action all
#>
[CmdletBinding()]
param(
    [ValidateSet('run', 'status', 'logs', 'download', 'all')]
    [string]$Action = 'all',

    # 留空=三株全跑；可写 23511021 或 208162,23511021
    [string]$Strain = '',

    [string]$MsaMode = 'single_sequence',
    [string]$ModelType = 'alphafold2_ptm',
    [string]$NumRecycle = '2',
    [string]$NumModels = '1',

    # 0 表示使用最近一次 run
    [long]$RunId = 0,

    [int]$PollSeconds = 60,
    [int]$TimeoutMinutes = 320,

    [string]$Owner = 'songpia',
    [string]$Repo = 'HBGA_pipeline',
    [string]$Workflow = 'colabfold-fold.yml',
    [string]$Ref = 'main'
)

$ErrorActionPreference = 'Stop'

$RepoRoot = Split-Path -Parent $PSScriptRoot
$StateDir = Join-Path $RepoRoot '.ci_state'
$LogDir   = Join-Path $RepoRoot '.ci_logs'
$ArtDir   = Join-Path $RepoRoot '.ci_artifacts'
$StateFile = Join-Path $StateDir 'last_colabfold_run.txt'

function Ensure-Dir {
    param([string]$Path)
    try {
        New-Item -ItemType Directory -Force -Path $Path -ErrorAction Stop | Out-Null
        return $Path
    } catch {
        $fallback = Join-Path ([System.IO.Path]::GetTempPath()) ("colabfold-ci\" + (Split-Path -Leaf $Path))
        New-Item -ItemType Directory -Force -Path $fallback -ErrorAction Stop | Out-Null
        Write-Host "[ci] $Path 不可写，改用 $fallback"
        return $fallback
    }
}

$StateDir = Ensure-Dir $StateDir
$LogDir   = Ensure-Dir $LogDir
$ArtDir   = Ensure-Dir $ArtDir

function Get-GitHubToken {
    if ($env:GITHUB_TOKEN) { return $env:GITHUB_TOKEN }
    if ($env:GH_TOKEN) { return $env:GH_TOKEN }

    # 复用 git credential helper；Windows PowerShell 5.1 下必须走临时文件 + cmd 重定向
    $probeFile = Join-Path ([System.IO.Path]::GetTempPath()) 'colabfold_ci_gitcred.txt'
    "protocol=https`nhost=github.com`n" | Set-Content -Path $probeFile -NoNewline -Encoding ascii

    $oldEap = $ErrorActionPreference
    $ErrorActionPreference = 'Continue'
    try {
        $out = cmd /c "git credential fill < ""$probeFile"" 2>nul"
    } finally {
        $ErrorActionPreference = $oldEap
        Remove-Item -LiteralPath $probeFile -Force -ErrorAction SilentlyContinue
    }

    $line = ($out -split "`n") | Where-Object { $_ -match '^password=.' } | Select-Object -First 1
    if (-not $line) {
        throw "拿不到 GitHub token。请设置环境变量 GITHUB_TOKEN，或先执行 gh auth login。"
    }
    return (($line -replace '^password=', '').Trim())
}

function Write-CurlConfig {
    $path = Join-Path ([System.IO.Path]::GetTempPath()) ("colabfold_ci_curl_{0}.cfg" -f [guid]::NewGuid().ToString('N'))
    $line = 'header = "Authorization: Bearer ' + $script:Token + '"'
    $line | Set-Content -Path $path -NoNewline -Encoding ascii
    return $path
}

$script:Token = Get-GitHubToken

function Invoke-Api {
    param(
        [string]$Method = 'GET',
        [string]$Path,
        [object]$Body
    )
    $uri = "https://api.github.com$Path"
    $headers = @{
        Authorization          = "Bearer $script:Token"
        Accept                 = 'application/vnd.github+json'
        'X-GitHub-Api-Version' = '2022-11-28'
        'User-Agent'           = 'doubao-colabfold-ci'
    }
    try {
        if ($null -ne $Body) {
            $json = $Body | ConvertTo-Json -Depth 8 -Compress
            return Invoke-RestMethod -Method $Method -Uri $uri -Headers $headers -Body $json -ContentType 'application/json; charset=utf-8'
        }
        return Invoke-RestMethod -Method $Method -Uri $uri -Headers $headers -TimeoutSec 60
    } catch {
        $msg = $_.Exception.Message
        if ($msg -match '401|Bad credentials') {
            throw "GitHub 拒绝了 token（401）。token 过期或缺少 Actions 权限，需要重新授权。"
        }
        if ($msg -match '403') {
            throw "GitHub 返回 403：token 缺 repo/actions 权限，或触发 API 频率限制。"
        }
        if ($msg -match '404') {
            throw "GitHub 返回 404：确认仓库 $Owner/$Repo 与 workflow $Workflow 存在。"
        }
        throw
    }
}

function Start-CiRun {
    $body = @{
        ref                = $Ref
        return_run_details = $true
        inputs             = @{
            strains     = $Strain
            msa_mode    = $MsaMode
            model_type  = $ModelType
            num_recycle = $NumRecycle
            num_models  = $NumModels
        }
    }

    Write-Host "[ci] 触发 $Workflow ref=$Ref strains='$Strain' msa=$MsaMode model=$ModelType recycle=$NumRecycle models=$NumModels"
    $dispatchAt = (Get-Date).ToUniversalTime()
    $resp = Invoke-Api -Method POST -Path "/repos/$Owner/$Repo/actions/workflows/$Workflow/dispatches" -Body $body

    $newId = [long]0
    if ($resp -and $resp.workflow_run_id) { $newId = [long]$resp.workflow_run_id }

    for ($i = 0; $i -lt 20 -and $newId -le 0; $i++) {
        Start-Sleep -Seconds 3
        $runs = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs?per_page=10"
        foreach ($cand in $runs.workflow_runs) {
            $created = ([datetime]$cand.created_at).ToUniversalTime()
            if ($created -ge $dispatchAt.AddMinutes(-2)) { $newId = [long]$cand.id; break }
        }
    }

    if ($newId -le 0) {
        $runs = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs?per_page=1"
        if ($runs.workflow_runs.Count -gt 0) { $newId = [long]$runs.workflow_runs[0].id }
        if ($newId -le 0) { throw "触发后未取回 run id，且仓库里没有任何 run。" }
        Write-Warning "[ci] 未捕获 dispatched run，改用最新 run id=$newId；请用 -Action status 核对。"
    }

    Set-Content -Path $StateFile -Value $newId -Encoding ASCII
    Write-Host "[ci] run id = $newId"
    Write-Host "[ci] 页面（可选查看）: https://github.com/$Owner/$Repo/actions/runs/$newId"
    return $newId
}

function Resolve-RunId {
    param([long]$Id)
    if ($Id -gt 0) { return $Id }
    if (Test-Path $StateFile) {
        $cached = (Get-Content $StateFile -ErrorAction SilentlyContinue | Select-Object -First 1)
        if ($cached -match '^\d+$') { return [long]$cached }
    }
    $runs = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs?per_page=1"
    if ($runs.workflow_runs.Count -eq 0) { throw "仓库里还没有任何 run。" }
    $latest = [long]$runs.workflow_runs[0].id
    Set-Content -Path $StateFile -Value $latest -Encoding ASCII
    return $latest
}

function Format-Duration {
    param($start, $end)
    if (-not $start) { return '-' }
    $s = ([datetime]$start).ToUniversalTime()
    if ($end) { $e = ([datetime]$end).ToUniversalTime() } else { $e = (Get-Date).ToUniversalTime() }
    $span = $e - $s
    if ($span.TotalSeconds -lt 0) { $span = [timespan]::Zero }
    if ($span.TotalHours -ge 1) { return ('{0}h{1:d2}m' -f [int]$span.TotalHours, $span.Minutes) }
    return ('{0}m{1:d2}s' -f [int]$span.TotalMinutes, $span.Seconds)
}

function Show-Status {
    param([long]$Id)
    $run = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id"
    Write-Host ""
    Write-Host ("[run] id={0} #{1} {2}" -f $run.id, $run.run_number, $run.display_title)
    Write-Host ("[run] status={0} conclusion={1} elapsed={2}" -f $run.status, $run.conclusion, (Format-Duration $run.run_started_at $run.completed_at))
    Write-Host ""

    $jobs = (Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id/jobs?per_page=100").jobs
    $rows = @()
    foreach ($j in $jobs) {
        $rows += [pscustomobject]@{
            Job        = $j.name
            Status     = $j.status
            Conclusion = $j.conclusion
            Duration   = (Format-Duration $j.started_at $j.completed_at)
        }
    }
    $rows | Format-Table -AutoSize | Out-String | Write-Host

    foreach ($j in $jobs) {
        if ($j.conclusion -eq 'failure') {
            $steps = $j.steps | Where-Object { $_.conclusion -eq 'failure' }
            foreach ($s in $steps) { Write-Host ("[fail] {0} -> {1}" -f $j.name, $s.name) }
        }
    }
    return $run
}

function Wait-CiRun {
    param([long]$Id, [int]$IntervalSec, [int]$LimitMinutes)
    $deadline = (Get-Date).AddMinutes($LimitMinutes)
    while ($true) {
        $run = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id"
        Show-Status -Id $Id | Out-Null
        if ($run.status -eq 'completed') {
            Write-Host ("[ci] run #{0} 结束，conclusion={1}" -f $run.run_number, $run.conclusion)
            return $run
        }
        if ((Get-Date) -gt $deadline) {
            Write-Host "[ci] 等待超时，run 仍在跑；稍后用 -Action status 复查。"
            return $run
        }
        Start-Sleep -Seconds $IntervalSec
    }
}

function Save-JobLogs {
    param([long]$Id)
    $outDir = Join-Path $LogDir "colabfold-$Id"
    New-Item -ItemType Directory -Force -Path $outDir | Out-Null
    $jobs = (Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id/jobs?per_page=100").jobs
    $cfg = Write-CurlConfig
    try {
        foreach ($j in $jobs) {
            $safe = ($j.name -replace '[^0-9A-Za-z._-]', '_')
            $target = Join-Path $outDir ("{0}.zip" -f $safe)
            $url = "https://api.github.com/repos/$Owner/$Repo/actions/jobs/$($j.id)/logs"
            curl.exe -K $cfg -L -sS -o $target $url
            if (Test-Path $target) {
                Write-Host ("[logs] {0} -> {1} ({2} bytes)" -f $j.name, $target, (Get-Item $target).Length)
            } else {
                Write-Host ("[logs] {0} 下载失败" -f $j.name)
            }
        }
    } finally {
        Remove-Item -LiteralPath $cfg -Force -ErrorAction SilentlyContinue
    }
    Write-Host "[logs] 目录: $outDir"
}

function Save-Artifacts {
    param([long]$Id)
    $outDir = Join-Path $ArtDir "colabfold-$Id"
    New-Item -ItemType Directory -Force -Path $outDir | Out-Null
    $arts = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id/artifacts?per_page=100"
    if (-not $arts.artifacts -or $arts.artifacts.Count -eq 0) {
        Write-Host "[art] 该 run 没有 artifact"
        return $outDir
    }
    $cfg = Write-CurlConfig
    try {
        foreach ($a in $arts.artifacts) {
            $target = Join-Path $outDir ("{0}.zip" -f $a.name)
            curl.exe -K $cfg -L -sS -o $target $a.archive_download_url
            if (Test-Path $target) {
                Write-Host ("[art] {0} -> {1} ({2} bytes)" -f $a.name, $target, (Get-Item $target).Length)
            } else {
                Write-Host ("[art] {0} 下载失败" -f $a.name)
            }
        }
    } finally {
        Remove-Item -LiteralPath $cfg -Force -ErrorAction SilentlyContinue
    }
    Write-Host "[art] 目录: $outDir"
    return $outDir
}

function Expand-Artifacts {
    param([string]$Dir)
    $work = Join-Path $Dir 'work'
    if (Test-Path $work) { Remove-Item -Recurse -Force $work }
    New-Item -ItemType Directory -Force -Path $work | Out-Null
    $zips = Get-ChildItem -Path $Dir -Filter 'colabfold-*.zip' -ErrorAction SilentlyContinue
    if (-not $zips) {
        Write-Host "[unzip] 未找到 colabfold-*.zip，跳过解包"
        return $null
    }
    foreach ($z in $zips) {
        $dest = Join-Path $work ($z.BaseName)
        Expand-Archive -LiteralPath $z.FullName -DestinationPath $dest -Force
        Write-Host ("[unzip] {0} -> {1}" -f $z.Name, $dest)
    }
    return $work
}

function Invoke-Ingest {
    param([string]$WorkDir)
    $ingest = Join-Path $RepoRoot 'tools\ingest_colabfold.py'
    if (-not (Test-Path $ingest)) {
        Write-Host "[ingest] 未找到 tools\ingest_colabfold.py，跳过"
        return
    }
    Push-Location $RepoRoot
    try {
        python $ingest --artifact-root $WorkDir
    } finally {
        Pop-Location
    }
}

# ---------------- 主流程 ----------------

switch ($Action) {
    'run' { Start-CiRun | Out-Null }
    'status' {
        $id = Resolve-RunId -Id $RunId
        Show-Status -Id $id | Out-Null
    }
    'logs' {
        $id = Resolve-RunId -Id $RunId
        Save-JobLogs -Id $id
    }
    'download' {
        $id = Resolve-RunId -Id $RunId
        $dir = Save-Artifacts -Id $id
        $work = Expand-Artifacts -Dir $dir
        if ($work) { Invoke-Ingest -WorkDir $work }
    }
    'all' {
        $id = Start-CiRun
        Wait-CiRun -Id $id -IntervalSec $PollSeconds -LimitMinutes $TimeoutMinutes | Out-Null
        Save-JobLogs -Id $id
        $dir = Save-Artifacts -Id $id
        $work = Expand-Artifacts -Dir $dir
        if ($work) { Invoke-Ingest -WorkDir $work }
        Write-Host "[ci] 完成。日志 .ci_logs\colabfold-$id，产物 .ci_artifacts\colabfold-$id"
    }
}
