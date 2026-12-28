#!/usr/bin/env pwsh
<#
.SYNOPSIS
  在本地驱动 GitHub Actions 上的 Vina-Carb 重对接流水线，无需打开网页。

.DESCRIPTION
  run      触发 workflow_dispatch 并记住 run id
  status   查看指定/最近一次 run 的 job 状态
  logs     下载各 job 日志到 .ci_logs/run-<id>/
  download 下载各实例 artifact 与合并 artifact 到 .ci_artifacts/run-<id>/
  all      run -> 等待完成 -> logs -> download -> 本地 merge + gate

.EXAMPLE
  pwsh tools/run_redock_ci.ps1 -Action all -Only "4DS0"

.EXAMPLE
  pwsh tools/run_redock_ci.ps1 -Action all -Only "6K2N-G,5CB7"
#>
[CmdletBinding()]
param(
    [ValidateSet('run', 'status', 'logs', 'download', 'all')]
    [string]$Action = 'all',

    # 留空=全部五个实例；可写 4DS0 或 6K2N-G,5CB7 这样的逗号列表
    [string]$Only = '',

    # 硬闸门范围（对应 yaml 的 choice 输入）：off=只报告 / targets-only=只判本次指定实例（默认）/ on=判全部实例
    # 注意：以前写成 [switch]，实际会传 'true'/'false'，不在 choice 选项里，dispatch 必被 422 拒绝。
    [ValidateSet('off', 'targets-only', 'on')]
    [string]$GateScope = 'targets-only',

    # 兼容旧调用：-EnforceGate 等价于 -GateScope targets-only
    [switch]$EnforceGate,

    # CHI 非零证据硬闸门。yaml 默认 true，这里默认也必须是 true：
    # 显式传 'false' 会把闸门关掉，让零 CHI 的结果混进结论表。
    [bool]$RequireNonzeroChi = $true,

    # 搜索参数覆盖：留空=用 YAML 默认（exhaustiveness 32 / seed 20261224）
    [string]$Exhaustiveness = '',
    [string]$Seed = '',
    # 盒 padding 覆盖：留空=用 YAML/默认 8.0 Å；4 = 收紧
    [string]$BoxPadding = '',

    # 0 表示使用最近一次 run
    [long]$RunId = 0,

    [int]$PollSeconds = 30,
    [int]$TimeoutMinutes = 240,

    [string]$Owner = 'songpia',
    [string]$Repo = 'HBGA_pipeline',
    [string]$Workflow = 'vina-carb-redock.yml',
    [string]$Ref = 'main'
)

$ErrorActionPreference = 'Stop'

$RepoRoot = Split-Path -Parent $PSScriptRoot
$StateDir = Join-Path $RepoRoot '.ci_state'
$LogDir   = Join-Path $RepoRoot '.ci_logs'
$ArtDir   = Join-Path $RepoRoot '.ci_artifacts'
$StateFile = Join-Path $StateDir 'last_run.txt'

function Ensure-Dir {
    param([string]$Path)
    try {
        New-Item -ItemType Directory -Force -Path $Path -ErrorAction Stop | Out-Null
        return $Path
    } catch {
        # 仓库目录不可写时退回到临时目录，保证脚本仍可用
        $fallback = Join-Path ([System.IO.Path]::GetTempPath()) ("redock-ci\" + (Split-Path -Leaf $Path))
        New-Item -ItemType Directory -Force -Path $fallback -ErrorAction Stop | Out-Null
        Write-Host "[ci] $Path 不可写，改用 $fallback"
        return $fallback
    }
}

$StateDir  = Ensure-Dir (Join-Path $RepoRoot '.ci_state')
$LogDir    = Ensure-Dir (Join-Path $RepoRoot '.ci_logs')
$ArtDir    = Ensure-Dir (Join-Path $RepoRoot '.ci_artifacts')
$StateFile = Join-Path $StateDir 'last_run.txt'

function Get-GitHubToken {
    if ($env:GITHUB_TOKEN) { return $env:GITHUB_TOKEN }
    if ($env:GH_TOKEN) { return $env:GH_TOKEN }

    # 复用 git 的 credential helper（Windows 上通常是 manager）。
    # 注意：Windows PowerShell 5.1 把多行字符串管道给原生程序会丢内容，
    # 必须写成临时文件 + cmd 输入重定向。
    $probeFile = Join-Path ([System.IO.Path]::GetTempPath()) 'redock_ci_gitcred.txt'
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
        throw "拿不到 GitHub token。请设置环境变量 GITHUB_TOKEN，或安装 gh 并执行 gh auth login。"
    }
    return (($line -replace '^password=', '').Trim())
}

function Write-CurlConfig {
    # curl 的 -K 配置文件，避免 token 出现在命令行里
    $path = Join-Path ([System.IO.Path]::GetTempPath()) ("redock_ci_curl_{0}.cfg" -f [guid]::NewGuid().ToString('N'))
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
        Authorization        = "Bearer $script:Token"
        Accept               = 'application/vnd.github+json'
        'X-GitHub-Api-Version' = '2022-11-28'
        'User-Agent'         = 'doubao-redock-ci'
    }
    try {
        if ($null -ne $Body) {
            $json = $Body | ConvertTo-Json -Depth 8 -Compress
            return Invoke-RestMethod -Method $Method -Uri $uri -Headers $headers -Body $json -ContentType 'application/json; charset=utf-8'
        }
        return Invoke-RestMethod -Method $Method -Uri $uri -Headers $headers
    } catch {
        $msg = $_.Exception.Message
        if ($msg -match '401|Bad credentials') {
            throw "GitHub 拒绝了 token（401）。token 可能过期或缺少 Actions 权限，需要重新授权一次。"
        }
        if ($msg -match '403') {
            throw "GitHub 返回 403：token 缺少 repo/actions 权限，或触发了 API 频率限制。"
        }
        if ($msg -match '404') {
            throw "GitHub 返回 404：确认仓库 $Owner/$Repo 存在，且 token 有访问权限。"
        }
        throw
    }
}

function Start-CiRun {
    # 旧开关 -EnforceGate 只表达"开启硬闸门"，统一折算成 targets-only；
    # 需要其它范围就显式传 -GateScope off|targets-only|on。
    $gateScope = $GateScope
    if ($EnforceGate) { $gateScope = 'targets-only' }
    $chiBool = if ($RequireNonzeroChi) { 'true' } else { 'false' }

    $body = @{
        ref    = $Ref
        # 关键：不加这个参数，dispatches 只返回 204 无正文，必然拿不到 run id
        return_run_details = $true
        inputs = @{
            only_pdb          = $Only
            enforce_gate      = $gateScope
            require_nonzero_chi = $chiBool
            exhaustiveness    = $Exhaustiveness
            seed              = $Seed
            box_padding       = $BoxPadding
        }
    }

    Write-Host "[ci] 触发 workflow: $Workflow ref=$Ref only_pdb='$Only' enforce_gate=$gateScope nonzero_chi=$chiBool seed='$Seed' box_padding='$BoxPadding'"
    $dispatchAt = (Get-Date).ToUniversalTime()
    $resp = Invoke-Api -Method POST -Path "/repos/$Owner/$Repo/actions/workflows/$Workflow/dispatches" -Body $body

    $newId = [long]0
    if ($resp -and $resp.workflow_run_id) { $newId = [long]$resp.workflow_run_id }

    # GitHub 登记 dispatched run 有延迟，轮询等待而不是一次查询就放弃
    for ($i = 0; $i -lt 20 -and $newId -le 0; $i++) {
        Start-Sleep -Seconds 3
        $runs = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs?per_page=10"
        foreach ($cand in $runs.workflow_runs) {
            $created = ([datetime]$cand.created_at).ToUniversalTime()
            if ($created -ge $dispatchAt.AddMinutes(-2)) { $newId = [long]$cand.id; break }
        }
    }

    if ($newId -le 0) {
        # 兜底：不 throw，改用最新一次 run，让后续 status/logs/download 继续可用
        $runs = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs?per_page=1"
        if ($runs.workflow_runs.Count -gt 0) { $newId = [long]$runs.workflow_runs[0].id }
        if ($newId -le 0) { throw "触发后未取回 run id，且仓库里没有任何 run。" }
        Write-Warning "[ci] 未捕获到本次 dispatched run，改用最新 run id=$newId；请用 -Action status 核对提交与事件是否符合预期。"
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

function Get-RunInfo {
    param([long]$Id)
    return Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id"
}

function Get-RunJobs {
    param([long]$Id)
    $jobs = Invoke-Api -Path "/repos/$Owner/$Repo/actions/runs/$Id/jobs?per_page=100"
    return $jobs.jobs
}

function Format-Duration {
    param($start, $end)
    if (-not $start) { return '-' }
    # API 返回的是 UTC 的 ISO 时间；Windows PowerShell 5.1 会把它转成本地时间，
    # 必须两端都归一到 UTC 再相减，否则会出现 8 小时的负值。
    $s = ([datetime]$start).ToUniversalTime()
    if ($end) { $e = ([datetime]$end).ToUniversalTime() } else { $e = (Get-Date).ToUniversalTime() }
    $span = $e - $s
    if ($span.TotalSeconds -lt 0) { $span = [timespan]::Zero }
    if ($span.TotalHours -ge 1) { return ('{0}h{1:d2}m' -f [int]$span.TotalHours, $span.Minutes) }
    return ('{0}m{1:d2}s' -f [int]$span.TotalMinutes, $span.Seconds)
}

function Show-Status {
    param([long]$Id)
    $run = Get-RunInfo -Id $Id
    Write-Host ""
    Write-Host ("[run] id={0} #{1} {2}" -f $run.id, $run.run_number, $run.display_title)
    Write-Host ("[run] status={0} conclusion={1}" -f $run.status, $run.conclusion)
    Write-Host ("[run] elapsed={0}" -f (Format-Duration $run.run_started_at $run.completed_at))
    Write-Host ""

    $jobs = Get-RunJobs -Id $Id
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
        if ($j.conclusion -eq 'failure' -and $j.status -eq 'completed') {
            $steps = $j.steps | Where-Object { $_.conclusion -eq 'failure' }
            foreach ($s in $steps) {
                Write-Host ("[fail] {0} -> {1}" -f $j.name, $s.name)
            }
        }
    }
    return $run
}

function Wait-CiRun {
    param([long]$Id, [int]$IntervalSec, [int]$LimitMinutes)
    $deadline = (Get-Date).AddMinutes($LimitMinutes)
    while ($true) {
        $run = Get-RunInfo -Id $Id
        Show-Status -Id $Id | Out-Null
        if ($run.status -eq 'completed') {
            Write-Host ("[ci] run #{0} 结束，conclusion={1}" -f $run.run_number, $run.conclusion)
            return $run
        }
        if ((Get-Date) -gt $deadline) {
            Write-Host "[ci] 等待超时，run 仍在跑。稍后执行 -Action status 查看。"
            return $run
        }
        Start-Sleep -Seconds $IntervalSec
    }
}

function Save-JobLogs {
    param([long]$Id)
    $outDir = Join-Path $LogDir "run-$Id"
    New-Item -ItemType Directory -Force -Path $outDir | Out-Null
    $jobs = Get-RunJobs -Id $Id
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
    $outDir = Join-Path $ArtDir "run-$Id"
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

function Expand-MergedArtifact {
    param([string]$Dir)
    $merged = Get-ChildItem -Path $Dir -Filter 'redock-merged-*.zip' -ErrorAction SilentlyContinue | Select-Object -First 1
    if (-not $merged) {
        Write-Host "[unzip] 未找到 redock-merged-*.zip，跳过解包"
        return
    }
    $dest = Join-Path $Dir 'merged'
    if (Test-Path $dest) { Remove-Item -Recurse -Force $dest }
    Expand-Archive -Path $merged.FullName -DestinationPath $dest -Force
    Write-Host "[unzip] 合并产物解包到 $dest"
    $results = Get-ChildItem -Recurse -Path $dest -Filter 'result.json' -ErrorAction SilentlyContinue
    foreach ($r in $results) {
        Write-Host ("[unzip] result.json: {0}" -f $r.FullName.Replace($dest, ''))
    }
    return $dest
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
        Expand-MergedArtifact -Dir $dir | Out-Null
    }
    'all' {
        $id = Start-CiRun
        $run = Wait-CiRun -Id $id -IntervalSec $PollSeconds -LimitMinutes $TimeoutMinutes
        Save-JobLogs -Id $id
        $dir = Save-Artifacts -Id $id
        $merged = Expand-MergedArtifact -Dir $dir
        if ($merged) {
            $outRoot = Join-Path $merged 'output'
            if (Test-Path (Join-Path $outRoot 'redock_validation')) {
                Write-Host "[local] 在解包目录重跑 gate 做二次核对"
                Push-Location $merged
                try {
                    python (Join-Path $RepoRoot 'tools\check_redock_gate.py') --output-dir 'output\redock_validation'
                } finally { Pop-Location }
            }
        }
        Write-Host "[ci] 完成。摘要看 .ci_logs\run-$id 与 .ci_artifacts\run-$id"
    }
}
