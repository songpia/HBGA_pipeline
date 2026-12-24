$ErrorActionPreference = "Stop"

$root = $PSScriptRoot
Write-Host "项目目录: $root"

# 检查是否存在已安装的 WSL 发行版
$wslList = (& wsl.exe --list --quiet 2>&1 | Out-String)
if ($LASTEXITCODE -ne 0 -or [string]::IsNullOrWhiteSpace(($wslList -replace "`0", ""))) {
    Write-Host "未检测到可用 WSL 发行版。请先在管理员 PowerShell 中执行：wsl --install" -ForegroundColor Red
    exit 1
}

# 将 Windows 路径转换为 WSL 路径
$wslRoot = (& wsl.exe wslpath -a "$root" 2>&1 | Out-String).Trim()
if ($LASTEXITCODE -ne 0 -or [string]::IsNullOrWhiteSpace($wslRoot)) {
    Write-Host "无法转换 WSL 路径：$root" -ForegroundColor Red
    exit 1
}
Write-Host "WSL 路径: $wslRoot"

# 使用单行 bash 命令，避免 PowerShell 多行参数传递差异
$bashCommand = @"
set -euo pipefail
cd '$wslRoot'
command -v python3 >/dev/null || { echo '缺少 python3'; exit 1; }
command -v obabel >/dev/null || { echo '缺少 obabel，请执行：sudo apt-get install -y openbabel'; exit 1; }
python3 -m py_compile tools/redock_validation.py tools/check_redock_gate.py
export REQUIRE_CHI_EVIDENCE=true
bash tools/setup_vina_carb.sh --run
python3 tools/check_redock_gate.py
"@

Write-Host "开始在 WSL 中运行 Vina-Carb 重对接验证..." -ForegroundColor Cyan
& wsl.exe bash -lc $bashCommand
$exitCode = $LASTEXITCODE

if ($exitCode -ne 0) {
    Write-Host "运行失败，退出码：$exitCode。请查看上方日志和 output/redock_gate_summary.md。" -ForegroundColor Red
} else {
    Write-Host "运行完成。" -ForegroundColor Green
}
exit $exitCode
