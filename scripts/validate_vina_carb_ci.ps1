$ErrorActionPreference = "Stop"

$Root = Split-Path -Parent $PSScriptRoot
Set-Location $Root

$Workflow = Join-Path $Root ".github\workflows\vina-carb-redock.yml"
$RequiredFiles = @(
    "tools\redock_validation.py",
    "tools\merge_redock_results.py",
    "tools\check_redock_gate.py",
    "tools\setup_vina_carb.sh",
    "tools\vina_carb_src\vina-carb_1.0.tgz"
)

Write-Host "== Project root ==" -ForegroundColor Cyan
Write-Host $Root

Write-Host "`n== Required files ==" -ForegroundColor Cyan
foreach ($File in $RequiredFiles) {
    $Full = Join-Path $Root $File
    if (Test-Path $Full) {
        Write-Host "[OK] $File" -ForegroundColor Green
    } else {
        Write-Host "[MISSING] $File" -ForegroundColor Red
        exit 1
    }
}

Write-Host "`n== YAML syntax check ==" -ForegroundColor Cyan
python -c "import yaml, pathlib; p=pathlib.Path(r'.github/workflows/vina-carb-redock.yml'); data=yaml.safe_load(p.read_text(encoding='utf-8')); assert data['name']=='Vina-Carb redock validation'; assert 'redock' in data['jobs']; print('[OK] YAML parsed')"
if ($LASTEXITCODE -ne 0) {
    Write-Host "YAML parse failed. Install PyYAML with: python -m pip install pyyaml" -ForegroundColor Red
    exit 1
}

Write-Host "`n== Matrix filtering check ==" -ForegroundColor Cyan
$Text = Get-Content $Workflow -Raw

if ($Text -match '(?m)^\s*if:\s*\\\$\{\{\s*matrix\.') {
    Write-Host "[FAIL] job-level or unsupported matrix expression found" -ForegroundColor Red
    exit 1
}

if ($Text -notmatch "id:\s*gate") {
    Write-Host "[FAIL] gate step was not found" -ForegroundColor Red
    exit 1
}

if ($Text -notmatch "steps\.gate\.outputs\.run") {
    Write-Host "[FAIL] downstream steps do not use gate output" -ForegroundColor Red
    exit 1
}

Write-Host "[OK] matrix filtering uses a runtime gate step" -ForegroundColor Green

Write-Host "`n== Python syntax check ==" -ForegroundColor Cyan
python -m py_compile tools/redock_validation.py tools/merge_redock_results.py tools/check_redock_gate.py
if ($LASTEXITCODE -ne 0) {
    Write-Host "Python syntax check failed" -ForegroundColor Red
    exit 1
}
Write-Host "[OK] Python files compile" -ForegroundColor Green

Write-Host "`n== Git status ==" -ForegroundColor Cyan
git status --short
git branch --show-current
git remote -v

Write-Host "`nAll local CI checks passed." -ForegroundColor Green
