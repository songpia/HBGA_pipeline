$ErrorActionPreference = "Stop"

$root = $PSScriptRoot
$workflowDir = Join-Path $root ".github\workflows"
New-Item -ItemType Directory -Force -Path $workflowDir | Out-Null

$source = Join-Path $root "vina-carb-redock.yml"
$target = Join-Path $workflowDir "vina-carb-redock.yml"
Copy-Item -Force -LiteralPath $source -Destination $target

Write-Host "已安装 GitHub Actions 工作流：$target"
Write-Host "下一步：git add .; git commit -m `"Add Vina-Carb redock CI`"; git push"
