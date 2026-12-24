#!/usr/bin/env bash
# setup_vina_carb.sh —— 在 Linux (WSL / Google Colab / 服务器) 上一键准备并运行 Vina-Carb 1.0。
#
# Vina-Carb 1.0 是 Linux-only 的「糖专用打分」对接程序（在 AutoDock Vina 1.1.2 上加入
# CHI 糖苷键扭转能项）。下载包内已附带「静态链接 x86-64 可执行文件」vina-carb，
# 因此【无需本地编译】，无需 Boost / GCC。
#
# 运行期唯一数据依赖（已包含在 tarball 内）：
#   $VINA_CARB/autodock_vina_1_1_2/src/lib/canonicals.txt   —— 糖环构象模板（chair/boat/...）
# 因此必须先导出环境变量 VINA_CARB 指向 VC_1_0 目录的完整路径。
#
# 用法：
#   bash tools/setup_vina_carb.sh          # 仅准备 + 自检
#   bash tools/setup_vina_carb.sh --run    # 准备后用 vina-carb 引擎跑 redock_validation.py
#
# 前置（Linux 上的 Python 依赖，需先装好）：
#   pip install numpy scipy MDAnalysis meeko openbabel-wheel
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
TGZ="$SCRIPT_DIR/vina_carb_src/vina-carb_1.0.tgz"
SRC_DIR="$SCRIPT_DIR/vina_carb_src/src"

echo "[1/4] 解压 Vina-Carb 源码包..."
if [[ ! -f "$TGZ" ]]; then
  echo "未找到 $TGZ" >&2
  exit 1
fi
mkdir -p "$SRC_DIR"
tar -xzf "$TGZ" -C "$SRC_DIR"

echo "[2/4] 设置 VINA_CARB 环境变量（指向 VC_1_0 目录完整路径）..."
VINA_CARB_DIR="$SRC_DIR/VC_1_0"
export VINA_CARB="$(cd "$VINA_CARB_DIR" && pwd)"

BIN="$VINA_CARB/autodock_vina_1_1_2/build/linux/release/vina-carb"
chmod +x "$BIN"
export VINA_CARB_BIN="$BIN"

echo "[3/4] 校验运行期数据文件 canonicals.txt ..."
test -f "$VINA_CARB/autodock_vina_1_1_2/src/lib/canonicals.txt" \
  || { echo "缺少 canonicals.txt：$VINA_CARB/autodock_vina_1_1_2/src/lib/canonicals.txt" >&2; exit 1; }

echo "[4/4] 校验 vina-carb 可执行..."
"$BIN" --version

echo
echo "Vina-Carb 就绪：$BIN"
echo "VINA_CARB=$VINA_CARB"
echo
echo "配体制备说明：redock_validation.py 在 --engine vina-carb 下会自动用 obabel 直接"
echo "PDB→PDBQT（保留标准糖原子名 C1/O5/O1…），绕过 meeko，确保 CHI 糖苷键打分能触发。"

if [[ "${1:-}" == "--run" ]]; then
  shift
  echo
  echo "以 vina-carb 引擎运行 redock_validation.py ..."
  cd "$ROOT_DIR"
  PYTHON_BIN="${PYTHON:-python3}"
  export PYTHONUNBUFFERED=1
  "$PYTHON_BIN" tools/redock_validation.py --engine vina-carb --vina-carb-bin "$BIN" "$@"
fi
