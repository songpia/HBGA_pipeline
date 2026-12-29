"""在 Actions runner 上把 secret 里的输入包解码成 fasta（仓库内只留代码，不留序列）。
环境变量：
  FOLD_INPUTS_B64  必填，gzip+base64 的 JSON
  BATCH_FILTER     可选，A/C/E 前缀过滤；留空或 all = 全部
  STRAIN           可选，只输出指定株（fold job 用）
"""
import base64, gzip, json, os

b = os.environ["FOLD_INPUTS_B64"]
data = json.loads(gzip.decompress(base64.b64decode(b)))

only = os.environ.get("STRAIN", "").strip()
batch = os.environ.get("BATCH_FILTER", "").strip()
if only:
    sel = {only: data[only]} if only in data else {}
elif batch and batch != "all":
    sel = {k: v for k, v in data.items() if v["batch"].startswith(batch)}
else:
    sel = data

os.makedirs("inputs", exist_ok=True)
for sid, v in sel.items():
    with open(f"inputs/{sid}.fasta", "w", encoding="utf-8") as f:
        f.write(f">{sid}_{v['mol']}_{v['gt']}\n{v['seq']}\n")

inc = [{"strain": sid, "mol": v["mol"]} for sid, v in sorted(sel.items())]
out = os.environ.get("GITHUB_OUTPUT")
if out:
    with open(out, "a", encoding="utf-8") as f:
        f.write("matrix=" + json.dumps({"include": inc}) + "\n")
        f.write(f"n={len(inc)}\n")
print("decoded strains:", len(inc))
print("batches:", sorted({v['batch'] for v in sel.values()}) if sel else [])
print("lengths:", sorted({v['n'] for v in sel.values()})[:8], "...")
