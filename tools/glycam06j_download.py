# -*- coding: utf-8 -*-
"""glycam06j_download.py —— 通过 GLYCAM-Web JSON API 批量构建并下载 HBGA 糖结构。

流程（遵循 GLYCAM-Web JSON API 官方文档 Examples/JsonApi）：
  1. GET  /json/getToken/                      获取 CSRF token（全程复用）
  2. POST /json/  Evaluate                     评估序列（Jan 2024 起 Evaluate 也会触发构建）
  3. POST /json/  Build3DStructure             提交构建，返回 pUUID / conformerID / downloadUrlPath
  4. GET  /json/build_status/<pUUID>/<cid>/    轮询直到 minExists
  5. GET  downloadUrlPath                      下载最小化 PDB

速率限制：POST 1 次 / 10 秒（平均）。序列间 sleep 11s。
力场：JSON API 使用 GLYCAM-Web 当前默认力场（GLYCAM06j）。

用法：
  python tools/glycam06j_download.py           # 全部 8 条（4 糖 × OH/OME）
  python tools/glycam06j_download.py --limit 1  # 仅第 1 条（测试）
"""
import os, sys, json, time, hashlib, argparse
import urllib.request, urllib.error, http.cookiejar

HOST = "https://glycam.org"
HERE = os.path.dirname(os.path.abspath(__file__))
SEQ_JSON = os.path.abspath(os.path.join(HERE, "..", "config", "glycan_lib", "glycam_sequences.json"))
OUT_DIR = os.path.abspath(os.path.join(HERE, "..", "config", "glycan_lib", "GLYCAM06j"))
SLEEP = 11  # 秒，POST 速率限制余量


def load_sequences():
    with open(SEQ_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)
    items = []
    for name, spec in data["glycans"].items():
        for end in ("OH", "OME"):
            items.append((name, end, spec[end]))
    return items


def make_opener():
    cj = http.cookiejar.CookieJar()
    return urllib.request.build_opener(urllib.request.HTTPCookieProcessor(cj))


def get_token(op):
    req = urllib.request.Request(HOST + "/json/getToken/", method="GET")
    tok = op.open(req, timeout=60).read().decode("utf-8", "ignore").strip()
    return tok


def post_json(op, tok, body):
    data = json.dumps(body).encode("utf-8")
    req = urllib.request.Request(HOST + "/json/", data=data, method="POST",
                                 headers={"X-CSRFToken": tok, "Content-Type": "application/json"})
    raw = op.open(req, timeout=300).read().decode("utf-8", "ignore")
    return json.loads(raw)


def get_json(op, url):
    req = urllib.request.Request(url, method="GET")
    return op.open(req, timeout=120).read()


def build_entity(seq, service_type):
    return {
        "entity": {
            "type": "Sequence",
            "services": {"build": {"type": service_type}},
            "inputs": {"sequence": {"payload": seq}, "resources": []},
        }
    }


def parse_build_info(resp):
    """从响应提取 (pUUID, conformerID, downloadUrlPath)。"""
    proj = resp.get("project") or {}
    outputs = (resp.get("entity") or {}).get("outputs") or {}
    sbi = outputs.get("structureBuildInfo") or {}
    dets = sbi.get("individualBuildDetails") or []
    det = dets[0] if dets else {}
    pUUID = proj.get("pUUID") or det.get("pUUID")
    cid = det.get("conformerID")
    url = det.get("downloadUrlPath")
    if not url and pUUID and cid:
        url = f"{HOST}/json/download/sequence/cb/{pUUID}/{cid}/"
    return pUUID, cid, url


def poll_status(op, pUUID, cid, max_wait=90):
    """轮询直到构建完成（状态含 'finished normally' 或 'All complete'）。"""
    url = f"{HOST}/json/build_status/{pUUID}/{cid}/"
    t0 = time.time()
    while time.time() - t0 < max_wait:
        raw = get_json(op, url).decode("utf-8", "ignore")
        try:
            st = json.loads(raw)
        except Exception:
            st = {}
        status = (st.get("status") or "").lower()
        if "finished normally" in status or status == "all complete":
            return True
        time.sleep(4)
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="只处理前 N 条（测试用）")
    args = ap.parse_args()

    items = load_sequences()
    if args.limit:
        items = items[: args.limit]

    os.makedirs(OUT_DIR, exist_ok=True)
    op = make_opener()
    tok = get_token(op)
    print(f"[token] 获取成功: {tok[:12]}...")

    manifest = {}
    mpath = os.path.join(OUT_DIR, "manifest.json")
    if os.path.exists(mpath):
        try:
            with open(mpath, "r", encoding="utf-8") as f:
                manifest = json.load(f)
        except Exception:
            manifest = {}

    for i, (name, end, seq) in enumerate(items, 1):
        fname = f"{name}-{end}.pdb"
        fpath = os.path.join(OUT_DIR, fname)
        if os.path.exists(fpath) and os.path.getsize(fpath) > 0:
            if fname not in manifest:
                with open(fpath, "rb") as f:
                    manifest[fname] = {"seq": seq, "md5": hashlib.md5(f.read()).hexdigest(),
                                       "bytes": os.path.getsize(fpath), "cached": True}
            print(f"\n[{i}/{len(items)}] {name} ({end}): 已存在，跳过")
            continue
        print(f"\n[{i}/{len(items)}] {name} ({end}): {seq}")
        try:
            resp = post_json(op, tok, build_entity(seq, "Build3DStructure"))
            pUUID, cid, url = parse_build_info(resp)
            if not (pUUID and cid):
                print("  [失败] 未取得 pUUID/conformerID")
                continue
            # 轮询
            ok = poll_status(op, pUUID, cid)
            if not ok:
                print(f"  [警告] 轮询超时，仍尝试下载 pUUID={pUUID} cid={cid}")
            # 下载：使用默认 URL（带 conformerID 的 downloadUrlPath 会返回 500）
            url = f"{HOST}/json/download/sequence/cb/{pUUID}/"
            pdb = get_json(op, url)
            fname = f"{name}-{end}.pdb"
            fpath = os.path.join(OUT_DIR, fname)
            with open(fpath, "wb") as f:
                f.write(pdb)
            md5 = hashlib.md5(pdb).hexdigest()
            manifest[fname] = {"seq": seq, "md5": md5,
                               "pUUID": pUUID, "conformerID": cid, "bytes": len(pdb)}
            print(f"  [OK] {fname}  {len(pdb)}B  md5={md5[:8]}  status={'complete' if ok else 'timeout'}")
        except urllib.error.HTTPError as e:
            print(f"  [HTTP {e.code}] {e.read()[:200] if hasattr(e,'read') else ''}")
        except Exception as e:
            print(f"  [异常] {e}")
        time.sleep(SLEEP)

    mpath = os.path.join(OUT_DIR, "manifest.json")
    with open(mpath, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
    print(f"\n完成。已下载 {len(manifest)} 个结构 → {OUT_DIR}")
    print(f"manifest → {mpath}")


if __name__ == "__main__":
    main()
