#!/usr/bin/env python3
"""逐讲静态验收：结构、计数、公式、重复 id、死链、字面 **。

用法：
    python3 check.py            # 检查所有已构建的 NN-*.html
    python3 check.py 01 02      # 只检查指定讲次
只读，不修改任何文件。退出码：全部通过 0，否则 1。
"""
import json, re, sys, os
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parent
CHAPTERS = json.loads((ROOT / "chapters.json").read_text(encoding="utf-8"))
BY_NUM = {c["num"]: c for c in CHAPTERS}


def check(num):
    meta = BY_NUM[num]
    page = ROOT / meta["file"]
    src = ROOT / "src" / meta["src"]
    issues = []
    stats = {}
    if not page.exists():
        return {"num": num, "ok": False, "issues": ["HTML 未构建: " + str(page)], "stats": {}}
    t = page.read_text(encoding="utf-8")

    # 公式渲染错误（KaTeX 在浏览器 DOM 里才出现；这里查源码里的 katex-error 类与明显的错位）
    stats["katex_error_src"] = t.count("katex-error")

    # 重复 id
    ids = re.findall(r'\bid="([^"]+)"', t)
    dup = [k for k, v in Counter(ids).items() if v > 1]
    stats["ids"] = len(ids)
    if dup:
        issues.append("重复 id: " + ", ".join(dup[:8]))

    # 死链（本地文件与页内锚点）
    local = [h for h in re.findall(r'href="([^"]+)"', t)
             if not h.startswith(("http", "#", "mailto:"))]
    dead = [h for h in set(local) if not (ROOT / h.split("#")[0]).exists()]
    if dead:
        issues.append("死链(文件): " + ", ".join(sorted(dead)[:8]))
    anchors = set(ids)
    bad_anchor = [h for h in re.findall(r'href="#([^"]+)"', t) if h not in anchors]
    if bad_anchor:
        issues.append("死链(锚点): " + ", ".join(bad_anchor[:8]))

    # details 折叠（无 open 属性）
    details = re.findall(r"<details(\s[^>]*)?>", t)
    n_open = sum(1 for d in details if d and "open" in d)
    stats["details"] = len(details)
    stats["details_open"] = n_open
    if n_open:
        issues.append("有 %d 个 <details> 默认展开" % n_open)

    # 交互图（.viz 里带 data-viz）
    stats["viz"] = t.count('<div class="viz"')
    # 计数 HTML 块里的 __viz.push 注册与 viz-readout
    stats["viz_readout"] = t.count("viz-readout")

    # 练习
    stats["exercise"] = t.count('<div class="exercise"')

    # 字面 ** 漏网（排除 <code> 里的验收说明、script、pre）
    cleaned = re.sub(r"<(script|pre|code)\b.*?</\1>", "", t, flags=re.S)
    literal = re.findall(r"\*\*", cleaned)
    if literal:
        issues.append("正文残留字面 ** : %d 处" % len(literal))

    # 骨架板块（在构建后的 HTML 里查 h2 文本）
    h2 = [re.sub(r"<[^>]+>", "", m).strip()
          for m in re.findall(r"<h2[^>]*>(.*?)</h2>", t, flags=re.S)]
    need = ["学习目标", "先修检查", "案例", "练习", "英汉术语", "易错点",
            "原书问题记录", "复现记录", "复习清单"]
    for k in need:
        if not any(k in h for h in h2):
            issues.append("缺板块(##): " + k)
    stats["h2"] = len(h2)

    # 源稿图/练习计数校验
    if src.exists():
        s = src.read_text(encoding="utf-8")
        stats["src_lines"] = s.count("\n") + 1
        stats["src_viz"] = s.count('<div class="viz"')
        stats["src_exercise"] = s.count('<div class="exercise"')
        stats["src_details"] = s.count("<details>")
        if stats["src_viz"] < 2:
            issues.append("源稿交互图 < 2 (%d)" % stats["src_viz"])
        if stats["src_exercise"] < 8 or stats["src_exercise"] > 20:
            issues.append("源稿练习数不在 8–20 (%d)" % stats["src_exercise"])

    return {"num": num, "ok": not issues, "issues": issues, "stats": stats}


if __name__ == "__main__":
    wanted = sys.argv[1:] or [c["num"] for c in CHAPTERS]
    allok = True
    for n in wanted:
        if n not in BY_NUM:
            continue
        r = check(n)
        s = r["stats"]
        tag = "OK " if r["ok"] else "FAIL"
        print("[%s] %s  viz=%s ex=%s details=%s(open=%s) lines=%s h2=%s" % (
            tag, n, s.get("viz"), s.get("exercise"), s.get("details"),
            s.get("details_open"), s.get("src_lines"), s.get("h2")))
        for i in r["issues"]:
            print("       - " + i)
        if not r["ok"]:
            allok = False
    sys.exit(0 if allok else 1)
