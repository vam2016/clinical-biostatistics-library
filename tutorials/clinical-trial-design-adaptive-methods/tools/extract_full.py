#!/usr/bin/env python3
"""Extract a bilingual chapter (including display math and figure alt text).

Usage:
    python3 tools/extract_full.py chapter08.html --offset 15 --zh
    python3 tools/extract_full.py chapter08.html --offset 15 --en
    python3 tools/extract_full.py chapter08.html --offset 15 --both --from 1 --to 11

Output blocks are prefixed with the *printed* page number, computed as
p.N (physical) - offset.  This is the number to cite in the tutorial.
"""
from __future__ import annotations

import argparse
import html
import re
import sys

from bs4 import BeautifulSoup, NavigableString, Tag


def clean_node(node: Tag) -> str:
    # drop page marks but keep their value separately
    for pm in node.select("span.pagemark"):
        pm.decompose()
    txt = node.get_text(" ", strip=True)
    return re.sub(r"\s+", " ", html.unescape(txt)).strip()


def page_of(node: Tag) -> int | None:
    pm = node.select_one("span.pagemark")
    if not pm:
        return None
    m = re.search(r"p\.(\d+)", pm.get_text())
    return int(m.group(1)) if m else None


def emit(kind: str, page: int | None, offset: int, text: str, out: list[str]):
    if not text:
        return
    pp = "" if page is None else str(page - offset)
    out.append(f"[{kind} p.{pp}] {text}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("--offset", type=int, required=True)
    ap.add_argument("--zh", action="store_true")
    ap.add_argument("--en", action="store_true")
    ap.add_argument("--both", action="store_true")
    ap.add_argument("--from", dest="lo", type=int, default=None)
    ap.add_argument("--to", dest="hi", type=int, default=None)
    args = ap.parse_args()
    if not (args.zh or args.en or args.both):
        args.both = True

    soup = BeautifulSoup(open(args.file, encoding="utf-8").read(), "html.parser")
    main = soup.find("main") or soup.body
    out: list[str] = []

    for node in main.find_all(recursive=False):
        if not isinstance(node, Tag):
            continue
        page = page_of(node)
        if page is not None:
            pp = page - args.offset
            if args.lo is not None and pp < args.lo:
                continue
            if args.hi is not None and pp > args.hi:
                continue
        if node.name in ("h1", "h2", "h3", "h4"):
            txt = clean_node(node)
            if txt:
                out.append(f"\n{'#' * int(node.name[1])} {txt}")
            continue
        if node.name == "figure":
            alt = node.find("img")
            alt_txt = alt.get("alt", "") if alt else ""
            alt_txt = html.unescape(re.sub(r"<[^>]+>", " ", alt_txt))
            alt_txt = re.sub(r"\s+", " ", alt_txt).strip()
            emit("FIG", page, args.offset, alt_txt, out)
            continue
        if "math-display" in (node.get("class") or []):
            emit("MATH", page, args.offset, clean_node(node), out)
            continue
        if "bi" in (node.get("class") or []):
            src = node.select_one(".bi-src")
            en = clean_node(src) if src else ""
            if src:
                src.extract()
            zh = clean_node(node)
            if args.both or args.zh:
                emit("ZH", page, args.offset, zh, out)
            if args.both or args.en:
                emit("EN", page, args.offset, en, out)
            continue
        if node.name == "p":
            cls = node.get("class") or []
            if "meta" in cls or "bi-src" in cls:
                continue
            txt = clean_node(node)
            if txt and not txt.startswith("隐藏英文原文"):
                emit("P", page, args.offset, txt, out)
            continue
        if node.name == "table":
            emit("TABLE", page, args.offset, clean_node(node), out)

    print("\n".join(out))


if __name__ == "__main__":
    main()
