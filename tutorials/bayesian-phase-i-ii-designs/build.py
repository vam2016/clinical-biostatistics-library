"""Build the bayesian-phase-i-ii-designs tutorial from Markdown sources.

Usage:
    python3 build.py            # build every chapter listed in chapters.json
    python3 build.py 00 01      # build selected chapters (by number)

Design notes
------------
* Markdown stays the source of truth; HTML is generated.
* LaTeX in $...$ / $$...$$ is protected from the Markdown parser by
  placeholder tokens, then re-inserted verbatim so KaTeX can render it in the
  browser. This avoids mistune eating backslashes and underscores.
* Interactive figures are plain HTML blocks written inline in the Markdown
  inside ```html fences -- no framework, no build step, fully offline.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import mistune

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
TEMPLATES = ROOT / "templates"

CHAPTERS = json.loads((ROOT / "chapters.json").read_text(encoding="utf-8"))
BY_NUM = {c["num"]: c for c in CHAPTERS}

MATH_TOKEN = "%%MATHBLOCK{}%%"
INLINE_TOKEN = "%%MATHINLINE{}%%"
HTML_TOKEN = "%%HTMLBLOCK{}%%"


MATH_PATTERN = re.compile(
    r"\$\$(.+?)\$\$"
    r"|\\\[(.+?)\\\]"
    r"|\\\(([^\n]+?)\\\)"
    r"|(?<!\\)\$(?!\$)([^$\n]+?)(?<!\\)\$",
    re.S,
)


def protect_math(text: str):
    """Replace LaTeX spans with tokens so Markdown leaves them alone.

    Display math becomes a block-level token; inline math stays inline so the
    surrounding sentence is not broken into separate paragraphs.
    """
    store: list[str] = []

    def repl(m: re.Match) -> str:
        store.append(m.group(0))
        n = len(store) - 1
        # group 1 = $$..$$, group 2 = \[..\], group 3 = $..$
        if m.group(1) is not None or m.group(2) is not None:
            return f"\n\n{MATH_TOKEN.format(n)}\n\n"
        return INLINE_TOKEN.format(n)

    text = MATH_PATTERN.sub(repl, text)
    return text, store


def protect_html_math(blocks: list[str]) -> list[str]:
    """Raw ```html blocks bypass the Markdown parser, so any LaTeX inside them
    reaches the page verbatim — KaTeX's auto-render picks it up from the DOM.
    Nothing to rewrite; kept as an explicit no-op for readability."""
    return blocks


def protect_html(text: str):
    """Lift ```html fenced blocks out before Markdown runs."""
    store: list[str] = []

    def repl(m: re.Match) -> str:
        store.append(m.group(1))
        return f"\n\n{HTML_TOKEN.format(len(store) - 1)}\n\n"

    text = re.sub(r"```html\n(.*?)```", repl, text, flags=re.S)
    return text, store


def esc_math(tex: str) -> str:
    """Escape characters the HTML parser would otherwise eat.

    LaTeX such as $t<t_{(1)}$ contains a bare "<", which the browser reads as
    the start of a tag and silently swallows. KaTeX reads textContent, so
    entity-escaping here is decoded back to the original characters before
    rendering -- the maths is unchanged, the markup is safe.
    """
    return tex.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def restore(html: str, math: list[str], raw_html: list[str]) -> str:
    def display_repl(m: re.Match) -> str:
        return f'<div class="formula">{esc_math(math[int(m.group(1))])}</div>'

    # display math wrapped in a paragraph -> block element
    html = re.sub(r"<p>\s*" + MATH_TOKEN.format(r"(\d+)") + r"\s*</p>", display_repl, html)
    html = re.sub(MATH_TOKEN.format(r"(\d+)"), display_repl, html)
    # display math inside a blockquote leaves an empty <blockquote> pair behind;
    # drop the empties so they don't stack as blank vertical bands.
    for _ in range(3):
        html = re.sub(r"<blockquote>\s*</blockquote>\s*", "", html)
    # inline math stays inline
    html = re.sub(
        INLINE_TOKEN.format(r"(\d+)"),
        lambda m: esc_math(math[int(m.group(1))]),
        html,
    )
    # A fenced ```html block becomes a block-level token, but Mistune may leave
    # it inside <p>...</p>.  A <div> inside <p> is invalid; unwrap it before
    # restoring so the visual block is a true sibling of the surrounding text.
    def html_repl(m: re.Match) -> str:
        return raw_html[int(m.group(1))]

    html = re.sub(r"<p>\s*" + HTML_TOKEN.format(r"(\d+)") + r"\s*</p>", html_repl, html)
    html = re.sub(HTML_TOKEN.format(r"(\d+)"), html_repl, html)
    return html


def slugify(text: str) -> str:
    text = re.sub(r"<[^>]+>", "", text)
    text = re.sub(r"[^\w一-鿿]+", "-", text).strip("-").lower()
    return text


def add_heading_ids(html: str) -> tuple[str, list[dict]]:
    toc: list[dict] = []

    def repl(m: re.Match) -> str:
        level, attrs, inner = int(m.group(1)), m.group(2), m.group(3)
        plain = re.sub(r"<[^>]+>", "", inner)
        sid = slugify(plain)[:60] or f"sec-{len(toc) + 1}"
        toc.append({"level": level, "id": sid, "text": plain})
        return f'<h{level} id="{sid}"{attrs}>{inner}</h{level}>'

    html = re.sub(r"<h([2-4])([^>]*)>(.*?)</h\1>", repl, html, flags=re.S)
    return html, toc


def unwrap_blockquote_tables(html: str) -> str:
    """Markdown does not parse tables inside blockquotes.

    A callout written as "> **例** ... > | a | b |" reaches the parser as a
    paragraph of literal pipes. Pull the pipe rows out of the blockquote and
    rebuild them as a real table so the numbers stay readable.
    """
    pattern = re.compile(
        r"<blockquote>(?P<body>.*?)</blockquote>", re.S
    )

    def repl(m: re.Match) -> str:
        body = m.group("body")
        rows = re.findall(r"<p>(?:\|.*?\|(?:\s*\n\s*\|.*?\|)*)</p>", body, re.S)
        if not rows:
            return m.group(0)
        for row_html in rows:
            lines = [ln.strip() for ln in re.sub(r"</?p>", "", row_html).split("\n") if ln.strip()]
            lines = [ln for ln in lines if ln.startswith("|")]
            if len(lines) < 2:
                continue
            def cells(line):
                return [c.strip() for c in line.strip().strip("|").split("|")]
            header = cells(lines[0])
            if not re.match(r"^[-: ]+$", lines[1].replace("|", "").strip()):
                continue
            data = [cells(ln) for ln in lines[2:]]
            tbl = (
                "<table><thead><tr>"
                + "".join(f"<th>{c}</th>" for c in header)
                + "</tr></thead><tbody>"
                + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in data)
                + "</tbody></table>"
            )
            body = body.replace(row_html, tbl)
        return f"<blockquote>{body}</blockquote>"

    return pattern.sub(repl, html)


def markdown_bold_in_html(html: str) -> str:
    """Convert **bold** inside raw-HTML blocks (exercise answers, viz captions).

    Markdown does not parse text inside block-level HTML such as <details>, so
    `**x**` written there reaches the page literally. Do the conversion here,
    but never inside <script> (JS strings), <pre> or <code>.
    """
    stash: list[str] = []

    def keep(m: re.Match) -> str:
        stash.append(m.group(0))
        return f"\x00KEEP{len(stash) - 1}\x00"

    html = re.sub(r"<(script|pre|code)\b.*?</\1>", keep, html, flags=re.S)
    html = re.sub(r"\*\*([^*\n<>]{1,120})\*\*", r"<strong>\1</strong>", html)
    return re.sub(r"\x00KEEP(\d+)\x00", lambda m: stash[int(m.group(1))], html)


def enhance(html: str) -> str:
    """Turn marked-up prose into richer components."""
    html = markdown_bold_in_html(html)
    html = unwrap_blockquote_tables(html)
    # callouts:  <div class="note"> ...  authored directly in markdown as HTML
    # "check" blocks:  :::check ... :::
    html = re.sub(
        r"<p>:::check\s*(.*?):::</p>",
        lambda m: f'<div class="check">{m.group(1)}</div>',
        html,
        flags=re.S,
    )
    # :::compact 是「给下一张表加 class」的一次性指令，不是容器；
    # 它后面的收尾 ::: 没有配对的开始标记，先吃掉，否则会变成孤立的 </div>。
    html = re.sub(
        r"<p>:::compact\s*</p>(.*?)<p>:::</p>",
        r"<p>:::compact</p>\1",
        html,
        flags=re.S,
    )
    html = html.replace("<p>:::check</p>", '<div class="check">')
    html = html.replace("<p>:::</p>", "</div>")
    # tables get a scroll wrapper (skip any table already inside one).
    # Script blocks are excluded: interactive figures build tables as JS
    # strings, and injecting a wrapper there would terminate the string.
    scripts: list[str] = []

    def stash(m: re.Match) -> str:
        scripts.append(m.group(0))
        return f"\x00SCRIPT{len(scripts) - 1}\x00"

    html = re.sub(r"<script\b.*?</script>", stash, html, flags=re.S)
    html = re.sub(
        r'(?<!<div class="table-wrap">)<table>',
        '<div class="table-wrap"><table>',
        html,
    )
    # A table already inside a hand-written .table-wrap may have whitespace
    # between </table> and </div>; without allowing that whitespace here, the
    # builder adds a second </div> and closes .layout/.content early.
    html = re.sub(r"</table>(?![ \t\r\n]*</div>)", "</table></div>", html)
    # :::compact 紧邻一个表格时，给该表加 compact 类（收窄内边距、表头允许换行），
    # 用于列数多、在窄屏下会被 table-wrap 横向裁切的表。
    html = re.sub(
        r"<p>:::compact\s*</p>\s*(<div class=\"table-wrap\"><table)",
        r'\1 class="compact"',
        html,
    )
    html = re.sub(r"\x00SCRIPT(\d+)\x00", lambda m: scripts[int(m.group(1))], html)
    return html


def build_page(num: str) -> None:
    meta = BY_NUM[num]
    src = SRC / meta["src"]
    if not src.exists():
        # chapters.json 里已经规划了全部章节，但源稿是逐章生成的。
        # 全量构建时跳过尚未写的章节，而不是抛 FileNotFoundError。
        print(f"skip {num} (no source yet: src/{meta['src']})")
        return
    md = src.read_text(encoding="utf-8")

    # 先取出 ```html 代码块（里面可能含 $...$，不能被当成正文公式处理），
    # 再保护数学公式；最后把 html 块里的公式单独还原。
    md, raw_html = protect_html(md)
    md, math = protect_math(md)

    # escape=False: raw HTML blocks written directly in the Markdown (exercise
    # cards, callout boxes) must pass through instead of being shown as text.
    parser = mistune.create_markdown(
        plugins=["table", "footnotes", "strikethrough", "task_lists"],
        escape=False,
    )
    body = parser(md)
    body = restore(body, math, raw_html)
    body = enhance(body)
    # 源稿的 H1 只用于取标题，正文里不再重复显示
    body = re.sub(r"<h1[^>]*>.*?</h1>\s*", "", body, count=1, flags=re.S)
    body, toc = add_heading_ids(body)

    # chapter navigation
    idx = [c["num"] for c in CHAPTERS].index(num)
    prev_c = CHAPTERS[idx - 1] if idx > 0 else None
    next_c = CHAPTERS[idx + 1] if idx < len(CHAPTERS) - 1 else None

    def nav_item(c, cls: str, label: str) -> str:
        """链接到相邻讲；源稿尚未写时显示为「待生成」，避免死链。"""
        if c is None:
            return '<span class="pn disabled"></span>'
        if not (SRC / c["src"]).exists():
            return (
                f'<span class="pn {cls} disabled"><span>{label}</span>'
                f'{c["short"]}（待生成）</span>'
            )
        return (
            f'<a class="pn {cls}" href="{c["file"]}"><span>{label}</span>'
            f'{c["short"]}</a>'
        )

    nav_prev = nav_item(prev_c, "prev", "上一章")
    nav_next = nav_item(next_c, "next", "下一章")

    toc_html = "".join(
        f'<a class="toc-l{t["level"]}" href="#{t["id"]}">{t["text"]}</a>'
        for t in toc
        if lvl_allowed(t["level"])
    )

    template = (TEMPLATES / "chapter.html").read_text(encoding="utf-8")
    html = (
        template.replace("{{TITLE}}", meta["title"])
        .replace("{{SHORT}}", meta["short"])
        .replace("{{PART}}", meta["part"])
        .replace("{{NUM}}", meta["num"])
        .replace("{{BODY}}", body)
        .replace("{{TOC}}", toc_html)
        .replace("{{PREV}}", nav_prev)
        .replace("{{NEXT}}", nav_next)
        .replace("{{SUBTITLE}}", meta.get("subtitle", ""))
    )
    (ROOT / meta["file"]).write_text(html, encoding="utf-8")
    print(f"built {meta['file']}  ({len(html) // 1024} KB)")


def lvl_allowed(level: int) -> bool:
    return level in (2, 3)


def update_index_counts() -> None:
    """Write the figure/exercise totals into index.html.

    The landing page used to count them with fetch(), which browsers block for
    file:// pages -- so the tiles showed a dash when opened from disk. Counting
    at build time keeps the numbers correct offline; the fetch script remains as
    progressive enhancement and simply leaves these values alone when it fails.
    """
    index = ROOT / "index.html"
    if not index.exists():
        return
    viz = ex = 0
    for c in CHAPTERS:
        page = ROOT / c["file"]
        if not page.exists():
            continue
        html = page.read_text(encoding="utf-8")
        viz += html.count('<div class="viz"')
        ex += html.count('<div class="exercise"') + html.count('<div class="check"')
    html = index.read_text(encoding="utf-8")
    html = re.sub(
        r'(<div class="value" id="viz-count">)[^<]*(</div>)',
        rf"\g<1>{viz}\g<2>",
        html,
    )
    html = re.sub(
        r'(<div class="value" id="ex-count">)[^<]*(</div>)',
        rf"\g<1>{ex}\g<2>",
        html,
    )
    index.write_text(html, encoding="utf-8")
    print(f"index counts: {viz} figures, {ex} exercises")


if __name__ == "__main__":
    wanted = sys.argv[1:] or [c["num"] for c in CHAPTERS]
    for n in wanted:
        if n in BY_NUM:
            build_page(n)
        else:
            print(f"skip unknown chapter {n}")
    update_index_counts()
