#!/usr/bin/env python3
"""Compile preprint/manuscript.pdf directly from preprint/manuscript.md.

Single-source plain-white academic manuscript builder using standard
Times-metric serif (Liberation Serif + FreeSerif math glyphs), booktabs-style
three-line tables, vector SVG Figure 1, TeX-grade display equations, and plain
centered page numbers via headless Chromium / Playwright.

Run from the repository root:
    python3 preprint/build_pdf.py
"""

from __future__ import annotations

import base64
from html import escape
import re
import tempfile
from pathlib import Path

PREPRINT_DIR = Path(__file__).resolve().parent
MANUSCRIPT_MD = PREPRINT_DIR / "manuscript.md"
OUTPUT_PDF = PREPRINT_DIR / "manuscript.pdf"

_MATH_SYMBOLS = {
    "Delta": "&Delta;",
    "mu": "<i>&mu;</i>",
    "rho": "<i>&rho;</i>",
    "ell": '<span class="math-sym">&#x2113;</span>',
    "in": " &isin; ",
    "subseteq": " &sube; ",
    "cup": " &cup; ",
    "pm": "&plusmn;",
    "infty": "&infin;",
    "dots": "&hellip;",
    "cdot": " &middot; ",
    "times": " &times; ",
    "le": " &le; ",
    "ge": " &ge; ",
    "neq": " &ne; ",
    "mid": '<span class="op">|</span>',
    "min": "min",
    "log": '<span class="fn">log</span>',
    "qquad": '<span class="eq-gap"></span>',
    "{": "{",
    "}": "}",
    "%": "%",
}

_MATHCAL = {
    "C": '<span class="math-sym">&#x1D49E;</span>',
    "O": '<span class="math-sym">&#x1D4AA;</span>',
}

_MATHBB = {
    "R": '<span class="math-sym">&#x211D;</span>',
    "I": '<span class="math-sym">&#x1D540;</span>',
}

_SUP_TRANS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


def img_to_data_uri(path: Path) -> str:
    mime = "image/svg+xml" if path.suffix.lower() == ".svg" else "image/png"
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:{mime};base64,{data}"


def _read_braced(src: str, pos: int) -> tuple[str, int]:
    """Read a ``{...}`` group or a single token starting at ``pos``."""
    n = len(src)
    while pos < n and src[pos].isspace():
        pos += 1
    if pos >= n:
        return "", pos
    if src[pos] == "{":
        depth = 0
        start = pos + 1
        while pos < n:
            if src[pos] == "\\" and pos + 1 < n:
                pos += 2
                continue
            if src[pos] == "{":
                depth += 1
            elif src[pos] == "}":
                depth -= 1
                if depth == 0:
                    return src[start:pos], pos + 1
            pos += 1
        return src[start:], n
    if src[pos] == "\\":
        m = re.match(r"\\[A-Za-z]+|\\.", src[pos:])
        token = m.group(0) if m else src[pos]
        return token, pos + len(token)
    return src[pos], pos + 1


def _find_matching_right(src: str, pos: int) -> tuple[str, str, int]:
    """Read content between ``\\left<open>`` and its matching ``\\right<close>``."""
    depth = 1
    start = pos
    n = len(src)
    while pos < n:
        if src.startswith(r"\left", pos):
            depth += 1
            pos += 5
            if pos < n:
                pos += 1
            continue
        if src.startswith(r"\right", pos):
            depth -= 1
            if depth == 0:
                close_pos = pos + 6
                close_tok = src[close_pos] if close_pos < n else ""
                return src[start:pos], close_tok, close_pos + (1 if close_tok else 0)
            pos += 6
            continue
        pos += 1
    return src[start:], "", n


def _parse_sub_sup(src: str, pos: int) -> tuple[str | None, str | None, int]:
    sub = sup = None
    n = len(src)
    while True:
        while pos < n and src[pos].isspace():
            pos += 1
        if pos < n and src[pos] == "_" and sub is None:
            sub, pos = _read_braced(src, pos + 1)
        elif pos < n and src[pos] == "^" and sup is None:
            sup, pos = _read_braced(src, pos + 1)
        else:
            break
    return sub, sup, pos


def render_latex_math(expr: str, *, display: bool = False) -> str:
    """Convert the manuscript's LaTeX math subset into TeX-styled HTML."""
    out: list[str] = []
    pos = 0
    n = len(expr)
    while pos < n:
        ch = expr[pos]
        if ch.isspace():
            pos += 1
            continue
        if ch == "\\":
            if pos + 1 < n and not expr[pos + 1].isalpha():
                sym = expr[pos + 1]
                out.append(_MATH_SYMBOLS.get(sym, escape(sym)))
                pos += 2
                continue
            m = re.match(r"\\([A-Za-z]+)", expr[pos:])
            cmd = m.group(1) if m else ""
            pos += 1 + len(cmd)

            if cmd == "frac":
                num_raw, pos = _read_braced(expr, pos)
                den_raw, pos = _read_braced(expr, pos)
                tall = " frac-tall" if (r"\sum" in num_raw or r"\sum" in den_raw) else ""
                out.append(
                    f'<span class="frac{tall}">'
                    f'<span class="num">{render_latex_math(num_raw, display=display)}</span>'
                    f'<span class="den">{render_latex_math(den_raw, display=display)}</span>'
                    f"</span>"
                )
            elif cmd == "sum":
                sub_raw, sup_raw, pos = _parse_sub_sup(expr, pos)
                lim_html = render_latex_math(sub_raw) if sub_raw else ""
                sup_html = f'<span class="lim">{render_latex_math(sup_raw)}</span>' if sup_raw else ""
                out.append(
                    f'<span class="sum-op">{sup_html}'
                    f'<span class="sym">&sum;</span>'
                    f'<span class="lim">{lim_html}</span></span>'
                )
            elif cmd == "left":
                open_tok = expr[pos] if pos < n else ""
                pos += 1 if open_tok else 0
                inner_raw, close_tok, pos = _find_matching_right(expr, pos)
                inner_html = render_latex_math(inner_raw, display=display)
                if open_tok == "[" and close_tok == "]":
                    sub_raw, sup_raw, pos = _parse_sub_sup(expr, pos)
                    exp_html = (
                        f'<span class="br-exp">{render_latex_math(sup_raw)}</span>'
                        if sup_raw else ""
                    )
                    out.append(
                        f'<span class="br-wrap"><span class="br-l"></span>'
                        f'<span class="br-inner">{inner_html}</span>'
                        f'<span class="br-r"></span>{exp_html}</span>'
                    )
                else:
                    out.append(f"{escape(open_tok)}{inner_html}{escape(close_tok)}")
            elif cmd == "bar":
                arg, pos = _read_braced(expr, pos)
                base_html = f'<span class="overline">{render_latex_math(arg)}</span>'
                sub_raw, sup_raw, pos = _parse_sub_sup(expr, pos)
                if sub_raw is not None and sup_raw is not None:
                    out.append(
                        f'{base_html}<span class="subsup">'
                        f'<span class="sup-s">{render_latex_math(sup_raw)}</span>'
                        f'<span class="sub-s">{render_latex_math(sub_raw)}</span></span>'
                    )
                else:
                    out.append(base_html)
                    if sub_raw is not None:
                        out.append(f"<sub>{render_latex_math(sub_raw)}</sub>")
                    if sup_raw is not None:
                        out.append(f"<sup>{render_latex_math(sup_raw)}</sup>")
            elif cmd in {"mathrm", "text"}:
                arg, pos = _read_braced(expr, pos)
                out.append(escape(arg))
            elif cmd == "mathbf":
                arg, pos = _read_braced(expr, pos)
                out.append(f"<b>{escape(arg)}</b>")
            elif cmd == "mathcal":
                arg, pos = _read_braced(expr, pos)
                out.append(_MATHCAL.get(arg.strip(), escape(arg)))
            elif cmd == "mathbb":
                arg, pos = _read_braced(expr, pos)
                out.append(_MATHBB.get(arg.strip(), escape(arg)))
            elif cmd in _MATH_SYMBOLS:
                out.append(_MATH_SYMBOLS[cmd])
            else:
                out.append(escape("\\" + cmd))
            continue

        if ch in {"_", "^"}:
            sub_raw, sup_raw, pos = _parse_sub_sup(expr, pos)
            if sub_raw is not None and sup_raw is not None:
                out.append(
                    f'<span class="subsup">'
                    f'<span class="sup-s">{render_latex_math(sup_raw)}</span>'
                    f'<span class="sub-s">{render_latex_math(sub_raw)}</span></span>'
                )
            elif sub_raw is not None:
                out.append(f"<sub>{render_latex_math(sub_raw)}</sub>")
            elif sup_raw is not None:
                out.append(f"<sup>{render_latex_math(sup_raw)}</sup>")
            continue

        if ch == "{":
            grp, pos = _read_braced(expr, pos)
            out.append(render_latex_math(grp, display=display))
            continue

        if ch == "-":
            prev = out[-1] if out else ""
            unary = (
                not prev
                or prev in {"(", "[", ",", ", ", "+", "&minus;"}
                or prev.startswith('<span class="op">')
            )
            out.append("&minus;" if unary else '<span class="op">&minus;</span>')
            pos += 1
            continue

        if ch in "=<>+":
            prev = out[-1] if out else ""
            if ch == "+" and (
                not prev
                or prev in {"(", "[", ",", ", "}
                or prev.startswith('<span class="op">')
            ):
                out.append("+")
            else:
                out.append(f'<span class="op">{escape(ch)}</span>')
            pos += 1
            continue

        if ch == ",":
            out.append(", ")
            pos += 1
            continue

        if ch == ":":
            out.append('<span class="op">:</span>')
            pos += 1
            continue

        if ch.isalpha():
            m = re.match(r"[A-Za-z]+", expr[pos:])
            word = m.group(0)
            pos += len(word)
            if (
                len(out) >= 2
                and out[-1] == "|"
                and out[-2] not in {"(", "["}
                and not out[-2].startswith('<span class="op">')
            ):
                out.append("&thinsp;")
            out.append(f"<i>{word}</i>")
            continue

        if ch.isdigit():
            m = re.match(r"[0-9]+(?:\.[0-9]+)?", expr[pos:])
            num = m.group(0)
            pos += len(num)
            out.append(num)
            continue

        out.append(escape(ch))
        pos += 1

    html = "".join(out)
    html = re.sub(r"\s+", " ", html).strip()
    html = re.sub(r"<sub>(.*?)</sub>", lambda m: "<sub>" + m.group(1).replace(", ", ",") + "</sub>", html)
    return html


def _format_url_display(url: str) -> str:
    """Insert invisible wrap hints after path slashes without breaking 'https://'."""
    safe = escape(url)
    return re.sub(r"(?<!:)(?<!:/)/", "/<wbr />", safe)


def _format_code(text: str) -> str:
    safe = escape(text)
    if len(text) > 14 or "/" in text or " " in text:
        safe = safe.replace("/", "/<wbr />").replace("_", "_<wbr />")
        return f'<code class="code-brk">{safe}</code>'
    return f"<code>{safe}</code>"


def render_inline_md(text: str) -> str:
    """Render inline Markdown, inline LaTeX math, code spans, and links to HTML."""
    tokens: list[str] = []

    def stash(html_frag: str) -> str:
        idx = len(tokens)
        tokens.append(html_frag)
        return f"\x00TOK{idx}\x00"

    # 1. Inline code spans
    text = re.sub(r"`([^`]+)`", lambda m: stash(_format_code(m.group(1))), text)
    # 2. Inline math $...$
    text = re.sub(
        r"\$([^$\n]+)\$",
        lambda m: stash(f'<span class="math">{render_latex_math(m.group(1))}</span>'),
        text,
    )
    # 3. Markdown links [label](url)
    text = re.sub(
        r"\[([^\]]+)\]\(([^)]+)\)",
        lambda m: stash(
            f'<a href="{escape(m.group(2), quote=True)}">'
            f"{_format_url_display(m.group(1)) if m.group(1).startswith('http') else escape(m.group(1))}</a>"
        ),
        text,
    )
    # 4. Bare URLs
    text = re.sub(
        r"(https?://[^\s<>()]+)",
        lambda m: _stash_bare_url(m.group(1), stash),
        text,
    )
    # 5. Escape plain text before applying bold / italic formatting
    text = escape(text)
    # Bold then italic
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)
    # Convert Unicode superscript exponents (e.g. 10⁻¹⁶) to clean HTML <sup>
    text = re.sub(
        r"([⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+)",
        lambda m: "<sup>" + m.group(1).translate(_SUP_TRANS).replace("-", "&minus;") + "</sup>",
        text,
    )
    # Non-breaking typography polish
    text = re.sub(r"\b(Figure|Table|Section|Eq\.)\s+", r"\1&nbsp;", text)
    text = re.sub(r"(\d)\s+(s\b|×)", r"\1&nbsp;\2", text)
    text = text.replace("× ", "&times;&nbsp;")

    for idx, frag in enumerate(tokens):
        text = text.replace(f"\x00TOK{idx}\x00", frag)
    return text


def _stash_bare_url(raw_url: str, stash) -> str:
    trailing = ""
    while raw_url and raw_url[-1] in ".,;:":
        trailing = raw_url[-1] + trailing
        raw_url = raw_url[:-1]
    return stash(f'<a href="{escape(raw_url, quote=True)}">{_format_url_display(raw_url)}</a>') + trailing


def _render_table(caption_line: str, table_lines: list[str]) -> str:
    headers = [c.strip() for c in table_lines[0].strip().strip("|").split("|")]
    aligns = [c.strip() for c in table_lines[1].strip().strip("|").split("|")]
    is_num = [a.endswith(":") and not a.startswith(":") for a in aligns]
    rows = [
        [c.strip() for c in line.strip().strip("|").split("|")]
        for line in table_lines[2:]
        if line.strip().startswith("|")
    ]
    compact = " compact" if len(headers) >= 6 else ""
    thead_cells = []
    for i, h in enumerate(headers):
        cls = ' class="num-col"' if is_num[i] else ""
        thead_cells.append(f"<th{cls}>{render_inline_md(h)}</th>")
    tbody_rows = []
    for row in rows:
        tds = []
        for i, cell in enumerate(row):
            classes = []
            if is_num[i]:
                classes.append("num-col")
            elif len(headers) == 4 and i == 0:
                classes.append("cap-col")
            elif len(headers) == 4 and i == 3:
                classes.append("csa-col")
            cls = f' class="{" ".join(classes)}"' if classes else ""
            tds.append(f"<td{cls}>{render_inline_md(cell)}</td>")
        tbody_rows.append("<tr>" + "".join(tds) + "</tr>")
    return (
        '<div class="table-block">\n'
        f'  <p class="table-caption">{render_inline_md(caption_line)}</p>\n'
        f'  <table class="three-line{compact}">\n'
        f'    <thead><tr>{"".join(thead_cells)}</tr></thead>\n'
        f'    <tbody>\n      ' + "\n      ".join(tbody_rows) + "\n    </tbody>\n"
        "  </table>\n</div>"
    )


def _render_figure(img_rel: str, alt: str, caption_line: str, base_dir: Path) -> str:
    fig_path = base_dir / img_rel
    # Prefer vector SVG sibling when present (e.g. Figure1.svg for crisp vector text)
    svg_sibling = fig_path.with_suffix(".svg")
    chosen = svg_sibling if svg_sibling.is_file() else fig_path
    uri = img_to_data_uri(chosen)
    fig_cls = ""
    m = re.search(r"Figure(\d+)", fig_path.stem)
    if m:
        fig_cls = f" fig{m.group(1)}"
    return (
        f'<div class="figure-block{fig_cls}">\n'
        f'  <img src="{uri}" alt="{escape(alt, quote=True)}" />\n'
        f'  <p class="figure-caption">{render_inline_md(caption_line)}</p>\n'
        "</div>"
    )


def _render_display_eq(line: str) -> str:
    body = line.strip()
    if body.startswith("$$") and body.endswith("$$"):
        body = body[2:-2].strip()
    tag = ""
    m = re.search(r"\\tag\{([^}]+)\}\s*$", body)
    if m:
        tag = m.group(1).strip()
        body = body[: m.start()].strip()
    return (
        '<div class="eq-row">\n'
        f'  <div class="eq-body"><span class="eq-expr">{render_latex_math(body, display=True)}</span></div>\n'
        f'  <span class="eq-num">({escape(tag)})</span>\n'
        "</div>"
    )


def _parse_header_block(lines: list[str]) -> tuple[str, str]:
    title = ""
    author_line = ""
    affil_lines: list[str] = []
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith("# "):
            title = line[2:].strip()
        elif not author_line and line.startswith("**") and line.endswith("**"):
            author_line = line[2:-2].replace(r"\*", "*")
        else:
            affil_lines.append(line.replace(r"\*", "*"))

    title_html = escape(title)
    title_html = title_html.replace("co-dependency", '<span class="nowrap">co-dependency</span>')
    title_html = title_html.replace("CRISPR-Cas9", '<span class="nowrap">CRISPR-Cas9</span>')

    author_html = re.sub(r"([¹²³⁴⁵⁶⁷⁸⁹]+,\*|\*|[¹²³⁴⁵⁶⁷⁸⁹]+)", lambda m: f"<sup>{m.group(1).translate(_SUP_TRANS)}</sup>", escape(author_line))

    rendered_affils = []
    for af in affil_lines:
        af_html = render_inline_md(af)
        af_html = re.sub(r"^([¹²³⁴⁵⁶⁷⁸⁹\*])", lambda m: f"<sup>{m.group(1).translate(_SUP_TRANS)}</sup>", af_html)
        af_html = af_html.replace(" | ", " &nbsp;|&nbsp; ")
        rendered_affils.append(af_html)

    header_html = (
        '<div class="title-block">\n'
        f'  <h1 class="title">{title_html}</h1>\n'
        f'  <p class="author-name">{author_html}</p>\n'
        f'  <p class="affiliations">{"<br />".join(rendered_affils)}</p>\n'
        "</div>"
    )
    return title, header_html


def _stylesheet() -> str:
    return """  @page {
    size: A4 portrait;
    margin: 22.5mm 23.5mm;
  }

  * { box-sizing: border-box; }

  html, body {
    margin: 0;
    padding: 0;
    background: #ffffff;
    color: #000000;
    font-family: "Liberation Serif", "FreeSerif", "Times New Roman", Times, Georgia, serif;
    font-size: 10.6pt;
    line-height: 1.44;
    -webkit-font-smoothing: antialiased;
    text-rendering: optimizeLegibility;
  }

  .title-block { text-align: center; margin: 0 0 14pt 0; }
  h1.title { font-size: 14.6pt; line-height: 1.28; font-weight: 700; color: #000000; margin: 0 0 9pt 0; }
  .author-name { font-size: 11.2pt; font-weight: 400; color: #000000; margin: 0 0 3pt 0; text-align: center; }
  .affiliations { font-size: 9.8pt; line-height: 1.42; color: #000000; margin: 0; text-align: center; }

  .abstract-section { margin: 0 0 11pt 0; }
  .abstract-heading { font-size: 11.6pt; font-weight: 700; color: #000000; margin: 0 0 5pt 0; text-align: left; break-after: avoid; page-break-after: avoid; }
  .keywords { font-size: 10pt; line-height: 1.4; color: #000000; margin: 6pt 0 0 0; text-align: left; hyphens: none; }

  h2 { font-size: 11.6pt; line-height: 1.3; font-weight: 700; color: #000000; margin: 13pt 0 5pt 0; break-after: avoid; page-break-after: avoid; }
  h3 { font-size: 10.7pt; line-height: 1.32; font-weight: 700; color: #000000; margin: 10pt 0 4pt 0; break-after: avoid; page-break-after: avoid; }

  p { margin: 0 0 6.5pt 0; color: #000000; text-align: justify; hyphens: auto; orphans: 3; widows: 3; }
  p.eq-lead { break-after: avoid; page-break-after: avoid; }

  .math { font-family: "Liberation Serif", "FreeSerif", "DejaVu Serif", serif; font-size: 10.6pt; color: #000000; white-space: nowrap; }
  .math i, .eq-body i { font-style: italic; }
  .math-sym { font-family: "FreeSerif", "DejaVu Serif", serif; font-style: normal; }
  .math .op, .eq-body .op { display: inline-block; padding: 0 2.4pt; }
  .math .fn, .eq-body .fn { display: inline-block; padding: 0 1.6pt; font-style: normal; }
  .math sub, .math sup, .eq-body sub, .eq-body sup { font-size: 72%; line-height: 0; }

  .eq-row { display: flex; align-items: center; justify-content: space-between; margin: 7.5pt 0 8.5pt 0; padding: 1.5pt 0; break-inside: avoid; page-break-inside: avoid; }
  .eq-body { flex: 1; display: flex; align-items: center; justify-content: center; font-family: "Liberation Serif", "FreeSerif", "DejaVu Serif", serif; font-size: 10.6pt; line-height: 1.28; color: #000000; }
  .eq-expr { display: inline-flex; align-items: center; justify-content: center; flex-wrap: nowrap; }
  .eq-num { font-family: "Liberation Serif", "Times New Roman", Times, serif; font-size: 10.2pt; color: #000000; padding-left: 10pt; white-space: nowrap; }
  .eq-gap { display: inline-block; width: 20pt; }

  .frac { display: inline-flex; flex-direction: column; align-items: center; vertical-align: middle; margin: 0 3pt; line-height: 1.14; }
  .frac .num { display: block; width: 100%; text-align: center; padding: 1.5pt 4pt 2pt 4pt; border-bottom: 0.65pt solid #000000; font-size: 10pt; white-space: nowrap; }
  .frac .den { display: block; text-align: center; padding: 2pt 4pt 1pt 4pt; font-size: 10pt; white-space: nowrap; }
  .frac.frac-tall .num { padding: 2pt 5pt 4.5pt 5pt; }
  .frac.frac-tall .den { padding: 4.5pt 5pt 2.5pt 5pt; }

  .sum-op { display: inline-flex; flex-direction: column; align-items: center; justify-content: center; vertical-align: -0.38em; margin: 0 2.5pt; line-height: 0.92; }
  .sum-op .sym { font-family: "FreeSerif", "Liberation Serif", serif; font-size: 14.5pt; font-style: normal; line-height: 0.95; }
  .sum-op .lim { font-size: 7.2pt; margin-top: 1.5pt; white-space: nowrap; }

  .overline { display: inline-block; border-top: 0.6pt solid #000000; padding-top: 0.6pt; line-height: 0.92; }

  .subsup { display: inline-flex; flex-direction: column; align-items: flex-start; justify-content: center; vertical-align: -0.18em; line-height: 0.92; margin-left: 0.6pt; margin-right: 0.8pt; }
  .subsup .sup-s { font-size: 6.4pt; line-height: 1.0; margin-bottom: 1.3pt; }
  .subsup .sub-s { font-size: 6.7pt; line-height: 1.0; }

  .br-wrap { display: inline-flex; align-items: center; }
  .br-inner { display: inline-block; padding: 1pt 1pt; }
  .br-l { display: inline-block; width: 3.4pt; align-self: stretch; border-left: 0.85pt solid #000000; border-top: 0.85pt solid #000000; border-bottom: 0.85pt solid #000000; margin-right: 2.5pt; }
  .br-r { display: inline-block; width: 3.4pt; align-self: stretch; border-right: 0.85pt solid #000000; border-top: 0.85pt solid #000000; border-bottom: 0.85pt solid #000000; margin-left: 2.5pt; }
  .br-exp { align-self: flex-start; font-size: 7.2pt; margin-top: -3.5pt; margin-left: 1pt; }

  .nowrap { white-space: nowrap; }
  code { font-family: "Liberation Mono", "Courier New", Courier, monospace; font-size: 8.8pt; background: transparent; color: #000000; white-space: nowrap; }
  code.code-brk { white-space: normal; }
  a { color: #000000; text-decoration: none; }
  strong { color: #000000; }
  sup, sub { font-size: 70%; line-height: 0; }

  .table-block { margin: 10pt 0 11pt 0; break-inside: avoid; page-break-inside: avoid; }
  .table-caption { font-size: 9.4pt; line-height: 1.38; color: #000000; margin: 0 0 4.5pt 0; text-align: justify; hyphens: auto; }
  table.three-line { width: 100%; border-collapse: collapse; font-size: 8.4pt; line-height: 1.32; border-top: 1.2pt solid #000000; border-bottom: 1.2pt solid #000000; background: #ffffff; }
  table.three-line thead th { background: #ffffff; color: #000000; font-weight: 700; text-align: left; padding: 4pt 3.8pt; border-bottom: 0.65pt solid #000000; vertical-align: bottom; }
  table.three-line thead th.num-col, table.three-line tbody td.num-col { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
  table.three-line tbody td { background: #ffffff; padding: 3pt 3.8pt; border: none; vertical-align: top; color: #000000; }
  table.three-line td.cap-col { width: 23%; }
  table.three-line td.csa-col { width: 33%; }
  table.three-line code { font-size: 7.6pt; }
  table.three-line.compact thead th, table.three-line.compact tbody td { padding: 3pt 3pt; }

  .figure-block { margin: 10pt 0 11pt 0; padding: 0; background: #ffffff; break-inside: avoid; page-break-inside: avoid; }
  .figure-block img { display: block; width: 100%; height: auto; margin: 0 auto 5pt auto; }
  .figure-block.fig2 img, .figure-block.fig3 img { width: 92%; }
  .figure-caption { font-size: 9.3pt; line-height: 1.38; color: #000000; margin: 0; text-align: justify; hyphens: auto; }
  .figure-caption code { font-size: 8.2pt; }

  .declarations-block p { font-size: 9.9pt; line-height: 1.42; margin-bottom: 4.5pt; text-align: left; hyphens: none; }
  .declarations-block code { font-size: 8.4pt; }

  ul.references { list-style: none; padding-left: 0; margin: 4pt 0 0 0; }
  ul.references li { font-size: 9.5pt; line-height: 1.38; color: #000000; padding-left: 18pt; text-indent: -18pt; margin-bottom: 4pt; text-align: left; hyphens: none; overflow-wrap: break-word; }"""


def build_html(md_path: Path = MANUSCRIPT_MD) -> str:
    """Parse ``manuscript.md`` into a self-contained HTML document for PDF printing."""
    raw = md_path.read_text(encoding="utf-8")
    lines = raw.splitlines()
    base_dir = md_path.parent

    # Split title/author header before the first horizontal rule '---'
    try:
        first_hr = next(i for i, ln in enumerate(lines) if ln.strip() == "---")
    except StopIteration as exc:
        raise ValueError("manuscript.md must contain a '---' separator after the title block") from exc

    title, header_html = _parse_header_block(lines[:first_hr])
    body_parts: list[str] = [header_html]

    section_mode = "normal"
    in_abstract = False
    in_decl = False
    ref_items: list[str] = []

    def close_containers() -> None:
        nonlocal in_abstract, in_decl
        if in_abstract:
            body_parts.append("</div>")
            in_abstract = False
        if in_decl:
            body_parts.append("</div>")
            in_decl = False
        if ref_items:
            body_parts.append('<ul class="references">\n  ' + "\n  ".join(ref_items) + "\n</ul>")
            ref_items.clear()

    i = first_hr + 1
    n = len(lines)
    while i < n:
        line = lines[i].strip()
        if not line or line == "---":
            i += 1
            continue

        if line.startswith("## "):
            close_containers()
            heading = line[3:].strip()
            if heading == "Abstract":
                section_mode = "abstract"
                in_abstract = True
                body_parts.append('<div class="abstract-section">')
                body_parts.append('<h2 class="abstract-heading">Abstract</h2>')
            elif heading == "Additional Information":
                section_mode = "decl"
                body_parts.append(f"<h2>{render_inline_md(heading)}</h2>")
                body_parts.append('<div class="declarations-block">')
                in_decl = True
            elif heading == "References":
                section_mode = "refs"
                body_parts.append(f"<h2>{render_inline_md(heading)}</h2>")
            else:
                section_mode = "normal"
                body_parts.append(f"<h2>{render_inline_md(heading)}</h2>")
            i += 1
            continue

        if line.startswith("### "):
            close_containers()
            body_parts.append(f"<h3>{render_inline_md(line[4:].strip())}</h3>")
            i += 1
            continue

        if section_mode == "refs" and line.startswith("- "):
            ref_items.append(f"<li>{render_inline_md(line[2:].strip())}</li>")
            i += 1
            continue

        # Image + following caption paragraph
        img_m = re.fullmatch(r"!\[([^\]]*)\]\(([^)]+)\)", line)
        if img_m:
            alt, img_rel = img_m.group(1), img_m.group(2)
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            caption = lines[j].strip() if j < n else ""
            body_parts.append(_render_figure(img_rel, alt, caption, base_dir))
            i = j + 1
            continue

        # Table caption followed by GFM pipe table
        if line.startswith("**Table "):
            j = i + 1
            while j < n and not lines[j].strip():
                j += 1
            table_lines: list[str] = []
            while j < n and lines[j].strip().startswith("|"):
                table_lines.append(lines[j].strip())
                j += 1
            if len(table_lines) >= 2:
                body_parts.append(_render_table(line, table_lines))
                i = j
                continue

        # Display equation block $$...$$
        if line.startswith("$$") and line.endswith("$$"):
            body_parts.append(_render_display_eq(line))
            i += 1
            continue

        # Regular paragraph (check if next non-empty line is a display equation -> eq-lead)
        j = i + 1
        while j < n and not lines[j].strip():
            j += 1
        next_is_eq = j < n and lines[j].strip().startswith("$$")
        if section_mode == "abstract" and line.startswith("**Keywords:**"):
            body_parts.append(f'<p class="keywords">{render_inline_md(line)}</p>')
        elif next_is_eq:
            body_parts.append(f'<p class="eq-lead">{render_inline_md(line)}</p>')
        else:
            body_parts.append(f"<p>{render_inline_md(line)}</p>")
        i += 1

    close_containers()

    return (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8" />\n'
        f"<title>{escape(title)}</title>\n"
        f"<style>\n{_stylesheet()}\n</style>\n</head>\n<body>\n\n"
        + "\n\n".join(body_parts)
        + "\n\n</body>\n</html>\n"
    )


def render_pdf(md_path: Path = MANUSCRIPT_MD, output_pdf: Path = OUTPUT_PDF) -> Path:
    from playwright.sync_api import sync_playwright

    html = build_html(md_path)
    footer_template = (
        '<div style="width:100%; font-family:\'Liberation Serif\', \'Times New Roman\', serif; '
        'font-size:9.5pt; color:#000000; text-align:center; padding-bottom:5.5mm;">'
        '<span class="pageNumber"></span></div>'
    )
    with tempfile.NamedTemporaryFile("w", suffix=".html", encoding="utf-8", delete=False) as tf:
        tf.write(html)
        html_path = Path(tf.name)
    try:
        with sync_playwright() as p:
            browser = p.chromium.launch()
            page = browser.new_page()
            page.goto(html_path.as_uri(), wait_until="networkidle")
            page.pdf(
                path=str(output_pdf),
                format="A4",
                print_background=True,
                display_header_footer=True,
                header_template="<div></div>",
                footer_template=footer_template,
                margin={"top": "22.5mm", "bottom": "22.5mm", "left": "23.5mm", "right": "23.5mm"},
            )
            browser.close()
    finally:
        html_path.unlink(missing_ok=True)
    return output_pdf


def main() -> None:
    pdf_path = render_pdf()
    size = pdf_path.stat().st_size
    print(f"Built {pdf_path} ({size:,} bytes / {size / (1024 * 1024):.2f} MiB)")


if __name__ == "__main__":
    main()
