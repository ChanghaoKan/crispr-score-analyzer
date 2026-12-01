#!/usr/bin/env python3
"""Reproduce preprint figures for CRISPR Score Analyzer.

Run from the repository root:
    python preprint/generate_figures.py

Generates Figure 1 (vector software architecture and analytical workflow
schematic, exported to Figure1.svg, vector Figure1.pdf, and 300-DPI
Figure1.png when headless Chrome/Chromium is available) and regenerates all
quantitative panels for Figure 2 and Figure 3 directly from
data/depmap_chronos.npz using the public analysis and plotting routines from
``crispr_score_analyzer``.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from crispr_score_analyzer.analysis_core import (  # noqa: E402
    analyze_dataset,
    gene_correlation_matrix,
    get_lineage_frame,
    lineage_preference,
    read_builtin_matrix,
)
from crispr_score_analyzer.codependency import (  # noqa: E402
    create_codependency_scan_plot,
    create_gene_pair_scatter,
    gene_pair_scatter_frame,
    genomewide_codependency,
)
from crispr_score_analyzer.figure_export import render_figure_bytes  # noqa: E402
from crispr_score_analyzer.plotting import (  # noqa: E402
    create_correlation_heatmap,
    create_multilayer_rank_plot,
    create_preference_plot,
    create_rank_plot,
    get_plot_theme,
)

OUT = ROOT / "preprint" / "figures"
OUT.mkdir(parents=True, exist_ok=True)


def _u_minus(text: str) -> str:
    """Replace ASCII hyphen minus signs before digits with typographic Unicode minus."""
    return text.replace("-", "−")


def save_panel(fig: go.Figure, out_dir: Path, stem: str, width: int, height: int) -> Path:
    png_bytes = render_figure_bytes(fig, "png", width=width, height=height, scale=3)
    png_path = out_dir / f"{stem}.png"
    png_path.write_bytes(png_bytes)
    print(f"Rendered {stem}.png ({len(png_bytes) // 1024} KB)")
    return png_path


def load_label_font(size: int) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    for path in (
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
    ):
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def compose_2x2(
    panels: list[tuple[str, Path]],
    out_path: Path,
    canvas_w: int = 2400,
    pad_x: int = 36,
    pad_y: int = 32,
    gap_x: int = 32,
    gap_y: int = 34,
) -> None:
    """Arrange four equal-width panel PNGs into a 2x2 publication figure with bold A/B/C/D labels."""
    col_w = (canvas_w - 2 * pad_x - gap_x) // 2
    imgs = []
    for label, path in panels:
        im = Image.open(path).convert("RGB")
        scale = col_w / im.width
        resized = im.resize((col_w, int(round(im.height * scale))), Image.Resampling.LANCZOS)
        imgs.append((label, resized))

    row1_h = max(imgs[0][1].height, imgs[1][1].height)
    row2_h = max(imgs[2][1].height, imgs[3][1].height)
    label_band = 52
    canvas_h = pad_y + label_band + row1_h + gap_y + label_band + row2_h + pad_y

    canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)
    font = load_label_font(54)

    coords = [
        (pad_x, pad_y),
        (pad_x + col_w + gap_x, pad_y),
        (pad_x, pad_y + label_band + row1_h + gap_y),
        (pad_x + col_w + gap_x, pad_y + label_band + row1_h + gap_y),
    ]

    for (label, im), (x, y) in zip(imgs, coords):
        draw.text((x + 4, y), label, fill=(26, 29, 33), font=font)
        # Top-align panels within each row so titles and horizontal axes align cleanly.
        canvas.paste(im, (x, y + label_band))

    canvas.save(out_path, format="PNG", dpi=(300, 300), optimize=True)
    print(f"Composed {out_path.name} ({canvas.size[0]}x{canvas.size[1]} px, {out_path.stat().st_size // 1024} KB)")


def build_architecture_figure1(svg_path: Path, png_path: Path, pdf_path: Path) -> None:
    """Generate Figure 1: print-legible eLife-style vector architecture schematic (980x440)."""
    svg = """<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="980" height="440" viewBox="0 0 980 440">
  <defs>
    <marker id="arrow-indigo" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1.2 L 9 5 L 0 8.8 z" fill="#3C5488"/>
    </marker>
    <marker id="arrow-slate" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse">
      <path d="M 0 1.2 L 9 5 L 0 8.8 z" fill="#4A5568"/>
    </marker>
    <style>
      .stage-letter { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 18px; font-weight: 700; fill: #1A1D21; }
      .stage-title { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 14.5px; font-weight: 700; fill: #1A1D21; }
      .stage-title-core { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 14.5px; font-weight: 700; fill: #3C5488; }
      .stage-sub { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 11.8px; fill: #4B5563; }
      .box-title { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 13.4px; font-weight: 700; fill: #1A1D21; }
      .box-body { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 12px; fill: #2D3748; }
      .box-note { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 11px; fill: #526071; }
      .mono-tag { font-family: "Liberation Mono", "Courier New", monospace; font-size: 12.2px; font-weight: 700; fill: #3C5488; }
      .sub-divider { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; font-size: 10.6px; font-weight: 700; fill: #526071; letter-spacing: 0.6px; }
    </style>
  </defs>

  <!-- Pure white background -->
  <rect x="0" y="0" width="980" height="440" fill="#FFFFFF"/>

  <!-- Stage Headers (uniform charcoal panel letters A, B, C) -->
  <text x="14" y="26" class="stage-letter">A</text>
  <text x="35" y="25" class="stage-title">Inputs &amp; harmonization</text>
  <line x1="14" y1="35" x2="262" y2="35" stroke="#CBD5E1" stroke-width="1.2"/>

  <text x="304" y="26" class="stage-letter">B</text>
  <text x="325" y="25" class="stage-title-core">Shared analytical core</text>
  <text x="678" y="25" text-anchor="end" class="stage-sub">NumPy / pandas</text>
  <line x1="304" y1="35" x2="678" y2="35" stroke="#3C5488" stroke-width="1.5"/>

  <text x="720" y="26" class="stage-letter">C</text>
  <text x="741" y="25" class="stage-title">Interfaces &amp; outputs</text>
  <line x1="720" y1="35" x2="966" y2="35" stroke="#CBD5E1" stroke-width="1.2"/>

  <!-- ==================== COLUMN A: INPUTS ==================== -->
  <!-- Box A1 (y=48..162, center=105) -->
  <rect x="14" y="48" width="248" height="114" rx="4" fill="#F8F9FB" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="14" y="48" width="4" height="114" rx="2" fill="#3C5488"/>
  <text x="28" y="71" class="box-title">Built-in DepMap Public 26Q3</text>
  <text x="28" y="92" class="box-body">Chronos gene effect matrix</text>
  <text x="28" y="111" class="box-body">1,361 cell-line models · 30 lineages</text>
  <text x="28" y="130" class="box-body">18,434 genes · float32 binary</text>
  <text x="28" y="150" class="box-note">Non-commercial DepMap Terms</text>

  <!-- Box A2 (y=178..292, center=235) -->
  <rect x="14" y="178" width="248" height="114" rx="4" fill="#F8F9FB" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="14" y="178" width="4" height="114" rx="2" fill="#3C5488"/>
  <text x="28" y="201" class="box-title">Custom CRISPR screens</text>
  <text x="28" y="222" class="box-body">User-supplied UTF-8 CSV tables</text>
  <text x="28" y="241" class="box-body">Strict gene-header schema guard</text>
  <text x="28" y="260" class="box-body">Duplicate &amp; missingness audit</text>
  <text x="28" y="280" class="box-note">Optional disease-subtype filter</text>

  <!-- Box A3 (y=308..422, center=365) -->
  <rect x="14" y="308" width="248" height="114" rx="4" fill="#F8F9FB" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="14" y="308" width="4" height="114" rx="2" fill="#3C5488"/>
  <text x="28" y="331" class="box-title">Offline HGNC harmonization</text>
  <text x="28" y="352" class="box-body">40,402 unambiguous alias maps</text>
  <text x="28" y="371" class="box-body">Batch lists &amp; DepMap headers</text>
  <text x="28" y="390" class="box-body">Explicit alias &amp; unmatched log</text>
  <text x="28" y="410" class="box-note">Zero external network fetches</text>

  <!-- Converging Bus Arrows A -> B -->
  <line x1="262" y1="105" x2="283" y2="105" stroke="#3C5488" stroke-width="1.35"/>
  <line x1="262" y1="235" x2="283" y2="235" stroke="#3C5488" stroke-width="1.35"/>
  <line x1="262" y1="365" x2="283" y2="365" stroke="#3C5488" stroke-width="1.35"/>
  <line x1="283" y1="105" x2="283" y2="365" stroke="#3C5488" stroke-width="1.35"/>
  <line x1="283" y1="235" x2="300" y2="235" stroke="#3C5488" stroke-width="1.45" marker-end="url(#arrow-indigo)"/>

  <!-- ==================== COLUMN B: SHARED CORE ==================== -->
  <rect x="304" y="48" width="374" height="374" rx="5" fill="#F3F6FA" stroke="#3C5488" stroke-width="1.25"/>
  <text x="319" y="69" class="mono-tag">crispr_score_analyzer<tspan class="stage-sub" font-weight="400"> · float64 core</tspan></text>

  <!-- Module B1 (y=82..184) -->
  <rect x="318" y="82" width="346" height="102" rx="4" fill="#FFFFFF" stroke="#B8C5DC" stroke-width="1.05"/>
  <text x="331" y="103" class="box-title">1. Cohort-scoped essentiality ranking</text>
  <text x="331" y="125" class="box-body">Cohort mean <tspan font-style="italic">x&#772;</tspan><tspan dy="3" font-size="9.2" font-style="italic">g</tspan><tspan font-size="9.2">,</tspan><tspan font-size="9.2" font-style="italic">C</tspan><tspan dy="-3"> &amp; percentile </tspan><tspan font-style="italic">P</tspan><tspan dy="3" font-size="9.2" font-style="italic">g</tspan><tspan font-size="9.2">,</tspan><tspan font-size="9.2" font-style="italic">C</tspan></text>
  <text x="331" y="146" class="box-body">Anchors (<tspan font-style="italic">MYC</tspan>, <tspan font-style="italic">PTEN</tspan>) &amp; −0.5 guide</text>
  <text x="331" y="167" class="box-body">Batch curves &amp; two-layer gene overlays</text>

  <!-- Module B2 (y=196..298) -->
  <rect x="318" y="196" width="346" height="102" rx="4" fill="#FFFFFF" stroke="#B8C5DC" stroke-width="1.05"/>
  <text x="331" y="217" class="box-title">2. Lineage selectivity &amp; subtype skew</text>
  <text x="331" y="239" class="box-body">Joint Δ<tspan font-style="italic">μ</tspan>, Δmed, &amp; fraction <tspan font-style="italic">f</tspan><tspan dy="3" font-size="9.2" font-style="italic">g</tspan><tspan font-size="9.2">,ℓ</tspan><tspan dy="-3"> (&lt; −0.5)</tspan></text>
  <text x="331" y="260" class="box-body">Flags bimodal subtypes &amp; sample skew</text>
  <text x="331" y="281" class="box-body">Paired sensitive/resistant ModelID tables</text>

  <!-- Module B3 (y=310..412) -->
  <rect x="318" y="310" width="346" height="102" rx="4" fill="#FFFFFF" stroke="#B8C5DC" stroke-width="1.05"/>
  <text x="331" y="331" class="box-title">3. Pairwise-complete co-dependency</text>
  <text x="331" y="353" class="box-body">2,048-column float64 blocks (no imputation)</text>
  <text x="331" y="374" class="box-body">Exact Pearson <tspan font-style="italic">r</tspan> &amp; Spearman <tspan font-style="italic">ρ</tspan> with <tspan font-style="italic">n</tspan><tspan dy="3" font-size="9.2" font-style="italic">q</tspan><tspan font-size="9.2">,</tspan><tspan font-size="9.2" font-style="italic">g</tspan></text>
  <text x="331" y="395" class="box-body">Multi-gene matrix &amp; lineage scatter</text>

  <!-- Branching Bus Arrows B -> C (exact vertical centers: 88, 178, 292, 382) -->
  <line x1="678" y1="235" x2="699" y2="235" stroke="#4A5568" stroke-width="1.35"/>
  <line x1="699" y1="88" x2="699" y2="382" stroke="#4A5568" stroke-width="1.35"/>
  <line x1="699" y1="88" x2="716" y2="88" stroke="#4A5568" stroke-width="1.35" marker-end="url(#arrow-slate)"/>
  <line x1="699" y1="178" x2="716" y2="178" stroke="#4A5568" stroke-width="1.35" marker-end="url(#arrow-slate)"/>
  <line x1="699" y1="292" x2="716" y2="292" stroke="#4A5568" stroke-width="1.35" marker-end="url(#arrow-slate)"/>
  <line x1="699" y1="382" x2="716" y2="382" stroke="#4A5568" stroke-width="1.35" marker-end="url(#arrow-slate)"/>

  <!-- ==================== COLUMN C: INTERFACES & OUTPUTS ==================== -->
  <!-- Box C1 (y=48..128, center=88) -->
  <rect x="720" y="48" width="246" height="80" rx="4" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="720" y="48" width="4" height="80" rx="2" fill="#00796B"/>
  <text x="734" y="71" class="box-title">Interactive browser UI</text>
  <text x="734" y="92" class="box-body">Streamlit web app (EN / ZH)</text>
  <text x="734" y="112" class="box-body">Cohort filters &amp; drill-downs</text>

  <!-- Box C2 (y=138..218, center=178) -->
  <rect x="720" y="138" width="246" height="80" rx="4" fill="#FFFFFF" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="720" y="138" width="4" height="80" rx="2" fill="#00796B"/>
  <text x="734" y="161" class="box-title">Python API &amp; CLI</text>
  <text x="734" y="182" class="box-body">Scriptable multi-omic pipelines</text>
  <text x="734" y="202" class="box-body">info · rank · codep · app</text>

  <!-- Sub-group Divider -->
  <text x="720" y="241" class="sub-divider">REPRODUCIBLE OUTPUTS</text>
  <line x1="864" y1="237" x2="966" y2="237" stroke="#E2E8F0" stroke-width="1"/>

  <!-- Box C3 (y=252..332, center=292) -->
  <rect x="720" y="252" width="246" height="80" rx="4" fill="#F8F9FB" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="720" y="252" width="4" height="80" rx="2" fill="#4A5568"/>
  <text x="734" y="275" class="box-title">Publication vector plots</text>
  <text x="734" y="296" class="box-body">White-paper PDF, SVG &amp; PNG</text>
  <text x="734" y="316" class="box-body">NPG hues &amp; RdBu scales</text>

  <!-- Box C4 (y=342..422, center=382) -->
  <rect x="720" y="342" width="246" height="80" rx="4" fill="#F8F9FB" stroke="#CBD5E1" stroke-width="1.1"/>
  <rect x="720" y="342" width="4" height="80" rx="2" fill="#4A5568"/>
  <text x="734" y="365" class="box-title">Provenance ZIP archive</text>
  <text x="734" y="386" class="box-body">Rank tables &amp; diagnostics</text>
  <text x="734" y="406" class="box-body">Cohort scope &amp; SHA-256 log</text>
</svg>
"""
    svg_path.write_text(svg, encoding="utf-8")
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size // 1024} KB)")

    chrome = shutil.which("google-chrome") or shutil.which("chromium") or shutil.which("chromium-browser")
    if chrome:
        html_doc = (
            "<!DOCTYPE html><html><head><style>"
            "@page { size: 980px 440px; margin: 0; }"
            "html, body { margin: 0; padding: 0; width: 980px; height: 440px; background: #fff; overflow: hidden; }"
            "svg { display: block; width: 980px; height: 440px; }"
            "</style></head><body>"
            f"{svg}</body></html>"
        )
        with tempfile.NamedTemporaryFile("w", suffix=".html", encoding="utf-8", delete=False) as tf:
            tf.write(html_doc)
            html_path = Path(tf.name)
        try:
            raw_png = png_path.with_suffix(".raw.png")
            subprocess.run(
                [
                    chrome,
                    "--headless=new",
                    "--no-sandbox",
                    "--disable-gpu",
                    "--hide-scrollbars",
                    "--window-size=980,440",
                    "--force-device-scale-factor=3",
                    f"--screenshot={raw_png}",
                    html_path.as_uri(),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            im = Image.open(raw_png).convert("RGB")
            im = im.crop((0, 0, min(im.width, 2940), min(im.height, 1320)))
            im.save(png_path, format="PNG", dpi=(300, 300), optimize=True)
            raw_png.unlink(missing_ok=True)
            print(f"Rendered {png_path.name} ({im.size[0]}x{im.size[1]} px, {png_path.stat().st_size // 1024} KB)")

            subprocess.run(
                [
                    chrome,
                    "--headless=new",
                    "--no-sandbox",
                    "--disable-gpu",
                    "--print-to-pdf-no-header",
                    f"--print-to-pdf={pdf_path}",
                    html_path.as_uri(),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            print(f"Rendered vector {pdf_path.name} ({pdf_path.stat().st_size // 1024} KB)")
        finally:
            html_path.unlink(missing_ok=True)
    else:
        print(f"Chrome not found; kept vector {svg_path.name} without PNG/PDF export.")


def annotate_partial_n(scan_df: pd.DataFrame, cohort_n: int) -> pd.DataFrame:
    """Append (n=...) to gene labels whenever n_shared < cohort_n for transparency."""
    out = scan_df.copy()
    mask = out["n_shared"] < cohort_n
    out.loc[mask, "gene"] = out.loc[mask].apply(
        lambda r: f"{r['gene']} (n={int(r['n_shared'])})", axis=1
    )
    return out


def boost_panel_fonts(
    fig: go.Figure,
    *,
    title_size: float = 16.5,
    axis_title_size: float = 16,
    x_tick_size: float = 14.5,
    y_tick_size: float = 14.5,
    legend_size: float = 13.5,
    annot_size: float | None = 14.5,
    trace_text_size: float | None = None,
) -> go.Figure:
    """Apply print-legible typography sizes for multi-panel manuscript figures."""
    fig.update_layout(
        title_font=dict(size=title_size),
        legend=dict(font=dict(size=legend_size)),
    )
    fig.update_xaxes(
        title_font=dict(size=axis_title_size),
        tickfont=dict(size=x_tick_size),
    )
    fig.update_yaxes(
        title_font=dict(size=axis_title_size),
        tickfont=dict(size=y_tick_size),
    )
    if annot_size is not None and fig.layout.annotations:
        for ann in fig.layout.annotations:
            ann.font.size = annot_size
    if trace_text_size is not None:
        for tr in fig.data:
            if hasattr(tr, "textfont") and tr.text is not None:
                tr.textfont = dict(size=trace_text_size, color=getattr(tr.textfont, "color", None))
    return fig


def _format_lollipop_3dp(fig: go.Figure, *, pad_spaces: bool = False) -> None:
    """Reformat lollipop marker text annotations to 3 decimals with Unicode minus signs."""
    for tr in fig.data:
        if tr.mode == "markers+text" and tr.x is not None:
            labels = []
            for v in tr.x:
                s = _u_minus(f"{float(v):+.3f}")
                if pad_spaces:
                    s = f"  {s}" if float(v) >= 0 else f"{s}  "
                labels.append(s)
            tr.text = labels


def _adjust_annotation(fig: go.Figure, text: str, *, ax: float, ay: float, font_size: float | None = None) -> None:
    for ann in fig.layout.annotations:
        if ann.text == text:
            ann.ax = ax
            ann.ay = ay
            if font_size is not None:
                ann.font.size = font_size


def main() -> None:
    th = get_plot_theme("light")

    # ------------------------------------------------------------------
    # Figure 1: Vector software architecture and analytical workflow
    # ------------------------------------------------------------------
    build_architecture_figure1(OUT / "Figure1.svg", OUT / "Figure1.png", OUT / "Figure1.pdf")

    df = read_builtin_matrix(ROOT / "data" / "depmap_chronos.npz")
    rankings, _ = analyze_dataset(df)
    n_lines = len(df)
    rank_lookup = rankings.set_index("gene")

    with tempfile.TemporaryDirectory(prefix="csa_figs_") as tmp:
        tmp_dir = Path(tmp)

        # ------------------------------------------------------------------
        # Figure 2A: Pan-cancer five-gene benchmark curve (560x430)
        # ------------------------------------------------------------------
        fig2a = create_rank_plot(
            rankings,
            ["KRAS", "SOX10", "BRAF", "ESR1", "TP53"],
            essential_gene="MYC",
            nonessential_gene="PTEN",
            n_cell_lines=n_lines,
            show_labels=True,
            point_size=4.2,
            width=560,
            height=430,
            theme=th,
            lang="en",
        )
        fig2a.update_layout(
            title=dict(text=f"{n_lines:,} models  ·  −0.5 visual guide", font=dict(size=15), xref="paper", x=0, xanchor="left"),
            margin=dict(l=66, r=24, t=42, b=114),
            legend=dict(orientation="h", yanchor="top", y=-0.23, xanchor="center", x=0.5, itemsizing="constant"),
        )
        for tr in fig2a.data:
            if tr.name == "Reference · MYC":
                tr.name = "MYC"
            elif tr.name == "Reference · PTEN":
                tr.name = "PTEN"
            elif tr.name == "Genes of interest":
                tr.name = "Benchmark panel"
        fig2a.update_xaxes(automargin=False)
        fig2a.update_yaxes(title_text="Mean Chronos gene effect", automargin=False)
        boost_panel_fonts(fig2a, title_size=15, axis_title_size=15.5, x_tick_size=14, y_tick_size=14, legend_size=13, annot_size=14)
        # Disentangle tightly adjacent PTEN (rank 18,428) and TP53 (rank 18,430) labels
        _adjust_annotation(fig2a, "MYC", ax=2900, ay=-2.75)
        _adjust_annotation(fig2a, "KRAS", ax=3800, ay=-1.45)
        _adjust_annotation(fig2a, "SOX10", ax=4800, ay=0.35)
        _adjust_annotation(fig2a, "BRAF", ax=6800, ay=-1.15)
        _adjust_annotation(fig2a, "ESR1", ax=9200, ay=0.55)
        _adjust_annotation(fig2a, "PTEN", ax=15400, ay=0.72)
        _adjust_annotation(fig2a, "TP53", ax=15400, ay=-0.78)
        p2a = save_panel(fig2a, tmp_dir, "fig2A_rank", 560, 430)

        # ------------------------------------------------------------------
        # Figure 2B: Two-layer gene-set annotation (560x430, matching 2A exactly)
        # ------------------------------------------------------------------
        fig2b = create_multilayer_rank_plot(
            rankings,
            ["CDK1", "CDK2", "CDK4", "CDK6", "CCNB1", "CCND1", "CCNE1"],
            ["PLK1", "AURKA"],
            bg_color="#8E99A2",
            hl_color="#3C5488",
            essential_gene="MYC",
            nonessential_gene="PTEN",
            n_cell_lines=n_lines,
            show_labels=True,
            point_size=4.2,
            width=560,
            height=430,
            theme=th,
            lang="en",
        )
        fig2b.update_layout(
            title=dict(text=f"{n_lines:,} models  ·  two-layer gene overlay", font=dict(size=15), xref="paper", x=0, xanchor="left"),
            margin=dict(l=66, r=24, t=42, b=114),
            legend=dict(orientation="h", yanchor="top", y=-0.23, xanchor="center", x=0.5, itemsizing="constant"),
        )
        for tr in fig2b.data:
            if tr.name == "Reference · MYC":
                tr.name = "MYC"
            elif tr.name == "Reference · PTEN":
                tr.name = "PTEN"
            elif tr.name == "Background gene set":
                tr.name = "CDK/cyclin (7)"
            elif tr.name == "Highlight genes":
                tr.name = "PLK1, AURKA"
        fig2b.update_xaxes(automargin=False)
        fig2b.update_yaxes(title_text="Mean Chronos gene effect", automargin=False)
        boost_panel_fonts(fig2b, title_size=15, axis_title_size=15.5, x_tick_size=14, y_tick_size=14, legend_size=13, annot_size=14)
        # Clean non-overlapping positions for PLK1, MYC, AURKA, PTEN + extreme background anchors CDK1 & CCNE1
        _adjust_annotation(fig2b, "PLK1", ax=3200, ay=-3.35)
        _adjust_annotation(fig2b, "MYC", ax=3800, ay=-2.15)
        _adjust_annotation(fig2b, "AURKA", ax=3800, ay=-0.95)
        _adjust_annotation(fig2b, "PTEN", ax=15400, ay=0.72)
        for bg_gene, (ax_pos, ay_pos) in (("CDK1", (4300, -2.78)), ("CCNE1", (6800, 0.45))):
            row = rank_lookup.loc[bg_gene]
            fig2b.add_annotation(
                x=float(row["rank"]),
                y=float(row["mean_score"]),
                xref="x",
                yref="y",
                ax=ax_pos,
                ay=ay_pos,
                axref="x",
                ayref="y",
                text=bg_gene,
                showarrow=True,
                arrowhead=0,
                arrowwidth=0.8,
                arrowcolor="#6C7780",
                standoff=5,
                xanchor="center",
                yanchor="middle",
                font=dict(size=13, color="#526071"),
            )
        p2b = save_panel(fig2b, tmp_dir, "fig2B_multilayer", 560, 430)

        # ------------------------------------------------------------------
        # Figure 2C & 2D: Lineage preference lollipops (560x360, 3dp, Unicode minus)
        # ------------------------------------------------------------------
        lin_df = get_lineage_frame(df, ["SOX10", "ESR1"], rankings, "lineage")
        pref_df = lineage_preference(lin_df, threshold=-0.5).copy()
        pref_df["lineage"] = pref_df.apply(
            lambda r: f"{r['lineage']} (n={int(r['n_valid'])})", axis=1
        )

        sox_pref = pref_df[pref_df["gene"] == "SOX10"].copy()
        sox_mean = float(sox_pref["panel_mean"].iloc[0])
        fig2c = create_preference_plot(sox_pref, top_k=4, theme=th, lang="en")
        _format_lollipop_3dp(fig2c, pad_spaces=True)
        fig2c.layout.annotations[0].text = _u_minus(f"<b>SOX10</b> · all-lineage mean {sox_mean:.3f}")
        fig2c.update_xaxes(
            title_text="← more dependent · Δ mean Chronos · less dependent →",
            range=[-1.14 * 1.66, 1.14 * 1.66],
        )
        boost_panel_fonts(fig2c, title_size=15.5, axis_title_size=14, x_tick_size=13.5, y_tick_size=13.5, annot_size=15, trace_text_size=13)
        fig2c.update_layout(width=560, height=360, margin=dict(l=186, r=24, t=44, b=58))
        p2c = save_panel(fig2c, tmp_dir, "fig2C_sox10_pref", 560, 360)

        esr_pref = pref_df[pref_df["gene"] == "ESR1"].copy()
        esr_mean = float(esr_pref["panel_mean"].iloc[0])
        fig2d = create_preference_plot(esr_pref, top_k=4, theme=th, lang="en")
        _format_lollipop_3dp(fig2d, pad_spaces=True)
        fig2d.layout.annotations[0].text = _u_minus(f"<b>ESR1</b> · all-lineage mean {esr_mean:.3f}")
        fig2d.update_xaxes(
            title_text="← more dependent · Δ mean Chronos · less dependent →",
            range=[-0.22 * 1.72, 0.22 * 1.72],
        )
        boost_panel_fonts(fig2d, title_size=15.5, axis_title_size=14, x_tick_size=13.5, y_tick_size=13.5, annot_size=15, trace_text_size=13)
        fig2d.update_layout(width=560, height=360, margin=dict(l=186, r=24, t=44, b=58))
        p2d = save_panel(fig2d, tmp_dir, "fig2D_esr1_pref", 560, 360)

        compose_2x2(
            [("A", p2a), ("B", p2b), ("C", p2c), ("D", p2d)],
            OUT / "Figure2.png",
        )

        # ------------------------------------------------------------------
        # Figure 3: Uniform 560x460 panels so all 4 share identical print scale
        # ------------------------------------------------------------------
        panel3_w, panel3_h = 560, 460

        # Figure 3A: Pan-cancer MDM2 scan (3dp, Unicode minus)
        mdm2_scan = genomewide_codependency(df, "MDM2", rankings, method="pearson")
        mdm2_labeled = annotate_partial_n(mdm2_scan, cohort_n=n_lines)
        fig3a = create_codependency_scan_plot(mdm2_labeled, "MDM2", method="pearson", top_n=7, th=th, lang="en")
        _format_lollipop_3dp(fig3a, pad_spaces=True)
        fig3a.update_xaxes(range=[-1.16, 1.16])
        fig3a.update_layout(
            title=dict(
                text=f"<b>MDM2</b> · Pan-cancer scan ({len(mdm2_scan):,} genes)",
                font=dict(size=15.5), x=0.02, xanchor="left", y=0.965, yref="container", yanchor="top",
            ),
            width=panel3_w,
            height=panel3_h,
            margin=dict(l=146, r=26, t=50, b=58),
        )
        boost_panel_fonts(fig3a, title_size=15.5, axis_title_size=14.5, x_tick_size=14, y_tick_size=13.5, annot_size=None, trace_text_size=13)
        p3a = save_panel(fig3a, tmp_dir, "fig3A_mdm2_scan", panel3_w, panel3_h)

        # Figure 3B: Multi-gene correlation matrix (TP53–MDM2 axis, uniform 560x460)
        tp53_genes = ["TP53", "CHEK2", "MDM2", "MDM4", "PPM1D", "USP7"]
        corr, counts = gene_correlation_matrix(df, tp53_genes, rankings, method="pearson")
        fig3b = create_correlation_heatmap(corr, counts, method="pearson", theme=th, lang="en")
        for tr in fig3b.data:
            if getattr(tr, "text", None) is not None:
                tr.text = [[_u_minus(cell) for cell in row] for row in tr.text]
            if getattr(tr, "colorbar", None) is not None:
                tr.colorbar.title = dict(text="Pearson r", side="right", font=dict(size=14.5))
                tr.colorbar.tickfont = dict(size=13.5)
                tr.colorbar.thickness = 14
                tr.colorbar.len = 0.86
        fig3b.update_layout(
            title=dict(
                text=f"<b>TP53–MDM2 panel</b> · Pearson r (n = {n_lines:,})",
                font=dict(size=15.5), x=0.02, xanchor="left", y=0.965, yref="container", yanchor="top",
            ),
            width=panel3_w,
            height=panel3_h,
            margin=dict(l=66, r=76, t=78, b=24),
        )
        boost_panel_fonts(fig3b, title_size=15.5, axis_title_size=14.5, x_tick_size=14, y_tick_size=14, annot_size=None, trace_text_size=14)
        p3b = save_panel(fig3b, tmp_dir, "fig3B_p53_matrix", panel3_w, panel3_h)

        # Figure 3C: Cell-line scatter (MDM2 vs TP53, uniform 560x460, legible right legend)
        scatter_df, stats = gene_pair_scatter_frame(df, "MDM2", "TP53", rankings, "lineage")
        fig3c = create_gene_pair_scatter(scatter_df, stats, "MDM2", "TP53", th=th, lang="en")
        r_str = _u_minus(f"{stats['pearson_r']:+.3f}")
        rho_str = _u_minus(f"{stats['spearman_rho']:+.3f}")
        fig3c.update_layout(
            title=dict(
                text=f"<b>MDM2 vs TP53</b> · r = {r_str} · ρ = {rho_str}",
                font=dict(size=15.5),
                xref="paper",
                x=0.0,
                xanchor="left",
                y=0.965,
                yref="container",
                yanchor="top",
            ),
            width=panel3_w,
            height=panel3_h,
            margin=dict(l=66, r=14, t=50, b=58),
            legend=dict(font=dict(size=11.5), tracegroupgap=1, itemsizing="constant"),
        )
        fig3c.update_xaxes(title_text="MDM2 · Chronos gene effect")
        fig3c.update_yaxes(title_text="TP53 · Chronos gene effect")
        boost_panel_fonts(fig3c, title_size=15.5, axis_title_size=15, x_tick_size=14, y_tick_size=14, legend_size=11.5, annot_size=None)
        p3c = save_panel(fig3c, tmp_dir, "fig3C_mdm2_tp53_scatter", panel3_w, panel3_h)

        # Figure 3D: Cohort-scoped BRAF scan within Skin (n = 75, 3dp, Unicode minus)
        skin_df = df[df["lineage"] == "Skin"]
        skin_ranks, _ = analyze_dataset(skin_df)
        braf_skin = genomewide_codependency(skin_df, "BRAF", skin_ranks, method="pearson")
        braf_labeled = annotate_partial_n(braf_skin, cohort_n=len(skin_df))
        fig3d = create_codependency_scan_plot(braf_labeled, "BRAF", method="pearson", top_n=7, th=th, lang="en")
        _format_lollipop_3dp(fig3d, pad_spaces=True)
        fig3d.update_xaxes(range=[-1.22, 1.22])
        fig3d.update_layout(
            title=dict(
                text=f"<b>BRAF</b> · Skin only (n = {len(skin_df)}, {len(braf_skin):,} genes)",
                font=dict(size=15.5),
                x=0.02,
                xanchor="left",
                y=0.965,
                yref="container",
                yanchor="top",
            ),
            width=panel3_w,
            height=panel3_h,
            margin=dict(l=98, r=26, t=50, b=58),
        )
        boost_panel_fonts(fig3d, title_size=15.5, axis_title_size=14.5, x_tick_size=14, y_tick_size=13.5, annot_size=None, trace_text_size=13)
        p3d = save_panel(fig3d, tmp_dir, "fig3D_braf_skin_scan", panel3_w, panel3_h)

        compose_2x2(
            [("A", p3a), ("B", p3b), ("C", p3c), ("D", p3d)],
            OUT / "Figure3.png",
        )


if __name__ == "__main__":
    main()
