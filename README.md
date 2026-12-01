# CRISPR Score Analyzer

Explore gene dependency and co-dependency in DepMap CRISPR screens as an installable **Python library**, a scriptable **CLI** (`crispr-score-analyzer`), or an **interactive browser platform**. Locate candidate gene panels on cohort-wide ranking curves, compare cancer lineages, run cohort-scoped genome-wide co-dependency scans, and export white-paper vector figures alongside complete SHA-256 analysis provenance.

[Live app](https://crispr-score-analyzer-szbl-denglab.streamlit.app/) · [Python API & CLI Guide](docs/api.md) · [Contributing](CONTRIBUTING.md) · [Changelog](CHANGELOG.md) · [JOSS Manuscript Draft](paper/paper.md) · [Report an issue](https://github.com/ChanghaoKan/crispr-score-analyzer/issues) · [Citation](CITATION.cff)

This README describes the source in this checkout. The hosted app may lag behind these changes until its deployment is updated.

## Features

- **Modular Python library (`crispr_score_analyzer`) & CLI (`crispr-score-analyzer`):** Streamlit-free analytical core, HGNC alias resolution, chunked `float64` co-dependency engine, Nature Publishing Group (NPG) / ColorBrewer `RdBu` Plotly figure builders, and white-paper PDF/SVG/300-DPI PNG vector export usable from scripts, notebooks, or shell pipelines ([docs/api.md](docs/api.md)).
- Instant first-screen gene-ranking render on the built-in DepMap matrix, unified **Examples** menu and native text-filtered **Search** autocomplete, cross-view gene transfer, shareable URL parameters, exception-only input match feedback, and a quiet unsaved-edit indicator (**Update chart**) whenever edits differ from the committed result.
- Gene dependency rankings within all available cell lines, selected cancer lineages, or optional primary-disease subtypes.
- Cancer-type comparisons with valid sample counts, median or alphabetical ordering, stacked or 2-column grids, single-axis multi-gene comparison, and optional individual cell-line points.
- Two-layer gene-set annotation with configurable colors, reference genes (with alias resolution), and compact or wide canvas options.
- Standalone **Co-dependency** module supporting both **genome-wide single-gene scans** across all ranked genes in the active sidebar scope (including single-lineage cohorts) and **multi-gene correlation matrices** (2–25 genes), each paired with interactive lineage-colored cell-line scatter plots, Pearson/Spearman switching, and figure/CSV exports.
- Deep-dive tabs below ranking, comparison, and annotation results: **Lineage preference** (lollipop with Top/Bottom 6 focus or compact diverging heatmap, cohort highlighting, median difference, `% < -0.5`, and figure export) and **Top cell lines** (most/least dependent cell-line models with CSV export).
- English and Chinese interfaces with instant top-of-sidebar language and neutral Light (`#f5f5f7`) / deep-charcoal Dark (`#0f0f11`) theme controls, compact hero statistics, and scrollable result tables with localized headers.
- Custom score-matrix uploads with explicit gene-column mapping and downloadable validation records.
- PDF, SVG, and PNG figures; result tables; and a ZIP containing rankings, observations, `lineage_preference.csv`, diagnostics, and provenance.

## Quick start

Open the [live app](https://crispr-score-analyzer-szbl-denglab.streamlit.app/) to use the deployed version without a local installation.

### Install the Python library, CLI, and web UI (Python 3.10+)

```bash
git clone https://github.com/ChanghaoKan/crispr-score-analyzer.git
cd crispr-score-analyzer
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip

# Option A: Core Python library + CLI only (no Streamlit required)
python -m pip install -e .

# Option B: Full installation with interactive Streamlit web app and pytest
python -m pip install -e ".[app,dev]"
```

On Windows, create the environment with `python -m venv .venv` and activate it using `.venv\Scripts\Activate.ps1` in PowerShell.

### Launch the web interface

```bash
crispr-score-analyzer app
# or directly:
python -m streamlit run app.py
```

Open the local URL printed by Streamlit, normally `http://localhost:8501`.

### Run from the CLI or Python

```bash
# Inspect dataset metadata (or omit --input inside a repo checkout to inspect DepMap 26Q3)
crispr-score-analyzer info --input path/to/scores.csv

# Cohort-scoped gene ranking with vector SVG and provenance ZIP
crispr-score-analyzer rank --input path/to/scores.csv --genes "KRAS,SOX10,BRAF,HER2" --cohort Skin --output-dir out/ --plot-format svg --bundle

# Single-lineage genome-wide co-dependency scan
crispr-score-analyzer codep --input path/to/scores.csv --query BRAF --cohort Skin --method pearson --output out/braf_skin.csv --plot out/braf_skin.svg
```

See [docs/api.md](docs/api.md) for a self-contained synthetic-CSV Python quickstart and full module reference.

The built-in matrix is stored in the repository checkout as `data/depmap_chronos.npz` (excluded from MIT Python wheels/sdists and release archives). Opening the app reads that file from disk without downloading the score matrix at runtime. Core library dependencies are pandas, NumPy, Plotly, Pillow, and Kaleido (`0.2.1`); Streamlit `>=1.64.0` is an optional extra (`[app]`) and remains listed in [requirements.txt](requirements.txt) for Streamlit Community Cloud.

## Usage

1. Switch **Language / 语言** and **Theme** directly at the top of the sidebar, then select **Built-in** or **Custom CSV** under **Data Source**. The upload control appears for custom data; map plain-symbol gene columns explicitly when using a custom matrix.
2. Choose **Cancer types** (and optional **Disease / subtype** when present in the dataset) under **Analysis scope**. An empty selection uses all available lineages. Reference genes, labels, point size, and canvas aspect ratio are under **Figure settings** next to a ranking chart, so those display changes do not reload the dataset.
3. Choose **Gene ranking**, **Cancer-type comparison**, **Gene-set annotation**, or **Co-dependency**. On first load of the built-in matrix, **Gene ranking** immediately renders an iconic cancer dependency panel; edit the gene list, toggle **Upload file**, or pick curated sets from **Examples** and **Search**, then click **Run analysis** (or **Update chart** after editing).
4. Review the run's genes, cohort, and UTC time in the status strip above the plot, click **Lineages** / **Ranking** / **Co-dependency** to move genes seamlessly across views, or click **Share** to write `?view=...&genes=...&cohort=...` into the browser address bar. A compact results table appears right below the primary plot beside **Export figure** and **Download results** controls, followed by deep-dive tabs.

Gene-list and per-view analysis edits remain drafts until Run/Update is clicked. Input matching follows exception-only feedback: when every symbol matches cleanly, the canvas stays uncluttered; previous/alias symbols, duplicates, and unmatched names are reported immediately before and after submission. Alias resolution uses HGNC previous symbols and aliases that point to exactly one approved symbol in the bundled matrix (`data/gene_aliases.json`). When an edited draft differs from the committed result, the status indicator turns amber (`Unsaved edit`) and the primary button morphs to **Update chart**. Each view retains its last successful result within the current session; an unmatched submission leaves that result available. Running one view does not submit another view's inputs. Changing the dataset, gene-column mapping, or sidebar cohort clears previous results and requires another Run. Presentation settings, such as reference genes and label visibility, update the saved result's display directly and persist across tab switches. The background ranking curve is reused when only those display settings change.

The **Lineage preference** tab compares each cancer type against each gene's full-dataset average (independent of the sidebar cohort filter, with active sidebar lineages outlined/starred). Switch between per-gene **Lollipop** charts (with a **Top & bottom 6** vs **All types** toggle) and a compact diverging **Heatmap** (selected automatically when more than six genes are shown). Hover displays mean difference, median difference, fraction of cell lines below `-0.5`, and valid sample counts. Types with fewer than five cell lines are left off the figure, while all rows are saved in `lineage_preference.csv` and `metadata.json` inside the analysis ZIP. All preference values are descriptive and are not a test of selectivity or significance.

The **Top cell lines** tab lists the most dependent (lowest score) and least dependent (highest score) cell lines per gene in the active scope for wet-lab model selection.

### Gene ranking

Locate matched genes within the selected cohort's mean-score ranking. Hover over a point for the gene, mean score, rank, rank percentile, and valid sample count. Reference A and Reference B are configurable visual anchors (supporting HGNC alias resolution and optional clearing).

Ranking charts default to a centered 4:3 layout (640 × 480 px) and also support a wide 16:10 canvas (840 × 500 px), with transparent gene labels and leader lines that keep the underlying score curve visible. Zoom, pan, and reset-axes controls remain available in the chart toolbar. Charts shrink to fit narrower screens. Gene-set annotation uses the same presentation, and figure exports default to these dimensions.

### Cancer-type comparison

Choose genes, then open **Comparison options** to optionally restrict the displayed lineages within the sidebar cohort, choose median-score or alphabetical ordering, switch between **By cancer type** and **Compare genes together** (single shared axis), or lay out multiple genes in **1 column** or **2 columns**. Each group shows its valid `n`. Enable **Show all cell lines** to display every observation; point hover includes the cell-line name and identifier when available.

If more than eight genes match, choose up to eight explicitly before generating the plot. The complete submitted input remains recorded in the analysis metadata. The accompanying gene ranking uses the sidebar cohort; group summaries and plotted observations use the boxplot's additional lineage selection.

### Gene-set annotation

Enter a background gene set and a highlight set, choose their colors under **Annotation colors**, and click **Run analysis**. Both lists receive matching feedback. Highlight genes take precedence when the sets overlap. This view uses the same cohort ranking as the gene-ranking view; it does not run a gene-set enrichment test.

### Co-dependency

Explore pairwise CRISPR dependency correlations across the cell lines in the active sidebar scope using either **Pearson r** or **Spearman ρ**:

- **Genome-wide scan (1 gene):** Correlates a single query gene against every other ranked gene (~18,433 genes on the bundled matrix) using exact pairwise-complete observations. Because the scan respects the sidebar cancer-type and subtype filters, you can discover lineage-restricted co-dependencies within a specific cancer type as well as pan-cancer partners. Displays a diverging lollipop of top positive and negative partners, an interactive lineage-colored **cell-line scatter plot** with OLS trendline for any selected partner, top-50 positive/negative tables, one-click transfer of top partners to a correlation matrix or other views, and full-genome CSV / vector figure exports.
- **Multi-gene matrix (2–25 genes):** Computes a pairwise correlation heatmap for a custom gene panel alongside an interactive Gene X vs Gene Y cell-line scatter plot, with figure and CSV exports.

All co-dependency correlations are descriptive and may reflect shared pathways, lineage specificity, or common-essentiality structure rather than direct genetic interaction.

## Data and input formats

### Built-in data

The default is **DepMap Public 26Q3 Chronos Gene Effect**, bundled with the app as `data/depmap_chronos.npz`. `data/depmap_chronos.provenance.json` records the release, the source-file checksums, and the matrix checksum.

| Setting | Value |
|---|---|
| Served file | `data/depmap_chronos.npz` (88 MB) |
| Matrix | 1,361 models × 18,434 genes |
| Scores | float32 Chronos gene effect; missing observations are NaN |
| Metadata columns, in order | `depmap_id`, `cell_line_display_name`, `lineage` |
| Gene columns | `SYMBOL (Entrez ID)`, taken from `CRISPRGeneEffect.csv` |
| Lineage | `OncotreeLineage` from the same release's `Model.csv` |

The three metadata columns are not gene scores. `lineage` is the cancer-type scope. Uploaded files do not inherit these column names. The number of ranked genes can vary after column validation or cohort-specific missingness.

The app reads the bundled matrix from disk. It does not download a score matrix when a page opens. On this machine, reading the file and ranking every gene takes about 1.2 seconds. The first visit after Community Cloud has slept still waits for the platform to start the container.

Rebuild the bundle from an official portal download of the same release:

```bash
python scripts/build_builtin_matrix.py \
  --effect data/raw/CRISPRGeneEffect.csv \
  --model data/raw/Model.csv \
  --release "DepMap Public 26Q3"
```

`data/raw/` is gitignored. DepMap's terms cover the bundled matrix; the MIT license covers the application code. Cite the release used for a study: DepMap, Broad (2026). DepMap Public 26Q3. https://depmap.org/portal/

### Custom score matrices

Upload a UTF-8 CSV with one row per cell line and numeric gene scores in columns, for example:

```csv
ModelID,cell_line_display_name,lineage,MYC (4609),PTEN (5728)
ACH-000001,Example A,Liver,-1.95,0.12
ACH-000002,Example B,Lung,-2.13,0.08
```

- Automatic detection requires `SYMBOL (numeric Entrez ID)`, such as `MYC (4609)`. Numeric metadata is not automatically treated as a gene.
- For plain-symbol headers such as `MYC`, open **Gene column mapping** in the sidebar, enable **Select columns manually**, and select the score columns. Other descriptive headers must first be renamed to valid symbols.
- Include a cell-line identifier such as `ModelID`, `depmap_id`, or `cell_line`. Include `cell_line_display_name` or `CellLineName` for readable point labels. Without an identifier, row indices are used.
- Include `lineage`, `OncotreeLineage`, or another recognized lineage column for cohort filtering and boxplots. Optional `OncotreePrimaryDisease` / `primary_disease` columns also enable subtype filtering. Missing labels become `Unknown`; ranking remains available when lineage metadata is absent.
- All columns sharing an ambiguous gene symbol, ignoring case, are excluded. Repeated recognized metadata headers are rejected. The analysis ZIP includes column inclusion/exclusion reasons in `diagnostics.csv`.
- Ensure each cell line occurs once. The app does not deduplicate repeated observations, so repeated rows would contribute repeatedly to means and group counts.

### Data validation

The app validates columns and scores before ranking, and reports input errors where they occur. Cell-line identifiers, names and lineage metadata describe samples and are not part of the gene ranking. Full validation records are available as `diagnostics.csv` inside **Prepare analysis ZIP** under **Details & reproducibility**. If no gene columns can be analyzed, the error message provides a separate **Download validation report** button.

The `position` field in the full CSV is the column's **zero-based position in the original table**, not its gene rank. For the bundled matrix, the three metadata columns occupy positions 0–2, so the first gene starts at position 3.

### Gene lists

Gene-list input is separate from score-matrix upload. Use gene symbols such as `MYC`; pasted DepMap-style headers such as `MYC (4609)` are also automatically stripped of their numeric Entrez suffix.

Paste symbols separated by whitespace, newlines, tabs, commas, or semicolons; Chinese commas and semicolons are also accepted. Matching is case-insensitive. Duplicate inputs are removed while preserving their first occurrence, and unmatched genes are shown for correction.

The ranking and boxplot views also accept UTF-8 `.txt`, `.csv`, and `.tsv` lists. CSV/TSV uploads read the first column. A recognized header such as `gene`, `gene_symbol`, or `symbol` is optional; a headerless file keeps its first gene. Gene-set annotation uses the two text inputs.

## Analysis and interpretation

Each gene's score is the arithmetic mean of its **finite numeric observations** in the selected cohort. Blank, nonnumeric, and infinite values are excluded from the mean and counted as missing. Diagnostics also report nonnumeric and infinite values separately.

Genes are retained regardless of variance or mean-score range if they have at least one finite value. Genes without finite values cannot receive a rank. Check `n_valid`, especially for small cohorts or incomplete custom matrices.

- **Rank:** ascending mean score, starting at 1. Tied means retain the dataset's column order.
- **Rank percentile:** `100 × rank / number of ranked genes`. Lower values indicate stronger mean dependency within that ranking.
- **Reference cutoff:** the `−0.5` line is a descriptive mean-score screen, not a classification of common essential genes.
- **Missingness:** `n_missing` counts all excluded observations; `missing_fraction = n_missing / cohort_rows`.

Ranks depend on both the selected cell lines and the analyzable gene columns. A custom subset does not produce a genome-wide ranking. Boxplot differences and dependency ranks are descriptive; they do not establish cancer-type selectivity, statistical significance, mechanism, or a therapeutic window.

## Exports

Open **Export figure** beside the results heading (or inside the Lineage preference / Co-dependency tabs), click **PDF**, **PNG**, or **SVG**, then download the resulting file. Use **Figure size** within this panel to change dimensions. Exports use a white page background, white marker halos, and transparent text labels regardless of the interface theme. Cached bytes are tied to the figure content, format, and dimensions, so a changed result does not reuse an earlier figure.

| Format | Behavior |
|---|---|
| PDF / SVG | Full vector export for all supported analysis views; interactive WebGL ranking points are converted to vector traces. |
| PNG | Raster export at 3× the selected width and height, with embedded 300-DPI metadata. |

For example, an export size of 1,000 × 600 produces a 3,000 × 1,800-pixel PNG. DPI metadata does not increase pixel resolution. PNG output is capped at **24 million pixels**; reduce dimensions or choose PDF/SVG for larger figures.

The visible results table shows gene symbols, mean scores, ranks, rank percentiles, and valid sample counts. Browser labels follow the selected language; means display three decimal places and percentiles display a percent sign. **Download results** exports CSV with canonical field names and full numeric precision, independent of these display formats.

Open **Details & reproducibility** for missing-value counts, cancer-type summaries, plot-data CSV, and analysis metadata. Click **Prepare analysis ZIP** to generate the complete bundle, then download it. Bundles are generated only on request; changes to the analysis or recorded display/export settings require a new bundle. Pending input edits do not change exported results until Run is clicked:

| ZIP member | Contents |
|---|---|
| `selected_results.csv` | Selected matched genes with raw column names, symbols, means, ranks, percentiles, and valid/missing counts. |
| `full_rankings.csv` | Complete ranking for the current dataset, column mapping, and sidebar cohort. |
| `plot_data.csv` | Finite observations with `gene`, `lineage`, `crispr_score`, `cell_line`, and `cell_line_name`; boxplot lineage restrictions are applied. |
| `lineage_preference.csv` | Per-lineage mean/median differences, all-lineage averages, `% < -0.5` dependent fraction, and valid counts (when lineage metadata is available). |
| `metadata.json` | Data source, release, pinned revision, file SHA-256, cohort, column mapping, input matching, parameters, timestamp, software versions, ranking method, and display/export settings. |
| `diagnostics.csv` | Column inclusion/exclusion status and reason, with valid, missing, invalid, and infinite counts for recognized candidate columns. |

For gene-ranking and gene-set annotation views, observation data covers the selected genes; `full_rankings.csv` also records the background ranking. The ZIP does not contain figure files or a copy of the entire original score matrix. Keep the source matrix and downloaded figures alongside the bundle when archiving an analysis.

## Tests and development

Install the package with UI and test extras, then run the full suite from the repository root:

```bash
python -m pip install -e ".[app,dev]"
python -m pytest tests -q
```

The suite covers CSV/NPZ parsing, ranking and missingness, HGNC alias and suggestion ranking, Streamlit-free plotting, CLI subcommands, draft and submitted-result state, cohort changes, localized table formatting without loss of CSV precision, on-demand bundle generation, export cache invalidation, citation wording, and actual SVG/PDF/PNG rendering. Tests use small deterministic synthetic fixtures and never download DepMap data. Rendering tests need permission to launch Kaleido's bundled renderer.

For a check that excludes the actual image-rendering test:

```bash
python -m pytest tests -q -k "not actual_svg_is_vector_pdf_is_valid_and_png_has_dpi"
```

GitHub Actions installs the package, runs CLI smoke checks, and executes the full test suite on Python 3.11 and 3.12. Automated checks do not replace visual review of the deployed app or validation of a custom dataset.

## Citation

Cite **CRISPR Score Analyzer 1.3.0** ([GitHub release `v1.3.0`](https://github.com/ChanghaoKan/crispr-score-analyzer/releases/tag/v1.3.0); [preprint manuscript](preprint/manuscript.pdf)) via its Zenodo concept DOI [10.5281/zenodo.19607602](https://doi.org/10.5281/zenodo.19607602), which resolves to the latest release. The Zenodo source archive and the code in this repository are both MIT, and `.gitattributes` excludes the bundled DepMap matrix from release source archives. Record DepMap Public 26Q3 with an analysis from the current app.

Earlier archived versions remain addressable: version 1.2.0 (2026-11-23, MIT) at [10.5281/zenodo.24458535](https://doi.org/10.5281/zenodo.24458535), version 1.1.0 (2026-11-21, MIT) at [10.5281/zenodo.24424595](https://doi.org/10.5281/zenodo.24424595), and version 1.0.0 (2026-04-16, CC-BY-4.0) at [10.5281/zenodo.19607603](https://doi.org/10.5281/zenodo.19607603).

Also cite the underlying DepMap release and relevant methodology. The bundled matrix is derived from **DepMap Public 26Q3** (released October 5, 2026; [26Q3 release notes](https://forum.depmap.org/t/announcing-the-26q3-release/4692); [DepMap Data Portal](https://depmap.org/portal/data_page/)). The repository records these foundational references:

> DepMap, Broad (2026). DepMap Public 26Q3 Chronos Gene Effect dataset. https://depmap.org/portal/data_page/ (Release notes: https://forum.depmap.org/t/announcing-the-26q3-release/4692).

> Tsherniak, A., et al. (2017). Defining a Cancer Dependency Map. *Cell*, 170, 564–576. [doi:10.1016/j.cell.2017.06.010](https://doi.org/10.1016/j.cell.2017.06.010).

## Contributing and contact

See [CONTRIBUTING.md](CONTRIBUTING.md) for local setup, architecture guidelines, and pull-request checks. Report bugs and request features through [GitHub Issues](https://github.com/ChanghaoKan/crispr-score-analyzer/issues). Include reproduction steps, relevant package versions (`crispr-score-analyzer info`), and a small synthetic example when reporting a data problem.

Maintainer: [Changhao Kan](https://github.com/ChanghaoKan), Institute of Molecular Physiology, Shenzhen Bay Laboratory ([ORCID: 0009-0000-4014-5923](https://orcid.org/0009-0000-4014-5923) · `kanchanghao@szbl.ac.cn`).

## License, data terms, and acknowledgements

The application source code is licensed under the [MIT License](License). The bundled `data/depmap_chronos.npz` matrix is **not** MIT-licensed and is excluded from Python wheels/sdists (`pyproject.toml`) and MIT release source archives (GitHub Releases and Zenodo, via `.gitattributes`). Access to and use of the bundled DepMap Public 26Q3 matrix in this repository and the hosted web instance are governed by the **Broad Institute DepMap Terms and Conditions** (non-commercial research use only; commercial use requires a separate license from Broad Institute or its contributors). In compliance with DepMap's *Continuity of Terms of Use* clause, the full DepMap Terms and Conditions are reposted in [data/DEPMAP_TERMS.md](data/DEPMAP_TERMS.md) and inside the hosted web application.

Thanks to the DepMap Consortium for the dependency data, and to Dr. Lin Deng and Dr. Zixi Wang (Institute of Molecular Physiology, Shenzhen Bay Laboratory) for their constructive suggestions and feedback.

### Development assistance

Large language model coding assistants ([Claude (Anthropic)](https://www.anthropic.com/claude), [Codex (OpenAI)](https://openai.com/codex/), and Gemini/Antigravity coding agents) assisted with modular refactoring, interface improvements, automated testing, and documentation. The maintainer conceives the scientific specifications, reviews all changes, and validates every scientific output.
