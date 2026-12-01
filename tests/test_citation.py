"""The current app cites the 1.3.0 release and stays synced with the package version."""

import ast
from pathlib import Path

import crispr_score_analyzer as csa


def test_citation_uses_current_release_and_syncs_package_version():
    names = {"build_citations"}
    constants = {
        "TOOL_VERSION", "TOOL_RELEASED", "TOOL_AUTHORS", "TOOL_YEAR", "DATA_VERSION",
        "ZENODO_CONCEPT_DOI", "ZENODO_VERSION_DOI", "ZENODO_VERSION", "ZENODO_RELEASED",
        "ZENODO_PREVIOUS_DOI", "ZENODO_PREVIOUS_VERSION", "ZENODO_PREVIOUS_RELEASED",
        "GITHUB_URL",
    }
    tree = ast.parse((Path(__file__).resolve().parents[1] / "app.py").read_text())
    nodes = [node for node in tree.body
             if (isinstance(node, ast.FunctionDef) and node.name in names)
             or (isinstance(node, ast.Assign)
                 and any(isinstance(target, ast.Name) and target.id in constants
                         for target in node.targets))]
    namespace = {}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), "app.py", "exec"), namespace)
    assert namespace["TOOL_VERSION"] == csa.__version__ == "1.3.0"
    assert namespace["ZENODO_VERSION"] == csa.__version__
    current, previous, bibtex = namespace["build_citations"]()
    assert current.startswith("Kan, C. (2026). CRISPR Score Analyzer (1.3.0)")
    assert namespace["ZENODO_VERSION_DOI"] in current
    assert "1.0.0" in previous
    assert "10.5281/zenodo.19607603" in previous
    assert "version = {1.3.0}" in bibtex
    assert namespace["ZENODO_VERSION_DOI"] in bibtex
    assert "19607603" not in bibtex
    assert "24424595" not in bibtex


def test_preprint_markdown_builds_clean_html():
    import importlib.util
    import re

    root = Path(__file__).resolve().parents[1]
    build_script = root / "preprint" / "build_pdf.py"
    spec = importlib.util.spec_from_file_location("preprint_build_pdf", build_script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    html = mod.build_html()
    clean = re.sub(r"<style>.*?</style>", "", html, flags=re.S)
    clean = re.sub(r'src="data:[^"]+"', 'src="DATA"', clean)

    assert f"v{csa.__version__}" in clean
    assert len(re.findall(r'class="eq-row"', clean)) == 3
    assert len(re.findall(r'<table class="three-line', clean)) == 2
    assert len(re.findall(r'class="figure-block', clean)) == 3
    assert len(re.findall(r"<li>", clean)) == 11
    assert "$" not in clean
    assert not re.search(r"\\[A-Za-z]+", clean)
    assert "**" not in clean
    assert "\x00" not in clean
    assert "https:/<wbr />/" not in clean

