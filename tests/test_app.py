"""Offline integration checks for submitted Streamlit results and data changes."""

import csv
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import streamlit as st
from streamlit.testing.v1 import AppTest


APP_PATH = Path(__file__).resolve().parents[1] / "app.py"
GENES = [
    "MYC", "PTEN", "E2F1", "E2F2", "E2F3", "E2F4", "E2F5", "E2F6",
    "E2F7", "E2F8", "CDK1", "CDK2", "CCNB1", "CCND1", "CCNE1", "PLK1", "AURKA",
]


def score_csv(offset=0.0):
    """Small complete matrix, with cohort-specific means and valid gene headers."""
    content = io.StringIO()
    writer = csv.writer(content)
    writer.writerow(["ModelID", "lineage", *[f"{gene} ({i + 1})" for i, gene in enumerate(GENES)]])
    for row in range(12):
        writer.writerow([
            f"ACH-{row + 1:06d}", "Liver" if row < 6 else "Lung",
            *[round(offset - 1.6 + i * 0.12 + row * 0.01, 4) for i in range(len(GENES))],
        ])
    return content.getvalue().encode("utf-8")


def built_in_score_csv():
    """Plain-symbol upload used to require explicit column mapping."""
    content = io.StringIO()
    writer = csv.writer(content)
    writer.writerow([
        "depmap_id", "cell_line_display_name", "lineage_1", "lineage_2",
        "lineage_3", "lineage_6", "lineage_4", *GENES,
    ])
    rows = list(csv.reader(io.StringIO(score_csv().decode("utf-8"))))
    for row in rows[1:]:
        writer.writerow([row[0], "Cell " + row[0], row[1], "Subtype", "Cancer", "Type6", "Type4", *row[2:]])
    return content.getvalue().encode("utf-8")


def write_builtin_matrix(path: Path):
    """Float64 fixture with the same scores as ``score_csv`` and DepMap-style headers."""
    rows = list(csv.reader(io.StringIO(score_csv().decode("utf-8"))))
    body = rows[1:]
    genes = np.array([column for column in rows[0][2:]], dtype="U32")
    scores = np.array([[float(value) for value in row[2:]] for row in body], dtype=np.float64)
    np.savez_compressed(
        path,
        scores=scores,
        genes=genes,
        depmap_id=np.array([row[0] for row in body], dtype="U16"),
        cell_line_display_name=np.array([f"Cell {row[0]}" for row in body], dtype="U32"),
        lineage=np.array([row[1] for row in body], dtype="U16"),
    )
    provenance = {
        "release": "DepMap Public 26Q3",
        "score_type": "Chronos Gene Effect",
        "source": "test-fixture",
        "files": {"CRISPRGeneEffect.csv": {"sha256": "fixture", "md5": "fixture", "bytes": 0}},
        "n_models": len(body),
        "n_genes": len(genes),
        "score_dtype": "float64",
        "lineage_column": "lineage",
    }
    path.with_suffix(".provenance.json").write_text(json.dumps(provenance), encoding="utf-8")


class Upload(io.BytesIO):
    def __init__(self, content, name="custom.csv"):
        super().__init__(content)
        self.name = name
        self.type = "text/csv"


class AppSubmissionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._class_tempdir = tempfile.TemporaryDirectory()
        cls._class_matrix_path = Path(cls._class_tempdir.name) / "matrix.npz"
        write_builtin_matrix(cls._class_matrix_path)

    @classmethod
    def tearDownClass(cls):
        st.cache_data.clear()
        st.cache_resource.clear()
        cls._class_tempdir.cleanup()

    def setUp(self):
        st.cache_data.clear()
        self.tempdir = self._class_tempdir
        self.matrix_path = self._class_matrix_path
        os.environ["CRISPR_BUILTIN_MATRIX"] = str(self.matrix_path)
        self.addCleanup(lambda: os.environ.pop("CRISPR_BUILTIN_MATRIX", None))
        self.current_upload = None
        original_uploader = st.file_uploader

        def upload_fixture(*args, **kwargs):
            if kwargs.get("key") == "dataset_file":
                return self.current_upload
            return original_uploader(*args, **kwargs)

        upload_patch = patch("streamlit.file_uploader", side_effect=upload_fixture)
        upload_patch.start()
        self.addCleanup(upload_patch.stop)
        self.app = AppTest.from_file(str(APP_PATH), default_timeout=30).run()
        self.assert_healthy()

    def tearDown(self):
        st.cache_data.clear()

    def assert_healthy(self):
        self.assertEqual(len(self.app.exception), 0, [e.message for e in self.app.exception])

    def result(self, key):
        try:
            return self.app.session_state[key]
        except KeyError:
            return None

    def run_rank(self, genes="MYC"):
        self.app.text_area(key="rank_genes").set_value(genes)
        self.app.button(key="rank_run").click().run()
        self.assert_healthy()
        return self.result("rank_result")

    def switch_view(self, view):
        self.app.segmented_control(key="analysis_tab").set_value(view).run()
        self.assert_healthy()

    def select_custom_source(self):
        self.app.segmented_control(key="dataset_source").set_value("custom").run()
        self.assert_healthy()

    def test_run_commits_inputs_and_draft_preserves_last_result(self):
        first = self.run_rank("MYC")
        self.assertEqual(first["genes"], ["MYC"])
        first_ranking = first["rankings"].copy(deep=True)
        first_signature = first["input_signature"]
        self.assertIn("Run", self.app.button(key="rank_run").label)

        self.app.text_area(key="rank_genes").set_value("PTEN").run()
        self.assert_healthy()
        self.assertEqual(self.result("rank_result")["genes"], ["MYC"])
        self.assertTrue(self.result("rank_result")["rankings"].equals(first_ranking))
        self.assertEqual(self.result("rank_result")["input_signature"], first_signature)
        self.assertEqual(len(self.app.warning), 0)
        self.assertIn("Update", self.app.button(key="rank_run").label)
        self.assertTrue(any("Unsaved edit" in m.value for m in self.app.markdown))

        self.app.button(key="rank_run").click().run()
        self.assert_healthy()
        self.assertEqual(self.result("rank_result")["genes"], ["PTEN"])
        self.assertNotEqual(self.result("rank_result")["input_signature"], first_signature)
        self.assertEqual(len(self.app.warning), 0)
        self.assertIn("Run", self.app.button(key="rank_run").label)
        self.assertFalse(any("Unsaved edit" in m.value for m in self.app.markdown))

    def test_draft_reports_unmatched_symbols_before_run(self):
        self.app.text_area(key="rank_genes").set_value("NOT_A_REAL_GENE").run()
        self.assert_healthy()
        self.assertIsNone(self.result("rank_result"))
        self.assertTrue(any("not matched 1" in caption.value for caption in self.app.caption))

    def test_result_plots_preference_across_cancer_types(self):
        result = self.run_rank("MYC")
        self.assertIn("lineage_preference", result["metadata"])
        lineages = set(result["preference"]["lineage"])
        self.assertEqual(lineages, {"Liver", "Lung"})
        row = result["preference"].iloc[0]
        self.assertAlmostEqual(float(row["difference"]), float(row["mean"]) - float(row["panel_mean"]))
        self.assertTrue(any("not a test of selectivity" in caption.value for caption in self.app.caption))

    def test_unmatched_submission_keeps_result_and_warns(self):
        original = self.run_rank("MYC")
        self.run_rank("NOT_A_REAL_GENE")
        self.assertEqual(self.result("rank_result")["genes"], ["MYC"])
        self.assertEqual(self.result("rank_result")["metadata"]["created_at_utc"],
                         original["metadata"]["created_at_utc"])
        self.assertTrue(any("No matched genes" in warning.value for warning in self.app.warning))

    def test_clear_changes_draft_without_replacing_result(self):
        cases = [
            ("rank", {"rank_genes": "MYC"}),
            ("box", {"box_genes": "MYC"}),
            ("multi", {"multi_bg": "MYC", "multi_hl": "PTEN"}),
        ]
        for view, initial in cases:
            with self.subTest(view=view):
                self.switch_view(view)
                for key, text in initial.items():
                    self.app.text_area(key=key).set_value(text)
                self.app.button(key=f"{view}_run").click().run()
                self.assert_healthy()
                committed = self.result(f"{view}_result")
                self.assertIn("Run", self.app.button(key=f"{view}_run").label)

                self.app.button(key=f"{view}_clear").click().run()
                self.assert_healthy()
                for key in initial:
                    self.assertEqual(self.app.text_area(key=key).value, "")
                self.assertEqual(self.result(f"{view}_result")["genes"], committed["genes"])
                self.assertEqual(len(self.app.warning), 0)
                self.assertIn("Update", self.app.button(key=f"{view}_run").label)

    def test_submitting_another_tab_does_not_submit_rank_draft(self):
        self.run_rank("MYC")
        self.app.text_area(key="rank_genes").set_value("PTEN").run()
        self.switch_view("multi")
        self.app.text_area(key="multi_bg").set_value("CDK1 CDK2")
        self.app.text_area(key="multi_hl").set_value("MYC")
        self.app.button(key="multi_run").click().run()
        self.assert_healthy()
        self.assertEqual(self.result("rank_result")["genes"], ["MYC"])
        self.assertEqual(set(self.result("multi_result")["genes"]), {"CDK1", "CDK2", "MYC"})
        self.switch_view("rank")
        self.assertEqual(self.app.text_area(key="rank_genes").value, "PTEN")
        self.assertEqual(self.result("rank_result")["genes"], ["MYC"])

    def test_cohort_change_invalidates_result_until_run(self):
        self.run_rank("MYC")
        self.app.multiselect(key="cohort").set_value(["Liver"]).run()
        self.assert_healthy()
        self.assertIsNone(self.result("rank_result"))
        result = self.run_rank("MYC")
        self.assertEqual(result["genes"], ["MYC"])
        # The cohort must change the scientific result, not only a title.
        myc = result["rankings"].loc[result["rankings"]["gene"] == "MYC"].iloc[0]
        self.assertAlmostEqual(float(myc["mean_score"]), -1.575)

    def test_new_upload_invalidates_result_and_uses_new_scores(self):
        self.run_rank("MYC")
        self.select_custom_source()
        self.assertIsNone(self.result("rank_result"))
        self.assertEqual(len(self.app.get("plotly_chart")), 0)
        self.current_upload = Upload(score_csv(offset=0.5))
        self.app.run()
        self.assert_healthy()
        self.assertIsNone(self.result("rank_result"))
        result = self.run_rank("MYC")
        myc = result["rankings"].loc[result["rankings"]["gene"] == "MYC"].iloc[0]
        self.assertAlmostEqual(float(myc["mean_score"]), -1.045)

    def test_plain_symbol_upload_requires_explicit_column_mapping(self):
        self.run_rank("MYC")
        self.current_upload = Upload(built_in_score_csv(), "plain_symbols.csv")
        self.select_custom_source()
        self.assert_healthy()
        self.assertIsNone(self.result("rank_result"))
        self.assertGreater(len(self.app.warning), 0)
        self.app.checkbox(key="custom_mapping").set_value(True).run()
        self.app.multiselect(key="gene_columns").set_value(["MYC", "PTEN"]).run()
        self.assert_healthy()
        result = self.run_rank("MYC")
        self.assertEqual(set(result["rankings"]["gene"]), {"MYC", "PTEN"})

    def test_invalid_upload_shows_error_without_retaining_results(self):
        self.run_rank("MYC")
        self.select_custom_source()
        invalid_inputs = {
            "no_gene_columns": b"ModelID,lineage,notes\nACH-1,Liver,hello\n",
            "malformed_csv": b"ModelID,lineage,MYC (4609)\nACH-1,Liver,-1\nACH-2,Lung,-0.5,extra\n",
            "shifted_columns": b"ModelID,lineage,MYC (4609)\nACH-1,Liver,-1.2,-0.2\nACH-2,Lung,-1.4,0.3\n",
            "invalid_encoding": b"\xff\xfe\x00unreadable\x00",
        }
        for name, content in invalid_inputs.items():
            with self.subTest(name=name):
                self.current_upload = Upload(content, name + ".csv")
                self.app.run()
                self.assert_healthy()
                messages = self.app.error if name != "no_gene_columns" else self.app.warning
                self.assertGreater(len(messages), 0)
                self.assertIsNone(self.result("rank_result"))

    def test_language_switch_keeps_committed_result_and_localizes_run(self):
        original = self.run_rank("MYC")
        self.app.selectbox(key="lang_select").set_value("zh").run()
        self.assert_healthy()
        self.assertEqual(self.result("rank_result")["genes"], ["MYC"])
        self.assertEqual(len(self.app.warning), 0)
        self.app.selectbox(key="theme_select").set_value("dark").run()
        self.assert_healthy()
        self.assertEqual(self.result("rank_result")["input_signature"], original["input_signature"])
        self.assertEqual(len(self.app.warning), 0)
        for view, key in [("rank", "rank_run"), ("box", "box_run"), ("multi", "multi_run"), ("codep", "codep_run")]:
            self.switch_view(view)
            self.assertIn("生成", self.app.button(key=key).label)
        self.app.selectbox(key="lang_select").set_value("en").run()
        self.assert_healthy()
        self.switch_view("rank")
        self.assertIn("Run", self.app.button(key="rank_run").label)

    def test_language_change_tolerates_unset_theme_and_roundtrip_can_run(self):
        original = self.run_rank("MYC")
        self.app.selectbox(key="theme_select").set_value("dark").run()
        self.assert_healthy()

        # A translated selectbox can be recreated before its value reaches the
        # server. An unrelated unset widget must not erase the active theme.
        self.app.selectbox(key="theme_select").set_value(None)
        self.app.selectbox(key="lang_select").set_value("zh").run()
        self.assert_healthy()
        self.assertEqual(self.app.session_state["lang"], "zh")
        self.assertEqual(self.app.session_state["theme"], "dark")
        self.assertEqual(self.result("rank_result")["input_signature"], original["input_signature"])

        self.run_rank("PTEN")
        self.app.selectbox(key="lang_select").set_value("en").run()
        self.assert_healthy()
        self.assertEqual(self.app.session_state["theme"], "dark")
        self.assertEqual(self.app.selectbox(key="theme_select").value, "dark")
        result = self.run_rank("MYC PTEN")
        self.assertEqual(result["genes"], ["MYC", "PTEN"])
        self.assertEqual(len(self.app.warning), 0)

    def test_more_than_eight_box_genes_requires_explicit_selection(self):
        requested = ["PTEN", "MYC", "E2F8", "E2F7", "E2F6", "E2F5", "E2F4", "E2F3", "E2F2", "E2F1"]
        self.switch_view("box")
        self.app.text_area(key="box_genes").set_value("\n".join(requested))
        self.app.button(key="box_run").click().run()
        self.assert_healthy()
        self.assertIsNone(self.result("box_result"))
        selector = self.app.multiselect(key="box_display_genes")
        self.assertEqual(selector.options, requested)
        selected = requested[-3:]
        selector.set_value(selected)
        self.app.button(key="box_selection_run").click().run()
        self.assert_healthy()
        self.assertEqual(self.result("box_result")["genes"], selected)

    def test_editing_box_draft_discards_pending_selection_and_keeps_saved_plot(self):
        self.switch_view("box")
        self.app.text_area(key="box_genes").set_value("MYC")
        self.app.button(key="box_run").click().run()
        self.assert_healthy()
        committed = self.result("box_result")

        self.app.text_area(key="box_genes").set_value(" ".join(GENES[:10]))
        self.app.button(key="box_run").click().run()
        self.assert_healthy()
        self.assertIsNotNone(self.result("box_candidates"))
        self.assertEqual(self.result("box_result")["genes"], ["MYC"])

        self.app.text_area(key="box_genes").set_value("PTEN").run()
        self.assert_healthy()
        self.assertIsNone(self.result("box_candidates"))
        self.assertEqual(self.result("box_result")["input_signature"], committed["input_signature"])
        self.assertEqual(len(self.app.warning), 0)
        self.assertIn("Update", self.app.button(key="box_run").label)

    def test_box_selection_uses_valid_counts_and_preserves_cell_identity(self):
        rows = list(csv.reader(io.StringIO(score_csv().decode("utf-8"))))
        rows[0].insert(1, "cell_line_display_name")
        for i, row in enumerate(rows[1:], 1):
            row.insert(1, f"Cell {i}")
        rows[1][3] = ""  # MYC score missing for ACH-000001.
        rows[2][2] = ""  # ACH-000002 has no lineage label.
        content = io.StringIO()
        csv.writer(content).writerows(rows)
        self.current_upload = Upload(content.getvalue().encode("utf-8"), "missing_scores.csv")
        self.select_custom_source()
        self.assert_healthy()
        self.switch_view("box")
        self.app.text_area(key="box_genes").set_value("MYC\nPTEN")
        self.app.multiselect(key="box_lineages").set_value(["Liver"])
        self.app.checkbox(key="box_points").set_value(True)
        self.app.button(key="box_run").click().run()
        self.assert_healthy()

        frame = self.result("box_result")["plot_data"]
        self.assertEqual(set(frame["lineage"]), {"Liver"})
        self.assertEqual(frame.groupby("gene").size().to_dict(), {"MYC": 4, "PTEN": 5})
        self.assertFalse(frame["crispr_score"].isna().any())
        myc = frame.loc[frame["gene"] == "MYC"]
        self.assertEqual(set(myc["cell_line"]), {f"ACH-{i:06d}" for i in range(3, 7)})
        self.assertEqual(set(myc["cell_line_name"]), {f"Cell {i}" for i in range(3, 7)})

        figure = json.loads(self.app.get("plotly_chart")[0].proto.spec)
        traces = figure["data"]
        self.assertEqual([set(trace["y"]) for trace in traces], [{"Liver (n=4)"}, {"Liver (n=5)"}])
        self.assertTrue(all(trace["boxpoints"] == "all" for trace in traces))
        self.assertEqual(traces[0]["customdata"][0], ["ACH-000003", "Cell 3"])

        self.app.multiselect(key="box_lineages").set_value(["Unknown"])
        self.app.button(key="box_run").click().run()
        self.assert_healthy()
        unknown = self.result("box_result")["plot_data"]
        self.assertEqual(set(unknown["lineage"]), {"Unknown"})
        self.assertEqual(set(unknown["cell_line"]), {"ACH-000002"})
        self.assertEqual(unknown.groupby("gene").size().to_dict(), {"MYC": 1, "PTEN": 1})

    def test_cross_view_transfer_and_share_url(self):
        self.run_rank("MYC\nPTEN")
        self.app.button(key="rank_share_url").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.query_params["view"], "rank")
        self.assertEqual(self.app.query_params["genes"], "MYC,PTEN")

        self.app.button(key="rank_send_box").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.segmented_control(key="analysis_tab").value, "box")
        self.assertIsNotNone(self.result("box_result"))
        self.assertEqual(self.result("box_result")["genes"], ["MYC", "PTEN"])

        self.app.button(key="box_send_rank").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.segmented_control(key="analysis_tab").value, "rank")
        self.assertEqual(self.result("rank_result")["genes"], ["MYC", "PTEN"])

    def test_figure_settings_persist_across_tabs_and_empty_reference_is_not_overwritten(self):
        self.run_rank("E2F1")
        self.app.text_input(key="reference_a").set_value("").run()
        self.app.slider(key="point_size").set_value(7).run()
        self.assert_healthy()
        self.switch_view("box")
        self.switch_view("rank")
        self.assertEqual(self.app.text_input(key="reference_a").value, "")
        self.assertEqual(self.app.slider(key="point_size").value, 7)

    def test_multi_view_computes_preference_for_highlight_genes_only(self):
        self.switch_view("multi")
        self.app.text_area(key="multi_bg").set_value("\n".join(GENES[:10]))
        self.app.text_area(key="multi_hl").set_value("PLK1\nAURKA")
        self.app.button(key="multi_run").click().run()
        self.assert_healthy()
        pref = self.result("multi_result")["preference"]
        self.assertEqual(set(pref["gene"]), {"PLK1", "AURKA"})

    def test_box_export_height_resets_on_new_submission(self):
        self.switch_view("box")
        self.app.text_area(key="box_genes").set_value("MYC")
        self.app.button(key="box_run").click().run()
        self.assert_healthy()
        self.app.session_state["box_height"] = 450
        self.app.text_area(key="box_genes").set_value("MYC\nPTEN\nE2F1\nE2F2")
        self.app.button(key="box_run").click().run()
        self.assert_healthy()
        self.assertGreater(self.app.number_input(key="box_height").value, 1000)

    def test_codependency_scan_and_matrix_modes(self):
        self.switch_view("codep")
        self.app.text_input(key="codep_query").set_value("MYC")
        self.app.button(key="codep_run").click().run()
        self.assert_healthy()
        scan_result = self.result("codep_result")
        self.assertIsNotNone(scan_result)
        self.assertEqual(scan_result["mode"], "scan")
        self.assertEqual(scan_result["query_gene"], "MYC")
        self.assertEqual(len(scan_result["scan_df"]), len(GENES) - 1)
        self.assertGreaterEqual(len(self.app.get("plotly_chart")), 2)

        # Typing a numbered gene symbol like E2F1 and clearing via header Clear must stay exact.
        self.app.text_input(key="codep_query").set_value("E2F1").run()
        self.assert_healthy()
        self.assertEqual(self.app.text_input(key="codep_query").value, "E2F1")
        self.app.button(key="codep_clear").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.text_input(key="codep_query").value, "")

        # Search popover filters natively via text_input and writes single selection to codep_query.
        self.app.text_input(key="codep_codep_query_picker_q").set_value("E2F1").run()
        self.assert_healthy()
        self.app.button(key="codep_codep_query_picker_apply").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.text_input(key="codep_query").value, "E2F1")

        self.app.segmented_control(key="codep_mode").set_value("matrix").run()
        self.assert_healthy()
        self.app.text_area(key="codep_genes").set_value("MYC\nPTEN\nE2F1")
        self.app.button(key="codep_run").click().run()
        self.assert_healthy()
        matrix_result = self.result("codep_result")
        self.assertEqual(matrix_result["mode"], "matrix")
        self.assertEqual(matrix_result["genes"], ["MYC", "PTEN", "E2F1"])
        self.assertEqual(matrix_result["corr"].shape, (3, 3))
        self.assertGreaterEqual(len(self.app.get("plotly_chart")), 2)

        self.app.button(key="codep_share_url").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.query_params["view"], "codep")
        self.assertEqual(self.app.query_params["genes"], "MYC,PTEN,E2F1")

        self.app.multiselect(key="cohort").set_value(["Liver"]).run()
        self.assert_healthy()
        self.assertIsNone(self.result("codep_result"))

    def test_cross_view_transfer_to_codependency(self):
        self.run_rank("MYC")
        self.app.button(key="rank_send_codep").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.segmented_control(key="analysis_tab").value, "codep")
        self.assertEqual(self.result("codep_result")["mode"], "scan")
        self.assertEqual(self.result("codep_result")["query_gene"], "MYC")

        self.switch_view("rank")
        self.run_rank("MYC\nPTEN\nE2F1")
        self.app.button(key="rank_send_codep").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.segmented_control(key="analysis_tab").value, "codep")
        self.assertEqual(self.result("codep_result")["mode"], "matrix")
        self.assertEqual(self.result("codep_result")["genes"], ["MYC", "PTEN", "E2F1"])

        self.app.button(key="codep_send_box").click().run()
        self.assert_healthy()
        self.assertEqual(self.app.segmented_control(key="analysis_tab").value, "box")
        self.assertEqual(self.result("box_result")["genes"], ["MYC", "PTEN", "E2F1"])

    def test_initial_load_autoruns_when_default_genes_exist(self):
        iconic_genes = ["KRAS", "SOX10", "BRAF", "ESR1", "TP53", "MYC", "PTEN"]
        iconic_path = Path(self.tempdir.name) / "iconic.npz"
        scores = np.array([
            [-1.2 + i * 0.25 + r * 0.01 for i in range(len(iconic_genes))]
            for r in range(12)
        ], dtype=np.float64)
        np.savez_compressed(
            iconic_path,
            scores=scores,
            genes=np.array([f"{g} ({i + 1})" for i, g in enumerate(iconic_genes)], dtype="U32"),
            depmap_id=np.array([f"ACH-{r + 1:06d}" for r in range(12)], dtype="U16"),
            cell_line_display_name=np.array([f"Line {r + 1}" for r in range(12)], dtype="U32"),
            lineage=np.array(["Skin"] * 6 + ["Breast"] * 6, dtype="U16"),
        )
        iconic_path.with_suffix(".provenance.json").write_text(json.dumps({
            "release": "DepMap Public 26Q3",
            "score_type": "Chronos Gene Effect",
            "source": "iconic-fixture",
            "files": {"CRISPRGeneEffect.csv": {"sha256": "iconic", "md5": "iconic", "bytes": 0}},
            "n_models": 12,
            "n_genes": len(iconic_genes),
            "score_dtype": "float64",
            "lineage_column": "lineage",
        }), encoding="utf-8")

        st.cache_data.clear()
        st.cache_resource.clear()
        with patch.dict(os.environ, {"CRISPR_BUILTIN_MATRIX": str(iconic_path)}):
            fresh = AppTest.from_file(str(APP_PATH), default_timeout=30).run()
            self.assertEqual(len(fresh.exception), 0, [e.message for e in fresh.exception])
            self.assertEqual(len(fresh.warning), 0)
            self.assertIsNotNone(fresh.session_state["rank_result"])
            self.assertEqual(fresh.session_state["rank_result"]["genes"], ["KRAS", "SOX10", "BRAF", "ESR1", "TP53"])
            self.assertGreaterEqual(len(fresh.get("plotly_chart")), 1)
            # Subsequent cohort filter must still invalidate result until explicit Run.
            fresh.multiselect(key="cohort").set_value(["Skin"]).run()
            self.assertEqual(len(fresh.exception), 0, [e.message for e in fresh.exception])
            self.assertNotIn("rank_result", fresh.session_state)


if __name__ == "__main__":
    unittest.main()
