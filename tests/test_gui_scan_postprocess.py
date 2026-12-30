import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt5.QtCore import Qt
from PyQt5.QtGui import QImage
from PyQt5.QtTest import QTest
from PyQt5.QtWidgets import QApplication

import gui.gui_main as gui_main
from gui.run_manifest import RunManifest, write_manifest


class GuiScanPostprocessTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.tempdir = tempfile.TemporaryDirectory()
        self.temp_path = Path(self.tempdir.name).resolve()
        self.results_dir = self.temp_path / "gui_results"
        self.manifest_dir = self.results_dir / "manifests"
        self.runs_dir = self.results_dir / "runs"
        self.visual_export_dir = self.results_dir / "visual_exports"
        for directory in (self.results_dir, self.manifest_dir, self.runs_dir, self.visual_export_dir):
            directory.mkdir(parents=True, exist_ok=True)

        self.patchers = [
            mock.patch.object(gui_main, "RESULTS_DIR", self.results_dir),
            mock.patch.object(gui_main, "MANIFEST_DIR", self.manifest_dir),
            mock.patch.object(gui_main, "RUNS_DIR", self.runs_dir),
            mock.patch.object(gui_main, "VISUAL_EXPORT_DIR", self.visual_export_dir),
            mock.patch.object(gui_main, "TRANSIENT_CACHE_PREF_PATH", self.temp_path / "prefs.json"),
            mock.patch.object(gui_main, "STOP_FLAG", self.temp_path / "gui_stop.flag"),
        ]
        for patcher in self.patchers:
            patcher.start()
        self.window = gui_main.MainWindow()
        self.app.processEvents()

    def tearDown(self):
        self.window.close()
        self.app.processEvents()
        for patcher in reversed(self.patchers):
            patcher.stop()
        self.tempdir.cleanup()

    def _select_case(self, case_id: str):
        if self.window.current_case == case_id:
            self.window._apply_case_state_to_ui()
            self.window._set_idle_state()
        else:
            self.window.navigator.setCurrentItem(self.window.case_items[case_id])
        self.app.processEvents()

    def _write_manifest(self, case_id: str, native_dir: Path, curve_csv_paths):
        manifest = RunManifest(
            category_id=gui_main.CASE_DEFINITIONS[case_id].category_id,
            case_id=case_id,
            run_id=f"{case_id}_20260401_000000",
            status="completed",
            backend_mode="batch_script",
            curve_kind=gui_main.CASE_DEFINITIONS[case_id].curve_kind,
            run_profile="preview",
            source_script="",
            run_dir=str(self.runs_dir / case_id / f"{case_id}_20260401_000000"),
            runtime_params_path="",
            native_output_dir=str(native_dir),
            curve_csv_paths=[str(path) for path in curve_csv_paths],
        )
        write_manifest(self.manifest_dir / f"{case_id}_latest.json", manifest)

    def test_study_names_preserve_input_identifiers_and_precision(self):
        w = self.window
        w.show()
        defaults = json.loads(gui_main.DEFAULT_PARAMS_PATH.read_text(encoding="utf-8"))
        for case in gui_main.CASE_REGISTRY:
            self._select_case(case.case_id)
            expected = defaults["scan_defaults"].get(case.case_id, [])
            baseline = w.collect_params()
            for index in range(w.study_list.count()):
                w.study_list.setCurrentRow(index)
                self.assertEqual(w._collect_scan_cases(case), expected)
                self.assertEqual(w.collect_params(), baseline)
                self.assertNotIn(gui_main.study_key(expected[index]), w.study_list.currentItem().text())
            geometry = w._geometry()
            self.assertGreater(geometry.w, 0)
            self.assertGreater(geometry.h, 0)
            if case.case_id == "fang_flat_grooved_scan":
                self.assertEqual(baseline["h_fine"], defaults["case_defaults"][case.case_id]["h_fine"])
        self._select_case("double_notched_monotonic")
        w.study_list.setCurrentRow(1)
        case = w._current_case_def()
        self.assertEqual(w.study_list.currentItem().text(), "Unequal biaxial")
        self.assertEqual(w.study_list.currentItem().data(Qt.UserRole + 1), "0.70")
        original = w._collect_scan_cases(case)
        with mock.patch.object(gui_main.QInputDialog, "getText", return_value=("Test loading", True)):
            w.rename_study_button.click()
        self.assertEqual(w._collect_scan_cases(case), original)
        field = w.study_fields["left_scale"][1]
        field.selectAll()
        QTest.keyClicks(field, "1e0")
        self.assertEqual(w.study_list.currentItem().text(), "Test loading")
        self.assertIn("Equal biaxial", w.study_description.text())
        self.assertEqual(w._collect_scan_cases(case)[1]["left_scale"], 1.0)
        self.assertEqual(w._collect_scan_cases(case)[1]["title"], original[1]["title"])
        w.scan_add_button.click()
        self.assertEqual(len({row["tag"] for row in w._collect_scan_cases(case)}), 3)
        w.scan_remove_button.click()
        w.scan_reset_button.click()
        self.assertEqual(w._collect_scan_cases(case), original)

    def test_study_results_match_saved_inputs_after_edits(self):
        w = self.window
        case_id = "offset_double_notch_fatigue"
        self._select_case(case_id)
        w.show()
        case = w._current_case_def()
        rows = w._collect_scan_cases(case)
        runtime = self.temp_path / "runtime.json"
        runtime.write_text(json.dumps({"params": w.collect_params(), "scan_cases": rows}), encoding="utf-8")
        paths = []
        for row in rows:
            path = self.temp_path / row["label"] / "damage_final.png"
            path.parent.mkdir()
            image = QImage(24, 24, QImage.Format_RGB32)
            image.fill(Qt.white)
            self.assertTrue(image.save(str(path)))
            paths.append(str(path))
        manifest = RunManifest(case.category_id, case_id, "mock", "completed", case.backend_mode,
                               case.curve_kind, "preview", "", "", str(runtime), str(self.temp_path),
                               damage_paths=paths)
        w._apply_manifest_to_state(case_id, self.temp_path / "manifest.json", manifest)
        w._current_state()["mesh_ready"] = True
        w._apply_case_state_to_ui()
        w._set_idle_state()
        w.study_list.setCurrentRow(1)
        w.tabs.setCurrentIndex(w.compute_tab_index)
        self.assertEqual(str(w.compute_mesh._image_version[0]), paths[1])
        edit = w.study_fields["y_left_mm"][1]
        edit.selectAll()
        QTest.keyClicks(edit, "28")
        self.assertEqual(w.study_list.currentItem().text(), "5 mm offset")
        self.assertFalse(w.run_button.isEnabled())
        self.assertIsNone(w.compute_mesh._image_version)
        w.tabs.setCurrentIndex(w.post_tab_index)
        w.postprocess_view_combo.setCurrentIndex(w.postprocess_view_combo.findData("Damage"))
        self.assertEqual(w.post_study.currentText(), "4 mm offset")
        self.assertIn("changed", w.results_notice.text())
        self.assertEqual(w.history_combo.currentData(), paths[1])
        w.post_study.setCurrentIndex(2)
        self.assertEqual(w.study_list.currentRow(), 2)
        self.assertEqual(w.post_study.currentText(), "8 mm offset")
        self.assertEqual(w.history_combo.currentData(), paths[2])
        self.assertEqual(w.history_combo.count(), 1)

    def test_annotation_mode_and_real_frame_labels(self):
        w = self.window
        w.show()
        for action in w.annotations.actions():
            action.trigger()
            self.assertTrue(all(v.image_label.annotation_mode == action.text() for v in w._viewers))
        for filename, expected in (
            ("damage_N000050.png", "Damage at cycle 50"),
            ("result_d090_step000017.vtu", "Damage at step 17"),
            ("damage_final.png", "Final result"),
            ("cycle_0002.vtu", "Damage at cycle 2"),
        ):
            self.assertEqual(gui_main.frame_description("Damage", Path(filename)), expected)
        viewer = w.mesh_preview_label
        viewer.set_image(None, "No image")
        w._sync_view_actions()
        self.assertFalse(w.annotations.isEnabled())

    def test_fang_manifest_collects_summary_and_force_displacement_csvs(self):
        native_dir = self.temp_path / "fang_native"
        (native_dir / "H01E").mkdir(parents=True, exist_ok=True)
        (native_dir / "H02E").mkdir(parents=True, exist_ok=True)
        (native_dir / "scan_summary.csv").write_text("label,H_ratio\nH01E,0.1\nH02E,0.2\n", encoding="utf-8")
        (native_dir / "H01E" / "force_displacement_H01E.csv").write_text("u_mm,F_kN\n0,0\n1,2\n", encoding="utf-8")
        (native_dir / "H02E" / "force_displacement_H02E.csv").write_text("u_mm,F_kN\n0,0\n1,3\n", encoding="utf-8")

        case = gui_main.CASE_DEFINITIONS["fang_flat_grooved_scan"]
        manifest = self.window._build_fang_manifest(case, native_output_dir=native_dir, run_profile="preview")

        self.assertIsNotNone(manifest)
        self.assertEqual(
            {Path(path).name for path in manifest.curve_csv_paths},
            {"scan_summary.csv", "force_displacement_H01E.csv", "force_displacement_H02E.csv"},
        )

    def test_offset_manifest_collects_summary_and_history_csvs(self):
        native_dir = self.temp_path / "offset_native"
        (native_dir / "aligned").mkdir(parents=True, exist_ok=True)
        (native_dir / "offset_mid").mkdir(parents=True, exist_ok=True)
        (native_dir / "scan_summary.csv").write_text("case_label,cycle_coalescence\naligned,100\noffset_mid,120\n", encoding="utf-8")
        (native_dir / "aligned" / "history.csv").write_text("cycle,gap_mm\n1,0.1\n2,0.2\n", encoding="utf-8")
        (native_dir / "offset_mid" / "history.csv").write_text("cycle,gap_mm\n1,0.15\n2,0.25\n", encoding="utf-8")

        case = gui_main.CASE_DEFINITIONS["offset_double_notch_fatigue"]
        manifest = self.window._build_offset_scan_manifest(case, native_output_dir=native_dir, run_profile="preview")

        self.assertIsNotNone(manifest)
        self.assertEqual(
            {Path(path).relative_to(native_dir).as_posix() for path in manifest.curve_csv_paths},
            {"scan_summary.csv", "aligned/history.csv", "offset_mid/history.csv"},
        )

    def test_summary_table_and_comparison_curve_views_render_scan_results(self):
        case_id = "fang_flat_grooved_scan"
        native_dir = self.temp_path / "fang_view_native"
        case_a_dir = native_dir / "H01E"
        case_b_dir = native_dir / "H02E"
        case_a_dir.mkdir(parents=True, exist_ok=True)
        case_b_dir.mkdir(parents=True, exist_ok=True)
        summary_csv = native_dir / "scan_summary.csv"
        curve_a = case_a_dir / "force_displacement_H01E.csv"
        curve_b = case_b_dir / "force_displacement_H02E.csv"
        summary_csv.write_text(
            "label,H_ratio,runtime_s,n_steps,u_final_mm,f_peak_kN,d_final\nH01E,0.10,1.0,10,0.20,5.00,0.95\nH02E,0.20,1.2,11,0.25,6.50,0.98\n",
            encoding="utf-8",
        )
        curve_a.write_text("u_mm,F_kN\n0.0,0.0\n0.1,2.0\n0.2,5.0\n", encoding="utf-8")
        curve_b.write_text("u_mm,F_kN\n0.0,0.0\n0.1,2.5\n0.2,6.5\n", encoding="utf-8")
        self._write_manifest(case_id, native_dir, [summary_csv, curve_a, curve_b])

        self._select_case(case_id)

        view_names = [self.window.postprocess_view_combo.itemText(index) for index in range(self.window.postprocess_view_combo.count())]
        self.assertEqual(view_names, ["Finite element mesh", "Damage", "Study summary", "Compare curves", "Result figures"])

        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self.window.postprocess_view_combo.setCurrentText("Study summary")
        self.app.processEvents()
        self.assertEqual(self.window.postprocess_table.columnCount(), 7)
        self.assertEqual(self.window.postprocess_table.rowCount(), 2)
        self.assertEqual(self.window.postprocess_table.horizontalHeaderItem(0).text(), "Study")
        self.assertEqual(self.window.postprocess_table.item(1, 5).text(), "6.50")

        self.window.postprocess_view_combo.setCurrentText("Compare curves")
        self.app.processEvents()
        lines = self.window.postprocess_curve_canvas.axes.lines
        self.assertEqual(len(lines), 2)
        self.assertEqual([line.get_label() for line in lines], ["H/E = 0.10", "H/E = 0.20"])
        self.assertEqual(list(lines[0].get_xdata()), [0.0, 0.1, 0.2])
        self.assertEqual(list(lines[1].get_ydata()), [0.0, 2.5, 6.5])
        self.assertEqual("2 curves", self.window.postprocess_detail_label.text())


if __name__ == "__main__":
    unittest.main()
