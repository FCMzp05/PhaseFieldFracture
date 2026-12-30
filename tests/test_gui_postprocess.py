import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import meshio
import numpy as np
from PyQt5.QtCore import QPoint, QPointF, QPropertyAnimation, Qt
from PyQt5.QtGui import QColor, QFontMetricsF, QImage, QWheelEvent
from PyQt5.QtTest import QTest
from PyQt5.QtWidgets import QGraphicsOpacityEffect
from PyQt5.QtWidgets import QApplication

import gui.gui_main as gui_main
from gui.run_manifest import RunManifest, load_manifest, write_manifest
from visual import gui_case_exporters


class GuiPostprocessTests(unittest.TestCase):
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
        self.cache_pref_path = self.temp_path / "gui_cache_pref.json"
        for directory in (self.results_dir, self.manifest_dir, self.runs_dir, self.visual_export_dir):
            directory.mkdir(parents=True, exist_ok=True)

        self.patchers = [
            mock.patch.object(gui_main, "RESULTS_DIR", self.results_dir),
            mock.patch.object(gui_main, "MANIFEST_DIR", self.manifest_dir),
            mock.patch.object(gui_main, "RUNS_DIR", self.runs_dir),
            mock.patch.object(gui_main, "VISUAL_EXPORT_DIR", self.visual_export_dir),
            mock.patch.object(gui_main, "STOP_FLAG", self.temp_path / "gui_stop.flag"),
            mock.patch.object(gui_main, "TRANSIENT_CACHE_PREF_PATH", self.cache_pref_path),
        ]
        for patcher in self.patchers:
            patcher.start()
        self.window = None

    def tearDown(self):
        if self.window is not None:
            self.window.close()
            self.app.processEvents()
        for patcher in reversed(self.patchers):
            patcher.stop()
        self.tempdir.cleanup()

    def _open_window(self):
        self.window = gui_main.MainWindow()
        self.app.processEvents()

    def _flush_events(self):
        self.app.processEvents()
        QApplication.sendPostedEvents()
        self.app.processEvents()

    def _select_case(self, case_id: str):
        if self.window.current_case == case_id:
            self.window._apply_case_state_to_ui()
            self.window._set_idle_state()
        else:
            self.window.navigator.setCurrentItem(self.window.case_items[case_id])
        self.app.processEvents()

    def _view_names(self):
        return [self.window.postprocess_view_combo.itemText(index) for index in range(self.window.postprocess_view_combo.count())]

    def _set_postprocess_view(self, view_key: str):
        index = self.window.postprocess_view_combo.findData(view_key)
        self.assertGreaterEqual(index, 0)
        self.window.postprocess_view_combo.setCurrentIndex(index)
        self.app.processEvents()

    def _write_postprocess_manifest(self, case_id: str, *, damage_frames: int = 0, displacement_frames: int = 0, vtk_frames: int = 0):
        native_dir = self.runs_dir / case_id / f"{case_id}_20260402_000000" / "native"
        native_dir.mkdir(parents=True, exist_ok=True)

        mesh_msh = native_dir / "mesh_SENT.msh"
        mesh_png = native_dir / "mesh_SENT.png"
        damage_png = native_dir / "d_final_SENT.png"
        displacement_png = native_dir / "u_mag_final_SENT.png"
        curve_csv = native_dir / "F_u_curve_SENT.csv"
        mesh_msh.write_text("mesh", encoding="utf-8")
        curve_csv.write_text("u_mm,F_kN\n0.0,0.0\n0.1,2.0\n", encoding="utf-8")

        snapshot_paths = []
        for frame_index in range(1, damage_frames + 1):
            snapshot_path = native_dir / f"snap_SENT_{frame_index:04d}.png"
            image = QImage(640, 480, QImage.Format_RGB32)
            image.fill(QColor("#f6d9d6"))
            self.assertTrue(image.save(str(snapshot_path)))
            snapshot_paths.append(str(snapshot_path))

        displacement_paths = []
        for frame_index in range(1, displacement_frames + 1):
            displacement_frame_path = native_dir / f"u_mag_SENT_{frame_index:04d}.png"
            image = QImage(640, 480, QImage.Format_RGB32)
            image.fill(QColor("#d6e6f6"))
            self.assertTrue(image.save(str(displacement_frame_path)))
            displacement_paths.append(str(displacement_frame_path))

        vtk_paths = []
        for frame_index in range(1, vtk_frames + 1):
            vtk_path = native_dir / f"result_SENT_{frame_index:04d}.vtu"
            vtk_path.write_text("vtk", encoding="utf-8")
            vtk_paths.append(str(vtk_path))

        for image_path, color in (
            (mesh_png, QColor("#e2ebf4")),
            (damage_png, QColor("#f6d9d6")),
            (displacement_png, QColor("#d6e6f6")),
        ):
            image = QImage(640, 480, QImage.Format_RGB32)
            image.fill(color)
            self.assertTrue(image.save(str(image_path)))

        manifest = RunManifest(
            category_id=gui_main.CASE_DEFINITIONS[case_id].category_id,
            case_id=case_id,
            run_id=f"{case_id}_20260402_000000",
            status="completed",
            backend_mode="protocol_julia",
            curve_kind="force_displacement",
            run_profile="preview",
            source_script="",
            run_dir=str(self.runs_dir / case_id / f"{case_id}_20260402_000000"),
            runtime_params_path="",
            native_output_dir=str(native_dir),
            mesh_paths=[str(mesh_msh), str(mesh_png)],
            snapshot_paths=snapshot_paths,
            vtk_paths=vtk_paths,
            curve_csv_paths=[str(curve_csv)],
            damage_paths=[str(damage_png)],
            displacement_paths=displacement_paths + [str(displacement_png)],
        )
        write_manifest(self.manifest_dir / f"{case_id}_latest.json", manifest)

    def test_all_benchmarks_open_offscreen(self):
        self._open_window()
        for case in gui_main.CASE_REGISTRY:
            self._select_case(case.case_id)
            self.assertEqual(self.window.current_case, case.case_id)
            self.assertIsNone(self.window.worker)
            self.assertIsNone(self.window._setup_process)

    def test_saved_curve_samples(self):
        # Two saved rows per case. CT uses the last two rows of a 60,000-cycle history.
        # The study traces are load_bias, H01E and aligned, respectively.
        expected = {
            "sent_tension": ([4e-5, 8e-5], [0.005667728820377002, 0.011335296734755865]),
            "sens_shear": ([.0001, .0002], [0.0048652855127347275, 0.009730397061112825]),
            "double_notched_monotonic": ([1/60, 1/30], [6.187657903916388, 9.126482909659458]),
            "fang_flat_grooved_scan": ([.01, .02], [0.2656275465283278, 0.5310142947652692]),
            "offset_double_notch_fatigue": ([1, 2], [13., 13.]),
            "tpb_fatigue": ([1, 2], [0., 0.]),
            "sent_elasto_plastic_fatigue": ([1, 2], [0., 0.]),
            "ct_elasto_plastic_fatigue": ([59900, 60000], [0.12961956428864063] * 2),
        }
        self._open_window()
        self.assertEqual(set(expected), set(gui_main.CASE_DEFINITIONS))
        for key, values in expected.items():
            with self.subTest(case=key):
                path = Path(__file__).parent / "fixtures" / (key + ".csv")
                case = gui_main.CASE_DEFINITIONS[key]
                columns = case.curve_columns or case.comparison_curve_columns
                self.assertEqual(self.window._load_xy_from_csv(path, *columns), values)

    def test_restore_disabled_allows_manual_import_of_moved_run(self):
        gui_main.write_transient_cache_preference(False)
        self._write_postprocess_manifest("sent_tension")
        self._open_window()
        w = self.window
        self.assertIsNone(w.case_states["sent_tension"]["manifest"])
        saved = self.manifest_dir / "sent_tension_latest.json"
        manifest = load_manifest(saved)
        run = Path(manifest.run_dir)
        write_manifest(run / "manifest.json", manifest)
        target = self.temp_path / "历史 data"
        target.mkdir()
        saver = gui_main.SaveResultsWorker(manifest, target)
        saver.run()
        self.assertFalse(saver.error)
        moved = saver.destination.rename(target / "renamed")
        run.rename(self.temp_path / "offline")
        path = moved / "manifest.json"
        self.assertEqual(load_manifest(path).run_dir, ".")
        with mock.patch.object(gui_main.QFileDialog, "getOpenFileName", return_value=(str(path), "")):
            w._open_results()
        self.assertEqual(w.tabs.currentIndex(), w.post_tab_index)
        self.assertEqual(w._current_state()["curve_y"], [0., 2.])
        self.assertFalse(w._current_state()["mesh_ready"])
        self.assertEqual(load_manifest(saved).run_dir, str(run))
        (moved / "unrelated.txt").write_text("private")
        another = gui_main.SaveResultsWorker(w._current_state()["manifest"], target, imported=True)
        another.run()
        self.assertFalse(another.error)
        self.assertFalse((another.destination / "unrelated.txt").exists())
        self.assertTrue((another.destination / "native/F_u_curve_SENT.csv").is_file())
        manifest.run_dir = r"C:\old\run"
        manifest.native_output_dir = manifest.run_dir + r"\native"
        manifest.curve_csv_paths = [manifest.native_output_dir + r"\F_u_curve_SENT.csv"]
        manifest.mesh_paths = manifest.damage_paths = manifest.displacement_paths = []
        write_manifest(path, manifest)
        self.assertEqual(gui_main.open_bundle(path).curve_csv_paths, [str(moved / "native/F_u_curve_SENT.csv")])
        manifest.curve_csv_paths = ["../outside.csv"]
        write_manifest(path, manifest)
        with self.assertRaises(ValueError):
            gui_main.open_bundle(path)

    def test_setup_can_be_cancelled_and_retried(self):
        self._open_window()
        w = self.window
        with mock.patch.object(gui_main, "GUI_DIR", self.temp_path), \
                mock.patch.dict(os.environ, {"PFF_HOME": str(self.temp_path)}), \
                mock.patch.object(gui_main.QMessageBox, "question", return_value=gui_main.QMessageBox.Yes), \
                mock.patch.object(gui_main.desktop, "solver_settings", return_value={"executable": "fake"}):
            script = self.temp_path / "desktop.py"
            script.write_text("import os, time\nif os.name == 'posix': os.setsid()\nprint('ready')\ntime.sleep(10)\n")
            w._setup_julia()
            dialog = w._setup_dialog
            self._wait_for_mesh(lambda: "ready" in dialog.findChild(gui_main.QPlainTextEdit).toPlainText())
            next(b for b in dialog.findChildren(gui_main.QPushButton) if b.text() == "Cancel").click()
            self._wait_for_mesh(lambda: w._setup_process is None)
            self.assertIn("cancelled", dialog.findChild(gui_main.QLabel).text())
            script.write_text("print('done')\n")
            next(b for b in dialog.findChildren(gui_main.QPushButton) if b.text() == "Retry").click()
            self._wait_for_mesh(lambda: w._setup_process is None)
            self.assertIn("Julia is ready", w._setup_dialog.findChild(gui_main.QLabel).text())
            w._setup_dialog.close()

    def test_closing_during_setup_stops_installer_and_removes_staging(self):
        self._open_window()
        w = self.window
        w.show()
        with mock.patch.object(gui_main, "GUI_DIR", self.temp_path), \
                mock.patch.dict(os.environ, {"PFF_HOME": str(self.temp_path)}), \
                mock.patch.object(gui_main.QMessageBox, "question", return_value=gui_main.QMessageBox.Yes):
            script = self.temp_path / "desktop.py"
            script.write_text("import os, time\nif os.name == 'posix': os.setsid()\n"
                              "print(os.environ['PFF_SETUP_TEMP'])\ntime.sleep(10)\n")
            w._setup_julia()
            details = w._setup_dialog.findChild(gui_main.QPlainTextEdit)
            self._wait_for_mesh(lambda: bool(details.toPlainText()))
            stage = Path(details.toPlainText().strip())
            self.assertTrue(stage.is_dir())
            w.close()
            self._wait_for_mesh(lambda: w._setup_process is None and not w.isVisible())
            self.assertFalse(stage.exists())

    def test_scale_ticks_cover_damage_small_displacements_and_zero(self):
        ticks, multiplier = gui_main.scale_ticks("d", 1., 240)
        self.assertEqual([s for _, s in ticks], ["0", "0.25", "0.5", "0.75", "1"])
        self.assertEqual(multiplier, "")
        ticks, multiplier = gui_main.scale_ticks("mm", .000167, 120)
        self.assertEqual(multiplier, "×10⁻⁴")
        self.assertEqual(ticks[-1], (1., "1.67"))
        self.assertEqual(gui_main.scale_ticks("mm", 0., 120), ([(0., "0")], ""))
        self.assertLessEqual(len(gui_main.scale_ticks("MPa", 600, 60)[0]), 3)

    def test_damage_uses_turbo_for_each_benchmark_and_keeps_other_palettes(self):
        self._open_window()
        w = self.window
        source = self.temp_path / "result_final.vtu"
        source.touch()
        with mock.patch.object(w, "_start_spatial_read"):
            for case in gui_main.CASE_REGISTRY:
                self._select_case(case.case_id)
                for field, palette in (("Damage", "turbo"), ("Displacement", "viridis"), ("Von Mises", "plasma")):
                    w._show_spatial(w.compute_mesh, source, field)
                    key = w.compute_mesh.spatial_key[0]
                    self.assertEqual(key[2], palette)
                    if field == "Damage":
                        self.assertEqual(key[3], 1.)
            w._spatial_queue.clear()

    def test_tpb_peak_fields_and_legacy_unloaded_frames(self):
        mesh = meshio.Mesh(
            np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]),
            [("triangle", np.array([[0, 1, 2]]))],
            point_data={"uh": np.zeros((3, 2)), "d": np.ones(3)},
            cell_data={"sigmaeq": [np.zeros(1)]},
        )
        for field in ("Displacement", "Von Mises"):
            self.assertIsNone(gui_main.peak_field(mesh, field, "tpb_fatigue"))
            self.assertFalse(gui_main.spatial_values(mesh, field, "tpb_fatigue")[0].any())
        mesh.point_data.update(u_peak=np.tile([.003, .004], (3, 1)), d_peak=np.zeros(3))
        mesh.cell_data["sigmaeq_peak"] = [np.array([.25])]
        np.testing.assert_allclose(gui_main.spatial_values(mesh, "Displacement", "tpb_fatigue")[0], .005)
        np.testing.assert_allclose(gui_main.spatial_values(mesh, "Von Mises", "tpb_fatigue")[0], .25)
        np.testing.assert_allclose(gui_main.spatial_values(mesh, "Damage", "tpb_fatigue")[0], 1.)

    def test_sent_fatigue_keeps_displacement_and_stress_at_cycle_end(self):
        case = "sent_elasto_plastic_fatigue"
        mesh = mock.Mock(point_data={"u": np.array([[.003, .004]]), "u_peak": np.array([[.03, .04]]),
                                    "sigmaeq": np.array([120.])}, cell_data={})
        np.testing.assert_allclose(gui_main.spatial_values(mesh, "Displacement", case)[0], .005)
        np.testing.assert_allclose(gui_main.spatial_values(mesh, "Von Mises", case)[0], 120.)
        self.assertIsNone(gui_main.peak_field(mesh, "Displacement", case))
        self._write_postprocess_manifest(case, vtk_frames=1)
        manifest = load_manifest(gui_main.latest_manifest_path(case))
        with mock.patch.object(gui_main, "read_mesh_cached", return_value=mesh):
            worker = gui_main.FieldRangeWorker(manifest, field="Displacement", unit="mm")
            worker.run()
            self.assertFalse(worker.error)
            self.assertAlmostEqual(worker.limit, .005)

    def test_numeric_damage_matches_the_study_and_preserves_raster_only_frames(self):
        case = "double_notched_monotonic"
        self._write_postprocess_manifest(case)
        archive = gui_main.latest_manifest_path(case)
        manifest = load_manifest(archive)
        folder = Path(manifest.native_output_dir)
        manifest.damage_paths.clear()
        manifest.curve_csv_paths.clear()
        for study in ("paper", "load_bias"):
            target = folder / study
            target.mkdir()
            for name in ("damage_final.png", "damage_interval_step000001.png"):
                image = QImage(20, 20, QImage.Format_RGB32)
                image.fill(Qt.white)
                image.save(str(target / name))
                manifest.snapshot_paths.append(str(target / name))
            vtk = target / "result_final.vtu"
            vtk.touch()
            manifest.vtk_paths.append(str(vtk))
        write_manifest(archive, manifest)
        self._open_window()
        self._select_case(case)
        w = self.window
        for study in ("paper", "load_bias"):
            w._current_state()["study_key"] = study
            frames = w._history_paths_for_case(case, "Damage")
            self.assertEqual(len(frames), 2)
            self.assertIsNone(w._frame_source(frames[0]))
            self.assertEqual(w._frame_source(frames[1]), folder / study / "result_final.vtu")
        w.show()
        w.tabs.setCurrentIndex(w.post_tab_index)
        w._current_state()["history_selection"]["Damage"] = str(frames[0])
        self._set_postprocess_view("Damage")
        self.assertIn("Original colors", w.result_metadata.text())
        self.assertTrue(w.postprocess_label.color_scale.isHidden())

    def test_shared_scale_uses_all_studies_and_invalidates_on_file_change(self):
        case = "double_notched_monotonic"
        self._write_postprocess_manifest(case)
        manifest = load_manifest(gui_main.latest_manifest_path(case))
        paths = [self.temp_path / study / "result_final.vtu" for study in ("paper", "load_bias")]
        manifest.vtk_paths = [str(p) for p in paths]
        fields = {}
        for i, path in enumerate(paths):
            path.parent.mkdir()
            path.write_bytes(b"v1")
            fields[path] = mock.Mock(point_data={
                "u": np.array([[3., 4.]]) * i,
                "sigmaeq": np.array([120. + 180.*i] * 60 + [1800.]),
            }, cell_data={})
        with mock.patch.object(gui_main, "read_mesh_cached", side_effect=fields.__getitem__) as read:
            worker = gui_main.FieldRangeWorker(manifest, field="Displacement", unit="mm")
            worker.run()
            self.assertFalse(worker.error)
            self.assertEqual(worker.limit, 5.)
            self.assertEqual(read.call_count, 2)
            worker.previous = (worker.version_map, worker.runtime_version, worker.limit)
            worker.run()
            self.assertEqual(read.call_count, 2)
            paths[1].write_bytes(b"changed")
            fields[paths[1]].point_data["u"][:] = 0.
            worker.run()
            self.assertEqual(worker.limit, 0.)
            stress = gui_main.FieldRangeWorker(manifest)
            stress.run()
            self.assertFalse(stress.error)
            self.assertEqual(stress.limit, 400.)
            paths[0].unlink()
            stress.run()
            self.assertIn("Missing VTU", stress.error)

    def test_shared_displacement_scale_does_not_replace_frame_extrema(self):
        self._write_postprocess_manifest("sent_tension", vtk_frames=2)
        archive = gui_main.latest_manifest_path("sent_tension")
        manifest = load_manifest(archive)
        manifest.displacement_paths = []
        write_manifest(archive, manifest)
        frames = {}
        for i, path in enumerate(manifest.vtk_paths):
            frames[Path(path)] = meshio.Mesh(
                np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]),
                [("triangle", np.array([[0, 1, 2]]))],
                point_data={"uh": np.array([[0., 0.], [.123456789, 0.], [float(i), 0.]])},
            )
        self._open_window()
        w = self.window
        w.show()
        w.tabs.setCurrentIndex(w.post_tab_index)
        viewer = w.postprocess_label
        def ready():
            return not (w._render_worker or w._spatial_reader or viewer._loading)

        with mock.patch.object(gui_main, "read_mesh_cached", side_effect=frames.__getitem__):
            self._set_postprocess_view("Displacement")
            self._wait_for_mesh(ready)
            self.assertEqual(viewer.image_label.drawing.legend[:2], ("mm", 1.))
            viewer.zoom_in()
            zoom = viewer._current_scale_factor()
            with mock.patch.object(gui_main.FieldRangeWorker, "start") as rescan:
                w.postprocess_timeline_slider.setValue(0)
                self._wait_for_mesh(ready)
                rescan.assert_not_called()
            self.assertEqual(viewer._current_scale_factor(), zoom)
            self.assertEqual(viewer.image_label.drawing.legend[:2], ("mm", 1.))
            self.assertEqual(w.fact_values["Maximum"][1].text(), "0.1235 mm")
            self.assertIn("0.123456789 mm", w.fact_values["Maximum"][1].toolTip())
            self.assertEqual(w.fact_values["Minimum"][1].text(), "0 mm")
            self._set_postprocess_view("Damage")
            self.assertTrue(viewer.color_scale.isHidden())

    def test_chart_fonts_styles_and_data_stay_local_to_the_gui(self):
        self._open_window()
        w = self.window
        w.log_box.ensurePolished()
        log_metrics = QFontMetricsF(w.log_box.font())
        widths = [log_metrics.horizontalAdvance(c) for c in "0123456789iW.: -+"]
        self.assertLess(max(widths) - min(widths), .1, w.log_box.fontInfo().family())
        metrics = QFontMetricsF(gui_main.data_font())
        widths = [metrics.horizontalAdvance(c) for c in "0123456789"]
        self.assertLess(max(widths)-min(widths), .1)
        canvas = w.curve_canvas
        before = dict(gui_main.mpl.rcParams)
        canvas.update_curve([0, 1, 2], [0, 9, 5])
        canvas.update_curve([0, 1, 2], [0, 6, 4])
        line = canvas.axes.lines[0]
        self.assertEqual((line.get_color(), line.get_linestyle()), ("black", "-"))
        self.assertEqual(list(line.get_ydata()), [0, 6, 4])
        canvas.update_curves([{"x": [0, 1], "y": [0, 2], "label": "A"},
                              {"x": [0, 1], "y": [0, 3], "label": "B"}])
        self.assertEqual([line.get_linestyle() for line in canvas.axes.lines], ["-", "--"])
        self.assertTrue(all(line.get_color() == "black" for line in canvas.axes.lines))
        self.assertFalse(any(line.get_visible() for line in canvas.axes.get_xgridlines()))
        self.assertEqual(dict(gui_main.mpl.rcParams), before)

    def test_windows_install_hint_quotes_unicode_project_and_executable(self):
        diagnostics = gui_main.JuliaDiagnostics()
        diagnostics.record("ERROR: Package Gmsh is required but does not seem to be installed")
        with mock.patch.object(sys, "platform", "win32"), \
                mock.patch.object(gui_main, "JULIA_COMMAND", r"C:\Program Files\Julia\julia.exe"), \
                mock.patch.object(gui_main, "REPO_ROOT", self.temp_path / "实验 O'Brien"):
            hint, _ = diagnostics.report(diagnostics.summary(1))
        self.assertIn(r"& 'C:\Program Files\Julia\julia.exe' '--project=", hint)
        self.assertIn("实验 O''Brien' '-e' 'using Pkg; Pkg.instantiate()'", hint)

    def test_solver_setup_does_not_discard_results_or_start_a_job(self):
        self._write_postprocess_manifest("sent_tension")
        with mock.patch.dict(os.environ, {"PFF_MANAGED": "1", "PFF_HOME": str(self.temp_path)}), \
                mock.patch.object(gui_main.QMessageBox, "question", return_value=gui_main.QMessageBox.Cancel), \
                mock.patch.object(gui_main.desktop, "solver_settings", return_value=None) as settings:
            self._open_window()
            w = self.window
            w.show()
            old = w._current_state()["manifest"]
            self.assertIsNotNone(old)
            with mock.patch.object(w, "_start_worker") as launch, mock.patch.object(gui_main, "GUI_DIR", self.temp_path):
                w.start_mesh_generation()
                w._current_state().update(mesh_ready=True, mesh_artifact_path=Path(old.mesh_paths[0]))
                w.start_run()
                self.assertIsNone(w._setup_process)
                self.assertIs(w._current_state()["manifest"], old)
                script = self.temp_path / "desktop.py"
                script.write_text("print('test failure')\nraise SystemExit(1)\n", encoding="utf-8")
                gui_main.QMessageBox.question.return_value = gui_main.QMessageBox.Yes
                w.start_mesh_generation()
                self._wait_for_mesh(lambda: w._setup_process is None)
                dialog = w._setup_dialog
                self.assertIn("test failure", dialog.findChild(gui_main.QPlainTextEdit).toPlainText())
                retry = next(b for b in dialog.findChildren(gui_main.QPushButton) if b.text() == "Retry")
                self.assertTrue(retry.isVisible())
                script.write_text("print('test success')\n", encoding="utf-8")
                settings.return_value = {"executable": "test"}
                retry.click()
                self._wait_for_mesh(lambda: w._setup_process is None)
                self.assertTrue(w._solver_ready())
                self.assertIs(w._current_state()["manifest"], old)
                launch.assert_not_called()
                w._setup_dialog.close()

    def test_protocol_case_exposes_von_mises_view_when_vtk_exists(self):
        self._write_postprocess_manifest("sent_tension", vtk_frames=2)
        self._open_window()
        self._select_case("sent_tension")
        self.assertEqual(self._view_names(), ["Finite element mesh", "Damage", "Displacement", "Equivalent stress", "Force–displacement", "Result figures"])

    def test_legacy_results_open_without_reusing_unverified_mesh(self):
        self._write_postprocess_manifest("sent_tension", damage_frames=2)
        self._open_window()
        w = self.window
        w.show()
        self.assertFalse(w.run_button.isEnabled())
        self.assertTrue(w.stages.button(w.post_tab_index).isEnabled())
        w.stages.button(w.post_tab_index).click()
        self._set_postprocess_view("Damage")
        self.assertTrue(w.postprocess_label.has_image())
        w._sync_view_actions()
        self.assertFalse(w.annotations.isEnabled())
        state = w._current_state()
        state["frame_sources"] = {2: Path("result_SENT_onset_step0002.vtu")}
        self.assertEqual(w._frame_source(Path("snap_SENT_0002.png")), state["frame_sources"][2])
        self.assertIsNone(w._frame_source(Path("snap_SENT_0001.png")))
        self.assertIsNone(w._frame_source(Path("snap_SENS_0002.png")))

    def test_manifest_is_loaded_lazily_per_case(self):
        self._write_postprocess_manifest("sent_tension", vtk_frames=1)
        self._write_postprocess_manifest("sens_shear", vtk_frames=1)

        self._open_window()

        sent_state = self.window.case_states["sent_tension"]
        sens_state = self.window.case_states["sens_shear"]
        self.assertIsNotNone(sent_state["manifest"])
        self.assertTrue(sent_state["manifest_checked"])
        self.assertIsNone(sens_state["manifest"])
        self.assertFalse(sens_state["manifest_checked"])

        self._select_case("sens_shear")
        sens_state = self.window.case_states["sens_shear"]
        self.assertIsNotNone(sens_state["manifest"])
        self.assertTrue(sens_state["manifest_checked"])

    def _wait_for_mesh(self, condition):
        for _ in range(300):
            if condition():
                return
            QTest.qWait(15)
        self.fail(self.window.mesh_status_label.text())

    def test_mesh_status_streams_and_requires_completion(self):
        for worker in (
            gui_main.ProtocolJuliaWorker("sens_shear", "SENS", self.temp_path / "params.json", "mesh"),
            gui_main.BatchJuliaWorker("tpb_fatigue", self.temp_path / "tpb.jl", self.temp_path / "params.json", "mesh"),
        ):
            updates, result = [], []
            worker.status_update.connect(updates.append)
            worker.finished_state.connect(lambda *args: result.append(args))
            with mock.patch.object(gui_main.subprocess, "Popen") as launch:
                launch.return_value.stdout = io.StringIO(
                    "MESH GENERATING\nMESH GENERATED 62527\nMESH RENDERING\nINFO saving preview\n"
                )
                launch.return_value.wait.return_value = 0
                worker.run()
            self.assertIn("Generating mesh", updates[0])
            self.assertIn("62,527 elements", updates[1])
            self.assertIn("Rendering mesh", updates[-1])
            self.assertFalse(result[0][0])

    def test_cancel_mesh_restores_controls_and_preserves_previous_run(self):
        self._open_window()
        self.window.resize(1360, 820)
        self.window.show()
        real_popen = subprocess.Popen
        for case_id, field, msh, png, done in (
            ("sens_shear", "h_fine", "mesh_SENS.msh", "mesh_SENS.png", "DONE"),
            ("tpb_fatigue", "hf", "BeamWithNotchSymThreePtBending.msh", "mesh.png", "Mesh stage completed."),
        ):
            self._select_case(case_id)
            window = self.window
            preview = self.temp_path / "fixture.png"
            image = QImage(12, 12, QImage.Format_RGB32)
            image.fill(QColor("white"))
            self.assertTrue(image.save(str(preview)))

            def launch_preview(cmd, **kwargs):
                # Substitute a tiny Python process for Julia, including the render wait.
                return real_popen([sys.executable, "-u", "-c", script, cmd[-1]], **kwargs)

            with mock.patch.object(gui_main.subprocess, "Popen", side_effect=launch_preview), \
                    mock.patch.object(gui_main.QMessageBox, "exec_", return_value=0) as popup:
                complete = (
                    "import json, sys, pathlib, shutil\n"
                    "d = pathlib.Path(json.loads(pathlib.Path(sys.argv[1]).read_text())['output_dir'])\n"
                    f"(d / {msh!r}).write_text('fixture')\n"
                    f"shutil.copyfile({str(preview)!r}, d / {png!r})\n"
                    "print('MESH GENERATED 32')\nprint('MESH RENDERING')\n"
                    f"print({done!r})\n"
                )
                script = complete
                window.generate_mesh_button.click()
                self._wait_for_mesh(lambda: window.worker is None)
                self.assertEqual(window.mesh_status_label.text(), "Ready\n32 elements")
                self.assertTrue(window.cancel_mesh_button.isHidden())
                prior = window._current_state()["manifest_path"]
                self.assertTrue(prior.is_file())
                saved = gui_main.latest_manifest_path(case_id).read_bytes()

                script = "import time\nprint('MESH GENERATED 62527')\nprint('MESH RENDERING')\ntime.sleep(8)"
                if case_id == "tpb_fatigue" and os.name == "posix":
                    script = "import signal\nsignal.signal(signal.SIGTERM, signal.SIG_IGN)\n" + script
                window.generate_mesh_button.click()
                self._wait_for_mesh(lambda: "Rendering mesh" in window.mesh_status_label.text())
                process = window.worker._process
                self.assertTrue(window.cancel_mesh_button.isVisible())
                self.assertTrue(window.generate_mesh_button.isHidden())
                self.assertTrue(window.cancel_mesh_button.isEnabled())
                self.assertFalse(window.inputs[field].isEnabled())
                window.cancel_mesh_button.click()
                self._wait_for_mesh(lambda: window.worker is None)
                self.assertNotEqual(process.poll(), 0)
                self.assertIsNotNone(process.returncode)
                self.assertEqual(window.mesh_status_label.text(), "Mesh cancelled.")
                self.assertTrue(window.generate_mesh_button.isEnabled())
                self.assertTrue(window.inputs[field].isEnabled())
                self.assertFalse(window.cancel_mesh_button.isEnabled())
                self.assertEqual(window._current_state()["manifest_path"], prior)
                self.assertEqual(gui_main.latest_manifest_path(case_id).read_bytes(), saved)
                popup.assert_not_called()

                script = f"print({done!r})"
                window.generate_mesh_button.click()
                self._wait_for_mesh(lambda: window.worker is None)
                self.assertIn("Mesh failed", window.mesh_status_label.text())
                self.assertEqual(gui_main.latest_manifest_path(case_id).read_bytes(), saved)
                popup.assert_called_once()

                script = complete
                window.generate_mesh_button.click()
                self._wait_for_mesh(lambda: window.worker is None)
                self.assertEqual(window.mesh_status_label.text(), "Ready\n32 elements")
                self.assertTrue(window.cancel_mesh_button.isHidden())
                self.assertNotEqual(window._current_state()["manifest_path"], prior)
                self.assertTrue(prior.is_file())

    def test_julia_workers_keep_dependency_errors_and_tracebacks(self):
        raw = "ERROR: LoadError: ArgumentError: Package Gmsh [id] is required but does not seem to be installed:"
        for worker in (
            gui_main.ProtocolJuliaWorker("sens_shear", "SENS", self.temp_path / "params.json", "mesh"),
            gui_main.BatchJuliaWorker("tpb_fatigue", self.temp_path / "tpb.jl", self.temp_path / "params.json", "compute"),
        ):
            result = []
            worker.finished_state.connect(lambda *args: result.append(args))
            with mock.patch.object(gui_main.subprocess, "Popen") as launch:
                launch.return_value.stdout = io.StringIO(f"INFO Starting\n{raw}\nStacktrace:\n  [1] require\n")
                launch.return_value.wait.return_value = 1
                worker.run()
            self.assertFalse(result[0][0])
            self.assertIn("Gmsh", result[0][-1])
            hint, details = worker.diagnostics.report(result[0][-1])
            self.assertIn("Pkg.instantiate()", hint)
            self.assertIn(str(gui_main.REPO_ROOT), hint)
            self.assertIn(raw, details)
            self.assertIn("  [1] require", details)
            launch.assert_called_once()

    def test_julia_protocol_error_does_not_suggest_installing_packages(self):
        diagnostics = gui_main.JuliaDiagnostics()
        diagnostics.record("ERROR Invalid length scale")
        diagnostics.record("INFO Stacktrace:")
        self.assertEqual(diagnostics.summary(1), "Invalid length scale")
        self.assertFalse(diagnostics.report("Invalid length scale")[0])

    def test_julia_env_resolution_follows_active_conda_env(self):
        fake_prefix = self.temp_path / "envs" / "gui_envs"
        expected_project = fake_prefix / "share" / "julia" / "environments" / "gui_envs"
        expected_depot = fake_prefix / "share" / "julia"

        with mock.patch.object(gui_main, "repo_julia_project_dir", return_value=None), mock.patch.dict(
            os.environ,
            {
                "CONDA_PREFIX": str(fake_prefix),
                "CONDA_DEFAULT_ENV": "gui_envs",
            },
            clear=True,
        ):
            self.assertEqual(gui_main.resolved_julia_project(), str(expected_project))
            self.assertEqual(gui_main.resolved_julia_depot(), str(expected_depot))

    def test_julia_env_resolution_respects_explicit_env_vars(self):
        with mock.patch.object(gui_main, "repo_julia_project_dir", return_value=self.temp_path / "repo"), mock.patch.dict(
            os.environ,
            {
                "JULIA_PROJECT": "@custom_project",
                "JULIA_DEPOT_PATH": "/tmp/custom_depot:/tmp/fallback_depot",
                "CONDA_PREFIX": str(self.temp_path / "ignored"),
                "CONDA_DEFAULT_ENV": "ignored",
            },
            clear=True,
        ):
            self.assertEqual(gui_main.resolved_julia_project(), "@custom_project")
            self.assertEqual(gui_main.resolved_julia_depot(), "/tmp/custom_depot:/tmp/fallback_depot")

    def test_julia_env_resolution_prefers_repo_project_when_present(self):
        repo_dir = self.temp_path / "repo"
        with mock.patch.object(gui_main, "repo_julia_project_dir", return_value=repo_dir), mock.patch.dict(
            os.environ,
            {
                "CONDA_PREFIX": str(self.temp_path / "envs" / "gui_envs"),
                "CONDA_DEFAULT_ENV": "gui_envs",
            },
            clear=True,
        ):
            self.assertEqual(gui_main.resolved_julia_project(), str(repo_dir))

    def test_fatigue_case_exposes_curve_view(self):
        self._open_window()
        self._select_case("sent_elasto_plastic_fatigue")
        self.assertEqual(self._view_names(), ["Finite element mesh", "Damage", "Crack growth", "Result figures"])

    def test_scan_case_hides_curve_and_displacement_views(self):
        self._open_window()
        self._select_case("offset_double_notch_fatigue")
        self.assertEqual(self._view_names(), ["Finite element mesh", "Damage", "Study summary", "Compare curves", "Result figures"])

    def test_visual_export_view_is_enabled_for_newly_supported_cases(self):
        self._open_window()
        supported_cases = {
            "tpb_fatigue": ["Finite element mesh", "Damage", "Crack growth", "Result figures"],
            "double_notched_monotonic": ["Finite element mesh", "Damage", "Study summary", "Compare curves", "Result figures"],
            "ct_elasto_plastic_fatigue": ["Finite element mesh", "Damage", "Crack growth", "Result figures"],
        }
        for case_id, expected_views in supported_cases.items():
            self._select_case(case_id)
            self.assertEqual(self._view_names(), expected_views)

    def test_curve_view_loads_manifest_csv_history(self):
        case_id = "sent_elasto_plastic_fatigue"
        native_dir = self.temp_path / "native"
        native_dir.mkdir(parents=True, exist_ok=True)

        mesh_msh = native_dir / "mesh.msh"
        mesh_png = native_dir / "mesh.png"
        curve_csv = native_dir / "cycle_summary.csv"
        mesh_msh.write_text("mesh", encoding="utf-8")
        mesh_png.write_text("", encoding="utf-8")
        curve_csv.write_text("N,delta_a_mm\n1,0.05\n2,0.12\n3,0.18\n", encoding="utf-8")

        manifest = RunManifest(
            category_id=gui_main.CASE_DEFINITIONS[case_id].category_id,
            case_id=case_id,
            run_id="sent_elasto_plastic_fatigue_20260401_000000",
            status="completed",
            backend_mode="batch_script",
            curve_kind="crack_growth",
            run_profile="preview",
            source_script="",
            run_dir=str(self.runs_dir / case_id / "sent_elasto_plastic_fatigue_20260401_000000"),
            runtime_params_path="",
            native_output_dir=str(native_dir),
            mesh_paths=[str(mesh_msh), str(mesh_png)],
            curve_csv_paths=[str(curve_csv)],
        )
        write_manifest(self.manifest_dir / f"{case_id}_latest.json", manifest)

        self._open_window()
        self._select_case(case_id)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self._set_postprocess_view("Curve")

        line = self.window.postprocess_curve_canvas.axes.lines[0]
        self.assertEqual(list(line.get_xdata()), [1.0, 2.0, 3.0])
        self.assertEqual(list(line.get_ydata()), [0.05, 0.12, 0.18])
        self.assertEqual(self.window.history_combo.count(), 1)
        self.assertEqual(self.window.history_combo.itemData(0), str(curve_csv))
        self.assertIn("0.18 mm", self.window.result_metadata.text())
        self.assertEqual(str(curve_csv), self.window.postprocess_detail_label.toolTip())

    def test_curve_csv_columns_are_cached_in_gui(self):
        self._open_window()
        csv_path = self.temp_path / "curve_cache.csv"
        csv_path.write_text("u_mm,F_kN\n0.0,0.0\n0.1,2.0\n", encoding="utf-8")

        with mock.patch.object(gui_main, "read_csv_table_cached", wraps=gui_main.read_csv_table_cached) as cache_mock:
            first = self.window._cached_xy_columns(csv_path, "u_mm", "F_kN")
            second = self.window._cached_xy_columns(csv_path, "u_mm", "F_kN")

        self.assertEqual(first, second)
        self.assertEqual(cache_mock.call_count, 1)

    def test_mesh_preview_widget_supports_zoom_and_vertical_scroll(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setCurrentIndex(self.window.mesh_tab_index)
        self._flush_events()

        image_path = self.temp_path / "mesh_preview.png"
        image = QImage(320, 1400, QImage.Format_RGB32)
        image.fill(QColor("#ffffff"))
        self.assertTrue(image.save(str(image_path)))

        viewer = self.window.mesh_preview_label
        viewer.set_image(image_path, "Mesh preview")
        viewer.show_actual_size()
        self._flush_events()

        scrollbar = viewer.scroll_area.verticalScrollBar()
        self.assertGreater(scrollbar.maximum(), 0)

        start_value = scrollbar.value()
        viewer.scroll_down()
        self.app.processEvents()
        self.assertGreater(scrollbar.value(), start_value)

        viewer.scroll_up()
        self.app.processEvents()
        self.assertLessEqual(scrollbar.value(), start_value)

    def test_mesh_preview_ctrl_wheel_works_when_cursor_is_on_image_label(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setCurrentIndex(self.window.mesh_tab_index)
        self._flush_events()

        image_path = self.temp_path / "mesh_preview_ctrl_zoom.png"
        image = QImage(640, 960, QImage.Format_RGB32)
        image.fill(QColor("#dce8f5"))
        self.assertTrue(image.save(str(image_path)))

        viewer = self.window.mesh_preview_label
        viewer.set_image(image_path, "Mesh preview")
        viewer.show_actual_size()
        self._flush_events()

        start_scale = viewer._current_scale_factor()
        wheel_event = QWheelEvent(
            QPointF(100, 100),
            QPointF(100, 100),
            QPoint(0, 0),
            QPoint(0, 120),
            Qt.NoButton,
            Qt.ControlModifier,
            Qt.NoScrollPhase,
            False,
        )
        QApplication.sendEvent(viewer.image_label, wheel_event)
        self.app.processEvents()

        self.assertGreater(viewer._current_scale_factor(), start_scale)

    def test_mesh_preview_widget_is_not_wrapped_by_opacity_animation(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setCurrentIndex(self.window.mesh_tab_index)
        self._flush_events()

        image_path = self.temp_path / "mesh_preview_effect.png"
        image = QImage(640, 960, QImage.Format_RGB32)
        image.fill(QColor("#2f6fb2"))
        self.assertTrue(image.save(str(image_path)))

        viewer = self.window.mesh_preview_label
        with mock.patch.object(self.window, "_animations_enabled", return_value=True):
            viewer.set_image(image_path, "Mesh preview")
            self._flush_events()

        self.assertFalse(isinstance(viewer.graphicsEffect(), QGraphicsOpacityEffect))
        self.assertIsNotNone(viewer.image_label.pixmap())
        viewer.zoom_in()
        self.app.processEvents()
        self.assertIsNotNone(viewer.image_label.pixmap())

    def test_mesh_preview_widget_reuses_scaled_pixmap_cache(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setCurrentIndex(self.window.mesh_tab_index)
        self._flush_events()

        image_path = self.temp_path / "mesh_preview_cache.png"
        image = QImage(640, 960, QImage.Format_RGB32)
        image.fill(QColor("#bcd0e6"))
        self.assertTrue(image.save(str(image_path)))

        viewer = self.window.mesh_preview_label
        viewer.set_image(image_path, "Mesh preview")
        viewer.show_actual_size()
        self._flush_events()

        cache_size = len(viewer._scaled_pixmap_cache)
        viewer._render_pixmap()
        self._flush_events()

        self.assertGreater(cache_size, 0)
        self.assertEqual(len(viewer._scaled_pixmap_cache), cache_size)

    def test_postprocess_stack_does_not_use_opacity_animation_on_view_change(self):
        case_id = "sent_tension"
        self._write_postprocess_manifest(case_id)

        self._open_window()
        self._select_case(case_id)
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self._flush_events()

        with mock.patch.object(self.window, "_animations_enabled", return_value=True):
            self._set_postprocess_view("Curve")

        self.assertFalse(isinstance(self.window.postprocess_stack.graphicsEffect(), QGraphicsOpacityEffect))
        self.assertIs(self.window.postprocess_stack.currentWidget(), self.window.postprocess_curve_canvas)

    def test_postprocess_fits_initially_and_accepts_ctrl_wheel(self):
        self._write_postprocess_manifest("sent_tension")
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self._set_postprocess_view("Damage")
        self._flush_events()

        viewer = self.window.postprocess_label
        self.assertTrue(viewer.has_image())
        self._flush_events()
        self.assertTrue(viewer._fit_to_view)
        self.assertTrue(self.window.post_zoom.isVisible())
        self.assertFalse(viewer.scroll_area.horizontalScrollBar().isVisible())
        self.assertFalse(viewer.scroll_area.verticalScrollBar().isVisible())

        start_scale = viewer._current_scale_factor()
        wheel_event = QWheelEvent(
            QPointF(100, 100),
            QPointF(100, 100),
            QPoint(0, 0),
            QPoint(0, 120),
            Qt.NoButton,
            Qt.ControlModifier,
            Qt.NoScrollPhase,
            False,
        )
        QApplication.sendEvent(viewer.scroll_area.viewport(), wheel_event)
        self._flush_events()

        self.assertGreater(viewer._current_scale_factor(), start_scale)
        viewer.fit_to_view()
        self._flush_events()
        self.assertEqual(viewer._current_scale_factor(), start_scale)

    def test_postprocess_keyboard_zoom_fit_and_actual_size(self):
        self._write_postprocess_manifest("sent_tension")
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self._set_postprocess_view("Damage")
        self._flush_events()

        viewer = self.window.postprocess_label
        self.assertTrue(viewer.has_image())
        viewer.setFocus()
        self._flush_events()

        fit_scale = viewer._current_scale_factor()
        QTest.keyClick(viewer, Qt.Key_Equal, Qt.ControlModifier)
        self._flush_events()
        self.assertGreater(viewer._current_scale_factor(), fit_scale)

        QTest.keyClick(viewer, Qt.Key_0, Qt.ControlModifier)
        self._flush_events()
        self.assertEqual(viewer._current_scale_factor(), fit_scale)

        QTest.keyClick(viewer, Qt.Key_1, Qt.ControlModifier)
        self._flush_events()
        self.assertEqual(viewer._current_scale_factor(), 1.0)

    def test_postprocess_damage_timeline_slider_tracks_history_frames(self):
        self._write_postprocess_manifest("sent_tension", damage_frames=3)
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self._set_postprocess_view("Damage")
        self._flush_events()

        self.assertTrue(self.window.postprocess_timeline_stack.isVisible())
        self.assertEqual(self.window.postprocess_timeline_slider.maximum(), 3)
        self.assertIn("Frame 4/4", self.window.postprocess_timeline_value_label.text())

        self.window.postprocess_timeline_slider.setValue(1)
        self._flush_events()

        self.assertEqual(self.window.history_combo.currentIndex(), 1)
        self.assertTrue(str(self.window.history_combo.currentData()).endswith("snap_SENT_0002.png"))
        self.assertIn("snap_SENT_0002.png", self.window.postprocess_detail_label.toolTip())
        self.assertEqual(self.window.history_combo.currentText(), "Damage at step 2")

    def test_postprocess_von_mises_timeline_slider_tracks_generated_frames(self):
        self._write_postprocess_manifest("sent_tension", vtk_frames=3)
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)

        vm_paths = []
        for frame_index in range(1, 4):
            image_path = self.temp_path / f"von_mises_{frame_index:04d}.png"
            image = QImage(640, 480, QImage.Format_RGB32)
            image.fill(QColor("#f7e2cc"))
            self.assertTrue(image.save(str(image_path)))
            vm_paths.append(image_path)

        with mock.patch.object(self.window, "_ensure_von_mises_history", return_value=vm_paths):
            self._set_postprocess_view("Von Mises")
            self._flush_events()

            self.assertTrue(self.window.postprocess_timeline_stack.isVisible())
            self.assertEqual(self.window.postprocess_timeline_slider.maximum(), 2)
            self.assertIn("Frame 3/3", self.window.postprocess_timeline_value_label.text())

            self.window.postprocess_timeline_slider.setValue(1)
            self._flush_events()

            self.assertEqual(self.window.history_combo.currentIndex(), 1)
            self.assertTrue(str(self.window.history_combo.currentData()).endswith("von_mises_0002.png"))
            self.assertIn("von_mises_0002.png", self.window.postprocess_detail_label.toolTip())
            self.assertEqual(self.window.history_combo.currentText(), "Equivalent stress at step 2")

    def test_mesh_view_does_not_show_postprocess_timeline(self):
        self._write_postprocess_manifest("sent_tension")
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self._set_postprocess_view("Mesh")
        self._flush_events()

        self.assertFalse(self.window.postprocess_timeline_stack.isVisible())

    def test_postprocess_fits_compact_window_without_page_scrolling(self):
        self._open_window()
        self.window.resize(760, 680)
        self.window.show()
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        self.app.processEvents()

        self.assertLessEqual(self.window.postprocess_stack.height(), self.window.tabs.height())
        self.assertEqual(self.window.postprocess_label.scroll_area.verticalScrollBar().maximum(), 0)
        self.assertTrue(self.window.export_results_button.isVisible())

    def test_visual_export_view_shows_complete_image_without_vtk_metadata(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()

        case_id = "sent_tension"
        export_path = self.temp_path / "sent_visual_export.png"
        image = QImage(1600, 900, QImage.Format_RGB32)
        image.fill(QColor("#f0f4f8"))
        self.assertTrue(image.save(str(export_path)))

        vtk_path = self.temp_path / "latest_result.vtu"
        vtk_path.write_text("vtk", encoding="utf-8")

        state = self.window.case_states[case_id]
        state["latest_vtk_path"] = str(vtk_path)
        state["visual_export_paths"] = {"field_panel": str(export_path)}
        state["history_selection"]["Visual Export"] = str(export_path)

        self._select_case(case_id)
        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)

        self._set_postprocess_view("Damage")
        self._flush_events()
        self.assertTrue(self.window.vtk_label.isVisible())

        self._set_postprocess_view("Visual Export")
        self._flush_events()

        viewer = self.window.postprocess_label
        self.assertTrue(viewer.has_image())
        self.assertTrue(viewer._fit_to_view)
        self.assertLessEqual(viewer.image_label.height(), viewer.scroll_area.viewport().height())
        self.assertLessEqual(viewer.image_label.width(), viewer.scroll_area.viewport().width())
        self.assertFalse(self.window.vtk_label.isVisible())
        self.assertEqual(self.window.postprocess_detail_label.text(), "Field comparison")
        self.assertIn(export_path.name, self.window.postprocess_detail_label.toolTip())
        self.assertFalse(self.window.postprocess_timeline_stack.isVisible())

    def test_protocol_visual_export_adds_displacement_panel(self):
        native_dir = self.temp_path / "sent_native"
        output_dir = self.temp_path / "visual_out"
        mesh_path = native_dir / "mesh_SENT.msh"
        curve_path = native_dir / "F_u_curve_SENT.csv"
        onset_path = native_dir / "result_onset_step0001.vtu"
        drop_path = native_dir / "result_drop_step0002.vtu"
        final_path = native_dir / "result_final_step0003.vtu"
        native_dir.mkdir(parents=True, exist_ok=True)
        mesh_path.write_text("mesh", encoding="utf-8")
        curve_path.write_text("step,u_mm,F_kN\n1,0.0,0.0\n", encoding="utf-8")
        onset_path.write_text("vtk", encoding="utf-8")
        drop_path.write_text("vtk", encoding="utf-8")
        final_path.write_text("vtk", encoding="utf-8")

        captured = {}

        def fake_export_protocol_panel(output_path, **kwargs):
            captured["row_specs"] = kwargs["row_specs"]
            captured["frames"] = len(kwargs["snaps"])
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text("panel", encoding="utf-8")
            return output_path

        with mock.patch.object(gui_case_exporters, "_load_runtime_params", return_value={}), mock.patch.object(
            gui_case_exporters,
            "_first_existing",
            side_effect=[mesh_path, curve_path, onset_path, final_path],
        ), mock.patch.object(gui_case_exporters, "_sorted_matches", return_value=[drop_path]), mock.patch.object(
            gui_case_exporters, "read_mesh_cached", return_value=mock.Mock(point_data={"uh": None}, cell_data={})
        ), mock.patch.object(
            gui_case_exporters,
            "_triangulation",
            return_value=(None, None, "tri"),
        ), mock.patch.object(
            gui_case_exporters,
            "_scalar_field",
            return_value=[0.0, 0.5, 1.0],
        ), mock.patch.object(
            gui_case_exporters,
            "_vector_field",
            return_value=gui_case_exporters.np.array([[0.0, 0.0], [0.01, 0.02], [0.02, 0.03]]),
        ), mock.patch.object(
            gui_case_exporters,
            "_compute_protocol_von_mises",
            return_value=gui_case_exporters.np.array([10.0, 20.0, 30.0]),
        ), mock.patch.object(
            gui_case_exporters,
            "_rounded_percentile_max",
            side_effect=[0.05, 40.0],
        ), mock.patch.object(
            gui_case_exporters,
            "_export_protocol_panel",
            side_effect=fake_export_protocol_panel,
        ), mock.patch.object(
            gui_case_exporters,
            "_export_geometry_gallery",
            return_value=output_dir / "sent_mesh_overview.png",
        ), mock.patch.object(
            gui_case_exporters,
            "_protocol_curve_points",
            return_value=([0.0, 1.0], [0.0, 2.0], []),
        ), mock.patch.object(
            gui_case_exporters,
            "_export_line_chart",
            return_value=output_dir / "sent_force_curve.png",
        ):
            outputs = gui_case_exporters.export_sent_panels(native_dir, output_dir)

        self.assertEqual(captured["frames"], 3)
        self.assertEqual([spec[0] for spec in captured["row_specs"]], ["d", "umag", "svm"])
        self.assertTrue(outputs["field_panel"].endswith("sent_field_panel.png"))

    def test_empty_compute_has_no_axes_and_reuses_mesh_inspector_width(self):
        self._open_window()
        w = self.window
        w._current_state()["mesh_ready"] = True
        w._apply_case_state_to_ui()
        w.resize(1120, 720)
        w.show()
        self._flush_events()
        self.assertTrue(w.cancel_mesh_button.isHidden())
        width = w.inspector.width()
        w.stages.button(w.compute_tab_index).click()
        self._flush_events()
        self.assertEqual(w.tabs.currentIndex(), w.compute_tab_index)
        self.assertEqual(w.inspector.width(), width)
        self.assertFalse(w.curve_canvas.axes.get_visible())
        self.assertFalse(w.compute_curve_card.isVisible())
        self.assertFalse(w.field_bar.isVisible())
        self.assertTrue(w.compute_mesh.isVisible())
        self.assertIsNotNone(w.compute_mesh.image_label.drawing)
        self.assertTrue(w.run_button.isVisible())
        self.assertFalse(w.stop_button.isVisible())
        self.assertFalse(w.compute_left_scroll.isAncestorOf(w.run_button))
        self.assertFalse(w.log_box.isVisible())
        w.log_toggle.click()
        self.assertTrue(w.log_box.isVisible())
        w.stages.button(w.post_tab_index).click()
        self.assertTrue(w.inspector.isVisible())
        self.assertEqual(w.inspector.width(), width)
        self.assertTrue(w.export_results_button.isVisible())
        self.assertFalse(w.navigator.itemsExpandable())
        self.assertTrue(all(w.navigator.topLevelItem(i).isExpanded() for i in range(4)))

    def test_advanced_keyboard_keeps_values_and_hides_inapplicable_rows(self):
        self._open_window()
        w = self.window
        w.show()
        w.tabs.setTabEnabled(w.compute_tab_index, True)
        w.tabs.setCurrentIndex(w.compute_tab_index)
        self._flush_events()
        button = w.compute_inspector.findChildren(gui_main.DisclosureButton)[0]
        self.assertEqual(button.text(), "Advanced")
        original = w.inputs["eta_k"].text()
        self.assertFalse(w.inputs["eta_k"].isVisible())
        QTest.keyClick(button, Qt.Key_Space)
        self.assertTrue(w.inputs["eta_k"].isVisible())
        QTest.keyClick(button, Qt.Key_Left)
        self.assertFalse(w.inputs["eta_k"].isVisible())
        self.assertEqual(w.inputs["eta_k"].text(), original)
        self._select_case("tpb_fatigue")
        self.assertFalse(w.inputs["W"].isVisible())
        self.assertTrue(w.inputs["hfc"].isVisible())
        self.assertEqual(w.field_bindings["Gc"][1].text(), "kN/mm")
        self._select_case("sens_shear")
        self.assertEqual(w.field_bindings["Gc"][1].text(), "N/mm")

    def test_live_curve_card_can_collapse_and_restore(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.app.processEvents()

        self.assertFalse(self.window._compute_curve_collapsed)
        self.assertFalse(self.window.curve_surface.isHidden())
        self.assertTrue(self.window.curve_toggle_button.isChecked())
        self.assertTrue(self.window.keep_cache_action.isChecked())
        self.assertEqual(self.window.keep_cache_action.text(), "Restore previous results")
        self.assertEqual(self.window.more_button.accessibleName(), "Settings")
        self.assertIn(self.window.keep_cache_action, self.window.more_button.menu().actions())

    def test_disabling_restore_never_deletes_runs(self):
        run_dir = self.runs_dir / "sent_tension" / "sent_tension_20260402_000000"
        run_dir.mkdir(parents=True, exist_ok=True)
        payload_path = run_dir / "snap_SENT_0001.png"
        payload_path.write_text("cached", encoding="utf-8")

        self._open_window()
        self.window.close()
        self.app.processEvents()
        self.window = None

        self.assertTrue(payload_path.exists())
        self.assertFalse(self.cache_pref_path.exists())
        self._open_window()
        self.window.keep_cache_action.trigger()
        self.assertFalse(gui_main.load_transient_cache_preference())
        self.window.close()
        self.app.processEvents()
        self.window = None
        self.assertEqual(payload_path.read_text(), "cached")

    def test_keep_temp_cache_menu_action_preserves_results_across_reopen(self):
        gui_main.write_transient_cache_preference(False)
        run_dir = self.runs_dir / "sent_tension" / "sent_tension_20260402_000000"
        run_dir.mkdir(parents=True, exist_ok=True)
        payload_path = run_dir / "snap_SENT_0001.png"
        payload_path.write_text("cached", encoding="utf-8")

        self._open_window()
        self.window.show()
        self._flush_events()
        self.window.keep_cache_action.trigger()
        self._flush_events()

        self.assertTrue(self.window.keep_transient_results)
        self.assertTrue(gui_main.load_transient_cache_preference())
        self.assertTrue(self.window.keep_cache_action.isChecked())
        self.assertEqual(self.window.keep_cache_action.text(), "Restore previous results")
        self.assertEqual(self.window.more_button.accessibleName(), "Settings")

        self.window.close()
        self.app.processEvents()
        self.window = None

        self.assertTrue(run_dir.exists())
        self.assertTrue(payload_path.exists())

        self._open_window()
        self.assertTrue(self.window.keep_transient_results)
        self.assertTrue(self.window.keep_cache_action.isChecked())
        self.assertEqual(self.window.keep_cache_action.text(), "Restore previous results")

    def test_compute_switches_between_damage_and_stress(self):
        self._open_window()
        self.window.resize(1280, 900)
        self.window.show()
        self.window._current_state()["mesh_ready"] = True
        self.window._apply_case_state_to_ui()
        self.window.stages.button(self.window.compute_tab_index).click()
        self.app.processEvents()

        damage_path = self.temp_path / "snap_SENT_0001.png"
        von_mises_path = self.temp_path / "von_mises_SENT_0001.png"
        damage_image = QImage(320, 240, QImage.Format_RGB32)
        damage_image.fill(QColor("#dce8f5"))
        von_mises_image = QImage(320, 240, QImage.Format_RGB32)
        von_mises_image.fill(QColor("#ffffff"))
        self.assertTrue(damage_image.save(str(damage_path)))
        self.assertTrue(von_mises_image.save(str(von_mises_path)))

        self.window.current_case = "sent_tension"
        self.window.active_case_id = "sent_tension"
        self.window.active_run_mode = "compute"
        self.window.update_snapshot(str(damage_path))
        self.window.update_von_mises_path(str(von_mises_path))
        self.window.update_step(0.01, 0.015, 0.1, 1)
        self.window._flush_live_curve_refresh()
        self.app.processEvents()

        viewer = self.window.compute_mesh
        self.assertTrue(self.window.field_bar.isVisible())
        self.assertEqual(viewer._image_version[0], damage_path)
        self.assertFalse(viewer.image_label.pixmap().isNull())
        self.window.field_selector.button(1).click()
        self._flush_events()
        self.assertEqual(viewer._image_version[0], von_mises_path)
        self.assertFalse(viewer.image_label.pixmap().isNull())
        self.assertFalse(viewer.scroll_area.horizontalScrollBar().isVisible())
        self.assertFalse(viewer.scroll_area.verticalScrollBar().isVisible())
        self.window.field_selector.button(0).click()
        self.assertEqual(viewer._image_version[0], damage_path)

        self.window.curve_toggle_button.click()
        self.app.processEvents()
        self.assertTrue(self.window._compute_curve_collapsed)
        self.assertTrue(self.window.curve_surface.isHidden())
        self.assertFalse(self.window.curve_toggle_button.isChecked())

        self.window.curve_toggle_button.click()
        self.app.processEvents()
        self.assertFalse(self.window._compute_curve_collapsed)
        self.assertFalse(self.window.curve_surface.isHidden())
        self.assertTrue(self.window.curve_toggle_button.isChecked())

    def test_build_manifest_after_run_skips_synchronous_visual_export(self):
        self._open_window()
        case = gui_main.CASE_DEFINITIONS["sent_tension"]
        run_id = "sent_tension_20260403_000000"
        run_dir = self.runs_dir / case.case_id / run_id
        run_dir.mkdir(parents=True, exist_ok=True)
        runtime_params_path = run_dir / "runtime_params.json"
        runtime_params_path.write_text("{}", encoding="utf-8")
        native_dir = run_dir / "native"
        native_dir.mkdir(parents=True, exist_ok=True)

        manifest = RunManifest(
            category_id=case.category_id,
            case_id=case.case_id,
            run_id=run_id,
            status="completed",
            backend_mode=case.backend_mode,
            curve_kind=case.curve_kind,
            run_profile="preview",
            source_script="",
            run_dir=str(run_dir),
            runtime_params_path=str(runtime_params_path),
            native_output_dir=str(native_dir),
            vtk_paths=[str(native_dir / "result_SENT_final.vtu")],
        )
        self.window.active_run_profile = "preview"
        self.window.active_run_id = run_id
        self.window.active_run_dir = run_dir
        self.window.runtime_params_path = runtime_params_path

        with mock.patch.object(self.window, "_build_manifest_from_disk", return_value=manifest), mock.patch.object(
            gui_main,
            "export_visuals",
            side_effect=AssertionError("visual export should not run in _build_manifest_after_run"),
        ):
            manifest_path, built_manifest = self.window._build_manifest_after_run(case)

        self.assertEqual(manifest_path, run_dir / "manifest.json")
        self.assertEqual(built_manifest.run_id, run_id)
        self.assertTrue(manifest_path.exists())

    def test_visual_export_finished_updates_state_and_latest_manifest(self):
        case_id = "sent_tension"
        run_id = "sent_tension_20260403_010203"
        native_dir = self.temp_path / "native"
        native_dir.mkdir(parents=True, exist_ok=True)
        run_dir = self.runs_dir / case_id / run_id
        run_dir.mkdir(parents=True, exist_ok=True)
        archived_manifest_path = run_dir / "manifest.json"
        latest_path = self.manifest_dir / f"{case_id}_latest.json"
        manifest = RunManifest(
            category_id=gui_main.CASE_DEFINITIONS[case_id].category_id,
            case_id=case_id,
            run_id=run_id,
            status="completed",
            backend_mode="protocol_julia",
            curve_kind="force_displacement",
            run_profile="preview",
            source_script="",
            run_dir=str(run_dir),
            runtime_params_path="",
            native_output_dir=str(native_dir),
            vtk_paths=[str(native_dir / "result_SENT_final.vtu")],
        )
        write_manifest(archived_manifest_path, manifest)
        write_manifest(latest_path, manifest)

        self._open_window()
        self.window._apply_manifest_to_state(case_id, archived_manifest_path, manifest)

        export_path = self.temp_path / "sent_field_panel.png"
        image = QImage(1200, 800, QImage.Format_RGB32)
        image.fill(QColor("#eef3f8"))
        self.assertTrue(image.save(str(export_path)))

        self.window.on_visual_export_finished(
            case_id,
            run_id,
            str(archived_manifest_path),
            {"field_panel": str(export_path)},
            "",
        )

        self.assertEqual(self.window.case_states[case_id]["visual_export_paths"], {"field_panel": str(export_path)})
        latest_manifest = load_manifest(latest_path)
        self.assertEqual(latest_manifest.exported_visual_paths, {"field_panel": str(export_path)})

    def test_timeline_reuses_history_and_keeps_manual_view(self):
        self._write_postprocess_manifest("sent_tension", damage_frames=4)
        self._open_window()
        w = self.window
        w.resize(1120, 720)
        w.show()
        w.tabs.setTabEnabled(w.post_tab_index, True)
        w.tabs.setCurrentIndex(w.post_tab_index)
        self._set_postprocess_view("Damage")
        self._flush_events()
        viewer = w.postprocess_label
        viewer._set_manual_scale(3.0)
        self._flush_events()
        bar = viewer.scroll_area.horizontalScrollBar()
        bar.setValue(211)
        slider = w.postprocess_timeline_slider
        with mock.patch.object(w, "_history_paths_for_case", wraps=w._history_paths_for_case) as lookup:
            slider.setSliderDown(True)
            slider.setValue(0)
            slider.setValue(2)
            slider.setValue(1)
            slider.setSliderDown(False)
            self._flush_events()
            self.assertEqual(lookup.call_count, 0)
            self.assertEqual(viewer._image_version[0], Path(w.history_combo.itemData(1)))
            self.assertEqual(viewer._current_scale_factor(), 3.0)
            self.assertEqual(bar.value(), 211)
            self.assertIn("Frame 2/5", w.postprocess_timeline_value_label.text())
            Path(w.history_combo.itemData(2)).unlink()
            slider.setValue(2)
            self.assertEqual(lookup.call_count, 1)
            self.assertEqual(w.history_combo.count(), 4)
            self.assertEqual(slider.value(), w.history_combo.currentIndex())

    def test_hidden_updates_and_log_are_coalesced(self):
        self._open_window()
        w = self.window
        w.show()
        w.active_case_id = w.current_case
        w.active_run_mode = "compute"
        w.tabs.setTabEnabled(w.compute_tab_index, True)
        with mock.patch.object(w.curve_canvas, "update_curve") as draw, mock.patch.object(
            w, "_render_postprocess_view"
        ) as render:
            for i in range(520):
                w.update_step(i, i * 0.5, 0.0, i)
                w.append_log(f"line {i}")
            w._flush_live_curve_refresh()
            w.refresh_postprocess_view(True)
            self.assertFalse(draw.called or render.called)
            self.assertFalse(w.log_box.toPlainText())
            w.tabs.setCurrentIndex(w.compute_tab_index)
            self.assertEqual(draw.call_count, 1)
            self.assertEqual(len(draw.call_args.args[0]), 520)
            w.log_toggle.click()
            self.assertEqual(w.log_box.toPlainText().splitlines(), [f"line {i}" for i in range(20, 520)])
            w.log_box.verticalScrollBar().setValue(100)
            w.append_log("line 520")
            w._flush_log()
            self.assertEqual(w.log_box.verticalScrollBar().value(), 99)
            w.curve_toggle_button.click()
            w.update_step(520, 260.0, 0.0, 520)
            w._flush_live_curve_refresh()
            self.assertEqual(draw.call_count, 1)
            w.curve_toggle_button.click()
            self.assertEqual(draw.call_count, 2)
            self.assertEqual(len(draw.call_args.args[0]), 521)

    def test_progress_reuses_one_animation_and_finishes_immediately(self):
        self._open_window()
        w = self.window
        w.show()
        w.tabs.setTabEnabled(w.compute_tab_index, True)
        w.tabs.setCurrentIndex(w.compute_tab_index)
        with mock.patch.object(w, "_animations_enabled", return_value=True):
            for i in range(10000):
                w._set_progress_value(i % 101, animate=True)
            w._set_progress_value(100, animate=True)
        self.assertEqual(w.progress_bar.value(), 100)
        animations = [a for a in w.findChildren(QPropertyAnimation) if a.targetObject() is w.progress_bar]
        self.assertEqual(animations, [w._progress_animation])

    def test_bundle_save_preserves_existing_target_and_skips_partial_files(self):
        self._write_postprocess_manifest("sent_tension")
        manifest_file = self.manifest_dir / "sent_tension_latest.json"
        manifest = load_manifest(manifest_file)
        source = Path(manifest.run_dir)
        source.mkdir(parents=True, exist_ok=True)
        (source / "values.csv").write_bytes(b"original")
        target = self.temp_path / "target"
        existing = target / source.name
        existing.mkdir(parents=True)
        (existing / "values.csv").write_bytes(b"keep")
        saver = gui_main.SaveResultsWorker(manifest, target)
        saver.run()
        self.assertFalse(saver.error)
        self.assertEqual((existing / "values.csv").read_bytes(), b"keep")
        self.assertEqual((saver.destination / "values.csv").read_bytes(), b"original")
        cancelled = gui_main.SaveResultsWorker(manifest, target)
        with mock.patch.object(cancelled, "_copy", side_effect=InterruptedError):
            cancelled.run()
        self.assertTrue(cancelled.cancelled)
        self.assertIsNone(cancelled.destination)
        self.assertEqual(set(target.iterdir()), {existing, saver.destination})

    def test_live_curve_refresh_is_throttled(self):
        self._open_window()
        self.window.current_case = "sent_tension"
        self.window.active_case_id = "sent_tension"
        self.window.active_run_mode = "compute"
        self.window.tabs.setTabEnabled(self.window.compute_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.compute_tab_index)

        with mock.patch.object(self.window.curve_canvas, "update_curve") as update_curve_mock:
            self.window.update_step(0.1, 1.0, 0.2, 1)
            self.window.update_step(0.2, 1.1, 0.3, 2)
            self.window.update_step(0.3, 1.2, 0.4, 3)

            self.assertEqual(update_curve_mock.call_count, 0)
            QTest.qWait(gui_main.LIVE_CURVE_REFRESH_INTERVAL_MS + 40)
            self._flush_events()

        self.assertEqual(update_curve_mock.call_count, 1)

    def test_postprocess_refresh_is_debounced(self):
        self._write_postprocess_manifest("sent_tension")
        self._open_window()
        self._select_case("sent_tension")

        self.window.tabs.setTabEnabled(self.window.post_tab_index, True)
        self.window.tabs.setCurrentIndex(self.window.post_tab_index)
        with mock.patch.object(self.window, "_render_postprocess_view") as render_mock:
            self.window.refresh_postprocess_view(prefer_latest=True, debounce=True)
            self.window.refresh_postprocess_view(prefer_latest=True, debounce=True)
            self.window.refresh_postprocess_view(prefer_latest=True, debounce=True)

            self.assertEqual(render_mock.call_count, 0)
            QTest.qWait(gui_main.POSTPROCESS_REFRESH_DEBOUNCE_MS + 30)
            self._flush_events()

        self.assertEqual(render_mock.call_count, 1)


if __name__ == "__main__":
    unittest.main()
