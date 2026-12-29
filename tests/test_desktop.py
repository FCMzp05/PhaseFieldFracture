import hashlib
import io
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from gui import desktop


class DesktopTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name) / "试件 data"
        self.home.mkdir()
        env = mock.patch.dict(os.environ, {"PFF_HOME": str(self.home), "PFF_MANAGED": "1"}, clear=True)
        env.start()
        self.addCleanup(env.stop)

    def test_launcher_retries_setup_and_reuses_the_private_environment(self):
        prefix = self.home / "gui-312"
        prefix.mkdir()
        stamp = prefix / ".requirements"
        self.assertEqual(desktop.REQUIREMENTS, desktop.ROOT / "gui/requirements.txt")
        with mock.patch.object(sys, "prefix", str(prefix)), mock.patch.object(desktop.sys, "version_info", (3, 12)), \
                mock.patch.object(desktop.subprocess, "run") as run, \
                mock.patch.object(desktop.subprocess, "call", return_value=0) as launch:
            os.environ["DISPLAY"] = ":0"
            run.side_effect = subprocess.CalledProcessError(1, ["pip"])
            with self.assertRaises(subprocess.CalledProcessError):
                desktop.launch()
            launch.assert_not_called()
            self.assertFalse(stamp.exists())
            run.side_effect = None
            self.assertEqual(desktop.launch(), 0)
            self.assertIn(str(desktop.REQUIREMENTS), run.call_args_list[1].args[0])
            self.assertEqual(launch.call_args.kwargs["cwd"], desktop.ROOT)
            self.assertEqual(launch.call_args.kwargs["env"]["PFF_MANAGED"], "1")
            signature = hashlib.sha256(desktop.REQUIREMENTS.read_bytes()).hexdigest()
            self.assertEqual(stamp.read_text(), signature)
            run.reset_mock()
            self.assertEqual(desktop.launch(), 0)
            run.assert_not_called()
            self.assertEqual(launch.call_count, 2)
            stamp.write_text("old", encoding="ascii")
            run.side_effect = [None, subprocess.CalledProcessError(1, ["pip", "check"])]
            with self.assertRaises(subprocess.CalledProcessError):
                desktop.launch()
            self.assertFalse(stamp.exists())
            self.assertEqual(launch.call_count, 2)
            run.side_effect = None
            self.assertEqual(desktop.launch(), 0)
            self.assertEqual(stamp.read_text(), signature)
            self.assertEqual(launch.call_count, 3)

    def test_never_install_into_the_system_python(self):
        with mock.patch.object(sys, "prefix", sys.base_prefix), mock.patch.object(subprocess, "run") as run:
            with self.assertRaises(RuntimeError):
                desktop.launch()
            run.assert_not_called()

    def test_solver_project_tracks_dependency_changes_not_version_bumps(self):
        project = self.home / "Project.toml"
        with mock.patch.object(desktop, "PROJECT", project):
            project.write_text('version = "1.0.0"\n[compat]\njulia = "1.12"\n')
            previous = desktop.solver_paths()
            project.write_text('version = "2.0.0"\n[compat]\njulia = "1.12"\n')
            self.assertEqual(desktop.solver_paths(), previous)
            project.write_text('version = "2.0.0"\n[compat]\njulia = "1.13"\n')
            self.assertNotEqual(desktop.solver_paths()[0], previous[0])

    def test_julia_setup_only_publishes_checked_private_project(self):
        executable = self.home / desktop.JULIA_BIN
        executable.touch()
        os.environ["PFF_JULIA"] = str(executable)
        private, project, depot = desktop.solver_paths()
        with mock.patch.object(desktop, "compatible", return_value=True), \
                mock.patch.object(subprocess, "run") as run, mock.patch.object(desktop, "download_julia") as get:
            run.side_effect = [None, subprocess.CalledProcessError(1, ["missing"])]
            with self.assertRaises(subprocess.CalledProcessError):
                desktop.setup_solver()
            self.assertIsNone(desktop.solver_settings())
            run.side_effect = None
            (private / "Manifest.toml").touch()
            desktop.setup_solver()
            get.assert_not_called()
            self.assertEqual((private / "Project.toml").read_bytes(), desktop.PROJECT.read_bytes())
            self.assertNotEqual(private, desktop.ROOT)
            args = run.call_args_list[-2]
            self.assertEqual(args.args[0][0], str(executable))
            self.assertIn(f"--project={project}", args.args[0])
            self.assertIn("Pkg.instantiate", args.args[0][-1])
            self.assertIn("GridapGmsh", run.call_args.args[0])
            self.assertEqual(args.kwargs["env"]["JULIA_NUM_PRECOMPILE_TASKS"], "1")
            self.assertEqual(args.kwargs["env"]["JULIA_PKG_PRECOMPILE_AUTO"], "0")
            self.assertEqual(desktop.solver_settings()["depot"], depot)
            os.environ["JULIA_DEPOT_PATH"] = "other"
            self.assertIsNone(desktop.solver_settings())

    def test_explicit_project_is_only_checked(self):
        executable = self.home / desktop.JULIA_BIN
        executable.touch()
        os.environ.update(PFF_JULIA=str(executable), JULIA_PROJECT="@.", JULIA_DEPOT_PATH="explicit")
        with mock.patch.object(desktop, "compatible", return_value=True), mock.patch.object(subprocess, "run") as run:
            desktop.setup_solver()
            run.assert_called_once()
            args = run.call_args.args[0]
            self.assertIn("--project=@.", args)
            self.assertNotIn("Pkg.instantiate", " ".join(args))
            self.assertEqual(desktop.solver_settings()["depot"], "explicit")

    def test_archive_integrity_and_platform_selection(self):
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
            file = tarfile.TarInfo(f"distribution/bin/{desktop.JULIA_BIN}")
            file.size = 4
            archive.addfile(file, io.BytesIO(b"test"))
        payload = buffer.getvalue()
        digest = hashlib.sha256(payload).hexdigest()

        def response(data):
            result = io.BytesIO(data)
            result.headers = {}
            return result

        with mock.patch.object(desktop.platform, "machine", return_value="arm64"), \
                mock.patch.object(desktop.platform, "system", return_value="Darwin"), \
                mock.patch.dict(desktop.JULIA_ARCHIVES, {("Darwin", "arm64"): ("mock.tar.gz", digest)}), \
                mock.patch.object(desktop.urllib.request, "urlopen") as download:
            download.return_value = response(b"incomplete")
            with self.assertRaisesRegex(ValueError, "checksum"):
                desktop.download_julia()
            self.assertEqual(list(self.home.iterdir()), [])
            download.return_value = response(payload)
            self.assertEqual(desktop.download_julia().read_bytes(), b"test")
            self.assertTrue(download.call_args.args[0].startswith("https://julialang-s3.julialang.org/"))

    def test_incompatible_julia_is_skipped(self):
        path = self.home / desktop.JULIA_BIN
        path.touch()
        with mock.patch.object(subprocess, "run") as run:
            run.return_value.returncode = 0
            for version, valid in (("1.12.7", True), ("1.12.0-beta1", False), ("1.13.0", False)):
                run.return_value.stdout = "julia version " + version + "\n"
                self.assertEqual(desktop.compatible(path), valid)
            self.assertIn("--version", run.call_args.args[0])


if __name__ == "__main__":
    unittest.main()
