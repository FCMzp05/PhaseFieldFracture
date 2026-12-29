import io
import json
import tempfile
import unittest
from pathlib import Path

import meshio
import numpy as np

from gui.live_preview_renderer import _field_payload, _geometry_payload, _serve, render_previews


class LivePreviewRendererTests(unittest.TestCase):
    def test_stress_accepts_sigmaeq_without_displacement_and_legacy_u(self):
        points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        cells = [("triangle", np.array([[0, 1, 2]]))]
        values = np.array([10., 40., 60.])
        mesh = meshio.Mesh(points, cells, point_data={"sigmaeq": values})
        geometry = _geometry_payload(mesh)

        def stress():
            return _field_payload(mesh, "von_mises", 210000.0, 0.3, geometry)[0]

        np.testing.assert_array_equal(stress(), values)
        mesh.point_data["u"] = points[:, :2] * 0.01
        np.testing.assert_array_equal(stress(), values)
        del mesh.point_data["sigmaeq"]
        legacy = stress()
        mesh.point_data["uh"] = mesh.point_data.pop("u")
        np.testing.assert_allclose(stress(), legacy)

    def test_server_acknowledges_completed_requests_and_survives_errors(self):
        points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        cells = [("triangle", np.array([[0, 1, 2]]))]
        with tempfile.TemporaryDirectory() as root:
            source = Path(root) / "preview.vtu"
            image = Path(root) / "damage.png"
            args = ["--input", str(source), "--damage-output", str(image)]
            replies = io.StringIO()

            def requests():
                yield "invalid"
                for i in range(2):
                    meshio.write(source, meshio.Mesh(points, cells, point_data={"d": np.full(3, float(i))}))
                    yield json.dumps(args)
                    self.assertTrue(image.stat().st_size)
                    if not i:
                        first = image.read_bytes()
                        image.unlink()
                    else:
                        self.assertNotEqual(first, image.read_bytes())

            _serve(requests(), replies)
            failed, *completed = replies.getvalue().splitlines()
            self.assertTrue(failed.startswith("ERROR "))
            self.assertEqual(completed, ["OK", "OK"])

    def test_render_previews_writes_multiple_outputs_from_single_vtu(self):
        points = np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            dtype=float,
        )
        cells = [("triangle", np.array([[0, 1, 2]], dtype=int))]
        point_data = {
            "d": np.array([0.0, 0.4, 0.9], dtype=float),
            "uh": np.array(
                [
                    [0.0, 0.0],
                    [0.02, 0.0],
                    [0.0, 0.03],
                ],
                dtype=float,
            ),
        }

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            input_path = tmp_path / "preview.vtu"
            meshio.write(input_path, meshio.Mesh(points=points, cells=cells, point_data=point_data))

            outputs = {
                "damage": tmp_path / "damage.png",
                "displacement": tmp_path / "displacement.png",
                "von_mises": tmp_path / "von_mises.png",
            }
            render_previews(input_path, outputs, young_modulus=210950.0, poisson_ratio=0.3)

            for output_path in outputs.values():
                self.assertTrue(output_path.exists())
                self.assertGreater(output_path.stat().st_size, 0)


if __name__ == "__main__":
    unittest.main()
