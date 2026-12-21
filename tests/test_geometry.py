import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import generate as g  # noqa: E402


def test_geometry_invariants():
    model = g.build_model(radius=3.0, thickness=0.05, freq=2)
    stats = model.stats()
    assert stats["panel_count"] == len(model.panels) == 44
    assert stats["triangle_panels"] == 44
    assert 45 < stats["surface_area_m2"] < 60
    assert abs(stats["height_m"] - 3.0) < 0.2
    assert stats["edge_count"] > 50
    for p in model.panels:
        assert p.area_m2 > 0
        for v in p.vertices:
            assert v[2] >= -1e-6
            r = (v[0] ** 2 + v[1] ** 2 + v[2] ** 2) ** 0.5
            assert abs(r - 3.0) < 1e-3 or abs(v[2]) < 1e-3


def test_bom_totals():
    model = g.build_model()
    bom = g.bonsai_bom(model, g.DEFAULT_ASSUMPTIONS)
    items_sum = sum(i["sum"] for i in bom["items"])
    assert items_sum == bom["total_rub"]
    assert bom["total_rub"] > 0
    assert bom["weight_kg"] > 50


def test_exports_without_render(tmp_path):
    model = g.build_model()
    bom = g.bonsai_bom(model, g.DEFAULT_ASSUMPTIONS)
    out = g.write_exports(model, bom, tmp_path, render=False)
    for name in [
        "model.json", "bom.json", "panels.csv", "bom.csv",
        "assembly.svg", "cut_layout.svg", "geodesic_igloo.scad",
    ]:
        assert (out / name).exists(), name
    scad = (out / "geodesic_igloo.scad").read_text(encoding="utf-8")
    assert "polyhedron" in scad
    data = json.loads((out / "model.json").read_text(encoding="utf-8"))
    assert data["stats"]["panel_count"] == 44


def test_committed_artifacts_are_consistent():
    bom = json.loads((ROOT / "exports" / "bom.json").read_text(encoding="utf-8"))
    model = json.loads((ROOT / "exports" / "model.json").read_text(encoding="utf-8"))
    assert bom["stats"]["panel_count"] == model["stats"]["panel_count"] == 44
    assert (ROOT / "exports" / "geodesic_igloo.stl").stat().st_size > 1000
    assert (ROOT / "exports" / "geodesic_igloo_iso.png").stat().st_size > 5000
