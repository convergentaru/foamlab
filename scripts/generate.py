#!/usr/bin/env python3
"""FoamLab geodesic igloo: geometry, BOM, cost estimate, OpenSCAD + SVG export.

Single source of truth for the demo model. Everything here is a planning
model for a temporary exhibition/decorative structure, NOT a certified
dwelling. Prices are planning assumptions and must be confirmed by quotes.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
from dataclasses import dataclass, asdict
from pathlib import Path

PHI = (1.0 + math.sqrt(5.0)) / 2.0


def norm(v):
    l = math.sqrt(sum(c * c for c in v))
    return tuple(c / l for c in v)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(a, k):
    return tuple(x * k for x in a)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def length(a):
    return math.sqrt(dot(a, a))


def centroid(poly):
    n = len(poly)
    return tuple(sum(p[i] for p in poly) / n for i in range(3))


def polygon_area(poly):
    """Newell's method for a 3D planar polygon."""
    acc = (0.0, 0.0, 0.0)
    for i in range(len(poly)):
        a = poly[i]
        b = poly[(i + 1) % len(poly)]
        acc = add(acc, cross(a, b))
    return 0.5 * length(acc)


def icosahedron():
    v = []
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            v.append(norm((0, s1 * 1, s2 * PHI)))
            v.append(norm((s1 * 1, s2 * PHI, 0)))
            v.append(norm((s1 * PHI, 0, s2 * 1)))
    v = list(dict.fromkeys(v))
    edges = []
    for i in range(len(v)):
        for j in range(i + 1, len(v)):
            if abs(length(sub(v[i], v[j])) - length(sub(v[0], v[1]))) < 1e-6:
                edges.append((i, j))
    faces = []
    edge_set = {tuple(sorted(e)) for e in edges}
    for i in range(len(v)):
        for j in range(i + 1, len(v)):
            if tuple(sorted((i, j))) not in edge_set:
                continue
            for k in range(j + 1, len(v)):
                if tuple(sorted((i, k))) not in edge_set or tuple(sorted((j, k))) not in edge_set:
                    continue
                faces.append((i, j, k))
    return v, faces


def geodesic_triangles(freq: int = 2):
    """Class-I geodesic sphere: subdivide each icosahedron face into freq^2 triangles."""
    base_v, base_f = icosahedron()
    verts = []
    index = {}

    def add_vertex(p):
        p = norm(p)
        key = tuple(round(c, 7) for c in p)
        if key not in index:
            index[key] = len(verts)
            verts.append(p)
        return index[key]

    tris = []
    for (ia, ib, ic) in base_f:
        a, b, c = base_v[ia], base_v[ib], base_v[ic]
        grid = {}
        for i in range(freq + 1):
            for j in range(freq + 1 - i):
                k = freq - i - j
                p = add(add(mul(a, i / freq), mul(b, j / freq)), mul(c, k / freq))
                grid[(i, j, k)] = add_vertex(p)
        for i in range(freq):
            for j in range(freq - i):
                k = freq - i - j
                if k > 0:
                    tris.append((grid[(i, j, k)], grid[(i + 1, j, k - 1)], grid[(i, j + 1, k - 1)]))
                if k > 1:
                    tris.append((grid[(i + 1, j, k - 1)], grid[(i + 1, j + 1, k - 2)], grid[(i, j + 1, k - 1)]))
    return verts, tris


def clip_polygon_z0(poly, z=0.0):
    """Sutherland-Hodgman clip of a convex polygon against plane p.z >= z."""
    out = []
    n = len(poly)
    for i in range(n):
        cur = poly[i]
        nxt = poly[(i + 1) % n]
        cin = cur[2] >= z - 1e-9
        nin = nxt[2] >= z - 1e-9
        if cin:
            out.append(cur)
        if cin != nin:
            t = (z - cur[2]) / (nxt[2] - cur[2])
            out.append(tuple(cur[k] + t * (nxt[k] - cur[k]) for k in range(3)))
    # drop consecutive duplicates
    clean = []
    for p in out:
        if not clean or length(sub(p, clean[-1])) > 1e-7:
            clean.append(p)
    if len(clean) > 1 and length(sub(clean[0], clean[-1])) <= 1e-7:
        clean.pop()
    return clean


@dataclass
class Panel:
    id: int
    kind: str
    vertices: list
    area_m2: float
    perimeter_m: float
    centroid: list


@dataclass
class Model:
    radius_m: float
    thickness_m: float
    freq: int
    panels: list
    edges: list
    surface_area_m2: float
    bounding_height_m: float
    base_diameter_m: float

    def stats(self):
        areas = [p.area_m2 for p in self.panels]
        return {
            "frequency": self.freq,
            "radius_m": self.radius_m,
            "diameter_m": round(2 * self.radius_m, 2),
            "height_m": round(self.bounding_height_m, 2),
            "panel_count": len(self.panels),
            "triangle_panels": sum(1 for p in self.panels if p.kind == "triangle"),
            "quad_panels": sum(1 for p in self.panels if p.kind == "quad"),
            "surface_area_m2": round(sum(areas), 2),
            "panel_area_min_m2": round(min(areas), 3),
            "panel_area_max_m2": round(max(areas), 3),
            "panel_area_mean_m2": round(sum(areas) / len(areas), 3),
            "edge_count": len(self.edges),
            "edge_total_m": round(sum(e["length_m"] for e in self.edges), 2),
        }


def build_model(radius=3.0, thickness=0.05, freq=2):
    unit_verts, tris = geodesic_triangles(freq)
    panels = []
    for tri in tris:
        tri_pts = [mul(unit_verts[i], radius) for i in tri]
        # orient outward
        n = cross(sub(tri_pts[1], tri_pts[0]), sub(tri_pts[2], tri_pts[0]))
        if dot(n, centroid(tri_pts)) < 0:
            tri_pts = [tri_pts[0], tri_pts[2], tri_pts[1]]
        clipped = clip_polygon_z0(tri_pts)
        if len(clipped) < 3:
            continue
        # remove tiny slivers
        area = polygon_area(clipped)
        if area < 1e-4:
            continue
        per = sum(length(sub(clipped[(i + 1) % len(clipped)], clipped[i])) for i in range(len(clipped)))
        panels.append(Panel(
            id=len(panels) + 1,
            kind="triangle" if len(clipped) == 3 else ("quad" if len(clipped) == 4 else f"poly{len(clipped)}"),
            vertices=[[round(c, 5) for c in p] for p in clipped],
            area_m2=round(area, 4),
            perimeter_m=round(per, 4),
            centroid=[round(c, 3) for c in centroid(clipped)],
        ))
    edge_map = {}
    for p in panels:
        vs = p.vertices
        for i in range(len(vs)):
            a, b = vs[i], vs[(i + 1) % len(vs)]
            k1 = tuple(round(c, 3) for c in a)
            k2 = tuple(round(c, 3) for c in b)
            key = tuple(sorted((k1, k2)))
            if key not in edge_map:
                edge_map[key] = {
                    "a": list(k1), "b": list(k2),
                    "length_m": round(length(sub(a, b)), 4),
                }
    edges = sorted(edge_map.values(), key=lambda e: -e["length_m"])
    height = max((v[2] for p in panels for v in p.vertices), default=0.0)
    base_r = max((math.hypot(v[0], v[1]) for p in panels for v in p.vertices), default=0.0)
    return Model(radius, thickness, freq, panels, edges, round(sum(p.area_m2 for p in panels), 4), height, 2 * base_r)


def bonsai_bom(model: Model, assumptions: dict) -> dict:
    stats = model.stats()
    area = stats["surface_area_m2"]
    waste = assumptions["waste_pct"] / 100.0
    xps_area = round(area * (1 + waste), 2)
    # connectors: every panel edge gets a batten/connector profile (both faces optional)
    edge_total = stats["edge_total_m"]
    # estimate edge total from clipped polygons is already summed over panels
    xps_price = assumptions["xps_rub_m2"]
    batten_price = assumptions["batten_rub_m"]
    glue_price = assumptions["glue_rub_m2"]
    coating_price = assumptions["coating_rub_m2"]
    labor_rate = assumptions["labor_rub_hour"]
    crew = assumptions["crew"]
    assembly_hours = assumptions["assembly_hours"]
    items = [
        {"name": "XPS/пенополистирол 50 мм (с запасом)", "qty": xps_area, "unit": "м²", "unit_price": xps_price,
         "sum": round(xps_area * xps_price)},
        {"name": "Соединительные планки (алюминий/ПВХ)", "qty": round(edge_total, 1), "unit": "м.п.", "unit_price": batten_price,
         "sum": round(edge_total * batten_price)},
        {"name": "Клеевая пена/клей для пенополистирола", "qty": round(area * 0.15, 1), "unit": "л", "unit_price": assumptions["glue_rub_l"],
         "sum": round(area * 0.15 * assumptions["glue_rub_l"])},
        {"name": "Защитное огнестойкое покрытие (штукатурка/СФП)", "qty": round(area * 1.05, 2), "unit": "м²", "unit_price": coating_price,
         "sum": round(area * 1.05 * coating_price)},
        {"name": "Крепёж (саморезы, шайбы, стяжки)", "qty": 1, "unit": "компл.", "unit_price": assumptions["fasteners_rub"],
         "sum": assumptions["fasteners_rub"]},
        {"name": "Работа сборки (оценка)", "qty": assembly_hours * crew, "unit": "чел·ч", "unit_price": labor_rate,
         "sum": round(assembly_hours * crew * labor_rate)},
    ]
    materials = sum(i["sum"] for i in items[:-1])
    labor = items[-1]["sum"]
    total = materials + labor
    return {
        "stats": stats,
        "assumptions": assumptions,
        "items": items,
        "materials_total_rub": materials,
        "labor_total_rub": labor,
        "total_rub": round(total),
        "total_per_m2_rub": round(total / area) if area else 0,
        "weight_kg": round(area * model.thickness_m * assumptions["xps_density_kg_m3"] * (1 + waste), 1),
        "note": "Плановые допущения для демонстрации. Цены уточняются у поставщиков; это не смета и не оферта.",
    }


def svg_assembly(model: Model, path: Path):
    W, H = 1200, 760
    cx, cy = W / 2, H - 90
    scale = 190.0 / max(model.radius_m, 0.1)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
           '<rect width="100%" height="100%" fill="#0f172a"/>',
           '<text x="24" y="34" fill="#e2e8f0" font-family="DejaVu Sans" font-size="20">FoamLab — схема сборки геодезического иглу (freq=2)</text>']
    # simple isometric-ish projection: x,z front; y depth skewed
    def proj(p):
        x, y, z = p
        return (cx + x * scale + y * scale * 0.28, cy - z * scale + y * scale * 0.14)
    # sort panels by depth
    ordered = sorted(model.panels, key=lambda p: -p.centroid[1])
    palette = ["#38bdf8", "#a78bfa", "#34d399", "#fbbf24", "#f472b6", "#60a5fa"]
    for p in ordered:
        pts = [proj(v) for v in p.vertices]
        fill = palette[p.id % len(palette)]
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        out.append(f'<polygon points="{d}" fill="{fill}" fill-opacity="0.55" stroke="#e2e8f0" stroke-width="1.2"/>')
        c = proj(p.centroid)
        out.append(f'<text x="{c[0]:.1f}" y="{c[1]:.1f}" fill="#0f172a" font-size="9" text-anchor="middle" font-weight="bold">{p.id}</text>')
    out.append(f'<text x="24" y="{H-24}" fill="#94a3b8" font-family="DejaVu Sans" font-size="14">Панелей: {len(model.panels)} · площадь {model.stats()["surface_area_m2"]} м² · высота {model.stats()["height_m"]} м · демонстрационная модель, не для проживания</text>')
    out.append('</svg>')
    path.write_text("\n".join(out), encoding="utf-8")


def svg_cut_layout(model: Model, path: Path):
    """Flatten panels into a grid as cutting layout for sheet material."""
    scale = 42.0  # px per metre
    W, H = 1600, 1100
    x = y = 30
    row_h = 0
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
           '<rect width="100%" height="100%" fill="#f8fafc"/>',
           '<text x="24" y="28" font-family="DejaVu Sans" font-size="18" fill="#0f172a">FoamLab — раскладка панелей для резки (нумерация = номер детали)</text>']
    palette = ["#e0f2fe", "#ede9fe", "#dcfce7", "#fef3c7", "#fce7f3", "#dbeafe"]
    for p in model.panels:
        vs = p.vertices
        # project polygon onto its own plane coordinates approximately using local 2D from first edge
        a = vs[0]
        b = vs[1]
        ex = sub(b, a)
        L = length(ex)
        ex = mul(ex, 1 / L) if L else (1, 0, 0)
        n = cross(sub(vs[1], vs[0]), sub(vs[2], vs[0]))
        nl = length(n)
        n = mul(n, 1 / nl) if nl else (0, 0, 1)
        ey = cross(n, ex)
        pts2 = []
        for v in vs:
            d = sub(v, a)
            pts2.append((dot(d, ex), dot(d, ey)))
        xs = [q[0] for q in pts2]
        ys = [q[1] for q in pts2]
        w = (max(xs) - min(xs)) * scale
        h = (max(ys) - min(ys)) * scale
        if x + w + 20 > W:
            x = 30
            y += row_h + 34
            row_h = 0
        ox = x - min(xs) * scale
        oy = y + max(ys) * scale
        poly = " ".join(f"{ox + q[0] * scale:.1f},{oy - q[1] * scale:.1f}" for q in pts2)
        out.append(f'<polygon points="{poly}" fill="{palette[p.id % len(palette)]}" stroke="#334155" stroke-width="1"/>')
        out.append(f'<text x="{x + w / 2:.1f}" y="{y + max(20, h / 2 + 4):.1f}" font-family="DejaVu Sans" font-size="11" fill="#0f172a" text-anchor="middle">№{p.id}</text>')
        out.append(f'<text x="{x:.1f}" y="{y + h + 12:.1f}" font-family="DejaVu Sans" font-size="9" fill="#475569">{p.area_m2:.2f} м²</text>')
        x += w + 18
        row_h = max(row_h, h + 18)
    out.append('</svg>')
    path.write_text("\n".join(out), encoding="utf-8")


def write_scad(model: Model, path: Path):
    """Triangulate panels and emit a thin-shell polyhedron dome (mm units)."""
    verts = []
    idx = {}

    def vid(p):
        k = tuple(round(c, 5) for c in p)
        if k not in idx:
            idx[k] = len(verts)
            verts.append(k)
        return idx[k]

    faces_out, faces_in = [], []
    for p in model.panels:
        v = p.vertices
        ids = [vid(tuple(round(c, 5) for c in q)) for q in v]
        for i in range(1, len(ids) - 1):
            faces_out.append([ids[0], ids[i], ids[i + 1]])
            faces_in.append([ids[0], ids[i + 1], ids[i]])
    inner = [tuple(c * ((model.radius_m - model.thickness_m) / model.radius_m) for c in v) for v in verts]
    r_mm = 1000.0
    all_pts = [(round(p[0] * r_mm, 2), round(p[1] * r_mm, 2), round(p[2] * r_mm, 2)) for p in verts]
    all_in = [(round(p[0] * r_mm, 2), round(p[1] * r_mm, 2), round(p[2] * r_mm, 2)) for p in inner]
    n = len(all_pts)
    faces = faces_out + [[i + n for i in reversed(f)] for f in faces_in]
    pts = all_pts + all_in
    lines = [
        "// FoamLab geodesic dome — generated by scripts/generate.py; units mm",
        f"// radius={model.radius_m} m, thickness={model.thickness_m} m, frequency={model.freq}",
        "// DEMO MODEL ONLY — not a certified dwelling or construction design.",
        f"$fn = 48;",
        f"points = {json.dumps(pts)};",
        f"faces = {json.dumps(faces)};",
        "polyhedron(points = points, faces = faces, convexity = 4);",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_exports(model, bom, outdir: Path, render=True):
    outdir.mkdir(parents=True, exist_ok=True)
    stats = bom["stats"]
    (outdir / "model.json").write_text(json.dumps({"stats": stats, "panels": [asdict(p) for p in model.panels]}, ensure_ascii=False, indent=2), encoding="utf-8")
    (outdir / "bom.json").write_text(json.dumps(bom, ensure_ascii=False, indent=2), encoding="utf-8")
    with (outdir / "panels.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["id", "kind", "area_m2", "perimeter_m", "cx", "cy", "cz"])
        for p in model.panels:
            w.writerow([p.id, p.kind, p.area_m2, p.perimeter_m, *p.centroid])
    with (outdir / "bom.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["item", "qty", "unit", "unit_price_rub", "sum_rub"])
        for it in bom["items"]:
            w.writerow([it["name"], it["qty"], it["unit"], it["unit_price"], it["sum"]])
    svg_assembly(model, outdir / "assembly.svg")
    svg_cut_layout(model, outdir / "cut_layout.svg")
    scad = outdir / "geodesic_igloo.scad"
    write_scad(model, scad)
    if render:
        stl = outdir / "geodesic_igloo.stl"
        subprocess.run(["openscad", "-o", str(stl), str(scad)], check=True, capture_output=True)
        for name, cam in {
            "iso": "0,0,0,55,0,25,9000",
            "front": "0,0,0,90,0,0,9000",
            "top": "0,0,0,0,0,0,9000",
        }.items():
            subprocess.run([
                "xvfb-run", "-a", "openscad", "-o", str(outdir / f"geodesic_igloo_{name}.png"),
                "--imgsize=1200,900", f"--camera={cam}", "--autocenter", "--viewall", str(scad)
            ], check=True, capture_output=True)
    return outdir


DEFAULT_ASSUMPTIONS = {
    "currency": "RUB",
    "waste_pct": 10,
    "xps_rub_m2": 700,
    "batten_rub_m": 180,
    "glue_rub_m2": 120,
    "glue_rub_l": 450,
    "coating_rub_m2": 350,
    "fasteners_rub": 8000,
    "labor_rub_hour": 1200,
    "crew": 2,
    "assembly_hours": 8,
    "xps_density_kg_m3": 30,
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", type=float, default=3.0)
    ap.add_argument("--thickness", type=float, default=0.05)
    ap.add_argument("--freq", type=int, default=2, choices=[1, 2, 3])
    ap.add_argument("--outdir", default="exports")
    ap.add_argument("--no-render", action="store_true")
    args = ap.parse_args()
    model = build_model(args.radius, args.thickness, args.freq)
    bom = bonsai_bom(model, DEFAULT_ASSUMPTIONS)
    out = write_exports(model, bom, Path(args.outdir), render=not args.no_render)
    print(json.dumps({"stats": bom["stats"], "total_rub": bom["total_rub"], "weight_kg": bom["weight_kg"], "outdir": str(out)}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
