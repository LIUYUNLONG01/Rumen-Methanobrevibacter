#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Iterable

import gemmi
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from mpl_toolkits.mplot3d import proj3d
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline

COLORS = {
    "protein": "#B9BEC3",
    "protein_dark": "#969DA3",
    "sheet": "#AEB4BA",
    "gold": "#D3922E",
    "red": "#B63A3A",
    "purple": "#78509B",
    "other": "#A7ADB2",
    "f430": "#2B8C8C",
    "carbon": "#6B7075",
    "nitrogen": "#315C9B",
    "oxygen": "#C74440",
    "sulfur": "#E0AF26",
    "iron": "#9B4F2B",
    "dark": "#2E3439",
}

PTM_POSITIONS = [257, 271, 400, 445, 450, 452]
PTM_LABELS = {
    257: "MHS257 / H257",
    271: "AGM271 / R271",
    400: "MGN400 / Q400",
    445: "GL3_445 / G445",
    450: "DYA450 / D450",
    452: "SMC452 / C452",
}

STANDARD = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MHS", "AGM", "MGN", "GL3", "SMC",
}


def setup_style() -> None:
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def load_secondary_structure(cif_path: Path, chain: str = "A") -> dict[int, str]:
    block = gemmi.cif.read_file(str(cif_path)).sole_block()
    ss: dict[int, str] = {}
    conf = block.find_mmcif_category("_struct_conf.")
    tags = {tag: i for i, tag in enumerate(conf.tags)}
    for row in conf:
        if row[tags["_struct_conf.beg_auth_asym_id"]] != chain:
            continue
        try:
            start = int(float(row[tags["_struct_conf.beg_auth_seq_id"]]))
            end = int(float(row[tags["_struct_conf.end_auth_seq_id"]]))
        except ValueError:
            continue
        for n in range(start, end + 1):
            ss[n] = "H"
    sheet = block.find_mmcif_category("_struct_sheet_range.")
    tags = {tag: i for i, tag in enumerate(sheet.tags)}
    for row in sheet:
        if row[tags["_struct_sheet_range.beg_auth_asym_id"]] != chain:
            continue
        try:
            start = int(float(row[tags["_struct_sheet_range.beg_auth_seq_id"]]))
            end = int(float(row[tags["_struct_sheet_range.end_auth_seq_id"]]))
        except ValueError:
            continue
        for n in range(start, end + 1):
            if ss.get(n) != "H":
                ss[n] = "E"
    return ss


def atom_xyz(atom: gemmi.Atom) -> np.ndarray:
    return np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float)


def ca_xyz(residue: gemmi.Residue) -> np.ndarray:
    atom = next((a for a in residue if a.name.strip() == "CA"), None)
    if atom is None:
        raise ValueError(f"No CA atom in residue {residue.name} {residue.seqid}")
    return atom_xyz(atom)


def prepare_structure(cif_path: Path):
    structure = gemmi.read_structure(str(cif_path))
    model = structure[0]
    chain = model["A"]
    residue_map = {r.seqid.num: r for r in chain}
    residues = [
        r for r in chain
        if 2 <= r.seqid.num <= 549 and r.name in STANDARD and any(a.name.strip() == "CA" for a in r)
    ]
    coords = np.array([ca_xyz(r) for r in residues])
    center = coords.mean(axis=0)
    _, _, vt = np.linalg.svd(coords - center, full_matrices=False)
    basis = vt.T
    transformed = (coords - center) @ basis
    # Flip axes so that the PTM-rich face is consistently presented.
    ptm_centroid = np.mean([ca_xyz(residue_map[n]) for n in PTM_POSITIONS], axis=0)
    ptm_t = (ptm_centroid - center) @ basis
    if ptm_t[2] < 0:
        basis[:, 2] *= -1
    if ((ca_xyz(residue_map[452]) - center) @ basis)[0] < 0:
        basis[:, 0] *= -1
    transformed = (coords - center) @ basis
    return structure, model, chain, residue_map, residues, coords, center, basis, transformed


def transform_points(points: np.ndarray, center: np.ndarray, basis: np.ndarray) -> np.ndarray:
    return (np.asarray(points) - center) @ basis


def smooth_path(points: np.ndarray, factor: int = 3, sigma: float = 0.45) -> np.ndarray:
    if len(points) < 3:
        return points.copy()
    p = gaussian_filter1d(points, sigma=sigma, axis=0, mode="nearest")
    d = np.sqrt(((np.diff(p, axis=0)) ** 2).sum(axis=1))
    s = np.r_[0.0, np.cumsum(d)]
    if s[-1] <= 1e-9:
        return p
    n = max(len(points) * factor, len(points))
    snew = np.linspace(0, s[-1], n)
    out = np.column_stack([CubicSpline(s, p[:, j], bc_type="natural")(snew) for j in range(3)])
    return out


def parallel_frames(path: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    tangent = np.gradient(path, axis=0)
    tangent /= np.linalg.norm(tangent, axis=1, keepdims=True) + 1e-12
    normal = np.zeros_like(tangent)
    reference = np.array([0.0, 0.0, 1.0])
    if abs(np.dot(reference, tangent[0])) > 0.85:
        reference = np.array([0.0, 1.0, 0.0])
    normal[0] = np.cross(tangent[0], reference)
    normal[0] /= np.linalg.norm(normal[0]) + 1e-12
    for i in range(1, len(path)):
        n = normal[i - 1] - np.dot(normal[i - 1], tangent[i]) * tangent[i]
        if np.linalg.norm(n) < 1e-6:
            n = np.cross(tangent[i], np.array([1.0, 0.0, 0.0]))
            if np.linalg.norm(n) < 1e-6:
                n = np.cross(tangent[i], np.array([0.0, 1.0, 0.0]))
        normal[i] = n / (np.linalg.norm(n) + 1e-12)
    binormal = np.cross(tangent, normal)
    binormal /= np.linalg.norm(binormal, axis=1, keepdims=True) + 1e-12
    return tangent, normal, binormal


def shade_colors(base: str, normals: np.ndarray, light: np.ndarray = np.array([0.35, -0.45, 0.82])) -> list[tuple[float, float, float, float]]:
    light = light / np.linalg.norm(light)
    rgb = np.array(to_rgb(base))
    dots = np.clip(normals @ light, -1, 1)
    intensity = 0.56 + 0.35 * np.maximum(dots, 0) + 0.08 * np.minimum(dots, 0)
    colors = np.clip(rgb[None, :] * intensity[:, None] + (1 - intensity[:, None]) * 0.12, 0, 1)
    return [tuple(c) + (1.0,) for c in colors]


def tube_mesh(path: np.ndarray, radius: float, sides: int = 10):
    if len(path) < 2:
        return [], [], np.empty((0, 3))
    _, normal, binormal = parallel_frames(path)
    angles = np.linspace(0, 2 * np.pi, sides, endpoint=False)
    vertices = []
    for p, n, b in zip(path, normal, binormal):
        ring = [p + radius * (math.cos(a) * n + math.sin(a) * b) for a in angles]
        vertices.extend(ring)
    vertices = np.asarray(vertices)
    faces = []
    fnormals = []
    for i in range(len(path) - 1):
        for j in range(sides):
            a = i * sides + j
            b = i * sides + (j + 1) % sides
            c = (i + 1) * sides + (j + 1) % sides
            d = (i + 1) * sides + j
            faces.append([vertices[a], vertices[b], vertices[c]])
            faces.append([vertices[a], vertices[c], vertices[d]])
            for tri in ([vertices[a], vertices[b], vertices[c]], [vertices[a], vertices[c], vertices[d]]):
                v1 = tri[1] - tri[0]
                v2 = tri[2] - tri[0]
                nn = np.cross(v1, v2)
                nn /= np.linalg.norm(nn) + 1e-12
                fnormals.append(nn)
    return faces, fnormals, vertices


def ribbon_mesh(path: np.ndarray, width: float = 0.82, thickness: float = 0.10):
    if len(path) < 3:
        return [], []
    tangent, normal, binormal = parallel_frames(path)
    widths = np.full(len(path), width)
    # Taper the C-terminal end into an arrow tip.
    if len(path) >= 6:
        widths[-4:] = np.array([width * 1.15, width * 1.25, width * 0.65, 0.05])
    verts = []
    for p, n, b, w in zip(path, normal, binormal, widths):
        verts.extend([
            p - w * n + thickness * b,
            p + w * n + thickness * b,
            p + w * n - thickness * b,
            p - w * n - thickness * b,
        ])
    verts = np.asarray(verts)
    faces = []
    fnormals = []
    for i in range(len(path) - 1):
        base = i * 4
        nxt = (i + 1) * 4
        quads = [
            (base, base + 1, nxt + 1, nxt),
            (base + 3, nxt + 3, nxt + 2, base + 2),
            (base + 1, base + 2, nxt + 2, nxt + 1),
            (base + 3, base, nxt, nxt + 3),
        ]
        for q in quads:
            for tri_idx in [(q[0], q[1], q[2]), (q[0], q[2], q[3])]:
                tri = [verts[k] for k in tri_idx]
                faces.append(tri)
                nn = np.cross(tri[1] - tri[0], tri[2] - tri[0])
                nn /= np.linalg.norm(nn) + 1e-12
                fnormals.append(nn)
    return faces, fnormals


def add_mesh(ax, faces, normals, color: str, alpha: float = 1.0, zsort: str = "average"):
    if not faces:
        return
    fc = shade_colors(color, np.asarray(normals))
    if alpha != 1.0:
        fc = [(r, g, b, alpha) for r, g, b, _ in fc]
    poly = Poly3DCollection(faces, facecolors=fc, edgecolors="none", linewidths=0, antialiased=True, zsort=zsort)
    ax.add_collection3d(poly)


def contiguous_segments(residues: list[gemmi.Residue], ss: dict[int, str], state: str) -> list[list[gemmi.Residue]]:
    segments: list[list[gemmi.Residue]] = []
    cur: list[gemmi.Residue] = []
    last = None
    for r in residues:
        n = r.seqid.num
        is_state = ss.get(n, "C") == state
        if is_state and (last is None or n == last + 1):
            cur.append(r)
        else:
            if cur:
                segments.append(cur)
            cur = [r] if is_state else []
        last = n
    if cur:
        segments.append(cur)
    return segments


def add_protein_cartoon(ax, residues, ss, center, basis, alpha: float = 1.0):
    allp = transform_points(np.array([ca_xyz(r) for r in residues]), center, basis)
    path = smooth_path(allp, factor=3, sigma=0.55)
    faces, normals, _ = tube_mesh(path, radius=0.23, sides=9)
    add_mesh(ax, faces, normals, COLORS["protein"], alpha=alpha)

    for seg in contiguous_segments(residues, ss, "H"):
        if len(seg) < 4:
            continue
        pts = transform_points(np.array([ca_xyz(r) for r in seg]), center, basis)
        pts = smooth_path(pts, factor=4, sigma=1.35)
        faces, normals, _ = tube_mesh(pts, radius=0.56, sides=12)
        add_mesh(ax, faces, normals, COLORS["protein_dark"], alpha=alpha)

    for seg in contiguous_segments(residues, ss, "E"):
        if len(seg) < 3:
            continue
        pts = transform_points(np.array([ca_xyz(r) for r in seg]), center, basis)
        pts = smooth_path(pts, factor=3, sigma=0.40)
        faces, normals = ribbon_mesh(pts, width=0.70, thickness=0.08)
        add_mesh(ax, faces, normals, COLORS["sheet"], alpha=alpha)


def covalent_threshold(e1: str, e2: str) -> float:
    r = {"H": 0.37, "C": 0.77, "N": 0.75, "O": 0.73, "S": 1.03, "P": 1.06, "FE": 1.25, "NI": 1.21}
    return r.get(e1.upper(), 0.85) + r.get(e2.upper(), 0.85) + 0.35


def infer_bonds(atoms: list[gemmi.Atom]) -> list[tuple[int, int]]:
    coords = np.array([atom_xyz(a) for a in atoms])
    bonds = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            d = np.linalg.norm(coords[i] - coords[j])
            if 0.45 < d <= covalent_threshold(atoms[i].element.name, atoms[j].element.name):
                bonds.append((i, j))
    return bonds


def element_color(element: str) -> str:
    e = element.upper()
    return {
        "N": COLORS["nitrogen"], "O": COLORS["oxygen"], "S": COLORS["sulfur"],
        "FE": COLORS["iron"], "NI": COLORS["iron"], "P": "#C47B31",
    }.get(e, COLORS["carbon"])


def add_residue_sticks(ax, residue: gemmi.Residue, center, basis, base_color: str, linewidth: float = 2.3, sphere_size: float = 14):
    atoms = [a for a in residue if a.element.name.upper() != "H" and a.occ > 0]
    coords = transform_points(np.array([atom_xyz(a) for a in atoms]), center, basis)
    for i, j in infer_bonds(atoms):
        p, q = coords[i], coords[j]
        mid = (p + q) / 2
        ax.plot([p[0], mid[0]], [p[1], mid[1]], [p[2], mid[2]], color=base_color, lw=linewidth, solid_capstyle="round")
        ax.plot([mid[0], q[0]], [mid[1], q[1]], [mid[2], q[2]], color=base_color, lw=linewidth, solid_capstyle="round")
    for atom, p in zip(atoms, coords):
        col = element_color(atom.element.name) if atom.element.name.upper() in {"N", "O", "S", "FE", "NI", "P"} else base_color
        ax.scatter([p[0]], [p[1]], [p[2]], s=sphere_size, c=[col], edgecolors="white", linewidths=0.25, depthshade=True)


def add_ligand_sticks(ax, residue: gemmi.Residue, center, basis, base_color: str = COLORS["f430"], linewidth: float = 1.4, sphere_size: float = 8):
    atoms = [a for a in residue if a.element.name.upper() != "H" and a.occ > 0]
    coords = transform_points(np.array([atom_xyz(a) for a in atoms]), center, basis)
    for i, j in infer_bonds(atoms):
        p, q = coords[i], coords[j]
        ax.plot([p[0], q[0]], [p[1], q[1]], [p[2], q[2]], color=base_color, lw=linewidth, alpha=0.95)
    for atom, p in zip(atoms, coords):
        col = element_color(atom.element.name) if atom.element.name.upper() in {"N", "O", "S", "FE", "NI", "P"} else base_color
        ax.scatter([p[0]], [p[1]], [p[2]], s=sphere_size, c=[col], edgecolors="none", depthshade=True)


def style_3d_axis(ax, points: np.ndarray, elev: float, azim: float, zoom: float = 1.0):
    ax.set_proj_type("ortho")
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    mins = points.min(axis=0)
    maxs = points.max(axis=0)
    mid = (mins + maxs) / 2
    span = (maxs - mins).max() / (2 * zoom)
    ax.set_xlim(mid[0] - span, mid[0] + span)
    ax.set_ylim(mid[1] - span, mid[1] + span)
    ax.set_zlim(mid[2] - span, mid[2] + span)
    ax.set_box_aspect((1, 1, 1))


def projected_annotation(ax, xyz, text, xytext, color, fontsize=7.3):
    x2, y2, _ = proj3d.proj_transform(xyz[0], xyz[1], xyz[2], ax.get_proj())
    ax.annotate(
        text, xy=(x2, y2), xycoords="data", xytext=xytext, textcoords="axes fraction",
        ha="center", va="center", fontsize=fontsize, fontweight="bold", color=color,
        arrowprops=dict(arrowstyle="-", color=color, lw=0.8, shrinkA=2, shrinkB=2),
        bbox=dict(boxstyle="round,pad=0.13", fc="white", ec="none", alpha=0.88),
    )


def render_ptm_full(project: Path, data):
    structure, model, chain, rmap, residues, coords, center, basis, transformed = data
    ss = load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fig = plt.figure(figsize=(8.1, 5.0), dpi=220)
    ax = fig.add_subplot(111, projection="3d")
    add_protein_cartoon(ax, residues, ss, center, basis)
    for n in PTM_POSITIONS:
        col = COLORS["purple"] if n == 452 else COLORS["gold"]
        add_residue_sticks(ax, rmap[n], center, basis, col, linewidth=2.4, sphere_size=16)
        p = transform_points(ca_xyz(rmap[n])[None, :], center, basis)[0]
        ax.scatter([p[0]], [p[1]], [p[2]], s=42, c=[col], edgecolors="white", linewidths=0.6, depthshade=True)
    # Both F430 cofactors are retained to preserve the experimentally resolved spatial context.
    for ch_id, resnum in [("A", 700), ("D", 800)]:
        rr = {r.seqid.num: r for r in model[ch_id]}.get(resnum)
        if rr is not None:
            add_ligand_sticks(ax, rr, center, basis)
    style_3d_axis(ax, transformed, elev=30, azim=315, zoom=1.10)
    fig.canvas.draw()
    # Manually spaced callouts after true-coordinate projection.
    label_pos = {
        257: (0.19, 0.88), 271: (0.48, 0.94), 400: (0.82, 0.82),
        445: (0.84, 0.39), 450: (0.60, 0.13), 452: (0.28, 0.16),
    }
    for n in PTM_POSITIONS:
        p = transform_points(ca_xyz(rmap[n])[None, :], center, basis)[0]
        projected_annotation(ax, p, PTM_LABELS[n], label_pos[n], COLORS["purple"] if n == 452 else "#9A5D13", fontsize=7.5)
    ax.text2D(0.03, 0.04, "Experimental structure: 1MRO, McrA chain A", transform=ax.transAxes,
              fontsize=7.2, color="#6F7479")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    out = project / "outputs/real3D/Figure3a_1MRO_PTM_map_real_v01.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.01)
    plt.close(fig)
    return out


def render_fixed_full(project: Path, data):
    structure, model, chain, rmap, residues, coords, center, basis, transformed = data
    ss = load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fixed = pd.read_csv(project / "source_data/Figure5c_fixed_differences_structure_map_v01.tsv", sep="\t")
    mapped = fixed[fixed.mapped_to_1MRO.astype(bool)].copy()
    fig = plt.figure(figsize=(6.7, 5.0), dpi=220)
    ax = fig.add_subplot(111, projection="3d")
    add_protein_cartoon(ax, residues, ss, center, basis)
    groups = [
        (mapped[~mapped.within_10_columns_of_PTM.astype(bool)], COLORS["other"], 18),
        (mapped[mapped.within_10_columns_of_PTM.astype(bool) & ~mapped.within_5_columns_of_PTM.astype(bool)], COLORS["gold"], 38),
        (mapped[mapped.within_5_columns_of_PTM.astype(bool)], COLORS["red"], 52),
    ]
    for df, col, size in groups:
        pts = []
        for v in df.PDB_auth_position.dropna():
            n = int(round(float(v)))
            if n in rmap and any(a.name.strip() == "CA" for a in rmap[n]):
                pts.append(ca_xyz(rmap[n]))
        if pts:
            tp = transform_points(np.asarray(pts), center, basis)
            ax.scatter(tp[:, 0], tp[:, 1], tp[:, 2], s=size, c=col, edgecolors="white", linewidths=0.45,
                       depthshade=True, alpha=0.98)
    for ch_id, resnum in [("A", 700), ("D", 800)]:
        rr = {r.seqid.num: r for r in model[ch_id]}.get(resnum)
        if rr is not None:
            add_ligand_sticks(ax, rr, center, basis, linewidth=1.0, sphere_size=5)
    style_3d_axis(ax, transformed, elev=30, azim=315, zoom=1.10)
    ax.text2D(0.03, 0.04, "66 mapped substitutions on experimental McrA coordinates", transform=ax.transAxes,
              fontsize=7.3, color="#6F7479")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    out = project / "outputs/real3D/Figure3c_1MRO_fixed_differences_real_v01.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.01)
    plt.close(fig)
    return out


def render_ptm_regions(project: Path, data):
    """High-resolution supporting render with two spatially honest PTM regions."""
    structure, model, chain, rmap, residues, coords, center, basis, transformed = data
    ss = load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fig = plt.figure(figsize=(10, 5.3), dpi=220)
    axes = [fig.add_subplot(1, 3, i + 1, projection="3d") for i in range(3)]
    # Full fold
    add_protein_cartoon(axes[0], residues, ss, center, basis)
    for n in PTM_POSITIONS:
        col = COLORS["purple"] if n == 452 else COLORS["gold"]
        add_residue_sticks(axes[0], rmap[n], center, basis, col, linewidth=1.8, sphere_size=10)
    style_3d_axis(axes[0], transformed, 30, 315, 1.02)
    axes[0].text2D(0.04, 0.94, "Full McrA fold", transform=axes[0].transAxes, fontsize=9, fontweight="bold")

    groups = [([257, 271], "N-terminal PTM region"), ([400, 445, 450, 452], "C-terminal PTM region")]
    for ax, (group, title) in zip(axes[1:], groups):
        # Show a transparent local backbone envelope around residues within 18 A of selected group.
        selected_xyz = np.array([ca_xyz(rmap[n]) for n in group])
        centroid = selected_xyz.mean(axis=0)
        local = [r for r in residues if np.min(np.linalg.norm(ca_xyz(r)[None, :] - selected_xyz, axis=1)) < 18.0]
        add_protein_cartoon(ax, local, ss, center, basis, alpha=0.35)
        for n in group:
            col = COLORS["purple"] if n == 452 else COLORS["gold"]
            add_residue_sticks(ax, rmap[n], center, basis, col, linewidth=3.0, sphere_size=22)
            p = transform_points(ca_xyz(rmap[n])[None, :], center, basis)[0]
            ax.text(p[0], p[1], p[2] + 1.5, PTM_LABELS[n], color=col if n == 452 else "#8B5716", fontsize=7.2)
        local_points = transform_points(np.array([ca_xyz(r) for r in local]), center, basis)
        style_3d_axis(ax, local_points, 28, 315, 1.35)
        ax.text2D(0.04, 0.94, title, transform=ax.transAxes, fontsize=9, fontweight="bold")
    fig.subplots_adjust(left=0.01, right=0.995, bottom=0.01, top=0.99, wspace=0.0)
    out = project / "outputs/real3D/Figure3a_1MRO_PTM_regions_real_v01.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    return out



def render_ptm_clean(project: Path, data):
    """Landscape render for direct placement in the main Figure 3 panel.

    Coordinates, residue atoms and labels are derived from the deposited 1MRO
    mmCIF; only the viewing projection and annotation placement are graphical.
    """
    structure, model, chain, rmap, residues, coords, center, basis, transformed = data
    ss = load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fig = plt.figure(figsize=(7.8, 3.9), dpi=240)
    ax = fig.add_subplot(111, projection="3d")
    add_protein_cartoon(ax, residues, ss, center, basis)
    for n in PTM_POSITIONS:
        col = COLORS["purple"] if n == 452 else COLORS["gold"]
        add_residue_sticks(ax, rmap[n], center, basis, col, linewidth=2.7, sphere_size=18)
        p = transform_points(ca_xyz(rmap[n])[None, :], center, basis)[0]
        ax.scatter([p[0]], [p[1]], [p[2]], s=48, c=[col], edgecolors="white", linewidths=0.65, depthshade=True)
    for ch_id, resnum in [("A", 700), ("D", 800)]:
        rr = {r.seqid.num: r for r in model[ch_id]}.get(resnum)
        if rr is not None:
            add_ligand_sticks(ax, rr, center, basis, linewidth=1.25, sphere_size=7)
    style_3d_axis(ax, transformed, elev=30, azim=315, zoom=1.30)
    fig.canvas.draw()
    # Compact numeric labels remain readable after placement in the composite figure.
    label_pos = {
        257: (0.17, 0.78), 271: (0.40, 0.91), 400: (0.80, 0.75),
        445: (0.82, 0.37), 450: (0.62, 0.10), 452: (0.28, 0.14),
    }
    for n in PTM_POSITIONS:
        p = transform_points(ca_xyz(rmap[n])[None, :], center, basis)[0]
        projected_annotation(
            ax, p, str(n), label_pos[n],
            COLORS["purple"] if n == 452 else "#9A5D13", fontsize=9.0,
        )
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    outbase = project / "outputs/structure_renders/Figure5a_1MRO_PTM_map_real3D_v01"
    fig.savefig(outbase.with_suffix(".png"), dpi=450)
    plt.close(fig)
    return outbase.with_suffix(".png")


def render_fixed_clean(project: Path, data):
    """Landscape, coordinate-faithful map of lineage-fixed substitutions."""
    structure, model, chain, rmap, residues, coords, center, basis, transformed = data
    ss = load_secondary_structure(project / "inputs/1MRO_experimental_coordinates_v01.cif")
    fixed = pd.read_csv(project / "source_data/Figure5c_fixed_differences_structure_map_v01.tsv", sep="\t")
    mapped = fixed[fixed.mapped_to_1MRO.astype(bool)].copy()
    fig = plt.figure(figsize=(7.8, 4.1), dpi=240)
    ax = fig.add_subplot(111, projection="3d")
    add_protein_cartoon(ax, residues, ss, center, basis)
    groups = [
        (mapped[~mapped.within_10_columns_of_PTM.astype(bool)], COLORS["other"], 30),
        (mapped[mapped.within_10_columns_of_PTM.astype(bool) & ~mapped.within_5_columns_of_PTM.astype(bool)], COLORS["gold"], 54),
        (mapped[mapped.within_5_columns_of_PTM.astype(bool)], COLORS["red"], 72),
    ]
    for df, col, size in groups:
        pts = []
        for v in df.PDB_auth_position.dropna():
            n = int(round(float(v)))
            if n in rmap and any(a.name.strip() == "CA" for a in rmap[n]):
                pts.append(ca_xyz(rmap[n]))
        if pts:
            tp = transform_points(np.asarray(pts), center, basis)
            ax.scatter(
                tp[:, 0], tp[:, 1], tp[:, 2], s=size, c=col,
                edgecolors="white", linewidths=0.55, depthshade=True, alpha=0.99,
            )
    style_3d_axis(ax, transformed, elev=30, azim=315, zoom=1.30)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    outbase = project / "outputs/structure_renders/Figure5c_1MRO_fixed_differences_real3D_v01"
    fig.savefig(outbase.with_suffix(".png"), dpi=450)
    plt.close(fig)
    return outbase.with_suffix(".png")

def write_coordinate_audit(project: Path, data) -> None:
    structure, model, chain, rmap, residues, coords, center, basis, transformed = data
    rows = []
    f430_centroids = {}
    for ch_id, resnum in [("A", 700), ("D", 800)]:
        rr = {r.seqid.num: r for r in model[ch_id]}.get(resnum)
        if rr is not None:
            atoms = np.array([atom_xyz(a) for a in rr if a.element.name.upper() != "H"])
            f430_centroids[f"F430_{ch_id}"] = atoms.mean(axis=0)
    for n in PTM_POSITIONS:
        r = rmap[n]
        p = ca_xyz(r)
        row = {"chain": "A", "PDB_auth_position": n, "residue_name": r.name,
               "CA_x": p[0], "CA_y": p[1], "CA_z": p[2]}
        for key, c in f430_centroids.items():
            row[f"distance_CA_to_{key}_centroid_A"] = float(np.linalg.norm(p - c))
        rows.append(row)
    pd.DataFrame(rows).to_csv(project / "QA/Figure5_1MRO_PTM_coordinate_audit_v01.tsv", sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Render Figure 5 panels from true 1MRO coordinates")
    parser.add_argument("--project-dir", type=Path, required=True)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    setup_style()
    cif = project / "inputs/1MRO_experimental_coordinates_v01.cif"
    if not cif.exists():
        raise FileNotFoundError(cif)
    data = prepare_structure(cif)
    write_coordinate_audit(project, data)
    outputs = [
        render_ptm_clean(project, data),
        render_fixed_clean(project, data),
    ]
    for out in outputs:
        print(out)


if __name__ == "__main__":
    main()
