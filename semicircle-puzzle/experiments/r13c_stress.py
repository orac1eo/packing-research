"""Unrounded post-analysis of active contacts. No competition candidates are generated."""

from __future__ import annotations

import json
from pathlib import Path

from r5_area import State
from r8_joint import walls
from r12_search import INITIAL, make_model

# isort: split
import numpy as np
import shapely
from scipy.linalg import null_space

from semipack.io import sha256_file


def polygon_gradients(rows: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Integrate normal velocity on oriented boundary fragments inside the other body."""
    phi = rows[:, 2, None] + np.linspace(-np.pi / 2, np.pi / 2, 4096)
    unit = np.stack((np.cos(phi), np.sin(phi)), axis=-1)
    polygons = shapely.polygons(rows[:, None, :2] + unit)
    fragments = shapely.intersection(shapely.boundary(polygons[edges[:, 0]]), polygons[edges[:, 1]])
    jac = np.zeros((len(edges), len(rows), 3))
    for k, ((i, j), segment) in enumerate(zip(edges, fragments, strict=True)):
        for part in shapely.get_parts(segment):
            coords = shapely.get_coordinates(part)
            a, b = coords[0], coords[-1]
            dx, dy = b - a
            turn = np.dot(a - b, (a + b) * 0.5 - rows[i, :2])
            jac[k, i] += (dy, -dx, turn)
        # Complete the derivative via pairwise rigid-motion invariance.
        jac[k, j] = -jac[k, i]
        dx, dy = rows[j, :2] - rows[i, :2]
        jac[k, j, 2] += dx * jac[k, i, 1] - dy * jac[k, i, 0]
    return jac


def constraints(model, perturb, scale=None):
    s = model.state
    poses = s.placements + perturb.reshape(15, 3)
    grad = polygon_gradients(poses, model.edges)
    if scale is None:
        scale = np.linalg.norm(grad[np.arange(len(grad)), model.edges[:, 0], :2], axis=1)
    contacts = grad.reshape(len(grad), -1) / scale[:, None]
    _, wall = walls(State(poses, s.center, s.radius))
    return np.vstack((np.pad(contacts, ((0, 0), (0, 3))), wall)), scale


def stresses(matrix: np.ndarray):
    """Least residual for positive force balance with normalized wall weights."""
    pose, gauge = matrix[:, :-3], matrix[:, -3:]
    base = np.linalg.lstsq(gauge.T, [0, 0, -1], rcond=None)[0]
    free = null_space(gauge.T)
    coeff = np.linalg.lstsq(pose.T @ free, -pose.T @ base, rcond=None)[0]
    return base + free @ coeff


def flexes(matrix: np.ndarray):
    """Set the center and the angle of the doubly supported piece constant."""
    gauge = np.eye(46)[5]
    augmented = np.vstack((matrix[:, [*range(45), 47]], gauge))
    return null_space(augmented)


def response(model, scale, weights, basis, step):
    """Symmetrized tangent restriction of the weighted curvature, numerical only."""
    cols = []
    for v in basis[:-1].T:
        plus, _ = constraints(model, step * v, scale)
        minus, _ = constraints(model, -step * v, scale)
        cols.append(weights @ (plus[:, :45] - minus[:, :45]) @ basis[:-1] / (2 * step))
    raw = np.array(cols)
    h = (raw + raw.T) / 2
    tilt = basis[2] - basis[11]
    restricted = null_space(tilt[None, :])
    return {
        "step": step,
        "antisymmetry": float(np.linalg.norm(raw - raw.T)),
        "eigenvalues": np.linalg.eigvalsh(h).tolist(),
        "parallel_eigenvalues": np.linalg.eigvalsh(restricted.T @ h @ restricted).tolist(),
        "weighted_curvature": h.tolist(),
    }


J = np.array([[0.0, -1.0], [1.0, 0.0]])


def edge_normal(row, q):
    """Outward normal of the unique polygon edge containing a crossing."""
    p, theta = row[:2], row[2]
    normal = np.array([np.cos(theta), np.sin(theta)])
    if abs(normal @ (q - p)) < 1e-12:
        return -normal
    offset = (np.arctan2(*(q - p)[::-1]) - theta + np.pi / 2) % (2 * np.pi)
    width = np.pi / 4095
    idx = int(np.floor(offset / width))
    if idx < 0 or idx >= 4095:
        raise ValueError("Outside the curved boundary")
    angle = theta - np.pi / 2 + (idx + 0.5) * width
    return np.array([np.cos(angle), np.sin(angle)])


def contact_hessian(u, v, fragment):
    """Differentiate the exact fragment gradients using velocities of line crossings."""
    out = np.zeros((6, 6))
    eye = np.eye(6)
    for piece in shapely.get_parts(fragment):
        coords = shapely.get_coordinates(piece)
        for q, sign in [(coords[0], 1.0), (coords[-1], -1.0)]:
            normals = np.stack([edge_normal(row, q) for row in [u, v]])
            rhs = np.zeros((2, 6))
            for i, row in enumerate([u, v]):
                rhs[i, 3 * i : 3 * i + 2] = normals[i]
                rhs[i, 3 * i + 2] = normals[i] @ J @ (q - row[:2])
            velocity = np.linalg.solve(normals, rhs)
            for i, row in enumerate([u, v]):
                base = 3 * i
                side = sign * (1 - 2 * i)
                out[base : base + 2] += side * J @ velocity
                out[base + 2] += side * (q - row[:2]) @ (velocity - eye[base : base + 2])
    return out


def analytic_response(model, scale, weights, basis):
    """Weighted second variations in the four-dimensional tangent coordinates."""
    rows = model.state.placements
    phi = rows[:, 2, None] + np.linspace(-np.pi / 2, np.pi / 2, 4096)
    polygons = shapely.polygons(rows[:, None, :2] + np.stack([np.cos(phi), np.sin(phi)], axis=-1))
    terms = []
    for k, (i, j) in enumerate(model.edges):
        frag = shapely.intersection(polygons[i].boundary, polygons[j])
        h = contact_hessian(rows[i], rows[j], frag)
        v = basis[np.r_[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]]
        terms.append(v.T @ h @ v * weights[k] / scale[k])
    for k, i in enumerate(model.wall_ids):
        n = np.array([np.cos(rows[i, 2]), np.sin(rows[i, 2])])
        sign = (1, -1)[k] if k < 2 else 0
        q = rows[i, :2] - model.state.center + sign * J @ n
        r = np.linalg.norm(q)
        radial = q / r
        vel = np.column_stack((np.eye(2), -sign * n))
        h = vel.T @ (np.eye(2) - np.outer(radial, radial)) @ vel / r
        h[2, 2] -= sign * radial @ J @ n
        v = basis[3 * i : 3 * i + 3]
        terms.append(v.T @ h @ v * weights[30 + k])
    total = sum(terms)
    eigen, modes = np.linalg.eigh((total + total.T) / 2)
    restricted = null_space((basis[2] - basis[11])[None, :])
    return {
        "symmetry_error": float(np.linalg.norm(total - total.T)),
        "eigenvalues": eigen.tolist(),
        "radius_derivative_by_mode": (basis[-1] @ modes).tolist(),
        "mode_by_variable": (basis @ modes).tolist(),
        "diagonal_contributions": [np.diag(modes.T @ term @ modes).tolist() for term in terms],
        "parallel_eigenvalues": np.linalg.eigvalsh(restricted.T @ total @ restricted).tolist(),
        "weighted_curvature": total.tolist(),
    }


def main():
    model = make_model()
    a, scale = constraints(model, np.zeros(45))
    w = stresses(a)
    basis = flexes(a)
    residual = w @ a[:, :45]
    loads = np.linalg.norm(basis[:-1], axis=1).reshape(15, 3)
    data = {
        "input": str(INITIAL),
        "input_sha256": sha256_file(INITIAL),
        "code_sha256": sha256_file(Path(__file__)),
        "pairs": model.edges.tolist(),
        "scales": scale.tolist(),
        "wall_ids": model.wall_ids.tolist(),
        "weights": w.tolist(),
        "center_radius_residual": (w @ a[:, -3:] + [0, 0, 1]).tolist(),
        "pose_residual_norm": float(np.linalg.norm(residual)),
        "singular_values": np.linalg.svd(a[:, :45], compute_uv=False).tolist(),
        "basis_dimension": basis.shape[1],
        "projector_loads": loads.tolist(),
        "max_radius_slope": float(np.linalg.norm(basis[-1])),
        "analytic": analytic_response(model, scale, w, basis),
        "curvatures": [response(model, scale, w, basis, h) for h in (1e-10, 1e-9, 1e-8)],
    }
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
