import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
GROUPS = ("Leg", "Brace", "Crossbar")
INFLUENCES = ("My0", "My45", "Mz")


def sections(panel):
    wall = 0.030 if panel <= 2 else 0.026 if panel <= 4 else 0.022
    return ((1.100, wall), (0.325, 0.009), (0.203, 0.006))


def lattice():
    points, members = [], []

    def square(z):
        r = 8.5 / np.sqrt(2)
        ids = list(range(len(points), len(points) + 4))
        points.extend([(r, r, z), (-r, r, z), (-r, -r, z), (r, -r, z)])
        return ids

    levels = [square(j * 11.7) for j in range(8)]
    for p in range(1, 8):
        a, b, mid = levels[p - 1], levels[p], square((p - 0.5) * 11.7)
        for j in range(4):
            members.append((p, 0, a[j], mid[j]))
            members.append((p, 0, mid[j], b[j]))
        for j in range(4):
            k = (j + 1) % 4
            c = len(points)
            points.append((np.array(points[mid[j]]) + points[mid[k]]) / 2)
            members.extend((p, 1, c, n) for n in (a[j], a[k], b[j], b[k]))
            members.extend((p, 2, c, n) for n in (mid[j], mid[k]))
    return np.array(points), members, levels[0], levels[-1]


def element(xi, xj, diameter, wall, released):
    E = 206e9
    G = E / 2.6
    length = np.linalg.norm(xj - xi)
    axis = (xj - xi) / length
    area = np.pi * (diameter**2 - (diameter - 2 * wall)**2) / 4
    I = np.pi * (diameter**4 - (diameter - 2 * wall)**4) / 64
    if released:
        normal = np.array([xi[0], xi[1], 0.0])
        ey = np.cross(normal, axis)
        ey /= np.linalg.norm(ey)
    else:
        ey = np.array([0.0, 1.0, 0.0])
    rotation = np.vstack((axis, ey, np.cross(axis, ey)))
    transform = np.kron(np.eye(4), rotation)
    K = np.zeros((12, 12))
    pair = np.array([[1.0, -1.0], [-1.0, 1.0]])
    K[np.ix_([0, 6], [0, 6])] = E * area / length * pair
    K[np.ix_([3, 9], [3, 9])] = G * 2 * I / length * pair
    for dofs, t in (([1, 5, 7, 11], length), ([2, 4, 8, 10], -length)):
        K[np.ix_(dofs, dofs)] = E * I / length**3 * np.array([
            [12, 6*t, -12, 6*t],
            [6*t, 4*t*t, -6*t, 2*t*t],
            [-12, -6*t, 12, -6*t],
            [6*t, 2*t*t, -6*t, 4*t*t],
        ])
    if released:
        K -= np.outer(K[:, 10], K[10, :]) / K[10, 10]
    return K, transform, area, diameter / (2 * I)


def solve():
    xyz, pieces, fixed, tied = lattice()
    n = 6 * len(xyz)
    K = np.zeros((n, n))
    cache = []
    for p, g, i, j in pieces:
        ids = np.r_[6*i:6*i+6, 6*j:6*j+6]
        k, R, area, inv_z = element(xyz[i], xyz[j], *sections(p)[g], g != 0)
        K[np.ix_(ids, ids)] += R.T @ k @ R
        cache.append((ids, k @ R, area, inv_z))

    free = [i for i in range(len(xyz)) if i not in fixed + tied]
    T = np.zeros((n, 6 * len(free) + 6))
    for j, i in enumerate(free):
        T[6*i:6*i+6, 6*j:6*j+6] = np.eye(6)
    for i in tied:
        x, y, z = xyz[i] - np.array([0.0, 0.0, 87.5])
        T[6*i:6*i+6, -6:] = np.eye(6)
        T[6*i:6*i+3, -3:] = [[0, z, -y], [-z, 0, x], [y, -x, 0]]
    loads = np.zeros((T.shape[1], 3))
    h = 1 / np.sqrt(2)
    loads[-3:, :] = [[0, -h, 0], [1, h, 0], [0, 0, 1]]
    u = T @ np.linalg.solve(T.T @ K @ T, loads)
    for num, ((p, g, _, _), (ids, force, area, inv_z)) in enumerate(
            zip(pieces, cache), start=1):
        end = (force @ u[ids]).reshape(2, 6, 3)
        normal = np.abs(end[:, 0]) / area + inv_z * np.hypot(end[:, 4], end[:, 5])
        yield num, p, GROUPS[g], *normal.max(axis=0)


def demand(cubic, quintic):
    lo = 0.0
    hi = (2 * cubic)**(1/3) + (2 * quintic)**(1/5)
    for _ in range(60):
        f = 0.5 * (lo + hi)
        if cubic / f**3 + quintic / f**5 > 0.5:
            lo = f
        else:
            hi = f
    return hi


def read(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def save(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        for row in rows:
            writer.writerow([f"{v:.15g}" if isinstance(v, float) else v for v in row])


def main(destination):
    destination.mkdir(parents=True, exist_ok=False)
    cols = ["Piece", "Panel", "Group"] + [s + "_Pa_per_Nm" for s in INFLUENCES]
    values = list(solve())
    save(destination / "unit_moments.csv", cols, values)
    maxima = []
    for row in read("branch_coefficients.csv"):
        f = demand(float(row["Cubic_MPa3"]), float(row["Quintic_MPa5"]))
        maxima.append((row["Panel"], row["Group"], row["ControllingPiece"], f))
    save(destination / "group_demands.csv",
         ["Panel", "Group", "ControllingPiece", "Required_MPa"], maxima)
    ref = read("beam_unit_moments.csv")
    assert len(ref) == len(values) == 224
    for row, (piece, panel, group, *u) in zip(ref, values):
        assert (int(row["Piece"]), int(row["Panel"]), row["Group"]) == (piece, panel, group)
    beam = np.array([[float(row[s]) for s in cols[3:]] for row in ref])
    condensed = np.array([row[3:] for row in values])
    error = np.abs(beam - condensed)
    save(destination / "moment_comparison.csv",
         ["Channel", "BeamPeak_Pa_per_Nm", "MaximumAbsoluteDifference_Pa_per_Nm"],
         zip(INFLUENCES, beam.max(axis=0), error.max(axis=0)))
    panels = read("panel_demands.csv")
    for panel, group, piece, f in maxima:
        sub = [row for row in panels if row["Group"] == group]
        assert sorted(int(row["Panel"]) for row in sub) == list(range(1, 8))
        peak = max(sub, key=lambda item: float(item["Required_MPa"]))
        assert peak["Panel"] == panel and peak["ControllingPiece"] == piece
        assert np.isclose(f, float(peak["Required_MPa"]), rtol=1e-12, atol=0)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Specify a new directory for the calculated tables.")
    main(Path(sys.argv[1]))
