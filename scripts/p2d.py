"""Python helpers for persistence2D: read maps and the CSV outputs, and vectorize persistence diagrams.

Needs only NumPy. Import it from another directory with
    import sys; sys.path.insert(0, "/path/to/persistence2D/scripts"); import p2d

    grid = p2d.read_map("examples/random_phi0.40.pgm")           # bool array [y, x], True = obstacle
    bars = p2d.read_bars("results/bars.csv")                       # {file: Bars}
    b = bars["examples/random_phi0.40.pgm"]
    b.diagram(1)                                                   # (n, 2) finite (birth, death) pairs of H1
    img = p2d.persistence_image(b.diagram(0), grid=p2d.image_grid(1, 4, 0, 3, 20), sigma=0.25)

Scalar fields (filtration: field): p2d.write_field("f.txt", array, pixel=0.1, x0=0, y0=0, run="a1") writes a numpy array
[y, x] (row 0 = lowest y, nan = outside the domain) in the input format; p2d.read_field("f.txt") reads it back.

Point clouds and distance matrices (filtration: rips on `# format: points 1` / `# format: distances 1` files):
p2d.write_points("c.txt", array, run="a1") writes an (n, dim) array; p2d.write_distances("d.txt", matrix) an (n, n)
symmetric matrix; p2d.read_points / p2d.read_distances read them back as (array, header dict).
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------------------------------- maps


def _pnm_tokens(data: bytes, start: int, count: int) -> tuple[list[int], int]:
    """`count` integers of a PNM header from byte `start`, skipping whitespace and '#' comments."""
    out, i = [], start
    while len(out) < count:
        while i < len(data) and (data[i:i + 1].isspace() or data[i:i + 1] == b"#"):
            if data[i:i + 1] == b"#":
                while i < len(data) and data[i:i + 1] != b"\n":
                    i += 1
            else:
                i += 1
        j = i
        while j < len(data) and data[j:j + 1].isdigit():
            j += 1
        if j == i:
            raise ValueError("malformed PNM header")
        out.append(int(data[i:j]))
        i = j
    return out, i


def read_map(path: str | Path, obstacle: str = "dark") -> np.ndarray:
    """Reads any persistence2D input format; returns a bool array [y, x], True = obstacle.

    `obstacle` ("dark" or "light") says which PBM/PGM pixels are obstacles, as the key of the same name.
    """
    data = Path(path).read_bytes()
    magic = data[:2]
    if magic in (b"P1", b"P2", b"P4", b"P5"):
        pbm = magic in (b"P1", b"P4")
        (nx, ny), i = _pnm_tokens(data, 2, 2)
        maxval = 1
        if not pbm:
            (maxval,), i = _pnm_tokens(data, i, 1)
        if magic == b"P1":
            digits = [c for c in data[i:].decode() if c in "01"]
            dark = np.array(digits[:nx * ny], dtype=int).reshape(ny, nx) == 1
        elif magic == b"P2":
            vals = np.array(data[i:].split()[:nx * ny], dtype=int).reshape(ny, nx)
            dark = 2 * vals <= maxval
        elif magic == b"P4":
            row = (nx + 7) // 8
            raw = np.frombuffer(data, np.uint8, row * ny, i + 1).reshape(ny, row)
            dark = np.unpackbits(raw, axis=1)[:, :nx] == 1
        else:
            dtype = np.uint8 if maxval < 256 else ">u2"
            vals = np.frombuffer(data, dtype, nx * ny, i + 1).reshape(ny, nx)
            dark = 2 * vals.astype(int) <= maxval
        return dark if obstacle == "dark" else ~dark
    text = data.decode()
    if text.startswith("# chasers-map"):
        text = text.split("\n---\n", 1)[1]
    rows = []
    for line in text.splitlines():
        if line.startswith("%"):
            continue
        row = [c for c in line if not c.isspace()]
        if row:
            rows.append([c in "#1" for c in row])
    return np.array(rows, dtype=bool)


# ------------------------------------------------------------------------------------------ scalar fields

_FIELD_MAGIC = "# format: field 1"
_FIELD_RESERVED = {"format", "nx", "ny", "pixel", "x0", "y0"}


def write_field(path: str | Path, array, pixel: float, x0: float = 0.0, y0: float = 0.0, **provenance) -> None:
    """Writes a 2D array [y, x] in the `# format: field 1` input format of `filtration: field`.

    Row 0 of the array is the lowest y (the bottom edge of the image is at physical y0, the left edge at x0, and
    `pixel` is the pixel side in physical units). nan marks cells outside the domain. Extra keyword arguments are
    written as `# key: value` provenance lines (kept by the program, ignored by the computation). Values are
    written with 17 significant digits, so they read back exactly.
    """
    a = np.asarray(array, dtype=float)
    if a.ndim != 2 or min(a.shape) < 2:
        raise ValueError("the field must be a 2D array of at least 2 x 2")
    if np.isinf(a).any():
        raise ValueError("infinite values are not allowed (use nan for cells outside the domain)")
    if np.isnan(a).all():
        raise ValueError("every cell is nan")
    if not (math.isfinite(pixel) and pixel > 0 and math.isfinite(x0) and math.isfinite(y0)):
        raise ValueError("pixel must be positive and x0, y0 finite")
    lines = [_FIELD_MAGIC, f"# nx: {a.shape[1]}", f"# ny: {a.shape[0]}", f"# pixel: {pixel!r}",
             f"# x0: {float(x0)!r}", f"# y0: {float(y0)!r}"]
    for k, v in provenance.items():
        if k in _FIELD_RESERVED or ":" in k or not k.strip():
            raise ValueError(f"provenance key '{k}' is reserved or malformed")
        if "\n" in str(v):
            raise ValueError(f"provenance value of '{k}' has a newline")
        lines.append(f"# {k}: {v}")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
        np.savetxt(fh, a, fmt="%.17g")


def read_field(path: str | Path) -> tuple[np.ndarray, dict]:
    """Reads a `# format: field 1` file: (array [y, x], header dict with nx, ny, pixel, x0, y0 and provenance)."""
    meta: dict = {}
    with open(path) as fh:
        if fh.readline().strip() != _FIELD_MAGIC:
            raise ValueError(f"{path}: not a '{_FIELD_MAGIC}' file")
        for line in fh:
            if not line.startswith("#"):
                break
            if ":" in line:
                k, v = line[1:].split(":", 1)
                meta[k.strip()] = v.strip()
    a = np.loadtxt(path, comments="#", ndmin=2)
    for k in ("nx", "ny"):
        meta[k] = int(meta[k])
    for k in ("pixel", "x0", "y0"):
        meta[k] = float(meta[k])
    if a.shape != (meta["ny"], meta["nx"]):
        raise ValueError(f"{path}: {a.shape} values, header says ({meta['ny']}, {meta['nx']})")
    return a, meta


# ------------------------------------------------------------------------ point clouds, distance matrices

_POINTS_MAGIC = "# format: points 1"
_DISTANCES_MAGIC = "# format: distances 1"
_CLOUD_MAX_POINTS = 20000        # as kCloudMaxPoints in cloud.hpp: the program keeps the dense n x n matrix


def _provenance_lines(provenance: dict, reserved: set) -> list[str]:
    lines = []
    for k, v in provenance.items():
        if k in reserved or ":" in k or not k.strip() or k.startswith("#"):
            raise ValueError(f"provenance key '{k}' is reserved or malformed")
        if "\n" in str(v):
            raise ValueError(f"provenance value of '{k}' has a newline")
        lines.append(f"# {k}: {v}")
    return lines


def write_points(path: str | Path, array, **provenance) -> None:
    """Writes an (n, dim) array, one point per row, in the `# format: points 1` input format of `filtration: rips`.

    For trajectories sampled at depths y_k, the rows are the curves x_i(y_k); multiply by sqrt(dy) to get the L2
    distance of the curves. Extra keyword arguments are written as `# key: value` provenance lines (kept by the
    program, ignored by the computation; `n`, `dim` and `format` are reserved). Values are written with 17
    significant digits, so they read back exactly.
    """
    a = np.asarray(array, dtype=float)
    if a.ndim != 2 or a.shape[0] < 1 or a.shape[1] < 1:
        raise ValueError("the points must be a 2D array (n, dim) with n >= 1 and dim >= 1")
    if a.shape[0] > _CLOUD_MAX_POINTS:
        raise ValueError(f"at most {_CLOUD_MAX_POINTS} points")
    if not np.isfinite(a).all():
        raise ValueError("nan and inf are not allowed")
    lines = [_POINTS_MAGIC, f"# n: {a.shape[0]}", f"# dim: {a.shape[1]}"] + _provenance_lines(provenance, {"format", "n", "dim"})
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
        np.savetxt(fh, a, fmt="%.17g")


def write_distances(path: str | Path, matrix, **provenance) -> None:
    """Writes an (n, n) distance matrix in the `# format: distances 1` input format of `filtration: rips`.

    The matrix must be symmetric (relative tolerance 1e-9 of its largest entry, as the program checks), with a zero
    diagonal and no negative, nan or inf entry. It need not satisfy the triangle inequality. `provenance` as in
    write_points (`n` and `format` are reserved; `dim`, the dimension of the vectors the distances come from, is
    allowed). For n of a few thousand the file has n^2 numbers: prefer write_points when the points are known.
    """
    m = np.asarray(matrix, dtype=float)
    if m.ndim != 2 or m.shape[0] != m.shape[1] or m.shape[0] < 1:
        raise ValueError("the distances must be a square matrix")
    if m.shape[0] > _CLOUD_MAX_POINTS:
        raise ValueError(f"at most {_CLOUD_MAX_POINTS} points")
    if not np.isfinite(m).all():
        raise ValueError("nan and inf are not allowed")
    tol = 1e-9 * np.abs(m).max()
    if (m < 0).any():
        raise ValueError("negative distance")
    if np.abs(np.diag(m)).max() > tol:
        raise ValueError("the diagonal is not zero")
    if np.abs(m - m.T).max() > tol:
        raise ValueError("the matrix is not symmetric")
    lines = [_DISTANCES_MAGIC, f"# n: {m.shape[0]}"] + _provenance_lines(provenance, {"format", "n"})
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
        np.savetxt(fh, m, fmt="%.17g")


def _read_cloud(path: str | Path, magic: str, what: str) -> tuple[np.ndarray, dict]:
    meta: dict = {}
    with open(path) as fh:
        if fh.readline().strip() != magic:
            raise ValueError(f"{path}: not a '{magic}' file")
        for line in fh:
            if not line.startswith("#"):
                break
            if ":" in line:
                k, v = line[1:].split(":", 1)
                meta[k.strip()] = v.strip()
    a = np.loadtxt(path, comments="#", ndmin=2)
    n = int(meta["n"])
    expect = (n, int(meta["dim"])) if what == "points" else (n, n)
    if a.shape != expect:
        raise ValueError(f"{path}: {a.shape} values, header says {expect}")
    meta["n"] = n
    if "dim" in meta:
        meta["dim"] = int(meta["dim"])
    return a, meta


def read_points(path: str | Path) -> tuple[np.ndarray, dict]:
    """Reads a `# format: points 1` file: ((n, dim) array, header dict with n, dim and the provenance)."""
    return _read_cloud(path, _POINTS_MAGIC, "points")


def read_distances(path: str | Path) -> tuple[np.ndarray, dict]:
    """Reads a `# format: distances 1` file: ((n, n) array, header dict with n and the provenance)."""
    return _read_cloud(path, _DISTANCES_MAGIC, "distances")


# ---------------------------------------------------------------------------------------------- CSV files


def _rows(path: str | Path):
    with open(path, newline="") as fh:
        yield from csv.DictReader(line for line in fh if not line.startswith("#"))


@dataclass
class Bars:
    """Persistence intervals of one map (columns of bars.csv)."""
    dim: np.ndarray
    birth: np.ndarray
    death: np.ndarray        # inf for essential classes
    essential: np.ndarray    # bool
    wraps: np.ndarray        # bool
    # Continuum and field filtrations only: position of the birth cell and of the death cell (nan if essential).
    x: np.ndarray | None = None
    y: np.ndarray | None = None
    xs: np.ndarray | None = None
    ys: np.ndarray | None = None

    def diagram(self, dim: int, essential: bool = False) -> np.ndarray:
        """(n, 2) array of (birth, death) of dimension `dim`: finite bars, or essential ones (death = inf)."""
        m = (self.dim == dim) & (self.essential == essential)
        return np.column_stack([self.birth[m], self.death[m]])


def read_bars(path: str | Path) -> dict[str, Bars]:
    cols: dict[str, dict[str, list]] = {}
    for r in _rows(path):
        c = cols.setdefault(r["file"], {k: [] for k in ("dim", "birth", "death", "essential", "wraps")})
        c["dim"].append(int(r["dim"]))
        c["birth"].append(float(r["birth"]))
        c["death"].append(float(r["death"]))
        c["essential"].append(r["essential"] == "1")
        c["wraps"].append(r["wraps"] == "1")
        for k in ("x", "y", "xs", "ys"):
            if k in r:
                c.setdefault(k, []).append(float(r[k]))
    return {f: Bars(**{k: np.array(v) for k, v in c.items()}) for f, c in cols.items()}


def read_betti(path: str | Path) -> dict[str, dict[str, np.ndarray]]:
    """{file: {"r", "beta0", "beta1", "wraps"}}, r in the order of the file (decreasing for the width filtrations, increasing for point clouds)."""
    out: dict[str, dict[str, list]] = {}
    for r in _rows(path):
        c = out.setdefault(r["file"], {"r": [], "beta0": [], "beta1": [], "wraps": []})
        c["r"].append(float(r["r"]))
        for k in ("beta0", "beta1", "wraps"):
            c[k].append(int(r[k]))
    return {f: {k: np.array(v) for k, v in c.items()} for f, c in out.items()}


def read_summary(path: str | Path) -> list[dict]:
    """One dict per map; numeric columns as float (nan where empty), file/format/error as strings."""
    rows = []
    for r in _rows(path):
        d = {}
        for k, v in r.items():
            if k in ("file", "format", "error"):
                d[k] = v
            else:
                d[k] = float(v) if v not in ("", None) else math.nan
        rows.append(d)
    return rows


# --------------------------------------------------------------------------------------- vectorization


def image_grid(b_min: float, b_max: float, p_min: float, p_max: float, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Pixel centres of an n x n persistence image over birth in [b_min, b_max], persistence in [p_min, p_max]."""
    return np.linspace(b_min, b_max, n), np.linspace(p_min, p_max, n)


def persistence_image(diagram: np.ndarray, grid: tuple[np.ndarray, np.ndarray], sigma: float,
                      weight: str = "linear") -> np.ndarray:
    """Persistence image (Adams et al., JMLR 18(8), 2017) of finite (birth, death) pairs.

    In this superlevel filtration birth > death, so each pair maps to (birth, persistence = birth - death).
    Each point adds a Gaussian of width `sigma` weighted by its persistence (`linear`, the usual choice,
    which makes the image continuous in the diagram) or by 1 (`none`). The result is sampled at the pixel
    centres of `grid` (not integrated over pixels), shape (n_persistence, n_birth).
    """
    births, pers = grid
    if len(diagram) == 0:
        return np.zeros((len(pers), len(births)))
    b = diagram[:, 0]
    p = diagram[:, 0] - diagram[:, 1]
    w = p if weight == "linear" else np.ones_like(p)
    gb = np.exp(-((births[None, :] - b[:, None]) ** 2) / (2 * sigma**2))   # (points, n_birth)
    gp = np.exp(-((pers[None, :] - p[:, None]) ** 2) / (2 * sigma**2))     # (points, n_pers)
    return np.einsum("i,ip,ib->pb", w, gp, gb) / (2 * math.pi * sigma**2)



# ------------------------------------------------------------------------------------------ width field


def _distance_to(sources: np.ndarray, periodic: bool, metric: str) -> np.ndarray:
    """Distance from every site to the nearest True site of `sources` (inf if there is none)."""
    ny, nx = sources.shape
    if metric == "l1":  # breadth-first layers of the 4-neighbour lattice
        d = np.where(sources, 0.0, np.inf)
        front, step = sources.copy(), 0
        while front.any():
            step += 1
            grow = np.zeros_like(front)
            for axis, shift in ((0, 1), (0, -1), (1, 1), (1, -1)):
                rolled = np.roll(front, shift, axis=axis)
                if not periodic:  # drop the row or column that wrapped around
                    idx = [slice(None)] * 2
                    idx[axis] = 0 if shift == 1 else -1
                    rolled[tuple(idx)] = False
                grow |= rolled
            front = grow & np.isinf(d)
            d[front] = step
        return d
    sy, sx = np.nonzero(sources)
    yy, xx = np.mgrid[0:ny, 0:nx]
    d2 = np.full((ny, nx), np.inf)
    for start in range(0, len(sy), 256):  # brute force in chunks of sources
        dx = np.abs(xx[None] - sx[start:start + 256, None, None])
        dy = np.abs(yy[None] - sy[start:start + 256, None, None])
        if periodic:
            dx, dy = np.minimum(dx, nx - dx), np.minimum(dy, ny - dy)
        d2 = np.minimum(d2, (dx**2 + dy**2).min(axis=0))
    return np.sqrt(d2)


def width_field(obstacle: np.ndarray, periodic: bool = True, metric: str = "l1", signed: bool = False) -> np.ndarray:
    """Corridor width w on the free sites, as persistence2D computes it (without boundary_obstacle).

    On obstacles: 0, or minus the wall thickness (distance to the nearest free site) if `signed`.
    The L2 transform is brute force, meant for display of maps up to a few hundred sites a side.
    """
    w = _distance_to(obstacle, periodic, metric)
    w[np.isinf(w)] = 1.0
    if signed:
        d = _distance_to(~obstacle, periodic, metric)
        w = np.where(obstacle, -np.where(np.isinf(d), 1.0, d), w)
    else:
        w = np.where(obstacle, 0.0, w)
    return w
