#!/usr/bin/env python3
"""Independent cross-check of `filtration: field` (run by ctest):

  python3 tests/test_field_crosscheck.py build/persistence2D scripts

On 20 random smooth fields (the second half with nan cells, a non-convex domain), under five boundary and direction
settings, it compares the executable with code written from scratch here, which shares nothing with it:

  * H0 by a union-find over the pixels (8-neighbourhood, with wrap-around where periodic) in order of the field, with
    the elder rule: the finite bars (birth, death) and the births of the essential classes must be identical;
  * the Euler characteristic beta0 - beta1 (+ beta2 on a whole torus) of V_t at the levels of betti.csv, against a
    direct count of the vertices, edges and squares of the closed union of the pixels in V_t;
  * the position of every bar: the pixel at (x, y) has the value of the birth, the one at (xs, ys) that of the death.
"""
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

binary = Path(sys.argv[1]).resolve()
scripts = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(scripts))
import p2d  # noqa: E402

failures = 0


def check(ok: bool, what: str) -> None:
    global failures
    print(("  ok   " if ok else "  FAIL ") + what)
    failures += not ok


def smooth_field(rng, ny, nx, sigma):
    """Gaussian-filtered white noise (FFT, periodic filter), unit standard deviation."""
    ky = np.fft.fftfreq(ny)[:, None]
    kx = np.fft.fftfreq(nx)[None, :]
    filt = np.exp(-2 * (np.pi * sigma) ** 2 * (kx ** 2 + ky ** 2))
    f = np.fft.ifft2(np.fft.fft2(rng.standard_normal((ny, nx))) * filt).real
    return f / f.std()


def union_find_h0(f, periodic_x, periodic_y):
    """Finite H0 bars (birth, death) of the superlevel sets of f (nan = outside), and births of the essential classes.

    Pixels are added from the highest value down. A pixel joins the classes of its already-present neighbours
    (8-neighbourhood: pixels sharing an edge or a corner are connected); of the classes that merge, the one with
    the highest birth value survives and the others die at the value of the new pixel (elder rule).
    """
    ny, nx = f.shape
    parent = {}
    birth = {}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    order = sorted((i for i in range(nx * ny) if not math.isnan(f.flat[i])), key=lambda i: (-f.flat[i], i))
    bars = []
    for p in order:
        y, x = divmod(p, nx)
        v = f[y, x]
        roots = set()
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                if dy == 0 and dx == 0:
                    continue
                yy, xx = y + dy, x + dx
                if periodic_y:
                    yy %= ny
                elif not 0 <= yy < ny:
                    continue
                if periodic_x:
                    xx %= nx
                elif not 0 <= xx < nx:
                    continue
                q = yy * nx + xx
                if q in parent:
                    roots.add(find(q))
        parent[p] = p
        birth[p] = v
        if not roots:
            continue
        roots.add(p)
        keep = max(roots, key=lambda r: (birth[r], -r))
        for r in roots:
            if r != keep:
                if birth[r] > v:
                    bars.append((birth[r], v))
                parent[r] = keep
    ess = sorted(birth[r] for r in {find(p) for p in parent})
    return sorted(bars), ess


def euler_direct(mask, px, py):
    """vertices - edges + squares of the closed union of the selected pixels (periodic axes are tori)."""
    ny, nx = mask.shape
    P = np.pad(mask, ((1, 1), (0, 0)), mode="wrap" if py else "constant")
    P = np.pad(P, ((0, 0), (1, 1)), mode="wrap" if px else "constant")
    cy = ny if py else ny + 1      # corner rows and columns
    cx = nx if px else nx + 1
    v = P[0:cy, 0:cx] | P[0:cy, 1:cx + 1] | P[1:cy + 1, 0:cx] | P[1:cy + 1, 1:cx + 1]
    eh = P[0:cy, 1:nx + 1] | P[1:cy + 1, 1:nx + 1]
    ev = P[1:ny + 1, 0:cx] | P[1:ny + 1, 1:cx + 1]
    return int(v.sum()) - int(eh.sum()) - int(ev.sum()) + int(mask.sum())


def read_bars_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


NX, NY = 34, 28
PIXEL, X0, Y0 = 0.25, 3.5, -7.0
rng = np.random.default_rng(20261208)
fields = []
for k in range(20):
    f = smooth_field(rng, NY, NX, sigma=1.5 + 0.15 * k)
    if k >= 10:   # non-convex masked domain: a smooth region of another field, and a few isolated cells
        cut = smooth_field(rng, NY, NX, sigma=2.5) > 0.9 + 0.1 * (k - 10) * 0.2
        f = np.where(cut, np.nan, f)
        f.flat[rng.integers(0, NX * NY, 5)] = np.nan
    fields.append(f)

configs = [("superlevel", "none"), ("sublevel", "none"), ("superlevel", "x"), ("sublevel", "x"), ("superlevel", "xy")]

with tempfile.TemporaryDirectory(prefix="p2d_field_") as t:
    tmp = Path(t)
    names = []
    for k, f in enumerate(fields):
        path = tmp / f"f{k:02d}.txt"
        p2d.write_field(path, f, pixel=PIXEL, x0=X0, y0=Y0, seed=k)
        names.append(path)
    for direction, per in configs:
        tag = f"{direction}_{per}"
        (tmp / f"{tag}.in").write_text(
            f"filtration: field\nfield_direction: {direction}\nfield_periodic: {per}\n"
            f"bars_file: {tag}/bars.csv\nbetti_file: {tag}/betti.csv\nsummary_file: {tag}/summary.csv\n")
        r = subprocess.run([str(binary), str(tmp / f"{tag}.in"), *map(str, names)], cwd=tmp, capture_output=True, text=True)
        check(r.returncode == 0, f"{tag}: the executable ran ({r.stderr.strip()[:200]})")
        if r.returncode:
            continue
        px, py = per in ("x", "xy"), per == "xy"
        bars = p2d.read_bars(tmp / tag / "bars.csv")
        rows = read_bars_rows(tmp / tag / "bars.csv")
        betti = p2d.read_betti(tmp / tag / "betti.csv")
        summ = {Path(s["file"]).name: s for s in p2d.read_summary(tmp / tag / "summary.csv")}
        sign = 1.0 if direction == "superlevel" else -1.0

        h0_ok = euler_ok = pos_ok = summ_ok = True
        n_h0 = n_levels = 0
        for k, (f, path) in enumerate(zip(fields, names)):
            b = bars[str(path)]
            # H0: union-find on sign * f (the superlevel sets of sign * f are the superlevel/sublevel sets of f).
            g = sign * f
            exp_fin, exp_ess = union_find_h0(g, px, py)
            exp_fin = sorted((sign * bb, sign * dd) for bb, dd in exp_fin)
            exp_ess = sorted(sign * e for e in exp_ess)
            got_fin = sorted(map(tuple, b.diagram(0)))
            got_ess = sorted(b.diagram(0, essential=True)[:, 0])
            h0_ok &= got_fin == exp_fin and got_ess == exp_ess
            n_h0 += len(got_fin)

            # Euler characteristic at the levels of betti.csv.
            c = betti[str(path)]
            idx = np.unique(np.linspace(0, len(c["r"]) - 1, min(len(c["r"]), 150)).astype(int))
            for i in idx:
                t_ = c["r"][i]
                mask = (f >= t_) if direction == "superlevel" else (f <= t_)
                mask &= ~np.isnan(f)
                chi = euler_direct(mask, px, py)
                b2 = 1 if (px and py and mask.all()) else 0
                euler_ok &= chi == c["beta0"][i] - c["beta1"][i] + b2
                n_levels += 1
            # the last level is the whole domain
            summ_ok &= summ[path.name]["beta0"] == c["beta0"][-1] and summ[path.name]["beta1"] == c["beta1"][-1]
            summ_ok &= summ[path.name]["n_free"] == np.count_nonzero(~np.isnan(f))
            summ_ok &= summ[path.name]["f_min"] == np.nanmin(f) and summ[path.name]["f_max"] == np.nanmax(f)

        # Positions of every bar.
        for r_ in rows:
            f = fields[int(Path(r_["file"]).stem[1:])]
            i = int(math.floor((float(r_["x"]) - X0) / PIXEL)), int(math.floor((float(r_["y"]) - Y0) / PIXEL))
            pos_ok &= 0 <= i[0] < NX and 0 <= i[1] < NY and f[i[1], i[0]] == float(r_["birth"])
            if r_["essential"] == "0":
                j = int(math.floor((float(r_["xs"]) - X0) / PIXEL)), int(math.floor((float(r_["ys"]) - Y0) / PIXEL))
                pos_ok &= 0 <= j[0] < NX and 0 <= j[1] < NY and f[j[1], j[0]] == float(r_["death"])
            order_ok = float(r_["birth"]) * sign >= float(r_["death"]) * sign if r_["essential"] == "0" else True
            pos_ok &= order_ok
        check(h0_ok, f"{tag}: H0 equals the union-find on 20 fields ({n_h0} finite bars)")
        check(euler_ok, f"{tag}: beta0 - beta1 equals the direct Euler count at {n_levels} levels")
        check(pos_ok, f"{tag}: every bar position is a pixel with the birth (death) value; birth before death")
        check(summ_ok, f"{tag}: summary (n_free, f_min, f_max, final Betti numbers) agree")

print("all checks passed" if not failures else f"{failures} check(s) failed")
sys.exit(1 if failures else 0)
