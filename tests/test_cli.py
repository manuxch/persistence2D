#!/usr/bin/env python3
"""End-to-end test of the persistence2D executable and of the Python scripts (run by ctest).

  python3 tests/test_cli.py build/persistence2D scripts
"""
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

binary = Path(sys.argv[1]).resolve()
scripts = Path(sys.argv[2]).resolve()
root = scripts.parent
examples = root / "examples"
sys.path.insert(0, str(scripts))
import p2d  # noqa: E402

failures = 0


def check(ok: bool, what: str) -> None:
    global failures
    print(("  ok   " if ok else "  FAIL ") + what)
    failures += not ok


def run(tmp: Path, params: str, *maps: Path) -> subprocess.CompletedProcess:
    (tmp / "p.in").write_text(params)
    return subprocess.run([str(binary), str(tmp / "p.in"), *map(str, maps)], cwd=tmp, capture_output=True, text=True)


with tempfile.TemporaryDirectory(prefix="p2d_cli_") as t:
    tmp = Path(t)
    print("command line")
    r = subprocess.run([str(binary), "--version"], capture_output=True, text=True)
    check(r.returncode == 0 and r.stdout.startswith("persistence2D "), "--version")
    r = subprocess.run([str(binary)], capture_output=True, text=True)
    check(r.returncode == 2 and "usage" in r.stderr, "no arguments: usage and exit code 2")
    r = run(tmp, "colour: dark\n", examples / "blocks_q16.txt")
    check(r.returncode == 2 and "unknown key" in r.stderr, "unknown key: exit code 2")
    if Path("/dev/full").exists():                      # Linux: every write fails with ENOSPC
        r = run(tmp, "bars_file: /dev/full\n", examples / "blocks_q16.txt")
        check(r.returncode == 2 and "write failed" in r.stderr, "full disk: exit code 2, not a cut file")

    print("free filtration on the example maps")
    maps = [examples / "blocks_q16.txt", examples / "channels.map", examples / "random_phi0.40.pgm"]
    r = run(tmp, "bars_file: out/bars.csv\nbetti_file: out/betti.csv\nsummary_file: out/summary.csv\n", *maps)
    check(r.returncode == 0, f"exit code 0 ({r.stderr.strip()})")
    s = {Path(row["file"]).name: row for row in p2d.read_summary(tmp / "out/summary.csv")}
    check(len(s) == 3 and all(not row["error"] for row in s.values()), "three summary rows, no errors")
    b = s["blocks_q16.txt"]
    check(b["beta0"] == 1 and b["beta1"] == 17 and b["wrap_dim"] == 2 and b["r_star"] == 6,
          "blocks: beta0 = 1, beta1 = 17, wraps twice, r* = 6 (channels 12 wide)")
    c = s["channels.map"]
    check(c["wrap_dim"] == 1 and c["r_wrap1"] == 11 and math.isnan(c["r_star"]),
          "channels: wraps once at r = 11, never in both directions")
    bars = p2d.read_bars(tmp / "out/bars.csv")
    betti = p2d.read_betti(tmp / "out/betti.csv")
    rb = bars[str(examples / "random_phi0.40.pgm")]
    rt = betti[str(examples / "random_phi0.40.pgm")]
    rr = s["random_phi0.40.pgm"]
    check(rt["beta0"][-1] == rr["beta0"] and rt["beta1"][-1] == rr["beta1"], "Betti curve ends at the summary values")
    check(int((rb.dim == 0).sum() - rb.essential[rb.dim == 0].sum()) == rr["h0_n"], "finite H0 bars = h0_n")

    print("signed filtration")
    r = run(tmp, "filtration: signed\nbars_file:\nbetti_file:\nsummary_file: signed.csv\n", examples / "channels.map")
    sc = p2d.read_summary(tmp / "signed.csv")[0]
    check(r.returncode == 0 and sc["r_star"] == -2 and sc["d_max"] == 2,
          "channels: crossing a 3-site wall gives r* = -2 (d_max = 2)")
    check(sc["r_wrap1"] == c["r_wrap1"] and sc["beta1"] == c["beta1"], "signed agrees with free for r >= 1")

    print("obstacle colour")
    r = run(tmp, "obstacle: light\nbars_file:\nbetti_file:\nsummary_file: hu.csv\n", examples / "hyperuniform_phi0.40.pgm")
    hu = p2d.read_summary(tmp / "hu.csv")[0]
    check(r.returncode == 0 and abs(hu["phi"] - 0.4) < 1e-3, "hyperuniform example read with obstacle: light (phi = 0.4)")

    print("errors")
    r = run(tmp, "bars_file:\nbetti_file:\nsummary_file: err.csv\n", examples / "blocks_q16.txt", tmp / "missing.pgm")
    rows = p2d.read_summary(tmp / "err.csv")
    check(r.returncode == 1 and len(rows) == 2 and rows[1]["error"] and not rows[0]["error"],
          "a missing map: exit code 1, error in its summary row, the other map analysed")
    # Column order: the 1.0 columns keep their positions (`error` is the 32nd), the field columns come after it.
    raw = list(csv.reader(l for l in (tmp / "err.csv").read_text().splitlines() if not l.startswith("#")))
    new5 = ["f_min", "f_max", "f_mean", "h0_n_above", "h1_n_above"]
    check(raw[0][31] == "error" and raw[0][32:] == new5 and raw[0][30] == "h1_entropy" and len(raw[0]) == 37
          and all(len(row) == 37 for row in raw) and raw[2][31] and not raw[1][31] and raw[2][32:] == [""] * 5,
          "summary.csv: error is column 32 (as in 1.0), the five field columns follow it, every row has 37 fields")

    print("Python scripts")
    for path, obstacle in ((examples / "random_phi0.40.pgm", "dark"), (examples / "hyperuniform_phi0.40.pgm", "light")):
        g = p2d.read_map(path, obstacle)
        check(g.shape == (128, 128) and abs(g.mean() - 0.4) < 0.01, f"read_map {path.name}")
    porous = p2d.read_map(examples / "porous_phi0.40.pgm")
    w = p2d.width_field(porous, True, "l2", signed=True)
    r = run(tmp, "metric: l2\nfiltration: signed\nbars_file:\nbetti_file:\nsummary_file: po.csv\n", examples / "porous_phi0.40.pgm")
    po = p2d.read_summary(tmp / "po.csv")[0]
    check(abs(w.max() - po["w_max"]) < 1e-9 and abs(-w.min() - po["d_max"]) < 1e-9,
          "width_field (Python) matches w_max and d_max of the executable")
    img = p2d.persistence_image(rb.diagram(0), p2d.image_grid(1, 3, 0, 2, 8), sigma=0.3)
    check(img.shape == (8, 8) and img.max() > 0, "persistence_image")
    try:
        import matplotlib  # noqa: F401
        out = tmp / "fig.png"
        r = subprocess.run([sys.executable, str(scripts / "plot_persistence.py"), str(examples / "blocks_q16.txt"),
                            "--binary", str(binary), "--out", str(out)], capture_output=True, text=True)
        check(r.returncode == 0 and out.stat().st_size > 10000, f"plot_persistence.py ({r.stderr.strip()[-200:]})")
        out = tmp / "cmp.png"
        r = subprocess.run([sys.executable, str(scripts / "compare_maps.py"), f"{examples / 'blocks_q16.txt'}::blocks",
                            f"{examples / 'hyperuniform_phi0.40.pgm'}:light:hu", "--binary", str(binary),
                            "--out", str(out)], capture_output=True, text=True)
        check(r.returncode == 0 and out.stat().st_size > 10000, f"compare_maps.py ({r.stderr.strip()[-200:]})")
    except ImportError:
        print("  skip plot_persistence.py and compare_maps.py (no Matplotlib)")

    print("continuum filtrations on an .obs file")
    obs = tmp / "pair.obs"
    obs.write_text("# format: 1\n# Lx: 10\n# Ly: 6\n# R: 0.2\n# boundary: periodic_x\n# n_obstacles: 2\n4.5 3\n5.5 3\n")
    r = run(tmp, "filtration: height\npixel: 0.05\nbars_file: h/bars.csv\nbetti_file:\nsummary_file: h/summary.csv\n", obs)
    check(r.returncode == 0, f"height on a .obs file ({r.stderr.strip()})")
    rows = list(csv.DictReader(l for l in (tmp / "h/bars.csv").read_text().splitlines() if not l.startswith("#")))
    trap = [x for x in rows if x["dim"] == "0" and x["essential"] == "0"]
    check(len(trap) == 1 and abs(float(trap[0]["persistence"]) - 0.21) < 0.06 and "xs" in rows[0],
          "one V trap with barrier ~ 0.21 and positions in bars.csv")
    r = run(tmp, "filtration: height_exact\nbars_file: e/bars.csv\nbetti_file:\nsummary_file:\n", obs)
    rows = list(csv.DictReader(l for l in (tmp / "e/bars.csv").read_text().splitlines() if not l.startswith("#")))
    check(r.returncode == 0 and len(rows) == 1 and abs(float(rows[0]["persistence"]) - (0.7 - 0.7 ** 2 * 0 - (0.49 - 0.25) ** 0.5)) < 1e-9,
          "height_exact: one trap, exact barrier 0.7 - sqrt(0.49 - 0.25)")
    r = run(tmp, "filtration: height\n", examples / "blocks_q16.txt")
    check(r.returncode == 1 and "needs a .obs" in r.stderr, "height on a text map is an error")
    r = run(tmp, "filtration: free\n", obs)
    check(r.returncode == 1 and "needs filtration height" in r.stderr, "an .obs file with filtration free is an error")
    r = run(tmp, "filtration: rips\nmax_radius: 1\nbars_file: r/bars.csv\nbetti_file:\nsummary_file: r/summary.csv\n", obs)
    rows = list(csv.DictReader(l for l in (tmp / "r/bars.csv").read_text().splitlines() if not l.startswith("#")))
    fin = [x for x in rows if x["essential"] == "0"]
    check(r.returncode == 0 and len(fin) == 1 and abs(float(fin[0]["persistence"]) - 0.5) < 1e-12 and abs(float(fin[0]["xs"]) - 5.0) < 1e-12,
          f"rips: one H0 bar of persistence 1/2 at the midpoint ({r.stderr.strip()})")
    summ = list(csv.DictReader(l for l in (tmp / "r/summary.csv").read_text().splitlines() if not l.startswith("#")))
    check(summ[0]["format"] == "obs-rips" and summ[0]["h0_n"] == "1" and summ[0]["h0_essential"] == "1", "rips: summary row (format obs-rips, 1 finite + 1 essential H0)")
    r = run(tmp, "filtration: rips\nmax_radius: 3\n", obs)
    check(r.returncode == 1 and "too large" in r.stderr, "rips: max_radius too large for the box is an error")
    # rips on a lattice map: 16 blocks of 4 x 4 obstacle sites, 13 sites apart; with the default radius
    # (1.5 x sqrt(64^2 / 256) = 6 < 13/2) the blocks never join: 16 essential H0, 240 finite (inside the blocks).
    r = run(tmp, "filtration: rips\nbars_file:\nbetti_file:\nsummary_file: rg.csv\n", examples / "blocks_q16.txt")
    rg = p2d.read_summary(tmp / "rg.csv")[0] if r.returncode == 0 else {}
    check(r.returncode == 0 and rg.get("format") == "text-rips-obstacles" and rg["h0_essential"] == 16 and rg["h0_n"] == 240,
          f"rips on a text map: 16 blocks stay apart, 240 finite H0 bars ({r.stderr.strip()})")
    r = run(tmp, "filtration: rips\nrips_points: free\nmax_radius: 2\nbars_file:\nbetti_file:\nsummary_file: rf.csv\n",
            examples / "blocks_q16.txt")
    rf = p2d.read_summary(tmp / "rf.csv")[0] if r.returncode == 0 else {}
    check(r.returncode == 0 and rf.get("format") == "text-rips-free" and rf["h0_essential"] == 1,
          "rips_points: free on the blocks map: the free sites form one component")

    print("scalar field (filtration: field)")
    import numpy as np
    yy, xx = np.mgrid[0:12, 0:20]
    fld = np.exp(-((xx - 5) ** 2 + (yy - 6) ** 2) / 6.0) + 0.5 * np.exp(-((xx - 14) ** 2 + (yy - 5) ** 2) / 6.0)
    fld[0, 0] = np.nan
    p2d.write_field(tmp / "bumps.txt", fld, pixel=0.1, x0=2.0, y0=1.0, run="cli-test", seed=3)
    r = run(tmp, "filtration: field\nbars_file: fb/bars.csv\nbetti_file: fb/betti.csv\nsummary_file: fb/summary.csv\n", tmp / "bumps.txt")
    check(r.returncode == 0, f"field: exit code 0 ({r.stderr.strip()})")
    fb = p2d.read_bars(tmp / "fb/bars.csv")[str(tmp / "bumps.txt")]
    fs = p2d.read_summary(tmp / "fb/summary.csv")[0]
    check(fs["format"] == "field-superlevel" and fs["n_free"] == 239 and fb.x is not None and fs["h0_essential"] == 1 and fs["h0_n"] == 1,
          "field: two bumps -> one essential and one finite H0 bar; format and n_free in the summary")
    low = fb.diagram(0)[0]
    check(low[0] > low[1] and abs(low[0] - np.nanmax(fld[:, 10:])) < 1e-15 and 0 < fs["h0_pers_max"] < 0.5,
          "field: the finite bar is born at the lower peak and dies below it (superlevel: birth > death)")
    fx = (fb.x[~fb.essential][0] - 2.0) / 0.1, (fb.y[~fb.essential][0] - 1.0) / 0.1
    check(abs(fx[0] - 14.5) <= 1 and abs(fx[1] - 5.5) <= 1, "field: birth position at the lower peak, in physical units")
    betti = p2d.read_betti(tmp / "fb/betti.csv")[str(tmp / "bumps.txt")]
    check(betti["r"][0] == np.nanmax(fld) and betti["beta0"].max() == 2 and betti["beta0"][-1] == 1, "field: betti.csv from the highest value down; beta0 = 2 at most")
    r = run(tmp, "filtration: field\nfield_direction: sublevel\nbars_file:\nbetti_file: fb/betti_sub.csv\nsummary_file: fb/summary_sub.csv\n", tmp / "bumps.txt")
    bs = p2d.read_betti(tmp / "fb/betti_sub.csv")[str(tmp / "bumps.txt")]
    check(r.returncode == 0 and bs["r"][0] == np.nanmin(fld) and np.all(np.diff(bs["r"]) > 0), "field: sublevel runs from the lowest value up")
    r = run(tmp, "filtration: free\n", tmp / "bumps.txt")
    check(r.returncode == 1 and "needs filtration field" in r.stderr, "a field file with filtration free is an error")
    r = run(tmp, "filtration: field\n", examples / "blocks_q16.txt")
    check(r.returncode == 1 and "needs a '# format: field 1' file" in r.stderr, "filtration field on a text map is an error")
    (tmp / "bad.txt").write_text("# format: field 1\n# nx: 3\n# ny: 2\n# pixel: 1\n# x0: 0\n# y0: 0\n1 2 3\n4 5\n")
    r = run(tmp, "filtration: field\nbars_file:\nbetti_file:\nsummary_file: fb/bad.csv\n", tmp / "bad.txt", tmp / "bumps.txt")
    rows = p2d.read_summary(tmp / "fb/bad.csv")
    check(r.returncode == 1 and "nx = 3" in rows[0]["error"] and not rows[1]["error"], "a malformed field: exit code 1, error in its row, the other file analysed")
    r = run(tmp, "filtration: field\nmin_persistence: 0.1\nbars_file: fe/bars.csv\nbetti_file:\nsummary_file: fe/summary.csv\n",
            examples / "field_landscape.txt")
    fe = p2d.read_summary(tmp / "fe/summary.csv")[0]
    check(r.returncode == 0 and fe["h0_n_above"] == 2 and fe["h1_n_above"] == 1 and fe["h0_essential"] == 1 and fe["h0_n"] > 2,
          "example field_landscape.txt: 2 H0 bars and 1 H1 bar above min_persistence 0.1, the pixel noise kept in the bars")
    a, meta = p2d.read_field(tmp / "bumps.txt")
    check(np.array_equal(np.isnan(a), np.isnan(fld)) and np.array_equal(a[~np.isnan(a)], fld[~np.isnan(fld)]) and meta["run"] == "cli-test"
          and meta["pixel"] == 0.1 and meta["x0"] == 2.0 and meta["nx"] == 20, "write_field / read_field round trip, provenance kept")
    for label, arr, kw in (("an all-nan array", np.full((4, 4), np.nan), {}), ("an infinite value", np.array([[1.0, np.inf], [0, 1]]), {}),
                           ("a 1D array", np.ones(5), {}), ("pixel = 0", np.ones((4, 4)), {"pixel": 0.0}),
                           ("a reserved provenance key", np.ones((4, 4)), {"nx": 3})):
        try:
            p2d.write_field(tmp / "x.txt", arr, **{"pixel": 1.0, **kw})
            check(False, f"write_field rejects {label}")
        except ValueError:
            check(True, f"write_field rejects {label}")


    print("point cloud and distance matrix (filtration: rips)")
    # Two triples of points {e0, e1, e2} and {e5, e6, e7} + 10 e4 in R^8: H0 merges at sqrt(2)/2 (x4) and sqrt(102)/2.
    pts = np.zeros((6, 8))
    for i in range(3):
        pts[i, i] = 1.0
        pts[3 + i, 4], pts[3 + i, 5 + i] = 10.0, 1.0
    p2d.write_points(tmp / "two.txt", pts, run="cli-test", dy=0.0125)
    dist = np.sqrt(((pts[:, None] - pts[None]) ** 2).sum(-1))
    p2d.write_distances(tmp / "two_d.txt", dist, dim=8, run="cli-test")
    r = run(tmp, "filtration: rips\nmin_persistence: 1\nbars_file: pc/bars.csv\nbetti_file: pc/betti.csv\nsummary_file: pc/summary.csv\n",
            tmp / "two.txt", tmp / "two_d.txt")
    check(r.returncode == 0, f"cloud: exit code 0 ({r.stderr.strip()})")
    cs = {Path(row["file"]).name: row for row in p2d.read_summary(tmp / "pc/summary.csv")}
    cb = p2d.read_bars(tmp / "pc/bars.csv")
    a, b = cs["two.txt"], cs["two_d.txt"]
    check(a["format"] == "points-rips" and b["format"] == "distances-rips" and (a["nx"], a["ny"], b["nx"], b["ny"]) == (6, 8, 6, 0),
          "cloud: formats and sizes (nx = n, ny = dim, 0 for a matrix)")
    check(a["h0_n"] == 5 and a["h0_essential"] == 1 and a["h1_n"] == 0 and a["h0_n_above"] == 1 and a["h1_n_above"] == 0 and
          math.isclose(a["h0_pers_max"], math.sqrt(102) / 2, rel_tol=1e-14) and math.isnan(a["phi"]) and a["n_free"] == 6,
          "cloud: 5 finite and 1 essential H0 bar, no H1, one bar above min_persistence 1")
    ba = cb[str(tmp / "two.txt")]
    bd = cb[str(tmp / "two_d.txt")]
    check(ba.x is None and np.array_equal(ba.diagram(0), bd.diagram(0)) and np.array_equal(ba.dim, bd.dim)
          and np.allclose(sorted(ba.diagram(0)[:, 1]), [math.sqrt(2) / 2] * 4 + [math.sqrt(102) / 2], rtol=1e-14, atol=0),
          "cloud: no position columns; points and distances give the same bars; H0 deaths are half the merge distances")
    bt = p2d.read_betti(tmp / "pc/betti.csv")[str(tmp / "two.txt")]
    check(list(bt["beta0"]) == [6, 2, 1] and list(bt["beta1"]) == [0, 0, 0] and np.all(np.diff(bt["r"]) > 0), "cloud: betti.csv increasing in r, beta0 = 6, 2, 1")
    q, meta = p2d.read_points(tmp / "two.txt")
    check(np.array_equal(q, pts) and meta["run"] == "cli-test" and meta["dy"] == "0.0125" and meta["dim"] == 8, "write_points / read_points round trip, provenance kept")
    q, meta = p2d.read_distances(tmp / "two_d.txt")
    check(np.array_equal(q, dist) and meta["dim"] == 8 and meta["n"] == 6, "write_distances / read_distances round trip")
    r = run(tmp, "filtration: free\n", tmp / "two.txt")
    check(r.returncode == 1 and "needs filtration rips" in r.stderr, "a point file with filtration free is an error")
    r = run(tmp, "filtration: height\n", tmp / "two_d.txt")
    check(r.returncode == 1 and "needs filtration rips" in r.stderr, "a distance file with filtration height is an error")
    r = run(tmp, "filtration: field\n", tmp / "two.txt")
    check(r.returncode == 1 and "needs filtration rips" in r.stderr, "a point file with filtration field is an error")
    (tmp / "badpts.txt").write_text("# format: points 1\n# n: 2\n# dim: 2\n0 0\n1 nan\n")
    (tmp / "badd.txt").write_text("# format: distances 1\n# n: 2\n0 1\n2 0\n")
    r = run(tmp, "filtration: rips\nbars_file:\nbetti_file:\nsummary_file: pc/bad.csv\n", tmp / "badpts.txt", tmp / "badd.txt", tmp / "two.txt")
    rows = p2d.read_summary(tmp / "pc/bad.csv")
    check(r.returncode == 1 and "nan and inf" in rows[0]["error"] and "not symmetric" in rows[1]["error"] and not rows[2]["error"],
          "malformed cloud files: exit code 1, error in their rows, the other file analysed")
    r = run(tmp, "filtration: rips\nmax_radius: 0.2\nbars_file: pc/b2.csv\nbetti_file:\nsummary_file: pc/s2.csv\n", tmp / "two.txt")
    s2 = p2d.read_summary(tmp / "pc/s2.csv")[0]
    check(r.returncode == 0 and s2["h0_n"] == 5 and s2["h0_essential"] == 1, "cloud: H0 is complete whatever max_radius")
    for label, fn, arr in (("write_points: nan", p2d.write_points, np.array([[0.0, np.nan]])), ("write_points: 1D", p2d.write_points, np.ones(4)),
                           ("write_distances: asymmetric", p2d.write_distances, np.array([[0, 1.0], [2.0, 0]])),
                           ("write_distances: negative", p2d.write_distances, np.array([[0, -1.0], [-1.0, 0]])),
                           ("write_distances: nonzero diagonal", p2d.write_distances, np.array([[1.0, 1.0], [1.0, 0]])),
                           ("write_distances: not square", p2d.write_distances, np.ones((2, 3)))):
        try:
            fn(tmp / "x.txt", arr)
            check(False, f"{label} is rejected")
        except ValueError:
            check(True, f"{label} is rejected")


print("all checks passed" if not failures else f"{failures} check(s) failed")
sys.exit(1 if failures else 0)
