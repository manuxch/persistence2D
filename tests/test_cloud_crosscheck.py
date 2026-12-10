#!/usr/bin/env python3
"""Independent cross-check of `filtration: rips` on point clouds and distance matrices (run by ctest):

  python3 tests/test_cloud_crosscheck.py build/persistence2D scripts

On 10 random clouds of 200 points in R^50 (seeded generator, seeds 1..10) it compares the executable with SciPy:

  * the finite H0 deaths, times 2, are the single-linkage merge heights of scipy.cluster.hierarchy.linkage (method
    'single'), and there is one essential H0 class (the radius of the bars is half the edge length);
  * the same for the distance matrix of the cloud, written with p2d.write_distances;
  * beta0 of betti.csv at 30 radii equals the number of connected components of the graph of the pairs closer
    than 2 r (scipy.sparse.csgraph.connected_components);
  * H0 does not depend on max_radius, and the diagrams of the points and of the distances are the same.

Exit code 77 (skipped for ctest) if SciPy is not installed.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

try:
    from scipy.cluster.hierarchy import linkage
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial.distance import pdist, squareform
except ImportError:
    print("SciPy is not installed: skipped")
    sys.exit(77)

binary = Path(sys.argv[1]).resolve()
scripts = Path(sys.argv[2]).resolve()
sys.path.insert(0, str(scripts))
import p2d  # noqa: E402

failures = 0


def check(ok: bool, what: str) -> None:
    global failures
    print(("  ok   " if ok else "  FAIL ") + what)
    failures += not ok


def run(tmp: Path, params: str, *files: Path) -> subprocess.CompletedProcess:
    (tmp / "p.in").write_text(params)
    return subprocess.run([str(binary), str(tmp / "p.in"), *map(str, files)], cwd=tmp, capture_output=True, text=True)


N, DIM, CLOUDS = 200, 50, 10
with tempfile.TemporaryDirectory(prefix="p2d_cloud_") as t:
    tmp = Path(t)
    h0_ok = h0d_ok = betti_ok = same_ok = trunc_ok = ess_ok = True
    max_dev = 0.0
    for seed in range(1, CLOUDS + 1):
        rng = np.random.default_rng(seed)
        # Gaussian clusters of random widths: heights of the single-linkage tree on several scales.
        centres = rng.normal(scale=3.0, size=(4, DIM))
        pts = centres[rng.integers(0, 4, N)] + rng.normal(scale=rng.uniform(0.3, 1.0), size=(N, DIM))
        f_pts, f_dist = tmp / f"c{seed}.txt", tmp / f"d{seed}.txt"
        p2d.write_points(f_pts, pts, seed=seed)
        d = squareform(pdist(pts))
        p2d.write_distances(f_dist, d, seed=seed)
        heights = np.sort(linkage(pdist(pts), "single")[:, 2])

        out = f"o{seed}"
        r = run(tmp, f"filtration: rips\nbars_file: {out}/bars.csv\nbetti_file: {out}/betti.csv\nsummary_file: {out}/summary.csv\n", f_pts, f_dist)
        if r.returncode != 0:
            check(False, f"seed {seed}: exit code 0 ({r.stderr.strip()})")
            continue
        bars = p2d.read_bars(tmp / out / "bars.csv")
        bp, bd = bars[str(f_pts)], bars[str(f_dist)]
        dp = np.sort(bp.diagram(0)[:, 1]) * 2
        dd = np.sort(bd.diagram(0)[:, 1]) * 2
        max_dev = max(max_dev, np.abs(dp - heights).max() / heights.max())
        h0_ok &= len(dp) == N - 1 and np.allclose(dp, heights, rtol=1e-12, atol=0) and bool(np.all(bp.diagram(0)[:, 0] == 0))
        h0d_ok &= len(dd) == N - 1 and np.allclose(dd, heights, rtol=1e-12, atol=0)
        ess_ok &= len(bp.diagram(0, essential=True)) == 1 and len(bd.diagram(0, essential=True)) == 1
        for dim in (0, 1):
            same_ok &= np.allclose(np.sort(bp.diagram(dim), axis=0), np.sort(bd.diagram(dim), axis=0), rtol=1e-12, atol=1e-12)
        same_ok &= len(bp.diagram(1, essential=True)) == len(bd.diagram(1, essential=True)) == 0

        # beta0 at 30 radii (between the sorted merge heights) against the connected components of the graph.
        betti = p2d.read_betti(tmp / out / "betti.csv")[str(f_pts)]
        for r_ in np.quantile(heights, np.linspace(0.02, 0.98, 30)) / 2 * 1.0000001:
            n_comp = connected_components(d <= 2 * r_, directed=False)[0]
            got = betti["beta0"][np.searchsorted(betti["r"], r_, side="right") - 1]
            betti_ok &= got == n_comp

        # H0 complete whatever max_radius; H1 only changes through the truncation.
        r = run(tmp, f"filtration: rips\nmax_radius: {np.quantile(heights, 0.3) / 2}\nbars_file: {out}/bars_t.csv\nbetti_file:\nsummary_file:\n", f_pts)
        bt = p2d.read_bars(tmp / out / "bars_t.csv")[str(f_pts)]
        trunc_ok &= r.returncode == 0 and np.array_equal(np.sort(bt.diagram(0)[:, 1]), np.sort(bp.diagram(0)[:, 1]))
    check(h0_ok, f"H0 deaths of the points = half the scipy single-linkage heights, {CLOUDS} clouds of {N} points in R^{DIM} (largest relative deviation {max_dev:.1e})")
    check(h0d_ok, "H0 deaths of the distance matrices = half the scipy single-linkage heights")
    check(ess_ok, "one essential H0 class per cloud")
    check(same_ok, "points and distance matrix: the same H0 and H1 diagrams, no essential H1 class")
    check(betti_ok, "beta0 of betti.csv = connected components of the graph of pairs closer than 2 r, at 30 radii per cloud")
    check(trunc_ok, "H0 identical with a truncated max_radius")

print("all checks passed" if not failures else f"{failures} check(s) failed")
sys.exit(1 if failures else 0)
