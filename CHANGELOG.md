# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[semantic versioning](https://semver.org/).

## [Unreleased]

## [1.2.0] - 2026-12-11

### Added

- `filtration: rips` on point clouds in any dimension and on distance matrices. New input formats, detected by the
  first line and read by strict readers (`include/cloud.hpp`, `src/cloud.cpp`): `# format: points 1` (keys `n`, `dim`,
  free provenance lines, then `n` rows of `dim` numbers) and `# format: distances 1` (key `n`, provenance lines, then
  the `n` x `n` matrix; symmetry and zero diagonal checked within 1e-9 times the largest entry, negative entries
  rejected). Neither admits `nan` or `inf`. Up to 20000 points.
- Same semantics as the other `rips`: radius = half the edge length, `max_radius` keeps edges up to twice that. For
  clouds and matrices `max_radius: 0` (the default) keeps every edge, and `min_persistence` only sets the
  `h0_n_above`, `h1_n_above` columns of the summary (no bar is dropped).
- H0 is always complete: the single-linkage merge heights from a minimum spanning tree of the whole graph (Prim),
  independent of `max_radius`; one essential class. H1 with GUDHI's Ripser (`gudhi/ripser.h`, implicit coboundaries):
  2000 points in R^240 take 0.3 to 2.2 s and 70 to 330 MB with any `max_radius`, 3000 points in R^300 about 4 to 6 s and
  0.6 GB with all edges. Without that header the build falls back to GUDHI's Simplex_tree (about 300 bytes per triangle),
  which is also the reference of the tests.
- `bars.csv` without position columns, `betti.csv` filled (Betti numbers of the Rips complex at r = 0 and at every
  radius where a bar is born or dies, increasing), `summary.csv` with `format` `points-rips` or `distances-rips`,
  `nx` = n, `ny` = dim (0 for a matrix). No new columns.
- Python: `p2d.write_points`, `p2d.write_distances`, `p2d.read_points`, `p2d.read_distances`.
- Tests: hand-computed clouds (two clusters in R^8, regular polygons in R^7 against the closed form of H1 and the
  essential loop under truncation), points against distances bit for bit, permutation and reflection invariance,
  Ripser against the Simplex_tree engine on a lattice with ties and against `rips_persistence` on random planar
  points, the strict readers and the writer; `tests/test_cloud_crosscheck.py` (ctest `persistence2D_cloud_crosscheck`,
  skipped without SciPy): H0 deaths against the single-linkage heights of `scipy.cluster.hierarchy` and beta0 against
  `connected_components` on 10 clouds of 200 points in R^50; end-to-end checks in `tests/test_cli.py`.
- The `describe` line of `rips` records `min_persistence` when it is set (other `rips` runs keep the same header).

### Changed

- `betti.csv` header text mentions the point cloud case. The CSV columns do not change.

## [1.1.0] - 2026-12-08

### Added

- `filtration: field`: sublevel or superlevel persistence of a user-provided scalar field on the lattice. New input
  format, a plain-text field (first line `# format: field 1`, keys `nx`, `ny`, `pixel`, `x0`, `y0`, free provenance
  lines, then `ny` rows of `nx` numbers, the first row being the lowest y, `nan` for cells outside the domain), read
  by a strict reader (`include/field.hpp`, `src/field.cpp`).
- Parameters `field_direction` (`superlevel`, `sublevel`), `field_periodic` (`none`, `x`, `y`, `xy`) and
  `field_betti_levels` (0, or N >= 2 equally spaced thresholds for `betti.csv`).
- Top-cell construction (pixels are the top cells, a lower cell enters with the first pixel that contains it);
  non-convex domains through `nan` cells (a `nan` hole is an essential H1 class); periodic or open in each
  direction; bars in the units of the field (birth > death for superlevel) with the position of the birth and death
  pixels in physical units; Betti curves by a sweep (not by scanning the bars at every level).
- `summary.csv`: the columns `f_min`, `f_max`, `f_mean` (range and mean of the field over the domain) and
  `h0_n_above`, `h1_n_above` (finite bars with persistence > `min_persistence`; for `field`, `min_persistence` drops no
  bar), after `error`, at the end of the row, so that readers of 1.0.0 files that go by position keep working. They are
  `nan` for the other filtrations.
- Python: `p2d.write_field(path, array, pixel, x0, y0, **provenance)` and `p2d.read_field(path)`; `Bars` carries
  `x`, `y`, `xs`, `ys` when the file has them.
- Tests: hand-computed fields (a bump, two bumps and a saddle, a ring ridge, `nan` holes, notches and splits,
  periodic seams and wrapping loops, the Betti numbers of a torus, duality of superlevel and sublevel), the strict
  reader and the parameters; `tests/test_field_crosscheck.py` (ctest `persistence2D_field_crosscheck`): H0 against an
  independent union-find, the Euler characteristic against a direct cell count and every bar position, on 20 random
  smooth fields (10 masked) and five direction and boundary settings; end-to-end checks in `tests/test_cli.py`.
- `examples/field_landscape.txt` and `examples/field.in`; README section on scalar fields.

### Changed

- `summary.csv` has five more columns (see above); the existing ones keep their names and positions. Files of 1.0.0
  have the same columns without the last five.

### Fixed

- The program reported 0.4.2 in the 1.0.0 release (`project(... VERSION)` in `CMakeLists.txt` had not been updated);
  `--version` and the `#` header lines of the CSV files now carry the right version.

## [1.0.0] - 2026-12-03

- Release with DOI.

## [0.4.2] - 2026-11-15

### Fixed

- A failed write of an output file (full disk, a full `/tmp` tmpfs, a quota) is now an error, exit code 2, with
  the message `<file>: write failed (disk full?)`. Before, the file was left cut in the middle of a row and the exit
  code was 0. Found with the Rips bars of 4200 maps of 240 x 240 (about 20 GB) written to a 16 GB `/tmp`.

## [0.4.1] - 2026-11-15

### Fixed

- `rips` in a periodic direction now requires 6 `max_radius` < L instead of 4 `max_radius` < L. With edges up to
  2 `max_radius` >= L/3, three edges of the Rips complex can go round the box and fill the loops that wind around
  it (a row of 16 obstacle sites around a 16-site torus lost its loop at radius 8/3 with `max_radius: 3`).
  Parameters accepted by 0.4.0 between L/6 and L/4 are now rejected.

### Changed

- README: on lattice maps, 2 x 2 blocks of obstacles give H1 bars [1/2, sqrt(2)/2) with no free site inside; rings
  around free regions die at r >= 1.
- Tests: the loop around a periodic box stays essential up to L/6; the minimum-spanning-tree test uses
  `max_radius: 1.9` (6 x 1.9 < 12).

## [0.4.0] - 2026-11-15

### Added

- `filtration: rips` on lattice maps (PBM/PGM, chasers `.map`, text): Vietoris–Rips persistence of the obstacle
  sites (`rips_points: obstacles`, default) or of the free sites (`rips_points: free`), with the minimum image in
  both directions when `periodic: true`. `format` is the map format followed by `-rips-obstacles` or `-rips-free`.
- `PointCloud` and `point_cloud()`: the Rips code now takes a point pattern periodic in x and/or y; `.obs` files
  are the case periodic in x only.
- Tests: minimum image in y, a ring of 8 obstacles (H1 bar [1/2, 1)), free sites as the complement, periodic and
  open clouds of the same map.

### Changed

- `describe()` for `rips` also reports `rips_points`, `periodic` and `obstacle`.

## [0.3.0] - 2026-11-11

### Added

- Filtration `rips`: Vietoris–Rips persistence (H0 and H1) of the obstacle centres of a `.obs` file, by radius
  (half the edge length, the scale of `centres` and of the alpha complex), with the minimum image in x for
  `periodic_x`. New key `max_radius` (default 1.5 times the mean spacing). Bars carry positions (birth and death
  cells); H0 are the edges of the minimum spanning tree. Header-only GUDHI and Boost: default build, MIT.
- Tests: pair, minimum image, unit square, truncation, triangular lattice, H0 against Prim's spanning tree, errors;
  CLI test on `.obs`.

### Changed

- README: the continuum filtrations in every section (introduction, key table, input formats, outputs, Python
  helpers, performance, caveats, tests, roadmap, references) and a worked example, `examples/height.in` on
  `examples/pair.obs`; roadmap: Rips (default build) and then alpha-complex persistence of the centres, with CGAL as an optional dependency.

## [0.2.0] - 2026-11-11

### Added

- Continuum input: hyperGalton2D `.obs` files (format 1, `periodic_x` or `walls_x`), read by `read_obs`; the
  distance from each pixel to the exact obstacle centres is taken on a fine grid (`pixel`), periodic in x only.
- Filtration `height`: sublevel sets of y on the region a grain of diameter `grain` can reach (distance to every
  centre >= `clearance`, default R + grain/2). H0 births are the local minima of that region, the V traps
  (gravity toward -y); the persistence of each is the height the grain must climb to reach a lower basin.
- Filtration `height_exact`: the same as `height` with no pixel grid (corners and disc tops, union-find in order of
  height). One H0 bar per V trap, heights exact; it reproduces the V-trap count of hyperGalton2D `array_stats` in
  all 482 arrangements of its T1 study and runs in about a millisecond per arrangement.
- Filtration `centres`: superlevel sets of the distance to the nearest centre, dual to the alpha filtration of
  the centres (H0 here is H1 there).
- `bars.csv` gains `x,y,xs,ys` (birth and death cell positions) when a continuum filtration is used.
- Keys `pixel`, `grain`, `clearance`, `min_persistence`.
- Tests: reader, distance against brute force, a V trap with an analytic cusp and barrier, a triangular lattice
  with chambers at a/sqrt(3) dying at a/2.

### Changed

- `Bar::persistence()` is `|birth - death|`, so it also holds for sublevel (height) bars.

## [0.1.0] - 2026-11-10

First version.

### Added

- `persistence2D`: persistent homology of the free space of 2D binary maps, filtered by corridor width
  (distance to the nearest obstacle), on GUDHI periodic bitmap cubical complexes with Z2 coefficients.
- Filtrations `free` (free space only) and `signed` (continued into the obstacles by wall thickness).
- L1 (breadth-first search) and exact Euclidean (Felzenszwalb–Huttenlocher) distance transforms, periodic
  (minimum image) or open, optionally with the frame as an obstacle.
- 4-connectivity (vertex construction) and 8-connectivity (top-cell construction).
- Wrapping classes on the torus: wrap dimension of every sublevel and the percolating widths `r_wrap1`
  and `r_star`.
- Inputs: PBM (P1, P4), PGM (P2, P5, 8 and 16 bit) with dark or light obstacles, chasers `.map`, text.
- Outputs: `bars.csv`, `betti.csv`, `summary.csv` (Betti numbers, wrap dimension, bar counts, persistence
  quantiles, total persistence and persistence entropy per dimension); per-map errors do not stop a run.
- Maps processed in parallel; CMake options `P2D_NATIVE` and `P2D_STATIC` (static binary for clusters).
- Python: `scripts/p2d.py` (map and CSV readers, width field, persistence images),
  `scripts/plot_persistence.py` (four-panel figure of one map), `scripts/compare_maps.py` (maps side by
  side: map, barcode, persistence diagram, Betti curves), `scripts/make_examples.py`.
- Examples (blocks, channels, random, porous and hyperuniform maps) and their parameter files; analysis
  example in the README comparing three maps at the same obstacle fraction.
- Tests: hand-computable topology, Euler characteristic at every level of random maps, distance
  transforms against brute force, readers, and an end-to-end test of the executable and scripts.

[0.4.2]: https://github.com/manuxch/persistence2D/releases/tag/v0.4.2
[0.4.1]: https://github.com/manuxch/persistence2D/releases/tag/v0.4.1
[0.4.0]: https://github.com/manuxch/persistence2D/releases/tag/v0.4.0
[0.3.0]: https://github.com/manuxch/persistence2D/releases/tag/v0.3.0
[0.2.0]: https://github.com/manuxch/persistence2D/releases/tag/v0.2.0
[0.1.0]: https://github.com/manuxch/persistence2D/releases/tag/v0.1.0
