# persistence2D

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24804299.svg)](https://doi.org/10.5281/zenodo.24804299)

**Version 1.2.0** — see [CHANGELOG.md](CHANGELOG.md).

Persistent homology of the free space of two-dimensional binary maps, of continuum obstacle arrangements, of scalar fields on a lattice, and of point clouds in any dimension

`persistence2D` is a C++20 program built on [GUDHI](https://gudhi.inria.fr). It describes the **shape of the free space** of 2D binary maps: lattices of obstacles and free sites such as porous media, obstacle fields for random walkers, binarized micrographs, or hyperuniform patterns. It filters the free space by **corridor width**, the distance from each free site to the nearest obstacle, and computes the persistent homology of that filtration on a cubical complex, periodic or not:

- **H₀** gives the chambers of the free space and the width of the bottlenecks that join them.
- **H₁** gives the loops around obstacle clusters.
- **Wrapping classes** on the torus tell how wide a corridor has to be for the free space to span the system in one or both directions.

It reads PBM/PGM images, the `.map` files of the chasers simulations and plain text maps. It also works directly on **continuum obstacle arrangements** (hyperGalton2D `.obs` files: discs at real positions, no lattice), where it computes the persistent homology of the region a grain of a given size can reach, filtered by distance to the obstacles (`centres`) or by height under gravity (`height`, `height_exact`). The height filtration gives the depth of every V trap, the pocket between two obstacles where a grain comes to rest; see [Continuum arrangements](#continuum-arrangements-centres-height-and-height_exact). The same files, and the lattice maps, also give the Vietoris–Rips persistence of the obstacles as a point pattern (`rips`). Any real-valued image on the lattice (a density, a height, a probability map) can also be given as a **scalar field**, and the program computes the sublevel or superlevel persistence of the field itself (`field`, see [Scalar fields](#scalar-fields-field)). Point clouds in any dimension (for example trajectories sampled as vectors), or a matrix of distances between objects, give the Vietoris–Rips persistence of H₀ and H₁ (`rips`, see [Point clouds and distance matrices](#point-clouds-and-distance-matrices)). It processes many maps in parallel and writes three CSV files: the persistence intervals, the Betti curves, and one row of descriptors per map. Python helpers read the outputs, vectorize the diagrams and draw summary figures.

<p align="center">
  <img src="docs/figures/blocks.png" width="640" alt="Four-panel summary of the blocks example: the map, its persistence diagram, Betti curves and wrap dimension">
</p>
<p align="center"><em><code>examples/blocks_q16.txt</code>: 4 × 4 obstacles every 16 sites on a 64 × 64 torus. (a) Map, free sites shaded by corridor width <i>w</i>. (b) Persistence diagram: the 16 chambers between obstacles are born at width 12 and merge at width 6, the half-width of the channels. (c) Betti curves. (d) The free space wraps around the torus in both directions from <i>r</i>* = 6 on, and then has β₁ = 17 loops: the 16 loops around the obstacles plus the 2 generators of the torus, minus one relation (the 16 obstacle loops add up to zero).</em></p>

## Contents

- [What it computes](#what-it-computes)
- [Requirements](#requirements)
- [Installing GUDHI](#installing-gudhi)
- [Compilation](#compilation)
- [Usage](#usage)
- [Input formats](#input-formats)
- [Outputs](#outputs)
- [Python scripts](#python-scripts)
- [Examples](#examples)
- [Analysis example: three maps at the same density](#analysis-example-three-maps-at-the-same-density)
- [Continuum arrangements: `centres`, `height` and `height_exact`](#continuum-arrangements-centres-height-and-height_exact)
- [Point-pattern persistence: `rips`](#point-pattern-persistence-rips)
- [Point clouds and distance matrices](#point-clouds-and-distance-matrices)
- [Scalar fields: `field`](#scalar-fields-field)
- [Performance](#performance)
- [Caveats](#caveats)
- [Tests](#tests)
- [Roadmap](#roadmap)
- [References](#references)
- [License](#license)

## What it computes

### Corridor width

A map is a set of sites on an *N*<sub>*x*</sub> × *N*<sub>*y*</sub> lattice, split into obstacles *O* and free sites *F*. The **corridor width** of a free site is its distance to the nearest obstacle:

<p align="center"><img src="docs/eq/width.svg" alt="w(x) = \min_{y \in O} d(x, y), \qquad x \in F"></p>

The distance *d* is either the **L1** (Manhattan) distance, `metric: l1`, or the **Euclidean** distance, `metric: l2`. L1 is the graph distance of the 4-neighbour lattice and gives integer widths. On a periodic lattice, distances use the minimum image. A free site next to an obstacle has *w* = 1.

Both distance transforms are exact:
- L1 is a breadth-first search from all obstacles.
- L2 is the separable algorithm of Felzenszwalb and Huttenlocher [[1]](#ref-felzenszwalb). On the torus, each line is replicated three times.

### Filtrations

**`filtration: free`** (default) takes the superlevel sets of *w* on the free space:

<p align="center"><img src="docs/eq/free.svg" alt="V_r = \{ x \in F : w(x) \ge r \}, \qquad r = w_{\max}, \dots, 1"></p>

As *r* decreases, the free space fills in from the middle of the widest corridors towards the obstacles. At *r* = 1 it is complete.

**`filtration: signed`** continues the filtration into the obstacles. It uses the signed distance, as in the analysis of porous media by Robins *et al.* [[2]](#ref-robins). On an obstacle, *s* is minus the wall thickness, the distance to the nearest free site:

<p align="center"><img src="docs/eq/signed.svg" alt="s(x) = w(x) on free sites, -\min_{y \in F} d(x, y) on obstacles; V_r = \{ x : s(x) \ge r \}"></p>

For *r* ≥ 1 it coincides with `free`. Below that, the obstacles are absorbed from their surface inwards, so separate free regions merge, and the domain wraps around the torus, across walls of thickness −*r*. The last complex is the whole domain.

### Cubical complex and connectivity

The filtration is evaluated on a cubical complex. Persistence is computed with GUDHI's periodic bitmap cubical complexes and persistent cohomology over ℤ₂ [[3]](#ref-gudhi), [[4]](#ref-wagner). Two constructions are available [[5]](#ref-bleile):

- **`connectivity: 4`** (default) is the vertex construction. Sites are the vertices of the complex, a square is present only if its four corners are, and two free sites are connected only through a shared edge. This is the 4-neighbourhood of lattice models: random walks, cluster labelling, site percolation.
- **`connectivity: 8`** is the top-cell construction. Sites are pixels, and two free pixels that touch at a corner are connected. It is the usual choice for images.

The two constructions are dual: 4-connectivity of the free space goes with 8-connectivity of the obstacles, and vice versa [[6]](#ref-kong).

### Persistence intervals

Each interval (bar) of dimension *k* is a homology class of *V*<sub>*r*</sub> that appears at width *r*<sub>*b*</sub> (birth) and disappears at the smaller width *r*<sub>*d*</sub> (death). The persistence of a bar is *r*<sub>*b*</sub> − *r*<sub>*d*</sub> > 0 [[7]](#ref-elz), [[8]](#ref-eh).

- **H₀ bars** are regions of the free space. A region that appears isolated at width *r*<sub>*b*</sub> and merges with an older one at *r*<sub>*d*</sub> is a chamber joined to the rest through a bottleneck of width *r*<sub>*d*</sub>. The set of H₀ bars is a spectrum of chambers and bottlenecks.
- **H₁ bars** are loops of free space around obstacle clusters, that is, independent circulation paths.
- **Essential bars** never die. In `free` mode these are the classes still alive at *r* = 1, the components and loops of the whole free space. In `signed` mode they are the homology of the whole domain.

The **Betti numbers** of *V*<sub>*r*</sub> count the bars alive at *r* (essential bars have *r*<sub>*d*</sub> = −∞):

<p align="center"><img src="docs/eq/betti.svg" alt="\beta_k(r) = \#\{ bars of H_k : r_d < r \le r_b \}"></p>

### Wrapping and the percolating width

On a periodic lattice, some loops wind around the torus. The domain wraps in a given direction when *V*<sub>*r*</sub> contains such a loop. `persistence2D` finds these loops from the persistence of the whole filtration:
- In `free` mode, the obstacles are appended at a sentinel level after *r* = 1. The intervals are then cut at that level, which gives the persistence of the free space alone.
- The H₁ bars that survive into the whole torus are the classes that wind around it, and there are at most two independent ones.
- The birth of each such bar is the widest corridor at which the domain first wraps in that direction.

The **wrap dimension** of *V*<sub>*r*</sub> (0, 1 or 2) is the number of independent wrapping loops. The **percolating width** *r*\* is the largest width at which the domain wraps in both directions:

<p align="center"><img src="docs/eq/rstar.svg" alt="r^* = \max\{ r : rank(H_1(V_r) \to H_1(T^2)) = 2 \}"></p>

*r*\* is a length, not a density. It is the width of the narrowest point of the widest path that crosses the system both ways, and it can tell apart two maps with the same obstacle fraction. In `signed` mode, *r*\* is always defined on a torus: it is negative when the free space does not wrap and walls of thickness −*r*\* have to be crossed first. *r*<sub>wrap1</sub> is the same quantity for one direction.

### Scalar descriptors

For each dimension, `summary.csv` reports the following over the finite bars:
- the number of bars, and that number per free site;
- the median, 0.9 quantile and maximum persistence;
- the total persistence, the sum of the lengths ℓ<sub>*i*</sub> = *r*<sub>*b*,*i*</sub> − *r*<sub>*d*,*i*</sub>;
- the persistence entropy [[9]](#ref-entropy):

<p align="center"><img src="docs/eq/entropy.svg" alt="E_k = -\sum_i p_i \ln p_i, \quad p_i = \ell_i / \sum_j \ell_j"></p>

Quantiles use linear interpolation, as `numpy.quantile` does by default. For a fixed-length vector for statistics or learning, see the persistence images in [`scripts/p2d.py`](#python-scripts) [[10]](#ref-pi).

## Requirements

- A **C++20** compiler, e.g. GCC 11+ or Clang 14+.
- **CMake** 3.20 or newer.
- **GUDHI** 3.10 or newer, C++ headers only. See [Installing GUDHI](#installing-gudhi). The cubical-complex, Rips and persistent-cohomology modules, and `gudhi/ripser.h` for point clouds (a newer GUDHI, 3.13 here; without it the build falls back to the Simplex_tree, see [Point clouds](#point-clouds-and-distance-matrices)), are header-only and need no CGAL or Eigen.
- **Boost** headers, which GUDHI needs (Debian/Ubuntu: `libboost-dev`).
- For the scripts: Python 3 with NumPy, plus Matplotlib for the figures. `ctest` runs the Python tests when Python is found; the point-cloud cross-check also needs SciPy (`python3-scipy`) and is skipped without it.
- Only to regenerate the equation images in `docs/eq/`: Matplotlib and LaTeX.

## Installing GUDHI

Debian and Ubuntu do not package the GUDHI C++ library. It is installed from the official repository, at a release tag. The git tree is the developer version: `make user_version` generates the user version, which is what gets installed.

```bash
sudo apt install libboost-dev cmake          # Boost headers and CMake
git clone --depth 1 --branch tags/gudhi-release-3.13.0 --recurse-submodules --shallow-submodules \
    https://github.com/GUDHI/gudhi-devel.git
cd gudhi-devel && mkdir build && cd build
cmake .. -DWITH_GUDHI_THIRD_PARTY=OFF -DUSER_VERSION_DIR=gudhi.3.13.0
make user_version
mkdir install-build && cd install-build
cmake ../gudhi.3.13.0 -DCMAKE_INSTALL_PREFIX=/usr/local -DCMAKE_BUILD_TYPE=Release \
      -DWITH_GUDHI_PYTHON=OFF -DWITH_GUDHI_TEST=OFF -DWITH_GUDHI_EXAMPLE=OFF \
      -DWITH_GUDHI_UTILITIES=OFF -DWITH_GUDHI_GUDHUI=OFF -DWITH_GUDHI_BENCHMARK=OFF
sudo cmake --install .                        # headers to /usr/local/include/gudhi, config to /usr/local/share/gudhi
```

The warnings about CGAL and the CMake policy CMP0167 are harmless. To uninstall:

```bash
sudo xargs rm < install_manifest.txt
```

Without root access, pick another prefix (e.g. `-DCMAKE_INSTALL_PREFIX=$HOME/.local`) and pass `-DGUDHI_DIR=$HOME/.local/share/gudhi` to the CMake configuration of `persistence2D`, or point `-DGUDHI_INCLUDE_DIRS` at any GUDHI `include` directory.

## Compilation

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build              # unit tests and end-to-end test
```

Options:

| Option | Default | Effect |
|---|---|---|
| `P2D_NATIVE` | `ON` | `-march=native` in Release. Turn it off when the binary is built on one machine and run on others, such as a cluster login node and its compute nodes. |
| `P2D_STATIC` | `OFF` | Link `persistence2D` statically. The binary (about 3 MB) then runs where neither GUDHI, Boost nor a recent libstdc++ is installed. |

A `Debug` build adds AddressSanitizer and UndefinedBehaviorSanitizer:

```bash
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug
```

## Usage

```bash
./build/persistence2D params.in                     # maps listed in the `input` key
./build/persistence2D params.in maps/*.pgm          # maps on the command line replace `input`
./build/persistence2D --help
./build/persistence2D --version
```

The parameter file has one `key: value` per line, and `#` starts a comment. Unknown or repeated keys are errors. [`params.in`](params.in) documents every key:

| Key | Values | Default | Meaning |
|---|---|---|---|
| `input` | file names, space-separated | — | Maps to analyse. The command line overrides it. |
| `obstacle` | `dark`, `light` | `dark` | Which pixels of PBM/PGM images are obstacles. |
| `filtration` | `free`, `signed`, `centres`, `height`, `height_exact`, `rips`, `field` | `free` | Free space only, or continued into the obstacles (maps); distance to the centres, or height of the accessible region (`.obs` files, see [below](#continuum-arrangements-centres-height-and-height_exact)); Vietoris–Rips complex of the obstacle centres or sites ([`rips`](#point-pattern-persistence-rips)), of a point cloud or of a distance matrix ([`rips`](#point-clouds-and-distance-matrices)); sublevel or superlevel sets of a scalar field ([`field`](#scalar-fields-field)). |
| `metric` | `l1`, `l2` | `l1` | Distance for *w* (and for the wall thickness). Maps only. |
| `periodic` | `true`, `false` | `true` | Torus, or open box. Maps only: an `.obs` file declares its own boundary. |
| `boundary_obstacle` | `true`, `false` | `false` | Open box only: the sites just outside the lattice count as obstacles. |
| `connectivity` | `4`, `8` | `4` | Vertex or top-cell construction (see above). |
| `pixel` | length > 0 | `0.05` | `.obs` files, `centres` and `height`: side of the pixel, in the length unit of the file. The grid fits the box exactly. |
| `grain` | length > 0 | `1` | `.obs` files: grain diameter *d*. |
| `clearance` | length ≥ 0 | *R* + *d*/2 (`height`, `height_exact`), 0 (`centres`) | `.obs` files: smallest distance from a grain centre to an obstacle centre. |
| `min_persistence` | length ≥ 0 | `0` | `.obs` files: drop bars shorter than this (essential bars are kept). `height_exact` and `rips` on `.obs` files and maps ignore it. `field` and `rips` on point clouds or distance matrices: drop nothing; only set the threshold of the `h0_n_above` and `h1_n_above` columns of the summary, in the units of the field (of the radius, for `rips`). |
| `max_radius` | length ≥ 0 | `0` (`.obs` files and maps: 1.5 × the mean spacing √(*L*<sub>*x*</sub>*L*<sub>*y*</sub>/*N*); point clouds and distance matrices: no truncation) | `rips` only: largest radius of the complex (edges up to twice that, the radius being half the edge). On a point cloud or distance matrix it truncates H₁ only; H₀ is always complete. |
| `rips_points` | `obstacles`, `free` | `obstacles` | `rips` on a lattice map: the points are the obstacle sites or the free sites. |
| `field_direction` | `superlevel`, `sublevel` | `superlevel` | `field` only: sets {*f* ≥ *t*} filtered from high to low *t*, or {*f* ≤ *t*} from low to high. |
| `field_periodic` | `none`, `x`, `y`, `xy` | `none` | `field` only: which pairs of opposite edges are identified. It replaces `periodic`, which `field` ignores. |
| `field_betti_levels` | integer, 0 or ≥ 2 | `0` | `field` only: thresholds of `betti.csv`. 0 = every distinct value of the field, *N* = *N* equally spaced values from the first to the last level of the filtration. |
| `num_threads` | integer ≥ 0 | `0` | Maps processed in parallel; `0` = all CPUs available to the process, which respects the affinity set by Slurm. The results of all maps are kept in memory and written at the end, so split very large batches (the Rips bars of a 240 × 240 map take about 5 MB). |
| `bars_file`, `betti_file`, `summary_file` | path, or empty | `bars.csv`, `betti.csv`, `summary.csv` | Outputs. An empty value skips the file, and directories are created. |

The program prints one line per run. A map that cannot be read or analysed does not stop the others: its row in `summary.csv` carries the error message, and the exit code is 1. A bad parameter file gives exit code 2.

## Input formats

The format is detected from the content of the file, not from its extension.

| Format | Detected by | Obstacles |
|---|---|---|
| PBM, plain (`P1`) or raw (`P4`) | magic number | bit 1 (black) if `obstacle: dark`, bit 0 if `light` |
| PGM, plain (`P2`) or raw (`P5`), 8 or 16 bit | magic number | value *v* with 2*v* ≤ maxval (dark) if `obstacle: dark`, otherwise the light ones |
| chasers map | first line `# chasers-map` | `#` (free `.`); `key: value` header up to `---`, checked against the `L` and `n_obs` keys |
| text | anything else | `#` or `1` (free `.` or `0`); whitespace ignored, lines starting with `%` are comments |
| scalar field | first line `# format: field 1` | none: a real-valued field, needs `filtration: field` (see [Scalar fields](#scalar-fields-field)) |
| point cloud | first line `# format: points 1` | none: *n* points in R<sup>*dim*</sup>, needs `filtration: rips` (see [Point clouds](#point-clouds-and-distance-matrices)) |
| distance matrix | first line `# format: distances 1` | none: an *n* × *n* symmetric matrix, needs `filtration: rips` |
| hyperGalton2D `.obs` | first line `# format: 1` | discs of radius `R` at the listed centres; needs `filtration: centres`, `height`, `height_exact` or `rips` (the first three need an `.obs` file; `rips` also takes lattice maps) |

The `.obs` format is that of hyperGalton2D (`docs/formats/obstacles-format.pdf` there): a header of `# key: value` lines, then one `x y` centre per line. `persistence2D` reads `Lx`, `Ly`, `R`, `boundary` (`periodic_x` or `walls_x`) and, if present, checks `n_obstacles` against the number of rows; it does not verify the digest. [`examples/pair.obs`](examples/pair.obs) is a minimal file.

Row *y* = 0 is the first row of the file, the top of the image. The site (*x*, *y*) has flat index *x* + *N*<sub>*x*</sub>*y*. Rectangular maps are allowed.

[hyperuniform2D](https://github.com/manuxch/hyperuniform2D) writes occupied sites as 1 (white) in a plain PGM. If its occupied sites are the obstacles, use `obstacle: light`.

## Outputs

Every CSV file starts with two `#` lines, the program version with a description and the options used, followed by a header row. `pandas.read_csv(path, comment="#")` reads them, and so do the helpers in `scripts/p2d.py`. Missing values are `nan`, infinite deaths are `inf`.
The last columns of `summary.csv` are `error`, `f_min`, `f_max`, `f_mean`, `h0_n_above`, `h1_n_above`; the last five are filled only by `field` (`h0_n_above` and `h1_n_above` also by `rips` on point clouds and distance matrices) and are `nan` otherwise. 1.0 files have the same columns without the last five, so a reader that goes by position keeps working.

**`bars.csv`**: one row per persistence interval.

| Column | Meaning |
|---|---|
| `file` | map file, as given |
| `dim` | homology dimension: 0, 1, or 2 (the top class of a domain with no obstacle left) |
| `birth`, `death` | widths *r*<sub>*b*</sub> > *r*<sub>*d*</sub>; `death = inf` for essential classes |
| `persistence` | *r*<sub>*b*</sub> − *r*<sub>*d*</sub>; `inf` for essential classes |
| `essential` | 1 if the class never dies (in the free space for `free`, in the whole domain for `signed`) |
| `wraps` | 1 for H₁ classes that wind around the torus |
| `x`, `y`, `xs`, `ys` | continuum filtrations only: position of the birth cell and of the death cell (the saddle; `nan` if essential), in length units |

For `height` and `height_exact` the filtration is by increasing height, so `birth` < `death` and `persistence` = `death` − `birth`; `persistence` is always the absolute difference.

**`betti.csv`**: the Betti curves, with one row per distinct width *r* of the filtration, decreasing (point clouds and distance matrices: one row per radius at which a bar is born or dies, and *r* = 0, increasing).

| Column | Meaning |
|---|---|
| `file`, `r` | map and width |
| `beta0`, `beta1` | Betti numbers of *V*<sub>*r*</sub> |
| `wraps` | wrap dimension of *V*<sub>*r*</sub>: 0, 1 or 2 |

**`summary.csv`**: one row per map.

| Column | Meaning |
|---|---|
| `file`, `format`, `nx`, `ny` | map, detected format, size |
| `n_free`, `phi` | free sites; obstacle fraction |
| `w_max`, `w_mean` | widest free site; mean corridor width over the free space |
| `d_max` | thickest wall (`signed` only, 0 otherwise) |
| `beta0`, `beta1` | components and loops of the whole free space (*r* = 1) |
| `wrap_dim` | wrap dimension of the whole free space |
| `r_wrap1`, `r_star` | width at which the domain first wraps in one direction and in both (*r*\*); `nan` if it never does |
| `branching` | `beta1 / n_free`: independent loops per free site |
| `h0_n`, `h0_essential`, `h0_per_free` | finite and essential H₀ bars; finite ones per free site |
| `h0_pers_median`, `h0_pers_q90`, `h0_pers_max` | statistics of the finite H₀ persistences |
| `h0_total`, `h0_entropy` | total persistence and persistence entropy of the finite H₀ bars |
| `h1_*` | the same for H₁ |
| `error` | empty, or why the map could not be analysed |
| `f_min`, `f_max`, `f_mean` | `field` only (`nan` otherwise): range and mean of the field over the domain |
| `h0_n_above`, `h1_n_above` | `field`, and `rips` on point clouds and distance matrices (`nan` otherwise): finite bars with persistence > `min_persistence` |

For continuum filtrations (`format` is `obs-height`, `obs-height-exact`, `obs-centres` or `obs-rips`) `betti.csv` has only its header, and `summary.csv` fills only what applies: `nx`, `ny` and `n_free` (pixels in the filtration, 0 for `height_exact`), `phi` (fraction of pixels outside it) and the `h0_*` and `h1_*` statistics of the bars. The columns about the torus and the corridor width (`w_*`, `d_max`, `beta*`, `wrap_dim`, `r_*`, `branching`) are `nan` or 0.

For `field` (`format` is `field-superlevel` or `field-sublevel`) the columns have the meanings given in [Scalar fields](#scalar-fields-field). For point clouds and distance matrices (`format` is `points-rips` or `distances-rips`) they are in [Point clouds and distance matrices](#point-clouds-and-distance-matrices).

The distance field itself is not written. It is cheap to recompute: `scripts/plot_persistence.py` does it for display.

## Python scripts

**[`scripts/p2d.py`](scripts/p2d.py)** is a small module that needs only NumPy:

```python
import sys; sys.path.insert(0, "scripts"); import p2d

grid = p2d.read_map("examples/hyperuniform_phi0.40.pgm", obstacle="light")  # bool [y, x], True = obstacle
bars = p2d.read_bars("results/bars.csv")             # {file: Bars}
b = bars["examples/random_phi0.40.pgm"]
b.diagram(0)                                         # (n, 2) finite (birth, death) pairs of H0
b.diagram(1, essential=True)                         # essential H1 classes (death = inf)
curves = p2d.read_betti("results/betti.csv")         # {file: {"r", "beta0", "beta1", "wraps"}}
rows = p2d.read_summary("results/summary.csv")       # list of dicts
img = p2d.persistence_image(b.diagram(0), p2d.image_grid(1, 4, 0, 3, 20), sigma=0.25)
```

`persistence_image` follows Adams *et al.* [[10]](#ref-pi):
- each finite pair is mapped to (birth, persistence) and spread with a Gaussian of width σ;
- the Gaussians are weighted linearly by persistence;
- the result is sampled at the pixel centres of the grid.

Persistence images computed on a common grid can be compared across maps or fed to a regression.

`read_bars` and `read_summary` also read the outputs of the continuum and field filtrations (for these, `Bars.x, .y, .xs, .ys` hold the positions of the birth and death cells; they are `None` for maps). `read_map`, `width_field`, `plot_persistence.py` and `compare_maps.py` are for binary maps and do not read `.obs` files.

`p2d.write_points(path, array, **provenance)` and `p2d.write_distances(path, matrix, **provenance)` write a point cloud and a distance matrix in the [formats of `rips`](#point-clouds-and-distance-matrices), and `p2d.read_points(path)` and `p2d.read_distances(path)` read them back (array and header). `p2d.write_field(path, array, pixel, x0, y0, **provenance)` writes a NumPy array in the [field format](#scalar-fields-field) and `p2d.read_field(path)` reads it back (array and header):

```python
p2d.write_field("f0001.txt", density, pixel=0.1, x0=0.0, y0=0.0, run="exp3", frame=1)   # density[y, x], row 0 = lowest y
```

**[`scripts/plot_persistence.py`](scripts/plot_persistence.py)** runs `persistence2D` on one map and draws the four-panel figure shown above: the map, the persistence diagram, the Betti curves and the wrap dimension.

```bash
python3 scripts/plot_persistence.py examples/random_phi0.40.pgm --filtration signed --out random.png
python3 scripts/plot_persistence.py map.pgm --obstacle light --metric l2 --open --connectivity 8
```

**[`scripts/compare_maps.py`](scripts/compare_maps.py)** runs `persistence2D` on several maps and draws them side by side. Each column shows a map, its barcode (the most persistent bars), its persistence diagram (marker area proportional to multiplicity) and its Betti curves. See the [analysis example](#analysis-example-three-maps-at-the-same-density).

**[`scripts/make_examples.py`](scripts/make_examples.py)** regenerates the deterministic example maps.

`p2d.width_field(obstacle, periodic, metric, signed)` recomputes the width field in Python, for display.

## Examples

[`examples/`](examples) contains five maps and parameter files for them:

| File | Map |
|---|---|
| `blocks_q16.txt` | 64 × 64, 4 × 4 obstacles every 16 sites (text format) |
| `channels.map` | 48 × 48 chasers map: two horizontal walls, 3 sites thick, one with a 2-site gap |
| `random_phi0.40.pgm` | 128 × 128, independent obstacles with probability 0.40 (plain PGM, obstacles black) |
| `porous_phi0.40.pgm` | 128 × 128 porous medium: a periodic Gaussian random field with correlation length 4, thresholded at obstacle fraction 0.40 (obstacles black) |
| `hyperuniform_phi0.40.pgm` | 128 × 128 stealthy hyperuniform pattern, density 0.40, χ = 0.3, from hyperuniform2D with [`hyperuniform_phi0.40.hyper2D.in`](examples/hyperuniform_phi0.40.hyper2D.in) (obstacles white) |

```bash
./build/persistence2D params.in                     # blocks, channels and random; free filtration
./build/persistence2D examples/random.in            # random, signed filtration
./build/persistence2D examples/hyperuniform.in      # hyperuniform, signed filtration, obstacle: light
./build/persistence2D examples/open_box.in          # open boundary, frame as obstacle, L2, 8-connectivity
```

The results go to `results/`. Some values the tests check:
- **Blocks:** β₀ = 1 and β₁ = 17, wrapping in both directions at *r*\* = 6, half the 12-site channel.
- **Channels:** the free space wraps horizontally at *r*<sub>wrap1</sub> = 11, the half-width of each band, and never vertically: *r*\* is `nan` in `free` mode. In `signed` mode *r*\* = −2, because the vertical wrap has to cross the middle of a 3-site wall.

The random and hyperuniform maps have the same obstacle fraction but a different free space (`signed` filtration, L1, periodic, 4-connectivity):

| | random | hyperuniform |
|---|---|---|
| obstacle fraction φ | 0.403 | 0.400 |
| widest free site *w*<sub>max</sub>, mean width | 3, 1.12 | 2, 1.02 |
| thickest wall *d*<sub>max</sub> | 2 | 1 |
| components β₀, loops β₁ of the free space | 384, 261 | 258, 114 |
| wrap dimension of the free space | 2 | 0 |
| percolating width *r*\* | 1 | −1 |

The free space of the random map percolates in both directions. The hyperuniform one does not: its 258 components are separated by walls one site thick.

<p align="center">
  <img src="docs/figures/random_signed.png" width="420" alt="Summary of the random example, signed filtration">&nbsp;<img src="docs/figures/hyperuniform_signed.png" width="420" alt="Summary of the hyperuniform example, signed filtration">
</p>
<p align="center"><em>Random (left) and hyperuniform (right) examples, signed filtration. The shaded part of the curves is inside the walls (r &lt; 0).</em></p>

## Analysis example: three maps at the same density

[`scripts/compare_maps.py`](scripts/compare_maps.py) analyses several maps with the same options and puts them side by side:

```bash
python3 scripts/compare_maps.py examples/porous_phi0.40.pgm::porous examples/random_phi0.40.pgm::random \
    examples/hyperuniform_phi0.40.pgm:light:hyperuniform --out docs/figures/comparison.png
```

The figure below compares three maps with the same obstacle fraction, 0.40. The options are the `signed` filtration, Euclidean widths, periodic boundaries and 4-connectivity. Each column has four rows:
1. The map, with free sites in blue (darker = wider corridor) and obstacles in grey (darker = thicker wall).
2. The barcode of the 40 most persistent bars of each dimension. Arrows mark essential classes.
3. The persistence diagram. The marker area grows with the number of bars at the same point.
4. The Betti curves, with the percolating width *r*\* marked.

<p align="center">
  <img src="docs/figures/comparison.png" width="860" alt="Map, barcode, persistence diagram and Betti curves of a porous, a random and a hyperuniform map at obstacle fraction 0.40">
</p>

**Porous medium.** Its structure spans many widths, and the diagram spreads over the whole range:
- **Chambers (H₀).** Corridors up to *w* = 17 wide. As *r* decreases, H₀ bars are born at the centres of the chambers, at widths between 5 and 17. Most die soon after, close to the diagonal: those chambers are joined to their neighbours by throats almost as wide as themselves. The few points far below the diagonal are chambers behind narrow throats. For example, a point at (14, 5) is a chamber 14 wide whose exit is 5 wide.
- **Percolation.** The free space wraps around the torus in both directions at *r*\* = 2.24. A walker that needs corridors wider than that cannot cross the system.
- **Loops (H₁).** The H₁ bars are born in the free space (*r*<sub>*b*</sub> > 0) and die inside the walls (*r*<sub>*d*</sub> < 0). A loop closes around an obstacle cluster at width *r*<sub>*b*</sub>. It is filled when the filtration absorbs that cluster, at minus its half-thickness, so the depth of a point below zero measures the size of the enclosed obstacle.

**Random map.** Everything happens at the lattice scale:
- No corridor is wider than √5 ≈ 2.24, and no wall is thicker than 2.
- The diagram collapses onto a few points with large multiplicity: about 1068 H₀ bars, most of them born at *r* = 1 or √2 and dying at *r* = 1 or −1.
- The free space still wraps in both directions at *r*\* = 1, so it percolates.

**Hyperuniform map.** The suppression of density fluctuations removes both open regions and thick obstacle clusters:
- No free site is farther than √2 from an obstacle, and no wall is thicker than 1.
- Nearly all bars fall on two points of the diagram.
- The 258 components of the free space do not connect across the torus: *r*\* = −1, so walls one site thick have to be crossed before the domain wraps. Below the percolation threshold at the same obstacle fraction, the free space is more fragmented than the random one.

In maps like the last two, with structure at the scale of one lattice spacing, the informative quantities are the Betti numbers and the wrap dimension at *r* = 1 (see [Caveats](#caveats)).

## Continuum arrangements: `centres`, `height` and `height_exact`

The obstacle arrangements of a granular simulation are not lattice maps: the obstacles are discs at real positions. For those, `persistence2D` works on the arrangement itself instead of on a rasterised image. The input is an [`.obs` file](#input-formats), and the three filtrations act on the region a grain can reach.

### The accessible region

A grain of diameter *d* touching an obstacle of radius *R* has its centre at distance ρ = *R* + *d*/2 from the obstacle centre. The centre of the grain can therefore be anywhere outside the union of the discs of radius ρ around the obstacle centres:

<p align="center"><em>A</em> = { <b>x</b> : |<b>x</b> − <b>c</b><sub><i>i</i></sub>| ≥ ρ for every obstacle <i>i</i> }, &nbsp; ρ = <code>clearance</code> (default <i>R</i> + <i>d</i>/2)</p>

Its pieces are what a grain can explore, and its holes are the obstacle clusters.

### Filtrations

- **`centres`**: superlevel sets of the distance to the nearest centre, *V*<sub>*r*</sub> = {**x**: dist(**x**, centres) ≥ *r*}, on a pixel grid. It is the width filtration of the free space with the obstacles reduced to points. By Alexander duality its H₀ and H₁ are the H₁ and H₀ of the alpha filtration of the centres: each chamber is born at the circumradius of a Delaunay triangle and dies at the half-length of the edge that opens it. The distance field has pixel noise, so use `min_persistence` of about two pixels.
- **`height`**: sublevel sets {*y* ≤ *h*} of *A*, with gravity toward −*y*, on a pixel grid. The H₀ births are the local minima of *A*: the **V traps**, where a grain rests on two obstacles. The persistence of each is its **barrier**, the height the grain must climb to reach a lower basin. Essential H₀ bars are components of *A* that never join another: the lowest one and the voids closed by obstacles that nearly touch, which a grain cannot enter from outside.
- **`height_exact`**: the same filtration with no pixel grid, for arrangements periodic in x. The V traps are the corners where two discs of radius ρ cross, and the barrier of each is found from the tops of the discs: a grain released at either side of a top slides down the arc, onto the next circle at each corner, or falls from the equator, until it rests at a V trap or leaves through the bottom of the strip. Processing the tops in order of height with union-find and the elder rule [[7]](#ref-elz) gives the H₀ pairs. Heights are exact. There is one bar per V trap; the unbounded component below the obstacles is the elder and has no bar. H₁ (loops around obstacles, all essential) is not reported.

### Example

[`examples/height.in`](examples/height.in) runs `height_exact` on [`examples/pair.obs`](examples/pair.obs), two obstacles 1 *d* apart:

```bash
./build/persistence2D examples/height.in
```

A grain of diameter 1 rests at the cusp between them, *y* = 3 + √(0.7² − 0.5²) = 3.4899, and leaves over the top of the discs, *y* = 3.7. The result is one H₀ bar with `birth` 3.4899, `death` 3.7, `persistence` 0.2101 and the position of the trap, (`x`, `y`) = (5, 3.4899); the tests check it to 10⁻¹².

### Resolution, cost and validation

`centres` and `height` are as accurate as the pixel: heights and positions to about one pixel, and features narrower than a pixel are lost. A V trap between two obstacles that almost touch (pair distance close to 2ρ) has a pocket smaller than the pixel, and a passage narrower than the pixel is closed, which makes a spurious trap behind it. They also need memory for the cubical complex. `height_exact` has no resolution and costs milliseconds.

| | `height` | `height_exact` |
|---|---|---|
| 320 × 75 box (4 800 obstacles), ρ = 0.7, 250 V traps | 9 s, 2.5 GB at `pixel: 0.05`; 39 s, 10 GB at 0.025 | 30 ms, 5 MB |
| V traps found | 160 within 0.1 at 0.05; 165 to 201 at 0.025 | all |
| 482 arrangements (boxes from 94 × 26 to 320 × 75) | — | 1 s on 12 threads |

Validation of `height_exact` (tests and cross-checks, in the hyperGalton2D project):
- the number of bars equals the number of V traps of its `array_stats` in each of 482 arrangements (142 294 in total), for stealthy hyperuniform patterns, perturbed lattices, random sequential adsorption, matched fluids and a lattice;
- against `height` on a fine grid, the barriers agree within the pixel (94 % within 0.03 at `pixel: 0.025`).

### Limits

- `height_exact` needs `boundary: periodic_x`. `height` also accepts `walls_x`, where the two walls keep the grain centre at least *d*/2 away.
- Gravity points toward −*y* and the region is not cut in *y*: below the lowest obstacle the strip is open (one unbounded component).
- `height_exact` reports H₀ only.
- `centres` and `height` with `periodic_x` are periodic in x and open in y; the width filtrations of binary maps (`free`, `signed`) have a single `periodic` flag for both directions.

## Point-pattern persistence: `rips`

The `centres` filtration looks at the region a grain can reach. `rips` looks at the obstacles as a point pattern: the centres of a `.obs` file, or the sites of a lattice map (see [below](#rips-on-lattice-maps)), as in the topological analyses of point processes and of disordered and hyperuniform patterns. It is the Vietoris–Rips complex of the centres, filtered by radius *r*: a pair of centres joins at *r* = half their distance, and a triangle enters when its three edges are in. *r* is the radius of the discs of the union around the centres, the same scale as `centres` and as the alpha complex, so the diagrams are directly comparable; GUDHI itself filters by edge length (twice *r*).

- **Metric.** Euclidean, with the minimum image in x if the file is `periodic_x` (a cylinder: y is open), plain Euclidean with `walls_x`.
- **Truncation.** Only edges up to 2 `max_radius` are kept, so the complex stays sparse (default 1.5 × the mean spacing). H₀ and H₁ are exact up to that radius. For `periodic_x`, `max_radius` must satisfy 6 `max_radius` < *L*<sub>*x*</sub>. With edges up to 2 `max_radius` ≥ *L*<sub>*x*</sub>/3, three edges can go round the cylinder and fill the loop around it; 4 `max_radius` < *L*<sub>*x*</sub>, which keeps the minimum image unique, is not enough.
- **H₀** is born at 0 for every centre and dies when two components join, at half the edge that joins them (the edges of the minimum spanning tree, as in the alpha complex). `x, y` is the centre that is born and `xs, ys` the midpoint of the joining edge. There are *N* − 1 finite bars and one essential.
- **H₁** is born at half the edge that closes a loop and dies at half the longest edge of the triangle that fills it. `x, y` and `xs, ys` are the centroids of that edge and triangle (reduced into [0, *L*<sub>*x*</sub>)). Pairs of equal length are not reported. Essential H₁ bars are classes still alive at `max_radius`: the loop around the cylinder (periodic) and holes larger than the truncation; `wraps` is not set for them.
- **Rips versus alpha.** The Rips and Čech (alpha) complexes are interleaved, not equal: the Rips complex fills a hole when the edges are in, the alpha complex at the circumradius, up to a factor √3/2 for an equilateral triangle. H₀ coincides; H₁ does not, so Rips H₁ is not the radius of the largest empty disc. It is an independent check and the comparison with the literature that uses Rips.

```
filtration: rips
max_radius: 2.0
```

On a stealthy arrangement of 5364 obstacles (358 × 75) it takes 0.3 s and gives 5363 finite H₀ bars and 2843 finite H₁ bars with the default radius. The cost grows with the number of triangles, so a large `max_radius` is the limit, not *N*.

Point clouds in any dimension and distance matrices have [their own section](#point-clouds-and-distance-matrices).

### Rips on lattice maps

With a lattice map (PBM/PGM, chasers `.map`, text) and `filtration: rips`, the points are the obstacle sites at their integer coordinates (`rips_points: obstacles`, the default) or the free sites (`rips_points: free`). Distances are Euclidean, with the minimum image in **both** directions if `periodic: true` (6 `max_radius` must be smaller than both sides, as above). This is the point-pattern view of the map. It does not need wide corridors, so it still resolves structure when the width filtration has only two or three levels:

- **H₀** of the obstacle sites: obstacles adjacent along an edge join at *r* = 1/2, diagonal neighbours at √2/2, and clusters separated by a free site at 1. The number of bars that die above 1/2 counts the 4-connected obstacle clusters minus one; above √2/2, the 8-connected ones.
- **H₁** of the obstacle sites: rings of obstacles around free regions. A ring closes at half its longest gap and is filled at half the longest edge across it, so the death measures the size of the enclosed free region. Eight obstacles around one free site give the bar [1/2, 1).
- **2 × 2 blocks of obstacles** also give H₁ bars, [1/2, √2/2): the four sides join at 1/2 and the diagonals fill the square at √2/2, with no free site inside. A ring around at least one free site dies at *r* ≥ 1, the smallest being four obstacles around one site, filled at 1. So the bars that die at √2/2 count 2 × 2 obstacle blocks, and those that die at 1 or later are the rings around free regions.
- On a torus, the two essential H₁ classes that remain once `max_radius` is large enough are its generators. Further essential classes mean holes larger than the truncation: raise `max_radius`.
- Radii are half the lattice distances √(*a*² + *b*²)/2, so bars share a few values. Use counts above thresholds rather than quantiles of the deaths.

`format` in `summary.csv` is the map format followed by `-rips-obstacles` or `-rips-free`. `n_free` and `phi` refer to the map, and the `_per_free` columns are per point of the pattern. As for the continuum filtrations, `betti.csv` has only its header and the width and torus columns are `nan`.

```
filtration: rips
rips_points: obstacles
periodic: true
max_radius: 3
```

On a 120 × 120 chasers map with obstacle fraction 0.4 (5760 obstacles), `max_radius: 3` takes 1.0 s and 320 MB on one thread. All H₁ classes are filled, the two torus generators aside, and the default radius (2.37) leaves one unfilled. Radii 4 and 5 give the same bars and cost 2.7 s / 1 GB and 7.3 s / 3.3 GB.

## Point clouds and distance matrices

`filtration: rips` also takes a cloud of *n* points in R<sup>*dim*</sup> or a matrix of distances between *n* objects, with no lattice and no periodicity: the Vietoris–Rips persistence of H₀ and H₁. The use case is a set of objects described by vectors, such as trajectories *x*<sub>*i*</sub>(*y*) sampled at 240 depths. Each curve is a point of R<sup>240</sup>, and the Euclidean distance between the vectors, times √*dy*, is the L² distance between the curves. Up to 20 000 points (the dense *n* × *n* matrix of distances is kept in memory); *dim* is bounded only by memory.

**Input formats**, detected by the first line (the extension does not matter), both strict:

```
# format: points 1          # format: distances 1
# n: 3                      # n: 3
# dim: 2                    # dim: 240           (provenance here)
# run: exp3                 # run: exp3
0 0                         0 1 2
1 0                         1 0 1.5
0 2                         2 1.5 0
```

- Header: `# key: value` lines. `points` needs `n` and `dim`; `distances` needs `n`. Any other key is provenance, kept and ignored; a repeated key is an error. Lines starting with `#` without a colon are comments. Blank lines are skipped.
- `points`: *n* rows of exactly *dim* numbers. `distances`: *n* rows of exactly *n* numbers.
- Neither admits `nan` or `inf`, extra or missing rows or values, header lines after the first data row, or data before the keys.
- `distances`: the diagonal must be zero and no entry negative; the matrix must be symmetric. The tolerance of the diagonal and of the symmetry is 1e-9 times the largest entry. Within it, the program symmetrises (mean of the two entries) and zeroes the diagonal. The triangle inequality is not required.
- `p2d.write_points`, `p2d.write_distances`, `p2d.read_points` and `p2d.read_distances` write and read both. Numbers are written with 17 digits and read back exactly.

**Parameters.** `filtration: rips`, `max_radius` and `min_persistence`; the other keys of the lattice and `.obs` filtrations are ignored. `max_radius` has the semantics of the other `rips`: the radius is half the edge length, so a pair at distance *D* joins at *r* = *D*/2, and only edges up to 2 `max_radius` enter the complex. The default, `0`, keeps every edge, so H₁ is exact at every scale and no H₁ class is essential. The distance between two curves is twice the radius at which they join: for bars in units of the distance, multiply `birth`, `death` and `persistence` by 2, or give the points scaled by 2.

**H₀ is always complete.** It does not depend on `max_radius`: it comes from the minimum spanning tree of the whole graph of distances (Prim, O(*n*²)), the single-linkage tree. There are *n* − 1 finite bars born at 0 that die at half each merge height, and one essential bar. A merge at distance 0 (a duplicate point) is not reported. For the Rips complex truncated at `max_radius`, the H₀ bars with death ≤ `max_radius` are the same; the components still apart there merge later, and the Rips complex alone would report them as essential. Here they are finite.

**H₁** is exact up to `max_radius`: born at half the edge that closes a loop, dead at half the longest edge of the triangle that fills it. Classes still alive at `max_radius` are essential. Pairs of equal length are not reported. H₁ is computed with the Ripser of GUDHI (`gudhi/ripser.h`), which enumerates coboundaries implicitly and needs no list of simplices. `bars.csv` has no position columns, because a point of R<sup>240</sup> has no *x, y*.

**Outputs.** The same three files. `format` in `summary.csv` is `points-rips` or `distances-rips`; `nx` is *n*, `ny` is *dim* (0 for a matrix) and `n_free` is *n*, so the `_per_free` columns are per point. `phi` and the width and torus columns are `nan` or 0, as for the other `rips`. `h0_n_above` and `h1_n_above` count the finite bars with persistence (in radius) above `min_persistence`; no bar is dropped from `bars.csv`. `betti.csv` has the Betti numbers of the Rips complex at *r* = 0 and at every radius where a bar is born or dies, increasing (`wraps` is 0); that is up to 2*n* rows per cloud. Set `betti_file:` empty if the curves are not needed. The program does not write the distance matrix.

**Cost and trade-off.** One core of a Ryzen 5 5600X, one file per run, including reading, writing and the distance matrix (Gaussian random walks, `walk`; independent Gaussian components, `iid`, where the Rips complex has no structure and is the worst case; curves on a 3-dimensional family plus noise, `lowdim`):

| Cloud | `max_radius` | Time | Memory | H₁ finite / essential |
|---|---|---|---|---|
| *n* = 2000, *dim* = 240, walk | 6 | 0.31 s | 72 MB | 1312 / 308 |
| | 8 | 0.37 s | 81 MB | 2053 / 8 |
| | 11 | 0.53 s | 106 MB | 2074 / 0 |
| | 0 (all edges) | 1.5 s | 245 MB | 2074 / 0 |
| *n* = 2000, *dim* = 240, iid | 10.2 | 0.50 s | 94 MB | 6639 / 37 |
| | 0 (all edges) | 2.2 s | 328 MB | 6706 / 0 |
| *n* = 3000, *dim* = 300, iid | 0 (all edges) | 5.8 s | 616 MB | 12 797 / 0 |
| *n* = 3000, *dim* = 300, walk | 0 (all edges) | 3.8 s | 579 MB | 3369 / 0 |

The cost grows with the number of edges kept, and slowly: with Ripser, the complete complex of 3000 points takes seconds, so the default needs no truncation. A `max_radius` is useful to save time on many large clouds, and then it must be above the largest H₁ death of interest: the essential H₁ count falls as it grows (308, 8, 0 above). Memory is the distance matrix twice plus the edges (about 0.2 GB for 2000 points, 0.6 GB for 3000), per thread: with `num_threads` threads, multiply. The results of all clouds are kept in memory until the end; a cloud of 2000 points has about 2000 H₀ and up to some thousand H₁ bars, which is small.

GUDHI installations without `gudhi/ripser.h` (older than 3.13 [VERIFICAR the first release with it]) build the program with a fallback, GUDHI's `Simplex_tree` with its persistent cohomology, which needs about 300 bytes per triangle: on the *n* = 2000, *dim* = 240 clouds above with the radius at which the graph connects, 7 to 13 GB and 16 to 30 s, against 0.5 to 2.5 s with Ripser, and an error above 5 × 10⁷ triangles. The tests run both engines against each other.

```
filtration: rips
max_radius: 0             # all edges
min_persistence: 0.5      # radius: only the h*_n_above columns
```

```python
import sys; sys.path.insert(0, "scripts"); import p2d
p2d.write_points("runs/r01.txt", curves * dy**0.5, run="r01", dy=dy)   # curves[i, k] = x_i(y_k)
# ./build/persistence2D params.in runs/r01.txt
b = p2d.read_bars("results/bars.csv")["runs/r01.txt"]
merge_heights = 2 * b.diagram(0)[:, 1]                                # single-linkage heights = L2 distances between curves
```

## Scalar fields: `field`

`filtration: field` takes the persistent homology of any real-valued function *f* on the lattice, not of a binary map: a particle density, a height map, a smoothed obstacle density, a probability. The program needs no obstacles and computes no distances. The input is a plain-text file whose first line is `# format: field 1`:

```
# format: field 1
# nx: 5
# ny: 3
# pixel: 0.1
# x0: 2.0
# y0: -1.0
# run: exp3
# seed: 17
0.0  0.1  0.2  0.1  0.0
0.1  0.9  0.5  0.8  0.1
nan  0.1  0.2  0.1  nan
```

- `nx`, `ny` (integers ≥ 2), `pixel` (the pixel side, > 0) and `x0`, `y0` (the physical *x* of the left edge and *y* of the bottom edge) are required. Any other `# key: value` line is provenance: it is kept in order by the reader and ignored by the computation.
- Then come *n*<sub>*y*</sub> rows of *n*<sub>*x*</sub> whitespace-separated numbers. **The first data row is the lowest *y*** (row index 0), unlike the map formats, where the first row is the top of the image. The pixel (*i*, *j*) has its centre at (`x0` + (*i* + ½) `pixel`, `y0` + (*j* + ½) `pixel`).
- `nan` (or `NaN`) marks a cell outside the domain. `inf` is an error.
- The reader is strict: it rejects a first line other than `# format: field 1`, a missing or repeated key, an `nx` or `ny` that does not match the rows (a transposed array fails here unless the field is square), a row with the wrong number of values, more or fewer rows than `ny`, a token that is not a number, a header line after the data, and a field that is entirely `nan`.

The field above has two peaks: the program reports an essential H₀ bar born at 0.9 and a finite one, 0.8 → 0.5 (the second peak joins the taller one through the 0.5 pixel), and no loop. The two `nan` cells of the last row (the top row of the image) are outside the domain.

[`examples/field_landscape.txt`](examples/field_landscape.txt) and [`examples/field.in`](examples/field.in) are an example (two Gaussian bumps and a ring ridge), made by `scripts/make_examples.py`. Run it with `./build/persistence2D examples/field.in`.

### What is computed

With `field_direction: superlevel` the filtration is *V*<sub>*t*</sub> = {*f* ≥ *t*}, from the highest *t* down: a class is born at the value where it appears and dies at a lower value, so **birth > death**, and the persistence is birth − death. With `sublevel` it is {*f* ≤ *t*} from the lowest *t* up, and birth < death. In both cases births and deaths are values of the field, in its units, and `persistence` is positive. The superlevel filtration of *f* is the sublevel filtration of −*f* with the sign of births and deaths flipped; the code does exactly that (it negates the values for GUDHI) and the tests check the identity.

- **H₀** of the superlevel sets: one bar per peak, born at its height and dying at the saddle value where it joins a higher peak; the highest peak of each connected component of the domain is essential. For `sublevel`, the same for the minima (the pits).
- **H₁**: a loop of the set closes at its weakest point and fills when the lowest cell in the hole enters. A ring ridge gives one superlevel H₁ bar, from the weakest value of the ring down to the value at its centre. Sublevel sets of a bump have a loop around the peak, born when the sublevel set closes around it and dying at the maximum.
- **Essential classes** never die within the domain. `wraps` is 1 for the essential H₁ classes that survive even when the `nan` cells are filled in: with `field_periodic` they are the loops that wind around the cylinder or the torus.

**Complex.** It is the top-cell construction (the T-construction of Bleile *et al.* [[5]](#ref-bleile), the same as `connectivity: 8`): the pixels are the top-dimensional cells of a cubical complex, and *V*<sub>*t*</sub> is the closed union of the squares of the pixels with *f* ≥ *t*. An edge or a vertex enters with the first pixel that contains it, that is, its value is the maximum of *f* over the pixels around it (superlevel) or the minimum (sublevel). Two pixels that touch at a corner are therefore connected: in a 2 × 2 block with only the two diagonal pixels in *V*<sub>*t*</sub>, they form one component. This is the usual convention for images. The V-construction (values on the vertices, 4-connectivity) is not offered for fields.

**Boundary.** Open by default. `field_periodic: x` identifies the left and right edges (a cylinder, as in a channel periodic in *x*), `y` the bottom and top ones, `xy` both (a torus); a periodic direction needs at least 3 pixels. Unlike the maps, there is no `periodic: true` default: the key `periodic` is ignored by `field`.

**Masked domain.** The pixels with `nan` are not in the complex, and the domain may be non-convex. The domain's own topology is part of the answer: a `nan` hole surrounded by finite values is a hole of the domain, so it is reported as one **essential H₁ class** (not wrapping), born when the finite pixels around it close; a notch at the border creates none, and a `nan` column that splits the domain gives two essential H₀ classes. The `nan` cells enter the filtration last, at a sentinel above all values, and a class that dies there is essential. Classes of the `nan` regions themselves (born at the sentinel) are dropped.

**Outputs.** The three CSV files have the usual columns.
- `bars.csv`: `birth`, `death`, `persistence` in the units of the field, and the positions `x`, `y` (birth) and `xs`, `ys` (death; `nan` if essential): the centre of a pixel whose value is the birth (death) value, in physical units, so that the peak of an H₀ bar and the saddle where it dies can be located. When several pixels around the cell share the value, the first in row order is reported. With a periodic direction the coordinate is reduced into the box. **All bars are written, including the many of tiny persistence that noise produces.**
- `betti.csv`: *r* is the threshold *t* (decreasing for `superlevel`, increasing for `sublevel`), at every distinct value of the field or at `field_betti_levels` equally spaced values; `beta0`, `beta1` are the Betti numbers of *V*<sub>*t*</sub>, and `wraps` the number of wrapping classes born by *t*.
- `summary.csv`: `nx`, `ny`; `n_free` = pixels in the domain; `phi` = fraction of `nan` cells; `f_min`, `f_max`, `f_mean` over the domain; `beta0`, `beta1` of the whole domain (the last level); `wrap_dim`; `r_wrap1`, `r_star`: the values at which the first and the second wrapping class are born; `branching` = `beta1 / n_free`; for H₀ and H₁, the usual `h*_n` (finite bars), `h*_essential`, `h*_per_free`, the median, 0.9 quantile and maximum persistence, `h*_total` (total persistence, the sum of the finite persistences) and `h*_entropy` (persistent entropy of the finite bars), plus **`h*_n_above`**, the number of finite bars with persistence > `min_persistence`. The `w_*` and `d_max` columns are `nan` or 0.

Since the persistent entropy and the total persistence are sums over all the finite bars, they depend on the noise floor. Compare images with the same `min_persistence` in `h*_n_above`, or filter `bars.csv` yourself before computing statistics.

### Cost and validation

A 300 × 300 field takes 70 to 110 ms on one core for reading and analysing it, and 90 to 150 ms of wall time with the bars and Betti curves written (a smooth field, a noisy one and white noise; Ryzen 5 5600X, `-O3 -march=native`). 60 noisy fields of 300 × 300 take 5 s on one thread and 0.9 s on the 12 threads of the machine. Two practical points for a large series of images:
- `betti.csv` has one row per distinct value of the field, up to 90 000 rows for a 300 × 300 image. Set `betti_file:` empty, or `field_betti_levels: 100`, if the curves are not needed.
- The results of all images are kept in memory until the end, about 6 MB per noisy 300 × 300 field. Process a few hundred images per run.

`tests/test_persistence2D.cpp` checks hand-computable fields (one bump, two bumps with a saddle, a ring ridge, the effect of the corner contact, the `nan` cases above, the seam in a periodic direction, the wrapping loop of a cylinder, the Betti numbers (1, 2, 1) of a torus, superlevel against sublevel of the negated field) and the strict reader. `tests/test_field_crosscheck.py` compares the program, on 20 random smooth fields (half of them with a `nan` mask) and five direction and boundary settings, with code written independently: H₀ by a union-find with the elder rule (identical finite bars and essential births), the Euler characteristic β₀ − β₁ (+ β₂ of a whole torus) at thousands of levels against a direct count of vertices, edges and squares, and the position of every bar.

## Performance

Measurements are on one core of a Ryzen 5 5600X, with obstacle fraction 0.4, `signed` filtration and L1 distance. The `free` filtration takes about the same time.

| Map | Time per map | Memory |
|---|---|---|
| 120 × 120 | 14 ms | — |
| 240 × 240 | 60 ms | 26 MB |
| 512 × 512 | 0.32 s | 110 MB |
| 1024 × 1024 | 1.4 s | 430 MB |

The continuum filtrations are in [their own section](#resolution-cost-and-validation). Maps are processed in parallel. 200 maps of 120 × 120 take 2.7 s on one thread and 0.4 s on the 12 threads of the same machine.

## Caveats

- **Thin structures give few levels.** The width filtration resolves shapes wider than a few lattice spacings. Near the percolation threshold of a dense obstacle lattice, almost every free site touches an obstacle and almost every wall is one site thick. The filtration then has only two or three levels, and the information is in the topology at *r* = 1 (β₀, β₁, wrap dimension) rather than in the persistence. See [Roadmap](#roadmap) for filtrations that resolve smaller scales.
- **L1 widths are integers**, so many bars share the same birth and death. Use `metric: l2` for finer levels; the topology at *r* = 1 does not depend on the metric.
- **`signed` mode has a gap at zero.** Free widths are ≥ 1 and wall thicknesses are ≥ 1, so there is no level *r* = 0. A bar that dies inside a wall of thickness *d* has persistence *r*<sub>*b*</sub> + *d*. Crossing the thinnest wall, from *r* = 1 to *r* = −1, already adds 2.
- **Open boundaries** have no wrapping classes, so *r*\* and *r*<sub>wrap1</sub> are `nan`. Use `boundary_obstacle: true` when the frame of the image is a physical wall. Without it, the free space near the frame is as wide as its distance to the nearest obstacle inside the image.
- **Continuum filtrations on a grid** (`centres`, `height`) are as accurate as the `pixel`; for V traps and their barriers prefer `height_exact`.
- **Scalar fields** are filtered on the values you give. Noise makes thousands of bars of tiny persistence (a white-noise 300 × 300 field has about 10 000 finite H₀ bars and 18 000 H₁ bars); the entropy and the total persistence include all of them, so smooth the field or use `h*_n_above` with a `min_persistence` above the noise. Equal values (plateaus, quantised images) give bars of zero length, which are not reported. H₁ and the positions of a field depend on the pixel connectivity, which is fixed (corner contacts connect, see [Scalar fields](#scalar-fields-field)). The `nan` hole of a domain is an essential H₁ class.
- **The top dimension.** GUDHI's persistent cohomology skips the top dimension of the complex unless asked. `persistence2D` asks, so that the whole torus has β = (1, 2, 1).

## Tests

`ctest --test-dir build` runs four suites.

`tests/test_persistence2D.cpp` holds the unit tests:
- **Hand-computable topology:** empty torus β = (1, 2, 1), open square β = (1, 0, 0), punctured torus with *r*\* = *L*/2, the blocks pattern (β₁ = blocks + 1, *r*\* = half the channel), a wall with *r*\* = −2, and a checkerboard that separates 4- from 8-connectivity.
- **Euler characteristic:** at every level of 288 random maps, χ(*V*<sub>*r*</sub>) counted cell by cell (vertices − edges + squares) equals β₀ − β₁ + β₂ from the bars. This covers both metrics, both boundary conditions, both connectivities and both filtrations.
- **Signed versus free:** the two filtrations agree for *r* ≥ 1.
- **Distances:** both transforms against brute force, periodic, open and with a boundary obstacle.
- **Readers:** every input format reads the same map, a `.map` and its PGM give identical diagrams, and malformed headers and parameter files are rejected.
- **Continuum:** the `.obs` reader and its errors; the distance to the centres against brute force (periodic and open); a pair of obstacles with an analytic cusp and barrier, on the grid (within a pixel) and exact (to 10⁻¹²); two stacked pairs; a triangular lattice whose chambers are born at *a*/√3 and die at *a*/2; and `height_exact` against a fine grid on a random arrangement.
- **Rips on lattice maps:** the minimum image in y, a ring of 8 obstacles around a free site (one H₁ bar [1/2, 1)), `rips_points: free` as the complement, periodic and open clouds of the same map.
- **Rips:** a pair (bar `[0, 1/2)`, death at the midpoint); the minimum image across *x* = 0 and its absence with `walls_x`; a unit square (H₁ `[1/2, √2/2)`, and essential if truncated below); a triangular lattice (all H₀ bars die at *a*/2, no finite H₁, one loop around the cylinder); H₀ against Prim's minimum spanning tree on 120 random points; the errors.

- **Scalar fields:** hand-computed bumps, saddles, a ring, masked domains, periodic directions, the duality between superlevel and sublevel, the strict reader and the parameters (see [Scalar fields](#scalar-fields-field)).

- **Point clouds and distance matrices:**
  - two triples of points in R⁸ (H₀ merges at √2/2 and √102/2, no H₁, Betti curve 6, 2, 1), and H₀ unchanged under any `max_radius`;
  - regular *n*-gons in R⁷ (n = 9, 12, 20, 31), whose single H₁ bar has the closed form [*R* sin(π/*n*), *R* sin(π⌈*n*/3⌉/*n*)) of Adamaszek and Adams, and the loop essential when `max_radius` stops short of it;
  - points against distances (identical bars, bit for bit), independence of the order of the points, invariance under a reflection;
  - Ripser against the Simplex_tree engine on a 5 × 6 lattice, whose distances tie at the threshold, at six truncations, and against `rips_persistence` (the 2D Rips code) on random planar points, H₀ and H₁;
  - the strict readers (every rejection listed under [Point clouds](#point-clouds-and-distance-matrices)) and the writer.

`tests/test_cloud_crosscheck.py` (ctest `persistence2D_cloud_crosscheck`) compares the program with SciPy on 10 random clouds of 200 points in R⁵⁰, from points and from distance matrices: the finite H₀ deaths times 2 are the heights of `scipy.cluster.hierarchy.linkage(..., "single")` (largest relative deviation 0 in the 10 clouds, tolerance 10⁻¹²), β₀ at 30 radii per cloud is the number of components given by `scipy.sparse.csgraph.connected_components`, and H₀ does not change with `max_radius`. It is skipped (exit code 77) without SciPy.

`tests/test_field_crosscheck.py` is the independent check of `filtration: field`: a union-find for H₀, a direct Euler-characteristic count and the bar positions, on 20 random fields (see above).

`tests/test_cli.py` is the end-to-end test of the executable and the Python scripts:
- the values of the examples above;
- error handling and exit codes;
- `obstacle: light`;
- the readers and figure script in `scripts/`;
- the continuum filtrations and `rips` on a small `.obs` file, and the errors for a mismatch between the file and the filtration;
- `filtration: field` on a field written by `p2d.write_field`, the example field, and the errors;
- `filtration: rips` on files written by `p2d.write_points` and `p2d.write_distances`, the summary and Betti outputs, the `p2d` readers and writers, and the errors (wrong filtration, malformed files).

## Roadmap

- **Smoothed-field filtration:** superlevel sets of the local obstacle density averaged with a kernel of width σ, to resolve shape at scales of a few sites where the width filtration has too few levels.
- **User-provided scalar fields:** done in 1.1.0 (`filtration: field`, see [above](#scalar-fields-field)). Pending: the V-construction (4-connectivity) for fields, and Betti curves of a user-chosen list of thresholds.
- **Component and loop statistics at *r* = 1:** size distributions of the free clusters and of the loops.
- **`height_exact` extensions:** H₁ with the winding classes told apart, and the `walls_x` boundary.
- **Point-pattern persistence, in two steps:**
  1. **Vietoris–Rips complex of the obstacle centres**: done in 0.3.0 (`filtration: rips`, see [above](#point-pattern-persistence-rips)).
  2. **Alpha complex of the centres (pending)**, periodic in x, to compare with `centres` without a grid. It will use GUDHI's `Alpha_complex`, which needs **CGAL** (Delaunay triangulation), as an **optional dependency** (a CMake option, off by default). CGAL is GPL-licensed, so a build with it is GPL as a whole and the default build stays MIT; the [License](#license) section says so. hyperGalton2D already computes this filtration in `scripts/topology/alpha_persistence.py` (SciPy), cross-checked against GUDHI, which gives a reference for the tests, and `rips` H₀ must equal its H₀ exactly.
- **Point clouds:** done in 1.2.0 (H₀ and H₁ of any cloud or distance matrix, see [above](#point-clouds-and-distance-matrices)). Pending: H₂, the vertices of the birth and death simplices in `bars.csv`, and a sparse (approximate) Rips complex for clouds of more than 20 000 points.
- **Three-dimensional maps.**

## References

1. <a id="ref-felzenszwalb"></a>P. F. Felzenszwalb and D. P. Huttenlocher, *Distance transforms of sampled functions*, Theory of Computing **8**, 415–428 (2012). [doi:10.4086/toc.2012.v008a019](https://doi.org/10.4086/toc.2012.v008a019)
2. <a id="ref-robins"></a>V. Robins, M. Saadatfar, O. Delgado-Friedrichs and A. P. Sheppard, *Percolating length scales from topological persistence analysis of micro-CT images of porous materials*, Water Resources Research **52**, 315–329 (2016). [doi:10.1002/2015WR017937](https://doi.org/10.1002/2015WR017937)
3. <a id="ref-gudhi"></a>C. Maria, J.-D. Boissonnat, M. Glisse and M. Yvinec, *The Gudhi library: simplicial complexes and persistent homology*, in *Mathematical Software – ICMS 2014*, Lecture Notes in Computer Science **8592**, 167–174 (Springer, 2014). [doi:10.1007/978-3-662-44199-2_28](https://doi.org/10.1007/978-3-662-44199-2_28). The GUDHI Project, *GUDHI User and Reference Manual*, https://gudhi.inria.fr/doc/latest/
4. <a id="ref-wagner"></a>H. Wagner, C. Chen and E. Vuçini, *Efficient computation of persistent homology for cubical data*, in *Topological Methods in Data Analysis and Visualization II*, Mathematics and Visualization, 91–106 (Springer, 2012). [doi:10.1007/978-3-642-23175-9_7](https://doi.org/10.1007/978-3-642-23175-9_7)
5. <a id="ref-bleile"></a>B. Bleile, A. Garin, T. Heiss, K. Maggs and V. Robins, *The persistent homology of dual digital image constructions*, in *Research in Computational Topology 2*, Association for Women in Mathematics Series, 1–26 (Springer, 2022). [doi:10.1007/978-3-030-95519-9_1](https://doi.org/10.1007/978-3-030-95519-9_1)
6. <a id="ref-kong"></a>T. Y. Kong and A. Rosenfeld, *Digital topology: introduction and survey*, Computer Vision, Graphics, and Image Processing **48**, 357–393 (1989). [doi:10.1016/0734-189X(89)90147-3](https://doi.org/10.1016/0734-189X(89)90147-3)
7. <a id="ref-elz"></a>H. Edelsbrunner, D. Letscher and A. Zomorodian, *Topological persistence and simplification*, Discrete & Computational Geometry **28**, 511–533 (2002). [doi:10.1007/s00454-002-2885-2](https://doi.org/10.1007/s00454-002-2885-2)
8. <a id="ref-eh"></a>H. Edelsbrunner and J. Harer, *Computational Topology: An Introduction* (American Mathematical Society, 2010). [doi:10.1090/mbk/069](https://doi.org/10.1090/mbk/069)
9. <a id="ref-entropy"></a>H. Chintakunta, T. Gentimis, R. Gonzalez-Diaz, M.-J. Jimenez and H. Krim, *An entropy-based persistence barcode*, Pattern Recognition **48**, 391–401 (2015). [doi:10.1016/j.patcog.2014.06.023](https://doi.org/10.1016/j.patcog.2014.06.023)
10. <a id="ref-pi"></a>H. Adams, T. Emerson, M. Kirby, R. Neville, C. Peterson, P. Shipman, S. Chepushtanova, E. Hanson, F. Motta and L. Ziegelmeier, *Persistence images: a stable vector representation of persistent homology*, Journal of Machine Learning Research **18**(8), 1–35 (2017). https://jmlr.org/papers/v18/16-337.html
11. <a id="ref-otter"></a>N. Otter, M. A. Porter, U. Tillmann, P. Grindrod and H. A. Harrington, *A roadmap for the computation of persistent homology*, EPJ Data Science **6**, 17 (2017). [doi:10.1140/epjds/s13688-017-0109-5](https://doi.org/10.1140/epjds/s13688-017-0109-5). A practical introduction to the field and its software.
12. <a id="ref-hg"></a>hyperGalton2D, the granular Galton board in Box2D whose obstacle arrangements and V traps this mode was built for: https://github.com/manuxch/hyperGalton2D

## License

[MIT](LICENSE). GUDHI is distributed under the MIT license. Some GUDHI modules depend on CGAL, which is GPL-licensed. `persistence2D` uses none of them (the Rips complex needs only Boost). The planned alpha-complex mode (see the [Roadmap](#roadmap)) will need CGAL and will be an optional build.
