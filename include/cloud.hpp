// Vietoris-Rips persistence (H0, H1) of a point cloud in any dimension, or of a distance matrix.
//
// Two plain-text input formats, detected by the first line (see README.md):
//
//   # format: points 1          # format: distances 1
//   # n: 3                      # n: 3
//   # dim: 2                    # <free provenance lines, `# key: value`>
//   # <free provenance lines>   0 1 2
//   0 0                         1 0 1.5
//   1 0                         2 1.5 0
//   0 2
//
// The rows of `points` have `dim` numbers; the matrix of `distances` is n x n, symmetric (within a tolerance), with a
// zero diagonal and no negative entry. Neither admits nan or inf.
#pragma once

#include "persistence.hpp"

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace p2d {

enum class CloudKind { none, points, distances };

struct CloudFile {
    CloudKind kind = CloudKind::none;
    std::size_t n = 0;                 // points
    std::size_t dim = 0;               // dimension of the points (0 for a distance matrix)
    std::vector<double> points;        // n x dim, row-major (kind points)
    std::vector<double> dist;          // n x n, row-major, symmetrised, zero diagonal (kind distances)
    std::vector<std::pair<std::string, std::string>> provenance;   // other `# key: value` header lines, in order
};

// Largest number of points: the dense n x n matrix of distances is kept in memory (8 n^2 bytes).
constexpr std::size_t kCloudMaxPoints = 20000;

// Reads the first line only: `# format: points 1` or `# format: distances 1`; CloudKind::none otherwise.
CloudKind cloud_format(const std::string& path);
// Strict readers; throw std::runtime_error with the origin (file name) and line number. The tolerance of the
// symmetry and of the zero diagonal of a distance matrix is 1e-9 times its largest entry; the stored matrix is
// symmetrised (mean of the two entries) with an exact zero diagonal.
CloudFile read_cloud(const std::string& path);
CloudFile parse_cloud(const std::string& text, const std::string& origin = "<string>");
// Writer (tests, conversions); numbers in the shortest round-trip form.
void write_cloud(const std::string& path, const CloudFile& c);

// Dense n x n matrix of distances: Euclidean for points, the stored matrix for distances.
std::vector<double> cloud_distances(const CloudFile& c);

// Single-linkage merge heights: the n - 1 edges of a minimum spanning tree of the complete graph (Prim, O(n^2)),
// sorted increasingly. `d` is a dense n x n matrix.
std::vector<double> mst_edges(const std::vector<double>& d, std::size_t n);

// How H1 is computed. `ripser` is the Ripser of GUDHI (gudhi/ripser.h, GUDHI >= 3.13 [VERIFICAR first release]):
// implicit coboundaries, so it needs no list of simplices (N = 3000 points of dimension 300, complete complex:
// 9 s, 0.6 GB). `simplex_tree` builds the Rips complex up to triangles in GUDHI's Simplex_tree and computes its
// persistent cohomology: about 300 bytes per triangle (15 million triangles = 4 GB), kept for GUDHI installations
// without ripser.h and as an independent check in the tests. `automatic` = ripser if the header exists.
enum class CloudEngine { automatic, ripser, simplex_tree };
bool cloud_ripser_available();

struct CloudResult {
    std::vector<Bar> bars;           // H0 and H1; positions (x, y, xs, ys) are NaN
    double max_radius = 0.0;         // the radius used (half the largest distance if 0 was asked)
    std::size_t n_edges = 0;         // pairs of points at distance <= 2 max_radius
};

// Rips complex filtered by radius r = (edge length) / 2, as for the point patterns of rips.hpp (a simplex enters at half
// its longest edge). Only edges up to 2 * max_radius enter the complex: H1 is exact up to max_radius, and the H1
// classes not yet filled at max_radius are essential. max_radius <= 0 keeps every edge (no truncation, no essential
// H1 class: the complete complex is a simplex). H0 does NOT depend on max_radius: it is always complete, computed from
// the minimum spanning tree of the whole graph (the single-linkage merge heights): births at 0, deaths at half the
// MST edges (zero-length bars, duplicate points, are not reported), and one essential class. For a truncated complex,
// it agrees with the H0 of the Rips complex up to max_radius (the components still apart there merge later).
//
// The `simplex_tree` engine counts the triangles first and throws std::runtime_error, with the counts, above 5e7.
CloudResult cloud_persistence(const CloudFile& c, double max_radius, CloudEngine engine = CloudEngine::automatic);

}  // namespace p2d
