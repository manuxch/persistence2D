// User-provided scalar fields on a lattice: sublevel or superlevel persistence of any real-valued image.
#pragma once

#include "persistence.hpp"

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace p2d {

// A scalar field on an nx x ny lattice of square pixels (plain-text format `# format: field 1`, see README.md).
// Pixel (i, j) has flat index i + nx * j; row j = 0 is the first data row and the LOWEST y. NaN marks a cell
// outside the domain.
struct FieldFile {
    std::size_t nx = 0, ny = 0;
    double pixel = 0.0;                  // pixel side, physical units
    double x0 = 0.0, y0 = 0.0;           // physical x of the left edge, physical y of the bottom edge
    std::vector<double> values;          // nx * ny, NaN outside the domain
    std::vector<std::pair<std::string, std::string>> provenance;   // other `# key: value` header lines, in order

    std::size_t index(std::size_t i, std::size_t j) const { return i + nx * j; }
};

bool is_field_file(const std::string& path);   // first line is `# format: field 1`
// Strict readers; throw std::runtime_error with the origin (file name) and line number.
FieldFile read_field(const std::string& path);
FieldFile parse_field(const std::string& text, const std::string& origin = "<string>");
// Writer (the tests, conversions); NaN is written as `nan`, other values with the shortest round-trip form.
void write_field(const std::string& path, const FieldFile& f);

// superlevel: V_t = {f >= t}, filtered from the highest t to the lowest (births are above deaths).
// sublevel:   V_t = {f <= t}, from the lowest t to the highest (births are below deaths).
enum class FieldDirection { superlevel, sublevel };

struct FieldOptions {
    FieldDirection direction = FieldDirection::superlevel;
    bool periodic_x = false;   // the left and right edges are the same line (a cylinder, or a torus with periodic_y)
    bool periodic_y = false;
    // Thresholds of the Betti curves: 0 = every distinct value of the field (up to nx * ny rows per image); N >= 2 =
    // N equally spaced values from the first to the last level of the filtration (f_max down to f_min for superlevel).
    std::size_t betti_levels = 0;
};

struct FieldResult {
    std::size_t n_domain = 0;       // pixels that are not NaN
    double f_min = 0.0, f_max = 0.0, f_mean = 0.0;
    // Bars in the units of the field: birth > death (superlevel) or birth < death (sublevel). Positions are the
    // centres of a pixel that realises the value: x, y of the birth, xs, ys of the death (NaN if essential), in
    // physical units; with periodic_x, x is reduced into [x0, x0 + nx pixel) (y likewise).
    std::vector<Bar> bars;
    std::vector<double> levels;     // distinct values of the field on the domain, in filtration order
    // Betti numbers of V_t at each level, and the number of wrapping H1 classes (periodic domains only) already born.
    std::vector<int> beta0, beta1, wraps;
};

// Persistence of the closed union of the pixels with f >= t (or f <= t): top-cell construction (T-construction;
// 8-connectivity of the pixels of V_t), a lower cell enters with the first pixel that contains it. NaN pixels are
// not in the complex: the domain may be non-convex, and a NaN hole around which V_t closes a loop gives an essential
// H1 class (the loop is real in the domain). Essential classes are those that never die in the domain.
// `wraps` marks the essential H1 classes that also survive the filling of the NaN cells: with periodic_x or
// periodic_y they are the loops that wind around the cylinder or torus.
FieldResult compute_field(const FieldFile& f, const FieldOptions& opt);

}  // namespace p2d
