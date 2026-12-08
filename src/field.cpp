#include "field.hpp"

#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Bitmap_cubical_complex_periodic_boundary_conditions_base.h>
#include <gudhi/Persistent_cohomology.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace p2d {

namespace {

using Base = Gudhi::cubical_complex::Bitmap_cubical_complex_periodic_boundary_conditions_base<double>;
using Complex = Gudhi::cubical_complex::Bitmap_cubical_complex<Base>;
using Field = Gudhi::persistent_cohomology::Field_Zp;
using Cohomology = Gudhi::persistent_cohomology::Persistent_cohomology<Complex, Field>;

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr const char* kMagic = "# format: field 1";
constexpr std::size_t kMaxSide = 1u << 20;   // GUDHI indexes cells with 32-bit-sized products on some paths

std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r");
    if (b == std::string::npos) return {};
    return s.substr(b, s.find_last_not_of(" \t\r") - b + 1);
}

// Whole-token number: the entire string must be consumed. Accepts nan/NaN/inf spellings (inf is rejected later).
bool to_double(const std::string& tok, double& v) {
    const char* b = tok.data();
    const char* e = b + tok.size();
    if (b != e && *b == '+') ++b;
    if (b == e) return false;
    const auto r = std::from_chars(b, e, v);
    return r.ec == std::errc() && r.ptr == e;
}

bool to_size(const std::string& tok, std::size_t& v) {
    if (tok.empty()) return false;
    const auto r = std::from_chars(tok.data(), tok.data() + tok.size(), v);
    return r.ec == std::errc() && r.ptr == tok.data() + tok.size();
}

}  // namespace

bool is_field_file(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    return in && std::getline(in, line) && trim(line) == kMagic;
}

FieldFile parse_field(const std::string& text, const std::string& origin) {
    auto fail = [&](int lineno, const std::string& msg) -> void {
        throw std::runtime_error(lineno > 0 ? std::format("{}:{}: {}", origin, lineno, msg) : std::format("{}: {}", origin, msg));
    };
    std::istringstream in(text);
    std::string line;
    if (!std::getline(in, line) || trim(line) != kMagic) fail(1, std::string("the first line must be '") + kMagic + "'");

    FieldFile f;
    bool have_nx = false, have_ny = false, have_pixel = false, have_x0 = false, have_y0 = false;
    std::vector<std::string> seen;
    std::size_t row = 0;
    bool data = false;
    int lineno = 1;
    while (std::getline(in, line)) {
        ++lineno;
        const std::string t = trim(line);
        if (t.empty()) continue;
        if (t[0] == '#') {
            if (data) fail(lineno, "header line after the first data row");
            const auto colon = t.find(':');
            if (colon == std::string::npos) continue;   // a plain comment
            const std::string key = trim(t.substr(1, colon - 1)), val = trim(t.substr(colon + 1));
            if (std::find(seen.begin(), seen.end(), key) != seen.end()) fail(lineno, std::format("duplicate key '{}'", key));
            seen.push_back(key);
            auto number = [&](double& v, bool positive) {
                if (!to_double(val, v) || !std::isfinite(v) || (positive && !(v > 0)))
                    fail(lineno, std::format("bad value '{}' for '{}'", val, key));
            };
            auto count = [&](std::size_t& v) {
                if (!to_size(val, v) || v < 2 || v > kMaxSide) fail(lineno, std::format("'{}' must be an integer in [2, {}], got '{}'", key, kMaxSide, val));
            };
            if (key == "nx") { count(f.nx); have_nx = true; }
            else if (key == "ny") { count(f.ny); have_ny = true; }
            else if (key == "pixel") { number(f.pixel, true); have_pixel = true; }
            else if (key == "x0") { number(f.x0, false); have_x0 = true; }
            else if (key == "y0") { number(f.y0, false); have_y0 = true; }
            else if (key != "format") f.provenance.emplace_back(key, val);
            continue;
        }
        // Data row.
        if (!data) {
            if (!(have_nx && have_ny && have_pixel && have_x0 && have_y0))
                fail(lineno, "data before the header keys nx, ny, pixel, x0 and y0 are all given");
            data = true;
            f.values.reserve(f.nx * f.ny);
        }
        if (row >= f.ny) fail(lineno, std::format("more than ny = {} data rows", f.ny));
        std::istringstream ls(t);
        std::string tok;
        std::size_t n = 0;
        while (ls >> tok) {
            double v;
            if (!to_double(tok, v)) fail(lineno, std::format("'{}' is not a number", tok));
            if (std::isinf(v)) fail(lineno, "infinite values are not allowed (use nan for cells outside the domain)");
            f.values.push_back(v);
            ++n;
        }
        if (n != f.nx) fail(lineno, std::format("{} values in the row, nx = {}", n, f.nx));
        ++row;
    }
    if (!(have_nx && have_ny && have_pixel && have_x0 && have_y0)) fail(0, "header lacks nx, ny, pixel, x0 or y0");
    if (row != f.ny) fail(0, std::format("{} data rows, ny = {}", row, f.ny));
    if (std::all_of(f.values.begin(), f.values.end(), [](double v) { return std::isnan(v); })) fail(0, "every cell is nan");
    return f;
}

FieldFile read_field(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::format("{}: cannot open", path));
    std::stringstream ss;
    ss << in.rdbuf();
    return parse_field(ss.str(), path);
}

void write_field(const std::string& path, const FieldFile& f) {
    if (f.values.size() != f.nx * f.ny) throw std::invalid_argument("write_field: values.size() != nx * ny");
    const auto parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write", path));
    out << kMagic << std::format("\n# nx: {}\n# ny: {}\n# pixel: {}\n# x0: {}\n# y0: {}\n", f.nx, f.ny, f.pixel, f.x0, f.y0);
    for (const auto& [k, v] : f.provenance) out << "# " << k << ": " << v << '\n';
    for (std::size_t j = 0; j < f.ny; ++j) {
        for (std::size_t i = 0; i < f.nx; ++i) {
            const double v = f.values[i + f.nx * j];
            out << (i ? " " : "") << (std::isnan(v) ? std::string("nan") : std::format("{}", v));
        }
        out << '\n';
    }
    out.close();
    if (out.fail()) throw std::runtime_error(std::format("{}: write failed (disk full?)", path));
}

namespace {

// Number of elements of the sorted vector `v` that are <= x.
int count_le(const std::vector<double>& v, double x) {
    return static_cast<int>(std::upper_bound(v.begin(), v.end(), x) - v.begin());
}

}  // namespace

FieldResult compute_field(const FieldFile& f, const FieldOptions& opt) {
    const std::size_t nx = f.nx, ny = f.ny;
    if (nx < 2 || ny < 2) throw std::invalid_argument("the field must be at least 2 x 2");
    if (f.values.size() != nx * ny) throw std::invalid_argument("field: values.size() != nx * ny");
    if (!(f.pixel > 0)) throw std::invalid_argument("field: pixel must be positive");
    if ((opt.periodic_x && nx < 3) || (opt.periodic_y && ny < 3))
        throw std::invalid_argument("a periodic direction needs at least 3 pixels");

    const bool super = opt.direction == FieldDirection::superlevel;
    const double sgn = super ? -1.0 : 1.0;   // GUDHI computes sublevel persistence of u = sgn * f
    FieldResult res;
    std::vector<double> u(nx * ny);
    double top = -std::numeric_limits<double>::infinity(), sum = 0.0;
    res.f_min = std::numeric_limits<double>::infinity();
    res.f_max = -res.f_min;
    for (std::size_t i = 0; i < u.size(); ++i) {
        const double v = f.values[i];
        if (std::isnan(v)) continue;
        if (std::isinf(v)) throw std::invalid_argument("field: infinite value");
        u[i] = sgn * v;
        top = std::max(top, u[i]);
        res.f_min = std::min(res.f_min, v);
        res.f_max = std::max(res.f_max, v);
        sum += v;
        ++res.n_domain;
    }
    if (res.n_domain == 0) throw std::invalid_argument("field: every cell is nan");
    res.f_mean = sum / static_cast<double>(res.n_domain);

    // Cells outside the domain enter last, at a sentinel above every value: bars born there are dropped, and bars
    // that die there are essential in the domain. A bar that survives even the filling of the NaN cells is
    // an H1 class of the whole box (cylinder or torus): the loops that wind around it.
    const bool masked = res.n_domain < u.size();
    const double sentinel = top + std::max(1.0, std::abs(top));
    if (masked)
        for (std::size_t i = 0; i < u.size(); ++i)
            if (std::isnan(f.values[i])) u[i] = sentinel;

    const std::vector<unsigned> dims{static_cast<unsigned>(nx), static_cast<unsigned>(ny)};   // x fastest
    Complex cpx(dims, u, std::vector<bool>{opt.periodic_x, opt.periodic_y}, true);
    Cohomology pcoh(cpx, true);   // true: also the top dimension (H2 of a whole torus)
    pcoh.init_coefficients(2);
    pcoh.compute_persistent_cohomology();

    // Cell layout of GUDHI, per axis: 2n cells if periodic, 2n + 1 otherwise; even = vertex line, odd = pixel.
    const std::size_t ex = opt.periodic_x ? 2 * nx : 2 * nx + 1;
    // Centre of a pixel in the closure of `cell` whose value is `val`.
    auto locate = [&](std::size_t cell, double val, double& x, double& y) {
        const std::size_t kx = cell % ex, ky = cell / ex;
        auto candidates = [](std::size_t k, std::size_t n, bool per, std::size_t out[2]) {
            if (k % 2 == 1) { out[0] = out[1] = (k - 1) / 2; return; }
            const std::size_t v = k / 2;   // vertex line between pixels v - 1 and v
            out[0] = v == 0 ? (per ? n - 1 : 0) : v - 1;
            out[1] = v >= n ? (per ? 0 : n - 1) : v;
        };
        std::size_t ci[2], cj[2];
        candidates(kx, nx, opt.periodic_x, ci);
        candidates(ky, ny, opt.periodic_y, cj);
        std::size_t bi = ci[0], bj = cj[0];
        bool found = false;
        for (std::size_t j : cj)
            for (std::size_t i : ci)
                if (!found && u[i + nx * j] == val) { bi = i; bj = j; found = true; }
        x = f.x0 + (static_cast<double>(bi) + 0.5) * f.pixel;
        y = f.y0 + (static_cast<double>(bj) + 0.5) * f.pixel;
    };

    const auto null = cpx.null_simplex();
    for (const auto& pair : pcoh.get_persistent_pairs()) {
        const auto bc = std::get<0>(pair), dc = std::get<1>(pair);
        const double fb = cpx.filtration(bc);
        if (masked && fb >= sentinel) continue;
        Bar b;
        b.dim = static_cast<int>(cpx.dimension(bc));
        b.birth = sgn * fb + 0.0;   // + 0.0: no negative zero
        locate(static_cast<std::size_t>(bc), fb, b.x, b.y);
        if (dc == null) {
            b.essential = true;
            b.wraps = b.dim == 1;
        } else {
            const double fd = cpx.filtration(dc);
            if (masked && fd >= sentinel) {
                b.essential = true;
            } else {
                b.death = sgn * fd + 0.0;
                locate(static_cast<std::size_t>(dc), fd, b.xs, b.ys);
            }
        }
        res.bars.push_back(b);
    }

    // Levels in filtration order and the Betti curves by a sweep (births and deaths sorted, in u = sgn * f).
    res.levels.reserve(res.n_domain);
    for (double v : f.values)
        if (!std::isnan(v)) res.levels.push_back(v);
    std::sort(res.levels.begin(), res.levels.end());
    res.levels.erase(std::unique(res.levels.begin(), res.levels.end()), res.levels.end());
    if (super) std::reverse(res.levels.begin(), res.levels.end());
    if (opt.betti_levels == 1) throw std::invalid_argument("field: betti_levels must be 0 or at least 2");
    if (opt.betti_levels >= 2 && res.levels.size() > 1) {
        const double first = res.levels.front(), last = res.levels.back();
        res.levels.assign(opt.betti_levels, last);
        for (std::size_t k = 0; k + 1 < opt.betti_levels; ++k)
            res.levels[k] = first + (last - first) * static_cast<double>(k) / static_cast<double>(opt.betti_levels - 1);
    }

    std::vector<double> births[2], deaths[2], wrap_births;
    for (const auto& b : res.bars) {
        if (b.wraps) wrap_births.push_back(sgn * b.birth);
        if (b.dim > 1) continue;
        births[b.dim].push_back(sgn * b.birth);
        if (!b.essential) deaths[b.dim].push_back(sgn * b.death);
    }
    for (auto& v : births) std::sort(v.begin(), v.end());
    for (auto& v : deaths) std::sort(v.begin(), v.end());
    std::sort(wrap_births.begin(), wrap_births.end());
    for (double t : res.levels) {
        const double ut = sgn * t;
        res.beta0.push_back(count_le(births[0], ut) - count_le(deaths[0], ut));
        res.beta1.push_back(count_le(births[1], ut) - count_le(deaths[1], ut));
        res.wraps.push_back(count_le(wrap_births, ut));
    }
    return res;
}

}  // namespace p2d
