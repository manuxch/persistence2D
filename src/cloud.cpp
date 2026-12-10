#include "cloud.hpp"

#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Rips_complex.h>
// -DP2D_NO_RIPSER forces the Simplex_tree fallback (tested in a separate build).
#if __has_include(<gudhi/ripser.h>) && !defined(P2D_NO_RIPSER)
#include <gudhi/ripser.h>
#define P2D_HAVE_RIPSER 1
#else
#define P2D_HAVE_RIPSER 0
#endif
#include <gudhi/Simplex_tree.h>

#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace p2d {

namespace {

using Complex = Gudhi::Simplex_tree<>;   // double filtration values (fast_persistence stores floats)
using Field = Gudhi::persistent_cohomology::Field_Zp;
using Cohomology = Gudhi::persistent_cohomology::Persistent_cohomology<Complex, Field>;

constexpr const char* kMagicPoints = "# format: points 1";
constexpr const char* kMagicDistances = "# format: distances 1";
constexpr std::size_t kMaxDim = std::size_t{1} << 20;
constexpr std::size_t kMaxValues = 500'000'000;   // n * dim of a point file

std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r");
    if (b == std::string::npos) return {};
    return s.substr(b, s.find_last_not_of(" \t\r") - b + 1);
}

bool to_size(const std::string& tok, std::size_t& v) {
    if (tok.empty()) return false;
    const auto r = std::from_chars(tok.data(), tok.data() + tok.size(), v);
    return r.ec == std::errc() && r.ptr == tok.data() + tok.size();
}

// Appends the numbers of one row to `out`; returns the count, or -1 if a token is not a number, -2 if it is nan or inf.
// Stops counting after `limit` tokens (more than expected is an error anyway).
long parse_row(std::string_view s, std::vector<double>& out, std::size_t limit, std::string& bad) {
    std::size_t i = 0, count = 0;
    auto space = [](char c) { return c == ' ' || c == '\t' || c == '\r'; };
    while (true) {
        while (i < s.size() && space(s[i])) ++i;
        if (i >= s.size()) break;
        std::size_t j = i;
        while (j < s.size() && !space(s[j])) ++j;
        std::string_view tok = s.substr(i, j - i);
        i = j;
        if (count >= limit) return static_cast<long>(limit) + 1;
        const char* b = tok.data();
        const char* e = b + tok.size();
        if (*b == '+') ++b;
        double v;
        const auto r = b == e ? std::from_chars_result{e, std::errc::invalid_argument} : std::from_chars(b, e, v);
        if (r.ec != std::errc() || r.ptr != e) { bad = std::string(tok); return -1; }
        if (!std::isfinite(v)) { bad = std::string(tok); return -2; }
        out.push_back(v);
        ++count;
    }
    return static_cast<long>(count);
}

CloudFile parse_stream(std::istream& in, const std::string& origin) {
    auto fail = [&](int lineno, const std::string& msg) -> void {
        throw std::runtime_error(lineno > 0 ? std::format("{}:{}: {}", origin, lineno, msg) : std::format("{}: {}", origin, msg));
    };
    std::string line;
    if (!std::getline(in, line)) fail(1, "empty file");
    CloudFile c;
    const std::string first = trim(line);
    if (first == kMagicPoints) c.kind = CloudKind::points;
    else if (first == kMagicDistances) c.kind = CloudKind::distances;
    else fail(1, std::string("the first line must be '") + kMagicPoints + "' or '" + kMagicDistances + "'");
    const bool pts = c.kind == CloudKind::points;

    bool have_n = false, have_dim = false, data = false;
    std::vector<std::string> seen;
    std::size_t row = 0, rows_expected = 0, cols_expected = 0;
    std::vector<double> buf;
    int lineno = 1;
    while (std::getline(in, line)) {
        ++lineno;
        std::string_view t(line);
        while (!t.empty() && (t.front() == ' ' || t.front() == '\t' || t.front() == '\r')) t.remove_prefix(1);
        while (!t.empty() && (t.back() == ' ' || t.back() == '\t' || t.back() == '\r')) t.remove_suffix(1);
        if (t.empty()) continue;
        if (t[0] == '#') {
            if (data) fail(lineno, "header line after the first data row");
            const auto colon = t.find(':');
            if (colon == std::string_view::npos) continue;   // a plain comment
            const std::string key = trim(std::string(t.substr(1, colon - 1))), val = trim(std::string(t.substr(colon + 1)));
            if (std::find(seen.begin(), seen.end(), key) != seen.end()) fail(lineno, std::format("duplicate key '{}'", key));
            seen.push_back(key);
            if (key == "n") {
                if (!to_size(val, c.n) || c.n < 1 || c.n > kCloudMaxPoints)
                    fail(lineno, std::format("'n' must be an integer in [1, {}], got '{}'", kCloudMaxPoints, val));
                have_n = true;
            } else if (key == "dim" && pts) {
                if (!to_size(val, c.dim) || c.dim < 1 || c.dim > kMaxDim)
                    fail(lineno, std::format("'dim' must be an integer in [1, {}], got '{}'", kMaxDim, val));
                have_dim = true;
            } else if (key != "format") {
                c.provenance.emplace_back(key, val);
            }
            continue;
        }
        if (!data) {
            if (!have_n || (pts && !have_dim)) fail(lineno, pts ? "data before the header keys n and dim are both given" : "data before the header key n is given");
            if (pts && c.n * c.dim > kMaxValues) fail(lineno, std::format("n * dim = {} is too large", c.n * c.dim));
            data = true;
            rows_expected = c.n;
            cols_expected = pts ? c.dim : c.n;
            buf.reserve(rows_expected * cols_expected);
        }
        if (row >= rows_expected) fail(lineno, std::format("more than n = {} data rows", rows_expected));
        std::string bad;
        const long k = parse_row(t, buf, cols_expected, bad);
        if (k == -1) fail(lineno, std::format("'{}' is not a number", bad));
        if (k == -2) fail(lineno, std::format("'{}': nan and inf are not allowed", bad));
        if (static_cast<std::size_t>(k) > cols_expected) fail(lineno, std::format("more than {} values in the row", cols_expected));
        if (static_cast<std::size_t>(k) < cols_expected) fail(lineno, std::format("{} values in the row, expected {}", k, cols_expected));
        ++row;
    }
    if (!have_n || (pts && !have_dim)) fail(0, pts ? "header lacks n or dim" : "header lacks n");
    if (row != c.n) fail(0, std::format("{} data rows, n = {}", row, c.n));

    if (pts) {
        c.points = std::move(buf);
        return c;
    }
    const std::size_t n = c.n;
    double scale = 0.0;
    for (double v : buf) scale = std::max(scale, std::abs(v));
    const double tol = 1e-9 * scale;
    for (std::size_t i = 0; i < n; ++i) {
        if (std::abs(buf[i * n + i]) > tol) fail(0, std::format("diagonal entry ({}, {}) = {} is not zero", i, i, buf[i * n + i]));
        for (std::size_t j = 0; j < n; ++j) {
            if (buf[i * n + j] < 0) fail(0, std::format("negative distance {} at ({}, {})", buf[i * n + j], i, j));
            if (j > i && std::abs(buf[i * n + j] - buf[j * n + i]) > tol)
                fail(0, std::format("the matrix is not symmetric: ({}, {}) = {} and ({}, {}) = {}", i, j, buf[i * n + j], j, i, buf[j * n + i]));
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        buf[i * n + i] = 0.0;
        for (std::size_t j = i + 1; j < n; ++j) buf[i * n + j] = buf[j * n + i] = 0.5 * (buf[i * n + j] + buf[j * n + i]);
    }
    c.dist = std::move(buf);
    return c;
}

}  // namespace

CloudKind cloud_format(const std::string& path) {
    std::ifstream in(path);
    std::string line;
    if (!in || !std::getline(in, line)) return CloudKind::none;
    const std::string t = trim(line);
    return t == kMagicPoints ? CloudKind::points : t == kMagicDistances ? CloudKind::distances : CloudKind::none;
}

CloudFile parse_cloud(const std::string& text, const std::string& origin) {
    std::istringstream in(text);
    return parse_stream(in, origin);
}

CloudFile read_cloud(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::format("{}: cannot open", path));
    return parse_stream(in, path);
}

void write_cloud(const std::string& path, const CloudFile& c) {
    const bool pts = c.kind == CloudKind::points;
    if (c.kind == CloudKind::none) throw std::invalid_argument("write_cloud: no kind");
    if (pts ? c.points.size() != c.n * c.dim : c.dist.size() != c.n * c.n) throw std::invalid_argument("write_cloud: size does not match n (and dim)");
    const auto parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write", path));
    out << (pts ? kMagicPoints : kMagicDistances) << std::format("\n# n: {}\n", c.n);
    if (pts) out << std::format("# dim: {}\n", c.dim);
    for (const auto& [k, v] : c.provenance) out << "# " << k << ": " << v << '\n';
    const std::size_t cols = pts ? c.dim : c.n;
    const auto& data = pts ? c.points : c.dist;
    for (std::size_t i = 0; i < c.n; ++i) {
        for (std::size_t j = 0; j < cols; ++j) out << (j ? " " : "") << std::format("{}", data[i * cols + j]);
        out << '\n';
    }
    out.close();
    if (out.fail()) throw std::runtime_error(std::format("{}: write failed (disk full?)", path));
}

std::vector<double> cloud_distances(const CloudFile& c) {
    if (c.kind == CloudKind::distances) return c.dist;
    if (c.kind != CloudKind::points) throw std::invalid_argument("cloud_distances: empty cloud");
    const std::size_t n = c.n, m = c.dim;
    std::vector<double> d(n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double* a = &c.points[i * m];
        for (std::size_t j = i + 1; j < n; ++j) {
            const double* b = &c.points[j * m];
            double s = 0.0;
            for (std::size_t k = 0; k < m; ++k) s += (a[k] - b[k]) * (a[k] - b[k]);
            d[i * n + j] = d[j * n + i] = std::sqrt(s);
        }
    }
    return d;
}

std::vector<double> mst_edges(const std::vector<double>& d, std::size_t n) {
    std::vector<double> key(n, std::numeric_limits<double>::infinity()), edges;
    std::vector<char> in(n, 0);
    edges.reserve(n ? n - 1 : 0);
    std::size_t cur = 0;
    in[0] = 1;
    for (std::size_t step = 1; step < n; ++step) {
        std::size_t best = n;
        double bv = std::numeric_limits<double>::infinity();
        for (std::size_t j = 0; j < n; ++j) {
            if (in[j]) continue;
            key[j] = std::min(key[j], d[cur * n + j]);
            if (key[j] < bv) { bv = key[j]; best = j; }
        }
        in[best] = 1;
        edges.push_back(bv);
        cur = best;
    }
    std::sort(edges.begin(), edges.end());
    return edges;
}

namespace {

constexpr std::size_t kMaxTriangles = 50'000'000;   // simplex_tree engine

void add_h0(const std::vector<double>& mst, std::vector<Bar>& bars) {
    // The whole single-linkage tree; a merge at distance 0 (a duplicate point) is not a feature.
    for (double e : mst) {
        if (e <= 1e-12) continue;
        Bar b;
        b.dim = 0;
        b.birth = 0.0;
        b.death = 0.5 * e;
        bars.push_back(b);
    }
    Bar b;
    b.dim = 0;
    b.essential = true;
    bars.push_back(b);
}

// A pair of equal length (up to rounding of the distances) is not a feature.
void add_h1(double birth_edge, double death_edge, bool essential, std::vector<Bar>& bars) {
    if (!essential && death_edge - birth_edge <= 1e-12 * (1.0 + birth_edge)) return;
    Bar b;
    b.dim = 1;
    b.birth = 0.5 * birth_edge;
    b.essential = essential;
    if (!essential) b.death = 0.5 * death_edge;
    bars.push_back(b);
}

// H1 with GUDHI's Simplex_tree (Rips complex up to triangles, persistent cohomology).
void h1_simplex_tree(const std::vector<double>& d, std::size_t n, double edge_max, std::vector<Bar>& bars) {
    const std::size_t W = (n + 63) / 64;
    std::vector<std::uint64_t> adj(n * W, 0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j)
            if (d[i * n + j] <= edge_max) {
                adj[i * W + j / 64] |= std::uint64_t{1} << (j % 64);
                adj[j * W + i / 64] |= std::uint64_t{1} << (i % 64);
            }
    std::size_t three = 0, n_edges = 0;   // every triangle is seen from its three edges
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j)
            if (adj[i * W + j / 64] >> (j % 64) & 1) {
                ++n_edges;
                for (std::size_t w = 0; w < W; ++w) three += static_cast<std::size_t>(std::popcount(adj[i * W + w] & adj[j * W + w]));
            }
    if (three / 3 > kMaxTriangles)
        throw std::runtime_error(std::format("rips: {} edges and {} triangles exceed the {} that the simplex_tree engine accepts; lower max_radius",
                                             n_edges, three / 3, kMaxTriangles));
    std::vector<std::size_t> ids(n);
    std::iota(ids.begin(), ids.end(), std::size_t{0});
    Gudhi::rips_complex::Rips_complex<double> rips(ids, edge_max, [&](std::size_t i, std::size_t j) { return d[i * n + j]; });
    Complex st;
    rips.create_complex(st, 2);   // triangles are enough for H0 and H1
    st.initialize_filtration();
    Cohomology pcoh(st, true);
    pcoh.init_coefficients(2);
    pcoh.compute_persistent_cohomology(0.0);
    for (const auto& pair : pcoh.get_persistent_pairs()) {
        const auto birth = std::get<0>(pair), death = std::get<1>(pair);
        if (st.dimension(birth) != 1) continue;
        const bool ess = death == st.null_simplex();
        add_h1(st.filtration(birth), ess ? 0.0 : st.filtration(death), ess, bars);
    }
}

#if P2D_HAVE_RIPSER
struct RipserMatrix {
    const std::vector<double>& d;
    std::size_t n;
    std::size_t size() const { return n; }
    double operator()(std::size_t i, std::size_t j) const { return d[i * n + j]; }
};

void h1_ripser(const std::vector<double>& d, std::size_t n, double edge_max, std::vector<Bar>& bars) {
    Gudhi::ripser::Full_distance_matrix<Gudhi::ripser::TParams2<double>> fm(RipserMatrix{d, n});
    int dim = 0;
    Gudhi::ripser::ripser_auto(std::move(fm), 1, edge_max, 2, [&](int k) { dim = k; }, [&](double birth, double death) {
        if (dim == 1) add_h1(birth, death, std::isinf(death), bars);
    });
}
#endif

}  // namespace

bool cloud_ripser_available() { return P2D_HAVE_RIPSER != 0; }

CloudResult cloud_persistence(const CloudFile& c, double max_radius, CloudEngine engine) {
    const std::size_t n = c.n;
    if (n == 0) throw std::invalid_argument("rips: no points");
    if (max_radius < 0 || std::isnan(max_radius)) throw std::invalid_argument("rips: max_radius must be positive");
    if (engine == CloudEngine::automatic) engine = cloud_ripser_available() ? CloudEngine::ripser : CloudEngine::simplex_tree;
    if (engine == CloudEngine::ripser && !cloud_ripser_available())
        throw std::invalid_argument("rips: this build has no gudhi/ripser.h (needs a newer GUDHI)");
    const std::vector<double> d = cloud_distances(c);
    const std::vector<double> mst = mst_edges(d, n);

    CloudResult res;
    const double dmax = *std::max_element(d.begin(), d.end());
    res.max_radius = max_radius > 0 ? max_radius : 0.5 * dmax;
    // A threshold of at least the largest distance keeps every edge; the exact value only has to be >= dmax.
    const double edge_max = max_radius > 0 ? 2.0 * max_radius : dmax;
    add_h0(mst, res.bars);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i + 1; j < n; ++j) res.n_edges += d[i * n + j] <= edge_max;
    if (n < 3 || res.n_edges < 3) return res;   // no loop without three edges
    if (engine == CloudEngine::ripser) {
#if P2D_HAVE_RIPSER
        h1_ripser(d, n, edge_max, res.bars);
#endif
    } else {
        h1_simplex_tree(d, n, edge_max, res.bars);
    }
    return res;
}

}  // namespace p2d
