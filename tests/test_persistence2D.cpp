// Unit tests for persistence2D. No framework: each check prints its result and the exit code counts failures
// (run with ctest, or ./build/test_persistence2D).
#include "cloud.hpp"
#include "continuum.hpp"
#include "descriptors.hpp"
#include "distance.hpp"
#include "field.hpp"
#include "grid.hpp"
#include "output.hpp"
#include "params.hpp"
#include "persistence.hpp"
#include "rips.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

using namespace p2d;

namespace {

int failures = 0;

void check(bool ok, const std::string& what) {
    std::cout << (ok ? "  ok   " : "  FAIL ") << what << '\n';
    if (!ok) ++failures;
}

Grid empty_grid(std::size_t nx, std::size_t ny) {
    Grid g;
    g.nx = nx;
    g.ny = ny;
    g.obstacle.assign(nx * ny, 0);
    return g;
}

Grid random_grid(std::size_t nx, std::size_t ny, double phi, unsigned seed) {
    Grid g = empty_grid(nx, ny);
    std::mt19937 rng(seed);
    std::bernoulli_distribution occ(phi);
    for (auto& c : g.obstacle) c = occ(rng) ? 1 : 0;
    return g;
}

// q x q cells, each with a b x b obstacle block in its corner: free channels of width q - b.
Grid blocks_grid(std::size_t L, std::size_t q, std::size_t b) {
    Grid g = empty_grid(L, L);
    for (std::size_t y = 0; y < L; ++y)
        for (std::size_t x = 0; x < L; ++x)
            if (x % q < b && y % q < b) g.obstacle[g.index(x, y)] = 1;
    return g;
}

PersistenceOptions opts(Metric m = Metric::l1, bool periodic = true, int conn = 4, bool boundary = false,
                        Filtration filt = Filtration::free) {
    PersistenceOptions o;
    o.filtration = filt;
    o.distance.metric = m;
    o.distance.periodic = periodic;
    o.distance.boundary_obstacle = boundary;
    o.connectivity = conn;
    return o;
}

// Euler characteristic of the cubical complex of the sites with w >= r, counted cell by cell.
long euler_direct(const Grid& g, const PersistenceResult& res, double r, bool periodic, int conn) {
    const auto& w = res.w;
    const long nx = static_cast<long>(g.nx), ny = static_cast<long>(g.ny);
    auto in = [&](long x, long y) {
        if (periodic) { x = (x % nx + nx) % nx; y = (y % ny + ny) % ny; }
        else if (x < 0 || y < 0 || x >= nx || y >= ny) return false;
        const auto i = static_cast<std::size_t>(x + nx * y);
        return res.in_filtration(g, i) && w[i] >= r;
    };
    long v = 0, e = 0, f = 0;
    if (conn == 4) {  // sites are vertices; edges join 4-neighbours; squares need their four corners
        const long ex = periodic ? nx : nx - 1, ey = periodic ? ny : ny - 1;
        for (long y = 0; y < ny; ++y)
            for (long x = 0; x < nx; ++x) v += in(x, y);
        for (long y = 0; y < ny; ++y)
            for (long x = 0; x < ex; ++x) e += in(x, y) && in(x + 1, y);
        for (long y = 0; y < ey; ++y)
            for (long x = 0; x < nx; ++x) e += in(x, y) && in(x, y + 1);
        for (long y = 0; y < ey; ++y)
            for (long x = 0; x < ex; ++x) f += in(x, y) && in(x + 1, y) && in(x, y + 1) && in(x + 1, y + 1);
    } else {  // sites are pixels; a corner or an edge is present if some pixel containing it is
        const long cx = periodic ? nx : nx + 1, cy = periodic ? ny : ny + 1;
        for (long y = 0; y < ny; ++y)
            for (long x = 0; x < nx; ++x) f += in(x, y);
        for (long y = 0; y < cy; ++y)  // corner (x, y) touches pixels (x-1..x, y-1..y)
            for (long x = 0; x < cx; ++x) v += in(x - 1, y - 1) || in(x, y - 1) || in(x - 1, y) || in(x, y);
        for (long y = 0; y < cy; ++y)  // horizontal edge from corner (x, y): pixels (x, y-1) and (x, y)
            for (long x = 0; x < nx; ++x) e += in(x, y - 1) || in(x, y);
        for (long y = 0; y < ny; ++y)  // vertical edge from corner (x, y): pixels (x-1, y) and (x, y)
            for (long x = 0; x < cx; ++x) e += in(x - 1, y) || in(x, y);
    }
    return v - e + f;
}

long euler_from_bars(const std::vector<Bar>& bars, double r) {
    return betti_at(bars, 0, r) - betti_at(bars, 1, r) + betti_at(bars, 2, r);
}

void test_empty_torus() {
    std::cout << "empty torus\n";
    const Grid g = empty_grid(8, 8);
    const auto res = compute_persistence(g, opts());
    check(betti_at(res.bars, 0, 1) == 1 && betti_at(res.bars, 1, 1) == 2 && betti_at(res.bars, 2, 1) == 1,
          "8 x 8 torus without obstacles: beta = (1, 2, 1)");
    check(wraps_at(res.bars, 1) == 2, "both H1 classes wrap");
    const auto open = compute_persistence(g, opts(Metric::l1, false));
    check(betti_at(open.bars, 0, 1) == 1 && betti_at(open.bars, 1, 1) == 0 && betti_at(open.bars, 2, 1) == 0,
          "open square without obstacles: beta = (1, 0, 0)");
}

void test_single_obstacle() {
    std::cout << "single obstacle on a 10 x 10 torus\n";
    Grid g = empty_grid(10, 10);
    g.obstacle[0] = 1;
    const auto res = compute_persistence(g, opts());
    const Summary s = summarize(g, res);
    check(s.w_max == 10.0, std::format("w_max = L = 10 (got {})", s.w_max));
    check(s.beta0 == 1 && s.beta1 == 2 && s.wrap_dim == 2, "punctured torus: beta0 = 1, beta1 = 2, both wrap");
    check(s.r_star == 5.0 && s.r_wrap1 == 5.0, std::format("r* = r_wrap1 = L/2 = 5 (got {}, {})", s.r_star, s.r_wrap1));
    check(s.h0.n_finite == 0 && s.h0.n_essential == 1, "one H0 class, born at the farthest site");
}

void test_blocks() {
    std::cout << "blocks: L = 24, q = 6, block 2 x 2 (16 blocks, channels of width 4)\n";
    const Grid g = blocks_grid(24, 6, 2);
    const auto res = compute_persistence(g, opts());
    const Summary s = summarize(g, res);
    check(s.beta0 == 1, "free space connected");
    check(s.beta1 == 16 + 1, std::format("beta1 = blocks + 1 = 17 on the torus (got {})", s.beta1));
    check(s.wrap_dim == 2, "free space wraps in both directions");
    check(s.r_star == 2.0, std::format("r* = floor((channel + 1) / 2) = 2 (got {})", s.r_star));
    const auto open = compute_persistence(g, opts(Metric::l1, false));
    const Summary so = summarize(g, open);
    check(so.wrap_dim == 0 && std::isnan(so.r_star), "open boundary: nothing wraps, r* undefined");
    check(so.beta1 != s.beta1, std::format("periodic and open complexes differ (beta1 {} vs {})", s.beta1, so.beta1));
}

void test_connectivity() {
    std::cout << "connectivity on a 4 x 4 checkerboard\n";
    Grid g = empty_grid(4, 4);
    for (std::size_t y = 0; y < 4; ++y)
        for (std::size_t x = 0; x < 4; ++x) g.obstacle[g.index(x, y)] = (x + y) % 2;
    const auto r4 = compute_persistence(g, opts(Metric::l1, true, 4));
    const auto r8 = compute_persistence(g, opts(Metric::l1, true, 8));
    check(betti_at(r4.bars, 0, 1) == 8, "4-connectivity: 8 isolated free sites");
    check(betti_at(r8.bars, 0, 1) == 1, "8-connectivity: diagonal contacts join them into one component");
}

void test_euler_random() {
    std::cout << "Euler characteristic at every level, random maps\n";
    int bad = 0, cases = 0;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (double phi : {0.2, 0.45, 0.6})
            for (Metric m : {Metric::l1, Metric::l2})
                for (bool periodic : {true, false})
                    for (int conn : {4, 8})
                        for (Filtration filt : {Filtration::free, Filtration::signed_distance}) {
                            const Grid g = random_grid(17 + seed, 13 + 2 * seed, phi, seed * 97 + 1);
                            const auto res = compute_persistence(g, opts(m, periodic, conn, false, filt));
                            for (double r : levels(g, res)) {
                                ++cases;
                                if (euler_direct(g, res, r, periodic, conn) != euler_from_bars(res.bars, r)) ++bad;
                            }
                        }
    check(bad == 0, std::format("chi(V_r) from the cells equals beta0 - beta1 + beta2 ({} levels, {} mismatches)",
                                cases, bad));
}

void test_signed() {
    std::cout << "signed filtration\n";
    // It continues the free one: the same Betti numbers and wrap dimension at every free width.
    int bad = 0;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (double phi : {0.3, 0.5})
            for (int conn : {4, 8}) {
                const Grid g = random_grid(20, 16, phi, seed);
                const auto rf = compute_persistence(g, opts(Metric::l1, true, conn));
                const auto rs = compute_persistence(g, opts(Metric::l1, true, conn, false, Filtration::signed_distance));
                for (double r : levels(g, rf))
                    for (int d : {0, 1})
                        if (betti_at(rf.bars, d, r) != betti_at(rs.bars, d, r) || wraps_at(rf.bars, r) != wraps_at(rs.bars, r))
                            ++bad;
            }
    check(bad == 0, std::format("signed and free agree for r >= 1 ({} mismatches)", bad));

    // A vertical wall three sites thick on a 12 x 12 torus: the free space wraps only vertically; crossing the
    // wall needs its middle column (L1 thickness d = 2), so r* = -2.
    Grid g = empty_grid(12, 12);
    for (std::size_t y = 0; y < 12; ++y)
        for (std::size_t x = 0; x < 3; ++x) g.obstacle[g.index(x, y)] = 1;
    const auto rs = compute_persistence(g, opts(Metric::l1, true, 4, false, Filtration::signed_distance));
    const Summary s = summarize(g, rs);
    check(s.wrap_dim == 1 && s.beta0 == 1 && s.beta1 == 1, "free band: one wrapping loop");
    check(s.r_wrap1 == 5.0, std::format("r_wrap1 = widest free row = 5 (got {})", s.r_wrap1));
    check(s.r_star == -2.0 && s.d_max == 2.0, std::format("r* = -2, d_max = 2 (got {}, {})", s.r_star, s.d_max));
    check(betti_at(rs.bars, 2, -2) == 1, "the whole torus is reached: beta2 = 1");
}

void test_distances() {
    std::cout << "distance transforms against brute force\n";
    int bad = 0;
    for (unsigned seed = 1; seed <= 5; ++seed)
        for (bool periodic : {true, false})
            for (bool boundary : {false, true}) {
                if (periodic && boundary) continue;
                const Grid g = random_grid(15 + seed, 11 + seed, 0.08, seed);
                for (Metric m : {Metric::l1, Metric::l2}) {
                    DistanceOptions o{m, periodic, boundary};
                    const auto w = distance_to_obstacles(g, o);
                    const long nx = static_cast<long>(g.nx), ny = static_cast<long>(g.ny);
                    for (long y = 0; y < ny; ++y)
                        for (long x = 0; x < nx; ++x) {
                            double best = std::numeric_limits<double>::infinity();
                            auto consider = [&](double dx, double dy) {
                                const double d = m == Metric::l1 ? std::abs(dx) + std::abs(dy) : std::hypot(dx, dy);
                                best = std::min(best, d);
                            };
                            for (long oy = 0; oy < ny; ++oy)
                                for (long ox = 0; ox < nx; ++ox) {
                                    if (!g.obstacle[g.index(ox, oy)]) continue;
                                    double dx = std::abs(x - ox), dy = std::abs(y - oy);
                                    if (periodic) { dx = std::min(dx, nx - dx); dy = std::min(dy, ny - dy); }
                                    consider(dx, dy);
                                }
                            if (boundary) {  // obstacles at x = -1, x = nx, y = -1, y = ny
                                for (long ox = -1; ox <= nx; ++ox) { consider(x - ox, y + 1); consider(x - ox, ny - y); }
                                for (long oy = -1; oy <= ny; ++oy) { consider(x + 1, y - oy); consider(nx - x, y - oy); }
                            }
                            if (std::abs(w[g.index(x, y)] - best) > 1e-9) ++bad;
                        }
                }
            }
    check(bad == 0, std::format("L1 and L2, periodic, open and boundary_obstacle ({} mismatches)", bad));
}

void test_readers() {
    std::cout << "readers: the same map in every format\n";
    const auto dir = std::filesystem::temp_directory_path() / std::format("p2d_test_{}", ::getpid());
    std::filesystem::create_directories(dir);
    const Grid g = random_grid(13, 9, 0.4, 7);
    const auto path = [&](const char* name) { return (dir / name).string(); };

    write_pgm(path("dark.pgm"), g, ObstacleColor::dark);
    write_pgm(path("light.pgm"), g, ObstacleColor::light);
    write_text(path("map.txt"), g);
    {
        std::ofstream out(path("map.map"));
        out << "# chasers-map v1\nL: 13\nkind: random  # comment\n---\n";  // not square: L check must fail
    }
    {
        std::ofstream out(path("raw.pgm"), std::ios::binary);  // P5, maxval 255, obstacles dark (0)
        out << "P5\n# comment\n13 9\n255\n";
        for (auto c : g.obstacle) out.put(c ? char(0) : char(255));
    }
    {
        std::ofstream out(path("raw.pbm"), std::ios::binary);  // P4, bit 1 = black = obstacle
        out << "P4\n13 9\n";
        for (std::size_t y = 0; y < g.ny; ++y) {
            unsigned char byte = 0;
            for (std::size_t x = 0; x < g.nx; ++x) {
                if (g.obstacle[g.index(x, y)]) byte |= static_cast<unsigned char>(1u << (7 - x % 8));
                if (x % 8 == 7 || x + 1 == g.nx) { out.put(static_cast<char>(byte)); byte = 0; }
            }
        }
    }
    {
        std::ofstream out(path("plain.pbm"));
        out << "P1\n13 9\n";
        for (std::size_t i = 0; i < g.size(); ++i) out << int(g.obstacle[i]);  // packed digits are legal
        out << '\n';
    }
    auto same = [&](const Grid& h) { return h.nx == g.nx && h.ny == g.ny && h.obstacle == g.obstacle; };
    check(same(read_grid(path("dark.pgm"), ObstacleColor::dark)), "P2, obstacles dark");
    check(same(read_grid(path("light.pgm"), ObstacleColor::light)), "P2, obstacles light");
    check(same(read_grid(path("raw.pgm"), ObstacleColor::dark)), "P5");
    check(same(read_grid(path("raw.pbm"), ObstacleColor::dark)), "P4");
    check(same(read_grid(path("plain.pbm"), ObstacleColor::dark)), "P1 with packed digits");
    check(same(read_grid(path("map.txt"))), "text");
    check(detect_format(path("map.map")) == FileFormat::chasers_map, "chasers .map detected");

    // A square chasers map, compared with its PGM version through the whole pipeline.
    const Grid sq = random_grid(16, 16, 0.35, 11);
    {
        std::ofstream out(path("sq.map"));
        out << std::format("# chasers-map v1\nL: 16\nkind: random\nn_obs: {}\n---\n", sq.n_obstacles());
        for (std::size_t y = 0; y < 16; ++y) {
            for (std::size_t x = 0; x < 16; ++x) out << (sq.obstacle[sq.index(x, y)] ? '#' : '.');
            out << '\n';
        }
    }
    write_pgm(path("sq.pgm"), sq, ObstacleColor::dark);
    const Grid a = read_grid(path("sq.map")), b = read_grid(path("sq.pgm"));
    check(a.header.at("kind") == "random", "header of the .map is parsed");
    const auto ra = compute_persistence(a, opts()), rb = compute_persistence(b, opts());
    bool equal = ra.bars.size() == rb.bars.size();
    for (std::size_t i = 0; equal && i < ra.bars.size(); ++i)
        equal = ra.bars[i].dim == rb.bars[i].dim && ra.bars[i].birth == rb.bars[i].birth &&
                ra.bars[i].death == rb.bars[i].death && ra.bars[i].essential == rb.bars[i].essential;
    check(equal, ".map and PGM of the same map give identical diagrams");

    bool threw = false;
    try { read_grid(path("map.map")); } catch (const std::runtime_error&) { threw = true; }
    check(threw, "a .map whose size disagrees with L is rejected");
    std::filesystem::remove_all(dir);
}

void test_quantile_and_params() {
    std::cout << "quantile and parameters\n";
    check(std::abs(quantile({4, 1, 3, 2}, 0.9) - 3.7) < 1e-12, "quantile matches numpy (linear)");
    check(std::abs(quantile({1, 2, 3, 4}, 0.5) - 2.5) < 1e-12, "median of an even sample");
    const Params p = parse_params(
        "metric: l2  # comment\nperiodic: false\nconnectivity: 8\ninput: a.pgm b.map\nfiltration: signed\n");
    check(p.persistence.distance.metric == Metric::l2 && !p.persistence.distance.periodic &&
              p.persistence.filtration == Filtration::signed_distance &&
              p.persistence.connectivity == 8 && p.inputs.size() == 2,
          "keys parsed");
    auto throws = [](const std::string& text) {
        try { parse_params(text); } catch (const std::runtime_error&) { return true; }
        return false;
    };
    check(throws("colour: dark\n"), "unknown key rejected");
    check(throws("connectivity: 6\n"), "invalid connectivity rejected");
    check(throws("metric: l1\nmetric: l2\n"), "duplicate key rejected");
    check(throws("boundary_obstacle: true\n"), "boundary_obstacle on a periodic lattice rejected");
}

}  // namespace


// --- Continuum filtrations (.obs input) -------------------------------------------------------------------

ObsFile make_obs(double Lx, double Ly, double R, std::vector<std::array<double, 2>> c, bool periodic = true) {
    ObsFile o;
    o.Lx = Lx;
    o.Ly = Ly;
    o.R = R;
    o.periodic_x = periodic;
    o.centres = std::move(c);
    return o;
}

void test_continuum() {
    std::cout << "continuum\n";
    // Reader: header, count check, errors.
    const auto dir = std::filesystem::temp_directory_path() / std::format("p2d_obs_{}", getpid());
    std::filesystem::create_directories(dir);
    auto write = [&](const std::string& name, const std::string& body) {
        std::ofstream(dir / name) << body;
        return (dir / name).string();
    };
    const std::string hdr = "# format: 1\n# Lx: 10\n# Ly: 6\n# R: 0.2\n# boundary: periodic_x\n";
    const auto good = write("good.obs", hdr + "# n_obstacles: 2\n# columns: x y\n4.5 3\n5.5 3\n");
    check(is_obs_file(good), "is_obs_file recognises '# format: 1'");
    const ObsFile o = read_obs(good);
    check(o.centres.size() == 2 && o.Lx == 10 && o.R == 0.2 && o.periodic_x, "read_obs: header and centres");
    check(!is_obs_file(write("map.txt", "..#\n")), "is_obs_file rejects a text map");
    auto throws = [&](const std::string& path) {
        try { read_obs(path); } catch (const std::runtime_error&) { return true; }
        return false;
    };
    check(throws(write("count.obs", hdr + "# n_obstacles: 3\n4.5 3\n")), "read_obs: wrong obstacle count");
    check(throws(write("nohdr.obs", "# format: 1\n# Lx: 10\n1 1\n")), "read_obs: missing header keys");
    check(throws(write("bnd.obs", "# format: 1\n# Lx: 10\n# Ly: 6\n# R: 0.2\n# boundary: periodic_xy\n1 1\n")),
          "read_obs: unsupported boundary");
    std::filesystem::remove_all(dir);

    // Distance to the nearest centre against brute force, with minimum image in x.
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> ux(0, 12), uy(0, 5);
    std::vector<std::array<double, 2>> pts;
    for (int i = 0; i < 40; ++i) pts.push_back({ux(rng), uy(rng)});
    for (bool per : {true, false}) {
        const ObsFile r = make_obs(12, 5, 0.2, pts, per);
        const std::size_t nx = 60, ny = 25;
        const auto d = centre_distance(r, nx, ny);
        double worst = 0;
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i) {
                const double x = (i + 0.5) * 12.0 / nx, y = (j + 0.5) * 5.0 / ny;
                double best = 1e9;
                for (const auto& p : pts) {
                    double dx = std::abs(p[0] - x);
                    if (per) dx = std::min(dx, 12 - dx);
                    best = std::min(best, std::hypot(dx, p[1] - y));
                }
                worst = std::max(worst, std::abs(best - d[i + nx * j]));
            }
        check(worst < 1e-12, std::format("centre_distance matches brute force (periodic={})", per));
    }

    // One V trap with a known barrier: two obstacles 2*delta apart side by side at height y0. A grain (rho = R + 1/2)
    // rests at the cusp, y0 + sqrt(rho^2 - delta^2), and escapes over the top of the discs, y0 + rho.
    {
        const double R = 0.2, rho = R + 0.5, delta = 0.5, y0 = 3.0;
        const ObsFile v = make_obs(10, 6, R, {{5 - delta, y0}, {5 + delta, y0}});
        ContinuumOptions co;
        co.pixel = 0.02;
        const auto res = compute_continuum(v, co);
        const Bar* trap = nullptr;
        int finite0 = 0, essential0 = 0;
        for (const auto& b : res.bars) {
            if (b.dim != 0) continue;
            (b.essential ? essential0 : finite0)++;
            if (!b.essential) trap = &b;
        }
        const double cusp = y0 + std::sqrt(rho * rho - delta * delta);
        check(finite0 == 1 && essential0 == 1, "height: one V trap and the global minimum");
        if (trap) {
            check(std::abs(trap->birth - cusp) < 0.03 && std::abs(trap->x - 5.0) < 0.03,
                  std::format("height: trap at the cusp ({:.3f}, {:.3f}) vs ({:.3f}, 5)", trap->y, trap->x, cusp));
            check(std::abs(trap->death - (y0 + rho)) < 0.03 && std::abs(trap->persistence() - (rho - std::sqrt(rho * rho - delta * delta))) < 0.04,
                  std::format("height: barrier {:.3f} vs {:.3f}", trap->persistence(), rho - std::sqrt(rho * rho - delta * delta)));
            check(std::abs(trap->ys - (y0 + rho)) < 0.03, "height: the saddle is at the height of the obstacle tops");
        }
        // The pair far enough apart is no trap: only the global minimum remains.
        const ObsFile w = make_obs(10, 6, R, {{5 - 0.8, y0}, {5 + 0.8, y0}});
        int f = 0;
        for (const auto& b : compute_continuum(w, co).bars)
            if (b.dim == 0 && !b.essential) ++f;
        check(f == 0, "height: obstacles farther apart than 2 rho make no trap");
    }

    // Distance filtration of a triangular lattice: every triangle is a chamber of the free space, born at the
    // circumradius a/sqrt(3) and dying at the bottleneck a/2.
    {
        const double a = 4.0;
        std::vector<std::array<double, 2>> c;
        const int ncol = 6, nrow = 8;
        for (int j = 0; j < nrow; ++j)
            for (int i = 0; i < ncol; ++i) c.push_back({a * (i + 0.5 * (j % 2)), a * std::sqrt(3.0) / 2 * j});
        const ObsFile lat = make_obs(ncol * a, nrow * a * std::sqrt(3.0) / 2, 0.2, c);
        ContinuumOptions co;
        co.mode = ContinuumMode::centres;
        co.pixel = 0.02;
        co.min_persistence = 0.04;   // two pixels: the distance field has discretisation noise
        const auto res = compute_continuum(lat, co);
        int inner = 0;
        double worst = 0;
        for (const auto& b : res.bars) {
            if (b.dim != 0 || b.essential || b.y < a || b.y > lat.Ly - a) continue;
            ++inner;
            worst = std::max({worst, std::abs(b.birth - a / std::sqrt(3.0)), std::abs(b.death - a / 2)});
        }
        // The band between y = a and Ly - a holds 2 triangles per obstacle of the rows in it.
        check(inner >= 2 * ncol * 2 && worst < 0.04, std::format("centres: {} chambers of the lattice, worst error {:.3f}", inner, worst));
    }
    // height_exact: the same pair is a trap with the barrier given by the formula, with no pixel error.
    {
        const double R = 0.2, rho = R + 0.5, delta = 0.5, y0 = 3.0;
        const ObsFile v = make_obs(10, 6, R, {{5 - delta, y0}, {5 + delta, y0}});
        const auto bars = height_exact(v, rho);
        const double cusp = y0 + std::sqrt(rho * rho - delta * delta);
        check(bars.size() == 1 && std::abs(bars[0].birth - cusp) < 1e-12 && std::abs(bars[0].death - (y0 + rho)) < 1e-12,
              "height_exact: a pair is one trap, cusp and barrier exact");
        const ObsFile w = make_obs(10, 6, R, {{5 - 0.8, y0}, {5 + 0.8, y0}});
        check(height_exact(w, rho).empty(), "height_exact: obstacles farther apart than 2 rho make no trap");
        // Three stacked pairs: the lower trap is covered by nothing, the upper pair sits above a disc top.
        const ObsFile st = make_obs(10, 12, R, {{4.5, 3}, {5.5, 3}, {4.5, 7}, {5.5, 7}});
        const auto b2 = height_exact(st, rho);
        int fin = 0;
        for (const auto& b : b2) fin += !b.essential;
        check(b2.size() == 2 && fin == 2, "height_exact: two separate pairs, two traps that both drain");
    }
    // Random arrangement: exact barriers against the pixel grid (grid error is about one pixel).
    {
        std::mt19937 g(11);
        std::uniform_real_distribution<double> ux(0, 8), uy(2.5, 6.5);
        std::vector<std::array<double, 2>> c;
        for (int i = 0; i < 28; ++i) c.push_back({ux(g), uy(g)});
        const ObsFile r = make_obs(8, 9, 0.2, c);
        const auto exact = height_exact(r, 0.7);
        ContinuumOptions co;
        co.pixel = 0.01;
        const auto grid = compute_continuum(r, co).bars;
        int checked = 0, bad = 0;
        for (const auto& e : exact) {
            if (e.essential || e.persistence() < 0.12) continue;
            ++checked;
            bool ok = false;
            for (const auto& b : grid) {
                if (b.dim != 0 || b.essential) continue;
                double dx = std::abs(b.x - e.x);
                dx = std::min(dx, 8 - dx);
                if (std::hypot(dx, b.y - e.y) < 0.05 && std::abs(b.persistence() - e.persistence()) < 0.05) ok = true;
            }
            bad += !ok;
        }
        check(checked > 3 && bad == 0, std::format("height_exact agrees with the fine grid on {} traps ({} mismatches)", checked, bad));
    }
}

void test_rips_grid() {
    std::cout << "rips on lattice maps\n";
    // Minimum image in y: two points 0.4 apart across the periodic y boundary join at radius 0.2.
    PointCloud pc;
    pc.Lx = pc.Ly = 10.0;
    pc.periodic_x = pc.periodic_y = true;
    pc.points = {{5.0, 0.2}, {5.0, 9.8}};
    auto b = rips_persistence(pc, 1.0);
    bool ok = false;
    for (const auto& x : b) ok = ok || (x.dim == 0 && !x.essential && std::abs(x.death - 0.2) < 1e-12);
    check(ok, "rips: minimum image in y (H0 dies at 0.2)");
    pc.periodic_y = false;
    b = rips_persistence(pc, 1.0);
    int ess0 = 0;
    for (const auto& x : b) ess0 += x.dim == 0 && x.essential;
    check(ess0 == 2, "rips: open in y, the two points stay apart up to max_radius");

    // A ring of 8 obstacles around one free site: the loop closes at radius 0.5 (unit edges) and is filled at 1
    // (the edges of length 2 across the ring complete the triangles).
    Grid g = empty_grid(12, 12);
    for (std::size_t y = 4; y < 7; ++y)
        for (std::size_t x = 4; x < 7; ++x)
            if (!(x == 5 && y == 5)) g.obstacle[g.index(x, y)] = 1;
    const PointCloud obs = point_cloud(g, true, true);
    check(obs.points.size() == 8 && obs.periodic_x && obs.periodic_y, "point_cloud: obstacle sites, periodic in x and y");
    b = rips_persistence(obs, 1.5);   // 6 * 1.5 < 12; the ring is filled at 1
    int h1 = 0;
    bool ring = false;
    for (const auto& x : b)
        if (x.dim == 1) {
            ++h1;
            ring = ring || (!x.essential && std::abs(x.birth - 0.5) < 1e-12 && std::abs(x.death - 1.0) < 1e-12);
        }
    check(h1 == 1 && ring, std::format("rips: the ring of 8 obstacles gives one H1 bar [0.5, 1) (got {} H1 bars)", h1));
    const PointCloud fr = point_cloud(g, true, false);
    check(fr.points.size() == 144 - 8, "point_cloud: rips_points free takes the complement");

    // Periodic and open complexes of the same random map differ (bars across the boundary).
    const Grid rg = random_grid(24, 24, 0.4, 5);
    const auto bp = rips_persistence(point_cloud(rg, true, true), 2.0);
    const auto bo = rips_persistence(point_cloud(rg, false, true), 2.0);
    check(bp.size() != bo.size(), std::format("rips: periodic and open lattice clouds differ ({} vs {} bars)", bp.size(), bo.size()));
}

void test_rips() {
    std::cout << "rips\n";
    auto make = [](double Lx, double Ly, bool periodic, std::vector<std::array<double, 2>> c) {
        ObsFile o;
        o.Lx = Lx;
        o.Ly = Ly;
        o.R = 0.2;
        o.periodic_x = periodic;
        o.centres = std::move(c);
        return o;
    };
    auto finite = [](const std::vector<Bar>& b, int dim) {
        std::vector<Bar> v;
        for (const auto& x : b) if (x.dim == dim && !x.essential) v.push_back(x);
        return v;
    };
    auto n_ess = [](const std::vector<Bar>& b, int dim) {
        int n = 0;
        for (const auto& x : b) n += x.dim == dim && x.essential;
        return n;
    };

    // Two points at distance 1: one H0 bar born at 0, dead at the radius 1/2, at the midpoint of the edge.
    auto b = rips_persistence(make(10, 6, true, {{4.5, 3}, {5.5, 3}}), 1.0);
    auto f0 = finite(b, 0);
    check(f0.size() == 1 && n_ess(b, 0) == 1 && n_ess(b, 1) == 0 && finite(b, 1).empty(), "pair: one finite and one essential H0, no H1");
    check(f0.size() == 1 && std::abs(f0[0].birth) < 1e-15 && std::abs(f0[0].death - 0.5) < 1e-12 && std::abs(f0[0].xs - 5.0) < 1e-12 &&
              std::abs(f0[0].ys - 3.0) < 1e-12,
          "pair: bar [0, 1/2) with the death cell at the midpoint of the edge");

    // Minimum image in x: 0.2 and 9.8 in a box of width 10 are 0.4 apart; with walls they are 9.6 apart.
    b = rips_persistence(make(10, 6, true, {{0.2, 3}, {9.8, 3}}), 0.5);
    f0 = finite(b, 0);
    check(f0.size() == 1 && std::abs(f0[0].death - 0.2) < 1e-12 && std::abs(f0[0].xs) < 1e-12, "periodic: minimum image across x = 0 (midpoint at x = 0)");
    b = rips_persistence(make(10, 6, false, {{0.2, 3}, {9.8, 3}}), 0.5);
    check(finite(b, 0).empty() && n_ess(b, 0) == 2, "walls_x: no wrap, two components");

    // Unit square: four edges of length 1 close a loop at 1/2; the diagonals (sqrt 2) fill it at sqrt(2)/2.
    b = rips_persistence(make(20, 20, true, {{5, 5}, {6, 5}, {6, 6}, {5, 6}}), 1.0);
    auto f1 = finite(b, 1);
    check(finite(b, 0).size() == 3 && n_ess(b, 0) == 1, "square: three finite H0 bars and one essential");
    check(f1.size() == 1 && std::abs(f1[0].birth - 0.5) < 1e-12 && std::abs(f1[0].death - std::sqrt(0.5)) < 1e-12,
          "square: H1 bar [1/2, sqrt(2)/2)");
    check(f1.size() == 1 && std::abs(f1[0].x - 5.5) < 1e-12 + 0.5 && f1[0].xs > 5.0 && f1[0].xs < 6.0 && f1[0].ys > 5.0 && f1[0].ys < 6.0,
          "square: killing triangle inside the square");

    // Truncation: with max_radius below sqrt(2)/2 the loop is still alive and the bar is essential.
    b = rips_persistence(make(20, 20, true, {{5, 5}, {6, 5}, {6, 6}, {5, 6}}), 0.6);
    check(n_ess(b, 1) == 1 && finite(b, 1).empty(), "square, max_radius 0.6: the loop is essential");

    // Triangular lattice, a = 1, on a cylinder: every H0 bar dies at 1/2 and the only loop is the one around x.
    {
        std::vector<std::array<double, 2>> c;
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 8; ++i) c.push_back({i + (j % 2 ? 0.5 : 0.0), 1.0 + j * std::sqrt(3.0) / 2});
        b = rips_persistence(make(8, 8, true, c), 1.0);
        bool all_half = true;
        for (const auto& x : finite(b, 0)) all_half = all_half && std::abs(x.death - 0.5) < 1e-12;
        check(finite(b, 0).size() == c.size() - 1 && all_half && n_ess(b, 0) == 1, "lattice: N - 1 H0 bars all dying at a/2");
        check(finite(b, 1).empty() && n_ess(b, 1) == 1, "lattice: no finite H1 (all triangles fill at a/2); one loop around x");
    }

    // Random points: the finite H0 deaths are half the edges of the minimum spanning tree (Prim, brute force).
    {
        std::mt19937 rng(11);
        std::uniform_real_distribution<double> ux(0, 12), uy(0, 8);
        std::vector<std::array<double, 2>> c;
        for (int i = 0; i < 120; ++i) c.push_back({ux(rng), uy(rng)});
        const ObsFile o = make(12, 8, true, c);
        auto d = [&](std::size_t i, std::size_t j) {
            double dx = c[j][0] - c[i][0];
            dx -= 12 * std::round(dx / 12);
            return std::hypot(dx, c[j][1] - c[i][1]);
        };
        std::vector<double> key(c.size(), 1e300), mst;
        std::vector<char> in(c.size(), 0);
        key[0] = 0;
        for (std::size_t it = 0; it < c.size(); ++it) {
            std::size_t u = c.size();
            for (std::size_t i = 0; i < c.size(); ++i) if (!in[i] && (u == c.size() || key[i] < key[u])) u = i;
            in[u] = 1;
            if (it) mst.push_back(key[u]);
            for (std::size_t i = 0; i < c.size(); ++i) if (!in[i]) key[i] = std::min(key[i], d(u, i));
        }
        std::sort(mst.begin(), mst.end());
        check(mst.back() / 2 < 1.9, "rips: max_radius 1.9 is above every MST edge / 2 of the 120 points");
        b = rips_persistence(o, 1.9);   // 6 * 1.9 < 12
        std::vector<double> got;
        for (const auto& x : finite(b, 0)) got.push_back(2 * x.death);
        std::sort(got.begin(), got.end());
        bool same = got.size() == mst.size();
        for (std::size_t i = 0; same && i < got.size(); ++i) same = std::abs(got[i] - mst[i]) < 1e-12;
        check(same && n_ess(b, 0) == 1, "random: finite H0 deaths = half the minimum-spanning-tree edges");
        bool ok = true;
        for (const auto& x : finite(b, 1)) ok = ok && x.persistence() > 0 && x.birth > 0;
        check(ok, "random: H1 bars have positive length");
    }

    // Errors and parameters.
    auto throws = [&](const ObsFile& o, double r) {
        try { rips_persistence(o, r); } catch (const std::invalid_argument&) { return true; }
        return false;
    };
    check(throws(make(10, 6, true, {{1, 1}, {2, 2}}), 2.5), "rips: max_radius too large for the periodic box");
    check(throws(make(12, 6, true, {{1, 1}, {2, 2}}), 2.5), "rips: 4 max_radius < L is not enough, 6 max_radius < L is required");
    // A row of points around a periodic box of width 12: the loop around x stays essential just below L / 6.
    {
        std::vector<std::array<double, 2>> row;
        for (int i = 0; i < 12; ++i) row.push_back({static_cast<double>(i), 3.0});
        const auto br = rips_persistence(make(12, 6, true, row), 1.99);
        check(n_ess(br, 1) == 1 && finite(br, 1).empty(), "rips: the loop around the periodic box is essential up to L / 6");
    }
    check(throws(make(10, 6, true, {}), 1.0), "rips: empty arrangement");
    check(std::abs(rips_default_radius(make(10, 6, true, {{1, 1}, {2, 2}, {3, 3}, {4, 4}, {5, 5}, {6, 5}})) - 1.5 * std::sqrt(10.0)) < 1e-12,
          "rips: default radius = 1.5 x mean spacing");
    const Params p = parse_params("filtration: rips\nmax_radius: 1.25\n");
    check(p.persistence.filtration == Filtration::rips && p.continuum.max_radius == 1.25 && describe(p) == "filtration=rips max_radius=1.25 rips_points=obstacles periodic=true obstacle=dark",
          "params: filtration rips, max_radius");
    bool bad = false;
    try { parse_params("max_radius: -1\n"); } catch (const std::runtime_error&) { bad = true; }
    check(bad, "params: negative max_radius is an error");
}

// ---------------------------------------------------------------------------------------------- scalar fields

// A field from rows in file order (row 0 = lowest y).
FieldFile make_field(const std::vector<std::vector<double>>& rows, double pixel = 1.0, double x0 = 0.0, double y0 = 0.0) {
    FieldFile f;
    f.ny = rows.size();
    f.nx = rows[0].size();
    f.pixel = pixel;
    f.x0 = x0;
    f.y0 = y0;
    for (const auto& r : rows) f.values.insert(f.values.end(), r.begin(), r.end());
    return f;
}

std::vector<Bar> bars_of(const FieldResult& r, int dim, bool essential) {
    std::vector<Bar> out;
    for (const auto& b : r.bars)
        if (b.dim == dim && b.essential == essential) out.push_back(b);
    return out;
}

bool rejected(const std::string& text) {
    try { parse_field(text); } catch (const std::runtime_error&) { return true; }
    return false;
}

void test_field() {
    std::cout << "scalar fields\n";
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const FieldOptions sup, sub{FieldDirection::sublevel, false, false};

    // One Gaussian bump: one essential H0 class, born at the maximum pixel, nothing else (superlevel). Position and
    // physical coordinates (pixel 0.5, x0 = 10, y0 = -2) are those of the centre of the maximum pixel.
    {
        FieldFile f;
        f.nx = 21; f.ny = 15; f.pixel = 0.5; f.x0 = 10; f.y0 = -2;
        std::size_t best = 0;
        for (std::size_t j = 0; j < f.ny; ++j)
            for (std::size_t i = 0; i < f.nx; ++i) {
                const double dx = (static_cast<double>(i) + 0.5) - 7.3, dy = (static_cast<double>(j) + 0.5) - 4.9;
                f.values.push_back(std::exp(-(dx * dx + dy * dy) / 9.0));
                if (f.values.back() > f.values[best]) best = f.values.size() - 1;
            }
        const auto r = compute_field(f, sup);
        const auto e0 = bars_of(r, 0, true);
        check(r.bars.size() == 1 && e0.size() == 1 && e0[0].birth == f.values[best], "bump: one essential H0 class, born at the maximum");
        check(std::abs(e0[0].x - (10 + 0.5 * (static_cast<double>(best % f.nx) + 0.5))) < 1e-12 &&
                  std::abs(e0[0].y - (-2 + 0.5 * (static_cast<double>(best / f.nx) + 0.5))) < 1e-12,
              "bump: the birth position is the centre of the maximum pixel in physical units");
        check(r.beta0.back() == 1 && r.beta1.back() == 0 && r.levels.front() == r.f_max && r.levels.back() == r.f_min,
              "bump: Betti numbers (1, 0) at the lowest level; levels in decreasing order");
        // Sublevel sets of a bump are a box with a hole: the essential component is born at the minimum (the other
        // corners of the box are local minima, finite H0 bars), and one H1 loop around the peak dies when the peak pixel
        // enters.
        const auto s = compute_field(f, sub);
        const auto s1 = bars_of(s, 1, false);
        check(bars_of(s, 0, true).size() == 1 && bars_of(s, 0, true)[0].birth == r.f_min && s1.size() == 1 &&
                  s1[0].death == r.f_max && s1[0].birth > r.f_min && s1[0].birth < r.f_max && s1[0].xs == e0[0].x && s1[0].ys == e0[0].y &&
                  s.levels.front() == r.f_min && s.levels.back() == r.f_max,
              "bump, sublevel: essential component at the minimum, one loop around the peak dying at the maximum; levels increasing");
    }

    // Two bumps of heights 1, 1/2 joined by a bridge of 1/4 over a zero background: one finite H0 bar [1/2 -> 1/4].
    {
        std::vector<std::vector<double>> rows(5, std::vector<double>(9, 0.0));
        rows[2][2] = 1.0; rows[2][6] = 0.5;
        rows[2][3] = rows[2][4] = rows[2][5] = 0.25;
        const auto r = compute_field(make_field(rows), sup);
        const auto fin = bars_of(r, 0, false), ess = bars_of(r, 0, true);
        check(fin.size() == 1 && ess.size() == 1 && ess[0].birth == 1.0 && fin[0].birth == 0.5 && fin[0].death == 0.25 &&
                  fin[0].persistence() == 0.25 && r.bars.size() == 2,
              "two bumps: one finite H0 bar (1/2, 1/4), one essential class born at 1, no H1");
        check(fin[0].x == 6.5 && fin[0].y == 2.5 && fin[0].ys == 2.5 && fin[0].xs >= 3.5 && fin[0].xs <= 5.5,
              "two bumps: birth at the lower peak, death in the bridge");
        // Betti curve: 1 at t = 1, 2 at t = 1/2, 1 at t = 1/4, 1 at 0.
        check(r.levels == std::vector<double>({1.0, 0.5, 0.25, 0.0}) && r.beta0 == std::vector<int>({1, 2, 1, 1}),
              "two bumps: beta0(t) = 1, 2, 1, 1");
        // Sublevel sets of the same field: the zero background is one component, and the peaks are holes. The hole
        // of the three-pixel-wide ridge (born at 0) is split by the bridge at 1/4: bars (0, 1) and (1/4, 1/2) of H1.
        const auto s = compute_field(make_field(rows), sub);
        auto s1 = bars_of(s, 1, false);
        std::sort(s1.begin(), s1.end(), [](const Bar& a, const Bar& b) { return a.birth < b.birth; });
        check(s.bars.size() == 3 && bars_of(s, 0, true).size() == 1 && bars_of(s, 0, true)[0].birth == 0.0 && s1.size() == 2 &&
                  s1[0].birth == 0.0 && s1[0].death == 1.0 && s1[1].birth == 0.25 && s1[1].death == 0.5 && s1[1].xs == 6.5,
              "two bumps, sublevel: one component at 0; H1 bars (0, 1) and (1/4, 1/2): the peaks are holes split by the bridge");
        FieldOptions thin;
        thin.betti_levels = 5;   // 1, 0.75, 0.5, 0.25, 0
        const auto th = compute_field(make_field(rows), thin);
        check(th.levels == std::vector<double>({1.0, 0.75, 0.5, 0.25, 0.0}) && th.beta0 == std::vector<int>({1, 1, 2, 1, 1}) && th.bars.size() == 2,
              "betti_levels: equally spaced thresholds, same bars");
        const auto m = analyse_field("m", make_field(rows), sup, 0.2);
        const auto m2 = analyse_field("m", make_field(rows), sup, 0.25);
        check(m.summary.h0.n_above == 1 && m2.summary.h0.n_above == 0 && m.summary.h1.n_above == 0 &&
                  m.summary.h0.total == 0.25 && m.summary.h0.entropy == 0.0 && m.format == "field-superlevel",
              "summary: n_above counts persistence > min_persistence; total persistence; zero entropy for one bar");
    }

    // A ring ridge around a centre pixel: the loop closes at the weakest side pixel (1/2) and the hole fills when the
    // centre enters (1/4): one H1 bar (1/2, 1/4). A weak corner pixel does not matter: the side pixels already
    // enclose the centre (the pixels touch at a corner: 8-connectivity of V_t).
    {
        std::vector<std::vector<double>> rows(7, std::vector<double>(7, 0.0));
        for (int j = 2; j <= 4; ++j)
            for (int i = 2; i <= 4; ++i) rows[j][i] = 1.0;
        rows[3][3] = 0.25;
        rows[3][2] = 0.5;   // weak side pixel
        auto r = compute_field(make_field(rows), sup);
        auto h1 = bars_of(r, 1, false);
        check(h1.size() == 1 && h1[0].birth == 0.5 && h1[0].death == 0.25 && bars_of(r, 1, true).empty(), "ring: one H1 bar (1/2, 1/4) in superlevel");
        check(h1[0].x == 2.5 && h1[0].y == 3.5 && h1[0].xs == 3.5 && h1[0].ys == 3.5 && r.beta1.back() == 0 &&
                  *std::max_element(r.beta1.begin(), r.beta1.end()) == 1,
              "ring: H1 born at the weak pixel, dies at the centre; beta1 = 1 only between");
        rows[3][2] = 1.0;
        rows[2][2] = 0.5;   // weak corner pixel
        r = compute_field(make_field(rows), sup);
        h1 = bars_of(r, 1, false);
        check(h1.size() == 1 && h1[0].birth == 1.0 && h1[0].death == 0.25, "ring with a weak corner: the loop closes at 1 (diagonal contact), bar (1, 1/4)");
    }

    // Masked domain. A NaN hole inside the domain: the domain has a hole, so its H1 class is essential (documented);
    // a notch at the border and a NaN column that splits the domain add no loop; the column gives two components.
    {
        std::vector<std::vector<double>> rows(7, std::vector<double>(7));
        for (int j = 0; j < 7; ++j)
            for (int i = 0; i < 7; ++i) rows[j][i] = 1.0 + 0.0625 * (i + 7 * j);   // distinct, increasing
        auto hole = rows;
        hole[3][3] = nan;
        auto r = compute_field(make_field(hole), sup);
        check(bars_of(r, 1, true).size() == 1 && !bars_of(r, 1, true)[0].wraps && bars_of(r, 0, true).size() == 1 && r.n_domain == 48 &&
                  r.beta1.back() == 1 && r.bars.size() == 2,
              "nan hole: one essential H1 class (the hole of the domain), not wrapping, one component");
        auto notch = rows;
        notch[0][3] = nan;
        r = compute_field(make_field(notch), sup);
        check(bars_of(r, 1, true).empty() && bars_of(r, 1, false).empty() && r.beta0.back() == 1, "nan notch at the border: no H1 class");
        auto split = rows;
        for (auto& row : split) row[3] = nan;
        r = compute_field(make_field(split), sup);
        check(bars_of(r, 0, true).size() == 2 && bars_of(r, 0, false).empty() && r.beta0.back() == 2,
              "nan column: two components, both essential (and no finite H0 bar)");
        auto corner = rows;   // diagonal contact across two nan corners is a connection (8-connectivity)
        corner[2][3] = nan; corner[3][2] = nan;
        r = compute_field(make_field(corner), sup);
        check(r.beta0.back() == 1, "nan pixels touching at a corner do not split the domain (pixels join at corners)");
        const auto mm = analyse_field("m", make_field(hole), sup, 0.0);
        check(std::abs(mm.summary.phi - 1.0 / 49) < 1e-15 && mm.summary.n_free == 48 && mm.summary.f_max == hole[6][6] && mm.summary.f_min == hole[0][0],
              "summary of a masked field: n_free, phi = nan fraction, f_min and f_max over the domain");
    }

    // Periodic x: a bump across the seam is one component; the row around the cylinder is a wrapping loop.
    {
        std::vector<std::vector<double>> rows(5, std::vector<double>(6, 0.0));
        rows[2][5] = 1.0; rows[2][0] = 0.75;
        FieldOptions px;
        px.periodic_x = true;
        auto r = compute_field(make_field(rows), px);
        // (the full cylinder has its wrapping loop, essential, born at 0)
        check(r.bars.size() == 2 && bars_of(r, 0, true).size() == 1 && bars_of(r, 0, true)[0].birth == 1.0 && bars_of(r, 0, true)[0].x == 5.5 &&
                  bars_of(r, 1, true).size() == 1 && bars_of(r, 1, true)[0].birth == 0.0,
              "periodic x: a bump across the seam is one component (plus the wrapping loop born at 0)");
        r = compute_field(make_field(rows), sup);
        check(bars_of(r, 0, false).size() == 1 && bars_of(r, 1, true).empty() && bars_of(r, 0, false)[0].birth == 0.75 && bars_of(r, 0, false)[0].death == 0.0 && bars_of(r, 0, false)[0].x == 0.5,
              "open: the same field has a second component (0.75, 0)");
        rows[2] = {1.0, 0.875, 0.75, 0.625, 0.5, 0.25};
        r = compute_field(make_field(rows), px);
        const auto e1 = bars_of(r, 1, true);
        check(e1.size() == 1 && e1[0].wraps && e1[0].birth == 0.25 && bars_of(r, 1, false).empty() && r.wraps.back() == 1 && r.wraps.front() == 0,
              "periodic x: the full row is an essential wrapping loop, born at its weakest pixel");
        r = compute_field(make_field(rows), sup);
        check(bars_of(r, 1, true).empty() && bars_of(r, 1, false).empty(), "open: the same row is no loop");
        auto a = analyse_field("m", make_field(rows), px, 0.0);
        check(a.summary.wrap_dim == 1 && a.summary.r_wrap1 == 0.25 && std::isnan(a.summary.r_star) && a.summary.beta1 == 1, "summary: wrap dimension 1 and r_wrap1");
        // Periodic y: the transposed field.
        std::vector<std::vector<double>> col(6, std::vector<double>(5, 0.0));
        for (int j = 0; j < 6; ++j) col[j][2] = rows[2][j];
        FieldOptions py;
        py.periodic_y = true;
        r = compute_field(make_field(col), py);
        check(bars_of(r, 1, true).size() == 1 && bars_of(r, 1, true)[0].wraps && bars_of(r, 1, true)[0].birth == 0.25 && r.wraps.back() == 1,
              "periodic y: the same loop in the transposed field");
    }

    // Duality and the torus: superlevel of f = sublevel of -f with the sign flipped; a periodic random field has
    // the Betti numbers of the torus (1, 2, 1) at its lowest level.
    {
        std::mt19937 rng(20261208);
        std::uniform_real_distribution<double> uni(-1.0, 1.0);
        FieldFile f = make_field(std::vector<std::vector<double>>(20, std::vector<double>(25, 0.0)));
        for (auto& v : f.values) v = uni(rng);
        FieldFile g = f;
        for (auto& v : g.values) v = -v;
        for (bool per : {false, true}) {
            FieldOptions o1, o2;
            o1.periodic_x = o1.periodic_y = o2.periodic_x = o2.periodic_y = per;
            o2.direction = FieldDirection::sublevel;
            const auto a = compute_field(f, o1), b = compute_field(g, o2);
            auto key = [](const FieldResult& r, double sign) {
                std::vector<std::array<double, 5>> k;
                for (const auto& x : r.bars) k.push_back({static_cast<double>(x.dim), sign * x.birth, x.essential ? 1e300 : sign * x.death, x.x, x.y});
                std::sort(k.begin(), k.end());
                return k;
            };
            check(a.bars.size() == b.bars.size() && key(a, 1.0) == key(b, -1.0) && a.beta0 == b.beta0 && a.beta1 == b.beta1,
                  std::format("duality: superlevel of f = sublevel of -f, sign flipped ({}; {} bars)", per ? "torus" : "open", a.bars.size()));
            if (per) {
                int e2 = 0;
                for (const auto& x : a.bars) e2 += x.dim == 2 && x.essential;
                check(a.beta0.back() == 1 && a.beta1.back() == 2 && e2 == 1 && a.wraps.back() == 2, "torus: Betti numbers (1, 2, 1), two wrapping classes");
            }
        }
    }

    // Reader: format, header, strictness.
    {
        const std::string head = "# format: field 1\n# nx: 3\n# ny: 2\n# pixel: 0.5\n# x0: 1\n# y0: -1\n";
        const auto f = parse_field(head + "# run: a1\n# seed: 7\n1 2 3\n4 NaN nan\n");
        check(f.nx == 3 && f.ny == 2 && f.pixel == 0.5 && f.x0 == 1 && f.y0 == -1 && f.values[2] == 3 && f.values[3] == 4 &&
                  std::isnan(f.values[4]) && std::isnan(f.values[5]) && f.provenance.size() == 2 && f.provenance[0].first == "run" && f.provenance[1].second == "7",
              "reader: header, row order, nan/NaN, provenance kept in order");
        check(!rejected(head + "1e-3 -2.5E+2 3\n4 5 6\n\n"), "reader: exponents and trailing blank lines");
        check(rejected(head + "1 2\n4 5 6\n") && rejected(head + "1 2 3 4\n4 5 6\n"), "reader: wrong number of values in a row");
        check(rejected(head + "1 2 3\n") && rejected(head + "1 2 3\n4 5 6\n7 8 9\n"), "reader: wrong number of rows");
        check(rejected(head + "1 2 x\n4 5 6\n") && rejected(head + "1 2 3abc\n4 5 6\n") && rejected(head + "1 2 3\n4 5 inf\n"), "reader: non-numeric tokens and inf");
        check(rejected(head + "nan nan nan\nnan nan nan\n"), "reader: all-nan field");
        check(rejected("# format: field 1\n# ny: 2\n# pixel: 1\n# x0: 0\n# y0: 0\n1 2 3\n4 5 6\n") &&
                  rejected("# format: field 1\n# nx: 3\n# ny: 2\n# x0: 0\n# y0: 0\n1 2 3\n4 5 6\n") &&
                  rejected("# format: field 1\n# nx: 3\n# ny: 2\n# pixel: 1\n# y0: 0\n"),
              "reader: missing nx, pixel or x0");
        check(rejected("# format: field 1\n# nx: 4\n# ny: 2\n# pixel: 1\n# x0: 0\n# y0: 0\n1 2 3\n4 5 6\n"), "reader: nx does not match the rows");
        check(rejected("# format: field 1\n# nx: 2\n# ny: 3\n# pixel: 1\n# x0: 0\n# y0: 0\n1 2 3\n4 5 6\n"), "reader: ny does not match the rows (transposed)");
        check(rejected(head + "# nx: 3\n1 2 3\n4 5 6\n") && rejected(head + "1 2 3\n# late: x\n4 5 6\n"), "reader: duplicate key, header after data");
        check(rejected("# format: field 2\n# nx: 3\n# ny: 2\n# pixel: 1\n# x0: 0\n# y0: 0\n1 2 3\n4 5 6\n") && rejected("1 2 3\n4 5 6\n"), "reader: wrong or missing format line");
        check(rejected("# format: field 1\n# nx: 3.5\n# ny: 2\n# pixel: 1\n# x0: 0\n# y0: 0\n") && rejected("# format: field 1\n# nx: 3\n# ny: 2\n# pixel: 0\n# x0: 0\n# y0: 0\n")
                  && rejected("# format: field 1\n# nx: 1\n# ny: 2\n# pixel: 1\n# x0: 0\n# y0: 0\n1\n2\n"),
              "reader: non-integer nx, pixel <= 0, nx < 2");
        // Round trip through the writer and file detection.
        const auto dir = std::filesystem::temp_directory_path() / std::format("p2d_field_{}", getpid());
        std::filesystem::create_directories(dir);
        FieldFile w = parse_field(head + "# run: a1\n0.1 0.2 1e-300\n-0.0 nan 1.7976931348623157e308\n");
        write_field((dir / "w.txt").string(), w);
        const auto back = read_field((dir / "w.txt").string());
        bool same = back.values.size() == w.values.size();
        for (std::size_t i = 0; same && i < w.values.size(); ++i)
            same = (std::isnan(w.values[i]) && std::isnan(back.values[i])) || w.values[i] == back.values[i];
        check(same && back.provenance == w.provenance && back.pixel == w.pixel && is_field_file((dir / "w.txt").string()) &&
                  !is_obs_file((dir / "w.txt").string()),
              "write_field / read_field round trip; is_field_file");
        std::filesystem::remove_all(dir);
    }

    // Parameters.
    {
        const Params p = parse_params("filtration: field\nfield_direction: sublevel\nfield_periodic: x\nmin_persistence: 0.1\n");
        check(p.persistence.filtration == Filtration::field && p.field.direction == FieldDirection::sublevel && p.field.periodic_x && !p.field.periodic_y &&
                  describe(p) == "filtration=field field_direction=sublevel field_periodic=x field_betti_levels=all min_persistence=0.1",
              "params: filtration field, field_direction, field_periodic");
        check(parse_params("filtration: field\n").field.direction == FieldDirection::superlevel && !parse_params("filtration: field\n").field.periodic_x,
              "params: defaults are superlevel and an open boundary");
        const Params q = parse_params("filtration: field\nfield_betti_levels: 50\n");
        check(q.field.betti_levels == 50 && describe(q).find("field_betti_levels=50") != std::string::npos, "params: field_betti_levels");
        bool bad = false;
        for (const char* t : {"field_betti_levels: 1\n", "field_betti_levels: -3\n"}) {
            try { parse_params(t); bad = false; } catch (const std::runtime_error&) { bad = true; }
            check(bad, std::string("params: ") + std::string(t).substr(0, std::string(t).size() - 1) + " rejected");
        }
        bad = false;
        try { parse_params("field_direction: up\n"); } catch (const std::runtime_error&) { bad = true; }
        try { parse_params("field_periodic: yes\n"); bad = false; } catch (const std::runtime_error&) { }
        check(bad, "params: bad field_direction and field_periodic are errors");
    }
}

// ------------------------------------------------------------------------------- point clouds and distance matrices

CloudFile make_points(const std::vector<std::vector<double>>& rows) {
    CloudFile c;
    c.kind = CloudKind::points;
    c.n = rows.size();
    c.dim = rows[0].size();
    for (const auto& r : rows) c.points.insert(c.points.end(), r.begin(), r.end());
    return c;
}

CloudFile as_distances(const CloudFile& c) {
    CloudFile d;
    d.kind = CloudKind::distances;
    d.n = c.n;
    d.dist = cloud_distances(c);
    return d;
}

std::vector<std::pair<double, double>> pairs_of(const std::vector<Bar>& bars, int dim, bool essential = false) {
    std::vector<std::pair<double, double>> v;
    for (const auto& b : bars)
        if (b.dim == dim && b.essential == essential) v.emplace_back(b.birth, essential ? 0.0 : b.death);
    std::sort(v.begin(), v.end());
    return v;
}

bool same_pairs(const std::vector<std::pair<double, double>>& a, const std::vector<std::pair<double, double>>& b, double tol = 1e-12) {
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (std::abs(a[i].first - b[i].first) > tol || std::abs(a[i].second - b[i].second) > tol) return false;
    return true;
}

bool cloud_throws(const std::string& text) {
    try { parse_cloud(text, "t"); } catch (const std::runtime_error&) { return true; }
    return false;
}

// n points of a regular polygon of radius R in the plane (x0, x1) of R^m, rotated by a fixed Householder reflection.
CloudFile polygon_in_rm(int n, double R, std::size_t m) {
    std::vector<double> v(m);
    for (std::size_t k = 0; k < m; ++k) v[k] = 1.0 + 0.3 * static_cast<double>(k);
    double vv = 0.0;
    for (double x : v) vv += x * x;
    std::vector<std::vector<double>> rows;
    for (int i = 0; i < n; ++i) {
        std::vector<double> x(m, 0.0);
        x[0] = R * std::cos(2 * M_PI * i / n);
        x[1] = R * std::sin(2 * M_PI * i / n);
        double vx = 0.0;
        for (std::size_t k = 0; k < m; ++k) vx += v[k] * x[k];
        for (std::size_t k = 0; k < m; ++k) x[k] -= 2 * vx / vv * v[k];
        rows.push_back(x);
    }
    return make_points(rows);
}

void test_cloud() {
    std::cout << "point clouds and distance matrices\n";
    const std::vector<CloudEngine> engines = cloud_ripser_available() ? std::vector<CloudEngine>{CloudEngine::ripser, CloudEngine::simplex_tree}
                                                                       : std::vector<CloudEngine>{CloudEngine::simplex_tree};
    std::cout << (cloud_ripser_available() ? "  engines: ripser and simplex_tree\n" : "  engines: simplex_tree only (no gudhi/ripser.h)\n");
    const double s2 = std::sqrt(2.0);

    // Two clusters in R^8: {e0, e1, e2} (mutual distance sqrt 2) and {e5, e6, e7} shifted by 10 along e4. Every cross
    // distance is sqrt(1 + 100 + 1) = sqrt 102, so the nine edges between the clusters enter together and their
    // loops are filled at once. Single linkage: four merges at sqrt 2, one at sqrt 102.
    {
        std::vector<std::vector<double>> rows;
        for (int i = 0; i < 3; ++i) {
            std::vector<double> x(8, 0.0);
            x[static_cast<std::size_t>(i)] = 1.0;
            rows.push_back(x);
        }
        for (int i = 0; i < 3; ++i) {
            std::vector<double> x(8, 0.0);
            x[4] = 10.0;
            x[static_cast<std::size_t>(5 + i)] = 1.0;
            rows.push_back(x);
        }
        const CloudFile c = make_points(rows);
        const auto mst = mst_edges(cloud_distances(c), c.n);
        check(mst.size() == 5 && std::abs(mst[3] - s2) < 1e-14 && std::abs(mst[4] - std::sqrt(102.0)) < 1e-12, "two clusters: MST edges sqrt 2 (x4) and sqrt 102");
        for (auto eng : engines) {
            const auto r = cloud_persistence(c, 0.0, eng);
            const auto h0 = pairs_of(r.bars, 0);
            check(h0.size() == 5 && std::abs(h0[0].second - s2 / 2) < 1e-14 && std::abs(h0[3].second - s2 / 2) < 1e-14 &&
                      std::abs(h0[4].second - std::sqrt(102.0) / 2) < 1e-12 && pairs_of(r.bars, 0, true).size() == 1,
                  "two clusters: four H0 bars [0, sqrt2/2), one at the gap [0, sqrt(102)/2), one essential");
            check(pairs_of(r.bars, 1).empty() && pairs_of(r.bars, 1, true).empty(), "two clusters: no H1 (the loops through the nine equal cross edges are filled at once)");
        }
        // H0 does not depend on max_radius: with a radius far below the gap or below every edge it is the same.
        for (double mr : {0.2, 0.9, 2.0}) {
            const auto r = cloud_persistence(c, mr);
            check(same_pairs(pairs_of(r.bars, 0), pairs_of(cloud_persistence(c, 0.0).bars, 0)) && pairs_of(r.bars, 0, true).size() == 1,
                  std::format("two clusters: H0 complete and unchanged with max_radius {}", mr));
        }
        // Summary and Betti curve: beta0 = 6, 2, 1 at r = 0, sqrt2/2, sqrt(102)/2.
        const MapResult m = analyse_cloud("two.txt", c, 0.0, 1.0);
        check(m.format == "points-rips" && m.nx == 6 && m.ny == 8 && m.summary.n_free == 6 && m.summary.h0.n_finite == 5 && m.summary.h0.n_essential == 1 &&
                  m.summary.h1.n_finite == 0 && m.summary.h0.n_above == 1 && m.summary.h1.n_above == 0,
              "two clusters: summary (6 x 8, 5 finite + 1 essential H0, one bar above persistence 1)");
        check(m.levels.size() == 3 && m.beta0_curve == std::vector<int>({6, 2, 1}) && m.beta1_curve == std::vector<int>({0, 0, 0}) &&
                  std::abs(m.levels[1] - s2 / 2) < 1e-14 && std::abs(m.levels[2] - std::sqrt(102.0) / 2) < 1e-12,
              "two clusters: Betti curve 6, 2, 1 at r = 0, sqrt2/2, sqrt(102)/2");
        check(std::abs(m.summary.h0.total - (4 * s2 / 2 + std::sqrt(102.0) / 2)) < 1e-12, "two clusters: total H0 persistence");
    }

    // Regular n-gon of radius R: H1 born at the edge of one step, 2 R sin(pi / n), dead at the chord of ceil(n / 3) steps,
    // 2 R sin(pi ceil(n / 3) / n) (Adamaszek and Adams, 2017); radius = half of that. n = 9 gives sqrt(3) R / 2 at death.
    for (int n : {9, 12, 20, 31}) {
        const double R = 2.5;
        const CloudFile c = polygon_in_rm(n, R, 7);
        const int kd = (n + 2) / 3;
        const double b = R * std::sin(M_PI / n), d = R * std::sin(M_PI * kd / n);
        for (auto eng : engines) {
            const auto r = cloud_persistence(c, 0.0, eng);
            const auto h1 = pairs_of(r.bars, 1);
            check(h1.size() == 1 && std::abs(h1[0].first - b) < 1e-12 && std::abs(h1[0].second - d) < 1e-12 && pairs_of(r.bars, 1, true).empty(),
                  std::format("polygon n = {} in R^7: one H1 bar [{:.6f}, {:.6f}) as in the closed form", n, b, d));
        }
    }
    {
        const CloudFile c = polygon_in_rm(9, 1.0, 4);
        check(std::abs(pairs_of(cloud_persistence(c, 0.0).bars, 1)[0].second - std::sqrt(3.0) / 2) < 1e-12, "polygon n = 9: death at sqrt(3) R / 2");
        for (auto eng : engines) {
            const auto r = cloud_persistence(c, 0.8, eng);   // below sqrt(3)/2: the loop is not filled yet
            check(pairs_of(r.bars, 1).empty() && pairs_of(r.bars, 1, true).size() == 1 && pairs_of(r.bars, 0, true).size() == 1,
                  "polygon n = 9, max_radius 0.8: the loop is essential");
            const auto none = cloud_persistence(c, 0.1, eng);   // below every edge: no edges at all
            check(none.n_edges == 0 && pairs_of(none.bars, 1).empty() && pairs_of(none.bars, 1, true).empty() && pairs_of(none.bars, 0).size() == 8,
                  "polygon n = 9, max_radius 0.1: no edge, no H1, H0 still complete");
        }
    }

    // Points against distances: the same diagrams, bit for bit; and the same for a permutation of the points.
    {
        std::mt19937 rng(20261208);
        std::normal_distribution<double> g;
        std::vector<std::vector<double>> rows(70, std::vector<double>(12));
        for (auto& r : rows) for (auto& x : r) x = g(rng);
        const CloudFile c = make_points(rows);
        const CloudFile d = as_distances(c);
        std::vector<std::size_t> perm(rows.size());
        for (std::size_t i = 0; i < perm.size(); ++i) perm[i] = i;
        std::shuffle(perm.begin(), perm.end(), rng);
        std::vector<std::vector<double>> shuffled;
        for (auto i : perm) shuffled.push_back(rows[i]);
        const CloudFile cp = make_points(shuffled);
        for (auto eng : engines) {
            for (double mr : {0.0, 3.0}) {
                const auto a = cloud_persistence(c, mr, eng), b = cloud_persistence(d, mr, eng), q = cloud_persistence(cp, mr, eng);
                bool same = a.bars.size() == b.bars.size();
                for (std::size_t i = 0; same && i < a.bars.size(); ++i)
                    same = a.bars[i].dim == b.bars[i].dim && a.bars[i].birth == b.bars[i].birth && a.bars[i].death == b.bars[i].death && a.bars[i].essential == b.bars[i].essential;
                check(same && !a.bars.empty(), std::format("random cloud (70 x 12), max_radius {}: points and distances give identical bars", mr));
                check(same_pairs(pairs_of(a.bars, 1), pairs_of(q.bars, 1)) && same_pairs(pairs_of(a.bars, 0), pairs_of(q.bars, 0)) &&
                          pairs_of(a.bars, 1, true).size() == pairs_of(q.bars, 1, true).size(),
                      std::format("random cloud, max_radius {}: independent of the order of the points", mr));
            }
        }
        // Invariance under an orthogonal map (the Householder reflection of polygon_in_rm, applied to the cloud).
        std::vector<double> v(12);
        double vv = 0.0;
        for (std::size_t k = 0; k < 12; ++k) { v[k] = 1.0 + 0.3 * static_cast<double>(k); vv += v[k] * v[k]; }
        std::vector<std::vector<double>> refl = rows;
        for (auto& x : refl) {
            double vx = 0.0;
            for (std::size_t k = 0; k < 12; ++k) vx += v[k] * x[k];
            for (std::size_t k = 0; k < 12; ++k) x[k] -= 2 * vx / vv * v[k];
        }
        check(same_pairs(pairs_of(cloud_persistence(c, 0.0).bars, 1), pairs_of(cloud_persistence(make_points(refl), 0.0).bars, 1), 1e-10),
              "random cloud: invariant under a reflection of R^12");
    }

    // Engines on a lattice, whose distances tie (edges exactly at the threshold), at several truncations; and the H0 and H1
    // of the 2D Rips code of rips.hpp (GUDHI's Simplex_tree) on the same points.
    if (cloud_ripser_available()) {
        std::vector<std::vector<double>> grid;
        for (int y = 0; y < 5; ++y)
            for (int x = 0; x < 6; ++x) grid.push_back({static_cast<double>(x), static_cast<double>(y)});
        const CloudFile c = make_points(grid);
        for (double mr : {0.5, 0.75, s2 / 2, 1.0, 1.2, 0.0}) {
            const auto a = cloud_persistence(c, mr, CloudEngine::ripser), b = cloud_persistence(c, mr, CloudEngine::simplex_tree);
            check(same_pairs(pairs_of(a.bars, 1), pairs_of(b.bars, 1)) && pairs_of(a.bars, 1, true).size() == pairs_of(b.bars, 1, true).size(),
                  std::format("5 x 6 lattice, max_radius {}: ripser and simplex_tree agree ({} finite, {} essential H1)", mr, pairs_of(a.bars, 1).size(), pairs_of(a.bars, 1, true).size()));
        }
        const auto a = cloud_persistence(c, 0.5);
        check(pairs_of(a.bars, 1, true).size() == 20 && pairs_of(a.bars, 1).empty(), "5 x 6 lattice, max_radius 1/2: the 4 x 5 = 20 unit squares are essential");
        const auto b = cloud_persistence(c, 1.0);
        check(pairs_of(b.bars, 1).size() == 20 && std::abs(pairs_of(b.bars, 1)[0].first - 0.5) < 1e-14 && std::abs(pairs_of(b.bars, 1)[0].second - s2 / 2) < 1e-14,
              "5 x 6 lattice: 20 H1 bars [1/2, sqrt2/2), one per unit square");

        std::mt19937 rng(7);
        std::uniform_real_distribution<double> u(0.0, 10.0);
        PointCloud pc;
        pc.Lx = pc.Ly = 10.0;
        std::vector<std::vector<double>> rows;
        for (int i = 0; i < 150; ++i) {
            const double x = u(rng), y = u(rng);
            pc.points.push_back({x, y});
            rows.push_back({x, y});
        }
        const CloudFile cr = make_points(rows);
        for (double mr : {0.8, 1.5}) {
            const auto old = rips_persistence(pc, mr);
            const auto now = cloud_persistence(cr, mr);
            check(same_pairs(pairs_of(old, 1), pairs_of(now.bars, 1)) && pairs_of(old, 1, true).size() == pairs_of(now.bars, 1, true).size(),
                  std::format("150 random points in the plane, max_radius {}: H1 equal to rips_persistence ({} bars)", mr, pairs_of(now.bars, 1).size()));
            // H0: the bars of the truncated complex are those of the MST below 2 max_radius; the rest merge later.
            std::vector<std::pair<double, double>> low;
            for (const auto& x : pairs_of(now.bars, 0)) if (x.second <= mr) low.push_back(x);
            check(same_pairs(low, pairs_of(old, 0)) && low.size() + pairs_of(old, 0, true).size() == 150,
                  std::format("150 random points, max_radius {}: H0 below max_radius equals that of the truncated complex", mr));
        }
    }

    // Duplicate points merge at distance 0: not a feature.
    {
        const CloudFile c = make_points({{0, 0, 0}, {0, 0, 0}, {3, 0, 0}});
        const auto r = cloud_persistence(c, 0.0);
        check(pairs_of(r.bars, 0).size() == 1 && std::abs(pairs_of(r.bars, 0)[0].second - 1.5) < 1e-14, "duplicate points: the zero-length bar is dropped");
        const CloudFile one = make_points({{1.0, 2.0}});
        check(cloud_persistence(one, 0.0).bars.size() == 1 && cloud_persistence(one, 0.0).bars[0].essential, "one point: a single essential H0 bar");
    }

    // Strict readers.
    {
        const std::string pts = "# format: points 1\n# n: 3\n# dim: 2\n# run: a1\n# seed: 7\n0 0\n1 0\n0.5 1e-1\n";
        const CloudFile c = parse_cloud(pts);
        check(c.kind == CloudKind::points && c.n == 3 && c.dim == 2 && c.points.size() == 6 && c.points[5] == 0.1 &&
                  c.provenance.size() == 2 && c.provenance[0].first == "run" && c.provenance[1].second == "7",
              "points reader: n, dim, values and provenance lines");
        check(parse_cloud("# format: points 1\n# n: 2\n# dim: 1\n\n  1 \n\n+2\n").points[1] == 2.0, "points reader: blank lines and a leading + are fine");
        check(cloud_throws("# format: points 2\n# n: 1\n# dim: 1\n0\n") && cloud_throws("0 0\n") && cloud_throws(""), "points reader: wrong or missing first line");
        check(cloud_throws("# format: points 1\n# dim: 2\n0 0\n"), "points reader: n missing");
        check(cloud_throws("# format: points 1\n# n: 1\n0 0\n"), "points reader: dim missing");
        check(cloud_throws("# format: points 1\n# n: 0\n# dim: 2\n") && cloud_throws("# format: points 1\n# n: 2\n# dim: 0\n0\n0\n") &&
                  cloud_throws("# format: points 1\n# n: -1\n# dim: 2\n") && cloud_throws("# format: points 1\n# n: 2.5\n# dim: 2\n"),
              "points reader: n and dim must be positive integers");
        check(cloud_throws("# format: points 1\n# n: 1\n# n: 1\n# dim: 1\n0\n"), "points reader: duplicate key");
        check(cloud_throws("# format: points 1\n# n: 2\n# dim: 2\n0 nan\n1 1\n") && cloud_throws("# format: points 1\n# n: 1\n# dim: 2\n0 inf\n") &&
                  cloud_throws("# format: points 1\n# n: 1\n# dim: 2\n0 -inf\n"),
              "points reader: nan and inf are rejected");
        check(cloud_throws("# format: points 1\n# n: 1\n# dim: 2\n0 abc\n") && cloud_throws("# format: points 1\n# n: 1\n# dim: 2\n0 1x\n"), "points reader: not a number");
        check(cloud_throws("# format: points 1\n# n: 2\n# dim: 2\n0 0\n1\n") && cloud_throws("# format: points 1\n# n: 2\n# dim: 2\n0 0\n1 2 3\n"),
              "points reader: short and long rows");
        check(cloud_throws("# format: points 1\n# n: 2\n# dim: 2\n0 0\n") && cloud_throws("# format: points 1\n# n: 1\n# dim: 2\n0 0\n1 1\n"),
              "points reader: fewer and more rows than n");
        check(cloud_throws("# format: points 1\n# n: 1\n# dim: 2\n0 0\n# late: 1\n"), "points reader: header line after the data");
        check(cloud_throws("# format: points 1\n0 0\n# n: 1\n# dim: 2\n"), "points reader: data before the header keys");

        const std::string dm = "# format: distances 1\n# n: 3\n# dim: 240\n# dy: 0.1\n0 1 2\n1 0 1.5\n2 1.5 0\n";
        const CloudFile d = parse_cloud(dm);
        check(d.kind == CloudKind::distances && d.n == 3 && d.dim == 0 && d.dist.size() == 9 && d.dist[2] == 2.0 && d.dist[5] == 1.5 && d.provenance.size() == 2,
              "distances reader: matrix and provenance (dim is provenance here)");
        const CloudFile near = parse_cloud("# format: distances 1\n# n: 2\n0 1\n1.0000000000001 0\n");
        check(near.dist[1] == near.dist[2] && std::abs(near.dist[1] - 1.00000000000005) < 1e-13, "distances reader: tiny asymmetry is within the tolerance and is symmetrised");
        check(parse_cloud("# format: distances 1\n# n: 2\n1e-12 1\n1 -0\n").dist[0] == 0.0, "distances reader: diagonal within the tolerance becomes exactly 0");
        check(cloud_throws("# format: distances 1\n# n: 2\n0 1\n1.1 0\n"), "distances reader: asymmetric matrix");
        check(cloud_throws("# format: distances 1\n# n: 2\n0 -1\n-1 0\n"), "distances reader: negative distance");
        check(cloud_throws("# format: distances 1\n# n: 2\n0.5 1\n1 0\n"), "distances reader: nonzero diagonal");
        check(cloud_throws("# format: distances 1\n# n: 2\n0 nan\nnan 0\n") && cloud_throws("# format: distances 1\n# n: 2\n0 inf\ninf 0\n"), "distances reader: nan and inf");
        check(cloud_throws("# format: distances 1\n# n: 2\n0 1 2\n1 0\n") && cloud_throws("# format: distances 1\n# n: 3\n0 1 2\n1 0 1\n") &&
                  cloud_throws("# format: distances 1\n0 1\n1 0\n"),
              "distances reader: wrong shape, missing rows, missing n");
    }

    // Writer and file detection, round trip.
    {
        std::mt19937 rng(3);
        std::normal_distribution<double> g;
        std::vector<std::vector<double>> rows(8, std::vector<double>(5));
        for (auto& r : rows) for (auto& x : r) x = g(rng) * 1e3;
        CloudFile c = make_points(rows);
        c.provenance = {{"run", "r1"}, {"dy", "0.0125"}};
        const std::string base = std::filesystem::temp_directory_path().string() + std::format("/p2d_cloud_{}", getpid());
        write_cloud(base + "_p.txt", c);
        const CloudFile back = read_cloud(base + "_p.txt");
        check(back.points == c.points && back.provenance == c.provenance && cloud_format(base + "_p.txt") == CloudKind::points, "points file: write and read back exactly");
        const CloudFile d = as_distances(c);
        write_cloud(base + "_d.txt", d);
        check(read_cloud(base + "_d.txt").dist == d.dist && cloud_format(base + "_d.txt") == CloudKind::distances, "distances file: write and read back exactly");
        check(cloud_format(base + "_none.txt") == CloudKind::none, "cloud_format: a missing file is not a cloud");
        std::filesystem::remove(base + "_p.txt");
        std::filesystem::remove(base + "_d.txt");
    }

    // Errors of the computation and parameters.
    {
        bool bad = false;
        try { cloud_persistence(make_points({{0.0}, {1.0}}), -1.0); } catch (const std::invalid_argument&) { bad = true; }
        check(bad, "cloud_persistence: negative max_radius");
        bad = false;
        try { cloud_persistence(CloudFile{}, 1.0); } catch (const std::invalid_argument&) { bad = true; }
        check(bad, "cloud_persistence: empty cloud");
        const Params p = parse_params("filtration: rips\nmax_radius: 2\nmin_persistence: 0.3\n");
        check(describe(p) == "filtration=rips max_radius=2 rips_points=obstacles periodic=true obstacle=dark min_persistence=0.3", "params: min_persistence is recorded for rips when set");
    }
}

int main() {
    try {
        test_empty_torus();
        test_single_obstacle();
        test_blocks();
        test_connectivity();
        test_euler_random();
        test_signed();
        test_distances();
        test_readers();
        test_quantile_and_params();
        test_continuum();
        test_rips();
        test_rips_grid();
        test_field();
        test_cloud();
    } catch (const std::exception& e) {
        std::cout << "  FAIL exception: " << e.what() << '\n';
        ++failures;
    }
    std::cout << (failures ? std::format("{} check(s) failed\n", failures) : std::string("all checks passed\n"));
    return failures ? 1 : 0;
}
