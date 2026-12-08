#include "output.hpp"
#include "rips.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace p2d {

namespace {

// Shortest representation that reads back exactly; NaN and infinity as numpy/pandas read them.
std::string num(double x) {
    if (std::isnan(x)) return "nan";
    if (std::isinf(x)) return x > 0 ? "inf" : "-inf";
    return std::format("{}", x);
}

// CSV field: quoted if it contains a comma, a quote or a newline.
std::string field(const std::string& s) {
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string q = "\"";
    for (char c : s) q += c == '"' ? std::string("\"\"") : std::string(1, c);
    return q + '"';
}

std::ofstream open_csv(const std::string& path, const std::string& options, const char* what) {
    const auto parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream out(path);
    if (!out) throw std::runtime_error(std::format("{}: cannot write", path));
    out << std::format("# persistence2D {}: {}\n# {}\n", P2D_VERSION, what, options);
    return out;
}

// Flushes and closes a CSV file; a failed write (full disk, full /tmp tmpfs, quota) is an error, not a cut file.
void close_csv(std::ofstream& out, const std::string& path) {
    out.close();
    if (out.fail()) throw std::runtime_error(std::format("{}: write failed (disk full?)", path));
}

}  // namespace

MapResult analyse(const std::string& file, const Grid& g, const PersistenceOptions& opt, const std::string& format) {
    MapResult m;
    m.file = file;
    m.format = format;
    m.nx = g.nx;
    m.ny = g.ny;
    PersistenceResult res = compute_persistence(g, opt);
    m.levels = levels(g, res);
    m.summary = summarize(g, res);
    m.bars = std::move(res.bars);
    return m;
}

MapResult analyse_rips_grid(const std::string& file, const Grid& g, bool periodic, bool obstacles, double max_radius,
                            const std::string& format) {
    MapResult m;
    m.file = file;
    m.format = format + (obstacles ? "-rips-obstacles" : "-rips-free");
    m.nx = g.nx;
    m.ny = g.ny;
    m.has_positions = true;
    const PointCloud pc = point_cloud(g, periodic, obstacles);
    m.bars = rips_persistence(pc, max_radius > 0 ? max_radius : rips_default_radius(pc));
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    Summary& s = m.summary;
    s.n_free = g.n_free();
    s.phi = static_cast<double>(g.n_obstacles()) / static_cast<double>(g.size());
    s.w_max = s.w_mean = s.r_min = s.r_wrap1 = s.r_star = s.branching = nan;
    // Bar counts per point of the pattern (the `_per_free` columns).
    s.h0 = summarize_dim(m.bars, 0, pc.points.size());
    s.h1 = summarize_dim(m.bars, 1, pc.points.size());
    return m;
}

MapResult analyse_cloud(const std::string& file, const CloudFile& c, double max_radius, double min_persistence) {
    MapResult m;
    m.file = file;
    m.format = c.kind == CloudKind::points ? "points-rips" : "distances-rips";
    m.nx = c.n;
    m.ny = c.dim;
    CloudResult r = cloud_persistence(c, max_radius);
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    Summary& s = m.summary;
    s.n_free = c.n;
    s.phi = s.w_max = s.w_mean = s.r_min = s.r_wrap1 = s.r_star = s.branching = nan;
    s.h0 = summarize_dim(r.bars, 0, c.n, min_persistence);
    s.h1 = summarize_dim(r.bars, 1, c.n, min_persistence);
    // Betti curves by a sweep over the distinct radii at which a bar is born or dies (and r = 0): a class is alive at
    // r if birth <= r < death.
    std::vector<double> lv{0.0}, b0, d0, b1, d1;
    for (const auto& b : r.bars) {
        (b.dim == 0 ? b0 : b1).push_back(b.birth);
        if (!b.essential) (b.dim == 0 ? d0 : d1).push_back(b.death);
        lv.push_back(b.birth);
        if (!b.essential) lv.push_back(b.death);
    }
    for (auto* v : {&lv, &b0, &d0, &b1, &d1}) std::sort(v->begin(), v->end());
    lv.erase(std::unique(lv.begin(), lv.end()), lv.end());
    auto count_le = [](const std::vector<double>& v, double x) { return static_cast<int>(std::upper_bound(v.begin(), v.end(), x) - v.begin()); };
    for (double x : lv) {
        m.beta0_curve.push_back(count_le(b0, x) - count_le(d0, x));
        m.beta1_curve.push_back(count_le(b1, x) - count_le(d1, x));
    }
    m.wraps_curve.assign(lv.size(), 0);
    m.levels = std::move(lv);
    m.bars = std::move(r.bars);
    return m;
}

MapResult analyse_continuum(const std::string& file, const ObsFile& obs, const ContinuumOptions& opt) {
    MapResult m;
    m.file = file;
    m.format = opt.mode == ContinuumMode::height ? "obs-height" : opt.mode == ContinuumMode::height_exact ? "obs-height-exact"
                 : opt.mode == ContinuumMode::rips ? "obs-rips" : "obs-centres";
    ContinuumResult r = compute_continuum(obs, opt);
    m.nx = r.nx;
    m.ny = r.ny;
    m.has_positions = true;
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    Summary& s = m.summary;
    s.n_free = r.n_access;
    s.phi = r.nx ? 1.0 - static_cast<double>(r.n_access) / static_cast<double>(r.nx * r.ny) : std::numeric_limits<double>::quiet_NaN();
    s.w_max = s.w_mean = s.r_min = s.r_wrap1 = s.r_star = s.branching = nan;
    s.h0 = summarize_dim(r.bars, 0, r.n_access);
    s.h1 = summarize_dim(r.bars, 1, r.n_access);
    m.bars = std::move(r.bars);
    return m;
}

MapResult analyse_field(const std::string& file, const FieldFile& f, const FieldOptions& opt, double min_persistence) {
    MapResult m;
    m.file = file;
    m.format = opt.direction == FieldDirection::superlevel ? "field-superlevel" : "field-sublevel";
    m.nx = f.nx;
    m.ny = f.ny;
    m.has_positions = true;
    FieldResult r = compute_field(f, opt);
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    Summary& s = m.summary;
    s.n_free = r.n_domain;
    s.phi = 1.0 - static_cast<double>(r.n_domain) / static_cast<double>(f.nx * f.ny);
    s.w_max = s.w_mean = s.r_min = nan;
    s.f_min = r.f_min;
    s.f_max = r.f_max;
    s.f_mean = r.f_mean;
    // Betti numbers of the whole domain (the last level) and of the wrapping classes, born in filtration order.
    s.beta0 = r.beta0.back();
    s.beta1 = r.beta1.back();
    s.wrap_dim = r.wraps.back();
    const double sgn = opt.direction == FieldDirection::superlevel ? -1.0 : 1.0;
    std::vector<double> wb;
    for (const auto& b : r.bars)
        if (b.wraps) wb.push_back(b.birth);
    std::sort(wb.begin(), wb.end(), [&](double a, double b) { return sgn * a < sgn * b; });
    s.r_wrap1 = wb.size() >= 1 ? wb[0] : nan;
    s.r_star = wb.size() >= 2 ? wb[1] : nan;
    s.branching = static_cast<double>(s.beta1) / static_cast<double>(r.n_domain);
    s.h0 = summarize_dim(r.bars, 0, r.n_domain, min_persistence);
    s.h1 = summarize_dim(r.bars, 1, r.n_domain, min_persistence);
    m.bars = std::move(r.bars);
    m.levels = std::move(r.levels);
    m.beta0_curve = std::move(r.beta0);
    m.beta1_curve = std::move(r.beta1);
    m.wraps_curve = std::move(r.wraps);
    return m;
}

void write_bars(const std::string& path, const std::vector<MapResult>& results, const std::string& options) {
    if (path.empty()) return;
    auto out = open_csv(path, options,
                        "persistence intervals (width: superlevel filtration of the corridor width w; height: sublevel sets of y on the accessible region; "
                        "x, y = birth cell, xs, ys = death cell, only for the continuum and field filtrations; rips of a point cloud or distance matrix: radius = half the edge length; field: sublevel or superlevel sets of a user-provided field, in its units); "
                        "death = inf for essential classes; wraps = 1 for H1 classes winding around the torus");
    bool pos = false;
    for (const auto& m : results) pos = pos || m.has_positions;
    out << "file,dim,birth,death,persistence,essential,wraps" << (pos ? ",x,y,xs,ys" : "") << '\n';
    for (const auto& m : results) {
        if (!m.error.empty()) continue;
        const std::string f = field(m.file);
        for (const auto& b : m.bars) {
            const double inf = std::numeric_limits<double>::infinity();
            out << f << ',' << b.dim << ',' << num(b.birth) << ',' << num(b.essential ? inf : b.death) << ','
                << num(b.essential ? inf : b.persistence()) << ',' << int(b.essential) << ',' << int(b.wraps);
            if (pos) out << ',' << num(b.x) << ',' << num(b.y) << ',' << num(b.xs) << ',' << num(b.ys);
            out << '\n';
        }
    }
    close_csv(out, path);
}

void write_betti(const std::string& path, const std::vector<MapResult>& results, const std::string& options) {
    if (path.empty()) return;
    auto out = open_csv(path, options,
                        "Betti numbers of V_r = {free x : w(x) >= r} at every distinct width r (field: of {f >= r} or {f <= r} at every distinct value r of the field); "
                        "point cloud or distance matrix (rips): of the Rips complex at every radius r where a bar is born or dies, increasing; "
                        "wraps = independent H1 classes winding around the torus");
    out << "file,r,beta0,beta1,wraps\n";
    for (const auto& m : results) {
        if (!m.error.empty()) continue;
        const std::string f = field(m.file);
        if (!m.beta0_curve.empty()) {
            for (std::size_t k = 0; k < m.levels.size(); ++k)
                out << f << ',' << num(m.levels[k]) << ',' << m.beta0_curve[k] << ',' << m.beta1_curve[k] << ',' << m.wraps_curve[k] << '\n';
            continue;
        }
        for (double r : m.levels)
            out << f << ',' << num(r) << ',' << betti_at(m.bars, 0, r) << ',' << betti_at(m.bars, 1, r) << ','
                << wraps_at(m.bars, r) << '\n';
    }
    close_csv(out, path);
}

void write_summary(const std::string& path, const std::vector<MapResult>& results, const std::string& options) {
    if (path.empty()) return;
    auto out = open_csv(path, options, "one row per map; persistence statistics over the finite bars; f_*, *_n_above: field filtration only");
    out << "file,format,nx,ny,n_free,phi,w_max,w_mean,d_max,beta0,beta1,wrap_dim,r_wrap1,r_star,branching,"
           "h0_n,h0_essential,h0_per_free,h0_pers_median,h0_pers_q90,h0_pers_max,h0_total,h0_entropy,"
           "h1_n,h1_essential,h1_per_free,h1_pers_median,h1_pers_q90,h1_pers_max,h1_total,h1_entropy,"
           "error,f_min,f_max,f_mean,h0_n_above,h1_n_above\n";
    for (const auto& m : results) {
        out << field(m.file) << ',' << m.format << ',' << m.nx << ',' << m.ny << ',';
        if (!m.error.empty()) {
            out << std::string(27, ',') << field(m.error) << std::string(5, ',') << '\n';
            continue;
        }
        const auto& s = m.summary;
        out << s.n_free << ',' << num(s.phi) << ',' << num(s.w_max) << ',' << num(s.w_mean) << ',' << num(s.d_max) << ',' << s.beta0 << ','
            << s.beta1 << ',' << s.wrap_dim << ',' << num(s.r_wrap1) << ',' << num(s.r_star) << ','
            << num(s.branching);
        for (const DimSummary* d : {&s.h0, &s.h1})
            out << ',' << d->n_finite << ',' << d->n_essential << ',' << num(d->per_free) << ','
                << num(d->pers_median) << ',' << num(d->pers_q90) << ',' << num(d->pers_max) << ','
                << num(d->total) << ',' << num(d->entropy);
        out << ',';  // empty error
        out << ',' << num(s.f_min) << ',' << num(s.f_max) << ',' << num(s.f_mean);
        for (const DimSummary* d : {&s.h0, &s.h1}) out << ',' << (d->n_above < 0 ? std::string("nan") : std::to_string(d->n_above));
        out << '\n';
    }
    close_csv(out, path);
}

}  // namespace p2d
