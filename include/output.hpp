// CSV outputs. Every file starts with '#' comment lines (program version and options), then a header row.
#pragma once

#include "cloud.hpp"
#include "continuum.hpp"
#include "descriptors.hpp"
#include "field.hpp"
#include "grid.hpp"
#include "persistence.hpp"

#include <string>
#include <vector>

namespace p2d {

// Everything kept from one map (the distance field is not: it is large and can be recomputed).
struct MapResult {
    std::string file;
    std::string format;
    std::size_t nx = 0;
    std::size_t ny = 0;
    std::vector<Bar> bars;
    std::vector<double> levels;  // decreasing
    Summary summary;
    // Precomputed Betti curves (field filtration), parallel to `levels`; empty = computed from the bars as for maps.
    std::vector<int> beta0_curve, beta1_curve, wraps_curve;
    bool has_positions = false;  // bars carry the (x, y) of their cells (continuum filtrations)
    std::string error;           // non-empty if the map could not be processed
};

MapResult analyse(const std::string& file, const Grid& g, const PersistenceOptions& opt, const std::string& format);

// Vietoris-Rips persistence of the obstacle (or free) sites of a lattice map; max_radius <= 0 = default.
MapResult analyse_rips_grid(const std::string& file, const Grid& g, bool periodic, bool obstacles, double max_radius,
                            const std::string& format);

// Vietoris-Rips persistence (H0, H1) of a point cloud or a distance matrix (cloud.hpp). The Betti curves are filled, in
// increasing radius. `min_persistence` only sets the n_above columns of the summary.
MapResult analyse_cloud(const std::string& file, const CloudFile& c, double max_radius, double min_persistence);

// Continuum filtrations (height, centres) of a .obs arrangement.
MapResult analyse_continuum(const std::string& file, const ObsFile& obs, const ContinuumOptions& opt);

// Sublevel/superlevel persistence of a scalar field (field.hpp). Bars with persistence <= min_persistence are kept in
// the bars; `min_persistence` only sets the n_above column of the summary.
MapResult analyse_field(const std::string& file, const FieldFile& f, const FieldOptions& opt, double min_persistence);

// Empty path = do not write that file.
void write_bars(const std::string& path, const std::vector<MapResult>& results, const std::string& options);
void write_betti(const std::string& path, const std::vector<MapResult>& results, const std::string& options);
void write_summary(const std::string& path, const std::vector<MapResult>& results, const std::string& options);

}  // namespace p2d
