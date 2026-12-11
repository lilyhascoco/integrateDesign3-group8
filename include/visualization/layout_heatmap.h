#pragma once

#include <cstddef>
#include <string>

#include "database/placement_db.h"
#include "visualization/plot_camera.h"

namespace plc {

struct HeatmapOptions {
    // Upper bound of the (square) bin grid. The actual bin count is derived
    // from the frame width so that every bin is at least one pixel wide.
    std::size_t max_bins = 512;
    bool draw_rows = false;
};

// Renders a single bin-occupancy heat-map frame with an explicit camera.
//
// occupancy(bin) = sum(cell overlap area inside bin) / bin area, with cells
// clipped on bin boundaries so that the total covered area is conserved.
//
// NOTE: this occupancy is a visualization-only quantity. It is NOT the density
// used inside the global placer (which additionally applies the target-density
// weight, dark area and filler contributions), so the two are not numerically
// equivalent.
//
// Complexity per frame is O(cells * bins_touched + bins), never O(cells * bins).
void write_heatmap_frame(const PlacementDB& db,
                         const PlacementState& state,
                         const PlotCamera& camera,
                         const std::string& output_path,
                         const HeatmapOptions& options);

}  // namespace plc
