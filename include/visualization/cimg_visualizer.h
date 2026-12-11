#pragma once

#include <cstddef>
#include <string>

#include "database/placement_state.h"
#include "database/placement_db.h"
#include "visualization/plot_camera.h"

namespace plc {

struct PlotOptions {
    std::size_t width = 1600;
    std::size_t margin = 24;
    bool draw_rows = true;
    bool draw_nets = false;
};

// Renders a PlacementState without modifying placement coordinates or orientation.
class CImgVisualizer {
public:
    static bool is_available();
    static bool png_supported();
    static std::string default_extension();

    // Default framing: the camera is derived from the current placement.
    void write(const PlacementDB& db,
               const PlacementState& state,
               const std::string& output_path,
               const PlotOptions& options) const;

    // Same per-cell rendering with an explicit, caller-owned camera. Used so
    // that the final static plot can share the animation camera exactly.
    void write_cells(const PlacementDB& db,
                     const PlacementState& state,
                     const std::string& output_path,
                     const PlotOptions& options,
                     const PlotCamera& camera) const;
};

}  // namespace plc
