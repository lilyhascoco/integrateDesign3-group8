#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "database/placement_db.h"
#include "visualization/plot_camera.h"

namespace plc {

// Animation frames combine a movable standard-cell occupancy map with the
// bounding boxes of fixed objects and movable macros.
class LayoutHeatmap {
public:
    LayoutHeatmap(const PlacementDB& db, const PlacementState& initial_state,
                  const PlotCamera& camera);

    void write_frame(const PlacementState& state, const std::string& output_path);

private:
    struct PixelBox {
        int left;
        int top;
        int right;
        int bottom;
    };

    PixelBox project(const PlotRegion& box) const;
    void accumulate_occupancy(const PlacementState& state);

    PlotCamera camera_;
    PlotRegion core_;
    std::vector<PixelBox> fixed_boxes_;
    std::vector<const Cell*> movable_macros_;
    std::vector<const Cell*> density_cells_;
    std::vector<int> x_edges_;
    std::vector<int> y_edges_;
    double bin_width_ = 0.0;
    double bin_height_ = 0.0;
    std::vector<double> occupancy_;
};

}  // namespace plc
