#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "database/placement_db.h"

namespace plc {

// World-space rectangle (placement coordinates, bottom-up) used to frame a plot.
struct PlotRegion {
    double lx = 0.0;
    double ly = 0.0;
    double ux = 0.0;
    double uy = 0.0;

    double width() const { return ux - lx; }
    double height() const { return uy - ly; }
};

// Fixed mapping between placement coordinates and image pixels. Shared by the
// per-cell static plot and the animation heat-map frames so that every frame
// uses exactly the same scale and origin (no per-frame zoom or drift).
struct PlotCamera {
    PlotRegion region;
    int width = 0;
    int height = 0;
    int margin = 0;
    double scale = 1.0;

    int px(double x) const {
        return to_pixel(static_cast<double>(margin) + (x - region.lx) * scale);
    }

    // Placement coordinates are bottom-up; image coordinates are top-down.
    int py(double y) const {
        return to_pixel(static_cast<double>(height - margin) - (y - region.ly) * scale);
    }

private:
    static int to_pixel(double value) {
        const double lower = static_cast<double>(std::numeric_limits<int>::min() / 2);
        const double upper = static_cast<double>(std::numeric_limits<int>::max() / 2);
        return static_cast<int>(std::lround(std::max(lower, std::min(upper, value))));
    }
};

constexpr std::size_t kMinimumImageDimension = 64;
constexpr std::size_t kMaximumImageHeight = 4096;

// Existing static-plot framing: core union every cell's current bounding box.
PlotRegion chip_region(const PlacementDB& db, const PlacementState& state);

// Fixed animation framing: core union every cell's bounding box at the stored
// initial placement. This already contains all fixed terminals and never
// changes between frames.
PlotRegion animation_region(const PlacementDB& db);

// Reproduces the original plot geometry (width/margin/scale rules). When
// even_dimensions is true the width and height are forced even, which the
// yuv420p encoder requires; this is used for the animation frames and for the
// final static plot that shares their camera.
PlotCamera make_plot_camera(const PlotRegion& region, std::size_t width,
                            std::size_t margin, bool even_dimensions);

}  // namespace plc
