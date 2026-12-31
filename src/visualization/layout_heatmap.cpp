#include "visualization/layout_heatmap.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

#if PLC_HAS_CIMG
#include <CImg.h>
#endif

namespace plc {
namespace {

PlotRegion cell_box(const Cell& cell, const PlacementState& state) {
    const double x = state.x(cell.id);
    const double y = state.y(cell.id);
    return {x, y, x + cell.width, y + cell.height};
}

bool positive_box(const PlotRegion& box) {
    return std::isfinite(box.width()) && std::isfinite(box.height()) &&
           box.width() > 0.0 && box.height() > 0.0;
}

std::size_t bin_index(double value, double origin, double bin_size, std::size_t count) {
    return std::min(static_cast<std::size_t>((value - origin) / bin_size), count - 1);
}

#if PLC_HAS_CIMG
using Color = std::array<unsigned char, 3>;
constexpr int kColorSteps = 128;

const auto kOccupancyColors = [] {
    const Color empty = {247, 251, 255};
    const Color full = {8, 48, 107};
    const Color overfull = {254, 224, 144};
    const Color saturated = {165, 0, 38};
    std::array<Color, 2 * kColorSteps + 1> colors{};
    for (int i = 0; i <= 2 * kColorSteps; ++i) {
        const bool overflow = i > kColorSteps;
        const Color& from = overflow ? overfull : empty;
        const Color& to = overflow ? saturated : full;
        const double fraction = overflow ? static_cast<double>(i - kColorSteps) / kColorSteps
                                         : std::sqrt(static_cast<double>(i) / kColorSteps);
        for (std::size_t channel = 0; channel < from.size(); ++channel) {
            colors[i][channel] = static_cast<unsigned char>(
                std::lround(from[channel] + (to[channel] - from[channel]) * fraction));
        }
    }
    return colors;
}();
#endif

}  // namespace

LayoutHeatmap::LayoutHeatmap(const PlacementDB& db, const PlacementState& initial_state,
                             const PlotCamera& camera)
    : camera_(camera),
      core_{db.design.core.lx, db.design.core.ly, db.design.core.ux, db.design.core.uy} {
    constexpr int kMaximumBins = 512;
    constexpr int kPixelsPerBin = 6;
    const PixelBox core_pixels = project(core_);
    const int nx = std::clamp((core_pixels.right - core_pixels.left) / kPixelsPerBin,
                              1, kMaximumBins);
    const int ny = std::clamp((core_pixels.bottom - core_pixels.top) / kPixelsPerBin,
                              1, kMaximumBins);
    bin_width_ = core_.width() / nx;
    bin_height_ = core_.height() / ny;
    const double bin_area = bin_width_ * bin_height_;
    if (bin_area <= 0.0 || !std::isfinite(bin_area)) {
        throw std::runtime_error("Cannot render animation: invalid bin area");
    }
    x_edges_.reserve(nx + 1);
    y_edges_.reserve(ny + 1);
    for (int x = 0; x < nx; ++x) {
        x_edges_.push_back(camera_.px(core_.lx + x * bin_width_));
    }
    x_edges_.push_back(core_pixels.right);
    for (int y = 0; y < ny; ++y) {
        y_edges_.push_back(camera_.py(core_.ly + y * bin_height_));
    }
    y_edges_.push_back(core_pixels.top);
    occupancy_.resize(static_cast<std::size_t>(nx) * ny);

    for (const Cell& cell : db.design.cells) {
        if (!cell.is_movable()) {
            const PlotRegion box = cell_box(cell, initial_state);
            if (positive_box(box)) {
                fixed_boxes_.push_back(project(box));
            }
        } else if (cell.type == CellType::kMacro) {
            movable_macros_.push_back(&cell);
        } else if (cell.width > 0.0 && cell.height > 0.0 &&
                   std::isfinite(cell.width) && std::isfinite(cell.height)) {
            density_cells_.push_back(&cell);
        }
    }
}

LayoutHeatmap::PixelBox LayoutHeatmap::project(const PlotRegion& box) const {
    return {camera_.px(box.lx), camera_.py(box.uy), camera_.px(box.ux), camera_.py(box.ly)};
}

void LayoutHeatmap::accumulate_occupancy(const PlacementState& state) {
    std::fill(occupancy_.begin(), occupancy_.end(), 0.0);
    const std::size_t nx = x_edges_.size() - 1;
    const std::size_t ny = y_edges_.size() - 1;

    // Accumulate overlap area only in bins touched by movable standard cells.
    for (const Cell* cell : density_cells_) {
        const PlotRegion box = cell_box(*cell, state);
        if (!positive_box(box)) {
            continue;
        }
        const double lx = std::max(box.lx, core_.lx);
        const double ly = std::max(box.ly, core_.ly);
        const double ux = std::min(box.ux, core_.ux);
        const double uy = std::min(box.uy, core_.uy);
        if (ux <= lx || uy <= ly) {
            continue;
        }
        const auto bx0 = bin_index(lx, core_.lx, bin_width_, nx);
        const auto bx1 = bin_index(ux, core_.lx, bin_width_, nx);
        const auto by0 = bin_index(ly, core_.ly, bin_height_, ny);
        const auto by1 = bin_index(uy, core_.ly, bin_height_, ny);

        for (std::size_t by = by0; by <= by1; ++by) {
            const double y0 = core_.ly + by * bin_height_;
            const double overlap_y = std::min(uy, y0 + bin_height_) - std::max(ly, y0);
            for (std::size_t bx = bx0; bx <= bx1; ++bx) {
                const double x0 = core_.lx + bx * bin_width_;
                const double overlap_x = std::min(ux, x0 + bin_width_) - std::max(lx, x0);
                occupancy_[by * nx + bx] += std::max(0.0, overlap_x) * std::max(0.0, overlap_y);
            }
        }
    }
}

void LayoutHeatmap::write_frame(const PlacementState& state, const std::string& output_path) {
#if PLC_HAS_CIMG
    accumulate_occupancy(state);
    cimg_library::CImg<unsigned char> image(camera_.width, camera_.height, 1, 3, 255);
    const std::size_t nx = x_edges_.size() - 1;
    const std::size_t ny = y_edges_.size() - 1;
    const double area_to_color = kColorSteps / (bin_width_ * bin_height_);

    for (std::size_t by = 0; by < ny; ++by) {
        const int top = y_edges_[by + 1];
        const int bottom = y_edges_[by] - 1;
        if (top > bottom) {
            continue;
        }
        for (std::size_t bx = 0; bx < nx; ++bx) {
            const int left = x_edges_[bx];
            const int right = x_edges_[bx + 1] - 1;
            if (left > right) {
                continue;
            }
            // The palette saturates at 200% coverage and stays constant across frames.
            const double level = std::min(2.0 * kColorSteps, occupancy_[by * nx + bx] * area_to_color);
            image.draw_rectangle(left, top, right, bottom,
                                 kOccupancyColors[static_cast<std::size_t>(std::lround(level))].data());
        }
    }

    const unsigned char core_color[] = {30, 30, 30};
    const PixelBox core = project(core_);
    image.draw_rectangle(core.left, core.top, core.right, core.bottom, core_color, 1.0F, ~0U);

    const unsigned char macro_color[] = {128, 76, 167};
    for (const Cell* cell : movable_macros_) {
        const PlotRegion box = cell_box(*cell, state);
        if (positive_box(box)) {
            const PixelBox px = project(box);
            image.draw_rectangle(px.left, px.top, px.right, px.bottom, macro_color);
        }
    }

    const unsigned char fixed_color[] = {214, 39, 40};
    for (const PixelBox& px : fixed_boxes_) {
        image.draw_rectangle(px.left, px.top, px.right, px.bottom, fixed_color);
    }

    try {
        image.save(output_path.c_str());
    } catch (const cimg_library::CImgException& error) {
        throw std::runtime_error("Cannot write animation frame '" + output_path + "': " + error.what());
    }
#else
    (void)state;
    (void)output_path;
    throw std::runtime_error("CImg is required for animation frames");
#endif
}

}  // namespace plc
