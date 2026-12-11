#include "visualization/plot_camera.h"

#include <stdexcept>

namespace plc {

namespace {

bool finite(double value) {
    return std::isfinite(value);
}

void include_rect(PlotRegion* region, double lx, double ly, double ux, double uy) {
    if (!finite(lx) || !finite(ly) || !finite(ux) || !finite(uy) || ux < lx || uy < ly) {
        return;
    }
    region->lx = std::min(region->lx, lx);
    region->ly = std::min(region->ly, ly);
    region->ux = std::max(region->ux, ux);
    region->uy = std::max(region->uy, uy);
}

PlotRegion core_region(const PlacementDB& db) {
    const auto& core = db.design.core;
    if (!finite(core.lx) || !finite(core.ly) || !finite(core.ux) || !finite(core.uy) ||
        core.ux <= core.lx || core.uy <= core.ly) {
        throw std::runtime_error("Cannot plot: invalid core region");
    }
    return PlotRegion{core.lx, core.ly, core.ux, core.uy};
}

}  // namespace

PlotRegion chip_region(const PlacementDB& db, const PlacementState& state) {
    PlotRegion region = core_region(db);
    for (const auto& cell : db.design.cells) {
        const double x = state.x(cell.id);
        const double y = state.y(cell.id);
        if (cell.width <= 0.0 || cell.height <= 0.0) {
            continue;
        }
        include_rect(&region, x, y, x + cell.width, y + cell.height);
    }
    return region;
}

PlotRegion animation_region(const PlacementDB& db) {
    if (db.init_state.size() < db.design.cells.size()) {
        throw std::runtime_error("Cannot animate: initial placement state is incomplete");
    }
    return chip_region(db, db.init_state);
}

PlotCamera make_plot_camera(const PlotRegion& region, std::size_t width,
                            std::size_t margin, bool even_dimensions) {
    const double region_width = region.ux - region.lx;
    const double region_height = region.uy - region.ly;
    if (!finite(region_width) || !finite(region_height) ||
        region_width <= 0.0 || region_height <= 0.0) {
        throw std::runtime_error("Cannot plot: invalid chip region dimensions");
    }

    std::size_t pixel_width = std::max(kMinimumImageDimension, width);
    const std::size_t pixel_margin = std::min(margin, pixel_width / 4);
    std::size_t drawable_width = std::max<std::size_t>(1, pixel_width - 2 * pixel_margin);
    const double desired_height =
        static_cast<double>(drawable_width) * region_height / region_width +
        2.0 * static_cast<double>(pixel_margin);
    std::size_t pixel_height = std::max(kMinimumImageDimension,
        std::min(kMaximumImageHeight, static_cast<std::size_t>(std::ceil(desired_height))));

    if (even_dimensions) {
        pixel_width -= (pixel_width % 2);
        pixel_height -= (pixel_height % 2);
        pixel_width = std::max(pixel_width, kMinimumImageDimension);
        pixel_height = std::max(pixel_height, kMinimumImageDimension);
        drawable_width = std::max<std::size_t>(1, pixel_width - 2 * pixel_margin);
    }

    const std::size_t drawable_height = std::max<std::size_t>(1, pixel_height - 2 * pixel_margin);
    const double scale = std::min(static_cast<double>(drawable_width) / region_width,
                                  static_cast<double>(drawable_height) / region_height);
    if (!finite(scale) || scale <= 0.0) {
        throw std::runtime_error("Cannot plot: invalid coordinate scale");
    }

    PlotCamera camera;
    camera.region = region;
    camera.width = static_cast<int>(pixel_width);
    camera.height = static_cast<int>(pixel_height);
    camera.margin = static_cast<int>(pixel_margin);
    camera.scale = scale;
    return camera;
}

}  // namespace plc
