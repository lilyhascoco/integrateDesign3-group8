#include "visualization/layout_heatmap.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#if PLC_HAS_CIMG
#ifndef cimg_display
#define cimg_display 0
#endif
#if PLC_HAS_PNG
#ifndef cimg_use_png
#define cimg_use_png 1
#endif
#endif
#include <CImg.h>
#endif

namespace plc {
namespace {

struct Rgb {
    double r = 0.0;
    double g = 0.0;
    double b = 0.0;
};

struct Stop {
    double t = 0.0;
    double r = 0.0;
    double g = 0.0;
    double b = 0.0;
};

// ColorBrewer "Blues": light for empty bins, deepest for occupancy == 1.0.
const Stop kBlues[] = {
    {0.000, 247, 251, 255}, {0.125, 222, 235, 247}, {0.250, 198, 219, 239},
    {0.375, 158, 202, 225}, {0.500, 107, 174, 214}, {0.625, 66, 146, 198},
    {0.750, 33, 113, 181},  {0.875, 8, 81, 156},    {1.000, 8, 48, 107},
};

// Distinct warning ramp (amber -> red) for overlapping bins (occupancy > 1.0).
const Stop kWarn[] = {
    {0.0, 254, 224, 144}, {1.0, 165, 0, 38},
};

template <std::size_t N>
Rgb sample_ramp(const Stop (&stops)[N], double t) {
    t = std::max(0.0, std::min(1.0, t));
    for (std::size_t i = 1; i < N; ++i) {
        if (t <= stops[i].t) {
            const double span = stops[i].t - stops[i - 1].t;
            const double u = span > 0.0 ? (t - stops[i - 1].t) / span : 0.0;
            return Rgb{
                stops[i - 1].r + (stops[i].r - stops[i - 1].r) * u,
                stops[i - 1].g + (stops[i].g - stops[i - 1].g) * u,
                stops[i - 1].b + (stops[i].b - stops[i - 1].b) * u,
            };
        }
    }
    return Rgb{stops[N - 1].r, stops[N - 1].g, stops[N - 1].b};
}

std::size_t bin_count_for_width(int width, std::size_t max_bins) {
    std::size_t bins = static_cast<std::size_t>(std::max(width, 1)) / 2;
    bins = std::max<std::size_t>(1, bins);
    bins = std::min(bins, std::max<std::size_t>(1, max_bins));
    return bins;
}

std::size_t clamp_bin(double value, double origin, double bin_size, std::size_t m) {
    const double raw = std::floor((value - origin) / bin_size);
    if (raw <= 0.0) {
        return 0;
    }
    if (raw >= static_cast<double>(m - 1)) {
        return m - 1;
    }
    return static_cast<std::size_t>(raw);
}

std::vector<double> compute_occupancy(const PlacementDB& db,
                                      const PlacementState& state,
                                      const PlotRegion& core,
                                      std::size_t m,
                                      double bin_w,
                                      double bin_h,
                                      double bin_area) {
    std::vector<double> occupancy(m * m, 0.0);
    for (const auto& cell : db.design.cells) {
        if (cell.width <= 0.0 || cell.height <= 0.0) {
            continue;
        }
        const double x = state.x(cell.id);
        const double y = state.y(cell.id);
        if (!std::isfinite(x) || !std::isfinite(y)) {
            continue;
        }
        const double x0 = std::max(x, core.lx);
        const double y0 = std::max(y, core.ly);
        const double x1 = std::min(x + cell.width, core.ux);
        const double y1 = std::min(y + cell.height, core.uy);
        if (x1 <= x0 || y1 <= y0) {
            continue;
        }

        const std::size_t bx0 = clamp_bin(x0, core.lx, bin_w, m);
        const std::size_t bx1 = clamp_bin(x1, core.lx, bin_w, m);
        const std::size_t by0 = clamp_bin(y0, core.ly, bin_h, m);
        const std::size_t by1 = clamp_bin(y1, core.ly, bin_h, m);

        for (std::size_t by = by0; by <= by1; ++by) {
            const double bin_y0 = core.ly + static_cast<double>(by) * bin_h;
            const double overlap_y = std::min(y1, bin_y0 + bin_h) - std::max(y0, bin_y0);
            if (overlap_y <= 0.0) {
                continue;
            }
            for (std::size_t bx = bx0; bx <= bx1; ++bx) {
                const double bin_x0 = core.lx + static_cast<double>(bx) * bin_w;
                const double overlap_x = std::min(x1, bin_x0 + bin_w) - std::max(x0, bin_x0);
                if (overlap_x <= 0.0) {
                    continue;
                }
                occupancy[by * m + bx] += overlap_x * overlap_y;
            }
        }
    }
    for (double& value : occupancy) {
        value /= bin_area;
    }
    return occupancy;
}

}  // namespace

void write_heatmap_frame(const PlacementDB& db,
                         const PlacementState& state,
                         const PlotCamera& camera,
                         const std::string& output_path,
                         const HeatmapOptions& options) {
#if !PLC_HAS_CIMG
    (void)db;
    (void)state;
    (void)camera;
    (void)output_path;
    (void)options;
    throw std::runtime_error(
        "CImg is required for the animation heat map: install cimg-dev (Ubuntu) or provide CImg.h");
#else
    const auto& core_info = db.design.core;
    const PlotRegion core{core_info.lx, core_info.ly, core_info.ux, core_info.uy};
    if (!std::isfinite(core.width()) || !std::isfinite(core.height()) ||
        core.width() <= 0.0 || core.height() <= 0.0) {
        throw std::runtime_error("Cannot render heat map: invalid core region");
    }

    const std::size_t m = bin_count_for_width(camera.width, options.max_bins);
    const double bin_w = core.width() / static_cast<double>(m);
    const double bin_h = core.height() / static_cast<double>(m);
    const double bin_area = bin_w * bin_h;
    if (!std::isfinite(bin_area) || bin_area <= 0.0) {
        throw std::runtime_error("Cannot render heat map: invalid bin dimensions");
    }

    const std::vector<double> occupancy =
        compute_occupancy(db, state, core, m, bin_w, bin_h, bin_area);
    double max_occupancy = 0.0;
    for (double value : occupancy) {
        max_occupancy = std::max(max_occupancy, value);
    }

    cimg_library::CImg<unsigned char> image(camera.width, camera.height, 1, 3, 255);
    for (std::size_t by = 0; by < m; ++by) {
        const double y0 = core.ly + static_cast<double>(by) * bin_h;
        const double y1 = std::min(y0 + bin_h, core.uy);
        const int top = std::min(camera.py(y0), camera.py(y1));
        const int bottom = std::max(camera.py(y0), camera.py(y1));
        for (std::size_t bx = 0; bx < m; ++bx) {
            const double x0 = core.lx + static_cast<double>(bx) * bin_w;
            const double x1 = std::min(x0 + bin_w, core.ux);
            const int left = std::min(camera.px(x0), camera.px(x1));
            const int right = std::max(camera.px(x0), camera.px(x1));

            const double value = occupancy[by * m + bx];
            const Rgb color = value <= 1.0
                ? sample_ramp(kBlues, std::sqrt(std::max(0.0, value)))
                : sample_ramp(kWarn, max_occupancy > 1.0
                                        ? (value - 1.0) / (max_occupancy - 1.0)
                                        : 1.0);
            const unsigned char pixel[] = {
                static_cast<unsigned char>(std::lround(color.r)),
                static_cast<unsigned char>(std::lround(color.g)),
                static_cast<unsigned char>(std::lround(color.b)),
            };
            image.draw_rectangle(left, top, right, bottom, pixel, 1.0F);
        }
    }

    if (options.draw_rows) {
        const unsigned char row_color[] = {90, 90, 90};
        for (const auto& row : db.design.rows) {
            if (!std::isfinite(row.origin_y) || row.height <= 0.0 ||
                row.x_max() <= row.x_min()) {
                continue;
            }
            const int top = std::min(camera.py(row.origin_y), camera.py(row.origin_y + row.height));
            const int bottom = std::max(camera.py(row.origin_y), camera.py(row.origin_y + row.height));
            image.draw_rectangle(camera.px(row.x_min()), top, camera.px(row.x_max()), bottom,
                                 row_color, 0.35F);
        }
    }

    const unsigned char core_color[] = {30, 30, 30};
    const int left = std::min(camera.px(core.lx), camera.px(core.ux));
    const int right = std::max(camera.px(core.lx), camera.px(core.ux));
    const int top = std::min(camera.py(core.ly), camera.py(core.uy));
    const int bottom = std::max(camera.py(core.ly), camera.py(core.uy));
    image.draw_rectangle(left, top, right, bottom, core_color, 1.0F, ~0U);

    std::filesystem::path path(output_path);
    if (!path.parent_path().empty()) {
        std::filesystem::create_directories(path.parent_path());
    }
    try {
        image.save(path.string().c_str());
    } catch (const cimg_library::CImgException& error) {
        throw std::runtime_error("Cannot write heat map frame '" + path.string() + "': " +
                                 error.what());
    }
#endif
}

}  // namespace plc
