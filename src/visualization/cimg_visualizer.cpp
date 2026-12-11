#include "visualization/cimg_visualizer.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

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

constexpr std::size_t kMaximumNetsToDraw = 4000;
constexpr std::size_t kMaximumNetDegreeToDraw = 32;

bool finite(double value) {
    return std::isfinite(value);
}

std::filesystem::path normalized_path(const std::string& output_path) {
    std::filesystem::path path(output_path);
    if (path.empty()) {
        throw std::runtime_error("Cannot plot: empty output path");
    }
    if (!path.has_extension()) {
        path += CImgVisualizer::default_extension();
    }
    const std::string extension = path.extension().string();
    if (extension != ".png" && extension != ".bmp") {
        throw std::runtime_error("Cannot plot: output extension must be .png or .bmp");
    }
#if !PLC_HAS_PNG
    if (extension == ".png") {
        throw std::runtime_error(
            "Cannot write PNG: libpng was not found at build time; use a .bmp path or install libpng-dev");
    }
#endif
    if (!path.parent_path().empty()) {
        std::filesystem::create_directories(path.parent_path());
    }
    return path;
}

#if PLC_HAS_CIMG
void draw_cell(cimg_library::CImg<unsigned char>* image,
               const Cell& cell,
               const PlacementState& state,
               const PlotCamera& camera) {
    const double x0 = state.x(cell.id);
    const double y0 = state.y(cell.id);
    const double x1 = x0 + cell.width;
    const double y1 = y0 + cell.height;
    if (!finite(x0) || !finite(y0) || !finite(x1) || !finite(y1) ||
        cell.width <= 0.0 || cell.height <= 0.0) {
        return;
    }

    const int px0 = camera.px(x0);
    const int px1 = camera.px(x1);
    const int py0 = camera.py(y0);
    const int py1 = camera.py(y1);
    const int left = std::min(px0, px1);
    const int right = std::max(px0, px1);
    const int top = std::min(py0, py1);
    const int bottom = std::max(py0, py1);
    const unsigned char movable[] = {49, 130, 189};
    const unsigned char fixed[] = {214, 39, 40};
    const unsigned char macro[] = {128, 76, 167};
    const unsigned char* color = cell.type == CellType::kMacro ? macro :
                                 cell.is_fixed() ? fixed : movable;
    image->draw_rectangle(left, top, right, bottom, color, 0.92F);
}

void draw_nets(cimg_library::CImg<unsigned char>* image,
               const PlacementDB& db,
               const PlacementState& state,
               const PlotCamera& camera) {
    const unsigned char net_color[] = {150, 150, 150};
    std::size_t drawn = 0;
    for (const auto& net : db.design.nets) {
        if (drawn >= kMaximumNetsToDraw) {
            break;
        }
        if (net.degree() < 2 || net.degree() > kMaximumNetDegreeToDraw) {
            continue;
        }

        const Pin& root_pin = db.pin(net.pin_ids.front());
        const Cell& root_cell = db.cell(root_pin.cell_id);
        const double root_x = state.x(root_cell.id) + root_cell.width * 0.5 + root_pin.offset_x;
        const double root_y = state.y(root_cell.id) + root_cell.height * 0.5 + root_pin.offset_y;
        if (!finite(root_x) || !finite(root_y)) {
            continue;
        }

        for (std::size_t i = 1; i < net.pin_ids.size(); ++i) {
            const Pin& pin = db.pin(net.pin_ids[i]);
            const Cell& cell = db.cell(pin.cell_id);
            const double x = state.x(cell.id) + cell.width * 0.5 + pin.offset_x;
            const double y = state.y(cell.id) + cell.height * 0.5 + pin.offset_y;
            if (finite(x) && finite(y)) {
                image->draw_line(camera.px(root_x), camera.py(root_y),
                                 camera.px(x), camera.py(y), net_color, 0.25F);
            }
        }
        ++drawn;
    }
}

void draw_rows(cimg_library::CImg<unsigned char>* image,
               const PlacementDB& db,
               const PlotCamera& camera) {
    const unsigned char row_color[] = {232, 232, 232};
    for (const auto& row : db.design.rows) {
        if (!finite(row.origin_y) || !finite(row.x_min()) || !finite(row.x_max()) ||
            row.height <= 0.0 || row.x_max() <= row.x_min()) {
            continue;
        }
        const int top = std::min(camera.py(row.origin_y), camera.py(row.origin_y + row.height));
        const int bottom = std::max(camera.py(row.origin_y), camera.py(row.origin_y + row.height));
        image->draw_rectangle(camera.px(row.x_min()), top, camera.px(row.x_max()), bottom,
                              row_color, 0.75F);
    }
}

void render_cells(const PlacementDB& db, const PlacementState& state,
                  const PlotCamera& camera, const PlotOptions& options,
                  const std::string& output_path) {
    cimg_library::CImg<unsigned char> image(camera.width, camera.height, 1, 3, 255);
    const unsigned char core_color[] = {30, 30, 30};

    if (options.draw_rows) {
        draw_rows(&image, db, camera);
    }
    if (options.draw_nets) {
        draw_nets(&image, db, state, camera);
    }
    for (const auto& cell : db.design.cells) {
        draw_cell(&image, cell, state, camera);
    }

    const auto& core = db.design.core;
    const int left = std::min(camera.px(core.lx), camera.px(core.ux));
    const int right = std::max(camera.px(core.lx), camera.px(core.ux));
    const int top = std::min(camera.py(core.ly), camera.py(core.uy));
    const int bottom = std::max(camera.py(core.ly), camera.py(core.uy));
    image.draw_rectangle(left, top, right, bottom, core_color, 1.0F, ~0U);

    const std::filesystem::path path = normalized_path(output_path);
    try {
        image.save(path.string().c_str());
    } catch (const cimg_library::CImgException& error) {
        throw std::runtime_error("Cannot write plot '" + path.string() + "': " + error.what());
    }
    std::cout << "    Plot Written To: " << path.string() << '\n';
}
#endif  // PLC_HAS_CIMG

}  // namespace

bool CImgVisualizer::is_available() {
#if PLC_HAS_CIMG
    return true;
#else
    return false;
#endif
}

bool CImgVisualizer::png_supported() {
#if PLC_HAS_CIMG && PLC_HAS_PNG
    return true;
#else
    return false;
#endif
}

std::string CImgVisualizer::default_extension() {
    return png_supported() ? ".png" : ".bmp";
}

void CImgVisualizer::write(const PlacementDB& db,
                            const PlacementState& state,
                            const std::string& output_path,
                            const PlotOptions& options) const {
#if !PLC_HAS_CIMG
    (void)db;
    (void)state;
    (void)output_path;
    (void)options;
    throw std::runtime_error(
        "CImg visualization is unavailable: install cimg-dev (Ubuntu) or provide CImg.h, then reconfigure CMake");
#else
    if (state.size() < db.design.cells.size()) {
        throw std::runtime_error("Cannot plot: PlacementState does not contain all cells");
    }
    const PlotRegion region = chip_region(db, state);
    const PlotCamera camera = make_plot_camera(region, options.width, options.margin, false);
    render_cells(db, state, camera, options, output_path);
#endif
}

void CImgVisualizer::write_cells(const PlacementDB& db,
                                 const PlacementState& state,
                                 const std::string& output_path,
                                 const PlotOptions& options,
                                 const PlotCamera& camera) const {
#if !PLC_HAS_CIMG
    (void)db;
    (void)state;
    (void)output_path;
    (void)options;
    (void)camera;
    throw std::runtime_error(
        "CImg visualization is unavailable: install cimg-dev (Ubuntu) or provide CImg.h, then reconfigure CMake");
#else
    if (state.size() < db.design.cells.size()) {
        throw std::runtime_error("Cannot plot: PlacementState does not contain all cells");
    }
    render_cells(db, state, camera, options, output_path);
#endif
}

}  // namespace plc
