#include "visualization/animation_recorder.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "visualization/cimg_visualizer.h"
#include "visualization/video_encoder.h"

namespace plc {
namespace {

double elapsed_ms(const std::chrono::steady_clock::time_point& begin) {
    return std::chrono::duration<double, std::milli>(
               std::chrono::steady_clock::now() - begin)
        .count();
}

std::string zero_padded(std::size_t value, int width) {
    std::ostringstream out;
    out << std::setw(width) << std::setfill('0') << value;
    return out.str();
}

std::filesystem::path unique_frame_directory() {
    static std::atomic<unsigned long long> counter{0};
    const std::filesystem::path base = std::filesystem::temp_directory_path();
    for (int attempt = 0; attempt < 1000; ++attempt) {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        std::ostringstream name;
        name << "plc_layout_anim_" << static_cast<long long>(stamp) << "_"
             << counter.fetch_add(1);
        const std::filesystem::path candidate = base / name.str();
        std::error_code ec;
        if (std::filesystem::create_directories(candidate, ec) || std::filesystem::exists(candidate)) {
            return candidate;
        }
    }
    throw std::runtime_error("Cannot create a temporary directory for animation frames");
}

}  // namespace

AnimationRecorder::AnimationRecorder(const PlacementDB& db, const AnimationOptions& options)
    : db_(&db), options_(options) {
    if (!CImgVisualizer::is_available()) {
        throw std::runtime_error(
            "Animation requires CImg for heat-map frames: install cimg-dev (Ubuntu) or provide "
            "CImg.h, then reconfigure CMake");
    }
    frame_extension_ = CImgVisualizer::default_extension();
    heatmap_options_.max_bins = std::max<std::size_t>(1, options.heatmap_max_bins);
    heatmap_options_.draw_rows = false;

    const PlotRegion region = animation_region(db);
    camera_ = make_plot_camera(region, options.width, options.margin, true);

    // Presize the thinning stride from the GP iteration upper bound. Actual
    // iterations never exceed it, so the projected count below is an upper
    // bound and the hard cap holds. One slot is reserved for the final frame.
    const std::size_t every = std::max<std::size_t>(1, options.every);
    const std::size_t max_frames = std::max<std::size_t>(1, options.max_frames);
    const std::size_t planned = std::max<std::size_t>(1, options.planned_iterations);
    const std::size_t budget = max_frames >= 2 ? max_frames - 1 : 0;
    std::size_t stride = every;
    if (budget == 0) {
        stride = planned + every;  // keep only the final frame
    } else {
        while ((planned + stride - 1) / stride > budget) {
            stride += every;
        }
    }
    stride_ = stride;

    frame_directory_ = unique_frame_directory().string();
}

std::function<void(int, const PlacementState&, double, double)> AnimationRecorder::callback() {
    return [this](int iter, const PlacementState& state, double, double) {
        if (iter <= 0 || iter == last_written_iteration_) {
            return;
        }
        if (static_cast<std::size_t>(iter) % stride_ != 0) {
            return;
        }
        capture(state, static_cast<std::size_t>(iter));
    };
}

void AnimationRecorder::capture(const PlacementState& state, std::size_t iteration) {
    if (frames_written_ >= std::max<std::size_t>(1, options_.max_frames)) {
        return;
    }
    const std::filesystem::path path =
        std::filesystem::path(frame_directory_) /
        ("frame_" + zero_padded(frames_written_ + 1, 5) + frame_extension_);

    const auto begin = std::chrono::steady_clock::now();
    write_heatmap_frame(*db_, state, camera_, path.string(), heatmap_options_);
    render_ms_ += elapsed_ms(begin);

    std::error_code ec;
    const auto size = std::filesystem::file_size(path, ec);
    if (!ec) {
        frame_bytes_ += static_cast<std::size_t>(size);
    }
    ++frames_written_;
    last_written_iteration_ = static_cast<int>(iteration);
}

bool AnimationRecorder::finish(const PlacementState& final_state, std::size_t final_iteration) {
    if (finished_) {
        return false;
    }
    finished_ = true;

    // Guarantee the last frame matches the final placement (and the static plot).
    if (frames_written_ == 0 || last_written_iteration_ != static_cast<int>(final_iteration)) {
        capture(final_state, final_iteration);
    }
    if (frames_written_ == 0) {
        throw std::runtime_error("Animation produced no frames; nothing to encode");
    }

    VideoEncodeOptions encode;
    encode.fps = options_.fps;
    encode.crf = options_.crf;
    encode.frame_extension = frame_extension_;

    const auto begin = std::chrono::steady_clock::now();
    const VideoEncodeResult result = encode_frames(frame_directory_, options_.output_path, encode);
    encode_ms_ = elapsed_ms(begin);

    const double peak_mib = static_cast<double>(frame_bytes_) / (1024.0 * 1024.0);
    {
        std::ostringstream perf;
        perf << "    Animation Render: " << std::fixed << std::setprecision(1) << render_ms_
             << " ms; Encode: " << encode_ms_ << " ms; Frame Dir Peak: " << std::setprecision(2)
             << peak_mib << " MiB (" << frames_written_ << " frames)\n";
        std::cout << perf.str();
    }

    if (!result.ok) {
        std::cerr << "    Animation Encoding Failed: " << result.error << '\n'
                  << "    Frames Kept At: " << frame_directory_ << '\n'
                  << "    Manual Command: " << result.manual_command << '\n';
        std::cout << std::flush;
        return false;
    }

    std::cout << "    Animation Written To: " << options_.output_path
              << " (frames=" << frames_written_ << ", fps=" << options_.fps
              << ", encoder=" << result.encoder << ", size=" << camera_.width << "x"
              << camera_.height << ")\n";

    if (options_.keep_frames) {
        std::cout << "    Animation Frames Kept At: " << frame_directory_ << '\n';
    } else {
        std::error_code ec;
        std::filesystem::remove_all(frame_directory_, ec);
    }
    return true;
}

}  // namespace plc
