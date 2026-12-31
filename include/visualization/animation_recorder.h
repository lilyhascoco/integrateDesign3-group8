#pragma once

#include <cstddef>
#include <functional>
#include <string>

#include "database/placement_db.h"
#include "database/placement_state.h"
#include "visualization/layout_heatmap.h"
#include "visualization/plot_camera.h"

namespace plc {

struct AnimationOptions {
    std::string output_path;              // e.g. out/adaptec1.mp4
    std::size_t every = 5;                // capture one frame every N iterations
    std::size_t max_frames = 400;         // includes the initial and final frames
    int fps = 15;
    int crf = 18;
    std::size_t width = 1600;             // animation image width
    std::size_t margin = 24;
    bool keep_frames = false;
    // GP iteration upper bound, used to set the sampling stride.
    std::size_t planned_iterations = 1;
};

// Writes the initial, sampled, and final placements as consecutive images for
// FFmpeg. The sampling stride is a multiple of `every`. A one-frame budget
// keeps only the final placement.
class AnimationRecorder {
public:
    AnimationRecorder(const PlacementDB& db, const PlacementState& initial_state,
                      const AnimationOptions& options);

    // GP iteration callback. The view is read-only and must never mutate state.
    std::function<void(int, const PlacementState&, double, double)> callback();

    // Called after the placer returns. Renders the final state if the last
    // captured frame does not already match it, then encodes the sequence.
    // Returns true when a video was written. On failure the frame directory is
    // kept and the reason plus a copy-pasteable manual command are printed.
    bool finish(const PlacementState& final_state, std::size_t final_iteration);

    const PlotCamera& camera() const { return camera_; }
    std::size_t stride() const { return stride_; }
    std::size_t frames_written() const { return frames_written_; }
    const std::string& frame_directory() const { return frame_directory_; }

private:
    void capture(const PlacementState& state, std::size_t iteration);

    AnimationOptions options_;
    PlotCamera camera_;
    LayoutHeatmap heatmap_;
    std::string frame_directory_;
    std::string frame_extension_;
    std::size_t stride_ = 0;
    std::size_t frames_written_ = 0;
    std::size_t last_written_iteration_ = 0;
    double render_ms_ = 0.0;
    double encode_ms_ = 0.0;
    std::size_t frame_bytes_ = 0;
    bool finished_ = false;
};

}  // namespace plc
