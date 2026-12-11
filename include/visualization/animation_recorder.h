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
    std::size_t max_frames = 400;         // hard cap; thinning still keeps the last frame
    int fps = 15;
    int crf = 18;
    std::size_t width = 1600;             // animation image width
    std::size_t margin = 24;
    bool keep_frames = false;
    std::size_t heatmap_max_bins = 512;
    // GP iteration upper bound. Used only to presize the thinning stride; the
    // actual frame count is always <= this estimate, so the cap is respected.
    std::size_t planned_iterations = 1;
};

// Captures global-placement iterations as bin-occupancy heat-map frames and
// encodes them into a video.
//
// Sampling / thinning / streaming contract:
//  * one frame is captured every `every` iterations;
//  * the sampling stride is scaled up (always a whole multiple of `every`) so
//    the projected frame count cannot exceed `max_frames` minus the reserved
//    final frame; the final state is therefore always kept;
//  * frames are written to a unique temp directory immediately, so at most one
//    frame is ever held in memory;
//  * the on-disk indices are renumbered 1..M by the write counter, so ffmpeg's
//    image2 demuxer sees a contiguous sequence with no gaps.
class AnimationRecorder {
public:
    AnimationRecorder(const PlacementDB& db, const AnimationOptions& options);

    // GP iteration callback. The view is read-only and must never mutate state.
    std::function<void(int, const PlacementState&, double, double)> callback();

    // Called after the placer returns. Renders the final state if the last
    // captured frame does not already match it, then encodes the sequence.
    // Returns true when a video was written. On failure the frame directory is
    // kept and the reason plus a copy-pasteable manual command are printed.
    bool finish(const PlacementState& final_state, std::size_t final_iteration);

    const PlotCamera& camera() const { return camera_; }
    std::size_t frames_written() const { return frames_written_; }
    const std::string& frame_directory() const { return frame_directory_; }

private:
    void capture(const PlacementState& state, std::size_t iteration);

    const PlacementDB* db_ = nullptr;
    AnimationOptions options_;
    HeatmapOptions heatmap_options_;
    PlotCamera camera_;
    std::string frame_directory_;
    std::string frame_extension_;
    std::size_t stride_ = 1;
    std::size_t frames_written_ = 0;
    int last_written_iteration_ = -1;
    double render_ms_ = 0.0;
    double encode_ms_ = 0.0;
    std::size_t frame_bytes_ = 0;
    bool finished_ = false;
};

}  // namespace plc
