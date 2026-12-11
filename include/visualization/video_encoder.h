#pragma once

#include <cstddef>
#include <string>

namespace plc {

// Parameters passed to ffmpeg's image2 demuxer.
struct VideoEncodeOptions {
    int fps = 15;
    int crf = 18;                            // x264 CRF (mpeg4 fallback uses a fixed qscale).
    std::string frame_extension = ".png";    // ".png" or ".bmp"; must match the frames on disk.
};

struct VideoEncodeResult {
    bool ok = false;
    std::string encoder;         // "ffmpeg/libx264" or "ffmpeg/mpeg4" on success.
    std::string ffmpeg_path;     // the executable that was actually invoked.
    std::string error;           // non-empty when ok == false.
    std::string manual_command;  // copy-pasteable command for a manual retry.
};

// Resolves the ffmpeg executable: the path recorded by CMake (PLC_FFMPEG_PATH)
// when it still exists, otherwise the bare name "ffmpeg" resolved on PATH.
std::string find_ffmpeg();

// Encodes the contiguous frame sequence frame_%05d<ext> in frame_dir into
// output_path. Tries libx264 first and falls back to mpeg4. Process creation is
// argv-based (fork/execvp on POSIX, _spawnvp on Windows) and never goes through
// std::system, because the '%' in the image2 pattern must not be shell-expanded.
// The child's exit code is always checked; on failure the result carries the
// exit code, a stderr tail and a copy-pasteable manual command.
VideoEncodeResult encode_frames(const std::string& frame_dir,
                                const std::string& output_path,
                                const VideoEncodeOptions& options);

}  // namespace plc
