#include "visualization/video_encoder.h"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#include <process.h>
#include <sys/stat.h>
#else
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace plc {
namespace {

// run_process() sentinels shared by both platform implementations.
constexpr int kProcessSpawnFailure = -1;
constexpr int kExecNotFound = 127;

constexpr const char* kScaleFilter = "scale=trunc(iw/2)*2:trunc(ih/2)*2";

std::string tail(const std::string& text, std::size_t max_bytes) {
    if (text.size() <= max_bytes) {
        return text;
    }
    return "..." + text.substr(text.size() - max_bytes);
}

std::string shell_quote(const std::string& value) {
    std::string quoted = "'";
    for (const char c : value) {
        if (c == '\'') {
            quoted += "'\\''";
        } else {
            quoted += c;
        }
    }
    quoted += "'";
    return quoted;
}

std::vector<std::string> build_args(const std::string& ffmpeg,
                                    const std::string& input_pattern,
                                    const std::string& output_path,
                                    int fps,
                                    int crf,
                                    const std::string& codec) {
    std::vector<std::string> args = {
        ffmpeg,
        "-y",
        "-framerate", std::to_string(fps),
        "-start_number", "1",
        "-i", input_pattern,
        "-c:v", codec,
    };
    if (codec == "libx264") {
        args.push_back("-preset");
        args.push_back("medium");
        args.push_back("-crf");
        args.push_back(std::to_string(crf));
    } else {
        // mpeg4 has no CRF mode; a fixed qscale keeps the fallback deterministic.
        args.push_back("-q:v");
        args.push_back("3");
    }
    args.push_back("-pix_fmt");
    args.push_back("yuv420p");
    args.push_back("-vf");
    args.push_back(kScaleFilter);
    args.push_back("-movflags");
    args.push_back("+faststart");
    args.push_back(output_path);
    return args;
}

std::string manual_command(const std::string& ffmpeg,
                           const std::string& input_pattern,
                           const std::string& output_path,
                           const VideoEncodeOptions& options) {
    return shell_quote(ffmpeg) +
           " -y -framerate " + std::to_string(options.fps) +
           " -start_number 1 -i " + shell_quote(input_pattern) +
           " -c:v libx264 -preset medium -crf " + std::to_string(options.crf) +
           " -pix_fmt yuv420p -vf " + shell_quote(kScaleFilter) +
           " -movflags +faststart " + shell_quote(output_path);
}

#if defined(_WIN32)

// Windows: redirect stdout+stderr to a temp log, then _spawnvp() with an argv
// array. No shell is involved, so the '%' in the image2 pattern is untouched.
int run_process(const std::vector<std::string>& args, std::string* output) {
    std::vector<const char*> argv;
    argv.reserve(args.size() + 1);
    for (const auto& arg : args) {
        argv.push_back(arg.c_str());
    }
    argv.push_back(nullptr);

    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const std::filesystem::path log_path =
        std::filesystem::temp_directory_path() /
        ("plc_ffmpeg_" + std::to_string(static_cast<long long>(stamp)) + ".log");

    // Flush placement summaries before redirecting the child process output.
    std::fflush(nullptr);
    const int saved_out = _dup(_fileno(stdout));
    const int saved_err = _dup(_fileno(stderr));
    const int fd = _open(log_path.string().c_str(), _O_CREAT | _O_WRONLY | _O_TRUNC,
                         _S_IREAD | _S_IWRITE);
    if (fd >= 0) {
        _dup2(fd, _fileno(stdout));
        _dup2(fd, _fileno(stderr));
    }

    const intptr_t code = _spawnvp(_P_WAIT, argv[0], argv.data());

    std::fflush(nullptr);
    if (fd >= 0) {
        _dup2(saved_out, _fileno(stdout));
        _dup2(saved_err, _fileno(stderr));
        _close(fd);
    }
    if (saved_out >= 0) {
        _close(saved_out);
    }
    if (saved_err >= 0) {
        _close(saved_err);
    }

    if (output != nullptr && std::filesystem::exists(log_path)) {
        std::FILE* log = std::fopen(log_path.string().c_str(), "rb");
        if (log != nullptr) {
            char buffer[4096];
            std::size_t n = 0;
            while ((n = std::fread(buffer, 1, sizeof(buffer), log)) > 0) {
                output->append(buffer, n);
            }
            std::fclose(log);
        }
    }
    std::error_code ec;
    std::filesystem::remove(log_path, ec);

    if (code < 0) {
        if (output != nullptr && output->empty()) {
            *output = "_spawnvp failed for: " + args.front();
        }
        return kExecNotFound;
    }
    return static_cast<int>(code);
}

#else  // POSIX

int run_process(const std::vector<std::string>& args, std::string* output) {
    std::vector<char*> argv;
    argv.reserve(args.size() + 1);
    for (const auto& arg : args) {
        argv.push_back(const_cast<char*>(arg.c_str()));
    }
    argv.push_back(nullptr);

    int pipe_fd[2];
    if (::pipe(pipe_fd) != 0) {
        if (output != nullptr) {
            *output = "pipe() failed: " + std::string(std::strerror(errno));
        }
        return kProcessSpawnFailure;
    }

    const pid_t pid = ::fork();
    if (pid < 0) {
        ::close(pipe_fd[0]);
        ::close(pipe_fd[1]);
        if (output != nullptr) {
            *output = "fork() failed: " + std::string(std::strerror(errno));
        }
        return kProcessSpawnFailure;
    }

    if (pid == 0) {
        // Child: merge stdout and stderr into the pipe so failures stay visible.
        ::dup2(pipe_fd[1], STDOUT_FILENO);
        ::dup2(pipe_fd[1], STDERR_FILENO);
        ::close(pipe_fd[0]);
        ::close(pipe_fd[1]);
        ::execvp(argv[0], argv.data());
        std::fprintf(stderr, "execvp(%s) failed: %s\n", argv[0], std::strerror(errno));
        ::_exit(kExecNotFound);
    }

    ::close(pipe_fd[1]);
    char buffer[4096];
    ssize_t n = 0;
    while ((n = ::read(pipe_fd[0], buffer, sizeof(buffer))) > 0) {
        if (output != nullptr) {
            output->append(buffer, static_cast<std::size_t>(n));
        }
    }
    ::close(pipe_fd[0]);

    int status = 0;
    while (::waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) {
            if (output != nullptr) {
                *output += "\nwaitpid() failed: " + std::string(std::strerror(errno));
            }
            return kProcessSpawnFailure;
        }
    }
    if (WIFEXITED(status)) {
        return WEXITSTATUS(status);
    }
    if (WIFSIGNALED(status)) {
        return 128 + WTERMSIG(status);
    }
    return kProcessSpawnFailure;
}

#endif  // defined(_WIN32)

}  // namespace

std::string find_ffmpeg() {
#ifdef PLC_FFMPEG_PATH
    std::error_code ec;
    if (std::filesystem::exists(PLC_FFMPEG_PATH, ec) && !ec) {
        return PLC_FFMPEG_PATH;
    }
#endif
    return "ffmpeg";  // Fall back to PATH resolution.
}

VideoEncodeResult encode_frames(const std::string& frame_dir,
                                const std::string& output_path,
                                const VideoEncodeOptions& options) {
    VideoEncodeResult result;
    result.ffmpeg_path = find_ffmpeg();

    // ffmpeg does not create the container's parent directory; do it here so a
    // missing "out/" folder produces a video rather than an opaque failure.
    const std::filesystem::path output_parent = std::filesystem::path(output_path).parent_path();
    if (!output_parent.empty()) {
        std::error_code ec;
        std::filesystem::create_directories(output_parent, ec);
    }

    const std::filesystem::path pattern_path =
        std::filesystem::path(frame_dir) / ("frame_%05d" + options.frame_extension);
    const std::string pattern = pattern_path.string();
    result.manual_command = manual_command(result.ffmpeg_path, pattern, output_path, options);

    struct Attempt {
        const char* codec;
        const char* label;
    };
    const Attempt attempts[] = {{"libx264", "ffmpeg/libx264"}, {"mpeg4", "ffmpeg/mpeg4"}};

    std::string stderr_tail;
    for (const auto& attempt : attempts) {
        const std::vector<std::string> args =
            build_args(result.ffmpeg_path, pattern, output_path, options.fps, options.crf,
                       attempt.codec);
        std::string captured;
        const int code = run_process(args, &captured);
        if (!captured.empty()) {
            stderr_tail = captured;
        }

        if (code == kExecNotFound) {
            result.error = "ffmpeg could not be executed ('" + result.ffmpeg_path +
                           "' not found); frames were kept at " + frame_dir;
            return result;
        }
        if (code == 0 && std::filesystem::exists(output_path)) {
            result.ok = true;
            result.encoder = attempt.label;
            return result;
        }
        result.error = std::string("ffmpeg encoder '") + attempt.codec +
                       "' failed (exit code " + std::to_string(code) + ")";
    }

    result.error += "; stderr tail: " + tail(stderr_tail, 400);
    return result;
}

}  // namespace plc
