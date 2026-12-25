// The view command: OpenGL window with real-time progressive black hole
// rendering and orbital camera controls. Ported from CRCL006A.cpp.

#include "sirius/app/cli/view_command.h"

#include "sirius/app/cli/cli_output.h"
#include "sirius/app/config/config_loader.h"
#include "sirius/app/config/session_config_adapter.h"
#include "sirius/app/viewer/interactive_viewer.h"
#include "sirius/base/resource_locator.h"
#include "sirius/base/windows_workload.h"

// Prevent GLFW from including a platform OpenGL header before GLAD owns the
// function declarations. This keeps the contract correct even when the format
// authority alphabetizes third-party includes.
#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>
#include <glad/glad.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

namespace sirius::app {

namespace cli = cli_output;

namespace {

struct DisplayFrame {
    std::mutex mutex;
    std::shared_ptr<const InteractiveViewer::FrameSnapshot> completed;
    bool needs_upload = false;
    std::vector<float> preview_pixels;
    int preview_width = 0;
    int preview_height = 0;
    std::uint64_t preview_generation = 0;
    bool preview_needs_upload = false;
    bool displaying_preview = false;
};

struct ViewerCallbackState {
    InteractiveViewer* viewer = nullptr;
    std::ostream* transcript = nullptr;
    std::mutex transcript_mutex;
    std::tuple<std::uint64_t, int, int> last_transcript_preview{};
    bool mouse_dragging = false;
    std::function<void()> save_view;
};

ViewerCallbackState* GetCallbackState(GLFWwindow* window) {
    return static_cast<ViewerCallbackState*>(glfwGetWindowUserPointer(window));
}

std::string_view ActionName(int action) {
    switch (action) {
        case GLFW_RELEASE:
            return "release";
        case GLFW_PRESS:
            return "press";
        case GLFW_REPEAT:
            return "repeat";
        default:
            return "unknown";
    }
}

std::string LoadShaderSource(const std::string& relative_path) {
    const auto path = base::ResolveResource(relative_path);
    if (!path) {
        throw std::runtime_error("required viewer shader is missing: " + relative_path);
    }
    std::ifstream file(*path, std::ios::binary);
    if (!file) {
        throw std::runtime_error("required viewer shader is unreadable: " + path->string());
    }
    return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
}

GLuint CompileShader(GLenum type, const std::string& source, const std::string& label) {
    const GLuint shader = glCreateShader(type);
    const char* text = source.c_str();
    glShaderSource(shader, 1, &text, nullptr);
    glCompileShader(shader);

    GLint compiled = GL_FALSE;
    glGetShaderiv(shader, GL_COMPILE_STATUS, &compiled);
    if (compiled == GL_TRUE) return shader;

    GLint length = 0;
    glGetShaderiv(shader, GL_INFO_LOG_LENGTH, &length);
    std::vector<char> log(static_cast<std::size_t>(std::max(length, 1)), '\0');
    glGetShaderInfoLog(shader, length, nullptr, log.data());
    glDeleteShader(shader);
    throw std::runtime_error("viewer shader compile failed (" + label + "): " + log.data());
}

GLuint BuildViewerShaderProgram() {
    const std::string vertex_source = LoadShaderSource("shaders/RDSD003A.vert");
    const std::string fragment_source = LoadShaderSource("shaders/RDSD003A.frag");
    const GLuint vertex = CompileShader(GL_VERTEX_SHADER, vertex_source, "RDSD003A.vert");
    GLuint fragment = 0;
    try {
        fragment = CompileShader(GL_FRAGMENT_SHADER, fragment_source, "RDSD003A.frag");
    } catch (...) {
        glDeleteShader(vertex);
        throw;
    }

    const GLuint program = glCreateProgram();
    glAttachShader(program, vertex);
    glAttachShader(program, fragment);
    glLinkProgram(program);
    glDeleteShader(vertex);
    glDeleteShader(fragment);

    GLint linked = GL_FALSE;
    glGetProgramiv(program, GL_LINK_STATUS, &linked);
    if (linked == GL_TRUE) return program;

    GLint length = 0;
    glGetProgramiv(program, GL_INFO_LOG_LENGTH, &length);
    std::vector<char> log(static_cast<std::size_t>(std::max(length, 1)), '\0');
    glGetProgramInfoLog(program, length, nullptr, log.data());
    glDeleteProgram(program);
    throw std::runtime_error("viewer shader link failed: " + std::string(log.data()));
}

const std::string& RequireValue(const std::vector<std::string>& args, std::size_t& index,
                                const std::string& option) {
    if (++index >= args.size()) {
        throw std::invalid_argument(option + " requires a value");
    }
    return args[index];
}

int ParseInteger(const std::string& text) {
    std::size_t consumed = 0;
    const int value = std::stoi(text, &consumed);
    if (consumed != text.size()) throw std::invalid_argument("trailing characters");
    return value;
}

double ParseDouble(const std::string& text) {
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value)) {
        throw std::invalid_argument("expected one finite number");
    }
    return value;
}

// Largest rectangle with the image's aspect ratio inside the given bounds.
std::pair<int, int> FitAspect(int image_width, int image_height, int max_width, int max_height) {
    const double scale = std::min(static_cast<double>(max_width) / image_width,
                                  static_cast<double>(max_height) / image_height);
    return {std::max(1, static_cast<int>(std::lround(image_width * scale))),
            std::max(1, static_cast<int>(std::lround(image_height * scale)))};
}

void KeyCallback(GLFWwindow* window, int key, int /*scancode*/, int action, int /*mods*/) {
    if (ViewerCallbackState* state = GetCallbackState(window); state != nullptr) {
        if (state->transcript != nullptr) {
            std::lock_guard<std::mutex> lock(state->transcript_mutex);
            *state->transcript << "keyboard-callback key=" << key
                               << " action=" << ActionName(action) << '\n'
                               << std::flush;
        }
        if (key == GLFW_KEY_ESCAPE && action == GLFW_PRESS) {
            state->viewer->Stop();
            glfwSetWindowShouldClose(window, GLFW_TRUE);
            return;
        }
        if (key == GLFW_KEY_F5) {
            if (action == GLFW_PRESS && state->save_view) state->save_view();
            return;
        }
        state->viewer->ProcessKey(key, action);
    }
}

void CursorPosCallback(GLFWwindow* window, double xpos, double ypos) {
    if (ViewerCallbackState* state = GetCallbackState(window); state != nullptr) {
        if (state->transcript != nullptr) {
            std::lock_guard<std::mutex> lock(state->transcript_mutex);
            *state->transcript << "pointer-callback kind=cursor x=" << xpos << " y=" << ypos
                               << " dragging=" << std::boolalpha << state->mouse_dragging << '\n'
                               << std::flush;
        }
        state->viewer->ProcessMouseMove(xpos, ypos, state->mouse_dragging);
    }
}

void MouseButtonCallback(GLFWwindow* window, int button, int action, int /*mods*/) {
    if (ViewerCallbackState* state = GetCallbackState(window); state != nullptr) {
        if (state->transcript != nullptr) {
            std::lock_guard<std::mutex> lock(state->transcript_mutex);
            *state->transcript << "pointer-callback kind=button button=" << button
                               << " action=" << ActionName(action) << '\n'
                               << std::flush;
        }
        if (button == GLFW_MOUSE_BUTTON_LEFT) {
            state->mouse_dragging = (action == GLFW_PRESS);
        }
    }
}

void ScrollCallback(GLFWwindow* window, double /*xoffset*/, double yoffset) {
    if (ViewerCallbackState* state = GetCallbackState(window); state != nullptr) {
        if (state->transcript != nullptr) {
            std::lock_guard<std::mutex> lock(state->transcript_mutex);
            *state->transcript << "pointer-callback kind=scroll yoffset=" << yoffset << '\n'
                               << std::flush;
        }
        state->viewer->ProcessScroll(yoffset);
    }
}

void FramebufferSizeCallback(GLFWwindow* /*window*/, int /*width*/, int /*height*/) {
    // Handled in the main loop via glfwGetFramebufferSize.
}

// Width times height from the PNG header of the sky image, for admission.
// Zero when it cannot be read; the session then reports the missing file.
std::uint64_t SkyTexels() {
    const auto path = base::ResolveResource("assets/Starfield.png");
    if (!path) return 0;
    std::ifstream file(*path, std::ios::binary);
    std::array<char, 24> header{};
    if (!file.read(header.data(), header.size())) return 0;
    const auto big_endian = [&header](std::size_t at) {
        std::uint64_t value = 0;
        for (std::size_t i = at; i < at + 4; ++i)
            value = (value << 8) | static_cast<unsigned char>(header[i]);
        return value;
    };
    return big_endian(16) * big_endian(20);
}

// F5: write the live view and say how to render it.
void SaveCurrentView(const InteractiveViewer& viewer, const SiriusConfig& config,
                     render::RenderBackend backend) {
    const auto saved = SaveView(config, viewer.GetCameraState(), backend, "renders/views");
    if (!saved) {
        cli::Error(saved.error().Description());
        return;
    }
    cli::Success("Saved view: " + saved->config_path.string());
    cli::Info("Render it with: " + RenderCommandLine(*saved));
    // Environment overrides beat a configuration file.
    SiriusConfig rendered = saved->config;
    if (!ConfigLoader::ApplyEnvironmentOverrides(rendered) ||
        nlohmann::json(rendered) != nlohmann::json(saved->config))
        cli::Warning("SIRIUS_* variables are set and will override parts of the saved view");
}

}  // namespace

std::string ViewCommand::Usage() const {
    std::ostringstream ss;
    ss << "Usage: sirius view [options]\n\n"
       << "Launch interactive viewer with real-time progressive rendering.\n\n"
       << "Controls:\n"
       << "  W/S          Move closer/further from black hole\n"
       << "  A/D          Orbit left/right (azimuthal)\n"
       << "  Q/E          Tilt up/down (inclination)\n"
       << "  Mouse Drag   Orbit the black hole\n"
       << "  Scroll       Zoom (adjust FOV)\n"
       << "  F5           Save the view to renders/views\n"
       << "  ESC          Exit viewer\n\n"
       << "Options:\n"
       << "  --width <w>         Window width (default: 1920)\n"
       << "  --height <h>        Window height (default: 1080)\n"
       << "  --spin <a>          Spin a/M; negative is a retrograde disk (default: 0)\n"
       << "  --distance <r>      Observer coordinate radius (5M-1000M; default: 50)\n"
       << "  --inclination <deg> Observer inclination (default: 90)\n"
       << "  --lens <name>       Pinhole, ThinLens, Fisheye or Equirectangular\n"
       << "  --fov <deg>         Field of view (default: 60)\n"
       << "  --no-disk           Disable accretion disk\n"
       << "  --jets              Decline: covariant jet transfer is not represented\n"
       << "  --cpu                Pin the CPU render path\n"
       << "  --gpu                Require the Vulkan render path\n"
       << "  --backend <name>     Select auto, cpu, or vulkan\n"
       << "                      auto previews on the CPU where its fast path applies\n";
    return ss.str();
}

bool ViewCommand::ParseArgs(const std::vector<std::string>& args, const GlobalOptions& /*globals*/,
                            SiriusConfig& config) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& arg = args[i];

        try {
            if (arg == "--width") {
                config.render.width = ParseInteger(RequireValue(args, i, arg));
            } else if (arg == "--height") {
                config.render.height = ParseInteger(RequireValue(args, i, arg));
            } else if (arg == "--spin") {
                ApplyViewSpin(config.metric, ParseDouble(RequireValue(args, i, arg)));
            } else if (arg == "--distance") {
                config.observer.distance = ParseDouble(RequireValue(args, i, arg));
            } else if (arg == "--inclination") {
                config.observer.inclination = ParseDouble(RequireValue(args, i, arg));
            } else if (arg == "--lens") {
                config.observer.lens_model = RequireValue(args, i, arg);
                ApplyCompatibleLensDefaults(config.observer);
            } else if (arg == "--fov") {
                config.observer.fov = ParseDouble(RequireValue(args, i, arg));
            } else if (arg == "--no-disk") {
                config.disk_enabled = false;
            } else if (arg == "--jets") {
                jets_enabled_ = true;
            } else if (arg == "--cpu") {
                config.backend.preferred = "cpu";
            } else if (arg == "--gpu") {
                config.backend.preferred = "vulkan";
            } else if (arg == "--backend") {
                config.backend.preferred = RequireValue(args, i, arg);
            } else {
                cli::Error("Unknown view option: " + arg);
                return false;
            }
        } catch (const std::exception& e) {
            cli::Error("Invalid value for " + arg + ": " + e.what());
            return false;
        }
    }
    return true;
}

int ViewCommand::Execute(const std::vector<std::string>& args, const GlobalOptions& globals,
                         SiriusConfig& config) {
    jets_enabled_ = false;
    DisplayFrame display_frame;
    std::ofstream input_transcript;

    if (!ParseArgs(args, globals, config)) {
        return 1;
    }
    const auto errors = ConfigLoader::Validate(config);
    if (!errors.empty()) {
        for (const auto& error : errors) cli::Error(error);
        return 1;
    }
    if (jets_enabled_) {
        cli::Error(
            "Relativistic jets require covariant geodesic radiative transfer, which is not "
            "represented");
        return 1;
    }

    if (const char* path = std::getenv("SIRIUS_VIEWER_INPUT_TRANSCRIPT"); path != nullptr) {
        if (*path == '\0') {
            cli::Error("SIRIUS_VIEWER_INPUT_TRANSCRIPT must name a file when set");
            return 1;
        }
        input_transcript.open(path, std::ios::out | std::ios::trunc);
        if (!input_transcript) {
            cli::Error("Could not open the requested viewer input transcript");
            return 1;
        }
    }

    if (PreviewsOnCpu(config)) {
        cli::Info("Backend auto: previewing on the CPU fast path (--gpu forces Vulkan)");
        config.backend.preferred = "cpu";
    }
    auto adapted = MakeSessionConfig(config);
    if (!adapted) {
        cli::Error(adapted.error().Description());
        return 1;
    }
    render::SessionConfig resolved = std::move(*adapted);
    resolved.verbose_diagnostics = globals.verbose;
    if (resolved.metric_id != core::MetricId::Schwarzschild &&
        resolved.metric_id != core::MetricId::Kerr) {
        cli::Error("The interactive viewer currently represents Schwarzschild and Kerr only");
        return 1;
    }
    if (resolved.backend == render::RenderBackend::Cpu && resolved.enable_parallel_rendering &&
        resolved.thread_count == 0) {
        resolved.thread_count = ViewerThreads(std::thread::hardware_concurrency());
    }
#if defined(_WIN32)
    if (const int refused = base::AdmitRender(ViewerRenderDemand(resolved, SkyTexels())))
        return refused;
#endif
    if (!glfwInit()) {
        cli::Error("Failed to initialize GLFW");
        return 1;
    }

    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
#ifdef __APPLE__
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);
#endif

    std::string title =
        "Sirius - Interactive Black Hole Viewer (a=" + std::to_string(config.metric.spin) + ")";
    GLFWwindow* window = glfwCreateWindow(config.render.width, config.render.height, title.c_str(),
                                          nullptr, nullptr);
    if (!window) {
        cli::Error("Failed to create GLFW window");
        glfwTerminate();
        return 1;
    }

    // The requested render size may not fit the desktop. Shrink only the
    // window; the render keeps its size and is fitted to the framebuffer.
    if (GLFWmonitor* monitor = glfwGetPrimaryMonitor(); monitor != nullptr) {
        int x = 0, y = 0, width = 0, height = 0;
        glfwGetMonitorWorkarea(monitor, &x, &y, &width, &height);
        int left = 0, top = 0, right = 0, bottom = 0;
        glfwGetWindowFrameSize(window, &left, &top, &right, &bottom);
        const int free_width = width - left - right;
        const int free_height = height - top - bottom;
        if (free_width > 0 && free_height > 0 &&
            (config.render.width > free_width || config.render.height > free_height)) {
            const auto [fit_width, fit_height] =
                FitAspect(config.render.width, config.render.height, free_width, free_height);
            glfwSetWindowSize(window, fit_width, fit_height);
            glfwSetWindowPos(window, x + left + (free_width - fit_width) / 2,
                             y + top + (free_height - fit_height) / 2);
        }
    }

    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);  // VSync.

    if (!gladLoadGLLoader((GLADloadproc)glfwGetProcAddress)) {
        cli::Error("Failed to initialize GLAD");
        glfwDestroyWindow(window);
        glfwTerminate();
        return 1;
    }

    // The uploaded fp32 texture is display-linear. RDSD003A.frag applies the
    // one live IEC sRGB encode, so a capable default framebuffer must not apply
    // a second hardware encode.
    glDisable(GL_FRAMEBUFFER_SRGB);

    const GLubyte* gl_version = glGetString(GL_VERSION);
    if (gl_version == nullptr) {
        cli::Error("OpenGL context did not report a version string");
        glfwDestroyWindow(window);
        glfwTerminate();
        return 1;
    }
    cli::Info("OpenGL " + std::string(reinterpret_cast<const char*>(gl_version)));

    GLuint texture = 0;
    glGenTextures(1, &texture);
    glBindTexture(GL_TEXTURE_2D, texture);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

    InteractiveViewer viewer;
    ViewerCallbackState callback_state{
        .viewer = &viewer,
        .transcript = input_transcript ? &input_transcript : nullptr,
    };
    callback_state.save_view = [&viewer, &config, backend = resolved.backend] {
        SaveCurrentView(viewer, config, backend);
    };
    glfwSetWindowUserPointer(window, &callback_state);
    glfwSetKeyCallback(window, KeyCallback);
    glfwSetCursorPosCallback(window, CursorPosCallback);
    glfwSetMouseButtonCallback(window, MouseButtonCallback);
    glfwSetScrollCallback(window, ScrollCallback);
    glfwSetFramebufferSizeCallback(window, FramebufferSizeCallback);
    if (callback_state.transcript != nullptr) {
        std::lock_guard<std::mutex> lock(callback_state.transcript_mutex);
        *callback_state.transcript
            << "window-created opengl-version=" << reinterpret_cast<const char*>(gl_version) << '\n'
            << std::flush;
    }

    ViewerConfig view_config;
    view_config.session_template = resolved;
    if (resolved.backend == render::RenderBackend::Vulkan) {
        // Bound the first complete preview independently of the window size.
        // The subsequent refinement still reaches the requested dimensions.
        constexpr int kFirstPreviewLongEdge = 32;
        const int long_edge = std::max(config.render.width, config.render.height);
        const auto first_preview_dimension = [long_edge](int dimension) {
            return std::max(1, (dimension * kFirstPreviewLongEdge + long_edge / 2) / long_edge);
        };
        view_config.preview_width = first_preview_dimension(config.render.width);
        view_config.preview_height = first_preview_dimension(config.render.height);
    } else {
        view_config.preview_width =
            std::min(config.render.width, std::max(64, config.render.width / 4));
        view_config.preview_height =
            std::min(config.render.height, std::max(64, config.render.height / 4));
    }
    view_config.final_width = config.render.width;
    view_config.final_height = config.render.height;
    view_config.black_hole_mass = resolved.black_hole_mass;
    view_config.black_hole_spin = resolved.black_hole_spin;
    view_config.metric_id = resolved.metric_id;
    view_config.observer_distance = config.observer.distance;
    view_config.observer_inclination = config.inclination_radians();
    view_config.observer_azimuth = config.observer.azimuth * core::constants::math::kPi / 180.0;
    view_config.observer_fov = static_cast<float>(config.observer.fov);
    view_config.enable_disk = config.disk_enabled;
    view_config.enable_volumetric = config.volumetric.enabled;
    view_config.backend = resolved.backend;

    if (!viewer.Initialise(view_config)) {
        cli::Error("Viewer configuration is outside the represented operating domain");
        glfwSetWindowUserPointer(window, nullptr);
        glDeleteTextures(1, &texture);
        glfwDestroyWindow(window);
        glfwTerminate();
        return 1;
    }
    viewer.SetFrameCallback([&display_frame, &callback_state, &viewer,
                             backend = view_config.backend](const float*, int width, int height) {
        auto completed = viewer.GetCompletedFrame();
        {
            std::lock_guard<std::mutex> lock(display_frame.mutex);
            display_frame.completed = std::move(completed);
            display_frame.needs_upload = true;
            display_frame.preview_needs_upload = false;
        }
        if (callback_state.transcript != nullptr) {
            std::lock_guard<std::mutex> lock(callback_state.transcript_mutex);
            *callback_state.transcript
                << "frame-published backend="
                << (backend == render::RenderBackend::Vulkan ? "Vulkan" : "Cpu")
                << " width=" << width << " height=" << height << '\n'
                << std::flush;
        }
    });

    viewer.SetPreviewCallback([&display_frame, &callback_state, &viewer](const float* data,
                                                                         int width, int height,
                                                                         std::uint64_t generation) {
        {
            std::lock_guard<std::mutex> lock(display_frame.mutex);
            if (generation != viewer.GetPreviewGeneration()) return;
            display_frame.preview_pixels.assign(
                data, data + static_cast<std::size_t>(width) * height * 4);
            display_frame.preview_width = width;
            display_frame.preview_height = height;
            display_frame.preview_generation = generation;
            display_frame.preview_needs_upload = true;
        }
        if (callback_state.transcript != nullptr) {
            std::lock_guard<std::mutex> lock(callback_state.transcript_mutex);
            const auto preview = std::tuple{generation, width, height};
            if (callback_state.last_transcript_preview == preview) return;
            callback_state.last_transcript_preview = preview;
            *callback_state.transcript << "tile-preview-published generation=" << generation
                                       << " width=" << width << " height=" << height << '\n'
                                       << std::flush;
        }
    });

    // Fullscreen quad.
    float quad_vertices[] = {
        // pos      // tex
        -1.0f, -1.0f, 0.0f, 1.0f, 1.0f,  -1.0f, 1.0f, 1.0f,
        1.0f,  1.0f,  1.0f, 0.0f, -1.0f, 1.0f,  0.0f, 0.0f,
    };
    unsigned int quad_indices[] = {0, 1, 2, 2, 3, 0};

    GLuint vao, vbo, ebo;
    glGenVertexArrays(1, &vao);
    glGenBuffers(1, &vbo);
    glGenBuffers(1, &ebo);

    glBindVertexArray(vao);
    glBindBuffer(GL_ARRAY_BUFFER, vbo);
    glBufferData(GL_ARRAY_BUFFER, sizeof(quad_vertices), quad_vertices, GL_STATIC_DRAW);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ebo);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, sizeof(quad_indices), quad_indices, GL_STATIC_DRAW);

    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 4 * sizeof(float), (void*)0);
    glEnableVertexAttribArray(0);
    glVertexAttribPointer(1, 2, GL_FLOAT, GL_FALSE, 4 * sizeof(float), (void*)(2 * sizeof(float)));
    glEnableVertexAttribArray(1);

    GLuint shader_program = 0;
    try {
        shader_program = BuildViewerShaderProgram();
    } catch (const std::exception& error) {
        cli::Error(error.what());
        glfwSetWindowUserPointer(window, nullptr);
        glDeleteVertexArrays(1, &vao);
        glDeleteBuffers(1, &vbo);
        glDeleteBuffers(1, &ebo);
        glDeleteTextures(1, &texture);
        glfwDestroyWindow(window);
        glfwTerminate();
        return 1;
    }

    if (!viewer.Start()) {
        cli::Error("Failed to start the viewer render thread");
        glfwSetWindowUserPointer(window, nullptr);
        glDeleteVertexArrays(1, &vao);
        glDeleteBuffers(1, &vbo);
        glDeleteBuffers(1, &ebo);
        glDeleteProgram(shader_program);
        glDeleteTextures(1, &texture);
        glfwDestroyWindow(window);
        glfwTerminate();
        return 1;
    }
    cli::Success("Interactive viewer started");
    cli::Info("Controls: WASD move, Q/E tilt, drag orbit, scroll zoom, F5 save view, ESC quit");

    auto last_time = glfwGetTime();
    std::string reported_error;

    while (!glfwWindowShouldClose(window) && viewer.IsRunning()) {
        auto current_time = glfwGetTime();
        // A Windows title-bar drag or resize blocks event polling; do not turn
        // that pause into one large camera step.
        const float dt = std::min(static_cast<float>(current_time - last_time), 0.1f);
        last_time = current_time;

        viewer.UpdateCamera(dt);

        glfwPollEvents();

        {
            std::lock_guard<std::mutex> lock(display_frame.mutex);
            const auto upload = [&](const float* pixels, int width, int height) {
                glBindTexture(GL_TEXTURE_2D, texture);
                // Both owners publish configured display-linear RGBA. The
                // fragment shader alone applies the transfer encode.
                glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA32F, width, height, 0, GL_RGBA, GL_FLOAT,
                             pixels);
            };
            const auto& completed = display_frame.completed;
            if (display_frame.preview_generation != viewer.GetPreviewGeneration()) {
                display_frame.preview_needs_upload = false;
                if (display_frame.displaying_preview) {
                    // Restore the last completed frame after a cancelled/restarted
                    // provisional generation; before the first final frame use black.
                    const float black[4] = {0, 0, 0, 1};
                    if (completed) {
                        upload(completed->pixels.data(), completed->width, completed->height);
                    } else {
                        upload(black, 1, 1);
                    }
                    display_frame.displaying_preview = false;
                }
            }
            if (display_frame.needs_upload && completed) {
                upload(completed->pixels.data(), completed->width, completed->height);
                display_frame.needs_upload = false;
                display_frame.displaying_preview = false;
            } else if (display_frame.preview_needs_upload &&
                       display_frame.preview_generation == viewer.GetPreviewGeneration()) {
                upload(display_frame.preview_pixels.data(), display_frame.preview_width,
                       display_frame.preview_height);
                display_frame.preview_needs_upload = false;
                display_frame.displaying_preview = true;
            }
        }

        int fb_width, fb_height;
        glfwGetFramebufferSize(window, &fb_width, &fb_height);
        if (fb_width <= 0 || fb_height <= 0) {
            // Minimised: swapping may not wait for vertical sync, so block on
            // events rather than spin against the render threads.
            glfwWaitEventsTimeout(0.1);
            continue;
        }
        const auto [view_width, view_height] =
            FitAspect(view_config.final_width, view_config.final_height, fb_width, fb_height);
        glViewport((fb_width - view_width) / 2, (fb_height - view_height) / 2, view_width,
                   view_height);
        glClearColor(0.0f, 0.0f, 0.0f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);

        glUseProgram(shader_program);
        glBindTexture(GL_TEXTURE_2D, texture);
        glBindVertexArray(vao);
        glDrawElements(GL_TRIANGLES, 6, GL_UNSIGNED_INT, 0);

        glfwSwapBuffers(window);

        const auto refinement = viewer.GetRefinementState();
        const auto camera = viewer.GetCameraState();
        std::ostringstream status;
        const int displayed_level =
            std::min(refinement.current_level + 1, view_config.refinement_levels);
        status << "Sirius - r=" << std::fixed << std::setprecision(1) << camera.r
               << " (r/M=" << camera.r / view_config.black_hole_mass << "), Level "
               << displayed_level << "/" << view_config.refinement_levels << " ("
               << refinement.current_width << "x" << refinement.current_height << ")";
        if (refinement.moving) {
            status << " [Moving]";
        } else if (refinement.complete) {
            status << " [Complete]";
        }
        const std::string error = viewer.GetLastError();
        if (error != reported_error && !error.empty()) cli::Error(error);
        reported_error = error;
        if (!error.empty()) status << " - FAILED, showing the last good picture: " << error;
        glfwSetWindowTitle(window, status.str().c_str());
    }

    viewer.Stop();
    const std::string viewer_error = viewer.GetLastError();
    glfwSetWindowUserPointer(window, nullptr);

    glDeleteVertexArrays(1, &vao);
    glDeleteBuffers(1, &vbo);
    glDeleteBuffers(1, &ebo);
    glDeleteProgram(shader_program);
    glDeleteTextures(1, &texture);

    glfwDestroyWindow(window);
    glfwTerminate();

    if (!viewer_error.empty()) {
        cli::Error(viewer_error);
        return 1;
    }
    cli::Success("Viewer closed");
    return 0;
}

}  // namespace sirius::app
