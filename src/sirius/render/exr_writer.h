#pragma once

// OpenEXR output via tinyexr. Ported from OUEW001A.h.
//
// EXR is the HDR interchange path: the writer receives the linear radiance
// buffer untouched and stores it as fp32. It applies no transfer encode,
// tonemap, or grade; those are display concerns owned by the PNG/PPM writers.
// This is the transfer-encode single authority the specification preserves.

#include "sirius/base/atomic_file.h"
#include "sirius/core/srgb_transfer.h"
#include "sirius/render/image_buffer.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <expected>
#include <format>
#include <memory>
#include <optional>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace sirius::render {

// Metadata embedded in (or accompanying) an EXR file.
struct EXRMetadata {
    std::string software_version;  // Empty records the built Sirius version.
    std::string camera_model;
    std::string metric_type;

    // Geometric scene parameters. Sirius does not infer a solar-mass scale.
    double black_hole_mass = 1.0;
    double black_hole_spin = 0.0;
    double observer_distance = 50.0;
    double observer_inclination = 90.0;

    // Render parameters.
    int samples_per_pixel = 1;
    double render_time_seconds = 0.0;  // Zero omits the attribute.

    // Scene-linear working RGB with Rec.709 primaries and D65 white, the space
    // the blackbody colours are computed in. The file also carries the
    // standard chromaticities and colorInteropID attributes.
    std::string color_space = "Sirius linear RGB";
    std::string sequence_frame;
    std::optional<float> disk_outer_m;
};

// Native session output only. Header inspection leaves pixels empty.
struct LinearExposure {
    std::string camera_model;
    ImageBufferRGBA image;
    std::string sequence_frame;
};
[[nodiscard]] std::expected<LinearExposure, std::string> ReadLinearExposure(
    const std::string& path, bool header_only = false);

// Any EXR image as linear RGB, for use as a sky. Alpha is ignored.
struct LinearSky {
    int width = 0, height = 0;
    std::shared_ptr<const float[]> rgb;
};
[[nodiscard]] std::expected<LinearSky, std::string> ReadLinearSky(
    std::span<const unsigned char> bytes);

// Width and height from the header, or nothing if the file is not an EXR image.
[[nodiscard]] std::optional<std::pair<int, int>> ExrImageSize(const std::string& path);

// Static utility for writing EXR and explicit PPM/PFM files. Every writer
// replaces its target atomically (see base::WriteFileAtomically).
class EXRWriter {
  public:
    // Human-readable form of the same metadata embedded in EXR attributes.
    static std::string GenerateMetadataHeader(const EXRMetadata& meta) {
        std::ostringstream oss;

        oss << "# " << meta.color_space << "\n";
        oss << "# Sirius Ray Tracer\n";
        oss << "# Software: " << meta.software_version << "\n";
        oss << "#\n";
        oss << "# Geometric Scene Parameters:\n";
        oss << "#   Metric Mass Parameter: " << meta.black_hole_mass << " coordinate units\n";
        oss << "#   Dimensionless Spin a/M: " << meta.black_hole_spin << "\n";
        if (meta.disk_outer_m) oss << "#   Disk Outer Radius: " << *meta.disk_outer_m << " M\n";
        oss << "#   Observer Coordinate Radius: " << meta.observer_distance
            << " coordinate units\n";
        oss << "#   Observer Inclination: " << meta.observer_inclination << " deg\n";
        oss << "#\n";
        oss << "# Render Settings:\n";
        oss << "#   Samples Per Pixel: " << meta.samples_per_pixel << "\n";
        if (meta.render_time_seconds > 0)
            oss << "#   Render Time: " << meta.render_time_seconds << " s\n";
        oss << "#\n";
        oss << "# Color Space: " << meta.color_space << "\n";

        return oss.str();
    }

    // Write an RGB HDR buffer to EXR. Returns true on success.
    static bool WriteExr(const std::string& path, const ImageBuffer& buffer,
                         const EXRMetadata& meta = EXRMetadata());

    // Write an RGBA HDR buffer to EXR. Returns true on success.
    static bool WriteExr(const std::string& path, const ImageBufferRGBA& buffer,
                         const EXRMetadata& meta = EXRMetadata());

    // Write borrowed interleaved RGBA float data with an exact shape.
    static bool WriteExrRgba(const std::string& path, int width, int height,
                             std::span<const float> pixels, const EXRMetadata& meta = EXRMetadata(),
                             std::string* error = nullptr);

    // Explicit PPM writer (portable pixmap, 8-bit sRGB-encoded).
    static bool WritePpm(const std::string& path, const ImageBuffer& buffer) {
        if (!buffer.HasValidShape() ||
            !std::all_of(buffer.pixels.begin(), buffer.pixels.end(),
                         [](float value) { return std::isfinite(value); })) {
            return false;
        }
        std::vector<std::uint8_t> srgb(buffer.pixels.size());
        std::transform(buffer.pixels.begin(), buffer.pixels.end(), srgb.begin(), EncodeSrgb8);
        return base::WriteFileAtomically(path, [&](std::ostream& out) {
            out << std::format("P6\n{} {}\n255\n", buffer.width, buffer.height);
            out.write(reinterpret_cast<const char*>(srgb.data()),
                      static_cast<std::streamsize>(srgb.size()));
            return out.good();
        });
    }

    // Write display-linear RGBA pixels as an RGB PPM. This is the render
    // session's PPM boundary: alpha is discarded and this writer applies the
    // one and only sRGB transfer encode.
    static bool WritePpmRgba(const std::string& path, int width, int height, const float* pixels,
                             std::string* error = nullptr) {
        if (width <= 0 || height <= 0 || pixels == nullptr) return false;
        const std::size_t pixel_count = static_cast<std::size_t>(width) * height;
        if (!std::all_of(pixels, pixels + pixel_count * 4,
                         [](float value) { return std::isfinite(value); })) {
            return false;
        }

        return base::WriteFileAtomically(
            path,
            [&](std::ostream& out) {
                out << std::format("P6\n{} {}\n255\n", width, height);
                for (std::size_t i = 0; i < pixel_count && out; ++i) {
                    const std::uint8_t rgb[3] = {EncodeSrgb8(pixels[i * 4]),
                                                 EncodeSrgb8(pixels[i * 4 + 1]),
                                                 EncodeSrgb8(pixels[i * 4 + 2])};
                    out.write(reinterpret_cast<const char*>(rgb), sizeof(rgb));
                }
                return out.good();
            },
            error);
    }

    // Explicit PFM writer (portable float map, HDR, little-endian, bottom-to-top).
    static bool WritePfm(const std::string& path, const ImageBuffer& buffer) {
        if (!buffer.HasValidShape() ||
            !std::all_of(buffer.pixels.begin(), buffer.pixels.end(),
                         [](float value) { return std::isfinite(value); })) {
            return false;
        }
        return base::WriteFileAtomically(path, [&](std::ostream& out) {
            out << std::format("PF\n{} {}\n-1.0\n", buffer.width, buffer.height);
            const std::size_t row = static_cast<std::size_t>(buffer.width) * 3;
            for (int y = buffer.height - 1; y >= 0 && out; --y) {
                out.write(reinterpret_cast<const char*>(&buffer.pixels[y * row]),
                          static_cast<std::streamsize>(row * sizeof(float)));
            }
            return out.good();
        });
    }

  private:
    static std::uint8_t EncodeSrgb8(float linear) { return *core::colour::TryEncodeSrgb8(linear); }
};

}  // namespace sirius::render
