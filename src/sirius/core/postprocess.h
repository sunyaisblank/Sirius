#pragma once

// Post-processing operators for HDR image buffers: tonemapping, bloom, and
// colour grading, all on linear float RGBA. The default curve is the explicitly
// approximate Narkowicz fit described below, not an ACES Output Transform.

#include "sirius/base/contracts.h"
#include "sirius/core/gaussian_halo.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace sirius::core {

// Tonemapping curve selector.
enum class TonemapType {
    None,      // No tonemapping (clamp only)
    Reinhard,  // Reinhard global operator
    AcesFit,   // Narkowicz scalar fit to sampled ACES 1 output
    Filmic,    // Hable/Uncharted 2 filmic curve
    Exposure   // Simple exposure + gamma
};

struct TonemapName {
    std::string_view spelling;
    TonemapType type;
};

inline constexpr std::array<TonemapName, 6> kTonemapNames{{
    {"ACESFit", TonemapType::AcesFit},
    {"Reinhard", TonemapType::Reinhard},
    {"Filmic", TonemapType::Filmic},
    {"Uncharted2", TonemapType::Filmic},
    {"None", TonemapType::None},
    {"Linear", TonemapType::None},
}};
inline constexpr std::string_view kDefaultTonemapperName = kTonemapNames.front().spelling;

// Operator-facing names terminate at this authority. Bare `ACES` deliberately
// declines: the represented scalar fit has no ACES interchange, working-space,
// chroma/gamut mapping, display-primary, white-point, or encoding semantics.
[[nodiscard]] inline std::optional<TonemapType> ParseTonemapType(std::string_view name) noexcept {
    for (const auto& entry : kTonemapNames) {
        if (name == entry.spelling) return entry.type;
    }
    return std::nullopt;
}

[[nodiscard]] inline std::string SupportedTonemapperNames() {
    std::string names;
    for (const auto& entry : kTonemapNames) {
        if (!names.empty()) names += ", ";
        names += entry.spelling;
    }
    return names;
}

// Tonemapping, bloom, and colour-grading parameters.
struct PostProcessConfig {
    // Tonemapping
    TonemapType tonemapper = TonemapType::AcesFit;
    float exposure = 1.0f;  // Exposure multiplier
    float gamma = 2.2f;     // Display gamma

    // Bloom (approximate glare). Applies to exposed radiance and conserves it.
    bool enable_bloom = false;
    float bloom_intensity = 0.3f;  // Fraction of highlight light scattered; above 1 acts as 1.
    float bloom_threshold = 0.8f;  // Exposed luminance above which light scatters.
    int bloom_radius = 8;          // Pixels at bloom_scale 1.
    float bloom_scale = 1.0f;      // Resolution factor for the radius.

    // Colour grading
    float saturation = 1.0f;
    float contrast = 1.0f;
    float gain = 1.0f;  // Highlight gain
    bool wrap_horizontal = false;
};

[[nodiscard]] inline bool IsRepresentedPostProcessConfig(const PostProcessConfig& config) noexcept {
    const bool known_tonemapper =
        config.tonemapper == TonemapType::None || config.tonemapper == TonemapType::Reinhard ||
        config.tonemapper == TonemapType::AcesFit || config.tonemapper == TonemapType::Filmic ||
        config.tonemapper == TonemapType::Exposure;
    if (!known_tonemapper || !std::isfinite(config.exposure) || config.exposure <= 0.0f ||
        config.exposure > 100.0f || !std::isfinite(config.gamma) || config.gamma <= 0.0f ||
        config.gamma > 10.0f || !std::isfinite(config.bloom_intensity) ||
        config.bloom_intensity < 0.0f || config.bloom_intensity > 5.0f ||
        !std::isfinite(config.bloom_threshold) || config.bloom_threshold < 0.0f ||
        config.bloom_threshold > 100.0f || config.bloom_radius < 0 || config.bloom_radius > 256 ||
        !std::isfinite(config.bloom_scale) || config.bloom_scale <= 0.0f ||
        config.bloom_scale > 8.0f || !std::isfinite(config.saturation) ||
        config.saturation < 0.0f || config.saturation > 4.0f || !std::isfinite(config.contrast) ||
        config.contrast < 0.0f || config.contrast > 4.0f || !std::isfinite(config.gain) ||
        config.gain < 0.0f || config.gain > 100.0f) {
        return false;
    }
    return config.enable_bloom || (config.bloom_intensity == PostProcessConfig{}.bloom_intensity &&
                                   config.bloom_threshold == PostProcessConfig{}.bloom_threshold &&
                                   config.bloom_radius == PostProcessConfig{}.bloom_radius &&
                                   config.bloom_scale == PostProcessConfig{}.bloom_scale);
}

// Scalar tonemapping curves and per-pixel dispatch.
namespace tonemap {

// Krzysztof Narkowicz's 2016 scalar rational fit to samples of the ACES 1
// RRT + Rec.709 D65 ODT after removing its 2.4 encoding power. The published
// fit has maximum scalar error 0.0138 and a baked exposure chosen so input 1
// maps near 0.8. It is applied independently per working-RGB channel and is
// therefore not an Academy ACES Output Transform or colour-management path.
// Source: https://knarkowicz.wordpress.com/2016/01/06/aces-filmic-tone-mapping-curve/
inline float AcesFit(float x) {
    SIRIUS_PRE(std::isfinite(x) && x >= 0.0f);
    // The unclipped rational first reaches one at the positive root of
    // (a-c)x^2 + (b-d)x - e = 0. Returning the clamped value above that root
    // is algebraically exact and prevents x^2 overflow for finite HDR input.
    // 0x1.cf7752p+2 is the least fp32 value above the real root
    // 7.24165738677394..., so the early clamp never precedes the real crossing.
    constexpr float kSaturationInput = 0x1.cf7752p+2f;
    if (x >= kSaturationInput) return 1.0f;
    const float a = 2.51f;
    const float b = 0.03f;
    const float c = 2.43f;
    const float d = 0.59f;
    const float e = 0.14f;
    return std::clamp((x * (a * x + b)) / (x * (c * x + d) + e), 0.0f, 1.0f);
}

// Reinhard global operator x / (1 + x).
inline float Reinhard(float x) { return x / (1.0f + x); }

// Hable filmic curve (Uncharted 2), normalised by the white point.
inline float Filmic(float x) {
    const float A = 0.15f;
    const float B = 0.50f;
    const float C = 0.10f;
    const float D = 0.20f;
    const float E = 0.02f;
    const float F = 0.30f;
    auto curve = [=](float t) {
        return ((t * (A * t + C * B) + D * E) / (t * (A * t + B) + D * F)) - E / F;
    };
    const float white_point = 11.2f;
    return curve(x) / curve(white_point);
}

// Exposure multiplier, saturating instead of overflowing.
inline float Expose(float channel, float exposure) {
    if (channel <= 0.0f) return 0.0f;
    if (channel >= std::numeric_limits<float>::max() / exposure) {
        return std::numeric_limits<float>::max();
    }
    return channel * exposure;
}

// Apply exposure then the selected tonemapping curve to an RGB triple.
inline void Apply(float& r, float& g, float& b, TonemapType type, float exposure) {
    SIRIUS_PRE(std::isfinite(r) && std::isfinite(g) && std::isfinite(b));
    SIRIUS_PRE(std::isfinite(exposure) && exposure > 0.0f && exposure <= 100.0f);
    SIRIUS_PRE(type == TonemapType::None || type == TonemapType::Reinhard ||
               type == TonemapType::AcesFit || type == TonemapType::Filmic ||
               type == TonemapType::Exposure);
    r = Expose(r, exposure);
    g = Expose(g, exposure);
    b = Expose(b, exposure);

    switch (type) {
        case TonemapType::AcesFit:
            r = AcesFit(r);
            g = AcesFit(g);
            b = AcesFit(b);
            break;
        case TonemapType::Reinhard:
            r = Reinhard(r);
            g = Reinhard(g);
            b = Reinhard(b);
            break;
        case TonemapType::Filmic:
            r = Filmic(r);
            g = Filmic(g);
            b = Filmic(b);
            break;
        case TonemapType::Exposure:
            r = std::clamp(r, 0.0f, 1.0f);
            g = std::clamp(g, 0.0f, 1.0f);
            b = std::clamp(b, 0.0f, 1.0f);
            break;
        case TonemapType::None:
            r = std::clamp(r, 0.0f, 1.0f);
            g = std::clamp(g, 0.0f, 1.0f);
            b = std::clamp(b, 0.0f, 1.0f);
            break;
        default:
            break;
    }
}

}  // namespace tonemap

// Energy-conserving Gaussian bloom over an RGBA float buffer.
class BloomFilter {
  public:
    // Scatter highlight light in an RGBA float buffer (4 floats per pixel) in place.
    static void Apply(std::vector<float>& buffer, int width, int height,
                      const PostProcessConfig& config, int worker_limit = 1) {
        SIRIUS_PRE(IsRepresentedPostProcessConfig(config));
        SIRIUS_PRE(width > 0 && height > 0);
        SIRIUS_PRE(buffer.size() ==
                   static_cast<std::size_t>(width) * static_cast<std::size_t>(height) * 4u);
        if (!config.enable_bloom || config.bloom_intensity <= 0.0f) {
            return;
        }

        // Preserve the per-axis variance of the former radius-r box.
        const double r = config.bloom_radius;
        const double scale = config.bloom_scale;
        AddGaussianHalo(
            buffer.data(), width, height, std::min(r * (r + 1) / 3 * scale * scale, 256.0 * 257),
            std::min(config.bloom_intensity, 1.0f),
            [&](const float* p) -> std::array<float, 3> {
                const float luminance = .2126f * p[0] + .7152f * p[1] + .0722f * p[2];
                if (luminance <= config.bloom_threshold) return {};
                const float factor = (luminance - config.bloom_threshold) / luminance;
                return {p[0] * factor, p[1] * factor, p[2] * factor};
            },
            worker_limit, config.wrap_horizontal, true);
    }
};

// Gain/contrast/saturation colour grading on an RGB triple.
class ColourGrading {
  public:
    // Grade an RGB triple (linear, 0-1) in place, clamped to [0, 1].
    static void Apply(float& r, float& g, float& b, const PostProcessConfig& config) {
        SIRIUS_PRE(IsRepresentedPostProcessConfig(config));
        SIRIUS_PRE(std::isfinite(r) && std::isfinite(g) && std::isfinite(b));
        // Gain (highlights)
        r *= config.gain;
        g *= config.gain;
        b *= config.gain;

        // Contrast (pivot at 0.5)
        r = (r - 0.5f) * config.contrast + 0.5f;
        g = (g - 0.5f) * config.contrast + 0.5f;
        b = (b - 0.5f) * config.contrast + 0.5f;

        // Saturation
        float lum = 0.2126f * r + 0.7152f * g + 0.0722f * b;
        r = lum + (r - lum) * config.saturation;
        g = lum + (g - lum) * config.saturation;
        b = lum + (b - lum) * config.saturation;

        // Clamp
        r = std::clamp(r, 0.0f, 1.0f);
        g = std::clamp(g, 0.0f, 1.0f);
        b = std::clamp(b, 0.0f, 1.0f);
    }
};

// Full post-processing pipeline: exposure, bloom, then per-pixel tonemap, grade, gamma.
class PostProcessor {
  public:
    // Run the pipeline over an RGBA HDR-linear buffer in place.
    static void Process(std::vector<float>& buffer, int width, int height,
                        const PostProcessConfig& config, int worker_limit = 1) {
        SIRIUS_PRE(IsRepresentedPostProcessConfig(config));
        SIRIUS_PRE(width > 0 && height > 0);
        SIRIUS_PRE(buffer.size() ==
                   static_cast<std::size_t>(width) * static_cast<std::size_t>(height) * 4u);
        // 1. Exposure first, so the bloom threshold sees what the sensor would.
        display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            for (int pixel = first * width; pixel < end * width; ++pixel)
                for (int c = 0; c < 3; ++c) {
                    float& value = buffer[4 * pixel + c];
                    value = tonemap::Expose(value, config.exposure);
                }
        });

        // 2. Bloom (operates on exposed HDR values)
        BloomFilter::Apply(buffer, width, height, config, worker_limit);

        // 3. Tonemapping and colour grading per pixel
        display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            for (int y = first; y < end; ++y) {
                for (int x = 0; x < width; ++x) {
                    int idx = (y * width + x) * 4;

                    float r = buffer[idx];
                    float g = buffer[idx + 1];
                    float b = buffer[idx + 2];

                    // Tonemapping
                    tonemap::Apply(r, g, b, config.tonemapper, 1.0f);

                    // Colour grading
                    ColourGrading::Apply(r, g, b, config);

                    // The session leaves transfer encoding to the viewer or writer.
                    if (config.gamma != 1) {
                        r = std::pow(r, 1.0f / config.gamma);
                        g = std::pow(g, 1.0f / config.gamma);
                        b = std::pow(b, 1.0f / config.gamma);
                    }
                    buffer[idx] = r;
                    buffer[idx + 1] = g;
                    buffer[idx + 2] = b;
                }
            }
        });
    }
};

}  // namespace sirius::core
