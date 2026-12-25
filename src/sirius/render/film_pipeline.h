#pragma once

// Bounded film-inspired display-finishing pipeline (CPU). Ported from RDFL001A.h.
//
// Stages, in order: halation -> colour grade -> vignette -> bloom -> grain.
// Grain is last so that no filter blurs it. Halo radii are pixels at 1080 lines.
// Each stage operates on an RGBA float framebuffer in place. FilmConfig now
// comes from film_config.h; the legacy header also pulled in the OptiX launch
// header solely so test code could reach FilmParamsGPU, and that include is
// dropped here (OptiX is retired; the GPU film path returns via the Vulkan
// backend seam later).
//
// The represented operators are procedural display effects, not a calibrated
// stock, development, scanner, projector, or film-gate model.

#include "sirius/base/contracts.h"
#include "sirius/core/gaussian_halo.h"
#include "sirius/render/film_config.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace sirius::render {

// Applies the explicitly represented film-inspired display finish to RGBA.
class FilmPipeline {
  public:
    explicit FilmPipeline(const FilmConfig& config = FilmConfig::Interstellar()) : config_(config) {
        SIRIUS_PRE(IsRepresentedFilmConfig(config));
    }

    // Apply the full pipeline. frame_index seeds temporal effects (grain).
    void Apply(float* pixels, int width, int height, std::uint32_t frame_index,
               int worker_limit = 1, bool wrap_horizontal = false) {
        RequireFrame(pixels, width, height);

        const double scale = height / 1080.0;

        if (config_.halation_enabled) {
            ApplyHalation(pixels, width, height, worker_limit, wrap_horizontal, scale);
        }

        ApplyColorGrade(pixels, width, height, worker_limit);

        if (config_.vignette_enabled) {
            ApplyVignette(pixels, width, height, worker_limit);
        }

        if (config_.bloom_enabled) {
            ApplyBloom(pixels, width, height, worker_limit, wrap_horizontal, scale);
        }

        if (config_.grain_enabled) {
            ApplyGrain(pixels, width, height, frame_index, worker_limit);
        }

        // Every film stage is display-referred. Additive halation and bloom
        // may exceed the unit interval, so close the public contract after the
        // final stage instead of relying on a downstream, unconfigured tone
        // map. A non-finite result remains untouched for the session's
        // fail-closed diagnostic.
        ClampDisplayLinear(pixels, width, height, worker_limit);
    }

    // Film grain: signal-dependent noise, sigma^2 proportional to luminance.
    // Each value is a hash of (frame, pixel, channel): no stream to repeat,
    // and the same frame is the same whatever the worker count.
    void ApplyGrain(float* pixels, int width, int height, std::uint32_t frame_seed,
                    int worker_limit = 1) {
        RequireFrame(pixels, width, height);

        core::display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            for (int y = first; y < end; ++y) {
                for (int x = 0; x < width; ++x) {
                    int idx = (y * width + x) * 4;

                    float r = pixels[idx + 0];
                    float g = pixels[idx + 1];
                    float b = pixels[idx + 2];

                    float L = 0.299f * r + 0.587f * g + 0.114f * b;
                    float sigma = config_.grain_intensity * std::sqrt(std::max(L, 0.0f));

                    const std::uint64_t key = (static_cast<std::uint64_t>(frame_seed) << 32) +
                                              3u * static_cast<std::uint64_t>(y * width + x);
                    float nr = GaussianNoise(key) * sigma;
                    float ng = GaussianNoise(key + 1) * sigma;
                    float nb = GaussianNoise(key + 2) * sigma;

                    float corr = config_.grain_uniformity;
                    float common = (nr + ng + nb) / 3.0f;
                    nr = nr * (1.0f - corr) + common * corr;
                    ng = ng * (1.0f - corr) + common * corr;
                    nb = nb * (1.0f - corr) + common * corr;

                    pixels[idx + 0] = std::max(r + nr, 0.0f);
                    pixels[idx + 1] = std::max(g + ng, 0.0f);
                    pixels[idx + 2] = std::max(b + nb, 0.0f);
                }
            }
        });
    }

    // Halation: light scatter from the film base, red-biased highlight bloom.
    // Art: it adds red light and is not energy conserving.
    void ApplyHalation(float* pixels, int width, int height, int worker_limit = 1,
                       bool wrap_horizontal = false, double scale = 1) {
        RequireFrame(pixels, width, height);
        const double r = config_.halation_radius;
        core::AddGaussianHalo(
            pixels, width, height, std::min(r * (r + 1) / 3 * scale * scale, 256.0 * 257),
            config_.halation_strength,
            [&](const float* p) -> std::array<float, 3> {
                const float luminance = .299f * p[0] + .587f * p[1] + .114f * p[2];
                if (luminance <= config_.halation_threshold) return {};
                const float excess = luminance - config_.halation_threshold;
                return {excess * config_.halation_color_r, excess * config_.halation_color_g,
                        excess * config_.halation_color_b};
            },
            worker_limit, wrap_horizontal);
    }

    // Colour grade: exposure, saturation, filmic S-curve, contrast.
    void ApplyColorGrade(float* pixels, int width, int height, int worker_limit = 1) {
        RequireFrame(pixels, width, height);
        float exposure_mult = std::pow(2.0f, config_.exposure);

        core::display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            for (int y = first; y < end; ++y) {
                for (int x = 0; x < width; ++x) {
                    int idx = (y * width + x) * 4;

                    float r = pixels[idx + 0];
                    float g = pixels[idx + 1];
                    float b = pixels[idx + 2];

                    r *= exposure_mult;
                    g *= exposure_mult;
                    b *= exposure_mult;

                    float L = 0.299f * r + 0.587f * g + 0.114f * b;
                    r = L + (r - L) * config_.saturation;
                    g = L + (g - L) * config_.saturation;
                    b = L + (b - L) * config_.saturation;

                    r = FilmicCurve(r);
                    g = FilmicCurve(g);
                    b = FilmicCurve(b);

                    r = ContrastCurve(r) + config_.shadow_lift;
                    g = ContrastCurve(g) + config_.shadow_lift;
                    b = ContrastCurve(b) + config_.shadow_lift;

                    pixels[idx + 0] = std::clamp(r, 0.0f, 1.0f);
                    pixels[idx + 1] = std::clamp(g, 0.0f, 1.0f);
                    pixels[idx + 2] = std::clamp(b, 0.0f, 1.0f);
                }
            }
        });
    }

    // Vignette: corner darkening via a smoothstep falloff.
    void ApplyVignette(float* pixels, int width, int height, int worker_limit = 1) {
        RequireFrame(pixels, width, height);
        float cx = width * 0.5f;
        float cy = height * 0.5f;

        core::display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            for (int y = first; y < end; ++y) {
                for (int x = 0; x < width; ++x) {
                    int idx = (y * width + x) * 4;

                    float dx = (x - cx) / cx;
                    float dy = (y - cy) / cy;
                    float dist = std::sqrt(dx * dx + dy * dy);

                    float v =
                        1.0f - config_.vignette_strength *
                                   Smoothstep(config_.vignette_radius - config_.vignette_softness,
                                              config_.vignette_radius + config_.vignette_softness,
                                              dist);

                    pixels[idx + 0] *= v;
                    pixels[idx + 1] *= v;
                    pixels[idx + 2] *= v;
                }
            }
        });
    }

    // Bloom: light from bright areas redistributed by a Gaussian; energy conserving.
    void ApplyBloom(float* pixels, int width, int height, int worker_limit = 1,
                    bool wrap_horizontal = false, double scale = 1) {
        RequireFrame(pixels, width, height);
        // Match the combined variance of three former box passes.
        const double r = config_.bloom_radius;
        core::AddGaussianHalo(
            pixels, width, height, std::min(r * (r + 1) * scale * scale, 256.0 * 257),
            std::min(config_.bloom_intensity, 1.0f),
            [&](const float* p) -> std::array<float, 3> {
                // At most the whole pixel can scatter.
                const float excess =
                    std::min(std::max({p[0], p[1], p[2]}) - config_.bloom_threshold, 1.0f);
                if (excess <= 0) return {};
                return {p[0] * excess, p[1] * excess, p[2] * excess};
            },
            worker_limit, wrap_horizontal, true);
    }

    const FilmConfig& Config() const { return config_; }
    void SetConfig(const FilmConfig& config) {
        SIRIUS_PRE(IsRepresentedFilmConfig(config));
        config_ = config;
    }

  private:
    static void ClampDisplayLinear(float* pixels, int width, int height, int worker_limit = 1) {
        core::display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            for (int pixel = first * width; pixel < width * end; ++pixel) {
                const int index = pixel * 4;
                for (int channel = 0; channel < 3; ++channel) {
                    float& value = pixels[index + channel];
                    if (std::isfinite(value)) value = std::clamp(value, 0.0f, 1.0f);
                }
            }
        });
    }

    static void RequireFrame(const float* pixels, int width, int height) {
        SIRIUS_PRE(pixels != nullptr);
        SIRIUS_PRE(width > 0 && width <= 8192 && height > 0 && height <= 8192);
    }

    // Gaussian sample (Box-Muller) from a SplitMix64 hash of the counter.
    static float GaussianNoise(std::uint64_t counter) {
        std::uint64_t z = counter + 0x9E3779B97F4A7C15ull;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        z ^= z >> 31;
        // Two 24-bit uniforms, exact in fp32; u1 is in (0, 1].
        const float u1 = static_cast<float>((z >> 40) + 1) / 16777216.0f;
        const float u2 = static_cast<float>((z >> 8) & 0xFFFFFF) / 16777216.0f;
        return std::sqrt(-2.0f * std::log(u1)) * std::cos(6.2831853f * u2);
    }

    // Filmic S-curve with toe and shoulder about the midtone point.
    float FilmicCurve(float x) const {
        if (x <= 0.0f) return 0.0f;
        if (x >= 1.0f) return 1.0f;

        float toe = config_.toe_strength;
        float shoulder = config_.shoulder_strength;
        float mid = config_.midtone_point;

        if (x < mid) {
            float t = x / mid;
            return mid * std::pow(t, 1.0f + toe);
        } else {
            float t = (x - mid) / (1.0f - mid);
            t = std::clamp(t, 0.0f, 1.0f);
            float y = 1.0f - std::pow(1.0f - t, 1.0f + shoulder);
            return mid + (1.0f - mid) * y;
        }
    }

    // Contrast about the 0.5 pivot.
    float ContrastCurve(float x) const {
        float mid = 0.5f;
        return mid + (x - mid) * config_.contrast;
    }

    // Smoothstep interpolation.
    float Smoothstep(float edge0, float edge1, float x) const {
        float t = std::clamp((x - edge0) / (edge1 - edge0), 0.0f, 1.0f);
        return t * t * (3.0f - 2.0f * t);
    }

    FilmConfig config_;
};

}  // namespace sirius::render
