#pragma once

// Bounded film-inspired display-finishing pipeline (CPU). Ported from RDFL001A.h.
//
// Stages, in order: grain -> halation -> colour grade -> vignette -> bloom.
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

        if (config_.grain_enabled) {
            ApplyGrain(pixels, width, height, frame_index, worker_limit);
        }

        if (config_.halation_enabled) {
            ApplyHalation(pixels, width, height, worker_limit, wrap_horizontal);
        }

        ApplyColorGrade(pixels, width, height, worker_limit);

        if (config_.vignette_enabled) {
            ApplyVignette(pixels, width, height, worker_limit);
        }

        if (config_.bloom_enabled) {
            ApplyBloom(pixels, width, height, worker_limit, wrap_horizontal);
        }

        // Every film stage is display-referred. Additive halation and bloom
        // may exceed the unit interval, so close the public contract after the
        // final stage instead of relying on a downstream, unconfigured tone
        // map. A non-finite result remains untouched for the session's
        // fail-closed diagnostic.
        ClampDisplayLinear(pixels, width, height, worker_limit);
    }

    // Film grain: signal-dependent noise, sigma^2 proportional to luminance.
    void ApplyGrain(float* pixels, int width, int height, std::uint32_t frame_seed,
                    int worker_limit = 1) {
        RequireFrame(pixels, width, height);

        core::display_detail::ForRows(width, height, worker_limit, [&](int first, int end) {
            std::uint32_t seed = GrainSeed(frame_seed, first * width);
            for (int y = first; y < end; ++y) {
                for (int x = 0; x < width; ++x) {
                    int idx = (y * width + x) * 4;

                    float r = pixels[idx + 0];
                    float g = pixels[idx + 1];
                    float b = pixels[idx + 2];

                    float L = 0.299f * r + 0.587f * g + 0.114f * b;
                    float sigma = config_.grain_intensity * std::sqrt(std::max(L, 0.01f));

                    seed = seed * 1664525u + 1013904223u;
                    float nr = GaussianNoise(seed) * sigma;
                    seed = seed * 1664525u + 1013904223u;
                    float ng = GaussianNoise(seed) * sigma;
                    seed = seed * 1664525u + 1013904223u;
                    float nb = GaussianNoise(seed) * sigma;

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
    void ApplyHalation(float* pixels, int width, int height, int worker_limit = 1,
                       bool wrap_horizontal = false) {
        RequireFrame(pixels, width, height);
        const double r = config_.halation_radius;
        core::AddGaussianHalo(
            pixels, width, height, r * (r + 1) / 3, config_.halation_strength,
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

                    r = ContrastCurve(r);
                    g = ContrastCurve(g);
                    b = ContrastCurve(b);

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

    // Bloom: soft glow extracted from bright areas, Gaussian blurred.
    void ApplyBloom(float* pixels, int width, int height, int worker_limit = 1,
                    bool wrap_horizontal = false) {
        RequireFrame(pixels, width, height);
        // Match the combined variance of three former box passes.
        const double r = config_.bloom_radius;
        core::AddGaussianHalo(
            pixels, width, height, r * (r + 1), config_.bloom_intensity,
            [&](const float* p) -> std::array<float, 3> {
                const float excess = std::max({p[0], p[1], p[2]}) - config_.bloom_threshold;
                if (excess <= 0) return {};
                return {p[0] * excess, p[1] * excess, p[2] * excess};
            },
            worker_limit, wrap_horizontal);
    }

    const FilmConfig& Config() const { return config_; }
    void SetConfig(const FilmConfig& config) {
        SIRIUS_PRE(IsRepresentedFilmConfig(config));
        config_ = config;
    }

  private:
    // Skip exactly three LCG draws per preceding pixel. Squaring the
    // affine recurrence modulo 2^32 gives each strip the serial grain seed.
    static std::uint32_t GrainSeed(std::uint32_t frame_seed, std::uint32_t first_pixel) {
        std::uint32_t multiplier = 1664525u;
        std::uint32_t increment = 1013904223u;
        std::uint32_t seed = frame_seed * multiplier + increment;
        for (auto draws = 3u * first_pixel; draws; draws >>= 1) {
            if (draws & 1u) seed = seed * multiplier + increment;
            increment *= multiplier + 1u;
            multiplier *= multiplier;
        }
        return seed;
    }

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

    // Gaussian sample from a uniform seed (Box-Muller); u1 floored off 0 and 1.
    float GaussianNoise(std::uint32_t seed) const {
        float u1 = (seed & 0xFFFF) / 65536.0f + 1e-6f;
        u1 = std::clamp(u1, 1e-6f, 1.0f - 1e-6f);
        float u2 = ((seed >> 16) & 0xFFFF) / 65535.0f;
        return std::sqrt(-2.0f * std::log(u1)) * std::cos(6.28318f * u2);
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
