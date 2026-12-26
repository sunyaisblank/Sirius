#pragma once

// Filtered lookup in an equirectangular sky image, shared by the CPU session
// and both Vulkan routes. Everything here works in linear light.

#include "sirius/base/contracts.h"
#include "sirius/core/camera_sampling.h"
#include "sirius/core/sky_orientation.h"
#include "sirius/core/srgb_transfer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numbers>
#include <optional>
#include <utility>
#include <vector>

namespace sirius::render::detail {

using SkyVector = std::array<double, 3>;
using SkyColour = std::array<double, 3>;

inline double Dot(const SkyVector& a, const SkyVector& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline SkyVector Cross(const SkyVector& a, const SkyVector& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

inline SkyVector Combine(double s, const SkyVector& a, double t, const SkyVector& b) {
    return {s * a[0] + t * b[0], s * a[1] + t * b[1], s * a[2] + t * b[2]};
}

inline std::optional<SkyVector> UnitSkyVector(const SkyVector& v) {
    const double length = std::hypot(v[0], v[1], v[2]);
    if (!(length > 0) || !std::isfinite(length)) return std::nullopt;
    return SkyVector{v[0] / length, v[1] / length, v[2] / length};
}

// Where one camera sample meets the sky.
struct SkyArrival {
    SkyVector direction{};       // Unit vector.
    double frequency_ratio = 1;  // Camera frequency over source frequency.
    bool opposite = false;       // The far end of a two-sheet wormhole.
};

// The patch of sky seen by one sample cell, as full angular widths in radians.
// Zero widths ask for an unfiltered lookup.
struct SkyFootprint {
    double major = 0, minor = 0;
    SkyVector axis{};  // Unit tangent along the major width.
};

// The cell maps to the parallelogram with edges p and q. A uniform
// parallelogram has covariance (pp^T + qq^T) / 12, and a box of width w has
// variance w^2 / 12, so the singular values of [p q] are the matching widths.
inline SkyFootprint MeasureSkyFootprint(const SkyVector& p, const SkyVector& q) {
    const double half = (Dot(p, p) - Dot(q, q)) / 2, pq = Dot(p, q);
    const double square = (Dot(p, p) + Dot(q, q)) / 2 + std::hypot(half, pq);
    if (!(square > 0) || !std::isfinite(square)) return {};
    const double angle = std::atan2(pq, half) / 2;
    const auto axis = UnitSkyVector(Combine(std::cos(angle), p, std::sin(angle), q));
    if (!axis) return {};
    const auto area = Cross(p, q);
    return {std::sqrt(square), std::sqrt(Dot(area, area) / square), *axis};
}

// Saved orbit records have 64 bits left for the footprint. Widths are
// logarithmic to nine parts per million, the axis angle to 2e-6 rad. Fresh
// samples pass through the same rounding, so a replay matches them exactly.
struct PackedSkyFootprint {
    static constexpr std::uint64_t kSteps = (1u << 21) - 1;
    static constexpr double kLowest = -24, kHighest = 2;  // Powers of two, in radians.

    static std::uint64_t Pack(const SkyVector& direction, const SkyFootprint& footprint,
                              bool opposite) {
        const auto width = [](double value) -> std::uint64_t {
            if (!(value > std::exp2(kLowest))) return 0;
            const double t = (std::log2(value) - kLowest) / (kHighest - kLowest);
            return 1 + static_cast<std::uint64_t>(
                           std::llround(std::min(t, 1.) * static_cast<double>(kSteps - 1)));
        };
        const auto [a, b] = Basis(direction);
        double turn = std::atan2(Dot(footprint.axis, b), Dot(footprint.axis, a)) / std::numbers::pi;
        turn -= std::floor(turn);  // An axis has no sign.
        const auto angle =
            static_cast<std::uint64_t>(std::llround(turn * static_cast<double>(kSteps)));
        return width(footprint.major) | width(footprint.minor) << 21 | angle << 42 |
               static_cast<std::uint64_t>(opposite) << 63;
    }

    static bool Opposite(std::uint64_t bits) { return (bits >> 63) != 0; }

    static SkyFootprint Unpack(const SkyVector& direction, std::uint64_t bits) {
        const auto width = [](std::uint64_t code) {
            if (code == 0) return 0.;
            const double t = static_cast<double>(code - 1) / static_cast<double>(kSteps - 1);
            return std::exp2(kLowest + t * (kHighest - kLowest));
        };
        const auto [a, b] = Basis(direction);
        const double angle = static_cast<double>((bits >> 42) & kSteps) /
                             static_cast<double>(kSteps) * std::numbers::pi;
        return {width(bits & kSteps), width((bits >> 21) & kSteps),
                Combine(std::cos(angle), a, std::sin(angle), b)};
    }

  private:
    // Any fixed tangent basis serves; seed it with the axis furthest from the ray.
    static std::pair<SkyVector, SkyVector> Basis(const SkyVector& d) {
        SkyVector seed{};
        const bool x = std::abs(d[0]) <= std::abs(d[1]) && std::abs(d[0]) <= std::abs(d[2]);
        seed[x ? 0 : std::abs(d[1]) <= std::abs(d[2]) ? 1 : 2] = 1;
        const auto a = UnitSkyVector(Cross(d, seed)).value_or(SkyVector{1, 0, 0});
        return {a, Cross(d, a)};
    }
};

// Change in sky direction across one sample cell, from probe rays half a cell
// to either side. A side is missing when its ray is captured or reaches the
// other sheet; then the remaining half stands for the whole cell.
inline SkyVector ProbedSkyEdge(const SkyVector& centre, const std::optional<SkyVector>& before,
                               const std::optional<SkyVector>& after) {
    if (before && after) return Combine(1, *after, -1, *before);
    if (after) return Combine(2, *after, -2, centre);
    if (before) return Combine(2, centre, -2, *before);
    return {};
}

// With four or more samples a pixel's own rays already sample the change in sky
// direction, so the footprint costs no extra rays. The cell is a square of area
// 1 / N pixels, which is exact for the square grids and the mean cell otherwise.
class SkyStencil {
  public:
    static constexpr int kMinimumSamples = 4;

    // Samples of a finite aperture differ in pupil as well as film position, so
    // their differences would mix lens blur into the footprint.
    SkyStencil(int samples, bool shared_pupil)
        : cell_(1 / std::sqrt(static_cast<double>(samples))) {
        core::ForEachPixelSample(samples, [&](float u, float v) { film_.push_back({u, v}); });
        if (samples < kMinimumSamples || !shared_pupil) return;
        count_ = std::min<std::size_t>(kNeighbours, film_.size() - 1);
        std::vector<std::pair<double, std::uint16_t>> others(film_.size());
        for (const auto& centre : film_) {
            for (std::size_t j = 0; j < film_.size(); ++j) {
                const double du = film_[j][0] - centre[0], dv = film_[j][1] - centre[1];
                others[j] = {du * du + dv * dv, static_cast<std::uint16_t>(j)};
            }
            // The sample itself sorts first, at distance zero.
            const auto end = others.begin() + static_cast<std::ptrdiff_t>(count_ + 1);
            std::partial_sort(others.begin(), end, others.end());
            auto& row = neighbours_.emplace_back();
            for (std::size_t k = 0; k < count_; ++k) row[k] = others[k + 1].second;
        }
    }

    // Footprint of sample `index`. `probe(du, dv)` returns the direction of an
    // extra ray offset on the film, in pixels, at the same pupil point.
    template <class Find, class Probe>
    SkyFootprint Footprint(std::size_t index, const SkyVector& direction, Find&& find,
                           Probe&& probe) const {
        if (const auto edges = Edges(index, find))
            return MeasureSkyFootprint((*edges)[0], (*edges)[1]);
        const double half = cell_ / 2;
        const auto p = ProbedSkyEdge(direction, probe(-half, 0.), probe(half, 0.));
        const auto q = ProbedSkyEdge(direction, probe(0., -half), probe(0., half));
        return MeasureSkyFootprint(p, q);
    }

    // Offsets of those rays, for a caller that traces them in a batch.
    std::array<std::array<double, 2>, 4> ProbeOffsets() const {
        const double half = cell_ / 2;
        return {{{-half, 0}, {half, 0}, {0, -half}, {0, half}}};
    }
    bool NeedsProbes() const { return neighbours_.empty(); }

    // `find(j)` returns the direction of sample j, or null if it does not reach
    // the same sky. Solve for the edges from the two nearest usable neighbours
    // that are at least 30 degrees from parallel on the film.
    template <class Find>
    std::optional<std::array<SkyVector, 2>> Edges(std::size_t index, Find&& find) const {
        if (neighbours_.empty()) return std::nullopt;
        const SkyVector* centre = find(index);
        if (!centre) return std::nullopt;
        std::optional<std::array<double, 2>> first;
        SkyVector first_change{};
        for (std::size_t k = 0; k < count_; ++k) {
            const auto j = neighbours_[index][k];
            const SkyVector* other = find(j);
            if (!other) continue;
            const std::array<double, 2> step{film_[j][0] - film_[index][0],
                                             film_[j][1] - film_[index][1]};
            const auto change = Combine(1, *other, -1, *centre);
            if (!first) {
                first = step;
                first_change = change;
                continue;
            }
            const auto& [u, v] = *first;
            const double determinant = u * step[1] - v * step[0];
            if (std::abs(determinant) < .5 * std::hypot(u, v) * std::hypot(step[0], step[1]))
                continue;
            const double scale = cell_ / determinant;
            return std::array{Combine(scale * step[1], first_change, -scale * v, change),
                              Combine(-scale * step[0], first_change, scale * u, change)};
        }
        return std::nullopt;
    }

  private:
    static constexpr std::size_t kNeighbours = 8;
    double cell_;
    std::size_t count_ = 0;
    std::vector<std::array<double, 2>> film_;
    std::vector<std::array<std::uint16_t, kNeighbours>> neighbours_;
};

// Shift a sky colour by g = camera frequency / source frequency. Approximation:
// three channels cannot carry a spectrum, so read the colour as a blackbody seen
// at the dominant wavelengths of the sRGB primaries. A blackbody at T then
// appears as one at g T, which includes the g^3 change in spectral radiance.
// White is 6504 K. The temperature comes from blue over red in the Wien limit,
// held to 1000..40000 K. No correction is made at g = 1.
inline SkyColour ShiftSkyColour(SkyColour colour, double g) {
    if (g == 1) return colour;
    constexpr double kSecondRadiation = 1.438776877e-2;  // m K.
    constexpr std::array kPrimaries{611.4e-9, 549.1e-9, 464.2e-9};
    constexpr double kWhite = 1 / 6504., kHottest = 1 / 40000., kCoolest = 1 / 1000.;
    const double red = colour[0], blue = colour[2];
    double inverse = kWhite;
    if (red > 0 && blue > 0)
        inverse -= std::log(blue / red) /
                   (kSecondRadiation / kPrimaries[2] - kSecondRadiation / kPrimaries[0]);
    else if (blue > 0)
        inverse = kHottest;
    else if (red > 0)
        inverse = kCoolest;
    inverse = std::clamp(inverse, kHottest, kCoolest);
    for (std::size_t c = 0; c < 3; ++c) {
        const double x = kSecondRadiation / kPrimaries[c] * inverse;
        colour[c] *= std::expm1(x) / std::expm1(x / g);
    }
    return colour;
}

// Immutable sky image with an area-weighted pyramid.
//
// Orientation: the sphere is seen from inside with +Z at the top row. Longitude
// phi, from +X towards +Y, grows to the left as it does for an observer looking
// outwards, so u = 1 - phi / 2 pi. The image centre lies towards -X. For the
// bundled panorama phi = l + 180 degrees and latitude is b, in Galactic coordinates.
class SkyImage {
  public:
    // Bytes are RGBA in sRGB. Floats are RGB in linear light and nonnegative.
    SkyImage(std::shared_ptr<const unsigned char[]> srgb, int width, int height)
        : bytes_(std::move(srgb)) {
        for (std::size_t i = 0; i < linear_.size(); ++i)
            linear_[i] =
                static_cast<float>(core::colour::DecodeSrgbChannel(static_cast<double>(i) / 255));
        Build(width, height);
    }
    SkyImage(std::shared_ptr<const float[]> linear, int width, int height)
        : floats_(std::move(linear)) {
        Build(width, height);
    }

    int Width() const { return levels_.front().width; }
    int Height() const { return levels_.front().height; }

    // Mean over the footprint: a row of round lookups along the major width,
    // each from the pyramid level that matches the minor width.
    SkyColour Filter(const SkyVector& direction, const SkyFootprint& footprint) const {
        const double texel = levels_.front().texel;
        const double major = std::min(footprint.major, std::numbers::pi);
        const double minor = std::min(footprint.minor, major);
        const double spacing = std::max({minor, major / kLookups, texel});
        const double level = std::log2(spacing / texel);
        if (!(major > spacing)) return Round(direction, level, major);
        const double half = major / (2 * spacing);
        const int reach = static_cast<int>(std::ceil(half - .5));
        SkyColour sum{};
        for (int i = -reach; i <= reach; ++i) {
            const double weight = std::min(i + .5, half) - std::max(i - .5, -half);
            if (!(weight > 0)) continue;
            const double angle = i * spacing;
            const auto value =
                Round(Combine(std::cos(angle), direction, std::sin(angle), footprint.axis), level,
                      spacing);
            sum = Combine(1, sum, weight / (2 * half), value);
        }
        return sum;
    }

  private:
    static constexpr double kLookups = 16;

    struct Level {
        Level(int columns, int rows)
            : width(columns), height(rows), texel(std::numbers::pi / rows) {
            sine.reserve(static_cast<std::size_t>(rows));
            for (int y = 0; y < rows; ++y) sine.push_back(std::sin((y + .5) * texel));
        }
        int width, height;
        double texel;              // Angular height of a row.
        std::vector<double> sine;  // Sine of the colatitude at each row centre.
        std::vector<float> rgb;    // Empty for the source image.
    };

    std::array<float, 3> Texel(std::size_t level, int x, int y) const {
        const auto& from = levels_[level];
        const auto index = static_cast<std::size_t>(y) * from.width + x;
        if (level == 0 && bytes_) {
            const auto* texel = bytes_.get() + 4 * index;
            return {linear_[texel[0]], linear_[texel[1]], linear_[texel[2]]};
        }
        const auto* texel = (level == 0 ? floats_.get() : from.rgb.data()) + 3 * index;
        return {texel[0], texel[1], texel[2]};
    }

    // Halve until one row is left. Rows are weighted by their solid angle.
    void Build(int width, int height) {
        SIRIUS_PRE(width >= 1 && height >= 1);
        levels_.emplace_back(width, height);
        while (levels_.back().height > 1) {
            const auto source = levels_.size() - 1;
            const int columns = levels_[source].width, rows = levels_[source].height;
            Level next(std::max(1, columns / 2), rows / 2);
            next.rgb.resize(static_cast<std::size_t>(next.width) * next.height * 3);
            std::vector<double> sum(static_cast<std::size_t>(next.width) * 3);
            for (int y = 0; y < next.height; ++y) {
                std::ranges::fill(sum, 0.);
                const double top = static_cast<double>(y) * rows / next.height;
                const double bottom = static_cast<double>(y + 1) * rows / next.height;
                double total = 0;
                for (int j = static_cast<int>(top); j < bottom; ++j) {
                    const double solid =
                        std::cos(std::max<double>(top, j) * levels_[source].texel) -
                        std::cos(std::min<double>(bottom, j + 1) * levels_[source].texel);
                    total += solid;
                    for (int x = 0; x < next.width; ++x) {
                        const double left = static_cast<double>(x) * columns / next.width;
                        const double right = static_cast<double>(x + 1) * columns / next.width;
                        for (int i = static_cast<int>(left); i < right; ++i) {
                            const double weight = solid * (std::min<double>(right, i + 1) -
                                                           std::max<double>(left, i));
                            const auto value = Texel(source, i, j);
                            for (std::size_t c = 0; c < 3; ++c)
                                sum[3 * static_cast<std::size_t>(x) + c] += weight * value[c];
                        }
                    }
                }
                total *= static_cast<double>(columns) / next.width;
                auto* out = next.rgb.data() + static_cast<std::size_t>(y) * sum.size();
                for (std::size_t i = 0; i < sum.size(); ++i)
                    out[i] = static_cast<float>(sum[i] / total);
            }
            levels_.push_back(std::move(next));
        }
    }

    // A round patch: bilinear within a level, linear between levels. Below
    // the first texel only the width in longitude still matters, at the poles.
    SkyColour Round(const SkyVector& d, double level, double width) const {
        const double transverse = std::hypot(d[0], d[1]);
        const double phi = transverse > 0 ? std::atan2(d[1], d[0]) : 0;
        const double u = 1 - phi / (2 * std::numbers::pi);
        const double v = std::atan2(transverse, d[2]) / std::numbers::pi;
        const auto lower =
            std::min(static_cast<std::size_t>(std::max(level, 0.)), levels_.size() - 1);
        const auto sample = [&](std::size_t at) {
            const double texel = levels_[at].texel;
            return Bilinear(at, u, v, level > 0 ? texel : std::min(width, texel));
        };
        const double fraction =
            lower + 1 < levels_.size() ? std::max(level, 0.) - static_cast<double>(lower) : 0;
        const auto fine = sample(lower);
        if (fraction == 0) return fine;
        return Combine(1 - fraction, fine, fraction, sample(lower + 1));
    }

    SkyColour Bilinear(std::size_t level, double u, double v, double width) const {
        const double y = v * levels_[level].height - .5;  // Texels are centred at one half.
        const double row = std::floor(y);
        return Combine(1 - (y - row), Row(level, static_cast<int>(row), u, width), y - row,
                       Row(level, static_cast<int>(row) + 1, u, width));
    }

    // Average one row over `width` radians of arc, and at least one texel. One
    // texel gives ordinary linear interpolation. Near a pole the same arc spans
    // many texels, so the lookup stays round. Longitude wraps, and a row past a
    // pole is the same row half a turn away.
    SkyColour Row(std::size_t level, int y, double u, double width) const {
        const auto& from = levels_[level];
        double x = u * from.width;
        if (y < 0 || y >= from.height) {
            y = y < 0 ? -1 - y : 2 * from.height - 1 - y;
            x += .5 * from.width;
        }
        const double span = std::clamp(
            width * from.width / (2 * std::numbers::pi * from.sine[static_cast<std::size_t>(y)]),
            1., static_cast<double>(from.width));
        const double begin = x - span / 2, end = begin + span;
        SkyColour sum{};
        for (auto i = static_cast<std::int64_t>(std::floor(begin)); static_cast<double>(i) < end;
             ++i) {
            const double at = static_cast<double>(i);
            const double weight = std::min(at + 1, end) - std::max(at, begin);
            const auto column = static_cast<int>(((i % from.width) + from.width) % from.width);
            const auto value = Texel(level, column, y);
            for (std::size_t c = 0; c < 3; ++c) sum[c] += weight * value[c];
        }
        for (auto& channel : sum) channel /= span;
        return sum;
    }

    std::array<float, 256> linear_{};
    std::shared_ptr<const unsigned char[]> bytes_;
    std::shared_ptr<const float[]> floats_;
    std::vector<Level> levels_;
};

// Radiance of one sky sample: orient, filter, then shift. The ray direction
// already holds the aberration of a moving camera, so only colour changes here.
inline std::array<float, 3> ShadeSky(const SkyImage& image, const core::SkyOrientation& sky,
                                     const SkyVector& direction, double frequency_ratio,
                                     const SkyFootprint& footprint) {
    const float gain = sky.Gain();
    if (gain == 0) return {};
    const auto orient = [&](const SkyVector& v) {
        core::Vec4 world{};
        for (int i = 0; i < 3; ++i) world(i + 1) = v[static_cast<std::size_t>(i)];
        const auto local = sky.TextureDirection(world);
        return SkyVector{local(1), local(2), local(3)};
    };
    const auto colour = ShiftSkyColour(
        image.Filter(orient(direction), {footprint.major, footprint.minor, orient(footprint.axis)}),
        frequency_ratio);
    std::array<float, 3> rgb;
    for (std::size_t c = 0; c < 3; ++c) rgb[c] = static_cast<float>(colour[c]) * gain;
    return rgb;
}

}  // namespace sirius::render::detail
