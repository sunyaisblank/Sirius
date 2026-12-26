// Physical pixel radiance for both serial and parallel session workers.
// This file owns source/disk sampling; session lifecycle and publication stay
// in render_session.cpp.

#include "sirius/core/camera_launch.h"
#include "sirius/core/ellis_sky.h"
#include "sirius/core/kerr_image.h"
#include "sirius/core/metrics/kerr_schild_family.h"
#include "sirius/core/schwarzschild_disk.h"
#include "sirius/core/schwarzschild_sky.h"
#include "sirius/core/spectral/blackbody.h"
#include "sirius/render/pixel_sampling.h"
#include "sirius/render/session/kerr_point_detector.h"
#include "sirius/render/session/point_source_detector.h"
#include "sirius/render/session/render_session.h"
#include "sirius/render/session/sky_texel.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace sirius::render {

using backend::GeodesicTracer;
using backend::TraceResult;
using core::CameraRay;
using core::Vec4;

// =============================================================================
// Pixel shading helpers (unified for single- and multi-threaded paths).
// =============================================================================
RenderSession::PixelResult RenderSession::ShadeDiskHit(const TraceResult& result) const {
    PixelResult px;

    // Volumetric disk: use the pre-integrated emission from ray marching.
    if (result.volumetric_hit) {
        // Samples were coloured at their own temperature and g-factor before
        // invariant transfer. Reconstructing one effective blackbody here would
        // apply the spectral mapping twice.
        px.r = result.volumetric_emission[0];
        px.g = result.volumetric_emission[1];
        px.b = result.volumetric_emission[2];
        return px;
    }

    // Thin disk: accumulate emission from all disk crossings. The colour mode
    // applies relativistic beaming exactly once.
    float total_r = 0.0f, total_g = 0.0f, total_b = 0.0f;
    core::StokesVector total_stokes;
    const bool polarisation_mode = config_.color_mode == core::color_modes::Mode::Polarisation;

    for (int crossing_idx = 0; crossing_idx < result.num_disk_crossings; crossing_idx++) {
        const auto& crossing = result.disk_crossings[crossing_idx];
        if (!crossing.valid) continue;

        float T_emit = crossing.temperature;
        float g = crossing.redshift;

        // The stationary axisymmetric disk has one covariant transfer sample at
        // a crossing. Temporal requests fail at validation until an evolving
        // emissivity (rather than an azimuth-shifted steady flow) is represented.
        const std::array<float, 1> temporal_redshifts{g};

        const float emitted_intensity = std::pow(T_emit, 4.0f);
        const float observed_intensity =
            core::color_modes::ObservedBolometricIntensity(emitted_intensity, g);

        if (polarisation_mode) {
            SIRIUS_ASSERT(crossing.polarisation_valid);
            if (!crossing.polarisation_valid) continue;

            const float chi = crossing.polarisation_evpa;
            const float degree = crossing.polarisation_degree;
            const float atmosphere_intensity =
                observed_intensity * crossing.polarisation_intensity_scale;
            core::StokesVector crossing_stokes{
                atmosphere_intensity, atmosphere_intensity * degree * std::cos(2.0f * chi),
                atmosphere_intensity * degree * std::sin(2.0f * chi), 0.0f};
            total_stokes += crossing_stokes;
            continue;
        }

        const core::spectral::Rgb disk_color = core::color_modes::AverageTemporalColorMode(
            config_.color_mode, T_emit, temporal_redshifts, emitted_intensity,
            config_.disk_temperature_scale);

        total_r += disk_color.r;
        total_g += disk_color.g;
        total_b += disk_color.b;
    }

    // Lensing changes the ray-to-solid-angle map, not radiance along one ray.
    constexpr float output_scale = 1.0f;

    if (polarisation_mode) {
        total_stokes *= output_scale;
        total_stokes.Normalise();
        const core::spectral::Rgb visualised =
            core::color_modes::polarisation_vis::StokesToRgbHsv(total_stokes);
        px.r = visualised.r;
        px.g = visualised.g;
        px.b = visualised.b;
    } else {
        px.r = total_r * output_scale;
        px.g = total_g * output_scale;
        px.b = total_b * output_scale;
    }

    return px;
}

std::optional<RenderSession::PixelResult> RenderSession::ShadeDiskEvent(
    const OrbitCache::DiskEvent& event, const OrbitPose& pose, DiskScratch* previous) const {
    const double mass = config_.black_hole_mass;
    double emitted = event.temperature;
    if (!config_.disk_spots.empty())
        emitted *= core::DiskTemperatureFactor(
            config_.disk_spots, spot_frequencies_, config_.black_hole_spin, pose.time,
            event.time / mass, event.radius / mass, event.azimuth + pose.azimuth,
            previous ? &previous->frequency : nullptr);
    if (config_.disk_emission) {
        const double time = pose.time + event.time / mass;
        if (previous) {
            // The tile has a single mass and profile. The same represented
            // radius selects the same curves even when shutter time reverses.
            if (event.radius != previous->radius) {
                previous->rings = config_.disk_emission->AtRadius(event.radius / mass);
                previous->radius = event.radius;
            }
            emitted *= previous->rings.Sample(time);
        } else {
            emitted *= config_.disk_emission->TemperatureFactor(time, event.radius / mass);
        }
    }
    if (disk_structure_) {
        // The stored binary32 radius may round just outside the disk's edges.
        emitted *= disk_structure_->TemperatureRatio(
            {std::clamp(event.radius / mass, disk_inner_m_,
                        static_cast<double>(config_.disk_outer_m)),
             event.azimuth + pose.azimuth, pose.time + event.time / mass});
    }
    if (!std::isfinite(emitted) || emitted < 0 || emitted > std::numeric_limits<float>::max())
        return std::nullopt;
    const auto atmosphere =
        config_.disk_atmosphere.Evaluate(emitted * pose.temperature_scale, event.emission_cosine);
    if (!atmosphere) return std::nullopt;
    // A colour-corrected body looks hotter and is diluted to the same flux.
    const float temperature = static_cast<float>(emitted) * atmosphere->temperature_ratio;
    // The colour law consumes binary32 temperature and redshift. Preserve
    // both bit patterns, including signed zero, and never merge exposure weights.
    const auto same = [](float a, float b) {
        return std::bit_cast<std::uint32_t>(a) == std::bit_cast<std::uint32_t>(b);
    };
    if (previous && same(previous->temperature, temperature) &&
        same(previous->redshift, event.redshift) && same(previous->scale, pose.temperature_scale) &&
        same(previous->cosine, event.emission_cosine))
        return previous->rgb;
    const float intensity = std::pow(temperature, 4.0f);
    if (!std::isfinite(intensity) ||
        !std::isfinite(temperature * event.redshift * pose.temperature_scale))
        return std::nullopt;
    const auto rgb =
        core::color_modes::ApplyColorMode(config_.color_mode, temperature, event.redshift,
                                          intensity, nullptr, pose.temperature_scale) *
        atmosphere->radiance_scale;
    const PixelResult result{rgb.r, rgb.g, rgb.b};
    if (previous) {
        previous->temperature = temperature;
        previous->redshift = event.redshift;
        previous->scale = pose.temperature_scale;
        previous->cosine = event.emission_cosine;
        previous->rgb = result;
    }
    return result;
}

namespace detail {

std::optional<double> SkyFrequencyRatio(core::IMetric& metric, const SessionConfig& config,
                                        const Vec4& position, const Vec4& tangent) {
    double source = 0;
    if (config.metric_id == core::MetricId::Alcubierre || config.cosmological_constant != 0) {
        if (!GeodesicTracer::ProjectTerminalSky(metric, position, tangent, &source))
            return std::nullopt;
    } else {
        core::Metric4d g;
        core::Tensor<core::Dual<double>, 4, 4, 4> derivatives;
        metric.Evaluate(position, g, derivatives);
        for (int mu = 0; mu < 4; ++mu) source += g(0, mu).real * tangent(mu);
    }
    // The camera measures unit frequency along every launched ray.
    const double ratio = 1 / source;
    if (!(ratio > 0) || !std::isfinite(ratio)) return std::nullopt;
    return ratio;
}

std::optional<SkyVector> UnitSkyDirection(const Vec4& direction) {
    return UnitSkyVector({direction(1), direction(2), direction(3)});
}

std::optional<std::optional<SkyArrival>> ClosedFormSky(core::IMetric& metric,
                                                       const SessionConfig& config,
                                                       double escape_radius, const Vec4& position,
                                                       const Vec4& tangent) {
    using Fate = std::optional<SkyArrival>;
    const auto arrive = [](const Vec4& direction, bool opposite = false) -> std::optional<Fate> {
        const auto unit = UnitSkyDirection(direction);
        if (!unit) return std::nullopt;
        return Fate(SkyArrival{.direction = *unit, .opposite = opposite});
    };
    switch (config.metric_id) {
        case core::MetricId::Minkowski:
            return arrive(tangent);
        case core::MetricId::Schwarzschild: {
            const auto sky = core::relativity::SchwarzschildFiniteSky(
                position, tangent, config.black_hole_mass, escape_radius);
            if (!sky) return std::nullopt;
            if (sky->captured) return std::optional<Fate>(std::in_place);
            return arrive(sky->direction);
        }
        case core::MetricId::Kerr: {
            const auto event = core::relativity::KerrFiniteImage(
                position, tangent, config.black_hole_mass, config.black_hole_spin, escape_radius, 0,
                0, nullptr, core::relativity::KerrDiskTime::Stationary);
            if (!event) return std::nullopt;
            if (event->kind != core::relativity::KerrImageEvent::Kind::Sky)
                return std::optional<Fate>(std::in_place);
            const auto direction =
                GeodesicTracer::ProjectTerminalSky(metric, event->position, event->tangent);
            if (!direction) return std::nullopt;
            return arrive(*direction);
        }
        case core::MetricId::MorrisThorne: {
            const auto sky = core::relativity::EllisFiniteSky(position, tangent,
                                                              config.throat_radius, escape_radius);
            if (!sky) return std::nullopt;
            if (sky->opposite && config.wormhole_topology == WormholeTopology::OneSheetCapture)
                return std::optional<Fate>(std::in_place);
            return arrive(sky->direction, sky->opposite);
        }
        default:
            return std::nullopt;
    }
}

}  // namespace detail

// A sample that never reached a surface or a sky must not enter the mean as
// black. Leave it out, count it, and stop once more than a few are lost.
bool RenderSession::TolerateFailedSample(int x, int y, int sample,
                                         const std::string& reason) const {
    const auto total = static_cast<std::uint64_t>(config_.width) * RenderHeight() *
                       static_cast<std::uint64_t>(config_.samples_per_pixel);
    const auto failed = failed_samples_.fetch_add(1, std::memory_order_relaxed) + 1;
    if (failed > total / kSamplesPerToleratedFailure) return false;
    if (failed == 1)
        std::clog << std::format("[Session] Left out a failed ray at pixel ({}, {}), sample {}: {}",
                                 x, y, sample, reason)
                  << std::endl;
    return true;
}

std::optional<detail::SkyVector> RenderSession::ProbeSky(double film_x, double film_y,
                                                         const CameraSample& pupil, bool opposite,
                                                         GeodesicTracer* tracer) const {
    const auto film =
        camera_->ProjectFilmForObserver(film_x, film_y, pupil.pupil_u, pupil.pupil_v, film_roll_);
    if (!film || !film->ray.active) return std::nullopt;
    Vec4 position = fixed_launch_position_;
    std::optional<Vec4> tangent;
    if (fixed_launch_frame_) {
        const auto& n = film->ray.direction;
        tangent = core::relativity::PastDirectedCameraRay(*fixed_launch_frame_, {n(1), n(2), n(3)});
    } else if (const auto launch = core::LaunchCameraRay(
                   *metric_, config_.black_hole_spin * config_.black_hole_mass, film->ray)) {
        position = launch->position;
        tangent = launch->tangent;
    }
    if (!tangent || !((*tangent)(0) < 0)) return std::nullopt;
    if (const auto end = detail::ClosedFormSky(*metric_, config_, tracer->GetConfig().escape_radius,
                                               position, *tangent)) {
        if (!*end || (*end)->opposite != opposite) return std::nullopt;
        return (*end)->direction;
    }
    // Every spacetime on the retained device has a closed form, so a declined
    // ray there only costs its half of the footprint.
    if (external_step_executor_) return std::nullopt;
    const auto traced = tracer->Trace(film->ray);
    if (traced.cancelled || traced.numerical_failure ||
        traced.outcome != TraceResult::Outcome::Escaped ||
        (traced.asymptotic_sheet == TraceResult::AsymptoticSheet::Opposite) != opposite)
        return std::nullopt;
    return detail::UnitSkyDirection(traced.final_direction);
}

RenderSession::PixelResult RenderSession::ShadeSkyEvent(const OrbitCache::Sample& sample,
                                                        const OrbitPose& pose,
                                                        const OrbitCache::Foreground* layer) const {
    SIRIUS_ASSERT(sky_image_);
    const auto& event = sample.sky;
    const bool opposite = detail::PackedSkyFootprint::Opposite(event.footprint);
    auto footprint = detail::PackedSkyFootprint::Unpack(event.direction, event.footprint);
    // A scene symmetry turns the terminal event and the camera together. The
    // sky axes turn with every isometry of the metric, so the measured
    // direction rotates as an ordinary vector and the frequency is unchanged.
    const auto turn = [&](const detail::SkyVector& v) {
        return core::relativity::SphericalSkyFrame::RotateVector(
            v, pose.tilt_cosine, pose.tilt_sine, pose.cosine, pose.sine, pose.roll);
    };
    footprint.axis = turn(footprint.axis);
    const auto rgb = detail::ShadeSky(*sky_image_, opposite ? pose.opposite_sky : pose.sky,
                                      turn(event.direction), sample.scale, footprint);
    PixelResult pixel{rgb[0], rgb[1], rgb[2]};
    if (layer) {
        const float transmission = std::exp(-layer->depth);
        pixel.r = pixel.r * transmission + layer->rgb[0];
        pixel.g = pixel.g * transmission + layer->rgb[1];
        pixel.b = pixel.b * transmission + layer->rgb[2];
    }
    return pixel;
}

bool RenderSession::ResolveOrbitSample(const OrbitCache::Sample& sample, const OrbitPose& pose,
                                       PixelResult& pixel, const OrbitCache::Foreground* layer,
                                       DiskScratch* previous) const {
    if (sample.scale == OrbitCache::Sample::kDisk) {
        const auto spot = ShadeDiskEvent(sample.disk, pose, previous);
        if (!spot) return false;
        pixel = *spot;
        return true;
    }
    if (sample.scale == 0) {
        pixel = {sample.rgb[0], sample.rgb[1], sample.rgb[2]};
        return true;
    }
    if (!(sample.scale > 0)) return false;
    pixel = ShadeSkyEvent(sample, pose, layer);
    return true;
}

namespace {

struct ActivePointDetectorBatch {
    explicit ActivePointDetectorBatch(std::atomic<unsigned>& active) : active_(active) {
        active_.fetch_add(1, std::memory_order_relaxed);
    }
    ~ActivePointDetectorBatch() { active_.fetch_sub(1, std::memory_order_relaxed); }

    ActivePointDetectorBatch(const ActivePointDetectorBatch&) = delete;
    ActivePointDetectorBatch& operator=(const ActivePointDetectorBatch&) = delete;

  private:
    std::atomic<unsigned>& active_;
};
std::string_view DetectorFailureName(PointDetectorFailure reason) {
    switch (reason) {
        case PointDetectorFailure::InvalidInput:
            return "invalid_input";
        case PointDetectorFailure::ProjectionUnavailable:
            return "projection_unavailable";
        case PointDetectorFailure::TraceFailed:
            return "trace_failed";
        case PointDetectorFailure::Cancelled:
            return "cancelled";
        case PointDetectorFailure::WorkLimit:
            return "work_limit";
        case PointDetectorFailure::Unresolved:
            return "unresolved";
        case PointDetectorFailure::Arithmetic:
            return "arithmetic";
    }
    return "unknown";
}

std::string_view DetectorResourceName(PointDetectorWorkLimit limit) {
    switch (limit) {
        case PointDetectorWorkLimit::Probes:
            return "probes";
        case PointDetectorWorkLimit::Cells:
            return "cells";
        case PointDetectorWorkLimit::CandidateVisits:
            return "candidate_visits";
        case PointDetectorWorkLimit::ImageRoots:
            return "image_roots";
        case PointDetectorWorkLimit::RetryAllowance:
            return "retry_allowance";
        case PointDetectorWorkLimit::Allocation:
            return "allocation";
    }
    return "unknown";
}

std::expected<PointDetectorProbe, PointDetectorFailure> MeasurePointDetector(
    const core::CameraFilmProjection& film, const std::optional<TraceResult>& trace) {
    if (!trace) return PointDetectorProbe{};
    const auto& traced = *trace;
    if (traced.cancelled) return std::unexpected(PointDetectorFailure::Cancelled);
    if (traced.numerical_failure || traced.outcome == TraceResult::Outcome::MaxSteps)
        return std::unexpected(PointDetectorFailure::TraceFailed);
    PointDetectorProbe value;
    value.inner_attempts = static_cast<std::size_t>(traced.steps_taken);
    if (traced.outcome != TraceResult::Outcome::Escaped) return value;
    if (!film.differential || !traced.beam.infinity_source_map)
        return std::unexpected(PointDetectorFailure::ProjectionUnavailable);
    const auto& sky = *traced.beam.infinity_source_map;
    value.tail_attempts = sky.attempted_steps;
    value.visible = true;
    value.direction = sky.map.direction;
    value.camera_over_source_frequency = 1.0 / sky.frequency;
    value.transmission = traced.volumetric_hit ? std::exp(-double(traced.optical_depth)) : 1;
    for (int row = 0; row < 2; ++row)
        for (int column = 0; column < 2; ++column)
            for (int angular = 0; angular < 2; ++angular)
                value.source_derivative[row][column] +=
                    sky.map.jacobian[row][angular] *
                    film.differential->angular_jacobian[angular][column];
    return value;
}

std::expected<PointDetectorBatchResult, PointDetectorError> SharedPointSources(
    const core::ICamera& camera, const core::FilmRoll& roll, GeodesicTracer& tracer,
    const core::StarfieldSpatialIndex& catalogue, double brightness, double sigma, int x, int y,
    int width, int height, const CameraSample& sample, const std::function<bool()>& cancelled,
    RayWorkQueue* workers, const KerrDetectorCatalogue* kerr_catalogue) {
    std::vector<PointDetectorFootprint> footprints;
    std::vector<std::size_t> indices;
    const auto count = static_cast<std::size_t>(width * height);
    footprints.reserve(count);
    indices.reserve(count);
    std::optional<CameraRay> pupil;
    for (int i = 0; i < width * height; ++i) {
        const int dx = i % width, dy = i / width;
        const auto film = camera.ProjectFilmForObserver(x + dx + double(sample.image_u),
                                                        y + dy + double(sample.image_v),
                                                        sample.pupil_u, sample.pupil_v, roll);
        if (!film)
            return std::unexpected(
                PointDetectorError{PointDetectorFailure::ProjectionUnavailable, {}});
        if (!film->ray.active) continue;
        if (!film->differential)
            return std::unexpected(
                PointDetectorError{PointDetectorFailure::ProjectionUnavailable, {}});
        const auto& p = film->differential->angular_jacobian;
        const double determinant = std::fma(p[0][0], p[1][1], -p[0][1] * p[1][0]);
        if (!std::isfinite(determinant) || determinant == 0)
            return std::unexpected(PointDetectorError{PointDetectorFailure::Unresolved, {}});
        footprints.push_back({{double(dx), double(dy)},
                              {{{sigma * p[1][1] / determinant, -sigma * p[0][1] / determinant},
                                {-sigma * p[1][0] / determinant, sigma * p[0][0] / determinant}}}});
        indices.push_back(static_cast<std::size_t>(i));
        if (!pupil) pupil = film->ray;
    }
    PointDetectorBatchResult result;
    result.samples.resize(count);
    if (footprints.empty()) return result;
    std::shared_ptr<const backend::DetectorLaunchFrame> prepared;
    const auto fixed_lens = workers ? FixedPointDetectorLens(camera) : std::nullopt;
    if (fixed_lens)
        if (auto frame = tracer.PrepareDetectorPupil(*pupil))
            prepared = std::make_shared<backend::DetectorLaunchFrame>(std::move(*frame));
    if (prepared) {
        using backend::DetectorLaunchFrame;
        using Range = DetectorLaunchFrame::Range;
        const std::array origin{Range(x + double(sample.image_u)),
                                Range(y + double(sample.image_v))};
        std::array<Range, 2> bounds;
        for (std::size_t i = 0; i < footprints.size(); ++i) {
            const auto& footprint = footprints[i];
            for (int axis = 0; axis < 2; ++axis) {
                const auto& row = footprint.chart_from_standard[axis];
                // Each original Gaussian has |z| <= 4 in its own standard
                // coordinates. This rectangle covers their union at this pupil.
                const auto radius =
                    Range(4.0) * (Range(std::abs(row[0])) + Range(std::abs(row[1])));
                const auto support =
                    origin[axis] + (Range(footprint.centre[axis]) + Range(-radius.hi, radius.hi));
                if (!support.Finite()) {
                    bounds[axis] = support;
                    continue;
                }
                if (i == 0)
                    bounds[axis] = support;
                else
                    bounds[axis] = {std::min(bounds[axis].lo, support.lo),
                                    std::max(bounds[axis].hi, support.hi)};
            }
        }
        if (tracer.CertifyFixedPupilDetectorRegion(*fixed_lens, camera.GetConfig(), *prepared,
                                                   bounds))
            return result;
    }
    const PointDetectorSampler probe = [&](const DetectorCoordinate& q)
        -> std::expected<PointDetectorProbe, PointDetectorFailure> {
        const auto film = camera.ProjectFilmOffsetForObserver(
            x + double(sample.image_u), y + double(sample.image_v), q[0], q[1], sample.pupil_u,
            sample.pupil_v, roll);
        if (!film) return std::unexpected(PointDetectorFailure::ProjectionUnavailable);
        if (!film->ray.active) return PointDetectorProbe{};
        // Derivative per common film coordinate. The batch engine composes
        // the discovery chart and each original Gaussian separately.
        if (workers) {
            const auto traced = workers->Execute(std::span(&film->ray, 1), prepared);
            if (!traced) return std::unexpected(PointDetectorFailure::TraceFailed);
            return MeasurePointDetector(*film, traced->front());
        }
        return MeasurePointDetector(*film, tracer.TraceDetectorRay(film->ray));
    };
    PointDetectorProbeBatchSampler probe_batch;
    if (workers)
        probe_batch = [&](std::span<const DetectorCoordinate> coordinates) {
            PointDetectorProbeBatch values(coordinates.size());
            std::vector<core::CameraFilmProjection> films;
            std::vector<CameraRay> rays;
            std::vector<std::size_t> active;
            films.reserve(coordinates.size());
            rays.reserve(coordinates.size());
            active.reserve(coordinates.size());
            for (std::size_t i = 0; i < coordinates.size(); ++i) {
                const auto& q = coordinates[i];
                const auto film = camera.ProjectFilmOffsetForObserver(
                    x + double(sample.image_u), y + double(sample.image_v), q[0], q[1],
                    sample.pupil_u, sample.pupil_v, roll);
                if (!film) {
                    values[i] = std::unexpected(PointDetectorFailure::ProjectionUnavailable);
                } else if (film->ray.active) {
                    films.push_back(*film);
                    rays.push_back(film->ray);
                    active.push_back(i);
                }
            }
            const auto traced = workers->Execute(rays, prepared);
            for (std::size_t i = 0; i < active.size(); ++i)
                values[active[i]] = traced ? MeasurePointDetector(films[i], (*traced)[i])
                                           : std::unexpected(PointDetectorFailure::TraceFailed);
            return values;
        };
    PointDetectorDarkCell dark_cell;
    if (prepared) {
        dark_cell = [&](const DetectorCoordinate& lower, const DetectorCoordinate& upper,
                        unsigned splits) {
            using Range = backend::DetectorLaunchFrame::Range;
            const std::array film_bounds{
                Range(x + double(sample.image_u)) + Range(lower[0], upper[0]),
                Range(y + double(sample.image_v)) + Range(lower[1], upper[1])};
            return tracer.CertifyFixedPupilDetectorRegion(*fixed_lens, camera.GetConfig(),
                                                          *prepared, film_bounds, splits);
        };
    }
    PointDetectorCellBound cell_bound;
    PointDetectorGroupedCellBound grouped_cell_bound;
    PointDetectorSharedCellBound shared_cell_bound;
    PointDetectorCandidateQuery candidate_query;
    if (prepared && kerr_catalogue) {
        const DetectorCoordinate origin{x + double(sample.image_u), y + double(sample.image_v)};
        candidate_query = [&, origin](const PointDetectorCell& cell, std::size_t& remaining,
                                      PointDetectorQueryMode mode,
                                      std::span<const std::uint32_t> containing_sources) {
            return QueryKerrSkyCandidates(*kerr_catalogue, *fixed_lens, camera.GetConfig(),
                                          *prepared, origin, cell, cancelled, remaining, mode,
                                          containing_sources);
        };
        grouped_cell_bound = [&, origin](const PointDetectorFootprint& footprint,
                                         std::span<const PointDetectorCell> cells,
                                         std::size_t& remaining) {
            return BoundKerrDetectorCells(*kerr_catalogue, brightness, *fixed_lens,
                                          camera.GetConfig(), *prepared, origin, footprint, cells,
                                          cancelled, remaining);
        };
        shared_cell_bound = [&, origin](const PointDetectorCell& film,
                                        std::span<const PointDetectorBoundBeam> beams,
                                        std::size_t& remaining) {
            return BoundKerrSharedDetectorCell(*kerr_catalogue, brightness, *fixed_lens,
                                               camera.GetConfig(), *prepared, origin, film, beams,
                                               cancelled, remaining);
        };
        cell_bound = [&](const PointDetectorFootprint& footprint, const DetectorCoordinate& lower,
                         const DetectorCoordinate& upper, std::size_t& remaining) {
            const std::array cells{PointDetectorCell{lower, upper}};
            return grouped_cell_bound(footprint, cells, remaining);
        };
    }
    const auto group = EvaluatePointDetectorGroup(
        catalogue, brightness, footprints, probe, cancelled, {}, probe_batch, dark_cell, cell_bound,
        grouped_cell_bound, candidate_query, shared_cell_bound);
    if (!group) return std::unexpected(group.error());
    result.statistics = group->statistics;
    for (std::size_t i = 0; i < indices.size(); ++i) result.samples[indices[i]] = group->samples[i];
    return result;
}
}  // namespace

bool RenderSession::UsesPhysicalPointDetector() const {
    const auto* family = dynamic_cast<const core::KerrSchildFamily*>(metric_.get());
    return config_.point_starfield && star_index_ && family && family->GetParams().Q == 0 &&
           family->GetParams().Lambda == 0;
}

base::Expected<void> RenderSession::ShadeBlock(int x, int y, int width, int height,
                                               GeodesicTracer* tracer, PixelBlock& result,
                                               OrbitCache::Storage* scratch) const {
    // Reuse worker storage and clear only the active rectangle. The one-pixel
    // texture path must not initialize or copy a 1024-pixel detector buffer.
    result.x = result.y = -1;
    result.width = width;
    result.height = height;
    std::fill_n(result.pixels.begin(), width * height, PixelResult{});
    std::optional<base::Error> sample_error;
    int sample_index = 0;
    const bool physical_point_detector = UsesPhysicalPointDetector();
    // Physical point stars integrate their own footprints in whole blocks. Every
    // other scene shades one pixel, after all its rays show how the sky varies.
    const bool deferred = !physical_point_detector;
    const bool texture_sky = !config_.point_starfield;
    SIRIUS_ASSERT(!deferred || (width == 1 && height == 1));
    auto& pending = result.pending;
    if (deferred) pending.assign(static_cast<std::size_t>(config_.samples_per_pixel), {});
    using OrbitSlot = std::pair<OrbitCache::Sample*, OrbitCache::Foreground*>;
    const auto orbit_slot = [&](int sample) -> OrbitSlot {
        if (scratch)
            return {&scratch->samples[sample],
                    scratch->foreground ? &scratch->foreground[sample] : nullptr};
        if (!orbit_) return {};
        const auto pixel = static_cast<std::size_t>(y) * config_.width + x;
        const auto offset = pixel * config_.samples_per_pixel + sample;
        return {&orbit_samples_[offset], orbit_key_->volume ? &orbit_foreground_[offset] : nullptr};
    };
    const bool certify_dark_capture =
        !config_.ray_bundles && !config_.point_starfield &&
        ((config_.backend == RenderBackend::Cpu &&
          config_.metric_id == core::MetricId::Schwarzschild && !config_.enable_disk) ||
         (config_.backend == RenderBackend::Vulkan && config_.enable_disk &&
          !config_.enable_volumetric_disk && !config_.enable_polarisation));
    const int samples_taken = ForEachCameraSample(config_.samples_per_pixel, [&](const CameraSample&
                                                                                     sample) {
        const int current_sample = sample_index++;
        if (sample_error) return;
        // The group subdivides declined envelopes without changing any
        // original footprint or pupil. A failed leaf withholds the block.
        std::optional<PointDetectorBatchResult> shared;
        if (physical_point_detector && !IsStopping()) {
            const ActivePointDetectorBatch active(active_point_detector_batches_);
            auto batch = SharedPointSources(
                *camera_, film_roll_, *tracer, *star_index_,
                config_.point_starfield_config.brightness_scale,
                pixel_angular_size_ * (config_.ray_bundles ? 1.0 : .3), x, y, width, height, sample,
                [&] { return IsStopping(); }, probe_workers_.get(), kerr_detector_catalogue_.get());
            if (batch) {
                shared = std::move(*batch);
            } else {
                const auto& error = batch.error();
                const auto& work = error.statistics;
                const auto resource =
                    error.work_limit ? DetectorResourceName(*error.work_limit) : std::string_view{};
                const auto shared_reason = error.shared_failure
                                               ? DetectorFailureName(error.shared_failure->reason)
                                               : std::string_view{};
                const auto shared_resource =
                    error.shared_failure && error.shared_failure->work_limit
                        ? DetectorResourceName(*error.shared_failure->work_limit)
                        : std::string_view{};
                std::string retry;
                if (error.shared_failure && error.shared_failure->retry) {
                    const auto& spent = *error.shared_failure->retry;
                    retry = std::format(
                        ", footprint={}, sector={}, sectors={}, completed_sectors={}, "
                        "charged_probes={}, charged_cells={}, charged_candidate_visits={}",
                        spent.footprint, spent.sector, spent.sector_count, spent.completed_sectors,
                        spent.probes, spent.cells, spent.candidate_visits);
                }
                if (!error.stage.empty()) retry += std::format(", stage={}", error.stage);
                if (error.shared_failure && !error.shared_failure->stage.empty())
                    retry += std::format(", shared_stage={}", error.shared_failure->stage);
                sample_error.emplace(
                    base::ErrorDomain::kPhysics, "shade block",
                    std::format("block ({}, {}), sample {}: point detector failure reason={}{}{}, "
                                "probes={}, cells={}, candidate_visits={}{}{}{}{}{}",
                                x, y, current_sample, DetectorFailureName(error.reason),
                                resource.empty() ? "" : " resource=", resource, work.probes,
                                work.cells, work.candidate_visits,
                                shared_reason.empty() ? "" : ", shared_reason=", shared_reason,
                                shared_resource.empty() ? "" : ", shared_resource=",
                                shared_resource, retry));
                return;
            }
        }
        // With no emitting foreground, the point-image integral is the
        // entire radiance. The camera footprints were validated above and
        // every contributing image has its own physical trace. An extra
        // centre geodesic supplies no term in this observable.
        if (shared && !config_.enable_disk) {
            for (int i = 0; i < width * height; ++i) {
                auto& accumulated = result.pixels[i];
                accumulated.r += static_cast<float>(shared->samples[i].rgb[0]);
                accumulated.g += static_cast<float>(shared->samples[i].rgb[1]);
                accumulated.b += static_cast<float>(shared->samples[i].rgb[2]);
                if (IsStopping() || !std::isfinite(accumulated.r) ||
                    !std::isfinite(accumulated.g) || !std::isfinite(accumulated.b)) {
                    sample_error.emplace(
                        base::ErrorDomain::kPhysics, "shade block",
                        IsStopping() ? "render cancelled" : "non-finite accumulated radiance");
                    return;
                }
            }
            return;
        }
        for (int pixel_index = 0; pixel_index < width * height; ++pixel_index) {
            const int px_coord = x + pixel_index % width;
            const int py_coord = y + pixel_index / width;
            // Keep a sample's early-return semantics local to its pixel. Every
            // pixel accumulates float radiance in the original SPP order.
            const auto shade_sample = [&] {
                const auto fail_sample = [&](const std::string& reason) {
                    sample_error.emplace(base::ErrorDomain::kPhysics, "shade pixel",
                                         std::format("pixel ({}, {}), sample {}: {}", px_coord,
                                                     py_coord, current_sample, reason));
                };
                // A lost ray costs one sample. Setup errors still stop the frame.
                const auto lose_sample = [&](const std::string& reason) {
                    // A refused ray also looks like a failed one. Never count it.
                    if (external_step_executor_ && external_step_executor_->Aborted())
                        return fail_sample("device work stopped before the ray finished");
                    if (IsStopping()) return fail_sample("render cancelled");
                    if (!deferred ||
                        !TolerateFailedSample(px_coord, py_coord, current_sample, reason))
                        return fail_sample(reason);
                    pending[current_sample].failed = true;
                };
                if (IsStopping()) {
                    fail_sample("render cancelled");
                    return;
                }
                const auto [slot, layer] = deferred ? orbit_slot(current_sample) : OrbitSlot{};
                if (slot) *slot = {};
                if (layer) *layer = {};
                const bool timed_disk =
                    config_.HasDiskClock() || (slot && config_.cache_disk_events);
                const auto projection =
                    camera_->ProjectFilmForObserver(static_cast<double>(px_coord) + sample.image_u,
                                                    static_cast<double>(py_coord) + sample.image_v,
                                                    sample.pupil_u, sample.pupil_v, film_roll_);
                if (!projection) {
                    fail_sample("camera projection is not represented");
                    return;
                }
                const CameraRay& camera_ray = projection->ray;
                SIRIUS_ASSERT(core::IsRepresentedCameraRay(camera_ray));
                if (!camera_ray.active) return;
                // The packet centre and all its offset probes must consume the same
                // infinity map. Their surface/volume contributions still finish before
                // an outward vacuum handoff can succeed.
                TraceResult trace_result;
                // An event and tangent on the ray, for its frequency at the source.
                Vec4 ray_position{};
                std::optional<Vec4> ray_tangent;
                if (probe_workers_) {
                    auto traced = probe_workers_->Execute(std::span(&camera_ray, 1));
                    if (!traced) {
                        fail_sample(traced.error().Description());
                        return;
                    }
                    // Disk-free detector shading already returned above.
                    // This foreground trace must carry an actual state.
                    if (!traced->front()) {
                        fail_sample("foreground ray returned only detector visibility");
                        return;
                    }
                    trace_result = std::move(*traced->front());
                } else if (fixed_launch_frame_ || separated_sky_) {
                    core::Vec4 position = fixed_launch_position_;
                    std::optional<core::Vec4> tangent;
                    if (fixed_launch_frame_) {
                        const auto& n = camera_ray.direction;
                        tangent = core::relativity::PastDirectedCameraRay(*fixed_launch_frame_,
                                                                          {n(1), n(2), n(3)});
                    } else {
                        // A finite aperture displaces the observer. Retain the
                        // same metric-aware launch as the Cartesian tracer.
                        const auto launch = core::LaunchCameraRay(
                            *metric_, config_.black_hole_spin * config_.black_hole_mass,
                            camera_ray);
                        if (launch) {
                            position = launch->position;
                            tangent = launch->tangent;
                        }
                    }
                    if (!tangent || !((*tangent)(0) < 0)) {
                        fail_sample("invalid camera launch");
                        return;
                    }
                    ray_position = position;
                    ray_tangent = tangent;
                    if (separated_sky_ && config_.enable_volumetric_disk) {
                        auto volume = tracer->TraceKerrVolumeImage(position, *tangent);
                        trace_result = volume ? std::move(*volume) : tracer->Trace(camera_ray);
                    } else if (separated_sky_ && config_.metric_id == core::MetricId::Kerr) {
                        const auto& settings = tracer->GetConfig();
                        using Timing = core::relativity::KerrDiskTime;
                        const auto event = core::relativity::KerrFiniteImage(
                            position, *tangent, config_.black_hole_mass, config_.black_hole_spin,
                            settings.escape_radius, settings.enable_disk ? settings.disk_inner : 0,
                            settings.enable_disk ? settings.disk_outer : 0, nullptr,
                            timed_disk ? Timing::Retarded : Timing::Stationary);
                        using Kind = core::relativity::KerrImageEvent::Kind;
                        if (event && event->kind == Kind::Capture) {
                            trace_result.outcome = TraceResult::Outcome::Horizon;
                        } else if (event && (event->kind == Kind::Disk ||
                                             event->kind == Kind::StationaryDisk)) {
                            const auto hit =
                                tracer->SampleKerrDisk(event->position, event->tangent);
                            if (hit) {
                                trace_result.outcome = TraceResult::Outcome::DiskHit;
                                trace_result.final_position = event->position;
                                trace_result.num_disk_crossings = 1;
                                trace_result.disk_crossings[0] = *hit;
                            } else
                                trace_result = tracer->Trace(camera_ray);
                        } else if (event) {
                            const auto direction = GeodesicTracer::ProjectTerminalSky(
                                *metric_, event->position, event->tangent);
                            if (direction) {
                                trace_result.outcome = TraceResult::Outcome::Escaped;
                                trace_result.final_position = event->position;
                                trace_result.final_direction = *direction;
                            } else
                                trace_result = tracer->Trace(camera_ray);
                        } else
                            trace_result = tracer->Trace(camera_ray);
                    } else if (separated_sky_ &&
                               config_.metric_id == core::MetricId::Schwarzschild) {
                        const auto sky = core::relativity::SchwarzschildFiniteSky(
                            position, *tangent, config_.black_hole_mass,
                            tracer->GetConfig().escape_radius);
                        std::optional<core::relativity::SchwarzschildDiskEvent> disk;
                        std::optional<TraceResult::DiskCrossing> crossing;
                        if (sky && config_.enable_disk) {
                            const auto& settings = tracer->GetConfig();
                            disk = core::relativity::SchwarzschildFirstDisk(
                                position, *tangent, config_.black_hole_mass, settings.disk_inner,
                                settings.disk_outer, *sky);
                            if (disk && disk->hit)
                                crossing = tracer->SampleKerrDisk(disk->position, disk->tangent);
                        }
                        if (!sky || (config_.enable_disk && (!disk || (disk->hit && !crossing)))) {
                            auto traced = tracer->TraceImageRay(camera_ray);
                            if (!traced) return;
                            trace_result = std::move(*traced);
                        } else if (crossing) {
                            trace_result.outcome = TraceResult::Outcome::DiskHit;
                            trace_result.num_disk_crossings = 1;
                            trace_result.disk_crossings[0] = *crossing;
                            trace_result.final_position = disk->position;
                        } else if (sky->captured) {
                            trace_result.outcome = TraceResult::Outcome::Horizon;
                        } else {
                            trace_result.outcome = TraceResult::Outcome::Escaped;
                            trace_result.final_position = sky->position;
                            trace_result.final_direction = sky->direction;
                        }
                    } else if (separated_sky_) {
                        const auto sky = core::relativity::EllisFiniteSky(
                            position, *tangent, config_.throat_radius,
                            tracer->GetConfig().escape_radius);
                        if (!sky) {
                            trace_result = tracer->Trace(camera_ray);
                        } else if (sky->opposite &&
                                   config_.wormhole_topology == WormholeTopology::OneSheetCapture) {
                            trace_result.outcome = TraceResult::Outcome::Throat;
                        } else {
                            trace_result.outcome = TraceResult::Outcome::Escaped;
                            trace_result.final_direction = sky->direction;
                            if (sky->opposite)
                                trace_result.asymptotic_sheet =
                                    TraceResult::AsymptoticSheet::Opposite;
                        }
                    } else {
                        // The flat Cartesian tangent remains constant through escape.
                        trace_result.outcome = TraceResult::Outcome::Escaped;
                        for (int axis = 1; axis <= 3; ++axis)
                            trace_result.final_direction(axis) = (*tangent)(axis) / -(*tangent)(0);
                    }
                } else if (certify_dark_capture) {
                    auto traced = tracer->TraceImageRay(camera_ray);
                    if (!traced) return;
                    trace_result = std::move(*traced);
                } else {
                    trace_result = physical_point_detector ? tracer->TracePointSource(camera_ray)
                                                           : tracer->Trace(camera_ray);
                }
                if (trace_result.cancelled) {
                    fail_sample("ray cancelled");
                    return;
                }
                if (trace_result.numerical_failure) {
                    const char* reason =
                        trace_result.coupled_failure == core::CoupledStepFailure::WorkLimit
                            ? "ray work limit exhausted"
                            : "numerical ray failure";
                    lose_sample(std::format(
                        "{} (coupled failure: {}, integrator termination: {}, attempts: {}, "
                        "accepted affine distance: {})",
                        reason, core::CoupledStepFailureName(trace_result.coupled_failure),
                        trace_result.integrator_termination, trace_result.steps_taken,
                        trace_result.affine_length));
                    return;
                }
                if (trace_result.outcome == TraceResult::Outcome::Escaped) {
                    for (int component = 0; component < 4; ++component) {
                        if (!std::isfinite(trace_result.final_direction(component))) {
                            lose_sample("non-finite escaped direction");
                            return;
                        }
                    }
                }
                if (trace_result.volumetric_hit && !std::isfinite(trace_result.optical_depth)) {
                    lose_sample("non-finite optical depth");
                    return;
                }

                float sr = 0.0f, sg = 0.0f, sb = 0.0f;

                switch (trace_result.outcome) {
                    case TraceResult::Outcome::Horizon:
                    case TraceResult::Outcome::Throat:
                        break;

                    case TraceResult::Outcome::DiskHit: {
                        if (timed_disk) {
                            if (trace_result.terminal_chart !=
                                    TraceResult::TerminalChart::MetricNative ||
                                trace_result.num_disk_crossings != 1 ||
                                !trace_result.disk_crossings[0].valid)
                                return fail_sample("invalid thermal disk event");
                            const auto& x = trace_result.final_position;
                            const auto& hit = trace_result.disk_crossings[0];
                            const OrbitCache::DiskEvent event{x(0),         std::atan2(x(2), x(1)),
                                                              hit.r,        hit.temperature,
                                                              hit.redshift, hit.emission_cosine};
                            const auto value = ShadeDiskEvent(
                                event, slot ? FirstOrbitPose(py_coord)
                                            : OrbitPose{.azimuth = 0,
                                                        .time = config_.observer_time_m,
                                                        .cosine = 1,
                                                        .sine = 0,
                                                        .weight = 1,
                                                        .temperature_scale =
                                                            config_.disk_temperature_scale});
                            if (!value) return fail_sample("invalid thermal disk radiance");
                            if (slot) {
                                slot->scale = OrbitCache::Sample::kDisk;
                                slot->disk = event;
                            }
                            sr = value->r;
                            sg = value->g;
                            sb = value->b;
                            break;
                        }
                        PixelResult disk = ShadeDiskHit(trace_result);
                        sr = disk.r;
                        sg = disk.g;
                        sb = disk.b;
                        break;
                    }

                    case TraceResult::Outcome::Escaped: {
                        if (texture_sky) {
                            if (!ray_tangent && trace_result.terminal_chart ==
                                                    TraceResult::TerminalChart::MetricNative) {
                                ray_position = trace_result.final_position;
                                ray_tangent = trace_result.final_tangent;
                            }
                            const auto direction =
                                detail::UnitSkyDirection(trace_result.final_direction);
                            const auto ratio =
                                ray_tangent ? detail::SkyFrequencyRatio(*metric_, config_,
                                                                        ray_position, *ray_tangent)
                                            : std::nullopt;
                            if (!direction || !ratio) return lose_sample("invalid sky event");
                            auto& entry = pending[current_sample];
                            entry.arrival = {*direction, *ratio,
                                             trace_result.asymptotic_sheet ==
                                                 TraceResult::AsymptoticSheet::Opposite};
                            entry.sky = true;
                            entry.film = sample;
                            if (trace_result.volumetric_hit) {
                                entry.layer.depth = std::max(trace_result.optical_depth, 0.0f);
                                for (int i = 0; i < 3; ++i)
                                    entry.layer.rgb[i] = trace_result.volumetric_emission[i];
                            }
                            return;
                        }
                        if (deferred) SampleStarfieldPoints(trace_result, sr, sg, sb);
                        break;
                    }

                    case TraceResult::Outcome::MaxSteps:
                        // An unfinished ray has no terminal background to compose
                        // with accumulated volume emission, even if its producer
                        // omitted the numerical-failure flag.
                        lose_sample("ray work limit exhausted");
                        return;
                    default:
                        SIRIUS_ASSERT(false);
                        sr = 1.0f;
                        sg = 0.0f;
                        sb = 1.0f;
                        break;
                }

                // Volumetric transfer composes with the terminal surface/background;
                // it is not a terminal ray outcome. Apply I = I_bg exp(-tau) + I_vol
                // after shading the actual fate of the central ray.
                // Texture skies compose theirs when the whole pixel is shaded.
                if (trace_result.volumetric_hit) {
                    PixelResult volume = ShadeDiskHit(trace_result);
                    const float transmission =
                        std::exp(-std::max(trace_result.optical_depth, 0.0f));
                    sr = sr * transmission + volume.r;
                    sg = sg * transmission + volume.g;
                    sb = sb * transmission + volume.b;
                }

                if (physical_point_detector && shared) {
                    sr += static_cast<float>(shared->samples[pixel_index].rgb[0]);
                    sg += static_cast<float>(shared->samples[pixel_index].rgb[1]);
                    sb += static_cast<float>(shared->samples[pixel_index].rgb[2]);
                }

                if (!std::isfinite(sr) || !std::isfinite(sg) || !std::isfinite(sb)) {
                    lose_sample("non-finite sample radiance");
                    return;
                }
                if (slot && slot->scale == 0) slot->rgb = {sr, sg, sb};
                if (deferred) {
                    pending[current_sample].rgb = {sr, sg, sb};
                    return;
                }
                auto& accumulated = result.pixels[pixel_index];
                accumulated.r += sr;
                accumulated.g += sg;
                accumulated.b += sb;
                if (!std::isfinite(accumulated.r) || !std::isfinite(accumulated.g) ||
                    !std::isfinite(accumulated.b)) {
                    fail_sample("non-finite accumulated radiance");
                }
            };
            shade_sample();
            if (sample_error) return;
        }
    });
    if (sample_error) return std::unexpected(std::move(*sample_error));
    if (deferred) {
        if (IsStopping())
            return base::Fail(base::ErrorDomain::kPhysics, "shade pixel", "render cancelled");
        const OrbitPose still{.azimuth = 0,
                              .time = config_.observer_time_m,
                              .cosine = 1,
                              .sine = 0,
                              .weight = 1,
                              .sky = sky_,
                              .opposite_sky = opposite_sky_,
                              .temperature_scale = config_.disk_temperature_scale};
        PixelResult sum{};
        int valid = 0;
        for (int j = 0; j < samples_taken; ++j) {
            const auto& entry = pending[static_cast<std::size_t>(j)];
            const auto [slot, layer] = orbit_slot(j);
            if (entry.failed) {
                if (slot) {
                    *slot = {};
                    slot->scale = OrbitCache::Sample::kFailed;
                }
                continue;
            }
            auto value = entry.rgb;
            if (entry.sky) {
                const auto& arrival = entry.arrival;
                const auto find = [&](std::size_t k) -> const detail::SkyVector* {
                    const auto& other = pending[k];
                    const bool shared = other.sky && other.arrival.opposite == arrival.opposite;
                    return shared ? &other.arrival.direction : nullptr;
                };
                const auto probe = [&](double du, double dv) {
                    return ProbeSky(x + double(entry.film.image_u) + du,
                                    y + double(entry.film.image_v) + dv, entry.film,
                                    arrival.opposite, tracer);
                };
                const auto footprint = sky_stencil_->Footprint(static_cast<std::size_t>(j),
                                                               arrival.direction, find, probe);
                OrbitCache::Sample event;
                event.scale = arrival.frequency_ratio;
                std::construct_at(
                    &event.sky, OrbitCache::Sky{arrival.direction, detail::PackedSkyFootprint::Pack(
                                                                       arrival.direction, footprint,
                                                                       arrival.opposite)});
                if (slot) *slot = event;
                if (layer) *layer = entry.layer;
                value = ShadeSkyEvent(event, slot ? FirstOrbitPose(y) : still, &entry.layer);
            }
            sum.r += value.r;
            sum.g += value.g;
            sum.b += value.b;
            ++valid;
        }
        if (!std::isfinite(sum.r) || !std::isfinite(sum.g) || !std::isfinite(sum.b))
            return base::Fail(base::ErrorDomain::kPhysics, "shade pixel",
                              std::format("pixel ({}, {}): non-finite accumulated radiance", x, y));
        result.pixels[0] = MeanOfValidSamples(sum, valid);
        if (valid == 0) lost_pixels_.fetch_add(1, std::memory_order_relaxed);
        result.x = x;
        result.y = y;
        return {};
    }
    const float inv_samples = 1.0f / static_cast<float>(samples_taken);
    for (int i = 0; i < width * height; ++i) {
        result.pixels[i].r *= inv_samples;
        result.pixels[i].g *= inv_samples;
        result.pixels[i].b *= inv_samples;
    }
    result.x = x;
    result.y = y;
    return {};
}

base::Expected<std::vector<float>> RenderSession::ShadeTile(const Tile& tile,
                                                            GeodesicTracer* tracer,
                                                            PixelBlock& cache) const {
    std::vector<float> pixels(static_cast<std::size_t>(tile.width) * tile.height * 4, 0);
    if (reuse_orbit_ || config_.stream_orbit || orbit_poses_.size() > 1) {
        // Cold workers trace the first pose into their own map slots. Resolve
        // the remaining poses before advancing to the next pixel so no other
        // worker needs to wait on a partial map or read its neighbour's slots.
        const int spp = config_.samples_per_pixel;
        // Retained Vulkan work tiles can be single pixels. Keep scratch
        // with the worker so allocations do not scale with the tile count.
        DiskScratch* colours = nullptr;
        if (orbit_key_->evolving && orbit_poses_.size() > orbit_bands_.size()) {
            cache.colours.resize(spp);
            colours = cache.colours.data();
        }
        auto& scratch = cache.events;
        if (config_.stream_orbit && !scratch.samples) {
            scratch.samples = std::make_unique<OrbitCache::Sample[]>(spp);
            if (orbit_key_->volume)
                scratch.foreground = std::make_unique<OrbitCache::Foreground[]>(spp);
        }
        std::size_t output = 0;
        const int first = first_row_ + tile.y;
        for (int y = first; y < first + tile.height; ++y) {
            const auto& band = OrbitBandAt(y);
            const auto poses = std::span(orbit_poses_).subspan(band.start, band.count);
            auto slot = (static_cast<std::size_t>(y) * config_.width + tile.x) * spp;
            for (int x = tile.x; x < tile.x + tile.width; ++x, slot += spp) {
                if (IsStopping())
                    return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                      "render cancelled");
                if (!reuse_orbit_) {
                    auto block = ShadeBlock(x, y, 1, 1, tracer, cache,
                                            config_.stream_orbit ? &scratch : nullptr);
                    if (!block) return std::unexpected(block.error());
                }
                const auto samples = config_.stream_orbit ? std::span(scratch.samples.get(),
                                                                      static_cast<std::size_t>(spp))
                                                          : orbit_samples_.subspan(slot, spp);
                const auto* layers = config_.stream_orbit ? scratch.foreground.get()
                                     : orbit_key_->volume ? &orbit_foreground_[slot]
                                                          : nullptr;
                if (reuse_orbit_) {
                    // A replayed map repeats the losses of the render that made it.
                    const auto failed = std::ranges::count(samples, OrbitCache::Sample::kFailed,
                                                           &OrbitCache::Sample::scale);
                    if (failed) failed_samples_.fetch_add(static_cast<std::uint64_t>(failed));
                    if (failed == spp) lost_pixels_.fetch_add(1);
                }
                PixelResult mean{};
                std::array<double, 3> exposure{};
                for (std::size_t i = 0; i < poses.size(); ++i) {
                    const auto& pose = poses[i];
                    if (i == 0 && !reuse_orbit_) {
                        mean = cache.pixels[0];
                    } else {
                        PixelResult sum{};
                        int valid = 0;
                        for (int j = 0; j < spp; ++j) {
                            if (IsStopping())
                                return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                                  "render cancelled");
                            if (samples[j].scale == OrbitCache::Sample::kFailed) continue;
                            PixelResult value;
                            if (!ResolveOrbitSample(samples[j], pose, value,
                                                    layers ? layers + j : nullptr,
                                                    colours ? &colours[j] : nullptr))
                                return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                                  "invalid cached radiance");
                            sum.r += value.r;
                            sum.g += value.g;
                            sum.b += value.b;
                            ++valid;
                        }
                        if (!std::isfinite(sum.r) || !std::isfinite(sum.g) || !std::isfinite(sum.b))
                            return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                              "non-finite accumulated radiance");
                        mean = MeanOfValidSamples(sum, valid);
                    }
                    if (!exposure_sum_.empty()) {
                        // The parent will normalize once after all groups.
                        // Do not round a partial shutter mean to binary32.
                        const auto index =
                            3 * (static_cast<std::size_t>(y - first_row_) * config_.width + x);
                        exposure_sum_[index] += pose.weight * mean.r;
                        exposure_sum_[index + 1] += pose.weight * mean.g;
                        exposure_sum_[index + 2] += pose.weight * mean.b;
                        continue;
                    }
                    if (i == 0) {
                        if (poses.size() == 1) break;
                        // A hold in sky orientation only needs repeated work
                        // for pixels containing evolving disk events.
                        if (std::ranges::none_of(samples, [&](const auto& event) {
                                if (event.scale > 0)
                                    return detail::PackedSkyFootprint::Opposite(event.sky.footprint)
                                               ? !stationary_opposite_sky_
                                               : !stationary_sky_;
                                return event.scale == OrbitCache::Sample::kDisk;
                            }))
                            break;
                    }
                    // Match RenderExposure: round the spatial mean to float
                    // before accumulating weighted temporal samples in double.
                    exposure[0] += pose.weight * mean.r;
                    exposure[1] += pose.weight * mean.g;
                    exposure[2] += pose.weight * mean.b;
                    if (i + 1 == poses.size())
                        mean = {static_cast<float>(exposure[0] / band.weight),
                                static_cast<float>(exposure[1] / band.weight),
                                static_cast<float>(exposure[2] / band.weight)};
                }
                pixels[output++] = mean.r;
                pixels[output++] = mean.g;
                pixels[output++] = mean.b;
                pixels[output++] = 1;
            }
        }
        return pixels;
    }
    const int edge = UsesPhysicalPointDetector() ? kPointDetectorBlockEdge : 1;
    // Walk block intersections rather than image rows so the bounded cache is
    // sufficient even at high SPP. Anchors always refer to the complete frame.
    const int first = first_row_ + tile.y;
    const int end = first + tile.height;
    for (int y = (first / edge) * edge; y < end; y += edge) {
        for (int x = (tile.x / edge) * edge; x < tile.x + tile.width; x += edge) {
            if (IsStopping())
                return base::Fail(base::ErrorDomain::kPhysics, "shade tile", "render cancelled");
            if (cache.x != x || cache.y != y) {
                auto block = ShadeBlock(x, y, std::min(edge, config_.width - x),
                                        std::min(edge, config_.height - y), tracer, cache);
                if (!block) return std::unexpected(block.error());
            }
            for (int py = std::max(y, first); py < std::min(y + edge, end); ++py) {
                for (int px = std::max(x, tile.x); px < std::min(x + edge, tile.x + tile.width);
                     ++px) {
                    const auto& pixel = cache.pixels[(py - y) * cache.width + px - x];
                    const auto index =
                        (static_cast<std::size_t>(py - first) * tile.width + px - tile.x) * 4;
                    pixels[index] = pixel.r;
                    pixels[index + 1] = pixel.g;
                    pixels[index + 2] = pixel.b;
                    pixels[index + 3] = 1;
                }
            }
        }
    }
    return pixels;
}

// =============================================================================
// Filtered point-source star field sampling (P3).
// =============================================================================
void RenderSession::SampleStarfieldPoints(const TraceResult& result, float& r, float& g,
                                          float& b) const {
    // Beam footprint on the sky. With ray bundles the tracer supplies the full
    // lensed ellipse; a pinhole (bundles off) samples at a fraction of the pixel
    // angular size, so a star pops in and out as the camera rotates (the flicker
    // the beam filter removes). Both ellipse axes are floored at the pixel size so
    // a pixel always integrates at least its own solid angle.
    constexpr float kPinholeFraction = 0.3f;  // Pinhole sigma as a fraction of a pixel.
    float pixel = static_cast<float>(pixel_angular_size_);
    float sigma_major;
    float sigma_minor;
    float orientation = 0.0f;
    if (config_.ray_bundles && result.beam.valid) {
        sigma_major = std::max(result.beam.footprint_major, pixel);
        sigma_minor = std::max(result.beam.footprint_minor, pixel);
        orientation = result.beam.orientation;
    } else {
        sigma_major = kPinholeFraction * pixel;
        sigma_minor = sigma_major;
    }

    const auto& d = result.final_direction;
    star_generator_->AccumulateThroughBeam(static_cast<float>(d(1)), static_cast<float>(d(2)),
                                           static_cast<float>(d(3)), sigma_major, sigma_minor,
                                           orientation, *star_index_, r, g, b);
}

}  // namespace sirius::render
