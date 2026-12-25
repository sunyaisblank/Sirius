// Physical pixel radiance for both serial and parallel session workers.
// This file owns source/disk sampling; session lifecycle and publication stay
// in render_session.cpp.

#include "sirius/core/camera_launch.h"
#include "sirius/core/constants.h"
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
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace sirius::render {

using backend::GeodesicTracer;
using backend::TraceResult;
using core::CameraRay;
using core::Vec4;
namespace math = core::constants::math;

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

bool RenderSession::StoreOrbitSky(OrbitCache::Sample& sample, const TraceResult& result) const {
    if (result.terminal_chart != TraceResult::TerminalChart::MetricNative) return false;
    const auto& d = result.final_direction;
    if (orbit_key_->metric == core::MetricId::MorrisThorne) {
        // The Ellis spatial metric is conformally Cartesian. The tracer
        // already applied the opposite sheet's radial reflection, which
        // commutes with rotating both its normal and the ray.
        const bool opposite = result.asymptotic_sheet == TraceResult::AsymptoticSheet::Opposite;
        if (opposite && orbit_key_->topology != WormholeTopology::TwoSheet) return false;
        sample.scale =
            opposite ? OrbitCache::Sample::kOppositeSheet : OrbitCache::Sample::kObserverSheet;
        const double norm = std::hypot(d(1), d(2), d(3));
        if (!(norm > 0) || !std::isfinite(norm)) return false;
        std::construct_at(&sample.ellis, std::array{d(1) / norm, d(2) / norm, d(3) / norm});
    } else if (orbit_key_->spherical) {
        const auto* family = dynamic_cast<const core::KerrSchildFamily*>(metric_.get());
        if (!family) return false;
        const auto frame =
            core::relativity::SphericalSkyFrame::FromEscape(result.final_position, d, *family);
        if (!frame) return false;
        sample.scale = frame->h;
        std::construct_at(&sample.sphere, frame->axes);
    } else {
        core::Metric4d metric;
        core::Tensor<core::Dual<double>, 4, 4, 4> derivatives;
        metric_->Evaluate(result.final_position, metric, derivatives);
        const auto frame = core::relativity::AxialSkyFrame::FromMetric(metric);
        if (!frame) return false;
        sample.scale = frame->scale;
        sample.sky = {{d(1), d(2), d(3)}, frame->shear};
    }
    return true;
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
    std::optional<Vec4> direction;
    if (orbit_key_->metric == core::MetricId::MorrisThorne) {
        const auto v = core::relativity::SphericalSkyFrame::RotateVector(
            sample.ellis, pose.tilt_cosine, pose.tilt_sine, pose.cosine, pose.sine, pose.roll);
        direction.emplace();
        for (int i = 0; i < 3; ++i) (*direction)(i + 1) = v[i];
    } else if (orbit_key_->spherical) {
        const core::relativity::SphericalSkyFrame frame{sample.scale, sample.sphere};
        direction =
            frame.Rotate(pose.tilt_cosine, pose.tilt_sine, pose.cosine, pose.sine, pose.roll);
    } else {
        const core::relativity::AxialSkyFrame frame{sample.sky.shear, sample.scale};
        direction = frame.Rotate(sample.sky.direction, pose.cosine, pose.sine);
    }
    if (!direction) return false;
    const bool opposite = orbit_key_->metric == core::MetricId::MorrisThorne &&
                          sample.scale == OrbitCache::Sample::kOppositeSheet;
    const auto& sky = opposite ? pose.opposite_sky : pose.sky;
    SampleStarfield(sky, *direction, pixel.r, pixel.g, pixel.b);
    if (layer) {
        const float transmission = std::exp(-layer->depth);
        pixel.r = pixel.r * transmission + layer->rgb[0];
        pixel.g = pixel.g * transmission + layer->rgb[1];
        pixel.b = pixel.b * transmission + layer->rgb[2];
    }
    return true;
}

RenderSession::PixelResult RenderSession::ShadeEscaped(const TraceResult& result) const {
    PixelResult px;
    if (config_.point_starfield && star_index_ && star_index_->Size() > 0) {
        SampleStarfieldPoints(result, px.r, px.g, px.b);
    } else {
        const auto& sky = result.asymptotic_sheet == TraceResult::AsymptoticSheet::Opposite
                              ? opposite_sky_
                              : sky_;
        SampleStarfield(sky, result.final_direction, px.r, px.g, px.b);
    }

    return px;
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
                if (IsStopping()) {
                    fail_sample("render cancelled");
                    return;
                }
                OrbitCache::Sample* slot = nullptr;
                OrbitCache::Foreground* layer = nullptr;
                if (scratch) {
                    slot = &scratch->samples[current_sample];
                    *slot = {};
                    if (scratch->foreground) {
                        layer = &scratch->foreground[current_sample];
                        *layer = {};
                    }
                } else if (orbit_) {
                    const auto pixel =
                        static_cast<std::size_t>(py_coord) * config_.width + px_coord;
                    const auto offset = pixel * config_.samples_per_pixel + current_sample;
                    slot = &orbit_samples_[offset];
                    if (orbit_key_->volume) layer = &orbit_foreground_[offset];
                }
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
                    fail_sample(std::format(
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
                            fail_sample("non-finite escaped direction");
                            return;
                        }
                    }
                }
                if (trace_result.volumetric_hit && !std::isfinite(trace_result.optical_depth)) {
                    fail_sample("non-finite optical depth");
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
                        if (!physical_point_detector) {
                            PixelResult esc;
                            if (slot) {
                                if (!StoreOrbitSky(*slot, trace_result))
                                    return fail_sample("invalid orbit sky frame");
                                if (layer && trace_result.volumetric_hit) {
                                    layer->depth = trace_result.optical_depth;
                                    for (int i = 0; i < 3; ++i)
                                        layer->rgb[i] = trace_result.volumetric_emission[i];
                                }
                                if (!ResolveOrbitSample(*slot, FirstOrbitPose(py_coord), esc,
                                                        layer))
                                    return fail_sample("invalid orbit sky projection");
                            } else {
                                esc = ShadeEscaped(trace_result);
                            }
                            sr = esc.r;
                            sg = esc.g;
                            sb = esc.b;
                        }
                        break;
                    }

                    case TraceResult::Outcome::MaxSteps:
                        // An unfinished ray has no terminal background to compose
                        // with accumulated volume emission, even if its producer
                        // omitted the numerical-failure flag.
                        fail_sample("ray work limit exhausted");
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
                // Cached escapes already composed the foreground during replay.
                if (trace_result.volumetric_hit && !(slot && slot->scale > 0)) {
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

                if (slot && slot->scale == 0) slot->rgb = {sr, sg, sb};
                if (!std::isfinite(sr) || !std::isfinite(sg) || !std::isfinite(sb)) {
                    fail_sample("non-finite sample radiance");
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
        const float inverse = 1.0f / static_cast<float>(spp);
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
                PixelResult mean{};
                std::array<double, 3> exposure{};
                for (std::size_t i = 0; i < poses.size(); ++i) {
                    const auto& pose = poses[i];
                    if (i == 0 && !reuse_orbit_) {
                        mean = cache.pixels[0];
                    } else {
                        PixelResult sum{};
                        for (int j = 0; j < spp; ++j) {
                            if (IsStopping())
                                return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                                  "render cancelled");
                            PixelResult value;
                            if (!ResolveOrbitSample(samples[j], pose, value,
                                                    layers ? layers + j : nullptr,
                                                    colours ? &colours[j] : nullptr))
                                return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                                  "invalid cached radiance");
                            sum.r += value.r;
                            sum.g += value.g;
                            sum.b += value.b;
                        }
                        if (!std::isfinite(sum.r) || !std::isfinite(sum.g) || !std::isfinite(sum.b))
                            return base::Fail(base::ErrorDomain::kPhysics, "resolve orbit",
                                              "non-finite accumulated radiance");
                        mean = {sum.r * inverse, sum.g * inverse, sum.b * inverse};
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
                                if (orbit_key_->metric == core::MetricId::MorrisThorne &&
                                    event.scale == OrbitCache::Sample::kOppositeSheet)
                                    return !stationary_opposite_sky_;
                                return event.scale == OrbitCache::Sample::kDisk ||
                                       (event.scale > 0 && !stationary_sky_);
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
// Starfield background sampling (equirectangular projection).
// =============================================================================
void RenderSession::SampleStarfield(const core::SkyOrientation& sky, const Vec4& ray, float& r,
                                    float& g, float& b) const {
    if (!starfield_ || !starfield_->pixels_) {
        SIRIUS_ASSERT(starfield_ && starfield_->pixels_);
        r = g = b = 0.0f;
        return;
    }

    const float gain = sky.Gain();
    if (gain == 0) {
        r = g = b = 0;
        return;
    }
    const auto direction = sky.TextureDirection(ray);
    // Direction is Cartesian (x, y, z) from the geodesic tracer.
    double dx = direction(1);
    double dy = direction(2);
    double dz = direction(3);

    double len = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (len < 1e-10) {
        SIRIUS_ASSERT(len >= 1e-10);
        r = g = b = 0.0f;
        return;
    }

    dx /= len;
    dy /= len;
    dz /= len;

    // Spherical coordinates: theta 0 at +Z to pi at -Z; phi 0 at +X toward +Y.
    double theta = std::acos(std::clamp(dz, -1.0, 1.0));
    double phi = std::atan2(dy, dx);
    if (phi < 0) phi += math::kTwoPi;

    double u = phi / math::kTwoPi;
    double v = theta / math::kPi;

    double px = u * (starfield_->width_ - 1);
    double py = v * (starfield_->height_ - 1);

    // Both coordinates are nonnegative, so truncation is floor.
    int x0 = static_cast<int>(px);
    int y0 = static_cast<int>(py);
    int x1 = std::min(x0 + 1, starfield_->width_ - 1);
    int y1 = std::min(y0 + 1, starfield_->height_ - 1);

    double fx = px - x0;
    double fy = py - y0;

    // Filter RGBA together so a packed load and arithmetic can cover
    // all colour channels. Alpha is discarded after interpolation.
    const auto* pixels = starfield_->pixels_.get();
    const auto fetch = [&](int x, int y) {
        const auto* texel = pixels + (static_cast<std::size_t>(y) * starfield_->width_ + x) * 4;
        return detail::DecodeSkyTexel(std::span<const unsigned char, 4>(texel, 4));
    };
    const auto c00 = fetch(x0, y0), c10 = fetch(x1, y0);
    const auto c01 = fetch(x0, y1), c11 = fetch(x1, y1);
    float w00 = static_cast<float>((1.0 - fx) * (1.0 - fy));
    float w10 = static_cast<float>(fx * (1.0 - fy));
    float w01 = static_cast<float>((1.0 - fx) * fy);
    float w11 = static_cast<float>(fx * fy);

    std::array<float, 4> rgba;
    for (int i = 0; i < 4; ++i)
        rgba[i] = (c00[i] * w00 + c10[i] * w10 + c01[i] * w01 + c11[i] * w11) * gain;
    r = rgba[0];
    g = rgba[1];
    b = rgba[2];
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
