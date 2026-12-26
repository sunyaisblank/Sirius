#pragma once

// Geodesic ray tracer for batch rendering: wraps the core RK45 geodesic
// integrator, converts camera rays from Boyer-Lindquist into Kerr-Schild
// Cartesian, and classifies each ray's termination (escape, horizon, disk hit).
// Ported from GTRC001A.h.
//
// Traces null geodesics d^2 x^mu/dlambda^2 + Gamma^mu_ab (dx^a/dlambda)
// (dx^b/dlambda) = 0 under the null constraint g_mu_nu k^mu k^nu = 0. The camera
// generates rays in BL coordinates; integration runs in Kerr-Schild Cartesian,
// and this class owns the transformation. Reference for the photon-orbit and
// image-order machinery: Bardeen, Press & Teukolsky (1972); Gralla, Lupsasca &
// Marrone (2020).

#include "sirius/backend/trace_step_executor.h"
#include "sirius/core/camera.h"
#include "sirius/core/camera_launch.h"
#include "sirius/core/coordinates.h"
#include "sirius/core/disk/disk_defaults.h"
#include "sirius/core/disk/novikov_thorne_disk.h"
#include "sirius/core/disk/turbulence.h"
#include "sirius/core/disk/volumetric_disk.h"
#include "sirius/core/geodesic_integrator.h"
#include "sirius/core/kerr_infinity.h"
#include "sirius/core/metrics/metric.h"
#include "sirius/core/metrics/outgoing_kerr_schild.h"
#include "sirius/core/metrics/registry.h"
#include "sirius/core/observer_frame.h"
#include "sirius/core/polarisation/walker_penrose.h"
#include "sirius/core/relativistic_transfer.h"
#include "sirius/core/source_sky_map.h"
#include "sirius/core/spectral/colour_modes.h"
#include "sirius/core/tensor.h"

#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <utility>

namespace sirius::backend {

enum class DiskTemperatureModel {
    NovikovThorne,
    ShakuraSunyaev,
};

// Outcome and per-ray data produced by a trace.
struct TraceResult {
    // Ray termination classification.
    enum class Outcome {
        Escaped,  // Escaped to infinity (sample background).
        Horizon,  // Captured by the black hole.
        Throat,   // Reached the explicit dark one-sheet Ellis boundary.
        DiskHit,  // Intersected the accretion disk.
        MaxSteps  // Terminated at the step limit.
    };

    enum class AsymptoticSheet {
        Observer,
        Opposite,
    };

    Outcome outcome = Outcome::MaxSteps;
    // Valid for Escaped. Non-wormhole and one-sheet escapes remain on the
    // observer end; a traversing Ellis ray names the opposite end explicitly.
    AsymptoticSheet asymptotic_sheet = AsymptoticSheet::Observer;

    // Terminal event/state position for every outcome. final_direction is the
    // Eulerian sky direction and is valid only for Escaped.
    sirius::core::Vec4 final_position;
    sirius::core::Vec4 final_direction;
    // Coordinate four-tangent in the same terminal chart as final_position.
    // Available after a represented launch when the retained terminal state
    // is finite, including a retained state on numerical failure. Absence
    // means no finite initialized state is available; presence is not success.
    std::optional<sirius::core::Vec4> final_tangent;

    // Disk-hit data (valid for DiskHit).
    float disk_radius = 0.0f;
    float disk_temperature = 0.0f;
    float disk_phi = 0.0f;

    // Exact first-crossing frequency transfers. full_disk_redshift uses the
    // circular geodesic emitter; zamo_disk_redshift is the locally non-rotating
    // diagnostic branch selected when orbital Doppler transfer is suppressed.
    float full_disk_redshift = 1.0f;
    float zamo_disk_redshift = 1.0f;

    // Diagnostics.
    int steps_taken = 0;
    unsigned spherical_terminal_panels = 0;
    bool spherical_terminal_turn = false;
    std::uint64_t central_stages = 0;
    std::uint64_t variation_stages = 0;
    std::uint64_t variation_metric_evaluations = 0;
    sirius::core::CoupledStepFailure coupled_failure = sirius::core::CoupledStepFailure::None;
    float redshift = 1.0f;
    bool numerical_failure = false;
    // Cancellation has no physical outcome and publishes no partial ray data.
    bool cancelled = false;
    // Exterior terminal events retain the public ingoing chart. A past-horizon
    // event has no finite ingoing coordinates and is published in the outgoing
    // chart in which its accepted trajectory and coupled state were advanced.
    enum class TerminalChart { MetricNative, OutgoingKerrSchild };
    TerminalChart terminal_chart = TerminalChart::MetricNative;
    // Non-zero when the core integrator declined a trajectory before a
    // physical trace boundary was reached.
    int integrator_termination = 0;
    // Affine distance from the launch event to the published terminal event in
    // the camera-frequency normalisation used by the live integrator. Coupled
    // transport (Jacobi, polarisation, and volume) consumes this same interval.
    double affine_length = 0.0;

    // Exact minimum Kerr-Schild chart radius reached by the accepted samples.
    float min_radius = 1e10f;

    // An optically thick thin disk terminates the ray at its nearest crossing.
    static constexpr int kMaxDiskCrossings = 1;

    // Per-intersection disk crossing data.
    struct DiskCrossing {
        float r = 0.0f;
        float phi = 0.0f;
        float temperature = 0.0f;
        float redshift = 1.0f;
        float full_redshift = 1.0f;
        float zamo_redshift = 1.0f;
        float emission_cosine = 1.0f;
        int crossing_index = 0;
        bool valid = false;
        // Semi-infinite pure electron-scattering atmosphere, expressed in the
        // observer's transported screen basis. Valid only when the tracer's
        // polarisation path was enabled.
        float polarisation_evpa = 0.0f;
        float polarisation_degree = 0.0f;
        float polarisation_intensity_scale = 0.0f;
        bool polarisation_valid = false;
    };

    std::array<DiskCrossing, kMaxDiskCrossings> disk_crossings{};
    int num_disk_crossings = 0;

    // Volumetric disk accumulation (ray marching through a 3D disk).
    std::array<float, 3> volumetric_emission{};
    float optical_depth = 0.0f;
    // Observer-normalised affine length over samples containing extinction.
    float volumetric_affine_length = 0.0f;
    bool volumetric_hit = false;

    // Ray-bundle footprint (P2): the beam ellipse the geodesic-deviation solution
    // produces at escape or disk-hit, DNGR's distinguishing technique (James et
    // al. 2015, CQG 32 065001, section 3 and appendix B). Populated only when the
    // tracer runs with ray bundles enabled; otherwise valid stays false and the
    // point-sampled behaviour is unchanged. The ellipse describes physical
    // displacement in the terminal observer's screen, in geometric length units.
    struct Beam {
        bool valid = false;
        float semi_major = 0.0f;       // Physical screen semi-major axis [length].
        float semi_minor = 0.0f;       // Physical screen semi-minor axis [length].
        float orientation = 0.0f;      // Position angle of the major axis [rad].
        float area_ratio = 1.0f;       // Screen determinant / squared bundle seed.
        float magnification = 1.0f;    // Reciprocal area_ratio; an area diagnostic.
        float transverse_area = 0.0f;  // Absolute screen determinant [length^2].
        // Legacy angular footprint on the celestial sphere (radians), used by
        // the ellipse star filter (P3): screen extent divided by terminal
        // Cartesian coordinate radius. This is not the measured angular map.
        // Source-footprint interpretation requires an escaped point-source
        // bundle; captured rays retain only a radius-normalised diagnostic.
        float footprint_major = 0.0f;
        float footprint_minor = 0.0f;
        // Derivative of the measured source direction at the localized finite
        // outer event, per unit launch angle. This is distinct from physical
        // displacement/area diagnostics above and is not an infinity limit.
        // Canonical angular map, independent of physical bundle output mode.
        std::optional<sirius::core::relativity::SourceSkyAngularMap> finite_source_map;
        // Infinity transfer for the canonical vacuum Kerr angular map. The existing
        // point filter still uses the finite footprint until detector-response
        // integration is migrated. A declined diagnostic is explicit; it must
        // become a render failure/refinement request when that consumer moves.
        std::optional<sirius::core::relativity::KerrInfinityResult> infinity_source_map;
        std::optional<sirius::core::relativity::KerrInfinityFailure> infinity_source_failure;
    };

    Beam beam;
};

// Termination, disk, and integration parameters for the tracer.
struct TracerConfig {
    // Termination.
    float escape_radius = 100.0f;
    // A finite causal boundary is an absorbing event, not an asymptotic-radius
    // heuristic. Its terminal state is localised on the accepted segment.
    bool finite_causal_boundary = false;
    // Kerr-Schild is horizon penetrating: the physical event horizon is the
    // capture boundary. Tests may opt into a larger diagnostic surface.
    float horizon_factor = 1.0f;
    int max_steps = 5000;
    sirius::core::WormholeTopology wormhole_topology =
        sirius::core::WormholeTopology::OneSheetCapture;

    // Thin accretion disk.
    bool enable_disk = true;
    // Keep the declared Page--Thorne edge in double precision.  In
    // particular, converting an exactly computed Kerr ISCO through float can
    // round it below the stable-orbit boundary and make an otherwise valid
    // disk fail its own constructor precondition.
    double disk_inner = 6.0;  // ISCO for Schwarzschild = 6M.
    double disk_outer = core::kDefaultDiskOuterM;
    // Dimensionless radial-profile scale at 1.5 times the inner edge;
    // disk_temperature_scale_kelvin carries the corresponding physical scale.
    // A zero-torque edge itself has zero temperature.
    float disk_temperature_inner = 1.0f;
    // Physical scale used only by volumetric colour synthesis. Thin-disk
    // display colouring is owned by the render session after the trace.
    float disk_temperature_scale_kelvin = 30000.0f;
    sirius::core::color_modes::Mode color_mode = sirius::core::color_modes::Mode::TrueColor;
    DiskTemperatureModel disk_temperature_model = DiskTemperatureModel::NovikovThorne;

    // Optional strong-field integration cap for accuracy-critical probes. When
    // both values are positive, only steps inside the named radius are capped;
    // asymptotic travel retains the ordinary adaptive maximum so escape remains
    // reachable within max_steps.
    float strong_field_radius = 0.0f;
    float strong_field_max_step = 0.0f;

    // Doppler transfer toggle (P4). True (the physical default) uses the
    // circular-emitter invariant frequency. False substitutes the exact ZAMO
    // branch as an explicitly nonphysical frame-dragging/gravitational
    // diagnostic inspired by the film treatment (James et al. 2015, section 5).
    bool doppler_beaming = true;

    // Physical beam output (P2). Kerr-family acceptance always monitors the
    // same four canonical columns; this flag selects publication of the
    // requested two-column ellipse without changing the central trajectory.
    // Other metric families retain their optional Jacobi transport.
    // bundle_angular_size is the half-extent seed: geometric length for a
    // parallel bundle, angular spread in radians for a point-source bundle.
    // It cancels in area_ratio and only sets the ellipse's absolute scale.
    bool enable_ray_bundles = false;
    float bundle_angular_size = 1.0e-3f;

    // With physical camera phase-space data, false selects its two pupil
    // columns (zero for a pinhole); true selects its two film/angular columns.
    // Without that data, false initializes a parallel bundle (xi = transverse
    // pair, D xi / d lambda = 0), matching the oracle's BeamStateD. True
    // initializes a point-source bundle (xi = 0, D xi / d lambda = transverse pair), whose
    // transverse extent divided by terminal coordinate radius supplies the
    // legacy celestial-sphere footprint. The source maps above separately
    // measure angular lensing; point-source area_ratio is not dimensionless
    // lensing magnification (even in flat space it grows as affine length^2).
    bool bundle_point_source = false;

    // E2: transport an observer screen basis along the ray and project the
    // disk's semi-infinite pure electron-scattering atmosphere into it at the
    // observer-nearest thin-disk crossing. Off by default so ordinary renders
    // pay no transport cost.
    bool enable_polarisation = false;

    // Volumetric disk.
    bool enable_volumetric = false;
    float volumetric_scale_height_ratio = 0.1f;
    float volumetric_flare_power = 0.25f;
    float volumetric_tau_midplane = 10.0f;
    int volumetric_samples = 32;
    float volumetric_tau_max = 10.0f;
    bool enable_turbulence = false;
    sirius::core::TurbulenceConfig turbulence;

    // Integration (core RK45 configuration).
    sirius::core::IntegratorConfig integrator;

    TracerConfig() {
        integrator = sirius::core::Geodesic::GetDefaultConfig();
        integrator.abs_tolerance = 1e-6f;
        integrator.rel_tolerance = 1e-6f;
        integrator.min_step = 1e-6f;
        integrator.max_step = 0.1f;
        integrator.initial_step = 0.01f;
    }
};

// Complete domain of the low-level CPU tracer request. The session boundary
// validates its higher-level scene independently; direct typed callers must
// receive the same fail-closed treatment instead of relying on that adapter.
[[nodiscard]] inline bool IsRepresentedTracerConfig(const TracerConfig& config) noexcept {
    const auto finite = [](auto value) { return std::isfinite(value); };
    const TracerConfig defaults;

    if (!finite(config.escape_radius) || config.escape_radius <= 0.0f ||
        config.escape_radius > 1.0e9f || !finite(config.horizon_factor) ||
        config.horizon_factor < 1.0f || config.horizon_factor > 2.0f || config.max_steps < 1 ||
        config.max_steps > 10000000 ||
        !sirius::core::IsRepresentedIntegratorConfig(config.integrator) ||
        !sirius::core::IsRepresentedTurbulenceConfig(config.turbulence)) {
        return false;
    }

    switch (config.disk_temperature_model) {
        case DiskTemperatureModel::NovikovThorne:
        case DiskTemperatureModel::ShakuraSunyaev:
            break;
        default:
            return false;
    }
    switch (config.color_mode) {
        case sirius::core::color_modes::Mode::TrueColor:
        case sirius::core::color_modes::Mode::TemperatureMap:
        case sirius::core::color_modes::Mode::RedshiftMap:
        case sirius::core::color_modes::Mode::Polarisation:
        case sirius::core::color_modes::Mode::Bolometric:
            break;
        default:
            return false;
    }
    switch (config.wormhole_topology) {
        case sirius::core::WormholeTopology::OneSheetCapture:
        case sirius::core::WormholeTopology::TwoSheet:
            break;
        default:
            return false;
    }

    if (!finite(config.disk_inner) || config.disk_inner <= 0.0f || !finite(config.disk_outer) ||
        config.disk_outer <= config.disk_inner || !finite(config.disk_temperature_inner) ||
        config.disk_temperature_inner <= 0.0f || config.disk_temperature_inner > 1.0e8f ||
        !finite(config.disk_temperature_scale_kelvin) ||
        config.disk_temperature_scale_kelvin < 100.0f ||
        config.disk_temperature_scale_kelvin > 1.0e8f) {
        return false;
    }
    if (!config.enable_disk &&
        (config.disk_inner != defaults.disk_inner || config.disk_outer != defaults.disk_outer ||
         config.disk_temperature_inner != defaults.disk_temperature_inner ||
         config.disk_temperature_scale_kelvin != defaults.disk_temperature_scale_kelvin ||
         config.disk_temperature_model != defaults.disk_temperature_model ||
         config.color_mode != defaults.color_mode || !config.doppler_beaming ||
         config.enable_polarisation || config.enable_volumetric)) {
        return false;
    }

    const bool no_strong_field_cap =
        config.strong_field_radius == 0.0f && config.strong_field_max_step == 0.0f;
    const bool represented_strong_field_cap =
        finite(config.strong_field_radius) && config.strong_field_radius > 0.0f &&
        config.strong_field_radius < config.escape_radius && finite(config.strong_field_max_step) &&
        config.strong_field_max_step >= config.integrator.min_step &&
        config.strong_field_max_step <= config.integrator.max_step;
    if (!no_strong_field_cap && !represented_strong_field_cap) return false;

    if (!finite(config.bundle_angular_size) || config.bundle_angular_size <= 0.0f ||
        config.bundle_angular_size > 0.1f) {
        return false;
    }
    if (!config.enable_ray_bundles && (config.bundle_angular_size != defaults.bundle_angular_size ||
                                       config.bundle_point_source)) {
        return false;
    }

    if (!finite(config.volumetric_scale_height_ratio) ||
        config.volumetric_scale_height_ratio < 0.01f ||
        config.volumetric_scale_height_ratio > 0.5f || !finite(config.volumetric_flare_power) ||
        config.volumetric_flare_power < -2.0f || config.volumetric_flare_power > 4.0f ||
        !finite(config.volumetric_tau_midplane) || config.volumetric_tau_midplane < 0.0f ||
        config.volumetric_tau_midplane > 1.0e6f || config.volumetric_samples < 1 ||
        config.volumetric_samples > 4096 || !finite(config.volumetric_tau_max) ||
        config.volumetric_tau_max <= 0.0f || config.volumetric_tau_max > 1.0e6f) {
        return false;
    }
    if (!config.enable_volumetric &&
        (config.volumetric_scale_height_ratio != defaults.volumetric_scale_height_ratio ||
         config.volumetric_flare_power != defaults.volumetric_flare_power ||
         config.volumetric_tau_midplane != defaults.volumetric_tau_midplane ||
         config.volumetric_samples != defaults.volumetric_samples ||
         config.volumetric_tau_max != defaults.volumetric_tau_max ||
         config.disk_temperature_scale_kelvin != defaults.disk_temperature_scale_kelvin ||
         config.color_mode != defaults.color_mode || config.enable_turbulence)) {
        return false;
    }
    if (config.enable_turbulence && !config.enable_volumetric) return false;
    if (!config.enable_turbulence && config.turbulence != defaults.turbulence) return false;
    if (config.enable_polarisation && (!config.enable_disk || config.enable_volumetric))
        return false;
    if (config.enable_volumetric &&
        config.color_mode == sirius::core::color_modes::Mode::Polarisation) {
        return false;
    }
    return true;
}

// Traces camera rays through a spacetime and reports each ray's fate.
class GeodesicTracer {
  public:
    // Construct with a metric (must outlive the tracer) and configuration.
    GeodesicTracer(sirius::core::IMetric* metric, const TracerConfig& config);

    ~GeodesicTracer() = default;

    // Project a metric-native escape event onto the same fixed-axis sky as Trace.
    // `frequency` receives the ray frequency seen by the Eulerian observer there.
    static std::optional<sirius::core::Vec4> ProjectTerminalSky(sirius::core::IMetric& metric,
                                                                const sirius::core::Vec4& position,
                                                                const sirius::core::Vec4& tangent,
                                                                double* frequency = nullptr);

    // Trace one camera ray (BL origin, BL-basis direction). Postcondition:
    // result.outcome describes the termination condition.
    TraceResult Trace(const sirius::core::CameraRay& camera_ray);

    // CPU image-only Kerr volume transfer. Publishes radiance, opacity,
    // and terminal sky data, not a full trajectory or horizon event.
    // Decline requests an ordinary trace of the original camera ray.
    std::optional<TraceResult> TraceKerrVolumeImage(const sirius::core::Vec4& position,
                                                    const sirius::core::Vec4& tangent);

    // Shade a first opaque uncharged Kerr event supplied in ingoing
    // coordinates, with past tangent normalised to unit camera frequency.
    std::optional<TraceResult::DiskCrossing> SampleKerrDisk(const sirius::core::Vec4& position,
                                                            const sirius::core::Vec4& tangent);

    std::optional<TraceResult::DiskCrossing> SampleSchwarzschildDisk(
        const sirius::core::Vec4& position, const sirius::core::Vec4& tangent) {
        const auto* family = dynamic_cast<const sirius::core::KerrSchildFamily*>(metric_);
        if (!family || family->GetParams().a != 0) return {};
        return SampleKerrDisk(position, tangent);
    }

    // An empty result certifies capture with no intervening source radiance.
    // Other rays
    // retain the ordinary trace, including cancellation and error state.
    std::optional<TraceResult> TraceImageRay(const sirius::core::CameraRay& camera_ray);

    // Detector probes consume visibility, transmission and the source map at
    // infinity. Vacuum Kerr probes may finish at an earlier accepted outward
    // event once the radial continuation proves no intervening turning point.
    // All disk/volume support must lie behind that event. final_position and
    // finite_source_map then describe the handoff, not the configured sphere.
    // Other metrics and declined handoffs retain the ordinary tracing path.
    TraceResult TracePointSource(const sirius::core::CameraRay& camera_ray);

    // An empty result certifies a dark vacuum detector sample. Other results
    // carry the usual traced state or error, including cancellation.
    std::optional<TraceResult> TraceDetectorRay(const sirius::core::CameraRay& camera_ray,
                                                const DetectorLaunchFrame* pupil = nullptr);

    [[nodiscard]] std::optional<DetectorLaunchFrame> PrepareDetectorPupil(
        const sirius::core::CameraRay& pupil);
    // Certify every ray in a continuous film rectangle at one fixed pupil.
    [[nodiscard]] bool CertifyFixedPupilDetectorRegion(
        sirius::core::LensType, const sirius::core::CameraConfig&, const DetectorLaunchFrame&,
        const std::array<DetectorLaunchFrame::Range, 2>& film_bounds, unsigned splits = 4);

    // Non-owning; the executor must outlive this tracer and any active trace.
    void SetStepExecutor(TraceStepExecutor* executor) { step_executor_ = executor; }
    // Configure before tracing. The owner supplies a thread-safe predicate.
    void SetCancellationCallback(std::function<bool()> callback) {
        should_cancel_ = std::move(callback);
    }
    // Optional synchronous diagnostics, configured before tracing. Receives
    // immutable copies of the actual committed basis in its current chart;
    // the callback must not mutate the tracer or retain references to samples.
    using PolarisationObserver = std::function<void(
        const std::array<sirius::core::PolarisedRay, 2>&, TraceResult::TerminalChart)>;
    void SetPolarisationObserver(PolarisationObserver observer) {
        polarisation_observer_ = std::move(observer);
    }

    void SetConfig(const TracerConfig& config) {
        SIRIUS_PRE(IsRepresentedTracerConfig(config));
        SIRIUS_PRE(config.wormhole_topology != sirius::core::WormholeTopology::TwoSheet ||
                   metric_->IsotropicEllisThroatRadius().has_value());
        config_ = config;
        // The Page-Thorne authority owns the configured radial support and
        // zero-torque edge, so no cached profile may survive a new request.
        page_thorne_disk_.reset();
    }
    const TracerConfig& GetConfig() const { return config_; }
    void SetMetric(sirius::core::IMetric* metric) {
        SIRIUS_PRE(metric != nullptr);
        SIRIUS_PRE(config_.wormhole_topology != sirius::core::WormholeTopology::TwoSheet ||
                   metric->IsotropicEllisThroatRadius().has_value());
        metric_ = metric;
    }

    // Geodesic-deviation (tidal) acceleration a^mu = -R^mu_nu_rho_sigma k^nu
    // xi^rho k^sigma in the tracer's Kerr-Schild Cartesian chart (P2). Exposed so
    // the beam physics can be validated against the oracle's analytic
    // Boyer-Lindquist Riemann tensor at a matched event: the contraction is a
    // genuine vector, so its metric-invariant magnitude is chart-independent.
    sirius::core::Vec4 TidalAcceleration(const sirius::core::Vec4& pos, const sirius::core::Vec4& k,
                                         const sirius::core::Vec4& xi);

    // Kretschmann scalar K = R_mu_nu_rho_sig R^mu_nu_rho_sig from the same
    // Cartesian Riemann the bundle rides on. A coordinate invariant, so it equals
    // the analytic value (48 M^2 / r^6 for Schwarzschild), which pins the
    // finite-differenced curvature against a chart-independent ground truth.
    double KretschmannScalar(const sirius::core::Vec4& pos);

  private:
    sirius::core::IMetric* metric_;
    TracerConfig config_;
    TraceStepExecutor* step_executor_ = nullptr;
    std::function<bool()> should_cancel_;
    PolarisationObserver polarisation_observer_;
    const sirius::core::OutgoingKerrSchild* outgoing_chart_ = nullptr;
    TraceResult TraceTo(const sirius::core::CameraRay& camera_ray, bool allow_infinity_handoff,
                        bool* detector_capture = nullptr,
                        const DetectorCameraLaunch* detector_launch = nullptr);
    TraceResult TraceInCurrentChart(const sirius::core::CameraRay& camera_ray,
                                    bool allow_infinity_handoff, bool* detector_capture,
                                    const DetectorCameraLaunch* detector_launch);

    // Metric parameters cached once per trace.
    double cached_m_ = 1.0;
    double cached_a_ = 0.0;  // a/M.
    std::shared_ptr<sirius::core::AccretionDiskD> page_thorne_disk_;
    double page_thorne_reference_temperature_ = 0.0;
    double page_thorne_cached_m_ = -1.0;
    double page_thorne_cached_a_ = -2.0;

    void CacheMetricParameters();

    // Convert a camera ray (BL) into a Cartesian Lightray, normalised to null,
    // and return the same metric-orthonormal camera frame used for launch.
    sirius::core::Lightray InitializeLightray(const sirius::core::CameraRay& camera_ray,
                                              sirius::core::relativity::ObserverFrame* launch_frame,
                                              sirius::core::GeodesicVariations* launch_variations,
                                              bool* detector_capture,
                                              const DetectorCameraLaunch* detector_launch);

    // Whether an accepted central-ray segment crosses the equatorial disk.
    // Solves z(lambda)=0 on the cubic Hermite segment and returns the crossing
    // event, tangent, affine fraction, radius, and azimuth.
    bool FindDiskIntersection(
        const sirius::core::Vec4& start_position, const sirius::core::Vec4& start_tangent,
        const sirius::core::Vec4& end_position, const sirius::core::Vec4& end_tangent,
        double d_lambda, float& intersection_r, float& intersection_phi,
        double& intersection_fraction, sirius::core::Vec4& intersection_position,
        sirius::core::Vec4& intersection_tangent, bool* transverse_event = nullptr,
        const sirius::core::Vec4* increment = nullptr);
    bool FindDiskIntersection(const sirius::core::DopriPositionSegment& segment,
                              float& intersection_r, float& intersection_phi,
                              double& intersection_fraction,
                              sirius::core::Vec4& intersection_position,
                              sirius::core::Vec4& intersection_tangent, bool* transverse_event);

    // Novikov-Thorne thin-disk temperature T(r) ~ r^(-3/4) normalised at the edge.
    float ComputeDiskTemperature(float r);

    // Whether any ray component is NaN/Inf.
    bool HasInvalidState(const sirius::core::Lightray& ray);

    struct DiskFrequencySample {
        sirius::core::relativity::KerrDiskFrequencyTransfer transfer;
        float emission_cosine = 1.0f;
    };

    // Invariant g-factor (gravitational, frame-dragging, and orbital Doppler)
    // for disk emission; intensity ~ g^4. The observer frequency and the
    // photon's Killing quantities retain one affine scaling end to end.
    DiskFrequencySample ComputeDiskFrequencySample(float r, float cartesian_phi,
                                                   const sirius::core::Vec4& ray_vel,
                                                   float observer_frequency);
    void SetDiskFrequencyTransfer(float r, float phi, const sirius::core::Vec4& ray_vel,
                                  float observer_frequency, TraceResult& result,
                                  TraceResult::DiskCrossing& crossing);

    // Keplerian angular velocity Omega(r) for the Kerr prograde orbit.
    float ComputeOrbitalVelocity(float r);

    // Volumetric disk helpers.
    bool IsInVolumetricDisk(float r, float z);
    float ComputeScaleHeight(float r);
    float ComputeVolumetricOpacityDensity(float r, float z, float phi);
    float ComputeVolumetricTemperature(float r, float z);
    bool AccumulateVolumetricEmission(const sirius::core::Vec4& entry_velocity,
                                      const sirius::core::Vec4& exit_velocity, double affine_length,
                                      float observer_frequency, const sirius::core::Vec4& entry_pos,
                                      const sirius::core::Vec4& exit_pos, TraceResult& result,
                                      const sirius::core::DopriPositionSegment* curve = nullptr);

    // --- Ray-bundle (geodesic deviation) machinery (P2) ----------------------
    // A parallel bundle carried alongside the central ray: two deviation vectors
    // xi and their covariant derivatives V = D xi / d lambda, integrated by the
    // Jacobi equation D^2 xi^mu / d lambda^2 = -R^mu_nu_rho_sigma k^nu xi^rho
    // k^sigma (MTW eq 11.10; James et al. 2015 appendix B).
    struct RayBundle {
        sirius::core::Vec4 xi[2];  // Deviation vectors.
        sirius::core::Vec4 V[2];   // Covariant derivatives D xi / d lambda.
    };

    // Christoffel Gamma^mu_nu_rho in the tracer's Kerr-Schild Cartesian chart,
    // from the metric's analytic derivatives (single authority, no re-derivation).
    void ComputeChristoffelCart(const sirius::core::Vec4& pos, double Gamma[4][4][4]);

    // Riemann R^mu_nu_rho_sigma by fourth-order centred differences of the
    // Christoffels in the current trace chart, so k, xi, and R never mix charts.
    // The CPU stencil is preflighted against the metric domain; an unavailable
    // finite, distinct stencil returns non-finite curvature for explicit decline.
    void ComputeRiemannCart(const sirius::core::Vec4& pos, double R[4][4][4][4]);

    // Initialise in the observer's Sachs screen, not a Euclidean chart plane.
    void InitBundle(const std::array<sirius::core::Vec4, 2>& launch_screen,
                    RayBundle& bundle) const;

    // Advance the bundle by one accepted affine step. RK4 evaluates connection
    // and curvature at its own start/midpoint/end stages; a cubic Hermite
    // interpolant of the accepted central ray supplies the midpoint event and
    // tangent without introducing a second geodesic authority.
    bool StepBundle(const sirius::core::Vec4& start_position,
                    const sirius::core::Vec4& start_tangent, const sirius::core::Vec4& end_position,
                    const sirius::core::Vec4& end_tangent, double d_lambda, RayBundle& bundle);

    // Extract the beam ellipse (semi-axes, orientation, magnification) from the
    // final bundle, projected onto the plane transverse to the ray direction; the
    // terminal coordinate radius normalises the legacy angular footprint.
    bool FinaliseBundle(const RayBundle& bundle, const sirius::core::Vec4& position,
                        const sirius::core::Vec4& k, TraceResult::Beam& out) const;

    // --- Polarisation transport (E2) -----------------------------------------
    struct PolarisationFrame {
        sirius::core::PolarisedRay reference;
        sirius::core::PolarisedRay perpendicular;
    };

    void InitPolarisationFrame(const sirius::core::Lightray& ray,
                               const std::array<sirius::core::Vec4, 2>& launch_screen,
                               PolarisationFrame& frame);
    void AdvancePolarisationFrame(PolarisationFrame& frame, const sirius::core::Vec4& end_position,
                                  const sirius::core::Vec4& end_tangent, double d_lambda,
                                  const sirius::core::CoupledSegmentSample* midpoint = nullptr);
    bool ReconditionPolarisationFrame(PolarisationFrame& frame, const sirius::core::Vec4& position,
                                      const sirius::core::Vec4& velocity);
    void SetDiskPolarisation(const PolarisationFrame& frame, TraceResult::DiskCrossing& crossing);
};

// ---- Inline implementations -------------------------------------------------

inline GeodesicTracer::GeodesicTracer(sirius::core::IMetric* metric, const TracerConfig& config)
    : metric_(metric), config_(config) {
    SIRIUS_PRE(metric != nullptr);
    SIRIUS_PRE(IsRepresentedTracerConfig(config));
    SIRIUS_PRE(config.wormhole_topology != sirius::core::WormholeTopology::TwoSheet ||
               metric->IsotropicEllisThroatRadius().has_value());
}

inline void GeodesicTracer::CacheMetricParameters() {
    const auto& params = metric_->GetParameters();
    cached_m_ = params.count("mass") ? params.at("mass").value : 1.0;
    cached_a_ = params.count("spin") ? params.at("spin").value : 0.0;
    if (!config_.enable_disk ||
        config_.disk_temperature_model != DiskTemperatureModel::NovikovThorne || cached_m_ <= 0.0) {
        page_thorne_disk_.reset();
        page_thorne_reference_temperature_ = 0.0;
        page_thorne_cached_m_ = cached_m_;
        page_thorne_cached_a_ = cached_a_;
        return;
    }
    if (page_thorne_disk_ == nullptr || cached_m_ != page_thorne_cached_m_ ||
        cached_a_ != page_thorne_cached_a_) {
        sirius::core::AccretionDiskD::Config disk_config;
        // Only the dimensionless Page-Thorne radial shape is consumed below;
        // its physical flux amplitude is divided out at the reference radius.
        // Fixing M=1 makes that normalisation explicit and prevents the chart's
        // geometric mass scale from masquerading as a solar-mass input.
        disk_config.M = 1.0;
        disk_config.a_star = cached_a_;
        disk_config.r_inner = config_.disk_inner / cached_m_;
        disk_config.r_outer =
            std::max(500.0, static_cast<double>(config_.disk_outer) / std::max(cached_m_, 0.1));
        page_thorne_disk_ = std::make_shared<sirius::core::AccretionDiskD>(disk_config);
        const double reference_radius =
            sirius::core::constants::disk::kTemperatureReferenceRadiusRatio *
            page_thorne_disk_->InnerRadius();
        page_thorne_reference_temperature_ = page_thorne_disk_->Temperature(reference_radius);
        page_thorne_cached_m_ = cached_m_;
        page_thorne_cached_a_ = cached_a_;
    }
}

inline float GeodesicTracer::ComputeDiskTemperature(float r) {
    const double inner_radius = config_.disk_inner;
    const float temperature_scale = config_.disk_temperature_inner;
    if (config_.disk_temperature_model == DiskTemperatureModel::ShakuraSunyaev) {
        return static_cast<float>(
            sirius::core::ShakuraSunyaevTemperature(temperature_scale, r, inner_radius));
    }

    // Full Page-Thorne flux authority, normalised at 1.5 times the declared
    // zero-torque inner edge so
    // disk_temperature_inner remains the tracer's dimensionless profile scale
    // rather than silently becoming an accretion-rate input.
    if (page_thorne_disk_ == nullptr || page_thorne_reference_temperature_ <= 0.0 ||
        cached_m_ <= 0.0) {
        return 0.0f;
    }
    const double model_temperature =
        page_thorne_disk_->Temperature(static_cast<double>(r) / cached_m_);
    return temperature_scale * static_cast<float>(std::max(model_temperature, 0.0) /
                                                  page_thorne_reference_temperature_);
}

inline bool GeodesicTracer::HasInvalidState(const sirius::core::Lightray& ray) {
    for (int i = 0; i < 4; ++i) {
        if (std::isnan(ray.position(i)) || std::isinf(ray.position(i))) return true;
        if (std::isnan(ray.velocity(i)) || std::isinf(ray.velocity(i))) return true;
    }
    return false;
}

}  // namespace sirius::backend
