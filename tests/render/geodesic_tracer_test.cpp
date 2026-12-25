// GeodesicTracer integration tests. Ported from TSIN005A.cpp.
//
// Verifies that the CPU geodesic tracer traces null geodesics through curved
// spacetime and correctly classifies each ray's termination. Assertions and
// tolerances are identical to the legacy suite.

#include "sirius/backend/cpu/geodesic_tracer.h"

#include "sirius/core/axial_sky_frame.h"
#include "sirius/core/camera.h"
#include "sirius/core/ellis_sky.h"
#include "sirius/core/kerr_image.h"
#include "sirius/core/metrics/kerr_schild_family.h"
#include "sirius/core/metrics/morris_thorne_family.h"
#include "sirius/core/schwarzschild_disk.h"
#include "sirius/core/schwarzschild_sky.h"
#include "sirius/render/trace_domain.h"

#include <gtest/gtest.h>

#include "support/separated_geodesic_reference.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <format>
#include <iostream>
#include <limits>
#include <memory>
#include <numbers>
#include <tuple>

namespace {

using namespace sirius::core;
using namespace sirius::backend;

TEST(CpuTraceBoundary, HorizonlessKerrSchildFamiliesKeepTheirNativeTraceChart) {
    for (const auto parameters :
         {KerrSchildParams::Minkowski(), KerrSchildParams::DeSitter(0.01)}) {
        KerrSchildFamily metric(parameters);
        ASSERT_FALSE(metric.HasHorizon());
        TracerConfig config;
        config.enable_disk = false;
        config.finite_causal_boundary = true;
        config.escape_radius = 2.0f;
        config.max_steps = 1000;
        GeodesicTracer tracer(&metric, config);
        CameraRay camera_ray;
        camera_ray.origin(1) = 1.0;
        camera_ray.origin(2) = std::numbers::pi / 2.0;
        camera_ray.direction(1) = 1.0;
        const auto result = tracer.Trace(camera_ray);
        EXPECT_EQ(result.outcome, TraceResult::Outcome::Escaped);
        EXPECT_FALSE(result.numerical_failure);
        EXPECT_EQ(result.terminal_chart, TraceResult::TerminalChart::MetricNative);
        EXPECT_NEAR(result.final_position(1), 2.0, 2e-12);
        EXPECT_GT(result.affine_length, 0.0);
        EXPECT_EQ(result.integrator_termination, 0);

        OutgoingKerrSchild black_hole_chart(metric);
        EXPECT_FALSE(black_hole_chart.FromIngoing(result.final_position).has_value());
        EXPECT_FALSE(black_hole_chart.ToIngoing(result.final_position).has_value());
    }
}

TEST(CpuTraceBoundary, UnrepresentedPastHorizonLaunchDeclinesBeforeIntegration) {
    struct LaunchCase {
        KerrSchildParams parameters;
        double radius;
        bool roots_available;
    };
    const std::array<LaunchCase, 2> cases{
        {{KerrSchildParams::Schwarzschild(1.0), 1.9, true},
         // The positive inner root underflows. Horizon existence must still
         // select the chart route, which declines before tracing this event.
         {{1.0, 0.0, std::numeric_limits<double>::denorm_min(), 0.0}, 10.0, false}}};
    for (const auto& launch : cases) {
        SCOPED_TRACE(launch.radius);
        KerrSchildFamily metric(launch.parameters);
        ASSERT_TRUE(metric.HasHorizon());
        if (!launch.roots_available) {
            EXPECT_EQ(metric.OuterHorizonRadius(), -1.0);
            EXPECT_EQ(metric.InnerHorizonRadius(), -1.0);
        }
        TracerConfig config;
        config.enable_disk = false;
        GeodesicTracer tracer(&metric, config);
        CameraRay camera_ray;
        camera_ray.origin(1) = launch.radius;
        camera_ray.origin(2) = std::numbers::pi / 2.0;
        camera_ray.direction(1) = -1.0;
        const auto result = tracer.Trace(camera_ray);
        EXPECT_EQ(result.outcome, TraceResult::Outcome::MaxSteps);
        EXPECT_TRUE(result.numerical_failure);
        EXPECT_EQ(result.integrator_termination, 3);
        EXPECT_EQ(result.steps_taken, 0);
        EXPECT_DOUBLE_EQ(result.affine_length, 0.0);
        EXPECT_EQ(result.terminal_chart, TraceResult::TerminalChart::MetricNative);
    }
}

TEST(CpuTraceBoundary, PastRadialHorizonIsAnAcceptedFiniteOutgoingEvent) {
    KerrSchildFamily metric(KerrSchildParams::Schwarzschild(1.0));
    TracerConfig config;
    config.enable_disk = false;
    config.enable_ray_bundles = true;
    config.bundle_point_source = true;
    config.horizon_factor = 1.0f;
    config.max_steps = 100;
    config.strong_field_radius = 0.0f;
    config.integrator.initial_step = 0.1f;
    config.integrator.max_step = 0.2f;
    GeodesicTracer tracer(&metric, config);
    CameraRay camera_ray;
    camera_ray.origin(1) = 3.0;
    camera_ray.origin(2) = std::numbers::pi / 2.0;
    camera_ray.direction(1) = -1.0;
    const auto result = tracer.Trace(camera_ray);

    ASSERT_EQ(result.outcome, TraceResult::Outcome::Horizon);
    EXPECT_FALSE(result.numerical_failure);
    EXPECT_EQ(result.terminal_chart, TraceResult::TerminalChart::OutgoingKerrSchild);
    EXPECT_NEAR(result.final_position(1), 2.0, 2e-12);
    // For this observer, E=(1-2M/r0)/sqrt(1+2M/r0). The outgoing
    // principal ray is exactly x=r0-E*lambda, t=t0-E*lambda.
    const double energy = (1.0 - 2.0 / 3.0) / std::sqrt(1.0 + 2.0 / 3.0);
    EXPECT_NEAR(result.affine_length, 1.0 / energy, 2e-10);
    EXPECT_NEAR(result.final_position(0), 4.0 * std::log(2.0) - 1.0, 2e-10);
    ASSERT_TRUE(result.beam.valid);
    // The optical tidal matrix vanishes for a radial Schwarzschild null
    // congruence: a point pencil has D_A=lambda in the launch normalization.
    const double expected_semi_axis = config.bundle_angular_size / energy;
    EXPECT_NEAR(result.beam.semi_major, expected_semi_axis, expected_semi_axis * 2e-6);
    EXPECT_NEAR(result.beam.semi_minor, expected_semi_axis, expected_semi_axis * 2e-6);
}

TEST(CpuTraceBoundary, LateMinimumStepsPreserveAnalyticAffineAndJacobiLength) {
    KerrSchildFamily metric(KerrSchildParams::Schwarzschild(1.0));
    constexpr double observer_radius = 50.0;
    const double energy = (1.0 - 2.0 / observer_radius) / std::sqrt(1.0 + 2.0 / observer_radius);
    TracerConfig config;
    config.enable_disk = false;
    config.enable_ray_bundles = true;
    config.bundle_point_source = true;
    config.horizon_factor = 1.0f;
    config.max_steps = 5000;
    // The radial principal ray obeys r=r0-E*lambda exactly. Land just
    // outside the horizon after 512 coarse steps, then require sub-ULP steps
    // at accumulated lambda>50: binary32's spacing there exceeds 1e-6.
    config.integrator.initial_step =
        static_cast<float>((observer_radius - 2.0005) / (512.0 * energy));
    config.integrator.max_step = config.integrator.initial_step;
    config.integrator.min_step = 1e-6f;
    config.strong_field_radius = 2.00075f;
    config.strong_field_max_step = config.integrator.min_step;
    GeodesicTracer tracer(&metric, config);
    CameraRay camera_ray;
    camera_ray.origin(1) = observer_radius;
    camera_ray.origin(2) = std::numbers::pi / 2.0;
    camera_ray.direction(1) = -1.0;
    const auto result = tracer.Trace(camera_ray);

    ASSERT_EQ(result.outcome, TraceResult::Outcome::Horizon);
    EXPECT_FALSE(result.numerical_failure);
    EXPECT_GT(result.steps_taken, 800) << "the late minimum-step interval must execute";
    const double expected_affine = (observer_radius - 2.0) / energy;
    EXPECT_GT(expected_affine, 50.0);
    EXPECT_NEAR(result.affine_length, expected_affine, 2e-9);
    EXPECT_NEAR(result.final_position(1), 2.0, 2e-12);
    ASSERT_TRUE(result.beam.valid);
    // Radial Schwarzschild optical tides vanish, so the point pencil's
    // screen distance is epsilon*lambda through the final accepted segment.
    const double expected_semi_axis = config.bundle_angular_size * expected_affine;
    EXPECT_NEAR(result.beam.semi_major, expected_semi_axis, expected_semi_axis * 2e-6);
    EXPECT_NEAR(result.beam.semi_minor, expected_semi_axis, expected_semi_axis * 2e-6);
}

TEST(CpuTraceBoundary, RejectedOutwardRayNearHorizonDoesNotInventCapture) {
    KerrSchildFamily metric(KerrSchildParams::Schwarzschild(1.0));
    TracerConfig config;
    config.enable_disk = false;
    config.enable_ray_bundles = true;
    config.horizon_factor = 1.0f;
    config.max_steps = 1;
    config.strong_field_radius = 0.0f;
    config.integrator.initial_step = 0.1f;
    config.integrator.min_step = 0.1f;
    config.integrator.max_step = 0.1f;
    config.integrator.abs_tolerance = 1e-15f;
    config.integrator.rel_tolerance = 1e-15f;
    GeodesicTracer tracer(&metric, config);

    CameraRay camera_ray;
    camera_ray.origin(1) = 2.001;
    camera_ray.origin(2) = std::numbers::pi / 2.0;
    camera_ray.direction(1) = 1.0 / std::sqrt(1.01);
    camera_ray.direction(2) = 0.1 / std::sqrt(1.01);
    const auto result = tracer.Trace(camera_ray);

    EXPECT_EQ(result.outcome, TraceResult::Outcome::MaxSteps);
    EXPECT_TRUE(result.numerical_failure);
    EXPECT_EQ(result.integrator_termination, 5);
    EXPECT_DOUBLE_EQ(result.affine_length, 0.0);
    EXPECT_NEAR(result.final_position(1), camera_ray.origin(1), 1e-7);
    EXPECT_GT(result.final_position(1), metric.OuterHorizonRadius());
}

class GeodesicTracerTest : public ::testing::Test {
  protected:
    void SetUp() override {
        // Schwarzschild metric (a = 0).
        KerrSchildParams params;
        params.M = 1.0;
        params.a = 0.0;
        params.Q = 0.0;
        params.Lambda = 0.0;
        m_Metric = std::make_unique<KerrSchildFamily>(params);

        TracerConfig config;
        config.escape_radius = 100.0f;
        config.horizon_factor = 1.05f;
        config.max_steps = 5000;
        config.enable_disk = true;
        config.disk_inner = 6.0f;  // ISCO for Schwarzschild.
        config.disk_outer = 20.0f;
        config.integrator.abs_tolerance = 1e-6f;
        config.integrator.rel_tolerance = 1e-6f;

        m_Tracer = std::make_unique<GeodesicTracer>(m_Metric.get(), config);

        CameraConfig camConfig;
        camConfig.r = 50.0;
        camConfig.theta = std::numbers::pi / 2.0;
        camConfig.phi = 0.0;
        camConfig.fov = 60.0f;
        camConfig.width = 64;
        camConfig.height = 64;
        m_Camera = std::make_unique<PinholeCamera>(camConfig);
    }

    std::unique_ptr<KerrSchildFamily> m_Metric;
    std::unique_ptr<GeodesicTracer> m_Tracer;
    std::unique_ptr<PinholeCamera> m_Camera;
};

TEST_F(GeodesicTracerTest, Construction) {
    EXPECT_NE(m_Tracer.get(), nullptr);
    EXPECT_NE(m_Metric.get(), nullptr);
    EXPECT_NE(m_Camera.get(), nullptr);
}

TEST_F(GeodesicTracerTest, CameraRayGeneration) {
    CameraRay ray = m_Camera->GenerateRay(32, 32, 0.5f, 0.5f);

    EXPECT_NEAR(ray.origin(1), 50.0, 0.1);                     // r = 50M.
    EXPECT_NEAR(ray.origin(2), std::numbers::pi / 2.0, 0.01);  // theta = pi/2.

    double dir_len =
        std::sqrt(ray.direction(1) * ray.direction(1) + ray.direction(2) * ray.direction(2) +
                  ray.direction(3) * ray.direction(3));
    EXPECT_GT(dir_len, 0.0);
}

TEST_F(GeodesicTracerTest, BasicTracing) {
    CameraRay ray = m_Camera->GenerateRay(32, 32, 0.5f, 0.5f);

    TraceResult result = m_Tracer->Trace(ray);

    EXPECT_GT(result.steps_taken, 0);
    EXPECT_FALSE(result.numerical_failure);

    EXPECT_TRUE(result.outcome == TraceResult::Outcome::Escaped ||
                result.outcome == TraceResult::Outcome::Horizon ||
                result.outcome == TraceResult::Outcome::Throat ||
                result.outcome == TraceResult::Outcome::DiskHit ||
                result.outcome == TraceResult::Outcome::MaxSteps);
}

TEST_F(GeodesicTracerTest, HorizonCapture) {
    int horizon_or_disk = 0;
    int total = 0;

    for (int y = 24; y < 40; y += 2) {
        for (int x = 24; x < 40; x += 2) {
            CameraRay ray = m_Camera->GenerateRay(x, y, 0.5f, 0.5f);
            TraceResult result = m_Tracer->Trace(ray);
            total++;

            if (result.outcome == TraceResult::Outcome::Horizon ||
                result.outcome == TraceResult::Outcome::Throat ||
                result.outcome == TraceResult::Outcome::DiskHit) {
                horizon_or_disk++;
            }
        }
    }

    EXPECT_GT(total, 0) << "No rays traced";
    EXPECT_GT(horizon_or_disk, 0) << "the central image region contains no captured or disk rays";
}

TEST_F(GeodesicTracerTest, EscapeToInfinity) {
    CameraRay ray = m_Camera->GenerateRay(0, 0, 0.5f, 0.5f);

    TraceResult result = m_Tracer->Trace(ray);

    ASSERT_EQ(result.outcome, TraceResult::Outcome::Escaped);
    double dir_len = std::sqrt(result.final_direction(1) * result.final_direction(1) +
                               result.final_direction(2) * result.final_direction(2) +
                               result.final_direction(3) * result.final_direction(3));
    EXPECT_GT(dir_len, 0.0);
}

TEST_F(GeodesicTracerTest, DiskIntersection) {
    int disk_hits = 0;
    int total_rays = 0;
    bool disk_data_valid = true;

    for (int y = 0; y < 64; y += 4) {
        for (int x = 0; x < 64; x += 4) {
            CameraRay ray = m_Camera->GenerateRay(x, y, 0.5f, 0.5f);
            TraceResult result = m_Tracer->Trace(ray);
            total_rays++;

            if (result.outcome == TraceResult::Outcome::DiskHit) {
                disk_hits++;

                if (result.disk_radius < 6.0f || result.disk_radius > 20.0f) {
                    disk_data_valid = false;
                }
                if (result.disk_temperature <= 0.0f) {
                    disk_data_valid = false;
                }
                if (std::abs(result.final_position(3)) > 1.0e-6f) {
                    disk_data_valid = false;
                }
            }
        }
    }

    EXPECT_GT(total_rays, 0) << "No rays traced";
    ASSERT_GT(disk_hits, 0) << "deterministic disk scene produced no disk intersection";
    EXPECT_TRUE(disk_data_valid) << "Invalid disk intersection data";
}

TEST_F(GeodesicTracerTest, LiveDiskTemperatureUsesZeroTorqueShakuraSunyaevProfile) {
    TracerConfig config = m_Tracer->GetConfig();
    config.disk_temperature_model = DiskTemperatureModel::ShakuraSunyaev;
    config.disk_temperature_inner = 10000.0f;
    GeodesicTracer tracer(m_Metric.get(), config);

    int compared = 0;
    for (int y = 8; y < 56 && compared < 12; y += 2) {
        for (int x = 8; x < 56 && compared < 12; x += 2) {
            const TraceResult result = tracer.Trace(m_Camera->GenerateRay(x, y, 0.5f, 0.5f));
            for (int i = 0; i < result.num_disk_crossings; ++i) {
                const auto& crossing = result.disk_crossings[i];
                if (!crossing.valid) continue;
                const double expected = ShakuraSunyaevTemperature(config.disk_temperature_inner,
                                                                  crossing.r, config.disk_inner);
                EXPECT_NEAR(crossing.temperature, expected, 2.0e-3)
                    << "live crossing at r=" << crossing.r
                    << " did not consume the zero-torque Shakura-Sunyaev profile";
                ++compared;
            }
        }
    }
    EXPECT_GE(compared, 6)
        << "insufficient live disk crossings for the Shakura-Sunyaev profile gate";
}

TEST_F(GeodesicTracerTest, LiveDiskTemperatureUsesFullPageThorneProfile) {
    AccretionDiskD::Config disk_config;
    disk_config.M = 1.0;
    disk_config.a_star = 0.0;
    AccretionDiskD oracle(disk_config);
    const double reference = oracle.Temperature(1.5 * oracle.IscoRadius());
    ASSERT_GT(reference, 0.0);

    int compared = 0;
    for (int y = 8; y < 56 && compared < 12; y += 2) {
        for (int x = 8; x < 56 && compared < 12; x += 2) {
            const TraceResult result = m_Tracer->Trace(m_Camera->GenerateRay(x, y, 0.5f, 0.5f));
            for (int i = 0; i < result.num_disk_crossings; ++i) {
                const auto& crossing = result.disk_crossings[i];
                if (!crossing.valid) continue;
                const double expected = oracle.Temperature(crossing.r) / reference;
                EXPECT_NEAR(crossing.temperature, expected, 2.0e-5)
                    << "live crossing at r=" << crossing.r
                    << " did not consume the full Page-Thorne profile";
                ++compared;
            }
        }
    }
    EXPECT_GE(compared, 6) << "insufficient live disk crossings for the Page-Thorne gate";
}

TEST_F(GeodesicTracerTest, LiveDiskCrossingCarriesTransportedPhysicalStokesOrientation) {
    CameraRay disk_ray;
    bool found = false;
    for (int y = 8; y < 56 && !found; y += 2) {
        for (int x = 8; x < 56 && !found; x += 2) {
            const CameraRay candidate = m_Camera->GenerateRay(x, y, 0.5f, 0.5f);
            if (m_Tracer->Trace(candidate).outcome == TraceResult::Outcome::DiskHit) {
                disk_ray = candidate;
                found = true;
            }
        }
    }
    ASSERT_TRUE(found) << "no thin-disk ray available for the live polarisation witness";

    TracerConfig config = m_Tracer->GetConfig();
    config.enable_polarisation = true;
    GeodesicTracer polarised_tracer(m_Metric.get(), config);
    const TraceResult first = polarised_tracer.Trace(disk_ray);
    const TraceResult repeat = polarised_tracer.Trace(disk_ray);

    ASSERT_EQ(first.outcome, TraceResult::Outcome::DiskHit);
    ASSERT_GT(first.num_disk_crossings, 0);
    ASSERT_EQ(first.num_disk_crossings, repeat.num_disk_crossings);
    for (int i = 0; i < first.num_disk_crossings; ++i) {
        const auto& crossing = first.disk_crossings[i];
        const auto& repeated = repeat.disk_crossings[i];
        ASSERT_TRUE(crossing.polarisation_valid);
        EXPECT_TRUE(std::isfinite(crossing.polarisation_evpa));
        EXPECT_GE(crossing.polarisation_degree, 0.0f);
        EXPECT_LE(crossing.polarisation_degree, 0.1171f);
        EXPECT_GT(crossing.polarisation_intensity_scale, 0.0f);
        EXPECT_FLOAT_EQ(crossing.polarisation_evpa, repeated.polarisation_evpa);
        EXPECT_FLOAT_EQ(crossing.polarisation_degree, repeated.polarisation_degree);
        EXPECT_FLOAT_EQ(crossing.polarisation_intensity_scale,
                        repeated.polarisation_intensity_scale);
    }

    const TraceResult unpolarised = m_Tracer->Trace(disk_ray);
    EXPECT_FALSE(unpolarised.disk_crossings[0].polarisation_valid);
}

TEST_F(GeodesicTracerTest, PolarisationGaugeRemainsRegularAtPastHorizonCapture) {
    KerrSchildFamily metric(KerrSchildParams::Kerr(1.0, 0.7));
    CameraConfig camera_config;
    camera_config.width = camera_config.height = 24;
    camera_config.r = 50.0;
    camera_config.theta = 75.0 * std::numbers::pi / 180.0;
    PinholeCamera camera(camera_config);
    const auto projection = camera.ProjectFilmForObserver(11.5, 10.5);
    ASSERT_TRUE(projection);
    const auto domain = sirius::render::BuildTraceDomainParameters({.metric_id = MetricId::Kerr,
                                                                    .metric_mass = 1.0,
                                                                    .observer_radius = 50.0,
                                                                    .throat_radius = 1.0,
                                                                    .bubble_radius = 1.0,
                                                                    .bubble_sigma = 1.0});
    TracerConfig control;
    control.escape_radius = domain.escape_radius;
    control.horizon_factor = 1.0f;
    control.max_steps = sirius::render::kRenderTraceMaximumAttempts;
    control.disk_inner = metric.IscoRadius();
    control.disk_outer = 20.0;
    control.integrator.initial_step = domain.cpu_initial_step;
    control.integrator.max_step = domain.max_step;
    control.integrator.min_step = domain.cpu_min_step;
    control.integrator.abs_tolerance = control.integrator.rel_tolerance = 5e-6f;
    GeodesicTracer reference(&metric, control);
    const auto plain = reference.Trace(projection->ray);
    ASSERT_FALSE(plain.numerical_failure);
    ASSERT_EQ(plain.outcome, TraceResult::Outcome::Horizon);
    control.enable_polarisation = true;
    GeodesicTracer polarised(&metric, control);
    const auto transported = polarised.Trace(projection->ray);
    ASSERT_FALSE(transported.numerical_failure);
    EXPECT_EQ(transported.outcome, plain.outcome);
    EXPECT_EQ(transported.steps_taken, plain.steps_taken);
    EXPECT_EQ(transported.affine_length, plain.affine_length);
    for (int component = 0; component < 4; ++component)
        EXPECT_EQ(transported.final_position(component), plain.final_position(component));
}

TEST(GeodesicTracerVolumetric, SeparatedVolumeIntegratesRadialColumnAcrossEmptyEndpoints) {
    // A radial Schwarzschild photon has |dr/dlambda|=1 and zero axial
    // momentum. The circular emitter measures frequency (1-3M/r)^(-1/2).
    for (const double mass : {1., 3.}) {
        KerrSchildFamily metric(KerrSchildParams::Schwarzschild(mass));
        TracerConfig config;
        config.enable_disk = config.enable_volumetric = true;
        config.disk_inner = 6 * mass;
        config.disk_outer = 20 * mass;
        config.volumetric_scale_height_ratio = .125f;
        config.volumetric_flare_power = 0;
        config.volumetric_tau_midplane = .25f;
        config.volumetric_samples = 128;
        config.integrator.max_step = static_cast<float>(2 * mass);
        config.escape_radius = static_cast<float>(80 * mass);
        Vec4 x{}, k{};
        x(1) = 30 * mass;
        k(0) = -32. / 28;
        k(1) = -1;
        GeodesicTracer tracer(&metric, config);
        const auto hit = tracer.TraceKerrVolumeImage(x, k);
        ASSERT_TRUE(hit);
        ASSERT_EQ(hit->outcome, TraceResult::Outcome::Horizon);
        EXPECT_TRUE(hit->volumetric_hit);
        double reference = 0;
        constexpr int steps = 100000;
        for (int i = 0; i < steps; ++i) {
            const double r = 6 + (i + .5) * 14 / steps;
            reference += .25 * std::pow(r / 6, -1.5) /
                         (.125 * r * 2.4998608894830947 * std::sqrt(1 - 3 / r)) * 14 / steps;
        }
        EXPECT_NEAR(hit->optical_depth, reference, 2e-4);
        EXPECT_NEAR(hit->volumetric_affine_length / mass, 14, 2e-3);
        config.volumetric_tau_max = .05f;
        tracer.SetConfig(config);
        const auto capped = tracer.TraceKerrVolumeImage(x, k);
        ASSERT_TRUE(capped);
        EXPECT_EQ(capped->optical_depth, .05f);
        EXPECT_LT(capped->volumetric_affine_length, hit->volumetric_affine_length);
    }
}

TEST(GeodesicTracerVolumetric, SeparatedMovingKerrMatchesRefinedCartesianTransfer) {
    KerrSchildFamily metric(KerrSchildParams::Kerr(1, .8));
    TracerConfig config;
    config.enable_disk = config.enable_volumetric = true;
    config.escape_radius = 60;
    config.disk_inner = 4;
    config.volumetric_samples = 64;
    config.volumetric_tau_midplane = 2;
    config.integrator.max_step = 1;
    config.max_steps = 20000;
    CameraConfig observer;
    observer.r = 30;
    observer.width = observer.height = 32;
    observer.theta = 1.3;
    observer.phi = .7;
    observer.beta_y = .05;
    observer.beta_z = -.04;
    observer.fov = 58;
    ThinLensCamera camera(observer);
    double max_depth = 0, max_rgb = 0;
    int emitting = 0, escaped = 0, captured = 0;
    for (const bool turbulent : {false, true}) {
        config.enable_turbulence = turbulent;
        config.doppler_beaming = !turbulent;
        auto refined = config;
        refined.integrator.max_step = .25f;
        refined.integrator.abs_tolerance = refined.integrator.rel_tolerance = 1e-10f;
        GeodesicTracer tracer(&metric, config), cartesian(&metric, refined);
        for (int y : {10, 16, 22})
            for (int x : {5, 15, 23}) {
                SCOPED_TRACE(std::format("turbulent={} x={} y={}", turbulent, x, y));
                auto film =
                    camera.ProjectFilmForObserver(x + .25, y + .75, .74f, .29f, FilmRoll(12));
                ASSERT_TRUE(film);
                auto launch = LaunchCameraRay(metric, .8, film->ray);
                ASSERT_TRUE(launch);
                const auto image = tracer.TraceKerrVolumeImage(launch->position, launch->tangent);
                ASSERT_TRUE(image);
                auto reference = cartesian.Trace(film->ray);
                ASSERT_FALSE(reference.numerical_failure);
                EXPECT_EQ(image->outcome, reference.outcome);
                EXPECT_EQ(image->volumetric_hit, reference.volumetric_hit);
                if (image->volumetric_hit) ++emitting;
                if (image->outcome == TraceResult::Outcome::Escaped) ++escaped;
                if (image->outcome == TraceResult::Outcome::Horizon) ++captured;
                max_depth = std::max(
                    max_depth, std::abs(double(image->optical_depth) - reference.optical_depth));
                for (int i = 0; i < 3; ++i) {
                    double delta = std::abs(double(image->volumetric_emission[i]) -
                                            reference.volumetric_emission[i]);
                    max_rgb = std::max(max_rgb, delta);
                    EXPECT_NEAR(image->volumetric_emission[i], reference.volumetric_emission[i],
                                .003);
                }
                EXPECT_NEAR(image->optical_depth, reference.optical_depth, .005);
            }
    }
    EXPECT_GT(emitting, 0);
    EXPECT_GT(captured, 0);
    EXPECT_GT(escaped, 0);
    RecordProperty("max_depth_error", std::format("{:.10g}", max_depth));
    RecordProperty("max_emission_error", std::format("{:.10g}", max_rgb));
}

TEST(GeodesicTracerVolumetric, TransferAccumulatesAcrossEveryTraversedSegment) {
    KerrSchildParams params;
    params.M = 1.0;
    KerrSchildFamily metric(params);

    TracerConfig config;
    config.escape_radius = 80.0f;
    config.max_steps = 20000;
    config.horizon_factor = 1.05f;
    config.enable_disk = true;
    config.enable_volumetric = true;
    config.disk_inner = 6.0f;
    config.disk_outer = 20.0f;
    config.disk_temperature_inner = 1.0f;
    config.disk_temperature_model = DiskTemperatureModel::ShakuraSunyaev;
    config.volumetric_scale_height_ratio = 0.1f;
    config.volumetric_tau_midplane = 2.0f;
    config.volumetric_samples = 4;
    config.integrator.initial_step = 0.5f;
    config.integrator.max_step = 1.0f;
    GeodesicTracer tracer(&metric, config);

    CameraConfig camera_config;
    camera_config.r = 50.0;
    camera_config.theta = std::numbers::pi / 2.0;
    camera_config.width = 3;
    camera_config.height = 3;
    PinholeCamera camera(camera_config);

    const TraceResult result = tracer.Trace(camera.GenerateRay(1, 1, 0.5f, 0.5f));
    EXPECT_EQ(result.outcome, TraceResult::Outcome::Horizon)
        << "volumetric transfer must not replace the ray's terminal outcome";
    EXPECT_TRUE(result.volumetric_hit);
    EXPECT_GT(result.volumetric_affine_length, 10.0f)
        << "only a final RK45 segment appears to have been retained";
    EXPECT_GT(result.optical_depth, 0.1f);
    EXPECT_GT(result.volumetric_emission[0], 0.0f);
    EXPECT_TRUE(std::isfinite(result.volumetric_emission[0]));

    TracerConfig capped_config = config;
    capped_config.volumetric_tau_max = 0.25f;
    GeodesicTracer capped_tracer(&metric, capped_config);
    const TraceResult capped = capped_tracer.Trace(camera.GenerateRay(1, 1, 0.5f, 0.5f));
    EXPECT_TRUE(capped.volumetric_hit);
    EXPECT_NEAR(capped.optical_depth, capped_config.volumetric_tau_max, 1.0e-6f);
    EXPECT_LE(capped.optical_depth, capped_config.volumetric_tau_max + 1.0e-6f)
        << "the final transfer sample overshot the configured optical-depth ceiling";
}

TEST(GeodesicTracerVolumetric, OpticallyThinTransferIsNotDiscardedAtCompositionBoundary) {
    KerrSchildParams params;
    params.M = 1.0;
    KerrSchildFamily metric(params);

    TracerConfig config;
    config.escape_radius = 80.0f;
    config.max_steps = 2000;
    config.enable_disk = true;
    config.enable_volumetric = true;
    config.disk_inner = 6.0f;
    config.disk_outer = 20.0f;
    config.disk_temperature_inner = 1.0f;
    config.disk_temperature_model = DiskTemperatureModel::ShakuraSunyaev;
    config.volumetric_scale_height_ratio = 0.1f;
    config.volumetric_tau_midplane = 1.0e-5f;
    config.volumetric_samples = 4;
    config.integrator.initial_step = 0.5f;
    config.integrator.max_step = 1.0f;
    GeodesicTracer tracer(&metric, config);

    CameraConfig camera_config;
    camera_config.r = 50.0;
    camera_config.theta = std::numbers::pi / 2.0;
    camera_config.width = 3;
    camera_config.height = 3;
    PinholeCamera camera(camera_config);

    const TraceResult result = tracer.Trace(camera.GenerateRay(1, 1, 0.5f, 0.5f));
    ASSERT_GT(result.optical_depth, 0.0f);
    ASSERT_LT(result.optical_depth, 0.01f)
        << "the fixture must remain below the former display-oriented cutoff";
    EXPECT_TRUE(result.volumetric_hit);
    EXPECT_GT(result.volumetric_emission[0], 0.0f);
}

TEST(GeodesicTracerVolumetric, RedshiftAndDopplerReachTheLiveVolumeSource) {
    KerrSchildParams params;
    params.M = 1.0;
    params.a = 0.6;
    KerrSchildFamily metric(params);

    TracerConfig config;
    config.escape_radius = 80.0f;
    config.max_steps = 4000;
    config.enable_disk = true;
    config.enable_volumetric = true;
    config.disk_inner = 4.0f;
    config.disk_outer = 20.0f;
    config.disk_temperature_inner = 1.0f;
    config.disk_temperature_model = DiskTemperatureModel::ShakuraSunyaev;
    config.volumetric_scale_height_ratio = 0.15f;
    config.volumetric_tau_midplane = 1.0f;
    config.volumetric_samples = 2;
    config.integrator.initial_step = 0.25f;
    config.integrator.max_step = 1.0f;

    CameraConfig camera_config;
    camera_config.r = 40.0;
    camera_config.theta = std::numbers::pi / 2.0;
    camera_config.width = 3;
    camera_config.height = 3;
    PinholeCamera camera(camera_config);
    const CameraRay ray = camera.GenerateRay(1, 1, 0.5f, 0.5f);

    config.doppler_beaming = true;
    GeodesicTracer beamed_tracer(&metric, config);
    const TraceResult beamed = beamed_tracer.Trace(ray);
    config.doppler_beaming = false;
    GeodesicTracer gravity_only_tracer(&metric, config);
    const TraceResult gravity_only = gravity_only_tracer.Trace(ray);

    ASSERT_TRUE(beamed.volumetric_hit);
    ASSERT_TRUE(gravity_only.volumetric_hit);
    EXPECT_GT(beamed.volumetric_emission[0], 0.0f);
    EXPECT_GT(gravity_only.volumetric_emission[0], 0.0f);
    EXPECT_LT(beamed.volumetric_emission[0], gravity_only.volumetric_emission[0])
        << "the orbital Doppler term did not reach the live volumetric source";
}

TEST(GeodesicTracerVolumetric, ProceduralTurbulenceAltersLiveTransferDeterministically) {
    KerrSchildParams params;
    params.M = 1.0;
    KerrSchildFamily metric(params);

    TracerConfig baseline_config;
    baseline_config.escape_radius = 80.0f;
    baseline_config.max_steps = 2000;
    baseline_config.enable_disk = true;
    baseline_config.enable_volumetric = true;
    baseline_config.disk_inner = 6.0f;
    baseline_config.disk_outer = 20.0f;
    baseline_config.disk_temperature_inner = 1.0f;
    baseline_config.disk_temperature_model = DiskTemperatureModel::ShakuraSunyaev;
    baseline_config.volumetric_scale_height_ratio = 0.1f;
    baseline_config.volumetric_tau_midplane = 2.0f;
    baseline_config.volumetric_samples = 4;
    baseline_config.integrator.initial_step = 0.5f;
    baseline_config.integrator.max_step = 1.0f;

    CameraConfig camera_config;
    camera_config.r = 50.0;
    camera_config.theta = std::numbers::pi / 2.0;
    camera_config.width = 3;
    camera_config.height = 3;
    PinholeCamera camera(camera_config);
    const CameraRay ray = camera.GenerateRay(1, 1, 0.5f, 0.5f);

    GeodesicTracer baseline_tracer(&metric, baseline_config);
    const TraceResult baseline = baseline_tracer.Trace(ray);

    TracerConfig enhanced_config = baseline_config;
    enhanced_config.enable_turbulence = true;
    GeodesicTracer enhanced_tracer(&metric, enhanced_config);

    const TraceResult first = enhanced_tracer.Trace(ray);
    const TraceResult repeat = enhanced_tracer.Trace(ray);
    ASSERT_TRUE(first.volumetric_hit);
    EXPECT_TRUE(std::isfinite(first.optical_depth));
    EXPECT_TRUE(std::isfinite(first.volumetric_emission[0]));
    EXPECT_NE(first.optical_depth, baseline.optical_depth);
    EXPECT_NE(first.volumetric_emission[0], baseline.volumetric_emission[0]);
    EXPECT_FLOAT_EQ(first.optical_depth, repeat.optical_depth);
    for (int channel = 0; channel < 3; ++channel) {
        EXPECT_FLOAT_EQ(first.volumetric_emission[channel], repeat.volumetric_emission[channel]);
    }
}

TEST_F(GeodesicTracerTest, NoNumericalFailures) {
    int failures = 0;
    int total = 0;

    for (int y = 0; y < 64; y += 4) {
        for (int x = 0; x < 64; x += 4) {
            CameraRay ray = m_Camera->GenerateRay(x, y, 0.5f, 0.5f);
            TraceResult result = m_Tracer->Trace(ray);
            total++;

            if (result.numerical_failure) {
                failures++;
            }

            if (result.outcome == TraceResult::Outcome::Escaped) {
                EXPECT_FALSE(std::isnan(result.final_direction(0)));
                EXPECT_FALSE(std::isnan(result.final_direction(1)));
                EXPECT_FALSE(std::isnan(result.final_direction(2)));
                EXPECT_FALSE(std::isnan(result.final_direction(3)));
            }
        }
    }

    double failure_rate = static_cast<double>(failures) / total;
    EXPECT_LT(failure_rate, 0.01) << "Failure rate: " << (failure_rate * 100) << "%";
}

TEST_F(GeodesicTracerTest, KerrMetricTracing) {
    KerrSchildParams kerrParams;
    kerrParams.M = 1.0;
    kerrParams.a = 0.9;
    kerrParams.Q = 0.0;
    kerrParams.Lambda = 0.0;
    auto kerrMetric = std::make_unique<KerrSchildFamily>(kerrParams);

    TracerConfig config;
    config.escape_radius = 100.0f;
    config.horizon_factor = 1.1f;
    config.max_steps = 10000;
    config.enable_disk = true;
    config.disk_inner = AccretionDiskD::ComputeIsco(0.9);
    config.disk_outer = 20.0f;

    auto kerrTracer = std::make_unique<GeodesicTracer>(kerrMetric.get(), config);

    for (int x = 24; x < 40; x += 4) {
        CameraRay ray = m_Camera->GenerateRay(x, 32, 0.5f, 0.5f);
        TraceResult result = kerrTracer->Trace(ray);

        EXPECT_FALSE(result.numerical_failure) << "Numerical failure at x=" << x;
        EXPECT_GT(result.steps_taken, 0);
    }
}

TEST_F(GeodesicTracerTest, InvariantFrequencyTransferSelectsTheCircularEmitterBranch) {
    int disk_hits = 0;

    for (int y = 20; y < 44; y += 2) {
        for (int x = 20; x < 44; x += 2) {
            CameraRay ray = m_Camera->GenerateRay(x, y, 0.5f, 0.5f);
            TraceResult result = m_Tracer->Trace(ray);

            if (result.outcome == TraceResult::Outcome::DiskHit) {
                disk_hits++;
                EXPECT_TRUE(std::isfinite(result.full_disk_redshift));
                EXPECT_TRUE(std::isfinite(result.zamo_disk_redshift));
                EXPECT_GT(result.full_disk_redshift, 0.0f);
                EXPECT_GT(result.zamo_disk_redshift, 0.0f);
                EXPECT_FLOAT_EQ(result.redshift, result.full_disk_redshift);
                ASSERT_GT(result.num_disk_crossings, 0);
                EXPECT_FLOAT_EQ(result.disk_crossings[0].full_redshift, result.full_disk_redshift);
                EXPECT_FLOAT_EQ(result.disk_crossings[0].zamo_redshift, result.zamo_disk_redshift);
            }
        }
    }

    EXPECT_GT(disk_hits, 10) << "Need sufficient disk hits to validate";
}

TEST(GeodesicTracerRedshift, NearExtremalInnerDiskEmissionRemainsFinite) {
    KerrSchildParams params;
    params.M = 1.0;
    params.a = 0.998;
    KerrSchildFamily metric(params);

    TracerConfig config;
    config.escape_radius = 100.0f;
    config.horizon_factor = 1.0f;
    config.max_steps = 20000;
    config.enable_disk = true;
    config.disk_inner = AccretionDiskD::ComputeIsco(0.998);
    config.disk_outer = 20.0f;
    config.integrator.initial_step = 0.1f;
    config.integrator.max_step = 1.0f;
    GeodesicTracer tracer(&metric, config);

    CameraConfig camera_config;
    camera_config.r = 30.0;
    camera_config.theta = 80.0 * std::numbers::pi / 180.0;
    camera_config.fov = 55.0f;
    camera_config.width = 96;
    camera_config.height = 54;
    PinholeCamera camera(camera_config);

    int inner_crossings = 0;
    for (int y = 4; y < camera_config.height - 4 && inner_crossings < 3; y += 2) {
        for (int x = 4; x < camera_config.width - 4 && inner_crossings < 3; x += 2) {
            const TraceResult result = tracer.Trace(camera.GenerateRay(x, y, 0.5f, 0.5f));
            for (int i = 0; i < result.num_disk_crossings; ++i) {
                const auto& crossing = result.disk_crossings[i];
                if (!crossing.valid || crossing.r >= 2.0f) continue;
                EXPECT_TRUE(std::isfinite(crossing.redshift));
                EXPECT_GT(crossing.redshift, 0.0f);
                ++inner_crossings;
            }
        }
    }
    EXPECT_GE(inner_crossings, 1)
        << "the near-extremal probe did not exercise disk emission inside r=2M";
}

TEST_F(GeodesicTracerTest, TracingPerformance) {
    TracerConfig perfConfig;
    perfConfig.escape_radius = 100.0f;
    perfConfig.horizon_factor = 1.05f;
    perfConfig.max_steps = 500;
    perfConfig.enable_disk = false;
    perfConfig.integrator.abs_tolerance = 1e-3f;
    perfConfig.integrator.rel_tolerance = 1e-3f;
    perfConfig.integrator.initial_step = 0.1f;

    auto perfTracer = std::make_unique<GeodesicTracer>(m_Metric.get(), perfConfig);

    auto start = std::chrono::high_resolution_clock::now();

    int total_rays = 0;
    for (int y = 0; y < 64; y += 4) {
        for (int x = 0; x < 64; x += 4) {
            CameraRay ray = m_Camera->GenerateRay(x, y, 0.5f, 0.5f);
            TraceResult result = perfTracer->Trace(ray);
            (void)result;
            total_rays++;
        }
    }

    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);

    EXPECT_LT(duration.count(), 60000)
        << "Traced " << total_rays << " rays in " << duration.count() << "ms";

    double rays_per_sec = 1000.0 * total_rays / duration.count();
    std::cout << "CPU tracing: " << total_rays << " rays in " << duration.count() << "ms ("
              << rays_per_sec << " rays/sec)" << std::endl;
}

// =============================================================================
// Morris-Thorne (Ellis) wormhole through the same Cartesian tracer, via the
// exact MorrisThorneCartesian isotropic chart. This fixture selects the
// explicit dark one-sheet output boundary; a central ray terminates as Throat
// while offset rays escape with gravitational deflection.
// =============================================================================

class MorrisThorneTracerTest : public ::testing::Test {
  protected:
    void SetUp() override {
        m_Metric = std::make_unique<MorrisThorneCartesian>(MorrisThorneParams::Ellis(1.0));

        TracerConfig config;
        config.escape_radius = 200.0f;
        config.horizon_factor = 1.0f;
        config.max_steps = 20000;
        config.enable_disk = false;  // The thin disk is a black-hole construct.
        config.integrator.abs_tolerance = 1e-7f;
        config.integrator.rel_tolerance = 1e-7f;
        config.integrator.initial_step = 0.05f;
        config.integrator.max_step = 1.0f;

        m_Tracer = std::make_unique<GeodesicTracer>(m_Metric.get(), config);

        CameraConfig camConfig;
        camConfig.r = 50.0;
        camConfig.theta = std::numbers::pi / 2.0;
        camConfig.phi = 0.0;
        camConfig.fov = 60.0f;
        camConfig.width = 64;
        camConfig.height = 64;
        m_Camera = std::make_unique<PinholeCamera>(camConfig);
    }

    // Deflection angle between the launch direction and the escape direction,
    // both in Cartesian components. At theta = pi/2, phi = 0 the camera's
    // spherical direction slots map to Cartesian as
    //   v_x = dir(1),  v_y = dir(3),  v_z = -dir(2)
    // (the Jacobian in GeodesicTracer::InitializeLightray specialised to the
    // probe's observer placement).
    static double Deflection(const CameraRay& ray, const TraceResult& result) {
        double ix = ray.direction(1);
        double iy = ray.direction(3);
        double iz = -ray.direction(2);
        double il = std::sqrt(ix * ix + iy * iy + iz * iz);

        double fx = result.final_direction(1);
        double fy = result.final_direction(2);
        double fz = result.final_direction(3);
        double fl = std::sqrt(fx * fx + fy * fy + fz * fz);

        double c = (ix * fx + iy * fy + iz * fz) / (il * fl);
        return std::acos(std::clamp(c, -1.0, 1.0));
    }

    std::unique_ptr<MorrisThorneCartesian> m_Metric;
    std::unique_ptr<GeodesicTracer> m_Tracer;
    std::unique_ptr<PinholeCamera> m_Camera;
};

TEST(EllisFiniteSky, MatchesIndependentProperDistanceQuadratureAcrossTheCriticalCurve) {
    // Integrate directly in proper distance L. L=q cosh(t) on a returning
    // leg and L=q sinh(t) through the throat remove the turning singularity.
    // These tests never call an elliptic integral for the reference.
    for (double b : {0.1, 1., 1000.}) {
        for (double ratio : {0., .25, .99999, 1.00001, 1.7, 4.9}) {
            for (int sign : {-1, 1}) {
                const double h = b * ratio, rho = 5 * b, far = 7 * b;
                const double r = rho + b * b / (4 * rho), end = far + b * b / (4 * far);
                const double sine = h / r, speed = rho / r;
                Vec4 position{}, tangent{};
                position(1) = rho;
                tangent(0) = -1;
                tangent(1) = sign * speed * std::sqrt(1 - sine * sine);
                tangent(2) = speed * sine;
                const auto sky = relativity::EllisFiniteSky(position, tangent, b, far);
                ASSERT_TRUE(sky) << b << " " << ratio;
                EXPECT_EQ(sky->opposite, sign < 0 && ratio < 1);
                const double q = std::sqrt(std::abs((h - b) * (h + b)));
                const auto leg = [&](double x) {
                    const double l = x - b * b / (4 * x);
                    const double t = ratio > 1 ? std::acosh(l / q) : std::asinh(l / q);
                    constexpr int intervals = 4096;
                    double sum = 0;
                    for (int i = 0; i <= intervals; ++i) {
                        const double u = t * i / intervals;
                        const double distance = q * (ratio > 1 ? std::cosh(u) : std::sinh(u));
                        const int weight = i == 0 || i == intervals ? 1 : i % 2 ? 4 : 2;
                        sum += weight * h / std::hypot(b, distance);
                    }
                    return t * sum / (3 * intervals);
                };
                const double angle = leg(far) - sign * leg(rho) + std::asin(h / end);
                EXPECT_NEAR(sky->direction(1), std::cos(angle), 2e-9) << ratio;
                EXPECT_NEAR(sky->direction(2), std::sin(angle), 2e-9) << ratio;
                EXPECT_DOUBLE_EQ(sky->direction(3), 0);
            }
        }
    }
}

TEST(EllisFiniteSky, CriticalAndInvalidLaunchesReturnToTheCartesianTracer) {
    Vec4 x{}, v{};
    x(1) = 5;
    const double r = 5.05;
    v(0) = -1;
    for (double h : {1 - 1e-10, 1., 1 + 1e-10}) {
        v(1) = -5 / r * std::sqrt(1 - h * h / (r * r));
        v(2) = 5 * h / (r * r);
        EXPECT_FALSE(relativity::EllisFiniteSky(x, v, 1, 200));
        v(1) = -v(1);
        EXPECT_TRUE(relativity::EllisFiniteSky(x, v, 1, 200));
    }
    v(1) = 0;
    v(2) = 5 / r;
    EXPECT_TRUE(relativity::EllisFiniteSky(x, v, 1, 200));
    EXPECT_FALSE(relativity::EllisFiniteSky(x, v, 1, 5));
    v(0) = -2;
    EXPECT_FALSE(relativity::EllisFiniteSky(x, v, 1, 200));
    v(0) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(relativity::EllisFiniteSky(x, v, 1, 200));
}

TEST(KerrFiniteImage, DenseCrossingsKeepTheBisectionGrid) {
    using relativity::kerr_image_detail::Segment;
    // Include exact grid points, both directions of crossing and a nearly
    // flat zero where the secant iteration must yield to bisection.
    const auto check = [](const auto& fn) {
        double lo = 0., hi = 1.;
        const bool negative = fn(0.) < 0.;
        for (int i = 0; i < 52; ++i) {
            const double mid = .5 * (lo + hi);
            if ((fn(mid) < 0.) == negative)
                lo = mid;
            else
                hi = mid;
        }
        int probes = 0;
        const double root = Segment::Root(
            [&](double t) {
                ++probes;
                EXPECT_GT(t, 0.);
                EXPECT_LT(t, 1.);
                return fn(t);
            },
            fn(0.), fn(1.));
        EXPECT_EQ(root, .5 * (lo + hi));
        EXPECT_LE(probes, 60);
        return probes;
    };
    for (double root : {0x1p-55, 0x1p-52, .125, .37, .5, .999999, 1. - 0x1p-52, 1.}) {
        SCOPED_TRACE(root);
        for (double direction : {-1., 1.}) {
            check([=](double t) { return direction * (t - root); });
            check([=](double t) { return direction * (t - root) * (1. + .1 * t * t); });
        }
    }
    EXPECT_LT(check([](double t) { return std::sin(.4 * (t - .36)); }), 10);
    EXPECT_GT(check([](double t) {
                  const double d = t - .21;
                  return d * d * d;
              }),
              8);
}

TEST(KerrFiniteImage, RadialClockMatchesExactTravelAcrossLargeRadiusRatios) {
    namespace image = relativity::kerr_image_detail;
    // Schwarzschild radial null rays have constant w = ±1. Along the
    // inward past ray, t - r - 4 log(r - 2) is constant. Along the
    // outward past ray the conserved combination is t + r.
    const image::Constants constants{};
    image::Segment segment;
    for (double w : {-1., 1.}) {
        const double u = w < 0 ? 1. / 1024 : 1. / 32;
        const image::State launch{u, w, {1., 0., 0.}, {}, 0., 11.};
        constexpr double step = 31. / 1024;
        ASSERT_TRUE(segment.Prepare(launch, constants, step, true));
        for (double phase : {0., .125, .5, .875, 1.}) {
            const auto point = segment.At(phase);
            const double r = 1 / (u - phase * step * w);
            double expected = launch.time - w * (r - 1 / u);
            if (w < 0) expected += 4 * std::log((r - 2) / (1 / u - 2));
            EXPECT_NEAR(point.time, expected, 2e-12);
            if (phase == 1) {
                EXPECT_EQ(point.time, segment.End().time);
            }
        }
    }
}

TEST(KerrFiniteImage, DensePhotonOrbitSurvivesStepRetryAndClockChanges) {
    namespace image = relativity::kerr_image_detail;
    // At the Schwarzschild photon sphere, u = 1/3, K = B = 27 and
    // F = -3. The great circle advances at sqrt(27), the clock at -27.
    const double rate = std::sqrt(27.);
    const image::Constants constants{0., 0., 27., 27., -27., 0.};
    const image::State launch{1. / 3., 0., {1., 0., 0.}, {0., 0., rate}, .2, -7.};
    ASSERT_TRUE(constants.Consistent(launch));
    image::Segment segment;
    constexpr double step = 1. / 16.;
    for (bool clock : {true, false, true}) {
        ASSERT_FALSE(segment.Prepare(launch, constants, 1., clock));
        ASSERT_TRUE(segment.Prepare(launch, constants, step, clock));
        const auto endpoint = segment.End();
        const auto dense = segment.At(1.);
        EXPECT_EQ(endpoint.u, dense.u);
        EXPECT_EQ(endpoint.w, dense.w);
        EXPECT_EQ(endpoint.n, dense.n);
        EXPECT_EQ(endpoint.v, dense.v);
        EXPECT_EQ(endpoint.twist, dense.twist);
        EXPECT_EQ(endpoint.time, dense.time);
        for (double phase : {0., .125, .5, .875, 1.}) {
            const auto point = segment.At(phase);
            const double angle = phase * step * rate;
            EXPECT_TRUE(constants.Consistent(point));
            EXPECT_NEAR(point.u, launch.u, 1e-15);
            EXPECT_NEAR(point.w, 0., 1e-15);
            EXPECT_NEAR(point.n[0], std::cos(angle), 1e-15);
            EXPECT_NEAR(point.n[2], std::sin(angle), 1e-15);
            EXPECT_NEAR(point.v[0], -rate * std::sin(angle), 1e-14);
            EXPECT_NEAR(point.v[2], rate * std::cos(angle), 1e-14);
            EXPECT_EQ(point.twist, launch.twist);
            EXPECT_NEAR(point.time, launch.time - (clock ? 27. * phase * step : 0.), 1e-14);
        }
    }
}

TEST(KerrFiniteImage, TailFittedStepsMatchFreshDenseTransport) {
    namespace image = relativity::kerr_image_detail;
    for (double a : {-.998, .9}) {
        const double aa = a * a, L = 3, B = 25, K = B + 2 * a * L + aa;
        const image::Constants c{a, L, K, B, aa - B, aa * ((a + L) * (a + L) - K)};
        for (double sign : {-1., 1.}) {
            image::State s{.125, sign * std::sqrt(c.Radial(.125)), {1, 0, 0}, {0, 3, 4}, .2, -7};
            ASSERT_TRUE(c.Consistent(s));
            for (bool clock : {true, false}) {
                image::Segment trial, fresh;
                // Find the first failed trial to exercise a fractional
                // reduction independently of spin and clock stiffness.
                double h = .01;
                while (h < .2 && trial.Prepare(s, c, h, clock)) h *= 1.1;
                ASSERT_LT(h, .2);
                ASSERT_TRUE(trial.FitStep(s, c, clock));
                EXPECT_GT(trial.h, .5 * h);
                EXPECT_LT(trial.h, h);
                ASSERT_TRUE(fresh.Prepare(s, c, trial.h, clock));
                for (double phase : {.125, .5, .875, 1.}) {
                    const auto point = trial.At(phase), reference = fresh.At(phase);
                    EXPECT_TRUE(c.Consistent(point));
                    EXPECT_NEAR(point.u, reference.u, 1e-14);
                    EXPECT_NEAR(point.w, reference.w, 1e-14);
                    EXPECT_NEAR(point.twist, reference.twist, 1e-14);
                    EXPECT_NEAR(point.time, reference.time, 1e-11);
                    for (int axis = 0; axis < 3; ++axis) {
                        EXPECT_NEAR(point.n[axis], reference.n[axis], 1e-14);
                        EXPECT_NEAR(point.v[axis], reference.v[axis], 1e-13);
                    }
                }
            }
        }
    }
}

TEST(KerrFiniteImage, HalfStepsMatchFreshRotatingSeries) {
    namespace image = relativity::kerr_image_detail;
    for (double a : {-.998, .9}) {
        const double aa = a * a, L = 3, B = 25, K = B + 2 * a * L + aa;
        const image::Constants c{a, L, K, B, aa - B, aa * ((a + L) * (a + L) - K)};
        for (double sign : {-1., 1.}) {
            image::State s{.125, sign * std::sqrt(c.Radial(.125)), {1, 0, 0}, {0, 3, 4}, .2, -7};
            ASSERT_TRUE(c.Consistent(s));
            for (bool clock : {true, false}) {
                image::Segment trial;
                double h = .45;
                ASSERT_FALSE(trial.Prepare(s, c, h, clock));
                bool accepted = false;
                for (int i = 1; i < 10; ++i) {
                    h *= .5;
                    image::Segment fresh;
                    accepted = trial.Retry(s, c, clock);
                    ASSERT_EQ(accepted, fresh.Prepare(s, c, h, clock));
                    EXPECT_EQ(trial.h, h);
                    EXPECT_EQ(trial.u, fresh.u);
                    EXPECT_EQ(trial.x, fresh.x);
                    EXPECT_EQ(trial.y, fresh.y);
                    EXPECT_EQ(trial.z, fresh.z);
                    EXPECT_EQ(trial.twist, fresh.twist);
                    EXPECT_EQ(trial.time, fresh.time);
                    if (accepted && fresh.End().u > 0) {
                        EXPECT_EQ(trial.End().time, fresh.End().time);
                    }
                }
                EXPECT_TRUE(accepted);
            }
        }
    }
}

TEST(KerrFiniteImage, RotatingLaunchesMatchIndependentSeparatedTransport) {
    namespace ref = sirius::test::separated_reference;
    using Kind = relativity::KerrImageEvent::Kind;
    int disk = 0, escape = 0, capture = 0, turn = 0;
    double worst_time = 0, worst_sky = 0;
    for (const auto& [mass, spin] :
         std::array{std::pair{1., .9}, std::pair{2., -.7}, std::pair{.5, .998}}) {
        KerrSchildFamily metric(KerrSchildParams::Kerr(mass, mass * spin));
        CameraConfig observer;
        observer.r = 30 * mass;
        observer.theta = 1.16;
        observer.phi = -.78;
        observer.width = observer.height = 32;
        observer.fov = 52;
        observer.beta_x = .07;
        observer.beta_y = -.04;
        observer.beta_z = .03;
        ThinLensCamera camera(observer);
        for (int y : {3, 11, 16, 20, 28})
            for (int x : {2, 10, 15, 21, 29}) {
                SCOPED_TRACE(std::format("a={} x={} y={}", spin, x, y));
                auto projection =
                    camera.ProjectFilmForObserver(x + .25, y + .75, .74f, .29f, FilmRoll(18));
                ASSERT_TRUE(projection);
                auto launch = LaunchCameraRay(metric, mass * spin, projection->ray);
                ASSERT_TRUE(launch);
                for (bool with_disk : {false, true}) {
                    const double inner = with_disk ? mass * (spin < 0     ? 9.
                                                             : spin > .99 ? 1.3
                                                                          : 2.4)
                                                   : 0;
                    const double outer = with_disk ? 20 * mass : 0;
                    auto result = relativity::KerrFiniteImage(launch->position, launch->tangent,
                                                              mass, spin, 80 * mass, inner, outer);
                    ASSERT_TRUE(result);
                    auto oracle =
                        ref::Trace(*launch, mass, mass * spin, 80 * mass, .00025L, inner, outer);
                    if (with_disk) {
                        auto spatial = relativity::KerrFiniteImage(
                            launch->position, launch->tangent, mass, spin, 80 * mass, inner, outer,
                            nullptr, relativity::KerrDiskTime::Stationary);
                        ASSERT_TRUE(spatial);
                        ASSERT_EQ(spatial->kind,
                                  result->kind == Kind::Disk ? Kind::StationaryDisk : result->kind);
                        if (spatial->kind != Kind::Capture) {
                            EXPECT_EQ(spatial->position(0), 0);
                            for (int i = 1; i <= 3; ++i)
                                EXPECT_NEAR(spatial->position(i) / mass, static_cast<double>(oracle.x[i] / mass), 2e-6);
                            for (int i = 0; i <= 3; ++i)
                                EXPECT_NEAR(spatial->tangent(i), static_cast<double>(oracle.k[i]), 2e-7);
                            if (spatial->kind == Kind::Sky) {
                                auto sky = GeodesicTracer::ProjectTerminalSky(
                                    metric, spatial->position, spatial->tangent);
                                ASSERT_TRUE(sky);
                                for (int i = 0; i < 3; ++i)
                                    EXPECT_NEAR((*sky)(i + 1), static_cast<double>(oracle.finite_direction[i]), 2e-8);
                            }
                        }
                    }
                    if (oracle.fate == ref::Fate::Capture) {
                        EXPECT_EQ(result->kind, Kind::Capture);
                        ++capture;
                        continue;
                    }
                    if (oracle.radial_turns) ++turn;
                    if (oracle.fate == ref::Fate::Disk) {
                        ASSERT_EQ(result->kind, Kind::Disk);
                        worst_time = std::max(
                            worst_time, std::abs(result->position(0) - double(oracle.x[0])) / mass);
                        ++disk;
                    } else {
                        ASSERT_EQ(result->kind, Kind::Sky);
                        auto sky = GeodesicTracer::ProjectTerminalSky(metric, result->position,
                                                                      result->tangent);
                        ASSERT_TRUE(sky);
                        for (int i = 0; i < 3; ++i)
                            worst_sky = std::max(
                                worst_sky,
                                std::abs((*sky)(i + 1) - double(oracle.finite_direction[i])));
                        ++escape;
                    }
                    for (int i = 1; i <= 3; ++i) {
                        EXPECT_NEAR(result->position(i) / mass, static_cast<double>(oracle.x[i] / mass), 2e-6);
                        EXPECT_NEAR(result->tangent(i), static_cast<double>(oracle.k[i]), 2e-7);
                    }
                    EXPECT_NEAR(result->tangent(0), static_cast<double>(oracle.k[0]), 2e-7);
                }
            }
    }
    EXPECT_GT(disk, 0);
    EXPECT_GT(escape, 0);
    EXPECT_GT(capture, 0);
    EXPECT_GT(turn, 0);
    RecordProperty("max_time_error_M", std::format("{:.17g}", worst_time));
    RecordProperty("max_sky_direction_error", std::format("{:.17g}", worst_sky));
    EXPECT_LT(worst_time, 2e-7);
    EXPECT_LT(worst_sky, 2e-8);
}

TEST(KerrFiniteImage, DeclinesInvalidOrCoplanarDiskInputs) {
    Vec4 x{}, k{};
    x(1) = 30;
    k(0) = -1;
    k(1) = 1;
    EXPECT_FALSE(relativity::KerrFiniteImage(x, k, 1, .7, 200));
    EXPECT_FALSE(relativity::KerrFiniteImage(x, k, 1, 0, 200, 6, 20));
    EXPECT_TRUE(relativity::KerrFiniteImage(x, k, 1, 0, 200));
    EXPECT_FALSE(relativity::KerrFiniteImage(x, k, 1, 0, 10));
    EXPECT_FALSE(relativity::KerrFiniteImage(x, k, 0, 0, 200));
}

TEST(SchwarzschildFirstDisk, FollowsHolesAndTurnsWithRetardedIngoingTime) {
    // Integrate u, u' and ingoing coordinate time directly in azimuth
    // with RK4, independently of the production Taylor series and primitive.
    for (const double mass : {.125, 1., 800.})
        for (const auto& [b, node, order] :
             std::array{std::tuple{6., .5, 0}, std::tuple{6., 1.2, 1}, std::tuple{5.5, 1.8, 1},
                        std::tuple{4., .2, 0}, std::tuple{4., 1.5, -1}, std::tuple{8., .05, 1}}) {
            const double cs = std::cos(node), sn = std::sin(node);
            Vec4 x{}, k{};
            x(0) = 13 * mass;
            x(1) = 30 * mass * cs;
            x(3) = 30 * mass * sn;
            const double w = -std::sqrt(1 - (1 - 2. / 30) * b * b / 900);
            k(0) = (2 * w / 30 - 1) / (1 - 2. / 30);
            k(1) = w * cs + b * sn / 30;
            k(3) = w * sn - b * cs / 30;
            const auto sky = relativity::SchwarzschildFiniteSky(x, k, mass, 80 * mass);
            ASSERT_TRUE(sky);
            auto disk = relativity::SchwarzschildFirstDisk(x, k, mass, 6 * mass, 20 * mass, *sky);
            ASSERT_TRUE(disk) << b << " " << node;
            ASSERT_EQ(disk->hit, order >= 0) << b << " " << node;
            if (order < 0) continue;
            using State = std::array<double, 3>;
            State state{1. / 30, -w / b, 13};
            const auto rhs = [&](State y) {
                const auto [u, v, time] = y;
                return State{v, 3 * u * u - u, (-1 - 2 * u * b * v) / (b * u * u * (1 - 2 * u))};
            };
            for (int j = 0; j <= order; ++j) {
                const double h = (j ? std::numbers::pi : node) / 20000;
                const auto shift = [&](State d, double f) {
                    for (int i = 0; i < 3; ++i) d[i] = state[i] + h * f * d[i];
                    return d;
                };
                for (int i = 0; i < 20000; ++i) {
                    auto a = rhs(state), c = rhs(shift(a, .5)), d = rhs(shift(c, .5)),
                         e = rhs(shift(d, 1));
                    for (int l = 0; l < 3; ++l)
                        state[l] += h * (a[l] + 2 * c[l] + 2 * d[l] + e[l]) / 6;
                }
                if (j < order) {
                    EXPECT_TRUE(1 / state[0] < 6 || 1 / state[0] > 20);
                }
            }
            const double sign = order % 2 ? -1. : 1.;
            EXPECT_NEAR(disk->position(1) / mass, sign / state[0], 1e-8);
            EXPECT_NEAR(disk->position(0) / mass, state[2], 1e-8);
            EXPECT_NEAR(disk->tangent(1), -sign * b * state[1], 1e-9);
            EXPECT_NEAR(disk->tangent(3), -sign * b * state[0], 1e-9);
        }
}

TEST(SchwarzschildFirstDisk, DeclinesCoplanarAmbiguousEdgeAndNonNullSamples) {
    Vec4 x{}, k{};
    x(1) = 10;
    k(0) = -1.25;
    k(2) = std::sqrt(1.25);
    auto sky = relativity::SchwarzschildFiniteSky(x, k, 1, 60);
    ASSERT_TRUE(sky);
    EXPECT_FALSE(relativity::SchwarzschildFirstDisk(x, k, 1, 6, 20, *sky));
    k(3) = k(2);
    k(2) = 0;
    sky = relativity::SchwarzschildFiniteSky(x, k, 1, 60);
    ASSERT_TRUE(sky);
    EXPECT_FALSE(relativity::SchwarzschildFirstDisk(x, k, 1, 6, 10, *sky));
    auto disk = relativity::SchwarzschildFirstDisk(x, k, 1, 6, 20, *sky);
    ASSERT_TRUE(disk && disk->hit);
    EXPECT_EQ(disk->position(0), 0);
    KerrSchildFamily metric(KerrSchildParams::Schwarzschild(1));
    TracerConfig config;
    config.enable_disk = true;
    config.doppler_beaming = false;
    GeodesicTracer tracer(&metric, config);
    const auto sample = tracer.SampleSchwarzschildDisk(x, k);
    ASSERT_TRUE(sample);
    EXPECT_EQ(sample->redshift, sample->zamo_redshift);
    EXPECT_NE(sample->redshift, sample->full_redshift);
    k(3) = 0;
    EXPECT_FALSE(tracer.SampleSchwarzschildDisk(x, k));
}

TEST(SchwarzschildFirstDisk, MovingPupilMatchesCartesianFirstEventsAndFrequencyTransfer) {
    KerrSchildFamily metric(KerrSchildParams::Schwarzschild(1));
    TracerConfig config;
    config.enable_disk = true;
    config.escape_radius = 60;
    config.max_steps = 20000;
    config.integrator.abs_tolerance = config.integrator.rel_tolerance = 1e-11f;
    config.integrator.initial_step = .1f;
    config.integrator.max_step = 2;
    GeodesicTracer tracer(&metric, config);
    CameraConfig observer;
    observer.r = 30;
    observer.theta = 1.13;
    observer.phi = -.78;
    observer.width = observer.height = 32;
    observer.fov = 65;
    observer.beta_x = .1;
    observer.beta_y = -.04;
    observer.beta_z = .03;
    ThinLensCamera camera(observer);
    int hits = 0, misses = 0;
    double max_time = 0;
    for (int y : {2, 10, 15, 19, 24, 29})
        for (int x : {2, 9, 15, 20, 28}) {
            const auto projection =
                camera.ProjectFilmForObserver(x + .25, y + .75, .74f, .29f, FilmRoll(21));
            ASSERT_TRUE(projection);
            const auto launch = LaunchCameraRay(metric, 0, projection->ray);
            ASSERT_TRUE(launch);
            auto sky = relativity::SchwarzschildFiniteSky(launch->position, launch->tangent, 1, 60);
            ASSERT_TRUE(sky);
            auto disk = relativity::SchwarzschildFirstDisk(launch->position, launch->tangent, 1, 6,
                                                           20, *sky);
            ASSERT_TRUE(disk) << x << " " << y;
            const auto integrated = tracer.Trace(projection->ray);
            ASSERT_FALSE(integrated.numerical_failure);
            if (!disk->hit) {
                EXPECT_EQ(integrated.outcome, sky->captured ? TraceResult::Outcome::Horizon
                                                            : TraceResult::Outcome::Escaped);
                ++misses;
                continue;
            }
            ++hits;
            ASSERT_EQ(integrated.outcome, TraceResult::Outcome::DiskHit);
            max_time =
                std::max(max_time, std::abs(integrated.final_position(0) - disk->position(0)));
            auto sample = tracer.SampleSchwarzschildDisk(disk->position, disk->tangent);
            ASSERT_TRUE(sample);
            const auto& ref = integrated.disk_crossings[0];
            EXPECT_NEAR(sample->r, ref.r, 3e-6);
            EXPECT_NEAR(sample->temperature, ref.temperature, 2e-6);
            EXPECT_NEAR(sample->full_redshift, ref.full_redshift, 2e-6);
            EXPECT_NEAR(sample->zamo_redshift, ref.zamo_redshift, 2e-6);
            EXPECT_NEAR(sample->emission_cosine, ref.emission_cosine, 2e-6);
        }
    EXPECT_GT(hits, 0);
    EXPECT_GT(misses, 0);
    EXPECT_LT(max_time, 1e-6);
    RecordProperty("max_disk_time_error", std::format("{:.17g}", max_time));
}

TEST(SchwarzschildFiniteSky, MatchesCartesianTraceOfBoostedDisplacedCameraAcrossTheShadow) {
    KerrSchildFamily metric(KerrSchildParams::Schwarzschild(1));
    TracerConfig config;
    config.enable_disk = false;
    config.escape_radius = 60;
    config.max_steps = 20000;
    config.integrator.abs_tolerance = config.integrator.rel_tolerance = 1e-11f;
    config.integrator.initial_step = 0.1f;
    config.integrator.max_step = 2;
    GeodesicTracer tracer(&metric, config);
    CameraConfig observer;
    observer.r = 30;
    observer.theta = 1.23;
    observer.phi = -.78;
    observer.width = observer.height = 32;
    observer.fov = 48;
    observer.beta_x = .15;
    observer.beta_y = -.06;
    observer.beta_z = .03;
    ThinLensCamera camera(observer);
    int captured = 0, escaped = 0;
    double maximum = 0;
    for (int y : {2, 12, 16, 19, 28})
        for (int x : {3, 11, 15, 20, 29}) {
            const auto projection =
                camera.ProjectFilmForObserver(x + .25, y + .75, .74f, .29f, FilmRoll(32));
            ASSERT_TRUE(projection);
            const auto& ray = projection->ray;
            const auto launch = LaunchCameraRay(metric, 0, ray);
            ASSERT_TRUE(launch);
            const auto sky = relativity::SchwarzschildFiniteSky(launch->position, launch->tangent,
                                                                1, config.escape_radius);
            ASSERT_TRUE(sky);
            const auto integrated = tracer.Trace(ray);
            ASSERT_FALSE(integrated.numerical_failure);
            if (sky->captured) {
                ASSERT_EQ(integrated.outcome, TraceResult::Outcome::Horizon);
                ++captured;
                continue;
            }
            ASSERT_EQ(integrated.outcome, TraceResult::Outcome::Escaped);
            ++escaped;
            for (int i = 1; i <= 3; ++i)
                EXPECT_NEAR(sky->position(i), integrated.final_position(i),
                            config.escape_radius * 1e-6);
            for (int axis = 1; axis <= 3; ++axis)
                maximum = std::max(
                    maximum, std::abs(sky->direction(axis) - integrated.final_direction(axis)));
        }
    EXPECT_GT(captured, 0);
    EXPECT_GT(escaped, 0);
    RecordProperty("max_cartesian_direction_error", std::format("{:.17g}", maximum));
    EXPECT_LT(maximum, 1e-6);
}

TEST(TerminalSky, RadialRaysKeepTheirAxisAndSolversShareOneFrame) {
    // (-1, n) is null for every H and radial in the ingoing chart. Its sky
    // direction is n by symmetry. At a cosmological horizon H = 1.
    const std::array<double, 3> n{.48, -.6, .64};
    for (const auto& [params, radius] :
         {std::pair{KerrSchildParams::DeSitter(.001), std::sqrt(3000.)},
          std::pair{KerrSchildParams{1, 0, 0, .001}, 50.},
          std::pair{KerrSchildParams::ReissnerNordstrom(1, .9), 200.},
          std::pair{KerrSchildParams::Schwarzschild(1), 200.}}) {
        KerrSchildFamily metric(params);
        Vec4 x{}, k{};
        k(0) = -1;
        for (int i = 0; i < 3; ++i) {
            x(i + 1) = radius * n[i];
            k(i + 1) = n[i];
        }
        const auto sky = GeodesicTracer::ProjectTerminalSky(metric, x, k);
        ASSERT_TRUE(sky);
        for (int i = 0; i < 3; ++i) EXPECT_NEAR((*sky)(i + 1), n[i], 1e-14) << metric.GetName();
        // For this ray the Eulerian projection is chart-radial of length
        // 1/sqrt(1 + H), the input the Schwarzschild solver gives its frame.
        const double h = metric.ComputeH(radius, x(3)), length = 1 / std::sqrt(1 + h);
        const auto fast = relativity::SphericalSkyFrame::LocalDirection(
            n, h, {length * n[0], length * n[1], length * n[2]});
        for (int i = 1; i <= 3; ++i) EXPECT_NEAR(fast(i), (*sky)(i), 1e-14);
    }

    // Orbit replay of an oblique event against direct projection after the
    // same rotation about z, through the spherical and the axial records.
    for (const auto& params : {KerrSchildParams{1, 0, 0, .001}, KerrSchildParams::Schwarzschild(1),
                               KerrSchildParams::Kerr(1, .9)}) {
        KerrSchildFamily metric(params);
        Vec4 x{}, k{};
        x(1) = 21;
        x(2) = -34;
        x(3) = 27;
        k(1) = .5;
        k(2) = -.3;
        k(3) = .7;
        Metric4d g;
        Tensor<Dual<double>, 4, 4, 4> dg;
        metric.Evaluate(x, g, dg);
        double mixed = 0, spatial = 0;
        for (int i = 1; i <= 3; ++i) {
            mixed += g(0, i).real * k(i);
            for (int j = 1; j <= 3; ++j) spatial += g(i, j).real * k(i) * k(j);
        }
        // Past-directed root of g_tt t^2 + 2 mixed t + spatial = 0, g_tt < 0.
        const double tt = g(0, 0).real;
        ASSERT_LT(tt, 0);
        k(0) = (-mixed + std::sqrt(mixed * mixed - tt * spatial)) / tt;
        const auto sky = GeodesicTracer::ProjectTerminalSky(metric, x, k);
        const auto axial = relativity::AxialSkyFrame::FromMetric(g);
        ASSERT_TRUE(sky && axial);
        for (double angle : {-2.1, .6, 2.9}) {
            const double c = std::cos(angle), s = std::sin(angle);
            const auto turn = [&](Vec4 v) {
                const double first = v(1);
                v(1) = c * first - s * v(2);
                v(2) = s * first + c * v(2);
                return v;
            };
            const auto direct = GeodesicTracer::ProjectTerminalSky(metric, turn(x), turn(k));
            const auto replay = axial->Rotate({(*sky)(1), (*sky)(2), (*sky)(3)}, c, s);
            ASSERT_TRUE(direct && replay);
            for (int i = 1; i <= 3; ++i) EXPECT_NEAR((*direct)(i), (*replay)(i), 1e-13);
            if (params.a != 0) continue;
            const auto record = relativity::SphericalSkyFrame::FromEscape(x, *sky, metric);
            ASSERT_TRUE(record);
            const auto spherical = record->Rotate(1, 0, c, s);
            ASSERT_TRUE(spherical);
            const double norm = std::hypot((*spherical)(1), (*spherical)(2), (*spherical)(3));
            for (int i = 1; i <= 3; ++i) EXPECT_NEAR((*direct)(i), (*spherical)(i) / norm, 1e-13);
        }
    }
}

TEST(SchwarzschildFiniteSky, MatchesPlanarOrbitAcrossMassAndTurningBranches) {
    // Integrate Binet's equation q'' = -q + 3q²/b with fixed RK4 in
    // azimuth. No turning root, elliptic integral or sky-frame helper.
    for (double m : {.125, 1., 800.})
        for (double w : {-.98, -.8854, -.88, -.3, 0., .3, .88}) {
            Vec4 x{}, k{};
            x(1) = 10 * m;
            k(0) = (.2 * w - 1) / .8;
            k(1) = w;
            k(2) = std::sqrt((1 - w * w) / .8);
            const auto sky = relativity::SchwarzschildFiniteSky(x, k, m, 17 * m);
            ASSERT_TRUE(sky);
            if (w == -.98) {
                EXPECT_TRUE(sky->captured);
                continue;
            }
            ASSERT_FALSE(sky->captured);
            const double b = 10 * k(2), end = b / 17;
            double q = k(2), v = -w, phi = 0;
            const auto acceleration = [&](double u) { return -u + 3 * u * u / b; };
            constexpr double dt = 1e-4;
            while (q > end && phi < 20) {
                const double a = acceleration(q), v2 = v + .5 * dt * a;
                const double a2 = acceleration(q + .5 * dt * v), v3 = v + .5 * dt * a2;
                const double a3 = acceleration(q + .5 * dt * v2), v4 = v + dt * a3;
                const double a4 = acceleration(q + dt * v3);
                q += dt * (v + 2 * v2 + 2 * v3 + v4) / 6;
                v += dt * (a + 2 * a2 + 2 * a3 + a4) / 6;
                phi += dt;
            }
            ASSERT_LT(phi, 20);
            double step = (end - q) / v;
            step -= .5 * acceleration(q) * step * step / v;
            phi += step;
            EXPECT_NEAR(sky->position(1) / (17 * m), std::cos(phi), 2e-9);
            EXPECT_NEAR(sky->position(2) / (17 * m), std::sin(phi), 2e-9);
        }
}

TEST(SchwarzschildFiniteSky, DeclinesCriticalAndInvalidLaunches) {
    Vec4 x{}, k{};
    x(1) = 10;
    k(2) = std::sqrt(27.) / 10;
    k(1) = -std::sqrt(1 - .8 * k(2) * k(2));
    k(0) = (.2 * k(1) - 1) / .8;
    EXPECT_FALSE(relativity::SchwarzschildFiniteSky(x, k, 1, 50));
    k(2) = 0;
    EXPECT_FALSE(relativity::SchwarzschildFiniteSky(x, k, 1, 50));
    k(1) = -1;
    k(0) = -1.5;
    EXPECT_FALSE(relativity::SchwarzschildFiniteSky(x, k, 1, 10));
    EXPECT_FALSE(relativity::SchwarzschildFiniteSky(x, k, 0, 50));
    const auto sky = relativity::SchwarzschildFiniteSky(x, k, 1, 50);
    ASSERT_TRUE(sky);
    EXPECT_TRUE(sky->captured);
}

TEST(EllisFiniteSky, MatchesCartesianTraceOfBoostedDisplacedCameraOnBothSheets) {
    MorrisThorneCartesian metric(MorrisThorneParams::Ellis(1));
    TracerConfig config;
    config.enable_disk = false;
    config.wormhole_topology = WormholeTopology::TwoSheet;
    config.escape_radius = 200;
    config.max_steps = 20000;
    config.integrator.abs_tolerance = config.integrator.rel_tolerance = 1e-11f;
    config.integrator.initial_step = 0.1f;
    config.integrator.max_step = 2;
    GeodesicTracer tracer(&metric, config);
    CameraConfig observer;
    observer.r = 5;
    observer.theta = 1.23;
    observer.phi = -.78;
    observer.width = observer.height = 32;
    observer.fov = 48;
    observer.beta_x = .15;
    observer.beta_y = -.06;
    observer.beta_z = .03;
    ThinLensCamera camera(observer);
    int opposite = 0, same = 0;
    double maximum = 0;
    for (int y : {2, 12, 16, 19, 28})
        for (int x : {3, 11, 15, 20, 29}) {
            const auto projection =
                camera.ProjectFilmForObserver(x + .25, y + .75, .74f, .29f, FilmRoll(32));
            ASSERT_TRUE(projection);
            const auto& ray = projection->ray;
            const auto launch = LaunchCameraRay(metric, 0, ray);
            ASSERT_TRUE(launch);
            const auto sky = relativity::EllisFiniteSky(launch->position, launch->tangent, 1,
                                                        config.escape_radius);
            ASSERT_TRUE(sky);
            const auto integrated = tracer.Trace(ray);
            ASSERT_EQ(integrated.outcome, TraceResult::Outcome::Escaped);
            ASSERT_FALSE(integrated.numerical_failure);
            EXPECT_EQ(sky->opposite,
                      integrated.asymptotic_sheet == TraceResult::AsymptoticSheet::Opposite);
            if (sky->opposite)
                ++opposite;
            else
                ++same;
            for (int axis = 1; axis <= 3; ++axis)
                maximum = std::max(
                    maximum, std::abs(sky->direction(axis) - integrated.final_direction(axis)));
        }
    EXPECT_GT(opposite, 0);
    EXPECT_GT(same, 0);
    RecordProperty("max_cartesian_direction_error", std::format("{:.17g}", maximum));
    EXPECT_LT(maximum, 1e-6);
}

TEST_F(MorrisThorneTracerTest, CentralRayTerminatesAtExplicitThroatBoundary) {
    CameraRay ray = m_Camera->GenerateRay(32, 32, 0.5f, 0.5f);
    TraceResult result = m_Tracer->Trace(ray);
    EXPECT_EQ(result.outcome, TraceResult::Outcome::Throat)
        << "A radially ingoing one-sheet ray must terminate at the explicit throat boundary"
        << " (outcome=" << static_cast<int>(result.outcome) << ", min_radius=" << result.min_radius
        << ", steps=" << result.steps_taken << ", numerical_failure=" << result.numerical_failure
        << ")";
}

TEST_F(MorrisThorneTracerTest, EdgeRayEscapes) {
    CameraRay ray = m_Camera->GenerateRay(2, 32, 0.5f, 0.5f);
    TraceResult result = m_Tracer->Trace(ray);
    EXPECT_EQ(result.outcome, TraceResult::Outcome::Escaped);
}

// Ellis lensing: the leading-order deflection is alpha ~ (pi/4)(b0/rho)^2
// (Chetouani & Clement 1984), so doubling the impact parameter divides the
// deflection by about four. The gate checks sign, monotone decrease, and the
// quadratic ratio within generous bounds that still exclude both zero
// deflection and the 1/rho scaling a mass-like defect would produce.
TEST_F(MorrisThorneTracerTest, DeflectionFallsQuadraticallyWithImpactParameter) {
    // Pixel offsets chosen so the impact parameters are roughly 5, 10, 20 b0.
    struct Probe {
        int px;
        double deflection = 0.0;
        double rho = 0.0;
    };
    std::array<Probe, 3> probes = {{{38, 0, 0}, {44, 0, 0}, {57, 0, 0}}};

    for (auto& p : probes) {
        CameraRay ray = m_Camera->GenerateRay(p.px, 32, 0.5f, 0.5f);
        TraceResult result = m_Tracer->Trace(ray);
        ASSERT_EQ(result.outcome, TraceResult::Outcome::Escaped)
            << "probe pixel " << p.px << " must escape";
        p.deflection = Deflection(ray, result);

        // Impact parameter |x0 x v_hat| from the actual launch geometry.
        double ix = ray.direction(1), iy = ray.direction(3), iz = -ray.direction(2);
        double il = std::sqrt(ix * ix + iy * iy + iz * iz);
        ix /= il;
        iy /= il;
        iz /= il;
        double x0 = 50.0, y0 = 0.0, z0 = 0.0;
        double cx = y0 * iz - z0 * iy;
        double cy = z0 * ix - x0 * iz;
        double cz = x0 * iy - y0 * ix;
        p.rho = std::sqrt(cx * cx + cy * cy + cz * cz);
    }

    EXPECT_GT(probes[0].deflection, probes[1].deflection);
    EXPECT_GT(probes[1].deflection, probes[2].deflection);
    EXPECT_GT(probes[2].deflection, 0.0);

    for (const auto& p : probes) {
        double predicted = (std::numbers::pi / 4.0) * (1.0 / (p.rho * p.rho));  // b0 = 1.
        EXPECT_NEAR(p.deflection, predicted, 0.5 * predicted)
            << "Ellis leading-order deflection at rho=" << p.rho << ": traced=" << p.deflection
            << ", predicted=" << predicted;
    }
}

}  // namespace
