// Geodesic ray tracer implementation. The CPU path owns adaptive central-ray,
// Jacobi, transfer, and polarisation orchestration in one accepted trajectory.

#include "sirius/backend/cpu/geodesic_tracer.h"

#include "sirius/core/constants.h"
#include "sirius/core/disk/novikov_thorne_disk.h"
#include "sirius/core/kerr_image.h"
#include "sirius/core/metrics/morris_thorne_family.h"
#include "sirius/core/metrics/warp_drive_family.h"
#include "sirius/core/observer_frame.h"
#include "sirius/core/spectral/colour_modes.h"
#include "sirius/core/spherical_continuation/finite_tail.h"
#include "sirius/core/trace_boundary.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>

namespace sirius::backend {

using namespace sirius::core;

namespace {
bool DetectorCaptureAllowed(const TracerConfig& config) {
    return !config.enable_disk && !config.enable_volumetric && !config.enable_polarisation &&
           !config.finite_causal_boundary && config.strong_field_max_step == 0.0f;
}

bool FiniteVector(const Vec4& value) {
    for (int component = 0; component < 4; ++component)
        if (!std::isfinite(value(component))) return false;
    return true;
}

bool FiniteCoupledSample(const CoupledSegmentSample& sample) {
    if (!FiniteVector(sample.ray.position) || !FiniteVector(sample.ray.velocity)) return false;
    for (const auto& column : sample.variations)
        if (!FiniteVector(column.displacement) || !FiniteVector(column.derivative)) return false;
    return true;
}

struct ObserverSkySample {
    Metric4d metric;
    relativity::ObserverFrame observer;
    std::array<Vec4, 2> screen;
    Vec4 world_direction;
};

std::optional<AcceptedTraceSegmentSample> FindMetricCaptureEvent(
    const Vec4& start_position, const Vec4& start_tangent, const Vec4& end_position,
    const Vec4& end_tangent, double affine_length, IMetric& metric, double capture_margin,
    const Vec4* increment = nullptr) {
    if (!(std::isfinite(affine_length) && affine_length > 0.0) ||
        metric.InsideCaptureSurface(start_position, capture_margin) ||
        !metric.InsideCaptureSurface(end_position, capture_margin)) {
        return std::nullopt;
    }
    double outside = 0.0;
    double inside = 1.0;
    for (int iteration = 0; iteration < 64; ++iteration) {
        const double middle = 0.5 * (outside + inside);
        const auto candidate =
            SampleAcceptedTraceSegment(start_position, start_tangent, end_position, end_tangent,
                                       affine_length, middle, increment);
        if (metric.InsideCaptureSurface(candidate.position, capture_margin)) {
            inside = middle;
        } else {
            outside = middle;
        }
    }
    return SampleAcceptedTraceSegment(start_position, start_tangent, end_position, end_tangent,
                                      affine_length, inside, increment);
}

relativity::SkyAxes SkyAxesOf(const IMetric& metric) {
    return metric.HasKerrSchildSlices() ? relativity::SkyAxes::KerrSchild
                                        : relativity::SkyAxes::Seeded;
}

std::optional<ObserverSkySample> SampleEulerianSky(IMetric& metric_authority, const Vec4& position,
                                                   const Vec4& past_ray) {
    Metric4d metric;
    Tensor<Dual<double>, 4, 4, 4> derivatives;
    metric_authority.Evaluate(position, metric, derivatives);
    Metric4d inverse;
    if (!metric_authority.InverseMetric(position, inverse)) {
        inverse = TensorOps::Inverse(metric);
    }

    const auto observer =
        relativity::EulerianSkyFrame(metric, inverse, SkyAxesOf(metric_authority));
    if (!observer.has_value()) return std::nullopt;
    const double frequency = TensorOps::InnerProduct(past_ray, observer->time, metric);
    if (!std::isfinite(frequency) || !(frequency > 0.0)) return std::nullopt;

    std::array<double, 3> local_direction{};
    for (std::size_t component = 0; component < local_direction.size(); ++component) {
        local_direction[component] =
            TensorOps::InnerProduct(past_ray, observer->spatial[component], metric) / frequency;
    }
    const auto screen = relativity::ObserverScreenBasis(*observer, local_direction);
    if (!screen.has_value()) return std::nullopt;

    ObserverSkySample sample{metric, *observer, *screen, Vec4{}};
    // The tetrad axes follow the fixed Cartesian chart axes, preserving the
    // catalogue's orientation while measuring the direction locally. In the
    // Kerr-Schild family they also rotate with the metric's isometries.
    sample.world_direction(1) = local_direction[0];
    sample.world_direction(2) = local_direction[1];
    sample.world_direction(3) = local_direction[2];
    return sample;
}

// Retain the public ingoing-Eulerian catalogue and observer screen outside
// the horizon while the central ray and transported vectors use outgoing
// coordinates. The horizon itself uses its explicitly declared regular chart.
std::optional<ObserverSkySample> SampleSourceSky(IMetric& metric, const Vec4& position,
                                                 const Vec4& tangent,
                                                 const OutgoingKerrSchild* chart) {
    if (!chart) return SampleEulerianSky(metric, position, tangent);
    const auto incoming = chart->ToIngoing(position);
    if (!incoming) {
        // Only the physical horizon has a required regular terminal screen
        // outside the exterior chart overlap. Other mapping failures decline.
        if (!chart->InsideCaptureSurface(position, 0.0)) return std::nullopt;
        return SampleEulerianSky(metric, position, tangent);
    }
    auto sample = SampleEulerianSky(chart->Source(), incoming->position, incoming->Apply(tangent));
    if (!sample) return std::nullopt;
    const auto outgoing = chart->FromIngoing(incoming->position);
    if (!outgoing) return std::nullopt;
    sample->observer.time = outgoing->Apply(sample->observer.time);
    for (auto& axis : sample->observer.spatial) axis = outgoing->Apply(axis);
    for (auto& axis : sample->screen) axis = outgoing->Apply(axis);
    Tensor<Dual<double>, 4, 4, 4> derivatives;
    metric.Evaluate(position, sample->metric, derivatives);
    return sample;
}

bool SampleSourceSkyMaps(IMetric& metric, const Vec4& position, const Vec4& tangent,
                         const std::array<Vec4, 2>& deviations,
                         const std::array<Vec4, 2>& covariant_variations, double angular_seed,
                         const OutgoingKerrSchild* chart, TraceResult::Beam& beam,
                         const relativity::KerrInfinityConfig& infinity_config = {},
                         double* turn_radius = nullptr) {
    std::array<Vec4, 2> endpoint_displacements;
    for (std::size_t column = 0; column < deviations.size(); ++column) {
        const auto endpoint =
            relativity::VarySphericalEndpoint(position, tangent, deviations[column]);
        if (!endpoint) return false;
        endpoint_displacements[column] = endpoint->displacement;
    }
    Vec4 source_position = position;
    Vec4 source_tangent = tangent;
    auto source_variations = covariant_variations;
    IMetric* source_metric = &metric;
    if (chart) {
        const auto incoming = chart->ToIngoing(position);
        if (!incoming) return false;
        source_position = incoming->position;
        source_tangent = incoming->Apply(tangent);
        for (std::size_t column = 0; column < deviations.size(); ++column) {
            endpoint_displacements[column] = incoming->Apply(endpoint_displacements[column]);
            source_variations[column] = incoming->Apply(source_variations[column]);
        }
        source_metric = &chart->Source();
    }
    Metric4d values;
    Metric4d inverse;
    Tensor<Dual<double>, 4, 4, 4> derivatives;
    source_metric->Evaluate(source_position, values, derivatives);
    if (!source_metric->InverseMetric(source_position, inverse))
        inverse = TensorOps::Inverse(values);
    beam.finite_source_map = relativity::MeasureSourceSkyAngularMap(
        values, inverse, derivatives, source_tangent, endpoint_displacements, source_variations,
        angular_seed, SkyAxesOf(*source_metric));
    if (!beam.finite_source_map) return false;
    const auto* family = dynamic_cast<const KerrSchildFamily*>(source_metric);
    if (!family) return true;
    const auto parameters = family->GetParams();
    if (parameters.Lambda != 0.0 || parameters.Q != 0.0) return true;
    const auto connection = TensorOps::Christoffel(values, derivatives);
    auto coordinate_variations = source_variations;
    for (std::size_t column = 0; column < coordinate_variations.size(); ++column) {
        for (int mu = 0; mu < 4; ++mu) {
            for (int nu = 0; nu < 4; ++nu) {
                for (int axis = 0; axis < 4; ++axis) {
                    coordinate_variations[column](mu) -= connection.gamma(mu, nu, axis).real *
                                                         source_tangent(nu) *
                                                         endpoint_displacements[column](axis);
                }
            }
        }
    }
    const auto infinity = relativity::TraceKerrInfinity(
        parameters.M, parameters.a, values, derivatives, source_position, source_tangent,
        endpoint_displacements, coordinate_variations, angular_seed, infinity_config, turn_radius);
    if (infinity)
        beam.infinity_source_map = *infinity;
    else
        beam.infinity_source_failure = infinity.error();
    return true;
}

}  // namespace

std::optional<Vec4> GeodesicTracer::ProjectTerminalSky(IMetric& metric, const Vec4& position,
                                                       const Vec4& tangent, double* frequency) {
    const auto sky = SampleEulerianSky(metric, position, tangent);
    if (!sky) return std::nullopt;
    if (frequency) *frequency = TensorOps::InnerProduct(tangent, sky->observer.time, sky->metric);
    return sky->world_direction;
}

bool GeodesicTracer::FindDiskIntersection(const Vec4& start_position, const Vec4& start_tangent,
                                          const Vec4& end_position, const Vec4& end_tangent,
                                          double d_lambda, float& intersection_r,
                                          float& intersection_phi, double& intersection_fraction,
                                          Vec4& intersection_position, Vec4& intersection_tangent,
                                          bool* transverse_event, const Vec4* increment) {
    if (transverse_event) *transverse_event = false;
    const double start_z = start_position(3);
    const double end_z = end_position(3);
    if (!std::isfinite(start_z) || !std::isfinite(end_z) || !std::isfinite(d_lambda) ||
        !(d_lambda > 0.0)) {
        return false;
    }

    // z(s) is a cubic under the accepted-segment Hermite interpolant. Isolate
    // roots on the monotone intervals separated by z'(s)=0 rather than using
    // endpoint signs: a cubic can touch the plane or cross it twice while its
    // endpoints remain on the same side.
    const double dz_start = d_lambda * start_tangent(3);
    const double dz_end = d_lambda * end_tangent(3);
    const auto polynomial =
        increment ? std::optional{detail::MakeIncrementHermite(start_position, start_tangent,
                                                               end_tangent, d_lambda, *increment)}
                  : std::nullopt;
    const double coefficient_a = polynomial ? d_lambda * polynomial->cubic(3)
                                            : 2.0 * start_z - 2.0 * end_z + dz_start + dz_end;
    const double coefficient_b = polynomial
                                     ? d_lambda * polynomial->quadratic(3)
                                     : -3.0 * start_z + 3.0 * end_z - 2.0 * dz_start - dz_end;
    const double coefficient_c = dz_start;
    const double coefficient_d = start_z;
    if (!std::isfinite(coefficient_a) || !std::isfinite(coefficient_b) ||
        !std::isfinite(coefficient_c) || !std::isfinite(coefficient_d)) {
        return false;
    }

    const double scale = std::max({1.0, std::abs(coefficient_a), std::abs(coefficient_b),
                                   std::abs(coefficient_c), std::abs(coefficient_d)});
    const double root_tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    const double fraction_tolerance = 256.0 * std::numeric_limits<double>::epsilon();
    const auto evaluate_z = [&](double fraction) {
        return ((coefficient_a * fraction + coefficient_b) * fraction + coefficient_c) * fraction +
               coefficient_d;
    };
    const auto radius_at = [&](double fraction) {
        const AcceptedTraceSegmentSample sample =
            SampleAcceptedTraceSegment(start_position, start_tangent, end_position, end_tangent,
                                       d_lambda, fraction, increment);
        const coordinates::Vec4Cart cart{sample.position(0), sample.position(1), sample.position(2),
                                         sample.position(3)};
        return std::pair{sample, coordinates::KerrSchildRadius(cart, cached_a_ * cached_m_)};
    };
    const auto accept_fraction = [&](double fraction) {
        const auto [sample, radius] = radius_at(fraction);
        if (!std::isfinite(radius) || radius < config_.disk_inner || radius > config_.disk_outer) {
            return false;
        }
        if (transverse_event) {
            const double normal_derivative =
                (3.0 * coefficient_a * fraction + 2.0 * coefficient_b) * fraction + coefficient_c;
            *transverse_event = std::abs(normal_derivative) > root_tolerance;
        }
        intersection_fraction = fraction;
        intersection_position = sample.position;
        intersection_tangent = sample.tangent;
        intersection_r = static_cast<float>(radius);
        intersection_phi = static_cast<float>(std::atan2(sample.position(2), sample.position(1)));
        return true;
    };

    if (std::abs(coefficient_a) <= root_tolerance && std::abs(coefficient_b) <= root_tolerance &&
        std::abs(coefficient_c) <= root_tolerance && std::abs(coefficient_d) <= root_tolerance) {
        // A ray contained in the equatorial plane intersects the disk where it
        // first enters the radial annulus. The governed CPU session caps an
        // accepted step at 0.1 M, far below the minimum supported annulus width.
        if (accept_fraction(0.0)) return true;
        constexpr int kRadialBrackets = 64;
        double lower = 0.0;
        for (int interval = 1; interval <= kRadialBrackets; ++interval) {
            const double upper = static_cast<double>(interval) / kRadialBrackets;
            const double radius = radius_at(upper).second;
            const bool inside = std::isfinite(radius) && radius >= config_.disk_inner &&
                                radius <= config_.disk_outer;
            if (inside) {
                double outside_fraction = lower;
                double inside_fraction = upper;
                for (int iteration = 0; iteration < 64; ++iteration) {
                    const double midpoint = 0.5 * (outside_fraction + inside_fraction);
                    const double midpoint_radius = radius_at(midpoint).second;
                    const bool midpoint_inside = std::isfinite(midpoint_radius) &&
                                                 midpoint_radius >= config_.disk_inner &&
                                                 midpoint_radius <= config_.disk_outer;
                    if (midpoint_inside) {
                        inside_fraction = midpoint;
                    } else {
                        outside_fraction = midpoint;
                    }
                }
                return accept_fraction(inside_fraction);
            }
            lower = upper;
        }
        return false;
    }

    std::array<double, 4> breakpoints{0.0, 1.0, 1.0, 1.0};
    std::size_t breakpoint_count = 2;
    const double derivative_discriminant =
        coefficient_b * coefficient_b - 3.0 * coefficient_a * coefficient_c;
    const double discriminant_scale = std::max(
        {1.0, coefficient_b * coefficient_b, std::abs(3.0 * coefficient_a * coefficient_c)});
    const double discriminant_tolerance =
        128.0 * std::numeric_limits<double>::epsilon() * discriminant_scale;
    if (std::abs(coefficient_a) > root_tolerance &&
        derivative_discriminant >= -discriminant_tolerance) {
        const double root = std::sqrt(std::max(derivative_discriminant, 0.0));
        const double first = (-coefficient_b - root) / (3.0 * coefficient_a);
        const double second = (-coefficient_b + root) / (3.0 * coefficient_a);
        if (first > 0.0 && first < 1.0) breakpoints[breakpoint_count++] = first;
        if (second > 0.0 && second < 1.0) breakpoints[breakpoint_count++] = second;
    } else if (std::abs(coefficient_b) > root_tolerance) {
        const double critical = -coefficient_c / (2.0 * coefficient_b);
        if (critical > 0.0 && critical < 1.0) breakpoints[breakpoint_count++] = critical;
    }
    std::sort(breakpoints.begin(), breakpoints.end());

    double previous_candidate = -1.0;
    const auto consider = [&](double fraction) {
        if (previous_candidate >= 0.0 &&
            std::abs(fraction - previous_candidate) <= fraction_tolerance) {
            return false;
        }
        previous_candidate = fraction;
        return accept_fraction(fraction);
    };
    for (std::size_t interval = 0; interval + 1 < breakpoint_count; ++interval) {
        const double lower = breakpoints[interval];
        const double upper = breakpoints[interval + 1];
        const double lower_z = evaluate_z(lower);
        const double upper_z = evaluate_z(upper);
        if (std::abs(lower_z) <= root_tolerance && consider(lower)) return true;
        if ((lower_z < 0.0) != (upper_z < 0.0)) {
            double root_lower = lower;
            double root_upper = upper;
            double root_lower_z = lower_z;
            for (int iteration = 0; iteration < 64; ++iteration) {
                const double midpoint = 0.5 * (root_lower + root_upper);
                const double midpoint_z = evaluate_z(midpoint);
                if ((root_lower_z < 0.0) == (midpoint_z < 0.0)) {
                    root_lower = midpoint;
                    root_lower_z = midpoint_z;
                } else {
                    root_upper = midpoint;
                }
            }
            if (consider(0.5 * (root_lower + root_upper))) return true;
        }
    }
    const double final_z = evaluate_z(1.0);
    if (std::abs(final_z) <= root_tolerance && consider(1.0)) return true;
    return false;
}

bool GeodesicTracer::FindDiskIntersection(const DopriPositionSegment& segment,
                                          float& intersection_r, float& intersection_phi,
                                          double& intersection_fraction,
                                          Vec4& intersection_position, Vec4& intersection_tangent,
                                          bool* transverse_event) {
    if (transverse_event) *transverse_event = false;
    if (!segment.IsFinite()) return false;
    const auto coefficients = detail::DopriPositionCoefficients(segment);
    double scale = 1.0;
    bool coplanar = true;
    for (const auto& coefficient : coefficients) {
        scale = std::max(scale, std::abs(coefficient(3)));
        coplanar = coplanar && coefficient(3) == 0.0;
    }
    const double tolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    const auto accept = [&](double fraction) {
        const auto sample = segment.Sample(fraction);
        const coordinates::Vec4Cart cart{sample.position(0), sample.position(1), sample.position(2),
                                         sample.position(3)};
        const double radius = coordinates::KerrSchildRadius(cart, cached_a_ * cached_m_);
        if (!FiniteVector(sample.position) || !FiniteVector(sample.tangent) ||
            !std::isfinite(radius) || radius < config_.disk_inner || radius > config_.disk_outer)
            return false;
        if (transverse_event)
            *transverse_event = std::abs(sample.tangent(3) * segment.interval) > tolerance;
        intersection_fraction = fraction;
        intersection_position = sample.position;
        intersection_tangent = sample.tangent;
        intersection_r = static_cast<float>(radius);
        intersection_phi = static_cast<float>(std::atan2(sample.position(2), sample.position(1)));
        return true;
    };
    if (!coplanar) {
        const auto roots = FindDiskPlaneRoots(segment);
        for (int index = 0; index < roots.count; ++index)
            if (accept(roots.values[static_cast<std::size_t>(index)])) return true;
        return false;
    }

    // In the equatorial plane, annulus edges are circles of radius hypot(r,a).
    // Partition at every quartic-circle contact rather than sampling a grid.
    std::array<double, 18> boundaries{};
    std::size_t count = 1;
    boundaries[count++] = segment.parameter_limit;
    for (double radius :
         {static_cast<double>(config_.disk_inner), static_cast<double>(config_.disk_outer)}) {
        const double axis = std::hypot(radius, cached_a_ * cached_m_);
        if (!(std::isfinite(axis) && axis > 0.0)) return false;
        std::array<double, 9> polynomial{};
        const int dominant = std::abs(coefficients[0](1)) >= std::abs(coefficients[0](2)) ? 1 : 2;
        const double origin = std::abs(coefficients[0](dominant) / axis);
        const double other_origin = coefficients[0](3 - dominant) / axis;
        polynomial[0] = (origin - 1.0) * (origin + 1.0) + other_origin * other_origin;
        for (int power = 0; power <= 4; ++power)
            for (int other = 0; other <= 4; ++other)
                if (power + other != 0)
                    for (int spatial = 1; spatial <= 2; ++spatial)
                        polynomial[power + other] += (coefficients[power](spatial) / axis) *
                                                     (coefficients[other](spatial) / axis);
        const auto roots = detail::FindDopriRoots(polynomial, segment.parameter_limit);
        for (int index = 0; index < roots.count; ++index)
            boundaries[count++] = roots.values[static_cast<std::size_t>(index)];
    }
    std::sort(boundaries.begin(), boundaries.begin() + static_cast<std::ptrdiff_t>(count));
    for (std::size_t index = 0; index < count; ++index) {
        if (accept(boundaries[index])) return true;
        if (index + 1 == count || !(boundaries[index] < boundaries[index + 1])) continue;
        double inside = (boundaries[index] + boundaries[index + 1]) * 0.5;
        if (!accept(inside)) continue;
        double outside = boundaries[index];
        for (int iteration = 0; iteration < 64; ++iteration) {
            const double middle = (outside + inside) * 0.5;
            if (accept(middle))
                inside = middle;
            else
                outside = middle;
        }
        return accept(inside);
    }
    return false;
}

// =============================================================================
// Initialise a Lightray from a camera ray.
// =============================================================================
Lightray GeodesicTracer::InitializeLightray(const CameraRay& camera_ray,
                                            relativity::ObserverFrame* launch_frame,
                                            GeodesicVariations* launch_variations,
                                            bool* detector_capture,
                                            const DetectorCameraLaunch* detector_launch) {
    Lightray ray{};
    IMetric& observer_metric = outgoing_chart_ ? outgoing_chart_->Source() : *metric_;
    const double spin = cached_a_ * cached_m_;
    auto launch = detector_launch  ? std::optional{detector_launch->central}
                  : step_executor_ ? step_executor_->Launch(observer_metric, spin, camera_ray)
                                   : LaunchCameraRay(observer_metric, spin, camera_ray);
    if (!launch) {
        ray.terminated = 3;
        return ray;
    }
    if (detector_capture) {
        const auto* family = dynamic_cast<const KerrSchildFamily*>(&observer_metric);
        const auto budget = static_cast<unsigned>(config_.max_steps);
        *detector_capture =
            family &&
            (detector_launch ? relativity::CertifyKerrDetectorCapture(
                                   family->GetParams(), detector_launch->position,
                                   detector_launch->tangent, budget)
                             : relativity::CertifyKerrDetectorCapture(
                                   family->GetParams(), launch->position, launch->tangent, budget));
    }
    if (outgoing_chart_) {
        const auto mapping = outgoing_chart_->FromIngoing(launch->position);
        if (!mapping) {
            ray.position = launch->position;
            ray.terminated = 3;
            return ray;
        }
        launch->position = mapping->position;
        launch->tangent = mapping->Apply(launch->tangent);
        launch->observer.time = mapping->Apply(launch->observer.time);
        for (auto& axis : launch->observer.spatial) axis = mapping->Apply(axis);
        for (auto& column : launch->variations) {
            column.displacement = mapping->Apply(column.displacement);
            column.derivative = mapping->Apply(column.derivative);
        }
    }
    ray.position = launch->position;
    ray.velocity = launch->tangent;
    if (launch_frame) *launch_frame = launch->observer;
    if (launch_variations) *launch_variations = launch->variations;

    // Initialise the remaining fields.
    Vec4 vel_for_accel;
    vel_for_accel(0) = ray.velocity(0);
    vel_for_accel(1) = ray.velocity(1);
    vel_for_accel(2) = ray.velocity(2);
    vel_for_accel(3) = ray.velocity(3);

    Vec4 pos_for_accel;
    pos_for_accel(0) = ray.position(0);
    pos_for_accel(1) = ray.position(1);
    pos_for_accel(2) = ray.position(2);
    pos_for_accel(3) = ray.position(3);

    ray.acceleration = Geodesic::CalculateAcceleration(vel_for_accel, pos_for_accel, metric_);

    ray.proper_time = 0.0f;
    ray.coordinate_time = 0.0f;
    ray.step_size = config_.integrator.initial_step;
    ray.terminated = 0;
    // -ray.velocity is the physical future photon.  The frame construction
    // normalises its launch frequency -(-k).u_camera to exactly one.
    ray.ku_uobsu = 1.0f;

    return ray;
}

void GeodesicTracer::InitPolarisationFrame(const Lightray& ray,
                                           const std::array<Vec4, 2>& launch_screen,
                                           PolarisationFrame& frame) {
    Vec4 position = ray.position;
    Vec4 velocity = ray.velocity;

    frame.reference.position = position;
    frame.reference.velocity = velocity;
    frame.reference.polarisation = launch_screen[0];
    frame.reference.affine = 0.0;

    frame.perpendicular.position = position;
    frame.perpendicular.velocity = velocity;
    frame.perpendicular.polarisation = launch_screen[1];
    frame.perpendicular.affine = 0.0;

    ReconditionPolarisationFrame(frame, position, velocity);
}

void GeodesicTracer::AdvancePolarisationFrame(PolarisationFrame& frame, const Vec4& end_position,
                                              const Vec4& end_tangent, double d_lambda,
                                              const CoupledSegmentSample* midpoint) {
    SIRIUS_PRE(d_lambda > 0.0);
    const Vec4 start_position = frame.reference.position;
    const Vec4 start_tangent = frame.reference.velocity;
    const auto transport = [&](const Vec4& initial) {
        if (!midpoint)
            return ParallelTransportAlongAcceptedSegment(*metric_, start_position, start_tangent,
                                                         end_position, end_tangent, d_lambda,
                                                         initial);
        // Keep the existing RK4 connection transport, using the retained
        // physical midpoint instead of fitting another central-ray curve.
        const auto rhs = [&](const Vec4& position, const Vec4& tangent, const Vec4& value) {
            Metric4d metric;
            Tensor<Dual<double>, 4, 4, 4> derivatives;
            metric_->Evaluate(position, metric, derivatives);
            return NegConnectionContraction(TensorOps::Christoffel(metric, derivatives), tangent,
                                            value);
        };
        const Vec4 first = rhs(start_position, start_tangent, initial);
        const Vec4 second =
            rhs(midpoint->ray.position, midpoint->ray.velocity, initial + first * (0.5 * d_lambda));
        const Vec4 third = rhs(midpoint->ray.position, midpoint->ray.velocity,
                               initial + second * (0.5 * d_lambda));
        const Vec4 fourth = rhs(end_position, end_tangent, initial + third * d_lambda);
        return initial + (first + second * 2.0 + third * 2.0 + fourth) * (d_lambda / 6.0);
    };
    frame.reference.polarisation = transport(frame.reference.polarisation);
    frame.perpendicular.polarisation = transport(frame.perpendicular.polarisation);
    frame.reference.position = end_position;
    frame.reference.velocity = end_tangent;
    frame.reference.affine += d_lambda;
    frame.perpendicular.position = end_position;
    frame.perpendicular.velocity = end_tangent;
    frame.perpendicular.affine += d_lambda;
}

bool GeodesicTracer::ReconditionPolarisationFrame(PolarisationFrame& frame, const Vec4& position,
                                                  const Vec4& velocity) {
    // Reset the carrier path to the accepted RK45 endpoint and project
    // numerical transport drift back into the Eulerian observer's physical
    // Sachs screen. A coordinate-time basis vector is not generally timelike
    // (notably inside the Kerr ergosphere), so it cannot define this screen.
    // This is a transport gauge, not the public catalogue's observer. Use the
    // regular live chart's Eulerian observer: mapping the ingoing observer into
    // the outgoing chart becomes ill-conditioned at the past horizon. Gauge
    // additions parallel to k do not change the measured disk polarisation.
    const auto sky = SampleEulerianSky(*metric_, position, velocity);
    if (!sky || !FiniteVector(frame.reference.polarisation) ||
        !FiniteVector(frame.perpendicular.polarisation))
        return false;

    frame.reference.position = position;
    frame.reference.velocity = velocity;
    const auto reference = relativity::ProjectToObserverScreen(
        sky->metric, sky->observer.time, velocity, frame.reference.polarisation);
    if (!reference) return false;
    frame.reference.polarisation = *reference;

    frame.perpendicular.position = position;
    frame.perpendicular.velocity = velocity;
    const auto projected_perpendicular = relativity::ProjectToObserverScreen(
        sky->metric, sky->observer.time, velocity, frame.perpendicular.polarisation);
    if (!projected_perpendicular) return false;
    Vec4 perpendicular = *projected_perpendicular;
    perpendicular -=
        frame.reference.polarisation *
        TensorOps::InnerProduct(perpendicular, frame.reference.polarisation, sky->metric);
    const double norm = TensorOps::InnerProduct(perpendicular, perpendicular, sky->metric);
    if (!std::isfinite(norm) || !(norm > 0.0)) return false;
    frame.perpendicular.polarisation = perpendicular / std::sqrt(norm);
    return FiniteVector(frame.perpendicular.polarisation);
}

void GeodesicTracer::SetDiskPolarisation(const PolarisationFrame& frame,
                                         TraceResult::DiskCrossing& crossing) {
    const Vec4& position = frame.reference.position;
    const Vec4& past_wave = frame.reference.velocity;
    const Vec4 physical_wave = past_wave * -1.0;

    Metric4d g;
    Tensor<Dual<double>, 4, 4, 4> dg;
    metric_->Evaluate(position, g, dg);

    // Equatorial Page-Thorne emitter: u is the normalised circular worldline
    // with angular velocity Omega. At z=0 the Cartesian Kerr-Schild azimuth has
    // the same fixed-r derivative as Boyer-Lindquist phi.
    const double x = position(1);
    const double y = position(2);
    const coordinates::Vec4Cart crossing_cart{position(0), x, y, position(3)};
    const double orbital_radius =
        coordinates::KerrSchildRadius(crossing_cart, cached_a_ * cached_m_);
    const double omega = ComputeOrbitalVelocity(static_cast<float>(orbital_radius));
    Vec4 emitter;
    emitter(0) = 1.0;
    emitter(1) = -omega * y;
    emitter(2) = omega * x;
    const double emitter_norm = TensorOps::InnerProduct(emitter, emitter, g);
    SIRIUS_PRE(emitter_norm < 0.0);
    emitter = emitter / std::sqrt(-emitter_norm);

    const double emitted_frequency = -TensorOps::InnerProduct(emitter, physical_wave, g);
    SIRIUS_PRE(emitted_frequency > 0.0);
    const Vec4 photon_direction = physical_wave / emitted_frequency - emitter;

    Vec4 disk_normal;
    disk_normal(3) = 1.0;
    const double normal_norm = TensorOps::InnerProduct(disk_normal, disk_normal, g);
    SIRIUS_PRE(normal_norm > 0.0);
    disk_normal = disk_normal / std::sqrt(normal_norm);

    const float inclination_cosine = static_cast<float>(
        std::clamp(std::abs(TensorOps::InnerProduct(photon_direction, disk_normal, g)), 0.0, 1.0));
    const auto atmosphere =
        polarised_emission::ChandrasekharElectronScatteringAtmosphere(inclination_cosine);
    SIRIUS_PRE(atmosphere.has_value());
    crossing.polarisation_degree = atmosphere->linear_polarisation_degree;
    crossing.polarisation_intensity_scale = atmosphere->intensity_scale;

    // Normal emission is unpolarised. Its meridian and EVPA are undefined,
    // while the physical Stokes Q and U are exactly zero. Publish a finite
    // canonical angle before attempting the degenerate screen projection.
    if (crossing.polarisation_degree == 0.0f) {
        crossing.polarisation_evpa = 0.0f;
        crossing.polarisation_valid = true;
        return;
    }

    // The electric vector of the represented semi-infinite scattering atmosphere is
    // parallel to the disk plane, hence perpendicular to the disk normal
    // projected into the emitter's physical screen.  The emitter worldline,
    // rather than a coordinate-time basis vector, defines that local screen.
    const auto meridian_screen =
        relativity::ProjectToObserverScreen(g, emitter, past_wave, disk_normal);
    SIRIUS_PRE(meridian_screen.has_value());
    const Vec4& meridian = *meridian_screen;
    const double meridian_reference =
        TensorOps::InnerProduct(meridian, frame.reference.polarisation, g);
    const double meridian_perpendicular =
        TensorOps::InnerProduct(meridian, frame.perpendicular.polarisation, g);
    const double meridian_angle = std::atan2(meridian_perpendicular, meridian_reference);
    crossing.polarisation_evpa = static_cast<float>(
        std::remainder(meridian_angle + std::numbers::pi / 2.0, std::numbers::pi));
    crossing.polarisation_valid = true;
}

// =============================================================================
// Main trace.
// =============================================================================
TraceResult GeodesicTracer::Trace(const CameraRay& camera_ray) {
    return TraceTo(camera_ray, false);
}

std::optional<TraceResult> GeodesicTracer::TraceImageRay(const CameraRay& camera_ray) {
    bool captured = false;
    auto trace = TraceTo(camera_ray, false, &captured);
    if (captured && !trace.cancelled && !trace.numerical_failure) return std::nullopt;
    return trace;
}

TraceResult GeodesicTracer::TracePointSource(const CameraRay& camera_ray) {
    return TraceTo(camera_ray, true);
}

std::optional<DetectorCameraLaunch> ProjectDetectorLaunch(const DetectorLaunchFrame& frame,
                                                          const CameraRay& ray) {
    using namespace relativity::finite_tail_detail;
    const auto& key = frame.pupil;
    if (!RoundingEnvironment() || !ray.active || !IsRepresentedCameraRay(ray) || !ray.phase_space ||
        !key.phase_space || ray.beta_forward != key.beta_forward || ray.beta_up != key.beta_up ||
        ray.beta_right != key.beta_right || ray.aperture_right != key.aperture_right ||
        ray.aperture_up != key.aperture_up ||
        ray.phase_space->pupil_right != key.phase_space->pupil_right ||
        ray.phase_space->pupil_up != key.phase_space->pupil_up)
        return std::nullopt;
    for (int i = 0; i < 4; ++i)
        if (ray.origin(i) != key.origin(i)) return std::nullopt;

    const std::array n{Range(ray.direction(1)), Range(ray.direction(2)), Range(ray.direction(3))};
    const Range norm = sqrt(Square(n[0]) + Square(n[1]) + Square(n[2]));
    const std::array unit{n[0] / norm, n[1] / norm, n[2] / norm};
    std::array<std::array<Range, 3>, 4> differential;
    for (int col = 0; col < 4; ++col) {
        std::array<Range, 3> d;
        Range parallel;
        for (int axis = 0; axis < 3; ++axis) {
            d[axis] = Range(ray.phase_space->direction[axis][col]);
            parallel = parallel + d[axis] * unit[axis];
        }
        for (int axis = 0; axis < 3; ++axis)
            differential[col][axis] = (d[axis] - unit[axis] * parallel) / norm;
    }

    const auto project = [](Range enclosure, double& value) {
        if (!enclosure.Finite()) return false;
        value = std::midpoint(enclosure.lo, enclosure.hi);
        return MidpointError(enclosure) <=
               relativity::KerrInfinityConfig{}.input_constraint_tolerance *
                   std::max(1.0, std::abs(value));
    };
    DetectorCameraLaunch result;
    result.position = frame.position;
    auto& launch = result.central;
    for (int mu = 0; mu < 4; ++mu) {
        Range k = Range(0.0) - frame.tetrad[0][mu];
        for (int axis = 0; axis < 3; ++axis) k = k + unit[axis] * frame.tetrad[axis + 1][mu];
        result.tangent[mu] = k;
        if (!project(frame.position[mu], launch.position(mu)) || !project(k, launch.tangent(mu)) ||
            !project(frame.tetrad[0][mu], launch.observer.time(mu)))
            return std::nullopt;
        for (int axis = 0; axis < 3; ++axis)
            if (!project(frame.tetrad[axis + 1][mu], launch.observer.spatial[axis](mu)))
                return std::nullopt;
        for (int col = 0; col < 4; ++col) {
            Range v = frame.covariant[0][col][mu];
            for (int axis = 0; axis < 3; ++axis)
                v = v + unit[axis] * frame.covariant[axis + 1][col][mu] +
                    differential[col][axis] * frame.tetrad[axis + 1][mu];
            if (!project(frame.displacement[col][mu], launch.variations[col].displacement(mu)) ||
                !project(v, launch.variations[col].derivative(mu)))
                return std::nullopt;
        }
    }
    return result;
}

std::optional<TraceResult> GeodesicTracer::TraceDetectorRay(const CameraRay& camera_ray,
                                                            const DetectorLaunchFrame* pupil) {
    std::optional<DetectorCameraLaunch> launch;
    if (pupil && DetectorCaptureAllowed(config_)) {
        const auto* family = dynamic_cast<const KerrSchildFamily*>(metric_);
        if (family) {
            const auto parameters = family->GetParams();
            if (pupil->metric ==
                std::array{parameters.M, parameters.a, parameters.Q, parameters.Lambda})
                launch = ProjectDetectorLaunch(*pupil, camera_ray);
        }
    }
    bool captured = false;
    auto trace = TraceTo(camera_ray, true, &captured, launch ? &*launch : nullptr);
    if (captured && !trace.cancelled && !trace.numerical_failure) return std::nullopt;
    return trace;
}

std::optional<DetectorLaunchFrame> GeodesicTracer::PrepareDetectorPupil(const CameraRay& pupil) {
    const auto* family = dynamic_cast<const KerrSchildFamily*>(metric_);
    if (!step_executor_ || !family || !family->HasHorizon() || !DetectorCaptureAllowed(config_) ||
        (should_cancel_ && should_cancel_()))
        return std::nullopt;
    const auto parameters = family->GetParams();
    if (parameters.Q != 0 || parameters.Lambda != 0 || !(parameters.M > std::abs(parameters.a)))
        return std::nullopt;
    CacheMetricParameters();
    return step_executor_->EncloseDetectorLaunchFrame(*metric_, cached_a_ * cached_m_, pupil);
}

bool GeodesicTracer::CertifyFixedPupilDetectorRegion(
    LensType lens, const CameraConfig& camera, const DetectorLaunchFrame& prepared,
    const std::array<DetectorLaunchFrame::Range, 2>& film_bounds, unsigned splits) {
    using namespace relativity::finite_tail_detail;
    const auto* family = dynamic_cast<const KerrSchildFamily*>(metric_);
    const auto cancelled = [&] { return should_cancel_ && should_cancel_(); };
    if (!family || !DetectorCaptureAllowed(config_) || !RoundingEnvironment() ||
        !camera_detail::SupportsFixedPupilFilm(lens, camera) ||
        !std::ranges::all_of(film_bounds, &Range::Finite) || cancelled())
        return false;
    const auto parameters = family->GetParams();
    if (prepared.metric != std::array{parameters.M, parameters.a, parameters.Q, parameters.Lambda})
        return false;
    const auto* frame = &prepared;
    const auto& pupil = frame->pupil;

    const Range focus(camera.focus_distance);
    const auto prove = [&](const std::array<Range, 2>& box) {
        const auto q = camera_detail::FixedPupilFilmVector(box[0], box[1], camera, lens, pupil);
        const std::array magnitude{Abs(q[0]), Abs(q[1]), Abs(q[2])};
        std::array<Range, 3> ray;
        if (lens == LensType::Pinhole) {
            if (pupil.aperture_up != 0.0 || pupil.aperture_right != 0.0 ||
                !std::ranges::all_of(magnitude, &Range::Finite))
                return false;
            // The common positive hypot scale cancels in the second
            // normalization. A represented camera ray has a component above
            // 1/2 in magnitude, so length < 4*max(|q|). Rescale the rounded
            // q[i]/length and enclose relative error and gradual underflow.
            constexpr double epsilon = std::numeric_limits<double>::epsilon();
            constexpr double subnormal = std::numeric_limits<double>::denorm_min();
            const double maximum = std::max({magnitude[0].hi, magnitude[1].hi, magnitude[2].hi});
            const double tiny = (Range(4.0 * subnormal) * Range(maximum)).hi;
            for (unsigned i = 0; i < ray.size(); ++i)
                ray[i] = q[i] * Range(1.0 - epsilon, 1.0 + epsilon) + Range(-tiny, tiny);
        } else {
            // Keep the scale fixed across this enclosure. Film near and
            // beyond the side of a wide field can use the ordinary detector.
            if (magnitude[1].hi > focus.lo || magnitude[2].hi > focus.lo) return false;
            const auto length = camera_detail::ThinLensFilmLength(magnitude, focus);
            for (unsigned i = 0; i < ray.size(); ++i) ray[i] = q[i] / length;
        }
        // RayCamera re-normalizes the represented directions before applying
        // the fixed observer tetrad. This encloses that same null family.
        const auto norm = sqrt(Square(ray[0]) + Square(ray[1]) + Square(ray[2]));
        const std::array n{ray[0] / norm, ray[1] / norm, ray[2] / norm};
        std::array<Range, 4> tangent;
        for (int i = 0; i < 4; ++i)
            tangent[i] = Range(0.0) - frame->tetrad[0][i] + frame->tetrad[1][i] * n[0] +
                         frame->tetrad[2][i] * n[1] + frame->tetrad[3][i] * n[2];
        const auto budget = static_cast<unsigned>(config_.max_steps);
        if (relativity::CertifyKerrDetectorCapture(parameters, frame->position, tangent, budget))
            return true;
        if (splits == 0 || !(n[1].hi - n[1].lo < 1e-3 && n[2].hi - n[2].lo < 1e-3)) return false;
        return relativity::CertifyCorrelatedKerrDetectorCapture(parameters, frame->position,
                                                                frame->tetrad, n, budget);
    };
    // Splitting only the film bounds tightens the enclosure without another
    // device launch. One unproved box sends the whole sample to the detector.
    const auto cover = [&](this const auto& self, std::array<Range, 2> box,
                           unsigned depth) -> bool {
        if (cancelled()) return false;
        if (prove(box)) return true;
        if (depth == 0) return false;
        const int axis = box[0].hi - box[0].lo >= box[1].hi - box[1].lo ? 0 : 1;
        const auto [low, high] = box[axis];
        const double middle = std::midpoint(low, high);
        if (!(low < middle && middle < high)) return false;
        box[axis].hi = middle;
        if (!self(box, depth - 1)) return false;
        box[axis] = Range(middle, high);
        return self(box, depth - 1);
    };
    return cover(film_bounds, std::min(splits, 4U)) && !cancelled();
}

TraceResult GeodesicTracer::TraceTo(const CameraRay& camera_ray, bool allow_infinity_handoff,
                                    bool* detector_capture,
                                    const DetectorCameraLaunch* detector_launch) {
    struct ExecutionScope {
        TraceStepExecutor* executor;
        ~ExecutionScope() {
            if (executor) executor->EndTrace();
        }
    } scope{step_executor_};
    if (step_executor_) step_executor_->BeginTrace();
    if (should_cancel_ && should_cancel_()) {
        TraceResult cancelled;
        cancelled.cancelled = true;
        return cancelled;
    }
    auto* family = dynamic_cast<KerrSchildFamily*>(metric_);
    if (family && family->HasHorizon()) {
        CacheMetricParameters();
        OutgoingKerrSchild outgoing(*family);
        GeodesicTracer worker(&outgoing, config_);
        worker.outgoing_chart_ = &outgoing;
        worker.step_executor_ = step_executor_;
        worker.should_cancel_ = should_cancel_;
        worker.polarisation_observer_ = polarisation_observer_;
        // The radial disk profile is immutable during one trace. Reuse the
        // cached profile without moving or mutating the public tracer's state.
        worker.page_thorne_disk_ = page_thorne_disk_;
        worker.page_thorne_reference_temperature_ = page_thorne_reference_temperature_;
        worker.page_thorne_cached_m_ = page_thorne_cached_m_;
        worker.page_thorne_cached_a_ = page_thorne_cached_a_;
        return worker.TraceInCurrentChart(camera_ray, allow_infinity_handoff, detector_capture,
                                          detector_launch);
    }
    return TraceInCurrentChart(camera_ray, allow_infinity_handoff, detector_capture,
                               detector_launch);
}

TraceResult GeodesicTracer::TraceInCurrentChart(const CameraRay& camera_ray,
                                                bool allow_infinity_handoff, bool* detector_capture,
                                                const DetectorCameraLaunch* detector_launch) {
    SIRIUS_PRE(IsRepresentedCameraRay(camera_ray) && camera_ray.active);
    TraceResult result;
    result.steps_taken = 0;
    result.numerical_failure = false;
    const auto cancelled_result = [&] {
        TraceResult cancelled;
        cancelled.cancelled = true;
        cancelled.steps_taken = result.steps_taken;
        return cancelled;
    };
    if (should_cancel_ && should_cancel_()) return cancelled_result();

    CacheMetricParameters();

    const auto ellis_throat_radius = metric_->IsotropicEllisThroatRadius();
    const bool two_sheet_ellis =
        ellis_throat_radius.has_value() && config_.wormhole_topology == WormholeTopology::TwoSheet;
    const double opposite_escape_radius = two_sheet_ellis
                                              ? (*ellis_throat_radius * *ellis_throat_radius) /
                                                    static_cast<double>(config_.escape_radius)
                                              : 0.0;
    SIRIUS_ASSERT(!two_sheet_ellis ||
                  (std::isfinite(opposite_escape_radius) && opposite_escape_radius > 0.0 &&
                   opposite_escape_radius < *ellis_throat_radius));

    relativity::ObserverFrame launch_frame;
    GeodesicVariations launch_variations;
    bool* const image_capture = !allow_infinity_handoff ? detector_capture : nullptr;
    if (!DetectorCaptureAllowed(config_)) detector_capture = nullptr;
    Lightray ray = InitializeLightray(camera_ray, &launch_frame, &launch_variations,
                                      detector_capture, detector_launch);
    const auto original_launch = [&] {
        return TraceInCurrentChart(camera_ray, allow_infinity_handoff, detector_capture, nullptr);
    };
    // Initialization can return a device refusal after cancellation arrives.
    // Give cancellation the same precedence as after an attempted interval.
    if (should_cancel_ && should_cancel_()) return cancelled_result();

    if (ray.terminated != 0 || HasInvalidState(ray)) {
        if (detector_launch) return original_launch();
        result.final_position = ray.position;
        result.integrator_termination = ray.terminated;
        result.outcome = TraceResult::Outcome::MaxSteps;
        result.numerical_failure = true;
        return result;
    }
    if (detector_capture && *detector_capture) return result;

    float min_r = 1e10f;

    Vec4 prev_pos;
    for (int i = 0; i < 4; ++i) prev_pos(i) = ray.position(i);

    const std::array<double, 3> launch_direction{camera_ray.direction(1), camera_ray.direction(2),
                                                 camera_ray.direction(3)};
    const auto launch_screen = relativity::ObserverScreenBasis(launch_frame, launch_direction);
    if (detector_launch && !launch_screen) return original_launch();
    SIRIUS_ASSERT(launch_screen.has_value());

    // Kerr-family and moving-warp rays monitor the same two angular and two
    // spatial columns. Projected endpoint and dense/event comparisons expose
    // normalization drift that a pre-projection embedded pair can miss.
    // Output toggles cannot select a different central trajectory.
    const auto* family =
        outgoing_chart_ ? &outgoing_chart_->Source() : dynamic_cast<KerrSchildFamily*>(metric_);
    const auto* warp = dynamic_cast<WarpDriveFamily*>(metric_);
    const bool use_coupled = family != nullptr || warp != nullptr;
    const bool can_handoff_to_infinity =
        allow_infinity_handoff && family && family->GetParams().Q == 0.0 &&
        family->GetParams().Lambda == 0.0 && !config_.finite_causal_boundary;
    // Both disk consumers restrict the oblate Kerr radius to disk_outer.
    // The volume consumer rounds it to float before its membership test, so
    // enclose that rounding too. Vertical extent cannot extend radial support.
    const double disk_support_radius = config_.enable_disk
                                           ? std::nextafter(static_cast<float>(config_.disk_outer),
                                                            std::numeric_limits<float>::infinity())
                                           : 0.0;
    double next_handoff_radius = disk_support_radius;
    const bool can_try_inward_handoff = can_handoff_to_infinity && !config_.enable_disk &&
                                        !config_.enable_polarisation && family->GetParams().a != 0;
    bool tried_inward_handoff = false;
    const bool can_try_spherical_escape =
        step_executor_ && step_executor_->SupportsSphericalEscape() && family &&
        family->GetParams().a == 0.0 && family->GetParams().Q == 0.0 &&
        family->GetParams().Lambda == 0.0 && !allow_infinity_handoff &&
        !config_.finite_causal_boundary && !config_.enable_polarisation;
    const double spherical_strong_limit =
        config_.strong_field_max_step > 0 ? static_cast<double>(config_.strong_field_radius) : 0.0;
    const double spherical_inner_limit = std::max(disk_support_radius, spherical_strong_limit);
    double next_spherical_radius = spherical_inner_limit;
    bool first_spherical_interval = true;
    const bool can_try_dark_capture = can_try_spherical_escape && image_capture &&
                                      config_.enable_disk && !config_.enable_volumetric &&
                                      !config_.enable_ray_bundles &&
                                      config_.strong_field_max_step == 0;
    const relativity::SphericalThinDisk capture_disk{
        std::nextafter(static_cast<float>(config_.disk_inner),
                       -std::numeric_limits<float>::infinity()),
        disk_support_radius};
    bool tried_inside_disk = false;
    Rk45CoupledState coupled;
    std::optional<TraceResult::Beam> admitted_source_maps;
    if (use_coupled) {
        if (family) {
            const auto parameters = family->GetParams();
            coupled.length_scale =
                parameters.M > 0.0 ? parameters.M
                                   : std::hypot(ray.position(1), ray.position(2), ray.position(3));
        } else {
            const auto parameters = warp->GetParams();
            coupled.length_scale = std::max(parameters.R, 1.0 / parameters.sigma);
        }
        coupled.frequency_scale = ray.ku_uobsu;
        // Local estimator allocation from the 1e-4 source-map accuracy goal.
        // Four columns share the budget over the configured maximum attempts;
        // this is an estimator policy, not a global observable-error proof.
        coupled.tolerance = 1.0e-4 / (4.0 * config_.max_steps);
        // The moving wall has nonzero time derivatives. Its variation flow
        // must evaluate the full Hessian rather than freeze the t column.
        coupled.stationary = family != nullptr;
        if (camera_ray.phase_space) {
            coupled.variations = launch_variations;
            for (int column = 0; column < 2; ++column) {
                coupled.column_scale[column] =
                    std::hypot(camera_ray.phase_space->direction[0][column],
                               camera_ray.phase_space->direction[1][column],
                               camera_ray.phase_space->direction[2][column]);
            }
            for (int column = 2; column < 4; ++column) {
                const double pupil_scale = std::hypot(camera_ray.phase_space->pupil_right[column],
                                                      camera_ray.phase_space->pupil_up[column]);
                if (pupil_scale > 0.0)
                    coupled.column_scale[column] = pupil_scale / coupled.length_scale;
            }
        } else {
            for (int column = 0; column < 2; ++column) {
                coupled.variations[column].derivative =
                    (*launch_screen)[column] * coupled.frequency_scale;
                coupled.variations[column + 2].displacement =
                    (*launch_screen)[column] * coupled.length_scale;
            }
        }
    }

    RayBundle bundle;
    RayBundle previous_bundle;
    Vec4 prev_vel;
    double prev_pt = 0.0;
    double affine_length = 0.0;
    if (config_.enable_ray_bundles) {
        InitBundle(*launch_screen, bundle);
    }
    const auto read_coupled_bundle = [&](const GeodesicVariations& variations, RayBundle& output) {
        const int first = config_.bundle_point_source ? 0 : 2;
        const double scale =
            static_cast<double>(config_.bundle_angular_size) /
            (config_.bundle_point_source ? coupled.frequency_scale : coupled.length_scale);
        if (camera_ray.phase_space && config_.bundle_point_source) {
            const auto angular = CameraAngularVariations(variations, camera_ray.phase_space);
            if (!angular) return false;
            for (int column = 0; column < 2; ++column) {
                output.xi[column] = (*angular)[column].displacement * config_.bundle_angular_size;
                output.V[column] = (*angular)[column].derivative * config_.bundle_angular_size;
            }
        } else {
            for (int column = 0; column < 2; ++column) {
                output.xi[column] = variations[first + column].displacement * scale;
                output.V[column] = variations[first + column].derivative * scale;
            }
        }
        return true;
    };
    PolarisationFrame polarisation_frame;
    PolarisationFrame previous_polarisation_frame;
    if (config_.enable_polarisation) {
        InitPolarisationFrame(ray, *launch_screen, polarisation_frame);
    }
    std::optional<double> observed_polarisation_affine;
    const auto observe_polarisation = [&] {
        if (!config_.enable_polarisation || !polarisation_observer_) return;
        const double affine = polarisation_frame.reference.affine;
        if (observed_polarisation_affine && affine == *observed_polarisation_affine) return;
        observed_polarisation_affine = affine;
        const std::array sample{polarisation_frame.reference, polarisation_frame.perpendicular};
        polarisation_observer_(sample, outgoing_chart_
                                           ? TraceResult::TerminalChart::OutgoingKerrSchild
                                           : TraceResult::TerminalChart::MetricNative);
    };
    observe_polarisation();

    // Schwarzschild-de Sitter has two different past horizons. Outgoing
    // Kerr-Schild coordinates are regular at black-hole capture; ingoing
    // coordinates are regular at the cosmological exit. Switch only between
    // accepted intervals, in their common static region. The static radius
    // maximises f(r)=1-2M/r-Lambda*r*r/3 and stays strictly between both horizons.
    // No affine interval or source contribution is replayed at a chart change.
    const OutgoingKerrSchild* const horizon_chart = outgoing_chart_;
    IMetric* const outgoing_metric = metric_;
    double chart_switch_radius = 0.0;
    if (horizon_chart) {
        const auto parameters = horizon_chart->Source().GetParams();
        if (parameters.Lambda > 0.0) {
            chart_switch_radius = std::cbrt(3.0 * parameters.M / parameters.Lambda);
        }
    }

    // In vacuum the detector needs the infinity map of the launched ray.
    // If the same certified continuation used at a later handoff can already
    // resolve the launch, there is no intervening source or boundary to trace.
    const bool detector_handoff = [&] {
        if (!detector_capture || !can_handoff_to_infinity || !camera_ray.phase_space ||
            !family->HasHorizon())
            return false;
        const auto parameters = family->GetParams();
        const double capture_radius = family->OuterHorizonRadius() * config_.horizon_factor;
        const double minimum_radius =
            std::max(capture_radius, static_cast<double>(config_.strong_field_radius));
        const coordinates::Vec4Cart position{ray.position(0), ray.position(1), ray.position(2),
                                             ray.position(3)};
        const double radius = coordinates::KerrSchildRadius(position, parameters.a);
        if (!(radius > minimum_radius && radius < config_.escape_radius)) return false;
        if (detector_launch && !relativity::CertifyKerrDetectorEscape(
                                   parameters, detector_launch->position, detector_launch->tangent,
                                   minimum_radius, static_cast<unsigned>(config_.max_steps)))
            return false;

        const auto angular = CameraAngularVariations(coupled.variations, camera_ray.phase_space);
        if (!angular) return false;
        relativity::KerrInfinityConfig infinity_config;
        infinity_config.allow_radial_turn = true;
        infinity_config.minimum_turn_radius = minimum_radius;
        infinity_config.maximum_attempts =
            std::min(infinity_config.maximum_attempts, static_cast<unsigned>(config_.max_steps));
        TraceResult::Beam source;
        double turn_radius = 0.0;
        if (!SampleSourceSkyMaps(*metric_, ray.position, ray.velocity,
                                 {(*angular)[0].displacement, (*angular)[1].displacement},
                                 {(*angular)[0].derivative, (*angular)[1].derivative}, 1.0,
                                 outgoing_chart_, source, infinity_config, &turn_radius) ||
            !source.infinity_source_map)
            return false;
        const auto sky = SampleSourceSky(*metric_, ray.position, ray.velocity, outgoing_chart_);
        if (!sky ||
            (config_.enable_ray_bundles && !read_coupled_bundle(coupled.variations, bundle)))
            return false;
        min_r = static_cast<float>(turn_radius > 0 ? turn_radius : radius);
        admitted_source_maps = std::move(source);
        result.outcome = TraceResult::Outcome::Escaped;
        result.final_direction = sky->world_direction;
        return true;
    }();
    if (should_cancel_ && should_cancel_()) return cancelled_result();

    // Only a terminal vacuum result may use the reconstructed launch.
    // Retained integration starts with its original per-ray camera packet.
    if (detector_launch && !detector_handoff) return original_launch();
    for (int step = 0; !detector_handoff && step < config_.max_steps; ++step) {
        if (should_cancel_ && should_cancel_()) return cancelled_result();
        // The previous iteration has finished rejection and event resolution.
        // Rejected trials retain the same affine value and produce no sample.
        observe_polarisation();
        if (chart_switch_radius > 0.0) {
            const bool use_outgoing =
                std::hypot(ray.position(1), ray.position(2), ray.position(3)) < chart_switch_radius;
            if (use_outgoing != (outgoing_chart_ != nullptr)) {
                const auto mapping = use_outgoing ? horizon_chart->FromIngoing(ray.position)
                                                  : horizon_chart->ToIngoing(ray.position);
                if (!mapping) {
                    result.outcome = TraceResult::Outcome::MaxSteps;
                    result.integrator_termination = 3;
                    result.numerical_failure = true;
                    break;
                }
                ray.position = mapping->position;
                ray.velocity = mapping->Apply(ray.velocity);
                if (use_coupled) {
                    for (auto& variation : coupled.variations) {
                        variation.displacement = mapping->Apply(variation.displacement);
                        variation.derivative = mapping->Apply(variation.derivative);
                    }
                }
                if (config_.enable_ray_bundles) {
                    for (int column = 0; column < 2; ++column) {
                        bundle.xi[column] = mapping->Apply(bundle.xi[column]);
                        // V is D xi/dlambda, a vector, not a coordinate derivative.
                        bundle.V[column] = mapping->Apply(bundle.V[column]);
                    }
                }
                if (config_.enable_polarisation) {
                    for (auto* polarised :
                         {&polarisation_frame.reference, &polarisation_frame.perpendicular}) {
                        polarised->position = ray.position;
                        polarised->velocity = ray.velocity;
                        polarised->polarisation = mapping->Apply(polarised->polarisation);
                    }
                }
                outgoing_chart_ = use_outgoing ? horizon_chart : nullptr;
                metric_ = use_outgoing ? outgoing_metric : &horizon_chart->Source();
                ray.coordinate_time = static_cast<float>(ray.position(0));
                ray.acceleration =
                    Geodesic::CalculateAcceleration(ray.velocity, ray.position, metric_);
            }
        }
        for (int i = 0; i < 4; ++i) prev_pos(i) = ray.position(i);
        prev_vel = ray.velocity;
        prev_pt = affine_length;
        if (config_.enable_polarisation) {
            previous_polarisation_frame = polarisation_frame;
        }
        if (config_.enable_ray_bundles) {
            previous_bundle = bundle;
        }

        const double pre_step_radius =
            std::sqrt(static_cast<double>(ray.position(1)) * ray.position(1) +
                      static_cast<double>(ray.position(2)) * ray.position(2) +
                      static_cast<double>(ray.position(3)) * ray.position(3));
        auto step_config = config_.integrator;
        if (config_.strong_field_radius > 0.0f && config_.strong_field_max_step > 0.0f &&
            pre_step_radius < config_.strong_field_radius) {
            step_config.max_step = std::min(step_config.max_step, config_.strong_field_max_step);
            ray.step_size = std::min(ray.step_size, step_config.max_step);
        }
        const double attempted_step = ray.step_size;
        const Lightray previous_ray = ray;
        const auto previous_variations = coupled.variations;
        Rk45CoupledComparison comparison;
        bool success = false;
        if (step_executor_) {
            if (use_coupled)
                success = step_executor_->Step(ray, *metric_, step_config, coupled, comparison);
            else
                ray.terminated = 3;
        } else {
            success = Geodesic::IntegrateStepRk45(ray, metric_, step_config,
                                                  use_coupled ? &coupled : nullptr,
                                                  use_coupled ? &comparison : nullptr);
        }
        result.steps_taken++;
        if (should_cancel_ && should_cancel_()) {
            if (step_executor_) step_executor_->RejectLastInterval();
            return cancelled_result();
        }

        if (ray.terminated || HasInvalidState(ray)) {
            result.outcome = TraceResult::Outcome::MaxSteps;
            result.integrator_termination = ray.terminated;
            result.numerical_failure = ray.terminated != 0 || HasInvalidState(ray);
            break;
        }
        if (!success) {
            if (step_executor_) step_executor_->RejectLastInterval();
            // Error control rejected the step: the state is unchanged and
            // step_size was reduced, so retry. The attempt still counts
            // against max_steps, which bounds the work a stiff region can
            // consume. Treating rejection as termination here used to kill
            // rays at their first rejection with outcome MaxSteps (shaded
            // near-black), which no Kerr-Schild session scene triggered but
            // any metric with a steeper derivative profile did.
            continue;
        }

        double d_lambda = attempted_step;
        const float min_radius_before_step = min_r;
        bool terminal_causal_boundary = false;
        bool terminal_throat_boundary = false;
        bool terminal_horizon_boundary = false;
        bool terminal_opposite_infinity = false;
        bool terminal_outer_boundary = false;

        bool prepared_disk = false;
        float prepared_disk_radius = 0.0f, prepared_disk_phi = 0.0f;
        std::optional<DopriPositionSegment> accepted_dopri;
        std::optional<CoupledSegmentSample> polarisation_midpoint;
        if (use_coupled) {
            const bool has_dopri =
                std::any_of(comparison.dopri_positions.begin(), comparison.dopri_positions.end(),
                            [](const auto& curve) { return curve.has_value(); });
            bool curves_valid = !has_dopri || step_executor_ != nullptr;
            if (has_dopri) {
                for (std::size_t trial = 0; trial < kCoupledTrialCount; ++trial) {
                    const auto& curve = comparison.dopri_positions[trial];
                    const double interval = attempted_step / (trial < 2 ? 1.0 : 2.0);
                    curves_valid = curves_valid && curve && curve->IsFinite() &&
                                   curve->parameter_limit == 1.0 && curve->interval == interval;
                }
            }
            if (!curves_valid) {
                if (step_executor_) step_executor_->RejectLastInterval();
                ray = previous_ray;
                coupled.variations = previous_variations;
                coupled.failure = CoupledStepFailure::InvalidState;
                result.integrator_termination = 3;
                result.numerical_failure = true;
                break;
            }
            enum class Event { None, Causal, Capture, Outer, Disk };
            struct Terminal {
                Lightray ray;
                double fraction = 1.0;
                Event event = Event::None;
                bool valid = true;
                bool transverse_disk = false;
                Vec4 normal;
                float disk_radius = 0.0f, disk_phi = 0.0f;
            };
            const auto locate = [&](const Lightray& beginning, const Lightray& endpoint,
                                    double interval, const CoupledSegmentIncrement& increment,
                                    CoupledTrial trial) {
                Terminal terminal{};
                terminal.ray = endpoint;
                if (has_dopri) {
                    const auto& curve =
                        *comparison.dopri_positions[static_cast<std::size_t>(trial)];
                    const auto clip = [&](const AcceptedTraceSegmentSample& event, Event kind) {
                        // Quartic roots already carry the original trial fraction.
                        terminal.fraction = event.fraction;
                        terminal.ray.position = event.position;
                        terminal.ray.velocity = event.tangent;
                        terminal.event = kind;
                    };
                    const auto endpoint_locator = curve.Sample(1.0);
                    terminal.ray.position = endpoint_locator.position;
                    terminal.ray.velocity = endpoint_locator.tangent;
                    if (config_.finite_causal_boundary) {
                        const double start_radius =
                            std::hypot(curve.origin(1), curve.origin(2), curve.origin(3));
                        if (!(start_radius < config_.escape_radius)) {
                            terminal.valid = false;
                        } else if (const auto event = FindSphericalBoundaryEvent(
                                       curve, config_.escape_radius,
                                       SphericalBoundarySense::AnyContact)) {
                            clip(*event, Event::Causal);
                        } else if (std::hypot(terminal.ray.position(1), terminal.ray.position(2),
                                              terminal.ray.position(3)) >= config_.escape_radius) {
                            terminal.valid = false;
                        }
                    }
                    if (terminal.valid && family) {
                        const double radius = family->OuterHorizonRadius() * config_.horizon_factor;
                        if (radius > 0.0) {
                            const auto event = FindKerrEllipsoidBoundaryEvent(
                                curve.Restricted(terminal.fraction), radius, family->GetParams().a,
                                SphericalBoundarySense::DecreasingRadius);
                            if (event)
                                clip(*event, Event::Capture);
                            else if (metric_->InsideCaptureSurface(
                                         terminal.ray.position,
                                         static_cast<double>(config_.horizon_factor) - 1.0))
                                terminal.valid = false;
                        }
                    }
                    if (terminal.valid && !config_.finite_causal_boundary &&
                        terminal.fraction > 0.0) {
                        const auto event = FindSphericalBoundaryEvent(
                            curve.Restricted(terminal.fraction), config_.escape_radius,
                            SphericalBoundarySense::IncreasingRadius);
                        if (event && (terminal.event != Event::Capture ||
                                      event->fraction < terminal.fraction))
                            clip(*event, Event::Outer);
                        else if (terminal.event != Event::Capture &&
                                 std::hypot(terminal.ray.position(1), terminal.ray.position(2),
                                            terminal.ray.position(3)) > config_.escape_radius &&
                                 terminal.ray.position(1) * terminal.ray.velocity(1) +
                                         terminal.ray.position(2) * terminal.ray.velocity(2) +
                                         terminal.ray.position(3) * terminal.ray.velocity(3) >
                                     0.0)
                            terminal.valid = false;
                    }
                    if (terminal.valid && config_.enable_disk && !config_.enable_volumetric &&
                        terminal.fraction > 0.0) {
                        double fraction = 0.0;
                        Vec4 position, tangent;
                        if (FindDiskIntersection(curve.Restricted(terminal.fraction),
                                                 terminal.disk_radius, terminal.disk_phi, fraction,
                                                 position, tangent, &terminal.transverse_disk))
                            clip({position, tangent, fraction}, Event::Disk);
                    }
                    if (terminal.event == Event::Disk)
                        terminal.normal(3) = 1.0;
                    else if (terminal.event != Event::None) {
                        for (int axis = 1; axis < 4; ++axis)
                            terminal.normal(axis) = terminal.ray.position(axis);
                        if (terminal.event == Event::Capture) {
                            const double radius =
                                family->OuterHorizonRadius() * config_.horizon_factor;
                            const double spin = family->GetParams().a;
                            terminal.normal(3) *= 1.0 + spin * spin / (radius * radius);
                        }
                    }
                    return terminal;
                }
                Vec4 current_increment = increment.position;
                const auto polynomial =
                    detail::MakeIncrementHermite(beginning.position, beginning.velocity,
                                                 endpoint.velocity, interval, increment.position);
                const auto clip = [&](const AcceptedTraceSegmentSample& event, Event kind) {
                    terminal.fraction *= event.fraction;
                    current_increment = polynomial.Displacement(terminal.fraction);
                    terminal.ray.position = event.position;
                    terminal.ray.velocity = event.tangent;
                    terminal.event = kind;
                };
                if (config_.finite_causal_boundary &&
                    std::hypot(endpoint.position(1), endpoint.position(2), endpoint.position(3)) >=
                        config_.escape_radius) {
                    const auto event = FindCausalBoundaryEvent(
                        beginning.position, beginning.velocity, terminal.ray.position,
                        terminal.ray.velocity, interval * terminal.fraction, config_.escape_radius,
                        &current_increment);
                    if (event)
                        clip(*event, Event::Causal);
                    else
                        terminal.valid = false;
                }
                if (terminal.valid &&
                    metric_->InsideCaptureSurface(
                        terminal.ray.position, static_cast<double>(config_.horizon_factor) - 1.0)) {
                    const auto event = FindMetricCaptureEvent(
                        beginning.position, beginning.velocity, terminal.ray.position,
                        terminal.ray.velocity, interval * terminal.fraction, *metric_,
                        static_cast<double>(config_.horizon_factor) - 1.0, &current_increment);
                    if (event)
                        clip(*event, Event::Capture);
                    else
                        terminal.valid = false;
                }
                if (terminal.valid && !config_.finite_causal_boundary && terminal.fraction > 0.0) {
                    const auto event = FindSphericalBoundaryEvent(
                        beginning.position, beginning.velocity, terminal.ray.position,
                        terminal.ray.velocity, interval * terminal.fraction, config_.escape_radius,
                        SphericalBoundarySense::IncreasingRadius, &current_increment);
                    if (event && (terminal.event != Event::Capture || event->fraction < 1.0))
                        clip(*event, Event::Outer);
                    else if (terminal.event != Event::Capture &&
                             std::hypot(terminal.ray.position(1), terminal.ray.position(2),
                                        terminal.ray.position(3)) > config_.escape_radius &&
                             terminal.ray.position(1) * terminal.ray.velocity(1) +
                                     terminal.ray.position(2) * terminal.ray.velocity(2) +
                                     terminal.ray.position(3) * terminal.ray.velocity(3) >
                                 0.0)
                        terminal.valid = false;
                }
                if (terminal.valid && config_.enable_disk && !config_.enable_volumetric &&
                    terminal.fraction > 0.0) {
                    double fraction = 0.0;
                    Vec4 position, tangent;
                    if (FindDiskIntersection(beginning.position, beginning.velocity,
                                             terminal.ray.position, terminal.ray.velocity,
                                             interval * terminal.fraction, terminal.disk_radius,
                                             terminal.disk_phi, fraction, position, tangent,
                                             &terminal.transverse_disk, &current_increment)) {
                        terminal.fraction *= fraction;
                        terminal.ray.position = position;
                        terminal.ray.velocity = tangent;
                        terminal.event = Event::Disk;
                    }
                }
                if (terminal.event == Event::Disk)
                    terminal.normal(3) = 1.0;
                else if (terminal.event != Event::None) {
                    for (int axis = 1; axis < 4; ++axis)
                        terminal.normal(axis) = terminal.ray.position(axis);
                    if (terminal.event == Event::Capture) {
                        const double radius = family->OuterHorizonRadius() * config_.horizon_factor;
                        const double spin = family->GetParams().a;
                        terminal.normal(3) *= 1.0 + spin * spin / (radius * radius);
                    }
                }
                return terminal;
            };
            const Terminal fine = locate(previous_ray, ray, attempted_step,
                                         comparison.full_increment, CoupledTrial::Full);
            const Terminal coarse = locate(previous_ray, comparison.lower_order, attempted_step,
                                           comparison.lower_increment, CoupledTrial::Lower);
            const auto sample = [&](const Terminal& terminal, const Lightray& beginning,
                                    const GeodesicVariations& initial, const Lightray& endpoint,
                                    const GeodesicVariations& variations, double interval,
                                    const CoupledSegmentIncrement& increment, CoupledTrial trial) {
                if (!has_dopri && step_executor_ && terminal.event == Event::None &&
                    terminal.fraction == 1.0) {
                    // The executor already owns a projected physical endpoint.
                    // Reconstructing X from rounded beginning/increment views
                    // would replace its retained phase on the next interval.
                    return std::optional{CoupledSegmentSample{endpoint, variations}};
                }
                const Vec4* normal = terminal.event == Event::None ? nullptr : &terminal.normal;
                // Capture publishes the physical Sachs-screen Jacobi ellipse
                // at this localized affine parameter, not a horizon-arrival
                // map. The event-time addition k*delta_lambda to xi vanishes
                // on that screen. Retain fixed-affine xi and Dxi/dlambda so a
                // numerical Hermite acceleration defect is not amplified into
                // an unused arrival-time derivative. All four columns and the
                // capture event still undergo the strict comparisons below.
                // A coplanar/tangent opaque-disk hit likewise has no regular
                // event derivative. Sky-source exits always retain theirs.
                if (terminal.event == Event::Capture ||
                    (terminal.event == Event::Disk && !terminal.transverse_disk))
                    normal = nullptr;
                if (has_dopri) {
                    auto sampled = step_executor_->Sample(trial, terminal.fraction, normal);
                    if (!sampled || !FiniteCoupledSample(*sampled) ||
                        !sampled->polynomial_tangent || !FiniteVector(*sampled->polynomial_tangent))
                        return std::optional<CoupledSegmentSample>{};
                    Lightray retained_locator = sampled->ray;
                    retained_locator.velocity = *sampled->polynomial_tangent;
                    const double locator_error = Geodesic::CoupledStateError(
                        terminal.ray, sampled->variations, retained_locator, sampled->variations,
                        step_config, coupled);
                    if (!std::isfinite(locator_error) || locator_error > 1.0) sampled.reset();
                    return sampled;
                }
                auto sampled = Geodesic::SampleCoupledSegment(
                    metric_, beginning, initial, endpoint, variations, interval, terminal.fraction,
                    normal, &coupled.variation_metric_evaluations, &increment);
                // Root rounding/restriction must represent the same central
                // event within the unchanged acceptance budget. In particular
                // a snapped locator state is not admitted only by proximity.
                if (sampled &&
                    Geodesic::CoupledStateError(terminal.ray, sampled->variations, sampled->ray,
                                                sampled->variations, step_config, coupled) > 1.0)
                    sampled.reset();
                return sampled;
            };
            const auto fine_sample =
                fine.valid
                    ? sample(fine, previous_ray, previous_variations, ray, coupled.variations,
                             attempted_step, comparison.full_increment, CoupledTrial::Full)
                    : std::nullopt;
            const auto coarse_sample =
                coarse.valid
                    ? sample(coarse, previous_ray, previous_variations, comparison.lower_order,
                             comparison.lower_variations, attempted_step,
                             comparison.lower_increment, CoupledTrial::Lower)
                    : std::nullopt;
            double event_error =
                fine_sample && coarse_sample && fine.event == coarse.event
                    ? Geodesic::CoupledStateError(fine_sample->ray, fine_sample->variations,
                                                  coarse_sample->ray, coarse_sample->variations,
                                                  step_config, coupled)
                    : std::numeric_limits<double>::infinity();
            const auto first_half = locate(previous_ray, comparison.midpoint, attempted_step * 0.5,
                                           comparison.midpoint_increment, CoupledTrial::FirstHalf);
            const bool event_in_first_half = first_half.event != Event::None;
            const auto independent =
                event_in_first_half
                    ? first_half
                    : locate(comparison.midpoint, comparison.refined_endpoint, attempted_step * 0.5,
                             comparison.refined_increment, CoupledTrial::SecondHalf);
            const auto independent_sample =
                independent.valid
                    ? (event_in_first_half
                           ? sample(independent, previous_ray, previous_variations,
                                    comparison.midpoint, comparison.midpoint_variations,
                                    attempted_step * 0.5, comparison.midpoint_increment,
                                    CoupledTrial::FirstHalf)
                           : sample(independent, comparison.midpoint,
                                    comparison.midpoint_variations, comparison.refined_endpoint,
                                    comparison.refined_variations, attempted_step * 0.5,
                                    comparison.refined_increment, CoupledTrial::SecondHalf))
                    : std::nullopt;
            if (!first_half.valid || !independent_sample || independent.event != fine.event ||
                !fine_sample)
                event_error = std::numeric_limits<double>::infinity();
            else
                event_error =
                    std::max(event_error,
                             Geodesic::CoupledStateError(
                                 fine_sample->ray, fine_sample->variations, independent_sample->ray,
                                 independent_sample->variations, step_config, coupled));
            bool accepted = std::isfinite(event_error) && event_error <= 1.0;
            bool retryable = true;
            std::optional<TraceResult::Beam> trial_source_maps;
            if (accepted && (fine.event == Event::Outer || fine.event == Event::Causal)) {
                TraceResult::Beam source;
                const auto angular =
                    CameraAngularVariations(fine_sample->variations, camera_ray.phase_space);
                accepted = angular &&
                           SampleSourceSkyMaps(
                               *metric_, has_dopri ? fine_sample->ray.position : fine.ray.position,
                               fine_sample->ray.velocity,
                               {(*angular)[0].displacement, (*angular)[1].displacement},
                               {(*angular)[0].derivative, (*angular)[1].derivative}, 1.0,
                               outgoing_chart_, source);
                if (source.infinity_source_failure) {
                    accepted = false;
                    retryable = *source.infinity_source_failure ==
                                relativity::KerrInfinityFailure::InvalidInput;
                }
                if (accepted) trial_source_maps = source;
            }
            if (accepted && has_dopri && config_.enable_polarisation && fine.fraction > 0.0) {
                polarisation_midpoint =
                    step_executor_->Sample(CoupledTrial::Full, fine.fraction * 0.5);
                accepted = polarisation_midpoint && FiniteCoupledSample(*polarisation_midpoint);
            }
            if (has_dopri && should_cancel_ && should_cancel_()) {
                if (step_executor_) step_executor_->RejectLastInterval();
                return cancelled_result();
            }
            if (!accepted) {
                if (step_executor_) step_executor_->RejectLastInterval();
                ray = previous_ray;
                coupled.variations = previous_variations;
                coupled.failure = CoupledStepFailure::Event;
                if (!retryable || attempted_step <= step_config.min_step) {
                    result.numerical_failure = true;
                    result.integrator_termination = 5;
                    break;
                }
                ray.step_size = std::max(step_config.min_step, previous_ray.step_size * 0.5f);
                continue;
            }
            if (trial_source_maps) admitted_source_maps = std::move(trial_source_maps);
            // Only now does the private trial become an interval available to
            // physical bundles, polarisation and source accumulation.
            ray.position = has_dopri ? fine_sample->ray.position : fine.ray.position;
            ray.velocity = fine_sample->ray.velocity;
            ray.coordinate_time = static_cast<float>(ray.position(0));
            coupled.variations = fine_sample->variations;
            d_lambda = attempted_step * fine.fraction;
            terminal_causal_boundary = fine.event == Event::Causal;
            terminal_horizon_boundary = fine.event == Event::Capture;
            terminal_outer_boundary = fine.event == Event::Outer;
            prepared_disk = fine.event == Event::Disk;
            prepared_disk_radius = fine.disk_radius;
            prepared_disk_phi = fine.disk_phi;
            if (has_dopri) {
                accepted_dopri = comparison.dopri_positions[0]->Restricted(fine.fraction);
                if (prepared_disk) {
                    const coordinates::Vec4Cart cart{ray.position(0), ray.position(1),
                                                     ray.position(2), ray.position(3)};
                    prepared_disk_radius = static_cast<float>(
                        coordinates::KerrSchildRadius(cart, cached_a_ * cached_m_));
                    prepared_disk_phi =
                        static_cast<float>(std::atan2(ray.position(2), ray.position(1)));
                }
            }
        }

        else {
            // A finite causal boundary clips the accepted central-ray segment
            // before any coupled state or segment source advances. This makes the
            // central ray, Jacobi bundle, polarisation frame, volume transfer, and
            // disk search consume one event-synchronised affine interval.
            if (config_.finite_causal_boundary) {
                const double accepted_x = ray.position(1);
                const double accepted_y = ray.position(2);
                const double accepted_z = ray.position(3);
                const double accepted_radius = std::hypot(accepted_x, accepted_y, accepted_z);
                if (accepted_radius >= static_cast<double>(config_.escape_radius)) {
                    const auto boundary = FindCausalBoundaryEvent(
                        prev_pos, prev_vel, ray.position, ray.velocity, d_lambda,
                        static_cast<double>(config_.escape_radius));
                    if (!boundary.has_value()) {
                        ray.position = prev_pos;
                        ray.velocity = prev_vel;
                        ray.proper_time = static_cast<float>(prev_pt);
                        ray.coordinate_time = static_cast<float>(prev_pos(0));
                        result.outcome = TraceResult::Outcome::MaxSteps;
                        result.numerical_failure = true;
                        break;
                    }
                    d_lambda *= boundary->fraction;
                    ray.position = boundary->position;
                    ray.velocity = boundary->tangent;
                    ray.proper_time = static_cast<float>(prev_pt + d_lambda);
                    ray.coordinate_time = static_cast<float>(boundary->position(0));
                    terminal_causal_boundary = true;
                }
            }

            // OneSheetCapture is an explicit output boundary, not an intrinsic
            // property of the horizonless Ellis metric. It treats even a tangent
            // contact as terminal. TwoSheet instead crosses the regular throat and
            // terminates only where the inversion-related second asymptotic end
            // reaches the same areal cutoff as the observer-side escape sphere.
            if (ellis_throat_radius.has_value() && !two_sheet_ellis) {
                const auto capture = FindSphericalCaptureEvent(
                    prev_pos, prev_vel, ray.position, ray.velocity, d_lambda,
                    *ellis_throat_radius * static_cast<double>(config_.horizon_factor));
                if (capture.has_value()) {
                    d_lambda *= capture->fraction;
                    ray.position = capture->position;
                    ray.velocity = capture->tangent;
                    ray.proper_time = static_cast<float>(prev_pt + d_lambda);
                    ray.coordinate_time = static_cast<float>(capture->position(0));
                    terminal_throat_boundary = true;
                    terminal_causal_boundary = false;
                }
            } else if (two_sheet_ellis) {
                const auto opposite_infinity = FindSphericalBoundaryEvent(
                    prev_pos, prev_vel, ray.position, ray.velocity, d_lambda,
                    opposite_escape_radius, SphericalBoundarySense::DecreasingRadius);
                if (opposite_infinity.has_value()) {
                    d_lambda *= opposite_infinity->fraction;
                    ray.position = opposite_infinity->position;
                    ray.velocity = opposite_infinity->tangent;
                    ray.proper_time = static_cast<float>(prev_pt + d_lambda);
                    ray.coordinate_time = static_cast<float>(opposite_infinity->position(0));
                    terminal_opposite_infinity = true;
                    terminal_causal_boundary = false;
                }
            } else if (metric_->InsideCaptureSurface(
                           ray.position, static_cast<double>(config_.horizon_factor) - 1.0)) {
                const auto capture = FindMetricCaptureEvent(
                    prev_pos, prev_vel, ray.position, ray.velocity, d_lambda, *metric_,
                    static_cast<double>(config_.horizon_factor) - 1.0);
                if (!capture.has_value()) {
                    ray.position = prev_pos;
                    ray.velocity = prev_vel;
                    ray.proper_time = static_cast<float>(prev_pt);
                    ray.coordinate_time = static_cast<float>(prev_pos(0));
                    result.outcome = TraceResult::Outcome::MaxSteps;
                    result.numerical_failure = true;
                    break;
                }
                d_lambda *= capture->fraction;
                ray.position = capture->position;
                ray.velocity = capture->tangent;
                ray.proper_time = static_cast<float>(prev_pt + d_lambda);
                ray.coordinate_time = static_cast<float>(capture->position(0));
                terminal_horizon_boundary = true;
                terminal_causal_boundary = false;
            }

            // The ordinary source sky is defined at the first outward crossing
            // of the configured sphere, not at an adaptive endpoint beyond it.
            // Search the already capture-bounded interval before any coupled
            // consumer advances; an earlier outward event replaces its later
            // terminal classification. A disk event on this interval still wins.
            if (!config_.finite_causal_boundary && d_lambda > 0.0) {
                const auto boundary =
                    FindSphericalBoundaryEvent(prev_pos, prev_vel, ray.position, ray.velocity,
                                               d_lambda, static_cast<double>(config_.escape_radius),
                                               SphericalBoundarySense::IncreasingRadius);
                const bool capture_terminal = terminal_throat_boundary ||
                                              terminal_horizon_boundary ||
                                              terminal_opposite_infinity;
                if (boundary.has_value() && (!capture_terminal || boundary->fraction < 1.0)) {
                    d_lambda *= boundary->fraction;
                    ray.position = boundary->position;
                    ray.velocity = boundary->tangent;
                    ray.coordinate_time = static_cast<float>(boundary->position(0));
                    terminal_outer_boundary = true;
                    terminal_throat_boundary = false;
                    terminal_horizon_boundary = false;
                    terminal_opposite_infinity = false;
                } else if (!capture_terminal) {
                    const double accepted_radius =
                        std::hypot(ray.position(1), ray.position(2), ray.position(3));
                    const double radial_rate = ray.position(1) * ray.velocity(1) +
                                               ray.position(2) * ray.velocity(2) +
                                               ray.position(3) * ray.velocity(3);
                    if (accepted_radius > config_.escape_radius && radial_rate > 0.0) {
                        // An entirely exterior outward interval has no represented
                        // finite-boundary source event. Retain the previous state
                        // and decline instead of publishing an overshot sky.
                        ray.position = prev_pos;
                        ray.velocity = prev_vel;
                        ray.proper_time = static_cast<float>(prev_pt);
                        ray.coordinate_time = static_cast<float>(prev_pos(0));
                        result.outcome = TraceResult::Outcome::MaxSteps;
                        result.numerical_failure = true;
                        break;
                    }
                }
            }
        }

        affine_length = prev_pt + d_lambda;
        ray.proper_time = static_cast<float>(affine_length);

        // Advance the ray bundle over the accepted affine step, sampling the
        // connection and curvature at the bundle integrator's own stages.
        if (config_.enable_ray_bundles) {
            if (use_coupled) {
                if (!read_coupled_bundle(coupled.variations, bundle)) {
                    result.numerical_failure = true;
                    break;
                }
            } else if (d_lambda > 0.0 && !StepBundle(prev_pos, prev_vel, ray.position, ray.velocity,
                                                     d_lambda, bundle)) {
                bundle = previous_bundle;
                ray = previous_ray;
                affine_length = prev_pt;
                result.numerical_failure = true;
                break;
            }
        }
        if (config_.enable_polarisation && d_lambda > 0.0) {
            AdvancePolarisationFrame(polarisation_frame, ray.position, ray.velocity, d_lambda,
                                     polarisation_midpoint ? &*polarisation_midpoint : nullptr);
            if (!ReconditionPolarisationFrame(polarisation_frame, ray.position, ray.velocity)) {
                if (step_executor_) step_executor_->RejectLastInterval();
                ray = previous_ray;
                coupled.variations = previous_variations;
                bundle = previous_bundle;
                polarisation_frame = previous_polarisation_frame;
                affine_length = prev_pt;
                result.numerical_failure = true;
                break;
            }
        }

        double x = ray.position(1);
        double y = ray.position(2);
        double z = ray.position(3);
        double r = std::sqrt(x * x + y * y + z * z);

        if (r < min_r) {
            min_r = static_cast<float>(r);
        }

        // 1. Volumetric disk (ray marching through a 3D disk volume).
        if (config_.enable_disk && config_.enable_volumetric) {
            // Sample every accepted segment.  Endpoint membership is not a
            // conservative intersection test: a segment can enter and leave
            // the finite atmosphere with both endpoints outside it.
            Vec4 segment_start, segment_end;
            for (int i = 0; i < 4; ++i) {
                segment_start(i) = prev_pos(i);
                segment_end(i) = ray.position(i);
            }

            if (!AccumulateVolumetricEmission(prev_vel, ray.velocity, d_lambda, ray.ku_uobsu,
                                              segment_start, segment_end, result,
                                              accepted_dopri ? &*accepted_dopri : nullptr)) {
                if (step_executor_) step_executor_->RejectLastInterval();
                if (should_cancel_ && should_cancel_()) return cancelled_result();
                ray = previous_ray;
                coupled.variations = previous_variations;
                bundle = previous_bundle;
                polarisation_frame = previous_polarisation_frame;
                affine_length = prev_pt;
                min_r = min_radius_before_step;
                coupled.failure = CoupledStepFailure::Event;
                result.integrator_termination = 5;
                result.numerical_failure = true;
                break;
            }
        }

        // 2. Thin disk: terminate at the observer-nearest opaque-surface event.
        if (config_.enable_disk && !config_.enable_volumetric) {
            Vec4 curr_pos;
            curr_pos(0) = ray.position(0);
            curr_pos(1) = ray.position(1);
            curr_pos(2) = ray.position(2);
            curr_pos(3) = ray.position(3);
            float disk_r = prepared_disk_radius, disk_phi = prepared_disk_phi;

            double crossing_fraction = 0.0;
            Vec4 crossing_position;
            Vec4 ray_vel;
            if (prepared_disk) {
                crossing_fraction = d_lambda > 0.0 ? 1.0 : 0.0;
                crossing_position = ray.position;
                ray_vel = ray.velocity;
            }
            if (prepared_disk ||
                (!use_coupled &&
                 FindDiskIntersection(prev_pos, prev_vel, curr_pos, ray.velocity, d_lambda, disk_r,
                                      disk_phi, crossing_fraction, crossing_position, ray_vel))) {
                // Each crossing is a different image order: crossing 0 primary,
                // 1 secondary, and so on; the first sets the primary outcome.
                if (result.num_disk_crossings < TraceResult::kMaxDiskCrossings) {
                    auto& crossing = result.disk_crossings[result.num_disk_crossings];
                    crossing.r = disk_r;
                    const float source_phi =
                        outgoing_chart_
                            ? static_cast<float>(outgoing_chart_->IngoingAzimuth(disk_r, disk_phi))
                            : disk_phi;
                    crossing.phi = source_phi;
                    crossing.temperature = ComputeDiskTemperature(disk_r);
                    crossing.crossing_index = result.num_disk_crossings;
                    crossing.valid = true;

                    if (result.num_disk_crossings == 0) {
                        SetDiskFrequencyTransfer(disk_r, disk_phi, ray_vel, ray.ku_uobsu, result,
                                                 crossing);
                        crossing.redshift = result.redshift;

                        result.outcome = TraceResult::Outcome::DiskHit;
                        result.disk_radius = disk_r;
                        result.disk_phi = source_phi;
                        result.disk_temperature = crossing.temperature;
                    } else {
                        const DiskFrequencySample transfer =
                            ComputeDiskFrequencySample(disk_r, disk_phi, ray_vel, ray.ku_uobsu);
                        crossing.full_redshift = static_cast<float>(transfer.transfer.full_g);
                        crossing.zamo_redshift = static_cast<float>(transfer.transfer.zamo_g);
                        crossing.redshift = config_.doppler_beaming ? crossing.full_redshift
                                                                    : crossing.zamo_redshift;
                        crossing.emission_cosine = transfer.emission_cosine;
                    }

                    if (config_.enable_polarisation) {
                        PolarisationFrame crossing_frame = previous_polarisation_frame;
                        if (crossing_fraction > 0.0 && d_lambda > 0.0) {
                            AdvancePolarisationFrame(crossing_frame, crossing_position, ray_vel,
                                                     crossing_fraction * d_lambda,
                                                     prepared_disk && polarisation_midpoint
                                                         ? &*polarisation_midpoint
                                                         : nullptr);
                        }
                        SetDiskPolarisation(crossing_frame, crossing);
                        polarisation_frame = crossing_frame;
                    }

                    if (config_.enable_ray_bundles && !use_coupled) {
                        bundle = previous_bundle;
                        if (crossing_fraction > 0.0 && d_lambda > 0.0) {
                            if (!StepBundle(prev_pos, prev_vel, crossing_position, ray_vel,
                                            crossing_fraction * d_lambda, bundle)) {
                                result.numerical_failure = true;
                                break;
                            }
                        }
                    }

                    result.num_disk_crossings++;
                }

                // The disk is optically thick. The observer-nearest crossing is
                // the physical surface; higher-order images arise at other
                // screen rays, not by adding surfaces hidden behind this one.
                ray.position = crossing_position;
                ray.velocity = ray_vel;
                affine_length = prev_pt + crossing_fraction * d_lambda;
                ray.proper_time = static_cast<float>(affine_length);
                ray.coordinate_time = static_cast<float>(crossing_position(0));
                const double crossing_cartesian_radius =
                    std::sqrt(crossing_position(1) * crossing_position(1) +
                              crossing_position(2) * crossing_position(2) +
                              crossing_position(3) * crossing_position(3));
                min_r =
                    std::min(min_radius_before_step, static_cast<float>(crossing_cartesian_radius));
                result.min_radius = min_r;
                break;
            }
        }

        // 3. Explicit one-sheet throat or black-hole horizon. A represented opaque-disk crossing on
        // this accepted observer-to-scene segment has already terminated above; it must not be
        // hidden merely because the step endpoint lies inside the capture surface. This is the same
        // event precedence used by Slang.
        if (terminal_throat_boundary) {
            result.outcome = TraceResult::Outcome::Throat;
            result.final_position(0) = ray.position(0);
            result.final_position(1) = ray.position(1);
            result.final_position(2) = ray.position(2);
            result.final_position(3) = ray.position(3);
            result.min_radius = min_r;
            break;
        }
        if (terminal_horizon_boundary) {
            result.outcome = TraceResult::Outcome::Horizon;
            result.final_position(0) = ray.position(0);
            result.final_position(1) = ray.position(1);
            result.final_position(2) = ray.position(2);
            result.final_position(3) = ray.position(3);
            result.min_radius = min_r;
            break;
        }

        if (terminal_opposite_infinity) {
            result.outcome = TraceResult::Outcome::Escaped;
            result.asymptotic_sheet = TraceResult::AsymptoticSheet::Opposite;
            const auto sky = SampleSourceSky(*metric_, ray.position, ray.velocity, outgoing_chart_);
            if (!sky.has_value()) {
                result.outcome = TraceResult::Outcome::MaxSteps;
                result.numerical_failure = true;
                break;
            }
            const auto mapped = MapEllisSecondSheetSkyDirection(ray.position, sky->world_direction);
            if (!mapped.has_value()) {
                result.outcome = TraceResult::Outcome::MaxSteps;
                result.numerical_failure = true;
                break;
            }
            result.final_direction = *mapped;
            result.min_radius = min_r;
            break;
        }

        if (terminal_causal_boundary) {
            result.outcome = TraceResult::Outcome::Escaped;
            result.asymptotic_sheet = TraceResult::AsymptoticSheet::Observer;
            const auto sky = SampleSourceSky(*metric_, ray.position, ray.velocity, outgoing_chart_);
            SIRIUS_ASSERT(sky.has_value());
            if (!sky.has_value()) {
                result.outcome = TraceResult::Outcome::MaxSteps;
                result.numerical_failure = true;
                break;
            }
            result.final_direction = sky->world_direction;
            result.min_radius = min_r;
            break;
        }

        // 4. Ordinary finite-boundary escape. All segment sources above have
        // consumed the same clipped interval with observer-first precedence.
        if (terminal_outer_boundary) {
            result.outcome = TraceResult::Outcome::Escaped;
            result.asymptotic_sheet = TraceResult::AsymptoticSheet::Observer;
            const auto sky = SampleSourceSky(*metric_, ray.position, ray.velocity, outgoing_chart_);
            SIRIUS_ASSERT(sky.has_value());
            if (!sky.has_value()) {
                result.outcome = TraceResult::Outcome::MaxSteps;
                result.numerical_failure = true;
                break;
            }
            result.final_direction = sky->world_direction;
            result.min_radius = min_r;
            break;
        }

        if (can_try_spherical_escape && d_lambda > 0.0 && result.steps_taken < config_.max_steps) {
            const bool inside_disk_cavity = r < capture_disk.inner_radius;
            if (can_try_dark_capture &&
                (first_spherical_interval || (inside_disk_cavity && !tried_inside_disk))) {
                tried_inside_disk = inside_disk_cavity;
                const bool dark = step_executor_->TryDarkSphericalCapture(
                    *metric_, ray, coupled, capture_disk, should_cancel_);
                if (should_cancel_ && should_cancel_()) return cancelled_result();
                if (dark) {
                    // This image-only caller needs no horizon event or tangent.
                    // Any disk crossing in the accepted segment already terminated above.
                    *image_capture = true;
                    return result;
                }
            }
            const double radial_motion =
                x * ray.velocity(1) + y * ray.velocity(2) + z * ray.velocity(3);
            const double speed = std::hypot(ray.velocity(1), ray.velocity(2), ray.velocity(3));
            const bool try_turn =
                first_spherical_interval && radial_motion < 0.0 && r > spherical_inner_limit;
            first_spherical_interval = false;
            if (try_turn || (r > next_spherical_radius && radial_motion > .25 * r * speed)) {
                if (!try_turn) next_spherical_radius = r * 1.25;
                const auto remaining =
                    static_cast<unsigned>(config_.max_steps - result.steps_taken);
                SphericalEscapeRequest request{spherical_inner_limit, config_.escape_radius,
                                               remaining, try_turn};
                if (try_turn && config_.enable_disk && !config_.enable_volumetric &&
                    spherical_strong_limit < disk_support_radius) {
                    // A radial turn inside the outer edge can still miss an opaque
                    // thin disk. Keep the strong-field and capture exclusions.
                    request.thin_disk = SphericalEscapeRequest::ThinDiskClearance{
                        config_.disk_inner, config_.disk_outer,
                        std::max(spherical_strong_limit,
                                 family->OuterHorizonRadius() * config_.horizon_factor)};
                }
                const auto tail = step_executor_->TrySphericalEscape(
                    *metric_, ray, step_config, coupled, request, should_cancel_);
                if (should_cancel_ && should_cancel_()) return cancelled_result();
                if (tail && tail->panels > 0 && tail->panels <= remaining) {
                    const double terminal_affine = affine_length + tail->affine_length;
                    const auto angular =
                        CameraAngularVariations(tail->variations, camera_ray.phase_space);
                    TraceResult::Beam source;
                    const bool has_maps =
                        angular &&
                        SampleSourceSkyMaps(
                            *metric_, tail->position, tail->tangent,
                            {(*angular)[0].displacement, (*angular)[1].displacement},
                            {(*angular)[0].derivative, (*angular)[1].derivative}, 1.0,
                            outgoing_chart_, source) &&
                        source.infinity_source_map;
                    const auto sky = has_maps ? SampleSourceSky(*metric_, tail->position,
                                                                tail->tangent, outgoing_chart_)
                                              : std::nullopt;
                    RayBundle terminal_bundle;
                    const bool bundle_valid =
                        !config_.enable_ray_bundles ||
                        (read_coupled_bundle(tail->variations, terminal_bundle) &&
                         FinaliseBundle(terminal_bundle, tail->position, tail->tangent, source));
                    if (should_cancel_ && should_cancel_()) return cancelled_result();
                    if (sky && bundle_valid && std::isfinite(terminal_affine) &&
                        terminal_affine > affine_length) {
                        // The admitted segment above already contributed all
                        // intervening sources. The certified remainder is vacuum.
                        ray.position = tail->position;
                        ray.velocity = tail->tangent;
                        ray.coordinate_time = static_cast<float>(ray.position(0));
                        ray.proper_time = static_cast<float>(terminal_affine);
                        coupled.variations = tail->variations;
                        affine_length = terminal_affine;
                        result.beam = std::move(source);
                        result.outcome = TraceResult::Outcome::Escaped;
                        result.asymptotic_sheet = TraceResult::AsymptoticSheet::Observer;
                        result.final_direction = sky->world_direction;
                        if (tail->periapsis)
                            min_r = std::min(min_r, static_cast<float>(*tail->periapsis));
                        result.min_radius = min_r;
                        result.spherical_terminal_panels = tail->panels;
                        result.spherical_terminal_turn = tail->periapsis.has_value();
                        step_executor_->RecordSphericalEscape(*tail);
                        break;
                    }
                }
            }
        }

        if (can_handoff_to_infinity) {
            const coordinates::Vec4Cart cart{ray.position(0), x, y, z};
            const double radius = coordinates::KerrSchildRadius(cart, family->GetParams().a);
            const double radial_motion =
                x * ray.velocity(1) + y * ray.velocity(2) + z * ray.velocity(3);
            const double spatial_speed =
                std::hypot(ray.velocity(1), ray.velocity(2), ray.velocity(3));
            const bool try_turn = can_try_inward_handoff && !tried_inward_handoff && d_lambda > 0 &&
                                  result.steps_taken < config_.max_steps &&
                                  radial_motion < -.25 * r * spatial_speed;
            // This is only a scheduling filter to avoid repeatedly trying an
            // ill-conditioned near-tangent radial chart. The infinity solver
            // still checks the oblate outward branch and every extremum of
            // the radial potential on the entire remaining interval.
            if (try_turn ||
                (radius > next_handoff_radius && radial_motion > .25 * r * spatial_speed)) {
                relativity::KerrInfinityConfig infinity_config;
                if (try_turn) {
                    tried_inward_handoff = true;
                    infinity_config.allow_radial_turn = true;
                    infinity_config.minimum_turn_radius = config_.strong_field_radius;
                    infinity_config.maximum_attempts =
                        std::min(infinity_config.maximum_attempts,
                                 static_cast<unsigned>(config_.max_steps - result.steps_taken));
                } else {
                    next_handoff_radius = radius * 1.25;
                }
                const auto angular =
                    CameraAngularVariations(coupled.variations, camera_ray.phase_space);
                TraceResult::Beam source;
                double turn_radius = 0.0;
                if (angular &&
                    SampleSourceSkyMaps(*metric_, ray.position, ray.velocity,
                                        {(*angular)[0].displacement, (*angular)[1].displacement},
                                        {(*angular)[0].derivative, (*angular)[1].derivative}, 1.0,
                                        outgoing_chart_, source, infinity_config, &turn_radius) &&
                    source.infinity_source_map && (!try_turn || turn_radius > 0.0)) {
                    if (should_cancel_ && should_cancel_()) return cancelled_result();
                    const auto sky =
                        SampleSourceSky(*metric_, ray.position, ray.velocity, outgoing_chart_);
                    if (sky) {
                        if (try_turn) min_r = std::min(min_r, static_cast<float>(turn_radius));
                        admitted_source_maps = std::move(source);
                        result.outcome = TraceResult::Outcome::Escaped;
                        result.final_direction = sky->world_direction;
                        break;
                    }
                }
                // A declined private continuation commits neither source
                // data nor an escape. Continue the unchanged accepted trace.
            }
        }
    }

    // Observe the committed disk/capture/escape frame, including the clipped
    // disk reconstruction, before the public terminal event is remapped.
    observe_polarisation();

    // Publish the actual terminal central-ray event for every outcome. For an
    // opaque disk this is the localized crossing, not the accepted RK45
    // endpoint beyond it; the bundle and polarisation frames use the same event.
    for (int component = 0; component < 4; ++component) {
        result.final_position(component) = ray.position(component);
    }
    result.affine_length = affine_length;
    if (FiniteVector(ray.position) && FiniteVector(ray.velocity))
        result.final_tangent = ray.velocity;
    else
        result.numerical_failure = true;
    if (outgoing_chart_) {
        const auto incoming = outgoing_chart_->ToIngoing(ray.position);
        if (result.outcome != TraceResult::Outcome::Horizon && incoming) {
            result.final_position = incoming->position;
            if (result.final_tangent) {
                result.final_tangent = incoming->Apply(*result.final_tangent);
                if (!FiniteVector(*result.final_tangent)) {
                    result.final_tangent.reset();
                    result.numerical_failure = true;
                }
            }
        } else {
            result.terminal_chart = TraceResult::TerminalChart::OutgoingKerrSchild;
        }
    }
    result.min_radius = std::min(result.min_radius, min_r);

    if (result.spherical_terminal_panels == 0 && config_.enable_ray_bundles &&
        !result.numerical_failure &&
        !FinaliseBundle(bundle, ray.position, ray.velocity, result.beam)) {
        result.numerical_failure = true;
    }
    if (result.spherical_terminal_panels == 0 && !result.numerical_failure &&
        result.outcome == TraceResult::Outcome::Escaped &&
        result.asymptotic_sheet == TraceResult::AsymptoticSheet::Observer) {
        if (use_coupled) {
            if (!admitted_source_maps)
                result.numerical_failure = true;
            else {
                result.beam.finite_source_map = admitted_source_maps->finite_source_map;
                result.beam.infinity_source_map = admitted_source_maps->infinity_source_map;
                result.beam.infinity_source_failure = admitted_source_maps->infinity_source_failure;
            }
        } else if (config_.enable_ray_bundles && config_.bundle_point_source) {
            if (!SampleSourceSkyMaps(*metric_, ray.position, ray.velocity,
                                     {bundle.xi[0], bundle.xi[1]}, {bundle.V[0], bundle.V[1]},
                                     static_cast<double>(config_.bundle_angular_size),
                                     outgoing_chart_, result.beam))
                result.numerical_failure = true;
        }
    }
    if (result.outcome == TraceResult::Outcome::MaxSteps && !result.numerical_failure) {
        result.numerical_failure = true;
        coupled.failure = CoupledStepFailure::WorkLimit;
    }
    result.coupled_failure = coupled.failure;
    if (use_coupled) {
        result.central_stages = coupled.central_stages;
        result.variation_stages = coupled.variation_stages;
        result.variation_metric_evaluations = coupled.variation_metric_evaluations;
        result.coupled_failure = coupled.failure;
    }
    if (result.numerical_failure) {
        if (detector_launch) return original_launch();
        result.outcome = TraceResult::Outcome::MaxSteps;
        result.beam.valid = false;
        result.beam.finite_source_map.reset();
        result.beam.infinity_source_map.reset();
    }

    // No termination reached: result stays MaxSteps (default).
    return result;
}

// =============================================================================
// Keplerian orbital velocity.
// =============================================================================
float GeodesicTracer::ComputeOrbitalVelocity(float r) {
    const auto angular_velocity = relativity::TryKerrCircularOrbitAngularVelocity(
        cached_m_, cached_a_ * cached_m_, static_cast<double>(r));
    SIRIUS_ASSERT(angular_velocity.has_value());
    return static_cast<float>(*angular_velocity);
}

// =============================================================================
// Invariant disk frequency transfer.
// =============================================================================
GeodesicTracer::DiskFrequencySample GeodesicTracer::ComputeDiskFrequencySample(
    float r, float cartesian_phi, const Vec4& ray_vel, float observer_frequency) {
    const double mass = cached_m_;
    const double spin = cached_a_ * mass;
    const double radius = static_cast<double>(r);
    const double cylindrical_radius = std::sqrt(radius * radius + spin * spin);
    Vec4 position;
    position(1) = cylindrical_radius * std::cos(static_cast<double>(cartesian_phi));
    position(2) = cylindrical_radius * std::sin(static_cast<double>(cartesian_phi));

    Metric4d metric;
    Tensor<Dual<double>, 4, 4, 4> derivatives;
    metric_->Evaluate(position, metric, derivatives);
    // The live tracer advances the past-directed camera-to-source tangent.
    // Frequency transfer is defined for the physical future photon, -k_past.
    const Vec4 physical_photon = ray_vel * -1.0;
    const Vec4 covector = TensorOps::LowerIndex(physical_photon, metric);
    const double energy = -covector(0);
    const double angular_momentum = -position(2) * covector(1) + position(1) * covector(2);
    const auto transfer = relativity::KerrDiskTransfer(
        static_cast<double>(observer_frequency), energy, angular_momentum, mass, spin, radius);
    SIRIUS_ASSERT(transfer.has_value());

    const double emission_cosine =
        std::clamp(std::abs(covector(3)) / transfer->emitter_frequency, 0.0, 1.0);
    return DiskFrequencySample{*transfer, static_cast<float>(emission_cosine)};
}

std::optional<TraceResult::DiskCrossing> GeodesicTracer::SampleKerrDisk(const Vec4& position,
                                                                        const Vec4& tangent) {
    const auto* family = dynamic_cast<const KerrSchildFamily*>(metric_);
    if (!family || !config_.enable_disk || config_.enable_volumetric ||
        config_.enable_polarisation || config_.enable_ray_bundles || !FiniteVector(position) ||
        !FiniteVector(tangent) || position(3) != 0 || tangent(0) >= 0)
        return {};
    const auto& params = family->GetParams();
    const double rho = std::hypot(position(1), position(2));
    const double radius =
        params.a == 0 ? rho : std::sqrt((rho - std::abs(params.a)) * (rho + std::abs(params.a)));
    if (!(params.M > 0 && params.Q == 0 && params.Lambda == 0 && radius >= config_.disk_inner &&
          radius <= config_.disk_outer &&
          radius > params.M + std::sqrt(params.M * params.M - params.a * params.a)))
        return {};
    // Require a timelike circular emitter before evaluating its frequency.
    const double m = params.M / radius;
    if (!(1 - 3 * m + 2 * (params.a / radius) * std::sqrt(m) > 1e-7)) return {};
    // The equatorial ingoing Kerr-Schild null covector is oblate.
    const double nx = (radius * position(1) + params.a * position(2)) / (rho * rho);
    const double ny = (radius * position(2) - params.a * position(1)) / (rho * rho);
    const double k = tangent(0) + nx * tangent(1) + ny * tangent(2);
    const double spatial =
        tangent(1) * tangent(1) + tangent(2) * tangent(2) + tangent(3) * tangent(3);
    const double temporal = tangent(0) * tangent(0);
    if (!(std::abs(spatial - temporal + (2 * params.M / radius) * k * k) <= 1e-9 * temporal))
        return {};
    CacheMetricParameters();
    TraceResult::DiskCrossing hit{};
    hit.r = static_cast<float>(radius);
    hit.phi = static_cast<float>(std::atan2(position(2), position(1)));
    hit.temperature = ComputeDiskTemperature(hit.r);
    const auto sample = ComputeDiskFrequencySample(hit.r, hit.phi, tangent, 1);
    hit.full_redshift = static_cast<float>(sample.transfer.full_g);
    hit.zamo_redshift = static_cast<float>(sample.transfer.zamo_g);
    hit.redshift = config_.doppler_beaming ? hit.full_redshift : hit.zamo_redshift;
    hit.emission_cosine = sample.emission_cosine;
    hit.valid = true;
    return hit;
}

// =============================================================================
// Store the circular-emitter physical branch and the explicit ZAMO diagnostic.
// =============================================================================
void GeodesicTracer::SetDiskFrequencyTransfer(float r, float phi, const Vec4& ray_vel,
                                              float observer_frequency, TraceResult& result,
                                              TraceResult::DiskCrossing& crossing) {
    const DiskFrequencySample sample =
        ComputeDiskFrequencySample(r, phi, ray_vel, observer_frequency);
    result.full_disk_redshift = static_cast<float>(sample.transfer.full_g);
    result.zamo_disk_redshift = static_cast<float>(sample.transfer.zamo_g);
    crossing.full_redshift = result.full_disk_redshift;
    crossing.zamo_redshift = result.zamo_disk_redshift;
    result.redshift =
        config_.doppler_beaming ? result.full_disk_redshift : result.zamo_disk_redshift;
    crossing.emission_cosine = sample.emission_cosine;
}

// =============================================================================
// Volumetric disk.
// =============================================================================
float GeodesicTracer::ComputeScaleHeight(float r) {
    if (r <= 0) return 0;

    // Phenomenological Gaussian scale height
    // H(r)/r = clamp[(H/r)_ref (r/r_ref)^h_power, 0.01, 0.5].
    // The saturation bounds are part of the represented model; the operator's
    // reference value is validated inside the same interval.
    const float r_ref = static_cast<float>(config_.disk_inner);
    float r_ratio = r / r_ref;
    float H_over_r =
        config_.volumetric_scale_height_ratio * std::pow(r_ratio, config_.volumetric_flare_power);

    H_over_r = std::clamp(H_over_r, 0.01f, 0.5f);

    return H_over_r * r;
}

bool GeodesicTracer::IsInVolumetricDisk(float r, float z) {
    if (r < config_.disk_inner || r > config_.disk_outer) return false;

    // Vertical bounds: 3-sigma truncation.
    float H = ComputeScaleHeight(r);
    float z_max = 3.0f * H;

    return std::abs(z) <= z_max;
}

float GeodesicTracer::ComputeVolumetricOpacityDensity(float r, float z, float phi) {
    if (!IsInVolumetricDisk(r, z)) return 0;

    float H = ComputeScaleHeight(r);
    if (H <= 0) return 0;

    // Normalise over the represented finite support, not an unrepresented
    // infinite Gaussian tail. Thus the integral from -3H to +3H is exactly
    // tau_ref (r/r_ref)^(-3/2).
    float density = static_cast<float>(core::volumetric_disk::TruncatedGaussianOpacityDensity(
        config_.volumetric_tau_midplane, r, config_.disk_inner, H, z));
    if (config_.enable_turbulence) {
        const float spherical_r = std::sqrt(r * r + z * z);
        const float theta =
            spherical_r > 0.0f ? std::acos(std::clamp(z / spherical_r, -1.0f, 1.0f)) : 0.0f;
        density *= turbulence_noise::SampleDensityPerturbation(spherical_r, theta, phi,
                                                               config_.turbulence);
    }
    return density;
}

float GeodesicTracer::ComputeVolumetricTemperature(float r, [[maybe_unused]] float z) {
    if (!IsInVolumetricDisk(r, z)) return 0;
    // Vertically isothermal closure: the represented volume borrows the
    // selected thin-disk radial temperature and makes no ungrounded atmosphere
    // gradient claim.
    return ComputeDiskTemperature(r);
}

std::optional<TraceResult> GeodesicTracer::TraceKerrVolumeImage(const Vec4& position,
                                                                const Vec4& tangent) {
    const auto* family = dynamic_cast<const KerrSchildFamily*>(metric_);
    if (!family || step_executor_ || !config_.enable_disk || !config_.enable_volumetric ||
        config_.enable_polarisation || config_.enable_ray_bundles ||
        config_.finite_causal_boundary || family->GetParams().Q != 0 ||
        family->GetParams().Lambda != 0)
        return {};
    CacheMetricParameters();
    namespace image = relativity::kerr_image_detail;
    const double mass = cached_m_, a = cached_a_, spin = mass * a;
    const double cap = config_.volumetric_tau_max;
    const double max_step = config_.integrator.max_step;
    const double min_u = mass / config_.disk_outer, max_u = mass / config_.disk_inner;
    relativity::GreyTransferState transfer{};
    double active_length = 0;
    // The conserved Killing quantities refer to the physical future photon.
    // d lambda / d chi = M (r²/M² + a² cos² theta) / frequency.
    const auto march = [&](const image::Segment& segment, double end, double frequency, double L) {
        if (should_cancel_ && should_cancel_()) return false;
        if (transfer.optical_depth >= cap || config_.volumetric_tau_midplane == 0) return true;
        const double angular_momentum = -mass * frequency * L;
        const auto visit = [&](auto&& self, double lo, double hi, int depth) -> bool {
            if (transfer.optical_depth >= cap) return true;
            const auto ur = image::Bounds(segment.u, lo, hi);
            if (ur[1] < min_u || ur[0] > max_u) return true;
            const auto zr = image::Bounds(segment.z, lo, hi);
            // z in the angular series is cos(theta). H/r is monotone in
            // radius even when clamped. Bound both over the entire interval.
            const auto thickness = [&](double u) {
                const float radius = static_cast<float>(mass / u);
                return 3. * ComputeScaleHeight(radius) / radius;
            };
            const double z1 = thickness(std::max(ur[0], min_u)),
                         z2 = thickness(std::min(ur[1], max_u));
            const double top = std::max(z1, z2) + 2e-6;
            if (zr[0] > top || zr[1] < -top) return true;
            const double bottom = std::min(z1, z2) - 2e-6;
            const bool interior =
                ur[0] >= min_u && ur[1] <= max_u && zr[0] >= -bottom && zr[1] <= bottom;
            const double interval = segment.h * (hi - lo) * mass / frequency;
            const double affine_bound =
                interval * (1 / std::pow(std::max(ur[0], min_u), 2) + a * a);
            // Resolve partial cells more finely than the midpoint mesh.
            // Never infer a miss from endpoint membership.
            const double spacing = max_step / config_.volumetric_samples;
            if (!interior && affine_bound > std::min(spacing / 16, 1e-3 * mass)) {
                if (depth == 0) return false;
                const double mid = .5 * (lo + hi);
                return self(self, lo, mid, depth - 1) && self(self, mid, hi, depth - 1);
            }
            const double count = std::ceil(affine_bound / spacing);
            if (!(count > 0 && count <= 1000000)) return false;
            const int samples = static_cast<int>(count);
            for (int i = 0; i < samples; ++i) {
                if ((i % 256) == 0 && should_cancel_ && should_cancel_()) return false;
                const double f = lo + (hi - lo) * ((i + .5) / samples);
                const double u = image::Value(segment.u, f);
                if (!(u >= min_u && u <= max_u)) continue;
                const double radius = mass / u;
                const double mu = image::Value(segment.z, f);
                const float r = static_cast<float>(radius), z = static_cast<float>(radius * mu);
                float phi = 0;
                if (config_.enable_turbulence) {
                    const double x0 = image::Value(segment.x, f), y0 = image::Value(segment.y, f);
                    phi = static_cast<float>(std::atan2(y0 + a * u * x0, x0 - a * u * y0) +
                                             image::Value(segment.twist, f));
                }
                const float density = ComputeVolumetricOpacityDensity(r, z, phi);
                if (!(density > 0)) continue;
                const auto emitter = relativity::TryKerrStationaryFrameFrequencyTransfer(
                    1, frequency, angular_momentum, mass, spin, radius, mu,
                    ComputeOrbitalVelocity(r));
                const auto zamo = relativity::KerrZamoFrequencyTransfer(
                    1, frequency, angular_momentum, mass, spin, radius, mu);
                if (!emitter || !zamo) continue;
                const double dl = interval * (1 / (u * u) + a * a * mu * mu) / samples;
                // k.u_fluid is the emitter frequency even when only
                // the displayed colour uses the Doppler-suppressed branch.
                const double tau = density * emitter->frame_frequency * dl;
                const float temperature = ComputeVolumetricTemperature(r, z);
                spectral::Rgb source{};
                if (temperature > 0) {
                    const float g =
                        static_cast<float>(config_.doppler_beaming ? emitter->g : zamo->g);
                    source = color_modes::ApplyColorMode(config_.color_mode, temperature, g,
                                                         std::pow(temperature, 4.f), nullptr,
                                                         config_.disk_temperature_scale_kelvin);
                }
                const auto accepted = relativity::AccumulateObserverToSourceLayer(
                    transfer, {source.r, source.g, source.b}, tau, cap);
                if (!accepted) return false;
                active_length += dl * *accepted;
                if (transfer.optical_depth >= cap) break;
            }
            return true;
        };
        return visit(visit, 0, end, 32);
    };
    const auto event =
        relativity::KerrFiniteImage(position, tangent, mass, a, config_.escape_radius,
                                    config_.disk_inner, config_.disk_outer, march);
    if (!event) return {};
    TraceResult result;
    if (event->kind == relativity::KerrImageEvent::Kind::Sky) {
        auto direction = ProjectTerminalSky(*metric_, event->position, event->tangent);
        if (!direction) return {};
        result.outcome = TraceResult::Outcome::Escaped;
        result.final_direction = *direction;
        result.final_position = event->position;
    } else if (event->kind == relativity::KerrImageEvent::Kind::Capture) {
        result.outcome = TraceResult::Outcome::Horizon;
    } else
        return {};
    result.volumetric_hit = transfer.optical_depth > 0;
    result.optical_depth = static_cast<float>(transfer.optical_depth);
    result.volumetric_affine_length = static_cast<float>(active_length);
    for (int i = 0; i < 3; ++i)
        result.volumetric_emission[i] = static_cast<float>(transfer.observed_emission[i]);
    return result;
}

bool GeodesicTracer::AccumulateVolumetricEmission(const Vec4& entry_velocity,
                                                  const Vec4& exit_velocity, double affine_length,
                                                  float observer_frequency, const Vec4& entry_pos,
                                                  const Vec4& exit_pos, TraceResult& result,
                                                  const DopriPositionSegment* curve) {
    if (!std::isfinite(affine_length)) return false;
    if (affine_length <= 0.0) return true;
    if (curve && (!step_executor_ || !curve->IsFinite() ||
                  affine_length != curve->interval * curve->parameter_limit))
        return false;

    int N = config_.volumetric_samples;
    const double d_lambda = affine_length / N;

    // Carry the radiative-transfer solution across integration segments. The
    // previous implementation restarted from zero for every RK45 segment and
    // overwrote the result, so the reported optical depth depended on the final
    // step rather than the traversed volume.
    relativity::GreyTransferState transfer{
        {result.volumetric_emission[0], result.volumetric_emission[1],
         result.volumetric_emission[2]},
        result.optical_depth};
    double active_affine_length = 0.0;
    const double max_tau = static_cast<double>(config_.volumetric_tau_max);

    if (transfer.optical_depth >= max_tau) {
        result.optical_depth = static_cast<float>(max_tau);
        return true;
    }

    for (int i = 0; i < N; i++) {
        const double fraction = (static_cast<double>(i) + 0.5) / N;
        Vec4 position, past_velocity;
        if (curve) {
            if (should_cancel_ && should_cancel_()) return false;
            const auto sample =
                step_executor_->Sample(CoupledTrial::Full, curve->parameter_limit * fraction);
            if (!sample || !FiniteCoupledSample(*sample)) return false;
            position = sample->ray.position;
            past_velocity = sample->ray.velocity;
        } else {
            const AcceptedTraceSegmentSample sample = SampleAcceptedTraceSegment(
                entry_pos, entry_velocity, exit_pos, exit_velocity, affine_length, fraction);
            position = sample.position;
            past_velocity = sample.tangent;
        }
        const double x = position(1);
        const double y = position(2);
        const double z = position(3);

        const coordinates::Vec4Cart sample_cart{position(0), x, y, z};
        const double disk_r = coordinates::KerrSchildRadius(sample_cart, cached_a_ * cached_m_);
        const double chart_phi = std::atan2(y, x);
        const float phi = static_cast<float>(
            outgoing_chart_ ? outgoing_chart_->IngoingAzimuth(disk_r, chart_phi) : chart_phi);

        double disk_dtau = 0.0;
        core::spectral::Rgb disk_source;
        if (config_.enable_volumetric &&
            IsInVolumetricDisk(static_cast<float>(disk_r), static_cast<float>(z))) {
            const float disk_opacity = ComputeVolumetricOpacityDensity(static_cast<float>(disk_r),
                                                                       static_cast<float>(z), phi);
            const float temperature =
                ComputeVolumetricTemperature(static_cast<float>(disk_r), static_cast<float>(z));
            if (disk_opacity > 0.0f) {
                // Metric evaluation is needed only at an accepted volume
                // sample.  This keeps the now-unconditional segment sampler
                // cheap in the overwhelmingly empty part of a ray.
                Metric4d metric;
                Tensor<Dual<double>, 4, 4, 4> derivatives;
                metric_->Evaluate(position, metric, derivatives);
                // Use the stationary and axial Killing quantities to bridge
                // this Kerr-Schild state to the declared Boyer-Lindquist
                // circular-emitter/ZAMO frames.  A Kerr-Schild slicing normal
                // has radial motion and is not the Doppler-suppressed ZAMO.
                const Vec4 physical_photon = past_velocity * -1.0;
                const Vec4 covector = TensorOps::LowerIndex(physical_photon, metric);
                const double energy = -covector(0);
                const double angular_momentum = -y * covector(1) + x * covector(2);
                const double mass = cached_m_;
                const double spin = cached_a_ * mass;
                const double cos_theta = z / disk_r;
                const double omega = ComputeOrbitalVelocity(static_cast<float>(disk_r));
                const auto emitter_transfer = relativity::TryKerrStationaryFrameFrequencyTransfer(
                    observer_frequency, energy, angular_momentum, mass, spin, disk_r, cos_theta,
                    omega);
                const auto zamo_transfer = relativity::KerrZamoFrequencyTransfer(
                    observer_frequency, energy, angular_momentum, mass, spin, disk_r, cos_theta);
                if (!emitter_transfer || !zamo_transfer) continue;

                Vec4 emitter;
                emitter(0) = emitter_transfer->frame.time_component;
                emitter(1) = -emitter_transfer->frame.time_component * omega * y;
                emitter(2) = emitter_transfer->frame.time_component * omega * x;
                emitter(3) = 0.0;
                const auto disk_path =
                    relativity::ComovingPathLength(past_velocity, emitter, metric, d_lambda);
                if (!disk_path.has_value()) continue;
                disk_dtau = static_cast<double>(disk_opacity) * *disk_path;
                // A dark source still has the declared extinction. In
                // particular, the Page-Thorne inner-edge buffer is not vacuum.
                if (temperature > 0.0f) {
                    // Thin and volume emission share one colour law. This
                    // bolometric term serves the modes that need it.
                    const float emitted_source = std::pow(temperature, 4.0f);
                    const double source_frequency = config_.doppler_beaming
                                                        ? emitter_transfer->frame_frequency
                                                        : zamo_transfer->frame_frequency;
                    const float g = static_cast<float>(observer_frequency / source_frequency);
                    disk_source = core::color_modes::ApplyColorMode(
                        config_.color_mode, temperature, g, emitted_source, nullptr,
                        config_.disk_temperature_scale_kelvin);
                }
            }
        }

        double dtau = disk_dtau;
        if (!std::isfinite(dtau) || !(dtau > 0.0)) continue;
        const std::array<double, 3> source{disk_source.r, disk_source.g, disk_source.b};
        const auto accepted =
            relativity::AccumulateObserverToSourceLayer(transfer, source, dtau, max_tau);
        SIRIUS_ASSERT(accepted.has_value());
        if (!accepted.has_value()) continue;
        active_affine_length += d_lambda * *accepted;

        if (transfer.optical_depth >= max_tau) break;
    }

    if (curve && should_cancel_ && should_cancel_()) return false;
    result.volumetric_emission[0] = static_cast<float>(transfer.observed_emission[0]);
    result.volumetric_emission[1] = static_cast<float>(transfer.observed_emission[1]);
    result.volumetric_emission[2] = static_cast<float>(transfer.observed_emission[2]);
    result.optical_depth = static_cast<float>(transfer.optical_depth);
    result.volumetric_affine_length += static_cast<float>(active_affine_length);
    // Any represented positive layer contributes emission and attenuation.
    // A display-oriented 0.01 cutoff discarded valid optically thin transfer.
    result.volumetric_hit = result.volumetric_hit || (transfer.optical_depth > 0.0);
    return true;
}

// =============================================================================
// Ray-bundle (geodesic deviation) machinery (P2).
// =============================================================================
void GeodesicTracer::ComputeChristoffelCart(const Vec4& pos, double Gamma[4][4][4]) {
    Metric4d g;
    Tensor<Dual<double>, 4, 4, 4> dg;
    metric_->Evaluate(pos, g, dg);
    ChristoffelSymbols cs = TensorOps::Christoffel(g, dg);
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho) Gamma[mu][nu][rho] = cs.gamma(mu, nu, rho).real;
}

void GeodesicTracer::ComputeRiemannCart(const Vec4& pos, double R[4][4][4][4]) {
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sig = 0; sig < 4; ++sig) R[mu][nu][rho][sig] = 0.0;

    const auto decline = [&] {
        for (int mu = 0; mu < 4; ++mu)
            for (int nu = 0; nu < 4; ++nu)
                for (int rho = 0; rho < 4; ++rho)
                    for (int sig = 0; sig < 4; ++sig)
                        R[mu][nu][rho][sig] = std::numeric_limits<double>::quiet_NaN();
    };
    if (!metric_->IsValidEvent(pos)) {
        decline();
        return;
    }

    // Fourth-order centred differentiation suppresses the measured curvature
    // floor in the transported null variation. Relative steps 2.5e-4 and 5e-4
    // agree on the retained Kerr trajectories; this does not control the
    // separate Hermite/RK4 bundle truncation error. A positive local radius
    // keeps the stencil scale covariant, including sub-unit scene lengths.
    constexpr double kRelativeRiemannStep = 2.5e-4;
    const double radius = std::hypot(pos(1), pos(2), pos(3));
    double eps = kRelativeRiemannStep * (radius > 0.0 ? radius : 1.0);
    std::array<std::array<Vec4, 4>, 3> stencil;
    bool represented = false;
    for (int attempt = 0; attempt < std::numeric_limits<double>::digits; ++attempt) {
        if (!std::isfinite(eps) || !(eps > 0.0)) break;
        represented = true;
        for (int axis = 1; axis < 4; ++axis) {
            for (int node = 0; node < 4; ++node) {
                constexpr std::array<double, 4> offsets{-2.0, -1.0, 1.0, 2.0};
                auto& point = stencil[axis - 1][node];
                point = pos;
                point(axis) += offsets[node] * eps;
                represented = represented && std::isfinite(point(axis)) &&
                              point(axis) != pos(axis) && metric_->IsValidEvent(point);
            }
            const auto& points = stencil[axis - 1];
            represented = represented && points[0](axis) < points[1](axis) &&
                          points[1](axis) < pos(axis) && pos(axis) < points[2](axis) &&
                          points[2](axis) < points[3](axis);
        }
        if (represented) break;
        // A smaller spacing may keep all nodes in the same metric chart.
        // Never replace an unavailable stencil by a lower-order estimate.
        eps *= 0.5;
    }
    if (!represented) {
        decline();
        return;
    }

    double Gamma[4][4][4];
    ComputeChristoffelCart(pos, Gamma);

    // dGamma[rho][mu][nu][sig] = d_rho Gamma^mu_nu_sig; time derivatives vanish
    // (the Kerr-Schild family is stationary).
    double dGamma[4][4][4][4];
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int sig = 0; sig < 4; ++sig) dGamma[0][mu][nu][sig] = 0.0;

    for (int d = 1; d < 4; ++d) {
        double samples[4][4][4][4];
        for (int node = 0; node < 4; ++node)
            ComputeChristoffelCart(stencil[d - 1][node], samples[node]);
        for (int mu = 0; mu < 4; ++mu)
            for (int nu = 0; nu < 4; ++nu)
                for (int sig = 0; sig < 4; ++sig)
                    dGamma[d][mu][nu][sig] =
                        ((samples[0][mu][nu][sig] - samples[3][mu][nu][sig]) +
                         8.0 * (samples[2][mu][nu][sig] - samples[1][mu][nu][sig])) /
                        (12.0 * eps);
    }

    // R^mu_nu_rho_sig = d_rho Gamma^mu_nu_sig - d_sig Gamma^mu_nu_rho
    //                 + Gamma^mu_lam_rho Gamma^lam_nu_sig
    //                 - Gamma^mu_lam_sig Gamma^lam_nu_rho.
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sig = 0; sig < 4; ++sig) {
                    double val = dGamma[rho][mu][nu][sig] - dGamma[sig][mu][nu][rho];
                    for (int lam = 0; lam < 4; ++lam)
                        val += Gamma[mu][lam][rho] * Gamma[lam][nu][sig] -
                               Gamma[mu][lam][sig] * Gamma[lam][nu][rho];
                    R[mu][nu][rho][sig] = val;
                }
}

void GeodesicTracer::InitBundle(const std::array<Vec4, 2>& launch_screen, RayBundle& bundle) const {
    double eps = static_cast<double>(config_.bundle_angular_size);

    bundle.xi[0] = Vec4();
    bundle.xi[1] = Vec4();
    bundle.V[0] = Vec4();
    bundle.V[1] = Vec4();

    if (config_.bundle_point_source) {
        // Pupil bundle: the rays leave a point with an angular spread, so xi = 0
        // and D xi / d lambda spans the observer's Sachs screen (P3 footprint).
        bundle.V[0] = launch_screen[0] * eps;
        bundle.V[1] = launch_screen[1] * eps;
    } else {
        // Parallel bundle (identity Jacobian, D xi / d lambda = 0), matching the
        // oracle's BeamStateD::Initialise so the two are comparable (P2).
        bundle.xi[0] = launch_screen[0] * eps;
        bundle.xi[1] = launch_screen[1] * eps;
    }
}

bool GeodesicTracer::StepBundle(const Vec4& start_position, const Vec4& start_tangent,
                                const Vec4& end_position, const Vec4& end_tangent, double d_lambda,
                                RayBundle& bundle) {
    // Deviation right-hand side at one central-ray stage:
    //   d xi^mu / d lambda = V^mu - Gamma^mu_ab k^a xi^b
    //   d V^mu  / d lambda = -Gamma^mu_ab k^a V^b - R^mu_nu_rho_sig k^nu xi^rho k^sig
    auto rhs = [&](const Vec4& position, const Vec4& tangent, const RayBundle& state,
                   RayBundle& derivative) {
        if (!FiniteVector(position) || !FiniteVector(tangent) || !metric_->IsValidEvent(position))
            return false;
        double Gamma[4][4][4];
        double R[4][4][4][4];
        ComputeChristoffelCart(position, Gamma);
        ComputeRiemannCart(position, R);
        for (int column = 0; column < 2; ++column) {
            const Vec4& xi = state.xi[column];
            const Vec4& V = state.V[column];
            Vec4& dxi = derivative.xi[column];
            Vec4& dV = derivative.V[column];
            for (int mu = 0; mu < 4; ++mu) {
                double gk_xi = 0.0, gk_V = 0.0;
                for (int a = 0; a < 4; ++a) {
                    const double ka = tangent(a);
                    for (int b = 0; b < 4; ++b) {
                        gk_xi += Gamma[mu][a][b] * ka * xi(b);
                        gk_V += Gamma[mu][a][b] * ka * V(b);
                    }
                }
                double r_term = 0.0;
                for (int nu = 0; nu < 4; ++nu)
                    for (int rho = 0; rho < 4; ++rho)
                        for (int sig = 0; sig < 4; ++sig)
                            r_term += R[mu][nu][rho][sig] * tangent(nu) * xi(rho) * tangent(sig);
                dxi(mu) = V(mu) - gk_xi;
                dV(mu) = -gk_V - r_term;
            }
            if (!FiniteVector(dxi) || !FiniteVector(dV)) return false;
        }
        return true;
    };

    const auto advance = [](const RayBundle& state, const RayBundle& derivative, double amount) {
        RayBundle advanced;
        for (int column = 0; column < 2; ++column) {
            advanced.xi[column] = state.xi[column] + derivative.xi[column] * amount;
            advanced.V[column] = state.V[column] + derivative.V[column] * amount;
        }
        return advanced;
    };

    const double h = d_lambda;
    // Cubic Hermite central-ray midpoint. It matches both accepted endpoint
    // events and tangents and is fourth-order accurate for a smooth geodesic.
    const AcceptedTraceSegmentSample midpoint = SampleAcceptedTraceSegment(
        start_position, start_tangent, end_position, end_tangent, h, 0.5);

    RayBundle stage1, stage2, stage3, stage4;
    if (!rhs(start_position, start_tangent, bundle, stage1) ||
        !rhs(midpoint.position, midpoint.tangent, advance(bundle, stage1, 0.5 * h), stage2) ||
        !rhs(midpoint.position, midpoint.tangent, advance(bundle, stage2, 0.5 * h), stage3) ||
        !rhs(end_position, end_tangent, advance(bundle, stage3, h), stage4))
        return false;

    for (int column = 0; column < 2; ++column) {
        bundle.xi[column] += (stage1.xi[column] + stage2.xi[column] * 2.0 +
                              stage3.xi[column] * 2.0 + stage4.xi[column]) *
                             (h / 6.0);
        bundle.V[column] += (stage1.V[column] + stage2.V[column] * 2.0 + stage3.V[column] * 2.0 +
                             stage4.V[column]) *
                            (h / 6.0);
        if (!FiniteVector(bundle.xi[column]) || !FiniteVector(bundle.V[column])) return false;
    }
    return true;
}

Vec4 GeodesicTracer::TidalAcceleration(const Vec4& pos, const Vec4& k, const Vec4& xi) {
    double R[4][4][4][4];
    ComputeRiemannCart(pos, R);
    Vec4 accel;
    for (int mu = 0; mu < 4; ++mu) {
        double s = 0.0;
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sig = 0; sig < 4; ++sig)
                    s += R[mu][nu][rho][sig] * k(nu) * xi(rho) * k(sig);
        accel(mu) = -s;  // D^2 xi^mu / d lambda^2 = -R^mu_nu_rho_sig k^nu xi^rho k^sig.
    }
    return accel;
}

double GeodesicTracer::KretschmannScalar(const Vec4& pos) {
    double R[4][4][4][4];
    ComputeRiemannCart(pos, R);

    Metric4d gm, gim;
    Tensor<Dual<double>, 4, 4, 4> dg;
    metric_->Evaluate(pos, gm, dg);
    Metric4d gim_metric = metric_->InverseMetric(pos, gim) ? gim : TensorOps::Inverse(gm);

    double g[4][4], gi[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            g[i][j] = gm(i, j).real;
            gi[i][j] = gim_metric(i, j).real;
        }

    // Fully covariant R_mu_nu_rho_sig = g_mu_alpha R^alpha_nu_rho_sig.
    double Rd[4][4][4][4];
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sig = 0; sig < 4; ++sig) {
                    double s = 0.0;
                    for (int al = 0; al < 4; ++al) s += g[mu][al] * R[al][nu][rho][sig];
                    Rd[mu][nu][rho][sig] = s;
                }

    // Fully contravariant R^mu_nu_rho_sig = g^nu_b g^rho_c g^sig_d R^mu_b_c_d.
    double Ru[4][4][4][4];
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sig = 0; sig < 4; ++sig) {
                    double s = 0.0;
                    for (int b = 0; b < 4; ++b)
                        for (int c = 0; c < 4; ++c)
                            for (int d = 0; d < 4; ++d)
                                s += gi[nu][b] * gi[rho][c] * gi[sig][d] * R[mu][b][c][d];
                    Ru[mu][nu][rho][sig] = s;
                }

    double K = 0.0;
    for (int mu = 0; mu < 4; ++mu)
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sig = 0; sig < 4; ++sig) K += Rd[mu][nu][rho][sig] * Ru[mu][nu][rho][sig];
    return K;
}

bool GeodesicTracer::FinaliseBundle(const RayBundle& bundle, const Vec4& position, const Vec4& k,
                                    TraceResult::Beam& out) const {
    out.valid = false;
    for (int column = 0; column < 2; ++column)
        if (!FiniteVector(bundle.xi[column]) || !FiniteVector(bundle.V[column])) return false;
    const auto sky = SampleSourceSky(*metric_, position, k, outgoing_chart_);
    if (!sky.has_value()) return false;

    // Project with the spacetime metric onto the terminal observer's Sachs
    // screen. Longitudinal gauge additions proportional to k vanish here.
    const double a = TensorOps::InnerProduct(bundle.xi[0], sky->screen[0], sky->metric);
    const double c = TensorOps::InnerProduct(bundle.xi[0], sky->screen[1], sky->metric);
    const double b = TensorOps::InnerProduct(bundle.xi[1], sky->screen[0], sky->metric);
    const double d = TensorOps::InnerProduct(bundle.xi[1], sky->screen[1], sky->metric);

    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d))
        return false;
    // Scale by an exact binary exponent before extracting singular values.
    // Dividing by the largest entry can fabricate rank in a singular matrix.
    // Recover the small axis from
    // sigma_major*sigma_minor=|det M|: subtracting two nearly equal squared
    // norms otherwise rounds a finite, strongly sheared beam down to rank one.
    const double map_scale = std::max({std::abs(a), std::abs(b), std::abs(c), std::abs(d)});
    int map_exponent = 0;
    std::frexp(map_scale, &map_exponent);
    const double na = std::ldexp(a, -map_exponent);
    const double nb = std::ldexp(b, -map_exponent);
    const double nc = std::ldexp(c, -map_exponent);
    const double nd = std::ldexp(d, -map_exponent);
    // Scale determinant factors separately: a very small coefficient can
    // underflow under the screen's common scaling while its unscaled product
    // and minor axis are still representable.
    int ae = 0, be = 0, ce = 0, de = 0;
    const double af = std::frexp(a, &ae), bf = std::frexp(b, &be);
    const double cf = std::frexp(c, &ce), df = std::frexp(d, &de);
    const bool has_ad = a != 0.0 && d != 0.0, has_bc = b != 0.0 && c != 0.0;
    const int determinant_exponent = has_ad && has_bc ? std::max(ae + de, be + ce)
                                     : has_ad         ? ae + de
                                     : has_bc         ? be + ce
                                                      : 0;
    const double ad = af * df, bc = bf * cf;
    // Both rounded products need their residual: a lone FMA leaves the other
    // product's rounding error and can also fabricate a nonzero determinant.
    const double normalized_det =
        (std::ldexp(ad, ae + de - determinant_exponent) -
         std::ldexp(bc, be + ce - determinant_exponent)) +
        (std::ldexp(std::fma(af, df, -ad), ae + de - determinant_exponent) -
         std::ldexp(std::fma(bf, cf, -bc), be + ce - determinant_exponent));
    double det = std::ldexp(normalized_det, determinant_exponent);
    double area = std::abs(det);
    double eps = static_cast<double>(config_.bundle_angular_size);
    double area0 = eps * eps;

    out.transverse_area = static_cast<float>(area);
    out.area_ratio = (area0 > 0.0) ? static_cast<float>(area / area0) : 0.0f;
    out.magnification = (area > 1e-30) ? static_cast<float>(area0 / area) : 1.0e12f;

    const double normalized_major =
        0.5 * (std::hypot(na + nd, nb - nc) + std::hypot(na - nd, nb + nc));
    const double minor = normalized_major > 0.0
                             ? std::ldexp(std::abs(normalized_det) / normalized_major,
                                          determinant_exponent - map_exponent)
                             : 0.0;
    out.semi_major = static_cast<float>(std::ldexp(normalized_major, map_exponent));
    out.semi_minor = static_cast<float>(minor);
    // Output-plane orientation is the major eigenvector of M M^T. The
    // right-singular-vector expression (ab+cd) orients the input basis instead.
    double num = 2.0 * (na * nc + nb * nd);
    double den = na * na + nb * nb - nc * nc - nd * nd;
    out.orientation = static_cast<float>(0.5 * std::atan2(num, den));

    // Preserve the legacy radius-normalised diagnostic at every terminal.
    // Only an observer-sky exit gives it a source-footprint interpretation;
    // capture publishes a physical screen ellipse, not a celestial map.
    // Affine distance is not a coordinate-independent radius substitute.
    const double radius = std::sqrt(position(1) * position(1) + position(2) * position(2) +
                                    position(3) * position(3));
    const double inverse_radius = radius > 1.0e-12 ? 1.0 / radius : 0.0;
    out.footprint_major = static_cast<float>(out.semi_major * inverse_radius);
    out.footprint_minor = static_cast<float>(out.semi_minor * inverse_radius);
    for (const double value : {area, det, normalized_major, minor, num, den})
        if (!std::isfinite(value)) return false;
    for (const float value :
         {out.transverse_area, out.area_ratio, out.magnification, out.semi_major, out.semi_minor,
          out.orientation, out.footprint_major, out.footprint_minor})
        if (!std::isfinite(value)) return false;
    out.valid = true;
    return true;
}

}  // namespace sirius::backend
