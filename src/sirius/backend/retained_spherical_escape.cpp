#include "sirius/backend/retained_trace_executor.h"
#include "sirius/core/spherical_continuation/coupled_admission.h"

namespace sirius::backend {
namespace {
using core::relativity::finite_tail_detail::Range;

Range EncloseRetainedValue(const RetainedValue& value) {
    // The committed expansion defines the next local initial value, as in Step.
    return value.IsRepresented() ? Range(value.high) + Range(value.low) + Range(value.tail)
                                 : core::relativity::finite_tail_detail::InvalidRange();
}
}  // namespace

std::optional<std::array<RetainedValue, 40>> RetainedTraceExecutor::CommittedSphericalState(
    const Snapshot& snapshot) {
    std::lock_guard lock(mutex_);
    const auto thread = std::this_thread::get_id();
    const auto found = continuations_.find(thread);
    if (error_ || stopping_ || !active_traces_.contains(thread) || found == continuations_.end() ||
        !found->second.finish.valid || !found->second.dopri || !(snapshot == found->second.after))
        return {};
    return found->second.finish.physical;
}

bool RetainedTraceExecutor::TryDarkSphericalCapture(core::IMetric& metric,
                                                    const core::Lightray& ray,
                                                    const core::Rk45CoupledState& coupled,
                                                    const core::relativity::SphericalThinDisk& disk,
                                                    const std::function<bool()>& should_cancel) {
    using namespace core::relativity;
    using namespace finite_tail_detail;
    const auto cancelled = [&] {
        return (should_cancel && should_cancel()) || (should_cancel_ && should_cancel_());
    };
    if (!SupportsSphericalEscape() || cancelled()) return false;
    const auto* outgoing = dynamic_cast<const core::OutgoingKerrSchild*>(&metric);
    const auto* family =
        outgoing ? &outgoing->Source() : dynamic_cast<const core::KerrSchildFamily*>(&metric);
    if (!family) return false;
    const auto parameters = family->GetParams();
    if (parameters.a != 0 || parameters.Q != 0 || parameters.Lambda != 0) return false;
    const auto snapshot = PhysicalSnapshot(ray, coupled.variations, parameters, outgoing ? -1 : 1);
    const auto physical = CommittedSphericalState(snapshot);
    if (!physical) return false;
    Four position, tangent;
    for (unsigned i = 0; i < position.size(); ++i) {
        position[i] = EncloseRetainedValue((*physical)[i]);
        tangent[i] = EncloseRetainedValue((*physical)[4 + i]);
    }
    const auto chart =
        outgoing ? SphericalKerrSchildChart::Outgoing : SphericalKerrSchildChart::Ingoing;
    if (!CertifyDarkSphericalCapture(position, tangent, parameters.M, chart, disk) || cancelled())
        return false;
    std::lock_guard lock(mutex_);
    ++stats_.certified_dark_spherical_captures;
    return true;
}

void RetainedTraceExecutor::RecordSphericalEscape(const SphericalEscapeTrial& trial) {
    std::lock_guard lock(mutex_);
    ++stats_.certified_spherical_escapes;
    stats_.certified_spherical_turns += trial.periapsis.has_value();
    stats_.certified_spherical_panels += trial.panels;
}

std::optional<SphericalEscapeTrial> RetainedTraceExecutor::TrySphericalEscape(
    core::IMetric& metric, const core::Lightray& ray, const core::IntegratorConfig& config,
    const core::Rk45CoupledState& coupled, const SphericalEscapeRequest& request,
    const std::function<bool()>& should_cancel) {
    using namespace core::relativity;
    using namespace finite_tail_detail;
    if (!SupportsSphericalEscape() || request.maximum_panels == 0) return {};
    const std::function<bool()> cancelled = [&] {
        return (should_cancel && should_cancel()) || (should_cancel_ && should_cancel_());
    };
    if (cancelled()) return {};
    const auto* outgoing = dynamic_cast<const core::OutgoingKerrSchild*>(&metric);
    const auto* family =
        outgoing ? &outgoing->Source() : dynamic_cast<const core::KerrSchildFamily*>(&metric);
    if (!family) return {};
    const auto parameters = family->GetParams();
    if (parameters.a != 0 || parameters.Q != 0 || parameters.Lambda != 0) return {};

    const auto snapshot = PhysicalSnapshot(ray, coupled.variations, parameters, outgoing ? -1 : 1);
    const auto physical = CommittedSphericalState(snapshot);
    if (!physical) return {};
    CoupledLaunch launch;
    for (unsigned i = 0; i < launch.position.size(); ++i) {
        launch.position[i] = EncloseRetainedValue((*physical)[i]);
        launch.tangent[i] = EncloseRetainedValue((*physical)[4 + i]);
        for (unsigned column = 0; column < launch.displacement.size(); ++column) {
            launch.displacement[column][i] = EncloseRetainedValue((*physical)[8 + 8 * column + i]);
            launch.derivative[column][i] = EncloseRetainedValue((*physical)[12 + 8 * column + i]);
        }
    }
    SphericalTailControl control;
    control.maximum_panels = std::min(control.maximum_panels, request.maximum_panels);
    control.should_cancel = &cancelled;
    const auto path =
        request.through_turn ? SphericalTailPath::ExteriorTurn : SphericalTailPath::Outward;
    const double source_support =
        request.thin_disk ? request.thin_disk->minimum_radius : request.source_support_radius;
    const auto thin_disk = request.thin_disk
                               ? std::optional(SphericalThinDisk{request.thin_disk->inner_radius,
                                                                 request.thin_disk->outer_radius})
                               : std::nullopt;
    const auto tail =
        ContinueCoupled(metric, launch, source_support, request.boundary, control, path, thin_disk);
    if (!tail || !(SphericalCoupledStateErrorBound(*tail, config, coupled) <= 1.0) || cancelled())
        return {};
    const auto periapsis =
        tail->periapsis
            ? std::optional(std::midpoint(tail->periapsis->lower, tail->periapsis->upper))
            : std::nullopt;
    return SphericalEscapeTrial{tail->position,      tail->tangent, tail->variations,
                                tail->affine_length, periapsis,     tail->panels};
}
}  // namespace sirius::backend
