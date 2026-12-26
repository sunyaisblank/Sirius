#include "sirius/backend/retained_trace_executor.h"

#include "sirius/core/metrics/outgoing_kerr_schild.h"
#include "sirius/core/twofold.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <format>

namespace sirius::backend {
namespace {
double Rounded(const RetainedValue& value) {
    return (core::Twofold(value.high) + core::Twofold(value.low) + core::Twofold(value.tail))
        .Rounded();
}

void Physical(const RetainedEndpointOutput& input, core::Lightray& ray,
              core::GeodesicVariations& variations) {
    for (std::size_t i = 0; i < 4; ++i) {
        ray.position(static_cast<int>(i)) = Rounded(input.physical[i]);
        ray.velocity(static_cast<int>(i)) = Rounded(input.physical[4 + i]);
        for (std::size_t column = 0; column < 4; ++column) {
            variations[column].displacement(static_cast<int>(i)) =
                Rounded(input.physical[8 + 8 * column + i]);
            variations[column].derivative(static_cast<int>(i)) =
                Rounded(input.physical[12 + 8 * column + i]);
        }
    }
}

core::CoupledSegmentIncrement Increment(const std::array<RetainedValue, 20>& input) {
    core::CoupledSegmentIncrement result;
    for (std::size_t i = 0; i < 4; ++i) {
        result.position(static_cast<int>(i)) = Rounded(input[i]);
        for (std::size_t c = 0; c < 4; ++c)
            result.displacement[c](static_cast<int>(i)) = Rounded(input[4 + 4 * c + i]);
    }
    return result;
}
}  // namespace

RetainedTraceExecutor::RetainedTraceExecutor(RetainedCompute& compute,
                                             std::function<bool()> should_cancel,
                                             double maximum_submission_ms,
                                             std::size_t maximum_batch_rows,
                                             SphericalEscape spherical_escape)
    : compute_(compute),
      maximum_batch_rows_(maximum_batch_rows == 0
                              ? compute.Capacity()
                              : std::min(maximum_batch_rows, compute.Capacity())),
      maximum_submission_ms_(maximum_submission_ms),
      should_cancel_(std::move(should_cancel)),
      spherical_escape_(spherical_escape),
      stats_{.batch_row_counts = std::vector<std::uint64_t>(compute.Capacity() + 1)},
      dispatcher_(&RetainedTraceExecutor::Run, this) {}

RetainedTraceExecutor::~RetainedTraceExecutor() {
    {
        std::lock_guard lock(mutex_);
        stopping_ = true;
    }
    available_.notify_one();
    dispatcher_.join();
}

std::optional<base::Error> RetainedTraceExecutor::Error() const {
    std::lock_guard lock(mutex_);
    return error_;
}

bool RetainedTraceExecutor::Aborted() const {
    if (should_cancel_ && should_cancel_()) return true;
    // The dispatcher sets the error before it completes any refused request.
    std::lock_guard lock(mutex_);
    return error_.has_value() || stopping_;
}

void RetainedTraceExecutor::BeginTrace() {
    std::lock_guard lock(mutex_);
    const auto thread = std::this_thread::get_id();
    continuations_.erase(thread);
    ++active_traces_[thread];
}

void RetainedTraceExecutor::EndTrace() {
    bool removed = false;
    {
        std::lock_guard lock(mutex_);
        const auto thread = std::this_thread::get_id();
        continuations_.erase(thread);
        const auto active = active_traces_.find(thread);
        if (active != active_traces_.end() && --active->second == 0) {
            active_traces_.erase(active);
            removed = true;
        }
    }
    if (removed) available_.notify_one();
}

void RetainedTraceExecutor::RejectLastInterval() {
    std::lock_guard lock(mutex_);
    const auto found = continuations_.find(std::this_thread::get_id());
    if (found != continuations_.end()) {
        if (found->second.finish.valid) ++stats_.tracer_rollbacks;
        found->second.finish = {};
        found->second.dopri.reset();
    }
}

RetainedTraceExecutor::Stats RetainedTraceExecutor::Statistics() const {
    std::lock_guard lock(mutex_);
    auto result = stats_;
    if (first_request_wait_started_) {
        result.awaiting_first_request = true;
        result.current_first_request_wait_ms =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                      *first_request_wait_started_)
                .count();
    }
    return result;
}

void RetainedTraceExecutor::Run() {
    std::size_t batch_limit = compute_.Capacity();
    std::size_t safety_cap = batch_limit;
    for (;;) {
        const auto gather_limit = std::min(maximum_batch_rows_, batch_limit);
        std::vector<Request*> batch;
        double coalescing_ms = 0;
        bool coalescing_ready = false;
        bool coalescing_underfilled = false;
        bool coalescing_stopped = false;
        bool coalescing_traces_ready = false;
        bool full_batch = false;
        bool draining_error = false;
        {
            std::unique_lock lock(mutex_);
            if (!stopping_ && requests_.empty())
                first_request_wait_started_ = std::chrono::steady_clock::now();
            available_.wait(lock, [&] { return stopping_ || !requests_.empty(); });
            const auto first_request_started = first_request_wait_started_;
            first_request_wait_started_.reset();
            if (stopping_ && requests_.empty()) return;
            if (first_request_started) {
                const double waited_ms =
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() -
                                                              *first_request_started)
                        .count();
                ++stats_.first_request_waits;
                stats_.first_request_wait_ms += waited_ms;
                stats_.maximum_first_request_wait_ms =
                    std::max(stats_.maximum_first_request_wait_ms, waited_ms);
            }
            // A tail batch is ready when every live trace thread is queued.
            // Standalone calls remain independent of trace registration, and
            // the bounded window guarantees progress during intervening host work.
            const auto traces_ready = [&] {
                return !active_traces_.empty() && queued_registered_ == active_traces_.size();
            };
            const auto coalescing_started = std::chrono::steady_clock::now();
            coalescing_underfilled = requests_.size() < gather_limit;
            coalescing_ready = available_.wait_for(lock, std::chrono::milliseconds(1), [&] {
                return stopping_ || requests_.size() >= gather_limit || traces_ready();
            });
            coalescing_ms = std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - coalescing_started)
                                .count();
            coalescing_stopped = stopping_;
            coalescing_traces_ready = traces_ready();
            while (!requests_.empty() && batch.size() < gather_limit) {
                batch.push_back(requests_.front());
                if (requests_.front()->registered) --queued_registered_;
                requests_.pop_front();
            }
            full_batch = batch.size() == gather_limit;
            // The final locked fanout completes queued requests with the sticky
            // error; no further device work is needed to drain them.
            draining_error = error_.has_value();
        }
        // Exclude any serialized pre-dispatcher work from this gathered window.
        if (!draining_error) (void)compute_.TakeSubmissionFeedback();
        const auto execute_started = std::chrono::steady_clock::now();
        RetainedCompute::SubmissionFeedback feedback;
        if (!draining_error) {
            Execute(batch, batch_limit);
            feedback = compute_.TakeSubmissionFeedback();
        }
        bool projection_retry = false;
        if (maximum_submission_ms_ > 0 && feedback.safety_peak_ms > maximum_submission_ms_ &&
            feedback.safety_peak_rows > 1 && feedback.safety_one_row_ms <= maximum_submission_ms_ &&
            batch.size() == 1 && !batch.front()->camera && !batch.front()->sampling &&
            batch.front()->result) {
            // A single logical ray can have reducible endpoint or DP trial
            // rows. Its candidate stays private until a bounded serialized retry.
            auto& request = *batch.front();
            const auto cancelled = [&] {
                if (should_cancel_ && should_cancel_()) return true;
                std::lock_guard lock(mutex_);
                return stopping_;
            };
            bool cancel = cancelled();
            if (!cancel) {
                projection_retry = true;
                Execute(batch, 1);
                feedback.Merge(compute_.TakeSubmissionFeedback());
                cancel = cancelled();
            }
            if (cancel && request.result) {
                request.result = RetainedIntervalOutput{};
                request.result->failure = core::CoupledStepFailure::InvalidState;
                request.cancelled = true;
            }
        }
        const double execute_ms = draining_error
                                      ? 0
                                      : std::chrono::duration<double, std::milli>(
                                            std::chrono::steady_clock::now() - execute_started)
                                            .count();
        // Retain the original paired overshoot for sticky safety/soft feedback,
        // and every actual one-row overshoot from either observation window.
        const bool safety =
            maximum_submission_ms_ > 0 && feedback.safety_peak_ms > maximum_submission_ms_;
        const bool stalled =
            maximum_submission_ms_ > 0 && feedback.peak_ms > maximum_submission_ms_ && !safety;
        // A stall says nothing about the batch size, so size by device time.
        const double peak = stalled ? feedback.safety_peak_ms : feedback.peak_ms;
        {
            std::lock_guard lock(mutex_);
            // The owning dispatcher has returned from every synchronous device
            // call in this batch and any private retry. Publish a copied view;
            // progress readers must never read the live compute counters.
            if (!draining_error) {
                stats_.stage_timing = compute_.Statistics();
                stats_.endpoint_dense_timing = compute_.EndpointDenseStatistics();
                stats_.dopri_endpoint_timing = compute_.DopriEndpointStatistics();
            }
            ++stats_.batches;
            ++stats_.batch_row_counts[batch.size()];
            if (full_batch) ++stats_.full_batches;
            if (!coalescing_ready) ++stats_.coalescing_timeouts;
            if (coalescing_underfilled) ++stats_.coalescing_underfilled;
            if (coalescing_stopped) ++stats_.coalescing_stopped;
            if (coalescing_traces_ready) ++stats_.coalescing_traces_ready;
            stats_.coalescing_wait_ms += coalescing_ms;
            stats_.maximum_coalescing_wait_ms =
                std::max(stats_.maximum_coalescing_wait_ms, coalescing_ms);
            stats_.execute_ms += execute_ms;
            if (std::any_of(batch.begin(), batch.end(),
                            [](const Request* r) { return !r->camera && !r->sampling; }))
                ++stats_.interval_batches;
            if (std::any_of(batch.begin(), batch.end(), [](const Request* r) { return r->camera; }))
                ++stats_.camera_batches;
            if (std::any_of(batch.begin(), batch.end(),
                            [](const Request* r) { return r->sampling; }))
                ++stats_.sample_batches;
            if (projection_retry) ++stats_.paired_projection_retries;
            if (stalled) {
                ++stats_.host_stalls;
                stats_.maximum_host_stall_ms =
                    std::max(stats_.maximum_host_stall_ms, feedback.peak_ms);
            }
            const bool irreducible =
                maximum_submission_ms_ > 0 && feedback.safety_one_row_ms > maximum_submission_ms_;
            const bool on_device = feedback.safety_one_row_ms != feedback.safety_one_row_host_ms;
            if (irreducible && !error_)
                error_.emplace(
                    base::ErrorDomain::kDevice, "dispatch retained renderer",
                    std::format("single-row submission exceeded the safety duration: "
                                "stage={}, active_rows=1, submit_wait_ms={:.17g}, "
                                "{}limit_ms={:.17g}",
                                feedback.safety_one_row_stage
                                    ? RetainedCompute::StageName(*feedback.safety_one_row_stage)
                                    : "unknown",
                                feedback.safety_one_row_host_ms,
                                on_device
                                    ? std::format("device_ms={:.17g}, ", feedback.safety_one_row_ms)
                                    : "",
                                maximum_submission_ms_));
            const bool interval_work =
                std::any_of(batch.begin(), batch.end(),
                            [](const Request* r) { return !r->camera && !r->sampling; });
            if (!draining_error &&
                (safety || (peak == 0 && (interval_work || feedback.maximum_rows > 0))) &&
                batch_limit > 1) {
                safety_cap = std::min(safety_cap,
                                      peak == 0 ? 1 : std::max<std::size_t>(1, batch.size() / 2));
                batch_limit = std::min(batch_limit, safety_cap);
                ++stats_.safety_fallbacks;
            }
            if (compute_.DispatchTargetMs() > 0 && peak > compute_.DispatchTargetMs() &&
                batch_limit > 1) {
                batch_limit = std::max<std::size_t>(
                    1, std::min(batch_limit - 1,
                                static_cast<std::size_t>(batch.size() * .8 *
                                                         compute_.DispatchTargetMs() / peak)));
                ++stats_.batch_subdivisions;
            } else if (compute_.DispatchTargetMs() > 0 && peak > 0 &&
                       peak < .5 * compute_.DispatchTargetMs() && full_batch) {
                // Recover throughput after a temporary soft-target overshoot,
                // while preserving any irreversible safety ceiling.
                batch_limit = std::min(safety_cap, batch_limit * 2);
            }
            stats_.maximum_batch_rows = std::max(stats_.maximum_batch_rows, batch.size());
            for (auto* request : batch) {
                if (request->camera)
                    ++stats_.camera_rows;
                else if (request->sampling)
                    ++stats_.sample_rows;
                else
                    ++stats_.interval_rows;
                if (!request->camera && !request->sampling) {
                    const bool admitted = request->result && request->result->admissible && !error_;
                    if (admitted)
                        ++stats_.accepted_intervals;
                    else
                        ++stats_.rejected_intervals;
                    const double h = request->interval.interval;
                    const auto& control = request->interval.control;
                    const double scaled =
                        std::isfinite(h) && h > 0 && std::isfinite(control.frequency_scale) &&
                                control.frequency_scale > 0 &&
                                std::isfinite(control.length_scale) && control.length_scale > 0
                            ? h * control.frequency_scale / control.length_scale
                            : 0;
                    if (std::isfinite(h) && h > 0 && std::isfinite(scaled) && scaled > 0) {
                        if (stats_.interval_measurements++ == 0) {
                            stats_.interval_min = h;
                            stats_.scaled_interval_min = scaled;
                        }
                        stats_.interval_min = std::min(stats_.interval_min, h);
                        stats_.interval_max = std::max(stats_.interval_max, h);
                        stats_.interval_sum += h;
                        stats_.scaled_interval_min = std::min(stats_.scaled_interval_min, scaled);
                        stats_.scaled_interval_max = std::max(stats_.scaled_interval_max, scaled);
                        stats_.scaled_interval_sum += scaled;
                        constexpr std::array bounds{1e-6, 1e-5, 1e-4, 1e-3, 1e-2, .1, 1., 10.};
                        const auto bin = std::lower_bound(bounds.begin(), bounds.end(), scaled);
                        ++stats_.scaled_interval_bins[bin - bounds.begin()];
                    }
                    if (request->result) {
                        std::optional<std::size_t> dominant;
                        const auto& checks = request->result->error_checks;
                        for (std::size_t i = 0; i < checks.size(); ++i) {
                            const auto& observation = checks[i];
                            if (!observation.observed) continue;
                            auto& observed = stats_.error_checks[i];
                            ++observed.rows;
                            if (!observation.evaluated)
                                ++observed.refused;
                            else if (!std::isfinite(observation.ratio))
                                ++observed.invalid;
                            else {
                                observed.finite_ratio_sum += observation.ratio;
                                observed.finite_ratio_max =
                                    std::max(observed.finite_ratio_max, observation.ratio);
                                if (observation.ratio > 1) ++observed.over_one;
                            }
                            if (!dominant || observation.ratio > checks[*dominant].ratio)
                                dominant = i;
                        }
                        if (dominant) {
                            auto& counts = admitted ? stats_.dominant_admitted_checks
                                                    : stats_.dominant_rejected_checks;
                            ++counts[*dominant];
                            ++stats_.limiting_error_fields[checks[*dominant].field];
                        }
                    }
                }
                if (request->camera && !request->camera_result && !error_)
                    error_ = request->camera_result.error();
                if (request->sampling && !request->sample_result && !error_)
                    error_ = request->sample_result.error();
                if (!request->camera && !request->sampling && !request->result && !error_)
                    error_ = request->result.error();
                if (error_) {
                    request->camera_result = std::unexpected(*error_);
                    request->result = std::unexpected(*error_);
                    request->sample_result = std::unexpected(*error_);
                }
                request->completed = true;
                // The waiter owns this request on its stack. Hold the lock
                // until all notifications have returned.
                request->completion.notify_one();
            }
        }
    }
}

void RetainedTraceExecutor::Execute(std::span<Request*> requests,
                                    std::size_t projection_row_budget) {
    if (std::any_of(requests.begin(), requests.end(),
                    [](const Request* request) { return request->camera; })) {
        std::vector<RetainedRayCameraInput> packets;
        std::vector<Request*> cameras, steps;
        for (auto* request : requests) {
            if (request->camera) {
                cameras.push_back(request);
                packets.push_back(request->camera_input);
            } else
                steps.push_back(request);
        }
        const auto outputs = compute_.RayCamera(packets);
        for (std::size_t row = 0; row < cameras.size(); ++row)
            cameras[row]->camera_result =
                outputs ? base::Expected<RetainedCameraOutput>((*outputs)[row])
                        : std::unexpected(outputs.error());
        if (!steps.empty()) Execute(steps, projection_row_budget);
        return;
    }
    if (std::any_of(requests.begin(), requests.end(),
                    [](const Request* request) { return request->sampling; })) {
        std::vector<RetainedDopriSampleInput> packets;
        std::vector<Request*> samples, steps;
        for (auto* request : requests) {
            if (request->sampling) {
                samples.push_back(request);
                packets.push_back(request->sample_input);
            } else
                steps.push_back(request);
        }
        const auto outputs = SampleRetainedDopriIntervals(compute_, packets, projection_row_budget);
        for (std::size_t row = 0; row < samples.size(); ++row)
            samples[row]->sample_result =
                outputs ? base::Expected<RetainedDopriSampleOutput>((*outputs)[row])
                        : std::unexpected(outputs.error());
        if (!steps.empty()) Execute(steps, projection_row_budget);
        return;
    }
    const auto fail = [&](const base::Error& error) {
        for (auto* request : requests) request->result = std::unexpected(error);
    };
    std::vector<Request*> initializing;
    std::vector<RetainedInitializeInput> packets;
    for (auto* request : requests)
        if (!request->interval.start.valid) {
            initializing.push_back(request);
            packets.push_back(request->initialization);
        }
    if (!initializing.empty()) {
        const auto phase = compute_.Initialize(packets);
        if (!phase) {
            fail(phase.error());
            return;
        }
        // The two stages share the compact order. Continuations stay in the
        // original interval cohort and keep their committed starting state.
        std::vector<RetainedEndpointInput> endpoints(initializing.size());
        for (std::size_t row = 0; row < initializing.size(); ++row)
            if ((*phase)[row].valid) {
                const auto& interval = initializing[row]->interval;
                std::copy(interval.metric.begin(), interval.metric.end(),
                          endpoints[row].values.begin());
                std::copy((*phase)[row].phase.begin(), (*phase)[row].phase.end(),
                          endpoints[row].values.begin() + 4);
                endpoints[row].values[44] = RetainedValue::FromDouble(interval.chart);
            }
        const auto projected = compute_.Endpoint(endpoints);
        if (!projected) {
            fail(projected.error());
            return;
        }
        for (std::size_t row = 0; row < initializing.size(); ++row)
            initializing[row]->interval.start = (*projected)[row];
    }
    std::vector<RetainedIntervalInput> intervals;
    for (const auto* request : requests) intervals.push_back(request->interval);
    const auto results = AttemptRetainedDopriIntervals(compute_, intervals, projection_row_budget);
    if (!results) {
        fail(results.error());
        return;
    }
    for (std::size_t row = 0; row < requests.size(); ++row) {
        requests[row]->completed_stages += (*results)[row].attempted_stages;
        requests[row]->result = (*results)[row];
    }
}

namespace {
constexpr std::size_t kCameraDirection = 22;

std::optional<RetainedRayCameraInput> RayCameraInput(const core::KerrSchildParams& p,
                                                     double absolute_spin,
                                                     const core::CameraRay& camera) {
    if (!core::IsRepresentedCameraRay(camera) || !camera.active || !std::isfinite(absolute_spin))
        return std::nullopt;
    const core::coordinates::Vec4Bl origin(camera.origin(0), camera.origin(1), camera.origin(2),
                                           camera.origin(3));
    const auto cart = core::coordinates::BlToKerrSchildCart(origin, absolute_spin);
    const double theta = camera.origin(2), phi = std::atan2(cart.y, cart.x);
    const double st = std::sin(theta), ct = std::cos(theta), sp = std::sin(phi), cp = std::cos(phi);
    std::array<double, 45> values{};
    const std::array<double, 25> base{p.M,
                                      p.a,
                                      p.Q,
                                      p.Lambda,
                                      cart.t,
                                      cart.x,
                                      cart.y,
                                      cart.z,
                                      st * cp,
                                      st * sp,
                                      ct,
                                      -ct * cp,
                                      -ct * sp,
                                      st,
                                      -sp,
                                      cp,
                                      0,
                                      -camera.beta_forward,
                                      -camera.beta_up,
                                      camera.beta_right,
                                      camera.aperture_right,
                                      -camera.aperture_up,
                                      camera.direction(1),
                                      camera.direction(2),
                                      camera.direction(3)};
    std::copy(base.begin(), base.end(), values.begin());
    if (camera.phase_space)
        for (std::size_t column = 0; column < 4; ++column) {
            for (std::size_t axis = 0; axis < 3; ++axis)
                values[25 + 4 * axis + column] = camera.phase_space->direction[axis][column];
            values[37 + column] = camera.phase_space->pupil_right[column];
            values[41 + column] = -camera.phase_space->pupil_up[column];
        }
    RetainedRayCameraInput input;
    for (std::size_t i = 0; i < values.size(); ++i)
        input.values[i] = RetainedValue::FromDouble(values[i]);
    return input;
}
}  // namespace

std::optional<RetainedCameraOutput> RetainedTraceExecutor::ReadCameraLaunch(
    const RetainedRayCameraInput& input) {
    if (should_cancel_ && should_cancel_()) return std::nullopt;
    Request request;
    request.camera = true;
    request.camera_input = input;
    {
        std::unique_lock lock(mutex_);
        if (error_ || stopping_) return std::nullopt;
        request.registered = active_traces_.contains(std::this_thread::get_id());
        requests_.push_back(&request);
        if (request.registered) ++queued_registered_;
        available_.notify_one();
        request.completion.wait(lock, [&] { return request.completed; });
    }
    if (!request.camera_result || !request.camera_result->valid) return std::nullopt;
    return *request.camera_result;
}

std::optional<DetectorLaunchFrame> RetainedTraceExecutor::EncloseDetectorLaunchFrame(
    core::IMetric& metric, double absolute_spin, const core::CameraRay& camera) {
    const auto* family = dynamic_cast<const core::KerrSchildFamily*>(&metric);
    if (!family || !camera.phase_space ||
        !core::relativity::finite_tail_detail::RoundingEnvironment() ||
        (should_cancel_ && should_cancel_()))
        return std::nullopt;
    const auto parameters = family->GetParams();
    using Range = DetectorLaunchFrame::Range;
    const auto enclosure = [](const RetainedValue& value) {
        return Range(value.high) + Range(value.low) + Range(value.tail) +
               Range(-value.radius, value.radius);
    };
    // At a fixed pupil, with direction seed derivatives zero, V is affine
    // in the normalized local direction. Four retained rows recover all
    // coefficients while preserving the device's arithmetic bounds.
    auto basis = camera;
    basis.phase_space->direction = {};
    constexpr std::array<std::array<double, 3>, 4> directions{
        {{1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    for (int axis = 0; axis < 3; ++axis) basis.direction(axis + 1) = directions[0][axis];
    auto input = RayCameraInput(parameters, absolute_spin, basis);
    if (!input) return std::nullopt;
    // The first basis packet captures every fixed-pupil input, including
    // the sign of zeros. The other packets only replace its direction.
    const auto key = *input;
    const auto matches = [&](const auto& entry) {
        return entry &&
               std::memcmp(entry->input.values.data(), key.values.data(), sizeof(key.values)) == 0;
    };
    std::array<DetectorLaunchFrame::Variations, 4> measured;
    DetectorLaunchFrame frame;
    frame.metric = {parameters.M, parameters.a, parameters.Q, parameters.Lambda};
    frame.pupil = camera;
    {
        std::lock_guard lock(mutex_);
        if (error_ || stopping_) return std::nullopt;
        const auto found = std::ranges::find_if(detector_pupils_, matches);
        if (found != detector_pupils_.end()) {
            auto reused = (*found)->frame;
            reused.metric = frame.metric;
            reused.pupil = camera;
            return reused;
        }
    }
    for (std::size_t row = 0; row < directions.size(); ++row) {
        for (std::size_t axis = 0; axis < 3; ++axis)
            input->values[kCameraDirection + axis] =
                RetainedValue::FromDouble(directions[row][axis]);
        const auto result = ReadCameraLaunch(*input);
        if (!result) return std::nullopt;
        for (int i = 0; i < 4; ++i) {
            if (row == 0) {
                frame.position[i] = enclosure(result->values[i]);
                for (int axis = 0; axis < 4; ++axis) {
                    frame.tetrad[axis][i] = enclosure(result->values[8 + 4 * axis + i]);
                    frame.displacement[axis][i] = enclosure(result->values[24 + 4 * axis + i]);
                }
            }
            for (int col = 0; col < 4; ++col)
                measured[row][col][i] = enclosure(result->values[56 + 4 * col + i]);
        }
    }
    for (int col = 0; col < 4; ++col)
        for (int i = 0; i < 4; ++i) {
            const auto forward = measured[0][col][i], reverse = measured[1][col][i];
            auto& constant = frame.covariant[0][col][i];
            constant = (forward + reverse) * Range(0.5);
            frame.covariant[1][col][i] = (forward - reverse) * Range(0.5);
            frame.covariant[2][col][i] = measured[2][col][i] - constant;
            frame.covariant[3][col][i] = measured[3][col][i] - constant;
        }
    if (should_cancel_ && should_cancel_()) return std::nullopt;
    {
        std::lock_guard lock(mutex_);
        if (error_ || stopping_) return std::nullopt;
        // Concurrent misses may finish in either order. An existing entry
        // for these complete inputs is already sufficient.
        if (std::ranges::none_of(detector_pupils_, matches)) {
            detector_pupils_[next_detector_pupil_] = DetectorPupilEntry{key, frame};
            next_detector_pupil_ = (next_detector_pupil_ + 1) % detector_pupils_.size();
        }
    }
    return frame;
}

std::optional<core::CameraLaunch> RetainedTraceExecutor::Launch(core::IMetric& metric,
                                                                double absolute_spin,
                                                                const core::CameraRay& camera) {
    const auto* family = dynamic_cast<const core::KerrSchildFamily*>(&metric);
    if (!family || (should_cancel_ && should_cancel_())) return std::nullopt;
    const auto input = RayCameraInput(family->GetParams(), absolute_spin, camera);
    if (!input) return std::nullopt;
    const auto result = ReadCameraLaunch(*input);
    if (!result) return std::nullopt;
    const auto& output = result->values;
    core::CameraLaunch launch;
    for (int mu = 0; mu < 4; ++mu) {
        launch.position(mu) = Rounded(output[mu]);
        launch.tangent(mu) = Rounded(output[4 + mu]);
        launch.observer.time(mu) = Rounded(output[8 + mu]);
        for (int axis = 0; axis < 3; ++axis)
            launch.observer.spatial[axis](mu) = Rounded(output[12 + 4 * axis + mu]);
        for (int column = 0; column < 4; ++column) {
            launch.variations[column].displacement(mu) = Rounded(output[24 + 4 * column + mu]);
            launch.variations[column].derivative(mu) = Rounded(output[56 + 4 * column + mu]);
        }
    }
    return launch;
}

RetainedTraceExecutor::Snapshot RetainedTraceExecutor::PhysicalSnapshot(
    const core::Lightray& ray, const core::GeodesicVariations& variations,
    const core::KerrSchildParams& parameters, double chart) {
    Snapshot snapshot;
    snapshot.metric = {parameters.M, parameters.a, parameters.Q, parameters.Lambda};
    snapshot.chart = chart;
    for (int i = 0; i < 4; ++i) {
        snapshot.physical[i] = ray.position(i);
        snapshot.physical[4 + i] = ray.velocity(i);
        for (unsigned c = 0; c < variations.size(); ++c) {
            snapshot.physical[8 + 8 * c + i] = variations[c].displacement(i);
            snapshot.physical[12 + 8 * c + i] = variations[c].derivative(i);
        }
    }
    return snapshot;
}

bool RetainedTraceExecutor::Step(core::Lightray& ray, core::IMetric& metric,
                                 const core::IntegratorConfig& config,
                                 core::Rk45CoupledState& coupled,
                                 core::Rk45CoupledComparison& comparison) {
    const auto thread = std::this_thread::get_id();
    {
        std::lock_guard lock(mutex_);
        const auto previous = continuations_.find(thread);
        if (previous != continuations_.end()) previous->second.dopri.reset();
    }
    if (should_cancel_ && should_cancel_()) {
        ray.terminated = 3;
        coupled.failure = core::CoupledStepFailure::InvalidState;
        return false;
    }
    auto* outgoing = dynamic_cast<core::OutgoingKerrSchild*>(&metric);
    auto* family = outgoing ? &outgoing->Source() : dynamic_cast<core::KerrSchildFamily*>(&metric);
    if (!family) {
        ray.terminated = 3;
        coupled.failure = core::CoupledStepFailure::InvalidState;
        return false;
    }
    const auto parameters = family->GetParams();
    // The coordinator owns its rounded affine-time ledger. It is not part of
    // the autonomous Hamiltonian phase and must not invalidate retained limbs.
    const auto snapshot = PhysicalSnapshot(ray, coupled.variations, parameters, outgoing ? -1 : 1);
    Request request;
    for (std::size_t i = 0; i < 4; ++i)
        request.interval.metric[i] = request.initialization.values[i] =
            RetainedValue::FromDouble(snapshot.metric[i]);
    for (std::size_t i = 0; i < 40; ++i)
        request.initialization.values[4 + i] = RetainedValue::FromDouble(snapshot.physical[i]);
    request.initialization.values[44] = RetainedValue::FromDouble(snapshot.chart);
    request.interval.chart = snapshot.chart;
    request.interval.interval = ray.step_size;
    request.interval.control = {config, coupled.length_scale, coupled.frequency_scale,
                                coupled.tolerance, coupled.column_scale};
    {
        std::unique_lock lock(mutex_);
        if (error_ || stopping_) {
            ray.terminated = 3;
            coupled.failure = core::CoupledStepFailure::InvalidState;
            return false;
        }
        const auto cached = continuations_.find(thread);
        if (cached != continuations_.end()) {
            if (snapshot == cached->second.after && cached->second.finish.valid) {
                request.interval.start = cached->second.finish;
                // The accepted expansion defines the next local numerical
                // initial value exactly. Preserve every limb; its predecessor's
                // enclosure remains in the cached result, while this new local
                // expression starts fresh. These arithmetic boxes are not a
                // global trajectory certificate or the truncation estimator.
                for (auto* values :
                     {&request.interval.start.phase, &request.interval.start.physical})
                    for (auto& value : *values) value.radius = 0;
            } else if (snapshot == cached->second.before)
                request.interval.start = cached->second.start;
        }
        if (request.interval.start.valid)
            ++stats_.reused_phases;
        else
            ++stats_.initialized_phases;
        request.registered = active_traces_.contains(thread);
        requests_.push_back(&request);
        if (request.registered) ++queued_registered_;
        available_.notify_one();
        request.completion.wait(lock, [&] { return request.completed; });
    }
    coupled.central_stages += request.completed_stages;
    coupled.variation_stages += request.completed_stages;
    if (request.cancelled) {
        ray.terminated = 3;
        coupled.failure = core::CoupledStepFailure::InvalidState;
        return false;
    }
    if (!request.result) {
        ray.terminated = 3;
        coupled.failure = core::CoupledStepFailure::InvalidState;
        return false;
    }
    const auto& result = *request.result;
    coupled.failure = result.failure;
    Continuation continuation;
    continuation.before = snapshot;
    continuation.start = request.interval.start;
    continuation.origin = ray;
    if (!result.admissible) {
        if (ray.step_size <= config.min_step)
            ray.terminated = 5;
        else
            ray.step_size = std::max(config.min_step, ray.step_size * .5f);
        std::lock_guard lock(mutex_);
        continuations_[thread] = continuation;
        return false;
    }
    const float interval = ray.step_size;
    comparison = {};
    comparison.lower_order = comparison.midpoint = comparison.refined_endpoint = ray;
    Physical(result.lower, comparison.lower_order, comparison.lower_variations);
    Physical(result.midpoint, comparison.midpoint, comparison.midpoint_variations);
    Physical(result.refined, comparison.refined_endpoint, comparison.refined_variations);
    comparison.lower_order.proper_time += interval;
    comparison.midpoint.proper_time += interval * .5f;
    comparison.refined_endpoint.proper_time += interval;
    comparison.full_increment = Increment(result.full_increment);
    comparison.lower_increment = Increment(result.lower_increment);
    comparison.midpoint_increment = Increment(result.midpoint_increment);
    comparison.refined_increment = Increment(result.refined_increment);
    if (result.dopri)
        for (std::size_t trial = 0; trial < core::kCoupledTrialCount; ++trial)
            comparison.dopri_positions[trial] = result.dopri->positions[trial];
    comparison.error_ratio = result.error_ratio;
    Physical(result.full, ray, coupled.variations);
    const auto acceleration_started = std::chrono::steady_clock::now();
    ray.acceleration = core::Geodesic::CalculateAcceleration(ray.velocity, ray.position, &metric);
    const double acceleration_ms = std::chrono::duration<double, std::milli>(
                                       std::chrono::steady_clock::now() - acceleration_started)
                                       .count();
    ray.proper_time += interval;
    ray.coordinate_time += static_cast<float>(interval * std::abs(ray.velocity(0)));
    const float candidate_step = core::Geodesic::ComputeOptimalStep(
        interval, static_cast<float>(result.embedded_projected_error_ratio), 1, config);
    ray.step_size = core::Geodesic::LimitAcceptedStepGrowth(
        interval, candidate_step, static_cast<float>(result.error_ratio), config);
    continuation.after = PhysicalSnapshot(ray, coupled.variations, parameters, snapshot.chart);
    continuation.finish = result.full;
    continuation.dopri = result.dopri;
    {
        std::lock_guard lock(mutex_);
        continuations_[thread] = continuation;
        ++stats_.acceleration_calls;
        stats_.acceleration_ms += acceleration_ms;
        if (ray.step_size < candidate_step) ++stats_.dense_growth_limits;
    }
    return true;
}

std::optional<core::CoupledSegmentSample> RetainedTraceExecutor::Sample(core::CoupledTrial trial,
                                                                        double fraction,
                                                                        const core::Vec4* normal) {
    if (should_cancel_ && should_cancel_()) return std::nullopt;
    Request request;
    request.sampling = true;
    core::Lightray origin{};
    const auto index = static_cast<std::size_t>(trial);
    if (index >= core::kCoupledTrialCount || !std::isfinite(fraction) || fraction < 0 ||
        fraction > 1)
        return std::nullopt;
    {
        std::unique_lock lock(mutex_);
        if (error_ || stopping_) return std::nullopt;
        const auto thread = std::this_thread::get_id();
        const auto found = continuations_.find(thread);
        if (found == continuations_.end() || !found->second.finish.valid || !found->second.dopri)
            return std::nullopt;
        origin = found->second.origin;
        request.sample_input.interval = found->second.dopri;
        request.sample_input.trial = index;
        request.sample_input.fraction = fraction;
        if (normal) request.sample_input.normal = *normal;
        if (!normal && (fraction == 0 || fraction == 1)) {
            // The immutable trial already owns its projected endpoint. Reading
            // it does no device work and need not wait for a dispatch batch.
            const auto& curve = *request.sample_input.interval;
            const auto& endpoint = fraction == 0 ? curve.starts[index] : curve.endpoints[index];
            request.sample_result->physical = endpoint.physical;
            request.sample_result->valid = endpoint.valid;
            const auto stage = fraction == 0 ? 0 : 6;
            for (std::size_t axis = 0; axis < 4; ++axis)
                request.sample_result->polynomial_tangent[axis] =
                    curve.packets[index].values[80 + 40 * stage + axis];
        } else {
            request.registered = active_traces_.contains(thread);
            requests_.push_back(&request);
            if (request.registered) ++queued_registered_;
            available_.notify_one();
            request.completion.wait(lock, [&] { return request.completed; });
        }
    }
    if ((should_cancel_ && should_cancel_()) || !request.sample_result ||
        !request.sample_result->valid)
        return std::nullopt;
    core::CoupledSegmentSample sample;
    sample.ray = origin;
    RetainedEndpointOutput physical;
    physical.physical = request.sample_result->physical;
    Physical(physical, sample.ray, sample.variations);
    core::Vec4 polynomial_tangent;
    for (int axis = 0; axis < 4; ++axis)
        polynomial_tangent(axis) = Rounded(request.sample_result->polynomial_tangent[axis]);
    sample.polynomial_tangent = polynomial_tangent;
    const double interval = request.sample_input.interval->positions[index].interval;
    sample.ray.proper_time += static_cast<float>(interval * fraction);
    if (trial == core::CoupledTrial::SecondHalf)
        sample.ray.proper_time += static_cast<float>(interval);
    return sample;
}

}  // namespace sirius::backend
