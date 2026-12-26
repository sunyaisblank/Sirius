#include "sirius/render/render_evidence.h"

#include "sirius/render/session/render_session.h"
#include "sirius/render/vulkan_renderer.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

namespace sirius::render {

void ReportTilePreviewFailure(TilePreviewFailure failure) {
    const char* component = "render_session";
    const char* stage = "callback";
    if (failure == TilePreviewFailure::Snapshot) stage = "snapshot";
    if (failure == TilePreviewFailure::VulkanTile) {
        component = "vulkan_renderer";
        stage = "tile_publication";
    }
    std::fprintf(stderr,
                 "SIRIUS_EVENT {\"schema\":\"sirius-runtime-event-v1\",\"severity\":\"warning\","
                 "\"component\":\"%s\",\"event\":\"tile_preview_degraded\",\"stage\":\"%s\","
                 "\"radiance_retained\":true}\n",
                 component, stage);
}

void ReportFailedSamples(std::uint64_t samples, std::uint64_t lost_pixels) {
    std::fprintf(stderr,
                 "SIRIUS_EVENT {\"schema\":\"sirius-runtime-event-v1\",\"severity\":\"warning\","
                 "\"component\":\"render_session\",\"event\":\"failed_rays_left_out\","
                 "\"failed_samples\":%llu,\"magenta_pixels\":%llu}\n",
                 static_cast<unsigned long long>(samples),
                 static_cast<unsigned long long>(lost_pixels));
}

static void RecordCameraControls(nlohmann::json& json, const SessionCamera& camera) {
    const auto angles = [](core::SkySettings a) {
        return nlohmann::json::array({a.yaw, a.pitch, a.roll});
    };
    if (camera.camera_roll_degrees != 0) json["camera_roll_degrees"] = camera.camera_roll_degrees;
    if (camera.sky.gain != 1) json["sky_gain"] = camera.sky.gain;
    if (camera.opposite_sky.gain != 1) json["opposite_sky_gain"] = camera.opposite_sky.gain;
    if (camera.sky.Rotated()) json["sky_yaw_pitch_roll_degrees"] = angles(camera.sky);
    if (camera.opposite_sky.Rotated())
        json["opposite_sky_yaw_pitch_roll_degrees"] = angles(camera.opposite_sky);
}

std::string SessionSceneEvidenceJson(const SessionConfig& config, std::size_t point_star_count) {
    const char* backend = nullptr;
    switch (config.backend) {
        case RenderBackend::Cpu:
            backend = "Cpu";
            break;
        case RenderBackend::Vulkan:
            backend = "Vulkan";
            break;
        default:
            SIRIUS_ASSERT(false);
            backend = "Invalid";
            break;
    }

    const auto lens = core::LensName(config.lens_type);
    SIRIUS_ASSERT(lens != "Invalid");

    std::ostringstream evidence;
    evidence.imbue(std::locale::classic());
    evidence << std::setprecision(std::numeric_limits<double>::max_digits10)
             << "{\"schema\":\"sirius-render-scene-v1\"" << ",\"backend\":\"" << backend << "\""
             << ",\"metric\":\"" << core::MetricInfoFor(config.metric_id).canonical_name << "\""
             << ",\"spin\":" << config.black_hole_spin;
    if (config.metric_id == core::MetricId::ReissnerNordstrom ||
        config.metric_id == core::MetricId::KerrNewman)
        evidence << ",\"charge_ratio\":" << config.black_hole_charge;
    if (config.metric_id == core::MetricId::MorrisThorne)
        evidence << ",\"throat_radius\":" << config.throat_radius << ",\"wormhole_topology\":\""
                 << (config.wormhole_topology == WormholeTopology::TwoSheet ? "TwoSheet"
                                                                            : "OneSheetCapture")
                 << "\"";
    if (config.enable_disk && config.disk_outer_m != core::kDefaultDiskOuterM)
        evidence << ",\"disk_outer_m\":" << config.disk_outer_m;
    if (config.enable_disk && config.color_mode == core::color_modes::Mode::TrueColor)
        evidence << ",\"disk_radiance\":\"visible_band_v1\",\"disk_radiance_reference_kelvin\":"
                 << std::max(static_cast<double>(config.disk_temperature_scale),
                             core::spectral::kVisibleReferenceFloorKelvin);
    else if (config.enable_disk && config.color_mode == core::color_modes::Mode::Bolometric)
        evidence << ",\"disk_radiance\":\"bolometric_v1\"";
    if (config.cosmological_constant > 0)
        evidence << ",\"cosmological_constant\":" << config.cosmological_constant;
    evidence << ",\"width\":" << config.width << ",\"height\":" << config.height
             << ",\"samples_per_pixel\":" << config.samples_per_pixel
             << ",\"field_of_view\":" << static_cast<double>(config.camera_fov)
             << ",\"disk_enabled\":" << (config.enable_disk ? "true" : "false")
             << ",\"ray_bundles\":" << (config.ray_bundles ? "true" : "false")
             << ",\"point_starfield\":" << (config.point_starfield ? "true" : "false")
             << ",\"point_star_count\":" << point_star_count << ",\"point_brightness_scale\":"
             << static_cast<double>(config.point_starfield_config.brightness_scale)
             << ",\"point_seed\":" << config.point_starfield_config.seed
             << ",\"point_min_distance_pc\":"
             << static_cast<double>(config.point_starfield_config.min_distance_pc)
             << ",\"point_max_distance_pc\":"
             << static_cast<double>(config.point_starfield_config.max_distance_pc)
             << ",\"camera_beta\":[" << config.camera_beta_forward << ',' << config.camera_beta_up
             << ',' << config.camera_beta_right << "]" << ",\"lens\":\"" << lens << "\""
             << ",\"focal_length\":" << static_cast<double>(config.camera_focal_length)
             << ",\"aperture\":" << static_cast<double>(config.camera_aperture)
             << ",\"focus_distance\":" << static_cast<double>(config.camera_focus_distance) << '}';
    if (config.camera_roll_degrees != 0 || !config.sky_path.empty() || config.HasDiskClock() ||
        config.sky.Active() || config.opposite_sky.Active()) {
        auto scene = nlohmann::json::parse(evidence.str());
        RecordCameraControls(scene, config);
        if (!config.sky_path.empty()) {
            // The name and size identify the image. The folder may be private.
            const std::filesystem::path sky(config.sky_path);
            std::error_code ignored;
            const auto bytes = std::filesystem::file_size(sky, ignored);
            scene["sky_image"] = {{"file", sky.filename().string()},
                                  {"bytes", ignored ? 0 : bytes}};
        }
        const auto keys = [](const std::vector<core::EmissionCurve::Key>& envelope) {
            auto values = nlohmann::json::array();
            for (const auto& key : envelope) {
                using Curve = core::EmissionCurve::Curve;
                const auto curve = key.outgoing == Curve::Smooth ? "smooth"
                                   : key.outgoing == Curve::Hold ? "hold"
                                                                 : "linear";
                values.push_back({key.time_m, key.strength, curve});
            }
            return values;
        };
        if (config.disk_emission) {
            auto& emission = scene["disk_emission"];
            emission["model"] = "retarded_radial_temperature_ratio_v1";
            emission["observer_time_m"] = config.observer_time_m;
            emission["time_per_frame_m"] = config.disk_emission->time_per_frame_m;
            for (const auto& ring : config.disk_emission->rings)
                emission["rings"].push_back(
                    {{"radius_m", ring.radius_m},
                     {"temperature_ratio_m", keys(ring.temperature_ratio)}});
        }
        if (const auto& field = config.disk_structure; field.temperature_sigma_dex > 0)
            scene["disk_structure"] = {{"model", "statistical_sheared_lognormal_v1"},
                                       {"observer_time_m", config.observer_time_m},
                                       {"temperature_sigma_dex", field.temperature_sigma_dex},
                                       {"lifetime_orbits", field.lifetime_orbits},
                                       {"azimuthal_cells", field.azimuthal_cells},
                                       {"octaves", field.octaves},
                                       {"seed", field.seed}};
        if (const auto& atmosphere = config.disk_atmosphere; atmosphere.Active()) {
            using Model = core::ColourCorrection::Model;
            auto& target = scene["disk_atmosphere"];
            target["limb_darkening"] = atmosphere.limb_darkening ? "electron_scattering" : "none";
            target["colour_correction"] = atmosphere.colour.model == Model::Fixed      ? "fixed"
                                          : atmosphere.colour.model == Model::Done2012 ? "done_2012"
                                                                                       : "none";
            if (atmosphere.colour.model == Model::Fixed)
                target["colour_correction_factor"] = atmosphere.colour.fixed_factor;
        }
        if (config.disk_spots.empty()) return scene.dump();
        const auto describe = [&](const core::OrbitingSpot& spot) {
            nlohmann::json profile = {{"model", "rigid_gaussian_temperature_v1"},
                                      {"observer_time_m", config.observer_time_m},
                                      {"time_per_frame_m", spot.time_per_frame_m},
                                      {"radius_m", spot.radius_m},
                                      {"radial_sigma_m", spot.radial_sigma_m},
                                      {"angular_sigma_radians", spot.angular_sigma},
                                      {"initial_azimuth_radians", spot.initial_azimuth},
                                      {"temperature_ratio", spot.temperature_ratio}};
            using Spot = core::OrbitingSpot;
            if (spot.rotation == Spot::Rotation::Keplerian)
                profile["model"] = "keplerian_gaussian_temperature_v1";
            if (spot.epoch_m != 0) profile["epoch_m"] = spot.epoch_m;
            if (!spot.envelope.empty()) profile["envelope_m"] = keys(spot.envelope);
            return profile;
        };
        if (config.disk_spots.size() == 1) {
            scene["disk_spot"] = describe(config.disk_spots.front());
        } else {
            scene["disk_heating_model"] = "additive_excess_flux_v1";
            for (const auto& spot : config.disk_spots)
                scene["disk_spots"].push_back(describe(spot));
        }
        return scene.dump();
    }
    return evidence.str();
}

std::string SequenceFrameJson(const SessionConfig& config) {
    if (!config.frame_timing) return {};
    const auto count = config.point_starfield ? config.point_starfield_config.star_count : 0;
    // Use the actual projected camera and the same scene as the render log.
    nlohmann::json frame = {
        {"frame", config.frame_timing->index},
        {"fps", config.frame_timing->fps},
        {"distance", config.observer_distance},
        {"inclination_radians", config.observer_inclination},
        {"azimuth_radians", config.observer_azimuth},
        {"display_exposure", config.exposure},
        {"scene", nlohmann::json::parse(SessionSceneEvidenceJson(config, count))}};
    const auto record_disk = [&](nlohmann::json& target, const SessionCamera& sample) {
        if (config.enable_disk) target["disk_temperature_kelvin"] = sample.disk_temperature_scale;
        if (config.enable_volumetric_disk)
            target["atmosphere"] = {{"h_over_r", sample.volumetric_h_over_r},
                                    {"h_power", sample.volumetric_h_power},
                                    {"tau_midplane", sample.volumetric_tau_midplane},
                                    {"samples", config.volumetric_samples},
                                    {"turbulence", config.enable_turbulence}};
    };
    record_disk(frame, config);
    if (config.stream_orbit) frame["streamed_orbit"] = true;
    if (config.stream_groups) frame["streamed_orbit_groups"] = true;
    if (config.orbit_cache || config.stream_orbit) {
        frame["orbit_reference_azimuth_radians"] = 0.0;
        const auto reference = OrbitCache::ReferenceCamera(config, OrbitCache::Spherical(config));
        frame["orbit_reference_inclination_radians"] = reference.observer_inclination;
        if (config.camera_roll_degrees != 0)
            frame["orbit_reference_roll_degrees"] = reference.camera_roll_degrees;
    }
    const auto& timing = *config.frame_timing;
    if (timing.scene_frame) frame["scene_frame"] = *timing.scene_frame;
    if (timing.camera_frame) frame["camera_frame"] = *timing.camera_frame;
    if (timing.grade_frame) frame["grade_frame"] = *timing.grade_frame;
    if (timing.shot) {
        const auto& shot = *timing.shot;
        frame["shot"] = {{"name", shot.name},
                         {"first", shot.first},
                         {"frames", shot.frames},
                         {"frame", timing.index - shot.first}};
    }
    if (!timing.camera_samples.empty()) {
        auto& shutter = frame["shutter"];
        shutter = {{"angle", timing.shutter_angle},
                   {"samples", timing.SamplesPerBand()},
                   {"filter", "centered_box_midpoints"}};
        if (timing.bands > 1) {
            shutter["bands"] = timing.bands;
            shutter["readout_frames"] = timing.readout_frames;
            shutter["row_order"] = "top_to_bottom";
        }
        if (!timing.shutter_profile.empty()) {
            shutter["filter"] = "weighted_samples";
            for (const auto& sample : timing.shutter_profile)
                shutter["profile"].push_back({sample.phase, sample.weight});
        }
        for (std::size_t i = 0; i < timing.camera_samples.size(); ++i) {
            const auto& pose = timing.camera_samples[i];
            shutter["poses"].push_back({{"distance", pose.observer_distance},
                                        {"inclination_radians", pose.observer_inclination},
                                        {"azimuth_radians", pose.observer_azimuth},
                                        {"fov", pose.camera_fov},
                                        {"beta_forward", pose.camera_beta_forward},
                                        {"beta_up", pose.camera_beta_up},
                                        {"beta_right", pose.camera_beta_right},
                                        {"aperture", pose.camera_aperture},
                                        {"focus_distance", pose.camera_focus_distance},
                                        {"focal_length", pose.camera_focal_length}});
            if (timing.bands > 1) shutter["poses"].back()["band"] = i / timing.SamplesPerBand();
            if (timing.scene_frame)
                shutter["poses"].back()["scene_frame"] = timing.scene_samples.at(i);
            if (timing.camera_frame)
                shutter["poses"].back()["camera_frame"] = timing.camera_source_samples.at(i);
            RecordCameraControls(shutter["poses"].back(), pose);
            record_disk(shutter["poses"].back(), pose);
            if (config.HasDiskClock())
                shutter["poses"].back()["observer_time_m"] = pose.observer_time_m;
        }
    }
    return frame.dump();
}

std::string VulkanRenderEvidenceJson(const SessionConfig& config, const VulkanRenderStats& stats) {
    const char* precision = "invalid";
    switch (stats.precision) {
        case PrecisionRung::Fp32:
            precision = "fp32";
            break;
        case PrecisionRung::Fp32Comp:
            precision = "fp32-comp";
            break;
        case PrecisionRung::Fp64:
            precision = "fp64";
            break;
    }
    // Human progress is deliberately separate from this versioned wire record.
    // In particular, retained ray rows are neither pixels nor residency tiles.
    nlohmann::ordered_json evidence = {
        {"schema", "sirius-vulkan-render-v1"},
        {"route", stats.retained_intervals ? "retained" : "legacy"},
        // Texture skies are always filtered on the host. Only point stars are
        // still shaded by the direct kernel.
        {"source_owner", stats.retained_intervals || !config.point_starfield ? "host" : "device"},
        {"device_name", stats.device_name},
        {"device_index", stats.device_index},
        {"metric", stats.metric_name},
        {"width", config.width},
        {"height", config.height},
        {"precision", precision},
        {"budget_bytes", stats.tile_plan.budget_bytes},
        {"usable_bytes", stats.tile_plan.usable_bytes},
        {"allocated_bytes", stats.explicit_buffer_allocation_bytes},
        {"work_items", stats.tiles_rendered},
        {"work_tile_edge", stats.work_tile_edge},
        {"ray_capacity", stats.continuation_capacity},
        {"maximum_dispatch_rays", stats.maximum_dispatch_rays},
        {"dispatches", stats.band_dispatches},
        {"retained_stage_dispatches", stats.retained_stage_dispatches},
        {"camera_batches", stats.camera_batches},
        {"accepted_intervals", stats.accepted_intervals},
        {"wall_seconds", stats.seconds},
        {"dispatch_seconds", stats.dispatch_seconds},
        {"maximum_dispatch_ms", stats.maximum_dispatch_ms},
        {"target_overshoots", stats.dispatch_target_overshoots},
        {"batch_subdivisions", stats.dispatch_subdivisions},
        {"safety_fallbacks", stats.dispatch_fallbacks},
        {"initialization_dispatches", stats.initialization_dispatches},
        {"initialization_seconds", stats.initialization_seconds},
        {"initialization_submit_wait_ms", stats.initialization_submit_wait_ms}};
    if (stats.failed_samples > 0) {
        evidence["failed_samples"] = stats.failed_samples;
        evidence["magenta_pixels"] = stats.lost_pixels;
    }
    if (stats.retained_intervals) {
        nlohmann::ordered_json stage_rows = nlohmann::ordered_json::array();
        for (std::size_t i = 0; i < stats.retained_stages.size(); ++i) {
            const auto& stage = stats.retained_stages[i];
            stage_rows.push_back(
                {{"stage", backend::RetainedCompute::StageName(
                               static_cast<backend::RetainedCompute::KernelStage>(i))},
                 {"submissions", stage.submissions},
                 {"command_row_counts", stage.command_row_counts},
                 {"completion_flag_counts", stage.completion_flag_counts}});
        }
        evidence["retained_stage_rows"] = {
            {"scope",
             "successful kernel commands indexed by active prefix, including shared commands "
             "and inactive placeholders; preparation excluded; raw completion flags zero/one/other "
             "from successful readbacks; one does not establish host validity or admission; "
             "later read/decode failure does not erase earlier observations"},
            {"stages", std::move(stage_rows)}};
        nlohmann::ordered_json preparation_stages = nlohmann::ordered_json::array();
        for (std::size_t i = 0; i < stats.retained_preparation.stages.size(); ++i) {
            const auto& stage = stats.retained_preparation.stages[i];
            preparation_stages.push_back(
                {{"stage", backend::RetainedCompute::StageName(
                               static_cast<backend::RetainedCompute::KernelStage>(i))},
                 {"attempts", stage.attempts},
                 {"dispatch_attempts", stage.dispatch_attempts},
                 {"completed_dispatches", stage.completed_dispatches},
                 {"completed", stage.completed},
                 {"header_restored", stage.header_restored},
                 {"pipeline_setup_ms", stage.timing.pipeline_setup_ms},
                 {"command_setup_ms", stage.timing.command_setup_ms},
                 {"submit_wait_ms", stage.timing.submit_wait_ms},
                 {"cleanup_ms", stage.timing.cleanup_ms},
                 {"dispatch_total_ms", stage.timing.total_ms},
                 {"pipeline_created", stage.timing.pipeline_created},
                 {"write_buffer_calls", stage.write_buffer_calls},
                 {"write_buffer_ms", stage.write_buffer_ms},
                 {"write_buffer_bytes", stage.write_buffer_bytes}});
        }
        evidence["retained_preparation"] = {
            {"scope",
             "explicit software initialization before workers; zero active rays; "
             "transfers and dispatch phases are nested in preparation wall time; "
             "excluded from governed work and feedback; included in render wall time"},
            {"wall_ms", stats.retained_preparation.wall_ms},
            {"stages", std::move(preparation_stages)}};
        const auto& timing = stats.retained_timing;
        evidence["queue_submissions"] = stats.queue_submissions;
        const auto shared_timing = [](const auto& paired) -> nlohmann::ordered_json {
            return {{"scope",
                     "one submit/wait per independent pair; included once in total "
                     "timing; retained_stage_dispatches count both kernel commands"},
                    {"submissions", paired.submissions},
                    {"submit_wait_ms", paired.submit_wait_ms},
                    {"maximum_submit_wait_ms", paired.maximum_submit_wait_ms},
                    {"pipeline_setup_ms", paired.pipeline_setup_ms},
                    {"command_setup_ms", paired.command_setup_ms},
                    {"cleanup_ms", paired.cleanup_ms},
                    {"dispatch_total_ms", paired.dispatch_total_ms},
                    {"pipeline_creations", paired.pipeline_creations},
                    {"target_overshoots", paired.target_overshoots}};
        };
        evidence["shared_endpoint_dense"] = shared_timing(stats.endpoint_dense_timing);
        evidence["shared_dopri_endpoint"] = shared_timing(stats.dopri_endpoint_timing);
        evidence["retained_timing"] = {
            {"scope",
             "host steady-clock wall observations; worker acceleration sums overlap "
             "dispatcher work and other workers; dispatch phases are nested in Execute"},
            {"projection_capacity", timing.projection_capacity},
            {"batches", timing.batches},
            {"full_batches", timing.full_batches},
            {"interval_rows", timing.interval_rows},
            {"camera_rows", timing.camera_rows},
            {"sample_batches", timing.sample_batches},
            {"sample_rows", timing.sample_rows},
            {"batch_row_counts", timing.batch_row_counts},
            {"first_request_wait_scope",
             "empty-queue predicate waits including lock reacquisition; completed waits end in "
             "a request before coalescing, excluding stop-only wakes; the separate current wait "
             "can include startup/session-tail idle and is not CPU/GPU starvation attribution"},
            {"first_request_waits", timing.first_request_waits},
            {"first_request_wait_ms", timing.first_request_wait_ms},
            {"maximum_first_request_wait_ms", timing.maximum_first_request_wait_ms},
            {"awaiting_first_request", timing.awaiting_first_request},
            {"current_first_request_wait_ms", timing.current_first_request_wait_ms},
            {"coalescing_timeouts", timing.coalescing_timeouts},
            {"coalescing_underfilled", timing.coalescing_underfilled},
            {"coalescing_stopped", timing.coalescing_stopped},
            {"coalescing_traces_ready", timing.coalescing_traces_ready},
            {"coalescing_wait_ms", timing.coalescing_wait_ms},
            {"maximum_coalescing_wait_ms", timing.maximum_coalescing_wait_ms},
            {"execute_ms", timing.execute_ms},
            {"acceleration_calls", timing.acceleration_calls},
            {"acceleration_ms", timing.acceleration_ms},
            {"pipeline_setup_ms", timing.pipeline_setup_ms},
            {"command_setup_ms", timing.command_setup_ms},
            {"submit_wait_ms", timing.submit_wait_ms},
            {"cleanup_ms", timing.cleanup_ms},
            {"dispatch_total_ms", timing.dispatch_total_ms},
            {"write_buffer_ms", timing.write_buffer_ms},
            {"read_buffer_ms", timing.read_buffer_ms},
            {"write_buffer_bytes", timing.write_buffer_bytes},
            {"read_buffer_bytes", timing.read_buffer_bytes},
            {"pipeline_creations", timing.pipeline_creations}};
    }
    if (config.stream_orbit) {
        evidence["streamed_orbit"] = {
            {"reference_azimuth_radians", 0.0},
            {"reference_inclination_radians",
             OrbitCache::ReferenceCamera(config, OrbitCache::Spherical(config))
                 .observer_inclination},
            {"event_bytes_per_worker", OrbitCache::RequiredBytes(1, 1, config.samples_per_pixel)}};
    }
    if (config.orbit_cache)
        evidence["orbit_cache"] = {
            {"reference_azimuth_radians", 0.0},
            {"reference_inclination_radians",
             OrbitCache::ReferenceCamera(config, OrbitCache::Spherical(config))
                 .observer_inclination},
            {"observer_azimuth_radians", config.observer_azimuth},
            {"reused", stats.camera_batches == 0}};
    return evidence.dump();
}

}  // namespace sirius::render
