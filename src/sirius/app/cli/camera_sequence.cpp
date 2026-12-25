#include "sirius/app/cli/camera_sequence.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace sirius::app {
namespace {

using Json = nlohmann::json;
using Setter = void (*)(SiriusConfig&, double);

template <auto Member>
void SetObserver(SiriusConfig& config, double value) {
    using Field = decltype(ObserverConfig{}.*Member);
    config.observer.*Member = static_cast<std::remove_reference_t<Field>>(value);
}

template <auto Member>
void SetFilm(SiriusConfig& config, double value) {
    config.film.enabled = true;
    config.film.*Member = static_cast<float>(value);
}

const std::map<std::string, Setter> kCameraChannels = {
    {"distance", SetObserver<&ObserverConfig::distance>},
    {"inclination", SetObserver<&ObserverConfig::inclination>},
    {"azimuth", SetObserver<&ObserverConfig::azimuth>},
    {"fov", SetObserver<&ObserverConfig::fov>},
    {"cameraBetaForward", SetObserver<&ObserverConfig::camera_beta_forward>},
    {"cameraBetaUp", SetObserver<&ObserverConfig::camera_beta_up>},
    {"cameraRoll", SetObserver<&ObserverConfig::camera_roll>},
    {"cameraBetaRight", SetObserver<&ObserverConfig::camera_beta_right>},
    {"focusDistance", SetObserver<&ObserverConfig::focus_distance>},
    {"focalLength", SetObserver<&ObserverConfig::focal_length>},
    {"aperture", SetObserver<&ObserverConfig::aperture>},
};

const std::map<std::string, Setter> kSceneChannels = {
    {"diskTemperature",
     [](SiriusConfig& c, double v) { c.metric.disk_temperature = static_cast<float>(v); }},
    {"hOverR", [](SiriusConfig& c, double v) { c.volumetric.h_over_r = static_cast<float>(v); }},
    {"hPower", [](SiriusConfig& c, double v) { c.volumetric.h_power = static_cast<float>(v); }},
    {"tauMidplane",
     [](SiriusConfig& c, double v) { c.volumetric.tau_midplane = static_cast<float>(v); }},
    {"skyGain", [](SiriusConfig& c, double v) { c.observer.sky.gain = v; }},
    {"oppositeSkyGain", [](SiriusConfig& c, double v) { c.observer.opposite_sky.gain = v; }},
    {"skyYaw", [](SiriusConfig& c, double v) { c.observer.sky.yaw = v; }},
    {"skyPitch", [](SiriusConfig& c, double v) { c.observer.sky.pitch = v; }},
    {"skyRoll", [](SiriusConfig& c, double v) { c.observer.sky.roll = v; }},
    {"oppositeSkyYaw", [](SiriusConfig& c, double v) { c.observer.opposite_sky.yaw = v; }},
    {"oppositeSkyPitch", [](SiriusConfig& c, double v) { c.observer.opposite_sky.pitch = v; }},
    {"oppositeSkyRoll", [](SiriusConfig& c, double v) { c.observer.opposite_sky.roll = v; }},
};

const std::map<std::string, Setter> kGradeChannels = {
    {"grain", SetFilm<&FilmFinishConfig::grain_intensity>},
    {"halation", SetFilm<&FilmFinishConfig::halation_strength>},
    {"vignette", SetFilm<&FilmFinishConfig::vignette_strength>},
    {"contrast", [](SiriusConfig& c, double v) { c.postprocess.contrast = static_cast<float>(v); }},
    {"saturation",
     [](SiriusConfig& c, double v) { c.postprocess.saturation = static_cast<float>(v); }},
    {"bloom",
     [](SiriusConfig& c, double v) {
         c.postprocess.enable_bloom = true;
         c.postprocess.bloom_intensity = static_cast<float>(v);
     }},
    {"bloomThreshold",
     [](SiriusConfig& c, double v) {
         c.postprocess.enable_bloom = true;
         c.postprocess.bloom_threshold = static_cast<float>(v);
     }},
    {"exposure", [](SiriusConfig& config,
                    double value) { config.postprocess.exposure = static_cast<float>(value); }},
};

bool TrackValue(const Json& value) {
    return value.is_number() && std::abs(value.get<double>()) <= std::numeric_limits<float>::max();
}

int Index(const Json& value) {
    if (!value.is_number_unsigned() || value > 100000000)
        throw std::invalid_argument("expected an integer in [0, 100000000]");
    return value.get<int>();
}

std::vector<core::EmissionCurve::Key> ParseEmissionKeys(const Json& keys,
                                                        const std::string& field) {
    using Curve = core::EmissionCurve;
    if (!keys.is_array() || keys.empty())
        throw std::invalid_argument(field + " requires emission-time keys");
    std::vector<Curve::Key> result;
    for (const auto& key : keys) {
        if (!key.is_array() || (key.size() != 2 && key.size() != 3) || !key[0].is_number() ||
            !key[1].is_number())
            throw std::invalid_argument(field + " expects [timeM, value, optional curve]");
        Curve::Key parsed{key[0].get<double>(), key[1].get<double>()};
        if (key.size() == 3) {
            if (key[2] == "smooth")
                parsed.outgoing = Curve::Curve::Smooth;
            else if (key[2] == "hold")
                parsed.outgoing = Curve::Curve::Hold;
            else if (key[2] != "linear")
                throw std::invalid_argument(field + " expects linear, smooth or hold");
        }
        result.push_back(parsed);
    }
    return result;
}

core::DiskEmission ParseDiskEmission(const Json& value, double outer_m) {
    if (!value.is_object() || value.size() != 2 || !value.contains("timePerFrameM") ||
        !value.at("timePerFrameM").is_number() || !value.contains("rings") ||
        !value.at("rings").is_array())
        throw std::invalid_argument("diskEmission requires timePerFrameM and rings");
    core::DiskEmission emission{value.at("timePerFrameM").get<double>(), {}};
    for (const auto& ring : value.at("rings")) {
        if (!ring.is_object() || ring.size() != 2 || !ring.contains("radiusM") ||
            !ring.at("radiusM").is_number() || !ring.contains("temperatureRatioM"))
            throw std::invalid_argument("diskEmission ring requires radiusM and temperatureRatioM");
        emission.rings.push_back(
            {ring.at("radiusM").get<double>(),
             ParseEmissionKeys(ring.at("temperatureRatioM"), "diskEmission.temperatureRatioM")});
    }
    if (!emission.Valid(outer_m))
        throw std::invalid_argument(
            "diskEmission requires a positive clock, increasing positive radii within the disk, "
            "increasing times and nonnegative ratios");
    return emission;
}

core::OrbitingSpot ParseSpot(const Json& value, double outer_m) {
    using Spot = core::OrbitingSpot;
    if (!value.is_object() || value.size() != 6u + value.contains("rotation") +
                                                  value.contains("epochM") +
                                                  value.contains("envelopeM"))
        throw std::invalid_argument("unexpected or missing diskSpot fields");
    const auto number = [&](const char* name) {
        if (!value.contains(name) || !value.at(name).is_number())
            throw std::invalid_argument(std::string("expected numeric diskSpot.") + name);
        return value.at(name).get<double>();
    };
    constexpr double radians = std::numbers::pi / 180;
    Spot spot{number("radiusM"),
              number("radialSigmaM"),
              number("angularSigmaDegrees") * radians,
              number("initialAzimuthDegrees") * radians,
              number("temperatureRatio"),
              number("timePerFrameM")};
    if (value.contains("epochM")) spot.epoch_m = number("epochM");
    if (value.contains("rotation")) {
        const auto& rotation = value.at("rotation");
        if (rotation == "keplerian")
            spot.rotation = Spot::Rotation::Keplerian;
        else if (rotation != "rigid")
            throw std::invalid_argument("diskSpot.rotation must be rigid or keplerian");
    }
    if (value.contains("envelopeM"))
        spot.envelope = ParseEmissionKeys(value.at("envelopeM"), "diskSpot.envelopeM");
    if (spot.radius_m >= outer_m)
        throw std::invalid_argument("diskSpot radiusM must be below the disk outer edge");
    if (!spot.ValidShape(outer_m)) throw std::invalid_argument("invalid diskSpot");
    return spot;
}

CameraSequence::Shutter ParseShutter(const Json& value) {
    const bool scan = value.contains("readoutFrames");
    if (!value.is_object() || value.size() != (scan ? 4u : 2u) || !value.contains("angle") ||
        scan != value.contains("bands") || !value.at("angle").is_number() ||
        !(value.contains("samples") || value.contains("profile")))
        throw std::invalid_argument("shutter requires angle and either samples or profile");
    CameraSequence::Shutter shutter;
    shutter.angle = value.at("angle").get<double>();
    if (scan) {
        if (!value.at("readoutFrames").is_number())
            throw std::invalid_argument("readoutFrames must be numeric");
        shutter.readout_frames = value.at("readoutFrames").get<double>();
        shutter.bands = Index(value.at("bands"));
        if (!(std::abs(shutter.readout_frames) > 0 && std::abs(shutter.readout_frames) <= 1) ||
            shutter.bands < 2 || shutter.bands > 4096)
            throw std::invalid_argument(
                "expected 2..4096 bands and signed readoutFrames with magnitude in (0,1]");
    }
    if (value.contains("profile")) {
        const auto& entries = value.at("profile");
        if (!entries.is_array() || entries.size() < 2 || entries.size() > 4096)
            throw std::invalid_argument("shutter profile requires 2..4096 samples");
        auto profile = std::make_shared<std::vector<core::ShutterSample>>();
        profile->reserve(entries.size());
        for (const auto& entry : entries) {
            if (!entry.is_array() || entry.size() != 2 || !entry[0].is_number() ||
                !entry[1].is_number())
                throw std::invalid_argument("shutter profile expects [phase, weight] pairs");
            profile->push_back({entry[0].get<double>(), entry[1].get<double>()});
        }
        if (!core::ValidShutterProfile(*profile))
            throw std::invalid_argument(
                "shutter phases must increase inside (0,1) and weights must be positive and in the "
                "normal float range");
        shutter.samples = static_cast<int>(profile->size());
        shutter.profile = std::move(profile);
    } else {
        shutter.samples = Index(value.at("samples"));
    }
    if (scan && shutter.angle == 0 && shutter.samples == 1) return shutter;
    if (shutter.samples < 2 || shutter.samples > 4096 / shutter.bands ||
        !(shutter.angle > 0 && shutter.angle <= 360))
        throw std::invalid_argument(
            "expected at least two shutter samples, at most 4096 poses and angle in (0, 360]");
    return shutter;
}

}  // namespace

CameraSequence::Lighting CameraSequence::ParseLighting(const Json& entry, const Lighting* defaults,
                                                       double outer_m) {
    Lighting result = defaults ? *defaults : Lighting{};
    const bool single = entry.contains("diskSpot");
    if (single && entry.contains("diskSpots"))
        throw std::invalid_argument("choose diskSpot or diskSpots");
    if (single || entry.contains("diskSpots")) {
        const auto& source = entry.at(single ? "diskSpot" : "diskSpots");
        if (defaults && source.is_null()) {
            result.spots = 0;
        } else {
            result.spots = spots_.size();
            auto& group = spots_.emplace_back();
            const auto add = [&](const Json& profile) {
                auto spot = ParseSpot(profile, outer_m);
                if (!group.profiles.empty() &&
                    spot.time_per_frame_m != group.profiles.front().time_per_frame_m)
                    throw std::invalid_argument("all profiles must share timePerFrameM");
                group.max_radius = std::max(group.max_radius, spot.radius_m);
                group.profiles.push_back(std::move(spot));
            };
            if (single) {
                add(source);
            } else {
                if (!source.is_array() || source.empty())
                    throw std::invalid_argument("diskSpots requires a nonempty array of profiles");
                for (const auto& profile : source) {
                    try {
                        add(profile);
                    } catch (const std::exception& error) {
                        throw std::invalid_argument("diskSpots[" +
                                                    std::to_string(group.profiles.size()) +
                                                    "]: " + error.what());
                    }
                }
            }
        }
    }
    if (entry.contains("diskEmission")) {
        const auto& source = entry.at("diskEmission");
        if (defaults && source.is_null()) {
            result.rings = 0;
        } else {
            result.rings = emissions_.size();
            emissions_.emplace_back(ParseDiskEmission(source, outer_m));
        }
    }
    const auto& spots = spots_[result.spots];
    const auto& rings = emissions_[result.rings];
    if (spots.max_radius >= outer_m || (rings && rings->rings.back().radius_m > outer_m))
        throw std::invalid_argument("disk heating exceeds the shot's disk outer edge");
    result.step = rings ? rings->time_per_frame_m : 0;
    if (!spots.profiles.empty()) {
        const double step = spots.profiles.front().time_per_frame_m;
        if (rings && step != result.step)
            throw std::invalid_argument("diskEmission and spots must share timePerFrameM");
        result.step = step;
    }
    return result;
}

std::expected<CameraSequence, std::string> CameraSequence::Read(std::istream& input,
                                                                double outer_m) {
    try {
        if (!core::ValidDiskOuterM(outer_m))
            return std::unexpected("disk outer radius must be greater than 11 M and below 200 M");
        // Reject ambiguous programs before the JSON library collapses duplicate keys.
        std::vector<std::set<std::string>> names;
        auto root = Json::parse(input, [&](int, Json::parse_event_t event, Json& item) {
            if (event == Json::parse_event_t::object_start) names.emplace_back();
            if (event == Json::parse_event_t::object_end) names.pop_back();
            if (event == Json::parse_event_t::key &&
                !names.back().insert(item.get<std::string>()).second)
                throw std::invalid_argument("duplicate sequence field " + item.dump());
            return true;
        });
        if (!root.is_object() || !root.contains("fps") || !root.at("fps").is_number() ||
            !(root.at("fps").get<double>() > 0))
            return std::unexpected("fps must be positive");
        const bool timeline = root.contains("shots");
        const auto fields = (timeline ? 2u : 3u) + root.contains("shutter") +
                            root.contains("diskSpot") + root.contains("diskSpots") +
                            root.contains("diskEmission");
        if (root.size() != fields ||
            (!timeline && (!root.contains("frames") || !root.contains("tracks"))))
            return std::unexpected(
                "expected fps, optional shutter, diskEmission and diskSpot or diskSpots, and "
                "either shots or "
                "frames and tracks");

        CameraSequence sequence;
        // Validate inherited profiles against each effective shot extent below.
        const auto lighting = sequence.ParseLighting(
            root, nullptr, timeline ? std::nextafter(core::kDiskEscapeFloorM, 0.f) : outer_m);
        sequence.fps_ = root.at("fps").get<double>();
        const auto shutter =
            root.contains("shutter") ? ParseShutter(root.at("shutter")) : Shutter{};
        std::set<std::string> names_seen;
        const auto append = [&](const Json& entry) {
            Shot shot;
            shot.lighting = lighting;
            shot.info.first = sequence.frames_;
            shot.info.shutter = shutter;
            if (timeline) {
                if (!entry.is_object() || !entry.contains("name") ||
                    !entry.at("name").is_string() || !entry.contains("frames") ||
                    !entry.contains("tracks") ||
                    entry.size() != 3u + entry.contains("shutter") + entry.contains("lensModel") +
                                        entry.contains("mass") + entry.contains("spin") +
                                        entry.contains("diskOuterM") + entry.contains("diskSpot") +
                                        entry.contains("diskSpots") +
                                        entry.contains("diskEmission"))
                    throw std::invalid_argument(
                        "expected name, frames, tracks and optional mass, spin, diskOuterM, "
                        "lensModel, shutter, diskSpot or diskSpots, and diskEmission");
                shot.info.name = entry.at("name").get<std::string>();
                if (shot.info.name.empty() || !names_seen.insert(shot.info.name).second)
                    throw std::invalid_argument("shot names must be nonempty and unique");
                if (entry.contains("mass")) {
                    const auto& value = entry.at("mass");
                    if (!TrackValue(value) || value.get<double>() < MetricConfig::kMinMass ||
                        value.get<double>() > MetricConfig::kMaxMass)
                        throw std::invalid_argument("shot mass must be between 0.1 and 100");
                    shot.mass = value.get<double>();
                }
                if (entry.contains("spin")) {
                    const auto& value = entry.at("spin");
                    // Negative spin is a retrograde disk; frame validation
                    // limits it to Kerr.
                    if (!TrackValue(value) ||
                        std::abs(value.get<double>()) > MetricConfig::kMaxSpin)
                        throw std::invalid_argument("shot spin must be between -0.998 and 0.998");
                    shot.spin = value.get<double>();
                }
                if (entry.contains("diskOuterM")) {
                    const auto& radius = entry.at("diskOuterM");
                    if (!TrackValue(radius) || !core::ValidDiskOuterM(radius.get<float>()))
                        throw std::invalid_argument(
                            "shot diskOuterM must be greater than 11 and below 200");
                    shot.disk_outer_m = radius.get<float>();
                }
                shot.lighting = sequence.ParseLighting(
                    entry, &lighting, shot.disk_outer_m ? *shot.disk_outer_m : outer_m);
                if (entry.contains("lensModel")) {
                    shot.lens = entry.at("lensModel").get<std::string>();
                    if (!core::ParseLensType(shot.lens))
                        throw std::invalid_argument("unknown lensModel");
                }
                if (entry.contains("shutter")) {
                    const auto& local = entry.at("shutter");
                    shot.info.shutter = local.is_null() ? Shutter{} : ParseShutter(local);
                }
            }
            shot.info.frames = Index(entry.at("frames"));
            if (shot.info.frames == 0 || shot.info.frames > 100000000 - sequence.frames_)
                throw std::invalid_argument(
                    "shot duration must be positive and timeline at most 100000000 frames");
            sequence.timed_ |= shot.lighting.step > 0;
            sequence.steady_ |= shot.lighting.step == 0;
            sequence.ParseTracks(shot, entry.at("tracks"));
            sequence.frames_ += shot.info.frames;
            if (!shot.disk_frame && !shot.scene_frame && shot.lighting.step > 0 &&
                !std::isfinite(sequence.frames_ * shot.lighting.step))
                throw std::invalid_argument("disk time exceeds the represented range");
            sequence.shots_.push_back(std::move(shot));
        };
        if (timeline) {
            const auto& shots = root.at("shots");
            if (!shots.is_array() || shots.empty())
                return std::unexpected("expected a nonempty shots array");
            for (const auto& entry : shots) {
                try {
                    append(entry);
                } catch (const std::exception& error) {
                    return std::unexpected("shot " + std::to_string(sequence.shots_.size()) + ": " +
                                           error.what());
                }
            }
        } else {
            append(root);
        }
        return sequence;
    } catch (const std::exception& error) {
        return std::unexpected(error.what());
    }
}

void CameraSequence::ParseTracks(Shot& shot, const Json& tracks) {
    if (!tracks.is_object() || tracks.empty())
        throw std::invalid_argument("expected camera tracks");
    for (const auto& [name, keys] : tracks.items()) {
        temperature_ |= name == "diskTemperature";
        atmosphere_ |= name == "hOverR" || name == "hPower" || name == "tauMidplane";
        const bool camera = kCameraChannels.contains(name);
        const bool grade = kGradeChannels.contains(name);
        const auto& channels = camera ? kCameraChannels : grade ? kGradeChannels : kSceneChannels;
        auto channel = channels.find(name);
        const bool angle = name == "shutterAngle", count = name == "shutterSamples";
        const bool spatial = name == "samplesPerPixel";
        const bool readout = name == "readoutFrames", bands = name == "shutterBands";
        if ((readout || bands) && shot.info.shutter.bands == 1)
            throw std::invalid_argument(name + " requires a rolling shutter");
        if ((angle || count) && shot.info.shutter.samples == 1)
            throw std::invalid_argument(name + " requires a shutter");
        if (count && shot.info.shutter.profile)
            throw std::invalid_argument("shutterSamples cannot resize a weighted shutter profile");
        const bool clock = name == "sceneFrame" || name == "cameraFrame" || name == "gradeFrame";
        const bool playback = angle || count || spatial || clock || readout || bands;
        if (!playback && name != "diskFrame" && channel == channels.end())
            throw std::invalid_argument("unknown track " + name);
        if (!keys.is_array() || keys.empty())
            throw std::invalid_argument(name + " requires at least one key");
        // Source curves may describe a longer take than the edited shot.
        const bool retimed = tracks.contains("sceneFrame") ||
                             (camera && tracks.contains("cameraFrame")) ||
                             (grade && tracks.contains("gradeFrame"));
        const int limit = playback || !retimed ? shot.info.frames : 100000000;
        Keyframes track;
        for (const auto& key : keys) {
            if (!key.is_array() || (key.size() != 2 && key.size() != 3) || !TrackValue(key[1]))
                throw std::invalid_argument(name + " expects [frame, value, optional curve]");
            const int frame = Index(key[0]);
            if (frame >= limit || (!track.keys.empty() && frame <= track.keys.back().frame))
                throw std::invalid_argument(name + " key indices must increase within the shot");
            Key parsed{frame, key[1].get<double>()};
            if (count || spatial || bands) {
                const int minimum = spatial ? 1 : 2;
                constexpr int maximum = 4096;
                if (!key[1].is_number_unsigned() || parsed.value < minimum ||
                    parsed.value > maximum || (key.size() == 3 && key[2] != "hold"))
                    throw std::invalid_argument(
                        name + " expects integer counts in [" + std::to_string(minimum) + "," +
                        std::to_string(maximum) + "] and hold interpolation");
                parsed.outgoing = Curve::Hold;
            } else if (key.size() == 3) {
                const auto& curve = key[2];
                if (curve == "smooth")
                    parsed.outgoing = Curve::Smooth;
                else if (curve == "monotone")
                    parsed.outgoing = Curve::Monotone;
                else if (curve == "hold")
                    parsed.outgoing = Curve::Hold;
                else if (curve.is_array() && curve.size() == 3 && curve[0] == "bezier" &&
                         TrackValue(curve[1]) && TrackValue(curve[2])) {
                    parsed.outgoing = Curve::Bezier;
                    parsed.control1 = curve[1].get<double>();
                    parsed.control2 = curve[2].get<double>();
                } else if (curve != "linear")
                    throw std::invalid_argument(name + " has unknown or malformed curve");
            }
            track.keys.push_back(parsed);
        }
        if (track.keys.back().outgoing == Curve::Bezier)
            throw std::invalid_argument(name + " bezier segment needs an end key");
        track.CompileMonotone();
        if (clock) {
            for (const auto& key : track.keys) {
                for (double value : {key.value, key.control1, key.control2}) {
                    if (!core::ValidSceneFrame(value))
                        throw std::invalid_argument(name +
                                                    " keys and controls must be in [0,99999999]");
                    if (name == "sceneFrame" && !tracks.contains("diskFrame") &&
                        shot.lighting.step > 0 &&
                        !std::isfinite((shot.info.first + value) * shot.lighting.step))
                        throw std::invalid_argument(
                            "sceneFrame exceeds the represented disk time range");
                }
            }
            auto& mapping = name == "cameraFrame"  ? shot.camera_frame
                            : name == "gradeFrame" ? shot.grade_frame
                                                   : shot.scene_frame;
            mapping = std::move(track);
        } else if (angle) {
            // Keep the entire curve in range, including unrendered portions of a shot.
            for (const auto& key : track.keys)
                for (double value : {key.value, key.control1, key.control2})
                    if (!(value >= 0 && value <= 360))
                        throw std::invalid_argument(
                            "shutterAngle keys and controls must be in [0,360]");
            shot.shutter_angle = std::move(track);
        } else if (readout) {
            for (const auto& key : track.keys)
                for (double value : {key.value, key.control1, key.control2})
                    if (!(std::abs(value) <= 1))
                        throw std::invalid_argument(
                            "readoutFrames keys and controls must be in [-1,1]");
            shot.readout_frames = std::move(track);
        } else if (bands) {
            shot.shutter_bands = std::move(track);
        } else if (count) {
            shot.shutter_samples = std::move(track);
        } else if (spatial) {
            shot.spatial_samples = std::move(track);
        } else if (name == "diskFrame") {
            if (shot.lighting.step == 0)
                throw std::invalid_argument(
                    "diskFrame requires diskEmission, diskSpot or diskSpots");
            // All supported curves stay within the convex hull of their keys and controls.
            const double step = shot.lighting.step;
            for (const auto& key : track.keys)
                for (double value : {key.value, key.control1, key.control2})
                    if (!std::isfinite(value * step))
                        throw std::invalid_argument("diskFrame exceeds the represented time range");
            shot.disk_frame = std::move(track);
        } else {
            auto& group = camera ? shot.camera_tracks : grade ? shot.grade_tracks : shot.tracks;
            group.push_back({channel->second, std::move(track)});
        }
    }
    // Both counts are held. Check their joint budget only at change points,
    // including when one track starts later and extends its first key back.
    const auto& shutter = shot.info.shutter;
    const auto validate = [&](int frame) {
        const double bands =
            shot.shutter_bands ? shot.shutter_bands->Evaluate(frame) : shutter.bands;
        const double samples =
            shot.shutter_samples ? shot.shutter_samples->Evaluate(frame) : shutter.samples;
        if (bands * samples > 4096)
            throw std::invalid_argument("shutterBands times shutterSamples exceeds 4096 poses");
    };
    for (const auto* track : {&shot.shutter_bands, &shot.shutter_samples})
        if (*track)
            for (const auto& key : (*track)->keys) validate(key.frame);
}

const CameraSequence::ShotInfo* CameraSequence::NamedShot(const std::string& name) const {
    if (name.empty()) return nullptr;
    for (const auto& shot : shots_) {
        if (shot.info.name == name) return &shot.info;
    }
    return nullptr;
}

double CameraSequence::SceneFrame(int frame, int sample) const {
    const auto& shot = FindShot(frame);
    const int local = frame - shot.info.first;
    return shot.SceneFrame(local + (sample < 0 ? 0 : shot.ShutterAt(local).Offset(sample)));
}

double CameraSequence::ObserverTime(int frame, int sample) const {
    const auto& shot = FindShot(frame);
    if (shot.lighting.step == 0) return 0;
    const double offset = sample < 0 ? 0 : shot.ShutterAt(frame - shot.info.first).Offset(sample);
    const double scene = shot.SceneFrame((frame - shot.info.first) + offset);
    return DiskTime(shot, frame, offset, scene);
}

double CameraSequence::DiskTime(const Shot& shot, int frame, double offset, double scene) const {
    // Preserve the original global clock arithmetic for unedited shots.
    const double source = shot.disk_frame    ? shot.disk_frame->Evaluate(scene)
                          : shot.scene_frame ? shot.info.first + scene
                                             : frame + offset;
    return source * shot.lighting.step;
}

double CameraSequence::Shutter::Offset(int sample) const {
    const int local = sample % samples;
    const double phase = profile ? (*profile)[local].phase : (local + 0.5) / samples;
    const double centre = ((sample / samples + .5) / bands - .5) * readout_frames;
    return centre + (phase - 0.5) * (angle / 360.0);
}

const CameraSequence::Shot& CameraSequence::FindShot(double frame) const {
    // A cut lies halfway between the last outgoing and first incoming centre.
    const auto after = std::upper_bound(
        shots_.begin(), shots_.end(), frame,
        [](double time, const Shot& shot) { return time < shot.info.first - 0.5; });
    return after == shots_.begin() ? shots_.front() : *std::prev(after);
}

CameraSequence::Shutter CameraSequence::Shot::ShutterAt(int local_frame) const {
    // All phases use the frame centre to resolve the same exposure interval.
    const double angle = shutter_angle ? shutter_angle->Evaluate(local_frame) : info.shutter.angle;
    const double readout =
        readout_frames ? readout_frames->Evaluate(local_frame) : info.shutter.readout_frames;
    const int bands = readout == 0    ? 1
                      : shutter_bands ? static_cast<int>(shutter_bands->Evaluate(local_frame))
                                      : info.shutter.bands;
    if (angle == 0) return {1, 0, {}, bands, readout};
    const int samples = shutter_samples ? static_cast<int>(shutter_samples->Evaluate(local_frame))
                                        : info.shutter.samples;
    return {samples, angle, info.shutter.profile, bands, readout};
}

CameraSequence::ShotInfo CameraSequence::ShotAt(int frame) const {
    const auto& shot = FindShot(frame);
    auto info = shot.info;
    info.shutter = shot.ShutterAt(frame - info.first);
    if (shot.scene_frame) info.scene_frame = shot.SceneFrame(frame - info.first);
    if (shot.camera_frame) info.camera_frame = shot.camera_frame->Evaluate(frame - info.first);
    if (shot.grade_frame) info.grade_frame = shot.grade_frame->Evaluate(frame - info.first);
    return info;
}

// Compile each run once. Adjacent segments share a derivative in units per
// frame, even when the time spans differ. Stop at run boundaries and extrema.
void CameraSequence::Keyframes::CompileMonotone() {
    if (keys.back().outgoing == Curve::Monotone)
        throw std::invalid_argument("monotone segment needs an end key");
    double incoming = 0;
    for (size_t i = 0; i + 1 < keys.size(); ++i) {
        auto& left = keys[i];
        if (left.outgoing != Curve::Monotone) continue;
        const auto& right = keys[i + 1];
        const double h = right.frame - left.frame;
        double outgoing = 0;
        if (right.outgoing == Curve::Monotone) {
            const auto& next = keys[i + 2];
            const double k = next.frame - right.frame;
            const double a = (right.value - left.value) / h;
            const double b = (next.value - right.value) / k;
            if ((a > 0 && b > 0) || (a < 0 && b < 0)) {
                // PCHIP weighted harmonic mean, scaled to avoid reciprocals
                // of tiny secants and products of two small slopes.
                const double u = h + 2 * k, v = 2 * h + k;
                outgoing = std::abs(a) <= std::abs(b) ? (u + v) * a / (u + v * (a / b))
                                                      : (u + v) * b / (v + u * (b / a));
            }
        }
        const auto [lo, hi] = std::minmax(left.value, right.value);
        left.control1 = std::clamp(left.value + incoming * h / 3, lo, hi);
        left.control2 = std::clamp(right.value - outgoing * h / 3, lo, hi);
        left.outgoing = Curve::Bezier;
        incoming = outgoing;
    }
}

double CameraSequence::Keyframes::Evaluate(double frame) const {
    auto right = std::upper_bound(keys.begin(), keys.end(), frame,
                                  [](double index, const Key& key) { return index < key.frame; });
    if (right == keys.begin()) return keys.front().value;
    const auto& left = *std::prev(right);
    if (right == keys.end() || left.outgoing == Curve::Hold) return left.value;
    double t = static_cast<double>(frame - left.frame) / (right->frame - left.frame);
    if (left.outgoing == Curve::Bezier) {
        // De Casteljau evaluation with uniform time. Controls use the same
        // physical units as the keys, including unwrapped azimuth in degrees.
        const double a = std::lerp(left.value, left.control1, t);
        const double b = std::lerp(left.control1, left.control2, t);
        const double c = std::lerp(left.control2, right->value, t);
        return std::lerp(std::lerp(a, b, t), std::lerp(b, c, t), t);
    }
    if (left.outgoing == Curve::Smooth) t = t * t * (3 - 2 * t);
    return std::lerp(left.value, right->value, t);
}

SiriusConfig CameraSequence::Sample(const SiriusConfig& base, double frame) const {
    const auto& shot = FindShot(frame);
    return shot.Evaluate(base, frame - shot.info.first);
}

SiriusConfig CameraSequence::SampleShutter(const SiriusConfig& base, int frame, int sample,
                                           PoseTiming* timing) const {
    const auto& shot = FindShot(frame);
    // Subtract the integer offset before adding fractional time, so even late
    // shots reproduce the same floating-point poses as a standalone render.
    const int local = frame - shot.info.first;
    const double offset = shot.ShutterAt(local).Offset(sample);
    auto config = shot.Evaluate(base, local, offset, timing);
    if (timing)
        timing->observer_time_m =
            shot.lighting.step > 0 ? DiskTime(shot, frame, offset, timing->scene_frame) : 0;
    return config;
}

double CameraSequence::Shot::SceneFrame(double playback) const {
    return scene_frame ? scene_frame->Evaluate(playback) : playback;
}

SiriusConfig CameraSequence::Shot::Evaluate(const SiriusConfig& base, double local_frame,
                                            double offset, PoseTiming* timing) const {
    SiriusConfig config = base;
    if (mass) config.metric.mass = *mass;
    if (spin) config.metric.spin = *spin;
    if (disk_outer_m) config.metric.disk_outer_m = *disk_outer_m;
    if (!lens.empty()) {
        config.observer.lens_model = lens;
        ApplyCompatibleLensDefaults(config.observer);
    }
    // One spatial sampling pattern covers the complete exposure, even when
    // early phases precede a sample-count key.
    if (spatial_samples)
        config.render.samples_per_pixel = static_cast<int>(spatial_samples->Evaluate(local_frame));
    const double scene = SceneFrame(local_frame + offset);
    // Explicit camera and grade clocks start from playback independently.
    // The display grade is applied once after shutter integration.
    const double camera = camera_frame ? camera_frame->Evaluate(local_frame + offset) : scene;
    const double grade = grade_frame ? grade_frame->Evaluate(local_frame) : scene;
    if (timing) *timing = {scene, camera};
    for (const auto& track : tracks) track.apply(config, track.curve.Evaluate(scene));
    for (const auto& track : camera_tracks) track.apply(config, track.curve.Evaluate(camera));
    for (const auto& track : grade_tracks) track.apply(config, track.curve.Evaluate(grade));
    return config;
}

}  // namespace sirius::app
