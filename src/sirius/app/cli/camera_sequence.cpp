#include "sirius/app/cli/camera_sequence.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <type_traits>

namespace sirius::app {
namespace {

using Json = nlohmann::json;
using Setter = void (*)(SiriusConfig&, double);

template <auto Member>
void SetObserver(SiriusConfig& config, double value) {
    using Field = decltype(ObserverConfig{}.*Member);
    config.observer.*Member = static_cast<std::remove_reference_t<Field>>(value);
}

const std::map<std::string, Setter> kChannels = {
    {"distance", SetObserver<&ObserverConfig::distance>},
    {"inclination", SetObserver<&ObserverConfig::inclination>},
    {"azimuth", SetObserver<&ObserverConfig::azimuth>},
    {"fov", SetObserver<&ObserverConfig::fov>},
    {"cameraBetaForward", SetObserver<&ObserverConfig::camera_beta_forward>},
    {"cameraBetaUp", SetObserver<&ObserverConfig::camera_beta_up>},
    {"cameraBetaRight", SetObserver<&ObserverConfig::camera_beta_right>},
    {"focusDistance", SetObserver<&ObserverConfig::focus_distance>},
    {"focalLength", SetObserver<&ObserverConfig::focal_length>},
    {"aperture", SetObserver<&ObserverConfig::aperture>},
    {"exposure", [](SiriusConfig& config,
                    double value) { config.postprocess.exposure = static_cast<float>(value); }},
};

int Index(const Json& value) {
    if (!value.is_number_unsigned() || value > 100000000)
        throw std::invalid_argument("expected an integer in [0, 100000000]");
    return value.get<int>();
}

}  // namespace

std::expected<CameraSequence, std::string> CameraSequence::Read(std::istream& input) {
    try {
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
        if (!root.is_object() || root.size() != (root.contains("shutter") ? 4u : 3u) ||
            !root.contains("frames") || !root.contains("fps") || !root.contains("tracks"))
            return std::unexpected("expected frames, fps, tracks and optional shutter");

        CameraSequence sequence;
        sequence.frames_ = Index(root.at("frames"));
        if (sequence.frames_ == 0) return std::unexpected("frames must be positive");
        if (!root.at("fps").is_number() || !(root.at("fps").get<double>() > 0))
            return std::unexpected("fps must be positive");
        sequence.fps_ = root.at("fps").get<double>();
        if (root.contains("shutter")) {
            const auto& shutter = root.at("shutter");
            if (!shutter.is_object() || shutter.size() != 2 || !shutter.contains("samples") ||
                !shutter.contains("angle") || !shutter.at("angle").is_number())
                return std::unexpected("shutter requires angle and samples");
            sequence.samples_ = Index(shutter.at("samples"));
            sequence.angle_ = shutter.at("angle").get<double>();
            if (sequence.samples_ < 2 || sequence.samples_ > 4096 ||
                !(sequence.angle_ > 0 && sequence.angle_ <= 360))
                return std::unexpected("expected 2..4096 shutter samples and angle in (0, 360]");
        }
        const auto& tracks = root.at("tracks");
        if (!tracks.is_object() || tracks.empty()) return std::unexpected("expected camera tracks");
        for (const auto& [name, keys] : tracks.items()) {
            auto channel = kChannels.find(name);
            if (channel == kChannels.end()) return std::unexpected("unknown track " + name);
            if (!keys.is_array() || keys.empty())
                return std::unexpected(name + " requires at least one key");
            Track track{channel->second, {}};
            for (const auto& key : keys) {
                if (!key.is_array() || (key.size() != 2 && key.size() != 3) ||
                    !key[1].is_number() ||
                    std::abs(key[1].get<double>()) > std::numeric_limits<float>::max())
                    return std::unexpected(name + " expects [frame, value, optional curve]");
                const int frame = Index(key[0]);
                if (frame >= sequence.frames_ ||
                    (!track.keys.empty() && frame <= track.keys.back().frame))
                    return std::unexpected(name + " key indices must increase within the shot");
                Curve curve = Curve::Linear;
                if (key.size() == 3) {
                    if (key[2] == "smooth")
                        curve = Curve::Smooth;
                    else if (key[2] == "hold")
                        curve = Curve::Hold;
                    else if (key[2] != "linear")
                        return std::unexpected(name + " has unknown curve");
                }
                track.keys.push_back({frame, key[1].get<double>(), curve});
            }
            sequence.tracks_.push_back(std::move(track));
        }
        return sequence;
    } catch (const std::exception& error) {
        return std::unexpected(error.what());
    }
}

double CameraSequence::SampleTime(int frame, int sample) const {
    return frame + ((sample + 0.5) / samples_ - 0.5) * (angle_ / 360.0);
}

double CameraSequence::Track::Evaluate(double frame) const {
    auto right = std::upper_bound(keys.begin(), keys.end(), frame,
                                  [](double index, const Key& key) { return index < key.frame; });
    if (right == keys.begin()) return keys.front().value;
    const auto& left = *std::prev(right);
    if (right == keys.end() || left.outgoing == Curve::Hold) return left.value;
    double t = static_cast<double>(frame - left.frame) / (right->frame - left.frame);
    if (left.outgoing == Curve::Smooth) t = t * t * (3 - 2 * t);
    return std::lerp(left.value, right->value, t);
}

SiriusConfig CameraSequence::Sample(const SiriusConfig& base, double frame) const {
    SiriusConfig config = base;
    for (const auto& track : tracks_) track.apply(config, track.Evaluate(frame));
    return config;
}

}  // namespace sirius::app
