#pragma once

#include "sirius/app/config/config_schema.h"
#include "sirius/core/disk/orbiting_spot.h"

#include <expected>
#include <iosfwd>
#include <optional>
#include <string>
#include <vector>

namespace sirius::app {

// Absolute frame indices allow independent ranges to evaluate identical samples.
class CameraSequence {
  public:
    static std::expected<CameraSequence, std::string> Read(std::istream& input);
    int Frames() const { return frames_; }
    const std::optional<core::OrbitingSpot>& DiskSpot() const { return spot_; }
    double ObserverTime(int frame, int sample = -1) const;
    double Fps() const { return fps_; }
    struct Shutter {
        int samples = 1;
        double angle = 0;
        double Offset(int sample) const;
    };
    struct ShotInfo {
        std::string name;
        int first = 0;
        int frames = 0;
        Shutter shutter;
    };
    const ShotInfo* NamedShot(const std::string& name) const;
    const ShotInfo& ShotAt(int frame) const;
    SiriusConfig Sample(const SiriusConfig& base, double frame) const;
    SiriusConfig SampleShutter(const SiriusConfig& base, int frame, int sample) const;

  private:
    CameraSequence() = default;
    enum class Curve { Linear, Smooth, Hold, Bezier };
    struct Key {
        int frame;
        double value;
        Curve outgoing = Curve::Linear;
        double control1 = 0;
        double control2 = 0;
    };
    struct Track {
        void (*apply)(SiriusConfig&, double);
        std::vector<Key> keys;
        double Evaluate(double frame) const;
    };
    struct Shot {
        ShotInfo info;
        std::string lens;
        std::vector<Track> tracks;
        SiriusConfig Evaluate(const SiriusConfig& base, double local_frame) const;
    };
    static std::vector<Track> ParseTracks(const nlohmann::json& tracks, int frames);
    const Shot& FindShot(double frame) const;
    std::vector<Shot> shots_;
    std::optional<core::OrbitingSpot> spot_;
    int frames_ = 0;
    double fps_ = 0;
};

}  // namespace sirius::app
