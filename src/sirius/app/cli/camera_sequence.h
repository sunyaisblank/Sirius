#pragma once

#include "sirius/app/config/config_schema.h"
#include "sirius/core/camera_sampling.h"
#include "sirius/core/disk/orbiting_spot.h"

#include <expected>
#include <iosfwd>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace sirius::app {

// Absolute frame indices allow independent ranges to evaluate identical samples.
class CameraSequence {
  public:
    static std::expected<CameraSequence, std::string> Read(
        std::istream& input, double outer_m = core::kDefaultDiskOuterM);
    bool AnimatesTemperature() const { return temperature_; }
    bool AnimatesAtmosphere() const { return atmosphere_; }
    int Frames() const { return frames_; }
    const std::vector<core::OrbitingSpot>& DiskSpots() const { return spots_; }
    const std::optional<core::DiskEmission>& DiskEmission() const { return emission_; }
    bool HasDiskClock() const { return emission_.has_value() || !spots_.empty(); }
    double SceneFrame(int frame, int sample = -1) const;
    double ObserverTime(int frame, int sample = -1) const;
    double Fps() const { return fps_; }
    struct Shutter {
        int samples = 1;
        double angle = 0;
        // A timeline may share one profile across many short shots.
        std::shared_ptr<const std::vector<core::ShutterSample>> profile{};
        int bands = 1;
        double readout_frames = 0;
        int PoseCount() const { return samples * bands; }
        double Offset(int sample) const;
    };
    struct ShotInfo {
        std::string name;
        int first = 0;
        int frames = 0;
        Shutter shutter;
        std::optional<double> scene_frame, camera_frame, grade_frame;
    };
    const ShotInfo* NamedShot(const std::string& name) const;
    // Includes the effective shutter for this frame. NamedShot gives shot defaults.
    ShotInfo ShotAt(int frame) const;
    SiriusConfig Sample(const SiriusConfig& base, double frame) const;
    struct PoseTiming {
        double scene_frame = 0, camera_frame = 0, observer_time_m = 0;
    };
    SiriusConfig SampleShutter(const SiriusConfig& base, int frame, int sample,
                               PoseTiming* timing = nullptr) const;

  private:
    CameraSequence() = default;
    enum class Curve { Linear, Smooth, Hold, Bezier, Monotone };
    struct Key {
        int frame;
        double value;
        Curve outgoing = Curve::Linear;
        double control1 = 0;
        double control2 = 0;
    };
    struct Keyframes {
        std::vector<Key> keys;
        void CompileMonotone();
        double Evaluate(double frame) const;
    };
    struct Track {
        void (*apply)(SiriusConfig&, double);
        Keyframes curve;
    };
    struct Shot {
        ShotInfo info;
        std::string lens;
        std::optional<double> mass, spin;
        std::optional<float> disk_outer_m;
        std::vector<Track> tracks, camera_tracks, grade_tracks;
        std::optional<Keyframes> scene_frame, camera_frame, grade_frame;
        double SceneFrame(double playback) const;
        std::optional<Keyframes> disk_frame, shutter_angle, shutter_samples, spatial_samples;
        std::optional<Keyframes> readout_frames, shutter_bands;
        Shutter ShutterAt(int local_frame) const;
        SiriusConfig Evaluate(const SiriusConfig& base, double local_frame, double offset = 0,
                              PoseTiming* timing = nullptr) const;
    };
    double DiskTime(const Shot& shot, int frame, double offset, double scene) const;
    void ParseTracks(Shot& shot, const nlohmann::json& tracks);
    const Shot& FindShot(double frame) const;
    std::vector<Shot> shots_;
    std::vector<core::OrbitingSpot> spots_;
    std::optional<core::DiskEmission> emission_;
    double DiskTimeStep() const {
        return emission_ ? emission_->time_per_frame_m : spots_.front().time_per_frame_m;
    }
    bool temperature_ = false, atmosphere_ = false;
    int frames_ = 0;
    double fps_ = 0;
};

}  // namespace sirius::app
