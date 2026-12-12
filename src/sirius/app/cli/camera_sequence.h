#pragma once

#include "sirius/app/config/config_schema.h"

#include <expected>
#include <iosfwd>
#include <string>
#include <vector>

namespace sirius::app {

// Absolute frame indices allow independent ranges to evaluate identical samples.
class CameraSequence {
  public:
    static std::expected<CameraSequence, std::string> Read(std::istream& input);
    int Frames() const { return frames_; }
    double Fps() const { return fps_; }
    SiriusConfig Sample(const SiriusConfig& base, int frame) const;

  private:
    enum class Curve { Linear, Smooth, Hold };
    struct Key {
        int frame;
        double value;
        Curve outgoing;
    };
    struct Track {
        void (*apply)(SiriusConfig&, double);
        std::vector<Key> keys;
        double Evaluate(int frame) const;
    };
    std::vector<Track> tracks_;
    int frames_ = 0;
    double fps_ = 0;
};

}  // namespace sirius::app
