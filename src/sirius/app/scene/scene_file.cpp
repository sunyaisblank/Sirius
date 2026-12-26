#include "sirius/app/scene/scene_file.h"

#include "sirius/app/cli/camera_sequence.h"
#include "sirius/app/config/config_loader.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <format>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace sirius::app::scene {
namespace {

namespace fs = std::filesystem;
using Json = nlohmann::json;
using Ordered = nlohmann::ordered_json;

constexpr std::uintmax_t kMaxSceneBytes = 8u << 20;
// Frames validated while loading. Rendering still checks every selected frame.
constexpr int kPreflightFrames = 20000;
constexpr int kMaxFrames = 100000000;

// An animatable field and the camera-sequence track that carries it.
struct Property {
    std::string_view path, track, example;
};

constexpr Property kProperties[] = {
    {"camera.position.radius_M", "distance", "[[0, 30]]"},
    {"camera.position.inclination_deg", "inclination", "[[0, 80]]"},
    {"camera.position.azimuth_deg", "azimuth", R"([[0, 0, "smooth"], [95, 60]])"},
    {"camera.roll_deg", "cameraRoll", "[[0, -8]]"},
    {"camera.velocity_c.right", "cameraBetaRight", "[[0, 0.05]]"},
    {"camera.velocity_c.up", "cameraBetaUp", "[[0, 0.05]]"},
    {"camera.velocity_c.forward", "cameraBetaForward", "[[0, 0.1]]"},
    {"camera.lens.fov_deg", "fov", "[[0, 55]]"},
    {"camera.lens.focal_length_mm", "focalLength", "[[0, 50]]"},
    {"camera.lens.f_number", "aperture", "[[0, 2.8]]"},
    {"camera.lens.focus_distance_M", "focusDistance", "[[0, 24]]"},
    {"camera.shutter.angle_deg", "shutterAngle", "[[0, 180]]"},
    {"camera.shutter.samples", "shutterSamples", "[[0, 4]]"},
    {"camera.shutter.readout_frames", "readoutFrames", "[[0, 0.5]]"},
    {"camera.shutter.bands", "shutterBands", "[[0, 8]]"},
    {"disk.peak_temperature_K", "diskTemperature", "[[0, 6000]]"},
    {"disk.atmosphere.h_over_r", "hOverR", "[[0, 0.1]]"},
    {"disk.atmosphere.h_power", "hPower", "[[0, 0.25]]"},
    {"disk.atmosphere.tau_midplane", "tauMidplane", "[[0, 10]]"},
    {"sky.gain", "skyGain", "[[0, 0.5]]"},
    {"sky.rotation_deg.yaw", "skyYaw", "[[0, 0], [95, 45]]"},
    {"sky.rotation_deg.pitch", "skyPitch", "[[0, 10]]"},
    {"sky.rotation_deg.roll", "skyRoll", "[[0, 10]]"},
    {"sky.opposite.gain", "oppositeSkyGain", "[[0, 0.5]]"},
    {"sky.opposite.rotation_deg.yaw", "oppositeSkyYaw", "[[0, 30]]"},
    {"sky.opposite.rotation_deg.pitch", "oppositeSkyPitch", "[[0, 10]]"},
    {"sky.opposite.rotation_deg.roll", "oppositeSkyRoll", "[[0, 10]]"},
    {"look.exposure", "exposure", "[[0, 1], [95, 1.5]]"},
    {"look.contrast", "contrast", "[[0, 1.1]]"},
    {"look.saturation", "saturation", "[[0, 1.1]]"},
    {"look.bloom.intensity", "bloom", "[[0, 0.3]]"},
    {"look.bloom.threshold", "bloomThreshold", "[[0, 0.3]]"},
    {"look.film.grain", "grain", "[[0, 0.1]]"},
    {"look.film.halation", "halation", "[[0, 0.5]]"},
    {"look.film.vignette", "vignette", "[[0, 0.3]]"},
    {"output.samples", "samplesPerPixel", "[[0, 16]]"},
    {"clock.scene_frame", "sceneFrame", "[[0, 0], [95, 47]]"},
    {"clock.camera_frame", "cameraFrame", "[[0, 0], [95, 95]]"},
    {"clock.grade_frame", "gradeFrame", "[[0, 0], [95, 95]]"},
    {"clock.disk_frame", "diskFrame", "[[0, 0], [95, 95]]"},
};

[[noreturn]] void Reject(const std::string& path, const std::string& problem,
                         std::string_view example) {
    throw std::invalid_argument(path + ": " + problem + " (example: " + std::string(example) + ")");
}

std::string Lower(std::string_view text) {
    std::string result(text);
    for (auto& c : result) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return result;
}

// Edit distance ignoring case, for "did you mean".
std::size_t Distance(std::string_view left, std::string_view right) {
    const auto a = Lower(left), b = Lower(right);
    std::vector<std::size_t> row(b.size() + 1);
    for (std::size_t j = 0; j <= b.size(); ++j) row[j] = j;
    for (std::size_t i = 1; i <= a.size(); ++i) {
        std::size_t diagonal = row[0];
        row[0] = i;
        for (std::size_t j = 1; j <= b.size(); ++j) {
            const std::size_t above = row[j];
            row[j] = std::min({above + 1, row[j - 1] + 1, diagonal + (a[i - 1] != b[j - 1])});
            diagonal = above;
        }
    }
    return row.back();
}

struct Field {
    std::string_view name, example;
};

// A JSON object with a closed set of fields. The source value must outlive it.
class Object {
  public:
    Object(const Json& value, std::string path, std::initializer_list<Field> fields,
           std::string_view example = "{}")
        : value_(&value), path_(std::move(path)), fields_(fields) {
        if (!value.is_object())
            Reject(path_.empty() ? "scene" : path_, "expected an object", example);
        for (const auto& [key, item] : value.items()) {
            const auto known = [&](const Field& field) { return field.name == key; };
            if (std::ranges::any_of(fields_, known)) continue;
            const auto nearest = std::ranges::min_element(
                fields_, {}, [&](const Field& field) { return Distance(field.name, key); });
            std::string problem = "unknown field";
            if (Distance(nearest->name, key) <= 2) {
                problem += "; did you mean " + std::string(nearest->name) + "?";
            } else {
                problem += "; this object accepts";
                for (const auto& field : fields_) problem += " " + std::string(field.name);
            }
            Reject(Path(key), problem,
                   "\"" + std::string(nearest->name) + "\": " + std::string(nearest->example));
        }
    }

    std::string Path(std::string_view name) const {
        return path_.empty() ? std::string(name) : path_ + "." + std::string(name);
    }
    std::string_view Example(std::string_view name) const {
        for (const auto& field : fields_)
            if (field.name == name) return field.example;
        return "{}";
    }
    [[noreturn]] void Fail(std::string_view name, const std::string& problem) const {
        Reject(Path(name), problem, Example(name));
    }
    const Json* Find(const char* name) const {
        const auto item = value_->find(name);
        return item == value_->end() ? nullptr : &*item;
    }
    const Json& Require(const char* name) const {
        const Json* item = Find(name);
        if (!item) Fail(name, "is required");
        return *item;
    }

    // Each reader leaves the target alone when the field is absent.
    template <class T>
    void Number(const char* name, T& target) const {
        const Json* item = Find(name);
        if (!item) return;
        if (!item->is_number() ||
            !(std::abs(item->get<double>()) <= std::numeric_limits<float>::max()))
            Fail(name, "expected a finite number, got " + item->dump());
        target = static_cast<T>(item->get<double>());
    }
    double RequiredNumber(const char* name) const {
        Require(name);
        double value = 0;
        Number(name, value);
        return value;
    }
    void Integer(const char* name, int& target, int low, int high) const {
        const Json* item = Find(name);
        if (!item) return;
        if (!item->is_number_integer() || item->get<double>() < low || item->get<double>() > high)
            Fail(name, std::format("expected a whole number from {} to {}, got {}", low, high,
                                   item->dump()));
        target = item->get<int>();
    }
    void Boolean(const char* name, bool& target) const {
        const Json* item = Find(name);
        if (!item) return;
        if (!item->is_boolean()) Fail(name, "expected true or false, got " + item->dump());
        target = item->get<bool>();
    }
    void Text(const char* name, std::string& target) const {
        const Json* item = Find(name);
        if (!item) return;
        if (!item->is_string() || item->get<std::string>().empty())
            Fail(name, "expected a nonempty string, got " + item->dump());
        target = item->get<std::string>();
    }

  private:
    const Json* value_;
    std::string path_;
    std::vector<Field> fields_;
};

bool Inside(const fs::path& path, fs::path root) {
    if (!root.has_filename()) root = root.parent_path();  // Drop a trailing separator.
    const auto relative = path.lexically_relative(root);
    return !relative.empty() && *relative.begin() != "..";
}

fs::path Resolve(const std::string& text, const fs::path& directory, const SceneOptions& options,
                 const std::string& field, std::string_view example) {
    if (text.empty() || text.find('\0') != std::string::npos)
        Reject(field, "expected a file path", example);
    const fs::path path(text);
    if (!path.is_absolute() && (path.has_root_name() || path.has_root_directory()))
        Reject(field, "use a path relative to the scene file, or a full path", example);
    const fs::path base = fs::absolute(directory).lexically_normal();
    std::vector<fs::path> roots{base};
    for (const auto& root : options.roots) roots.push_back(fs::absolute(root).lexically_normal());
    const fs::path joined = (path.is_absolute() ? path : base / path).lexically_normal();
    const std::string outside =
        "'" + text + "' is outside the scene folder and the other allowed folders";
    // Compare text first so a refused network path is never contacted.
    if (std::ranges::none_of(roots, [&](const auto& root) { return Inside(joined, root); }))
        Reject(field, outside, example);
    // Then follow links, which may lead out of an allowed folder.
    std::error_code error;
    const auto real = fs::weakly_canonical(joined, error);
    const auto allowed = [&](const fs::path& root) {
        std::error_code ignored;
        const auto canonical = fs::weakly_canonical(root, ignored);
        return !ignored && Inside(real, canonical);
    };
    if (error || std::ranges::none_of(roots, allowed)) Reject(field, outside, example);
    return joined;
}

// The settings a version 1 scene starts from. Written out so that a later
// change of a program default cannot silently change an existing scene.
SiriusConfig Version1Defaults() {
    SiriusConfig config;
    config.render.width = 1280;
    config.render.height = 720;
    config.render.samples_per_pixel = 16;
    config.render.output_path = "sirius.png";
    config.metric.name = "Schwarzschild";
    config.metric.mass = 1.0;
    config.metric.temperature_model = "NovikovThorne";
    config.metric.disk_outer_m = 20.0f;
    config.metric.disk_temperature = 50000.0f;
    config.observer.distance = 50.0;
    config.observer.inclination = 80.0;
    config.observer.fov = 60.0;
    config.observer.lens_model = "Pinhole";
    config.postprocess.enable_bloom = true;
    config.postprocess.bloom_intensity = 0.3f;
    config.postprocess.bloom_threshold = 0.3f;
    config.postprocess.tonemapper = "ACESFit";
    config.color_mode = "TrueColor";
    return config;
}

// [time_M, value, optional curve] keys of an emission profile.
Json ParseEmission(const Json& keys, const std::string& path, double maximum,
                   std::string_view example) {
    if (!keys.is_array() || keys.empty()) Reject(path, "expected a nonempty list of keys", example);
    double previous = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < keys.size(); ++i) {
        const auto& key = keys[i];
        const auto at = path + "[" + std::to_string(i) + "]";
        if (!key.is_array() || (key.size() != 2 && key.size() != 3) || !key[0].is_number() ||
            !key[1].is_number())
            Reject(at, "expected [time_M, value] or [time_M, value, curve]", example);
        if (!(key[0].get<double>() > previous)) Reject(at, "times must increase", example);
        previous = key[0].get<double>();
        if (!(key[1].get<double>() >= 0 && key[1].get<double>() <= maximum))
            Reject(at, std::format("value must be from 0 to {}", maximum), example);
        if (key.size() == 3 && key[2] != "linear" && key[2] != "smooth" && key[2] != "hold")
            Reject(at, "curve must be linear, smooth or hold", example);
    }
    return keys;
}

// Spots and rings in sequence form, still without their clock step.
Json ParseSpots(const Json& list, const std::string& path, double outer_m) {
    constexpr std::string_view example =
        R"([{"radius_M": 8, "radial_sigma_M": 1, "azimuth_sigma_deg": 20, "azimuth_deg": 90, "temperature_ratio": 2}])";
    if (!list.is_array()) Reject(path, "expected a list of hot spots", example);
    Json result = Json::array();
    for (std::size_t i = 0; i < list.size(); ++i) {
        const Object spot(list[i], path + "[" + std::to_string(i) + "]",
                          {{"radius_M", "8"},
                           {"radial_sigma_M", "1.25"},
                           {"azimuth_sigma_deg", "20"},
                           {"azimuth_deg", "90"},
                           {"temperature_ratio", "2"},
                           {"orbit", R"("keplerian")"},
                           {"epoch_M", "0"},
                           {"envelope", R"([[0, 0, "smooth"], [20, 1]])"}},
                          example);
        const double radius = spot.RequiredNumber("radius_M");
        const double radial = spot.RequiredNumber("radial_sigma_M");
        const double width = spot.RequiredNumber("azimuth_sigma_deg");
        const double azimuth = spot.RequiredNumber("azimuth_deg");
        const double ratio = spot.RequiredNumber("temperature_ratio");
        if (!(radius > 0 && radius < outer_m))
            spot.Fail("radius_M",
                      std::format("must be above 0 and inside the disk edge {}", outer_m));
        if (!(radial > 0)) spot.Fail("radial_sigma_M", "must be above 0");
        if (!(width > 0 && width <= 180))
            spot.Fail("azimuth_sigma_deg", "must be above 0 and at most 180");
        if (!(std::abs(azimuth) <= 360)) spot.Fail("azimuth_deg", "must be from -360 to 360");
        if (!(ratio >= 1)) spot.Fail("temperature_ratio", "must be at least 1");
        Json entry = {{"radiusM", radius},
                      {"radialSigmaM", radial},
                      {"angularSigmaDegrees", width},
                      {"initialAzimuthDegrees", azimuth},
                      {"temperatureRatio", ratio}};
        std::string orbit = "rigid";
        spot.Text("orbit", orbit);
        if (orbit != "rigid" && orbit != "keplerian")
            spot.Fail("orbit", "must be rigid or keplerian");
        entry["rotation"] = orbit;
        if (spot.Find("epoch_M")) entry["epochM"] = spot.RequiredNumber("epoch_M");
        if (const Json* envelope = spot.Find("envelope"))
            entry["envelopeM"] =
                ParseEmission(*envelope, spot.Path("envelope"), 1, spot.Example("envelope"));
        result.push_back(std::move(entry));
    }
    return result;
}

Json ParseRings(const Json& list, const std::string& path, double outer_m) {
    constexpr std::string_view example =
        R"([{"radius_M": 8, "temperature_ratio": [[0, 0.8], [20, 1.4]]}])";
    if (!list.is_array()) Reject(path, "expected a list of rings", example);
    Json result = Json::array();
    double previous = 0;
    for (std::size_t i = 0; i < list.size(); ++i) {
        const Object ring(list[i], path + "[" + std::to_string(i) + "]",
                          {{"radius_M", "8"}, {"temperature_ratio", "[[0, 1]]"}}, example);
        const double radius = ring.RequiredNumber("radius_M");
        if (!(radius > previous && radius <= outer_m))
            ring.Fail("radius_M",
                      std::format("radii must increase and stay within the disk edge {}", outer_m));
        previous = radius;
        result.push_back({{"radiusM", radius},
                          {"temperatureRatioM", ParseEmission(ring.Require("temperature_ratio"),
                                                              ring.Path("temperature_ratio"),
                                                              std::numeric_limits<double>::max(),
                                                              ring.Example("temperature_ratio"))}});
    }
    return result;
}

Json ParseShutter(const Json& value, const std::string& path) {
    const Object shutter(value, path,
                         {{"angle_deg", "180"},
                          {"samples", "4"},
                          {"profile", "[[0.25, 1], [0.75, 1]]"},
                          {"readout_frames", "0.5"},
                          {"bands", "8"}},
                         R"({"angle_deg": 180, "samples": 4})");
    Json result = {{"angle", shutter.RequiredNumber("angle_deg")}};
    if ((shutter.Find("samples") == nullptr) == (shutter.Find("profile") == nullptr))
        shutter.Fail("samples", "give either samples or profile");
    if ((shutter.Find("readout_frames") == nullptr) != (shutter.Find("bands") == nullptr))
        shutter.Fail("bands", "readout_frames and bands go together");
    for (const auto& [name, track] :
         {std::pair{"samples", "samples"}, std::pair{"profile", "profile"},
          std::pair{"readout_frames", "readoutFrames"}, std::pair{"bands", "bands"}})
        if (const Json* item = shutter.Find(name)) result[track] = *item;
    return result;
}

// Keys stay as written; only the property names change.
Json ParseTracks(const Json& tracks, const std::string& path) {
    constexpr std::string_view example = R"({"camera.position.azimuth_deg": [[0, 0], [95, 60]]})";
    if (!tracks.is_object()) Reject(path, "expected an object of tracks", example);
    Json result = Json::object();
    for (const auto& [name, keys] : tracks.items()) {
        const auto at = path + "[\"" + name + "\"]";
        const auto property =
            std::ranges::find(kProperties, std::string_view{name}, &Property::path);
        if (property == std::end(kProperties)) {
            const auto nearest = std::ranges::min_element(
                kProperties, {}, [&](const Property& p) { return Distance(p.path, name); });
            Reject(at, "cannot be animated; the closest name is " + std::string(nearest->path),
                   example);
        }
        if (!keys.is_array() || keys.empty())
            Reject(at, "expected a nonempty list of keys", property->example);
        double previous = -1;
        for (std::size_t i = 0; i < keys.size(); ++i) {
            const auto& key = keys[i];
            const auto here = at + "[" + std::to_string(i) + "]";
            if (!key.is_array() || (key.size() != 2 && key.size() != 3) ||
                !key[0].is_number_unsigned() || !key[1].is_number())
                Reject(here, "expected [frame, value] or [frame, value, curve]", property->example);
            if (!(key[0].get<double>() > previous && key[0].get<double>() < kMaxFrames))
                Reject(here, "frames must be whole, zero-based and increasing", property->example);
            previous = key[0].get<double>();
            if (key.size() != 3) continue;
            const auto& curve = key[2];
            const bool bezier = curve.is_array() && curve.size() == 3 && curve[0] == "bezier" &&
                                curve[1].is_number() && curve[2].is_number();
            if (!bezier && curve != "linear" && curve != "smooth" && curve != "hold" &&
                curve != "monotone")
                Reject(here, R"(curve must be linear, smooth, hold, monotone or ["bezier", a, b])",
                       property->example);
        }
        result[std::string(property->track)] = keys;
    }
    return result;
}

struct Lighting {
    Json spots = Json::array(), rings = Json::array();
    bool Active() const { return !spots.empty() || !rings.empty(); }
};

// The sequence repeats the clock step beside every source of emission.
void Light(Json& target, const Lighting& lighting, double step) {
    if (!lighting.spots.empty()) {
        Json spots = lighting.spots;
        for (auto& spot : spots) spot["timePerFrameM"] = step;
        target["diskSpots"] = std::move(spots);
    }
    if (!lighting.rings.empty())
        target["diskEmission"] = {{"timePerFrameM", step}, {"rings", lighting.rings}};
}

std::optional<double> ParseClock(const Object& owner, std::optional<double> seconds_per_m) {
    const Json* item = owner.Find("time_M_per_second");
    if (!item) return std::nullopt;
    if (*item == "real") {
        if (!seconds_per_m) owner.Fail("time_M_per_second", R"("real" needs spacetime.mass_solar)");
        return 1 / *seconds_per_m;
    }
    double rate = 0;
    owner.Number("time_M_per_second", rate);
    if (!(rate > 0)) owner.Fail("time_M_per_second", R"(must be above 0, or "real")");
    return rate;
}

void ReadSpacetime(const Json& value, SiriusConfig& config, std::optional<double>& seconds_per_m,
                   bool& lambda_supplied) {
    const Object space(value, "spacetime",
                       {{"metric", R"("Kerr")"},
                        {"spin", "0.9"},
                        {"charge", "0.5"},
                        {"lambda_per_M2", "0.0001"},
                        {"throat_radius_M", "1"},
                        {"wormhole_topology", R"("TwoSheet")"},
                        {"warp_velocity_c", "0.5"},
                        {"bubble_radius_M", "1"},
                        {"bubble_sigma_per_M", "0.5"},
                        {"mass_solar", "1e8"}},
                       R"({"metric": "Kerr", "spin": 0.9})");
    space.Text("metric", config.metric.name);
    const auto id = core::ParseMetricName(config.metric.name);
    if (!id) space.Fail("metric", "unknown; accepted names: " + core::KnownMetricNames());
    // Scene lengths are in M, so a mass metric has coordinate mass 1.
    config.metric.mass = core::MetricUsesMass(*id) ? 1.0 : 0.0;
    space.Number("spin", config.metric.spin);
    space.Number("charge", config.metric.charge);
    lambda_supplied = space.Find("lambda_per_M2") != nullptr;
    space.Number("lambda_per_M2", config.metric.cosmological_constant);
    space.Number("throat_radius_M", config.metric.throat_radius);
    space.Text("wormhole_topology", config.metric.wormhole_topology);
    space.Number("warp_velocity_c", config.metric.warp_velocity);
    space.Number("bubble_radius_M", config.metric.bubble_radius);
    space.Number("bubble_sigma_per_M", config.metric.bubble_sigma);
    if (space.Find("mass_solar")) {
        const double solar = space.RequiredNumber("mass_solar");
        if (!core::MetricUsesMass(*id)) space.Fail("mass_solar", "this metric has no mass");
        if (!(solar > 0)) space.Fail("mass_solar", "must be above 0");
        seconds_per_m = solar * kSecondsPerSolarMassM;
    }
}

void ReadDisk(const Json& value, SiriusConfig& config, Lighting& lighting) {
    if (value.is_null()) {
        config.disk_enabled = false;
        return;
    }
    const Object disk(value, "disk",
                      {{"model", R"("novikov-thorne-1")"},
                       {"outer_radius_M", "20"},
                       {"peak_temperature_K", "50000"},
                       {"doppler_beaming", "true"},
                       {"atmosphere", R"({"h_over_r": 0.1})"},
                       {"spots", "[]"},
                       {"rings", "[]"}},
                      R"({"outer_radius_M": 20} or null)");
    std::string model = "novikov-thorne-1";
    disk.Text("model", model);
    if (model == "novikov-thorne-1")
        config.metric.temperature_model = "NovikovThorne";
    else if (model == "shakura-sunyaev-1")
        config.metric.temperature_model = "ShakuraSunyaev";
    else
        disk.Fail("model", "must be novikov-thorne-1 or shakura-sunyaev-1");
    disk.Number("outer_radius_M", config.metric.disk_outer_m);
    if (!core::ValidDiskOuterM(config.metric.disk_outer_m))
        disk.Fail("outer_radius_M", "must be above 11 and below 200");
    disk.Number("peak_temperature_K", config.metric.disk_temperature);
    disk.Boolean("doppler_beaming", config.doppler_beaming);
    if (const Json* item = disk.Find("atmosphere"); item && !item->is_null()) {
        const Object air(*item, "disk.atmosphere",
                         {{"h_over_r", "0.1"},
                          {"h_power", "0.25"},
                          {"tau_midplane", "10"},
                          {"samples", "64"},
                          {"turbulence", "false"}},
                         R"({"h_over_r": 0.1} or null)");
        auto& volume = config.volumetric;
        volume.enabled = true;
        volume.h_over_r = 0.1f;
        volume.h_power = 0.25f;
        volume.tau_midplane = 10.0f;
        volume.samples = 64;
        air.Number("h_over_r", volume.h_over_r);
        air.Number("h_power", volume.h_power);
        air.Number("tau_midplane", volume.tau_midplane);
        air.Integer("samples", volume.samples, 1, 4096);
        air.Boolean("turbulence", volume.enable_turbulence);
    }
    if (const Json* item = disk.Find("spots"))
        lighting.spots = ParseSpots(*item, "disk.spots", config.metric.disk_outer_m);
    if (const Json* item = disk.Find("rings"))
        lighting.rings = ParseRings(*item, "disk.rings", config.metric.disk_outer_m);
}

void ReadRotation(const Object& owner, core::SkySettings& sky) {
    const Json* item = owner.Find("rotation_deg");
    if (!item) return;
    const Object angles(*item, owner.Path("rotation_deg"),
                        {{"yaw", "30"}, {"pitch", "0"}, {"roll", "0"}}, R"({"yaw": 30})");
    angles.Number("yaw", sky.yaw);
    angles.Number("pitch", sky.pitch);
    angles.Number("roll", sky.roll);
}

void ReadSky(const Json& value, SiriusConfig& config, const fs::path& directory,
             const SceneOptions& options) {
    const Object sky(value, "sky",
                     {{"file", R"("sky/milky-way.exr")"},
                      {"stars", R"({"count": 20000})"},
                      {"gain", "1"},
                      {"rotation_deg", R"({"yaw": 30})"},
                      {"opposite", R"({"gain": 0.5})"}},
                     R"({"gain": 0.5})");
    if (sky.Find("file")) {
        std::string file;
        sky.Text("file", file);
        config.sky_file =
            Resolve(file, directory, options, "sky.file", sky.Example("file")).string();
    }
    sky.Number("gain", config.observer.sky.gain);
    ReadRotation(sky, config.observer.sky);
    if (const Json* item = sky.Find("opposite")) {
        const Object other(*item, "sky.opposite",
                           {{"gain", "1"}, {"rotation_deg", R"({"yaw": 30})"}}, R"({"gain": 0.5})");
        other.Number("gain", config.observer.opposite_sky.gain);
        ReadRotation(other, config.observer.opposite_sky);
    }
    if (const Json* item = sky.Find("stars")) {
        const Object stars(*item, "sky.stars",
                           {{"count", "20000"},
                            {"seed", "1"},
                            {"min_distance_pc", "10"},
                            {"max_distance_pc", "1000"},
                            {"brightness_scale", "1"}},
                           "{}");
        config.point_starfield = true;
        auto& catalogue = config.point_starfield_config;
        for (const auto& [name, target] :
             {std::pair{"count", &catalogue.star_count}, std::pair{"seed", &catalogue.seed}}) {
            const Json* number = stars.Find(name);
            if (!number) continue;
            if (!number->is_number_unsigned() ||
                number->get<double>() > std::numeric_limits<std::uint32_t>::max())
                stars.Fail(name, "expected a whole number from 0 to 4294967295");
            *target = number->get<std::uint32_t>();
        }
        stars.Number("min_distance_pc", catalogue.min_distance_pc);
        stars.Number("max_distance_pc", catalogue.max_distance_pc);
        stars.Number("brightness_scale", catalogue.brightness_scale);
    }
}

void ReadCamera(const Json& value, SiriusConfig& config, std::optional<Json>& shutter) {
    const Object camera(value, "camera",
                        {{"position", R"({"radius_M": 30})"},
                         {"roll_deg", "0"},
                         {"velocity_c", R"({"forward": 0.1})"},
                         {"lens", R"({"fov_deg": 60})"},
                         {"shutter", R"({"angle_deg": 180, "samples": 4})"}},
                        R"({"position": {"radius_M": 30}})");
    auto& observer = config.observer;
    if (const Json* item = camera.Find("position")) {
        const Object position(*item, "camera.position",
                              {{"radius_M", "30"}, {"inclination_deg", "80"}, {"azimuth_deg", "0"}},
                              R"({"radius_M": 30})");
        position.Number("radius_M", observer.distance);
        position.Number("inclination_deg", observer.inclination);
        position.Number("azimuth_deg", observer.azimuth);
    }
    camera.Number("roll_deg", observer.camera_roll);
    if (const Json* item = camera.Find("velocity_c")) {
        const Object velocity(*item, "camera.velocity_c",
                              {{"right", "0"}, {"up", "0"}, {"forward", "0.1"}},
                              R"({"forward": 0.1})");
        velocity.Number("right", observer.camera_beta_right);
        velocity.Number("up", observer.camera_beta_up);
        velocity.Number("forward", observer.camera_beta_forward);
    }
    if (const Json* item = camera.Find("lens")) {
        const Object lens(*item, "camera.lens",
                          {{"type", R"("ThinLens")"},
                           {"fov_deg", "60"},
                           {"focal_length_mm", "50"},
                           {"f_number", "2.8"},
                           {"focus_distance_M", "30"}},
                          R"({"fov_deg": 60})");
        lens.Text("type", observer.lens_model);
        lens.Number("fov_deg", observer.fov);
        lens.Number("focal_length_mm", observer.focal_length);
        lens.Number("f_number", observer.aperture);
        lens.Number("focus_distance_M", observer.focus_distance);
    }
    if (const Json* item = camera.Find("shutter"); item && !item->is_null())
        shutter = ParseShutter(*item, "camera.shutter");
}

void ReadLook(const Json& value, SiriusConfig& config) {
    const Object look(value, "look",
                      {{"color_mode", R"("TrueColor")"},
                       {"exposure", "1"},
                       {"contrast", "1"},
                       {"saturation", "1"},
                       {"tonemapper", R"("ACESFit")"},
                       {"bloom", R"({"intensity": 0.3})"},
                       {"film", R"({"grain": 0.1})"}},
                      R"({"exposure": 1.2})");
    auto& post = config.postprocess;
    look.Text("color_mode", config.color_mode);
    look.Number("exposure", post.exposure);
    look.Number("contrast", post.contrast);
    look.Number("saturation", post.saturation);
    look.Text("tonemapper", post.tonemapper);
    if (const Json* item = look.Find("bloom")) {
        if (item->is_null()) {
            post.enable_bloom = false;
        } else {
            const Object bloom(*item, "look.bloom", {{"intensity", "0.3"}, {"threshold", "0.3"}},
                               R"({"intensity": 0.3} or null)");
            bloom.Number("intensity", post.bloom_intensity);
            bloom.Number("threshold", post.bloom_threshold);
        }
    }
    if (const Json* item = look.Find("film"); item && !item->is_null()) {
        const Object film(*item, "look.film",
                          {{"preset", R"("Interstellar")"},
                           {"grain", "0.1"},
                           {"halation", "0.5"},
                           {"vignette", "0.3"}},
                          R"({"preset": "Interstellar"} or null)");
        config.film.enabled = true;
        film.Text("preset", config.film.preset);
        for (const auto& [name, target] : {std::pair{"grain", &config.film.grain_intensity},
                                           std::pair{"halation", &config.film.halation_strength},
                                           std::pair{"vignette", &config.film.vignette_strength}})
            if (film.Find(name)) *target = static_cast<float>(film.RequiredNumber(name));
    }
}

void ReadOutput(const Json& value, SiriusConfig& config, const fs::path& directory,
                const SceneOptions& options, bool& named) {
    const Object output(value, "output",
                        {{"size", "[1920, 1080]"},
                         {"samples", "64"},
                         {"path", R"("shot-{frame}.exr")"},
                         {"ray_bundles", "false"}},
                        R"({"size": [1920, 1080]})");
    if (const Json* size = output.Find("size")) {
        if (!size->is_array() || size->size() != 2 || !(*size)[0].is_number_unsigned() ||
            !(*size)[1].is_number_unsigned() || (*size)[0] > 1000000 || (*size)[1] > 1000000)
            output.Fail("size", "expected [width, height] in whole pixels");
        config.render.width = (*size)[0].get<int>();
        config.render.height = (*size)[1].get<int>();
    }
    output.Integer("samples", config.render.samples_per_pixel, 1, 4096);
    output.Boolean("ray_bundles", config.ray_bundles);
    named = output.Find("path") != nullptr;
    if (named) {
        std::string path;
        output.Text("path", path);
        config.render.output_path =
            Resolve(path, directory, options, "output.path", output.Example("path")).string();
    }
}

// Name the scene field behind a configuration or sequence complaint.
std::string Explain(const std::string& message) {
    struct Source {
        std::string_view needle, path, example;
    };
    static constexpr Source sources[] = {
        {"render.width", "output.size", "[1920, 1080]"},
        {"render.height", "output.size", "[1920, 1080]"},
        {"render.samples_per_pixel", "output.samples", "64"},
        {"render.output_path", "output.path", R"("shot.png")"},
        {"metric.spin", "spacetime.spin", "0.9"},
        {"Combined spin", "spacetime.charge", "0.3"},
        {"shot spin", "animation.shots[].override.spacetime.spin", "0.5"},
        {"metric.charge", "spacetime.charge", "0.5"},
        {"metric.lambda", "spacetime.lambda_per_M2", "0.0001"},
        {"metric.diskOuterM", "disk.outer_radius_M", "20"},
        {"metric.disk_temperature", "disk.peak_temperature_K", "50000"},
        {"metric.throat_radius", "spacetime.throat_radius_M", "1"},
        {"metric.wormhole_topology", "spacetime.wormhole_topology", R"("TwoSheet")"},
        {"metric.warp_velocity", "spacetime.warp_velocity_c", "0.5"},
        {"metric.bubble_radius", "spacetime.bubble_radius_M", "1"},
        {"metric.bubble_sigma", "spacetime.bubble_sigma_per_M", "0.5"},
        {"observer.distance", "camera.position.radius_M", "30"},
        {"observer.inclination", "camera.position.inclination_deg", "80"},
        {"observer.azimuth", "camera.position.azimuth_deg", "0"},
        {"observer.fov", "camera.lens.fov_deg", "60"},
        {"observer camera beta", "camera.velocity_c", R"({"forward": 0.1})"},
        {"observer.lens_model", "camera.lens.type", R"("Pinhole")"},
        {"observer.focal_length", "camera.lens.focal_length_mm", "50"},
        {"observer.aperture", "camera.lens.f_number", "2.8"},
        {"observer.focus_distance", "camera.lens.focus_distance_M", "30"},
        {"postprocess.exposure", "look.exposure", "1"},
        {"postprocess.bloom", "look.bloom", R"({"intensity": 0.3})"},
        {"postprocess bloom", "look.bloom", R"({"intensity": 0.3})"},
        {"postprocess.contrast", "look.contrast", "1"},
        {"postprocess.saturation", "look.saturation", "1"},
        {"postprocess.tonemapper", "look.tonemapper", R"("ACESFit")"},
        {"volumetric", "disk.atmosphere", R"({"h_over_r": 0.1})"},
        {"film.", "look.film", R"({"grain": 0.1})"},
        {"colorMode", "look.color_mode", R"("TrueColor")"},
        {"color modes", "look.color_mode", R"("TrueColor")"},
        {"pointStarfieldConfig", "sky.stars", R"({"count": 20000})"},
        {"rayBundles", "output.ray_bundles", "false"},
        {"skyFile", "sky.file", R"("sky/milky-way.exr")"},
        {"sky", "sky", R"({"gain": 1})"},
        {"diskOuterM", "disk.outer_radius_M", "20"},
        {"disk heating", "disk.spots", "[]"},
        {"diskEnabled", "disk", "null"},
        {"dopplerBeaming", "disk.doppler_beaming", "true"},
        {"lens", "camera.lens", R"({"type": "Pinhole"})"},
        {"shutter", "camera.shutter", R"({"angle_deg": 180, "samples": 4})"},
    };
    std::string text = message;
    // Sequence errors use track names; report the scene's property names.
    for (const auto& property : kProperties) {
        const auto found = text.find(": " + std::string(property.track) + " ");
        if (found != std::string::npos)
            text.replace(found + 2, property.track.size(), property.path);
        else if (text.starts_with(std::string(property.track) + " "))
            text.replace(0, property.track.size(), property.path);
    }
    for (const auto& source : sources)
        if (text.find(source.needle) != std::string::npos)
            return std::string(source.path) + ": " + text +
                   " (example: " + std::string(source.example) + ")";
    return "scene: " + text;
}

LoadedScene Build(const Json& document, const fs::path& directory, const SceneOptions& options) {
    // Check identity first: a newer file may hold fields unknown here.
    if (!document.is_object() || !document.contains("format") ||
        document.at("format") != "sirius-scene")
        Reject("format", "is not a Sirius scene", R"("format": "sirius-scene")");
    if (!document.contains("version") || !document.at("version").is_number_unsigned())
        Reject("version", "expected the scene version", R"("version": 1)");
    if (document.at("version") != kSceneVersion)
        Reject("version",
               "scene version " + document.at("version").dump() +
                   " is not supported; this Sirius reads " + std::to_string(kSceneVersion),
               R"("version": 1)");
    for (const char* reserved : {"objects", "lights"})
        if (document.contains(reserved))
            Reject(reserved, "is reserved and not supported by this Sirius; remove it",
                   "a scene without this field");
    const Object root(document, "",
                      {{"format", R"("sirius-scene")"},
                       {"version", "1"},
                       {"spacetime", R"({"metric": "Kerr", "spin": 0.9})"},
                       {"disk", R"({"outer_radius_M": 20})"},
                       {"sky", R"({"gain": 0.5})"},
                       {"camera", R"({"position": {"radius_M": 30}})"},
                       {"animation", R"({"fps": 24, "frames": 48})"},
                       {"look", R"({"exposure": 1})"},
                       {"output", R"({"size": [1920, 1080]})"}});

    LoadedScene result;
    result.config = Version1Defaults();
    auto& config = result.config;
    Lighting lighting;
    std::optional<Json> shutter;
    bool lambda_supplied = false, named_output = false;
    if (const Json* item = root.Find("spacetime"))
        ReadSpacetime(*item, config, result.seconds_per_m, lambda_supplied);
    const Json* disk = root.Find("disk");
    if (disk) ReadDisk(*disk, config, lighting);
    ConfigLoader::ApplyMetricDefaults(
        config, {.mass = true, .lambda = lambda_supplied, .disk = disk != nullptr});
    if (const Json* item = root.Find("sky")) ReadSky(*item, config, directory, options);
    if (const Json* item = root.Find("camera")) ReadCamera(*item, config, shutter);
    if (const Json* item = root.Find("look")) ReadLook(*item, config);
    if (const Json* item = root.Find("output"))
        ReadOutput(*item, config, directory, options, named_output);

    const Json* animation_value = root.Find("animation");
    Json sequence = Json::object();
    if (animation_value) {
        const Object animation(*animation_value, "animation",
                               {{"fps", "24"},
                                {"time_M_per_second", "24"},
                                {"frames", "48"},
                                {"tracks", R"({"camera.position.azimuth_deg": [[0, 0]]})"},
                                {"shots", R"([{"name": "wide", "frames": 48}])"}},
                               R"({"fps": 24, "frames": 48})");
        const double fps = animation.RequiredNumber("fps");
        if (!(fps > 0)) animation.Fail("fps", "must be above 0");
        const auto rate = ParseClock(animation, result.seconds_per_m);
        result.time_m_per_second = rate;
        sequence["fps"] = fps;
        if (shutter) sequence["shutter"] = *shutter;

        const auto add_tracks = [](Json& target, const Object& owner) {
            const Json* item = owner.Find("tracks");
            target["tracks"] = item ? ParseTracks(*item, owner.Path("tracks")) : Json::object();
            if (!target["tracks"].empty()) return;
            // A sequence needs a track; an identity camera clock changes nothing.
            const int last = target["frames"].get<int>() - 1;
            Json keys = Json::array({Json::array({0, 0})});
            if (last > 0) keys.push_back({last, last});
            target["tracks"]["cameraFrame"] = std::move(keys);
        };
        const auto frames = [](const Object& owner, Json& target) {
            owner.Require("frames");
            int count = 0;
            owner.Integer("frames", count, 1, kMaxFrames);
            target["frames"] = count;
        };
        const auto light = [&](Json& target, const Lighting& source,
                               const std::optional<double>& speed) {
            if (!source.Active()) return;
            if (!speed)
                animation.Fail("time_M_per_second",
                               "is required when the disk has hot spots or rings");
            Light(target, source, *speed / fps);
        };

        if (const Json* shots = animation.Find("shots")) {
            if (animation.Find("frames") || animation.Find("tracks"))
                animation.Fail("shots", "replaces frames and tracks; give one form only");
            if (!shots->is_array() || shots->empty())
                animation.Fail("shots", "expected a nonempty list");
            sequence["shots"] = Json::array();
            for (std::size_t i = 0; i < shots->size(); ++i) {
                const auto path = "animation.shots[" + std::to_string(i) + "]";
                const Object shot((*shots)[i], path,
                                  {{"name", R"("wide")"},
                                   {"frames", "48"},
                                   {"time_M_per_second", "12"},
                                   {"override", R"({"spacetime": {"spin": 0.5}})"},
                                   {"tracks", R"({"camera.lens.fov_deg": [[0, 50]]})"}},
                                  R"({"name": "wide", "frames": 48})");
                Json entry = Json::object();
                shot.Require("name");
                std::string name;
                shot.Text("name", name);
                entry["name"] = name;
                frames(shot, entry);
                Lighting local = lighting;
                if (const Json* item = shot.Find("override")) {
                    const Object change(*item, shot.Path("override"),
                                        {{"spacetime", R"({"spin": 0.5})"},
                                         {"disk", R"({"outer_radius_M": 30})"},
                                         {"camera", R"({"lens": {"type": "ThinLens"}})"}},
                                        R"({"spacetime": {"spin": 0.5}})");
                    if (const Json* space = change.Find("spacetime")) {
                        const Object values(*space, change.Path("spacetime"), {{"spin", "0.5"}},
                                            R"({"spin": 0.5})");
                        if (values.Find("spin")) entry["spin"] = values.RequiredNumber("spin");
                    }
                    double outer = config.metric.disk_outer_m;
                    if (const Json* part = change.Find("disk")) {
                        if (!config.disk_enabled)
                            change.Fail("disk", "a shot cannot override a disk the scene disables");
                        const Object values(
                            *part, change.Path("disk"),
                            {{"outer_radius_M", "30"}, {"spots", "[]"}, {"rings", "[]"}},
                            R"({"outer_radius_M": 30})");
                        if (values.Find("outer_radius_M")) {
                            outer = values.RequiredNumber("outer_radius_M");
                            entry["diskOuterM"] = outer;
                        }
                        if (const Json* spots = values.Find("spots"))
                            local.spots = ParseSpots(*spots, values.Path("spots"), outer);
                        if (const Json* rings = values.Find("rings"))
                            local.rings = ParseRings(*rings, values.Path("rings"), outer);
                    }
                    if (const Json* part = change.Find("camera")) {
                        const Object values(*part, change.Path("camera"),
                                            {{"lens", R"({"type": "ThinLens"})"},
                                             {"shutter", R"({"angle_deg": 90, "samples": 3})"}},
                                            R"({"lens": {"type": "ThinLens"}})");
                        if (const Json* lens = values.Find("lens")) {
                            const Object type(*lens, values.Path("lens"),
                                              {{"type", R"("ThinLens")"}},
                                              R"({"type": "ThinLens"})");
                            std::string model;
                            type.Require("type");
                            type.Text("type", model);
                            entry["lensModel"] = model;
                        }
                        if (const Json* own = values.Find("shutter"))
                            entry["shutter"] = own->is_null()
                                                   ? Json(nullptr)
                                                   : ParseShutter(*own, values.Path("shutter"));
                    }
                }
                const auto own_rate = ParseClock(shot, result.seconds_per_m);
                light(entry, local, own_rate ? own_rate : rate);
                add_tracks(entry, shot);
                sequence["shots"].push_back(std::move(entry));
            }
        } else {
            frames(animation, sequence);
            light(sequence, lighting, rate);
            add_tracks(sequence, animation);
        }
    } else if (shutter || lighting.Active()) {
        // A still is one frame at emission time zero, so its clock step is unused.
        if (shutter && lighting.Active())
            Reject("camera.shutter", "moving gas needs a clock during the exposure; add animation",
                   R"("animation": {"fps": 24, "frames": 1, "time_M_per_second": 24})");
        sequence = {{"fps", 1}, {"frames", 1}};
        sequence["tracks"]["cameraFrame"] = Json::array({Json::array({0, 0})});
        if (shutter) sequence["shutter"] = *shutter;
        Light(sequence, lighting, 1);
    }

    const bool sequenced = !sequence.empty();
    auto& output = config.render.output_path;
    const bool token = output.find("{frame}") != std::string::npos;
    if (!named_output && sequenced) output = "sirius-{frame}.png";
    if (named_output && sequenced && !token)
        Reject("output.path",
               "animation, shutter, spots and rings render numbered frames; include {frame}",
               R"("shot-{frame}.png")");
    if (named_output && !sequenced && token)
        Reject("output.path", "a single still takes no {frame}", R"("shot.png")");

    if (!sequenced) {
        if (const auto errors = ConfigLoader::Validate(config); !errors.empty())
            throw std::invalid_argument(Explain(errors.front()));
        return result;
    }
    result.sequence = sequence.dump();
    std::istringstream input(*result.sequence);
    const auto program = CameraSequence::Read(input, config.metric.disk_outer_m);
    if (!program) throw std::invalid_argument(Explain(program.error()));
    if (program->AnimatesTemperature() && !config.disk_enabled)
        Reject("disk.peak_temperature_K", "a temperature track needs a disk", R"("disk": {})");
    if (program->AnimatesAtmosphere() && !config.volumetric.enabled)
        Reject("disk.atmosphere", "an atmosphere track needs an atmosphere",
               R"({"h_over_r": 0.1})");
    for (int frame = 0; frame < std::min(program->Frames(), kPreflightFrames); ++frame) {
        const auto errors = ConfigLoader::Validate(program->Sample(config, frame));
        if (!errors.empty())
            throw std::invalid_argument("frame " + std::to_string(frame) + ": " +
                                        Explain(errors.front()));
    }
    return result;
}

// --- Conversion -----------------------------------------------------------

// Print a float with the fewest digits that read back to the same float.
double Short(float value) { return std::stod(std::format("{}", value)); }

// Scene clock rate whose per-frame step reproduces the sequence's exactly.
double Rate(double step, double fps) {
    double rate = step * fps;
    for (const double toward : {0.0, std::numeric_limits<double>::infinity()})
        if (rate / fps != step && std::nextafter(rate, toward) / fps == step)
            rate = std::nextafter(rate, toward);
    return rate;
}

Ordered Rotation(const core::SkySettings& sky) {
    return {{"yaw", sky.yaw}, {"pitch", sky.pitch}, {"roll", sky.roll}};
}

Ordered Shutter(const Json& source) {
    Ordered result = {{"angle_deg", source.at("angle")}};
    for (const auto& [from, to] :
         {std::pair{"samples", "samples"}, std::pair{"profile", "profile"},
          std::pair{"readoutFrames", "readout_frames"}, std::pair{"bands", "bands"}})
        if (source.contains(from)) result[to] = source.at(from);
    return result;
}

Ordered Spot(const Json& source) {
    Ordered result;
    for (const auto& [from, to] :
         {std::pair{"radiusM", "radius_M"}, std::pair{"radialSigmaM", "radial_sigma_M"},
          std::pair{"angularSigmaDegrees", "azimuth_sigma_deg"},
          std::pair{"initialAzimuthDegrees", "azimuth_deg"},
          std::pair{"temperatureRatio", "temperature_ratio"}, std::pair{"rotation", "orbit"},
          std::pair{"epochM", "epoch_M"}, std::pair{"envelopeM", "envelope"}})
        if (source.contains(from)) result[to] = source.at(from);
    return result;
}

struct SourceLighting {
    Ordered spots = Ordered::array(), rings = Ordered::array();
    double step = 0;
    bool own_spots = false, own_rings = false;
};

// An absent field inherits; an explicit null clears.
SourceLighting ReadLighting(const Json& entry, SourceLighting result, double root_step_spots,
                            double root_step_rings) {
    result.own_spots = entry.contains("diskSpot") || entry.contains("diskSpots");
    result.own_rings = entry.contains("diskEmission");
    double spot_step = root_step_spots, ring_step = root_step_rings;
    if (result.own_spots) {
        result.spots = Ordered::array();
        spot_step = 0;
        const auto& source = entry.at(entry.contains("diskSpot") ? "diskSpot" : "diskSpots");
        const auto add = [&](const Json& spot) {
            result.spots.push_back(Spot(spot));
            spot_step = spot.at("timePerFrameM").get<double>();
        };
        if (source.is_array())
            for (const auto& spot : source) add(spot);
        else if (!source.is_null())
            add(source);
    }
    if (result.own_rings) {
        result.rings = Ordered::array();
        ring_step = 0;
        if (const auto& source = entry.at("diskEmission"); !source.is_null()) {
            ring_step = source.at("timePerFrameM").get<double>();
            for (const auto& ring : source.at("rings"))
                result.rings.push_back({{"radius_M", ring.at("radiusM")},
                                        {"temperature_ratio", ring.at("temperatureRatioM")}});
        }
    }
    result.step = !result.spots.empty() ? spot_step : !result.rings.empty() ? ring_step : 0;
    return result;
}

Ordered Scaled(const Json& keys, double factor) {
    Ordered result = keys;
    if (factor == 1) return result;
    for (auto& key : result) {
        key[1] = key[1].get<double>() * factor;
        if (key.size() == 3 && key[2].is_array()) {
            key[2][1] = key[2][1].get<double>() * factor;
            key[2][2] = key[2][2].get<double>() * factor;
        }
    }
    return result;
}

void ConvertSequence(const Json& source, const SiriusConfig& base, double base_mass, bool uses_mass,
                     Ordered& scene) {
    const double fps = source.at("fps").get<double>();
    const bool timeline = source.contains("shots");
    const bool base_thin = base.observer.lens_model == "ThinLens";
    Ordered animation = {{"fps", source.at("fps")}};
    const auto root_light = ReadLighting(source, {}, 0, 0);
    const double spot_step = root_light.spots.empty() ? 0 : root_light.step;
    double ring_step = 0;
    if (source.contains("diskEmission"))
        ring_step = source.at("diskEmission").at("timePerFrameM").get<double>();
    if (source.contains("shutter")) scene["camera"]["shutter"] = Shutter(source.at("shutter"));
    if (!root_light.spots.empty()) scene["disk"]["spots"] = root_light.spots;
    if (!root_light.rings.empty()) scene["disk"]["rings"] = root_light.rings;

    double root_rate = root_light.step > 0 ? Rate(root_light.step, fps) : 0;
    const auto convert = [&](const Json& entry) {
        Ordered shot = Ordered::object();
        if (timeline) shot["name"] = entry.at("name");
        shot["frames"] = entry.at("frames");
        const auto light =
            timeline ? ReadLighting(entry, root_light, spot_step, ring_step) : root_light;
        if (timeline && light.step > 0) {
            const double rate = Rate(light.step, fps);
            if (root_rate == 0) root_rate = rate;
            if (rate != root_rate) shot["time_M_per_second"] = rate;
        }
        const double mass =
            uses_mass && entry.contains("mass") ? entry.at("mass").get<double>() : base_mass;
        if (mass != base_mass && base.metric.cosmological_constant != 0)
            throw std::invalid_argument(
                "animation.shots: a per-shot mass cannot be combined with "
                "a cosmological constant (example: one mass per scene)");
        const std::string lens = entry.contains("lensModel")
                                     ? entry.at("lensModel").get<std::string>()
                                     : base.observer.lens_model;
        const bool thin = lens == "ThinLens";
        Ordered tracks = Ordered::object();
        for (const auto& [name, keys] : entry.at("tracks").items()) {
            const auto property =
                std::ranges::find(kProperties, std::string_view{name}, &Property::track);
            if (property == std::end(kProperties))
                throw std::invalid_argument("animation.tracks: no scene property for " + name);
            // Lengths become multiples of M. The thin-lens pupil is a coordinate
            // length, set by the f-number, so it rescales the other way.
            const double factor = name == "distance" || name == "focusDistance" ? 1 / mass
                                  : name == "aperture" && thin                  ? mass
                                                                                : 1;
            tracks[std::string(property->path)] = Scaled(keys, factor);
        }
        // Hold a still value where this shot's mass or lens changes its scene form.
        const auto hold = [&](std::string_view path, double wanted, double written) {
            if (wanted != written && !tracks.contains(std::string(path)))
                tracks[std::string(path)] = Ordered::array({Ordered::array({0, wanted})});
        };
        hold("camera.position.radius_M", base.observer.distance / mass,
             base.observer.distance / base_mass);
        if (thin) {
            const auto& observer = base.observer;
            hold("camera.lens.focus_distance_M", Short(observer.focus_distance) / mass,
                 base_thin ? Short(observer.focus_distance) / base_mass
                           : Short(observer.focus_distance));
            hold("camera.lens.f_number", Short(observer.aperture) * mass,
                 base_thin ? Short(observer.aperture) * base_mass : Short(observer.aperture));
        }
        Ordered change = Ordered::object();
        if (timeline) {
            if (entry.contains("spin")) change["spacetime"]["spin"] = entry.at("spin");
            if (entry.contains("diskOuterM"))
                change["disk"]["outer_radius_M"] = entry.at("diskOuterM");
            if (light.own_spots) change["disk"]["spots"] = light.spots;
            if (light.own_rings) change["disk"]["rings"] = light.rings;
            if (entry.contains("lensModel")) change["camera"]["lens"]["type"] = lens;
            if (entry.contains("shutter"))
                change["camera"]["shutter"] =
                    entry.at("shutter").is_null() ? Ordered(nullptr) : Shutter(entry.at("shutter"));
        }
        if (!change.empty()) shot["override"] = std::move(change);
        shot["tracks"] = std::move(tracks);
        return shot;
    };

    if (timeline) {
        Ordered shots = Ordered::array();
        for (const auto& entry : source.at("shots")) shots.push_back(convert(entry));
        if (root_rate > 0) animation["time_M_per_second"] = root_rate;
        animation["shots"] = std::move(shots);
    } else {
        const auto shot = convert(source);
        if (root_rate > 0) animation["time_M_per_second"] = root_rate;
        animation["frames"] = shot.at("frames");
        animation["tracks"] = shot.at("tracks");
    }
    scene["animation"] = std::move(animation);
}

ConvertedScene Convert(const SiriusConfig& base, std::optional<std::string_view> sequence) {
    ConvertedScene result;
    const auto id = core::ParseMetricName(base.metric.name);
    if (!id) throw std::invalid_argument("spacetime.metric: unknown (example: \"Kerr\")");
    if (const auto errors = ConfigLoader::Validate(base); !errors.empty())
        throw std::invalid_argument(Explain(errors.front()));
    const bool uses_mass = core::MetricUsesMass(*id);
    const double mass = uses_mass ? base.metric.mass : 1.0;
    const auto& observer = base.observer;
    const auto& post = base.postprocess;

    Ordered scene = {{"format", "sirius-scene"}, {"version", kSceneVersion}};
    Ordered space = {{"metric", base.metric.name}};
    if (base.metric.spin != 0) space["spin"] = base.metric.spin;
    if (base.metric.charge != 0) space["charge"] = base.metric.charge;
    if (base.metric.cosmological_constant != 0)
        space["lambda_per_M2"] = base.metric.cosmological_constant * mass * mass;
    if (*id == core::MetricId::MorrisThorne) {
        space["throat_radius_M"] = base.metric.throat_radius;
        space["wormhole_topology"] = base.metric.wormhole_topology;
    }
    if (*id == core::MetricId::Alcubierre) {
        space["warp_velocity_c"] = base.metric.warp_velocity;
        space["bubble_radius_M"] = base.metric.bubble_radius;
        space["bubble_sigma_per_M"] = base.metric.bubble_sigma;
    }
    scene["spacetime"] = std::move(space);

    if (!base.disk_enabled) {
        scene["disk"] = nullptr;
    } else {
        const bool shakura = base.metric.temperature_model == "ShakuraSunyaev" ||
                             base.metric.temperature_model == "SS";
        Ordered disk = {{"model", shakura ? "shakura-sunyaev-1" : "novikov-thorne-1"},
                        {"outer_radius_M", Short(base.metric.disk_outer_m)},
                        {"peak_temperature_K", Short(base.metric.disk_temperature)},
                        {"doppler_beaming", base.doppler_beaming}};
        if (const auto& volume = base.volumetric; volume.enabled)
            disk["atmosphere"] = {{"h_over_r", Short(volume.h_over_r)},
                                  {"h_power", Short(volume.h_power)},
                                  {"tau_midplane", Short(volume.tau_midplane)},
                                  {"samples", volume.samples},
                                  {"turbulence", volume.enable_turbulence}};
        scene["disk"] = std::move(disk);
    }

    Ordered sky = {{"gain", observer.sky.gain}};
    // A configuration's path starts at the working folder, not at the scene.
    std::vector<fs::path> roots;
    if (!base.sky_file.empty()) {
        const auto file = fs::absolute(base.sky_file).lexically_normal();
        roots.push_back(file.parent_path());
        sky["file"] = file.string();
        result.notes.push_back("sky.file must stay in the scene folder or an allowed folder");
    }
    if (observer.sky.Rotated()) sky["rotation_deg"] = Rotation(observer.sky);
    if (observer.opposite_sky.Active())
        sky["opposite"] = {{"gain", observer.opposite_sky.gain},
                           {"rotation_deg", Rotation(observer.opposite_sky)}};
    if (base.point_starfield) {
        const auto& stars = base.point_starfield_config;
        sky["stars"] = {{"count", stars.star_count},
                        {"seed", stars.seed},
                        {"min_distance_pc", stars.min_distance_pc},
                        {"max_distance_pc", stars.max_distance_pc},
                        {"brightness_scale", stars.brightness_scale}};
    }
    scene["sky"] = std::move(sky);

    Ordered camera = {{"position",
                       {{"radius_M", observer.distance / mass},
                        {"inclination_deg", observer.inclination},
                        {"azimuth_deg", observer.azimuth}}},
                      {"roll_deg", observer.camera_roll}};
    if (observer.camera_beta_right != 0 || observer.camera_beta_up != 0 ||
        observer.camera_beta_forward != 0)
        camera["velocity_c"] = {{"right", observer.camera_beta_right},
                                {"up", observer.camera_beta_up},
                                {"forward", observer.camera_beta_forward}};
    camera["lens"] = {{"type", observer.lens_model}, {"fov_deg", observer.fov}};
    if (observer.lens_model == "ThinLens") {
        camera["lens"]["focal_length_mm"] = Short(observer.focal_length);
        camera["lens"]["f_number"] = Short(observer.aperture) * mass;
        camera["lens"]["focus_distance_M"] = Short(observer.focus_distance) / mass;
    }
    scene["camera"] = std::move(camera);

    Ordered look = {{"color_mode", base.color_mode},
                    {"exposure", Short(post.exposure)},
                    {"contrast", Short(post.contrast)},
                    {"saturation", Short(post.saturation)},
                    {"tonemapper", post.tonemapper}};
    if (post.enable_bloom)
        look["bloom"] = {{"intensity", Short(post.bloom_intensity)},
                         {"threshold", Short(post.bloom_threshold)}};
    else
        look["bloom"] = nullptr;
    if (base.film.enabled) {
        Ordered film = {{"preset", base.film.preset}};
        if (base.film.grain_intensity) film["grain"] = Short(*base.film.grain_intensity);
        if (base.film.halation_strength) film["halation"] = Short(*base.film.halation_strength);
        if (base.film.vignette_strength) film["vignette"] = Short(*base.film.vignette_strength);
        look["film"] = std::move(film);
    }
    scene["look"] = std::move(look);
    scene["output"] = {{"size", {base.render.width, base.render.height}},
                       {"samples", base.render.samples_per_pixel},
                       {"ray_bundles", base.ray_bundles}};

    if (sequence) {
        // Accept only a sequence the renderer itself accepts.
        std::istringstream input{std::string(*sequence)};
        const auto program = CameraSequence::Read(input, base.metric.disk_outer_m);
        if (!program) throw std::invalid_argument("sequence: " + program.error());
        const auto source = Json::parse(*sequence);
        const auto has_mass = [](const Json& shot) { return shot.contains("mass"); };
        if (!uses_mass && source.contains("shots") &&
            std::any_of(source.at("shots").begin(), source.at("shots").end(), has_mass))
            throw std::invalid_argument(
                "sequence: a shot mass needs a metric with a mass (example: \"Kerr\")");
        const auto lit = [](const Json& entry) {
            for (const char* key : {"diskSpot", "diskSpots", "diskEmission"})
                if (entry.contains(key) && !entry.at(key).is_null()) return true;
            return false;
        };
        if (!base.disk_enabled && (lit(source) || (source.contains("shots") &&
                                                   std::any_of(source.at("shots").begin(),
                                                               source.at("shots").end(), lit))))
            throw std::invalid_argument(
                "disk: the sequence heats a disk that is disabled (example: \"disk\": {})");
        ConvertSequence(source, base, mass, uses_mass, scene);
    }

    result.notes.push_back("output.path is not converted; add one or pass -o");
    if (base.backend.preferred != "auto" || base.render.thread_count != 0 ||
        base.render.tile_size != 64)
        result.notes.push_back("backend, thread count and tile size stay in the configuration");
    if (mass != 1) result.notes.push_back(std::format("lengths were divided by the mass {}", mass));
    result.text = scene.dump(2) + "\n";
    // A converted scene must load.
    if (const auto loaded = ParseScene(result.text, fs::current_path(), {std::move(roots)});
        !loaded)
        throw std::invalid_argument("converted scene does not load: " + loaded.error());
    return result;
}

}  // namespace

std::expected<LoadedScene, std::string> ParseScene(std::string_view text, const fs::path& directory,
                                                   const SceneOptions& options) {
    try {
        // Reject duplicate fields before the JSON library collapses them.
        std::vector<std::set<std::string>> names;
        const auto check = [&](int, Json::parse_event_t event, Json& item) {
            if (event == Json::parse_event_t::object_start) names.emplace_back();
            if (event == Json::parse_event_t::object_end) names.pop_back();
            if (event == Json::parse_event_t::key &&
                !names.back().insert(item.get<std::string>()).second)
                Reject(item.get<std::string>(), "field appears twice in one object",
                       "keep one of them");
            return true;
        };
        // The last argument admits // and /* */ comments.
        const auto document = Json::parse(text.begin(), text.end(), check, true, true);
        return Build(document, directory, options);
    } catch (const Json::parse_error& error) {
        return std::unexpected(std::string("scene: not valid JSON: ") + error.what());
    } catch (const std::exception& error) {
        return std::unexpected(std::string(error.what()));
    }
}

std::expected<LoadedScene, std::string> LoadScene(const fs::path& file,
                                                  const SceneOptions& options) {
    const auto fail = [&](const std::string& problem) {
        return std::unexpected(file.string() + ": " + problem);
    };
    std::error_code error;
    if (!fs::is_regular_file(file, error)) return fail("no such scene file");
    const auto size = fs::file_size(file, error);
    if (error || size > kMaxSceneBytes) return fail("a scene file is at most 8 MiB");
    std::ifstream input(file, std::ios::binary);
    if (!input) return fail("cannot open");
    const std::string text{std::istreambuf_iterator<char>(input), {}};
    auto result = ParseScene(text, fs::absolute(file).parent_path(), options);
    if (!result) return fail(result.error());
    return result;
}

void ApplyScene(const LoadedScene& scene, SiriusConfig& config) {
    const auto backend = config.backend;
    const int tile = config.render.tile_size;
    const int threads = config.render.thread_count;
    config = scene.config;
    config.backend = backend;
    config.render.tile_size = tile;
    config.render.thread_count = threads;
}

std::expected<ConvertedScene, std::string> ConvertToScene(
    const SiriusConfig& base, std::optional<std::string_view> sequence) {
    try {
        return Convert(base, sequence);
    } catch (const std::exception& error) {
        return std::unexpected(std::string(error.what()));
    }
}

}  // namespace sirius::app::scene
