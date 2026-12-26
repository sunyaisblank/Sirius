#include "sirius/app/scene/scene_file.h"

#include "sirius/app/cli/camera_sequence.h"

#include <gtest/gtest.h>

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iterator>
#include <sstream>
#include <string>

namespace sirius::app::test {
namespace {

namespace fs = std::filesystem;
using scene::LoadedScene;

fs::path Folder() { return fs::temp_directory_path() / "sirius-scene-test"; }

// A scene made of the identity header and the given members.
auto Parse(const std::string& members) {
    return scene::ParseScene(R"({"format": "sirius-scene", "version": 1)" +
                                 (members.empty() ? "" : ", " + members) + "}",
                             Folder());
}

CameraSequence Program(const std::string& text, double outer_m) {
    std::istringstream input(text);
    auto program = CameraSequence::Read(input, outer_m);
    EXPECT_TRUE(program) << (program ? "" : program.error());
    return std::move(*program);
}

void ExpectError(const std::string& members, std::initializer_list<const char*> parts) {
    const auto loaded = Parse(members);
    ASSERT_FALSE(loaded) << members;
    for (const char* part : parts)
        EXPECT_NE(loaded.error().find(part), std::string::npos) << loaded.error();
}

}  // namespace

// A change of a program default must not silently change a version 1 scene.
TEST(SceneFile, MinimalSceneIsTheVersionOneDefaults) {
    const auto loaded = Parse("");
    ASSERT_TRUE(loaded) << loaded.error();
    EXPECT_FALSE(loaded->sequence);
    EXPECT_EQ(nlohmann::json(loaded->config), nlohmann::json(SiriusConfig::Defaults()));
}

TEST(SceneFile, ErrorsNameTheFieldTheProblemAndAnExample) {
    ExpectError(R"("camera": {"position": {"radius_m": 30}})",
                {"camera.position.radius_m", "did you mean radius_M", "example"});
    ExpectError(R"("output": {"samples": 4.5})", {"output.samples", "whole number", "example"});
    ExpectError(R"("spacetime": {"metric": "Kerr", "spin": 2})", {"spacetime.spin", "example"});
    ExpectError(R"("look": {"exposure": 1, "exposure": 2})", {"exposure", "twice"});
    ExpectError(R"("objects": [])", {"objects", "not supported", "example"});
    ExpectError(R"("lights": null)", {"lights", "not supported"});
    ExpectError(R"("sky": {"file": "sky.exr", "stars": {"count": 10}})", {"sky.file", "example"});
    ExpectError(R"("animation": {"fps": 24, "frames": 2,
                    "tracks": {"camera.position.radius": [[0, 30]]}})",
                {"animation.tracks", "camera.position.radius_M"});
    const auto newer = scene::ParseScene(R"({"format": "sirius-scene", "version": 2})", Folder());
    ASSERT_FALSE(newer);
    EXPECT_NE(newer.error().find("version 2"), std::string::npos) << newer.error();
}

TEST(SceneFile, CommentsAreAccepted) {
    const auto loaded = Parse("/* shot */ \"look\": {\"exposure\": 2} // brighter\n");
    ASSERT_TRUE(loaded) << loaded.error();
    EXPECT_EQ(loaded->config.postprocess.exposure, 2.0f);
}

TEST(SceneFile, PathsStayInsideAllowedFolders) {
    ExpectError(R"("output": {"path": "../escape.png"})", {"output.path", "outside"});
    ExpectError(R"("sky": {"file": "a/../../sky.exr"})", {"sky.file", "outside"});
    const auto inside = Parse(R"("output": {"path": "shots/a.png"})");
    ASSERT_TRUE(inside) << inside.error();
    EXPECT_EQ(fs::path(inside->config.render.output_path),
              (fs::absolute(Folder()) / "shots" / "a.png").lexically_normal());
    const auto allowed = scene::ParseScene(
        R"({"format": "sirius-scene", "version": 1, "output": {"path": "../escape.png"}})",
        Folder(), {{fs::temp_directory_path()}});
    EXPECT_TRUE(allowed) << allowed.error();
}

TEST(SceneFile, SkyFileIsRelativeToTheSceneAndSurvivesConversion) {
    const auto loaded = Parse(R"("sky": {"file": "sky/chosen.exr"})");
    ASSERT_TRUE(loaded) << loaded.error();
    EXPECT_EQ(fs::path(loaded->config.sky_file),
              (fs::absolute(Folder()) / "sky" / "chosen.exr").lexically_normal());
    EXPECT_TRUE(Parse(R"("sky": {"gain": 1})")->config.sky_file.empty());
    const auto converted = scene::ConvertToScene(loaded->config);
    ASSERT_TRUE(converted) << converted.error();
    const auto again = scene::ParseScene(converted->text, Folder());
    ASSERT_TRUE(again) << again.error();
    EXPECT_EQ(again->config.sky_file, loaded->config.sky_file);
}

TEST(SceneFile, FrameRateDoesNotChangeTheSceneClock) {
    for (const int fps : {24, 48}) {
        const auto loaded = Parse(
            R"("disk": {"spots": [{"radius_M": 8, "radial_sigma_M": 1, "azimuth_sigma_deg": 20,
                "azimuth_deg": 0, "temperature_ratio": 2}]},
               "animation": {"time_M_per_second": 24, "frames": 100, "fps": )" +
            std::to_string(fps) + "}");
        ASSERT_TRUE(loaded) << loaded.error();
        ASSERT_TRUE(loaded->sequence);
        // One second of film is 24 M of emission time at either frame rate.
        EXPECT_DOUBLE_EQ(Program(*loaded->sequence, 20).ObserverTime(fps), 24);
    }
}

TEST(SceneFile, RealTimeUsesTheSolarMass) {
    const auto loaded = Parse(R"("spacetime": {"mass_solar": 1e8},
        "animation": {"fps": 24, "frames": 2, "time_M_per_second": "real"})");
    ASSERT_TRUE(loaded) << loaded.error();
    // G M_sun / c^3 = 4.925490947 microseconds.
    EXPECT_NEAR(*loaded->seconds_per_m, 492.5490947, 1e-6);
    EXPECT_NEAR(*loaded->time_m_per_second, 1 / 492.5490947, 1e-11);
}

TEST(SceneFile, StillWithRingsBecomesOneFrame) {
    const auto loaded =
        Parse(R"("disk": {"rings": [{"radius_M": 10, "temperature_ratio": [[0, 1.2]]}]})");
    ASSERT_TRUE(loaded) << loaded.error();
    ASSERT_TRUE(loaded->sequence);
    const auto program = Program(*loaded->sequence, 20);
    EXPECT_EQ(program.Frames(), 1);
    EXPECT_TRUE(program.DiskEmission());
    EXPECT_NE(loaded->config.render.output_path.find("{frame}"), std::string::npos);
}

TEST(SceneFile, ApplyingKeepsMachineSettings) {
    const auto loaded = Parse(R"("output": {"size": [640, 360]})");
    ASSERT_TRUE(loaded) << loaded.error();
    SiriusConfig config;
    config.backend.preferred = "cpu";
    config.render.thread_count = 3;
    config.render.tile_size = 32;
    config.observer.azimuth = 45;
    scene::ApplyScene(*loaded, config);
    EXPECT_EQ(config.backend.preferred, "cpu");
    EXPECT_EQ(config.render.thread_count, 3);
    EXPECT_EQ(config.render.tile_size, 32);
    EXPECT_EQ(config.render.width, 640);
    EXPECT_EQ(config.observer.azimuth, 0);
}

TEST(SceneFile, ConversionExpressesLengthsInM) {
    SiriusConfig base;
    base.metric.mass = 2;
    base.observer.distance = 60;
    base.observer.lens_model = "ThinLens";
    base.observer.focus_distance = 40;
    const auto converted = scene::ConvertToScene(base);
    ASSERT_TRUE(converted) << converted.error();
    const auto loaded = scene::ParseScene(converted->text, Folder());
    ASSERT_TRUE(loaded) << loaded.error();
    EXPECT_EQ(loaded->config.metric.mass, 1);
    EXPECT_EQ(loaded->config.observer.distance, 30);
    EXPECT_EQ(loaded->config.observer.focus_distance, 20.0f);
    // The pupil radius (f/50)/(2N) is a coordinate length; halving it needs 2N.
    EXPECT_EQ(loaded->config.observer.aperture, 5.6f);
}

TEST(SceneFile, ConvertedSequencesSampleTheSameFrames) {
    SiriusConfig base;
    base.metric.name = "Kerr";
    base.metric.spin = 0.9;
    for (const char* name :
         {"kerr-orbit.json", "kerr-match-cuts.json", "kerr-relight.json", "timeline.json"}) {
        SCOPED_TRACE(name);
        std::ifstream file(fs::path(SIRIUS_SCENE_DIR) / name);
        const std::string text{std::istreambuf_iterator<char>(file), {}};
        ASSERT_FALSE(text.empty());
        const auto converted = scene::ConvertToScene(base, text);
        ASSERT_TRUE(converted) << converted.error();
        const auto loaded = scene::ParseScene(converted->text, Folder());
        ASSERT_TRUE(loaded) << loaded.error();
        ASSERT_TRUE(loaded->sequence);
        const auto before = Program(text, base.metric.disk_outer_m);
        const auto after = Program(*loaded->sequence, loaded->config.metric.disk_outer_m);
        ASSERT_EQ(before.Frames(), after.Frames());
        EXPECT_EQ(before.Fps(), after.Fps());
        for (int frame = 0; frame < before.Frames(); ++frame) {
            SCOPED_TRACE(frame);
            const auto old = before.Sample(base, frame);
            const auto now = after.Sample(loaded->config, frame);
            // The scene measures length in M, so compare distance over mass.
            EXPECT_DOUBLE_EQ(now.observer.distance, old.observer.distance / old.metric.mass);
            EXPECT_DOUBLE_EQ(now.observer.azimuth, old.observer.azimuth);
            EXPECT_DOUBLE_EQ(now.observer.inclination, old.observer.inclination);
            EXPECT_DOUBLE_EQ(now.observer.fov, old.observer.fov);
            EXPECT_EQ(now.observer.lens_model, old.observer.lens_model);
            EXPECT_EQ(now.metric.spin, old.metric.spin);
            EXPECT_EQ(now.metric.disk_outer_m, old.metric.disk_outer_m);
            EXPECT_DOUBLE_EQ(after.ObserverTime(frame), before.ObserverTime(frame));
            EXPECT_EQ(after.DiskSpots(frame).size(), before.DiskSpots(frame).size());
            EXPECT_EQ(after.DiskEmission(frame).has_value(),
                      before.DiskEmission(frame).has_value());
            EXPECT_EQ(after.ShotAt(frame).shutter.samples, before.ShotAt(frame).shutter.samples);
            EXPECT_EQ(after.ShotAt(frame).shutter.angle, before.ShotAt(frame).shutter.angle);
        }
    }
}

TEST(SceneFile, ShippedExamplesLoad) {
    int scenes = 0;
    for (const auto& entry : fs::directory_iterator(SIRIUS_SCENE_DIR)) {
        if (!entry.path().filename().string().ends_with(".sirius.json")) continue;
        const auto loaded = scene::LoadScene(entry.path());
        EXPECT_TRUE(loaded) << loaded.error();
        ++scenes;
    }
    EXPECT_GE(scenes, 3);
}

}  // namespace sirius::app::test
