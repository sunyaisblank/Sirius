#include "sirius/app/cli/camera_sequence.h"

#include "sirius/app/config/config_loader.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <numbers>
#include <sstream>
#include <string_view>

namespace sirius::app::test {

TEST(CameraSequence, ShotLightingInheritsClearsAndRestoresIndependentSources) {
    auto doc = nlohmann::json::parse(R"({"fps":24,
        "diskSpot":{"timePerFrameM":2,"radiusM":25,"temperatureRatio":2,
            "radialSigmaM":1,"angularSigmaDegrees":20,"initialAzimuthDegrees":90},
        "diskEmission":{"timePerFrameM":2,"rings":[{"radiusM":13,"temperatureRatioM":[[0,1]]}]},
        "shots":[
            {"name":"steady","frames":1,"diskOuterM":15,"diskSpot":null,"diskEmission":null,
             "tracks":{"azimuth":[[0,0]]}},
            {"name":"both","frames":1,"diskOuterM":32,"tracks":{"azimuth":[[0,0]]}},
            {"name":"local","frames":1,"diskEmission":null,"tracks":{"diskFrame":[[0,5]]}},
            {"name":"rings","frames":1,"diskOuterM":15,"diskSpots":null,"tracks":{"azimuth":[[0,0]]}},
            {"name":"again","frames":1,"diskOuterM":32,"tracks":{"azimuth":[[0,0]]}}]})");
    auto spot = doc["diskSpot"];
    spot["timePerFrameM"] = 3;
    spot["radiusM"] = 8;
    auto& shots = doc["shots"];
    shots[2]["diskSpots"] = nlohmann::json::array({spot});
    const auto parse = [&] {
        std::istringstream input(doc.dump());
        return CameraSequence::Read(input);
    };
    const auto seq = parse();
    ASSERT_TRUE(seq) << seq.error();
    EXPECT_TRUE(seq->MixedDiskClocks());
    EXPECT_TRUE(seq->DiskSpots(0).empty());
    EXPECT_FALSE(seq->DiskEmission(0));
    EXPECT_EQ(seq->DiskSpots(1).size(), 1u);
    EXPECT_TRUE(seq->DiskEmission(1));
    EXPECT_DOUBLE_EQ(seq->ObserverTime(1), 2);
    EXPECT_DOUBLE_EQ(seq->ObserverTime(2), 15);
    EXPECT_FALSE(seq->DiskEmission(2));
    EXPECT_TRUE(seq->DiskSpots(3).empty());
    EXPECT_EQ(&seq->DiskEmission(3), &seq->DiskEmission(1));
    EXPECT_EQ(&seq->DiskSpots(4), &seq->DiskSpots(1));
    EXPECT_DOUBLE_EQ(seq->ObserverTime(4), 8);
    shots[2].erase("diskEmission");
    EXPECT_FALSE(parse());
    shots[2]["diskEmission"] = nullptr;
    shots[2]["diskSpot"] = nullptr;
    EXPECT_FALSE(parse());
    shots[2].erase("diskSpot");
    shots[0]["tracks"]["diskFrame"] = {{0, 1}};
    EXPECT_FALSE(parse());
    shots[0]["tracks"].erase("diskFrame");
    shots[4]["diskOuterM"] = 20;
    EXPECT_FALSE(parse());
}

TEST(CameraSequence, OuterDiskClockUsesTheConfiguredAnnulus) {
    const auto parse = [](double outer) {
        std::istringstream source(R"({"frames":2,"fps":24,"tracks":{"azimuth":[[0,30]]},
            "diskSpot":{"timePerFrameM":1,"radiusM":25,"temperatureRatio":2,
            "radialSigmaM":1,"angularSigmaDegrees":20,"initialAzimuthDegrees":90},
            "diskEmission":{"timePerFrameM":1,"rings":[
              {"radiusM":30,"temperatureRatioM":[[0,1],[1,2]]}]}})");
        return CameraSequence::Read(source, outer);
    };
    EXPECT_FALSE(parse(20));
    EXPECT_FALSE(parse(29));
    const auto program = parse(30);
    ASSERT_TRUE(program) << program.error();
    const auto& spot = program->DiskSpots().front();
    EXPECT_FALSE(spot.Frequency(.7, 25));
    EXPECT_TRUE(spot.Frequency(.7, 30));
}

TEST(CameraSequence, RollingShutterOffsetsAndLimits) {
    std::istringstream input(
        R"({"frames":3,"fps":24,"shutter":{"angle":180,"bands":3,"readoutFrames":0.75,"profile":[[0.25,1],[0.75,3]]},"tracks":{"shutterAngle":[[0,0],[1,180]],"diskTemperature":[[0,4000],[2,6000]]}})");
    const auto seq = CameraSequence::Read(input);
    ASSERT_TRUE(seq) << seq.error();
    auto scan = seq->ShotAt(1).shutter;
    EXPECT_EQ(scan.PoseCount(), 6);
    EXPECT_DOUBLE_EQ(scan.Offset(0), -.375);
    EXPECT_DOUBLE_EQ(scan.Offset(5), .375);
    EXPECT_EQ(seq->SampleShutter(SiriusConfig::Defaults(), 1, 0).metric.disk_temperature, 4625);
    scan.readout_frames = -.75;
    EXPECT_DOUBLE_EQ(scan.Offset(0), .125);
    EXPECT_EQ(seq->ShotAt(0).shutter.PoseCount(), 3);
    EXPECT_DOUBLE_EQ(seq->ShotAt(0).shutter.Offset(2), .25);
    for (const char* bad :
         {R"("bands":1,"readoutFrames":1)", R"("bands":2,"readoutFrames":0)",
          R"("bands":2,"readoutFrames":-1.1)", R"("bands":2049,"readoutFrames":1)", R"("bands":3)",
          R"("readoutFrames":1)"}) {
        std::istringstream invalid(
            std::string(R"({"frames":3,"fps":24,"shutter":{"angle":180,"samples":2,)") + bad +
            R"(},"tracks":{"fov":[[0,50]]}})");
        EXPECT_FALSE(CameraSequence::Read(invalid)) << bad;
    }
}

TEST(CameraSequence, ScanReversalUsesPlaybackTimeAndRestoresShotDefaults) {
    std::istringstream source(R"({"fps":24,"shutter":{"angle":180,"bands":3,
        "readoutFrames":0.75,"profile":[[0.25,1],[0.75,3]]},
        "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                    "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
        "shots":[{"name":"reverse","frames":5,"tracks":{
        "readoutFrames":[[0,1],[4,-1]],"shutterBands":[[0,2],[2,4,"hold"]],
        "sceneFrame":[[0,4],[4,0]],"cameraFrame":[[0,0],[4,8]],
        "azimuth":[[0,0],[8,80]]}},
        {"name":"cut","frames":1,"tracks":{"distance":[[0,30]]}}]})");
    const auto seq = CameraSequence::Read(source);
    ASSERT_TRUE(seq) << seq.error();
    const auto down = seq->ShotAt(1).shutter;
    EXPECT_EQ(down.PoseCount(), 4);
    EXPECT_DOUBLE_EQ(down.Offset(0), -.25);
    const auto global = seq->ShotAt(2).shutter;
    EXPECT_EQ(global.PoseCount(), 2);
    EXPECT_EQ(global.bands, 1);
    ASSERT_TRUE(global.profile);
    EXPECT_EQ(global.profile->at(1).weight, 3);
    const auto up = seq->ShotAt(3).shutter;
    EXPECT_EQ(up.PoseCount(), 8);
    EXPECT_DOUBLE_EQ(up.Offset(0), .0625);
    EXPECT_DOUBLE_EQ(up.Offset(7), -.0625);
    CameraSequence::PoseTiming times;
    const auto pose = seq->SampleShutter(SiriusConfig::Defaults(), 3, 0, &times);
    EXPECT_DOUBLE_EQ(times.scene_frame, .9375);
    EXPECT_DOUBLE_EQ(times.camera_frame, 6.125);
    EXPECT_DOUBLE_EQ(times.observer_time_m, 3.75);
    EXPECT_DOUBLE_EQ(pose.observer.azimuth, 61.25);
    EXPECT_EQ(seq->ObserverTime(3, 0), times.observer_time_m);
    const auto cut = seq->ShotAt(5).shutter;
    EXPECT_EQ(cut.bands, 3);
    EXPECT_EQ(cut.readout_frames, .75);
}

TEST(CameraSequence, ScanTracksValidateJointPoseBudgetAtEveryCountChange) {
    auto program = nlohmann::json::parse(R"({"fps":24,"frames":100000000,
        "shutter":{"angle":90,"samples":2,"bands":4,"readoutFrames":1},
        "tracks":{"shutterBands":[[0,2048],[5,2]],"shutterSamples":[[0,2],[5,2048]]}})");
    auto read = [&] {
        std::istringstream source(program.dump());
        return CameraSequence::Read(source);
    };
    const auto sequence = read();
    ASSERT_TRUE(sequence) << sequence.error();
    EXPECT_EQ(sequence->ShotAt(4).shutter.PoseCount(), 4096);
    EXPECT_EQ(sequence->ShotAt(5).shutter.PoseCount(), 4096);
    for (const char* invalid :
         {R"({"shutterBands":[[0,2048],[6,2]],"shutterSamples":[[0,2],[5,2048]]})",
          R"({"shutterBands":[[0,2],[3,2048]],"shutterSamples":[[0,2048],[5,2]]})",
          R"({"shutterBands":[[0,1]]})", R"({"shutterBands":[[0,2.5]]})",
          R"({"shutterBands":[[0,4,"linear"]]})", R"({"readoutFrames":[[0,-1.1]]})",
          R"({"readoutFrames":[[0,0,["bezier",0,1.1]],[5,1]]})"}) {
        program["tracks"] = nlohmann::json::parse(invalid);
        EXPECT_FALSE(read()) << invalid;
    }
    program["shutter"]["angle"] = 0;
    program["shutter"]["samples"] = 1;
    program["tracks"] = nlohmann::json::parse(R"({"readoutFrames":[[0,0],[1,-1]]})");
    const auto instant = read();
    ASSERT_TRUE(instant) << instant.error();
    EXPECT_EQ(instant->ShotAt(0).shutter.PoseCount(), 1);
    EXPECT_EQ(instant->ShotAt(1).shutter.PoseCount(), 4);
    program.erase("shutter");
    EXPECT_FALSE(read());
    program["tracks"] = nlohmann::json::parse(R"({"shutterBands":[[0,2]]})");
    EXPECT_FALSE(read());
}

TEST(CameraSequence, ThermalAndAtmosphereCurvesSampleEveryPhaseAndResetAtCuts) {
    std::istringstream input(R"({"fps":24,"shutter":{"angle":360,"samples":2},"shots":[
        {"name":"flare","frames":3,"tracks":{"diskTemperature":[[0,3000],[2,11000]],
        "hOverR":[[0,0.05],[2,0.25]],"hPower":[[0,-1],[2,1]],
        "tauMidplane":[[0,0,"hold"],[1,2],[2,6]]}},
        {"name":"return","frames":1,"tracks":{"fov":[[0,44]]}}]})");
    const auto seq = CameraSequence::Read(input);
    ASSERT_TRUE(seq) << seq.error();
    EXPECT_TRUE(seq->AnimatesTemperature());
    EXPECT_TRUE(seq->AnimatesAtmosphere());
    auto base = SiriusConfig::Defaults();
    base.volumetric.enabled = true;
    const auto frame = seq->Sample(base, 1);
    EXPECT_EQ(frame.metric.disk_temperature, 7000);
    for (int i = 0; i < 2; ++i) {
        const auto pose = seq->SampleShutter(frame, 1, i);
        EXPECT_EQ(pose.metric.disk_temperature, i ? 8000 : 6000);
        EXPECT_FLOAT_EQ(pose.volumetric.h_over_r, i ? .175f : .125f);
        EXPECT_FLOAT_EQ(pose.volumetric.h_power, i ? .25f : -.25f);
        EXPECT_EQ(pose.volumetric.tau_midplane, i ? 3 : 0);
        EXPECT_EQ(seq->SampleShutter(base, 3, i).metric.disk_temperature,
                  base.metric.disk_temperature);
        EXPECT_EQ(seq->SampleShutter(base, 3, i).volumetric.tau_midplane,
                  base.volumetric.tau_midplane);
    }
}

TEST(CameraSequence, SpatialSamplingUsesFrameCentreAndResetsAtCuts) {
    std::istringstream source(R"({"fps":24,"shutter":{"angle":360,"profile":[[0.1,1],[0.9,3]]},
        "shots":[{"name":"move","frames":3,"tracks":{"samplesPerPixel":[[0,1],[1,7,"hold"],[2,4096]],
        "azimuth":[[0,0],[2,20]]}},{"name":"cut","frames":1,"shutter":null,"tracks":{"fov":[[0,50]]}}]})");
    const auto seq = CameraSequence::Read(source);
    ASSERT_TRUE(seq) << seq.error();
    auto base = SiriusConfig::Defaults();
    base.render.samples_per_pixel = 5;
    EXPECT_EQ(seq->Sample(base, 0).render.samples_per_pixel, 1);
    EXPECT_EQ(seq->Sample(base, 1).render.samples_per_pixel, 7);
    EXPECT_EQ(seq->Sample(base, 2).render.samples_per_pixel, 4096);
    EXPECT_EQ(seq->Sample(base, 3).render.samples_per_pixel, 5);
    for (int i = 0; i < 2; ++i) {
        const auto pose = seq->SampleShutter(base, 1, i);
        EXPECT_EQ(pose.render.samples_per_pixel, 7);
        EXPECT_NEAR(pose.observer.azimuth, i ? 14 : 6, 1e-6);
    }
    for (const auto* keys : {"[[0,0]]", "[[0,4097]]", "[[0,1.5]]", "[[0,true]]",
                             R"([[0,3,"linear"],[1,5]])", R"([[0,3,"smooth"],[1,5]])"}) {
        std::istringstream bad(std::string(R"({"fps":24,"frames":2,"tracks":{"samplesPerPixel":)") +
                               keys + "}}");
        EXPECT_FALSE(CameraSequence::Read(bad)) << keys;
    }
}

TEST(CameraSequence, UnwrappedFilmRollSamplesShutterAndResetsAtCuts) {
    std::istringstream source(R"({"fps":24,"shutter":{"angle":360,"samples":2},"shots":[
        {"name":"turn","frames":3,"tracks":{"cameraRoll":[[0,0],[2,720]]}},
        {"name":"cut","frames":2,"tracks":{"azimuth":[[0,0]]}}]})");
    const auto seq = CameraSequence::Read(source);
    ASSERT_TRUE(seq) << seq.error();
    auto config = SiriusConfig::Defaults();
    config.observer.camera_roll = -45;
    const auto sample = seq->SampleShutter(config, 1, 1);
    EXPECT_EQ(sample.observer.camera_roll, 450);
    EXPECT_EQ(seq->SampleShutter(config, 1, 0).observer.camera_roll, 270);
    EXPECT_EQ(seq->Sample(config, 3).observer.camera_roll, -45);
    EXPECT_EQ(nlohmann::json(sample).get<SiriusConfig>().observer.camera_roll, 450);
    config.point_starfield = true;
    EXPECT_TRUE(ConfigLoader::Validate(config).empty());
}

TEST(CameraSequence, IndependentSkyTracksKeepTurnsAndResetAtCuts) {
    std::istringstream input(R"({"fps":24,"shutter":{"angle":360,"samples":2},"shots":[
        {"name":"turn","frames":3,"tracks":{"skyYaw":[[0,0],[2,720]],
          "skyGain":[[0,0],[2,4]],"oppositeSkyGain":[[0,2],[2,0]],
          "skyPitch":[[0,-15]],"skyRoll":[[0,30]],
          "oppositeSkyYaw":[[0,90],[2,0]],"oppositeSkyPitch":[[0,60]],"oppositeSkyRoll":[[0,45]]}},
        {"name":"reset","frames":1,"tracks":{"azimuth":[[0,60]]}}]})");
    auto seq = CameraSequence::Read(input);
    ASSERT_TRUE(seq) << seq.error();
    auto base = SiriusConfig::Defaults();
    base.observer.sky.yaw = -10;
    const auto sample = seq->SampleShutter(base, 1, 0);
    EXPECT_EQ(sample.observer.sky, (core::SkySettings{270, -15, 30, 1.5}));
    EXPECT_EQ(sample.observer.opposite_sky, (core::SkySettings{56.25, 60, 45, 1.25}));
    EXPECT_EQ(seq->SampleShutter(base, 1, 1).observer.sky.yaw, 450);
    EXPECT_EQ(seq->Sample(base, 3).observer.sky, base.observer.sky);
    EXPECT_FALSE(seq->Sample(base, 3).observer.opposite_sky.Active());
    const auto copy = nlohmann::json(sample).get<SiriusConfig>();
    EXPECT_EQ(copy.observer.sky, sample.observer.sky);
    EXPECT_EQ(copy.observer.opposite_sky, sample.observer.opposite_sky);
    EXPECT_FALSE(ConfigLoader::Validate(sample).empty());
}

TEST(CameraSequence, DirectVulkanAcceptsFilmAndSkyTracksWithinSceneLimits) {
    std::istringstream input(R"({"fps":24,"frames":3,"shutter":{"angle":180,"samples":2},
        "tracks":{"cameraRoll":[[0,-90],[2,90]],"skyYaw":[[0,-180],[2,180]],
        "oppositeSkyRoll":[[0,15]],"oppositeSkyGain":[[0,0],[2,1]]}})");
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    auto config = SiriusConfig::Defaults();
    config.backend.preferred = "vulkan";
    config.metric.name = "Morris-Thorne";
    config.metric.mass = 0;
    config.disk_enabled = false;
    config.metric.wormhole_topology = "TwoSheet";
    auto pose = sequence->SampleShutter(config, 1, 0);
    EXPECT_EQ(pose.observer.camera_roll, -11.25);
    EXPECT_TRUE(ConfigLoader::Validate(pose).empty());
    pose.metric.wormhole_topology = "OneSheetCapture";
    EXPECT_FALSE(ConfigLoader::Validate(pose).empty());
    pose.observer.opposite_sky = {};
    EXPECT_TRUE(ConfigLoader::Validate(pose).empty());
    pose.metric.name = "Alcubierre";
    EXPECT_TRUE(ConfigLoader::Validate(pose).empty());
    pose.point_starfield = true;
    EXPECT_FALSE(ConfigLoader::Validate(pose).empty());
}

TEST(CameraSequence, SkyOrientationPullsBackFixedCartesianAxesInReverseOrder) {
    core::Vec4 v;
    v(0) = 9;
    v(1) = 1;
    v(2) = 2;
    v(3) = 3;
    // Inverse +90 yaw maps (1,2,3) to (2,-1,3), then inverse pitch
    // to (-3,-1,2), then inverse roll to (-3,2,1).
    const auto mapped = core::SkyOrientation({450, 90, 90}).TextureDirection(v);
    EXPECT_EQ(mapped(0), 9);
    EXPECT_NEAR(mapped(1), -3, 1e-14);
    EXPECT_NEAR(mapped(2), 2, 1e-14);
    EXPECT_NEAR(mapped(3), 1, 1e-14);
    v(2) = -0.;
    const auto identity = core::SkyOrientation({360, -720, 1080}).TextureDirection(v);
    EXPECT_TRUE(std::signbit(identity(2)));
    for (int i = 0; i < 4; ++i) EXPECT_EQ(v(i), identity(i));
}

TEST(CameraSequence, EmissionRingsShareRetimedShutterClockAndInterpolateAfterTimeSampling) {
    auto json = nlohmann::json::parse(R"({"fps":24,"frames":3,
        "diskEmission":{"timePerFrameM":4,"rings":[
          {"radiusM":4,"temperatureRatioM":[[-4,0,"smooth"],[4,2]]},
          {"radiusM":16,"temperatureRatioM":[[-4,1,"hold"],[0,3],[4,2]]}]},
        "shutter":{"angle":360,"samples":2},"tracks":{"diskFrame":[[0,2],[2,0]]}})");
    const auto parse = [](const nlohmann::json& source) {
        std::istringstream input(source.dump());
        return CameraSequence::Read(input);
    };
    const auto seq = parse(json);
    ASSERT_TRUE(seq) << seq.error();
    EXPECT_TRUE(seq->HasDiskClock());
    EXPECT_TRUE(seq->DiskSpots().empty());
    EXPECT_EQ(seq->ObserverTime(1, 0), 5.);
    EXPECT_EQ(seq->ObserverTime(1, 1), 3.);
    const auto& emission = *seq->DiskEmission();
    EXPECT_EQ(emission.TemperatureFactor(-5, 1), 0.);
    EXPECT_EQ(emission.TemperatureFactor(-2, 4), .3125);
    EXPECT_EQ(emission.TemperatureFactor(-2, 10), .65625);
    EXPECT_EQ(emission.TemperatureFactor(0, 10), 2.);
    EXPECT_EQ(emission.TemperatureFactor(2, 18), 2.5);
    EXPECT_EQ(emission.TemperatureFactor(5, 16), 2.);
    // Reuse a radial pair across a reversed shutter, crossing the hold
    // boundary in both directions and returning to an earlier exposure.
    const auto pair = emission.AtRadius(10);
    for (double time : {5., 0., -2., -5., 0., 2.})
        EXPECT_EQ(pair.Sample(time), emission.TemperatureFactor(time, 10));
    EXPECT_TRUE(std::isnan(pair.Sample(std::numeric_limits<double>::infinity())));
    EXPECT_TRUE(std::isnan(emission.AtRadius(std::numeric_limits<double>::quiet_NaN()).Sample(0)));
    for (const auto& bad : {"[]", "[[0,-1]]", "[[0,1],[0,2]]", "[[1,2],[-1,1]]",
                            "[[0,1,\"bezier\"]]", "[[0,true]]"}) {
        auto changed = json;
        changed["diskEmission"]["rings"][0]["temperatureRatioM"] = nlohmann::json::parse(bad);
        EXPECT_FALSE(parse(changed)) << bad;
    }
    for (double radius : {0., 4., 21.}) {
        auto changed = json;
        changed["diskEmission"]["rings"][1]["radiusM"] = radius;
        EXPECT_FALSE(parse(changed));
    }
    auto invalid = json;
    invalid["diskEmission"]["rings"] = nlohmann::json::array();
    EXPECT_FALSE(parse(invalid));
    invalid = json;
    invalid["diskEmission"]["timePerFrameM"] = 0;
    EXPECT_FALSE(parse(invalid));
    json["diskSpot"] =
        nlohmann::json::parse(R"({"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                   "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":2})");
    EXPECT_FALSE(parse(json));
    json["diskSpot"]["timePerFrameM"] = 4;
    EXPECT_TRUE(parse(json));
}

TEST(CameraSequence, DiskSpotClockSpansCutsAndShutterSubframes) {
    const std::string program = R"({"fps":24,
      "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                  "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
      "shutter":{"samples":2,"angle":180},
      "shots":[{"name":"a","frames":2,"tracks":{"azimuth":[[0,0]]}},
               {"name":"b","frames":2,"tracks":{"azimuth":[[0,90]]}}]})";
    std::istringstream input(program);
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    ASSERT_EQ(sequence->DiskSpots().size(), 1u);
    EXPECT_EQ(sequence->ObserverTime(0, 0), -.5);
    EXPECT_EQ(sequence->ObserverTime(2, 0), 7.5);
    EXPECT_EQ(sequence->ObserverTime(2), 8);
    EXPECT_EQ(sequence->ObserverTime(2, 1), 8.5);
    const auto& spot = sequence->DiskSpots().front();
    EXPECT_FALSE(spot.Frequency(-1));
    const auto omega = spot.Frequency(0);
    ASSERT_TRUE(omega);
    EXPECT_DOUBLE_EQ(*omega, 1 / std::sqrt(512.0));
    EXPECT_DOUBLE_EQ(spot.TemperatureFactor(*omega, 0, 10, -10, 8, 2.5 * std::numbers::pi), 2);
    EXPECT_NEAR(spot.TemperatureFactor(*omega, 0, 10, -10, 9, spot.initial_azimuth),
                1 + std::exp(-.5), 1e-14);
    for (const auto key :
         {"radiusM", "radialSigmaM", "angularSigmaDegrees", "temperatureRatio", "timePerFrameM"}) {
        auto json = nlohmann::json::parse(program);
        json["diskSpot"][key] = 0;
        std::istringstream bad(json.dump());
        EXPECT_FALSE(CameraSequence::Read(bad)) << key;
    }
}

TEST(CameraSequence, SceneClockRetimesEveryPhaseButLeavesSamplingOnPlaybackTime) {
    auto program = nlohmann::json::parse(R"({"fps":24,
      "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                  "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
      "shutter":{"angle":360,"samples":2},
      "shots":[{"name":"before","frames":3,"tracks":{"azimuth":[[0,0]]}},
               {"name":"reverse","frames":5,"tracks":{
                    "sceneFrame":[[0,8],[2,4],[4,4]],"azimuth":[[0,0],[8,80]],
                    "diskTemperature":[[0,2000],[8,10000]],"hOverR":[[0,0.1],[8,0.9]],
                    "skyGain":[[0,0],[8,4]],"samplesPerPixel":[[0,2],[2,8]],
                    "shutterAngle":[[0,360,"hold"],[2,180]],"shutterSamples":[[0,2],[2,4]]}},
               {"name":"after","frames":2,"tracks":{"azimuth":[[0,90]]}}]})");
    const auto read = [&]() {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    const auto sequence = read();
    ASSERT_TRUE(sequence) << sequence.error();
    const auto base = SiriusConfig::Defaults();
    EXPECT_FALSE(sequence->ShotAt(2).scene_frame);
    EXPECT_EQ(sequence->ShotAt(4).scene_frame, 6);
    EXPECT_EQ(sequence->Sample(base, 4.25).observer.azimuth, 55);
    EXPECT_EQ(sequence->ObserverTime(4), 36);
    for (int i = 0; i < 2; ++i) {
        const auto pose = sequence->SampleShutter(base, 4, i);
        EXPECT_EQ(sequence->SceneFrame(4, i), i ? 5.5 : 6.5);
        EXPECT_EQ(sequence->ObserverTime(4, i), i ? 34 : 38);
        EXPECT_EQ(pose.observer.azimuth, i ? 55 : 65);
        EXPECT_EQ(pose.observer.sky.gain, i ? 2.75 : 3.25);
        EXPECT_EQ(pose.metric.disk_temperature, i ? 7500 : 8500);
        EXPECT_FLOAT_EQ(pose.volumetric.h_over_r, i ? .65f : .75f);
        EXPECT_EQ(pose.render.samples_per_pixel, 2);
    }
    EXPECT_EQ(sequence->ShotAt(6).shutter.angle, 180);
    EXPECT_EQ(sequence->ShotAt(6).shutter.samples, 4);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(sequence->SceneFrame(6, i), 4);
        EXPECT_EQ(sequence->ObserverTime(6, i), 28);
        EXPECT_EQ(sequence->SampleShutter(base, 6, i).render.samples_per_pixel, 8);
    }
    EXPECT_FALSE(sequence->ShotAt(8).scene_frame);
    EXPECT_EQ(sequence->ObserverTime(8, 0), 31);
    auto& tracks = program["shots"][1]["tracks"];
    tracks["diskFrame"] = nlohmann::json::parse("[[0,10],[8,2]]");
    const auto composed = read();
    ASSERT_TRUE(composed) << composed.error();
    EXPECT_EQ(composed->ObserverTime(4, 0), 14);
    EXPECT_EQ(composed->ObserverTime(4, 1), 18);
    tracks.erase("diskFrame");
    for (const auto* invalid :
         {"[[0,-1]]", "[[0,100000000]]", "[[5,4]]", R"([[0,0,["bezier",1,-1]],[4,3]])"}) {
        tracks["sceneFrame"] = nlohmann::json::parse(invalid);
        EXPECT_FALSE(read()) << invalid;
    }
    tracks.erase("sceneFrame");
    EXPECT_FALSE(read());  // Source keys outside the edit require explicit retiming.
    tracks["sceneFrame"] = nlohmann::json::parse("[[0,99]]");
    program["diskSpot"]["timePerFrameM"] = 1e307;
    EXPECT_FALSE(read());
}

TEST(CameraSequence, IndependentCameraAndGradeClocksRespectScansAndCuts) {
    std::istringstream input(R"({"fps":24,
      "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                  "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
      "shots":[{"name":"before","frames":99999994,"tracks":{"distance":[[0,25]]}},
               {"name":"move","frames":4,"shutter":{"angle":180,"samples":2,
                "readoutFrames":-0.5,"bands":2},"tracks":{
                  "sceneFrame":[[0,6]],"cameraFrame":[[0,12],[3,0]],"gradeFrame":[[0,0],[3,6]],
                  "diskFrame":[[0,0],[8,16]],"azimuth":[[0,0],[12,120]],
                  "cameraRoll":[[0,0],[12,24]],"focusDistance":[[0,10],[12,22]],
                  "skyGain":[[0,0],[12,6]],"diskTemperature":[[0,2000],[12,14000]],
                  "contrast":[[0,0.25],[6,1]],"grain":[[0,0],[6,0.75]]}},
               {"name":"end","frames":2,"tracks":{"distance":[[0,32]]}}]})");
    const auto seq = CameraSequence::Read(input);
    ASSERT_TRUE(seq) << seq.error();
    constexpr int frame = 99999995;
    const auto info = seq->ShotAt(frame);
    EXPECT_EQ(info.scene_frame, 6);
    EXPECT_EQ(info.camera_frame, 8);
    EXPECT_EQ(info.grade_frame, 2);
    const auto base = SiriusConfig::Defaults();
    for (int i = 0; i < 4; ++i) {
        CameraSequence::PoseTiming times;
        auto pose = seq->SampleShutter(base, frame, i, &times);
        const double camera = i == 1 ? 7 : i == 2 ? 9 : 8;
        EXPECT_DOUBLE_EQ(times.camera_frame, camera);
        EXPECT_EQ(times.scene_frame, 6);
        EXPECT_EQ(times.observer_time_m, 48);
        EXPECT_EQ(times.observer_time_m, seq->ObserverTime(frame, i));
        EXPECT_DOUBLE_EQ(pose.observer.azimuth, 10 * camera);
        EXPECT_DOUBLE_EQ(pose.observer.camera_roll, 2 * camera);
        EXPECT_DOUBLE_EQ(pose.observer.focus_distance, camera + 10);
        EXPECT_EQ(pose.observer.sky.gain, 3);
        EXPECT_EQ(pose.metric.disk_temperature, 8000);
        EXPECT_FLOAT_EQ(pose.postprocess.contrast, .5f);
        EXPECT_EQ(pose.film.grain_intensity, .25f);
    }
    EXPECT_EQ(seq->SampleShutter(base, frame + 2, 1).observer.azimuth, 0);
    EXPECT_FALSE(seq->ShotAt(frame + 3).camera_frame);
    EXPECT_FALSE(seq->ShotAt(frame + 3).grade_frame);
    EXPECT_EQ(seq->Sample(base, frame + 3).observer.distance, 32);
}

TEST(CameraSequence, OnlyRetimedGroupsMayUseExtendedSourceKeys) {
    auto program = nlohmann::json::parse(R"({"frames":4,"fps":24,"tracks":{}})");
    auto& tracks = program["tracks"];
    const auto read = [&]() {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    for (const auto* clock : {"cameraFrame", "gradeFrame"}) {
        for (const auto* invalid :
             {"[[0,-1]]", "[[0,100000000]]", "[[4,2]]", R"([[0,1,["bezier",2,-1]],[3,4]])"}) {
            tracks[clock] = nlohmann::json::parse(invalid);
            EXPECT_FALSE(read()) << clock << invalid;
        }
        tracks[clock] = nlohmann::json::parse("[[0,12],[3,0]]");
        const bool camera = std::string_view(clock) == "cameraFrame";
        tracks[camera ? "distance" : "exposure"] = {{0, 1}, {12, 2}};
        ASSERT_TRUE(read());
        for (const auto* other : {"skyYaw", "diskTemperature", camera ? "bloom" : "fov"}) {
            tracks[other] = {{0, 1}, {12, 2}};
            EXPECT_FALSE(read()) << other;
            tracks.erase(other);
        }
        tracks.clear();
    }
}

TEST(CameraSequence, RetimeDiskIndependentlyAtEachShutterSample) {
    const auto read = [](const nlohmann::json& program) {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    auto program = nlohmann::json::parse(R"({"fps":24,
      "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                  "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
      "shutter":{"samples":2,"angle":180},
      "shots":[{"name":"before","frames":3,"tracks":{"azimuth":[[0,0]]}},
               {"name":"reverse","frames":5,"tracks":{"azimuth":[[0,0],[4,40]],
                    "diskFrame":[[0,6],[2,2,"hold"],[4,-1]]}},
               {"name":"after","frames":2,"tracks":{"azimuth":[[0,90]]}}]})");
    const auto sequence = read(program);
    ASSERT_TRUE(sequence) << sequence.error();
    EXPECT_EQ(sequence->ObserverTime(2, 1), 8.5);
    EXPECT_EQ(sequence->ObserverTime(3, 0), 24);
    EXPECT_EQ(sequence->ObserverTime(4, 0), 17);
    EXPECT_EQ(sequence->ObserverTime(4), 16);
    EXPECT_EQ(sequence->ObserverTime(4, 1), 15);
    EXPECT_EQ(sequence->ObserverTime(6, 0), 8);
    EXPECT_EQ(sequence->ObserverTime(6, 1), 8);
    EXPECT_EQ(sequence->SampleShutter(SiriusConfig::Defaults(), 6, 1).observer.azimuth, 31.25);
    EXPECT_EQ(sequence->ObserverTime(7, 0), 8);
    EXPECT_EQ(sequence->ObserverTime(7, 1), -4);
    EXPECT_EQ(sequence->ObserverTime(8, 0), 31.5);

    auto& tracks = program["shots"][1]["tracks"];
    tracks = nlohmann::json::parse(R"({"diskFrame":[[0,4,"monotone"],[2,2,"monotone"],[4,0]]})");
    const auto rewind = read(program);
    ASSERT_TRUE(rewind) << rewind.error();
    EXPECT_EQ(rewind->ObserverTime(5), 8);
    EXPECT_EQ(rewind->ObserverTime(5, 0), 8.529296875);
    EXPECT_EQ(rewind->ObserverTime(5, 1), 7.470703125);
    tracks = nlohmann::json::parse(R"({"diskFrame":[[0,0,["bezier",0,4]],[4,4]]})");
    const auto ramp = read(program);
    ASSERT_TRUE(ramp) << ramp.error();
    EXPECT_EQ(ramp->ObserverTime(4), 2.5);
    auto missing = program;
    missing.erase("diskSpot");
    EXPECT_FALSE(read(missing));
    program["diskSpot"]["timePerFrameM"] = 1e300;
    tracks["diskFrame"][0][2][1] = 1e20;
    EXPECT_FALSE(read(program));
}

TEST(CameraSequence, DiskSpotsShareOneClockAndCombineOnlyExcessFlux) {
    using namespace sirius::core;
    const auto json = nlohmann::json::parse(R"({"fps":24,"shots":[
        {"name":"first","frames":2,"tracks":{"azimuth":[[0,0]]}},
        {"name":"second","frames":2,"tracks":{"azimuth":[[0,90]]}}],
        "diskSpots":[
         {"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
          "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
         {"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":20,"rotation":"keplerian",
          "initialAzimuthDegrees":90,"temperatureRatio":3,"timePerFrameM":4,
          "envelopeM":[[-1,0,"hold"],[0,1]]}]})");
    const auto parse = [](const auto& program) {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    const auto sequence = parse(json);
    ASSERT_TRUE(sequence) << sequence.error();
    EXPECT_EQ(sequence->ObserverTime(2), 8);
    auto spots = sequence->DiskSpots();
    ASSERT_EQ(spots.size(), 2u);
    std::vector<double> rates(2, 1 / std::sqrt(512.));
    const auto measure = [&](double time) {
        return DiskTemperatureFactor(spots, rates, 0, time, -8, 8, std::numbers::pi / 2);
    };
    EXPECT_NEAR(measure(8), std::pow(96., .25), 1e-15);
    std::reverse(spots.begin(), spots.end());
    EXPECT_NEAR(measure(8), std::pow(96., .25), 1e-15);
    EXPECT_EQ(measure(7),
              spots.back().TemperatureFactor(rates.back(), 0, 7, -8, 8, std::numbers::pi / 2));
    spots.push_back(spots.back());
    rates.push_back(rates.back());
    EXPECT_NEAR(measure(8), std::pow(111., .25), 1e-15);
    for (auto& spot : spots) spot.temperature_ratio = 1e100;
    EXPECT_NEAR(measure(8) / 1e100, std::pow(3., .25), 1e-15);
    rates.pop_back();
    EXPECT_FALSE(std::isfinite(measure(8)));
    for (const auto* bad : {"[]", "{}", "null", "[false]"}) {
        auto invalid = json;
        invalid["diskSpots"] = nlohmann::json::parse(bad);
        EXPECT_FALSE(parse(invalid));
    }
    auto conflict = json;
    conflict["diskSpot"] = json["diskSpots"][0];
    EXPECT_FALSE(parse(conflict));
    for (const auto* key : {"timePerFrameM", "radiusM"}) {
        auto invalid = json;
        invalid["diskSpots"][1][key] = std::string_view(key) == "radiusM" ? -1 : 3;
        const auto result = parse(invalid);
        ASSERT_FALSE(result);
        EXPECT_NE(result.error().find("diskSpots[1]"), std::string::npos);
    }
}

TEST(CameraSequence, DiskSpotAdvectsAtLocalRateAndSamplesEmissionTimeKeys) {
    const auto program = nlohmann::json::parse(R"({"fps":24,"frames":3,"tracks":{"azimuth":[[0,0]]},
      "diskSpot":{"radiusM":8,"radialSigmaM":2,"angularSigmaDegrees":30,"rotation":"keplerian",
      "epochM":-5,"envelopeM":[[-10,0,"smooth"],[-6,1,"hold"],[0,0.5,"linear"],[4,0]],
      "initialAzimuthDegrees":0,"temperatureRatio":2,"timePerFrameM":1}})");
    auto parse = [](const auto& json) {
        std::istringstream input(json.dump());
        return CameraSequence::Read(input);
    };
    const auto sequence = parse(program);
    ASSERT_TRUE(sequence) << sequence.error();
    const auto& spot = sequence->DiskSpots().front();
    EXPECT_EQ(spot.Strength(-12), 0);
    EXPECT_EQ(spot.Strength(-9), .15625);
    EXPECT_EQ(spot.Strength(-.001), 1);
    EXPECT_EQ(spot.Strength(0), .5);
    EXPECT_EQ(spot.Strength(2), .25);
    EXPECT_EQ(spot.Strength(7), 0);
    core::OrbitingSpot::LocalFrequency cached;
    EXPECT_FALSE(cached.At(0, -1));
    for (double r : {8., 9., 8.}) {
        for (double spin : {-.5, 0., .9}) {
            const auto omega = spot.Frequency(spin);
            ASSERT_TRUE(omega);
            const auto local = core::relativity::TryKerrCircularOrbitAngularVelocity(1, spin, r);
            EXPECT_EQ(cached.At(spin, r), local);
            EXPECT_FALSE(cached.At(spin, 0));
            EXPECT_EQ(cached.At(spin, r), local);
            for (double time : {-5., 2., -8., -5.}) {
                for (double phi : {-32., -std::numbers::pi, 0., std::numbers::pi, 64.}) {
                    EXPECT_EQ(spot.TemperatureFactor(*omega, spin, time, 0, r, phi, &cached),
                              spot.TemperatureFactor(*omega, spin, time, 0, r, phi));
                }
            }
        }
    }
    for (double spin : {-.5, 0., .9}) {
        const auto omega = spot.Frequency(spin);
        ASSERT_TRUE(omega);
        // Both annuli align at the epoch. They diverge four M later.
        for (double r : {9., 10.}) {
            const double peak = 1 + std::exp(-.125 * (r - 8) * (r - 8));
            EXPECT_DOUBLE_EQ(spot.TemperatureFactor(*omega, spin, 10, -15, r, 0), peak);
            const double angle = 4 / (r * std::sqrt(r) + spin);
            EXPECT_DOUBLE_EQ(spot.TemperatureFactor(*omega, spin, 10, -11, r, angle), peak);
            EXPECT_LT(spot.TemperatureFactor(*omega, spin, 10, -11, r, 4 * *omega), peak);
            EXPECT_EQ(spot.TemperatureFactor(*omega, spin, 10, -6, r, angle), 1);
        }
    }
    for (const auto bad : {"[]", "[[1,0],[1,1]]", "[[0,-1]]", "[[0,1.1]]", "[[0,1,\"bad\"]]",
                           "[[true,1]]", "[[0,1],[-1,0]]"}) {
        auto invalid = program;
        invalid["diskSpot"]["envelopeM"] = nlohmann::json::parse(bad);
        EXPECT_FALSE(parse(invalid)) << bad;
    }
    auto invalid = program;
    invalid["diskSpot"]["rotation"] = "unknown";
    EXPECT_FALSE(parse(invalid));
}

TEST(CameraSequence, IndependentAbsoluteTracksKeepEndpointsAndCutExactly) {
    std::istringstream input(R"({
      "fps":23.976,"frames":12,"tracks":{
        "azimuth":[[2,-180],[10,180]],
        "distance":[[0,20,"smooth"],[8,60]],
        "fov":[[0,45,"hold"],[5,90]],
        "exposure":[[3,2]]
      }})");
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    EXPECT_EQ(sequence->Frames(), 12);
    EXPECT_DOUBLE_EQ(sequence->Fps(), 23.976);
    SiriusConfig base;
    base.metric.spin = 0.7;
    EXPECT_EQ(sequence->Sample(base, 11).observer.azimuth, 180);
    EXPECT_EQ(sequence->Sample(base, 0).observer.azimuth, -180);
    EXPECT_EQ(sequence->Sample(base, 6).observer.azimuth, 0);
    EXPECT_EQ(sequence->Sample(base, 2).observer.distance, 26.25);
    EXPECT_EQ(sequence->Sample(base, 8).observer.distance, 60);
    EXPECT_EQ(sequence->Sample(base, 4).observer.fov, 45);
    EXPECT_EQ(sequence->Sample(base, 5).observer.fov, 90);
    EXPECT_EQ(sequence->Sample(base, 0).postprocess.exposure, 2);
    EXPECT_EQ(sequence->Sample(base, 4).metric.spin, 0.7);
    EXPECT_EQ(base.observer.fov, 60);
}

TEST(CameraSequence, IndependentVelocityTracksCanInvalidateIntermediateFrame) {
    std::istringstream input(R"({"fps":24,"frames":3,"tracks":{
        "cameraBetaForward":[[0,0.8,"hold"],[2,0]],
        "cameraBetaRight":[[0,0],[1,0.8]],
        "focusDistance":[[0,15],[2,25]],"aperture":[[0,4]],"focalLength":[[0,35]]
    }})");
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    SiriusConfig base;
    base.observer.lens_model = "ThinLens";
    EXPECT_TRUE(ConfigLoader::Validate(sequence->Sample(base, 0)).empty());
    EXPECT_TRUE(ConfigLoader::Validate(sequence->Sample(base, 2)).empty());
    const auto middle = sequence->Sample(base, 1);
    EXPECT_FALSE(ConfigLoader::Validate(middle).empty());
    EXPECT_EQ(middle.observer.focus_distance, 20);
    EXPECT_EQ(middle.observer.aperture, 4);
    EXPECT_EQ(middle.observer.focal_length, 35);
}

TEST(CameraSequence, AnimatedShutterUsesLocalCentreForCameraAndDisk) {
    std::istringstream input(R"({"fps":24,"shutter":{"angle":360,"samples":8},
      "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                  "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
      "shots":[{"name":"lead","frames":7,"tracks":{"azimuth":[[0,70]]}},
               {"name":"pan","frames":5,"tracks":{"azimuth":[[0,0],[4,32]],
                 "diskFrame":[[0,6],[4,2]],"shutterAngle":[[0,0,"smooth"],[2,360],[4,0]],
                 "shutterSamples":[[0,2],[2,4,"hold"],[4,8]]}},
               {"name":"pulse","frames":3,"shutter":{"angle":90,"profile":[[0.125,1],[0.75,2]]},
                 "tracks":{"azimuth":[[0,0],[2,16]],"shutterAngle":[[0,0],[2,360]]}}]})");
    const auto seq = CameraSequence::Read(input);
    ASSERT_TRUE(seq) << seq.error();
    const SiriusConfig base;
    EXPECT_EQ(seq->ShotAt(6).shutter.samples, 8);
    EXPECT_EQ(seq->ShotAt(7).shutter.samples, 1);
    EXPECT_EQ(seq->ShotAt(7).shutter.angle, 0);
    EXPECT_EQ(seq->ObserverTime(7, 0), 24);
    EXPECT_EQ(seq->ShotAt(8).shutter.angle, 180);
    EXPECT_EQ(seq->ShotAt(8).shutter.samples, 2);
    EXPECT_EQ(seq->SampleShutter(base, 8, 0).observer.azimuth, 7);
    EXPECT_EQ(seq->ObserverTime(8, 0), 20.5);
    EXPECT_EQ(seq->ShotAt(9).shutter.samples, 4);
    EXPECT_EQ(seq->SampleShutter(base, 9, 0).observer.azimuth, 13);
    EXPECT_EQ(seq->ObserverTime(9, 0), 17.5);
    EXPECT_EQ(seq->ShotAt(11).shutter.samples, 1);
    EXPECT_FALSE(seq->ShotAt(12).shutter.profile);
    const auto pulse = seq->ShotAt(13).shutter;
    ASSERT_TRUE(pulse.profile);
    EXPECT_EQ(pulse.profile->at(1).weight, 2);
    EXPECT_EQ(seq->SampleShutter(base, 13, 0).observer.azimuth, 6.5);
    EXPECT_EQ(seq->ObserverTime(13, 0), 51.25);
}

TEST(CameraSequence, ShutterTracksRejectInvalidIntervalsAndProfileResizing) {
    auto program =
        nlohmann::json::parse(R"({"fps":24,"frames":3,"shutter":{"angle":180,"samples":4}})");
    const auto read = [&] {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    for (auto bad :
         {R"({"shutterAngle":[[0,-1]]})", R"({"shutterAngle":[[1,361]]})",
          R"({"shutterAngle":[[0,0,["bezier",0,361]],[2,180]]})", R"({"shutterSamples":[[0,1]]})",
          R"({"shutterSamples":[[0,4097]]})", R"({"shutterSamples":[[0,4.5]]})",
          R"({"shutterSamples":[[0,4,"smooth"],[2,8]]})"}) {
        program["tracks"] = nlohmann::json::parse(bad);
        EXPECT_FALSE(read()) << bad;
    }
    program["tracks"] = nlohmann::json::parse(R"({"shutterSamples":[[0,2]]})");
    program["shutter"] = nlohmann::json::parse(R"({"angle":180,"profile":[[0.1,1],[0.9,1]]})");
    EXPECT_FALSE(read());
    program.erase("shutter");
    EXPECT_FALSE(read());
    program["tracks"] = nlohmann::json::parse(R"({"shutterAngle":[[0,90]]})");
    EXPECT_FALSE(read());
}

TEST(CameraSequence, ShutterMidpointsUseFractionalAbsoluteTime) {
    std::istringstream input(R"({"frames":3,"fps":24,"shutter":{"angle":180,"samples":2},
        "tracks":{"azimuth":[[0,-40],[2,40]],"fov":[[0,40,"hold"],[1,60]]}})");
    const auto shot = CameraSequence::Read(input);
    ASSERT_TRUE(shot);
    EXPECT_EQ(1 + shot->ShotAt(1).shutter.Offset(0), 0.875);
    EXPECT_EQ(1 + shot->ShotAt(1).shutter.Offset(1), 1.125);
    const SiriusConfig base;
    const auto left = shot->SampleShutter(base, 1, 0);
    const auto right = shot->SampleShutter(base, 1, 1);
    EXPECT_EQ(left.observer.azimuth, -5);
    EXPECT_EQ(right.observer.azimuth, 5);
    EXPECT_EQ(left.observer.fov, 40);
    EXPECT_EQ(right.observer.fov, 60);
    EXPECT_EQ(shot->SampleShutter(base, 0, 0).observer.azimuth, -40);
    for (const auto* value :
         {"null", "{}", R"({"angle":0,"samples":2})", R"({"angle":361,"samples":2})",
          R"({"angle":180,"samples":1})", R"({"angle":180,"samples":4097})",
          R"({"angle":180,"samples":2.5})", R"({"angle":180,"samples":2,"extra":1})"}) {
        std::istringstream invalid(
            std::string{R"({"frames":1,"fps":24,"tracks":{"fov":[[0,60]]},"shutter":)"} + value +
            "}");
        EXPECT_FALSE(CameraSequence::Read(invalid)) << value;
    }
}

TEST(CameraSequence, WeightedShutterSamplesShareCameraAndDiskTiming) {
    auto program = nlohmann::json::parse(R"({"fps":24,
      "diskSpot":{"radiusM":8,"radialSigmaM":1,"angularSigmaDegrees":30,
                  "initialAzimuthDegrees":90,"temperatureRatio":2,"timePerFrameM":4},
      "shutter":{"angle":360,"profile":[[0.125,1],[0.5,4],[0.75,2]]},
      "shots":[{"name":"a","frames":3,"tracks":{"azimuth":[[0,0],[2,16]],
        "diskFrame":[[0,6],[2,2]]}},
        {"name":"b","frames":1,"shutter":{"angle":90,"samples":2},
        "tracks":{"azimuth":[[0,80]]}}]})");
    const auto read = [&] {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    const auto sequence = read();
    ASSERT_TRUE(sequence) << sequence.error();
    const auto& shutter = sequence->ShotAt(1).shutter;
    ASSERT_EQ(shutter.samples, 3);
    ASSERT_TRUE(shutter.profile);
    EXPECT_EQ(shutter.profile->at(1).weight, 4);
    EXPECT_FALSE(sequence->ShotAt(3).shutter.profile);
    EXPECT_EQ(sequence->SampleShutter(SiriusConfig::Defaults(), 1, 0).observer.azimuth, 5);
    EXPECT_EQ(sequence->SampleShutter(SiriusConfig::Defaults(), 1, 2).observer.azimuth, 10);
    EXPECT_EQ(sequence->ObserverTime(1, 0), 19);
    EXPECT_EQ(sequence->ObserverTime(1, 1), 16);
    EXPECT_EQ(sequence->ObserverTime(1, 2), 14);
    program["shutter"]["samples"] = 3;
    EXPECT_FALSE(read());
    program["shutter"].erase("samples");
    for (auto bad :
         {"null", "[]", "[[0.1,1]]", "[[0,1],[0.5,2]]", "[[0.1,1],[1,1]]", "[[0.2,1],[0.2,2]]",
          "[[0.6,1],[0.3,1]]", "[[0.1,1],[0.3,0]]", "[[0.1,-2],[0.3,1]]", "[[0.1,1e290],[0.3,1]]",
          "[[0.1,1e-290],[0.3,1]]", "[[0.1,true],[0.3,1]]", "[[0.1,1],[0.3]]"}) {
        program["shutter"]["profile"] = nlohmann::json::parse(bad);
        EXPECT_FALSE(read()) << bad;
    }
}

TEST(CameraSequence, CutsKeepLocalTracksOpticsAndShuttersIndependent) {
    std::istringstream input(R"({"fps":24,"shutter":{"angle":360,"samples":4},"shots":[
        {"name":"wide","frames":2,"lensModel":"Pinhole","tracks":{"azimuth":[[0,-45],[1,-20]],"exposure":[[0,7]]}},
        {"name":"close","frames":3,"lensModel":"ThinLens","tracks":{"azimuth":[[0,90],[2,110]],"aperture":[[0,4]]}},
        {"name":"freeze","frames":1,"shutter":null,"tracks":{"fov":[[0,40]]}},
        {"name":"pan","frames":2,"shutter":{"angle":90,"samples":2},"tracks":{"fov":[[0,80],[1,60]]}}
    ]})");
    const auto program = CameraSequence::Read(input);
    ASSERT_TRUE(program) << program.error();
    EXPECT_EQ(program->Frames(), 8);
    ASSERT_NE(program->NamedShot("close"), nullptr);
    EXPECT_EQ(program->NamedShot("close")->first, 2);
    EXPECT_EQ(program->NamedShot("close")->frames, 3);
    EXPECT_EQ(program->NamedShot("absent"), nullptr);
    SiriusConfig base;
    base.observer.lens_model = "ThinLens";
    base.observer.aperture = 8;
    base.postprocess.exposure = 1.5;
    const auto wide = program->SampleShutter(base, 1, 3);
    EXPECT_EQ(wide.observer.lens_model, "Pinhole");
    EXPECT_EQ(wide.observer.aperture, ObserverConfig{}.aperture);
    EXPECT_EQ(wide.observer.azimuth, -20);
    const auto close = program->SampleShutter(base, 2, 0);
    EXPECT_EQ(close.observer.azimuth, 90);
    EXPECT_EQ(close.observer.aperture, 4);
    EXPECT_EQ(close.postprocess.exposure, 1.5);
    EXPECT_EQ(program->Sample(base, 1.5).observer.azimuth, 90);
    EXPECT_EQ(program->Sample(base, 3).observer.azimuth, 100);
    EXPECT_EQ(program->Sample(base, 5).observer.aperture, 8);
    EXPECT_EQ(program->ShotAt(2).shutter.samples, 4);
    EXPECT_EQ(program->ShotAt(5).shutter.samples, 1);
    EXPECT_EQ(program->ShotAt(6).shutter.samples, 2);
    EXPECT_EQ(program->ShotAt(7).shutter.angle, 90);
}

TEST(CameraSequence, LateShutterSamplesExactlyReproduceStandaloneShot) {
    std::istringstream timeline(R"({"fps":24,"shutter":{"samples":3,"angle":173},"shots":[
        {"name":"intro","frames":99999992,"tracks":{"distance":[[0,50]]}},
        {"name":"move","frames":8,"tracks":{"azimuth":[[0,-100,"smooth"],[7,120]]}}
    ]})");
    std::istringstream standalone(R"({"fps":24,"shutter":{"samples":3,"angle":173},
        "frames":8,"tracks":{"azimuth":[[0,-100,"smooth"],[7,120]]}})");
    const auto a = CameraSequence::Read(timeline);
    const auto b = CameraSequence::Read(standalone);
    ASSERT_TRUE(a);
    ASSERT_TRUE(b);
    const SiriusConfig base;
    for (int frame = 0; frame < 8; ++frame)
        for (int i = 0; i < 3; ++i)
            EXPECT_EQ(a->SampleShutter(base, 99999992 + frame, i).observer.azimuth,
                      b->SampleShutter(base, frame, i).observer.azimuth);
}

TEST(CameraSequence, PhysicalCutsResetAtBoundariesAndKeepEveryPhaseOnOneMetric) {
    auto program = nlohmann::json::parse(R"({"fps":24,"shutter":{"samples":2,"angle":360},
        "shots":[{"name":"a","frames":1,"mass":2,"spin":0.9,"diskOuterM":40,
                  "tracks":{"azimuth":[[0,20]]}},
                 {"name":"b","frames":1,"tracks":{"azimuth":[[0,30]]}}]})");
    auto parse = [&] {
        std::istringstream input(program.dump());
        return CameraSequence::Read(input);
    };
    const auto sequence = parse();
    ASSERT_TRUE(sequence) << sequence.error();
    auto base = SiriusConfig::Defaults();
    base.metric.name = "Kerr";
    for (int i = 0; i < 2; ++i) {
        const auto a = sequence->SampleShutter(base, 0, i);
        EXPECT_EQ(a.metric.mass, 2);
        EXPECT_EQ(a.metric.spin, .9);
        EXPECT_EQ(a.metric.disk_outer_m, 40);
        const auto b = sequence->SampleShutter(base, 1, i);
        EXPECT_EQ(b.metric.mass, base.metric.mass);
        EXPECT_EQ(b.metric.spin, base.metric.spin);
        EXPECT_EQ(b.metric.disk_outer_m, base.metric.disk_outer_m);
    }
    program["diskEmission"] = nlohmann::json::parse(
        R"({"timePerFrameM":1,"rings":[{"radiusM":30,"temperatureRatioM":[[0,1]]}]})");
    EXPECT_FALSE(parse());
    program["shots"][1]["diskOuterM"] = 30;
    EXPECT_TRUE(parse());
}

TEST(CameraSequence, ShotsAcceptRetrogradeSpin) {
    std::istringstream input(
        R"({"fps":24,"shots":[{"name":"a","frames":1,"spin":-0.9,"tracks":{"fov":[[0,40]]}}]})");
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    EXPECT_EQ(sequence->Sample(SiriusConfig::Defaults(), 0).metric.spin, -0.9);
}

TEST(CameraSequence, RejectsAmbiguousOrInvalidShotLists) {
    for (
        const auto* shots :
        {"[]", "{}", "[null]", R"([{"frames":1,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"","frames":1,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"tracks":{"fov":[[1,40]]}}])",
         R"([{"name":"a","frames":1,"spin":1,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"spin":-0.999,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"mass":false,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"diskOuterM":11,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"lensModel":"other","tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"extra":true,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"shutter":false,"tracks":{"fov":[[0,40]]}}])",
         R"([{"name":"a","frames":1,"tracks":{"fov":[[0,40]]}},{"name":"a","frames":1,"tracks":{"fov":[[0,60]]}}])",
         R"([{"name":"a","frames":100000000,"tracks":{"fov":[[0,40]]}},{"name":"b","frames":1,"tracks":{"fov":[[0,60]]}}])"}) {
        std::istringstream input(std::string{R"({"fps":24,"shots":)"} + shots + "}");
        EXPECT_FALSE(CameraSequence::Read(input)) << shots;
    }
}

TEST(CameraSequence, MonotoneRunsShareSpeedOnUnevenKeysAndStopAtTurns) {
    std::istringstream input(R"({"frames":13,"fps":24,"shutter":{"angle":360,"samples":2},
        "tracks":{"azimuth":[[0,0,"monotone"],[2,4,"monotone"],[6,28,"monotone"],
            [7,24,"monotone"],[8,24,"monotone"],[9,20,"hold"],[10,50,"monotone"],[12,60]],
            "cameraRoll":[[0,0,"monotone"],[4,-360,"monotone"],[8,-720]]}})");
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    const SiriusConfig base;
    const auto at = [&](double t) { return sequence->Sample(base, t).observer.azimuth; };
    // The two secants are 2 and 6 degrees/frame, with weights 10 and 8.
    constexpr double speed = 18. / (10. / 2 + 8. / 6);
    EXPECT_NEAR(at(1), 2 - speed / 4, 1e-12);
    EXPECT_NEAR(at(4), 16 + speed / 2, 1e-12);
    constexpr double dt = 1e-6;
    EXPECT_NEAR((4 - at(2 - dt)) / dt, speed, 1e-5);
    EXPECT_NEAR((at(2 + dt) - 4) / dt, speed, 1e-5);
    EXPECT_NEAR((at(6 + dt) - at(6 - dt)) / (2 * dt), 0, 1e-5);
    EXPECT_DOUBLE_EQ(at(7.25), 24);
    EXPECT_DOUBLE_EQ(at(9.5), 20);
    EXPECT_DOUBLE_EQ(at(10.5), 51.5625);
    EXPECT_EQ(sequence->SampleShutter(base, 4, 0).observer.camera_roll, -336.181640625);
    EXPECT_EQ(sequence->SampleShutter(base, 4, 1).observer.camera_roll, -383.818359375);
    for (int i = 1; i <= 9 * 64; ++i) {
        const double now = at(i / 64.), previous = at((i - 1) / 64.);
        if (i <= 6 * 64)
            EXPECT_GE(now, previous);
        else
            EXPECT_LE(now, previous);
    }
}

TEST(CameraSequence, BezierControlsUsePhysicalValuesAtFractionalTime) {
    std::istringstream input(R"({"frames":3,"fps":24,"shutter":{"angle":360,"samples":2},
        "tracks":{"azimuth":[[0,0,["bezier",0,0]],[2,64]],
                  "fov":[[0,40,["bezier",240,240]],[2,40]]}})");
    const auto sequence = CameraSequence::Read(input);
    ASSERT_TRUE(sequence) << sequence.error();
    const SiriusConfig base;
    EXPECT_EQ(sequence->Sample(base, 1).observer.azimuth, 8);
    EXPECT_EQ(sequence->SampleShutter(base, 1, 0).observer.azimuth, 3.375);
    EXPECT_EQ(sequence->SampleShutter(base, 1, 1).observer.azimuth, 15.625);
    EXPECT_EQ(sequence->Sample(base, 2).observer.azimuth, 64);
    EXPECT_EQ(sequence->Sample(base, 1).observer.fov, 190);
    EXPECT_FALSE(ConfigLoader::Validate(sequence->Sample(base, 1)).empty());
}

TEST(CameraSequence, RejectsAmbiguousOrUnrepresentedPrograms) {
    for (const auto* tracks :
         {"{}", "[]", R"({"yaw":[[0,1]]})", R"({"fov":[]})", R"({"fov":[[1,2],[1,3]]})",
          R"({"fov":[[1,2],[0,3]]})", R"({"fov":[[0,1]],"fov":[[0,2]]})", R"({"fov":[[-1,1]]})",
          R"({"fov":[[0.5,1]]})", R"({"fov":[[2,1]]})", R"({"fov":[[0,true]]})",
          R"({"fov":[[0,1,"monotone"]]})", R"({"fov":[[0,1,["bezier",1,2]]]})",
          R"({"fov":[[0,1,["bezier",1]],[1,3]]})", R"({"fov":[[0,1,["bezier",false,2]],[1,3]]})",
          R"({"fov":[[0,2,"jump"]]})", R"({"fov":[[0,1e400]]})"}) {
        std::istringstream input(std::string{R"({"fps":24,"frames":2,"tracks":)"} + tracks + "}");
        EXPECT_FALSE(CameraSequence::Read(input)) << tracks;
    }
}

}  // namespace sirius::app::test
