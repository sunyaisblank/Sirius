#include "sirius/app/cli/camera_sequence.h"

#include "sirius/app/config/config_loader.h"

#include <gtest/gtest.h>

#include <sstream>

namespace sirius::app::test {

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

TEST(CameraSequence, ShutterMidpointsUseFractionalAbsoluteTime) {
    std::istringstream input(R"({"frames":3,"fps":24,"shutter":{"angle":180,"samples":2},
        "tracks":{"azimuth":[[0,-40],[2,40]],"fov":[[0,40,"hold"],[1,60]]}})");
    const auto shot = CameraSequence::Read(input);
    ASSERT_TRUE(shot);
    EXPECT_EQ(shot->SampleTime(1, 0), 0.875);
    EXPECT_EQ(shot->SampleTime(1, 1), 1.125);
    const SiriusConfig base;
    const auto left = shot->Sample(base, shot->SampleTime(1, 0));
    const auto right = shot->Sample(base, shot->SampleTime(1, 1));
    EXPECT_EQ(left.observer.azimuth, -5);
    EXPECT_EQ(right.observer.azimuth, 5);
    EXPECT_EQ(left.observer.fov, 40);
    EXPECT_EQ(right.observer.fov, 60);
    EXPECT_EQ(shot->Sample(base, shot->SampleTime(0, 0)).observer.azimuth, -40);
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

TEST(CameraSequence, RejectsAmbiguousOrUnrepresentedPrograms) {
    for (const auto* tracks :
         {"{}", "[]", R"({"yaw":[[0,1]]})", R"({"fov":[]})", R"({"fov":[[1,2],[1,3]]})",
          R"({"fov":[[1,2],[0,3]]})", R"({"fov":[[0,1]],"fov":[[0,2]]})", R"({"fov":[[-1,1]]})",
          R"({"fov":[[0.5,1]]})", R"({"fov":[[2,1]]})", R"({"fov":[[0,true]]})",
          R"({"fov":[[0,2,"jump"]]})", R"({"fov":[[0,1e400]]})"}) {
        std::istringstream input(std::string{R"({"fps":24,"frames":2,"tracks":)"} + tracks + "}");
        EXPECT_FALSE(CameraSequence::Read(input)) << tracks;
    }
}

}  // namespace sirius::app::test
