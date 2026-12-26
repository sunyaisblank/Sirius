// Film-inspired display-finish unit tests. Ported from TSFL001A.cpp.
//
// Tests the bounded film-inspired finish (grain, halation, vignette, colour
// grade, presets, full pipeline). It is intentionally host-side for
// both render backends, after linear readback and before display encoding.

#include "sirius/render/film_pipeline.h"

#include "sirius/render/session/render_session.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <memory>
#include <vector>

using namespace sirius::render;

namespace {

class FilmSimulationTest : public ::testing::Test {
  protected:
    FilmConfig config;
    std::unique_ptr<FilmPipeline> pipeline;

    void SetUp() override {
        config = FilmConfig::Interstellar();
        pipeline = std::make_unique<FilmPipeline>(config);
    }

    std::vector<float> createTestBuffer(int width, int height, float r, float g, float b,
                                        float a = 1.0f) {
        std::vector<float> buffer(width * height * 4);
        for (int i = 0; i < width * height; ++i) {
            buffer[i * 4 + 0] = r;
            buffer[i * 4 + 1] = g;
            buffer[i * 4 + 2] = b;
            buffer[i * 4 + 3] = a;
        }
        return buffer;
    }
};

TEST_F(FilmSimulationTest, PanoramaHighlightWrapsAcrossLongitude) {
    for (int width : {3, 64}) {
        SCOPED_TRACE(width);
        auto pixels = createTestBuffer(width, 3, 0, 0, 0);
        pixels[0] = pixels[1] = pixels[2] = 8;
        auto halo = pixels;
        pipeline->ApplyHalation(halo.data(), width, 3, 1, true);
        EXPECT_GT(halo[4], 0);
        EXPECT_EQ(halo[4], halo[4 * (width - 1)]);
        auto bloom = pixels;
        pipeline->ApplyBloom(bloom.data(), width, 3, 1, true);
        EXPECT_GT(bloom[4], 0);
        EXPECT_EQ(bloom[4], bloom[4 * (width - 1)]);
        SessionConfig scene;
        scene.enable_bloom = true;
        scene.lens_type = sirius::core::LensType::Equirectangular;
        // Contrast above one pivots at 0.5 and clips faint halo light to black.
        scene.contrast = 1;
        // Full reference height, so that the halo reaches neighbouring columns.
        auto frame = createTestBuffer(width, 1080, 0, 0, 0);
        frame[0] = frame[1] = frame[2] = 8;
        ApplySessionDisplayPipeline(frame, width, 1080, scene);
        EXPECT_GT(frame[4], 0);
        EXPECT_EQ(frame[4], frame[4 * (width - 1)]);
    }
}

TEST_F(FilmSimulationTest, DefaultAndPresetConfigsUseOnlyRepresentedControls) {
    EXPECT_TRUE(IsRepresentedFilmConfig(FilmConfig{}));
    EXPECT_TRUE(IsRepresentedFilmConfig(FilmConfig::Interstellar()));
    EXPECT_TRUE(IsRepresentedFilmConfig(FilmConfig::SpaceOdyssey2001()));
}

TEST_F(FilmSimulationTest, MalformedControlFailsClosedAtPipelineBoundary) {
    FilmConfig cfg = FilmConfig::Interstellar();
    cfg.exposure = std::numeric_limits<float>::quiet_NaN();
    EXPECT_FALSE(IsRepresentedFilmConfig(cfg));
    EXPECT_DEATH((void)FilmPipeline(cfg), "precondition.*enforced, terminating");
}

TEST_F(FilmSimulationTest, DisabledGrainRequiresNeutralControls) {
    FilmConfig cfg = FilmConfig::Interstellar();
    cfg.grain_enabled = false;
    EXPECT_FALSE(IsRepresentedFilmConfig(cfg));
    cfg.grain_intensity = 0.0f;
    cfg.grain_uniformity = 0.0f;
    EXPECT_TRUE(IsRepresentedFilmConfig(cfg));
}

TEST_F(FilmSimulationTest, DisabledHalationRequiresNeutralControls) {
    FilmConfig cfg = FilmConfig::Interstellar();
    cfg.halation_enabled = false;
    EXPECT_FALSE(IsRepresentedFilmConfig(cfg));
    cfg.halation_radius = 0.0f;
    cfg.halation_strength = 0.0f;
    cfg.halation_threshold = 0.0f;
    cfg.halation_color_r = 0.0f;
    cfg.halation_color_g = 0.0f;
    cfg.halation_color_b = 0.0f;
    EXPECT_TRUE(IsRepresentedFilmConfig(cfg));
}

TEST_F(FilmSimulationTest, InterstellarPresetSetsImplementedLookControls) {
    FilmConfig cfg = FilmConfig::Interstellar();
    EXPECT_GT(cfg.grain_intensity, 0.0f);
    EXPECT_FLOAT_EQ(cfg.saturation, 0.95f);
    EXPECT_FLOAT_EQ(cfg.contrast, 1.05f);
    EXPECT_FLOAT_EQ(cfg.halation_strength, 0.15f);
}

TEST_F(FilmSimulationTest, SpaceOdysseyPresetUsesLowerGrain) {
    const FilmConfig interstellar = FilmConfig::Interstellar();
    const FilmConfig space_odyssey = FilmConfig::SpaceOdyssey2001();
    EXPECT_LT(space_odyssey.grain_intensity, interstellar.grain_intensity);
    EXPECT_LT(space_odyssey.saturation, interstellar.saturation);
}

TEST_F(FilmSimulationTest, Grain_AddsNoise) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.5f, 0.5f, 0.5f);
    std::vector<float> original = buffer;

    config.grain_intensity = 0.1f;
    config.grain_enabled = true;
    pipeline->SetConfig(config);
    pipeline->ApplyGrain(buffer.data(), width, height, 12345);

    bool changed = false;
    for (std::size_t i = 0; i < buffer.size(); ++i) {
        if (std::abs(buffer[i] - original[i]) > 1e-6f) {
            changed = true;
            break;
        }
    }
    EXPECT_TRUE(changed);
}

TEST_F(FilmSimulationTest, Grain_DifferentFrames_DifferentNoise) {
    int width = 64, height = 64;
    auto buffer1 = createTestBuffer(width, height, 0.5f, 0.5f, 0.5f);
    auto buffer2 = createTestBuffer(width, height, 0.5f, 0.5f, 0.5f);

    config.grain_intensity = 0.1f;
    pipeline->SetConfig(config);

    pipeline->ApplyGrain(buffer1.data(), width, height, 1);
    pipeline->ApplyGrain(buffer2.data(), width, height, 2);

    bool different = false;
    for (std::size_t i = 0; i < buffer1.size(); ++i) {
        if (std::abs(buffer1[i] - buffer2[i]) > 1e-6f) {
            different = true;
            break;
        }
    }
    EXPECT_TRUE(different);
}

TEST_F(FilmSimulationTest, Grain_NonNegativeResult) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.1f, 0.1f, 0.1f);  // Dark image.

    config.grain_intensity = 0.5f;  // Strong grain.
    pipeline->SetConfig(config);
    pipeline->ApplyGrain(buffer.data(), width, height, 42);

    for (int i = 0; i < width * height * 4; i += 4) {
        EXPECT_GE(buffer[i + 0], 0.0f);
        EXPECT_GE(buffer[i + 1], 0.0f);
        EXPECT_GE(buffer[i + 2], 0.0f);
    }
}

TEST_F(FilmSimulationTest, GrainIsIndependentAtLongLagsAndRepeatableByFrame) {
    constexpr int width = 512, height = 256, lag = 65536;
    const auto original = createTestBuffer(width, height, .5f, .5f, .5f);
    config.grain_intensity = .1f;
    config.grain_uniformity = 0;
    pipeline->SetConfig(config);
    auto pixels = original;
    pipeline->ApplyGrain(pixels.data(), width, height, 7);
    auto again = original;
    pipeline->ApplyGrain(again.data(), width, height, 7, 4);
    EXPECT_EQ(pixels, again);

    // Grey luminance 0.5 gives variance 0.1^2 * 0.5.
    constexpr double variance = .005;
    double mean = 0, square = 0, lagged = 0;
    for (int i = 0; i < width * height; ++i) {
        const double n = pixels[4 * i] - .5;
        mean += n;
        square += n * n;
    }
    mean /= width * height;
    square /= width * height;
    for (int i = 0; i < lag; ++i) {
        const double a = pixels[4 * i] - .5, b = pixels[4 * (i + lag)] - .5;
        lagged += (a * a - variance) * (b * b - variance);
    }
    EXPECT_NEAR(mean, 0, .002);
    EXPECT_NEAR(square, variance, .03 * variance);
    // A repeating radius correlates the squares; independent noise does not.
    EXPECT_NEAR(lagged / lag / (2 * variance * variance), 0, .05);
}

TEST_F(FilmSimulationTest, BlackStaysBlackUnlessTheLiftedPresetIsChosen) {
    SessionConfig scene;
    const auto black = createTestBuffer(16, 9, 0, 0, 0);
    auto pixels = black;
    ApplySessionDisplayPipeline(pixels, 16, 9, scene);
    EXPECT_EQ(pixels, black);
    scene.enable_film_finish = true;
    scene.film_config = FilmConfig::Interstellar();
    ApplySessionDisplayPipeline(pixels, 16, 9, scene);
    EXPECT_EQ(pixels, black);

    scene.film_config = FilmConfig::LiftedShadows();
    ASSERT_TRUE(IsRepresentedFilmConfig(scene.film_config));
    ApplySessionDisplayPipeline(pixels, 16, 9, scene);
    for (std::size_t i = 0; i < pixels.size(); ++i) EXPECT_EQ(pixels[i], i % 4 == 3 ? 1.f : .02f);
}

TEST_F(FilmSimulationTest, FilmBloomConservesEnergy) {
    config.bloom_radius = 3;
    config.bloom_threshold = .5f;
    config.bloom_intensity = .5f;
    pipeline->SetConfig(config);
    constexpr int size = 33;
    auto pixels = createTestBuffer(size, size, 0, 0, 0);
    const int centre = 4 * (size * 16 + 16);
    pixels[centre] = .9f;
    pipeline->ApplyBloom(pixels.data(), size, size);
    double total = 0;
    for (int i = 0; i < size * size; ++i) total += pixels[4 * i];
    EXPECT_LT(pixels[centre], .9f);
    EXPECT_NEAR(total, .9, 1e-5);
}

TEST_F(FilmSimulationTest, Halation_AffectsBrightAreas) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.0f, 0.0f, 0.0f);

    int cx = width / 2, cy = height / 2;
    for (int dy = -2; dy <= 2; ++dy) {
        for (int dx = -2; dx <= 2; ++dx) {
            int idx = ((cy + dy) * width + (cx + dx)) * 4;
            buffer[idx + 0] = 2.0f;  // Over threshold.
            buffer[idx + 1] = 2.0f;
            buffer[idx + 2] = 2.0f;
        }
    }

    std::vector<float> original = buffer;

    config.halation_enabled = true;
    config.halation_threshold = 0.8f;
    config.halation_strength = 0.5f;
    config.halation_radius = 5.0f;
    pipeline->SetConfig(config);
    pipeline->ApplyHalation(buffer.data(), width, height);

    int sample_idx = ((cy + 5) * width + cx) * 4;
    EXPECT_GT(buffer[sample_idx], original[sample_idx]);
}

TEST_F(FilmSimulationTest, Halation_RedBias) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.0f, 0.0f, 0.0f);

    buffer[(32 * width + 32) * 4 + 0] = 2.0f;
    buffer[(32 * width + 32) * 4 + 1] = 2.0f;
    buffer[(32 * width + 32) * 4 + 2] = 2.0f;

    config.halation_color_r = 1.0f;
    config.halation_color_g = 0.5f;
    config.halation_color_b = 0.2f;
    pipeline->SetConfig(config);
    pipeline->ApplyHalation(buffer.data(), width, height);

    int sample_idx = (32 * width + 36) * 4;
    ASSERT_GT(buffer[sample_idx], 0.0f) << "halation produced no signal at the probe radius";
    EXPECT_GE(buffer[sample_idx + 0], buffer[sample_idx + 2]);  // R >= B.
}

TEST_F(FilmSimulationTest, FilmHalosRetainDistinctHighlightColoursAndSpatialScales) {
    config.halation_radius = 5;
    config.bloom_radius = 5;
    config.bloom_threshold = .5f;
    config.bloom_intensity = .5f;
    config.halation_threshold = .2f;
    config.halation_strength = .75f;
    config.halation_color_r = 1;
    config.halation_color_g = .5f;
    config.halation_color_b = .25f;
    pipeline->SetConfig(config);
    constexpr int size = 65;
    auto pixels = createTestBuffer(size, size, 0, 0, 0, .75f);
    const auto at = [](int x, int y) { return 4 * ((32 + y) * size + 32 + x); };
    pixels[at(0, 0)] = 2;
    pixels[at(0, 0) + 1] = 1;
    auto bloom = pixels;
    pipeline->ApplyBloom(bloom.data(), size, size);
    pipeline->ApplyHalation(pixels.data(), size, size);
    EXPECT_NEAR(bloom[at(5, 0)], bloom[at(3, 4)], 1e-9);
    EXPECT_NEAR(pixels[at(5, 0)], pixels[at(3, 4)], 1e-9);
    EXPECT_NEAR(bloom[at(10, 0)] / bloom[at(5, 0)], std::exp(-75. / 60.), 1e-6);
    EXPECT_NEAR(pixels[at(10, 0)] / pixels[at(5, 0)], std::exp(-75. / 20.), 1e-6);
    EXPECT_EQ(bloom[at(5, 0) + 2], 0);
    EXPECT_EQ(bloom[at(5, 0) + 1], .5f * bloom[at(5, 0)]);
    EXPECT_EQ(pixels[at(5, 0) + 2], .25f * pixels[at(5, 0)]);
    EXPECT_EQ(pixels[at(5, 0) + 3], .75f);
    EXPECT_EQ(bloom[at(5, 0) + 3], .75f);
}

TEST_F(FilmSimulationTest, ParallelFilmPreservesSerialGrainAndAllPasses) {
    constexpr int width = 817, height = 661;
    auto pixels = createTestBuffer(width, height, .4f, .75f, .3f, .8f);
    for (int i = 0; i < width * height; i += 59) pixels[4 * i] = 2;
    auto serial = pixels;
    pipeline->ApplyGrain(serial.data(), width, height, 0xffffffffu);
    auto parallel = pixels;
    pipeline->ApplyGrain(parallel.data(), width, height, 0xffffffffu, 3);
    ASSERT_NE(serial, pixels);
    ASSERT_EQ(serial, parallel);
    serial = pixels;
    pipeline->Apply(serial.data(), width, height, 42);
    for (int threads : {2, 4}) {
        parallel = pixels;
        pipeline->Apply(parallel.data(), width, height, 42, threads);
        EXPECT_EQ(serial, parallel);
    }
}

TEST_F(FilmSimulationTest, Vignette_DarkensCorners) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 1.0f, 1.0f, 1.0f);

    config.vignette_enabled = true;
    config.vignette_strength = 0.5f;
    pipeline->SetConfig(config);
    pipeline->ApplyVignette(buffer.data(), width, height);

    float center = buffer[(32 * width + 32) * 4];
    float corner = buffer[0];

    EXPECT_GT(center, corner);
}

TEST_F(FilmSimulationTest, Vignette_CenterUnchanged) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.5f, 0.5f, 0.5f);

    config.vignette_enabled = true;
    config.vignette_strength = 0.3f;
    config.vignette_radius = 1.2f;
    pipeline->SetConfig(config);
    pipeline->ApplyVignette(buffer.data(), width, height);

    int cx = width / 2, cy = height / 2;
    float center_r = buffer[(cy * width + cx) * 4];
    EXPECT_NEAR(center_r, 0.5f, 0.1f);
}

TEST_F(FilmSimulationTest, Exposure_Positive_Brightens) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.2f, 0.2f, 0.2f);

    config.exposure = 1.0f;  // +1 stop.
    pipeline->SetConfig(config);
    pipeline->ApplyColorGrade(buffer.data(), width, height);

    float result = buffer[0];
    EXPECT_GT(result, 0.2f);
}

TEST_F(FilmSimulationTest, Exposure_Negative_Darkens) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 0.5f, 0.5f, 0.5f);

    config.exposure = -1.0f;  // -1 stop.
    pipeline->SetConfig(config);
    pipeline->ApplyColorGrade(buffer.data(), width, height);

    float result = buffer[0];
    EXPECT_LT(result, 0.5f);
}

TEST_F(FilmSimulationTest, Saturation_Zero_Grayscale) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 1.0f, 0.5f, 0.0f);  // Orange.

    config.saturation = 0.0f;
    config.exposure = 0.0f;
    pipeline->SetConfig(config);
    pipeline->ApplyColorGrade(buffer.data(), width, height);

    float r = buffer[0], g = buffer[1], b = buffer[2];
    EXPECT_NEAR(r, g, 0.1f);
    EXPECT_NEAR(g, b, 0.1f);
}

TEST_F(FilmSimulationTest, OutputClamped_0_1) {
    int width = 64, height = 64;
    auto buffer = createTestBuffer(width, height, 10.0f, 10.0f, 10.0f);  // Overexposed.

    pipeline->ApplyColorGrade(buffer.data(), width, height);

    for (int i = 0; i < width * height * 4; i += 4) {
        EXPECT_LE(buffer[i + 0], 1.0f);
        EXPECT_LE(buffer[i + 1], 1.0f);
        EXPECT_LE(buffer[i + 2], 1.0f);
        EXPECT_GE(buffer[i + 0], 0.0f);
        EXPECT_GE(buffer[i + 1], 0.0f);
        EXPECT_GE(buffer[i + 2], 0.0f);
    }
}

TEST_F(FilmSimulationTest, Interstellar_Preset) {
    FilmConfig cfg = FilmConfig::Interstellar();

    EXPECT_TRUE(IsRepresentedFilmConfig(cfg));
    EXPECT_TRUE(cfg.grain_enabled);
    EXPECT_TRUE(cfg.halation_enabled);
    EXPECT_TRUE(cfg.bloom_enabled);
    EXPECT_TRUE(cfg.vignette_enabled);
}

TEST_F(FilmSimulationTest, DisabledVignetteAndBloomRequireNeutralControls) {
    FilmConfig cfg = FilmConfig::Interstellar();
    cfg.vignette_enabled = false;
    cfg.bloom_enabled = false;
    EXPECT_FALSE(IsRepresentedFilmConfig(cfg));
    cfg.vignette_strength = 0.0f;
    cfg.vignette_radius = 0.0f;
    cfg.vignette_softness = 0.0f;
    cfg.bloom_intensity = 0.0f;
    cfg.bloom_threshold = 0.0f;
    cfg.bloom_radius = 0.0f;
    EXPECT_TRUE(IsRepresentedFilmConfig(cfg));
}

TEST_F(FilmSimulationTest, FullPipeline_DoesNotCrash) {
    int width = 256, height = 179;  // IMAX-ish aspect.
    auto buffer = createTestBuffer(width, height, 0.5f, 0.3f, 0.1f);

    config.grain_enabled = true;
    config.halation_enabled = true;
    config.vignette_enabled = true;
    config.bloom_enabled = true;
    pipeline->SetConfig(config);

    EXPECT_NO_THROW(pipeline->Apply(buffer.data(), width, height, 0));

    for (std::size_t i = 0; i < buffer.size(); ++i) {
        EXPECT_FALSE(std::isnan(buffer[i]));
        EXPECT_FALSE(std::isinf(buffer[i]));
    }
}

}  // namespace
