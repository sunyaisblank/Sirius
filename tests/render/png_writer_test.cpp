// PNG writer tests. Ported from TSOF009A.cpp.
//
// Exercises the sRGB encode on write and decodes the result back (the transfer
// function is applied exactly once: linear in, sRGB out). Assertions and
// tolerances are identical to the legacy suite.

#include "sirius/render/png_writer.h"

#include "sirius/render/image_buffer.h"

#include <gtest/gtest.h>

// Decode side of the round-trip. The stb_image decoder implementation is
// provided once by the render library (stb_impl.cpp); this TU only needs the
// declarations and links against those symbols, so it must NOT define the
// implementation macro itself.
#include <stb_image.h>

#define MINIZ_NO_ZLIB_COMPATIBLE_NAMES
#include "support/scoped_temporary_directory.h"
#include <miniz.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace sirius::render;

TEST(PNGWriterTest, WriteImageBuffer) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_buffer.png";

    std::filesystem::remove(testPath);

    ImageBuffer buffer;
    buffer.Allocate(8, 8);

    for (int y = 0; y < 8; ++y) {
        for (int x = 0; x < 8; ++x) {
            float r = static_cast<float>(x) / 7.0f;
            float g = static_cast<float>(y) / 7.0f;
            float b = 0.5f;
            buffer.SetPixel(x, y, r, g, b);
        }
    }

    EXPECT_TRUE(PNGWriter::Write(testPath, buffer));
    EXPECT_TRUE(std::filesystem::exists(testPath));

    std::filesystem::remove(testPath);
}

TEST(PNGWriterTest, WriteImageBufferRGBA) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_rgba.png";

    std::filesystem::remove(testPath);

    ImageBufferRGBA buffer;
    buffer.Allocate(8, 8);

    for (int y = 0; y < 8; ++y) {
        for (int x = 0; x < 8; ++x) {
            float val = ((x + y) % 2 == 0) ? 1.0f : 0.0f;
            float alpha = 0.5f + 0.5f * val;
            buffer.SetPixel(x, y, val, val, val, alpha);
        }
    }

    EXPECT_TRUE(PNGWriter::Write(testPath, buffer));
    EXPECT_TRUE(std::filesystem::exists(testPath));

    std::filesystem::remove(testPath);
}

TEST(PNGWriterTest, GammaCorrection) {
    // Linear 0.5 should become ~0.735 in sRGB.
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_gamma.png";

    std::filesystem::remove(testPath);

    ImageBuffer buffer;
    buffer.Allocate(1, 1);
    buffer.SetPixel(0, 0, 0.5f, 0.5f, 0.5f);

    EXPECT_TRUE(PNGWriter::Write(testPath, buffer));

    EXPECT_TRUE(std::filesystem::exists(testPath));

    auto fileSize = std::filesystem::file_size(testPath);
    EXPECT_GT(fileSize, 0);
    EXPECT_LT(fileSize, 1000);  // 1x1 PNG should be tiny.

    std::filesystem::remove(testPath);
}

TEST(PNGWriterTest, LargeImage) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_large.png";

    std::filesystem::remove(testPath);

    ImageBuffer buffer;
    buffer.Allocate(256, 256);

    for (int y = 0; y < 256; ++y) {
        for (int x = 0; x < 256; ++x) {
            float r = static_cast<float>(x) / 255.0f;
            float g = static_cast<float>(y) / 255.0f;
            float b = static_cast<float>(x + y) / 510.0f;
            buffer.SetPixel(x, y, r, g, b);
        }
    }

    EXPECT_TRUE(PNGWriter::Write(testPath, buffer));
    EXPECT_TRUE(std::filesystem::exists(testPath));

    auto fileSize = std::filesystem::file_size(testPath);
    EXPECT_GT(fileSize, 1000);
    EXPECT_LT(fileSize, 500000);

    std::filesystem::remove(testPath);
}

TEST(PNGWriterTest, EmptyBuffer) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_empty.png";

    ImageBuffer buffer;
    // Not allocated - should fail gracefully.

    EXPECT_FALSE(PNGWriter::Write(testPath, buffer));
}

TEST(PNGWriterTest, ZeroSizeBuffer) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_zero.png";

    EXPECT_FALSE(PNGWriter::WriteRgb(testPath, 0, 0, nullptr));
}

TEST(PNGWriterTest, NullPixels) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_null.png";

    EXPECT_FALSE(PNGWriter::WriteRgb(testPath, 10, 10, nullptr));
}

TEST(PNGWriterTest, NonFiniteRadianceIsRejected) {
    const std::string path =
        (std::filesystem::temp_directory_path() / "sirius_nonfinite_must_not_write.png").string();
    std::filesystem::remove(path);
    const float pixels[] = {0.0f, std::numeric_limits<float>::quiet_NaN(), 0.0f};
    EXPECT_FALSE(PNGWriter::WriteRgb(path, 1, 1, pixels));
    EXPECT_FALSE(std::filesystem::exists(path));
}

TEST(PNGWriterTest, MalformedBufferShapesAreRejected) {
    const std::string rgb_path =
        (std::filesystem::temp_directory_path() / "sirius_malformed_rgb.png").string();
    const std::string rgba_path =
        (std::filesystem::temp_directory_path() / "sirius_malformed_rgba.png").string();
    std::filesystem::remove(rgb_path);
    std::filesystem::remove(rgba_path);

    ImageBuffer rgb(2, 2);
    rgb.pixels.pop_back();
    ImageBufferRGBA rgba(2, 2);
    rgba.pixels.pop_back();

    EXPECT_FALSE(PNGWriter::Write(rgb_path, rgb));
    EXPECT_FALSE(PNGWriter::Write(rgba_path, rgba));
    EXPECT_FALSE(std::filesystem::exists(rgb_path));
    EXPECT_FALSE(std::filesystem::exists(rgba_path));
}

namespace {

std::uint8_t expectedSRGB8(float linear) {
    float clamped = std::clamp(linear, 0.0f, 1.0f);
    float srgb = (clamped <= 0.0031308f) ? 12.92f * clamped
                                         : 1.055f * std::pow(clamped, 1.0f / 2.4f) - 0.055f;
    return static_cast<std::uint8_t>(std::clamp(srgb * 255.0f + 0.5f, 0.0f, 255.0f));
}

}  // namespace

TEST(PNGWriterTest, DecodeRoundTripMatchesSRGBEncoding) {
    std::string testPath =
        std::filesystem::temp_directory_path().string() + "/sirius_test_png_roundtrip.png";
    std::filesystem::remove(testPath);

    const int W = 8, H = 4;
    ImageBuffer buffer;
    buffer.Allocate(W, H);
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            buffer.SetPixel(x, y, static_cast<float>(x) / (W - 1), static_cast<float>(y) / (H - 1),
                            0.5f);
        }
    }

    ASSERT_TRUE(PNGWriter::Write(testPath, buffer));

    int width = 0, height = 0, channels = 0;
    unsigned char* data = stbi_load(testPath.c_str(), &width, &height, &channels, 3);
    ASSERT_NE(data, nullptr) << stbi_failure_reason();
    ASSERT_EQ(width, W);
    ASSERT_EQ(height, H);

    int worst = 0;
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            float r, g, b;
            buffer.GetPixel(x, y, r, g, b);
            const std::uint8_t expected[3] = {expectedSRGB8(r), expectedSRGB8(g), expectedSRGB8(b)};
            for (int c = 0; c < 3; ++c) {
                int actual = data[(y * W + x) * 3 + c];
                worst = std::max(worst, std::abs(actual - expected[c]));
            }
        }
    }
    // PNG is lossless; only the quantisation rounding itself may differ.
    EXPECT_LE(worst, 1);

    stbi_image_free(data);
    std::filesystem::remove(testPath);
}

TEST(PNGWriterTest, ParallelStripsProduceOneCheckedStreamWithExactRgbAndLinearAlpha) {
    const sirius::test::ScopedTemporaryDirectory dir("png-strips");
    constexpr int width = 821, height = 653;
    for (int channels : {3, 4}) {
        std::vector<float> pixels(width * height * channels);
        std::vector<unsigned char> expected(pixels.size());
        std::uint32_t state = 31;
        for (std::size_t i = 0; i < pixels.size(); ++i) {
            state = state * 1664525u + 1013904223u;
            pixels[i] = static_cast<float>(state >> 16) / 65535.f;
            expected[i] = i % channels == 3 ? static_cast<unsigned char>(pixels[i] * 255.f + .5f)
                                            : *sirius::core::colour::TryEncodeSrgb8(pixels[i]);
        }
        const auto path = (dir.path() / "sample.png").string();
        const auto encode = [&](int workers) {
            return channels == 4 ? PNGWriter::WriteRgba(path, width, height, pixels.data(), workers)
                                 : PNGWriter::WriteRgb(path, width, height, pixels.data(), workers);
        };
        const auto read = [&] {
            std::ifstream file(path, std::ios::binary);
            return std::vector<unsigned char>(std::istreambuf_iterator<char>(file), {});
        };
        ASSERT_TRUE(encode(1));
        const auto file = read();
        ASSERT_TRUE(encode(4));
        ASSERT_EQ(read(), file);
        // The APNG assembler accepts precisely IHDR, sRGB, a single IDAT and IEND.
        // stb decodes the pixels but does not enforce the zlib checksum.
        const auto word = [&](std::size_t offset) {
            std::uint32_t value = 0;
            for (int k = 0; k < 4; ++k) value = (value << 8) | file.at(offset + k);
            return value;
        };
        ASSERT_GT(file.size(), 70u);
        ASSERT_EQ(word(33), 1u);
        ASSERT_EQ(word(37), 0x73524742u);  // sRGB
        EXPECT_EQ(file[41], 0);            // Perceptual rendering intent.
        EXPECT_EQ(word(42), mz_crc32(MZ_CRC32_INIT, file.data() + 37, 5));
        const auto length = word(46);
        ASSERT_EQ(file.size(), static_cast<std::size_t>(length) + 70);
        ASSERT_EQ(word(50), 0x49444154u);
        ASSERT_EQ(word(62 + length), 0x49454e44u);
        EXPECT_EQ(word(54 + length), mz_crc32(MZ_CRC32_INIT, file.data() + 50, length + 4));
        std::vector<unsigned char> scanlines((width * channels + 1) * height);
        mz_ulong actual = static_cast<mz_ulong>(scanlines.size());
        ASSERT_EQ(mz_uncompress(scanlines.data(), &actual, file.data() + 54, length), MZ_OK);
        EXPECT_EQ(actual, scanlines.size());
        int w = 0, h = 0, c = 0;
        const std::unique_ptr<unsigned char, decltype(&stbi_image_free)> decoded(
            stbi_load(path.c_str(), &w, &h, &c, 0), stbi_image_free);
        ASSERT_TRUE(decoded) << stbi_failure_reason();
        ASSERT_EQ(w, width);
        ASSERT_EQ(h, height);
        ASSERT_EQ(c, channels);
        EXPECT_TRUE(std::equal(expected.begin(), expected.end(), decoded.get()));
        pixels.back() = std::numeric_limits<float>::infinity();
        EXPECT_FALSE(encode(4));
        EXPECT_EQ(read(), file);
    }
}
