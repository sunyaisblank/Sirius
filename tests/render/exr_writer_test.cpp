// EXR round-trip tests. Ported from TSOF011A.cpp.
//
// Writes a known HDR gradient and reads it back with tinyexr's loader (the same
// library the writer uses), validating the encode-decode pair end to end. EXR is
// the HDR interchange format: values above 1.0 must survive.

#include "sirius/render/exr_writer.h"

#include "sirius/render/image_buffer.h"
#include "sirius/render/png_writer.h"

#include <gtest/gtest.h>

#include "support/scoped_temporary_directory.h"
#include <tinyexr.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <vector>

using namespace sirius::render;

namespace {

std::string tempPath(const char* name) {
    return (std::filesystem::temp_directory_path() / name).string();
}

}  // namespace

TEST(EXRRoundTripTests, HDRGradientSurvivesWriteAndRead) {
    const std::string path = tempPath("sirius_test_roundtrip.exr");
    std::filesystem::remove(path);

    const int W = 16, H = 8;
    ImageBufferRGBA buffer(W, H);
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            // HDR values beyond 1.0 on purpose.
            buffer.SetPixel(x, y, 0.25f * x,  // R: 0 .. 3.75
                            2.0f * y,         // G: 0 .. 14
                            0.5f,             // B: constant
                            1.0f);
        }
    }

    EXRMetadata meta;
    meta.metric_type = "Kerr";
    meta.disk_outer_m = 42.5f;
    ASSERT_TRUE(EXRWriter::WriteExr(path, buffer, meta));
    ASSERT_TRUE(std::filesystem::exists(path));

    EXRVersion version{};
    ASSERT_EQ(ParseEXRVersionFromFile(&version, path.c_str()), TINYEXR_SUCCESS);
    EXRHeader header{};
    InitEXRHeader(&header);
    const char* header_error = nullptr;
    ASSERT_EQ(ParseEXRHeaderFromFile(&header, &version, path.c_str(), &header_error),
              TINYEXR_SUCCESS)
        << (header_error ? header_error : "unknown EXR header error");
    std::string metric_attribute, radius_attribute;
    std::string colour_attribute, interop_attribute, software_attribute, time_attribute;
    std::string primaries_type, primaries;
    for (int i = 0; i < header.num_custom_attributes; ++i) {
        const EXRAttribute& attribute = header.custom_attributes[i];
        const std::string value(reinterpret_cast<const char*>(attribute.value),
                                static_cast<std::size_t>(attribute.size));
        if (std::string(attribute.name) == "siriusDiskOuterM") radius_attribute = value;
        if (std::string(attribute.name) == "siriusMetric") metric_attribute = value;
        if (std::string(attribute.name) == "siriusColorSpace") colour_attribute = value;
        if (std::string(attribute.name) == "colorInteropID") interop_attribute = value;
        if (std::string(attribute.name) == "siriusSoftware") software_attribute = value;
        if (std::string(attribute.name) == "siriusRenderTimeSeconds") time_attribute = value;
        if (std::string(attribute.name) == "chromaticities") {
            primaries_type = attribute.type;
            primaries = value;
        }
    }
    EXPECT_EQ(metric_attribute, "Kerr");
    EXPECT_EQ(radius_attribute, "42.5");
    EXPECT_EQ(colour_attribute, "Sirius linear RGB");
    EXPECT_EQ(interop_attribute, "lin_rec709_scene");
    EXPECT_EQ(software_attribute.rfind("Sirius ", 0), 0u) << software_attribute;
    EXPECT_EQ(software_attribute.find("unknown"), std::string::npos) << software_attribute;
    EXPECT_TRUE(time_attribute.empty());  // No measured time, no attribute.
    // ITU-R BT.709 primaries with the D65 white point.
    EXPECT_EQ(primaries_type, "chromaticities");
    const float rec709[8] = {0.64f, 0.33f, 0.30f, 0.60f, 0.15f, 0.06f, 0.3127f, 0.3290f};
    ASSERT_EQ(primaries.size(), sizeof(rec709));
    EXPECT_EQ(std::memcmp(primaries.data(), rec709, sizeof(rec709)), 0);
    FreeEXRHeader(&header);

    float* rgba = nullptr;
    int width = 0, height = 0;
    const char* err = nullptr;
    int ret = LoadEXR(&rgba, &width, &height, path.c_str(), &err);
    ASSERT_EQ(ret, TINYEXR_SUCCESS) << (err ? err : "unknown tinyexr error");
    ASSERT_EQ(width, W);
    ASSERT_EQ(height, H);

    // The file stores fp32 so the round trip should be substantially tighter
    // than half-float precision.
    double worstRel = 0.0;
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            std::size_t idx = (static_cast<std::size_t>(y) * W + x) * 4;
            const float expected[3] = {0.25f * x, 2.0f * y, 0.5f};
            for (int c = 0; c < 3; ++c) {
                double denom = std::max(1.0, static_cast<double>(expected[c]));
                worstRel = std::max(worstRel, std::abs(rgba[idx + c] - expected[c]) / denom);
            }
        }
    }
    EXPECT_LT(worstRel, 1e-6) << "pixel data degraded beyond fp32 precision";

    std::free(rgba);
    std::filesystem::remove(path);
}

TEST(EXRRoundTripTests, PngDeclaresItsSrgbEncode) {
    const sirius::test::ScopedTemporaryDirectory dir("png-srgb");
    const auto path = dir.path() / "tagged.png";
    const float pixels[4] = {0.25f, 0.5f, 1.0f, 1.0f};
    ASSERT_TRUE(sirius::render::PNGWriter::WriteRgba(path.string(), 1, 1, pixels));
    std::ifstream file(path, std::ios::binary);
    const std::string bytes{std::istreambuf_iterator<char>(file), {}};
    // Signature (8) and IHDR (25), then sRGB with perceptual intent and its CRC.
    ASSERT_GE(bytes.size(), 46u);
    EXPECT_EQ(bytes.substr(33, 13), std::string("\0\0\0\1sRGB\0\xae\xce\x1c\xe9", 13));
}

TEST(EXRRoundTripTests, WriteFailsCleanlyOnBadPath) {
    ImageBufferRGBA buffer(4, 4);
    EXPECT_FALSE(EXRWriter::WriteExr("/nonexistent-dir-sirius/out.exr", buffer));
}

TEST(EXRRoundTripTests, NonFiniteRadianceIsRejected) {
    ImageBufferRGBA buffer(1, 1);
    buffer.pixels[0] = std::numeric_limits<float>::infinity();
    const std::string path = tempPath("sirius_nonfinite_must_not_write.exr");
    std::filesystem::remove(path);
    EXPECT_FALSE(EXRWriter::WriteExr(path, buffer));
    EXPECT_FALSE(std::filesystem::exists(path));
}

TEST(EXRRoundTripTests, PpmRgbaBoundaryAppliesExactlyOneSrgbEncode) {
    const std::string path = tempPath("sirius_ppm_srgb_boundary.ppm");
    std::filesystem::remove(path);
    const float pixels[] = {
        0.0f,  0.5f,  1.0f, 0.25f,  // alpha is not transfer encoded or written
        -1.0f, 0.25f, 2.0f, 1.0f,
    };

    ASSERT_TRUE(EXRWriter::WritePpmRgba(path, 2, 1, pixels));
    std::ifstream file(path, std::ios::binary);
    ASSERT_TRUE(file);
    const std::vector<unsigned char> bytes{std::istreambuf_iterator<char>(file),
                                           std::istreambuf_iterator<char>()};
    const std::string header = "P6\n2 1\n255\n";
    const std::vector<unsigned char> expected(header.begin(), header.end());
    std::vector<unsigned char> expected_file = expected;
    expected_file.insert(expected_file.end(), {0, 188, 255, 0, 137, 255});
    EXPECT_EQ(bytes, expected_file);
    file.close();
    std::filesystem::remove(path);
}

TEST(EXRRoundTripTests, MalformedBufferShapesAreRejectedByEveryPublicWriter) {
    ImageBuffer buffer(2, 2);
    buffer.pixels.pop_back();
    const std::string exr_path = tempPath("sirius_malformed.exr");
    const std::string ppm_path = tempPath("sirius_malformed.ppm");
    const std::string pfm_path = tempPath("sirius_malformed.pfm");
    std::filesystem::remove(exr_path);
    std::filesystem::remove(ppm_path);
    std::filesystem::remove(pfm_path);

    EXPECT_FALSE(EXRWriter::WriteExr(exr_path, buffer));
    EXPECT_FALSE(EXRWriter::WritePpm(ppm_path, buffer));
    EXPECT_FALSE(EXRWriter::WritePfm(pfm_path, buffer));
    EXPECT_FALSE(std::filesystem::exists(exr_path));
    EXPECT_FALSE(std::filesystem::exists(ppm_path));
    EXPECT_FALSE(std::filesystem::exists(pfm_path));

    ImageBufferRGBA rgba(2, 2);
    rgba.pixels.pop_back();
    EXPECT_FALSE(EXRWriter::WriteExr(exr_path, rgba));
}

namespace {

std::string Contents(const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(file), {}};
}

std::ptrdiff_t EntryCount(const std::filesystem::path& directory) {
    return std::distance(std::filesystem::directory_iterator(directory), {});
}

}  // namespace

TEST(OutputReplacementTests, FailedWriteKeepsThePreviousFileAndNoTemporary) {
    const sirius::test::ScopedTemporaryDirectory dir("replace-failed");
    const auto target = dir.path() / "frame.png";
    std::ofstream(target) << "previous";
    std::string error;
    EXPECT_FALSE(sirius::base::WriteFileAtomically(
        target.string(),
        [&](std::ostream& out) {
            out << "partial" << std::flush;
            EXPECT_EQ(Contents(target), "previous");
            return false;
        },
        &error));
    EXPECT_FALSE(error.empty());
    EXPECT_EQ(Contents(target), "previous");
    EXPECT_EQ(EntryCount(dir.path()), 1);
}

TEST(OutputReplacementTests, EveryImageWriterReplacesAnExistingTarget) {
    const sirius::test::ScopedTemporaryDirectory dir("replace-existing");
    const float pixels[4] = {0.25f, 0.5f, 1.0f, 1.0f};
    for (const std::string extension : {"exr", "png", "ppm"}) {
        SCOPED_TRACE(extension);
        const auto target = dir.path() / ("frame." + extension);
        const auto path = target.string();
        const auto write = [&](std::string* error) {
            if (extension == "exr") return EXRWriter::WriteExrRgba(path, 1, 1, pixels, {}, error);
            if (extension == "png")
                return sirius::render::PNGWriter::WriteRgba(path, 1, 1, pixels, 1, error);
            return EXRWriter::WritePpmRgba(path, 1, 1, pixels, error);
        };
        std::string error;
        ASSERT_TRUE(write(&error)) << error;
        const auto expected = Contents(target);
        std::ofstream(target) << "stale";
        ASSERT_TRUE(write(&error)) << error;
        EXPECT_EQ(Contents(target), expected);
#ifdef _WIN32
        // The MSVC stream shares reading and writing, but not deletion.
        const std::ifstream holder(target, std::ios::binary);
        ASSERT_TRUE(holder.is_open());
        EXPECT_FALSE(write(&error));
        EXPECT_NE(error.find("cannot replace"), std::string::npos) << error;
        EXPECT_EQ(Contents(target), expected);
#endif
    }
    EXPECT_EQ(EntryCount(dir.path()), 3);
}

TEST(OutputReplacementTests, LongNonAsciiPathIsWritten) {
    using sirius::base::LongPathSafe;
    const sirius::test::ScopedTemporaryDirectory dir("replace-long");
    std::vector<std::filesystem::path> folders;
    auto folder = dir.path();
    while (folder.native().size() < 300) {
        folder /= std::filesystem::path(u8"d\u00e9j\u00e0-vu-0123456789-0123456789");
        ASSERT_TRUE(std::filesystem::create_directory(LongPathSafe(folder)));
        folders.push_back(folder);
    }
    const auto target = folder / std::filesystem::path(u8"\u00e9toile.ppm");
    const float pixels[4] = {0.25f, 0.5f, 1.0f, 1.0f};
    std::string error;
    EXPECT_TRUE(EXRWriter::WritePpmRgba(target.string(), 1, 1, pixels, &error)) << error;
    EXPECT_TRUE(std::filesystem::exists(LongPathSafe(target)));
    EXPECT_EQ(EntryCount(LongPathSafe(folder)), 1);
    std::filesystem::remove(LongPathSafe(target));
    for (auto it = folders.rbegin(); it != folders.rend(); ++it)
        std::filesystem::remove(LongPathSafe(*it));
}
