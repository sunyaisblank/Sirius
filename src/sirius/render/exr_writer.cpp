// EXR writer implementation over tinyexr. Ported from OUEW001A.cpp.
//
// This translation unit is the single home of TINYEXR_IMPLEMENTATION for the
// render library; miniz.c (compiled separately) provides the deflate codec.
// Values are stored as float so every finite fp32 radiance value survives
// without half-float overflow.

// miniz must precede tinyexr; it supplies the zlib-compatible codec.
#include "miniz.h"

#define TINYEXR_IMPLEMENTATION
#define TINYEXR_USE_MINIZ 1
#include "sirius/render/exr_writer.h"

#include "tinyexr.h"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <format>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#ifndef SIRIUS_VERSION
#define SIRIUS_VERSION "unknown"
#endif

namespace sirius::render {

namespace {

// Own the bytes that the tinyexr attribute records point into.
struct AttributeStorage {
    std::vector<std::string> values;
    std::vector<EXRAttribute> attributes;
};

AttributeStorage BuildAttributes(const EXRMetadata& meta) {
    AttributeStorage storage;
    std::vector<const char*> names, types;
    const auto add = [&](const char* name, std::string value, const char* type = "string") {
        names.push_back(name);
        types.push_back(type);
        storage.values.push_back(std::move(value));
    };
    // CIE (x, y) of the Rec.709 red, green and blue primaries and D65 white,
    // in the little-endian float layout OpenEXR defines.
    static_assert(std::endian::native == std::endian::little);
    constexpr std::array<float, 8> rec709{0.64f, 0.33f, 0.30f,   0.60f,
                                          0.15f, 0.06f, 0.3127f, 0.3290f};
    const auto primaries = std::bit_cast<std::array<char, sizeof(rec709)>>(rec709);
    add("chromaticities", std::string(primaries.begin(), primaries.end()), "chromaticities");
    add("colorInteropID", "lin_rec709_scene");
    add("siriusSoftware", meta.software_version.empty() ? std::string("Sirius " SIRIUS_VERSION)
                                                        : meta.software_version);
    add("siriusCamera", meta.camera_model);
    add("siriusMetric", meta.metric_type);
    add("siriusBlackHoleMass", std::to_string(meta.black_hole_mass));
    add("siriusBlackHoleSpin", std::to_string(meta.black_hole_spin));
    add("siriusObserverDistance", std::to_string(meta.observer_distance));
    add("siriusObserverInclination", std::to_string(meta.observer_inclination));
    add("siriusSamplesPerPixel", std::to_string(meta.samples_per_pixel));
    add("siriusColorSpace", meta.color_space);
    add("siriusLengthUnit", "geometric-coordinate");
    if (meta.render_time_seconds > 0)
        add("siriusRenderTimeSeconds", std::to_string(meta.render_time_seconds));
    if (!meta.sequence_frame.empty()) add("siriusSequenceFrame", meta.sequence_frame);
    if (meta.disk_outer_m) add("siriusDiskOuterM", std::format("{}", *meta.disk_outer_m));

    storage.attributes.resize(storage.values.size());
    for (std::size_t i = 0; i < storage.values.size(); ++i) {
        EXRAttribute& attribute = storage.attributes[i];
        std::memset(&attribute, 0, sizeof(attribute));
        std::strncpy(attribute.name, names[i], sizeof(attribute.name) - 1);
        std::strncpy(attribute.type, types[i], sizeof(attribute.type) - 1);
        attribute.value = reinterpret_cast<unsigned char*>(storage.values[i].data());
        attribute.size = static_cast<int>(storage.values[i].size());
    }
    return storage;
}

bool AllFinite(const float* pixels, std::size_t count) {
    return std::all_of(pixels, pixels + count, [](float value) { return std::isfinite(value); });
}

// Encode in memory, then publish. These are the bytes SaveEXRImageToFile writes.
bool SaveExr(const std::string& path, const EXRImage& image, const EXRHeader& header,
             std::string* error) {
    unsigned char* memory = nullptr;
    const char* err = nullptr;
    const std::size_t size = SaveEXRImageToMemory(&image, &header, &memory, &err);
    const std::unique_ptr<unsigned char, decltype(&std::free)> release(memory, &std::free);
    if (err) FreeEXRErrorMessage(err);
    if (size == 0 || !memory) return false;
    return base::WriteFileAtomically(
        path,
        [&](std::ostream& out) {
            out.write(reinterpret_cast<const char*>(memory), static_cast<std::streamsize>(size));
            return out.good();
        },
        error);
}

bool WriteRgbFloat(const std::string& path, int width, int height, const float* pixels,
                   const EXRMetadata& meta) {
    if (width <= 0 || height <= 0 || !pixels) {
        return false;
    }
    const std::size_t pixel_count = static_cast<std::size_t>(width) * height;
    if (!AllFinite(pixels, pixel_count * 3)) return false;

    std::vector<float> r(pixel_count);
    std::vector<float> g(pixel_count);
    std::vector<float> b(pixel_count);

    for (std::size_t i = 0; i < pixel_count; ++i) {
        r[i] = pixels[i * 3 + 0];
        g[i] = pixels[i * 3 + 1];
        b[i] = pixels[i * 3 + 2];
    }

    EXRHeader header;
    InitEXRHeader(&header);

    EXRImage image;
    InitEXRImage(&image);

    image.num_channels = 3;
    image.width = width;
    image.height = height;

    // EXR convention: channels in B, G, R order.
    float* images[3] = {b.data(), g.data(), r.data()};
    image.images = reinterpret_cast<unsigned char**>(images);

    EXRChannelInfo channelInfo[3];
    std::memset(channelInfo, 0, sizeof(channelInfo));

    std::strncpy(channelInfo[0].name, "B", 255);
    std::strncpy(channelInfo[1].name, "G", 255);
    std::strncpy(channelInfo[2].name, "R", 255);

    header.channels = channelInfo;
    header.num_channels = 3;

    // Store fp32 in the file: converting a finite value above 65504 to half
    // would create infinity and violate the output-integrity contract.
    int pixelTypes[3] = {TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT};
    int requestedPixelTypes[3] = {TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT,
                                  TINYEXR_PIXELTYPE_FLOAT};

    header.pixel_types = pixelTypes;
    header.requested_pixel_types = requestedPixelTypes;

    AttributeStorage attributes = BuildAttributes(meta);
    header.num_custom_attributes = static_cast<int>(attributes.attributes.size());
    header.custom_attributes = attributes.attributes.data();
    header.compression_type = TINYEXR_COMPRESSIONTYPE_ZIP;

    return SaveExr(path, image, header, nullptr);
}

// Write an interleaved RGBA float buffer to EXR (channels stored A, B, G, R).
bool WriteRgbaFloat(const std::string& path, int width, int height, const float* pixels,
                    const EXRMetadata& meta, std::string* error) {
    if (width <= 0 || height <= 0 || !pixels) {
        return false;
    }
    const std::size_t pixel_count = static_cast<std::size_t>(width) * height;
    if (!AllFinite(pixels, pixel_count * 4)) return false;

    std::vector<float> r(pixel_count);
    std::vector<float> g(pixel_count);
    std::vector<float> b(pixel_count);
    std::vector<float> a(pixel_count);

    for (std::size_t i = 0; i < pixel_count; ++i) {
        r[i] = pixels[i * 4 + 0];
        g[i] = pixels[i * 4 + 1];
        b[i] = pixels[i * 4 + 2];
        a[i] = pixels[i * 4 + 3];
    }

    EXRHeader header;
    InitEXRHeader(&header);

    EXRImage image;
    InitEXRImage(&image);

    image.num_channels = 4;
    image.width = width;
    image.height = height;

    // EXR convention: channels in A, B, G, R order.
    float* images[4] = {a.data(), b.data(), g.data(), r.data()};
    image.images = reinterpret_cast<unsigned char**>(images);

    EXRChannelInfo channelInfo[4];
    std::memset(channelInfo, 0, sizeof(channelInfo));

    std::strncpy(channelInfo[0].name, "A", 255);
    std::strncpy(channelInfo[1].name, "B", 255);
    std::strncpy(channelInfo[2].name, "G", 255);
    std::strncpy(channelInfo[3].name, "R", 255);

    header.channels = channelInfo;
    header.num_channels = 4;

    int pixelTypes[4] = {TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT,
                         TINYEXR_PIXELTYPE_FLOAT};
    int requestedPixelTypes[4] = {TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT,
                                  TINYEXR_PIXELTYPE_FLOAT, TINYEXR_PIXELTYPE_FLOAT};

    header.pixel_types = pixelTypes;
    header.requested_pixel_types = requestedPixelTypes;

    AttributeStorage attributes = BuildAttributes(meta);
    header.num_custom_attributes = static_cast<int>(attributes.attributes.size());
    header.custom_attributes = attributes.attributes.data();
    header.compression_type = TINYEXR_COMPRESSIONTYPE_ZIP;

    return SaveExr(path, image, header, error);
}

}  // namespace

bool EXRWriter::WriteExr(const std::string& path, const ImageBuffer& buffer,
                         const EXRMetadata& meta) {
    if (!buffer.HasValidShape()) return false;

    return WriteRgbFloat(path, buffer.width, buffer.height, buffer.pixels.data(), meta);
}

bool EXRWriter::WriteExr(const std::string& path, const ImageBufferRGBA& buffer,
                         const EXRMetadata& meta) {
    return WriteExrRgba(path, buffer.width, buffer.height, buffer.pixels, meta);
}

bool EXRWriter::WriteExrRgba(const std::string& path, int width, int height,
                             std::span<const float> pixels, const EXRMetadata& meta,
                             std::string* error) {
    if (width <= 0 || height <= 0 ||
        static_cast<std::uint64_t>(width) * height * 4 != pixels.size())
        return false;

    return WriteRgbaFloat(path, width, height, pixels.data(), meta, error);
}

std::expected<LinearExposure, std::string> ReadLinearExposure(const std::string& path,
                                                              bool header_only) {
    EXRVersion version{};
    if (ParseEXRVersionFromFile(&version, path.c_str()) != TINYEXR_SUCCESS || version.tiled ||
        version.multipart || version.non_image)
        return std::unexpected("expected a single scanline EXR");
    EXRHeader header{};
    InitEXRHeader(&header);
    if (ParseEXRHeaderFromFile(&header, &version, path.c_str(), nullptr) != TINYEXR_SUCCESS)
        return std::unexpected("cannot read EXR header");
    const std::unique_ptr<EXRHeader, decltype(&FreeEXRHeader)> release(&header, FreeEXRHeader);
    const auto& box = header.data_window;
    if (box.min_x != 0 || box.min_y != 0 || box.max_x < 0 || box.max_y < 0 || box.max_x >= 8192 ||
        box.max_y >= 8192 || header.num_channels != 4 ||
        header.compression_type != TINYEXR_COMPRESSIONTYPE_ZIP || header.line_order != 0)
        return std::unexpected("unsupported EXR layout");
    for (int c = 0; c < 4; ++c) {
        const auto& channel = header.channels[c];
        if (channel.name[0] != "ABGR"[c] || channel.name[1] != 0 || channel.x_sampling != 1 ||
            channel.y_sampling != 1 || header.pixel_types[c] != TINYEXR_PIXELTYPE_FLOAT)
            return std::unexpected("expected full resolution float RGBA");
    }

    LinearExposure result;
    bool linear = false;
    for (int i = 0; i < header.num_custom_attributes; ++i) {
        const auto& a = header.custom_attributes[i];
        if (std::strcmp(a.type, "string") != 0 || a.size <= 0) continue;
        const std::string_view value(reinterpret_cast<const char*>(a.value),
                                     static_cast<std::size_t>(a.size));
        if (std::strcmp(a.name, "siriusColorSpace") == 0) linear = value == "Sirius linear RGB";
        if (std::strcmp(a.name, "siriusCamera") == 0) result.camera_model = value;
        if (std::strcmp(a.name, "siriusSequenceFrame") == 0) result.sequence_frame = value;
    }
    if (!linear) return std::unexpected("expected Sirius linear RGB");
    auto& image = result.image;
    image.width = box.max_x + 1;
    image.height = box.max_y + 1;
    if (header_only) return result;

    EXRImage planes{};
    InitEXRImage(&planes);
    if (LoadEXRImageFromFile(&planes, &header, path.c_str(), nullptr) != TINYEXR_SUCCESS)
        return std::unexpected("cannot decode EXR pixels");
    const std::unique_ptr<EXRImage, decltype(&FreeEXRImage)> cleanup(&planes, FreeEXRImage);
    if (planes.width != image.width || planes.height != image.height || planes.num_channels != 4 ||
        !planes.images)
        return std::unexpected("inconsistent EXR image");
    image.Allocate(planes.width, planes.height);
    for (std::size_t i = 0; i < image.pixels.size(); i += 4) {
        for (int c = 0; c < 4; ++c)
            image.pixels[i + c] = reinterpret_cast<const float*>(planes.images[3 - c])[i / 4];
    }
    if (!AllFinite(image.pixels.data(), image.pixels.size()))
        return std::unexpected("non-finite EXR pixels");
    return result;
}

std::expected<LinearSky, std::string> ReadLinearSky(std::span<const unsigned char> bytes) {
    float* data = nullptr;
    const char* reason = nullptr;
    LinearSky sky;
    const int status =
        LoadEXRFromMemory(&data, &sky.width, &sky.height, bytes.data(), bytes.size(), &reason);
    const std::unique_ptr<float, decltype(&std::free)> release(data, std::free);
    if (status != TINYEXR_SUCCESS || !data) {
        std::string message = reason ? reason : "cannot decode EXR pixels";
        FreeEXRErrorMessage(reason);
        return std::unexpected(std::move(message));
    }
    const auto count = static_cast<std::size_t>(sky.width) * static_cast<std::size_t>(sky.height);
    const std::shared_ptr<float[]> rgb(new float[3 * count]);
    for (std::size_t i = 0; i < count; ++i) std::copy_n(data + 4 * i, 3, rgb.get() + 3 * i);
    sky.rgb = rgb;
    return sky;
}

std::optional<std::pair<int, int>> ExrImageSize(const std::string& path) {
    EXRVersion version{};
    if (ParseEXRVersionFromFile(&version, path.c_str()) != TINYEXR_SUCCESS || version.multipart)
        return std::nullopt;
    EXRHeader header{};
    InitEXRHeader(&header);
    if (ParseEXRHeaderFromFile(&header, &version, path.c_str(), nullptr) != TINYEXR_SUCCESS)
        return std::nullopt;
    const std::unique_ptr<EXRHeader, decltype(&FreeEXRHeader)> release(&header, FreeEXRHeader);
    const auto& box = header.data_window;
    return std::pair{box.max_x - box.min_x + 1, box.max_y - box.min_y + 1};
}

}  // namespace sirius::render
