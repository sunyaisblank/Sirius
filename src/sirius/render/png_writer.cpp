#include "sirius/render/png_writer.h"

#include "sirius/base/atomic_file.h"
#include "sirius/core/display_workers.h"

#define MINIZ_NO_ZLIB_COMPATIBLE_NAMES
#include <miniz.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace sirius::render {
namespace {

using Byte = std::uint8_t;
using Word = std::array<Byte, 4>;

Word BigEndian(std::uint32_t x) {
    return {static_cast<Byte>(x >> 24), static_cast<Byte>(x >> 16), static_cast<Byte>(x >> 8),
            static_cast<Byte>(x)};
}

struct Strip {
    std::vector<Byte> compressed;
    std::uint32_t adler = 0;
    unsigned length = 0;
};

// Each strip starts with an empty dictionary. A sync flush ends on a byte
// boundary and leaves the final-block bit clear for the following strip.
bool Compress(Strip& strip, std::span<const Byte> input, bool last) {
    mz_stream stream{};
    if (mz_deflateInit2(&stream, MZ_BEST_SPEED, MZ_DEFLATED, -MZ_DEFAULT_WINDOW_BITS, 9,
                        MZ_DEFAULT_STRATEGY) != MZ_OK)
        return false;
    stream.next_in = input.data();
    stream.avail_in = static_cast<unsigned>(input.size());
    stream.next_out = strip.compressed.data();
    stream.avail_out = static_cast<unsigned>(strip.compressed.size());
    const int result = mz_deflate(&stream, last ? MZ_FINISH : MZ_SYNC_FLUSH);
    const bool complete =
        result == (last ? MZ_STREAM_END : MZ_OK) && !stream.avail_in && stream.avail_out > 0;
    mz_deflateEnd(&stream);
    if (!complete) return false;
    strip.compressed.resize(stream.total_out);
    strip.adler = static_cast<std::uint32_t>(stream.adler);
    strip.length = static_cast<unsigned>(input.size());
    return true;
}

// Compose Adler-32 over the uncompressed scanlines in image order. Each
// local first sum starts at one, so add the prior offset once per byte.
std::uint32_t AppendAdler(std::uint32_t previous, const Strip& strip) {
    constexpr std::uint32_t modulus = 65521;
    const auto offset = (previous & 65535u) + modulus - 1;
    const auto a = (offset + (strip.adler & 65535u)) % modulus;
    const auto b = ((previous >> 16) + (strip.adler >> 16) +
                    static_cast<std::uint64_t>(strip.length) * offset) %
                   modulus;
    return static_cast<std::uint32_t>(b << 16) | a;
}

bool Publish(const std::string& path, int width, int height, int channels,
             const std::vector<Strip>& strips, std::string* error) {
    std::uint64_t length = 6;  // zlib header and Adler-32
    std::uint32_t adler = 1;
    for (const auto& strip : strips) {
        if (!strip.length) return false;
        length += strip.compressed.size();
        adler = AppendAdler(adler, strip);
    }
    if (length > 0x7fffffff) return false;
    const auto emit = [&](std::ostream& file) {
        const auto write = [&](std::span<const Byte> data) {
            file.write(reinterpret_cast<const char*>(data.data()),
                       static_cast<std::streamsize>(data.size()));
        };
        mz_ulong crc = 0;
        const auto payload = [&](std::span<const Byte> data) {
            crc = mz_crc32(crc, data.data(), data.size());
            write(data);
        };
        const auto begin = [&](std::uint32_t bytes, Word type) {
            write(BigEndian(bytes));
            crc = MZ_CRC32_INIT;
            payload(type);
        };
        const auto end = [&] { write(BigEndian(static_cast<std::uint32_t>(crc))); };
        write(std::array<Byte, 8>{137, 80, 78, 71, 13, 10, 26, 10});
        begin(13, {'I', 'H', 'D', 'R'});
        payload(BigEndian(width));
        payload(BigEndian(height));
        payload(std::array<Byte, 5>{8, static_cast<Byte>(channels == 4 ? 6 : 2), 0, 0, 0});
        end();
        // Declare the encode applied below; 0 is perceptual rendering intent.
        begin(1, {'s', 'R', 'G', 'B'});
        payload(std::array<Byte, 1>{0});
        end();
        begin(static_cast<std::uint32_t>(length), {'I', 'D', 'A', 'T'});
        payload(std::array<Byte, 2>{0x78, 0x01});
        for (const auto& strip : strips) payload(strip.compressed);
        payload(BigEndian(adler));
        end();
        begin(0, {'I', 'E', 'N', 'D'});
        end();
        return file.good();
    };
    return base::WriteFileAtomically(path, emit, error);
}

}  // namespace

template <int Channels>
bool PNGWriter::Encode(const std::string& path, int width, int height, const float* pixels,
                       int worker_limit, std::string* error) {
    if (width <= 0 || height <= 0 || !pixels) return false;
    const std::uint64_t stride = static_cast<std::uint64_t>(width) * Channels + 1;
    if (stride * height > 0x7fffffff) return false;
    // Fixed strip boundaries give identical files independent of scheduling.
    const int rows = std::max(1, static_cast<int>((256 * 1024) / stride));
    const int count = 1 + (height - 1) / rows;
    const int workers =
        std::min(count, core::display_detail::WorkerCount(width, height, worker_limit));
    std::vector<Strip> strips(count);
    for (int i = 0; i < count; ++i) {
        const auto size = std::min(rows, height - i * rows) * stride;
        strips[i].compressed.resize(mz_deflateBound(nullptr, static_cast<mz_ulong>(size)) + 16);
    }
    const auto capacity = std::min(rows, height) * stride;
    std::vector<Byte> scratch(capacity * workers);
    core::display_detail::RunWorkers(workers, [&](int index, int team, auto) {
        auto* input = scratch.data() + capacity * index;
        for (int i = index; i < count; i += team) {
            const int first = i * rows;
            const int lines = std::min(rows, height - first);
            for (int y = 0; y < lines; ++y) {
                const auto* source = pixels + (first + y) * (stride - 1);
                auto* target = input + y * stride;
                *target++ = 1;  // PNG Sub predictor, independent of preceding rows.
                std::array<Byte, Channels> left{};
                for (int x = 0; x < width; ++x) {
                    for (int c = 0; c < Channels; ++c) {
                        const float v = *source++;
                        Byte code;
                        if (c == 3) {
                            if (!std::isfinite(v)) return;
                            code = static_cast<Byte>(std::clamp(v * 255.f + .5f, 0.f, 255.f));
                        } else {
                            const auto encoded = ToSrgb8(v);
                            if (!encoded) return;
                            code = *encoded;
                        }
                        *target++ = static_cast<Byte>(code - left[c]);
                        left[c] = code;
                    }
                }
            }
            if (!Compress(strips[i], {input, static_cast<std::size_t>(lines * stride)},
                          i + 1 == count))
                return;
        }
    });
    return Publish(path, width, height, Channels, strips, error);
}

bool PNGWriter::Write(const std::string& path, const ImageBuffer& buffer) {
    if (!buffer.HasValidShape()) return false;
    return WriteRgb(path, buffer.width, buffer.height, buffer.pixels.data());
}

bool PNGWriter::Write(const std::string& path, const ImageBufferRGBA& buffer) {
    if (!buffer.HasValidShape()) return false;
    return WriteRgba(path, buffer.width, buffer.height, buffer.pixels.data());
}

bool PNGWriter::WriteRgba(const std::string& path, int width, int height, const float* pixels,
                          int worker_limit, std::string* error) {
    return Encode<4>(path, width, height, pixels, worker_limit, error);
}

bool PNGWriter::WriteRgb(const std::string& path, int width, int height, const float* pixels,
                         int worker_limit) {
    return Encode<3>(path, width, height, pixels, worker_limit, nullptr);
}

}  // namespace sirius::render
