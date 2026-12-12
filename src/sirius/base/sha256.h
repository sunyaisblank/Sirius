#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <expected>
#include <filesystem>
#include <fstream>
#include <limits>
#include <span>
#include <string>
#include <string_view>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(_MSC_VER)
#include <cpuid.h>
#include <immintrin.h>
#define SIRIUS_X86_SHA256 1
#endif

namespace sirius::base {
namespace detail {

class Sha256Accumulator {
  public:
    bool Update(std::span<const std::uint8_t> input) {
        if (input.size() > std::numeric_limits<std::uint64_t>::max() - total_bytes_) {
            return false;
        }
        total_bytes_ += input.size();
        if (input.empty()) return true;
        if (buffer_size_) {
            const auto prefix = std::min(input.size(), buffer_.size() - buffer_size_);
            std::memcpy(buffer_.data() + buffer_size_, input.data(), prefix);
            buffer_size_ += prefix;
            if (buffer_size_ != buffer_.size()) return true;
            Transform(buffer_);
            buffer_size_ = 0;
            input = input.subspan(prefix);
        }
        const auto whole = input.size() - input.size() % buffer_.size();
        if (whole) {
            Compress(input.first(whole));
            input = input.subspan(whole);
        }
        if (!input.empty()) {
            std::memcpy(buffer_.data(), input.data(), input.size());
            buffer_size_ = input.size();
        }
        return true;
    }

    std::array<std::uint8_t, 32> Finalize() {
        const std::uint64_t bit_count = total_bytes_ * 8U;
        buffer_[buffer_size_++] = 0x80U;
        if (buffer_size_ > 56U) {
            while (buffer_size_ < buffer_.size()) buffer_[buffer_size_++] = 0U;
            Transform(buffer_);
            buffer_size_ = 0;
        }
        while (buffer_size_ < 56U) buffer_[buffer_size_++] = 0U;
        for (std::size_t index = 0; index < 8U; ++index) {
            buffer_[63U - index] =
                static_cast<std::uint8_t>(bit_count >> static_cast<unsigned>(index * 8U));
        }
        Transform(buffer_);

        std::array<std::uint8_t, 32> digest{};
        for (std::size_t word = 0; word < state_.size(); ++word) {
            for (std::size_t byte = 0; byte < 4U; ++byte) {
                digest[word * 4U + byte] = static_cast<std::uint8_t>(
                    state_[word] >> static_cast<unsigned>((3U - byte) * 8U));
            }
        }
        return digest;
    }

  private:
    static constexpr std::array<std::uint32_t, 64> kRoundConstants = {
        0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U,
        0xab1c5ed5U, 0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU,
        0x9bdc06a7U, 0xc19bf174U, 0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU,
        0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU, 0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
        0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U, 0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU,
        0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U, 0xa2bfe8a1U, 0xa81a664bU,
        0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U, 0x19a4c116U,
        0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
        0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U,
        0xc67178f2U,
    };

#ifdef SIRIUS_X86_SHA256
    static bool SupportsSha() {
        unsigned a, b, c, d;
        if (!__get_cpuid(1, &a, &b, &c, &d) || !(c & bit_SSSE3) || !(c & bit_SSE4_1)) return false;
        return __get_cpuid_count(7, 0, &a, &b, &c, &d) && (b & bit_SHA);
    }

    // Keep the chaining state in SHA256RNDS2 order across a run of complete
    // blocks. All loads may be unaligned, including after a partial prefix.
    __attribute__((target("sha,ssse3,sse4.1"))) void CompressSha(
        std::span<const std::uint8_t> blocks) {
        const auto swap = _mm_setr_epi8(3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8, 15, 14, 13, 12);
        auto* first = reinterpret_cast<__m128i*>(state_.data());
        auto* second = reinterpret_cast<__m128i*>(state_.data() + 4);
        const auto abcd = _mm_shuffle_epi32(_mm_loadu_si128(first), 0xb1);
        const auto efgh = _mm_shuffle_epi32(_mm_loadu_si128(second), 0x1b);
        auto abef = _mm_alignr_epi8(abcd, efgh, 8);
        auto cdgh = _mm_blend_epi16(efgh, abcd, 0xf0);
        for (std::size_t i = 0; i < blocks.size(); i += 64) {
            const auto saved_abef = abef;
            const auto saved_cdgh = cdgh;
            __m128i words[4]{};
            for (int group = 0; group < 16; ++group) {
                const int slot = group % 4;
                if (group < 4) {
                    const auto* bytes = blocks.data() + i + 16 * group;
                    words[slot] = _mm_shuffle_epi8(
                        _mm_loadu_si128(reinterpret_cast<const __m128i*>(bytes)), swap);
                } else {
                    // Four rolling vectors hold the last sixteen schedule words.
                    const auto prev = words[(slot + 3) % 4];
                    const auto w7 = _mm_alignr_epi8(prev, words[(slot + 2) % 4], 4);
                    const auto partial = _mm_sha256msg1_epu32(words[slot], words[(slot + 1) % 4]);
                    words[slot] = _mm_sha256msg2_epu32(_mm_add_epi32(partial, w7), prev);
                }
                const auto* k = kRoundConstants.data() + 4 * group;
                const auto wk = _mm_add_epi32(words[slot],
                                              _mm_loadu_si128(reinterpret_cast<const __m128i*>(k)));
                cdgh = _mm_sha256rnds2_epu32(cdgh, abef, wk);
                abef = _mm_sha256rnds2_epu32(abef, cdgh, _mm_shuffle_epi32(wk, 0x0e));
            }
            abef = _mm_add_epi32(abef, saved_abef);
            cdgh = _mm_add_epi32(cdgh, saved_cdgh);
        }
        const auto a = _mm_shuffle_epi32(abef, 0x1b);
        const auto b = _mm_shuffle_epi32(cdgh, 0xb1);
        _mm_storeu_si128(first, _mm_blend_epi16(a, b, 0xf0));
        _mm_storeu_si128(second, _mm_alignr_epi8(b, a, 8));
    }
#endif

    void Compress(std::span<const std::uint8_t> blocks) {
#ifdef SIRIUS_X86_SHA256
        static const bool accelerated = SupportsSha();
        if (accelerated) return CompressSha(blocks);
#endif
        for (std::size_t i = 0; i < blocks.size(); i += 64)
            Transform(std::span<const std::uint8_t, 64>(blocks.data() + i, 64));
    }

    void Transform(std::span<const std::uint8_t, 64> block) {
        std::array<std::uint32_t, 64> words{};
        for (std::size_t index = 0; index < 16U; ++index) {
            const std::size_t offset = index * 4U;
            words[index] = (static_cast<std::uint32_t>(block[offset]) << 24U) |
                           (static_cast<std::uint32_t>(block[offset + 1U]) << 16U) |
                           (static_cast<std::uint32_t>(block[offset + 2U]) << 8U) |
                           static_cast<std::uint32_t>(block[offset + 3U]);
        }
        for (std::size_t index = 16U; index < words.size(); ++index) {
            const std::uint32_t s0 = std::rotr(words[index - 15U], 7) ^
                                     std::rotr(words[index - 15U], 18) ^ (words[index - 15U] >> 3U);
            const std::uint32_t s1 = std::rotr(words[index - 2U], 17) ^
                                     std::rotr(words[index - 2U], 19) ^ (words[index - 2U] >> 10U);
            words[index] = words[index - 16U] + s0 + words[index - 7U] + s1;
        }

        std::uint32_t a = state_[0];
        std::uint32_t b = state_[1];
        std::uint32_t c = state_[2];
        std::uint32_t d = state_[3];
        std::uint32_t e = state_[4];
        std::uint32_t f = state_[5];
        std::uint32_t g = state_[6];
        std::uint32_t h = state_[7];
        for (std::size_t index = 0; index < words.size(); ++index) {
            const std::uint32_t sum1 = std::rotr(e, 6) ^ std::rotr(e, 11) ^ std::rotr(e, 25);
            const std::uint32_t choice = (e & f) ^ (~e & g);
            const std::uint32_t temporary1 =
                h + sum1 + choice + kRoundConstants[index] + words[index];
            const std::uint32_t sum0 = std::rotr(a, 2) ^ std::rotr(a, 13) ^ std::rotr(a, 22);
            const std::uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
            const std::uint32_t temporary2 = sum0 + majority;
            h = g;
            g = f;
            f = e;
            e = d + temporary1;
            d = c;
            c = b;
            b = a;
            a = temporary1 + temporary2;
        }
        state_[0] += a;
        state_[1] += b;
        state_[2] += c;
        state_[3] += d;
        state_[4] += e;
        state_[5] += f;
        state_[6] += g;
        state_[7] += h;
    }

    std::array<std::uint32_t, 8> state_ = {
        0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU,
        0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U,
    };
    std::array<std::uint8_t, 64> buffer_{};
    std::size_t buffer_size_ = 0;
    std::uint64_t total_bytes_ = 0;
};

#ifdef SIRIUS_X86_SHA256
#undef SIRIUS_X86_SHA256
#endif

inline std::string Hex(const std::array<std::uint8_t, 32>& digest) {
    constexpr std::string_view kDigits = "0123456789abcdef";
    std::string result(64U, '0');
    for (std::size_t index = 0; index < digest.size(); ++index) {
        result[index * 2U] = kDigits[digest[index] >> 4U];
        result[index * 2U + 1U] = kDigits[digest[index] & 0x0fU];
    }
    return result;
}

}  // namespace detail

inline std::expected<std::string, std::string> Sha256Hex(std::span<const std::uint8_t> input) {
    detail::Sha256Accumulator accumulator;
    if (!accumulator.Update(input)) return std::unexpected("SHA-256 input is too large");
    return detail::Hex(accumulator.Finalize());
}

inline std::expected<std::string, std::string> Sha256Hex(std::string_view input) {
    return Sha256Hex(std::span(reinterpret_cast<const std::uint8_t*>(input.data()), input.size()));
}

inline std::expected<std::string, std::string> Sha256File(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) return std::unexpected("file is unreadable: " + path.string());
    detail::Sha256Accumulator accumulator;
    std::array<char, 65536> buffer{};
    while (input) {
        input.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        const std::streamsize count = input.gcount();
        if (count > 0) {
            const auto bytes = std::span(reinterpret_cast<const std::uint8_t*>(buffer.data()),
                                         static_cast<std::size_t>(count));
            if (!accumulator.Update(bytes)) {
                return std::unexpected("file is too large for SHA-256 length encoding: " +
                                       path.string());
            }
        }
    }
    if (!input.eof()) return std::unexpected("file read failed: " + path.string());
    return detail::Hex(accumulator.Finalize());
}

}  // namespace sirius::base
