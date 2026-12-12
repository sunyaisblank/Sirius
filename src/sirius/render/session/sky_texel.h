#pragma once

#include <array>
#include <cstring>
#include <span>

#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#endif

namespace sirius::render::detail {

// Preserve byte / 255.0f rounding. A rounded reciprocal changes some colours.
inline std::array<float, 4> DecodeSkyTexel(std::span<const unsigned char, 4> texel) {
#if defined(__SSE2__) || defined(_M_X64)
    // Read just one RGBA pixel, including at the end of the final scanline.
    int bytes;
    std::memcpy(&bytes, texel.data(), sizeof(bytes));
    const auto zero = _mm_setzero_si128();
    const auto words = _mm_unpacklo_epi8(_mm_cvtsi32_si128(bytes), zero);
    const auto values = _mm_cvtepi32_ps(_mm_unpacklo_epi16(words, zero));
    std::array<float, 4> rgba;
    _mm_storeu_ps(rgba.data(), _mm_div_ps(values, _mm_set1_ps(255.0f)));
    return rgba;
#else
    static constexpr auto normalized = [] {
        std::array<float, 256> table{};
        for (std::size_t i = 0; i < table.size(); ++i) table[i] = static_cast<float>(i) / 255.0f;
        return table;
    }();
    return {normalized[texel[0]], normalized[texel[1]], normalized[texel[2]], normalized[texel[3]]};
#endif
}

}  // namespace sirius::render::detail
