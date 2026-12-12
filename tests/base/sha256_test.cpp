#include "sirius/base/sha256.h"

#include <gtest/gtest.h>

#include "support/scoped_temporary_directory.h"

#include <fstream>
#include <string>
#include <string_view>

namespace sirius::base {
namespace {

TEST(Sha256Tests, EmptyStringMatchesNistKnownAnswer) {
    const auto digest = Sha256Hex(std::string_view{});
    ASSERT_TRUE(digest.has_value()) << digest.error();
    EXPECT_EQ(*digest,
              "e3b0c44298fc1c149afbf4c8996fb924"
              "27ae41e4649b934ca495991b7852b855");
}

TEST(Sha256Tests, AbcMatchesNistKnownAnswer) {
    const auto digest = Sha256Hex("abc");
    ASSERT_TRUE(digest.has_value()) << digest.error();
    EXPECT_EQ(*digest,
              "ba7816bf8f01cfea414140de5dae2223"
              "b00361a396177a9cb410ff61f20015ad");
}

TEST(Sha256Tests, MultiBlockPaddingMatchesNistKnownAnswer) {
    const auto digest = Sha256Hex(
        "abcdbcdecdefdefgefghfghighijhijk"
        "ijkljklmklmnlmnomnopnopq");
    ASSERT_TRUE(digest.has_value()) << digest.error();
    EXPECT_EQ(*digest,
              "248d6a61d20638b8e5c026930c3e6039"
              "a33ce45964ff2167f6ecedd419db06c1");
}

TEST(Sha256Tests, CompleteBlocksMatchFragmentedUnalignedStreams) {
    // One-byte updates exercise the portable block transform even on
    // machines with hardware SHA. Straddle padding and map batch boundaries.
    std::array<std::uint8_t, 41027> data{};
    for (std::size_t i = 0; i < data.size(); ++i)
        data[i] = static_cast<std::uint8_t>(i * 73 + i / 113);
    for (const int length :
         {0, 1, 55, 56, 63, 64, 65, 119, 120, 127, 128, 129, 40959, 40960, 41024}) {
        const auto bytes = std::span(data).subspan(1, length);
        const auto whole = Sha256Hex(bytes);
        ASSERT_TRUE(whole);
        for (const int step : {1, 7, 40, 64, 65, 127, 4096, 40960}) {
            detail::Sha256Accumulator stream;
            auto remaining = bytes;
            while (!remaining.empty()) {
                const auto chunk = remaining.first(std::min<std::size_t>(step, remaining.size()));
                ASSERT_TRUE(stream.Update(chunk));
                ASSERT_TRUE(stream.Update({}));
                remaining = remaining.subspan(chunk.size());
            }
            EXPECT_EQ(detail::Hex(stream.Finalize()), *whole) << length << " bytes, step " << step;
        }
    }
}

TEST(Sha256Tests, FileStreamingMatchesTheSameKnownAnswer) {
    sirius::test::ScopedTemporaryDirectory temporary("sirius-sha256");
    const auto path = temporary.path() / "abc.bin";
    {
        std::ofstream output(path, std::ios::binary);
        ASSERT_TRUE(output.good());
        output << "abc";
    }
    const auto digest = Sha256File(path);
    ASSERT_TRUE(digest.has_value()) << digest.error();
    EXPECT_EQ(*digest,
              "ba7816bf8f01cfea414140de5dae2223"
              "b00361a396177a9cb410ff61f20015ad");
}

TEST(Sha256Tests, MillionByteFileMatchesNistKnownAnswerAcrossReadChunks) {
    const std::string payload(1'000'000U, 'a');
    const auto memory_digest = Sha256Hex(payload);
    ASSERT_TRUE(memory_digest.has_value()) << memory_digest.error();
    EXPECT_EQ(*memory_digest,
              "cdc76e5c9914fb9281a1c7e284d73e67"
              "f1809a48a497200e046d39ccc7112cd0");

    sirius::test::ScopedTemporaryDirectory temporary("sirius-sha256-million");
    const auto path = temporary.path() / "million-a.bin";
    {
        std::ofstream output(path, std::ios::binary);
        ASSERT_TRUE(output.good());
        output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        ASSERT_TRUE(output.good());
    }
    const auto file_digest = Sha256File(path);
    ASSERT_TRUE(file_digest.has_value()) << file_digest.error();
    EXPECT_EQ(*file_digest, *memory_digest);
}

}  // namespace
}  // namespace sirius::base
