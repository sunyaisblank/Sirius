#pragma once

#include <filesystem>
#include <format>
#include <fstream>
#include <random>
#include <string>
#include <system_error>
#include <utility>

namespace sirius::base {

// Win32 limits ordinary paths to 260 characters (248 for directories) unless the
// system and the executable both opt in. The extended-length form always works.
inline std::filesystem::path LongPathSafe(const std::filesystem::path& path) {
#ifdef _WIN32
    std::error_code ec;
    auto absolute = std::filesystem::absolute(path, ec);
    if (ec || absolute.native().size() < 240) return path;
    const std::wstring& full = absolute.make_preferred().native();
    if (full.starts_with(LR"(\\?\)")) return absolute;
    if (full.starts_with(LR"(\\)")) return LR"(\\?\UNC\)" + full.substr(2);
    return LR"(\\?\)" + full;
#else
    return path;
#endif
}

// Leave `target` holding either its previous contents or the complete new ones.
// `write` fills a uniquely named file in the same folder, which then replaces
// the target in one rename. A killed process can leave that temporary file
// behind, but never a truncated target. On failure the temporary is removed and
// `error`, when given, says why.
template <typename Write>
[[nodiscard]] bool WriteFileAtomically(const std::string& target, Write&& write,
                                       std::string* error = nullptr) {
    const auto fail = [error](std::string reason) {
        if (error) *error = std::move(reason);
        return false;
    };
    try {
        const std::filesystem::path path(target);
        std::random_device random;
        // Independent of the target name, which may already be at the limit.
        const auto temporary = LongPathSafe(
            path.parent_path() / std::format(".sirius-{:08x}{:08x}.tmp", random(), random()));
        std::ofstream out(temporary, std::ios::binary | std::ios::noreplace);
        if (!out) return fail("cannot create a temporary file in the output folder");
        struct Cleanup {
            const std::filesystem::path& file;
            std::ofstream& stream;
            ~Cleanup() {
                if (stream.is_open()) stream.close();
                std::error_code ignored;
                std::filesystem::remove(file, ignored);  // Absent once renamed.
            }
        } cleanup{temporary, out};
        if (!write(out)) return fail("cannot write the output data");
        out.close();
        if (!out) return fail("cannot write the output data");
        std::error_code ec;
        std::filesystem::rename(temporary, LongPathSafe(path), ec);
        if (ec)
            return fail(
                "cannot replace the output file (read-only, or open in another program?): " +
                ec.message());
        return true;
    } catch (const std::system_error& failure) {
        return fail(failure.what());
    }
}

}  // namespace sirius::base
