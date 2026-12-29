/// Converts between the UTF-8 paths exchanged with zinq, GLFW, and ImGui and the native paths of the operating system.
#pragma once

#include <filesystem>
#include <string>

/// Returns the native path of a UTF-8 string, which keeps characters outside the ANSI code page on Windows.
inline std::filesystem::path nativePath(const std::string& utf8) {
    return std::filesystem::u8path(utf8);
}

/// Returns the UTF-8 string of a native path.
inline std::string utf8Path(const std::filesystem::path& path) {
    const auto text = path.u8string();

    return std::string(text.begin(), text.end());
}
