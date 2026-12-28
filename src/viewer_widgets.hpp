/// Provides the status colors, the layout scaling, and the widgets shared by the panels of the viewer.
#pragma once

#include <imgui.h>

/// Color of errors, critical values, and failed calculations.
inline constexpr ImVec4 kRed(1.00f, 0.42f, 0.42f, 1.0f);

/// Color of warnings, large values, and everything that belongs to the edit mode.
inline constexpr ImVec4 kAmber(1.00f, 0.75f, 0.30f, 1.0f);

/// Color of finished calculations and complete molecules.
inline constexpr ImVec4 kGreen(0.45f, 0.85f, 0.55f, 1.0f);

/// Color of running calculations and highlighted output lines.
inline constexpr ImVec4 kBlue(0.45f, 0.78f, 1.00f, 1.0f);

/// Converts a layout length in unscaled pixels to physical pixels using the monitor DPI scale.
inline float px(float length) {
    return length * ImGui::GetStyle().FontScaleDpi;
}

/// Shows a hover tooltip with an explanation of the preceding widget.
inline void hint(const char* text) {
    ImGui::SetItemTooltip("%s", text);
}

/// Edits a real number with a slider that also clamps typed values to its range.
inline bool slider(const char* label, float* value, float lo, float hi, const char* format) {
    return ImGui::SliderFloat(label, value, lo, hi, format, ImGuiSliderFlags_AlwaysClamp);
}

/// Edits an integer with a slider that also clamps typed values to its range.
inline bool slider(const char* label, int* value, int lo, int hi, const char* format = "%d") {
    return ImGui::SliderInt(label, value, lo, hi, format, ImGuiSliderFlags_AlwaysClamp);
}

/// Shows a directory followed by a button that copies its path to the clipboard.
inline void copyablePath(const char* format, const char* path) {
    ImGui::TextDisabled(format, path); ImGui::SameLine();

    if (ImGui::SmallButton("Copy Path")) ImGui::SetClipboardText(path);
}
