/// Declares the solid and dashed strokes and the markers of the line plots.
#pragma once

#include <imgui.h>

#include <vector>

/// Color, width in pixels, dash pattern, and marker with its radius in pixels, numbered as in the line of a plot.
struct StrokeStyle {
    ImU32 color = 0; float width = 1.0f; int dash = 0, marker = 0; float radius = 0.0f;
};

/// Draws a clipped line with its markers in pixels, broken at non-finite points and covering every pixel once when translucent.
void drawStroke(ImDrawList& list, const std::vector<ImVec2>& points, const StrokeStyle& style, const ImVec4& clip, bool has_stencil);
