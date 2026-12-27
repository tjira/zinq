/// Declares the solid and dashed strokes and the markers of the line plots.
#pragma once

#include <imgui.h>

#include <vector>

/// Color, width in pixels, dash pattern, and marker with its radius in pixels, numbered as in the line of a plot.
struct StrokeStyle {
    ImU32 color = 0; float width = 1.0f; int dash = 0, marker = 0; float radius = 0.0f;
};

/// Draws a line through points in pixels with its markers, clipped to a rectangle and interrupted at points that are not finite.
/// A translucent line covers every pixel only once if the framebuffer has several samples and a stencil buffer.
void drawStroke(ImDrawList& list, const std::vector<ImVec2>& points, const StrokeStyle& style, const ImVec4& clip, bool has_stencil);
