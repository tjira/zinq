/// Draws the lines of the plots as continuous strokes, which have no gaps or darker spots between their segments.
#include "viewer_stroke.hpp"

#include <glad/gl.h>

#include <algorithm>
#include <cmath>

/// Smallest distance in pixels between two points of a stroke, below which they are merged.
static constexpr float kMinDistance = 0.25f;

/// Smallest width in pixels for which the corners of a stroke are visibly rounded.
static constexpr float kRoundedWidth = 3.0f;

/// Largest number of points passed to ImGui at once, whose vertices are counted by 16-bit integers.
static constexpr size_t kMaxPoints = 8192;

/// Lengths of the drawn and skipped parts of the dashed, dotted, and dash-dotted lines in multiples of the line width.
static const std::vector<float> kDashes[] = { {}, { 3.7f, 1.6f }, { 1.0f, 1.65f }, { 6.4f, 1.6f, 1.0f, 1.6f } };

/// Returns the length of a vector in pixels.
static double norm(double x, double y) { return std::sqrt(x * x + y * y); }

/// Makes the following draw commands cover every sample only once.
static void beginCoverage(const ImDrawList*, const ImDrawCmd*) {
    glDisable(GL_SCISSOR_TEST); glClearStencil(0); glClear(GL_STENCIL_BUFFER_BIT); glEnable(GL_SCISSOR_TEST);

    glEnable(GL_STENCIL_TEST); glStencilFunc(GL_EQUAL, 0, 0xFF); glStencilOp(GL_KEEP, GL_KEEP, GL_INCR);
}

/// Returns to drawing without the stencil buffer.
static void endCoverage(const ImDrawList*, const ImDrawCmd*) { glDisable(GL_STENCIL_TEST); }

/// Draws the marker centered at a point, where the filled shapes have no outline.
static void drawMarker(ImDrawList& list, const ImVec2& center, const StrokeStyle& style) {
    const float r = style.radius, d = r * std::sqrt(0.5f), h = r * std::sqrt(0.75f);

    const auto at = [&center](float x, float y) { return ImVec2(center.x + x, center.y + y); };

    const auto stroke = [&](float x, float y) { list.AddLine(at(-x, -y), at(x, y), style.color, style.width); };

    switch (style.marker) {
        case  1: list.AddCircleFilled(center, r, style.color); break;
        case  2: list.AddRectFilled(at(-d, -d), at(d, d), style.color); break;
        case  3: list.AddQuadFilled(at(0, -r), at(r, 0), at(0, r), at(-r, 0), style.color); break;
        case  4: list.AddTriangleFilled(at(0, -r), at(h, 0.5f * r), at(-h, 0.5f * r), style.color); break;
        case  5: list.AddTriangleFilled(at(0, r), at(-h, -0.5f * r), at(h, -0.5f * r), style.color); break;
        case  6: list.AddTriangleFilled(at(-r, 0), at(0.5f * r, -h), at(0.5f * r, h), style.color); break;
        case  7: list.AddTriangleFilled(at(r, 0), at(-0.5f * r, h), at(-0.5f * r, -h), style.color); break;
        case  8: stroke(d, d); stroke(d, -d); break;
        case  9: stroke(r, 0); stroke(0, r); break;
        case 10: stroke(0, r); stroke(h, 0.5f * r); stroke(h, -0.5f * r); break;
    }
}

/// Builds the continuous parts of a stroke from consecutive segments, which are clipped before they are divided into dashes.
struct StrokePath {
    ImDrawList& list; const StrokeStyle& style; ImVec4 clip; bool covered; std::vector<ImVec2> points; double phase = 0.0;

    /// Adds the segment between two points to the stroke.
    void add(const ImVec2& a, const ImVec2& b) {
        const double dx = double(b.x) - a.x, dy = double(b.y) - a.y, length = norm(dx, dy); double start = 0.0, end = 1.0;

        const bool v1 = clipSide(-dx, a.x - clip.x, start, end);
        const bool v2 = clipSide( dx, clip.z - a.x, start, end);
        const bool v3 = clipSide(-dy, a.y - clip.y, start, end);
        const bool v4 = clipSide( dy, clip.w - a.y, start, end);

        const bool visible = v1 && v2 && v2 && v3 && v4;

        if (!visible || start > 0.0) flush();

        if (visible) {
            const auto at = [&](double t) { return ImVec2(static_cast<float>(a.x + t * dx), static_cast<float>(a.y + t * dy)); };

            if (style.dash == 0) {
                append(at(start)); append(at(end));
            }

            else addDashes(at, start * length, end * length, length);
        }

        if (!visible || end < 1.0) flush();

        phase += length;
    }

    /// Draws the collected points and starts a new part.
    void flush() {
        size_t first = 0;

        for (size_t i = 1; i + 1 < points.size(); ++i) if (const bool corner = isCorner(i); corner || i - first + 1 == kMaxPoints) {
            drawPart(first, i); first = i;

            if (corner && (covered || isOpaque()) && style.width >= kRoundedWidth) {
                list.AddCircleFilled(points[i], 0.5f * style.width, style.color);
            }
        }

        if (points.size() > 1) drawPart(first, points.size() - 1);

        points.clear();
    }

private:
    /// Restricts the parameters of a segment to one side of the clipping rectangle, returning false when nothing remains.
    static bool clipSide(double direction, double distance, double& start, double& end) {
        if (direction == 0.0) return distance >= 0.0;

        const double t = distance / direction;

        if (direction < 0.0) start = std::max(start, t);

        else end = std::min(end, t);

        return start < end;
    }

    /// Returns whether the color has no transparency.
    bool isOpaque() const { return style.color >> IM_COL32_A_SHIFT == 0xFF; }

    /// Appends a point unless it coincides with the last one.
    void append(const ImVec2& point) {
        if (points.empty() || norm(point.x - points.back().x, point.y - points.back().y) >= kMinDistance) points.push_back(point);
    }

    /// Divides the part of a segment between two distances from its start into dashes, which continue those of the previous segments.
    template <typename Position>
    void addDashes(const Position& at, double from, double to, double length) {
        const std::vector<float>& pattern = kDashes[style.dash]; double period = 0.0;

        for (const float part : pattern) period += part * style.width;

        const double visible = std::min(to - from, norm(clip.z - clip.x, clip.w - clip.y));

        double begin = -std::fmod(phase + from, period);

        while (begin < visible) for (size_t i = 0; i < pattern.size(); ++i) {
            const double end = begin + pattern[i] * style.width, a = std::max(begin, 0.0), b = std::min(end, visible);

            if (a < b && i % 2 == 0) {
                append(at((from + a) / length)); append(at((from + b) / length));
            }

            if (a < b && i % 2 == 1) flush();

            begin = end;
        }
    }

    /// Returns whether the segments at a point are not joined by extending their edges, which would make a long tip at a sharp corner.
    bool isCorner(size_t i) const {
        const ImVec2 &p = points[i - 1], &q = points[i], &r = points[i + 1]; const float a = static_cast<float>(norm(q.x - p.x, q.y - p.y));

        const float b = static_cast<float>(norm(r.x - q.x, r.y - q.y));

        const float cosine = ((q.x - p.x) * (r.x - q.x) + (q.y - p.y) * (r.y - q.y)) / (a * b);

        if (covered) return style.width * std::sqrt(std::max(0.0f, 1.0f - cosine * cosine)) > kMinDistance || cosine < 0.0f;

        if (!isOpaque()) return cosine < -0.5f;

        return cosine < 0.5f || 0.5f * style.width * std::sqrt((1.0f - cosine) / (1.0f + cosine)) > std::min(a, b);
    }

    /// Draws the points between two indices, including both of them, without a gap between their segments.
    void drawPart(size_t first, size_t last) {
        list.AddPolyline(points.data() + first, static_cast<int>(last - first + 1), style.color, style.width);
    }
};

/// Draws a line through points in pixels with its markers, clipped to a rectangle and interrupted at points that are not finite.
void drawStroke(ImDrawList& list, const std::vector<ImVec2>& points, const StrokeStyle& style, const ImVec4& clip, bool has_stencil) {
    const float margin = style.width + style.radius; const ImDrawListFlags flags = list.Flags;

    const ImVec4 bounds(clip.x - margin, clip.y - margin, clip.z + margin, clip.w + margin);

    const auto finite = [](const ImVec2& point) { return std::isfinite(point.x) && std::isfinite(point.y); };

    const bool covered = has_stencil && style.color >> IM_COL32_A_SHIFT != 0xFF; StrokePath path{list, style, bounds, covered, {}};

    if (covered) {
        list.AddCallback(beginCoverage, nullptr); list.Flags &= ~(ImDrawListFlags_AntiAliasedLines | ImDrawListFlags_AntiAliasedFill);
    }

    for (size_t i = 1; i < points.size(); ++i) {
        if (finite(points[i - 1]) && finite(points[i])) path.add(points[i - 1], points[i]);

        else path.flush();
    }

    path.flush();

    if (style.marker > 0) for (const ImVec2& point : points) {
        if (point.x >= bounds.x && point.x <= bounds.z && point.y >= bounds.y && point.y <= bounds.w) drawMarker(list, point, style);
    }

    if (covered) {
        list.AddCallback(endCoverage, nullptr); list.Flags = flags;
    }
}
