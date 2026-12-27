/// Renders interactive line plots filling their own window or an image for print.
#include <glad/gl.h>

#include "viewer.h"
#include "viewer_gui.hpp"
#include "viewer_image.hpp"
#include "viewer_stroke.hpp"
#include "viewer_window.hpp"

#include <imgui.h>
#include <imgui_internal.h>
#include <implot.h>
#include <implot_internal.h>
#include <imgui_impl_opengl3.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>

/// Fraction of the data range left free below and above the lines when the vertical axis is fitted.
static constexpr double kFitMargin = 0.05;

/// Size of an unscaled pixel in points on paper, which prints the interface text of 15 pixels with a height of 8 points.
static constexpr double kPrintPixel = 8.0 / 15.0;

/// Spaces before the text of a legend, which extend the area of the color drawn by ImPlot for a sample of the line.
static constexpr const char* kLegendSpace = "     ";

/// Radius of the markers in unscaled pixels of a line without a width.
static constexpr float kMarkerRadius = 4.0f;

/// Width and height of the window for a single plot in screen coordinates.
static constexpr int kWindowWidth = 960, kWindowHeight = 720;

/// Factor enlarging the text of the plots in the window over the rest of the interface, since the window is larger than an image.
static constexpr float kWindowText = 1.4f;

/// Width of the text fields with the labels of a plot in multiples of the font size.
static constexpr float kLabelWidth = 10.0f;

/// Width of the fields with the limits of an axis in multiples of the font size.
static constexpr float kLimitWidth = 6.0f;

/// Largest fraction of the width and height of the screen covered by a window with more plots.
static constexpr double kScreenFraction = 0.9;

/// Number of redraws after an event, which let ImGui process all queued inputs and settle its layout.
static constexpr int kRedraws = 4;

/// Scales the axes for an image and selects black text and light grid lines on a white background, or keeps the dark theme.
static void applyPrintStyle(bool light) {
    ImPlotStyle& style = ImPlot::GetStyle(); const float scale = ImGui::GetStyle().FontScaleDpi;

    style.MajorTickLen = style.MinorTickLen = ImVec2(5.0f * scale, 5.0f * scale); style.PlotMinSize = ImVec2(0.0f, 0.0f);

    style.PlotBorderSize = 0.0f;

    for (ImVec2* padding : { &style.LabelPadding, &style.LegendPadding, &style.LegendInnerPadding, &style.LegendSpacing }) {
        *padding = ImVec2(padding->x * scale, padding->y * scale);
    }

    if (!light) return;

    const ImVec4 white(1.0f, 1.0f, 1.0f, 1.0f), black(0.0f, 0.0f, 0.0f, 1.0f), gray(0.87f, 0.87f, 0.87f, 1.0f); style.MinorAlpha = 1.0f;

    style.Colors[ImPlotCol_FrameBg]    = style.Colors[ImPlotCol_PlotBg]       = style.Colors[ImPlotCol_LegendBg] = white;
    style.Colors[ImPlotCol_TitleText]  = style.Colors[ImPlotCol_LegendText]   = style.Colors[ImPlotCol_AxisText] = black;
    style.Colors[ImPlotCol_PlotBorder] = style.Colors[ImPlotCol_AxisTick]                                        = black;
    style.Colors[ImPlotCol_AxisGrid]   = style.Colors[ImPlotCol_LegendBorder]                                    =  gray;
}

/// Separates neighboring '#' characters by a space of zero width, since ImGui hides the text after two of them.
static std::string visibleText(const std::string& text) {
    std::string result;

    for (size_t i = 0; i < text.size(); ++i) {
        result += text[i];

        if (text[i] == '#' && (i + 1 == text.size() || text[i + 1] == '#')) result += "\u200B";
    }

    return result;
}

/// Returns the number of significant digits that distinguish the ticks of an axis, which grows for a narrow range far from zero.
static int tickDigits(const ImPlotRange& range) {
    const double ratio = std::max(std::abs(range.Min), std::abs(range.Max)) / range.Size();

    return std::isfinite(ratio) ? std::clamp(static_cast<int>(std::ceil(std::log10(ratio))) + 3, 6, 15) : 6;
}

/// Writes a tick label with a power of ten instead of an exponent, at all ticks of a logarithmic axis if any of them needs it.
static int formatTick(double value, char* text, int size, void* data) {
    static constexpr const char* kDigits[] = { "⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹" };

    const ImPlotAxis& axis = *static_cast<const ImPlotAxis*>(data); char number[32];

    const bool has_powers = axis.Scale == ImPlotScale_Log10 && (axis.Range.Min < 0.99e-4 || axis.Range.Max > 0.99e6);

    const bool has_glyphs = ImGui::GetFont()->IsGlyphInFont(0x2074) && ImGui::GetFont()->IsGlyphInFont(0x207B);

    const bool scientific = has_powers && has_glyphs; const int digits = tickDigits(axis.Range);

    std::snprintf(number, sizeof(number), scientific ? "%.*e" : "%.*g", scientific ? digits - 1 : digits, value);

    char* split = std::strchr(number, 'e');

    if (!split || !has_glyphs) return std::snprintf(text, size, "%s", number);

    std::string mantissa(number, split), power; const int exponent = std::atoi(split + 1);

    if (mantissa.find('.') != std::string::npos) mantissa.erase(mantissa.find_last_not_of('0') + 1);

    if (mantissa.back() == '.') mantissa.pop_back();

    for (const char digit : std::to_string(std::abs(exponent))) power += kDigits[digit - '0'];

    const std::string factor = mantissa == "1" ? "" : mantissa == "-1" ? "-" : mantissa + "×";

    return std::snprintf(text, size, "%s10%s%s", factor.c_str(), exponent < 0 ? "⁻" : "", power.c_str());
}

/// Places the ticks of an image as in a window with unscaled pixels, so that their number does not depend on the resolution.
template <ImPlotLocator Locate>
static void locateTicks(ImPlotTicker& ticker, const ImPlotRange& range, float pixels, bool vertical, ImPlotFormatter formatter, void* data) {
    const float scale = ImGui::GetStyle().FontScaleDpi;

    ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase / scale);

    Locate(ticker, range, pixels / scale, vertical, formatter, data);

    ImGui::PopFont(); ticker.MaxSize = ImVec2(0.0f, 0.0f);

    for (ImPlotTick& tick : ticker.Ticks) if (tick.ShowLabel) {
        tick.LabelSize = ImGui::CalcTextSize(ticker.GetText(tick)); ticker.MaxSize = ImMax(ticker.MaxSize, tick.LabelSize);
    }
}

/// Outcome of saving an image, which is too large when the graphics card cannot hold it.
enum class ImageStatus { Saved, TooLarge, NotWritten };

/// Owns the ImPlot context, which must be destroyed before the ImGui context it draws with.
struct PlotContext {
    /// Creates the ImPlot context and leaves space for the half of a tick label beyond the end of the axis.
    PlotContext() {
        ImPlot::CreateContext(); ImPlotStyle& style = ImPlot::GetStyle(); const float scale = ImGui::GetStyle().FontScaleDpi;

        style.PlotPadding = ImVec2(24.0f * scale, 10.0f * scale);
    }

    /// Destroys the ImPlot context.
    ~PlotContext() { ImPlot::DestroyContext(); }
};

/// Owns separate ImGui and ImPlot contexts for an image and makes the previous ones current again at the end.
struct ImageContext {
    ImGuiContext* gui = ImGui::GetCurrentContext(); ImPlotContext* plot = ImPlot::GetCurrentContext();

    std::unique_ptr<PlotContext> own_plot;

    /// Creates the contexts with the style of the image, scaled from unscaled pixels to the pixels of the framebuffer.
    ImageContext(const ViewerImage& image, int width, int height) {
        ImGui::SetCurrentContext(nullptr); ImPlot::SetCurrentContext(nullptr); ImGui::CreateContext();

        ImGuiIO& io = ImGui::GetIO(); io.IniFilename = nullptr; io.DeltaTime = 1.0f / 60.0f;

        io.DisplaySize = ImVec2(static_cast<float>(width), static_cast<float>(height));

        applyUiStyle(static_cast<float>(image.dpi / 72.0 * kPrintPixel)); ImGui_ImplOpenGL3_Init("#version 330 core");

        own_plot = std::make_unique<PlotContext>(); applyPrintStyle(!image.dark);
    }

    /// Destroys the contexts and restores the previous ones.
    ~ImageContext() {
        own_plot.reset(); ImGui_ImplOpenGL3_Shutdown(); ImGui::DestroyContext();

        ImGui::SetCurrentContext(gui); ImPlot::SetCurrentContext(plot);
    }

    /// Forbids copies, since the contexts have a single owner.
    ImageContext(const ImageContext&) = delete;

    /// Forbids copies, since the contexts have a single owner.
    ImageContext& operator=(const ImageContext&) = delete;
};

/// Range, scale, and settings of an axis at the moment when an image of the window is saved.
struct AxisView {
    ImPlotAxisFlags flags = ImPlotAxisFlags_None; ImPlotScale scale = ImPlotScale_Linear; ImPlotRange range;

    /// Copies the state of an axis.
    void capture(const ImPlotAxis& axis) {
        flags = axis.Flags & ~(ImPlotAxisFlags_AutoFit | ImPlotAxisFlags_RangeFit); scale = axis.Scale; range = axis.Range;
    }

    /// Sets the axis up with exactly the copied range.
    void setup(ImAxis axis, const char* label) const {
        ImPlot::SetupAxis(axis, label, flags); ImPlot::SetupAxisScale(axis, scale);

        ImPlot::SetupAxisLimits(axis, range.Min, range.Max, ImPlotCond_Always);
    }
};

/// State of the plot in the window that its image repeats, including the settings changed by the menus.
struct PlotView {
    AxisView x, y; ImPlotFlags flags = 0; ImPlotLocation location = 0; ImPlotLegendFlags legend_flags = 0; std::vector<bool> shown;

    ImRect frame; bool is_kept = false;

    /// Copies the state of the current plot.
    void capture(const ViewerPlot& plot) {
        const ImPlotPlot& current = *ImPlot::GetCurrentPlot(); shown.assign(plot.nline, true);

        frame = current.FrameRect;

        x.capture(current.Axes[ImAxis_X1]); y.capture(current.Axes[ImAxis_Y1]);

        flags = current.Flags; location = current.Items.Legend.Location; legend_flags = current.Items.Legend.Flags;

        for (size_t i = 0; i < plot.nline; ++i) if (const ImPlotItem* item = ImPlot::GetItem(plot.lines[i].label)) shown[i] = item->Show;
    }

    /// Returns the copied state to the current plot during its setup if it was forgotten by ImPlot, including its limits.
    void restore() {
        if (!is_kept) return;

        ImPlotPlot& current = *ImPlot::GetCurrentPlot(); is_kept = false;

        for (const ImAxis index : { ImAxis_X1, ImAxis_Y1 }) {
            const AxisView& state = index == ImAxis_X1 ? x : y; ImPlotAxis& axis = current.Axes[index];

            ImPlot::SetupAxisLimits(index, state.range.Min, state.range.Max);

            axis.Flags = state.flags | (axis.Flags & ImPlotAxisFlags_RangeFit);
        }

        current.Flags = flags; current.Items.Legend.Location = location; current.Items.Legend.Flags = legend_flags;
    }
};

/// Grid of the plots, whose relative row heights and column widths are changed by dragging the edges in the window.
struct PlotGrid {
    std::vector<float> heights, widths;

    /// Starts with rows and columns of equal sizes.
    explicit PlotGrid(const ViewerFigure& figure) : heights(figure.nrow, 1.0f), widths(figure.ncol, 1.0f) {}

    /// Returns to equal sizes if the number of rows or columns has changed.
    void fit(const ViewerFigure& figure) {
        if (static_cast<int>(heights.size()) != figure.nrow || static_cast<int>(widths.size()) != figure.ncol) *this = PlotGrid(figure);
    }

    /// Calls a function drawing the plot with the given index and size for all plots, where a single one fills the whole size.
    void draw(size_t nplot, const ImVec2& size, ImPlotSubplotFlags flags, const std::function<void(size_t, const ImVec2&)>& draw_plot) {
        if (nplot == 1) {
            draw_plot(0, size); return;
        }

        const int nrow = static_cast<int>(heights.size()), ncol = static_cast<int>(widths.size());

        if (!ImPlot::BeginSubplots("##Plots", nrow, ncol, size, flags, heights.data(), widths.data())) return;

        for (size_t i = 0; i < nplot; ++i) draw_plot(i, size);

        ImPlot::EndSubplots();
    }
};

/// State of all plots in the window that their image repeats.
struct FigureView {
    PlotGrid grid; std::vector<PlotView> plots;

    /// Starts with equally large plots.
    explicit FigureView(const ViewerFigure& figure) : grid(figure), plots(figure.nplot) {}
};

/// Name of a line edited in the window, where an empty one keeps the original, and its label with a hidden key that identifies the line.
struct LineLabel {
    std::string original, edited, label; int key;

    /// Returns the shown name.
    const std::string& name() const { return edited.empty() ? original : edited; }
};

/// Lines and labels of a plot edited in the window and a request to refit its axes.
struct PlotLabels {
    std::string title, xlabel, ylabel, shown_title, shown_xlabel, shown_ylabel; std::vector<LineLabel> names;

    std::vector<ViewerLine> lines;

    bool refit_x = false, refit_y = false;

    /// Copies the labels of a plot.
    explicit PlotLabels(const ViewerPlot& plot) {
        title = plot.title ? plot.title : ""; xlabel = plot.xlabel ? plot.xlabel : ""; ylabel = plot.ylabel ? plot.ylabel : "";
    }

    /// Points a plot to the edited lines and labels.
    void apply(ViewerPlot& plot) {
        for (size_t i = 0; i < lines.size(); ++i) {
            names[i].label = kLegendSpace + visibleText(names[i].name()) + "###" + std::to_string(names[i].key);

            lines[i].label = names[i].label.c_str();
        }

        shown_title = visibleText(title); shown_xlabel = visibleText(xlabel); shown_ylabel = visibleText(ylabel);

        plot.title = shown_title.c_str(); plot.xlabel = shown_xlabel.c_str(); plot.ylabel = shown_ylabel.c_str();

        plot.lines = lines.data(); plot.nline = lines.size();
    }
};

/// Change of the lines or plots selected in a menu, which is made after the frame is drawn, where a target after the last plot is new.
struct FigureEdit {
    enum class Kind { None, RemoveLine, MoveLine, AddPlot, RemovePlot } kind = Kind::None; size_t plot = 0, line = 0, target = 0;
};

/// Copy of the figure shown in the window, whose labels, scales, lines, and plots can be edited.
struct EditableFigure {
    ViewerFigure figure; std::vector<ViewerPlot> plots; std::vector<PlotLabels> labels; FigureEdit edit; int nkey = 0;

    /// Copies the plots with their lines and labels.
    explicit EditableFigure(const ViewerFigure& original) : figure(original), plots(original.plots, original.plots + original.nplot) {
        for (size_t i = 0; i < plots.size(); ++i) {
            labels.emplace_back(plots[i]); addLines(i, original.plots[i]);
        }

        update();
    }

    /// Forbids copies, since the plots point to the owned labels.
    EditableFigure(const EditableFigure&) = delete;

    /// Appends the lines of another plot.
    void addLines(size_t index, const ViewerPlot& plot) {
        for (size_t i = 0; i < plot.nline; ++i) {
            labels[index].lines.push_back(plot.lines[i]); labels[index].names.push_back({ plot.lines[i].label, "", "", nkey++ });
        }
    }

    /// Fits both axes of a plot to all of its visible lines instead of the limits given by the options.
    void refit(size_t index) {
        plots[index].xlim = plots[index].ylim = nullptr; labels[index].refit_x = labels[index].refit_y = true;
    }

    /// Makes a selected change without updating the figure.
    void change(const FigureEdit& selected) {
        using Kind = FigureEdit::Kind; const bool moves = selected.kind == Kind::MoveLine;

        if (selected.kind == Kind::AddPlot || (moves && selected.target == plots.size())) {
            plots.push_back({}); labels.emplace_back(plots.back());
        }

        if (moves || selected.kind == Kind::RemoveLine) {
            PlotLabels& source = labels[selected.plot]; const auto shift = static_cast<std::ptrdiff_t>(selected.line);

            if (moves) {
                PlotLabels& target = labels[selected.target]; refit(selected.target);

                target.lines.push_back(source.lines[selected.line]); target.names.push_back(source.names[selected.line]);
            }

            source.lines.erase(source.lines.begin() + shift); source.names.erase(source.names.begin() + shift);
        }

        if (selected.kind == Kind::RemovePlot) {
            const auto shift = static_cast<std::ptrdiff_t>(selected.plot);

            plots.erase(plots.begin() + shift); labels.erase(labels.begin() + shift);
        }
    }

    /// Points the figure to its plots and labels after they were edited and fits the grid to the number of plots.
    void update() {
        for (size_t i = 0; i < plots.size(); ++i) labels[i].apply(plots[i]);

        figure.plots = plots.data(); figure.nplot = plots.size(); const int nplot = static_cast<int>(plots.size());

        int nrow = figure.nrow, ncol = figure.ncol;

        while (nrow * ncol < nplot) ++(ncol <= nrow ? ncol : nrow);

        while ((nrow - 1) * ncol >= nplot) --nrow;
        while (nrow * (ncol - 1) >= nplot) --ncol;

        if (!figure.image.fixed_size) {
            figure.image.width *= static_cast<double>(ncol) / figure.ncol; figure.image.height *= static_cast<double>(nrow) / figure.nrow;
        }

        figure.nrow = nrow; figure.ncol = ncol;
    }
};

/// Playback of the animation, which advances with the elapsed time and starts over after the last frame.
struct Playback {
    double position = 0.0; int nframe = 1; bool playing = true;

    /// Starts at the first frame, or pauses at the frame of the figure, where a shorter animation stays at its last one.
    explicit Playback(const ViewerFigure& figure) {
        count(figure);

        if (figure.frame >= 0) seek(std::min(figure.frame, nframe - 1));
    }

    /// Counts the frames of the longest line.
    void count(const ViewerFigure& figure) {
        nframe = 1;

        for (size_t i = 0; i < figure.nplot; ++i) for (size_t j = 0; j < figure.plots[i].nline; ++j) {
            nframe = std::max(nframe, figure.plots[i].lines[j].nframe);
        }
    }

    /// Returns the index of the shown frame.
    int frame() const { return std::min(static_cast<int>(position), nframe - 1); }

    /// Advances a running animation by the elapsed seconds.
    void advance(double seconds, double fps) {
        if (playing) position = std::fmod(position + seconds * fps, nframe);
    }

    /// Pauses the animation at a frame, wrapping around both ends.
    void seek(int index) {
        position = (index + nframe) % nframe; playing = false;
    }
};

/// Line at one frame of the animation.
struct LineFrame {
    const ViewerLine& line; int frame;

    /// Returns a point with the scaled and shifted ordinate, using the point index as the abscissa when it is missing.
    ImPlotPoint point(int index) const {
        const size_t row = static_cast<size_t>(index) * line.stride, column = static_cast<size_t>(frame) * line.frame_stride;

        return ImPlotPoint(line.x ? read(line.x, row) : index, line.scale * read(line.y, row + column) + line.offset);
    }

private:
    /// Reads the number at a distance in bytes from the first one.
    static double read(const double* values, size_t shift) {
        return *reinterpret_cast<const double*>(reinterpret_cast<const char*>(values) + shift);
    }
};

/// Sets the label, scale, and initial limits of an axis, fitting it to the points inside the limits of the other axis.
static void setupAxis(ImAxis axis, const char* label, const double* limits, const double* other_limits, bool logarithmic) {
    ImPlot::SetupAxis(axis, label, other_limits ? ImPlotAxisFlags_RangeFit : ImPlotAxisFlags_None);

    if (logarithmic) ImPlot::SetupAxisScale(axis, ImPlotScale_Log10);

    if (limits) ImPlot::SetupAxisLimits(axis, limits[0], limits[1]);
}

/// Extends the data range fitted by the vertical axis to all frames of the visible lines, so that the axis stays still in the animation.
static void fitFrames(const ViewerPlot& plot) {
    ImPlotAxis& x = ImPlot::GetCurrentPlot()->Axes[ImAxis_X1]; ImPlotAxis& y = ImPlot::GetCurrentPlot()->Axes[ImAxis_Y1];

    if (!y.FitThisFrame || y.IsAutoFitting()) return;

    for (size_t i = 0; i < plot.nline; ++i) {
        const ViewerLine& line = plot.lines[i]; const ImPlotItem* item = ImPlot::GetItem(line.label);

        if (line.nframe == 1 || !item || !item->Show) continue;

        for (int j = 0; j < line.count; ++j) for (int frame = 0; frame < line.nframe; ++frame) {
            const ImPlotPoint point = LineFrame{line, frame}.point(j);

            y.ExtendFitWith(x, point.y, point.x);
        }
    }
}

/// Replaces the range fitted by a logarithmic axis without positive values, which would extend to the smallest number.
static void fixEmptyFit() {
    for (const ImAxis index : { ImAxis_X1, ImAxis_Y1 }) {
        ImPlotAxis& axis = ImPlot::GetCurrentPlot()->Axes[index];

        if (axis.FitThisFrame && axis.Scale == ImPlotScale_Log10 && axis.FitExtents.Min > axis.FitExtents.Max) {
            axis.FitExtents = ImPlotRange(0.1, 10.0);
        }
    }
}

/// Widens the data range fitted by the vertical axis by a margin, which is relative to the decades on a logarithmic axis.
static void addFitMargin() {
    ImPlotAxis& axis = ImPlot::GetCurrentPlot()->Axes[ImAxis_Y1]; ImPlotRange& range = axis.FitExtents;

    if (!axis.FitThisFrame || !(range.Min < range.Max)) return;

    if (axis.Scale == ImPlotScale_Log10) {
        const double factor = std::pow(range.Max / range.Min, kFitMargin);

        range.Min /= factor; range.Max *= factor;
    }

    else {
        const double margin = kFitMargin * range.Size();

        range.Min -= margin; range.Max += margin;
    }
}

/// Returns the style of a line in pixels of the framebuffer.
static StrokeStyle strokeStyle(const ViewerLine& line) {
    const float scale = ImGui::GetStyle().FontScaleDpi, width = static_cast<float>(line.width);

    const ImU32 alpha = static_cast<ImU32>(std::lround(255.0 * line.alpha));

    const ImU32 color = IM_COL32(line.color >> 16 & 0xFF, line.color >> 8 & 0xFF, line.color & 0xFF, alpha);

    return { color, width * scale, line.style, line.marker, line.marker > 0 ? (kMarkerRadius + 0.5f * width) * scale : 0.0f };
}

/// Draws one line with its markers at a frame or at its last one, slightly thicker while its legend is under the cursor.
static void drawLine(const ViewerLine& line, int frame, bool is_image) {
    const LineFrame data{line, std::min(frame, line.nframe - 1)}; StrokeStyle style = strokeStyle(line); ImPlotSpec spec;

    const ImVec4 color = ImGui::ColorConvertU32ToFloat4(style.color); spec.LineColor = color; spec.LineWeight = style.width;

    if (line.hidden) ImPlot::HideNextItem();

    if (!ImPlot::BeginItem(line.label, spec, color)) return;

    std::vector<ImVec2> points(line.count); const ImRect& rect = ImPlot::GetCurrentPlot()->PlotRect;

    for (int i = 0; i < line.count; ++i) {
        const ImPlotPoint point = data.point(i); points[i] = ImPlot::PlotToPixels(point);

        if (ImPlot::FitThisFrame()) ImPlot::FitPoint(point);
    }

    style.width = ImPlot::GetItemData().Spec.LineWeight;

    drawStroke(*ImPlot::GetPlotDrawList(), points, style, rect.ToVec4(), is_image); ImPlot::EndItem();
}

/// Replaces the colors in the legend of a finished plot by samples of its lines with their markers.
static void drawLegendSamples(ImPlotPlot& plot, const ViewerPlot& source) {
    const ImPlotLegend& legend = plot.Items.Legend; const ImPlotStyle& style = ImPlot::GetStyle();

    if (ImHasFlag(plot.Flags, ImPlotFlags_NoLegend) || plot.Items.GetLegendCount() != static_cast<int>(source.nline)) return;

    const float height = ImGui::GetTextLineHeight(), space = ImGui::CalcTextSize(kLegendSpace).x, length = height + 0.8f * space;

    ImVec2 corner(legend.Rect.Min.x + style.LegendInnerPadding.x, legend.Rect.Min.y + style.LegendInnerPadding.y);

    ImDrawList& list = *ImGui::GetWindowDrawList(); list.PushClipRect(legend.RectClamped.Min, legend.RectClamped.Max, true);

    ImVec4 background = ImPlot::GetStyleColorVec4(ImPlotCol_LegendBg); background.w = 1.0f;

    for (size_t i = 0; i < source.nline; ++i) {
        StrokeStyle sample = strokeStyle(source.lines[i]); const float y = corner.y + 0.5f * height;

        const bool shown = plot.Items.GetLegendItem(static_cast<int>(i))->Show;

        if (!shown) sample.color = ImPlot::GetStyleColorU32(ImPlotCol_LegendText) & 0x40FFFFFFu;

        sample.width = std::min(sample.width, sample.dash > 0 ? length / 9.0f : 0.5f * height);

        sample.radius = std::min(sample.radius, 0.45f * height);

        list.AddRectFilled(corner, ImVec2(corner.x + height, corner.y + height), ImGui::ColorConvertFloat4ToU32(background));

        const int marker = sample.marker; sample.marker = 0;

        drawStroke(list, { ImVec2(corner.x, y), ImVec2(corner.x + length, y) }, sample, legend.Rect.ToVec4(), false);

        sample.marker = marker; drawStroke(list, { ImVec2(corner.x + 0.5f * length, y) }, sample, legend.Rect.ToVec4(), false);

        if (!ImHasFlag(legend.Flags, ImPlotLegendFlags_Horizontal)) corner.y += height + style.LegendSpacing.y;

        else corner.x += height + style.LegendSpacing.x + ImGui::CalcTextSize(source.lines[i].label, nullptr, true).x;
    }

    list.PopClipRect();
}

/// Draws the play button and the frame slider in a row, where 'Space' plays or pauses and the arrow keys step if keys are enabled.
static void drawPlayback(Playback& playback, bool has_keys) {
    const float scale = ImGui::GetStyle().FontScaleDpi, margin = 10.0f * scale; int number = playback.frame() + 1;

    ImGui::SetCursorPosX(margin);

    bool toggle = ImGui::Button(playback.playing ? "Pause" : "Play", ImVec2(60.0f * scale, 0.0f));

    ImGui::SameLine(); ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x - margin);

    const std::string format = "%d / " + std::to_string(playback.nframe);

    ImGui::PushStyleColor(ImGuiCol_FrameBg, ImGui::GetStyle().Colors[ImGuiCol_WindowBg]);

    if (ImGui::SliderInt("##Frame", &number, 1, playback.nframe, format.c_str(), ImGuiSliderFlags_AlwaysClamp)) playback.seek(number - 1);

    ImGui::PopStyleColor();

    if (has_keys && !ImGui::GetIO().WantTextInput) {
        toggle |= ImGui::IsKeyPressed(ImGuiKey_Space, false);

        if (ImGui::IsKeyPressed(ImGuiKey_LeftArrow))  playback.seek(playback.frame() - 1);
        if (ImGui::IsKeyPressed(ImGuiKey_RightArrow)) playback.seek(playback.frame() + 1);
    }

    if (toggle) playback.playing = !playback.playing;
}

/// Begins a window over the whole display as a background that the GUI does not move away from the edges.
static void beginBackground() {
    ImGuiWindowFlags flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBackground;

    flags |= ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoScrollWithMouse;

    ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f)); ImGui::SetNextWindowSize(ImGui::GetIO().DisplaySize);

    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f)); ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);

    ImGui::Begin("##PlotWindow", nullptr, flags); ImGui::PopStyleVar(2);
}

/// Begins the plot and sets up its axes and legend from the options, or from the state of the window that an image repeats.
static bool beginPlot(const ViewerPlot& plot, const ImVec2& size, ImPlotFlags flags, const PlotView* view) {
    const std::string title = std::string(plot.title ? plot.title : "") + "###Plot";

    if (!ImPlot::BeginPlot(title.c_str(), size, view ? flags | view->flags : flags)) return false;

    if (view) {
        view->x.setup(ImAxis_X1, plot.xlabel); view->y.setup(ImAxis_Y1, plot.ylabel);
    }

    else {
        setupAxis(ImAxis_X1, plot.xlabel, plot.xlim, plot.ylim, plot.xlog);
        setupAxis(ImAxis_Y1, plot.ylabel, plot.ylim, plot.xlim, plot.ylog);
    }

    for (const ImAxis axis : { ImAxis_X1, ImAxis_Y1 }) ImPlot::SetupAxisFormat(axis, formatTick, &ImPlot::GetCurrentPlot()->Axes[axis]);

    ImPlot::SetupLegend(view ? view->location : ImPlotLocation_NorthEast, view ? view->legend_flags : ImPlotLegendFlags_None);

    return true;
}

/// Draws a checkbox that sets a flag, or clears it if the flag hides the described element.
static void drawFlag(const char* label, int& flags, int flag, bool hides) {
    bool checked = ImHasFlag(flags, flag) != hides;

    if (ImGui::Checkbox(label, &checked)) ImFlipFlag(flags, flag);
}

/// Draws a checkbox locking the lower or upper limit of an axis and a field changing it, which keeps the aspect ratio of equal axes.
static void drawLimit(ImPlotAxis& axis, bool upper, bool equal) {
    double value = upper ? axis.Range.Max : axis.Range.Min;

    const float speed = static_cast<float>(0.01 * axis.Range.Size());

    drawFlag(upper ? "##LockMax" : "##LockMin", axis.Flags, upper ? ImPlotAxisFlags_LockMax : ImPlotAxisFlags_LockMin, false);

    ImGui::SetItemTooltip("The limit is locked if this box is checked."); ImGui::SameLine();

    ImGui::BeginDisabled(upper ? axis.IsLockedMax() : axis.IsLockedMin());

    ImGui::SetNextItemWidth(kLimitWidth * ImGui::GetFontSize());

    if (ImGui::DragScalar(upper ? "Max" : "Min", ImGuiDataType_Double, &value, speed, nullptr, nullptr, "%.5g")) {
        const bool changed = upper ? axis.SetMax(value, true) : axis.SetMin(value, true);

        if (changed && equal && axis.OrthoAxis) axis.OrthoAxis->SetAspect(axis.GetAspect());
    }

    ImGui::EndDisabled();
}

/// Draws the label, limits, scale, and decorations of an axis and returns whether the label was edited.
static bool drawAxisMenu(ImPlotAxis& axis, std::string& label, bool& logarithmic, bool& refit, bool equal) {
    ImGui::SetNextItemWidth(kLabelWidth * ImGui::GetFontSize());

    const bool edited = inputString("Label", label);

    ImGui::Separator(); drawLimit(axis, false, equal); drawLimit(axis, true, equal);

    ImGui::Separator(); refit |= ImGui::Checkbox("Logarithmic", &logarithmic);

    drawFlag("Invert",   axis.Flags, ImPlotAxisFlags_Invert,   false);
    drawFlag("Opposite", axis.Flags, ImPlotAxisFlags_Opposite, false);

    ImGui::Separator();

    drawFlag("Grid Lines",         axis.Flags, ImPlotAxisFlags_NoGridLines,       true);
    drawFlag("Tick Marks",         axis.Flags, ImPlotAxisFlags_NoTickMarks,       true);
    drawFlag("Tick Labels",        axis.Flags, ImPlotAxisFlags_NoTickLabels,      true);
    drawFlag("Tick Labels Inside", axis.Flags, ImPlotAxisFlags_TickLabelsInside, false);

    return edited;
}

/// Draws the color of a line, where a new one also replaces the darker color used on a white background.
static void drawColor(ViewerLine& line) {
    float color[3]; for (int i = 0; i < 3; ++i) color[i] = static_cast<float>(line.color >> (16 - 8 * i) & 0xFF) / 255.0f;

    if (!ImGui::ColorEdit3("Color", color, ImGuiColorEditFlags_DisplayHex)) return;

    line.color = 0; for (const float part : color) line.color = line.color << 8 | static_cast<uint32_t>(std::lround(255.0f * part));

    line.print_color = line.color;
}

/// Draws the name and the appearance of a line and returns whether the name was edited.
static bool drawLineMenu(std::string& name, const std::string& original, ViewerLine& line) {
    static constexpr const char* kStyles[] = { "Solid", "Dashed", "Dotted", "Dash-Dotted" };

    static constexpr const char* kMarkers[] = {
        "None", "Circle", "Square", "Diamond", "Up", "Down", "Left", "Right", "Cross", "Plus", "Asterisk"
    };

    static constexpr double kMinWidth = 0.1, kMaxWidth = 50.0, kMinAlpha = 0.0, kMaxAlpha = 1.0;

    ImGui::PushItemWidth(kLabelWidth * ImGui::GetFontSize()); if (name.empty() && ImGui::IsWindowAppearing()) name = original;

    const bool edited = inputString("Name", name); ImGui::Separator();

    ImGui::Combo("Style", &line.style, kStyles, IM_ARRAYSIZE(kStyles));

    ImGui::Combo("Marker", &line.marker, kMarkers, IM_ARRAYSIZE(kMarkers), IM_ARRAYSIZE(kMarkers));

    const ImGuiSliderFlags flags = ImGuiSliderFlags_AlwaysClamp;

    ImGui::DragScalar("Width", ImGuiDataType_Double, &line.width, 0.05f, &kMinWidth, &kMaxWidth, "%.1f", flags);

    ImGui::SliderScalar("Opacity", ImGuiDataType_Double, &line.alpha, &kMinAlpha, &kMaxAlpha, "%.2f", flags);

    drawColor(line); ImGui::PopItemWidth();

    return edited;
}

/// Menus opened by a right click on a plot, its axes, or its legend, which replace those of ImPlot.
struct PlotMenu {
    ImPlotPlot& plot; EditableFigure& editable; size_t index; PlotLabels& labels = editable.labels[index];

    bool edited = false;

    /// Opens the menu of the element under the cursor and draws the open one, where the plot has already ended.
    void draw(bool clicked) {
        ImPlotAxis& x = plot.Axes[ImAxis_X1]; ImPlotAxis& y = plot.Axes[ImAxis_Y1]; ImGui::PushOverrideID(plot.ID);

        const bool on_legend = plot.Items.Legend.Hovered && !ImHasFlag(plot.Flags, ImPlotFlags_NoLegend);

        if      (clicked && on_legend   ) ImGui::OpenPopup("##LegendMenu");
        else if (clicked && plot.Hovered) ImGui::OpenPopup("##PlotMenu"  );
        else if (clicked && x.Hovered   ) ImGui::OpenPopup("##XMenu"     );
        else if (clicked && y.Hovered   ) ImGui::OpenPopup("##YMenu"     );

        drawPopup("##LegendMenu", [this] { drawLegend(); });

        drawPopup("##PlotMenu", [this] { drawMain(); }); drawPopup("##XMenu", [this] { drawX(); });

        drawPopup("##YMenu", [this] { drawY(); });

        ImGui::PopID();
    }

private:
    /// Draws the content of a popup if it is open.
    static void drawPopup(const char* name, const std::function<void()>& content) {
        if (!ImGui::BeginPopup(name)) return;

        content(); ImGui::EndPopup();
    }

    /// Draws the content of a submenu if it is open.
    static void drawSubmenu(const char* name, const std::function<void()>& content) {
        if (!ImGui::BeginMenu(name)) return;

        content(); ImGui::EndMenu();
    }

    /// Draws the settings of the horizontal axis.
    void drawX() {
        const bool equal = ImHasFlag(plot.Flags, ImPlotFlags_Equal); bool& logarithmic = editable.plots[index].xlog;

        edited |= drawAxisMenu(plot.Axes[ImAxis_X1], labels.xlabel, logarithmic, labels.refit_x, equal);
    }

    /// Draws the settings of the vertical axis.
    void drawY() {
        const bool equal = ImHasFlag(plot.Flags, ImPlotFlags_Equal); bool& logarithmic = editable.plots[index].ylog;

        edited |= drawAxisMenu(plot.Axes[ImAxis_Y1], labels.ylabel, logarithmic, labels.refit_y, equal);
    }

    /// Draws the visibility and position of the legend with a submenu for every line.
    void drawLegend() {
        const bool visible = !ImHasFlag(plot.Flags, ImPlotFlags_NoLegend);

        if (ImPlot::ShowLegendContextMenu(plot.Items.Legend, visible)) ImFlipFlag(plot.Flags, ImPlotFlags_NoLegend);

        ImGui::Separator();

        for (size_t i = 0; i < labels.lines.size(); ++i) {
            drawSubmenu(labels.lines[i].label + std::strlen(kLegendSpace), [this, i] { drawLine(i); });
        }
    }

    /// Draws the settings of a line and the entries that move it to another plot or remove it.
    void drawLine(size_t line) {
        edited |= drawLineMenu(labels.names[line].edited, labels.names[line].original, labels.lines[line]); ImGui::Separator();

        drawSubmenu("Move to", [this, line] {
            for (size_t i = 0; i <= editable.plots.size(); ++i) if (i != index) {
                const std::string name = i == editable.plots.size() ? "New Plot" : "Plot " + std::to_string(i + 1);

                if (ImGui::MenuItem(name.c_str())) editable.edit = { FigureEdit::Kind::MoveLine, index, line, i };
            }
        });

        if (ImGui::MenuItem("Remove Line")) editable.edit = { FigureEdit::Kind::RemoveLine, index, line };
    }

    /// Draws the settings of the whole plot.
    void drawSettings() {
        drawFlag("Equal Axes",     plot.Flags, ImPlotFlags_Equal,      false);
        drawFlag("Mouse Position", plot.Flags, ImPlotFlags_NoMouseText, true);
        drawFlag("Crosshairs",     plot.Flags, ImPlotFlags_Crosshairs, false);
    }

    /// Draws the title and the submenus.
    void drawMain() {
        ImGui::SetNextItemWidth(kLabelWidth * ImGui::GetFontSize()); edited |= inputString("Title", labels.title); ImGui::Separator();

        drawSubmenu("X-Axis", [this] { drawX(); }); drawSubmenu("Y-Axis", [this] { drawY(); });

        drawSubmenu("Legend", [this] { drawLegend(); });

        drawSubmenu("Settings", [this] { drawSettings(); }); ImGui::Separator();

        if (ImGui::MenuItem("Add Plot")) editable.edit = { FigureEdit::Kind::AddPlot };

        if (ImGui::MenuItem("Remove Plot", nullptr, false, editable.plots.size() > 1)) {
            editable.edit = { FigureEdit::Kind::RemovePlot, index };
        }
    }
};

/// Draws one plot of the window with its menus and copies its state for an image.
static void drawWindowPlot(EditableFigure& editable, size_t index, const ImVec2& size, int frame, PlotView& view) {
    ViewerPlot& plot = editable.plots[index]; PlotLabels& labels = editable.labels[index];

    if (labels.refit_x) ImPlot::SetNextAxisToFit(ImAxis_X1);
    if (labels.refit_y) ImPlot::SetNextAxisToFit(ImAxis_Y1);

    labels.refit_x = labels.refit_y = false;

    if (!beginPlot(plot, size, ImPlotFlags_NoMenus | (plot.nline == 1 ? ImPlotFlags_NoLegend : ImPlotFlags_None), nullptr)) return;

    view.restore();

    for (size_t i = 0; i < plot.nline; ++i) drawLine(plot.lines[i], frame, false);

    fitFrames(plot); addFitMargin(); fixEmptyFit(); view.capture(plot);

    PlotMenu menu{*ImPlot::GetCurrentPlot(), editable, index}; const bool clicked = ImPlot::GetCurrentContext()->OpenContextThisFrame;

    ImPlot::EndPlot(); drawLegendSamples(menu.plot, plot); menu.draw(clicked);

    if (menu.edited) labels.apply(plot);
}

/// Draws the plots and the playback of an animation over the whole window and copies the state of the plots for an image.
static void drawWindow(EditableFigure& editable, Playback& playback, ViewerGui& gui, FigureView& view) {
    beginBackground(); ImVec2 size = ImGui::GetContentRegionAvail();

    if (playback.nframe > 1) size.y -= ImGui::GetFrameHeightWithSpacing() + 10.0f * ImGui::GetStyle().FontScaleDpi;

    ImGui::PushFont(nullptr, kWindowText * ImGui::GetStyle().FontSizeBase);

    view.grid.draw(editable.plots.size(), size, ImPlotSubplotFlags_None, [&](size_t i, const ImVec2& plot_size) {
        drawWindowPlot(editable, i, plot_size, playback.frame(), view.plots[i]);
    });

    ImGui::PopFont();

    if (playback.nframe > 1) drawPlayback(playback, !gui.isAnyDialogOpen());

    ImGui::End();

    if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_S)) gui.openPlotDialog(FileDialogKind::SavePlot     );
    if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_E)) gui.openPlotDialog(FileDialogKind::SavePlotInput);
    if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_O)) gui.openPlotDialog(FileDialogKind::OpenPlotFile );
}

/// Replaces the tick locators of the axes by those independent of the resolution of the image.
static void setupTicks() {
    for (const ImAxis index : { ImAxis_X1, ImAxis_Y1 }) {
        ImPlotAxis& axis = ImPlot::GetCurrentPlot()->Axes[index];

        axis.Locator = axis.Scale == ImPlotScale_Log10 ? locateTicks<ImPlot::Locator_Log10> : locateTicks<ImPlot::Locator_Default>;
    }
}

/// Strokes of an axis in an image, centered at the values of the ticks, whereas those of ImPlot are shifted by half of their thickness.
struct AxisStrokes {
    ImAxis index; bool has_grid, has_ticks;

    /// Takes the drawing of the grid lines and tick marks over from ImPlot unless they are hidden by the requested settings.
    AxisStrokes(ImAxis axis_index, ImPlotAxisFlags flags) : index(axis_index) {
        has_grid = !(flags & ImPlotAxisFlags_NoGridLines); has_ticks = !(flags & ImPlotAxisFlags_NoTickMarks);

        ImPlot::GetCurrentPlot()->Axes[index].Flags |= ImPlotAxisFlags_NoGridLines | ImPlotAxisFlags_NoTickMarks;
    }

    /// Draws the grid lines across the plot.
    void drawGrid() const {
        const ImRect& rect = ImPlot::GetCurrentPlot()->PlotRect;

        if (has_grid) draw(index == ImAxis_X1 ? rect.GetHeight() : rect.GetWidth(), ImPlotCol_AxisGrid, ImPlot::GetStyle().MinorAlpha);
    }

    /// Draws the tick marks at the side of the axis.
    void drawTicks() const {
        if (has_ticks) draw(ImPlot::GetStyle().MajorTickLen.x, ImPlotCol_AxisTick, 1.0f);
    }

private:
    /// Draws a stroke of the given length at every tick, starting at the side of the axis.
    void draw(float length, ImPlotCol color_index, float minor_alpha) const {
        const ImPlotPlot& plot = *ImPlot::GetCurrentPlot(); const ImPlotAxis& axis = plot.Axes[index]; const ImRect& rect = plot.PlotRect;

        const float width = std::max(1.0f, std::round(ImGui::GetStyle().FontScaleDpi)); const bool opposite = axis.IsOpposite();

        ImPlot::PushPlotClipRect();

        for (const ImPlotTick& tick : axis.Ticker.Ticks) {
            ImVec4 color = ImPlot::GetStyleColorVec4(color_index); const float start = tick.PixelPos - std::floor(0.5f * width);

            if (!tick.Major) color.w *= minor_alpha;

            const float x = opposite ? rect.Max.x - length : rect.Min.x, y = opposite ? rect.Min.y : rect.Max.y - length;

            const ImVec2 lower = index == ImAxis_X1 ? ImVec2(start, y) : ImVec2(x, start);

            const ImVec2 size = index == ImAxis_X1 ? ImVec2(width, length) : ImVec2(length, width);

            ImPlot::GetPlotDrawList()->AddRectFilled(lower, ImVec2(lower.x + size.x, lower.y + size.y), ImGui::GetColorU32(color));
        }

        ImPlot::PopPlotClipRect();
    }
};

/// Draws the border of the plot in an image centered at its edges, where the lines and strokes end.
static void drawBorder() {
    const ImRect& rect = ImPlot::GetCurrentPlot()->PlotRect; const float width = std::max(1.0f, std::round(ImGui::GetStyle().FontScaleDpi));

    const float lower = std::floor(0.5f * width), upper = width - lower;

    const ImVec2 min(rect.Min.x - lower, rect.Min.y - lower), max(rect.Max.x + upper, rect.Max.y + upper);

    const ImU32 color = ImGui::GetColorU32(ImPlot::GetStyleColorVec4(ImPlotCol_PlotBorder)); ImDrawList& list = *ImPlot::GetPlotDrawList();

    list.AddRectFilled(min, ImVec2(max.x, min.y + width), color); list.AddRectFilled(ImVec2(min.x, max.y - width), max, color);

    list.AddRectFilled(ImVec2(min.x, min.y + width), ImVec2(min.x + width, max.y - width), color);

    list.AddRectFilled(ImVec2(max.x - width, min.y + width), ImVec2(max.x, max.y - width), color);
}

/// Plot of an image with copies of its visible lines.
struct ImagePlot {
    ViewerPlot plot; const PlotView* view; ImPlotFlags flags; std::vector<ViewerLine> lines;

    /// Copies the visible lines with the colors of the image.
    ImagePlot(const ViewerPlot& source, const PlotView* plot_view, bool dark) : plot(source), view(plot_view) {
        flags = ImPlotFlags_NoInputs | ImPlotFlags_NoMouseText | (source.nline == 1 ? ImPlotFlags_NoLegend : ImPlotFlags_None);

        for (size_t i = 0; i < source.nline; ++i) if (view ? view->shown[i] : !source.lines[i].hidden) {
            lines.push_back(source.lines[i]); lines.back().hidden = false;

            if (!dark) lines.back().color = lines.back().print_color;
        }

        plot.lines = lines.data(); plot.nline = lines.size();
    }

    /// Forbids copies, since the plot points to the owned lines.
    ImagePlot(const ImagePlot&) = delete;

    /// Moves the lines, whose storage stays in place.
    ImagePlot(ImagePlot&&) = default;

    /// Draws the plot with the given size at a frame of the animation.
    void draw(const ImVec2& size, int frame) const {
        if (!beginPlot(plot, size, flags, view)) return;

        const AxisStrokes x(ImAxis_X1, view ? view->x.flags : 0), y(ImAxis_Y1, view ? view->y.flags : 0);

        setupTicks(); ImPlot::SetupFinish(); x.drawGrid(); y.drawGrid();

        for (const ViewerLine& line : lines) drawLine(line, frame, true);

        x.drawTicks(); y.drawTicks(); drawBorder(); fitFrames(plot); addFitMargin(); fixEmptyFit();

        ImPlotPlot& current = *ImPlot::GetCurrentPlot(); ImPlot::EndPlot(); drawLegendSamples(current, plot);
    }
};

/// Draws all plots over the whole image.
static void drawImage(const std::vector<ImagePlot>& plots, PlotGrid& grid, int frame) {
    beginBackground();

    const ImPlotSubplotFlags flags = ImPlotSubplotFlags_NoResize | ImPlotSubplotFlags_NoMenus;

    grid.draw(plots.size(), ImGui::GetContentRegionAvail(), flags, [&](size_t i, const ImVec2& size) { plots[i].draw(size, frame); });

    ImGui::End();
}

/// Converts a length of the image in centimeters to pixels.
static int imagePixels(double length, double dpi) {
    return static_cast<int>(std::lround(length / 2.54 * dpi));
}

/// Formats the width and height of the image in pixels.
static std::string imageSize(const ViewerImage& image) {
    return std::to_string(imagePixels(image.width, image.dpi)) + " x " + std::to_string(imagePixels(image.height, image.dpi));
}

/// Draws a frame of the plots offscreen and saves it, repeating the state of the window if given.
static ImageStatus saveImage(const ViewerFigure& figure, const std::string& path, int frame, const FigureView* view) {
    const ViewerImage& image = figure.image; ImageTarget target; ImageStatus status = ImageStatus::TooLarge;

    const int width = imagePixels(image.width, image.dpi), height = imagePixels(image.height, image.dpi);

    PlotGrid grid = view ? view->grid : PlotGrid(figure); std::vector<ImagePlot> plots; plots.reserve(figure.nplot);

    for (size_t i = 0; i < figure.nplot; ++i) plots.emplace_back(figure.plots[i], view ? &view->plots[i] : nullptr, image.dark);

    if (target.init(width, height)) {
        const ImageContext context(image, width, height); const ImVec4 background = ImPlot::GetStyleColorVec4(ImPlotCol_FrameBg);

        for (int i = 0; i < kRedraws; ++i) {
            ImGui_ImplOpenGL3_NewFrame(); ImGui::NewFrame(); drawImage(plots, grid, frame); ImGui::Render();

            glBindFramebuffer(GL_FRAMEBUFFER, target.fbo); glViewport(0, 0, width, height);

            glClearColor(background.x, background.y, background.z, 1.0f); glClear(GL_COLOR_BUFFER_BIT);

            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        }

        target.resolve(); status = savePng(path, width, height, false, image.dpi) ? ImageStatus::Saved : ImageStatus::NotWritten;
    }

    glBindFramebuffer(GL_FRAMEBUFFER, 0);

    return status;
}

/// Figure of the window with its plain labels, visible lines, and limits, which is passed to the host.
struct ShownFigure {
    ViewerFigure figure; std::vector<ViewerPlot> plots; std::vector<std::vector<ViewerLine>> lines;

    /// Copies the plots and their lines.
    ShownFigure(const EditableFigure& editable, const FigureView& view) : figure(editable.figure), plots(editable.plots), lines(plots.size()) {
        for (size_t i = 0; i < plots.size(); ++i) {
            const PlotLabels& labels = editable.labels[i]; const PlotView& shown = view.plots[i]; ViewerPlot& plot = plots[i];

            lines[i] = labels.lines;

            for (size_t j = 0; j < lines[i].size(); ++j) {
                lines[i][j].hidden = !shown.shown[j]; lines[i][j].label = labels.names[j].name().c_str();
            }

            plot.title = labels.title.c_str(); plot.xlabel = labels.xlabel.c_str(); plot.ylabel = labels.ylabel.c_str();

            plot.xlim = &shown.x.range.Min; plot.ylim = &shown.y.range.Min; plot.lines = lines[i].data();
        }

        figure.plots = plots.data();
    }

    /// Forbids copies, since the figure points to the owned plots.
    ShownFigure(const ShownFigure&) = delete;
};

/// State of the figure to which a change is undone, and a text that differs whenever a menu has changed anything in it.
struct FigureState {
    ViewerFigure figure; std::vector<ViewerPlot> plots; std::vector<PlotLabels> labels; FigureView view; std::string content;

    /// Copies the state without the plotted numbers.
    FigureState(const EditableFigure& editable, const FigureView& shown) : figure(editable.figure), plots(editable.plots), labels(editable.labels), view(shown), content(describe(editable, shown)) {}

    /// Lists all properties that are changed by the menus.
    static std::string describe(const EditableFigure& editable, const FigureView& view) {
        std::ostringstream text; text.precision(17);

        for (size_t i = 0; i < editable.plots.size(); ++i) {
            const PlotLabels& labels = editable.labels[i]; const PlotView& shown = view.plots[i]; const ViewerPlot& plot = editable.plots[i];

            text << labels.title << '\n' << labels.xlabel << '\n' << labels.ylabel << '\n' << plot.xlog << ' ' << plot.ylog << ' ';

            for (const AxisView& axis : { shown.x, shown.y }) text << axis.flags << ' ' << axis.range.Min << ' ' << axis.range.Max << ' ';

            text << shown.flags << ' ' << shown.location << ' ' << shown.legend_flags << '\n';

            for (size_t j = 0; j < labels.lines.size(); ++j) {
                const ViewerLine& line = labels.lines[j];

                text << labels.names[j].name() << '\n' << line.style << ' ' << line.marker << ' ' << line.width << ' ' << line.alpha;

                text << ' ' << line.color << '\n';
            }
        }

        return text.str();
    }
};

/// Returns the index of the plot under the cursor, or the first one if there is none.
static size_t plotUnderCursor(GLFWwindow* window, const FigureView& view) {
    double x = 0.0, y = 0.0; glfwGetCursorPos(window, &x, &y);

    for (size_t i = 0; i < view.plots.size(); ++i) {
        if (view.plots[i].frame.Contains(ImVec2(static_cast<float>(x), static_cast<float>(y)))) return i;
    }

    return 0;
}

/// Waits for an event, shortly if timed, unless the plot is animated or still settles, and returns the redraws left without waiting.
static int pollEvents(int redraws, bool playing, bool timed) {
    if (playing || redraws > 0) {
        glfwPollEvents(); return std::max(redraws - 1, 0);
    }

    if (timed) {
        glfwWaitEventsTimeout(0.03); return 0;
    }

    glfwWaitEvents();

    return kRedraws;
}

/// Window with the plots, whose files are saved and opened by the user.
struct PlotWindow {
    GLFWwindow* window; ViewerGui& gui; std::optional<EditableFigure> editable; FigureView view; Playback playback;

    std::vector<std::string> dropped; size_t target = 0; int redraws = kRedraws;

    std::vector<FigureState> history; std::optional<FigureState> before_menu;

    /// Starts with the figure given by the options, accepts dropped files, and redraws the plots while the window is resized.
    PlotWindow(const ViewerFigure& figure, GLFWwindow* handle, ViewerGui& interface_gui) : window(handle), gui(interface_gui), view(figure), playback(figure) {
        editable.emplace(figure); glfwSetWindowUserPointer(window, this);

        glfwSetDropCallback(window, dropCallback); glfwSetWindowRefreshCallback(window, refreshCallback);
    }

    /// Removes the callbacks, which point to this window.
    ~PlotWindow() {
        glfwSetDropCallback(window, nullptr); glfwSetWindowRefreshCallback(window, nullptr);
    }

    /// Forbids copies, since the callbacks point to this window.
    PlotWindow(const PlotWindow&) = delete;

    /// Redraws the plots until the window is closed, sleeping while nothing changes.
    void run() {
        const PlotContext plot_context; glfwSwapInterval(1);

        while (!glfwWindowShouldClose(window)) {
            const bool playing = playback.playing && playback.nframe > 1;

            redraws = pollEvents(redraws, playing, gui.isToastActive() || gui.isAnyDialogOpen()); drawFrame();

            if (dropped.empty()) continue;

            openFile(dropped.front()); dropped.erase(dropped.begin());
        }
    }

private:
    /// Collects the paths of the files dropped on the window.
    static void dropCallback(GLFWwindow* window, int count, const char* paths[]) {
        std::vector<std::string>& dropped = static_cast<PlotWindow*>(glfwGetWindowUserPointer(window))->dropped;

        dropped.insert(dropped.end(), paths, paths + count);
    }

    /// Redraws the plots when their window is resized, during which Windows and macOS do not return from the polling of events.
    static void refreshCallback(GLFWwindow* window) { static_cast<PlotWindow*>(glfwGetWindowUserPointer(window))->drawFrame(); }

    /// Draws one frame and makes the changes selected in its menus and dialogs.
    void drawFrame() {
        int width = 0, height = 0; const ImVec4 background = ImGui::GetStyle().Colors[ImGuiCol_FrameBg];

        glfwGetFramebufferSize(window, &width, &height); glViewport(0, 0, width, height);

        glClearColor(background.x, background.y, background.z, 1.0f); glClear(GL_COLOR_BUFFER_BIT);

        gui.newFrame(); playback.advance(ImGui::GetIO().DeltaTime, editable->figure.fps);

        drawWindow(*editable, playback, gui, view); trackChanges();

        if (!gui.isAnyDialogOpen()) target = plotUnderCursor(window, view);

        if (isEmpty()) gui.renderEmptyPlotHint();

        FileDialogKind kind = FileDialogKind::SavePlot;

        const std::string path = gui.renderPlotOverlays(kind); gui.draw(); glfwSwapBuffers(window);

        if (!path.empty()) handleDialog(kind, path);
    }

    /// Returns whether no plot has any lines.
    bool isEmpty() const {
        return std::all_of(editable->plots.begin(), editable->plots.end(), [](const ViewerPlot& plot) { return plot.nline == 0; });
    }

    /// Makes the change selected in a menu, remembers the state before every menu that changed anything, and undoes it by 'Ctrl+Z'.
    void trackChanges() {
        const FigureEdit edit = std::exchange(editable->edit, {});

        if (edit.kind != FigureEdit::Kind::None) {
            applyEdit(edit); return;
        }

        if (gui.isAnyDialogOpen()) return;

        if (ImGui::IsPopupOpen("", ImGuiPopupFlags_AnyPopup)) {
            if (!before_menu) before_menu.emplace(*editable, view);

            return;
        }

        if (before_menu && before_menu->content != FigureState::describe(*editable, view)) history.push_back(std::move(*before_menu));

        before_menu.reset();

        if (ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_Z)) undo();
    }

    /// Returns to the state before the last change.
    void undo() {
        if (history.empty()) {
            gui.notify("There is no change to undo."); return;
        }

        FigureState& state = history.back(); editable->figure = state.figure; editable->plots = std::move(state.plots);

        editable->labels = std::move(state.labels); view = std::move(state.view); history.pop_back();

        keepState(); update(); target = 0;
    }

    /// Makes a change of the lines or plots, keeping the state of the other plots.
    void applyEdit(const FigureEdit& edit) {
        history.push_back(before_menu ? std::move(*before_menu) : FigureState(*editable, view)); before_menu.reset();

        keepState(); editable->change(edit);

        if (edit.kind == FigureEdit::Kind::RemovePlot) view.plots.erase(view.plots.begin() + static_cast<std::ptrdiff_t>(edit.plot));

        view.plots.resize(editable->plots.size()); update();
    }

    /// Copies the visibility of the lines, and makes ImPlot forget the plots, which it identifies by their positions, and restore them.
    void keepState() {
        for (size_t i = 0; i < view.plots.size(); ++i) {
            std::vector<ViewerLine>& lines = editable->labels[i].lines; view.plots[i].is_kept = true;

            for (size_t j = 0; j < lines.size(); ++j) lines[j].hidden = !view.plots[i].shown[j];
        }

        ImPlot::BustPlotCache();
    }

    /// Updates the figure, its grid, and its animation, and shows the legends except for a single visible line.
    void update() {
        editable->update(); view.grid.fit(editable->figure); playback.count(editable->figure); redraws = kRedraws;

        for (size_t i = 0; i < view.plots.size(); ++i) {
            PlotView& plot = view.plots[i]; const std::vector<ViewerLine>& lines = editable->labels[i].lines;

            if (lines.size() == 1 && !lines[0].hidden) plot.flags |= ImPlotFlags_NoLegend;

            else if (lines.size() == 1 || plot.shown.size() <= 1) plot.flags &= ~ImPlotFlags_NoLegend;
        }
    }

    /// Saves or opens the file confirmed in a dialog.
    void handleDialog(FileDialogKind kind, const std::string& path) {
        if (kind == FileDialogKind::OpenPlotFile) openFile(path);

        else if (kind == FileDialogKind::SavePlotInput) saveInput(path);

        else savePlot(path);
    }

    /// Saves the plots as they are shown to an image.
    void savePlot(const std::string& path) {
        const ImageStatus status = saveImage(editable->figure, path, playback.frame(), &view);

        if (status == ImageStatus::Saved) gui.notify("The plot '" + path + "' was saved.");

        else if (status == ImageStatus::NotWritten) gui.notify("The plot '" + path + "' could not be written to disk.", 6.0);

        else {
            const std::string size = imageSize(editable->figure.image);

            gui.notify("The image of " + size + " px is too large, so a smaller '--size' or '--dpi' is needed.", 6.0);
        }
    }

    /// Saves the plots as they are shown to an input file, with the frame of a paused animation.
    void saveInput(const std::string& path) {
        ShownFigure shown(*editable, view); shown.figure.frame = playback.nframe > 1 && !playback.playing ? playback.frame() : -1;

        if (shown.figure.save_input(shown.figure.ctx, &shown.figure, path.c_str())) gui.notify("The input '" + path + "' was saved.");

        else gui.notify("The input '" + path + "' could not be written to disk.", 6.0);
    }

    /// Adds the lines of a matrix file to the target plot and refits it, or replaces all plots by those of an input file.
    void openFile(const std::string& path) {
        const bool is_input = path.size() >= 5 && path.compare(path.size() - 5, 5, ".json") == 0; char error[512] = "";

        const ViewerFigure& figure = editable->figure; ViewerFigure opened{}; const size_t nline = editable->plots[target].nline;

        if (!figure.open_file(figure.ctx, path.c_str(), is_input, nline, &opened, error, sizeof(error))) {
            gui.notify("The '" + std::string(error) + "' error prevents opening the file.", 6.0); return;
        }

        history.emplace_back(*editable, view); before_menu.reset();

        if (is_input) {
            ImPlot::BustPlotCache(); editable.emplace(opened); view = FigureView(opened); playback = Playback(opened); target = 0;
        }

        else {
            keepState(); editable->addLines(target, opened.plots[0]); editable->refit(target); update();
        }

        redraws = kRedraws;

        gui.notify("The file '" + path + "' was opened.");
    }
};

/// Enlarges a hidden window for all rows and columns of plots as far as the screen allows, centers it, and shows it.
static void fitWindow(GLFWwindow* window, const ViewerFigure& figure) {
    int x = 0, y = 0, screen_w = 0, screen_h = 0; GLFWmonitor* monitor = glfwGetPrimaryMonitor();

    if (monitor) glfwGetMonitorWorkarea(monitor, &x, &y, &screen_w, &screen_h);

    if (screen_w > 0 && screen_h > 0) {
        const double full_w = kWindowWidth * figure.ncol, full_h = kWindowHeight * figure.nrow;

        const double scale = std::min({ 1.0, kScreenFraction * screen_w / full_w, kScreenFraction * screen_h / full_h });

        const int width = static_cast<int>(scale * full_w), height = static_cast<int>(scale * full_h);

        glfwSetWindowSize(window, width, height); glfwSetWindowPos(window, x + (screen_w - width) / 2, y + (screen_h - height) / 2);
    }

    glfwShowWindow(window);
}

/// Saves the plots or shows them in a window until it is closed, returning false on any failure.
static bool runPlot(const ViewerFigure& figure) {
    WindowContext ctx; ViewerGui gui; const bool has_window = !figure.image.path;

    if (!ctx.open(kWindowWidth, kWindowHeight, "Zinq Plotter", has_window && figure.nplot == 1)) return false;

    if (has_window && figure.nplot > 1) fitWindow(ctx.window, figure);

    if (!has_window) {
        const ImageStatus status = saveImage(EditableFigure(figure).figure, figure.image.path, std::max(figure.frame, 0), nullptr);

        if (status == ImageStatus::TooLarge) {
            const std::string size = imageSize(figure.image);

            std::cerr << "\nPLOT IMAGE OF " << size << " PIXELS IS TOO LARGE, REDUCE ITS SIZE OR RESOLUTION" << std::endl;
        }

        return status == ImageStatus::Saved;
    }

    if (!gui.init(ctx.window)) {
        std::cerr << "\nIMGUI INITIALIZATION FAILED FOR PLOT" << std::endl;

        return false;
    }

    PlotWindow(figure, ctx.window, gui).run();

    return true;
}

extern "C" {
    /// Saves line plots when their image has a path, otherwise shows them in an interactive window until it is closed.
    bool viewer_open_plot(const ViewerFigure *figure) {
        try {
            return runPlot(*figure);
        }

        catch (const std::exception& err) {
            std::cerr << "\nPLOT FAILED WITH '" << err.what() << "' EXCEPTION" << std::endl;
        }

        catch (...) {
            std::cerr << "\nPLOT FAILED WITH AN UNKNOWN EXCEPTION" << std::endl;
        }

        return false;
    }
}
