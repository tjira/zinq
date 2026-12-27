/// Renders an interactive line plot filling its own window or an image for print.
#include <glad/gl.h>

#include "viewer.h"
#include "viewer_gui.hpp"
#include "viewer_image.hpp"
#include "viewer_window.hpp"

#include <imgui.h>
#include <implot.h>
#include <implot_internal.h>
#include <imgui_impl_opengl3.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

/// Fraction of the data range left free below and above the lines when the vertical axis is fitted.
static constexpr double kFitMargin = 0.05;

/// Size of an unscaled pixel in points on paper, which prints the interface text of 15 pixels with a height of 8 points.
static constexpr double kPrintPixel = 8.0 / 15.0;

/// Smallest line width in pixels for which the gaps at the corners of a line are filled.
static constexpr float kRoundedWidth = 3.0f;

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

    style.Colors[ImPlotCol_FrameBg]    = style.Colors[ImPlotCol_PlotBg]     = style.Colors[ImPlotCol_LegendBg] = white;
    style.Colors[ImPlotCol_TitleText]  = style.Colors[ImPlotCol_LegendText] = style.Colors[ImPlotCol_AxisText] = black;
    style.Colors[ImPlotCol_PlotBorder] = style.Colors[ImPlotCol_AxisTick]                                      = black;
    style.Colors[ImPlotCol_AxisGrid]   = style.Colors[ImPlotCol_LegendBorder]                                  =  gray;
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

    /// Copies the state of the current plot.
    void capture(const ViewerPlot& plot) {
        const ImPlotPlot& current = *ImPlot::GetCurrentPlot(); shown.assign(plot.nline, true);

        x.capture(current.Axes[ImAxis_X1]); y.capture(current.Axes[ImAxis_Y1]);

        flags = current.Flags; location = current.Items.Legend.Location; legend_flags = current.Items.Legend.Flags;

        for (size_t i = 0; i < plot.nline; ++i) if (const ImPlotItem* item = ImPlot::GetItem(plot.lines[i].label)) shown[i] = item->Show;
    }
};

/// Playback of the animation, which advances with the elapsed time and starts over after the last frame.
struct Playback {
    double position = 0.0; int nframe = 1; bool playing = true;

    /// Counts the frames of the longest line.
    explicit Playback(const ViewerPlot& plot) {
        for (size_t i = 0; i < plot.nline; ++i) nframe = std::max(nframe, plot.lines[i].nframe);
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

/// Draws one line with its markers at a frame or at its last one, rounding the corners of an opaque line when they are visible.
static void drawLine(const ViewerLine& line, int frame) {
    LineFrame data{line, std::min(frame, line.nframe - 1)}; const float scale = ImGui::GetStyle().FontScaleDpi;

    const auto getter = [](int index, void* user) { return static_cast<const LineFrame*>(user)->point(index); };

    const auto channel = [&line](int shift) { return static_cast<float>(line.color >> shift & 0xFF) / 255.0f; };

    ImPlotSpec spec;

    spec.LineColor = ImVec4(channel(16), channel(8), channel(0), static_cast<float>(line.alpha));

    spec.LineWeight = static_cast<float>(line.width) * scale;

    spec.Marker = line.marker > 0 ? ImPlotMarker_Circle + line.marker - 1 : ImPlotMarker_None;

    spec.MarkerSize = 4.0f * scale;

    if (line.hidden) ImPlot::HideNextItem();

    ImPlot::PlotLineG(line.label, getter, &data, line.count, spec);

    if (line.alpha < 1.0 || spec.LineWeight < kRoundedWidth) return;

    spec.Marker = ImPlotMarker_Circle; spec.MarkerSize = 0.5f * spec.LineWeight; spec.LineWeight = 0.0f;

    ImPlot::PlotScatterG(line.label, getter, &data, line.count, spec);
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
    const std::string title = std::string(plot.title ? plot.title : "") + "##Plot";

    if (!ImPlot::BeginPlot(title.c_str(), size, view ? flags | view->flags : flags)) return false;

    if (view) {
        view->x.setup(ImAxis_X1, plot.xlabel); view->y.setup(ImAxis_Y1, plot.ylabel);
    }

    else {
        setupAxis(ImAxis_X1, plot.xlabel, plot.xlim, plot.ylim, plot.xlog);
        setupAxis(ImAxis_Y1, plot.ylabel, plot.ylim, plot.xlim, plot.ylog);
    }

    ImPlot::SetupLegend(view ? view->location : ImPlotLocation_NorthEast, view ? view->legend_flags : ImPlotLegendFlags_None);

    return true;
}

/// Draws the plot and the playback of an animation over the whole window and copies the state of the plot for an image.
static void drawWindow(const ViewerPlot& plot, Playback& playback, ViewerGui& gui, PlotView& view) {
    bool save = ImGui::IsKeyChordPressed(ImGuiMod_Ctrl | ImGuiKey_S);

    beginBackground(); ImVec2 size = ImGui::GetContentRegionAvail();

    if (playback.nframe > 1) size.y -= ImGui::GetFrameHeightWithSpacing() + 10.0f * ImGui::GetStyle().FontScaleDpi;

    if (beginPlot(plot, size, plot.nline == 1 ? ImPlotFlags_NoLegend : ImPlotFlags_None, nullptr)) {
        for (size_t i = 0; i < plot.nline; ++i) drawLine(plot.lines[i], playback.frame());

        fitFrames(plot); addFitMargin(); view.capture(plot);

        const ImGuiID id = ImPlot::GetCurrentPlot()->ID; ImPlot::EndPlot(); ImGui::PushOverrideID(id);

        if (ImGui::BeginPopup("##PlotContext")) {
            ImGui::Separator(); save |= ImGui::MenuItem("Save PNG...", "Ctrl+S"); ImGui::EndPopup();
        }

        ImGui::PopID();
    }

    if (playback.nframe > 1) drawPlayback(playback, !gui.isAnyDialogOpen());

    ImGui::End();

    if (save) gui.openPlotDialog();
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

/// Copies the visible lines of a plot with the colors of an image and a space between the color and the text in the legend.
static std::vector<ViewerLine> imageLines(const ViewerPlot& plot, const PlotView* view, std::vector<std::string>& labels) {
    std::vector<ViewerLine> lines; labels.reserve(plot.nline);

    for (size_t i = 0; i < plot.nline; ++i) if (view ? view->shown[i] : !plot.lines[i].hidden) {
        labels.push_back(std::string(" ") + plot.lines[i].label); lines.push_back(plot.lines[i]);

        lines.back().label = labels.back().c_str(); lines.back().hidden = false;

        if (!plot.image.dark) lines.back().color = lines.back().print_color;
    }

    return lines;
}

/// Draws all lines of the plot over the whole image.
static void drawImage(const ViewerPlot& plot, int frame, ImPlotFlags flags, const PlotView* view) {
    beginBackground();

    if (beginPlot(plot, ImGui::GetContentRegionAvail(), flags | ImPlotFlags_NoInputs | ImPlotFlags_NoMouseText, view)) {
        const AxisStrokes x(ImAxis_X1, view ? view->x.flags : 0), y(ImAxis_Y1, view ? view->y.flags : 0);

        setupTicks(); ImPlot::SetupFinish(); x.drawGrid(); y.drawGrid();

        for (size_t i = 0; i < plot.nline; ++i) drawLine(plot.lines[i], frame);

        x.drawTicks(); y.drawTicks(); drawBorder(); fitFrames(plot); addFitMargin(); ImPlot::EndPlot();
    }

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

/// Draws a frame of the plot offscreen and saves it, repeating the state of the window if given.
static ImageStatus saveImage(const ViewerPlot& plot, const std::string& path, int frame, const PlotView* view) {
    const ViewerImage& image = plot.image; ImageTarget target; ImageStatus status = ImageStatus::TooLarge;

    const ImPlotFlags flags = plot.nline == 1 ? ImPlotFlags_NoLegend : ImPlotFlags_None;

    const int width = imagePixels(image.width, image.dpi), height = imagePixels(image.height, image.dpi);

    std::vector<std::string> labels; const std::vector<ViewerLine> lines = imageLines(plot, view, labels);

    ViewerPlot visible = plot; visible.lines = lines.data(); visible.nline = lines.size();

    if (target.init(width, height)) {
        const ImageContext context(image, width, height); const ImVec4 background = ImPlot::GetStyleColorVec4(ImPlotCol_FrameBg);

        for (int i = 0; i < kRedraws; ++i) {
            ImGui_ImplOpenGL3_NewFrame(); ImGui::NewFrame(); drawImage(visible, frame, flags, view); ImGui::Render();

            glBindFramebuffer(GL_FRAMEBUFFER, target.fbo); glViewport(0, 0, width, height);

            glClearColor(background.x, background.y, background.z, 1.0f); glClear(GL_COLOR_BUFFER_BIT);

            ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        }

        target.resolve(); status = savePng(path, width, height, false, image.dpi) ? ImageStatus::Saved : ImageStatus::NotWritten;
    }

    glBindFramebuffer(GL_FRAMEBUFFER, 0);

    return status;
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

/// Redraws the plot window until it is closed, sleeping while nothing changes.
static void runWindow(const ViewerPlot& plot, const WindowContext& ctx, ViewerGui& gui) {
    const PlotContext plot_context; const ImVec4 background = ImGui::GetStyle().Colors[ImGuiCol_FrameBg];

    Playback playback(plot); PlotView view; int redraws = kRedraws; glfwSwapInterval(1);

    while (!glfwWindowShouldClose(ctx.window)) {
        int width = 0, height = 0; const bool playing = playback.playing && playback.nframe > 1;

        redraws = pollEvents(redraws, playing, gui.isToastActive() || gui.isAnyDialogOpen());

        glfwGetFramebufferSize(ctx.window, &width, &height); glViewport(0, 0, width, height);

        glClearColor(background.x, background.y, background.z, 1.0f); glClear(GL_COLOR_BUFFER_BIT);

        gui.newFrame(); playback.advance(ImGui::GetIO().DeltaTime, plot.fps); drawWindow(plot, playback, gui, view);

        const std::string path = gui.renderPlotOverlays(); gui.draw(); glfwSwapBuffers(ctx.window);

        if (path.empty()) continue;

        const ImageStatus status = saveImage(plot, path, playback.frame(), &view);

        if (status == ImageStatus::Saved) gui.notify("The plot '" + path + "' was saved.");

        else if (status == ImageStatus::NotWritten) gui.notify("The plot '" + path + "' could not be written to disk.", 6.0);

        else gui.notify("The image of " + imageSize(plot.image) + " px is too large, so a smaller '--size' or '--dpi' is needed.", 6.0);
    }
}

/// Saves the plot or shows it in a window until it is closed, returning false on any failure.
static bool runPlot(const ViewerPlot& plot) {
    WindowContext ctx; ViewerGui gui;

    if (!ctx.open(960, 720, "Zinq Plotter", !plot.image.path)) return false;

    if (plot.image.path) {
        const ImageStatus status = saveImage(plot, plot.image.path, 0, nullptr);

        if (status == ImageStatus::TooLarge) {
            std::cerr << "\nPLOT IMAGE OF " << imageSize(plot.image) << " PIXELS IS TOO LARGE, REDUCE ITS SIZE OR RESOLUTION" << std::endl;
        }

        return status == ImageStatus::Saved;
    }

    if (!gui.init(ctx.window)) {
        std::cerr << "\nIMGUI INITIALIZATION FAILED FOR PLOT" << std::endl;

        return false;
    }

    runWindow(plot, ctx, gui);

    return true;
}

extern "C" {
    /// Saves a line plot when its image has a path, otherwise shows it in an interactive window until it is closed.
    bool viewer_open_plot(const ViewerPlot *plot) {
        try {
            return runPlot(*plot);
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
