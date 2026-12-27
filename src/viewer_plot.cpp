/// Renders an interactive line plot filling its own window.
#include <glad/gl.h>

#include "viewer.h"
#include "viewer_gui.hpp"
#include "viewer_window.hpp"

#include <imgui.h>
#include <implot.h>
#include <implot_internal.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <string>

/// Line colors in a fixed order that keeps neighboring lines distinguishable with color vision deficiency on the dark background.
static constexpr ImU32 kLineColors[] = {
    IM_COL32( 51, 140, 237, 255), IM_COL32(231, 102,  36, 255), IM_COL32(  0, 168, 136, 255), IM_COL32(210, 142,   5, 255),
    IM_COL32(226,  77, 139, 255), IM_COL32( 10, 172,  35, 255), IM_COL32(152, 135, 239, 255), IM_COL32(235,  98,  99, 255),
};

/// Fraction of the data range left free below and above the lines when the vertical axis is fitted.
static constexpr double kFitMargin = 0.05;

/// Owns the ImPlot context, which must be destroyed before the ImGui context it draws with.
struct PlotContext {
    /// Creates the ImPlot context, selects the line colors, and leaves space for the half of a tick label beyond the end of the axis.
    PlotContext() {
        ImPlot::CreateContext(); ImPlotStyle& style = ImPlot::GetStyle(); const float scale = ImGui::GetStyle().FontScaleDpi;

        style.Colormap = ImPlot::AddColormap("Zinq", kLineColors, IM_ARRAYSIZE(kLineColors));

        style.PlotPadding = ImVec2(24.0f * scale, 10.0f * scale);
    }

    /// Destroys the ImPlot context.
    ~PlotContext() { ImPlot::DestroyContext(); }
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

/// Draws one line at a frame in the next color of the colormap, where a line with fewer frames stays at its last one.
static void drawLine(const ViewerLine& line, int frame, float weight) {
    LineFrame data{line, std::min(frame, line.nframe - 1)};

    const auto getter = [](int index, void* user) { return static_cast<const LineFrame*>(user)->point(index); };

    if (line.hidden) ImPlot::HideNextItem();

    ImPlot::PlotLineG(line.label, getter, &data, line.count, ImPlotSpec(ImPlotProp_LineWeight, weight));
}

/// Draws the play button and the frame slider in a row, where 'Space' plays or pauses and the arrow keys step by one frame.
static void drawPlayback(Playback& playback) {
    const float scale = ImGui::GetStyle().FontScaleDpi, margin = 10.0f * scale; int number = playback.frame() + 1;

    ImGui::SetCursorPosX(margin);

    bool toggle = ImGui::Button(playback.playing ? "Pause" : "Play", ImVec2(60.0f * scale, 0.0f));

    ImGui::SameLine(); ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x - margin);

    const std::string format = "%d / " + std::to_string(playback.nframe);

    ImGui::PushStyleColor(ImGuiCol_FrameBg, ImGui::GetStyle().Colors[ImGuiCol_WindowBg]);

    if (ImGui::SliderInt("##Frame", &number, 1, playback.nframe, format.c_str(), ImGuiSliderFlags_AlwaysClamp)) playback.seek(number - 1);

    ImGui::PopStyleColor();

    if (!ImGui::GetIO().WantTextInput) {
        toggle |= ImGui::IsKeyPressed(ImGuiKey_Space, false);

        if (ImGui::IsKeyPressed(ImGuiKey_LeftArrow))  playback.seek(playback.frame() - 1);
        if (ImGui::IsKeyPressed(ImGuiKey_RightArrow)) playback.seek(playback.frame() + 1);
    }

    if (toggle) playback.playing = !playback.playing;
}

/// Draws the plot and the playback of an animation over the whole window as a background that the GUI does not move away from the edges.
static void drawPlot(const ViewerPlot& plot, Playback& playback) {
    ImGuiWindowFlags window_flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBackground;

    window_flags |= ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoNav | ImGuiWindowFlags_NoScrollWithMouse;

    ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f)); ImGui::SetNextWindowSize(ImGui::GetIO().DisplaySize);

    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f)); ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);

    ImGui::Begin("##PlotWindow", nullptr, window_flags); ImGui::PopStyleVar(2);

    const std::string title = std::string(plot.title ? plot.title : "") + "##Plot";

    const ImPlotFlags flags = plot.nline == 1 ? ImPlotFlags_NoLegend : ImPlotFlags_None;

    ImVec2 size = ImGui::GetContentRegionAvail();

    if (playback.nframe > 1) size.y -= ImGui::GetFrameHeightWithSpacing() + 10.0f * ImGui::GetStyle().FontScaleDpi;

    if (ImPlot::BeginPlot(title.c_str(), size, flags)) {
        setupAxis(ImAxis_X1, plot.xlabel, plot.xlim, plot.ylim, plot.xlog);
        setupAxis(ImAxis_Y1, plot.ylabel, plot.ylim, plot.xlim, plot.ylog);

        ImPlot::SetupLegend(ImPlotLocation_NorthEast);

        for (size_t i = 0; i < plot.nline; ++i) {
            drawLine(plot.lines[i], playback.frame(), 2.0f * ImGui::GetStyle().FontScaleDpi);
        }

        fitFrames(plot); addFitMargin(); ImPlot::EndPlot();
    }

    if (playback.nframe > 1) drawPlayback(playback);

    ImGui::End();
}

/// Opens the plot window and redraws it until it is closed, returning false on any initialization failure.
static bool runPlot(const ViewerPlot& plot) {
    WindowContext ctx; ViewerGui gui;

    if (!ctx.open(960, 720, "Zinq Plotter")) return false;

    glfwSwapInterval(1);

    if (!gui.init(ctx.window)) {
        std::cerr << "\nIMGUI INITIALIZATION FAILED FOR PLOT" << std::endl;

        return false;
    }

    const PlotContext plot_context; const ImVec4 background = ImGui::GetStyle().Colors[ImGuiCol_FrameBg];

    Playback playback(plot);

    while (!glfwWindowShouldClose(ctx.window)) {
        int width = 0, height = 0;

        glfwPollEvents(); glfwGetFramebufferSize(ctx.window, &width, &height);

        glViewport(0, 0, width, height);

        glClearColor(background.x, background.y, background.z, 1.0f); glClear(GL_COLOR_BUFFER_BIT);

        gui.newFrame(); drawPlot(plot, playback); gui.draw();

        playback.advance(ImGui::GetIO().DeltaTime, plot.fps);

        glfwSwapBuffers(ctx.window);
    }

    return true;
}

extern "C" {
    /// Opens a window showing only an interactive line plot, blocking until it is closed.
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
