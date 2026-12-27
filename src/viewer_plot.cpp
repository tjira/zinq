/// Renders an interactive line plot filling its own window.
#include <glad/gl.h>

#include "viewer.h"
#include "viewer_gui.hpp"
#include "viewer_window.hpp"

#include <imgui.h>
#include <implot.h>
#include <implot_internal.h>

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

/// Sets the label, scale, and initial limits of an axis, fitting it to the points inside the limits of the other axis.
static void setupAxis(ImAxis axis, const char* label, const double* limits, const double* other_limits, bool logarithmic) {
    ImPlot::SetupAxis(axis, label, other_limits ? ImPlotAxisFlags_RangeFit : ImPlotAxisFlags_None);

    if (logarithmic) ImPlot::SetupAxisScale(axis, ImPlotScale_Log10);

    if (limits) ImPlot::SetupAxisLimits(axis, limits[0], limits[1]);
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

/// Returns a point of a line with the scaled and shifted ordinate, using the point index as the abscissa when it is missing.
static ImPlotPoint linePoint(int index, void* data) {
    const ViewerLine& line = *static_cast<const ViewerLine*>(data); const size_t shift = static_cast<size_t>(index) * line.stride;

    const auto read = [shift](const double* values) {
        return *reinterpret_cast<const double*>(reinterpret_cast<const char*>(values) + shift);
    };

    return ImPlotPoint(line.x ? read(line.x) : index, line.scale * read(line.y) + line.offset);
}

/// Draws one line in the next color of the colormap.
static void drawLine(const ViewerLine& line, float weight) {
    if (line.hidden) ImPlot::HideNextItem();

    ImPlot::PlotLineG(line.label, linePoint, const_cast<ViewerLine*>(&line), line.count, ImPlotSpec(ImPlotProp_LineWeight, weight));
}

/// Draws the plot over the whole window as a background that the GUI does not move away from the edges.
static void drawPlot(const ViewerPlot& plot) {
    ImGuiWindowFlags window_flags = ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoBackground;

    window_flags |= ImGuiWindowFlags_NoBringToFrontOnFocus;

    ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f)); ImGui::SetNextWindowSize(ImGui::GetIO().DisplaySize);

    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f)); ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);

    ImGui::Begin("##PlotWindow", nullptr, window_flags); ImGui::PopStyleVar(2);

    const std::string title = std::string(plot.title ? plot.title : "") + "##Plot";

    const ImPlotFlags flags = plot.nline == 1 ? ImPlotFlags_NoLegend : ImPlotFlags_None;

    if (ImPlot::BeginPlot(title.c_str(), ImGui::GetContentRegionAvail(), flags)) {
        setupAxis(ImAxis_X1, plot.xlabel, plot.xlim, plot.ylim, plot.xlog);
        setupAxis(ImAxis_Y1, plot.ylabel, plot.ylim, plot.xlim, plot.ylog);

        ImPlot::SetupLegend(ImPlotLocation_NorthEast);

        for (size_t i = 0; i < plot.nline; ++i) drawLine(plot.lines[i], 2.0f * ImGui::GetStyle().FontScaleDpi);

        addFitMargin(); ImPlot::EndPlot();
    }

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

    while (!glfwWindowShouldClose(ctx.window)) {
        int width = 0, height = 0;

        glfwPollEvents(); glfwGetFramebufferSize(ctx.window, &width, &height);

        glViewport(0, 0, width, height);

        glClearColor(background.x, background.y, background.z, 1.0f); glClear(GL_COLOR_BUFFER_BIT);

        gui.newFrame(); drawPlot(plot); gui.draw();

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
