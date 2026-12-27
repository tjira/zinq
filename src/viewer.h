#pragma once

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// Receives the process handle, raw output chunks, end of output, and exit code of a calculation launched by the viewer.
typedef struct ViewerJobSink {
    void *ctx;

    /// Reports the operating system handle of the started child process so that it can be terminated.
    void (*on_start)(void *ctx, uint64_t process);

    /// Appends a raw chunk of the merged standard output and standard error streams of the child process.
    void (*on_output)(void *ctx, const char *data, size_t len);

    /// Signals that both output streams closed, after which the process handle must no longer be terminated.
    void (*on_eof)(void *ctx);

    /// Reports the exit code of the finished child process, negative when it was killed or could not be started.
    void (*on_exit)(void *ctx, int code);
} ViewerJobSink;

/// Files, camera, and graphics of a molecular view, where a negative index and a zero distance or isovalue are chosen automatically.
typedef struct ViewerView {
    const char *file;
    const char *cube;

    int32_t frame;

    int32_t size[2];

    struct {
        float      target[3];
        float orientation[4];

        float   distance;
        float        fov;
        float near_plane;
        float  far_plane;

        int32_t projection;
    } camera;

    struct {
        int32_t style;

        float scale;

        int32_t geometry;

        int32_t sphere_subdivisions;
        int32_t    cylinder_sectors;

        bool labels;
    } atoms;

    struct {
        int32_t style;

        float    radius;
        float tolerance;
        float     blend;

        float color[3];

        bool   gradient;
        bool lock_first;
    } bonds;

    struct {
        float          ambient;
        float              key;
        float         specular;
        float        roughness;
        float             hemi;
        float           shadow;
        float         softness;
        float     depth_cueing;
        float        occlusion;
        float occlusion_radius;
        float          outline;

        float offset[3];
    } lighting;

    struct {
        float     color[3];
        float       fog[3];
        float selection[3];

        bool fog_matches;
    } background;

    struct {
        bool visible;

        int32_t field;

        float     isovalue;
        float      opacity;
        float edge_opacity;
        float   absorption;

        float positive[3];
        float negative[3];
    } orbital;

    struct {
        const char *image;

        float scale;

        bool transparent;
    } write;
} ViewerView;

/// Callbacks of the hosting zinq executable that validate, size, run, and terminate electronic structure calculations.
typedef struct ViewerHost {
    void *ctx;

    /// Retrieves the name of the builtin basis set at an index, returning false past the last one.
    bool (*basis_name)(void *ctx, size_t index, const char **name, size_t *len);

    /// Parses and validates a zinq JSON input, writing a null-terminated error message on failure.
    bool (*validate)(void *ctx, const char *json, char *err, size_t err_len);

    /// Counts the basis functions of a charged JSON array of atoms in a basis, returning a negative value and an error message on failure.
    int64_t (*count_basis)(void *ctx, const char *atoms, const char *basis, int32_t charge, uint32_t multiplicity, char *err, size_t err_len);

    /// Runs zinq on an input file inside a working directory, blocking until the process exits and streaming its output.
    void (*run)(void *ctx, const char *cwd, const char *input, const ViewerJobSink *sink);

    /// Forcibly terminates a running calculation by the process handle reported through the sink.
    void (*kill)(void *ctx, uint64_t process);

    /// Downloads a URL over HTTPS, passing the response body to a callback and returning the HTTP status, or -1 when the request failed.
    int (*fetch)(void *ctx, const char *url, void (*append)(void *user, const char *data, size_t len), void *user);

    /// Opens a URL in the default web browser of the operating system without waiting for the browser to close.
    void (*open_url)(void *ctx, const char *url);

    /// Writes an input file that reproduces the given view, returning whether it succeeded.
    bool (*save_view)(void *ctx, const ViewerView *view, const char *path);

    /// Default view without files, which is the only source of the default camera and graphics.
    const ViewerView *defaults;

    /// Null-terminated version string of the hosting zinq executable, shown in the about window of the viewer.
    const char *version;
} ViewerHost;

/// Line of a plot whose coordinates are read from strided memory, where missing abscissas are replaced by the point index.
/// The colors on the dark and on the white background are 0xRRGGBB and the marker is 0 for none or counted from 1 in the order of ImPlot.
/// The style is 0 for a solid, 1 for a dashed, 2 for a dotted, and 3 for a dash-dotted line.
/// The path and the column locate the plotted numbers in their matrix file, which only the host uses.
typedef struct ViewerLine {
    const char *label;

    const double *x;
    const double *y;

    int  count;
    int stride;
    int nframe;

    int frame_stride;

    double  scale;
    double offset;

    double width;
    double alpha;

    uint32_t       color;
    uint32_t print_color;

    int marker;
    int  style;

    const char *path;

    int column;

    bool hidden;
} ViewerLine;

/// Path, size in centimeters, and resolution of an image of the plots, whose path is null when it is selected in the window.
/// A size that is not fixed grows with the number of rows and columns.
typedef struct ViewerImage {
    const char *path;

    double  width;
    double height;

    double dpi;

    bool dark;

    bool fixed_size;
} ViewerImage;

/// Lines and axes of a plot, where null labels are omitted and null limits are fitted to the data.
typedef struct ViewerPlot {
    const char  *title;
    const char *xlabel;
    const char *ylabel;

    const double *xlim;
    const double *ylim;

    bool xlog;
    bool ylog;

    const ViewerLine *lines;

    size_t nline;
} ViewerPlot;

/// Plots filling a grid by rows, with a common image, frame rate, and frame at which they are paused unless it is negative.
typedef struct ViewerFigure {
    const ViewerPlot *plots;

    size_t nplot;

    int nrow;
    int ncol;

    double fps;

    int frame;

    ViewerImage image;

    void *ctx;

    /// Reads a figure with the lines of a matrix file, or all plots of an input file, writing a null-terminated error message on failure.
    /// The default colors and the visibility of the lines follow those of the given number of preceding lines.
    bool (*open_file)(void *ctx, const char *path, bool is_input, size_t nline, struct ViewerFigure *figure, char *err, size_t err_len);

    /// Writes an input file showing the given figure, which is this one with the changes made in the window.
    bool (*save_input)(void *ctx, const struct ViewerFigure *figure, const char *path);
} ViewerFigure;

/// Saves line plots when their image has a path, otherwise shows them in an interactive window until it is closed.
bool viewer_open_plot(const ViewerFigure *figure);

/// Saves a molecular view when its image has a path, otherwise shows it in an interactive window until it is closed.
bool viewer_open_window(const ViewerView *view, const ViewerHost *host);

#ifdef __cplusplus
}
#endif
