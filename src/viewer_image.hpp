/// Declares the offscreen target of the line plots and the PNG export shared with the molecular viewer.
#pragma once

#include <string>

/// Multisampled framebuffer with a single-sample copy, into which an image of any size is drawn independently of the window.
struct ImageTarget {
    unsigned int fbo = 0, resolve_fbo = 0, color = 0, resolve_color = 0, stencil = 0; int width = 0, height = 0;

    /// Constructs a target without framebuffers.
    ImageTarget() = default;

    /// Releases the framebuffers and their storage.
    ~ImageTarget();

    /// Forbids copies, since the framebuffers have a single owner.
    ImageTarget(const ImageTarget&) = delete;

    /// Forbids copies, since the framebuffers have a single owner.
    ImageTarget& operator=(const ImageTarget&) = delete;

    /// Allocates the framebuffers, returning false when the image exceeds the limits or the memory of the graphics card.
    bool init(int target_w, int target_h);

    /// Averages the samples into the single-sample framebuffer and binds it, so that its pixels can be read.
    void resolve() const;
};

/// Writes the pixels of the bound framebuffer to a PNG file, storing a positive resolution in dots per inch as its print size.
bool savePng(const std::string& path, int width, int height, bool transparent, double dpi = 0.0);
