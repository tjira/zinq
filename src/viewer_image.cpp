/// Draws images offscreen and encodes them as PNG files with a print resolution.
#include "viewer_image.hpp"

#include <glad/gl.h>

#define STB_IMAGE_WRITE_IMPLEMENTATION

#include <stb_image_write.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <vector>

/// Length of the PNG signature and the image header chunk, behind which the resolution chunk is inserted.
static constexpr size_t kPngHeaderSize = 33;

/// Largest number of pixels of an image, whose size in bytes must fit into the 32-bit integers of the PNG encoder.
static constexpr int64_t kMaxPixels = int64_t(1) << 28;

/// Number of pixels above which an image is drawn with fewer samples to save graphics memory.
static constexpr int64_t kManyPixels = int64_t(1) << 25;

/// Creates a framebuffer with a color buffer of the given number of samples, returning false when it cannot be allocated.
static bool createFramebuffer(unsigned int& fbo, unsigned int& color, int samples, int width, int height) {
    glGenFramebuffers(1, &fbo); glBindFramebuffer(GL_FRAMEBUFFER, fbo);

    glGenRenderbuffers(1, &color); glBindRenderbuffer(GL_RENDERBUFFER, color);

    glRenderbufferStorageMultisample(GL_RENDERBUFFER, samples, GL_RGBA8, width, height);

    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, color);

    return glGetError() == GL_NO_ERROR && glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
}

/// Appends a 32-bit integer with the most significant byte first, as required by the PNG format.
static void appendBigEndian(std::vector<unsigned char>& bytes, uint32_t value) {
    for (int shift = 24; shift >= 0; shift -= 8) bytes.push_back(static_cast<unsigned char>(value >> shift));
}

/// Evaluates the cyclic redundancy check of a PNG chunk with the reflected polynomial 0xEDB88320.
static uint32_t checksum(const unsigned char* bytes, size_t size) {
    uint32_t crc = 0xFFFFFFFFu;

    for (size_t i = 0; i < size; ++i) {
        crc ^= bytes[i];

        for (int bit = 0; bit < 8; ++bit) crc = crc >> 1 ^ (crc & 1u ? 0xEDB88320u : 0u);
    }

    return ~crc;
}

/// Assembles the PNG chunk with the physical pixel density in pixels per meter from the dots per inch.
static std::vector<unsigned char> resolutionChunk(double dpi) {
    const uint32_t density = static_cast<uint32_t>(std::lround(dpi / 0.0254));

    std::vector<unsigned char> chunk = { 0, 0, 0, 9, 'p', 'H', 'Y', 's' };

    appendBigEndian(chunk, density); appendBigEndian(chunk, density); chunk.push_back(1);

    appendBigEndian(chunk, checksum(chunk.data() + 4, chunk.size() - 4));

    return chunk;
}

/// Releases the framebuffers and their storage.
ImageTarget::~ImageTarget() {
    glDeleteFramebuffers(1, &fbo); glDeleteFramebuffers(1, &resolve_fbo);

    glDeleteRenderbuffers(1, &color); glDeleteRenderbuffers(1, &resolve_color);

    glDeleteRenderbuffers(1, &stencil);
}

/// Allocates the framebuffers, returning false when the image exceeds the limits or the memory of the graphics card.
bool ImageTarget::init(int target_w, int target_h) {
    GLint max_size = 0, max_viewport[2] = { 0, 0 }, max_samples = 0; width = target_w; height = target_h;

    glGetIntegerv(GL_MAX_RENDERBUFFER_SIZE, &max_size); glGetIntegerv(GL_MAX_VIEWPORT_DIMS, max_viewport);

    glGetIntegerv(GL_MAX_SAMPLES, &max_samples);

    if (width <= 0 || width > std::min(max_size, max_viewport[0])) return false;

    if (height <= 0 || height > std::min(max_size, max_viewport[1])) return false;

    const int64_t count = static_cast<int64_t>(width) * height; const int samples = count > kManyPixels ? 4 : 8;

    if (count > kMaxPixels) return false;

    for (int i = 0; i < 16 && glGetError() != GL_NO_ERROR; ++i) {}

    if (!createFramebuffer(resolve_fbo, resolve_color, 0, width, height)) return false;

    if (!createFramebuffer(fbo, color, std::min(samples, static_cast<int>(max_samples)), width, height)) return false;

    glGenRenderbuffers(1, &stencil); glBindRenderbuffer(GL_RENDERBUFFER, stencil);

    glRenderbufferStorageMultisample(GL_RENDERBUFFER, std::min(samples, static_cast<int>(max_samples)), GL_DEPTH24_STENCIL8, width, height);

    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_STENCIL_ATTACHMENT, GL_RENDERBUFFER, stencil);

    return glGetError() == GL_NO_ERROR && glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
}

/// Averages the samples into the single-sample framebuffer and binds it, so that its pixels can be read.
void ImageTarget::resolve() const {
    glBindFramebuffer(GL_READ_FRAMEBUFFER, fbo); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, resolve_fbo);

    glBlitFramebuffer(0, 0, width, height, 0, 0, width, height, GL_COLOR_BUFFER_BIT, GL_NEAREST);

    glBindFramebuffer(GL_FRAMEBUFFER, resolve_fbo);
}

/// Writes the pixels of the bound framebuffer to a PNG file, storing a positive resolution in dots per inch as its print size.
bool savePng(const std::string& path, int width, int height, bool transparent, double dpi) {
    if (width <= 0 || height <= 0) return false;

    std::vector<unsigned char> pixels(static_cast<size_t>(width) * static_cast<size_t>(height) * 4), png;

    glPixelStorei(GL_PACK_ALIGNMENT, 1);

    glReadPixels(0, 0, width, height, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());

    for (size_t i = 0; i < pixels.size(); i += 4) {
        if (!transparent) {
            pixels[i + 3] = 255;
        }

        else if (pixels[i + 3] == 0) {
            pixels[i] = 0; pixels[i + 1] = 0; pixels[i + 2] = 0;
        }
    }

    const auto append = [](void* context, void* data, int size) {
        const unsigned char* bytes = static_cast<const unsigned char*>(data);

        static_cast<std::vector<unsigned char>*>(context)->assign(bytes, bytes + size);
    };

    stbi_flip_vertically_on_write(1);

    if (!stbi_write_png_to_func(append, &png, width, height, 4, pixels.data(), width * 4) || png.size() < kPngHeaderSize) return false;

    if (dpi > 0.0) {
        const std::vector<unsigned char> chunk = resolutionChunk(dpi);

        png.insert(png.begin() + kPngHeaderSize, chunk.begin(), chunk.end());
    }

    std::ofstream file(std::filesystem::u8path(path), std::ios::binary);

    file.write(reinterpret_cast<const char*>(png.data()), static_cast<std::streamsize>(png.size())); file.close();

    return !file.fail();
}
