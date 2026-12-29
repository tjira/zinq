/// Streams Gaussian cube files into volumetric fields and estimates the contour levels that enclose most of their density.
#include "viewer_cube.hpp"
#include "viewer_path.hpp"
#include "viewer_ptable.hpp"

#include <algorithm>
#include <charconv>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string_view>
#include <type_traits>

/// Streams ASCII lines and numeric tokens from a Gaussian cube file through a fixed-size sliding buffer.
struct BufferedCubeStream {
    std::ifstream     file;
    std::vector<char>  buf;

    size_t pos = 0;
    size_t len = 0;

    bool eof = false;

    /// Opens a cube file stream and allocates the fixed-size sliding read buffer.
    BufferedCubeStream(const std::string& filepath) : file(nativePath(filepath), std::ios::binary), buf(256 * 1024) {}

    /// Checks whether the underlying file stream opened successfully.
    bool isOpen() const { return file.is_open(); }

    /// Returns the most numbers a file of this size can hold, each taking a digit and a separator, or no limit for an unseekable stream.
    double maxNumbers() {
        const std::streamoff start = file.tellg(), size = file.seekg(0, std::ios::end).tellg();

        file.clear(); file.seekg(start);

        return size < 0 ? std::numeric_limits<double>::infinity() : 0.5 * (static_cast<double>(size) + 1.0);
    }

    /// Compacts unparsed tail bytes and refills the sliding read buffer from disk.
    bool refill() {
        if (eof) return false;

        size_t rem = len - pos;

        if (rem > 0 && pos > 0) std::memmove(buf.data(), buf.data() + pos, rem);

        pos = 0; len = rem;

        file.read(buf.data() + rem, static_cast<std::streamsize>(buf.size() - rem));

        std::streamsize got = file.gcount();

        if (got <= 0) {
            eof = true; return len > 0;
        }

        len += static_cast<size_t>(got);

        return true;
    }

    /// Reads one newline-terminated line from the buffered stream without retaining the whole file.
    bool nextLine(std::string& out) {
        out.clear();

        while (true) {
            if (pos >= len && !refill()) return !out.empty();

            const char* p = buf.data() + pos; size_t rem = len - pos;

            const char* nl = static_cast<const char*>(std::memchr(p, '\n', rem));

            if (nl) {
                out.append(p, static_cast<size_t>(nl - p));

                pos += static_cast<size_t>(nl - p) + 1;

                return true;
            }

            out.append(p, rem); pos = len;
        }
    }

    /// Parses one numeric token from a contiguous character range using std::from_chars.
    template <typename T>
    static bool parseToken(const char* p, const char* end, T& out, const char*& ptr_out) {
        if constexpr (std::is_floating_point_v<T>) {
            double tmp = 0.0;

            auto res = std::from_chars(p, end, tmp);

            std::string_view tok(p, static_cast<size_t>(res.ptr - p));

            bool underflow = tok.find("e-") != std::string_view::npos || tok.find("E-") != std::string_view::npos;

            if (res.ec == std::errc::result_out_of_range && underflow) {
                out = T(0); ptr_out = res.ptr; return true;
            }

            if (res.ec != std::errc{}) return false;

            out = static_cast<T>(tmp); ptr_out = res.ptr; return true;
        }

        auto res = std::from_chars(p, end, out);

        if (res.ec != std::errc{}) return false;

        ptr_out = res.ptr; return true;
    }

    /// Skips whitespace and parses the next numeric token, keeping at least 128 buffered bytes so tokens never straddle a refill.
    template <typename T>
    bool nextNum(T& out) {
        while (true) {
            while (pos < len && static_cast<unsigned char>(buf[pos]) <= ' ') ++pos;

            if (pos < len) break;

            if (!refill()) return false;
        }

        if (len - pos < 128 && !eof) refill();

        if (buf[pos] == '+') ++pos;

        const char* after = nullptr;

        if (!parseToken(buf.data() + pos, buf.data() + len, out, after)) return false;

        pos = static_cast<size_t>(after - buf.data()); return true;
    }
};

/// Estimates and caches contour levels from the integrated orbital probability or electron density on the grid.
const CubeIsovalueRange& CubeField::getIsovalueRange() {
    if (isovalue_range) return *isovalue_range;

    auto& range = isovalue_range.emplace(); std::vector<float> magnitudes;

    magnitudes.reserve(values.size());

    const auto weight = [this](double magnitude) { return electron_density ? magnitude : magnitude * magnitude; };

    double total = 0.0;

    float min_sample = 0.0f, max_sample = 0.0f;

    bool have_sample = false;

    for (float value : values) {
        if (!std::isfinite(value)) continue;

        min_sample = have_sample ? std::min(min_sample, value) : value;
        max_sample = have_sample ? std::max(max_sample, value) : value;

        have_sample = true;

        const float magnitude = electron_density ? value : std::abs(value);

        if (magnitude <= 0.0f) continue;

        magnitudes.push_back(magnitude);

        total += weight(magnitude);
    }

    if (magnitudes.empty()) return range;

    std::sort(magnitudes.begin(), magnitudes.end());

    const float upper = std::nextafter(magnitudes.back(), 0.0f), closest = std::max(0.0f, std::max(min_sample, -max_sample));

    if (closest >= upper) return range;

    range.upper = upper;

    if (closest > 0.0f) range.minimum = std::nextafter(closest, upper);

    double excluded = 0.0;

    for (float magnitude : magnitudes) {
        excluded += weight(magnitude);

        if (range.lower == 0.0f && excluded >= 0.001 * total) range.lower = magnitude;

        if (excluded < 0.10 * total) continue;

        range.automatic = std::clamp(magnitude, range.minimum, range.upper);

        break;
    }

    if (range.lower >= range.upper) range.lower = 0.1f * range.upper;

    range.lower = std::max(range.lower, range.minimum);

    return range;
}

/// Parses a single- or multi-MO Gaussian cube file by streaming, converting Bohr coordinates to Angstroms.
CubeData CubeData::load(const std::string& filepath) {
    BufferedCubeStream stream(filepath);

    if (!stream.isOpen()) {
        std::cerr << "\nFAILED TO OPEN '" << filepath << "' CUBE FILE" << std::endl;

        return CubeData{};
    }

    const double max_numbers = stream.maxNumbers(); std::string comment1, comment2;

    if (!stream.nextLine(comment1) || !stream.nextLine(comment2)) return CubeData{};

    int nat_raw = 0, nx_raw = 0, ny_raw = 0, nz_raw = 0;

    vec3 orig, sx, sy, sz;

    auto header = [&stream](int& n, vec3& v) {
        std::string line; std::istringstream iss;

        if (!stream.nextLine(line)) return false;

        iss.str(line); return static_cast<bool>(iss >> n >> v.x >> v.y >> v.z);
    };

    if (!header(nat_raw, orig) || !header(nx_raw, sx) || !header(ny_raw, sy) || !header(nz_raw, sz)) return CubeData{};

    CubeData cube;

    float ux = (nx_raw < 0) ? 1.0f : kBohr2Ang, uy = (ny_raw < 0) ? 1.0f : kBohr2Ang, uz = (nz_raw < 0) ? 1.0f : kBohr2Ang;

    float unit = (nx_raw < 0 && ny_raw < 0 && nz_raw < 0) ? 1.0f : kBohr2Ang;

    cube.nx = std::abs(nx_raw); cube.ny = std::abs(ny_raw); cube.nz = std::abs(nz_raw);

    if (cube.nx < 2 || cube.ny < 2 || cube.nz < 2) return CubeData{};

    cube.origin = orig * unit; cube.step_x = sx * ux; cube.step_y = sy * uy; cube.step_z = sz * uz;

    int natoms = std::abs(nat_raw); bool multi_mo = (nat_raw < 0);

    for (int i = 0; i < natoms; ++i) {
        int z = 0; float chg = 0.0f; vec3 pos;

        if (!stream.nextNum(z) || !stream.nextNum(chg) || !stream.nextNum(pos.x) || !stream.nextNum(pos.y) || !stream.nextNum(pos.z)) {
            return CubeData{};
        }

        if (z > 0) cube.total_electrons += z;

        cube.geometry.addAtom((z >= 1 && z <= 118) ? kPeriodicTable[z - 1].symbol : "X", pos * unit);
    }

    int nfields = 1; std::vector<int> mo_ids;

    if (multi_mo) {
        if (!stream.nextNum(nfields) || nfields <= 0 || nfields > max_numbers) return CubeData{};

        mo_ids.resize(nfields);

        for (int k = 0; k < nfields; ++k) if (!stream.nextNum(mo_ids[k])) return CubeData{};
    }

    if (static_cast<double>(cube.nx) * cube.ny * cube.nz * nfields > max_numbers) return CubeData{};

    size_t npts = static_cast<size_t>(cube.nx) * static_cast<size_t>(cube.ny) * static_cast<size_t>(cube.nz);

    size_t a = comment2.find_first_not_of(" \t\r\n");

    std::string title = (a == std::string::npos) ? "Field 0" : comment2.substr(a, comment2.find_last_not_of(" \t\r\n") - a + 1);

    cube.fields.resize(nfields); int single_mo = -1;

    if (!multi_mo) std::sscanf(title.c_str(), "MO %d", &single_mo);

    if (!multi_mo) {
        std::string description = title;

        std::transform(description.begin(), description.end(), description.begin(), [](unsigned char c) { return std::tolower(c); });

        cube.fields.front().electron_density = description.find("electron density") != std::string::npos;
    }

    for (int k = 0; k < nfields; ++k) {
        cube.fields[k].values.resize(npts);

        cube.fields[k].mo_index = multi_mo ? mo_ids[k] : single_mo;

        cube.fields[k].label    = multi_mo ? ("MO " + std::to_string(mo_ids[k])) : title;
    }

    for (size_t idx = 0; idx < npts; ++idx) {
        for (int k = 0; k < nfields; ++k) if (!stream.nextNum(cube.fields[k].values[idx])) return CubeData{};
    }

    return cube;
}

/// Samples a volumetric field value at integer grid indices clamped to grid bounds.
float CubeData::at(int field_idx, int ix, int iy, int iz) const {
    int cx = std::clamp(ix, 0, nx - 1);
    int cy = std::clamp(iy, 0, ny - 1);
    int cz = std::clamp(iz, 0, nz - 1);

    return fields[field_idx].values[(static_cast<size_t>(cx) * ny + static_cast<size_t>(cy)) * nz + static_cast<size_t>(cz)];
}

/// Computes the world-space Cartesian position in Angstroms for integer voxel grid indices.
vec3 CubeData::gridPos(int ix, int iy, int iz) const {
    return origin + step_x * static_cast<float>(ix) + step_y * static_cast<float>(iy) + step_z * static_cast<float>(iz);
}

/// Returns the 0-based field index matching a 1-based MO identifier, or -1 if absent.
int CubeData::findFieldByMo(int mo_idx) const {
    for (int k = 0; k < static_cast<int>(fields.size()); ++k) {
        if (fields[k].mo_index == mo_idx) return k;
    }

    return -1;
}
