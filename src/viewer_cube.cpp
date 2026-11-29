#include "viewer_cube.hpp"
#include "viewer_ptable.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <type_traits>

static constexpr float  kBohr2Ang = 0.529177210544f;

/// Streams ASCII lines and numeric tokens from a Gaussian cube file through a fixed-size sliding buffer.
struct BufferedCubeStream {
    std::ifstream     file;
    std::vector<char>  buf;

    size_t pos = 0;
    size_t len = 0;

    bool eof = false;

    /// Opens a cube file stream and allocates the fixed-size sliding read buffer.
    BufferedCubeStream(const std::string& filepath) : file(filepath, std::ios::binary), buf(256 * 1024) {}

    /// Checks whether the underlying file stream opened successfully.
    bool isOpen() const { return file.is_open(); }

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

            if (res.ec == std::errc::result_out_of_range && res.ptr > p) {
                out = T(0); ptr_out = res.ptr; return true;
            }

            if (res.ec != std::errc{}) return false;

            out = static_cast<T>(tmp); ptr_out = res.ptr; return true;
        }

        auto res = std::from_chars(p, end, out);

        if (res.ec != std::errc{}) return false;

        ptr_out = res.ptr; return true;
    }

    /// Skips whitespace and parses the next numeric token across buffer boundaries.
    template <typename T>
    bool nextNum(T& out) {
        while (true) {
            while (pos < len && static_cast<unsigned char>(buf[pos]) <= ' ') ++pos;

            if (pos < len) break;

            if (!refill()) return false;
        }

        if (len - pos < 128 && !eof) refill();

        if (pos < len && buf[pos] == '+') ++pos;

        if (pos >= len && !refill()) return false;

        const char* start = buf.data() + pos;
        const char* end   = buf.data() + len;

        const char* after = nullptr;

        if (parseToken(start, end, out, after) && (after < end || eof)) {
            pos = static_cast<size_t>(after - buf.data());

            return true;
        }

        std::string tok;

        while (true) {
            while (pos < len && static_cast<unsigned char>(buf[pos]) > ' ') tok.push_back(buf[pos++]);

            if (pos < len || !refill()) break;
        }

        if (tok.empty()) return false;

        return parseToken(tok.data(), tok.data() + tok.size(), out, after) && after == tok.data() + tok.size();
    }
};

/// Parses a single- or multi-MO Gaussian cube file by streaming, converting Bohr coordinates to Angstroms.
CubeData CubeData::Load(const std::string& filepath) {
    BufferedCubeStream stream(filepath);

    if (!stream.isOpen()) {
        std::cerr << "\nFAILED TO OPEN '" << filepath << "' CUBE FILE" << std::endl;

        return CubeData{};
    }

    std::string comment1, comment2;

    if (!stream.nextLine(comment1) || !stream.nextLine(comment2)) return CubeData{};

    int nat_raw = 0, nx_raw = 0, ny_raw = 0, nz_raw = 0;

    vec3 orig, sx, sy, sz;

    if (!stream.nextNum(nat_raw) || !stream.nextNum(orig.x) || !stream.nextNum(orig.y) || !stream.nextNum(orig.z)) return CubeData{};
    if (!stream.nextNum(nx_raw)  || !stream.nextNum(sx.x)   || !stream.nextNum(sx.y)   || !stream.nextNum(sx.z))   return CubeData{};
    if (!stream.nextNum(ny_raw)  || !stream.nextNum(sy.x)   || !stream.nextNum(sy.y)   || !stream.nextNum(sy.z))   return CubeData{};
    if (!stream.nextNum(nz_raw)  || !stream.nextNum(sz.x)   || !stream.nextNum(sz.y)   || !stream.nextNum(sz.z))   return CubeData{};

    CubeData cube;

    float unit = (nx_raw < 0) ? 1.0f : kBohr2Ang;

    cube.nx = std::abs(nx_raw); cube.ny = std::abs(ny_raw); cube.nz = std::abs(nz_raw);

    if (cube.nx < 2 || cube.ny < 2 || cube.nz < 2) return CubeData{};

    cube.origin = orig * unit; cube.step_x = sx * unit; cube.step_y = sy * unit; cube.step_z = sz * unit;

    int natoms = std::abs(nat_raw); bool multi_mo = (nat_raw < 0);

    cube.atoms.reserve(natoms);

    for (int i = 0; i < natoms; ++i) {
        int z = 0; float chg = 0.0f; vec3 pos;

        if (!stream.nextNum(z) || !stream.nextNum(chg) || !stream.nextNum(pos.x) || !stream.nextNum(pos.y) || !stream.nextNum(pos.z)) {
            return CubeData{};
        }

        const AtomInfo& info = (z >= 1 && z <= 118) ? kPeriodicTable[z - 1] : get_atom_info("");

        cube.atoms.push_back({ pos * unit, info.color, 0.007f * info.radius, info.covalent, info.symbol });
    }

    int nfields = 1; std::vector<int> mo_ids;

    if (multi_mo) {
        if (!stream.nextNum(nfields) || nfields <= 0) return CubeData{};

        mo_ids.resize(nfields);

        for (int k = 0; k < nfields; ++k) if (!stream.nextNum(mo_ids[k])) return CubeData{};
    }

    size_t npts = static_cast<size_t>(cube.nx) * static_cast<size_t>(cube.ny) * static_cast<size_t>(cube.nz);

    size_t a = comment2.find_first_not_of(" \t\r\n");

    std::string title = (a == std::string::npos) ? "Field 0" : comment2.substr(a, comment2.find_last_not_of(" \t\r\n") - a + 1);

    cube.fields.resize(nfields);

    for (int k = 0; k < nfields; ++k) {
        cube.fields[k].values.resize(npts);

        cube.fields[k].label = multi_mo ? ("MO " + std::to_string(mo_ids[k])) : title;
    }

    for (size_t idx = 0; idx < npts; ++idx) {
        for (int k = 0; k < nfields; ++k) if (!stream.nextNum(cube.fields[k].values[idx])) return CubeData{};
    }

    return cube;
}

/// Translates the cube grid origin and nuclear coordinates by a spatial offset in Angstroms.
void CubeData::moveBy(const vec3& offset) {
    origin += offset;

    for (auto& atom : atoms) atom.position += offset;
}

/// Constructs a molecular geometry instance from the nuclear coordinates stored in the cube file.
Geometry CubeData::toGeometry() const {
    Geometry geom;

    geom.setAtoms(atoms); geom.saveInitialPositions();

    return geom;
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
