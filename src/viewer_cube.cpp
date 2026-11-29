#include "viewer_cube.hpp"
#include "viewer_ptable.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <type_traits>

static constexpr float kBohr2Ang = 0.529177210544f;

/// Reads a whole text line from an in-memory character buffer, advancing the cursor.
static bool nextLine(const char*& p, const char* end, std::string& out) {
    if (p >= end) return false;

    const char* nl = static_cast<const char*>(std::memchr(p, '\n', static_cast<size_t>(end - p)));

    out.assign(p, nl ? nl : end);

    p = nl ? (nl + 1) : end;

    return true;
}

/// Skips whitespace and parses one numeric token from an in-memory buffer using std::from_chars.
template <typename T>
static bool nextNum(const char*& p, const char* end, T& out) {
    while (p < end && static_cast<unsigned char>(*p) <= ' ') ++p;

    if (p < end && *p == '+') ++p;

    if constexpr (std::is_floating_point_v<T>) {
        double tmp = 0.0;

        auto res = std::from_chars(p, end, tmp);

        if (res.ec == std::errc::result_out_of_range && res.ptr > p) {
            out = T(0); p = res.ptr; return true;
        }

        if (res.ec != std::errc{}) return false;

        out = static_cast<T>(tmp); p = res.ptr; return true;
    }

    auto res = std::from_chars(p, end, out);

    if (res.ec != std::errc{}) return false;

    p = res.ptr;

    return true;
}

/// Parses a single- or multi-MO Gaussian cube file from disk, converting Bohr coordinates to Angstroms.
CubeData CubeData::Load(const std::string& filepath) {
    CubeData cube;

    std::ifstream file(filepath, std::ios::binary | std::ios::ate);

    std::streamsize file_sz = file ? static_cast<std::streamsize>(file.tellg()) : -1;

    if (file_sz <= 0) {
        std::cerr << "\nFAILED TO OPEN '" << filepath << "' CUBE FILE" << std::endl;

        return cube;
    }

    std::string buf(static_cast<size_t>(file_sz), '\0');

    file.seekg(0); file.read(buf.data(), static_cast<std::streamsize>(buf.size()));

    const char* p = buf.data(); const char* end = p + buf.size();

    std::string comment1, comment2;

    if (!nextLine(p, end, comment1) || !nextLine(p, end, comment2)) return cube;

    int nat_raw = 0, nx_raw = 0, ny_raw = 0, nz_raw = 0;

    vec3 orig, sx, sy, sz;

    if (!nextNum(p, end, nat_raw) || !nextNum(p, end, orig.x) || !nextNum(p, end, orig.y) || !nextNum(p, end, orig.z)) return cube;
    if (!nextNum(p, end, nx_raw)  || !nextNum(p, end, sx.x)   || !nextNum(p, end, sx.y)   || !nextNum(p, end, sx.z))   return cube;
    if (!nextNum(p, end, ny_raw)  || !nextNum(p, end, sy.x)   || !nextNum(p, end, sy.y)   || !nextNum(p, end, sy.z))   return cube;
    if (!nextNum(p, end, nz_raw)  || !nextNum(p, end, sz.x)   || !nextNum(p, end, sz.y)   || !nextNum(p, end, sz.z))   return cube;

    float unit = (nx_raw < 0) ? 1.0f : kBohr2Ang;

    cube.nx = std::abs(nx_raw); cube.ny = std::abs(ny_raw); cube.nz = std::abs(nz_raw);

    if (cube.nx < 2 || cube.ny < 2 || cube.nz < 2) return CubeData{};

    cube.origin = orig * unit; cube.step_x = sx * unit; cube.step_y = sy * unit; cube.step_z = sz * unit;

    int natoms = std::abs(nat_raw); bool multi_mo = (nat_raw < 0);

    cube.atoms.reserve(natoms);

    for (int i = 0; i < natoms; ++i) {
        int z = 0; float chg = 0.0f; vec3 pos;

        if (!nextNum(p, end, z) || !nextNum(p, end, chg) || !nextNum(p, end, pos.x) || !nextNum(p, end, pos.y) || !nextNum(p, end, pos.z)) {
            return CubeData{};
        }

        const AtomInfo& info = get_atom_info(std::to_string(z));

        cube.atoms.push_back({ pos * unit, info.color, 0.007f * info.radius, info.covalent, info.symbol });
    }

    int nfields = 1; std::vector<int> mo_ids;

    if (multi_mo) {
        if (!nextNum(p, end, nfields) || nfields <= 0) return CubeData{};

        mo_ids.resize(nfields);

        for (int k = 0; k < nfields; ++k) if (!nextNum(p, end, mo_ids[k])) return CubeData{};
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
        for (int k = 0; k < nfields; ++k) if (!nextNum(p, end, cube.fields[k].values[idx])) return CubeData{};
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
