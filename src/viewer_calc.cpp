/// Builds zinq electronic structure inputs from the calculation panel, runs them as child processes, and streams their output.
#include "viewer_calc.hpp"
#include "viewer_path.hpp"
#include "viewer_ptable.hpp"
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"
#include "viewer_widgets.hpp"

#include <imgui.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <optional>
#include <sstream>

namespace fs = std::filesystem;

/// Exchange-correlation functional preset given either as one combined libxc functional or as an exchange and correlation pair.
struct FunctionalPreset {
    const char* label; const char* xc; const char* exchange; const char* correlation;
};

/// Geometry optimization convergence preset scaling the gradient limits (Eh/Bohr) and step limits (Bohr) together, as in ORCA.
struct ConvergencePreset {
    const char* label; double gradient_max; double gradient_rms; double step_max; double step_rms;
};

/// Method preset of the quick setup pairing a method family with an optional density functional from the functional table.
struct MethodPreset {
    const char* label; const char* note; CalcMethod method; int functional;
};

/// Recommended basis set listed first in the basis selector with a short note on its cost and accuracy.
struct BasisHint {
    const char* name; const char* note;
};

/// One-click repair of a setting combination rejected by the zinq input validation.
struct InputFix {
    const char* label; void (*apply)(CalcSettings&);
};

/// Names of the method families in the order of their enumeration.
static constexpr const char* kMethodLabels[] = { "Hartree-Fock / DFT", "Moller-Plesset (MPn)", "Configuration Interaction", "CASSCF" };

/// JSON keys of the method families in the order of their enumeration.
static constexpr const char* kMethodKeys[] = { "hartree_fock", "moller_plesset", "configuration_interaction", "casscf" };

/// Density functionals offered by the panel, ending with the custom one.
static constexpr FunctionalPreset kFunctionals[] = {
    { "SVWN (LDA)", nullptr,             "lda_x",       "lda_c_vwn"   },
    { "BLYP",       nullptr,             "gga_x_b88",   "gga_c_lyp"   },
    { "PBE",        nullptr,             "gga_x_pbe",   "gga_c_pbe"   },
    { "TPSS",       nullptr,             "mgga_x_tpss", "mgga_c_tpss" },
    { "SCAN",       nullptr,             "mgga_x_scan", "mgga_c_scan" },
    { "B3LYP",      "hyb_gga_xc_b3lyp",  nullptr,       nullptr       },
    { "PBE0",       "hyb_gga_xc_pbeh",   nullptr,       nullptr       },
    { "TPSSh",      "hyb_mgga_xc_tpssh", nullptr,       nullptr       },
    { "Custom",     nullptr,             nullptr,       nullptr       },
};

/// Numbers of angular quadrature points offered by the panel.
static constexpr int kLebedevOrders[] = { 50, 74, 110, 302, 590, 974 };

/// Convergence limits of the geometry optimization from loose to very tight.
static constexpr ConvergencePreset kConvergencePresets[] = {
    { "Loose",      2e-3, 5e-4, 1e-2, 7e-3 },
    { "Normal",     3e-4, 1e-4, 4e-3, 2e-3 },
    { "Tight",      1e-4, 3e-5, 1e-3, 6e-4 },
    { "Very Tight", 3e-5, 8e-6, 2e-4, 1e-4 },
};

/// Index of the convergence preset that equals the defaults of zinq.
static constexpr int kNormalConvergence = 1;

/// Index of the functional given by libxc names.
static constexpr int kCustomFunctional = static_cast<int>(std::size(kFunctionals)) - 1;

/// Name of the input file in a run directory.
static constexpr const char* kInputName = "input.json";

/// Name of the cube file with the exported orbitals.
static constexpr const char* kOrbitalsName = "orbitals.cube";

/// Name of the cube file with the electron density.
static constexpr const char* kDensityName = "density.cube";

/// Name of the file with the optimized geometry.
static constexpr const char* kOptimizedName = "optimized.xyz";

/// Largest orbital index accepted while the number of basis functions is unknown.
static constexpr int kMaxOrbitals = 1000000;

/// Most output lines kept in the log, beyond which the oldest ones are dropped.
static constexpr size_t kMaxLogLines = 200000;

/// Explains why the geometry optimization is not available while the input is edited manually.
static constexpr const char* kManualOptimize = "The optimization uses the form, so turn off 'Edit Manually' or run the edited input.";

/// Method presets of the quick setup.
static constexpr MethodPreset kPresets[] = {
    { "Hartree-Fock", "mean-field reference, fast",          CalcMethod::HartreeFock,   -1 },
    { "B3LYP",        "hybrid DFT, good general choice",     CalcMethod::HartreeFock,    5 },
    { "PBE0",         "hybrid DFT",                          CalcMethod::HartreeFock,    6 },
    { "PBE",          "GGA DFT, fastest functional",         CalcMethod::HartreeFock,    2 },
    { "MP2",          "correlated energy, Hartree-Fock MOs", CalcMethod::MollerPlesset, -1 },
};

/// Basis sets listed first in the basis selector.
static constexpr BasisHint kRecommendedBases[] = {
    { "sto-3g",    "minimal, fastest"     },
    { "3-21g",     "split valence, small" },
    { "6-31gs",    "6-31G*, polarized"    },
    { "def2-svp",  "default, compact"     },
    { "cc-pvdz",   "correlated methods"   },
    { "def2-tzvp", "accurate, slower"     },
};

/// Accumulates a pretty-printed JSON document with the four-space indentation of the zinq example inputs.
class JsonWriter {
public:
    /// Opens a nested object or array, keyed when it is a member of an enclosing object.
    void open(const char* key = nullptr, char bracket = '{') {
        prefix(key); out += bracket; stack.push_back({ true, bracket == '{' ? '}' : ']' });
    }

    /// Closes the innermost object or array, breaking the line only when it holds members.
    void close() {
        Frame frame = stack.back(); stack.pop_back();

        if (!frame.first) {
            out += '\n'; indent();
        }

        out += frame.closer;
    }

    /// Writes an escaped string member.
    void string(const char* key, const std::string& value) {
        prefix(key); out += '"'; out += escape(value); out += '"';
    }

    /// Writes an integer member.
    void integer(const char* key, long long value) {
        prefix(key); out += std::to_string(value);
    }

    /// Writes a floating point member with six significant digits, enough for thresholds and grid parameters.
    void number(const char* key, double value) {
        char buffer[32]; std::snprintf(buffer, sizeof(buffer), "%.6g", value);

        prefix(key); out += buffer;
    }

    /// Writes a boolean member.
    void boolean(const char* key, bool value) {
        prefix(key); out += value ? "true" : "false";
    }

    /// Writes a null member, which disables an optional zinq feature enabled by default.
    void null(const char* key) {
        prefix(key); out += "null";
    }

    /// Writes an empty object member, which selects a tagged union variant with default parameters.
    void empty(const char* key) {
        prefix(key); out += "{}";
    }

    /// Writes an inline array of integers.
    void list(const char* key, const std::vector<int>& values) {
        prefix(key); out += '[';

        for (size_t i = 0; i < values.size(); ++i) out += (i ? ", " : "") + std::to_string(values[i]);

        out += ']';
    }

    /// Writes a preformatted JSON value as the next array element.
    void verbatim(const std::string& value) {
        prefix(nullptr); out += value;
    }

    /// Returns the finished document terminated by a newline.
    std::string str() const { return out + "\n"; }

private:
    /// Tracks whether the open container still awaits its first member and which bracket closes it.
    struct Frame {
        bool first; char closer;
    };

    std::string out; std::vector<Frame> stack;

    /// Separates the next member from the previous one and writes its key.
    void prefix(const char* key) {
        if (!stack.empty()) {
            out += stack.back().first ? "\n" : ",\n"; stack.back().first = false; indent();
        }

        if (key) {
            out += '"'; out += key; out += "\" : ";
        }
    }

    /// Indents the current line by four spaces per nesting level.
    void indent() { out.append(4 * stack.size(), ' '); }

    /// Escapes quotes, backslashes, and control characters of a JSON string.
    static std::string escape(const std::string& value) {
        std::string result;

        for (char ch : value) {
            if (ch == '"' || ch == '\\') {
                result += '\\'; result += ch;
            }

            else if (static_cast<unsigned char>(ch) < 0x20) {
                char buffer[8]; std::snprintf(buffer, sizeof(buffer), "\\u%04x", ch); result += buffer;
            }

            else {
                result += ch;
            }
        }

        return result;
    }
};

/// Grows a std::string backing an ImGui text field whenever the edited text outgrows its capacity.
static int resizeStringCallback(ImGuiInputTextCallbackData* data) {
    if (data->EventFlag == ImGuiInputTextFlags_CallbackResize) {
        auto* text = static_cast<std::string*>(data->UserData);

        text->resize(static_cast<size_t>(data->BufTextLen)); data->Buf = text->data();
    }

    return 0;
}

/// Edits a std::string in a single-line ImGui text field.
bool inputString(const char* label, std::string& text, int flags) {
    flags |= ImGuiInputTextFlags_CallbackResize;

    return ImGui::InputText(label, text.data(), text.capacity() + 1, flags, resizeStringCallback, &text);
}

/// Edits a std::string in a multi-line ImGui text box of the given size.
static bool inputMultiline(const char* label, std::string& text, const ImVec2& size, ImGuiInputTextFlags flags) {
    flags |= ImGuiInputTextFlags_CallbackResize;

    return ImGui::InputTextMultiline(label, text.data(), text.capacity() + 1, size, flags, resizeStringCallback, &text);
}

/// Renders a fitting basis selector whose empty choice falls back to the automatic set shown in the preview.
static void auxBasisCombo(const char* label, std::string& choice, const std::string& automatic, const std::vector<std::string>& names) {
    const std::string preview = choice.empty() ? "Auto (" + automatic + ")" : choice;

    if (!ImGui::BeginCombo(label, preview.c_str(), ImGuiComboFlags_HeightLarge)) return;

    if (ImGui::Selectable("Auto", choice.empty())) choice.clear();

    for (const std::string& name : names) if (ImGui::Selectable(name.c_str(), name == choice)) choice = name;

    ImGui::EndCombo();
}

/// Clamps an integer form field to an inclusive range after it was edited.
static void clampInt(int& value, int lo, int hi) {
    value = std::clamp(value, lo, hi);
}

/// Writes a text to a file in binary mode, returning whether the file was written completely.
static bool writeText(const std::string& path, const std::string& text) {
    std::ofstream file(nativePath(path), std::ios::binary);

    file << text;

    return static_cast<bool>(file);
}

/// Puts an error reported by zinq into a viewer sentence about its consequence, or returns the fallback sentence when zinq reported none.
static std::string zinqError(const char* err, const std::string& consequence, const std::string& fallback) {
    return err[0] ? "The '" + std::string(err) + "' error " + consequence : fallback;
}

/// Returns the default base directory of calculations inside the system temporary folder.
static std::string defaultWorkingDirectory() {
    std::error_code ec; fs::path tmp = fs::temp_directory_path(ec);

    return utf8Path((ec ? fs::path(".") : tmp) / "zinq");
}

/// Formats the local wall-clock time as a sortable run directory name.
static std::string runDirectoryName() {
    std::time_t now = std::time(nullptr); std::tm local{};

#ifdef _WIN32
    localtime_s(&local, &now);
#else
    localtime_r(&now, &local);
#endif

    char buffer[32]; std::strftime(buffer, sizeof(buffer), "run-%Y%m%d-%H%M%S", &local);

    return buffer;
}

/// Returns the total nuclear charge of the displayed geometry, which equals the electron count of the neutral molecule.
static int nuclearCharge(const Geometry& geom) {
    int z = 0;

    for (const Geometry::Atom& atom : geom.getAtoms()) z += get_atom_info(atom.symbol).z;

    return z;
}

/// Returns the displayed geometry when it holds at least one atom.
static const Geometry* currentAtoms(const ViewerState& state) {
    const Geometry* geom = state.trajectory.currentGeometry();

    return geom && !geom->getAtoms().empty() ? geom : nullptr;
}

/// Parses a list of 1-based indices and inclusive ranges such as "1-5, 9", keeping only the end of a range that exceeds the limit.
static bool parseIndexList(const std::string& text, int limit, std::vector<int>& indices, std::string& bad) {
    std::string normalized = text; std::replace(normalized.begin(), normalized.end(), ',', ' ');

    std::istringstream stream(normalized); std::string token;

    while (stream >> token) {
        int lo = 0, hi = 0; char dash = 0; char extra = 0;

        int fields = std::sscanf(token.c_str(), "%d%c%d%c", &lo, &dash, &hi, &extra);

        if (fields == 1) hi = lo;

        if (!(fields == 1 || (fields == 3 && dash == '-')) || lo < 1 || hi < lo) {
            bad = token; return false;
        }

        if (hi > limit) indices.push_back(hi);

        else for (int i = lo; i <= hi; ++i) indices.push_back(i);
    }

    std::sort(indices.begin(), indices.end()); indices.erase(std::unique(indices.begin(), indices.end()), indices.end());

    return true;
}

/// Writes the derivative method selector shared by gradients and geometry optimizers.
static void writeDerivativeKind(JsonWriter& w, const char* key, bool numeric) {
    w.open(key); w.empty(numeric ? "numeric" : "analytic"); w.close();
}

/// Writes the exchange-correlation functional and grid of a Kohn-Sham calculation.
static void writeDft(JsonWriter& w, const CalcSettings& s) {
    const FunctionalPreset& preset = kFunctionals[s.functional];

    w.open("dft");

    if (s.functional == kCustomFunctional) {
        if (!s.custom_xc.empty())          w.string("exchange_correlation", s.custom_xc);
        if (!s.custom_exchange.empty())    w.string("exchange",       s.custom_exchange);
        if (!s.custom_correlation.empty()) w.string("correlation", s.custom_correlation);
    }

    else if (preset.xc) w.string("exchange_correlation", preset.xc);

    else {
        w.string("exchange", preset.exchange); w.string("correlation", preset.correlation);
    }

    if (s.grid_radial != 50 || s.grid_angular != 302) {
        w.open("grid"); w.integer("angular", s.grid_angular); w.integer("radial", s.grid_radial); w.close();
    }

    w.close();
}

/// Formats the displayed atoms as inline system entries with element symbols and Cartesian coordinates in angstrom.
static std::vector<std::string> systemAtoms(const ViewerState& state) {
    const Geometry* geom = currentAtoms(state); const vec3 shift = -state.trajectory.getCenterOffset();

    std::vector<std::string> entries; char buf[160];

    if (geom) for (const Geometry::Atom& atom : geom->getAtoms()) {
        const vec3 p = atom.position + shift; const double x = p.x, y = p.y, z = p.z;

        std::snprintf(buf, sizeof(buf), "{\"element\" : \"%s\", \"coordinates\" : [%.8f, %.8f, %.8f]}", atom.symbol.c_str(), x, y, z);

        entries.push_back(buf);
    }

    return entries;
}

/// Returns the index just past a JSON string starting at a quote, skipping escaped characters, or npos when it is not terminated.
static size_t jsonStringEnd(const std::string& text, size_t i) {
    for (++i; i < text.size(); ++i) {
        if (text[i] == '\\') ++i; else if (text[i] == '"') return i + 1;
    }

    return std::string::npos;
}

/// Returns the index just past a JSON value starting at the given index, or npos when a string, object, or array is not closed.
static size_t jsonValueEnd(const std::string& text, size_t i) {
    if (text[i] == '"') return jsonStringEnd(text, i);

    if (text[i] != '[' && text[i] != '{') return text.find_first_of(",}] \t\r\n", i);

    for (int depth = 0; i < text.size(); ++i) {
        if (text[i] == '"') {
            const size_t close = jsonStringEnd(text, i); if (close == std::string::npos) break; i = close - 1;
        }

        else if (text[i] == '[' || text[i] == '{') ++depth;

        else if ((text[i] == ']' || text[i] == '}') && --depth == 0) return i + 1;
    }

    return std::string::npos;
}

/// Replaces the value of every "system" key of a JSON text with the atom entries, indented one level below the line of the key.
static std::string replaceSystem(const std::string& text, const std::vector<std::string>& atoms) {
    std::string out; size_t copied = 0;

    for (size_t i = text.find('"'); i != std::string::npos; i = text.find('"', i)) {
        const size_t key = i; if ((i = jsonStringEnd(text, i)) == std::string::npos) break;

        const size_t colon = text.find_first_not_of(" \t\r\n", i);

        if (text.compare(key, i - key, "\"system\"") != 0 || colon == std::string::npos || text[colon] != ':') continue;

        const size_t value = text.find_first_not_of(" \t\r\n", colon + 1);

        const size_t end = value == std::string::npos ? value : jsonValueEnd(text, value); if (end == std::string::npos) break;

        const size_t line = text.rfind('\n', key) + 1;

        const std::string pad = text.substr(line, text.find_first_not_of(" \t", line) - line);

        out.append(text, copied, value - copied); out += '[';

        for (size_t k = 0; k < atoms.size(); ++k) out += (k ? ",\n" : "\n") + pad + "    " + atoms[k];

        out += atoms.empty() ? "]" : "\n" + pad + "]"; copied = i = end;
    }

    return out + text.substr(copied);
}

/// Writes the self-consistent field reference block shared by Hartree-Fock, DFT, and every correlated method.
static void writeReference(JsonWriter& w, const CalcSettings& s, const std::vector<std::string>& atoms, const std::string& basis, const std::string& aux) {
    w.open("system", '['); for (const std::string& atom : atoms) w.verbatim(atom); w.close();

    w.string("basis", basis);

    w.integer("charge", s.charge); w.integer("multiplicity", s.multiplicity);

    if (s.generalized       ) w.empty  ("generalized"                                 );
    if (s.guess == 1        ) w.string ("guess",      "core"                          );
    if (s.threshold_exp != 8) w.number ("threshold",  std::pow(10.0, -s.threshold_exp));
    if (s.iterations != 100 ) w.integer("iterations", s.iterations                    );

    if (!s.use_diis) w.null("diis");

    if (s.use_diis && s.diis != 8) w.integer("diis", s.diis);

    if (s.integral_direct) {
        w.open("integral_direct");

        if (s.screening_exp != 12) w.number("screening", std::pow(10.0, -s.screening_exp));

        w.close();
    }

    if (s.density_fitting) w.string("aux_basis", aux);

    if (s.cosx) w.empty("cosx");

    if (s.dft && s.method == CalcMethod::HartreeFock) writeDft(w, s);

    if (s.mulliken) w.boolean("mulliken", true);
    if (s.lowdin)   w.boolean("lowdin",   true);
    if (s.mayer)    w.boolean("mayer",    true);
    if (s.wiberg)   w.boolean("wiberg",   true);

    w.integer("nthreads", s.nthreads);
}

/// Writes the active space dimensions, target spin state, and optional spin penalty of a CAS wavefunction.
static void writeActiveSpace(JsonWriter& w, const CalcSettings& s) {
    w.integer("active_electrons", s.active_electrons); w.integer("active_orbitals", s.active_orbitals);

    w.integer("multiplicity", s.state_multiplicity);

    if (s.use_spin_penalty) w.number("spin_penalty", s.spin_penalty);
}

/// Writes the method specific block of the correlated methods following their Hartree-Fock reference.
static void writeCorrelation(JsonWriter& w, const CalcSettings& s, const std::string& aux) {
    if (s.method == CalcMethod::MollerPlesset) w.integer("order", s.mp_order);

    if (s.method == CalcMethod::ConfigurationInteraction) {
        w.open("space");

        if (s.ci_cas) {
            w.open("cas"); writeActiveSpace(w, s); w.close();
        }

        else {
            std::vector<int> levels;

            for (int level = 1; level <= 4; ++level) if (s.ci_excitations & (1 << (level - 1))) levels.push_back(level);

            w.open("excitations"); w.list("levels", levels);

            if (s.use_spin_penalty) w.number("spin_penalty", s.spin_penalty);

            w.close();
        }

        w.close();
    }

    if (s.method == CalcMethod::Casscf) {
        writeActiveSpace(w, s);

        if (s.casscf_iterations != 100) w.integer("iterations", s.casscf_iterations);
    }

    if (s.method != CalcMethod::MollerPlesset && s.nstate > 1) w.integer("nstate", s.nstate);

    if (s.density_fitting) w.string("aux_basis", aux);

    w.integer("nthreads", s.nthreads);
}

/// Writes the gradient, Hessian, harmonic frequency, and geometry optimization requests of the method block.
static void writeDerivatives(JsonWriter& w, const CalcSettings& s) {
    if (s.gradient) writeDerivativeKind(w, "gradient", s.numeric_derivatives);

    if (s.frequency) {
        const bool energies = s.numeric_derivatives || (s.method == CalcMethod::HartreeFock && s.dft);

        w.open("hessian"); w.empty(energies ? "numeric" : "seminumeric"); w.close();

        w.open("frequency");

        if (std::abs(s.temperature - 298.15f) > 1e-3f) w.number("temperature", s.temperature);
        if (std::abs(s.pressure - 101325.0f)  > 1e-1f) w.number("pressure",       s.pressure);

        w.close();
    }

    if (s.optimize) {
        w.open("optimize"); w.open(s.optimizer == 0 ? "bfgs" : "steepest_descent");

        writeDerivativeKind(w, "gradient", s.numeric_derivatives);

        if (s.opt_iterations != 100)  w.integer("iterations", s.opt_iterations);

        if (s.opt_convergence != kNormalConvergence) {
            const ConvergencePreset& c = kConvergencePresets[s.opt_convergence];

            w.open("convergence");

            w.number("gradient_max", c.gradient_max); w.number("gradient_rms", c.gradient_rms);
            w.number("step_max",     c.step_max);     w.number("step_rms",         c.step_rms);

            w.close();
        }

        w.close(); w.close();
    }
}

/// Writes the optimized geometry and Gaussian cube outputs of the method block.
static void writeOutputs(JsonWriter& w, const CalcSettings& s, const std::vector<int>& indices) {
    if (!s.optimize && !s.export_orbitals && !s.export_density) return;

    w.open("write");

    if (s.optimize) w.string("geometry", kOptimizedName);

    if (s.export_orbitals || s.export_density) {
        w.open("cube");

        if (s.export_density) w.string("density", kDensityName);

        if (s.export_orbitals) {
            w.open("orbitals"); w.string("path", kOrbitalsName);

            if (!indices.empty()) w.list("indices", indices);

            w.close();
        }

        if (std::abs(s.spacing - 0.20f) > 1e-4f) w.number("spacing", s.spacing);
        if (std::abs(s.padding - 5.00f) > 1e-4f) w.number("padding", s.padding);

        w.close();
    }

    w.close();
}

/// Estimates the size of the written cube files from the padded molecular bounding box, grid spacing, and field count.
static double estimateCubeBytes(const Geometry& geom, const CalcSettings& s, size_t nfields) {
    constexpr double kBytesPerValue = 13.7;

    vec3 lo(std::numeric_limits<float>::max()), hi(-std::numeric_limits<float>::max());

    for (const Geometry::Atom& atom : geom.getAtoms()) {
        lo = min(lo, atom.position); hi = max(hi, atom.position);
    }

    vec3 extent = (hi - lo) / kBohr2Ang + vec3(2.0f * s.padding);

    double points = 1.0;

    for (float length : { extent.x, extent.y, extent.z }) points *= std::max(2.0, std::ceil(length / s.spacing) + 1.0);

    return points * kBytesPerValue * static_cast<double>(nfields);
}

/// Formats a byte count with a binary unit prefix.
static std::string formatBytes(double bytes) {
    static constexpr const char* kUnits[] = { "B", "KiB", "MiB", "GiB", "TiB" };

    int unit = 0;

    while (bytes >= 1024.0 && unit < 4) {
        bytes /= 1024.0; ++unit;
    }

    char buffer[32]; std::snprintf(buffer, sizeof(buffer), "%.1f %s", bytes, kUnits[unit]);

    return buffer;
}

/// Picks a highlight color for an output line: red for errors, amber for warnings, and accent for target banners.
static bool lineColor(const std::string& line, ImVec4& color) {
    if (line.find("ERROR") != std::string::npos || line.find("error") != std::string::npos || line.find("FAILED") != std::string::npos) {
        color = kRed; return true;
    }

    if (line.find("WARNING") != std::string::npos || line.find("warning") != std::string::npos) {
        color = kAmber; return true;
    }

    if (line.rfind("RUNNING TARGET", 0) == 0 || line.rfind("TOTAL EXECUTION TIME", 0) == 0 || line.rfind("$ ", 0) == 0) {
        color = kBlue; return true;
    }

    return false;
}

/// Renders one output line with its highlight color.
static void renderLogLine(const std::string& line) {
    ImVec4 color;

    if (lineColor(line, color)) ImGui::TextColored(color, "%s", line.c_str());

    else {
        ImGui::TextUnformatted(line.c_str(), line.c_str() + line.size());
    }
}

/// Returns the index of the quick setup preset matching the method, functional, and perturbation order, or -1 for a custom setup.
static int presetIndex(const CalcSettings& s) {
    for (int i = 0; i < static_cast<int>(std::size(kPresets)); ++i) {
        const MethodPreset& p = kPresets[i];

        const bool dft = s.method == CalcMethod::HartreeFock && s.dft;

        if (s.method != p.method || dft != (p.functional >= 0) || (dft && s.functional != p.functional)) continue;

        if (s.method != CalcMethod::MollerPlesset || s.mp_order == 2) return i;
    }

    return -1;
}

/// Finds the single setting change that resolves the first unsupported combination of the form, as enforced by the zinq validation.
static std::optional<InputFix> findFix(const CalcSettings& s) {
    const bool hf = s.method == CalcMethod::HartreeFock, ks = hf && s.dft;

    const bool cas = s.method == CalcMethod::Casscf || (s.method == CalcMethod::ConfigurationInteraction && s.ci_cas);

    if (cas && (s.multiplicity != 1 || s.generalized)) {
        return InputFix{ "Use a Singlet Reference, Keep the Spin in the Active Space", [](CalcSettings& c) {
            c.state_multiplicity = c.multiplicity; c.multiplicity = 1; c.generalized = false;
        } };
    }

    if (s.multiplicity > 1 && !s.generalized) {
        const char* label = ks ? "Use Open-Shell Hartree-Fock (GHF) Instead of DFT" : "Enable Generalized Spin Orbitals (GHF)";

        return InputFix{ label, [](CalcSettings& c) { c.generalized = true; c.dft = false; } };
    }

    if (ks && s.generalized) return InputFix{ "Disable GHF for DFT", [](CalcSettings& c) { c.generalized = false; } };

    if (s.method == CalcMethod::ConfigurationInteraction && !cas && s.use_spin_penalty && s.generalized) {
        return InputFix{ "Disable the Spin Penalty for GHF", [](CalcSettings& c) { c.use_spin_penalty = false; } };
    }

    if ((s.gradient || s.optimize) && !s.numeric_derivatives && ks) {
        return InputFix{ "Use Numerical Derivatives", [](CalcSettings& c) { c.numeric_derivatives = true; } };
    }

    if (s.integral_direct && (!hf || s.density_fitting)) {
        return InputFix{ "Disable Integral Direct", [](CalcSettings& c) { c.integral_direct = false; } };
    }

    if (!hf && s.export_density) return InputFix{ "Disable the Density Cube", [](CalcSettings& c) { c.export_density = false; } };

    if (s.method == CalcMethod::ConfigurationInteraction && !s.ci_cas && s.ci_excitations == 0) {
        return InputFix{ "Use Singles and Doubles", [](CalcSettings& c) { c.ci_excitations = 0b011; } };
    }

    return std::nullopt;
}

/// Picks a neutral, amber, or red color for a cost measure crossing its warning and critical thresholds.
static ImVec4 costColor(double value, double warning, double critical) {
    if (value >= critical) return kRed;

    return value >= warning ? kAmber : ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled);
}

/// Counts the volumetric fields written to the cube files from the exported orbitals and the optional density.
static size_t cubeFieldCount(const CalcSettings& s, size_t nindices, int64_t nmo) {
    const size_t norb = s.selection == OrbitalSelection::All ? static_cast<size_t>(std::max<int64_t>(nmo, 0)) : nindices;

    return (s.export_orbitals ? norb : 0) + (s.export_density ? 1 : 0);
}

/// Shortens a line to a maximum number of characters, marking the cut with an ellipsis.
static std::string truncated(const std::string& line, size_t width) {
    return line.size() <= width ? line : line.substr(0, width - 3) + "...";
}

/// Stores the label and value of a final or total energy line, skipping excited states so that the ground or averaged energy remains.
static void parseEnergy(const std::string& line, std::string& label, double& energy) {
    if (line.size() < 3 || line.compare(line.size() - 3, 3, " Eh") != 0) return;

    if (line.find("FINAL") == std::string::npos && line.find("TOTAL ENERGY") == std::string::npos) return;

    if (line.rfind("STATE ", 0) == 0 && line.rfind("STATE  0 ", 0) != 0) return;

    const size_t colon = line.rfind(':'), first = line.find_first_not_of(' ');

    if (colon == std::string::npos || first >= colon) return;

    label = line.substr(first, colon - first); energy = std::strtod(line.c_str() + colon + 1, nullptr);
}

/// Formats an energy phrase that ends a notification, or returns an empty string when the output reported no energy.
static std::string energyPhrase(const std::string& label, double energy) {
    char buffer[64]; std::snprintf(buffer, sizeof(buffer), " with an energy of %.3f Eh", energy);

    return label.empty() ? "" : buffer;
}

/// Terminates a still running process and joins the worker thread.
CalculationJob::~CalculationJob() {
    stop(); join();
}

/// Launches zinq on an input file inside a working directory, returning false when a job is already running.
bool CalculationJob::start(const ViewerHost* new_host, const std::string& cwd, const std::string& input) {
    if (running.load() || !new_host || !new_host->run) return false;

    join();

    host = new_host; cwd_path = cwd; input_path = input;

    {
        std::lock_guard<std::mutex> lock(mutex);

        pending.clear(); partial.clear(); has_process = false; stop_requested = false; finished = false; exit_code = 0;
    }

    sink = { this, onStart, onOutput, onEof, onExit };

    running.store(true);

    worker = std::thread([this]() { host->run(host->ctx, cwd_path.c_str(), input_path.c_str(), &sink); });

    return true;
}

/// Requests termination of the running process, deferred until its handle is known when it has not started yet.
void CalculationJob::stop() {
    std::lock_guard<std::mutex> lock(mutex);

    if (has_process && host && host->kill) host->kill(host->ctx, process);

    else if (running.load()) stop_requested = true;
}

/// Appends newly completed output lines and returns true exactly once when the process has exited, storing its exit code.
bool CalculationJob::drain(std::vector<std::string>& lines, int& code) {
    std::lock_guard<std::mutex> lock(mutex);

    for (std::string& line : pending) lines.push_back(std::move(line));

    pending.clear();

    if (!finished) return false;

    finished = false; code = exit_code;

    return true;
}

/// Records the process handle of the started calculation and terminates it at once when a stop was requested before it started.
void CalculationJob::onStart(void* ctx, uint64_t handle) {
    auto* job = static_cast<CalculationJob*>(ctx); std::lock_guard<std::mutex> lock(job->mutex);

    job->process = handle; job->has_process = true;

    if (job->stop_requested && job->host->kill) job->host->kill(job->host->ctx, handle);
}

/// Splits a raw output chunk into complete lines stored for the render thread.
void CalculationJob::onOutput(void* ctx, const char* data, size_t len) {
    auto* job = static_cast<CalculationJob*>(ctx); std::lock_guard<std::mutex> lock(job->mutex);

    for (size_t i = 0; i < len; ++i) {
        if (data[i] == '\r') continue;

        if (data[i] != '\n') {
            job->partial += data[i]; continue;
        }

        job->pending.push_back(std::move(job->partial)); job->partial.clear();
    }
}

/// Forgets the process handle once its output closed, so that a reused identifier is never terminated.
void CalculationJob::onEof(void* ctx) {
    auto* job = static_cast<CalculationJob*>(ctx); std::lock_guard<std::mutex> lock(job->mutex);

    job->has_process = false;
}

/// Flushes the trailing partial line and stores the exit code of the finished process.
void CalculationJob::onExit(void* ctx, int code) {
    auto* job = static_cast<CalculationJob*>(ctx);

    {
        std::lock_guard<std::mutex> lock(job->mutex);

        if (!job->partial.empty()) job->pending.push_back(std::move(job->partial));

        job->partial.clear(); job->has_process = false; job->exit_code = code; job->finished = true;
    }

    job->running.store(false);
}

/// Waits for a previous worker thread to return before the job state is reused.
void CalculationJob::join() {
    if (worker.joinable()) worker.join();
}

/// Initializes the default working directory under the system temporary folder and the thread count from the hardware.
CalculationPanel::CalculationPanel() : cwd(defaultWorkingDirectory()) {
    settings.nthreads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
}

/// Renders the settings window and the output window when they are shown.
void CalculationPanel::render(ViewerState& state) {
    if (show_settings) renderSettings(state);

    if (show_output) renderOutput(state);
}

/// Collects streamed output and, once the calculation exits, reports its status and loads the requested results.
void CalculationPanel::poll(ViewerState& state) {
    int code = 0;

    size_t before = log_lines.size();

    bool done = job.drain(log_lines, code);

    for (size_t i = before; i < log_lines.size(); ++i) parseEnergy(log_lines[i], energy_label, energy);

    if (log_lines.size() != before && auto_scroll) scroll_to_end = true;

    if (log_lines.size() > kMaxLogLines) log_lines.erase(log_lines.begin(), log_lines.begin() + (log_lines.size() - kMaxLogLines));

    if (done) finish(state, code);
}

/// Writes the generated or edited calculation input to a file, returning whether the file was written.
bool CalculationPanel::saveInput(const std::string& path) const {
    return writeText(path, input_text);
}

/// Puts the displayed geometry into the generated or edited input and launches zinq on it in a fresh run directory, notifying any failure.
void CalculationPanel::run(ViewerState& state) {
    if (manual_input) input_text = replaceSystem(input_text, systemAtoms(state));

    refresh(state);

    if (const std::string reason = blocker(state); !reason.empty()) {
        state.gui.notify(reason); return;
    }

    launch(state, input_text, false);
}

/// Optimizes the geometry with the selected method and basis, then moves the atoms to the result as one undo step.
void CalculationPanel::optimize(ViewerState& state) {
    if (manual_input) {
        state.gui.notify(kManualOptimize); return;
    }

    refresh(state); CalcSettings opt = settings; char err[1024] = {};

    if (const std::string reason = blocker(state, true); !reason.empty()) {
        state.gui.notify(reason); return;
    }

    opt.optimize = true; opt.export_orbitals = false; opt.export_density = false;

    opt.numeric_derivatives = opt.numeric_derivatives || (opt.method == CalcMethod::HartreeFock && opt.dft);

    const std::string text = buildInput(opt, state);

    if (!state.host->validate(state.host->ctx, text.c_str(), err, sizeof(err))) {
        state.gui.notify(zinqError(err, "makes the input invalid.", "The geometry optimization input is invalid.")); return;
    }

    launch(state, text, true);
}

/// Writes an input text into a fresh run directory and launches zinq on it, marking geometry optimization runs.
void CalculationPanel::launch(ViewerState& state, const std::string& text, bool optimize) {
    const Geometry* geometry = currentAtoms(state);

    if (!geometry || !prepareRunDirectory(state)) return;

    const fs::path dir = nativePath(run_dir); std::error_code ec;

    for (const char* stale : { kOrbitalsName, kDensityName, kOptimizedName }) fs::remove(dir / stale, ec);

    if (const std::string input = utf8Path(dir / kInputName); !writeText(input, text)) {
        state.last_error = "The input file '" + input + "' could not be written for the calculation."; return;
    }

    log_lines.clear(); log_lines.push_back("$ zinq " + std::string(kInputName) + "    # in " + run_dir); energy_label.clear();

    if (!job.start(state.host, run_dir, kInputName)) {
        state.last_error = "The calculation could not be started in the '" + run_dir + "' directory."; return;
    }

    state.trajectory.setPaused(true); run_frame = state.trajectory.currentFrame();

    run_generation = state.trajectory_generation; run_geometry_revision = geometry->geometryRevision();

    status = JobStatus::Running; start_time = glfwGetTime(); pending_load = settings.auto_load && !optimize; stopping = false;

    optimize_job = optimize;

    run_charge = settings.charge; run_generalized = settings.generalized; scroll_to_end = true;
}

/// Requests termination of the running calculation and marks it as stopped by the user.
void CalculationPanel::stop() {
    if (!job.isRunning()) return;

    stopping = true; job.stop();
}

/// Shows a tooltip of the preceding widget that explains the geometry optimization or why an edited input prevents it.
void CalculationPanel::renderOptimizeHint() const {
    const char* key = shortcutLabel(Action::OptimizeGeometry);

    if (manual_input) hint(kManualOptimize);

    else {
        ImGui::SetItemTooltip("Optimizes the geometry with the method and basis of the setup, which 'Undo' reverts, also with '%s'.", key);
    }
}

/// Renders a compact running indicator with the elapsed time and a stop button for the HUD and menu bars.
void CalculationPanel::renderRunningChip() {
    ImGui::TextColored(kBlue, "Calculating %.0f s", glfwGetTime() - start_time);

    ImGui::SameLine();

    if (ImGui::SmallButton("Stop##RunningChip")) stop();

    ImGui::SetItemTooltip("Stop the running calculation.");
}

/// Refreshes the basis names, basis function count, exported orbital indices, and validated input of the displayed system.
void CalculationPanel::refresh(const ViewerState& state) {
    loadBasisNames(state); refreshSystem(state); refreshIndices(state); refreshInput(state);
}

/// Loads the builtin basis set names from the host, separating auxiliary fitting sets from orbital sets.
void CalculationPanel::loadBasisNames(const ViewerState& state) {
    if (!bases.empty() || !state.host) return;

    for (size_t i = 0; i < state.host->nbasis; ++i) {
        std::string entry = state.host->basis_names[i]; const std::string suffix = entry.size() > 6 ? entry.substr(entry.size() - 6) : "";

        const bool fitting = suffix == "-rifit" || suffix == "-jkfit";

        (fitting ? aux_bases : bases).push_back(std::move(entry));
    }

    std::sort(bases.begin(), bases.end()); std::sort(aux_bases.begin(), aux_bases.end());
}

/// Refreshes the basis function count of the displayed system when its elements, basis, charge, or spin change.
void CalculationPanel::refreshSystem(const ViewerState& state) {
    const Geometry* geom = currentAtoms(state);

    std::string key = basisSpec() + '|' + std::to_string(settings.charge) + '|' + std::to_string(settings.multiplicity) + '|';

    if (geom) for (const Geometry::Atom& atom : geom->getAtoms()) key += atom.symbol + ' ';

    if (key == system_key) return;

    system_key = key; nbf = -1; system_error.clear();

    if (!geom || !state.host || !state.host->count_basis) return;

    std::string atoms = "[";

    for (const std::string& atom : systemAtoms(state)) atoms += (atoms.size() > 1 ? "," : "") + atom;

    atoms += "]"; char err[1024] = {}; const std::string basis = basisSpec();

    const int charge = settings.charge; const uint32_t spin = static_cast<uint32_t>(settings.multiplicity);

    nbf = state.host->count_basis(state.host->ctx, atoms.c_str(), basis.c_str(), charge, spin, err, sizeof(err));

    if (nbf >= 0) return;

    system_error = zinqError(err, "prevents setting up the system.", "The system could not be set up in this basis.");
}

/// Recomputes the 1-based molecular orbital indices to export, left empty for all orbitals, and their error message.
void CalculationPanel::refreshIndices(const ViewerState& state) {
    indices.clear(); orbital_error.clear();

    const Geometry* geom = currentAtoms(state);

    if (!settings.export_orbitals || settings.selection == OrbitalSelection::All || !geom) return;

    const int nmo = nbf > 0 ? static_cast<int>(orbitalCount()) : kMaxOrbitals;

    if (settings.selection == OrbitalSelection::Custom) {
        std::string bad;

        if (!parseIndexList(settings.custom_orbitals, nmo, indices, bad)) {
            orbital_error = "The custom orbital list contains an invalid entry (" + bad + ").";
        }

        else if (indices.empty()) orbital_error = "The custom orbital list is empty.";

        else if (indices.back() > nmo) {
            orbital_error = "The orbital index " + std::to_string(indices.back()) + " exceeds the number of orbitals.";
        }

        return;
    }

    const int homo = homoOrbital(nuclearCharge(*geom) - settings.charge, settings.generalized);

    const int lo = std::max(1, homo - settings.frontier_window);

    const int hi = std::min(nmo, homo + 1 + settings.frontier_window);

    for (int i = lo; i <= hi; ++i) indices.push_back(i);

    if (indices.empty()) orbital_error = "The frontier orbital window around the HOMO " + std::to_string(homo) + " is empty.";
}

/// Regenerates the input from the form unless it is edited manually and revalidates any changed text.
void CalculationPanel::refreshInput(const ViewerState& state) {
    if (!manual_input) {
        std::string text = buildInput(settings, state);

        if (text != input_text) input_text = std::move(text);
    }

    if (input_text == validated_text || !state.host || !state.host->validate) return;

    char err[1024] = {};

    bool valid = state.host->validate(state.host->ctx, input_text.c_str(), err, sizeof(err));

    validation_error = valid ? "" : zinqError(err, "makes the input invalid.", "The calculation input is invalid.");

    validated_text = input_text;
}

/// Builds the zinq JSON input of a form state that shares the basis of the panel settings.
std::string CalculationPanel::buildInput(const CalcSettings& s, const ViewerState& state) const {
    JsonWriter w; const std::vector<std::string> atoms = systemAtoms(state);

    const std::string basis = basisSpec(), aux = "builtin:" + auxBasis(false), corr_aux = "builtin:" + auxBasis(true);

    w.open(); w.open("zinq", '['); w.open(); w.open(kMethodKeys[static_cast<int>(s.method)]);

    if (s.method == CalcMethod::HartreeFock) writeReference(w, s, atoms, basis, aux);

    else {
        w.open("hartree_fock"); writeReference(w, s, atoms, basis, aux); w.close();

        writeCorrelation(w, s, corr_aux);
    }

    writeDerivatives(w, s); writeOutputs(w, s, indices);

    w.close(); w.close(); w.close(); w.close();

    return w.str();
}

/// Returns the basis set specification written to the input, either a builtin name or an absolute custom path.
std::string CalculationPanel::basisSpec() const {
    if (!settings.basis.empty()) return "builtin:" + settings.basis;

    if (settings.custom_basis.empty() || settings.custom_basis.rfind("builtin:", 0) == 0) return settings.custom_basis;

    std::error_code ec; fs::path path = fs::absolute(nativePath(settings.custom_basis), ec);

    return ec ? settings.custom_basis : utf8Path(path);
}

/// Returns the auxiliary basis of the reference (default JK fitting set) or of the correlation terms (default matching -rifit set).
std::string CalculationPanel::auxBasis(bool correlated) const {
    const std::string& chosen = correlated ? settings.corr_aux_basis : settings.aux_basis;

    if (!chosen.empty()) return chosen;

    if (!correlated) return "def2-universal-jkfit";

    const std::string matching = settings.basis + "-rifit";

    return std::find(aux_bases.begin(), aux_bases.end(), matching) != aux_bases.end() ? matching : "def2-svp-rifit";
}

/// Returns the number of molecular orbitals, doubled for generalized spin orbitals, or -1 when the basis is unknown.
int64_t CalculationPanel::orbitalCount() const {
    return nbf > 0 ? (settings.generalized ? 2 * nbf : nbf) : -1;
}

/// Returns the first reason that prevents a calculation or a geometry optimization, which validates its own input, or an empty string.
std::string CalculationPanel::blocker(const ViewerState& state, bool optimize) const {
    if (!state.host) return "Calculations are not available in this viewer.";

    if (job.isRunning()) return "A calculation is already running.";

    if (!currentAtoms(state)) return "Open or build a molecule to set up a calculation.";

    if (!optimize && !validation_error.empty()) return validation_error;

    if (!manual_input && !system_error.empty()) return system_error;

    if (optimize) return "";

    if (!manual_input && !orbital_error.empty()) return orbital_error;

    return validated_text == input_text ? "" : "The calculation input has not been validated yet.";
}

/// Counts the settings that differ from their defaults and are only editable among the advanced options.
int CalculationPanel::advancedChanges() const {
    const CalcSettings d; const CalcSettings& s = settings;

    const bool grid = s.dft && (s.grid_radial != d.grid_radial || s.grid_angular != d.grid_angular);

    const bool population = s.mulliken || s.lowdin || s.mayer || s.wiberg;

    const bool cube_grid = std::abs(s.spacing - d.spacing) > 1e-4f || std::abs(s.padding - d.padding) > 1e-4f;

    const bool scf = s.guess != d.guess || s.threshold_exp != d.threshold_exp || s.iterations != d.iterations;

    const bool diis = s.use_diis != d.use_diis || s.diis != d.diis;

    const bool integrals = s.integral_direct || s.density_fitting != d.density_fitting;

    const bool changes[] = {
        presetIndex(s) < 0, s.generalized, scf, diis, integrals, s.cosx, grid, s.gradient, s.frequency,

        s.optimize, population, !s.export_orbitals, s.selection != d.selection, s.export_density, cube_grid, !s.auto_load, manual_input,
    };

    return static_cast<int>(std::count(std::begin(changes), std::end(changes), true));
}

/// Creates the directory of the next run, unique per launch when requested.
bool CalculationPanel::prepareRunDirectory(ViewerState& state) {
    fs::path dir = nativePath(cwd.empty() ? defaultWorkingDirectory() : cwd); std::error_code ec;

    if (unique_subfolder) {
        const std::string name = runDirectoryName(); fs::path base = dir;

        dir = base / name;

        for (int k = 2; fs::exists(dir, ec); ++k) dir = base / (name + "-" + std::to_string(k));
    }

    fs::create_directories(dir, ec);

    if (ec || !fs::is_directory(dir, ec)) {
        state.last_error = "The working directory '" + utf8Path(dir) + "' could not be created for the calculation."; return false;
    }

    run_dir = utf8Path(fs::absolute(dir, ec));

    return true;
}

/// Handles a finished calculation by updating the status, notifying the user with the final energy, and loading results.
void CalculationPanel::finish(ViewerState& state, int code) {
    end_time = glfwGetTime(); exit_code = code;

    status = code == 0 ? JobStatus::Succeeded : (stopping ? JobStatus::Stopped : JobStatus::Failed);

    if (status != JobStatus::Succeeded) {
        if (status == JobStatus::Stopped) state.gui.notify("The calculation was stopped.");

        else {
            state.gui.notify("The calculation failed, so click 'Show Log' to see its output.");
        }

        show_output = status == JobStatus::Failed || show_output; return;
    }

    const fs::path orbitals = nativePath(run_dir) / kOrbitalsName, optimized = nativePath(run_dir) / kOptimizedName; std::error_code ec;

    const std::string with_energy = energyPhrase(energy_label, energy);

    const Geometry* geometry = currentAtoms(state);

    const bool same_frame = geometry && state.trajectory.currentFrame() == run_frame;

    const bool same_generation = state.trajectory_generation == run_generation;

    const bool same_geometry = same_generation && same_frame && geometry->geometryRevision() == run_geometry_revision;

    if ((optimize_job || pending_load) && !same_geometry) {
        state.gui.notify("The calculation results are available in '" + run_dir + "' for the original geometry.");

        return;
    }

    if (optimize_job) {
        const bool applied = state.applyOptimizedGeometry(utf8Path(optimized));

        const std::string done = "The geometry was optimized" + with_energy + ", which 'Undo' reverts.";

        state.gui.notify(applied ? done : "The optimized geometry does not match the molecule.");

        return;
    }

    if (pending_load && fs::exists(orbitals, ec)) {
        if (!state.loadCube(utf8Path(orbitals), true)) return;

        state.cube_charge = run_charge; state.cube_generalized = run_generalized; state.selectHomoField();

        state.gui.notify("The orbitals were loaded" + with_energy + ".");
    }

    else if (pending_load && fs::exists(optimized, ec)) {
        if (state.loadTrajectory(utf8Path(optimized))) state.gui.notify("The optimized geometry was loaded" + with_energy + ".");
    }

    else {
        state.gui.notify("The calculation finished" + with_energy + ".");
    }
}

/// Renders the quick setup card above the optional advanced sections.
void CalculationPanel::renderSettings(ViewerState& state) {
    if (!advanced) ImGui::SetNextWindowSize(ImVec2(px(440.0f), 0.0f), ImGuiCond_Always);

    else if (resize_window) ImGui::SetNextWindowSize(ImVec2(px(520.0f), px(780.0f)), ImGuiCond_Always);

    resize_window = false;

    if (!ImGui::Begin("Electronic Structure Calculation", &show_settings, advanced ? ImGuiWindowFlags_None : ImGuiWindowFlags_NoResize)) {
        ImGui::End(); return;
    }

    refresh(state); renderQuickSection(state);

    if (advanced) renderAdvanced(state);

    ImGui::End();
}

/// Renders the system summary, method preset, basis, charge, spin, orbital window, run button, and status line.
void CalculationPanel::renderQuickSection(ViewerState& state) {
    const Geometry* geom = currentAtoms(state);

    if (!geom) ImGui::TextDisabled("No Molecule Loaded");

    else {
        ImGui::Text("%zu Atoms, %d Electrons", geom->getAtoms().size(), nuclearCharge(*geom) - settings.charge);

        if (nbf > 0) {
            const ImVec4 color = costColor(static_cast<double>(nbf), 300.0, 1000.0);

            ImGui::SameLine(); ImGui::TextColored(color, "| %lld Basis Functions", static_cast<long long>(nbf));
        }
    }

    renderPresetCombo(); renderBasisCombo();

    if (ImGui::InputInt("Charge", &settings.charge)) clampInt(settings.charge, -200, 200);

    if (ImGui::InputInt("Multiplicity", &settings.multiplicity)) clampInt(settings.multiplicity, 1, 20);

    hint("Spin multiplicity 2S+1; open-shell systems (multiplicity above 1) need generalized spin orbitals.");

    renderOrbitalSummary(state);

    ImGui::Spacing(); renderBlocker(state); renderRunButton(state); ImGui::Spacing();

    if (ImGui::Checkbox("Advanced Options", &advanced) && advanced) resize_window = true;

    hint("Method families, SCF and DFT settings, properties, cube grid, working directory, and the JSON input.");

    if (const int changes = advancedChanges(); !advanced && changes > 0) {
        ImGui::SameLine(); ImGui::TextColored(kAmber, "(+%d Advanced Setting%s Active)", changes, changes == 1 ? "" : "s");
    }
}

/// Renders the method preset selector that combines the method family with a density functional.
void CalculationPanel::renderPresetCombo() {
    const int current = presetIndex(settings);

    if (!ImGui::BeginCombo("Method", current >= 0 ? kPresets[current].label : "Custom (Advanced Options)")) return;

    for (int i = 0; i < static_cast<int>(std::size(kPresets)); ++i) {
        const MethodPreset& p = kPresets[i];

        if (ImGui::Selectable(p.label, i == current)) {
            settings.method = p.method; settings.dft = p.functional >= 0; settings.mp_order = 2;

            if (p.functional >= 0) settings.functional = p.functional;
        }

        ImGui::SameLine(px(110.0f)); ImGui::TextDisabled("%s", p.note);
    }

    ImGui::EndCombo();
}

/// Renders the basis set selector listing recommended sets first, then all builtin sets and a custom file.
void CalculationPanel::renderBasisCombo() {
    const char* preview = settings.basis.empty() ? "Custom File..." : settings.basis.c_str();

    if (ImGui::BeginCombo("Basis Set", preview, ImGuiComboFlags_HeightLarge)) {
        auto listed = [this](const std::string& name) { return std::find(bases.begin(), bases.end(), name) != bases.end(); };

        auto recommended = [](const std::string& name) {
            for (const BasisHint& b : kRecommendedBases) if (name == b.name) return true;

            return false;
        };

        for (const BasisHint& b : kRecommendedBases) if (listed(b.name)) {
            if (ImGui::Selectable(b.name, settings.basis == b.name)) settings.basis = b.name;

            ImGui::SameLine(px(110.0f)); ImGui::TextDisabled("%s", b.note);
        }

        ImGui::Separator();

        for (const std::string& name : bases) if (!recommended(name)) {
            if (ImGui::Selectable(name.c_str(), name == settings.basis)) settings.basis = name;
        }

        if (ImGui::Selectable("Custom File...", settings.basis.empty())) settings.basis.clear();

        ImGui::EndCombo();
    }

    if (settings.basis.empty()) {
        inputString("Basis File", settings.custom_basis);

        hint("Path to a Gaussian 94 basis file or 'builtin:<name>'; relative paths resolve against the viewer's working directory.");
    }
}

/// Renders the frontier orbital window and the estimated cube size, or a summary of an advanced orbital selection.
void CalculationPanel::renderOrbitalSummary(const ViewerState& state) {
    if (!settings.export_orbitals) ImGui::TextDisabled("Orbital export is turned off in the 'Advanced Options'.");

    else if (settings.selection == OrbitalSelection::Frontier) {
        const std::string format = "HOMO-%d ... LUMO+" + std::to_string(settings.frontier_window);

        slider("Orbitals", &settings.frontier_window, 0, 20, format.c_str());

        hint("Number n of orbitals exported below the HOMO and above the LUMO.");

        if (!indices.empty()) ImGui::TextDisabled("MO %d to %d", indices.front(), indices.back());
    }

    else if (settings.selection == OrbitalSelection::All) ImGui::TextDisabled("All orbitals are exported.");

    else {
        ImGui::TextDisabled("The custom orbital list from the 'Advanced Options' is exported.");
    }

    const Geometry* geom = currentAtoms(state); const size_t nfields = cubeFieldCount(settings, indices.size(), orbitalCount());

    if (!geom || nfields == 0) return;

    const double bytes = estimateCubeBytes(*geom, settings, nfields);

    if (settings.export_orbitals && settings.selection == OrbitalSelection::Frontier && !indices.empty()) ImGui::SameLine();

    ImGui::TextColored(costColor(bytes, 256.0 * 1048576.0, 2048.0 * 1048576.0), "| Cube Files ~%s", formatBytes(bytes).c_str());
}

/// Renders the blocking reason with a one-click fix when a single setting resolves it.
void CalculationPanel::renderBlocker(const ViewerState& state) {
    if (job.isRunning()) return;

    const std::string reason = blocker(state);

    if (reason.empty()) {
        ImGui::TextColored(kGreen, "Ready to Run"); return;
    }

    ImGui::PushTextWrapPos(0.0f);

    if (!currentAtoms(state) || validated_text != input_text) ImGui::TextDisabled("%s", reason.c_str());

    else {
        ImGui::TextColored(kRed, "%s", reason.c_str());
    }

    ImGui::PopTextWrapPos();

    const std::optional<InputFix> fix = manual_input ? std::nullopt : findFix(settings);

    if (fix && ImGui::Button(fix->label)) fix->apply(settings);
}

/// Renders the full width run or stop button followed by the status and latest output line.
void CalculationPanel::renderRunButton(ViewerState& state) {
    const ImVec2 size(-1.0f, ImGui::GetFrameHeight() * 1.6f); const bool running = job.isRunning();

    const ImVec4 base = running ? ImVec4(0.70f, 0.30f, 0.25f, 1.0f) : ImVec4(0.22f, 0.48f, 0.80f, 1.0f);

    ImGui::PushStyleColor(ImGuiCol_Button, base);

    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(base.x + 0.08f, base.y + 0.08f, base.z + 0.08f, 1.0f));
    ImGui::PushStyleColor(ImGuiCol_ButtonActive,  ImVec4(base.x - 0.06f, base.y - 0.06f, base.z - 0.06f, 1.0f));

    if (running) {
        if (ImGui::Button("Stop Calculation", size)) stop();
    }

    else {
        const ImVec2 half((ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ItemSpacing.x) * 0.5f, size.y);

        ImGui::BeginDisabled(!canRun(state));

        if (ImGui::Button(settings.export_orbitals ? "Compute Orbitals" : "Run Calculation", half)) run(state);

        ImGui::SetItemTooltip("The shortcut is '%s'.", shortcutLabel(Action::RunCalculation));

        ImGui::EndDisabled(); ImGui::SameLine(); ImGui::BeginDisabled(!canOptimize(state));

        if (ImGui::Button("Optimize Geometry", half)) optimize(state);

        renderOptimizeHint();

        ImGui::EndDisabled();
    }

    ImGui::PopStyleColor(3);

    renderStatus(); ImGui::SameLine();

    if (ImGui::SmallButton(show_output ? "Hide Log" : "Show Log")) show_output = !show_output;

    ImGui::SetItemTooltip("The shortcut is '%s'.", shortcutLabel(Action::CalculationOutput));

    auto last = std::find_if(log_lines.rbegin(), log_lines.rend(), [](const std::string& line) { return !line.empty(); });

    if (running && last != log_lines.rend()) ImGui::TextDisabled("%s", truncated(*last, 64).c_str());

    else if (status == JobStatus::Succeeded && !energy_label.empty()) ImGui::TextDisabled("%s: %.8f Eh", energy_label.c_str(), energy);
}

/// Renders the advanced sections inside a scrolling child region.
void CalculationPanel::renderAdvanced(ViewerState& state) {
    ImGui::Separator();

    if (ImGui::BeginChild("##CalcAdvanced")) {
        renderMethodSection(); renderScfSection();

        if (settings.method == CalcMethod::HartreeFock) renderDftSection();

        else {
            renderCorrelationSection();
        }

        renderPropertiesSection(); renderOrbitalSection(); renderRunSection(state); renderInputSection(state);
    }

    ImGui::EndChild();
}

/// Renders the method family selector, the generalized spin treatment, and the reference and correlation auxiliary basis choices.
void CalculationPanel::renderMethodSection() {
    if (!ImGui::CollapsingHeader("Method", ImGuiTreeNodeFlags_DefaultOpen)) return;

    int method = static_cast<int>(settings.method);

    if (ImGui::Combo("Method Family", &method, kMethodLabels, IM_ARRAYSIZE(kMethodLabels))) {
        settings.method = static_cast<CalcMethod>(method);
    }

    hint("Correlated methods run on top of a Hartree-Fock reference whose settings are shared below.");

    ImGui::Checkbox("Generalized Spin Orbitals (GHF)", &settings.generalized);

    hint("Two-component spin orbitals that may break Sz symmetry; orbital indices then count spin orbitals.");

    if (!settings.density_fitting) return;

    const bool correlated = settings.method != CalcMethod::HartreeFock;

    auxBasisCombo(correlated ? "Reference Auxiliary Basis" : "Auxiliary Basis", settings.aux_basis, auxBasis(false), aux_bases);

    hint("The 'def2-universal-jkfit' set fits the Hartree-Fock Coulomb and exchange matrices unless another set is chosen.");

    if (!correlated) return;

    auxBasisCombo("Correlation Auxiliary Basis", settings.corr_aux_basis, auxBasis(true), aux_bases);

    hint("The '-rifit' set matching the basis fits the occupied-virtual products of the correlated method unless another set is chosen.");
}

/// Renders the self-consistent field convergence, guess, and integral approximation controls.
void CalculationPanel::renderScfSection() {
    if (!ImGui::CollapsingHeader("Self-Consistent Field")) return;

    static constexpr const char* kGuesses[] = { "Superposition of Atomic Densities", "Core Hamiltonian" };

    ImGui::Combo("Initial Guess", &settings.guess, kGuesses, IM_ARRAYSIZE(kGuesses));

    slider("Convergence", &settings.threshold_exp, 4, 12, "1e-%d");

    hint("Threshold on the SCF energy and density change between iterations.");

    if (ImGui::InputInt("Maximum Iterations", &settings.iterations)) clampInt(settings.iterations, 1, 100000);

    ImGui::Checkbox("DIIS", &settings.use_diis);

    hint("Direct inversion in the iterative subspace extrapolation of the Fock matrix.");

    if (settings.use_diis) {
        ImGui::SameLine(); ImGui::SetNextItemWidth(-px(90.0f)); slider("Subspace", &settings.diis, 2, 20);
    }

    if (ImGui::Checkbox("Integral Direct", &settings.integral_direct) && settings.integral_direct) settings.density_fitting = false;

    hint("Recompute screened two-electron integrals every iteration instead of storing the N^4 tensor, turning off 'Density Fitting'.");

    if (settings.integral_direct) {
        ImGui::SameLine(); ImGui::SetNextItemWidth(-px(90.0f)); slider("Screening", &settings.screening_exp, 8, 14, "1e-%d");

        hint("Cauchy-Schwarz screening threshold, which has to stay a few orders of magnitude below the 'Convergence' threshold.");
    }

    if (ImGui::Checkbox("Density Fitting (RI)", &settings.density_fitting) && settings.density_fitting) settings.integral_direct = false;

    hint("Resolution of the identity approximation of the Coulomb integrals with an auxiliary basis.");

    ImGui::Checkbox("Chain-of-Spheres Exchange (COSX)", &settings.cosx);

    hint("Seminumerical exchange on a molecular grid, combined with RI for RIJCOSX.");
}

/// Renders the density functional selection and integration grid controls.
void CalculationPanel::renderDftSection() {
    if (!ImGui::CollapsingHeader("Density Functional Theory")) return;

    ImGui::Checkbox("Kohn-Sham DFT", &settings.dft);

    if (!settings.dft) return;

    if (ImGui::BeginCombo("Functional", kFunctionals[settings.functional].label)) {
        for (int i = 0; i < static_cast<int>(std::size(kFunctionals)); ++i) {
            if (ImGui::Selectable(kFunctionals[i].label, i == settings.functional)) settings.functional = i;
        }

        ImGui::EndCombo();
    }

    if (settings.functional == kCustomFunctional) {
        inputString("Exchange-Correlation",             settings.custom_xc);
        inputString("Exchange##Functional",       settings.custom_exchange);
        inputString("Correlation##Functional", settings.custom_correlation);

        ImGui::TextDisabled("Use libxc names, such as 'hyb_gga_xc_b3lyp' or 'gga_x_pbe' with 'gga_c_pbe'.");
    }

    if (ImGui::InputInt("Radial Points", &settings.grid_radial)) clampInt(settings.grid_radial, 10, 500);

    if (ImGui::BeginCombo("Angular Points", std::to_string(settings.grid_angular).c_str())) {
        for (int order : kLebedevOrders) {
            if (ImGui::Selectable(std::to_string(order).c_str(), order == settings.grid_angular)) settings.grid_angular = order;
        }

        ImGui::EndCombo();
    }

    hint("Number of Lebedev quadrature points on each radial shell.");
}

/// Renders the perturbation order, excitation space, or active space controls of the correlated methods.
void CalculationPanel::renderCorrelationSection() {
    if (!ImGui::CollapsingHeader("Correlation", ImGuiTreeNodeFlags_DefaultOpen)) return;

    if (settings.method == CalcMethod::MollerPlesset) {
        slider("Perturbation Order", &settings.mp_order, 2, 8);

        return;
    }

    bool cas = settings.method == CalcMethod::Casscf;

    if (settings.method == CalcMethod::ConfigurationInteraction) {
        if (ImGui::RadioButton("Excitation Levels", !settings.ci_cas)) settings.ci_cas = false;

        ImGui::SameLine();

        if (ImGui::RadioButton("Active Space (CASCI)", settings.ci_cas)) settings.ci_cas = true;

        cas = settings.ci_cas;
    }

    if (!cas) {
        static constexpr const char* kLevels[] = { "Singles", "Doubles", "Triples", "Quadruples" };

        for (int level = 0; level < 4; ++level) {
            if (level > 0) ImGui::SameLine();

            ImGui::CheckboxFlags(kLevels[level], &settings.ci_excitations, 1 << level);
        }
    }

    else {
        if (ImGui::InputInt("Active Electrons",   &settings.active_electrons))   clampInt(settings.active_electrons,   1, 64);
        if (ImGui::InputInt("Active Orbitals",    &settings.active_orbitals))    clampInt(settings.active_orbitals,    1, 64);
        if (ImGui::InputInt("State Multiplicity", &settings.state_multiplicity)) clampInt(settings.state_multiplicity, 1, 20);
    }

    ImGui::Checkbox("Spin Penalty", &settings.use_spin_penalty);

    hint("Adds a shift times S^2 to the CI Hamiltonian to push states of the wrong spin up in energy, which needs a restricted reference.");

    if (settings.use_spin_penalty) {
        ImGui::SameLine(); ImGui::SetNextItemWidth(-px(90.0f));

        slider("Shift", &settings.spin_penalty, 0.1f, 10.0f, "%.2f");
    }

    if (ImGui::InputInt("Electronic States", &settings.nstate)) clampInt(settings.nstate, 1, 64);

    hint(settings.method == CalcMethod::Casscf ? "Number of equally weighted states in the state-averaged CASSCF." : "Number of CI roots.");

    if (settings.method == CalcMethod::Casscf && ImGui::InputInt("Maximum Macro Iterations", &settings.casscf_iterations)) {
        clampInt(settings.casscf_iterations, 1, 100000);
    }
}

/// Renders the gradient, frequency, geometry optimization, and population analysis requests.
void CalculationPanel::renderPropertiesSection() {
    if (!ImGui::CollapsingHeader("Properties")) return;

    ImGui::Checkbox("Nuclear Gradient", &settings.gradient);

    ImGui::SameLine(); ImGui::Checkbox("Numerical Derivatives", &settings.numeric_derivatives);

    hint("Use central finite differences of energies instead of analytic gradients, also for the Hessian and the geometry optimizer.");

    ImGui::Checkbox("Harmonic Frequencies", &settings.frequency);

    hint("Finite-difference Hessian, normal modes, and RRHO thermochemistry.");

    if (settings.frequency) {
        ImGui::InputFloat("Temperature (K)", &settings.temperature, 0.0f, 0.0f, "%.2f");
        ImGui::InputFloat("Pressure (Pa)",   &settings.pressure,    0.0f, 0.0f, "%.1f");
    }

    ImGui::Checkbox("Geometry Optimization", &settings.optimize);

    if (settings.optimize) {
        static constexpr const char* kOptimizers[] = { "BFGS", "Steepest Descent" };

        ImGui::Combo("Optimizer", &settings.optimizer, kOptimizers, IM_ARRAYSIZE(kOptimizers));

        if (ImGui::InputInt("Maximum Steps", &settings.opt_iterations)) clampInt(settings.opt_iterations, 1, 100000);

        const auto presetLabel = [](void*, int i) { return kConvergencePresets[i].label; };

        ImGui::Combo("Convergence", &settings.opt_convergence, presetLabel, nullptr, IM_ARRAYSIZE(kConvergencePresets));

        hint("Scales the gradient and step limits together. Use 'Tight' or 'Very Tight' before a frequency calculation.");
    }

    ImGui::SeparatorText(settings.method == CalcMethod::HartreeFock ? "Population Analysis" : "Population Analysis (Reference)");

    ImGui::Checkbox("Mulliken", &settings.mulliken); ImGui::SameLine();
    ImGui::Checkbox("Lowdin",   &settings.lowdin  ); ImGui::SameLine();
    ImGui::Checkbox("Mayer",    &settings.mayer   ); ImGui::SameLine();

    ImGui::Checkbox("Wiberg", &settings.wiberg);
}

/// Renders the orbital selection, density export, cube grid, and automatic loading controls.
void CalculationPanel::renderOrbitalSection() {
    if (!ImGui::CollapsingHeader("Orbitals & Output")) return;

    ImGui::Checkbox("Export Orbitals", &settings.export_orbitals);

    hint("Evaluate the selected molecular orbitals on a uniform grid and write them to 'orbitals.cube'.");

    if (settings.export_orbitals) {
        int selection = static_cast<int>(settings.selection);

        ImGui::RadioButton("Frontier", &selection, 0); ImGui::SameLine();
        ImGui::RadioButton("All",      &selection, 1); ImGui::SameLine();

        ImGui::RadioButton("Custom", &selection, 2);

        settings.selection = static_cast<OrbitalSelection>(selection);

        if (settings.selection == OrbitalSelection::Frontier) ImGui::TextDisabled("The 'Orbitals' slider above sets the frontier window.");

        if (settings.selection == OrbitalSelection::All && orbitalCount() > 0) {
            ImGui::TextDisabled("%lld Orbitals", static_cast<long long>(orbitalCount()));
        }

        if (settings.selection == OrbitalSelection::Custom) {
            inputString("Indices", settings.custom_orbitals, ImGuiInputTextFlags_CharsNoBlank);

            hint("Enter 1-based orbital indices and ranges, such as 1-5, 9, 12.");
        }
    }

    ImGui::Checkbox("Export Electron Density", &settings.export_density);

    if (settings.export_orbitals || settings.export_density) {
        slider("Grid Spacing (Bohr)", &settings.spacing, 0.05f, 0.50f, "%.2f");
        slider("Padding (Bohr)",      &settings.padding, 1.00f, 10.0f, "%.1f");
    }

    ImGui::Checkbox("Load Results Automatically", &settings.auto_load);

    hint("After a successful run, open 'orbitals.cube', or 'optimized.xyz' when no orbitals were exported.");
}

/// Renders the working directory, run subfolder, and thread count controls.
void CalculationPanel::renderRunSection(ViewerState& state) {
    if (!ImGui::CollapsingHeader("Execution")) return;

    const ImGuiStyle& style = ImGui::GetStyle();

    const float browse_w = ImGui::CalcTextSize("Browse...").x + 2.0f * style.FramePadding.x;

    ImGui::SetNextItemWidth(-browse_w - style.ItemSpacing.x - ImGui::CalcTextSize("Directory").x - style.ItemInnerSpacing.x);

    inputString("Directory", cwd);

    hint("Working directory of the calculation; the geometry, input, and outputs are written here.");

    ImGui::SameLine();

    if (ImGui::Button("Browse...")) state.gui.openDialog(FileDialogKind::CalcDirectory, state);

    ImGui::Checkbox("New Subfolder per Run", &unique_subfolder);

    ImGui::SameLine(); ImGui::SetNextItemWidth(px(120.0f));

    ImGui::SliderInt("Threads", &settings.nthreads, 1, std::max(1, static_cast<int>(std::thread::hardware_concurrency())));

    if (!run_dir.empty()) copyablePath("Last Run: %s", run_dir.c_str());
}

/// Renders the read-only or editable JSON preview of the calculation input with copy and save buttons.
void CalculationPanel::renderInputSection(ViewerState& state) {
    if (!ImGui::CollapsingHeader("Input (JSON)")) return;

    if (ImGui::Checkbox("Edit Manually", &manual_input) && !manual_input) validated_text.clear();

    hint("Edit the generated input directly; form changes are ignored until manual editing is turned off.");

    ImGui::SameLine();

    if (ImGui::Button("Copy Input")) {
        ImGui::SetClipboardText(input_text.c_str()); state.gui.notify("The calculation input was copied to the clipboard.");
    }

    hint("The input contains the current geometry, which also replaces the 'system' values of an edited input when it runs.");

    ImGui::SameLine();

    if (ImGui::Button("Save Input...")) state.gui.openDialog(FileDialogKind::SaveInput, state);

    ImGuiInputTextFlags flags = manual_input ? ImGuiInputTextFlags_AllowTabInput : ImGuiInputTextFlags_ReadOnly;

    if (state.gui.mono_font) ImGui::PushFont(state.gui.mono_font, 0.0f);

    inputMultiline("##InputJson", input_text, ImVec2(-1.0f, ImGui::GetTextLineHeight() * 18.0f), flags);

    if (state.gui.mono_font) ImGui::PopFont();
}

/// Renders the streamed calculation output with status, filtering, and copy controls.
void CalculationPanel::renderOutput(ViewerState& state) {
    ImGui::SetNextWindowSize(ImVec2(px(720.0f), px(440.0f)), ImGuiCond_FirstUseEver);

    if (!ImGui::Begin("Calculation Output", &show_output)) {
        ImGui::End(); return;
    }

    ImGui::AlignTextToFramePadding(); renderStatus();

    if (job.isRunning()) {
        ImGui::SameLine(); if (ImGui::Button("Stop")) stop();
    }

    ImGui::SameLine();

    if (ImGui::Button("Copy All")) {
        std::string all;

        for (const std::string& line : log_lines) all += line + '\n';

        ImGui::SetClipboardText(all.c_str()); state.gui.notify("The calculation output was copied to the clipboard.");
    }

    ImGui::SameLine(); if (ImGui::Button("Clear")) log_lines.clear();

    ImGui::SameLine(); ImGui::Checkbox("Auto-Scroll", &auto_scroll);

    ImGui::SameLine(); ImGui::SetNextItemWidth(-1.0f);

    ImGui::InputTextWithHint("##LogFilter", "Filter Lines", log_filter, sizeof(log_filter));

    if (!run_dir.empty()) copyablePath("%s", run_dir.c_str());

    if (ImGui::BeginChild("##CalcLog", ImVec2(0.0f, 0.0f), ImGuiChildFlags_Borders, ImGuiWindowFlags_HorizontalScrollbar)) {
        if (state.gui.mono_font) ImGui::PushFont(state.gui.mono_font, 0.0f);

        if (log_filter[0] == '\0') {
            ImGuiListClipper clipper; clipper.Begin(static_cast<int>(log_lines.size()));

            while (clipper.Step()) for (int i = clipper.DisplayStart; i < clipper.DisplayEnd; ++i) renderLogLine(log_lines[i]);
        }

        else {
            for (const std::string& line : log_lines) if (line.find(log_filter) != std::string::npos) renderLogLine(line);
        }

        if (state.gui.mono_font) ImGui::PopFont();

        if (scroll_to_end) ImGui::SetScrollHereY(1.0f);

        scroll_to_end = false;
    }

    ImGui::EndChild();

    ImGui::End();
}

/// Renders the status line of the last calculation with elapsed time and exit code.
void CalculationPanel::renderStatus() {
    const double elapsed = (status == JobStatus::Running ? glfwGetTime() : end_time) - start_time;

    switch (status) {
        case JobStatus::Idle:
            ImGui::TextDisabled("Idle"); break;
        case JobStatus::Running:
            ImGui::TextColored(kBlue, "Running %.0f s", elapsed); break;
        case JobStatus::Succeeded:
            ImGui::TextColored(kGreen, "Finished in %.1f s", elapsed); break;
        case JobStatus::Failed:
            ImGui::TextColored(kRed, "Failed with Code %d after %.1f s", exit_code, elapsed); break;
        case JobStatus::Stopped:
            ImGui::TextColored(kAmber, "Stopped after %.1f s", elapsed); break;
    }
}
