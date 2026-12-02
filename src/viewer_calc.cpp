/// Builds zinq electronic structure inputs from the calculation panel, runs them as child processes, and streams their output.
#include "viewer_calc.hpp"
#include "viewer_ptable.hpp"
#include "viewer_shortcuts.hpp"
#include "viewer_state.hpp"

#include <imgui.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <sstream>

namespace fs = std::filesystem;

/// Exchange-correlation functional preset given either as one combined libxc functional or as an exchange and correlation pair.
struct FunctionalPreset {
    const char* label; const char* xc; const char* exchange; const char* correlation;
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

static constexpr const char* kMethodLabels[] = { "Hartree-Fock / DFT", "Moller-Plesset (MPn)", "Configuration Interaction", "CASSCF" };
static constexpr const char* kMethodKeys[]   = { "hartree_fock",       "moller_plesset",       "configuration_interaction", "casscf" };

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

static constexpr int kLebedevOrders[] = { 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770, 974, 1202 };

static constexpr int kCustomFunctional = static_cast<int>(std::size(kFunctionals)) - 1;

static constexpr const char* kInputName    =      "input.json";
static constexpr const char* kSystemName   =      "system.xyz";
static constexpr const char* kOrbitalsName =   "orbitals.cube";
static constexpr const char* kDensityName  =    "density.cube";
static constexpr const char* kOptimizedName = "optimized.xyz";

static constexpr size_t kMaxLogLines = 200000;

/// Converts a layout length in unscaled pixels to physical pixels using the monitor DPI scale.
static float px(float length) {
    return length * ImGui::GetStyle().FontScaleDpi;
}

/// Grows a std::string backing an ImGui text field whenever the edited text outgrows its capacity.
static int resizeStringCallback(ImGuiInputTextCallbackData* data) {
    if (data->EventFlag == ImGuiInputTextFlags_CallbackResize) {
        auto* text = static_cast<std::string*>(data->UserData);

        text->resize(static_cast<size_t>(data->BufTextLen)); data->Buf = text->data();
    }

    return 0;
}

/// Edits a std::string in a single-line ImGui text field.
static bool inputString(const char* label, std::string& text, ImGuiInputTextFlags flags = ImGuiInputTextFlags_None) {
    flags |= ImGuiInputTextFlags_CallbackResize;

    return ImGui::InputText(label, text.data(), text.capacity() + 1, flags, resizeStringCallback, &text);
}

/// Edits a std::string in a multi-line ImGui text box of the given size.
static bool inputMultiline(const char* label, std::string& text, const ImVec2& size, ImGuiInputTextFlags flags) {
    flags |= ImGuiInputTextFlags_CallbackResize;

    return ImGui::InputTextMultiline(label, text.data(), text.capacity() + 1, size, flags, resizeStringCallback, &text);
}

/// Shows a hover tooltip with a physical explanation of the preceding widget.
static void hint(const char* text) {
    ImGui::SetItemTooltip("%s", text);
}

/// Clamps an integer form field to an inclusive range after it was edited.
static void clampInt(int& value, int lo, int hi) {
    value = std::clamp(value, lo, hi);
}

/// Returns the default base directory of calculations inside the system temporary folder.
static std::string defaultWorkingDirectory() {
    std::error_code ec; fs::path tmp = fs::temp_directory_path(ec);

    return ((ec ? fs::path(".") : tmp) / "zinq").string();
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

/// Parses a comma or space separated list of 1-based indices and inclusive ranges such as "1-5, 9".
static bool parseIndexList(const std::string& text, std::vector<int>& indices, std::string& bad) {
    std::string normalized = text; std::replace(normalized.begin(), normalized.end(), ',', ' ');

    std::istringstream stream(normalized); std::string token;

    while (stream >> token) {
        int lo = 0, hi = 0; char dash = 0; char extra = 0;

        int fields = std::sscanf(token.c_str(), "%d%c%d%c", &lo, &dash, &hi, &extra);

        if (fields == 1) hi = lo;

        if (!(fields == 1 || (fields == 3 && dash == '-')) || lo < 1 || hi < lo) {
            bad = token; return false;
        }

        for (int i = lo; i <= hi; ++i) indices.push_back(i);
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

/// Writes the self-consistent field reference block shared by Hartree-Fock, DFT, and every correlated method.
static void writeReference(JsonWriter& w, const CalcSettings& s, const std::string& basis, const std::string& aux) {
    w.string("system", kSystemName); w.string("basis", basis);

    w.integer("charge", s.charge); w.integer("multiplicity", s.multiplicity);

    if (s.generalized)          w.boolean("generalized",                          true);
    if (s.guess == 1)           w.string("guess",                               "core");
    if (s.threshold_exp != 8)   w.number("threshold", std::pow(10.0, -s.threshold_exp));
    if (s.iterations != 100)    w.integer("iterations",                   s.iterations);

    if (!s.use_diis) w.null("diis");

    if (s.use_diis && s.diis != 8) w.integer("diis",         s.diis);
    if (s.integral_direct)      w.boolean("integral_direct",   true);
    if (s.density_fitting)      w.string("aux_basis",           aux);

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

            w.list("excitations", levels);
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
        w.open("hessian"); w.empty("numeric"); w.close();

        w.open("frequency");

        if (std::abs(s.temperature - 298.15f) > 1e-3f) w.number("temperature", s.temperature);
        if (std::abs(s.pressure - 101325.0f)  > 1e-1f) w.number("pressure",       s.pressure);

        w.close();
    }

    if (s.optimize) {
        w.open("optimize"); w.open(s.optimizer == 0 ? "bfgs" : "steepest_descent");

        writeDerivativeKind(w, "gradient", s.numeric_derivatives);

        if (s.opt_iterations != 100)  w.integer("iterations",                   s.opt_iterations);
        if (s.opt_threshold_exp != 4) w.number("threshold", std::pow(10.0, -s.opt_threshold_exp));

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
    constexpr float kAngstromToBohr = 1.8897261f; constexpr double kBytesPerValue = 13.7;

    vec3 lo(std::numeric_limits<float>::max()), hi(-std::numeric_limits<float>::max());

    for (const Geometry::Atom& atom : geom.getAtoms()) {
        lo = vec3(std::min(lo.x, atom.position.x), std::min(lo.y, atom.position.y), std::min(lo.z, atom.position.z));
        hi = vec3(std::max(hi.x, atom.position.x), std::max(hi.y, atom.position.y), std::max(hi.z, atom.position.z));
    }

    vec3 extent = (hi - lo) * kAngstromToBohr + vec3(2.0f * s.padding);

    double points = 1.0;

    for (float length : { extent.x, extent.y, extent.z }) points *= std::floor(length / s.spacing) + 1.0;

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
        color = ImVec4(1.00f, 0.42f, 0.42f, 1.0f); return true;
    }

    if (line.find("WARNING") != std::string::npos || line.find("warning") != std::string::npos) {
        color = ImVec4(1.00f, 0.75f, 0.30f, 1.0f); return true;
    }

    if (line.rfind("RUNNING TARGET", 0) == 0 || line.rfind("TOTAL EXECUTION TIME", 0) == 0 || line.rfind("$ ", 0) == 0) {
        color = ImVec4(0.45f, 0.78f, 1.00f, 1.0f); return true;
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

        pending.clear(); partial.clear(); has_process = false; finished = false; exit_code = 0;
    }

    sink = { this, onStart, onOutput, onEof, onExit };

    running.store(true);

    worker = std::thread([this]() { host->run(host->ctx, cwd_path.c_str(), input_path.c_str(), &sink); });

    return true;
}

/// Requests termination of the running process, which then finishes with a negative exit code.
void CalculationJob::stop() {
    std::lock_guard<std::mutex> lock(mutex);

    if (has_process && host && host->kill) host->kill(host->ctx, process);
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

/// Records the process handle of the started calculation so that it can be terminated.
void CalculationJob::onStart(void* ctx, uint64_t handle) {
    auto* job = static_cast<CalculationJob*>(ctx); std::lock_guard<std::mutex> lock(job->mutex);

    job->process = handle; job->has_process = true;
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

    if (log_lines.size() > kMaxLogLines) log_lines.erase(log_lines.begin(), log_lines.begin() + (log_lines.size() - kMaxLogLines));

    if (log_lines.size() != before && auto_scroll) scroll_to_end = true;

    if (done) finish(state, code);
}

/// Writes the generated or edited calculation input to a file, returning whether the file was written.
bool CalculationPanel::saveInput(const std::string& path) const {
    std::ofstream file(path, std::ios::binary);

    file << input_text;

    return static_cast<bool>(file);
}

/// Writes the geometry and input into a fresh run directory and launches zinq on them.
void CalculationPanel::run(ViewerState& state) {
    loadBasisNames(state); refreshSystem(state); refreshInput(state);

    if (!canRun(state) || !prepareRunDirectory(state)) return;

    const fs::path dir(run_dir); std::error_code ec;

    for (const char* stale : { kOrbitalsName, kDensityName, kOptimizedName }) fs::remove(dir / stale, ec);

    if (!currentAtoms(state)->save((dir / kSystemName).string(), -state.trajectory.getCenterOffset())) {
        state.last_error = "COULD NOT WRITE THE GEOMETRY '" + (dir / kSystemName).string() + "' FOR THE CALCULATION"; return;
    }

    if (!saveInput((dir / kInputName).string())) {
        state.last_error = "COULD NOT WRITE THE INPUT '" + (dir / kInputName).string() + "' FOR THE CALCULATION"; return;
    }

    log_lines.clear(); log_lines.push_back("$ zinq " + std::string(kInputName) + "    # in " + run_dir);

    if (!job.start(state.host, run_dir, kInputName)) {
        state.last_error = "COULD NOT START THE CALCULATION IN '" + run_dir + "' DIRECTORY"; return;
    }

    status = JobStatus::Running; start_time = glfwGetTime(); pending_load = settings.auto_load; stopping = false;

    show_output = true; scroll_to_end = true;
}

/// Requests termination of the running calculation and marks it as stopped by the user.
void CalculationPanel::stop() {
    if (!job.isRunning()) return;

    stopping = true; job.stop();
}

/// Returns whether the current input passed validation and a calculation can be started.
bool CalculationPanel::canRun(const ViewerState& state) const {
    bool valid = validation_error.empty() && validated_text == input_text && (manual_input || orbital_error.empty());

    return state.host && !job.isRunning() && currentAtoms(state) && valid;
}

/// Loads the builtin basis set names from the host, separating auxiliary fitting sets from orbital sets.
void CalculationPanel::loadBasisNames(const ViewerState& state) {
    if (!bases.empty() || !state.host || !state.host->basis_name) return;

    const char* name = nullptr; size_t len = 0;

    for (size_t i = 0; state.host->basis_name(state.host->ctx, i, &name, &len); ++i) {
        std::string entry(name, len);

        bool fitting = entry.size() > 6 && entry.compare(entry.size() - 6, 6, "-rifit") == 0;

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

    std::error_code ec; fs::path probe = fs::path(defaultWorkingDirectory()) / "probe.xyz";

    fs::create_directories(probe.parent_path(), ec);

    if (!geom->save(probe.string())) {
        system_error = "COULD NOT WRITE THE PROBE GEOMETRY '" + probe.string() + "' TO DISK"; return;
    }

    char err[1024] = {};

    const std::string probe_path = probe.string(), basis = basisSpec();

    const int charge = settings.charge; const uint32_t spin = static_cast<uint32_t>(settings.multiplicity);

    nbf = state.host->count_basis(state.host->ctx, probe_path.c_str(), basis.c_str(), charge, spin, err, sizeof(err));

    if (nbf < 0) system_error = err[0] ? err : "THE SYSTEM COULD NOT BE INITIALIZED IN THE SELECTED BASIS";
}

/// Regenerates the input from the form unless it is edited manually and revalidates any changed text.
void CalculationPanel::refreshInput(const ViewerState& state) {
    if (!manual_input) {
        std::string text = buildInput(state);

        if (text != input_text) input_text = std::move(text);
    }

    if (input_text == validated_text || !state.host || !state.host->validate) return;

    char err[1024] = {};

    bool valid = state.host->validate(state.host->ctx, input_text.c_str(), err, sizeof(err));

    validation_error = valid ? "" : (err[0] ? err : "THE CALCULATION INPUT IS INVALID");

    validated_text = input_text;
}

/// Builds the zinq JSON input of the current form state.
std::string CalculationPanel::buildInput(const ViewerState& state) {
    const CalcSettings& s = settings; JsonWriter w;

    std::string aux = settings.aux_basis;

    if (aux.empty()) {
        std::string matching = settings.basis + "-rifit";

        aux = std::find(aux_bases.begin(), aux_bases.end(), matching) != aux_bases.end() ? matching : "def2-svp-rifit";
    }

    aux = "builtin:" + aux;

    std::vector<int> indices = s.export_orbitals ? orbitalIndices(state) : std::vector<int>{};

    w.open(); w.open("zinq", '['); w.open(); w.open(kMethodKeys[static_cast<int>(s.method)]);

    if (s.method == CalcMethod::HartreeFock) writeReference(w, s, basisSpec(), aux);

    else {
        w.open("hartree_fock"); writeReference(w, s, basisSpec(), aux); w.close();

        writeCorrelation(w, s, aux);
    }

    writeDerivatives(w, s); writeOutputs(w, s, indices);

    w.close(); w.close(); w.close(); w.close();

    return w.str();
}

/// Returns the 1-based molecular orbital indices to export, or an empty list for all orbitals.
std::vector<int> CalculationPanel::orbitalIndices(const ViewerState& state) {
    orbital_error.clear();

    const Geometry* geom = currentAtoms(state);

    const int64_t nmo = nbf > 0 ? (settings.generalized ? 2 * nbf : nbf) : std::numeric_limits<int>::max();

    std::vector<int> indices;

    if (settings.selection == OrbitalSelection::All || !geom) return indices;

    if (settings.selection == OrbitalSelection::Custom) {
        std::string bad;

        if (!parseIndexList(settings.custom_orbitals, indices, bad)) {
            orbital_error = "INVALID ORBITAL INDEX '" + bad + "' IN THE CUSTOM LIST";
        }

        else if (indices.empty()) orbital_error = "THE CUSTOM ORBITAL LIST IS EMPTY";

        else if (indices.back() > nmo) {
            orbital_error = "ORBITAL INDEX '" + std::to_string(indices.back()) + "' EXCEEDS THE NUMBER OF ORBITALS";
        }

        return indices;
    }

    const int nel = nuclearCharge(*geom) - settings.charge;

    const int homo = settings.generalized ? nel : (nel + 1) / 2;

    const int lo = std::max(1, homo - settings.frontier_window);

    const int hi = static_cast<int>(std::min<int64_t>(nmo, homo + 1 + settings.frontier_window));

    for (int i = lo; i <= hi; ++i) indices.push_back(i);

    if (indices.empty()) orbital_error = "THE FRONTIER ORBITAL WINDOW AROUND HOMO '" + std::to_string(homo) + "' IS EMPTY";

    return indices;
}

/// Returns the basis set specification written to the input, either a builtin name or a custom path.
std::string CalculationPanel::basisSpec() const {
    return settings.basis.empty() ? settings.custom_basis : "builtin:" + settings.basis;
}

/// Creates the directory of the next run, unique per launch when requested.
bool CalculationPanel::prepareRunDirectory(ViewerState& state) {
    fs::path dir = cwd.empty() ? fs::path(defaultWorkingDirectory()) : fs::path(cwd);

    if (unique_subfolder) {
        const std::string name = runDirectoryName(); fs::path base = dir;

        dir = base / name;

        for (int k = 2; fs::exists(dir); ++k) dir = base / (name + "-" + std::to_string(k));
    }

    std::error_code ec; fs::create_directories(dir, ec);

    if (ec || !fs::is_directory(dir)) {
        state.last_error = "COULD NOT CREATE THE WORKING DIRECTORY '" + dir.string() + "' FOR THE CALCULATION"; return false;
    }

    run_dir = fs::absolute(dir, ec).string();

    return true;
}

/// Handles a finished calculation by updating the status, notifying the user, and loading results.
void CalculationPanel::finish(ViewerState& state, int code) {
    end_time = glfwGetTime(); exit_code = code;

    status = code == 0 ? JobStatus::Succeeded : (stopping ? JobStatus::Stopped : JobStatus::Failed);

    if (status != JobStatus::Succeeded) {
        state.gui.notify(status == JobStatus::Stopped ? "Calculation stopped" : "Calculation failed, see the output window");

        show_output = true; return;
    }

    const fs::path orbitals = fs::path(run_dir) / kOrbitalsName, optimized = fs::path(run_dir) / kOptimizedName;

    if (pending_load && fs::exists(orbitals)) {
        if (state.loadCube(orbitals.string(), true)) state.gui.notify("Calculation finished, orbitals loaded");
    }

    else if (pending_load && fs::exists(optimized)) {
        if (state.loadTrajectory(optimized.string())) state.gui.notify("Calculation finished, optimized geometry loaded");
    }

    else {
        state.gui.notify("Calculation finished");
    }
}

/// Renders the full settings window with method, system, and output sections above the run bar.
void CalculationPanel::renderSettings(ViewerState& state) {
    ImGui::SetNextWindowSize(ImVec2(px(500.0f), px(720.0f)), ImGuiCond_FirstUseEver);

    if (!ImGui::Begin("Electronic Structure Calculation", &show_settings)) {
        ImGui::End(); return;
    }

    loadBasisNames(state); refreshSystem(state); refreshInput(state);

    const float footer = 5.0f * ImGui::GetFrameHeightWithSpacing() + ImGui::GetStyle().ItemSpacing.y * 2.0f;

    if (ImGui::BeginChild("##CalcSettings", ImVec2(0.0f, -footer))) {
        renderMethodSection(); renderSystemSection(state); renderScfSection();

        if (settings.method == CalcMethod::HartreeFock) renderDftSection();

        else {
            renderCorrelationSection();
        }

        renderPropertiesSection(); renderOrbitalSection(state); renderInputSection();
    }

    ImGui::EndChild();

    renderRunBar(state);

    ImGui::End();
}

/// Renders the method selector together with the basis set and auxiliary basis choices.
void CalculationPanel::renderMethodSection() {
    if (!ImGui::CollapsingHeader("Method", ImGuiTreeNodeFlags_DefaultOpen)) return;

    int method = static_cast<int>(settings.method);

    if (ImGui::Combo("Method##Kind", &method, kMethodLabels, IM_ARRAYSIZE(kMethodLabels))) settings.method = static_cast<CalcMethod>(method);

    hint("Correlated methods run on top of a Hartree-Fock reference whose settings are shared below.");

    const char* preview = settings.basis.empty() ? "Custom..." : settings.basis.c_str();

    if (ImGui::BeginCombo("Basis Set", preview, ImGuiComboFlags_HeightLarge)) {
        for (const std::string& name : bases) {
            if (ImGui::Selectable(name.c_str(), name == settings.basis)) settings.basis = name;
        }

        if (ImGui::Selectable("Custom...", settings.basis.empty())) settings.basis.clear();

        ImGui::EndCombo();
    }

    if (settings.basis.empty()) {
        inputString("Basis File", settings.custom_basis);

        hint("Absolute path to a Gaussian 94 basis file, or 'builtin:<name>'. Relative paths resolve inside the run directory.");
    }

    if (!settings.density_fitting) return;

    const char* aux_preview = settings.aux_basis.empty() ? "Auto (matching -rifit)" : settings.aux_basis.c_str();

    if (ImGui::BeginCombo("Auxiliary Basis", aux_preview, ImGuiComboFlags_HeightLarge)) {
        if (ImGui::Selectable("Auto (matching -rifit)", settings.aux_basis.empty())) settings.aux_basis.clear();

        for (const std::string& name : aux_bases) {
            if (ImGui::Selectable(name.c_str(), name == settings.aux_basis)) settings.aux_basis = name;
        }

        ImGui::EndCombo();
    }
}

/// Renders the charge, multiplicity, and spin treatment controls with the derived electron count.
void CalculationPanel::renderSystemSection(const ViewerState& state) {
    if (!ImGui::CollapsingHeader("System", ImGuiTreeNodeFlags_DefaultOpen)) return;

    const Geometry* geom = currentAtoms(state);

    if (!geom) ImGui::TextDisabled("No molecule loaded");

    else {
        const int nel = nuclearCharge(*geom) - settings.charge;

        ImGui::Text("%zu atoms, %d electrons", geom->getAtoms().size(), nel);

        if (nbf > 0) {
            ImGui::SameLine(); ImGui::TextDisabled("| %lld basis functions", static_cast<long long>(nbf));
        }
    }

    if (ImGui::InputInt("Charge", &settings.charge)) clampInt(settings.charge, -200, 200);

    if (ImGui::InputInt("Multiplicity", &settings.multiplicity)) clampInt(settings.multiplicity, 1, 20);

    hint("Spin multiplicity 2S+1 of the Hartree-Fock reference determinant.");

    ImGui::Checkbox("Generalized Spin Orbitals (GHF)", &settings.generalized);

    hint("Two-component spin orbitals that may break Sz symmetry; orbital indices then count spin orbitals.");

    if (!system_error.empty()) ImGui::TextColored(ImVec4(1.0f, 0.42f, 0.42f, 1.0f), "%s", system_error.c_str());
}

/// Renders the self-consistent field convergence, guess, and integral approximation controls.
void CalculationPanel::renderScfSection() {
    if (!ImGui::CollapsingHeader("Self-Consistent Field")) return;

    static constexpr const char* kGuesses[] = { "Superposition of Atomic Densities", "Core Hamiltonian" };

    ImGui::Combo("Initial Guess", &settings.guess, kGuesses, IM_ARRAYSIZE(kGuesses));

    ImGui::SliderInt("Convergence", &settings.threshold_exp, 4, 12, "1e-%d");

    hint("Threshold on the SCF energy and density change between iterations.");

    if (ImGui::InputInt("Max Iterations", &settings.iterations)) clampInt(settings.iterations, 1, 100000);

    ImGui::Checkbox("DIIS", &settings.use_diis);

    hint("Direct inversion in the iterative subspace extrapolation of the Fock matrix.");

    if (settings.use_diis) {
        ImGui::SameLine(); ImGui::SetNextItemWidth(-px(90.0f)); ImGui::SliderInt("Subspace", &settings.diis, 2, 20);
    }

    ImGui::Checkbox("Integral Direct", &settings.integral_direct);

    hint("Recompute two-electron integrals every iteration instead of storing the N^4 tensor.");

    ImGui::Checkbox("Density Fitting (RI)", &settings.density_fitting);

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

        ImGui::TextDisabled("libxc names, e.g. hyb_gga_xc_b3lyp or gga_x_pbe + gga_c_pbe");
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
        ImGui::SliderInt("Perturbation Order", &settings.mp_order, 2, 8);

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

        ImGui::Checkbox("Spin Penalty", &settings.use_spin_penalty);

        hint("Adds a shift times S^2 to the CI Hamiltonian to push states of the wrong spin up in energy.");

        if (settings.use_spin_penalty) {
            ImGui::SameLine(); ImGui::SetNextItemWidth(-px(90.0f));

            ImGui::SliderFloat("Shift", &settings.spin_penalty, 0.1f, 10.0f, "%.2f");
        }
    }

    if (ImGui::InputInt("Electronic States", &settings.nstate)) clampInt(settings.nstate, 1, 64);

    hint(settings.method == CalcMethod::Casscf ? "Number of equally weighted states in the state-averaged CASSCF." : "Number of CI roots.");

    if (settings.method == CalcMethod::Casscf && ImGui::InputInt("Max Macro Iterations", &settings.casscf_iterations)) {
        clampInt(settings.casscf_iterations, 1, 100000);
    }
}

/// Renders the gradient, frequency, geometry optimization, and population analysis requests.
void CalculationPanel::renderPropertiesSection() {
    if (!ImGui::CollapsingHeader("Properties")) return;

    ImGui::Checkbox("Nuclear Gradient", &settings.gradient);

    ImGui::SameLine(); ImGui::Checkbox("Numerical Derivatives", &settings.numeric_derivatives);

    hint("Use central finite differences instead of analytic gradients, also inside the geometry optimizer.");

    ImGui::Checkbox("Harmonic Frequencies", &settings.frequency);

    hint("Numerical Hessian, normal modes, and RRHO thermochemistry.");

    if (settings.frequency) {
        ImGui::InputFloat("Temperature (K)", &settings.temperature, 0.0f, 0.0f, "%.2f");
        ImGui::InputFloat("Pressure (Pa)",   &settings.pressure,    0.0f, 0.0f, "%.1f");
    }

    ImGui::Checkbox("Geometry Optimization", &settings.optimize);

    if (settings.optimize) {
        static constexpr const char* kOptimizers[] = { "BFGS", "Steepest Descent" };

        ImGui::Combo("Optimizer", &settings.optimizer, kOptimizers, IM_ARRAYSIZE(kOptimizers));

        if (ImGui::InputInt("Max Steps", &settings.opt_iterations)) clampInt(settings.opt_iterations, 1, 100000);

        ImGui::SliderInt("Gradient Threshold", &settings.opt_threshold_exp, 2, 8, "1e-%d");
    }

    ImGui::SeparatorText(settings.method == CalcMethod::HartreeFock ? "Population Analysis" : "Population Analysis (Reference)");

    ImGui::Checkbox("Mulliken", &settings.mulliken); ImGui::SameLine();
    ImGui::Checkbox("Lowdin",   &settings.lowdin  ); ImGui::SameLine();
    ImGui::Checkbox("Mayer",    &settings.mayer   ); ImGui::SameLine();

    ImGui::Checkbox("Wiberg", &settings.wiberg);
}

/// Renders the orbital export, cube grid, and automatic loading controls.
void CalculationPanel::renderOrbitalSection(const ViewerState& state) {
    if (!ImGui::CollapsingHeader("Orbitals & Output", ImGuiTreeNodeFlags_DefaultOpen)) return;

    ImGui::Checkbox("Export Orbitals", &settings.export_orbitals);

    hint("Evaluate the selected molecular orbitals on a uniform grid and write them to orbitals.cube.");

    if (settings.export_orbitals) {
        int selection = static_cast<int>(settings.selection);

        ImGui::RadioButton("Frontier", &selection, 0); ImGui::SameLine();
        ImGui::RadioButton("All",      &selection, 1); ImGui::SameLine();

        ImGui::RadioButton("Custom", &selection, 2);

        settings.selection = static_cast<OrbitalSelection>(selection);

        std::vector<int> indices = orbitalIndices(state);

        if (settings.selection == OrbitalSelection::Frontier) {
            ImGui::SliderInt("HOMO-n ... LUMO+n", &settings.frontier_window, 0, 20, "n = %d");

            if (!indices.empty()) ImGui::TextDisabled("Orbitals %d to %d", indices.front(), indices.back());
        }

        if (settings.selection == OrbitalSelection::Custom) {
            inputString("Indices", settings.custom_orbitals, ImGuiInputTextFlags_CharsNoBlank);

            hint("1-based orbital indices and ranges, e.g. 1-5, 9, 12");
        }

        if (!orbital_error.empty()) ImGui::TextColored(ImVec4(1.0f, 0.42f, 0.42f, 1.0f), "%s", orbital_error.c_str());
    }

    ImGui::Checkbox("Export Electron Density", &settings.export_density);

    if (settings.export_orbitals || settings.export_density) {
        ImGui::SliderFloat("Grid Spacing (bohr)", &settings.spacing, 0.05f, 0.50f, "%.2f");
        ImGui::SliderFloat("Padding (bohr)",      &settings.padding, 1.00f, 10.0f, "%.1f");

        const Geometry* geom = currentAtoms(state);

        const bool all = settings.selection == OrbitalSelection::All;

        size_t norb = all ? static_cast<size_t>(std::max<int64_t>(nbf, 0)) : orbitalIndices(state).size();

        size_t nfields = (settings.export_orbitals ? norb : 0) + (settings.export_density ? 1 : 0);

        if (geom && nfields > 0) {
            ImGui::TextDisabled("Estimated cube size: %s", formatBytes(estimateCubeBytes(*geom, settings, nfields)).c_str());
        }
    }

    ImGui::Checkbox("Load Results Automatically", &settings.auto_load);

    hint("After a successful run, open orbitals.cube, or optimized.xyz when no orbitals were exported.");
}

/// Renders the read-only or editable JSON preview of the calculation input.
void CalculationPanel::renderInputSection() {
    if (!ImGui::CollapsingHeader("Input (JSON)")) return;

    if (ImGui::Checkbox("Edit Manually", &manual_input) && !manual_input) validated_text.clear();

    hint("Edit the generated input directly; form changes are ignored until manual editing is turned off.");

    ImGuiInputTextFlags flags = manual_input ? ImGuiInputTextFlags_AllowTabInput : ImGuiInputTextFlags_ReadOnly;

    inputMultiline("##InputJson", input_text, ImVec2(-1.0f, ImGui::GetTextLineHeight() * 18.0f), flags);
}

/// Renders the working directory, validation status, and run, stop, copy, and save buttons.
void CalculationPanel::renderRunBar(ViewerState& state) {
    ImGui::Separator();

    const float browse_w = ImGui::CalcTextSize("Browse...").x + 2.0f * ImGui::GetStyle().FramePadding.x;

    const ImGuiStyle& style = ImGui::GetStyle();

    ImGui::SetNextItemWidth(-browse_w - style.ItemSpacing.x - ImGui::CalcTextSize("Directory").x - style.ItemInnerSpacing.x);

    inputString("Directory", cwd);

    hint("Working directory of the calculation; the geometry, input, and outputs are written here.");

    ImGui::SameLine();

    if (ImGui::Button("Browse...")) state.gui.openDialog(FileDialogKind::CalcDirectory, state);

    ImGui::Checkbox("New Subfolder per Run", &unique_subfolder);

    ImGui::SameLine(); ImGui::SetNextItemWidth(px(120.0f));

    int max_threads = std::max(1, static_cast<int>(std::thread::hardware_concurrency()));

    ImGui::SliderInt("Threads", &settings.nthreads, 1, max_threads);

    const ImVec4 red(1.0f, 0.42f, 0.42f, 1.0f);

    if (!state.host) ImGui::TextColored(red, "CALCULATIONS ARE NOT AVAILABLE IN THIS VIEWER");

    else if (!currentAtoms(state)) ImGui::TextDisabled("Open or build a molecule to set up a calculation");

    else if (!validation_error.empty()) ImGui::TextColored(red, "%s", validation_error.c_str());
    else if (!system_error.empty())     ImGui::TextColored(red, "%s",     system_error.c_str());

    else if (!orbital_error.empty() && !manual_input) ImGui::TextColored(red, "%s", orbital_error.c_str());

    else {
        ImGui::TextColored(ImVec4(0.45f, 0.85f, 0.55f, 1.0f), "Input is valid");
    }

    if (job.isRunning()) {
        if (ImGui::Button("Stop")) stop();
    }

    else {
        ImGui::BeginDisabled(!canRun(state));

        if (ImGui::Button("Run")) run(state);

        ImGui::EndDisabled();

        ImGui::SetItemTooltip("Shortcut: %s", shortcutLabel(Action::RunCalculation));
    }

    ImGui::SameLine();

    if (ImGui::Button("Copy Input")) {
        ImGui::SetClipboardText(input_text.c_str()); state.gui.notify("Calculation input copied to clipboard");
    }

    hint("The input references system.xyz, which is written next to input.json when the calculation runs.");

    ImGui::SameLine();

    if (ImGui::Button("Save Input...")) state.gui.openDialog(FileDialogKind::SaveInput, state);

    ImGui::SameLine();

    if (ImGui::Button("Output")) show_output = true;

    ImGui::SameLine(); renderStatus();
}

/// Renders the streamed calculation output with status, filtering, and copy controls.
void CalculationPanel::renderOutput(ViewerState& state) {
    ImGui::SetNextWindowSize(ImVec2(px(720.0f), px(440.0f)), ImGuiCond_FirstUseEver);

    if (!ImGui::Begin("Calculation Output", &show_output)) {
        ImGui::End(); return;
    }

    renderStatus();

    if (job.isRunning()) {
        ImGui::SameLine(); if (ImGui::SmallButton("Stop")) stop();
    }

    ImGui::SameLine();

    if (ImGui::SmallButton("Copy All")) {
        std::string all;

        for (const std::string& line : log_lines) all += line + '\n';

        ImGui::SetClipboardText(all.c_str()); state.gui.notify("Calculation output copied to clipboard");
    }

    ImGui::SameLine(); if (ImGui::SmallButton("Clear")) log_lines.clear();

    ImGui::SameLine(); ImGui::Checkbox("Auto-Scroll", &auto_scroll);

    ImGui::SameLine(); ImGui::SetNextItemWidth(-1.0f);

    ImGui::InputTextWithHint("##LogFilter", "Filter lines", log_filter, sizeof(log_filter));

    if (!run_dir.empty()) {
        ImGui::TextDisabled("%s", run_dir.c_str());

        ImGui::SameLine();

        if (ImGui::SmallButton("Copy Path")) ImGui::SetClipboardText(run_dir.c_str());
    }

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
            ImGui::TextColored(ImVec4(0.45f, 0.78f, 1.00f, 1.0f), "Running %.0f s", elapsed); break;
        case JobStatus::Succeeded:
            ImGui::TextColored(ImVec4(0.45f, 0.85f, 0.55f, 1.0f), "Finished in %.1f s", elapsed); break;
        case JobStatus::Failed:
            ImGui::TextColored(ImVec4(1.00f, 0.42f, 0.42f, 1.0f), "Failed with code %d after %.1f s", exit_code, elapsed); break;
        case JobStatus::Stopped:
            ImGui::TextColored(ImVec4(1.00f, 0.75f, 0.30f, 1.0f), "Stopped after %.1f s", elapsed); break;
    }
}
