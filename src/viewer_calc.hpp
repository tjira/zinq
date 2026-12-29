/// Declares the electronic structure calculation panel, its zinq input generator, and the streamed calculation output window.
#pragma once

#include "viewer.h"

#include <atomic>
#include <cstdint>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

struct ViewerState;

/// Electronic structure method families offered by the calculation panel, in the order of the method selector.
enum class CalcMethod {
    HartreeFock,
    MollerPlesset,
    ConfigurationInteraction,
    Casscf
};

/// Selects which molecular orbitals are evaluated on the grid and written to the Gaussian cube file.
enum class OrbitalSelection {
    Frontier,
    All,
    Custom
};

/// Lifecycle of the most recent calculation process launched from the viewer.
enum class JobStatus {
    Idle,
    Running,
    Succeeded,
    Failed,
    Stopped
};

/// Form state of the calculation panel mirroring the zinq JSON schema of the self-consistent field and correlated methods.
struct CalcSettings {
    CalcMethod method = CalcMethod::HartreeFock;

    std::string basis = "def2-svp"; std::string aux_basis; std::string corr_aux_basis; std::string custom_basis;

    int charge = 0; int multiplicity = 1; bool generalized = false;

    int guess = 0; int threshold_exp = 8; int iterations = 100; int diis = 8;

    bool use_diis = true; bool integral_direct = false; bool density_fitting = true; bool cosx = false; int screening_exp = 12;

    bool dft = false; int functional = 5; int grid_radial = 50; int grid_angular = 302;

    std::string custom_exchange; std::string custom_correlation; std::string custom_xc;

    int mp_order = 2; bool ci_cas = false; int ci_excitations = 0b011; int nstate = 1;

    int active_electrons = 2; int active_orbitals = 2; int state_multiplicity = 1; int casscf_iterations = 100;

    bool use_spin_penalty = false; float spin_penalty = 2.0f;

    bool gradient = false; bool numeric_derivatives = false;

    bool frequency = false; float temperature = 298.15f; float pressure = 101325.0f;

    bool optimize = false; int optimizer = 0; int opt_iterations = 100; int opt_convergence = 1;

    bool mulliken = false; bool lowdin = false; bool mayer = false; bool wiberg = false;

    bool export_orbitals = true; OrbitalSelection selection = OrbitalSelection::Frontier;

    int frontier_window = 2; std::string custom_orbitals;

    bool export_density = false; float spacing = 0.20f; float padding = 5.0f; bool auto_load = true;

    int nthreads = 1;
};

/// Runs one zinq child process on a worker thread and splits its merged standard output and error into lines.
class CalculationJob {
public:
    /// Constructs an idle job without a worker thread.
    CalculationJob() = default;

    /// Terminates a still running process and joins the worker thread.
    ~CalculationJob();

    /// Launches zinq on an input file inside a working directory, returning false when a job is already running.
    bool start(const ViewerHost* host, const std::string& cwd, const std::string& input);

    /// Requests termination of the running process, deferred until its handle is known when it has not started yet.
    void stop();

    /// Returns whether the child process has been launched and has not yet reported its exit code.
    bool isRunning() const { return running.load(); }

    /// Appends newly completed output lines and returns true exactly once when the process has exited, storing its exit code.
    bool drain(std::vector<std::string>& lines, int& code);

private:
    const ViewerHost* host = nullptr; ViewerJobSink sink{};

    std::thread worker; mutable std::mutex mutex; std::atomic<bool> running{false};

    std::vector<std::string> pending; std::string partial; std::string cwd_path; std::string input_path;

    uint64_t process = 0; bool has_process = false; bool stop_requested = false; bool finished = false; int exit_code = 0;

    /// Records the process handle of the started calculation and terminates it at once when a stop was requested before it started.
    static void onStart(void* ctx, uint64_t process);

    /// Splits a raw output chunk into complete lines stored for the render thread.
    static void onOutput(void* ctx, const char* data, size_t len);

    /// Forgets the process handle once its output closed, so that a reused identifier is never terminated.
    static void onEof(void* ctx);

    /// Flushes the trailing partial line and stores the exit code of the finished process.
    static void onExit(void* ctx, int code);

    /// Waits for a previous worker thread to return before the job state is reused.
    void join();
};

/// Renders the calculation settings and output windows, launches calculations, and loads their resulting orbitals.
class CalculationPanel {
public:
    bool show_settings = false;
    bool show_output   = false;

    /// Initializes the default working directory under the system temporary folder and the thread count from the hardware.
    CalculationPanel();

    /// Renders the settings window and the output window when they are shown.
    void render(ViewerState& state);

    /// Collects streamed output and, once the calculation exits, reports its status and loads the requested results.
    void poll(ViewerState& state);

    /// Writes the generated or edited calculation input to a file, returning whether the file was written.
    bool saveInput(const std::string& path) const;

    /// Sets the base working directory in which calculations are executed.
    void setWorkingDirectory(const std::string& path) { cwd = path; }

    /// Writes the geometry and input into a fresh run directory and launches zinq on them, notifying the reason when it cannot.
    void run(ViewerState& state);

    /// Optimizes the geometry with the selected method and basis, then moves the atoms to the result as one undo step.
    void optimize(ViewerState& state);

    /// Requests termination of the running calculation and marks it as stopped by the user.
    void stop();

    /// Returns whether a calculation is currently running.
    bool isRunning() const { return job.isRunning(); }

    /// Returns whether the current input passed validation and a calculation can be started.
    bool canRun(const ViewerState& state) const { return blocker(state).empty(); }

    /// Returns whether the geometry can be optimized with the settings of the form, which a manually edited input does not follow.
    bool canOptimize(const ViewerState& state) const { return !manual_input && blocker(state, true).empty(); }

    /// Shows a tooltip of the preceding widget that explains the geometry optimization or why an edited input prevents it.
    void renderOptimizeHint() const;

    /// Renders a compact running indicator with the elapsed time and a stop button for the HUD and menu bars.
    void renderRunningChip();

private:
    CalcSettings settings; CalculationJob job;

    std::string cwd; std::string run_dir; bool unique_subfolder = true;

    std::string input_text; std::string validated_text; std::string validation_error; bool manual_input = false;

    std::string system_key; std::string system_error; int64_t nbf = -1;

    std::vector<int> indices; std::string orbital_error;

    std::vector<std::string> bases; std::vector<std::string> aux_bases;

    std::vector<std::string> log_lines; char log_filter[128] = {}; bool auto_scroll = true; bool scroll_to_end = false;

    std::string energy_label; double energy = 0.0;

    JobStatus status = JobStatus::Idle; int exit_code = 0; double start_time = 0.0; double end_time = 0.0;

    bool pending_load = false; bool stopping = false; int run_charge = 0; bool run_generalized = false; int run_frame = 0;

    uint64_t run_generation = 0; uint64_t run_geometry_revision = 0;

    bool advanced = false; bool resize_window = false; bool optimize_job = false;

    /// Refreshes the basis names, basis function count, exported orbital indices, and validated input of the displayed system.
    void refresh(const ViewerState& state);

    /// Loads the builtin basis set names from the host, separating auxiliary fitting sets from orbital sets.
    void loadBasisNames(const ViewerState& state);

    /// Refreshes the basis function count of the displayed system when its elements, basis, charge, or spin change.
    void refreshSystem(const ViewerState& state);

    /// Recomputes the 1-based molecular orbital indices to export, left empty for all orbitals, and their error message.
    void refreshIndices(const ViewerState& state);

    /// Regenerates the input from the form unless it is edited manually and revalidates any changed text.
    void refreshInput(const ViewerState& state);

    /// Builds the zinq JSON input of a form state with the displayed geometry and the basis of the panel settings.
    std::string buildInput(const CalcSettings& s, const ViewerState& state) const;

    /// Returns the basis set specification written to the input, either a builtin name or an absolute custom path.
    std::string basisSpec() const;

    /// Returns the auxiliary basis of the reference (default JK fitting set) or of the correlation terms (default matching -rifit set).
    std::string auxBasis(bool correlated) const;

    /// Returns the number of molecular orbitals, doubled for generalized spin orbitals, or -1 when the basis is unknown.
    int64_t orbitalCount() const;

    /// Returns the first reason that prevents a calculation or a geometry optimization, which validates its own input, or an empty string.
    std::string blocker(const ViewerState& state, bool optimize = false) const;

    /// Counts the settings that differ from their defaults and are only editable among the advanced options.
    int advancedChanges() const;

    /// Writes the geometry and an input text into a fresh run directory and launches zinq, marking geometry optimization runs.
    void launch(ViewerState& state, const std::string& text, bool optimize);

    /// Creates the directory of the next run, unique per launch when requested.
    bool prepareRunDirectory(ViewerState& state);

    /// Handles a finished calculation by updating the status, notifying the user with the final energy, and loading results.
    void finish(ViewerState& state, int code);

    /// Renders the quick setup card above the optional advanced sections.
    void renderSettings(ViewerState& state);

    /// Renders the system summary, method preset, basis, charge, spin, orbital window, run button, and status line.
    void renderQuickSection(ViewerState& state);

    /// Renders the method preset selector that combines the method family with a density functional.
    void renderPresetCombo();

    /// Renders the basis set selector listing recommended sets first, then all builtin sets and a custom file.
    void renderBasisCombo();

    /// Renders the frontier orbital window and the estimated cube size, or a summary of an advanced orbital selection.
    void renderOrbitalSummary(const ViewerState& state);

    /// Renders the blocking reason with a one-click fix when a single setting resolves it.
    void renderBlocker(const ViewerState& state);

    /// Renders the full width run or stop button followed by the status and latest output line.
    void renderRunButton(ViewerState& state);

    /// Renders the advanced sections inside a scrolling child region.
    void renderAdvanced(ViewerState& state);

    /// Renders the method family selector, the generalized spin treatment, and the reference and correlation auxiliary basis choices.
    void renderMethodSection();

    /// Renders the self-consistent field convergence, guess, and integral approximation controls.
    void renderScfSection();

    /// Renders the density functional selection and integration grid controls.
    void renderDftSection();

    /// Renders the perturbation order, excitation space, or active space controls of the correlated methods.
    void renderCorrelationSection();

    /// Renders the gradient, frequency, geometry optimization, and population analysis requests.
    void renderPropertiesSection();

    /// Renders the orbital selection, density export, cube grid, and automatic loading controls.
    void renderOrbitalSection();

    /// Renders the working directory, run subfolder, and thread count controls.
    void renderRunSection(ViewerState& state);

    /// Renders the read-only or editable JSON preview of the calculation input with copy and save buttons.
    void renderInputSection(ViewerState& state);

    /// Renders the streamed calculation output with status, filtering, and copy controls.
    void renderOutput(ViewerState& state);

    /// Renders the status line of the last calculation with elapsed time and exit code.
    void renderStatus();
};

/// Edits a std::string in a single-line ImGui text field with the given ImGui input flags.
bool inputString(const char* label, std::string& text, int flags = 0);
