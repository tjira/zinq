#include <libint2.hpp>

#include <libint2/chemistry/sto3g_atomic_density.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cctype>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>

#ifdef _OPENMP
#include <omp.h>
#else
inline int omp_get_thread_num() { return 0; }
#endif

using libint2::Atom; using libint2::BasisSet; using libint2::BraKet; using libint2::Engine; using libint2::Operator; using libint2::Shell; using libint2::ShellPair;

/// Largest atomic number with a tabulated STO-3G atomic occupation vector for the SAD guess.
static constexpr int kSoadMaxZ = 53;

struct SystemData {
    std::vector<Atom> atoms; BasisSet obs; std::vector<double> schwarz; std::vector<ShellPair> pairs;
};


/// Reports the in-flight C++ exception and aborts so that no exception ever unwinds through the calling Zig frames.
[[noreturn]] static void abort_on_exception(const char *name) noexcept {
    try { throw; } catch (const std::exception &err) {
        std::fprintf(stderr, "\nLIBINT ROUTINE '%s' FAILED WITH '%s' EXCEPTION\n", name, err.what());
    }

    catch (...) {
        std::fprintf(stderr, "\nLIBINT ROUTINE '%s' FAILED WITH AN UNKNOWN EXCEPTION\n", name);
    }

    std::abort();
}

/// Discards basis set lines up to and including the next "****" element terminator, tolerating surrounding whitespace and CR.
static void skip_basis_block(std::istream& is) {
    std::string line;

    while (std::getline(is, line)) {
        size_t a = line.find_first_not_of(" \t\r"), b = line.find_last_not_of(" \t\r");

        if (a != std::string::npos && line.compare(a, b - a + 1, "****") == 0) return;
    }
}

/// Discards one Gaussian 94 ECP element block by skipping its lmax + 1 potential channels so consecutive ECP blocks are all read.
static void skip_ecp_block(std::istream& is) {
    size_t lmax = 0, ncore = 0; std::string line;

    if (!(is >> lmax >> ncore)) { skip_basis_block(is); return; }

    std::getline(is, line);

    for (size_t l = 0; l <= lmax; ++l) {
        if (!std::getline(is, line)) return;

        size_t nterms = 0;

        if (!(is >> nterms)) return;

        std::getline(is, line);

        for (size_t k = 0; k < nterms; ++k) if (!std::getline(is, line)) return;
    }
}

/// Checks whether a Gaussian 94 element header tag such as "RB-ECP" opens an effective core potential block.
static bool is_ecp_tag(const std::string& tag) {
    std::string upper(tag);

    for (char& c : upper) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));

    return upper.find("-ECP") != std::string::npos;
}

/// Maps a single-letter Gaussian 94 shell label (S P D F G H I J K M ...) to its angular momentum, skipping the SP alias L.
static int g94_angular_momentum(const std::string& tag) {
    static constexpr const char* kLabels = "SPDFGHIJKMNOQRTUVWXYZ";

    const char* hit = tag.size() == 1 ? std::strchr(kLabels, std::toupper(static_cast<unsigned char>(tag[0]))) : nullptr;

    if (!hit || *hit == '\0') throw std::runtime_error("UNKNOWN '" + tag + "' SHELL LABEL IN GAUSSIAN 94 BASIS SET");

    return static_cast<int>(hit - kLabels);
}

/// Parses a Gaussian 94 basis stream into Libint shells, recording the atomic numbers of elements that carry an ECP block.
static std::vector<std::vector<Shell>> read_g94_basis_stream(std::istream& is, std::vector<size_t>* ecp_z) {
    std::vector<std::vector<Shell>> ref_shells; std::string line, tag; size_t Z = 0;

    while (is >> tag) {
        if (tag[0] == '!') {
            std::getline(is, line); continue;
        }

        if (tag == "****") { Z = 0; continue; }

        if (Z == 0) {
            const std::string sym = is_ecp_tag(tag) ? tag.substr(0, tag.find('-')) : tag;

            for (const auto& e : libint2::chemistry::get_element_info()) {
                if (strcaseequal(e.symbol, sym)) { Z = e.Z; break; }
            }

            if (is_ecp_tag(tag)) {
                if (ecp_z && Z != 0) ecp_z->push_back(Z);

                skip_ecp_block(is); Z = 0; continue;
            }

            std::getline(is, line);

            if (Z == 0) skip_basis_block(is);

            continue;
        }

        if (tag.size() > 2) {
            if (is_ecp_tag(tag)) {
                if (ecp_z) ecp_z->push_back(Z);

                skip_ecp_block(is);
            }

            else skip_basis_block(is);

            Z = 0;

            continue;
        }

        size_t nprim = 0;

        if (!(is >> nprim) || nprim == 0) throw std::runtime_error("INVALID PRIMITIVE COUNT IN GAUSSIAN 94 BASIS SET");

        std::getline(is, line);

        libint2::fortran_dfloats_to_efloats(line); double scale = 1;

        if (!(std::istringstream(line) >> scale) || scale <= 0) scale = 1;

        bool is_sp = (tag == "SP" || tag == "sp" || tag == "L" || tag == "l");

        int l = is_sp ? 0 : g94_angular_momentum(tag);

        libint2::svector<double> exps, c1, c2;

        for (size_t p = 0; p < nprim; ++p) {
            while (true) {
                if (!std::getline(is, line)) throw std::runtime_error("UNEXPECTED END OF FILE IN GAUSSIAN 94 BASIS SET");

                const size_t pos = line.find_first_not_of(" \t\r");

                if (pos != std::string::npos && line[pos] != '!') break;
            }

            libint2::fortran_dfloats_to_efloats(line); std::istringstream iss(line);

            double e = 0, ca = 0, cb = 0;

            if (!(iss >> e >> ca) || (is_sp && !(iss >> cb))) {
                throw std::runtime_error("MALFORMED PRIMITIVE LINE IN GAUSSIAN 94 BASIS SET");
            }

            if (!std::isfinite(e) || e <= 0 || !std::isfinite(ca) || (is_sp && !std::isfinite(cb))) {
                throw std::runtime_error("INVALID EXPONENT OR COEFFICIENT IN GAUSSIAN 94 BASIS SET");
            }

            exps.push_back(e * scale * scale); c1.push_back(ca);

            if (is_sp) c2.push_back(cb);
        }

        if (Z >= ref_shells.size()) ref_shells.resize(Z + 1);

        bool pure = l > 1;

        ref_shells[Z].push_back(Shell{is_sp ? exps : std::move(exps), {{l, pure, std::move(c1)}}, {{0, 0, 0}}});

        if (is_sp) {
            ref_shells[Z].push_back(Shell{std::move(exps), {{1, false, std::move(c2)}}, {{0, 0, 0}}});
        }
    }

    return ref_shells;
}

/// Loads basis set shells from an inline string or file path, throwing when an atom requires an unsupported ECP.
static std::vector<std::vector<Shell>> load_basis(const char *basis_str, const std::vector<Atom>& atoms) {
    if (!basis_str) return {};

    std::vector<size_t> ecp_z; std::vector<std::vector<Shell>> shells;

    if (std::strchr(basis_str, '\n')) {
        std::istringstream iss(basis_str); shells = read_g94_basis_stream(iss, &ecp_z);
    }

    else {
        std::ifstream file(basis_str);

        if (!file.is_open()) throw std::runtime_error(std::string("CANNOT OPEN BASIS SET FILE '") + basis_str + "'");

        shells = read_g94_basis_stream(file, &ecp_z);
    }

    for (const auto& atom : atoms) if (std::find(ecp_z.begin(), ecp_z.end(), static_cast<size_t>(atom.atomic_number)) != ecp_z.end()) {
        std::string z = std::to_string(atom.atomic_number);

        throw std::runtime_error("ATOMIC NUMBER " + z + " REQUIRES AN EFFECTIVE CORE POTENTIAL WHICH IS NOT SUPPORTED");
    }

    return shells;
}

/// Initializes Libint once and builds the system data with the orbital basis centered on the given atoms.
static SystemData* make_system(std::vector<Atom> atoms, const char *basis) {
    if (!libint2::initialized()) libint2::initialize();

    BasisSet obs(atoms, load_basis(basis, atoms));

    return new SystemData{std::move(atoms), std::move(obs)};
}

extern "C" {
    /// Initializes the Libint molecular integral environment, atomic coordinates, and basis set.
    SystemData* libint_init(const char *system, const char *basis, double bohr_to_angstrom) {
        try {
            std::ifstream file(system);

            if (!file.is_open()) return nullptr;

            return make_system(libint2::read_dotxyz(file, bohr_to_angstrom), basis);
        }

        catch (const std::exception &err) {
            std::fprintf(stderr, "\nLIBINT INITIALIZATION FAILED WITH '%s' EXCEPTION\n", err.what()); return nullptr;
        }

        catch (...) {
            return nullptr;
        }
    }

    /// Initializes the Libint environment and basis set from inline atomic numbers and Cartesian coordinates in angstrom.
    SystemData* libint_init_atoms(const int *numbers, const double *coors, size_t nat, const char *basis, double bohr_to_angstrom) {
        try {
            std::vector<Atom> atoms(nat); const double a2b = 1 / bohr_to_angstrom;

            for (size_t i = 0; i < nat; ++i) {
                atoms[i] = Atom{numbers[i], coors[3 * i] * a2b, coors[3 * i + 1] * a2b, coors[3 * i + 2] * a2b};
            }

            return make_system(std::move(atoms), basis);
        }

        catch (const std::exception &err) {
            std::fprintf(stderr, "\nLIBINT INITIALIZATION FAILED WITH '%s' EXCEPTION\n", err.what()); return nullptr;
        }

        catch (...) {
            return nullptr;
        }
    }

    /// Releases Libint molecular system resources and frees allocated memory.
    void libint_deinit(SystemData *sys) {
        if (!sys) return; delete sys;
    }

    /// Creates a deep copy of the molecular system and orbital basis structures.
    SystemData* libint_clone(SystemData *sys) {
        if (!sys) return nullptr;

        try { return new SystemData(*sys); } catch (...) { return nullptr; }
    }

    /// Returns the number of atoms in the molecular system.
    size_t libint_nat(SystemData *sys) {
        if (!sys) return 0; return sys->atoms.size();
    }

    /// Returns the total number of contracted basis functions in the primary basis.
    size_t libint_nbf(SystemData *sys) {
        if (!sys) return 0; return sys->obs.nbf();
    }

    /// Constructs the initial Superposition of Atomic Densities (SAD) guess density matrix.
    void libint_soad_density(double *D, SystemData *sys) try {
        if (!sys) return;

        size_t nao = sys->obs.nbf();

        std::fill(D, D + nao * nao, 0);

        size_t ao_offset = 0;

        for (const auto &atom : sys->atoms) {
            const auto Z = atom.atomic_number;

            if (Z <= 0 || Z > kSoadMaxZ) continue;

            const auto &occvec = libint2::sto3g_ao_occupation_vector(Z);

            if (ao_offset + occvec.size() > nao) throw std::runtime_error("SAD GUESS REQUIRES A MINIMAL OR LARGER BASIS");

            for (const auto &occ : occvec) {
                D[ao_offset * nao + ao_offset] = occ; ++ao_offset;
            }
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Returns true when every atom of the system has a tabulated STO-3G atomic occupation for the SAD guess.
    bool libint_soad_supported(SystemData *sys) {
        if (!sys) return false;

        for (const auto &atom : sys->atoms) if (atom.atomic_number <= 0 || atom.atomic_number > kSoadMaxZ) return false;

        return true;
    }

    /// Returns the atomic number of the first atom without functions in the auxiliary basis, or in the primary one if it is null, or 0.
    int libint_missing_element(SystemData *sys, const char *aux_basis) {
        if (!sys) return 0;

        try {
            const BasisSet basis = aux_basis ? BasisSet(sys->atoms, load_basis(aux_basis, sys->atoms)) : sys->obs;

            const auto at2sh = basis.atom2shell(sys->atoms);

            for (size_t i = 0; i < sys->atoms.size(); ++i) if (at2sh[i].empty()) return sys->atoms[i].atomic_number;
        } catch (...) { abort_on_exception(__func__); }

        return 0;
    }

    /// Returns the number of contracted basis functions in the auxiliary basis set.
    size_t libint_aux_nbf(SystemData *sys, const char *aux_basis) {
        if (!sys) return 0;

        try { return BasisSet(sys->atoms, load_basis(aux_basis, sys->atoms)).nbf(); } catch (...) { return 0; }
    }

    /// Retrieves atomic numbers for all atoms in the molecular system.
    void libint_atoms(int *atoms, SystemData *sys) {
        if (!sys) return;

        for (size_t i = 0; i < sys->atoms.size(); ++i) {
            atoms[i] = sys->atoms[i].atomic_number;
        }
    }

    /// Retrieves Cartesian coordinates in Bohr for all atoms in the molecular system.
    void libint_coors(double *coords, SystemData *sys) {
        if (!sys) return;

        for (size_t i = 0; i < sys->atoms.size(); i++) {
            coords[3 * i + 0] = sys->atoms[i].x;
            coords[3 * i + 1] = sys->atoms[i].y;
            coords[3 * i + 2] = sys->atoms[i].z;
        }
    }

    /// Maps each basis function index to its parent atom index in the molecular system.
    void libint_bf2at(int *map, SystemData *sys) try {
        if (!sys) return;

        auto sh2bf = sys->obs.shell2bf(); auto sh2at = sys->obs.shell2atom(sys->atoms);

        for (size_t i = 0; i < sys->obs.size(); i++) for (size_t j = 0; j < sys->obs.at(i).size(); j++) {
            map[sh2bf.at(i) + j] = sh2at.at(i);
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Updates nuclear Cartesian coordinates and recalculates basis shell center origins.
    void libint_update_coords(SystemData *sys, const double *coords) try {
        if (!sys) return;

        auto sh2at = sys->obs.shell2atom(sys->atoms);

        for (size_t i = 0; i < sys->atoms.size(); i++) {
            sys->atoms[i].x = coords[3 * i + 0];
            sys->atoms[i].y = coords[3 * i + 1];
            sys->atoms[i].z = coords[3 * i + 2];
        }

        for (size_t i = 0; i < sys->obs.size(); i++) {
            const_cast<double&>(sys->obs[i].O[0]) = sys->atoms[sh2at[i]].x;
            const_cast<double&>(sys->obs[i].O[1]) = sys->atoms[sh2at[i]].y;
            const_cast<double&>(sys->obs[i].O[2]) = sys->atoms[sh2at[i]].z;
        }

        sys->schwarz.clear(); sys->pairs.clear();
    } catch (...) { abort_on_exception(__func__); }
}

using DensityList = std::vector<const double *>; using MatrixList = std::vector<std::vector<double>>; using Shells4 = std::array<size_t, 4>;

/// Maps every shell of a basis set to the index of the atom it is centered on.
static std::vector<size_t> shell_atoms(const BasisSet &bs, const std::vector<Atom> &atoms) {
    auto map = bs.shell2atom(atoms); std::vector<size_t> out(map.size());

    for (size_t i = 0; i < map.size(); ++i) {
        if (map[i] < 0) throw std::runtime_error("SHELL CENTER DOES NOT MATCH ANY ATOM");

        out[i] = static_cast<size_t>(map[i]);
    }

    return out;
}

/// Returns the number of worker threads to use, collapsing to one when OpenMP is unavailable.
static size_t thread_count(size_t nthreads) {
    #ifdef _OPENMP
    return std::max<size_t>(1, nthreads);
    #else
    (void)nthreads; return 1;
    #endif
}

/// Evaluates the ket shells for one bra shell and supplies surviving integral elements with their basis indices.
template <typename Body>
static void for_pair_row(const BasisSet &a, const BasisSet &b, bool symmetric, size_t s1, const size_t *sa, const size_t *sb, Engine &eng, Body &&body) {
    for (size_t s2 = symmetric ? s1 : 0; s2 < b.size(); s2++) {
        eng.compute(a[s1], b[s2]);

        const auto &res = eng.results();

        if (res[0] == nullptr) continue;

        size_t idx = 0;

        for (size_t f1 = 0; f1 < a[s1].size(); f1++) for (size_t f2 = 0; f2 < b[s2].size(); f2++, idx++) {
            body(res, s1, s2, sa[s1] + f1, sb[s2] + f2, idx);
        }
    }
}

/// Evaluates all significant shell pairs of two basis sets in parallel, passing per-thread results and offsets to the body.
template <typename Body>
static void for_each_pair(const BasisSet &a, const BasisSet &b, bool symmetric, Engine &engine, size_t nthreads, Body &&body) {
    nthreads = thread_count(nthreads); std::vector<Engine> engines(nthreads, engine);

    auto sa = a.shell2bf(), sb = b.shell2bf();

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (size_t s1 = 0; s1 < a.size(); s1++) {
        for_pair_row(a, b, symmetric, s1, sa.data(), sb.data(), engines.at(omp_get_thread_num()), body);
    }
}

/// Evaluates the unique shell quartets (s1 s2|s3 s4) with s1<=s2, s3<=s4, and (s1,s2)<=(s3,s4) at a per-quartet precision, 0 skipping.
template <typename Precision, typename Body>
static void for_each_quartet(const BasisSet &obs, Engine &engine, size_t nthreads, const ShellPair *pairs, Precision &&precision, Body &&body) {
    nthreads = thread_count(nthreads); std::vector<Engine> engines(nthreads, engine);

    auto sh2bf = obs.shell2bf();

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
    #endif
    for (size_t s1 = 0; s1 < obs.size(); s1++) for (size_t s2 = s1; s2 < obs.size(); s2++) for (size_t s3 = s1; s3 < obs.size(); s3++) {
        for (size_t s4 = (s1 == s3 ? s2 : s3); s4 < obs.size(); s4++) {
            const double eps = precision(s1, s2, s3, s4); if (eps <= 0) continue;

            int id = omp_get_thread_num(); auto &eng = engines.at(id); eng.set_precision(eps);

            const size_t ns = obs.size();

            if (!pairs) eng.compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

            else {
                const ShellPair *bra = &pairs[s1 * ns + s2], *ket = &pairs[s3 * ns + s4];

                eng.compute2<Operator::coulomb, BraKet::xx_xx, 0>(obs[s1], obs[s2], obs[s3], obs[s4], bra, ket);
            }

            const auto &res = eng.results();

            if (res.at(0) == nullptr) continue;

            Shells4 s{ s1, s2, s3, s4 }; size_t idx = 0;

            for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                    body(id, res, s, Shells4{ sh2bf[s1] + f1, sh2bf[s2] + f2, sh2bf[s3] + f3, sh2bf[s4] + f4 }, idx);
                }
            }
        }
    }
}

/// Evaluates all unique shell quartets (s1 s2|s3 s4) with s1<=s2, s3<=s4, and (s1,s2)<=(s3,s4) in parallel over functions.
template <typename Body>
static void for_each_quartet(const BasisSet &obs, Engine &engine, size_t nthreads, Body &&body) {
    const double eps = engine.precision();

    for_each_quartet(obs, engine, nthreads, nullptr, [eps](size_t, size_t, size_t, size_t) { return eps; }, body);
}

/// Returns the Cauchy-Schwarz bounds sqrt(max|(ab|ab)|) of all shell pairs and caches their primitive pair data, once per geometry.
static const std::vector<double> &schwarz_bounds(SystemData *sys) {
    const BasisSet &obs = sys->obs; size_t ns = obs.size();

    if (sys->schwarz.size() == ns * ns) return sys->schwarz;

    sys->pairs.assign(ns * ns, ShellPair());

    const double ln_prec = std::log(std::numeric_limits<double>::epsilon() / 1e10);

    for (size_t a = 0; a < ns; a++) for (size_t b = a; b < ns; b++) sys->pairs[a * ns + b].init(obs[a], obs[b], ln_prec);

    Engine engine(Operator::coulomb, obs.max_nprim(), obs.max_l(), 0, 0); sys->schwarz.assign(ns * ns, 0);

    for (size_t a = 0; a < ns; a++) for (size_t b = a; b < ns; b++) {
        engine.compute(obs[a], obs[b], obs[a], obs[b]); const double *res = engine.results()[0]; double q = 0;

        for (size_t i = 0, n = obs[a].size() * obs[b].size(); res && i < n * n; i++) q = std::max(q, std::abs(res[i]));

        sys->schwarz[a * ns + b] = sys->schwarz[b * ns + a] = std::sqrt(q);
    }

    return sys->schwarz;
}

/// Returns the largest absolute element of any of the densities within each shell-pair block or its transpose.
static std::vector<double> density_bounds(const BasisSet &obs, const std::vector<const double *> &P) {
    size_t ns = obs.size(), nbf = obs.nbf(); auto s2b = obs.shell2bf(); std::vector<double> D(ns * ns, 0);

    for (size_t a = 0; a < ns; a++) for (size_t b = 0; b < ns; b++) for (const double *p : P) {
        for (size_t f1 = 0; f1 < obs[a].size(); f1++) for (size_t f2 = 0; f2 < obs[b].size(); f2++) {
            D[a * ns + b] = std::max(D[a * ns + b], std::abs(p[(s2b[a] + f1) * nbf + s2b[b] + f2]));
        }
    }

    for (size_t a = 0; a < ns; a++) for (size_t b = 0; b < a; b++) D[a * ns + b] = D[b * ns + a] = std::max(D[a * ns + b], D[b * ns + a]);

    return D;
}

/// Visits the distinct function-index images (pq|rs) of a canonical quartet under the 8-fold permutational symmetry.
template <typename Body>
static void for_each_image(const Shells4 &b, Body &&body) {
    body(b[0], b[1], b[2], b[3]);

    if (b[2] != b[3]) body(b[0], b[1], b[3], b[2]);
    if (b[0] != b[1]) body(b[1], b[0], b[2], b[3]);

    if (b[0] != b[1] && b[2] != b[3]) body(b[1], b[0], b[3], b[2]);

    if ((b[0] == b[2] && b[1] == b[3]) || (b[0] == b[3] && b[1] == b[2])) return;

    body(b[2], b[3], b[0], b[1]);

    if (b[2] != b[3]) body(b[3], b[2], b[0], b[1]);
    if (b[0] != b[1]) body(b[2], b[3], b[1], b[0]);

    if (b[0] != b[1] && b[2] != b[3]) body(b[3], b[2], b[1], b[0]);
}

/// Sums the nuclear derivative components of all centers belonging to one atom from an engine result set.
static double center_derivative(const Engine::target_ptr_vec &res, const size_t *atoms, size_t ncenter, size_t atom, size_t d, size_t idx) {
    double val = 0;

    for (size_t k = 0; k < ncenter; k++) if (atoms[k] == atom) val += res.at(3 * k + d)[idx];

    return val;
}

/// Accumulates Coulomb and exchange matrices of several densities from screened quartets, weighting by degeneracy when all are symmetric.
static void fock_kernel(const double *P_coul, const DensityList &P_exch, double exch_factor, double screening, bool symmetric, std::vector<double> &J, MatrixList &K, SystemData *sys, size_t nthreads) {
    const BasisSet &obs = sys->obs; size_t nbf = obs.nbf(), nn = nbf * nbf, nb = P_exch.size(); nthreads = thread_count(nthreads);

    Engine engine(Operator::coulomb, obs.max_nprim(), obs.max_l(), 0, 1e-14);

    std::vector<double> J_t(nthreads * nn, 0), K_t(nthreads * nb * nn, 0);

    std::vector<const double *> densities = P_exch; densities.push_back(P_coul);

    const std::vector<double> &Q = schwarz_bounds(sys), D = density_bounds(obs, densities); size_t ns = obs.size();

    const double nprim4 = std::pow(static_cast<double>(obs.max_nprim()), 4);

    auto precision = [&](size_t a, size_t b, size_t c, size_t d) {
        if (screening <= 0.0) return 1e-15;

        double dmax = std::max({ D[a * ns + b], D[c * ns + d], D[a * ns + c], D[a * ns + d], D[b * ns + c], D[b * ns + d] });

        return Q[a * ns + b] * Q[c * ns + d] * dmax < screening ? 0.0 : screening / (dmax * nprim4);
    };

    auto contract = [&](int id, const auto &res, const Shells4 &s, const Shells4 &b, size_t idx) {
        if (symmetric) {
            const double v = res[0][idx] * (s[0] == s[1] ? 1 : 2) * (s[2] == s[3] ? 1 : 2) * (s[0] == s[2] && s[1] == s[3] ? 1 : 2);

            const size_t p = b[0], q = b[1], r = b[2], t = b[3]; double *Jt = &J_t[id * nn];

            Jt[p * nbf + q] += P_coul[r * nbf + t] * v; Jt[r * nbf + t] += P_coul[p * nbf + q] * v;

            for (size_t k = 0; exch_factor != 0 && k < nb; k++) {
                double *Kt = &K_t[(id * nb + k) * nn]; const double *Pk = P_exch[k];

                Kt[p * nbf + r] += Pk[q * nbf + t] * v; Kt[q * nbf + t] += Pk[p * nbf + r] * v;
                Kt[p * nbf + t] += Pk[q * nbf + r] * v; Kt[q * nbf + r] += Pk[p * nbf + t] * v;
            }

            return;
        }

        if ((s[0] == s[1] && b[0] > b[1]) || (s[2] == s[3] && b[2] > b[3])) return;

        if (s[0] == s[2] && s[1] == s[3] && (b[0] > b[2] || (b[0] == b[2] && b[1] > b[3]))) return;

        double val = res[0][idx], *Jt = &J_t[id * nn];

        for_each_image(b, [&](size_t p, size_t q, size_t r, size_t t) {
            Jt[p * nbf + q] += P_coul[r * nbf + t] * val;

            for (size_t k = 0; exch_factor != 0 && k < nb; k++) {
                K_t[(id * nb + k) * nn + p * nbf + t] -= exch_factor * val * P_exch[k][q * nbf + r];
            }
        });
    };

    for_each_quartet(obs, engine, nthreads, sys->pairs.data(), precision, contract);

    J.assign(nn, 0); K.assign(nb, std::vector<double>(nn, 0));

    for (size_t t = 0; t < nthreads; t++) for (size_t i = 0; i < nn; i++) {
        J[i] += J_t[t * nn + i];

        for (size_t k = 0; k < nb; k++) K[k][i] += K_t[(t * nb + k) * nn + i];
    }

    for (size_t i = 0; symmetric && i < nn; i++) {
        J[i] *= 0.5;

        for (size_t k = 0; k < nb; k++) K[k][i] *= -0.25 * exch_factor;
    }
}

/// Accumulates the two-electron nuclear gradient from derivative quartets contracted with Coulomb and exchange densities.
static void gradient_kernel(double *G, const double *P_coul, const DensityList &P_exch, double exch_factor, SystemData *sys, size_t nthreads) {
    const BasisSet &obs = sys->obs; size_t nbf = obs.nbf(), nat = sys->atoms.size(); nthreads = thread_count(nthreads);

    Engine engine(Operator::coulomb, obs.max_nprim(), obs.max_l(), 1, 1e-14); auto sh2at = shell_atoms(obs, sys->atoms);

    std::vector<double> G_t(nthreads * nat * 3, 0);

    for_each_quartet(obs, engine, nthreads, [&](int id, const auto &res, const Shells4 &s, const Shells4 &b, size_t idx) {
        if ((s[0] == s[1] && b[0] > b[1]) || (s[2] == s[3] && b[2] > b[3])) return;

        if (s[0] == s[2] && s[1] == s[3] && (b[0] > b[2] || (b[0] == b[2] && b[1] > b[3]))) return;

        double total_D = 0;

        for_each_image(b, [&](size_t p, size_t q, size_t r, size_t t) {
            double exch = 0;

            for (const double *Pb : P_exch) exch += Pb[p * nbf + r] * Pb[q * nbf + t];

            total_D += 0.5 * P_coul[p * nbf + q] * P_coul[r * nbf + t] - 0.5 * exch_factor * exch;
        });

        if (std::abs(total_D) < 1e-15) return;

        for (size_t k = 0; k < 4; k++) for (size_t d = 0; d < 3; d++) {
            G_t[(id * nat + sh2at[s[k]]) * 3 + d] += res.at(3 * k + d)[idx] * total_D;
        }
    });

    for (size_t t = 0; t < nthreads; t++) for (size_t i = 0; i < nat * 3; i++) G[i] += G_t[t * nat * 3 + i];
}

/// Splits a spin-orbital density into total, alpha-alpha, beta-beta, alpha-beta, and beta-alpha spatial blocks.
static std::array<std::vector<double>, 5> spin_blocks(const double *P, size_t nbf) {
    std::array<std::vector<double>, 5> B; size_t nsp = 2 * nbf;

    for (auto &b : B) b.assign(nbf * nbf, 0);

    for (size_t i = 0; i < nbf; i++) for (size_t j = 0; j < nbf; j++) {
        double aa = P[i * nsp + j], bb = P[(i + nbf) * nsp + j + nbf];

        B[0][i * nbf + j] = aa + bb; B[1][i * nbf + j] = aa; B[2][i * nbf + j] = bb;

        B[3][i * nbf + j] = P[i * nsp + j + nbf]; B[4][i * nbf + j] = P[(i + nbf) * nsp + j];
    }

    return B;
}

extern "C" {
    /// Computes four-center two-electron repulsion integrals stored in physicist order <pr|qs> = (pq|rs).
    void libint_coulomb(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; size_t n = sys->obs.nbf();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        for_each_quartet(sys->obs, engine, nthreads, [&](int, const auto &res, const Shells4 &, const Shells4 &b, size_t idx) {
            for_each_image(b, [&](size_t p, size_t q, size_t r, size_t t) { I[((p * n + r) * n + q) * n + t] = res[0][idx]; });
        });
    } catch (...) { abort_on_exception(__func__); }

    /// Computes first nuclear derivatives of the four-center integrals in physicist order for every Cartesian coordinate.
    void libint_coulomb_deriv(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; size_t n = sys->obs.nbf(), n4 = n * n * n * n; auto sh2at = shell_atoms(sys->obs, sys->atoms);

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        for_each_quartet(sys->obs, engine, nthreads, [&](int, const auto &res, const Shells4 &s, const Shells4 &b, size_t idx) {
            size_t at[4] = { sh2at[s[0]], sh2at[s[1]], sh2at[s[2]], sh2at[s[3]] };

            for_each_image(b, [&](size_t p, size_t q, size_t r, size_t t) {
                for (size_t k = 0; k < 4; k++) for (size_t d = 0; d < 3; d++) {
                    I[(3 * at[k] + d) * n4 + ((p * n + r) * n + q) * n + t] = center_derivative(res, at, 4, at[k], d, idx);
                }
            });
        });
    } catch (...) { abort_on_exception(__func__); }

    /// Computes the restricted Hartree-Fock two-electron Fock contribution J[P] - exch_factor K[P].
    void libint_fock_rhf(double *F, const double *P, double exch_factor, double screening, SystemData *sys, size_t nthreads) try {
        if (!sys) return; size_t n = sys->obs.nbf();

        std::vector<double> J; MatrixList K;

        fock_kernel(P, { P }, exch_factor, screening, true, J, K, sys, nthreads);

        for (size_t i = 0; i < n; i++) for (size_t j = 0; j < n; j++) {
            F[i * n + j] += 0.5 * (J[i * n + j] + J[j * n + i] + K[0][i * n + j] + K[0][j * n + i]);
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Computes the generalized Hartree-Fock two-electron Fock contribution including all spin blocks of the exchange.
    void libint_fock_ghf(double *F, const double *P, double exch_factor, double screening, SystemData *sys, size_t nthreads) try {
        if (!sys) return; size_t n = sys->obs.nbf(), nsp = 2 * n; auto B = spin_blocks(P, n);

        std::vector<double> J; MatrixList K;

        fock_kernel(B[0].data(), { B[1].data(), B[2].data(), B[3].data() }, exch_factor, screening, false, J, K, sys, nthreads);

        for (size_t i = 0; i < n; i++) for (size_t j = 0; j < n; j++) {
            double j_val = 0.5 * (J[i * n + j] + J[j * n + i]);

            F[i * nsp + j] += j_val + 0.5 * (K[0][i * n + j] + K[0][j * n + i]);

            F[(i + n) * nsp + j + n] += j_val + 0.5 * (K[1][i * n + j] + K[1][j * n + i]);

            F[i * nsp + j + n] += K[2][i * n + j]; F[(i + n) * nsp + j] += K[2][j * n + i];
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Computes the restricted Hartree-Fock two-electron energy gradient with respect to nuclear coordinates.
    void libint_coulomb_gradient_rhf(double *G, const double *P, double exch_factor, SystemData *sys, size_t nthreads) try {
        if (sys) gradient_kernel(G, P, { P }, exch_factor, sys, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes the generalized Hartree-Fock two-electron energy gradient with respect to nuclear coordinates.
    void libint_coulomb_gradient_ghf(double *G, const double *P, double exch_factor, SystemData *sys, size_t nthreads) try {
        if (!sys) return; auto B = spin_blocks(P, sys->obs.nbf());

        gradient_kernel(G, B[0].data(), { B[1].data(), B[2].data(), B[3].data(), B[4].data() }, exch_factor, sys, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes one-electron integral matrices of the given operator over a basis set using the shell-pair iterator.
    static void oneelec(double *I, Engine &engine, const BasisSet &obs, size_t nthreads) {
        size_t n = obs.nbf();

        for_each_pair(obs, obs, true, engine, nthreads, [&](const auto &res, size_t, size_t, size_t p, size_t q, size_t idx) {
            I[p * n + q] = I[q * n + p] = res[0][idx];
        });
    }

    /// Computes first nuclear derivatives of one-electron integrals, including Hellmann-Feynman operator terms for V.
    static void oneelec_deriv(double *I, Engine &engine, const BasisSet &obs, const std::vector<Atom> &atoms, size_t nthreads) {
        size_t n = obs.nbf(), nat = atoms.size(); bool nuclear = engine.oper() == Operator::nuclear; auto sh2at = shell_atoms(obs, atoms);

        for_each_pair(obs, obs, true, engine, nthreads, [&](const auto &res, size_t s1, size_t s2, size_t p, size_t q, size_t idx) {
            size_t at[2] = { sh2at[s1], sh2at[s2] };

            for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                double val = center_derivative(res, at, 2, c, d, idx) + (nuclear ? res.at(6 + 3 * c + d)[idx] : 0);

                I[(3 * c + d) * n * n + p * n + q] = I[(3 * c + d) * n * n + q * n + p] = val;
            }
        });
    }

    /// Computes one-electron kinetic energy integrals over contracted basis functions.
    void libint_kinetic(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; Engine engine(Operator::kinetic, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        oneelec(I, engine, sys->obs, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes one-electron nuclear attraction integrals over contracted basis functions.
    void libint_nuclear(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; Engine engine(Operator::nuclear, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        engine.set_params(libint2::make_point_charges(sys->atoms)); oneelec(I, engine, sys->obs, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Evaluates positive Gaussian-pair Coulomb potentials at grid points, reusing one integral engine per worker.
    void libint_point_potential(double *I, const double *points, size_t npoints, SystemData *sys, size_t nthreads) try {
        if (!sys || npoints == 0) return;

        const auto &obs = sys->obs; const size_t n = obs.nbf();

        const auto *offsets = obs.shell2bf().data();

        nthreads = std::min(npoints, thread_count(nthreads));

        Engine engine(Operator::nuclear, obs.max_nprim(), obs.max_l(), 0, 1e-14);

        #ifdef _OPENMP
        #pragma omp parallel num_threads(nthreads)
        #endif
        {
            try {
                Engine eng(engine);

                libint2::operator_traits<Operator::nuclear>::oper_params_type charge{{-1.0, {0.0, 0.0, 0.0}}};

                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (size_t g = 0; g < npoints; g++) {
                    try {
                        double *A = I + g * n * n;

                        std::copy_n(points + 3 * g, 3, charge[0].second.begin());

                        eng.set_params(charge);

                        std::fill_n(A, n * n, 0);

                        for (size_t s = 0; s < obs.size(); s++) {
                            for_pair_row(obs, obs, true, s, offsets, offsets, eng, [&](const auto &res, size_t, size_t, size_t p, size_t q, size_t i) {
                                A[p * n + q] = A[q * n + p] = res[0][i];
                            });
                        }
                    } catch (...) { abort_on_exception(__func__); }
                }
            } catch (...) { abort_on_exception(__func__); }
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Contracts point-potential derivatives with vectors, V_gkXv = sum_u Q_gku dA_uv(r_g)/dX, the last three X moving the point.
    void libint_point_potential_deriv(double *V, const double *Q, size_t nvec, const double *points, size_t npoints, SystemData *sys, size_t nthreads) try {
        if (!sys || npoints == 0) return;

        const auto &obs = sys->obs; const size_t n = obs.nbf(), nx = 3 * (sys->atoms.size() + 1);

        const auto *offsets = obs.shell2bf().data(); const auto sh2at = shell_atoms(obs, sys->atoms);

        nthreads = std::min(npoints, thread_count(nthreads));

        Engine engine(Operator::nuclear, obs.max_nprim(), obs.max_l(), 1, 1e-14);

        #ifdef _OPENMP
        #pragma omp parallel num_threads(nthreads)
        #endif
        {
            try {
                Engine eng(engine);

                libint2::operator_traits<Operator::nuclear>::oper_params_type charge{{-1.0, {0.0, 0.0, 0.0}}};

                #ifdef _OPENMP
                #pragma omp for schedule(static)
                #endif
                for (size_t g = 0; g < npoints; g++) {
                    try {
                        double *Vg = V + g * nvec * nx * n; const double *Qg = Q + g * nvec * n;

                        std::copy_n(points + 3 * g, 3, charge[0].second.begin());

                        eng.set_params(charge); std::fill_n(Vg, nvec * nx * n, 0);

                        for (size_t s = 0; s < obs.size(); s++) {
                            for_pair_row(obs, obs, true, s, offsets, offsets, eng, [&](const auto &res, size_t s1, size_t s2, size_t p, size_t q, size_t i) {
                                const size_t at[3] = { sh2at[s1], sh2at[s2], nx / 3 - 1 };

                                for (size_t k = 0; k < 3; k++) for (size_t d = 0; d < 3; d++) for (size_t v = 0; v < nvec; v++) {
                                    double *Vx = Vg + (v * nx + 3 * at[k] + d) * n; const double val = res[3 * k + d][i];

                                    Vx[q] += Qg[v * n + p] * val; if (s1 != s2) Vx[p] += Qg[v * n + q] * val;
                                }
                            });
                        }
                    } catch (...) { abort_on_exception(__func__); }
                }
            } catch (...) { abort_on_exception(__func__); }
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Computes one-electron overlap integrals between contracted basis functions.
    void libint_overlap(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; Engine engine(Operator::overlap, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        oneelec(I, engine, sys->obs, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes first geometric derivatives of one-electron kinetic energy integrals.
    void libint_kinetic_deriv(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; Engine engine(Operator::kinetic, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        oneelec_deriv(I, engine, sys->obs, sys->atoms, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes first geometric derivatives of one-electron nuclear attraction integrals.
    void libint_nuclear_deriv(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; Engine engine(Operator::nuclear, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        engine.set_params(libint2::make_point_charges(sys->atoms)); oneelec_deriv(I, engine, sys->obs, sys->atoms, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes first geometric derivatives of one-electron overlap integrals.
    void libint_overlap_deriv(double *I, SystemData *sys, size_t nthreads) try {
        if (!sys) return; Engine engine(Operator::overlap, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        oneelec_deriv(I, engine, sys->obs, sys->atoms, nthreads);
    } catch (...) { abort_on_exception(__func__); }

    /// Computes the overlap integral matrix between basis sets of two distinct molecular systems.
    void libint_overlap_2sys(double *I, SystemData *sys1, SystemData *sys2, size_t nthreads) try {
        if (!sys1 || !sys2) return; size_t n2 = sys2->obs.nbf();

        size_t max_prim = std::max(sys1->obs.max_nprim(), sys2->obs.max_nprim());

        int max_l = std::max(sys1->obs.max_l(), sys2->obs.max_l());

        Engine engine(Operator::overlap, max_prim, max_l, 0, 1e-14);

        for_each_pair(sys1->obs, sys2->obs, false, engine, nthreads, [&](const auto &res, size_t, size_t, size_t p, size_t q, size_t idx) {
            I[p * n2 + q] = res[0][idx];
        });
    } catch (...) { abort_on_exception(__func__); }

    /// Computes two-center Coulomb metric integrals (P|Q) over auxiliary basis functions.
    void libint_coulomb_2c(double *J, SystemData *sys, const char *aux_basis, size_t nthreads) try {
        if (!sys) return; BasisSet aux(sys->atoms, load_basis(aux_basis, sys->atoms)); size_t n = aux.nbf(); if (n == 0) return;

        Engine engine(Operator::coulomb, aux.max_nprim(), aux.max_l(), 0, 1e-14, libint2::default_params(Operator::coulomb), BraKet::xs_xs);

        for_each_pair(aux, aux, true, engine, nthreads, [&](const auto &res, size_t, size_t, size_t p, size_t q, size_t idx) {
            J[p * n + q] = J[q * n + p] = res[0][idx];
        });
    } catch (...) { abort_on_exception(__func__); }

    /// Computes first nuclear derivatives of the two-center Coulomb metric integrals.
    void libint_coulomb_2c_deriv(double *I, SystemData *sys, const char *aux_basis, size_t nthreads) try {
        if (!sys) return; BasisSet aux(sys->atoms, load_basis(aux_basis, sys->atoms)); size_t n = aux.nbf(), nat = sys->atoms.size();

        if (n == 0) return;

        auto sh2at = shell_atoms(aux, sys->atoms);

        Engine engine(Operator::coulomb, aux.max_nprim(), aux.max_l(), 1, 1e-14, libint2::default_params(Operator::coulomb), BraKet::xs_xs);

        for_each_pair(aux, aux, true, engine, nthreads, [&](const auto &res, size_t s1, size_t s2, size_t p, size_t q, size_t idx) {
            size_t at[2] = { sh2at[s1], sh2at[s2] };

            for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                I[(3 * c + d) * n * n + p * n + q] = I[(3 * c + d) * n * n + q * n + p] = center_derivative(res, at, 2, c, d, idx);
            }
        });
    } catch (...) { abort_on_exception(__func__); }

    /// Computes three-center Coulomb integrals (pq|P) over orbital and auxiliary bases with the aux index fastest.
    void libint_coulomb_3c(double *I, SystemData *sys, const char *aux_basis, size_t nthreads) try {
        if (!sys) return; BasisSet aux(sys->atoms, load_basis(aux_basis, sys->atoms)); const BasisSet &obs = sys->obs;

        size_t n = obs.nbf(), naux = aux.nbf(); auto aux_bf = aux.shell2bf(); if (n == 0 || naux == 0) return;

        size_t max_prim = std::max(obs.max_nprim(), aux.max_nprim()); int max_l = std::max(obs.max_l(), aux.max_l());

        Engine engine(Operator::coulomb, max_prim, max_l, 0, 1e-14, libint2::default_params(Operator::coulomb), BraKet::xx_xs);

        std::vector<Engine> engines(thread_count(nthreads), engine); auto obs_bf = obs.shell2bf();

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(engines.size())
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) for (size_t s2 = s1; s2 < obs.size(); s2++) for (size_t s3 = 0; s3 < aux.size(); s3++) {
            auto &eng = engines.at(omp_get_thread_num()); eng.compute(obs.at(s1), obs.at(s2), aux.at(s3));

            const auto &res = eng.results(); size_t idx = 0;

            if (res.at(0) == nullptr) continue;

            for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                for (size_t f3 = 0; f3 < aux.at(s3).size(); f3++, idx++) {
                    size_t p = obs_bf[s1] + f1, q = obs_bf[s2] + f2, P = aux_bf[s3] + f3;

                    I[(p * n + q) * naux + P] = I[(q * n + p) * naux + P] = res[0][idx];
                }
            }
        }
    } catch (...) { abort_on_exception(__func__); }

    /// Computes first nuclear derivatives of the three-center Coulomb integrals with the aux index fastest.
    void libint_coulomb_3c_deriv(double *I, SystemData *sys, const char *aux_basis, size_t nthreads) try {
        if (!sys) return; BasisSet aux(sys->atoms, load_basis(aux_basis, sys->atoms)); const BasisSet &obs = sys->obs;

        size_t n = obs.nbf(), naux = aux.nbf(), nat = sys->atoms.size(); if (n == 0 || naux == 0) return;

        auto obs_bf = obs.shell2bf(), aux_bf = aux.shell2bf();

        auto obs_at = shell_atoms(obs, sys->atoms), aux_at = shell_atoms(aux, sys->atoms);

        size_t max_prim = std::max(obs.max_nprim(), aux.max_nprim()); int max_l = std::max(obs.max_l(), aux.max_l());

        Engine engine(Operator::coulomb, max_prim, max_l, 1, 1e-14, libint2::default_params(Operator::coulomb), BraKet::xs_xx);

        std::vector<Engine> engines(thread_count(nthreads), engine);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(engines.size())
        #endif
        for (size_t s1 = 0; s1 < aux.size(); s1++) for (size_t s2 = 0; s2 < obs.size(); s2++) for (size_t s3 = s2; s3 < obs.size(); s3++) {
            auto &eng = engines.at(omp_get_thread_num()); eng.compute(aux.at(s1), obs.at(s2), obs.at(s3));

            const auto &res = eng.results(); size_t idx = 0, at[3] = { aux_at[s1], obs_at[s2], obs_at[s3] };

            if (res.at(0) == nullptr) continue;

            for (size_t f1 = 0; f1 < aux.at(s1).size(); f1++) for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++, idx++) {
                    size_t P = aux_bf[s1] + f1, p = obs_bf[s2] + f2, q = obs_bf[s3] + f3;

                    for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                        double val = center_derivative(res, at, 3, c, d, idx);

                        double *Ic = I + (3 * c + d) * n * n * naux;

                        Ic[(p * n + q) * naux + P] = Ic[(q * n + p) * naux + P] = val;
                    }
                }
            }
        }
    } catch (...) { abort_on_exception(__func__); }
}

/// Evaluates contracted basis functions at a point with gradients (ORDER >= 1) and Laplacians (ORDER == 2).
template <int ORDER>
static void evaluate_basis(double *phi, double *dx_out, double *dy_out, double *dz_out, double *lapl_out, double x, double y, double z, SystemData *sys) {
    size_t bf = 0; int max_l = sys->obs.max_l(); size_t max_ncart = (max_l + 1) * (max_l + 2) / 2;

    thread_local std::vector<double> px, py, pz, vals[5];

    px.resize(max_l + 1); py.resize(max_l + 1); pz.resize(max_l + 1);

    for (auto &v : vals) v.resize(max_ncart);

    double *out[5] = { phi, dx_out, dy_out, dz_out, lapl_out };

    for (const auto &shell : sys->obs) {
        double d[3] = { x - shell.O[0], y - shell.O[1], z - shell.O[2] }, r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];

        for (const auto &contr : shell.contr) {
            int L = contr.l; double S = 0, Sa = 0, Saa = 0;

            for (size_t j = 0; j < shell.alpha.size(); j++) {
                double term = contr.coeff[j] * std::exp(-shell.alpha[j] * r2);

                S += term; Sa += term * shell.alpha[j]; Saa += term * shell.alpha[j] * shell.alpha[j];
            }

            px[0] = py[0] = pz[0] = 1;

            for (int j = 1; j <= L; j++) { px[j] = px[j - 1] * d[0]; py[j] = py[j - 1] * d[1]; pz[j] = pz[j - 1] * d[2]; }

            for (int i = L, c = 0; i >= 0; i--) for (int k = L - i; k >= 0; k--, c++) {
                int l = L - i - k; double X = px[i] * py[k] * pz[l];

                vals[0][c] = S * X;

                if (ORDER >= 1) {
                    vals[1][c] = -2 * d[0] * Sa * X + (i > 0 ? S * i * px[i - 1] * py[k] * pz[l] : 0);
                    vals[2][c] = -2 * d[1] * Sa * X + (k > 0 ? S * k * px[i] * py[k - 1] * pz[l] : 0);
                    vals[3][c] = -2 * d[2] * Sa * X + (l > 0 ? S * l * px[i] * py[k] * pz[l - 1] : 0);
                }

                if (ORDER >= 2) {
                    double lapl_X = (i >= 2 ? i * (i - 1) * px[i - 2] * py[k] * pz[l] : 0);

                    lapl_X += (k >= 2 ? k * (k - 1) * px[i] * py[k - 2] * pz[l] : 0);
                    lapl_X += (l >= 2 ? l * (l - 1) * px[i] * py[k] * pz[l - 2] : 0);

                    vals[4][c] = (-6 * Sa + 4 * r2 * Saa) * X - 4 * L * Sa * X + S * lapl_X;
                }
            }

            int nout = ORDER == 0 ? 1 : (ORDER == 1 ? 4 : 5), nfn = contr.pure ? 2 * L + 1 : (L + 1) * (L + 2) / 2;

            for (int j = 0; j < nfn; j++, bf++) for (int q = 0; q < nout; q++) {
                if (!contr.pure) { out[q][bf] = vals[q][j]; continue; }

                const auto &coefs = libint2::solidharmonics::SolidHarmonicsCoefficients<double>::instance(L); double val = 0;

                for (unsigned int k = 0; k < coefs.nnz(j); k++) val += coefs.row_values(j)[k] * vals[q][coefs.row_idx(j)[k]];

                out[q][bf] = val;
            }
        }
    }
}

extern "C" {
    /// Evaluates molecular orbital basis function amplitudes at a Cartesian spatial coordinate.
    void libint_evaluate_basis_v(double *phi, double x, double y, double z, SystemData *sys) try {
        if (sys) evaluate_basis<0>(phi, nullptr, nullptr, nullptr, nullptr, x, y, z, sys);
    } catch (...) { abort_on_exception(__func__); }

    /// Evaluates basis function amplitudes and spatial gradient components at a Cartesian coordinate.
    void libint_evaluate_basis_vg(double *phi, double *dphi_dx, double *dphi_dy, double *dphi_dz, double x, double y, double z, SystemData *sys) try {
        if (sys) evaluate_basis<1>(phi, dphi_dx, dphi_dy, dphi_dz, nullptr, x, y, z, sys);
    } catch (...) { abort_on_exception(__func__); }

    /// Evaluates basis function amplitudes, spatial gradients, and Laplacian values at a point.
    void libint_evaluate_basis_vgl(double *phi, double *dphi_dx, double *dphi_dy, double *dphi_dz, double *lapl_phi, double x, double y, double z, SystemData *sys) try {
        if (sys) evaluate_basis<2>(phi, dphi_dx, dphi_dy, dphi_dz, lapl_phi, x, y, z, sys);
    } catch (...) { abort_on_exception(__func__); }

    /// Evaluates contracted basis functions on a YZ grid plane by factorizing primitive Gaussians into tabulated x, y, z exponentials.
    void libint_evaluate_basis_plane(double *phi, double x, double y0, double z0, double step, size_t ny, size_t nz, SystemData *sys, size_t nthreads) try {
        if (!sys || ny == 0 || nz == 0 || step <= 0.0) return;

        const auto& obs = sys->obs; size_t nbf = obs.nbf(), nsh = obs.size(); nthreads = std::max<size_t>(1, nthreads);

        std::vector<size_t> prim_off(nsh + 1, 0), bf_off(nsh + 1, 0); std::vector<double> r_cut2(nsh);

        for (size_t s = 0; s < nsh; s++) {
            int sh_l = 0; for (const auto& c : obs[s].contr) sh_l = std::max(sh_l, c.l);

            r_cut2[s] = (45.0 + 2.0 * static_cast<double>(sh_l)) / *std::min_element(obs[s].alpha.begin(), obs[s].alpha.end());

            prim_off[s + 1] = prim_off[s] + obs[s].alpha.size(); bf_off[s + 1] = bf_off[s] + obs[s].size();
        }

        size_t np = prim_off[nsh]; std::vector<double> ex(np), ey(ny * np), ez(nz * np);

        for (size_t s = 0; s < nsh; s++) for (size_t p = 0, i = prim_off[s]; p < obs[s].alpha.size(); p++, i++) {
            double a = obs[s].alpha[p], dx = x - obs[s].O[0];

            ex[i] = std::exp(-a * dx * dx);

            for (size_t iy = 0; iy < ny; iy++) {
                double dy = (y0 + static_cast<double>(iy) * step) - obs[s].O[1]; ey[iy * np + i] = std::exp(-a * dy * dy);
            }

            for (size_t iz = 0; iz < nz; iz++) {
                double dz = (z0 + static_cast<double>(iz) * step) - obs[s].O[2]; ez[iz * np + i] = std::exp(-a * dz * dz);
            }
        }

        double inv_step = 1.0 / step; int max_l = obs.max_l(); size_t max_nprim = static_cast<size_t>(obs.max_nprim());

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads)
        #endif
        for (size_t iy = 0; iy < ny; iy++) {
            thread_local std::vector<double> c_xy, px, py, pz, crt_vals;

            c_xy.resize(max_nprim); px.resize(max_l + 1); py.resize(max_l + 1); pz.resize(max_l + 1);

            crt_vals.resize((max_l + 1) * (max_l + 2) / 2);

            double *phi_row = phi + iy * nz * nbf; double y = y0 + static_cast<double>(iy) * step;

            std::fill_n(phi_row, nz * nbf, 0.0);

            for (size_t s = 0; s < nsh; s++) {
                const auto& sh = obs[s]; size_t nprim = sh.alpha.size(), bf_idx = bf_off[s];

                double dx = x - sh.O[0], dy = y - sh.O[1], r_xy2 = dx * dx + dy * dy;

                if (r_xy2 > r_cut2[s]) continue;

                double r_z = std::sqrt(std::max(0.0, r_cut2[s] - r_xy2));

                long iz0 = std::max<long>(0, static_cast<long>(std::floor((sh.O[2] - r_z - z0) * inv_step)));

                long iz1 = std::min<long>(static_cast<long>(nz), static_cast<long>(std::ceil((sh.O[2] + r_z - z0) * inv_step)) + 1);

                px[0] = 1.0; py[0] = 1.0; pz[0] = 1.0;

                for (int l = 1; l <= max_l; l++) { px[l] = px[l - 1] * dx; py[l] = py[l - 1] * dy; }

                const double *ex_s = ex.data() + prim_off[s], *ey_s = ey.data() + iy * np + prim_off[s];

                for (const auto& contr : sh.contr) {
                    int L = contr.l, nbf_c = contr.pure ? (2 * L + 1) : ((L + 1) * (L + 2) / 2);

                    const auto *coefs = contr.pure ? &libint2::solidharmonics::SolidHarmonicsCoefficients<double>::instance(L) : nullptr;

                    for (size_t p = 0; p < nprim; p++) c_xy[p] = contr.coeff[p] * ex_s[p] * ey_s[p];

                    for (long iz = iz0; iz < iz1; iz++) {
                        double dz = (z0 + static_cast<double>(iz) * step) - sh.O[2], sum = 0.0;

                        const double *ez_row = ez.data() + static_cast<size_t>(iz) * np + prim_off[s];

                        for (size_t p = 0; p < nprim; p++) sum += c_xy[p] * ez_row[p];

                        for (int l = 1; l <= L; l++) pz[l] = pz[l - 1] * dz;

                        for (int j = L, c = 0; j >= 0; j--) for (int k = L - j; k >= 0; k--) {
                            crt_vals[c++] = sum * px[j] * py[k] * pz[L - j - k];
                        }

                        double *dst = phi_row + static_cast<size_t>(iz) * nbf + bf_idx;

                        for (int j = 0; j < nbf_c; j++) {
                            if (!coefs) { dst[j] = crt_vals[j]; continue; }

                            double val = 0.0;

                            for (unsigned int k = 0; k < coefs->nnz(j); k++) {
                                val += coefs->row_values(j)[k] * crt_vals[coefs->row_idx(j)[k]];
                            }

                            dst[j] = val;
                        }
                    }

                    bf_idx += static_cast<size_t>(nbf_c);
                }
            }
        }
    } catch (...) { abort_on_exception(__func__); }
}
