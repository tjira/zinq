#include <libint2.hpp>

#include <libint2/chemistry/sto3g_atomic_density.h>

#include <sstream>
#include <cstring>

#ifdef _OPENMP
#include <omp.h>
#else
inline int omp_get_thread_num() { return 0; }
#endif

struct SystemData {
    std::vector<libint2::Atom> atoms; libint2::BasisSet obs;
};

/// Parses a Gaussian 94 format basis set stream into Libint shell specifications.
static std::vector<std::vector<libint2::Shell>> read_g94_basis_stream(std::istream& is, bool force_cart_d = false) {
    std::vector<std::vector<libint2::Shell>> ref_shells; std::string line, tag; size_t Z = 0;

    while (is >> tag) {
        if (tag[0] == '!') {
            std::getline(is, line); continue;
        }

        if (tag == "****") { Z = 0; continue; }

        if (Z == 0) {
            for (const auto& e : libint2::chemistry::get_element_info()) {
                if (strcaseequal(e.symbol, tag)) { Z = e.Z; break; }
            }

            std::getline(is, line);

            continue;
        }

        if (tag.size() > 2) {
            while (std::getline(is, line) && line != "****") {}

            Z = 0;

            continue;
        }

        size_t nprim = 0; is >> nprim; std::getline(is, line);

        bool is_sp = (tag == "SP" || tag == "sp");

        int l = is_sp ? 0 : ((tag[0] == 'j' || tag[0] == 'J') ? 7 : libint2::Shell::am_symbol_to_l(tag[0]));

        if (l >= 7 && tag[0] != 'j' && tag[0] != 'J') l++;

        libint2::svector<double> exps, c1, c2;

        for (size_t p = 0; p < nprim; ++p) {
            while (std::getline(is, line) && (line.empty() || line[0] == '!')) {}

            libint2::fortran_dfloats_to_efloats(line); std::istringstream iss(line);

            double e = 0, ca = 0, cb = 0; iss >> e >> ca;

            exps.push_back(e); c1.push_back(ca);

            if (is_sp) { iss >> cb; c2.push_back(cb); }
        }

        if (Z >= ref_shells.size()) ref_shells.resize(Z + 1);

        bool pure = force_cart_d ? (l > 2) : (l > 1);

        ref_shells[Z].push_back(libint2::Shell{is_sp ? exps : std::move(exps), {{l, pure, std::move(c1)}}, {{0, 0, 0}}});

        if (is_sp) {
            ref_shells[Z].push_back(libint2::Shell{std::move(exps), {{1, false, std::move(c2)}}, {{0, 0, 0}}});
        }
    }

    return ref_shells;
}

/// Loads and parses basis set shells from an inline string or file path.
static std::vector<std::vector<libint2::Shell>> load_basis(const char *basis_str) {
    if (!basis_str) return {};

    if (std::strchr(basis_str, '\n')) {
        std::istringstream iss(basis_str);

        return read_g94_basis_stream(iss);
    }

    std::ifstream file(basis_str);

    if (file.is_open()) return read_g94_basis_stream(file);

    std::istringstream iss(basis_str);

    return read_g94_basis_stream(iss);
}

extern "C" {
    using namespace libint2;

    /// Initializes the Libint molecular integral environment, atomic coordinates, and basis set.
    SystemData* libint_init(const char *system, const char *basis, double bohr_to_angstrom) {
        std::ifstream file(system);

        if (!file.is_open()) return nullptr;

        std::vector<Atom> atoms = read_dotxyz(file, bohr_to_angstrom);

        return new SystemData{atoms, BasisSet(atoms, load_basis(basis))};
    }

    /// Releases Libint molecular system resources and frees allocated memory.
    void libint_deinit(SystemData *sys) {
        if (!sys) return; delete sys;
    }

    /// Creates a deep copy of the molecular system and orbital basis structures.
    SystemData* libint_clone(SystemData *sys) {
        if (!sys) return nullptr; return new SystemData(*sys);
    }

    /// Returns the number of atoms in the molecular system.
    size_t libint_nat(SystemData *sys) {
        if (!sys) return 0; return sys->atoms.size();
    }

    /// Returns the total number of contracted basis functions in the primary basis.
    size_t libint_nbf(SystemData *sys) {
        if (!sys) return 0; return sys->obs.nbf();
    }

    /// Computes the number of atomic orbitals for an element in the STO-3G minimal basis.
    size_t libint_num_ao(int Z) {
        if (Z <= 0 || Z > 53) return 0;

        return libint2::sto3g_num_ao(Z);
    }

    /// Constructs the initial Superposition of Atomic Densities (SAD) guess density matrix.
    void libint_soad_density(double *D, SystemData *sys) {
        if (!sys) return;

        size_t nao = sys->obs.nbf();

        std::fill(D, D + nao * nao, 0);

        size_t ao_offset = 0;

        for (const auto &atom : sys->atoms) {
            const auto Z = atom.atomic_number;

            if (Z <= 0 || Z > 53) continue;

            const auto &occvec = libint2::sto3g_ao_occupation_vector(Z);

            for (const auto &occ : occvec) {
                D[ao_offset * nao + ao_offset] = occ; ++ao_offset;
            }
        }
    }

    /// Returns the number of contracted basis functions in the auxiliary basis set.
    size_t libint_aux_nbf(SystemData *sys, const char *aux_basis) {
        if (!sys) return 0; libint2::initialize();

        BasisSet aux(sys->atoms, load_basis(aux_basis));

        size_t nbf = aux.nbf(); libint2::finalize();

        return nbf;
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
    void libint_bf2at(int *map, SystemData *sys) {
        if (!sys) return;

        auto sh2bf = sys->obs.shell2bf(); auto sh2at = sys->obs.shell2atom(sys->atoms);

        for (size_t i = 0; i < sys->obs.size(); i++) for (size_t j = 0; j < sys->obs.at(i).size(); j++) {
            map[sh2bf.at(i) + j] = sh2at.at(i);
        }
    }

    /// Updates nuclear Cartesian coordinates and recalculates basis shell center origins.
    void libint_update_coords(SystemData *sys, const double *coords) {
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
    }
}

extern "C" {
    using namespace libint2;

    /// Evaluates one-electron integrals over basis shells using multithreaded Libint engines.
    void oneelec(double *I, libint2::Engine &engine, const BasisSet &obs, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); size_t nbf = obs.nbf(); auto sh2bf = obs.shell2bf();

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1);

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                int id = omp_get_thread_num(); int idx = 0; auto bf2_first = sh2bf.at(s2);

                engines.at(id).compute(obs.at(s1), obs.at(s2));

                const auto& res = engines.at(id).results();

                if (res.at(0) == nullptr) continue;

                for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                    size_t bf1 = f1 + bf1_first;

                    for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++, idx++) {
                        size_t bf2 = f2 + bf2_first;

                        double val = res[0][idx];

                        I[bf1 * nbf + bf2] = val;
                        I[bf2 * nbf + bf1] = val;
                    }
                }
            }
        }
    }

    /// Evaluates one-electron overlap integrals between two distinct molecular basis sets.
    void oneelec_2sys(double *I, libint2::Engine &engine, const BasisSet &obs1, const BasisSet &obs2, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine);

        size_t nbf1 = obs1.nbf(); size_t nbf2 = obs2.nbf();

        auto sh2bf1 = obs1.shell2bf(); auto sh2bf2 = obs2.shell2bf();

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs1.size(); s1++) {
            auto bf1_first = sh2bf1.at(s1);

            for (size_t s2 = 0; s2 < obs2.size(); s2++) {
                int id = omp_get_thread_num(); int idx = 0; auto bf2_first = sh2bf2.at(s2);

                engines.at(id).compute(obs1.at(s1), obs2.at(s2));

                const auto& res = engines.at(id).results();

                if (res.at(0) == nullptr) continue;

                for (size_t f1 = 0; f1 < obs1.at(s1).size(); f1++) {
                    size_t bf1 = f1 + bf1_first;

                    for (size_t f2 = 0; f2 < obs2.at(s2).size(); f2++, idx++) {
                        size_t bf2 = f2 + bf2_first;

                        I[bf1 * nbf2 + bf2] = res[0][idx];
                    }
                }
            }
        }
    }

    /// Evaluates four-center two-electron Coulomb repulsion integrals over basis shells.
    void twoelec(double *I, libint2::Engine &engine, const BasisSet &obs, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); size_t nbf = obs.nbf(); auto sh2bf = obs.shell2bf();

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1);

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                auto bf2_first = sh2bf.at(s2);

                for (size_t s3 = s1; s3 < obs.size(); s3++) {
                    auto bf3_first = sh2bf.at(s3);

                    for (size_t s4 = (s1 == s3 ? s2 : s3); s4 < obs.size(); s4++) {
                        int id = omp_get_thread_num(); int idx = 0; auto bf4_first = sh2bf.at(s4);

                        engines.at(id).compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

                        const auto& res = engines.at(id).results();

                        if (res.at(0) == nullptr) continue;

                        for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                            size_t bf1 = f1 + bf1_first;

                            for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                                size_t bf2 = f2 + bf2_first;

                                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) {
                                    size_t bf3 = f3 + bf3_first;

                                    for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                                        size_t bf4 = f4 + bf4_first;

                                        double val = res[0][idx];

                                        I[bf1 * nbf * nbf * nbf + bf3 * nbf * nbf + bf2 * nbf + bf4] = val;
                                        I[bf1 * nbf * nbf * nbf + bf4 * nbf * nbf + bf2 * nbf + bf3] = val;
                                        I[bf2 * nbf * nbf * nbf + bf3 * nbf * nbf + bf1 * nbf + bf4] = val;
                                        I[bf2 * nbf * nbf * nbf + bf4 * nbf * nbf + bf1 * nbf + bf3] = val;
                                        I[bf3 * nbf * nbf * nbf + bf1 * nbf * nbf + bf4 * nbf + bf2] = val;
                                        I[bf3 * nbf * nbf * nbf + bf2 * nbf * nbf + bf4 * nbf + bf1] = val;
                                        I[bf4 * nbf * nbf * nbf + bf1 * nbf * nbf + bf3 * nbf + bf2] = val;
                                        I[bf4 * nbf * nbf * nbf + bf2 * nbf * nbf + bf3 * nbf + bf1] = val;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Evaluates two-center two-electron Coulomb metric integrals over auxiliary basis shells.
    void twoelec_2c(double *J, libint2::Engine &engine, const BasisSet &aux, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); size_t naux = aux.nbf(); auto sh2bf = aux.shell2bf();

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < aux.size(); s1++) {
            auto bf1_first = sh2bf.at(s1);

            for (size_t s2 = s1; s2 < aux.size(); s2++) {
                int id = omp_get_thread_num(); auto bf2_first = sh2bf.at(s2);

                engines.at(id).compute(aux.at(s1), aux.at(s2));

                const auto& res = engines.at(id).results();

                if (res.at(0) == nullptr) continue;

                int idx = 0;

                for (size_t f1 = 0; f1 < aux.at(s1).size(); f1++) {
                    size_t bf1 = f1 + bf1_first;

                    for (size_t f2 = 0; f2 < aux.at(s2).size(); f2++, idx++) {
                        size_t bf2 = f2 + bf2_first;

                        double val = res[0][idx];

                        J[bf1 * naux + bf2] = val;
                        J[bf2 * naux + bf1] = val;
                    }
                }
            }
        }
    }

    /// Evaluates three-center two-electron Coulomb integrals over orbital and auxiliary shells.
    void twoelec_3c(double *I, libint2::Engine &engine, const BasisSet &obs, const BasisSet &aux, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); size_t nbf = obs.nbf(); size_t naux = aux.nbf();

        auto obs_sh2bf = obs.shell2bf(); auto aux_sh2bf = aux.shell2bf();

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = obs_sh2bf.at(s1);

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                auto bf2_first = obs_sh2bf.at(s2);

                for (size_t s3 = 0; s3 < aux.size(); s3++) {
                    int id = omp_get_thread_num(); auto bf3_first = aux_sh2bf.at(s3);

                    engines.at(id).compute(obs.at(s1), obs.at(s2), aux.at(s3));

                    const auto& res = engines.at(id).results();

                    if (res.at(0) == nullptr) continue;

                    int idx = 0;

                    for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                        size_t bf1 = f1 + bf1_first;

                        for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                            size_t bf2 = f2 + bf2_first;

                            for (size_t f3 = 0; f3 < aux.at(s3).size(); f3++, idx++) {
                                size_t bf3 = f3 + bf3_first;

                                double val = res[0][idx];

                                I[bf1 * nbf * naux + bf2 * naux + bf3] = val;
                                I[bf2 * nbf * naux + bf1 * naux + bf3] = val;
                            }
                        }
                    }
                }
            }
        }
    }

    /// Evaluates generalized Hartree-Fock two-electron Coulomb and exchange Fock matrix contributions.
    void twoelec_fock_ghf(double *F, const double *P, double exch_factor, libint2::Engine &engine, const BasisSet &obs, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); size_t nbf = obs.nbf(); auto sh2bf = obs.shell2bf();

        size_t nsp = 2 * nbf; std::vector<double> P_tot(nbf * nbf, 0);

        std::vector<double> P_aa(nbf * nbf, 0);
        std::vector<double> P_bb(nbf * nbf, 0);
        std::vector<double> P_ab(nbf * nbf, 0);

        for (size_t i = 0; i < nbf; i++) {
            for (size_t j = 0; j < nbf; j++) {
                double aa = P[(i + 0 * nbf) * nsp + (j + 0 * nbf)];
                double bb = P[(i + 1 * nbf) * nsp + (j + 1 * nbf)];
                double ab = P[(i + 0 * nbf) * nsp + (j + 1 * nbf)];

                P_aa[i * nbf + j] = aa;
                P_bb[i * nbf + j] = bb;
                P_ab[i * nbf + j] = ab;

                P_tot[i * nbf + j] = aa + bb;
            }
        }

        std::vector<double> J_threads(nthreads * nbf * nbf, 0);

        std::vector<double> G_aa_threads(nthreads * nbf * nbf, 0);
        std::vector<double> G_bb_threads(nthreads * nbf * nbf, 0);
        std::vector<double> G_ab_threads(nthreads * nbf * nbf, 0);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1);

            for (size_t s2 = 0; s2 <= s1; s2++) {
                auto bf2_first = sh2bf.at(s2);

                for (size_t s3 = 0; s3 <= s1; s3++) {
                    auto bf3_first = sh2bf.at(s3);

                    for (size_t s4 = 0; s4 <= ((s1 == s3) ? s2 : s3); s4++) {
                        int id = omp_get_thread_num(); int idx = 0; auto bf4_first = sh2bf.at(s4);

                        double s12_deg = (s1 == s2) ? 1 : 2;
                        double s34_deg = (s3 == s4) ? 1 : 2;

                        double s12_34_deg = (s1 == s3 && s2 == s4) ? 1 : 2;

                        double s1234_deg = s12_deg * s34_deg * s12_34_deg;

                        engines.at(id).compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

                        const auto& res = engines.at(id).results();

                        if (res.at(0) == nullptr) continue;

                        for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                            size_t bf1 = f1 + bf1_first;

                            for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                                size_t bf2 = f2 + bf2_first;

                                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) {
                                    size_t bf3 = f3 + bf3_first;

                                    for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                                        size_t bf4 = f4 + bf4_first;

                                        double val = res[0][idx];

                                        double val_deg = val * s1234_deg;

                                        J_threads[id * nbf * nbf + bf1 * nbf + bf2] += 0.5 * P_tot[bf3 * nbf + bf4] * val_deg;
                                        J_threads[id * nbf * nbf + bf3 * nbf + bf4] += 0.5 * P_tot[bf1 * nbf + bf2] * val_deg;

                                        if (exch_factor != 0) {
                                            double k_val = 0.25 * exch_factor * val * s12_deg * s34_deg;

                                            auto update_k = [&](double *G_b, const auto &P_b) {
                                                G_b[bf1 * nbf + bf3] -= k_val * P_b[bf2 * nbf + bf4];
                                                G_b[bf2 * nbf + bf4] -= k_val * P_b[bf1 * nbf + bf3];
                                                G_b[bf1 * nbf + bf4] -= k_val * P_b[bf2 * nbf + bf3];
                                                G_b[bf2 * nbf + bf3] -= k_val * P_b[bf1 * nbf + bf4];

                                                if (s1 != s3 || s2 != s4) {
                                                    G_b[bf3 * nbf + bf1] -= k_val * P_b[bf4 * nbf + bf2];
                                                    G_b[bf4 * nbf + bf2] -= k_val * P_b[bf3 * nbf + bf1];
                                                    G_b[bf3 * nbf + bf2] -= k_val * P_b[bf4 * nbf + bf1];
                                                    G_b[bf4 * nbf + bf1] -= k_val * P_b[bf3 * nbf + bf2];
                                                }
                                            };

                                            update_k(&G_aa_threads[id * nbf * nbf], P_aa);
                                            update_k(&G_bb_threads[id * nbf * nbf], P_bb);
                                            update_k(&G_ab_threads[id * nbf * nbf], P_ab);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        std::vector<double> J(nbf * nbf, 0);

        std::vector<double> G_aa(nbf * nbf, 0);
        std::vector<double> G_bb(nbf * nbf, 0);
        std::vector<double> G_ab(nbf * nbf, 0);

        for (size_t t = 0; t < nthreads; t++) {
            for (size_t idx = 0; idx < nbf * nbf; idx++) {
                J[idx] += J_threads[t * nbf * nbf + idx];

                G_aa[idx] += G_aa_threads[t * nbf * nbf + idx];
                G_bb[idx] += G_bb_threads[t * nbf * nbf + idx];
                G_ab[idx] += G_ab_threads[t * nbf * nbf + idx];
            }
        }

        for (size_t i = 0; i < nbf; i++) {
            for (size_t j = 0; j < nbf; j++) {
                double j_val = 0.5 * (J[i * nbf + j] + J[j * nbf + i]);

                double g_aa = 0.5 * (G_aa[i * nbf + j] + G_aa[j * nbf + i]);
                double g_bb = 0.5 * (G_bb[i * nbf + j] + G_bb[j * nbf + i]);

                F[(i + 0 * nbf) * nsp + (j + 0 * nbf)] += j_val + g_aa;
                F[(i + 1 * nbf) * nsp + (j + 1 * nbf)] += j_val + g_bb;

                F[i * nsp + (j + nbf)] += G_ab[i * nbf + j];
                F[(i + nbf) * nsp + j] += G_ab[j * nbf + i];
            }
        }
    }

    /// Evaluates restricted Hartree-Fock two-electron Coulomb and exchange Fock matrix contributions.
    void twoelec_fock_rhf(double *F, const double *P, double exch_factor, libint2::Engine &engine, const BasisSet &obs, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); size_t nbf = obs.nbf(); auto sh2bf = obs.shell2bf();

        std::vector<double> G_threads(nthreads * nbf * nbf, 0);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1);

            for (size_t s2 = 0; s2 <= s1; s2++) {
                auto bf2_first = sh2bf.at(s2);

                for (size_t s3 = 0; s3 <= s1; s3++) {
                    auto bf3_first = sh2bf.at(s3);

                    for (size_t s4 = 0; s4 <= ((s1 == s3) ? s2 : s3); s4++) {
                        int id = omp_get_thread_num(); int idx = 0; auto bf4_first = sh2bf.at(s4);

                        double s12_deg = (s1 == s2) ? 1 : 2;
                        double s34_deg = (s3 == s4) ? 1 : 2;

                        double s12_34_deg = (s1 == s3 && s2 == s4) ? 1 : 2;

                        double s1234_deg = s12_deg * s34_deg * s12_34_deg;

                        engines.at(id).compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

                        const auto& res = engines.at(id).results();

                        if (res.at(0) == nullptr) continue;

                        for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                            size_t bf1 = f1 + bf1_first;

                            for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                                size_t bf2 = f2 + bf2_first;

                                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) {
                                    size_t bf3 = f3 + bf3_first;

                                    for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                                        size_t bf4 = f4 + bf4_first;

                                        double val = res[0][idx];

                                        double val_deg = val * s1234_deg;

                                        G_threads[id * nbf * nbf + bf1 * nbf + bf2] += 0.5 * P[bf3 * nbf + bf4] * val_deg;
                                        G_threads[id * nbf * nbf + bf3 * nbf + bf4] += 0.5 * P[bf1 * nbf + bf2] * val_deg;

                                        if (exch_factor != 0) {
                                            double k_val = 0.25 * exch_factor * val_deg;

                                            G_threads[id * nbf * nbf + bf1 * nbf + bf3] -= k_val * P[bf2 * nbf + bf4];
                                            G_threads[id * nbf * nbf + bf2 * nbf + bf4] -= k_val * P[bf1 * nbf + bf3];
                                            G_threads[id * nbf * nbf + bf1 * nbf + bf4] -= k_val * P[bf2 * nbf + bf3];
                                            G_threads[id * nbf * nbf + bf2 * nbf + bf3] -= k_val * P[bf1 * nbf + bf4];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        std::vector<double> G(nbf * nbf, 0);

        for (size_t t = 0; t < nthreads; t++) {
            for (size_t idx = 0; idx < nbf * nbf; idx++) {
                G[idx] += G_threads[t * nbf * nbf + idx];
            }
        }

        for (size_t i = 0; i < nbf; i++) {
            for (size_t j = 0; j < nbf; j++) {
                double g_val = 0.5 * (G[i * nbf + j] + G[j * nbf + i]);

                F[i * nbf + j] += g_val;
            }
        }
    }

    /// Computes four-center two-electron electron repulsion integrals over contracted basis functions.
    void libint_coulomb(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        twoelec(I, engine, sys->obs, nthreads); libint2::finalize();
    }

    /// Computes two-center two-electron Coulomb metric integrals over auxiliary basis functions.
    void libint_coulomb_2c(double *J, SystemData *sys, const char *aux_basis, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        BasisSet aux(sys->atoms, load_basis(aux_basis));

        size_t max_prim = aux.max_nprim();
        size_t max_l    = aux.max_l(    );

        Engine engine(Operator::coulomb, max_prim, max_l, 0, 1e-14, default_params(Operator::coulomb), BraKet::xs_xs);

        twoelec_2c(J, engine, aux, nthreads); libint2::finalize();
    }

    /// Computes three-center two-electron Coulomb integrals over orbital and auxiliary bases.
    void libint_coulomb_3c(double *I, SystemData *sys, const char *aux_basis, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        BasisSet aux(sys->atoms, load_basis(aux_basis));

        size_t max_prim = std::max(sys->obs.max_nprim(), aux.max_nprim());
        size_t max_l    = std::max(sys->obs.max_l(    ), aux.max_l(    ));

        Engine engine(Operator::coulomb, max_prim, max_l, 0, 1e-14, default_params(Operator::coulomb), BraKet::xx_xs);

        twoelec_3c(I, engine, sys->obs, aux, nthreads); libint2::finalize();
    }

    /// Computes the generalized Hartree-Fock two-electron Fock matrix from the density matrix.
    void libint_fock_ghf(double *F, const double *P, double exch_factor, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        twoelec_fock_ghf(F, P, exch_factor, engine, sys->obs, nthreads); libint2::finalize();
    }

    /// Computes the restricted Hartree-Fock two-electron Fock matrix from the density matrix.
    void libint_fock_rhf(double *F, const double *P, double exch_factor, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        twoelec_fock_rhf(F, P, exch_factor, engine, sys->obs, nthreads); libint2::finalize();
    }

    /// Computes one-electron kinetic energy integrals over contracted basis functions.
    void libint_kinetic(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::kinetic, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        oneelec(I, engine, sys->obs, nthreads); libint2::finalize();
    }

    /// Computes one-electron nuclear attraction integrals over contracted basis functions.
    void libint_nuclear(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::nuclear, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        engine.set_params(make_point_charges(sys->atoms));

        oneelec(I, engine, sys->obs, nthreads); libint2::finalize();
    }

    /// Computes one-electron overlap integrals between contracted basis functions.
    void libint_overlap(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::overlap, sys->obs.max_nprim(), sys->obs.max_l(), 0, 1e-14);

        oneelec(I, engine, sys->obs, nthreads); libint2::finalize();
    }

    /// Computes the overlap integral matrix between basis sets of two distinct molecular systems.
    void libint_overlap_2sys(double *I, SystemData *sys1, SystemData *sys2, size_t nthreads) {
        if (!sys1 || !sys2) return; libint2::initialize();

        size_t max_prim = std::max(sys1->obs.max_nprim(), sys2->obs.max_nprim());

        int max_l = std::max(sys1->obs.max_l(), sys2->obs.max_l());

        Engine engine(Operator::overlap, max_prim, max_l, 0, 1e-14);

        oneelec_2sys(I, engine, sys1->obs, sys2->obs, nthreads); libint2::finalize();
    }
}

extern "C" {
    using namespace libint2;

    /// Evaluates first geometric derivatives of one-electron integrals with respect to nuclei.
    void oneelec_deriv(double *I, libint2::Engine &engine, const BasisSet &obs, const std::vector<Atom> &atoms, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine); bool is_nuclear = engine.oper() == Operator::nuclear;

        size_t nbf = obs   .nbf(); auto sh2bf = obs  .shell2bf(     );
        size_t nat = atoms.size(); auto sh2at = obs.shell2atom(atoms);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1); size_t atom1 = sh2at[s1];

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                int id = omp_get_thread_num(); int idx = 0; auto bf2_first = sh2bf.at(s2); size_t atom2 = sh2at[s2];

                engines.at(id).compute(obs.at(s1), obs.at(s2));

                const auto& res = engines.at(id).results();

                if (res.at(0) == nullptr) continue;

                for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                    size_t bf1 = f1 + bf1_first;

                    for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++, idx++) {
                        size_t bf2 = f2 + bf2_first;

                        for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                            double val = 0;

                            if (is_nuclear) {
                                val += res.at(6 + 3 * c + d)[idx];
                            }

                            if (atom1 == c) val += res.at(d + 0)[idx];
                            if (atom2 == c) val += res.at(d + 3)[idx];

                            I[(3 * c + d) * nbf * nbf + bf1 * nbf + bf2] = val;

                            if (bf1 != bf2) {
                                I[(3 * c + d) * nbf * nbf + bf2 * nbf + bf1] = val;
                            }
                        }
                    }
                }
            }
        }
    }

    /// Evaluates first geometric derivatives of four-center two-electron Coulomb integrals.
    void twoelec_deriv(double *I, libint2::Engine &engine, const BasisSet &obs, const std::vector<Atom> &atoms, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine);

        size_t nbf = obs   .nbf(); auto sh2bf = obs  .shell2bf(     );
        size_t nat = atoms.size(); auto sh2at = obs.shell2atom(atoms);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1); size_t atom1 = sh2at[s1];

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                auto bf2_first = sh2bf.at(s2); size_t atom2 = sh2at[s2];

                for (size_t s3 = s1; s3 < obs.size(); s3++) {
                    auto bf3_first = sh2bf.at(s3); size_t atom3 = sh2at[s3];

                    for (size_t s4 = (s1 == s3 ? s2 : s3); s4 < obs.size(); s4++) {
                        int id = omp_get_thread_num(); int idx = 0; auto bf4_first = sh2bf.at(s4); size_t atom4 = sh2at[s4];

                        engines.at(id).compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

                        const auto& res = engines.at(id).results();

                        if (res.at(0) == nullptr) continue;

                        auto apply = [&](size_t p, size_t q, size_t r, size_t s) {
                            size_t base_idx = p * nbf * nbf * nbf + q * nbf * nbf + r * nbf + s;

                            for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                                double val = 0;

                                if (atom1 == c) val += res.at(d + 0)[idx];
                                if (atom2 == c) val += res.at(d + 3)[idx];
                                if (atom3 == c) val += res.at(d + 6)[idx];
                                if (atom4 == c) val += res.at(d + 9)[idx];

                                I[(3 * c + d) * nbf * nbf * nbf * nbf + base_idx] = val;
                            }
                        };

                        for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                            size_t bf1 = f1 + bf1_first;

                            for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                                size_t bf2 = f2 + bf2_first;

                                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) {
                                    size_t bf3 = f3 + bf3_first;

                                    for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                                        size_t bf4 = f4 + bf4_first;

                                        apply(bf1, bf3, bf2, bf4);

                                        if (bf3 != bf4) {
                                            apply(bf1, bf4, bf2, bf3);
                                        }

                                        if (bf1 != bf2) {
                                            apply(bf2, bf3, bf1, bf4);
                                        }

                                        if (bf1 != bf2 && bf3 != bf4) {
                                            apply(bf2, bf4, bf1, bf3);
                                        }

                                        if (!(bf1 == bf3 && bf2 == bf4) && !(bf1 == bf4 && bf2 == bf3)) {
                                            apply(bf3, bf1, bf4, bf2);

                                            if (bf3 != bf4) {
                                                apply(bf4, bf1, bf3, bf2);
                                            }

                                            if (bf1 != bf2) {
                                                apply(bf3, bf2, bf4, bf1);
                                            }

                                            if (bf1 != bf2 && bf3 != bf4) {
                                                apply(bf4, bf2, bf3, bf1);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Evaluates first geometric derivatives of two-center two-electron Coulomb metric integrals.
    void twoelec_2c_deriv(double *I, libint2::Engine &engine, const BasisSet &aux, const std::vector<Atom> &atoms, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine);

        size_t naux = aux.nbf(); auto sh2bf = aux.shell2bf();
        size_t nat = atoms.size(); auto sh2at = aux.shell2atom(atoms);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < aux.size(); s1++) {
            auto bf1_first = sh2bf.at(s1); size_t atom1 = sh2at[s1];

            for (size_t s2 = s1; s2 < aux.size(); s2++) {
                int id = omp_get_thread_num(); auto bf2_first = sh2bf.at(s2); size_t atom2 = sh2at[s2];

                engines.at(id).compute(aux.at(s1), aux.at(s2));

                const auto& res = engines.at(id).results();

                if (res.at(0) == nullptr) continue;

                int idx = 0;

                for (size_t f1 = 0; f1 < aux.at(s1).size(); f1++) {
                    size_t bf1 = f1 + bf1_first;

                    for (size_t f2 = 0; f2 < aux.at(s2).size(); f2++, idx++) {
                        size_t bf2 = f2 + bf2_first;

                        for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                            double val = 0;

                            if (atom1 == c) val += res.at(d + 0)[idx];
                            if (atom2 == c) val += res.at(d + 3)[idx];

                            I[(3 * c + d) * naux * naux + bf1 * naux + bf2] = val;
                            I[(3 * c + d) * naux * naux + bf2 * naux + bf1] = val;
                        }
                    }
                }
            }
        }
    }

    /// Evaluates first geometric derivatives of three-center two-electron Coulomb integrals.
    void twoelec_3c_deriv(double *I, libint2::Engine &engine, const BasisSet &obs, const BasisSet &aux, const std::vector<Atom> &atoms, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine);

        size_t nbf = obs.nbf(); size_t naux = aux.nbf();
        size_t nat = atoms.size();

        auto obs_sh2bf = obs.shell2bf(); auto aux_sh2bf = aux.shell2bf();
        auto obs_sh2at = obs.shell2atom(atoms); auto aux_sh2at = aux.shell2atom(atoms);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < aux.size(); s1++) {
            auto bf1_first = aux_sh2bf.at(s1); size_t atom1 = aux_sh2at[s1];

            for (size_t s2 = 0; s2 < obs.size(); s2++) {
                auto bf2_first = obs_sh2bf.at(s2); size_t atom2 = obs_sh2at[s2];

                for (size_t s3 = s2; s3 < obs.size(); s3++) {
                    int id = omp_get_thread_num(); auto bf3_first = obs_sh2bf.at(s3); size_t atom3 = obs_sh2at[s3];

                    engines.at(id).compute(aux.at(s1), obs.at(s2), obs.at(s3));

                    const auto& res = engines.at(id).results();

                    if (res.at(0) == nullptr) continue;

                    int idx = 0;

                    for (size_t f1 = 0; f1 < aux.at(s1).size(); f1++) {
                        size_t bf1 = f1 + bf1_first;

                        for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                            size_t bf2 = f2 + bf2_first;

                            for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++, idx++) {
                                size_t bf3 = f3 + bf3_first;

                                for (size_t c = 0; c < nat; c++) for (size_t d = 0; d < 3; d++) {
                                    double val = 0;

                                    if (atom1 == c) val += res.at(d + 0)[idx];
                                    if (atom2 == c) val += res.at(d + 3)[idx];
                                    if (atom3 == c) val += res.at(d + 6)[idx];

                                    I[(3 * c + d) * nbf * nbf * naux + bf2 * nbf * naux + bf3 * naux + bf1] = val;
                                    I[(3 * c + d) * nbf * nbf * naux + bf3 * nbf * naux + bf2 * naux + bf1] = val;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Evaluates generalized Hartree-Fock two-electron energy gradient contributions.
    void twoelec_gradient_ghf(double *G, const double *P, double exch_factor, libint2::Engine &engine, const BasisSet &obs, const std::vector<Atom> &atoms, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine);

        size_t nbf = obs   .nbf(); auto sh2bf = obs  .shell2bf(     );
        size_t nat = atoms.size(); auto sh2at = obs.shell2atom(atoms);

        size_t nsp = 2 * nbf; std::vector<double> P_tot(nbf * nbf, 0);

        std::vector<double> P_aa(nbf * nbf, 0);
        std::vector<double> P_bb(nbf * nbf, 0);
        std::vector<double> P_ab(nbf * nbf, 0);
        std::vector<double> P_ba(nbf * nbf, 0);

        for (size_t i = 0; i < nbf; i++) {
            for (size_t j = 0; j < nbf; j++) {
                double aa = P[(i + 0 * nbf) * nsp + (j + 0 * nbf)];
                double bb = P[(i + 1 * nbf) * nsp + (j + 1 * nbf)];
                double ab = P[(i + 0 * nbf) * nsp + (j + 1 * nbf)];
                double ba = P[(i + 1 * nbf) * nsp + (j + 0 * nbf)];

                P_aa[i * nbf + j] = aa;
                P_bb[i * nbf + j] = bb;
                P_ab[i * nbf + j] = ab;
                P_ba[i * nbf + j] = ba;

                P_tot[i * nbf + j] = aa + bb;
            }
        }

        std::vector<double> G_threads(nthreads * nat * 3, 0);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1); size_t atom1 = sh2at[s1];

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                auto bf2_first = sh2bf.at(s2); size_t atom2 = sh2at[s2];

                for (size_t s3 = s1; s3 < obs.size(); s3++) {
                    auto bf3_first = sh2bf.at(s3); size_t atom3 = sh2at[s3];

                    for (size_t s4 = (s1 == s3 ? s2 : s3); s4 < obs.size(); s4++) {
                        int id = omp_get_thread_num(); int idx = 0; auto bf4_first = sh2bf.at(s4); size_t atom4 = sh2at[s4];

                        engines.at(id).compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

                        const auto& res = engines.at(id).results();

                        if (res.at(0) == nullptr) continue;

                        for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                            size_t bf1 = f1 + bf1_first;

                            for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                                size_t bf2 = f2 + bf2_first;

                                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) {
                                    size_t bf3 = f3 + bf3_first;

                                    for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                                        size_t bf4 = f4 + bf4_first;

                                        if (s1 == s2 && bf1 > bf2) continue;
                                        if (s3 == s4 && bf3 > bf4) continue;

                                        if (s1 == s3 && s2 == s4 && (bf1 > bf3 || (bf1 == bf3 && bf2 > bf4))) continue;

                                        double total_D = 0;

                                        auto add_D = [&](size_t u, size_t v, size_t w, size_t x) {
                                            double coul = 0.5 * P_tot[u * nbf + w] * P_tot[v * nbf + x];

                                            double ec1 = P_aa[u * nbf + v] * P_aa[w * nbf + x];
                                            double ec2 = P_bb[u * nbf + v] * P_bb[w * nbf + x];
                                            double ec3 = P_ab[u * nbf + v] * P_ab[w * nbf + x];
                                            double ec4 = P_ba[u * nbf + v] * P_ba[w * nbf + x];

                                            double exch = ec1 + ec2 + ec3 + ec4;

                                            total_D += coul - 0.5 * exch_factor * exch;
                                        };

                                        add_D(bf1, bf3, bf2, bf4);

                                        if (bf3 != bf4) {
                                            add_D(bf1, bf4, bf2, bf3);
                                        }

                                        if (bf1 != bf2) {
                                            add_D(bf2, bf3, bf1, bf4);
                                        }

                                        if (bf1 != bf2 && bf3 != bf4) {
                                            add_D(bf2, bf4, bf1, bf3);
                                        }

                                        if (!(bf1 == bf3 && bf2 == bf4) && !(bf1 == bf4 && bf2 == bf3)) {
                                            add_D(bf3, bf1, bf4, bf2);

                                            if (bf3 != bf4) {
                                                add_D(bf4, bf1, bf3, bf2);
                                            }

                                            if (bf1 != bf2) {
                                                add_D(bf3, bf2, bf4, bf1);
                                            }

                                            if (bf1 != bf2 && bf3 != bf4) {
                                                add_D(bf4, bf2, bf3, bf1);
                                            }
                                        }

                                        if (std::abs(total_D) < 1e-15) continue;

                                        for (size_t d = 0; d < 3; d++) {
                                            G_threads[id * nat * 3 + atom1 * 3 + d] += res.at(d + 0)[idx] * total_D;
                                            G_threads[id * nat * 3 + atom2 * 3 + d] += res.at(d + 3)[idx] * total_D;
                                            G_threads[id * nat * 3 + atom3 * 3 + d] += res.at(d + 6)[idx] * total_D;
                                            G_threads[id * nat * 3 + atom4 * 3 + d] += res.at(d + 9)[idx] * total_D;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        for (size_t t = 0; t < nthreads; t++) {
            for (size_t idx = 0; idx < nat * 3; idx++) {
                G[idx] += G_threads[t * nat * 3 + idx];
            }
        }
    }

    /// Evaluates restricted Hartree-Fock two-electron energy gradient contributions.
    void twoelec_gradient_rhf(double *G, const double *P, double exch_factor, libint2::Engine &engine, const BasisSet &obs, const std::vector<Atom> &atoms, size_t nthreads) {
        nthreads = std::max<size_t>(1, nthreads);

        #ifndef _OPENMP
        nthreads = 1;
        #endif

        std::vector<Engine> engines(nthreads, engine);

        size_t nbf = obs   .nbf(); auto sh2bf = obs  .shell2bf(     );
        size_t nat = atoms.size(); auto sh2at = obs.shell2atom(atoms);

        std::vector<double> G_threads(nthreads * nat * 3, 0);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
        #endif
        for (size_t s1 = 0; s1 < obs.size(); s1++) {
            auto bf1_first = sh2bf.at(s1); size_t atom1 = sh2at[s1];

            for (size_t s2 = s1; s2 < obs.size(); s2++) {
                auto bf2_first = sh2bf.at(s2); size_t atom2 = sh2at[s2];

                for (size_t s3 = s1; s3 < obs.size(); s3++) {
                    auto bf3_first = sh2bf.at(s3); size_t atom3 = sh2at[s3];

                    for (size_t s4 = (s1 == s3 ? s2 : s3); s4 < obs.size(); s4++) {
                        int id = omp_get_thread_num(); int idx = 0; auto bf4_first = sh2bf.at(s4); size_t atom4 = sh2at[s4];

                        engines.at(id).compute(obs.at(s1), obs.at(s2), obs.at(s3), obs.at(s4));

                        const auto& res = engines.at(id).results();

                        if (res.at(0) == nullptr) continue;

                        for (size_t f1 = 0; f1 < obs.at(s1).size(); f1++) {
                            size_t bf1 = f1 + bf1_first;

                            for (size_t f2 = 0; f2 < obs.at(s2).size(); f2++) {
                                size_t bf2 = f2 + bf2_first;

                                for (size_t f3 = 0; f3 < obs.at(s3).size(); f3++) {
                                    size_t bf3 = f3 + bf3_first;

                                    for (size_t f4 = 0; f4 < obs.at(s4).size(); f4++, idx++) {
                                        size_t bf4 = f4 + bf4_first;

                                        if (s1 == s2 && bf1 > bf2) continue;
                                        if (s3 == s4 && bf3 > bf4) continue;

                                        if (s1 == s3 && s2 == s4 && (bf1 > bf3 || (bf1 == bf3 && bf2 > bf4))) continue;

                                        double total_D = 0;

                                        auto add_D = [&](size_t u, size_t v, size_t w, size_t x) {
                                            total_D += 0.5 * P[u * nbf + w] * P[v * nbf + x] - 0.5 * exch_factor * P[u * nbf + v] * P[w * nbf + x];
                                        };

                                        add_D(bf1, bf3, bf2, bf4);

                                        if (bf3 != bf4) {
                                            add_D(bf1, bf4, bf2, bf3);
                                        }

                                        if (bf1 != bf2) {
                                            add_D(bf2, bf3, bf1, bf4);
                                        }

                                        if (bf1 != bf2 && bf3 != bf4) {
                                            add_D(bf2, bf4, bf1, bf3);
                                        }

                                        if (!(bf1 == bf3 && bf2 == bf4) && !(bf1 == bf4 && bf2 == bf3)) {
                                            add_D(bf3, bf1, bf4, bf2);

                                            if (bf3 != bf4) {
                                                add_D(bf4, bf1, bf3, bf2);
                                            }

                                            if (bf1 != bf2) {
                                                add_D(bf3, bf2, bf4, bf1);
                                            }

                                            if (bf1 != bf2 && bf3 != bf4) {
                                                add_D(bf4, bf2, bf3, bf1);
                                            }
                                        }

                                        if (std::abs(total_D) < 1e-15) continue;

                                        for (size_t d = 0; d < 3; d++) {
                                            G_threads[id * nat * 3 + atom1 * 3 + d] += res.at(d + 0)[idx] * total_D;
                                            G_threads[id * nat * 3 + atom2 * 3 + d] += res.at(d + 3)[idx] * total_D;
                                            G_threads[id * nat * 3 + atom3 * 3 + d] += res.at(d + 6)[idx] * total_D;
                                            G_threads[id * nat * 3 + atom4 * 3 + d] += res.at(d + 9)[idx] * total_D;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        for (size_t t = 0; t < nthreads; t++) {
            for (size_t idx = 0; idx < nat * 3; idx++) {
                G[idx] += G_threads[t * nat * 3 + idx];
            }
        }
    }

    /// Computes the generalized Hartree-Fock two-electron energy gradient with respect to nuclear coordinates.
    void libint_coulomb_gradient_ghf(double *G, const double *P, double exch_factor, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        twoelec_gradient_ghf(G, P, exch_factor, engine, sys->obs, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes the restricted Hartree-Fock two-electron energy gradient with respect to nuclear coordinates.
    void libint_coulomb_gradient_rhf(double *G, const double *P, double exch_factor, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        twoelec_gradient_rhf(G, P, exch_factor, engine, sys->obs, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes first geometric derivatives of four-center two-electron Coulomb repulsion integrals.
    void libint_coulomb_deriv(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::coulomb, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        twoelec_deriv(I, engine, sys->obs, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes first geometric derivatives of two-center two-electron Coulomb metric integrals.
    void libint_coulomb_2c_deriv(double *I, SystemData *sys, const char *aux_basis, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        BasisSet aux(sys->atoms, load_basis(aux_basis));

        Engine engine(Operator::coulomb, aux.max_nprim(), aux.max_l(), 1, 1e-14, default_params(Operator::coulomb), BraKet::xs_xs);

        twoelec_2c_deriv(I, engine, aux, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes first geometric derivatives of three-center two-electron Coulomb integrals.
    void libint_coulomb_3c_deriv(double *I, SystemData *sys, const char *aux_basis, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        BasisSet aux(sys->atoms, load_basis(aux_basis));

        size_t max_prim = std::max(sys->obs.max_nprim(), aux.max_nprim());
        size_t max_l    = std::max(sys->obs.max_l(    ), aux.max_l(    ));

        Engine engine(Operator::coulomb, max_prim, max_l, 1, 1e-14,
                      default_params(Operator::coulomb), BraKet::xs_xx);

        twoelec_3c_deriv(I, engine, sys->obs, aux, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes first geometric derivatives of one-electron kinetic energy integrals.
    void libint_kinetic_deriv(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::kinetic, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        oneelec_deriv(I, engine, sys->obs, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes first geometric derivatives of one-electron overlap integrals.
    void libint_overlap_deriv(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::overlap, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        oneelec_deriv(I, engine, sys->obs, sys->atoms, nthreads); libint2::finalize();
    }

    /// Computes first geometric derivatives of one-electron nuclear attraction integrals.
    void libint_nuclear_deriv(double *I, SystemData *sys, size_t nthreads) {
        if (!sys) return; libint2::initialize();

        Engine engine(Operator::nuclear, sys->obs.max_nprim(), sys->obs.max_l(), 1, 1e-14);

        engine.set_params(make_point_charges(sys->atoms));

        oneelec_deriv(I, engine, sys->obs, sys->atoms, nthreads); libint2::finalize();
    }
}

extern "C" {
    using namespace libint2; using namespace libint2::solidharmonics;

    /// Evaluates molecular orbital basis function amplitudes at a Cartesian spatial coordinate.
    void libint_evaluate_basis_v(double *phi, double x, double y, double z, SystemData *sys) {
        if (!sys) return;

        size_t bf_idx = 0; int max_nprim = sys->obs.max_nprim();

        thread_local std::vector<double> px, py, pz;

        px.resize(sys->obs.max_l() + 1);
        py.resize(sys->obs.max_l() + 1);
        pz.resize(sys->obs.max_l() + 1);

        int max_ncart = (sys->obs.max_l() + 1) * (sys->obs.max_l() + 2) / 2;

        thread_local std::vector<double> exp_vals, crt_vals;

        exp_vals.resize(max_nprim);
        crt_vals.resize(max_ncart);

        for (const auto& shell : sys->obs) {
            double dx = x - shell.O[0];
            double dy = y - shell.O[1];
            double dz = z - shell.O[2];

            double r2 = dx * dx + dy * dy + dz * dz;

            for (size_t i = 0; i < shell.alpha.size(); i++) {
                exp_vals[i] = std::exp(-shell.alpha[i] * r2);
            }

            for (size_t i = 0; i < shell.contr.size(); i++) {
                int L = shell.contr[i].l; double sum = 0;

                for (size_t j = 0; j < shell.alpha.size(); j++) {
                    sum += shell.contr[i].coeff[j] * exp_vals[j];
                }

                px[0] = 1; py[0] = 1; pz[0] = 1;

                for (int j = 1; j <= L; j++) {
                    px[j] = px[j - 1] * dx;
                    py[j] = py[j - 1] * dy;
                    pz[j] = pz[j - 1] * dz;
                }

                for (int j = L, c = 0; j >= 0; j--) for (int k = L - j; k >= 0; k--) {
                    crt_vals[c++] = sum * px[j] * py[k] * pz[L - j - k];
                }

                if (shell.contr[i].pure) {
                    const auto& coefs = SolidHarmonicsCoefficients<double>::instance(L);

                    for (int j = 0; j < 2 * L + 1; j++) {
                        double val = 0;

                        for (unsigned int k = 0; k < coefs.nnz(j); k++) {
                            val += coefs.row_values(j)[k] * crt_vals[coefs.row_idx(j)[k]];
                        }

                        phi[bf_idx++] = val;
                    }
                }

                else for (int j = 0; j < (L + 1) * (L + 2) / 2; j++) {
                    phi[bf_idx++] = crt_vals[j];
                }
            }
        }
    }

    /// Evaluates contracted basis functions on a YZ grid plane by factorizing primitive Gaussians into tabulated x, y, z exponentials.
    void libint_evaluate_basis_plane(double *phi, double x, double y0, double z0, double step, size_t ny, size_t nz, SystemData *sys, size_t nthreads) {
        if (!sys || ny == 0 || nz == 0) return;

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

                double r_z = std::sqrt(r_cut2[s] - r_xy2);

                long iz0 = std::max<long>(0, static_cast<long>(std::floor((sh.O[2] - r_z - z0) * inv_step)));

                long iz1 = std::min<long>(static_cast<long>(nz), static_cast<long>(std::ceil((sh.O[2] + r_z - z0) * inv_step)) + 1);

                px[0] = 1.0; py[0] = 1.0; pz[0] = 1.0;

                for (int l = 1; l <= max_l; l++) { px[l] = px[l - 1] * dx; py[l] = py[l - 1] * dy; }

                const double *ex_s = ex.data() + prim_off[s], *ey_s = ey.data() + iy * np + prim_off[s];

                for (const auto& contr : sh.contr) {
                    int L = contr.l, nbf_c = contr.pure ? (2 * L + 1) : ((L + 1) * (L + 2) / 2);

                    const auto *coefs = contr.pure ? &SolidHarmonicsCoefficients<double>::instance(L) : nullptr;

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
    }

    /// Evaluates basis function amplitudes and spatial gradient components at a Cartesian coordinate.
    void libint_evaluate_basis_vg(double *phi, double *dphi_dx, double *dphi_dy, double *dphi_dz, double x, double y, double z, SystemData *sys) {
        if (!sys) return;

        size_t bf_idx = 0; int max_nprim = sys->obs.max_nprim();

        thread_local std::vector<double> px, py, pz;

        px.resize(sys->obs.max_l() + 1);
        py.resize(sys->obs.max_l() + 1);
        pz.resize(sys->obs.max_l() + 1);

        int max_ncart = (sys->obs.max_l() + 1) * (sys->obs.max_l() + 2) / 2;

        thread_local std::vector<double> exp_vals, crt_vals, crt_dx, crt_dy, crt_dz;

        exp_vals.resize(max_nprim);
        crt_vals.resize(max_ncart);

        crt_dx.resize(max_ncart);
        crt_dy.resize(max_ncart);
        crt_dz.resize(max_ncart);

        for (const auto& shell : sys->obs) {
            double dx = x - shell.O[0];
            double dy = y - shell.O[1];
            double dz = z - shell.O[2];

            double r2 = dx * dx + dy * dy + dz * dz;

            for (size_t j = 0; j < shell.alpha.size(); j++) {
                exp_vals[j] = std::exp(-shell.alpha[j] * r2);
            }

            for (size_t i = 0; i < shell.contr.size(); i++) {
                int L = shell.contr[i].l; double sum = 0; double sum_alpha = 0;

                for (size_t j = 0; j < shell.alpha.size(); j++) {
                    double term = shell.contr[i].coeff[j] * exp_vals[j];

                    sum += term; sum_alpha += term * shell.alpha[j];
                }

                double dS_dx = -2 * dx * sum_alpha;
                double dS_dy = -2 * dy * sum_alpha;
                double dS_dz = -2 * dz * sum_alpha;

                px[0] = 1; py[0] = 1; pz[0] = 1;

                for (int j = 1; j <= L; j++) {
                    px[j] = px[j - 1] * dx;
                    py[j] = py[j - 1] * dy;
                    pz[j] = pz[j - 1] * dz;
                }

                for (int j = L, c = 0; j >= 0; j--) for (int k = L - j; k >= 0; k--) {
                    int l = L - j - k; double S_px_py_pz = px[j] * py[k] * pz[l];

                    crt_vals[c] = sum * S_px_py_pz;

                    crt_dx[c  ] = dS_dx * S_px_py_pz + (j > 0 ? sum * j * px[j - 1] * py[k] * pz[l] : 0);
                    crt_dy[c  ] = dS_dy * S_px_py_pz + (k > 0 ? sum * px[j] * k * py[k - 1] * pz[l] : 0);
                    crt_dz[c++] = dS_dz * S_px_py_pz + (l > 0 ? sum * px[j] * py[k] * l * pz[l - 1] : 0);
                }

                if (shell.contr[i].pure) {
                    const auto& coefs = SolidHarmonicsCoefficients<double>::instance(L);

                    for (int j = 0; j < 2 * L + 1; j++) {
                        double val = 0; double val_x = 0; double val_y = 0; double val_z = 0;

                        for (unsigned int k = 0; k < coefs.nnz(j); k++) {
                            double coef = coefs.row_values(j)[k];

                            val += coef * crt_vals[coefs.row_idx(j)[k]];

                            val_x += coef * crt_dx[coefs.row_idx(j)[k]];
                            val_y += coef * crt_dy[coefs.row_idx(j)[k]];
                            val_z += coef * crt_dz[coefs.row_idx(j)[k]];
                        }

                        phi[bf_idx] = val;

                        dphi_dx[bf_idx  ] = val_x;
                        dphi_dy[bf_idx  ] = val_y;
                        dphi_dz[bf_idx++] = val_z;
                    }
                }

                else {
                    for (int j = 0; j < (L + 1) * (L + 2) / 2; j++) {
                        phi[bf_idx] = crt_vals[j];

                        dphi_dx[bf_idx  ] = crt_dx[j];
                        dphi_dy[bf_idx  ] = crt_dy[j];
                        dphi_dz[bf_idx++] = crt_dz[j];
                    }
                }
            }
        }
    }

    /// Evaluates basis function amplitudes, spatial gradients, and Laplacian values at a point.
    void libint_evaluate_basis_vgl(double *phi, double *dphi_dx, double *dphi_dy, double *dphi_dz, double *lapl_phi, double x, double y, double z, SystemData *sys) {
        if (!sys) return;

        size_t bf_idx = 0; int max_nprim = sys->obs.max_nprim();

        thread_local std::vector<double> px, py, pz;

        px.resize(sys->obs.max_l() + 1);
        py.resize(sys->obs.max_l() + 1);
        pz.resize(sys->obs.max_l() + 1);

        int max_ncart = (sys->obs.max_l() + 1) * (sys->obs.max_l() + 2) / 2;

        thread_local std::vector<double> exp_vals, crt_vals, crt_dx, crt_dy, crt_dz, crt_lapl;

        exp_vals.resize(max_nprim);
        crt_vals.resize(max_ncart);

        crt_dx.resize(max_ncart);
        crt_dy.resize(max_ncart);
        crt_dz.resize(max_ncart);

        crt_lapl.resize(max_ncart);

        for (const auto& shell : sys->obs) {
            double dx = x - shell.O[0];
            double dy = y - shell.O[1];
            double dz = z - shell.O[2];

            double r2 = dx * dx + dy * dy + dz * dz;

            for (size_t j = 0; j < shell.alpha.size(); j++) {
                exp_vals[j] = std::exp(-shell.alpha[j] * r2);
            }

            for (size_t i = 0; i < shell.contr.size(); i++) {
                int L = shell.contr[i].l; double sum = 0; double sum_alpha = 0; double sum_alpha2 = 0;

                for (size_t j = 0; j < shell.alpha.size(); j++) {
                    double term = shell.contr[i].coeff[j] * exp_vals[j];

                    double t1 = term * shell.alpha[j]; double t2 = t1 * shell.alpha[j];

                    sum += term; sum_alpha += t1; sum_alpha2 += t2;
                }

                double dS_dx = -2 * dx * sum_alpha;
                double dS_dy = -2 * dy * sum_alpha;
                double dS_dz = -2 * dz * sum_alpha;

                double lapl_S = -6 * sum_alpha + 4 * r2 * sum_alpha2;

                px[0] = 1; py[0] = 1; pz[0] = 1;

                for (int j = 1; j <= L; j++) {
                    px[j] = px[j - 1] * dx;
                    py[j] = py[j - 1] * dy;
                    pz[j] = pz[j - 1] * dz;
                }

                for (int j = L, c = 0; j >= 0; j--) for (int k = L - j; k >= 0; k--) {
                    int l = L - j - k; double S_px_py_pz = px[j] * py[k] * pz[l];

                    crt_vals[c] = sum * S_px_py_pz;

                    crt_dx[c] = dS_dx * S_px_py_pz + (j > 0 ? sum * j * px[j - 1] * py[k] * pz[l] : 0);
                    crt_dy[c] = dS_dy * S_px_py_pz + (k > 0 ? sum * px[j] * k * py[k - 1] * pz[l] : 0);
                    crt_dz[c] = dS_dz * S_px_py_pz + (l > 0 ? sum * px[j] * py[k] * l * pz[l - 1] : 0);

                    double grad_S_dot_grad_X = -2 * L * sum_alpha * S_px_py_pz; double lapl_X = 0;

                    if (j >= 2) lapl_X += j * (j - 1) * px[j - 2] * py[k] * pz[l];
                    if (k >= 2) lapl_X += k * (k - 1) * px[j] * py[k - 2] * pz[l];
                    if (l >= 2) lapl_X += l * (l - 1) * px[j] * py[k] * pz[l - 2];

                    crt_lapl[c++] = lapl_S * S_px_py_pz + 2 * grad_S_dot_grad_X + sum * lapl_X;
                }

                if (shell.contr[i].pure) {
                    const auto& coefs = SolidHarmonicsCoefficients<double>::instance(L);

                    for (int j = 0; j < 2 * L + 1; j++) {
                        double val = 0; double val_x = 0; double val_y = 0; double val_z = 0; double val_lapl = 0;

                        for (unsigned int k = 0; k < coefs.nnz(j); k++) {
                            double coef = coefs.row_values(j)[k];

                            val += coef * crt_vals[coefs.row_idx(j)[k]];

                            val_x += coef * crt_dx[coefs.row_idx(j)[k]];
                            val_y += coef * crt_dy[coefs.row_idx(j)[k]];
                            val_z += coef * crt_dz[coefs.row_idx(j)[k]];

                            val_lapl += coef * crt_lapl[coefs.row_idx(j)[k]];
                        }

                        phi[bf_idx] = val;

                        dphi_dx[bf_idx] = val_x;
                        dphi_dy[bf_idx] = val_y;
                        dphi_dz[bf_idx] = val_z;

                        lapl_phi[bf_idx++] = val_lapl;
                    }
                }

                else {
                    for (int j = 0; j < (L + 1) * (L + 2) / 2; j++) {
                        phi[bf_idx] = crt_vals[j];

                        dphi_dx[bf_idx  ] = crt_dx[j];
                        dphi_dy[bf_idx  ] = crt_dy[j];
                        dphi_dz[bf_idx  ] = crt_dz[j];

                        lapl_phi[bf_idx++] = crt_lapl[j];
                    }
                }
            }
        }
    }
}
