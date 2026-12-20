#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#else
static inline int omp_get_max_threads() { return 1; }
static inline int omp_get_thread_num() { return 0; }
#endif

// Direct Fortran BLAS/LAPACK bindings (column-major)
extern "C" {
    void dgemm_(const char* transa, const char* transb,
                const int* m, const int* n, const int* k,
                const double* alpha, const double* a, const int* lda,
                const double* b, const int* ldb,
                const double* beta, double* c, const int* ldc);
    void dgetrf_(const int* m, const int* n, double* a, const int* lda,
                 int* ipiv, int* info);
    void dgetri_(const int* n, double* a, const int* lda, const int* ipiv,
                 double* work, const int* lwork, int* info);
    void dgeqrf_(const int* m, const int* n, double* a, const int* lda,
                 double* tau, double* work, const int* lwork, int* info);
    void dorgqr_(const int* m, const int* n, const int* k, double* a, const int* lda,
                 const double* tau, double* work, const int* lwork, int* info);
    void dsyev_(const char* jobz, const char* uplo, const int* n,
                double* a, const int* lda, double* w,
                double* work, const int* lwork, int* info);
    void dgemv_(const char* trans, const int* m, const int* n,
                const double* alpha, const double* a, const int* lda,
                const double* x, const int* incx,
                const double* beta, double* y, const int* incy);
}

struct Mat {
    int r = 0, c = 0;
    std::vector<double> d;
    Mat() = default;
    Mat(int r_, int c_, double val = 0.0) : r(r_), c(c_), d(size_t(r_) * c_, val) {}
    inline double& operator()(int i, int j) { return d[size_t(j) * r + i]; }
    inline double operator()(int i, int j) const { return d[size_t(j) * r + i]; }
    static Mat eye(int n) {
        Mat m(n, n, 0.0);
        for (int i = 0; i < n; ++i) m(i, i) = 1.0;
        return m;
    }
    Mat transpose() const {
        Mat res(c, r);
        for (int j = 0; j < c; ++j)
            for (int i = 0; i < r; ++i)
                res(j, i) = (*this)(i, j);
        return res;
    }
};

static inline void gemm(const Mat& A, bool tA, const Mat& B, bool tB, Mat& C, double alpha = 1.0, double beta = 0.0) {
    int m = tA ? A.c : A.r;
    int k = tA ? A.r : A.c;
    int n = tB ? B.r : B.c;
    if (C.r != m || C.c != n) C = Mat(m, n, 0.0);
    if (m == 0 || n == 0 || k == 0) return;
    char ta = tA ? 'T' : 'N';
    char tb = tB ? 'T' : 'N';
    dgemm_(&ta, &tb, &m, &n, &k, &alpha, A.d.data(), &A.r, B.d.data(), &B.r, &beta, C.d.data(), &C.r);
}

static inline Mat matmul(const Mat& A, const Mat& B) {
    Mat C(A.r, B.c, 0.0);
    gemm(A, false, B, false, C, 1.0, 0.0);
    return C;
}

static inline void syev(Mat& A, std::vector<double>& evals) {
    int n = A.r;
    evals.assign(n, 0.0);
    char jobz = 'V', uplo = 'U';
    int lwork = -1, info = 0;
    double wkopt = 0.0;
    dsyev_(&jobz, &uplo, &n, A.d.data(), &n, evals.data(), &wkopt, &lwork, &info);
    lwork = std::max(1, (int)wkopt);
    std::vector<double> work(lwork);
    dsyev_(&jobz, &uplo, &n, A.d.data(), &n, evals.data(), work.data(), &lwork, &info);
    if (info != 0) {
        std::cerr << "dsyev failed with info=" << info << "\n";
        std::exit(1);
    }
}

// Compute inverse and log|det| and sign of det for square matrix A (overwritten with A^-1)
static inline bool inv_and_det(Mat& A, double& logdet, double& sign) {
    int n = A.r;
    if (n == 0) { logdet = 0.0; sign = 1.0; return true; }
    std::vector<int> ipiv(n);
    int info = 0;
    dgetrf_(&n, &n, A.d.data(), &n, ipiv.data(), &info);
    if (info != 0) { logdet = -1e300; sign = 0.0; return false; }
    logdet = 0.0;
    sign = 1.0;
    for (int i = 0; i < n; ++i) {
        double v = A(i, i);
        if (v < 0) sign = -sign;
        if (std::abs(v) < 1e-18) { logdet = -1e300; sign = 0.0; return false; }
        logdet += std::log(std::abs(v));
        if (ipiv[i] != i + 1) sign = -sign;
    }
    int lwork = std::max(1, 4 * n);
    std::vector<double> work(lwork);
    dgetri_(&n, A.d.data(), &n, ipiv.data(), work.data(), &lwork, &info);
    if (info != 0) { logdet = -1e300; sign = 0.0; return false; }
    return true;
}

// QR stabilization of tall-skinny m x n matrix A (m >= n).
// Overwrites A with orthonormal Q, returns log|det(R)| and sign(det(R)).
static inline bool qr_stabilize(Mat& A, double& logdetR, double& signR, Mat* R_out = nullptr) {
    int m = A.r, n = A.c;
    if (n == 0) { logdetR = 0.0; signR = 1.0; return true; }
    std::vector<double> tau(n);
    int lwork = -1, info = 0;
    double wkopt = 0.0;
    dgeqrf_(&m, &n, A.d.data(), &m, tau.data(), &wkopt, &lwork, &info);
    lwork = std::max(1, (int)wkopt);
    std::vector<double> work(lwork);
    dgeqrf_(&m, &n, A.d.data(), &m, tau.data(), work.data(), &lwork, &info);
    if (info != 0) return false;
    logdetR = 0.0; signR = 1.0;
    if (R_out) *R_out = Mat(n, n, 0.0);
    for (int j = 0; j < n; ++j) {
        if (R_out) {
            for (int i = 0; i <= j; ++i) (*R_out)(i, j) = A(i, j);
        }
        double diag = A(j, j);
        if (diag < 0) signR = -signR;
        if (std::abs(diag) < 1e-18) { logdetR = -1e300; signR = 0.0; return false; }
        logdetR += std::log(std::abs(diag));
    }
    dorgqr_(&m, &n, &n, A.d.data(), &m, tau.data(), work.data(), &lwork, &info);
    if (info != 0) return false;
    if (!R_out && signR < 0.0) {
        for (int i = 0; i < m; ++i) A(i, 0) = -A(i, 0);
        signR = 1.0;
    }
    return true;
}

// Multiply diagonal vector diag_v on left of matrix A: A(i,j) *= diag_v[i]
static inline void left_diag_mul(const std::vector<double>& dv, Mat& A) {
    for (int j = 0; j < A.c; ++j) {
        double* col = A.d.data() + size_t(j) * A.r;
        for (int i = 0; i < A.r; ++i) col[i] *= dv[i];
    }
}

enum BCType { BC_CYL = 0, BC_PBC = 1, BC_APBC = 2 };
enum TrialType {
    TRIAL_RHF = 0,
    TRIAL_UHF_P4 = 1,
    TRIAL_UHF_P8 = 2,
    TRIAL_UHF_BEST = 3,
    TRIAL_PBCS = 4,
    TRIAL_STRIPE_PBCS = 5
};

struct Config {
    int Lx = 8, Ly = 4;
    int Nup = 14, Ndn = 14;
    double t = 1.0, tp = -0.25, U = 8.0;
    double dtau = 0.05;
    double ueff = -1.0;
    BCType bc = BC_CYL;
    TrialType trial = TRIAL_UHF_BEST;
    double delta0 = 0.20;
    int n_walkers = 200;
    int n_eq_steps = 120;
    int n_meas_blocks = 8;
    int steps_per_block = 40;
    int bp_steps = 40; // tau_BP = 2.0 at dtau=0.05
    int stab_interval = 5;
    int n_rel_steps = 0; // release constraint steps (0 = skip)
    int seed = 42;
    std::string tag = "run";
    std::string out_json = "";
};

struct Lattice {
    int Lx, Ly, Ns;
    BCType bc;
    double t, tp;
    Mat K;
    Mat expK_half;
    Mat expK_full;
    inline int idx(int x, int y) const { return x * Ly + y; }
    inline int sx(int i) const { return i / Ly; }
    inline int sy(int i) const { return i % Ly; }

    void build() {
        Ns = Lx * Ly;
        K = Mat(Ns, Ns, 0.0);
        auto add_hop = [&](int x, int y, int dx, int dy, double amp) {
            int nx = x + dx, ny = y + dy;
            double phase = 1.0;
            if (bc == BC_CYL) {
                if (nx < 0 || nx >= Lx) return;
            } else if (bc == BC_PBC) {
                if (nx < 0) nx += Lx;
                if (nx >= Lx) nx -= Lx;
            } else { // BC_APBC (APBC-x, PBC-y)
                if (nx < 0) { nx += Lx; phase = -1.0; }
                if (nx >= Lx) { nx -= Lx; phase = -1.0; }
            }
            if (ny < 0) ny += Ly;
            if (ny >= Ly) ny -= Ly;
            int i = idx(x, y), j = idx(nx, ny);
            if (i != j) K(i, j) += -amp * phase;
        };
        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) {
                add_hop(x, y, 1, 0, t);
                add_hop(x, y, -1, 0, t);
                add_hop(x, y, 0, 1, t);
                add_hop(x, y, 0, -1, t);
                add_hop(x, y, 1, 1, tp);
                add_hop(x, y, 1, -1, tp);
                add_hop(x, y, -1, 1, tp);
                add_hop(x, y, -1, -1, tp);
            }
        }
    }

    void build_propagators(double dtau) {
        Mat V = K;
        std::vector<double> ev;
        syev(V, ev);
        expK_half = Mat(Ns, Ns, 0.0);
        expK_full = Mat(Ns, Ns, 0.0);
        Mat Vd_h(Ns, Ns, 0.0), Vd_f(Ns, Ns, 0.0);
        for (int k = 0; k < Ns; ++k) {
            double eh = std::exp(-0.5 * dtau * ev[k]);
            double ef = std::exp(-dtau * ev[k]);
            for (int i = 0; i < Ns; ++i) {
                Vd_h(i, k) = V(i, k) * eh;
                Vd_f(i, k) = V(i, k) * ef;
            }
        }
        gemm(Vd_h, false, V, true, expK_half);
        gemm(Vd_f, false, V, true, expK_full);
    }

    Mat d_wave_matrix(double delta0) const {
        Mat D(Ns, Ns, 0.0);
        auto add_bond = [&](int x, int y, int dx, int dy, double amp) {
            int nx = x + dx, ny = y + dy;
            double phase = 1.0;
            if (bc == BC_CYL) {
                if (nx < 0 || nx >= Lx) return;
            } else if (bc == BC_PBC) {
                if (nx < 0) nx += Lx;
                if (nx >= Lx) nx -= Lx;
            } else {
                if (nx < 0) { nx += Lx; phase = -1.0; }
                if (nx >= Lx) { nx -= Lx; phase = -1.0; }
            }
            if (ny < 0) ny += Ly;
            if (ny >= Ly) ny -= Ly;
            int i = idx(x, y), j = idx(nx, ny);
            if (i != j) D(i, j) += amp * phase;
        };
        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) {
                add_bond(x, y, 1, 0, +delta0);
                add_bond(x, y, -1, 0, +delta0);
                add_bond(x, y, 0, 1, -delta0);
                add_bond(x, y, 0, -1, -delta0);
            }
        }
        return D;
    }

    // 4-bond neighbors around site i: (partner_site, sign_f)
    std::vector<std::vector<std::pair<int, double>>> bonds4;
    std::vector<std::vector<std::pair<int, double>>> bonds2;
    void build_bond_tables() {
        bonds4.assign(Ns, {});
        bonds2.assign(Ns, {});
        auto try_add = [&](std::vector<std::pair<int,double>>& v, int x, int y, int dx, int dy, double f) {
            int nx = x + dx, ny = y + dy;
            if (bc == BC_CYL) {
                if (nx < 0 || nx >= Lx) return;
            } else {
                if (nx < 0) nx += Lx;
                if (nx >= Lx) nx -= Lx;
            }
            if (ny < 0) ny += Ly;
            if (ny >= Ly) ny -= Ly;
            v.push_back({idx(nx, ny), f});
        };
        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) {
                int i = idx(x, y);
                try_add(bonds4[i], x, y, 1, 0, +1.0);
                try_add(bonds4[i], x, y, -1, 0, +1.0);
                try_add(bonds4[i], x, y, 0, 1, -1.0);
                try_add(bonds4[i], x, y, 0, -1, -1.0);
                try_add(bonds2[i], x, y, 1, 0, +1.0);
                try_add(bonds2[i], x, y, 0, 1, -1.0);
            }
        }
    }
};

struct TrialState {
    bool is_pbcs = false;
    Mat phi_up, phi_dn; // Slater trials (Ns x Nup, Ns x Ndn)
    Mat F_pair;         // pBCS pairing matrix (Ns x Ns), symmetric
    double E_trial = 0.0;
    std::string name = "RHF";
    std::vector<double> uhf_nup, uhf_ndn;
};

static TrialState build_rhf(const Lattice& lat, int Nup, int Ndn) {
    TrialState ts;
    ts.is_pbcs = false;
    ts.name = "RHF";
    Mat V = lat.K;
    // Tiny deterministic symmetry breaker only if near-degenerate
    std::vector<double> ev;
    syev(V, ev);
    ts.phi_up = Mat(lat.Ns, Nup);
    ts.phi_dn = Mat(lat.Ns, Ndn);
    for (int j = 0; j < Nup; ++j)
        for (int i = 0; i < lat.Ns; ++i)
            ts.phi_up(i, j) = V(i, j);
    for (int j = 0; j < Ndn; ++j)
        for (int i = 0; i < lat.Ns; ++i)
            ts.phi_dn(i, j) = V(i, j);
    double ek = 0.0;
    for (int j = 0; j < Nup; ++j) ek += ev[j];
    for (int j = 0; j < Ndn; ++j) ek += ev[j];
    ts.E_trial = ek;
    return ts;
}

static TrialState build_uhf_stripe(const Lattice& lat, int Nup, int Ndn, double U, int period) {
    int Ns = lat.Ns;
    std::vector<double> nup(Ns, double(Nup) / Ns), ndn(Ns, double(Ndn) / Ns);
    double delta_h = 1.0 - double(Nup + Ndn) / Ns;
    for (int x = 0; x < lat.Lx; ++x) {
        double phase = 1.0;
        double hprof = 0.0;
        if (period > 0) {
            int p_half = (x / period) % 2;
            phase = (p_half == 0) ? 1.0 : -1.0;
            int xm = x % period;
            // Hole-rich domain wall at x % period == 0 or period-1
            hprof = (xm == 0) ? 1.5 * delta_h : -0.5 * delta_h / std::max(1, period - 1);
            if (xm == 0) phase *= 0.2; // weak moment at wall
        }
        for (int y = 0; y < lat.Ly; ++y) {
            int i = lat.idx(x, y);
            double stag = ((x + y) % 2 == 0) ? 1.0 : -1.0;
            double m = 0.45 * stag * phase;
            double nloc = std::clamp(1.0 - hprof, 0.2, 1.5);
            nup[i] = std::clamp(0.5 * (nloc + m), 0.0, 1.0);
            ndn[i] = std::clamp(0.5 * (nloc - m), 0.0, 1.0);
        }
    }

    Mat phi_u(Ns, Nup), phi_d(Ns, Ndn);
    double E_tot = 0.0;
    const double mix = 0.35;
    for (int it = 0; it < 250; ++it) {
        Mat Hu = lat.K, Hd = lat.K;
        for (int i = 0; i < Ns; ++i) {
            Hu(i, i) += U * ndn[i];
            Hd(i, i) += U * nup[i];
        }
        std::vector<double> evu, evd;
        syev(Hu, evu);
        syev(Hd, evd);
        std::vector<double> nup_new(Ns, 0.0), ndn_new(Ns, 0.0);
        for (int j = 0; j < Nup; ++j) {
            for (int i = 0; i < Ns; ++i) {
                phi_u(i, j) = Hu(i, j);
                nup_new[i] += Hu(i, j) * Hu(i, j);
            }
        }
        for (int j = 0; j < Ndn; ++j) {
            for (int i = 0; i < Ns; ++i) {
                phi_d(i, j) = Hd(i, j);
                ndn_new[i] += Hd(i, j) * Hd(i, j);
            }
        }
        double diff = 0.0, double_occ = 0.0;
        for (int i = 0; i < Ns; ++i) {
            diff = std::max(diff, std::abs(nup_new[i] - nup[i]));
            diff = std::max(diff, std::abs(ndn_new[i] - ndn[i]));
            nup[i] = (1.0 - mix) * nup[i] + mix * nup_new[i];
            ndn[i] = (1.0 - mix) * ndn[i] + mix * ndn_new[i];
            double_occ += nup_new[i] * ndn_new[i];
        }
        double e_sum = 0.0;
        for (int j = 0; j < Nup; ++j) e_sum += evu[j];
        for (int j = 0; j < Ndn; ++j) e_sum += evd[j];
        // Subtract double-counted interaction energy
        double dc = 0.0;
        for (int i = 0; i < Ns; ++i) dc += U * (nup_new[i] * ndn[i] + ndn_new[i] * nup[i]);
        E_tot = e_sum - dc + U * double_occ;
        if (diff < 1e-8) break;
    }

    // Recompute exact energy of final Slater determinants
    Mat Gu(Ns, Ns, 0.0), Gd(Ns, Ns, 0.0);
    gemm(phi_u, false, phi_u, true, Gu);
    gemm(phi_d, false, phi_d, true, Gd);
    double ekin = 0.0, epot = 0.0;
    for (int j = 0; j < Ns; ++j)
        for (int i = 0; i < Ns; ++i)
            ekin += lat.K(i, j) * (Gu(i, j) + Gd(i, j));
    for (int i = 0; i < Ns; ++i) epot += U * Gu(i, i) * Gd(i, i);

    TrialState ts;
    ts.is_pbcs = false;
    ts.phi_up = phi_u;
    ts.phi_dn = phi_d;
    ts.E_trial = ekin + epot;
    ts.uhf_nup = nup;
    ts.uhf_ndn = ndn;
    ts.name = (period == 4) ? "UHF_P4" : (period == 8 ? "UHF_P8" : "UHF_AFM");
    return ts;
}

static TrialState build_pbcs(const Lattice& lat, int Np, double U, double delta0, const TrialState* stripe_base) {
    int Ns = lat.Ns;
    Mat H0 = lat.K;
    if (stripe_base) {
        for (int i = 0; i < Ns; ++i) {
            // Spin-symmetric Hartree potential for spin-singlet BdG reference
            H0(i, i) += 0.5 * U * (stripe_base->uhf_nup[i] + stripe_base->uhf_ndn[i]);
        }
    }
    // Find chemical potential mu placing Np pairs below E_F
    Mat Hcopy = H0;
    std::vector<double> ev;
    syev(Hcopy, ev);
    double mu = 0.5 * (ev[std::max(0, Np - 1)] + ev[std::min(Ns - 1, Np)]);

    // Build exact 2Ns x 2Ns real symmetric BdG Hamiltonian:
    //   [ H0 - mu*I      Delta_d    ]
    //   [ Delta_d^T   -(H0 - mu*I)  ]
    Mat D = lat.d_wave_matrix(delta0);
    int N2 = 2 * Ns;
    Mat Hbdg(N2, N2, 0.0);
    for (int j = 0; j < Ns; ++j) {
        for (int i = 0; i < Ns; ++i) {
            double h = H0(i, j) - (i == j ? mu : 0.0);
            Hbdg(i, j) = h;
            Hbdg(i + Ns, j + Ns) = -h;
            Hbdg(i, j + Ns) = D(i, j);
            Hbdg(i + Ns, j) = D(j, i);
        }
    }
    std::vector<double> ev_bdg;
    syev(Hbdg, ev_bdg);

    // Positive-energy quasiparticles are columns Ns .. 2*Ns-1:
    //   U_mat(i, k) = Hbdg(i, Ns + k),  V_mat(i, k) = Hbdg(i + Ns, Ns + k)
    // Pairing matrix F = V_mat * U_mat^{-1} (exact BCS geminal, guaranteed symmetric F = F^T).
    // Regularize via damped normal equations F = V * U^T * (U * U^T + eps^2 I)^{-1}
    // so F is finite and well-conditioned even if U has small singular values at nodal k-points!
    Mat Umat(Ns, Ns, 0.0), Vmat(Ns, Ns, 0.0);
    for (int k = 0; k < Ns; ++k) {
        for (int i = 0; i < Ns; ++i) {
            Umat(i, k) = Hbdg(i, Ns + k);
            Vmat(i, k) = Hbdg(i + Ns, Ns + k);
        }
    }
    Mat UUt(Ns, Ns, 0.0), VUt(Ns, Ns, 0.0);
    gemm(Umat, false, Umat, true, UUt);
    gemm(Vmat, false, Umat, true, VUt);
    double eps2 = 1e-4; // Tikhonov regularization for nodal stability
    for (int i = 0; i < Ns; ++i) UUt(i, i) += eps2;
    double ld_u, sg_u;
    inv_and_det(UUt, ld_u, sg_u);
    Mat F = matmul(VUt, UUt);
    // Enforce exact symmetry F = 0.5*(F + F^T) and normalize max |F| to 1.0
    double max_f = 0.0;
    for (int j = 0; j < Ns; ++j) {
        for (int i = 0; i < Ns; ++i) {
            double v = 0.5 * (F(i, j) + F(j, i));
            F(i, j) = v;
            max_f = std::max(max_f, std::abs(v));
        }
    }
    if (max_f > 1e-12) {
        for (double& x : F.d) x /= max_f;
    }

    TrialState ts;
    ts.is_pbcs = true;
    ts.F_pair = F;
    ts.name = stripe_base ? (stripe_base->name + "+d" + std::to_string((int)std::round(delta0*100)))
                          : ("pBCS_d" + std::to_string((int)std::round(delta0*100)));
    return ts;
}

struct Walker {
    Mat phi_u, phi_d;   // Current right Slater determinants (Ns x Nup, Ns x Ndn)
    Mat Gu, Gd;         // Cached Green's functions G(a,b) = <c_b^dag c_a>
    Mat Minv;           // For pBCS: (phi_u^T F phi_d)^-1; for Slater: unused
    double weight = 1.0;
    double sign = 1.0;  // +1 or -1 (always +1 in CP, signed in Release-Constraint)
    // Back-propagation checkpoint & HS history
    bool bp_active = false;
    int bp_pos = 0;
    Mat ckpt_u, ckpt_d;
    std::vector<int8_t> hs_hist; // bp_steps * Ns
};

// Compute Slater Green's functions G(a,b) = <c_b^dag c_a> = [phi_R (phi_L^T phi_R)^-1 phi_L^T]_{ab}
static bool compute_slater_G(const Mat& phiL, const Mat& phiR, Mat& G, double& logdet, double& sign) {
    Mat M(phiL.c, phiR.c, 0.0);
    gemm(phiL, true, phiR, false, M);
    if (!inv_and_det(M, logdet, sign)) return false;
    Mat tmp = matmul(phiR, M);
    gemm(tmp, false, phiL, true, G);
    return true;
}

// Compute pBCS Green's functions Gu, Gd and Minv from F_eff = B_L,u^T F B_L,d
static bool compute_pbcs_G(const Mat& F_eff, const Mat& phi_u, const Mat& phi_d,
                           Mat& Gu, Mat& Gd, Mat& Minv, double& logdet, double& sign,
                           Mat* A_out = nullptr, Mat* B_out = nullptr) {
    Mat Fpd = matmul(F_eff, phi_d);         // Ns x Np
    Mat M(phi_u.c, phi_d.c, 0.0);
    gemm(phi_u, true, Fpd, false, M);       // Np x Np
    if (!inv_and_det(M, logdet, sign)) return false;
    Minv = M;
    Mat tmp_u(phi_u.r, Minv.r, 0.0);
    gemm(phi_u, false, Minv, true, tmp_u);  // Ns x Np: phi_u M^-T
    gemm(tmp_u, false, Fpd, true, Gu);      // Gu = phi_u M^-T (F phi_d)^T
    // Gd = phi_d M^-1 (F^T phi_u)^T
    Mat FTpu(F_eff.c, phi_u.c, 0.0);
    gemm(F_eff, true, phi_u, false, FTpu);  // Ns x Np
    Mat tmp_d = matmul(phi_d, Minv);        // Ns x Np: phi_d M^-1
    gemm(tmp_d, false, FTpu, true, Gd);     // Ns x Ns
    if (A_out && B_out) {
        // Exact pBCS anomalous Wick factors:
        //   A(j, l) = [phi_u M^-T phi_d^T]_{j, l}
        //   B(i, k) = [F_eff - F_eff phi_d M^-1 phi_u^T F_eff]_{i, k}
        //   <c_{i,up}^dag c_{k,dn}^dag c_{l,dn} c_{j,up}> = Gu(j,i)*Gd(l,k) + A(j,l)*B(i,k)
        *A_out = Mat(phi_u.r, phi_d.r, 0.0);
        gemm(tmp_u, false, phi_d, true, *A_out);
        Mat tmpB = matmul(Fpd, Minv);       // Ns x Np: F_eff phi_d M^-1
        *B_out = Mat(F_eff.r, F_eff.c, 0.0);
        gemm(tmpB, false, FTpu, true, *B_out);
        for (size_t q = 0; q < F_eff.d.size(); ++q) B_out->d[q] = F_eff.d[q] - B_out->d[q];
    }
    return true;
}

// Rank-1 Sherman-Morrison update on Slater G(a,b) = <c_b^dag c_a> when row i of phi_R is scaled by (1 + d)
static inline void sm_update_G(Mat& G, int i, double d, double r) {
    int Ns = G.r;
    double fac = d / r;
    std::vector<double> col(Ns), row(Ns);
    const double* gcol = G.d.data() + size_t(i) * Ns;
    for (int a = 0; a < Ns; ++a) col[a] = gcol[a];
    col[i] -= 1.0;
    for (int b = 0; b < Ns; ++b) row[b] = G(i, b);
    for (int b = 0; b < Ns; ++b) {
        double rb = fac * row[b];
        double* cptr = G.d.data() + size_t(b) * Ns;
        for (int a = 0; a < Ns; ++a) cptr[a] -= col[a] * rb;
    }
}

struct ObsAccum {
    double wsum = 0.0;
    double E_sum = 0.0;
    int Ns = 0, Lx = 0, Ly = 0;
    bool pbc_x = false;
    std::vector<double> Gu_sum, Gd_sum; // Ns*Ns
    std::vector<double> Pd4_sum;        // by dx (0..max_dx)
    std::vector<double> Pd2_sum;        // by dx
    std::vector<double> Sz_sum;         // spin-spin by dx (avg over y)
    std::vector<double> Cc_sum;         // charge-charge by dx
    std::vector<double> n_site_sum;     // Ns
    int max_dx = 0;

    void init(const Lattice& lat) {
        Ns = lat.Ns; Lx = lat.Lx; Ly = lat.Ly;
        pbc_x = (lat.bc != BC_CYL);
        max_dx = pbc_x ? (Lx / 2) : (Lx - 1);
        wsum = 0.0; E_sum = 0.0;
        Gu_sum.assign(size_t(Ns) * Ns, 0.0);
        Gd_sum.assign(size_t(Ns) * Ns, 0.0);
        Pd4_sum.assign(max_dx + 1, 0.0);
        Pd2_sum.assign(max_dx + 1, 0.0);
        Sz_sum.assign(max_dx + 1, 0.0);
        Cc_sum.assign(max_dx + 1, 0.0);
        n_site_sum.assign(Ns, 0.0);
    }

    static inline double P_bond(const Mat& Gu, const Mat& Gd, int i, int ip, int j, int jp,
                                const Mat* A_an = nullptr, const Mat* B_an = nullptr) {
        // Remember G(a,b) = <c_b^dag c_a>, so <c_i^dag c_j> = G(j, i)
        double val = Gu(j, i) * Gd(jp, ip) +
                     Gd(j, i) * Gu(jp, ip) +
                     Gu(jp, i) * Gd(j, ip) +
                     Gd(jp, i) * Gu(j, ip);
        if (A_an && B_an) {
            // Exact singlet anomalous pair contraction:
            // <Delta_{i,ip}^dag Delta_{j,jp}>_an = 0.5 * (B(i,ip) + B(ip,i)) * (A(j,jp) + A(jp,j))
            val += ((*B_an)(i, ip) + (*B_an)(ip, i)) * ((*A_an)(j, jp) + (*A_an)(jp, j));
        }
        return 0.5 * val;
    }

    void add(const Lattice& lat, double U, const Mat& Gu, const Mat& Gd, double w, const Mat* A_an = nullptr, const Mat* B_an = nullptr) {
        wsum += w;
        // Energy
        double ek = 0.0, ep = 0.0;
        for (int j = 0; j < Ns; ++j)
            for (int i = 0; i < Ns; ++i)
                ek += lat.K(i, j) * (Gu(j, i) + Gd(j, i));
        for (int i = 0; i < Ns; ++i) {
            ep += U * (Gu(i, i) * Gd(i, i) + ((A_an && B_an) ? ((*A_an)(i, i) * (*B_an)(i, i)) : 0.0));
            n_site_sum[i] += w * (Gu(i, i) + Gd(i, i));
        }
        E_sum += w * (ek + ep);
        for (size_t k = 0; k < Gu_sum.size(); ++k) {
            Gu_sum[k] += w * Gu.d[k];
            Gd_sum[k] += w * Gd.d[k];
        }

        // Pair correlations along x (same y) for fast O(Lx^2 * Ly) evaluation
        for (int dx = 0; dx <= max_dx; ++dx) {
            double pd4_acc = 0.0, pd2_acc = 0.0, sz_acc = 0.0, cc_acc = 0.0;
            int cnt = 0;
            int x_start = (!pbc_x && Lx >= 6) ? 1 : 0;
            int x_end   = (!pbc_x && Lx >= 6) ? (Lx - 1) : Lx;
            for (int x = x_start; x < x_end; ++x) {
                int nx = x + dx;
                if (!pbc_x && nx >= x_end) continue;
                int x2 = nx % Lx;
                for (int y = 0; y < Ly; ++y) {
                    int i = lat.idx(x, y);
                    int j = lat.idx(x2, y);
                    // 4-bond d-wave
                    const auto& b1 = lat.bonds4[i];
                    const auto& b2 = lat.bonds4[j];
                    double p4 = 0.0;
                    for (auto [ip, f1] : b1)
                        for (auto [jp, f2] : b2)
                            p4 += f1 * f2 * P_bond(Gu, Gd, i, ip, j, jp, A_an, B_an);
                    pd4_acc += 0.25 * p4;
                    // 2-bond d-wave
                    const auto& c1 = lat.bonds2[i];
                    const auto& c2 = lat.bonds2[j];
                    double p2 = 0.0;
                    for (auto [ip, f1] : c1)
                        for (auto [jp, f2] : c2)
                            p2 += f1 * f2 * P_bond(Gu, Gd, i, ip, j, jp, A_an, B_an);
                    pd2_acc += 0.5 * p2;
                    // Spin-spin (z) and Charge-charge
                    double dij = (i == j) ? 1.0 : 0.0;
                    double nui = Gu(i, i), ndi = Gd(i, i), nuj = Gu(j, j), ndj = Gd(j, j);
                    double uu = nui * nuj + Gu(j, i) * (dij - Gu(i, j));
                    double dd = ndi * ndj + Gd(j, i) * (dij - Gd(i, j));
                    double ud = nui * ndj;
                    double du = ndi * nuj;
                    sz_acc += (uu + dd - ud - du);
                    cc_acc += (uu + dd + ud + du);
                    cnt++;
                }
            }
            if (cnt > 0) {
                Pd4_sum[dx] += w * (pd4_acc / cnt);
                Pd2_sum[dx] += w * (pd2_acc / cnt);
                Sz_sum[dx]  += w * (sz_acc / cnt);
                Cc_sum[dx]  += w * (cc_acc / cnt);
            }
        }
    }

    // Compute normalized observables and connected Cp = Pd - N0[G_bar]
    void finalize(const Lattice& lat, double& E_per_site,
                  std::vector<double>& Pd4, std::vector<double>& N04, std::vector<double>& Cp4,
                  std::vector<double>& Pd2, std::vector<double>& Cp2,
                  std::vector<double>& Sz, std::vector<double>& Cc,
                  std::vector<double>& n_site, double& Mstr2, double& Acdw) const {
        double invw = (std::abs(wsum) > 1e-30) ? (1.0 / wsum) : 0.0;
        E_per_site = E_sum * invw / Ns;
        Mat Gbu(Ns, Ns), Gbd(Ns, Ns);
        for (size_t k = 0; k < Gu_sum.size(); ++k) {
            Gbu.d[k] = Gu_sum[k] * invw;
            Gbd.d[k] = Gd_sum[k] * invw;
        }
        Pd4.assign(max_dx + 1, 0.0); N04.assign(max_dx + 1, 0.0); Cp4.assign(max_dx + 1, 0.0);
        Pd2.assign(max_dx + 1, 0.0); Cp2.assign(max_dx + 1, 0.0);
        Sz.assign(max_dx + 1, 0.0); Cc.assign(max_dx + 1, 0.0);
        n_site.assign(Ns, 0.0);
        for (int i = 0; i < Ns; ++i) n_site[i] = n_site_sum[i] * invw;

        for (int dx = 0; dx <= max_dx; ++dx) {
            Pd4[dx] = Pd4_sum[dx] * invw;
            Pd2[dx] = Pd2_sum[dx] * invw;
            Sz[dx] = Sz_sum[dx] * invw;
            Cc[dx] = Cc_sum[dx] * invw;
            double n04 = 0.0, n02 = 0.0;
            int cnt = 0;
            int x_start = (!pbc_x && Lx >= 6) ? 1 : 0;
            int x_end   = (!pbc_x && Lx >= 6) ? (Lx - 1) : Lx;
            for (int x = x_start; x < x_end; ++x) {
                int nx = x + dx;
                if (!pbc_x && nx >= x_end) continue;
                int x2 = nx % Lx;
                for (int y = 0; y < Ly; ++y) {
                    int i = lat.idx(x, y), j = lat.idx(x2, y);
                    double v4 = 0.0, v2 = 0.0;
                    for (auto [ip, f1] : lat.bonds4[i])
                        for (auto [jp, f2] : lat.bonds4[j])
                            v4 += f1 * f2 * P_bond(Gbu, Gbd, i, ip, j, jp);
                    for (auto [ip, f1] : lat.bonds2[i])
                        for (auto [jp, f2] : lat.bonds2[j])
                            v2 += f1 * f2 * P_bond(Gbu, Gbd, i, ip, j, jp);
                    n04 += 0.25 * v4;
                    n02 += 0.5 * v2;
                    cnt++;
                }
            }
            if (cnt > 0) {
                N04[dx] = n04 / cnt;
                Cp4[dx] = Pd4[dx] - N04[dx];
                Cp2[dx] = Pd2[dx] - n02 / cnt;
            }
        }
        // Stripe order proxy: average staggered |Sz(dx)| at long distance (dx >= 1) and CDW amplitude A_cdw
        Mstr2 = 0.0;
        int mcnt = 0;
        int max_m_dx = (lat.bc == BC_CYL && lat.Lx >= 6) ? (lat.Lx - 3) : max_dx;
        for (int dx = 1; dx <= max_m_dx; ++dx) {
            Mstr2 += std::abs(Sz[dx]);
            mcnt++;
        }
        if (mcnt > 0) Mstr2 /= mcnt;

        std::vector<double> nx_prof(Lx, 0.0);
        for (int x = 0; x < Lx; ++x) {
            for (int y = 0; y < Ly; ++y) nx_prof[x] += n_site[lat.idx(x, y)];
            nx_prof[x] /= Ly;
        }
        int xlo = (lat.bc == BC_CYL && Lx >= 6) ? 1 : 0;
        int xhi = (lat.bc == BC_CYL && Lx >= 6) ? (Lx - 1) : Lx;
        double nmin = 1e9, nmax = -1e9;
        for (int x = xlo; x < xhi; ++x) {
            nmin = std::min(nmin, nx_prof[x]);
            nmax = std::max(nmax, nx_prof[x]);
        }
        Acdw = 0.5 * (nmax - nmin);
    }
};

// Comb population control
static void comb_reconfigure(std::vector<Walker>& walkers, std::mt19937_64& rng) {
    int Nw = (int)walkers.size();
    double wtot = 0.0;
    for (auto& w : walkers) wtot += w.weight;
    if (wtot <= 0.0) return;
    double wavg = wtot / Nw;
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double r = u01(rng) * wavg;
    std::vector<Walker> next;
    next.reserve(Nw);
    double csum = walkers[0].weight;
    int j = 0;
    for (int i = 0; i < Nw; ++i) {
        double target = r + i * wavg;
        while (csum < target && j + 1 < Nw) {
            j++;
            csum += walkers[j].weight;
        }
        Walker wc = walkers[j];
        wc.weight = 1.0;
        next.push_back(std::move(wc));
    }
    walkers = std::move(next);
}

static void propagate_walker_step(Walker& w, const Lattice& lat, const TrialState& ts,
                                  double gamma, double dtau, double U,
                                  bool constrained, bool record_hs, int bp_steps,
                                  std::mt19937_64& rng) {
    if (w.weight <= 0.0) return;
    int Ns = lat.Ns;
    double epos = std::exp(gamma) - 1.0;
    double eneg = std::exp(-gamma) - 1.0;
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Half kinetic step
    w.phi_u = matmul(lat.expK_half, w.phi_u);
    w.phi_d = matmul(lat.expK_half, w.phi_d);

    // Recompute exact Green's function before HS sweep
    double ld = 0.0, sg = 1.0;
    bool ok = false;
    if (!ts.is_pbcs) {
        double ldu, sgu, ldd, sgd;
        Mat Gtmp;
        ok = compute_slater_G(ts.phi_up, w.phi_u, w.Gu, ldu, sgu) &&
             compute_slater_G(ts.phi_dn, w.phi_d, w.Gd, ldd, sgd);
        ld = ldu + ldd; sg = sgu * sgd;
    } else {
        ok = compute_pbcs_G(ts.F_pair, w.phi_u, w.phi_d, w.Gu, w.Gd, w.Minv, ld, sg);
    }
    if (!ok || (constrained && sg <= 0.0)) { w.weight = 0.0; return; }

    // Record HS fields pointer if BP active
    int8_t* hs_out = nullptr;
    if (record_hs && w.bp_active && w.bp_pos < bp_steps) {
        hs_out = w.hs_hist.data() + size_t(w.bp_pos) * Ns;
    }

    double shift_fac = std::exp(-0.5 * dtau * U * (w.phi_u.c + w.phi_d.c) / Ns);
    for (int i = 0; i < Ns; ++i) {
        double gu = w.Gu(i, i), gd = w.Gd(i, i);
        double ru_p = 1.0 + epos * gu, rd_p = 1.0 + eneg * gd;
        double ru_m = 1.0 + eneg * gu, rd_m = 1.0 + epos * gd;
        double Rp = ru_p * rd_p;
        double Rm = ru_m * rd_m;
        if (ts.is_pbcs) {
            // Exact overlap ratio det(M')/det(M) using current ld, sg
            auto eval_ratio = [&](double du_t, double dd_t) -> double {
                Mat pu = w.phi_u, pd = w.phi_d;
                for (int j = 0; j < pu.c; ++j) pu(i, j) *= (1.0 + du_t);
                for (int j = 0; j < pd.c; ++j) pd(i, j) *= (1.0 + dd_t);
                Mat Fpd = matmul(ts.F_pair, pd);
                Mat M(pu.c, pd.c, 0.0);
                gemm(pu, true, Fpd, false, M);
                double ld_t, sg_t;
                if (!inv_and_det(M, ld_t, sg_t)) return 0.0;
                double diff = ld_t - ld;
                if (diff > 20.0) return 0.0;
                return (sg_t * sg) * std::exp(diff);
            };
            Rp = eval_ratio(epos, eneg);
            Rm = eval_ratio(eneg, epos);
        }
        double pp, pm;
        if (constrained) {
            pp = std::max(0.0, Rp);
            pm = std::max(0.0, Rm);
        } else {
            pp = std::abs(Rp);
            pm = std::abs(Rm);
        }
        double psum = pp + pm;
        if (psum <= 1e-18 || !std::isfinite(psum)) { w.weight = 0.0; return; }
        int x = (u01(rng) * psum < pp) ? +1 : -1;
        double R_chosen = (x == +1) ? Rp : Rm;
        w.weight *= (0.5 * psum) * shift_fac;
        if (!constrained && R_chosen < 0.0) w.sign = -w.sign;
        if (hs_out) hs_out[i] = (int8_t)x;

        double du = (x == +1) ? epos : eneg;
        double dd = (x == +1) ? eneg : epos;
        double ru = (x == +1) ? ru_p : ru_m;
        double rd = (x == +1) ? rd_p : rd_m;

        // Update walker determinant rows at site i
        for (int j = 0; j < w.phi_u.c; ++j) w.phi_u(i, j) *= (1.0 + du);
        for (int j = 0; j < w.phi_d.c; ++j) w.phi_d(i, j) *= (1.0 + dd);

        if (!ts.is_pbcs) {
            sm_update_G(w.Gu, i, du, ru);
            sm_update_G(w.Gd, i, dd, rd);
        } else {
            if (!compute_pbcs_G(ts.F_pair, w.phi_u, w.phi_d, w.Gu, w.Gd, w.Minv, ld, sg)) {
                w.weight = 0.0; return;
            }
            if (constrained && sg <= 0.0) { w.weight = 0.0; return; }
        }
    }

    // Half kinetic step
    w.phi_u = matmul(lat.expK_half, w.phi_u);
    w.phi_d = matmul(lat.expK_half, w.phi_d);

    if (record_hs && w.bp_active) w.bp_pos++;
}

// Compute back-propagated Green's function for a single walker at its checkpoint
static bool compute_bp_G(const Walker& w, const Lattice& lat, const TrialState& ts,
                         double gamma, int bp_steps, int stab_interval, Mat& Gu, Mat& Gd,
                         Mat* A_out = nullptr, Mat* B_out = nullptr) {
    int Ns = lat.Ns;
    double ep = std::exp(gamma), em = std::exp(-gamma);
    std::vector<double> du_v(Ns), dd_v(Ns);

    if (!ts.is_pbcs) {
        Mat Lu = ts.phi_up;
        Mat Ld = ts.phi_dn;
        for (int s = bp_steps - 1; s >= 0; --s) {
            Lu = matmul(lat.expK_half, Lu);
            Ld = matmul(lat.expK_half, Ld);
            const int8_t* hs = w.hs_hist.data() + size_t(s) * Ns;
            for (int i = 0; i < Ns; ++i) {
                du_v[i] = (hs[i] == 1) ? ep : em;
                dd_v[i] = (hs[i] == 1) ? em : ep;
            }
            left_diag_mul(du_v, Lu);
            left_diag_mul(dd_v, Ld);
            Lu = matmul(lat.expK_half, Lu);
            Ld = matmul(lat.expK_half, Ld);
            if ((bp_steps - s) % stab_interval == 0) {
                double ld, sg;
                if (!qr_stabilize(Lu, ld, sg) || !qr_stabilize(Ld, ld, sg)) return false;
            }
        }
        double ldu, sgu, ldd, sgd;
        return compute_slater_G(Lu, w.ckpt_u, Gu, ldu, sgu) &&
               compute_slater_G(Ld, w.ckpt_d, Gd, ldd, sgd);
    } else {
        // Propagate left factors Qu, Qd with F_eff = Qu^T F Qd, stabilizing every stab_interval
        Mat Qu = Mat::eye(Ns), Qd = Mat::eye(Ns);
        Mat Feff = ts.F_pair;
        for (int s = bp_steps - 1; s >= 0; --s) {
            Qu = matmul(lat.expK_half, Qu);
            Qd = matmul(lat.expK_half, Qd);
            const int8_t* hs = w.hs_hist.data() + size_t(s) * Ns;
            for (int i = 0; i < Ns; ++i) {
                du_v[i] = (hs[i] == 1) ? ep : em;
                dd_v[i] = (hs[i] == 1) ? em : ep;
            }
            left_diag_mul(du_v, Qu);
            left_diag_mul(dd_v, Qd);
            Qu = matmul(lat.expK_half, Qu);
            Qd = matmul(lat.expK_half, Qd);
            if ((bp_steps - s) % stab_interval == 0) {
                Mat Ru, Rd;
                double ld, sg;
                if (!qr_stabilize(Qu, ld, sg, &Ru) || !qr_stabilize(Qd, ld, sg, &Rd)) return false;
                // F_eff <- Ru * F_eff * Rd^T
                Mat tmp(Ru.r, Feff.c, 0.0);
                gemm(Ru, false, Feff, false, tmp);
                gemm(tmp, false, Rd, true, Feff);
                // Rescale F_eff to avoid overflow/underflow
                double m = 0.0;
                for (double v : Feff.d) m = std::max(m, std::abs(v));
                if (m > 0.0) for (double& v : Feff.d) v /= m;
            }
        }
        // Build F_bp = Qu * Feff * Qd^T
        Mat tmp = matmul(Qu, Feff);
        Mat Fbp(Ns, Ns, 0.0);
        gemm(tmp, false, Qd, true, Fbp);
        Mat Minv;
        double ld, sg;
        return compute_pbcs_G(Fbp, w.ckpt_u, w.ckpt_d, Gu, Gd, Minv, ld, sg, A_out, B_out);
    }
}

static void mean_and_err(const std::vector<double>& v, double& mean, double& err) {
    int n = (int)v.size();
    if (n == 0) { mean = 0.0; err = 0.0; return; }
    mean = std::accumulate(v.begin(), v.end(), 0.0) / n;
    if (n == 1) { err = 0.0; return; }
    double sq = 0.0;
    for (double x : v) sq += (x - mean) * (x - mean);
    err = std::sqrt(sq / (n * (n - 1)));
}

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--Lx") cfg.Lx = std::stoi(next());
        else if (a == "--Ly") cfg.Ly = std::stoi(next());
        else if (a == "--Nup") cfg.Nup = std::stoi(next());
        else if (a == "--Ndn") cfg.Ndn = std::stoi(next());
        else if (a == "--U") cfg.U = std::stod(next());
        else if (a == "--tp") cfg.tp = std::stod(next());
        else if (a == "--dtau") cfg.dtau = std::stod(next());
        else if (a == "--bc") {
            std::string b = next();
            if (b == "cyl" || b == "CYL") cfg.bc = BC_CYL;
            else if (b == "pbc" || b == "PBC") cfg.bc = BC_PBC;
            else if (b == "apbc" || b == "APBC") cfg.bc = BC_APBC;
        }
        else if (a == "--trial") {
            std::string tr = next();
            if (tr == "rhf") cfg.trial = TRIAL_RHF;
            else if (tr == "uhf_p4") cfg.trial = TRIAL_UHF_P4;
            else if (tr == "uhf_p8") cfg.trial = TRIAL_UHF_P8;
            else if (tr == "uhf_best") cfg.trial = TRIAL_UHF_BEST;
            else if (tr == "pbcs") cfg.trial = TRIAL_PBCS;
            else if (tr == "stripe_pbcs") cfg.trial = TRIAL_STRIPE_PBCS;
        }
        else if (a == "--delta0") cfg.delta0 = std::stod(next());
        else if (a == "--walkers") cfg.n_walkers = std::stoi(next());
        else if (a == "--eq") cfg.n_eq_steps = std::stoi(next());
        else if (a == "--blocks") cfg.n_meas_blocks = std::stoi(next());
        else if (a == "--spb" || a == "--steps") cfg.steps_per_block = std::stoi(next());
        else if (a == "--ueff") cfg.ueff = std::stod(next());
        else if (a == "--bp") cfg.bp_steps = std::stoi(next());
        else if (a == "--stab") cfg.stab_interval = std::stoi(next());
        else if (a == "--rel") cfg.n_rel_steps = std::stoi(next());
        else if (a == "--seed") cfg.seed = std::stoi(next());
        else if (a == "--tag") cfg.tag = next();
        else if (a == "--out") cfg.out_json = next();
    }

    auto t_start = std::chrono::steady_clock::now();
    Lattice lat;
    lat.Lx = cfg.Lx; lat.Ly = cfg.Ly; lat.bc = cfg.bc;
    lat.t = cfg.t; lat.tp = cfg.tp;
    lat.build();
    lat.build_propagators(cfg.dtau);
    lat.build_bond_tables();

    double gamma = std::acosh(std::exp(0.5 * cfg.dtau * cfg.U));

    // Build trial state
    TrialState ts;
    double E_uhf_p4 = 0.0, E_uhf_p8 = 0.0;
    if (cfg.trial == TRIAL_RHF) {
        ts = build_rhf(lat, cfg.Nup, cfg.Ndn);
    } else if (cfg.trial == TRIAL_UHF_P4) {
        ts = build_uhf_stripe(lat, cfg.Nup, cfg.Ndn, (cfg.ueff >= 0.0 ? cfg.ueff : cfg.U), 4);
        E_uhf_p4 = ts.E_trial / lat.Ns;
    } else if (cfg.trial == TRIAL_UHF_P8) {
        ts = build_uhf_stripe(lat, cfg.Nup, cfg.Ndn, (cfg.ueff >= 0.0 ? cfg.ueff : cfg.U), 8);
        E_uhf_p8 = ts.E_trial / lat.Ns;
    } else if (cfg.trial == TRIAL_UHF_BEST) {
        TrialState t4 = build_uhf_stripe(lat, cfg.Nup, cfg.Ndn, (cfg.ueff >= 0.0 ? cfg.ueff : cfg.U), 4);
        TrialState t8 = build_uhf_stripe(lat, cfg.Nup, cfg.Ndn, (cfg.ueff >= 0.0 ? cfg.ueff : cfg.U), 8);
        E_uhf_p4 = t4.E_trial / lat.Ns;
        E_uhf_p8 = t8.E_trial / lat.Ns;
        ts = (t4.E_trial <= t8.E_trial) ? t4 : t8;
    } else if (cfg.trial == TRIAL_PBCS) {
        ts = build_pbcs(lat, cfg.Nup, cfg.U, cfg.delta0, nullptr);
    } else if (cfg.trial == TRIAL_STRIPE_PBCS) {
        TrialState t4 = build_uhf_stripe(lat, cfg.Nup, cfg.Ndn, (cfg.ueff >= 0.0 ? cfg.ueff : cfg.U), 4);
        TrialState t8 = build_uhf_stripe(lat, cfg.Nup, cfg.Ndn, (cfg.ueff >= 0.0 ? cfg.ueff : cfg.U), 8);
        TrialState tb = (t4.E_trial <= t8.E_trial) ? t4 : t8;
        ts = build_pbcs(lat, cfg.Nup, cfg.U, cfg.delta0, &tb);
    }

    // Initialize walkers
    std::vector<Walker> walkers(cfg.n_walkers);
    Mat init_u, init_d;
    if (!ts.is_pbcs) {
        init_u = ts.phi_up;
        init_d = ts.phi_dn;
    } else {
        // Initialize paired trial walkers from the top-Np eigenvectors of symmetric F_pair:
        // Guarantees maximal, strictly positive, perfectly conditioned overlap det(phi_u^T F phi_d) = prod |lambda_k| > 0!
        Mat Ftmp = ts.F_pair;
        std::vector<double> fev;
        syev(Ftmp, fev);
        std::vector<int> ord(lat.Ns);
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return std::abs(fev[a]) > std::abs(fev[b]); });
        init_u = Mat(lat.Ns, cfg.Nup, 0.0);
        init_d = Mat(lat.Ns, cfg.Ndn, 0.0);
        for (int k = 0; k < cfg.Nup; ++k) {
            int col = ord[k];
            double sgn = (fev[col] >= 0.0) ? 1.0 : -1.0;
            for (int i = 0; i < lat.Ns; ++i) {
                init_u(i, k) = Ftmp(i, col);
                init_d(i, k) = sgn * Ftmp(i, col);
            }
        }
    }
    for (int iw = 0; iw < cfg.n_walkers; ++iw) {
        walkers[iw].phi_u = init_u;
        walkers[iw].phi_d = init_d;
        walkers[iw].weight = 1.0;
        walkers[iw].sign = 1.0;
        walkers[iw].hs_hist.assign(size_t(cfg.bp_steps) * lat.Ns, 0);
    }

    // Thread-local RNGs
    int max_threads = omp_get_max_threads();
    std::vector<std::mt19937_64> rngs(max_threads);
    for (int th = 0; th < max_threads; ++th) rngs[th].seed(cfg.seed + 10007ULL * th);
    std::mt19937_64 main_rng(cfg.seed + 1);

    // Equilibration
    for (int step = 1; step <= cfg.n_eq_steps; ++step) {
        #pragma omp parallel for schedule(static)
        for (int iw = 0; iw < cfg.n_walkers; ++iw) {
            int th = omp_get_thread_num();
            propagate_walker_step(walkers[iw], lat, ts, gamma, cfg.dtau, cfg.U,
                                  true, false, cfg.bp_steps, rngs[th]);
        }
        if (step % cfg.stab_interval == 0) {
            #pragma omp parallel for schedule(static)
            for (int iw = 0; iw < cfg.n_walkers; ++iw) {
                if (walkers[iw].weight <= 0.0) continue;
                double ld, sg;
                if (!qr_stabilize(walkers[iw].phi_u, ld, sg) ||
                    !qr_stabilize(walkers[iw].phi_d, ld, sg))
                    walkers[iw].weight = 0.0;
            }
            comb_reconfigure(walkers, main_rng);
        }
    }

    // Measurement blocks (both Mixed energy and Back-Propagated observables)
    int max_dx = (lat.bc != BC_CYL) ? (lat.Lx / 2) : (lat.Lx - 1);
    std::vector<double> blk_Emix, blk_Ebp, blk_Mstr2, blk_Acdw;
    std::vector<std::vector<double>> blk_Pd4(max_dx + 1), blk_N04(max_dx + 1), blk_Cp4(max_dx + 1);
    std::vector<std::vector<double>> blk_Pd2(max_dx + 1), blk_Cp2(max_dx + 1);
    std::vector<std::vector<double>> blk_Sz(max_dx + 1), blk_Cc(max_dx + 1);

    // Start first BP window
    for (auto& w : walkers) {
        w.bp_active = true; w.bp_pos = 0;
        w.ckpt_u = w.phi_u; w.ckpt_d = w.phi_d;
    }

    int total_steps = cfg.n_meas_blocks * cfg.steps_per_block;
    ObsAccum bp_acc;
    bp_acc.init(lat);
    double mix_wsum = 0.0, mix_esum = 0.0;
    int bp_snaps_in_block = 0;

    for (int step = 1; step <= total_steps; ++step) {
        #pragma omp parallel for schedule(static)
        for (int iw = 0; iw < cfg.n_walkers; ++iw) {
            int th = omp_get_thread_num();
            propagate_walker_step(walkers[iw], lat, ts, gamma, cfg.dtau, cfg.U,
                                  true, true, cfg.bp_steps, rngs[th]);
        }
        // Accumulate mixed energy
        double sw = 0.0, se = 0.0;
        #pragma omp parallel for reduction(+:sw,se)
        for (int iw = 0; iw < cfg.n_walkers; ++iw) {
            if (walkers[iw].weight <= 0.0) continue;
            Mat Gu, Gd, Minv, A_an, B_an; double ld, sg;
            bool ok = !ts.is_pbcs ? (compute_slater_G(ts.phi_up, walkers[iw].phi_u, Gu, ld, sg) &&
                                     compute_slater_G(ts.phi_dn, walkers[iw].phi_d, Gd, ld, sg))
                                  : compute_pbcs_G(ts.F_pair, walkers[iw].phi_u, walkers[iw].phi_d, Gu, Gd, Minv, ld, sg, &A_an, &B_an);
            if (!ok) continue;
            double ek = 0.0, ep = 0.0;
            for (int j = 0; j < lat.Ns; ++j)
                for (int i = 0; i < lat.Ns; ++i)
                    ek += lat.K(i, j) * (Gu(j, i) + Gd(j, i));
            for (int i = 0; i < lat.Ns; ++i) {
                double docc = Gu(i, i) * Gd(i, i) + (ts.is_pbcs ? A_an(i, i) * B_an(i, i) : 0.0);
                ep += cfg.U * docc;
            }
            double eloc = (ek + ep) / lat.Ns;
            if (!std::isfinite(eloc) || std::abs(eloc) > 8.0) continue; // hybrid outlier guard
            sw += walkers[iw].weight;
            se += walkers[iw].weight * eloc;
        }
        mix_wsum += sw;
        mix_esum += se;

        // Check if BP window completed
        if (cfg.bp_steps > 0 && walkers[0].bp_pos >= cfg.bp_steps) {
            std::vector<ObsAccum> t_acc(max_threads);
            for (auto& ta : t_acc) ta.init(lat);
            #pragma omp parallel for schedule(dynamic)
            for (int iw = 0; iw < cfg.n_walkers; ++iw) {
                if (walkers[iw].weight <= 0.0) continue;
                int th = omp_get_thread_num();
                Mat Gu, Gd, A_an, B_an;
                bool ok_bp = ts.is_pbcs
                    ? compute_bp_G(walkers[iw], lat, ts, gamma, cfg.bp_steps, cfg.stab_interval, Gu, Gd, &A_an, &B_an)
                    : compute_bp_G(walkers[iw], lat, ts, gamma, cfg.bp_steps, cfg.stab_interval, Gu, Gd);
                if (ok_bp) {
                    // Guard against singular near-nodal BP outliers
                    double maxg = 0.0;
                    for (double v : Gu.d) maxg = std::max(maxg, std::abs(v));
                    for (double v : Gd.d) maxg = std::max(maxg, std::abs(v));
                    if (ts.is_pbcs) {
                        for (size_t k = 0; k < A_an.d.size(); ++k) {
                            double ab = std::abs(A_an.d[k] * B_an.d[k]);
                            if (!std::isfinite(ab)) { maxg = 1e9; break; }
                            maxg = std::max(maxg, ab);
                        }
                    }
                    if (std::isfinite(maxg) && maxg < 50.0) {
                        t_acc[th].add(lat, cfg.U, Gu, Gd, walkers[iw].weight,
                                      ts.is_pbcs ? &A_an : nullptr, ts.is_pbcs ? &B_an : nullptr);
                    }
                }
            }
            for (auto& ta : t_acc) {
                bp_acc.wsum += ta.wsum;
                bp_acc.E_sum += ta.E_sum;
                for (size_t k = 0; k < bp_acc.Gu_sum.size(); ++k) {
                    bp_acc.Gu_sum[k] += ta.Gu_sum[k];
                    bp_acc.Gd_sum[k] += ta.Gd_sum[k];
                }
                for (int d = 0; d <= max_dx; ++d) {
                    bp_acc.Pd4_sum[d] += ta.Pd4_sum[d];
                    bp_acc.Pd2_sum[d] += ta.Pd2_sum[d];
                    bp_acc.Sz_sum[d]  += ta.Sz_sum[d];
                    bp_acc.Cc_sum[d]  += ta.Cc_sum[d];
                }
                for (int i = 0; i < lat.Ns; ++i) bp_acc.n_site_sum[i] += ta.n_site_sum[i];
            }
            bp_snaps_in_block++;
        }

        // Stabilize and comb
        if (step % cfg.stab_interval == 0) {
            bool bp_done = (cfg.bp_steps > 0 && walkers[0].bp_pos >= cfg.bp_steps);
            #pragma omp parallel for schedule(static)
            for (int iw = 0; iw < cfg.n_walkers; ++iw) {
                if (walkers[iw].weight <= 0.0) continue;
                double ld, sg;
                if (!qr_stabilize(walkers[iw].phi_u, ld, sg) ||
                    !qr_stabilize(walkers[iw].phi_d, ld, sg))
                    walkers[iw].weight = 0.0;
            }
            comb_reconfigure(walkers, main_rng);
            if (bp_done) {
                for (auto& w : walkers) {
                    w.bp_active = true; w.bp_pos = 0;
                    w.ckpt_u = w.phi_u; w.ckpt_d = w.phi_d;
                }
            }
        }

        // End of block
        if (step % cfg.steps_per_block == 0) {
            blk_Emix.push_back((mix_wsum > 0) ? (mix_esum / mix_wsum) : 0.0);
            mix_wsum = 0.0; mix_esum = 0.0;
            if (bp_acc.wsum > 0.0) {
                double ebp, mstr2, acdw;
                std::vector<double> pd4, n04, cp4, pd2, cp2, sz, cc, ns_prof;
                bp_acc.finalize(lat, ebp, pd4, n04, cp4, pd2, cp2, sz, cc, ns_prof, mstr2, acdw);
                blk_Ebp.push_back(ebp);
                blk_Mstr2.push_back(mstr2);
                blk_Acdw.push_back(acdw);
                for (int d = 0; d <= max_dx; ++d) {
                    blk_Pd4[d].push_back(pd4[d]);
                    blk_N04[d].push_back(n04[d]);
                    blk_Cp4[d].push_back(cp4[d]);
                    blk_Pd2[d].push_back(pd2[d]);
                    blk_Cp2[d].push_back(cp2[d]);
                    blk_Sz[d].push_back(sz[d]);
                    blk_Cc[d].push_back(cc[d]);
                }
            }
            bp_acc.init(lat);
            bp_snaps_in_block = 0;
        }
    }

    // Optional Release-Constraint (Free Projection) from equilibrated walkers
    std::vector<double> rel_tau, rel_sign, rel_E, rel_Eerr;
    if (cfg.n_rel_steps > 0) {
        std::vector<Walker> rwalk = walkers;
        for (auto& w : rwalk) { w.weight = 1.0; w.sign = 1.0; w.bp_active = false; }
        for (int rs = 1; rs <= cfg.n_rel_steps; ++rs) {
            #pragma omp parallel for schedule(static)
            for (int iw = 0; iw < (int)rwalk.size(); ++iw) {
                int th = omp_get_thread_num();
                propagate_walker_step(rwalk[iw], lat, ts, gamma, cfg.dtau, cfg.U,
                                      false, false, 0, rngs[th]);
            }
            if (rs % cfg.stab_interval == 0) {
                #pragma omp parallel for schedule(static)
                for (int iw = 0; iw < (int)rwalk.size(); ++iw) {
                    if (rwalk[iw].weight <= 0.0) continue;
                    double ld, sg;
                    if (!qr_stabilize(rwalk[iw].phi_u, ld, sg) ||
                        !qr_stabilize(rwalk[iw].phi_d, ld, sg))
                        rwalk[iw].weight = 0.0;
                }
                comb_reconfigure(rwalk, main_rng);
            }
            // Measure signed energy estimator with 8-group jackknife error bars
            double num = 0.0, den = 0.0, wabs = 0.0;
            std::vector<double> e_samples(rwalk.size(), 0.0), s_samples(rwalk.size(), 0.0);
            #pragma omp parallel for reduction(+:num,den,wabs)
            for (int iw = 0; iw < (int)rwalk.size(); ++iw) {
                if (rwalk[iw].weight <= 0.0) continue;
                Mat Gu, Gd, Minv, A_an, B_an; double ld = 0.0, sg = 1.0, ldu = 0.0, ldd = 0.0, sgu = 1.0, sgd = 1.0;
                bool ok = !ts.is_pbcs ? (compute_slater_G(ts.phi_up, rwalk[iw].phi_u, Gu, ldu, sgu) &&
                                         compute_slater_G(ts.phi_dn, rwalk[iw].phi_d, Gd, ldd, sgd) && ((sg = sgu * sgd), true))
                                      : compute_pbcs_G(ts.F_pair, rwalk[iw].phi_u, rwalk[iw].phi_d, Gu, Gd, Minv, ld, sg, &A_an, &B_an);
                if (!ok) continue;
                double ek = 0.0, ep = 0.0;
                for (int j = 0; j < lat.Ns; ++j)
                    for (int i = 0; i < lat.Ns; ++i)
                        ek += lat.K(i, j) * (Gu(j, i) + Gd(j, i));
                for (int i = 0; i < lat.Ns; ++i) {
                    double docc = Gu(i, i) * Gd(i, i) + (ts.is_pbcs ? A_an(i, i) * B_an(i, i) : 0.0);
                    ep += cfg.U * docc;
                }
                double eloc = (ek + ep) / lat.Ns;
                if (!std::isfinite(eloc) || std::abs(eloc) > 8.0) continue;
                double sw = rwalk[iw].weight * sg;
                e_samples[iw] = sw * eloc;
                s_samples[iw] = sw;
                num += sw * eloc;
                den += sw;
                wabs += std::abs(sw);
            }
            double avg_sign = (wabs > 0) ? (den / wabs) : 0.0;
            double E_rc = (std::abs(den) > 1e-12) ? (num / den) : 0.0;
            // 8-group jackknife error bar on E_rc
            int ng = std::min(8, (int)rwalk.size());
            std::vector<double> gnum(ng, 0.0), gden(ng, 0.0);
            for (int iw = 0; iw < (int)rwalk.size(); ++iw) {
                gnum[iw % ng] += e_samples[iw];
                gden[iw % ng] += s_samples[iw];
            }
            std::vector<double> jk;
            for (int g = 0; g < ng; ++g) {
                double d_loo = den - gden[g];
                if (std::abs(d_loo) > 1e-12) jk.push_back((num - gnum[g]) / d_loo);
            }
            double jk_err = 0.0;
            if (jk.size() >= 2) {
                double jm = std::accumulate(jk.begin(), jk.end(), 0.0) / jk.size();
                double sq = 0.0;
                for (double x : jk) sq += (x - jm) * (x - jm);
                jk_err = std::sqrt((jk.size() - 1.0) / jk.size() * sq);
            }
            rel_tau.push_back(rs * cfg.dtau);
            rel_sign.push_back(avg_sign);
            rel_E.push_back(E_rc);
            rel_Eerr.push_back(jk_err);
        }
    }

    double Emix_m, Emix_e, Ebp_m, Ebp_e, Mstr2_m, Mstr2_e, Acdw_m, Acdw_e;
    mean_and_err(blk_Emix, Emix_m, Emix_e);
    mean_and_err(blk_Ebp, Ebp_m, Ebp_e);
    mean_and_err(blk_Mstr2, Mstr2_m, Mstr2_e);
    mean_and_err(blk_Acdw, Acdw_m, Acdw_e);

    auto t_end = std::chrono::steady_clock::now();
    double runtime_s = std::chrono::duration<double>(t_end - t_start).count();

    std::ostringstream oss;
    oss << std::fixed << std::setprecision(8);
    oss << "{\n";
    oss << "  \"tag\": \"" << cfg.tag << "\",\n";
    oss << "  \"Lx\": " << cfg.Lx << ", \"Ly\": " << cfg.Ly << ", \"Ns\": " << lat.Ns << ",\n";
    oss << "  \"Nup\": " << cfg.Nup << ", \"Ndn\": " << cfg.Ndn << ",\n";
    oss << "  \"U\": " << cfg.U << ", \"tp\": " << cfg.tp << ", \"dtau\": " << cfg.dtau << ",\n";
    oss << "  \"bc\": \"" << (cfg.bc == BC_CYL ? "CYL" : (cfg.bc == BC_PBC ? "PBC" : "APBC")) << "\",\n";
    oss << "  \"trial\": \"" << ts.name << "\",\n";
    oss << "  \"E_trial_per_site\": " << (ts.E_trial / lat.Ns) << ",\n";
    oss << "  \"E_uhf_p4\": " << E_uhf_p4 << ", \"E_uhf_p8\": " << E_uhf_p8 << ",\n";
    oss << "  \"E_mix\": " << Emix_m << ", \"E_mix_err\": " << Emix_e << ",\n";
    oss << "  \"E_bp\": " << Ebp_m << ", \"E_bp_err\": " << Ebp_e << ",\n";
    oss << "  \"Mstr2\": " << Mstr2_m << ", \"Mstr2_err\": " << Mstr2_e << ",\n";
    oss << "  \"Acdw\": " << Acdw_m << ", \"Acdw_err\": " << Acdw_e << ",\n";
    oss << "  \"n_bp_blocks\": " << blk_Ebp.size() << ",\n";
    auto dump_vec_stats = [&](const char* name, const std::vector<std::vector<double>>& vv) {
        oss << "  \"" << name << "\": [";
        for (int d = 0; d <= max_dx; ++d) {
            double m, e; mean_and_err(vv[d], m, e);
            if (d) oss << ", ";
            oss << "[" << m << ", " << e << "]";
        }
        oss << "],\n";
    };
    dump_vec_stats("Pd4", blk_Pd4);
    dump_vec_stats("N04", blk_N04);
    dump_vec_stats("Cp4", blk_Cp4);
    dump_vec_stats("Pd2", blk_Pd2);
    dump_vec_stats("Cp2", blk_Cp2);
    dump_vec_stats("Sz", blk_Sz);
    dump_vec_stats("Cc", blk_Cc);
    oss << "  \"rel_tau\": [";
    for (size_t i = 0; i < rel_tau.size(); ++i) oss << (i ? ", " : "") << rel_tau[i];
    oss << "],\n";
    oss << "  \"rel_sign\": [";
    for (size_t i = 0; i < rel_sign.size(); ++i) oss << (i ? ", " : "") << rel_sign[i];
    oss << "],\n";
    oss << "  \"rel_E\": [";
    for (size_t i = 0; i < rel_E.size(); ++i) oss << (i ? ", " : "") << rel_E[i];
    oss << "],\n";
    oss << "  \"rel_Eerr\": [";
    for (size_t i = 0; i < rel_Eerr.size(); ++i) oss << (i ? ", " : "") << rel_Eerr[i];
    oss << "],\n";
    oss << "  \"runtime_s\": " << runtime_s << "\n";
    oss << "}\n";

    std::string out = oss.str();
    if (!cfg.out_json.empty()) {
        std::ofstream f(cfg.out_json);
        f << out;
    }
    std::cout << out;
    return 0;
}
