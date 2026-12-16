/*
MIT License

Copyright (C) 2026 Eric Brown

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

/*
 * aim.h — Umbrella Public ISO C17 / C++17 Header for the AIM Library
 *
 * Authoritative conventions: see CONVENTIONS.md (schema: aim.conventions.v1 / AIM-WFX-3.0)
 *   - Units: Gaussian Hartree atomic units (hbar = m_e = |e| = 4*pi*eps_0 = 1)
 *   - Principles: (1) Maximal symmetry projection + explicit C1 mode + full-orbit unfolding;
 *                 (2) Analytic derivatives & McMurchie-Davidson integrals over FD/quadrature;
 *                 (3) Pure side-effect-free functions; (4) Bit-deterministic parallelism;
 *                 (5) Unforced physical honesty; (6) Scale-relative conditioning;
 *                 (7) Exact telescopic L_chem -> L_BO limit recovery.
 *   - Harmonics: Spherical Harmonics (is_cartesian = 0: 1s, 3p, 5d, 7f, 9g, 11h, 13i) by default;
 *                Cartesian GTOs (is_cartesian = 1: Keith types 1..84, s..i) for completeness & WFX.
 *   - Linear Algebra: 3-tier fallback (System BLAS/LAPACK -> optional FetchContent LAPACK ->
 *                     built-in pure-C17 mathlib under AIM_FORCE_INTERNAL_MATHLIB).
 *   - Portability: C17 (-std=c17 -Werror=vla) and C++17; zero VLAs, zero _Complex,
 *                  zero <threads.h>, zero mutable global state.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */


#ifndef AIM_H
#define AIM_H

/* include/aim/export.h */
/*
 * aim/export.h — Visibility macros, versions, physical constants, enums & status codes
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_EXPORT_H
#define AIM_EXPORT_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(AIM_BUILD_SHARED)
#  define AIM_API __declspec(dllexport)
#elif defined(_WIN32) && defined(AIM_USE_SHARED)
#  define AIM_API __declspec(dllimport)
#elif defined(__GNUC__) || defined(__clang__)
#  define AIM_API __attribute__((visibility("default")))
#else
#  define AIM_API
#endif

/* Semantic version (mirrors CONVENTIONS.md aim.conventions.v1) */
#define AIM_VERSION_MAJOR 0
#define AIM_VERSION_MINOR 0
#define AIM_VERSION_PATCH 1

/* Default integer width model: ILP64 (64-bit) by default, with explicit LP64 hosted compatibility. */
#if defined(AIM_HOSTED_LP64) && !defined(AIM_INT_MODEL_ILP64)
#  define AIM_DEFAULT_INT_BITS 32
typedef int32_t aim_host_int;
#else
#  define AIM_DEFAULT_INT_BITS 64
typedef int64_t aim_host_int;
#endif

/* Automatic symmetry-preserving Gamma-centered k-point selector sentinel */
#define AIM_KGRID_AUTO 0

/* Fundamental constants in Gaussian atomic units (CONVENTIONS.md Section 3) */
#define AIM_C_AU                  137.035999084
#define AIM_LAMBDA_COMPTON_AU     (1.0 / 137.035999084)   /* alpha * a_0 = 1 / c */
#define AIM_POISSON_RHS_FACTOR    12.56637061435917295385 /* 4 * pi */
#define AIM_MAXWELL_ENERGY_DIV    25.13274122871834590770 /* 8 * pi */
#define AIM_KATO_SLOPE_PER_Z      (-2.0)
#define AIM_MAX_ANGULAR_MOMENTUM  6                       /* s, p, d, f, g, h, i */
#define AIM_KEITH_MAX_WFX_TYPE    84

/* Jets of the basis functions (aim_eval_ao_jet, Section 5): the highest derivative order, the number of components
 * of a jet to order d, and the component of d^lx/dx^lx d^ly/dy^ly d^lz/dz^lz. Arguments are evaluated more than
 * once. */
#define AIM_AO_JET_MAX_ORDER      6
#define AIM_AO_JET_NCOMP(d)       (((d) + 1) * ((d) + 2) * ((d) + 3) / 6)
#define AIM_AO_JET_INDEX(lx, ly, lz)                                                                   \
    (((lx) + (ly) + (lz)) * ((lx) + (ly) + (lz) + 1) * ((lx) + (ly) + (lz) + 2) / 6 +                   \
     ((ly) + (lz)) * ((ly) + (lz) + 1) / 2 + (lz))

/* The precision judgment of aim_eval_density_jet (CONVENTIONS.md Section 4.6): the length an order that vanishes as a
 * whole is judged over, and the bound below which no derivative is imprecise */
#define AIM_DENSITY_JET_LENGTH    1e-3                    /* bohr */
#define AIM_DENSITY_JET_FLOOR     1e-250

/* Execution backends (CONVENTIONS.md Section 1) */
enum aim_exec_backend {
    AIM_EXEC_SERIAL   = 0,
    AIM_EXEC_OPENMP   = 1,
    AIM_EXEC_OSTHREAD = 2,
    AIM_EXEC_CUSTOM   = 3,
    AIM_EXEC_GCD      = 4 /* Apple Grand Central Dispatch; falls back to OS threads elsewhere */
};

/* Symmetry modes (CONVENTIONS.md Principle 1: Do not compute what you can project). The legacy atom-grid
 * aim_integrate_basins_sym path remains C1. aim_integrate_density_basins_flow_sym can use only exact supported
 * signed-coordinate operations on the represented scalar field; all other molecular paths retain C1 behavior.
 * Crystals keep the octant rule only where the cubic group passes the tests of aim_crystal_integrate_cell_flat. */
enum aim_sym_mode {
    AIM_SYM_C1      = 0, /* Explicit "dumb way" C1 reference evaluation */
    AIM_SYM_MAXIMAL = 1  /* Exact supported projection for the selected calculation path */
};

/* Three-tier linear algebra active backend (CONVENTIONS.md Section 1.5) */
enum aim_linalg_backend {
    AIM_LINALG_INTERNAL = 0, /* Built-in pure-C17 mathlib */
    AIM_LINALG_FETCH    = 1, /* CMake FetchContent Reference-LAPACK */
    AIM_LINALG_SYSTEM   = 2  /* System BLAS / LAPACK */
};

/* Wavefunction file formats (CONVENTIONS.md Section 4) */
enum aim_wfn_format {
    AIM_FMT_UNKNOWN     = 0,
    AIM_FMT_WFN_CLASSIC = 1,
    AIM_FMT_WIDE_WFN    = 2,
    AIM_FMT_WFX_1_0     = 3,
    AIM_FMT_PGA_WFX_2_0 = 4,
    AIM_FMT_WFX_3_0 = 5,
    AIM_FMT_H5       = 6,
    AIM_FMT_JSON     = 7
};

/* Status codes */
enum aim_status {
    AIM_OK            =  0,
    AIM_ERR_ARG       = -1,
    AIM_ERR_NOMEM     = -2,
    AIM_ERR_RANGE     = -3,
    AIM_ERR_IO        = -4,
    AIM_ERR_PARSE     = -5,
    AIM_ERR_CONVERGE  = -6,
    AIM_ERR_UNSUPPORTED = -8, /* the data cannot be represented, or do not determine the requested quantity */
    AIM_ERR_PRECISION = -9,   /* a derivative may have lost more than half its digits, by its rounding bound
                                   (aim_eval_density_jet); every output is written */
    AIM_ERR_LEGACY_WALLED = -10 /* walled-off legacy literature mode was not explicitly enabled or compiled */
};

/* Critical-point signatures (3, s) */
enum aim_cp_type {
    AIM_CP_DEGENERATE = 0,
    AIM_CP_ATTRACTOR  = 1, /* (3, -3) */
    AIM_CP_BOND       = 2, /* (3, -1) */
    AIM_CP_RING       = 3, /* (3, +1) */
    AIM_CP_CAGE       = 4  /* (3, +3) */
};

#ifdef __cplusplus
}
#endif

#endif /* AIM_EXPORT_H */

/* include/aim/types.h */
/*
 * aim/types.h — Fundamental integer, handle, callback, CP & basin result types
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TYPES_H
#define AIM_TYPES_H


#ifdef __cplusplus
extern "C" {
#endif

typedef int64_t aim_int;

/* Optional caller-provided parallel executor hook for host QC packages. The library calls a custom executor
 * (aim_ctx_set_custom_executor) from the thread that called it, as exec_fn(n_items, n_threads, body, arg, user_pool),
 * with n_items >= 2 and 2 <= n_threads <= n_items. The executor calls body(begin, end, tid, arg) for ranges that are
 * disjoint, lie within [0, n_items) and together cover every item once, on as many threads as it likes, and returns
 * after every call of body has returned. The kernels write the result of an item only in the call whose range holds it
 * and do not use tid; the library does not check the ranges. */
typedef void (*aim_range_fn)(aim_int begin, aim_int end, int32_t tid, void *arg);
typedef void (*aim_executor_fn)(aim_int n_items, int32_t n_threads, aim_range_fn body, void *arg, void *user_pool);

/* Opaque reentrant handles */
typedef struct aim_ctx     aim_ctx;
typedef struct aim_wfn     aim_wfn;
typedef struct aim_crystal aim_crystal;
typedef struct aim_wfx_4c_density aim_wfx_4c_density;
typedef struct aim_multipole_approx_density aim_multipole_approx_density;

/* Critical-point record. local_test_passed is a contraction test sampled at 27 points of a small box: it is not an
 * interval enclosure and not a proof of existence, uniqueness or completeness. */
typedef struct aim_cp {
    double  xyz[3];
    double  rho;
    double  grad_norm;
    double  hess_eig[3];      /* ascending: eig[0] <= eig[1] <= eig[2] */
    double  laplacian;
    double  krawczyk_radius;  /* estimated image radius when the sampled test passed, else -1; not its box halfwidth */
    int32_t rank;
    int32_t signature;        /* n_pos - n_neg in {-3, -1, +1, +3} */
    int32_t type;             /* enum aim_cp_type */
    int32_t local_test_passed; /* 1 if the iteration converged and the sampled test passed; not a proof */
} aim_cp;

/* Per-atom basin & 3D punctured-Maxwell IQA result (honest unforced values) */
typedef struct aim_atom_result {
    int32_t atom_index;
    double  nuclear_charge;
    double  center[3];
    double  N;                /* basin electron population int_{Omega_A} rho dV */
    double  q;                /* net atomic charge Z_A - N(Omega_A) */
    double  dipole[3];        /* atomic polarization moment -int_{Omega_A} (r - R_A) rho dV */
    double  volume;           /* rho >= 0.001 a.u. isodensity basin volume */
    double  G;                /* positive-definite kinetic integral >= 0 */
    double  K;                /* Schrodinger Laplacian kinetic integral */
    double  L;                /* raw unforced Bader Lagrangian K(Omega_A) - G(Omega_A) */
    double  reserved_energy;  /* reserved for binary compatibility */
    double  V_IQA;            /* local 3D punctured-Maxwell potential energy; NaN unless IQA was requested */
    double  E_IQA;            /* G(Omega_A) + V_IQA(Omega_A); NaN unless IQA was requested */
    double  dV_surf;          /* interatomic Maxwell surface flux across partial Omega_A */
    double  lambda_loc;       /* AOM/2-RDM localization index lambda(A); NaN when unavailable */
} aim_atom_result;

#ifdef __cplusplus
}
#endif

#endif /* AIM_TYPES_H */

/* include/aim/ctx.h */
/*
 * aim/ctx.h — Context lifecycle, Three-Tier linear algebra & Boys batch evaluator
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CTX_H
#define AIM_CTX_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Context Lifecycle
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_version_major(void);
AIM_API int32_t aim_version_minor(void);
AIM_API int32_t aim_version_patch(void);
AIM_API int32_t aim_has_openmp(void);
AIM_API int32_t aim_has_legacy_literature(void);
AIM_API int32_t aim_available_cpus(void);
AIM_API int32_t aim_linalg_tier(void);
/* Reports the active provider's integer width in bits: 0 = internal pure-C17 mathlib,
 * 32 = LP64, 64 = ILP64, or negative (-32/-64) when a forced generic-provider width
 * disagrees with its runtime probe (falling back safely to internal pure-C17 mathlib).
 * Accelerate reports the width of its selected typed header interface. */
AIM_API int32_t aim_linalg_int_bits(void);
/* Returns host C17 data model string: "ILP32", "LLP64", "LP64", or "ILP64". */
AIM_API const char *aim_data_model_name(void);
/* Returns default AIM build integer width in bits: 64 (ILP64 default) or 32 (LP64 hosted compatibility). */
AIM_API int32_t aim_default_int_bits(void);
AIM_API int32_t aim_shell_ncomp(int32_t l, int32_t is_cartesian);

/* Canonical Keith 1..84 (s..i) <-> (lx, ly, lz) mapping (CONVENTIONS.md Section 4.2) */
AIM_API int32_t aim_keith_type_to_lxyz(int32_t keith_type, int32_t *lxyz_out3);
AIM_API int32_t aim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz);

/* n_threads <= 0 uses every processor the system reports (4 where it reports none); n_threads == 1 runs serially.
 * AIM_EXEC_GCD uses Grand Central Dispatch on Apple and falls back to OS threads elsewhere. */
AIM_API aim_ctx *aim_ctx_create(int32_t backend, int32_t n_threads);
AIM_API int32_t    aim_ctx_set_custom_executor(aim_ctx *ctx, aim_executor_fn exec_fn, void *user_pool);
AIM_API int32_t    aim_ctx_backend(const aim_ctx *ctx);
AIM_API int32_t    aim_ctx_num_threads(const aim_ctx *ctx);
AIM_API void       aim_ctx_destroy(aim_ctx *ctx);

/* Reentrant progress observation (silent by default when unset; invoked on the coordinating thread only). */
typedef struct aim_progress_event {
    const char *phase;       /* e.g. "topology", "approx", "paths", "graph", "basins", "iqa", "integrals" */
    const char *detail;      /* nullable human-readable status note */
    int32_t     phase_index; /* 1-based phase index when inside a multi-phase driver, or 0 */
    int32_t     phase_count; /* total phases in driver, or 0 */
    int32_t     step_done;   /* completed sub-units inside current phase */
    int32_t     step_total;  /* total sub-units inside current phase */
    double      fraction;    /* phase completion fraction in [0.0, 1.0] */
} aim_progress_event;

typedef void (*aim_progress_fn)(const aim_progress_event *ev, void *user_data);

AIM_API int32_t aim_ctx_set_progress(aim_ctx *ctx, aim_progress_fn fn, void *user_data);

/* -------------------------------------------------------------------------
 * 2. Three-Tier Linear Algebra (System BLAS/LAPACK -> Fetch -> C17 Mathlib)
 * ------------------------------------------------------------------------- */
/* Row-major C[m x n] = alpha * op(A)[m x k] * op(B)[k x n] + beta * C[m x n] */
AIM_API int32_t aim_dgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

/* Grouped row-major GEMM. Each pointer array has batch_count entries and each
 * operation uses the same dimensions, transpose flags, alpha, and beta. Output
 * matrices must be disjoint. A vendor CBLAS batch routine is used when present;
 * otherwise this calls aim_dgemm for each item. */
AIM_API int32_t aim_dgemm_batch(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    int32_t batch_count,
    double alpha,
    const double *const *A_batch,
    const double *const *B_batch,
    double beta,
    double *const *C_batch);

/* Row-major y = alpha * op(A) * x + beta * y. trans_a is 0 for A*x and 1 for A^T*x. */
AIM_API int32_t aim_dgemv(
    int32_t trans_a,
    int32_t m,
    int32_t n,
    double alpha,
    const double *A,
    const double *x,
    double beta,
    double *y);

/* Split-complex row-major y = alpha * op(A) * x + beta * y. Transpose flags
 * match aim_zgemm: 0 (N), 1 (T), and 2 (conjugate transpose). */
AIM_API int32_t aim_zgemv(
    int32_t trans_a,
    int32_t m,
    int32_t n,
    double alpha,
    const double *A_re,
    const double *A_im,
    const double *x_re,
    const double *x_im,
    double beta,
    double *y_re,
    double *y_im);

/* Contiguous Level-1 vector operations. They dispatch to the selected BLAS
 * provider when its integer ABI is compatible, and use C17 loops otherwise. */
AIM_API int32_t aim_dcopy(int32_t n, const double *x, double *y);
AIM_API int32_t aim_dscal(int32_t n, double alpha, double *x);
AIM_API int32_t aim_daxpy(int32_t n, double alpha, const double *x, double *y);
AIM_API int32_t aim_ddot(int32_t n, const double *x, const double *y, double *dot_out);
AIM_API int32_t aim_dnrm2(int32_t n, const double *x, double *norm_out);

/* Row-major rank-1 update A[m x n] += alpha * x[m] * y[n]; lda >= n. */
AIM_API int32_t aim_dger(int32_t m, int32_t n, double alpha,
                         const double *x, const double *y, double *A, int32_t lda);

/* Split-complex row-major C = alpha * op(A) * op(B) + beta * C. Each real/imaginary
 * array is a dense matrix; transpose flags are 0 (N), 1 (T), and 2 (conjugate transpose). */
AIM_API int32_t aim_zgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A_re,
    const double *A_im,
    const double *B_re,
    const double *B_im,
    double beta,
    double *C_re,
    double *C_im);

/* Real symmetric eigensolver (ascending evals[n], row-major evecs[n*n] with V[:,j] = eigenvector j) */
AIM_API int32_t aim_dsyev(
    int32_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

/* Zero-_Complex Hermitian eigensolver (H = A_re + i A_im, evals[n] ascending, U_re[n*n], U_im[n*n]),
 * preserving repeated and nearly degenerate eigenvalues. */
AIM_API int32_t aim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver (Q = Q0 + i Q1 + j Q2 + k Q3):
 * returns n Kramers-pair eigenvalues evals_out[n] and quaternion eigenvectors Q_vecs_out[4 * n * n]. */
AIM_API int32_t aim_quat_eig(
    int32_t n,
    const double *Q_blocks4, /* [4 * n * n]: Q0 (sym), Q1, Q2, Q3 (skew-sym) */
    double *evals_out,
    double *Q_vecs_out);

/* Cholesky SPD linear solver A * X = B (row-major A[n*n], B[n*nrhs], X_out[n*nrhs]) */
AIM_API int32_t aim_cholesky_solve(
    int32_t n,
    int32_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* Native 64-bit integer (ILP64 / INTEGER*8 / int64_t) Linear Algebra Entry Points.
 * GEMM uses compact row-major matrices and tiles/packs dimensions that exceed an LP64
 * provider's integer range. A and B must not overlap C. Full-matrix LAPACK problems
 * remain limited by the solver's integer width. */
AIM_API int32_t aim_dgemm_i64(
    int64_t trans_a,
    int64_t trans_b,
    int64_t m,
    int64_t n,
    int64_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

AIM_API int32_t aim_dsyev_i64(
    int64_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

AIM_API int32_t aim_hermitian_eig_i64(
    int64_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

AIM_API int32_t aim_quat_eig_i64(
    int64_t n,
    const double *Q_blocks4,
    double *evals_out,
    double *Q_vecs_out);

AIM_API int32_t aim_cholesky_solve_i64(
    int64_t n,
    int64_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* -------------------------------------------------------------------------
 * 3. Boys Function, Wavefunctions, .wfn / Wide-WFN / AIM-WFX-3.0, & <EDF>
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_boys_batch(
    int32_t m_max,
    aim_int n_pts,
    const double *T_arr,
    double *F_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_CTX_H */

/* include/aim/wfn.h */
/*
 * aim/wfn.h — Wavefunctions, WFN/WFX/4C-spinor loaders, EM/freq/frames, state checks & selectors
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_WFN_H
#define AIM_WFN_H


#ifdef __cplusplus
extern "C" {
#endif

AIM_API aim_wfn *aim_wfn_create_gto(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t is_cartesian,
    int32_t coeffs_are_norm,
    int32_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs);

/* Optional source-basis archive carried beside the canonical unrolled primitive basis.
 * Each entry is one contraction vector. Multiple entries may share group_index when they
 * are separate contractions of one native shell; entries in a group must have identical
 * center, angular momentum, Cartesian/spherical form, primitive exponents, and normalization
 * convention. primitive_offsets has n_shells + 1 entries and indexes exponents and
 * contraction_coefficients. All center indices and offsets are zero-based. The data are
 * descriptive: they do not alter the wavefunction or its density. WFX-3 and AIM HDF5 store
 * this archive independently from their required unrolled primitive representation. */
typedef struct aim_wfn_basis_shells {
    int32_t n_shells;
    int32_t n_primitives;
    const int32_t *center_index;                 /* [n_shells] */
    const int32_t *angular_momentum;             /* [n_shells] */
    const int32_t *is_cartesian;                 /* [n_shells], 0 spherical, 1 Cartesian */
    const int32_t *group_index;                  /* [n_shells], native shell identity */
    const int32_t *coefficients_are_normalized;  /* [n_shells], 0 or 1 */
    const int32_t *primitive_offsets;            /* [n_shells + 1] */
    const double *exponents;                     /* [n_primitives] */
    const double *contraction_coefficients;      /* [n_primitives] */
} aim_wfn_basis_shells;

/* The view borrows storage from wfn and remains valid until the handle is changed or destroyed.
 * With no retained source scheme, returns AIM_OK with n_shells == n_primitives == 0 and all
 * pointers NULL. Setting an empty view clears an existing archive. Invalid data leave wfn as-is. */
AIM_API int32_t aim_wfn_get_basis_shells(const aim_wfn *wfn, aim_wfn_basis_shells *view_out);
AIM_API int32_t aim_wfn_set_basis_shells(aim_wfn *wfn, const aim_wfn_basis_shells *basis);

/* Direct in-memory raw-primitive constructor for host quantum-chemistry packages
 * (DIRAC, Dalton, OpenMolcas, PySCF) — produces the exact same aim_wfn handle as
 * exporting AIM-WFX-3.0 without touching disk:
 *   prim_center_0based : [n_prims] 0-based atom index (0 .. n_atoms - 1)
 *   prim_keith_type    : [n_prims] Keith primitive type 1..84 (ignored if prim_lxyz_explicit != NULL)
 *   prim_lxyz_explicit : nullable [3 * n_prims] explicit (lx, ly, lz) triples, used instead of prim_keith_type
 *   prim_exponents     : [n_prims] Gaussian exponents alpha_p
 *   mo_occ             : [n_mo] spin-summed orbital/channel occupations
 *   mo_prim_coeffs     : [n_mo * n_prims] row-major unnormalized primitive coefficients
 *   rdm1_mo_optional   : nullable [n_mo * n_mo] non-diagonal 1-RDM (e.g. ZVEC_RELAXED / CI_UNRELAXED)
 *   check_unit_mos     : 1 for scalar orthonormal MOs/NOs; 0 for split multi-channel 2c/4c spinor rows
 *                        (with more than one electron such a handle starts at AIM_XC_UNAVAILABLE)
 * Angular momentum: a primitive used by an orbital of non-zero occupation is limited to lx + ly + lz <=
 * AIM_MAX_ANGULAR_MOMENTUM (6). Primitives of total 7 or 8 are accepted only where every such orbital has a zero
 * coefficient (they serve the integral engine). A negative lx, ly or lz gives AIM_ERR_ARG; a total above 8, or
 * above 6 on an occupied orbital, AIM_ERR_UNSUPPORTED. With rdm1_mo_optional the condition applies to the natural
 * orbitals computed from it, whose zeros need not stay exact: an empty high primitive may then be refused unless it
 * belongs to the first two or the last orbital.
 * aim_wfn_set_cumulant_modes and aim_wfn_set_active_2rdm refuse with AIM_ERR_UNSUPPORTED any matrix or listed
 * orbital that touches a primitive above 6. AIM-WFX-3.0 preserves unused primitives of total 7 or 8
 * through explicit Cartesian powers. Wide-WFN stores Keith types 1..84 only.
 * Numbers: every Gaussian exponent must be finite and within [1e-30, 1e30], and every charge, coordinate, occupation,
 * coefficient and 1-RDM element finite, and no coordinate beyond 1e6 bohr; otherwise the result is NULL with
 * AIM_ERR_ARG (a file with such a coordinate: AIM_ERR_PARSE). The Wolfram mirror and bridge do not apply the
 * 1e6 bohr bound themselves. At most 46340 primitives
 * and orbitals (AIM_ERR_RANGE). aim_wfn_create_gto applies the same rules to its numbers, takes at most 46340
 * orbitals and AO functions, and returns NULL otherwise.
 * aim_wfn_set_edf_primitives and aim_wfn_set_cumulant_modes return AIM_ERR_ARG for such values and leave the
 * handle as it was. */
AIM_API aim_wfn *aim_wfn_create_raw_prims(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t n_prims,
    const int32_t *prim_center_0based,
    const int32_t *prim_keith_type,
    const int32_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int32_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int32_t check_unit_mos,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

/* Native 64-bit integer (ILP64 / INTEGER*8 / Julia Int64) host wavefunction constructors.
 * Every count/index is range-checked to valid runtime bounds (returning NULL + AIM_ERR_RANGE on overflow). */
AIM_API aim_wfn *aim_wfn_create_gto_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_shells,
    const int64_t *shell_atom,
    const int64_t *shell_l,
    const int64_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int64_t is_cartesian,
    int64_t coeffs_are_norm,
    int64_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs);

AIM_API aim_wfn *aim_wfn_create_raw_prims_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_prims,
    const int64_t *prim_center_0based,
    const int64_t *prim_keith_type,
    const int64_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int64_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int64_t check_unit_mos,
    double *ortho_err_out,
    int64_t *perm_repaired_out,
    int64_t *status_out);

/* Auto mode for molecules (d = 0).
 * Given ONLY atomic charges Z[n_atoms] and Cartesian coordinates atom_xyz[3*n_atoms] in bohr
 * (with net_charge = 0 and multiplicity = 0 selecting neutral lowest spin automatically),
 * builds a tight-nucleus Spherical-Harmonic GTO basis, evaluates analytical McMurchie-Davidson
 * 1e/2e integrals, solves RHF/ROHF SCF with direct J/K (no nao^4 storage; exact 1e for N_e = 1), and returns
 * aim_wfn*, or NULL if the SCF did not converge. */
AIM_API aim_wfn *aim_wfn_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out);

/* Uniform electric field in atomic units (NULL for zero). The total SCF energy includes the
 * electronic +E.r and nuclear -sum_A Z_A E.R_A terms about the coordinate origin. */
AIM_API aim_wfn *aim_wfn_from_geometry_field(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const double electric_field_xyz[3],
    double *scf_energy_out);

/* Attach AIMAll / ECP <EDF> core electron density primitives:
 * rho_EDF(r) = sum_k edf_coeff[k] * |r - R_{edf_atom[k]}|^0 * x^lx y^ly z^lz exp(-edf_exp[k] |r - R|^2) */
AIM_API int32_t aim_wfn_set_edf_primitives(
    aim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff);

AIM_API int32_t aim_wfn_set_cumulant_modes(
    aim_wfn *wfn,
    int32_t n_modes,
    const double *mode_lambdas,
    const double *mode_ao_mats);

AIM_API int32_t aim_wfn_set_1e_exact_cumulant(aim_wfn *wfn);
/* Exchange cumulant -sum_spin |gamma_spin(r1, r2)|^2 of the single determinant fixed by the occupations (and, for
 * handles from a spin-labelled .wfx or aim_wfn_from_geometry, the orbital spins): occupations 0 or 2 (within 1e-6), at most one
 * singly occupied orbital without a spin label, or spin-labelled orbitals of occupation 0 or 1. Anything else
 * (fractional occupations, several unlabelled singly occupied orbitals) returns AIM_ERR_UNSUPPORTED and leaves
 * the handle at AIM_XC_UNAVAILABLE. The orbitals must be orthonormal within each spin; this call does not test it.
 * A handle withheld for a reason the occupations do not show (spin-orbit spinors, spinor channel rows,
 * non-orthonormal orbitals, unreadable pair data in the file) refuses this call as well. A refused call leaves a
 * handle with an exact 2-RDM unchanged. aim_wfn_set_1e_exact_cumulant refuses more than one electron.
 * aim_wfn_set_cumulant_modes is taken at the caller's word; with n_modes = 0 it asks for Hartree only.
 * While a handle is unavailable, aim_wfn_xc_info reports AIM_XC_UNAVAILABLE and every IQA request returns
 * AIM_ERR_UNSUPPORTED; explicit aim_wfn_set_cumulant_modes or aim_wfn_set_active_2rdm supply a pair density.
 * A handle from aim_wfn_create_gto with more than one electron carries no cumulant (AIM_XC_NONE, Hartree only)
 * until one is set. */
AIM_API int32_t aim_wfn_set_rhf_exchange_cumulant(aim_wfn *wfn);

/* Attach correlated active-space 1-RDM & chemist 2-RDM P2[p,q,r,s] (e.g. KS-SA-GASSCF / CASSCF / FCI):
 *   n_inact       : number of doubly-occupied inactive core MOs
 *   inact_mo_idx  : nullable [n_inact] 0-based MO indices (NULL => 0 .. n_inact - 1)
 *   n_act         : number of correlated active MOs
 *   act_mo_idx    : nullable [n_act] 0-based MO indices (NULL => n_inact .. n_inact + n_act - 1)
 *   ref_mo_C      : nullable [n_ref_mo * nao] reference MO matrix if wfn->no_C was rotated to NOs
 *   rdm1_act      : [n_act * n_act] spin-summed active 1-RDM (trace = N_act)
 *   rdm2_act_chem : [n_act^4] chemist (pq|rs) spin-summed active 2-RDM (trace P2[p,p,r,r] = N_act*(N_act-1);
 *                   0.5*N_act*(N_act-1) PV-scaled tensors are auto-detected and normalized)
 * Active and inactive indices must identify distinct orthonormal reference MOs. The real RDMs must be finite and
 * Hermitian. P2 obeys particle exchange and, after normalization, sums over its last two equal indices to
 * (N_act - 1) * rdm1_act. The trace and contraction checks use 1e-6 times the larger of 1 and the expected magnitude.
 * An inconsistent tensor or a total electron count differing from the handle by more than 1e-3 is refused with
 * AIM_ERR_UNSUPPORTED. A handle without an earlier exact 2-RDM is then unavailable. */
AIM_API int32_t aim_wfn_set_active_2rdm(
    aim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem);

/* Unified loader for classic .wfn, arbitrary-width free-form Wide-WFN, and .wfx / AIM-WFX-3.0:
 * automatically computes analytic primitive overlap S and verifies MO/NO orthonormality
 * (detecting and repairing third-party f/g/h shell permutations when present).
 * Files with small-component (four-component) spinor blocks are refused with AIM_ERR_UNSUPPORTED: the scalar
 * orbitals hold the large component only. Two-component spinor files load (density and kinetic energy), but unless
 * the Hamiltonian is spin free and the shells are closed (or a spin-free file carries <Active 2-RDMs>) the handle is
 * AIM_XC_UNAVAILABLE. So is any file whose occupations, <Molecular Orbital Spin Types>, alpha/beta electron
 * counts and <Active 2-RDMs> do not determine the pair density (see aim_wfn_set_rhf_exchange_cumulant); an
 * <Active 2-RDMs> section with values missing, non-finite or inconsistent is such a case.
 * A <2RDM Block> is used only with the unrelaxed (CI_UNRELAXED) 1-RDM of the same state ordinal. When the selected
 * 1-RDM is ZVEC_RELAXED (a plain load prefers it), or the ordinals differ, the file's pair density is not used: the
 * load succeeds, the handle is AIM_XC_UNAVAILABLE (aim_wfn_xc_info), and IQA requests return
 * AIM_ERR_UNSUPPORTED, while the density, its derivatives and the basins stay available.
 * Incomplete one-particle data are refused with AIM_ERR_PARSE: a block with too few or too many or non-finite
 * values, a block opened and not closed, a .wfn without END DATA, an extended .wfx without <End of WFX File>, or a
 * handle whose electron count differs from <Number of Electrons> by more than 1e-3. A file without the optional
 * markers that is cut exactly between blocks cannot be recognised. In spin-free X2C files the orbitals give the
 * determinant and its exchange, but G and E_IQA use non-relativistic operators: E_IQA is not the source energy.
 * Known limits: a self-consistent .wfx that stores a density as non-orthonormal rows (for instance a picture-change
 * corrected density) is refused with AIM_ERR_PARSE, because the electron count is compared with the sum of the row
 * occupations. In a .wfn the mark of an unavailable pair density is the line after END DATA: a file cut there, or
 * rewritten by a tool that stops at END DATA, loads with exchange if its occupations look like a determinant.
 * Orthonormality is judged to 1e-3. */
AIM_API aim_wfn *aim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

AIM_API aim_wfn *aim_wfn_load_wfx(const char *wfx_path, int32_t *status_out);

typedef enum {
    AIM_WFX_DEFAULT_ORBITALS = 0,
    AIM_WFX_CI_UNRELAXED = 1,
    AIM_WFX_ZVEC_RELAXED = 2
} aim_wfx_density_kind;

typedef enum {
    AIM_WFX_SELECT_STATE_ID = 1,
    AIM_WFX_SELECT_NATIVE_ROOT = 2
} aim_wfx_state_selector_mode;

#define AIM_WFX_STATE_TEXT_CAP 128

/* Exact scalar WFX state selector. state_id is a file-local, zero-based int64 ID. Native-root selection requires the
 * producer's root number, its explicit 0/1 index base, and an exact symmetry token. density_kind distinguishes an
 * expectation 1-RDM, a relaxed response 1-RDM, or the file's primary orbital density. A missing or ambiguous match
 * is rejected; it never falls back to a file ordinal. */
typedef struct aim_wfx_state_selector {
    int32_t mode;                    /* enum aim_wfx_state_selector_mode */
    int32_t density_kind;            /* enum aim_wfx_density_kind */
    int64_t state_id;                /* used by AIM_WFX_SELECT_STATE_ID */
    int64_t native_root;             /* used by AIM_WFX_SELECT_NATIVE_ROOT */
    int32_t native_root_index_base;  /* 0 or 1, used by AIM_WFX_SELECT_NATIVE_ROOT */
    const char *symmetry;            /* exact, case-sensitive irrep; required for native-root selection */
} aim_wfx_state_selector;

/* Identity of the selected scalar WFX state. state_id and native_root are -1 when unavailable; native_root_resolved
 * is then zero and native_root_index_base is -1. wfx_state is the independent, one-based catalog ordinal;
 * density_kind identifies whether that state uses primary orbitals or a state-specific 1-RDM block. */
typedef struct aim_wfx_state_identity {
    int64_t state_id;
    int64_t native_root;
    int32_t native_root_index_base;
    int32_t native_root_resolved;
    int32_t wfx_state;
    int32_t density_kind;
    int32_t identity_record_present;
    int32_t solved;
    int32_t converged;
    int32_t selected;
    int32_t has_native_root;
    int32_t has_energy;
    double energy_hartree;
    int32_t has_multiplicity;
    int32_t multiplicity;
    int32_t has_spin_projection;
    double spin_projection;
    int32_t has_ensemble_id;
    int64_t ensemble_id;
    char ensemble_label[AIM_WFX_STATE_TEXT_CAP];
    int32_t has_ensemble_member;
    int32_t ensemble_member;
    int32_t has_ensemble_weight;
    double ensemble_weight;
    char producer[AIM_WFX_STATE_TEXT_CAP];
    char method[AIM_WFX_STATE_TEXT_CAP];
    char symmetry[AIM_WFX_STATE_TEXT_CAP];
    char spin_sector[AIM_WFX_STATE_TEXT_CAP];
    char state_label[AIM_WFX_STATE_TEXT_CAP];
    char data_status[AIM_WFX_STATE_TEXT_CAP];
} aim_wfx_state_identity;

/* Select one <State Specific 1-RDMs> block of a scalar or supported two-component WFX.
 * wfx_state is the positive file-local ordinal in the RDM block header. Solver root and symmetry belong to
 * the producer's state metadata. AIM_ERR_UNSUPPORTED means the requested state/kind is absent or the file
 * representation is unsupported. AIM_ERR_PARSE means the records are malformed or the selection is duplicated.
 * The ordinary loader continues to prefer the first ZVEC_RELAXED block, followed by the first CI_UNRELAXED block. */
AIM_API aim_wfn *aim_wfn_load_wfx_state(const char *path, int32_t wfx_state, int32_t density_kind,
                                             int32_t *status_out);

/* Report the 1-RDM source selected during loading. Both outputs are required. When the original file did not
 * supply a selected 1-RDM, both outputs are zero and the function returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_wfn_get_wfx_state(const aim_wfn *wfn, int32_t *wfx_state_out, int32_t *density_kind_out);

/* Select by `<AIM RDM State Catalog>` identity. The returned handle retains native identity and reports the
 * one-based catalog ordinal separately from density kind and native root. State IDs are file-local zero-based
 * int64 values; root selection requires exact symmetry and the recorded root index base. Legacy files without
 * identity records remain loadable by the ordinal API above; this exact-identity API returns AIM_ERR_UNSUPPORTED
 * when the requested mapping is absent. */
AIM_API aim_wfn *aim_wfn_load_wfx_state_identity(
    const char *path, const aim_wfx_state_selector *selector, int32_t *status_out);
/* Returns AIM_OK for any valid handle; absent catalog identity is reported with identity_record_present == 0 and
 * state_id/native_root == -1 while retaining the legacy WFX ordinal and density kind when known. */
AIM_API int32_t aim_wfn_get_wfx_state_identity(
    const aim_wfn *wfn, aim_wfx_state_identity *identity_out);

/* Load one explicitly selected state-specific 1-RDM from a four-component WFX as a density-only J^0 field.
 * This returns a distinct handle, never aim_wfn: its scalar output is J^0 = psi^dagger psi, formed from both
 * large and small components. wfx_state is a positive file-local <KRDM Block> ordinal; density_kind is the exact,
 * case-sensitive token in that block. There is no implicit first-block or occupation-only selection. The handle
 * retains that identity; source root/symmetry are reported only when the WFX contains matching COSCI provenance.
 * The direct field API provides rho and analytic Cartesian derivatives through order two. It does not supply the
 * relativistic kinetic operator, G/K, exchange, IQA energy, or source-solver energy. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state(
    const char *wfx_path, int32_t wfx_state, const char *density_kind, int32_t *status_out);
/* Load a 4c density while selecting its matching active 2-RDM independently. wfx_state is positive
 * and local to the KRDM sequence; pair_wfx_state is zero or a positive ordinal local to the K2RDM
 * sequence. Zero selects no stored K2RDM; ordinary determinant inference remains available when
 * the selected 1-RDM determines the pair. The legacy load_state API retains same-ordinal behavior. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_state_pair(
    const char *wfx_path, int32_t wfx_state, const char *density_kind,
    int32_t pair_wfx_state, int32_t *status_out);
/* Choose the state used by project integration, on frame zero. Prefer state 1
 * CI_UNRELAXED with an active 2-RDM, then state 1 ZVEC_RELAXED, then state 1
 * CI_UNRELAXED, then the first declared block. In the absence of KRDM blocks
 * the explicit spinor occupation table can supply a DHF determinant. */
AIM_API aim_wfx_4c_density *aim_wfx_4c_density_load_project_state(const char *path, int32_t *status_out);
AIM_API void aim_wfx_4c_density_destroy(aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_state(
    const aim_wfx_4c_density *density,
    int32_t *wfx_state_out,
    char *density_kind_out,
    int32_t density_kind_capacity,
    int32_t *source_root_out,
    int32_t *source_symmetry_out,
    double *electron_count_out,
    double *rdm_trace_out);

/* Copy the selected state's spinor 1-RDM exactly as the loader read it: element (i, j) of the file's <Real Part> and
 * <Imag Part> goes to re_out[i * n + j] and im_out[i * n + j], with spinors in the file's order. n_spinors_out is
 * required and receives n. Pass both arrays NULL to query n; otherwise both are required, and capacity, the length of
 * each, must be at least n * n (AIM_ERR_RANGE if not). */
AIM_API int32_t aim_wfx_4c_density_get_rdm(
    const aim_wfx_4c_density *density,
    int32_t *n_spinors_out,
    int32_t capacity,
    double *re_out,  /* nullable together with im_out: [n * n] */
    double *im_out); /* nullable together with re_out: [n * n] */

AIM_API int32_t aim_wfx_4c_density_xc_info(
    const aim_wfx_4c_density *density,
    int32_t *xc_tier_out,
    double *trunc_residual_out,
    double *lambda_c_out);

AIM_API int32_t aim_wfx_4c_density_eval_pair_density(
    const aim_wfx_4c_density *density,
    aim_int n_pts,
    const double *r1_xyz_bohr,
    const double *r2_xyz_bohr,
    double *rho2_out,
    double *rho2_hartree_out,
    double *rho2_xc_out);

/* -------------------------------------------------------------------------
 * State checks: an exported state against the source program's own data
 * ------------------------------------------------------------------------- */
/* These functions compare arrays the caller supplies; reading the source program's files is the caller's task.
 * Complex matrices are row-major, with real and imaginary parts in separate arrays, and a modulus is hypot(re, im).
 * Each function returns AIM_OK whenever its inputs are valid, whatever the verdict, which is in the report; invalid
 * or non-finite inputs give AIM_ERR_ARG. */

/* The source matrix N is given in the WFX spinor order (n x n), */
#define AIM_STATE_NATIVE_SPINOR 1
/* or as a real (n/2) x (n/2) Kramers-pair matrix P, expanded to N(2p, 2q) = N(2p+1, 2q+1) = P(p, q)/2 and zero
 * elsewhere: spinors 2p and 2p+1 form pair p (a spin-free density summed over spin, as for MP2 with nz = 1). */
#define AIM_STATE_NATIVE_KRAMERS_PAIR 2

typedef struct aim_state_rdm_report {
    int32_t n_spinors;
    int32_t matches;                    /* max_abs_difference <= tolerance */
    int32_t control_supplied;
    int32_t control_rejected;           /* a control was supplied and its difference exceeds the tolerance */
    double  max_abs_difference;         /* max over i, j of |W(i,j) - N(i,j)| */
    double  control_max_abs_difference; /* the same for the control; 0 when none was supplied */
    double  wfx_hermiticity;            /* max over i, j of |W(i,j) - conj(W(j,i))| */
    double  native_hermiticity;         /* the same for N */
    double  wfx_trace_re, wfx_trace_im;
    double  native_trace_re, native_trace_im;
} aim_state_rdm_report;

/* Spinor 1-RDM check, for any route that exports one selected state (MP2, CCSDG, COSCI, LUCIAREL): compares the WFX
 * matrix W (n x n; from aim_wfx_4c_density_get_rdm, for instance) with the source program's matrix N, given in
 * native_form. An optional control, a deliberately wrong matrix in the same form, must be rejected. native_im and
 * control_im may be NULL for a real matrix and must be NULL in the Kramers-pair form; control_re NULL means no
 * control. tolerance must be positive. */
AIM_API int32_t aim_state_check_rdm(
    int32_t n_spinors,
    const double *wfx_re,
    const double *wfx_im,
    int32_t native_form,
    const double *native_re,
    const double *native_im,  /* nullable */
    const double *control_re, /* nullable */
    const double *control_im, /* nullable */
    double tolerance,
    aim_state_rdm_report *report_out);

typedef struct aim_state_spectral_report {
    int32_t n_negative_occupations;
    int32_t occupations_admissible; /* negative_occupation_l1 and -occupation_min are <= occupation_bound */
    int32_t within_bound;           /* residual_max and residual_frobenius <= residual_bound */
    int32_t n_negative_weights;
    double  occupation_min, occupation_max;
    double  negative_occupation_l1; /* minus the sum of the negative occupations */
    double  residual_max;           /* max over i, j of |R(i,j) - D(i,j)|, with R = V diag(occupations) V^H */
    double  residual_frobenius;     /* Frobenius norm of R - D */
    double  residual_bound;         /* 100 DBL_EPSILON n max(1, max over i, j of |D(i,j)|) */
    double  negative_weight_sum;    /* sum of the negative channel weights */
} aim_state_spectral_report;

/* Spectral check (COSCI): the recorded natural occupations and natural spinors must rebuild the source 1-RDM D
 * (n x n). V is n x n_support, row-major (V(i,k) at v[i * n_support + k]), with 1 <= n_support <= n. weights are the
 * signed channel weights (n_weights >= 0, NULL when n_weights is 0); their negative entries are counted and summed.
 * occupation_bound must be positive. */
AIM_API int32_t aim_state_check_spectral(
    int32_t n,
    int32_t n_support,
    const double *d_re,
    const double *d_im,
    const double *v_re,
    const double *v_im,
    const double *occupations,
    double occupation_bound,
    int32_t n_weights,
    const double *weights, /* nullable when n_weights is 0 */
    aim_state_spectral_report *report_out);

/* Tolerances of the SCF reference check. A scaled comparison of two numbers a and b has the value
 * |a - b| / (atol + rtol max(|a|, |b|)) and passes when the maximum of its values is <= 1. The fifth tolerance bounds
 * a relative Frobenius difference directly. The numbers in brackets are the published bounds, which a NULL pointer
 * selects; a tolerance that is supplied must be finite and positive. */
typedef struct aim_state_scf_tolerances {
    double occupation_atol, occupation_rtol; /* pair occupations (1e-13, 1e-13) */
    double energy_atol, energy_rtol;         /* pair energies (1e-10, 1e-12) */
    double rdm_relative_frobenius;           /* primitive 1-RDMs, large and small component each (1e-12) */
    double density_atol, density_rtol;       /* density at the probe points (2e-10, 2e-11) */
} aim_state_scf_tolerances;

/* Every difference is the WFX side minus the native side, and the report gives its absolute value. A "_scaled" field is
 * the maximum of the scaled differences described at aim_state_scf_tolerances. */
typedef struct aim_state_scf_report {
    int32_t n_pairs;
    int32_t n_probes;
    int32_t occupations_match;  /* occupation_max_scaled <= 1 */
    int32_t energies_match;     /* energy_max_scaled <= 1 */
    int32_t rdm_match;          /* large_relative_frobenius and small_relative_frobenius <= rdm_relative_frobenius */
    int32_t density_match;      /* density_max_scaled <= 1 */
    double  occupation_max_abs, occupation_max_scaled; /* over the pairs k: |WFX n_k - native n_k| */
    double  energy_max_abs, energy_max_scaled;         /* over the pairs k: |WFX energy - native energy| */
    double  large_max_abs;                             /* max over p, q of |D_WFX(p, q) - D_native(p, q)|, large */
    double  large_relative_frobenius;                  /* ||D_WFX - D_native||_F / max(1, ||D_WFX||_F, ||D_native||_F) */
    double  small_max_abs;                             /* the same two numbers for the small component */
    double  small_relative_frobenius;
    double  density_max_abs, density_max_scaled;       /* over the probes j: |rho_WFX(j) - rho_native(j)| */
    double  wfx_electrons, native_electrons;           /* the sums of the WFX and of the native pair occupations */
} aim_state_scf_report;

/* SCF reference check, for a Kramers-restricted four-component SCF reference exported as Kramers pairs: compares the
 * pair occupations, the pair energies, the spin-summed primitive 1-RDMs and the density at fixed probe points of the
 * WFX with those of the source program's own orbitals.
 *
 * n_large and n_small are the numbers of primitives of the large and the small component, one shared primitive basis
 * for both sides. The caller has already unfolded the source program's contracted orbitals onto the WFX primitives, so
 * that wfx_large and native_large (and wfx_small and native_small) have the same shape [n_pairs][n_prim][4] and refer
 * to the same primitives in the same order; large_values and small_values are the primitives themselves, evaluated at
 * the probe points, [n_probes][n_prim] (the caller fixes the points). This function does no unfolding and reads no
 * files. All arrays are row-major; the four numbers of a primitive are the quaternion components Q0 to Q3 of one pair.
 * The pairs are the electronic Kramers pairs, in the same order on both sides. Occupations are in electrons (2 for a
 * filled pair), so that they sum to the electron count.
 *
 * For each side and for each component the primitive 1-RDM is D(p, q) = sum over the pairs k of n_k times the sum over
 * c = 0..3 of Q[k][p][c] Q[k][q][c], with n_k the occupation of that side's pair k. It does not change when the
 * quaternion components of a pair are rotated by a phase, (Q0, Q1) and (Q2, Q3) each as a plane rotation by that
 * phase, so the arbitrary phase of each pair cannot make a correct export fail. The density at probe j is
 * rho(j) = sum over p, q of chi_L[j][p] D_L(p, q) chi_L[j][q] plus the same sum for the small component.
 *
 * tolerances is nullable: NULL selects the published bounds named in aim_state_scf_tolerances, which are, for the
 * occupations 1e-13 absolute and 1e-13 relative, for the energies 1e-10 absolute and 1e-12 relative, for the
 * primitive 1-RDM relative Frobenius difference 1e-12, and for the density 2e-10 absolute and 2e-11 relative. Each
 * scaled difference is |a - b| / (atol + rtol max(|a|, |b|)) and passes when its maximum is <= 1, with the comparison
 * done on the doubles themselves.
 *
 * Every sum runs in a fixed serial order (pairs, then primitives, then probes, each in ascending index), so repeated
 * calls agree bit for bit. Memory beyond the inputs is O(n_large + n_small + n_probes): the 1-RDMs are built one row at
 * a time. The function returns AIM_OK for valid input, whatever the verdicts, which are in the report; a null
 * pointer, a count below 1, a size that overflows, a non-finite input or an invalid tolerance gives AIM_ERR_ARG, and
 * a failed allocation AIM_ERR_NOMEM. */
AIM_API int32_t aim_state_check_scf(
    int32_t n_pairs,
    int32_t n_large,
    int32_t n_small,
    int32_t n_probes,
    const double *wfx_occupations,    /* [n_pairs] */
    const double *native_occupations, /* [n_pairs] */
    const double *wfx_energies,       /* [n_pairs] */
    const double *native_energies,    /* [n_pairs] */
    const double *wfx_large,          /* [n_pairs][n_large][4] */
    const double *native_large,       /* [n_pairs][n_large][4] */
    const double *wfx_small,          /* [n_pairs][n_small][4] */
    const double *native_small,       /* [n_pairs][n_small][4] */
    const double *large_values,       /* [n_probes][n_large] */
    const double *small_values,       /* [n_probes][n_small] */
    const aim_state_scf_tolerances *tolerances, /* nullable: the published bounds */
    aim_state_scf_report *report_out);

/* ---- The registry of candidate selector fields (First Principles page, section 9) -----------------------------------
 * A selector is the scalar field whose gradient flow defines the atoms. A candidate is scored by five marks:
 * M1 its boundary term is the one a deformation class of the axioms produces; M2 the regional kinetic and virial
 * energies close without anomaly; M3 it is nonnegative; M4 its basins partition space and are fixed by their peaks;
 * M5 charge may cross its boundary. A mark counts when it is shown to hold or does not apply to the field;
 * an open or failed mark does not count. Five marks: green (an admissible
 * selector); four: yellow (provisional: use it only with the failed mark reported on every result); three or fewer: red
 * (a diagnostic, never an atom definition). best_case_tier is the tier if every open mark were shown. The data is
 * site/first-principles/selectors.json and the table is generated from it; the functions evaluate no field. All
 * strings are static and owned by the library. */
enum { AIM_MARK_NO = 0, AIM_MARK_YES = 1, AIM_MARK_NA = 2, AIM_MARK_OPEN = 3 };
enum { AIM_TIER_RED = 0, AIM_TIER_YELLOW = 1, AIM_TIER_GREEN = 2 };

typedef struct aim_selector_info {
    const char *id;           /* short identifier, for example "rho" or "rho_u" */
    const char *alias;        /* the project's other name for the field, or "" */
    const char *field;        /* the field in words and symbols */
    const char *slice;        /* the slice it needs: "none", "named u" or "body frame" */
    int32_t     marks[5];     /* M1..M5: AIM_MARK_NO, _YES, _NA or _OPEN */
    int32_t     marks_met;    /* the number of marks equal to AIM_MARK_YES or AIM_MARK_NA */
    int32_t     tier;         /* AIM_TIER_GREEN, _YELLOW or _RED, from marks_met */
    int32_t     best_case_tier; /* the tier if every open mark were shown to hold */
    const char *verdict;      /* "admissible", "provisional", "diagnostic" or "open" */
    const char *note;         /* a remark, or "" */
} aim_selector_info;

AIM_API int32_t aim_selector_count(void);
/* Copy entry `index` (0 .. count-1) into *out. AIM_OK, or AIM_ERR_ARG for a null pointer or a bad index. */
AIM_API int32_t aim_selector_get(int32_t index, aim_selector_info *out);
/* The index of the entry with this id, or -1 if there is none. */
AIM_API int32_t aim_selector_find(const char *id);
/* The tier that five marks give under the rule above (a pure function of the marks), or AIM_ERR_ARG for null. */
AIM_API int32_t aim_selector_tier_of_marks(const int32_t marks[5]);

/* Export atom-centered primitives. Floating centers return AIM_ERR_UNSUPPORTED.
 * Wide-WFN holds real orbitals of Keith types 1..84. An imaginary coefficient,
 * higher Cartesian power, or EDF core density requires AIM-WFX-3.0. */
AIM_API int32_t aim_wfn_write_wide_wfn(const aim_wfn *wfn, const char *path);
AIM_API int32_t aim_wfn_write_wfx3(const aim_wfn *wfn, const char *path);

/* AIM-WFX-3.0 Electromagnetic Fields, Pulses, Frequency Response RDMs & Trajectory Frames */
enum aim_em_envelope {
    AIM_EM_ENV_STATIC      = 0,
    AIM_EM_ENV_CW          = 1, /* A * cos(omega*(t - t0) + phase) */
    AIM_EM_ENV_GAUSSIAN    = 2, /* A * exp(-0.5*((t - t0)/sigma)^2) * cos(...) */
    AIM_EM_ENV_SIN2        = 3, /* A * sin^2(pi*(t - t0)/dur) * cos(...) inside [t0, t0+dur] */
    AIM_EM_ENV_TRAPEZOIDAL = 4  /* 10% ramp-up, 80% flat-top, 10% ramp-down over [t0, t0+dur] */
};

typedef struct aim_em_pulse_mode {
    int32_t envelope;        /* enum aim_em_envelope */
    double  omega_au;
    double  damping_au;
    double  t0_au;
    double  duration_au;     /* sigma (GAUSSIAN) or full pulse width (SIN2 / TRAPEZOIDAL) */
    double  phase_rad;
    double  e_re[3];
    double  e_im[3];
    double  b_re[3];
    double  b_im[3];
    double  a_re[3];
    double  a_im[3];
} aim_em_pulse_mode;

typedef struct aim_em_field_spec {
    double   efield[3];
    double   bfield[3];
    double   gauge_origin[3];
    int32_t  has_gauge_origin;
    double   vec_potential[3];
    int32_t  has_vec_potential;
    int32_t  london_giao;
    double   time_au;
    int32_t  time_step_index;
    int32_t  n_pulse_modes;
} aim_em_field_spec;

typedef struct aim_freq_response_meta {
    int32_t block_index;
    char    label[64];
    double  omega_au;
    double  damping_au;
    int32_t is_4c;
    int32_t dim;
} aim_freq_response_meta;

typedef struct aim_wfx_frame_meta {
    int32_t frame_index;
    int32_t time_step_index;
    double  time_au;
    int32_t has_nuclear_velocities;
    int32_t has_external_field;
} aim_wfx_frame_meta;

AIM_API int32_t aim_wfn_get_em_field(const aim_wfn *wfn, aim_em_field_spec *spec_out);
AIM_API int32_t aim_wfn_set_em_field(aim_wfn *wfn, const aim_em_field_spec *spec);
AIM_API int32_t aim_wfn_get_em_pulse_modes(
    const aim_wfn *wfn, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out);
AIM_API int32_t aim_wfn_set_em_pulse_modes(
    aim_wfn *wfn, int32_t n_modes, const aim_em_pulse_mode *modes);

AIM_API int32_t aim_wfx_4c_density_get_em_field(
    const aim_wfx_4c_density *density, aim_em_field_spec *spec_out);
AIM_API int32_t aim_wfx_4c_density_get_em_pulse_modes(
    const aim_wfx_4c_density *density, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out);

AIM_API int32_t aim_em_field_eval_point(
    const aim_em_field_spec *spec,
    int32_t n_modes,
    const aim_em_pulse_mode *modes,
    double time_au,
    const double xyz_bohr[3],
    double e_out3[3],
    double b_out3[3],
    double a_out3[3]);

AIM_API int32_t aim_wfn_freq_response_1rdm_count(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_get_freq_response_1rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);
AIM_API int32_t aim_wfn_freq_response_2rdm_count(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_get_freq_response_2rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);

AIM_API int32_t aim_wfx_4c_density_freq_response_1rdm_count(const aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_freq_response_1rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);
AIM_API int32_t aim_wfx_4c_density_freq_response_2rdm_count(const aim_wfx_4c_density *density);
AIM_API int32_t aim_wfx_4c_density_get_freq_response_2rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out);

AIM_API int32_t aim_wfx_frame_count(const char *wfx_path, int32_t *status_out);
AIM_API aim_wfn *aim_wfx_load_frame(
    const char *wfx_path, int32_t frame_index, aim_wfx_frame_meta *meta_out, int32_t *status_out);
AIM_API int32_t aim_wfn_get_frame_meta(
    const aim_wfn *wfn, aim_wfx_frame_meta *meta_out, double *vel_out3n);
AIM_API int32_t aim_wfn_set_nuclear_velocities(aim_wfn *wfn, const double *vel_3n);
AIM_API int32_t aim_wfx_4c_frame_count(const char *wfx_path, int32_t *status_out);
AIM_API aim_wfx_4c_density *aim_wfx_4c_load_frame(
    const char *wfx_path, int32_t frame_index, int32_t wfx_state, const char *density_kind,
    aim_wfx_frame_meta *meta_out, int32_t *status_out);
/* Create a scalar WFX trajectory or append a complete scalar frame. An existing standalone WFX is
 * frame zero. Nuclear coordinates, orbital count and occupations may vary. Nuclear charges and
 * ordered primitive center indices, Cartesian powers and exponents must match frame zero
 * (AIM_ERR_ARG for a mismatch). A failed append preserves the previous file. */
AIM_API int32_t aim_wfx_append_frame(
    const char *wfx_path, const aim_wfn *frame_wfn, const aim_wfx_frame_meta *meta);

AIM_API int32_t aim_wfn_nao(const aim_wfn *wfn);
AIM_API int32_t aim_wfn_natoms(const aim_wfn *wfn);
AIM_API double  aim_wfn_nelec(const aim_wfn *wfn);
AIM_API void    aim_wfn_destroy(aim_wfn *wfn);

/* Flexible .xyz Parser (0, 1, 2, or arbitrary comment/header lines; Angstrom default or Bohr keyword) */
typedef struct aim_xyz_geometry {
    char    title[256];
    int32_t n_atoms;
    int32_t net_charge;
    int32_t multiplicity;      /* 0 when unspecified; use the lowest spin compatible with the electron count */
    int32_t units_were_bohr;
    int32_t n_header_lines;
    double *atomic_Z;         /* [n_atoms] */
    double *nuclear_mass_au;  /* [n_atoms], H/D/T nuclear mass, zero for ghost, NaN for unspecified heavier isotope */
    double *atom_xyz_bohr;    /* [3 * n_atoms] */
} aim_xyz_geometry;

AIM_API void aim_xyz_geometry_free(aim_xyz_geometry *g);
AIM_API int32_t aim_xyz_parse_buffer(
    const char *buf,
    size_t len,
    int32_t frame_index,
    aim_xyz_geometry *out);
AIM_API int32_t aim_xyz_parse_file(
    const char *path,
    int32_t frame_index,
    aim_xyz_geometry *out);
AIM_API aim_wfn *aim_wfn_from_xyz_file(
    aim_ctx *ctx,
    const char *xyz_path,
    int32_t charge_override_opt,
    int32_t has_charge_override,
    int32_t mult_override,
    double *scf_energy_out,
    int32_t *status_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_WFN_H */

/* include/aim/ints.h */
/*
 * aim/ints.h — Analytical McMurchie-Davidson 1e/2e/3c/DF integrals & external providers
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_INTS_H
#define AIM_INTS_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 4. Native Analytical McMurchie-Davidson 1e & 2e Molecular Integrals
 * ------------------------------------------------------------------------- */
AIM_API int32_t aim_md_int1e(
    const aim_wfn *wfn,
    double *S_out,     /* [nao * nao] nullable */
    double *T_out,     /* [nao * nao] nullable */
    double *Vnuc_out); /* [nao * nao] nullable */

AIM_API int32_t aim_md_int2e_full(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double *eri_out);  /* [nao * nao * nao * nao] chemists' (mu nu | kappa lambda) */

/* Shell-based integral handle. AOs sharing a centre, an angular momentum and an exponent list form a shell; the
 * handle holds the Hermite expansion of every primitive pair (memory O(nao^2)) and is read-only after creation, so
 * one handle may serve concurrent calls. Returns NULL for l > 8 or on allocation failure. */
typedef struct aim_ints aim_ints;

/* Screening threshold tau (hartree). A shell quartet is skipped when its Cauchy-Schwarz bound Q_ab Q_cd (J/K builds:
 * times the largest density element it multiplies) is below tau, and primitive quartets are skipped whose bounds sum
 * to less than tau per integral. For the dense integrals every element is therefore within about 2 tau of the
 * unscreened one, up to rounding. tau = 0 skips nothing. */
#define AIM_INTS_TAU_DEFAULT 1e-13

typedef struct aim_ints_stats {
    int64_t n_quartets;       /* unique shell quartets (J/K: summed over batches, same count) */
    int64_t n_screened;       /* shell quartets skipped */
    int64_t n_prim_screened;  /* primitive quartets skipped inside evaluated shell quartets */
    double  screened_bound;   /* largest bound of any skipped shell quartet */
    char    provider[40];     /* who computed the integrals: "internal" or "name version" */
} aim_ints_stats;

AIM_API aim_ints *aim_ints_create(const aim_wfn *wfn);
AIM_API void        aim_ints_destroy(aim_ints *ints);
AIM_API int32_t     aim_ints_nao(const aim_ints *ints);
AIM_API int32_t     aim_ints_nshells(const aim_ints *ints);

/* ao_out: nullable [nfunc] AO indices of the shell (not necessarily contiguous) */
AIM_API int32_t aim_ints_shell(
    const aim_ints *ints,
    int32_t shell,
    int32_t *l_out,
    int32_t *nfunc_out,
    int32_t *nprim_out,
    int32_t *ao_out);

/* Q_out[nshells * nshells]: |(ab|cd)| <= Q[a,b] Q[c,d] for all functions of the shells */
AIM_API int32_t aim_ints_schwarz(const aim_ints *ints, double *Q_out);

/* All integrals, eri_out[nao^4], threaded through ctx; results are bit-identical for any thread count */
AIM_API int32_t aim_ints_eri_dense(
    aim_ctx *ctx,
    const aim_ints *ints,
    double tau,
    double *eri_out,
    aim_ints_stats *stats_out /* nullable */);

/* Direct builds without nao^4 storage: J[d][mn] = sum_kl (mn|kl) D[d][kl], K[d][mn] = sum_kl (mk|nl) D[d][kl] for
 * n_dm densities, row-major [n_dm * nao * nao], D not necessarily symmetric. Screening uses the density elements a
 * quartet multiplies; tau bounds each skipped quartet, so the error of an element of J or K is a sum of such terms.
 * Bit-identical for any thread count. Memory: threads x (2 n_dm nao^2 + one quartet) beyond the handle. */
AIM_API int32_t aim_ints_jk(
    aim_ctx *ctx,
    const aim_ints *ints,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,                  /* nullable */
    double *K_out,                  /* nullable */
    aim_ints_stats *stats_out);   /* nullable */

/* Two- and three-centre Coulomb integrals over an auxiliary basis supplied by the caller (any aim_wfn, turned
 * into a handle with aim_ints_create): V_out[naux * naux] = (P|Q), out[nao * nao * naux] = (mn|P). Unscreened. */
AIM_API int32_t aim_ints_2c(const aim_ints *aux, double *V_out);
AIM_API int32_t aim_ints_3c(aim_ctx *ctx, const aim_ints *orb, const aim_ints *aux, double *out);

/* Density fitting in the Coulomb metric, (mn|kl) ~ sum_Q B[mn Q] B[kl Q]. The metric, scaled to unit diagonal, is
 * factorised by pivoted Cholesky; auxiliary functions whose pivot does not exceed lindep (> 0) are dropped as
 * linearly dependent and counted. The fitting error is measured exactly: residual r_mn = (mn|mn) - sum_Q B[mn Q]^2
 * (>= 0 up to rounding) bounds every element, |(mn|kl) - fit| <= sqrt(r_mn r_kl) <= max_residual.
 * Memory: nao^2 naux doubles. */
#define AIM_DF_LINDEP_DEFAULT 1e-12

typedef struct aim_df aim_df;

typedef struct aim_df_report {
    int32_t n_aux;                  /* auxiliary functions supplied */
    int32_t n_fit;                  /* kept; n_aux - n_fit were dropped as linearly dependent */
    double  smallest_pivot;         /* smallest kept pivot of the unit-diagonal metric */
    double  largest_dropped_pivot;  /* 0 if none was dropped */
    double  max_residual;           /* hartree */
    double  min_residual;           /* negative values show the rounding level */
} aim_df_report;

AIM_API aim_df *aim_df_create(
    aim_ctx *ctx,
    const aim_ints *orb,
    const aim_ints *aux,
    double lindep,
    aim_df_report *report_out /* nullable */);
AIM_API void    aim_df_destroy(aim_df *df);
AIM_API int32_t aim_df_residual(const aim_df *df, double *residual_out /* [nao * nao] */);
/* as aim_ints_jk, with the fitted integrals */
AIM_API int32_t aim_df_jk(
    aim_ctx *ctx,
    const aim_df *df,
    int32_t n_dm,
    const double *D,
    double *J_out,   /* nullable */
    double *K_out);  /* nullable */

/* The Boys function as the engine evaluates it: F_out[m_max + 1] = F_0..F_m_max(T), T >= 0, for m_max up to four
 * times the largest l in the handle, to better than 1e-14 relative (table with a bounded Taylor remainder below
 * T = 36, erf and upward recursion above). */
AIM_API int32_t aim_ints_boys(const aim_ints *ints, int32_t m_max, double T, double *F_out);

/* S, T and V_ne (each [nao * nao], nullable) from the handle's provider */
AIM_API int32_t aim_ints_int1e(const aim_ints *ints, double *S_out, double *T_out, double *Vnuc_out);

/* Optional external providers of the shell integrals. The internal engine is the default and the reference; a
 * provider is used only by a handle created with aim_ints_create_with_provider, and never as a fallback. The
 * library links none: a provider is a table of functions, filled by the caller or by the init symbol of a shared
 * library loaded explicitly with aim_ints_provider_load. Handles with a provider serve int1e, eri_shells,
 * schwarz, eri_dense and jk (shell-level screening only); two-/three-centre integrals and density fitting are
 * internal and refuse such handles.
 *
 * Contract. Function f of a shell is sum_k sum_c weights[(k * nfunc + f) * ncart + c] x^lx y^ly z^lz
 * exp(-exponents[k] r^2), r from center, ncart = (l+1)(l+2)/2 monomials with lx descending, then ly descending; all
 * normalisation is in the weights. Integral blocks are row-major in shell function order: pair_1e writes [na * nb]
 * blocks (nullable), eri_shells writes (ab|cd) into [na * nb * nc * nd]. Both must be callable concurrently on one
 * state and deterministic, and return AIM_OK or an error code. create returns NULL and sets *status on failure;
 * the views are valid only during the call. */
#define AIM_INTS_PROVIDER_ABI 1u

typedef struct aim_ints_shell_view {
    int32_t       l, nfunc, nprim;
    double        center[3];
    const double *exponents;   /* [nprim] */
    const double *weights;     /* [nprim * nfunc * ncart] */
} aim_ints_shell_view;

typedef struct aim_ints_provider {
    uint32_t    abi_version;   /* AIM_INTS_PROVIDER_ABI */
    const char *name;
    const char *version;
    void *(*create)(int32_t n_shells, const aim_ints_shell_view *shells, int32_t n_atoms, const double *atomic_Z,
                    const double *atom_xyz, int32_t *status);
    void (*destroy)(void *state);
    int32_t (*pair_1e)(const void *state, int32_t a, int32_t b, double *S, double *T, double *Vnuc);
    int32_t (*eri_shells)(const void *state, int32_t a, int32_t b, int32_t c, int32_t d, double *out);
} aim_ints_provider;

typedef int32_t (*aim_ints_provider_init_fn)(aim_ints_provider *provider_out);
typedef struct aim_ints_provider_dso aim_ints_provider_dso;

/* init_symbol NULL: "aim_ints_provider_init". Unload only after every handle using the provider is destroyed. */
AIM_API aim_ints_provider_dso *aim_ints_provider_load(
    const char *dso_path,
    const char *init_symbol,
    aim_ints_provider *provider_out,
    int32_t *status_out);
AIM_API void aim_ints_provider_unload(aim_ints_provider_dso *dso);

AIM_API aim_ints *aim_ints_create_with_provider(
    const aim_wfn *wfn,
    const aim_ints_provider *provider,
    int32_t *status_out /* nullable */);
AIM_API const char *aim_ints_provider_name(const aim_ints *ints);

/* (ab|cd) of one shell quartet, row-major out[na * nb * nc * nd] in the AO order of aim_ints_shell */
AIM_API int32_t aim_ints_eri_shells(
    const aim_ints *ints,
    int32_t a,
    int32_t b,
    int32_t c,
    int32_t d,
    double *out);

/* Scoured Operator Inventory (McMurchie-Davidson, libcint, libint2, gen1int) & Energy Recomputation */
typedef struct aim_int_operator_info {
    const char *id;
    const char *category;
    int32_t     components;
    const char *formula;
    int32_t     in_internal_md;
    int32_t     in_libcint;
    int32_t     in_libint2;
    int32_t     in_gen1int;
} aim_int_operator_info;

AIM_API int32_t aim_ints_operator_count(void);
AIM_API int32_t aim_ints_operator_get(int32_t index, aim_int_operator_info *out);

AIM_API int32_t aim_md_int1e_multipole(
    const aim_wfn *wfn,
    const double origin[3],
    int32_t max_order,
    double *dipole3_out,
    double *quad6_out);

/* Molecular charge dipole in e bohr for an all-electron AO density, including
 * the point nuclear charges. A null origin selects the Cartesian origin.
 * EDF cores and complex orbitals with magnetic London phases are unsupported. */
AIM_API int32_t aim_md_molecular_dipole(
    const aim_wfn *wfn, const double origin[3], double dipole_out[3]);

AIM_API int32_t aim_md_int1e_momentum(
    const aim_wfn *wfn,
    const double origin[3],
    double *lin_mom3_out,
    double *ang_mom3_out);

AIM_API int32_t aim_md_int1e_rel_scalar(
    const aim_wfn *wfn,
    double *mass_vel_out,
    double *darwin_out);

typedef struct aim_energy_breakdown {
    double e_kinetic;
    double e_Vnuc;
    double e_1e;
    double e_coulomb_J;
    double e_xc_or_K;
    double e_2e;
    double e_Vnn;
    double e_total;
    double e_mvd_rel_corr;
    char   provider[40];
    double e_uniform_electric; /* -E dot mu, total electronic and nuclear dipole about the coordinate origin */
} aim_energy_breakdown;

AIM_API int32_t aim_recompute_total_energy(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_ints *ints_opt,  /* nullable, matching AO basis and nuclear geometry/charges */
    aim_energy_breakdown *out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_INTS_H */

/* include/aim/jet.h */
/*
 * aim/jet.h — Analytical AO & density jets (up to 6th order) and batch evaluators
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_JET_H
#define AIM_JET_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 5. Analytic Density, Gradient, Hessian, Kinetic (G, K), & Lagrangian Jets
 * ------------------------------------------------------------------------- */
/* Every basis function and its derivatives at one point, to order deriv_order = 0 .. AIM_AO_JET_MAX_ORDER:
 * ao_out[comp * nao + mu] for comp < AIM_AO_JET_NCOMP(deriv_order), nao = aim_wfn_nao(wfn). Components are ordered
 * by total order, then by the power of d/dx descending, then of d/dy descending (value; x, y, z; xx, xy, xz, yy, yz,
 * zz; xxx, xxy, xxz, ...): component (lx, ly, lz) is AIM_AO_JET_INDEX(lx, ly, lz) (CONVENTIONS.md Section 4.5).
 * The components of orders 0 to 2 are computed as for deriv_order 2 whatever the order asked for (the same bits under
 * the floating-point model of Section 4.6). This function makes no precision
 * judgment: AIM_OK says nothing about how many digits survive where terms cancel (aim_eval_density_jet judges the
 * density's derivatives). AIM_ERR_ARG, with nothing written, for a NULL pointer or deriv_order outside the range. */
AIM_API int32_t aim_eval_ao_jet(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *ao_out);

/* The density and its derivatives of order 0 to 2, and G and K, at many points (K - G = -lap rho / 4). It makes no
 * precision judgment and cannot see cancellation across orbital coefficients: a density from a .wfn or .wfx file can
 * lose every digit there with AIM_OK. aim_eval_density_jet judges the density's derivatives.
 * Returns AIM_OK; AIM_ERR_ARG, with nothing written, for a NULL wfn, n_pts below 0, NULL xyz_pts with points to
 * evaluate, or deriv_order outside 0 to 2; AIM_ERR_NOMEM when a worker could not allocate its scratch, or when the
 * n_pts bytes that record this could not be had: the outputs of the points of a worker that failed are then not
 * written, and the others are. */
AIM_API int32_t aim_eval_density_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t compute_kinetic,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out,
    double *G_out,
    double *K_out);

/* The density rho = sum_i n_i |psi_i|^2, with <EDF> core densities, and its derivatives at one point, to order
 * deriv_order = 0 .. AIM_AO_JET_MAX_ORDER, judged by a bound of their rounding error (CONVENTIONS.md Section 4.6):
 * rho_out[comp] for comp < AIM_AO_JET_NCOMP(deriv_order), in the order of AIM_AO_JET_INDEX. Orders 0 to 2 are the
 * bits of aim_eval_density_batch; as there, orbitals of occupation exactly 0 are left out, of rho_out and of
 * bound_out alike. The identity of bits, with the batch and between the orders asked, needs floating point evaluated
 * expression by expression (CONVENTIONS.md Section 4.6): compile the library or its hosted copy with
 * -ffp-contract=off, not as gnu17 with -march=native, which contracts across statements. Under icx the sources set
 * precise floating point themselves.
 *   bound_out (nullable, same size) bounds each |computed - exact|, to first order in DBL_EPSILON / 2, from the basis
 *     functions through the orbital contraction and the product rule. The stored weights, exponents and coefficients are
 *     taken as exact; underflow is not included. Section 4.6 gives the condition under which the underflow of one
 *     basis-function term stays below the floor; the contraction and the product rule can magnify it beyond.
 *   estimate_out (nullable, same size) is the same with less charged to each term. It is NOT a bound: errors exceed it.
 *   imprecise_out (nullable) has bit n set when order n is imprecise: some derivative of order n or its bound is not
 *     finite, or some bound is above both sqrt(DBL_EPSILON) times the size of order n and AIM_DENSITY_JET_FLOOR. The
 *     size of an order is the Frobenius norm of all its derivatives at the point. An order that vanishes as a whole, its
 *     size not above the same norm of its bounds (as at a critical point, an inversion center or a node), is judged also
 *     against T_m AIM_DENSITY_JET_LENGTH^(m - n) for the higher orders m that keep their digits, T_m their sizes.
 * Returns AIM_OK, or AIM_ERR_PRECISION with every output written when some order up to deriv_order is imprecise;
 * AIM_ERR_ARG, with nothing written, for a NULL wfn, xyz or rho_out, deriv_order outside the range or a coordinate
 * that is not finite; AIM_ERR_NOMEM. */
AIM_API int32_t aim_eval_density_jet(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *bound_out,
    double *estimate_out,
    int32_t *imprecise_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_JET_H */

/* include/aim/topology.h */
/*
 * aim/topology.h — Critical points, multipole approximate density, persistence & spacetime CPs
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TOPOLOGY_H
#define AIM_TOPOLOGY_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 6. Critical Points, Bond Paths, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */
/* Newton refinement of one critical point from seed_xyz, followed by the sampled local test (the "certify" in these
 * two names is historical). Returns AIM_OK for a Newton step below 1e-8 bohr or an exact zero gradient and Hessian
 * at positive density (rank zero, which does not pass the local test). Returns
 * AIM_ERR_CONVERGE when it did not; cp_out then holds the last iterate, with local_test_passed = 0 and
 * krawczyk_radius = -1, and its type does not describe a critical point. Other negative values leave cp_out
 * untouched. A positive krawczyk_box_halfwidth is the initial trial halfwidth; the sampled box is halved until the
 * contraction test passes or reaches the coordinate-resolution floor. A value <= 0 selects an initial 1e-4 bohr.
 * The initial halfwidth is raised to the resolution floor when necessary. No threshold is absolute in the density:
 * convergence is judged on the step, rank relative to the largest Hessian eigenvalue (1e-10). */
AIM_API int32_t aim_refine_and_certify_cp(
    const aim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    aim_cp *cp_out);

AIM_API int32_t aim_certify_cp_flat(
    const aim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    double *out_buf14);

/* -------------------------------------------------------------------------
 * Critical-point search of a molecular density
 *
 * A sampled multistart Newton search (seeds from the geometry, from the points already found, and from a
 * deterministic low-discrepancy sequence in a box about the nuclei), refined in rounds. It carries no completeness
 * guarantee: points can be missed. The Poincare-Hopf sum n - b + r - c of the points found is reported as computed.
 * When the superlevel set rho >= rho_floor is compact (the density is below rho_floor outside a box), with every
 * critical point in it listed and none degenerate, the sum is the Euler characteristic of the region rho >= rho_floor,
 * which is 1 when that region is a ball, as for most molecules. A density with zero surfaces,
 * as one orbital that a diffuse basis makes change sign far out (H2+ in aug-cc-pVQZ: two maxima of 5.5e-10 beyond a
 * closed zero surface), splits the region, and the sum is then that of its parts: AIM_CPS_SEPARATE_REGIONS says that
 * no listed bond point joins all the listed maxima (each path is followed for at most 4000 steps of at most 0.3 bohr,
 * so a maximum more than about 1200 bohr along a path is not joined, and a path from a bond point that leaves the
 * search box or reaches no listed maximum joins nothing), and aim_cp_regions numbers the regions. So a sum other
 * than 1 means points are missing (or lie outside the box or are degenerate), the superlevel set is not compact, or
 * rho >= rho_floor is not a ball; a sum of 1 does not show that none are missing. The local_test_passed member of
 * aim_cp is a contraction test sampled at 27 points of a box. Its initial halfwidth is reduced until the test passes
 * or reaches coordinate resolution; it is not an interval proof. The result is the same
 * for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum aim_cp_search_flag {
    AIM_CPS_PH_MISMATCH        = 1,  /* n - b + r - c != 1 */
    AIM_CPS_TRUNCATED          = 2,  /* more points found than max_cps */
    AIM_CPS_DEGENERATE_POINTS  = 4,  /* rank < 3 zeros of grad rho were reached; not listed or counted */
    AIM_CPS_LOCAL_TEST_FAILED  = 8,  /* some listed points fail the sampled contraction test */
    AIM_CPS_STILL_FINDING      = 16, /* the last round still added points */
    AIM_CPS_BELOW_FLOOR_ZEROS  = 32, /* zeros of grad rho below rho_floor were reached and discarded */
    AIM_CPS_DENSITY_AT_BOX     = 64, /* rho >= rho_floor on a face of the box: points may lie outside it */
    AIM_CPS_SOURCE_FAILED      = 128, /* the density callback failed: nothing else in the report is a result */
    AIM_CPS_SEPARATE_REGIONS   = 256  /* no listed bond point joins all the listed maxima into one region, as far as
                                         * the paths from them reach listed maxima inside the box */
};

typedef struct aim_cp_search_options {
    double  rho_floor;    /* points of lower density are not reported; <= 0 selects 1e-10 */
    double  box_margin;   /* search box margin beyond the nuclei in bohr; <= 0 selects 12 */
    int32_t max_rounds;   /* refinement rounds after the geometric round; <= 0 selects 6 */
    int32_t reserved;     /* set to 0 */
} aim_cp_search_options;

typedef struct aim_cp_search_report {
    int32_t status_flags;       /* OR of enum aim_cp_search_flag */
    int32_t n_found;            /* non-degenerate points found */
    int32_t n_written;          /* points stored in cps_out */
    int32_t counts_nbrc[4];     /* over all n_found points */
    int32_t euler;              /* n - b + r - c of those counts */
    int32_t n_degenerate;       /* distinct degenerate zeros reached; a continuum of them gives many */
    int32_t n_local_test_failed;
    int32_t rounds;             /* refinement rounds run */
    int32_t n_new_last_round;   /* non-degenerate points first reached in the last round */
    int32_t source_status;      /* the callback's status when AIM_CPS_SOURCE_FAILED is set, else 0 */
    int64_t n_seeds;            /* Newton iterations started (seeds at or above the floor) */
    int64_t n_unconverged;
    int64_t n_left_region;      /* left the box or fell far below the floor */
    int64_t n_below_floor;      /* converged below the floor and discarded */
    double  rho_floor;
    double  box_lo[3];
    double  box_hi[3];
    double  box_face_rho_max;   /* largest density sampled on a 41 x 41 mesh of each box face */
} aim_cp_search_report;

/* A real density seen by the search. eval writes rho at xyz, and for deriv_order 2 also grad[3] and the row-major
 * hess[9] (both NULL for deriv_order 0); it returns AIM_OK or a negative status. The values must be finite wherever
 * it is called in the box: a value that is not counts as a failure with AIM_ERR_RANGE. A failure ends the search: that
 * status is returned (AIM_ERR_ARG for a positive one) and report carries AIM_CPS_SOURCE_FAILED, which tells a
 * callback's AIM_ERR_RANGE or AIM_ERR_CONVERGE apart from the search's own. It is called concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic.
 * The centres (usually the nuclei, at least one) fix the search box and the geometric seeds. */
typedef int32_t (*aim_density_jet_fn)(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                        double *rho, double grad[3], double hess[9]);

typedef struct aim_density_source {
    aim_density_jet_fn eval;
    void           *user;
    aim_int       n_scratch;
    int32_t         n_centers;
    int32_t         n_extra_seeds;   /* optional further seeds */
    int32_t         n_mirror_planes; /* optional symmetry planes (r - mirror_point) . n = 0 of the caller, used only for
                                      * seeding; aim_search_critical_points takes none from a wavefunction in 1.7.1 */
    int32_t         reserved;        /* set to 0 */
    const double   *center_xyz;      /* [3 * n_centers] */
    const double   *extra_seed_xyz;  /* [3 * n_extra_seeds] */
    const double   *mirror_point;    /* [3] */
    const double   *mirror_normals;  /* [3 * n_mirror_planes], unit vectors */
} aim_density_source;

/* An approximate density that guides the ray integration of the basins (aim_integrate_atom_adaptive_flat and the
 * other ray entry points that take a context). The integrator finds each interatomic surface along a ray by bisection,
 * and each step is an ascent on the exact density. With a guide the bisection is first run on the guide, down to a
 * width where the guide is trusted; the exact density then checks the two ends of that interval, and the exact
 * bisection resumes inside it. A proposal that the exact density does not confirm is dropped (the call then costs two
 * ascents more than without a guide) and the bisection runs as before, so a guide changes the cost and not the
 * surface: the crossing it ends with is the crossing between the same two exactly confirmed points. A bad guide
 * therefore costs time and cannot change a result beyond the bisection width. A guide helps when the exact density is
 * expensive (a large basis, many core functions, a heavy atom) or hard to climb.
 *
 * guide->eval is called with deriv_order 0 (rho), deriv_order 1 (rho and grad[3], hess NULL), and deriv_order 2
 * (rho, grad[3], and hess[9] when BK natural-flow pre-refines angular patches and seeds critical points for
 * aim_integrate_density_basins / _flow / _flow_source), concurrently, each caller with its own scratch of
 * guide->n_scratch doubles, and must be deterministic; rho must be positive where the exact density is. On small
 * wavefunctions (below ~250 AOs) evaluating the guide can cost more than the exact basis; the guide helps when
 * the exact density is expensive (large nao, many core primitives, heavy atoms, 4c spinors) or hard to climb.
 * The multipole approximate density (aim_multipole_approx_density_as_source) is such a source. Only eval, user and n_scratch are
 * read; the attractors and centers are those of the wavefunction. The context copies the structure, not what user
 * points to: that, and the callback, must stay valid until the guide is cleared (guide NULL) or the context is
 * destroyed. The guide is optional and off by default. AIM_ERR_ARG for a NULL eval or a negative n_scratch. */
AIM_API int32_t aim_ctx_set_basin_guide(aim_ctx *ctx, const aim_density_source *guide);

/* Evaluate the selected four-component J^0 field at one Cartesian point in bohr. rho_out is required; grad_out
 * and hess_out are optional, and are written when deriv_order is at least one or two. The density is the real-space
 * contraction of the selected full-complex spinor 1-RDM with the explicit quaternion/Kramers spinor basis. */
AIM_API int32_t aim_wfx_4c_density_eval_point(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9]);

/* Adapt a loaded 4C J^0 handle to the general density-source interface. source_out's pointers refer into density,
 * so the handle must outlive every use of the source. Each concurrent callback requires n_scratch doubles, as set
 * by this function. This enables density-only critical-point search through aim_search_critical_points_source. */
AIM_API int32_t aim_wfx_4c_density_as_source(
    const aim_wfx_4c_density *density,
    aim_density_source *source_out);

/* As aim_search_critical_points, for any density source */
AIM_API int32_t aim_search_critical_points_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* options may be NULL. Returns AIM_OK, AIM_ERR_RANGE if truncated, else AIM_ERR_CONVERGE if the Poincare-Hopf
 * sum is not 1; in all three cases cps_out (up to max_cps points, in order of discovery) and report are filled.
 * Past the argument checks report is always written (zeroed first); on any other failure it holds no result, and
 * cps_out is not written. */
AIM_API int32_t aim_search_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report);

/* Flat form for foreign-function callers: cps_out14[14 * max_cps] as aim_certify_cp_flat; report_out20 =
 * {status_flags, n_found, n_written, n, b, r, c, euler, n_degenerate, n_local_test_failed, rounds, n_new_last_round,
 *  n_seeds, n_unconverged, n_left_region, n_below_floor, rho_floor, box_lo_x, box_hi_x, box_face_rho_max} */
AIM_API int32_t aim_search_critical_points_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20);

/* The regions of rho >= rho_floor as the listed bond points show them: two maxima at or above the floor share a region
 * when both rising paths from a listed bond point at or above the floor end on them, directly or through other maxima,
 * without falling below rho_floor at the points where it is tested: the density is sampled at the start, the middle and
 * the end of each step, so a zero of the density that lies between two samples is not detected. A path follows steepest
 * ascent for at most 4000 steps of at most 0.3 bohr and, where
 * that stalls on a saddle (as along a symmetry axis into a ring point), goes on along an ascending eigenvector, at most
 * eight times along one path; a maximum more than about 1200 bohr along a path, or beyond a ninth saddle, is therefore
 * not joined (in the search AIM_CPS_SEPARATE_REGIONS is set, and aim_cp_regions returns AIM_ERR_CONVERGE). Each maximum's capture ball (at most 0.01 bohr) is shrunk on
 * 26 sample directions and checked at three interior points of the capture segment to stay at or above rho_floor; a
 * narrower below-floor feature missing those samples is a limit. Separate regions mean that no listed bond point joins
 * them: the density may fall below the floor between them, as across a zero surface, a bond point may be missing from
 * the list, or a path may not reach its maximum.
 *   cps[n_cps]: critical points of this density as the search lists them (xyz, rho and type are read; coordinates must
 *     be finite, within 1e6 bohr of the origin, and at least 1e-4 bohr apart, and rho must be finite);
 *   region_out[n_cps]: for a maximum at or above the floor its region, numbered from 0 in the order of the first maximum
 *     of each; for a bond point at or above the floor whose paths both end on such maxima, their region; else -1;
 *   n_regions_out: the number of regions.
 * rho_floor <= 0 selects 1e-10; give the floor of the search. Returns AIM_OK; AIM_ERR_CONVERGE, with every output
 * written, when a path from a bond point at or above the floor ends on no listed maximum, so that regions may be counted
 * apart; or, with nothing written, AIM_ERR_ARG (NULL pointers, n_cps < 0, non-finite rho_floor or cps xyz/rho, a
 * coordinate beyond 1e6 bohr, or two cps closer than 1e-4 bohr), AIM_ERR_NOMEM (allocation failure), or
 * AIM_ERR_RANGE (a density or derivative evaluation is not finite). */
AIM_API int32_t aim_cp_regions(
    const aim_wfn *wfn,
    double rho_floor,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t *region_out,
    int32_t *n_regions_out);

/* The search above with default options. Returns the number of points stored (<= max_cps), or a negative status;
 * counts_nbrc_out and euler_out cover all points found. It does not signal a Poincare-Hopf mismatch or truncation
 * through its return value, and discards every other report flag (density at the box, failed local tests, degenerate
 * zeros, still finding, separate regions): check *euler_out, or call aim_search_critical_points. This search costs one to two orders of
 * magnitude more CPU time than that of libaim 1.6.0. */
AIM_API int32_t aim_find_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_cps,
    aim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out);

/* -------------------------------------------------------------------------
 * The multipole approximate density
 *
 * A sum over the centers of the density's atomic pieces (Becke's partition of unity), each expanded about its center
 * in real solid harmonics S_lm = r^l Y_lm up to degree lmax, with cubic-spline radial functions of t = r^2 (the log of
 * the l = 0 function and the ratios to it for l > 0). Beyond the last node the log of the l = 0 function goes on
 * linearly, with the slope that the spline has there, and the ratios stay at their last values: the multipole approximate density is
 * continuous at the join, but its gradient and Hessian are not in general. It is built from the density itself, from
 * values of order 0 on shells about each center (a Gauss-Legendre by equally spaced rule of 2 (lmax + 2)^2 points on
 * each shell, exact for polynomials of degree 2 lmax + 3, at radii r_min q^i, q the radial ratio; the last radius is
 * no farther than the nearest face of the box that margin bohr beyond the centers makes, and the shells end where the
 * density of the shell has fallen below a trillionth of the floor), and is evaluated with analytic first and second
 * derivatives. Its cost does not depend on the size of the density's own basis, so it is a small fraction of the cost of
 * the density for a wavefunction of ordinary size, and it need not be one for a density that is cheap itself. It is an
 * approximation, wrong by an amount that the search estimates by sampling and does not bound. The construction splines
 * the log of the l = 0 function and the ratios to it, so it needs the density to be positive at every center: a
 * density that is zero or not positive at a center, and a box that does not reach twice the innermost radius of a
 * center, are refused with AIM_ERR_RANGE. The partition and the radial nodes are chosen by the library: for a
 * aim_wfn the partition uses the nuclear charges (Bragg-Slater radii) and the innermost radius
 * r_min = 0.02 / sqrt(2 alpha) of the tightest primitive on each center; for a density source neither is known, the
 * centers are treated alike and r_min is 1e-3 bohr. The harmonics are real and orthonormal, without the Condon-Shortley
 * phase.
 * ------------------------------------------------------------------------- */

typedef struct aim_multipole_approx_density_options {
    int32_t lmax;          /* highest degree of the harmonics, 0..8; <= 0 selects 0 */
    int32_t reserved;      /* set to 0 */
    double  rho_floor;     /* the radial profile of a center is not followed below this density; <= 0 selects 1e-10 */
    double  box_margin;    /* the profile of a center reaches the nearest face of the box this far (bohr) beyond the centers; <= 0 selects 12 */
    double  radial_ratio;  /* ratio of consecutive radial nodes, in (1, 4]; <= 0 selects 1.46 for lmax 0, 1.33 for 1 and 2, 1.21 above */
} aim_multipole_approx_density_options;

/* Build the multipole approximate density source or of a wavefunction's density (NULL options select the defaults). Returns
 * NULL with *status_out (may be NULL) AIM_ERR_ARG (a source that the exact search would refuse, or options out of
 * range), AIM_ERR_NOMEM, AIM_ERR_RANGE (a value of the density that is not finite, a density that is not positive at
 * a center, a box too small for a shell, or more nodes than 4000), or the status of a failing density callback (a
 * positive status as AIM_ERR_ARG, as the search gives it). The callback is called with order 0 only, concurrently,
 * each caller with its own scratch of n_scratch doubles. The result is the same for every backend and thread count.
 * Release it with aim_multipole_approx_density_destroy. */
AIM_API aim_multipole_approx_density *aim_multipole_approx_density_build_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density_options *options,
    int32_t *status_out);

AIM_API aim_multipole_approx_density *aim_multipole_approx_density_build_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *options,
    int32_t *status_out);

/* The multipole approximate density and its derivatives at n_pts points (deriv_order 0, 1 or 2: rho_out[n], grad_out[3 n], hess_out[9 n]
 * row-major; the arrays of the orders not asked for may be NULL). AIM_ERR_ARG for arguments out of range and for a
 * coordinate that is not finite; AIM_ERR_RANGE when a value is not finite (a point so far out that its squared
 * distance overflows), the outputs from that point on then being undefined. */
AIM_API int32_t aim_multipole_approx_density_eval(
    const aim_multipole_approx_density *approx_density,
    aim_int n_pts,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* The multipole approximate density as a density source (for aim_search_critical_points_source or any other user of one); the multipole approximate density
 * must outlive it. */
AIM_API int32_t aim_multipole_approx_density_as_source(const aim_multipole_approx_density *approx_density, aim_density_source *source_out);

AIM_API void aim_multipole_approx_density_destroy(aim_multipole_approx_density *approx_density);

/* -------------------------------------------------------------------------
 * Multipole-approximate-density-seeded critical-point search (opt-in)
 *
 * The search builds the multipole approximate density (density values of order 0 on atom-centered shells), estimates its error from the
 * density and its gradient at points that the build did not use, searches the multipole approximate density for critical points with the
 * exact search's own multistart Newton (cheap: no density call), and refines each point it finds by Newton's method on
 * the density itself. It then runs the search of aim_search_critical_points_source on the density over the danger
 * zone alone, with the refined points as seeds. Every point it returns was reached by Newton's method on the density
 * and went through the sampled local test of the exact search, whose result it carries in local_test_passed: a point
 * that fails the test is listed and flagged, as in the exact search. No point comes from the multipole approximate density.
 *
 * The danger zone is the set of points where the multipole approximate density cannot rule out a zero of grad rho: |grad rho~| <= L ||hess
 * rho~||_F (Frobenius norm), and the larger of rho~ and its spherical part (the terms of degree 0) is at least
 * 1e-4 rho_floor. Where rho~ itself is not positive (the harmonics of degree 1 and up can take it through zero where
 * the density is small) the gradient test is not applied. L is a length, set for each decade of rho~ at 1.5 times the
 * largest value of |grad rho - grad rho~| / ||hess rho~||_F on the validation sample and at the refined points in that
 * decade and the decades beside it (a decade without a sample takes the nearest one that has). The validation sample is
 * the density and its gradient at the geometric means of neighboring radial nodes, in the directions of the angular
 * rule shifted by half a step, along the six coordinate half-axes and towards and away from each of the six nearest
 * other centers. A seed outside the zone does not start; the nuclei and the caller's extra seeds (and with them the
 * refined points) always do. The 41 x 41 mesh of each box face is evaluated only where the same screen is passed, so
 * box_face_rho_max and AIM_CPS_DENSITY_AT_BOX rest on those points. Where the sample shows the multipole approximate density to be poor,
 * the zone grows, and the saving is then only that of the screens. Where the sample does not reach, the zone cannot
 * grow: a feature of the density that no center expands (a narrow bump away from every center) is carried only by
 * the harmonics of the centers, and the sample may not see it. List every center of the density (for a wavefunction
 * the nuclei are the centers). tests/test_multipole_approx_density.c has a density with such a bump: the seeded search finds it only
 * when the center of the bump is listed.
 *
 * Checks. If the Poincare-Hopf sum of the points found is not 1 (AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM), or a guaranteed pair
 * of the multipole approximate density has no counterpart among them (_PAIR), the full exact search runs and its result is returned, bit
 * for bit that of aim_search_critical_points_source (both checks look at every point found, whether or not max_cps
 * cuts the list that is returned). The calls of the failed attempt stay in the count. The attempt stops at the end of
 * its third round when its sum is not 1, where the exact search would go on to its last; when the pair check fails
 * the attempt has run to its end, and the fallback costs the exact search plus the whole attempt, which has come to
 * as many calls as the exact search itself (in the sweep of random models, case random of tests/test_multipole_approx_density.c, the
 * worst seeded search took about twice the calls of the exact one), and has no bound. So the cost of a seeded search
 * is not at most that of the exact one; the report gives the calls of each phase.
 *
 * What the multipole approximate density guarantees, and what it does not. If |rho - rho~| <= eps over the box, the stability theorem of
 * persistence diagrams (Cohen-Steiner, Edelsbrunner and Harer, 2007) gives every persistence pair of rho~ whose
 * persistence exceeds 2 eps a pair of rho whose critical values are within eps of its own. The persistence pairs of the
 * multipole approximate density are those of dimension 0 (a maximum, the bond point at which it joins a higher one) and dimension 2 (a ring
 * point, the cage or the outside it joins), found by following gradient paths from each bond and ring point; bond points
 * and ring points that only close and fill cycles (dimension 1) are counted in n_loops and not paired. eps is taken
 * for each pair in its own window, from the lowest density up to its higher critical value plus its persistence: where
 * the density and the multipole approximate density are both above the window they are not compared, so the cores do not enter. A guaranteed
 * pair is matched when both its points have a counterpart among the points found: the same type, a density within
 * 2 eps of the multipole approximate density's value there, and a position within 0.5 bohr of the point or of the point its refinement
 * reached. The theorem controls critical values and not positions; the position is a further condition of this
 * library, which a pair whose points the refinement carried farther away fails, and the search then falls back (safe,
 * and costly). eps and L are estimates from a sample, not bounds: the stability theorem and the zone argument give a
 * guarantee only to the extent that the sample shows the true errors, and the search of the zone is a sampled
 * multistart like every other. The pairs are those of the critical points that the multipole approximate density's own sampled search
 * listed; the theorem presumes that list complete, and multipole_approx_consistent only says that it is not obviously
 * incomplete. A pair of the density below 2 eps need not be in the multipole approximate density: the zone search is what looks for it.
 * Nothing here proves completeness. The result is the same for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum aim_multipole_approx_density_fallback {
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_NONE  = 0,
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_BUILD = 1, /* the multipole approximate density could not be built (centers closer than 1e-8 bohr, a density that is not positive at a center, a box too small) or its own search failed */
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM   = 2, /* the Poincare-Hopf sum of the points found was not 1 */
    AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_PAIR  = 3  /* a guaranteed pair of the multipole approximate density had no counterpart among the points found */
};

typedef struct aim_multipole_approx_density_report {
    int32_t used;                 /* 1: the points returned come from the seeded search; 0: from the exact search alone (no
                                   * multipole approximate density asked for, the multipole approximate density could not be built, or the fallback ran, in which case
                                   * the points of the failed attempt are discarded, whether or not they equal the exact
                                   * search's: fallback_reason says which check failed) */
    int32_t lmax;                 /* degree of the multipole approximate density (0 when none was built) */
    int32_t fallback;             /* 1: the full exact search ran as the fallback, for the reason in fallback_reason */
    int32_t fallback_reason;      /* enum aim_multipole_approx_density_fallback */
    int32_t n_candidates;         /* critical points of the multipole approximate density, at or above the floor, in the box */
    int32_t n_candidates_refined; /* of them, those that Newton's method on the density took to a critical point */
    int32_t n_pairs;              /* persistence pairs of the multipole approximate density, dimensions 0 and 2 */
    int32_t n_pairs_guaranteed;   /* of them, those of persistence above twice their window error: 0 unless multipole_approx_consistent */
    int32_t n_pairs_matched;      /* of those, the pairs of which both points have a counterpart among the points found */
    int32_t n_loops;              /* bond points of the multipole approximate density that join no two components, so close a cycle (dimension 1) */
    int32_t n_zone_found;         /* points found that are not a refined candidate: the search of the zone found them */
    int32_t multipole_approx_consistent;   /* 1: the multipole approximate density's own sum n - b + r - c is 1, nothing degenerate, every path ended on a
                                   * point of its list, and as many bond points as ring points close cycles */
    int64_t n_eval_build;         /* values of the density (order 0) used to build the multipole approximate density */
    int64_t n_eval_validation;    /* values, gradients and Hessians (order 2) used to estimate its error */
    int64_t n_eval_refine;        /* density calls of the Newton refinement of the candidates */
    int64_t n_eval_zone;          /* density calls of the search of the danger zone, with the local tests */
    int64_t n_eval_fallback;      /* density calls of the full exact search, when it ran (alone or as the fallback) */
    int64_t n_eval_total;         /* the sum of the five: every call of the density callback that was made, one that failed
                                   * included (the near-nuclear seeds of a wavefunction's exact search, at most 121 calls
                                   * per atom, are not in it) */
    int64_t n_seeds_refused;      /* seeds that the zone kept from starting */
    int64_t n_face_points_refused;/* box-face mesh points at which the density was not evaluated */
    double  error_rho;            /* sampled sup |rho - rho~| where either is >= 1e-4 rho_floor */
    double  error_grad;           /* sampled sup |grad rho - grad rho~| in the same region */
    double  error_length;         /* sampled sup |grad rho - grad rho~| / ||hess rho~||_F there, in bohr */
    double  zone_length;          /* 1.5 times the larger of error_length and the same at the refined points: the largest
                                   * L of the zone */
    double  max_point_gradient;   /* the largest |grad rho~| at a refined point (the multipole approximate density's own gradient error there) */
    double  min_pair_persistence; /* the least persistence among the guaranteed pairs (0 if none) */
} aim_multipole_approx_density_report;

/* As aim_search_critical_points_source and aim_search_critical_points, with the multipole approximate density of approx_options (NULL:
 * no multipole approximate density, the exact search alone, and approx_report, if given, says so and counts its density calls). The
 * floor and the box margin of options are those of the multipole approximate density too (those of approx_options are for
 * aim_multipole_approx_density_build_source and _wfn alone). report and the return value are those of the search that produced the
 * points: AIM_OK, AIM_ERR_RANGE for a list cut off at max_cps, AIM_ERR_CONVERGE for a Poincare-Hopf sum other
 * than 1 (which first sends the search to the fallback), or the status of a failing callback with the report of a
 * failed source. The points are in the order that search found them, which is not the order of the exact search. The
 * density callback is called with order 0 (the build) and 2, concurrently, each caller with its own scratch. */
AIM_API int32_t aim_search_critical_points_multipole_approx_density_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *approx_options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *approx_report);

AIM_API int32_t aim_search_critical_points_multipole_approx_density(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *approx_options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_multipole_approx_density_report *approx_report);

/* Evaluate one center's Becke-partitioned solid-harmonic piece of a multipole approximate density. */
AIM_API int32_t aim_multipole_approx_density_eval_center(
    const aim_multipole_approx_density *approx_density,
    int32_t center_idx,
    aim_int n_pts,
    const double *xyz,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* Superlevel persistence merge tree mapping shallow field-induced ripples back to surviving
 * superbasin maximum attractors along bond paths (and recording loop bond/ring cycles). */
typedef struct aim_persistence_peak {
    int32_t cp_index;
    int32_t parent_peak;
    int32_t saddle_cp_index;
    int32_t superbasin_maximum_peak;
    int32_t nearest_atom;
    int32_t is_superbasin_maximum;
    double  xyz[3];
    double  rho;
    double  persistence;
} aim_persistence_peak;

typedef struct aim_persistence_report {
    int32_t n_peaks;
    int32_t n_superbasin_maxima;
    int32_t n_folded_ripples;
    int32_t n_loop_bonds;
    int32_t n_loop_rings;
    int32_t graph_consistent;
    double  persistence_tol;
    double  atom_capture_bohr;
} aim_persistence_report;

AIM_API int32_t aim_persistence_superbasins(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_multipole_approx_density *approx_density,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    int32_t n_cps,
    const aim_cp *cps,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out);

AIM_API int32_t aim_persistence_superbasins_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density_options *approx_options,
    const aim_cp_search_options *cp_options,
    double persistence_tol,
    double atom_capture_bohr,
    int32_t max_peaks,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out);

AIM_API int32_t aim_trace_bond_path(
    const aim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out);

/* Inertia of a symmetric n x n matrix (n <= 4) after a diagonal congruence that equilibrates it, which preserves
 * the inertia; with error bounds the decision follows a change of the units of any coordinate, without them it can
 * still depend on those units. inertia_out4 = {n_pos, n_neg, n_zero, n_undetermined}; n_zero counts rows that are exactly zero. Returns AIM_OK when n_undetermined is 0, else
 * AIM_ERR_CONVERGE with the output filled.
 * err_rowmajor (n x n, >= 0) bounds the error of each entry: a sign is decided only where the equilibrated
 * eigenvalue exceeds the norm of the equilibrated error (tol is not used). With err_rowmajor NULL there is no such
 * bound: eigenvalues within tol (<= 0 selects 1e-10) of zero, relative to the largest equilibrated one, are
 * undetermined, as are rows no larger than 64 machine epsilons of the largest entry. That is a heuristic: noise above
 * that level in an otherwise null direction is taken for curvature. */
AIM_API int32_t aim_symmetric_inertia(
    int32_t n,
    const double *a_rowmajor,
    const double *err_rowmajor,
    double tol,
    int32_t *inertia_out4);

/* aim_symmetric_inertia of a 4 x 4 matrix without error bounds: rank_sig_out = {n_pos + n_neg, n_pos - n_neg}.
 * Returns AIM_ERR_CONVERGE, with rank_sig_out filled from the decided eigenvalues, when any is undetermined. */
AIM_API int32_t aim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor,
    double eig_tol,
    int32_t *rank_sig_out);

/* 4D Spacetime Critical Points (grad4 rho = (d_t rho, grad rho) = 0, 4x4 Hessian H_(4),
 * and continuity residual d_t rho + div j = 0) over a multi-frame trajectory. */
enum aim_spacetime_cp_type {
    AIM_STCP_DEGENERATE = 0,
    AIM_STCP_MAXIMUM    = 1, /* spacetime event: rank=4, sig=-4 (4 negative eigenvalues) */
    AIM_STCP_SADDLE_1   = 2, /* spacetime event: rank=4, sig=-2 (3 neg, 1 pos) */
    AIM_STCP_SADDLE_2   = 3, /* spacetime event: rank=4, sig= 0 (2 neg, 2 pos) */
    AIM_STCP_SADDLE_3   = 4, /* spacetime event: rank=4, sig=+2 (1 neg, 3 pos) */
    AIM_STCP_MINIMUM    = 5, /* spacetime event: rank=4, sig=+4 (4 positive eigenvalues) */
    AIM_STCP_STATIONARY_RIDGE = 6 /* rank=3: exact time tangent with a nondegenerate spatial jet */
};

typedef struct aim_spacetime_cp {
    double  tx[4];               /* {t_au, x_bohr, y_bohr, z_bohr} */
    double  rho;
    double  grad4[4];            /* {d_rho_dt, gx, gy, gz} */
    double  hess4[16];           /* row-major 4x4 Hessian H_(4) */
    double  eig4[4];             /* ascending eigenvalues of H_(4) */
    double  current3[3];         /* probability current j at (t, x) */
    double  div_current;         /* nabla . j at (t, x) */
    double  continuity_residual; /* d_t rho + div j; stationary API sets d_t rho exactly to zero */
    int32_t rank;
    int32_t signature;
    int32_t type;                /* enum aim_spacetime_cp_type */
} aim_spacetime_cp;

typedef struct aim_spacetime_options {
    double  rho_floor;
    double  grad4_tol;
    double  step_tol;
    double  eig_tol;
    double  dup_tol;
    double  box_margin;
    int32_t max_newton;
    int32_t n_time_substeps;
} aim_spacetime_options;

AIM_API int32_t aim_spacetime_eval_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_search_spacetime_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out);

AIM_API int32_t aim_spacetime_eval_4c_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_search_spacetime_4c_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out);

/* Explicit stationary-model evaluations of one scalar density or 4c J^0 field. The caller asserts that the supplied
 * state/density is stationary; these routines do not infer stationarity from a single WFX or validate that it is an
 * eigenstate. They set d_t rho and the time/mixed Hessian block exactly to zero, then embed the analytic spatial jet in
 * coordinates (t,x,y,z). Rank and signature are taken from the spatial Hessian. For a nondegenerate spatial critical
 * point, output has rank=3 and type=AIM_STCP_STATIONARY_RIDGE (one exact time tangent), not a rank-4 spacetime event.
 * The returned grad4 lets the caller check that the supplied location is in fact spatially critical.
 *
 * current3 uses the probability-current convention of the selected field. For a scalar electron density it is
 * j = Im sum_i n_i psi_i^* grad(psi_i) + rho A/c, with the Gaussian vector potential A and electron charge -1; for
 * 4c J^0 it is the Dirac current c psi^dagger alpha psi. In the scalar call tx[0] samples any external field used by
 * the current; it does not estimate d_t rho. continuity_residual is d_t rho + div j, with d_t rho set to zero by the
 * explicit stationary model. It is a control value, not proof of stationarity or a worldtube balance.
 * The 4c call returns AIM_ERR_UNSUPPORTED when the stored components do not determine the spatial current. Both calls
 * return AIM_ERR_CONVERGE with output written when the Hessian inertia is undetermined at eig_tol. */
AIM_API int32_t aim_spacetime_eval_stationary(
    const aim_wfn *wfn,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

AIM_API int32_t aim_spacetime_eval_4c_stationary(
    const aim_wfx_4c_density *density,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out);

/* -------------------------------------------------------------------------
 * 7c. Live Candidate Selector Evaluators (All Green & Best-Case-Green Fields)
 * ------------------------------------------------------------------------- */
typedef struct aim_selector_eval_options {
    const char *selector_id;            /* "rho", "f_of_rho", "J0_space", "J0_spacetime", "rho_prop", "gamma_MC", "rho_S", "rho_L" */
    double      frame_velocity_au[3];   /* Boost velocity v (|v| < c) defining slice 4-velocity u^mu = Lambda(c, v) */
    int32_t     f_transform_kind;       /* 0: rho^gamma, 1: ln(rho + eps), 2: rho / (1 + alpha * rho) */
    double      f_param;                /* Parameter gamma / eps / alpha (default 1.0 or 1e-14 if <= 0) */
    int32_t     n_species;              /* Multicomponent species count for gamma_MC (default 1) */
    const double *species_masses_au;    /* Nullable [n_species] masses in m_e = 1 a.u. (electron = 1.0) */
    const aim_wfn *const *species_wfns; /* Nullable [n_species] species wavefunctions */
    const aim_wfn *small_wfn;           /* Nullable 4c small-component companion wavefunction */
    double      current_velocity_au[3]; /* Spinor/flow drift velocity v_j for synthetic/model 4c checks */
    double      time_au;                /* Coordinate time t for J0_spacetime slice */
    double      omega_drive_au;         /* Drive frequency omega for time-modulated density */
    double      drive_amp_au;           /* Relative modulation amplitude A for J0_spacetime */
} aim_selector_eval_options;

typedef struct aim_selector_eval_handle aim_selector_eval_handle;

AIM_API int32_t aim_selector_source_create(
    const aim_wfn *primary_wfn,
    const aim_selector_eval_options *opt,
    aim_selector_eval_handle **handle_out,
    aim_density_source *src_out,
    aim_selector_info *meta_out);

AIM_API void aim_selector_source_destroy(aim_selector_eval_handle *h);

AIM_API int32_t aim_selector_eval_spacetime_hessian4(
    const aim_selector_eval_handle *h,
    double t_au,
    const double xyz[3],
    double *val_out,
    double grad4_out[4],
    double hess16_out[16],
    int32_t *rank4_out,
    int32_t *sig4_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_TOPOLOGY_H */

/* include/aim/basin.h */
/*
 * aim/basin.h — Adaptive ray/BK-flow basin integrators, Zero-ODE IAS & 3D/4c IQA
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_BASIN_H
#define AIM_BASIN_H


#ifdef __cplusplus
extern "C" {
#endif

/* One ray of the basin of a listed attractor of a density source (for the four-component J^0 field, the source of
 * aim_wfx_4c_density_as_source), integrated per steradian from the attractor target: out11 = {N, dx, dy, dz, volume,
 * NaN, NaN, NaN, radial error of N, NaN, NaN}. The source gives the density only, so G, K and V_IQA, which need a
 * wavefunction, are NaN. The attractors are the points that the caller lists (usually the nuclei or the maxima of
 * aim_search_critical_points_source), n_attractors of them, xyz in bohr; each is given a capture radius of 0.12 of the
 * distance to the nearest other one, between 0.008 and 0.04 bohr. A context with a guide
 * (aim_ctx_set_basin_guide) uses it for this call; ctx may be NULL. AIM_ERR_ARG for invalid arguments and a source
 * that fails. The ray is one of the rays of aim_integrate_atom_adaptive_flat's cubature, with the same ascents and
 * tolerances. */
AIM_API int32_t aim_ray_basin_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    const double *dir3,
    double tol_N,
    double *out11);

/* -------------------------------------------------------------------------
 * 7. Analytical Boys-Hermite / McMurchie-Davidson 3D Punctured-Maxwell Fields
 * ------------------------------------------------------------------------- */
/* Returns AIM_OK; AIM_ERR_ARG, with nothing written, for a NULL wfn, n_pts below 0 or NULL xyz_pts with points to
 * evaluate; AIM_ERR_UNSUPPORTED when u_iqa_A_out is asked of a handle whose pair density is unavailable;
 * AIM_ERR_NOMEM when a worker could not allocate its scratch, or when the n_pts bytes that record this could not be
 * had: the outputs of the points of a worker that failed are then not written, and the others are. */
AIM_API int32_t aim_eval_maxwell_fields_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_iqa_A_out);

/* -------------------------------------------------------------------------
 * 8. Symmetry-Projected & C1 Zero-Flux Basin + 3D Punctured-Maxwell IQA
 * ------------------------------------------------------------------------- */
/* The whole-molecule entry points of this section (aim_integrate_basins, _sym, _flat, _tol, _zero_ode and
 * _zero_ode_flat) partition space among one attractor per nucleus. They return AIM_ERR_CONVERGE, with every output
 * written as for AIM_OK, when some basin is not converged (aim_basin_report.converged = 0): its angular tolerance
 * was not met, or some ascent ended on a density maximum of 1e-8 or more that belongs to no nucleus (a non-nuclear
 * attractor, or a maximum in the tail of a Gaussian basis; the electrons of its basin are then shared among the nuclei
 * on no topological ground: a point whose ascent ends there goes to the atom whose attractor (its density
 * maximum, which for hydrogen lies off the nucleus) is nearest to that point, on every call path), or the capture
 * ball of some nucleus or ghost centre cannot be verified (as at a
 * counterpoise ghost atom without a density maximum; aim_integrate_atom_adaptive then reports converged = 0 on every
 * atom, also where its population is not affected). aim_integrate_density_basins gives each such non-nuclear maximum that the critical-point search lists
 * its own basin.
 *
 * The legacy atom-grid path remains C1. AIM_SYM_MAXIMAL integrates every atom there, as AIM_SYM_C1 does, with the
 * same numbers; n_unique_computed_out is the number of atoms, and unfold_full_orbit has no effect because nothing is
 * copied. The BK `_flow_sym` entry point has its own strict exact coefficient-level certificate. */
AIM_API int32_t aim_integrate_basins_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,          /* AIM_SYM_MAXIMAL or AIM_SYM_C1; the same in 1.7.1 */
    int32_t unfold_full_orbit, /* no effect in 1.7.1: every atom is integrated and written */
    aim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

AIM_API int32_t aim_integrate_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out);

AIM_API int32_t aim_integrate_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4);

/* Radial quadrature report of one basin. The estimates cover the radial rule only; the angular estimate is in
 * aim_basin_report. There is no converged member: aim_integrate_basins_tol says it by AIM_ERR_CONVERGE. */
typedef struct aim_basin_error {
    double  radial_error_N;       /* electrons: sum of |Kronrod - Gauss| over accepted panels */
    double  radial_error_L;       /* hartree, for int (K - G) */
    int64_t n_points;             /* integration samples or flow seeds used for this basin */
    int32_t n_unconverged_panels; /* panels accepted at the bisection limit */
} aim_basin_error;

/* Achieved errors of one basin integrated adaptively in angle and radius. The estimates are differences between
 * successive rules and exclude surface-position uncertainty. The ray is sampled every 0.3 bohr to 8 bohr, then
 * every 30 percent of r (finer near atoms more than 6 bohr from the origin). Additional ascents probe changes
 * between foreign owners, dips in the smallest |grad ln rho| on an ascent, and transverse gradient reversals.
 * The reversal test also uses the projection toward the nearest competing attractor off the ray. Points on either
 * side of every change of owner are confirmed by ascent with a lateral tolerance of 3e-9 bohr per step. If the
 * list of 2048 probes fills, some crossings can retain coarser owners and the ray is counted in
 * n_unconverged_panels with converged 0. A segment or gap between probes can still be missed, and so can a
 * change of surfaces narrower than the meridian scan and the quadrature nodes. Further limits:
 *  - Radial panels accepted at the bisection limit are counted in n_unconverged_panels; converged = 1 then still says
 *    that the summed radial estimates meet tol_N (with compute_iqa tol_E) and, for int (K - G), 20 times
 *    min(tol_N, 1e-5) hartree (20 tol_L in aim_integrate_basins_tol). The angular rule holds its own estimate for
 *    L = K - G to the same bound. The volume has no error control and converges more slowly than the population.
 *  - A single ray near tangency to an interatomic surface has been seen wrong by up to 4e-4 electron per steradian.
 *  - A missing attractor is detected only where a sampled ascent ends on it, on a maximum of density 1e-8 or more
 *    that is no listed attractor. A listed point is checked to be a maximum (below).
 *  - An incomplete attractor list can cost about ten times the complete one before it reports converged = 0, and a
 *    very extended system (a chain of 290 bohr) can run out of ray probes and report converged = 0. */
typedef struct aim_basin_report {
    double  radial_error_N;
    double  radial_error_L;
    double  radial_error_E;       /* hartree, for G + V_IQA; 0 without compute_iqa */
    double  angular_error_N;      /* electrons */
    double  angular_error_E;      /* hartree */
    int64_t n_rays;
    int64_t n_points;
    int32_t n_unconverged_panels; /* includes rays with more than 16 segments and rays left unresolved */
    int32_t converged;            /* 1: the angular and radial estimates met tol_N, the bound on int (K - G) above (and
                                   * tol_E) within max_rays, no ray was left unresolved (an ascent that could not be
                                   * followed to a listed attractor or that ended on a maximum of density 1e-8 or more
                                   * that is not listed, more than 16 segments, more than 24 changes of surfaces on a
                                   * meridian, or probes exhausted), and every listed attractor and capture ball was
                                   * verified (below) */
} aim_basin_report;

/* An ascent that comes within a capture radius of a maximum, 0.12 of the distance to the nearest other one within
 * 0.008 to 0.04 bohr, is taken to be in its basin. Each listed attractor must be a maximum: Newton iteration from it
 * has to reach a point of negative definite Hessian of ln rho within half the radius, and two entries must not reach
 * the same one. Each ball is checked by ascents from sample points on its sphere (among them along the principal axes
 * of the maximum, where critical points born from it lie) and reduced where one of them belongs elsewhere (a saddle
 * inside the ball, as just after a pitchfork). report.converged is 0 for every basin of the call when any entry or
 * ball cannot be verified, as happens at a counterpoise ghost atom or a proton inside the density of a heavy
 * neighbor. aim_integrate_density_basins_ray also keeps each radius below a tenth of the distance to the nearest
 * listed saddle or minimum. The checks are sampled, not a proof.
 *
 * An ascent that the unit-speed rule cannot finish (beside a nearly degenerate pair of critical points, where the
 * density is almost flat along one axis) is carried on by exponential steps of the linearized gradient field, whose
 * lateral tolerance is 3e-7 bohr at the finest.
 *
 * Where two nuclei of positive charge, or two listed attractors, are closer than 1 bohr, the lengths built into the
 * integrator (capture radii, probe steps, ascent steps) are taken in units of that distance.
 *
 * Legacy ray cubature: every segment of every ray from the nucleus that ascends to it. With compute_iqa ownership is followed
 * to 1e4 bohr and a ray still inside there runs to infinity; without it a ray still inside ends once it has left
 * every nucleus by 4 bohr and the density is negligible. The directions are
 * (theta, phi) about a pole towards a neighbouring atom. Each meridian is split at the polar angles where the set of
 * interatomic surfaces met by the ray changes (the ray integral has a square-root onset there) and integrated with
 * adaptive Gauss-Kronrod 7/15 panels; the meridians are integrated over phi with the same rule, adaptively, until
 * the angular estimates meet tol_N electrons and, with compute_iqa, tol_E hartree, or max_rays is reached (0: first
 * mesh only). The angular estimate is the difference |Kronrod - Gauss| in phi plus that of the meridians. n_theta
 * sizes the meridian scan (one interval per 4 points, 8 to 64) and n_phi the first mesh in phi (one sector per 32
 * points, at least 2). Atomic IQA energies cover all of space exactly once: the ascent follows grad ln(rho), which
 * remains defined where rho underflows. aim_integrate_basins and the explicit *_ray entries use the same rule with tol_N = 5e-5, tol_E = 3e-3
 * and max_rays = 400000 per atom.
 *
 * max_rays limits refinement only: the first mesh is always evaluated in full, and it grows as tol_N falls (a call
 * with max_rays = 1 can take thousands of rays). n_theta and n_phi must be moderate; values near INT32_MAX overflow.
 * AIM_OK does not mean converged: this call and aim_integrate_attractor_basin_ray return AIM_OK with
 * report_out->converged = 0, and say nothing when report_out is NULL. */
AIM_API int32_t aim_integrate_atom_adaptive(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* BK single-basin convenience call. attractor_xyz must list every density maximum and target selects one by its
 * coordinate, including non-nuclear maxima. The implementation searches the complete critical-point list and
 * integrates all listed basins before returning the requested result. Legacy angular-grid arguments remain for source
 * compatibility; see aim_integrate_density_basins. Unavailable fields in atom_out and report_out are NaN. */
AIM_API int32_t aim_integrate_attractor_basin(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* The previous steepest-ascent ray cubature on one listed maximum, as aim_integrate_atom_adaptive without IQA, for
 * the basin of attractor target in a list of the maxima of the density given by the caller (from a critical-point
 * search): attractor_xyz[3 n_attractors]. The maxima need not belong to nuclei. The list must hold them all: an
 * ascent that reaches none is assigned to the nearest one; when it ends on a maximum of density 1e-8 or more that is
 * not listed, the report has converged = 0. This includes maxima in the tail of a Gaussian basis, which the
 * one-attractor-per-nucleus entry points give to the nearest atom. Maxima of lower density are not reported. A listed
 * point that is no maximum gives converged = 0 for every basin. The attractors must be finite, within 1e6 bohr of the
 * origin and 1e-4 bohr apart. An attractor within 0.3 bohr of a nucleus whose basin holds that nucleus counts as that
 * atom's (its rays start on the nucleus and atom_out carries its charge); otherwise atom_out->nuclear_charge is 0 and
 * the rays start on the attractor. atom_out->atom_index is target. */
AIM_API int32_t aim_integrate_attractor_basin_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    aim_atom_result *atom_out,
    aim_basin_report *report_out /* may be NULL */);

/* Flat form of aim_integrate_attractor_basin; atom_out14 and report_out9 as aim_integrate_atom_adaptive_flat */
AIM_API int32_t aim_integrate_attractor_basin_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* Flat form of the explicit legacy ray entry point. The default
 * aim_integrate_attractor_basin_flat uses Biegler–König natural flow. */
AIM_API int32_t aim_integrate_attractor_basin_ray_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9);

/* -------------------------------------------------------------------------
 * Default whole-molecule integration of all listed density basins
 *
 * aim_integrate_density_basins now uses the Biegler–König natural-flow
 * coordinates: each listed (3,-3) maximum has an inner beta sphere, a radial
 * core integral, and outward reverse-gradient trajectories with an evolved
 * flow Jacobian. It returns one result per listed maximum, including
 * non-nuclear attractors. The critical-point search and launch-sphere checks
 * remain sampled diagnostics, and the embedded angular errors are estimates,
 * not certificates of coverage or basin ownership. No closure correction is
 * applied. If a basin flow fails while the critical-point search has a valid
 * Euler count, the default wrapper retries the molecule with the compatibility
 * ray cubature and sets AIM_DBAS_FLOW_FALLBACK; the explicit _flow API never
 * falls back. After a fallback, each basin the flow integrated to convergence is compared with
 * its ray result: populations more than 2 tol_N apart cannot both be right, so that basin is reported unconverged and
 * the call returns AIM_ERR_CONVERGE, with the results written. Near saddles very close to a maximum, as just after
 * a bifurcation, both methods have been seen to report converged populations wrong by more than 10%; the explicit
 * _ray and _flow entry points and aim_integrate_atom_adaptive have no such cross-check. Fields not computed by the selected path in aim_atom_result
 * and aim_basin_report are NaN.
 *
 * The previous steepest-ascent ray cubature remains available explicitly as
 * aim_integrate_density_basins_ray. n_theta and n_phi are retained in the
 * default function signature for source compatibility. tol_N is the absolute
 * population tolerance and also controls the scaled errors of the other five
 * integrals. max_rays sets an approximate flow-ray refinement budget; zero
 * selects the initial angular mesh only. Use the _flow entry point below for
 * direct control of the cutoff, trajectory tolerance, radial/angular error
 * budget, and patch count.
 * ------------------------------------------------------------------------- */
enum aim_density_basins_flag {
    AIM_DBAS_PH_MISMATCH               = 1,  /* the search's n - b + r - c != 1: points are missing */
    AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR = 2,  /* a nucleus of positive charge has no listed maximum within 0.3 bohr */
    AIM_DBAS_NUCLEUS_WITH_SEVERAL      = 4,  /* a nucleus has more than one listed maximum within 0.3 bohr */
    AIM_DBAS_NO_ROOM                   = 8,  /* more maxima than max_basins */
    AIM_DBAS_UNCONVERGED_BASIN         = 16, /* some basin misses its requested numerical tolerance */
    AIM_DBAS_FLOW_FALLBACK              = 32  /* BK did not converge; ray fallback supplied output; informational on success */
};

typedef struct aim_density_basins_report {
    int32_t status_flags;               /* OR of enum aim_density_basins_flag */
    int32_t n_attractors;               /* maxima listed by the search */
    int32_t n_nuclear;                  /* of those, within 0.3 bohr of a nucleus */
    int32_t n_non_nuclear;
    int32_t n_basins;                   /* results written to basins_out: n_attractors, or 0 on refusal */
    int32_t n_nuclei_without_attractor;
    int32_t n_nuclei_with_several;
    int32_t n_unconverged_basins;
    double  sum_N;                      /* over the basins written */
    double  n_electrons;                /* aim_wfn_nelec */
    double  closure_residual;           /* sum_N - n_electrons, as computed (0 when n_basins is 0) */
    double  sum_L;
    double  max_abs_L;
    aim_cp_search_report search;      /* of the critical-point search */
} aim_density_basins_report;

/* Per-basin Biegler–König natural-flow result. The natural atom is the same
 * density-gradient basin used by the other AIM integrators; beta_radius is
 * the inner sphere from which the flow coordinates cover its exterior. Radial
 * beta-core quadrature and angular patches adapt independently; non-nuclear
 * basins start with a finer polar partition. The reported error components
 * are embedded estimates over completed streams, not certified bounds on
 * missed launch regions, angular destination changes, trajectory error, or
 * density-cutoff tails. The multi-attractor Becke fallback compares grids with
 * different angular axes and checks the signed integral of the density Laplacian
 * in each basin against its integrated absolute magnitude.
 * A one-centre s-only density may use its exact spherical
 * symmetry to evaluate one streamline; its angular estimate is then zero by
 * symmetry, and its dipole about the nuclear centre is zero. When streams fail,
 * estimates omit those streams and `n_failed_streams` must be checked. */
typedef struct aim_basin_flow_result {
    int32_t attractor_index;
    int32_t atom_index;                  /* -1 for a non-nuclear attractor */
    int32_t status;                      /* AIM_OK or a basin integration status */
    int32_t converged;                   /* all streams complete and combined scaled radial/angular estimates <= tolerance */
    int32_t launch_samples_passed;       /* sampled outward-gradient and density checks on the beta sphere */
    int32_t n_failed_streams;
    double  nuclear_charge;              /* 0 for a non-nuclear basin */
    double  attractor_xyz[3];
    double  moment_origin_xyz[3];
    double  beta_radius;
    double  N;
    double  q;                            /* nuclear_charge - N */
    double  dipole[3];                    /* -int (r - moment_origin) rho dV */
    double  G;
    double  K;
    double  L;                            /* raw K - G */
    double  estimated_error[6];          /* combined absolute radial-plus-angular estimates: N, dipole x/y/z, G, K */
    double  estimated_angular_error[6];  /* sum of absolute embedded angular-rule differences */
    double  estimated_radial_error[6];   /* angularly integrated absolute GK15/G7 radial differences */
    double  minimum_launch_outward;       /* minimum sampled v.n at the launch sphere */
    double  maximum_flow_parameter;
    int64_t n_streams;
    int64_t n_flow_steps;
    int32_t n_angular_patches;         /* one reduced patch for an exact spherical-density calculation */
} aim_basin_flow_result;

typedef struct aim_basin_flow_options {
    double  density_cutoff;               /* <= 0 selects 1e-12 a.u. */
    double  flow_step_tolerance;           /* <= 0 selects 2e-8 */
    double  population_tolerance;          /* <= 0 selects 5e-5; combined radial/angular target, absolute for N and scaled otherwise */
    int32_t max_angular_patches;           /* <= 0 selects 1024; range 32..4096; a non-nuclear basin needs at least 256 */
    int32_t max_radial_panels;             /* <= 0 selects 1024; range 7..8192; exhausting this budget reports unconverged */
} aim_basin_flow_options;

/* Results are ordered nuclear basins first in atom order, followed by non-nuclear maxima in search order. The legacy
 * angular-grid arguments are ignored by the BK path; the remaining budget and tolerance semantics are documented
 * above. The flow calculation writes raw results even on AIM_ERR_CONVERGE. */
AIM_API int32_t aim_integrate_density_basins(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,       /* [max_basins] */
    aim_basin_report *reports_out,     /* [max_basins], may be NULL */
    aim_density_basins_report *report);

/* Compatibility entry point for the previous steepest-ascent ray cubature. New whole-molecule calculations should
 * use aim_integrate_density_basins or aim_integrate_density_basins_flow. Its angular-grid and ray-budget controls
 * retain their historical meanings. */
AIM_API int32_t aim_integrate_density_basins_ray(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    aim_atom_result *basins_out,
    aim_basin_report *reports_out,
    aim_density_basins_report *report);

/* Integrate every listed (3,-3) maximum with Biegler–König natural-flow
 * coordinates. Critical points are searched internally, ordered nuclear
 * basins first and non-nuclear basins second, and beta launch spheres are
 * chosen from the nearest listed stationary points and other attractors.
 * Output arrays contain raw, unforced values even when the function returns
 * AIM_ERR_CONVERGE. The launch check and angular error estimate are sampled
 * numerical diagnostics; neither certifies topology completeness or absence
 * of unresolved angular destination changes. No population closure correction
 * is applied. */
AIM_API int32_t aim_integrate_density_basins_flow(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report);

/* Fit the shared interatomic surface to downhill density-gradient paths
 * from a diatomic molecule's bond saddle, then integrate N, the electronic
 * dipoles about the respective nuclei, G and K on both sides. Requires an
 * on-axis saddle joining the two nuclear attractors, Gaussians on the nuclei
 * and a surface that remains single-valued in polar angle at each azimuth
 * on confocal ellipsoids. A topology
 * outside that class returns AIM_ERR_UNSUPPORTED. AIM_ERR_CONVERGE means the
 * surface or quadrature did not resolve to the requested scaled tolerance.
 * Convergence also checks regional K-G and the molecular electron count.
 * estimated_error is the combined successive-grid difference and estimated
 * uncertain-tail contribution. n_streams counts azimuthal surface grid points.
 * The separate BK angular, radial and launch diagnostics do not apply. */
AIM_API int32_t aim_integrate_diatomic_basins(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *cp_options,
    double tolerance, aim_basin_flow_result basins_out[2], aim_density_basins_report *report);

/* Biegler-Koenig natural-flow integration on an arbitrary aim_density_source
 * (e.g. four-component J^0 or two-component spinor densities). Density,
 * dipole, and volume are integrated; kinetic/energy fields (G, K) are NaN
 * unless a kinetic callback is supplied. */
AIM_API int32_t aim_integrate_density_basins_flow_source(
    aim_ctx *ctx,
    const aim_density_source *source,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report);

/* Optional kinetic energy density callback (G, K) for aim_integrate_density_basins_flow_source.
 * Pass eval = NULL to clear. */
typedef int32_t (*aim_kinetic_eval_fn)(void *user, const double xyz[3], double *scratch, double *G, double *K);

AIM_API int32_t aim_ctx_set_basin_kinetic(
    aim_ctx *ctx,
    aim_kinetic_eval_fn eval,
    void *user,
    aim_int n_scratch);

/* Analytic whole-space contractions of the selected spinor 1-RDM. All outputs
 * are required: population, rest-energy-subtracted Dirac kinetic energy,
 * nuclear attraction of the represented charge density, and its electronic
 * dipole about the origin, in atomic units. Large-component-only states retain
 * the charge observables and return NaN for the unavailable Dirac kinetic energy. */
AIM_API int32_t aim_4c_mol_ref_1e(
    aim_ctx *ctx, const aim_wfx_4c_density *d,
    double *ref_N_out, double *ref_T_out, double *ref_Vne_out, double ref_dipole_out[3]);

/* The local Dirac kinetic density requires both large and small components.
 * A large-component-only state returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_wfx_4c_density_as_kinetic_source(
    const aim_wfx_4c_density *density,
    aim_kinetic_eval_fn *eval_out,
    aim_int *n_scratch_out);

/* Spatial Dirac current c psi^dagger alpha psi requires both components.
 * Large-component-only states return AIM_ERR_UNSUPPORTED for current and flux. */
AIM_API int32_t aim_wfx_4c_density_eval_current(
    const aim_wfx_4c_density *density,
    const double xyz_bohr[3],
    double j_out[3]);

AIM_API int32_t aim_wfx_4c_density_eval_current_batch(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    aim_int n_pts,
    const double *xyz_bohr,
    double *j_out3);

/* Explicit symmetry control for the BK path. C1 integrates every searched attractor with mirror sectors disabled.
 * MAXIMAL projects only when exact signed-coordinate operations are certified from the represented primitive basis,
 * occupied scalar/spinor channels, and EDF terms, and the complete attractor list forms matching orbits. Otherwise it
 * falls back to the C1 calculation. A representative fixed by one or two certified coordinate mirrors uses a
 * hemisphere or quarter-sphere sector. Scalar outputs, including the dipole vector, are unfolded to the full basin
 * list; current and tensor fields are outside this certificate. The source basis and wavefunction are not modified.
 * On projected partner rows, launch status, beta radius, maximum flow parameter, minimum launch value, and error
 * estimates are inherited from the representative; stream, step, patch, and failure counts are zero. These partner
 * diagnostics are not independent launch checks or integration estimates.
 * `n_unique_computed_out` reports representative basin-flow integrations started; in C1 or symmetry fallback, each
 * basin is its own representative. A representative that fails its sampled launch check is not counted. */
AIM_API int32_t aim_integrate_density_basins_flow_sym(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t sym_mode,
    int32_t max_basins,
    aim_basin_flow_result *basins_out,   /* [max_basins] */
    aim_density_basins_report *report,
    int32_t *n_unique_computed_out);

enum aim_pair_op_kind {
    AIM_PAIR_OP_COULOMB     = 0,
    AIM_PAIR_OP_ERF_COULOMB = 1,
    AIM_PAIR_OP_YUKAWA      = 2
};

/* The pair operator uses the ordered diagonal 2-RDM convention
 * rho2(r1,r2) = rho(r1) rho(r2) + sum_m lambda_m g_m(r1) g_m(r2).
 * `compute_2rdm` requires available pair data and returns AIM_ERR_UNSUPPORTED
 * when the wavefunction does not determine rho2. Pair outputs carry no 1/2:
 * when assembling electron-electron energy from an A<=B table, use a half
 * factor on A==B entries and count each A<B entry once. */
typedef struct aim_superbasin_op_options {
    int32_t op_kind;
    double  op_param;
    double  persistence_tol;
    double  atom_capture_bohr;
    int32_t compute_exact; /* compute the sampled exact one-body Hartree-product estimate */
    int32_t compute_2rdm;  /* also integrate the available ordered 2-RDM, including cumulant modes */
    const aim_multipole_approx_density_options *approx_options;
    const aim_cp_search_options *cp_options;
    const aim_basin_flow_options *flow_options;
} aim_superbasin_op_options;

typedef struct aim_superbasin_op_pair {
    int32_t superbasin_maximum_a;
    int32_t superbasin_maximum_b;
    double  n_elec_a;
    double  n_elec_b;
    double  approx_approx_val;
    double  approx_poisson_val;
    double  exact_val;       /* sampled exact 1-RDM Hartree-product estimate; NAN unless compute_exact */
    double  pair_2rdm_val;   /* sampled ordered 2-RDM integral without 1/2; NAN unless compute_2rdm */
    int64_t n_pts_a;
    int64_t n_pts_b;
} aim_superbasin_op_pair;

AIM_API int32_t aim_superbasin_pair_operator(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_multipole_approx_density *approx_density,
    const aim_superbasin_op_options *options,
    int32_t max_pairs,
    aim_superbasin_op_pair *pairs_out,
    int32_t *n_superbasin_maxima_out,
    int32_t *n_pairs_out);

/* Flat form with default search options: basins_out14[14 * max_basins] as rows of aim_integrate_basins_flat,
 * centers_out3[3 * max_basins], reports_out9[9 * max_basins]; summary_out14 = {status_flags, n_attractors, n_nuclear,
 * n_non_nuclear, n_basins, n_nuclei_without_attractor, n_nuclei_with_several, n_unconverged_basins, sum_N,
 * n_electrons, closure_residual, sum_L, max_abs_L, search.status_flags} */
AIM_API int32_t aim_integrate_density_basins_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    double *basins_out14,
    double *centers_out3,
    double *reports_out9,
    double *summary_out14);

/* One direction (unit vector dir3) from the nucleus of an atom, integrated over all of its in-basin segments, per
 * steradian: out11 = {N, dx, dy, dz, volume, G, K, V_IQA, radial error of N, of K - G, of G + V_IQA}. No flag says
 * that the segments of the ray were left unresolved. */
AIM_API int32_t aim_ray_basin_integrals(
    const aim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_iqa,
    double *out11);

/* atom_out14 as one row of aim_integrate_basins_flat; report_out9: the members of aim_basin_report in order */
AIM_API int32_t aim_integrate_atom_adaptive_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    double *atom_out14,
    double *report_out9);

/* All atoms without symmetry reuse, adaptive in angle and radius to tol_N electrons and tol_L hartree per atom
 * (the angular rule of aim_integrate_atom_adaptive, with tol_N and tol_E = 3e-3; n_rad of the other entry
 * points is validated but unused). */
AIM_API int32_t aim_integrate_basins_tol(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);

/* Result of Bounded-Ball 2D Chebyshev-Fourier Zero-ODE IAS + Gauss-Maxwell Flux Solver */
typedef struct aim_zero_ode_ias_result {
    double  bcp_xyz[3];        /* refined (3,-1) bond critical point */
    double  bcp_rho;           /* electron density rho(r_bcp) */
    double  r0_bcp;            /* |r_bcp - R_cup| in bohr */
    double  r_ball;            /* bounding sphere radius R_ball in bohr */
    double  rms_zero_flux_cos; /* RMS |grad(rho) . n| / (|grad(rho)| |n|) on 2D IAS patch */
    double  flux_ias;          /* (1 / 4*pi) int_{IAS cap B_R} E_tot . n_out dS */
    double  flux_cap;          /* (1 / 4*pi) int_{S_R cap Omega_cup} E_tot . n_out dS */
    double  Q_net;             /* net basin charge flux_ias + flux_cap (0 ODEs, 0 3D grid pts) */
    double  N_elec;            /* basin electron population Z_cup - Q_net */
    double  L_defect_2d;       /* -(1/4) oint_{partial(Omega_cup cap B_R)} grad(rho) . n_out dS */
    double  ias_area;          /* 2D area of IAS patch inside B_R (bohr^2) */
    int32_t n_iters;           /* Gauss-Newton / LM collocation iterations (0 if mirror_exact) */
    int32_t mirror_exact;      /* 1 if closed-form mirror disk used, 0 otherwise; always 0 in 1.7.1 */
} aim_zero_ode_ias_result;

/* Zero-ODE 2D Chebyshev-Fourier IAS Collocation + Bounded-Ball Gauss-Maxwell Surface Flux:
 * Solves nabla(rho) . n_out == 0 algebraically on S_{cup|other} cap B_{R_ball}(R_cup) via
 * analytical-Hessian Gauss-Newton collocation, closes partial(Omega_cup cap B_{R_ball}) with the analytical
 * spherical cap on S_{R_ball}, and computes Q(Omega_cup) & N(Omega_cup) from 2D Boys-Hermite electric flux
 * (0 ODEs, 0 3D pts). Up to 1.7.0 a symmetric diatomic took the exact mirror disk in 0 iterations once the density
 * agreed at two points; in 1.7.1 the disk is never taken, because that symmetry is not proven.
 * A pair whose bond path does not join its two atoms (a density maximum between the nuclei, as the non-nuclear one
 * midway in Li2, or a third atom on the segment) has no single surface between them. Since 1.7.1 it is refused with
 * AIM_ERR_UNSUPPORTED and res_out zeroed: the bond path of the saddle found must end at both atoms; and when the
 * density at the 25 points of the segment that the bond point is sought on has two minima or more, the pair is
 * refused before any saddle is chosen (25 points can miss a narrow maximum; the bond path then decides). Where the
 * search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is AIM_ERR_CONVERGE
 * (-6) instead (1.7.0 answered those from the ring point). A density or field evaluation that cannot allocate its
 * scratch gives AIM_ERR_NOMEM. 1.7.0 gave Li2 the mirror disk with AIM_OK. */
AIM_API int32_t aim_ias_gauss_maxwell_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_zero_ode_ias_result *res_out);

AIM_API int32_t aim_ias_gauss_maxwell_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15);

/* Zero-ODE 2D Chebyshev-Fourier IAS + 4c Relativistic Current Flux (j = c psi^dagger alpha psi).
 * Fills geom.{bcp_xyz, bcp_rho, r0_bcp, r_ball, rms_zero_flux_cos, L_defect_2d, ias_area, n_iters, mirror_exact}
 * and leaves electric-flux fields geom.{flux_ias, flux_cap, Q_net, N_elec} as NaN. */
typedef struct aim_4c_ias_flux_result {
    aim_zero_ode_ias_result geom;
    double j_flux_ias;      /* int_{IAS cap B_R} j . n_out dS (cup -> other, a.u.) */
    double j_flux_cap;      /* int_{S_R cap Omega_cup} j . n_out dS */
    double j_flux_total;    /* j_flux_ias + j_flux_cap (closed-surface stationary conservation check) */
    double j_abs_flux_ias;  /* int_{IAS cap B_R} |j . n_out| dS (a.u.) */
} aim_4c_ias_flux_result;

AIM_API int32_t aim_wfx_4c_ias_current_flux(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    int32_t center_cup,
    int32_t center_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_4c_ias_flux_result *res_out);

enum aim_4c_iqa_flags {
    AIM_4C_IQA_COULOMB = 1u << 0,
    AIM_4C_IQA_GAUNT   = 1u << 1,
    AIM_4C_IQA_BREIT   = 1u << 2,
    AIM_4C_IQA_AOM     = 1u << 3
};

typedef struct aim_4c_iqa_options {
    uint32_t flags;
    int32_t  horizon_mode;
    int32_t  sym_mode;
    const aim_wfx_4c_density *guide;
    const aim_cp_search_options *cp_options;
    const aim_basin_flow_options *flow_options;
} aim_4c_iqa_options;

/* Independent analytic whole-molecule operator expectation in Hartree, including
 * nuclear repulsion. Select exactly one of AIM_4C_IQA_COULOMB (DC),
 * AIM_4C_IQA_GAUNT (DC plus Gaunt), or AIM_4C_IQA_BREIT (DC plus full Breit).
 * The selected state must supply both spinor components and a pair density.
 * AIM_ERR_UNSUPPORTED means an analytic contraction is unavailable. */
AIM_API int32_t aim_4c_mol_ref_energy(
    aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t operator_flag, double *energy_out);

typedef struct aim_4c_atom_iqa {
    int32_t atom_index;
    int32_t converged;
    double  nuclear_charge;
    double  center[3];
    double  N;
    double  q;
    double  dipole[3];
    double  volume;
    double  T_dirac;
    double  V_ne_self;
    double  V_ne_other;
    double  V_ne_total;
    double  V_nn_half;
    double  V_ee_coulomb_hartree;
    double  V_ee_coulomb_xc;
    double  V_ee_coulomb_total;
    double  V_ee_gaunt_hartree;
    double  V_ee_gaunt_xc;
    double  V_ee_gaunt_total;
    double  V_ee_breit_retard_hartree;
    double  V_ee_breit_retard_xc;
    double  V_ee_breit_retard_total;
    double  V_ee_breit_total;
    double  E_coulomb;
    double  E_dcg;
    double  E_dcb;
    double  lambda_loc;
} aim_4c_atom_iqa;

typedef struct aim_4c_iqa_report {
    int32_t xc_tier;
    int32_t n_atoms;
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_sample_points;
    int32_t finite_nucleus;            /* 1 when any nucleus has Gaussian exponent zeta > 0, else 0 */
    int32_t closure_verified;          /* 1 when all automatic whole-molecule closure tolerances pass, else 0 */
    double  sum_N;
    double  sum_T_dirac;
    double  sum_V_ne;
    double  sum_V_nn;
    double  sum_V_ee_coulomb;
    double  sum_V_ee_gaunt;
    double  sum_V_ee_breit_retard;
    double  sum_V_ee_breit_total;
    double  sum_E_coulomb;
    double  sum_E_dcg;
    double  sum_E_dcb;
    double  sum_lambda_plus_half_delta;
    double  sum_dipole[3];             /* sum_b (d_b - N_b R_b): basin sum of electronic dipole -int r rho dV */
    double  ref_N;                     /* analytical molecular primitive trace Tr(D S) */
    double  ref_T_dirac;               /* analytical molecular primitive trace Tr(D T_Dirac) */
    double  ref_V_ne;                  /* analytical molecular primitive trace Tr(D V_ne) under active nuclear model */
    double  ref_dipole[3];             /* analytical molecular electronic dipole -int r rho dV */
    double  ref_energy_total;          /* WFX state energy (<State Ensemble Metadata>) or <Energy = ...>, NAN if absent */
    double  closure_residual_N;        /* sum_N - ref_N */
    double  closure_residual_T_dirac;  /* sum_T_dirac - ref_T_dirac */
    double  closure_residual_V_ne;     /* sum_V_ne - ref_V_ne */
    int32_t ref_V_ee_exact_analytical; /* 1 when whole-molecule V_ee reference is exact analytical ERI, 0 when independent adaptive fuzzy Becke reference */
    double  ref_V_ee_coulomb;          /* whole-molecule 2e Coulomb energy reference (Hartree + XC/cumulant) */
    double  ref_V_ee_gaunt;            /* whole-molecule 2e Gaunt energy reference */
    double  ref_V_ee_breit_retard;     /* whole-molecule 2e Breit retardation energy reference */
    double  ref_V_ee_breit_total;      /* whole-molecule 2e total Breit (Gaunt + retardation) reference */
    double  closure_residual_V_ee_coulomb;       /* sum_V_ee_coulomb - ref_V_ee_coulomb */
    double  closure_residual_V_ee_gaunt;         /* sum_V_ee_gaunt - ref_V_ee_gaunt */
    double  closure_residual_V_ee_breit_retard;  /* sum_V_ee_breit_retard - ref_V_ee_breit_retard */
} aim_4c_iqa_report;

/* Needs large and small spinor components. max_atoms must cover all nuclear
 * rows plus any non-nuclear attractors found, otherwise AIM_ERR_RANGE is
 * returned. A local integration failure returns AIM_ERR_CONVERGE with raw
 * populated rows and their convergence flags. */
AIM_API int32_t aim_wfx_4c_iqa(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_4c_iqa_options *options,
    int32_t max_atoms,
    aim_4c_atom_iqa *atoms_out,
    double *delta_ab_out,
    aim_4c_iqa_report *report_out);

/* Compatibility basin entry point. Despite its historical name it is NOT trajectory-free: it returns the results
 * of aim_integrate_basins. (Its earlier Becke-grid V_IQA is gone: the ray integrator now covers all of space.) */
AIM_API int32_t aim_integrate_basins_zero_ode(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    aim_atom_result *atoms_out,
    double *summary_out4);

AIM_API int32_t aim_integrate_basins_zero_ode_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4);

#ifdef __cplusplus
}
#endif

#endif /* AIM_BASIN_H */

/* include/aim/diagnostics.h */
/*
 * aim/diagnostics.h — Explicit probability-current and force diagnostics
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_DIAGNOSTICS_H
#define AIM_DIAGNOSTICS_H


#ifdef __cplusplus
extern "C" {
#endif

/* Non-owning Cartesian IAS patch in bohr. The ordered vertex indices
 * of each triangle define its signed normal by the right-hand rule. This is an
 * input winding convention, not a certificate that the surface is outward,
 * closed, or complete for any physical basin. A scene IAS mesh is an open patch.
 *
 * For a moving boundary, provide vertex_velocity_bohr_per_au as [3*n_vertices]
 * and select AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY. Velocities are linearly
 * interpolated over each triangle. Otherwise explicitly select a stationary
 * boundary or leave the boundary motion unspecified; a single field frame does
 * not imply a stationary boundary. */
typedef struct aim_diagnostic_surface {
    int32_t n_vertices;
    int32_t n_triangles;
    const double *vertices_xyz_bohr;          /* [3*n_vertices] */
    const int32_t *triangles_idx;             /* [3*n_triangles], ordered winding */
    const double *vertex_velocity_bohr_per_au;/* optional [3*n_vertices] */
    int32_t surface_kind;                     /* enum aim_diagnostic_surface_kind */
    int32_t boundary_motion;                  /* enum aim_diagnostic_boundary_motion */
} aim_diagnostic_surface;

enum aim_diagnostic_surface_kind {
    AIM_DIAGNOSTIC_SURFACE_IAS_PATCH = 1
};

enum aim_diagnostic_boundary_motion {
    AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED = 0,
    AIM_DIAGNOSTIC_BOUNDARY_STATIONARY = 1,       /* explicit caller assertion v_surface = 0 */
    AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY = 2   /* use supplied vertex velocities */
};

enum aim_diagnostic_density_time_mode {
    AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE = 0,
    AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY = 1,   /* explicit caller assertion d_t rho = 0 */
    AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK = 2      /* callback supplies d_t rho in atomic units */
};

enum aim_diagnostic_current_operator {
    AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY = 1,
    AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY = 2
};

enum aim_diagnostic_current_frame {
    AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE = 1
};

/* Callback for d(rho)/dt in electrons / (bohr^3 atomic-time). It is required
 * only when density_time_mode is AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK. */
typedef int32_t (*aim_diagnostic_density_dt_fn)(
    void *user, double time_au, const double xyz_bohr[3], double *d_rho_dt_out);

typedef struct aim_diagnostic_current_options {
    double time_au; /* explicit field evaluation time; no time-independent assumption is made */
    int32_t density_time_mode; /* enum aim_diagnostic_density_time_mode */
    aim_diagnostic_density_dt_fn density_dt_eval; /* nullable except in CALLBACK mode */
    void *density_dt_user;
    double absolute_flux_tolerance_e_per_au; /* <= 0 selects 1e-8 electrons/au */
    double absolute_continuity_tolerance_e_per_bohr_au; /* <= 0 selects 1e-8 electrons/(bohr au) */
    double relative_tolerance; /* <= 0 selects 1e-6 */
    int32_t max_refinement_depth; /* <= 0 selects 4 bounded four-way refinement levels */
} aim_diagnostic_current_options;

typedef struct aim_diagnostic_current_result {
    int32_t current_operator; /* enum aim_diagnostic_current_operator */
    int32_t frame_convention; /* enum aim_diagnostic_current_frame; 3D Cartesian slice */
    int32_t boundary_motion; /* enum aim_diagnostic_boundary_motion */
    int32_t density_time_mode; /* enum aim_diagnostic_density_time_mode */
    double time_au;
    double signed_lab_flux_e_per_au;       /* integral j . n dS; sign follows triangle winding */
    double boundary_transport_e_per_au;    /* integral rho v_surface . n dS */
    double signed_relative_flux_e_per_au;  /* lab flux - boundary transport, NaN if unavailable */
    double continuity_surface_rms_e_bohr3_au; /* area-weighted RMS of d_t rho + div(j) sampled on surface */
    double continuity_surface_l1_e_per_bohr_au; /* integral |d_t rho + div(j)| dS over this mesh */
    double lab_flux_error_estimate_e_per_au; /* sum of embedded area-integral differences, not a rigorous bound */
    double boundary_transport_error_estimate_e_per_au; /* NaN if boundary motion is unspecified */
    double continuity_l1_error_estimate_e_per_bohr_au; /* NaN if continuity control is unavailable */
    double mesh_area_bohr2;                /* total area of successfully integrated triangles */
    double absolute_flux_tolerance_e_per_au;
    double absolute_continuity_tolerance_e_per_bohr_au;
    double relative_tolerance;
    int32_t max_refinement_depth;
    int32_t n_triangles_total;
    int32_t n_triangles_integrated;
    int32_t quadrature_converged; /* embedded estimate met all requested tolerances within the depth bound */
    int32_t quadrature_max_depth_reached; /* 1 if any cell reached the configured maximum level */
    int32_t relative_flux_available;
    int32_t continuity_control_available;
    int32_t orientation_is_supplied_winding; /* always 1 on success; outward direction is not certified */
    int32_t outward_orientation_certified;    /* 0 for this open-mesh diagnostic */
    int32_t physical_boundary_coverage_available; /* 0: mesh coverage is not basin-boundary coverage */
    int32_t closed_basin_balance_available;      /* 0: this API does not infer basin closure */
} aim_diagnostic_current_result;

/* Integrate the scalar wavefunction probability current
 * j = Im sum_i n_i psi_i^* grad(psi_i) + rho A/c, or the 4c Dirac probability
 * current j = c psi^dagger alpha psi, over the supplied IAS triangle patch.
 * Only AIM IAS patches are accepted. Each triangle is integrated by a symmetric
 * three-point rule, compared with the four child-triangle rules, and recursively
 * subdivided only when the embedded area-integral difference exceeds tolerance.
 * Defaults are 1e-8 electrons/au absolute flux tolerance, 1e-8 electrons/(bohr au)
 * absolute continuity tolerance, 1e-6 relative tolerance, and four refinement
 * levels. Error estimates are accumulated raw absolute coarse/fine differences;
 * they are not rigorous enclosures and do not measure mesh-geometry error.
 * AIM_ERR_CONVERGE returns the computed result with quadrature_converged=0.
 * Results identify whether the scalar or Dirac probability-current operator
 * was used and record the 3D WFN-Cartesian slice and supplied time in atomic
 * units. A NULL options pointer uses the input state's stored frame time and
 * makes neither a stationary-boundary nor stationary-density assertion.
 * Optional vertex_current_xyz_au_out
 * receives j at each input vertex as [3*n_vertices], in electrons/(bohr^2 au).
 * Fluxes are in electrons/au; continuity surface RMS and L1 use the units in
 * their field names. The output describes only the supplied mesh: no zero-flux
 * closure, basin population balance, or physical surface coverage is inferred.
 *
 * Relative flux is computed only for an explicitly stationary boundary or for
 * supplied vertex velocities. The continuity control is computed only when
 * d(rho)/dt is supplied or the caller explicitly asserts stationary density;
 * it is a surface-sampled local residual, not a closed-volume balance. */
AIM_API int32_t aim_diagnostic_current_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, /* optional [3*n_vertices] */
    aim_diagnostic_current_result *result_out);

AIM_API int32_t aim_diagnostic_current_4c(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, /* optional [3*n_vertices] */
    aim_diagnostic_current_result *result_out);

enum aim_diagnostic_force_stress_convention {
    AIM_DIAGNOSTIC_FORCE_STRESS_BADER_1990_EQ_6_26 = 1
};

enum aim_diagnostic_force_boundary_convention {
    AIM_DIAGNOSTIC_FORCE_BOUNDARY_INSTANTANEOUS_RHO_ZERO_FLUX = 1
};

enum aim_diagnostic_force_balance_law {
    AIM_DIAGNOSTIC_FORCE_BALANCE_WHOLE_SPACE_STRESS_DECAY = 1
};

enum aim_diagnostic_force_frame_convention {
    AIM_DIAGNOSTIC_FORCE_FRAME_WFN_CARTESIAN_SNAPSHOT = 1
};

/* One raw regional volume integral of the point field F_a = -d_b sigma_ab.
 * force_au is in atomic units of force (hartree/bohr); no factor of 1/2 or
 * boundary rescaling is applied. The basin index follows the Biegler–König
 * result ordering: nuclear basins in atom order, then non-nuclear attractors. */
typedef struct aim_ehrenfest_force_basin {
    int32_t attractor_index;
    int32_t atom_index; /* -1 for a non-nuclear attractor */
    int32_t flow_status;
    int32_t converged;
    int64_t n_quadrature_points;
    double attractor_xyz[3]; /* Cartesian bohr; permits exact mapping to stored topology */
    double force_au[3];
} aim_ehrenfest_force_basin;

typedef struct aim_ehrenfest_force_report {
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t flow_status;
    int32_t stress_convention; /* enum aim_diagnostic_force_stress_convention */
    int32_t boundary_convention; /* enum aim_diagnostic_force_boundary_convention */
    int32_t balance_law; /* enum aim_diagnostic_force_balance_law */
    int32_t frame_convention; /* enum aim_diagnostic_force_frame_convention */
    int32_t independent_molecular_balance_available;
    int32_t force_quadrature_error_available; /* 0: the BK estimator does not estimate this observable */
    int32_t moving_boundary_terms_available; /* 0: this is a volume force on one instantaneous slice */
    int64_t n_quadrature_points;
    double electron_population_residual; /* sum of rho-basin populations minus wfn electron count */
    double basin_sum_au[3]; /* deterministic sum of the unmodified regional force integrals */
    double molecular_reference_au[3]; /* analytic whole-space integral; zero by stress decay at infinity */
    double balance_residual_au[3]; /* basin_sum_au - molecular_reference_au */
} aim_ehrenfest_force_report;

/* Integrate the existing scalar rho-basins' sampled quadrature nodes against
 * the pointwise Bader quantum-stress force F_a = -sum_b d_b sigma_ab. The
 * stress convention is sigma_ab = (1/2) sum_i n_i Re[psi_i* d_ab psi_i -
 * (d_a psi_i)* d_b psi_i], using ordinary Cartesian derivatives as in
 * aim_eval_observables_batch. sigma is in hartree/bohr^3, F in
 * hartree/bohr^4, and each regional force integral in hartree/bohr. Frame is
 * the WFN Cartesian snapshot, with coordinates in bohr.
 *
 * The partition is the instantaneous scalar rho zero-flux partition
 * (grad(rho).n = 0). No moving-boundary term is included or implied. The
 * independent molecular balance is the exact whole-space divergence law
 * integral(-div sigma) = -lim_(R->infinity) integral_(S_R) sigma.n dS = 0;
 * finite Gaussian scalar states without EDF or external electromagnetic/gauge
 * data have vanishing stress at infinity. Raw regional values are retained,
 * including on AIM_ERR_CONVERGE. The BK error estimator does not control this
 * force observable, so no force-specific regional error bound is claimed.
 *
 * Real and complex scalar orbitals are evaluated by the existing point API.
 * EDF, external field/gauge frames, and 2c/4c spinor stress operators are not
 * represented by that scalar stress and return AIM_ERR_UNSUPPORTED. `ctx` may
 * be NULL for serial basin integration. cp_options and flow_options may be
 * NULL to select the existing defaults. `max_basins` is the output capacity;
 * results use the Biegler–König order documented above. */
AIM_API int32_t aim_diagnostic_ehrenfest_force_wfn(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_ehrenfest_force_basin *basins_out,
    aim_ehrenfest_force_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_DIAGNOSTICS_H */

/* include/aim/h5.h */
/*
 * aim/h5.h — AIM HDF5 Format (aim_h5 v1.0, default .h5 / .aimh5) HDF5 container, libver, locking,
 * multi-molecule, /integrals, /approx_density, /aim & /aim/debug traced paths
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_H5_H
#define AIM_H5_H


#ifdef __cplusplus
extern "C" {
#endif

/* aim_h5 v1.0 HDF5 binary storage standard (CONVENTIONS.md Section 4.8).
 * aim_has_hdf5() returns 1 if libaim was compiled with HDF5 support, 0 otherwise.
 * aim_is_h5_file() checks HDF5 magic bytes and, when HDF5 is available, root attribute format="aim_h5".
 * When HDF5 is disabled, aim_wfx_to_h5 / aim_h5_to_wfx return AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_has_hdf5(void);
AIM_API int32_t aim_is_h5_file(const char *path);
AIM_API int32_t aim_wfx_to_h5(const char *wfx_path, const char *h5_path);
AIM_API int32_t aim_h5_to_wfx(const char *h5_path, const char *wfx_path);

/* HDF5 file-format compatibility bounds (H5Pset_libver_bounds). Default is (V110, V110) so files written on
 * HDF5 2.x remain readable by HDF5 >= 1.10 readers. */
typedef enum aim_h5_libver {
    AIM_H5_LIBVER_V18    = 1,
    AIM_H5_LIBVER_V110   = 2,
    AIM_H5_LIBVER_V112   = 3,
    AIM_H5_LIBVER_V114   = 4,
    AIM_H5_LIBVER_LATEST = 5
} aim_h5_libver;

AIM_API int32_t aim_h5_set_libver(int32_t low_bound, int32_t high_bound);
AIM_API int32_t aim_h5_get_libver(int32_t *low_bound_out, int32_t *high_bound_out);
AIM_API int32_t aim_h5_get_file_libver(
    const char *h5_path, int32_t *low_bound_out, int32_t *high_bound_out);

/* Process-wide recursive mutex serializing all libhdf5 access ("one thread access at a time"). */
AIM_API void aim_h5_io_lock(void);
AIM_API void aim_h5_io_unlock(void);

/* Multi-molecule calculation project containers (/project + /molecules/<mol_id>/...) alongside
 * "path/to/project.aimh5#mol_id" addressing accepted by aim_wfn_load_file, aim_wfx_4c_density_load_state,
 * and all aim_h5_* functions. */
AIM_API int32_t aim_h5_project_create(const char *h5_path, const char *project_title);
AIM_API int32_t aim_h5_molecule_count(const char *h5_path, int32_t *count_out);
AIM_API int32_t aim_h5_molecule_id(
    const char *h5_path, int32_t mol_index, int32_t id_capacity, char *mol_id_out);
AIM_API int32_t aim_h5_set_active_molecule(const char *h5_path, const char *mol_id);
AIM_API int32_t aim_h5_get_active_molecule(
    const char *h5_path, int32_t id_capacity, char *mol_id_out);
AIM_API int32_t aim_h5_add_wfx_molecule(
    const char *h5_path, const char *mol_id, const char *wfx_path);
AIM_API int32_t aim_h5_add_wfn_molecule(
    const char *h5_path, const char *mol_id, const aim_wfn *wfn, const char *title);
AIM_API int32_t aim_h5_extract_molecule_wfx(
    const char *h5_path, const char *mol_id, const char *wfx_out_path);
AIM_API aim_wfn *aim_h5_load_molecule(
    const char *h5_path, const char *mol_id, double *ortho_err_out, int32_t *status_out);
AIM_API int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_iqa, int32_t populate_integrals,
    int32_t *n_done_out);

typedef struct aim_h5_int1e {
    const char   *basis_space;        /* "unrolled_primitives", "contracted_ao", "mo", "spinor" */
    const char   *provider;           /* nullable */
    int32_t       n_basis;
    double        core_energy_hartree; /* NAN if unset */
    const double *overlap;            /* nullable [n_basis * n_basis] */
    const double *kinetic;            /* nullable [n_basis * n_basis] */
    const double *nuclear_attraction; /* nullable [n_basis * n_basis] */
    const double *ecp;                /* nullable [n_basis * n_basis] */
    const double *core_hamiltonian;   /* nullable [n_basis * n_basis] */
    const double *fock;               /* nullable [n_basis * n_basis] */
    const double *multipole_origin;   /* nullable [3] bohr */
    const double *dipole;             /* nullable [3 * n_basis * n_basis] */
    const double *quadrupole;         /* nullable [6 * n_basis * n_basis] */
} aim_h5_int1e;

AIM_API int32_t aim_h5_write_int1e(const char *h5_path, const aim_h5_int1e *ints1e);
AIM_API int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out);
/* Optional producer total in /system/energy_hartree. This value alone does
 * not identify the Hamiltonian or selected state of an AIM decomposition. */
AIM_API int32_t aim_h5_read_source_energy(const char *h5_path, double *energy_out);
/* Query (out == NULL) or read a 1e integral tensor from /integrals/one_electron (or /integrals/relativistic
 * when matrix_name is "overlap_large", "overlap_small", or "linear_momentum_ls").
 * For 2D [N, N] matrices, *n_comp_out = 1, *n_row_out = N, *n_col_out = N; for 3D [C, R, K], *n_comp_out = C. */
AIM_API int32_t aim_h5_read_int1e_matrix(
    const char *h5_path,
    const char *matrix_name,
    int32_t *n_comp_out,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

AIM_API int32_t aim_h5_write_eri(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    double tau,
    int32_t as_sparse_coo,
    const double *eri_dense_chemist);
AIM_API int32_t aim_h5_write_eri_coo(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    int32_t symmetry_fold,
    double tau,
    aim_int n_nonzero,
    const int32_t *indices_pqrs_0based,
    const double *values_re,
    const double *values_im);
AIM_API int32_t aim_h5_write_cholesky_df(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    int32_t n_fit,
    double max_residual,
    const double *factors_re);
/* Reconstruct dense chemist [n_basis^4] ERI from "dense", "sparse_coo" (fold 1 or 8), or "cholesky_df".
 * Pass eri_out == NULL to query *n_basis_out. */
AIM_API int32_t aim_h5_read_eri_dense(
    const char *h5_path,
    int32_t *n_basis_out,
    size_t capacity,
    double *eri_out);

AIM_API int32_t aim_h5_write_aom(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basins,
    int32_t n_orb,
    const double *aom_re,
    const double *aom_im);
AIM_API int32_t aim_h5_read_aom(
    const char *h5_path,
    int32_t *n_basins_out,
    int32_t *n_orb_out,
    int32_t *has_im_out,
    size_t capacity,
    double *aom_re_out,
    double *aom_im_out);

/* Compute exact analytical McMurchie-Davidson 1e (S, T, V_ne, H_core = T + V_ne, V_nn) and optional 2e
 * integrals (screened at tau, stored as dense or 8-fold sparse_coo) from wfn into /integrals of h5_path. */
AIM_API int32_t aim_h5_populate_md_integrals(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *h5_path,
    int32_t include_2e,
    int32_t as_sparse_coo,
    double tau);

/* -------------------------------------------------------------------------
 * 8b. aim_h5 v1.0 /aim Calculation Project Persistence & End-to-End Driver
 * ------------------------------------------------------------------------- */
typedef struct aim_h5_iqa_data {
    int32_t n_atoms;
    int32_t is_four_component;             /* 0 = NR/scalar IQA, 1 = 4c Dirac-Coulomb-(Gaunt/Breit) */
    const double *e_intra;                 /* [n_atoms], may be NULL */
    const double *e_inter_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_coul_matrix;           /* [n_atoms * n_atoms], may be NULL */
    const double *v_xc_matrix;             /* [n_atoms * n_atoms], may be NULL */
    const double *v_gaunt_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_breit_retard_matrix;   /* [n_atoms * n_atoms], may be NULL */
    const double *v_nuc_rep_matrix;        /* [n_atoms * n_atoms], may be NULL */
    const aim_4c_atom_iqa *atoms_4c;     /* [n_atoms], may be NULL */
    const aim_4c_iqa_report *report_4c;  /* may be NULL */
} aim_h5_iqa_data;

AIM_API int32_t aim_h5_write_topology(
    const char *h5_path,
    int32_t n_cps,
    const aim_cp *cps,
    const aim_cp_search_report *report_opt);

/* Pass cps_out == NULL to query *n_cps_out (and optionally *report_out). */
AIM_API int32_t aim_h5_read_topology(
    const char *h5_path,
    int32_t *n_cps_out,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report_out);

AIM_API int32_t aim_h5_write_basins(
    const char *h5_path,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const aim_basin_error *errors_opt,
    int32_t has_iqa);

/* Pass NULL for both arrays to query *n_atoms_out (and optionally *has_iqa_out).
 * Each requested array must have at least max_atoms entries. */
AIM_API int32_t aim_h5_read_basins(
    const char *h5_path,
    int32_t *n_atoms_out,
    int32_t *has_iqa_out,
    int32_t max_atoms,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);
/* Integration telemetry for the stored basin table: 1 for the spinor
 * integrator, 0 for scalar. AIM_ERR_UNSUPPORTED when no flag was recorded. */
AIM_API int32_t aim_h5_read_spinor_basin_flag(const char *h5_path, int32_t *spinor_out);
/* Read the basin table's errors_present flag. An unmarked older table
 * returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_h5_read_basin_errors_present(const char *h5_path, int32_t *present_out);

/* Source operator selected for the stored four-component basin energy.
 * Returns exactly one of AIM_4C_IQA_COULOMB, AIM_4C_IQA_GAUNT, AIM_4C_IQA_BREIT.
 * AIM_ERR_UNSUPPORTED indicates that no operator was recorded. */
AIM_API int32_t aim_h5_read_4c_energy_operator(const char *h5_path, uint32_t *operator_out);

AIM_API int32_t aim_h5_write_iqa(
    const char *h5_path,
    const aim_h5_iqa_data *iqa);

/* Read "e_intra" ([n_atoms, 1]) or any [n_atoms, n_atoms] IQA dataset from /aim/iqa.
 * Pass out == NULL to query *n_row_out and *n_col_out. */
AIM_API int32_t aim_h5_read_iqa_matrix(
    const char *h5_path,
    const char *name,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

/* IQA mode for aim_h5_run_project / aim_h5_run_all_molecules:
 *   AIM_H5_IQA_OFF  (0): skip IQA; compute topology, basins, approx_density & traced paths
 *   AIM_H5_IQA_ON   (1): require IQA; return AIM_ERR_UNSUPPORTED if pair density is unavailable
 *   AIM_H5_IQA_AUTO (2): compute 3D/4c IQA whenever supported; fall back to has_iqa=0 on AIM_ERR_UNSUPPORTED */
enum aim_h5_iqa_mode {
    AIM_H5_IQA_OFF  = 0,
    AIM_H5_IQA_ON   = 1,
    AIM_H5_IQA_AUTO = 2
};

/* Copy raw input WFX `in_wfx_path` (stripping any prior `<AIM ...>` result blocks and `<End of WFX File>`),
 * append `<AIM ...>` output blocks mirroring `/aim` and `/approx_density` from `h5_path` (supports `#mol_id`),
 * and terminate with `<End of WFX File>` into `out_wfx_path` (`in_wfx_path` and `out_wfx_path` may alias). */
AIM_API int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path);

/* Load h5_path, run critical-point search + adaptive basin integration (with optional IQA) + optional
 * McMurchie-Davidson integral population (populate_integrals: 0=none, 1=1e, 2=1e+2e), and store results
 * in /aim and /integrals of h5_path. */
AIM_API int32_t aim_h5_run_project(
    aim_ctx *ctx,
    const char *h5_path,
    int32_t compute_iqa,
    int32_t populate_integrals,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* /approx_density ("cartoon") Becke multipole cubic-spline model & superlevel persistence merge tree */
AIM_API int32_t aim_h5_write_approx_density(
    const char *h5_path,
    const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps,
    const aim_cp *cartoon_cps_opt);

AIM_API aim_multipole_approx_density *aim_h5_load_approx_density(
    const char *h5_path,
    aim_multipole_approx_density_report *report_out_opt,
    int32_t *status_out);

AIM_API int32_t aim_h5_build_and_store_approx_density(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_multipole_approx_density_options *options_opt);

AIM_API int32_t aim_h5_write_persistence_tree(
    const char *h5_path,
    int32_t n_peaks,
    const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt);

AIM_API int32_t aim_h5_read_persistence_tree(
    const char *h5_path,
    int32_t *n_peaks_out,
    int32_t capacity,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out_opt);

/* /aim/debug traced gradient paths (BCP bond-path branches, RCP branches, & basin-flow debug rays) */
enum aim_h5_path_kind {
    AIM_H5_PATH_BOND_BRANCH    = 1, /* ascending grad(rho) branch from a (3,-1) BCP to a (3,-3) attractor */
    AIM_H5_PATH_RING_BRANCH    = 2, /* branch from a (3,+1) RCP */
    AIM_H5_PATH_BASIN_FLOW_RAY = 3, /* sampled basin-integration / steepest-ascent diagnostic ray */
    AIM_H5_PATH_CUSTOM_DEBUG   = 4  /* general solver/user diagnostic trajectory */
};

typedef struct aim_h5_traced_path_meta {
    int32_t path_kind;           /* enum aim_h5_path_kind */
    int32_t source_cp_index;     /* 0-based CP index (e.g. BCP index), or -1 */
    int32_t branch_sign;         /* -1 or +1 along principal eigenvector, or 0 */
    int32_t terminus_atom_index; /* 0-based nucleus/atom index reached, or -1 */
    int32_t terminus_cp_index;   /* 0-based attractor CP index reached, or -1 */
    int32_t n_points;            /* number of 3D vertices in this path */
    int32_t point_offset;        /* 0-based start offset into points_xyz[total_points * 3] */
    int32_t converged;           /* 1 if reached a listed attractor/terminus, else 0 */
    double  arc_length_bohr;     /* cumulative Euclidean polyline arc length in bohr */
    double  min_rho;             /* minimum density sampled along path */
    double  max_rho;             /* maximum density sampled along path */
} aim_h5_traced_path_meta;

AIM_API int32_t aim_h5_write_traced_paths(
    const char *h5_path,
    int32_t n_paths,
    const aim_h5_traced_path_meta *paths,
    int32_t total_points,
    const double *points_xyz,
    const double *points_rho_opt,
    const double *points_grad_norm_opt);

/* Pass paths_out == NULL to query *n_paths_out and *total_points_out. */
AIM_API int32_t aim_h5_read_traced_paths(
    const char *h5_path,
    int32_t *n_paths_out,
    int32_t *total_points_out,
    int32_t max_paths,
    aim_h5_traced_path_meta *paths_out,
    size_t max_points,
    double *points_xyz_out,
    double *points_rho_out_opt,
    double *points_grad_norm_out_opt);

/* -------------------------------------------------------------------------
 * 8c. Solid-State Open-Standard HDF5 Bridge (ESHDF, QEH5, TREXIO) & T^3 Field
 * ------------------------------------------------------------------------- */
enum aim_h5_schema {
    AIM_H5_SCHEMA_UNKNOWN = 0,
    AIM_H5_SCHEMA_AIMH5   = 1,
    AIM_H5_SCHEMA_ESHDF   = 2,
    AIM_H5_SCHEMA_QEH5    = 3,
    AIM_H5_SCHEMA_TREXIO  = 4
};

AIM_API int32_t aim_h5_detect_schema(const char *path, int32_t *schema_out);
AIM_API int32_t aim_h5_import_eshdf(
    aim_ctx *ctx, const char *eshdf_path, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_eshdf(
    aim_ctx *ctx, const char *aimh5_path, const char *eshdf_out_path, const int32_t mesh_opt3[3]);
AIM_API int32_t aim_h5_import_qeh5(
    aim_ctx *ctx, const char *qe_path_or_savedir, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_qeh5(
    aim_ctx *ctx, const char *aimh5_path, const char *qe_out_path, const int32_t mesh_opt3[3]);
AIM_API int32_t aim_h5_import_trexio(
    aim_ctx *ctx, const char *trexio_path, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_trexio(
    aim_ctx *ctx, const char *aimh5_path, const char *trexio_out_path);
AIM_API int32_t aim_h5_periodic_grid_info(
    const char *aimh5_path, int32_t mesh_out3[3], double lattice_bohr_out9[9]);
/* Read the stored electron count of the selected periodic system. The flag
 * is one for a producer-reported count and zero for a Fourier-derived count
 * or an older file without count provenance. Both outputs are required. */
AIM_API int32_t aim_h5_read_periodic_electron_count(
    const char *aimh5_path, double *nelec_out, int32_t *source_reported_out);
/* Evaluate the C2 periodic cubic B-spline with the density-grid samples as
 * control coefficients. This approximation preserves the cell integral and
 * positivity of nonnegative samples but smooths values at individual knots. */
AIM_API int32_t aim_h5_eval_periodic_density(
    const char *aimh5_path, aim_int n_pts, const double *xyz_bohr,
    int32_t deriv_order, double *rho_out, double *grad_out, double *hess_out);

/* -------------------------------------------------------------------------
 * 8d. Molecular Graph, Subset Refine, Cartesian NO/Field Grids, 3-Way Codec & Seed Driver
 * ------------------------------------------------------------------------- */
typedef struct aim_h5_project_options {
    int32_t        compute_iqa;          /* enum aim_h5_iqa_mode */
    int32_t        populate_integrals;   /* 0=none, 1=1e, 2=1e+2e */
    int32_t        graph_only;           /* 1 = stop after topology, traced paths & /aim/molecular_graph */
    int32_t        force_c1_symmetry;    /* 1 = explicit C1 evaluation */
    int32_t        n_selected_basins;    /* 0 = all atoms; >0 = 1-based subset in selected_basins[] */
    const int32_t *selected_basins;      /* nullable [n_selected_basins], 1-based atom indices */
    double         scale_factor;         /* <= 0 selects 1.0; >1.0 finer, <1.0 coarser */
    int32_t        store_cartesian_ias;  /* 1 = persist angular + Cartesian IAS surface rays in /aim/ias */
} aim_h5_project_options;

AIM_API int32_t aim_h5_write_molecular_graph(
    const char *h5_path,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t n_bonds,
    const int32_t *bond_pairs2,
    const int32_t *bcp_indices_opt);

AIM_API int32_t aim_h5_read_molecular_graph(
    const char *h5_path,
    int32_t *n_cps_out,
    int32_t *n_bonds_out,
    int32_t max_bonds,
    int32_t *bond_pairs2_out,
    int32_t *bcp_indices_out_opt);

/* Graph-only molecular runs leave n_atoms_out at zero. A requested IAS export
 * stores converged patches and their angular and Cartesian coordinates. Missing
 * patches are counted in /aim/ias/n_unconverged and return AIM_ERR_CONVERGE.
 * Periodic-grid input supports a full density-only project with default options. */
AIM_API int32_t aim_h5_run_project_ext(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_project_options *options_opt,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* The selector report describes the scalar field actually used by an end-to-end
 * project run. requested_id is "auto" when requested_selector_opt is NULL or
 * empty. effective_id is the registry field that defines the partition; a
 * monotone descriptor, when explicitly requested, is recorded separately and
 * does not replace raw-density basin populations. Marks use AIM_MARK_* and
 * tiers use AIM_TIER_* from aim/wfn.h. A zero n_selected_basins means all
 * basins; explicit 1-based basin IDs remain in /aim/selector in the file. */
enum {
    AIM_H5_SELECTOR_ID_CAP = 32,
    AIM_H5_SELECTOR_TRANSFORM_CAP = 32,
    AIM_H5_SELECTOR_FRAME_CAP = 32,
    AIM_H5_SELECTOR_REPRESENTATION_CAP = 32
};

typedef struct aim_h5_selector_report {
    char requested_id[AIM_H5_SELECTOR_ID_CAP];
    char effective_id[AIM_H5_SELECTOR_ID_CAP];
    char descriptor_id[AIM_H5_SELECTOR_ID_CAP];
    char transform_id[AIM_H5_SELECTOR_TRANSFORM_CAP];
    char slice_frame[AIM_H5_SELECTOR_FRAME_CAP];
    char representation_id[AIM_H5_SELECTOR_REPRESENTATION_CAP];
    int32_t registry_marks[5]; /* M1..M5: AIM_MARK_* */
    int32_t marks_met;
    int32_t tier;              /* AIM_TIER_* */
    int32_t best_case_tier;    /* AIM_TIER_* */
    int32_t rho_alias_to_J0_space;
    int32_t n_selected_basins; /* 0 means all basins */
    int32_t populate_integrals; /* resolved value actually requested from the core */
} aim_h5_selector_report;

/* Select a registry-backed field while running the same project pipeline as
 * aim_h5_run_project_ext. NULL/empty selection chooses rho for scalar, Pauli
 * and periodic representations, and J0_space on the nuclear-rest slice for a
 * Dirac four-component spinor. "f_of_rho" is an explicit ln(1+rho) descriptor
 * of the same raw-rho partition. Existing "rho" requests remain an alias for
 * J0_space on four-component input. Diagnostic/red registry entries cannot
 * define basins. A populate_integrals value of -1 requests representation-
 * dependent automatic selection on this API; older entry points retain their
 * original option range. */
AIM_API int32_t aim_h5_run_project_selected(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_project_options *options_opt,
    const char *requested_selector_opt,
    aim_h5_selector_report *selector_report_opt,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* Generate/update the Cartesian IAS samples from the already stored molecular
 * graph. This does not rerun topology, basin populations or project status. */
AIM_API int32_t aim_h5_generate_cartesian_ias(aim_ctx *ctx, const char *h5_path);

AIM_API int32_t aim_h5_generate_grid(
    aim_ctx *ctx,
    const char *h5_path,
    const char *grid_name,
    const char *field_name,
    double spacing_bohr,
    const char *cube_out_path_opt);

/* aim.container.v1 exports include a human-readable preview of available
 * geometry, scalar orbitals, topology and basin observables. source_hex,
 * source_size and source_format carry the authoritative native file, preserving
 * spinors, additional molecules and analysis groups on same-format restoration.
 * Without all three file-image members, a structured document describes a scalar
 * primitive orbital model (optional imaginary coefficients in mo_prim_coeffs_im) with optional topology and basin data. */
AIM_API int32_t aim_json_export_file(const char *src_path, const char *json_out_path);
AIM_API int32_t aim_json_import_to_h5(const char *json_path, const char *h5_out_path);
AIM_API int32_t aim_convert_container(const char *src_path, const char *dst_path);

typedef struct aim_qc_driver_info {
    char    slug[32];
    char    executable[256];
    int32_t available;
    int32_t supports_pbc;
    int32_t supports_4c;
} aim_qc_driver_info;

AIM_API int32_t aim_qc_discover_drivers(
    int32_t capacity, aim_qc_driver_info *out, int32_t *n_found_out);

AIM_API int32_t aim_qc_compute_from_seed_wfx(
    aim_ctx *ctx,
    const char *seed_wfx_path,
    const char *driver_opt,
    const char *out_path,
    int32_t compute_iqa,
    int32_t run_aim);

/* Opt-in diagnostics persisted below /aim/diagnostics. A request replaces the
 * complete diagnostics group atomically; passing components == 0 clears any
 * previous result. An empty explicit basin list uses /aim/selector's stored
 * effective 1-based subset when present, or all stored basins otherwise.
 * surface is an optional caller-owned mesh for noether_current. IAS current
 * flux uses stored/generated Cartesian IAS patches when surface is NULL and
 * the IAS component is requested. stored_boundary_motion applies only to
 * those stored patches. A moving request is retained as unavailable for the
 * relative-flux component because these stored patches carry no velocity data;
 * the laboratory-frame flux is still reported. */
enum aim_h5_diagnostic_component {
    AIM_H5_DIAG_NOETHER_CURRENT = 1u << 0,
    AIM_H5_DIAG_EHRENFEST_FORCE = 1u << 1,
    AIM_H5_DIAG_IAS_CURRENT_FLUX = 1u << 2
};

typedef struct aim_h5_diagnostics_options {
    uint32_t components;
    int32_t n_selected_basins;
    const int32_t *selected_basins; /* optional [n_selected_basins], 1-based */
    const aim_diagnostic_surface *surface; /* optional caller-supplied Noether-current mesh */
    const aim_diagnostic_current_options *current_options;
    int32_t stored_boundary_motion; /* enum aim_diagnostic_boundary_motion */
} aim_h5_diagnostics_options;

AIM_API int32_t aim_h5_run_project_diagnostics(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_diagnostics_options *options_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_H5_H */

/* include/aim/observables.h */
/*
 * aim/observables.h — Complete Pointwise Field Observatory, Exact AOM Localization /
 *                     Delocalization (lambda / delta), & Energy-Tied Ring Aromaticity
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_OBSERVABLES_H
#define AIM_OBSERVABLES_H


#ifdef __cplusplus
extern "C" {
#endif

/* Complete pointwise real-space AIM observable suite at one coordinate r_bohr:
 * covers Bader (1990), TOPOND, critic2, Multiwfn, and canonical AIM fields.
 * Scalar EDF cores lack orbital currents and kinetic stresses; these entries are NaN. */
typedef struct aim_point_observables {
    double rho;             /* electron density rho(r) (with <EDF>) */
    double grad_norm;       /* |grad rho(r)| */
    double grad[3];         /* Cartesian grad rho(r) */
    double hess[9];         /* symmetric row-major Hessian d_a d_b rho(r) */
    double hess_eig[3];     /* ascending Hessian eigenvalues lambda_1 <= lambda_2 <= lambda_3 */
    double laplacian;       /* del^2 rho(r) = lambda_1 + lambda_2 + lambda_3 */
    double L_topond;        /* -del^2 rho(r) (Gatti TOPOND convention; positive in VSCCs) */
    double ellipticity;     /* lambda_1 / lambda_2 - 1 when lambda_2 < 0, else NaN */
    double bond_metallicity;/* rho / del^2 rho when |del^2 rho| > 0, else NaN */

    double G;               /* positive-definite kinetic energy density >= 0 */
    double K;               /* Schrodinger Laplacian kinetic energy density */
    double L_bader;         /* K - G = -0.25 * del^2 rho */
    double G_parallel;      /* component of G along unit grad rho */
    double G_perp;          /* G - G_parallel */
    double j_paramag[3];    /* paramagnetic orbital probability current (0 for real orbitals) */
    double G_weizsacker;    /* |grad rho|^2 / (8 rho) */
    double D_pauli;         /* intrinsic Pauli density G - G_weizsacker - |j_paramag|^2/(2 rho) */
    double G_tf;            /* uniform-gas Thomas-Fermi kinetic density (3/10)(3 pi^2)^(2/3) rho^(5/3) */

    double stress[9];       /* Bader symmetric 3x3 quantum stress tensor sigma_{ab}(r) */
    double stress_trace;    /* Tr(sigma) = -G - K = 0.25 del^2 rho - 2G */
    double F_ehrenfest[3];  /* Ehrenfest force density F_a = -sum_b d_b sigma_{ab} */

    double elf;             /* Becke-Edgecombe Electron Localization Function in [0, 1] */
    double lol;             /* Schmider-Becke Localized Orbital Locator in [0, 1] */
    double rdg;             /* Reduced Density Gradient s = |grad rho| / (2 (3 pi^2)^(1/3) rho^(4/3)) */
    double nci;             /* sign(lambda_2) * rho (Johnson-Yang non-covalent interaction descriptor) */
    double dori;            /* Density Overlap Regions Indicator in [0, 1] */
    double shannon_entropy; /* -rho ln rho */
    double fisher_info;     /* |grad rho|^2 / rho */
    double esp;             /* electrostatic potential phi_tot(r) in hartree / |e| */
    double v_virial;        /* local virial potential energy density Tr(sigma) = -2G + 0.25 del^2 rho */
    double H_cremer_kraka;  /* total energy density H = G + v_virial = 0.25 del^2 rho - G */
} aim_point_observables;

AIM_API int32_t aim_eval_observables_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t include_esp,
    aim_point_observables *out);

/* Per-basin Atomic Overlap Matrix (AOM) & Fermion Localization / Delocalization summary. */
typedef struct aim_aom_atom_result {
    int32_t atom_index;
    double  N;                     /* basin population N(Omega_A) from AOM trace */
    double  lambda_loc;            /* Fermi-hole localization index lambda(A) */
    double  deloc_total;           /* sum_{B != A} delta(A, B) */
    double  percent_loc;           /* l(Omega_A) = lambda(A) / N(Omega_A) */
    double  variance;              /* N(Omega_A) - lambda(A) = 0.5 * deloc_total */
    double  sum_rule_residual;     /* N(Omega_A) - (lambda(A) + 0.5 * deloc_total) */
    double  quadrupole_traceless[9]; /* -int_{Omega_A} (3 d_a d_b - r^2 delta_{ab}) rho dV */
    double  r_bonded;              /* shortest nuclear distance to a resolved BCP connected to A, NaN if none */
    double  r_nonbonded;           /* effective spherical 0.001 a.u. radius (3*V/(4*pi))^(1/3) */
} aim_aom_atom_result;

AIM_API int32_t aim_compute_aom_localization(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_atoms,
    const aim_atom_result *atoms_opt,  /* nullable per-atom isodensity volumes in atom order */
    int32_t radial_n,                  /* <= 0 selects 24 */
    int32_t lebedev_n,                 /* <= 0 selects 50 */
    aim_aom_atom_result *aom_out,      /* [n_atoms] */
    double *aom_re_out,                /* nullable [n_atoms * n_no * n_no] */
    double *delta_out,                 /* nullable [n_atoms * n_atoms] */
    double *vxc_pair_out);             /* nullable [n_atoms * n_atoms] symmetric V_xc(A,B) in hartree */

#define AIM_MAX_RING_MEMBERS 12

/* Fundamental topological ring & AIM energy-tied atomic aromaticity partition. */
typedef struct aim_ring_aromaticity {
    int32_t n_members;
    int32_t member_atoms[AIM_MAX_RING_MEMBERS];
    int32_t rcp_index;
    double  ring_center[3];
    double  I_ring;                               /* Giambiagi-Bultinck multicenter index */
    double  I_ring_norm;                          /* |I_ring|^(1 / n_members) */
    double  MCI;                                  /* multicenter delocalization index */
    double  PDI;                                  /* para-delocalization index (n_members == 6; else NaN) */
    double  E_xc_12_sum;                          /* summed 1,2-bonded ring XC energy in hartree */
    double  E_xc_trans_sum;                       /* summed >=1,3 trans-annular XC stabilization in hartree */
    double  E_arom_total;                         /* signed trans-annular exchange weighted by local bond equalization */
    double  per_atom_E_xc_12[AIM_MAX_RING_MEMBERS];
    double  per_atom_E_xc_trans[AIM_MAX_RING_MEMBERS];
    double  per_atom_eta_eq[AIM_MAX_RING_MEMBERS];
    double  per_atom_E_arom[AIM_MAX_RING_MEMBERS];/* local contribution to the exchange-based estimator (hartree) */
    double  per_atom_weight[AIM_MAX_RING_MEMBERS];/* fraction of E_arom_total carried by atom A */
} aim_ring_aromaticity;

AIM_API int32_t aim_compute_aromaticity(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t radial_n,
    int32_t lebedev_n,
    int32_t max_rings,
    aim_ring_aromaticity *rings_out,
    int32_t *n_rings_out); /* required capacity; positive insufficient max_rings returns AIM_ERR_RANGE */

/* Persist /aim/localization and /aim/aromaticity datasets into aim_h5 container. */
AIM_API int32_t aim_h5_write_localization_and_aromaticity(
    const char *h5_path,
    int32_t n_atoms,
    int32_t n_orb,
    const aim_aom_atom_result *aom_atoms,
    const double *aom_re_opt,
    const double *delta_mat_opt,
    const double *vxc_mat_opt,
    int32_t n_rings,
    const aim_ring_aromaticity *rings_opt);

/* AIM-Guided GASSCF / CASSCF Active-Space Selector via Real-Space Basin Overlap S_ij(Omega_A) */
enum aim_gasscf_space_kind {
    AIM_GAS_INACTIVE_CORE  = 0,
    AIM_GAS1_ACTIVE_OCC    = 1,
    AIM_GAS2_ACTIVE_CORR   = 2,
    AIM_GAS_SECONDARY_VIRT = 3
};

typedef struct aim_gasscf_orbital_entry {
    int32_t mo_index;              /* 0-based orbital/NO index (including orthogonal virtuals when n_no < nao) */
    double  occupation;            /* orbital occupation in [0, 2] */
    double  target_basin_weight;   /* fraction of integrated S_ii belonging to the selected basins */
    double  boundary_entanglement; /* 4 * w_i * (1 - w_i) peak across active-basin boundary */
    int32_t gas_space;             /* enum aim_gasscf_space_kind */
} aim_gasscf_orbital_entry;

typedef struct aim_gasscf_plan {
    int32_t n_orb;
    int32_t n_selected_basins;
    int32_t n_inactive_orb;
    int32_t n_gas1_orb;
    int32_t n_gas2_orb;
    int32_t n_active_orb;
    int32_t n_active_elec;
    double  target_electron_sum;
    double  inter_region_deloc;
    char    deck_snippet[2048];
} aim_gasscf_plan;

AIM_API int32_t aim_select_gasscf_active_space(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_selected_basins,
    const int32_t *selected_basins_1based,
    int32_t max_active_orb,
    const char *host_slug_opt,
    aim_gasscf_plan *plan_out,
    int32_t orb_cap,
    aim_gasscf_orbital_entry *orbs_out);

/* State-Interaction Transition Density Partition <Psi_0 | Op | Psi_1> over Real-Space Basins */
typedef struct aim_state_interaction_atom {
    int32_t atom_index;
    double  q_trans;          /* signed transition charge int_{Omega_A} rho^{01}(r) dV */
    double  dipole_local[3];  /* intra-basin polarization int_{Omega_A} (r - R_A) rho^{01} dV */
    double  dipole_flux_ct[3];/* inter-basin charge-transfer flux (R_A - R_CoC) * q_trans */
    double  dipole_total[3];  /* dipole_local + dipole_flux_ct */
    double  mag_dipole_local[3];
    double  mag_dipole_flux[3];
    double  mag_dipole_total[3];
} aim_state_interaction_atom;

typedef struct aim_state_interaction_report {
    int32_t n_atoms;
    double  delta_E_au;
    double  overlap_01;
    double  sum_q_trans;
    double  mu_length_exact[3];
    double  mu_length_basin_sum[3];
    double  p_velocity_exact[3];
    double  m_magnetic_exact[3];
    double  m_magnetic_basin_sum[3];
    double  oscillator_strength_len;
    double  rotatory_strength_cgs_au;
    double  closure_error_mu;
    double  closure_error_mag;
} aim_state_interaction_report;

AIM_API int32_t aim_eval_state_interaction(
    aim_ctx *ctx,
    const aim_wfn *wfn_0,
    const aim_wfn *wfn_1,
    const double *tdm_ao_opt, /* nullable [nao * nao]; NULL constructs a model frontier transition of the one-electron core Hamiltonian */
    double delta_E_au,
    int32_t radial_n,         /* <= 0 selects 20 */
    int32_t lebedev_n,        /* <= 0 selects 50 */
    aim_state_interaction_atom *atoms_out,
    aim_state_interaction_report *rep_out);

/* London-orbital coupled Hartree–Fock response of a field-free, real, closed-shell
 * stationary determinant or a one-electron ground state. Other states return
 * AIM_ERR_UNSUPPORTED. The molecular moment is the analytic AO integral of
 * (r-R_CoC) x j^(B)/(2c), in Gaussian Hartree atomic units. Multiplication by
 * c^2 gives the conventional atomic units of magnetizability. The finite-basis
 * energy curvature additionally contains London-basis derivative terms. */
typedef struct aim_magnetic_atom_result {
    int32_t atom_index;
    double  chi_iso_local_au;          /* Keith local basin moment (r - R_A) x J^(B) */
    double  chi_iso_flux_au;           /* AIM IAS current-transfer flux correction (R_A - R_CoC) x F_A */
    double  chi_iso_total_au;          /* local + flux */
    double  chi_zz_local_au;
    double  chi_zz_flux_au;
    double  chi_zz_total_au;
    double  nmr_sigma_iso_ppm;         /* total isotropic Biot-Savart shielding at nucleus N */
    double  nmr_sigma_intra_basin_ppm; /* intra-basin contribution N <- Omega_N */
    double  nmr_sigma_neighbor_flux_ppm; /* sum_{A != N} sigma(N <- Omega_A) */
} aim_magnetic_atom_result;

typedef struct aim_magnetic_response_report {
    int32_t n_atoms;
    double  chi_iso_mol_au;
    double  chi_iso_keith_local_sum_au;
    double  chi_iso_flux_corr_sum_au;
    double  chi_zz_mol_au;
    double  chi_zz_keith_local_sum_au;
    double  chi_zz_flux_corr_sum_au;
    double  keith_local_fraction;      /* sum(local_zz) / chi_zz_mol when |chi_zz_mol| > 0 */
    double  closure_error_chi; /* tensor L1 difference: basin cubature versus analytic molecular moment */
    double  smallest_rotation_curvature_ha; /* NaN if no occupied–virtual pairs */
    int32_t n_negative_rotation_curvatures; /* nonzero on a magnetically unstable RHF branch */
} aim_magnetic_response_report;

AIM_API int32_t aim_eval_magnetic_response(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t radial_n,
    int32_t lebedev_n,
    aim_magnetic_atom_result *atoms_out,
    double *nmr_basin_matrix_ppm_out, /* nullable [n_atoms * n_atoms]: target N x source basin A */
    aim_magnetic_response_report *rep_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_OBSERVABLES_H */

/* include/aim/scene.h */
/*
 * aim/scene.h — Pure-C17 3D Molecular-Graph Scene Tracer & Exporters
 *               (Interactive Web JS, JSON, Publication SVG, Binary ECMA-363 U3D for 3D-PDF)
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_SCENE_H
#define AIM_SCENE_H


#ifdef __cplusplus
extern "C" {
#endif

enum aim_scene_flags {
    AIM_SCENE_INCLUDE_CPS      = 1,
    AIM_SCENE_INCLUDE_BONDS    = 2,
    AIM_SCENE_INCLUDE_GRADFLOW = 4,
    AIM_SCENE_INCLUDE_IAS      = 8,
    AIM_SCENE_INCLUDE_CONTOURS = 16,
    AIM_SCENE_ALL              = 31
};

enum aim_scene_line_kind {
    AIM_SCENE_LINE_BOND_PATH = 1,
    AIM_SCENE_LINE_GRAD_FLOW = 2,
    AIM_SCENE_LINE_CONTOUR   = 3
};

typedef struct aim_scene_cp {
    int32_t signature;
    int32_t rank;
    double  xyz[3];
    double  rho;
    char    label[24];
} aim_scene_cp;

typedef struct aim_scene_polyline {
    int32_t kind;       /* enum aim_scene_line_kind */
    int32_t atom_a;
    int32_t atom_b;
    int32_t n_pts;
    int32_t pt_offset;  /* offset in points into line_pts_xyz[total_line_pts * 3] */
    double  level_val;
} aim_scene_polyline;

typedef struct aim_scene_mesh {
    int32_t  atom_a;
    int32_t  atom_b;
    int32_t  bcp_index;
    int32_t  n_verts;
    int32_t  n_tris;
    double  *verts_xyz; /* [3 * n_verts] */
    int32_t *tris_idx;  /* [3 * n_tris] */
} aim_scene_mesh;

typedef struct aim_scene {
    char                title[128];
    double              bounds_min[3];
    double              bounds_max[3];
    int32_t             n_atoms;
    double             *atom_Z;
    double             *atom_xyz;       /* [3 * n_atoms] */
    int32_t             n_cps;
    aim_scene_cp       *cps;
    int32_t             n_lines;
    aim_scene_polyline *lines;
    int32_t             total_line_pts;
    double             *line_pts_xyz;   /* [3 * total_line_pts] */
    int32_t             n_meshes;
    aim_scene_mesh     *meshes;
} aim_scene;

AIM_API int32_t aim_scene_build(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *title_opt,
    uint32_t flags,
    aim_scene *out);

AIM_API void aim_scene_free(aim_scene *sc);

AIM_API int32_t aim_scene_export_json(
    const aim_scene *sc,
    const char *out_path);

AIM_API int32_t aim_scene_export_web_js(
    const aim_scene *sc,
    const char *key_slug,
    int32_t append_mode,
    const char *out_path);

AIM_API int32_t aim_scene_export_svg(
    const aim_scene *sc,
    const char *out_path);

/* Emit binary ECMA-363 Universal 3D (.u3d) stream for interactive rotatable 3D-PDF via media9. */
AIM_API int32_t aim_scene_export_u3d(
    const aim_scene *sc,
    const char *out_path);

#ifdef __cplusplus
}
#endif

#endif /* AIM_SCENE_H */

/* include/aim/crystal.h */
/*
 * aim/crystal.h — Periodic Bloch crystals, automatic k-mesh selector & torus topology
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_CRYSTAL_H
#define AIM_CRYSTAL_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 9. Periodic Solids (Automatic k-Point Selection, Built-In Models, & Crystal Zero-Flux)
 * ------------------------------------------------------------------------- */
/* Automatic symmetry-preserving Gamma-centered k-grid selector (CONVENTIONS.md Section 5.3):
 * Given primitive lattice vectors lattice_vectors[9] (row-major [a1; a2; a3] in bohr; zero row = non-periodic)
 * and atomic coordinates atom_xyz[3 * n_atoms], infers periodicity d in {0,1,2,3} (detecting vacuum
 * slab/wire gaps > 12 bohr) and chooses point-group-preserving Gamma-centered counts nk_out3[3]
 * for cutoff length R_k (30 bohr when is_metallic == 0; 50 bohr when is_metallic != 0). */
AIM_API int32_t aim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lattice_vectors,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3);

/* Self-consistent Monkhorst-Pack Bloch crystal constructors (pass nk_mp = AIM_KGRID_AUTO = 0
 * for automatic symmetry-preserving Gamma-centered R_k + gap-adaptive metallic refinement!):
 *   - BCC Li (Im-3m, space group 229, a_bohr ~ 6.597): 14-face Wigner-Seitz cell with <EDF> 1s^2 core;
 *   - Rock-Salt LiH (Fm-3m, space group 225, a_bohr ~ 7.716): Li(4a) + H(4b) ionic crystal.
 * a_bohr is used as given. Returns NULL for an a_bohr that is not a positive finite number, or when the lattice
 * sums of the model would be truncated: when a lattice vector within 22 bohr lies outside |i|, |j|, |k| <= 5 of the
 * primitive vectors, or when more than 512 images lie within 22 bohr (a_bohr <= 5.728312 for BCC Li,
 * a_bohr <= 7.137742 for rock-salt LiH). */
AIM_API aim_crystal *aim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp);
AIM_API aim_crystal *aim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp);

/* Built-in crystal model from geometry: given n_atoms, nuclear_charges, atom_xyz and primitive lattice vectors
 * lattice_vectors[9], returns BCC Li for one atom and rock-salt LiH otherwise on the automatic k grid, with
 * a_bohr = cbrt(2 V) or cbrt(4 V) from the cell volume V, and NULL for zero volume or unsupported cell sizes. */
AIM_API aim_crystal *aim_crystal_model_from_geometry(
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    const double *lattice_vectors);

AIM_API int32_t aim_crystal_kgrid_info(
    const aim_crystal *crystalystal,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out);

AIM_API void           aim_crystal_destroy(aim_crystal *crystal);

AIM_API int32_t aim_crystal_eval_density_batch(
    aim_ctx *ctx,
    const aim_crystal *crystalystal,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out);

/* Verify zero-flux nabla(rho) . n == 0 across crystallographic Wigner-Seitz / mirror faces:
 * writes max |nabla(rho) . n| on {111} and {100} faces into face_flux_out[2]. */
AIM_API int32_t aim_crystal_verify_ws_zero_flux(
    const aim_crystal *crystalystal,
    int32_t n_grid_per_face,
    double *face_flux_out2);

/* Classify torus critical points per primitive cell and verify chi(T^3) = n - b + r - c == 0:
 * writes counts_nbrc_out[4] = {n, b, r, c} and *euler_torus_out = n - b + r - c. The sites and multiplicities are
 * those of a cubic density. They are used only where the cubic group maps the lattice, every atom (modulo the lattice)
 * and the set of k points with its weights and band occupations onto themselves, in a cell whose lattice sums are
 * not cut short (the constructors refuse those); otherwise AIM_ERR_UNSUPPORTED, with nothing written, as for a
 * rock-salt cell with an even number of grid points per axis, or a metal whose band occupations at a k point and at
 * its images differ by more than 1e-9 (an odd automatic grid does not rule that out). */
AIM_API int32_t aim_crystal_torus_topology(
    const aim_crystal *crystalystal,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out);

/* Integrate primitive-cell atomic basins in either AIM_SYM_MAXIMAL (one octant times eight)
 * or explicit AIM_SYM_C1 ("dumb way" full 4*pi rays), reporting honest N(Omega), q, G, K, L:
 * out_atoms_flat[n_basis_atoms * 8] = {Z, N, q, volume, G, K, L, r_bcp_along_bond}
 * summary_out[3] = {N_sum - N_cell_exact, sum_L, max_abs_L}. AIM_SYM_MAXIMAL uses the octants only where the
 * cubic group passes the tests of aim_crystal_torus_topology; otherwise it integrates as AIM_SYM_C1, and
 * r_bcp_along_bond, which rests on that group, is NaN in both modes. */
AIM_API int32_t aim_crystal_integrate_cell_flat(
    aim_ctx *ctx,
    const aim_crystal *crystalystal,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3);

#ifdef __cplusplus
}
#endif

#endif /* AIM_CRYSTAL_H */

/* include/aim/ga_lchem.h */
/*
 * aim/ga_lchem.h — G_{4,4,0} Schwinger-Bader algebra, sector plugins, 15-rung L_chem & MC-AIM
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GA_LCHEM_H
#define AIM_GA_LCHEM_H


#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * 10. G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core, Dyadic <-> Witt
 *     Isomorphism, Auto-Telescoping Compton Horizon, & Sector Plugins
 * ------------------------------------------------------------------------- */
#define AIM_GA44_DIM       256
#define AIM_PLUGIN_ABI_V1  1u

/* Explicitly tagged 2-body XC / cumulant tiers (CONVENTIONS.md Section 6, Principle 5) */
enum aim_xc_tier {
    AIM_XC_NONE          = 0, /* Hartree only / 1e exact */
    AIM_XC_EXACT_2RDM    = 1, /* Exact inactive + active 2-RDM cumulant (KS/KR-SA-GASSCF, FCI) */
    AIM_XC_LOWRANK_MODES = 2, /* Low-rank Cholesky / DF / natural-geminal modes + honest residual */
    AIM_XC_KS_DFT        = 3, /* Semilocal/hybrid Kohn-Sham DFT adapter (never conflated with 2-RDM) */
    AIM_XC_HF_EXCHANGE   = 4, /* Single-determinant RHF/ROHF/UHF Fock exchange cumulant */
    AIM_XC_UNAVAILABLE   = 5  /* The data do not determine the pair density: IQA requests return AIM_ERR_UNSUPPORTED */
};

/* Auto-telescoping Schwinger-Bader horizon selector (lambda_C = 0 on L_BO; 1/c on L_chem) */
enum aim_horizon_mode {
    AIM_HORIZON_AUTO    = 0,
    AIM_HORIZON_SHARP   = 1, /* Heaviside zero-flux basin (lambda_C = 0) */
    AIM_HORIZON_COMPTON = 2  /* Furry Compton POVM + Erf-Maxwell (lambda_C = 1/c) */
};

/* Sector plugin capability flags */
enum aim_plugin_caps {
    AIM_PCAP_WITT_1RDM      = (1u << 0),
    AIM_PCAP_EXACT_2RDM     = (1u << 1),
    AIM_PCAP_LOWRANK_MODES  = (1u << 2),
    AIM_PCAP_KS_DFT         = (1u << 3),
    AIM_PCAP_RELATIVISTIC   = (1u << 4),
    AIM_PCAP_NONBO_WEYL     = (1u << 5),
    AIM_PCAP_PERIODIC_BLOCH = (1u << 6)
};

/* Fixed 256-blade West-Coast G_{4,4,0} multivector (+1,-1,-1,-1, +1,-1, +1,+1):
 * bitmask b in 0..255 represents canonical ordered wedge product of g_0 .. g_7. */
typedef struct aim_mv44 {
    double c[AIM_GA44_DIM];
} aim_mv44;

typedef struct aim_plugin_dso aim_plugin_dso;

/* Polynomial-scaling osp(2 M_F | 2 M_B) -> G_{4,4,0} sector plugin vtable */
typedef struct aim_sector_plugin {
    uint32_t    abi_version;        /* AIM_PLUGIN_ABI_V1 */
    const char *name;               /* e.g. "dirac_4c_krgas", "pyscf_manybody", "cp2k_quickstep" */
    int32_t     m_fermi;            /* M_F fermionic Witt pairs in G_{M_F, M_F, 0} */
    int32_t     m_bose;             /* M_B bosonic Weyl pairs in W_{M_B, M_B} */
    int32_t     xc_tier;            /* enum aim_xc_tier */
    int32_t     horizon_mode;       /* enum aim_horizon_mode */
    uint32_t    capabilities;       /* bitwise OR of enum aim_plugin_caps */
    double      xc_trunc_residual;  /* raw unforced cumulant trace residual for LOWRANK_MODES */
    void       *provider_ctx;

    /* Project osp(2 M_F | 2 M_B) state into a aim_wfn* handle (1-RDM + tagged cumulant + <EDF>) */
    int32_t   (*build_wfn)(void *pctx, aim_ctx *ctx, aim_wfn **wfn_out);

    /* Optional provider-supplied body-frame scalar/current jet. Its field definition and status
     * belong to the provider; this callback alone does not define an all-particle MC-AIM Gamma
     * or connect the field to AIM critical-point/basin analysis. */
    int32_t   (*eval_osmotic_ga44)(
        void *pctx,
        aim_int n_pts,
        const double *xyz_pts,
        double *gamma_osm_out,
        double *grad_gamma_out,
        aim_mv44 *mv_current_out);

    /* Optional symplectic Weyl W_{M_B, M_B} bosonic nuclear/phonon/cavity moments {occ, <q>, <p>} */
    int32_t   (*fetch_weyl_moments)(void *pctx, int32_t *n_modes_out, double *moments_out3);

    void      (*destroy)(void *pctx);
} aim_sector_plugin;

typedef int32_t (*aim_plugin_init_fn)(aim_sector_plugin *out_plugin);

/* West-Coast G_{4,4,0} multivector algebra (+1,-1,-1,-1, +1,-1, +1,+1) */
AIM_API int32_t aim_ga44_metric_sig(int32_t *sig_out8);
AIM_API void    aim_mv44_zero(aim_mv44 *out);
AIM_API void    aim_mv44_scalar(double s, aim_mv44 *out);
AIM_API int32_t aim_mv44_blade(uint32_t mask, double coeff, aim_mv44 *out);
AIM_API int32_t aim_mv44_gp(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_wedge(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_lcontract(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);
AIM_API int32_t aim_mv44_reverse(const aim_mv44 *A, aim_mv44 *out);
AIM_API int32_t aim_mv44_commutator(const aim_mv44 *A, const aim_mv44 *B, aim_mv44 *out);

/* Conformal G_{1,1,0} null Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
AIM_API int32_t aim_mv44_null_conformal(
    aim_mv44 *eo_out,
    aim_mv44 *einf_out,
    aim_mv44 *dvir_out);

/* Bijective Isomorphism: 3x3 Gibbs Dyadic M[9] <-> G_{3,3,0}^+ Grade-2 Witt Bivector B_M in G_{4,4,0}
 *   B_M = 0.5 * sum_{i,j=1}^3 M_{ij} (w_i ^ w^j),  [B_A, B_B] == B_{[A, B]},  Tr(M) recovered exactly. */
AIM_API int32_t aim_dyadic3x3_to_witt44(const double *M9, aim_mv44 *B_out);
AIM_API int32_t aim_witt44_to_dyadic3x3(const aim_mv44 *B_in, double *M9_out, double *trace_out);

/* Faraday bivector F = E + c I_4 B and Maxwell observables from -F v F/(8 pi).
 * T_dyadic9_out is the row-major traction stress sigma_ij. With metric (+---)
 * and x^0 = c t, the outward field momentum flux is T_EM^ij = -sigma_ij. */
AIM_API int32_t aim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    aim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out);

/* Origin-covariant charged-basin dipole D_A = d_raw + Q_A e_o under rotor T_{-Y0} = 1 + 0.5 Y0 ^ e_inf */
AIM_API int32_t aim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    aim_mv44 *D_orig_out,
    aim_mv44 *D_shifted_out,
    double *d_shifted3_out);

/* Madelung-Takabayasi-Hestenes 4c polar spinor decomposition in G_{1,3,0}^+ (zero _Complex):
 * returns the electron-sector density Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 >= 0. It may vanish
 * at nodes and is not the mass-weighted all-particle MC-AIM field. */
AIM_API int32_t aim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out);

/* Auto-telescoping Compton Erf-Maxwell kernel & Furry POVM skin (lambda_C = 0 -> sharp L_BO Bader) */
AIM_API double  aim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au);
AIM_API int32_t aim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out);
AIM_API double  aim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c);

/* Tagged XC metadata & dual static/DSO sector-plugin loaders (dlopen / LoadLibraryA) */
AIM_API int32_t aim_wfn_set_xc_metadata(aim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c);
AIM_API int32_t aim_wfn_xc_info(const aim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out);
AIM_API aim_wfn *aim_wfn_from_sector_plugin(aim_ctx *ctx, const aim_sector_plugin *plugin, int32_t *status_out);
AIM_API aim_plugin_dso *aim_plugin_load_dso(const char *dso_path, const char *init_symbol, aim_sector_plugin *plugin_out, int32_t *status_out);
AIM_API void    aim_plugin_unload_dso(aim_plugin_dso *dso, aim_sector_plugin *plugin_inout);

/* -------------------------------------------------------------------------
 * 10. 15-Rung L_chem Model for H2+ & HD+
 * ------------------------------------------------------------------------- */
enum aim_lchem_rung_flags {
    AIM_LCHEM_BO_ONLY     = 0u,
    AIM_LCHEM_E_PAR       = (1u << 0),
    AIM_LCHEM_E_PERP      = (1u << 1),
    AIM_LCHEM_B_STATIC    = (1u << 2),
    AIM_LCHEM_E_OMEGA     = (1u << 3),
    AIM_LCHEM_MASS_DBOC   = (1u << 4),
    AIM_LCHEM_NUCLEI_3B   = (1u << 5),
    AIM_LCHEM_FINITE_SIZE = (1u << 6),
    AIM_LCHEM_DIRAC       = (1u << 7),
    AIM_LCHEM_DIRAC_B     = (1u << 8),
    AIM_LCHEM_MOMENTS     = (1u << 9),
    AIM_LCHEM_ROT_MAG     = (1u << 10),
    AIM_LCHEM_DIRAC_NUC   = (1u << 11),
    AIM_LCHEM_MIXED_OPT   = (1u << 12),
    AIM_LCHEM_CAVITY      = (1u << 13),
    AIM_LCHEM_QED_LAMB    = (1u << 14),
    AIM_LCHEM_ALL_MAX     = 0x7FFFu
};

typedef struct aim_h2p_lchem_params {
    int32_t  is_hd_plus;     /* 0 = H2+, 1 = HD+ */
    uint32_t rung_flags;     /* bitmask of enum aim_lchem_rung_flags */
    int32_t  J_rot;          /* rotational angular momentum J >= 0 */
    double   R_bohr;         /* internuclear distance R > 0.15; QED flag requires R <= 7 bohr */
    double   F_z_au;         /* static axial electric field */
    double   F_x_au;         /* static transverse electric field */
    double   B_z_au;         /* static axial magnetic induction */
    double   omega_au;       /* optical driving frequency */
    double   gamma_damp_au;  /* resonant Lorentzian damping */
    double   lambda_cav_au;  /* Pauli-Fierz cavity coupling strength */
    double   omega_cav_au;   /* quantized cavity mode frequency */
    double   c_au;           /* speed of light (<= 0 uses AIM_C_AU) */
} aim_h2p_lchem_params;

typedef struct aim_h2p_lchem_result {
    double E_BO;
    double alpha_par;
    double alpha_perp;
    double E_DBOC;
    double E_nonBO_shift;
    double N_atom1;
    double N_atom2;
    double z_bcp;
    double rho_bcp;
    double lap_bcp;
    double E_fns;
    double E_Dirac_shift;
    double E_recoil_rel;
    double E_QED_tot; /* fixed-nucleus electronic O(alpha^3) Bethe-log radiative contact term only */
    double E_cavity_PF;
    double E_total_max;
    double E_IQA_atom1;
    double E_IQA_atom2;
    double re_alpha_w;
    double im_alpha_w;
    double beta_zzz;
    double alpha_prime_xy;
    double delta_g_par_ppm;
    double delta_g_perp_ppm;
    double bF_1_MHz;
    double bF_2_MHz;
    double NQCC_D_kHz;
    double g_rot;
    double n_photon;
    double g_super_norm;
} aim_h2p_lchem_result;

/* Sign convention of this model: a positive F_z (F_x) draws the electron toward +z (+x), toward atom 2.
 * Populations: the zero-flux surface of the first-order density is followed from the bond critical point and
 * both atoms are integrated independently; N_atom1 + N_atom2 - 1 is not forced.
 * NaN marks what the model cannot supply:
 *  - E_DBOC (MASS_DBOC or NUCLEI_3B): not computed; hence E_total_max;
 *  - HD+ with NUCLEI_3B: the finite-mass g/u asymmetry, hence every quantity that depends on the density;
 *  - F_x and F_z both nonzero: the surface is not one of revolution, so no populations;
 *  - F_x nonzero: no bond-critical-point values;
 *  - an F_z so strong (or R so large) that the first-order density has no bond critical point or no surface
 *    reaching the density tail: no BCP, populations or atomic energies;
 *  - E_IQA_atom1/2: whenever a requested term has no basin partition (transverse field, B^2 diamagnetic,
 *    DBOC, mass-velocity, recoil, rotation, cavity). Otherwise they are the one-electron IQA energies plus
 *    each nucleus' contact terms, and their sum is not forced onto E_total_max.
 * The B-field g-shift anisotropy (DIRAC_B), the rotational g factor (ROT_MAG) and the recoil expression
 * (DIRAC_NUC) contain coefficients with no cited derivation; aim_h2p_lchem_diag.empirical_flags marks them. */
typedef struct aim_h2p_lchem_diag {
    double   N_residual;        /* N_atom1 + N_atom2 - 1, as computed */
    double   N_error_estimate;  /* embedded error estimate of the surface-direction quadrature */
    double   E_el_atom1;        /* one-electron IQA energy of the density (NaN if F_x != 0) */
    double   E_el_atom2;
    double   E_el_residual;     /* E_el_atom1 + E_el_atom2 - (E_BO - alpha_par F_z^2 / 2); O(F_z^4) */
    double   E_IQA_residual;    /* E_IQA_atom1 + E_IQA_atom2 - E_total_max */
    double   surface_eta_end;   /* eta of the surface at large xi */
    double   surface_xi_frozen; /* beyond this xi (negligible density) eta is held constant */
    uint32_t unsupported_flags; /* requested rungs with outputs returned as NaN */
    uint32_t empirical_flags;   /* requested rungs whose values contain uncited coefficients */
} aim_h2p_lchem_diag;

AIM_API int32_t aim_h2p_lchem_max_diag(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res,
    aim_h2p_lchem_diag *diag_out /* may be NULL */);

/* diag_flat10: the members of aim_h2p_lchem_diag in order */
AIM_API int32_t aim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *model_params9,
    double *diag_flat10);

AIM_API int32_t aim_h2p_lchem_max(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res);

AIM_API int32_t aim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *model_params9,
    double *result_flat30);

/* =========================================================================
 * Multicomponent Non-Born-Oppenheimer (MC-AIM) Prototype (<Non-BO Quantum Species>)
 * =========================================================================
 * Implements Gamma_MC(r) = sum_s (m_e / m_s) rho_s^(1)(r) >= 0 with explicit species
 * metadata, exchange statistics, mass factors, input RDM normalization, and per-species
 * kinetic/basin results kept strictly distinct from aim_atom_result. Densities are used as
 * supplied. Borrowed electronic wavefunctions retain their orbital occupations in either convention.
 * Note: "gamma_MC" carries AIM_TIER_RED (best-case GREEN) in the First Principles
 * selector registry (aim_selector_find("gamma_MC")), reported on every result.
 */
#define AIM_MC_MAX_SPECIES 16

enum aim_mc_stats {
    AIM_MC_FERMION         = 1,
    AIM_MC_BOSON           = 2,
    AIM_MC_DISTINGUISHABLE = 3
};

enum aim_mc_rdm_norm {
    AIM_MC_NORM_PARTICLE_COUNTING = 1,
    AIM_MC_NORM_UNIT              = 2
};

typedef struct aim_mc_state aim_mc_state;

typedef struct aim_mc_state_info {
    char    coordinate_frame[64];
    int32_t rdm_norm;             /* enum aim_mc_rdm_norm */
    int32_t selector_tier;        /* AIM_TIER_RED from aim_selector_find("gamma_MC") */
    int32_t has_electrons;
    int32_t n_quantum_species;    /* non-electronic quantum species count */
    int32_t total_species;        /* (has_electrons ? 1 : 0) + n_quantum_species */
    double  n_electrons;
    double  tr_gamma_mc;          /* analytic sum_s (m_e / m_s) tr_s */
} aim_mc_state_info;

typedef struct aim_mc_species_info {
    char    symbol[32];
    double  mass_me;              /* M_s / m_e > 0 */
    double  charge;               /* Z_s */
    double  spin;                 /* I_s >= 0 */
    int32_t statistics;           /* enum aim_mc_stats */
    int32_t is_callback;          /* 1 when supplied via aim_density_source callback, 0 for GTO */
    int32_t n_prims;
    int32_t n_orb;
    double  n_particles;
    double  tr_rdm1;              /* GTO overlap trace, or declared callback trace (N_s for counting, 1 for a populated unit-normalized species) */
    int32_t has_ea_2rdm;
    int32_t ea_n_e_orb;
    int32_t ea_n_sp_orb;
    double  tr_ea_2rdm;           /* analytic trace when electron-species pair 2-RDM is attached */
} aim_mc_species_info;

typedef struct aim_mc_species_basin {
    char    symbol[32];
    double  mass_weight;          /* m_e / m_s */
    double  N_s;                  /* raw int_{Omega} rho_s^(1)(r) d^3r (never rescaled) */
    double  Gamma_N_s;            /* (m_e / m_s) * N_s contribution to Gamma_N */
    double  G_s;                  /* int_{Omega} G_s(r) d^3r (NAN if no kinetic callback) */
    double  K_s;                  /* int_{Omega} K_s(r) d^3r (NAN if no kinetic callback) */
    double  L_s;                  /* K_s - G_s = -(1/(4 m_s)) int_{Omega} Delta rho_s^(1) d^3r */
} aim_mc_species_basin;

typedef struct aim_mc_basin_result {
    int32_t attractor_index;
    int32_t atom_index;
    int32_t converged;
    int32_t selector_tier;        /* AIM_TIER_RED */
    double  attractor_xyz[3];
    double  Gamma_N;              /* raw int_{Omega} Gamma_MC(r) d^3r */
    double  volume;               /* int_{Omega, rho>=cutoff} d^3r */
    double  G_mc;                 /* sum_s G_s */
    double  K_mc;                 /* sum_s K_s */
    double  L_mc;                 /* K_mc - G_mc */
    double  component_sum_N_diff; /* (sum_s Gamma_N_s) - Gamma_N; independent cubatures leave a finite tolerance-level residual */
    int32_t n_species;
    aim_mc_species_basin species[AIM_MC_MAX_SPECIES];
} aim_mc_basin_result;

typedef struct aim_mc_report {
    int32_t selector_tier;        /* AIM_TIER_RED */
    int32_t n_basins;
    int32_t n_unconverged_basins;
    int32_t n_species;
    int32_t n_sample_points;
    double  sum_Gamma_N;
    double  ref_Gamma_N;
    double  closure_residual_Gamma_N;
    double  sum_N_species[AIM_MC_MAX_SPECIES];
    double  ref_N_species[AIM_MC_MAX_SPECIES];
    double  sum_L_species[AIM_MC_MAX_SPECIES];
    double  sum_L_mc;
    aim_density_basins_report bk_report;
} aim_mc_report;

AIM_API aim_mc_state *aim_mc_state_create(
    const char *coordinate_frame,
    int32_t rdm_norm,
    int32_t *status_out);

/* Parse a .wfx file / memory buffer containing optional electronic orbitals and
 * <Non-BO Quantum Species> ... </Non-BO Quantum Species>. */
AIM_API aim_mc_state *aim_mc_state_load_file(
    const char *wfx_path,
    int32_t *status_out);

AIM_API aim_mc_state *aim_mc_state_load_buffer(
    const char *buf,
    size_t len,
    int32_t *status_out);

AIM_API void aim_mc_state_destroy(aim_mc_state *mc);

/* Attach an external borrowed electronic aim_wfn* (caller keeps ownership and must outlive mc),
 * or an arbitrary density/kinetic callback source (including 4-component aim_wfx_4c_density). */
AIM_API int32_t aim_mc_state_attach_electrons_wfn(
    aim_mc_state *mc,
    const aim_wfn *wfn_borrowed);

AIM_API int32_t aim_mc_state_attach_electrons_source(
    aim_mc_state *mc,
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    aim_int kinetic_n_scratch,
    double n_electrons);

/* Add a quantum nuclear / exotic species in Cartesian GTO basis with natural-orbital (occ, mo_C)
 * OR full primitive-basis symmetric 1-RDM (gamma_prim [n_prims * n_prims]). One of {mo_occ/mo_C, gamma_prim}
 * must be non-NULL; both are NOT supplied simultaneously. */
AIM_API int32_t aim_mc_state_add_species_gto(
    aim_mc_state *mc,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t statistics,
    double n_particles,
    int32_t n_prims,
    const double *center_xyz,     /* [3 * n_prims] */
    const int32_t *prim_type,     /* [n_prims], Keith 1..84 */
    const double *prim_exp,       /* [n_prims], > 0 */
    int32_t n_orb,                /* 0 when using gamma_prim directly */
    const double *mo_occ,         /* [n_orb], nullable */
    const double *mo_C,           /* [n_orb * n_prims], nullable */
    const double *gamma_prim);    /* [n_prims * n_prims], nullable */

/* Add an arbitrary quantum species backed by a user aim_density_source + optional kinetic callback. */
AIM_API int32_t aim_mc_state_add_species_source(
    aim_mc_state *mc,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t statistics,
    double n_particles,
    const aim_density_source *source,
    aim_kinetic_eval_fn kinetic_eval,
    void *kinetic_user,
    aim_int kinetic_n_scratch);

/* Attach a real mixed electron-species pair tensor in canonical axis order
 * Gamma[i_e, a_s, j_e, b_s], flattened row-major as [i_e, a_s, j_e, b_s].
 * Both species must have explicit, fixed integer particle counts and the state
 * must use PARTICLE_COUNTING normalization. The tensor's orbital axes must be
 * the orthonormal MO order of the attached electronic aim_wfn and the selected
 * GTO species' MO arrays (n_e_orb == wfn orbital count; n_sp_orb == species
 * MO count). Active-space-only axes are not accepted. The setter checks pair
 * Hermiticity, Tr(Gamma) == N_e N_s, and
 * sum_a Gamma[i,a,j,a] == N_s gamma_e[i,j] and
 * sum_i Gamma[i,a,i,b] == N_e gamma_s[a,b]. It returns AIM_ERR_UNSUPPORTED
 * when those basis or normalization conditions cannot be verified.
 * These algebraic checks cannot establish state provenance: callers must bind
 * the pair tensor and both 1-RDMs to the same selected state. The legacy MC
 * record has no explicit state or basis IDs. quantum_species_idx is zero-based
 * among non-electronic quantum species. */
AIM_API int32_t aim_mc_state_set_species_ea_2rdm(
    aim_mc_state *mc,
    int32_t quantum_species_idx,
    int32_t n_e_orb,
    int32_t n_sp_orb,
    const double *gamma_ea);

AIM_API int32_t aim_mc_state_get_info(
    const aim_mc_state *mc,
    aim_mc_state_info *info_out);

AIM_API int32_t aim_mc_state_get_species_info(
    const aim_mc_state *mc,
    int32_t total_species_idx,
    aim_mc_species_info *info_out);

/* Copy an attached mixed pair tensor. With gamma_ea_out == NULL and capacity
 * == 0, query species_info_out (including symbol and dimensions) and
 * *n_values_out. Otherwise capacity must cover the full tensor; short buffers
 * return AIM_ERR_RANGE without copying any tensor elements. The returned data
 * are independent of the MC state. */
AIM_API int32_t aim_mc_state_get_species_ea_2rdm(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    aim_mc_species_info *species_info_out,
    size_t capacity,
    double *gamma_ea_out,
    size_t *n_values_out);

/* Exact molecular Coulomb expectation <q_e q_s / |r_e-r_s|> (Hartree) for
 * the selected electron/species state. Contracts every ordered element of
 * the verified real mixed tensor Gamma[i_e,a_s,j_e,b_s] once, with q_e=-1
 * and the signed species charge q_s; there is no 1/2 factor for a mixed pair.
 * Requires the complete particle-counting tensor accepted by
 * aim_mc_state_set_species_ea_2rdm, the matching real electron and GTO-species
 * orbital bases, and the caller's assurance that both 1-RDMs and the pair
 * tensor describe the same selected state. The legacy record has no explicit
 * state IDs, so AIM can verify basis dimensions, orthonormality, traces and
 * marginals, but cannot prove producer-side state identity. Unsupported or
 * failed contractions leave energy_out unchanged. */
AIM_API int32_t aim_mc_state_eval_species_ea_coulomb(
    const aim_mc_state *mc,
    int32_t quantum_species_idx,
    double *energy_out);

/* Expose Gamma_MC = sum_s (m_e/m_s) rho_s^(1) and total mass-weighted kinetic (G_mc, K_mc)
 * as standard thread-safe AIM callbacks for CP search, BK flow, and multipole approx density. */
AIM_API int32_t aim_mc_state_as_density_source(
    const aim_mc_state *mc,
    aim_density_source *source_out);

AIM_API int32_t aim_mc_state_as_kinetic_source(
    const aim_mc_state *mc,
    aim_kinetic_eval_fn *eval_out,
    aim_int *n_scratch_out);

/* Evaluate total Gamma_MC jet and per-species breakdown at xyz. Out buffers are nullable;
 * when non-NULL, rho_species_out/G_species_out/K_species_out hold info.total_species doubles. */
AIM_API int32_t aim_mc_state_eval_point(
    const aim_mc_state *mc,
    const double xyz[3],
    double *gamma_mc_out,
    double grad_out[3],
    double hess_out[9],
    double *rho_species_out,
    double *G_species_out,
    double *K_species_out);

/* Integrate zero-flux basins defined by grad Gamma_MC . n = 0 using Biegler-Koenig flow
 * and accumulate every species' raw N_s, G_s, K_s, L_s over the shared Gamma_MC partition. */
AIM_API int32_t aim_mc_integrate_basins(
    aim_ctx *ctx,
    const aim_mc_state *mc,
    const aim_cp_search_options *cp_options,
    const aim_basin_flow_options *flow_options,
    int32_t max_basins,
    aim_mc_basin_result *basins_out,
    aim_mc_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_GA_LCHEM_H */

/* include/aim/fci.h */
/*
 * aim/fci.h — Molecular Gaussian and prolate-spheroidal CI solvers.
 *
 * The one-electron ETO solver supports clamped two-center relativistic
 * calculations and the nonrelativistic limit. The two-electron ETO entry
 * uses a nonrelativistic singlet space in an axial electric field.
 *
 * The GTO solver uses Slater determinants for electronic systems and
 * particle-product states for one electron and one or two quantum protons
 * or deuterons. The full no-pair GTO model uses zero-field positive-energy
 * RKB projectors, both spin sectors at each distinguishable nuclear site,
 * and four-component Coulomb and Gaunt integrals. Static electric fields
 * couple to all components. Each quantum nucleus is modeled as a Dirac
 * spin-1/2 particle. The RKB_LL comparator freezes a nuclear spin sector and
 * contracts two-body Coulomb integrals over the large components only.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_FCI_H
#define AIM_FCI_H


#ifdef __cplusplus
extern "C" {
#endif

#define AIM_FCI_MAX_ROOTS 16

enum aim_fci_relativistic_model {
    AIM_FCI_REL_NONE = 0,
    AIM_FCI_REL_DIRAC_COULOMB_GAUNT = 1,
    AIM_FCI_REL_RKB_LL = 2
};

typedef struct aim_fci_config {
    const char *basis_name;        /* "sto-3g", "6-31g**", "cc-pvdz", "aug-cc-pvdz", "epr-ii", "epr-iii" */
    const aim_wfn *template_basis_wfn; /* optional custom AO basis override (NULL uses basis_name) */
    const char *neo_basis_name;    /* "prot-sp", "prot-sp-iso", "prot-pb4-d", "nakai-3-sp" */
    int32_t net_charge;
    int32_t multiplicity;          /* electronic 2|M_S|+1 determinant sector, or 0 for the minimum by parity */
    int32_t n_roots;               /* 1 .. AIM_FCI_MAX_ROOTS */
    double  e_field_au[3];         /* uniform static electric field (Fx, Fy, Fz) */
    double  b_field_au[3];         /* uniform static magnetic induction (Bx, By, Bz) */
    double  gauge_origin_bohr[3];
    double  c_au;                  /* <= 0 uses 137.035999084 when enable_relativistic == 1; >= 1e7 forces NR limit */
    int32_t clamped_bo;            /* 1 = lab-frame charges; 0 = CM-effective dipole charges. NEO basis sites stay lab-pinned */
    int32_t enable_neo_fci;        /* 1 = quantize Z == 1 nuclei in exact tensor-product NEO-FCI */
    int32_t enable_relativistic;   /* enum aim_fci_relativistic_model */
    int32_t finite_nucleus;        /* 1 = leading finite-charge-radius contact correction in finite-c GTO NEO */
} aim_fci_config;

typedef struct aim_fci_result {
    int32_t nao;
    int32_t n_mo;
    int32_t n_alpha;               /* fixed electronic alpha/beta counts; both -1 in spinor CI */
    int32_t n_beta;
    int32_t n_det;
    int32_t n_roots;
    int32_t n_quantum_nuclei;
    double  total_mass_me;
    double  net_charge_au;
    double  energies_ha[AIM_FCI_MAX_ROOTS];
    double  nuclear_repulsion_ha;
    double  electronic_kinetic_ha;
    double  nuclear_kinetic_ha;
    double  nuclear_species_kinetic_ha[2];
    double  rel_energy_shift_ha;   /* finite-c E0 minus matched nonrelativistic E0, hartree */
    double  small_comp_elec;
    double  small_comp_nuc;
    double  nmr_sigma_iso_ppm[2];  /* total shielding, NaN if no current response was evaluated */
    double  nmr_sigma_dia_ppm[2];  /* projected GTO isotropic diamagnetic contribution,
                                    * 10^6 <1/r_eN>/(3 c^2), ppm */
    double  two_rdm_energy_err_ha;
    double  dipole_au[3];
    double  alpha_sos_au[9];
    double  transition_dipole_01_au[3];
    double  cusp_slope_ratio;      /* measured -(1 / 2 rho) d rho / dr|_{r->0.005} / Z_A */
    aim_wfn *root_wfn[AIM_FCI_MAX_ROOTS]; /* electronic charge marginals; RKB_LL supplies ground-state large components */ /* electronic roots; NEO exports the ground-state marginal */
    aim_mc_state *mc_state;        /* ground-state marginal species, available for NR and full DCG NEO-FCI */
    double *transition_rdm_01_ao;  /* owned [nao*nao] spin-summed real <0|a† a|1> in the AO basis */
} aim_fci_result;

typedef struct aim_eto_dm_config {
    double  R_bohr;                /* internuclear separation (when Z_B == 0, auxiliary focus span; default 2.0) */
    double  Z_A;
    double  Z_B;                   /* set 0.0 for isolated one-center atom */
    double  mass_A_me;             /* <= 0 uses proton mass for Z=1 */
    double  mass_B_me;             /* <= 0 uses proton mass for Z=1 */
    double  c_au;                  /* <= 0 uses 137.035999084; >= 1e7 uses c -> inf Pauli limit */
    int32_t finite_nucleus;        /* 0 = point nucleus, 1 = Visscher-Dyall Gaussian erf(sqrt(zeta) r)/r */
    int32_t clamped_bo;            /* 1 = clamped nuclei, 0 = CM-frame effective charges + reduced mass */
    int32_t m_max;                 /* <= 0 -> 1 when transverse fields/B nonzero, else 0 */
    int32_t n_xi;                  /* 0 uses 8 */
    int32_t n_eta;                 /* 0 uses 5 */
    double  zeta_scale;            /* <= 0 scales the exponent with internuclear distance and charges */
    double  e_field_au[3];
    double  b_field_au[3];
    double  gauge_origin_bohr[3];
} aim_eto_dm_config;

typedef struct aim_eto_dm_result {
    double  c_used_au;
    double  R_bohr;
    double  E_total_ha;            /* electronic energy - c^2 + Z_A Z_B / R (Ha) */
    double  E_elec_ha;
    double  E_recoil_ha;
    double  T_beta_ha;             /* 2 c^2 <chi|chi> (or <T> in c -> inf limit) */
    double  T_D_ha;                /* <E_elec - V> */
    double  dipole_au[3];          /* CM/effective total dipole moment */
    double  orbital_mag_au[3];     /* NaN when the orbital/spin separation is unavailable */
    double  small_fraction;        /* <chi|chi> */
    double  z_bcp_bohr;            /* zero-flux axial BCP position (NaN if Z_B == 0 or transverse F) */
    double  rho_bcp;
    double  N_A;                   /* NaN for an unresolved interatomic surface */
    double  N_B;
    double  N_residual;            /* N_A + N_B - 1 */
    double  mu_A[3];
    double  mu_B[3];
    double  T_beta_A;
    double  T_beta_B;
    double  E_aim_A;
    double  E_aim_B;
    double  E_aim_sum;
    double  E_aim_closure_err;
    double  sigma_iso_A_ppm;        /* current response in ppm, model 1/c² at finite c; physical alpha² in the NR limit */
    double  sigma_A_in_A_ppm;
    double  sigma_A_in_B_ppm;
    double  sigma_iso_B_ppm;
    double  sigma_B_in_A_ppm;
    double  sigma_B_in_B_ppm;
    double  sigma_A_shift_err_ppm; /* Current-integral drift after shifting the magnetic gauge (+7,-5,+10) bohr */
    double  sigma_B_shift_err_ppm;
    double  chi_iso_au;
    double  cusp_slope_ratio_A;     /* Spherical density cusp ratio for the point-charge NR problem, else NaN */
    double  bcp_hessian_eig[3];    /* Spatial eigenvalues of the number density at its axial BCP, NaN if unavailable */
} aim_eto_dm_result;

typedef struct aim_eto_vib_result {
    double  R_eq_bohr;
    double  omega_vib_au;
    double  zpe_ha;
    double  E_v0_ha;
    double  alpha_par_bo;
    double  alpha_par_v0;
    double  alpha_perp_bo;
    double  alpha_perp_v0;
    double  sigma_A_bo_ppm;
    double  sigma_A_v0_ppm;
    double  sigma_B_bo_ppm;
    double  sigma_B_v0_ppm;
} aim_eto_vib_result;

typedef struct aim_stark_closure_report {
    double  R_bohr;
    double  field_step_au;
    double  E0_ha;
    double  E_par_plus_ha;
    double  E_par_minus_ha;
    double  E_perp_plus_ha;
    double  E_perp_minus_ha;
    double  mu_z0_au;
    double  alpha_par_ff;
    double  alpha_par_sos;
    double  alpha_perp_ff;
    double  alpha_perp_sos;
    double  dN_A_dFz;
    double  dz_bcp_dFz;
    double  alpha_par_ct;
    double  alpha_par_pol;
    double  alpha_par_aim_sum;
    double  alpha_par_closure_err;
    double  alpha_par_origin_shift_err;
    double  c2_par_exact;
    double  c2_perp_exact;
    double  c2_par_bader_negT;
    double  c2_perp_bader_negT;
    double  c2_par_virial_identity;
    double  c2_par_aim_lchem;
    double  c2_perp_aim_lchem;
    double  E_aim_closure_err;
    double  T_elec_ha;
    double  T_nuc_ha;
    double  cusp_slope_ratio;
} aim_stark_closure_report;

AIM_API void aim_fci_config_default(aim_fci_config *cfg);
AIM_API void aim_eto_dm_config_default(aim_eto_dm_config *cfg);

/* Lab-frame, field-free multicomponent Hartree-Fock with one or two
 * distinguishable quantum hydrogen isotopes and a closed-shell electronic
 * determinant (also supports a single electron). Remaining nuclei are
 * classical point charges. Lengths in bohr, nuclear masses in electron masses. */
typedef struct aim_neo_hf_result {
    double energy_ha;
    double max_density_change;
    int32_t iterations, electron_nao, nuclear_nao;
} aim_neo_hf_result;

/* Nuclear "prot-pb4-d-cart" selects 4s3p2d Cartesian (25 functions).
 * Its current implementation supports electronic s,p shells. */
AIM_API int32_t aim_run_neo_hf(aim_ctx *ctx, int32_t n_atoms, const double *charges,
                               const double *atom_xyz_bohr, int32_t net_charge, int32_t n_quantum,
                               const int32_t *quantum_atoms_0based, const double *quantum_masses_me,
                               const char *electron_basis, const char *proton_basis,
                               aim_neo_hf_result *out);

AIM_API int32_t aim_run_fci(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const aim_fci_config *cfg,
    aim_fci_result *out);

AIM_API void aim_fci_result_free(aim_fci_result *res);

AIM_API int32_t aim_run_eto_dirac_maxwell(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg,
    aim_eto_dm_result *out);

/* Axial m=0 singlet space, field origin at the midpoint. The cusp ratio
 * uses the radial derivative of the spherical mean density divided by -2 Z rho. */
AIM_API int32_t aim_run_eto_2e_fci(
    aim_ctx *ctx,
    double R_bohr,
    double Z_A,
    double Z_B,
    double e_field_z_au,
    int32_t n_xi,
    int32_t n_eta,
    double *E0_ha_out,
    double *cusp_ratio_A_out);

/* Clamped-ion R scan with harmonic zero-point energy, leading cubic bond
 * displacement and quadratic response averaging. */
AIM_API int32_t aim_eval_eto_vibrational_isotope(
    aim_ctx *ctx,
    double mass_A_me,
    double mass_B_me,
    double c_au,
    int32_t finite_nucleus,
    aim_eto_vib_result *out);

typedef enum aim_h2p_series_rung_id {
    AIM_H2P_RUNG_KEITH_BADER_ETO   = 0, /* Clamped nonrelativistic electronic ETO */
    AIM_H2P_RUNG_AIM_ETO           = 1, /* Clamped Dirac electronic ETO */
    AIM_H2P_RUNG_AIM_QUANTUM_NR    = 2, /* Two electronic channels and nonrelativistic nuclear radial DVR */
    AIM_H2P_RUNG_AIM_QUANTUM_REL   = 3  /* Dirac electronic channels with nonrelativistic nuclear radial DVR */
} aim_h2p_series_rung_id;

/* Unavailable scalar observables use NaN. A count or rank of -1 means
 * unavailable; read a signature only when its corresponding rank is valid. */
typedef struct aim_h2p_series_rung {
    int32_t rung_id;
    char    label[48];
    int32_t is_joint_manifold;       /* 0 = clamped nuclei, 1 = body-fixed J=0 radial/electronic density */
    char    expectation_definition[96]; /* explicit statement of what expectation value is reported */
    double  E0_ha;
    double  rel_shift_ha;            /* E0(c) - E0(c -> inf) */
    double  nu01_cm1;                /* v=0 -> v=1 fundamental vibrational frequency (NaN in clamped BO) */
    double  abs_err_vs_exp_ha;       /* |E0_ha - E_exp_ha| */
    double  abs_err_vs_exp_cm1;      /* |E0_ha - E_exp_ha| in cm^-1 */
    double  T_elec_ha;
    double  T_nuc_A_ha;
    double  T_nuc_B_ha;
    double  small_comp_elec;
    double  small_comp_nuc;
    double  exp_z_A_bohr;            /* <z_A> in CM frame */
    double  exp_z_B_bohr;            /* <z_B> in CM frame */
    double  exp_R_bohr;              /* <|R_B - R_A|> (equals R_cl in BO; <R>_Psi in joint) */
    double  exp_inv_R_au;            /* <1/|R_B - R_A|> (Jensen inequality: > 1/<R> in quantum) */
    double  exp_ze_rel_bohr;         /* <z_e - 0.5*(z_A + z_B)> midpoint asymmetry in HD+ */
    double  joint_R_star_bohr;       /* collinear joint-density critical point R* (NaN in BO) */
    double  joint_ze_rel_star_bohr;  /* collinear joint-density critical point z_e_rel* */
    int32_t joint_hess_rank;         /* normal joint Hessian rank (4 at non-degenerate 3-body collinear CP) */
    int32_t joint_hess_sig;          /* normal joint Hessian signature (-2 for (-,-,-,+)) */
    double  joint_N_A;               /* joint-manifold regional expectation <chi_{Omega_A^joint} N_e> */
    double  joint_N_B;               /* joint-manifold regional expectation <chi_{Omega_B^joint} N_e> */
    double  joint_delta_N_BA;        /* joint_N_B - joint_N_A */
    double  comp_line_N_A;           /* conditional electronic basin N_A along classical comparator line R_cl */
    double  comp_line_N_B;           /* conditional electronic basin N_B along classical comparator line R_cl */
    double  comp_line_delta_N_BA;    /* comp_line_N_B - comp_line_N_A */
    double  comp_line_z_bcp_bohr;    /* axial zero-flux BCP on classical comparator line */
    double  N_A;                     /* 3D electronic number-density basin population around H */
    double  N_B;                     /* 3D electronic number-density basin population around H or D */
    double  delta_N_BA;              /* N_B - N_A */
    double  z_bcp_bohr;              /* axial 3D space zero-flux BCP coordinate */
    double  mu_z_cm_au;              /* permanent dipole in the body-fixed center-of-mass frame */
    double  cusp_slope_ratio_A;      /* local radial slope on the clamped or conditional electronic slice */
    double  alpha_par_au;            /* DVR includes complementary clamped polarizability at three knots */
    double  alpha_perp_au;           /* DVR average of transverse ground-channel clamped response */
    double  stark_c2_exact_par;      /* d^2 E / (2 dF_z^2) = -0.5 alpha_par < 0 */
    double  stark_c2_model_par;      /* independently integrated regional energy curvature when available */
    double  stark_c2_exact_perp;     /* -alpha_perp/2; DVR uses the radial average above */
    double  stark_c2_model_perp;
    double  origin_shift_10bohr_err; /* |alpha_par(shifted +10 bohr) - alpha_par(0)| */
    double  lchem_energy_closure_err; /* maximum axial |E_A+E_B-E| over zero and ±F, Ha */
    double  nmr_sigma_A_ppm;         /* total shielding at site A, NaN on the DVR rungs */
    double  nmr_sigma_B_ppm;         /* total shielding at site B, NaN on the DVR rungs */
    int32_t space_cp_nbrc[4];        /* 3D spatial critical point counts {n, b, r, c} */
    int32_t spacetime_stationary_rank4; /* 4D spacetime rank on stationary eigenstate worldline (= 3) */
    int32_t spacetime_event_rank4;   /* 4D spacetime rank at driven/coherent event (= 4) */
    int32_t spacetime_event_sig4;    /* 4D spacetime signature at event (= -2: (-,-,-,+)) */
    double  spacetime_event_txyz[4]; /* (t, x, y, z) coordinates of 4D spacetime event */
    double  kinetic_c2_par;          /* axial field curvature coefficient of T_beta */
    /* Coherent number density of normalized |0> + 0.1 exp(-i gap t)|1>;
     * g/u electronic states for clamped nuclei, v=0,1 for radial DVR.
     * Coordinates (t in atomic units, xyz in bohr) are body-fixed and
     * relative to the nuclear midpoint; the nuclear radius is traced out.
     * Counts describe isolated axial CPs with rho > 1e-8 a0^-3. */
    double  spacetime_gap_ha;
    double  nmr_sigma_clamped_A_ppm; /* clamped electronic shielding, averaged over R on DVR rungs */
    double  nmr_sigma_clamped_B_ppm;
    double  nmr_sigma_dia_A_ppm;     /* atom-centered leading Pauli diamagnetic term, joint <1/r_eA> */
    double  nmr_sigma_dia_B_ppm;
    double  matrix_energy_closure_err_ha; /* max field-free and ±F projected Rayleigh residual (Ha), DVR */
    double  regional_c2_par[2];      /* F_z^2 coefficients of the separate regional energies, in atomic units */
} aim_h2p_series_rung;

typedef struct aim_h2p_series_report {
    int32_t is_hd_plus;              /* 0 = H2+, 1 = HD+ */
    double  R_bohr;
    double  classical_R_bohr;        /* registered classical comparator line separation */
    double  classical_nuclei_z_bohr[2]; /* {-0.5*R_cl, +0.5*R_cl} comparator nuclei positions */
    double  E_exp_ha;                /* threshold-derived energy: -D0 - ionization energy of the neutral fragment */
    double  D0_exp_cm1;              /* published spectroscopic dissociation energy D0 (cm^-1) */
    double  R_exp_bohr;              /* variational three-body reference <R> at v=N=0 (bohr) */
    double  nu01_exp_cm1;            /* published experimental v=0 -> v=1 fundamental (cm^-1) */
    double  gto_neo_fci_nr_E0_ha;    /* lab-pinned GTO NR NEO-FCI benchmark (for openLOWDIN/ChronusQ parity) */
    double  gto_neo_fci_4c_E0_ha;    /* field-free Dirac-Coulomb-Gaunt; distinguishable quantum nuclear sites */
    double  field_step_au;
    aim_h2p_series_rung rungs[4];
    /* Independent spin-averaged three-body Pauli benchmark, through order
     * alpha^2 with finite masses. Its variational scalar J=0 ground state
     * and J=1 magnetic response use the same radial and prolate basis sizes. */
    double  sigma_pauli_ppm[2];        /* isotropic nuclear shieldings, H and H/D */
    double  sigma_pauli_electron_ppm;  /* 10^6 (1 - |g_bound|/2) at this order */
    double  sigma_pauli_ground_energy_ha;
    int32_t sigma_pauli_modes_radial;  /* sine modes in the internuclear separation */
    int32_t sigma_pauli_nxi;           /* electronic prolate radial functions */
    int32_t sigma_pauli_neta;          /* electronic prolate angular functions */
} aim_h2p_series_report;

/* Diatomic aligned along z. A zero step selects 0.002 a.u. Nonzero steps
 * must exceed 1e-6. Regional properties unavailable for a model are NaN. */
AIM_API int32_t aim_eval_stark_closure(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *nuclear_masses_me,
    const double *atom_xyz_bohr,
    const char *basis_name,
    double field_step_au,
    int32_t clamped_bo,
    int32_t enable_neo_fci,
    aim_stark_closure_report *out);

/* Zero R and field step request the defaults 2 bohr and 0.002 a.u.
 * A positive comparator radius must lie inside the radial DVR knot interval.
 * A nonzero finite-difference step must exceed 1e-6 a.u. */
AIM_API int32_t aim_eval_h2p_hd_series(
    aim_ctx *ctx,
    int32_t is_hd_plus,
    double R_bohr,
    const char *e_basis_name,
    const char *neo_basis_name,
    double field_step_au,
    aim_h2p_series_report *out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_FCI_H */

/* include/aim/rdm.h */
/*
 * aim/rdm.h — Species-labelled dense reduced-density-matrix archive
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_RDM_H
#define AIM_RDM_H


#ifdef __cplusplus
extern "C" {
#endif

#define AIM_RDM_INDEX_CANONICAL_V1 "aim.rdm.normal_ordered.v1"
#define AIM_RDM_METRIC_ORTHONORMAL_DELTA "orthonormal_delta"

typedef struct aim_rdm_archive aim_rdm_archive;

/* Input records and borrowed info views use const pointers. The copy functions
 * return independently allocated structs with deep-copied data; release those
 * structs only with the matching *_copy_destroy function. */
typedef struct aim_rdm_state {
    int64_t state_id;                 /* stable, file-local zero-based identifier */
    const char *producer;             /* optional */
    const char *method;               /* optional */
    int32_t has_native_root;          /* 0 or 1 */
    int64_t native_root;              /* valid when has_native_root is 1 */
    int32_t root_index_base;          /* 0 or 1 */
    int32_t root_resolved;            /* 0 or 1; a present root must be >= its index base */
    int32_t has_ensemble_id;          /* 0 or 1; groups ensemble components */
    int64_t ensemble_id;
    const char *ensemble_label;       /* optional source text, distinct from stable ensemble_id */
    int32_t has_ensemble_member;      /* 0 or 1; distinguishes unknown membership from a false value */
    int32_t ensemble_member;          /* 0 or 1; true means the state belongs to the ensemble */
    const char *symmetry;             /* optional */
    const char *spin_sector;          /* optional */
    int32_t has_multiplicity;         /* 0 or 1 */
    int32_t multiplicity;             /* valid when has_multiplicity is 1 */
    int32_t has_spin_projection;      /* 0 or 1 */
    double spin_projection;           /* finite when present */
    const char *label;                /* optional */
    int32_t has_energy;               /* 0 or 1 */
    double energy;                    /* finite when present, hartree */
    int32_t has_ensemble_weight;      /* 0 or 1 */
    double ensemble_weight;           /* finite and nonnegative when present */
    int32_t solved;                   /* 0 or 1 */
    int32_t converged;                /* 0 or 1; implies solved */
    int32_t selected;                 /* 0 or 1; only explicitly selected states are marked */
    const char *data_status;          /* optional unresolved/status reason */
} aim_rdm_state;

/* A link references an RDM tensor or the primary WFX orbital payload; it never
 * owns or copies tensor values. WFX ordinals are one-based and rank-local.
 * record_id == -1 is reserved for metadata-only/legacy links and selected
 * primary-orbital payloads. RDM_BLOCK links must resolve to an archive tensor. */
typedef struct aim_rdm_wfx_link {
    int64_t state_id;
    int64_t record_id;                /* -1 only for metadata-only or primary payload */
    uint64_t rank;
    int32_t wfx_ordinal;              /* one-based ordinal within this rank/storage block */
    const char *density_kind;         /* required token; PRIMARY_ORBITALS for primary payload */
    const char *storage;              /* RDM_BLOCK, PRIMARY_ORBITALS, or METADATA_ONLY */
} aim_rdm_wfx_link;

/* Orbital maps compose a child function basis from a named parent basis. A
 * shared map uses state_id == -1 (values below -1 are invalid); a state-specific map names its owning state.
 * Coefficients are row-major [n_parent_functions,n_functions]. When present,
 * active_to_parent has n_functions entries and maps each child column to its
 * column in the full parent orbital ordering. */
typedef struct aim_rdm_basis_map {
    const char *basis_id;             /* unique stable ID referenced by RDM basis_by_axis */
    const char *parent_basis_id;      /* stable parent map ID or canonical /basis ID */
    int64_t state_id;                 /* -1 shared; otherwise a file-local state ID */
    uint64_t n_parent_functions;
    uint64_t n_functions;
    const double *coefficients_real;  /* n_parent_functions * n_functions */
    const double *coefficients_imag;  /* optional, same shape */
    const uint64_t *active_to_parent; /* optional, n_functions entries */
} aim_rdm_basis_map;

/* A canonical basis is an explicit graph root, with an opaque stable ID and
 * function count. State ID -1 is the reserved shared-map sentinel. */
typedef struct aim_rdm_basis_root {
    const char *basis_id;
    uint64_t n_functions;
} aim_rdm_basis_root;

#define AIM_RDM_COVERAGE_AVAILABLE "AVAILABLE"
#define AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY "ACTIVE_SPACE_ONLY"
#define AIM_RDM_COVERAGE_APPROXIMATE "APPROXIMATE"
#define AIM_RDM_COVERAGE_UNAVAILABLE "UNAVAILABLE"
#define AIM_RDM_COVERAGE_NOT_EXPORTED "NOT_EXPORTED"
#define AIM_RDM_COVERAGE_NOT_APPLICABLE "NOT_APPLICABLE"

/* Explicit availability for one state's ordered species sector, rank, and
 * density kind. A present tensor record is required for the first three
 * statuses; absence of a tensor alone never supplies a coverage conclusion. */
typedef struct aim_rdm_coverage {
    int64_t state_id;
    uint64_t rank;
    size_t species_count;             /* must equal rank */
    const char *const *species_by_leg;/* ordered particle legs, species_count entries */
    const char *density_kind;
    const char *status;               /* one AIM_RDM_COVERAGE_* token */
    const char *reason;               /* optional */
} aim_rdm_coverage;

/* Dense row-major tensor with 2*rank axes. Canonical axis order is the
 * normal-ordered creation axes followed by annihilation axes in particle-leg
 * order: (p_1,...,p_k,q_1,...,q_k). Axis i is contracted with axis rank+i.
 * Per-axis tags and dimensions use that same order.
 *
 * source_axis_permutation, when supplied, maps each canonical axis to its
 * source axis. For legacy chemist P2[p,q,r,s], the canonical data order is
 * [p,r,q,s], so this map is [0,2,1,3]. */
typedef struct aim_rdm_record {
    int64_t record_id;                /* stable, file-local identifier */
    int64_t bra_state_id;
    int64_t ket_state_id;
    uint64_t rank;                    /* k; zero denotes a scalar record */
    size_t n_axes;                    /* must equal checked 2*rank */
    const char *const *species_by_axis;        /* n_axes entries, nonempty */
    const char *const *basis_by_axis;          /* n_axes entries, nonempty */
    const char *const *spin_component_by_axis; /* n_axes entries; NULL entry means unspecified */
    const uint64_t *dimensions;       /* n_axes positive extents */
    size_t value_count;               /* must equal checked product(dimensions), or 1 for rank zero */
    const double *real_values;        /* value_count finite entries */
    const double *imag_values;        /* optional; NULL means identically real */
    const char *density_kind;         /* required, nonempty token */
    const char *normalization;         /* required, nonempty token */
    const char *basis_scope;           /* required, nonempty token */
    const char *representation;        /* required, nonempty token */
    const char *index_convention;      /* required; AIM_RDM_INDEX_CANONICAL_V1 */
    const char *source_index_convention; /* optional source-order token */
    const uint64_t *source_axis_permutation; /* optional n_axes permutation */
    const char *metric_convention;     /* required, nonempty token */
    const char *label;                 /* optional */
    int32_t has_trace;                /* 0 or 1; declared complex trace */
    double trace_real;
    double trace_imag;
    int32_t has_expected_trace;       /* 0 or 1 */
    double expected_trace_real;
    double expected_trace_imag;
    double trace_tolerance;           /* finite, nonnegative relative tolerance */
    int32_t trace_verified;           /* 0 or 1; required for externally verified traces */
} aim_rdm_record;

AIM_API int32_t aim_rdm_archive_create(aim_rdm_archive **out);
AIM_API void aim_rdm_archive_destroy(aim_rdm_archive *archive);
AIM_API int32_t aim_rdm_archive_add_state(aim_rdm_archive *archive, const aim_rdm_state *state);
AIM_API int32_t aim_rdm_archive_add_record(aim_rdm_archive *archive, const aim_rdm_record *record);
AIM_API int32_t aim_rdm_archive_add_wfx_link(aim_rdm_archive *archive, const aim_rdm_wfx_link *link);
AIM_API int32_t aim_rdm_archive_select_state(aim_rdm_archive *archive, int64_t state_id);
AIM_API int32_t aim_rdm_archive_add_basis_root(aim_rdm_archive *archive, const aim_rdm_basis_root *root);
AIM_API int32_t aim_rdm_archive_add_basis_map(aim_rdm_archive *archive, const aim_rdm_basis_map *map);
AIM_API int32_t aim_rdm_archive_set_wfx_orbital_basis_id(aim_rdm_archive *archive, const char *basis_id);
AIM_API int32_t aim_rdm_archive_get_wfx_orbital_basis_id(const aim_rdm_archive *archive,
                                                         const char **basis_id_out);
AIM_API int32_t aim_rdm_archive_add_coverage(aim_rdm_archive *archive, const aim_rdm_coverage *coverage);
AIM_API int32_t aim_rdm_archive_clone(const aim_rdm_archive *archive, aim_rdm_archive **out);
AIM_API size_t aim_rdm_archive_state_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_record_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_wfx_link_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_basis_root_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_basis_map_count(const aim_rdm_archive *archive);
AIM_API size_t aim_rdm_archive_coverage_count(const aim_rdm_archive *archive);
/* Info views borrow strings, arrays, and tensor data until archive destruction. */
AIM_API int32_t aim_rdm_archive_state_info(const aim_rdm_archive *archive, size_t index, aim_rdm_state *out);
AIM_API int32_t aim_rdm_archive_record_info(const aim_rdm_archive *archive, size_t index, aim_rdm_record *out);
AIM_API int32_t aim_rdm_archive_wfx_link_info(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link *out);
AIM_API int32_t aim_rdm_archive_basis_root_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_root *out);
AIM_API int32_t aim_rdm_archive_basis_map_info(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map *out);
AIM_API int32_t aim_rdm_archive_coverage_info(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage *out);
/* Copy accessors allocate a struct and deep-copy all owned content. */
AIM_API int32_t aim_rdm_archive_state_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_state **out);
AIM_API int32_t aim_rdm_archive_record_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_record **out);
AIM_API int32_t aim_rdm_archive_wfx_link_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_wfx_link **out);
AIM_API int32_t aim_rdm_archive_basis_map_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_basis_map **out);
AIM_API int32_t aim_rdm_archive_coverage_copy(const aim_rdm_archive *archive, size_t index, aim_rdm_coverage **out);
AIM_API void aim_rdm_state_copy_destroy(aim_rdm_state *copy);
AIM_API void aim_rdm_record_copy_destroy(aim_rdm_record *copy);
AIM_API void aim_rdm_wfx_link_copy_destroy(aim_rdm_wfx_link *copy);
AIM_API void aim_rdm_basis_map_copy_destroy(aim_rdm_basis_map *copy);
AIM_API void aim_rdm_coverage_copy_destroy(aim_rdm_coverage *copy);

/* Return an independent deep copy of the complete state/RDM archive attached to wfn. */
AIM_API int32_t aim_wfn_rdm_archive_copy(const aim_wfn *wfn, aim_rdm_archive **out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_RDM_H */


#ifdef AIM_ENABLE_LEGACY_LITERATURE
/* include/aim/legacy.h */
/*
 * aim/legacy.h — Quarantined Legacy Literature Comparison Wall & Generous Reconciliations
 *
 * Isolates historical regional-virial energy estimates, Oviedo pairwise IQA splits,
 * and Keith-Bader origin-dependent response/dipole decompositions strictly behind
 * AIM_ENABLE_LEGACY_LITERATURE and explicit caller opt-in.
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_LEGACY_H
#define AIM_LEGACY_H


#ifdef AIM_ENABLE_LEGACY_LITERATURE

#ifdef __cplusplus
extern "C" {
#endif

enum aim_legacy_wall_bits {
    AIM_LEGACY_WALL_BADER_VIRIAL   = 1,
    AIM_LEGACY_WALL_OVIEDO_IQA     = 2,
    AIM_LEGACY_WALL_KEITH_RESPONSE = 4,
    AIM_LEGACY_WALL_ALL            = 7
};

/* Reconciliation with Bader (1990) equilibrium regional-virial definition (-G vs G + V_IQA). */
typedef struct aim_legacy_bader_reconcile {
    int32_t atom_index;
    double  E_virial_assumed;           /* -G(Omega_A): exact only at stationary equilibrium with L=0 */
    double  E_iqa_canonical;            /* G(Omega_A) + V_IQA(Omega_A): exact at all geometries */
    double  virial_defect;              /* 2*G(Omega_A) + V_IQA(Omega_A) */
    double  boundary_lagrangian_defect; /* raw K(Omega_A) - G(Omega_A) */
    double  reconciliation_residual;    /* |(E_iqa - E_virial_assumed) - virial_defect| */
} aim_legacy_bader_reconcile;

/* Reconciliation with Oviedo Group (Blanco, Martin Pendas, Francisco 2005) pairwise IQA partition. */
typedef struct aim_legacy_oviedo_reconcile {
    int32_t atom_index;
    double  E_self_oviedo;              /* G(A) + V_ne_AA + V_ee_AA */
    double  V_inter_oviedo_halfsum;     /* 0.5 * sum_{B != A} V_inter(A, B) */
    double  E_eff_oviedo;               /* E_self_oviedo + V_inter_oviedo_halfsum */
    double  E_iqa_canonical;            /* canonical local punctured-Maxwell E_IQA(Omega_A) */
    double  dV_maxwell_surface;         /* local difference E_eff_oviedo - E_iqa_canonical = dV_surf */
} aim_legacy_oviedo_reconcile;

/* Reconciliation with Keith-Bader (IGAIM / CSGT / AIMPAC) CT + polarization dipole partition. */
typedef struct aim_legacy_keith_reconcile {
    int32_t atom_index;
    double  nuclear_charge;
    double  N;
    double  q;
    double  mu_pol_aim[3];              /* canonical atomic polarization moment */
    double  mu_ct_legacy[3];            /* q_A * (R_A - R_origin): origin-dependent when Q_tot != 0 */
    double  mu_bond_flux_aim[3];        /* origin-invariant Kirchhoff bond-charge flux contribution */
} aim_legacy_keith_reconcile;

AIM_API int32_t aim_legacy_reconcile_bader(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    aim_legacy_bader_reconcile *out);

AIM_API int32_t aim_legacy_reconcile_oviedo(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *e_intra,              /* [n_atoms] */
    const double *e_inter_matrix,       /* [n_atoms * n_atoms] */
    aim_legacy_oviedo_reconcile *out);

AIM_API int32_t aim_legacy_reconcile_keith(
    int32_t legacy_opt_in,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const double *origin_xyz3,          /* nullable; defaults to {0, 0, 0} */
    int32_t n_bonds,                    /* 0 falls back to nearest-neighbor chain/complete graph */
    const int32_t *bond_pairs2,         /* nullable [2 * n_bonds] */
    aim_legacy_keith_reconcile *out);

typedef struct aim_legacy_keith_bader_mc_reconcile {
    int32_t rung_id;
    double  E0_ha;
    double  c2_par_bader_negT;          /* coefficient of F^2 in the clamped -T expectation */
    double  c2_par_lchem_exact;         /* coefficient of F^2 in the same clamped NR total energy */
    double  virial_stark_defect;        /* c2_par_bader_negT - c2_par_lchem_exact */
    double  raw_cation_shift_10bohr;    /* absolute change in raw ionic dipole (e bohr), |10 sum q| */
    double  joint_N_A;                  /* joint-manifold regional expectation */
    double  comp_line_N_A;              /* conditional electron population on classical comparator line */
} aim_legacy_keith_bader_mc_reconcile;

AIM_API int32_t aim_legacy_reconcile_keith_bader_mc(
    int32_t legacy_opt_in,
    const aim_h2p_series_report *series,
    aim_legacy_keith_bader_mc_reconcile *out);

/* Persist quarantined legacy comparison strictly under /aim/legacy_literature/... */
AIM_API int32_t aim_legacy_write_h5(
    int32_t legacy_opt_in,
    const char *h5_path,
    int32_t n_atoms,
    const aim_legacy_bader_reconcile *bader_opt,
    const aim_legacy_oviedo_reconcile *oviedo_opt,
    const aim_legacy_keith_reconcile *keith_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_ENABLE_LEGACY_LITERATURE */

#endif /* AIM_LEGACY_H */

#endif

#endif /* AIM_H */
