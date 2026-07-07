/* SPDX-License-Identifier: MIT */
/** @file bdg_certify.c
 *  @brief Implementation of the BdG Majorana-zero-mode certification checks.
 *  @see bdg_certify.h
 */
#include "irrep/bdg_certify.h"

#include <limits.h>
#include <math.h>
#include <stdlib.h>

#include "irrep/rdm.h" /* irrep_hermitian_eigendecomp — in-tree cyclic-Jacobi */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- mode-character diagnostics (post-processing of an eigenvector) ---- */

static double site_weight(int nc, const double _Complex *evec, int s) {
    double w = 0.0;
    for (int a = 0; a < nc; ++a) {
        double _Complex z = evec[nc * s + a];
        w += creal(z) * creal(z) + cimag(z) * cimag(z);
    }
    return w;
}

double irrep_bdg_electron_fraction(int nc, const double _Complex *evec, int L) {
    if (!evec || L < 1 || nc < 2 || (nc & 1)) return -1.0;
    double e = 0.0, h = 0.0;
    for (int s = 0; s < L * L; ++s) {
        for (int a = 0; a < nc / 2; ++a) { /* particle */
            double _Complex z = evec[nc * s + a];
            e += creal(z) * creal(z) + cimag(z) * cimag(z);
        }
        for (int a = nc / 2; a < nc; ++a) { /* hole */
            double _Complex z = evec[nc * s + a];
            h += creal(z) * creal(z) + cimag(z) * cimag(z);
        }
    }
    double tot = e + h;
    return tot > 0.0 ? e / tot : -1.0;
}

double irrep_bdg_core_weight(int nc, const double _Complex *evec, int L,
                             double cx, double cy, double R) {
    if (!evec || L < 1 || nc < 2) return -1.0;
    double core = 0.0, tot = 0.0;
    for (int ix = 0; ix < L; ++ix)
        for (int iy = 0; iy < L; ++iy) {
            double w = site_weight(nc, evec, ix * L + iy);
            tot += w;
            if (hypot(ix - cx, iy - cy) <= R) core += w;
        }
    return tot > 0.0 ? core / tot : -1.0;
}

double irrep_bdg_participation(int nc, const double _Complex *evec, int L) {
    if (!evec || L < 1 || nc < 2) return -1.0;
    int N = L * L;
    double s1 = 0.0, s2 = 0.0;
    for (int s = 0; s < N; ++s) {
        double w = site_weight(nc, evec, s);
        s1 += w;
        s2 += w * w;
    }
    return s2 > 0.0 ? (s1 * s1) / ((double)N * s2) : -1.0;
}

double irrep_bdg_local_chern_marker(int nc, int L, double _Complex *H,
                                    double rlo, double rhi) {
    if (!H || L < 2 || nc < 2) return NAN;
    int dim = nc * L * L;
    double *ev = malloc((size_t)dim * sizeof(double));
    double _Complex *V = malloc((size_t)dim * dim * sizeof(double _Complex));
    if (!ev || !V) { free(ev); free(V); return NAN; }
    if (irrep_hermitian_eigendecomp(dim, H, ev, V) != IRREP_OK) {
        free(ev); free(V); return NAN;
    }
    /* projector onto occupied (E<0) states: P[i][j] = Σ_{E_n<0} V[i,n] conj(V[j,n]).
       eigvecs row-major, column k for ev[k]: V[i*dim + k]. */
    double _Complex *P = calloc((size_t)dim * dim, sizeof(double _Complex));
    if (!P) { free(ev); free(V); return NAN; }
    for (int n = 0; n < dim; ++n) {
        if (ev[n] >= 0.0) continue;
        for (int i = 0; i < dim; ++i) {
            double _Complex vin = V[(size_t)i * dim + n];
            for (int j = 0; j < dim; ++j)
                P[(size_t)i * dim + j] += vin * conj(V[(size_t)j * dim + n]);
        }
    }
    free(V);
    /* position operators (site coordinates, repeated over Nambu components) */
    double *X = malloc((size_t)dim * sizeof(double));
    double *Y = malloc((size_t)dim * sizeof(double));
    for (int s = 0; s < L * L; ++s) {
        int ix = s / L, iy = s % L;
        for (int a = 0; a < nc; ++a) { X[nc * s + a] = ix; Y[nc * s + a] = iy; }
    }
    /* B[j][l] = X[j] Y[l] (δ_jl − P[j][l]); BP = B·P; c(r) = -4π Im Σ_j P[r][j] BP[j][r]. */
    double _Complex *B = malloc((size_t)dim * dim * sizeof(double _Complex));
    for (int j = 0; j < dim; ++j)
        for (int l = 0; l < dim; ++l)
            B[(size_t)j * dim + l] = X[j] * Y[l] *
                ((j == l ? 1.0 : 0.0) - P[(size_t)j * dim + l]);
    double _Complex *BP = calloc((size_t)dim * dim, sizeof(double _Complex));
    for (int i = 0; i < dim; ++i)
        for (int k = 0; k < dim; ++k) {
            double _Complex bik = B[(size_t)i * dim + k];
            for (int j = 0; j < dim; ++j)
                BP[(size_t)i * dim + j] += bik * P[(size_t)k * dim + j];
        }
    double cx = (L - 1) / 2.0, cy = (L - 1) / 2.0, sum = 0.0;
    int cnt = 0;
    for (int s = 0; s < L * L; ++s) {
        int ix = s / L, iy = s % L;
        double r = hypot(ix - cx, iy - cy);
        if (r < rlo || r >= rhi) continue;
        double _Complex md = 0.0;
        for (int a = 0; a < nc; ++a) {
            int rr = nc * s + a;
            for (int j = 0; j < dim; ++j)
                md += P[(size_t)rr * dim + j] * BP[(size_t)j * dim + rr];
        }
        sum += -4.0 * M_PI * cimag(md);
        cnt++;
    }
    free(ev); free(P); free(X); free(Y); free(B); free(BP);
    return cnt ? sum / cnt : NAN;
}

/* ---- bulk topological invariant (2D BdG Chern via FHS) ---- */

/* Uniform 4x4 BdG Bloch Hamiltonian, standard Nambu basis (c_up,c_dn,c_up^dag,
   c_dn^dag), row-major. hole block = -conj(h(-k)) built programmatically. */
static void bloch(double kx, double ky, double t, double mu, double Vz,
                  double alpha, double D, double _Complex *H) {
    for (int i = 0; i < 16; ++i) H[i] = 0.0;
    double xik = -2.0 * t * (cos(kx) + cos(ky)) - mu;
    double xim = -2.0 * t * (cos(-kx) + cos(-ky)) - mu; /* = xik; explicit for clarity */
    double _Complex hk01 = alpha * (sin(kx) * (-I) - sin(ky));  /* Rashba, particle */
    double _Complex hk10 = alpha * (sin(kx) * (I) - sin(ky));
    double _Complex hm01 = alpha * (sin(-kx) * (-I) - sin(-ky)); /* h(-k) for hole */
    double _Complex hm10 = alpha * (sin(-kx) * (I) - sin(-ky));
#define A(r, c) H[(r) * 4 + (c)]
    /* particle block h(k) = xi s0 + Vz s_z + Rashba */
    A(0, 0) = xik + Vz; A(1, 1) = xik - Vz; A(0, 1) = hk01; A(1, 0) = hk10;
    /* hole block -conj(h(-k)) */
    A(2, 2) = -(xim + Vz); A(3, 3) = -(xim - Vz);
    A(2, 3) = -conj(hm01); A(3, 2) = -conj(hm10);
    /* s-wave singlet pairing Delta*i s_y: (0,3)=D,(1,2)=-D + h.c. */
    A(0, 3) += D; A(3, 0) += D; A(1, 2) += -D; A(2, 1) += -D;
#undef A
}

/* 2 occupied (lowest / most-negative) eigenvectors at k -> occ (4x2, comp-major:
   occ[b*4+i] = component i of occupied band b). eigendecomp sorts DESCENDING, so
   the occupied bands are the last two columns. */
static int occupied(double kx, double ky, double t, double mu, double Vz,
                    double alpha, double D, double _Complex *occ) {
    double _Complex H[16], V[16];
    double w[4];
    bloch(kx, ky, t, mu, Vz, alpha, D, H);
    if (irrep_hermitian_eigendecomp(4, H, w, V) != IRREP_OK) return -1;
    /* column k eigenvector, component i, row-major V: V[i*4 + k]. occupied = cols 2,3 */
    for (int b = 0; b < 2; ++b)
        for (int i = 0; i < 4; ++i) occ[b * 4 + i] = V[i * 4 + (2 + b)];
    return 0;
}

/* det of the 2x2 overlap <occ_a | occ_b> (inner product over 4 components). */
static double _Complex overlap_det(const double _Complex *A, const double _Complex *B) {
    double _Complex m[4];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            double _Complex s = 0.0;
            for (int c = 0; c < 4; ++c) s += conj(A[i * 4 + c]) * B[j * 4 + c];
            m[i * 2 + j] = s;
        }
    return m[0] * m[3] - m[1] * m[2];
}

int irrep_bdg_bulk_chern(double t, double mu, double Vz, double Delta,
                         double alpha, int Nk) {
    if (Nk < 4) return INT_MIN;
    double _Complex *occ = malloc((size_t)Nk * Nk * 8 * sizeof(double _Complex));
    if (!occ) return INT_MIN;
    for (int i = 0; i < Nk; ++i)
        for (int j = 0; j < Nk; ++j) {
            double kx = 2.0 * M_PI * i / Nk, ky = 2.0 * M_PI * j / Nk;
            if (occupied(kx, ky, t, mu, Vz, alpha, Delta,
                         &occ[((size_t)i * Nk + j) * 8]) != 0) {
                free(occ);
                return INT_MIN;
            }
        }
    double F = 0.0;
    for (int i = 0; i < Nk; ++i)
        for (int j = 0; j < Nk; ++j) {
            int ix = (i + 1) % Nk, jy = (j + 1) % Nk;
            const double _Complex *o = &occ[((size_t)i * Nk + j) * 8];
            const double _Complex *ox = &occ[((size_t)ix * Nk + j) * 8];
            const double _Complex *oy = &occ[((size_t)i * Nk + jy) * 8];
            const double _Complex *oxy = &occ[((size_t)ix * Nk + jy) * 8];
            double _Complex Ux = overlap_det(o, ox), Uy2 = overlap_det(ox, oxy);
            double _Complex Ux2 = overlap_det(oy, oxy), Uy = overlap_det(o, oy);
            Ux /= cabs(Ux); Uy2 /= cabs(Uy2); Ux2 /= cabs(Ux2); Uy /= cabs(Uy);
            F += cimag(clog(Ux * Uy2 / Ux2 / Uy));
        }
    free(occ);
    return (int)llround(F / (2.0 * M_PI));
}
