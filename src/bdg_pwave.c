/* SPDX-License-Identifier: MIT */
/** @file bdg_pwave.c
 *  @brief Chiral p+ip lattice superconductor with an optional vortex.
 *  @see bdg_pwave.h
 */
#include "irrep/bdg_pwave.h"

#include <math.h>
#include <stddef.h>
#include <string.h>

int irrep_bdg_pwave_dim(int L) { return (L > 0) ? 2 * L * L : -1; }

irrep_status_t
irrep_bdg_pwave_build(int L, double t, double mu, double Delta,
                      int vortex_winding, double vortex_xi,
                      double _Complex *H_out) {
    if (L < 2 || H_out == NULL) return IRREP_ERR_INVALID_ARG;
    if (vortex_winding != 0 && vortex_xi <= 0.0) return IRREP_ERR_INVALID_ARG;
    int N = L * L, dim = 2 * N;
    memset(H_out, 0, (size_t)dim * dim * sizeof(double _Complex));
    double cx = (L - 1) / 2.0, cy = (L - 1) / 2.0;
#define H(r, c) H_out[(size_t)(r) * dim + (c)]
    for (int ix = 0; ix < L; ++ix)
        for (int iy = 0; iy < L; ++iy) {
            int s = ix * L + iy;
            /* on-site chemical potential: -mu on particle, +mu on hole */
            H(2 * s + 0, 2 * s + 0) += -mu;
            H(2 * s + 1, 2 * s + 1) += mu;
            /* +x and +y bonds */
            int nb[2][2] = {{ix + 1, iy}, {ix, iy + 1}};
            for (int d = 0; d < 2; ++d) {
                int jx = nb[d][0], jy = nb[d][1];
                if (jx >= L || jy >= L) continue;
                int sp = jx * L + jy;
                /* hopping -t (particle) / +t (hole) */
                H(2 * s + 0, 2 * sp + 0) += -t;  H(2 * sp + 0, 2 * s + 0) += -t;
                H(2 * s + 1, 2 * sp + 1) += t;   H(2 * sp + 1, 2 * s + 1) += t;
                /* p+ip pairing on the bond (x-bond real, y-bond i), times an
                   optional vortex phase evaluated at the bond midpoint. */
                double mx = (ix + jx) / 2.0 - cx, my = (iy + jy) / 2.0 - cy;
                double amp = 1.0, phase = 0.0;
                if (vortex_winding != 0) {
                    double r = hypot(mx, my);
                    amp = tanh(r / vortex_xi);
                    phase = (double)vortex_winding * atan2(my, mx);
                }
                double _Complex base = (d == 0) ? (double _Complex)Delta
                                                : I * (double _Complex)Delta;
                double _Complex dl = base * amp * cexp(I * phase);
                /* antisymmetric spinless pairing: Delta(i,j) = -Delta(j,i) */
                H(2 * s + 0, 2 * sp + 1) += dl;         H(2 * sp + 1, 2 * s + 0) += conj(dl);
                H(2 * sp + 0, 2 * s + 1) += -dl;        H(2 * s + 1, 2 * sp + 0) += conj(-dl);
            }
        }
#undef H
    return IRREP_OK;
}
