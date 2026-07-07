/* SPDX-License-Identifier: MIT */
/* Certifies the chiral p+ip topological superconductor (bdg_pwave) THREE
 * independent ways — the discrimination a gap-ratio test cannot make, and the
 * reason a large-gap p-wave is the clean reference (all diagnostics agree):
 *
 *   (1) bulk local Chern marker ≈ ±1  (topological order),
 *   (2) a vortex binds a Majorana zero mode: E≈0, electron fraction ≈ 0.5
 *       (particle-hole self-conjugate), localized at the core,
 *   (3) the open boundary carries chiral Majorana edge modes.
 *
 * All use only the in-tree eigensolver — no external LAPACK. */
#include "harness.h"

#include <irrep/bdg_pwave.h>
#include <irrep/bdg_certify.h>
#include <irrep/rdm.h> /* irrep_hermitian_eigendecomp */

#include <complex.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    IRREP_TEST_START("bdg_pwave");

    int L = 14;
    double t = 1.0, mu = -2.0, D = 1.0; /* deep topological phase, large gap */
    int dim = irrep_bdg_pwave_dim(L);
    IRREP_ASSERT(dim == 2 * L * L);
    double cx = (L - 1) / 2.0, cy = (L - 1) / 2.0;

    double _Complex *H = malloc((size_t)dim * dim * sizeof(double _Complex));
    IRREP_ASSERT(H != NULL);

    /* --- (1) bulk local Chern marker on the vortex configuration ---
     * sample an annulus away from BOTH the vortex core and the sample edge. */
    IRREP_ASSERT(irrep_bdg_pwave_build(L, t, mu, D, /*winding=*/1, /*xi=*/2.0, H) == IRREP_OK);
    double chern = irrep_bdg_local_chern_marker(2, L, H, /*rlo=*/3.5, /*rhi=*/6.0);
    printf("# (1) local Chern marker (bulk annulus) = %+.3f\n", chern);
    IRREP_ASSERT(fabs(fabs(chern) - 1.0) < 0.1); /* topological: |marker| ≈ 1 */

    /* --- (2) vortex-core Majorana zero mode --- */
    IRREP_ASSERT(irrep_bdg_pwave_build(L, t, mu, D, 1, 2.0, H) == IRREP_OK);
    double *ev = malloc((size_t)dim * sizeof(double));
    double _Complex *V = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *col = malloc((size_t)dim * sizeof(double _Complex));
    IRREP_ASSERT(ev && V && col);
    IRREP_ASSERT(irrep_hermitian_eigendecomp(dim, H, ev, V) == IRREP_OK);
    double best_core = -1.0, E = 0.0, ef = 0.0;
    for (int k = 0; k < dim; ++k) {
        if (fabs(ev[k]) > 0.4) continue; /* sub-gap */
        for (int i = 0; i < dim; ++i) col[i] = V[(size_t)i * dim + k];
        double core = irrep_bdg_core_weight(2, col, L, cx, cy, 3.0);
        if (core > best_core) {
            best_core = core; E = fabs(ev[k]);
            ef = irrep_bdg_electron_fraction(2, col, L);
        }
    }
    printf("# (2) vortex-core mode: E=%.4f  electron_fraction=%.3f  core_weight=%.2f\n",
           E, ef, best_core);
    IRREP_ASSERT(E < 0.05);                 /* zero mode */
    IRREP_ASSERT(fabs(ef - 0.5) < 0.1);     /* Majorana (self-conjugate) */
    IRREP_ASSERT(best_core > 0.4);          /* bound to the vortex core */

    /* --- (3) chiral Majorana edge modes (uniform, no vortex) --- */
    IRREP_ASSERT(irrep_bdg_pwave_build(L, t, mu, D, /*winding=*/0, 0.0, H) == IRREP_OK);
    IRREP_ASSERT(irrep_hermitian_eigendecomp(dim, H, ev, V) == IRREP_OK);
    int n_edge = 0;
    for (int k = 0; k < dim; ++k) {
        if (fabs(ev[k]) > 0.4) continue; /* sub-gap */
        double tot = 0.0, edge = 0.0;
        for (int s = 0; s < L * L; ++s) {
            double w = 0.0;
            for (int a = 0; a < 2; ++a) {
                double _Complex z = V[(size_t)(2 * s + a) * dim + k];
                w += creal(z) * creal(z) + cimag(z) * cimag(z);
            }
            tot += w;
            int ix = s / L, iy = s % L;
            if (ix == 0 || iy == 0 || ix == L - 1 || iy == L - 1) edge += w;
        }
        if (edge / tot > 0.5) n_edge++;
    }
    printf("# (3) chiral edge modes: %d boundary-localized sub-gap states\n", n_edge);
    IRREP_ASSERT(n_edge >= 2); /* a topological SC boundary carries edge modes */

    /* contrast: the trivial phase (|mu| > 4t) has no bulk marker and no edge modes. */
    IRREP_ASSERT(irrep_bdg_pwave_build(L, t, /*mu=*/-6.0, D, 0, 0.0, H) == IRREP_OK);
    double chern_triv = irrep_bdg_local_chern_marker(2, L, H, 0.0, 5.0);
    printf("# trivial phase (mu=-6): local Chern marker = %+.3f\n", chern_triv);
    IRREP_ASSERT(fabs(chern_triv) < 0.2);

    free(H); free(ev); free(V); free(col);
    return IRREP_TEST_END();
}
