/* SPDX-License-Identifier: MIT */
/* An honest re-gating of the BdG-skyrmion Majorana claim.
 *
 * test_bdg_skyrmion_gms_qsweep certifies the "2|Q| MZM" claim via the gap ratio
 *   gap_ratio = |E[2Q]| / |E[2Q-1]| > 1.
 * A ratio just above 1 does not certify a Majorana zero mode: a near-zero
 * eigenvalue plus ratio>1 is exactly what a trivial, mid-gap Andreev bound state
 * produces (the false positive behind the retracted 2018 Nature nanowire result).
 *
 * This test re-runs the SAME model at the SAME strong-coupling parameters, but
 * checks the actual Majorana-zero-mode criteria (bdg_certify): the mode must be
 * (a) near zero relative to the pairing gap, (b) particle-hole balanced, and
 * (c) core-localized. It documents, as a regression-guarded fact, that the gap
 * ratio passes Q=1,2,3 while the honest criteria do NOT — the Q=2,3 "modes" sit
 * near half the pairing gap. This is not a claim about whether the underlying
 * theorem can hold; it is a demonstration that the ratio gate cannot support it. */
#include "harness.h"

#include <irrep/bdg_skyrmion.h>
#include <irrep/bdg_certify.h>
#include <irrep/rdm.h>

#include <complex.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    IRREP_TEST_START("bdg_skyrmion_honest_gate");

    int L = 10;
    for (int Q = 1; Q <= 3; ++Q) {
        irrep_bdg_skyrmion_params_t p;
        irrep_bdg_skyrmion_params_default(&p, L, Q);
        p.J_sd = 12.0; p.mu = -12.0; p.Delta_0 = 1.0; /* the qsweep strong-coupling point */

        int dim = 4 * L * L;
        double _Complex *H = malloc((size_t)dim * dim * sizeof(double _Complex));
        double *ev = malloc((size_t)dim * sizeof(double));
        double _Complex *V = malloc((size_t)dim * dim * sizeof(double _Complex));
        double _Complex *col = malloc((size_t)dim * sizeof(double _Complex));
        IRREP_ASSERT(H && ev && V && col);
        IRREP_ASSERT(irrep_bdg_skyrmion_build(&p, H) == IRREP_OK);
        IRREP_ASSERT(irrep_hermitian_eigendecomp(dim, H, ev, V) == IRREP_OK);

        /* |E| ascending -> the ratio gate and the softest 2Q modes */
        double *aE = malloc((size_t)dim * sizeof(double));
        for (int i = 0; i < dim; ++i) aE[i] = fabs(ev[i]);
        for (int i = 1; i < dim; ++i) { double k = aE[i]; int j = i - 1;
            while (j >= 0 && aE[j] > k) { aE[j+1] = aE[j]; j--; } aE[j+1] = k; }
        double Emode = aE[2*Q - 1], Ebulk = aE[2*Q];
        double ratio = Ebulk / (Emode > 1e-12 ? Emode : 1e-12);

        /* the most core-localized near-zero mode, characterised honestly */
        double cx = (L-1)/2.0, cy = (L-1)/2.0, best = -1.0, ef = 0.0, core = 0.0;
        for (int k = 0; k < dim; ++k) {
            if (fabs(ev[k]) > 0.5) continue;
            for (int i = 0; i < dim; ++i) col[i] = V[(size_t)i * dim + k];
            double c = irrep_bdg_core_weight(4, col, L, cx, cy, p.R_sky);
            if (c > best) { best = c; core = c; ef = irrep_bdg_electron_fraction(4, col, L); }
        }
        int honest_mzm = (Emode < 0.1 * p.Delta_0) && (fabs(ef - 0.5) < 0.15) && (core > 0.4);
        printf("# Q=%d: gap_ratio=%.2f (gate: %s) | Emode=%.3f efrac=%.2f core=%.2f -> honest MZM: %s\n",
               Q, ratio, ratio > 1.0 ? "PASS" : "fail", Emode, ef, core, honest_mzm ? "yes" : "NO");

        /* the ratio gate passes every Q ... */
        IRREP_ASSERT(ratio > 1.0);
        /* ... but the honest criteria do not certify any of them. */
        IRREP_ASSERT(!honest_mzm);
        /* and for Q>=2 the "mode" is mid-gap, not a zero mode (near half of Delta). */
        if (Q >= 2) IRREP_ASSERT(Emode > 0.3 * p.Delta_0);

        free(H); free(ev); free(V); free(col); free(aE);
    }
    return IRREP_TEST_END();
}
