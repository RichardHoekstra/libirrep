/* SPDX-License-Identifier: MIT */
/* Tests for bdg_certify: the bulk topological invariant and Majorana-character
 * checks that distinguish a true topological Majorana zero mode from a trivial
 * Andreev bound state. */
#include "harness.h"
#include <irrep/bdg_certify.h>

#include <complex.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    IRREP_TEST_START("bdg_certify");

    /* --- 1. Chern invariant: trivial vs topological (validated physics) --- */
    /* No spin-orbit (alpha=0): a Zeeman + s-wave SC is topologically TRIVIAL for
     * every field/filling -- this is exactly the bdg_skyrmion regime. */
    for (double Vz = 0.5; Vz <= 4.01; Vz += 0.5)
        for (double mu = -4.0; mu <= 0.01; mu += 1.0) {
            int c = irrep_bdg_bulk_chern(1.0, mu, Vz, 1.0, /*alpha=*/0.0, 24);
            IRREP_ASSERT(c == 0);
        }
    printf("# alpha=0 (bdg_skyrmion bulk): Chern=0 (trivial) for all Vz, mu -- PASS\n");

    /* With Rashba (alpha=1) the medium enters the topological phase when the
     * out-of-plane Zeeman beats the gap near the band edge: Chern=-1. */
    int c_topo = irrep_bdg_bulk_chern(1.0, -3.5, /*Vz=*/2.0, 1.0, /*alpha=*/1.0, 32);
    printf("# alpha=1, Vz=2, mu=-3.5: Chern=%d (expect -1, topological)\n", c_topo);
    IRREP_ASSERT(c_topo == -1);

    /* Deep trivial control: tiny Zeeman below the gap stays Chern=0 even with SOC. */
    int c_triv = irrep_bdg_bulk_chern(1.0, -3.5, /*Vz=*/0.3, 1.0, /*alpha=*/1.0, 32);
    IRREP_ASSERT(c_triv == 0);
    printf("# alpha=1, Vz=0.3<Delta: Chern=0 (trivial) -- PASS\n");

    /* --- 2. Majorana character: electron/hole balance --- */
    int L = 4;
    int n = 4 * L * L;
    double _Complex *v = calloc((size_t)n, sizeof(double _Complex));

    /* balanced particle/hole weight on one site => electron fraction 0.5 (Majorana). */
    v[4 * 5 + 0] = 0.5; v[4 * 5 + 1] = 0.5; /* particle */
    v[4 * 5 + 2] = 0.5; v[4 * 5 + 3] = 0.5; /* hole */
    double ef_maj = irrep_bdg_electron_fraction(4, v, L);
    IRREP_ASSERT_NEAR(ef_maj, 0.5, 1e-12);

    /* purely-electron state => fraction 1.0 (a trivial electron-like ABS). */
    for (int i = 0; i < n; ++i) v[i] = 0.0;
    v[4 * 5 + 0] = 1.0;
    double ef_abs = irrep_bdg_electron_fraction(4, v, L);
    IRREP_ASSERT_NEAR(ef_abs, 1.0, 1e-12);
    printf("# electron_fraction: Majorana=0.5, electron-ABS=1.0 -- PASS\n");

    /* localization: weight concentrated near a core reads high core-weight and
     * a small participation ratio. */
    for (int i = 0; i < n; ++i) v[i] = 0.0;
    v[4 * 5 + 0] = 1.0;                    /* single site (ix=1,iy=1) */
    double core = irrep_bdg_core_weight(4, v, L, 1.0, 1.0, 1.0);
    double pr = irrep_bdg_participation(4, v, L);
    IRREP_ASSERT_NEAR(core, 1.0, 1e-12);
    IRREP_ASSERT_NEAR(pr, 1.0 / (double)(L * L), 1e-12);
    printf("# core_weight=%.3f participation=%.4f (localized) -- PASS\n", core, pr);

    free(v);
    return IRREP_TEST_END();
}
