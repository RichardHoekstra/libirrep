/* SPDX-License-Identifier: MIT */
/* What the topological ingredients do to the BdG-skyrmion model.
 *
 * The bulk of the original model is topologically TRIVIAL (no spin-orbit =>
 * BdG Chern 0), so a smooth skyrmion on a plain s-wave SC binds no protected
 * zero mode. Two optional, default-off ingredients change the picture:
 *
 *   - alpha_rashba: Rashba SOC. Makes the bulk topological (Chern -1) with an
 *     out-of-plane Zeeman near the band edge.
 *   - vortex_winding/vortex_xi: a Delta-vortex, the sharp defect that binds a
 *     Majorana mode in a topological bulk.
 *
 * Honest caveat this test encodes: even with a topological bulk (SOC) and a
 * vortex, the SMOOTH SKYRMION does NOT bind a certified Majorana — the core mode
 * sits at finite sub-gap energy and is not particle-hole balanced (the texture
 * competes with the vortex). A genuine near-E=0 Majorana appears only in the
 * clean reference where the skyrmion is REPLACED by a uniform magnetization
 * (uniform_zeeman) — i.e. the standard topological-SC + vortex, a DIFFERENT
 * construction from the skyrmion theorem, included only as the contrast that
 * shows where a real MZM lives. This test does NOT claim the 2|Q|-skyrmion
 * theorem holds. Defaults off => original model reproduced bit-for-bit
 * (regression in test_bdg_skyrmion). */
#include "harness.h"

#include <irrep/bdg_skyrmion.h>
#include <irrep/bdg_certify.h>
#include <irrep/rdm.h> /* irrep_hermitian_eigendecomp */

#include <complex.h>
#include <math.h>
#include <stdlib.h>

/* build (L,params) and return the near-zero eigenmode most localized at the
 * lattice centre: its |E|, electron fraction, core weight. */
static void core_mode(const irrep_bdg_skyrmion_params_t *p, int L,
                      double *E, double *ef, double *core) {
    int dim = 4 * L * L;
    double _Complex *H = malloc((size_t)dim * dim * sizeof(double _Complex));
    double *ev = malloc((size_t)dim * sizeof(double));
    double _Complex *V = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *col = malloc((size_t)dim * sizeof(double _Complex));
    irrep_bdg_skyrmion_build(p, H);
    irrep_hermitian_eigendecomp(dim, H, ev, V);
    double cx = (L - 1) / 2.0, cy = (L - 1) / 2.0, best = -1.0;
    *E = *ef = *core = 0.0;
    for (int k = 0; k < dim; ++k) {
        if (fabs(ev[k]) > 0.5) continue;
        for (int i = 0; i < dim; ++i) col[i] = V[(size_t)i * dim + k];
        double c = irrep_bdg_core_weight(col, L, cx, cy, 3.0);
        if (c > best) { best = c; *E = fabs(ev[k]); *ef = irrep_bdg_electron_fraction(col, L); *core = c; }
    }
    free(H); free(ev); free(V); free(col);
}

int main(void) {
    IRREP_TEST_START("bdg_skyrmion_topological");

    /* defaults leave the new ingredients off (original model unchanged). */
    irrep_bdg_skyrmion_params_t d;
    irrep_bdg_skyrmion_params_default(&d, 12, 1);
    IRREP_ASSERT(d.alpha_rashba == 0.0 && d.vortex_winding == 0 && d.uniform_zeeman == 0);

    /* --- 1. bulk: trivial without SOC, topological with it --- */
    int c_triv = irrep_bdg_bulk_chern(1.0, -3.5, 2.0, 1.0, /*alpha=*/0.0, 32);
    int c_topo = irrep_bdg_bulk_chern(1.0, -3.5, 2.0, 1.0, /*alpha=*/1.0, 32);
    printf("# bulk Chern: alpha=0 -> %d (trivial), alpha=1 -> %d (topological)\n", c_triv, c_topo);
    IRREP_ASSERT(c_triv == 0);
    IRREP_ASSERT(c_topo == -1);

    int L = 10;
    double E, ef, core;
    /* MZM certification: near-zero energy AND Majorana character AND core-bound. */
#define CERTIFIED_MZM(E, ef, core) ((E) < 0.15 && fabs((ef) - 0.5) < 0.12 && (core) > 0.6)

    /* --- 2. SKYRMION + SOC + vortex: does NOT certify. Even with a topological
     *        bulk and a vortex, the smooth texture competes: the core mode sits
     *        at finite energy and is not particle-hole balanced. --- */
    irrep_bdg_skyrmion_params_t sk;
    irrep_bdg_skyrmion_params_default(&sk, L, 1);
    sk.t = 1; sk.mu = -3.5; sk.J_sd = 2; sk.Delta_0 = 1;
    sk.alpha_rashba = 1.0; sk.vortex_winding = 1; sk.vortex_xi = 2.0; /* skyrmion texture ON */
    core_mode(&sk, L, &E, &ef, &core);
    printf("# skyrmion ON  (SOC+vortex): E=%.4f  efrac=%.3f  core=%.2f  -> %s\n",
           E, ef, core, CERTIFIED_MZM(E, ef, core) ? "certified" : "NOT certified");
    IRREP_ASSERT(!CERTIFIED_MZM(E, ef, core));   /* the smooth skyrmion does not bind an MZM */

    /* --- 3. REFERENCE, skyrmion DISABLED (uniform_zeeman): a vortex in a uniform
     *        topological SC binds a genuine near-zero Majorana. This is the
     *        standard topological-SC + vortex, NOT the 2|Q|-skyrmion theorem —
     *        it is included as the contrast that shows where a real MZM lives. --- */
    irrep_bdg_skyrmion_params_t ref = sk;
    ref.uniform_zeeman = 1;                 /* replace skyrmion texture with S = ẑ */
    core_mode(&ref, L, &E, &ef, &core);
    printf("# skyrmion OFF (uniform+SOC+vortex, reference): E=%.4f  efrac=%.3f  core=%.2f  -> %s\n",
           E, ef, core, CERTIFIED_MZM(E, ef, core) ? "CERTIFIED vortex MZM" : "not certified");
    IRREP_ASSERT(CERTIFIED_MZM(E, ef, core));    /* the vortex (uniform bulk) binds a real MZM */

    return IRREP_TEST_END();
}
