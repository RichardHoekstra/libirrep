/* SPDX-License-Identifier: MIT */
/** @file bdg_pwave.h
 *  @brief Chiral (p + ip) topological superconductor on a 2D square lattice —
 *         the canonical class-D Chern superconductor, with an optional
 *         superconducting vortex that binds a Majorana zero mode.
 *
 *  This is a *reference* topological superconductor: unlike a smooth magnetic
 *  texture on a plain s-wave film (see @ref bdg_skyrmion.h), a chiral p-wave SC
 *  has a large, unambiguous topological gap, so every independent diagnostic
 *  agrees on it. It is the clean object against which the certification tools in
 *  @ref bdg_certify.h are validated, and the honest realisation of a
 *  Majorana-zero-mode-hosting superconductor.
 *
 *  Spinless BdG, 2-component Nambu basis `(c, c^†)` per site. On the square
 *  lattice the Bloch Hamiltonian is
 *
 *      H(k) = (-2t(cos k_x + cos k_y) - μ) τ_z
 *           + Δ (sin k_x τ_x - sin k_y τ_y)              (p + ip)
 *
 *  which carries Chern number ±1 for `0 < |μ + 4t·(sign)| ...` — concretely
 *  `-4t < μ < 0` and `0 < μ < 4t` are the two topological phases at half the
 *  Brillouin zone. In the topological phase a vortex (a 2π winding of the pairing
 *  phase, with |Δ|→0 at the core) binds a single Majorana zero mode; the open
 *  boundary carries a chiral Majorana edge mode.
 */
#ifndef IRREP_BDG_PWAVE_H
#define IRREP_BDG_PWAVE_H

#include <complex.h>

#include <irrep/export.h>
#include <irrep/types.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Total BdG dimension of the p-wave lattice: `2 · L · L`. */
IRREP_API int irrep_bdg_pwave_dim(int L);

/** @brief Assemble the chiral p+ip BdG Hamiltonian on an `L × L` open lattice.
 *
 *  Output is `dim × dim` complex Hermitian, row-major, `dim = 2·L·L`. Site
 *  `(ix,iy)` flattens to `s = ix·L + iy`; row `r = 2·s + a` with `a = 0` the
 *  particle `c` and `a = 1` the hole `c^†`.
 *
 *  @param L               linear lattice size.
 *  @param t               nearest-neighbour hopping.
 *  @param mu              chemical potential (topological for `-4t < μ < 0`).
 *  @param Delta           p-wave pairing amplitude.
 *  @param vortex_winding  phase winding of the pairing about the lattice centre
 *                         (0 = uniform; ±1 = a single vortex/antivortex that
 *                         binds one Majorana zero mode in the topological phase).
 *  @param vortex_xi       vortex core radius in sites (used iff winding ≠ 0).
 *  @param[out] H_out      caller-allocated `dim·dim` complex array.
 *  @return IRREP_OK or IRREP_ERR_INVALID_ARG. */
IRREP_API irrep_status_t
irrep_bdg_pwave_build(int L, double t, double mu, double Delta,
                      int vortex_winding, double vortex_xi,
                      double _Complex *H_out);

#ifdef __cplusplus
}
#endif

#endif /* IRREP_BDG_PWAVE_H */
