/* SPDX-License-Identifier: MIT */
/** @file bdg_certify.h
 *  @brief Topological-invariant and Majorana-character certification for BdG
 *         Majorana-zero-mode claims — companion checks for @ref bdg_skyrmion.h.
 *
 *  A near-zero eigenvalue with a spectral gap-ratio `> 1` does **not** prove a
 *  topological Majorana zero mode: a trivial, smoothly-confined Andreev bound
 *  state reproduces the identical `E ≈ 0` signature (the false positive behind
 *  the retracted 2018 *Nature* nanowire result). `bdg_skyrmion` notes that it
 *  does not export a particle-hole check; this module adds the two independent,
 *  threshold-free discriminators that a robust certification needs:
 *
 *    1. the **exact bulk topological invariant** — the 2D BdG Chern number of
 *       the translation-invariant medium (Fukui–Hatsugai–Suzuki). `0` = trivial
 *       (nothing protects a defect/edge zero mode); `±1` = topological. This is
 *       an integer and cannot be faked by a noisy gap; and
 *    2. the **Majorana character** of a candidate mode — its particle/hole
 *       (electron/hole) weight balance (a genuine Majorana is its own
 *       particle-hole conjugate, so the electron fraction is ≈ 0.5; a trivial
 *       electron- or hole-dominated ABS is not) — plus its spatial localization.
 *
 *  All routines are self-contained and reuse the in-tree cyclic-Jacobi
 *  eigensolver (@ref irrep_hermitian_eigendecomp); no external LAPACK.
 */
#ifndef IRREP_BDG_CERTIFY_H
#define IRREP_BDG_CERTIFY_H

#include <complex.h>

#include <irrep/export.h>
#include <irrep/types.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Electron (particle) weight fraction of a BdG eigenvector in the
 *  `bdg_skyrmion` 4-component Nambu basis `(c_↑, c_↓, c_↓^†, -c_↑^†)`, summed
 *  over all `L·L` sites. Components 0,1 are particle (electron), 2,3 are hole.
 *
 *  A genuine Majorana zero mode is its own particle-hole conjugate, so its
 *  electron and hole weights are equal and this returns ≈ 0.5. A trivial
 *  Andreev bound state is electron- or hole-dominated and deviates from 0.5.
 *
 *  @param evec  length-`4·L·L` eigenvector, row layout `4·(ix·L+iy)+a`.
 *  @param L     lattice linear size.
 *  @return electron fraction in `[0,1]`, or a negative value on invalid input. */
IRREP_API double irrep_bdg_electron_fraction(const double _Complex *evec, int L);

/** @brief Fraction of a mode's total weight within radius @p R of centre
 *  `(cx, cy)` (in lattice units). High for a mode bound to a defect core. */
IRREP_API double irrep_bdg_core_weight(const double _Complex *evec, int L,
                                       double cx, double cy, double R);

/** @brief Participation ratio in `(0,1]`: `(Σρ)² / (N·Σρ²)` over sites, with
 *  `ρ` the per-site weight. `~1/N` for a delocalized mode, small for a localized
 *  one; decreasing with system size is the hallmark of a genuinely bound mode. */
IRREP_API double irrep_bdg_participation(const double _Complex *evec, int L);

/** @brief 2D BdG Chern number of the uniform (translation-invariant) medium the
 *  `bdg_skyrmion` texture relaxes to: a lattice s-wave superconductor with
 *  out-of-plane Zeeman @p Vz, pairing @p Delta, Rashba spin-orbit @p alpha,
 *  chemical potential @p mu and hopping @p t, via Fukui–Hatsugai–Suzuki on an
 *  `Nk × Nk` Brillouin-zone mesh.
 *
 *  Integer-valued. `0` = trivial: no topological order to protect a defect zero
 *  mode (the `bdg_skyrmion` model has `alpha = 0`, so it is trivial for every
 *  `Vz, mu`). `±1` = topological: the regime in which a sharp defect can bind a
 *  protected Majorana.
 *
 *  @param Nk  mesh points per axis (≥ 16 recommended; the result is a robust
 *             integer well before convergence of any continuous quantity).
 *  @return the Chern number, or `INT_MIN` on invalid input. */
IRREP_API int irrep_bdg_bulk_chern(double t, double mu, double Vz, double Delta,
                                   double alpha, int Nk);

#ifdef __cplusplus
}
#endif

#endif /* IRREP_BDG_CERTIFY_H */
