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

/** @brief Electron (particle) weight fraction of a BdG eigenvector, summed over
 *  all `L·L` sites. Each site carries @p nc Nambu components; the first `nc/2`
 *  are particle (electron), the last `nc/2` are hole — this covers both the
 *  `bdg_skyrmion` 4-component basis `(c_↑, c_↓, c_↓^†, -c_↑^†)` (nc=4) and the
 *  spinless `bdg_pwave` basis `(c, c^†)` (nc=2).
 *
 *  A genuine Majorana zero mode is its own particle-hole conjugate, so its
 *  electron and hole weights are equal and this returns ≈ 0.5. A trivial
 *  Andreev bound state is electron- or hole-dominated and deviates from 0.5.
 *
 *  @param nc    Nambu components per site (2 or 4; must be even).
 *  @param evec  length-`nc·L·L` eigenvector, row layout `nc·(ix·L+iy)+a`.
 *  @param L     lattice linear size.
 *  @return electron fraction in `[0,1]`, or a negative value on invalid input. */
IRREP_API double irrep_bdg_electron_fraction(int nc, const double _Complex *evec, int L);

/** @brief Fraction of a mode's total weight within radius @p R of centre
 *  `(cx, cy)` (lattice units). High for a mode bound to a defect core. */
IRREP_API double irrep_bdg_core_weight(int nc, const double _Complex *evec, int L,
                                       double cx, double cy, double R);

/** @brief Participation ratio in `(0,1]`: `(Σρ)² / (N·Σρ²)` over sites. `~1/N`
 *  for a delocalized mode, small for a localized one; decreasing with system
 *  size is the hallmark of a genuinely bound mode. */
IRREP_API double irrep_bdg_participation(int nc, const double _Complex *evec, int L);

/** @brief Bianco–Resta local (real-space) Chern marker, averaged over the annulus
 *  `rlo ≤ r < rhi` about the lattice centre. `c(r) = -4π Im (P X Q Y P)_rr`, with
 *  `P` the projector onto occupied (E<0) BdG states, `Q = 1-P`, and `X,Y` the site
 *  position operators.
 *
 *  Unlike @ref irrep_bdg_bulk_chern (which needs a translation-invariant bulk),
 *  this works on an INHOMOGENEOUS finite system — a defect, a vortex, an interface
 *  — returning the local topological index of a chosen region. Sample a bulk annulus
 *  away from both any core defect and the sample edge; it reads ≈ ±1 in a topological
 *  region and ≈ 0 in a trivial one, and agrees with the momentum-space Chern number
 *  where both apply.
 *
 *  Reliable when the topological gap is well-resolved on the lattice; a small gap
 *  needs a larger `L` and a deeper bulk annulus to converge.
 *
 *  @param nc   Nambu components per site.
 *  @param L    lattice linear size.
 *  @param H    `dim×dim` (`dim = nc·L·L`) Hermitian BdG matrix, row-major. DESTROYED.
 *  @param rlo,rhi  bulk-annulus radii (lattice units) about the centre.
 *  @return the averaged local Chern marker, or NaN on invalid input. */
IRREP_API double irrep_bdg_local_chern_marker(int nc, int L, double _Complex *H,
                                              double rlo, double rhi);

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
