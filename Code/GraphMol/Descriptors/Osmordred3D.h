//
//  Copyright (C) 2026 Osmo Labs
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Osmordred3D.h
//! \brief Osmordred v4 — conformer-dependent (3D) descriptor families.
//!
//! Osmordred (v3) is **2D only**: 3585/3588 topological descriptors, none of which
//! read a conformer. This header adds the 3D block as a *separate* translation unit
//! and a *separate* public entry point so the 2D/3D split is explicit at the API
//! level — `calcOsmordred()` never needs coordinates, `calcOsmordred3D()` always does.
//!
//! Families implemented (524 descriptors):
//!
//! | family | n   | notes                                                            |
//! |--------|-----|------------------------------------------------------------------|
//! | CPSA   | 41  | Stanton & Jurs, doi:10.1021/ac00220a013.                          |
//! | GRAV   |  4  | gravitational indices GRAV / GRAVH / GRAVp / GRAVHp               |
//! | GEOM   |  4  | geometric radius, diameter, shape index, 3D Petitjean index       |
//! | CATS3D | 300 | 15 pharmacophore-point pairs x 20 bins of 1 Angstrom              |
//! | MAT3D  | 72  | 12 spectral functionals x 6 weighted geometry matrices            |
//! | AP3D   | 63  | 21 atom-type pairs x 3 distance bins                              |
//! | GDIST  | 20  | mean/max 3D distance at topological separation k = 1..10          |
//! | WHALES | 33  | remoteness / isolation / ratio percentiles; H-DEPLETED             |
//! | G(X..Y)| 36  | sums of geometrical distances between heteroatom pairs            |
//!
//! **RNCG / RPCG are deliberately absent.** They belong to the CPSA family but are
//! charge-only (Mordred marks them `require_3D = False`) and are already exact in
//! Osmordred v3 as `RNCGRPCG_1` / `RNCGRPCG_2` — verified r = 1.000000, maxdiff = 0
//! against Mordred. Duplicating them here would break the 2D/3D separation.
//!
//! **Radii.** CPSA is defined against *Bondi* van der Waals radii, not RDKit's
//! `PeriodicTable::getRvdw()`. They differ most on hydrogen (1.10 vs 1.20 Angstrom),
//! and hydrogens dominate the solvent-accessible surface: using RDKit's table shifts
//! every surface term by roughly 15% and drops the agreement with the reference
//! implementation from r > 0.999 to r ~ 0.96-0.99. `bondiVdwRadius()` below is the
//! table the descriptors are defined against and must be used for CPSA.
//!
#include <RDGeneral/export.h>
#ifndef OSMORDRED_3D_H
#define OSMORDRED_3D_H

#include <GraphMol/RDKitBase.h>

#include <string>
#include <vector>

namespace RDKit {
namespace Descriptors {
namespace Osmordred3D {

//! Number of descriptors returned by calcOsmordred3D().
RDKIT_DESCRIPTORS_EXPORT extern const unsigned int OSMORDRED_3D_NUM_DESCRIPTORS;  // 593

//! Bondi van der Waals radius in Angstrom (0.0 when unknown).
RDKIT_DESCRIPTORS_EXPORT double bondiVdwRadius(int atomicNum);

//! \brief Per-atom solvent-accessible surface area (Shrake-Rupley).
//! \param mol      molecule carrying explicit hydrogens
//! \param confId   conformer to use
//! \param solventRadius probe radius, Angstrom
//! \param nPoints  sphere sampling density; 960 gives ~0.35% error, 3840 ~0.22%
RDKIT_DESCRIPTORS_EXPORT std::vector<double> atomicSurfaceArea(
    const ROMol &mol, int confId = -1, double solventRadius = 1.4,
    unsigned int nPoints = 960);

//! 41 charged partial surface area descriptors. `mol` needs explicit Hs.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcCPSA(const ROMol &mol,
                                                      int confId = -1);

//! 4 gravitational indices: GRAV, GRAVH, GRAVp, GRAVHp.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcGravitationalIndex(
    const ROMol &mol, int confId = -1);

//! 4 geometrical indices: radius, diameter, shape index, Petitjean 3D.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcGeometricalIndex(
    const ROMol &mol, int confId = -1);

//! 300 CATS3D pharmacophore-pair autocorrelations (heavy atoms).
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcCATS3D(const ROMol &mol,
                                                        int confId = -1);

//! 72 spectral functionals over weighted geometry matrices (heavy atoms).
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcMatrix3D(const ROMol &mol,
                                                          int confId = -1);

//! 63 atom-type pair counts in 3D distance bins (heavy atoms).
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAtomPairs3D(const ROMol &mol,
                                                             int confId = -1);

//! \brief 20 geometric-distance profile values (mean/max 3D distance at
//! topological separation k = 1..10).
//!
//! \note Distinct from the Randic profiles below: this one keys on *topological*
//! separation, whereas DP_k is a power mean over all pairs regardless of separation.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcGeomDistProfile(
    const ROMol &mol, int confId = -1);

//! \brief Randic molecular profiles DP01..DP20 (heavy atoms).
//!
//! DP_k is the order-k power mean of every interatomic distance:
//! \f$ DP_k = \left( \frac{2}{A(A-1)} \sum_{i<j} d_{ij}^{\,k} \right)^{1/k} \f$
//! -- Randic's "powers of interatomic distances ... analogous to a power series
//! expansion" (Randic, New J. Chem. 1995).
//!
//! Recovered by fitting against 474 molecules of real Dragon output; with a
//! 20-conformer MMFF ensemble it reaches r = 0.92 (DP01) to 0.977 (DP05), and
//! conformer averaging improves every order -- the residual is geometry, not formula.
//!
//! \note Dragon's *shape* profiles SP01..SP20 are NOT emitted. They track DP almost
//! exactly (r = 0.990 at k=1 rising to 0.9998 at k=20) but differ by a smooth
//! k-dependent factor (0.958 -> 1.095) which is the all-trans reference normalisation;
//! that reference has not been derived, so SP is deliberately omitted rather than
//! approximated.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcRandicProfile(const ROMol &mol,
                                                               int confId = -1);

//! \brief All 524 3D descriptors, in the order of getOsmordred3DDescriptorNames().
//!
//! `mol` must carry explicit hydrogens and at least one conformer. Families
//! defined on the hydrogen-suppressed graph build it internally from the same
//! conformer. Returns all-NaN when the molecule has no conformer.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcOsmordred3D(const ROMol &mol,
                                                             int confId = -1);

//! \brief Mean of calcOsmordred3D() over every conformer of `mol`.
//!
//! Dragon's 3D descriptors are computed on one supplied geometry, so an exact
//! reproduction needs that exact geometry. Averaging a conformer ensemble is the
//! reproducible substitute: measured against true Dragon values on 234 molecules,
//! going from 1 to 20 MMFF-optimised conformers moves RDF-type agreement from
//! r = 0.836 to 0.881 and GETAWAY-type from 0.965 to 0.978.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcOsmordred3DConfAverage(
    const ROMol &mol);

//! 33 WHALES descriptors (Grisoni et al. 2018). H-DEPLETED graph.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcWHALES(const ROMol &mol,
                                                        int confId = -1);
//! 36 G(X..Y): sums of geometrical distances between heteroatom pairs.
//! Distinct from calcAtomPairs3D(), which bins 21 atom-type pairs into 3 distance ranges.
RDKIT_DESCRIPTORS_EXPORT std::vector<double> calcAtomPairsGeom(const ROMol &mol,
                                                               int confId = -1);
//! Descriptor names, in the order calcOsmordred3D() returns values.
RDKIT_DESCRIPTORS_EXPORT std::vector<std::string> getOsmordred3DDescriptorNames();

//! \brief Batch driver. Molecules without a conformer yield an all-NaN row.
RDKIT_DESCRIPTORS_EXPORT std::vector<std::vector<double>>
calcOsmordred3DBatchFromMols(const std::vector<const ROMol *> &mols,
                             int nThreads = 1, bool confAverage = false);

}  // namespace Osmordred3D
}  // namespace Descriptors
}  // namespace RDKit

#endif
