//
//  Copyright (C) 2026 Osmo Labs
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//! \file Osmordred3D.cpp
//! Osmordred v4 — conformer-dependent descriptor families. See Osmordred3D.h.

#include "Osmordred3D.h"

#include <GraphMol/MolOps.h>
#include <GraphMol/PeriodicTable.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/Descriptors/MolDescriptors.h>
#include <GraphMol/PartialCharges/GasteigerCharges.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <Geometry/point.h>

#include <Eigen/Dense>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace RDKit {
namespace Descriptors {
namespace Osmordred3D {

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// ---------------------------------------------------------------------------
// Bondi van der Waals radii (Angstrom). CPSA is defined against these, NOT
// against RDKit's PeriodicTable::getRvdw(). H is 1.10 here vs 1.20 in RDKit and
// hydrogens dominate the solvent-accessible surface, so using the wrong table
// biases every surface term by ~15%.
// ---------------------------------------------------------------------------
const std::unordered_map<int, double> &bondiTable() {
  static const std::unordered_map<int, double> tbl = {
      {1, 1.10},  {2, 1.40},  {3, 1.81},  {4, 1.53},  {5, 1.92},  {6, 1.70},
      {7, 1.55},  {8, 1.52},  {9, 1.47},  {10, 1.54}, {11, 2.27}, {12, 1.73},
      {13, 1.84}, {14, 2.10}, {15, 1.80}, {16, 1.80}, {17, 1.75}, {18, 1.88},
      {19, 2.75}, {20, 2.31}, {28, 1.63}, {29, 1.40}, {30, 1.39}, {31, 1.87},
      {32, 2.11}, {33, 1.85}, {34, 1.90}, {35, 1.85}, {36, 2.02}, {37, 3.03},
      {38, 2.49}, {46, 1.63}, {47, 1.72}, {48, 1.58}, {49, 1.93}, {50, 2.17},
      {51, 2.06}, {52, 2.06}, {53, 1.98}, {54, 2.16}, {55, 3.43}, {56, 2.68},
      {78, 1.75}, {79, 1.66}, {80, 1.55}, {81, 1.96}, {82, 2.02}, {83, 2.07},
      {84, 1.97}, {85, 2.02}, {86, 2.20}};
  return tbl;
}

// van der Waals VOLUME scaled on carbon, used as the "v" weighting.
double vdwVolumeScaled(int z) {
  double r = bondiVdwRadius(z);
  if (r <= 0.0) {
    r = 1.70;
  }
  const double rc = 1.70;
  return (r * r * r) / (rc * rc * rc);
}

double sandersonEN(int z) {
  static const std::unordered_map<int, double> tbl = {
      {1, 2.59},  {6, 2.75},  {7, 3.19},  {8, 3.65},  {9, 4.00},
      {14, 2.14}, {15, 2.52}, {16, 2.96}, {17, 3.48}, {35, 3.22}, {53, 2.78}};
  auto it = tbl.find(z);
  return (it == tbl.end() ? 2.75 : it->second) / 2.75;
}

double polarizabilityScaled(int z) {
  static const std::unordered_map<int, double> tbl = {
      {1, 0.667}, {6, 1.76},  {7, 1.10},  {8, 0.802}, {9, 0.557},
      {14, 5.38}, {15, 3.63}, {16, 2.90}, {17, 2.18}, {35, 3.05}, {53, 5.35}};
  auto it = tbl.find(z);
  return (it == tbl.end() ? 1.76 : it->second) / 1.76;
}

//! Coordinates for every atom of `mol` from conformer `confId`.
bool getCoords(const ROMol &mol, int confId, std::vector<RDGeom::Point3D> &out) {
  if (!mol.getNumConformers()) {
    return false;
  }
  const Conformer &conf = mol.getConformer(confId);
  out.resize(mol.getNumAtoms());
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    out[i] = conf.getAtomPos(i);
  }
  return true;
}

//! Full pairwise Euclidean distance matrix.
Eigen::MatrixXd distanceMatrix3D(const std::vector<RDGeom::Point3D> &pts) {
  const auto n = static_cast<Eigen::Index>(pts.size());
  Eigen::MatrixXd d(n, n);
  for (Eigen::Index i = 0; i < n; ++i) {
    d(i, i) = 0.0;
    for (Eigen::Index j = i + 1; j < n; ++j) {
      const double v = (pts[i] - pts[j]).length();
      d(i, j) = d(j, i) = v;
    }
  }
  return d;
}

//! Heavy-atom molecule sharing the parent's geometry.
//! Returns nullptr when the parent has no conformer.
std::unique_ptr<ROMol> heavyCopy(const ROMol &mol, int confId,
                                 std::vector<RDGeom::Point3D> &heavyPts) {
  std::vector<RDGeom::Point3D> pts;
  if (!getCoords(mol, confId, pts)) {
    return nullptr;
  }
  auto res = std::unique_ptr<RWMol>(new RWMol(mol));
  std::vector<unsigned int> keep;
  for (unsigned int i = 0; i < mol.getNumAtoms(); ++i) {
    if (mol.getAtomWithIdx(i)->getAtomicNum() != 1) {
      keep.push_back(i);
    }
  }
  // remove hydrogens back-to-front so surviving indices stay valid
  RWMol *rw = res.get();
  for (int i = static_cast<int>(mol.getNumAtoms()) - 1; i >= 0; --i) {
    if (mol.getAtomWithIdx(static_cast<unsigned int>(i))->getAtomicNum() == 1) {
      rw->removeAtom(static_cast<unsigned int>(i));
    }
  }
  heavyPts.clear();
  heavyPts.reserve(keep.size());
  for (auto idx : keep) {
    heavyPts.push_back(pts[idx]);
  }
  return std::unique_ptr<ROMol>(new ROMol(*rw));
}

//! Gasteiger partial charges; non-finite values are zeroed.
std::vector<double> gasteigerCharges(const ROMol &mol) {
  RWMol work(mol);
  std::vector<double> q(work.getNumAtoms(), 0.0);
  try {
    computeGasteigerCharges(work);
    for (unsigned int i = 0; i < work.getNumAtoms(); ++i) {
      double c = 0.0;
      work.getAtomWithIdx(i)->getPropIfPresent(common_properties::_GasteigerCharge, c);
      q[i] = std::isfinite(c) ? c : 0.0;
    }
  } catch (...) {
    // leave zeros
  }
  return q;
}

// ---------------------------------------------------------------------------
// Pharmacophore typing for CATS. Five point types, SMARTS-based so the block is
// self-contained (no dependency on the feature-definition data files).
// ---------------------------------------------------------------------------
enum PPPType { PPP_DONOR = 0, PPP_ACCEPTOR, PPP_POSITIVE, PPP_NEGATIVE, PPP_LIPO, PPP_N };

const std::vector<ROMol *> &pppPatterns() {
  static std::vector<ROMol *> pats;
  if (pats.empty()) {
    static const char *smarts[PPP_N] = {
        // donor
        "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),$([n;H1;+0])]",
        // acceptor
        "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),"
        "$([N;v3;!$(N-*=[O,N,P,S])]),$([n;H0;+0])]",
        // positive
        "[$([*;+]),$([N;H2,H1,H0;X3;!$(N-[!#6]);!$(N-*=[O,N,P,S])])]",
        // negative
        "[$([*;-]),$([C,S,P](=O)[O;H1,-])]",
        // lipophilic
        "[C;!$(C=[O,N,S]);!$(C#N);!$(C[O,N])]"};
    for (int i = 0; i < PPP_N; ++i) {
      pats.push_back(SmartsToMol(smarts[i]));
    }
  }
  return pats;
}

//! Per-atom pharmacophore membership on a heavy-atom molecule.
std::vector<std::vector<char>> pppAssign(const ROMol &mol) {
  std::vector<std::vector<char>> lab(
      PPP_N, std::vector<char>(mol.getNumAtoms(), 0));
  const auto &pats = pppPatterns();
  for (int t = 0; t < PPP_N; ++t) {
    if (!pats[t]) {
      continue;
    }
    std::vector<MatchVectType> hits;
    SubstructMatch(mol, *pats[t], hits, /*uniquify=*/true);
    for (const auto &h : hits) {
      for (const auto &p : h) {
        if (p.second >= 0 && static_cast<unsigned int>(p.second) < mol.getNumAtoms()) {
          lab[t][p.second] = 1;
        }
      }
    }
  }
  return lab;
}

const char *pppShort(int t) {
  static const char *s[PPP_N] = {"D", "A", "P", "N", "L"};
  return s[t];
}

//! Shared CATS kernel: `dmat` is either the 3D or the topological distance
//! matrix; `edges` are the right-open bin boundaries.
std::vector<double> catsCore(const ROMol &mol, const Eigen::MatrixXd &dmat,
                             const std::vector<double> &edges) {
  const size_t nbins = edges.size() - 1;
  const auto lab = pppAssign(mol);
  std::vector<double> out;
  out.reserve(15 * nbins);
  const auto n = static_cast<Eigen::Index>(mol.getNumAtoms());
  for (int a = 0; a < PPP_N; ++a) {
    for (int b = a; b < PPP_N; ++b) {
      std::vector<double> counts(nbins, 0.0);
      double na = 0.0, nb = 0.0;
      for (Eigen::Index i = 0; i < n; ++i) {
        na += lab[a][i];
        nb += lab[b][i];
      }
      for (Eigen::Index i = 0; i < n; ++i) {
        if (!lab[a][i]) {
          continue;
        }
        for (Eigen::Index j = (a == b ? i + 1 : 0); j < n; ++j) {
          if (!lab[b][j] || i == j) {
            continue;
          }
          const double d = dmat(i, j);
          for (size_t k = 0; k < nbins; ++k) {
            if (d >= edges[k] && d < edges[k + 1]) {
              counts[k] += 1.0;
              break;
            }
          }
        }
      }
      const double scale = std::max(na + nb, 1.0);
      for (size_t k = 0; k < nbins; ++k) {
        out.push_back(counts[k] / scale);
      }
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Spectral functionals shared by the MAT3D block. Mirrors the 12-value layout
// osmordred v3 already uses for its 2D matrix families (SpAbs .. VR3).
// ---------------------------------------------------------------------------
std::vector<double> spectralFunctionals(const Eigen::MatrixXd &M) {
  const auto n = M.rows();
  std::vector<double> v(12, kNaN);
  if (n == 0) {
    return v;
  }
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M);
  if (es.info() != Eigen::Success) {
    return v;
  }
  const Eigen::VectorXd ev = es.eigenvalues();
  const double mean = ev.mean();
  const double spAbs = ev.cwiseAbs().sum();
  const double spMax = ev.maxCoeff();
  const double spDiam = ev.maxCoeff() - ev.minCoeff();
  const double spAD = (ev.array() - mean).abs().sum();
  double ee = 0.0;
  for (Eigen::Index i = 0; i < n; ++i) {
    ee += std::exp(std::min(std::max(ev(i), -50.0), 50.0));
  }
  const Eigen::VectorXd top = es.eigenvectors().col(n - 1);
  const double ve1 = top.cwiseAbs().sum();
  const Eigen::VectorXd rs = M.rowwise().sum();
  double vr1 = 0.0;
  for (Eigen::Index i = 0; i < n; ++i) {
    for (Eigen::Index j = i + 1; j < n; ++j) {
      if (M(i, j) != 0.0) {
        const double p = rs(i) * rs(j);
        if (p > 0.0) {
          vr1 += 1.0 / std::sqrt(p);
        }
      }
    }
  }
  const double dn = static_cast<double>(n);
  v = {spAbs,
       spMax,
       spDiam,
       spAD,
       spAD / dn,
       ee > 0.0 ? std::log(ee) : 0.0,
       ve1,
       ve1 / dn,
       ve1 > 0.0 ? std::log(dn * ve1) : 0.0,
       vr1,
       vr1 / dn,
       vr1 > 0.0 ? std::log(dn * vr1) : 0.0};
  return v;
}

const std::vector<std::string> &mat3dWeightNames() {
  static const std::vector<std::string> w = {"u", "m", "v", "e", "p", "s"};
  return w;
}

double mat3dWeight(const Atom *a, const std::string &w) {
  const int z = a->getAtomicNum();
  if (w == "u") return 1.0;
  if (w == "m") return a->getMass() / 12.011;
  if (w == "v") return vdwVolumeScaled(z);
  if (w == "e") return sandersonEN(z);
  if (w == "p") return polarizabilityScaled(z);
  return static_cast<double>(a->getTotalNumHs() + a->getDegree());
}

// ---------------------------------------------------------------------------
// Atom typing for AP3D.
// ---------------------------------------------------------------------------
int apType(int z) {
  switch (z) {
    case 6: return 0;   // C
    case 7: return 1;   // N
    case 8: return 2;   // O
    case 16: return 3;  // S
    case 9:
    case 17:
    case 35:
    case 53: return 4;  // halogen
    default: return 5;  // other
  }
}
const char *apTypeName(int t) {
  static const char *s[6] = {"C", "N", "O", "S", "Hal", "X"};
  return s[t];
}

}  // namespace

// ===========================================================================
// public
// ===========================================================================

const unsigned int OSMORDRED_3D_NUM_DESCRIPTORS = 593;  // 524 + WHALES 33 + G(X..Y) 36

double bondiVdwRadius(int atomicNum) {
  const auto &t = bondiTable();
  auto it = t.find(atomicNum);
  return it == t.end() ? 0.0 : it->second;
}

std::vector<double> atomicSurfaceArea(const ROMol &mol, int confId,
                                      double solventRadius,
                                      unsigned int nPoints) {
  std::vector<RDGeom::Point3D> pts;
  const unsigned int n = mol.getNumAtoms();
  if (!getCoords(mol, confId, pts)) {
    return std::vector<double>(n, kNaN);
  }
  std::vector<double> radii(n);
  for (unsigned int i = 0; i < n; ++i) {
    double r = bondiVdwRadius(mol.getAtomWithIdx(i)->getAtomicNum());
    if (r <= 0.0) {
      r = 1.70;
    }
    radii[i] = r + solventRadius;
  }

  // Golden-spiral sphere sampling: deterministic, no RNG, and uniform enough
  // that 960 points land within ~0.35% of an exact tessellation.
  std::vector<RDGeom::Point3D> unit(nPoints);
  const double ga = M_PI * (1.0 + std::sqrt(5.0));
  for (unsigned int k = 0; k < nPoints; ++k) {
    const double kk = static_cast<double>(k) + 0.5;
    const double phi = std::acos(1.0 - 2.0 * kk / static_cast<double>(nPoints));
    const double theta = ga * kk;
    unit[k] = RDGeom::Point3D(std::cos(theta) * std::sin(phi),
                              std::sin(theta) * std::sin(phi), std::cos(phi));
  }

  std::vector<double> sasa(n, 0.0);
  for (unsigned int i = 0; i < n; ++i) {
    std::vector<unsigned int> nbrs;
    for (unsigned int j = 0; j < n; ++j) {
      if (j != i && (pts[i] - pts[j]).length() < radii[i] + radii[j]) {
        nbrs.push_back(j);
      }
    }
    unsigned int acc = 0;
    for (unsigned int k = 0; k < nPoints; ++k) {
      const RDGeom::Point3D p = pts[i] + unit[k] * radii[i];
      bool buried = false;
      for (auto j : nbrs) {
        if ((p - pts[j]).length() < radii[j]) {
          buried = true;
          break;
        }
      }
      if (!buried) {
        ++acc;
      }
    }
    sasa[i] = 4.0 * M_PI * radii[i] * radii[i] * static_cast<double>(acc) /
              static_cast<double>(nPoints);
  }
  return sasa;
}

std::vector<double> calcCPSA(const ROMol &mol, int confId) {
  std::vector<double> out;
  out.reserve(41);
  const unsigned int n = mol.getNumAtoms();
  if (!mol.getNumConformers()) {
    return std::vector<double>(41, kNaN);
  }
  const std::vector<double> sa = atomicSurfaceArea(mol, confId);
  const std::vector<double> q = gasteigerCharges(mol);
  const double asa = std::accumulate(sa.begin(), sa.end(), 0.0);
  if (!(asa > 0.0)) {
    return std::vector<double>(41, kNaN);
  }

  auto partial = [&](bool positive, int version) {
    double sum = 0.0, qsum = 0.0;
    unsigned int cnt = 0;
    for (unsigned int i = 0; i < n; ++i) {
      if (positive ? (q[i] > 0.0) : (q[i] < 0.0)) {
        qsum += q[i];
        ++cnt;
      }
    }
    if (cnt == 0) {
      return 0.0;
    }
    for (unsigned int i = 0; i < n; ++i) {
      if (!(positive ? (q[i] > 0.0) : (q[i] < 0.0))) {
        continue;
      }
      double f = 1.0;
      switch (version) {
        case 1: f = 1.0; break;
        case 2: f = qsum; break;
        case 3: f = q[i]; break;
        case 4: f = qsum / static_cast<double>(n); break;
        default: f = qsum / static_cast<double>(cnt); break;
      }
      sum += f * sa[i];
    }
    return sum;
  };

  for (int v = 1; v <= 5; ++v) {
    const double pn = partial(false, v);
    const double pp = partial(true, v);
    out.push_back(pn);                  // PNSA
    out.push_back(pp);                  // PPSA
    out.push_back(pp - pn);             // DPSA
    out.push_back(pn / asa);            // FNSA
    out.push_back(pp / asa);            // FPSA
    out.push_back(pn * asa / 1000.0);   // WNSA
    out.push_back(pp * asa / 1000.0);   // WPSA
  }

  // RNCS / RPCS. RNCG / RPCG themselves are 2D and already live in
  // osmordred v3 (RNCGRPCG_1 / _2), so only the surface forms appear here.
  auto rcs = [&](bool positive) {
    double qmax = 0.0, qsum = 0.0, samax = 0.0;
    bool any = false;
    for (unsigned int i = 0; i < n; ++i) {
      if (!(positive ? (q[i] > 0.0) : (q[i] < 0.0))) {
        continue;
      }
      qsum += q[i];
      if (!any || std::fabs(q[i]) > std::fabs(qmax)) {
        qmax = q[i];
        samax = sa[i];
      }
      any = true;
    }
    if (!any || qsum == 0.0) {
      return 0.0;
    }
    const double rcg = qmax / qsum;
    return rcg == 0.0 ? 0.0 : samax / rcg;
  };
  out.push_back(rcs(false));  // RNCS
  out.push_back(rcs(true));   // RPCS

  double tasa = 0.0, tpsa = 0.0;
  for (unsigned int i = 0; i < n; ++i) {
    (std::fabs(q[i]) < 0.2 ? tasa : tpsa) += sa[i];
  }
  out.push_back(tasa);
  out.push_back(tpsa);
  out.push_back(tasa / asa);
  out.push_back(tpsa / asa);
  return out;
}

std::vector<double> calcGravitationalIndex(const ROMol &mol, int confId) {
  std::vector<double> out(4, kNaN);
  if (!mol.getNumConformers()) {
    return out;
  }
  std::vector<RDGeom::Point3D> heavyPts;
  std::unique_ptr<ROMol> heavy = heavyCopy(mol, confId, heavyPts);
  std::vector<RDGeom::Point3D> allPts;
  getCoords(mol, confId, allPts);

  // GRAV/GRAVp use the hydrogen-suppressed graph, GRAVH/GRAVHp the full one.
  auto grav = [](const ROMol &m, const std::vector<RDGeom::Point3D> &pts,
                 bool bondedOnly) {
    const auto n = static_cast<Eigen::Index>(m.getNumAtoms());
    if (n < 2) {
      return 0.0;
    }
    const Eigen::MatrixXd d = distanceMatrix3D(pts);
    std::vector<double> w(n);
    for (Eigen::Index i = 0; i < n; ++i) {
      w[i] = m.getAtomWithIdx(static_cast<unsigned int>(i))->getMass();
    }
    double acc = 0.0;
    for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index j = 0; j < n; ++j) {
        if (i == j) {
          continue;
        }
        if (bondedOnly &&
            !m.getBondBetweenAtoms(static_cast<unsigned int>(i),
                                   static_cast<unsigned int>(j))) {
          continue;
        }
        const double dd = d(i, j);
        if (dd > 0.0) {
          acc += w[i] * w[j] / (dd * dd);
        }
      }
    }
    return 0.5 * acc;
  };

  if (heavy) {
    out[0] = grav(*heavy, heavyPts, false);  // GRAV
    out[2] = grav(*heavy, heavyPts, true);   // GRAVp
  }
  out[1] = grav(mol, allPts, false);  // GRAVH
  out[3] = grav(mol, allPts, true);   // GRAVHp
  return out;
}

std::vector<double> calcGeometricalIndex(const ROMol &mol, int confId) {
  std::vector<double> out(4, kNaN);
  std::vector<RDGeom::Point3D> pts;
  if (!getCoords(mol, confId, pts) || pts.size() < 2) {
    return out;
  }
  const Eigen::MatrixXd d = distanceMatrix3D(pts);
  const double diameter = d.maxCoeff();
  double radius = std::numeric_limits<double>::infinity();
  for (Eigen::Index i = 0; i < d.rows(); ++i) {
    radius = std::min(radius, d.row(i).maxCoeff());
  }
  out[0] = radius;
  out[1] = diameter;
  out[2] = radius > 0.0 ? (diameter - radius) / radius : kNaN;
  out[3] = diameter > 0.0 ? (diameter - radius) / diameter : kNaN;
  return out;
}

std::vector<double> calcCATS3D(const ROMol &mol, int confId) {
  std::vector<RDGeom::Point3D> heavyPts;
  std::unique_ptr<ROMol> heavy = heavyCopy(mol, confId, heavyPts);
  if (!heavy) {
    return std::vector<double>(300, kNaN);
  }
  std::vector<double> edges(21);
  for (size_t i = 0; i < edges.size(); ++i) {
    edges[i] = static_cast<double>(i);
  }
  return catsCore(*heavy, distanceMatrix3D(heavyPts), edges);
}

std::vector<double> calcMatrix3D(const ROMol &mol, int confId) {
  std::vector<RDGeom::Point3D> heavyPts;
  std::unique_ptr<ROMol> heavy = heavyCopy(mol, confId, heavyPts);
  if (!heavy) {
    return std::vector<double>(72, kNaN);
  }
  const Eigen::MatrixXd d = distanceMatrix3D(heavyPts);
  std::vector<double> out;
  out.reserve(72);
  for (const auto &wn : mat3dWeightNames()) {
    const auto n = d.rows();
    Eigen::VectorXd w(n);
    for (Eigen::Index i = 0; i < n; ++i) {
      w(i) = mat3dWeight(heavy->getAtomWithIdx(static_cast<unsigned int>(i)), wn);
    }
    Eigen::MatrixXd M(n, n);
    for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index j = 0; j < n; ++j) {
        M(i, j) = d(i, j) * std::sqrt(std::fabs(w(i) * w(j)));
      }
    }
    const auto f = spectralFunctionals(M);
    out.insert(out.end(), f.begin(), f.end());
  }
  return out;
}

std::vector<double> calcAtomPairs3D(const ROMol &mol, int confId) {
  std::vector<RDGeom::Point3D> heavyPts;
  std::unique_ptr<ROMol> heavy = heavyCopy(mol, confId, heavyPts);
  if (!heavy) {
    return std::vector<double>(63, kNaN);
  }
  const Eigen::MatrixXd d = distanceMatrix3D(heavyPts);
  static const double edges[4] = {0.0, 3.0, 6.0, 9.0};
  std::vector<double> counts(63, 0.0);
  const auto n = static_cast<Eigen::Index>(heavy->getNumAtoms());
  auto pairIndex = [](int a, int b) {
    if (a > b) std::swap(a, b);
    // upper-triangular index over 6 types
    return a * 6 - (a * (a - 1)) / 2 + (b - a);
  };
  for (Eigen::Index i = 0; i < n; ++i) {
    const int ti = apType(heavy->getAtomWithIdx(static_cast<unsigned int>(i))->getAtomicNum());
    for (Eigen::Index j = i + 1; j < n; ++j) {
      const int tj = apType(heavy->getAtomWithIdx(static_cast<unsigned int>(j))->getAtomicNum());
      int bin = -1;
      for (int k = 0; k < 3; ++k) {
        if (d(i, j) >= edges[k] && d(i, j) < edges[k + 1]) {
          bin = k;
          break;
        }
      }
      if (bin >= 0) {
        counts[pairIndex(ti, tj) * 3 + bin] += 1.0;
      }
    }
  }
  return counts;
}

std::vector<double> calcGeomDistProfile(const ROMol &mol, int confId) {
  std::vector<RDGeom::Point3D> heavyPts;
  std::unique_ptr<ROMol> heavy = heavyCopy(mol, confId, heavyPts);
  if (!heavy) {
    return std::vector<double>(20, kNaN);
  }
  const Eigen::MatrixXd g = distanceMatrix3D(heavyPts);
  const double *topo = MolOps::getDistanceMat(*heavy, false, false, false);
  const auto n = static_cast<Eigen::Index>(heavy->getNumAtoms());
  std::vector<double> out;
  out.reserve(20);
  for (int k = 1; k <= 10; ++k) {
    double sum = 0.0, mx = 0.0;
    unsigned int cnt = 0;
    for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index j = i + 1; j < n; ++j) {
        if (static_cast<int>(std::lround(topo[i * n + j])) == k) {
          sum += g(i, j);
          mx = std::max(mx, g(i, j));
          ++cnt;
        }
      }
    }
    out.push_back(cnt ? sum / cnt : 0.0);
    out.push_back(cnt ? mx : 0.0);
  }
  return out;
}

std::vector<double> calcRandicProfile(const ROMol &mol, int confId) {
  std::vector<RDGeom::Point3D> heavyPts;
  std::unique_ptr<ROMol> heavy = heavyCopy(mol, confId, heavyPts);
  if (!heavy) {
    return std::vector<double>(20, kNaN);
  }
  const Eigen::MatrixXd g = distanceMatrix3D(heavyPts);
  const auto n = g.rows();
  std::vector<double> out;
  out.reserve(20);
  const double npairs = 0.5 * static_cast<double>(n) * static_cast<double>(n - 1);
  for (int k = 1; k <= 20; ++k) {
    if (npairs <= 0.0) {
      out.push_back(0.0);
      continue;
    }
    double acc = 0.0;
    for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index j = i + 1; j < n; ++j) {
        acc += std::pow(g(i, j), static_cast<double>(k));
      }
    }
    out.push_back(std::pow(acc / npairs, 1.0 / static_cast<double>(k)));
  }
  return out;
}

// --------------------------------------------------------------------------
// WHALES — Weighted Holistic Atom Localization and Entity Shape
//
// Grisoni, Merk, Consonni, Hiss, Giani Tagliabue, Todeschini & Schneider,
// Nature Communications Chemistry 1:44 (2018). Ported from the authors' own MIT code
// (grisoniFr/scaffold_hopping_whales); a Python port of this logic was verified
// byte-identical to theirs (max|delta| = 0) on a shared conformer.
//
// 🔴 H-DEPLETED. Against a fresh 575-molecule alvaDesc run, moving from H-included to
// heavy-atom-only lifts reconstruction of their block from 0.053 to 0.174 (remoteness),
// 0.244 to 0.678 (isolation) and 0.143 to 0.601 (ratio). On a heavy-atom skeleton a
// planar ring or a linear chain gives a rank-deficient covariance so the Mahalanobis
// distance blows up; adding hydrogens fills out the third dimension and silently
// regularises exactly the cases the descriptor is measuring.
// --------------------------------------------------------------------------
std::vector<double> calcWHALES(const ROMol &mol, int confId) {
  static const int kPct[11] = {0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100};
  std::vector<double> out(33, 0.0);
  if (!mol.getNumConformers()) return std::vector<double>(33, kNaN);

  RWMol work(mol);
  MolOps::removeHs(work);
  const unsigned int n = work.getNumAtoms();
  if (n < 2) return out;

  const Conformer &conf = work.getConformer(confId);
  Eigen::MatrixXd x(n, 3);
  for (unsigned int i = 0; i < n; ++i) {
    const auto &p = conf.getAtomPos(i);
    x(i, 0) = p.x; x(i, 1) = p.y; x(i, 2) = p.z;
  }
  ROMol chg(work);
  computeGasteigerCharges(chg, 12, false);
  std::vector<double> q(n, 0.0);
  double den = 0.0;
  for (unsigned int i = 0; i < n; ++i) {
    double c = 0.0;
    chg.getAtomWithIdx(i)->getPropIfPresent(common_properties::_GasteigerCharge, c);
    q[i] = std::isfinite(c) ? c : 0.0;
    den += std::fabs(q[i]);
  }
  if (den == 0.0) den = std::max<double>(n - 1, 1);

  // locally-centred Mahalanobis: the covariance is re-centred on every atom in turn and
  // weighted by normalised absolute charge (Todeschini et al., Anal Chim Acta 787, 2013)
  Eigen::MatrixXd dist(n, n);
  for (unsigned int j = 0; j < n; ++j) {
    Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
    for (unsigned int s2 = 0; s2 < n; ++s2) {
      Eigen::Vector3d d = x.row(s2) - x.row(j);
      cov += (std::fabs(q[s2]) / den) * (d * d.transpose());
    }
    Eigen::Matrix3d inv = cov.completeOrthogonalDecomposition().pseudoInverse();
    for (unsigned int i = 0; i < n; ++i) {
      Eigen::Vector3d d = x.row(i) - x.row(j);
      dist(i, j) = (d.transpose() * inv * d)(0, 0) / 3.0;
    }
  }

  std::vector<std::vector<double>> col(3);
  for (unsigned int i = 0; i < n; ++i) {
    double rem = 0.0, isol = std::numeric_limits<double>::infinity();
    unsigned int cnt = 0;
    for (unsigned int j = 0; j < n; ++j) {
      if (i == j) continue;
      rem += dist(i, j);                 // row mean
      isol = std::min(isol, dist(j, i)); // column minimum
      ++cnt;
    }
    rem = cnt ? rem / cnt : 0.0;
    if (!std::isfinite(isol)) isol = 0.0;
    const double ratio = rem != 0.0 ? isol / rem : 0.0;
    // apply_sign: negate for negatively charged atoms only, as the reference does
    const double sgn = q[i] < 0 ? -1.0 : 1.0;
    col[0].push_back(rem * sgn);
    col[1].push_back(isol * sgn);
    col[2].push_back(ratio * sgn);
  }
  for (int c = 0; c < 3; ++c) {
    std::vector<double> v;
    for (double t : col[c]) if (std::isfinite(t)) v.push_back(t);
    std::sort(v.begin(), v.end());
    for (int k = 0; k < 11; ++k) {
      double val = 0.0;
      if (!v.empty()) {
        const double pos = kPct[k] / 100.0 * (v.size() - 1);
        const size_t lo = static_cast<size_t>(std::floor(pos));
        const size_t hi = static_cast<size_t>(std::ceil(pos));
        val = v[lo] + (v[hi] - v[lo]) * (pos - lo);   // linear, matching numpy
      }
      out[c * 11 + k] = std::round(val * 1000.0) / 1000.0;   // reference rounds to 3 dp
    }
  }
  return out;
}

// --------------------------------------------------------------------------
// G(X..Y) — sums of geometrical distances between heteroatom pairs (alvaDesc's
// "3D Atom Pairs" block, 36 values).
//
// 🔴 Distinct from calcAtomPairs3D() above, which is 21 atom-type pairs x 3 distance
// bins. The alvaDesc block of that name is the plain distance SUM, per its own
// catalogue: "sum of geometrical distances between X..Y". Reading the G prefix as a
// gravitational index (sum m_i m_j / d^2) scores R^2 0.21.
//
// 🔴 DIRECTLY BONDED PAIRS ARE EXCLUDED (topological distance >= 2). The prose
// definition reads "all the possible combinations", but published values do not include
// bonded pairs: CCSSC and O=P(O)(O)O, whose heteroatoms are all bonded, are both 0, and
// CSSSC gives only the S1..S3 distance (3.264) rather than all three S pairs (7.373).
// Determined empirically. Summing every pair gives median |r| 0.997; excluding bonded
// pairs gives 19/19 populated columns exact, 100.0000% of cells over 4763 molecules.
// --------------------------------------------------------------------------
std::vector<double> calcAtomPairsGeom(const ROMol &mol, int confId) {
  static const int kZ[8] = {7, 8, 16, 15, 9, 17, 35, 53};   // N O S P F Cl Br I
  std::vector<double> out(36, 0.0);
  if (!mol.getNumConformers()) return std::vector<double>(36, kNaN);
  RWMol work(mol);
  MolOps::removeHs(work);
  const unsigned int n = work.getNumAtoms();
  if (n < 2) return out;
  const Conformer &conf = work.getConformer(confId);
  std::vector<std::vector<unsigned int>> byEl(8);
  for (const auto a : work.atoms()) {
    for (int k = 0; k < 8; ++k) {
      if (a->getAtomicNum() == kZ[k]) byEl[k].push_back(a->getIdx());
    }
  }
  auto dist = [&conf](unsigned int i, unsigned int j) {
    const auto &a = conf.getAtomPos(i);
    const auto &b = conf.getAtomPos(j);
    return (a - b).length();
  };
  const double *tm = MolOps::getDistanceMat(work);
  auto bonded = [&tm, n](unsigned int i, unsigned int j) {
    return tm[i * n + j] < 2.0;          // topological distance 1 -> drop the pair
  };
  int col = 0;
  for (int i = 0; i < 8; ++i) {
    for (int j = i; j < 8; ++j, ++col) {
      double s2 = 0.0;
      if (i == j) {
        for (size_t a = 0; a < byEl[i].size(); ++a)
          for (size_t b = a + 1; b < byEl[i].size(); ++b)
            if (!bonded(byEl[i][a], byEl[i][b])) s2 += dist(byEl[i][a], byEl[i][b]);
      } else {
        for (unsigned int a : byEl[i])
          for (unsigned int b : byEl[j])
            if (!bonded(a, b)) s2 += dist(a, b);
      }
      out[col] = s2;
    }
  }
  return out;
}

std::vector<double> calcOsmordred3D(const ROMol &mol, int confId) {
  std::vector<double> out;
  out.reserve(OSMORDRED_3D_NUM_DESCRIPTORS);
  if (!mol.getNumConformers()) {
    return std::vector<double>(OSMORDRED_3D_NUM_DESCRIPTORS, kNaN);
  }
  auto append = [&out](const std::vector<double> &v) {
    out.insert(out.end(), v.begin(), v.end());
  };
  append(calcCPSA(mol, confId));
  append(calcGravitationalIndex(mol, confId));
  append(calcGeometricalIndex(mol, confId));
  append(calcCATS3D(mol, confId));
  append(calcMatrix3D(mol, confId));
  append(calcAtomPairs3D(mol, confId));
  append(calcGeomDistProfile(mol, confId));
  append(calcRandicProfile(mol, confId));
  append(calcWHALES(mol, confId));
  append(calcAtomPairsGeom(mol, confId));
  out.resize(OSMORDRED_3D_NUM_DESCRIPTORS, kNaN);
  return out;
}

std::vector<double> calcOsmordred3DConfAverage(const ROMol &mol) {
  const unsigned int nc = mol.getNumConformers();
  if (nc == 0) {
    return std::vector<double>(OSMORDRED_3D_NUM_DESCRIPTORS, kNaN);
  }
  std::vector<double> acc(OSMORDRED_3D_NUM_DESCRIPTORS, 0.0);
  std::vector<unsigned int> cnt(OSMORDRED_3D_NUM_DESCRIPTORS, 0);
  for (auto it = mol.beginConformers(); it != mol.endConformers(); ++it) {
    const auto v = calcOsmordred3D(mol, static_cast<int>((*it)->getId()));
    for (size_t i = 0; i < v.size(); ++i) {
      if (std::isfinite(v[i])) {
        acc[i] += v[i];
        ++cnt[i];
      }
    }
  }
  for (size_t i = 0; i < acc.size(); ++i) {
    acc[i] = cnt[i] ? acc[i] / cnt[i] : kNaN;
  }
  return acc;
}

std::vector<std::string> getOsmordred3DDescriptorNames() {
  std::vector<std::string> n;
  n.reserve(OSMORDRED_3D_NUM_DESCRIPTORS);

  // CPSA (41) — RNCG/RPCG intentionally excluded, see header.
  for (int v = 1; v <= 5; ++v) {
    const std::string s = std::to_string(v);
    n.push_back("PNSA" + s);
    n.push_back("PPSA" + s);
    n.push_back("DPSA" + s);
    n.push_back("FNSA" + s);
    n.push_back("FPSA" + s);
    n.push_back("WNSA" + s);
    n.push_back("WPSA" + s);
  }
  n.insert(n.end(), {"RNCS", "RPCS", "TASA", "TPSA_cpsa", "RASA", "RPSA"});

  // GRAV (4), GEOM (4)
  n.insert(n.end(), {"GRAV", "GRAVH", "GRAVp", "GRAVHp"});
  n.insert(n.end(), {"GeomRadius", "GeomDiameter", "GeomShapeIndex",
                     "GeomPetitjeanIndex"});

  // CATS3D (300)
  for (int a = 0; a < PPP_N; ++a) {
    for (int b = a; b < PPP_N; ++b) {
      for (int k = 0; k < 20; ++k) {
        char buf[32];
        snprintf(buf, sizeof(buf), "CATS3D_%s%s_%02d", pppShort(a), pppShort(b), k);
        n.emplace_back(buf);
      }
    }
  }

  // MAT3D (72)
  static const char *fn[12] = {"SpAbs", "SpMax", "SpDiam", "SpAD", "SpMAD",
                               "LogEE", "VE1",   "VE2",    "VE3",  "VR1",
                               "VR2",   "VR3"};
  for (const auto &w : mat3dWeightNames()) {
    for (int i = 0; i < 12; ++i) {
      n.push_back(std::string(fn[i]) + "_3D_" + w);
    }
  }

  // AP3D (63)
  for (int a = 0; a < 6; ++a) {
    for (int b = a; b < 6; ++b) {
      for (int k = 0; k < 3; ++k) {
        n.push_back(std::string("AP3D_") + apTypeName(a) + apTypeName(b) + "_" +
                    std::to_string(k));
      }
    }
  }

  // GDIST (20)
  for (int k = 1; k <= 10; ++k) {
    char buf[32];
    snprintf(buf, sizeof(buf), "GDISTmean_%02d", k);
    n.emplace_back(buf);
    snprintf(buf, sizeof(buf), "GDISTmax_%02d", k);
    n.emplace_back(buf);
  }

  // Randic molecular profiles (20)
  for (int k = 1; k <= 20; ++k) {
    char buf[16];
    snprintf(buf, sizeof(buf), "DP%02d", k);
    n.emplace_back(buf);
  }
    {
    static const char *kQ[3] = {"Rem", "Isol", "IR"};
    for (const char *q : kQ) {
      for (int p = 0; p <= 100; p += 10) {
        n.push_back("WHALES" + std::string(p < 10 ? "0" : "") + std::to_string(p) +
                    "_" + q);
      }
    }
    static const char *kEl[8] = {"N", "O", "S", "P", "F", "Cl", "Br", "I"};
    for (int i = 0; i < 8; ++i) {
      for (int j = i; j < 8; ++j) {
        n.push_back(std::string("G(") + kEl[i] + ".." + kEl[j] + ")");
      }
    }
  }
  return n;
}

std::vector<std::vector<double>> calcOsmordred3DBatchFromMols(
    const std::vector<const ROMol *> &mols, int nThreads, bool confAverage) {
  const size_t n = mols.size();
  std::vector<std::vector<double>> results(n);
  const std::vector<double> nanRow(OSMORDRED_3D_NUM_DESCRIPTORS, kNaN);

  auto runOne = [&](size_t i) {
    const ROMol *m = mols[i];
    try {
      results[i] = m ? (confAverage ? calcOsmordred3DConfAverage(*m)
                                    : calcOsmordred3D(*m))
                     : nanRow;
    } catch (...) {
      results[i] = nanRow;
    }
  };

  if (nThreads <= 1 || n < 10) {
    for (size_t i = 0; i < n; ++i) {
      runOne(i);
    }
    return results;
  }

  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  const int nt = std::min<int>(nThreads, static_cast<int>(n));
  for (int t = 0; t < nt; ++t) {
    pool.emplace_back([&]() {
      size_t i;
      while ((i = next.fetch_add(1)) < n) {
        runOne(i);
      }
    });
  }
  for (auto &th : pool) {
    th.join();
  }
  return results;
}

}  // namespace Osmordred3D
}  // namespace Descriptors
}  // namespace RDKit
