// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file V0WithClusters.h
/// \brief The outer V0 class of the first version of the format (o2-sv-study-workflow --full-output before its rename to TrackV0Extended,
/// O2 sv-full-output 74031094c9 / 70fe29c89f, e.g. the 568041 V0 production v2 and its K0s selections), for reading those files only:
/// identical to TrackV0Extended without the MC truth members. The prongs (V0Prong) and clusters are the classes of TrackV0Extended.h,
/// which only added the MC members (ROOT reads the old ones with them left at their defaults). V0Reader converts to TrackV0Extended.

#ifndef O2_ALIGN_V0WITHCLUSTERS_H
#define O2_ALIGN_V0WITHCLUSTERS_H

#ifdef O2ALIGN_OWN_TRACKV0EXTENDED
#include "O2Align/TrackV0Extended.h"
#else
#include "DataFormatsGlobalTracking/TrackV0Extended.h"
#endif

namespace o2::dataformats
{

/// selected V0 with its selection variables
struct V0WithClusters {
  enum Selection : uint8_t {
    K0 = 0x1,           ///< passed the K0s selection
    Lambda = 0x2,       ///< passed the Lambda selection (proton = positive prong)
    AntiLambda = 0x4,   ///< passed the anti-Lambda selection
    PhotonOnly = 0x8,   ///< the V0 finder flagged the candidate as photon only (V0Index::isPhotonOnly)
    Gamma = 0x10,       ///< passed the photon-conversion selection
    BestForLegs = 0x20, ///< best V0 for its tracks: greedy matching over the selected V0s of the TF, each track in at most one, lowest
                        ///< w 60 acos(cosPA) + (1 - w) sqrt(dca) / 3 cm first (w = svFullOutput.legScoreWeight)
    Far = 0x40          ///< selected with the far cuts (svFullOutput.*Far): beyond maxR, both legs without ITS
  };
  enum SampleClass : uint8_t { ClassK0 = 0,
                               ClassLambda = 1,
                               ClassAntiLambda = 2,
                               ClassGamma = 3 };
  V0 v0{};                    ///< the V0 finder's V0 if it sent them (svertexer.createFullV0s), else the study device's refit (DCAFitter with
                              ///< the V0 finder's settings); prongs at the decay vertex
  V0Prong prongPos{};         ///< positive prong with its clusters (gid: the V0 finder's prong ID)
  V0Prong prongNeg{};         ///< negative prong
  float dca = 0.f;            ///< V0::getDCA of the refit (chi2 at the point of closest approach of the prongs, as cut in the V0 finder)
  float cosPA = 0.f;          ///< cosine of the pointing angle to the primary vertex
  float qT = 0.f;             ///< Armenteros qT [GeV]
  float alpha = 0.f;          ///< Armenteros alpha
  float r = 0.f;              ///< transverse decay radius [cm]
  float massK0 = 0.f;         ///< invariant mass as pi+ pi- [GeV]
  float massLambda = 0.f;     ///< as p pi- [GeV]
  float massAntiLambda = 0.f; ///< as pbar pi+ [GeV]
  float massGamma = 0.f;      ///< as e+ e- [GeV]
  float tpcOccBef = 0.f;      ///< TPC clusters before the time of the primary vertex, as tpcOccBef in svStudy.root (0: no occupancy map)
  float tpcOccAft = 0.f;      ///< same after
  uint8_t selection = 0;      ///< Selection bits
  uint8_t sampleClass = 0;    ///< SampleClass of the downsampling (first passed type of K0s, Lambda, anti-Lambda, photon)
  float weight = 1.f;         ///< downsampling weight: V0s of its class (far ones apart: bit Far) and pT bin in the TF / kept ones (1: all kept)
  float pvX = 0.f;            ///< primary vertex the V0 finder assigned [cm]
  float pvY = 0.f;
  float pvZ = 0.f;
  float pvTimeMUS = 0.f;    ///< its time [mus since the TF start]
  float pvTimeErrMUS = 0.f; ///< and the time error
  int pvNContrib = 0;       ///< its number of contributors
  int nCompatPV = 0;        ///< primary vertices of the TF compatible in time with both prongs (TPC-only prong: its TPC time window;
                            ///< else its time +- svFullOutput.pvTimeNSigma errors): 1 = unique, e.g. the z of TPC-only photon legs
                            ///< from the vertex time
  int nPairPV = 1;          ///< primary vertices the V0 finder built this prong pair with (TPC-only prongs: one copy per vertex, shifted
                            ///< in z to its time); only the copy with the largest cosPA is written (this one)
  float cosPA2 = -2.f;      ///< cosPA of the copy with the second-largest cosPA (-2: no other copy)
  int nSharedLeg = 0;       ///< other selected V0s of the TF (any class, before the downsampling) using one of its tracks (stored with each)

  float pvCov[6] = {0.f};               ///< position covariance of the assigned primary vertex [cm^2] (VertexBase order: xx, xy, yy, xz, yz, zz)
  float legDCAxy[2] = {-999.f, -999.f}; ///< DCA of the positive / negative leg to that vertex in the bending plane [cm] (the V0's prong
                                        ///< propagated from the decay vertex, TPC-only legs in z shifted to the vertex time; -999: failed)
  float legDCAz[2] = {-999.f, -999.f};  ///< same along z [cm]
  double evTimeTOF = 0.;                ///< event time of that vertex from its TOF-matched tracks [ps since the TF start]: robust mean of
                                        ///< (TOF signal - expected pion time), the V0's own legs excluded (evTimeTOFN = 0: none)
  float evTimeTOFErr = 0.f;             ///< its error [ps] (spread / sqrt(N))
  int evTimeTOFN = 0;                   ///< TOF tracks used

  const V0Prong& prong(int ip) const { return ip == 0 ? prongPos : prongNeg; } ///< 0: positive, 1: negative (as V0::getProng)
  V0Prong& prong(int ip) { return ip == 0 ? prongPos : prongNeg; }

  // decay-tagged species (no data member: follows from selection and the prong order), e.g. TTree::Draw selections "v0s.isLambda()",
  // "v0s.legPID(0)==4" (protons of Lambda decays)
  static constexpr uint8_t TypeBits = K0 | Lambda | AntiLambda | Gamma;
  bool isK0() const { return (selection & TypeBits) == K0; }                 ///< K0s and no other type (far V0s included: isFar())
  bool isLambda() const { return (selection & TypeBits) == Lambda; }         ///< Lambda and no other type
  bool isAntiLambda() const { return (selection & TypeBits) == AntiLambda; } ///< anti-Lambda and no other type
  bool isGamma() const { return (selection & TypeBits) == Gamma; }           ///< photon conversion and no other type
  bool isFar() const { return selection & Far; }
  bool isBestForLegs() const { return selection & BestForLegs; }
  /// species of prong ip (0 positive, 1 negative) from the decay, as o2::track::PID::ID (0 e, 2 pi, 4 p): K0s pi+ pi-, Lambda p pi-,
  /// anti-Lambda pi+ pbar, photon e+ e-; -1 if not exactly one type bit is set (far V0s in the wide K0s and Lambda windows can have two)
  int legPID(int ip) const
  {
    switch (selection & TypeBits) {
      case K0:
        return o2::track::PID::Pion;
      case Lambda:
        return ip == 0 ? o2::track::PID::Proton : o2::track::PID::Pion;
      case AntiLambda:
        return ip == 0 ? o2::track::PID::Pion : o2::track::PID::Proton;
      case Gamma:
        return o2::track::PID::Electron;
      default:
        return -1;
    }
  }
  ClassDefNV(V0WithClusters, 1);
};

} // namespace o2::dataformats

#endif
