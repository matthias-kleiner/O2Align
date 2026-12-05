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

/// \file V0Input.h
/// \brief v0-ext input (--v0-full-infile): the V0s with the raw clusters of their prongs written by o2-sv-study-workflow --full-output
/// (o2_v0s_full.root, tree v0sFull, one entry per TF), or a filtered copy of it in the same format (e.g. the K0s selection of
/// o2_macros gsi/o2align_v0 step V3, with the reference masses per V0). Format TrackV0Extended.h (with MC truth on MC input), or its
/// first version V0WithClusters (read and converted to TrackV0Extended).

#ifndef O2_ALIGN_V0INPUT_H
#define O2_ALIGN_V0INPUT_H

#include "O2Align/V0WithClusters.h" // includes TrackV0Extended.h (O2's or O2Align's copy)

#include <memory>
#include <string>
#include <vector>

class TFile;
class TTree;

namespace o2::dataformats
{
struct TFIDInfo;
}

namespace o2::alignrs
{

/// Reader of one v0-ext file: per TF the V0s, the TPC transformation info, the TPC occupancy map, the TF ID and, if the file has them
/// (V3 selection), per V0 the reference mass and its error and the index of the V0 in the production file.
class V0Reader
{
 public:
  V0Reader();
  ~V0Reader();
  /// the files of the option: comma-separated, or a .txt file with one per line
  static std::vector<std::string> inputFiles(const std::string& spec);
  bool open(const std::string& file);
  long getEntries() const;
  bool readTimeFrame(long entry);
  const std::vector<o2::dataformats::TrackV0Extended>& getV0s() const { return mV0s; }
  /// the file is of the first format version (V0WithClusters: no MC truth; TPC-only prongs' track shifted to the vertex time)
  bool isOldFormat() const { return mOld != nullptr; }
  const o2::dataformats::V0sTFInfo& getTFInfo() const { return *mTFInfo; }
  const std::vector<unsigned int>& getOccupancyMap() const { return *mOccMap; }
  const o2::dataformats::TFIDInfo& getTFID() const { return *mTFID; }
  bool hasRefMass() const { return mRefMass != nullptr; }
  float getRefMass(size_t iv) const { return mRefMass && iv < mRefMass->size() ? (*mRefMass)[iv] : -1.f; }
  float getRefMassErr(size_t iv) const { return mRefMassErr && iv < mRefMassErr->size() ? (*mRefMassErr)[iv] : -1.f; }
  int getSrcIndex(size_t iv) const { return mSrcIndex && iv < mSrcIndex->size() ? (*mSrcIndex)[iv] : static_cast<int>(iv); }

 private:
  std::unique_ptr<TFile> mFile;
  TTree* mTree = nullptr;
  std::vector<o2::dataformats::TrackV0Extended> mV0s;              // the V0s of the TF (converted if the file is of the old format)
  std::vector<o2::dataformats::TrackV0Extended>* mNew = nullptr;   // branch object, format TrackV0Extended
  std::vector<o2::dataformats::V0WithClusters>* mOld = nullptr;    // branch object, format V0WithClusters
  o2::dataformats::V0sTFInfo* mTFInfo = nullptr;
  std::vector<unsigned int>* mOccMap = nullptr;
  o2::dataformats::TFIDInfo* mTFID = nullptr;
  std::vector<float>* mRefMass = nullptr;
  std::vector<float>* mRefMassErr = nullptr;
  std::vector<int>* mSrcIndex = nullptr;
};

} // namespace o2::alignrs

#endif
