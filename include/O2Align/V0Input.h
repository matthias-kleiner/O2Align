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
/// o2_macros gsi/o2align_v0 step V3, with the reference masses per V0).

#ifndef O2_ALIGN_V0INPUT_H
#define O2_ALIGN_V0INPUT_H

#ifdef O2ALIGN_OWN_V0WITHCLUSTERS
#include "O2Align/V0WithClusters.h"
#else
#include "DataFormatsGlobalTracking/V0WithClusters.h"
#endif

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
  const std::vector<o2::dataformats::V0WithClusters>& getV0s() const { return *mV0s; }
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
  std::vector<o2::dataformats::V0WithClusters>* mV0s = nullptr;
  o2::dataformats::V0sTFInfo* mTFInfo = nullptr;
  std::vector<unsigned int>* mOccMap = nullptr;
  o2::dataformats::TFIDInfo* mTFID = nullptr;
  std::vector<float>* mRefMass = nullptr;
  std::vector<float>* mRefMassErr = nullptr;
  std::vector<int>* mSrcIndex = nullptr;
};

} // namespace o2::alignrs

#endif
