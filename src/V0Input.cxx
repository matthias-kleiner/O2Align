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

#include "O2Align/V0Input.h"

#include <fstream>
#include <TFile.h>
#include <TTree.h>
#include "CommonDataFormat/TFIDInfo.h"
#include "Framework/Logger.h"

namespace o2::alignrs
{

V0Reader::V0Reader() = default;

V0Reader::~V0Reader()
{
  if (mTree) { // the branch objects are owned by the reader
    mTree->ResetBranchAddresses();
  }
  delete mV0s;
  delete mTFInfo;
  delete mOccMap;
  delete mTFID;
  delete mRefMass;
  delete mRefMassErr;
  delete mSrcIndex;
}

std::vector<std::string> V0Reader::inputFiles(const std::string& spec)
{
  std::vector<std::string> files;
  if (spec.ends_with(".txt")) {
    std::ifstream list(spec);
    if (!list) {
      LOGP(fatal, "v0-ext: cannot open the file list {}", spec);
    }
    for (std::string line; std::getline(list, line);) {
      if (!line.empty() && line[0] != '#') {
        files.push_back(line);
      }
    }
    return files;
  }
  for (size_t start = 0; start <= spec.size();) {
    const size_t end = std::min(spec.find(',', start), spec.size());
    if (end > start) {
      files.push_back(spec.substr(start, end - start));
    }
    start = end + 1;
  }
  return files;
}

bool V0Reader::open(const std::string& file)
{
  if (mTree) {
    mTree->ResetBranchAddresses();
  }
  mTree = nullptr;
  mFile.reset(TFile::Open(file.c_str()));
  if (!mFile || mFile->IsZombie()) {
    LOGP(error, "v0-ext: cannot open {}", file);
    return false;
  }
  mTree = mFile->Get<TTree>("v0sFull");
  if (!mTree) {
    LOGP(error, "v0-ext: no tree v0sFull in {}", file);
    return false;
  }
  mTree->SetBranchAddress("v0s", &mV0s);
  mTree->SetBranchAddress("tfInfo", &mTFInfo);
  mTree->SetBranchAddress("tpcOccMap", &mOccMap);
  mTree->SetBranchAddress("tfID", &mTFID);
  const bool sel = mTree->GetBranch("refMass") != nullptr; // the V3 selection: reference masses per V0
  if (sel) {
    mTree->SetBranchAddress("refMass", &mRefMass);
    mTree->SetBranchAddress("refMassErr", &mRefMassErr);
    mTree->SetBranchAddress("srcIndex", &mSrcIndex);
  }
  LOGP(info, "v0-ext: {} with {} TFs{}", file, mTree->GetEntries(), sel ? " (selection with the reference masses)" : "");
  return true;
}

long V0Reader::getEntries() const { return mTree ? mTree->GetEntries() : 0; }

bool V0Reader::readTimeFrame(long entry)
{
  return mTree && entry < mTree->GetEntries() && mTree->GetEntry(entry) > 0;
}

} // namespace o2::alignrs
