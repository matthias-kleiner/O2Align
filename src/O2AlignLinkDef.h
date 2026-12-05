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
#ifdef __CLING__

#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;

#pragma link C++ class o2::alignrs::DOFSet + ;
#pragma link C++ class o2::alignrs::RigidBodyDOFSet + ;
#pragma link C++ class o2::alignrs::LegendreDOFSet + ;
#pragma link C++ class o2::alignrs::InextensionalDOFSet + ;
#pragma link C++ class o2::alignrs::TPCVDriftDOFSet + ;
#pragma link C++ class o2::alignrs::MeanVertexDOFSet + ;
#pragma link C++ class o2::alignrs::Volume + ;
#pragma link C++ class o2::alignrs::Constraint + ;

#pragma link C++ class o2::alignrs::Label + ;
#pragma link C++ class std::map < int, unsigned int> + ;
#pragma link C++ class std::map < int, std::string> + ;
#pragma link C++ class std::map < std::string, int> + ;

#pragma link C++ class o2::alignrs::Measurement + ;
#pragma link C++ class o2::alignrs::FrameInfoExt + ;
#pragma link C++ class o2::alignrs::FitInfo + ;
#pragma link C++ class o2::alignrs::Track + ;
#pragma link C++ class o2::alignrs::TrackSlopes + ;
#pragma link C++ class o2::alignrs::DbgPoint + ;
#pragma link C++ class std::vector < o2::alignrs::DbgPoint> + ;
#pragma link C++ class o2::alignrs::DbgCosmic + ;
#pragma link C++ class o2::alignrs::DbgTrack + ;

#pragma link C++ class o2::alignrs::TimeSlot + ;
#pragma link C++ class std::vector < o2::alignrs::TimeSlot> + ;
#pragma link C++ class o2::alignrs::TimeSlotsSet + ;
#pragma link C++ class o2::alignrs::ProcessingStats + ;

#pragma link C++ class o2::alignrs::Params + ;
#pragma link C++ class o2::conf::ConfigurableParamHelper < o2::alignrs::Params> + ;
#pragma link C++ class o2::alignrs::TPCMapParams + ;
#pragma link C++ class o2::conf::ConfigurableParamHelper < o2::alignrs::TPCMapParams> + ;

// #pragma link C++ class std::vector < o2::track::TrackParametrization < double>> + ;

#ifdef O2ALIGN_OWN_TRACKV0EXTENDED // v0-ext input format, if the O2 built against lacks it (CMakeLists.txt)
#pragma link C++ class o2::dataformats::V0TPCCluster + ;
#pragma link C++ class std::vector < o2::dataformats::V0TPCCluster> + ;
#pragma link C++ class o2::dataformats::V0ITSCluster + ;
#pragma link C++ class std::vector < o2::dataformats::V0ITSCluster> + ;
#pragma link C++ class o2::dataformats::V0TOFCluster + ;
#pragma link C++ class std::vector < o2::dataformats::V0TOFCluster> + ;
#pragma link C++ class o2::dataformats::V0TRDTracklet + ;
#pragma link C++ class std::vector < o2::dataformats::V0TRDTracklet> + ;
#pragma link C++ class o2::dataformats::V0Prong + ;
#pragma link C++ class o2::dataformats::TrackV0Extended + ;
#pragma link C++ class std::vector < o2::dataformats::TrackV0Extended> + ;
#pragma link C++ class o2::dataformats::V0sTFInfo + ;
#endif
// the outer class of the first format version (O2Align/V0WithClusters.h), for reading the older files
#pragma link C++ class o2::dataformats::V0WithClusters + ;
#pragma link C++ class std::vector < o2::dataformats::V0WithClusters> + ;

#endif
