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

#include <cmath>
#include <chrono>
#include <filesystem>
#include <format>
#include <set>
#include <fstream>
#include <algorithm>
#include <limits>
#include <sstream>
#include <optional>
#include <random>
#include <functional>
#include <memory>
#include <tuple>
// #undef WITH_OPENMP // for testing without OpenMP
#ifdef WITH_OPENMP
#include <omp.h>
#endif

#include <Eigen/Dense>
#include <GblTrajectory.h>
#include <GblData.h>
#include <GblPoint.h>
#include <GblMeasurement.h>
#include <Mille/MilleFactory.h>
#include <nlohmann/json.hpp>
#include <boost/interprocess/sync/named_semaphore.hpp>
#include <TFile.h>
#include <TMethodCall.h>
#include <TROOT.h>
#include <TString.h>
#include <TSystem.h>

#include "Headers/DataHeader.h"
#include "Framework/CCDBParamSpec.h"
#include "Framework/ConfigParamRegistry.h"
#include "Framework/DataProcessorSpec.h"
#include "Framework/Task.h"
#include "Framework/TimingInfo.h"
#include "Framework/DeviceSpec.h"
#include "ITSBase/GeometryTGeo.h"
#include "DataFormatsGlobalTracking/RecoContainer.h"
#include "DataFormatsGlobalTracking/TrackCosmicsExtended.h"
#include "CommonDataFormat/TFIDInfo.h"
#include "DetectorsCommonDataFormats/DetID.h"
#include "DetectorsBase/Propagator.h"
#include "DetectorsBase/GRPGeomHelper.h"
#include "DetectorsBase/GeometryManager.h"
#include "DataFormatsCalibration/MeanVertexObject.h"
#include "DetectorsVertexing/PVertexer.h"
#include "ReconstructionDataFormats/PrimaryVertex.h"
#include "CommonConstants/MathConstants.h"
#include "CommonConstants/PhysicsConstants.h"
#include "ReconstructionDataFormats/VtxTrackIndex.h"
#include "Steer/MCKinematicsReader.h"
#include "CommonUtils/TreeStreamRedirector.h"
#include "CommonUtils/StringUtils.h"
#include "ReconstructionDataFormats/VtxTrackRef.h"
#include "ITS3Reconstruction/TopologyDictionary.h"
#include "DataFormatsITSMFT/TopologyDictionary.h"
#include "MathUtils/Utils.h"
#include "ITStracking/IOUtils.h"
#include "ITSMFTTracking/MathUtils.h"
#include "ITS3Reconstruction/IOUtils.h"
#include "ITSMFTReconstruction/ChipMappingITS.h"
#include "TPCCalibration/VDriftHelper.h"
#include "TPCBase/ParameterElectronics.h"
#include "TPCFastTransformPOD.h"
#include "DataFormatsParameters/GRPECSObject.h"
#include "O2Align/V0Input.h"
#include "O2Align/G4Eloss.h"
#include "TPCReconstruction/TPCFastTransformHelperO2.h"
#include "GPUO2ExternalUser.h"
#include "GPUO2InterfaceUtils.h"
#include "GPUParam.h"
#include "O2Align/TrackFit.h"
#include "O2Align/AlignmentSpec.h"
#include "O2Align/Params.h"
#include "O2Align/AlignmentTypes.h"
#include "O2Align/ProcessingStats.h"
#include "O2Align/Volume.h"
#include "O2Align/WeakModes.h"
#include "O2Align/MisalignmentUtils.h"
#include "O2Align/AlignmentDbg.h"
#include "O2Align/SensorITS.h"
#include "O2Align/DetectorITS.h"
#include "O2Align/DetectorPVT.h"
#include "O2Align/DetectorTPC.h"
#include "O2Align/TPCMap.h"
#include "O2Align/TPCClusterCorrections.h"
#include "O2Align/ResidualReader.h"
#include "DataFormatsTPC/Constants.h"
#include "O2Align/DetectorTRD.h"
#include "O2Align/DetectorTOF.h"

namespace o2::alignrs
{
using namespace o2::framework;
using DetID = o2::detectors::DetID;
using DataRequest = o2::globaltracking::DataRequest;
using PVertex = o2::dataformats::PrimaryVertex;
using V2TRef = o2::dataformats::VtxTrackRef;
using VTIndex = o2::dataformats::VtxTrackIndex;
using GTrackID = o2::dataformats::GlobalTrackID;
using GlobalIDSet = std::array<GTrackID, GTrackID::NSources>;
using TrackD = o2::track::TrackParCovD;
using ClusterD = o2::BaseCluster<double>;
using ClusterF = o2::BaseCluster<float>;

namespace
{
DerivativeContext makeDerivativeContext(const FrameInfoExt& frame, const TrackD& trk)
{
  const auto slopes = TrackSlopes::computeTrackSlopes(trk.getSnp(), trk.getTgl());
  const bool isITS3 = o2::its3::constants::detID::isDetITS3(frame.cluster.getSensorID());
  return {.detID = static_cast<int>(frame.label.det()),
          .volID = static_cast<int>(frame.label.id()),
          .sensorID = isITS3 ? o2::its3::constants::detID::getSensorID(frame.cluster.getSensorID()) : -1,
          .layerID = isITS3 ? o2::its3::constants::detID::getDetID2Layer(frame.cluster.getSensorID()) : -1,
          .measX = frame.x,
          .measAlpha = frame.alpha,
          .measZ = frame.cluster.getZ(),
          .trkY = trk.getY(),
          .trkZ = trk.getZ(),
          .snp = trk.getSnp(),
          .tgl = trk.getTgl(),
          .dydx = slopes.dydx,
          .dzdx = slopes.dzdx};
}

Matrix26 getRigidBodyBaseDerivatives(const DerivativeContext& ctx)
{
  static const RigidBodyDOFSet sRigidBodyBasis;
  Eigen::MatrixXd dyn(2, sRigidBodyBasis.nDOFs());
  sRigidBodyBasis.fillDerivatives(ctx, dyn);
  return dyn;
}

/// d(prediction)/d(rigid-body DOFs of the measurement leaf, in its local frame), thesis A.57-A.58:
/// the base derivative (A.57) is evaluated in the tracking frame wrt rotations about the point
/// (x,0,0) of the measurement plane, then transformed to the local frame of the leaf with the
/// jacobian J_L2T for that pivot.
Matrix26 getLeafRigidBodyDerivatives(const Volume& leaf, const FrameInfoExt& frame, const DerivativeContext& ctx)
{
  // the tracking frame of an ITS3 tile depends on the point, the other sensors have a fixed one
  TGeoHMatrix t2lPoint;
  const TGeoHMatrix* t2l = &leaf.getT2L();
  if (!leaf.hasFixedTrackingFrame()) {
    t2lPoint = leaf.computeT2L(frame.alpha);
    t2l = &t2lPoint;
  }
  const double posTrk[3] = {frame.x, 0., 0.};
  double posLoc[3];
  t2l->LocalToMaster(posTrk, posLoc);
  Matrix66 jacL2T;
  Volume::computeJacobianL2T(*t2l, posLoc, jacL2T);
  return getRigidBodyBaseDerivatives(ctx) * jacL2T;
}

void countDetectorPoints(ProcessingStats& stats, const Track& track)
{
  for (const auto& frame : track.info) {
    if (!frame.isValid() || frame.isVertex()) {
      continue;
    }
    switch (frame.detIdx) {
      case Detector::DetITS:
        if (frame.lr >= 0) {
          ++stats.nITSLrPoints[frame.lr];
          if (frame.isITSOverlap()) {
            ++stats.nITSLrPointsOvl[frame.lr];
          }
        }
        break;
      case Detector::DetTPC:
        ++stats.nTPCPoints;
        break;
      case Detector::DetTRD:
        if (frame.lr >= 0) {
          ++stats.nTRDLrPoints[frame.lr];
        }
        break;
      case Detector::DetTOF:
        ++stats.nTOFPoints;
        break;
      default:
        break;
    }
  }
}

/// precision matrix of a 2D measurement in the tracking frame, accounting for the Y-Z correlation
/// (e.g. the pad tilt of the TRD). Returns false if the covariance is not positive definite.
bool getMeasurementPrecision(const o2::BaseCluster<float>& cluster, Eigen::Matrix2d& prec)
{
  Eigen::Matrix2d cov;
  cov << cluster.getSigmaY2(), cluster.getSigmaYZ(), cluster.getSigmaYZ(), cluster.getSigmaZ2();
  if (cov(0, 0) <= 0. || cov.determinant() <= 0.) {
    return false;
  }
  prec = cov.inverse();
  return true;
}

/// per-thread TGeo navigators (GeometryManager::setMaxThreads) exist only in newer O2 builds; with an older one the material
/// queries keep sharing one navigator (the laptop o2align-cosmext and the GSI o2_9_11_26 builds predate it)
template <typename G>
void setGeoMaxThreads(int n)
{
  if constexpr (requires { G::setMaxThreads(n); }) {
    G::setMaxThreads(n);
  } else {
    LOGP(warn, "GeometryManager::setMaxThreads is not available in this O2 build: TGeo material queries share one navigator");
  }
}

/// two frames at the same position (same alpha and X, e.g. with the ideal TPC map the clusters of one pad row on both sides of
/// the central electrode, in the mirror sectors s and s+18): the 2nd is a further measurement on the GBL point of the 1st
bool isSamePosition(double x1, double alpha1, double x2, double alpha2)
{
  constexpr double SamePointDX = 1e-5;
  constexpr double SamePointDAlpha = 1e-6;
  return std::abs(x1 - x2) < SamePointDX && std::abs(std::remainder(alpha1 - alpha2, o2::constants::math::TwoPI)) < SamePointDAlpha;
}

/// precision of the multiple-scattering kinks of the GBL local slopes, which are the ALICE (snp, tgl):
/// a scattering angle theta0 in each of the two orthogonal directions transverse to the track gives
/// var(snp) = theta0^2 (1-snp^2)(1+tgl^2) and var(tgl) = theta0^2 (1+tgl^2)^2, as in the material
/// correction of the KF (TrackParCov::correctForMaterial)
Eigen::Vector2d getScatteringPrecision(const TrackD& trk, double theta0)
{
  const double theta2 = theta0 * theta0, snp = trk.getSnp(), tgl2 = trk.getTgl() * trk.getTgl();
  return {1. / (theta2 * (1. - snp * snp) * (1. + tgl2)), 1. / (theta2 * (1. + tgl2) * (1. + tgl2))};
}

/// multiple scattering angle of a step with the thickness x2x0, see Params::msLogX2X0
/// Highland, PDG form (12-07, as O2 PR #16300): 13.6 MeV / (beta p) |z| sqrt(x/X0) (1 + 0.038 ln(x' z^2 / beta^2)), x' = the x/X0 of the
/// logarithmic term from logX2X0 (Params::msLogX2X0 or the whole path) and minLogX2X0 (Params::msLogMinX2X0)
float getMSAngle(const TrackD& trk, double x2x0, double logX2X0, double minLogX2X0)
{
  if (x2x0 <= 0.) {
    return 0.f;
  }
  const double mass = trk.getPID().getMass();
  const double p = trk.getP(); // momentum, not rigidity
  const double z = std::max(1, trk.getAbsCharge());
  const double energy = std::hypot(mass, p);
  const double beta2 = p * p / (energy * energy);
  double logTerm = 1.;
  if (logX2X0 >= 0.) {
    const double xLog = logX2X0 > 0. ? logX2X0 : std::max(x2x0, minLogX2X0);
    logTerm = std::max(0., 1. + 0.038 * std::log(std::max(xLog, 1e-6) * z * z / beta2));
  }
  return static_cast<float>(0.0136 * z * std::sqrt(x2x0) * logTerm * energy / (p * p));
}

/// reorder the ALICE (Y,Z,Snp,Tgl,Q/Pt) transport jacobian to the GBL (Q/Pt,Snp,Tgl,Y,Z) convention
gbl::Matrix5d toGBLOrder(const gbl::Matrix5d& jacALICE)
{
  constexpr int perm[5] = {4, 2, 3, 0, 1};
  gbl::Matrix5d jacGBL;
  for (int i = 0; i < 5; i++) {
    for (int j = 0; j < 5; j++) {
      jacGBL(i, j) = jacALICE(perm[i], perm[j]);
    }
  }
  return jacGBL;
}

/// d(q/p)/d(q/pt) and d(q/p)/d(tgl) at the state (q2pt, tgl), q/p = q/pt / sqrt(1 + tgl^2)
std::pair<double, double> getQPDerivatives(double q2pt, double tgl)
{
  const double s = 1. + tgl * tgl, a = 1. / std::sqrt(s);
  return {a, -q2pt * tgl * a / s};
}

/// GBL jacobian (GBL order) with q/p instead of q/pt as the curvature parameter: D(to) J D(from)^-1,
/// D = d(q/p, snp, tgl, Y, Z) / d(q/pt, snp, tgl, Y, Z) evaluated at the reference states at both ends of the step
gbl::Matrix5d toCurvQP(const gbl::Matrix5d& jacGBL, const TrackD& from, const TrackD& to)
{
  gbl::Matrix5d dTo = gbl::Matrix5d::Identity(), dFromInv = gbl::Matrix5d::Identity();
  const auto [aTo, bTo] = getQPDerivatives(to.getQ2Pt(), to.getTgl());
  dTo(0, 0) = aTo;
  dTo(0, 2) = bTo;
  const auto [aFrom, bFrom] = getQPDerivatives(from.getQ2Pt(), from.getTgl());
  dFromInv(0, 0) = 1. / aFrom;
  dFromInv(0, 2) = -bFrom / aFrom;
  return dTo * jacGBL * dFromInv;
}

/// the fitted correction of q/pt from that of the GBL curvature parameter q/p and of tgl, at the reference state (q2pt, tgl)
double toQ2PtCorrection(double dqp, double dtgl, double q2pt, double tgl)
{
  const auto [a, b] = getQPDerivatives(q2pt, tgl);
  return (dqp - b * dtgl) / a;
}

/// Kinematics of a V0 prong at the decay vertex in the local parameters of the GBL fit (q/p, snp, tgl) in the tracking frame alpha
struct V0LegState {
  double qp = 0., snp = 0., tgl = 0., alpha = 0., mass = 0.;
  V0LegState() = default;
  V0LegState(const TrackD& trk, double alphaFrame) : qp(trk.getQ2Pt() / std::sqrt(1. + trk.getTgl() * trk.getTgl())), snp(trk.getSnp()), tgl(trk.getTgl()), alpha(alphaFrame), mass(trk.getPID().getMass()) {}
  double& par(int k) { return k == 0 ? qp : (k == 1 ? snp : tgl); }
  Eigen::Vector4d momentum() const // px, py, pz (lab), energy
  {
    const double p = 1. / std::abs(qp), pt = p / std::sqrt(1. + tgl * tgl), csp = std::sqrt((1. - snp) * (1. + snp));
    const double ca = std::cos(alpha), sa = std::sin(alpha);
    return {pt * (csp * ca - snp * sa), pt * (csp * sa + snp * ca), pt * tgl, std::hypot(p, mass)};
  }
};

double v0Mass(const std::array<V0LegState, 2>& legs)
{
  const Eigen::Vector4d sum = legs[0].momentum() + legs[1].momentum();
  return std::sqrt(std::max(0., sum[3] * sum[3] - sum.head<3>().squaredNorm()));
}

/// d(mass) / d(decay vertex, q/p, snp, tgl of prong 0, the same of prong 1); the mass does not depend on the position
Eigen::RowVectorXd v0MassDerivatives(const std::array<V0LegState, 2>& legs)
{
  Eigen::RowVectorXd der = Eigen::RowVectorXd::Zero(9);
  for (int i = 0; i < 2; ++i) {
    for (int k = 0; k < 3; ++k) {
      auto plus = legs, minus = legs;
      const double h = k == 0 ? 1e-4 * std::abs(legs[i].qp) : 1e-5;
      plus[i].par(k) += h;
      minus[i].par(k) -= h;
      der[3 + 3 * i + k] = (v0Mass(plus) - v0Mass(minus)) / (2. * h);
    }
  }
  return der;
}

/// PDG mass [GeV] of the V0 hypothesis of the selection
double v0PDGMass(const o2::dataformats::TrackV0Extended& v0)
{
  using V0T = o2::dataformats::TrackV0Extended;
  switch (v0.selection & V0T::TypeBits) {
    case V0T::K0:
      return o2::constants::physics::MassK0Short;
    case V0T::Lambda:
    case V0T::AntiLambda:
      return o2::constants::physics::MassLambda0;
    default:
      return 0.;
  }
}

/// TPC side of a V0: 0 A, 1 C (all TPC clusters of both prongs), 2 both sides or no TPC clusters
int v0TPCSide(const o2::dataformats::TrackV0Extended& v0)
{
  bool onSide[2] = {false, false};
  for (int ip = 0; ip < 2; ++ip) {
    for (const auto& cl : v0.prong(ip).clTPC) {
      onSide[cl.sector < o2::constants::math::NSectors ? 0 : 1] = true;
    }
  }
  return onSide[0] == onSide[1] ? 2 : (onSide[0] ? 0 : 1);
}

/// a residual track crossing the central electrode: TPC clusters not flagged by validateTrack in an A-side (0-17) and a C-side (18-35) sector
bool crossesCentralElectrode(const ResidualTrack& trk)
{
  bool sideA = false, sideC = false;
  for (const auto& c : trk.tpc) {
    if (!c.rejected) {
      (c.sector < o2::tpc::constants::MAXSECTOR / 2 ? sideA : sideC) = true;
    }
  }
  return sideA && sideC;
}
} // namespace

class AlignmentSpec final : public Task
{
 public:
  /// statistics of the GBL trajectories construction and fit
  struct GBLStat {
    int failedProp{0};       // tracks lost on the propagation between the points
    int construct{0};        // trajectories which could not be constructed
    int fit{0};              // successfully fitted trajectories
    int fitFail{0};          // failed fits
    int chi2Rej{0};          // fits rejected by the chi2/ndf cut
    double chi2Sum{0};       // sum of the chi2 of the accepted fits
    double lostWeightSum{0}; // sum of the lost weights of the accepted fits
    int ndfSum{0};           // sum of the ndf of the accepted fits
    int lastMSLost{0};       // trajectories whose step to the last point could not be split: its material is not accounted
    int msExtra{0};          // steps given the extra scattering of Params::msExtraX2X0
    int msGrouped{0};        // points whose scatterer was carried on to a later point (Params::minScatX2X0)
    int nPathX2X0{0};        // Params::msLogWholePath: trajectories and the sum of their x/X0
    double pathX2X0Sum{0};
    void print(const std::string& prefix) const
    {
      LOGP(info, "\t{} GBL SUMMARY: fitted {}, constr.failed {}, fit failed {}, chi2Ndf rej {}, prop.failed {} GBL Chi2/Ndf = {:.3f}, LostWeight = {:.3f}, last-step MS lost {}, MS-extra steps {}, MS carried on {}",
           prefix, fit, construct, fitFail, chi2Rej, failedProp, ndfSum ? chi2Sum / ndfSum : -1., lostWeightSum, lastMSLost, msExtra, msGrouped);
      if (nPathX2X0) {
        LOGP(info, "\t{} scattering with the logarithmic term of the whole path: mean x/X0 {:.4f} ({} trajectories)", prefix, pathX2X0Sum / nPathX2X0, nPathX2X0);
      }
    }
  };

  ~AlignmentSpec() final = default;
  AlignmentSpec(const AlignmentSpec&) = delete;
  AlignmentSpec(AlignmentSpec&&) = delete;
  AlignmentSpec& operator=(const AlignmentSpec&) = delete;
  AlignmentSpec& operator=(AlignmentSpec&&) = delete;
  AlignmentSpec(std::shared_ptr<DataRequest> dr, std::shared_ptr<o2::base::GRPGeomRequest> gr, GTrackID::mask_t src, DetID::mask_t dmask, std::vector<DetID::mask_t> detCombinations, bool cosmicsExt, bool residualExt, bool useMC, bool withITS3, o2::alignrs::OutputEnum out, std::string v0Files)
    : mDataRequest(dr), mGGCCDBRequest(gr), mTracksSrcMask(src), mDetCombinations(std::move(detCombinations)), mObligatoryDets(dmask), mCosmicsExt(cosmicsExt), mResidualExt(residualExt), mV0Ext(!v0Files.empty()), mV0Files(std::move(v0Files)), mUseMC(useMC), mIsITS3(withITS3), mOutOpt(out)
  {
    for (const auto& combination : mDetCombinations) { // the detectors present in every accepted combination
      mObligatoryDets &= combination;
    }
    if (dmask[DetID::ITS]) {
      mITS = std::make_unique<DetectorITS>(withITS3);
      mDetectors.push_back(mITS.get());
    }
    if (dmask[DetID::TPC]) {
      mTPC = std::make_unique<DetectorTPC>();
      mDetectors.push_back(mTPC.get());
    }
    if (dmask[DetID::TRD]) {
      mTRD = std::make_unique<DetectorTRD>();
      mDetectors.push_back(mTRD.get());
    }
    if (dmask[DetID::TOF]) {
      mTOF = std::make_unique<DetectorTOF>();
      mDetectors.push_back(mTOF.get());
    }
    mPVT = std::make_unique<DetectorPVT>(); // virtual, always created: it has no data of its own
    mDetectors.push_back(mPVT.get());
  }

  void init(InitContext& ic) final;
  void run(ProcessingContext& pc) final;
  void endOfStream(EndOfStreamContext& ec) final;
  void finaliseCCDB(ConcreteDataMatcher& matcher, void* obj) final;
  void process();
  void processCosmicExt(); // cosmic TrackCosmicsExtended input
  void processV0Ext();     // v0-ext input: the prongs of the V0s with their raw clusters (--v0-full-infile)
  bool prepareV0Leg(const o2::dataformats::TrackV0Extended& v0, int ip, Track& resTrack, int* why = nullptr);

  // v0-ext, v0FitMode > 0: result of the GBL fit of a V0 with both prongs from a common decay vertex
  struct V0Fit {
    int status = 0;                    // 0 no common vertex on both prongs, 1 GBL points or fit failed, 2 chi2 cut, 3 mass pull cut, 4 accepted
    float mass = -1.f, massErr = -1.f; // unconstrained mass at the decay vertex and its error from the GBL covariance [GeV]
    float refMass = -1.f, refMassErr = -1.f;
    float x = 0.f;                     // |p+| - |p-| of the unconstrained fit [GeV]
    float dV[3] = {}, sV[3] = {};      // fitted - input decay vertex and its error [cm]
    FitInfo vertexFit{}, massFit{};    // common vertex only; with the mass measurement
    float leg[6] = {}, legErr[6] = {}; // q/p, snp, tgl of the positive, then of the negative prong at the decay vertex (common vertex only), their errors
    float legMC[6] = {};               // MC input: the truth of the same (momentum at the production of the prong)
    float legAlpha[2] = {};            // tracking frames of these parameters
  };
  struct V0RefMassBand {
    int side = 0;
    float tglMin = 0.f, tglMax = 0.f, phiMin = 0.f, phiMax = 360.f, a = 0.f, c = 0.f, err = 0.f;
  };
  void loadV0RefMasses();
  // reference mass and its error [GeV] of a V0 with the prong momentum difference x; storedRef <= 0: none in the input
  std::pair<double, double> getV0RefMass(double massPDG, int side, double tgl, double phi, double x, float storedRef, float storedErr) const;
  // put the decay vertex in front of the points of the prong, the track state being moved to it
  static bool addDecayVertexPoint(const o2::dataformats::VertexBase& vtx, double covScale, Track& leg);
  bool buildGBLV0(const o2::dataformats::TrackV0Extended& v0, std::array<Track, 2>& legs, int side, float storedRef, float storedErr, std::vector<gbl::GblTrajectory>& gblTraj, V0Fit& out);

 private:
  void updateTimeDependentParams(ProcessingContext& pc);
  void buildHierarchy();

  // fill resTrack with the points of the cosmic and the KF fit of them, the reference state is at the highest point
  bool prepareCosmicTrack(const o2::dataformats::TrackCosmicsExtended& cosm, Track& resTrack);
  bool collectCosmicFrames(const o2::dataformats::TrackCosmicsExtended& cosm, const std::array<const TrackD*, 2>& refLeg, std::array<std::vector<FrameInfoExt>, 2>& frames, DetID::mask_t& contributed, std::string& why);
  bool fitCosmicLegs(Track& resTrack, const TrackD& refDown, int nTop, int nTot, std::string& why, TrackD* bottomState = nullptr);
  bool fitCosmicLegsOnce(Track& resTrack, const TrackD& refDown, int nTop, int nTot, std::string& why, TrackD* bottomState);
  uint64_t mCosmicKFDrops{0}; // TPC points dropped by fitCosmicLegs
  void cleanCosmicITS(const TrackD& refDown, std::array<std::vector<FrameInfoExt>, 2>& frames, DetID::mask_t& contributed);
  bool cleanCosmicTPC(Track& resTrack, const TrackD& refDown, const o2::dataformats::TrackCosmicsExtended& cosm, std::string& why);
  int mLastFailedPropPoint{-1}; // fillGBLPoints: slot of Track::info the failed step was going to
  uint64_t mCosmicCounter{0}; // cosmics which reached the TPC cleaning: id in the "tpccl" debug tree
  bool setCosmicTPCTransformation(float vDrift, float t0); // the TF's drift velocity [cm/time bin], t0 [time bins] of the input
  bool selectStaticTPCMap();
  bool selectDriftNorm();
  double driftNormObjectVD(long tMS) const;
  void initTPCClusterCorrections();
  bool setTPCClusterCorrections();
  void processResidualExt();
  bool prepareResidualTrack(const ResidualTrack& trk, bool useVertex, Track& resTrack);
  bool prepareResidualTrackWithTables(const ResidualTrack& trk, bool useVertex, Track& resTrack);

  // write mp2tree.txt/mp2con.txt/mp2param.txt. statWeighted is forwarded to
  // Volume::writeRigidBodyConstraints: false for the immediate, data-independent write done from
  // init() when stat-weighting was not requested (or could not be, for lack of usable statistics);
  // true for the deferred write done from endOfStream() once this lane's per-volume track counts are
  // accumulated, or for the standalone case once they are loaded back from Params::statInFile.
  void writeMilleSteerFiles(bool statWeighted);

  // load each volume's getDataCounter() from a ProcessingStats ROOT file written by a previous
  // ProcessData run (Params::statFile) -- see Params::statInFile. Returns
  // false (nothing is set) if the file or the object inside it can't be read.
  bool loadVolumeStatistics(const std::string& fname);

  // calculate the transport jacobian for points FROM and TO numerically via ridder's method
  // this assumes the track is already at point FROM and will be extrapolated to TO's x (xTo)
  // method does not modify the original track
  // invertFirst: the track is inverted (TrackParCov::invert, the direction of the motion is reversed) before the propagation,
  // the jacobian then links the parameters in the original and in the inverted parametrisation
  bool getTransportJacobian(const TrackD& track, double xTo, double alphaTo, gbl::Matrix5d& jac, gbl::Matrix5d& err, bool invertFirst = false, int eLossSign = 0);

  // decide whether the step from the current state of `track` to `frame` should get an extra,
  // scatterer-only point inserted at its radius midpoint instead of lumping all crossed material
  // into a single thin scatterer at `frame` (see Params::splitMSThreshold/splitMSStepMinDX).
  // Runs only a cheap, jacobian-free trial propagation; on true, xMid/alphaMid locate the split
  // point in the track's current (pre-step) tracking frame, radius being frame-independent.
  // lastPoint: the step to the last point of the trajectory, which cannot carry a scatterer: split whenever it crosses material, the mid
  // point in the pre-step frame or, if not reachable there, in the frame of `frame`; msFull (if not null) gets the scattering angle of
  // the whole step whenever it is computed. eLossSign: as Propagator signCorr.
  // x/X0 crossed by the track from the ipStart slot (its state must be the one at this slot) to its last valid point
  double getPathX2X0(const Track& resTrack, int ipStart, int eLossSign) const;
  bool needsSplitScatterer(const TrackD& track, const FrameInfoExt& frame, double& xMid, double& alphaMid, bool lastPoint = false, float* msFull = nullptr, int eLossSign = 0) const;

  // refit the primary vertex vtxOrig (reference ivref) with its contributors, each refitted with its
  // own ITS clusters independently of the tracks prepared for the alignment, the result is put to
  // vtxRefit. Only the tracks passing Params::minPtPV and Params::minITSClsPV are used.
  // Returns false if the vertex has too few usable contributors or the refit failed.
  bool refitPV(const PVertex& vtxOrig, int ivref, PVertex& vtxRefit);

  // fill the GBL points of the track frames from the ipStart slot outward
  // mvPriorCovScale > 0: impose on the vertex point, besides the refitted vertex, the mean vertex prior
  // with the luminous region covariance scaled by this factor (per-track PV constraint mode)
  // dbgPoints (if not null): the debug record of every GBL point, in the order of `points`
  bool fillGBLPoints(Track& resTrack, int ipStart, bool skipFirstMeas, std::vector<gbl::GblPoint>& points, std::vector<Volume*>& contributingVolumes, GBLStat& gblStat, double mvPriorCovScale = 0., std::vector<DbgPoint>* dbgPoints = nullptr);

  // fit the constructed trajectory and store it to gblTraj if the Mille data is requested
  // fitDone (if not null) is set if the fit itself succeeded, fitOut is then filled also for the tracks rejected by the chi2 cut
  bool fitGBLTrajectory(gbl::GblTrajectory& traj, float kfChi2Ndf, std::vector<gbl::GblTrajectory>& gblTraj, FitInfo& fitOut, GBLStat& gblStat, bool* fitDone = nullptr);

  // the GBL curvature parameter is q/p with field (GBL keeps its curvature parameter continuous across a scatterer: with q/p a kink in tgl
  // changes q/pt at fixed |p|, as the scattering does); w/o field there is no curvature parameter
  bool useCurvQP() const { return !mFieldOFF; }

  // debug output of the randomly selected tracks (Params::debugTracksFraction)
  bool selectForDebug();
  // complete the debug points with the GBL fit results, the labels of the 1st point being firstLabel (1-based)
  void fillDbgFitResults(gbl::GblTrajectory& traj, unsigned int firstLabel, std::vector<gbl::GblPoint>& points, std::vector<DbgPoint>& dbgPoints, std::array<float, 5>& refCorr) const;
  void writeDbgTrack(const Track& resTrack, bool composed, bool accepted, const FitInfo& fit, std::vector<DbgPoint>&& dbgPoints, const std::array<float, 5>& refCorr);

  // build and fit the GBL trajectory of a single track, accounting its frames from the ipStart slot outward
  bool buildGBLTrack(Track& resTrack, int ipStart, std::vector<gbl::GblTrajectory>& gblTraj, double mvPriorCovScale = 0.);

  // d(local offsets at the vertex point) / d(vertex position) of the track, which is at the same
  // time the derivative of the local position of the mean vertex wrt its global position
  static Eigen::MatrixXd computeVertexTransformation(const Track& resTrack);
  static Eigen::MatrixXd makeZeroFieldInnerTransformation(const Eigen::MatrixXd& vtxTrans, int iTrk, int nTrk);

  // the last measurement added to vtxPoint moves with the mean vertex position and slope (for
  // whichever of the 5 DOFs are free)
  void addMeanVertexDerivatives(const Track& resTrack, gbl::GblPoint& vtxPoint, const Eigen::MatrixXd& trans);
  // impose the prior of the mean interaction point on the vertex point of one track of a collision
  void addMeanVertexPrior(const Track& resTrack, const Eigen::MatrixXd& trans, gbl::GblPoint& vtxPoint, double covScale = 1.);

  // build and fit a single composed GBL trajectory for the selected tracks of one collision,
  // with their common vertex position as parameters shared by all of them
  size_t buildGBLVertex(const std::vector<Track*>& contributors, std::vector<gbl::GblTrajectory>& gblTraj, double mvPriorCovScale = 1.);

  void collectVertexTracks(const V2TRef& trackRef, bool useVertexConstraint, std::unordered_map<GTrackID, bool>& ambigTable, std::vector<Track>& resTracks);
  void refitTracks(std::vector<Track>& resTracks, bool useVertexConstraint);
  bool isAcceptedDetCombination(DetID::mask_t contributing) const;
  bool constrainWithVertex(const PVertex& vtx, int ivref, std::vector<Track>& resTracks, std::vector<std::vector<Track*>>& commonVertexGroups);
  void splitCommonVertexTracks(const std::vector<Track*>& tracks, std::vector<std::vector<Track*>>& commonVertexGroups) const;
  void buildVertexTrajectories(std::vector<Track>& resTracks, bool hasPVConstraint, const std::vector<std::vector<Track*>>& commonVertexGroups, std::vector<gbl::GblTrajectory>& gblTraj);
  void writeMilleRecords(std::vector<gbl::GblTrajectory>& gblTraj);

  /// global (alignment + calibration) derivatives of one measured point, with their labels
  struct PointGlobals {
    std::vector<int> labels;
    Eigen::MatrixXd der;
  };

  // inject the misalignment of mMisalignment into the residual of a measured point: the linear part
  // through the derivatives of the point (globals), the exact ITS3 model, if requested, by its own
  // evaluators. The exact Legendre shift can push a measurement outside of the ITS3 acceptance:
  // false is to discard the track.
  bool applyMisalignment(Eigen::Vector2d& res, const FrameInfoExt& frame, const TrackD& wTrk, GTrackID itsGID, const PointGlobals& globals);
  bool applyExactMisalignment(Eigen::Vector2d& res, const FrameInfoExt& frame, const TrackD& wTrk, GTrackID itsGID, const Volume& halfBarrel, const SensorMisalignment& model);
  // fit result minus the reference run and the injected misalignment, label by label
  std::map<uint32_t, double> subtractInjected(const std::map<uint32_t, double>& fitted) const;
  // sensor-level closure summary of the subtracted result, logged and written to Params::closureOutJson
  void writeClosureReport(const std::map<uint32_t, double>& relative) const;

  // combine the fitted rigid-body corrections with the initial alignment and write them as AlignParam
  // vector, regularized if OutputOpt::Regularize is requested
  void writeAlignParams(const std::map<uint32_t, double>& labelToValue) const;

  PointGlobals buildPointGlobals(const FrameInfoExt& frame, const TrackD& wTrk, std::vector<Volume*>& contributingVolumes);

  // steps of updateTimeDependentParams
  void initOnFirstTF();
  void initVertexer();
  void updateTPCCalibration(ProcessingContext& pc);
  void loadConfigMacro();
  void executeConfigMacro();

  long mTimeStamp{0}; // current TF time stamp in ms
  o2::framework::TimingInfo mTimeInfo;
  o2::alignrs::OutputEnum mOutOpt;
  std::unique_ptr<o2::utils::TreeStreamRedirector> mDBGOut;
  std::mt19937 mDbgRng;                       // selection of the tracks for the debug output
  std::unique_ptr<Mille::MilleRecord> mMille; // Millepede binary, open for the whole run
  bool mIsITS3{true};
  o2::globaltracking::RecoContainer* mRecoData = nullptr;
  std::unique_ptr<steer::MCKinematicsReader> mcReader;
  o2::vertexing::PVertexer mVertexer; // used to refit the PV with the tracks refitted in the current alignment

  std::unique_ptr<DetectorPVT> mPVT; // virtual detector of the mean vertex, owner of its calibration state
  std::unique_ptr<DetectorITS> mITS;
  std::unique_ptr<DetectorTPC> mTPC;
  std::unique_ptr<TPCMap> mTPCMap; // residual of the TPC correction map, if TPCMapParams.grid is set
  std::unique_ptr<DetectorTRD> mTRD;
  std::unique_ptr<DetectorTOF> mTOF;
  std::vector<Detector*> mDetectors; // all created detectors, in the order of the detector index

  o2::gpu::aligned_unique_buffer_ptr<o2::gpu::TPCFastTransformPOD> mCosmicTPCMap; // ideal TPC transformation for cosmics
  DbgCosmic mDbgCosmic;                       // debug record of the cosmic being processed (valid only while it is)
  std::vector<std::tuple<long, long, std::string>> mCosmicMapWindows; // TPCMapParams.cosmicCorrMap given as a list: [tmin, tmax) [ms] -> FT file
  int mCosmicMapWindow = -1;                                          // index of the window whose map is loaded
  uint64_t mCosmicTFNoMap = 0;                                        // TFs skipped: no window of the list contains their time
  std::vector<std::pair<std::array<long, 2>, DetectorTPC::DriftNorm>> mDriftNormWindows; // TPCMapParams.driftNorm: [tmin, tmax) [ms] -> frame
  int mCosmicDriftNormLog = 0;                                        // printouts of the cosmics' drift frame
  uint64_t mDriftNormTFNone = 0;                                      // TFs skipped: driftNorm set, no window of its list contains their time
  std::vector<double> mDriftNormG;                                    // TPCMapParams.driftNorm 7th column g per window (interpolation)
  bool mDriftNormInterp = false;                                      // every window line has g: b follows g(t) inside the windows
  std::vector<std::pair<double, double>> mDriftNormGNodes;            // (window centre [ms], g), ascending
  std::vector<std::array<double, 3>> mDriftNormObjs;                  // "obj" lines: valid from, until [ms], getVDrift; sorted by from
  uint64_t mDriftNormTFRecovered = 0;                                 // residual-ext TFs whose object vD differs from the file's stored one
  uint64_t mDriftNormTFNoObject = 0;                                  // residual-ext TFs outside every object (stored vD kept)
  // map-chain corrections on top of the base map (TPCMapParams.derivativeMap, edgeShape*, centreTable; initTPCClusterCorrections)
  bool mTPCCorrInit = false;
  float mBaseMapIDC = 0.f;                                                          // IDC of the loaded base map (TPCFastTransform::getIDC)
  float mDerivativeIDC = 0.f;                                                       // IDC of the derivative map
  o2::gpu::aligned_unique_buffer_ptr<o2::gpu::TPCFastTransformPOD> mDerivativeMap; // empty: off
  std::unique_ptr<TPCScalerIDC> mScalerIDC;
  std::unique_ptr<TPCEdgeTerm> mEdgeTerm;
  std::unique_ptr<TPCCentreTable> mCentreTable;
  uint64_t mTFNoScaler = 0;  // TFs skipped: the derivative is on, no scaler object covers their time
  int mDerivativeLog = 0;    // printouts of the lumi scale
  std::array<uint64_t, 4> mCosmicsRejected{}; // by the clean selection: no unambiguous TOF pair, near-beam, momentum, TOF vs matcher time (cosm* params)
  std::unique_ptr<o2::gpu::GPUParam> mTPCParam;                                   // TPC cluster error parametrization, field-dependent
  o2::tpc::VDriftHelper mTPCVDriftHelper{};                                       // drift calibration accounted by the correction maps
  std::shared_ptr<DataRequest> mDataRequest;
  std::shared_ptr<o2::base::GRPGeomRequest> mGGCCDBRequest;
  std::unique_ptr<Volume> mHierarchy;   // single tree-hierarchy of all detectors, rooted in a virtual volume
  Volume::SensorMapping mChip2Hiearchy; // global label mapping to leaves in the tree
  ProcessingStats mProcessingStats;
  GBLStat mGBLStatSingle{}; // GBL construction and fit statistics for single tracks
  GBLStat mGBLStatVertex{}; // GBL construction and fit statistics for the vertex trajectories
  bool mFieldOFF{false};    // set per TF
  bool mUseMC{false};
  bool mUsePVConstraint{false}; // use PV as additional constraint in a given track refit  //RSTODO: this should be a per-track decision, not global, should not be datamember
  GTrackID::mask_t mTracksSrcMask;
  std::vector<DetID::mask_t> mDetCombinations; // accepted sets of the detectors contributing to a track (empty: any)
  DetID::mask_t mObligatoryDets;               // detectors entering all mDetCombinations: a track is lost if any of them fails (all detectors if no combinations)
  bool mCosmicsExt{false};                     // read TrackCosmicsExtended instead of the collision data
  bool mResidualExt{false};                    // read the collision tracks from the TPC unbinned residuals (AlignParams.residualFiles), no DPL data input
  bool mV0Ext{false};                          // read the V0s with the raw clusters of their prongs (--v0-full-infile), no DPL data input
  std::string mV0Files{};                      // v0-ext input files: comma-separated or a .txt list
  std::unique_ptr<o2::gpu::GPUParam> mV0ErrorParam; // v0-ext: the reconstruction's TPC cluster error parametrisation (full GPUParam + the TF's occupancy map)
  std::array<uint64_t, 6> mV0Count{};          // v0-ext: V0s read, V0s of the accepted types, legs tried, legs prepared, legs w/o accepted detector combination or failed fit, TFs w/o TPC map
  int mV0OccupancyWarn = 0;
  double mMSLogX2X0 = 0.;                      // x/X0 in the logarithmic term of the scattering angle of the trajectory being filled (getMSAngle)
  std::vector<V0RefMassBand> mV0RefMasses;     // v0-ext: Params::v0RefMassFile
  std::array<uint64_t, 5> mV0FitCount{};       // v0-ext: V0s by V0Fit::status
  uint64_t mV0OuterDrops = 0;                  // v0-ext: inward refits repeated w/o the outermost TPC points beyond the failure
  static constexpr int V0MaxOuterDropRetries = 3; // ... at most so many times per prong,
  static constexpr int V0MaxOuterDropPoints = 10; // ... only if the failure is among the outermost so many points
  uint64_t mResidualTFNoMap = 0;               // residual-ext TFs skipped: no window of the static TPC map list contains their time
  uint64_t mResidualCECross = 0;               // residual-ext tracks dropped as central-electrode crossers (AlignParams.residualRejectCECross)
  ResidualSectorVeto mResidualVeto;            // residual-ext ITS-reference veto (AlignParams.residualVetoFile)
  uint64_t mResidualVetoTFs = 0;               // residual-ext TFs with an active veto range
  uint64_t mResidualVetoed = 0;                // residual-ext tracks dropped by the veto
  std::vector<int> mTrackSources;
  int mNThreads{1};
  std::string mConfMacro{};                    // optional user macro configuring the detectors
  std::unique_ptr<TMethodCall> mUsrConfMethod; // its entry point, loaded by init
  const Params* mParams{nullptr};
  int mLane = 0;
  int mNLanes = 1;
  std::string mMilleOutName{};
  std::optional<MisalignmentConfig> mMisalignment; // injected misalignment, if AlignParams.misAlgJson is given
};

void AlignmentSpec::init(InitContext& ic)
{
  mLane = ic.services().get<const o2::framework::DeviceSpec>().inputTimesliceId;
  mNLanes = ic.services().get<const o2::framework::DeviceSpec>().maxInputTimeslices;
  o2::base::GRPGeomHelper::instance().setRequest(mGGCCDBRequest);
#ifdef WITH_OPENMP
  mNThreads = std::max(1, ic.options().get<int>("nthreads"));
#else
  mNThreads = 1;
  LOGP(warn, "OpenMP is not enabled, the number of threads is forced to 1");
#endif
  if (mOutOpt) {
    LOG(info) << mOutOpt.pstring();
  }
  // the debug trees are created only if there is something to write into them: the tracks selected by
  // debugTracksFraction (gbltrack) or the injected misalignment (mis), see doc/DebugInfo.md
  mParams = &Params::Instance(); // also needed by endOfStream of a lane which gets no TF at all
  const auto& par = *mParams;
  const bool wantDebugOut = par.debugTracksFraction > 0.f || (mOutOpt[o2::alignrs::OutputOpt::MisRes] && !par.misAlgJson.empty());
  // v0-ext closure tree: own file (processV0Ext)
  if (!mOutOpt[o2::alignrs::OutputOpt::MilleRes] && wantDebugOut) {
    const auto dbgOutName = mNLanes > 1 ? fmt::format("debug_alg_{}.root", mLane) : std::string("debug_alg.root");
    mDBGOut = std::make_unique<o2::utils::TreeStreamRedirector>(dbgOutName.c_str(), "recreate");
    mDbgRng.seed(12345 + mLane);
  }
  if (mUseMC) {
    mcReader = std::make_unique<steer::MCKinematicsReader>("collisioncontext.root");
  }
  for (int src = GTrackID::NSources; src--;) { // do this in reverse order to have the most global tracks 1st
    if (mTracksSrcMask[src]) {
      mTrackSources.push_back(src);
    }
  }
  mConfMacro = ic.options().get<std::string>("config-macro");
  if (!mConfMacro.empty() && mConfMacro != "none") {
    loadConfigMacro();
  }
}

// Compile and load the user configuration macro, whose entry point is the function named after the
// macro file. It is executed later, once the hierarchy is built, see executeConfigMacro.
void AlignmentSpec::loadConfigMacro()
{
  if (!std::filesystem::exists(mConfMacro)) {
    LOGP(fatal, "Requested user macro {} does not exist", mConfMacro);
  }
  const std::string tmpMacro = mConfMacro + "+";
  TString cmd = gSystem->GetMakeSharedLib();
  cmd += " -O0 -g -ggdb";
  { // protect the compilation by a semaphore, to avoid clashes between the pipelined devices
    const auto semName = "align_macro_" + std::to_string(std::hash<std::string>{}(mConfMacro)).substr(0, 16);
    std::unique_ptr<boost::interprocess::named_semaphore> sem;
    try {
      sem = std::make_unique<boost::interprocess::named_semaphore>(boost::interprocess::open_or_create_t{}, semName.c_str(), 1);
    } catch (const std::exception& e) {
      LOGP(error, "Exception {} during the compilation semaphore setup of {}", e.what(), tmpMacro);
    }
    if (sem) {
      sem->wait(); // wait until we can enter (no one else there)
    }
    gSystem->SetMakeSharedLib(cmd.Data());
    const auto res = gROOT->LoadMacro(tmpMacro.c_str());
    if (sem) {
      sem->post();
      if (sem->try_wait()) { // nobody else is waiting: remove the semaphore resource
        sem->post();
        sem.reset();
        boost::interprocess::named_semaphore::remove(semName.c_str());
      }
    }
    if (res) {
      LOGP(fatal, "Failed to load the user macro {}", tmpMacro);
    }
  }
  const auto funcName = std::filesystem::path(mConfMacro).stem().native();
  mUsrConfMethod = std::make_unique<TMethodCall>();
  mUsrConfMethod->InitWithPrototype(funcName.c_str(), "std::vector<o2::alignrs::Detector*>*, int");
  if (!mUsrConfMethod->IsValid()) {
    LOGP(fatal, "Did not find {}(std::vector<o2::alignrs::Detector*>*, int) in the user macro {}", funcName, mConfMacro);
  }
}

// Hand the created detectors to the user macro, if any. Called once the hierarchy is built and
// configured, so that the macro has the last word on the setup.
void AlignmentSpec::executeConfigMacro()
{
  if (!mUsrConfMethod) {
    return;
  }
  int dummyPar = 0, ret = -1;
  auto* detectors = &mDetectors;
  const void* args[2] = {&detectors, &dummyPar};
  mUsrConfMethod->Execute(nullptr, args, 2, &ret);
  if (ret != 0) {
    LOGP(fatal, "Execution of the user config macro {} failed with {}", mConfMacro, ret);
  }
}

void AlignmentSpec::run(ProcessingContext& pc)
{
  if (mOutOpt[o2::alignrs::OutputOpt::ProcessData]) { // produce mille data for pede input
    if (mResidualExt) { // no DPL data input: the residual files are read here, all in this single call
      updateTimeDependentParams(pc);
      processResidualExt();
      return;
    }
    if (mV0Ext) { // no DPL data input: the V0 files are read here, all in this single call
      updateTimeDependentParams(pc);
      processV0Ext();
      return;
    }
    o2::globaltracking::RecoContainer recoData;
    mRecoData = &recoData;
    mRecoData->collectData(pc, *mDataRequest); // call this before updateTimeDependentParams() as some calib CCDB objects are fetched there
    updateTimeDependentParams(pc);
    if (mCosmicsExt) {
      processCosmicExt();
    } else {
      process();
    }
    mRecoData = nullptr;
  } else {
    updateTimeDependentParams(pc); // still needed: triggers buildHierarchy() on the first call, sets mFieldOFF/detector timestamps
  }
}

void AlignmentSpec::processCosmicExt()
{
  ++mProcessingStats.nTF;
  const auto cosmTracks = mRecoData->getCosmicExtTracks();
  LOGP(info, "Received {} cosmic tracks", cosmTracks.size());
  std::vector<gbl::GblTrajectory> gblTraj;
  Track resTrack;
  if (mTPC && !setCosmicTPCTransformation(mRecoData->getCosmicExtTFInfo().vDrift, mRecoData->getCosmicExtTFInfo().t0)) {
    LOGP(info, "Cosmics: no TPC correction map for the TF time {} ms, its {} cosmics skipped ({} TFs so far)", mTimeStamp, cosmTracks.size(), mCosmicTFNoMap);
    return;
  }
  for (const auto& cosm : cosmTracks) {
    ++mProcessingStats.nTrc;
    if (!prepareCosmicTrack(cosm, resTrack)) {
      continue;
    }
    if (buildGBLTrack(resTrack, 0, gblTraj)) { // no vertex: the reference is the highest point of the track
      ++mProcessingStats.nTrcNoPVAcc;
    }
    mDbgCosmic.valid = false;
  }
  LOGP(info, "Processing stats: {}", mProcessingStats.asString());
  LOGP(info, "Cosmics selection: rejected without an unambiguous TOF pair {}, near-beam {}, below the momentum cut {}, TOF time off the matcher's {}",
       mCosmicsRejected[0], mCosmicsRejected[1], mCosmicsRejected[2], mCosmicsRejected[3]);
  if (mParams->cosmTPCMaxPropDrops > 0) {
    LOGP(info, "Cosmics KFDROPS: {} TPC points dropped by the KF fit of the legs so far", mCosmicKFDrops);
  }
  if (mTPC && !TPCMapParams::Instance().clusterBiasTable.empty()) {
    LOGP(info, "Cosmics TPC cluster bias: {}", mTPC->getClusterBiasStats());
  }
  if (mTPC && !TPCMapParams::Instance().centreTable.empty()) {
    LOGP(info, "Cosmics TPC centre table: {}", mTPC->getCentreTableStats());
  }
  if (mTFNoScaler) {
    LOGP(info, "Cosmics: {} TFs without a TPC scaler object (derivative map on: skipped)", mTFNoScaler);
  }
  mGBLStatSingle.print("Single-track");
  if (G4ElossTable::instance()) {
    const auto g4c = g4ElossCounts();
    LOGP(info, "G4 energy loss: {} propagation segments from the tables, {} with O2's silicon Bethe-Bloch (a material without a curve)", g4c[1], g4c[0]);
  }
  writeMilleRecords(gblTraj);
}

// Y of the point in the lab frame
static float yLab(const FrameInfoExt& frame)
{
  return frame.x * std::sin(frame.alpha) + frame.cluster.getY() * std::cos(frame.alpha);
}

// Ask the detectors for the points of both legs, the references of the legs being used for the track dependent quantities. A detector
// which has fewer measurements than required is dropped and the collection restarted without it, unless it is obligatory, in which
// case the cosmic is lost (the reason is returned in `why`). `contributed` gets the detectors providing the points.
bool AlignmentSpec::collectCosmicFrames(const o2::dataformats::TrackCosmicsExtended& cosm, const std::array<const TrackD*, 2>& refLeg, std::array<std::vector<FrameInfoExt>, 2>& frames, DetID::mask_t& contributed, std::string& why)
{
  std::vector<bool> disabled(mDetectors.size(), false);
  for (auto* det : mDetectors) {
    if (det->getO2DetID() >= 0) {
      det->prepareCosmic(cosm);
    }
  }
  for (bool repeat = true; repeat;) {
    repeat = false;
    frames[0].clear();
    frames[1].clear();
    contributed.reset();
    for (size_t idet = 0; idet < mDetectors.size() && !repeat; ++idet) {
      auto* det = mDetectors[idet];
      const int detID = det->getO2DetID();
      if (detID < 0 || disabled[idet]) {
        continue;
      }
      int nMeas = 0;
      for (int leg = 0; leg < 2; ++leg) {
        nMeas += det->prepareCosmicLeg(cosm, leg, *refLeg[leg], frames[leg]);
      }
      if (nMeas == 0) { // nothing from this detector
        continue;
      }
      if (nMeas < det->getMinCosmicMeasurements()) {
        if (mObligatoryDets[detID]) {
          why = fmt::format("obligatory {} has {} < {} measurements", det->getDetName(), nMeas, det->getMinCosmicMeasurements());
          return false;
        }
        disabled[idet] = true;
        repeat = true; // start over w/o this detector
        continue;
      }
      contributed.set(detID);
    }
  }
  return true;
}

// KF fit of the ordered points of the cosmic (top leg first, then the bottom one starting at resTrack.invertAt = nTop), the result
// is the state at info[0]. refDown is the reference in the downward parametrisation, used as the seed.
bool AlignmentSpec::fitCosmicLegs(Track& resTrack, const TrackD& refDown, int nTop, int nTot, std::string& why, TrackD* bottomState)
{
  // A TPC point the fit cannot reach or use (large local angle: the points of a leg are ordered in the lab, not along the sector's
  // x) is dropped and the fit repeated, up to cosmTPCMaxPropDrops times, instead of losing the cosmic
  for (int nDrops = 0;; ++nDrops) {
    if (fitCosmicLegsOnce(resTrack, refDown, nTop, nTot, why, bottomState)) {
      return true;
    }
    const int iFail = resTrack.failedFrame;
    if (nDrops >= mParams->cosmTPCMaxPropDrops || iFail < 0 || iFail >= nTot || resTrack.info[iFail].detIdx != Detector::DetTPC) {
      if (mParams->verbose > 2) {
        const bool valid = iFail >= 0 && iFail < nTot;
        LOGP(info, "KFFAIL {} after {} drops at frame {} of {} (nTop {}) det {} x {:.2f} alpha {:.4f} y {:.2f} z {:.2f} road {} | track x {:.2f} alpha {:.4f} snp {:.4f} q2pt {:.5f}", why, nDrops, iFail, nTot, nTop,
             valid ? int(resTrack.info[iFail].detIdx) : -9, valid ? resTrack.info[iFail].x : 0.f, valid ? resTrack.info[iFail].alpha : 0.f, valid ? resTrack.info[iFail].cluster.getY() : 0.f,
             valid ? resTrack.info[iFail].cluster.getZ() : 0.f, valid ? resTrack.info[iFail].isTPCRoad() : false, resTrack.track.getX(), resTrack.track.getAlpha(), resTrack.track.getSnp(), resTrack.track.getQ2Pt());
      }
      return false;
    }
    resTrack.info.erase(resTrack.info.begin() + iFail);
    nTop -= iFail < nTop ? 1 : 0;
    --nTot;
    if (nTop <= 0 || nTop >= nTot) {
      why = "single leg after dropping the unreachable TPC points";
      return false;
    }
    resTrack.invertAt = nTop;
    mDbgCosmic.nPntTop = nTop;
    resTrack.kfFit.chi2 = 0.f;
    ++mCosmicKFDrops;
  }
}

bool AlignmentSpec::fitCosmicLegsOnce(Track& resTrack, const TrackD& refDown, int nTop, int nTot, std::string& why, TrackD* bottomState)
{
  // the bottom leg: outward in the downward parametrisation, then back inward, to its innermost point. The energy loss follows the time
  // order of the muon (it comes from the top): lost along the bottom leg outward, regained going back inward and along the top leg
  // upward (eLossSign of fitTrack; the Propagator's default takes the sign from the direction of x)
  resTrack.track = refDown;
  resTrack.inputPar = refDown;
  if (!resTrack.fitTrack(nTop, nTot - 1, false, true, -1) || !resTrack.fitTrack(nTot - 1, nTop, false, true, +1)) {
    why = "KF fit of the bottom leg failed";
    return false;
  }
  if (bottomState) { // the bottom leg's own estimate at its innermost point (downward parametrisation)
    *bottomState = resTrack.track;
  }
  // the top leg: upward, i.e. outward, to the highest point
  resTrack.track.invert();
  if (!resTrack.fitTrack(nTop - 1, 0, false, false, +1)) {
    why = "KF fit of the top leg failed";
    return false;
  }
  resTrack.kfInnerPar = resTrack.track;
  return true;
}

// Cleaning of the ITS hits of a cosmic by the ITS itself. The hits of both legs are fitted as one track with the KF and GBL (with the
// scattering in the ITS), and the hit with the largest unbiased (leave-one-out) residual is dropped while it is off by more than
// cosmITSCleanMaxResid and cosmITSCleanNSigma of its errors: a reference extrapolated from the TPC is known to ~mm only, the ITS-only
// fit to tens of um. The outer layers (one hit per layer, the best wrt the reference) are cleaned first. In the inner barrel the
// hit closest to the reference is often a wrong one: every candidate found in the road is tried there, layer by layer inward, and the
// one with the smallest unbiased residual wrt the fit of the cleaned hits is added if it is not an outlier. If fewer than
// cosmITSCleanMinPerLeg hits per leg or cosmITSCleanMinPoints in total are left, or the fit fails, the cosmic goes on without the ITS.
void AlignmentSpec::cleanCosmicITS(const TrackD& refDown, std::array<std::vector<FrameInfoExt>, 2>& frames, DetID::mask_t& contributed)
{
  using HitSet = std::array<std::vector<FrameInfoExt>, 2>; // bottom, top
  struct Resid {
    float absRes = 0.f; // the larger of the unbiased |dy|, |dz|
    float excess = 0.f; // same, counting only the coordinates beyond cosmITSCleanNSigma errors
  };
  const auto sameHit = [](const FrameInfoExt& a, const FrameInfoExt& b) {
    return a.x == b.x && a.alpha == b.alpha && a.cluster.getY() == b.cluster.getY() && a.cluster.getZ() == b.cluster.getZ();
  };
  const auto sortLegs = [](HitSet& set) {
    for (auto& leg : set) {
      std::stable_sort(leg.begin(), leg.end(), [](const auto& a, const auto& b) { return yLab(a) > yLab(b); });
    }
  };
  const auto enough = [this](const HitSet& set) {
    const int nTop = static_cast<int>(set[1].size()), nBot = static_cast<int>(set[0].size());
    return nTop >= mParams->cosmITSCleanMinPerLeg && nBot >= mParams->cosmITSCleanMinPerLeg && nTop + nBot >= mParams->cosmITSCleanMinPoints;
  };
  GBLStat stat; // not accounted
  // KF + GBL fit of the set (top leg first), the unbiased residuals of its hits in this order
  const auto fitSet = [&](const HitSet& set, std::vector<Resid>& resid, std::string& why) {
    const int nTop = static_cast<int>(set[1].size()), nTot = nTop + static_cast<int>(set[0].size());
    Track trk;
    trk.info = set[1];
    trk.info.insert(trk.info.end(), set[0].begin(), set[0].end());
    trk.invertAt = nTop;
    trk.kfFit.chi2 = 0.f;
    if (!fitCosmicLegs(trk, refDown, nTop, nTot, why)) {
      return false;
    }
    std::vector<gbl::GblPoint> points;
    std::vector<Volume*> volumes;
    std::vector<DbgPoint> dbg;
    if (!fillGBLPoints(trk, 0, false, points, volumes, stat, 0., &dbg)) {
      why = "GBL points";
      return false;
    }
    gbl::GblTrajectory traj(points, !mFieldOFF);
    double chi2 = NAN, lostWeight = NAN;
    int ndf = 0;
    if (!traj.isValid() || traj.fit(chi2, ndf, lostWeight)) {
      why = "GBL fit";
      return false;
    }
    std::array<float, 5> refCorrUnused{};
    fillDbgFitResults(traj, 1, points, dbg, refCorrUnused);
    resid.clear();
    for (const auto& dp : dbg) { // the measured points are in the order of trk.info, scatterer-only points may be inserted between them
      if (dp.det < 0) {
        continue;
      }
      auto& r = resid.emplace_back();
      if (dp.hasMeas() && dp.sigYUnb > 0.f && dp.sigZUnb > 0.f) {
        const float ry = std::abs(dp.dyUnb), rz = std::abs(dp.dzUnb);
        r.absRes = std::max(ry, rz);
        r.excess = std::max(ry > mParams->cosmITSCleanNSigma * dp.sigYUnb ? ry : 0.f, rz > mParams->cosmITSCleanNSigma * dp.sigZUnb ? rz : 0.f);
      }
    }
    if (static_cast<int>(resid.size()) != nTot) {
      why = "GBL points out of sync";
      return false;
    }
    return true;
  };
  // drop the worst outlier and refit until there is none; false if the set gets too small or a fit fails
  int nDropped = 0;
  float worstLeft = 0.f;
  const auto clean = [&](HitSet& set, std::string& why) {
    std::vector<Resid> resid;
    while (true) {
      if (!enough(set)) {
        why = "too few hits";
        return false;
      }
      if (!fitSet(set, resid, why)) {
        return false;
      }
      const auto worst = std::max_element(resid.begin(), resid.end(), [](const auto& a, const auto& b) { return a.excess < b.excess; });
      if (worst->excess < mParams->cosmITSCleanMaxResid) {
        worstLeft = worst->excess;
        return true;
      }
      const int iWorst = static_cast<int>(worst - resid.begin()), nTop = static_cast<int>(set[1].size());
      if (iWorst < nTop) {
        set[1].erase(set[1].begin() + iWorst);
      } else {
        set[0].erase(set[0].begin() + (iWorst - nTop));
      }
      ++nDropped;
    }
  };

  HitSet best, outer; // the best hit of each layer as provided by the detector; its outer layers
  for (int leg = 0; leg < 2; ++leg) {
    for (const auto& frame : frames[leg]) {
      if (frame.detIdx == Detector::DetITS) {
        best[leg].push_back(frame);
        if (frame.lr >= 3) {
          outer[leg].push_back(frame);
        }
      }
    }
  }
  sortLegs(best);
  sortLegs(outer);
  const int nBefore = static_cast<int>(best[0].size() + best[1].size());
  int nIBTried = 0, nIBAdded = 0;
  std::string why;
  HitSet its;
  bool ok = false;
  if (mITS && enough(outer) && clean(outer, why)) {
    // the inner barrel: per leg and layer the candidate which fits the cleaned hits best, from layer 2 inward
    its = outer;
    std::vector<Resid> resid;
    for (int lr = 2; lr >= 0; --lr) {
      for (int leg = 0; leg < 2; ++leg) {
        const FrameInfoExt* chosen = nullptr;
        float chosenRes = 0.f;
        std::vector<std::array<float, 2>> tried; // unbiased residual and its excess of every candidate: printout
        for (const auto& cand : mITS->getCosmicCandidates(leg)) {
          if (cand.lr != lr) {
            continue;
          }
          ++nIBTried;
          HitSet trial = its;
          trial[leg].push_back(cand);
          sortLegs(trial);
          std::string whyTrial;
          if (!fitSet(trial, resid, whyTrial)) {
            continue;
          }
          const int iLeg = static_cast<int>(std::find_if(trial[leg].begin(), trial[leg].end(), [&](const auto& f) { return sameHit(f, cand); }) - trial[leg].begin());
          const auto& r = resid[leg == 1 ? iLeg : static_cast<int>(trial[1].size()) + iLeg];
          tried.push_back({r.absRes, r.excess});
          if (r.excess < mParams->cosmITSCleanMaxResid && (!chosen || r.absRes < chosenRes)) {
            chosen = &cand;
            chosenRes = r.absRes;
          }
        }
        std::sort(tried.begin(), tried.end());
        if (chosen && mParams->cosmITSCleanIBAmbiguity > 0.f && tried.size() > 1 && tried[1][0] < mParams->cosmITSCleanIBAmbiguity * tried[0][0]) {
          chosen = nullptr; // two candidates fit about equally well
        }
        if (mParams->verbose > 2 && !tried.empty()) {
          LOGP(info, "ITSIB leg {} lr {} candidates {} best {:.5f} excess {:.5f} second {:.5f} chosen {} nSet {} p {:.4f} d0 {:.3f}", leg, lr, tried.size(), tried[0][0], tried[0][1],
               tried.size() > 1 ? tried[1][0] : -1.f, chosen != nullptr, its[0].size() + its[1].size(), refDown.getP(), std::hypot(refDown.getX(), refDown.getY()));
        }
        if (chosen) {
          its[leg].push_back(*chosen);
          sortLegs(its);
          ++nIBAdded;
        }
      }
    }
    ok = clean(its, why); // all together once more
  } else {
    // not enough outer-layer hits to stand alone: the best hits of all layers together
    its = best;
    nDropped = 0;
    ok = clean(its, why);
  }
  const int nAfter = ok ? static_cast<int>(its[0].size() + its[1].size()) : 0;
  if (mParams->verbose > 2) {
    int nIB = 0;
    for (const auto& leg : its) {
      nIB += ok ? static_cast<int>(std::count_if(leg.begin(), leg.end(), [](const auto& f) { return f.lr < 3; })) : 0;
    }
    LOGP(info, "ITSCLEAN before {} after {} dropped {} ok {} why {} top {} bottom {} worstLeft {:.5f} p {:.4f} d0 {:.3f} ibTried {} ibAdded {} ibKept {}", nBefore, nAfter, nDropped, ok,
         ok ? "-" : why, its[1].size(), its[0].size(), worstLeft, refDown.getP(), std::hypot(refDown.getX(), refDown.getY()), nIBTried, nIBAdded, nIB);
  }
  for (int leg = 0; leg < 2; ++leg) {
    std::erase_if(frames[leg], [](const auto& frame) { return frame.detIdx == Detector::DetITS; });
    if (ok) {
      frames[leg].insert(frames[leg].end(), its[leg].begin(), its[leg].end());
    }
  }
  if (!ok) {
    contributed.reset(DetID::ITS);
  }
}

// Let the detectors provide the points of the 2 legs of the cosmic and fit them with KF, as MatchCosmics::refitWinners does: a track
// parametrisation cannot describe the motion in the direction opposite to that of the X axis of the tracking frame, which is the case
// for the points of the top leg if the muon moves downward and vice versa. The reference track (upward, close to the beam line) is
// fitted through the bottom leg inverted (downward, outward through its points and back inward), then it is inverted again and the fit
// is continued upward through the points of the top leg. The result is the state at the highest point of the top leg (info[0]) of
// the upward parametrisation; the points are ordered in Y of the lab frame, top leg first, Track::invertAt is the 1st point of the
// bottom leg. A detector contributes if it gets enough measurements from both legs together; if it is obligatory and has fewer,
// the cosmic is lost, otherwise the detector is dropped. Single-leg cosmics are lost.
bool AlignmentSpec::prepareCosmicTrack(const o2::dataformats::TrackCosmicsExtended& cosm, Track& resTrack)
{
  resTrack = Track{};
  auto reject = [this](const char* why) {
    if (mParams->verbose > 0) {
      LOGP(info, "Cosmic rejected: {}", why);
    }
    return false;
  };
  if (cosm.duplicateOf >= 0) {
    return reject("duplicate");
  }
  const auto tpcOcc = [](const auto& c) { // max of the occupancies before / after the cosmic, < 0 if unknown (not in the older versions of the input class)
    if constexpr (requires { c.tpcOccBef; }) {
      return (c.tpcOccBef < 0.f || c.tpcOccAft < 0.f) ? -1.f : std::max(c.tpcOccBef, c.tpcOccAft);
    } else {
      return -1.f;
    }
  }(cosm);
  if (mParams->cosmRequireTOFPair && (!cosm.hasTOFTime() || (cosm.scoreTOFReversed >= 0.f && cosm.scoreTOFReversed <= cosm.scoreTOFPair))) {
    if (cosm.hasTOFTime() || !(mParams->cosmNoTOFMaxTPCOcc > 0.f && tpcOcc >= 0.f && tpcOcc < mParams->cosmNoTOFMaxTPCOcc &&
          (mParams->cosmNoTOFMaxTimeErr <= 0.f || cosm.cosmic.getTimeMUS().getTimeStampError() < mParams->cosmNoTOFMaxTimeErr))) { // untimed cosmics are accepted at low occupancy
      ++mCosmicsRejected[0];
      return reject("no unambiguous TOF pair");
    }
  }
  if (mParams->cosmMaxDTimeTOF > 0.f && cosm.hasTOFTime() && std::abs(cosm.timeTOFMUS - cosm.cosmic.getTimeMUS().getTimeStamp()) > mParams->cosmMaxDTimeTOF) {
    ++mCosmicsRejected[3];
    return reject("TOF time differs from the matcher's");
  }
  if (mParams->cosmRejectNearBeam && cosm.cosmic.isNearBeam() &&
      !(mParams->cosmNearBeamMaxChi2Match > 0.f && cosm.chi2MatchPolished >= 0.f && cosm.chi2MatchPolished < mParams->cosmNearBeamMaxChi2Match)) {
    ++mCosmicsRejected[1];
    return reject("near-beam pair");
  }
  // the refit at the TOF time, if any, otherwise the matcher's track, both are upward
  const auto& srcTrack = cosm.chi2MatchPolished >= 0.f ? cosm.polished : static_cast<const o2::track::TrackParCov&>(cosm.cosmic);
  if (mParams->cosmMinP > 0.f && !mFieldOFF && srcTrack.getP() < mParams->cosmMinP) {
    ++mCosmicsRejected[2];
    return reject("momentum");
  }
  if (mParams->debugTracksFraction > 0.f) {
    auto& dc = mDbgCosmic = DbgCosmic{};
    dc.hasTOFTime = cosm.hasTOFTime();
    dc.polished = cosm.chi2MatchPolished >= 0.f;
    dc.flags = cosm.cosmic.getFlags();
    dc.scoreTOFPair = cosm.scoreTOFPair;
    dc.scoreTOFReversed = cosm.scoreTOFReversed;
    dc.chi2MatchPolished = cosm.chi2MatchPolished;
    dc.chi2Match = cosm.cosmic.getChi2Match();
    dc.chi2Refit = cosm.cosmic.getChi2Refit();
    dc.timeTOFMUS = cosm.timeTOFMUS;
    dc.timeMUS = cosm.cosmic.getTimeMUS().getTimeStamp();
    dc.timeErrMUS = cosm.cosmic.getTimeMUS().getTimeStampError();
    dc.p = srcTrack.getP();
    dc.pt = srcTrack.getPt();
    dc.tgl = srcTrack.getTgl();
    dc.phi = srcTrack.getPhi();
    dc.d0 = std::hypot(srcTrack.getX(), srcTrack.getY());
    dc.z0 = srcTrack.getZ();
    const auto occ = [](const auto& c) { // not in the older versions of the input class
      if constexpr (requires { c.tpcOccBef; }) {
        return std::pair<float, float>{c.tpcOccBef, c.tpcOccAft};
      } else {
        return std::pair<float, float>{-1.f, -1.f};
      }
    }(cosm);
    dc.tpcOccBef = occ.first;
    dc.tpcOccAft = occ.second;
    for (int leg = 0; leg < 2; ++leg) {
      for (const auto& cc : leg == 0 ? cosm.clTPCBottom : cosm.clTPCTop) {
        if (cc.isAttached()) {
          ++dc.nTPC[leg];
          dc.nTPCA[leg] += cc.sector < 18;
          dc.nTPCRow63[leg] += cc.row >= 63;
          dc.nTPCRow97[leg] += cc.row >= 97;
          dc.nTPCRow127[leg] += cc.row >= 127;
        }
      }
    }
    for (const auto& c : cosm.clITS) {
      ++dc.nITS[c.leg != 0];
    }
    for (const auto& c : cosm.trdTracklets) {
      ++dc.nTRD[c.leg != 0];
    }
    for (const auto& c : cosm.clTOF) {
      ++dc.nTOF[c.leg != 0];
    }
    dc.valid = true;
  }
  TrackD refUp = convertTrack<double>(srcTrack);
  refUp.setPID(o2::track::PID::Muon, true);
  if (mFieldOFF && mParams->meanPtB0Cosm > 0.) {
    refUp.setQ2Pt(1. / mParams->meanPtB0Cosm);
  }
  TrackD refDown = refUp;
  refDown.invert();
  const std::array<const TrackD*, 2> refLeg{&refDown, &refUp}; // bottom, top leg: the references in the direction of the legs' points

  // the points of both legs collected with the references refs, ordered and KF-fitted; bottomState: the bottom leg's own fitted state
  auto collectAndFit = [&](const std::array<const TrackD*, 2>& refs, TrackD* bottomState) {
    resTrack = Track{};
    std::array<std::vector<FrameInfoExt>, 2> frames;
    DetID::mask_t contributed;
    std::string why;
    if (!collectCosmicFrames(cosm, refs, frames, contributed, why)) {
      return reject(why.c_str());
    }
    if (mParams->cosmITSCleanMaxResid > 0.f && contributed[DetID::ITS]) { // the ITS road hits cleaned by the ITS-only fit of both legs
      cleanCosmicITS(refDown, frames, contributed);
    }
    if (frames[0].empty() || frames[1].empty()) {
      return reject(fmt::format("single leg: {} bottom, {} top points", frames[0].size(), frames[1].size()).c_str());
    }
    if (!isAcceptedDetCombination(contributed)) {
      return reject(fmt::format("detector combination {} ({} combinations)", contributed.to_string(), mDetCombinations.size()).c_str());
    }
    for (auto& legFrames : frames) { // along the Y of the lab frame, downward
      std::stable_sort(legFrames.begin(), legFrames.end(), [](const auto& a, const auto& b) { return yLab(a) > yLab(b); });
    }
    const int nTop = static_cast<int>(frames[1].size()), nTot = nTop + static_cast<int>(frames[0].size());
    resTrack.info = std::move(frames[1]);
    resTrack.info.insert(resTrack.info.end(), frames[0].begin(), frames[0].end());
    resTrack.invertAt = nTop;
    mDbgCosmic.nPntTop = nTop;
    resTrack.kfFit.chi2 = 0.f;
    if (!fitCosmicLegs(resTrack, refDown, nTop, nTot, why, bottomState)) {
      return reject(why.c_str());
    }
    return true;
  };
  // the TPC per-cluster bias correction (TPCMapParams.clusterBias*) is decided by the prediction, which must be in the frame of the
  // clusters as transformed here (not the reco's reference track, made with the production map): pass 1 without it (and without the
  // clusters measured near the sector edge), KF fit; pass 2 with it, the references = the fitted states of pass 1 (the bottom leg's
  // after its inward pass, the top leg's at the highest point: each propagated only within its own leg, no kink in between)
  const auto cleanTPC = [&]() { // isolated TPC outliers dropped, the legs refitted
    if (!(mTPC && mParams->cosmTPCCleanNSigma > 0.f)) {
      return true;
    }
    std::string why;
    return cleanCosmicTPC(resTrack, refDown, cosm, why) ? true : reject(why.c_str());
  };
  if (!(mTPC && mTPC->hasTrackTables())) {
    return collectAndFit(refLeg, nullptr) && cleanTPC();
  }
  TrackD bottomState;
  mTPC->setClusterBiasPass(1);
  if (!collectAndFit(refLeg, &bottomState)) {
    mTPC->setClusterBiasPass(0);
    return false;
  }
  const TrackD topState = resTrack.track; // the KF state at the highest point, upward
  mTPC->setClusterBiasPass(2);
  const bool ok = collectAndFit({&bottomState, &topState}, nullptr);
  mTPC->setClusterBiasPass(0);
  if (!ok) {
    return false;
  }
  return cleanTPC();
}

// Cleaning of the TPC clusters of a cosmic: the fitted track (all detectors) gets a GBL fit, and a TPC cluster is dropped if its unbiased
// residual differs from the median of the unbiased residuals of its neighbours along the leg in the same sector (up to 3 on each side
// within cosmTPCCleanMaxDX in x) by more than cosmTPCCleanNSigma of its errors, in y or z. The cut is local on purpose: a residual
// distortion of the correction map displaces neighbouring clusters together (measured: a quarter of the clusters beyond 4 sigma from the
// helix, most of them at the outer ends of the legs and in OROC3) and is what the map fit needs, a wrong or merged cluster stands alone.
// Then the legs are refitted. With the debug output on, every TPC cluster, kept or dropped, goes to the "tpccl" tree.
bool AlignmentSpec::cleanCosmicTPC(Track& resTrack, const TrackD& refDown, const o2::dataformats::TrackCosmicsExtended& cosm, std::string& why)
{
  const uint64_t cosmicID = mCosmicCounter++;
  std::vector<gbl::GblPoint> points;
  std::vector<Volume*> volumes;
  std::vector<DbgPoint> dbg;
  GBLStat stat; // not accounted
  int nPropDrops = 0;
  while (true) {
    Track trk = resTrack; // fillGBLPoints works on the track
    mLastFailedPropPoint = -1;
    if (fillGBLPoints(trk, 0, false, points, volumes, stat, 0., &dbg)) {
      break;
    }
    // the step to a point failed: a TPC point which cannot be reached is dropped and the legs refitted, instead of losing the cosmic
    const int iFail = mLastFailedPropPoint, nNow = static_cast<int>(resTrack.info.size()), nTopNow = resTrack.invertAt;
    if (nPropDrops >= mParams->cosmTPCMaxPropDrops || iFail < 0 || iFail >= nNow || resTrack.info[iFail].detIdx != Detector::DetTPC) {
      return true; // not judged: the final GBL fit decides on this cosmic
    }
    resTrack.info.erase(resTrack.info.begin() + iFail);
    const int nTopNew = nTopNow - (iFail < nTopNow ? 1 : 0), nNew = nNow - 1;
    if (nTopNew <= 0 || nTopNew >= nNew) {
      why = "single leg after dropping the unreachable TPC points";
      return false;
    }
    resTrack.invertAt = nTopNew;
    mDbgCosmic.nPntTop = nTopNew;
    resTrack.kfFit.chi2 = 0.f;
    if (!fitCosmicLegs(resTrack, refDown, nTopNew, nNew, why)) {
      return false;
    }
    ++nPropDrops;
  }
  if (nPropDrops > 0 && mParams->verbose > 2) {
    LOGP(info, "PROPDROP {} TPC points dropped to build the trajectory, {} points left", nPropDrops, resTrack.info.size());
  }
  const int nTot = static_cast<int>(resTrack.info.size()), nTop = resTrack.invertAt;
  gbl::GblTrajectory traj(points, !mFieldOFF);
  double chi2 = NAN, lostWeight = NAN;
  int ndf = 0;
  if (!traj.isValid() || traj.fit(chi2, ndf, lostWeight)) {
    return true;
  }
  std::array<float, 5> refCorrUnused{};
  fillDbgFitResults(traj, 1, points, dbg, refCorrUnused);
  std::vector<const DbgPoint*> meas; // the points of resTrack.info, in its order (scatterer-only points skipped)
  for (const auto& dp : dbg) {
    if (dp.det >= 0) {
      meas.push_back(&dp);
    }
  }
  if (static_cast<int>(meas.size()) != nTot) {
    return true;
  }
  const auto isTPC = [&](int i) { return resTrack.info[i].detIdx == Detector::DetTPC && meas[i]->hasMeas() && meas[i]->sigYUnb > 0.f && meas[i]->sigZUnb > 0.f; };
  std::vector<int8_t> status(nTot, -1); // -1: not a TPC cluster, 0: kept, 1 / 2 / 3: dropped in y / z / both, 4: kept, too few neighbours
  std::vector<float> locY(nTot, 0.f), locZ(nTot, 0.f);
  std::vector<int8_t> nNeighb(nTot, 0);
  int nDropped = 0, nTPC = 0;
  for (int i = 0; i < nTot; ++i) {
    if (!isTPC(i)) {
      continue;
    }
    ++nTPC;
    const bool top = i < nTop;
    const auto& fi = resTrack.info[i];
    std::vector<float> ny, nz;
    for (int dir = -1; dir <= 1; dir += 2) {
      int found = 0;
      for (int j = i + dir; j >= (top ? 0 : nTop) && j < (top ? nTop : nTot) && found < 3; j += dir) {
        if (!isTPC(j) || resTrack.info[j].alpha != fi.alpha) {
          continue;
        }
        if (std::abs(resTrack.info[j].x - fi.x) > mParams->cosmTPCCleanMaxDX) {
          break;
        }
        ny.push_back(meas[j]->dyUnb);
        nz.push_back(meas[j]->dzUnb);
        ++found;
      }
    }
    nNeighb[i] = static_cast<int8_t>(ny.size());
    if (static_cast<int>(ny.size()) < mParams->cosmTPCCleanMinNeighb) {
      status[i] = 4;
      locY[i] = meas[i]->dyUnb;
      locZ[i] = meas[i]->dzUnb;
      continue;
    }
    std::sort(ny.begin(), ny.end());
    std::sort(nz.begin(), nz.end());
    const auto median = [](const std::vector<float>& v) { return v.size() % 2 ? v[v.size() / 2] : 0.5f * (v[v.size() / 2 - 1] + v[v.size() / 2]); };
    locY[i] = meas[i]->dyUnb - median(ny);
    locZ[i] = meas[i]->dzUnb - median(nz);
    const bool badY = std::abs(locY[i]) > mParams->cosmTPCCleanNSigma * meas[i]->sigYUnb, badZ = std::abs(locZ[i]) > mParams->cosmTPCCleanNSigma * meas[i]->sigZUnb;
    status[i] = static_cast<int8_t>((badY ? 1 : 0) + (badZ ? 2 : 0));
    nDropped += status[i] > 0;
  }
  if (mDBGOut && mParams->debugTracksFraction > 0.f && (mParams->debugTracksFraction >= 1.f || std::uniform_real_distribution<float>(0.f, 1.f)(mDbgRng) < mParams->debugTracksFraction)) {
    const float p = static_cast<float>(refDown.getP()), tgl = static_cast<float>(refDown.getTgl());
    const float occ = mDbgCosmic.valid ? std::max(mDbgCosmic.tpcOccBef, mDbgCosmic.tpcOccAft) : -1.f;
    const int tier = cosm.cosmic.isNearBeam() ? 3 : (cosm.hasTOFTime() ? 1 : 2);
    for (int i = 0; i < nTot; ++i) {
      if (status[i] < 0) {
        continue;
      }
      const auto& fi = resTrack.info[i];
      const auto& dp = *meas[i];
      const int st = status[i], leg = i < nTop ? 1 : 0, nnb = nNeighb[i], road = fi.isTPCRoad(), sector = dp.sens, stack = fi.lr, nDrop = nDropped, nCl = nTPC, idx = i;
      const float x = fi.x, alpha = fi.alpha, y = fi.cluster.getY(), z = fi.cluster.getZ();
      const float xLab = x * std::cos(alpha) - y * std::sin(alpha), yLabV = x * std::sin(alpha) + y * std::cos(alpha);
      const float dy = dp.dyUnb, dz = dp.dzUnb, sy = dp.sigYUnb, sz = dp.sigZUnb, ly = locY[i], lz = locZ[i], snp = dp.snp, sigY = dp.sigY, sigZ = dp.sigZ;
      const uint32_t tfc = mTimeInfo.tfCounter;
      (*mDBGOut) << "tpccl"
                 << "cosmic=" << cosmicID << "tf=" << tfc << "idx=" << idx << "leg=" << leg << "status=" << st << "road=" << road << "sector=" << sector << "stack=" << stack
                 << "nNeighb=" << nnb << "x=" << x << "alpha=" << alpha << "y=" << y << "z=" << z << "xLab=" << xLab << "yLab=" << yLabV
                 << "dy=" << dy << "dz=" << dz << "sigYUnb=" << sy << "sigZUnb=" << sz << "locY=" << ly << "locZ=" << lz << "sigY=" << sigY << "sigZ=" << sigZ << "snp=" << snp
                 << "p=" << p << "tgl=" << tgl << "occ=" << occ << "tier=" << tier << "nCl=" << nCl << "nDropped=" << nDrop << "\n";
    }
  }
  if (nDropped == 0) {
    return true;
  }
  std::vector<FrameInfoExt> kept;
  kept.reserve(nTot - nDropped);
  int nTopKept = 0;
  for (int i = 0; i < nTot; ++i) {
    if (status[i] > 0 && status[i] < 4) {
      continue;
    }
    kept.push_back(resTrack.info[i]);
    nTopKept += i < nTop;
  }
  if (nTopKept == 0 || nTopKept == static_cast<int>(kept.size())) {
    why = "single leg after the TPC cleaning";
    return false;
  }
  resTrack.info = std::move(kept);
  resTrack.invertAt = nTopKept;
  mDbgCosmic.nPntTop = nTopKept;
  resTrack.kfFit.chi2 = 0.f;
  return fitCosmicLegs(resTrack, refDown, nTopKept, static_cast<int>(resTrack.info.size()), why);
}

// The static TPC correction map of the current TF (mTimeStamp) set to the TPC detector: TPCMapParams.cosmicCorrMap = one FT file (loaded
// once), a ".txt" list "<tmin> <tmax> <FT file>" [ms] (the map of the window containing the TF time, loaded when the window changes), or
// empty (the ideal transformation). false: the list has no window containing the TF time.
bool AlignmentSpec::selectStaticTPCMap()
{
  const auto& mapPar = TPCMapParams::Instance().cosmicCorrMap;
  auto loadMap = [this](const std::string& mapFile) { // a static correction map: correction on, no derivative, no lumi scaling
    std::unique_ptr<TFile> file(TFile::Open(mapFile.c_str()));
    std::unique_ptr<o2::gpu::TPCFastTransform> map(file ? file->Get<o2::gpu::TPCFastTransform>("ccdb_object") : nullptr);
    if (!map) {
      LOGP(fatal, "No TPCFastTransform ccdb_object in {}", mapFile);
    }
    map->rectifyAfterReadingFromFile();
    mBaseMapIDC = map->getIDC();
    o2::gpu::TPCFastTransformPOD::create(mCosmicTPCMap, *map);
    mCosmicTPCMap->setApplyCorrectionOn();
    mTPC->setCorrMaps(mCosmicTPCMap.get());
    LOGP(info, "TPC clusters transformed with the static correction map {} (IDC {}{})", mapFile, mBaseMapIDC,
         TPCMapParams::Instance().derivativeMap.empty() ? ", no derivative, no lumi scaling" : ", + the derivative map x the lumi scale");
  };
  if (mapPar.ends_with(".txt")) {
    if (mCosmicMapWindows.empty()) {
      std::ifstream in(mapPar);
      long tmin = 0, tmax = 0;
      for (std::string file; in >> tmin >> tmax >> file;) {
        mCosmicMapWindows.emplace_back(tmin, tmax, file);
      }
      if (mCosmicMapWindows.empty()) {
        LOGP(fatal, "No \"<tmin> <tmax> <FT file>\" line in the map list {}", mapPar);
      }
      LOGP(info, "{} time windows with their own TPC correction map in {}", mCosmicMapWindows.size(), mapPar);
    }
    int iw = -1;
    for (int i = 0; i < static_cast<int>(mCosmicMapWindows.size()); ++i) {
      if (mTimeStamp >= std::get<0>(mCosmicMapWindows[i]) && mTimeStamp < std::get<1>(mCosmicMapWindows[i])) {
        iw = i;
        break;
      }
    }
    if (iw < 0) {
      return false;
    }
    if (iw != mCosmicMapWindow) {
      loadMap(std::get<2>(mCosmicMapWindows[iw]));
      mCosmicMapWindow = iw;
    }
  } else if (!mCosmicTPCMap) {
    if (mapPar.empty()) { // Ruben's ideal transformation
      std::unique_ptr<o2::gpu::TPCFastTransform> ideal(o2::tpc::TPCFastTransformHelperO2::instance()->create(0));
      o2::gpu::TPCFastTransformPOD::create(mCosmicTPCMap, *ideal);
      mTPC->setCorrMaps(mCosmicTPCMap.get());
    } else {
      loadMap(mapPar);
    }
  }
  return true;
}

// TPCMapParams.driftNorm: the drift frame of the base maps for the TF time (mTimeStamp) set to the TPC detector (off if the parameter is
// empty); false: the list has no window containing the TF time
bool AlignmentSpec::selectDriftNorm()
{
  const auto& file = TPCMapParams::Instance().driftNorm;
  if (file.empty()) {
    return true;
  }
  if (mDriftNormWindows.empty()) {
    std::ifstream in(file);
    if (!in) {
      LOGP(fatal, "Cannot open the drift-frame list {}", file);
    }
    std::string line;
    int nG = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') {
        continue;
      }
      std::istringstream l(line);
      if (line.rfind("obj ", 0) == 0) {
        std::string label;
        std::array<double, 3> o{};
        if (l >> label >> o[0] >> o[1] >> o[2] && o[2] > 0. && o[1] > o[0]) {
          mDriftNormObjs.push_back(o);
        }
        continue;
      }
      long tmin = 0;
      long tmax = 0;
      DetectorTPC::DriftNorm n;
      if (!(l >> tmin >> tmax >> n.vD0 >> n.t00 >> n.b[0] >> n.b[1])) {
        continue;
      }
      n.on = true;
      double g = 0.;
      if (l >> g) {
        ++nG;
      }
      mDriftNormWindows.push_back({{tmin, tmax}, n});
      mDriftNormG.push_back(g);
    }
    if (mDriftNormWindows.empty()) {
      LOGP(fatal, "No \"<tmin> <tmax> <vD0> <t00> <bA> <bC> [g]\" line in the drift-frame list {}", file);
    }
    mDriftNormInterp = mDriftNormWindows.size() > 1 && nG == int(mDriftNormWindows.size());
    if (nG > 0 && !mDriftNormInterp) {
      LOGP(warning, "drift-frame list {}: g on {} of {} window lines: no in-window interpolation (needs g on every line)", file, nG, mDriftNormWindows.size());
    }
    if (mDriftNormInterp) {
      for (size_t i = 0; i < mDriftNormWindows.size(); ++i) {
        mDriftNormGNodes.push_back({0.5 * (mDriftNormWindows[i].first[0] + mDriftNormWindows[i].first[1]), mDriftNormG[i]});
      }
      std::sort(mDriftNormGNodes.begin(), mDriftNormGNodes.end());
    }
    std::sort(mDriftNormObjs.begin(), mDriftNormObjs.end(), [](const auto& x, const auto& y) { return x[0] < y[0]; });
    LOGP(info, "TPC clusters on the drift frame of the base maps: {} windows in {} (first: vD0 {} cm/us, t00 {} us, bA {}, bC {}); in-window vD "
               "interpolation {}; per-TF reference vD from {} VDriftTgl objects",
         mDriftNormWindows.size(), file, mDriftNormWindows[0].second.vD0, mDriftNormWindows[0].second.t00, mDriftNormWindows[0].second.b[0],
         mDriftNormWindows[0].second.b[1], mDriftNormInterp ? "ON" : "off", mDriftNormObjs.size());
  }
  for (size_t i = 0; i < mDriftNormWindows.size(); ++i) {
    const auto& [range, n] = mDriftNormWindows[i];
    if (mTimeStamp >= range[0] && mTimeStamp < range[1]) {
      auto nt = n;
      if (mDriftNormInterp) { // g(t) linear between the window centres, flat outside; the window keeps its own b at its centre
        const double t = double(mTimeStamp);
        const auto& G = mDriftNormGNodes;
        double g = G.front().second;
        if (t >= G.back().first) {
          g = G.back().second;
        } else if (t > G.front().first) {
          const size_t j = std::upper_bound(G.begin(), G.end(), std::make_pair(t, std::numeric_limits<double>::infinity())) - G.begin();
          g = G[j - 1].second + (t - G[j - 1].first) / (G[j].first - G[j - 1].first) * (G[j].second - G[j - 1].second);
        }
        nt.b[0] += g - mDriftNormG[i];
        nt.b[1] += g - mDriftNormG[i];
      }
      mTPC->setDriftNorm(nt);
      return true;
    }
  }
  mTPC->setDriftNorm({});
  ++mDriftNormTFNone;
  return false;
}

// TPCMapParams.driftNorm "obj" lines: the getVDrift of the VDriftTgl object valid at tMS (the last one starting at or before tMS whose
// validity contains it), 0 = none
double AlignmentSpec::driftNormObjectVD(long tMS) const
{
  double v = 0.;
  for (const auto& o : mDriftNormObjs) {
    if (o[0] > tMS) {
      break;
    }
    if (tMS < o[1]) {
      v = o[2];
    }
  }
  return v;
}

// The map-chain corrections on top of the base map (TPCMapParams.derivativeMap, edgeShape* / edgeTable / edgeWindows, centreTable), loaded
// once and handed to the TPC detector (the centre table) or set per TF (setTPCClusterCorrections). Fatal if a file cannot be read.
void AlignmentSpec::initTPCClusterCorrections()
{
  mTPCCorrInit = true;
  const auto& mapPar = TPCMapParams::Instance();
  if (!mapPar.derivativeMap.empty()) {
    std::unique_ptr<TFile> file(TFile::Open(mapPar.derivativeMap.c_str()));
    std::unique_ptr<o2::gpu::TPCFastTransform> der(file ? file->Get<o2::gpu::TPCFastTransform>("ccdb_object") : nullptr);
    if (!der) {
      LOGP(fatal, "No TPCFastTransform ccdb_object in the derivative map {}", mapPar.derivativeMap);
    }
    der->rectifyAfterReadingFromFile();
    mDerivativeIDC = der->getIDC();
    o2::gpu::TPCFastTransformPOD::create(mDerivativeMap, *der);
    mDerivativeMap->setApplyCorrectionOn();
    mScalerIDC = std::make_unique<TPCScalerIDC>();
    LOGP(info, "TPC derivative map {} (IDC {}): + (IDC of the TF - IDC of the base map) / {} x its correction", mapPar.derivativeMap, mDerivativeIDC, mDerivativeIDC);
  }
  const int nEdge = !mapPar.edgeShapeR.empty() + !mapPar.edgeShapeL.empty() + !mapPar.edgeTable.empty() + !mapPar.edgeWindows.empty();
  if (nEdge > 0) {
    if (nEdge < 4) {
      LOGP(fatal, "The sector-edge term needs all of TPCMapParams.edgeShapeR, edgeShapeL, edgeTable, edgeWindows");
    }
    mEdgeTerm = std::make_unique<TPCEdgeTerm>();
    std::string error;
    if (!mEdgeTerm->load(mapPar.edgeShapeR, mapPar.edgeShapeL, mapPar.edgeTable, mapPar.edgeWindows, mapPar.edgeScale, error)) {
      LOGP(fatal, "Cannot load the sector-edge term: {}", error);
    }
    LOGP(info, "TPC sector-edge term: {}", mEdgeTerm->describe());
  }
  if (!mapPar.centreTable.empty()) {
    mCentreTable = std::make_unique<TPCCentreTable>();
    if (!mCentreTable->load(mapPar.centreTable)) {
      LOGP(fatal, "Cannot read the TPC centre table {}", mapPar.centreTable);
    }
    if (mCentreTable->nIgnoredTerms() > 0) {
      LOGP(warn, "TPC centre table {}: {} lines of optional terms (D / O / C / A) ignored", mapPar.centreTable, mCentreTable->nIgnoredTerms());
    }
    mTPC->setCentreTable(mCentreTable.get());
    LOGP(info, "TPC centre table by the track {}: {} per-row entries, {} group x class entries", mapPar.centreTable, mCentreTable->nRowEntries(),
         mCentreTable->nGroupEntries());
  }
}

// Per TF (time mTimeStamp, after selectStaticTPCMap): the derivative's scale (IDC of the TF - IDC of the base map) / IDC of the derivative
// and the sector-edge term's boundary scales. false: the derivative is on and no scaler object covers the TF (skip it, as the production
// would fall back to the CTP lumi)
bool AlignmentSpec::setTPCClusterCorrections()
{
  if (!mTPCCorrInit) {
    initTPCClusterCorrections();
  }
  if (mDerivativeMap) {
    float idc = 0.f;
    if (!mScalerIDC->idcAt(static_cast<double>(mTimeStamp), idc)) {
      ++mTFNoScaler;
      return false;
    }
    const float scale = mDerivativeIDC != 0.f ? (idc - mBaseMapIDC) / mDerivativeIDC : 0.f;
    mTPC->setDerivative(mDerivativeMap.get(), scale);
    if (mDerivativeLog < 5) {
      ++mDerivativeLog;
      LOGP(info, "TF {} ms: IDC {}, base map IDC {} -> derivative scale {}", mTimeStamp, idc, mBaseMapIDC, scale);
    }
  }
  if (mEdgeTerm) {
    mTPC->setEdgeTerm(mEdgeTerm.get(), mEdgeTerm->scales(static_cast<double>(mTimeStamp)));
  }
  return true;
}

// The cosmics' TPC transformation: the static map of the TF (selectStaticTPCMap) with the TF's drift calibration of the input, or with the
// common reference of the maps' drift frame (TPCMapParams.driftNorm: vD0, t00; DetectorTPC adds the window's vD slope per side)
bool AlignmentSpec::setCosmicTPCTransformation(float vDrift, float t0)
{
  if (!selectStaticTPCMap()) {
    ++mCosmicTFNoMap;
    return false;
  }
  if (!selectDriftNorm() || !setTPCClusterCorrections()) {
    return false;
  }
  if (mTPC->getDriftNorm().on) { // as TPCFastTransformHelperO2::updateCalibration: t0 [time bins] = (drift time offset + average shaping) / bin
    const auto& el = o2::tpc::ParameterElectronics::Instance();
    const auto& n = mTPC->getDriftNorm();
    mCosmicTPCMap->setVDrift(static_cast<float>(n.vD0 * el.ZbinWidth));
    mCosmicTPCMap->setT0(static_cast<float>((n.t00 + el.getAverageShapingTime()) / el.ZbinWidth));
    if (mCosmicDriftNormLog < 3) {
      ++mCosmicDriftNormLog;
      LOGP(info, "Cosmics on the maps' drift frame: input vD {} cm/us, drift time offset {} us -> vD0 {} cm/us, t00 {} us (+ window slope bA {}, bC {})",
           vDrift / el.ZbinWidth, t0 * el.ZbinWidth - el.getAverageShapingTime(), n.vD0, n.t00, n.b[0], n.b[1]);
    }
  } else {
    mCosmicTPCMap->setVDrift(vDrift);
    mCosmicTPCMap->setT0(t0);
  }
  return true;
}

// Covariance reset of the reconstruction's TPC refit (GPUTrackingRefit, resetCov): the default diagonal, the q/pt error from 100 % (high pt)
// down to ~1 x |q/pt| at low pt. O2Align's resetTrackCovariance (10 x |q/pt|) loses ~12 % of the soft K0s pions in the inward refit
// (the outermost TPC points cannot hold q/pt, the track leaves the maxSnp range).
static void resetCovarianceAsTPCRefit(TrackD& trk)
{
  trk.resetCovariance();
  const double bz = o2::base::PropagatorD::Instance()->getNominalBz();
  const double qptB5Scale = std::abs(bz) > 0.1 ? std::abs(bz) / 5.006680 : 1.;
  const double q2pt2 = trk.getQ2Pt() * trk.getQ2Pt(), q2pt2Wgh = q2pt2 * qptB5Scale * qptB5Scale;
  trk.setCov((100. + q2pt2Wgh) / (1. + q2pt2Wgh) * q2pt2, 14);
}

// v0-ext: the V0s of the files of --v0-full-infile (o2-sv-study-workflow --full-output, or a filtered copy, V0Input.h), every TF; per TF
// its time from the stored TF ID, the static TPC map of that time with the TF's drift velocity and t0 (as the cosmics: TPCMapParams.
// cosmicCorrMap, driftNorm, derivativeMap ...) and the reconstruction's TPC cluster error parametrisation with the TF's occupancy map; per
// V0 of the accepted types (v0Types, v0BestForLegsOnly, v0SkipFar) each prong as a collision track from its raw clusters
// (prepareV0Leg), one single-track GBL trajectory each. With v0ClosureTree the tree "v0leg" of v0closure.root compares every refitted
// prong with the stored reconstruction track (see doc/V0s.md).
void AlignmentSpec::processV0Ext()
{
  const auto& par = *mParams;
  const auto files = V0Reader::inputFiles(mV0Files);
  const auto& grpGeom = o2::base::GRPGeomHelper::instance();
  const double orbitResetMS = grpGeom.getOrbitResetTimeMUS() * 1e-3;
  const int nHBFPerTF = grpGeom.getGRPECS() ? grpGeom.getGRPECS()->getNHBFPerTF() : 0;
  if (mTPC && !mV0ErrorParam) {
    mV0ErrorParam = o2::gpu::GPUO2InterfaceUtils::getFullParam(static_cast<float>(o2::base::PropagatorD::Instance()->getNominalBz()), nHBFPerTF);
    mTPC->setV0ErrorParam(mV0ErrorParam.get());
    LOGP(info, "v0-ext: TPC cluster errors of the reconstruction's refit ({} HBFs per TF, occupancy map time bins {}, clusterError2AdditionalY {} Z {})", nHBFPerTF,
         mV0ErrorParam->rec.tpc.occupancyMapTimeBins, mV0ErrorParam->rec.tpc.clusterError2AdditionalY, mV0ErrorParam->rec.tpc.clusterError2AdditionalZ);
  }
  // closure tree: per prong the stored reconstruction track (at its x, alpha) and the KF refit propagated there; both at the V0's decay
  // vertex (the prong of the stored V0 and the refit propagated to its x, alpha) as momenta, for the V0 mass
  std::unique_ptr<TFile> closureFile;
  TTree* closure = nullptr;
  struct ClosureRecord {
    int tf = 0, iv = 0, ip = 0, srcIndex = 0, src = 0, flags = 0, status = 0, why = 0, nITS = 0, nTPC = 0, nTOF = 0, ndf = 0, nClITS = 0, nClTPC = 0, failFrame = -1, failDet = -1, pid = -1, fmt = 0, mcPDG = 0, v0mcPDG = 0, v0True = 0;
    float chi2 = 0.f, refMass = 0.f, refMassErr = 0.f, massK0 = 0.f, r = 0.f, timeMUS = 0.f, x = 0.f, alpha = 0.f;
    float par[5]{}, dpar[5]{}, sig[5]{}, sigR[5]{}, pVtx[3]{}, pVtxR[3]{};
    int statusT = 0;
    float dparT[5]{}, sigT[5]{}, mcP[3]{};
  } rec;
  if (par.v0ClosureTree && !closure) {
    closureFile.reset(TFile::Open(mNLanes > 1 ? fmt::format("v0closure_{}.root", mLane).c_str() : "v0closure.root", "recreate"));
    closure = new TTree("v0leg", "v0-ext: per prong the KF refit vs the stored reconstruction track");
    closure->Branch("tf", &rec.tf);           // running index of the processed TFs over all input files
    closure->Branch("iv", &rec.iv);
    closure->Branch("ip", &rec.ip);
    closure->Branch("srcIndex", &rec.srcIndex);
    closure->Branch("src", &rec.src);         // GlobalTrackID source of the prong
    closure->Branch("flags", &rec.flags);     // V0Prong::Flags
    closure->Branch("status", &rec.status);   // 0 refit failed, 1 refit not propagated to the stored x, 2 compared (3: also at the vertex)
    closure->Branch("why", &rec.why);         // prepareV0Leg: detectors prepared (bits = DetID) + 256 * rejection reason
    closure->Branch("failFrame", &rec.failFrame); // refit failed: the point at which it stopped (index from the innermost), its detector index
    closure->Branch("failDet", &rec.failDet);
    closure->Branch("pid", &rec.pid);
    closure->Branch("fmt", &rec.fmt);         // input format: 1 TrackV0Extended, 0 V0WithClusters (its TPC-only prongs' track at the vertex time, else at time0)
    closure->Branch("mcPDG", &rec.mcPDG);     // MC input: the prong's particle, its momentum at production (the decay point of a true V0)
    closure->Branch("mcP", rec.mcP, "mcP[3]/F");
    closure->Branch("v0mcPDG", &rec.v0mcPDG); // the V0's common mother (0: none) and TrackV0Extended::isMCTrue
    closure->Branch("v0True", &rec.v0True);         // PID of the stored track (its mass in the material corrections of the reconstruction)
    closure->Branch("nClITS", &rec.nClITS);   // stored clusters
    closure->Branch("nClTPC", &rec.nClTPC);
    closure->Branch("nITS", &rec.nITS);       // points of the refit
    closure->Branch("nTPC", &rec.nTPC);       // (TPC: pad rows)
    closure->Branch("nTOF", &rec.nTOF);
    closure->Branch("chi2", &rec.chi2);       // KF chi2 of the refit
    closure->Branch("ndf", &rec.ndf);
    closure->Branch("refMass", &rec.refMass); // reference mass of the V0 (selection input), < 0: none
    closure->Branch("refMassErr", &rec.refMassErr);
    closure->Branch("massK0", &rec.massK0);   // stored mass of the V0 as pi+ pi-
    closure->Branch("r", &rec.r);             // decay radius
    closure->Branch("timeMUS", &rec.timeMUS); // time used for the TPC transformation
    closure->Branch("x", &rec.x);             // x, alpha of the stored track
    closure->Branch("alpha", &rec.alpha);
    closure->Branch("par", rec.par, "par[5]/F");       // stored parameters y z snp tgl q/pt
    closure->Branch("dpar", rec.dpar, "dpar[5]/F");    // refit - stored
    closure->Branch("sig", rec.sig, "sig[5]/F");       // errors of the stored track
    closure->Branch("sigR", rec.sigR, "sigR[5]/F");    // errors of the refit
    closure->Branch("pVtx", rec.pVtx, "pVtx[3]/F");    // momentum (lab) of the stored V0's prong at the decay vertex
    closure->Branch("pVtxR", rec.pVtxR, "pVtxR[3]/F"); // of the refit propagated there
    // the TPC part alone: the stored TPC track (the TPC tracker's fit, inner parameters, z at its time0) vs a TPC-only refit of the
    // stored TPC clusters at that time (seed: the stored TPC track)
    closure->Branch("statusT", &rec.statusT); // 0 failed, 2 compared
    closure->Branch("dparT", rec.dparT, "dparT[5]/F");
    closure->Branch("sigT", rec.sigT, "sigT[5]/F");
  }
  auto* prop = o2::base::PropagatorD::Instance();
  const auto corrType = static_cast<o2::base::PropagatorD::MatCorrType>(par.corrType);
  // fit tree (v0FitMode > 0): per V0 the GBL fit of both prongs from the common decay vertex
  struct V0FitRecord {
    int tf = 0, iv = 0, type = 0, side = 0, v0True = 0;
    float r = 0.f, phi = 0.f, tgl = 0.f, pt = 0.f, massStored = 0.f;
    V0Fit fit;
  } frec;
  std::unique_ptr<TFile> fitFile;
  TTree* fitTree = nullptr; // owned by fitFile
  if (par.v0FitMode > 0) {
    loadV0RefMasses();
    if (par.v0FitTree) {
      fitFile.reset(TFile::Open(mNLanes > 1 ? fmt::format("v0fit_{}.root", mLane).c_str() : "v0fit.root", "recreate"));
      fitTree = new TTree("v0fit", "v0-ext: GBL fit of both prongs of a V0 from their common decay vertex");
      fitTree->Branch("tf", &frec.tf);
      fitTree->Branch("iv", &frec.iv);
      fitTree->Branch("type", &frec.type);     // TrackV0Extended::Selection type bit
      fitTree->Branch("side", &frec.side);     // 0 A, 1 C: the TPC clusters of both prongs, 2 both sides
      fitTree->Branch("v0True", &frec.v0True); // MC input: TrackV0Extended::isMCTrue
      fitTree->Branch("r", &frec.r);
      fitTree->Branch("phi", &frec.phi);
      fitTree->Branch("tgl", &frec.tgl);
      fitTree->Branch("pt", &frec.pt);
      fitTree->Branch("massStored", &frec.massStored); // stored mass of the V0 as pi+ pi-
      fitTree->Branch("status", &frec.fit.status);     // V0Fit
      fitTree->Branch("mass", &frec.fit.mass);
      fitTree->Branch("massErr", &frec.fit.massErr);
      fitTree->Branch("refMass", &frec.fit.refMass);
      fitTree->Branch("refMassErr", &frec.fit.refMassErr);
      fitTree->Branch("x", &frec.fit.x);
      fitTree->Branch("dV", frec.fit.dV, "dV[3]/F");
      fitTree->Branch("sV", frec.fit.sV, "sV[3]/F");
      fitTree->Branch("leg", frec.fit.leg, "leg[6]/F");
      fitTree->Branch("legErr", frec.fit.legErr, "legErr[6]/F");
      fitTree->Branch("legMC", frec.fit.legMC, "legMC[6]/F");
      fitTree->Branch("legAlpha", frec.fit.legAlpha, "legAlpha[2]/F");
      fitTree->Branch("chi2V", &frec.fit.vertexFit.chi2);
      fitTree->Branch("ndfV", &frec.fit.vertexFit.ndf);
      fitTree->Branch("chi2M", &frec.fit.massFit.chi2);
      fitTree->Branch("ndfM", &frec.fit.massFit.ndf);
    }
  }
  V0Reader reader;
  std::vector<gbl::GblTrajectory> gblTraj;
  for (const auto& file : files) {
    if (!reader.open(file)) {
      continue;
    }
    long nDone = 0;
    for (long entry = 0; entry < reader.getEntries(); ++entry) {
      if (par.v0MaxTF >= 0 && nDone >= par.v0MaxTF) {
        break;
      }
      if (!reader.readTimeFrame(entry)) {
        continue;
      }
      ++nDone;
      ++mProcessingStats.nTF;
      const auto& tfID = reader.getTFID();
      mTimeInfo.firstTForbit = tfID.firstTForbit;
      mTimeInfo.tfCounter = tfID.tfCounter;
      mTimeStamp = static_cast<long>(orbitResetMS + tfID.firstTForbit * o2::constants::lhc::LHCOrbitMUS * 1e-3);
      const auto& v0s = reader.getV0s();
      mV0Count[0] += v0s.size();
      if (v0s.empty()) {
        continue;
      }
      if (mTPC) {
        if (!setCosmicTPCTransformation(reader.getTFInfo().vDrift, reader.getTFInfo().t0)) {
          ++mV0Count[5];
          continue;
        }
        const auto& occ = reader.getOccupancyMap();
        mV0ErrorParam->occupancyMap = nullptr;
        mV0ErrorParam->occupancyMapSize = 0;
        mV0ErrorParam->occupancyTotal = 0;
        // the stored map as GPUO2InterfaceUtils::paramUseExternalOccupancyMap sets it (total, then per bin from the 3rd word), with the
        // stored number of bins: the reconstruction's O2 may cover more time bins per TF than this one (568041: 910 vs 892 bins of 16)
        const auto& rtpc = mV0ErrorParam->rec.tpc;
        if (occ.size() > 2 && rtpc.occupancyMapTimeBins && occ[1] == static_cast<unsigned int>(rtpc.occupancyMapTimeBins * 0x10000 + rtpc.occupancyMapTimeBinsAverage)) {
          mV0ErrorParam->occupancyTotal = occ[0];
          mV0ErrorParam->occupancyMap = occ.data() + 2;
          mV0ErrorParam->occupancyMapSize = static_cast<uint32_t>(occ.size() - 2);
        } else if (!occ.empty() && mV0OccupancyWarn++ < 5) {
          LOGP(warn, "v0-ext: TF {} occupancy map not used: {} words, header {} vs time bins {} / average {} of GPU_rec_tpc", entry, occ.size(), occ.size() > 1 ? occ[1] : 0u,
               rtpc.occupancyMapTimeBins, rtpc.occupancyMapTimeBinsAverage);
        }
      }
      for (size_t iv = 0; iv < v0s.size(); ++iv) {
        const auto& v0 = v0s[iv];
        const uint8_t type = v0.selection & o2::dataformats::TrackV0Extended::TypeBits;
        if (!type || (type & (type - 1)) || !(type & par.v0Types) || (par.v0BestForLegsOnly && !v0.isBestForLegs()) || (par.v0SkipFar && v0.isFar())) {
          continue;
        }
        ++mV0Count[1];
        std::array<Track, 2> legs;
        std::array<bool, 2> legOK{};
        for (int ip = 0; ip < 2; ++ip) {
          auto& resTrack = legs[ip];
          ++mProcessingStats.nTrc;
          ++mV0Count[2];
          int why = 0;
          const bool ok = prepareV0Leg(v0, ip, resTrack, &why);
          if (ok) {
            ++mV0Count[3];
          } else {
            ++mV0Count[4];
          }
          if (closure) {
            const auto& prong = v0.prong(ip);
            rec = ClosureRecord{};
            rec.tf = static_cast<int>(mProcessingStats.nTF) - 1; // running TF index over all input files
            rec.iv = static_cast<int>(iv);
            rec.ip = ip;
            rec.srcIndex = reader.getSrcIndex(iv);
            rec.src = prong.gid.getSource();
            rec.flags = prong.flags;
            rec.pid = prong.track.getPID();
            rec.fmt = reader.isOldFormat() ? 0 : 1;
            rec.mcPDG = prong.mcPDG;
            std::copy(std::begin(prong.mcP), std::end(prong.mcP), rec.mcP);
            rec.v0mcPDG = v0.mcPDG;
            rec.v0True = v0.isMCTrue() ? 1 : 0;
            rec.why = why;
            rec.nClITS = static_cast<int>(prong.clITS.size());
            rec.nClTPC = static_cast<int>(prong.clTPC.size());
            rec.refMass = reader.getRefMass(iv);
            rec.refMassErr = reader.getRefMassErr(iv);
            rec.massK0 = v0.massK0;
            rec.r = v0.r;
            rec.timeMUS = prong.hasITS() ? prong.timeMUS : v0.pvTimeMUS;
            rec.x = prong.track.getX();
            rec.alpha = prong.track.getAlpha();
            for (int k = 0; k < 5; ++k) {
              rec.par[k] = prong.track.getParam(k);
              rec.sig[k] = std::sqrt(prong.track.getDiagError2(k));
            }
            std::array<float, 3> pv{};
            v0.v0.getProng(ip).getPxPyPzGlo(pv);
            std::copy(pv.begin(), pv.end(), rec.pVtx);
            for (const auto& f : resTrack.info) {
              rec.nITS += f.detIdx == Detector::DetITS;
              rec.nTPC += f.detIdx == Detector::DetTPC;
              rec.nTOF += f.detIdx == Detector::DetTOF;
            }
            if (!ok && resTrack.failedFrame >= 0 && resTrack.failedFrame < static_cast<int>(resTrack.info.size())) {
              rec.failFrame = resTrack.failedFrame;
              rec.failDet = resTrack.info[resTrack.failedFrame].detIdx;
            }
            if (ok) {
              rec.status = 1;
              rec.chi2 = resTrack.kfFit.chi2;
              rec.ndf = 2 * (rec.nITS + rec.nTPC + rec.nTOF) - 5;
              auto atStored = resTrack.track;
              if (propagateToAlphaXMat(atStored, nullptr, prong.track.getAlpha(), prong.track.getX(), false, par.maxSnp, par.maxStep, 1, corrType)) {
                rec.status = 2;
                for (int k = 0; k < 5; ++k) {
                  rec.dpar[k] = static_cast<float>(atStored.getParam(k) - prong.track.getParam(k));
                  rec.sigR[k] = static_cast<float>(std::sqrt(atStored.getDiagError2(k)));
                }
              }
              auto atVtx = resTrack.track;
              if (rec.status == 2 && propagateToAlphaXMat(atVtx, nullptr, v0.v0.getProng(ip).getAlpha(), v0.v0.getProng(ip).getX(), false, par.maxSnp, par.maxStep, 1, corrType)) {
                rec.status = 3;
                std::array<double, 3> p{};
                atVtx.getPxPyPzGlo(p);
                for (int k = 0; k < 3; ++k) {
                  rec.pVtxR[k] = static_cast<float>(p[k]);
                }
              }
            }
            if (mTPC && prong.hasTPC()) {
              Track trkT;
              trkT.track = convertTrack<double>(static_cast<const o2::track::TrackParCov&>(prong.tpc));
              trkT.track.setPID(resTrack.track.getPID(), true);
              resetCovarianceAsTPCRefit(trkT.track);
              const auto tpcIn = trkT.track;
              const float time0MUS = prong.tpc.getTime0() * o2::constants::lhc::LHCBunchSpacingMUS * 8;
              if (mTPC->prepareV0Prong(prong, time0MUS, trkT)) {
                resetCovarianceAsTPCRefit(trkT.track);
                if (trkT.fitTrack(static_cast<int>(trkT.info.size()) - 1, 0, false, false) &&
                    propagateToAlphaXMat(trkT.track, nullptr, tpcIn.getAlpha(), tpcIn.getX(), false, par.maxSnp, par.maxStep, 1, corrType)) {
                  rec.statusT = 2;
                  for (int k = 0; k < 5; ++k) {
                    rec.dparT[k] = static_cast<float>(trkT.track.getParam(k) - prong.tpc.getParam(k));
                    rec.sigT[k] = std::sqrt(prong.tpc.getDiagError2(k));
                  }
                }
              }
            }
            closure->Fill();
          }
          legOK[ip] = ok;
          if (ok && par.v0FitMode == 0 && buildGBLTrack(resTrack, 0, gblTraj)) { // one trajectory per prong, no vertex
            ++mProcessingStats.nTrcNoPVAcc;
          }
        }
        if (par.v0FitMode > 0 && legOK[0] && legOK[1]) {
          const int side = v0TPCSide(v0);
          V0Fit fit;
          buildGBLV0(v0, legs, side, reader.getRefMass(iv), reader.getRefMassErr(iv), gblTraj, fit);
          ++mV0FitCount[fit.status];
          if (fitTree) {
            frec = V0FitRecord{};
            frec.tf = static_cast<int>(mProcessingStats.nTF) - 1;
            frec.iv = static_cast<int>(iv);
            frec.type = type;
            frec.side = side;
            frec.v0True = v0.isMCTrue() ? 1 : 0;
            frec.r = v0.r;
            frec.phi = v0.v0.getPhi();
            frec.tgl = v0.v0.getTgl();
            frec.pt = v0.v0.getPt();
            frec.massStored = v0.massK0;
            frec.fit = fit;
            fitTree->Fill();
          }
        }
      }
      writeMilleRecords(gblTraj);
      gblTraj.clear();
    }
    LOGP(info, "v0-ext {}: {} TFs processed; Processing stats: {}", file, nDone, mProcessingStats.asString());
  }
  LOGP(info, "v0-ext: {} V0s read, {} of the accepted types; {} prongs tried, {} prepared, {} lost (no accepted detector combination or failed fit); {} TFs w/o TPC map; {} inward refits repeated w/o their outermost TPC points",
       mV0Count[0], mV0Count[1], mV0Count[2], mV0Count[3], mV0Count[4], mV0Count[5], mV0OuterDrops);
  if (mTFNoScaler) {
    LOGP(info, "{} TFs without a TPC scaler object (derivative map on: skipped)", mTFNoScaler);
  }
  if (par.v0FitMode > 0) {
    LOGP(info, "v0-ext: V0s with both prongs prepared: {} accepted with the common decay vertex{}; lost: {} no common vertex, {} GBL points or fit failed, {} chi2, {} mass pull",
         mV0FitCount[4], par.v0FitMode > 1 ? " and the mass measurement" : "", mV0FitCount[0], mV0FitCount[1], mV0FitCount[2], mV0FitCount[3]);
    mGBLStatVertex.print("Two-prong V0");
  } else {
    mGBLStatSingle.print("Single-track");
  if (G4ElossTable::instance()) {
    const auto g4c = g4ElossCounts();
    LOGP(info, "G4 energy loss: {} propagation segments from the tables, {} with O2's silicon Bethe-Bloch (a material without a curve)", g4c[1], g4c[0]);
  }
  }
  if (fitFile) {
    fitFile->cd();
    fitTree->Write();
    LOGP(info, "v0-ext: fit tree v0fit with {} V0s written to {}", fitTree->GetEntries(), fitFile->GetName());
    fitFile->Close();
  }
  if (closureFile) {
    closureFile->cd();
    closure->Write();
    LOGP(info, "v0-ext: closure tree v0leg with {} prongs written to {}", closure->GetEntries(), closureFile->GetName());
    closureFile->Close();
  }
}

// One prong of a V0 as a collision track: seed = the stored reconstruction track (inner point, covariance reset as the reconstruction's
// refit, the decay species' mass), the detectors (radial order) append the points of its raw clusters outward continuing the fit, then
// the inward refit to the innermost point, from the outermost point with the covariance reset again. The TPC clusters are transformed at the prong's time (TPC-only prongs: the time of the V0's primary vertex). false:
// rejected.
bool AlignmentSpec::prepareV0Leg(const o2::dataformats::TrackV0Extended& v0, int ip, Track& resTrack, int* why)
{
  // why (closure tree): bits 0-7 the detectors (O2 DetID) whose points were prepared, + 256 * reason of a rejection (1 obligatory
  // detector failed, 2 detector combination not accepted, 3 inward KF refit failed)
  int whyDummy = 0;
  int& reason = why ? *why : whyDummy;
  reason = 0;
  const auto& prong = v0.prong(ip);
  resTrack = Track{};
  resTrack.gid = prong.gid;
  resTrack.track = convertTrack<double>(prong.track);
  const int pid = mParams->v0StoredPID ? static_cast<int>(prong.track.getPID()) : v0.legPID(ip);
  resTrack.track.setPID(o2::track::PID(static_cast<o2::track::PID::ID>(pid >= 0 ? pid : o2::track::PID::Pion)), true);
  resTrack.inputPar = resTrack.track;
  resetCovarianceAsTPCRefit(resTrack.track);
  const TrackD seed = resTrack.track;
  resTrack.kfFit.chi2 = 0.f;
  const float timeMUS = prong.hasITS() ? prong.timeMUS : v0.pvTimeMUS;
  int nOK = 0;
  DetID::mask_t contributed;
  for (auto* det : mDetectors) { // in the order of the radial position
    const int detID = det->getO2DetID();
    if (detID < 0) {
      continue;
    }
    if (det->prepareV0Prong(prong, timeMUS, resTrack)) {
      contributed.set(detID);
      reason |= 1 << detID;
      ++nOK;
    } else if (mObligatoryDets[detID]) {
      reason |= 256 * 1;
      return false;
    }
  }
  if (!nOK || !isAcceptedDetCombination(contributed)) {
    reason |= 256 * 2;
    return false;
  }
  if (!resTrack.track.isValid()) {
    reason |= 256 * 3;
    return false;
  }
  // the inward refit; if it stops among the outermost TPC points (soft pions near their turning point), those beyond are dropped and the
  // refit repeated from the new outermost point (the outward state there is kept from the first pass: refit from the last kept one)
  const auto outward = resTrack;
  for (int attempt = 0;; ++attempt) {
    resTrack.track = outward.track;
    if (attempt > 0) { // the outward state at the new outermost point: refit outward from the innermost one over the kept points
      resTrack.track = seed;
      if (!resTrack.fitTrack(0, static_cast<int>(resTrack.info.size()) - 1, false, false)) {
        reason |= 256 * 3;
        return false;
      }
    }
    resetCovarianceAsTPCRefit(resTrack.track);
    resTrack.kfFit.chi2 = 0.f;
    if (resTrack.fitTrack(static_cast<int>(resTrack.info.size()) - 1, 0, false, false)) {
      break;
    }
    const int iFail = resTrack.failedFrame, nFrames = static_cast<int>(resTrack.info.size());
    if (attempt >= V0MaxOuterDropRetries || iFail < 0 || nFrames - iFail > V0MaxOuterDropPoints || resTrack.info[iFail].detIdx != Detector::DetTPC) {
      reason |= 256 * 3;
      return false;
    }
    resTrack.info.resize(iFail); // the failed point and those outside of it
    ++mV0OuterDrops;
  }
  resTrack.kfInnerPar = resTrack.track;
  return true;
}

// Reference masses of the V0 bands, Params::v0RefMassFile
void AlignmentSpec::loadV0RefMasses()
{
  mV0RefMasses.clear();
  if (mParams->v0RefMassFile.empty()) {
    return;
  }
  std::ifstream in(mParams->v0RefMassFile);
  if (!in) {
    LOGP(fatal, "v0-ext: cannot open the reference masses {}", mParams->v0RefMassFile);
  }
  for (std::string line; std::getline(in, line);) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    V0RefMassBand band;
    std::istringstream tokens(line);
    if (!(tokens >> band.side >> band.tglMin >> band.tglMax >> band.phiMin >> band.phiMax >> band.a >> band.c >> band.err)) {
      LOGP(fatal, "v0-ext: bad line in {}: {}", mParams->v0RefMassFile, line);
    }
    mV0RefMasses.push_back(band);
  }
  LOGP(info, "v0-ext: {} bands of reference masses from {}", mV0RefMasses.size(), mParams->v0RefMassFile);
}

// The V0s outside of all bands of v0RefMassFile have no reference (first < 0)
std::pair<double, double> AlignmentSpec::getV0RefMass(double massPDG, int side, double tgl, double phi, double x, float storedRef, float storedErr) const
{
  const double minErr = mParams->v0RefMassMinErr;
  if (!mV0RefMasses.empty()) {
    const double absTgl = std::abs(tgl);
    o2::math_utils::bringTo02Pid(phi);
    const double phiDeg = phi * o2::constants::math::Rad2Deg;
    for (const auto& band : mV0RefMasses) {
      if (band.side == side && absTgl >= band.tglMin && absTgl < band.tglMax && phiDeg >= band.phiMin && phiDeg < band.phiMax) {
        return {massPDG + 1e-3 * (band.a + band.c * x * x), std::max(minErr, 1e-3 * band.err)};
      }
    }
    return {-1., -1.};
  }
  if (storedRef > 0.f) {
    return {storedRef, std::max<double>(minErr, storedErr)};
  }
  return {massPDG, minErr};
}

// Insert the decay vertex in front of the points of the prong and move the track state to it. The reference state is put exactly on
// the vertex: the position corrections of the composed trajectory are counted from the same point for both prongs.
bool AlignmentSpec::addDecayVertexPoint(const o2::dataformats::VertexBase& vtx, double covScale, Track& leg)
{
  const double xFirst = leg.info.front().x, alphaFirst = leg.info.front().alpha;
  leg.info.insert(leg.info.begin(), FrameInfoExt{});
  if (!leg.updateWithVertex(vtx, covScale)) {
    return false;
  }
  const double xVtx = vtx.getX() * std::cos(alphaFirst) + vtx.getY() * std::sin(alphaFirst); // in the frame of the innermost point
  constexpr double MinGap = 0.1;                                                           // [cm]
  if (xVtx > xFirst - MinGap) {
    return false;
  }
  leg.track.setY(leg.info.front().cluster.getY());
  leg.track.setZ(leg.info.front().cluster.getZ());
  return true;
}

// GBL fit of the two prongs of a V0 as one composed trajectory with the kinematic constraint: the external parameters are the decay
// vertex (3) and q/p, snp, tgl of each prong at it (2 x 3). With v0FitMode = 2 the mass of the V0 is an external measurement of these 9
// parameters, its residual being the reference mass minus the mass of the reference states. The V0s are selected by the pull of the
// mass fitted without this measurement.
bool AlignmentSpec::buildGBLV0(const o2::dataformats::TrackV0Extended& v0, std::array<Track, 2>& legs, int side, float storedRef, float storedErr, std::vector<gbl::GblTrajectory>& gblTraj, V0Fit& out)
{
  constexpr int NExt = 9;
  constexpr double SigmaVtx = 0.01; // [cm] error of the input vertex, scaled by vtxMultiTrackRefCovScale in the update of the references
  if (mFieldOFF) {
    return false;
  }
  const auto pos = v0.v0.getXYZGlo();
  o2::dataformats::VertexBase vtx;
  vtx.setXYZ(pos.X(), pos.Y(), pos.Z());
  vtx.setCov(SigmaVtx * SigmaVtx, 0.f, SigmaVtx * SigmaVtx, 0.f, 0.f, SigmaVtx * SigmaVtx);
  std::vector<std::pair<std::vector<gbl::GblPoint>, Eigen::MatrixXd>> pointsAndTrans;
  std::array<std::vector<Volume*>, 2> volumes;
  std::array<V0LegState, 2> states;
  for (int i = 0; i < 2; ++i) {
    if (!addDecayVertexPoint(vtx, mParams->vtxMultiTrackRefCovScale, legs[i])) {
      return false;
    }
  }
  out.status = 1;
  for (int i = 0; i < 2; ++i) {
    std::vector<gbl::GblPoint> points;
    if (!fillGBLPoints(legs[i], 0, true, points, volumes[i], mGBLStatVertex) || points.size() < 3) {
      return false;
    }
    Eigen::MatrixXd trans = Eigen::MatrixXd::Zero(5, NExt); // local parameters of the vertex point: q/p, snp, tgl, Y, Z
    trans.block(0, 3 + 3 * i, 3, 3).setIdentity();
    trans.block(3, 0, 2, 3) = computeVertexTransformation(legs[i]);
    pointsAndTrans.emplace_back(std::move(points), std::move(trans));
    states[i] = V0LegState(legs[i].track, legs[i].info.front().alpha);
  }
  const double massRefStates = v0Mass(states);
  const Eigen::RowVectorXd massDer = v0MassDerivatives(states);

  // common vertex only
  std::vector<gbl::GblTrajectory> vertexTraj;
  gbl::GblTrajectory traj(pointsAndTrans);
  bool fitDone = false;
  const bool vertexOK = fitGBLTrajectory(traj, -1.f, vertexTraj, out.vertexFit, mGBLStatVertex, &fitDone);
  Eigen::VectorXd extPar(NExt);
  Eigen::MatrixXd extCov(NExt, NExt);
  if (!fitDone || traj.getExtResults(extPar, extCov)) {
    return false;
  }
  out.mass = static_cast<float>(massRefStates + massDer.dot(extPar));
  out.massErr = static_cast<float>(std::sqrt(std::max(0., (massDer * extCov * massDer.transpose())(0, 0))));
  for (int k = 0; k < 3; ++k) {
    out.dV[k] = static_cast<float>(extPar[k]);
    out.sV[k] = static_cast<float>(std::sqrt(std::max(0., extCov(k, k))));
  }
  out.x = static_cast<float>(1. / std::abs(states[0].qp + extPar[3]) - 1. / std::abs(states[1].qp + extPar[6]));
  for (int i = 0; i < 2; ++i) {
    out.legAlpha[i] = static_cast<float>(states[i].alpha);
    for (int k = 0; k < 3; ++k) {
      out.leg[3 * i + k] = static_cast<float>(states[i].par(k) + extPar[3 + 3 * i + k]);
      out.legErr[3 * i + k] = static_cast<float>(std::sqrt(std::max(0., extCov(3 + 3 * i + k, 3 + 3 * i + k))));
    }
    if (const auto& prong = v0.prong(i); prong.mcPDG != 0) {
      const double ca = std::cos(states[i].alpha), sa = std::sin(states[i].alpha);
      const double pt = std::hypot(prong.mcP[0], prong.mcP[1]);
      out.legMC[3 * i] = static_cast<float>((states[i].qp > 0. ? 1. : -1.) / std::hypot(pt, prong.mcP[2]));
      out.legMC[3 * i + 1] = static_cast<float>((-prong.mcP[0] * sa + prong.mcP[1] * ca) / pt);
      out.legMC[3 * i + 2] = static_cast<float>(prong.mcP[2] / pt);
    }
  }
  out.status = 2;
  if (!vertexOK) {
    return false;
  }
  const auto [refMass, refMassErr] = getV0RefMass(v0PDGMass(v0), side, v0.v0.getTgl(), v0.v0.getPhi(), out.x, storedRef, storedErr);
  out.refMass = static_cast<float>(refMass);
  out.refMassErr = static_cast<float>(refMassErr);
  out.status = 3;
  if (refMass < 0. || std::abs(out.mass - refMass) > mParams->v0MassMaxPull * std::hypot(out.massErr, refMassErr)) {
    return false;
  }

  if (mParams->v0FitMode > 1) {
    const Eigen::MatrixXd extDer = massDer;
    const Eigen::VectorXd extMeas = Eigen::VectorXd::Constant(1, refMass - massRefStates);
    const Eigen::VectorXd extPrec = Eigen::VectorXd::Constant(1, 1. / (refMassErr * refMassErr));
    gbl::GblTrajectory massTraj(pointsAndTrans, extDer, extMeas, extPrec);
    if (!fitGBLTrajectory(massTraj, -1.f, gblTraj, out.massFit, mGBLStatVertex)) {
      out.status = 2;
      return false;
    }
  } else {
    gblTraj.insert(gblTraj.end(), vertexTraj.begin(), vertexTraj.end());
  }
  out.status = 4;
  for (int i = 0; i < 2; ++i) {
    legs[i].gblFit = out.vertexFit;
    countDetectorPoints(mProcessingStats, legs[i]);
    for (auto* volume : volumes[i]) {
      volume->incDataCounter();
    }
  }
  return true;
}

// residual-ext: the collision tracks of the TPC unbinned residual files (AlignParams.residualFiles), every residualTFStep-th TF (at most
// residualMaxTFPerFile per file) and every residualTrackStep-th track; per TF the static TPC map of its time (selectStaticTPCMap), per
// track the points of the requested detectors fitted as a collision track (prepareResidualTrack), one single-track GBL trajectory
// each, with the primary vertex point if residualVertexSigmaXY > 0 (and the mean vertex in the hierarchy: usePVConstraintMinTracks > 0).
void AlignmentSpec::processResidualExt()
{
  const auto& par = *mParams;
  if (!mTPC) {
    LOGP(fatal, "residual-ext needs the TPC among the detectors");
  }
  const bool useVertex = par.residualVertexSigmaXY > 0.f;
  if (useVertex && !(mPVT && mPVT->getTopVolume())) {
    LOGP(fatal, "residual-ext with the vertex point (residualVertexSigmaXY > 0) needs the mean vertex: AlignParams.usePVConstraintMinTracks > 0");
  }
  const auto files = ResidualReader::inputFiles(par.residualFiles);
  if (!mTPCCorrInit) {
    initTPCClusterCorrections();
  }
  const bool withTables = mTPC->hasTrackTables(); // the per-cluster tables by the track: a reference fit, then the lookup(s)
  if (!par.residualVetoFile.empty() && mResidualVeto.empty()) {
    mResidualVeto.load(par.residualVetoFile);
    LOGP(info, "residual-ext veto {}: {} (time, sector[, phi]) ranges", par.residualVetoFile, mResidualVeto.size());
  }
  std::vector<ResidualSectorVeto::Range> vetoRanges;
  ResidualReader reader;
  std::vector<ResidualTrack> tracks;
  std::vector<gbl::GblTrajectory> gblTraj;
  std::vector<Track> resTracks;
  const double orbitResetMS = o2::base::GRPGeomHelper::instance().getOrbitResetTimeMUS() * 1e-3;
  for (const auto& file : files) {
    if (!reader.open(file)) {
      continue;
    }
    mTPC->setResidualDriftReference(reader.getRefVDrift(), reader.getRefT0());
    long nDone = 0;
    for (long entry = 0; entry < reader.getEntries(); entry += std::max(1, par.residualTFStep)) {
      if (par.residualMaxTFPerFile >= 0 && nDone >= par.residualMaxTFPerFile) {
        break;
      }
      if (!reader.readTimeFrame(entry, tracks) || tracks.empty()) {
        continue;
      }
      ++nDone;
      ++mProcessingStats.nTF;
      mTimeInfo.firstTForbit = tracks.front().orbit; // for the debug records
      mTimeInfo.tfCounter = static_cast<uint32_t>(entry);
      mTimeStamp = static_cast<long>(orbitResetMS + tracks.front().orbit * o2::constants::lhc::LHCOrbitMUS * 1e-3);
      if (!selectStaticTPCMap()) {
        ++mResidualTFNoMap;
        continue;
      }
      if (!selectDriftNorm() || !setTPCClusterCorrections()) {
        continue;
      }
      if (mTPC->getDriftNorm().on && !mDriftNormObjs.empty()) { // the reference the TF was really made with (TPCMapParams.driftNorm obj lines)
        const double objVD = driftNormObjectVD(mTimeStamp);
        if (objVD > 0.) {
          if (std::abs(objVD - reader.getRefVDrift()) > 1.e-6) {
            ++mDriftNormTFRecovered;
          }
        } else {
          ++mDriftNormTFNoObject;
        }
        mTPC->setResidualDriftReference(objVD > 0. ? objVD : reader.getRefVDrift(), reader.getRefT0());
      }
      mResidualVeto.collect(mTimeStamp, vetoRanges);
      if (!vetoRanges.empty()) {
        ++mResidualVetoTFs;
      }
      resTracks.clear();
      for (size_t it = 0; it < tracks.size(); it += std::max(1, par.residualTrackStep)) {
        const auto& trk = tracks[it];
        ++mProcessingStats.nTrc;
        if ((par.residualValidatedOnly && trk.filterFlag != 0) || (par.residualMinPt > 0.f && trk.itsOuter.getPt() < par.residualMinPt)) {
          continue;
        }
        if (par.residualRejectCECross && crossesCentralElectrode(trk)) {
          ++mResidualCECross;
          continue;
        }
        if (!vetoRanges.empty() && ResidualSectorVeto::isVetoed(vetoRanges, trk)) {
          ++mResidualVetoed;
          continue;
        }
        auto& resTrack = resTracks.emplace_back();
        resTrack.gid = GTrackID(static_cast<uint32_t>(it), GTrackID::ITSTPC);
        if (!(withTables ? prepareResidualTrackWithTables(trk, useVertex, resTrack) : prepareResidualTrack(trk, useVertex, resTrack))) {
          resTracks.pop_back();
        }
      }
      for (auto& resTrack : resTracks) {
        const bool hasVertex = resTrack.info.front().isVertex();
        if (buildGBLTrack(resTrack, resTrack.info.front().isValid() ? 0 : 1, gblTraj, 0.)) { // no mean-vertex prior
          ++(hasVertex ? mProcessingStats.nTrcSinglePVAcc : mProcessingStats.nTrcNoPVAcc);
        }
      }
      writeMilleRecords(gblTraj);
      gblTraj.clear();
    }
    LOGP(info, "residual-ext {}: {} TFs processed; Processing stats: {}", file, nDone, mProcessingStats.asString());
  }
  if (mDriftNormTFNone) {
    LOGP(info, "{} TFs without a window of the drift-frame list TPCMapParams.driftNorm (skipped)", mDriftNormTFNone);
  }
  if (!mDriftNormObjs.empty()) {
    LOGP(info, "residual-ext drift reference from the VDriftTgl objects: {} TFs on another object's vD than their file's stored one, {} TFs "
               "without an object (stored vD kept)",
         mDriftNormTFRecovered, mDriftNormTFNoObject);
  }
  if (mResidualTFNoMap) {
    LOGP(info, "residual-ext: {} TFs without a TPC map (time outside the windows of the map list)", mResidualTFNoMap);
  }
  if (par.residualRejectCECross) {
    LOGP(info, "residual-ext: {} tracks dropped as central-electrode crossers (TPC clusters on both sides)", mResidualCECross);
  }
  if (!mResidualVeto.empty()) {
    LOGP(info, "residual-ext veto: {} tracks dropped in {} TFs with an active range (residualVetoFile)", mResidualVetoed, mResidualVetoTFs);
  }
  if (mTFNoScaler) {
    LOGP(info, "{} TFs without a TPC scaler object (derivative map on: skipped)", mTFNoScaler);
  }
  if (withTables) {
    LOGP(info, "residual-ext TPC tables by the track ({} lookups): bias / edge table: {}; centre table: {}", TPCMapParams::Instance().trackTableLookups,
         mTPC->getClusterBiasStats(), mTPC->getCentreTableStats());
  }
  LOGP(info, "Processing stats: {}", mProcessingStats.asString());
  mGBLStatSingle.print("Single-track");
  if (G4ElossTable::instance()) {
    const auto g4c = g4ElossCounts();
    LOGP(info, "G4 energy loss: {} propagation segments from the tables, {} with O2's silicon Bethe-Bloch (a material without a curve)", g4c[1], g4c[0]);
  }
}

// One residual track as a collision track: seed = the ITS track at its outer end (covariance reset), the detectors (radial order) append
// their points outward continuing the fit, then the inward refit to the innermost point (or the slot of the vertex point), and the update
// with the primary vertex (stored position, covariance from residualVertexSigmaXY / Z). false: rejected.
bool AlignmentSpec::prepareResidualTrack(const ResidualTrack& trk, bool useVertex, Track& resTrack)
{
  const auto& par = *mParams;
  resTrack.track = trk.itsOuter;
  resTrack.track.setPID(o2::track::PID::Pion, true);
  if (trk.hasMC) {
    resTrack.hasMC = true;
    resTrack.mcFlags = trk.mc.flags;
    resTrack.mcPdg = trk.mc.pdg;
    resTrack.mcDistTPCRef = trk.mc.distTPCRef;
    resTrack.mcITSOut = trk.mc.parITSOut;
    resTrack.mcTPCIn = trk.mc.parTPCIn;
  }
  resetTrackCovariance(resTrack.track);
  resTrack.kfFit.chi2 = 0.f;
  const bool withVertex = useVertex && trk.hasVertex;
  if (withVertex) {
    resTrack.info.emplace_back(); // the slot of the vertex point
  }
  int nOK = 0;
  DetID::mask_t contributed;
  for (auto* det : mDetectors) { // in the order of the radial position
    const int detID = det->getO2DetID();
    if (detID < 0) {
      continue;
    }
    if (det->prepareResidualTrack(trk, resTrack)) {
      contributed.set(detID);
      ++nOK;
    } else if (mObligatoryDets[detID]) {
      return false;
    }
  }
  if (!nOK || !isAcceptedDetCombination(contributed) || !resTrack.track.isValid() ||
      !resTrack.fitTrack(static_cast<int>(resTrack.info.size()) - 1, withVertex ? 1 : 0, false, true)) {
    return false;
  }
  if (withVertex) { // the stored vertex (in its frame) to the lab; a failed update leaves the slot invalid: the track w/o the vertex
    double sa = 0., ca = 0.;
    o2::math_utils::sincosd(trk.vertex.alpha, sa, ca);
    const double sigZ = par.residualVertexSigmaZ > 0.f ? par.residualVertexSigmaZ : par.residualVertexSigmaXY;
    o2::dataformats::VertexBase vtx;
    vtx.setXYZ(static_cast<float>(trk.vertex.x * ca - trk.vertex.y * sa), static_cast<float>(trk.vertex.x * sa + trk.vertex.y * ca), static_cast<float>(trk.vertex.z));
    vtx.setCov(par.residualVertexSigmaXY * par.residualVertexSigmaXY, 0.f, par.residualVertexSigmaXY * par.residualVertexSigmaXY, 0.f, 0.f, sigZ * sigZ);
    resTrack.updateWithVertex(vtx);
  }
  return true;
}

// A residual track with the TPC tables by the track (TPCMapParams.clusterBiasTable / centreTable): the reference fit (the TPC clusters
// measured near the sector edge and the centre line left out, no table; it selects the tracks), then trackTableLookups times the track
// prepared again with the tables decided per cluster at the prediction of that pass's own outward fit (DetectorTPC::prepareResidualTrack).
// false: rejected.
bool AlignmentSpec::prepareResidualTrackWithTables(const ResidualTrack& trk, bool useVertex, Track& resTrack)
{
  const auto gid = resTrack.gid;
  mTPC->setResidualReference(nullptr);
  if (!prepareResidualTrack(trk, useVertex, resTrack)) {
    return false;
  }
  for (int lookup = 0; lookup < std::max(1, TPCMapParams::Instance().trackTableLookups); ++lookup) {
    const auto reference = resTrack.track;
    resTrack = Track{};
    resTrack.gid = gid;
    mTPC->setResidualReference(&reference);
    const bool ok = prepareResidualTrack(trk, useVertex, resTrack);
    mTPC->setResidualReference(nullptr);
    if (!ok) {
      return false;
    }
  }
  return true;
}

void AlignmentSpec::process() // collisions
{
  ++mProcessingStats.nTF;
  for (auto* det : mDetectors) {
    det->prepareData(mRecoData);
  }
  LOGP(info, "Starting fits with {} threads", mNThreads);
  std::vector<gbl::GblTrajectory> gblTraj;
  std::vector<Track> resTracks;
  const auto primVertices = mRecoData->getPrimaryVertices();
  const auto primVer2TRefs = mRecoData->getPrimaryVertexMatchedTrackRefs();
  std::unordered_map<GTrackID, bool> ambigTable;
  const int nvRefs = primVer2TRefs.size();
  mProcessingStats.nPV += nvRefs - 1;
  for (int ivref = 0; ivref < nvRefs; ivref++) {
    // the last reference holds the tracks not attached to any vertex
    const PVertex* vtx = (ivref < nvRefs - 1) ? &primVertices[ivref] : nullptr;
    if (vtx) {
      auto zvAbs = std::abs(vtx->getZ());
      if ((mParams->PVZCut > 0.f && zvAbs > mParams->PVZCut) || (mParams->PVZCut < 0.f && zvAbs < -mParams->PVZCut)) {
        continue;
      }
    } else if (mParams->PVContributorsOnly) {
      continue;
    }
    if (mParams->verbose > 0) {
      LOGP(info, "processing vtref {} of {} with {} tracks, {}", ivref, nvRefs, primVer2TRefs[ivref].getEntries(), vtx ? vtx->asString() : std::string{});
    }
    bool useVertexConstraint = false;
    PVertex vtxRefit{};
    if (vtx && mParams->usePVConstraintMinTracks > 0 && vtx->getNContributors() >= mParams->usePVConstraintMinTracks && refitPV(*vtx, ivref, vtxRefit)) {
      mProcessingStats.nPVRefitAcc++;
      useVertexConstraint = true; // the tracks of this vertex are fitted with the vertex point
    }
    collectVertexTracks(primVer2TRefs[ivref], useVertexConstraint, ambigTable, resTracks);
    refitTracks(resTracks, useVertexConstraint);
    std::vector<std::vector<Track*>> commonVertexGroups;
    if (useVertexConstraint && !constrainWithVertex(vtxRefit, ivref, resTracks, commonVertexGroups)) {
      useVertexConstraint = false; // the tracks of this vertex are fitted w/o the vertex point
    }
    buildVertexTrajectories(resTracks, useVertexConstraint, commonVertexGroups, gblTraj);
  }
  LOGP(info, "Processing stats: {}", mProcessingStats.asString());
  mGBLStatSingle.print("Single-track");
  if (G4ElossTable::instance()) {
    const auto g4c = g4ElossCounts();
    LOGP(info, "G4 energy loss: {} propagation segments from the tables, {} with O2's silicon Bethe-Bloch (a material without a curve)", g4c[1], g4c[0]);
  }
  mGBLStatVertex.print("Multi-track ");
  writeMilleRecords(gblTraj);
}

// Book the tracks of one vertex reference for the refit, with an extra frame prebooked for the
// vertex point if the vertex constraint is requested.
void AlignmentSpec::collectVertexTracks(const V2TRef& trackRef, bool useVertexConstraint, std::unordered_map<GTrackID, bool>& ambigTable, std::vector<Track>& resTracks)
{
  const auto primVerGIs = mRecoData->getPrimaryVertexMatchedTracks();
  resTracks.clear();
  for (int src : mTrackSources) {
    const int start = trackRef.getFirstEntryOfSource(src), end = start + trackRef.getEntriesOfSource(src);
    for (int ti = start; ti < end; ti++) {
      const auto trackIndex = primVerGIs[ti];
      if (trackIndex.isAmbiguous()) {
        auto& ambSeen = ambigTable[trackIndex]; // an ambiguous track is accounted only with the 1st vertex it is attached to
        if (ambSeen) {
          continue;
        }
        ambSeen = true;
      }
      const auto& trPar = mRecoData->getTrackParam(trackIndex);
      if (!mFieldOFF && trPar.getPt() < mParams->minPt) {
        continue;
      }
      auto tgLA = std::abs(trPar.getTgl());
      if ((mParams->tgLCut > 0.f && tgLA > mParams->tgLCut) || (mParams->tgLCut < 0.f && tgLA < -mParams->tgLCut)) {
        continue;
      }
      ++mProcessingStats.nTrc;
      auto& tr = resTracks.emplace_back();
      tr.gid = trackIndex;
      tr.track = convertTrack<double>(trPar);
      tr.inputPar = tr.track;
      if (mFieldOFF && mParams->meanPtB0 > 0.) { // impose user pT for tracks at B0
        tr.track.setQ2Pt(1. / mParams->meanPtB0);
      }
      resetTrackCovariance(tr.track);
      tr.kfFit.chi2 = 0.f;       // the detectors accumulate the chi2 of their own points into it
      if (useVertexConstraint) { // reserve a frame for the eventual vertex point
        tr.info.emplace_back();
      }
    }
  }
}

// The tracks are accepted if the set of detectors which provided their points coincides with one of
// the requested combinations (any set if none was requested)
bool AlignmentSpec::isAcceptedDetCombination(DetID::mask_t contributing) const
{
  return mDetCombinations.empty() || std::find(mDetCombinations.begin(), mDetCombinations.end(), contributing) != mDetCombinations.end();
}

// Let every contributing detector add its points to the tracks (outward KF fit) and refit them inward, to the
// innermost point (or the slot of the vertex point). With CollGBLSeedITSOnly the inward refit starts from the outward state at the
// outermost ITS point and uses the ITS points only. A failed track has its gid cleared.
void AlignmentSpec::refitTracks(std::vector<Track>& resTracks, bool useVertexConstraint)
{
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(mNThreads)
#endif
  for (int itr = 0; itr < (int)resTracks.size(); itr++) {
    auto& track = resTracks[itr];
    const auto contributorsGID = mRecoData->getSingleDetectorRefs(track.gid);
    int nOK = 0;
    DetID::mask_t contributed;
    for (auto* det : mDetectors) { // in the order of the radial position
      const int detID = det->getO2DetID();
      if (detID >= 0 && track.gid.includesDet(detID)) {
        if (det->prepareTrack(mRecoData, contributorsGID, track)) {
          contributed.set(detID);
          nOK++;
          if (detID == DetID::ITS && mParams->CollGBLSeedITSOnly) { // the outward refit has just passed the outermost ITS point
            track.itsOutPar = track.track;
            track.itsOutFrame = (int)track.info.size() - 1;
          }
        } else if (mObligatoryDets[detID]) {
          nOK = 0; // the track is lost if an obligatory detector fails
          break;
        }
      }
    }
    if (!nOK || !isAcceptedDetCombination(contributed)) {
      track.gid.clear(); // mark as failed
      continue;
    }
    // the inward refit defines the GBL seed: over all the points, or over the ITS ones only, from the ITS outward state, so that the
    // seed is not biased by the (possibly misaligned) outer detectors
    int firstFrame = (int)track.info.size() - 1;
    if (track.itsOutFrame >= 0) {
      track.track = track.itsOutPar;
      firstFrame = track.itsOutFrame;
      track.kfLastFrame = firstFrame;
    }
    if (!track.fitTrack(firstFrame, useVertexConstraint ? 1 : 0, false, true)) {
      track.gid.clear(); // mark as failed
    } else {
      track.kfInnerPar = track.track;
    }
  }
}

// Refit the vertex with the refitted tracks and add the refitted vertex as the point prebooked in
// the info[0] slot of its contributors. Returns false if the vertex refit failed.
// Tracks selected for the composed trajectory use vtxMultiTrackRefCovScale so their reference
// states pass through the common vertex. Mode 1 also updates the remaining contributors with the
// unscaled vertex covariance for their individual trajectories. Mode 4 selects all contributors
// and splits them into groups of at most maxTracksPerMultiTrackPV, one composed trajectory each.
bool AlignmentSpec::constrainWithVertex(const PVertex& vtx, int ivref, std::vector<Track>& resTracks, std::vector<std::vector<Track*>>& commonVertexGroups)
{
  commonVertexGroups.clear();
  std::vector<uint8_t> useForCommonVertex(resTracks.size(), 0);
  int nCommonTracks{0};
  const int maxCommonTracks = mParams->useMultiTrackPVConstraint == 4 ? (int)resTracks.size() : mParams->maxTracksPerMultiTrackPV;
  if (mParams->useMultiTrackPVConstraint > 0) {
    for (size_t itr = 0; itr < resTracks.size() && nCommonTracks < maxCommonTracks; ++itr) {
      if (resTracks[itr].gid.isPVContributor()) {
        useForCommonVertex[itr] = 1;
        ++nCommonTracks;
      }
    }
  }
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(mNThreads)
#endif
  for (int itr = 0; itr < (int)resTracks.size(); itr++) {
    auto& track = resTracks[itr];
    if (!track.gid.isPVContributor()) {
      continue;
    }
    const bool useTrackForCommonVertex = useForCommonVertex[itr];
    const bool updateSingleTrack = mParams->useMultiTrackPVConstraint == 0 || (mParams->useMultiTrackPVConstraint == 1 && !useTrackForCommonVertex);
    if (!useTrackForCommonVertex && !updateSingleTrack) {
      continue;
    }
    const double covScale = useTrackForCommonVertex ? mParams->vtxMultiTrackRefCovScale : 1.;
    if (!track.updateWithVertex(vtx, covScale)) {
      LOGP(debug, "Failed to update track {} with {}", track.gid.asString(), vtx.asString());
      continue;
    }
  }
  std::vector<Track*> commonVertexTracks;
  for (size_t itr = 0; itr < resTracks.size(); ++itr) {
    if (useForCommonVertex[itr] && resTracks[itr].gid.isIndexSet() && !resTracks[itr].info.empty() && resTracks[itr].info.front().isVertex()) {
      commonVertexTracks.push_back(&resTracks[itr]);
    }
  }
  splitCommonVertexTracks(commonVertexTracks, commonVertexGroups);
  return true;
}

// Distribute the tracks selected for the common vertex over the composed trajectories: a single
// one, except in mode 4, where ceil(N / maxTracksPerMultiTrackPV) groups are filled round-robin, so
// that they have balanced sizes and no group collects e.g. only the tracks of one source. Each group
// gets its own free vertex: the groups are independent measurements of the same collision.
void AlignmentSpec::splitCommonVertexTracks(const std::vector<Track*>& tracks, std::vector<std::vector<Track*>>& commonVertexGroups) const
{
  commonVertexGroups.clear();
  if (tracks.empty()) {
    return;
  }
  const size_t maxPerGroup = std::max(2, mParams->maxTracksPerMultiTrackPV);
  const size_t nGroups = mParams->useMultiTrackPVConstraint == 4 ? (tracks.size() + maxPerGroup - 1) / maxPerGroup : 1;
  commonVertexGroups.resize(nGroups);
  for (size_t itr = 0; itr < tracks.size(); ++itr) {
    commonVertexGroups[itr % nGroups].push_back(tracks[itr]);
  }
}

// Create the GBL input of the tracks of one vertex: 1st, if the common vertex constraint is
// requested, a composed trajectory per group of the tracks whose prebooked info[0] slot holds the
// vertex point (a single group except in mode 4). Then the remaining tracks, each separately: those carrying the vertex point are
// fitted from it on, treating it as an ordinary measured point of this track only, the others from
// their 1st measured point.
void AlignmentSpec::buildVertexTrajectories(std::vector<Track>& resTracks, bool hasPVConstraint, const std::vector<std::vector<Track*>>& commonVertexGroups, std::vector<gbl::GblTrajectory>& gblTraj)
{
  // with several groups the mean vertex prior, added once per composed trajectory, is deweighted by
  // their number for it to count once per collision
  const double groupMVPriorCovScale = mParams->scaleMVPriorWithNTracks ? std::max<double>(1., commonVertexGroups.size()) : 1.;
  bool pvAccepted = false;
  for (const auto& group : commonVertexGroups) {
    if (const auto nAccepted = buildGBLVertex(group, gblTraj, groupMVPriorCovScale); nAccepted > 0) {
      pvAccepted = true;
      mProcessingStats.nTrcMultiPVAcc += nAccepted;
    }
  }
  if (pvAccepted) {
    mProcessingStats.nPVGBLAcc++;
  }
  auto inCommonVertex = [&commonVertexGroups](const Track* t) {
    return std::any_of(commonVertexGroups.begin(), commonVertexGroups.end(), [t](const auto& group) {
      return std::find(group.begin(), group.end(), t) != group.end();
    });
  };
  if (hasPVConstraint && mParams->useMultiTrackPVConstraint == 3) {
    return; // only multi-track trajectories are requested, no single-track ones
  }
  // per-track PV constraint: every track carrying the vertex point gets the mean vertex prior,
  // optionally deweighted by their number for the prior to count once per collision
  double mvPriorCovScale = 0.;
  const auto nWithVertex = std::count_if(resTracks.begin(), resTracks.end(), [&inCommonVertex](const Track& t) {
    return t.gid.isIndexSet() && !t.info.empty() && t.info.front().isVertex() && !inCommonVertex(&t);
  });
  if (nWithVertex > 0) {
    mvPriorCovScale = mParams->scaleMVPriorWithNTracks ? static_cast<double>(nWithVertex) : 1.;
  }
  for (auto& resTrack : resTracks) {
    if (!resTrack.gid.isIndexSet() || resTrack.info.empty()) {
      continue; // failed track
    }
    if (inCommonVertex(&resTrack)) {
      continue; // already accounted with the common vertex constraint
    }
    const bool hasVertex = resTrack.info.front().isVertex();
    if (buildGBLTrack(resTrack, resTrack.info.front().isValid() ? 0 : 1, gblTraj, hasVertex ? mvPriorCovScale : 0.)) {
      if (hasVertex) {
        ++mProcessingStats.nTrcSinglePVAcc;
      } else {
        ++mProcessingStats.nTrcNoPVAcc;
      }
    }
  }
}

// Append the trajectories of this TF to the Millepede binary, which is kept open for the whole run
void AlignmentSpec::writeMilleRecords(std::vector<gbl::GblTrajectory>& gblTraj)
{
  if (!mOutOpt[o2::alignrs::OutputOpt::MilleData]) {
    return;
  }
  if (!mMille) {
    mMilleOutName = mNLanes > 1 ? fmt::format("{}_{}.bin", mParams->milleBinFile, mLane) : fmt::format("{}.bin", mParams->milleBinFile);
    mMille = Mille::spawnMilleRecord(mMilleOutName, true);
  }
  for (auto& traj : gblTraj) {
    traj.milleOut(mMille);
  }
  LOGP(info, "Wrote {} trajectories to {}", gblTraj.size(), mMilleOutName);
}

void AlignmentSpec::updateTimeDependentParams(ProcessingContext& pc)
{
  mTimeInfo = pc.services().get<o2::framework::TimingInfo>();
  o2::base::GRPGeomHelper::instance().checkUpdates(pc);
  mTimeStamp = (o2::base::GRPGeomHelper::instance().getOrbitResetTimeMUS() + static_cast<long>(mTimeInfo.firstTForbit * o2::constants::lhc::LHCOrbitMUS)) * 1e-3;

  mFieldOFF = std::abs(o2::base::PropagatorD::Instance()->getNominalBz()) < 0.1;
  if (static bool initOnce{false}; !initOnce) {
    initOnce = true;
    initOnFirstTF();
  }
  if (mOutOpt[o2::alignrs::OutputOpt::ProcessData]) {
    if (Params::Instance().usePVConstraintMinTracks > 0 && !mCosmicsExt && !mV0Ext) { // cosmics do not come from the vertex; v0-ext: no mean vertex yet
      pc.inputs().get<o2::dataformats::MeanVertexObject*>("meanvtx");      // triggers finaliseCCDB
    }
    if (mTRD) {
      pc.inputs().get<o2::trd::CalVdriftExB*>("calvdexb"); // triggers finaliseCCDB
    }
    if (mTPC && !mCosmicsExt && !mResidualExt && !mV0Ext) { // cosmics, residual-ext, v0-ext: the static (or ideal) map, set per TF
      updateTPCCalibration(pc); // must precede initOnFirstTF: the drift calibration DOFs need the maps
    }
    if (mITS && (mCosmicsExt || mV0Ext)) {
      pc.inputs().get<o2::itsmft::TopologyDictionary*>("cldictITS"); // triggers finaliseCCDB (ITS3 is not supported for cosmics)
    }
  }
  for (auto* det : mDetectors) {
    det->setTimeStamp(mTimeStamp, !mOutOpt[o2::alignrs::OutputOpt::MilleData]);
  }
}

void AlignmentSpec::updateTPCCalibration(ProcessingContext& pc)
{
  mTPCVDriftHelper.extractCCDBInputs(pc);
  const auto* raw = pc.inputs().get<const char*>("corrMap");
  mTPC->setCorrMaps(&o2::gpu::TPCFastTransformPOD::get(raw));
  if (mTPCVDriftHelper.isUpdated()) {
    const auto& vd = mTPCVDriftHelper.getVDriftObject();
    LOGP(info, "TPC VDrift factor {} wrt reference {} and time offset correction {} wrt {} from source {}",
         vd.corrFact, vd.refVDrift, vd.timeOffsetCorr, vd.refTimeOffset, mTPCVDriftHelper.getSourceName());
    mTPC->setVDrift(vd);
    mTPCVDriftHelper.acknowledgeUpdate();
  }
}

// One-time initialisation, deferred to the 1st TF since it needs the geometry
void AlignmentSpec::initOnFirstTF()
{
  mParams = &Params::Instance();
  mParams->printKeyValues(true, true);
  if (mITS) {
    o2::its::GeometryTGeo::Instance()->fillMatrixCache(o2::math_utils::bit2Mask(o2::math_utils::TransformType::T2L, o2::math_utils::TransformType::L2G, o2::math_utils::TransformType::T2G));
  }
  if (mParams->corrType == static_cast<int>(o2::base::PropagatorD::MatCorrType::USEMatCorrTGeo) && mNThreads > 1) {
    // per-thread TGeo navigators: mutex-free material queries from the OpenMP regions (serial call, geometry is loaded)
    setGeoMaxThreads<o2::base::GeometryManager>(mNThreads);
  }
  if (!mParams->g4DedxFile.empty() &&
      !G4ElossTable::initialise(mParams->g4DedxFile, o2::base::PropagatorD::Instance()->getMatLUT(), mNThreads + 1)) {
    LOGP(fatal, "AlignParams.g4DedxFile {}: the G4 energy-loss table could not be initialised", mParams->g4DedxFile);
  }
  buildHierarchy();
  if (mITS) {
    if (!mParams->ITSSensRequest.empty()) {
      mITS->setRequestedChips(mParams->ITSSensRequest);
    }
  }
  if (mTPC) {
    mTPCParam = std::make_unique<o2::gpu::GPUParam>();
    mTPCParam->SetDefaults(o2::base::PropagatorD::Instance()->getNominalBz(), false);
    mTPC->setTPCParam(mTPCParam.get());
    mTPC->initCalib();
    if (const auto& mapGrid = TPCMapParams::Instance().grid; !mapGrid.empty()) {
      mTPCMap = std::make_unique<TPCMap>();
      if (!mTPCMap->init(mapGrid)) {
        LOGP(fatal, "Invalid TPC map grid {}", mapGrid);
      }
      LOGP(info, "TPC map residual on the grid {}: {} parameters", mapGrid, mTPCMap->getGrid().nParameters());
      const auto& mapPar = TPCMapParams::Instance();
      if (!mapPar.applyRes.empty() && !mTPCMap->loadValues(mapPar.applyRes)) {
        LOGP(fatal, "No parameter of the TPC map on {} in {}", mapGrid, mapPar.applyRes);
      }
      if (mTPCMap->hasClusterShift()) {
        LOGP(info, "TPC clusters shifted: map {} x {}, injected rotation about z {} rad, radial scale {}, z shift {} cm, z scale {}",
             mapPar.applyRes.empty() ? "none" : mapPar.applyRes, mapPar.applyScale, mapPar.injectRotZ, mapPar.injectScaleR, mapPar.injectShiftZ,
             mapPar.injectScaleZ);
        mTPC->setClusterShift(mTPCMap.get());
      }
    }
  }
  if (mTRD) {
    mTRD->initCalib();
  }  
  if (!mOutOpt[o2::alignrs::OutputOpt::MilleRes] && !mCosmicsExt && !mResidualExt && !mV0Ext) { // the vertexer is not used for cosmics / residual-ext / v0-ext
    initVertexer();
  }
}

void AlignmentSpec::initVertexer()
{
  if (mParams->usePVConstraintMinTracks <= 0) {
    return;
  }
  mVertexer.init();
}

// Derivatives of the prediction of one measured point (i.e. minus those of the residual, as Millepede
// expects) wrt all the global parameters it depends on:
// the rigid-body DOFs of the measurement leaf and of all its ancestors up to (excluding) the common
// root, followed by the calibration DOFs of the direct parent of the leaf.
// The base derivative is computed in the tracking frame while the alignment is done in the local
// one, dr/da_(LOC) = dr/da_(TRK) * da_(TRK)/da_(LOC), and is then transported level by level with
// the local-to-parent jacobian of each child.
AlignmentSpec::PointGlobals AlignmentSpec::buildPointGlobals(const FrameInfoExt& frame, const TrackD& wTrk, std::vector<Volume*>& contributingVolumes)
{
  const auto volIt = mChip2Hiearchy.find(frame.label); // as assigned by the detector owning the frame
  if (volIt == mChip2Hiearchy.end()) {
    LOGP(fatal, "Cannot find global label: {}", frame.label.asString());
  }
  auto* tileVol = volIt->second;
  const auto derCtx = makeDerivativeContext(frame, wTrk);

  // count rigid body columns: only volumes with real DOFs (not DOFPseudo).
  // The chain walks up to the common root of all detectors, which owns no DOFs: the top
  // volume of the detector is therefore included, its DOFs being free or fixed as configured.
  int nColRB{0};
  for (const auto* v = tileVol; v && !v->isRoot(); v = v->getParent()) {
    if (v->getRigidBody()) {
      nColRB += v->getRigidBody()->nDOFs();
    }
  }

  // count calibration columns
  const auto* sensorVol = tileVol->getParent();
  const auto* calibSet = sensorVol ? sensorVol->getCalib() : nullptr;
  const int nCalib = calibSet ? calibSet->nDOFs() : 0;
  // the TPC map residual: sparse, only the nodes around the point
  const int nMap = (mTPCMap && frame.detIdx == Detector::DetTPC) ? TPCMap::NGlobals : 0;

  PointGlobals globals{{}, Eigen::MatrixXd::Zero(2, nColRB + nCalib + nMap)};
  globals.labels.reserve(nColRB + nCalib + nMap);
  Eigen::Index curCol{0};

  // 1) tile: TRK -> LOC via precomputed T2L and J_L2T
  Matrix26 der = getLeafRigidBodyDerivatives(*tileVol, frame, derCtx);
  if (tileVol->getRigidBody()) {
    const int nd = tileVol->getRigidBody()->nDOFs();
    for (int iDOF = 0; iDOF < nd; ++iDOF) {
      globals.labels.push_back(tileVol->getLabel().rawGBL(iDOF));
    }
    globals.der.middleCols(curCol, nd) = der;
    curCol += nd;
  }

  // 2) chain through parents: child's J_L2P
  for (const auto* child = tileVol; child->getParent() && !child->getParent()->isRoot(); child = child->getParent()) {
    der *= child->getJL2P();
    const auto* parent = child->getParent();
    if (parent->getRigidBody()) {
      const int nd = parent->getRigidBody()->nDOFs();
      for (int iDOF = 0; iDOF < nd; ++iDOF) {
        globals.labels.push_back(parent->getLabel().rawGBL(iDOF));
      }
      globals.der.middleCols(curCol, nd) = der;
      curCol += nd;
    }
  }

  // 3) calibration derivatives (apply directly on the whole sensor, not on individual tiles).
  // The label is that of the calibration time slot of the processed TF, the DOFs of every slot
  // being independent parameters of the fit.
  if (calibSet) {
    const int nd = calibSet->nDOFs();
    Eigen::MatrixXd calDer(2, nd);
    calibSet->fillDerivatives(derCtx, calDer);
    const auto& calibLbl = sensorVol->getActiveCalibLabel();
    for (int iDOF = 0; iDOF < nd; ++iDOF) {
      globals.labels.push_back(calibLbl.rawGBL(iDOF));
    }
    globals.der.middleCols(curCol, nd) = calDer;
    curCol += nd;
  }
  // 4) the TPC map residual
  if (nMap) {
    globals.labels.resize(curCol + nMap);
    mTPCMap->fillGlobals(frame, derCtx, globals.labels.data() + curCol, globals.der.middleCols(curCol, nMap));
    curCol += nMap;
  }
  if (frame.tiltDz != 0.f) {
    // TRD: the z of the tracklet is the pad-row centre, it moves with the chamber (row 1). The tilt-corrected y depends on it too:
    // y_meas = y_trklt - tilt * (z_row - z_trk), so a displacement that changes the z residual by dz changes the y residual by -tilt * dz.
    // Without the correction (track more than a pad length off) y does not depend on the row z: tiltDz = 0.
    globals.der.row(0) -= frame.tiltDz * globals.der.row(1);
  }
  if (!globals.labels.empty()) {
    for (auto* volume = tileVol; volume && !volume->isRoot(); volume = volume->getParent()) {
      if (std::find(contributingVolumes.begin(), contributingVolumes.end(), volume) == contributingVolumes.end()) {
        contributingVolumes.push_back(volume);
      }
    }
  }
  return globals;
}

void AlignmentSpec::buildHierarchy()
{
  // all detectors share a single hierarchy: the top volume of every detector is a branch of a
  // fictitious root. The root owns no rigid-body DOFs, hence the branches, which may belong to
  // detectors as unrelated as the mean vertex and the TPC, are not mutually constrained.
  mHierarchy = Volume::makeRoot();
  for (auto* det : mDetectors) {
    if (det->getDetIdx() == Detector::DetPVT && (mParams->usePVConstraintMinTracks <= 0 || mCosmicsExt)) {
      continue; // w/o the PV constraint (and for cosmics) the mean vertex is neither used nor aligned
    }
    // the calibration slots must be known before the hierarchy is built: a detector calibrated per
    // time slot prepares the labels of all its slots on the volume owning the DOFs
    det->loadTimeSlots();
    det->attachTo(mHierarchy.get(), mChip2Hiearchy);
  }
  const bool withPVT = mPVT->getTopVolume() != nullptr;
  if (withPVT) {
    LOGP(info, "Mean vertex prior: {}", mPVT->getMeanVertexCCDB().asString());
  }

  if (!mParams->dofConfigJson.empty()) {
    // a rule may e.g. fix the mean vertex position (calib type meanvertex), as well as fix or free the
    // top volume of any detector: no DOF is fixed or freed by the hierarchy construction itself
    Volume::applyDOFConfig(mHierarchy.get(), mParams->dofConfigJson);
  }
  executeConfigMacro(); // the user macro overrides whatever the JSON configuration has set

  mHierarchy->finalise();
  for (auto* det : mDetectors) {
    if (det->getTopVolume() != nullptr) {
      LOGP(info, "DOF summary of {} (NFreeRB/NFreeCalib/Nvolumes):\n{}", det->getDetName(), det->reportDOFSummary());
    }
  }
  if (withPVT) {
    mPVT->updateFreeDOFs();
    if (mPVT->getFreeDOFLabels().empty()) {
      LOGP(info, "Mean vertex position and slope are fixed, they are imposed as a prior w/o being aligned");
    }
  }
  if (!mParams->misAlgJson.empty()) { // validated against the final DOF configuration, and needed at every stage
    mMisalignment = MisalignmentConfig::load(mHierarchy.get(), mParams->misAlgJson, !mOutOpt[o2::alignrs::OutputOpt::ProcessData] || mUseMC);
  }
  // the steering files (mp2tree.txt/mp2con.txt/mp2param.txt) are written from endOfStream(), not here:
  // with ProcessData, Volume::getDataCounter() is only final once every TF of this lane is processed;
  // without it (standalone MilleSteer), endOfStream() is reached after the single, guaranteed run()
  // call of the NoInpDummyOutSpec companion, so there is no need to write them already at this point.
}

void AlignmentSpec::writeMilleSteerFiles(bool statWeighted)
{
  std::ofstream tree(mParams->milleTreeFile);
  mHierarchy->writeTree(tree);
  std::ofstream cons(mParams->milleConFile);
  ModeEquationOptions modeOpt;
  modeOpt.sensorProjection = mParams->modeSensorProjection;
  modeOpt.relativeToGroupRoots = mParams->groupModesRelToRoots;
  mHierarchy->writeRigidBodyConstraints(cons, statWeighted, modeOpt);
  if (mTPCMap && TPCMapParams::Instance().gauge) {
    mTPCMap->writeConstraints(cons);
  }
  std::ofstream par(mParams->milleParamFile);
  if (!mParams->startFromMilleRes.empty()) {
    std::map<uint32_t, std::string> comments; // trailing '!' comments of the input millepede.res, if any
    const auto start = Volume::readMillepedeResults(mParams->startFromMilleRes, &comments);
    std::set<uint32_t> written;
    mHierarchy->writeParameters(par, &start, &written);
    // DOFs of the starting solution not parametrised by the current config: kept as fixed parameters at their
    // starting values, so that the following pede run reports them in millepede.res (needed by MilleRes)
    size_t nExtra = 0;
    for (const auto& [label, value] : start) {
      if (!written.count(label)) {
        const auto cit = comments.find(label);
        par << std::format("{:<10} {:>+15g} {:>+15g} ! F startFromMilleRes{}{}\n", label, value, -1.0,
                           cit != comments.end() ? " " : "", cit != comments.end() ? cit->second : "");
        ++nExtra;
      }
    }
    LOGP(info, "{} parameters of {} not in the current DOF configuration are written as fixed", nExtra, mParams->startFromMilleRes);
  } else {
    mHierarchy->writeParameters(par);
  }
  if (mTPCMap) {
    mTPCMap->writeParameters(par, TPCMapParams::Instance().presigma);
  }
}

bool AlignmentSpec::loadVolumeStatistics(const std::string& fname)
{
  TFile statIn(fname.c_str());
  if (statIn.IsZombie()) {
    LOGP(warn, "useStatWeightedMeanConstraints: cannot open statInFile '{}'", fname);
    return false;
  }
  auto* stats = statIn.Get<o2::alignrs::ProcessingStats>("ProcessingStats");
  if (!stats) {
    LOGP(warn, "useStatWeightedMeanConstraints: no ProcessingStats object in statInFile '{}'", fname);
    return false;
  }
  int nSet = 0, nTot = 0;
  mHierarchy->traverse([&](Volume* volume) {
    ++nTot;
    const auto it = stats->nTrcByLabel.find(static_cast<int>(volume->getLabel().raw(0)));
    if (it != stats->nTrcByLabel.end()) {
      volume->setDataCounter(it->second);
      ++nSet;
    }
  });
  if (nSet != nTot) {
    // a mean-of-children equation normalises by the sum of its contributors' counts: a volume missing
    // from statInFile is indistinguishable from one that genuinely saw zero tracks, so it would be
    // given zero weight instead of being excluded from the weighting altogether, silently skewing the
    // equation towards whichever contributors happened to be covered. Treat any gap as unusable.
    LOGP(warn, "useStatWeightedMeanConstraints: statInFile '{}' covers only {} of this hierarchy's {} volumes; treating its counts as unusable and falling back to an equal split", fname, nSet, nTot);
    return false;
  }
  LOGP(info, "useStatWeightedMeanConstraints: loaded per-volume track counts for all {} volumes from '{}'", nSet, fname);
  return true;
}

bool AlignmentSpec::getTransportJacobian(const TrackD& track, double xTo, double alphaTo, gbl::Matrix5d& jac, gbl::Matrix5d& err, bool invertFirst, int eLossSign)
{
  auto prop = o2::base::PropagatorD::Instance();
  const auto minStep = std::sqrt(std::numeric_limits<double>::epsilon());
  const gbl::Vector5d x0(track.getParams());

  auto propagate = [&](gbl::Vector5d& p) -> bool {
    TrackD tmp(track);
    for (int i{0}; i < track::kNParams; ++i) {
      tmp.setParam(p[i], i);
    }
    // the reference is propagated together with the track, hence it must restart from the
    // unperturbed state at every call
    o2::track::TrackParD ref(track), *refLin = mParams->useStableRef ? &ref : nullptr;
    if (invertFirst) {
      tmp.invert();
      ref.invert();
    }
    if (!propagateToAlphaXMat(tmp, refLin, alphaTo, xTo, false, mParams->maxSnp, mParams->maxStep, 1, static_cast<o2::base::PropagatorD::MatCorrType>(mParams->corrType), nullptr, eLossSign)) {
      return false;
    }
    p = gbl::Vector5d(tmp.getParams());
    return true;
  };

  for (int iPar{0}; iPar < track::kNParams; ++iPar) {
    // step size
    double h = std::min(mParams->ridderMaxIniStep[iPar], std::max(minStep, std::abs(track.getParam(iPar)) * mParams->ridderRelIniStep[iPar]) * std::pow(mParams->ridderShrinkFac, mParams->ridderMaxExtrap / 2));
    ;
    // romberg tableu
    Eigen::MatrixXd cur(track::kNParams, mParams->ridderMaxExtrap);
    Eigen::MatrixXd pre(track::kNParams, mParams->ridderMaxExtrap);
    double normErr = std::numeric_limits<double>::max();
    gbl::Vector5d bestDeriv = gbl::Vector5d::Constant(std::numeric_limits<double>::max());
    for (int iExt{0}; iExt < mParams->ridderMaxExtrap; ++iExt) {
      gbl::Vector5d xPlus = x0, xMinus = x0;
      xPlus(iPar) += h;
      xMinus(iPar) -= h;
      if (!propagate(xPlus) || !propagate(xMinus)) {
        // a perturbed track may leave the propagation limits (maxSnp): at the 1st extrapolation the step is shrunk (down to minStep)
        // and retried; at a later one the best estimate so far is kept
        bool ok = false;
        if (iExt == 0) {
          for (int iShrink = 0; iShrink < 12 && !ok && h / mParams->ridderShrinkFac >= minStep; ++iShrink) {
            h /= mParams->ridderShrinkFac;
            xPlus = x0;
            xMinus = x0;
            xPlus(iPar) += h;
            xMinus(iPar) -= h;
            ok = propagate(xPlus) && propagate(xMinus);
          }
        }
        if (!ok) {
          if (iExt > 0) {
            break; // bestDeriv holds the estimate of the previous extrapolations
          }
          return false;
        }
      }
      cur.col(0) = (xPlus - xMinus) / (2.0 * h);
      if (!iExt) {
        bestDeriv = cur.col(0);
      }
      // shrink step in next iteration
      h /= mParams->ridderShrinkFac;
      // richardson extrapolation
      double fac = mParams->ridderShrinkFac * mParams->ridderShrinkFac;
      for (int k{1}; k <= iExt; ++k) {
        cur.col(k) = (fac * cur.col(k - 1) - pre.col(k - 1)) / (fac - 1.0);
        fac *= mParams->ridderShrinkFac * mParams->ridderShrinkFac;
        double e = std::max((cur.col(k) - cur.col(k - 1)).norm(), (cur.col(k) - pre.col(k - 1)).norm());
        if (e <= normErr) {
          normErr = e;
          bestDeriv = cur.col(k);
          if (normErr < mParams->ridderEps) {
            break;
          }
        }
      }
      if (normErr < mParams->ridderEps) {
        break;
      }
      // check stability
      if (iExt > 0) {
        double tableauErr = (cur.col(iExt) - pre.col(iExt - 1)).norm();
        if (tableauErr >= 2.0 * normErr) {
          break;
        }
      }
      std::swap(cur, pre);
    }
    if (bestDeriv.isApproxToConstant(std::numeric_limits<double>::max())) {
      return false;
    }
    jac.col(iPar) = bestDeriv;
    err.col(iPar) = gbl::Vector5d::Constant(normErr);
  }

  if (jac.isIdentity(1e-8)) {
    LOGP(error, "Near jacobian idendity for taking track from {} to {}", track.getX(), xTo);
    return false;
  }

  return true;
}

double AlignmentSpec::getPathX2X0(const Track& resTrack, int ipStart, int eLossSign) const
{
  auto prop = o2::base::PropagatorD::Instance();
  TrackD trk = resTrack.track;
  track::TrackLTIntegral lt;
  lt.setTimeNotNeeded();
  bool first = true, inverted = false;
  for (int ip = ipStart; ip < static_cast<int>(resTrack.info.size()); ++ip) {
    const auto& frame = resTrack.info[ip];
    if (!frame.isValid()) {
      continue;
    }
    if (first) { // the track is at this point
      first = false;
      continue;
    }
    if (resTrack.invertAt >= 0 && !inverted && ip >= resTrack.invertAt) {
      trk.invert();
      inverted = true;
    }
    if (!propagateToAlphaXMat(trk, nullptr, frame.alpha, frame.x, false, mParams->maxSnp, mParams->maxStep, 1, static_cast<o2::base::PropagatorD::MatCorrType>(mParams->corrType), &lt, eLossSign)) {
      break; // the steps of the trajectory will fail there too
    }
  }
  return lt.getX2X0();
}

bool AlignmentSpec::needsSplitScatterer(const TrackD& track, const FrameInfoExt& frame, double& xMid, double& alphaMid, bool lastPoint, float* msFull, int eLossSign) const
{
  // the last point: split whenever the step has a radial extent, a smaller gap than this is treated as no material
  constexpr double MinDRLastPoint = 0.1;
  auto prop = o2::base::PropagatorD::Instance();
  TrackD trial = track;
  track::TrackLTIntegral ltTrial;
  ltTrial.setTimeNotNeeded();
  if (!propagateToAlphaXMat(trial, nullptr, frame.alpha, frame.x, false, mParams->maxSnp, mParams->maxStep, 1, static_cast<o2::base::PropagatorD::MatCorrType>(mParams->corrType), &ltTrial, eLossSign)) {
    return false; // let the real propagation below fail and report it
  }
  const double rPrev = track.getR();
  const double rNext = trial.getR();
  const double minDR = lastPoint ? MinDRLastPoint : mParams->splitMSStepMinDX;
  if (std::abs(rNext - rPrev) <= minDR) {
    return false;
  }
  const float msErrTrial = getMSAngle(trial, ltTrial.getX2X0(), mMSLogX2X0, mParams->msLogMinX2X0);
  if (msFull) {
    *msFull = msErrTrial;
  }
  const float minMSErr = lastPoint ? mParams->minMS : mParams->splitMSThreshold;
  if (msErrTrial <= minMSErr) {
    return false;
  }
  const double rMid = 0.5 * (rPrev + rNext);
  alphaMid = track.getAlpha(); // the split point stays in the pre-step tracking frame
  if (!lastPoint) {
    return track.getXatLabR(rMid, xMid, prop->getNominalBz());
  }
  // the last point: the mid point must be reachable, in the pre-step frame or else in the frame of `frame`
  const auto reachable = [&](const TrackD& from, double alpha) {
    TrackD probe = from;
    return probe.getXatLabR(rMid, xMid, prop->getNominalBz()) &&
           prop->propagateToAlphaX(probe, nullptr, alpha, xMid, false, mParams->maxSnp, mParams->maxStep, 1, o2::base::PropagatorD::MatCorrType::USEMatCorrNONE);
  };
  if (reachable(track, alphaMid)) {
    return true;
  }
  TrackD rotated = track;
  if (!rotated.rotateParam(frame.alpha)) {
    return false;
  }
  alphaMid = frame.alpha;
  return reachable(rotated, alphaMid);
}

bool AlignmentSpec::refitPV(const PVertex& vtxOrig, int ivref, PVertex& vtxRefit)
{
  // Refit the vertex independently of the tracks prepared for the alignment: every PV contributor is
  // refitted with its own ITS clusters only (DetectorITS::refitITSTrack). The contributors failing the
  // refit or the Params::minPtPV / Params::minITSClsPV cuts stay in the pool of prepareVertexRefit
  // (with their original parameters) but are masked out of the vertex fit.
  if (!mITS) {
    return false;
  }
  const auto& vtref = mRecoData->getPrimaryVertexMatchedTrackRefs()[ivref];
  const auto trackIndex = mRecoData->getPrimaryVertexMatchedTracks();
  std::vector<o2::track::TrackParCov> tracks, tracksPVRefit;
  std::vector<GTrackID> gidsITS;
  tracks.reserve(vtxOrig.getNContributors());
  gidsITS.reserve(vtxOrig.getNContributors());
  for (int itr = vtref.getFirstEntry(), itLim = itr + vtref.getEntries(); itr < itLim; itr++) {
    const auto tid = trackIndex[itr];
    if (tid.isPVContributor() && mRecoData->isTrackSourceLoaded(tid.getSource())) {
      tracks.emplace_back().setPID(mRecoData->getTrackParam(tid).getPID());
      gidsITS.push_back(mRecoData->getITSContributorGID(tid));
    }
  }
  int nUsed = 0, ntr = (int)tracks.size();
#ifdef WITH_OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(mNThreads) reduction(+ : nUsed)
#endif
  for (int itr = 0; itr < ntr; itr++) {
    const auto& gid = gidsITS[itr];
    bool ok = gid.isIndexSet() && mRecoData->getITSTrack(gid).getNClusters() >= mParams->minITSClsPV &&
              (mFieldOFF || mRecoData->getITSTrack(gid).getPt() >= mParams->minPtPV);
    if (!ok || !mITS->refitITSTrack(mRecoData, gid, tracks[itr])) {
      tracks[itr].invalidate(); // mark as failed
      continue;
    }
    nUsed++;
  }
  if (nUsed < mParams->usePVConstraintMinTracks) {
    LOGP(debug, "Abandon the refit of {} #{}: only {} contributors are usable", vtxOrig.asString(), ivref, nUsed);
    return false;
  }
  // copy validated tracks to the vector used for the vertex refit
  tracksPVRefit.reserve(nUsed);
  for (const auto& tr : tracks) {
    if (tr.isValid()) {
      tracksPVRefit.push_back(tr);
    }
  }
  ++mProcessingStats.nPVRefitTried;
  if (!mVertexer.prepareVertexRefit(tracksPVRefit, vtxOrig)) {
    ++mProcessingStats.nPVRefitFailed;
    LOGP(debug, "Failed to prepare the refit of {} #{} with {} selected tracks", vtxOrig.asString(), ivref, nUsed);
    return false;
  }
  // refitVertexFull (rather than refitVertex) is used since the alignment may shift the vertex
  vtxRefit = mVertexer.refitVertexFull({}, vtxOrig);
  if (vtxRefit.getChi2() < 0.f) {
    ++mProcessingStats.nPVRefitFailed;
    LOGP(debug, "Failed to refit {} #{} with {} selected tracks", vtxOrig.asString(), ivref, nUsed);
    return false;
  }
  if (mParams->verbose > 0) {
    LOGP(info, "refitted vtref {}: {} (original: {})", ivref, vtxRefit.asString(), vtxOrig.asString());
  }
  return true;
}

// Fill the GBL points of the track frames from the ipStart slot outward (resTrack.track must be the
// state at the ipStart frame). The measurement residuals are stored in resTrack.points.
// skipFirstMeas: add no measurement on the 1st accounted point, used for the common vertex point of
// a composed trajectory, whose position enters via the inner transformation instead.
bool AlignmentSpec::fillGBLPoints(Track& resTrack, int ipStart, bool skipFirstMeas, std::vector<gbl::GblPoint>& points, std::vector<Volume*>& contributingVolumes, GBLStat& gblStat, double mvPriorCovScale, std::vector<DbgPoint>* dbgPoints)
{
  const int np = (int)resTrack.info.size();
  if (np - ipStart < mParams->minGBLPoints) {
    return false;
  }
  auto prop = o2::base::PropagatorD::Instance();
  // sign of the energy-loss correction of the steps (Propagator signCorr): 0 = from the direction of x (outward = loss), for a track
  // from the vertex; a cosmic is followed in the time order of the muon (top leg first) through both parametrisations, every step a loss
  const int eLossSign = resTrack.invertAt >= 0 ? -1 : 0;
  mMSLogX2X0 = mParams->msLogX2X0;
  if (mParams->msLogWholePath) {
    mMSLogX2X0 = std::max(1e-6, getPathX2X0(resTrack, ipStart, eLossSign));
    ++gblStat.nPathX2X0;
    gblStat.pathX2X0Sum += mMSLogX2X0;
  }
  // the slot of the last GBL point: the step to it is split (its material on the mid point), the point itself carries no scatterer.
  // It is the last valid slot, or the 1st of the trailing valid slots at its position (further measurements on the same point),
  // except across the inversion of a cosmic, where the frames are never merged
  int ipLast = np - 1;
  while (ipLast > ipStart && !resTrack.info[ipLast].isValid()) {
    --ipLast;
  }
  for (int ip = ipLast - 1; ip >= ipStart; --ip) {
    const auto& prev = resTrack.info[ip];
    if (!prev.isValid()) {
      continue;
    }
    if ((resTrack.invertAt >= 0 && ip < resTrack.invertAt && ipLast >= resTrack.invertAt) ||
        !isSamePosition(prev.x, prev.alpha, resTrack.info[ipLast].x, resTrack.info[ipLast].alpha)) {
      break;
    }
    ipLast = ip;
  }
  auto wTrk = resTrack.track; // working copy, the seed must be preserved
  o2::track::TrackParD trkRef, *refLin = nullptr;
  if (mParams->useStableRef) {
    refLin = &(trkRef = wTrk);
  }
  // Preserve the contributor source as well as its index for the MC-based exact ITS3 misalignment simulation
  const auto itsGID = (resTrack.gid.isIndexSet() && mRecoData) ? mRecoData->getITSContributorGID(resTrack.gid) : GTrackID{}; // no RecoContainer for residual-ext
  points.clear();
  points.reserve(np - ipStart);
  resTrack.points.clear();
  resTrack.points.reserve(np - ipStart);
  if (dbgPoints) {
    dbgPoints->clear();
    dbgPoints->reserve(np - ipStart);
  }
  track::TrackLTIntegral lt;
  lt.setTimeNotNeeded();
  bool inverted = false; // cosmics: the parametrisation was inverted at resTrack.invertAt
  float prevMsErr = 0.f;  // scattering angle on the previous GBL point (0: none)
  TrackD prevTrk;         // track at the previous GBL point
  for (int ip = ipStart; ip < np; ++ip) {
    const auto& frame = resTrack.info[ip];
    if (!frame.isValid()) {
      continue;
    }
    gbl::Matrix5d err = gbl::Matrix5d::Identity(), jacALICE = gbl::Matrix5d::Identity(), jacGBL = gbl::Matrix5d::Identity();
    float msErr = 0.f;
    double msX2X0 = 0.; // x/X0 of the scatterer of this point: the material since the previous scatterer (Params::minScatX2X0)
    // a cosmic changes the direction of the parametrisation at the step from its top to its bottom leg
    const bool invertHere = !points.empty() && resTrack.invertAt >= 0 && !inverted && ip >= resTrack.invertAt;
    // A frame at the position of the previous point is a further measurement on that point: a zero step has no transport jacobian
    // GBL could interpolate with.
    const bool samePoint = !points.empty() && !invertHere && isSamePosition(frame.x, frame.alpha, wTrk.getX(), wTrk.getAlpha());
    if (!points.empty() && !samePoint) { // not the 1st accounted point: step to it
      // numerically calculates the transport jacobian from prev. point to this point
      // then we actually do the step to the point and accumulate the material
      auto stepTo = [&](double xTo, double alphaTo, float& msErrOut, bool invertFirst) -> bool {
        const auto logFail = [&](const char* what) {
          mLastFailedPropPoint = ip;
          if (mParams->verbose > 2) {
            LOGP(info, "PROPFAIL {} ip {} of {} invertAt {} invertFirst {} from x {:.3f} alpha {:.4f} y {:.3f} z {:.3f} snp {:.4f} tgl {:.4f} q2pt {:.5f} to x {:.3f} alpha {:.4f} det {} road {} yCl {:.3f} zCl {:.3f}", what, ip, np,
                 resTrack.invertAt, invertFirst, wTrk.getX(), wTrk.getAlpha(), wTrk.getY(), wTrk.getZ(), wTrk.getSnp(), wTrk.getTgl(), wTrk.getQ2Pt(), xTo, alphaTo, int(frame.detIdx), frame.isTPCRoad(),
                 frame.cluster.getY(), frame.cluster.getZ());
          }
        };
        const TrackD trkFrom = wTrk; // the jacobian is wrt the parameters before the eventual inversion
        if (!getTransportJacobian(wTrk, xTo, alphaTo, jacALICE, err, invertFirst, eLossSign)) {
          ++gblStat.failedProp;
          logFail("jacobian");
          return false;
        }
        if (invertFirst) {
          wTrk.invert();
          if (refLin) {
            refLin->invert();
          }
        }
        const double rFrom = wTrk.getR();
        if (!propagateToAlphaXMat(wTrk, refLin, alphaTo, xTo, false, mParams->maxSnp, mParams->maxStep, 1, static_cast<o2::base::PropagatorD::MatCorrType>(mParams->corrType), &lt, eLossSign)) {
          ++gblStat.failedProp;
          logFail("step");
          return false;
        }
        double x2x0 = lt.getX2X0();
        if (mParams->msExtraX2X0 > 0.f && mParams->msExtraRMax > mParams->msExtraRMin) { // test: material missing from the LUT (Params::msExtraX2X0)
          const double at = std::abs(wTrk.getTgl());
          if (at >= mParams->msExtraTglMin && at < mParams->msExtraTglMax) {
            const double r0 = std::min(rFrom, double(wTrk.getR())), r1 = std::max(rFrom, double(wTrk.getR()));
            const double overlap = std::min(r1, double(mParams->msExtraRMax)) - std::max(r0, double(mParams->msExtraRMin));
            if (overlap > 0.) {
              x2x0 += mParams->msExtraX2X0 * overlap / (mParams->msExtraRMax - mParams->msExtraRMin);
              ++gblStat.msExtra;
            }
          }
        }
        msErrOut = getMSAngle(wTrk, x2x0, mMSLogX2X0, mParams->msLogMinX2X0);
        msX2X0 = x2x0;
        jacGBL = toGBLOrder(jacALICE);
        if (useCurvQP()) {
          jacGBL = toCurvQP(jacGBL, trkFrom, wTrk);
        }
        return true;
      };
      // a step spanning a wide radial gap with significant crossed material (e.g. the ITS-TPC
      // transition) gets its scatterer split in two instead of lumping it all at `frame`: a single
      // scatterer there would have zero lever arm to `frame` but the full gap as lever arm to the
      // previous point, biasing the correlation GBL builds between the kink and the two offsets.
      // The step to the last point is split whenever it crosses material, with the scattering of the whole step on the mid point:
      // none can be put at the last point itself (see hasScatterer below). If that is not possible the step is made unsplit and
      // counted in GBLStat::lastMSLost.
      double xMid = 0.;
      double alphaMid = 0.;
      const bool lastPoint = ip == ipLast;
      float msFull = 0.f;
      bool split = !invertHere && needsSplitScatterer(wTrk, frame, xMid, alphaMid, lastPoint, &msFull, eLossSign); // not at the inversion: the gap there is the whole interior of the detector
      float msErr1 = 0.f;
      if (split && lastPoint) { // the mid step was checked to be reachable; should it still fail, the step is made unsplit
        const auto wTrkSave = wTrk;
        const auto refSave = trkRef;
        const auto ltSave = lt;
        const int failedPropSave = gblStat.failedProp;
        const int lastFailedSave = mLastFailedPropPoint;
        if (!stepTo(xMid, alphaMid, msErr1, false)) {
          wTrk = wTrkSave;
          trkRef = refSave;
          lt = ltSave;
          gblStat.failedProp = failedPropSave;
          mLastFailedPropPoint = lastFailedSave;
          split = false;
        }
      } else if (split && !stepTo(xMid, alphaMid, msErr1, false)) {
        return false;
      }
      if (lastPoint && !split && msFull > mParams->minMS) {
        ++gblStat.lastMSLost;
      }
      if (split) {
        if (lastPoint) {
          msErr1 = msFull;
        }
        // the mid point is pushed unconditionally so that the frame's point below always gets its
        // jacobian from the immediately preceding list point (this leg's, not the full prev->frame
        // transport): a bare point with no scatterer is a legitimate no-op transport node for GBL.
        gbl::GblPoint midPoint(jacGBL);
        if (msErr1 > mParams->minMS) {
          midPoint.addScatterer(Eigen::Vector2d::Zero(), getScatteringPrecision(wTrk, msErr1));
          lt.clearFast(); // clear only if accounted; otherwise let it roll into the 2nd leg, as elsewhere
        }
        if (dbgPoints) {
          auto& dp = dbgPoints->emplace_back();
          dp.x = wTrk.getX();
          dp.alpha = wTrk.getAlpha();
          dp.snp = wTrk.getSnp();
          dp.q2ptRef = wTrk.getQ2Pt();
          dp.tglRef = wTrk.getTgl();
          dp.flags = msErr1 > mParams->minMS ? DbgPoint::HasKink : 0;
        }
        points.push_back(midPoint);
      } else if (invertHere && mParams->cosmJunctionAtPCA) {
        // the junction of the legs at the closest approach to the beam line: in the frame along the track direction the closest
        // approach is at x ~ 0 (snp ~ 0 there, always reachable); the top half of the interior material goes on this point
        const double alphaPCA = wTrk.getPhi();
        TrackD tmp = wTrk;
        if (tmp.rotateParam(alphaPCA) && tmp.getX() > 2.) {
          float msErr1 = 0.f;
          if (!stepTo(0., alphaPCA, msErr1, false)) {
            return false;
          }
          gbl::GblPoint midPoint(jacGBL);
          if (msErr1 > mParams->minMS) {
            midPoint.addScatterer(Eigen::Vector2d::Zero(), getScatteringPrecision(wTrk, msErr1));
            lt.clearFast();
          }
          if (dbgPoints) {
            auto& dp = dbgPoints->emplace_back();
            dp.x = wTrk.getX();
            dp.alpha = wTrk.getAlpha();
            dp.snp = wTrk.getSnp();
            dp.q2ptRef = wTrk.getQ2Pt();
            dp.tglRef = wTrk.getTgl();
            dp.flags = msErr1 > mParams->minMS ? DbgPoint::HasKink : 0;
          }
          points.push_back(midPoint);
        }
      }
      if (!stepTo(frame.x, frame.alpha, msErr, invertHere)) {
        return false;
      }
      inverted |= invertHere;
      // A cosmic whose bottom leg has a single point: the junction step is also the last step. It is not split (the gap is the
      // interior of the detector) and the last point carries no scatterer, so its material goes on the last top-leg point,
      // combined with the scatterer already there; with only the first point before it, it is lost and counted.
      if (lastPoint && invertHere && msErr > mParams->minMS) {
        if (points.size() > 1) {
          const double msTot = std::sqrt(double(prevMsErr) * prevMsErr + double(msErr) * msErr);
          points.back().addScatterer(Eigen::Vector2d::Zero(), getScatteringPrecision(prevTrk, msTot));
          lt.clearFast();
          if (dbgPoints) {
            auto dpIt = std::find_if(dbgPoints->rbegin(), dbgPoints->rend(), [](const DbgPoint& dp) { return !dp.isSamePoint(); });
            dpIt->flags |= DbgPoint::HasKink;
          }
        } else {
          ++gblStat.lastMSLost;
        }
      }
    }

    // wTrk is now in the measurment frame
    gbl::GblPoint newPoint(jacGBL);
    gbl::GblPoint& point = samePoint ? points.back() : newPoint;
    // global derivatives of the point (the vertex point has no alignable volume behind it), they also
    // serve to inject the misalignment
    PointGlobals globals;
    if (!frame.isVertex()) {
      globals = buildPointGlobals(frame, wTrk, contributingVolumes);
    }
    // measurement
    const auto& cluster = frame.cluster;
    Eigen::Vector2d res = Eigen::Vector2d::Zero();
    Eigen::Matrix2d prec = Eigen::Matrix2d::Zero();
    const bool addMeas = !(skipFirstMeas && points.empty());
    if (addMeas) {
      res << cluster.getY() - wTrk.getY(), cluster.getZ() - wTrk.getZ();

      // here we can apply some misalignment on the measurment
      if (mMisalignment && !frame.isVertex() && !applyMisalignment(res, frame, wTrk, itsGID, globals)) {
        return false;
      }
      if (!getMeasurementPrecision(cluster, prec)) {
        LOGP(warn, "Abandon track {}: non-positive covariance of the point {}", resTrack.gid.asString(), frame.asString());
        return false;
      }
      // measured directly in the tracking frame (identity projection); GBL diagonalizes the precision
      // matrix and transforms the residuals and the global derivatives accordingly
      point.addMeasurement(res, prec);
      auto& meas = resTrack.points.emplace_back();
      meas.dy = res[0];
      meas.dz = res[1];
      meas.sig2y = cluster.getSigmaY2();
      meas.sig2z = cluster.getSigmaZ2();
      meas.z = wTrk.getZ();
      meas.phi = wTrk.getPhi();
      o2::math_utils::bringTo02Pid(meas.phi);
    }
    const bool msGroup = mParams->minScatX2X0 > 0.f && msX2X0 < mParams->minScatX2X0; // carried on to a later point
    const bool hasScatterer = !samePoint && msErr > mParams->minMS && ip < ipLast && !msGroup;
    if (msGroup && !samePoint && msErr > mParams->minMS && ip < ipLast) {
      ++gblStat.msGrouped;
    }
    if (hasScatterer) {
      // the material crossed since the previous point is lumped into a thin scatterer at this one
      point.addScatterer(Eigen::Vector2d::Zero(), getScatteringPrecision(wTrk, msErr));
      lt.clearFast(); // clear if accounted
    }

    if (!frame.isVertex()) {
      point.addGlobals(globals.labels, globals.der);
    } else if (addMeas) {
      // Per-track PV constraint: the track passes through the true vertex V, measured (i) by the
      // refitted vertex with its fit covariance, added above, and (ii) by the mean vertex mu with the
      // luminous region covariance, V ~ N(mu, Sigma_lumi). Integrating V out, the information on mu
      // comes from (V_refit - mu) ~ N(0, Sigma_fit + Sigma_lumi). A correction of mu is applied to
      // the refitted vertex too (refitVtxFollowsMV), otherwise it anchors the frame of the starting
      // geometry. Its globals must be added before the prior: they go to the last measurement.
      const auto trans = computeVertexTransformation(resTrack);
      if (mParams->refitVtxFollowsMV) {
        addMeanVertexDerivatives(resTrack, point, trans);
      }
      if (mvPriorCovScale > 0.) {
        addMeanVertexPrior(resTrack, trans, point, mvPriorCovScale);
      }
    }

    if (mOutOpt[o2::alignrs::OutputOpt::VerboseGBL]) {
      static Eigen::IOFormat fmt(4, 0, ", ", "\n", "[", "]");
      LOGP(info, "WORKING-POINT {}", ip);
      LOGP(info, "Track: {}", wTrk.asString());
      LOGP(info, "FrameInfo: {}", frame.asString());
      std::cout << "jacALICE:\n"
                << jacALICE.format(fmt) << '\n';
      std::cout << "jacGBL:\n"
                << jacGBL.format(fmt) << '\n';
      LOGP(info, "residual: dy={} dz={}", res[0], res[1]);
      LOGP(info, "precision: precYY={} precYZ={} precZZ={}", prec(0, 0), prec(0, 1), prec(1, 1));
      point.printPoint(5);
    }
    if (dbgPoints) {
      auto& dp = dbgPoints->emplace_back();
      dp.det = frame.detIdx;
      dp.sens = frame.isVertex() ? -1 : frame.label.id();
      dp.lr = frame.lr;
      dp.x = frame.x;
      dp.alpha = frame.alpha;
      dp.snp = wTrk.getSnp();
      dp.q2ptRef = wTrk.getQ2Pt();
      dp.tglRef = wTrk.getTgl();
      dp.flags = (addMeas ? DbgPoint::HasMeas : 0) | (hasScatterer ? DbgPoint::HasKink : 0) | (frame.isVertex() ? DbgPoint::IsVertex : 0) | (frame.isITSOverlap() ? DbgPoint::ITSOverlap : 0) | (frame.isTPCRoad() ? DbgPoint::TPCRoad : 0) | (samePoint ? DbgPoint::SamePoint : 0);
      if (addMeas) {
        dp.y = cluster.getY();
        dp.z = cluster.getZ();
        dp.sigY = std::sqrt(cluster.getSigmaY2());
        dp.sigZ = std::sqrt(cluster.getSigmaZ2());
        dp.sigYZ = cluster.getSigmaYZ();
        dp.dyPre = res[0];
        dp.dzPre = res[1];
      }
    }
    if (!samePoint) {
      points.push_back(point);
      prevMsErr = hasScatterer ? msErr : 0.f;
      prevTrk = wTrk;
    }
    if (refLin) { // displace the reference to the measurement, as done in the KF refit
      refLin->setY(cluster.getY());
      refLin->setZ(cluster.getZ());
    }
  }
  return true;
}

// Fit the constructed trajectory, account the statistics and store it for the Mille output.
// kfChi2Ndf (if >0) is the chi2/ndf of the KF refit of the same data, used for diagnostics only.
// On success the fit result is put to fitOut.
bool AlignmentSpec::fitGBLTrajectory(gbl::GblTrajectory& traj, float kfChi2Ndf, std::vector<gbl::GblTrajectory>& gblTraj, FitInfo& fitOut, GBLStat& gblStat, bool* fitDone)
{
  if (fitDone) {
    *fitDone = false;
  }
  const bool multiTrack = &gblStat == &mGBLStatVertex;
  auto& nTried = multiTrack ? mProcessingStats.nGBLFitMulti : mProcessingStats.nGBLFitSingle;
  auto& nFailed = multiTrack ? mProcessingStats.nGBLFitMultiFail : mProcessingStats.nGBLFitSingleFail;
  ++nTried;
  if (!traj.isValid()) {
    ++gblStat.construct;
    ++nFailed;
    return false;
  }
  double chi2 = NAN, lostWeight = NAN;
  int ndf = 0;
  if (auto ierr = traj.fit(chi2, ndf, lostWeight); ierr) {
    ++gblStat.fitFail;
    ++nFailed;
    if (mOutOpt[o2::alignrs::OutputOpt::VerboseGBL]) {
      LOGP(error, "GBL fit failed with ierr={}", ierr);
      traj.printTrajectory(5);
    }
    return false;
  }
  if (mOutOpt[o2::alignrs::OutputOpt::VerboseGBL]) {
    LOGP(info, "GBL FIT chi2 {} ndf {}", chi2, ndf);
    traj.printTrajectory(5);
  }
  if (fitDone && ndf) {
    *fitDone = true;
    fitOut = {.chi2Ndf = (float)(chi2 / ndf), .chi2 = (float)chi2, .ndf = ndf};
  }
  if (!ndf || chi2 / ndf > mParams->maxChi2Ndf) {
    ++nFailed;
    if (gblStat.chi2Rej++ < 10) {
      LOGP(debug, "GBL fit exceeded red chi2 {} (ndf {})", ndf ? chi2 / ndf : -1., ndf);
      if (kfChi2Ndf > 0 && std::abs(kfChi2Ndf - 1) < 0.02) {
        LOGP(debug, "\tGBL is far away from good KF fit!!!!");
      }
    }
    return false;
  }
  ++gblStat.fit;
  gblStat.chi2Sum += chi2;
  gblStat.lostWeightSum += lostWeight;
  gblStat.ndfSum += ndf;
  if (mOutOpt[o2::alignrs::OutputOpt::MilleData]) {
    gblTraj.push_back(traj);
  }
  fitOut = {.chi2Ndf = (float)(chi2 / ndf), .chi2 = (float)chi2, .ndf = ndf};
  return true;
}

// Build and fit the GBL trajectory of a single refitted track, accounting its frames from the
// ipStart slot outward. The GBL fit result is stored in resTrack.gblFit.
bool AlignmentSpec::buildGBLTrack(Track& resTrack, int ipStart, std::vector<gbl::GblTrajectory>& gblTraj, double mvPriorCovScale)
{
  std::vector<gbl::GblPoint> points;
  std::vector<Volume*> contributingVolumes;
  std::vector<DbgPoint> dbgPoints;
  const bool debug = selectForDebug();
  if (!fillGBLPoints(resTrack, ipStart, false, points, contributingVolumes, mGBLStatSingle, mvPriorCovScale, debug ? &dbgPoints : nullptr)) {
    return false;
  }
  if (points.size() < mParams->minGBLPoints) {
    ++mGBLStatSingle.construct;
    return false;
  }
  gbl::GblTrajectory traj(points, !mFieldOFF); // no curvature w/o field
  bool fitDone = false;
  FitInfo fit{};
  const bool accepted = fitGBLTrajectory(traj, resTrack.kfFit.chi2Ndf, gblTraj, fit, mGBLStatSingle, &fitDone);
  if (debug && fitDone) {
    std::array<float, 5> refCorr{};
    fillDbgFitResults(traj, 1, points, dbgPoints, refCorr);
    writeDbgTrack(resTrack, false, accepted, fit, std::move(dbgPoints), refCorr);
  }
  if (!accepted) {
    return false;
  }
  resTrack.gblFit = fit;
  for (auto* volume : contributingVolumes) {
    volume->incDataCounter();
  }
  countDetectorPoints(mProcessingStats, resTrack);
  return true;
}

// d(offsets at the vertex point) / d(vertex position): the vertex is displaced in the global frame
// at fixed track direction and momentum, hence the offsets of the track in the tracking frame of
// the vertex point change by the displacement rotated to this frame, corrected for the shift of the
// reference X along the track. The track state must be the one at the vertex point.
Eigen::MatrixXd AlignmentSpec::computeVertexTransformation(const Track& resTrack)
{
  double ca{0}, sa{0};
  o2::math_utils::sincosd(resTrack.info.front().alpha, sa, ca);
  const auto slopes = TrackSlopes::computeTrackSlopes(resTrack.track.getSnp(), resTrack.track.getTgl());
  Eigen::MatrixXd trans(2, 3);
  trans(0, 0) = -sa - slopes.dydx * ca; // dY / dVx
  trans(0, 1) = ca - slopes.dydx * sa;  // dY / dVy
  trans(0, 2) = 0.;                     // dY / dVz
  trans(1, 0) = -slopes.dzdx * ca;      // dZ / dVx
  trans(1, 1) = -slopes.dzdx * sa;      // dZ / dVy
  trans(1, 2) = 1.;                     // dZ / dVz
  return trans;
}

// Inner transformation of the iTrk-th of nTrk tracks of a composed trajectory w/o magnetic field. The
// geometric constraint (2 rows) would add a curvature per track, which is not defined at B=0, hence
// the kinematic constraint (5 rows, the full local parameters q/pt, snp, tgl, Y, Z at the vertex point)
// is used instead, with the external parameters being the vertex position followed by the (snp, tgl)
// of every track. The q/pt row is null, i.e. the curvature is fixed. vtxTrans is the
// d(Y,Z)/d(vertex) transformation from computeVertexTransformation.
Eigen::MatrixXd AlignmentSpec::makeZeroFieldInnerTransformation(const Eigen::MatrixXd& vtxTrans, int iTrk, int nTrk)
{
  Eigen::MatrixXd trans = Eigen::MatrixXd::Zero(5, 3 + 2 * nTrk);
  trans(1, 3 + 2 * iTrk) = 1.;     // snp of this track
  trans(2, 3 + 2 * iTrk + 1) = 1.; // tgl of this track
  trans.block(3, 0, 2, 3) = vtxTrans;
  return trans;
}

// Impose the prior on the vertex of the collision: it must agree with the mean interaction point
// within the sigmas of the luminous region. Being a property of the collision, the prior is
// accounted only once, as a measurement on the vertex point of a single track of the composed
// trajectory (adding it per track would multiply its weight by their number). In the per-track PV
// constraint mode it is added to every track, with the covariance scaled by covScale to compensate.
// The measurement carries the derivatives wrt the position of the mean vertex, which is a global
// alignment parameter (the dummy volume of the virtual PVT detector), unless it is kept fixed.
// trans is the d(local offsets)/d(vertex position) transformation of the hosting track, which is at
// the same time the derivative of the local position of the mean vertex wrt its global position.
void AlignmentSpec::addMeanVertexPrior(const Track& resTrack, const Eigen::MatrixXd& trans, gbl::GblPoint& vtxPoint, double covScale)
{
  const auto& frame = resTrack.info.front();
  double ca{0}, sa{0};
  o2::math_utils::sincosd(frame.alpha, sa, ca);
  const auto slopes = TrackSlopes::computeTrackSlopes(resTrack.track.getSnp(), resTrack.track.getTgl());
  const auto& mvPrior = mPVT->getMeanVertexPrior(); // frozen for the whole calibration slot
  // the true z of the collision is not known a priori; the track's own Z estimate at the vertex
  // point is used as a stand-in to evaluate the beam-line slope at the right place. The slopes are
  // tiny (mrad scale), so this is a negligible, 2nd-order approximation, the same way GBL always
  // linearizes around the seed trajectory rather than the (unknown) true state.
  const double zEst = resTrack.track.getZ();
  const double mvX = mvPrior.getXAtZ(zEst);
  const double mvY = mvPrior.getYAtZ(zEst);
  // the mean vertex in the tracking frame of the vertex point, brought to the plane of this point
  const double muX = mvX * ca + mvY * sa; // along the local X
  const double dX = muX - frame.x;
  const double muY = -mvX * sa + mvY * ca - slopes.dydx * dX;
  const double muZ = mvPrior.getZ() - slopes.dzdx * dX;
  Eigen::Vector2d res;
  res << muY - resTrack.track.getY(), muZ - resTrack.track.getZ();
  // covariance of the luminous region rotated to this frame: the transformation of the vertex
  // position to the local offsets is the same as for the common parameters of the trajectory. The
  // luminous-region spread is a property of a single collision's position only, not of the beam-line
  // slope (a property of the whole calibration slot), hence the position-only 3x3 covariance.
  Eigen::Matrix3d covGlo;
  covGlo << mvPrior.getSigmaX2(), mvPrior.getSigmaXY(), mvPrior.getSigmaXZ(),
    mvPrior.getSigmaXY(), mvPrior.getSigmaY2(), mvPrior.getSigmaYZ(),
    mvPrior.getSigmaXZ(), mvPrior.getSigmaYZ(), mvPrior.getSigmaZ2();
  const Eigen::Matrix2d cov = covScale * trans * covGlo * trans.transpose();
  if (cov.determinant() < 1e-16) {
    LOGP(warn, "Skipping the mean vertex prior: singular projected covariance of {}", mvPrior.asString());
    return;
  }
  vtxPoint.addMeasurement(res, Eigen::Matrix2d(cov.inverse()));
  addMeanVertexDerivatives(resTrack, vtxPoint, trans);
}

// Millepede expects the derivatives of the prediction, i.e. minus those of the residual. For a
// measurement which moves with the mean vertex position (the prior itself, or the refitted vertex
// of a single-track record following the correction of the mean vertex) it is the measurement which
// depends on the parameter: d(res)/d(MV) = +trans. GBL attaches the globals to the last measurement
// of the point, so this must be called right after the measurement they belong to. trans is the 2x3
// d(local offsets)/d(X,Y,Z of the vertex) transformation of the hosting track; the 2 extra columns
// for the beam-line slope SlopeX/SlopeY are trans's X/Y columns scaled by the z lever arm, since
// shifting the vertex position by slope*(z-Zref) has the same local effect as shifting X/Y directly
// by that same amount (see addMeanVertexPrior). Only the free DOFs (any subset of the 5, each
// independent) get a label and a column; a no-op if none of them is free.
void AlignmentSpec::addMeanVertexDerivatives(const Track& resTrack, gbl::GblPoint& vtxPoint, const Eigen::MatrixXd& trans)
{
  const auto& freeIdx = mPVT->getFreeDOFIndices();
  if (freeIdx.empty()) {
    return;
  }
  const double dz = resTrack.track.getZ() - mPVT->getMeanVertexPrior().getZ();
  Eigen::MatrixXd calibTrans(2, MeanVertexDOFSet::NDOF);
  calibTrans.block(0, MeanVertexDOFSet::X, 2, 3) = trans;
  calibTrans.col(MeanVertexDOFSet::SlopeX) = dz * trans.col(MeanVertexDOFSet::X);
  calibTrans.col(MeanVertexDOFSet::SlopeY) = dz * trans.col(MeanVertexDOFSet::Y);
  Eigen::MatrixXd sub(2, freeIdx.size());
  for (size_t k = 0; k < freeIdx.size(); ++k) {
    sub.col(k) = calibTrans.col(freeIdx[k]);
  }
  vtxPoint.addGlobals(mPVT->getFreeDOFLabels(), Eigen::MatrixXd(-sub));
}

// Build and fit a single composed GBL trajectory for all tracks of one collision, with the 3
// coordinates of their common vertex as parameters shared by all of them: the vertex constraint is
// then exact by parameterization, while every track keeps its own curvature and scattering
// parameters. Follows the GBL composed trajectory with geometric constraint (GBL exampleComposedGeo).
// W/o magnetic field the kinematic constraint w/o curvature is used, see makeZeroFieldInnerTransformation.
// Every contributor must carry the vertex point in its info[0] slot, with its track state there,
// as left by Track::updateWithVertex.
size_t AlignmentSpec::buildGBLVertex(const std::vector<Track*>& contributors, std::vector<gbl::GblTrajectory>& gblTraj, double mvPriorCovScale)
{
  std::vector<std::pair<std::vector<gbl::GblPoint>, Eigen::MatrixXd>> pointsAndTrans;
  std::vector<Track*> used;
  std::vector<std::vector<Volume*>> volumesByTrack;
  std::vector<std::vector<DbgPoint>> dbgByTrack; // debug records, empty for the tracks not selected for it
  pointsAndTrans.reserve(contributors.size());
  used.reserve(contributors.size());
  volumesByTrack.reserve(contributors.size());
  for (auto* trc : contributors) {
    std::vector<gbl::GblPoint> points;
    std::vector<Volume*> contributingVolumes;
    std::vector<DbgPoint> dbgPoints;
    const bool debug = selectForDebug();
    // the vertex point is the 1st point of every sub-trajectory and carries no measurement of its
    // own: the common vertex position enters via the inner transformation below
    if (!fillGBLPoints(*trc, 0, true, points, contributingVolumes, mGBLStatVertex, 0., debug ? &dbgPoints : nullptr) || points.size() < 3) {
      continue;
    }
    Eigen::MatrixXd innerTrans = computeVertexTransformation(*trc);
    if (used.empty()) { // impose the prior on the vertex of this collision
      addMeanVertexPrior(*trc, innerTrans, points.front(), mvPriorCovScale);
    }
    pointsAndTrans.emplace_back(std::move(points), std::move(innerTrans));
    used.push_back(trc);
    volumesByTrack.push_back(std::move(contributingVolumes));
    dbgByTrack.push_back(std::move(dbgPoints));
  }
  if (used.size() < 2) { // a single track does not define the common vertex
    return 0;
  }
  if (mFieldOFF) { // the number of the external parameters depends on the number of tracks
    for (size_t i = 0; i < pointsAndTrans.size(); i++) {
      pointsAndTrans[i].second = makeZeroFieldInnerTransformation(pointsAndTrans[i].second, (int)i, (int)pointsAndTrans.size());
    }
  }
  gbl::GblTrajectory traj(pointsAndTrans);
  FitInfo fit{};
  bool fitDone = false;
  bool res = fitGBLTrajectory(traj, -1.f, gblTraj, fit, mGBLStatVertex, &fitDone);
  if (fitDone) {
    unsigned int firstLabel = 1; // the labels of the points continue through the components of the composed trajectory
    for (size_t i = 0; i < used.size(); ++i) {
      if (!dbgByTrack[i].empty()) {
        std::array<float, 5> refCorr{};
        fillDbgFitResults(traj, firstLabel, pointsAndTrans[i].first, dbgByTrack[i], refCorr);
        writeDbgTrack(*used[i], true, res, fit, std::move(dbgByTrack[i]), refCorr);
      }
      firstLabel += pointsAndTrans[i].first.size();
    }
  }
  if (mParams->verbose > 0) {
    LOGP(info, "GBL vertex fit of {} tracks (out of {}): chi2Ndf={} chi2={} ndf={} -> {}",
         used.size(), contributors.size(), fit.chi2Ndf, fit.chi2, fit.ndf, res ? "success" : "failure");
  }
  if (!res) {
    return 0;
  }
  for (size_t iTrack = 0; iTrack < used.size(); ++iTrack) {
    used[iTrack]->gblFit = fit;
    countDetectorPoints(mProcessingStats, *used[iTrack]);
    for (auto* volume : volumesByTrack[iTrack]) {
      volume->incDataCounter();
    }
  }
  return used.size();
}

// Random selection of the track for the debug output, see Params::debugTracksFraction
bool AlignmentSpec::selectForDebug()
{
  const float frac = mParams->debugTracksFraction;
  if (!mDBGOut || frac <= 0.f) {
    return false;
  }
  return frac >= 1.f || std::uniform_real_distribution<float>(0.f, 1.f)(mDbgRng) < frac;
}

// Add to the debug points the results of the GBL fit: the residuals wrt the fitted track (measurement
// minus track: the prefit residual minus the fitted correction of the offsets of the local parameters,
// which are (q/p, 2 slopes, 2 offsets), the unbiased residuals, and the kinks.
// The unbiased (leave-one-out) residual follows from the biased one exactly, the fit being linear:
// with V the measurement covariance and C the fitted covariance of the offsets at the point,
// r_unb = V (V - C)^-1 r_fit, with covariance V (V - C)^-1 V (= V + covariance of the fit without the point).
// The kinks are read with getScatResults, which GBL gives in the diagonalised basis of the scatterer,
// rotated back with the transformation stored in the point.
// GBL labels the points of the trajectory consecutively from 1, firstLabel is the label of points[0].
// refCorr: the fitted correction of the local parameters at points[0], the reference point, in the GBL order
// (q/pt, snp, tgl, Y, Z); zero if not available. With q/p as the GBL curvature parameter (useCurvQP, B != 0) the q/pt corrections are
// converted from those of q/p and tgl at the reference state of the point.
void AlignmentSpec::fillDbgFitResults(gbl::GblTrajectory& traj, unsigned int firstLabel, std::vector<gbl::GblPoint>& points, std::vector<DbgPoint>& dbgPoints, std::array<float, 5>& refCorr) const
{
  const auto nGBLPoints = std::count_if(dbgPoints.begin(), dbgPoints.end(), [](const DbgPoint& dp) { return !dp.isSamePoint(); });
  if (points.size() != static_cast<size_t>(nGBLPoints)) {
    LOGP(error, "Debug points ({}) and GBL points ({}) are out of sync", nGBLPoints, points.size());
    return;
  }
  Eigen::VectorXd par, res(2), measErr(2), resErr(2), downW(2);
  Eigen::MatrixXd cov, trans;
  refCorr.fill(0.f);
  if (!traj.getResults(firstLabel, par, cov) && par.size() >= 5) {
    for (int i = 0; i < 5; ++i) {
      refCorr[i] = static_cast<float>(par[i]);
    }
    if (useCurvQP() && !dbgPoints.empty()) {
      refCorr[0] = static_cast<float>(toQ2PtCorrection(par[0], par[2], dbgPoints[0].q2ptRef, dbgPoints[0].tglRef));
    }
  }
  size_t iGBL = 0; // a debug point with SamePoint is a further measurement on the GBL point of the previous one
  for (size_t i = 0; i < dbgPoints.size(); ++i) {
    auto& dp = dbgPoints[i];
    if (i > 0 && !dp.isSamePoint()) {
      ++iGBL;
    }
    const unsigned int label = firstLabel + iGBL;
    if (!traj.getResults(label, par, cov) && par.size() >= 5) {
      dp.dq2ptFit = useCurvQP() ? toQ2PtCorrection(par[0], par[2], dp.q2ptRef, dp.tglRef) : par[0];
      dp.dtglFit = par[2];
    }
    if (dp.hasMeas() && !traj.getResults(label, par, cov)) {
      dp.dyFit = dp.dyPre - par[3];
      dp.dzFit = dp.dzPre - par[4];
      Eigen::Matrix2d measCov;
      measCov << dp.sigY * dp.sigY, dp.sigYZ, dp.sigYZ, dp.sigZ * dp.sigZ;
      const Eigen::Matrix2d resCov = measCov - cov.block<2, 2>(3, 3); // covariance of the biased residual
      if (measCov.determinant() > 0. && resCov.determinant() > 0.) {
        const Eigen::Matrix2d toUnb = measCov * resCov.inverse();
        const Eigen::Vector2d unb = toUnb * Eigen::Vector2d(dp.dyFit, dp.dzFit);
        const Eigen::Matrix2d unbCov = toUnb * measCov;
        dp.dyUnb = unb[0];
        dp.dzUnb = unb[1];
        dp.sigYUnb = std::sqrt(unbCov(0, 0));
        dp.sigZUnb = std::sqrt(unbCov(1, 1));
      }
    }
    unsigned int nData = 0;
    if (dp.hasKink() && !traj.getScatResults(label, nData, res, measErr, resErr, downW) && nData == 2) {
      points[iGBL].getScatTransformation(trans);
      const Eigen::Vector2d kink = -(trans.transpose() * res.head<2>()); // GBL gives measured (0) minus fitted kink
      dp.kinkY = kink[0];
      dp.kinkZ = kink[1];
      dp.pullKinkY = resErr[0] > 0. ? -res[0] / resErr[0] : 0.f; // in the diagonal basis
      dp.pullKinkZ = resErr[1] > 0. ? -res[1] / resErr[1] : 0.f;
    }
  }
}

void AlignmentSpec::writeDbgTrack(const Track& resTrack, bool composed, bool accepted, const FitInfo& fit, std::vector<DbgPoint>&& dbgPoints, const std::array<float, 5>& refCorr)
{
  DbgTrack dt;
  // the reference point: the state at the innermost point
  const auto& trk = resTrack.track;
  dt.setX(trk.getX());
  dt.setAlpha(trk.getAlpha());
  for (int i = 0; i < o2::track::kNParams; ++i) {
    dt.setParam(trk.getParam(i), i);
  }
  dt.setAbsCharge(trk.getAbsCharge());
  dt.setPID(trk.getPID());
  dt.gid = resTrack.gid;
  dt.kfFit = resTrack.kfFit; // the KF refit sets only the chi2: ndf = number of measured coordinates (the vertex point included) - 5 parameters
  int nMeasured = 0;
  for (int i = 0; i < (int)resTrack.info.size(); ++i) {
    if (resTrack.info[i].isValid() && (resTrack.kfLastFrame < 0 || i <= resTrack.kfLastFrame)) {
      nMeasured += 2;
    }
  }
  dt.kfFit.ndf = std::max(nMeasured - 5, 0);
  dt.kfFit.chi2Ndf = dt.kfFit.ndf > 0 ? dt.kfFit.chi2 / dt.kfFit.ndf : -1.f;
  dt.gblFit = fit;
  dt.accepted = accepted;
  dt.composed = composed;
  dt.bz = o2::base::PropagatorD::Instance()->getNominalBz();
  dt.tfCounter = mTimeInfo.tfCounter;
  dt.firstTForbit = mTimeInfo.firstTForbit;
  dt.runNumber = mTimeInfo.runNumber;
  auto toFloat = [](const o2::track::TrackParD& src, o2::track::TrackPar& dst) {
    dst.setX(src.getX());
    dst.setAlpha(src.getAlpha());
    for (int i = 0; i < o2::track::kNParams; ++i) {
      dst.setParam(src.getParam(i), i);
    }
    dst.setAbsCharge(src.getAbsCharge());
    dst.setPID(src.getPID());
  };
  toFloat(resTrack.inputPar, dt.inputPar);
  toFloat(resTrack.kfInnerPar, dt.kfInnerPar);
  std::copy(refCorr.begin(), refCorr.end(), dt.gblRefCorr);
  if (resTrack.hasMC) {
    dt.mcFlags = resTrack.mcFlags | 0x80;
    dt.mcPdg = resTrack.mcPdg;
    dt.mcDistTPCRef = resTrack.mcDistTPCRef;
    dt.mcITSOut = resTrack.mcITSOut;
    dt.mcTPCIn = resTrack.mcTPCIn;
  }
  dt.points = std::move(dbgPoints);
  dt.cosm = mDbgCosmic;
  (*mDBGOut) << "gbltrack"
             << "t=" << dt
             << "\n";
}

// The misalignment is injected as a shift of the measured residual, with the sign of the derivatives
// of the prediction: res += d(pred)/d(DOF) * value, so that a consistent fit returns the injected values.
// The derivatives are those of the fit itself (PointGlobals): the rigid-body DOFs of the leaf and all
// its ancestors and the calibration DOFs of the parent of the leaf, no Z shift where Z is not measured.
bool AlignmentSpec::applyMisalignment(Eigen::Vector2d& res, const FrameInfoExt& frame, const TrackD& wTrk, GTrackID itsGID, const PointGlobals& globals)
{
  const Eigen::Vector2d resOrig = res;
  for (size_t k = 0; k < globals.labels.size(); ++k) {
    if (const double val = mMisalignment->getLinearValue(static_cast<uint32_t>(globals.labels[k])); val != 0.) {
      res += globals.der.col(k) * val;
    }
  }
  const auto* leaf = mChip2Hiearchy.at(frame.label); // the same volume as in buildPointGlobals
  if (const auto* exact = mMisalignment->getExact(leaf->getParent())) {
    if (!applyExactMisalignment(res, frame, wTrk, itsGID, *leaf->getParent(), *exact)) {
      return false;
    }
  }

  if (mOutOpt[o2::alignrs::OutputOpt::MisRes] && mDBGOut && res != resOrig) {
    (*mDBGOut) << "mis"
               << "dy=" << res[0]
               << "dz=" << res[1]
               << "ddy=" << (res[0] - resOrig[0])
               << "ddz=" << (res[1] - resOrig[1])
               << "det=" << static_cast<int>(leaf->getLabel().det())
               << "sens=" << leaf->getSensorId()
               << "z=" << frame.cluster.getZ()
               << "phi=" << frame.alpha
               << "\n";
  }
  return true;
}

// Non-linear deformation of an ITS3 half barrel (see MisalignmentConfig, "model": "exact"):
//  - Legendre: the radial deformation seen along the true (MC) trajectory, its shift can push the
//    measurement outside of the ITS3 acceptance
//  - in-extensional: the displacement field u(phi,z) = (u_phi, u_z, u_r),
//    dy = -u_phi + y' * u_r,  dz = -u_z + z' * u_r
bool AlignmentSpec::applyExactMisalignment(Eigen::Vector2d& res, const FrameInfoExt& frame, const TrackD& wTrk, GTrackID itsGID, const Volume& halfBarrel, const SensorMisalignment& model)
{
  const int sensorID = halfBarrel.getSensorId();
  const MisalignmentFrame misFrame{
    .sensorID = sensorID,
    .layerID = sensorID / 2,
    .x = frame.x,
    .alpha = frame.alpha,
    .z = frame.cluster.getZ()};

  if (model.hasLegendre) { // the load has checked that the MC is available
    const auto prop = o2::base::PropagatorD::Instance();

    // ITSAB indices refer to a different label array; this model needs a standalone ITS track.
    if (!itsGID.isIndexSet() || itsGID.getSource() != GTrackID::ITS) {
      return false;
    }
    const auto labels = mRecoData->getITSTracksMCLabels();
    const auto index = static_cast<size_t>(itsGID.getIndex());
    if (index >= labels.size()) {
      return false;
    }
    const auto& lbl = labels[index];
    if (!lbl.isValid() || !lbl.isCorrect()) {
      return false;
    }
    if (!mcReader || !mcReader->isInitialized()) {
      return false;
    }
    const auto source = static_cast<size_t>(lbl.getSourceID());
    const auto event = static_cast<size_t>(lbl.getEventID());
    if (source >= mcReader->getNSources() || event >= mcReader->getNEvents(source)) {
      return false;
    }
    const auto mcTrk = mcReader->getTrack(lbl);
    if (!mcTrk) {
      return false;
    }
    std::array<double, 3> xyz{mcTrk->GetStartVertexCoordinatesX(), mcTrk->GetStartVertexCoordinatesY(), mcTrk->GetStartVertexCoordinatesZ()};
    std::array<double, 3> pxyz{mcTrk->GetStartVertexMomentumX(), mcTrk->GetStartVertexMomentumY(), mcTrk->GetStartVertexMomentumZ()};
    TParticlePDG* pPDG = TDatabasePDG::Instance()->GetParticle(mcTrk->GetPdgCode());
    if (!pPDG) {
      return false;
    }
    o2::track::TrackParD mcPar(xyz, pxyz, TMath::Nint(pPDG->Charge() / 3), false);

    auto mcAtCl = mcPar;
    if (!mcAtCl.rotate(frame.alpha) || !prop->PropagateToXBxByBz(mcAtCl, frame.x)) {
      return false;
    }

    const auto shift = evaluateLegendreShift(model, misFrame, TrackSlopes::computeTrackSlopes(mcAtCl.getSnp(), mcAtCl.getTgl()));
    if (!shift.accepted) {
      return false;
    }
    res[0] += shift.dy;
    res[1] += shift.dz;
  }
  if (model.hasInextensional) {
    const auto shift = evaluateInextensionalShift(model, misFrame, TrackSlopes::computeTrackSlopes(wTrk.getSnp(), wTrk.getTgl()));
    res[0] += shift.dy;
    res[1] += shift.dz;
  }
  return true;
}

// Result of a closure test: the fit minus the control run (misAlgRefMilleRes: on real data the fit
// returns the true misalignment as well) minus the injected values. Labels absent from the fit count as 0.
std::map<uint32_t, double> AlignmentSpec::subtractInjected(const std::map<uint32_t, double>& fitted) const
{
  auto relative = fitted;
  if (!mParams->misAlgRefMilleRes.empty()) {
    for (const auto& [label, val] : Volume::readMillepedeResults(mParams->misAlgRefMilleRes)) {
      relative[label] -= val;
    }
  }
  for (const auto& [label, val] : mMisalignment->getInjectedLabels()) {
    relative[label] -= val;
  }
  return relative;
}

namespace
{
// displacement statistics of a group of sensors (a detector branch, a layer)
struct ClosureGroup {
  std::string branch;
  int layer{-1};
  int n{0};
  double sumRes2{0.}, maxRes{0.}, sumInj2{0.}, sumResRot2{0.}, sumInjRot2{0.}; // |d|^2 in um^2, rotations in urad^2
};
} // namespace

// Sensor-level closure: per detector branch and layer, the displacement of the sensors produced by the
// subtracted result (what the fit got wrong) against the one of the injection. At the level of the
// volumes the result is ambiguous when a DOF is free at several nested levels (the automatic
// mean-of-children constraint moves a part of the injection to the parent), at the level of the
// sensors it is not. See doc/MisalignmentTest.md.
void AlignmentSpec::writeClosureReport(const std::map<uint32_t, double>& relative) const
{
  constexpr double CmToUm = 1e4, RadToUrad = 1e6;
  const auto norm = [](const std::array<double, 3>& v) { return std::sqrt((v[0] * v[0]) + (v[1] * v[1]) + (v[2] * v[2])); };
  const auto resid = computeSensorDisplacements(mHierarchy.get(), relative);
  const auto inj = computeSensorDisplacements(mHierarchy.get(), mMisalignment->getInjectedLabels());

  std::map<std::pair<std::string, int>, ClosureGroup> groups;
  for (size_t i = 0; i < resid.size(); ++i) {
    auto& g = groups[{resid[i].top->getSymName(), resid[i].layer}];
    g.branch = resid[i].top->getSymName();
    g.layer = resid[i].layer;
    ++g.n;
    const double dRes = norm(resid[i].d) * CmToUm, dInj = norm(inj[i].d) * CmToUm;
    g.sumRes2 += dRes * dRes;
    g.maxRes = std::max(g.maxRes, dRes);
    g.sumInj2 += dInj * dInj;
    g.sumResRot2 += std::pow(norm(resid[i].w) * RadToUrad, 2);
    g.sumInjRot2 += std::pow(norm(inj[i].w) * RadToUrad, 2);
  }
  auto jsonOut = nlohmann::json::array();
  LOGP(info, "Closure at the sensor level (displacement of the sensor centres, residual = fit - reference - injected):");
  LOGP(info, "  {:<12s} {:>5s} {:>7s} {:>12s} {:>12s} {:>12s} {:>14s} {:>14s}", "branch", "layer", "Nsens", "res.rms[um]", "res.max[um]", "inj.rms[um]", "res.rot[urad]", "inj.rot[urad]");
  for (const auto& [key, g] : groups) {
    const double rms = std::sqrt(g.sumRes2 / g.n), injRms = std::sqrt(g.sumInj2 / g.n), rotRms = std::sqrt(g.sumResRot2 / g.n), injRot = std::sqrt(g.sumInjRot2 / g.n);
    if (rms == 0. && injRms == 0. && rotRms == 0. && injRot == 0.) {
      continue; // nothing fitted nor injected there
    }
    LOGP(info, "  {:<12s} {:>5d} {:>7d} {:>12.3f} {:>12.3f} {:>12.3f} {:>14.3f} {:>14.3f}", g.branch, g.layer, g.n, rms, g.maxRes, injRms, rotRms, injRot);
    jsonOut.push_back({{"branch", g.branch}, {"layer", g.layer}, {"nSensors", g.n}, {"residualRmsUm", rms}, {"residualMaxUm", g.maxRes}, {"injectedRmsUm", injRms}, {"residualRotRmsUrad", rotRms}, {"injectedRotRmsUrad", injRot}});
  }
  std::ofstream fout(mParams->closureOutJson);
  if (!fout.is_open()) {
    LOGP(fatal, "Cannot open output file: {}", mParams->closureOutJson);
  }
  fout << jsonOut.dump(2) << '\n';
  LOGP(info, "Wrote the closure summary to {}", mParams->closureOutJson);
}

// For every attached detector with a geometry counterpart: read its initial alignment (the CCDB
// object the fit started from, given as DET:file in algParamsInitial), combine it with the fitted
// rigid-body corrections of its branch (Detector::MP2AlignParams) and write the result, in the CCDB
// format, to <DET>_<algParamsOutFile>. A detector without initial file is assumed to have been ideal.
// With OutputOpt::Regularize the common motion of the children is transferred to their parents
// before writing, see geomutils::transferChildrenCommonMotion.
void AlignmentSpec::writeAlignParams(const std::map<uint32_t, double>& labelToValue) const
{
  using AlgParVec = std::vector<o2::detectors::AlignParam>;

  std::optional<geomutils::ChildrenTransferConfig> regularize;
  if (mOutOpt[o2::alignrs::OutputOpt::Regularize]) {
    regularize.emplace();
    if (!mParams->regularizeParents.empty()) {
      regularize->parents.emplace_back(mParams->regularizeParents);
    }
    regularize->minChildren = mParams->regularizeMinChildren;
  }
  for (const auto* det : mDetectors) {
    if (!det->getTopVolume() || det->getO2DetID() < 0) {
      continue; // branch discarded
    }
    auto result = det->MP2AlignParams(labelToValue, mParams->writeLocalAlignParams, regularize ? &*regularize : nullptr);
    if (result.empty()) {
      continue; // nothing to align, e.g. a detector made only of virtual volumes and never aligned
    }
    const auto outName = std::format("{}_{}", det->getDetName(), mParams->algParamsOutFile);
    TFile fout(outName.c_str(), "RECREATE");
    fout.WriteObjectAny(&result, "std::vector<o2::detectors::AlignParam>", "ccdb_object");
    LOGP(info, "Wrote {} AlignParam objects of {} to {}", result.size(), det->getDetName(), outName);
  }
}

void AlignmentSpec::endOfStream(EndOfStreamContext& /*ec*/)
{
  if (mDBGOut) {
    mDBGOut->Close();
    mDBGOut.reset();
  }
  if (!mOutOpt[o2::alignrs::OutputOpt::ProcessData]) {
    // standalone MilleSteer/MilleRes/WeakModesDiag/WeakModesDiagIni/Regularize (run() only called
    // updateTimeDependentParams, which already triggered buildHierarchy() on its first, guaranteed
    // call): no track data is read, only millepede.res and the geometry/hierarchy already built are
    // needed, so this can wait until here, after any run() invocation (there is at most one, from the
    // NoInpDummyOutSpec companion).
    if (mOutOpt[o2::alignrs::OutputOpt::MilleSteer] && mLane == 0) {
      // the typical use of a standalone MilleSteer is to try a more restricted dofConfigJson against
      // mille data already recorded with a wider-open one: there is no data pass of its own, so
      // stat-weighting can only come from a previous ProcessData run's saved counts (statInFile).
      // Needed not only when the global switch is on, but also when the dofConfigJson itself requests
      // stat weighting for some volume via an explicit "weightedMean" rule: that per-DOF override takes
      // effect regardless of the global switch, so without loading statInFile it would silently fall
      // back to an equal split (Volume::writeChildrenMeanConstraints has no counts to work with).
      const bool needStats = mParams->useStatWeightedMeanConstraints || mHierarchy->hasAnyWeightedMean();
      if (needStats && !mParams->statInFile.empty() && loadVolumeStatistics(mParams->statInFile)) {
        writeMilleSteerFiles(mParams->useStatWeightedMeanConstraints);
      } else {
        if (needStats) {
          LOGP(warn, "stat-weighted mean constraints requested (globally or via a 'weightedMean' rule) without ProcessData and without a usable statInFile: no data to weight by, writing the steering files with an equal-split fallback now");
        }
        writeMilleSteerFiles(mParams->useStatWeightedMeanConstraints);
      }
    }
    if (mOutOpt[o2::alignrs::OutputOpt::MilleRes] || mOutOpt[o2::alignrs::OutputOpt::WeakModesDiag]) {
      const auto fitted = Volume::readMillepedeResults(mParams->milleResFile);
      if (mOutOpt[o2::alignrs::OutputOpt::MilleRes]) { // conversion of pede results to alignment and calibration objects
        if (!mParams->misAlgRefMilleRes.empty() && !mMisalignment) {
          LOGP(warn, "AlignParams.misAlgRefMilleRes is ignored without AlignParams.misAlgJson");
        }
        if (mMisalignment) { // closure test: the result is the one relative to the injection
          const auto relative = subtractInjected(fitted);
          Volume::writeMillepedeResults(mHierarchy.get(), relative, mParams->milleResOutJson);
          writeClosureReport(relative);
        } else {
          Volume::writeMillepedeResults(mHierarchy.get(), fitted, mParams->milleResOutJson);
        }
        if (!mParams->algParamsOutFile.empty()) { // the alignment is the absolute one
          writeAlignParams(fitted);
        }
      }
      if (mOutOpt[o2::alignrs::OutputOpt::WeakModesDiag]) {
        diagnoseWeakModes(mHierarchy.get(), fitted, mParams->weakModesOutBase);
      }
    }
    if (mOutOpt[o2::alignrs::OutputOpt::Regularize] && !mOutOpt[o2::alignrs::OutputOpt::MilleRes]) { // standalone: regularize the initial (CCDB) alignment
      if (mParams->algParamsOutFile.empty()) {
        LOGP(error, "Regularize requested with empty AlignParams.algParamsOutFile, nothing is written");
      } else {
        writeAlignParams({});
      }
    }
    if (mOutOpt[o2::alignrs::OutputOpt::WeakModesDiagIni]) { // standalone: weak modes of the initial (CCDB) alignment, no millepede.res needed
      diagnoseInitialAlignment(mHierarchy.get(), mDetectors, mParams->weakModesOutBase + "_initial");
    }
    return;
  }
  mMille.reset(); // flushes and closes the binary

  if (mOutOpt[o2::alignrs::OutputOpt::MilleSteer] && mLane == 0) {
    // all per-volume track counts for this lane (Volume::getDataCounter) are now final. With several
    // DPL lanes, only lane 0's own counts are used (not summed with the other lanes'): since every DOF
    // weight is normalised within its own equation, a common scale across all contributors to that
    // equation cancels out, so lane 0 alone is already equivalent to the full dataset for this purpose.
    writeMilleSteerFiles(mParams->useStatWeightedMeanConstraints);
  }

  if (mHierarchy) {
    mHierarchy->traverse([this](Volume* volume) {
      const int label = static_cast<int>(volume->getLabel().raw(0));
      const std::string& name = volume->getSymName();
      mProcessingStats.nTrcByLabel[label] = volume->getDataCounter();
      mProcessingStats.labelToSymName[label] = name;
      mProcessingStats.symNameToLabel[name] = label;
    });
  }

  const auto statOutName = mNLanes > 1 ? fmt::format("{}_{}.root", mParams->statFile, mLane) : fmt::format("{}.root", mParams->statFile);
  TFile statOut(statOutName.c_str(), "RECREATE");
  if (statOut.IsZombie()) {
    LOGP(fatal, "Failed to create processing statistics file {}", statOutName);
  }
  statOut.WriteObject(&mProcessingStats, "ProcessingStats");
  LOGP(info, "Wrote processing statistics to {}", statOutName);
}

void AlignmentSpec::finaliseCCDB(ConcreteDataMatcher& matcher, void* obj)
{
  if (o2::base::GRPGeomHelper::instance().finaliseCCDB(matcher, obj)) {
    return;
  }
  if (matcher == ConcreteDataMatcher("ITS", "CLUSDICT", 0)) {
    LOG(info) << "its cluster dictionary updated";
    if (mITS) { // after the 1st TF the detector holds its own pointers
      mITS->setTopologyDictionaries((const o2::itsmft::TopologyDictionary*)obj, nullptr);
    }
    return;
  }
  if (matcher == ConcreteDataMatcher("IT3", "CLUSDICT", 0)) {
    LOG(info) << "it3 cluster dictionary updated";
    if (mITS) {
      mITS->setTopologyDictionaries(nullptr, (const o2::its3::TopologyDictionary*)obj);
    }
    return;
  }
  if (matcher == ConcreteDataMatcher("TRD", "CALVDRIFTEXB", 0)) {
    LOG(info) << "TRD CalVdriftExB updated";
    mTRD->setCalVdriftExB((const o2::trd::CalVdriftExB*)obj);
    return;
  }
  if (matcher == ConcreteDataMatcher("GLO", "MEANVERTEX", 0)) {
    mPVT->setMeanVertexCCDB(*(const o2::dataformats::MeanVertexObject*)obj);
    return;
  }
  if (mTPCVDriftHelper.accountCCDBInputs(matcher, obj)) {
    return;
  }
}

DataProcessorSpec getAlignmentSpec(GTrackID::mask_t srcTracks, GTrackID::mask_t detectors, const std::vector<DetID::mask_t>& detCombinations, bool cosmicsExt, bool residualExt, bool useMC, bool withITS3, bool requestCTPLumi, o2::alignrs::OutputEnum out, bool itsStag, const std::string& v0Files)
{
  auto dataRequest = std::make_shared<DataRequest>();
  dataRequest->setITSPerLayer(itsStag);
  std::shared_ptr<o2::base::GRPGeomRequest> ggRequest{nullptr};
  auto detMask = GTrackID::getSourcesDetectorsMask(detectors);

  if (out[o2::alignrs::OutputOpt::ProcessData]) {
    if (residualExt) { // no data input: the residual files are read by the task, triggered once by the dummy
      dataRequest->inputs.emplace_back("dummy", "GLO", "DUMMY_OUT", 0);
      dataRequest->inputs.emplace_back("meanvtx", "GLO", "MEANVERTEX", 0, Lifetime::Condition, ccdbParamSpec("GLO/Calib/MeanVertex", {}, 1));
    } else if (!v0Files.empty()) { // v0-ext, no data input: the V0 files are read by the task, triggered once by the dummy
      dataRequest->inputs.emplace_back("dummy", "GLO", "DUMMY_OUT", 0);
    } else if (cosmicsExt) {
      dataRequest->requestCosmicExtTracks(useMC);
    } else {
      dataRequest->requestTracks(srcTracks, useMC);
      if (withITS3) {
        dataRequest->requestIT3Clusters(useMC);
      } else {
        dataRequest->requestClusters(detectors, useMC);
      }
      if (requestCTPLumi) {
        dataRequest->inputs.emplace_back("lumiCTP", o2::header::gDataOriginCTP, "LUMICTP", 0, Lifetime::Timeframe);
      }
      dataRequest->requestPrimaryVertices(useMC);
      // the mean vertex is the prior of the primary vertex of every collision and the starting point
      // of the alignment of the virtual PVT detector
      dataRequest->inputs.emplace_back("meanvtx", "GLO", "MEANVERTEX", 0, Lifetime::Condition, ccdbParamSpec("GLO/Calib/MeanVertex", {}, 1));
    }
    if (detMask[DetID::TRD]) { // the tracklet transformation needs the drift velocity and ExB
      dataRequest->inputs.emplace_back("calvdexb", "TRD", "CALVDRIFTEXB", 0, Lifetime::Condition, ccdbParamSpec("TRD/Calib/CalVdriftExB"));
    }
    if ((cosmicsExt || !v0Files.empty()) && detMask[DetID::ITS]) {
      dataRequest->inputs.emplace_back("cldictITS", "ITS", "CLUSDICT", 0, Lifetime::Condition, ccdbParamSpec("ITS/Calib/ClusterDictionary"));
    }
    if (detMask[DetID::TPC] && !cosmicsExt && !residualExt && v0Files.empty()) {
      // the cluster transformation: the maps are delivered per TF, the drift calibration they
      // account for is read from the CCDB just to be able to interpret the fitted drift correction
      o2::tpc::VDriftHelper::requestCCDBInputs(dataRequest->inputs);
      dataRequest->inputs.emplace_back("corrMap", o2::header::gDataOriginTPC, "TPCCORRMAP", 0, Lifetime::Timeframe);
    }
    ggRequest = std::make_shared<o2::base::GRPGeomRequest>(true,                              // orbitResetTime
                                                           !v0Files.empty(),                  // GRPECS: v0-ext needs the HBFs per TF (occupancy map)
                                                           true,                              // GRPLHCIF
                                                           true,                              // GRPMagField
                                                           true,                              // askMatLUT
                                                           o2::base::GRPGeomRequest::Aligned, // geometry
                                                           dataRequest->inputs,               // inputs
                                                           true,                              // askOnce
                                                           true);                             // propagatorD
  } else {
    dataRequest->inputs.emplace_back("dummy", "GLO", "DUMMY_OUT", 0);
    ggRequest = std::make_shared<o2::base::GRPGeomRequest>(true,                                           // orbitResetTime
                                                           false,                                          // GRPECS=true
                                                           false,                                          // GRPLHCIF
                                                           true,                                           // GRPMagField
                                                           false,                                          // askMatLUT
                                                           o2::base::GRPGeomRequest::AlignmentsAndAligned, // aligned geometry + alignments
                                                           dataRequest->inputs,
                                                           true,                    // askOnce
                                                           false,                   // propagatorD
                                                           DetID::getNames(detMask) // alignmenst to load
    );
  }

  Options opts{
    {"nthreads", VariantType::Int, 1, {"number of threads"}},
    {"config-macro", VariantType::String, "none", {"configuration macro with signature (std::vector<o2::alignrs::Detector*>*, int) to execute from init"}},
  };

  return DataProcessorSpec{
    .name = "barrel-alignment",
    .inputs = dataRequest->inputs,
    .outputs = {},
    .algorithm = AlgorithmSpec{adaptFromTask<AlignmentSpec>(dataRequest, ggRequest, srcTracks, detMask, detCombinations, cosmicsExt, residualExt, useMC, withITS3, out, v0Files)},
    .options = opts};
}
} // namespace o2::alignrs
