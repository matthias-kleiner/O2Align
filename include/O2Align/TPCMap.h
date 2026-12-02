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

#ifndef O2_ALIGN_TPCMAP_H
#define O2_ALIGN_TPCMAP_H

#include <algorithm>
#include <array>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>
#include <Eigen/Dense>
#include "CommonUtils/ConfigurableParam.h"
#include "CommonUtils/ConfigurableParamHelper.h"

namespace o2::alignrs
{
struct FrameInfoExt;
struct DerivativeContext;

/// Configuration of the TPC correction map residual (TPCMap)
struct TPCMapParams : public o2::conf::ConfigurableParamHelper<TPCMapParams> {
  std::string grid = "";  // node grid "nodes/ps=<0|1>/ny=<n>/zabs=<0|1>[/zedge=<slope>,<zmax>]/x=<x nodes>/z=<z nodes>" (see TPCMapGrid); empty: no map
  float presigma = 0.1f; // presigma of every map parameter [cm], i.e. a ridge towards the correction applied to the clusters
  bool gauge = false;    // constrain the global modes straight tracks of the TPC alone cannot see (TPCMap::writeConstraints)
  // shift of the TPC clusters after the transformation (TPCMap::clusterShift): a fitted map and / or global modes for tests
  std::string applyRes = ""; // millepede.res with a map on the same grid, applied to the clusters scaled by applyScale
  float applyScale = -1.f;   // -1: correct the clusters by that map, +1: inject it
  float injectRotZ = 0.f;    // [rad] a global rotation about z added to the clusters (dX = -t y, dY = t x in the sector frame)
  float injectScaleR = 0.f;  // a radial scale added to the clusters (dX = e x, dY = e y)
  float injectShiftZ = 0.f;  // [cm] a z shift added to the clusters
  float injectScaleZ = 0.f;  // a z scale added to the clusters (dZ = s z, global z)
  // cosmic-ext input: a TPCFastTransform file (object "ccdb_object") applied to the TPC clusters of every cosmic as a STATIC map
  // (no derivative, no lumi scaling; the TF's vDrift / t0 of the input as for the ideal map), e.g. our coarse + fine map of one window;
  // empty: Ruben's ideal transformation (no distortion correction). A file ending in ".txt" = a list of such maps, one line
  // "<tmin> <tmax> <FT file>" per time window [ms, same clock as the TF time stamp]: per TF the map of its window, TFs outside all skipped
  std::string cosmicCorrMap = "";
  // the drift frame of the base maps (e.g. the v4 maps of 568041: one drift reference vD0 / t00 for the run, the window's vD slope per side
  // removed from the maps): a list "<tmin> <tmax> <vD0 [cm/us]> <t00 [us]> <bA> <bC>" per window [ms]. Every TPC cluster z is put on that
  // frame BEFORE the map, as the map chain does (fine pass FINE_DRIFT_NORM, gblfit io/DriftNorm.h): residual-ext = the ideal z from the
  // file's reference vD / t0 moved by s ((1 - vD0 / vD_ref) L + vD0 (t00 - t0_ref) - b_side L), L = 250 - |z|; cosmics = the ideal
  // transformation with vD0, t00 instead of the TF's calibration, then - s b_side L. TFs outside all windows are skipped. Empty: off.
  // Optional (12-01, as gblfit io/DriftNorm.h): a 7th column g on EVERY window line (the window's relative vD shape, e.g. VDriftTgl
  // getVDrift / mean - 1): g(t) linear between the window centres (flat outside), b_side(t) = b_side + g(t) - g (the in-window vD change);
  // lines "obj <valid from ms> <valid until ms> <getVDrift>" (the VDriftTgl objects the residuals were made with): residual-ext takes the
  // reference vD of each TF from the object valid at its time instead of the file's stored TPCVDriftRef (the aggregator's value at slot
  // finalization: late files of an object period store the NEXT object's vD); outside every object the stored value, t0 always stored
  std::string driftNorm = "";
  // per-cluster bias correction (cosmic-ext: the reco's table; residual-ext: the map chain's MC edge table with its data correction):
  // ClusterBiasCorrection table (O2 tpc-fine-map-gbl-edgetree format); per cluster the table's inward bias at the PREDICTED pad phase +
  // edge part at the predicted distance d_pred [pads] from the nearest pad-plane edge (prediction = the reference track at the cluster's
  // row, on the pad plane), moved outward on the cluster's side and added to the cluster y; clusters with d_pred < clusterBiasRejectPads
  // are dropped. Empty: off
  std::string clusterBiasTable = "";
  float clusterBiasRejectPads = 1.f; // [pads]
  float clusterBiasScale = 1.f;      // x the correction (0: only the rejection)
  // cosmic-ext: occupancy (TrackDataCompact::multStack) per stack IROC, OROC1-3 for a table with M records (the cosmics carry none),
  // "m0,m1,m2,m3"; empty: the occupancy term (and a data correction folded into it) left out. residual-ext takes the track's own multStack
  std::string clusterBiasMult = "";
  // cosmic-ext (12-02): the occupancy PER COSMIC from its TrackCosmicsExtended record instead of the fixed clusterBiasMult: "aft" =
  // tpcOccAft (TPC clusters in the occupancy-map bins of one orbit after the cosmic's time, i.e. while its clusters drift), "bef" =
  // tpcOccBef (the orbit before); x clusterBiasMultCosmScale = the occupancy in multStack units per stack: "s" (all stacks) or
  // "s0,s1,s2,s3" (IROC, OROC1-3; multStack differs per stack, e.g. 568041 OROC3 20 % below IROC). A cosmic without the value (< 0:
  // map missing or the orbit not inside the TF) keeps clusterBiasMult (no occupancy term if that is empty). Empty: off
  std::string clusterBiasMultCosm = "";
  std::string clusterBiasMultCosmScale = "";
  // the IDC derivative of the base maps (the map chain's derivative map, IDC 1): a TPCFastTransform file whose correction is added to the
  // base map's at the cluster's nominal position x (IDC of the TF - IDC of the TF's base map) / IDC of the derivative, as the production's
  // lumi scaling (IDC from TPC/Calib/Scaler, TPCClusterCorrections.h TPCScalerIDC); TFs without a scaler object are skipped. Empty: off
  std::string derivativeMap = "";
  // the sector-edge fluctuation term (TPCClusterCorrections.h TPCEdgeTerm), applied after the map: the edge-shape maps of the high-y (R)
  // and low-y (L) boundaries, the per-second dipole table and the map windows ("<index> <start ms> ..."); all four or none
  std::string edgeShapeR = "";
  std::string edgeShapeL = "";
  std::string edgeTable = "";
  std::string edgeWindows = "";
  float edgeScale = 100.f; // [um] of dipole the shape maps are given for
  // the spacer-cross table by the TRACK position (TPCClusterCorrections.h TPCCentreTable): the clusters near the sector centre line are
  // corrected at the reference track (cosmics: the prediction of pass 2) instead of dropped; AlignParams.tpcCentrePads then cuts only in
  // the reference fit. Empty: off
  std::string centreTable = "";
  // residual-ext with a table by the track (clusterBiasTable, centreTable): the number of lookup passes after the reference fit (which
  // leaves out the clusters measured near the sector edge and the centre line); each decides the tables per cluster at the prediction of
  // its own outward fit, so further passes repeat the first
  int trackTableLookups = 1;

  O2ParamDef(TPCMapParams, "TPCMapParams");
};

/// Node grid of the map residual: one set of nodes per TPC side (the sectors merged) or per sector (ps=1), non-uniform x nodes,
/// ny uniform y/x nodes over +-tan(10 deg), non-uniform |z| (zabs=1) or |z|/x nodes, or with zedge=<slope>,<zmax> nodes in
/// u = |z| / min(slope x, zmax), the fraction of the acceptance edge at that x (zabs is then ignored); trilinear basis.
class TPCMapGrid
{
 public:
  /// parse a "nodes/..." specification; false if invalid
  bool parse(const std::string& specification);

  int nX() const { return mXNodes.size(); }
  int nY() const { return mNY; }
  int nZ() const { return mZNodes.size(); }
  int nNodes() const { return nX() * nY() * nZ(); }
  int nSlots() const { return mPerSector ? 36 : 2; }
  int nParameters() const { return nSlots() * 3 * nNodes(); }
  int slot(int sector) const { return mPerSector ? sector : (sector >= 18 ? 1 : 0); }
  /// index of a node within its slot
  int node(int ix, int iy, int iz) const { return (ix * mNY + iy) * nZ() + iz; }
  double xNode(int ix) const { return mXNodes[ix]; }
  double yxNode(int iy) const { return mNY > 1 ? -mYXMax + 2 * mYXMax * iy / (mNY - 1) : 0.; }
  double zNode(int iz) const { return mZNodes[iz]; }
  bool zAbsolute() const { return mZAbsolute; }
  bool zEdge() const { return mZEdgeSlope > 0.; }
  /// the z coordinate of the grid at (x, |z|): |z|, |z|/x or u = |z| / min(slope x, zmax)
  double zCoordinate(double x, double absZ) const { return zEdge() ? absZ / std::min(mZEdgeSlope * x, mZEdgeMax) : (mZAbsolute ? absZ : absZ / x); }
  /// |z| of the z node iz at x
  double zNodeAt(int iz, double x) const { return zEdge() ? mZNodes[iz] * std::min(mZEdgeSlope * x, mZEdgeMax) : (mZAbsolute ? mZNodes[iz] : mZNodes[iz] * x); }
  /// the 8 nodes (indices within the slot) and weights at (x, y/x, |z|); nodes beyond the grid are clamped to its edges
  void basis(double x, double yx, double absZ, int nodes[8], double weights[8]) const;

 private:
  bool mPerSector = false;
  bool mZAbsolute = true;
  double mZEdgeSlope = 0.; // zedge: the acceptance edge |z| = min(slope x, zmax); slope <= 0: off
  double mZEdgeMax = 0.;
  int mNY = 3;
  double mYXMax = 0.17632698070846498; // tan(10 deg)
  std::vector<double> mXNodes;
  std::vector<double> mZNodes;
};

/// The residual of the TPC correction map on top of the correction applied to the clusters: the distortion d = (dX, dY, dZ) in the
/// sector frame, measured = true + d, trilinear on the nodes of TPCMapGrid. Its parameters are not DOFs of a volume: a cluster depends
/// on the 8 nodes around it only, hence the derivatives are supplied sparsely per point (fillGlobals) with labels of their own,
/// Label(DetTPC, IDOffset + slot * nNodes + node, sens = false, calib = true), the DOF index being the component (0 dX, 1 dY, 2 dZ).
class TPCMap
{
 public:
  static constexpr uint32_t IDOffset = 1u << 18; // above the IDs of the drift time slots (the envelope's calibration labels)
  static constexpr int NGlobals = 24;           // map columns of a point: 8 nodes x 3 components

  /// false if the specification is invalid
  bool init(const std::string& specification);
  const TPCMapGrid& getGrid() const { return mGrid; }

  /// Labels and derivatives of the prediction of a TPC point (rows: y, z of its measurement frame) wrt the map parameters, written
  /// to the columns [col, col + NGlobals) of der. The basis is evaluated at the track (ctx), not at the measurement, whose noise
  /// would otherwise bias the edge nodes. The measurement frame is the sector frame, or the sector frame rotated by pi for the
  /// upper leg of a cosmic (DetectorTPC::prepareCosmicExt): y and x flip, dy/dx is unchanged and dz/dx flips.
  void fillGlobals(const FrameInfoExt& frame, const DerivativeContext& ctx, int* labels, Eigen::Ref<Eigen::MatrixXd> der) const;

  /// Millepede "Parameter" records of all the map parameters (appended to the parameter file, without its header)
  void writeParameters(std::ostream& os, double presigma) const;

  /// Millepede "Constraint" records fixing the global affine modes of the map that straight TPC tracks do not see, common to both
  /// sides: rotation about z (dX = -y, dY = x), radial scale (dX = x, dY = y), z shift (dZ = 1) and z scale (dZ = z, global z),
  /// with the node coordinates in the sector frame. Needed when nothing outside the TPC (ITS, TOF) anchors the fit. The relative
  /// modes of the two sides are left free: cosmics crossing the central electrode see them.
  void writeConstraints(std::ostream& os) const;

  /// the map parameter of a raw Millepede label: false if the label is not one of the map
  bool decodeLabel(uint32_t raw, int& slot, int& component, int& node) const;

  /// load the node values of a fitted map on the same grid from a millepede.res; false if it has no parameter of this map
  bool loadValues(const std::string& resFile);
  /// value [cm] of component (0 dX, 1 dY, 2 dZ) of the loaded map at (x, y, z) of a sector frame
  double value(int sector, int component, double x, double y, double z) const;
  /// true if TPCMapParams asks for a cluster shift (applyRes loaded, or an injected global mode)
  bool hasClusterShift() const;
  /// the shift of a TPC cluster at (x, y, z) of its sector frame: applyScale x the loaded map + the injected global modes
  std::array<double, 3> clusterShift(int sector, double x, double y, double z) const;

 private:
  TPCMapGrid mGrid;
  std::vector<double> mValues; // node values [cm] of a loaded map, index (slot * 3 + component) * nNodes + node; empty if none
};

} // namespace o2::alignrs

#endif
