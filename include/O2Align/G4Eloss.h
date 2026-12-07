/// \file G4Eloss.h
/// \brief Energy loss from GEANT4 dE/dx tables per material instead of O2's silicon Bethe-Bloch (AlignParams::g4DedxFile).
///
/// G4ElossTable: the table (g4EmCalculatorCheck project, file g4EmCalculatorCheck.root, tree g4check + one TSpline3 "g4dedx_<matID>_<pdg>" per
/// material and species, dE/dx [GeV / (g/cm2)] vs ln(beta gamma)), keyed by the material NAME of the loaded geometry. A step's loss is the sum over
/// the materials TGeo finds on the straight segment between its end points of dE/dx(material, species, beta gamma at the step start) x rho x
/// length; uniform LUT regions (one z and phi bin, e.g. the TPC gas) are walked once and then served from a cache. Species: e, mu, pi, K, p have
/// their own curves, the others take the pion's at their own beta gamma. Port of gblfit model/G4ElossTable (origin: alice-tpc-notes MapCreation
/// helpers/g4ElossHelpers.C). TGeo navigation is per thread: initialise() switches gGeoManager to multithreaded navigation, propagateToAlphaXMat
/// registers its thread itself.
///
/// propagateToAlphaXMat: Propagator::propagateToAlphaX with the same arguments; without a table (or without material correction) it is that
/// call. With a table it does the same steps (rotation, then sub-steps of at most maxStep in the full field), and per sub-step: the multiple
/// scattering from the material budget of matCorr (correctForMaterial without energy loss), the energy loss from the table, applied as O2 does
/// (computed on the reference track if there is one, the momentum of the track and of the reference scaled by the same factor, the energy-loss
/// fluctuation added to the q/pt variance), the integral lt filled as O2 does. A segment with a material without a curve falls back to O2's
/// silicon Bethe-Bloch on the budget of matCorr.

#ifndef O2ALIGN_G4ELOSS_H
#define O2ALIGN_G4ELOSS_H

#include <array>
#include <atomic>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "DetectorsBase/Propagator.h"
#include "ReconstructionDataFormats/Track.h"

class TSpline3;

namespace o2::base
{
class MatLayerCylSet;
}

namespace o2::alignrs
{

class G4ElossTable
{
 public:
  /// once per process, main thread, geometry loaded (gGeoManager), before the worker threads start; false (with a message) on failure
  static bool initialise(const std::string& g4File, const o2::base::MatLayerCylSet* lut, int nThreads);
  /// the table, null unless initialise() succeeded
  static const G4ElossTable* instance();
  /// once in every thread that propagates with the table (its own TGeo navigator); no-op without a table
  static void registerThread();

  /// energy lost [GeV] on the straight segment p0 -> p1 [cm, global] by a particle of O2 PID index pid at beta gamma bg; < 0 if a material
  /// on the way has no curve (the caller falls back)
  double energyLoss(const std::array<double, 3>& p0, const std::array<double, 3>& p1, int pid, double bg) const;

  ~G4ElossTable();

 private:
  struct Segment {
    int material;
    double xRho; ///< [g/cm2]
  };
  struct UniformRegion {
    float rMin, rMax, zMin, zMax;
    std::atomic<bool> cached{false};
    int material = -1;
    double rho = 0.;
  };
  G4ElossTable() = default;
  double dedx(int material, int absPdg, double bg) const;
  int materialId(std::string_view name) const;
  void walk(const std::array<double, 3>& p0, const std::array<double, 3>& p1, std::vector<Segment>& segments) const;

  std::map<std::string, int, std::less<>> mMaterialIds;
  std::map<std::pair<int, int>, std::unique_ptr<TSpline3>> mSplines; ///< (material id, |pdg|) -> dE/dx vs ln(beta gamma)
  double mLnBgMin = 0.;
  double mLnBgMax = 0.;
  std::vector<std::unique_ptr<UniformRegion>> mUniform;
};

/// Propagator::propagateToAlphaX(track, linRef, alpha, x, bzOnly, maxSnp, maxStep, minSteps, matCorr, lt, signCorr) with the energy loss of
/// the G4 tables when G4ElossTable is initialised (see the file comment)
bool propagateToAlphaXMat(o2::track::TrackParCovD& track, o2::track::TrackParD* linRef, double alpha, double x, bool bzOnly, double maxSnp,
                          double maxStep, int minSteps, o2::base::PropagatorD::MatCorrType matCorr, o2::track::TrackLTIntegral* lt = nullptr,
                          int signCorr = 0);

/// segments whose material had no G4 curve (silicon Bethe-Bloch used) and segments with the G4 tables, over all threads
std::array<unsigned long, 2> g4ElossCounts();

} // namespace o2::alignrs

#endif
