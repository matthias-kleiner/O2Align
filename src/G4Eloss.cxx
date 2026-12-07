/// \file G4Eloss.cxx
#include "O2Align/G4Eloss.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <mutex>

#include <TFile.h>
#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TGeoVolume.h>
#include <TKey.h>
#include <TSpline.h>
#include <TTree.h>

#include "DetectorsBase/MatLayerCylSet.h"
#include "ReconstructionDataFormats/PID.h"

namespace o2::alignrs
{
namespace
{
std::unique_ptr<G4ElossTable> gTable;
std::mutex gConfirmMutex; ///< first confirmation of a uniform region's material (rare, once per region)

/// |PDG code| of the table curve for an O2 PID index: e, mu, pi, K, p have their own; the others take the pion's (singly charged Bethe-Bloch
/// depends on beta gamma only)
int curveOfPid(int pid)
{
  switch (pid) {
    case o2::track::PID::Electron:
      return 11;
    case o2::track::PID::Muon:
      return 13;
    case o2::track::PID::Kaon:
      return 321;
    case o2::track::PID::Proton:
      return 2212;
    default:
      return 211;
  }
}
} // namespace

G4ElossTable::~G4ElossTable() = default;

const G4ElossTable* G4ElossTable::instance() { return gTable.get(); }

void G4ElossTable::registerThread()
{
  thread_local bool registered = false;
  if (!registered && gTable && gGeoManager) {
    gGeoManager->AddNavigator();
    registered = true;
  }
}

bool G4ElossTable::initialise(const std::string& g4File, const o2::base::MatLayerCylSet* lut, int nThreads)
{
  if (gTable) {
    return true;
  }
  if (!gGeoManager) {
    printf("G4ElossTable: no geometry loaded (gGeoManager)\n");
    return false;
  }
  std::unique_ptr<G4ElossTable> table(new G4ElossTable());
  // material ids: alphabetical order of the geometry's material names (reproducible on every machine loading the same geometry)
  std::vector<std::string> names;
  TIter next(gGeoManager->GetListOfMaterials());
  while (auto* material = static_cast<TGeoMaterial*>(next())) {
    names.emplace_back(material->GetName());
  }
  std::sort(names.begin(), names.end());
  names.erase(std::unique(names.begin(), names.end()), names.end());
  for (size_t i = 0; i < names.size(); ++i) {
    table->mMaterialIds[names[i]] = static_cast<int>(i);
  }
  // the splines, re-keyed by this geometry's material ids through the table's own (id, name) column pairs
  std::unique_ptr<TFile> file(TFile::Open(g4File.c_str()));
  if (!file || file->IsZombie()) {
    printf("G4ElossTable: cannot open %s\n", g4File.c_str());
    return false;
  }
  auto* tree = file->Get<TTree>("g4check");
  if (!tree) {
    printf("G4ElossTable: no tree g4check in %s\n", g4File.c_str());
    return false;
  }
  std::map<int, std::string> nameOfTableId;
  {
    std::string* name = nullptr;
    int id = -1;
    tree->SetBranchAddress("material", &name);
    tree->SetBranchAddress("materialID", &id);
    for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
      tree->GetEntry(i);
      nameOfTableId.emplace(id, *name);
    }
    tree->ResetBranchAddresses();
  }
  int nCurves = 0;
  int nNoName = 0;
  int nNotInGeometry = 0;
  for (auto* object : *file->GetListOfKeys()) {
    auto* key = static_cast<TKey*>(object);
    if (std::string(key->GetClassName()) != "TSpline3") {
      continue;
    }
    int tableId = -1;
    int pdg = 0;
    if (std::sscanf(key->GetName(), "g4dedx_%d_%d", &tableId, &pdg) != 2) {
      continue;
    }
    const auto name = nameOfTableId.find(tableId);
    if (name == nameOfTableId.end()) {
      ++nNoName;
      continue;
    }
    const int material = table->materialId(name->second);
    if (material < 0) {
      ++nNotInGeometry;
      continue;
    }
    auto* spline = dynamic_cast<TSpline3*>(key->ReadObj());
    if (!spline) {
      continue;
    }
    table->mLnBgMin = nCurves == 0 ? spline->GetXmin() : std::min(table->mLnBgMin, spline->GetXmin());
    table->mLnBgMax = nCurves == 0 ? spline->GetXmax() : std::max(table->mLnBgMax, spline->GetXmax());
    table->mSplines[{material, std::abs(pdg)}] = std::unique_ptr<TSpline3>(spline);
    ++nCurves;
  }
  // uniform LUT regions (one z and phi bin): their material is cached after the first walk inside
  if (lut) {
    for (int i = 0; i < lut->getNLayers(); ++i) {
      const auto& layer = lut->getLayer(i);
      if (layer.getNZBins() == 1 && layer.getNPhiBins() == 1) {
        auto region = std::make_unique<UniformRegion>();
        region->rMin = layer.getRMin();
        region->rMax = layer.getRMax();
        region->zMin = layer.getZMin();
        region->zMax = layer.getZMax();
        table->mUniform.push_back(std::move(region));
      }
    }
  }
  printf("G4ElossTable: %d (material, species) dE/dx curves from %s (ln(beta gamma) %.2f - %.2f; %d without a material name, %d materials not in "
         "this geometry), %zu materials in the geometry, %zu uniform LUT regions, TGeo navigation for %d threads\n",
         nCurves, g4File.c_str(), table->mLnBgMin, table->mLnBgMax, nNoName, nNotInGeometry, names.size(), table->mUniform.size(), nThreads);
  if (nCurves == 0) {
    return false;
  }
  gGeoManager->SetMaxThreads(std::max(1, nThreads));
  gTable = std::move(table);
  registerThread(); // the calling thread: SetMaxThreads dropped the navigators that existed
  return true;
}

int G4ElossTable::materialId(std::string_view name) const
{
  const auto it = mMaterialIds.find(name);
  return it == mMaterialIds.end() ? -1 : it->second;
}

double G4ElossTable::dedx(int material, int absPdg, double bg) const
{
  const auto it = mSplines.find({material, absPdg});
  if (it == mSplines.end() || bg <= 0.) {
    return -1.;
  }
  const double lnBg = std::clamp(std::log(bg), mLnBgMin, mLnBgMax);
  return it->second->Eval(lnBg);
}

void G4ElossTable::walk(const std::array<double, 3>& p0, const std::array<double, 3>& p1, std::vector<Segment>& segments) const
{
  segments.clear();
  const double dx = p1[0] - p0[0];
  const double dy = p1[1] - p0[1];
  const double dz = p1[2] - p0[2];
  const double length = std::sqrt(dx * dx + dy * dy + dz * dz);
  // legs shorter than 10 um carry no direction (float-coincident end points made TGeoPcon::DistFromInside recurse, g4ElossHelpers.C)
  if (length <= 1e-3) {
    return;
  }
  gGeoManager->InitTrack(p0[0], p0[1], p0[2], dx / length, dy / length, dz / length);
  double travelled = 0.;
  for (int guard = 0; !gGeoManager->IsOutside() && travelled < length - 1e-5 && guard < 200000; ++guard) {
    TGeoVolume* volume = gGeoManager->GetCurrentVolume();
    TGeoMaterial* material = volume ? volume->GetMaterial() : nullptr; // the material of the step about to be taken
    gGeoManager->FindNextBoundaryAndStep(length - travelled, kFALSE);
    const double step = std::min(gGeoManager->GetStep(), length - travelled);
    if (step > 1e-7 && material && material->GetDensity() > 0. && material->GetZ() > 0.5 && material->GetA() > 0.) {
      segments.push_back({materialId(material->GetName()), material->GetDensity() * step});
    }
    travelled += step;
  }
}

double G4ElossTable::energyLoss(const std::array<double, 3>& p0, const std::array<double, 3>& p1, int pid, double bg) const
{
  thread_local std::vector<Segment> segments;
  const int absPdg = curveOfPid(pid);
  const double r0 = std::hypot(p0[0], p0[1]);
  const double r1 = std::hypot(p1[0], p1[1]);
  UniformRegion* region = nullptr;
  for (const auto& candidate : mUniform) {
    if (r0 >= candidate->rMin && r0 <= candidate->rMax && r1 >= candidate->rMin && r1 <= candidate->rMax && p0[2] >= candidate->zMin &&
        p0[2] <= candidate->zMax && p1[2] >= candidate->zMin && p1[2] <= candidate->zMax) {
      region = candidate.get();
      break;
    }
  }
  if (region && region->cached.load(std::memory_order_acquire)) {
    const double length = std::sqrt((p1[0] - p0[0]) * (p1[0] - p0[0]) + (p1[1] - p0[1]) * (p1[1] - p0[1]) + (p1[2] - p0[2]) * (p1[2] - p0[2]));
    const double d = dedx(region->material, absPdg, bg);
    return d < 0. ? -1. : d * region->rho * length;
  }
  walk(p0, p1, segments);
  if (region && segments.size() == 1) { // one material over a whole step inside the region: confirmed uniform
    std::lock_guard<std::mutex> lock(gConfirmMutex);
    if (!region->cached.load(std::memory_order_relaxed)) {
      const double length = std::sqrt((p1[0] - p0[0]) * (p1[0] - p0[0]) + (p1[1] - p0[1]) * (p1[1] - p0[1]) + (p1[2] - p0[2]) * (p1[2] - p0[2]));
      if (length > 1e-6) {
        region->material = segments[0].material;
        region->rho = segments[0].xRho / length;
        region->cached.store(true, std::memory_order_release);
      }
    }
  }
  double loss = 0.;
  for (const auto& segment : segments) {
    const double d = dedx(segment.material, absPdg, bg);
    if (d < 0.) {
      return -1.;
    }
    loss += d * segment.xRho;
  }
  return loss;
}


namespace
{
std::atomic<unsigned long> gFallbackSegments{0};
std::atomic<unsigned long> gG4Segments{0};

/// the material correction of one sub-step xyz0 -> the current position of the reference (or of the track): multiple scattering from the
/// budget of matCorr, energy loss from the G4 table (O2's silicon Bethe-Bloch if a material has no curve), lt as Propagator fills it
bool correctSubStep(const G4ElossTable& table, o2::track::TrackParCovD& track, o2::track::TrackParD* linRef, const o2::math_utils::Point3D<double>& xyz0,
                    o2::base::PropagatorD::MatCorrType matCorr, o2::track::TrackLTIntegral* lt, int signCorr)
{
  constexpr double MinP = 0.01;           // as TrackParametrizationWithError::correctForMaterial: kill below this momentum
  constexpr double ELossFluctConst = 0.0007; // its energy-loss fluctuation constant
  auto* prop = o2::base::PropagatorD::Instance();
  o2::track::TrackParD& ref = linRef ? *linRef : static_cast<o2::track::TrackParD&>(track);
  const auto xyz1 = ref.getXYZGlo();
  const auto mb = prop->getMatBudget(matCorr, xyz0, xyz1);
  bool ok = linRef ? track.correctForMaterial(*linRef, mb.meanX2X0, 0.) : track.correctForMaterial(mb.meanX2X0, 0.);
  const double mass = ref.getPID().getMass();
  if (ok && mass > 0.) {
    const double p0 = ref.getP();
    double loss = table.energyLoss({xyz0.X(), xyz0.Y(), xyz0.Z()}, {xyz1.X(), xyz1.Y(), xyz1.Z()}, ref.getPID().getID(), p0 / mass);
    if (loss >= 0.) {
      ++gG4Segments;
      loss *= ref.getAbsCharge() * ref.getAbsCharge();
      const double e0 = std::sqrt(p0 * p0 + mass * mass);
      const double e = e0 + (signCorr < 0 ? -loss : loss); // signCorr < 0: energy lost (as the sign of Propagator's x rho)
      const double p2 = e * e - mass * mass;
      if (!(e > mass && p2 >= MinP * MinP)) {
        return false;
      }
      const double factor = ELossFluctConst * e0 / (p0 * p0) * ref.getCharge2Pt();
      track.updateCov(std::abs(e - e0) * factor * factor, o2::track::kSigQ2Pt2);
      const double pscale = p0 / std::sqrt(p2);
      if (linRef) {
        linRef->setQ2Pt(linRef->getQ2Pt() * pscale);
      }
      track.setQ2Pt(track.getQ2Pt() * pscale);
    } else {
      ++gFallbackSegments;
      ok = linRef ? track.correctForMaterial(*linRef, 0., mb.getXRho(signCorr)) : track.correctForMaterial(0., mb.getXRho(signCorr));
    }
  }
  if (lt) {
    lt->addStep(mb.length, ref.getQ2P2());
    lt->addX2X0(mb.meanX2X0);
    lt->addXRho(mb.getXRho(signCorr));
  }
  return ok;
}
} // namespace

std::array<unsigned long, 2> g4ElossCounts()
{
  return {gFallbackSegments.load(), gG4Segments.load()};
}

bool propagateToAlphaXMat(o2::track::TrackParCovD& track, o2::track::TrackParD* linRef, double alpha, double x, bool bzOnly, double maxSnp,
                          double maxStep, int minSteps, o2::base::PropagatorD::MatCorrType matCorr, o2::track::TrackLTIntegral* lt, int signCorr)
{
  auto* prop = o2::base::PropagatorD::Instance();
  const auto* table = G4ElossTable::instance();
  if (!table || bzOnly || matCorr == o2::base::PropagatorD::MatCorrType::USEMatCorrNONE) {
    return prop->propagateToAlphaX(track, linRef, alpha, x, bzOnly, maxSnp, maxStep, minSteps, matCorr, lt, signCorr);
  }
  G4ElossTable::registerThread();
  constexpr double Epsilon = 0.00001; // as Propagator
  // rotation: as Propagator::propagateToAlphaX
  const double snp = track.getSnpAt(alpha, x, prop->getNominalBz());
  if (!(std::abs(snp) < maxSnp * 0.9 && (linRef ? track.rotate(alpha, *linRef, prop->getNominalBz()) : track.rotate(alpha)))) {
    return false;
  }
  double dx = x - track.getX();
  if (std::abs(dx) < Epsilon) {
    return true;
  }
  const double stepMax = std::min(std::abs(dx) / minSteps, maxStep);
  // sub-steps: as Propagator::PropagateToXBxByBz, the material correction of correctSubStep
  const int dir = dx > 0. ? 1 : -1;
  if (!signCorr) {
    signCorr = -dir; // sign of the energy-loss correction not imposed
  }
  std::array<double, 3> b{};
  while (std::abs(dx) > Epsilon) {
    const double step = std::min(std::abs(dx), stepMax) * dir;
    const double xStep = track.getX() + step;
    const auto xyz0 = linRef ? linRef->getXYZGlo() : track.getXYZGlo();
    prop->getFieldXYZ(xyz0, b.data());
    if (!(linRef ? track.propagateTo(xStep, *linRef, b) : track.propagateTo(xStep, b))) {
      return false;
    }
    if (maxSnp > 0. && std::abs(track.getSnp()) >= maxSnp) {
      correctSubStep(*table, track, linRef, xyz0, matCorr, lt, signCorr);
      return false;
    }
    if (!correctSubStep(*table, track, linRef, xyz0, matCorr, lt, signCorr)) {
      return false;
    }
    dx = x - track.getX();
  }
  track.setX(x);
  return true;
}

} // namespace o2::alignrs
