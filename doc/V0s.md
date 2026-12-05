# V0 prongs from their raw clusters (`--v0-full-infile`, v0-ext)

The input is the output of `o2-sv-study-workflow --full-output` (`o2_v0s_full.root`, tree `v0sFull`, one entry per TF; format
`TrackV0Extended.h` of O2 PR #16277, with the MC truth of prongs and V0 on MC input), or a filtered copy of it in the same format (e.g.
a K0s selection with the per-V0 branches `refMass`, `refMassErr`, `srcIndex`, which are read if present). Files of the first format
version (outer class `V0WithClusters`, before the rename; no MC truth; a TPC-only prong's `track` shifted to the vertex time instead of at
its time0) are read through `O2Align/V0WithClusters.h` and converted (`V0Reader`); the format is detected from the class of branch `v0s`. Per V0 the two prongs with their raw clusters (TPC `ClusterNative` with
the reconstruction's sharing-map byte, ITS compact clusters + pattern bytes, the matched TOF cluster, TRD tracklets), the reconstruction's
track parameters and time; per TF the TPC drift velocity / t0, the TPC occupancy map and the TF ID. No other input is needed.

```bash
o2-dev-alignment-workflow --v0-full-infile o2_v0s_full.root --detectors ITS-TPC,ITS-TPC-TOF --disable-mc \
  --output MilleData,MilleSteer --hbfutils-config hbfutils \
  --configKeyValues "HBFUtils.startTime=<ms of the run>;HBFUtils.runNumber=<run>;TPCMapParams.cosmicCorrMap=<map or list>;..." -b --run
```

`--v0-full-infile` takes one file, a comma-separated list or a `.txt` file with one per line; it replaces `--track-sources`. The files
are read in one call (as residual-ext); the CCDB objects (geometry, field, material, ITS cluster dictionary, GRPECS for the HBFs per TF)
are those of `HBFUtils.startTime`. If the O2 built against lacks `DataFormatsGlobalTracking/TrackV0Extended.h`, O2Align compiles its
copy (`include/O2Align/TrackV0Extended.h`) with a dictionary (CMake defines `O2ALIGN_OWN_TRACKV0EXTENDED`).

**MC input:** the geometry must be the simulation's (`o2sim_geometry-aligned.root`, in the O2DPG job's local CCDB as
`GLO/Config/GeometryAligned`), e.g. via `ALICEO2_CCDB_LOCALCACHE` + `IGNORE_VALIDITYCHECK_OF_CCDB_LOCALCACHE=1`. With the data's aligned
geometry from the CCDB the ITS points of a 2026 Pb-Pb MC are ~1 mm off and the K0s mass gets a charge-odd slope (see history.md).

## What is done per TF and per V0 (`AlignmentSpec::processV0Ext`)

1. TF time from the stored TF ID (`firstTForbit`); the TPC transformation as for the cosmics: the static map of that time
   (`TPCMapParams.cosmicCorrMap`, a FT file or the per-window list) with the TF's stored drift velocity and t0, or on the maps' drift frame
   (`TPCMapParams.driftNorm`), with the derivative map × the IDC scale of the TF (`derivativeMap`, scale from `TPC/Calib/Scaler`) and
   the sector-edge term if configured. The per-cluster tables by the track (`clusterBias*`, `centreTable`) are not applied.
2. V0s: one type bit of `AlignParams.v0Types` (1 K0s, 2 Λ, 4 anti-Λ, 0x10 photon), `BestForLegs` (`v0BestForLegsOnly`), not far
   (`v0SkipFar`); `v0MaxTF` TFs per file.
3. Each prong as a collision track (`prepareV0Leg`): seed = the stored track (inner point) with the mass of the decay species (π for K0s,
   p / π for Λ; `v0StoredPID`: the stored track's PID, i.e. the reconstruction's TPC dE/dx hypothesis), covariance reset as in the
   reconstruction's TPC refit (q/pt error ~100 % at high pt, ~1 × |q/pt| at low pt). The detectors append their points outward
   (`Detector::prepareV0Prong`), then the inward KF refit from the outermost point with the covariance reset again. If that refit stops
   among the 10 outermost TPC points (soft pions near their turning point), those points are dropped and the refit repeated (≤ 3 times).
   - ITS: all clusters of the ITS track / afterburner tracklet through the topology dictionary (pattern bytes stored with the prong), as
     the collision clusters (dictionary errors + `extraClsErr*ITS`, edge-biased ones dropped with `ITSOverlapEdgeRows`); ≥ `minITSClsTrack`
     (`minITSClsAB` for a tracklet).
   - TPC: the stored clusters at the prong's time (TPC-only prongs: the time of the V0's primary vertex), the pad-row and edge cuts of the
     collision tracks (`minTPCPadRow`, `maxTPCPadRow`, `discardEdgePadrows`, `discardEdgePadDepth`), merged only within a pad row, with
     the cluster errors of the reconstruction's refit (`GPUTPCGMPropagator::GetErr2`: the full `GPUParam` with the `GPU_rec_tpc` settings
     of `--configKeyValues`, the TF's occupancy map, the cluster charges with the charge average running inward, the sharing-map byte,
     the IFC / C12 systematic terms), then `clsErrScale*TPC` / `extraClsErr*TPC`.
   - TOF: the pad of the matched cluster's channel with pad errors. TRD: not used.
   The set of the contributing detectors must be one of `--detectors`.
4. One single-track GBL trajectory per prong (no vertex), Mille records as for the collisions.

## Closure tree (`AlignParams.v0ClosureTree`)

`v0closure.root`, tree `v0leg`, one entry per prong: the stored track (`par`, `sig` at its x, α), the refit propagated there (`dpar` =
refit − stored, `sigR`), the prepared detectors and the reason of a rejection (`why`), stored and used cluster counts, the momenta of the
stored V0's prong at the decay vertex and of the refit propagated there (`pVtx`, `pVtxR`: the V0 mass), the TPC part alone (`dparT`:
TPC-only refit at the TPC track's time0 − the stored TPC track), the input format (`fmt`) and on MC input the truth (`mcPDG`, `mcP` of
the prong at its production, `v0mcPDG`, `v0True`); `tf` is a running TF index over all input files. Reproducing the stored track needs the reconstruction's settings: all
pad rows and pads, `ITSOverlapEdgeRows=0`, the production's `GPU_rec_tpc` error settings, `v0StoredPID=true`, the reconstruction's maps
as `cosmicCorrMap` / `derivativeMap`, `--detectors ITS-TPC,TPC` (no TOF in the stored track's fit).
