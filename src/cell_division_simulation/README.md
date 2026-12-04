# Polytope barcoding, clonal outgrowth and DBSCAN benchmarking

This MATLAB module simulates excision-based Polytope barcoding during an induction window, followed by expansion of terminally barcoded cells with stable barcode inheritance. It benchmarks barcode-wise spatial clone inference by DBSCAN with epsilon selected from the k-distance elbow, across different levels of post-induction motility.

## Requirements

- MATLAB with Statistics and Machine Learning Toolbox (`poissrnd`, `gamrnd`, `knnsearch`, `dbscan`). Use R2019a or newer as a starting point (DBSCAN is available from R2019a); exact release compatibility has not been tested. Use the same MATLAB release as the original analysis for strict numerical reproduction.
- No external input files: all cells are simulated. No additional custom MATLAB dependencies outside this folder.

## Quick start

In MATLAB, navigate to `src/cell_division_simulation` and run:

```matlab
testModule
```

This runs deterministic checks of the metrics, elbow selection, per-barcode DBSCAN, degenerate and small barcode groups, simulation interfaces, division, stable barcode inheritance and a small end-to-end simulation. Success prints `Polytope smoke tests passed.`

Then open `runMotilityBenchmark.m`. Set `quickMode = true` for a reduced demonstration (30 starting founders, two motility settings, one repeat per setting), and run the script. Set `quickMode = false` to use the full-size benchmark (500 starting founders, 20 motility settings and five repeats each). The full benchmark generates 100 post-induction simulations plus three visualizations, and may take substantially longer. To save a CSV and MAT file, set `saveResults = true`; outputs go into the ignored `results/` directory. No files are overwritten unless saving is enabled.

```matlab
runMotilityBenchmark
```

## Workflow and model

1. `simulatePolytopeExcisionSpatialTreeswTimer.m`: 24-hour induction; nine initial cassettes (`123456789`); Poisson excision events, lognormal excision-rate heterogeneity, gamma-distributed cycle duration, age eligibility plus a per-step division gate. The original implementation retains a parent node and adds a daughter node at division. Daughter placement is Gaussian around the parent; the induction model does not move existing cells continuously. The original function records founder IDs, terminal barcodes, coordinates and parent-child edges.
2. `simulatePostInductionStableGrowth2D.m`: 72-hour post-induction growth. Each terminal induction cell is assigned a new ground-truth `startClone` identifier. Barcodes remain unchanged during outgrowth. Cells move randomly, experience attraction toward their own clone centroid within a radius, and divide when cycle-eligible and passing the division gate. The simulation uses a bounded square domain (coordinates in model units).
3. `inferClonesElbowDBSCAN.m`: removes no cells itself; the benchmark first excludes empty (`0`) and unrecombined (`123456789`) barcodes. For each barcode with at least `kNN+1` cells, it determines the distance to the fourth other neighbour by default (`knnsearch` with `K=5`, including self), sorts distances, normalizes ranks and distances to [0,1], and chooses epsilon at maximum perpendicular distance from the endpoint chord. DBSCAN uses `MinPts=4` by default, including the point itself. Positive inferred IDs are unique across barcode groups; -1 denotes noise. `dbscanPerBarcode.m` provides the separate original fixed-epsilon alternative.
4. Metrics compare inferred labels to post-induction `startClone`, **not** to the original induction founder ID. ARI, pairwise precision, recall and F1, unweighted mean inferred-cluster purity, and unweighted mean number of inferred fragments per ground-truth clone are calculated on the retained cells. Noise is excluded from metrics; its fraction is reported separately.

### Original analysis and small groups

`legacySmallGroups = true` (optional original-analysis setting) retains the original benchmark behavior: groups with fewer than five cells (when `kNN=4`) are skipped by the elbow calculation and keep label 0. Because only -1 is excluded from evaluation, all these cells are counted as one inferred cluster, even across barcodes. This can affect metrics. This option retains the original behavior for comparison with the supplied script, **not** as a recommendation for new analyses.

The current script defaults to `legacySmallGroups = false` to mark these cells as unassigned/noise (-1) and exclude them from agreement metrics. Report the setting together with the noise fraction when comparing results. Both modes also reject nonfinite or nonpositive epsilon values, avoiding DBSCAN errors on degenerate coordinates. A zero-epsilon group was not handled explicitly in the original script.

### Other original implementation details

- `refractoryHours` is accepted but not used as a separate gate; no new refractory mechanism has been added.
- Excision draws two cassette positions independently and deletes the inclusive interval; this is the original sampling rule, not uniform sampling of pairs of distinct loxP sites.
- Post-induction initial ages and target cycle lengths are sampled independently in the original function. Motility and division probability are per time step (the benchmark uses `dt=1` hour).
- The original ARI implementation uses an epsilon-protected denominator and can return 0 for degenerate perfectly matching partitions (e.g. all singleton clusters); this convention is retained. The original summary entry `Unrecombined (non-dividers)` is the joint fraction of all snapshot cells that are both unrecombined and from non-dividing founders, not a conditional fraction among non-dividers.

## Benchmark parameters

All settings are grouped at the top of `runMotilityBenchmark.m`. Defaults include 500 induction founders, 24-hour induction, 72-hour outgrowth, induction RNG seed 42, five post-induction repeats with seeds 1001–1005 reused across motility settings, and visualization seed 1234. `motilitySigma` is varied from 0.25 to 12 in the exact supplied 20-value sequence. The benchmark uses the same induction population for all motility settings and repeats.

## Outputs

- `out.cells`: induction snapshot (`founder`, `barcode`, `x`, `y`), with lineage tables and summary in `out`.
- `out2.cells_post`: post-induction snapshot (`startClone`, `founder`, `barcode`, `x`, `y`, `NodeID`), with lineage tables and summary in `out2`.
- `knnSummary`: one row per eligible barcode, including cell count, neighbour count, epsilon and elbow rank.
- `motilityResults`: one row per simulation, with motility, repeat, ARI, precision, recall, F1, mean purity, mean fragmentation, noise fraction, retained cell count, barcode count, true clone count and median epsilon across eligible barcode groups.
- Figures: mean ARI ± SD, precision/recall/noise fraction, plus observed barcode, ground-truth clone and inferred clone maps at selected motility values. Colors are categorical and assigned independently in the three maps; they are not cross-panel clone correspondences. The original ARI plotting range [0,1] is retained (negative values, if any, remain in the result table).

## Files

- `runMotilityBenchmark.m`: main script, derived from `Barcoding_outgrowth_diff_motility.m`.
- `simulatePolytopeExcisionSpatialTreeswTimer.m`, `simulatePostInductionStableGrowth2D.m`: original simulation functions, unchanged.
- `helpers/`: original helper functions and shared elbow-based DBSCAN function.
- `testModule.m`: MATLAB smoke and regression tests.

The main script consolidates duplicated elbow/DBSCAN code, uses paths relative to its own location, groups configuration parameters and optionally exports results. Pairwise precision/recall uses contingency counts instead of quadratic-size logical matrices, preserving the original pair-count definitions. The original simulation functions and seven other original helpers are unchanged byte for byte.

## Validation status

Static dependency review and independent numerical checks were performed. The contingency pair counts matched explicit enumeration in 1,000 randomized Python comparisons; an independent elbow/DBSCAN fixture was also checked. These checks do **not** constitute execution of the MATLAB code. The repository maintainer confirmed that the MATLAB smoke tests passed. A full original-vs-refactored benchmark comparison has not been independently verified here; exact reproduction of the manuscript figures should not be inferred from the smoke tests. For the original small-group convention, set `legacySmallGroups = true` explicitly.
