# Spatial clonal inference by multiscale k-NN graphs and Monte Carlo randomization

Standalone implementation of the exact-barcode spatial method in the Polytope study. This module is deliberately restricted to nearest-neighbour rank shells, observed-frequency Monte Carlo inference, and multiscale candidate graph recovery. It does not reproduce the entire thymus-specific figure script.

## Requirements

MATLAB with Statistics and Machine Learning Toolbox (`knnsearch`), and base MATLAB graph/table support. MATLAB R2020b or newer is a suggested target, not a verified minimum. The supplied `testModule` should be run on your MATLAB installation. Python is optional and used only for the independent reference tests (`numpy`, `scipy`).

## Quick start

From this directory in MATLAB:

```matlab
testModule
R = runSpatialClonalInference;  % bundled realistic synthetic CSV, final mode
plotSpatialClones(R);          % shell enrichment and q-selected networks
ids = R.Candidates.CandidateID(R.Candidates.Q_SameBarcode_Scan <= 0.05 & ~R.Candidates.DiagnosticOnly);
if ~isempty(ids), plotCandidateGraph(R,ids(1)); end
plotGraphGrowth(R);            % cumulative graphs at several ranks
```

Own CSV:

```matlab
R = runSpatialClonalInference('/path/cells.csv', '/path/results', ...
    'AnalysisMode','final','ExcludeBarcodes',["0","12345789"]);
```

The exclusion in this example is appropriate for the eight-tag thymus readout with tag 6 unobserved. The default excludes `0` and `123456789` (nine-tag readout). Use an empty string array `strings(0,1)` to disable extreme-barcode exclusion. Never treat a missing tag as a biological deletion; ensure all cells within a sample use the same observable tag set before calling this method.

Alternatively pass a MATLAB table directly (no files are written):

```matlab
R = inferSpatialClones(T,'AnalysisMode','final');
```

## Input table

One sample/section at a time. One row per segmented cell. Required columns are `X`, `Y` (numeric coordinates, equal units on both axes) and `Barcode` (canonical ascending digits 1–9 with no repeats, or `0`). Optional columns:

| Column | Meaning |
| --- | --- |
| `Region` | Disconnected anatomical region (e.g. lobe). Neighbours never cross regions. Defaults to a single region. |
| `Compartment` | Tissue compartment within a region (e.g. cortex, medulla, other). Shuffles are restricted to Region × Compartment. Defaults to a single compartment. |
| `CellID` | Unique identifier; defaults to original input row number. |
| `TrustedCell`, `ValidBarcode` | Optional logical/0–1 QC flags. If provided, only true rows are retained. |

Nonfinite coordinates, missing labels, malformed barcode strings and excluded barcodes are removed; `SourceRow` preserves the input row index. Each retained region needs at least `KMax+1` cells. Reduce `KMax` explicitly for small datasets. For the original thymus inputs map lobe to `Region`, cortex/medulla/other to `Compartment`, and retain the original trusted-cell and barcode filters. If using the original `Lobe1Mean`/`Lobe2Mean` columns, assign lobe from the larger positive signal before calling. Do not mix unrelated samples in the same region.

## Method

1. Compute Euclidean k-NN geometry within each region, excluding the focal cell. For each rank, measure the fraction of directed neighbour pairs sharing the exact observed barcode. Each marginal shell pools only ranks in that shell (no shorter-rank edges).
2. Randomize barcode labels within Region × Compartment, retaining coordinates, region/compartment labels and exact barcode counts in every stratum. Calculate the same statistics for each permutation. No Pgen model is used. Calculate one-sided empirical p = (1 + number of null statistics >= observed)/(B+1), then BH-adjust the shell p-values. Enriched shells must exceed the null mean and have q <= alpha. The supported range ends at the last contiguous enriched shell starting at rank 1.
3. Scan undirected same-barcode graphs cumulatively for k=1 through the supported range, capped by `MaxCandidateGraphK`. An edge exists if either cell is in the other's first k neighbours. Record every component union event. Run a separate graph Monte Carlo with the same stratified null and compute largest component sizes per barcode and globally at each k.
4. Rank union events by same-barcode same-k p, same-barcode scan p, decreasing event size, then k. Recover the full connected component at the event's k (not the intermediate union state). Collapse overlapping same-barcode candidates using intersection divided by the smaller set size. Calculate empirical p-values again for the actual recovered component size.

## Defaults (from the original analysis)

| Parameter | Default |
| --- | --- |
| `AnalysisMode` | final: 1,000 main and 1,000 graph permutations; exploratory: 250 and 100 |
| `KMax` | 100 |
| `MaxCandidateGraphK` | 80 |
| NN shells | 1–5, 6–10, 11–20, 21–30, 31–50, 51–75, 76–100; extended to 150/200 if requested; final shell truncated to KMax |
| `Alpha` | 0.05 |
| `Seed` | 1 (twister) |
| Minimum candidate size | 2 |
| `MaxEventsToRecover` | 1,000 |
| `MaxCandidates` | 250 |
| `DedupOverlap` | 0.90 |

No enriched initial shell: retain the original diagnostic fallback up to rank 5, bounded by `KMax` and `MaxCandidateGraphK`. `DiagnosticOnly=true` explicitly indicates there is no supported graph range. `HitSearchBoundary=true` indicates the supported shell range reaches KMax. Increase KMax only if there are enough cells per region and consider memory cost.

## Outputs

- `retained_cells.csv`: retained cells, identifiers, region and stratum.
- `nn_shells.csv`: marginal observed/null means, fold enrichment, p, q and enrichment flag. Fold denominator is floored at machine epsilon (as in original analysis); do not interpret zero-null folds as finite biological effects.
- `nn_ranks.csv`: individual rank, cumulative match and microcluster fractions (at least two same-barcode neighbours), with null means.
- `graph_scan.csv`: observed and mean-null largest component, number of multi-cell components and fraction of cells in multi-cell components.
- `candidate_clones.csv`: candidate barcode, discovery k, size, four Monte Carlo probabilities and descriptive BH q-values across retained candidates.
- `candidate_membership.csv`: candidate ID to original source row and cell ID. Candidate sets may overlap; this is not necessarily a partition.
- `candidate_edges.csv`: exact undirected edges at each candidate's own discovery k, with source/target retained node, original row and cell ID, barcode, region, distance and minimum neighbour rank. Edges shared by overlapping candidates appear once per candidate.
- `graph_edges_at_cutoff.csv`: all exact same-barcode edges at the selected graph cutoff, including background components.
- `spatial_results.mat`: full result struct, parameters, null arrays, observed graph stats and union events (potentially large).

Candidate p-values compare observed component size against null **maximum** component sizes, either for its barcode or across all barcodes, at its own k or over all scanned k. Because the maximum component size is nondecreasing with cumulative k, the scan maximum equals the largest size at the final k. These probabilities are conditional on the selected range, not a complete correction for data-dependent range selection or candidate discovery. The BH q-values on selected candidates are descriptive; they are not proof of formal study-wide FDR control. Candidate components are hypotheses, not confirmed lineages; identical barcodes can arise independently. Recovery caps may omit candidates. No biological directionality, lineage ancestry or recombination timing is inferred.

## Implementation provenance and validation

The supplied original script's within-group nearest-neighbour search, shell definitions, stratified shuffle, union-find graph scan, graph Monte Carlo, connected-component extraction, empirical p and BH functions are retained in `private/`. The rank statistics and event-based recovery were extracted from the original logic. No tissue-specific geometry, related-barcode analysis, density-adaptive or physical-distance shell scans, lobe-confinement test, representative k selection, persistence or geometry ranking, or toy models are included. Thus the original exact-barcode rank-based method is retained, but this is not an exact reproduction of all published figure analyses. Separate biological analyses no longer consume RNG draws, so the permutation realizations need not be identical to those from the full manuscript script.

The original regression fixture is synthetic with known ground truth; the algorithm never reads `TrueClone`. Independent Python calculations generate deterministic observed reference values and compare incremental union-find against sparse connected components on the example and randomized graphs. MATLAB `testModule` compares observed values, checks candidate membership and probabilities, and exercises edge cases. Randomized null samples are not required to match across Python and MATLAB (different RNG implementations). The supplied MATLAB tests were reported to pass by the repository maintainer before the folder rename. Run them again after moving the module or on a new MATLAB installation.

To regenerate and independently check the synthetic reference files, run `python tests/reference_check.py` from this module (requires numpy/scipy).


## Graph reconstruction and visualization

The full-region nearest-neighbour indices are preserved in `R.NeighborIndex`. A graph edge is included if the two cells share a barcode and **either** cell occurs in the other's first k neighbours within its own region. Reciprocal links are collapsed to a single undirected edge. `FirstRank` is the minimum directed rank that creates that edge. No nearest-neighbour search is performed within the candidate alone; doing so would incorrectly add edges. Isolated nodes remain in the full MATLAB graph.

```matlab
[G,E] = getSpatialGraph(R,5);   % use any integer 1 <= k <= R.GraphK
plotSpatialClones(R);          % defaults to q <= Alpha and non-diagnostic candidates
plotSpatialClones(R,'SupportedOnly',false); % all recovered candidates
plotCandidateGraph(R,1);       % use an existing CandidateID, not a row number
plotGraphGrowth(R,[1 5 10]);   % ranks must not exceed R.GraphK
plotGraphGrowth(R,unique([1 min(5,R.GraphK) R.GraphK]),'CandidateID',1);
```

The candidate-specific growth plot follows every connected component containing one or more cells of the chosen candidate, including newly joined cells at later ranks. It is not a reconstruction of biological division order or a directed lineage tree. The candidate q filter is a descriptive selection criterion consistent with the earlier module; it does not guarantee formal study-wide FDR control. For diagnostic-only data the default overview displays no selected networks. Use `SupportedOnly=false` to inspect them.

## Synthetic demonstration example and independent tests

**Synthetic demonstration data only.** This dataset was generated exclusively to demonstrate the computational method and facilitate software validation. It does not represent experimental observations, biologically meaningful clonal dynamics or any specific biological process. No biological conclusions should be drawn from these data or their analysis.

The main example contains 5,519 cells in two irregular regions, 120 observed eight-tag barcode identities and 14 planted compact, elongated and branched networks (10–52 cells each; 369 cells total). The other cells have heterogeneous randomly assigned barcodes, including background collisions. The geometry is illustrative, not fitted to the original thymus data. `TrueClone` and `TrueShape` are never used by inference. The old clean 512-cell grid remains in `validation_fixture/` for exact regression tests.

The default example uses final mode (1,000 + 1,000 permutations); exploratory mode has coarser candidate p-value resolution and may yield fewer q-selected networks. Both the independently observed and randomized graph results were checked in Python. `testModule` now checks both datasets, exact edge tables, asymmetric nearest-neighbour connections, candidate connectivity and plotting functions. The maintainer confirmed the MATLAB module runs successfully before the folder rename; the path correction should be checked on a fresh checkout. Python reference output is not expected to match MATLAB permutations exactly. The reference scripts are optional and require numpy/scipy; the realistic preview scripts additionally use matplotlib and the end-to-end inference check uses numba.

```bash
python tests/reference_check.py
python tests/generate_realistic_example.py
python tests/check_realistic_inference.py
```
