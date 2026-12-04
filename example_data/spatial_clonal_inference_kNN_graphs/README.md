# Synthetic spatial tissue example

**Synthetic demonstration data only.** This dataset was generated exclusively to demonstrate the computational method and facilitate software validation. It does not represent experimental observations, biologically meaningful clonal dynamics or any specific biological process. No biological conclusions should be drawn from these data or their analysis.

This dataset is synthetic and illustrative, not measured thymus data. Its irregular geometry and sparse compact, chain-like and branched networks are inspired by Extended Data Fig. 18 of the Polytope manuscript. It contains 5,519 cells in two regions and two compartments per region, 120 observed informative eight-tag barcode identities, and 14 planted networks (369 cells, 10–52 cells each). Background barcode frequencies vary, and some labels recur in independent networks and background cells. Coordinates are illustrative micrometre-scale values, not calibrated tissue measurements. Cells are jittered and irregularly retained from a spatial lattice; this does not model actual cellular packing or development.

- `example_cells.csv`: input; `TrueClone` and `TrueShape` are validation labels only. The method ignores them. The background label does not represent one biological clone.
- `expected_shells.csv`, `expected_ranks.csv`, `expected_graph.csv`: independent deterministic observed values covering 100 ranks.
- `expected_edges.csv`: complete unique undirected same-barcode edge list for k=100, with minimum directed neighbour rank. Filter by `FirstRank <= k` for the expected graph at any smaller rank.
- `synthetic_tissue_preview.png`: planted truth overview and within-plant edges at k=5 (not necessarily connected at this rank).
- `inferred_networks_preview.png`: independently inferred networks at their own discovery ranks, selected by descriptive q <= 0.05 using 1,000 + 1,000 permutations. MATLAB results may differ due to RNG.
- `validation_fixture/`: original 512-cell grid and observed reference tables for regression testing.

The generator and independent tests are in the [module tests directory](../../src/spatial_clonal_inference_kNN_graphs/tests/). These data must not be used as evidence of biological performance on real tissue.
