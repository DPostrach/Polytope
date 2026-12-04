# Polytope barcode tools

Software and example datasets accompanying the manuscript *Polytope epitope barcoding reveals spatial clonal dynamics of T cell development in vivo*.

Polytope uses recombination of nine epitope-tag cassettes to generate barcodes that can be read out by multiplexed imaging or sequencing. This repository provides tools for barcode generation, barcode calling, spatial clonal inference and multiplexed image visualization.

## Interactive tools

Open the [Polytope Barcode Tools website](https://dpostrach.github.io/Polytope/). Both tools run in a web browser without MATLAB.

- [Polytope barcode recombination network](https://dpostrach.github.io/Polytope/interactive_tools/polytope_recombination_network.html) — explore the possible barcode states and recombination relationships.
- [Random barcode generation simulator](https://dpostrach.github.io/Polytope/interactive_tools/random_Polytope_barcode_generation.html) — simulate barcode generation and spatial clonal outgrowth.

The [HTML source files](interactive_tools/) can also be downloaded and opened locally.

## Analysis and visualization tools

| Tool | Purpose | Example input |
| --- | --- | --- |
| [Barcode generation](src/simulateColorCodes.m) | Simulate barcode outcomes for a specified number of cells and distribution of recombination events. | Simulated |
| [GMM-based barcode calling](src/runGMMPolytope.m) | Call epitope barcodes from per-cell fluorescence intensities using Gaussian mixture models. | [MFI table](example_data/input_for_GMM.csv) |
| [Cell division, clonal outgrowth and DBSCAN](src/cell_division_simulation/README.md) | Simulate induction and subsequent clonal expansion; benchmark barcode-wise DBSCAN with elbow-based epsilon selection. | Simulated |
| [PacBio barcode calling](src/pacbio_barcode_calling/README.md) | Decode retained cassettes from individual HiFi FASTQ reads in either orientation, with read-level QC and barcode abundance summaries. | [FASTQ example](example_data/pacbio/README.md) |
| [Spatial clonal inference using k-NN graphs](src/spatial_clonal_inference_kNN_graphs/README.md) | Determine local barcode enrichment with stratified Monte Carlo randomization; recover, visualize and export multiscale candidate graphs. | [Synthetic demonstration](example_data/spatial_clonal_inference_kNN_graphs/README.md) |
| [Multiplex Channel Viewer for Fiji](imagej/multiplex_channel_viewer/README.md) | Independently adjust channel visibility, colour, contrast and gamma in multichannel grayscale hyperstacks and render RGB composites. | [Experimental HEK imaging example](example_data/multiplexed_imaging/README.md) |

### Complete experimental PacBio HiFi dataset

The complete PacBio HiFi sequencing dataset from the M222 spleen Polytope experiment comprises two sample replicates (2 and 3), each sequenced twice (A and B), resulting in four FASTQ files.

- [Download the complete PacBio HiFi dataset (DKFZ)](https://hub.dkfz.de/s/k3WN9p4JR3H5NHe)
- [Dataset description and file names](example_data/pacbio/README.md)
- [PacBio barcode calling instructions](src/pacbio_barcode_calling/README.md)

A reduced example FASTQ file is also included directly in this repository for testing the barcode decoder.

## Getting started

Download the repository using **Code → Download ZIP**, or clone it with Git. Extract the complete directory structure so the scripts can find their example data.

### Requirements

- MATLAB with Statistics and Machine Learning Toolbox for the barcode simulation (`randsample`), GMM, cell division/DBSCAN and k-NN graph modules. MATLAB R2020b or newer is a suggested starting point, not a verified minimum for every tool.
- The PacBio decoder uses base MATLAB only; no Bioinformatics Toolbox is required.
- Fiji with Jython enabled for the Multiplex Channel Viewer; no external Python packages are needed for the viewer.
- A web browser for the interactive HTML tools.
- Python is optional, for independent computational checks only. See the relevant module README for dependencies.

### Barcode generation and GMM barcode calling

From the repository root in MATLAB:

```matlab
addpath('src');

% Example distribution for 0–9 excision events (illustrative).
weights = poisspdf(0:9, 3);
[simulatedBarcodes, summary] = simulateColorCodes(1000, weights/sum(weights));

% Read the supplied nine-column log10 MFI matrix.
MFI = readmatrix(fullfile('example_data','input_for_GMM.csv'));
[barcodes, binaryMatrix, confidenceScores, trustedCells] = ...
    runGMMPolytope(MFI, 0.66, 0.25);
```

The GMM example uses the function's default sensitivity and confidence parameters. `confidenceScores` contains a score for each epitope per cell; `trustedCells` identifies cells meeting the confidence threshold across all nine epitopes. The function expects a numeric matrix, not a file path. The marker order is FLAG, HA, V5, T7, VSVg, AU1, Myc, S-tag and HSV.

### Standalone MATLAB modules

Change the MATLAB current folder to the relevant module (rather than recursively adding all modules to the path, since each has its own `testModule.m`).

| Current folder | Example command |
| --- | --- |
| `src/cell_division_simulation` | `runMotilityBenchmark` |
| `src/pacbio_barcode_calling` | `[readCalls, barcodeSummary] = runPacBioBarcodeCalling;` |
| `src/spatial_clonal_inference_kNN_graphs` | `R = runSpatialClonalInference;` followed by `plotSpatialClones(R);` |

Run `testModule` from each module directory to verify its installation. See the individual READMEs for input formats, parameter definitions, output files, validation and interpretation. The DBSCAN script defaults to a reduced benchmark and excludes small groups that cannot support elbow estimation; the original convention is available explicitly as documented in its README.

### Multiplex Channel Viewer

Copy [Multiplex_Channel_Viewer.py](imagej/multiplex_channel_viewer/Multiplex_Channel_Viewer.py) to `Fiji.app/scripts/Plugins/Multiplex/`. Restart Fiji or refresh its menus, open the [HEK hyperstack](example_data/multiplexed_imaging/HEK_200U_tatCre-ROI2.tif), and select **Plugins → Multiplex → Multiplex Channel Viewer**. See the [installation and usage instructions](imagej/multiplex_channel_viewer/README.md).

![Representative RGB output from the experimental HEK hyperstack](example_data/multiplexed_imaging/merge.png)

*Representative RGB rendering of the experimental HEK example; display settings are not included as a preset.*

## Spatial clonal inference example

![Candidate networks inferred from the synthetic demonstration dataset](example_data/spatial_clonal_inference_kNN_graphs/inferred_networks_preview.png)

**Synthetic demonstration data only.** This dataset was generated exclusively to demonstrate the computational method and facilitate software validation. It does not represent experimental observations, biologically meaningful clonal dynamics or any specific biological process. No biological conclusions should be drawn from these data or their analysis.

Inferred candidate networks represent spatial connectivity of cells sharing a barcode, not confirmed lineages or temporal sequences of division. See the [spatial module documentation](src/spatial_clonal_inference_kNN_graphs/README.md) for the conditional Monte Carlo probabilities and descriptive candidate q-values.

## Scope and reproducibility

The standalone modules document and demonstrate the core computational methods. They are not a complete reproduction package for every biological analysis or figure in the manuscript. The example datasets and reference files support testing of the methods; the experimental HEK and PacBio inputs are distinct from the synthetic spatial demonstration. Generated output directories are not required to run the tools.

The repository maintainer has confirmed that the three standalone MATLAB modules run successfully. Module-specific tests are provided; exact version compatibility and full manuscript figure reproduction are not asserted.

## Citation and license

If you use these tools, please cite the accompanying Polytope study and this software repository. See [CITATION.cff](CITATION.cff) for software citation metadata. Update the manuscript citation with the final publication details when available.

The software is provided under the [MIT License](LICENSE).
