# Example PacBio FASTQ

`Polytope_PacBio_short_example.fastq` is the supplied short PacBio HiFi example containing 10,501 complete reads. Two trailing blank newline characters were removed from the original uploaded file; read sequences, names and quality scores are unchanged.

- `expected_read_calls.csv`: independent computational reference for per-read barcode, orientation, length and QC calls. A `-` in the Barcode column represents an unresolved (empty) barcode field in the MATLAB output.
- `expected_barcode_counts.csv`: independent computational reference for the summary, including provisional and high-confidence calls.

These reference tables are for software validation; they are not biological ground truth. The example is decoded by running `runPacBioBarcodeCalling` in `src/pacbio_barcode_calling`. See that module's README for instructions.

## Complete experimental PacBio HiFi dataset

In addition to the reduced example FASTQ file provided in this repository,
the complete PacBio HiFi sequencing dataset from the M222 spleen
Polytope experiment is available for download.

The dataset comprises two sample replicates (2 and 3), each sequenced
twice (A and B), resulting in four FASTQ files.

| Sample replicate | Sequencing repeat | File name |
|---|---|---|
| 2 | A | `m64368e_260707_142016.bc2003--bc2003--2a_M222_12_Spleen.bc2003--bc2003.hifi_reads` |
| 2 | B | `m64368e_260707_142016.bc2004--bc2004--2b_M222_12_Spleen.bc2004--bc2004.hifi_reads` |
| 3 | A | `m64368e_260707_142016.bc2005--bc2005--3a_M222_12_Spleen.bc2005--bc2005.hifi_reads` |
| 3 | B | `m64368e_260707_142016.bc2006--bc2006--3b_M222_12_Spleen.bc2006--bc2006.hifi_reads` |

**[Download the complete PacBio HiFi FASTQ dataset (DKFZ)](https://hub.dkfz.de/s/k3WN9p4JR3H5NHe)**

All four FASTQ files can be processed individually using the
`decodePolytopeFastq.m` function provided in the
[PacBio barcode calling module](../../src/pacbio_barcode_calling/).
