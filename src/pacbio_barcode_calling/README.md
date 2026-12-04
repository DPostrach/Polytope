# Polytope barcode calling from PacBio HiFi FASTQ

Decode the nine-cassette Polytope array from a single PacBio HiFi FASTQ file. The decoder accepts forward and reverse reads, returns the retained cassette IDs in canonical forward order, and reports read-level quality-control status and barcode counts. No sample pooling or replicate comparison is performed.

## Requirements

- MATLAB (uses standard MATLAB functions, including tables, `containers.Map` and MAT-file v7.3 support; no Bioinformatics Toolbox or other specialized toolbox is required). A MATLAB R2018b or newer installation is a suggested starting point, not a verified minimum.
- Plain-text, four-line FASTQ containing HiFi reads (Phred+33). Decompress `.fastq.gz` before running.
- The included reference sequences and amplicon length parameters correspond to the Polytope construct and sequencing setup used for the supplied example. For a different primer or trimming scheme, review the length parameters in the decoder.

## Quick start

In MATLAB, change the current folder to `src/pacbio_barcode_calling` in the cloned repository. Run the supplied example:

```matlab
[readCalls, barcodeSummary] = runPacBioBarcodeCalling;
```

To decode your own file:

```matlab
[readCalls, barcodeSummary] = runPacBioBarcodeCalling('/path/to/sample.fastq');
```

By default, the wrapper writes output to `results/` beside the MATLAB code. To specify a different output location, pass an output prefix (directory plus base filename, without extension):

```matlab
[readCalls, barcodeSummary] = runPacBioBarcodeCalling( ...
    '/path/to/sample.fastq', '/path/to/output/sample');
```

Alternatively, call the self-contained decoder directly:

```matlab
[readCalls, barcodeSummary] = decodePolytopeFastq('/path/to/sample.fastq');
```

With the direct decoder and no output prefix, files are saved alongside the input FASTQ. Existing files with the same output prefix will be overwritten. For large sequencing datasets, memory requirements increase with the number of reads because the read-level table is retained in memory.

## Barcode-calling method

1. Search for four cassette-specific 19-nt seed sequences per cassette, in both orientations.
2. Group seed hits by estimated cassette start position (6-nt tolerance) and select the best-supported candidate for each cassette and orientation.
3. Find the maximum-weight monotonic cassette subset in each orientation. Increasing cassette IDs are required on forward reads and decreasing IDs on reverse reads; the barcode is reported in increasing order for both. The score is seed support minus 0.02 times start-position spread. Ties with positive cassette evidence are resolved using the orientation-specific loxP core where possible.
4. Identify loxP sites using four 10-nt seeds, requiring at least two distinct seeds per site and a 3-nt start-position tolerance.
5. Check the observed read length against the expected amplicon length: `321 + 213 * n` bp for `n` retained cassettes, with a tolerance of ±15 bp.

A nonzero barcode receives `PASS` if every selected cassette has at least two independent seed hits, no additional strong out-of-order cassette candidate is detected, the cassette number agrees with the length series, and `n + 1` loxP sites are detected. A zero-cassette barcode receives `PASS_ZERO` when no cassette candidate is selected, the length is consistent with zero cassettes, and one loxP site is detected in the selected orientation. Zero-cassette orientation can be ambiguous; the original tie convention is retained. The other statuses flag unresolved or lower-confidence calls. Mean Phred quality is reported but is not used as a filtering threshold. These rules and reference sequences are preserved from the original decoder.

Barcode IDs are text, e.g. `189` represents retained cassettes 1, 8 and 9; `0` denotes the empty array and `123456789` the unrecombined array. An empty barcode field indicates an unresolved call. Cassette numbering follows the order of the reference array in the decoder.

## Outputs

| File | Content |
| --- | --- |
| `*_read_calls.csv` | One row per read, including barcode, orientation, seed support, loxP count, length and QC status. |
| `*_barcode_summary.csv` | Counts, high-confidence counts, relative frequencies and median read lengths for each called barcode. |
| `*_decoder_results.mat` | Both tables, parameters and reference sequences. |

For downstream analysis, select the high-confidence reads:

```matlab
keep = strcmp(readCalls.Status,'PASS') | strcmp(readCalls.Status,'PASS_ZERO');
barcodes = readCalls.Barcode(keep);
```

`CountAllCalls` includes provisional calls. `CountPass` includes only `PASS` and `PASS_ZERO`. `FractionOfPassReads` is normalized over these high-confidence reads, including barcode `0` and the unrecombined barcode if present. `MedianReadLength` is calculated from all calls for that barcode, not just passing reads. To list only high-confidence barcodes, use `barcodeSummary(barcodeSummary.CountPass > 0,:)`. Counts reflect reads, not necessarily distinct cells or molecules.

Other QC statuses: `UNRESOLVED`, `ORIENTATION_AMBIGUOUS`, `ZERO_LENGTH_ONLY`, `LOW_SEED_SUPPORT`, `ORDER_CONFLICT`, `LENGTH_AND_LOX_MISMATCH`, `LENGTH_MISMATCH`, `LOX_MISMATCH`.

## Validation

Run in MATLAB:

```matlab
testModule
```

The test compares every read and the barcode summary in the supplied example against independently calculated reference results, verifies all 512 ideal barcode states in both orientations, and checks rejection of malformed FASTQ input. Temporary test output is removed automatically.

Expected example: 10,501 reads, 4,854 `PASS`, 39 `PASS_ZERO` (4,893 high-confidence reads in total), and 144 distinct high-confidence barcodes, including barcode 0. These are computational reference values, not independently established biological ground truth. The optional `tests/reference_check.py` is a Python 3 standard-library cross-check that regenerates the reference CSVs and tests the ideal barcode states; it is not needed for the MATLAB workflow.

The repository maintainer confirmed that the MATLAB module tests passed. The reference checks were also run independently in Python during preparation. Repeat `testModule` on a new MATLAB installation.

## Implementation notes

The original calling algorithm is retained. Packaging changes are limited to path handling, explicit regular-expression match output selection, strict four-line FASTQ format validation (trailing blank lines are accepted), output-directory creation, documentation and tests. The original spleen-specific pooling and comparison workflow is intentionally excluded.
