# Example PacBio FASTQ

`Polytope_PacBio_short_example.fastq` is the supplied short PacBio HiFi example containing 10,501 complete reads. Two trailing blank newline characters were removed from the original uploaded file; read sequences, names and quality scores are unchanged.

- `expected_read_calls.csv`: independent computational reference for per-read barcode, orientation, length and QC calls. A `-` in the Barcode column represents an unresolved (empty) barcode field in the MATLAB output.
- `expected_barcode_counts.csv`: independent computational reference for the summary, including provisional and high-confidence calls.

These reference tables are for software validation; they are not biological ground truth. The example is decoded by running `runPacBioBarcodeCalling` in `src/pacbio_barcode_calling`. See that module's README for instructions.
