# Experimental HEK Polytope imaging example

This folder contains experimental imaging data from the HEK cell experiment treated with 200 U tat-Cre (ROI 2), and a representative RGB image exported using the Multiplex Channel Viewer. This is not a synthetic dataset. Both image files are preserved as supplied.

| File | Description |
| --- | --- |
| [HEK_200U_tatCre-ROI2.tif](HEK_200U_tatCre-ROI2.tif) | Original 16-bit grayscale ImageJ hyperstack; 1024 × 1024 pixels, 10 channels, 1 Z slice, 1 time point (20 MiB). |
| [merge.png](merge.png) | Representative RGB visualization of the plugin output (1024 × 1024 pixels; PNG with RGBA encoding). |

## Channel order

The channel order is read from the original TIFF slice labels.

| C index | Marker | TIFF label (first line) |
| ---: | --- | --- |
| 1 | FLAG | `01_flag.tif` |
| 2 | HA | `02_ha.tif` |
| 3 | V5 | `03_v5.tif` |
| 4 | T7 | `04_t7.tif` |
| 5 | VSVg | `05_vsvg.tif` |
| 6 | AU1 | `06_au1.tif` |
| 7 | Myc | `07_myc.tif` |
| 8 | S-tag | `08_stag.tif` |
| 9 | HSV | `09_hsv.tif` |
| 10 | DAPI | `dapi_R1.tif` |

## Usage

Open the TIFF directly in Fiji and launch the [Multiplex Channel Viewer](../../imagej/multiplex_channel_viewer/README.md). The channels are already assigned to the C dimension. The PNG is a visualization example, not the input to the viewer or a quantitative barcode map. Exact rendering settings for the PNG were not supplied.

![Representative merged image](merge.png)

This experimental region is provided to demonstrate the viewer's functionality, not as a complete imaging dataset or a standalone quantitative analysis. For scientific context, consult the associated manuscript.
