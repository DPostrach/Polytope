# Multiplex Channel Viewer for Fiji

A Jython-based viewer for multiplexed grayscale hyperstacks, including Polytope imaging data with nine epitope channels and additional markers. The viewer renders a separate RGB preview without changing the source image pixels.

![Representative RGB output from the HEK Polytope example](../../example_data/multiplexed_imaging/merge.png)

*Representative output supplied for the experimental HEK cell example. Colours and display ranges are visualization settings, not barcode calls.*

## Requirements

- Fiji (ImageJ) with the SciJava Jython scripting runtime enabled. The script uses Fiji's ImageJ and Java libraries; no external Python packages are needed. Do not run it with standalone CPython.
- An open grayscale 8-bit, 16-bit or 32-bit image with at least two channels defined in the C dimension.
- Enough memory for the source image and full-resolution RGB rendering.

## Installation

1. Locate your `Fiji.app` directory.
2. Create `Fiji.app/scripts/Plugins/Multiplex/` if it does not exist.
3. Copy [Multiplex_Channel_Viewer.py](Multiplex_Channel_Viewer.py) into that directory. Keep the filename, including underscores.
4. Restart Fiji, or select **Help > Refresh Menus**.
5. Open a grayscale hyperstack and select **Plugins > Multiplex > Multiplex Channel Viewer**.

Alternatively, open the script in the Fiji Script Editor, select Python (Jython), and run it with the source image active.

## Quick start with the experimental HEK dataset

1. Download [HEK_200U_tatCre-ROI2.tif](../../example_data/multiplexed_imaging/HEK_200U_tatCre-ROI2.tif) (approximately 20 MiB). Use the actual TIFF, not the GitHub preview.
2. In Fiji, use **File > Open** to open the TIFF. It is already an ImageJ hyperstack with 10 channels, 1 Z slice and 1 time point. No conversion is needed.
3. With the TIFF active, launch the viewer. A control window and separate RGB preview should appear. The first four channels are enabled initially.
4. Toggle channels with the **On** checkboxes. Click a colour button to choose a colour. Adjust **Minimum**, **Maximum** and **Gamma** independently. Use **Auto** for one channel or **Auto all** for all channels (default saturation: 0.35%).
5. Select **Additive** or **Maximum** blending. If the preview is too bright, reduce the number of enabled channels or change the display ranges. With auto-render off, click **Render** after changing settings.
6. Use **Save preset...** to save display settings as a `.properties` file, and **Load preset...** to restore them by channel index. Presets do not contain image data or Z/T positions.
7. Use **Duplicate RGB** or **Save PNG...** to export the current completed rendering. Wait until rendering finishes before exporting.

The [supplied representative merge](../../example_data/multiplexed_imaging/merge.png) illustrates one possible viewer output. Exact display settings for this image were not supplied, so the initial rendering is not expected to match it exactly.

See the [example dataset README](../../example_data/multiplexed_imaging/README.md) for channel identities and file information.

## Features and interpretation

- Independent channel visibility, arbitrary colours, minimum/maximum intensity and gamma.
- Additive (saturating RGB sum) or maximum (per-RGB-component maximum) blending.
- Individual or all-channel auto-contrast, Z/T selection and source Z/T synchronization.
- Save/load channel display presets; duplicate or save the RGB preview.
- No fixed channel count in the viewer; practical limits depend on image size and memory. The example contains ten channels.

The viewer is for visualization, not image registration, segmentation, quantitative intensity measurement or Polytope barcode calling. Use the original grayscale data for quantitative analysis. An RGB colour alone does not establish a barcode identity or a clonal relationship.

## Troubleshooting

- If channels appear as ordinary stack slices, use **Image > Hyperstacks > Stack to Hyperstack** and assign them to the C dimension (for the example: C=10, Z=1, T=1). This is unnecessary for the supplied TIFF when its metadata is read correctly.
- An RGB image cannot be used as the source; open the grayscale TIFF instead.
- If Fiji reports `encoding declaration in Unicode string`, use the supplied script without adding an encoding declaration.
- Large images can take time to render. Disable auto-render and use the Render button after changing settings if necessary.
- Presets are applied by channel index; check that channel order matches before reusing a preset.

## Validation

The supplied script was preserved unchanged. Static syntax checks and the example TIFF/PNG integrity and channel metadata checks were performed during packaging. A native Fiji GUI run was not performed in the packaging environment. See [TESTING.md](TESTING.md) for the manual smoke test.
