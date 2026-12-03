# Manual Fiji smoke test

Run in Fiji using the provided HEK hyperstack. Record the Fiji/ImageJ version, OS and any failures. The following steps are a checklist, not a claim that the GUI tests have already passed.

- [ ] Install the script and confirm that Plugins > Multiplex > Multiplex Channel Viewer appears.
- [ ] Open the original TIFF. Confirm C=10, Z=1, T=1, 16-bit, 1024 × 1024.
- [ ] Launch the viewer with the TIFF active. Confirm ten labelled channel rows and a separate RGB preview.
- [ ] Toggle each channel individually, including DAPI. All off should yield a black preview.
- [ ] Adjust colour, minimum, maximum and gamma. Confirm that the preview responds and the source remains unchanged.
- [ ] Test Auto and Auto all, both blend modes, and manual Render with auto-render disabled.
- [ ] Save a preset, change the settings, reload the preset, and confirm the settings are restored.
- [ ] Duplicate RGB and save PNG after rendering finishes; open the saved PNG and confirm dimensions and appearance.
- [ ] Close the viewer, reopen it with the original TIFF active, and confirm the source remains usable.
- [ ] Optional: repeat on a multichannel image with multiple Z slices and time points, because the HEK example has only one of each.

For pixel-level source integrity, compare the original channel arrays before and after the test (e.g. save an unchanged copy as TIFF and compare pixel values). Do not use the RGB preview for this comparison.
