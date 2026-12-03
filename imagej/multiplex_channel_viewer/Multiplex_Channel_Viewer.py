# Multiplex_Channel_Viewer.py
#
# Fiji / ImageJ Jython script for viewing multiplexed grayscale hyperstacks
# with more channels than ImageJ's standard composite renderer supports.
#
# Features
# - Any number of channels (practical limit depends on image size and memory)
# - Per-channel on/off switch
# - Per-channel colour, minimum, maximum and gamma
# - Additive or maximum RGB blending
# - Auto-contrast for one channel or all channels
# - Z and time-point selection
# - Save/load display presets
# - Duplicate or save the rendered RGB preview
# - Source image remains unchanged
#
# Installation:
# Save this file as:
#   Fiji.app/scripts/Plugins/Multiplex/Multiplex_Channel_Viewer.py
# Restart Fiji or run Help > Refresh Menus.
#
# Requires an open grayscale hyperstack with channels defined in the C dimension.

from ij import IJ, ImagePlus, WindowManager
from ij.process import ByteProcessor, ColorProcessor, Blitter
from ij.plugin import ContrastEnhancer
from ij.io import FileSaver

from java.awt import BorderLayout, Color, Dimension, FlowLayout
from java.awt import GridBagConstraints, GridBagLayout, Insets
from java.awt.event import ActionListener, WindowAdapter
from java.io import File, FileInputStream, FileOutputStream
from java.lang import Runnable, Thread
from java.util import Properties

from javax.swing import (
    BorderFactory, BoxLayout, JButton, JCheckBox, JComboBox, JFileChooser,
    JFrame, JLabel, JOptionPane, JPanel, JScrollPane, JSpinner,
    JColorChooser, SwingUtilities, Timer, SpinnerNumberModel
)
from javax.swing.event import ChangeListener

import traceback


SCRIPT_NAME = "Multiplex Channel Viewer"
AUTO_SATURATION_DEFAULT = 0.35  # percent saturated, as in Fiji Enhance Contrast


# Bright, distinguishable starting palette for up to 15 channels.
DEFAULT_PALETTE = [
    Color(0, 90, 255),      # blue
    Color(0, 255, 0),       # green
    Color(255, 0, 255),     # magenta
    Color(255, 230, 0),     # yellow
    Color(0, 255, 255),     # cyan
    Color(255, 0, 0),       # red
    Color(255, 140, 0),     # orange
    Color(155, 80, 255),    # violet
    Color(170, 255, 0),     # lime
    Color(255, 90, 180),    # pink
    Color(0, 190, 160),     # teal
    Color(255, 190, 0),     # amber
    Color(80, 185, 255),    # sky blue
    Color(0, 255, 140),     # spring green
    Color(255, 255, 255),   # white
]


class ActionRelay(ActionListener):
    def __init__(self, function):
        self.function = function

    def actionPerformed(self, event):
        self.function(event)


class ChangeRelay(ChangeListener):
    def __init__(self, function):
        self.function = function

    def stateChanged(self, event):
        self.function(event)


class RunnableRelay(Runnable):
    def __init__(self, function):
        self.function = function

    def run(self):
        self.function()


class ClosingRelay(WindowAdapter):
    def __init__(self, function):
        self.function = function

    def windowClosing(self, event):
        self.function()


def clamp(value, lower, upper):
    return max(lower, min(upper, value))


class MultiplexChannelViewer(object):

    def __init__(self, source):
        self.source = source
        self.n_channels = source.getNChannels()
        self.n_slices = source.getNSlices()
        self.n_frames = source.getNFrames()
        self.width = source.getWidth()
        self.height = source.getHeight()

        self.channel_rows = []
        self.preview = None
        self.last_processor = None
        self.is_rendering = False
        self.render_pending = False
        self.closed = False

        self.render_timer = Timer(220, ActionRelay(self._timer_fired))
        self.render_timer.setRepeats(False)

        self._build_interface()
        self._initialise_channel_rows()
        self.frame.pack()

        screen = self.frame.getToolkit().getScreenSize()
        preferred_height = min(self.frame.getHeight(), int(screen.height * 0.86))
        preferred_width = min(max(self.frame.getWidth(), 860), int(screen.width * 0.92))
        self.frame.setSize(preferred_width, preferred_height)
        self.frame.setLocationByPlatform(True)
        self.frame.setVisible(True)

        self.request_render()

    # ----------------------------- GUI ---------------------------------

    def _build_interface(self):
        self.frame = JFrame(SCRIPT_NAME)
        self.frame.setDefaultCloseOperation(JFrame.DO_NOTHING_ON_CLOSE)
        self.frame.addWindowListener(ClosingRelay(self.close))
        self.frame.getContentPane().setLayout(BorderLayout(8, 8))

        top = JPanel()
        top.setLayout(BoxLayout(top, BoxLayout.Y_AXIS))
        top.setBorder(BorderFactory.createEmptyBorder(8, 8, 0, 8))

        source_label = JLabel(
            "<html><b>Source:</b> %s &nbsp;&nbsp; "
            "<b>Size:</b> %d x %d &nbsp;&nbsp; "
            "<b>Channels:</b> %d</html>"
            % (self.source.getTitle(), self.width, self.height, self.n_channels)
        )
        top.add(source_label)

        controls = JPanel(FlowLayout(FlowLayout.LEFT, 6, 5))

        controls.add(JLabel("Z:"))
        self.z_spinner = JSpinner(
            SpinnerNumberModel(
                int(clamp(self.source.getZ(), 1, self.n_slices)),
                1, max(1, self.n_slices), 1
            )
        )
        self.z_spinner.setPreferredSize(Dimension(65, 26))
        self.z_spinner.addChangeListener(ChangeRelay(self._control_changed))
        controls.add(self.z_spinner)

        controls.add(JLabel("T:"))
        self.t_spinner = JSpinner(
            SpinnerNumberModel(
                int(clamp(self.source.getT(), 1, self.n_frames)),
                1, max(1, self.n_frames), 1
            )
        )
        self.t_spinner.setPreferredSize(Dimension(65, 26))
        self.t_spinner.addChangeListener(ChangeRelay(self._control_changed))
        controls.add(self.t_spinner)

        sync_button = JButton("Use source Z/T")
        sync_button.addActionListener(ActionRelay(self._sync_to_source))
        controls.add(sync_button)

        controls.add(JLabel("Blend:"))
        self.blend_combo = JComboBox(["Additive", "Maximum"])
        self.blend_combo.addActionListener(ActionRelay(self._control_changed))
        controls.add(self.blend_combo)

        controls.add(JLabel("Auto contrast saturation (%):"))
        self.saturation_spinner = JSpinner(
            SpinnerNumberModel(float(AUTO_SATURATION_DEFAULT), 0.0, 20.0, 0.05)
        )
        self.saturation_spinner.setPreferredSize(Dimension(75, 26))
        controls.add(self.saturation_spinner)

        self.auto_render_box = JCheckBox("Auto-render", True)
        controls.add(self.auto_render_box)

        top.add(controls)
        self.frame.getContentPane().add(top, BorderLayout.NORTH)

        self.rows_panel = JPanel(GridBagLayout())
        self.rows_panel.setBorder(BorderFactory.createEmptyBorder(4, 8, 4, 8))
        self._add_header_row()

        scroll = JScrollPane(self.rows_panel)
        scroll.setBorder(BorderFactory.createTitledBorder("Channel display settings"))
        scroll.getVerticalScrollBar().setUnitIncrement(18)
        self.frame.getContentPane().add(scroll, BorderLayout.CENTER)

        bottom = JPanel(FlowLayout(FlowLayout.LEFT, 6, 6))
        bottom.setBorder(BorderFactory.createEmptyBorder(0, 8, 8, 8))

        render_button = JButton("Render")
        render_button.addActionListener(ActionRelay(lambda event: self.request_render()))
        bottom.add(render_button)

        auto_all_button = JButton("Auto all")
        auto_all_button.addActionListener(ActionRelay(self._auto_all))
        bottom.add(auto_all_button)

        all_on_button = JButton("All on")
        all_on_button.addActionListener(ActionRelay(lambda event: self._set_all_enabled(True)))
        bottom.add(all_on_button)

        all_off_button = JButton("All off")
        all_off_button.addActionListener(ActionRelay(lambda event: self._set_all_enabled(False)))
        bottom.add(all_off_button)

        reset_colours_button = JButton("Reset colours")
        reset_colours_button.addActionListener(ActionRelay(self._reset_colours))
        bottom.add(reset_colours_button)

        duplicate_button = JButton("Duplicate RGB")
        duplicate_button.addActionListener(ActionRelay(self._duplicate_rgb))
        bottom.add(duplicate_button)

        save_png_button = JButton("Save PNG...")
        save_png_button.addActionListener(ActionRelay(self._save_png))
        bottom.add(save_png_button)

        save_preset_button = JButton("Save preset...")
        save_preset_button.addActionListener(ActionRelay(self._save_preset))
        bottom.add(save_preset_button)

        load_preset_button = JButton("Load preset...")
        load_preset_button.addActionListener(ActionRelay(self._load_preset))
        bottom.add(load_preset_button)

        close_button = JButton("Close")
        close_button.addActionListener(ActionRelay(lambda event: self.close()))
        bottom.add(close_button)

        self.status_label = JLabel(" ")
        bottom.add(self.status_label)

        self.frame.getContentPane().add(bottom, BorderLayout.SOUTH)

    def _add_header_row(self):
        headers = ["On", "Channel", "Colour", "Minimum", "Maximum", "Gamma", ""]
        weights = [0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]

        for column, text in enumerate(headers):
            constraints = GridBagConstraints()
            constraints.gridx = column
            constraints.gridy = 0
            constraints.weightx = weights[column]
            constraints.fill = (
                GridBagConstraints.HORIZONTAL
                if column == 1 else GridBagConstraints.NONE
            )
            constraints.anchor = GridBagConstraints.WEST
            constraints.insets = Insets(2, 4, 4, 4)
            label = JLabel("<html><b>%s</b></html>" % text)
            self.rows_panel.add(label, constraints)

    def _initialise_channel_rows(self):
        z = int(self.z_spinner.getValue())
        t = int(self.t_spinner.getValue())

        for channel in range(1, self.n_channels + 1):
            colour = DEFAULT_PALETTE[(channel - 1) % len(DEFAULT_PALETTE)]
            minimum, maximum = self._auto_range(
                channel, z, t, AUTO_SATURATION_DEFAULT
            )
            row = self._create_channel_row(
                channel, colour, minimum, maximum
            )
            self.channel_rows.append(row)
            self._add_channel_row_to_panel(row, channel)

        # Keep a few channels visible initially rather than creating a
        # completely white overlay from 9-15 simultaneously active channels.
        initial_visible = min(4, self.n_channels)
        for index, row in enumerate(self.channel_rows):
            row["enabled"].setSelected(index < initial_visible)

        # Filler keeps rows aligned to the top of the scroll pane.
        filler_constraints = GridBagConstraints()
        filler_constraints.gridx = 0
        filler_constraints.gridy = self.n_channels + 1
        filler_constraints.gridwidth = 7
        filler_constraints.weightx = 1.0
        filler_constraints.weighty = 1.0
        filler_constraints.fill = GridBagConstraints.BOTH
        self.rows_panel.add(JPanel(), filler_constraints)

    def _create_channel_row(self, channel, colour, minimum, maximum):
        enabled = JCheckBox()
        enabled.addActionListener(ActionRelay(self._control_changed))

        channel_name = self._channel_name(channel)
        channel_label = JLabel(channel_name)
        channel_label.setToolTipText(channel_name)

        colour_button = JButton()
        colour_button.setPreferredSize(Dimension(94, 26))
        colour_button.setOpaque(True)

        value_range = max(abs(maximum - minimum), 1.0)
        step = max(value_range / 500.0, 0.001)

        minimum_spinner = JSpinner(
            SpinnerNumberModel(float(minimum), -1.0e300, 1.0e300, float(step))
        )
        maximum_spinner = JSpinner(
            SpinnerNumberModel(float(maximum), -1.0e300, 1.0e300, float(step))
        )
        gamma_spinner = JSpinner(
            SpinnerNumberModel(1.0, 0.05, 10.0, 0.05)
        )

        for spinner in [minimum_spinner, maximum_spinner]:
            spinner.setPreferredSize(Dimension(112, 26))
            spinner.setEditor(JSpinner.NumberEditor(spinner, "0.###"))
            spinner.addChangeListener(ChangeRelay(self._control_changed))

        gamma_spinner.setPreferredSize(Dimension(72, 26))
        gamma_spinner.setEditor(JSpinner.NumberEditor(gamma_spinner, "0.00"))
        gamma_spinner.addChangeListener(ChangeRelay(self._control_changed))

        auto_button = JButton("Auto")
        auto_button.setPreferredSize(Dimension(68, 26))

        row = {
            "channel": channel,
            "name": channel_name,
            "enabled": enabled,
            "label": channel_label,
            "colour": colour,
            "colour_button": colour_button,
            "minimum": minimum_spinner,
            "maximum": maximum_spinner,
            "gamma": gamma_spinner,
            "auto_button": auto_button,
        }

        colour_button.addActionListener(
            ActionRelay(lambda event, current=row: self._choose_colour(current))
        )
        auto_button.addActionListener(
            ActionRelay(lambda event, current=row: self._auto_one(current))
        )
        self._update_colour_button(row)

        return row

    def _add_channel_row_to_panel(self, row, row_number):
        components = [
            row["enabled"],
            row["label"],
            row["colour_button"],
            row["minimum"],
            row["maximum"],
            row["gamma"],
            row["auto_button"],
        ]

        for column, component in enumerate(components):
            constraints = GridBagConstraints()
            constraints.gridx = column
            constraints.gridy = row_number
            constraints.weightx = 1.0 if column == 1 else 0.0
            constraints.fill = (
                GridBagConstraints.HORIZONTAL
                if column == 1 else GridBagConstraints.NONE
            )
            constraints.anchor = GridBagConstraints.WEST
            constraints.insets = Insets(2, 4, 2, 4)
            self.rows_panel.add(component, constraints)

    # --------------------------- Source data ----------------------------

    def _source_is_open(self):
        return WindowManager.getImage(self.source.getID()) is not None

    def _channel_name(self, channel):
        try:
            index = self.source.getStackIndex(channel, 1, 1)
            label = self.source.getStack().getSliceLabel(index)
            if label:
                label = label.split("\n")[0].strip()
                if label:
                    if len(label) > 52:
                        label = label[:49] + "..."
                    return "C%d - %s" % (channel, label)
        except:
            pass
        return "C%d" % channel

    def _get_processor(self, channel, z, t):
        index = self.source.getStackIndex(channel, z, t)
        return self.source.getStack().getProcessor(index)

    def _auto_range(self, channel, z, t, saturation):
        processor = self._get_processor(channel, z, t).duplicate()

        try:
            ContrastEnhancer().stretchHistogram(processor, float(saturation))
            minimum = float(processor.getMin())
            maximum = float(processor.getMax())
        except:
            statistics = processor.getStatistics()
            minimum = float(statistics.min)
            maximum = float(statistics.max)

        if maximum <= minimum:
            statistics = processor.getStatistics()
            minimum = float(statistics.min)
            maximum = float(statistics.max)

        if maximum <= minimum:
            maximum = minimum + 1.0

        return minimum, maximum

    # --------------------------- Event handling -------------------------

    def _control_changed(self, event=None):
        self.schedule_render()

    def _timer_fired(self, event=None):
        self.request_render()

    def schedule_render(self):
        if self.closed or not self.auto_render_box.isSelected():
            return
        self.render_timer.restart()

    def _sync_to_source(self, event=None):
        self.z_spinner.setValue(
            int(clamp(self.source.getZ(), 1, self.n_slices))
        )
        self.t_spinner.setValue(
            int(clamp(self.source.getT(), 1, self.n_frames))
        )
        self.schedule_render()

    def _choose_colour(self, row):
        selected = JColorChooser.showDialog(
            self.frame, "Choose colour for %s" % row["name"], row["colour"]
        )
        if selected is not None:
            row["colour"] = selected
            self._update_colour_button(row)
            self.schedule_render()

    def _update_colour_button(self, row):
        colour = row["colour"]
        row["colour_button"].setBackground(colour)
        luminance = (
            0.2126 * colour.getRed()
            + 0.7152 * colour.getGreen()
            + 0.0722 * colour.getBlue()
        )
        row["colour_button"].setForeground(
            Color.BLACK if luminance > 145 else Color.WHITE
        )
        row["colour_button"].setText(
            "#%02X%02X%02X"
            % (colour.getRed(), colour.getGreen(), colour.getBlue())
        )

    def _auto_one(self, row):
        if not self._source_is_open():
            IJ.error(SCRIPT_NAME, "The source image has been closed.")
            return

        z = int(self.z_spinner.getValue())
        t = int(self.t_spinner.getValue())
        saturation = float(self.saturation_spinner.getValue())
        minimum, maximum = self._auto_range(
            row["channel"], z, t, saturation
        )
        row["minimum"].setValue(float(minimum))
        row["maximum"].setValue(float(maximum))
        self.schedule_render()

    def _auto_all(self, event=None):
        if not self._source_is_open():
            IJ.error(SCRIPT_NAME, "The source image has been closed.")
            return

        z = int(self.z_spinner.getValue())
        t = int(self.t_spinner.getValue())
        saturation = float(self.saturation_spinner.getValue())
        self.status_label.setText("Calculating display ranges...")

        for row in self.channel_rows:
            minimum, maximum = self._auto_range(
                row["channel"], z, t, saturation
            )
            row["minimum"].setValue(float(minimum))
            row["maximum"].setValue(float(maximum))

        self.status_label.setText("Auto contrast complete")
        self.schedule_render()

    def _set_all_enabled(self, enabled):
        for row in self.channel_rows:
            row["enabled"].setSelected(enabled)
        self.schedule_render()

    def _reset_colours(self, event=None):
        for index, row in enumerate(self.channel_rows):
            row["colour"] = DEFAULT_PALETTE[index % len(DEFAULT_PALETTE)]
            self._update_colour_button(row)
        self.schedule_render()

    # ------------------------------ Render ------------------------------

    def _collect_render_settings(self):
        settings = {
            "z": int(self.z_spinner.getValue()),
            "t": int(self.t_spinner.getValue()),
            "blend": str(self.blend_combo.getSelectedItem()),
            "channels": [],
        }

        for row in self.channel_rows:
            if not row["enabled"].isSelected():
                continue

            minimum = float(row["minimum"].getValue())
            maximum = float(row["maximum"].getValue())
            if maximum <= minimum:
                maximum = minimum + 1.0

            colour = row["colour"]
            settings["channels"].append({
                "channel": row["channel"],
                "minimum": minimum,
                "maximum": maximum,
                "gamma": float(row["gamma"].getValue()),
                "red": colour.getRed(),
                "green": colour.getGreen(),
                "blue": colour.getBlue(),
            })

        return settings

    def request_render(self):
        if self.closed:
            return

        if not self._source_is_open():
            IJ.error(SCRIPT_NAME, "The source image has been closed.")
            return

        if self.is_rendering:
            self.render_pending = True
            return

        settings = self._collect_render_settings()
        self.is_rendering = True
        self.render_pending = False
        self.status_label.setText(
            "Rendering %d active channel(s)..." % len(settings["channels"])
        )

        worker = Thread(
            RunnableRelay(lambda: self._render_in_background(settings)),
            "Multiplex-Channel-Viewer-render"
        )
        worker.setDaemon(True)
        worker.start()

    def _render_in_background(self, settings):
        try:
            red = ByteProcessor(self.width, self.height)
            green = ByteProcessor(self.width, self.height)
            blue = ByteProcessor(self.width, self.height)

            mode = (
                Blitter.ADD
                if settings["blend"] == "Additive"
                else Blitter.MAX
            )

            for channel_settings in settings["channels"]:
                processor = self._get_processor(
                    channel_settings["channel"],
                    settings["z"],
                    settings["t"]
                ).duplicate()

                processor.setMinAndMax(
                    channel_settings["minimum"],
                    channel_settings["maximum"]
                )
                byte_processor = processor.convertToByteProcessor(True)

                gamma = channel_settings["gamma"]
                if abs(gamma - 1.0) > 0.000001:
                    byte_processor.gamma(gamma)

                self._add_colour_component(
                    red, byte_processor,
                    channel_settings["red"], mode
                )
                self._add_colour_component(
                    green, byte_processor,
                    channel_settings["green"], mode
                )
                self._add_colour_component(
                    blue, byte_processor,
                    channel_settings["blue"], mode
                )

            colour_processor = ColorProcessor(self.width, self.height)
            colour_processor.setRGB(
                red.getPixels(), green.getPixels(), blue.getPixels()
            )

            SwingUtilities.invokeLater(
                RunnableRelay(
                    lambda: self._finish_render(colour_processor, settings)
                )
            )

        except Exception:
            error_text = traceback.format_exc()
            SwingUtilities.invokeLater(
                RunnableRelay(lambda: self._render_failed(error_text))
            )

    def _add_colour_component(self, destination, source, component, mode):
        if component <= 0:
            return
        scaled = source.duplicate()
        if component < 255:
            scaled.multiply(float(component) / 255.0)
        destination.copyBits(scaled, 0, 0, mode)

    def _finish_render(self, processor, settings):
        if self.closed:
            return

        self.last_processor = processor.duplicate()
        title = "Multiplex RGB - %s - Z%d T%d" % (
            self.source.getTitle(), settings["z"], settings["t"]
        )

        if self.preview is None or self.preview.getWindow() is None:
            self.preview = ImagePlus(title, processor)
            try:
                self.preview.setCalibration(self.source.getCalibration().copy())
            except:
                pass
            self.preview.show()
        else:
            self.preview.setTitle(title)
            self.preview.setProcessor(processor)
            self.preview.updateAndDraw()

        self.status_label.setText(
            "Rendered %d active channel(s)" % len(settings["channels"])
        )
        self.is_rendering = False

        if self.render_pending:
            self.render_pending = False
            self.request_render()

    def _render_failed(self, error_text):
        self.is_rendering = False
        self.render_pending = False
        self.status_label.setText("Render failed")
        IJ.log("[%s]\n%s" % (SCRIPT_NAME, error_text))
        IJ.error(
            SCRIPT_NAME,
            "Rendering failed. The full error was written to the Fiji Log window."
        )

    # --------------------------- Output ---------------------------------

    def _duplicate_rgb(self, event=None):
        if self.last_processor is None:
            IJ.error(SCRIPT_NAME, "Render a preview first.")
            return

        duplicate = ImagePlus(
            "Multiplex RGB copy - %s" % self.source.getTitle(),
            self.last_processor.duplicate()
        )
        try:
            duplicate.setCalibration(self.source.getCalibration().copy())
        except:
            pass
        duplicate.show()

    def _save_png(self, event=None):
        if self.last_processor is None:
            IJ.error(SCRIPT_NAME, "Render a preview first.")
            return

        chooser = JFileChooser()
        chooser.setDialogTitle("Save multiplex RGB preview as PNG")
        chooser.setSelectedFile(
            File("Multiplex_RGB_%s.png" % self._safe_filename(self.source.getTitle()))
        )
        result = chooser.showSaveDialog(self.frame)
        if result != JFileChooser.APPROVE_OPTION:
            return

        path = chooser.getSelectedFile().getAbsolutePath()
        if not path.lower().endswith(".png"):
            path += ".png"

        output = ImagePlus("Multiplex RGB", self.last_processor.duplicate())
        success = FileSaver(output).saveAsPng(path)
        if success:
            self.status_label.setText("Saved: %s" % path)
        else:
            IJ.error(SCRIPT_NAME, "Could not save the PNG file.")

    # --------------------------- Presets --------------------------------

    def _save_preset(self, event=None):
        chooser = JFileChooser()
        chooser.setDialogTitle("Save channel display preset")
        result = chooser.showSaveDialog(self.frame)
        if result != JFileChooser.APPROVE_OPTION:
            return

        path = chooser.getSelectedFile().getAbsolutePath()
        if not path.lower().endswith(".properties"):
            path += ".properties"

        properties = Properties()
        properties.setProperty("viewer.version", "1")
        properties.setProperty("source.channels", str(self.n_channels))
        properties.setProperty(
            "blend.mode", str(self.blend_combo.getSelectedItem())
        )
        properties.setProperty(
            "auto.saturation", str(self.saturation_spinner.getValue())
        )

        for index, row in enumerate(self.channel_rows):
            prefix = "channel.%d." % (index + 1)
            colour = row["colour"]
            properties.setProperty(
                prefix + "enabled",
                "true" if row["enabled"].isSelected() else "false"
            )
            properties.setProperty(
                prefix + "colour",
                "%d,%d,%d"
                % (colour.getRed(), colour.getGreen(), colour.getBlue())
            )
            properties.setProperty(
                prefix + "minimum", str(row["minimum"].getValue())
            )
            properties.setProperty(
                prefix + "maximum", str(row["maximum"].getValue())
            )
            properties.setProperty(
                prefix + "gamma", str(row["gamma"].getValue())
            )

        stream = FileOutputStream(path)
        try:
            properties.store(stream, "Multiplex Channel Viewer display preset")
        finally:
            stream.close()

        self.status_label.setText("Preset saved: %s" % path)

    def _load_preset(self, event=None):
        chooser = JFileChooser()
        chooser.setDialogTitle("Load channel display preset")
        result = chooser.showOpenDialog(self.frame)
        if result != JFileChooser.APPROVE_OPTION:
            return

        path = chooser.getSelectedFile().getAbsolutePath()
        properties = Properties()
        stream = FileInputStream(path)
        try:
            properties.load(stream)
        finally:
            stream.close()

        stored_channels = int(
            properties.getProperty("source.channels", str(self.n_channels))
        )
        if stored_channels != self.n_channels:
            answer = JOptionPane.showConfirmDialog(
                self.frame,
                "This preset was saved for %d channels, but the current image "
                "has %d channels.\nLoad the matching channel indices anyway?"
                % (stored_channels, self.n_channels),
                SCRIPT_NAME,
                JOptionPane.YES_NO_OPTION
            )
            if answer != JOptionPane.YES_OPTION:
                return

        blend = properties.getProperty("blend.mode", "Additive")
        self.blend_combo.setSelectedItem(blend)

        saturation = properties.getProperty("auto.saturation", None)
        if saturation is not None:
            self.saturation_spinner.setValue(float(saturation))

        for index, row in enumerate(self.channel_rows):
            prefix = "channel.%d." % (index + 1)

            enabled = properties.getProperty(prefix + "enabled", None)
            if enabled is not None:
                row["enabled"].setSelected(enabled.lower() == "true")

            colour_text = properties.getProperty(prefix + "colour", None)
            if colour_text is not None:
                values = [int(value) for value in colour_text.split(",")]
                if len(values) == 3:
                    row["colour"] = Color(
                        clamp(values[0], 0, 255),
                        clamp(values[1], 0, 255),
                        clamp(values[2], 0, 255)
                    )
                    self._update_colour_button(row)

            minimum = properties.getProperty(prefix + "minimum", None)
            maximum = properties.getProperty(prefix + "maximum", None)
            gamma = properties.getProperty(prefix + "gamma", None)

            if minimum is not None:
                row["minimum"].setValue(float(minimum))
            if maximum is not None:
                row["maximum"].setValue(float(maximum))
            if gamma is not None:
                row["gamma"].setValue(float(gamma))

        self.status_label.setText("Preset loaded: %s" % path)
        self.schedule_render()

    # ----------------------------- Utility ------------------------------

    def _safe_filename(self, text):
        safe = []
        for character in text:
            if character.isalnum() or character in "-_":
                safe.append(character)
            else:
                safe.append("_")
        return "".join(safe)

    def close(self, event=None):
        if self.closed:
            return
        self.closed = True
        self.render_timer.stop()
        self.frame.dispose()


def launch():
    source = WindowManager.getCurrentImage()

    if source is None:
        IJ.error(
            SCRIPT_NAME,
            "Open a multiplexed grayscale image or hyperstack first."
        )
        return

    if source.getNChannels() < 2:
        IJ.error(
            SCRIPT_NAME,
            "The active image has only one defined channel.\n\n"
            "If the channels are stored as ordinary stack slices, first use "
            "Image > Hyperstacks > Stack to Hyperstack and assign them to the "
            "channel (C) dimension."
        )
        return

    if source.getBitDepth() == 24:
        IJ.error(
            SCRIPT_NAME,
            "The source is RGB. This viewer expects separate 8-bit, 16-bit, "
            "or 32-bit grayscale channels."
        )
        return

    MultiplexChannelViewer(source)


launch()
