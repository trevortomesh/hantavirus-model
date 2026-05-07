import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import javax.imageio.ImageIO;

/**
 * SEIRGraphicsUtility — Publication-quality chart renderer and CSV exporter for
 * {@link HantavirusSEIR} simulation output.
 *
 * <h2>Outputs</h2>
 * <p>Running this class produces four files in an output directory (default: {@code graphics/}):</p>
 * <ol>
 *   <li><strong>seir_compartments.png</strong> — All four SEIR compartments on a single axes.
 *       Useful for seeing how S, E, I, and R evolve together over the simulation horizon.</li>
 *   <li><strong>infectious_incidence.png</strong> — Infectious prevalence (left axis) overlaid
 *       with daily new exposures / incidence (right axis, derived as ΔS per day).</li>
 *   <li><strong>eir_zoomed.png</strong> — Exposed, Infectious, and Recovered only, with the
 *       Susceptible series removed so small-count dynamics are visible without scale compression.</li>
 *   <li><strong>seir_timeseries.csv</strong> — Raw daily values (S, E, I, R, daily incidence)
 *       suitable for import into R, Python/pandas, or Excel.</li>
 * </ol>
 *
 * <h2>Command-Line Usage</h2>
 * <pre>
 *   java SEIRGraphicsUtility [outputDir [days [dt [method]]]]
 *
 *   outputDir  — destination folder for generated files (default: "graphics")
 *   days       — simulation horizon in days          (default: from HantavirusSEIR)
 *   dt         — integration time step in days       (default: from HantavirusSEIR)
 *   method     — EULER or RK4                        (default: from HantavirusSEIR)
 * </pre>
 *
 * <h2>Rendering Details</h2>
 * <p>All charts are rendered at {@value #WIDTH}×{@value #HEIGHT} pixels using Java2D with
 * full anti-aliasing. No third-party charting library is required — the renderer is
 * intentionally self-contained so the project has zero runtime dependencies.</p>
 *
 * @author Dr. Trevor M. Tomesh (realdrtt@protonmail.com)
 * @version 1.0
 * @see HantavirusSEIR
 */
public class SEIRGraphicsUtility {

    /** Output image width in pixels. */
    private static final int WIDTH = 1400;
    /** Output image height in pixels. */
    private static final int HEIGHT = 820;

    // =========================================================================
    // Entry point
    // =========================================================================

    /**
     * Runs the simulation and writes all output files.
     *
     * <p>Accepts up to four positional arguments (all optional):</p>
     * <ol>
     *   <li>Output directory path (default: {@code "graphics"})</li>
     *   <li>Simulation days (default: {@link HantavirusSEIR#getDefaultDays()})</li>
     *   <li>Time step dt (default: {@link HantavirusSEIR#getDefaultDt()})</li>
     *   <li>Integration method: {@code EULER} or {@code RK4}
     *       (default: {@link HantavirusSEIR#getDefaultMethod()})</li>
     * </ol>
     *
     * @param args command-line arguments (all optional, see above)
     * @throws IOException if a chart or CSV file cannot be written
     */
    public static void main(String[] args) throws IOException {
        int days = HantavirusSEIR.getDefaultDays();
        double dt = HantavirusSEIR.getDefaultDt();
        HantavirusSEIR.IntegrationMethod method = HantavirusSEIR.getDefaultMethod();
        String outputDir = "output/graphics";

        if (args.length >= 1) { outputDir = args[0]; }
        if (args.length >= 2) { days = Integer.parseInt(args[1]); }
        if (args.length >= 3) { dt = Double.parseDouble(args[2]); }
        if (args.length >= 4) {
            method = HantavirusSEIR.IntegrationMethod.valueOf(args[3].trim().toUpperCase());
        }

        List<HantavirusSEIR.SEIRPoint> data = HantavirusSEIR.simulate(days, dt, method);
        Path out = Paths.get(outputDir);
        Files.createDirectories(out);

        Path chart1 = out.resolve("seir_compartments.png");
        Path chart2 = out.resolve("infectious_incidence.png");
        Path chart3 = out.resolve("eir_zoomed.png");
        Path csv    = out.resolve("seir_timeseries.csv");

        renderCompartmentChart(data, chart1);
        renderInfectiousIncidenceChart(data, chart2);
        renderZoomedEIRChart(data, chart3);
        writeCsv(data, csv);

        System.out.println("Generated files:");
        System.out.println("- integrator: " + method);
        System.out.println("- " + chart1.toAbsolutePath());
        System.out.println("- " + chart2.toAbsolutePath());
        System.out.println("- " + chart3.toAbsolutePath());
        System.out.println("- " + csv.toAbsolutePath());
    }

    // =========================================================================
    // Chart renderers
    // =========================================================================

    /**
     * Renders the full four-compartment SEIR chart.
     *
     * <p>The y-axis automatically scales to the maximum value across all compartments.
     * A peak-infectious annotation dot and label are drawn by {@link #drawSeries}.</p>
     *
     * @param data   simulation output from {@link HantavirusSEIR#simulate}
     * @param target destination PNG file path
     * @throws IOException if the file cannot be written
     */
    private static void renderCompartmentChart(List<HantavirusSEIR.SEIRPoint> data, Path target) throws IOException {
        BufferedImage img = createCanvas();
        Graphics2D g = setupGraphics(img);

        int left = 90, right = WIDTH - 40, top = 90, bottom = HEIGHT - 80;

        double maxY = 0;
        for (HantavirusSEIR.SEIRPoint p : data) {
            maxY = Math.max(maxY, Math.max(Math.max(p.susceptible, p.exposed), Math.max(p.infectious, p.recovered)));
        }
        maxY *= 1.05; // 5 % headroom above the highest series

        drawBackground(g);
        drawTitle(g, "Hantavirus SEIR Compartments", "R0 = " + String.format("%.2f", HantavirusSEIR.getR0()));
        drawAxes(g, left, right, top, bottom, data.get(data.size() - 1).day, maxY, "Day", "People");

        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.susceptible, new Color(35, 117, 220), 3f, "Susceptible");
        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.exposed,     new Color(247, 147, 30), 3f, "Exposed");
        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.infectious,  new Color(204, 52, 45),  3.5f, "Infectious");
        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.recovered,   new Color(30, 160, 102), 3f, "Recovered");

        drawLegend(g,
            new String[] {"Susceptible", "Exposed", "Infectious", "Recovered"},
            new Color[]  {new Color(35, 117, 220), new Color(247, 147, 30), new Color(204, 52, 45), new Color(30, 160, 102)},
            right - 230, top + 20);

        g.dispose();
        ImageIO.write(img, "png", target.toFile());
    }

    /**
     * Renders the dual-axis infectious prevalence / daily incidence chart.
     *
     * <p>Left axis: Infectious prevalence (I compartment).
     * Right axis: Daily new exposures, approximated as the daily decrease in S
     * (i.e., {@code max(0, S[t-1] − S[t])}).</p>
     *
     * @param data   simulation output from {@link HantavirusSEIR#simulate}
     * @param target destination PNG file path
     * @throws IOException if the file cannot be written
     */
    private static void renderInfectiousIncidenceChart(List<HantavirusSEIR.SEIRPoint> data, Path target) throws IOException {
        BufferedImage img = createCanvas();
        Graphics2D g = setupGraphics(img);

        int left = 90, right = WIDTH - 90, top = 90, bottom = HEIGHT - 80;

        // Compute daily incidence as ΔS (new infections entering E each day).
        List<Double> dailyIncidence = new ArrayList<>();
        double maxI = 0;
        double maxIncidence = 0;

        dailyIncidence.add(0.0); // day 0 has no prior day to diff against
        for (int i = 1; i < data.size(); i++) {
            double incidence = Math.max(0.0, data.get(i - 1).susceptible - data.get(i).susceptible);
            dailyIncidence.add(incidence);
            maxIncidence = Math.max(maxIncidence, incidence);
            maxI = Math.max(maxI, data.get(i).infectious);
        }
        maxI        *= 1.1;
        maxIncidence *= 1.2;

        drawBackground(g);
        drawTitle(g, "Infectious Prevalence and Daily Incidence", "Infectious (left axis), new exposures/day (right axis)");
        drawAxes(g, left, right, top, bottom, data.get(data.size() - 1).day, maxI, "Day", "Infectious");
        drawRightAxis(g, right, top, bottom, maxIncidence, "Daily incidence");

        drawSeries(g, data, left, right, top, bottom, maxI, p -> p.infectious, new Color(180, 35, 35), 3.8f, "Infectious");
        drawSeriesFromValues(g, dailyIncidence, left, right, top, bottom, maxIncidence, new Color(95, 90, 210), 3f);

        drawLegend(g,
            new String[] {"Infectious", "Daily incidence"},
            new Color[]  {new Color(180, 35, 35), new Color(95, 90, 210)},
            right - 250, top + 20);

        g.dispose();
        ImageIO.write(img, "png", target.toFile());
    }

    /**
     * Renders a zoomed view of the E, I, and R compartments only.
     *
     * <p>Because the Susceptible series (S ≈ 157 M) dwarfs E, I, and R at early stages,
     * including it makes the epidemiologically interesting dynamics invisible.
     * This chart removes S entirely so the y-axis can scale to the actual peak of E, I, R.</p>
     *
     * @param data   simulation output from {@link HantavirusSEIR#simulate}
     * @param target destination PNG file path
     * @throws IOException if the file cannot be written
     */
    private static void renderZoomedEIRChart(List<HantavirusSEIR.SEIRPoint> data, Path target) throws IOException {
        BufferedImage img = createCanvas();
        Graphics2D g = setupGraphics(img);

        int left = 90, right = WIDTH - 40, top = 90, bottom = HEIGHT - 80;

        double maxY = 0;
        for (HantavirusSEIR.SEIRPoint p : data) {
            maxY = Math.max(maxY, Math.max(p.exposed, Math.max(p.infectious, p.recovered)));
        }
        maxY = Math.max(maxY * 1.2, 5.0); // minimum 5 so the axis is always legible

        drawBackground(g);
        drawTitle(g, "Zoomed Epidemiologic View (E, I, R)", "Low-count dynamics without susceptible-scale compression");
        drawAxes(g, left, right, top, bottom, data.get(data.size() - 1).day, maxY, "Day", "People");

        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.exposed,    new Color(247, 147, 30), 3.5f, "Exposed");
        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.infectious, new Color(204, 52, 45),  3.8f, "Infectious");
        drawSeries(g, data, left, right, top, bottom, maxY, p -> p.recovered,  new Color(30, 160, 102), 3.5f, "Recovered");

        drawLegend(g,
            new String[] {"Exposed", "Infectious", "Recovered"},
            new Color[]  {new Color(247, 147, 30), new Color(204, 52, 45), new Color(30, 160, 102)},
            right - 230, top + 20);

        g.dispose();
        ImageIO.write(img, "png", target.toFile());
    }

    // =========================================================================
    // CSV export
    // =========================================================================

    /**
     * Writes simulation data to a CSV file.
     *
     * <p>Columns: {@code day, susceptible, exposed, infectious, recovered, daily_incidence}.
     * Daily incidence is the decrease in S from the previous day (i.e., new infections entering E).
     * Day 0 incidence is reported as 0 because there is no prior day.</p>
     *
     * @param data   simulation output from {@link HantavirusSEIR#simulate}
     * @param target destination CSV file path
     * @throws IOException if the file cannot be written
     */
    private static void writeCsv(List<HantavirusSEIR.SEIRPoint> data, Path target) throws IOException {
        StringBuilder sb = new StringBuilder();
        sb.append("day,susceptible,exposed,infectious,recovered,daily_incidence\n");

        for (int i = 0; i < data.size(); i++) {
            HantavirusSEIR.SEIRPoint p = data.get(i);
            double incidence = (i > 0)
                ? Math.max(0.0, data.get(i - 1).susceptible - p.susceptible)
                : 0.0;
            sb.append(p.day).append(',')
              .append(p.susceptible).append(',')
              .append(p.exposed).append(',')
              .append(p.infectious).append(',')
              .append(p.recovered).append(',')
              .append(incidence).append('\n');
        }

        Files.writeString(target, sb.toString(), StandardCharsets.UTF_8);
    }

    // =========================================================================
    // Rendering primitives
    // =========================================================================

    /**
     * Creates a blank ARGB canvas at the standard chart resolution.
     *
     * @return new {@link BufferedImage} of type {@link BufferedImage#TYPE_INT_ARGB}
     */
    private static BufferedImage createCanvas() {
        return new BufferedImage(WIDTH, HEIGHT, BufferedImage.TYPE_INT_ARGB);
    }

    /**
     * Initialises a {@link Graphics2D} context with full anti-aliasing enabled.
     *
     * @param img image to create the context for
     * @return configured {@link Graphics2D}; caller is responsible for calling {@code dispose()}
     */
    private static Graphics2D setupGraphics(BufferedImage img) {
        Graphics2D g = img.createGraphics();
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,      RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
        return g;
    }

    /**
     * Paints a subtle vertical gradient background across the full canvas.
     * Top colour is a very light blue-white; bottom is near-white.
     *
     * @param g graphics context
     */
    private static void drawBackground(Graphics2D g) {
        Color top    = new Color(241, 247, 255);
        Color bottom = new Color(250, 253, 255);

        for (int y = 0; y < HEIGHT; y++) {
            float t = (float) y / (float) HEIGHT;
            int r  = (int) (top.getRed()   + (bottom.getRed()   - top.getRed())   * t);
            int gg = (int) (top.getGreen() + (bottom.getGreen() - top.getGreen()) * t);
            int b  = (int) (top.getBlue()  + (bottom.getBlue()  - top.getBlue())  * t);
            g.setColor(new Color(r, gg, b));
            g.drawLine(0, y, WIDTH, y);
        }
    }

    /**
     * Draws the chart title and subtitle text.
     *
     * @param g        graphics context
     * @param title    main title (large, bold, serif)
     * @param subtitle subtitle / caption (smaller, plain, sans-serif)
     */
    private static void drawTitle(Graphics2D g, String title, String subtitle) {
        g.setFont(new Font("Serif", Font.BOLD, 34));
        g.setColor(new Color(25, 40, 68));
        g.drawString(title, 60, 52);

        g.setFont(new Font("SansSerif", Font.PLAIN, 19));
        g.setColor(new Color(75, 85, 105));
        g.drawString(subtitle, 60, 76);
    }

    /**
     * Draws the left (primary) y-axis, x-axis, tick marks, grid lines, and axis labels.
     *
     * <p>X ticks are spaced evenly across 10 intervals; y ticks across 8 intervals.
     * Grid lines are drawn in a very light blue before axis lines so they appear behind data.</p>
     *
     * @param g      graphics context
     * @param left   x-coordinate of the left axis line (pixels)
     * @param right  x-coordinate of the right plot edge (pixels)
     * @param top    y-coordinate of the top plot edge (pixels)
     * @param bottom y-coordinate of the x-axis line (pixels)
     * @param maxDay maximum day value (x-axis range end)
     * @param maxY   maximum y value (left axis range end)
     * @param xLabel label for the x-axis
     * @param yLabel label for the left y-axis (rendered rotated 90°)
     */
    private static void drawAxes(Graphics2D g, int left, int right, int top, int bottom,
                                 int maxDay, double maxY, String xLabel, String yLabel) {
        g.setColor(new Color(68, 78, 100));
        g.setStroke(new BasicStroke(2f));
        g.drawLine(left, bottom, right, bottom);
        g.drawLine(left, top, left, bottom);

        g.setFont(new Font("SansSerif", Font.PLAIN, 14));

        int xTicks = 10;
        for (int i = 0; i <= xTicks; i++) {
            int x   = left + (right - left) * i / xTicks;
            int day = maxDay * i / xTicks;
            g.setColor(new Color(68, 78, 100));
            g.setStroke(new BasicStroke(2f));
            g.drawLine(x, bottom, x, bottom + 6);
            g.drawString(Integer.toString(day), x - 12, bottom + 24);

            // Grid line
            g.setColor(new Color(210, 220, 238));
            g.setStroke(new BasicStroke(1f));
            g.drawLine(x, top, x, bottom);
        }

        int yTicks = 8;
        for (int i = 0; i <= yTicks; i++) {
            int    y     = bottom - (bottom - top) * i / yTicks;
            double value = maxY * i / yTicks;
            g.setColor(new Color(68, 78, 100));
            g.setStroke(new BasicStroke(2f));
            g.drawLine(left - 6, y, left, y);
            g.drawString(formatMillions(value), 10, y + 5);

            // Grid line
            g.setColor(new Color(210, 220, 238));
            g.setStroke(new BasicStroke(1f));
            g.drawLine(left, y, right, y);
        }

        g.setColor(new Color(68, 78, 100));
        g.setFont(new Font("SansSerif", Font.BOLD, 16));
        g.drawString(xLabel, (left + right) / 2 - 15, bottom + 50);
        g.rotate(-Math.PI / 2);
        g.drawString(yLabel, -(top + bottom) / 2 - 30, 30);
        g.rotate(Math.PI / 2);
    }

    /**
     * Draws a secondary y-axis on the right side of the plot, used for the incidence scale.
     *
     * @param g      graphics context
     * @param right  x-coordinate of the right axis line (pixels)
     * @param top    y-coordinate of the top plot edge (pixels)
     * @param bottom y-coordinate of the bottom plot edge (pixels)
     * @param maxY   maximum value for the right axis
     * @param label  axis label (rendered rotated −90°)
     */
    private static void drawRightAxis(Graphics2D g, int right, int top, int bottom, double maxY, String label) {
        g.setColor(new Color(68, 78, 100));
        g.setStroke(new BasicStroke(2f));
        g.drawLine(right, top, right, bottom);

        g.setFont(new Font("SansSerif", Font.PLAIN, 14));
        int yTicks = 8;
        for (int i = 0; i <= yTicks; i++) {
            int    y     = bottom - (bottom - top) * i / yTicks;
            double value = maxY * i / yTicks;
            g.drawLine(right, y, right + 6, y);
            g.drawString(formatThousands(value), right + 10, y + 5);
        }

        g.setFont(new Font("SansSerif", Font.BOLD, 16));
        g.rotate(-Math.PI / 2);
        g.drawString(label, -(top + bottom) / 2 - 55, WIDTH - 12);
        g.rotate(Math.PI / 2);
    }

    /**
     * Draws a single data series from a list of {@link HantavirusSEIR.SEIRPoint} objects.
     *
     * <p>Also marks the peak value of the series with a filled circle.
     * If the series is labelled {@code "Infectious"}, a text annotation is added next to the peak dot.</p>
     *
     * @param g      graphics context
     * @param data   full simulation dataset
     * @param left   left plot boundary (pixels)
     * @param right  right plot boundary (pixels)
     * @param top    top plot boundary (pixels)
     * @param bottom bottom plot boundary (pixels)
     * @param maxY   y-axis maximum (for scaling)
     * @param getter functional accessor that extracts the value to plot from a {@link HantavirusSEIR.SEIRPoint}
     * @param color  line colour
     * @param stroke line width
     * @param label  series label (used to trigger peak annotation for "Infectious")
     */
    private static void drawSeries(Graphics2D g,
                                   List<HantavirusSEIR.SEIRPoint> data,
                                   int left, int right, int top, int bottom,
                                   double maxY,
                                   PointGetter getter,
                                   Color color, float stroke, String label) {
        g.setColor(color);
        g.setStroke(new BasicStroke(stroke, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));

        int maxDay = data.get(data.size() - 1).day;
        int prevX = -1, prevY = -1;

        for (HantavirusSEIR.SEIRPoint p : data) {
            int x = left + (int) ((right - left) * (p.day / (double) maxDay));
            int y = bottom - (int) ((bottom - top) * (getter.get(p) / maxY));
            if (prevX >= 0) g.drawLine(prevX, prevY, x, y);
            prevX = x;
            prevY = y;
        }

        // Find and annotate peak
        int    peakDay   = 0;
        double peakValue = 0;
        for (HantavirusSEIR.SEIRPoint p : data) {
            double v = getter.get(p);
            if (v > peakValue) { peakValue = v; peakDay = p.day; }
        }

        int px = left + (int) ((right - left) * (peakDay / (double) maxDay));
        int py = bottom - (int) ((bottom - top) * (peakValue / maxY));
        g.fillOval(px - 4, py - 4, 8, 8);

        if ("Infectious".equals(label)) {
            g.setFont(new Font("SansSerif", Font.BOLD, 14));
            g.drawString("Peak I: " + formatThousands(peakValue) + " @ day " + peakDay, px + 8, py - 12);
        }
    }

    /**
     * Draws a data series from a pre-computed list of {@code double} values (one per day).
     *
     * <p>Used for series that are derived from the simulation rather than directly read
     * from a compartment (e.g., daily incidence = ΔS).</p>
     *
     * @param g      graphics context
     * @param values one value per day (index = day number)
     * @param left   left plot boundary (pixels)
     * @param right  right plot boundary (pixels)
     * @param top    top plot boundary (pixels)
     * @param bottom bottom plot boundary (pixels)
     * @param maxY   y-axis maximum (for scaling)
     * @param color  line colour
     * @param stroke line width
     */
    private static void drawSeriesFromValues(Graphics2D g,
                                             List<Double> values,
                                             int left, int right, int top, int bottom,
                                             double maxY,
                                             Color color, float stroke) {
        g.setColor(color);
        g.setStroke(new BasicStroke(stroke, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));

        int maxDay = values.size() - 1;
        int prevX = -1, prevY = -1;

        for (int day = 0; day < values.size(); day++) {
            int x = left + (int) ((right - left) * (day / (double) maxDay));
            int y = bottom - (int) ((bottom - top) * (values.get(day) / maxY));
            if (prevX >= 0) g.drawLine(prevX, prevY, x, y);
            prevX = x;
            prevY = y;
        }
    }

    /**
     * Draws a rounded-rectangle legend box with colour swatches and labels.
     *
     * @param g      graphics context
     * @param labels series names to display
     * @param colors corresponding swatch colours (must be same length as {@code labels})
     * @param x      left edge of the legend box (pixels)
     * @param y      top edge of the first label row (pixels)
     */
    private static void drawLegend(Graphics2D g, String[] labels, Color[] colors, int x, int y) {
        // Background panel
        g.setColor(new Color(255, 255, 255, 220));
        g.fillRoundRect(x - 12, y - 18, 245, labels.length * 28 + 24, 16, 16);
        g.setColor(new Color(190, 200, 220));
        g.setStroke(new BasicStroke(1.3f));
        g.drawRoundRect(x - 12, y - 18, 245, labels.length * 28 + 24, 16, 16);

        g.setFont(new Font("SansSerif", Font.PLAIN, 15));
        for (int i = 0; i < labels.length; i++) {
            int yy = y + i * 28;
            g.setColor(colors[i]);
            g.setStroke(new BasicStroke(4f));
            g.drawLine(x, yy, x + 25, yy);
            g.setColor(new Color(45, 55, 72));
            g.drawString(labels[i], x + 35, yy + 5);
        }
    }

    // =========================================================================
    // Formatting helpers
    // =========================================================================

    /**
     * Formats a value for right-axis tick labels.
     *
     * <p>Uses adaptive precision so small incidence ranges do not collapse into repeated
     * {@code 0} labels (e.g., 0.125, 0.250, 0.375) while still keeping large values compact.</p>
     *
     * @param value raw value
     * @return human-readable label
     */
    private static String formatThousands(double value) {
        if (value >= 1_000) return String.format("%,.0f", value);
        if (value >= 100)   return String.format("%.0f", value);
        if (value >= 10)    return String.format("%.1f", value);
        if (value >= 1)     return String.format("%.2f", value);
        if (value >= 0.1)   return String.format("%.3f", value);
        if (value == 0.0)   return "0";
        return String.format("%.4f", value);
    }

    /**
     * Formats a value for left-axis tick labels.
     *
     * <p>For very large values this uses compact million/thousand labels. For small values
     * it switches to decimal precision so adjacent ticks remain distinct.</p>
     *
     * @param value raw value
     * @return human-readable formatted string
     */
    private static String formatMillions(double value) {
        if (value >= 1_000_000) return String.format("%.1fM", value / 1_000_000.0);
        if (value >= 1_000)     return String.format("%.1fk", value / 1_000.0);
        if (value >= 100)       return String.format("%.0f", value);
        if (value >= 10)        return String.format("%.1f", value);
        if (value >= 1)         return String.format("%.2f", value);
        if (value >= 0.1)       return String.format("%.3f", value);
        if (value == 0.0)       return "0";
        return String.format("%.4f", value);
    }

    // =========================================================================
    // Functional interface
    // =========================================================================

    /**
     * Functional interface for extracting a single {@code double} field from a
     * {@link HantavirusSEIR.SEIRPoint}.
     *
     * <p>Used as a lambda parameter in {@link #drawSeries} to avoid duplicating the
     * rendering loop for each compartment.</p>
     */
    @FunctionalInterface
    private interface PointGetter {
        /**
         * Extracts a value from the given data point.
         *
         * @param p the SEIR data point
         * @return the extracted value (e.g., {@code p.infectious})
         */
        double get(HantavirusSEIR.SEIRPoint p);
    }
}
