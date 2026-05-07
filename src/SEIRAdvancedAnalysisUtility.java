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
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import javax.imageio.ImageIO;

/**
 * SEIRAdvancedAnalysisUtility
 *
 * Generates a v2 analysis package that adds:
 * 1) stochastic ensemble simulation (fade-out probability + uncertainty bands),
 * 2) optional lagged rainfall covariate for climate-linked transmission,
 * 3) quantile outputs for reproducible follow-up writing.
 */
public class SEIRAdvancedAnalysisUtility {

    private static final int WIDTH = 1400;
    private static final int HEIGHT = 820;

    private static final int DEFAULT_DAYS = 180;
    private static final int DEFAULT_RUNS = 5000;
    private static final int DEFAULT_LAG_DAYS = 56;
    private static final double DEFAULT_CLIMATE_SENSITIVITY = 0.20;
    private static final long DEFAULT_SEED = 20260507L;

    private static final class QuantilePoint {
        int day;
        double p05;
        double p50;
        double p95;
        double mean;
        double deterministicBaseline;
        double deterministicClimate;
    }

    private static final class EnsembleSummary {
        List<QuantilePoint> points;
        double fadeOutProbabilityByDay60;
        double peakP50;
        double peakP95;
        double finalRecoveredP50;
        double finalRecoveredP95;
    }

    public static void main(String[] args) throws IOException {
        String outputDir = "output/analysis";
        int days = DEFAULT_DAYS;
        int runs = DEFAULT_RUNS;
        int lagDays = DEFAULT_LAG_DAYS;
        double climateSensitivity = DEFAULT_CLIMATE_SENSITIVITY;
        long seed = DEFAULT_SEED;
        String rainfallPath = "data/rainfall_index.csv";

        if (args.length >= 1) { outputDir = args[0]; }
        if (args.length >= 2) { days = Integer.parseInt(args[1]); }
        if (args.length >= 3) { runs = Integer.parseInt(args[2]); }
        if (args.length >= 4) { lagDays = Integer.parseInt(args[3]); }
        if (args.length >= 5) { climateSensitivity = Double.parseDouble(args[4]); }
        if (args.length >= 6) { seed = Long.parseLong(args[5]); }
        if (args.length >= 7) { rainfallPath = args[6]; }

        double[] rainfallIndex = loadRainfallIndex(Paths.get(rainfallPath), days + 1);

        Path out = Paths.get(outputDir);
        Files.createDirectories(out);

        EnsembleSummary summary = runEnsemble(days, runs, lagDays, climateSensitivity, seed, rainfallIndex);

        Path quantileCsv = out.resolve("stochastic_infectious_quantiles.csv");
        Path summaryTxt = out.resolve("stochastic_summary.txt");
        Path bandChart = out.resolve("stochastic_infectious_band.png");

        writeQuantileCsv(summary.points, quantileCsv);
        writeSummary(summary, days, runs, lagDays, climateSensitivity, seed, rainfallPath, summaryTxt);
        renderBandChart(summary.points, bandChart);

        System.out.println("Advanced analysis generated:");
        System.out.println("- " + quantileCsv.toAbsolutePath());
        System.out.println("- " + summaryTxt.toAbsolutePath());
        System.out.println("- " + bandChart.toAbsolutePath());
        System.out.printf("- fade-out probability by day 60: %.2f%%%n", summary.fadeOutProbabilityByDay60 * 100.0);
    }

    private static EnsembleSummary runEnsemble(int days,
                                               int runs,
                                               int lagDays,
                                               double climateSensitivity,
                                               long seed,
                                               double[] rainfallIndex) {
        Random random = new Random(seed);

        double[][] infectiousByRunDay = new double[runs][days + 1];
        double[] finalRecovered = new double[runs];
        double[] peakInfectious = new double[runs];
        int fadeOutByDay60 = 0;

        List<HantavirusSEIR.SEIRPoint> deterministicBaseline = HantavirusSEIR.simulate(
            days,
            HantavirusSEIR.getDefaultDt(),
            HantavirusSEIR.getDefaultMethod()
        );
        List<HantavirusSEIR.SEIRPoint> deterministicClimate = HantavirusSEIR.simulateWithClimate(
            days,
            HantavirusSEIR.getDefaultDt(),
            HantavirusSEIR.getDefaultMethod(),
            rainfallIndex,
            lagDays,
            climateSensitivity
        );

        double sigma = HantavirusSEIR.getSigma();
        double gamma = HantavirusSEIR.getGamma();
        double beta0 = HantavirusSEIR.getBaseBeta();
        double n = HantavirusSEIR.getPopulation();

        for (int run = 0; run < runs; run++) {
            double s = HantavirusSEIR.getInitialSusceptible();
            double e = HantavirusSEIR.getInitialExposed();
            double i = HantavirusSEIR.getInitialInfectious();
            double r = HantavirusSEIR.getInitialRecovered();

            double runPeak = i;
            for (int day = 0; day <= days; day++) {
                infectiousByRunDay[run][day] = i;
                if (i > runPeak) {
                    runPeak = i;
                }

                if (day == days) {
                    break;
                }

                double betaEff = effectiveBetaForDay(beta0, day, rainfallIndex, lagDays, climateSensitivity);

                double lambdaExposed = Math.max(0.0, betaEff * s * i / n);
                double lambdaInfectious = Math.max(0.0, sigma * e);
                double lambdaRecovered = Math.max(0.0, gamma * i);

                double newExposed = Math.min(s, samplePoisson(lambdaExposed, random));
                double newInfectious = Math.min(e, samplePoisson(lambdaInfectious, random));
                double newRecovered = Math.min(i, samplePoisson(lambdaRecovered, random));

                s -= newExposed;
                e += newExposed - newInfectious;
                i += newInfectious - newRecovered;
                r += newRecovered;

                if (s < 0) s = 0;
                if (e < 0) e = 0;
                if (i < 0) i = 0;
            }

            peakInfectious[run] = runPeak;
            finalRecovered[run] = r;
            if (infectiousByRunDay[run][Math.min(60, days)] < 0.5) {
                fadeOutByDay60++;
            }
        }

        List<QuantilePoint> points = new ArrayList<>();
        for (int day = 0; day <= days; day++) {
            double[] dayVals = new double[runs];
            double sum = 0.0;
            for (int run = 0; run < runs; run++) {
                dayVals[run] = infectiousByRunDay[run][day];
                sum += dayVals[run];
            }
            Arrays.sort(dayVals);

            QuantilePoint p = new QuantilePoint();
            p.day = day;
            p.p05 = percentileSorted(dayVals, 0.05);
            p.p50 = percentileSorted(dayVals, 0.50);
            p.p95 = percentileSorted(dayVals, 0.95);
            p.mean = sum / runs;
            p.deterministicBaseline = deterministicBaseline.get(day).infectious;
            p.deterministicClimate = deterministicClimate.get(day).infectious;
            points.add(p);
        }

        Arrays.sort(peakInfectious);
        Arrays.sort(finalRecovered);

        EnsembleSummary summary = new EnsembleSummary();
        summary.points = points;
        summary.fadeOutProbabilityByDay60 = fadeOutByDay60 / (double) runs;
        summary.peakP50 = percentileSorted(peakInfectious, 0.50);
        summary.peakP95 = percentileSorted(peakInfectious, 0.95);
        summary.finalRecoveredP50 = percentileSorted(finalRecovered, 0.50);
        summary.finalRecoveredP95 = percentileSorted(finalRecovered, 0.95);
        return summary;
    }

    private static double effectiveBetaForDay(double betaBase,
                                              int day,
                                              double[] rainfallIndex,
                                              int lagDays,
                                              double climateSensitivity) {
        if (rainfallIndex == null || rainfallIndex.length == 0 || climateSensitivity == 0.0) {
            return betaBase;
        }

        int laggedDay = day - Math.max(0, lagDays);
        if (laggedDay < 0 || laggedDay >= rainfallIndex.length) {
            return betaBase;
        }

        return Math.max(0.0, betaBase * (1.0 + climateSensitivity * rainfallIndex[laggedDay]));
    }

    private static double percentileSorted(double[] sorted, double p) {
        if (sorted.length == 0) {
            return 0.0;
        }
        if (p <= 0.0) {
            return sorted[0];
        }
        if (p >= 1.0) {
            return sorted[sorted.length - 1];
        }

        double idx = p * (sorted.length - 1);
        int lo = (int) Math.floor(idx);
        int hi = (int) Math.ceil(idx);
        if (lo == hi) {
            return sorted[lo];
        }
        double w = idx - lo;
        return sorted[lo] * (1.0 - w) + sorted[hi] * w;
    }

    private static long samplePoisson(double lambda, Random random) {
        if (lambda <= 0.0) {
            return 0;
        }
        if (lambda < 30.0) {
            double l = Math.exp(-lambda);
            long k = 0;
            double p = 1.0;
            do {
                k++;
                p *= random.nextDouble();
            } while (p > l);
            return k - 1;
        }

        // Normal approximation for high lambda, clamped at zero.
        double value = lambda + Math.sqrt(lambda) * random.nextGaussian();
        return (long) Math.max(0, Math.round(value));
    }

    private static double[] loadRainfallIndex(Path path, int neededDays) throws IOException {
        if (!Files.exists(path)) {
            return new double[neededDays];
        }

        List<String> lines = Files.readAllLines(path, StandardCharsets.UTF_8);
        double[] values = new double[neededDays];

        int sequentialDay = 0;
        for (String raw : lines) {
            String line = raw.trim();
            if (line.isEmpty() || line.startsWith("#")) {
                continue;
            }

            String[] cols = line.split(",");
            if (cols.length == 1) {
                if (sequentialDay < neededDays) {
                    values[sequentialDay++] = Double.parseDouble(cols[0].trim());
                }
                continue;
            }

            if (cols.length >= 2) {
                String c0 = cols[0].trim();
                String c1 = cols[1].trim();
                if (c0.equalsIgnoreCase("day") || c0.equalsIgnoreCase("index")) {
                    continue;
                }
                int day = Integer.parseInt(c0);
                if (day >= 0 && day < neededDays) {
                    values[day] = Double.parseDouble(c1);
                }
            }
        }

        return values;
    }

    private static void writeQuantileCsv(List<QuantilePoint> points, Path target) throws IOException {
        StringBuilder sb = new StringBuilder();
        sb.append("day,p05_infectious,p50_infectious,p95_infectious,mean_infectious,deterministic_baseline_infectious,deterministic_climate_infectious\n");
        for (QuantilePoint p : points) {
            sb.append(p.day).append(',')
              .append(p.p05).append(',')
              .append(p.p50).append(',')
              .append(p.p95).append(',')
              .append(p.mean).append(',')
              .append(p.deterministicBaseline).append(',')
              .append(p.deterministicClimate).append('\n');
        }
        Files.writeString(target, sb.toString(), StandardCharsets.UTF_8);
    }

    private static void writeSummary(EnsembleSummary summary,
                                     int days,
                                     int runs,
                                     int lagDays,
                                     double climateSensitivity,
                                     long seed,
                                     String rainfallPath,
                                     Path target) throws IOException {
        StringBuilder sb = new StringBuilder();
        sb.append("SEIR V2 STOCHASTIC ANALYSIS SUMMARY\n");
        sb.append("================================\n\n");
        sb.append("days = ").append(days).append('\n');
        sb.append("runs = ").append(runs).append('\n');
        sb.append("seed = ").append(seed).append('\n');
        sb.append("lagDays = ").append(lagDays).append('\n');
        sb.append("climateSensitivity = ").append(climateSensitivity).append('\n');
        sb.append("rainfallPath = ").append(rainfallPath).append('\n');
        sb.append('\n');
        sb.append(String.format("fade_out_probability_by_day60 = %.6f%n", summary.fadeOutProbabilityByDay60));
        sb.append(String.format("peak_infectious_p50 = %.2f%n", summary.peakP50));
        sb.append(String.format("peak_infectious_p95 = %.2f%n", summary.peakP95));
        sb.append(String.format("final_recovered_p50 = %.2f%n", summary.finalRecoveredP50));
        sb.append(String.format("final_recovered_p95 = %.2f%n", summary.finalRecoveredP95));
        Files.writeString(target, sb.toString(), StandardCharsets.UTF_8);
    }

    private static void renderBandChart(List<QuantilePoint> points, Path target) throws IOException {
        BufferedImage img = new BufferedImage(WIDTH, HEIGHT, BufferedImage.TYPE_INT_ARGB);
        Graphics2D g = img.createGraphics();
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);

        int left = 90;
        int right = WIDTH - 60;
        int top = 100;
        int bottom = HEIGHT - 80;

        double maxY = 0.0;
        for (QuantilePoint p : points) {
            maxY = Math.max(maxY, Math.max(p.p95, Math.max(p.deterministicBaseline, p.deterministicClimate)));
        }
        maxY = Math.max(5.0, maxY * 1.15);

        drawBackground(g);
        drawAxes(g, left, right, top, bottom, points.get(points.size() - 1).day, maxY);

        // 95% band polygon
        int n = points.size();
        int[] xs = new int[n * 2];
        int[] ys = new int[n * 2];
        for (int i = 0; i < n; i++) {
            QuantilePoint p = points.get(i);
            xs[i] = scaleX(p.day, left, right, points.get(n - 1).day);
            ys[i] = scaleY(p.p95, top, bottom, maxY);
        }
        for (int i = n - 1; i >= 0; i--) {
            QuantilePoint p = points.get(i);
            xs[n + (n - 1 - i)] = scaleX(p.day, left, right, points.get(n - 1).day);
            ys[n + (n - 1 - i)] = scaleY(p.p05, top, bottom, maxY);
        }
        g.setColor(new Color(125, 149, 255, 70));
        g.fillPolygon(xs, ys, xs.length);

        drawLine(g, points, left, right, top, bottom, maxY, new Color(64, 86, 195), 3f, "p50", 1);
        drawLine(g, points, left, right, top, bottom, maxY, new Color(180, 35, 35), 2.5f, "det baseline", 2);
        drawLine(g, points, left, right, top, bottom, maxY, new Color(35, 140, 90), 2.5f, "det climate", 3);

        g.setColor(new Color(25, 40, 68));
        g.setFont(new Font("Serif", Font.BOLD, 32));
        g.drawString("Stochastic Infectious Trajectory (P05-P95 Band)", 60, 55);
        g.setFont(new Font("SansSerif", Font.PLAIN, 18));
        g.setColor(new Color(75, 85, 105));
        g.drawString("Band: 90% interval; lines: p50 ensemble and deterministic comparators", 60, 80);

        drawLegend(g, right - 270, top + 20);

        g.dispose();
        ImageIO.write(img, "png", target.toFile());
    }

    private static void drawBackground(Graphics2D g) {
        Color top = new Color(241, 247, 255);
        Color bottom = new Color(250, 253, 255);
        for (int y = 0; y < HEIGHT; y++) {
            float t = (float) y / (float) HEIGHT;
            int r = (int) (top.getRed() + (bottom.getRed() - top.getRed()) * t);
            int gg = (int) (top.getGreen() + (bottom.getGreen() - top.getGreen()) * t);
            int b = (int) (top.getBlue() + (bottom.getBlue() - top.getBlue()) * t);
            g.setColor(new Color(r, gg, b));
            g.drawLine(0, y, WIDTH, y);
        }
    }

    private static void drawAxes(Graphics2D g,
                                 int left,
                                 int right,
                                 int top,
                                 int bottom,
                                 int maxDay,
                                 double maxY) {
        g.setColor(new Color(68, 78, 100));
        g.setStroke(new BasicStroke(2f));
        g.drawLine(left, bottom, right, bottom);
        g.drawLine(left, top, left, bottom);

        g.setFont(new Font("SansSerif", Font.PLAIN, 14));
        int xTicks = 10;
        for (int i = 0; i <= xTicks; i++) {
            int x = left + (right - left) * i / xTicks;
            int day = maxDay * i / xTicks;
            g.setColor(new Color(68, 78, 100));
            g.drawLine(x, bottom, x, bottom + 6);
            g.drawString(Integer.toString(day), x - 12, bottom + 24);

            g.setColor(new Color(210, 220, 238));
            g.setStroke(new BasicStroke(1f));
            g.drawLine(x, top, x, bottom);
            g.setStroke(new BasicStroke(2f));
        }

        int yTicks = 8;
        for (int i = 0; i <= yTicks; i++) {
            int y = bottom - (bottom - top) * i / yTicks;
            double value = maxY * i / yTicks;
            g.setColor(new Color(68, 78, 100));
            g.drawLine(left - 6, y, left, y);
            g.drawString(formatAxisValue(value), 10, y + 5);

            g.setColor(new Color(210, 220, 238));
            g.setStroke(new BasicStroke(1f));
            g.drawLine(left, y, right, y);
            g.setStroke(new BasicStroke(2f));
        }

        g.setColor(new Color(68, 78, 100));
        g.setFont(new Font("SansSerif", Font.BOLD, 16));
        g.drawString("Day", (left + right) / 2 - 15, bottom + 50);
        g.rotate(-Math.PI / 2);
        g.drawString("Infectious", -(top + bottom) / 2 - 30, 30);
        g.rotate(Math.PI / 2);
    }

    private static void drawLine(Graphics2D g,
                                 List<QuantilePoint> points,
                                 int left,
                                 int right,
                                 int top,
                                 int bottom,
                                 double maxY,
                                 Color color,
                                 float stroke,
                                 String field,
                                 int dashMode) {
        if (dashMode == 1) {
            g.setStroke(new BasicStroke(stroke, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        } else {
            g.setStroke(new BasicStroke(stroke, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 10.0f, new float[] { 10f, 6f }, 0f));
        }
        g.setColor(color);

        int maxDay = points.get(points.size() - 1).day;
        int prevX = -1;
        int prevY = -1;
        for (QuantilePoint p : points) {
            double value;
            if ("p50".equals(field)) {
                value = p.p50;
            } else if ("det baseline".equals(field)) {
                value = p.deterministicBaseline;
            } else {
                value = p.deterministicClimate;
            }

            int x = scaleX(p.day, left, right, maxDay);
            int y = scaleY(value, top, bottom, maxY);
            if (prevX >= 0) {
                g.drawLine(prevX, prevY, x, y);
            }
            prevX = x;
            prevY = y;
        }
    }

    private static void drawLegend(Graphics2D g, int x, int y) {
        g.setColor(new Color(255, 255, 255, 220));
        g.fillRoundRect(x - 12, y - 18, 275, 130, 16, 16);
        g.setColor(new Color(190, 200, 220));
        g.setStroke(new BasicStroke(1.3f));
        g.drawRoundRect(x - 12, y - 18, 275, 130, 16, 16);

        g.setFont(new Font("SansSerif", Font.PLAIN, 15));

        g.setColor(new Color(125, 149, 255, 70));
        g.fillRect(x, y - 8, 25, 12);
        g.setColor(new Color(45, 55, 72));
        g.drawString("P05-P95 band", x + 35, y + 2);

        int y2 = y + 30;
        g.setStroke(new BasicStroke(3f));
        g.setColor(new Color(64, 86, 195));
        g.drawLine(x, y2, x + 25, y2);
        g.setColor(new Color(45, 55, 72));
        g.drawString("P50 (ensemble)", x + 35, y2 + 5);

        int y3 = y + 60;
        g.setStroke(new BasicStroke(2.5f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 10.0f, new float[] { 10f, 6f }, 0f));
        g.setColor(new Color(180, 35, 35));
        g.drawLine(x, y3, x + 25, y3);
        g.setColor(new Color(45, 55, 72));
        g.drawString("Deterministic baseline", x + 35, y3 + 5);

        int y4 = y + 90;
        g.setColor(new Color(35, 140, 90));
        g.drawLine(x, y4, x + 25, y4);
        g.setColor(new Color(45, 55, 72));
        g.drawString("Deterministic climate", x + 35, y4 + 5);
    }

    private static int scaleX(int day, int left, int right, int maxDay) {
        return left + (int) ((right - left) * (day / (double) maxDay));
    }

    private static int scaleY(double value, int top, int bottom, double maxY) {
        return bottom - (int) ((bottom - top) * (value / maxY));
    }

    private static String formatAxisValue(double value) {
        if (value >= 1_000_000) return String.format("%.1fM", value / 1_000_000.0);
        if (value >= 1_000) return String.format("%.1fk", value / 1_000.0);
        if (value >= 100) return String.format("%.0f", value);
        if (value >= 10) return String.format("%.1f", value);
        if (value >= 1) return String.format("%.2f", value);
        if (value >= 0.1) return String.format("%.3f", value);
        if (value == 0.0) return "0";
        return String.format("%.4f", value);
    }
}
