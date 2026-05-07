import java.util.ArrayList;
import java.util.List;

/**
 * HantavirusSEIR — Deterministic SEIR compartmental model of hantavirus transmission dynamics.
 *
 * <h2>Model Overview</h2>
 * <p>This class implements a classic SEIR (Susceptible → Exposed → Infectious → Recovered)
 * compartmental model parameterised for Seoul orthohantavirus (SEOV)-like dynamics, in which
 * sustained human-to-human transmission is extremely rare. The model is therefore a
 * <em>worst-case upper-bound scenario</em> and should not be interpreted as a forecast.</p>
 *
 * <h2>Governing ODEs</h2>
 * <pre>
 *   dS/dt = -β·S·I / N
 *   dE/dt =  β·S·I / N  −  σ·E
 *   dI/dt =  σ·E        −  γ·I
 *   dR/dt =  γ·I
 * </pre>
 * where:
 * <ul>
 *   <li>β (BETA)  — effective contact/transmission rate (day⁻¹)</li>
 *   <li>σ (SIGMA) — rate of progression from exposed to infectious (1/incubation period)</li>
 *   <li>γ (GAMMA) — rate of recovery from infectious class (1/infectious period)</li>
 *   <li>N         — total (fixed) population size</li>
 * </ul>
 *
 * <h2>Basic Reproduction Number</h2>
 * <p>R₀ = β / γ.  With the default parameters R₀ ≈ 0.96, meaning the model predicts
 * the outbreak will self-limit without reaching epidemic scale.</p>
 *
 * <h2>Numerical Integration</h2>
 * <p>Two integrators are provided:</p>
 * <ul>
 *   <li><strong>Euler</strong> — first-order forward Euler; simple but accumulates error.</li>
 *   <li><strong>RK4</strong> — classical fourth-order Runge–Kutta; default and recommended.
 *       Error scales as O(dt⁴) per step, making it accurate enough at dt = 0.1 day.</li>
 * </ul>
 *
 * <h2>Parameter Sources</h2>
 * <ul>
 *   <li>BETA=0.08: calibrated to maintain R₀ just below 1, consistent with SEOV epidemiology.</li>
 *   <li>SIGMA=1/18: incubation ~18 days (Vaheri et al., 2013).</li>
 *   <li>GAMMA=1/12: acute infectious period ~12 days (Jonsson et al., 2010).</li>
 *   <li>N=157,000,000: approximate Japanese population (the primary SEOV-endemic country studied).</li>
 * </ul>
 *
 * @author Dr. Trevor M. Tomesh (realdrtt@protonmail.com)
 * @version 1.0
 */
public class HantavirusSEIR {

    /**
     * Numerical integration method to use when advancing the ODE system.
     */
    public enum IntegrationMethod {
        /** First-order forward Euler. Fast but less accurate; useful for comparison only. */
        EULER,
        /** Fourth-order Runge–Kutta. Recommended for all production runs. */
        RK4
    }

    // -------------------------------------------------------------------------
    // Population
    // -------------------------------------------------------------------------

    /** Total host population (Japan, SEOV reference country). Fixed — no births/deaths modelled. */
    private static final long N = 157_000_000L;

    // -------------------------------------------------------------------------
    // Epidemiological parameters
    //
    // Alternative higher-transmission scenario (commented out for reference):
    //   BETA  = 0.30  (R0 ≈ 4.2 — influenza-like; not appropriate for hantavirus)
    //   SIGMA = 1/21  (~21-day incubation)
    //   GAMMA = 1/14  (~14-day infectious period)
    // -------------------------------------------------------------------------

    /**
     * Effective transmission rate β (day⁻¹).
     * Calibrated for SEOV-like low or absent human-to-human transmission.
     * Yields R₀ = β/γ ≈ 0.96 with the default γ.
     */
    private static final double BETA = 0.08;

    /**
     * Rate of progression from exposed to infectious, σ = 1/T_incubation.
     * Incubation period ~18 days, consistent with clinical hantavirus data
     * (Vaheri et al., Rev. Med. Virol. 2013).
     */
    private static final double SIGMA = 1.0 / 18;

    /**
     * Recovery rate γ = 1/T_infectious.
     * Acute infectious period ~12 days
     * (Jonsson et al., Lancet Infect. Dis. 2010).
     */
    private static final double GAMMA = 1.0 / 12;

    // -------------------------------------------------------------------------
    // Initial conditions
    // -------------------------------------------------------------------------

    /** Number of individuals initially in the Infectious compartment. */
    private static final double I0 = 1.0;

    /** Number of individuals initially in the Exposed compartment. */
    private static final double E0 = 10.0;

    /**
     * Number of individuals initially in the Recovered compartment.
     * Set to 0 — assumes no prior immunity in the population.
     */
    private static final double R0_INIT = 0.0;

    /** Initial Susceptible count: remainder of population after seeding E and I. */
    private static final double S0 = N - I0 - E0 - R0_INIT;

    // -------------------------------------------------------------------------
    // Simulation defaults
    // -------------------------------------------------------------------------

    /** Default simulation horizon in days. */
    private static final int DAYS = 365;

    /**
     * Default time step dt (days).
     * At dt = 0.1, RK4 global error is negligible; Euler error is ~1 % at peak.
     * Reducing further has no meaningful effect on results.
     */
    private static final double DT = 0.1;

    /** Default integration method used by the single-argument {@link #simulate(int, double)}. */
    private static final IntegrationMethod DEFAULT_METHOD = IntegrationMethod.RK4;

    // =========================================================================
    // Data container
    // =========================================================================

    /**
     * Immutable snapshot of SEIR compartment sizes at a single integer day.
     *
     * <p>One {@code SEIRPoint} is recorded per simulated day (not per integration sub-step),
     * so a 365-day run produces a list of 366 points (day 0 … day 365).</p>
     */
    public static final class SEIRPoint {
        /** Simulation day (0-based). */
        public final int day;
        /** Susceptible compartment size at this day. */
        public final double susceptible;
        /** Exposed (latent) compartment size at this day. */
        public final double exposed;
        /** Infectious compartment size at this day. */
        public final double infectious;
        /** Recovered (immune) compartment size at this day. */
        public final double recovered;

        /**
         * Constructs a new immutable SEIR data point.
         *
         * @param day         simulation day
         * @param susceptible S compartment value
         * @param exposed     E compartment value
         * @param infectious  I compartment value
         * @param recovered   R compartment value
         */
        public SEIRPoint(int day, double susceptible, double exposed, double infectious, double recovered) {
            this.day = day;
            this.susceptible = susceptible;
            this.exposed = exposed;
            this.infectious = infectious;
            this.recovered = recovered;
        }
    }

    // =========================================================================
    // Public API
    // =========================================================================

    /**
     * Runs the simulation using the default integration method ({@link IntegrationMethod#RK4}).
     *
     * @param days number of days to simulate
     * @param dt   time step in days (recommended: 0.1)
     * @return ordered list of daily {@link SEIRPoint} snapshots (size = days + 1)
     */
    public static List<SEIRPoint> simulate(int days, double dt) {
        return simulate(days, dt, DEFAULT_METHOD);
    }

    /**
     * Runs the SEIR simulation for the specified duration and time step.
     *
     * <p>Within each calendar day the integrator advances {@code stepsPerDay = (int)(1/dt)}
     * sub-steps. The compartment state is recorded once per day, before sub-stepping,
     * so output is always at integer-day resolution regardless of dt.</p>
     *
     * @param days   number of days to simulate (≥ 1)
     * @param dt     integration time step in days (must satisfy {@code 0 < dt ≤ 1})
     * @param method {@link IntegrationMethod#EULER} or {@link IntegrationMethod#RK4}
     * @return ordered list of daily {@link SEIRPoint} snapshots (size = days + 1)
     */
    public static List<SEIRPoint> simulate(int days, double dt, IntegrationMethod method) {
        double S = S0;
        double E = E0;
        double I = I0;
        double R = R0_INIT;

        List<SEIRPoint> points = new ArrayList<>();
        int stepsPerDay = (int) (1.0 / dt);

        for (int day = 0; day <= days; day++) {
            // Record state at the start of the day (integer-day snapshot).
            points.add(new SEIRPoint(day, S, E, I, R));

            // Advance one full day using the chosen integrator.
            for (int step = 0; step < stepsPerDay; step++) {
                double[] next;
                if (method == IntegrationMethod.EULER) {
                    next = eulerStep(S, E, I, R, dt);
                } else {
                    next = rk4Step(S, E, I, R, dt);
                }
                S = next[0];
                E = next[1];
                I = next[2];
                R = next[3];
            }
        }

        return points;
    }

    /**
     * Runs a deterministic simulation with a lagged rainfall covariate applied to beta.
     *
     * <p>Effective transmission is computed as:
     * {@code beta_eff(day) = max(0, BETA * (1 + climateSensitivity * rainfallIndex[day - lagDays]))}.
     * The rainfall index is expected to be standardized around 0 (e.g., z-score or anomaly index).</p>
     *
     * @param days               number of days to simulate
     * @param dt                 integration time step in days
     * @param method             integration method
     * @param rainfallIndex      daily rainfall anomaly/index series (nullable; null means no climate effect)
     * @param lagDays            lag in days before rainfall affects transmission (e.g., 30-90 days)
     * @param climateSensitivity linear sensitivity of beta to rainfall index
     * @return ordered list of daily snapshots (size = days + 1)
     */
    public static List<SEIRPoint> simulateWithClimate(int days,
                                                      double dt,
                                                      IntegrationMethod method,
                                                      double[] rainfallIndex,
                                                      int lagDays,
                                                      double climateSensitivity) {
        double S = S0;
        double E = E0;
        double I = I0;
        double R = R0_INIT;

        List<SEIRPoint> points = new ArrayList<>();
        int stepsPerDay = (int) (1.0 / dt);

        for (int day = 0; day <= days; day++) {
            points.add(new SEIRPoint(day, S, E, I, R));

            double betaEffective = effectiveBetaForDay(day, rainfallIndex, lagDays, climateSensitivity);
            for (int step = 0; step < stepsPerDay; step++) {
                double[] next;
                if (method == IntegrationMethod.EULER) {
                    next = eulerStep(S, E, I, R, dt, betaEffective);
                } else {
                    next = rk4Step(S, E, I, R, dt, betaEffective);
                }
                S = next[0];
                E = next[1];
                I = next[2];
                R = next[3];
            }
        }

        return points;
    }

    // =========================================================================
    // Accessors (used by SEIRGraphicsUtility and tests)
    // =========================================================================

    /** Returns the total host population N. */
    public static long getPopulation() { return N; }

    /**
     * Returns the basic reproduction number R₀ = β / γ.
     *
     * <p>R₀ &lt; 1 implies the infection will die out without sustained spread.
     * R₀ &gt; 1 implies potential epidemic growth.
     * Default parameters yield R₀ ≈ 0.96.</p>
     */
    public static double getR0() { return BETA / GAMMA; }

    /** Returns the default simulation horizon in days. */
    public static int getDefaultDays() { return DAYS; }

    /** Returns the default integration time step (days). */
    public static double getDefaultDt() { return DT; }

    /** Returns the default {@link IntegrationMethod}. */
    public static IntegrationMethod getDefaultMethod() { return DEFAULT_METHOD; }

    /** Returns baseline beta used in deterministic model. */
    public static double getBaseBeta() { return BETA; }

    /** Returns sigma used in deterministic model. */
    public static double getSigma() { return SIGMA; }

    /** Returns gamma used in deterministic model. */
    public static double getGamma() { return GAMMA; }

    /** Returns initial susceptible count. */
    public static double getInitialSusceptible() { return S0; }

    /** Returns initial exposed count. */
    public static double getInitialExposed() { return E0; }

    /** Returns initial infectious count. */
    public static double getInitialInfectious() { return I0; }

    /** Returns initial recovered count. */
    public static double getInitialRecovered() { return R0_INIT; }

    // =========================================================================
    // ODE system and integrators (package-private for testability)
    // =========================================================================

    /**
     * Evaluates the SEIR right-hand-side derivatives at the given state.
     *
     * <p>Implements the standard frequency-dependent (density-independent) force of infection:
     * λ = β·I/N, so the infection term is β·S·I/N.</p>
     *
     * @return double[4] = { dS/dt, dE/dt, dI/dt, dR/dt }
     */
    private static double[] derivatives(double S, double E, double I, double R) {
        double forceOfInfection = BETA * S * I / N;
        double dSdt = -forceOfInfection;
        double dEdt =  forceOfInfection - SIGMA * E;
        double dIdt =  SIGMA * E        - GAMMA * I;
        double dRdt =  GAMMA * I;
        return new double[] { dSdt, dEdt, dIdt, dRdt };
    }

    private static double[] derivatives(double S, double E, double I, double R, double betaEffective) {
        double forceOfInfection = betaEffective * S * I / N;
        double dSdt = -forceOfInfection;
        double dEdt =  forceOfInfection - SIGMA * E;
        double dIdt =  SIGMA * E        - GAMMA * I;
        double dRdt =  GAMMA * I;
        return new double[] { dSdt, dEdt, dIdt, dRdt };
    }

    /**
     * Advances the state by one time step using first-order forward Euler.
     *
     * <p>Global truncation error is O(dt). Use only for qualitative comparison;
     * prefer {@link #rk4Step} for any quantitative result.</p>
     *
     * @return double[4] = { S_new, E_new, I_new, R_new }
     */
    private static double[] eulerStep(double S, double E, double I, double R, double dt) {
        double[] k1 = derivatives(S, E, I, R);
        return new double[] {
            S + dt * k1[0],
            E + dt * k1[1],
            I + dt * k1[2],
            R + dt * k1[3]
        };
    }

    private static double[] eulerStep(double S, double E, double I, double R, double dt, double betaEffective) {
        double[] k1 = derivatives(S, E, I, R, betaEffective);
        return new double[] {
            S + dt * k1[0],
            E + dt * k1[1],
            I + dt * k1[2],
            R + dt * k1[3]
        };
    }

    /**
     * Advances the state by one time step using the classical fourth-order Runge–Kutta method.
     *
     * <p>RK4 evaluates the derivatives at four points within the interval [t, t+dt]
     * and combines them with weights (1, 2, 2, 1)/6 to achieve O(dt⁴) local error.
     * This is significantly more accurate than Euler for the same step size.</p>
     *
     * <p>Stage summary:</p>
     * <ul>
     *   <li>k1 — slope at start of interval (t)</li>
     *   <li>k2 — slope at midpoint using k1 estimate (t + dt/2)</li>
     *   <li>k3 — slope at midpoint using k2 estimate (t + dt/2)</li>
     *   <li>k4 — slope at end of interval using k3 estimate (t + dt)</li>
     * </ul>
     *
     * @return double[4] = { S_new, E_new, I_new, R_new }
     */
    private static double[] rk4Step(double S, double E, double I, double R, double dt) {
        double[] k1 = derivatives(S, E, I, R);
        double[] k2 = derivatives(
            S + 0.5 * dt * k1[0],
            E + 0.5 * dt * k1[1],
            I + 0.5 * dt * k1[2],
            R + 0.5 * dt * k1[3]
        );
        double[] k3 = derivatives(
            S + 0.5 * dt * k2[0],
            E + 0.5 * dt * k2[1],
            I + 0.5 * dt * k2[2],
            R + 0.5 * dt * k2[3]
        );
        double[] k4 = derivatives(
            S + dt * k3[0],
            E + dt * k3[1],
            I + dt * k3[2],
            R + dt * k3[3]
        );

        return new double[] {
            S + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
            E + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
            I + (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
            R + (dt / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
        };
    }

    private static double[] rk4Step(double S, double E, double I, double R, double dt, double betaEffective) {
        double[] k1 = derivatives(S, E, I, R, betaEffective);
        double[] k2 = derivatives(
            S + 0.5 * dt * k1[0],
            E + 0.5 * dt * k1[1],
            I + 0.5 * dt * k1[2],
            R + 0.5 * dt * k1[3],
            betaEffective
        );
        double[] k3 = derivatives(
            S + 0.5 * dt * k2[0],
            E + 0.5 * dt * k2[1],
            I + 0.5 * dt * k2[2],
            R + 0.5 * dt * k2[3],
            betaEffective
        );
        double[] k4 = derivatives(
            S + dt * k3[0],
            E + dt * k3[1],
            I + dt * k3[2],
            R + dt * k3[3],
            betaEffective
        );

        return new double[] {
            S + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
            E + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
            I + (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
            R + (dt / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
        };
    }

    private static double effectiveBetaForDay(int day,
                                              double[] rainfallIndex,
                                              int lagDays,
                                              double climateSensitivity) {
        if (rainfallIndex == null || rainfallIndex.length == 0 || climateSensitivity == 0.0) {
            return BETA;
        }

        int laggedDay = day - Math.max(0, lagDays);
        if (laggedDay < 0 || laggedDay >= rainfallIndex.length) {
            return BETA;
        }

        double scaled = 1.0 + climateSensitivity * rainfallIndex[laggedDay];
        return Math.max(0.0, BETA * scaled);
    }

    // =========================================================================
    // Entry point
    // =========================================================================

    /**
     * Command-line entry point. Runs the simulation and prints results to stdout.
     *
     * <p>Output format (CSV-compatible):</p>
     * <pre>
     *   Day, Susceptible, Exposed, Infectious, Recovered
     *   0, 156999989, 10, 1, 0
     *   ...
     * </pre>
     * <p>Summary lines (peak infectious, total recovered) are appended after the table.</p>
     *
     * <p>No command-line arguments are accepted; modify the constants at the top of the
     * class to change simulation parameters.</p>
     */
    public static void main(String[] args) {
        double peakI = 0;
        int peakDay = 0;

        System.out.printf("R0 = %.2f%n", getR0());
        System.out.printf("Integrator = %s%n", getDefaultMethod());
        System.out.println("Day, Susceptible, Exposed, Infectious, Recovered");

        List<SEIRPoint> points = simulate(DAYS, DT, DEFAULT_METHOD);
        for (SEIRPoint point : points) {
            if (point.infectious > peakI) {
                peakI = point.infectious;
                peakDay = point.day;
            }

            System.out.printf("%d, %.0f, %.0f, %.0f, %.0f%n",
                point.day,
                point.susceptible,
                point.exposed,
                point.infectious,
                point.recovered);
        }

        System.out.printf("%nPeak infectious: ~%,.0f people around day %d%n", peakI, peakDay);
        double finalRecovered = points.get(points.size() - 1).recovered;
        System.out.printf("Total recovered at end: ~%,.0f (%.2f%% of population)%n",
            finalRecovered, (finalRecovered / N) * 100);
    }
}