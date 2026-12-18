================================================================================
README - nlb_model_v5.py (Python script + make_u_tables_v3.py +
make_reactivity_tables_v3.py + make_h2_tables_v3.py)
================================================================================

WHAT THIS CODE DOES
--------------------
This is a point kinetics dynamic reactor model for the simulation of
a NLB design GCNR. It is the continuation of Jan Piaskowy work on the
characterization of said reactor. The feedbacks are computed either from
linear reactivity coefficients or OpenMC sweeps produced during this project
following Jan's method. A thermal network of lumped-parameters nodes is
implemented to simulate the feedbacks.

The model is developed in 3 different levels:
. level 1: Fixed pressures and flows: fuel and neon masses constant, cavity and
  duct at $p_0$, fuel energy $e = c_{v,F}T_F$, linear reactivity feedback.
. level 2: Dynamic flows and pressures: propellant duct with mass storage and a
  choked nozzle, fuel injection and extraction, neon mass and cavity pressure
  from the gas law, transparent-wall load $\Delta p_{wall} = p_{cav}-p_d$.
. level 3: Uranium plasma equation of state (Saha ionisation tables), variable
  fuel cloud volume and radius, expansion work between fuel and neon, tabulated
  (non-linear) reactivity feedback.

The 7 cavities are represented by 2 representative cavities: the central
cavity (1x) and one peripheral cavity (standing for the 6 identical
peripheral ones). Each has its own fuel cloud, neon buffer, 10-cell
propellant duct, choked nozzle and cooled solids (transparent wall, liner,
nozzle wall). The moderator (BeO, graphite), end caps, pressure shell and
tie rods are shared by the whole reactor. The model solves the same
equations, with the same data, as the Modelica package NLBDynamics, so the
two can be checked against each other.

Given the reactor data, a level and a transient scenario, running the
script produces:

  - a printout of where the reactivity feedback comes from (linear
    coefficients, or the source of each table at Level 3)
  - the calibrated steady state of each cavity group: cavity power, fuel
    temperature, propellant outlet temperature, nozzle throat radius,
    fuel-to-neon conductance, neon inlet temperature and mass, plasma
    density scale (Level 3), effective plasma c_v (Level 3)
  - the circulating-fuel delayed fraction beta_circ and the static
    reactivity bias rho0 = beta - beta_circ needed to be critical
  - the simulated transient (a step on one input at t = 1 s) with a console
    summary: power (end/max/min), central fuel and outlet temperatures,
    duct pressure, transparent-wall load and the feedback terms at the end
  - (ISP = True, Level >= 2) total thrust and engine specific impulse over
    the run, and per-cavity thrust/Isp at the end
  - nine plots (see below), saved as PNG files
  - (NEON_PRESSURE = "lag") a sweep of the neon pressure-balancing time
    constant instead: a summary table (completed / fuel hit the wall, peak
    power, peak wall load, peak cloud radius change, peak reactivity) and
    six comparison plots

The run stops early, with a message, if the fuel cloud reaches the
transparent wall (R_F >= R3), and raises an error if the solution stops
being finite.

PLOTS
------
Saved as Figures/<scenario>/L<level>_<quantity>.png, with Figures/ in the
folder you run python from. No windows are opened.

  - fission_power            P/P0
  - fuel_temperature         volume-averaged fuel temperature, both groups
  - outlet_neon_temperature  propellant outlet and neon buffer temperatures
  - pressures                duct pressure p_d and cavity pressure p_cav
  - wall_load                dp_wall = p_cav - p_d
  - reactivity               every non-zero feedback term and the total
  - fuel_radius_nozzle       relative change of fuel mass, cloud radius and
                             nozzle flow
  - shared_solids            temperature change of BeO, graphite, end caps
                             and shell
  - axial_profile            axial propellant temperature profile of the
                             central duct at 5 times

Lag sweep (L<level>_lag_sweep_<quantity>.png): fission_power, reactivity
(with the prompt-critical line), wall_load (symlog scale), cloud_radius
(with the transparent-wall line), fuel_mass_feedback, and peaks (peak power
and peak wall load against tau_bal).

If OM_RESULT points to an OpenModelica result file (.mat), the matching
Modelica curves are drawn as black dashes on the main plots.

WHAT'S IN THE FILE SET, AND HOW IT FITS TOGETHER
---------------------------------------------------
  - nlb_model_v5.py              -> THE SCRIPT YOU RUN. Holds all the
    reactor data (class D), reads the property tables, calibrates the
    steady state, integrates the transient and makes the plots. The "§"
    numbers in its comments refer to the equation list of the model.
  - make_h2_tables_v3.py         -> generates the equilibrium H2/H property
    tables (Cantera, Redlich-Kwong phase, Jan's mechanism of Appendix A)
    on a (pressure, enthalpy) grid: temperature, density, mean molar mass,
    equilibrium cp, density derivatives, frozen cp/cv; plus the inverse
    table h(p, T). Writes NLBDynamics/Resources/h2_props.txt.
  - make_u_tables_v3.py          -> generates the uranium (U-233) plasma
    equation of state: Saha ionisation equilibrium U ... U4+ with
    Debye-Hueckel corrections, on a (uranium partial pressure, T) grid:
    density, internal energy, mean ionisation, and the inverse table
    T(p_U, e). Writes NLBDynamics/Resources/u_props.txt.
  - make_reactivity_tables_v3.py -> builds the Level 3 feedback tables
    rho_X(x) [pcm] (fuel T, propellant T and density, fuel mass, fuel
    radius, BeO T, graphite T) and the generation time Lambda(fuel mass).
    Each table comes from an OpenMC sweep CSV in reactivity_sweeps/ if it
    exists, otherwise from Jan's chapter-5 data. The source of every table
    is written into the file as a comment line, and nlb_model_v5.py prints
    it at start-up. Writes NLBDynamics/Resources/reactivity_tables.txt.

Files needed but NOT part of this set:
  - h2_tables.yaml (next to make_h2_tables_v3.py): Jan's H2 dissociation
    mechanism, phase "h2_dissociation_RK".
  - reactivity_sweeps/*.csv (optional): the OpenMC sweep results, written
    by collect_sweeps.py from the OpenMC sweep feedback_sweep.py. Format:
    header line, then two columns x,keff (x,Lambda for
    Lambda_fuel_mass.csv). The reference point (x = 0, or T_F_REF for
    fuel_T.csv) must be one of the rows.
  - the Modelica package NLBDynamics (only for the cross-check).

Folder layout expected by the scripts (paths are relative to the script
folder, so this layout must be kept):

    <project>/
        python/                      the four scripts, h2_tables.yaml,
            reactivity_sweeps/       optional OpenMC CSVs
        NLBDynamics/
            Resources/               h2_props.txt, u_props.txt,
                                     reactivity_tables_jan.txt,
                                     reactivity_tables_omc.txt

HOW TO RUN, IN ORDER
---------------------
  1. python make_h2_tables_v3.py         (once; needs Cantera, slow)
  2. python make_u_tables_v3.py          (once)
  3. python make_reactivity_tables_v3.py
     - without reactivity_sweeps/ CSVs it writes Jan's tables; with them,
       the OpenMC tables (missing CSVs fall back to Jan's data table by
       table, check the printout).
     - IMPORTANT: the script writes reactivity_tables.txt, but
       nlb_model_v5.py reads reactivity_tables_jan.txt (REACTIVITY_FB =
       "Jan") or reactivity_tables_omc.txt (REACTIVITY_FB = "OMC").
       Rename the output accordingly. The selected file must exist at
       EVERY level, even though Levels 1-2 do not use it (it is read when
       the script starts).
  4. Set the USER SETTINGS at the top of nlb_model_v5.py and run
     python nlb_model_v5.py

WHAT YOU NEED TO PROVIDE / CAN CHANGE
--------------------------------------
USER SETTINGS block at the top of nlb_model_v5.py:

  - LEVEL: 1, 2 or 3 (see above)
  - REACTIVITY_FB: "Jan" or "OMC", which Level 3 feedback table file to use
  - SCENARIO: the transient, a step on one input at t = 1 s:
      steady                    nothing perturbed (drift check), 10 s
      reactivity_step           +100 pcm (Turner Fig. 7), 5 s
      dollar_step               +1 circulating-fuel dollar (beta_circ), 3 s
      propellant_flow_loss      -10 % propellant inlet flow (Turner
                                Fig. 10), 5 s
      propellant_flow_increase  +10 % propellant inlet flow (Turner
                                Fig. 12), 5 s
      fuel_injection_shutoff    fuel valve closed (Turner Fig. 14),
                                Level >= 2 only, 10 s
      inlet_temperature         propellant inlet temperature -100 K, 5 s
      moderator_coolant_loss    moderator coolant flow -> 0 (Turner
                                Fig. 15), 20 s
    New scenarios are added to the SCENARIOS dict with step(...), using
    any of the 7 inputs listed in NOMINAL (external reactivity, propellant
    flow and inlet temperature, neon flow, fuel valve opening, moderator
    and secondary coolant flows).
  - NEON_PRESSURE (Level >= 2): pressure downstream of the neon exit port.
      "follow_duct"  ideal pressure balancing across the transparent wall
      "fixed"        no balancing, stays at p0 - dp_port0
      "lag"          balancing with a first-order lag tau_bal; runs the
                     sweep over TAU_BAL_SWEEP instead of a single run
  - TAU_BAL_SWEEP: balancing time constants for the "lag" sweep [s]
  - PV_WORK: expansion work between fuel cloud and neon (acts at Level 3
    only)
  - ISP, EPS_NOZZLE, back_pressure: thrust/Isp output, nozzle area ratio,
    ambient pressure at the nozzle exit (0 = space)
  - OM_RESULT: optional OpenModelica .mat result to overlay
  - DT: fixed RK4 time step [s] (default 1 ms)
  - SAVE_PNG, FIG_DIR, FIG_SIZE, FIG_DPI: figure output

Reactor data: class D in nlb_model_v5.py (mirror of the Modelica record
NLBDynamics.Data.NLBData): power, pressure, delayed neutron data, fuel
inventory and loop time, power partition, cavity and duct geometry,
radiation factors, fuel and neon properties, propellant flow and inlet
temperature, the 8 cooled solids (SolidData records) and the linear
feedback coefficients of Levels 1-2. Values marked [E] in the comments
are estimates (fuel supply pressure, neon port pressure drop, extraction
exponent, injected fuel enthalpy). If you change the data, the steady
state is re-calibrated automatically (see below), except for T_F_REF in
make_reactivity_tables_v3.py, which is hard-coded.

Property table grids: P_GRID / T_GRID at the top of make_h2_tables_v3.py
and make_u_tables_v3.py.

CAPABILITIES
-------------
  - Three levels of physics in one script, switched by one setting, so
    the effect of each added phenomenon can be isolated.
  - Exact steady-state calibration: the unknown parameters (fuel
    temperature, fuel-to-neon conductance, neon inlet temperature and
    mass, nozzle throat area, plasma density scale, solid-to-coolant
    conductances) are computed so that the nominal state is exactly
    steady at p0 and at the reference cloud radius. The "steady" scenario
    checks that nothing drifts.
  - Point kinetics with circulating fuel: precursors leaving the core are
    re-injected after the loop time tau, minus the decay in the loop; the
    fuel turnover rate follows the actual fuel flows (Level >= 2).
  - Axially resolved propellant duct (10 cells) with grey radiation from
    the fuel cloud, back-radiation, mass storage and one dynamic pressure,
    equilibrium-H2 properties from tables, choked-nozzle outflow.
  - Cavity pressure from the neon gas law with a variable fuel cloud
    volume (Level 3), solved by a safeguarded Newton method that cannot
    land on the unphysical root.
  - Fuel/neon expansion work (p dV) exchanged consistently.
  - Linear (Jan's coefficients) or non-linear tabulated feedback (Jan's
    data or OpenMC sweeps), with the source of every table printed.
  - Transparent-wall pressure load and a pressure-balancing lag study.
  - Thrust and specific impulse of the engine over the transient.
  - Direct comparison with the Modelica implementation (OM_RESULT).

LIMITATIONS - PLEASE READ BEFORE TRUSTING THE RESULTS
--------------------------------------------------------
  - Lumped model: point kinetics, one representative cavity per group
    (the 6 peripheral cavities always behave identically), one fuel node
    and one neon node per cavity, two-node solids, a fixed power split
    between cavities and fixed deposition fractions in the solids. No
    spatial neutronics, no fuel/neon flow pattern, no axial conduction.
  - Reactivity feedback is separable: each effect is a 1-D function of
    one variable and the effects are summed. Cross effects are not
    included. Outside the tabulated range the tables are extrapolated
    linearly from the last two points, without warning. At Levels 1-2 the
    graphite feedback is zero.
  - The fuel loop time tau = 200 s is longer than every scenario (<= 20 s),
    so the precursors re-entering the core during a run are always the
    pre-transient steady values.
  - Radiation: grey, with an effective radiating temperature T_F / f_avg
    (f_avg = 3) and constant emissivity; all radiation leaving the fuel is
    absorbed by the propellant cells. The fuel-to-neon conductance is a
    calibrated constant.
  - Property tables: the H2 tables cover 300-700 atm and 1500-20000 K;
    the uranium tables cover p_U = 20-400 atm (i.e. p_cav = 80-1600 atm at
    x_U = 0.25) and 4000-80000 K. Outside these ranges the 2-D tables
    extrapolate linearly in pressure and are CLAMPED in the second variable
    (enthalpy, temperature or energy), silently. Check that a transient
    stays inside the grids.
  - Uranium plasma EOS: partition-function ratios set to 1, no excitation
    energy, approximate ionisation energies, and Debye-Hueckel near its
    validity limit (coupling parameter Gamma up to ~1). The resulting
    density error is absorbed by the calibrated scale factor alpha. The
    uranium fraction x_U = 0.25 of the cavity pressure is fixed.
  - Hydrogen is assumed in chemical equilibrium in the duct (large
    Damkoehler number). The nozzle uses the frozen cp/cv with the
    equilibrium temperature and molar mass of the last duct cell, taken as
    the stagnation state (duct velocity neglected).
  - Thrust/Isp: ideal 1-D isentropic expansion with constant (frozen)
    gamma to the area ratio EPS_NOZZLE; no recombination, friction, heat
    loss or divergence losses. It is an estimate, not a nozzle model.
  - Fuel injection is a sqrt(pressure drop) valve fed at a fixed supply
    pressure; the supply pressure is critical (the comments note that
    600 atm makes the system unstable). Fuel extraction is proportional to
    the fuel mass (n_ext = 0).
  - Integration is fixed-step explicit RK4 without error control. DT must
    stay well below the fastest time constant (~4 ms, neon pressure);
    in particular every tau_bal in TAU_BAL_SWEEP must be several times DT,
    otherwise the run diverges.
  - T_F_REF in make_reactivity_tables_v3.py (reference temperature of the
    fuel-T table) is hard-coded from the calibrated fuel temperatures. If
    the reactor data change, update it with the values printed by the
    calibration (and T_ANCHOR in collect_sweeps.py with it).
  - This model covers neutronics and thermal-hydraulics only: no
    mechanical, structural or control-system aspects; the wall load is an
    output, not a failure criterion.
  - This model doesn't cover the supply circuit dynamics of the NLB design
    (cooling circuits, fuel feeding, ...), it treats them as fixed BC.

REQUIREMENTS TO RUN
---------------------
  - Python 3.10 or newer (the code uses a match statement).
  - numpy and matplotlib (all scripts).
  - scipy: only to read OpenModelica result files (OM_RESULT).
  - Cantera: only for make_h2_tables_v3.py, together with h2_tables.yaml.
  - The table files in NLBDynamics/Resources (see HOW TO RUN).
  - Run from a terminal: python nlb_model_v5.py. Expect the calibration
    printout, then the scenario name, the summary at the end of the run,
    and one "plot saved:" line per PNG.

IMPROVEMENTS
--------------
  - Steady case. Contrary to the Modelica script (which gives the right
    output), this script is unstable, go figure...
  - Replace the fixed-step RK4 with an adaptive or implicit (stiff)
    integrator, so that small tau_bal values and longer transients
    (beyond the loop time tau) can be run efficiently.
  - Non-separable feedback (e.g. 2-D tables fuel mass x fuel radius) where
    the OpenMC sweeps show significant cross effects.
  - A more complete nozzle model (equilibrium or shifting expansion) for
    the thrust and Isp.
  - Use of two PK systems: one for the central cavity and one for the
    peripheral cavities. Their interractions need to be studied further.

================================================================================