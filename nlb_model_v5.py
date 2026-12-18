"""
NLB reactor dynamics -- stand-alone Python model, Levels 1 to 3
===============================================================

A lumped dynamic model of the 7-cavity Nuclear Light Bulb (NLB) gas-core
reactor. It solves the same equations, with the same data, as the Modelica
package NLBDynamics, so the two can be checked against each other.

The model is built in three LEVELS. Each level adds physics on top of the
previous one; the switch LEVEL (below) selects which one runs:

  LEVEL 1  Everything at fixed pressure and fixed flows.
           - fuel mass fixed, fuel energy e = cv T
           - duct, cavity and neon at the reference pressure p0
           - linear reactivity feedback
  LEVEL 2  + flows and pressures become dynamic:
           - propellant duct with mass storage, one dynamic pressure p_d,
             outflow through a choked nozzle
           - fuel mass dynamic: injection valve (depends on cavity pressure)
             and extraction
           - neon mass dynamic, cavity pressure from the gas law
           - transparent-wall pressure load dp_wall = p_cav - p_d
  LEVEL 3  + real uranium plasma:
           - equation of state from Saha ionisation tables: e(p_U, T), density
           - fuel cloud volume and radius follow from the density
           - expansion work p_cav dV_F/dt exchanged between fuel and neon
             (switch PV_WORK)
           - non-linear (tabulated) reactivity feedback, Lambda(fuel mass)

WHAT IT DOES
------------
    python nlb_model.py

  1. Reads the property tables (hydrogen, uranium plasma, reactivity).
  2. CALIBRATES the steady reference state (fuel temperature, conductances,
     neon inlet temperature and mass, nozzle throat, ...). Prints the result.
  3. SIMULATES the transient chosen in SCENARIO (a step at t = 1 s).
  4. PLOTS the results (also saved as PNG). If OM_RESULT points to an
     OpenModelica result file, its curves are drawn as black dashes.

Requirements: numpy, scipy (only to read OpenModelica files), matplotlib.
Tables in ../NLBDynamics/Resources, made by:
    make_h2_tables.py          hydrogen (equilibrium H2/H) properties
    make_u_tables.py           uranium plasma equation of state
    make_reactivity_tables.py  feedback tables for Level 3

The "§" numbers in the comments refer to the equation list of the model:
  §1 power split          §2 fuel EOS             §3 cavity pressure
  §4 fuel and neon flows  §5 radiation            §6 fuel balances
  §6b expansion work      §7 neon buffer          §8 propellant duct
  §9 cooled solids        §10 reactivity          §11 point kinetics
  §12 calibration         §13 numerics
"""
from collections import namedtuple
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


# =============================================================================
# Physical constants and file locations
# =============================================================================
SIGMA = 5.670374419e-8   # Stefan-Boltzmann constant [W/(m^2 K^4)]
ATM = 101325.0           # one standard atmosphere [Pa]
G0 = 9.80665             # standard gravity [m/s^2]
HERE = Path(__file__).resolve().parent
RES = HERE.parent / "NLBDynamics" / "Resources"   # folder of the property tables


# =============================================================================
# USER SETTINGS
# =============================================================================
LEVEL = 1            # 1, 2 or 3

REACTIVITY_FB = "Jan"  # "Jan" or "OMC"
#   "Jan" = Jan's tables (semi non-linear, Level 3 only)
#   "OMC" = OpenMC sweeps (fully non-linear, Level 3 only)

SCENARIO = "reactivity_step"  # at t = 1s
#   steady                    nothing perturbed (checks that nothing drifts)
#   reactivity_step           +100 pcm                              (Turner Fig. 7)
#   dollar_step               +1 circulating-fuel dollar (beta_circ)
#   propellant_flow_loss      -10 % propellant inlet flow           (Turner Fig. 10)
#   propellant_flow_increase  +10 % propellant inlet flow           (Turner Fig. 12)
#   fuel_injection_shutoff    fuel valve closed                     (Turner Fig. 14; Level >= 2)
#   inlet_temperature         propellant inlet temperature -100 K
#   moderator_coolant_loss    moderator coolant flow -> 0           (Turner Fig. 15)

NEON_PRESSURE = "follow_duct"  # "follow_duct", "fixed" or "lag"
#   How the pressure downstream of the neon exit port behaves (Level >= 2):
#   "follow_duct"  it tracks the duct pressure (ideal pressure balancing across
#                  the transparent wall, as in the UARL design); dp_wall then
#                  only shows the dynamic lag between cavity and duct
#   "fixed"        it stays at p0 - dp_port0: no balancing, the wall load
#                  dp_wall grows freely (shows why balancing is needed)
#   "lag"          it follows the duct pressure through a first-order lag
#                  (a pressure-balancing system with finite speed):
#                      dp_back/dt = (p_d - dp_port0 - p_back) / tau_bal
#                  tau_bal -> 0 gives "follow_duct", tau_bal -> inf gives "fixed".
#                  In this mode the scenario is run once for every tau_bal in
#                  TAU_BAL_SWEEP, plus the two limits, and a comparison plot is made.

TAU_BAL_SWEEP = [0.005, 0.01, 0.02] #, 0.02, 0.03, 0.05, 0.1, 0.2]   # balancing time constants [s] ("lag" only)

PV_WORK = True
#   Expansion work of the fuel cloud (only active at Level 3, where the cloud
#   volume V_F changes; at Levels 1-2 V_F is fixed and the work is zero)

ISP = True
#   Compute the specific impulse of the propellant (Level >= 2), the thrust
#   and the propellant mass flow, and print them at the end of the run.
EPS_NOZZLE = 20.0     # nozzle area to throat area ratio
back_pressure = 0.0   # ambient pressure at the nozzle exit [Pa] (void: space)

OM_RESULT = None   # optional OpenModelica result, e.g. r"C:\...\NLBDynamics.Examples.ReactivityStep_res.mat"

DT = 1e-3          # fixed RK4 time step [s]; the fastest time constant is ~4 ms (neon pressure)

SAVE_PNG = True    # save every plot as its own PNG in FIG_DIR/<scenario>/L<level>_<quantity>.png
                   #   (plots are only saved, no windows are opened)
FIG_DIR = Path.cwd() / "Figures"   # base folder of the figures: Figures/ in the folder you run python from
FIG_SIZE = (8, 5)  # size of each figure [inch]
FIG_DPI = 300      # resolution of the saved PNGs


# =============================================================================
# INPUT DATA
# =============================================================================
# Every lumped solid is described by the same 8 numbers (same order as the
# Modelica record Data.SolidData). A namedtuple lets us write sd.T0, sd.f_heat
# instead of sd[2], sd[3].
SolidData = namedtuple("SolidData", [
    "m",       # solid mass [kg]
    "cp",      # solid specific heat [J/(kg K)]
    "T0",      # reference (steady-state) solid temperature [K]
    "f_heat",  # heat deposited in the solid, as a fraction of the CAVITY power
               #   (cavity solids) or of the TOTAL power (shared solids) [-]
    "mdot_c",  # nominal coolant mass flow through the solid [kg/s]
    "cp_c",    # coolant (hydrogen) specific heat [J/(kg K)]
    "Tc_in",   # coolant inlet temperature (imposed) [K]
    "m_c",     # coolant mass held up inside the solid [kg]
])


class D:
    """Reference data of the reactor. Mirror of NLBDynamics.Data.NLBData"""

    # ---- Engine -------------------------------------------------------------
    P0 = 4.6e9            # nominal total fission power [W]
    nCav = 7              # number of cavities [-]
    Fcav = 1.286          # central cavity power / mean cavity power [-]
    p0 = 500 * ATM        # reference cavity and duct pressure [Pa]

    # ---- Neutronics ---------------------------------------------------------
    beta = 283e-5                                                 # static delayed neutron fraction [-]
    a_i = np.array([0.086, 0.299, 0.252, 0.278, 0.051, 0.034])    # relative abundance of each group [-] 
                                                                  # source: https://www-nds.iaea.org/beta-delayed-neutron/databases/delayedn_fy_ado.html
    lam_i = np.array([0.0126, 0.0337, 0.139, 0.325, 1.13, 2.50])  # precursor decay constants [1/s]
    Lam = 1010e-6         # neutron generation time [s] (Levels 1-2; Level 3 uses a table)
    M_F0 = 15.0           # reference fuel mass in the core, all 7 cavities [kg]
    mdot_F = 3.5          # reference fuel circulation flow, all 7 cavities [kg/s]
    tau = 200.0           # time the fuel spends in the external loop [s]

    # ---- Power partition (fractions of the fission power) -------------------
    f_duct = 0.8735       # radiated to (absorbed by) the propellant duct [-]
    f_H2dir = 7.5 / 4600  # deposited directly in the propellant (neutrons, gammas) [-]
    f_TW = 0.002          # transparent wall [-]
    f_L = 0.005           # liner [-]
    f_Nz = 0.001          # nozzle [-]

    # ---- Geometry of one cavity ---------------------------------------------
    L = 1.8288                       # active length [m]
    R2 = 0.2075                      # reference edge-of-fuel radius [m]
    R3 = 0.2445                      # transparent wall inner radius = cavity radius [m]
    d_tw = 0.127e-2 + 2 * 0.0127e-2  # transparent wall thickness (tube outer diameter) [m]
    r_in = 0.2777                    # duct outer (liner) radius at the inlet [m]
    r_out = 0.4023                   # duct outer (liner) radius at the outlet [m]

    # ---- Pressure of the nozzle ---------------------------------------------
    p_amb = back_pressure                    # ambient pressure [Pa]

    # ---- Radiation ----------------------------------------------------------
    eps = 0.85    # effective emissivity fuel -> propellant [-]
    f_avg = 3.0   # (volume-averaged fuel T) / (effective radiating T) [-]
    eta = 1.0     # fuel-side radiation factor (Turner's eta) [-]

    # ---- Fuel ---------------------------------------------------------------
    x_U = 0.25               # uranium partial pressure / cavity pressure, volume average [-] [J, Fig. 2.2]
    cv_F = 300.0             # effective plasma heat capacity, Levels 1-2 only [J/(kg K)]
                             #   (Level 3 uses the Saha tables instead)
    h_F_inj = -1.6e6         # specific enthalpy of the injected fuel [J/kg]: liquid U at
                             #   ~1500 K incl. vaporisation, zero = gas at 0 K [E]
    p_F_supply = 1000 * ATM  # fuel injection supply pressure [Pa] [E; J-910900-5]
                             #   (critical: 600 atm makes the system unstable)
    n_ext = 0.0              # extraction flow ~ (V_F/V_F0)^n_ext [-] (Turner: 3) [E]

    # ---- Neon buffer (per cavity) -------------------------------------------
    mdot_Ne = 86.7 / 7                # nominal neon flow [kg/s]
    R_Ne = 8.314462618 / 0.020180     # neon specific gas constant [J/(kg K)]
    cp_Ne = 1030.0                    # neon cp [J/(kg K)]
    cv_Ne = 618.0                     # neon cv [J/(kg K)]
    T_Ne0 = 4722.2                    # reference neon temperature [K]
    dp_port0 = 5 * ATM                # pressure drop across the neon exit port at nominal flow [Pa] [E]
    M_Ne_L1 = 2.5                     # neon hold-up [kg], ideal gas in the buffer volume.
                                      #   Not used by the code: the calibration computes the
                                      #   same value from p0, the buffer volume and T_Ne0.

    # ---- Propellant (per cavity) --------------------------------------------
    mdot_P = 19.3 / 7     # nominal propellant flow [kg/s]
    T_P_in = 2250.0       # duct inlet temperature [K]

    # ---- Cavity solids (one cavity; f_heat = fraction of the CAVITY power) ---
    #               m     cp    T0    f_heat mdot_c    cp_c  Tc_in  m_c
    TW = SolidData(2.8, 1250, 1698.3, 0.002, 19.3 / 7, 14800, 850, 0.05)   # transparent wall (silica)
    liner = SolidData(16, 3100, 1100, 0.005, 19.3 / 7, 14800, 700, 0.1)    # liner tubes (beryllium)
    nozzle = SolidData(20, 500, 750, 0.001, 19.3 / 7, 14500, 400, 0.1)     # nozzle wall

    # ---- Shared solids (whole reactor; f_heat = fraction of the TOTAL power) -
    BeO = SolidData(8800, 2050, 1698.3, 216.9 / 4600, 19.3, 16000, 700, 2)       # BeO moderator
    graphite = SolidData(7000, 2050, 2392.2, 58.7 / 4600, 19.3, 17000, 1700, 2)  # graphite moderator
    endCaps = SolidData(3000, 2050, 2000, 66.8 / 4600, 19.3, 16000, 1500, 1)     # end caps
    shell = SolidData(2000, 1100, 700, 17.6 / 4600, 19.3, 14500, 350, 2)         # pressure shell
    tieRods = SolidData(100, 3100, 700, 0.001, 19.3, 14500, 450, 0.5)            # tie rods
    n_hA = 0.8            # solid-to-coolant hA ~ (coolant flow)^n_hA (Dittus-Boelter), all levels

    # ---- Linear reactivity coefficients (Levels 1-2) --------------------------
    alpha_TF = 0.023      # fuel temperature [pcm/K]
    alpha_TP = -0.24      # propellant temperature [pcm/K]
    alpha_rhoP = -8.5     # propellant density [pcm per % density change]
    alpha_MF = 395.0      # fuel mass at fixed cloud radius [pcm per %]
    alpha_RF = 40.8       # fuel cloud radius at fixed mass [pcm per %]
    a1_BeO = -0.021       # BeO, linear term [pcm/K]
    a2_BeO = 5.1e-4       # BeO, quadratic term [pcm/K^2]


d = D()
N = 10   # number of axial cells in each propellant duct

# Names used to loop over the model parts
GROUPS = ("central", "peripheral")                           # the two cavity groups
NCAV = {"central": 1, "peripheral": d.nCav - 1}               # cavities in each group (1 and 6)
CAV_SOLIDS = ("TW", "liner", "nozzle")                       # solids repeated in every cavity
SHARED = ("BeO", "graphite", "endCaps", "shell", "tieRods")  # solids common to the reactor
MOD_COOLED = ("BeO", "graphite", "endCaps")  # cooled by the "moderator" (primary) H2 flow;
                                             # all other solids use the "secondary" flow


def solid(name):
    """Data record of a solid, from its name ("BeO" -> d.BeO)."""
    return getattr(d, name)


# =============================================================================
# PROPERTY TABLES
# =============================================================================
# All tables are text files in the Modelica "CombiTable" format. Each table is
#   double NAME(n1, n2)
#   followed by n1 rows of n2 numbers.
# 2-D tables (u1 = rows, u2 = columns):
#   first row  : 0, u2_1, u2_2, ...      (the column variable)
#   next rows  : u1_i, v_i1, v_i2, ...   (row variable, then the values)
# 1-D tables: two columns x, y.

def read_tables(path):
    """Read every table of a file -> {name: 2-D array exactly as in the file}."""
    tabs, lines, i = {}, Path(path).read_text().splitlines(), 0
    while i < len(lines):
        if lines[i].startswith("double"):
            name = lines[i].split()[1].split("(")[0]
            n1, n2 = (int(v) for v in lines[i].split("(")[1].rstrip(")").split(","))
            block = np.array([lines[i + 1 + k].split() for k in range(n1)], float)
            tabs[name] = block
            i += 1 + n1
        else:
            i += 1
    return tabs


class T2:
    """2-D table v(u1, u2), as Modelica CombiTable2Ds with linear interpolation.

    Linear in u1 between the two neighbouring rows, and linear EXTRAPOLATION in
    u1 outside the grid. In u2: linear interpolation, clamped at the ends
    (np.interp). Works with an array u2 (e.g. all duct cells at once).
    """
    def __init__(self, block):
        self.u1, self.u2, self.v = block[1:, 0], block[0, 1:], block[1:, 1:]

    def __call__(self, a, b):
        # row interval [i, i+1] containing a (the first/last interval outside the grid)
        i = int(np.clip(np.searchsorted(self.u1, a) - 1, 0, len(self.u1) - 2))
        w = (a - self.u1[i]) / (self.u1[i + 1] - self.u1[i])   # weight of row i+1 (<0 or >1 outside)
        return (1 - w) * np.interp(b, self.u2, self.v[i]) + w * np.interp(b, self.u2, self.v[i + 1])


class T1:
    """1-D table y(x), linear interpolation and linear extrapolation from the last
    two points at each end (Modelica CombiTable1Ds, Extrapolation.LastTwoPoints)."""
    def __init__(self, block):
        self.x, self.y = block[:, 0], block[:, 1]

    def __call__(self, x):
        x = np.asarray(x, float)
        y = np.interp(x, self.x, self.y)
        lo, hi = x < self.x[0], x > self.x[-1]
        y = np.where(lo, self.y[0] + (x - self.x[0]) * (self.y[1] - self.y[0]) / (self.x[1] - self.x[0]), y)
        y = np.where(hi, self.y[-1] + (x - self.x[-1]) * (self.y[-1] - self.y[-2]) / (self.x[-1] - self.x[-2]), y)
        return y


# Hydrogen (make_h2_tables.py). All of the form H2[name](p, h), except h_pT(p, T):
#   T_ph     temperature [K]               rho_ph   density [kg/m^3]
#   M_ph     mean molar mass [kg/mol]      gamf_ph  frozen cp/cv [-] (nozzle)
#   drdp_ph  (d rho/d p) at constant h     drdh_ph  (d rho/d h) at constant p
#   h_pT     enthalpy from (p, T) [J/kg]   (+ YH2_ph, cpeq_ph: not used here)
_h2 = read_tables(RES / "h2_props.txt")
H2 = {k: T2(v) for k, v in _h2.items()}

# Uranium plasma (make_u_tables.py), inputs: uranium partial pressure p_U [Pa] and T or e:
#   rhoU_pT  density [kg/m^3]   eU_pT  specific internal energy [J/kg]
#   TU_pe    temperature from (p_U, e) [K]   (+ ZU_pT mean ionisation: not used here)
_u = read_tables(RES / "u_props.txt")
U = {k: T2(v) for k, v in _u.items()}

# Reactivity (make_reactivity_tables.py), Level 3: rho_X(x) [pcm] and LambdaMF(r_MF) [s]

def path_to_reactivity_tables():
    """Return the path to the reactivity tables that match REACTIVITY_FB."""
    match REACTIVITY_FB:
        case "Jan": return RES / "reactivity_tables_jan.txt"
        case "OMC": return RES / "reactivity_tables_omc.txt"
    if REACTIVITY_FB not in ("Jan", "OMC"):
        raise ValueError(f"REACTIVITY_FB = {REACTIVITY_FB} is not valid; must be 'Jan' or 'OMC'")

_r = read_tables(path_to_reactivity_tables())
RT = {k: T1(v) for k, v in _r.items()}

def read_table_sources(path):
    """The '# written ...' and '# source <table>: ...' comment lines that
    make_reactivity_tables_v3.py puts into the file (absent in older files)."""
    lines = Path(path).read_text().splitlines()
    written = next((l[2:] for l in lines if l.startswith("# written")), None)
    sources = {l.split(":", 1)[0][len("# source "):]: l.split(":", 1)[1].strip()
               for l in lines if l.startswith("# source ")}
    return written, sources

RT_WRITTEN, RT_SOURCES = read_table_sources(path_to_reactivity_tables())

def print_feedback_sources():
    """Say where the reactivity feedback of this run comes from."""
    if LEVEL < 3:
        print(f"Reactivity feedback (Level {LEVEL}): Jan's LINEAR coefficients in the model data "
              f"(alpha_TF = {d.alpha_TF} pcm/K, ...); reactivity_tables.txt is NOT used below Level 3")
        return
    print(f"Reactivity feedback (Level 3): tables from {path_to_reactivity_tables().name}")
    if not RT_SOURCES:
        print("  (no source lines in the file: it was written by an older make_reactivity_tables;"
              " rerun make_reactivity_tables_v3.py)")
        return
    if RT_WRITTEN:
        print(f"  {RT_WRITTEN}")
    for name in RT:
        print(f"  {name:8s} <- {RT_SOURCES.get(name, 'unknown')}")


# =============================================================================
# DERIVED QUANTITIES: level switches, power split, geometry
# =============================================================================
FLOWS = LEVEL >= 2    # dynamic flows, masses and pressures
PLASMA = LEVEL >= 3   # Saha plasma EOS, tabulated feedback

# ---- Neutronics and fuel circulation ------------------------------------------
beta_i = d.a_i * d.beta          # delayed fraction of each precursor group [-]
lam_F0 = d.mdot_F / d.M_F0       # reference fuel turnover rate in the core [1/s]
M_Fc0 = d.M_F0 / d.nCav          # reference fuel mass in ONE cavity [kg]
mdot_Fc0 = d.mdot_F / d.nCav     # reference fuel flow through ONE cavity [kg/s]

# ---- §1 Power split between cavities ----------------------------------------
# One cavity of group g produces share[g] * P:
#   central   : Fcav / 7    (Fcav times the mean cavity power)
#   peripheral: the rest, shared equally by the 6 peripheral cavities
share = {"central": d.Fcav / d.nCav}
share["peripheral"] = (1 - share["central"]) / (d.nCav - 1)

# Fraction of a cavity's power that does NOT heat the fuel: deposited directly
# in the propellant, the cavity solids and the shared solids.
# (The shared solids get f_s * P in total = f_s * P_cav summed over the cavities,
#  so subtracting f_shared in every cavity conserves energy.)
f_shared = sum(solid(s).f_heat for s in SHARED)
f_out = d.f_H2dir + d.f_TW + d.f_L + d.f_Nz + f_shared

# ---- Duct geometry -------------------------------------------------------------
# Annulus between the transparent wall (cylinder of radius r_tw) and the liner
# (radius growing linearly from r_in to r_out), cut into N cells of length dz.
# Cell volume = truncated cone minus the wall cylinder.
dz = d.L / N                                               # cell length [m]
r_tw = d.R3 + d.d_tw                                       # transparent wall outer radius [m]
r_e = d.r_in + (d.r_out - d.r_in) * np.arange(N + 1) / N   # liner radius at the N+1 cell edges [m]
V = (np.pi * dz / 3 * (r_e[:-1] ** 2 + r_e[:-1] * r_e[1:] + r_e[1:] ** 2)   # truncated cone
     - np.pi * r_tw ** 2 * dz)                                              # minus wall cylinder
z_mid = (np.arange(N) + 0.5) * dz                          # cell centres (plots) [m]

# ---- Cavity geometry -------------------------------------------------------------
V_F0 = np.pi * d.R2 ** 2 * d.L    # reference fuel cloud volume (cylinder of radius R2) [m^3]
V_cav = np.pi * d.R3 ** 2 * d.L   # cavity volume inside the transparent wall [m^3]
                                  # (fuel + neon buffer share it)


# ---- Radiation from the fuel to the duct cells -----------------------------------
def q_rad(T_F, R_F, T_cells):
    """Net grey radiation from the fuel to each duct cell [W].
    T_F / f_avg is the effective radiating temperature of the fuel; R_F is the
    current fuel cloud radius (the radiating surface grows with the cloud).
    T_cells may be an array: one value per cell.
    """
    return SIGMA * d.eps * 2 * np.pi * R_F * dz * (d.eta * (T_F / d.f_avg) ** 4 - T_cells ** 4)


# ---- Choked nozzle ---------------------------------------------------------------
def choke(p, h):
    """Choked (sonic) mass flux through the throat per unit area [kg/(s m^2)].
    Evaluated with the state of the LAST duct cell (p, h) taken as the
    stagnation state; gamma is the frozen cp/cv and R_s = R / M(p, h).
    """
    T, M, g = H2["T_ph"](p, h), H2["M_ph"](p, h), H2["gamf_ph"](p, h)
    R_s = 8.314462618 / M
    return p * np.sqrt(g / (R_s * T)) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))


# ---- ISP and thrust --------------------------------------------------------------
def isp_thrust(p, h, A_star, p_amb=d.p_amb):
    """Compute the ISP [s] and thrust [N] of the nozzle, given the stagnation
    state (p, h, T) at the last duct cell and the throat area A_star [m^2].
    The exit state is computed by isentropic expansion to the ambient pressure.
    """
    T, M, g = H2["T_ph"](p, h), H2["M_ph"](p, h), H2["gamf_ph"](p, h)
    R_s = 8.314462618 / M
    p0 = p               # stagnation pressure at the throat
    T0 = T               # stagnation temperature at the throat
    A_exit = EPS_NOZZLE * A_star   # exit area [m^2]
    lo, hi = 1.0, 20.0   # search interval for the exit Mach number
    M_exit = 0.5 * (lo + hi)
    for _ in range(50):
        M_exit = 0.5 * (lo + hi)
        f = (1 / M_exit) * ((2 / (g + 1)) * (1 + 0.5 * (g - 1) * M_exit ** 2)) ** ((g + 1) / (2 * (g - 1)))
        lo, hi = (lo, M_exit) if f > EPS_NOZZLE else (M_exit, hi)
        if abs(f - EPS_NOZZLE) < 1e-6:
                    break
    p_exit = p0 * (1 + 0.5 * (g - 1) * M_exit ** 2) ** (-g / (g - 1))    # isentropic expansion to the exit
    T_exit = T0 * (1 + 0.5 * (g - 1) * M_exit ** 2) ** -1                # exit temperature
    v_exit = M_exit * np.sqrt(g * R_s * T_exit)                          # exit velocity
    mdot = choke(p, h) * A_star                                          # mass flow through the throat
    F = mdot * v_exit + (p_exit - p_amb) * A_exit
    isp = F / (mdot * G0)
    return isp, F


# =============================================================================
# FUEL EQUATION OF STATE  (§2)
# =============================================================================
# The fuel of one cavity is described by its mass M_F and internal energy U_F.
#   Levels 1-2: e = cv_F T, fixed cloud volume V_F0.
#   Level 3   : uranium plasma tables at the uranium partial pressure
#               p_U = x_U * p_cav. The table density is multiplied by a constant
#               alpha, calibrated so that the reference cloud fills V_F0.

def fuel_state(M_F, U_F, p_cav, alpha):
    """State of one cavity's fuel. Returns (T_F, V_F, R_F, h_F):
    temperature [K], cloud volume [m^3], cloud radius [m], specific enthalpy [J/kg]."""
    e = U_F / M_F                              # specific internal energy [J/kg]
    if PLASMA:
        p_U = d.x_U * p_cav                    # uranium partial pressure [Pa]
        T_F = T_of_e(e, p_cav)                 # T from the inverse table T(p_U, e)
        rho = alpha * U["rhoU_pT"](p_U, T_F)   # Saha density, scaled [kg/m^3]
        V_F = M_F / rho                        # the cloud expands or shrinks with rho
        h = e + p_U / rho                      # h = e + p v
    else:
        T_F = e / d.cv_F
        V_F = V_F0
        h = e
    # cloud = cylinder of length L
    return T_F, V_F, np.sqrt(V_F / (np.pi * d.L)), h


def e_of_T(T, p_cav):
    """Fuel specific internal energy from temperature [J/kg]."""
    return U["eU_pT"](d.x_U * p_cav, T) if PLASMA else d.cv_F * T


def T_of_e(e, p_cav):
    """Fuel temperature from specific internal energy [K]."""
    return U["TU_pe"](d.x_U * p_cav, e) if PLASMA else e / d.cv_F


# =============================================================================
# STEADY-STATE CALIBRATION  (§12)
# =============================================================================
# Unknown parameters are chosen so that the nominal state is EXACTLY steady,
# at the reference pressure p0 and the reference cloud radius R2.

def steady_duct(P_cav, T_F, h_in):
    """Steady enthalpy profile of the duct for a given fuel temperature T_F.

    Marching from the inlet, each cell must satisfy
        mdot_P (h_{k-1} - h_k) + q_rad(T_F, T(h_k)) + f_H2dir P_cav / N = 0
    h_k also appears in the back-radiation, so each cell is solved by bisection
    between h_{k-1} and the top of the table (residual decreases with h_k).
    Returns the N cell enthalpies [J/kg].
    """
    h, hs = h_in, np.zeros(N)
    for k in range(N):
        lo, hi = h, H2["T_ph"].u2[-1]            # search interval for h_k
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            res = d.mdot_P * (h - mid) + q_rad(T_F, d.R2, H2["T_ph"](d.p0, mid)) + d.f_H2dir * P_cav / N
            lo, hi = (mid, hi) if res > 0 else (lo, mid)   # res > 0: h_k must be higher
        h = hs[k] = 0.5 * (lo + hi)
    return hs


def calibrate_group(g):
    """Steady state of one cavity of group g.

    1. Fuel: bisection on the fuel specific energy e_F (not on T_F, so that the
       round trip through the T(p_U, e) table used by the dynamics is exact),
       until the duct absorbs f_duct * P_cav by radiation.
    2. Level 3: alpha such that the reference cloud volume is V_F0,
       and h_F = e_F + p_U V_F0 / M_Fc0.
    3. Neon: the fuel heat not radiated and not carried away by the fuel flow
       goes to the neon:
           Q_Ne    = (1 - f_out - f_duct) P_cav - mdot_Fc0 (h_F - h_F_inj)
           hA_Ne   = Q_Ne / (T_F - T_Ne0)
           T_Ne_in = T_Ne0 - Q_Ne / (mdot_Ne cp_Ne)
           M_Ne    = p0 (V_cav - V_F0) / (R_Ne T_Ne0)        (ideal gas)
    4. Nozzle: throat area A* that passes the nominal flow mdot_P at the
       steady outlet state.
    """
    P_cav = share[g] * d.P0                  # nominal power of one cavity [W]
    h_in = H2["h_pT"](d.p0, d.T_P_in)        # inlet enthalpy [J/kg]

    # 1. bisection on e_F between the energies at 10 000 K and 60 000 K
    lo, hi = e_of_T(10000.0, d.p0), e_of_T(60000.0, d.p0)
    for _ in range(80):
        e_F = 0.5 * (lo + hi)
        T_F = T_of_e(e_F, d.p0)
        hs = steady_duct(P_cav, T_F, h_in)
        Q = q_rad(T_F, d.R2, H2["T_ph"](d.p0, hs)).sum()     # radiation absorbed by the duct
        lo, hi = (e_F, hi) if Q < d.f_duct * P_cav else (lo, e_F)

    # 2. EOS scale and fuel enthalpy
    alpha = M_Fc0 / (V_F0 * U["rhoU_pT"](d.x_U * d.p0, T_F)) if PLASMA else 1.0
    h_F = e_F + (d.x_U * d.p0 * V_F0 / M_Fc0 if PLASMA else 0.0)

    # 3. neon closes the fuel energy balance
    Q_Ne = (1 - f_out) * P_cav - d.f_duct * P_cav - mdot_Fc0 * (h_F - d.h_F_inj)
    T_out = H2["T_ph"](d.p0, hs[-1])
    return dict(P_cav=P_cav,
                T_F=T_F,                                     # steady fuel temperature [K]
                U_F=M_Fc0 * e_F,                             # steady fuel internal energy [J]
                hs=hs,                                       # steady cell enthalpies [J/kg]
                alpha=alpha,                                 # plasma density scale [-]
                T_ref=H2["T_ph"](d.p0, hs),                  # reference cell T (feedback) [K]
                rho_ref=H2["rho_ph"](d.p0, hs),              # reference cell rho (feedback) [kg/m^3]
                hA_Ne=Q_Ne / (T_F - d.T_Ne0),                # fuel-to-neon conductance [W/K]
                T_Ne_in=d.T_Ne0 - Q_Ne / (d.mdot_Ne * d.cp_Ne),  # neon inlet temperature [K]
                Q_Ne=Q_Ne,                                   # steady fuel-to-neon heat [W]
                A_star=d.mdot_P / choke(d.p0, hs[-1]),       # 4. nozzle throat area [m^2]
                T_out=T_out,                                 # duct outlet temperature [K]
                M_Ne=d.p0 * (V_cav - V_F0) / (d.R_Ne * d.T_Ne0))  # neon mass [kg]


def calibrate_solid(sd, Q):
    """Steady state of a cooled solid receiving the heat Q [W]:
        coolant node: Q = mdot_c cp_c (Tc - Tc_in)  ->  Tc = Tc_in + Q / (mdot_c cp_c)
        solid node  : Q = hA (T0 - Tc)              ->  hA = Q / (T0 - Tc)
    """
    Tc = sd.Tc_in + Q / (sd.mdot_c * sd.cp_c)
    hA = Q / (sd.T0 - Tc)
    assert hA > 0, f"negative hA (T0 = {sd.T0} K)"
    return dict(hA=hA, Tc=Tc)


# ---- Run the calibration ------------------------------------------------------
CAL = {g: calibrate_group(g) for g in GROUPS}
# Solids: CALS[(group, name)] for cavity solids, CALS[name] for shared ones
CALS = {(g, n): calibrate_solid(solid(n), solid(n).f_heat * CAL[g]["P_cav"])
        for g in GROUPS for n in CAV_SOLIDS}
CALS.update({s: calibrate_solid(solid(s), solid(s).f_heat * d.P0) for s in SHARED})

# Reference generation time (Level 3: value of the Lambda table at r_MF = 0)
Lam0 = float(RT["LambdaMF"](0.0)) if PLASMA else d.Lam

# §11 Kinetic bias: precursors decaying outside the core are lost, so the
# delayed fraction acting in the core is beta_circ < beta. To be critical, the
# static core carries rho0 = beta - beta_circ. beta_circ is also the
# "circulating-fuel dollar" of dollar_step.
beta_circ = np.sum(beta_i * d.lam_i / (d.lam_i + lam_F0 * (1 - np.exp(-d.lam_i * d.tau))))
rho0 = d.beta - beta_circ

# Cavity-weighted mean over the 7 cavities: (1 * central + 6 * peripheral) / 7
wavg = lambda v: (v["central"] + (d.nCav - 1) * v["peripheral"]) / d.nCav
T_F_ref = wavg({g: CAL[g]["T_F"] for g in GROUPS})   # reference fuel T for the feedback


def print_calibration():
    """Print the calibrated steady state."""
    print_feedback_sources()
    print(f"Level {LEVEL} steady-state calibration")
    print(f"  beta_circ = {beta_circ*1e5:.1f} pcm, rho0 = {rho0*1e5:.1f} pcm")
    for g in GROUPS:
        c = CAL[g]
        r_star = np.sqrt(c["A_star"] / np.pi) * 100     # throat radius [cm]
        print(f"  {g:10s} P_cav {c['P_cav']/1e6:6.1f} MW | T_F {c['T_F']:6.0f} K | T_out {c['T_out']:5.0f} K | "
              f"r* {r_star:.3f} cm | hA_Ne {c['hA_Ne']:5.0f} W/K | T_Ne_in {c['T_Ne_in']:4.0f} K | "
              f"M_Ne {c['M_Ne']:.2f} kg" + (f" | EOS scale alpha {c['alpha']:.3f}" if PLASMA else ""))
    if PLASMA:
        T = CAL["peripheral"]["T_F"]
        cv = (e_of_T(T + 500, d.p0) - e_of_T(T - 500, d.p0)) / 1000   # de/dT around T_F
        print(f"  plasma: e = {CAL['peripheral']['U_F']/M_Fc0/1e6:.2f} MJ/kg, effective c_v = {cv:.0f} J/(kg K)")


# =============================================================================
# STATE VECTOR
# =============================================================================
# All quantities with a time derivative are stored in one flat array x:
#
#   x[0]           P                 fission power [W]
#   x[1:7]         C_1 ... C_6       precursors, power-equivalent units [W]
#   per group (central first, then peripheral), starting at IDX[g]:
#     +0           M_F               fuel mass [kg]              (constant at Level 1)
#     +1           U_F               fuel internal energy [J]
#     +2           M_Ne              neon mass [kg]              (constant at Level 1)
#     +3           T_Ne              neon temperature [K]
#     +4           p_d               duct pressure [Pa]          (constant at Level 1)
#     +5 ... +4+N  h_1 ... h_N       duct cell enthalpies [J/kg]
#     then for TW, liner, nozzle:    (T_solid, T_coolant) [K]
#   from IDX["shared"], for BeO, graphite, endCaps, shell, tieRods:
#                  (T_solid, T_coolant) [K]
#
#   from IDX["p_back"] (NEON_PRESSURE = "lag" only): p_back central, peripheral [Pa]
#
# Total: 7 + 2 * (5 + 10 + 6) + 10 = 59 states (61 with "lag").
NG = 5 + N + 2 * len(CAV_SOLIDS)                    # states per cavity group
IDX = {g: 7 + k * NG for k, g in enumerate(GROUPS)}
IDX["shared"] = 7 + 2 * NG
NX = IDX["shared"] + 2 * len(SHARED)
# NEON_PRESSURE = "lag" only: one extra state per group, the neon back-pressure p_back [Pa]
if NEON_PRESSURE == "lag":
    IDX["p_back"] = NX
    NX += len(GROUPS)
TAU_BAL = TAU_BAL_SWEEP[0]   # balancing time constant in use [s] (set by the sweep)


def x_steady():
    """State vector of the calibrated steady state (the initial condition)."""
    x = np.zeros(NX)
    x[0] = d.P0
    # steady precursors: dC/dt = 0 with C(t - tau) = C
    x[1:7] = beta_i * d.P0 / (Lam0 * (d.lam_i + lam_F0 * (1 - np.exp(-d.lam_i * d.tau))))
    for g in GROUPS:
        i, c = IDX[g], CAL[g]
        x[i:i + 5] = M_Fc0, c["U_F"], c["M_Ne"], d.T_Ne0, d.p0
        x[i + 5:i + 5 + N] = c["hs"]
        for k, n in enumerate(CAV_SOLIDS):
            j = i + 5 + N + 2 * k
            x[j], x[j + 1] = solid(n).T0, CALS[g, n]["Tc"]
    for k, s in enumerate(SHARED):
        j = IDX["shared"] + 2 * k
        x[j], x[j + 1] = solid(s).T0, CALS[s]["Tc"]
    if "p_back" in IDX:
        x[IDX["p_back"]:IDX["p_back"] + len(GROUPS)] = d.p0 - d.dp_port0
    return x


# =============================================================================
# DYNAMIC EQUATIONS
# =============================================================================

def solid_rhs(sd, cal, Q_in, T, Tc, flow_frac):
    """§9 Two-node cooled solid. Returns (dT/dt, dTc/dt).

        Q_c = hA * flow_frac^n_hA * (T - Tc)        conductance follows the flow
        solid  : m   cp   dT/dt  = Q_in - Q_c
        coolant: m_c cp_c dTc/dt = Q_c - flow_frac mdot_c cp_c (Tc - Tc_in)

    Q_in      : nuclear heat deposited in the solid [W]
    flow_frac : coolant flow / nominal (scenario input)
    """
    Qc = cal["hA"] * max(flow_frac, 0.0) ** d.n_hA * (T - Tc)
    dT = (Q_in - Qc) / (sd.m * sd.cp)
    dTc = (Qc - flow_frac * sd.mdot_c * sd.cp_c * (Tc - sd.Tc_in)) / (sd.m_c * sd.cp_c)
    return dT, dTc


def cavity_pressure(M_F, U_F, M_Ne, T_Ne, alpha, p_guess):
    """§3 Cavity pressure [Pa] (Level >= 2; p0 at Level 1).

    The neon fills what the fuel cloud leaves free in the cavity, as an ideal gas:
        p_cav (V_cav - V_F(p_cav)) = M_Ne R_Ne T_Ne
    V_F depends on p_cav at Level 3 (the cloud shrinks when p rises), so this is
    solved iteratively. f(p) increases with p, so Newton's method is used inside
    a bisection bracket [lo, hi]: if a Newton step leaves the bracket, a
    bisection step is taken instead. This never lands on the unphysical root
    V_F > V_cav. p_guess (the last solution) makes it converge in a few steps.
    """
    if not FLOWS:
        return d.p0
    f = lambda p: p * (V_cav - fuel_state(M_F, U_F, p, alpha)[1]) - M_Ne * d.R_Ne * T_Ne
    lo, hi = 0.05 * d.p0, 20 * d.p0
    p = min(max(p_guess, lo), hi)
    for _ in range(40):
        fp = f(p)
        if fp > 0:                 # root below p
            hi = p
        else:                      # root above p
            lo = p
        dp = 1e-5 * p
        der = (f(p + dp) - fp) / dp                       # numerical derivative
        p_new = p - fp / der if der > 0 else 0.5 * (lo + hi)
        if not (lo < p_new < hi):
            p_new = 0.5 * (lo + hi)
        if abs(p_new - p) < 1e-9 * p:
            return p_new
        p = p_new
    return p


# Last cavity pressure of each group, used as the starting guess next time
_pcav_guess = {g: d.p0 for g in GROUPS}


def expansion_work(M_F, U_F, M_Ne, T_Ne, p, alpha, dM_F, A_U, dM_Ne, A_T):
    """§6b Work rate W = p_cav dV_F/dt done by the fuel cloud on the neon [W].

    When the cloud grows by dV_F, it pushes the neon back against the cavity
    pressure: the fuel loses the energy p_cav dV_F and the neon gains it
    (the neon volume V_cav - V_F shrinks by the same amount). So
        dU_F/dt              = A_U - W     A_U: all other fuel energy terms (§6)
        M_Ne cv_Ne dT_Ne/dt  = A_T + W     A_T: all other neon energy terms (§7)

    Inputs: current fuel and neon state, cavity pressure p, EOS scale alpha,
    the mass rates dM_F, dM_Ne [kg/s] and the energy terms A_U, A_T [W].
    """
    V = fuel_state(M_F, U_F, p, alpha)[1]
    eM, eU, ep = 1e-6 * M_F, 1e-6 * abs(U_F), 1e-6 * p           # finite-difference steps
    V_M = (fuel_state(M_F + eM, U_F, p, alpha)[1] - V) / eM      # dV_F/dM_F  [m^3/kg]
    V_U = (fuel_state(M_F, U_F + eU, p, alpha)[1] - V) / eU      # dV_F/dU_F  [m^3/J]
    V_p = (fuel_state(M_F, U_F, p + ep, alpha)[1] - V) / ep      # dV_F/dp    [m^3/Pa] (< 0)
    D = V_cav - V - p * V_p                                      # d/dp of p (V_cav - V_F) > 0
    a0 = dM_Ne * d.R_Ne * T_Ne + d.R_Ne * A_T / d.cv_Ne + p * (V_M * dM_F + V_U * A_U)
    a1 = d.R_Ne / d.cv_Ne - p * V_U
    W = p * (V_M * dM_F + V_U * A_U + V_p * a0 / D) / (1 + p * V_U - p * V_p * a1 / D)
    return W


def rhs(x, lamC_delayed, u):
    """Time derivatives of the whole model.

    x            : state vector (section 6)
    lamC_delayed : lambda_F * C as it was tau seconds ago (6 values): the
                   precursor flow that left the core and now re-enters
    u            : dict of the boundary inputs at this time (section 9)
    Returns (dx/dt, out), `out` holding extra outputs for plots and the delay.
    """
    P, C = x[0], x[1:7]
    dx = np.zeros_like(x)
    out = {"g": {}}
    mout_tot, MF_tot = 0.0, 0.0     # whole-core fuel outflow and fuel mass (for lambda_F)

    # ------------------------------------------------------------------------
    # One representative cavity per group
    # ------------------------------------------------------------------------
    for g in GROUPS:
        i, c = IDX[g], CAL[g]
        o = {}
        M_F, U_F, M_Ne, T_Ne, p_d = x[i:i + 5]
        h = x[i + 5:i + 5 + N]
        P_cav = share[g] * P                                     # §1 power of this cavity [W]

        # ---- §3 cavity pressure, §2 fuel state -------------------------------
        p_cav = cavity_pressure(M_F, U_F, M_Ne, T_Ne, c["alpha"], _pcav_guess[g])
        _pcav_guess[g] = p_cav
        T_F, V_F, R_F, h_F = fuel_state(M_F, U_F, p_cav, c["alpha"])

        # ---- §4 fuel and neon flows ------------------------------------------
        if FLOWS:
            # fuel injection through a valve: flow ~ sqrt(pressure drop), equal to
            # the nominal flow when p_cav = p0 and the valve is fully open
            m_in = mdot_Fc0 * u["fuelValve_frac"] * np.sqrt(max(d.p_F_supply - p_cav, 0.0) / (d.p_F_supply - d.p0))
            # fuel extraction: proportional to the fuel mass (and cloud volume if n_ext > 0)
            m_out = lam_F0 * M_F * (V_F / V_F0) ** d.n_ext
            # neon leaves through the exit port: flow ~ sqrt(p_cav - back-pressure),
            # nominal flow at the nominal port pressure drop dp_port0
            if NEON_PRESSURE == "lag":
                jb = IDX["p_back"] + GROUPS.index(g)
                p_back = x[jb]
                dx[jb] = (p_d - d.dp_port0 - p_back) / TAU_BAL   # first-order balancing
            else:
                p_back = (p_d if NEON_PRESSURE == "follow_duct" else d.p0) - d.dp_port0
            mNe_out = d.mdot_Ne * np.sqrt(max(p_cav - p_back, 0.0) / d.dp_port0)
        else:
            # Level 1: outflows equal inflows, masses stay constant
            m_in = m_out = lam_F0 * M_F
            mNe_out = u["mdotNe_frac"] * d.mdot_Ne
        mNe_in = u["mdotNe_frac"] * d.mdot_Ne                   # neon inflow (imposed)

        # ---- §8 propellant duct ----------------------------------------------
        T = H2["T_ph"](p_d, h)                                   # cell temperatures [K]
        rho = H2["rho_ph"](p_d, h)                               # cell densities [kg/m^3]
        m = rho * V                                              # cell hydrogen masses [kg]
        Qr = q_rad(T_F, R_F, T)                                  # §5 radiation to each cell [W]
        Qk = Qr + d.f_H2dir * P_cav / N                          # total heat into each cell [W]
        h_up = np.concatenate([[H2["h_pT"](p_d, u["T_P_in"])], h[:-1]])   # inflow enthalpy of each cell
        mdot_in = u["mdotP_frac"] * d.mdot_P                     # duct inlet flow (imposed)
        if FLOWS:
            # One pressure p_d for the whole duct, cells with mass storage:
            #   energy: m_k dh_k/dt = mdot_{k-1} (h_{k-1} - h_k) + Q_k + V_k dp/dt
            #   mass  : mdot_k = mdot_{k-1} - V_k drho_k/dt,
            #           drho/dt = (drho/dp)_h dp/dt + (drho/dh)_p dh/dt
            drdp, drdh = H2["drdp_ph"](p_d, h), H2["drdh_ph"](p_d, h)
            mf_a, mf_b = mdot_in, 0.0                  # inflow of cell 1 (does not depend on dp/dt)
            a, b = np.zeros(N), np.zeros(N)
            for k in range(N):
                a[k] = (mf_a * (h_up[k] - h[k]) + Qk[k]) / m[k]
                b[k] = (mf_b * (h_up[k] - h[k]) + V[k]) / m[k]
                # outflow of cell k = inflow of cell k+1
                mf_a, mf_b = mf_a - V[k] * drdh[k] * a[k], mf_b - V[k] * (drdp[k] + drdh[k] * b[k])
            m_noz = c["A_star"] * choke(p_d, h[-1])    # choked nozzle flow [kg/s]
            dpdt = (m_noz - mf_a) / mf_b
            dhdt = a + b * dpdt
        else:
            # Level 1: constant pressure, same flow through every cell
            #   m_k dh_k/dt = mdot_in (h_{k-1} - h_k) + Q_k
            m_noz, dpdt = mdot_in, 0.0
            dhdt = (mdot_in * (h_up - h) + Qk) / m

        # ---- §6 fuel and §7 neon balances --------------------------------------------
        Q_Ne = c["hA_Ne"] * (T_F - T_Ne)                         # convection fuel -> neon [W]
        # mass rates
        dM_F = m_in - m_out if FLOWS else 0.0                    # dM_F/dt  [kg/s]
        dM_Ne = mNe_in - mNe_out if FLOWS else 0.0               # dM_Ne/dt [kg/s]
        # fuel energy terms except the expansion work:
        A_U = (1 - f_out) * P_cav - Qr.sum() - Q_Ne - m_out * h_F + m_in * d.h_F_inj
        # neon energy terms except the expansion work:
        A_T = (mNe_in * (d.cp_Ne * c["T_Ne_in"] - d.cv_Ne * T_Ne) - mNe_out * (d.cp_Ne - d.cv_Ne) * T_Ne + Q_Ne)
        # §6b expansion work fuel -> neon (only where V_F can change: Level 3)
        W = (expansion_work(M_F, U_F, M_Ne, T_Ne, p_cav, c["alpha"], dM_F, A_U, dM_Ne, A_T)
             if (PV_WORK and FLOWS and PLASMA) else 0.0)
        dx[i] = dM_F
        dx[i + 1] = A_U - W                        # dU_F/dt: the fuel does work on the neon
        dx[i + 2] = dM_Ne
        dx[i + 3] = (A_T + W) / (M_Ne * d.cv_Ne)   # dT_Ne/dt: the neon receives it

        # ---- §8 duct pressure and enthalpies ---------------------------------------
        dx[i + 4] = dpdt
        dx[i + 5:i + 5 + N] = dhdt

        # ---- §9 cavity solids (fraction of the CAVITY power, secondary coolant) ----
        for k, n in enumerate(CAV_SOLIDS):
            j = i + 5 + N + 2 * k
            sd = solid(n)
            dx[j], dx[j + 1] = solid_rhs(sd, CALS[g, n], sd.f_heat * P_cav, x[j], x[j + 1], u["coolSec_frac"])

        # ---- outputs of this cavity --------------------------------------------------
        o.update(W_pdV=W,                                        # expansion work fuel -> neon [W]
                 T_F=T_F, T_Ne=T_Ne, T_out=T[-1], T_cells=T, p_d=p_d, p_cav=p_cav,
                 dp_wall=p_cav - p_d,                            # transparent-wall load [Pa]
                 M_F=M_F, R_F=R_F, m_in=m_in, m_out=m_out, m_noz=m_noz, mdot_in=mdot_in,
                 dT_P=np.mean(T - c["T_ref"]),                   # mean cell temperature change [K]
                 r_rhoP=np.mean(rho / c["rho_ref"] - 1),         # mean relative density change [-]
                 h_out=h[-1])                                    # duct outlet enthalpy [J/kg]
        out["g"][g] = o
        mout_tot += NCAV[g] * m_out
        MF_tot += NCAV[g] * M_F

    # ------------------------------------------------------------------------
    # §9 Shared solids (fraction of the TOTAL power)
    # ------------------------------------------------------------------------
    T_s = {}
    for k, s in enumerate(SHARED):
        j = IDX["shared"] + 2 * k
        sd = solid(s)
        frac = u["coolMod_frac"] if s in MOD_COOLED else u["coolSec_frac"]
        dx[j], dx[j + 1] = solid_rhs(sd, CALS[s], sd.f_heat * P, x[j], x[j + 1], frac)
        T_s[s] = x[j]
    out["T_s"] = T_s

    # ------------------------------------------------------------------------
    # §10 Reactivity feedback [pcm]
    # ------------------------------------------------------------------------
    G = out["g"]
    w = lambda key: wavg({g: G[g][key] for g in GROUPS})   # cavity-weighted mean of an output
    r_MF = MF_tot / d.M_F0 - 1                  # relative change of the total fuel mass [-]
    r_RF = w("R_F") / d.R2 - 1                  # relative change of the mean cloud radius [-]
    dTB = T_s["BeO"] - d.BeO.T0                 # BeO temperature change [K]
    dTG = T_s["graphite"] - d.graphite.T0       # graphite temperature change [K]
    if LEVEL >= 3:
        # Tabulated (non-linear) feedback; the fuel-T table is absolute, so its
        # reference value is subtracted
        fb = {"fuel T": float(RT["rhoTF"](w("T_F")) - RT["rhoTF"](T_F_ref)),
              "propellant T": float(RT["rhoTP"](w("dT_P"))),
              "propellant density": float(RT["rhoRhoP"](w("r_rhoP"))),
              "fuel mass": float(RT["rhoMF"](r_MF)),
              "fuel radius": float(RT["rhoRF"](r_RF)),
              "BeO T": float(RT["rhoBeO"](dTB)),
              "graphite T": float(RT["rhoGr"](dTG))}
        Lam = float(RT["LambdaMF"](r_MF))       # generation time depends on the fuel mass
    else:
        # Linear coefficients (x100: relative change -> %)
        fb = {"fuel T": d.alpha_TF * (w("T_F") - T_F_ref),
              "propellant T": d.alpha_TP * w("dT_P"),
              "propellant density": d.alpha_rhoP * 100 * w("r_rhoP"),
              "fuel mass": d.alpha_MF * 100 * r_MF,
              "fuel radius": d.alpha_RF * 100 * r_RF,
              "BeO T": d.a1_BeO * dTB + d.a2_BeO * dTB ** 2,
              "graphite T": 0.0}
        Lam = d.Lam
    out.update(fb=fb, rho_ext=u["rho_ext"] * 1e5, Lam=Lam, r_MF=r_MF)

    # ------------------------------------------------------------------------
    # §11 Point kinetics with circulating fuel
    # ------------------------------------------------------------------------
    # lam_F = fuel outflow / fuel mass (whole core) now varies in time, so the
    # delayed term is the precursor FLOW lam_F C that left tau seconds ago,
    # minus what decayed in the loop.
    rho = sum(fb.values()) * 1e-5 + u["rho_ext"]     # pcm -> absolute
    lam_F = mout_tot / MF_tot
    out["lamC"] = lam_F * C                          # stored in the delay history
    dx[0] = (rho + rho0 - d.beta) / Lam * P + d.lam_i @ C
    dx[1:7] = beta_i / Lam * P - (d.lam_i + lam_F) * C + np.exp(-d.lam_i * d.tau) * lamC_delayed
    return dx, out


# =============================================================================
# TIME INTEGRATION  (§13)
# =============================================================================

def simulate(t_end, inputs, dt=DT, n_out=600):
    """Integrate from the steady state to t_end with fixed-step RK4.

    Delay: tau is a whole number of steps nd, so every past value of lam_F*C is
    kept in `hist`:
        hist[-nd - 1] = lam_F C (t - tau)        start of the step
        hist[-nd]     = lam_F C (t + dt - tau)   end of the step
    The RK4 mid-step stages use their average. Before t = 0 the plant was
    steady, so the history is filled with the steady value.
    At Level >= 2, lam_F depends on the state, so after each step rhs is
    evaluated once more at the new state to get the new lam_F*C.

    The run stops early if the fuel cloud reaches the transparent wall
    (R_F >= R3) or if the solution stops being finite.
    inputs(t) returns the dict of boundary inputs at time t.
    Returns (times, states, outputs), about n_out samples.
    """
    x = x_steady()
    nd = int(round(d.tau / dt))                     # delay in steps
    hist = [lam_F0 * x[1:7]] * (nd + 1)             # steady history before t = 0
    n_steps = int(round(t_end / dt))
    every = max(1, n_steps // n_out)                # store one step out of `every`
    t_rec, x_rec, o_rec = [], [], []
    for n in range(n_steps + 1):
        t = n * dt
        h0, h1 = hist[-nd - 1], hist[-nd]           # delayed lam_F C at t and t + dt

        # stage 1 (its outputs are also the recorded ones)
        k1, out = rhs(x, h0, inputs(t))
        hit_wall = [g for g in GROUPS if out["g"][g]["R_F"] >= d.R3]
        if n % every == 0 or hit_wall:
            t_rec.append(t); x_rec.append(x.copy()); o_rec.append(out)
        if hit_wall:
            print(f"  STOP at t = {t:.3f} s: the fuel cloud reaches the transparent wall ({', '.join(hit_wall)})")
            break
        if n == n_steps:
            break

        # stages 2, 3 (mid-step) and 4 (end of step)
        k2, _ = rhs(x + 0.5 * dt * k1, 0.5 * (h0 + h1), inputs(t + dt / 2))
        k3, _ = rhs(x + 0.5 * dt * k2, 0.5 * (h0 + h1), inputs(t + dt / 2))
        k4, _ = rhs(x + dt * k3, h1, inputs(t + dt))
        
        x = x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)       # RK4 step update

        # remember lam_F C at the new time for the delay
        hist.append(rhs(x, h1, inputs(t + dt))[1]["lamC"] if FLOWS else lam_F0 * x[1:7])
        if not np.all(np.isfinite(x)):
            raise RuntimeError(f"simulation diverged at t = {t:.3f} s")
    return np.array(t_rec), np.array(x_rec), o_rec

def thrust_series(O):
    """Thrust and specific impulse at every recorded time of a run.

    Per cavity group (values for ONE cavity of the group):
        F[g] [N], isp[g] [s], mdot[g] [kg/s]
    Whole engine (1 central + 6 peripheral cavities):
        F_tot [N], mdot_tot [kg/s], isp_tot = F_tot / (mdot_tot * G0) [s]
    (the engine Isp is mass-flow weighted, not the mean of the two Isps)
    """
    F, isp, mdot = {}, {}, {}
    for g in GROUPS:
        res = np.array([isp_thrust(o["g"][g]["p_d"], o["g"][g]["h_out"], CAL[g]["A_star"]) for o in O])
        isp[g], F[g] = res[:, 0], res[:, 1]
        mdot[g] = F[g] / (isp[g] * G0)       # nozzle flow used inside isp_thrust [kg/s]
    F_tot = sum(NCAV[g] * F[g] for g in GROUPS)
    mdot_tot = sum(NCAV[g] * mdot[g] for g in GROUPS)
    return dict(F=F, isp=isp, mdot=mdot, F_tot=F_tot, mdot_tot=mdot_tot,
                isp_tot=F_tot / (mdot_tot * G0))


# =============================================================================
# SCENARIOS (boundary inputs as functions of time)
# =============================================================================
# The model has seven inputs, all given here at their nominal values:
#   rho_ext         external reactivity [absolute; 1e-3 = 100 pcm]
#   mdotP_frac      propellant inlet flow / nominal
#   T_P_in          propellant inlet temperature [K]
#   mdotNe_frac     neon inlet flow / nominal
#   fuelValve_frac  fuel injection valve opening [0-1] (Level >= 2)
#   coolMod_frac    moderator coolant flow / nominal (BeO, graphite, end caps)
#   coolSec_frac    secondary coolant flow / nominal (wall, liner, nozzle, shell, tie rods)
NOMINAL = dict(rho_ext=0.0, mdotP_frac=1.0, T_P_in=d.T_P_in, mdotNe_frac=1.0,
               fuelValve_frac=1.0, coolMod_frac=1.0, coolSec_frac=1.0)


def step(t0=1.0, **changes):
    """Inputs nominal before t0, nominal with `changes` applied after t0.
    Example: step(rho_ext=1e-3). Returns a function of time."""
    after = dict(NOMINAL, **changes)
    return lambda t: after if t >= t0 else NOMINAL


SCENARIOS = {   # name: (stop time [s], inputs, matching Modelica example)
    "steady": (10.0, step(), "BaseCase"),
    "reactivity_step": (5.0, step(rho_ext=1e-3), "ReactivityStep"),
    "dollar_step": (5.0, step(rho_ext=beta_circ), "DollarStep"),
    "propellant_flow_loss": (5.0, step(mdotP_frac=0.9), "PropellantFlowLoss"),
    "propellant_flow_increase": (5.0, step(mdotP_frac=1.1), "PropellantFlowIncrease"),
    "fuel_injection_shutoff": (10.0, step(fuelValve_frac=0.0), "FuelInjectionShutoff"),
    "inlet_temperature": (5.0, step(T_P_in=d.T_P_in - 100), "PropellantInletTemperature"),
    "moderator_coolant_loss": (20.0, step(coolMod_frac=0.0), "ModeratorCoolantLoss"),
}


# =============================================================================
# READING AN OPENMODELICA RESULT FILE (optional comparison)
# =============================================================================

def read_om_mat(path):
    """Read an OpenModelica result file (MATLAB v4 format) -> {name: (t, y)}.

    `name` holds the variable names; `dataInfo` tells for each variable the
    matrix (1 = data_1, constants; 2 = data_2, time-varying), the column, and a
    sign (negative column: the variable is minus that column, for aliases).
    With the "binTrans" layout the matrices are stored transposed.
    """
    from scipy.io import loadmat
    m = loadmat(path)
    trans = "binTrans" in "".join(np.asarray(m["Aclass"]).astype(str).ravel()).replace(" ", "")
    tr = (lambda a: a.T) if trans else (lambda a: a)
    names = ["".join(r).rstrip("\x00 ") for r in tr(m["name"]).astype(str)]
    info, d1, d2 = tr(m["dataInfo"]), tr(m["data_1"]), tr(m["data_2"])
    t = d2[:, 0]                                       # first column of data_2 is time
    res = {}
    for name, row in zip(names, info):
        mat, col = int(row[0]), int(row[1])
        src = d2 if mat in (0, 2) else d1
        y = np.sign(col) * src[:, abs(col) - 1]
        # constants are expanded to a flat line over the time grid
        res[name] = (t, y if mat in (0, 2) else np.full_like(t, y[0]))
    return res


OM_NAMES = {   # name used in the plots -> Modelica variable name
    "P": "reactor.kin.P",
    "T_F_central": "reactor.central.fuel.T_F", "T_F_peripheral": "reactor.peripheral.fuel.T_F",
    "T_out_central": "reactor.central.T_out", "T_out_peripheral": "reactor.peripheral.T_out",
    "p_d_central": "reactor.central.p_d", "p_cav_central": "reactor.central.p_cav",
    "dp_wall_central": "reactor.central.dp_wall",
    "T_BeO": "reactor.beo.T",
}


# =============================================================================
# PLOTS
# =============================================================================

def save_fig(fig, name, stem):
    """Save one figure as <cwd>/Figures/<scenario>/L<level>_<stem>.png and close it."""
    fig.tight_layout()
    if SAVE_PNG:
        folder = FIG_DIR / name
        folder.mkdir(parents=True, exist_ok=True)
        png = folder / f"L{LEVEL}_{stem}.png"
        fig.savefig(png, dpi=FIG_DPI)
        print(f"plot saved: {png}")
    plt.close(fig)


def new_axes(name, title, om=None):
    """One figure with one axes, titled with level, scenario and panel name."""
    fig, a = plt.subplots(figsize=FIG_SIZE)
    a.set_title(f"NLB Level {LEVEL} - {name}\n{title}" + ("   (black dashes: OpenModelica)" if om else ""))
    a.grid(alpha=0.3)
    return fig, a


def plot(name, t, X, O, om=None):
    """Nine separate figures: power, fuel T, outlet and neon T, pressures, wall
    load, reactivity breakdown, fuel inventory / radius / nozzle flow, shared
    solids, axial propellant profile. OpenModelica curves (if any) as black dashes.
    Saved in <cwd>/Figures/<scenario>/ (see FIG_DIR); no windows are opened."""
    G = lambda g, k: np.array([o["g"][g][k] for o in O])   # time series of a cavity output
    col = {"central": "C3", "peripheral": "C0"}

    def om_line(a, key, scale=1.0, offset=0.0):
        """Overlay the OpenModelica curve of `key`, if available."""
        if om and OM_NAMES.get(key) in om:
            tt, yy = om[OM_NAMES[key]]
            a.plot(tt, np.asarray(yy) * scale + offset, "k--", lw=1)

    def finish(fig, a, stem, xlabel="time [s]"):
        a.set_xlabel(xlabel)
        a.legend(fontsize=8)
        save_fig(fig, name, stem)

    # (a) fission power
    fig, a = new_axes(name, "Fission power", om)
    a.plot(t, X[:, 0] / d.P0, "C2", label="power")
    om_line(a, "P", 1 / d.P0)
    a.set_ylabel("P / P0")
    finish(fig, a, "fission_power")

    # (b) fuel temperatures
    fig, a = new_axes(name, "Fuel plasma (volume-averaged)", om)
    for g in GROUPS:
        a.plot(t, G(g, "T_F"), col[g], label=f"fuel, {g}")
        om_line(a, f"T_F_{g}")
    a.set_ylabel("T [K]")
    finish(fig, a, "fuel_temperature")

    # (c) duct outlet and neon temperatures
    fig, a = new_axes(name, "Propellant outlet and neon buffer", om)
    for g in GROUPS:
        a.plot(t, G(g, "T_out"), col[g], label=f"duct outlet, {g}")
        om_line(a, f"T_out_{g}")
        a.plot(t, G(g, "T_Ne"), col[g], ls=":", label=f"neon buffer, {g}")
    a.set_ylabel("T [K]")
    finish(fig, a, "outlet_neon_temperature")

    # (d) duct and cavity pressures
    fig, a = new_axes(name, "Pressures", om)
    for g in GROUPS:
        a.plot(t, G(g, "p_d") / ATM, col[g], label=f"duct p_d, {g}")
        a.plot(t, G(g, "p_cav") / ATM, col[g], ls="--", label=f"cavity p_cav, {g}")
    om_line(a, "p_d_central", 1 / ATM)
    a.set_ylabel("atm")
    finish(fig, a, "pressures")

    # (e) transparent-wall load
    fig, a = new_axes(name, "Transparent-wall load  dp_wall = p_cav - p_d", om)
    for g in GROUPS:
        a.plot(t, G(g, "dp_wall") / ATM, col[g], label=g)
    om_line(a, "dp_wall_central", 1 / ATM)
    a.axhline(0, color="grey", lw=0.5)
    a.set_ylabel("atm")
    finish(fig, a, "wall_load")

    # (f) reactivity: every non-zero feedback term and the total
    fig, a = new_axes(name, "Reactivity")
    for key in O[0]["fb"]:
        y = np.array([o["fb"][key] for o in O])
        if np.max(abs(y)) > 1e-3:
            a.plot(t, y, label=key)
    a.plot(t, [sum(o["fb"].values()) + o["rho_ext"] for o in O], "k", lw=2, label="total incl. external")
    a.axhline(0, color="grey", lw=0.5)
    a.set_ylabel("pcm")
    finish(fig, a, "reactivity")

    # (g) fuel mass, cloud radius, nozzle flow (relative changes)
    fig, a = new_axes(name, "Fuel inventory, cloud radius, nozzle flow (relative)")
    for g in GROUPS:
        a.plot(t, G(g, "M_F") / M_Fc0 - 1, col[g], label=f"fuel mass, {g}")
        a.plot(t, G(g, "R_F") / d.R2 - 1, col[g], ls="--", label=f"cloud radius, {g}")
        a.plot(t, G(g, "m_noz") / d.mdot_P - 1, col[g], ls=":", label=f"nozzle flow, {g}")
    a.set_ylabel("change [-]")
    finish(fig, a, "fuel_radius_nozzle")

    # (h) shared solids
    fig, a = new_axes(name, "Shared solids: change from reference", om)
    for s in ("BeO", "graphite", "endCaps", "shell"):
        a.plot(t, [o["T_s"][s] - solid(s).T0 for o in O], label=s)
    if om and OM_NAMES["T_BeO"] in om:
        om_line(a, "T_BeO", 1.0, -d.BeO.T0)
    a.set_ylabel("Delta T [K]")
    finish(fig, a, "shared_solids")

    # (i) axial temperature profile of the central duct at 5 times
    fig, a = new_axes(name, "Axial propellant profile, central cavity")
    picks = np.unique(np.linspace(0, len(t) - 1, 5).astype(int))
    for k, idx in enumerate(picks):
        Tc = O[idx]["g"]["central"]["T_cells"]
        a.plot(np.concatenate([[0], z_mid]), np.concatenate([[d.T_P_in], Tc]),
               color=plt.cm.viridis(k / max(1, len(picks) - 1)), marker="o", ms=3, label=f"t = {t[idx]:.2f} s")
    a.set_ylabel("T [K]")
    finish(fig, a, "axial_profile", xlabel="z [m]")


def plot_Isp(name, O):
    """Plot the thrust and specific impulse of each cavity and the whole engine.
    Saved in <cwd>/Figures/<scenario>/ as L<level>_thrust.png."""
    col = {"central": "C3", "peripheral": "C0"}
    def finish(fig, a, stem, xlabel="time [s]"):
            a.set_xlabel(xlabel)
            a.legend(fontsize=8)
            save_fig(fig, name, stem)
    
    T = thrust_series(O)
    fig, a = new_axes(name, "Specific impulse")
    for g in GROUPS:
        a.plot(t, T["isp"][g], col[g], label=f"{g} cavity")
    a.plot(t, T["isp_tot"], "k", lw=2, label="whole engine")
    a.set_xlabel("time [s]")
    a.set_ylabel("Isp [s]")
    finish(fig, a, "Isp")


# =============================================================================
# PRESSURE-BALANCING SWEEP  (NEON_PRESSURE = "lag" only)
# =============================================================================

def run_sweep(t_end, inputs):
    """Run the scenario for "follow_duct", every tau_bal in TAU_BAL_SWEEP, and
    "fixed". Returns a list of (label, tau_bal, t, X, O); tau_bal is 0 for
    follow_duct and inf for fixed (the two limits of the lag model)."""
    global NEON_PRESSURE, TAU_BAL
    cases = [("follow_duct", 0.0)] + [("lag", tb) for tb in TAU_BAL_SWEEP] # + [("fixed", np.inf)]
    runs = []
    for mode, tb in cases:
        NEON_PRESSURE = mode                    # rhs reads these two globals
        if mode == "lag":
            TAU_BAL = tb
        _pcav_guess.update({g: d.p0 for g in GROUPS})
        label = f"tau_bal = {tb * 1e3:.0f} ms" if mode == "lag" else mode
        print(f"  {label} ...")
        t, X, O = simulate(t_end, inputs)
        runs.append((label, tb, t, X, O))
    NEON_PRESSURE = "lag"
    return runs


def summarize_sweep(runs, t_end):
    """One line per run: does it reach the end, peaks of power, wall load,
    cloud radius and total reactivity (central cavity for dp_wall and radius)."""
    print(f"\n  {'case':>18s} | {'end':>15s} | {'P max':>6s} | {'P end':>6s} | {'max|dp_wall|':>12s} | "
          f"{'max dR_F':>8s} | {'max rho':>8s}")
    rows = []
    for label, tb, t, X, O in runs:
        dpw = max(abs(o["g"]["central"]["dp_wall"]) for o in O) / ATM
        dR = max(o["g"]["central"]["R_F"] for o in O) / d.R2 - 1
        rmax = max(sum(o["fb"].values()) + o["rho_ext"] for o in O)
        end = "completed" if t[-1] >= t_end - 1e-9 else f"WALL t={t[-1]:.2f} s"
        print(f"  {label:>18s} | {end:>15s} | {X[:, 0].max()/d.P0:6.3f} | {X[-1, 0]/d.P0:6.3f} | "
              f"{dpw:9.2f} atm | {dR*100:+7.2f}% | {rmax:6.0f} pcm")
        rows.append((tb, X[:, 0].max() / d.P0, dpw, t[-1] < t_end - 1e-9))
    print(f"  (prompt critical at rho = beta_circ = {beta_circ*1e5:.0f} pcm)")
    return rows


def plot_sweep(name, runs, rows):
    """Six separate figures comparing the balancing time constants: power, total
    reactivity, wall load, cloud radius, fuel-mass feedback, and the peaks of
    power and wall load as a function of tau_bal.
    Saved in <cwd>/Figures/<scenario>/ as L<level>_lag_sweep_<quantity>.png."""
    n_lag = len(TAU_BAL_SWEEP)
    sweep_title = f"{name}: neon back-pressure lag sweep"

    def style(k, tb):
        if tb == 0.0:
            return dict(color="k", lw=2)                       # follow_duct
        if np.isinf(tb):
            return dict(color="grey", lw=2, ls="--")           # fixed
        return dict(color=plt.cm.viridis(k / max(1, n_lag - 1)), lw=1.3)

    series = [   # (file stem, quantity, title, y label, symlog, extra horizontal line)
        ("fission_power", lambda o, x: x[0] / d.P0, "Fission power", "P / P0", False, None),
        ("reactivity", lambda o, x: sum(o["fb"].values()) + o["rho_ext"],
         "Total reactivity incl. external", "pcm", False, (beta_circ * 1e5, "prompt critical")),
        ("wall_load", lambda o, x: o["g"]["central"]["dp_wall"] / ATM,
         "Wall load dp_wall, central (symlog)", "atm", True, None),
        ("cloud_radius", lambda o, x: 100 * (o["g"]["central"]["R_F"] / d.R2 - 1),
         "Cloud radius change, central", "%", False, (100 * (d.R3 / d.R2 - 1), "transparent wall")),
        ("fuel_mass_feedback", lambda o, x: o["fb"]["fuel mass"], "Fuel-mass feedback", "pcm", False, None),
    ]
    for stem, f, title, ylabel, symlog, hline in series:
        fig, a = new_axes(sweep_title, title)
        for k, (label, tb, t, X, O) in enumerate(runs):
            a.plot(t, [f(o, x) for o, x in zip(O, X)], label=label, **style(k - 1, tb))
        if hline:
            a.axhline(hline[0], color="C3", ls=":", lw=1.2, label=hline[1])
        a.set_ylabel(ylabel); a.set_xlabel("time [s]")
        if symlog:
            a.set_yscale("symlog", linthresh=1.0)
        a.legend(fontsize=8)
        save_fig(fig, name, f"lag_sweep_{stem}")

    # peaks against tau_bal (lag runs only; the follow_duct limit as a horizontal line)
    fig, a = new_axes(sweep_title, "Peaks vs balancing time constant  (x: fuel reached the wall)")
    lag = [r for r in rows if 0 < r[0] < np.inf]
    tb = np.array([r[0] for r in lag])
    a.plot(tb, [r[1] for r in lag], "o-", color="C2", label="peak P / P0")
    a.axhline(rows[0][1], color="k", lw=1, label="peak P / P0, follow_duct")
    for r in lag:
        if r[3]:
            a.plot(r[0], r[1], "x", color="C3", ms=12, mew=2)
    a.set_xscale("log"); a.set_xlabel("tau_bal [s]"); a.set_ylabel("peak P / P0", color="C2")
    a.legend(fontsize=8, loc="upper left")
    b = a.twinx()
    b.plot(tb, [r[2] for r in lag], "s--", color="C1", label="max |dp_wall|")
    b.set_yscale("log"); b.set_ylabel("max |dp_wall|, central [atm]", color="C1")
    b.legend(fontsize=8, loc="upper right")
    save_fig(fig, name, "lag_sweep_peaks")


# =============================================================================
# MAIN
# =============================================================================
if __name__ == "__main__":
    # 1) steady state
    print_calibration()

    # 2) transient
    t_end, inputs, example = SCENARIOS[SCENARIO]
    if SCENARIO == "fuel_injection_shutoff" and not FLOWS:
        raise SystemExit("fuel_injection_shutoff needs LEVEL >= 2 (the fuel mass is fixed at Level 1)")
    print(f"\nScenario '{SCENARIO}' (Modelica: NLBDynamics.Examples.{example}), {t_end} s ...")

    if NEON_PRESSURE == "lag":
        # sweep of the balancing time constant, then stop
        if not FLOWS:
            raise SystemExit('NEON_PRESSURE = "lag" needs LEVEL >= 2 (no neon flow dynamics at Level 1)')
        runs = run_sweep(t_end, inputs)
        rows = summarize_sweep(runs, t_end)
        plot_sweep(SCENARIO, runs, rows)
        raise SystemExit

    t, X, O = simulate(t_end, inputs)

    # 3) short summary (central cavity: first and last stored values)
    o0, o1 = O[0]["g"]["central"], O[-1]["g"]["central"]
    print(f"  P/P0 end {X[-1, 0]/d.P0:.4f}, max {X[:, 0].max()/d.P0:.4f}, min {X[:, 0].min()/d.P0:.4f}")
    print(f"  central: T_F {o0['T_F']:.0f} -> {o1['T_F']:.0f} K, T_out {o0['T_out']:.0f} -> {o1['T_out']:.0f} K, "
          f"p_d {o1['p_d']/ATM:.1f} atm, dp_wall {o1['dp_wall']/ATM:+.2f} atm "
          f"(max |dp_wall| {max(abs(o['g']['central']['dp_wall']) for o in O)/ATM:.2f} atm)")
    print("  feedback at end [pcm]: " + ", ".join(f"{k} {v:+.1f}" for k, v in O[-1]["fb"].items() if abs(v) > 0.05))

    if ISP:
        th = thrust_series(O)
        F_kN, I = th["F_tot"] / 1e3, th["isp_tot"]
        print(f"  thrust [kN]: start {F_kN[0]:.1f}, end {F_kN[-1]:.1f}, max {F_kN.max():.1f}, min {F_kN.min():.1f}")
        print(f"  Isp [s]:     start {I[0]:.0f}, end {I[-1]:.0f}, max {I.max():.0f}, min {I.min():.0f}")
        print("  per cavity at end: " + ", ".join(
            f"{g} F {th['F'][g][-1]/1e3:.1f} kN, Isp {th['isp'][g][-1]:.0f} s" for g in GROUPS))
        plot_Isp(SCENARIO, O)

    # 4) plots
    om = read_om_mat(OM_RESULT) if OM_RESULT else None
    plot(SCENARIO, t, X, O, om)
