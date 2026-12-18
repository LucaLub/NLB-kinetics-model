"""Reactivity tables for the Level 3 (non-linear) feedback model.

Each feedback is a 1-D table rho_X(x) [pcm] (separable model: the effects add).
Two sources:

1. OpenMC sweeps, if present: a CSV per effect in python/reactivity_sweeps/
   with two columns `x,keff` (header line), where x is the table variable
   below. The reference point (x = 0, or T_F_REF for fuel_T) must be
   one of the rows; rho = (k - 1)/k - (k_ref - 1)/k_ref is computed for you.
       fuel_T.csv          x = fuel temperature [K]
       propellant_T.csv    x = Delta T of all propellant layers [K]
       propellant_rho.csv  x = relative propellant density change [-]
       fuel_mass.csv       x = relative fuel density change at fixed radius [-]
       fuel_radius.csv     x = relative fuel cloud radius change at fixed mass [-]
       BeO_T.csv           x = Delta T of BeO [K]
       graphite_T.csv      x = Delta T of graphite [K]
       Lambda_fuel_mass.csv  x = relative fuel density change, second column Lambda [s]
                             (header `x,Lambda`)
   These files are written by collect_sweeps.py (OpenMC sweep: feedback_sweep.py).

2. Otherwise Jan's chapter-5 data:
   * fuel T: alpha_T(T) from Table 5.5 (anchor-point coefficients) integrated over T (non-linear);
   * BeO: quadratic through the -598 K / +602 K points (Tab. 5.11 / 5.12);
   * the others: Jan's linear fits over his sweep range.
   * Lambda: approx. linear read of Fig. 5.6b (about -8.5 us per % fuel density).

Outside the tabulated range the Modelica tables extrapolate linearly.

Usage:
    python make_reactivity_tables.py   # writes ../NLBDynamics/Resources/reactivity_tables.txt
"""
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SWEEPS = HERE / "reactivity_sweeps"
OUT = HERE.parent / "NLBDynamics" / "Resources" / "reactivity_tables.txt"

# Reference fuel temperature of the kinetics model [K]: cavity-weighted mean of the
# calibrated fuel temperatures (nlb_model: T_F_ref = wavg(central, peripheral)).
# The OpenMC baseline (dT = 0) is written at this temperature in fuel_T.csv; it must
# be the same value as T_ANCHOR in collect_sweeps.py.
T_F_REF = (28392.0 + 6 * 26112.0) / 7      # = 26437.7 K


def from_csv(name, ref_x):
    path = SWEEPS / f"{name}.csv"
    if not path.exists():
        return None
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    data = data[np.argsort(data[:, 0])]
    x, k = data[:, 0], data[:, 1]
    rho = (k - 1) / k * 1e5
    i_ref = int(np.argmin(abs(x - ref_x)))
    assert abs(x[i_ref] - ref_x) < 1e-6 * max(1, abs(ref_x)), f"{name}: reference row missing"
    print(f"  {name}: from OpenMC sweep ({len(x)} points)")
    return x, rho - rho[i_ref]


# Where each table came from. Written into reactivity_tables.txt as comment lines
# ("# source <table>: ...") that nlb_model_v4.py prints at start-up.
SOURCES = {}


def table(tname, csv, ref_x, fallback, jan_desc):
    """The OpenMC sweep table if reactivity_sweeps/<csv>.csv exists, else Jan's data."""
    got = from_csv(csv, ref_x)
    if got is not None:
        SOURCES[tname] = f"OpenMC sweep, reactivity_sweeps/{csv}.csv ({len(got[0])} points)"
        return got
    SOURCES[tname] = f"Jan chapter 5, {jan_desc}"
    print(f"  {csv}: Jan's chapter-5 data ({jan_desc})")
    return fallback()


def jan_fuel_T():
    # Jan Table 5.5: alpha_T [pcm/K] at the anchor temperatures
    T_a = np.array([1000.0, 2000.0, 5000.0, 10000.0, 20000.0])
    a_a = np.array([0.097, 0.034, 0.055, 0.023, 0.028])
    T = np.concatenate([np.linspace(1000, 20000, 39), np.linspace(21000, 80000, 60)])
    alpha = np.interp(T, T_a, a_a)                 # constant beyond the last anchor
    rho = np.concatenate([[0.0], np.cumsum(0.5 * (alpha[1:] + alpha[:-1]) * np.diff(T))])
    return T, rho                                   # the model subtracts rho(T_ref)


def linear(slope, lo, hi, n=21):
    x = np.linspace(lo, hi, n)
    return x, slope * x


def write(f, name, x, y):
    f.write(f"double {name}({len(x)},2)\n")
    for a, b in zip(x, y):
        f.write(f"{a:.10e} {b:.10e}\n")


def main():
    print("Reactivity tables:")
    tables = {}
    tables["rhoTF"] = table("rhoTF", "fuel_T", T_F_REF, jan_fuel_T,
                            "alpha_T(T) of Table 5.5 integrated over T")
    tables["rhoTP"] = table("rhoTP", "propellant_T", 0.0, lambda: linear(-0.24, -1000, 1000),
                            "linear -0.24 pcm/K")
    tables["rhoRhoP"] = table("rhoRhoP", "propellant_rho", 0.0, lambda: linear(-8.5 * 100, -0.10, 0.10),
                              "linear -8.5 pcm/%")
    tables["rhoMF"] = table("rhoMF", "fuel_mass", 0.0, lambda: linear(395.0 * 100, -0.10, 0.10),
                            "linear 395 pcm/%")
    tables["rhoRF"] = table("rhoRF", "fuel_radius", 0.0, lambda: linear(40.8 * 100, -0.10, 0.10),
                            "linear 40.8 pcm/%")
    dT = np.linspace(-600, 600, 25)
    tables["rhoBeO"] = table("rhoBeO", "BeO_T", 0.0, lambda: (dT, -0.021 * dT + 5.1e-4 * dT ** 2),
                             "quadratic -0.021 dT + 5.1e-4 dT^2")
    tables["rhoGr"] = table("rhoGr", "graphite_T", 0.0, lambda: linear(0.0, -600, 600, 3),
                            "0 (no graphite feedback)")
    p = SWEEPS / "Lambda_fuel_mass.csv"
    if p.exists():
        tables["LambdaMF"] = tuple(np.loadtxt(p, delimiter=",", skiprows=1).T)
        SOURCES["LambdaMF"] = f"OpenMC sweep, reactivity_sweeps/{p.name} ({len(tables['LambdaMF'][0])} points)"
        print("  Lambda: from OpenMC sweep")
    else:
        tables["LambdaMF"] = (np.array([-0.10, 0.0, 0.10]), np.array([1095e-6, 1010e-6, 925e-6]))
        SOURCES["LambdaMF"] = "Jan chapter 5, linear read of Fig. 5.6b"
        print("  Lambda: Jan's chapter-5 data (Fig. 5.6b)")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as f:
        f.write("#1\n# Reactivity feedback tables [pcm] and Lambda(r_MF) [s]; "
                "see python/make_reactivity_tables.py for sources\n")
        f.write(f"# written {datetime.now():%Y-%m-%d %H:%M} by make_reactivity_tables_v3.py\n")
        for name, src in SOURCES.items():
            f.write(f"# source {name}: {src}\n")
        for name, (x, y) in tables.items():
            write(f, name, np.asarray(x), np.asarray(y))
    print(f"wrote {OUT}")
    T, r = tables["rhoTF"]
    T0 = T_F_REF
    print(f"  fuel T: rho(T_ref + 4 kK) - rho(T_ref) = {np.interp(T0 + 4000, T, r) - np.interp(T0, T, r):+.1f} pcm "
          f"(linear 0.023 pcm/K would give {0.023*4000:+.1f})")


if __name__ == "__main__":
    main()
