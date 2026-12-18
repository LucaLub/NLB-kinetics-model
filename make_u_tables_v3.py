"""Uranium plasma equation of state for the NLB dynamics model (Level 3).

Saha ionisation equilibrium U, U+, ..., U4+ with Debye-Hueckel corrections
(ionisation-potential lowering, pressure and internal-energy corrections),
solved on a grid of uranium partial pressure p_U and temperature T.

Simplifications (state them in the thesis):
  * internal partition-function ratios U_{z+1}/U_z set to 1 (uranium has very
    dense level structures; the ratios are of order one, the error goes into
    the density-scaling factor alpha that the model calibrates, as Jan did);
  * no excitation energy in e (same reason);
  * Debye-Hueckel is near its validity limit here (coupling parameter Gamma
    up to ~1): the screening length is kept above the ion-sphere radius,
    lambda_eff^2 = lambda_D^2 + a_i^2, a common strong-coupling cutoff.

Tables written (CombiTable2Ds format, inputs p_U [Pa] and T [K] or e [J/kg]):
    rhoU_pT   Saha density                       kg/m3
    eU_pT     specific internal energy           J/kg  (zero: neutral atoms at 0 K)
    ZU_pT     mean ionisation                    -
    TU_pe     inverse: temperature from (p_U, e) K

Usage:
    python make_u_tables.py     # writes ../NLBDynamics/Resources/u_props.txt
"""
from pathlib import Path

import numpy as np

K_B = 1.380649e-23
Q_E = 1.602176634e-19
EPS0 = 8.8541878128e-12
M_E = 9.1093837015e-31
H_P = 6.62607015e-34
AMU = 1.66053906660e-27
M_U = 233.0396 * AMU                        # U-233 atom
ATM = 101325.0
I_EV = np.array([6.194, 11.6, 19.8, 36.7])  # U I..U IV ionisation energies [eV] (approx., NIST)

OUT = Path(__file__).resolve().parent.parent / "NLBDynamics" / "Resources" / "u_props.txt"
P_GRID = np.linspace(20.0, 400.0, 20) * ATM
T_GRID = np.linspace(4000.0, 80000.0, 153)
N_E = 301


def solve_state(p, T, n_dh=12):
    """Vectorised over (p, T) arrays of equal shape. Returns dict of fields."""
    kT = K_B * T
    zz = np.arange(5).reshape(-1, *([1] * T.ndim))
    lam_th = (2 * np.pi * M_E * kT / H_P ** 2) ** 1.5
    inv_lD2 = np.zeros_like(T)                       # start without Debye-Hueckel
    for _ in range(n_dh):
        lD = np.where(inv_lD2 > 0, 1 / np.sqrt(np.maximum(inv_lD2, 1e-300)), np.inf)       # screening length
        dI = np.array([(z + 1) * Q_E ** 2 / (4 * np.pi * EPS0 * lD) for z in range(4)])    # lowering of ionisation energies due to Debye-Hueckel
        I0 = I_EV.reshape(-1, *([1] * T.ndim)) * Q_E
        I_eff = I0 - np.minimum(dI, 0.9 * I0)                                              # lowered ionisation energies
        S = 2.0 * lam_th * np.exp(-I_eff / kT)                                             # Saha ratios n_{z+1} n_e / n_z
        p_dh = np.where(np.isfinite(lD), kT / (24 * np.pi * lD ** 3), 0.0)                 # Debye-Hueckel pressure

        def fractions(ne):
            ratios = [np.ones_like(T)]
            for z in range(4):
                ratios.append(ratios[-1] * S[z] / ne)
            ratios = np.array(ratios)
            return ratios / ratios.sum(axis=0)

        # bisection on log(n_e): p(n_e) = (n_e/Zbar + n_e) kT - p_DH is increasing
        lo = np.full_like(T, np.log(1e10))   # lower bound: n_e > 1e10 m^-3 (arbitrary)
        hi = np.log(p / kT)                  # upper bound: n_e < p/kT (ideal gas of electrons)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            ne = np.exp(mid)
            f = fractions(ne)                # fractions of U, U+, ..., U4+ (shape: 5 x T.shape)
            Zbar = np.maximum((zz * f).sum(axis=0), 1e-30)
            p_calc = (ne / Zbar + ne) * kT - p_dh
            lo = np.where(p_calc < p, mid, lo)
            hi = np.where(p_calc < p, hi, mid)
        ne = np.exp(0.5 * (lo + hi))
        f = fractions(ne)
        Zbar = np.maximum((zz * f).sum(axis=0), 1e-30)
        nh = ne / Zbar
        lD2 = EPS0 * kT / (Q_E ** 2 * (ne + nh * (zz ** 2 * f).sum(axis=0)))
        a_i = (3 / (4 * np.pi * nh)) ** (1 / 3)              # ion-sphere radius
        new = 1 / (lD2 + a_i ** 2)                           # screening length kept >= a_i (strong-coupling cutoff)
        inv_lD2 = 0.5 * inv_lD2 + 0.5 * new if np.any(inv_lD2 > 0) else new
    lD = 1 / np.sqrt(inv_lD2)
    E_cum = np.concatenate([np.zeros((1,) + T.shape), np.cumsum(I_eff, axis=0)])   # J per atom
    e = (1.5 * (nh + ne) * kT + nh * (E_cum * f).sum(axis=0)
         - kT / (8 * np.pi * lD ** 3)) / (nh * M_U)          # specific internal energy [J/kg] (zero: neutral atoms at 0 K)
    a = (3 / (4 * np.pi * ne)) ** (1 / 3)
    Gamma = Q_E ** 2 / (4 * np.pi * EPS0 * a * kT)           # Coulomb coupling parameter (check only: < 1 for validity of Debye-Hueckel)
    return dict(rho=nh * M_U, e=e, Z=Zbar, Gamma=Gamma, ne=ne, nh=nh)


def write_table(f, name, u1, u2, values):
    f.write(f"double {name}({len(u1) + 1},{len(u2) + 1})\n")
    f.write("0 " + " ".join(f"{x:.10e}" for x in u2) + "\n")
    for i, x in enumerate(u1):
        f.write(f"{x:.10e} " + " ".join(f"{v:.10e}" for v in values[i]) + "\n")


def main():
    PP, TT = np.meshgrid(P_GRID, T_GRID, indexing="ij")
    s = solve_state(PP, TT)
    # inverse table T(p, e) on an e grid common to all pressures
    e_lo, e_hi = s["e"][:, 0].max(), s["e"][:, -1].min()
    E_GRID = np.linspace(e_lo, e_hi, N_E)
    T_pe = np.array([np.interp(E_GRID, s["e"][i], T_GRID) for i in range(len(P_GRID))])
    assert np.all(np.diff(s["e"], axis=1) > 0), "e(T) must increase at every pressure"

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as f:
        f.write("#1\n# Uranium plasma (U-233), Saha U..U4+ with Debye-Hueckel, partition ratios = 1\n")
        write_table(f, "rhoU_pT", P_GRID, T_GRID, s["rho"])
        write_table(f, "eU_pT", P_GRID, T_GRID, s["e"])
        write_table(f, "ZU_pT", P_GRID, T_GRID, s["Z"])
        write_table(f, "TU_pe", P_GRID, E_GRID, T_pe)
    print(f"wrote {OUT}")

    # Report at the reference state
    for pU_atm in (125.0, 195.0):
        for T in (20000.0, 26000.0, 28000.0, 35000.0):
            r = solve_state(np.array([pU_atm * ATM]), np.array([T]))
            ideal = pU_atm * ATM * M_U / (K_B * T)
            print(f"p_U={pU_atm:5.0f} atm T={T:6.0f} K: rho={r['rho'][0]:6.2f} kg/m3 "
                  f"(neutral ideal {ideal:5.2f}), Zbar={r['Z'][0]:.2f}, "
                  f"e={r['e'][0]/1e6:6.2f} MJ/kg, Gamma={r['Gamma'][0]:.2f}")
    T1, T2 = 26000.0, 27000.0
    r1 = solve_state(np.array([125 * ATM]), np.array([T1]))
    r2 = solve_state(np.array([125 * ATM]), np.array([T2]))
    print(f"effective c_v (de/dT) at 125 atm, 26.5 kK: {(r2['e'][0]-r1['e'][0])/(T2-T1):.0f} J/(kg K)")


if __name__ == "__main__":
    main()
