#!/usr/bin/env python3
"""Equilibrium air of Hansen (NASA TR R-50, 1959): table of p, T, a, mu, k versus (rho, e).

Same file format as eqair5_table.py (read by subfvns with eos_type = 2).

Thermodynamics: Hansen's model as published. Seven species (N2, O2, N, O, N+, O+, e-), NO
neglected, cold air N2:O2 = 4:1. Four independent reactions with closed-form fractions at
given (T, rho) (eqs. 44-46):
    O2 -> 2O      eps1,  K_c1 = 4 eps1^2/(0.2 - eps1) rho/M0
    N2 -> 2N      eps2,  K_c2 = 4 eps2^2/(0.8 - eps2) rho/M0
    atoms -> ions eps3,  K_c3 = 2 eps3^2/(1 - eps3)   rho/M0
Z = 1 + eps1 + eps2 + 2 eps3, p = Z rho R T/M0. Partition functions: eqs. 3a-3g with the two
misprints of 3e and 3f corrected (Table I); eq. 46a with denominator 8 (printed 2). The lumped
ionisation constant is the log average 0.2 ln Kp(O) + 0.8 ln Kp(N), which is what Hansen's
Table III actually uses (eq. 37 prints a linear average). Energies from 0 K, N2 and O2 at zero
(atoms carry D/2, ions D/2 + I), same reference as eqair5.
M0 = 28.8 g/mol, consistent with the 4:1 mixture of Table I masses (the text says 29).

Transport: Hansen's tabulated eta/eta0 and k/k0 (Table VI, hansen_data.py), interpolated
linearly in T and log10 p on their logarithms, with
    eta0 = 1.462e-6 sqrt(T)/(1 + 112/T) Pa s,  k0 = 1.994e-3 sqrt(T)/(1 + 112/T) W/(m K).
k is the total equilibrium conductivity (frozen + reactive). Outside 500-15000 K and
1e-4-100 atm the ratios are held at the nearest edge of Table VI.
Table VI is also appended to the file: subfvns (eos_type = 2) evaluates mu and k from the
interpolated (T, p), since mu(T) and k(T) have kinks that a (rho, e) interpolation smooths out
(up to 35 % error at the Table VI nodes, < 0.4 % this way with the e step below).

Usage: python3 hansen_table.py [output_file]
"""
import sys
import numpy as np
import hansen_data as hd

RU = 8.314462618          # J/(mol K)
R_ATM = 82.057366         # cm^3 atm/(mol K)
M0 = 28.8e-3              # kg/mol
ATM = 101325.0

# electronic levels (degeneracy, energy in K), Table I
ELEC = {
    "N2": [(1, 0.0)],
    "O2": [(3, 0.0), (2, 11390.0), (1, 18990.0)],
    "O": [(5, 0.0), (3, 228.0), (1, 326.0), (5, 22800.0), (1, 48600.0)],
    "N": [(4, 0.0), (10, 27700.0), (6, 41500.0)],
    "O+": [(4, 0.0), (10, 38600.0), (6, 58200.0)],
    "N+": [(1, 0.0), (3, 70.6), (5, 188.9), (5, 22000.0), (1, 47000.0), (5, 67900.0)],
    "e-": [(1, 0.0)],    # spin degeneracy 2 is inside the -14.24 of eq. 3g
}
THETA_V = {"N2": 3390.0, "O2": 2270.0}
# constant of eq. 3 (ln Q_p at 1 atm without the electronic sum) and power of T
LNQ_C = {"N2": (3.5, -0.42), "O2": (3.5, 0.11), "O": (2.5, 0.50), "N": (2.5, 0.30),
         "O+": (2.5, 0.50), "N+": (2.5, 0.30), "e-": (2.5, -14.24)}
D_O2, D_N2, I_O, I_N = 59000.0, 113200.0, 158000.0, 168800.0
E0 = {"N2": 0.0, "O2": 0.0, "O": D_O2 / 2, "N": D_N2 / 2,
      "O+": D_O2 / 2 + I_O, "N+": D_N2 / 2 + I_N, "e-": 0.0}     # E0/R in K


def elec(sp, T):
    """Electronic sum and mean electronic energy / R (K)."""
    q = np.zeros_like(T); qe = np.zeros_like(T)
    for g, th in ELEC[sp]:
        w = g * np.exp(-th / T)
        q += w; qe += w * th
    return q, qe / q


def ln_qp(sp, T):
    """ln Q_p (1 atm), eqs. 3a-3g without -ln p."""
    n, c = LNQ_C[sp]
    lq = n * np.log(T) + c + np.log(elec(sp, T)[0])
    if sp in THETA_V:
        lq -= np.log(-np.expm1(-THETA_V[sp] / T))
    return lq


def e_species(sp, T):
    """Molar internal energy / R (K), formation energy included."""
    e = 1.5 * T + elec(sp, T)[1] + E0[sp]
    if sp in THETA_V:
        e += T + THETA_V[sp] / np.expm1(THETA_V[sp] / T)
    return e


def ln_kp(T):
    """ln K_p (atm) of eqs. 20a-20d; lumped ionisation as the log average of Table III."""
    l1 = -D_O2 / T + 2 * ln_qp("O", T) - ln_qp("O2", T)
    l2 = -D_N2 / T + 2 * ln_qp("N", T) - ln_qp("N2", T)
    lo = -I_O / T + ln_qp("O+", T) + ln_qp("e-", T) - ln_qp("O", T)
    ln = -I_N / T + ln_qp("N+", T) + ln_qp("e-", T) - ln_qp("N", T)
    return l1, l2, 0.2 * lo + 0.8 * ln


def fractions(rho, T):
    """eps1, eps2, eps3 at (rho, T), eq. 46: k_i = K_ci M0/rho, K_c = K_p/(R T)."""
    n0 = rho * 1e-3 / (M0 * 1e3)                 # initial molar concentration, mol/cm^3
    l1, l2, l3 = ln_kp(T)
    lnRT = np.log(R_ATM * T)
    k1 = np.exp(l1 - lnRT) / n0; k2 = np.exp(l2 - lnRT) / n0; k3 = np.exp(l3 - lnRT) / n0
    # (-k + sqrt(k^2 + a k))/d = a/(d (1 + sqrt(1 + a/k))) : ni annulation ni debordement
    with np.errstate(divide="ignore", over="ignore"):   # k -> 0 : a/k = inf, eps = 0 exact
        e1 = 3.2 / (8.0 * (1.0 + np.sqrt(1.0 + 3.2 / k1)))
        e2 = 12.8 / (8.0 * (1.0 + np.sqrt(1.0 + 12.8 / k2)))
        e3 = 8.0 / (4.0 * (1.0 + np.sqrt(1.0 + 8.0 / k3)))
    return e1, e2, e3


def moles(e1, e2, e3):
    """Moles of each species per initial mole of air (Z x_i, eqs. 38-42; ions split 1:4)."""
    return {"O2": 0.2 - e1, "N2": 0.8 - e2, "O": 2 * e1 - 0.4 * e3, "N": 2 * e2 - 1.6 * e3,
            "O+": 0.4 * e3, "N+": 1.6 * e3, "e-": 2 * e3}


def energy_and_pressure(rho, T):
    e1, e2, e3 = fractions(rho, T)
    nm = moles(e1, e2, e3)
    ZE = sum(nm[s] * e_species(s, T) for s in nm)          # Z E / R, K per initial mole
    Z = 1.0 + e1 + e2 + 2.0 * e3
    return ZE * RU / M0, Z * rho * RU * T / M0, (e1, e2, e3)


def temperature(rho, e):
    """Inverse of e(rho, T) by bisection on ln T."""
    lo = np.log(20.0) * np.ones_like(rho * e); hi = np.log(2.0e5) * np.ones_like(lo)
    for _ in range(64):
        lnT = 0.5 * (lo + hi)
        up = energy_and_pressure(rho, np.exp(lnT))[0] > e
        hi = np.where(up, lnT, hi); lo = np.where(up, lo, lnT)
    return np.exp(0.5 * (lo + hi))


def state(rho, e):
    T = temperature(rho, e)
    _, p, eps = energy_and_pressure(rho, T)
    return T, p, eps


def sound_speed(rho, e, p, d=1e-4):
    """a^2 = (dp/drho)_e + p/rho^2 (dp/de)_rho, centred differences."""
    dp_drho = (state(rho * (1 + d), e)[1] - state(rho * (1 - d), e)[1]) / (2 * d * rho)
    dp_de = (state(rho, e * (1 + d))[1] - state(rho, e * (1 - d))[1]) / (2 * d * e)
    return np.sqrt(dp_drho + p / rho**2 * dp_de)


def transport(T, p):
    """mu, k from Table VI ratios (log-interpolated in T and log10 p, held at the edges)."""
    tT = np.array(hd.T_K, float); tl = np.log10(np.array(hd.P_ATM))[::-1]   # increasing log p
    leta = np.log(np.array(hd.ETA_RATIO))[:, ::-1]; lk = np.log(np.array(hd.K_RATIO))[:, ::-1]
    x = np.clip(T, tT[0], tT[-1]); y = np.clip(np.log10(p / ATM), tl[0], tl[-1])
    i = np.clip(np.searchsorted(tT, x) - 1, 0, len(tT) - 2)
    j = np.clip(np.searchsorted(tl, y) - 1, 0, len(tl) - 2)
    wx = (x - tT[i]) / (tT[i + 1] - tT[i]); wy = (y - tl[j]) / (tl[j + 1] - tl[j])
    def bil(t):
        return np.exp((1 - wx) * ((1 - wy) * t[i, j] + wy * t[i, j + 1])
                      + wx * ((1 - wy) * t[i + 1, j] + wy * t[i + 1, j + 1]))
    s = np.sqrt(T) / (1.0 + 112.0 / T)
    return 1.462e-6 * s * bil(leta), 1.994e-3 * s * bil(lk)


def build_table(lr=(-14.0, 1.0, 301), le=(4.5, 8.5, 2561)):
    l_rho = np.linspace(*lr); l_e = np.linspace(*le)
    R, E = np.meshgrid(10.0**l_rho, 10.0**l_e, indexing="ij")
    T, p, eps = state(R, E)
    a = sound_speed(R, E, p)
    mu, k = transport(T, p)
    nm = moles(*eps)
    return l_rho, l_e, dict(p=p, T=T, a=a, mu=mu, k=k, Z=1.0 + eps[0] + eps[1] + 2 * eps[2],
                            nmin=np.minimum(nm["O"], nm["N"]))


def write_table(fname, l_rho, l_e, t):
    with open(fname, "w") as f:
        f.write("# hansen equilibrium air (N2 O2 N O N+ O+ e-), NASA TR R-50, tools/eqair/hansen_table.py\n")
        f.write("# e: specific internal energy, 0 K reference ; SI units ; transport from Hansen Table VI\n")
        f.write("# line 3: n_rho n_e log10rho_min log10rho_max log10e_min log10e_max\n")
        f.write("# then n_rho*n_e lines (rho outer, e inner): p T a mu k Z ; then Hansen Table VI (see write_table)\n")
        f.write(f"{len(l_rho)} {len(l_e)} {l_rho[0]:.6f} {l_rho[-1]:.6f} {l_e[0]:.6f} {l_e[-1]:.6f}\n")
        for i in range(len(l_rho)):
            for j in range(len(l_e)):
                vals = [t[q][i, j] for q in ("p", "T", "a", "mu", "k", "Z")]
                f.write(" ".join(f"{v:.10e}" for v in vals) + "\n")
        # Table VI : nT np / T (K) / log10 p (Pa) croissants / nT*np lignes (T externe) eta/eta0 k/k0 / c_mu c_k S
        tT = hd.T_K; lp = [np.log10(x * ATM) for x in hd.P_ATM[::-1]]
        f.write(f"{len(tT)} {len(lp)}\n" + " ".join(f"{x:.1f}" for x in tT) + "\n")
        f.write(" ".join(f"{x:.10f}" for x in lp) + "\n")
        for a in range(len(tT)):
            for b in range(len(lp)):
                f.write(f"{hd.ETA_RATIO[a][::-1][b]:.6g} {hd.K_RATIO[a][::-1][b]:.6g}\n")
        f.write("1.462e-6 1.994e-3 112.0\n")


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "hansen.dat"
    l_rho, l_e, t = build_table()
    neg = int((t["nmin"] < 0).sum())
    print(f"noeuds ou une fraction atomique est negative (reactions independantes de Hansen) : {neg}")
    write_table(out, l_rho, l_e, t)
    print(f"written {out}: {len(l_rho)} x {len(l_e)} points")
