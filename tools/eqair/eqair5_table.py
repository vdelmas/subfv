#!/usr/bin/env python3
"""Equilibrium 5-species air (N2, O2, NO, N, O): table of p, T, a, mu, k versus (rho, e).

Thermodynamics from statistical mechanics (rigid rotor, harmonic oscillator, a few
electronic levels), energies referenced to 0 K so that e > 0.
Chemistry: three reactions at equilibrium, written with concentrations c_i (mol/m^3):

    N2 <=> 2 N      c_N^2   / c_N2 = K1(T)
    O2 <=> 2 O      c_O^2   / c_O2 = K2(T)
    NO <=> N + O    c_N c_O / c_NO = K3(T)

plus conservation of N and O atoms (fixed by rho and the cold air composition).
Transport: viscosity and Prandtl number of Srinivasan & Tannehill (NASA CR-178411), the
conductivity (frozen + reactive) being k = mu cp_eq / Pr with the equilibrium cp of this model.

Usage: python3 eqair5_table.py [output_file]
"""
import sys
import numpy as np
import tannehill_transport as tt

# ---------------------------------------------------------------- constants (SI)
kB = 1.380649e-23
hP = 6.62607015e-34
NA = 6.02214076e23
RU = kB * NA                                   # J/(mol K)

SPECIES = ["N2", "O2", "NO", "N", "O"]
M = np.array([28.0134, 31.9988, 30.0061, 14.0067, 15.9994]) * 1e-3   # kg/mol
E0 = np.array([0.0, 0.0, 89.77, 470.82, 246.79]) * 1e3            # J/mol, formation energy at 0 K
DIATOMIC = np.array([True, True, True, False, False])
THETA_V = np.array([3395.0, 2239.0, 2817.0, 0.0, 0.0])             # K, vibration
THETA_R = np.array([2.88, 2.08, 2.45, 0.0, 0.0])                   # K, rotation
SIGMA = np.array([2.0, 2.0, 1.0, 1.0, 1.0])                        # symmetry number
# electronic levels (degeneracy, energy in K)
ELEC = [
    [(1, 0.0)],                                                      # N2
    [(3, 0.0), (2, 11393.0), (1, 18985.0)],                          # O2
    [(2, 0.0), (2, 174.2)],                                          # NO
    [(4, 0.0), (10, 27658.0), (6, 41495.0)],                         # N
    [(5, 0.0), (3, 227.7), (1, 326.6), (5, 22831.0), (1, 48621.0)],  # O
]

# cold air: 79 % N2, 21 % O2 (moles) -> mass fractions of the elements N and O
X_AIR = np.array([0.79, 0.21, 0.0, 0.0, 0.0])
M_AIR = np.sum(X_AIR * M)
Y_ELEM_N = 0.79 * M[0] / M_AIR
Y_ELEM_O = 0.21 * M[1] / M_AIR
M_N, M_O = M[3], M[4]


# ---------------------------------------------------------------- one species
def elec_partition(i, T):
    """Electronic partition function, its molar energy and heat capacity / RU."""
    q = np.zeros_like(T); qe = np.zeros_like(T); qe2 = np.zeros_like(T)
    for g, th in ELEC[i]:
        w = g * np.exp(-th / T)
        q += w; qe += w * th; qe2 += w * th**2
    e_over_R = qe / q                                   # e_el / RU, in K
    cv_over_R = (qe2 / q - e_over_R**2) / T**2
    return q, e_over_R, cv_over_R


def ln_q_per_volume(i, T):
    """ln of the partition function per unit volume (1/m^3), zero at the ground state."""
    m = M[i] / NA
    lnq = 1.5 * np.log(2.0 * np.pi * m * kB * T / hP**2)        # translation
    if DIATOMIC[i]:
        lnq += np.log(T / (SIGMA[i] * THETA_R[i]))               # rotation
        lnq -= np.log(1.0 - np.exp(-THETA_V[i] / T))             # vibration
    lnq += np.log(elec_partition(i, T)[0])                       # electronic
    return lnq


def molar_internal_energy(i, T):
    """Molar energy without formation (J/mol) and molar cv (J/(mol K))."""
    e = 1.5 * RU * T; cv = 1.5 * RU * np.ones_like(T)
    if DIATOMIC[i]:
        e += RU * T; cv += RU
        x = THETA_V[i] / T
        e += RU * THETA_V[i] / np.expm1(x)
        cv += RU * x**2 * np.exp(x) / np.expm1(x)**2
    _, e_el, cv_el = elec_partition(i, T)
    return e + RU * e_el, cv + RU * cv_el


# ---------------------------------------------------------------- equilibrium constants
def ln_K(T):
    """ln K1, ln K2, ln K3 in concentration units (mol/m^3)."""
    lq = [ln_q_per_volume(i, T) for i in range(5)]
    def lnk(prod, reac):
        dE = sum(E0[p] for p in prod) - sum(E0[r] for r in reac)
        nu = len(prod) - len(reac)                              # change in mole number
        return sum(lq[p] for p in prod) - sum(lq[r] for r in reac) - nu * np.log(NA) - dE / (RU * T)
    iN2, iO2, iNO, iN, iO = range(5)
    return lnk([iN, iN], [iN2]), lnk([iO, iO], [iO2]), lnk([iN, iO], [iNO])


# ---------------------------------------------------------------- composition at (rho, T)
def composition(rho, T):
    """Concentrations c_i (mol/m^3) of the 5 species at equilibrium.

    With c_N2 = c_N^2/K1, c_O2 = c_O^2/K2, c_NO = c_N c_O/K3 the atom balances read
        N atoms: 2 c_N^2/K1 + c_N c_O/K3 + c_N = cN_tot
        O atoms: 2 c_O^2/K2 + c_N c_O/K3 + c_O = cO_tot
    For a given c_O the first is a quadratic in c_N (solved exactly); the second is then
    an increasing function of c_O, solved by bisection.
    Cold air has K ~ exp(-500) or less: everything is done on ln c to avoid 0*inf.
    """
    lnK1, lnK2, lnK3 = ln_K(T)
    ln_cN_tot = np.log(rho * Y_ELEM_N / M_N)
    ln_cO_tot = np.log(rho * Y_ELEM_O / M_O)
    lae = np.logaddexp

    def ln_cN_of(ln_cO):
        # positive root of a c^2 + b c - cN_tot = 0, a = 2/K1, b = 1 + c_O/K3:
        # c = 2 cN_tot / (b + sqrt(b^2 + 4 a cN_tot)), written in logs
        ln_b = lae(0.0, ln_cO - lnK3)
        ln_4acN = np.log(8.0) - lnK1 + ln_cN_tot
        return np.log(2.0) + ln_cN_tot - lae(ln_b, 0.5 * lae(2.0 * ln_b, ln_4acN))

    def ln_O_atoms(ln_cO):
        # ln(2 c_O2 + c_NO + c_O): O atoms carried by the three O-bearing species
        ln_cN = ln_cN_of(ln_cO)
        return lae(lae(np.log(2.0) + 2.0 * ln_cO - lnK2, ln_cN + ln_cO - lnK3), ln_cO)

    lo = ln_cO_tot - 5000.0 + 0.0 * T; hi = ln_cO_tot + 0.0 * T
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        too_many = ln_O_atoms(mid) > ln_cO_tot
        hi = np.where(too_many, mid, hi)
        lo = np.where(too_many, lo, mid)
    ln_cO = 0.5 * (lo + hi); ln_cN = ln_cN_of(ln_cO)
    return np.exp(np.array([2.0 * ln_cN - lnK1, 2.0 * ln_cO - lnK2, ln_cN + ln_cO - lnK3, ln_cN, ln_cO]))


def energy_and_pressure(rho, T):
    """Specific internal energy e (J/kg, 0 K reference), pressure p and concentrations."""
    c = composition(rho, T)
    e = sum(c[i] * (E0[i] + molar_internal_energy(i, T)[0]) for i in range(5)) / rho
    p = RU * T * c.sum(axis=0)
    return e, p, c


def temperature(rho, e):
    """Inverse of e(rho, T): bisection on ln T (e is increasing in T)."""
    lo = np.log(20.0) * np.ones_like(rho * e); hi = np.log(1.0e5) * np.ones_like(lo)
    for _ in range(60):
        lnT = 0.5 * (lo + hi)
        e_mid = energy_and_pressure(rho, np.exp(lnT))[0]
        hi = np.where(e_mid > e, lnT, hi)
        lo = np.where(e_mid > e, lo, lnT)
    return np.exp(0.5 * (lo + hi))


def state(rho, e):
    """T, p and concentrations at given (rho, e)."""
    T = temperature(rho, e)
    _, p, c = energy_and_pressure(rho, T)
    return T, p, c


# ---------------------------------------------------------------- derived quantities
def sound_speed(rho, e, p, d=1e-4):
    """Equilibrium sound speed: a^2 = (dp/drho)_e + p/rho^2 (dp/de)_rho (centred differences)."""
    dp_drho = (state(rho * (1 + d), e)[1] - state(rho * (1 - d), e)[1]) / (2 * d * rho)
    dp_de = (state(rho, e * (1 + d))[1] - state(rho, e * (1 - d))[1]) / (2 * d * e)
    return np.sqrt(dp_drho + p / rho**2 * dp_de)


def cp_equilibrium(rho, T, d=1e-4):
    """Equilibrium cp = (dh/dT)_p, from derivatives at fixed rho: dh/dT|_rho + dh/drho|_T drho/dT|_p."""
    def h_p(rr, TT):
        e, p, _ = energy_and_pressure(rr, TT)
        return e + p / rr, p
    hTp, pTp = h_p(rho, T * (1 + d)); hTm, pTm = h_p(rho, T * (1 - d))
    hRp, pRp = h_p(rho * (1 + d), T); hRm, pRm = h_p(rho * (1 - d), T)
    drho_dT = -((pTp - pTm) / (2 * d * T)) / ((pRp - pRm) / (2 * d * rho))
    return (hTp - hTm) / (2 * d * T) + (hRp - hRm) / (2 * d * rho) * drho_dT


def transport(rho, T, c):
    """Viscosity mu and total (frozen + reactive) conductivity k = mu cp_eq / Pr.

    mu and Pr from the Srinivasan & Tannehill fits (tannehill_transport.py). Their validity
    range (1e-5 < rho/rho0 < 10, T < 15000 K) is enforced by clipping rho and T for the fits
    only: beyond 15000 K they turn negative, and the 5-species model is invalid there anyway.
    """
    rho_fit = np.clip(rho, 1e-5 * tt.RHO0, 10.0 * tt.RHO0)
    T_fit = np.minimum(T, 15000.0)
    mu = np.vectorize(tt.ugas1)(T_fit, rho_fit)
    pr = np.vectorize(tt.ugas2)(T_fit, rho_fit)
    k = mu * cp_equilibrium(rho, T) / pr
    Y = c * M.reshape((5,) + (1,) * T.ndim) / rho
    return mu, k, Y


# ---------------------------------------------------------------- table
def build_table(lr=(-7.0, 1.0, 161), le=(4.5, 8.0, 561)):
    """Grid uniform in log10(rho) (outer) and log10(e) (inner)."""
    l_rho = np.linspace(*lr); l_e = np.linspace(*le)
    R, E = np.meshgrid(10.0**l_rho, 10.0**l_e, indexing="ij")
    T, p, c = state(R, E)
    a = sound_speed(R, E, p)
    mu, k, Y = transport(R, T, c)
    return l_rho, l_e, dict(p=p, T=T, a=a, mu=mu, k=k, Y=Y)


def write_table(fname, l_rho, l_e, t):
    with open(fname, "w") as f:
        f.write("# equilibrium 5-species air (N2 O2 NO N O), tools/eqair/eqair5_table.py\n")
        f.write("# e: specific internal energy, 0 K reference ; SI units\n")
        f.write("# line 3: n_rho n_e log10rho_min log10rho_max log10e_min log10e_max\n")
        f.write("# then n_rho*n_e lines (rho outer, e inner): p T a mu k Y_N2 Y_O2 Y_NO Y_N Y_O\n")
        f.write(f"{len(l_rho)} {len(l_e)} {l_rho[0]:.6f} {l_rho[-1]:.6f} {l_e[0]:.6f} {l_e[-1]:.6f}\n")
        for i in range(len(l_rho)):
            for j in range(len(l_e)):
                vals = [t["p"][i, j], t["T"][i, j], t["a"][i, j], t["mu"][i, j], t["k"][i, j]] + list(t["Y"][:, i, j])
                f.write(" ".join(f"{v:.10e}" for v in vals) + "\n")


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "eqair5.dat"
    l_rho, l_e, t = build_table()
    write_table(out, l_rho, l_e, t)
    print(f"written {out}: {len(l_rho)} x {len(l_e)} points")
