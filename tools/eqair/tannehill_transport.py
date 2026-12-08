"""Equilibrium-air transport curve fits of Srinivasan & Tannehill (NASA CR-178411, 1987).

UGAS1: viscosity mu(T, rho) in kg/(m s); UGAS2: Prandtl number Pr(T, rho).
Transcribed from the scanned Fortran listing (pages 24-29 of the report). Digits that are
illegible in the scan are marked 'ILLEGIBLE' and were chosen by continuity across the
branch junctions (see check_continuity); they only occur in branches above 5500 K.
Validity: 500 K < T < 15000 K, 1e-5 < rho/rho0 < 10 (rho0 = 1.243 kg/m^3).
"""
import numpy as np

RHO0 = 1.243

# digits illegible in the scan, settled by check_continuity()
UGAS1_A = 1.0        # label 20, GAS6 = (7.553438E01 - 3.A77507E00*X)*Y, A in 0..9 -> 3.177507
UGAS2_B = 9.0        # label 80, GAS6 = (-B.53775E00 + 8.C8359E-01*X)*Y
UGAS2_C = 9.0
UGAS2_D = 3.0        # label 50, GAS9 = ... -3.D3E00*X*Y
UGAS2_E = 4.0        # label 90, GAS3 = ... +1.E5243E-03*X


def _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, sign):
    return g1 + g2 + g3 + g4 + (g5 + g6 + g7 + g8) / (1.0 + sign * g9)


def ugas1_z(T, rho):
    """mu / (1.058e-6 * 16.5273) for T > 300 K, scalar."""
    X = T / 1000.0
    Y = np.log10(rho / RHO0)
    if T <= 600.0:
        g1 = 4.13906E-01 + 2.16606E00 * X
        g2 = (1.30718E-05 + 7.44367E-05 * X) * Y
        g3 = (-5.45043E-02 - 1.74550E-04 * Y - 1.15324E-01 * X) * X * X
        g4 = (2.43199E-05 - 2.14485E-05 * X + 3.03976E-06 * Y) * Y * Y
        return g1 + g2 + g3 + g4
    if T <= 5500.0:
        g1 = 4.8653102E-01 + 2.1053953E+00 * X
        g2 = (-4.4502862E-02 + 5.0622325E-02 * X) * Y
        g3 = (-2.3327267E-01 - 1.019074E-02 * Y + 1.9685295E-02 * X) * X * X
        g4 = (2.7564680E-04 + 2.7222564E-03 * X + 8.6649903E-04 * Y) * Y * Y
        return g1 + g2 + g3 + g4
    if T <= 1.05E04:
        if Y <= -2.5:                                            # label 20
            g1 = 5.993881E01 - 1.698837E01 * X
            g2 = (2.113989E01 - 5.130287E00 * X) * Y
            g3 = (1.742364E00 + 2.778705E-01 * Y - 5.201473E-02 * X) * X * X
            g4 = (1.637675E00 - 2.460623E-01 * X + 1.671319E-02 * Y) * Y * Y
            g5 = 4.438706E02 - 5.640044E01 * X
            g6 = (7.553438E01 - (3.0 + UGAS1_A / 10.0 + 0.077507) * X) * Y   # ILLEGIBLE digit A
            g7 = (2.078559E00 - 7.210869E-02 * Y - 1.669889E-02 * X) * X * X
            g8 = (5.507033E00 + 1.196004E-02 * X + 2.199922E-01 * Y) * Y * Y
            g9 = np.exp(107.00E00 - 7.40E00 * X + 11.50E00 * Y - 0.41 * X * Y)
        else:                                                    # label 30
            g1 = 3.53316E00 + 4.93425E-01 * X
            g2 = (-4.06143E-01 + 2.10671E-01 * X) * Y
            g3 = (7.34934E-02 - 2.63952E-02 * Y - 1.26658E-03 * X) * X * X
            g4 = (-1.30624E-01 + 2.74790E-02 * X - 2.79567E-03 * Y) * Y * Y
            g5 = 2.00538E01 - 6.67992E00 * X
            g6 = (1.03098E01 - 2.48845E00 * X) * Y
            g7 = (7.57575E-01 + 1.52736E-01 * Y - 2.91522E-02 * X) * X * X
            g8 = (1.40864E00 - 1.80169E-01 * X + 4.70062E-02 * Y) * Y * Y
            g9 = np.exp(63.75E00 - 7.976E00 * X + 5.357E-01 * Y + 8.333E-01 * X * Y)
        return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, +1.0)
    if T <= 13.0E03:
        if Y <= -4.0:                                            # label 40
            g1 = 3.24885E02 - 5.46359E01 * X
            g2 = (2.86103E01 + 1.11965E00 * X) * Y                # ILLEGIBLE last digit
            g3 = (4.10141E00 - 2.38425E-02 * Y - 1.08784E-01 * X) * X * X   # ILLEGIBLE last digit
            g4 = (4.44362E00 + 2.24905E-01 * X + 4.59308E-01 * Y) * Y * Y   # ILLEGIBLE last digit
            g5 = -4.50893E02 + 3.61004E01 * X
            g6 = (-1.46489E02 + 1.39297E01 * X) * Y
            g7 = (3.63567E-01 - 1.33686E-01 * Y - 2.80207E-02 * X) * X * X
            g8 = (-8.36798E00 + 8.40047E-01 * X + 1.77782E-01 * Y) * Y * Y
            g9 = np.exp(2.447E02 - 1.874E01 * X + 4.856E01 * Y - 3.723E00 * X * Y)
            return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, -1.0)
        if Y <= -2.5:                                            # label 50
            g1 = 4.74364E01 - 2.52946E00 * X
            g2 = (-3.40953E01 + 4.33761E00 * X) * Y
            g3 = (4.19920E-02 - 1.12842E-01 * Y + 9.09826E-05 * X) * X * X
            g4 = (-6.95452E00 + 3.95061E-01 * X - 3.33072E-01 * Y) * Y * Y
            g5 = -3.45758E02 + 6.54812E01 * X
            g6 = (-3.77086E01 + 4.97501E00 * X) * Y
            g7 = (-4.17677E00 - 1.59916E-01 * Y + 9.0358E-02 * X) * X * X
            g8 = (2.01908E00 - 8.41274E-02 * X + 2.61401E-01 * Y) * Y * Y
            g9 = np.exp(-197.0E00 + 14.6E00 * X - 41.2E00 * Y + 2.85E00 * X * Y)
            return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, +1.0)
        return _ugas1_label80(X, Y)
    if Y <= -4.0:                                                # label 60
        g1 = 4.53184E02 - 5.27482E01 * X
        g2 = (1.29609E02 - 9.91921E00 * X) * Y
        g3 = (2.07504E00 + 1.90185E-01 * Y - 2.76159E-02 * X) * X * X     # ILLEGIBLE digit
        g4 = (1.26755E01 - 4.88955E-01 * X + 4.09458E-01 * Y) * Y * Y     # ILLEGIBLE digit
        g5 = -1.15162E02 - 4.02569E00 * X
        g6 = (-8.84578E01 - 2.17376E01 * X) * Y
        g7 = (-3.8511E00 - 9.30247E-01 * Y - 2.00626E-02 * X) * X * X
        g8 = (-4.78794E01 - 4.61508E00 * X - 7.34409E00 * Y) * Y * Y
        g9 = np.exp(76.82 - 2.29 * X + 15.08 * Y - 0.4475 * X * Y)
        return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, -1.0)
    if Y <= -2.5:                                                # label 70
        g1 = 4.52289E02 - 5.50932E01 * X
        g2 = (1.18987E02 - 9.05427E00 * X) * Y
        g3 = (2.34316E00 + 1.857E-01 * Y - 3.40138E-02 * X) * X * X
        g4 = (1.13829E01 - 3.91996E-01 * X + 4.075E-01 * Y) * Y * Y
        g5 = -7.93738E02 + 1.27668E02 * X
        g6 = (-1.76755E02 + 2.93067E01 * X) * Y
        g7 = (-6.18382E00 - 7.86123E-01 * Y + 9.67472E-02 * X) * X * X
        g8 = (2.67668E01 + 1.08936E00 * X + 7.20875E00 * Y) * Y * Y      # ILLEGIBLE last digit
        g9 = np.exp(-63.33E00 + 3.33E00 * X - 16.67E00 * Y + 0.667E00 * X * Y)
        return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, +1.0)
    return _ugas1_label80(X, Y)


def _ugas1_label80(X, Y):
    g1 = 5.05519E02 - 6.60139E01 * X
    g2 = (1.20621E02 - 9.43025E00 * X) * Y
    g3 = (3.07622E00 + 1.93366E-01 * Y - 5.10125E-02 * X) * X * X
    g4 = (1.10339E01 - 4.07027E-01 * X + 3.59506E-01 * Y) * Y * Y
    g5 = -5.14505E02 + 6.91016E01 * X
    g6 = (-1.15237E02 + 8.06602E00 * X) * Y
    g7 = (-3.12671E00 - 1.13473E-01 * Y + 4.8532E-02 * X) * X * X
    g8 = (-8.75453E00 + 1.69286E-01 * X - 2.57493E-01 * Y) * Y * Y
    g9 = np.exp(-156.1E00 + 9.58E00 * X - 32.3E00 * Y + 1.64E00 * X * Y)
    return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, +1.0)


def ugas1(T, rho):
    """Viscosity (kg/(m s)) at temperature T (K) and density rho (kg/m^3), scalar."""
    if T <= 300.0:
        return 1.462E-06 * np.sqrt(T) / (1.0 + 112.0 / T)
    return ugas1_z(T, rho) * 1.058E-06 * 16.5273


def ugas2(T, rho):
    """Prandtl number at temperature T (K) and density rho (kg/m^3), scalar."""
    X = T / 1000.0
    Y = np.log10(rho / RHO0)
    if T <= 500.0:
        g1 = 7.16321E-01 + 1.1135E00 * X
        g2 = (5.58243E-06 - 7.16815E-05 * X) * Y
        g3 = (-7.72911E00 + 2.25827E-04 * Y + 1.44166E01 * X) * X * X
        g4 = (-1.47156E-07 - 2.28926E-07 * X - 2.88338E-08 * Y) * Y * Y
        g5 = -1.4099E-01 - 3.35055E-01 * X
        g6 = (-2.55975E-05 + 1.5853E-04 * X) * Y
        g7 = (6.09194E00 - 3.18345E-04 * Y - 1.32747E01 * X) * X * X
        g8 = (1.3742E-06 - 1.29479E-06 * X + 1.48302E-07 * Y) * Y * Y
        g9 = np.exp(8.636 - 3.03E01 * X)
        return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, +1.0)
    if T <= 2.0E03:
        g1 = 6.766E-01 + 5.33391E-02 * X
        g2 = (-2.01021E-02 + 4.04905E-03 * X) * X * X
        return g1 + g2
    if T <= 4.0E03:
        g1 = 5.35204E-01 + 1.64262E-01 * X
        g2 = (-6.72637E-02 + 3.42314E-02 * X) * Y
        g3 = (-3.88497E-02 - 3.16248E-03 * Y + 3.05280E-03 * X) * X * X
        g4 = (-7.81832E-03 + 1.84389E-03 * X - 3.46855E-04 * Y) * Y * Y
        return g1 + g2 + g3 + g4
    if T <= 6.5E03:                                              # label 30
        g1 = -2.39283E00 + 1.28399E00 * X
        g2 = (-7.675E-01 + 1.89502E-01 * X) * Y
        g3 = (-1.79581E-01 - 1.20286E-02 * Y + 8.30322E-03 * X) * X * X
        g4 = (-7.09301E-02 + 7.19471E-03 * X - 2.78371E-03 * Y) * Y * Y
        g5 = 3.06018E00 - 1.20461E00 * X
        g6 = (6.77677E-01 - 1.43868E-01 * X) * Y
        g7 = (1.62407E-01 + 7.85746E-03 * Y - 7.39086E-03 * X) * X * X
        g8 = (4.14157E-02 - 8.3635E-04 * X - 3.70369E-04 * Y) * Y * Y
        g9 = np.exp(-26.39E00 + 2.969E00 * X - 5.042E00 * Y - 0.112E00 * X * Y)
    elif T < 9.40E03:                                            # label 40
        g1 = 6.13473E00 - 1.54169E00 * X
        g2 = (1.08128E00 - 2.04154E-01 * X) * Y
        g3 = (1.43737E-01 + 9.91640E-03 * Y - 4.54467E-03 * X) * X * X
        g4 = (6.19987E-02 - 5.05808E-03 * X + 1.56791E-03 * Y) * Y * Y
        g5 = -5.44445E00 + 1.58459E00 * X
        g6 = (-1.10792E00 + 2.13203E-01 * X) * Y
        g7 = (-1.51000E-01 - 1.00257E-02 * Y + 4.72964E-03 * X) * X * X
        g8 = (-7.80793E-02 + 7.29918E-03 * X - 2.29357E-03 * Y) * Y * Y
        g9 = np.exp(13.39E00 - 4.258E00 * X + 2.298E00 * Y - 1.233E00 * X * Y)
    elif T <= 11.5E03:
        if Y <= -2.5:                                            # label 50
            g1 = -3.24776E01 + 8.72772E00 * X
            g2 = (-2.58872E00 + 3.59002E-01 * X) * Y
            g3 = (-7.61542E-01 + 2.10923E-02 * Y + 2.67953E-02 * X) * X * X
            g4 = (-1.9321E-01 + 8.94685E-02 * X + 5.64303E-02 * Y) * Y * Y
            g5 = 3.99935E01 - 9.68334E00 * X
            g6 = (6.78337E00 - 9.07345E-01 * X) * Y
            g7 = (7.87932E-01 - 3.99108E-03 * Y - 2.64764E-02 * X) * X * X
            g8 = (6.97742E-01 - 1.25709E-01 * X - 4.08833E-02 * Y) * Y * Y
            g9 = np.exp(105.8E00 - 11.67E00 * X + 31.67E00 * Y - (3.0 + UGAS2_D / 10.0 + 0.03) * X * Y)  # ILLEGIBLE D
        else:                                                    # label 60
            g1 = -2.80755E01 + 6.80406E00 * X
            g2 = (-2.63243E00 + 4.0185E-01 * X) * Y
            g3 = (-5.45283E-01 - 1.63614E-02 * Y + 1.45424E-02 * X) * X * X
            g4 = (2.12026E-02 - 3.62386E-03 * X + 3.50018E-03 * Y) * Y * Y
            g5 = 2.82604E01 - 6.62279E00 * X
            g6 = (2.06694E00 - 2.89135E-01 * X) * Y
            g7 = (5.26582E-01 + 1.13732E-02 * Y - 1.40944E-02 * X) * X * X
            g8 = (-1.31445E-01 + 1.50468E-02 * X - 9.13033E-03 * Y) * Y * Y
            g9 = np.exp(-35.41E00 + 2.148E00 * X - 1.481E00 * Y - 0.3704E00 * X * Y)
    elif Y <= -2.5 and T <= 13.5E03:                             # label 70
        g1 = 6.08811E01 - 9.88231E00 * X
        g2 = (9.51872E00 - 9.95583E-01 * X) * Y
        g3 = (5.48699E-01 + 2.67619E-02 * Y - 1.03794E-02 * X) * X * X
        g4 = (5.0199E-01 - 2.55257E-02 * X + 8.45834E-03 * Y) * Y * Y
        g5 = -7.1667E01 + 1.2239E01 * X
        g6 = (-1.09959E01 + 1.23865E00 * X) * Y
        g7 = (-7.0869E-01 - 3.61494E-02 * Y + 1.38445E-02 * X) * X * X
        g8 = (-3.64368E-01 + 1.89712E-02 * X + 4.04684E-03 * Y) * Y * Y
        g9 = np.exp(-71.89E00 + 2.248E00 * X + 0.4746E00 * Y - 0.9469E00 * X * Y)
    elif Y <= -2.5:                                              # label 80
        g1 = 2.99485E01 - 4.12112E00 * X
        g2 = (5.92879E00 - 5.27093E-01 * X) * Y
        g3 = (1.93397E-01 + 1.19371E-02 * Y - 3.08939E-03 * X) * X * X
        g4 = (4.09472E-01 - 1.78772E-02 * X + 9.49505E-03 * Y) * Y * Y
        g5 = -2.66557E01 + 3.05342E00 * X
        g6 = (-(UGAS2_B + 0.53775) + (8.0 + UGAS2_C / 10.0 + 0.08359) * 1e-1 * X) * Y   # ILLEGIBLE B, C
        g7 = (-9.53141E-02 - 1.98247E-02 * Y + 4.69853E-04 * X) * X * X
        g8 = (-7.62232E-01 + 4.34126E-02 * X - 5.10053E-03 * Y) * Y * Y
        g9 = np.exp(-540.2E00 + 34.3E00 * X - 146.4E00 * Y + 9.148E00 * X * Y)
    else:                                                        # label 90
        g1 = -3.18666E00 + 8.08818E-01 * X
        g2 = (-4.00164E-01 + 3.59959E-02 * X) * Y
        g3 = (-6.06519E-02 - 1.04205E-03 * Y + (1.0 + UGAS2_E / 10.0 + 0.05243) * 1e-3 * X) * X * X   # ILLEGIBLE E
        g4 = (1.6658E-02 - 4.36487E-03 * X - 1.86593E-03 * Y) * Y * Y
        g5 = 2.68501E00 - 4.32123E-01 * X
        g6 = (1.36103E-01 + 2.5886E-02 * X) * Y
        g7 = (2.32842E-02 - 1.82391E-03 * Y - 4.09433E-04 * X) * X * X
        g8 = (-5.37705E-02 + 1.0074E-02 * X + 2.05852E-03 * Y) * Y * Y
        g9 = np.exp(-31.16E00 + 1.633E00 * X + 2.395E00 * Y - 0.8707E00 * X * Y)
    return _blend(g1, g2, g3, g4, g5, g6, g7, g8, g9, +1.0)


def check_continuity():
    """Relative jumps across the branch junctions, for each candidate illegible digit."""
    import itertools
    global UGAS1_A, UGAS2_B, UGAS2_C, UGAS2_D, UGAS2_E
    eps = 1e-6
    def jump(f, T0, Y0, along):
        r0 = RHO0 * 10**Y0
        if along == "T":
            a, b = f(T0 * (1 - eps), r0), f(T0 * (1 + eps), r0)
        else:
            a, b = f(T0, RHO0 * 10**(Y0 - eps)), f(T0, RHO0 * 10**(Y0 + eps))
        return abs(b / a - 1)
    res = {}
    # A: UGAS1 label 20 vs 30 across Y = -2.5, T in (5500, 10500)
    for A in range(10):
        UGAS1_A = float(A)
        res[("A", A)] = max(jump(ugas1, T, -2.5, "Y") for T in np.linspace(5600, 10400, 13))
    # D: UGAS2 label 50 vs 60 across Y = -2.5, T in (9400, 11500)
    for D in range(10):
        UGAS2_D = float(D)
        res[("D", D)] = max(jump(ugas2, T, -2.5, "Y") for T in np.linspace(9500, 11400, 9))
    # B, C: UGAS2 label 80 (T > 13500, Y <= -2.5) vs 70 at T = 13500 and vs 90 at Y = -2.5
    for B, C in itertools.product(range(10), range(10)):
        UGAS2_B, UGAS2_C = float(B), float(C)
        res[("BC", B, C)] = max([jump(ugas2, 13.5e3, Y, "T") for Y in np.linspace(-4.9, -2.6, 8)]
                                + [jump(ugas2, T, -2.5, "Y") for T in np.linspace(13600, 15000, 6)])
    # E: UGAS2 label 90 vs 60 at T = 11500 (Y > -2.5) and vs 80 at Y = -2.5
    for E in range(10):
        UGAS2_E = float(E)
        res[("E", E)] = max(jump(ugas2, 11.5e3, Y, "T") for Y in np.linspace(-2.4, 0.9, 8))
    return res
