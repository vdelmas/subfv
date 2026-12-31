#!/usr/bin/env python3
"""Exact Riemann solver for the 1D shallow-water equations (Toro 2001, ch. 5),
wet and dry beds; compares subfvswe *_final_*.dat files with it.
usage: exact_swe.py hL uL hR uR x0 t g prefix [plot.png]"""
import sys, glob, numpy as np

def exact(hL, uL, hR, uR, g, S):
    cL, cR = np.sqrt(g * hL), np.sqrt(g * hR)
    h, u = np.zeros_like(S), np.zeros_like(S)
    def fan_left(s): return (uL + 2 * cL + 2 * s) / 3, ((uL + 2 * cL - s) / 3) ** 2 / g
    def fan_right(s): return (uR - 2 * cR + 2 * s) / 3, ((-uR + 2 * cR + s) / 3) ** 2 / g
    if hL > 0 and hR > 0 and uR - uL < 2 * (cL + cR):
        f = lambda hh, hK, cK: 2 * (np.sqrt(g * hh) - cK) if hh <= hK else (hh - hK) * np.sqrt(0.5 * g * (hh + hK) / (hh * hK))
        df = lambda hh, hK: np.sqrt(g / hh) if hh <= hK else (lambda gK: gK - g * (hh - hK) / (4 * hh * hh * gK))(np.sqrt(0.5 * g * (hh + hK) / (hh * hK)))
        hs = (0.5 * (cL + cR) - 0.25 * (uR - uL)) ** 2 / g
        for _ in range(100):
            F = f(hs, hL, cL) + f(hs, hR, cR) + uR - uL
            hn = max(hs - F / (df(hs, hL) + df(hs, hR)), 1e-12)
            if abs(hn - hs) < 1e-14 * hs: hs = hn; break
            hs = hn
        us = 0.5 * (uL + uR) + 0.5 * (f(hs, hR, cR) - f(hs, hL, cL))
        cs = np.sqrt(g * hs)
        for i, s in enumerate(S):
            if s <= us:
                if hs > hL:
                    sl = uL - cL * np.sqrt(0.5 * (hs + hL) * hs / hL ** 2)
                    u[i], h[i] = (uL, hL) if s < sl else (us, hs)
                else:
                    if s < uL - cL: u[i], h[i] = uL, hL
                    elif s > us - cs: u[i], h[i] = us, hs
                    else: u[i], h[i] = fan_left(s)
            else:
                if hs > hR:
                    sr = uR + cR * np.sqrt(0.5 * (hs + hR) * hs / hR ** 2)
                    u[i], h[i] = (uR, hR) if s > sr else (us, hs)
                else:
                    if s > uR + cR: u[i], h[i] = uR, hR
                    elif s < us + cs: u[i], h[i] = us, hs
                    else: u[i], h[i] = fan_right(s)
        return h, u
    for i, s in enumerate(S):
        if hR == 0:        # dry bed on the right
            if s < uL - cL: u[i], h[i] = uL, hL
            elif s < uL + 2 * cL: u[i], h[i] = fan_left(s)
        elif hL == 0:      # dry bed on the left
            if s > uR + cR: u[i], h[i] = uR, hR
            elif s > uR - 2 * cR: u[i], h[i] = fan_right(s)
        else:              # dry region created in the middle
            if s < uL - cL: u[i], h[i] = uL, hL
            elif s < uL + 2 * cL: u[i], h[i] = fan_left(s)
            elif s < uR - 2 * cR: pass
            elif s < uR + cR: u[i], h[i] = fan_right(s)
            else: u[i], h[i] = uR, hR
    return h, u

if __name__ == "__main__":
    hL, uL, hR, uR, x0, t, g = map(float, sys.argv[1:8])
    d = np.vstack([np.loadtxt(f, ndmin=2) for f in sorted(glob.glob(sys.argv[8] + "_final_*.dat"))])
    x, h = d[:, 0], d[:, 2]
    u = d[:, 3]
    he, ue = exact(hL, uL, hR, uR, g, (x - x0) / t)
    l1h = np.mean(np.abs(h - he)) / max(hL, hR)
    print("cells %d  L1(h)/hmax = %.4e  max|h-he| = %.3e  L1(u) = %.4e  hmin = %.3e"
          % (len(x), l1h, np.abs(h - he).max(), np.mean(np.abs(u - ue)), h.min()))
    if len(sys.argv) > 9:
        xs = np.linspace(0, 50, 2001)
        hx, ux = exact(hL, uL, hR, uR, g, (xs - x0) / t)
        o = np.argsort(x)
        np.savetxt(sys.argv[9] + ".num", np.c_[x[o], h[o], u[o]])
        np.savetxt(sys.argv[9] + ".ex", np.c_[xs, hx, ux])
