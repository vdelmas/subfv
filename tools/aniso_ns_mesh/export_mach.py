#!/usr/bin/env python3
"""Comme test/ard/export_solution.py, plus le Mach du VTU (vitesse du son de la loi d etat du solveur).
Usage : python3 export_mach.py <output_N.pvtu> <sortie.npz>"""
import os, re, sys
import numpy as np
sys.path.insert(0, "/run/media/delmasv/scratch/Codes/subfv/subfv/test/ard")
import make_size_field as msf
pvtu, out = sys.argv[1], sys.argv[2]
P, C, rho, vel, p = msf.read_pvtu(pvtu)
d = os.path.dirname(os.path.abspath(pvtu)); mach = []; temp = []
for pc in re.findall(r"<Piece\s+Source=['\"]([^'\"]+)['\"]", open(pvtu).read()):
    fn = os.path.join(d, pc); txt = open(fn).read()
    offs = msf.data_array(txt, "offsets", fn).astype(np.int64); nv = np.diff(np.concatenate([[0], offs]))
    mach.append(msf.data_array(txt, "Mach", fn)[nv == 4]); temp.append(msf.data_array(txt, "Temperature", fn)[nv == 4])
mach = np.concatenate(mach); temp = np.concatenate(temp)
assert len(mach) == len(rho), (len(mach), len(rho))
np.savez_compressed(out, P=P, C=C.astype(np.int32), rho=rho, vel=vel, p=p, mach=mach, temp=temp)
print("ok", len(rho), "mailles ; Mach min/max %.3g %.3g ; T min/max %.0f %.0f" % (mach.min(), mach.max(), temp.min(), temp.max()))
