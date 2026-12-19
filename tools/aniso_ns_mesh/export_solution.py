#!/usr/bin/env python3
"""Exporte une solution subfvns parallele (.pvtu) en un .npz compact : noeuds fusionnes,
tetras, et par maille rho, vitesse, p. Utilise read_pvtu de ../prex/make_size_field.py.
Usage : python3 export_solution.py <output_N.pvtu> <sortie.npz> [chemin de make_size_field.py]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[3])) if len(sys.argv) > 3
                else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "prex"))
import make_size_field as msf  # noqa: E402

P, C, rho, vel, p = msf.read_pvtu(sys.argv[1])
np.savez_compressed(sys.argv[2], P=P, C=C.astype(np.int32), rho=rho, vel=vel, p=p)
