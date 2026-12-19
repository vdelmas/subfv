#!/usr/bin/env python3
"""Etirement des tetras l_max^3/(6 sqrt2 V) (1 = regulier) dans la boite du choc ARD.
Usage : python3 stretch.py maillage.mesh [xmin xmax ymax zmin zmax]  (defaut 0.28 0.40 0.3 0.6 1.2)"""
import sys, numpy as np
t = open(sys.argv[1]).read().split()
i = t.index('Vertices'); n = int(t[i+1]); V = np.array(t[i+2:i+2+4*n], float).reshape(n, 4)[:, :3]
j = t.index('Tetrahedra'); m = int(t[j+1]); T = np.array(t[j+2:j+2+5*m], int).reshape(m, 5)[:, :4] - 1
b = [float(x) for x in sys.argv[2:7]] if len(sys.argv) > 6 else [0.28, 0.40, 0.3, 0.6, 1.2]
c = V[T].mean(1); k = (c[:, 0] > b[0]) & (c[:, 0] < b[1]) & (np.abs(c[:, 1]) < b[2]) & (c[:, 2] > b[3]) & (c[:, 2] < b[4])
X = V[T[k]]; vol = np.abs(np.einsum('ij,ij->i', X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
L = np.max([np.linalg.norm(X[:, a] - X[:, b_], axis=1) for a in range(4) for b_ in range(a + 1, 4)], 0)
s = L**3 / (6 * np.sqrt(2) * vol); e = np.sort([np.linalg.norm(X[:, a] - X[:, b_], axis=1) for a in range(4) for b_ in range(a + 1, 4)], 0)
print('%s : %d tetras, boite %d ; etirement med %.1f p90 %.1f ; arete min med %.4f max med %.4f' % (sys.argv[1], m, k.sum(), np.median(s), np.percentile(s, 90), np.median(e[0]), np.median(e[-1])))
