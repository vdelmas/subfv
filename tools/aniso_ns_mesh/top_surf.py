#!/usr/bin/env python3
"""Surface haute de la couche (ref 2) + sphere (ref 1 d un out.mesh mmg) -> msh2 discret pour vol.geo.
Usage : python3 top_surf.py bl_layer.npz sphere_src.mesh out.msh"""
import sys, numpy as np
d = np.load(sys.argv[1]); X = d['X']; Tt = d['Ttop']
u = np.unique(Tt); g = -np.ones(len(X), int); g[u] = np.arange(len(u)); Tt = g[Tt]; Vt = X[u]
t = open(sys.argv[2]).read().split(); i = t.index('Vertices'); n = int(t[i+1]); Vo = np.array(t[i+2:i+2+4*n], float).reshape(n,4)[:,:3]
j = t.index('Triangles'); m = int(t[j+1]); To = np.array(t[j+2:j+2+4*m], int).reshape(m,4); To = To[To[:,3]==1,:3]-1
u = np.unique(To); g = -np.ones(n, int); g[u] = np.arange(len(u)); To = g[To] + len(Vt); V = np.r_[Vt, Vo[u]]
with open(sys.argv[3],'w') as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n2 1 "side_surf"\n2 2 "wall_surf"\n$EndPhysicalNames\n')
    f.write('$Nodes\n%d\n'%len(V)); np.savetxt(f,np.c_[np.arange(1,len(V)+1),V],fmt='%d %.17g %.17g %.17g'); f.write('$EndNodes\n')
    f.write('$Elements\n%d\n'%(len(Tt)+len(To))); k=0
    for T,r in ((Tt,2),(To,1)):
        np.savetxt(f,np.c_[np.arange(k+1,k+len(T)+1),np.full(len(T),2),np.full(len(T),2),np.full(len(T),r),np.full(len(T),r),T+1],fmt='%d'); k+=len(T)
    f.write('$EndElements\n')
print('surface haute %d triangles, sphere %d' % (len(Tt), len(To)))
