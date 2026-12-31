#!/usr/bin/env python3
"""Peau (medit, paroi) + sphere (ref 1 d un out.mesh mmg) -> msh2 a deux surfaces discretes.
Usage : python3 build_surf.py skin.mesh sphere_src.mesh out.msh"""
import sys, numpy as np
def rd(fn):
    t=open(fn).read().split(); i=t.index('Vertices'); n=int(t[i+1]); V=np.array(t[i+2:i+2+4*n],float).reshape(n,4)[:,:3]
    j=t.index('Triangles'); m=int(t[j+1]); T=np.array(t[j+2:j+2+4*m],int).reshape(m,4)
    return V,T
Vs,Ts=rd(sys.argv[1]); Vo,To=rd(sys.argv[2])
Ts=Ts[:,:3]-1; To=To[To[:,3]==1,:3]-1
u=np.unique(To); g=-np.ones(len(Vo),int); g[u]=np.arange(len(u)); To=g[To]; Vo=Vo[u]
for nm,T in (('peau',Ts),('sphere',To)):
    e=np.sort(np.r_[T[:,[0,1]],T[:,[1,2]],T[:,[2,0]]],1); _,c=np.unique(e,axis=0,return_counts=True)
    print(nm,len(T),'triangles, aretes non partagees par 2 :',(c!=2).sum())
V=np.r_[Vs,Vo]; To=To+len(Vs)
with open(sys.argv[3],'w') as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n2\n2 1 "side_surf"\n2 2 "wall_surf"\n$EndPhysicalNames\n')
    f.write('$Nodes\n%d\n'%len(V)); np.savetxt(f,np.c_[np.arange(1,len(V)+1),V],fmt='%d %.17g %.17g %.17g'); f.write('$EndNodes\n')
    f.write('$Elements\n%d\n'%(len(Ts)+len(To))); k=0
    for T,r in ((Ts,2),(To,1)):
        np.savetxt(f,np.c_[np.arange(k+1,k+len(T)+1),np.full(len(T),2),np.full(len(T),2),np.full(len(T),r),np.full(len(T),r),T+1],fmt='%d'); k+=len(T)
    f.write('$EndElements\n')
