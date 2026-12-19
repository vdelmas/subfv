#!/usr/bin/env python3
"""Peau ARD depuis un .mesh gmsh (save_all) : triangles + aretes CAO de paroi (coutures comprises),
ecrites en RequiredEdges/Ridges + RequiredVertices aux extremites, pour que mmgs les conserve.
Usage : python3 extract_skin.py cad2d_all.mesh skin.mesh"""
import sys, numpy as np
t=open(sys.argv[1]).read().split(); i=t.index('Vertices'); n=int(t[i+1]); V=np.array(t[i+2:i+2+4*n],float).reshape(n,4)[:,:3]
j=t.index('Edges'); m=int(t[j+1]); E=np.array(t[j+2:j+2+3*m],int).reshape(m,3)[:,:2]
k=t.index('Triangles'); mt=int(t[k+1]); T=np.array(t[k+2:k+2+4*mt],int).reshape(mt,4)[:,:3]
O=np.array([-0.96,0,0.35])
T=T[np.linalg.norm(V[T-1].mean(1)-O,axis=1)<3]; E=E[np.linalg.norm(V[E-1].mean(1)-O,axis=1)<3]
u=np.unique(T); g=np.zeros(n+1,int); g[u]=np.arange(1,len(u)+1); T=g[T]; E=g[E]; assert (E>0).all()
deg=np.bincount(E.ravel(),minlength=len(u)+1); cor=np.where((deg>0)&(deg!=2))[0]
a=np.deg2rad(20.0); R=np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]])@np.diag([-1.,-1.,1.])
L=V[u-1]@R; pole=np.where(np.hypot(L[:,1],L[:,2])<1e-9)[0]+1; print('poles',pole,L[pole-1,0]); cor=np.unique(np.r_[cor,pole])
with open(sys.argv[2],'w') as f:
    f.write('MeshVersionFormatted 2\nDimension 3\nVertices\n%d\n'%len(u)); np.savetxt(f,np.c_[V[u-1],np.zeros(len(u))],fmt='%.17g %.17g %.17g %d')
    f.write('Triangles\n%d\n'%len(T)); np.savetxt(f,np.c_[T,np.zeros(len(T))],fmt='%d')
    f.write('Edges\n%d\n'%len(E)); np.savetxt(f,np.c_[E,np.ones(len(E))],fmt='%d')
    f.write('Ridges\n%d\n'%len(E)); np.savetxt(f,np.arange(1,len(E)+1),fmt='%d')
    th=np.arctan2(L[:,2],L[:,1]); dth=np.abs(np.angle(np.exp(1j*(th[E[:,0]-1]-th[E[:,1]-1])))); seam=np.where(dth<1e-6)[0]+1
    print('aretes de couture requises :',len(seam))
    f.write('RequiredEdges\n%d\n'%len(seam)); np.savetxt(f,seam,fmt='%d')
    f.write('Corners\n%d\n'%len(cor)); np.savetxt(f,cor,fmt='%d')
    f.write('RequiredVertices\n%d\n'%len(cor)); np.savetxt(f,cor,fmt='%d')
    f.write('End\n')
print('peau : %d noeuds %d triangles %d aretes CAO %d coins'%(len(u),len(T),len(E),len(cor)))
