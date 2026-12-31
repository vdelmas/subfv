import sys, time, numpy as np, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.option.setNumber("General.NumThreads", 8)
gmsh.open(sys.argv[1]); t0 = time.time()
def stat(lab):
    e, _ = gmsh.model.mesh.getElementsByType(4); q = gmsh.model.mesh.getElementQualities(e, "minSICN")
    print("%s : %d tetras, qualite min %.3g, < 1e-3 : %d, < 0,01 : %d, <= 0 : %d" % (lab, len(e), q.min(), (q < 1e-3).sum(), (q < 1e-2).sum(), (q <= 0).sum()), flush=True); return q
stat("avant")
gmsh.model.mesh.optimize("", force=True, niter=3); print("optimisation gmsh : %.0f s" % (time.time() - t0), flush=True)
q = stat("apres")
gmsh.write(sys.argv[2]); gmsh.finalize()
