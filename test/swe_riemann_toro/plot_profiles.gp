# h profiles of Toro tests 1-5 (quad and tri) against the exact solution
set terminal pngcairo enhanced font "Times,14" size 1500,900
set output "outputs/toro_h_profiles.png"
set multiplot layout 2,3
set xlabel "x (m)"; set ylabel "h (m)"; set key top right font ",11"
set style line 1 lc rgb "#000000" lw 2
set style line 2 lc rgb "#E69F00" pt 7 ps 0.35
set style line 3 lc rgb "#0072B2" pt 6 ps 0.35
do for [t=1:5] {
  set title sprintf("Toro test %d, t_{end}", t)
  plot sprintf("outputs/test%d_quad/profile.ex", t) u 1:2 w l ls 1 t "exact", \
       sprintf("outputs/test%d_quad/profile.num", t) u 1:2 w p ls 2 t "subfvswe quads", \
       sprintf("outputs/test%d_tri/profile.num", t) u 1:2 w p ls 3 t "subfvswe triangles"
}
unset multiplot
