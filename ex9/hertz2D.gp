# -----------------------------------------------------------------------------
# 2D (plane strain) Hertz line contact: contact pressure and surface
# displacement, FEM vs analytical.  Adapted from the 3D (sphere) gnuplot script.
#
# All parameters (R, E, nu, force, ...) come from <prefix>_params.gp, written by
#   python hertz_pressure.py --results ... --array StressYY --force force.txt \
#          --disp-results hertz2D_disp.pvd --disp-array <name> --dump hertz
# which reads them from hertz2D_test.geo / Hertz2D.cxx and the simulation output,
# so nothing is hardcoded here.
#
# usage:   gnuplot hertz2D.gp
#          gnuplot -e "prefix='run1'" hertz2D.gp
# -----------------------------------------------------------------------------
if (!exists("prefix")) prefix = "hertz"
load prefix."_params.gp"
pi = 4 * atan(1)

# ---- effective modulus (same formula as the 3D script) -----------------------
iE1 = (1 - nu1 * nu1) / E1
iE2 = (1 - nu2 * nu2) / E2
iE  = iE1 + iE2
Es  = 1 / iE

# ---- Hertz line contact -------------------------------------------------------
# 3D: a = sqrt(R*delta), F = 4 Es a^3 /(3R).  In 2D the approach delta is only
# defined relative to a datum depth (log divergence), so `a` is obtained from
# the (measured) force per unit thickness Fp instead:
a  = sqrt(4 * Fp * R / (pi * Es))
p0 = 2 * Fp / (pi * a)            # = Es * a / (2 R)
print sprintf("a = %g (a/R = %g)   p0 = %g   Es = %g", a, a/R, p0, Es)

p(x) = abs(x) < a ? p0 * sqrt(1 - x * x / (a * a)) : 0

# ---- surface displacement, relative to the centre (x = 0) -------------------
# inside the contact : u_tot(x) - u_tot(0) = -x^2 / (2R)
# outside            : u_tot(x) - u_tot(0) = -a^2/(2R) - G(x)/R
# (u_tot = approach of both bodies; for identical materials each body takes
#  `share_found` = 1/2).  Independent of the datum depth.  Downward positive.
G(x)   = (x * x - a * a) / 2 - 0.5 * x * sqrt(x * x - a * a) \
         + 0.5 * a * a * log((x + sqrt(x * x - a * a)) / a)
du_tot(x) = abs(x) < a ? -x * x / (2 * R) : -a * a / (2 * R) - G(abs(x)) / R
du(x)  = share_found * du_tot(x)

# ---- output -----------------------------------------------------------------------
if (strstrt(GPVAL_TERMINALS, "pngcairo") > 0) {
  set terminal pngcairo size 1200,480
} else {
  set terminal png size 1200,480
}
set output prefix."_hertz2D.png"
set grid
set multiplot layout 1,2

# ---- pressure (sigma_yy at the top face of the foundation) -------------------
set title sprintf("Contact pressure (t = %g, a/R = %.3f)", t_plot, a/R)
set xlabel "x"
set ylabel "stress yy (Pa)"
set arrow 1 from a, graph 0 to a, graph 1 nohead dt 2 lc rgb "grey40"
if (r_tm < 1.6 * a) set arrow 2 from r_tm, graph 0 to r_tm, graph 1 nohead dt 3 lc rgb "red"
plot [0 : 1.6 * a] -p(x) w l lw 2 t "Hertz", \
     pfile u 1:2 w p pt 7 ps 0.6 t "FEM (nodes)"
unset arrow 1
if (r_tm < 1.6 * a) unset arrow 2

# ---- displacement (only if a displacement file was given) -------------------
if (ufile ne "none") {
  stats ufile u 2 every ::0::0 nooutput
  u0 = STATS_min                      # u_y at x = 0
  set title "Surface displacement of the foundation, u(x) - u(0)"
  set ylabel "downward displacement relative to x = 0"
  set arrow 1 from a, graph 0 to a, graph 1 nohead dt 2 lc rgb "grey40"
  plot [0 : 3 * a] du(x) w l lw 2 t "Hertz (half of the total approach)", \
       ufile u 1:(-($2 - u0)) w p pt 7 ps 0.6 t "FEM"
  unset arrow 1
}
unset multiplot
set output
print "written ".prefix."_hertz2D.png"
