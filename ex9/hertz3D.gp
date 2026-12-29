# -----------------------------------------------------------------------------
# 3D Hertz sphere-on-plane contact: contact pressure and surface displacement,
# FEM vs analytical.  Based on the original gnuplot script, with the parameters
# read from <prefix>_params.gp instead of being hardcoded.
#
# <prefix>_params.gp and the FEM profile files are written by
#   python hertz_pressure.py --results out/ResultsAtNodes.pvd --array StressYY \
#          --force out/force.txt --disp-results out/hertz3D_disp.pvd \
#          --disp-array <name> --dump hertz3d
# (it reads R, E, nu, ... from hertz3D_test.geo / Hertz3D.cxx).
#
# usage:   gnuplot -e "prefix='hertz3d'" hertz3D.gp
# -----------------------------------------------------------------------------
if (!exists("prefix")) prefix = "hertz"
load prefix."_params.gp"
pi = 4 * atan(1)

# ---- effective modulus ------------------------------------------------------------
iE1 = (1 - nu1 * nu1) / E1
iE2 = (1 - nu2 * nu2) / E2
iE  = iE1 + iE2
Es  = 1 / iE

# ---- Hertz, same indentation (original script): a = sqrt(R delta) ----------------
# delta = u - gap, the imposed approach.  Differs from the FEM by the bulk
# compliance of the finite bodies (clamped base, finite height).
a_d = sqrt(R * delta)
F_d = 4 * Es / (3 * R) * a_d * a_d * a_d
p0_d = 3 * F_d / (2 * pi * a_d * a_d)

# ---- Hertz, same force: a and p0 from the FEM total force Fp -------------------
# Isolates the shape of the profile from the compliance of the model.
a  = (3 * Fp * R / (4 * Es)) ** (1.0 / 3.0)
p0 = 3 * Fp / (2 * pi * a * a)
print sprintf("same force      : a/R = %g   p0 = %g   (F = %g)", a / R, p0, Fp)
print sprintf("same indentation: a/R = %g   p0 = %g   (F = %g)", a_d / R, p0_d, F_d)

p(x)   = abs(x) < a   ? p0   * sqrt(1 - x * x / (a * a))     : 0
pd(x)  = abs(x) < a_d ? p0_d * sqrt(1 - x * x / (a_d * a_d)) : 0

# ---- surface displacement, relative to the centre (r = 0) ----------------------
# Original script: u1 = delta - r^2/(2R) inside, u2(r) outside (total approach of
# both bodies).  With delta = a^2/R (Hertz) and subtracting u(0) = delta:
#   inside : -r^2/(2R)          outside : u2(r) - a^2/R
# For identical materials each body takes `share_found` = 1/2.  Downward positive.
u2(r)    = 1 / (pi * R) * ((2 * a * a - r * r) * asin(a / r) + a * sqrt(r * r - a * a))
du_tot(r) = abs(r) < a ? -r * r / (2 * R) : u2(abs(r)) - a * a / R
du(r)    = share_found * du_tot(r)

# ---- output -----------------------------------------------------------------------------
if (strstrt(GPVAL_TERMINALS, "pngcairo") > 0) {
  set terminal pngcairo size 1200,480
} else {
  set terminal png size 1200,480
}
set output prefix."_hertz3D.png"
set grid
set multiplot layout 1,2
set key bottom right

# ---- pressure (sigma_yy on the top face of the foundation) ------------------------
set title sprintf("Contact pressure (t = %g, a/R = %.3f)", t_plot, a / R)
set xlabel "r = sqrt(x^2 + z^2)"
set ylabel "stress yy (Pa)"
set arrow 1 from a, graph 0 to a, graph 1 nohead dt 2 lc rgb "grey40"
if (r_tm < 1.6 * a) set arrow 2 from r_tm, graph 0 to r_tm, graph 1 nohead dt 3 lc rgb "red"
#plot [0 : 1.6 * a] -p(x)  w l lw 2 t "Hertz, same force", \
#     -pd(x) w l lw 2 dt 2 t "Hertz, same indentation", \
#     pfile u 1:2 w p pt 7 ps 0.5 t "FEM (nodes)"

plot [0 : 1.6 * a] -p(x)  w l lw 2 t "Hertz, same force", \
    pfile u 1:2 w p pt 7 ps 0.5 t "FEM (nodes)"
unset arrow 1
if (r_tm < 1.6 * a) unset arrow 2

# ---- displacement (only if a displacement file was given) ------------------------------
if (ufile ne "none") {
  stats ufile u 2 every ::0::0 nooutput
  u0 = STATS_min                      # u_y at r = 0 (first row, sorted by r)
  set key bottom left
  set title "Surface displacement of the foundation, u(r)"
  set ylabel "downward displacement"
  set arrow 1 from a, graph 0 to a, graph 1 nohead dt 2 lc rgb "grey40"
  plot [0 : 3 * a] (-du(x) + u0) w l lw 2 t "Hertz", \
       ufile u 1:(($2 - 0)) w p pt 7 ps 0.5 t "FEM"
  unset arrow 1
}
unset multiplot
set output
print "written ".prefix."_hertz3D.png"
