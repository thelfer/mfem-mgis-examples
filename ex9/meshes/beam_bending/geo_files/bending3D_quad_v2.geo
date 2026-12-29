// -----------------------------------------------------------------------------
// Parameters 
// -----------------------------------------------------------------------------
factor = 1.0;

// Poutre
length = 2.0 * factor;
width  = 0.1 * factor;
hpo    = 0.55 * factor;

// Premier corps (en haut a gauche)
dxB = 0.25 * length;
dyB = 6.0 * width;
hpb = 0.05 * length;

// Deuxieme corps (en bas a droite)
diam   = 0.3 * length;
hcb    = 2.0 * width;
dpb    = 1.0 * length;
radius = diam / 2.0;

// Separate density controls for Beam and Void
If (!Exists(ref_beam))
  ref_beam = 3.0; // Higher = finer beam mesh
EndIf
If (!Exists(ref_void))
  ref_void = 0.25; // Lower = coarser void mesh (e.g., 4x coarser vertically)
EndIf
If (!Exists(prog_void))
  prog_void = 1.0; // Progression of void layers in the lower body (1.0 = uniform)
EndIf
// --- NEW: upper-body (void 1) controls --------------------------------------
If (!Exists(phi_end))
  phi_end = 60.0; // [deg] where the arc of the upper body is cut. 90 = original (cusp!)
EndIf
// --- Number of elements stacked across the third medium ---------------------------
// n_layers1 / n_layers2 = layers in void 1 (upper body) / void 2 (lower body).
//   >= 1 : use exactly this number of layers in every column
//   0    : automatic, so that (height at the contact zone)/(column width) = gap_aspect
// Keep (height)/(width) <= ~3-4: the regularization acts per element, and a tall thin
// element is regularized much less along its short direction (see printed aspect ratios).
If (!Exists(n_layers1))
  n_layers1 = 5;
EndIf
If (!Exists(n_layers2))
  n_layers2 = 5;
EndIf
// Lower body (void 2): the dome is cut at angle phi_end2 from its top (90 = original: tangent
// to the walls, zero-angle cusps at points 103/104). Only used when BOOL01 is true.
If (!Exists(phi_end2))
  phi_end2 = 90.0;
EndIf
If (!Exists(gap_aspect))
  gap_aspect = 1.0;
EndIf

lc_beam = (0.01 / ref_beam) * length;
lc_void = (0.01 / ref_void) * length;

BOOL01 = (diam + dpb >= length);

// Void-1 geometry: the upper body is a circular arc, centre (-pcer, ybod), radius R_arc.
// The original arc runs up to its right-most point (x = dxB) where it is TANGENT to the
// vertical wall -> zero-angle cusp. Here the arc (and the wall) are cut at inclination phi_end.
pcer  = ((dyB*dyB) - (dxB*dxB)) / (2.0 * dxB);
R_arc = dxB + pcer;
dxW   = -pcer + R_arc * Sin(phi_end * Pi / 180.0);   // x of the right wall of void 1

// -----------------------------------------------------------------------------
// Structured Mesh Element Counts (Exact matching required for Transfinite)
// -----------------------------------------------------------------------------
CUT2 = (BOOL01 && (phi_end2 < 89.9));
cx2 = length - radius;                       // dome centre x (BOOL01 layout)
xs2 = radius * Sin(phi_end2 * Pi / 180.0);   // half width of the meshed part of the dome
xl2 = cx2 - xs2;
xr2 = cx2 + xs2;
n_x1 = Ceil(dxW / lc_beam);
n_x2 = Ceil((dpb - dxW) / lc_beam);
n_x3 = Ceil(diam / lc_beam);
n_x4 = Ceil((length - dpb - diam) / lc_beam);

n_beam_y  = Ceil(width / lc_beam);
hx1 = dxW / n_x1;   // column width in void 1 (= beam-top element size)
If (n_layers1 >= 1)
  n_void1_y = Floor(n_layers1);
Else
  n_void1_y = Max(2, Ceil(hpb / (gap_aspect * hx1)));
EndIf
If (CUT2)
  nc2 = Ceil((xr2 - xl2) / lc_beam);   // columns in void 2
  hx2 = (xr2 - xl2) / nc2;
Else
  hx2 = diam / n_x3;  // column width in void 2
EndIf
g2  = hpo - (hcb + radius);   // initial gap at the top of the lower body
If (n_layers2 >= 1)
  n_void2_y = Floor(n_layers2);
Else
  n_void2_y = Max(2, Ceil(g2 / (gap_aspect * hx2)));
EndIf
// --- First guess for the Faltus2026 PenalizationCoefficient alpha (absolute, in Pa) -------------
//   alpha = n_eff * K3M * |ln Jc| / (18 * Jc^2),     K3M = gamma_3m * K_solid
//   n_eff = (initial gap) / min(column width, layer height)  [~ elements across the gap]
//   Jc    = squash (J) the third medium reaches in the contact zone, Jc ~ K3M*|ln Jc| / p_contact
// For Jc = 0.05 this is 67*n_eff*K3M, i.e. exactly the C-shape table of arXiv 2603.13063
// (3/9/15/21 elements -> 200/600/1000/1400 Pa with K3M = 1 Pa).
//   p_contact : typical contact pressure [Pa] (reaction force / contact area, or void stress in a
//               coarse run). 0 = no information -> Jc = 0.05 is assumed.
If (!Exists(gamma_3m))
  gamma_3m = 5e-7;
EndIf
If (!Exists(K_solid))
  K_solid = 200e9;     // the Ks used in the .cxx
EndIf
If (!Exists(p_contact))
  p_contact = 0;
EndIf
K3M = gamma_3m * K_solid;
Jc = 0.05;
If (p_contact > 0)
  For it In {1:40}
    Jc = Min(0.5, K3M * (-Log(Jc)) / p_contact);
  EndFor
EndIf
Lc = -Log(Jc);
alpha_factor = K3M * Lc / (18 * Jc * Jc);
n_eff1 = Max(n_void1_y, hpb / hx1);
n_eff2 = Max(n_void2_y, g2 / hx2);
Printf("void1: %g layers, width %g, initial gap at x=0 %g -> aspect (height/width) %g", n_void1_y, hx1, hpb, hpb/(n_void1_y*hx1));
Printf("void2: %g layers, width %g, initial gap at top %g -> aspect (height/width) %g", n_void2_y, hx2, g2, g2/(n_void2_y*hx2));

// -----------------------------------------------------------------------------
// Points Construction
// -----------------------------------------------------------------------------
Point(1) = {0, hpo, 0, lc_beam};
Point(2) = {length, hpo, 0, lc_beam};
Point(3) = {length, hpo+width, 0, lc_beam};
Point(4) = {0, hpo+width, 0, lc_beam};
Point(6) = {dxW, hpo+width, 0, lc_beam};

If (CUT2)
    Point(5) = {xl2, hpo, 0, lc_beam};
    Point(8) = {xr2, hpo, 0, lc_beam};
ElseIf (BOOL01)
    Point(5) = {length-diam, hpo, 0, lc_beam};
Else
    Point(5) = {dpb, hpo, 0, lc_beam};
    Point(7) = {dpb+diam, hpo, 0, lc_beam};
EndIf

// Points pour le Corps 1
ybod = hpo + width + hpb + dyB;

Point(203) = {0, ybod, 0, lc_void};
Point(204) = {-pcer, ybod, 0, lc_void};

// Points pour le Corps 2
If (CUT2)
    Point(105) = {cx2, hcb, 0, lc_void};
    ych = hcb + radius * Cos(phi_end2 * Pi / 180.0);
    For k In {0:nc2}
      xk = xr2 - k * (xr2 - xl2) / nc2;
      yk = hcb + Sqrt(radius*radius - (xk - cx2)*(xk - cx2));
      If (k == 0)
        Point(103) = {xk, yk, 0, lc_void};
      ElseIf (k == nc2)
        Point(104) = {xk, yk, 0, lc_void};
      Else
        Point(3000+k) = {xk, yk, 0, lc_void};
      EndIf
    EndFor
ElseIf (BOOL01)
    Point(101) = {length-diam, 0, 0, lc_void};
    Point(102) = {length, 0, 0, lc_void};
    Point(103) = {length, hcb, 0, lc_void};
    Point(104) = {length-diam, hcb, 0, lc_void};
    Point(105) = {length-radius, hcb, 0, lc_void};
Else
    Point(101) = {dpb, 0, 0, lc_void};
    Point(102) = {dpb+diam, 0, 0, lc_void};
    Point(103) = {dpb+diam, hcb, 0, lc_void};
    Point(104) = {dpb, hcb, 0, lc_void};
    Point(105) = {dpb+radius, hcb, 0, lc_void};
EndIf

// -----------------------------------------------------------------------------
// Curves & Arcs Construction
// -----------------------------------------------------------------------------
Line(1) = {1, 5};
Line(3) = {2, 3};
Line(4) = {3, 6};
Line(5) = {6, 4};
Line(6) = {4, 1};

If (CUT2)
    Line(2) = {5, 8};
    Line(22) = {8, 2};
ElseIf (BOOL01)
    Line(2) = {5, 2};
Else
    Line(20) = {5, 7};
    Line(21) = {7, 2};
EndIf

// Arc of the upper body, split so that arc node i sits at the SAME x as beam-top node i
For i In {0:n_x1}
  xi = i * dxW / n_x1;
  yi = ybod - Sqrt(R_arc*R_arc - (xi + pcer)*(xi + pcer));
  If (i == 0)
    Point(201) = {xi, yi, 0, lc_void};
  ElseIf (i == n_x1)
    Point(202) = {xi, yi, 0, lc_void};
  Else
    Point(1000+i) = {xi, yi, 0, lc_void};
  EndIf
EndFor
arcs[] = {};
For i In {0:n_x1-1}
  If (i == 0)
    pa = 201;
  Else
    pa = 1000+i;
  EndIf
  If (i+1 == n_x1)
    pb = 202;
  Else
    pb = 1000+i+1;
  EndIf
  Circle(2000+i) = {pa, 204, pb};
  Transfinite Curve {2000+i} = 2;
  arcs[] += {2000+i};
EndFor
If (CUT2)
  // arc of the lower body, from its right end (103) to its left end (104); node k at the SAME x as
  // beam-bottom node k so that the columns are vertical
  arcs2[] = {};
  For k In {0:nc2-1}
    If (k == 0)
      pa = 103;
    Else
      pa = 3000+k;
    EndIf
    If (k+1 == nc2)
      pb = 104;
    Else
      pb = 3000+k+1;
    EndIf
    Circle(4000+k) = {pa, 105, pb};
    Transfinite Curve {4000+k} = 2;
    arcs2[] += {4000+k};
  EndFor
Else
  Circle(10) = {103, 105, 104};
  Line(30) = {103, 102};
  Line(31) = {102, 101};
EndIf

Line(12) = {4, 201};
Line(13) = {202, 6};

If (CUT2)
    Line(14) = {104, 5};
    Line(15) = {8, 103};
ElseIf (BOOL01)
    Line(14) = {104, 5};
    Line(15) = {2, 103};
Else
    Line(14) = {104, 5};
    Line(15) = {7, 103};
EndIf

// -----------------------------------------------------------------------------
// Surfaces
// -----------------------------------------------------------------------------
If (CUT2)
    Curve Loop(1) = {1, 2, 22, 3, 4, 5, 6};
ElseIf (BOOL01)
    Curve Loop(1) = {1, 2, 3, 4, 5, 6}; 
Else
    Curve Loop(1) = {1, 20, 21, 3, 4, 5, 6};
EndIf
Plane Surface(1) = {1}; 

Curve Loop(2) = {12, arcs[], 13, 5};
Plane Surface(2) = {2};

If (CUT2)
    Curve Loop(3) = {14, 2, 15, arcs2[]};
ElseIf (BOOL01)
    Curve Loop(3) = {14, 2, 15, 10}; 
Else
    Curve Loop(3) = {14, 20, 15, 10};
EndIf
Plane Surface(3) = {3};

// -----------------------------------------------------------------------------
// Transfinite (Structured) Meshing Rules
// -----------------------------------------------------------------------------
// 1. Beam Vertical Edges
Transfinite Curve {6, 3} = n_beam_y + 1;

// 2. Beam Horizontal Edges & Matching Arcs
Transfinite Curve {5} = n_x1 + 1;

If (CUT2)
    n_l = Ceil(xl2 / lc_beam);
    n_r = Ceil((length - xr2) / lc_beam);
    Transfinite Curve {1} = n_l + 1;
    Transfinite Curve {2} = nc2 + 1;
    Transfinite Curve {22} = n_r + 1;
    Transfinite Curve {4} = (n_l + nc2 + n_r - n_x1) + 1;
    Transfinite Curve {14} = n_void2_y + 1 Using Progression (1.0 / prog_void);
    Transfinite Curve {15} = n_void2_y + 1 Using Progression prog_void;
ElseIf (BOOL01)
    n_bot1 = Ceil((length - diam) / lc_beam);
    n_top2 = n_bot1 + n_x3 - n_x1;
    Transfinite Curve {4} = n_top2 + 1;
    Transfinite Curve {1} = n_bot1 + 1;
    Transfinite Curve {2, 10} = n_x3 + 1;
    // Line 15 goes from 2 (beam) to 103 (void) when BOOL01 is true
    Transfinite Curve {14} = n_void2_y + 1 Using Progression (1.0 / prog_void);
    Transfinite Curve {15} = n_void2_y + 1 Using Progression prog_void;
Else
    Transfinite Curve {4} = (n_x2 + n_x3 + n_x4) + 1;
    Transfinite Curve {1} = (n_x1 + n_x2) + 1;
    Transfinite Curve {20, 10} = n_x3 + 1;
    Transfinite Curve {21} = n_x4 + 1;
    // Line 14 (104->5) and Line 15 (7->103): 14 goes toward beam, 15 goes away from beam
    Transfinite Curve {14} = n_void2_y + 1 Using Progression (1.0 / prog_void);
    Transfinite Curve {15} = n_void2_y + 1 Using Progression prog_void;
EndIf

// 3. Void 1 Lateral Edges (12 goes away from beam, 13 goes toward beam)
Transfinite Curve {12} = n_void1_y + 1 Using Progression prog_void;
Transfinite Curve {13} = n_void1_y + 1 Using Progression (1.0 / prog_void);

// 4. Define Transfinite Surfaces
Transfinite Surface {1} = {1, 2, 3, 4};
Transfinite Surface {2} = {4, 6, 202, 201};
If (CUT2)
    Transfinite Surface {3} = {104, 103, 8, 5};
ElseIf (BOOL01)
    Transfinite Surface {3} = {104, 103, 2, 5};
Else
    Transfinite Surface {3} = {104, 103, 7, 5};
EndIf

Recombine Surface {1, 2, 3};

// -----------------------------------------------------------------------------
// 3D Extrusion
// -----------------------------------------------------------------------------
z_thickness = 0.2 * factor; 
If (!Exists(z_layers))
  z_layers = 8;              
EndIf
vol_poutre[] = Extrude {0, 0, z_thickness} { Surface{1}; Layers{z_layers}; Recombine; };
vol_void1[]  = Extrude {0, 0, z_thickness} { Surface{2}; Layers{z_layers}; Recombine; };
vol_void2[]  = Extrude {0, 0, z_thickness} { Surface{3}; Layers{z_layers}; Recombine; };

Coherence;

// -----------------------------------------------------------------------------
// 3D Physical Groups Output
// -----------------------------------------------------------------------------
Physical Volume("POUTRE_3D", 300) = {vol_poutre[1]};
Physical Volume("VOID1_3D", 301)  = {vol_void1[1]};
Physical Volume("VOID2_3D", 302)  = {vol_void2[1]};

If (CUT2)
    Physical Surface("LPOUG", 201)  = {vol_poutre[8]};
ElseIf (BOOL01)
    Physical Surface("LPOUG", 201)  = {vol_poutre[7]}; 
Else
    Physical Surface("LPOUG", 201)  = {vol_poutre[8]}; 
EndIf

Physical Surface("LVOI1G", 202) = {vol_void1[2]}; 
Physical Surface("LVOI1D", 203) = {vol_void1[3+n_x1]};
Physical Surface("LBOD1D", 204) = {vol_void1[{3 : 2+n_x1}]};
If (CUT2)
    Physical Surface("LBOD2H", 205) = {vol_void2[{5 : 4+nc2}]};
Else
    Physical Surface("LBOD2H", 205) = {vol_void2[5]};
EndIf

Physical Surface("Z_BACK_FACE", 206) = {1, 2, 3};
Physical Surface("Z_FRONT_FACE", 207) = {vol_poutre[0], vol_void1[0], vol_void2[0]};

Printf("Jc = %g (residual gap ~ Jc x initial gap), K3M = %g Pa", Jc, K3M);
Printf("void1: n_eff = %g  ->  alpha = %g Pa", n_eff1, n_eff1 * alpha_factor);
Printf("void2: n_eff = %g  ->  alpha = %g Pa", n_eff2, n_eff2 * alpha_factor);
