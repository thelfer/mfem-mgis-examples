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
  prog_void = 1.25; // Geometric progression away from the beam (1.0 = uniform)
EndIf

lc_beam = (0.01 / ref_beam) * length;
lc_void = (0.01 / ref_void) * length;

BOOL01 = (diam + dpb >= length);

// -----------------------------------------------------------------------------
// Structured Mesh Element Counts (Exact matching required for Transfinite)
// -----------------------------------------------------------------------------
n_x1 = Ceil(dxB / lc_beam);
n_x2 = Ceil((dpb - dxB) / lc_beam);
n_x3 = Ceil(diam / lc_beam);
n_x4 = Ceil((length - dpb - diam) / lc_beam);

n_beam_y  = Ceil(width / lc_beam);
n_void1_y = Max(1, Ceil((hpb + 0.5*dyB) / lc_void));
n_void2_y = Max(1, Ceil((hpo - hcb) / lc_void));

// -----------------------------------------------------------------------------
// Points Construction
// -----------------------------------------------------------------------------
Point(1) = {0, hpo, 0, lc_beam};
Point(2) = {length, hpo, 0, lc_beam};
Point(3) = {length, hpo+width, 0, lc_beam};
Point(4) = {0, hpo+width, 0, lc_beam};
Point(6) = {dxB, hpo+width, 0, lc_beam};

If (BOOL01)
    Point(5) = {length-diam, hpo, 0, lc_beam};
Else
    Point(5) = {dpb, hpo, 0, lc_beam};
    Point(7) = {dpb+diam, hpo, 0, lc_beam};
EndIf

// Points pour le Corps 1
ybod = hpo + width + hpb + dyB;
pden = (dyB * dyB) - (dxB * dxB);
pcer = pden / (2.0 * dxB);

Point(201) = {0, ybod-dyB, 0, lc_void};
Point(202) = {dxB, ybod, 0, lc_void};
Point(203) = {0, ybod, 0, lc_void};
Point(204) = {-pcer, ybod, 0, lc_void};

// Points pour le Corps 2
If (BOOL01)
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

If (BOOL01)
    Line(2) = {5, 2};
Else
    Line(20) = {5, 7};
    Line(21) = {7, 2};
EndIf

Circle(11) = {201, 204, 202};
Circle(10) = {103, 105, 104};

Line(30) = {103, 102};
Line(31) = {102, 101};

Line(12) = {4, 201};
Line(13) = {202, 6};

If (BOOL01)
    Line(14) = {104, 5};
    Line(15) = {2, 103};
Else
    Line(14) = {104, 5};
    Line(15) = {7, 103};
EndIf

// -----------------------------------------------------------------------------
// Surfaces
// -----------------------------------------------------------------------------
If (BOOL01)
    Curve Loop(1) = {1, 2, 3, 4, 5, 6}; 
Else
    Curve Loop(1) = {1, 20, 21, 3, 4, 5, 6};
EndIf
Plane Surface(1) = {1}; 

Curve Loop(2) = {12, 11, 13, 5};
Plane Surface(2) = {2};

If (BOOL01)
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
Transfinite Curve {5, 11} = n_x1 + 1;

If (BOOL01)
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
If (BOOL01)
    Transfinite Surface {3} = {104, 103, 2, 5};
Else
    Transfinite Surface {3} = {104, 103, 7, 5};
EndIf

Recombine Surface {1, 2, 3};

// -----------------------------------------------------------------------------
// 3D Extrusion
// -----------------------------------------------------------------------------
z_thickness = 0.2 * factor; 
z_layers = 8;              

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

If (BOOL01)
    Physical Surface("LPOUG", 201)  = {vol_poutre[7]}; 
Else
    Physical Surface("LPOUG", 201)  = {vol_poutre[8]}; 
EndIf

Physical Surface("LVOI1G", 202) = {vol_void1[2]}; 
Physical Surface("LVOI1D", 203) = {vol_void1[4]}; 
Physical Surface("LBOD1D", 204) = {vol_void1[3]}; 
Physical Surface("LBOD2H", 205) = {vol_void2[5]}; 

Physical Surface("Z_BACK_FACE", 206) = {1, 2, 3};
Physical Surface("Z_FRONT_FACE", 207) = {vol_poutre[0], vol_void1[0], vol_void2[0]};
