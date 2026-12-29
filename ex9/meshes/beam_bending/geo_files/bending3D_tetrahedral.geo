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

// Mesh Density Controls
If (!Exists(ref_void))
  ref_void = 0.5; // Keep at 1.0 for third medium stability
EndIf
If (!Exists(ref_beam))
  ref_beam = 1.0; // Increase this to scale up benchmark unknowns
EndIf

lc_void = (0.01 / ref_void) * length;
lc_beam = (0.01 / ref_beam) * length;

// Logical Test
BOOL01 = (diam + dpb >= length);

// -----------------------------------------------------------------------------
// Points Construction
// -----------------------------------------------------------------------------
// Points NOT touching the third medium get lc_beam.
// Points ON the third medium interface get lc_void to prevent void refinement.

Point(1) = {0, hpo, 0, lc_beam};            // POU00 (Free bottom-left)
Point(3) = {length, hpo+width, 0, lc_beam}; // POU02 (Free top-right)
Point(4) = {0, hpo+width, 0, lc_void};      // POU03 (Touches VOID1)
Point(6) = {dxB, hpo+width, 0, lc_void};    // POU05 (Touches VOID1)

If (BOOL01)
    Point(2) = {length, hpo, 0, lc_void};      // POU01 (Touches VOID2)
    Point(5) = {length-diam, hpo, 0, lc_void}; // POU04 (Touches VOID2)
Else
    Point(2) = {length, hpo, 0, lc_beam};      // POU01 (Free bottom-right)
    Point(5) = {dpb, hpo, 0, lc_void};         // POU04 (Touches VOID2)
    Point(7) = {dpb+diam, hpo, 0, lc_void};    // POU06 (Touches VOID2)
EndIf

// Points pour le Corps 1 (Strictly lc_void)
ybod = hpo + width + hpb + dyB;
pden = (dyB * dyB) - (dxB * dxB);
pcer = pden / (2.0 * dxB);

Point(201) = {0, ybod-dyB, 0, lc_void};
Point(202) = {dxB, ybod, 0, lc_void};
Point(203) = {0, ybod, 0, lc_void};
Point(204) = {-pcer, ybod, 0, lc_void};

// Points pour le Corps 2 (Strictly lc_void)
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
Line(1) = {1, 5}; // LPOUB
Line(3) = {2, 3}; // LPOUD
Line(4) = {3, 6}; // LPOUH
Line(5) = {6, 4}; // LPOUV (Interface VOID1)
Line(6) = {4, 1}; // LPOUG

If (BOOL01)
    Line(2) = {5, 2};  // LPOUI (Interface VOID2)
Else
    Line(20) = {5, 7}; // LPOUI (Interface VOID2)
    Line(21) = {7, 2}; // LPOUK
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

Coherence;

// -----------------------------------------------------------------------------
// 3D Extrusion (Unstructured Tetrahedral Geometry Only)
// -----------------------------------------------------------------------------
z_thickness = 0.2 * factor;

// Omitting Layers{} and Recombine forces Gmsh to create pure 3D BREP volumes
// that will be meshed with unstructured 3D tetrahedra.
vol_poutre[] = Extrude {0, 0, z_thickness} { Surface{1}; };
vol_void1[]  = Extrude {0, 0, z_thickness} { Surface{2}; };
vol_void2[]  = Extrude {0, 0, z_thickness} { Surface{3}; };

Coherence;

// -----------------------------------------------------------------------------
// 3D Background Mesh Field (True 3D Volumetric Refinement)
// -----------------------------------------------------------------------------
// Measure 3D distance from the two shared contact surfaces:
// In vol_void1, Curve 5 is the 4th curve in Loop 2 -> index 2 + 4 - 1 = 5
// In vol_void2, Curve 2 (or 20) is the 2nd curve in Loop 3 -> index 2 + 2 - 1 = 3
Field[1] = Distance;
Field[1].SurfacesList = {vol_void1[5], vol_void2[3]};
Field[1].Sampling = 100;

// Keep elements near the contact interfaces at lc_void, but transition to
// lc_beam inside the rest of the beam.
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = lc_void;
Field[2].SizeMax = lc_beam;
Field[2].DistMin = width * 0.25; // Buffer zone at the contact interface
Field[2].DistMax = width * 0.75; // Full lc_beam density beyond this distance

// Restrict the fine mesh strictly to POUTRE_3D (vol_poutre[1])
Field[3] = Restrict;
Field[3].InField = 2;
Field[3].VolumesList = {vol_poutre[1]};
Field[3].SurfacesList = {1, vol_poutre[0], vol_poutre[2], vol_poutre[4], vol_poutre[5], vol_poutre[7]};

// Ensure the voids stay strictly at lc_void everywhere
Field[4] = Constant;
Field[4].VIn = lc_void;
Field[4].VOut = lc_void;
Field[4].VolumesList = {vol_void1[1], vol_void2[1]};

Field[5] = Min;
Field[5].FieldsList = {3, 4};

Background Field = 5;

Mesh.CharacteristicLengthExtendFromBoundary = 0;
Mesh.CharacteristicLengthFromPoints = 1;
Mesh.CharacteristicLengthFromCurvature = 0;
Mesh.Algorithm3D = 1; // 1 = Delaunay (robust for grading), 10 = HXT (fast parallel)

// -----------------------------------------------------------------------------
// 3D Physical Groups Output
// -----------------------------------------------------------------------------
Physical Volume("POUTRE_3D", 300) = {vol_poutre[1]};
Physical Volume("VOID1_3D", 301)  = {vol_void1[1]};
Physical Volume("VOID2_3D", 302)  = {vol_void2[1]};

If (BOOL01)
    Physical Surface("LPOUG", 201) = {vol_poutre[7]};
Else
    Physical Surface("LPOUG", 201) = {vol_poutre[8]};
EndIf

Physical Surface("LVOI1G", 202) = {vol_void1[2]};
Physical Surface("LVOI1D", 203) = {vol_void1[4]};
Physical Surface("LBOD1D", 204) = {vol_void1[3]};
Physical Surface("LBOD2H", 205) = {vol_void2[5]};

Physical Surface("Z_BACK_FACE", 206)  = {1, 2, 3};
Physical Surface("Z_FRONT_FACE", 207) = {vol_poutre[0], vol_void1[0], vol_void2[0]};
