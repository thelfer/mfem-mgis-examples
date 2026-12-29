// -----------------------------------------------------------------------------
// Parameters 
// -----------------------------------------------------------------------------
L = 1.0;
t = 0.072;
H = L / 2.0;
d_load = 0.1* t; // Longueur de GAMMA_D

// Nombre d'éléments dans l'excroissance droite du void (1, 2, 3...)
If (!Exists(n))
  n = 4; 
EndIf

// Facteur de raffinement global
If (!Exists(ref))
  ref = 1;
EndIf

// Nombre d'éléments dans l'épaisseur t (4 éléments donne lc = 0.018, proche de 0.02)
N_t = 4 * ref;
lc = t / N_t;

// Longueur physique de l'excroissance = exactement n éléments de taille lc
w_ext = n * lc;

// Calcul du nombre d'éléments par sous-segment (arrondi à l'entier supérieur)
N_x1 = N_t;                                 // Zone [0, t]
N_x2 = Ceil((L - t - d_load) / lc);         // Zone [t, L - 0.1*t]
N_x3 = Max(1, Round(d_load / lc));          // Zone GAMMA_D [L - 0.1*t, L]
N_x4 = n;                                   // Excroissance du void [L, L + w_ext]

N_y1 = N_t;                                 // Bras inférieur [0, t]
N_y2 = Ceil((H - 2.0 * t) / lc);            // Cavité centrale [t, H - t]
N_y3 = N_t;                                 // Bras supérieur [H - t, H]

// -----------------------------------------------------------------------------
// Points Construction (Grille cartésienne 5x4)
// -----------------------------------------------------------------------------
// Coordonnées X
x0 = 0.0;
x1 = t;
x2 = L - d_load;
x3 = L;
x4 = L + w_ext;

// Coordonnées Y
y0 = 0.0;
y1 = t;
y2 = H - t;
y3 = H;

// Rangée y0 = 0
Point(1)  = {x0, y0, 0, lc};
Point(2)  = {x1, y0, 0, lc};
Point(3)  = {x2, y0, 0, lc};
Point(4)  = {x3, y0, 0, lc};
Point(5)  = {x4, y0, 0, lc};

// Rangée y1 = t
Point(6)  = {x0, y1, 0, lc};
Point(7)  = {x1, y1, 0, lc};
Point(8)  = {x2, y1, 0, lc};
Point(9)  = {x3, y1, 0, lc};
Point(10) = {x4, y1, 0, lc};

// Rangée y2 = H - t
Point(11) = {x0, y2, 0, lc};
Point(12) = {x1, y2, 0, lc};
Point(13) = {x2, y2, 0, lc};
Point(14) = {x3, y2, 0, lc};
Point(15) = {x4, y2, 0, lc};

// Rangée y3 = H
Point(16) = {x0, y3, 0, lc};
Point(17) = {x1, y3, 0, lc};
Point(18) = {x2, y3, 0, lc};
Point(19) = {x3, y3, 0, lc};
Point(20) = {x4, y3, 0, lc};

// -----------------------------------------------------------------------------
// Curves Construction
// -----------------------------------------------------------------------------
// Lignes horizontales (de gauche à droite)
Line(1)  = {1, 2};   Line(2)  = {2, 3};   Line(3)  = {3, 4};   Line(4)  = {4, 5};
Line(5)  = {6, 7};   Line(6)  = {7, 8};   Line(7)  = {8, 9};   Line(8)  = {9, 10};
Line(9)  = {11, 12}; Line(10) = {12, 13}; Line(11) = {13, 14}; Line(12) = {14, 15};
Line(13) = {16, 17}; Line(14) = {17, 18}; Line(15) = {18, 19}; Line(16) = {19, 20};

// Lignes verticales (de bas en haut)
Line(17) = {1, 6};   Line(18) = {6, 11};  Line(19) = {11, 16}; // x = 0 (LEFT_WALL)
Line(20) = {2, 7};   Line(21) = {7, 12};  Line(22) = {12, 17}; // x = t
Line(23) = {3, 8};   Line(24) = {8, 13};  Line(25) = {13, 18}; // x = L - 0.1*t
Line(26) = {4, 9};   Line(27) = {9, 14};  Line(28) = {14, 19}; // x = L
Line(29) = {5, 10};  Line(30) = {10, 15}; Line(31) = {15, 20}; // x = L + w_ext (VOID_RIGHT)

// -----------------------------------------------------------------------------
// Surfaces (Blocs rectangulaires)
// -----------------------------------------------------------------------------
// Bande inférieure (y in [0, t])
Curve Loop(1)  = {1, 20, -5, -17};   Plane Surface(1)  = {1};  // Solid
Curve Loop(2)  = {2, 23, -6, -20};   Plane Surface(2)  = {2};  // Solid
Curve Loop(3)  = {3, 26, -7, -23};   Plane Surface(3)  = {3};  // Solid
Curve Loop(4)  = {4, 29, -8, -26};   Plane Surface(4)  = {4};  // Void (Excroissance bas)

// Bande centrale (y in [t, H-t])
Curve Loop(5)  = {5, 21, -9, -18};   Plane Surface(5)  = {5};  // Solid (Spine)
Curve Loop(6)  = {6, 24, -10, -21};  Plane Surface(6)  = {6};  // Void (Cavité interne)
Curve Loop(7)  = {7, 27, -11, -24};  Plane Surface(7)  = {7};  // Void (Cavité interne)
Curve Loop(8)  = {8, 30, -12, -27};  Plane Surface(8)  = {8};  // Void (Excroissance milieu)

// Bande supérieure (y in [H-t, H])
Curve Loop(9)  = {9, 22, -13, -19};  Plane Surface(9)  = {9};  // Solid
Curve Loop(10) = {10, 25, -14, -22}; Plane Surface(10) = {10}; // Solid
Curve Loop(11) = {11, 28, -15, -25}; Plane Surface(11) = {11}; // Solid (Sous GAMMA_D)
Curve Loop(12) = {12, 31, -16, -28}; Plane Surface(12) = {12}; // Void (Excroissance haut)

// -----------------------------------------------------------------------------
// Transfinite Mesh Constraints (Maillage Structuré Régulier)
// -----------------------------------------------------------------------------
// Remarque : Gmsh attend le nombre de NOEUDS (= nombre d'éléments + 1)
Transfinite Curve {1, 5, 9, 13}  = N_x1 + 1;
Transfinite Curve {2, 6, 10, 14} = N_x2 + 1;
Transfinite Curve {3, 7, 11, 15} = N_x3 + 1;
Transfinite Curve {4, 8, 12, 16} = N_x4 + 1;

Transfinite Curve {17, 20, 23, 26, 29} = N_y1 + 1;
Transfinite Curve {18, 21, 24, 27, 30} = N_y2 + 1;
Transfinite Curve {19, 22, 25, 28, 31} = N_y3 + 1;

Transfinite Surface {1:12};
Recombine Surface {1:12};

// -----------------------------------------------------------------------------
// Physical Groups Output
// -----------------------------------------------------------------------------
Physical Surface("SOLID", 100) = {1, 2, 3, 5, 9, 10, 11};
Physical Surface("VOID", 101)  = {4, 6, 7, 8, 12};

Physical Curve("LEFT_WALL", 200)  = {17, 18, 19};
Physical Curve("GAMMA_D", 201)    = {15};
Physical Curve("VOID_RIGHT", 202) = {29, 30, 31};