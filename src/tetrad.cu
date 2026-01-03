// ================================================================================================================= //
//
// Copyright (c) 2026 runnindrk
// This file is part of a fun project.
// 
// ================================================================================================================= //


#ifndef TETRAD_CU
#define TETRAD_CU

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Includes */

/* Standard includes */

#include <cmath>

/* Local includes */

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Christoffel symbols (Minkowski in isotropic coordinates coordinates: t = 0, x = 1, y = 2, z = 3) */

// #define TETRAD_0(t, x, y, z) 1.0
// #define TETRAD_1(t, x, y, z) 1.0
// #define TETRAD_2(t, x, y, z) 1.0
// #define TETRAD_3(t, x, y, z) 1.0

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Tetrad basis vectors (Schwarzschild metric in isotropic coordinates coordinates: t = 0, x = 1, y = 2, z = 3) */

#ifndef RHO
#define RHO(x,y,z) (sqrt((x) * (x) + (y) * (y) + (z) * (z)))
#endif

#ifndef R_S
#define R_S 1.0
#endif

#define PSI(x, y, z) (1.0 + R_S/(4.0 * RHO(x, y, z)))
#define ALPHA(x, y, z) ((1.0 - R_S/(4.0 * RHO(x, y, z))) / PSI(x, y, z))

#define TETRAD_0(t, x, y, z) (1.0 / ALPHA(x, y, z))
#define TETRAD_1(t, x, y, z) (1.0 / (PSI(x, y, z) * PSI(x, y, z)))
#define TETRAD_2(t, x, y, z) (1.0 / (PSI(x, y, z) * PSI(x, y, z)))
#define TETRAD_3(t, x, y, z) (1.0 / (PSI(x, y, z) * PSI(x, y, z)))

#endif /* TETRAD_CU */
