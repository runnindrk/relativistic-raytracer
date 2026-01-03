// ================================================================================================================= //
//
// Copyright (c) 2026 runnindrk
// This file is part of a fun project.
// 
// ================================================================================================================= //

#ifndef CHRISTOFFEL_SYMBOLS_CU
#define CHRISTOFFEL_SYMBOLS_CU

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Includes */

/* Standard includes */

#include <cmath>

/* Local includes */

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Christoffel symbols (Minkowski in isotropic coordinates coordinates: t = 0, x = 1, y = 2, z = 3) */

// #define CHRISTOFFEL_0_0_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_0_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_0_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_0_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_0_1_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_1_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_1_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_1_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_0_2_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_2_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_2_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_2_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_0_3_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_3_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_3_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_0_3_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_1_0_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_0_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_0_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_0_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_1_1_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_1_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_1_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_1_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_1_2_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_2_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_2_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_2_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_1_3_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_3_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_3_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_1_3_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_2_0_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_0_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_0_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_0_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_2_1_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_1_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_1_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_1_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_2_2_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_2_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_2_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_2_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_2_3_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_3_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_3_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_2_3_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_3_0_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_0_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_0_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_0_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_3_1_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_1_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_1_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_1_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_3_2_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_2_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_2_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_2_3(t, x, y, z) 0.0

// #define CHRISTOFFEL_3_3_0(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_3_1(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_3_2(t, x, y, z) 0.0
// #define CHRISTOFFEL_3_3_3(t, x, y, z) 0.0

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Christoffel symbols (Schwarzschild metric in isotropic coordinates coordinates: t = 0, x = 1, y = 2, z = 3) */

#ifndef RHO
#define RHO(x,y,z) (sqrt((x)*(x) + (y)*(y) + (z)*(z)))
#endif

#ifndef R_S
#define R_S 1.0
#endif

#define F(r) (1.0 + R_S/(4.0*(r)))
#define G(r) (1.0 - R_S/(4.0*(r)))

#define CHRISTOFFEL_0_0_0(t,x,y,z) 0.0
#define CHRISTOFFEL_0_0_1(t,x,y,z) ( R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))*G(RHO(x,y,z))) )
#define CHRISTOFFEL_0_0_2(t,x,y,z) ( R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))*G(RHO(x,y,z))) )
#define CHRISTOFFEL_0_0_3(t,x,y,z) ( R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))*G(RHO(x,y,z))) )

#define CHRISTOFFEL_0_1_0(t,x,y,z) ( R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))*G(RHO(x,y,z))) )
#define CHRISTOFFEL_0_1_1(t,x,y,z) 0.0
#define CHRISTOFFEL_0_1_2(t,x,y,z) 0.0
#define CHRISTOFFEL_0_1_3(t,x,y,z) 0.0

#define CHRISTOFFEL_0_2_0(t,x,y,z) ( R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))*G(RHO(x,y,z))) )
#define CHRISTOFFEL_0_2_1(t,x,y,z) 0.0
#define CHRISTOFFEL_0_2_2(t,x,y,z) 0.0
#define CHRISTOFFEL_0_2_3(t,x,y,z) 0.0

#define CHRISTOFFEL_0_3_0(t,x,y,z) ( R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))*G(RHO(x,y,z))) )
#define CHRISTOFFEL_0_3_1(t,x,y,z) 0.0
#define CHRISTOFFEL_0_3_2(t,x,y,z) 0.0
#define CHRISTOFFEL_0_3_3(t,x,y,z) 0.0

#define CHRISTOFFEL_1_0_0(t,x,y,z) ( R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*pow(F(RHO(x,y,z)),4.0)) )
#define CHRISTOFFEL_1_0_1(t,x,y,z) 0.0
#define CHRISTOFFEL_1_0_2(t,x,y,z) 0.0
#define CHRISTOFFEL_1_0_3(t,x,y,z) 0.0

#define CHRISTOFFEL_1_1_0(t,x,y,z) 0.0
#define CHRISTOFFEL_1_1_1(t,x,y,z) (-R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_1_1_2(t,x,y,z) (-R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_1_1_3(t,x,y,z) (-R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))

#define CHRISTOFFEL_1_2_0(t,x,y,z) 0.0
#define CHRISTOFFEL_1_2_1(t,x,y,z) (-R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_1_2_2(t,x,y,z) ( R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))) )
#define CHRISTOFFEL_1_2_3(t,x,y,z) 0.0

#define CHRISTOFFEL_1_3_0(t,x,y,z) 0.0
#define CHRISTOFFEL_1_3_1(t,x,y,z) (-R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_1_3_2(t,x,y,z) 0.0
#define CHRISTOFFEL_1_3_3(t,x,y,z) ( R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))) )

#define CHRISTOFFEL_2_0_0(t,x,y,z) ( R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*pow(F(RHO(x,y,z)),4.0)) )
#define CHRISTOFFEL_2_0_1(t,x,y,z) 0.0
#define CHRISTOFFEL_2_0_2(t,x,y,z) 0.0
#define CHRISTOFFEL_2_0_3(t,x,y,z) 0.0

#define CHRISTOFFEL_2_1_0(t,x,y,z) 0.0
#define CHRISTOFFEL_2_1_1(t,x,y,z) ( R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))) )
#define CHRISTOFFEL_2_1_2(t,x,y,z) (-R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_2_1_3(t,x,y,z) 0.0

#define CHRISTOFFEL_2_2_0(t,x,y,z) 0.0
#define CHRISTOFFEL_2_2_1(t,x,y,z) (-R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_2_2_2(t,x,y,z) (-R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_2_2_3(t,x,y,z) (-R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))

#define CHRISTOFFEL_2_3_0(t,x,y,z) 0.0
#define CHRISTOFFEL_2_3_1(t,x,y,z) 0.0
#define CHRISTOFFEL_2_3_2(t,x,y,z) (-R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_2_3_3(t,x,y,z) ( R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))) )

#define CHRISTOFFEL_3_0_0(t,x,y,z) ( R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*pow(F(RHO(x,y,z)),4.0)) )
#define CHRISTOFFEL_3_0_1(t,x,y,z) 0.0
#define CHRISTOFFEL_3_0_2(t,x,y,z) 0.0
#define CHRISTOFFEL_3_0_3(t,x,y,z) 0.0

#define CHRISTOFFEL_3_1_0(t,x,y,z) 0.0
#define CHRISTOFFEL_3_1_1(t,x,y,z) ( R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_3_1_2(t,x,y,z) 0.0
#define CHRISTOFFEL_3_1_3(t,x,y,z) (-R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))

#define CHRISTOFFEL_3_2_0(t,x,y,z) 0.0
#define CHRISTOFFEL_3_2_1(t,x,y,z) 0.0
#define CHRISTOFFEL_3_2_2(t,x,y,z) ( R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_3_2_3(t,x,y,z) (-R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))

#define CHRISTOFFEL_3_3_0(t,x,y,z) 0.0
#define CHRISTOFFEL_3_3_1(t,x,y,z) (-R_S*(x)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_3_3_2(t,x,y,z) (-R_S*(y)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))
#define CHRISTOFFEL_3_3_3(t,x,y,z) (-R_S*(z)/(2.0*pow(RHO(x,y,z),3.0)*F(RHO(x,y,z))))

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

#endif /* CHRISTOFFEL_SYMBOLS_CU */