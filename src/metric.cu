// ================================================================================================================= //
//
// Copyright (c) 2026 runnindrk
// This file is part of a fun project.
// 
// ================================================================================================================= //

#ifndef METRIC_CU
#define METRIC_CU

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Metric tensor (Minkowski in spherical coordinates: t=0, r=1, theta=2, phi=3) */

// #define G_0_0(t, r, theta, phi) (-1.0)
// #define G_0_1(t, r, theta, phi) 0.0
// #define G_0_2(t, r, theta, phi) 0.0
// #define G_0_3(t, r, theta, phi) 0.0

// #define G_1_0(t, r, theta, phi) 0.0
// #define G_1_1(t, r, theta, phi) 1.0
// #define G_1_2(t, r, theta, phi) 0.0
// #define G_1_3(t, r, theta, phi) 0.0

// #define G_2_0(t, r, theta, phi) 0.0
// #define G_2_1(t, r, theta, phi) 0.0
// #define G_2_2(t, r, theta, phi) ((r) * (r))
// #define G_2_3(t, r, theta, phi) 0.0

// #define G_3_0(t, r, theta, phi) 0.0
// #define G_3_1(t, r, theta, phi) 0.0
// #define G_3_2(t, r, theta, phi) 0.0
// #define G_3_3(t, r, theta, phi) ((r) * (r) * sin(phi) * sin(phi))

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Metric tensor (Schwarzschild in spherical coordinates: t=0, r=1, theta=2, phi=3) */

/* f(r) = 1 - 2*M/(r) */
/* M is the mass parameter (define as needed) */

// #define SCHWARZSCHILD_F(r, M) (1.0 - 2.0 * (M) / (r))

// #define G_0_0_SCHW(t, r, theta, phi, M) (- (SCHWARZSCHILD_F(r, M)))
// #define G_0_1_SCHW(t, r, theta, phi, M) 0.0
// #define G_0_2_SCHW(t, r, theta, phi, M) 0.0
// #define G_0_3_SCHW(t, r, theta, phi, M) 0.0

// #define G_1_0_SCHW(t, r, theta, phi, M) 0.0
// #define G_1_1_SCHW(t, r, theta, phi, M) (1.0 / SCHWARZSCHILD_F(r, M))
// #define G_1_2_SCHW(t, r, theta, phi, M) 0.0
// #define G_1_3_SCHW(t, r, theta, phi, M) 0.0

// #define G_2_0_SCHW(t, r, theta, phi, M) 0.0
// #define G_2_1_SCHW(t, r, theta, phi, M) 0.0
// #define G_2_2_SCHW(t, r, theta, phi, M) ((r) * (r))
// #define G_2_3_SCHW(t, r, theta, phi, M) 0.0

// #define G_3_0_SCHW(t, r, theta, phi, M) 0.0
// #define G_3_1_SCHW(t, r, theta, phi, M) 0.0
// #define G_3_2_SCHW(t, r, theta, phi, M) 0.0
// #define G_3_3_SCHW(t, r, theta, phi, M) ((r) *(r) * sin(phi)*sin(phi))

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

#endif /* METRIC_CU */
