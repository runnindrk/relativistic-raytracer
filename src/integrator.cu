// ================================================================================================================= //
//
// Copyright (c) 2026 runnindrk
// This file is part of a fun project.
// 
// ================================================================================================================= //

#ifndef INTEGRATOR_CU
#define INTEGRATOR_CU

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Includes */

/* Standard includes */

#include <stdio.h>
#include <cuda.h>

/* Local includes */

#include "background.cu"
#include "camera.cu"
#include "metric.cu"
#include "christoffel_symbols.cu"
#include "tetrad.cu"

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Defines */

#define M_PI 3.14159265358979323846

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Structs */

struct Pixel 
{ 
    int x;
    int y;
    double x0;
    double x1;
    double x2;
    double x3;
    double x4;
    double x5;
    double x6;
    double x7; 
};

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Helper functions */

__device__ __forceinline__ void ConvertPixelToInitialState(int x, int y, int width, int height, double (&state)[8])
{
    /*
     * Convert pixel coordinates (x, y) to ray direction (x, y, z) in local frame.
     * 
     */

    double p_y = x / (double)CAMERA_HORIZONTAL_PIXELS;
    double p_z = y / (double)CAMERA_VERTICAL_PIXELS;

    double y_screen = 2.0 * p_y - 1;
    double z_screen = 2.0 * p_z - 1;
    
    // double y_cam = y_screen * tan((double)CAMERA_HORIZONTAL_FOV_DEG / 2.0);
    // double z_cam = z_screen * tan((double)CAMERA_VERTICAL_FOV_DEG / 2.0);
    double y_cam = y_screen * CAMERA_ASPECT_RATIO;
    double z_cam = z_screen * 1.0;

    double normalization = sqrt(1.0 + y_cam * y_cam + z_cam * z_cam);

    /* This (supposedly) has already has the null condition (g_{mu nu} * (dx^mu/ds) * (dx^nu/ds) = 0) */
    /* Camera is pointed towards the center (hence the negative signs in tetrads)*/
    state[0] = 0.0;
    state[1] = 10.0;
    state[2] = 0.0;
    state[3] = 0.0;
    state[4] = TETRAD_0(state[0], state[1], state[2], state[3]) * 1.0;
    state[5] = - TETRAD_1(state[0], state[1], state[2], state[3]) * 1.0 / normalization;
    state[6] = - TETRAD_2(state[0], state[1], state[2], state[3]) * (y_cam) / normalization;
    state[7] = TETRAD_3(state[0], state[1], state[2], state[3]) * (z_cam) / normalization;
}

__device__ __forceinline__ void x0_ComponentFunction(double (&state)[8], double &result)
{
    /*
     * Geodesic equation for time component
     * d^2x^0 / ds^2 + Gamma^0_{ab} * (dx^a/ds) * (dx^b/ds) = 0
     * 
     * For RK4 integration, this means two first-order ODEs:
     * dx^mu/ds = v^mu
     * dv^0/ds + Gamma^0_{ab} * (v^a) * (v^b) = 0
     */

    result = - (
        CHRISTOFFEL_0_0_0(state[0], state[1], state[2], state[3]) * state[4] * state[4] +
        CHRISTOFFEL_0_0_1(state[0], state[1], state[2], state[3]) * state[4] * state[5] +
        CHRISTOFFEL_0_0_2(state[0], state[1], state[2], state[3]) * state[4] * state[6] +
        CHRISTOFFEL_0_0_3(state[0], state[1], state[2], state[3]) * state[4] * state[7] +
        CHRISTOFFEL_0_1_0(state[0], state[1], state[2], state[3]) * state[5] * state[4] +
        CHRISTOFFEL_0_1_1(state[0], state[1], state[2], state[3]) * state[5] * state[5] +
        CHRISTOFFEL_0_1_2(state[0], state[1], state[2], state[3]) * state[5] * state[6] +
        CHRISTOFFEL_0_1_3(state[0], state[1], state[2], state[3]) * state[5] * state[7] +
        CHRISTOFFEL_0_2_0(state[0], state[1], state[2], state[3]) * state[6] * state[4] +
        CHRISTOFFEL_0_2_1(state[0], state[1], state[2], state[3]) * state[6] * state[5] +
        CHRISTOFFEL_0_2_2(state[0], state[1], state[2], state[3]) * state[6] * state[6] +
        CHRISTOFFEL_0_2_3(state[0], state[1], state[2], state[3]) * state[6] * state[7] +
        CHRISTOFFEL_0_3_0(state[0], state[1], state[2], state[3]) * state[7] * state[4] +
        CHRISTOFFEL_0_3_1(state[0], state[1], state[2], state[3]) * state[7] * state[5] +
        CHRISTOFFEL_0_3_2(state[0], state[1], state[2], state[3]) * state[7] * state[6] +
        CHRISTOFFEL_0_3_3(state[0], state[1], state[2], state[3]) * state[7] * state[7]
    );
}

__device__ __forceinline__ void x1_ComponentFunction(double (&state)[8], double &result)
{
    /*
     * Geodesic equation for radial component
     * d^2x^1 / ds^2 + Gamma^1_{ab} * (dx^a/ds) * (dx^b/ds) = 0
     *
     * For RK4 integration, this means two first-order ODEs:
     * dx^mu/ds = v^mu
     * dv^1/ds + Gamma^1_{ab} * (v^a) * (v^b) = 0
     */

    result = - (
        CHRISTOFFEL_1_0_0(state[0], state[1], state[2], state[3]) * state[4] * state[4] +
        CHRISTOFFEL_1_0_1(state[0], state[1], state[2], state[3]) * state[4] * state[5] +
        CHRISTOFFEL_1_0_2(state[0], state[1], state[2], state[3]) * state[4] * state[6] +
        CHRISTOFFEL_1_0_3(state[0], state[1], state[2], state[3]) * state[4] * state[7] +
        CHRISTOFFEL_1_1_0(state[0], state[1], state[2], state[3]) * state[5] * state[4] +
        CHRISTOFFEL_1_1_1(state[0], state[1], state[2], state[3]) * state[5] * state[5] +
        CHRISTOFFEL_1_1_2(state[0], state[1], state[2], state[3]) * state[5] * state[6] +
        CHRISTOFFEL_1_1_3(state[0], state[1], state[2], state[3]) * state[5] * state[7] +
        CHRISTOFFEL_1_2_0(state[0], state[1], state[2], state[3]) * state[6] * state[4] +
        CHRISTOFFEL_1_2_1(state[0], state[1], state[2], state[3]) * state[6] * state[5] +
        CHRISTOFFEL_1_2_2(state[0], state[1], state[2], state[3]) * state[6] * state[6] +
        CHRISTOFFEL_1_2_3(state[0], state[1], state[2], state[3]) * state[6] * state[7] +
        CHRISTOFFEL_1_3_0(state[0], state[1], state[2], state[3]) * state[7] * state[4] +
        CHRISTOFFEL_1_3_1(state[0], state[1], state[2], state[3]) * state[7] * state[5] +
        CHRISTOFFEL_1_3_2(state[0], state[1], state[2], state[3]) * state[7] * state[6] +
        CHRISTOFFEL_1_3_3(state[0], state[1], state[2], state[3]) * state[7] * state[7]
    );  
}

__device__ __forceinline__ void x2_ComponentFunction(double (&state)[8], double &result)
{
    /*
     * Geodesic equation for theta component
     * d^2x^2 / ds^2 + Gamma^2_{ab} * (dx^a/ds) * (dx^b/ds) = 0
     *
     * For RK4 integration, this means two first-order ODEs:
     * dx^mu/ds = v^mu
     * dv^2/ds + Gamma^2_{ab} * (v^a) * (v^b) = 0
     */

    result = - (
        CHRISTOFFEL_2_0_0(state[0], state[1], state[2], state[3]) * state[4] * state[4] +
        CHRISTOFFEL_2_0_1(state[0], state[1], state[2], state[3]) * state[4] * state[5] +
        CHRISTOFFEL_2_0_2(state[0], state[1], state[2], state[3]) * state[4] * state[6] +
        CHRISTOFFEL_2_0_3(state[0], state[1], state[2], state[3]) * state[4] * state[7] +
        CHRISTOFFEL_2_1_0(state[0], state[1], state[2], state[3]) * state[5] * state[4] +
        CHRISTOFFEL_2_1_1(state[0], state[1], state[2], state[3]) * state[5] * state[5] +
        CHRISTOFFEL_2_1_2(state[0], state[1], state[2], state[3]) * state[5] * state[6] +
        CHRISTOFFEL_2_1_3(state[0], state[1], state[2], state[3]) * state[5] * state[7] +
        CHRISTOFFEL_2_2_0(state[0], state[1], state[2], state[3]) * state[6] * state[4] +
        CHRISTOFFEL_2_2_1(state[0], state[1], state[2], state[3]) * state[6] * state[5] +
        CHRISTOFFEL_2_2_2(state[0], state[1], state[2], state[3]) * state[6] * state[6] +
        CHRISTOFFEL_2_2_3(state[0], state[1], state[2], state[3]) * state[6] * state[7] +
        CHRISTOFFEL_2_3_0(state[0], state[1], state[2], state[3]) * state[7] * state[4] +
        CHRISTOFFEL_2_3_1(state[0], state[1], state[2], state[3]) * state[7] * state[5] +
        CHRISTOFFEL_2_3_2(state[0], state[1], state[2], state[3]) * state[7] * state[6] +
        CHRISTOFFEL_2_3_3(state[0], state[1], state[2], state[3]) * state[7] * state[7]
    );
}

__device__ __forceinline__ void x3_ComponentFunction(double (&state)[8], double &result)
{
    /*
     * Geodesic equation for phi component
     * d^2x^3 / ds^2 + Gamma^3_{ab} * (dx^a/ds) * (dx^b/ds) = 0
     *
     * For RK4 integration, this means two first-order ODEs:
     * dx^mu/ds = v^mu
     * dv^3/ds + Gamma^3_{ab} * (v^a) * (v^b) = 0
     */

    result = - (
        CHRISTOFFEL_3_0_0(state[0], state[1], state[2], state[3]) * state[4] * state[4] +
        CHRISTOFFEL_3_0_1(state[0], state[1], state[2], state[3]) * state[4] * state[5] +
        CHRISTOFFEL_3_0_2(state[0], state[1], state[2], state[3]) * state[4] * state[6] +
        CHRISTOFFEL_3_0_3(state[0], state[1], state[2], state[3]) * state[4] * state[7] +
        CHRISTOFFEL_3_1_0(state[0], state[1], state[2], state[3]) * state[5] * state[4] +
        CHRISTOFFEL_3_1_1(state[0], state[1], state[2], state[3]) * state[5] * state[5] +
        CHRISTOFFEL_3_1_2(state[0], state[1], state[2], state[3]) * state[5] * state[6] +
        CHRISTOFFEL_3_1_3(state[0], state[1], state[2], state[3]) * state[5] * state[7] +
        CHRISTOFFEL_3_2_0(state[0], state[1], state[2], state[3]) * state[6] * state[4] +
        CHRISTOFFEL_3_2_1(state[0], state[1], state[2], state[3]) * state[6] * state[5] +
        CHRISTOFFEL_3_2_2(state[0], state[1], state[2], state[3]) * state[6] * state[6] +
        CHRISTOFFEL_3_2_3(state[0], state[1], state[2], state[3]) * state[6] * state[7] +
        CHRISTOFFEL_3_3_0(state[0], state[1], state[2], state[3]) * state[7] * state[4] +
        CHRISTOFFEL_3_3_1(state[0], state[1], state[2], state[3]) * state[7] * state[5] +
        CHRISTOFFEL_3_3_2(state[0], state[1], state[2], state[3]) * state[7] * state[6] +
        CHRISTOFFEL_3_3_3(state[0], state[1], state[2], state[3]) * state[7] * state[7]
    );
}

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Integrator */

__device__ void IntegrateGeodesic(double (&initialState)[8], double (&endState)[8], double stepSize)
{
    /* ------------------------------------------------------------------------------------------------------------- */
    /* Init variables */

    double state[8] = {0};
    double tempState[8] = {0};

    double k1[8] = {0}; 
    double k2[8] = {0}; 
    double k3[8] = {0}; 
    double k4[8] = {0};
    
    /* ------------------------------------------------------------------------------------------------------------- */

    /* Copy initial state */
    for (int i = 0; i < 8; ++i) 
    {
        state[i] = initialState[i];
    }

    /* ------------------------------------------------------------------------------------------------------------- */
    /* RK4 loop */
    
    /* Placeholder condition for demonstration (Swarzschild metric) */
    // while (state[1] > 1.0 && state[1] < 10.0)
    
    /* Placeholder condition for demonstration (Minkowski metric) */
    while (sqrt(state[1] * state[1] + state[2] * state[2] + state[3] * state[3]) >= 1.1 &&
           sqrt(state[1] * state[1] + state[2] * state[2] + state[3] * state[3]) <= 25.0)
    // for (int step = 0; step < 1; ++step)
    {
        /* Reset per-step temporary arrays */
        for (int i = 0; i < 8; ++i)
        {
            tempState[i] = 0.0;
            k1[i] = 0.0;
            k2[i] = 0.0;
            k3[i] = 0.0;
            k4[i] = 0.0;
        }

        /* --------------------------------------------------------------------------------------------------------- */
        /* Compute k1 */

        /* dx^mu/ds = v^mu */
        for (int i = 0; i < 4; ++i)
        {
            k1[i] = state[i + 4];
        }

        x0_ComponentFunction(state, k1[4]);
        x1_ComponentFunction(state, k1[5]);
        x2_ComponentFunction(state, k1[6]);
        x3_ComponentFunction(state, k1[7]);

        /* --------------------------------------------------------------------------------------------------------- */
        /* Compute k2 */

        for (int i = 0; i < 8; ++i) 
        {
            tempState[i] = state[i] + 0.5 * stepSize * k1[i];
        }

        /* dx^mu/ds = v^mu */
        for (int i = 0; i < 4; ++i)
        {
            k2[i] = tempState[i + 4];
        }

        x0_ComponentFunction(tempState, k2[4]);
        x1_ComponentFunction(tempState, k2[5]);
        x2_ComponentFunction(tempState, k2[6]);
        x3_ComponentFunction(tempState, k2[7]);

        /* --------------------------------------------------------------------------------------------------------- */
        /* Compute k3 */

        for (int i = 0; i < 8; ++i)
        {
            tempState[i] = state[i] + 0.5 * stepSize * k2[i];
        }

        /* dx^mu/ds = v^mu */
        for (int i = 0; i < 4; ++i)
        {
            k3[i] = tempState[i + 4];
        }

        x0_ComponentFunction(tempState, k3[4]);
        x1_ComponentFunction(tempState, k3[5]);
        x2_ComponentFunction(tempState, k3[6]);
        x3_ComponentFunction(tempState, k3[7]);

        /* --------------------------------------------------------------------------------------------------------- */
        /* Compute k4 */

        for (int i = 0; i < 8; ++i)
        {
            tempState[i] = state[i] + stepSize * k3[i];
        }

        /* dx^mu/ds = v^mu */
        for (int i = 0; i < 4; ++i)
        {
            k4[i] = tempState[i + 4];
        }
        
        x0_ComponentFunction(tempState, k4[4]);
        x1_ComponentFunction(tempState, k4[5]);
        x2_ComponentFunction(tempState, k4[6]);
        x3_ComponentFunction(tempState, k4[7]);

        /* --------------------------------------------------------------------------------------------------------- */
        /* Update state */

        for (int i = 0; i < 8; ++i) 
        {
            state[i] += (stepSize / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
        }
    }

    /* Copy result to endState */
    for (int i = 0; i < 8; ++i)
    {
        endState[i] = state[i];
    }
}

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Parallel Ray Tracing */

__global__ void RayTracingKernel(Pixel* d_pixels_init, Pixel* d_pixels) 
{
    /*
     * Now comes the tricky part: for each pixel, we need to set up the initial conditions for the geodesic.
     * The camera will be statically located at position (t = 0, x = 5, y = 0, z = 0) pointed towards the origin.
     * 
     */

    /* RK4 Init Parameters */
    double initialState[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double endState[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double stepSize = 0.01;

    int x = blockIdx.x * blockDim.x + threadIdx.x;
    int y = blockIdx.y * blockDim.y + threadIdx.y;
    int pixelIndex = y * CAMERA_HORIZONTAL_PIXELS + x;

    if (x < CAMERA_HORIZONTAL_PIXELS && y < CAMERA_VERTICAL_PIXELS)
    {
        ConvertPixelToInitialState(x, y, CAMERA_HORIZONTAL_PIXELS, CAMERA_VERTICAL_PIXELS, initialState);

        d_pixels_init[pixelIndex].x = x;
        d_pixels_init[pixelIndex].y = y;
        d_pixels_init[pixelIndex].x0 = initialState[0];
        d_pixels_init[pixelIndex].x1 = initialState[1];
        d_pixels_init[pixelIndex].x2 = initialState[2];
        d_pixels_init[pixelIndex].x3 = initialState[3];
        d_pixels_init[pixelIndex].x4 = initialState[4];
        d_pixels_init[pixelIndex].x5 = initialState[5];
        d_pixels_init[pixelIndex].x6 = initialState[6];
        d_pixels_init[pixelIndex].x7 = initialState[7];

        IntegrateGeodesic(initialState, endState, stepSize);

        d_pixels[pixelIndex].x = x;
        d_pixels[pixelIndex].y = y;
        d_pixels[pixelIndex].x0 = endState[0];
        d_pixels[pixelIndex].x1 = endState[1];
        d_pixels[pixelIndex].x2 = endState[2];
        d_pixels[pixelIndex].x3 = endState[3];
        d_pixels[pixelIndex].x4 = endState[4];
        d_pixels[pixelIndex].x5 = endState[5];
        d_pixels[pixelIndex].x6 = endState[6];
        d_pixels[pixelIndex].x7 = endState[7];
    }

    x += gridDim.x * blockDim.x;
    y += gridDim.y * blockDim.y;
}

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

#endif /* INTEGRATOR_CU */