// ================================================================================================================= //
//
// Copyright (c) 2026 runnindrk
// This file is part of a fun project.
//
// ================================================================================================================= //

#ifndef MAIN_CU
#define MAIN_CU

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Includes */

/* Standard includes */

#include <stdio.h>
#include <cuda.h>

/* Local includes */

#include "camera.cu"
#include "integrator.cu"
#include "image.cu"

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Main function */

int main()
{
    /* ------------------------------------------------------------------------------------------------------------- */
    /* Initialize CUDA and get device count */

    int deviceCount = 0;
    cudaError_t error_id = cudaGetDeviceCount(&deviceCount);

    if (error_id != cudaSuccess)
    {
        printf("cudaGetDeviceCount returned %d\n-> %s\n", (int)error_id, cudaGetErrorString(error_id));
        return -1;
    }

    if (deviceCount == 0)
    {
        printf("No CUDA devices found.\n");
    }
    else
    {
        printf("Number of CUDA devices: %d\n", deviceCount);

        for (int dev = 0; dev < deviceCount; ++dev)
        {
            cudaDeviceProp deviceProp;
            cudaGetDeviceProperties(&deviceProp, dev);
            printf("Device %d: %s\n", dev, deviceProp.name);
        }
    }

    /* ------------------------------------------------------------------------------------------------------------- */
    /* Raytracing code */

    size_t numPoints = (size_t)CAMERA_HORIZONTAL_PIXELS * (size_t)CAMERA_VERTICAL_PIXELS;

    Pixel* d_pixels = nullptr;
    cudaError_t err = cudaMalloc((void**)&d_pixels, numPoints * sizeof(Pixel));
    if (err != cudaSuccess)
    {
        printf("cudaMalloc failed: %s\n", cudaGetErrorString(err));
        return -1;
    }

    /* optional: zero-initialize device buffer */
    err = cudaMemset(d_pixels, 0, numPoints * sizeof(Pixel));
    if (err != cudaSuccess)
    {
        printf("cudaMemset failed: %s\n", cudaGetErrorString(err));
        cudaFree(d_pixels);
        return -1;
    }

    /* Host-side buffer */
    Pixel* h_pixels = (Pixel*)malloc(numPoints * sizeof(Pixel));
    if (!h_pixels)
    {
        printf("Host malloc failed\n");
        cudaFree(d_pixels);
        return -1;
    }

    Pixel* d_pixels_init = nullptr;
    err = cudaMalloc((void**)&d_pixels_init, numPoints * sizeof(Pixel));
    if (err != cudaSuccess)
    {
        printf("cudaMalloc failed: %s\n", cudaGetErrorString(err));
        return -1;
    }

    /* optional: zero-initialize device buffer */
    err = cudaMemset(d_pixels_init, 0, numPoints * sizeof(Pixel));
    if (err != cudaSuccess)
    {
        printf("cudaMemset failed: %s\n", cudaGetErrorString(err));
        cudaFree(d_pixels_init);
        return -1;
    }

    /* Host-side buffer */
    Pixel* h_pixels_init = (Pixel*)malloc(numPoints * sizeof(Pixel));
    if (!h_pixels_init)
    {
        printf("Host malloc failed\n");
        cudaFree(d_pixels_init);
        return -1;
    }

    memset(h_pixels, 0, numPoints * sizeof(Pixel));
    cudaMemcpy(d_pixels, h_pixels, numPoints * sizeof(Pixel), cudaMemcpyHostToDevice);
    memset(h_pixels_init, 0, numPoints * sizeof(Pixel));
    cudaMemcpy(d_pixels_init, h_pixels_init, numPoints * sizeof(Pixel), cudaMemcpyHostToDevice);

    /* ------------------------------------------------------------------------------------------------------------- */
    /* Launch ray tracing kernel */

    /* NOTE: remember to cudaFree(d_pixels) after the kernel has finished executing */
    printf("Running ray tracing kernel ...\n");

    /* The product must not exceed 1024 threads */
    const int threadsPerBlock_x = 32;
    const int threadsPerBlock_y = 16;

    /* total number of blocks needed to cover numPoints */
    size_t blocksNeeded_x = (CAMERA_HORIZONTAL_PIXELS + threadsPerBlock_x - 1) / threadsPerBlock_x;
    size_t blocksNeeded_y = (CAMERA_VERTICAL_PIXELS + threadsPerBlock_y - 1) / threadsPerBlock_y;

    /* align to nearest (round-up) multiple of 32 */
    auto align32 = [](size_t v)
    {
        return ((v + 31) / 32) * 32;
    };

    blocksNeeded_x = align32(blocksNeeded_x);
    blocksNeeded_y = align32(blocksNeeded_y);

    dim3 grid(blocksNeeded_x, blocksNeeded_y);
    dim3 block(threadsPerBlock_x, threadsPerBlock_y);

    /* Launch kernel with a 2D grid */
    RayTracingKernel<<<grid, block>>>(d_pixels_init, d_pixels);

    /* ------------------------------------------------------------------------------------------------------------- */
    /* Post kernel code */

    /* wait for kernel to finish */
    err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
        printf("cudaDeviceSynchronize failed: %s\n", cudaGetErrorString(err));
        cudaFree(d_pixels);
        cudaFree(d_pixels_init);
        return -1;
    }

    err = cudaMemcpy(h_pixels, d_pixels, numPoints * sizeof(Pixel), cudaMemcpyDeviceToHost);
    if (err != cudaSuccess) {
        printf("cudaMemcpy (D2H) failed: %s\n", cudaGetErrorString(err));
        free(h_pixels);
        cudaFree(d_pixels);
        return -1;
    }

    err = cudaMemcpy(h_pixels_init, d_pixels_init, numPoints * sizeof(Pixel), cudaMemcpyDeviceToHost);
    if (err != cudaSuccess) {
        printf("cudaMemcpy (D2H) failed: %s\n", cudaGetErrorString(err));
        free(h_pixels_init);
        cudaFree(d_pixels_init);
        return -1;
    }

    // for (size_t i = 0; i < CAMERA_VERTICAL_PIXELS; ++i)
    // {
    //     for (size_t j = 0; j < CAMERA_HORIZONTAL_PIXELS; ++j)
    //     {
    //         int idx = i * CAMERA_HORIZONTAL_PIXELS + j;
    //         Pixel &p_init = h_pixels_init[idx];
    //         printf("INIT_STATE: %d, %d, %f, %f, %f, %f, %f, %f, %f, %f\n",
    //             (int)p_init.x,
    //             (int)p_init.y,
    //             (double)p_init.x0,
    //             (double)p_init.x1,
    //             (double)p_init.x2,
    //             (double)p_init.x3,
    //             (double)p_init.x4,
    //             (double)p_init.x5,
    //             (double)p_init.x6,
    //             (double)p_init.x7);

    //         Pixel &p = h_pixels[idx];
    //         printf("FINAL_STATE: %d, %d, %f, %f, %f, %f, %f, %f, %f, %f\n",
    //             (int)p.x,
    //             (int)p.y,
    //             (double)p.x0,
    //             (double)p.x1,
    //             (double)p.x2,
    //             (double)p.x3,
    //             (double)p.x4,
    //             (double)p.x5,
    //             (double)p.x6,
    //             (double)p.x7);

    //         printf("\n");
    //     }
    // }

    /* ------------------------------------------------------------------------------------------------------------- */
    /* Imaging */

    printf("Producing image ...\n");
    GetImage(h_pixels);

    /* ------------------------------------------------------------------------------------------------------------- */

    free(h_pixels);
    cudaFree(d_pixels);
    free(h_pixels_init);
    cudaFree(d_pixels_init);
    return 0;
}

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

#endif /* MAIN_CU */
