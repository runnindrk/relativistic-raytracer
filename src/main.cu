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

#include "background.cu"
#include "camera.cu"
#include "christoffel_symbols.cu"
#include "integrator.cu"

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

int ConvertStateToPixel(double x, double y,  double z, int &px, int &py)
{
    double r = sqrt(x * x + y * y + z * z);

    /* Rays needs to be at background, otherwise it hit nothing. */
    if (r < 24.9)
    {
        return -1;
    }

    /* Convert Cartesian (x,y,z) to spherical (r, theta, phi)
     * - r     : radial distance
     * - phi   : azimuthal angle in XY plane from +X toward +Y [0, 2*PI)
     * - theta : polar angle measured from +Z axis [0, PI]
     * Equirectangular map: phi -> px, theta -> py
    */
    
    /* in [0, PI] */
    double theta = acos(z / r);
    /* in (-PI, PI] */
    double phi   = atan2(y, x);
    
    /* normalize phi to [0, 2*PI) */
    if (phi < 0.0)
    {
        phi += 2 * M_PI;
    }

    /* convert to pixel coordinates (equirectangular projection) */
    px = (int)((phi / (2.0 * M_PI)) * (double)BACKGROUND_HORIZONTAL_PIXELS);
    py = (int)((theta / M_PI) * (double)BACKGROUND_VERTICAL_PIXELS);

    return 0;
}

int GetImage(Pixel* h_pixels)
{
    /* Produce a cropped image (CAMERA_HORIZONTAL_PIXELS x CAMERA_VERTICAL_PIXELS) by sampling the existing background
     * at the pixel coordinates returned by ConvertStateToPixel(x, y, z, px, py).
     */

    /* Buffer the background */
    uint32_t* background = ReadBackground();
    if (!background) 
    {
        printf("GetImage: failed to read background\n");
        return -1;
    }

    size_t out_pixels = (size_t)CAMERA_HORIZONTAL_PIXELS * (size_t)CAMERA_VERTICAL_PIXELS;
    uint8_t* out_buf = (uint8_t*)malloc(out_pixels * 3);
    if (!out_buf) 
    {
        printf("GetImage: failed to allocate output buffer\n");
        free(background);
        return -1;
    }

    /* For each input pixel, map its x, y, z to a background pixel. */
    for (int y = 0; y < CAMERA_VERTICAL_PIXELS; ++y) 
    {
        for (int x = 0; x < CAMERA_HORIZONTAL_PIXELS; ++x) 
        {
            size_t in_idx = (size_t)y * CAMERA_HORIZONTAL_PIXELS + x;
            int bx = 0;
            int by = 0;

            int res = ConvertStateToPixel(h_pixels[in_idx].x1, h_pixels[in_idx].x2, h_pixels[in_idx].x3, bx, by);
            if (res == -1)
            {
                /* Invalid angles; set black */
                out_buf[((size_t)y * CAMERA_HORIZONTAL_PIXELS + (size_t)x) * 3 + 0] = 0;
                out_buf[((size_t)y * CAMERA_HORIZONTAL_PIXELS + (size_t)x) * 3 + 1] = 0;
                out_buf[((size_t)y * CAMERA_HORIZONTAL_PIXELS + (size_t)x) * 3 + 2] = 0;
                continue;
            }

            else
            {
                uint8_t r = 0, g = 0, b = 0;
                if (bx >= 0 && bx < BACKGROUND_HORIZONTAL_PIXELS && by >= 0 && by < BACKGROUND_VERTICAL_PIXELS) 
                {
                    uint32_t bg = background[(size_t)by * BACKGROUND_HORIZONTAL_PIXELS + (size_t)bx];

                    /* assume background is 0xAARRGGBB or 0xRRGGBB; pick RGB bytes */
                    r = (uint8_t)((bg >> 16) & 0xFF);
                    g = (uint8_t)((bg >> 8) & 0xFF);
                    b = (uint8_t)((bg) & 0xFF);
                }
                
                size_t out_idx = ((size_t)y * CAMERA_HORIZONTAL_PIXELS + (size_t)x) * 3;
                out_buf[out_idx + 0] = r;
                out_buf[out_idx + 1] = g;
                out_buf[out_idx + 2] = b;

                // printf("GetImage: Pixel (%d, %d) -> Background Pixel (%d, %d) Color (%d, %d, %d)\n", 
                //     x, y, bx, by, (int)r, (int)g, (int)b);
            }
        }
    }

    free(background);

    /* Write TIFF of the cropped section */
    TIFF* tif = TIFFOpen("output/output.tif", "w");
    if (!tif) 
    {
        printf("GetImage: TIFFOpen failed\n");
        free(out_buf);
        return -1;
    }

    TIFFSetField(tif, TIFFTAG_IMAGEWIDTH,  CAMERA_HORIZONTAL_PIXELS);
    TIFFSetField(tif, TIFFTAG_IMAGELENGTH, CAMERA_VERTICAL_PIXELS);
    TIFFSetField(tif, TIFFTAG_SAMPLESPERPIXEL, 3);
    TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 8);
    TIFFSetField(tif, TIFFTAG_ORIENTATION, ORIENTATION_TOPLEFT);
    TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_RGB);
    TIFFSetField(tif, TIFFTAG_PLANARCONFIG, PLANARCONFIG_CONTIG);
    TIFFSetField(tif, TIFFTAG_ROWSPERSTRIP, CAMERA_VERTICAL_PIXELS);

    for (uint32_t row = 0; row < (uint32_t)CAMERA_VERTICAL_PIXELS; ++row) 
    {
        tsize_t res = TIFFWriteScanline(tif, out_buf + (size_t)row * CAMERA_HORIZONTAL_PIXELS * 3, row, 0);
        if (res < 0) 
        {
            printf("GetImage: TIFFWriteScanline failed at row %u\n", row);
            TIFFClose(tif);
            free(out_buf);
            return -1;
        }
    }

    TIFFClose(tif);
    free(out_buf);
    return 0;
}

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