// ================================================================================================================= //
//
// Copyright (c) 2026 runnindrk
// This file is part of a fun project.
// 
// ================================================================================================================= //

#ifndef BACKGROUND_CU
#define BACKGROUND_CU

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Includes */

/* Standard includes */

#include <tiffio.h>

/* Local includes */

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Defines */

#define BACKGROUND_HORIZONTAL_PIXELS 6000
#define BACKGROUND_VERTICAL_PIXELS   3000

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */
/* Background */

uint32_t* ReadBackground() 
{
    uint32_t  width = 0;
    uint32_t  height = 0;
    uint32_t* raster = nullptr;

    TIFF* tif = TIFFOpen("images/eso0932a.tif", "r");
    if (!tif) 
    {
        printf("Could not open TIFF file.\n");
        return raster;
    }
    
    TIFFGetField(tif, TIFFTAG_IMAGEWIDTH, &width);
    TIFFGetField(tif, TIFFTAG_IMAGELENGTH, &height);

    unsigned long long pixels = (unsigned long long)width * (unsigned long long)height;
    printf("Background size: %u x %u = %llu pixels\n", width, height, pixels);

    raster = (uint32_t*) _TIFFmalloc(width * height * sizeof(uint32_t));
    if (!raster) 
    {
        printf("Could not allocate memory.\n");
        TIFFClose(tif);
        return raster;
    }

    if (!TIFFReadRGBAImage(tif, width, height, raster, 0)) 
    {
        printf("Failed to read TIFF image.\n");
        _TIFFfree(raster);
        raster = nullptr;
        TIFFClose(tif);
        return raster;
    }

    TIFFClose(tif);
    return raster;
}

/* ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ */

#endif /* BACKGROUND_CU */