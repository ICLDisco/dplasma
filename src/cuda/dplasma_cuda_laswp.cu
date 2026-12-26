/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#include <cuda_runtime.h>
#include "dplasma_laswp.h"

/* The rows of a column-major tile are strided, so there is nothing to
 * coalesce: each block moves one row of the map, its threads walking the
 * columns. The map lives on the device, so the blocks past the number of
 * pairs leave at once. */
#define LASWP_THREADS 128

template <typename T>
__global__ void
dplasma_cuda_laswp_kernel(int mode, const int *map, int mb, int lo, int hi, int ncols,
                          const T *src, int lds, T *dst, int ldd)
{
    const int *top = DPLASMA_LASWP_MAP_TOP(map);
    const int *pair_row = DPLASMA_LASWP_MAP_PAIR_ROW(map, mb);
    const int *pair_src = DPLASMA_LASWP_MAP_PAIR_SRC(map, mb);
    int e = blockIdx.x;
    int key, drow, srow;

    if( DPLASMA_LASWP_SCATTER == mode ) {
        if( e >= DPLASMA_LASWP_MAP_NPAIRS(map) ) return;
        key = pair_row[e];
    } else {
        key = top[e];
    }
    if( (key < lo) || (key >= hi) ) return;
    drow = (DPLASMA_LASWP_SCATTER == mode) ? key - lo : e;
    srow = (DPLASMA_LASWP_GATHER == mode) ? key - lo
         : (DPLASMA_LASWP_MERGE == mode) ? e : pair_src[e];
    for( int j = threadIdx.x; j < ncols; j += blockDim.x ) {
        dst[drow + (size_t)j * ldd] = src[srow + (size_t)j * lds];
    }
}

template <typename T>
static cudaError_t
dplasma_cuda_laswp_launch(int mode, const int *map, int mb, int nblocks, int lo, int hi,
                          int ncols, const void *src, int lds, void *dst, int ldd,
                          cudaStream_t stream)
{
    dplasma_cuda_laswp_kernel<T><<<nblocks, LASWP_THREADS, 0, stream>>>(
        mode, map, mb, lo, hi, ncols, (const T *)src, lds, (T *)dst, ldd);
    return cudaGetLastError();
}

extern "C" int
dplasma_cuda_laswp_rows(int mode, const int *map, int mb, int ntop, int lo, int hi,
                        int ncols, size_t elem_size,
                        const void *src, int lds, void *dst, int ldd,
                        cudaStream_t stream)
{
    /* Without the number of pairs on the host, a scatter covers all of them. */
    int nblocks = (DPLASMA_LASWP_SCATTER == mode) ? mb : ntop;
    cudaError_t rc;

    if( (nblocks <= 0) || (ncols <= 0) || (lo >= hi) ) return 0;
    switch( elem_size ) {
    case sizeof(float):   rc = dplasma_cuda_laswp_launch<float>  (mode, map, mb, nblocks, lo, hi, ncols, src, lds, dst, ldd, stream); break;
    case sizeof(double):  rc = dplasma_cuda_laswp_launch<double> (mode, map, mb, nblocks, lo, hi, ncols, src, lds, dst, ldd, stream); break;
    case sizeof(double2): rc = dplasma_cuda_laswp_launch<double2>(mode, map, mb, nblocks, lo, hi, ncols, src, lds, dst, ldd, stream); break;
    default: return -1;
    }
    return (cudaSuccess == rc) ? 0 : -1;
}
