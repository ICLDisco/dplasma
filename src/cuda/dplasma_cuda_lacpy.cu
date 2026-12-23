/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#include <cuda_runtime.h>
#include "dplasma/constants.h"

/* A copy moves bits, so an element only needs a type of the right size:
 * single complex travels as a double, double complex as a double2. */
/* Each block copies a LACPY_BLK_X x LACPY_BLK_Y block of the matrix, one
 * thread per row walking the columns, so that a warp reads and writes
 * consecutive elements of a column. */
#define LACPY_BLK_X 64
#define LACPY_BLK_Y 32

template <typename T>
__global__ void
dplasma_cuda_lacpy_kernel(int uplo, int m, int n,
                          const T *A, int lda, T *B, int ldb)
{
    int first_row = blockIdx.x * LACPY_BLK_X;
    int first_col = blockIdx.y * LACPY_BLK_Y;
    int end_col   = min(first_col + LACPY_BLK_Y, n);
    int i = first_row + threadIdx.x;

    /* Blocks with nothing of the triangle leave at once. */
    if( (dplasmaLower == uplo) && (first_row + LACPY_BLK_X <= first_col) ) return;
    if( (dplasmaUpper == uplo) && (first_row >= end_col) ) return;
    if( i >= m ) return;

    int jbeg = (dplasmaUpper == uplo) ? max(first_col, i) : first_col;
    int jend = (dplasmaLower == uplo) ? min(end_col, i + 1) : end_col;
    for( int j = jbeg; j < jend; j++ ) {
        B[i + (size_t)j * ldb] = A[i + (size_t)j * lda];
    }
}

template <typename T>
static cudaError_t
dplasma_cuda_lacpy_launch(int uplo, int m, int n,
                          const void *A, int lda, void *B, int ldb,
                          cudaStream_t stream)
{
    dim3 threads(LACPY_BLK_X);
    dim3 grid((m + LACPY_BLK_X - 1) / LACPY_BLK_X,
              (n + LACPY_BLK_Y - 1) / LACPY_BLK_Y);
    dplasma_cuda_lacpy_kernel<T><<<grid, threads, 0, stream>>>(
        uplo, m, n, (const T *)A, lda, (T *)B, ldb);
    return cudaGetLastError();
}

extern "C" int
dplasma_cuda_lacpy(int uplo, int m, int n, size_t elem_size,
                   const void *A, int lda, void *B, int ldb,
                   cudaStream_t stream)
{
    cudaError_t rc;

    if( (m <= 0) || (n <= 0) ) return 0;

    if( dplasmaUpperLower == uplo ) {
        rc = cudaMemcpy2DAsync(B, ldb * elem_size, A, lda * elem_size,
                               m * elem_size, n, cudaMemcpyDeviceToDevice, stream);
        return (cudaSuccess == rc) ? 0 : -1;
    }
    switch( elem_size ) {
    case sizeof(float):   rc = dplasma_cuda_lacpy_launch<float>  (uplo, m, n, A, lda, B, ldb, stream); break;
    case sizeof(double):  rc = dplasma_cuda_lacpy_launch<double> (uplo, m, n, A, lda, B, ldb, stream); break;
    case sizeof(double2): rc = dplasma_cuda_lacpy_launch<double2>(uplo, m, n, A, lda, B, ldb, stream); break;
    default: return -1;
    }
    return (cudaSuccess == rc) ? 0 : -1;
}
