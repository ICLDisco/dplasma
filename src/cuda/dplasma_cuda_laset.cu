/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#include <string.h>
#include <cuda_runtime.h>
#include "dplasma/constants.h"

/* float2 and double2 carry the single and double complex elements. */
template <typename T> struct lascal_ops {
    static __device__ T mul(T a, T b) { return a * b; }
};
template <typename T> struct lascal_complex_ops {
    static __device__ T mul(T a, T b) { T r; r.x = a.x * b.x - a.y * b.y; r.y = a.x * b.y + a.y * b.x; return r; }
};
template <> struct lascal_ops<float2>  : lascal_complex_ops<float2>  {};
template <> struct lascal_ops<double2> : lascal_complex_ops<double2> {};

/* Same blocking as lacpy: one thread per row walks the columns of a
 * LASET_BLK_X x LASET_BLK_Y block. */
#define LASET_BLK_X 64
#define LASET_BLK_Y 32

/* LAPACK laset: alpha on the strictly upper, strictly lower or both parts,
 * beta on the diagonal. */
template <typename T>
__global__ void
dplasma_cuda_laset_kernel(int uplo, int m, int n, T alpha, T beta, T *A, int lda)
{
    int first_col = blockIdx.y * LASET_BLK_Y;
    int end_col   = min(first_col + LASET_BLK_Y, n);
    int i = blockIdx.x * LASET_BLK_X + threadIdx.x;

    if( i >= m ) return;
    for( int j = first_col; j < end_col; j++ ) {
        if( i == j ) {
            A[i + (size_t)j * lda] = beta;
        } else if( (dplasmaUpperLower == uplo) ||
                   ((dplasmaUpper == uplo) && (i < j)) ||
                   ((dplasmaLower == uplo) && (i > j)) ) {
            A[i + (size_t)j * lda] = alpha;
        }
    }
}

/* A = alpha * A on the upper (i <= j), lower (i >= j) or full tile. */
template <typename T>
__global__ void
dplasma_cuda_lascal_kernel(int uplo, int m, int n, T alpha, T *A, int lda)
{
    int first_col = blockIdx.y * LASET_BLK_Y;
    int end_col   = min(first_col + LASET_BLK_Y, n);
    int i = blockIdx.x * LASET_BLK_X + threadIdx.x;

    if( i >= m ) return;
    int jbeg = (dplasmaUpper == uplo) ? max(first_col, i) : first_col;
    int jend = (dplasmaLower == uplo) ? min(end_col, i + 1) : end_col;
    for( int j = jbeg; j < jend; j++ ) {
        T *a = &A[i + (size_t)j * lda];
        *a = lascal_ops<T>::mul(alpha, *a);
    }
}

/* The host scalars need not meet the alignment of the vector types. */
template <typename T>
static cudaError_t
dplasma_cuda_laset_launch(int uplo, int m, int n, const void *alpha, const void *beta,
                          void *A, int lda, cudaStream_t stream)
{
    T alpha_v, beta_v;
    memcpy(&alpha_v, alpha, sizeof(T));
    memcpy(&beta_v, beta, sizeof(T));
    dim3 threads(LASET_BLK_X);
    dim3 grid((m + LASET_BLK_X - 1) / LASET_BLK_X,
              (n + LASET_BLK_Y - 1) / LASET_BLK_Y);
    dplasma_cuda_laset_kernel<T><<<grid, threads, 0, stream>>>(
        uplo, m, n, alpha_v, beta_v, (T *)A, lda);
    return cudaGetLastError();
}

template <typename T>
static cudaError_t
dplasma_cuda_lascal_launch(int uplo, int m, int n, const void *alpha,
                           void *A, int lda, cudaStream_t stream)
{
    T alpha_v;
    memcpy(&alpha_v, alpha, sizeof(T));
    dim3 threads(LASET_BLK_X);
    dim3 grid((m + LASET_BLK_X - 1) / LASET_BLK_X,
              (n + LASET_BLK_Y - 1) / LASET_BLK_Y);
    dplasma_cuda_lascal_kernel<T><<<grid, threads, 0, stream>>>(
        uplo, m, n, alpha_v, (T *)A, lda);
    return cudaGetLastError();
}

extern "C" int
dplasma_cuda_laset(int uplo, int m, int n,
                   size_t elem_size, int is_complex,
                   const void *alpha, const void *beta,
                   void *A, int lda, cudaStream_t stream)
{
    cudaError_t rc;

    if( (m <= 0) || (n <= 0) ) return 0;

    if( is_complex ) {
        switch( elem_size ) {
        case sizeof(float2):  rc = dplasma_cuda_laset_launch<float2> (uplo, m, n, alpha, beta, A, lda, stream); break;
        case sizeof(double2): rc = dplasma_cuda_laset_launch<double2>(uplo, m, n, alpha, beta, A, lda, stream); break;
        default: return -1;
        }
    } else {
        switch( elem_size ) {
        case sizeof(float):   rc = dplasma_cuda_laset_launch<float> (uplo, m, n, alpha, beta, A, lda, stream); break;
        case sizeof(double):  rc = dplasma_cuda_laset_launch<double>(uplo, m, n, alpha, beta, A, lda, stream); break;
        default: return -1;
        }
    }
    return (cudaSuccess == rc) ? 0 : -1;
}

extern "C" int
dplasma_cuda_lascal(int uplo, int m, int n,
                    size_t elem_size, int is_complex,
                    const void *alpha, void *A, int lda,
                    cudaStream_t stream)
{
    cudaError_t rc;

    if( (m <= 0) || (n <= 0) ) return 0;

    if( is_complex ) {
        switch( elem_size ) {
        case sizeof(float2):  rc = dplasma_cuda_lascal_launch<float2> (uplo, m, n, alpha, A, lda, stream); break;
        case sizeof(double2): rc = dplasma_cuda_lascal_launch<double2>(uplo, m, n, alpha, A, lda, stream); break;
        default: return -1;
        }
    } else {
        switch( elem_size ) {
        case sizeof(float):   rc = dplasma_cuda_lascal_launch<float> (uplo, m, n, alpha, A, lda, stream); break;
        case sizeof(double):  rc = dplasma_cuda_lascal_launch<double>(uplo, m, n, alpha, A, lda, stream); break;
        default: return -1;
        }
    }
    return (cudaSuccess == rc) ? 0 : -1;
}
