/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#include <string.h>
#include <cuda_runtime.h>
#include "dplasma/constants.h"

/* B = alpha * op(A) + beta * B on the uplo part of B. float2 and double2
 * carry the single and double complex elements. */
template <typename T> struct tradd_ops;

template <> struct tradd_ops<float> {
    static __device__ float mul(float a, float b) { return a * b; }
    static __device__ float add(float a, float b) { return a + b; }
    static __device__ float conj(float a) { return a; }
};
template <> struct tradd_ops<double> {
    static __device__ double mul(double a, double b) { return a * b; }
    static __device__ double add(double a, double b) { return a + b; }
    static __device__ double conj(double a) { return a; }
};
template <typename T> struct tradd_complex_ops {
    static __device__ T mul(T a, T b) { T r; r.x = a.x * b.x - a.y * b.y; r.y = a.x * b.y + a.y * b.x; return r; }
    static __device__ T add(T a, T b) { T r; r.x = a.x + b.x; r.y = a.y + b.y; return r; }
    static __device__ T conj(T a) { a.y = -a.y; return a; }
};
template <> struct tradd_ops<float2>  : tradd_complex_ops<float2>  {};
template <> struct tradd_ops<double2> : tradd_complex_ops<double2> {};

/* Same blocking as lacpy: one thread per row of B walks the columns of a
 * TRADD_BLK_X x TRADD_BLK_Y block. */
#define TRADD_BLK_X 64
#define TRADD_BLK_Y 32

template <typename T>
__global__ void
dplasma_cuda_tradd_kernel(int uplo, int trans, int m, int n,
                          T alpha, const T *A, int lda,
                          T beta, T *B, int ldb)
{
    typedef tradd_ops<T> ops;
    int first_row = blockIdx.x * TRADD_BLK_X;
    int first_col = blockIdx.y * TRADD_BLK_Y;
    int end_col   = min(first_col + TRADD_BLK_Y, n);
    int i = first_row + threadIdx.x;

    if( (dplasmaLower == uplo) && (first_row + TRADD_BLK_X <= first_col) ) return;
    if( (dplasmaUpper == uplo) && (first_row >= end_col) ) return;
    if( i >= m ) return;

    int jbeg = (dplasmaUpper == uplo) ? max(first_col, i) : first_col;
    int jend = (dplasmaLower == uplo) ? min(end_col, i + 1) : end_col;
    for( int j = jbeg; j < jend; j++ ) {
        T a;
        if( dplasmaNoTrans == trans ) {
            a = A[i + (size_t)j * lda];
        } else {
            a = A[j + (size_t)i * lda];
            if( dplasmaConjTrans == trans ) a = ops::conj(a);
        }
        T *b = &B[i + (size_t)j * ldb];
        *b = ops::add(ops::mul(alpha, a), ops::mul(beta, *b));
    }
}

template <typename T>
static cudaError_t
dplasma_cuda_tradd_launch(int uplo, int trans, int m, int n,
                          const void *alpha, const void *A, int lda,
                          const void *beta, void *B, int ldb,
                          cudaStream_t stream)
{
    dim3 threads(TRADD_BLK_X);
    dim3 grid((m + TRADD_BLK_X - 1) / TRADD_BLK_X,
              (n + TRADD_BLK_Y - 1) / TRADD_BLK_Y);
    /* The host scalars need not meet the alignment of the vector types. */
    T alpha_v, beta_v;
    memcpy(&alpha_v, alpha, sizeof(T));
    memcpy(&beta_v, beta, sizeof(T));
    dplasma_cuda_tradd_kernel<T><<<grid, threads, 0, stream>>>(
        uplo, trans, m, n, alpha_v, (const T *)A, lda,
        beta_v, (T *)B, ldb);
    return cudaGetLastError();
}

extern "C" int
dplasma_cuda_tradd(int uplo, int trans, int m, int n,
                   size_t elem_size, int is_complex,
                   const void *alpha, const void *A, int lda,
                   const void *beta, void *B, int ldb,
                   cudaStream_t stream)
{
    cudaError_t rc;

    if( (m <= 0) || (n <= 0) ) return 0;

    if( is_complex ) {
        switch( elem_size ) {
        case sizeof(float2):  rc = dplasma_cuda_tradd_launch<float2> (uplo, trans, m, n, alpha, A, lda, beta, B, ldb, stream); break;
        case sizeof(double2): rc = dplasma_cuda_tradd_launch<double2>(uplo, trans, m, n, alpha, A, lda, beta, B, ldb, stream); break;
        default: return -1;
        }
    } else {
        switch( elem_size ) {
        case sizeof(float):   rc = dplasma_cuda_tradd_launch<float> (uplo, trans, m, n, alpha, A, lda, beta, B, ldb, stream); break;
        case sizeof(double):  rc = dplasma_cuda_tradd_launch<double>(uplo, trans, m, n, alpha, A, lda, beta, B, ldb, stream); break;
        default: return -1;
        }
    }
    return (cudaSuccess == rc) ? 0 : -1;
}
