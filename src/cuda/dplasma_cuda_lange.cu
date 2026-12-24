/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#include <cuda_runtime.h>
#include "dplasma/constants.h"

/* Tile norms, accumulated into the work array W of the norm JDFs on the
 * device. They follow the CORE kernels the CPU bodies call: see
 * dplasma_cuda_tile_norm() for which one each operation stands for. float2
 * and double2 carry the single and double complex elements; R is the real
 * type of W. */
template <typename T, typename R> struct norm_ops {
    static __device__ R abs(T a) { return fabs(a); }
    static __device__ R re(T a) { return a; }
    static __device__ R im(T a) { return 0; }
    static const bool is_complex = false;
};
template <> struct norm_ops<float2, float> {
    static __device__ float abs(float2 a) { return hypotf(a.x, a.y); }
    static __device__ float re(float2 a) { return a.x; }
    static __device__ float im(float2 a) { return a.y; }
    static const bool is_complex = true;
};
template <> struct norm_ops<double2, double> {
    static __device__ double abs(double2 a) { return hypot(a.x, a.y); }
    static __device__ double re(double2 a) { return a.x; }
    static __device__ double im(double2 a) { return a.y; }
    static const bool is_complex = true;
};

/* Whether (i, j) is in the uplo part of the tile. */
static __device__ inline bool
in_uplo(int uplo, int i, int j)
{
    return (dplasmaUpperLower == uplo) ||
           ((dplasmaUpper == uplo) && (i <= j)) ||
           ((dplasmaLower == uplo) && (i >= j));
}

/* |A(i,j)| as the CORE kernels count it: a unit diagonal is made of ones, and
 * a Hermitian one of its real parts. */
template <typename T, typename R>
static __device__ inline R
elem_abs(int diag, int mtype, const T *A, int lda, int i, int j)
{
    typedef norm_ops<T, R> ops;
    if( i == j ) {
        if( dplasmaUnit == diag ) return (R)1;
        if( dplasmaHermitian == mtype ) return fabs(ops::re(A[i + (size_t)j * lda]));
    }
    return ops::abs(A[i + (size_t)j * lda]);
}

#define NORM_THREADS 256

/* Reduction across the block, returned to every thread. Shared memory only,
 * so that it does not depend on the width of a warp. */
template <typename R>
static __device__ inline R
block_reduce(R v, bool is_max)
{
    __shared__ R buf[NORM_THREADS];
    buf[threadIdx.x] = v;
    __syncthreads();
    for( int s = NORM_THREADS / 2; s > 0; s /= 2 ) {
        if( (int)threadIdx.x < s ) {
            buf[threadIdx.x] = is_max ? fmax(buf[threadIdx.x], buf[threadIdx.x + s])
                                      : buf[threadIdx.x] + buf[threadIdx.x + s];
        }
        __syncthreads();
    }
    R r = buf[0];
    __syncthreads();
    return r;
}

/* Max norm, CORE_zlange/zlantr/zlansy/zlanhe: W[0] = max(W[0], max |A|). */
template <typename T, typename R>
__global__ void
tile_max_kernel(int uplo, int diag, int mtype, int m, int n,
                const T *A, int lda, R *W, int init)
{
    R v = 0;
    for( size_t k = threadIdx.x; k < (size_t)m * n; k += NORM_THREADS ) {
        int i = k % m, j = k / m;
        if( in_uplo(uplo, i, j) ) v = fmax(v, elem_abs<T, R>(diag, mtype, A, lda, i, j));
    }
    v = block_reduce(v, true);
    if( 0 == threadIdx.x ) {
        W[0] = init ? v : fmax(W[0], v);
    }
}

/* Frobenius norm, CORE_zgessq/ztrssq/zsyssq/zhessq: (W[0], W[1]) is the
 * (scale, sumsq) couple, updated with the tile. Each real and imaginary part
 * counts on its own, twice off the diagonal of a symmetric or Hermitian tile,
 * and only the real part on the diagonal of a Hermitian one. */
template <typename T, typename R>
static __device__ inline void
ssq_parts(int diag, int mtype, const T *A, int lda, int i, int j,
          R *v, int *nv, R *w)
{
    typedef norm_ops<T, R> ops;
    R weight = ((i != j) && (dplasmaGeneral != mtype)) ? (R)2 : (R)1;
    *nv = 0;
    if( (i == j) && (dplasmaUnit == diag) ) {
        v[(*nv)++] = 1; *w = weight;
        return;
    }
    T a = A[i + (size_t)j * lda];
    v[(*nv)++] = fabs(ops::re(a));
    if( ops::is_complex && !((i == j) && (dplasmaHermitian == mtype)) ) {
        v[(*nv)++] = fabs(ops::im(a));
    }
    *w = weight;
}

template <typename T, typename R>
__global__ void
tile_ssq_kernel(int uplo, int diag, int mtype, int m, int n,
                const T *A, int lda, R *W, int init)
{
    __shared__ R scale_s;
    R v[2], w, amax = 0, sum = 0;
    int nv;

    for( size_t k = threadIdx.x; k < (size_t)m * n; k += NORM_THREADS ) {
        int i = k % m, j = k / m;
        if( !in_uplo(uplo, i, j) ) continue;
        ssq_parts<T, R>(diag, mtype, A, lda, i, j, v, &nv, &w);
        for( int c = 0; c < nv; c++ ) amax = fmax(amax, v[c]);
    }
    amax = block_reduce(amax, true);
    if( 0 == threadIdx.x ) scale_s = amax;
    __syncthreads();
    amax = scale_s;

    if( amax > 0 ) {
        for( size_t k = threadIdx.x; k < (size_t)m * n; k += NORM_THREADS ) {
            int i = k % m, j = k / m;
            if( !in_uplo(uplo, i, j) ) continue;
            ssq_parts<T, R>(diag, mtype, A, lda, i, j, v, &nv, &w);
            for( int c = 0; c < nv; c++ ) {
                R r = v[c] / amax;
                sum += w * r * r;
            }
        }
    }
    sum = block_reduce(sum, false);

    if( 0 == threadIdx.x ) {
        R scale = init ? (R)0 : W[0];
        R sumsq = init ? (R)1 : W[1];
        if( amax > 0 ) {
            if( scale < amax ) {
                R r = scale / amax;
                sumsq = sum + sumsq * r * r;
                scale = amax;
            } else {
                R r = amax / scale;
                sumsq = sumsq + sum * r * r;
            }
        }
        W[0] = scale;
        W[1] = sumsq;
    }
}

/* Row sums, CORE_dzasum(Rowwise)/ztrasm(Rowwise): W[i] += sum_j |A(i,j)|.
 * For a symmetric tile stored in its uplo part, the off-diagonal elements
 * also count in the row of their mirror, as CORE_dzasum does when given an
 * uplo. init > 0 zeroes W[0..init-1] first. */
template <typename T, typename R>
__global__ void
tile_rowsum_kernel(int uplo, int diag, int mtype, int m, int n,
                   const T *A, int lda, R *W, int init)
{
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if( i >= max(m, init) ) return;
    R s = (i < init) ? (R)0 : W[i];
    if( i < m ) {
        for( int j = 0; j < n; j++ ) {
            if( in_uplo(uplo, i, j) ) s += elem_abs<T, R>(diag, mtype, A, lda, i, j);
        }
        if( (dplasmaGeneral != mtype) && (i < n) ) {
            for( int k = 0; k < m; k++ ) {
                if( (k != i) && in_uplo(uplo, k, i) ) s += elem_abs<T, R>(diag, mtype, A, lda, k, i);
            }
        }
    }
    W[i] = s;
}

/* Column sums, CORE_dzasum(Columnwise)/ztrasm(Columnwise):
 * W[j] += sum_i |A(i,j)|, one block per column. init > 0 zeroes
 * W[0..init-1] first. */
template <typename T, typename R>
__global__ void
tile_colsum_kernel(int uplo, int diag, int mtype, int m, int n,
                   const T *A, int lda, R *W, int init)
{
    int j = blockIdx.x;
    R s = 0;
    if( j < n ) {
        for( int i = threadIdx.x; i < m; i += NORM_THREADS ) {
            if( in_uplo(uplo, i, j) ) s += elem_abs<T, R>(diag, mtype, A, lda, i, j);
        }
    }
    s = block_reduce(s, false);
    if( 0 == threadIdx.x ) {
        W[j] = s + ((j < init) ? (R)0 : W[j]);
    }
}

template <typename T, typename R>
static cudaError_t
tile_norm_launch(int norm, int uplo, int diag, int mtype, int m, int n,
                 const void *A, int lda, void *W, int init, cudaStream_t stream)
{
    const T *a = (const T *)A;
    R *w = (R *)W;
    switch( norm ) {
    case dplasmaMaxNorm:
        tile_max_kernel<T, R><<<1, NORM_THREADS, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init);
        break;
    case dplasmaFrobeniusNorm:
        tile_ssq_kernel<T, R><<<1, NORM_THREADS, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init);
        break;
    case dplasmaInfNorm: {
        int rows = (m > init) ? m : init;
        if( 0 == rows ) break;
        tile_rowsum_kernel<T, R><<<(rows + 127) / 128, 128, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init);
        break;
    }
    case dplasmaOneNorm: {
        int cols = (n > init) ? n : init;
        if( 0 == cols ) break;
        tile_colsum_kernel<T, R><<<cols, NORM_THREADS, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init);
        break;
    }
    default:
        return cudaErrorInvalidValue;
    }
    return cudaGetLastError();
}

extern "C" int
dplasma_cuda_tile_norm(int norm, int uplo, int diag, int mtype, int m, int n,
                       size_t elem_size, int is_complex,
                       const void *A, int lda, void *W, int init,
                       cudaStream_t stream)
{
    cudaError_t rc;

    if( m < 0 || n < 0 ) return -1;
    if( (0 == m || 0 == n) ) {
        /* Nothing to read, but W may still have to be initialized. */
        m = n = 0;
    }

    if( is_complex ) {
        switch( elem_size ) {
        case sizeof(float2):  rc = tile_norm_launch<float2, float>  (norm, uplo, diag, mtype, m, n, A, lda, W, init, stream); break;
        case sizeof(double2): rc = tile_norm_launch<double2, double>(norm, uplo, diag, mtype, m, n, A, lda, W, init, stream); break;
        default: return -1;
        }
    } else {
        switch( elem_size ) {
        case sizeof(float):   rc = tile_norm_launch<float, float>   (norm, uplo, diag, mtype, m, n, A, lda, W, init, stream); break;
        case sizeof(double):  rc = tile_norm_launch<double, double> (norm, uplo, diag, mtype, m, n, A, lda, W, init, stream); break;
        default: return -1;
        }
    }
    return (cudaSuccess == rc) ? 0 : -1;
}
