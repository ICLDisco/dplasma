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

/* The max and Frobenius norms split the columns of a tile over up to
 * NORM_MAX_BLOCKS blocks. Each block leaves its partial result in the scratch
 * of the stream, and the last block to finish combines them, in the order of
 * the blocks, into W. */
#define NORM_MAX_BLOCKS 64
#define NORM_SCRATCH_COUNT (2 * NORM_MAX_BLOCKS * sizeof(double))

/* Larger of two values; NaN if either one is, as LAPACK's max norm. */
template <typename R>
static __device__ inline R
nan_max(R a, R b)
{
    return (a > b || isnan(a)) ? a : b;
}

enum { REDUCE_SUM, REDUCE_MAX, REDUCE_NANMAX };

/* Reduction across the block, returned to every thread. Shared memory only,
 * so that it does not depend on the width of a warp. REDUCE_MAX drops NaN,
 * REDUCE_NANMAX keeps it. */
template <typename R>
static __device__ inline R
block_reduce(R v, int op)
{
    __shared__ R buf[NORM_THREADS];
    buf[threadIdx.x] = v;
    __syncthreads();
    for( int s = NORM_THREADS / 2; s > 0; s /= 2 ) {
        if( (int)threadIdx.x < s ) {
            R a = buf[threadIdx.x], b = buf[threadIdx.x + s];
            buf[threadIdx.x] = (REDUCE_SUM == op) ? a + b
                             : (REDUCE_MAX == op) ? fmax(a, b) : nan_max(a, b);
        }
        __syncthreads();
    }
    R r = buf[0];
    __syncthreads();
    return r;
}

/* Thread 0 of each block stores nv partial results at part[nv * blockIdx.x];
 * returns true, to every thread, in the last block to do so. The counter
 * wraps back to 0 for the next kernel on the stream. */
template <typename R>
static __device__ inline bool
store_partial(R *part, const R *v, int nv, unsigned int *count)
{
    __shared__ bool last;
    if( 0 == threadIdx.x ) {
        for( int c = 0; c < nv; c++ ) part[nv * blockIdx.x + c] = v[c];
        __threadfence();
        last = (gridDim.x - 1 == atomicInc(count, gridDim.x - 1));
    }
    __syncthreads();
    return last;
}

/* Max norm, CORE_zlange/zlantr/zlansy/zlanhe: W[0] = max(W[0], max |A|),
 * NaN if any element is. */
template <typename T, typename R>
__global__ void
tile_max_kernel(int uplo, int diag, int mtype, int m, int n,
                const T *A, int lda, R *W, int init,
                R *part, unsigned int *count)
{
    R v = 0;
    for( int j = blockIdx.x; j < n; j += gridDim.x ) {
        for( int i = threadIdx.x; i < m; i += NORM_THREADS ) {
            if( in_uplo(uplo, i, j) ) v = nan_max(v, elem_abs<T, R>(diag, mtype, A, lda, i, j));
        }
    }
    v = block_reduce(v, REDUCE_NANMAX);
    if( store_partial(part, &v, 1, count) && (0 == threadIdx.x) ) {
        const volatile R *p = part;
        R r = p[0];
        for( unsigned int b = 1; b < gridDim.x; b++ ) r = nan_max(r, (R)p[b]);
        W[0] = init ? r : nan_max(W[0], r);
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

/* Adds the couple (s, q) to (scale, sumsq), as sumsq_update_2(). When both
 * scales are 0, the sums are still added, so that a NaN in q is kept. */
template <typename R>
static __device__ inline void
ssq_merge(R *scale, R *sumsq, R s, R q)
{
    if( *scale < s ) {
        R r = *scale / s;
        *sumsq = q + *sumsq * r * r;
        *scale = s;
    } else if( *scale > 0 ) {
        R r = s / *scale;
        *sumsq += q * r * r;
    } else {
        *sumsq += q;
    }
}

template <typename T, typename R>
__global__ void
tile_ssq_kernel(int uplo, int diag, int mtype, int m, int n,
                const T *A, int lda, R *W, int init,
                R *part, unsigned int *count)
{
    R v[2], w, amax = 0, sum = 0;
    int nv;

    for( int j = blockIdx.x; j < n; j += gridDim.x ) {
        for( int i = threadIdx.x; i < m; i += NORM_THREADS ) {
            if( !in_uplo(uplo, i, j) ) continue;
            ssq_parts<T, R>(diag, mtype, A, lda, i, j, v, &nv, &w);
            for( int c = 0; c < nv; c++ ) amax = fmax(amax, v[c]);
        }
    }
    amax = block_reduce(amax, REDUCE_MAX);

    /* fmax drops NaN, so a NaN only shows in the sum. Without a scale, the
     * sum is that of the squares, 0 unless there is a NaN. */
    for( int j = blockIdx.x; j < n; j += gridDim.x ) {
        for( int i = threadIdx.x; i < m; i += NORM_THREADS ) {
            if( !in_uplo(uplo, i, j) ) continue;
            ssq_parts<T, R>(diag, mtype, A, lda, i, j, v, &nv, &w);
            for( int c = 0; c < nv; c++ ) {
                R r = (amax > 0) ? v[c] / amax : v[c];
                sum += w * r * r;
            }
        }
    }
    sum = block_reduce(sum, REDUCE_SUM);

    R pair[2] = { amax, sum };
    if( store_partial(part, pair, 2, count) && (0 == threadIdx.x) ) {
        const volatile R *p = part;
        R scale = init ? (R)0 : W[0];
        R sumsq = init ? (R)1 : W[1];
        for( unsigned int b = 0; b < gridDim.x; b++ ) ssq_merge(&scale, &sumsq, (R)p[2 * b], (R)p[2 * b + 1]);
        W[0] = scale;
        W[1] = sumsq;
    }
}

/* Row sums, CORE_dzasum(Rowwise)/ztrasm(Rowwise): W[i] += sum_j |A(i,j)|.
 * For a symmetric tile stored in its uplo part, the off-diagonal elements
 * also count in the row of their mirror, as CORE_dzasum does when given an
 * uplo. init > 0 zeroes W[0..init-1] first. A block sums ROWSUM_ROWS rows,
 * each one split over ROWSUM_SLICES threads. */
#define ROWSUM_ROWS   16
#define ROWSUM_SLICES (NORM_THREADS / ROWSUM_ROWS)
template <typename T, typename R>
__global__ void
tile_rowsum_kernel(int uplo, int diag, int mtype, int m, int n,
                   const T *A, int lda, R *W, int init)
{
    __shared__ R buf[ROWSUM_SLICES][ROWSUM_ROWS];
    int r = threadIdx.x % ROWSUM_ROWS, slice = threadIdx.x / ROWSUM_ROWS;
    int i = blockIdx.x * ROWSUM_ROWS + r;
    R s = 0;
    if( i < m ) {
        for( int j = slice; j < n; j += ROWSUM_SLICES ) {
            if( in_uplo(uplo, i, j) ) s += elem_abs<T, R>(diag, mtype, A, lda, i, j);
        }
        if( (dplasmaGeneral != mtype) && (i < n) ) {
            for( int k = slice; k < m; k += ROWSUM_SLICES ) {
                if( (k != i) && in_uplo(uplo, k, i) ) s += elem_abs<T, R>(diag, mtype, A, lda, k, i);
            }
        }
    }
    buf[slice][r] = s;
    __syncthreads();
    if( (0 == slice) && (i < max(m, init)) ) {
        s = (i < init) ? (R)0 : W[i];
        for( int c = 0; c < ROWSUM_SLICES; c++ ) s += buf[c][r];
        W[i] = s;
    }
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
    s = block_reduce(s, REDUCE_SUM);
    if( 0 == threadIdx.x ) {
        W[j] = s + ((j < init) ? (R)0 : W[j]);
    }
}

template <typename T, typename R>
static cudaError_t
tile_norm_launch(int norm, int uplo, int diag, int mtype, int m, int n,
                 const void *A, int lda, void *W, int init, void *scratch,
                 cudaStream_t stream)
{
    const T *a = (const T *)A;
    R *w = (R *)W;
    R *part = (R *)scratch;
    unsigned int *count = (unsigned int *)((char *)scratch + NORM_SCRATCH_COUNT);
    int blocks = (n < 1) ? 1 : ((n < NORM_MAX_BLOCKS) ? n : NORM_MAX_BLOCKS);
    switch( norm ) {
    case dplasmaMaxNorm:
        if( NULL == scratch ) return cudaErrorInvalidValue;
        tile_max_kernel<T, R><<<blocks, NORM_THREADS, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init, part, count);
        break;
    case dplasmaFrobeniusNorm:
        if( NULL == scratch ) return cudaErrorInvalidValue;
        tile_ssq_kernel<T, R><<<blocks, NORM_THREADS, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init, part, count);
        break;
    case dplasmaInfNorm: {
        int rows = (m > init) ? m : init;
        if( 0 == rows ) break;
        tile_rowsum_kernel<T, R><<<(rows + ROWSUM_ROWS - 1) / ROWSUM_ROWS, NORM_THREADS, 0, stream>>>(uplo, diag, mtype, m, n, a, lda, w, init);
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

extern "C" size_t
dplasma_cuda_tile_norm_scratch_size(void)
{
    return NORM_SCRATCH_COUNT + sizeof(unsigned int);
}

extern "C" int
dplasma_cuda_tile_norm(int norm, int uplo, int diag, int mtype, int m, int n,
                       size_t elem_size, int is_complex,
                       const void *A, int lda, void *W, int init,
                       void *scratch, cudaStream_t stream)
{
    cudaError_t rc;

    if( m < 0 || n < 0 ) return -1;
    if( (0 == m || 0 == n) ) {
        /* Nothing to read, but W may still have to be initialized. */
        m = n = 0;
    }

    if( is_complex ) {
        switch( elem_size ) {
        case sizeof(float2):  rc = tile_norm_launch<float2, float>  (norm, uplo, diag, mtype, m, n, A, lda, W, init, scratch, stream); break;
        case sizeof(double2): rc = tile_norm_launch<double2, double>(norm, uplo, diag, mtype, m, n, A, lda, W, init, scratch, stream); break;
        default: return -1;
        }
    } else {
        switch( elem_size ) {
        case sizeof(float):   rc = tile_norm_launch<float, float>   (norm, uplo, diag, mtype, m, n, A, lda, W, init, scratch, stream); break;
        case sizeof(double):  rc = tile_norm_launch<double, double> (norm, uplo, diag, mtype, m, n, A, lda, W, init, scratch, stream); break;
        default: return -1;
        }
    }
    return (cudaSuccess == rc) ? 0 : -1;
}
