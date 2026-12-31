/*
 * Copyright (c) 2023-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#ifndef _DPLASMAAAUX_CUDA_H_
#define _DPLASMAAAUX_CUDA_H_


#if defined(DPLASMA_HAVE_CUDA)
/* device_cuda.h reaches parsec_internal.h, which errors out unless the parsec
 * config header has already been seen. Do not make that the includer's problem. */
#include "parsec/parsec_config.h"
#include "parsec/mca/device/cuda/device_cuda.h"

/**
 * DPLASMA currently supports a mix of cublas v1 and v2, but not in the same source file. Thus,
 * the simplest way to provide common headers is to require the developer to manually specify
 * when legacy cublas is needed by including the header before dplasmaaux.h. Otherwise, we will include
 * cublas_v2.h (v2) automatically if CUDA is enabled.
 */
#if !defined(CUBLAS_H_)
#include <cublas_v2.h>
#include "dplasma/constants.h"

static inline cublasSideMode_t dplasma_cublas_side(int side) {
    assert( (side == dplasmaRight) || (side == dplasmaLeft) );
    return (side == dplasmaRight) ? CUBLAS_SIDE_RIGHT : CUBLAS_SIDE_LEFT;
}

static inline cublasDiagType_t dplasma_cublas_diag(int diag) {
    assert( (diag == dplasmaNonUnit) || (diag == dplasmaUnit) );
    return (diag == dplasmaNonUnit) ? CUBLAS_DIAG_NON_UNIT : CUBLAS_DIAG_UNIT;
}

static inline cublasFillMode_t dplasma_cublas_fill(int fill) {
    assert( (fill == dplasmaLower) || (fill == dplasmaUpper) );
    return (fill == dplasmaLower) ? CUBLAS_FILL_MODE_LOWER : CUBLAS_FILL_MODE_UPPER;
}

static inline cublasOperation_t dplasma_cublas_op(int trans) {
#if defined(PRECISION_d) || defined(PRECISION_s)
    assert( (trans == dplasmaNoTrans) || (trans == dplasmaTrans) );
#else
    assert( (trans == dplasmaNoTrans) || (trans == dplasmaTrans) || (trans == dplasmaConjTrans) );
#endif /* PRECISION_d || PRECISION_s */
    return (trans == dplasmaConjTrans) ? CUBLAS_OP_C: ((trans == dplasmaTrans) ? CUBLAS_OP_T : CUBLAS_OP_N);
}
#endif  /* !defined(CUBLAS_V2_H_) */

extern parsec_info_id_t dplasma_dtd_cuda_infoid;
extern parsec_info_id_t dplasma_dtd_cuda_workspace_infoid;

typedef struct {
    cublasHandle_t cublas_handle;
    void * cusolverDn_handle;
    void * norm_scratch;  /* device memory for dplasma_cuda_tile_norm() */
} dplasma_cuda_handles_t;

void *dplasma_create_cuda_handles(void *obj, void *user);
void dplasma_destroy_cuda_handles(void *_h, void *_n);

const char *dplasma_cublas_error_to_string(cublasStatus_t cublas_status);

/* Copies the uplo part of an m-by-n matrix between two device buffers.
 * Returns 0 once the copy is queued on the stream, -1 otherwise. */
int dplasma_cuda_lacpy(int uplo, int m, int n, size_t elem_size,
                       const void *A, int lda, void *B, int ldb,
                       cudaStream_t stream);

/* B = alpha * op(A) + beta * B on the uplo part of an m-by-n B, op(A) as in
 * CORE_ztradd; alpha and beta point to host scalars of the element type.
 * Returns 0 once the update is queued on the stream, -1 otherwise. */
int dplasma_cuda_tradd(int uplo, int trans, int m, int n,
                       size_t elem_size, int is_complex,
                       const void *alpha, const void *A, int lda,
                       const void *beta, void *B, int ldb,
                       cudaStream_t stream);

/* LAPACK laset on an m-by-n tile: alpha on the uplo part off the diagonal,
 * beta on the diagonal. alpha and beta point to host scalars of the element
 * type. Returns 0 once queued on the stream, -1 otherwise. */
int dplasma_cuda_laset(int uplo, int m, int n,
                       size_t elem_size, int is_complex,
                       const void *alpha, const void *beta,
                       void *A, int lda, cudaStream_t stream);

/* A = alpha * A on the uplo part (diagonal included) of an m-by-n tile.
 * Returns 0 once queued on the stream, -1 otherwise. */
int dplasma_cuda_lascal(int uplo, int m, int n,
                        size_t elem_size, int is_complex,
                        const void *alpha, void *A, int lda,
                        cudaStream_t stream);

/* Accumulates a norm of the m-by-n tile A into the work array W of the norm
 * JDFs, as their CPU bodies do with the CORE kernels:
 *   dplasmaMaxNorm:       W[0] = max(W[0], max |A(i,j)|)
 *   dplasmaFrobeniusNorm: (W[0], W[1]), the (scale, sumsq) couple, updated
 *   dplasmaInfNorm:       W[i] += sum_j |A(i,j)|
 *   dplasmaOneNorm:       W[j] += sum_i |A(i,j)|
 * Only the uplo part of A counts, with ones on a dplasmaUnit diagonal. mtype
 * is dplasmaGeneral, or dplasmaSymmetric/dplasmaHermitian for a diagonal tile
 * of such a matrix stored in its uplo part. init > 0 initializes W first, its
 * first init elements for the sums. W holds the real type of the elements.
 * The max and Frobenius norms need scratch, the norm_scratch of the stream's
 * handles. Returns 0 once queued on the stream, -1 otherwise. */
int dplasma_cuda_tile_norm(int norm, int uplo, int diag, int mtype, int m, int n,
                           size_t elem_size, int is_complex,
                           const void *A, int lda, void *W, int init,
                           void *scratch, cudaStream_t stream);

/* Bytes of device memory the norm_scratch of the handles holds. */
size_t dplasma_cuda_tile_norm_scratch_size(void);

#define DPLASMA_CUBLAS_CHECK_STATUS( STR, STATUS, CODE )                     \
    do {                                                                     \
        cublasStatus_t __cublas_status = (cublasStatus_t) (STATUS);          \
        if( CUBLAS_STATUS_SUCCESS != __cublas_status ) {                     \
            parsec_warning( "%s:%d %s%s", __FILE__, __LINE__,                \
                            (STR), dplasma_cublas_error_to_string(__cublas_status) ); \
            CODE;                                                            \
        }                                                                    \
    } while(0)

#if defined(CUBLAS_V2_H_)
/* Support for cusolve requires cublas_v2 */
#include <cusolverDn.h>

const char *dplasma_cusolver_error_to_string(cusolverStatus_t cusolver_status);

#define DPLASMA_CUSOLVER_CHECK_STATUS( STR, STATUS, CODE )                                \
    do {                                                                                  \
        cusolverStatus_t __cusolver_status = (cusolverStatus_t) (STATUS);                 \
        if( CUSOLVER_STATUS_SUCCESS != __cusolver_status ) {                              \
            parsec_warning( "%s:%d %s%s", __FILE__, __LINE__,                             \
                            (STR), dplasma_cusolver_error_to_string(__cusolver_status) ); \
            CODE;                                                                         \
        }                                                                                 \
    } while(0)
#endif  /* defined(CUBLAS_V2_H_) */

#else
#warning "DPLASMA_HAVE_CUDA not defined, this file should not be included then."
#endif  /* defined(DPLASMA_HAVE_CUDA) */
#endif /* __DPLAMAAUX_CUDA_H__ */
