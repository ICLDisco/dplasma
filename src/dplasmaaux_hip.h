/*
 * Copyright (c) 2023-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#ifndef _DPLASMAAAUX_HIP_H_
#define _DPLASMAAAUX_HIP_H_

#if defined(DPLASMA_HAVE_HIP)
/* See dplasmaaux_cuda.h: device_hip.h reaches parsec_internal.h. */
#include "parsec/parsec_config.h"
#include "parsec/mca/device/hip/device_hip.h"

#include <hipblas/hipblas.h>
#include <hipsolver/hipsolver.h>
#include <rocsolver/rocsolver.h>

#include "dplasma/constants.h"

static inline hipblasSideMode_t dplasma_hipblas_side(int side) {
    assert( (side == dplasmaRight) || (side == dplasmaLeft) );
    return (side == dplasmaRight) ? HIPBLAS_SIDE_RIGHT : HIPBLAS_SIDE_LEFT;
}

static inline hipblasDiagType_t dplasma_hipblas_diag(int diag) {
    assert( (diag == dplasmaNonUnit) || (diag == dplasmaUnit) );
    return (diag == dplasmaNonUnit) ? HIPBLAS_DIAG_NON_UNIT : HIPBLAS_DIAG_UNIT;
}

static inline hipblasFillMode_t dplasma_hipblas_fill(int fill) {
    assert( (fill == dplasmaLower) || (fill == dplasmaUpper) );
    return (fill == dplasmaLower) ? HIPBLAS_FILL_MODE_LOWER : HIPBLAS_FILL_MODE_UPPER;
}

static inline hipblasOperation_t dplasma_hipblas_op(int trans) {
#if defined(PRECISION_d) || defined(PRECISION_s)
    assert( (trans == dplasmaNoTrans) || (trans == dplasmaTrans) );
#else
    assert( (trans == dplasmaNoTrans) || (trans == dplasmaTrans) || (trans == dplasmaConjTrans) );
#endif /* PRECISION_d || PRECISION_s */
    return (trans == dplasmaConjTrans) ? HIPBLAS_OP_C: ((trans == dplasmaTrans) ? HIPBLAS_OP_T : HIPBLAS_OP_N);
}

extern parsec_info_id_t dplasma_dtd_hip_infoid;
extern parsec_info_id_t dplasma_dtd_hip_workspace_infoid;

typedef struct {
    hipblasHandle_t hipblas_handle;
    void *norm_scratch;  /* device memory for dplasma_hip_tile_norm() */
} dplasma_hip_handles_t;

void *dplasma_create_hip_handles(void *obj, void *user);
void dplasma_destroy_hip_handles(void *_h, void *_n);

/* Copies the uplo part of an m-by-n matrix between two device buffers.
 * Returns 0 once the copy is queued on the stream, -1 otherwise. */
int dplasma_hip_lacpy(int uplo, int m, int n, size_t elem_size,
                      const void *A, int lda, void *B, int ldb,
                      hipStream_t stream);

/* B = alpha * op(A) + beta * B on the uplo part of an m-by-n B, op(A) as in
 * CORE_ztradd; alpha and beta point to host scalars of the element type.
 * Returns 0 once the update is queued on the stream, -1 otherwise. */
int dplasma_hip_tradd(int uplo, int trans, int m, int n,
                      size_t elem_size, int is_complex,
                      const void *alpha, const void *A, int lda,
                      const void *beta, void *B, int ldb,
                      hipStream_t stream);

/* LAPACK laset on an m-by-n tile: alpha on the uplo part off the diagonal,
 * beta on the diagonal. alpha and beta point to host scalars of the element
 * type. Returns 0 once queued on the stream, -1 otherwise. */
int dplasma_hip_laset(int uplo, int m, int n,
                      size_t elem_size, int is_complex,
                      const void *alpha, const void *beta,
                      void *A, int lda, hipStream_t stream);

/* A = alpha * A on the uplo part (diagonal included) of an m-by-n tile.
 * Returns 0 once queued on the stream, -1 otherwise. */
int dplasma_hip_lascal(int uplo, int m, int n,
                       size_t elem_size, int is_complex,
                       const void *alpha, void *A, int lda,
                       hipStream_t stream);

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
int dplasma_hip_tile_norm(int norm, int uplo, int diag, int mtype, int m, int n,
                          size_t elem_size, int is_complex,
                          const void *A, int lda, void *W, int init,
                          void *scratch, hipStream_t stream);

/* Bytes of device memory the norm_scratch of the handles holds. */
size_t dplasma_hip_tile_norm_scratch_size(void);

#define DPLASMA_ROCBLAS_CHECK_ERROR(STR, ERROR, CODE) \
    do { \
        rocblas_status __error = (rocblas_status) (ERROR); \
        if(rocblas_status_success != __error) { \
            parsec_warning( "%s:%d %s%s", __FILE__, __LINE__, \
                            (STR), rocblas_status_to_string(__error)); \
            CODE; \
        } \
    } while(0)

/* For some reason the error values are not the same... */
#define DPLASMA_HIPBLAS_CHECK_ERROR(STR, ERROR, CODE) \
    do { \
        hipblasStatus_t __error = (hipblasStatus_t) (ERROR); \
        if(HIPBLAS_STATUS_SUCCESS != __error) { \
            parsec_warning( "%s:%d %s%s", __FILE__, __LINE__, \
                            (STR), hipblasStatusToString(__error)); \
            CODE; \
        } \
    } while(0)

#else
#warning "DPLASMA_HAVE_HIP not defined, this file should not be included then."
#endif /* defined(DPLASMA_HAVE_HIP */
#endif /* __DPLAMAAUX_HIP_H__ */
