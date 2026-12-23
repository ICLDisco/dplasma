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

/* JDFs must not spell rocblas_diagonal_*: the precision generator turns
 * "cblas_d" into "cblas_s" anywhere, including inside that name. */
static inline rocblas_diagonal dplasma_rocsolver_diag(int diag) {
    assert( (diag == dplasmaNonUnit) || (diag == dplasmaUnit) );
    return (diag == dplasmaNonUnit) ? rocblas_diagonal_non_unit : rocblas_diagonal_unit;
}

static inline rocblas_fill dplasma_rocsolver_fill(int fill) {
    assert( (fill == dplasmaLower) || (fill == dplasmaUpper) );
    return (fill == dplasmaLower) ? rocblas_fill_lower : rocblas_fill_upper;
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
} dplasma_hip_handles_t;

void *dplasma_create_hip_handles(void *obj, void *user);
void dplasma_destroy_hip_handles(void *_h, void *_n);

/* Output of the rocSOLVER calls of one execution stream; rocSOLVER manages
 * its own scratch through the rocBLAS handle. */
typedef struct {
    int *device_info;
    int  device;
} dplasma_hip_solver_workspace_t;

/* Allocates on the current device: call it from a per-stream info
 * constructor, which runs in a task body. */
void *dplasma_create_hip_solver_workspace(void);
void dplasma_destroy_hip_solver_workspace(void *_ws, void *_n);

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
