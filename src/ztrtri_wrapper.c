/*
 * Copyright (c) 2010-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"

#include "ztrtri_L.h"
#include "ztrtri_U.h"
#include <stddef.h>

#define MAX_SHAPES 2

/* Both taskpools are handled through the L type */
#define ZTRTRI_SAME_LAYOUT(field)                                                   \
    _Static_assert(offsetof(parsec_ztrtri_L_taskpool_t, field) ==                    \
                   offsetof(parsec_ztrtri_U_taskpool_t, field),                     \
                   "ztrtri: the U taskpool does not have the layout of the L one")
ZTRTRI_SAME_LAYOUT(_g_uplo);
ZTRTRI_SAME_LAYOUT(_g_diag);
ZTRTRI_SAME_LAYOUT(_g_ddescA);
ZTRTRI_SAME_LAYOUT(_g_descA);
ZTRTRI_SAME_LAYOUT(_g_cuda_handles_infokey);
ZTRTRI_SAME_LAYOUT(_g_hip_handles_infokey);
ZTRTRI_SAME_LAYOUT(_g_cuda_solver_infokey);
ZTRTRI_SAME_LAYOUT(_g_hip_solver_infokey);
ZTRTRI_SAME_LAYOUT(_g_step_info);

#if defined(DPLASMA_HAVE_CUDA)
static void *ztrtri_create_cuda_solver_workspace(void *obj, void *user)
{
    parsec_gpu_exec_stream_t *gpu_stream = (parsec_gpu_exec_stream_t *)obj;
    parsec_ztrtri_L_taskpool_t *tp = (parsec_ztrtri_L_taskpool_t *)user;
    dplasma_cuda_handles_t *handles = parsec_info_get(&gpu_stream->infos, tp->_g_cuda_handles_infokey);
    int nb = tp->_g_descA->nb;
    size_t device_size, host_size;

    if( NULL == handles ||
        CUSOLVER_STATUS_SUCCESS != cusolverDnXtrtri_bufferSize(handles->cusolverDn_handle,
                                                               dplasma_cublas_fill(tp->_g_uplo),
                                                               dplasma_cublas_diag(tp->_g_diag),
                                                               nb, CUDA_C_64F, NULL, nb,
                                                               &device_size, &host_size) )
        return NULL;
    return dplasma_create_cuda_solver_workspace(device_size, host_size);
}
#endif

#if defined(DPLASMA_HAVE_HIP)
static void *ztrtri_create_hip_solver_workspace(void *obj, void *user)
{
    (void)obj; (void)user;
    return dplasma_create_hip_solver_workspace();
}
#endif

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_ztrtri_New - Generates parsec taskpool to compute the inverse of an
 *  upper or lower triangular matrix A.
 *
 *  WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies whether the matrix A is upper triangular or lower
 *          triangular:
 *          = dplasmaUpper: Upper triangle of A is stored;
 *          = dplasmaLower: Lower triangle of A is stored.
 *
 * @param[in] diag
 *          Specifies whether or not A is unit triangular:
 *          = dplasmaNonUnit: A is non unit;
 *          = dplasmaUnit:    A us unit.
 *
 * @param[in,out] A
 *          Descriptor of the triangular matrix A of size N-by-N.
 *          If uplo = dplasmaUpper, the leading N-by-N upper triangular part of
 *          the array A contains the upper triangular matrix, and the strictly
 *          lower triangular part of A is not referenced. If uplo = dplasmaLower,
 *          the leading N-by-N lower triangular part of the array A contains the
 *          lower triangular matrix, and the strictly upper triangular part of A
 *          is not referenced. If diag = dplasmaUnit, the diagonal elements of A
 *          are also not referenced and are assumed to be 1.
 *          On exit, the (triangular) inverse of the original matrix, in the
 *          same storage format.
 *
 * @param[out] INFO
 *          On algorithm completion if INFO is > 0, A(i,i) is exactly zero.  The
 *          triangular matrix is singular and its inverse can not be computed.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_ztrtri_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_ztrtri
 * @sa dplasma_ztrtri_Destruct
 * @sa dplasma_ctrtri_New
 * @sa dplasma_dtrtri_New
 * @sa dplasma_strtri_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_ztrtri_New( dplasma_enum_t uplo,
                    dplasma_enum_t diag,
                    parsec_tiled_matrix_t *A,
                    int *INFO )
{
    parsec_taskpool_t *parsec_trtri = NULL;
    parsec_ztrtri_L_taskpool_t *tp;
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
    char workspace_info_name[64];
    static int uid = 0;
#endif
    dplasma_data_collection_t *ddc_A = dplasma_wrap_data_collection(A);
    int shape = 0;

    if ( uplo == dplasmaLower ) {
        parsec_trtri = (parsec_taskpool_t*)parsec_ztrtri_L_new(
            uplo, diag, ddc_A, INFO );

        /* Full tile, and lower part of A with diagonal part */
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_LOWER/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);
    } else {
        parsec_trtri = (parsec_taskpool_t*)parsec_ztrtri_U_new(
            uplo, diag, ddc_A, INFO );

        /* Full tile, and upper part of A with diagonal part */
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_UPPER/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);
    }
    assert(shape == MAX_SHAPES);

    tp = (parsec_ztrtri_L_taskpool_t*)parsec_trtri;
    tp->_g_step_info = dplasma_step_info_new(parsec_trtri, A->nt, A->mb, INFO);
#if defined(DPLASMA_HAVE_CUDA)
    tp->_g_cuda_handles_infokey =
        parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL);
    snprintf(workspace_info_name, 64, "DPLASMA::ZTRTRI(%d)::CUDA::WS", uid++);
    tp->_g_cuda_solver_infokey =
        parsec_info_register(&parsec_per_stream_infos, workspace_info_name,
                             dplasma_destroy_cuda_solver_workspace, NULL,
                             ztrtri_create_cuda_solver_workspace, tp,
                             NULL);
#else
    tp->_g_cuda_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    tp->_g_cuda_solver_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif
#if defined(DPLASMA_HAVE_HIP)
    tp->_g_hip_handles_infokey =
        parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::HIP::HANDLES", NULL);
    snprintf(workspace_info_name, 64, "DPLASMA::ZTRTRI(%d)::HIP::WS", uid++);
    tp->_g_hip_solver_infokey =
        parsec_info_register(&parsec_per_stream_infos, workspace_info_name,
                             dplasma_destroy_hip_solver_workspace, NULL,
                             ztrtri_create_hip_solver_workspace, NULL,
                             NULL);
#else
    tp->_g_hip_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    tp->_g_hip_solver_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif

    dplasma_taskpool_trim_chores_from_mca( parsec_trtri );

    return parsec_trtri;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_ztrtri_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_ztrtri_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_ztrtri_New
 * @sa dplasma_ztrtri
 *
 ******************************************************************************/
void
dplasma_ztrtri_Destruct( parsec_taskpool_t *tp )
{
    parsec_ztrtri_L_taskpool_t *otrtri = (parsec_ztrtri_L_taskpool_t *)tp;

    dplasma_data_collection_t *ddc_A = otrtri->_g_ddescA;
    dplasma_step_info_t *step_info = otrtri->_g_step_info;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
#if defined(DPLASMA_HAVE_CUDA)
    parsec_info_unregister(&parsec_per_stream_infos, otrtri->_g_cuda_solver_infokey, NULL);
#endif
#if defined(DPLASMA_HAVE_HIP)
    parsec_info_unregister(&parsec_per_stream_infos, otrtri->_g_hip_solver_infokey, NULL);
#endif
    parsec_taskpool_free(tp);
    dplasma_step_info_free(step_info);
    dplasma_unwrap_data_collection(ddc_A);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_ztrtri - Computes the inverse of an upper or lower triangular matrix
 *  A.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies whether the matrix A is upper triangular or lower
 *          triangular:
 *          = dplasmaUpper: Upper triangle of A is stored;
 *          = dplasmaLower: Lower triangle of A is stored.
 *
 * @param[in] diag
 *          Specifies whether or not A is unit triangular:
 *          = dplasmaNonUnit: A is non unit;
 *          = dplasmaUnit:    A us unit.
 *
 * @param[in,out] A
 *          Descriptor of the triangular matrix A of size N-by-N.
 *          If uplo = dplasmaUpper, the leading N-by-N upper triangular part of
 *          the array A contains the upper triangular matrix, and the strictly
 *          lower triangular part of A is not referenced. If uplo = dplasmaLower,
 *          the leading N-by-N lower triangular part of the array A contains the
 *          lower triangular matrix, and the strictly upper triangular part of A
 *          is not referenced. If diag = dplasmaUnit, the diagonal elements of A
 *          are also not referenced and are assumed to be 1.
 *          On exit, the (triangular) inverse of the original matrix, in the
 *          same storage format.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *          \retval i if A(i,i) is exactly zero.  The triangular matrix is
 *          singular and its inverse can not be computed.
 *
 *******************************************************************************
 *
 * @sa dplasma_ztrtri_New
 * @sa dplasma_ztrtri_Destruct
 * @sa dplasma_ctrtri
 * @sa dplasma_dtrtri
 * @sa dplasma_strtri
 *
 ******************************************************************************/
int
dplasma_ztrtri( parsec_context_t *parsec,
                dplasma_enum_t uplo,
                dplasma_enum_t diag,
                parsec_tiled_matrix_t *A )
{
    parsec_taskpool_t *parsec_ztrtri = NULL;
    int info = 0;

    /* Check input arguments */
    if (uplo != dplasmaUpper && uplo != dplasmaLower) {
        dplasma_error("dplasma_ztrtri", "illegal value of uplo");
        return -1;
    }
    if (diag != dplasmaUnit && diag != dplasmaNonUnit) {
        dplasma_error("dplasma_ztrtri", "illegal value of diag");
        return -2;
    }

    if ( (A->m != A->n) ) {
        dplasma_error("dplasma_ztrtri", "illegal matrix A");
        return -6;
    }

    parsec_ztrtri = dplasma_ztrtri_New(uplo, diag, A, &info);

    if ( parsec_ztrtri != NULL )
    {
        parsec_context_add_taskpool( parsec, parsec_ztrtri );
        dplasma_wait_until_completion( parsec );
        dplasma_ztrtri_Destruct( parsec_ztrtri );
        return info;
    }
    else {
        return -101;
    }
}
