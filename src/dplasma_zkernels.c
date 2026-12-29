/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 * The kernels of the task interfaces ZPOTRF, ZTRSM, ZHERK and ZGEMM. Each one
 * only knows the interface: PARSEC_<I>_ARGS(exec) gives it the locals, the
 * values (V) and the data of the task, which the task class that implements
 * the interface has computed and placed where the interface expects them.
 */

#include "dplasma.h"
#include "dplasmaaux.h"
#include "cores/core_blas.h"
#include "potrf_gpu_workspaces.h"
#include "dplasma_zkernels.h"

#include "zpotrf_iface.h"
#include "ztrsm_iface.h"
#include "zherk_iface.h"
#include "zgemm_iface.h"

/**************************************************
 *               CPU                              *
 **************************************************/
int dplasma_zpotrf_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZPOTRF_ARGS(exec);
    int iinfo = 0;

    CORE_zpotrf(V->uplo, V->N, T, V->lda, &iinfo);
    if( (0 != iinfo) && (0 == *V->info) )
        *V->info = V->info_offset + iinfo;
    (void)es;
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_ztrsm_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZTRSM_ARGS(exec);

    CORE_ztrsm(V->side, V->uplo, V->trans, V->diag, V->M, V->N,
               V->alpha, T, V->lda, C, V->ldb);
    (void)es;
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_zherk_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZHERK_ARGS(exec);

    CORE_zherk(V->uplo, V->trans, V->N, V->K,
               V->alpha, A, V->lda, V->beta, T, V->ldc);
    (void)es;
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_zgemm_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZGEMM_ARGS(exec);

    CORE_zgemm(V->transA, V->transB, V->M, V->N, V->K,
               V->alpha, A, V->lda, B, V->ldb, V->beta, C, V->ldc);
    (void)es;
    return PARSEC_HOOK_RETURN_DONE;
}

#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
/* The values of a task hold the leading dimensions of its host copies. On a
 * device, a tile of a LAPACK-layout matrix has mb rows: only the tiled
 * matrices of PaRSEC give their copies a device datatype. */
static inline int zkernels_device_ld(const parsec_data_copy_t *copy, int ld)
{
    const parsec_data_collection_t *dc = (NULL != copy->original) ? copy->original->dc : NULL;

    if( (NULL != dc) && (NULL != dc->copy_ops) && (NULL != dc->copy_ops->device_datatype) )
        return ((const parsec_tiled_matrix_t *)dc)->mb;
    return ld;
}
#define DEVICE_LD(FLOW, LD) zkernels_device_ld(_f_##FLOW, (LD))
#endif

#if defined(DPLASMA_HAVE_CUDA)
/**************************************************
 *               CUDA                             *
 **************************************************/
#include <cusolverDn.h>

/* The cuBLAS and cuSOLVER handles of each stream, registered by DPLASMA under a
 * name. Looked up the first time a kernel needs them. */
static dplasma_cuda_handles_t *zkernels_cuda_handles(parsec_task_exec_t *exec)
{
    static parsec_info_id_t handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    dplasma_cuda_handles_t *handles;

    if( PARSEC_INFO_ID_UNDEFINED == handles_infokey )
        handles_infokey = parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL);
    handles = parsec_info_get(&exec->gpu.stream->infos, handles_infokey);
    assert(NULL != handles);
    cublasSetStream(handles->cublas_handle, ((parsec_cuda_exec_stream_t*)exec->gpu.stream)->cuda_stream);
    return handles;
}

int dplasma_zpotrf_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZPOTRF_ARGS(exec);
    dplasma_cuda_handles_t *handles = zkernels_cuda_handles(exec);
    dplasma_potrf_gpu_workspaces_t *wp;
    cusolverStatus_t status;
    cuDoubleComplex *workspace;
    int *d_iinfo;

    (void)es;
    wp = parsec_info_get(&exec->gpu.device->super.infos, V->cuda_workspaces);
    /* The scratch allocation failed; retry once device memory frees up.
     * parsec_info_get does not cache a NULL, so the constructor runs again. */
    if( NULL == wp ) return PARSEC_HOOK_RETURN_AGAIN;
    workspace = (cuDoubleComplex*)wp->tmpmem;
    d_iinfo   = (int*)(wp->tmpmem + wp->lwork * sizeof(cuDoubleComplex));

    status = cusolverDnZpotrf(handles->cusolverDn_handle, dplasma_cublas_fill(V->uplo), V->N, T, DEVICE_LD(T, V->lda),
                              workspace, wp->lwork, d_iinfo);
    DPLASMA_CUSOLVER_CHECK_STATUS( "cusolverDnZpotrf ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_ztrsm_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZTRSM_ARGS(exec);
    dplasma_cuda_handles_t *handles = zkernels_cuda_handles(exec);
    cublasStatus_t status;

    (void)es;
    status = cublasZtrsm_v2(handles->cublas_handle,
                            dplasma_cublas_side(V->side), dplasma_cublas_fill(V->uplo),
                            dplasma_cublas_op(V->trans), dplasma_cublas_diag(V->diag),
                            V->M, V->N,
                            (const cuDoubleComplex*)&V->alpha, T, DEVICE_LD(T, V->lda), C, DEVICE_LD(C, V->ldb));
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZtrsm_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_zherk_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZHERK_ARGS(exec);
    dplasma_cuda_handles_t *handles = zkernels_cuda_handles(exec);
    cublasStatus_t status;

    (void)es;
    status = cublasZherk_v2(handles->cublas_handle,
                            dplasma_cublas_fill(V->uplo), dplasma_cublas_op(V->trans),
                            V->N, V->K,
                            &V->alpha, A, DEVICE_LD(A, V->lda),
                            &V->beta,  T, DEVICE_LD(T, V->ldc));
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZherk_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_zgemm_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZGEMM_ARGS(exec);
    dplasma_cuda_handles_t *handles = zkernels_cuda_handles(exec);
    cublasStatus_t status;

    (void)es;
    status = cublasZgemm_v2(handles->cublas_handle,
                            dplasma_cublas_op(V->transA), dplasma_cublas_op(V->transB),
                            V->M, V->N, V->K,
                            (const cuDoubleComplex*)&V->alpha, (cuDoubleComplex*)A, DEVICE_LD(A, V->lda),
                                                               (cuDoubleComplex*)B, DEVICE_LD(B, V->ldb),
                            (const cuDoubleComplex*)&V->beta,  (cuDoubleComplex*)C, DEVICE_LD(C, V->ldc));
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZgemm_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    return PARSEC_HOOK_RETURN_DONE;
}
#endif  /* defined(DPLASMA_HAVE_CUDA) */

#if defined(DPLASMA_HAVE_HIP)
/**************************************************
 *               HIP                              *
 **************************************************/
/* See zkernels_cuda_handles */
static dplasma_hip_handles_t *zkernels_hip_handles(parsec_task_exec_t *exec)
{
    static parsec_info_id_t handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    dplasma_hip_handles_t *handles;

    if( PARSEC_INFO_ID_UNDEFINED == handles_infokey )
        handles_infokey = parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::HIP::HANDLES", NULL);
    handles = parsec_info_get(&exec->gpu.stream->infos, handles_infokey);
    assert(NULL != handles);
    return handles;
}

int dplasma_zpotrf_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZPOTRF_ARGS(exec);
    dplasma_hip_handles_t *handles = zkernels_hip_handles(exec);
    rocblas_fill rocblas_uplo = (dplasmaLower == V->uplo) ? rocblas_fill_lower : rocblas_fill_upper;
    dplasma_potrf_gpu_workspaces_t *wp;
    rocblas_status status;
    int *d_iinfo;

    (void)es;
    wp = parsec_info_get(&exec->gpu.device->super.infos, V->hip_workspaces);
    /* See dplasma_zpotrf_cuda */
    if( NULL == wp ) return PARSEC_HOOK_RETURN_AGAIN;
    d_iinfo = (int*)wp->tmpmem;

    status = rocsolver_zpotrf(handles->hipblas_handle, rocblas_uplo, V->N, T, DEVICE_LD(T, V->lda), d_iinfo);
    DPLASMA_ROCBLAS_CHECK_ERROR("rocsolver_zpotrf", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_ztrsm_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZTRSM_ARGS(exec);
    dplasma_hip_handles_t *handles = zkernels_hip_handles(exec);
    hipblasStatus_t status;

    (void)es;
    status = hipblasZtrsm(handles->hipblas_handle,
                          dplasma_hipblas_side(V->side), dplasma_hipblas_fill(V->uplo),
                          dplasma_hipblas_op(V->trans), dplasma_hipblas_diag(V->diag),
                          V->M, V->N,
                          (const hipblasDoubleComplex*)&V->alpha, T, DEVICE_LD(T, V->lda), C, DEVICE_LD(C, V->ldb));
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZtrsm", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_zherk_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZHERK_ARGS(exec);
    dplasma_hip_handles_t *handles = zkernels_hip_handles(exec);
    hipblasStatus_t status;

    (void)es;
    status = hipblasZherk(handles->hipblas_handle,
                          dplasma_hipblas_fill(V->uplo), dplasma_hipblas_op(V->trans),
                          V->N, V->K,
                          &V->alpha, A, DEVICE_LD(A, V->lda),
                          &V->beta,  T, DEVICE_LD(T, V->ldc));
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZherk", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    return PARSEC_HOOK_RETURN_DONE;
}

int dplasma_zgemm_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    PARSEC_ZGEMM_ARGS(exec);
    dplasma_hip_handles_t *handles = zkernels_hip_handles(exec);
    hipblasStatus_t status;

    (void)es;
    status = hipblasZgemm(handles->hipblas_handle,
                          dplasma_hipblas_op(V->transA), dplasma_hipblas_op(V->transB),
                          V->M, V->N, V->K,
                          (const hipblasDoubleComplex*)&V->alpha, A, DEVICE_LD(A, V->lda),
                                                                  B, DEVICE_LD(B, V->ldb),
                          (const hipblasDoubleComplex*)&V->beta,  C, DEVICE_LD(C, V->ldc));
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZgemm", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    return PARSEC_HOOK_RETURN_DONE;
}
#endif  /* defined(DPLASMA_HAVE_HIP) */
