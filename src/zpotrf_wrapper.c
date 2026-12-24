/*
 * Copyright (c) 2010-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "dplasmajdf.h"
#include "potrf_gpu_workspaces.h"

#include "zpotrf_U.h"
#include "zpotrf_L.h"
#include "cores/dplasma_plasmatypes.h"
#include "dplasmajdf_lapack_dtt.h"
#if defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT)
#include "parsec/data_dist/matrix/subtile.h"
#include "parsec/recursive.h"
#endif  /* defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT) */
#if defined(DPLASMA_HAVE_CUDA)
#include "parsec/mca/device/cuda/device_cuda.h"
#endif  /* defined(DPLASMA_HAVE_CUDA) */

#define MAX_SHAPES 1

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zpotrf_setrecursive - Set the recursive size parameter to enable
 *  recursive DAGs.
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to modify.
 *          On exit, the modified taskpool.
 *
 * @param[in] hmb
 *          The tile size to use for the smaller recursive call.
 *          hmb must be > 0, otherwise nothing is changed.
 *
 *******************************************************************************
 *
 * @sa dplasma_zpotrf_New
 * @sa dplasma_zpotrf
 *
 ******************************************************************************/
void
dplasma_zpotrf_setrecursive( parsec_taskpool_t *tp, int hmb )
{
    parsec_zpotrf_L_taskpool_t *parsec_zpotrf = (parsec_zpotrf_L_taskpool_t*)tp;
    if (hmb > 0) {
        parsec_zpotrf->_g_smallnb = hmb;
    }
}

#if defined(DPLASMA_HAVE_CUDA)
#include <cusolverDn.h>

static void *zpotrf_create_cuda_workspace(void *obj, void *user)
{
    parsec_device_gpu_module_t *gpu_device = (parsec_device_gpu_module_t *)obj;
    cusolverDnHandle_t cusolverDnHandle;
    cusolverStatus_t status;
    parsec_zpotrf_U_taskpool_t *tp = (parsec_zpotrf_U_taskpool_t*)user;
    dplasma_potrf_gpu_workspaces_t *wp = NULL;
    void *tmpmem;
    int workspace_size;
    int mb = tp->_g_descA->mb;
    int nb = tp->_g_descA->nb;
    size_t elt_size = sizeof(cuDoubleComplex);
    dplasma_enum_t uplo = tp->_g_uplo;

    status = cusolverDnCreate(&cusolverDnHandle);
    assert(CUSOLVER_STATUS_SUCCESS == status);
    (void)status;

    status = cusolverDnZpotrf_bufferSize(cusolverDnHandle, dplasma_cublas_fill(uplo), nb, NULL, mb, &workspace_size);
    assert(CUSOLVER_STATUS_SUCCESS == status);

    cusolverDnDestroy(cusolverDnHandle);

    /* The scratch is allocated outside the zone PaRSEC manages for tiles. The zone can
     * legitimately be saturated by data copies, and it is only drained by tasks
     * completing, so a task that needs scratch to run must not depend on it. */
    if( PARSEC_SUCCESS != gpu_device->memory_allocate(gpu_device,
                                                      workspace_size * elt_size + sizeof(int),
                                                      &tmpmem) )
        return NULL;

    wp = (dplasma_potrf_gpu_workspaces_t*)malloc(sizeof(dplasma_potrf_gpu_workspaces_t));
    wp->tmpmem = tmpmem;
    wp->lwork = workspace_size;
    wp->gpu_device = gpu_device;

    return wp;
}

static void zpotrf_destroy_cuda_workspace(void *_ws, void *_n)
{
    dplasma_potrf_gpu_workspaces_t *ws = (dplasma_potrf_gpu_workspaces_t*)_ws;
    parsec_device_gpu_module_t *gpu_device = (parsec_device_gpu_module_t*)ws->gpu_device;
    gpu_device->memory_free(gpu_device, ws->tmpmem);
    free(ws);
    (void)_n;
}
#endif

#if defined(DPLASMA_HAVE_HIP)
static void *zpotrf_create_hip_workspace(void *obj, void *user)
{
    parsec_device_gpu_module_t *gpu_device = (parsec_device_gpu_module_t *)obj;
    dplasma_potrf_gpu_workspaces_t *wp = NULL;
    void *tmpmem;
    (void)user;

    /* See zpotrf_create_cuda_workspace for why this bypasses the tile zone. */
    if( PARSEC_SUCCESS != gpu_device->memory_allocate(gpu_device, sizeof(int), &tmpmem) )
        return NULL;

    wp = (dplasma_potrf_gpu_workspaces_t*)malloc(sizeof(dplasma_potrf_gpu_workspaces_t));
    wp->tmpmem = tmpmem;
    wp->lwork = 0;
    wp->gpu_device = gpu_device;

    return wp;
}

static void zpotrf_destroy_hip_workspace(void *_ws, void *_n)
{
    dplasma_potrf_gpu_workspaces_t *ws = (dplasma_potrf_gpu_workspaces_t*)_ws;
    parsec_device_gpu_module_t *gpu_device = (parsec_device_gpu_module_t*)ws->gpu_device;
    gpu_device->memory_free(gpu_device, ws->tmpmem);
    free(ws);
    (void)_n;
}
#endif

/*
 * The incarnations of the task classes of zpotrf_L.jdf and zpotrf_U.jdf. The
 * runtime manages the flows of a task before calling them, as it did before
 * the BODY of the JDF, and PARSEC_<jdf>_<task class>_BODY_ARGS() gives them
 * the names a BODY could use.
 */

#if defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT)
/*
 * A function to recursively update the value of the INFO argument for
 * recursive calls. We need a special function because the recursive calls being asynchronous
 * will be completed by another thread at a later date. This means we cannot use the stack of
 * the thread creating the recursive algorithm to store any temporary value (such as INFO).
 * We are therefore forced to create a local variable on the task, and use it as the INFO
 * for the recursive calls.
 *
 * As we are handling the diagonal tiles recursively, we have to scale the INFO in case of errors
 * to reflect the position in the global matrix and not on the current tile.
 */
static void zpotrf_L_recursive_cb(parsec_taskpool_t* tp, const parsec_recursive_callback_t* data)
{
    __parsec_zpotrf_L_potrf_zpotrf_task_t* task = (__parsec_zpotrf_L_potrf_zpotrf_task_t*)data->task;
    parsec_zpotrf_L_taskpool_t* parent = (parsec_zpotrf_L_taskpool_t*)task->taskpool;

    if( (0 < task->locals.info.value) && (0 == *parent->_g_INFO) ) {
        /* we need to scale the INFO according to the parent taskpool tile size */
        *parent->_g_INFO = task->locals.info.value + task->locals.k.value * parent->_g_descA->nb;
    }
    dplasma_zpotrf_Destruct(tp);
}
static void zpotrf_U_recursive_cb(parsec_taskpool_t* tp, const parsec_recursive_callback_t* data)
{
    __parsec_zpotrf_U_potrf_zpotrf_task_t* task = (__parsec_zpotrf_U_potrf_zpotrf_task_t*)data->task;
    parsec_zpotrf_U_taskpool_t* parent = (parsec_zpotrf_U_taskpool_t*)task->taskpool;

    if( (0 < task->locals.info.value) && (0 == *parent->_g_INFO) ) {
        *parent->_g_INFO = task->locals.info.value + task->locals.k.value * parent->_g_descA->nb;
    }
    dplasma_zpotrf_Destruct(tp);
}
static void zpotrf_zgemm_recursive_cb(parsec_taskpool_t* tp, const parsec_recursive_callback_t* data) {
    (void)data;
    dplasma_zgemm_Destruct(tp);
}
static void zpotrf_zherk_recursive_cb(parsec_taskpool_t* tp, const parsec_recursive_callback_t* data) {
    (void)data;
    dplasma_zherk_Destruct(tp);
}
static void zpotrf_ztrsm_recursive_cb(parsec_taskpool_t* tp, const parsec_recursive_callback_t* data) {
    (void)data;
    dplasma_ztrsm_Destruct(tp);
}
#endif /* PARSEC_HAVE_DEV_RECURSIVE_SUPPORT */

/**************************************************
 *               zpotrf_L: CPU                    *
 **************************************************/
static int zpotrf_L_potrf_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zpotrf_BODY_ARGS(task);
    int tempkm = k == descA->mt-1 ? descA->m - k*descA->mb : descA->mb;
    int iinfo = 0;
    int ldak = LDA(ddescA, T);

    CORE_zpotrf( uplo, tempkm, T, ldak, &iinfo );
    if ( iinfo != 0 && *INFO == 0 )
            *INFO = k*descA->mb+iinfo; /* Should return here */

    printlog("CORE_zpotrf( %d )\n\t( %s, %d, A(%d,%d)[%p], ldak %d) return info = %d\n",
             k,
             &dplasma_lapack_const(uplo), tempkm, k, k, T, ldak, iinfo );
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_trsm_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_ztrsm_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    int ldak = LDA(ddescA, T);
    int ldam = LDA(ddescA, C);

    CORE_ztrsm(dplasmaRight, dplasmaLower, dplasmaConjTrans, dplasmaNonUnit,
               tempmm, descA->nb,
               (dplasma_complex64_t)1.0, T /*A(k, k)*/, ldak,
                                         C /*A(m, k)*/, ldam);

    printlog("CORE_ztrsm( %d, %d )\n\t( %s, %s, %s, %s, %d, %d, %f, A(%d,%d)[%p], %d,  A(%d,%d)[%p], %d)\n",
             m, k,
             &dplasma_lapack_const( dplasmaRight ), &dplasma_lapack_const( dplasmaLower ),
             &dplasma_lapack_const( dplasmaConjTrans ), &dplasma_lapack_const( dplasmaNonUnit ),
             tempmm, descA->nb,
             1.0, k, k, T, ldak,
                  m, k, C, ldam);
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_herk_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zherk_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m*descA->mb : descA->mb;
    int ldam_A = LDA(ddescA, A);
    int ldam_T = LDA(ddescA, T);

    CORE_zherk(dplasmaLower, dplasmaNoTrans,
               tempmm, descA->mb,
               (double)-1.0, A /*A(m, k)*/, ldam_A,
               (double) 1.0, T /*A(m, m)*/, ldam_T);
    printlog("CORE_zherk( %d, %d )\n\t( %s, %s, %d, %d, %f, A(%d,%d)[%p], %d, %f, A(%d,%d)[%p], %d)\n",
             k, m,
             &dplasma_lapack_const( dplasmaLower ), &dplasma_lapack_const( dplasmaNoTrans ),
             tempmm, descA->mb,
             -1.0, m, k, A, ldam_A,
              1.0, m, m, T, ldam_T);
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_gemm_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zgemm_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    int ldam_A = LDA(ddescA, A);
    int ldan_B = LDA(ddescA, B);
    int ldam_C = LDA(ddescA, C);

    CORE_zgemm(dplasmaNoTrans, dplasmaConjTrans,
               tempmm, descA->mb, descA->mb,
               (dplasma_complex64_t)-1.0, A /*A(m, k)*/, ldam_A,
                                          B /*A(n, k)*/, ldan_B,
               (dplasma_complex64_t) 1.0, C /*A(m, n)*/, ldam_C);

    printlog("CORE_zgemm( %d, %d, %d )\n\t( %s, %s, %d, %d, %d, %f, A(%d,%d)[%p], %d, A(%d,%d)[%p], %d, %f, A(%d,%d)[%p], %d)\n",
             m, n, k,
             &dplasma_lapack_const( dplasmaNoTrans ),  &dplasma_lapack_const( dplasmaConjTrans ),
             tempmm, descA->mb, descA->mb,
             -1.0, m, k, A, ldam_A,
                   n, k, B, ldan_B,
              1.0, m, n, C, ldam_C);
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

/**************************************************
 *               zpotrf_U: CPU                    *
 **************************************************/
static int zpotrf_U_potrf_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zpotrf_BODY_ARGS(task);
    int tempkn = k == descA->nt-1 ? descA->n - k*descA->nb : descA->nb;
    int iinfo = 0;
    int ldak = LDA(ddescA, T);

    CORE_zpotrf(uplo, tempkn, T, ldak, &iinfo );

    if( iinfo != 0 && *INFO == 0 )
        *INFO = k*descA->nb+iinfo; /* Should return here */

    printlog("CORE_zpotrf( %d )\n\t( %s, %d, A(%d,%d)[%p], %d) return info = %d\n",
             k,
             &dplasma_lapack_const(uplo), tempkn, k, k, T, ldak, iinfo );
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_trsm_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_ztrsm_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    int ldak_T = LDA(ddescA, T);
    int ldak_C = LDA(ddescA, C);

    CORE_ztrsm(dplasmaLeft, dplasmaUpper, dplasmaConjTrans, dplasmaNonUnit,
               descA->mb, tempnn,
               (dplasma_complex64_t)1.0, T /*A(k, k)*/, ldak_T,
                                         C /*A(k, n)*/, ldak_C);

    printlog("CORE_ztrsm( %d, %d )\n\t( %s, %s, %s, %s, %d, %d, %f, A(%d,%d)[%p], %d,  A(%d,%d)[%p], %d)\n",
             k, n,
             &dplasma_lapack_const( dplasmaLeft ), &dplasma_lapack_const( dplasmaUpper ),
             &dplasma_lapack_const( dplasmaConjTrans ), &dplasma_lapack_const( dplasmaNonUnit ),
             descA->mb, tempnn,
             1.0, k, k, T, ldak_T,
                  k, n, C, ldak_C);
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_herk_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zherk_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n*descA->nb : descA->nb;
    int ldak = LDA(ddescA, A);
    int ldan = LDA(ddescA, T);

    CORE_zherk(dplasmaUpper, dplasmaConjTrans,
               tempnn, descA->mb,
               (double)-1.0, A /*A(k, n)*/, ldak,
               (double) 1.0, T /*A(n, n)*/, ldan);

    printlog("CORE_zherk( %d, %d )\n\t( %s, %s, %d, %d, %f, A(%d,%d)[%p], %d, %f, A(%d,%d)[%p], %d)\n",
             k, n,
             &dplasma_lapack_const( dplasmaUpper ), &dplasma_lapack_const( dplasmaConjTrans ),
             tempnn, descA->mb,
             -1.0, k, n, A, ldak,
              1.0, n, n, T, ldan);
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_gemm_cpu(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zgemm_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    int ldak_A = LDA(ddescA, A);
    int ldak_B = LDA(ddescA, B);
    int ldam_C = LDA(ddescA, C);

    CORE_zgemm(dplasmaConjTrans, dplasmaNoTrans,
               descA->mb, tempnn, descA->nb,
               (dplasma_complex64_t)-1.0, A /*A(k, m)*/, ldak_A,
                                          B /*A(k, n)*/, ldak_B,
               (dplasma_complex64_t) 1.0, C /*A(m, n)*/, ldam_C);

    printlog("CORE_zgemm( %d, %d, %d )\n\t( %s, %s, %d, %d, %d, %f, A(%d,%d)[%p], %d, A(%d,%d)[%p], %d, %f, A(%d,%d)[%p], %d)\n",
             m, n, k,
             &dplasma_lapack_const( dplasmaConjTrans ),  &dplasma_lapack_const( dplasmaNoTrans ),
             descA->mb, tempnn, descA->nb,
             -1.0, k, m, A, ldak_A,
                   k, n, B, ldak_B,
              1.0, m, n, C, ldam_C);
    (void)es; (void)args;
    return PARSEC_HOOK_RETURN_DONE;
}

#if defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT)
/**************************************************
 *               zpotrf_L: RECURSIVE              *
 **************************************************/
static int zpotrf_L_potrf_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                    const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zpotrf_BODY_ARGS(task);
    int tempkm = k == descA->mt-1 ? descA->m - k*descA->mb : descA->mb;
    (void)es; (void)args;

    if (tempkm > smallnb)
    {
        subtile_desc_t *small_descT;
        parsec_taskpool_t *parsec_zpotrf;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, tempkm, tempkm );
        small_descT->mat = T;

        parsec_zpotrf = dplasma_zpotrf_New(uplo, (parsec_tiled_matrix_t *)small_descT,
                                           &this_task->locals.info.value );

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zpotrf, zpotrf_L_recursive_cb,
                             1, small_descT);

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_L_trsm_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                   const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_ztrsm_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    (void)es; (void)args;

    if ( (tempmm > smallnb) || (descA->nb > smallnb) )
    {
        subtile_desc_t *small_descT;
        subtile_desc_t *small_descC;
        parsec_taskpool_t* parsec_ztrsm;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, descA->nb, descA->nb );
        small_descT->mat = T;

        small_descC = subtile_desc_create( descA, m, k,
                                           smallnb, smallnb, 0, 0, tempmm, descA->nb );
        small_descC->mat = C;

        parsec_ztrsm = dplasma_ztrsm_New(dplasmaRight, dplasmaLower,
                                        dplasmaConjTrans, dplasmaNonUnit,
                                        (dplasma_complex64_t)1.0,
                                        (parsec_tiled_matrix_t *)small_descT,
                                        (parsec_tiled_matrix_t *)small_descC );

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_ztrsm, zpotrf_ztrsm_recursive_cb,
                             2, small_descT, small_descC );

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_L_herk_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                   const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zherk_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m*descA->mb : descA->mb;
    (void)es; (void)args;

    if ( (tempmm > smallnb) || (descA->nb > smallnb) )
    {
        subtile_desc_t *small_descT;
        subtile_desc_t *small_descA;
        parsec_taskpool_t* parsec_zherk;

        small_descT = subtile_desc_create( descA, m, m,
                                           smallnb, smallnb, 0, 0, tempmm, tempmm );
        small_descT->mat = T;

        small_descA = subtile_desc_create( descA, m, k,
                                           smallnb, smallnb, 0, 0, tempmm, descA->nb );
        small_descA->mat = A;

        parsec_zherk = dplasma_zherk_New( dplasmaLower, dplasmaNoTrans,
                                         (double)-1.0, (parsec_tiled_matrix_t*) small_descA,
                                         (double)1.0,  (parsec_tiled_matrix_t*) small_descT);

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zherk, zpotrf_zherk_recursive_cb,
                             2, small_descA, small_descT);
        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_L_gemm_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                   const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zgemm_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    (void)es; (void)args;

    if ( (tempmm > smallnb) || (descA->nb > smallnb) )
    {
        subtile_desc_t *small_descA;
        subtile_desc_t *small_descB;
        subtile_desc_t *small_descC;
        parsec_taskpool_t *parsec_zgemm;

        small_descA = subtile_desc_create( descA, m, k,
                                           smallnb, smallnb, 0, 0, tempmm, descA->nb );
        small_descA->mat = A;

        small_descB = subtile_desc_create( descA, n, k,
                                           smallnb, smallnb, 0, 0, descA->mb, descA->nb );
        small_descB->mat = B;

        small_descC = subtile_desc_create( descA, m, n,
                                           smallnb, smallnb, 0, 0, tempmm, descA->nb );
        small_descC->mat = C;

        parsec_zgemm = dplasma_zgemm_New(dplasmaNoTrans, dplasmaConjTrans,
                                        (dplasma_complex64_t)-1.0,
                                        (parsec_tiled_matrix_t *)small_descA,
                                        (parsec_tiled_matrix_t *)small_descB,
                                        (dplasma_complex64_t) 1.0,
                                        (parsec_tiled_matrix_t *)small_descC);

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zgemm, zpotrf_zgemm_recursive_cb,
                             3, small_descA, small_descB, small_descC );

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go to CPU sequential kernel */
    return PARSEC_HOOK_RETURN_NEXT;
}

/**************************************************
 *               zpotrf_U: RECURSIVE              *
 **************************************************/
static int zpotrf_U_potrf_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                    const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zpotrf_BODY_ARGS(task);
    int tempkn = k == descA->nt-1 ? descA->n - k*descA->nb : descA->nb;
    (void)es; (void)args;

    if (tempkn > smallnb)
    {
        subtile_desc_t *small_descT;
        parsec_taskpool_t *parsec_zpotrf;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, tempkn, tempkn );
        small_descT->mat = T;

        parsec_zpotrf = dplasma_zpotrf_New(uplo, (parsec_tiled_matrix_t *)small_descT,
                                           &this_task->locals.info.value );

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zpotrf, zpotrf_U_recursive_cb,
                             1, small_descT);

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_U_trsm_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                   const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_ztrsm_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    (void)es; (void)args;

    if ( (tempnn > smallnb) || (descA->mb > smallnb) )
    {
        subtile_desc_t *small_descT;
        subtile_desc_t *small_descC;
        parsec_taskpool_t* parsec_ztrsm;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, descA->mb, descA->mb );
        small_descT->mat = T;

        small_descC = subtile_desc_create( descA, k, n,
                                           smallnb, smallnb, 0, 0, descA->mb, tempnn );
        small_descC->mat = C;

        parsec_ztrsm = dplasma_ztrsm_New(dplasmaLeft, dplasmaUpper,
                                        dplasmaConjTrans, dplasmaNonUnit,
                                        (dplasma_complex64_t)1.0,
                                        (parsec_tiled_matrix_t *)small_descT,
                                        (parsec_tiled_matrix_t *)small_descC );

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_ztrsm, zpotrf_ztrsm_recursive_cb,
                             2, small_descT, small_descC );

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_U_herk_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                   const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zherk_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n*descA->nb : descA->nb;
    (void)es; (void)args;

    if ( (tempnn > smallnb) || (descA->mb > smallnb) )
    {
        subtile_desc_t *small_descT;
        subtile_desc_t *small_descA;
        parsec_taskpool_t* parsec_zherk;

        small_descT = subtile_desc_create( descA, n, n,
                                           smallnb, smallnb, 0, 0, tempnn, tempnn );
        small_descT->mat = T;

        small_descA = subtile_desc_create( descA, k, n,
                                           smallnb, smallnb, 0, 0, descA->mb, tempnn );
        small_descA->mat = A;

        parsec_zherk = dplasma_zherk_New( dplasmaUpper, dplasmaConjTrans,
                                         (double)-1.0, (parsec_tiled_matrix_t*) small_descA,
                                         (double)1.0,  (parsec_tiled_matrix_t*) small_descT);

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zherk, zpotrf_zherk_recursive_cb,
                             2, small_descA, small_descT);
        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_U_gemm_recursive(parsec_execution_stream_t *es, parsec_task_t *task,
                                   const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zgemm_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    (void)es; (void)args;

    if ( (tempnn > smallnb) || (descA->mb > smallnb) )
    {
        subtile_desc_t *small_descA;
        subtile_desc_t *small_descB;
        subtile_desc_t *small_descC;
        parsec_taskpool_t *parsec_zgemm;

        small_descA = subtile_desc_create( descA, k, m,
                                           smallnb, smallnb, 0, 0, descA->mb, descA->nb );
        small_descA->mat = A;

        small_descB = subtile_desc_create( descA, k, n,
                                           smallnb, smallnb, 0, 0, descA->mb, tempnn );
        small_descB->mat = B;

        small_descC = subtile_desc_create( descA, m, n,
                                           smallnb, smallnb, 0, 0, descA->mb, tempnn );
        small_descC->mat = C;

        parsec_zgemm = dplasma_zgemm_New(dplasmaConjTrans, dplasmaNoTrans,
                                        (dplasma_complex64_t)-1.0,
                                        (parsec_tiled_matrix_t *)small_descA,
                                        (parsec_tiled_matrix_t *)small_descB,
                                        (dplasma_complex64_t) 1.0,
                                        (parsec_tiled_matrix_t *)small_descC);

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zgemm, zpotrf_zgemm_recursive_cb,
                             3, small_descA, small_descB, small_descC );

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go to CPU sequential kernel */
    return PARSEC_HOOK_RETURN_NEXT;
}
#endif /* PARSEC_HAVE_DEV_RECURSIVE_SUPPORT */

#if defined(DPLASMA_HAVE_CUDA)
/**************************************************
 *               CUDA                             *
 **************************************************/
static int zpotrf_cuda_potrf(parsec_device_gpu_module_t *gpu_device,
                             int ldak, int tempkk, void *T, dplasma_enum_t uplo,
                             int cuda_workspaces_infokey, dplasma_cuda_handles_t *handles)
{
    cusolverStatus_t status;
    dplasma_potrf_gpu_workspaces_t *wp;
    cuDoubleComplex *workspace;
    int             *d_iinfo;

    wp = parsec_info_get(&gpu_device->super.infos, cuda_workspaces_infokey);
    /* The scratch allocation failed; retry once device memory frees up.
     * parsec_info_get does not cache a NULL, so the constructor runs again. */
    if( NULL == wp ) return PARSEC_HOOK_RETURN_AGAIN;

    workspace = (cuDoubleComplex*)wp->tmpmem;
    d_iinfo   = (int*)(wp->tmpmem + wp->lwork * sizeof(cuDoubleComplex));

    status = cusolverDnZpotrf( handles->cusolverDn_handle, dplasma_cublas_fill(uplo), tempkk, T, ldak, workspace, wp->lwork, d_iinfo);
    DPLASMA_CUSOLVER_CHECK_STATUS( "cusolverDnZpotrf ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_potrf_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                               const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zpotrf_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempkm = k == descA->mt-1 ? descA->m - k*descA->mb : descA->mb;
    dplasma_cuda_handles_t *handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);
    (void)es;
    return zpotrf_cuda_potrf(gpu_device, LDA(ddescA, T), tempkm, T, uplo, cuda_workspaces_infokey, handles);
}

static int zpotrf_U_potrf_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                               const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zpotrf_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempkn = k == descA->nt-1 ? descA->n - k*descA->nb : descA->nb;
    dplasma_cuda_handles_t *handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);
    (void)es;
    return zpotrf_cuda_potrf(gpu_device, LDA(ddescA, T), tempkn, T, uplo, cuda_workspaces_infokey, handles);
}

static int zpotrf_L_trsm_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_ztrsm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    int ldak = LDA(ddescA, T);
    int ldam = LDA(ddescA, C);
    dplasma_cuda_handles_t *handles;
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex zone  = make_cuDoubleComplex( 1., 0.);
#else
    double zone = 1.;
#endif
    cublasStatus_t status;
    handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);
    cublasSetStream( handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    status = cublasZtrsm_v2(handles->cublas_handle,
                            CUBLAS_SIDE_RIGHT, CUBLAS_FILL_MODE_LOWER,
                            CUBLAS_OP_C, CUBLAS_DIAG_NON_UNIT,
                            tempmm, descA->nb,
                            &zone, T, ldak, C, ldam);
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZtrsm_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_trsm_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_ztrsm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempnn = n == descA->nt - 1 ? descA->n - n * descA->nb : descA->nb;
    int ldak_T = LDA(ddescA, T);
    int ldak_C = LDA(ddescA, C);
    dplasma_cuda_handles_t *handles;
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex zone  = make_cuDoubleComplex( 1., 0.);
#else
    double zone = 1.;
#endif
    cublasStatus_t status;
    handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);
    cublasSetStream( handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    status = cublasZtrsm_v2(handles->cublas_handle,
                            CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_UPPER,
                            CUBLAS_OP_C, CUBLAS_DIAG_NON_UNIT,
                            descA->mb, tempnn,
                            &zone, T, ldak_T, C, ldak_C);
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZtrsm_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_herk_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zherk_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempmm = m == descA->mt-1 ? descA->m - m*descA->mb : descA->mb;
    int ldam_A = LDA(ddescA, A);
    int ldam_T = LDA(ddescA, T);
    dplasma_cuda_handles_t *handles;
    double zone  =  1.;
    double mzone = -1.;
    cublasStatus_t status;

    handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);
    cublasSetStream( handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    status = cublasZherk_v2( handles->cublas_handle,
                             CUBLAS_FILL_MODE_LOWER, CUBLAS_OP_N,
                             tempmm, descA->mb,
                             &mzone, A, ldam_A,
                             &zone, T, ldam_T);
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZherk_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_herk_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zherk_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempnn = n == descA->nt-1 ? descA->n - n*descA->nb : descA->nb;
    int ldak = LDA(ddescA, A);
    int ldan = LDA(ddescA, T);
    dplasma_cuda_handles_t *handles;
    double zone  =  1.;
    double mzone = -1.;
    cublasStatus_t status;

    handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);
    cublasSetStream( handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    status = cublasZherk_v2( handles->cublas_handle,
                             CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C,
                             tempnn, descA->mb,
                             &mzone, A, ldak,
                             &zone, T, ldan);
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZherk_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_gemm_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zgemm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex zone  = make_cuDoubleComplex( 1., 0.);
    cuDoubleComplex mzone = make_cuDoubleComplex(-1., 0.);
#else
    double zone  =  1.;
    double mzone = -1.;
#endif
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    int ldam_A = LDA(ddescA, A);
    int ldan_B = LDA(ddescA, B);
    int ldam_C = LDA(ddescA, C);
    assert( ldam_A <= descA->mb );
    assert( ldan_B <= descA->mb );
    assert( ldam_C <= descA->mb );

    cublasStatus_t status;
    dplasma_cuda_handles_t *handles;
    handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);

    cublasSetStream( handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    status = cublasZgemm_v2( handles->cublas_handle,
                             CUBLAS_OP_N, CUBLAS_OP_C,
                             tempmm, descA->mb, descA->mb,
                             &mzone, (cuDoubleComplex*)A, ldam_A,
                                     (cuDoubleComplex*)B, ldan_B,
                             &zone,  (cuDoubleComplex*)C, ldam_C );
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZgemm_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_gemm_cuda(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zgemm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
#if defined(PRECISION_z) || defined(PRECISION_c)
    cuDoubleComplex zone  = make_cuDoubleComplex( 1., 0.);
    cuDoubleComplex mzone = make_cuDoubleComplex(-1., 0.);
#else
    double zone  =  1.;
    double mzone = -1.;
#endif
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    int ldak_A = LDA(ddescA, A);
    int ldak_B = LDA(ddescA, B);
    int ldam_C = LDA(ddescA, C);
    assert( ldak_A <= descA->mb );
    assert( ldak_B <= descA->mb );
    assert( ldam_C <= descA->mb );

    cublasStatus_t status;
    dplasma_cuda_handles_t *handles;
    handles = parsec_info_get(&gpu_stream->infos, cuda_handles_infokey);
    assert(NULL != handles);

    cublasSetStream( handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    status = cublasZgemm_v2( handles->cublas_handle,
                             CUBLAS_OP_C, CUBLAS_OP_N,
                             descA->mb, tempnn, descA->nb,
                             &mzone, (cuDoubleComplex*)A, ldak_A,
                                     (cuDoubleComplex*)B, ldak_B,
                             &zone,  (cuDoubleComplex*)C, ldam_C);
    DPLASMA_CUBLAS_CHECK_STATUS( "cublasZgemm_v2 ", status, {return PARSEC_HOOK_RETURN_DISABLE;} );

    printloggpu("zgemm( %d, %d, %d )\n\t( %s, %s, %d, %d, %d, %f, A(%d,%d)[%p], %d, A(%d,%d)[%p], %d, %f, A(%d,%d)[%p], %d)\n",
                 m, n, k,
                 &dplasma_lapack_const( dplasmaConjTrans ),  &dplasma_lapack_const( dplasmaNoTrans ),
                 descA->mb, tempnn, descA->nb,
                 -1.0, k, m, A, ldak_A,
                       k, n, B, ldak_B,
                  1.0, m, n, C, ldam_C);
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}
#endif /* defined(DPLASMA_HAVE_CUDA) */

#if defined(DPLASMA_HAVE_HIP)
/**************************************************
 *               HIP                              *
 **************************************************/
static int zpotrf_hip_potrf(parsec_device_gpu_module_t *gpu_device,
                            int ldak, int tempkk, void *T, dplasma_enum_t uplo,
                            int hip_workspaces_infokey, dplasma_hip_handles_t *handles)
{
    rocblas_status status;
    rocblas_fill rocblas_uplo = (PlasmaLower == uplo) ? rocblas_fill_lower : rocblas_fill_upper;
    dplasma_potrf_gpu_workspaces_t *wp;
    int *d_iinfo;

    wp = parsec_info_get(&gpu_device->super.infos, hip_workspaces_infokey);
    /* The scratch allocation failed; retry once device memory frees up.
     * parsec_info_get does not cache a NULL, so the constructor runs again. */
    if( NULL == wp ) return PARSEC_HOOK_RETURN_AGAIN;
    d_iinfo = (int*)wp->tmpmem;

    status = rocsolver_zpotrf( handles->hipblas_handle, rocblas_uplo, tempkk, T, ldak, d_iinfo);
    DPLASMA_ROCBLAS_CHECK_ERROR("rocsolver_zpotrf", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_potrf_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zpotrf_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempkm = k == descA->mt-1 ? descA->m - k*descA->mb : descA->mb;
    dplasma_hip_handles_t *handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    (void)es;
    return zpotrf_hip_potrf(gpu_device, LDA(ddescA, T), tempkm, T, uplo, hip_workspaces_infokey, handles);
}

static int zpotrf_U_potrf_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                              const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zpotrf_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempkn = k == descA->nt-1 ? descA->n - k*descA->nb : descA->nb;
    dplasma_hip_handles_t *handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    (void)es;
    return zpotrf_hip_potrf(gpu_device, LDA(ddescA, T), tempkn, T, uplo, hip_workspaces_infokey, handles);
}

static int zpotrf_L_trsm_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_ztrsm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    int ldak = LDA(ddescA, T);
    int ldam = LDA(ddescA, C);
    dplasma_hip_handles_t *handles;
#if defined(PRECISION_z) || defined(PRECISION_c)
    hipblasDoubleComplex zone  = { 1., 0. };
#else
    double zone = 1.;
#endif
    hipblasStatus_t status;
    handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    status = hipblasZtrsm(handles->hipblas_handle,
                                 HIPBLAS_SIDE_RIGHT, HIPBLAS_FILL_MODE_LOWER,
                                 HIPBLAS_OP_C, HIPBLAS_DIAG_NON_UNIT,
                                 tempmm, descA->nb,
                                 &zone, T, ldak, C, ldam);
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZtrsm", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_trsm_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_ztrsm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempnn = n == descA->nt - 1 ? descA->n - n * descA->nb : descA->nb;
    int ldak_T = LDA(ddescA, T);
    int ldak_C = LDA(ddescA, C);
#if defined(PRECISION_z) || defined(PRECISION_c)
    hipblasDoubleComplex zone  = { 1., 0. };
#else
    double zone = 1.;
#endif
    hipblasStatus_t status;
    dplasma_hip_handles_t *handles;
    handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    status = hipblasZtrsm(handles->hipblas_handle,
                                 HIPBLAS_SIDE_LEFT, HIPBLAS_FILL_MODE_UPPER,
                                 HIPBLAS_OP_C, HIPBLAS_DIAG_NON_UNIT,
                                 descA->mb, tempnn,
                                 &zone, T, ldak_T, C, ldak_C);
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZtrsm", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_herk_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zherk_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempmm = m == descA->mt-1 ? descA->m - m*descA->mb : descA->mb;
    int ldam_A = LDA(ddescA, A);
    int ldam_T = LDA(ddescA, T);
    dplasma_hip_handles_t *handles;
    double zone  =  1.;
    double mzone = -1.;
    hipblasStatus_t status;

    handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    status = hipblasZherk( handles->hipblas_handle,
                                  HIPBLAS_FILL_MODE_LOWER, HIPBLAS_OP_N,
                                  tempmm, descA->mb,
                                  &mzone, A, ldam_A,
                                  &zone, T, ldam_T);
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZherk", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_herk_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zherk_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
    int tempnn = n == descA->nt-1 ? descA->n - n*descA->nb : descA->nb;
    int ldak = LDA(ddescA, A );
    int ldan = LDA(ddescA, T );
    double zone  =  1.;
    double mzone = -1.;
    hipblasStatus_t status;
    dplasma_hip_handles_t *handles;

    handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    status = hipblasZherk(handles->hipblas_handle,
                                  HIPBLAS_FILL_MODE_UPPER, HIPBLAS_OP_T,
                                  tempnn, descA->mb,
                                  &mzone, A, ldak,
                                  &zone, T, ldan);
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZherk", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_L_gemm_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_L_potrf_zgemm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
#if defined(PRECISION_z) || defined(PRECISION_c)
    hipblasDoubleComplex zone  = {  1., 0. };
    hipblasDoubleComplex mzone = { -1., 0. };
#else
    double zone  =  1.;
    double mzone = -1.;
#endif
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    int ldam_A = LDA(ddescA, A);
    int ldan_B = LDA(ddescA, B);
    int ldam_C = LDA(ddescA, C);
    assert( ldam_A <= descA->mb );
    assert( ldan_B <= descA->mb );
    assert( ldam_C <= descA->mb );

    hipblasStatus_t status;
    dplasma_hip_handles_t *handles;
    handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    status = hipblasZgemm( handles->hipblas_handle,
                                  HIPBLAS_OP_N, HIPBLAS_OP_C,
                                  tempmm, descA->mb, descA->mb,
                                  &mzone, A, ldam_A,
                                          B, ldan_B,
                                  &zone,  C, ldam_C );
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZgemm", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}

static int zpotrf_U_gemm_hip(parsec_execution_stream_t *es, parsec_task_t *task,
                             const parsec_body_args_t *args)
{
    PARSEC_zpotrf_U_potrf_zgemm_BODY_ARGS(task);
    parsec_device_gpu_module_t *gpu_device = args->gpu.device;
    parsec_gpu_exec_stream_t *gpu_stream = args->gpu.stream;
#if defined(PRECISION_z) || defined(PRECISION_c)
    hipblasDoubleComplex zone  = {  1., 0. };
    hipblasDoubleComplex mzone = { -1., 0. };
#else
    double zone  =  1.;
    double mzone = -1.;
#endif
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    int ldak_A = LDA(ddescA, A);
    int ldak_B = LDA(ddescA, B);
    int ldam_C = LDA(ddescA, C);
    assert( ldak_A <= descA->mb );
    assert( ldak_B <= descA->mb );
    assert( ldam_C <= descA->mb );

    hipblasStatus_t status;
    dplasma_hip_handles_t *handles;
    handles = parsec_info_get(&gpu_stream->infos, hip_handles_infokey);
    assert(NULL != handles);
    status = hipblasZgemm( handles->hipblas_handle,
                                  HIPBLAS_OP_C, HIPBLAS_OP_N,
                                  descA->mb, tempnn, descA->nb,
                                  &mzone, A, ldak_A,
                                          B, ldak_B,
                                  &zone,  C, ldam_C);
    DPLASMA_HIPBLAS_CHECK_ERROR("hipblasZgemm", status, {return PARSEC_HOOK_RETURN_DISABLE;});
    (void)es; (void)gpu_device;
    return PARSEC_HOOK_RETURN_DONE;
}
#endif /* defined(DPLASMA_HAVE_HIP) */

/* For each task class, in the order the runtime tries them: GPUs, then the
 * recursive version, which falls back to the CPU one for small tiles. */
#define ZPOTRF_INCARNATIONS(UPLO, TC, KERNEL)                                                    \
    ZPOTRF_CUDA_INCARNATION(UPLO, TC, KERNEL)                                                    \
    ZPOTRF_HIP_INCARNATION(UPLO, TC, KERNEL)                                                     \
    ZPOTRF_RECURSIVE_INCARNATION(UPLO, TC, KERNEL)                                               \
    { TC, PARSEC_DEV_CPU, zpotrf_##UPLO##_##KERNEL##_cpu },
#if defined(DPLASMA_HAVE_CUDA)
#define ZPOTRF_CUDA_INCARNATION(UPLO, TC, KERNEL) { TC, PARSEC_DEV_CUDA, zpotrf_##UPLO##_##KERNEL##_cuda },
#else
#define ZPOTRF_CUDA_INCARNATION(UPLO, TC, KERNEL)
#endif
#if defined(DPLASMA_HAVE_HIP)
#define ZPOTRF_HIP_INCARNATION(UPLO, TC, KERNEL) { TC, PARSEC_DEV_HIP, zpotrf_##UPLO##_##KERNEL##_hip },
#else
#define ZPOTRF_HIP_INCARNATION(UPLO, TC, KERNEL)
#endif
#if defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT)
#define ZPOTRF_RECURSIVE_INCARNATION(UPLO, TC, KERNEL) { TC, PARSEC_DEV_RECURSIVE, zpotrf_##UPLO##_##KERNEL##_recursive },
#else
#define ZPOTRF_RECURSIVE_INCARNATION(UPLO, TC, KERNEL)
#endif

static const dplasma_incarnation_t zpotrf_L_incarnations[] = {
    ZPOTRF_INCARNATIONS(L, "potrf_zpotrf", potrf)
    ZPOTRF_INCARNATIONS(L, "potrf_ztrsm",  trsm)
    ZPOTRF_INCARNATIONS(L, "potrf_zherk",  herk)
    ZPOTRF_INCARNATIONS(L, "potrf_zgemm",  gemm)
};
static const dplasma_incarnation_t zpotrf_U_incarnations[] = {
    ZPOTRF_INCARNATIONS(U, "potrf_zpotrf", potrf)
    ZPOTRF_INCARNATIONS(U, "potrf_ztrsm",  trsm)
    ZPOTRF_INCARNATIONS(U, "potrf_zherk",  herk)
    ZPOTRF_INCARNATIONS(U, "potrf_zgemm",  gemm)
};

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zpotrf_New - Generates the taskpool that Computes the Cholesky
 * factorization of a symmetric positive definite (or Hermitian positive
 * definite in the complex case) matrix A, with or without recursive calls.
 * The factorization has the form
 *
 *    \f[ A = \{_{L\times L^H, if uplo = dplasmaLower}^{U^H\times U, if uplo = dplasmaUpper} \f]
 *
 *  where U is an upper triangular matrix and L is a lower triangular matrix.
 *
 * WARNING: The computations are not done by this call.
 *
 * If you want to enable the recursive DAGs, don't forget to set the recursive
 * tile size and to synchonize the taskpool ids after the computations since those
 * are for now local. You can follow the code of dplasma_zpotrf_rec() as an
 * example to do this.
 *
 * Hierarchical DAG Scheduling for Hybrid Distributed Systems; Wu, Wei and
 * Bouteiller, Aurelien and Bosilca, George and Faverge, Mathieu and Dongarra,
 * Jack. 29th IEEE International Parallel & Distributed Processing Symposium,
 * May 2015. (https://hal.inria.fr/hal-0107835)
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          = dplasmaUpper: Upper triangle of A is referenced;
 *          = dplasmaLower: Lower triangle of A is referenced.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the uplo part of A is overwritten with the factorized
 *          matrix.
 *
 * @param[out] info
 *          Address where to store the output information of the factorization,
 *          this is not synchronized between the nodes, and might not be set
 *          when function exists.
 *          On DAG completion:
 *              - info = 0 on all nodes if successful.
 *              - info > 0 if the leading minor of order i of A is not positive
 *                definite, so the factorization could not be completed, and the
 *                solution has not been computed. Info will be equal to i on the
 *                node that owns the diagonal element (i,i), and 0 on all other
 *                nodes.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zpotrf_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zpotrf
 * @sa dplasma_zpotrf_Destruct
 * @sa dplasma_cpotrf_New
 * @sa dplasma_dpotrf_New
 * @sa dplasma_spotrf_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zpotrf_New( dplasma_enum_t uplo,
                    parsec_tiled_matrix_t *A,
                    int *info )
{
    parsec_zpotrf_L_taskpool_t *parsec_zpotrf = NULL;
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
    char workspace_info_name[64];
    static int uid = 0;
#endif
    parsec_taskpool_t *tp = NULL;
    int rc;
    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection(A);

    /* Check input arguments */
    if ((uplo != dplasmaUpper) && (uplo != dplasmaLower)) {
        dplasma_error("dplasma_zpotrf_New", "illegal value of uplo");
        return NULL /*-1*/;
    }

    *info = 0;

    if ( uplo == dplasmaUpper ) {
        tp = (parsec_taskpool_t*)parsec_zpotrf_U_new( uplo, ddc_A, info);
        rc = dplasma_add_incarnations(tp, zpotrf_U_incarnations,
                                      sizeof(zpotrf_U_incarnations) / sizeof(zpotrf_U_incarnations[0]));
    } else {
        tp = (parsec_taskpool_t*)parsec_zpotrf_L_new( uplo, ddc_A, info);
        rc = dplasma_add_incarnations(tp, zpotrf_L_incarnations,
                                      sizeof(zpotrf_L_incarnations) / sizeof(zpotrf_L_incarnations[0]));
    }
    if( PARSEC_SUCCESS != rc ) {
        dplasma_error("dplasma_zpotrf_New", "the runtime refused an incarnation");
        parsec_taskpool_free(tp);
        dplasma_unwrap_data_collection(ddc_A);
        return NULL;
    }
    parsec_zpotrf =  (parsec_zpotrf_L_taskpool_t*)tp;


    parsec_zpotrf->_g_PRI_CHANGE = dplasma_aux_get_priority_limit( "POTRF", A );
    if(0 == parsec_zpotrf->_g_PRI_CHANGE)
      parsec_zpotrf->_g_PRI_CHANGE = A->nt;
#if defined(DPLASMA_HAVE_CUDA)
    /* It doesn't cost anything to define these infos if we have CUDA but
     * don't have GPUs on the current machine, so we do it non-conditionally */
    parsec_zpotrf->_g_cuda_handles_infokey = parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL);
    snprintf(workspace_info_name, 64, "DPLASMA::ZPOTRF(%d)::WS", uid++);
    parsec_zpotrf->_g_cuda_workspaces_infokey = parsec_info_register(&parsec_per_device_infos, workspace_info_name,
                                                           zpotrf_destroy_cuda_workspace, NULL,
                                                           zpotrf_create_cuda_workspace, parsec_zpotrf,
                                                           NULL);
#else
    parsec_zpotrf->_g_cuda_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    parsec_zpotrf->_g_cuda_workspaces_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif
#if defined(DPLASMA_HAVE_HIP)
    /* It doesn't cost anything to define these infos if we have HIP but
     * don't have GPUs on the current machine, so we do it non-conditionally */
    parsec_zpotrf->_g_hip_handles_infokey = parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::HIP::HANDLES", NULL);
    snprintf(workspace_info_name, 64, "DPLASMA::ZPOTRF(%d)::WS", uid++);
    parsec_zpotrf->_g_hip_workspaces_infokey = parsec_info_register(&parsec_per_device_infos, workspace_info_name,
                                                           zpotrf_destroy_hip_workspace, NULL,
                                                           zpotrf_create_hip_workspace, parsec_zpotrf,
                                                           NULL);
#else
    parsec_zpotrf->_g_hip_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    parsec_zpotrf->_g_hip_workspaces_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif
    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    assert(shape == MAX_SHAPES);
    return tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zpotrf_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zpotrf_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zpotrf_New
 * @sa dplasma_zpotrf
 *
 ******************************************************************************/
void
dplasma_zpotrf_Destruct( parsec_taskpool_t *tp )
{
    parsec_zpotrf_L_taskpool_t *parsec_zpotrf = (parsec_zpotrf_L_taskpool_t *)tp;
    dplasma_clean_adtt_all_loc(parsec_zpotrf->_g_ddescA, MAX_SHAPES);
    dplasma_data_collection_t * ddc_A = parsec_zpotrf->_g_ddescA;

#if defined(DPLASMA_HAVE_CUDA)
    parsec_info_unregister(&parsec_per_device_infos, parsec_zpotrf->_g_cuda_workspaces_infokey, NULL);
#endif
#if defined(DPLASMA_HAVE_HIP)
    parsec_info_unregister(&parsec_per_device_infos, parsec_zpotrf->_g_hip_workspaces_infokey, NULL);
#endif

    parsec_taskpool_free(tp);
    /* free the dplasma_data_collection_t */
    dplasma_unwrap_data_collection(ddc_A);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zpotrf - Computes the Cholesky factorization of a symmetric positive
 * definite (or Hermitian positive definite in the complex case) matrix A.
 * The factorization has the form
 *
 *    \f[ A = \{_{L\times L^H, if uplo = dplasmaLower}^{U^H\times U, if uplo = dplasmaUpper} \f]
 *
 *  where U is an upper triangular matrix and L is a lower triangular matrix.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          = dplasmaUpper: Upper triangle of A is referenced;
 *          = dplasmaLower: Lower triangle of A is referenced.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the uplo part of A is overwritten with the factorized
 *          matrix.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *          \retval > 0 if the leading minor of order i of A is not positive
 *          definite, so the factorization could not be completed, and the
 *          solution has not been computed. Info will be equal to i on the node
 *          that owns the diagonal element (i,i), and 0 on all other nodes.
 *
 *******************************************************************************
 *
 * @sa dplasma_zpotrf_New
 * @sa dplasma_zpotrf_Destruct
 * @sa dplasma_cpotrf
 * @sa dplasma_dpotrf
 * @sa dplasma_spotrf
 *
 ******************************************************************************/
int
dplasma_zpotrf( parsec_context_t *parsec,
                dplasma_enum_t uplo,
                parsec_tiled_matrix_t *A )
{
    parsec_taskpool_t *parsec_zpotrf = NULL;
    int info = 0, ginfo = 0 ;

    parsec_zpotrf = dplasma_zpotrf_New( uplo, A, &info );

    if ( parsec_zpotrf != NULL )
    {
        parsec_context_add_taskpool( parsec, (parsec_taskpool_t*)parsec_zpotrf);
        dplasma_wait_until_completion(parsec);
        dplasma_zpotrf_Destruct( parsec_zpotrf );
    }

    /* This covers both cases when we have not compiled with MPI, or we don't need to do the reduce */
    ginfo = info;
#if defined(PARSEC_HAVE_MPI)
    /* If we don't need to reduce, don't do it, this way we don't require MPI to be initialized */
    if( A->super.nodes > 1 )
        MPI_Allreduce( &info, &ginfo, 1, MPI_INT, MPI_MAX, *(MPI_Comm*)dplasma_pcomm);
#endif

    return ginfo;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zpotrf_rec - Computes the Cholesky factorization of a symmetric
 * positive definite (or Hermitian positive definite in the complex case) matrix
 * An, using the recursive DAGs feature if hmb is smaller than A.mb or A.nb.
 * The factorization has the form
 *
 *    \f[ A = \{_{L\times L^H, if uplo = dplasmaLower}^{U^H\times U, if uplo = dplasmaUpper} \f]
 *
 *  where U is an upper triangular matrix and L is a lower triangular matrix.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          = dplasmaUpper: Upper triangle of A is referenced;
 *          = dplasmaLower: Lower triangle of A is referenced.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the uplo part of A is overwritten with the factorized
 *          matrix.
 *
 * @param[in] hmb
 *          The tile size to use for the smaller recursive call.
 *          If hmb <= 0 or hmb > A.mb, the classic algorithm without recursive
 *          calls is applied.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *          \retval > 0 if the leading minor of order i of A is not positive
 *          definite, so the factorization could not be completed, and the
 *          solution has not been computed. Info will be equal to i on the node
 *          that owns the diagonal element (i,i), and 0 on all other nodes.
 *
 *******************************************************************************
 *
 * @sa dplasma_zpotrf_New
 * @sa dplasma_zpotrf_Destruct
 * @sa dplasma_cpotrf
 * @sa dplasma_dpotrf
 * @sa dplasma_spotrf
 *
 ******************************************************************************/
int
dplasma_zpotrf_rec( parsec_context_t *parsec,
                    dplasma_enum_t uplo,
                    parsec_tiled_matrix_t *A, int hmb )
{
    parsec_taskpool_t *parsec_zpotrf = NULL;
    int info = 0, ginfo = 0 ;

    parsec_zpotrf = dplasma_zpotrf_New( uplo, A, &info );
    if ( parsec_zpotrf != NULL )
    {
        dplasma_zpotrf_setrecursive( (parsec_taskpool_t*)parsec_zpotrf, hmb );
        parsec_context_add_taskpool( parsec, (parsec_taskpool_t*)parsec_zpotrf);
        dplasma_wait_until_completion(parsec);
        dplasma_zpotrf_Destruct( parsec_zpotrf );
        parsec_taskpool_sync_ids(); /* recursive DAGs are not synchronous on ids */
    }

    /* This covers both cases when we have not compiled with MPI, or we don't need to do the reduce */
    ginfo = info;
#if defined(PARSEC_HAVE_MPI)
    /* If we don't need to reduce, don't do it, this way we don't require MPI to be initialized */
    if( A->super.nodes > 1 )
        MPI_Allreduce( &info, &ginfo, 1, MPI_INT, MPI_MAX, *(MPI_Comm*)dplasma_pcomm);
#endif
    return ginfo;
}
