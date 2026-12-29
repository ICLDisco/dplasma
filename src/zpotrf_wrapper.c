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
#include "dplasma_zkernels.h"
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
 * The incarnations of the task classes of zpotrf_L.jdf and zpotrf_U.jdf. They
 * implement the task interfaces ZPOTRF, ZTRSM, ZHERK and ZGEMM: the CPU, CUDA
 * and HIP kernels of these interfaces (dplasma_zkernels.c) serve both JDFs.
 * The recursive versions build a new taskpool on the tiles of descA, so they
 * stay specific to each task class, and PARSEC_<jdf>_<task class>_BODY_ARGS()
 * gives them the names a BODY could use.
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

    if( (0 < task->locals->info.value) && (0 == *parent->_g_INFO) ) {
        /* we need to scale the INFO according to the parent taskpool tile size */
        *parent->_g_INFO = task->locals->info.value + task->locals->k.value * parent->_g_descA->nb;
    }
    dplasma_zpotrf_Destruct(tp);
}
static void zpotrf_U_recursive_cb(parsec_taskpool_t* tp, const parsec_recursive_callback_t* data)
{
    __parsec_zpotrf_U_potrf_zpotrf_task_t* task = (__parsec_zpotrf_U_potrf_zpotrf_task_t*)data->task;
    parsec_zpotrf_U_taskpool_t* parent = (parsec_zpotrf_U_taskpool_t*)task->taskpool;

    if( (0 < task->locals->info.value) && (0 == *parent->_g_INFO) ) {
        *parent->_g_INFO = task->locals->info.value + task->locals->k.value * parent->_g_descA->nb;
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

#if defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT)
/**************************************************
 *               zpotrf_L: RECURSIVE              *
 **************************************************/
static int zpotrf_L_potrf_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_L_potrf_zpotrf_BODY_ARGS(task);
    int tempkm = k == descA->mt-1 ? descA->m - k*descA->mb : descA->mb;
    (void)es;

    if (tempkm > smallnb)
    {
        subtile_desc_t *small_descT;
        parsec_taskpool_t *parsec_zpotrf;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, tempkm, tempkm );
        small_descT->mat = T;

        parsec_zpotrf = dplasma_zpotrf_New(uplo, (parsec_tiled_matrix_t *)small_descT,
                                           &this_task->locals->info.value );

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zpotrf, zpotrf_L_recursive_cb,
                             1, small_descT);

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_L_trsm_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_L_potrf_ztrsm_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    (void)es;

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

static int zpotrf_L_herk_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_L_potrf_zherk_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m*descA->mb : descA->mb;
    (void)es;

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

static int zpotrf_L_gemm_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_L_potrf_zgemm_BODY_ARGS(task);
    int tempmm = m == descA->mt-1 ? descA->m - m * descA->mb : descA->mb;
    (void)es;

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
static int zpotrf_U_potrf_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_U_potrf_zpotrf_BODY_ARGS(task);
    int tempkn = k == descA->nt-1 ? descA->n - k*descA->nb : descA->nb;
    (void)es;

    if (tempkn > smallnb)
    {
        subtile_desc_t *small_descT;
        parsec_taskpool_t *parsec_zpotrf;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, tempkn, tempkn );
        small_descT->mat = T;

        parsec_zpotrf = dplasma_zpotrf_New(uplo, (parsec_tiled_matrix_t *)small_descT,
                                           &this_task->locals->info.value );

        parsec_recursivecall((parsec_task_t*)this_task,
                             parsec_zpotrf, zpotrf_U_recursive_cb,
                             1, small_descT);

        return PARSEC_HOOK_RETURN_ASYNC;
    }
    /* Go for the sequential CPU version */
    return PARSEC_HOOK_RETURN_NEXT;
}

static int zpotrf_U_trsm_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_U_potrf_ztrsm_BODY_ARGS(task);
    int tempmm = m == descA->nt-1 ? descA->n - m * descA->nb : descA->nb;
    (void)es;

    if ( (tempmm > smallnb) || (descA->mb > smallnb) )
    {
        subtile_desc_t *small_descT;
        subtile_desc_t *small_descC;
        parsec_taskpool_t* parsec_ztrsm;

        small_descT = subtile_desc_create( descA, k, k,
                                           smallnb, smallnb, 0, 0, descA->mb, descA->mb );
        small_descT->mat = T;

        small_descC = subtile_desc_create( descA, k, m,
                                           smallnb, smallnb, 0, 0, descA->mb, tempmm );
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

static int zpotrf_U_herk_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_U_potrf_zherk_BODY_ARGS(task);
    int tempmm = m == descA->nt-1 ? descA->n - m*descA->nb : descA->nb;
    (void)es;

    if ( (tempmm > smallnb) || (descA->mb > smallnb) )
    {
        subtile_desc_t *small_descT;
        subtile_desc_t *small_descA;
        parsec_taskpool_t* parsec_zherk;

        small_descT = subtile_desc_create( descA, m, m,
                                           smallnb, smallnb, 0, 0, tempmm, tempmm );
        small_descT->mat = T;

        small_descA = subtile_desc_create( descA, k, m,
                                           smallnb, smallnb, 0, 0, descA->mb, tempmm );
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

static int zpotrf_U_gemm_recursive(parsec_execution_stream_t *es, parsec_task_exec_t *exec)
{
    parsec_task_t *task = exec->task;
    PARSEC_zpotrf_U_potrf_zgemm_BODY_ARGS(task);
    int tempnn = n == descA->nt-1 ? descA->n - n * descA->nb : descA->nb;
    (void)es;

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

/* For each task class, in the order the runtime tries them: GPUs, then the
 * recursive version, which falls back to the CPU one for small tiles. */
#define ZPOTRF_INCARNATIONS(UPLO, TC, RECURSIVE, KERNEL)                                         \
    ZPOTRF_CUDA_INCARNATION(TC, KERNEL)                                                          \
    ZPOTRF_HIP_INCARNATION(TC, KERNEL)                                                           \
    ZPOTRF_RECURSIVE_INCARNATION(UPLO, TC, RECURSIVE)                                            \
    { TC, PARSEC_DEV_CPU, KERNEL##_cpu, NULL, NULL },
#if defined(DPLASMA_HAVE_CUDA)
#define ZPOTRF_CUDA_INCARNATION(TC, KERNEL) { TC, PARSEC_DEV_CUDA, KERNEL##_cuda, NULL, NULL },
#else
#define ZPOTRF_CUDA_INCARNATION(TC, KERNEL)
#endif
#if defined(DPLASMA_HAVE_HIP)
#define ZPOTRF_HIP_INCARNATION(TC, KERNEL) { TC, PARSEC_DEV_HIP, KERNEL##_hip, NULL, NULL },
#else
#define ZPOTRF_HIP_INCARNATION(TC, KERNEL)
#endif
#if defined(PARSEC_HAVE_DEV_RECURSIVE_SUPPORT)
#define ZPOTRF_RECURSIVE_INCARNATION(UPLO, TC, RECURSIVE) { TC, PARSEC_DEV_RECURSIVE, zpotrf_##UPLO##_##RECURSIVE##_recursive, NULL, NULL },
#else
#define ZPOTRF_RECURSIVE_INCARNATION(UPLO, TC, RECURSIVE)
#endif

static const dplasma_incarnation_t zpotrf_L_incarnations[] = {
    ZPOTRF_INCARNATIONS(L, "potrf_zpotrf", potrf, dplasma_zpotrf)
    ZPOTRF_INCARNATIONS(L, "potrf_ztrsm",  trsm,  dplasma_ztrsm)
    ZPOTRF_INCARNATIONS(L, "potrf_zherk",  herk,  dplasma_zherk)
    ZPOTRF_INCARNATIONS(L, "potrf_zgemm",  gemm,  dplasma_zgemm)
};
static const dplasma_incarnation_t zpotrf_U_incarnations[] = {
    ZPOTRF_INCARNATIONS(U, "potrf_zpotrf", potrf, dplasma_zpotrf)
    ZPOTRF_INCARNATIONS(U, "potrf_ztrsm",  trsm,  dplasma_ztrsm)
    ZPOTRF_INCARNATIONS(U, "potrf_zherk",  herk,  dplasma_zherk)
    ZPOTRF_INCARNATIONS(U, "potrf_zgemm",  gemm,  dplasma_zgemm)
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
    snprintf(workspace_info_name, 64, "DPLASMA::ZPOTRF(%d)::WS", uid++);
    parsec_zpotrf->_g_cuda_workspaces_infokey = parsec_info_register(&parsec_per_device_infos, workspace_info_name,
                                                           zpotrf_destroy_cuda_workspace, NULL,
                                                           zpotrf_create_cuda_workspace, parsec_zpotrf,
                                                           NULL);
#else
    parsec_zpotrf->_g_cuda_workspaces_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif
#if defined(DPLASMA_HAVE_HIP)
    /* It doesn't cost anything to define these infos if we have HIP but
     * don't have GPUs on the current machine, so we do it non-conditionally */
    snprintf(workspace_info_name, 64, "DPLASMA::ZPOTRF(%d)::WS", uid++);
    parsec_zpotrf->_g_hip_workspaces_infokey = parsec_info_register(&parsec_per_device_infos, workspace_info_name,
                                                           zpotrf_destroy_hip_workspace, NULL,
                                                           zpotrf_create_hip_workspace, parsec_zpotrf,
                                                           NULL);
#else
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
