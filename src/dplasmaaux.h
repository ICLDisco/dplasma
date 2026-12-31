/*
 * Copyright (c) 2011-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 */

#ifndef _DPLASMAAUX_H_INCLUDED
#define _DPLASMAAUX_H_INCLUDED

#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"
#include "parsec/utils/debug.h"

/* Called once by drivers that own the PaRSEC context, after parsec_init
 * and before parsec_fini. Registration returns the number of GPUs. */
int dplasma_register_gpu_handles(void);
void dplasma_unregister_gpu_handles(void);

/* Only for DPLASMA-owned storage. Pin after the first parallel fill, not
 * here: the registering thread would otherwise fault in every page. */
static inline size_t dplasma_allocate_workspace(parsec_matrix_block_cyclic_t *matrix)
{
    const size_t bytes = (size_t)matrix->super.nb_local_tiles * matrix->super.bsiz *
                         parsec_datadist_getsizeoftype(matrix->super.mtype);
    matrix->mat = (0 == bytes) ? NULL : parsec_data_allocate(bytes);
    return bytes;
}

static inline int dplasma_register_workspace(parsec_matrix_block_cyclic_t *matrix, size_t bytes)
{
    return 0 != bytes && PARSEC_SUCCESS == parsec_data_collection_register_memory(
        &matrix->super.super, bytes, PARSEC_DEVICES_ALL);
}

static inline void dplasma_unregister_workspace(parsec_tiled_matrix_t *matrix, int registered)
{
    if( registered ) {
        int rc = parsec_data_collection_unregister_memory(&matrix->super, PARSEC_DEVICES_ALL);
        PARSEC_CHECK_ERROR(rc, "unregister matrix workspace");
    }
}

/**
 * Returns the priority limit of a specific function for a specific precision.
 *
 * @details
 *   This auxiliary helper function uses the process environment to
 *   find what priority limit the user wants to set for a given
 *   kernel.
 *
 *   The priority limit defines how priorities should pursue the
 *   critical path (see e.g. zpotrf_wrapper.c). By convention,
 *   the environment variable name is a capital S,D,C, or Z to
 *   specify the precision concatenated with the kernel name
 *   in capital (e.g. SPOTRF to set the priority limit of potrf
 *   in simple precision).
 *
 *    @param[IN] function: the base function name used to compose
 *                         the environment variable name
 *    @param[IN] dc:       a data collection used to find the precision
 *    @return the priority limit that the user wants to define for
 *            this function and precision.
 */
int dplasma_aux_get_priority_limit( char* function, const parsec_tiled_matrix_t* dc );

/**
 * Returns the lookahead to use for GEMM
 *
 * @details
 *   This auxiliary helper function apply internal heuristics
 *   to determine the look ahead used in some SUMMA GEMM algorithms
 *   used in dplasma.
 *
 *  @param[IN] the data collection pointing to the A matrix of the
 *             GEMM operation.
 *  @return depending on the number of nodes and the matrix size,
 *          the value to use for the look ahead in SUMMA.
 */
int dplasma_aux_getGEMMLookahead( parsec_tiled_matrix_t *A );

/**
 *  Create a dplasma-specific communicator
 *
 *  @details
 *    This function allocates a dplasma-specific communicator when
 *    compiling and running in distributed using MPI. It requires
 *    PaRSEC to be compiled with MPI.
 *
 *    Allocating a dplasma-specific communicator ensures that no
 *    dplasma communication in Wrappers will interfere with an
 *    application communication. It is recommended to use in
 *    MPI setups.
 *
 *    To ensure portability, the communicator is passed as a pointer,
 *    but it should point to an actual communicator that will be dupplicated.
 *
 *    If this function is not called, dplasma will use MPI_COMM_WORLD
 *    by default, creating risks of deadlocks and errors if some
 *    dplasma communication overlaps with other application communications
 *    on the same communicator.
 *
 *    dplasma_aux_free_comm must be called before MPI_Finalize() if
 *    dplasma_aux_dup_comm is called.
 *
 *    It is incorrect to call this function twice without calling
 *    dplasma_aux_free_comm between each call.
 *
 *    @param[IN] _psrc: a pointer to a valid MPI communicator
 *    @return the error code of MPI_Comm_dup
 */
int dplasma_aux_dup_comm(void *_psrc);

/**
 *  Free the dplasma-specific communicator
 *
 *  @details
 *     This function frees the communicator allocated via dplasma_aux_dup_comm.
 *
 *     @return the error code of MPI_Comm_free
 */
int dplasma_aux_free_comm(void);

/**
 * Globally visible pointer to the dplasma-specific communicator
 */
extern void *dplasma_pcomm;

/**
 * Apply the process-wide "dplasma_trim_chores" MCA parameter to a taskpool that
 * has not been given to a context yet.
 *
 * @details
 *   The parameter holds a specification for parsec_taskpool_trim_chores(), and
 *   is how a run can ask for part of a taskpool to leave the device: the solve
 *   of a TRSM done on the CPU while its trailing updates stay on the GPU makes
 *   every panel travel to the device and back, and is the only thing in the
 *   test suite that does. A taskpool built by dplasma_ztrsm_New() applies it
 *   to itself; other kernels can do the same by calling this on what they build.
 *
 * @note
 *   What jdf2c generates for the pushout of a flow is fixed when the JDF is
 *   compiled, and assumes every task class may run on a device. A task class
 *   that has lost its device incarnations only reads a result the GPU produced
 *   if the runtime amends that pushout, which parsec_taskpool_trim_chores()
 *   does in the PaRSEC this was written against (ICLDisco/parsec#808). A
 *   PaRSEC that trims without doing so leaves the CPU reading a stale host copy.
 *
 * @return the number of incarnations removed, which is 0 when the parameter is
 *         empty. A specification that is rejected terminates the run, and one
 *         that removes nothing is reported, so a test written to cover a
 *         placement cannot pass without having got it.
 */
int dplasma_taskpool_trim_chores_from_mca(parsec_taskpool_t *tp);

/**
 * An incarnation that a wrapper gives to a task class of a JDF without BODY.
 * The body has the same signature for every device type, and starts with the
 * PARSEC_<jdf>_<task class>_BODY_ARGS() of its task class. A GPU body gets
 * its device and stream from exec->gpu, and its data moves with stage_in and
 * stage_out, or with the default transfers when NULL.
 */
typedef struct dplasma_incarnation_s {
    const char                  *tc_name;
    int32_t                      type;
    parsec_task_fn_t            *body;
    parsec_stage_in_function_t  *stage_in;
    parsec_stage_out_function_t *stage_out;
} dplasma_incarnation_t;

/**
 * Give the incarnations of a table to a taskpool that has not been given to a
 * context yet. The incarnations of a task class are tried in the order of the
 * table, so the GPU ones go first and the CPU one last.
 *
 * @return PARSEC_SUCCESS, or the error of the first incarnation the runtime
 *         refused.
 */
int dplasma_add_incarnations(parsec_taskpool_t *tp,
                             const dplasma_incarnation_t *incarnations,
                             int nb_incarnations);

#define DPLASMA_NB_INCARNATIONS(TABLE) ((int)(sizeof(TABLE) / sizeof((TABLE)[0])))

/**
 * The entries of an incarnation table for the task class TC that implements a
 * task interface: the kernels KERNEL_cuda, KERNEL_hip and KERNEL_cpu of
 * dplasma_zkernels.c, for the devices DPLASMA is built with.
 */
#define DPLASMA_INCARNATIONS(TC, KERNEL) \
    DPLASMA_CUDA_INCARNATION(TC, KERNEL) \
    DPLASMA_HIP_INCARNATION(TC, KERNEL)  \
    DPLASMA_CPU_INCARNATION(TC, KERNEL)
#define DPLASMA_CPU_INCARNATION(TC, KERNEL) { TC, PARSEC_DEV_CPU, KERNEL##_cpu, NULL, NULL },
#if defined(DPLASMA_HAVE_CUDA)
#define DPLASMA_CUDA_INCARNATION(TC, KERNEL) { TC, PARSEC_DEV_CUDA, KERNEL##_cuda, NULL, NULL },
#else
#define DPLASMA_CUDA_INCARNATION(TC, KERNEL)
#endif
#if defined(DPLASMA_HAVE_HIP)
#define DPLASMA_HIP_INCARNATION(TC, KERNEL) { TC, PARSEC_DEV_HIP, KERNEL##_hip, NULL, NULL },
#else
#define DPLASMA_HIP_INCARNATION(TC, KERNEL)
#endif

/**
 * The same, for a task class whose GPU incarnations move the tiles of a LAPACK
 * matrix with the stage functions that DPLASMA_LAPACK_STAGE_FUNCTIONS(PREFIX, ...)
 * defines.
 */
#define DPLASMA_LAPACK_INCARNATIONS(TC, KERNEL, PREFIX) \
    DPLASMA_CUDA_LAPACK_INCARNATION(TC, KERNEL, PREFIX) \
    DPLASMA_HIP_LAPACK_INCARNATION(TC, KERNEL, PREFIX)  \
    DPLASMA_CPU_INCARNATION(TC, KERNEL)
#if defined(DPLASMA_HAVE_CUDA)
#define DPLASMA_CUDA_LAPACK_INCARNATION(TC, KERNEL, PREFIX) \
    { TC, PARSEC_DEV_CUDA, KERNEL##_cuda, PREFIX##_cuda_lapack_stage_in, PREFIX##_cuda_lapack_stage_out },
#else
#define DPLASMA_CUDA_LAPACK_INCARNATION(TC, KERNEL, PREFIX)
#endif
#if defined(DPLASMA_HAVE_HIP)
#define DPLASMA_HIP_LAPACK_INCARNATION(TC, KERNEL, PREFIX) \
    { TC, PARSEC_DEV_HIP, KERNEL##_hip, PREFIX##_hip_lapack_stage_in, PREFIX##_hip_lapack_stage_out },
#else
#define DPLASMA_HIP_LAPACK_INCARNATION(TC, KERNEL, PREFIX)
#endif

#define dplasma_wait_until_completion( object ) \
    do {                                        \
        parsec_context_start( object );         \
        parsec_context_wait( object );          \
    } while (0)


#if defined(DPLASMA_DEBUG)
#include <stdio.h>
#define dplasma_error(__func, __msg) do { fprintf(stderr, "%s: %s\n", (__func), (__msg)); *((volatile int*)0) = 42; } while(0)
#else
#define dplasma_error(__func, __msg) do { fprintf(stderr, "%s: %s\n", (__func), (__msg)); } while(0)
#endif /* defined(DPLASMA_DEBUG) */

#if defined(DPLASMA_HAVE_CUDA)
#include "dplasmaaux_cuda.h"
#endif
#if defined(DPLASMA_HAVE_HIP)
#include "dplasmaaux_hip.h"
#endif

#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
/* Advise data on device arguments */
typedef struct dplasma_advise_data_on_device_s {
    int nb_gpu_devices;
    int *gpu_device_index;
    int gpu_rows;
    int gpu_cols;
    int grid_rows;
    int grid_cols;
} dplasma_advise_data_on_device_t;

/* Find all GPUs
 * Size of dev_index: at least parsec_nb_devices
 * */
void dplasma_find_nb_gpus(int *dev_index, int *nb);

/* Get the most suitable process/gpu grid */
int dplasma_grid_calculation( int nb_process );

/* Operator 2D */
int dplasma_advise_data_on_device_ops_2D(parsec_execution_stream_t *es,
                        const parsec_tiled_matrix_t *descA,
                        void *_A, parsec_matrix_uplo_t uplo,
                        int m, int n, void *args);

/* Set advise data on device
 *
 * If op_args == NULL, use dplasma_advise_data_on_device_t by default 
 */
int dplasma_advise_data_on_device( parsec_context_t *parsec,
        parsec_matrix_uplo_t uplo,
        parsec_tiled_matrix_t *A,
        parsec_tiled_matrix_unary_op_t operation,
        void *op_args );

/* Device scratch that one taskpool owns on one GPU: one buffer per execution
 * stream, so that tasks running on different streams never share it. The
 * buffers that parsec_device_pop_workspace() hands out keep the size of the
 * first request made on a stream until the device memory is released, so a
 * later taskpool that needs more would overrun them; these are sized by the
 * taskpool that uses them and freed with it. The taskpool registers a
 * per-device info whose constructor returns this record (size and nb_streams
 * set, every buffer NULL) and whose destructor is
 * dplasma_gpu_stream_workspaces_destroy(). */
typedef struct dplasma_gpu_stream_workspaces_s {
    parsec_device_gpu_module_t *gpu_device;  /* owner of the buffers */
    size_t                      size;        /* bytes in the buffer of each stream */
    int                         nb_streams;  /* entries in buffers */
    void                       *buffers[];   /* per execution stream, NULL until first used */
} dplasma_gpu_stream_workspaces_t;

/* The buffer of gpu_stream, allocated outside the zone PaRSEC manages for
 * tiles the first time the stream asks for it. Only the thread that manages
 * a device runs the bodies of its tasks, so this needs no lock. Returns NULL
 * when the buffer cannot be allocated now. */
static inline void *
dplasma_gpu_stream_workspace( parsec_device_gpu_module_t *gpu_device,
                              parsec_gpu_exec_stream_t *gpu_stream,
                              int infokey )
{
    dplasma_gpu_stream_workspaces_t *ws = parsec_info_get(&gpu_device->super.infos, infokey);
    if( NULL == ws ) return NULL;
    for( int i = 0; i < ws->nb_streams; i++ ) {
        if( gpu_device->exec_stream[i] != gpu_stream ) continue;
        if( (NULL == ws->buffers[i]) &&
            (PARSEC_SUCCESS != gpu_device->memory_allocate(gpu_device, ws->size, &ws->buffers[i])) ) {
            ws->buffers[i] = NULL;
        }
        return ws->buffers[i];
    }
    return NULL;
}

static inline void
dplasma_gpu_stream_workspaces_destroy( void *elt, void *cb_data )
{
    dplasma_gpu_stream_workspaces_t *ws = (dplasma_gpu_stream_workspaces_t *)elt;
    for( int i = 0; i < ws->nb_streams; i++ ) {
        if( NULL != ws->buffers[i] )
            ws->gpu_device->memory_free(ws->gpu_device, ws->buffers[i]);
    }
    free(ws);
    (void)cb_data;
}
#endif

#endif /* _DPLASMAAUX_H_INCLUDED */
