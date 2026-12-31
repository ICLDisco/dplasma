/*
 * Copyright (c) 2011-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 */

#include "dplasma.h"
#include "parsec/vpmap.h"
#include <math.h>
#include <alloca.h>
#include <string.h>
#include <pthread.h>
#include "parsec/utils/mca_param.h"
#include "dplasmaaux.h"
#include "parsec/utils/show_help.h"
#include "parsec/data_dist/matrix/sym_two_dim_rectangle_cyclic.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"

int dplasma_register_gpu_handles(void)
{
    int gpu_count = 0;
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
    for( unsigned int index = 0; index < parsec_nb_devices; index++ ) {
        parsec_device_module_t *device = parsec_mca_device_get(index);
        if( NULL == device ) continue;
#if defined(DPLASMA_HAVE_CUDA)
        if( PARSEC_DEV_CUDA == device->type ) {
            if( PARSEC_INFO_ID_UNDEFINED == dplasma_dtd_cuda_infoid ) {
                dplasma_dtd_cuda_infoid = parsec_info_register(&parsec_per_stream_infos,
                    "DPLASMA::CUDA::HANDLES", dplasma_destroy_cuda_handles, NULL,
                    dplasma_create_cuda_handles, NULL, NULL);
                PARSEC_CHECK_ERROR(dplasma_dtd_cuda_infoid, "register CUDA handles");
            }
            gpu_count++;
        }
#endif
#if defined(DPLASMA_HAVE_HIP)
        if( PARSEC_DEV_HIP == device->type ) {
            if( PARSEC_INFO_ID_UNDEFINED == dplasma_dtd_hip_infoid ) {
                dplasma_dtd_hip_infoid = parsec_info_register(&parsec_per_stream_infos,
                    "DPLASMA::HIP::HANDLES", dplasma_destroy_hip_handles, NULL,
                    dplasma_create_hip_handles, NULL, NULL);
                PARSEC_CHECK_ERROR(dplasma_dtd_hip_infoid, "register HIP handles");
            }
            gpu_count++;
        }
#endif
    }
#endif
    return gpu_count;
}

void dplasma_unregister_gpu_handles(void)
{
#if defined(DPLASMA_HAVE_CUDA)
    if( PARSEC_INFO_ID_UNDEFINED != dplasma_dtd_cuda_infoid ) {
        parsec_info_unregister(&parsec_per_stream_infos, dplasma_dtd_cuda_infoid, NULL);
        dplasma_dtd_cuda_infoid = PARSEC_INFO_ID_UNDEFINED;
    }
#endif
#if defined(DPLASMA_HAVE_HIP)
    if( PARSEC_INFO_ID_UNDEFINED != dplasma_dtd_hip_infoid ) {
        parsec_info_unregister(&parsec_per_stream_infos, dplasma_dtd_hip_infoid, NULL);
        dplasma_dtd_hip_infoid = PARSEC_INFO_ID_UNDEFINED;
    }
#endif
}

#if defined(PARSEC_HAVE_MPI)
/*
 * dplasma falls back to MPI_COMM_WORLD by default.
 * This is sub-optimal, as this does not provide an opportunity
 * to insulate dplasma communications from potential others, but
 * this allows to maintain the behavior that dplasma does not
 * need initialization / finalization.
 *
 * The dplasma API provides two functions to provide and free
 * a dplasma-specific communicator if needed (these should be called
 * before any other dplasma call and after any dplasma call, respectively)
 */

static MPI_Comm dplasma_comm = MPI_COMM_WORLD;
void *dplasma_pcomm = &dplasma_comm;

int dplasma_aux_dup_comm(void *_psrc)
{
    MPI_Comm *src = (MPI_Comm*)_psrc;
    return MPI_Comm_dup(*src, &dplasma_comm);
}

int dplasma_aux_free_comm(void)
{
    return MPI_Comm_free(&dplasma_comm);
}
#else
void *dplasma_pcomm = NULL;
int dplasma_aux_dup_comm(void *comm)
{
    return -1;
}

int dplasma_aux_free_comm(void)
{
    return -1;
}
#endif

static pthread_once_t dplasma_trim_chores_once = PTHREAD_ONCE_INIT;
static char *dplasma_trim_chores_spec = NULL;

static void dplasma_trim_chores_register(void)
{
    (void)parsec_mca_param_reg_string_name("dplasma", "trim_chores",
        "Take incarnations away from task classes, as a list of task_class:device_type[,device_type]* "
        "entries separated by semicolons (e.g. \"ztrsm:gpu\"). A task class of * stands for all of "
        "them and a device type of gpu for every accelerator type. It applies to the taskpools "
        "built by dplasma_ztrsm_New() (that is, to every solve done by dplasma_ztrsm(), including "
        "the ones the other testings run to check their result), in the whole process. "
        "It does not reach the DTD wrappers, nor the task classes of other taskpools such as "
        "the ztrsm of zpotrf. Call parsec_taskpool_trim_chores() on a taskpool to do the same "
        "to that taskpool alone. Empty by default.",
        false, false, "", &dplasma_trim_chores_spec);
}

int dplasma_taskpool_trim_chores_from_mca(parsec_taskpool_t *tp)
{
    int rc;

    pthread_once(&dplasma_trim_chores_once, dplasma_trim_chores_register);
    if( (NULL == dplasma_trim_chores_spec) || ('\0' == dplasma_trim_chores_spec[0]) )
        return 0;

    rc = parsec_taskpool_trim_chores(tp, dplasma_trim_chores_spec);
    if( 0 > rc ) {
        /* Asked for explicitly, so do not go on with the placement the caller
         * was trying to avoid. */
        parsec_fatal("dplasma_trim_chores \"%s\" was rejected for taskpool %s (error %d)",
                     dplasma_trim_chores_spec,
                     (NULL == tp->taskpool_name) ? "(anonymous)" : tp->taskpool_name, rc);
    }
    else if( 0 == rc ) {
        parsec_warning("dplasma_trim_chores \"%s\" removed no incarnation from taskpool %s: "
                       "either the task class is not there or it has no such device body, "
                       "and the tasks keep the placement they would have had without it",
                       dplasma_trim_chores_spec,
                       (NULL == tp->taskpool_name) ? "(anonymous)" : tp->taskpool_name);
    }
    return rc;
}

struct dplasma_step_info_s {
    int *slots;
    int steps;
    int step_rows;
    int *INFO;
    enum { DPLASMA_INFO_MALLOC, DPLASMA_INFO_CUDA, DPLASMA_INFO_HIP } allocator;
    parsec_event_cb_t next_complete;
    void *next_complete_data;
    parsec_event_cb_t next_enqueue;
    void *next_enqueue_data;
};

static int dplasma_step_info_fold(parsec_taskpool_t *tp, void *data)
{
    dplasma_step_info_t *info = (dplasma_step_info_t *)data;
    for( int step = 0; step < info->steps; ++step ) {
        if( 0 < info->slots[step] ) {
            int index = step * info->step_rows + info->slots[step];
            if( 0 == *info->INFO || index < *info->INFO )
                *info->INFO = index;
            break;
        }
    }
    return (NULL != info->next_complete) ? info->next_complete(tp, info->next_complete_data)
                                         : PARSEC_SUCCESS;
}

/* parsec_compose() requires no completion callback when it composes a
 * taskpool, and installs its own before enqueuing it: chain at enqueue. */
static int dplasma_step_info_enqueue(parsec_taskpool_t *tp, void *data)
{
    dplasma_step_info_t *info = (dplasma_step_info_t *)data;
    parsec_taskpool_get_complete_callback(tp, &info->next_complete, &info->next_complete_data);
    parsec_taskpool_set_complete_callback(tp, dplasma_step_info_fold, info);
    return (NULL != info->next_enqueue) ? info->next_enqueue(tp, info->next_enqueue_data)
                                        : PARSEC_SUCCESS;
}

dplasma_step_info_t *dplasma_step_info_new(parsec_taskpool_t *tp, int steps,
                                           int step_rows, int *INFO)
{
    int cuda = 0, hip = 0;
    for( unsigned int i = 0; i < parsec_nb_devices; i++ ) {
        parsec_device_module_t *device = parsec_mca_device_get(i);
        if( NULL == device ) continue;
#if defined(DPLASMA_HAVE_CUDA)
        cuda |= (PARSEC_DEV_CUDA == device->type);
#endif
#if defined(DPLASMA_HAVE_HIP)
        hip  |= (PARSEC_DEV_HIP  == device->type);
#endif
    }
    (void)cuda; (void)hip;

    dplasma_step_info_t *info = calloc(1, sizeof(dplasma_step_info_t));
    size_t bytes = (size_t)(steps > 0 ? steps : 1) * sizeof(int);
#if defined(DPLASMA_HAVE_CUDA)
    if( cuda && cudaSuccess == cudaMallocHost((void**)&info->slots, bytes) )
        info->allocator = DPLASMA_INFO_CUDA;
#endif
#if defined(DPLASMA_HAVE_HIP)
    if( NULL == info->slots && hip &&
        hipSuccess == hipHostMalloc((void**)&info->slots, bytes, hipHostMallocDefault) )
        info->allocator = DPLASMA_INFO_HIP;
#endif
    /* Copies into pageable memory are still correct, only synchronous. */
    if( NULL == info->slots )
        info->slots = malloc(bytes);
    memset(info->slots, 0, bytes);
    info->steps     = steps;
    info->step_rows = step_rows;
    info->INFO      = INFO;
    parsec_taskpool_get_enqueue_callback(tp, &info->next_enqueue, &info->next_enqueue_data);
    parsec_taskpool_set_enqueue_callback(tp, dplasma_step_info_enqueue, info);
    return info;
}

int *dplasma_step_info_slot(dplasma_step_info_t *info, int step)
{
    assert(NULL != info && 0 <= step && step < info->steps);
    return &info->slots[step];
}

void dplasma_step_info_free(dplasma_step_info_t *info)
{
    if( NULL == info )
        return;
    switch( info->allocator ) {
#if defined(DPLASMA_HAVE_CUDA)
    case DPLASMA_INFO_CUDA: cudaFreeHost(info->slots); break;
#endif
#if defined(DPLASMA_HAVE_HIP)
    case DPLASMA_INFO_HIP: (void)hipHostFree(info->slots); break;
#endif
    default: free(info->slots); break;
    }
    free(info);
}

int
dplasma_aux_get_priority_limit( char* function, const parsec_tiled_matrix_t* dc )
{
    char *v;
    char *keyword;

    if( NULL == function || NULL == dc )
        return 0;

    keyword = alloca( strlen(function)+2 );

    switch( dc->mtype ) {
    case PARSEC_MATRIX_FLOAT:
        sprintf(keyword, "S%s", function);
        break;
    case PARSEC_MATRIX_DOUBLE:
        sprintf(keyword, "D%s", function);
        break;
    case PARSEC_MATRIX_COMPLEX_FLOAT:
        sprintf(keyword, "C%s", function);
        break;
    case PARSEC_MATRIX_COMPLEX_DOUBLE:
        sprintf(keyword, "Z%s", function);
        break;
    default:
        return 0;
    }

    if( (v = getenv(keyword)) != NULL ) {
        return atoi(v);
    }
    return 0;
}

int
dplasma_aux_getGEMMLookahead( parsec_tiled_matrix_t *A )
{
    /**
     * Assume that the number of threads per node is constant, and compute the
     * look ahead based on the global information to get the same one on all
     * nodes.
     */
    int nbunits = parsec_vpmap_get_nb_total_threads() * A->super.nodes;
    double alpha =  3. * (double)nbunits / ( A->mt * A->nt );

    if ( A->super.nodes == 1 ) {
        /* No look ahaead */
        return dplasma_imax( A->mt, A->nt );
    }
    else {
        /* Look ahaed of at least 2, and that provides 3 tiles per computational units */
        return dplasma_imax( ceil( alpha ), 2 );
    }
}

#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)

/** Find all GPUs
 * Size of dev_index: at least parsec_nb_devices
 */
void dplasma_find_nb_gpus(int *dev_index, int *nb) {
    *nb = 0;
    for(int i = 0; i < (int)parsec_nb_devices; i++) {
        parsec_device_module_t *device = parsec_mca_device_get(i);
        if( PARSEC_DEV_CUDA & device->type || PARSEC_DEV_HIP & device->type ) {
            dev_index[(*nb)++] = device->device_index;
        }
    }

#if defined(DPLASMA_DEBUG)
    if((*nb) == 0) {
        char hostname[256];
        gethostname(hostname, 256);
        parsec_warning(stderr, "No CUDA device found on rank %d on %s\n",
                parsec->my_rank, hostname);
    }
#endif
}

/** Get the most suitable process/gpu grid */
int dplasma_grid_calculation( int nb_process ) {
    int P;
    for( P = (int)(sqrt(nb_process + 1.0)); P > 0; P-- ) {
        if( 0 == nb_process % P ) break;
    }
    return P;
}

/* Operator 2D */
int dplasma_advise_data_on_device_ops_2D(parsec_execution_stream_t *es,
                        const parsec_tiled_matrix_t *A,
                        void *_A, parsec_matrix_uplo_t uplo,
                        int m, int n, void *op_args) {
	dplasma_advise_data_on_device_t *args = (dplasma_advise_data_on_device_t *)op_args;

    if( args->nb_gpu_devices > 0 ) {
        /* Nested 2D grid on GPU */
        int g = (m / args->grid_rows % args->gpu_rows) * args->gpu_cols + n / args->grid_cols % args->gpu_cols;
        parsec_advise_data_on_device(A->super.data_of((parsec_data_collection_t*)A, m, n), 
                                    args->gpu_device_index[g],   
                                    PARSEC_DEV_DATA_ADVICE_PREFERRED_DEVICE );
    }

    (void)es; (void)uplo;
    return 0;
}

/* Set advise data on device
 *
 * If op_args == NULL, use dplasma_advise_data_on_device_t by default 
 */
int dplasma_advise_data_on_device(parsec_context_t *parsec,
		parsec_matrix_uplo_t uplo,
		parsec_tiled_matrix_t *A,
		parsec_tiled_matrix_unary_op_t operation,
		void *op_args) {

	if(NULL != op_args) {
		parsec_apply(parsec, uplo, A, operation, op_args);
	} else {
		/* Find the number of GPUs */
		dplasma_advise_data_on_device_t *args = (dplasma_advise_data_on_device_t *)malloc(sizeof(dplasma_advise_data_on_device_t));
        args->gpu_device_index = (int *)malloc(parsec_nb_devices * sizeof(int));
		dplasma_find_nb_gpus(args->gpu_device_index, &args->nb_gpu_devices);

        /* Calculate the nested grid for the multiple GPUs on one process
         * gpu_rows >= gpu_cols and as square as possible */
        if(dplasmaUpper == uplo) {
            args->gpu_rows = dplasma_grid_calculation(args->nb_gpu_devices);
            args->gpu_cols = args->nb_gpu_devices/args->gpu_rows;
        } else {
            args->gpu_cols = dplasma_grid_calculation(args->nb_gpu_devices);
            args->gpu_rows = args->nb_gpu_devices/args->gpu_cols;
        }

        if(dplasmaUpper == uplo || dplasmaLower == uplo) {
            args->grid_rows = ((parsec_matrix_sym_block_cyclic_t *)A)->grid.rows;
            args->grid_cols = ((parsec_matrix_sym_block_cyclic_t *)A)->grid.cols;
        } else if(dplasmaUpperLower == uplo) {
            args->grid_rows = ((parsec_matrix_block_cyclic_t *)A)->grid.rows;
            args->grid_cols = ((parsec_matrix_block_cyclic_t *)A)->grid.cols;
        } else {
            dplasma_error("dplasma_advise_data_on_device", "illegal value of uplo");
        }

#if defined(DPLASMA_DEBUG)
        parsec_warning("nb_gpu_devices %d gpu_rows %d gpu_cols %d grid_rows %d grid_cols %d\n",
                args->nb_gpu_devices, args->gpu_rows, args->gpu_cols, args->grid_rows, args->grid_cols);
#endif

        parsec_apply(parsec, uplo, A, operation, (void *)args);

        free(args->gpu_device_index);
        free(args);
    }

    return 0;
}

#endif
