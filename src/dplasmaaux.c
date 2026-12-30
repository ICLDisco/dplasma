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
#include "parsec/data_internal.h"
#include "parsec/mca/device/device.h"
#include "dplasmaaux.h"
#include "lacpy_contiguous.h"
#include "lacpy_columns.h"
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

static pthread_once_t lacpy_regions_once = PTHREAD_ONCE_INIT;
static int lacpy_regions;

static void lacpy_register_regions(void)
{
    (void)parsec_mca_param_reg_int_name("dplasma", "lacpy_regions",
        "Number of contiguous host copy regions for LACPY, capped by PaRSEC workers. "
        "-1 forces tiles, 0 selects automatically, 1 uses a single memmove.",
        false, false, 0, &lacpy_regions);
}

int dplasma_lacpy_default_regions(void)
{
    pthread_once(&lacpy_regions_once, lacpy_register_regions);
    return lacpy_regions;
}

int dplasma_lacpy_region_count(parsec_context_t *context, size_t bytes, size_t crossover,
                               int requested)
{
    /* Keep copies below the crossover serial. Above it allow one worker
     * per sixteenth of it; an explicit request may split smaller copies. */
    size_t regions = requested > 0 ? (size_t)requested :
                     (bytes < crossover ? 1 : bytes / (crossover / 16));
    int workers = parsec_context_query(context, PARSEC_CONTEXT_QUERY_CORES);
    if( workers <= 1 )
        return 1;
    return regions > (size_t)workers ? workers : (int)regions;
}

static int lacpy_run_host_taskpool(parsec_context_t *context, parsec_taskpool_t *copy)
{
    if( NULL == copy )
        return PARSEC_ERR_OUT_OF_RESOURCE;
    copy->devices_index_mask = 1; /* Host only. */
    int rc = parsec_context_add_taskpool(context, copy);
    if( PARSEC_SUCCESS == rc )
        dplasma_wait_until_completion(context);
    parsec_taskpool_free(copy);
    return rc;
}

int dplasma_lacpy_contiguous(parsec_context_t *context, parsec_data_collection_t *dest,
                             const void *input, void *output, size_t bytes, int requested)
{
    size_t regions = dplasma_lacpy_region_count(context, bytes, DPLASMA_LACPY_MEMMOVE_CROSSOVER,
                                                requested);

    /* Independent memmoves are not safe when one can overwrite another's input. */
    uintptr_t source_addr = (uintptr_t)input, dest_addr = (uintptr_t)output;
    uintptr_t distance = source_addr < dest_addr ? dest_addr - source_addr : source_addr - dest_addr;
    if( regions == 1 || bytes / regions < 64 || distance < bytes ) {
        memmove(output, input, bytes);
        return PARSEC_SUCCESS;
    }

    return lacpy_run_host_taskpool(context, (parsec_taskpool_t *)parsec_lacpy_contiguous_new(
        dest, input, output, bytes, (int)regions));
}

int dplasma_lacpy_columns(parsec_context_t *context, parsec_data_collection_t *dest,
                          dplasma_enum_t uplo, int rows, int cols, size_t element,
                          const void *input, size_t input_ld,
                          void *output, size_t output_ld, int regions)
{
    if( regions > cols )
        regions = cols;
    /* About eight column blocks per region keeps triangles balanced. */
    int width = cols / (8 * regions);
    if( width < 1 )
        width = 1;
    return lacpy_run_host_taskpool(context, (parsec_taskpool_t *)parsec_lacpy_columns_new(
        dest, input, output, rows, cols, input_ld * element, output_ld * element,
        element, uplo, width, regions));
}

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

int dplasma_tiles_on_device(const parsec_taskpool_t *tp, dplasma_enum_t uplo,
                            const parsec_tiled_matrix_t *A)
{
    unsigned int device_types = 0;
#if defined(DPLASMA_HAVE_CUDA)
    device_types |= PARSEC_DEV_CUDA;
#endif
#if defined(DPLASMA_HAVE_HIP)
    device_types |= PARSEC_DEV_HIP;
#endif
    if( 0 == device_types || NULL == tp || NULL == A || NULL == A->data_map || 0 == A->lmt )
        return 0;

    for( int i = 0; i < A->nb_local_tiles; ++i ) {
        const parsec_data_t *tile = A->data_map[i];
        if( NULL == tile || NULL == parsec_select_device_for_write_data(tp, tile, device_types) )
            continue;

        /* Submatrices share the parent's data map and column-major keys. */
        int row = (int)(tile->key % A->lmt) - A->i / A->mb;
        int col = (int)(tile->key / A->lmt) - A->j / A->nb;
        if( row < 0 || row >= A->mt || col < 0 || col >= A->nt )
            continue;
        if( (dplasmaUpper == uplo && row > col) || (dplasmaLower == uplo && row < col) )
            continue;
        return 1;
    }
    return 0;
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
