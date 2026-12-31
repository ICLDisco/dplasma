/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> c d s
 *
 */

#include <lapacke.h>
#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasmaaux.h"
#include "parsec/data_internal.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"

/* A local LAPACK view has a single base and column stride. Do not bypass
 * PaRSEC if a device owns the data or the caller requested a GPU. */
static int
lacpy_host_array( const parsec_tiled_matrix_t *matrix )
{
    if( matrix->storage != PARSEC_MATRIX_LAPACK || matrix->super.nodes != 1 ||
        !(matrix->dtype & parsec_matrix_block_cyclic_type) )
        return 0;

    const parsec_matrix_block_cyclic_t *desc = (const parsec_matrix_block_cyclic_t *)matrix;
    if( NULL == desc->mat || NULL == matrix->data_map ||
        desc->grid.krows != 1 || desc->grid.kcols != 1 )
        return 0;

    for( int i = 0; i < matrix->nb_local_tiles; ++i ) {
        const parsec_data_t *tile = matrix->data_map[i];
        if( NULL != tile && (tile->owner_device != 0 || tile->preferred_device > 0) )
            return 0;
    }
    return 1;
}

/* Copy between arrays that share no element, in parallel when regions > 1. */
static int
lacpy_strided( parsec_context_t *context, parsec_data_collection_t *dest,
               dplasma_enum_t uplo, int rows, int cols,
               const dplasma_complex64_t *input, int input_ld,
               dplasma_complex64_t *output, int output_ld, int regions )
{
    if( regions > 1 )
        return dplasma_lacpy_columns(context, dest, uplo, rows, cols, sizeof(*output),
                                     input, input_ld, output, output_ld, regions);
    return LAPACKE_zlacpy_work(LAPACK_COL_MAJOR, dplasma_lapack_const(uplo),
                               rows, cols, input, input_ld, output, output_ld);
}

static int
lacpy_host_copy( parsec_context_t *context, dplasma_enum_t uplo,
                 const parsec_tiled_matrix_t *source, parsec_tiled_matrix_t *dest,
                 int regions )
{
    const dplasma_complex64_t *input = ((const parsec_matrix_block_cyclic_t *)source)->mat;
    dplasma_complex64_t *output = ((parsec_matrix_block_cyclic_t *)dest)->mat;
    input += source->i + (size_t)source->j * source->llm;
    output += dest->i + (size_t)dest->j * dest->llm;

    const size_t rows = source->m, cols = source->n;
    const size_t elements = rows * cols;
    const size_t input_span = (cols - 1) * source->llm + rows;
    const size_t output_span = (cols - 1) * dest->llm + rows;
    int overlap = (uintptr_t)input < (uintptr_t)(output + output_span) &&
                  (uintptr_t)output < (uintptr_t)(input + input_span);
    if( overlap && source->llm == dest->llm ) {
        /* Views of one array whose row ranges never meet share no element. */
        intptr_t distance = (intptr_t)((uintptr_t)output - (uintptr_t)input);
        if( 0 == distance % (intptr_t)sizeof(*output) ) {
            intptr_t ld = source->llm;
            size_t shift = (size_t)(((distance / (intptr_t)sizeof(*output)) % ld + ld) % ld);
            overlap = !(shift >= rows && shift + rows <= (size_t)ld);
        }
    }
    if( regions == -1 && !overlap )
        return PARSEC_ERR_NOT_SUPPORTED;

    int status;
    if( uplo == dplasmaUpperLower && source->llm == source->m && dest->llm == source->m ) {
        status = dplasma_lacpy_contiguous(context, &dest->super, input, output,
                                          elements * sizeof(*output), regions);
    } else {
        size_t copied = elements;
        if( uplo == dplasmaUpper )
            copied = cols <= rows ? cols * (cols + 1) / 2 : rows * (rows + 1) / 2 + (cols - rows) * rows;
        else if( uplo == dplasmaLower )
            copied = rows <= cols ? rows * (rows + 1) / 2 : elements - cols * (cols - 1) / 2;
        regions = dplasma_lacpy_region_count(context, copied * sizeof(*output),
                                             DPLASMA_LACPY_STRIDED_CROSSOVER, regions);

        if( !overlap ) {
            status = lacpy_strided(context, &dest->super, uplo, source->m, source->n,
                                   input, source->llm, output, dest->llm, regions);
        } else {
            /* LAPACK does not support aliasing, including across columns. */
            dplasma_complex64_t *snapshot = malloc(elements * sizeof(*snapshot));
            if( NULL == snapshot )
                return PARSEC_ERR_OUT_OF_RESOURCE;
            status = lacpy_strided(context, &dest->super, uplo, source->m, source->n,
                                   input, source->llm, snapshot, source->m, regions);
            if( 0 == status )
                status = lacpy_strided(context, &dest->super, uplo, source->m, source->n,
                                       snapshot, source->m, output, dest->llm, regions);
            free(snapshot);
        }
    }
    if( 0 != status )
        return status;

    /* Publish the host write without creating handles for untouched data. */
    for( int col = dest->j / dest->nb; col <= (dest->j + source->n - 1) / dest->nb; ++col ) {
        for( int row = dest->i / dest->mb; row <= (dest->i + source->m - 1) / dest->mb; ++row ) {
            int first_row = row * dest->mb - dest->i;
            int first_col = col * dest->nb - dest->j;
            if( (uplo == dplasmaUpper && (first_row >= source->n || first_row >= first_col + dest->nb)) ||
                (uplo == dplasmaLower && (first_col >= source->m || first_col >= first_row + dest->mb)) )
                continue;
            parsec_data_t *tile = dest->data_map[(size_t)col * dest->lmt + row];
            if( NULL != tile ) {
                int rc = parsec_data_mark_modified(tile, 0);
                if( PARSEC_SUCCESS != rc )
                    return rc;
            }
        }
    }
    return 0;
}

static int
dplasma_zlacpy_operator( parsec_execution_stream_t *es,
                         const parsec_tiled_matrix_t *descA,
                         const parsec_tiled_matrix_t *descB,
                         const void *_A, void *_B,
                         dplasma_enum_t uplo, int m, int n,
                         void *args )
{
    int tempmm, tempnn, ldam, ldbm;
    const dplasma_complex64_t *A = (const dplasma_complex64_t*)_A;
    dplasma_complex64_t       *B = (dplasma_complex64_t*)_B;
    (void)es;
    (void)args;

    tempmm = ((m)==((descA->mt)-1)) ? ((descA->m)-(m*(descA->mb))) : (descA->mb);
    tempnn = ((n)==((descA->nt)-1)) ? ((descA->n)-(n*(descA->nb))) : (descA->nb);
    ldam = BLKLDD( descA, m );
    ldbm = BLKLDD( descB, m );

    LAPACKE_zlacpy_work(
        LAPACK_COL_MAJOR, dplasma_lapack_const( uplo ), tempmm, tempnn, A, ldam, B, ldbm);

    return 0;
}

#if defined(DPLASMA_HAVE_CUDA_KERNELS) || defined(DPLASMA_HAVE_HIP)
/* Registration only permits transfers. Look for GPU preference or ownership
 * on either operand before map2 commits to moving the tiles. Inspect only
 * existing local handles: querying data_of would create missing ones. */
static int
lacpy_gpu_bound( const parsec_taskpool_t *taskpool, dplasma_enum_t uplo,
                 const parsec_tiled_matrix_t *matrix )
{
    unsigned int gpu_types = 0;
#if defined(DPLASMA_HAVE_CUDA_KERNELS)
    gpu_types |= PARSEC_DEV_CUDA;
#endif
#if defined(DPLASMA_HAVE_HIP)
    gpu_types |= PARSEC_DEV_HIP;
#endif
    if( NULL == matrix->data_map || 0 == matrix->lmt )
        return 0;

    for( int i = 0; i < matrix->nb_local_tiles; ++i ) {
        const parsec_data_t *tile = matrix->data_map[i];
        if( NULL == tile || NULL == parsec_select_device_for_write_data(taskpool, tile, gpu_types) )
            continue;

        /* Submatrices share the parent's data map and column-major keys. */
        int row = (int)(tile->key % matrix->lmt) - matrix->i / matrix->mb;
        int col = (int)(tile->key / matrix->lmt) - matrix->j / matrix->nb;
        if( row < 0 || row >= matrix->mt || col < 0 || col >= matrix->nt )
            continue;
        if( (uplo == dplasmaUpper && row > col) || (uplo == dplasmaLower && row < col) )
            continue;
        return 1;
    }
    return 0;
}

static int
dplasma_zlacpy_gpu_operator( parsec_device_gpu_module_t *gpu_device,
                             parsec_gpu_exec_stream_t *gpu_stream,
                             const parsec_tiled_matrix_t *descA,
                             const parsec_tiled_matrix_t *descB,
                             const void *A, void *B,
                             int uplo, int m, int n,
                             void *args )
{
    int tempmm = ((m)==((descA->mt)-1)) ? ((descA->m)-(m*(descA->mb))) : (descA->mb);
    int tempnn = ((n)==((descA->nt)-1)) ? ((descA->n)-(n*(descA->nb))) : (descA->nb);
    (void)args;

#if defined(DPLASMA_HAVE_CUDA_KERNELS)
    if( PARSEC_DEV_CUDA == gpu_device->super.type ) {
        return dplasma_cuda_lacpy( uplo, tempmm, tempnn, sizeof(dplasma_complex64_t),
                                   A, BLKLDD( descA, m ), B, BLKLDD( descB, m ),
                                   ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    }
#endif
#if defined(DPLASMA_HAVE_HIP)
    if( PARSEC_DEV_HIP == gpu_device->super.type ) {
        return dplasma_hip_lacpy( uplo, tempmm, tempnn, sizeof(dplasma_complex64_t),
                                  A, BLKLDD( descA, m ), B, BLKLDD( descB, m ),
                                  ((parsec_hip_exec_stream_t*)gpu_stream)->hip_stream );
    }
#endif
    return -1;
}
#endif  /* defined(DPLASMA_HAVE_CUDA_KERNELS) || defined(DPLASMA_HAVE_HIP) */

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zlacpy_New - Generates an taskpool that performs a copy of the matrix A
 * into the matrix B.
 *
 * The copy stays on the CPU unless a local tile in the requested part of A
 * or B has a GPU owner or a preferred GPU when the taskpool is created.
 * Registering host memory alone does not enable GPU copies.
 *
 * See dplasma_map2_copy_New() for further information.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies which part of matrix A is copied:
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is refrenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *
 * @param[in] A
 *          Descriptor of the distributed original matrix A. Any tiled matrix
 *          descriptor can be used. However, if the data is stored in column
 *          major, the tile distribution must match the one of the matrix B.
 *
 * @param[in,out] B
 *          Descriptor of the distributed destination matrix B. Any tiled matrix
 *          descriptor can be used, with no specific storage.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zlacpy_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zlacpy
 * @sa dplasma_zlacpy_Destruct
 * @sa dplasma_clacpy_New
 * @sa dplasma_dlacpy_New
 * @sa dplasma_slacpy_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zlacpy_New( dplasma_enum_t uplo,
                    const parsec_tiled_matrix_t *A,
                    parsec_tiled_matrix_t *B)
{
    parsec_taskpool_t* tp;

    tp = dplasma_map2_copy_New(uplo, A, B, dplasma_zlacpy_operator, NULL);
#if defined(DPLASMA_HAVE_CUDA_KERNELS) || defined(DPLASMA_HAVE_HIP)
    if( NULL != tp && (lacpy_gpu_bound(tp, uplo, A) || lacpy_gpu_bound(tp, uplo, B)) ) {
        dplasma_map2_set_gpu_operator(tp, dplasma_zlacpy_gpu_operator);
    }
#endif

    return tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlacpy_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zlacpy_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlacpy_New
 * @sa dplasma_zlacpy
 *
 ******************************************************************************/
void
dplasma_zlacpy_Destruct( parsec_taskpool_t *tp )
{
    dplasma_map2_Destruct(tp);
}


/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zlacpy - Generates an taskpool that performs a copy of the matrix A
 * into the matrix B.
 *
 * See dplasma_map2() for further information.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies which part of matrix A is copied:
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is refrenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *
 * @param[in] A
 *          Descriptor of the distributed original matrix A. Any tiled matrix
 *          descriptor can be used. However, if the data is stored in column
 *          major, the tile distribution must match the one of the matrix B.
 *
 * @param[in,out] B
 *          Descriptor of the distributed destination matrix B. Any tiled matrix
 *          descriptor can be used, with no specific storage.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlacpy_New
 * @sa dplasma_zlacpy_Destruct
 * @sa dplasma_clacpy
 * @sa dplasma_dlacpy
 * @sa dplasma_slacpy
 *
 ******************************************************************************/
int
dplasma_zlacpy( parsec_context_t *parsec,
                dplasma_enum_t uplo,
                const parsec_tiled_matrix_t *A,
                parsec_tiled_matrix_t *B)
{
    return dplasma_zlacpy_ex(parsec, uplo, A, B, NULL);
}

/** As dplasma_zlacpy, with optional, per-call LAPACK copy selection.
 * NULL or an unset DPLASMA_LACPY_REGIONS flag inherits the MCA setting.
 * A tiled operand makes this option irrelevant. */
int
dplasma_zlacpy_ex( parsec_context_t *parsec, dplasma_enum_t uplo,
                   const parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B,
                   const dplasma_args_t *args )
{
    parsec_taskpool_t *parsec_zlacpy = NULL;

    if ((uplo != dplasmaUpperLower) &&
        (uplo != dplasmaUpper)      &&
        (uplo != dplasmaLower))
    {
        dplasma_error("dplasma_zlacpy", "illegal value of uplo");
        return -2;
    }

    if ( (A->m > B->m) || (A->n > B->n) ) {
        dplasma_error("dplasma_zlacpy", "illegal matrix A (B is smaller than A)");
        return -3;
    }

    if( 0 == A->m || 0 == A->n )
        return 0;
    /* Only the synchronous API can bypass task creation, and only when
     * there is no pending work in the context to synchronize with. Every
     * rank must create the same taskpools, or their ids diverge. */
    if( 1 == parsec_context_query(parsec, PARSEC_CONTEXT_QUERY_NODES) &&
        parsec_context_test(parsec) && lacpy_host_array(A) && lacpy_host_array(B) ) {
        int regions = (args && (args->flags & DPLASMA_LACPY_REGIONS))
                    ? args->lacpy.regions : dplasma_lacpy_default_regions();
        if( regions < -1 )
            return -5;
        int status = lacpy_host_copy(parsec, uplo, A, B, regions);
        if( status != PARSEC_ERR_NOT_SUPPORTED )
            return status;
    }

    parsec_zlacpy = dplasma_zlacpy_New(uplo, A, B);
    if( NULL == parsec_zlacpy )
        return PARSEC_ERR_BAD_PARAM;
    int status = parsec_context_add_taskpool(parsec, parsec_zlacpy);
    if( PARSEC_SUCCESS == status )
        dplasma_wait_until_completion(parsec);
    dplasma_zlacpy_Destruct(parsec_zlacpy);
    return status;
}
