/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> c d s
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "dplasma_laswp.h"
#include "parsec/data_internal.h"
#include "parsec/mca/device/device.h"

#include "zlaswp.h"

/* Number of shapes registered below; must match the *_SHAPE defines of
 * zlaswp.jdf */
#define MAX_SHAPES 2

/* Whether a local tile of matrix is owned by a GPU or prefers one. A row
 * interchange costs far less than moving a tile, so the device path is only
 * worth taking for data that is already there. */
static int
laswp_gpu_bound( const parsec_taskpool_t *taskpool, const parsec_tiled_matrix_t *matrix )
{
    unsigned int gpu_types = 0;
#if defined(DPLASMA_HAVE_CUDA_KERNELS)
    gpu_types |= PARSEC_DEV_CUDA;
#endif
#if defined(DPLASMA_HAVE_HIP)
    gpu_types |= PARSEC_DEV_HIP;
#endif
    if( 0 == gpu_types || NULL == matrix->data_map || 0 == matrix->lmt )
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
        return 1;
    }
    return 0;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlaswp_New - Generates the taskpool that performs a series of row
 *  interchanges on the matrix A.  One row interchange is initiated for each
 *  rows in IPIV descriptor.
 *
 *  The rows that the tiles below the diagonal send back to the tile of each
 *  block of pivots travel along a chain, or through a binary tree if the
 *  dplasma_laswp_gather MCA parameter is "tree".
 *
 *  WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the matrix with row interchanges applied.
 *
 * @param[in] IPIV
 *          Descriptor of pivot array IPIV that contains the row interchanges,
 *          a single row of tiles of A->mb pivots. The pivots of tile k are
 *          1-based and relative to the first row of the tile row k of A.
 *
 * @param[in] inc
 *          Order in which row interchanges are applied.
 *          If 1, starts from the beginning.
 *          If -1, starts from the end.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zlaswp_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zlaswp
 * @sa dplasma_zlaswp_Destruct
 * @sa dplasma_claswp_New
 * @sa dplasma_dlaswp_New
 * @sa dplasma_slaswp_New
 *
 ******************************************************************************/
parsec_taskpool_t *
dplasma_zlaswp_New(parsec_tiled_matrix_t *A,
                   const parsec_tiled_matrix_t *IPIV,
                   int inc)
{
    parsec_zlaswp_taskpool_t *parsec_laswp;

    if( (IPIV->mt != 1) || (IPIV->nb != A->mb) || (IPIV->n > A->m) ) {
        dplasma_error("dplasma_zlaswp_New", "IPIV must be a single row of tiles of A->mb pivots");
        return NULL;
    }
    if( (inc != 1) && (inc != -1) ) {
        dplasma_error("dplasma_zlaswp_New", "illegal value of inc");
        return NULL;
    }

    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection((parsec_tiled_matrix_t*)A);
    dplasma_data_collection_t * ddc_IP = dplasma_wrap_data_collection((parsec_tiled_matrix_t*)IPIV);

    parsec_laswp = parsec_zlaswp_new( ddc_A,
                                      ddc_IP,
                                      inc,
                                      DPLASMA_LASWP_GATHER_TREE == dplasma_laswp_gather_from_mca() );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_IP,
                                parsec_datatype_int_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    assert(shape == MAX_SHAPES);

    dplasma_add2arena_rectangle( &parsec_laswp->arenas_datatypes[PARSEC_zlaswp_PERM_ADT_IDX],
                                 DPLASMA_LASWP_MAP_SIZE(A->mb) * sizeof(int), PARSEC_ARENA_ALIGNMENT_SSE,
                                 parsec_datatype_int_t, DPLASMA_LASWP_MAP_SIZE(A->mb), 1, -1 );

    /* Moving A to a device costs more than the swaps unless A is
     * already on one. */
    if( !laswp_gpu_bound( (parsec_taskpool_t*)parsec_laswp, A ) )
        (void)parsec_taskpool_trim_chores( (parsec_taskpool_t*)parsec_laswp, "*:gpu" );

#if defined(DPLASMA_HAVE_CUDA) && !defined(DPLASMA_HAVE_CUDA_KERNELS)
    /* The device bodies are DPLASMA's own CUDA kernels. */
    (void)parsec_taskpool_trim_chores( (parsec_taskpool_t*)parsec_laswp, "*:cuda" );
#endif

    return (parsec_taskpool_t*)parsec_laswp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlaswp_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zlaswp_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlaswp_New
 * @sa dplasma_zlaswp
 *
 ******************************************************************************/
void
dplasma_zlaswp_Destruct( parsec_taskpool_t *tp )
{
    parsec_zlaswp_taskpool_t *parsec_zlaswp = (parsec_zlaswp_taskpool_t *)tp;

    dplasma_data_collection_t * ddc_A = parsec_zlaswp->_g_ddescA;
    dplasma_data_collection_t * ddc_IP = parsec_zlaswp->_g_ddescIP;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_IP, MAX_SHAPES);
    dplasma_matrix_del2arena( &parsec_zlaswp->arenas_datatypes[PARSEC_zlaswp_PERM_ADT_IDX] );

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_IP);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlaswp - Performs a series of row interchanges on the matrix A.  One
 *  row interchange is initiated for each rows in IPIV descriptor.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the matrix with row interchanges applied.
 *
 * @param[in] IPIV
 *          Descriptor of pivot array IPIV that contains the row interchanges.
 *
 * @param[in] inc
 *          Order in which row interchanges are applied.
 *          If 1, starts from the beginning.
 *          If -1, starts from the end.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlaswp_New
 * @sa dplasma_zlaswp_Destruct
 * @sa dplasma_claswp
 * @sa dplasma_dlaswp
 * @sa dplasma_slaswp
 *
 ******************************************************************************/
int
dplasma_zlaswp( parsec_context_t *parsec,
                parsec_tiled_matrix_t *A,
                const parsec_tiled_matrix_t *IPIV,
                int inc)
{
    parsec_taskpool_t *parsec_zlaswp = NULL;

    parsec_zlaswp = dplasma_zlaswp_New(A, IPIV, inc);
    if( NULL == parsec_zlaswp ) {
        return -1;
    }

    parsec_context_add_taskpool( parsec, (parsec_taskpool_t*)parsec_zlaswp);
    dplasma_wait_until_completion(parsec);

    dplasma_zlaswp_Destruct( parsec_zlaswp );

    return 0;
}
