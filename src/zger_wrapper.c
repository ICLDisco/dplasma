/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "parsec/data_internal.h"
#include "parsec/mca/device/device.h"

#include "zger.h"

/* Number of shapes registered below; must match the *_SHAPE defines of
 * zger.jdf */
#define MAX_SHAPES 1

/* GER does O(1) work per entry of A, so moving A to a GPU costs more than the
 * update itself. Go to the GPUs only when a local tile of A is already owned
 * by one, or prefers one. Inspect only the existing local handles: querying
 * data_of would create the missing ones. */
static int
ger_gpu_bound( const parsec_tiled_matrix_t *A )
{
    if( NULL == A->data_map || 0 == A->lmt )
        return 0;

    for( int i = 0; i < A->nb_local_tiles; ++i ) {
        const parsec_data_t *tile = A->data_map[i];
        if( NULL == tile )
            continue;
        parsec_device_module_t *preferred = parsec_mca_device_get(tile->preferred_device);
        parsec_device_module_t *owner = parsec_mca_device_get(tile->owner_device);
        if( !(NULL != preferred && PARSEC_DEV_IS_GPU(preferred->type)) &&
            !(NULL != owner && PARSEC_DEV_IS_GPU(owner->type)) )
            continue;

        /* Submatrices share the parent's data map and column-major keys. */
        int row = (int)(tile->key % A->lmt) - A->i / A->mb;
        int col = (int)(tile->key / A->lmt) - A->j / A->nb;
        if( row < 0 || row >= A->mt || col < 0 || col >= A->nt )
            continue;
        return 1;
    }
    return 0;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_internal
 *
 *  dplasma_zger_internal_New - Generates the taskpool that performs the gerc or
 *      geru operation
 *  dplasma_zger_internal_Destruct - Destroy the taskpool generated through
 *      dplasma_zger_internal_New()
 *  dplasma_zger_internal - Performs the gerc or geru operation
 *
 *******************************************************************************
 *
 * @param[in] trans
 *          @arg dplasmaTrans: geru operation is performed
 *          @arg dplasmaConjTrans: gerc operation is performed
 *
 * @param[in] alpha
 *          Specifies the scalar alpha.
 *
 * @param[in] X
 *          Descriptor of the distributed vector X.
 *
 * @param[in] Y
 *          Descriptor of the distributed vector Y.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the data described by A is overwritten by the updated matrix.
 *
 ******************************************************************************/
static inline parsec_taskpool_t*
dplasma_zger_internal_New( int trans, dplasma_complex64_t alpha,
                           const parsec_tiled_matrix_t *X,
                           const parsec_tiled_matrix_t *Y,
                           parsec_tiled_matrix_t *A)
{
    parsec_zger_taskpool_t* zger_tp;

    /* Check input arguments */
    if ((trans != dplasmaTrans) && (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zger", "illegal value of trans");
        return NULL /*-1*/;
    }
    /* On the CPU, a LAPACK-layout A is updated in place. */
    const int on_gpu = ger_gpu_bound(A);
    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection(A);

    zger_tp = parsec_zger_new(trans, alpha,
                              X,
                              Y,
                              ddc_A);
    if( !on_gpu )
        zger_tp->super.devices_index_mask = 1 << 0;

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    assert(shape == MAX_SHAPES);

    /* The vector type is not bound to a tile of a matrix: keep the arena */

    dplasma_add2arena_rectangle( &zger_tp->arenas_datatypes[PARSEC_zger_VECTOR_ADT_IDX],
                                 X->mb*sizeof(dplasma_complex64_t),
                                 PARSEC_ARENA_ALIGNMENT_SSE,
                                 parsec_datatype_double_complex_t, X->mb, 1, -1);
    dplasma_add2arena_rectangle( &zger_tp->arenas_datatypes[PARSEC_zger_YVECTOR_ADT_IDX],
                                 Y->mb*sizeof(dplasma_complex64_t),
                                 PARSEC_ARENA_ALIGNMENT_SSE,
                                 parsec_datatype_double_complex_t, Y->mb, 1, -1);

#if defined(DPLASMA_HAVE_CUDA)
    zger_tp->_g_cuda_handles_infokey =
        parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL);
#else
    zger_tp->_g_cuda_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif
#if defined(DPLASMA_HAVE_HIP)
    zger_tp->_g_hip_handles_infokey =
        parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::HIP::HANDLES", NULL);
#else
    zger_tp->_g_hip_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif

    return (parsec_taskpool_t*)zger_tp;
}

static inline void
dplasma_zger_internal_Destruct( parsec_taskpool_t *tp )
{
    dplasma_data_collection_t * ddc_A = ((parsec_zger_taskpool_t *)tp)->_g_ddescA;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_matrix_del2arena( &((parsec_zger_taskpool_t *)tp)->arenas_datatypes[PARSEC_zger_VECTOR_ADT_IDX] );
    dplasma_matrix_del2arena( &((parsec_zger_taskpool_t *)tp)->arenas_datatypes[PARSEC_zger_YVECTOR_ADT_IDX] );

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
}

static inline int
dplasma_zger_internal( parsec_context_t *parsec,
                       const int trans,
                       const dplasma_complex64_t alpha,
                       const parsec_tiled_matrix_t *X,
                       const parsec_tiled_matrix_t *Y,
                             parsec_tiled_matrix_t *A)
{
    parsec_taskpool_t *parsec_zger = NULL;

    /* Check input arguments */
    if ((trans != dplasmaTrans) && (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zger", "illegal value of trans");
        return -1;
    }

    parsec_zger = dplasma_zger_internal_New(trans, alpha, X, Y, A);

    if ( parsec_zger != NULL )
    {
        parsec_context_add_taskpool( parsec, parsec_zger);
        dplasma_wait_until_completion(parsec);
        dplasma_zger_internal_Destruct( parsec_zger );
        return 0;
    }
    else {
        return -101;
    }
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgeru_New - Generates the taskpool that performs one of the following
 *  vector-matrix operations
 *
 *    \f[ A = \alpha [ X \times Y' ] + A \f],
 *
 *  where alpha is a scalar, x is an m element vector, y is an n element
 *  vector and A is an m by n matrix.
 *
 *  The update stays on the CPU unless a local tile of A has a GPU owner or a
 *  preferred GPU when the taskpool is created. Registering host memory alone
 *  does not enable GPU updates.
 *
 *  WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] alpha
 *          Specifies the scalar alpha.
 *
 * @param[in] X
 *          Descriptor of the distributed vector X.
 *
 * @param[in] Y
 *          Descriptor of the distributed vector Y.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the data described by A is overwritten by the updated matrix.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zgeru_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zgeru
 * @sa dplasma_zgeru_Destruct
 * @sa dplasma_cgeru_New
 * @sa dplasma_dgeru_New
 * @sa dplasma_sgeru_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zgeru_New( const dplasma_complex64_t alpha,
                   const parsec_tiled_matrix_t *X,
                   const parsec_tiled_matrix_t *Y,
                         parsec_tiled_matrix_t *A)
{
    return dplasma_zger_internal_New( dplasmaTrans, alpha, X, Y, A );
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgeru_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zgeru_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpoll to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgeru_New
 * @sa dplasma_zgeru
 *
 ******************************************************************************/
void
dplasma_zgeru_Destruct( parsec_taskpool_t *tp )
{
    dplasma_zger_internal_Destruct(tp);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgeru - Performs one of the following vector-matrix operations
 *
 *    \f[ A = \alpha [ X \times Y' ] + A \f],
 *
 *  where alpha is a scalar, x is an m element vector, y is an n element
 *  vector and A is an m by n matrix.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] alpha
 *          Specifies the scalar alpha.
 *
 * @param[in] X
 *          Descriptor of the distributed vector X.
 *
 * @param[in] Y
 *          Descriptor of the distributed vector Y.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the data described by A is overwritten by the updated matrix.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgeru_New
 * @sa dplasma_zgeru_Destruct
 * @sa dplasma_cgeru
 * @sa dplasma_dgeru
 * @sa dplasma_sgeru
 *
 ******************************************************************************/
int
dplasma_zgeru( parsec_context_t *parsec,
               const dplasma_complex64_t alpha,
               const parsec_tiled_matrix_t *X,
               const parsec_tiled_matrix_t *Y,
                     parsec_tiled_matrix_t *A)
{
    return dplasma_zger_internal( parsec, dplasmaTrans, alpha, X, Y, A );
}

#if defined(PRECISION_z) || defined(PRECISION_c)

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgerc_New - Generates the taskpool that performs one of the following
 *  vector-matrix operations
 *
 *    \f[ A = \alpha [ X \times conj( Y' ) ] + A \f],
 *
 *  where alpha is a scalar, x is an m element vector, y is an n element
 *  vector and A is an m by n matrix.
 *
 *  The update stays on the CPU unless a local tile of A has a GPU owner or a
 *  preferred GPU when the taskpool is created. Registering host memory alone
 *  does not enable GPU updates.
 *
 *  WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] alpha
 *          Specifies the scalar alpha.
 *
 * @param[in] X
 *          Descriptor of the distributed vector X.
 *
 * @param[in] Y
 *          Descriptor of the distributed vector Y.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the data described by A is overwritten by the updated matrix.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zgerc_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zgerc
 * @sa dplasma_zgerc_Destruct
 * @sa dplasma_cgerc_New
 * @sa dplasma_dgerc_New
 * @sa dplasma_sgerc_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zgerc_New( dplasma_complex64_t alpha,
                   const parsec_tiled_matrix_t *X,
                   const parsec_tiled_matrix_t *Y,
                         parsec_tiled_matrix_t *A)
{
    return dplasma_zger_internal_New( dplasmaConjTrans, alpha, X, Y, A );
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgerc_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zgerc_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgerc_New
 * @sa dplasma_zgerc
 *
 ******************************************************************************/
void
dplasma_zgerc_Destruct( parsec_taskpool_t *tp )
{
    dplasma_zger_internal_Destruct(tp);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgerc - Performs one of the following vector-matrix operations
 *
 *    \f[ A = \alpha [ X \times conj( Y' ) ] + A \f],
 *
 *  where alpha is a scalar, x is an m element vector, y is an n element
 *  vector and A is an m by n matrix.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] alpha
 *          Specifies the scalar alpha.
 *
 * @param[in] X
 *          Descriptor of the distributed vector X.
 *
 * @param[in] Y
 *          Descriptor of the distributed vector Y.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A.
 *          On exit, the data described by A is overwritten by the updated matrix.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgerc_New
 * @sa dplasma_zgerc_Destruct
 * @sa dplasma_cgerc
 * @sa dplasma_dgerc
 * @sa dplasma_sgerc
 *
 ******************************************************************************/
int
dplasma_zgerc( parsec_context_t *parsec,
               dplasma_complex64_t alpha,
               const parsec_tiled_matrix_t *X,
               const parsec_tiled_matrix_t *Y,
                     parsec_tiled_matrix_t *A)
{
    return dplasma_zger_internal( parsec, dplasmaConjTrans, alpha, X, Y, A );
}

#endif /* defined(PRECISION_z) || defined(PRECISION_c) */
