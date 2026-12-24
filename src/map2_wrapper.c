/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"

#include "map2.h"

/* Number of shapes registered in dplasma_map2_New; must match the *_SHAPE
 * defines of map2.jdf. */
#define MAX_SHAPES 2

static parsec_datatype_t
dplasma_map2_datatype( const parsec_tiled_matrix_t *M )
{
    switch( M->mtype ) {
    case PARSEC_MATRIX_COMPLEX_DOUBLE: return parsec_datatype_double_complex_t;
    case PARSEC_MATRIX_COMPLEX_FLOAT:  return parsec_datatype_complex_t;
    case PARSEC_MATRIX_DOUBLE:         return parsec_datatype_double_t;
    case PARSEC_MATRIX_FLOAT:          return parsec_datatype_float_t;
    case PARSEC_MATRIX_INTEGER:
    default:                           return parsec_datatype_int_t;
    }
}

/* The device operator may be set until the taskpool is enqueued, and chores
 * taken away cannot come back: decide then, before any task is generated. */
static int
dplasma_map2_trim_gpu_chores( parsec_taskpool_t *tp, void *cb_data )
{
    parsec_map2_taskpool_t *omap2 = (parsec_map2_taskpool_t *)tp;
    (void)cb_data;
    if( NULL == omap2->_g_gpu_operator ) {
        (void)parsec_taskpool_trim_chores( tp, "*:gpu" );
    }
    return PARSEC_SUCCESS;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 * dplasma_map2_New - Generates an taskpool that performs a map operation with
 * two similar matrices, applying the operator on each couple of tiles:
 *
 *    operator( A, B )
 *
 * where A is constant and B receive the computation
 * If this operator is used with both matrices stored as Lapack Layout (or
 * Column Major), they must have the same distribution. Otherwise the matrix A,
 * can be only stored in tile layout.
 *
 * See dplasma_zlacpy_New(), dplasma_zgeadd_New() or dplasma_ztradd_New() as
 * example of function using the map2 operator.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies on which part of matrices A and B, the operator must be
 *          applied
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is referenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *
 * @param[in] trans
 *          Specifies whether the matrix A is non-transposed or transposed when
 *          given to the map function
 *          = dplasmaNoTrans:   map( A(m,n), B(m,n) )
 *          = dplasmaTrans:     map( A(n,m), B(m,n) )
 *          = dplasmaConjTrans: map( A(n,m), B(m,n) ), and conj is forwarded to
 *          the operator if required.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A. Any tiled matrix descriptor
 *          can be used. However, if the data is stored in column major, the
 *          tile distribution must match the one of the matrix B.
 *          Matrix A is untouched during computation.
 *
 * @param[in,out] B
 *          Descriptor of the distributed matrix B. Any tiled matrix descriptor
 *          can be used, with no specific storage.
 *
 * @param[in] operator
 *          Binary operator describing the operation to perform on each couple
 *          of tiles. The parameters of the descriptor are:
 *          operator( execution_context, tileA, tileB, op_args, uplo, m, n),
 *          where execution_context is the execution context that runs the
 *          operator, tileA, the pointer to the tile of matrix A, tileB the
 *          pointer to the tile of matrix B, op_args the parameters given to
 *          each operator call, uplo the part of the tiles on which the operator
 *          is working, and (m,n) the tile indices.
 *
 * @param[in] op_args
 *          Arguments given to each call to the binary operator.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_map2_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_map2
 * @sa dplasma_map2_Destruct
 *
 ******************************************************************************/
parsec_taskpool_t *
dplasma_map2_New( dplasma_enum_t uplo,
                  dplasma_enum_t trans,
                  const parsec_tiled_matrix_t *A,
                  parsec_tiled_matrix_t *B,
                  parsec_tiled_matrix_binary_op_t operator,
                  void *op_args)
{
    parsec_map2_taskpool_t *parsec_map2 = NULL;

    if ((uplo != dplasmaUpperLower) &&
        (uplo != dplasmaUpper)      &&
        (uplo != dplasmaLower))
    {
        dplasma_error("dplasma_map2", "illegal value of uplo");
        return NULL;
    }

    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans))
    {
        dplasma_error("dplasma_map2", "illegal value of trans");
        return NULL;
    }

    if ( ((trans == dplasmaNoTrans) &&
          ((A->mt != B->mt) || (A->nt != B->nt))) ||
         ((trans != dplasmaNoTrans) &&
          ((A->nt != B->mt) || (A->mt != B->nt))) )
    {
        dplasma_error("dplasma_map2", "dimension of A and B don't match");
        return NULL;
    }

    dplasma_data_collection_t *ddc_A = dplasma_wrap_data_collection( (parsec_tiled_matrix_t*)A );
    dplasma_data_collection_t *ddc_B = dplasma_wrap_data_collection( B );

    parsec_map2 = parsec_map2_new( uplo, trans,
                                   ddc_A,
                                   ddc_B,
                                   operator, op_args );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A, dplasma_map2_datatype(A),
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape );
    dplasma_setup_adtt_all_loc( ddc_B, dplasma_map2_datatype(B),
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape );
    assert( shape == MAX_SHAPES );

    parsec_taskpool_set_enqueue_callback( (parsec_taskpool_t*)parsec_map2,
                                          dplasma_map2_trim_gpu_chores, NULL );
    return (parsec_taskpool_t*)parsec_map2;
}

/* A pure PTG WRITE uses a fresh arena buffer. For host execution the
 * ordinary map binds B in place without copying it, which is cheaper.
 * Distributed execution must choose the same graph on every rank, even
 * when only some ranks have local GPU affinity. */
static int map2_copy_enqueue(parsec_taskpool_t *taskpool, void *cb_data)
{
    parsec_map2_taskpool_t *pool = (parsec_map2_taskpool_t *)taskpool;
    const parsec_tiled_matrix_t *source = pool->_g_descA;
    const parsec_tiled_matrix_t *dest = pool->_g_descB;
    if( pool->_g_gpu_operator && source->super.nodes == 1 && dest->super.nodes == 1 &&
        source->data_map != dest->data_map ) {
        /* LAPACK write-back describes the logical edge. A TILE datatype
         * covers the entire physical tile, possibly beyond a subview. */
        int lapack = dest->storage == PARSEC_MATRIX_LAPACK;
        pool->_g_copy_rows = lapack && source->m == dest->m ? source->mt : source->m / dest->mb;
        pool->_g_copy_cols = lapack && source->n == dest->n ? source->nt : source->n / dest->nb;
        if( pool->_g_uplo == dplasmaUpperLower )
            pool->_g_copy_diag = dplasma_imin(pool->_g_copy_rows, pool->_g_copy_cols);
    }
    return dplasma_map2_trim_gpu_chores(taskpool, cb_data);
}

parsec_taskpool_t *
dplasma_map2_copy_New( dplasma_enum_t uplo, const parsec_tiled_matrix_t *source,
                       parsec_tiled_matrix_t *dest, parsec_tiled_matrix_binary_op_t op,
                       void *op_args )
{
    if( source->mb != dest->mb || source->nb != dest->nb ||
        source->m > dest->m || source->n > dest->n )
        return NULL;
    parsec_taskpool_t *taskpool = dplasma_map2_New(uplo, dplasmaNoTrans, source, dest, op, op_args);
    if( NULL != taskpool )
        parsec_taskpool_set_enqueue_callback(taskpool, map2_copy_enqueue, NULL);
    return taskpool;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 * dplasma_map2_set_gpu_operator - Gives a taskpool created with
 * dplasma_map2_New() a device version of its operator. The tasks can then run
 * on the GPUs, when the memory of A and B is registered with them. The tiles
 * of a LAPACK-layout matrix then reach the operators packed, on the CPU as
 * well. Call it before the taskpool is added to the context.
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          The map2 taskpool.
 *
 * @param[in] op
 *          The device operator, called with the same tiles and arguments as
 *          the operator given to dplasma_map2_New(), but with device pointers.
 *          It runs on every type of GPU, CUDA and HIP alike, and tells them
 *          apart through gpu_device->super.type when it has to.
 *          NULL keeps the tasks off the GPUs.
 *
 *******************************************************************************
 *
 * @return
 *          \retval PARSEC_SUCCESS if the operator is set.
 *          \retval PARSEC_ERR_NOT_SUPPORTED if DPLASMA was built without
 *          GPU support.
 *          \retval PARSEC_ERR_BAD_PARAM if the taskpool is NULL.
 *
 *******************************************************************************
 *
 * @sa dplasma_map2_New
 *
 ******************************************************************************/
int
dplasma_map2_set_gpu_operator( parsec_taskpool_t *tp,
                               dplasma_map2_gpu_op_t op )
{
    parsec_map2_taskpool_t *omap2 = (parsec_map2_taskpool_t *)tp;

    if( NULL == tp ) {
        return PARSEC_ERR_BAD_PARAM;
    }
#if !defined(DPLASMA_HAVE_CUDA) && !defined(DPLASMA_HAVE_HIP)
    if( NULL != op ) {
        return PARSEC_ERR_NOT_SUPPORTED;
    }
#endif
    omap2->_g_gpu_operator = op;
    if( NULL != op ) {
        dplasma_data_collection_use_gpu_layout( omap2->_g_ddescA );
        dplasma_data_collection_use_gpu_layout( omap2->_g_ddescB );
    }
    return PARSEC_SUCCESS;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 *  dplasma_map2_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_map2_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_map2_New
 * @sa dplasma_map2
 *
 ******************************************************************************/
void
dplasma_map2_Destruct( parsec_taskpool_t *tp )
{
    parsec_map2_taskpool_t *omap2 = (parsec_map2_taskpool_t *)tp;

    if ( omap2->_g_op_args ) {
        free( omap2->_g_op_args );
    }

    dplasma_data_collection_t *ddc_A = omap2->_g_ddescA;
    dplasma_data_collection_t *ddc_B = omap2->_g_ddescB;

    dplasma_clean_adtt_all_loc( ddc_A, MAX_SHAPES );
    dplasma_clean_adtt_all_loc( ddc_B, MAX_SHAPES );

    parsec_taskpool_free(tp);

    /* free the dplasma_data_collection_t, after the tp stops referring to them */
    dplasma_unwrap_data_collection( ddc_A );
    dplasma_unwrap_data_collection( ddc_B );
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 * dplasma_map2_New - Performs a map operation with two similar matrices,
 * applying the operator on each couple of tiles:
 *
 *    operator( A, B )
 *
 * where A is constant and B receive the computation
 * If this operator is used with both matrices stored as Lapack Layout (or
 * Column Major), they must have the same distribution. Otherwise the matrix A,
 * can be only stored in tile layout.
 *
 * See dplasma_zlacpy() or dplasma_zgeadd() as example of function using
 * the map2 operator.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies on which part of matrices A and B, the operator must be
 *          applied
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is referenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A. Any tiled matrix descriptor
 *          can be used. However, if the data is stored in column major, the
 *          tile distribution must match the one of the matrix B.
 *
 * @param[in,out] B
 *          Descriptor of the distributed matrix B. Any tiled matrix descriptor
 *          can be used, with no specific storage.
 *
 * @param[in] operator
 *          Binary operator describing the operation to perform on each couple
 *          of tiles. The parameters of the descriptor are:
 *          operator( execution_context, tileA, tileB, op_args, uplo, m, n),
 *          where execution_context is the execution context that runs the
 *          operator, tileA, the pointer to the tile of matrix A, tileB the
 *          pointer to the tile of matrix B, op_args the parameters given to
 *          each operator call, uplo the part of the tiles on which the operator
 *          is working, and (m,n) the tile indices.
 *
 * @param[in] op_args
 *          Arguments given to each call to the binary operator.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_map2_New
 * @sa dplasma_map2_Destruct
 *
 ******************************************************************************/
int
dplasma_map2( parsec_context_t *parsec,
              dplasma_enum_t uplo,
              dplasma_enum_t trans,
              const parsec_tiled_matrix_t *A,
              parsec_tiled_matrix_t *B,
              parsec_tiled_matrix_binary_op_t operator,
              void *op_args)
{
    parsec_taskpool_t *parsec_map2 = NULL;

    if ((uplo != dplasmaUpperLower) &&
        (uplo != dplasmaUpper)      &&
        (uplo != dplasmaLower))
    {
        dplasma_error("dplasma_map2", "illegal value of uplo");
        return -2;
    }

    parsec_map2 = dplasma_map2_New( uplo, trans, A, B, operator, op_args );

    if ( parsec_map2 != NULL )
    {
        parsec_context_add_taskpool( parsec, parsec_map2 );
        dplasma_wait_until_completion( parsec );
        dplasma_map2_Destruct( parsec_map2 );
    }

    return 0;
}
