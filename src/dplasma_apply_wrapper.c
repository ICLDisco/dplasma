/*
 * Copyright (c) 2018-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"

#include "dplasma_apply.h"

/* Number of shapes registered in dplasma_apply_New; must match the *_SHAPE
 * defines of dplasma_apply.jdf. */
#define MAX_SHAPES 1

static parsec_datatype_t
dplasma_apply_datatype( const parsec_tiled_matrix_t *M )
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
dplasma_apply_trim_gpu_chores( parsec_taskpool_t *tp, void *cb_data )
{
    parsec_dplasma_apply_taskpool_t *oapply = (parsec_dplasma_apply_taskpool_t *)tp;
    (void)cb_data;
    if( NULL == oapply->_g_gpu_operator ) {
        (void)parsec_taskpool_trim_chores( tp, "*:gpu" );
    }
    return PARSEC_SUCCESS;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 * dplasma_apply_New - Generates a taskpool that applies the operator on each
 * tile of A:
 *
 *    operator( A )
 *
 * Unlike parsec_apply_New(), the tasks can also run on the GPUs, once a device
 * version of the operator is given with dplasma_apply_set_gpu_operator().
 *
 * See dplasma_zlaset_New() or dplasma_zlascal_New() as example of function
 * using the apply operator.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies on which part of matrix A the operator must be applied
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is referenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A. Any tiled matrix descriptor
 *          can be used.
 *
 * @param[in] operator
 *          Unary operator describing the operation to perform on each tile.
 *          The parameters of the operator are:
 *          operator( execution_context, descA, tileA, uplo, m, n, op_args ),
 *          where execution_context is the execution context that runs the
 *          operator, descA a view of the descriptor whose leading dimension
 *          matches the tile, tileA the pointer to the tile of matrix A, uplo
 *          the part of the tile on which the operator is working, (m,n) the
 *          tile indices, and op_args the parameters given to each operator call.
 *
 * @param[in] op_args
 *          Arguments given to each call to the unary operator. They are freed
 *          with free() by dplasma_apply_Destruct().
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then,
 *          needs to be destroyed with dplasma_apply_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_apply
 * @sa dplasma_apply_Destruct
 * @sa dplasma_apply_set_gpu_operator
 *
 ******************************************************************************/
parsec_taskpool_t *
dplasma_apply_New( dplasma_enum_t uplo,
                   parsec_tiled_matrix_t *A,
                   parsec_tiled_matrix_unary_op_t operator,
                   void *op_args )
{
    parsec_dplasma_apply_taskpool_t *parsec_apply = NULL;

    if ((uplo != dplasmaUpperLower) &&
        (uplo != dplasmaUpper)      &&
        (uplo != dplasmaLower))
    {
        dplasma_error("dplasma_apply", "illegal value of uplo");
        return NULL;
    }

    dplasma_data_collection_t *ddc_A = dplasma_wrap_data_collection( A );

    parsec_apply = parsec_dplasma_apply_new( uplo, ddc_A, operator, op_args );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A, dplasma_apply_datatype(A),
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape );
    assert( shape == MAX_SHAPES );

    parsec_taskpool_set_enqueue_callback( (parsec_taskpool_t*)parsec_apply,
                                          dplasma_apply_trim_gpu_chores, NULL );
    return (parsec_taskpool_t*)parsec_apply;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 * dplasma_apply_set_gpu_operator - Gives a taskpool created with
 * dplasma_apply_New() a device version of its operator. The tasks can then run
 * on the GPUs, when the memory of A is registered with them. The tiles of a
 * LAPACK-layout matrix then reach the operators packed, on the CPU as well.
 * Call it before the taskpool is added to the context.
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          The apply taskpool.
 *
 * @param[in] op
 *          The device operator, called with the same tile and arguments as
 *          the operator given to dplasma_apply_New(), but with a device pointer.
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
 * @sa dplasma_apply_New
 *
 ******************************************************************************/
int
dplasma_apply_set_gpu_operator( parsec_taskpool_t *tp,
                                dplasma_apply_gpu_op_t op )
{
    parsec_dplasma_apply_taskpool_t *oapply = (parsec_dplasma_apply_taskpool_t *)tp;

    if( NULL == tp ) {
        return PARSEC_ERR_BAD_PARAM;
    }
#if !defined(DPLASMA_HAVE_CUDA) && !defined(DPLASMA_HAVE_HIP)
    if( NULL != op ) {
        return PARSEC_ERR_NOT_SUPPORTED;
    }
#endif
    oapply->_g_gpu_operator = op;
    if( NULL != op ) {
        dplasma_data_collection_use_gpu_layout( oapply->_g_ddescA );
    }
    return PARSEC_SUCCESS;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 *  dplasma_apply_Destruct - Free the data structure associated to a taskpool
 *  created with dplasma_apply_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_apply_New
 * @sa dplasma_apply
 *
 ******************************************************************************/
void
dplasma_apply_Destruct( parsec_taskpool_t *tp )
{
    parsec_dplasma_apply_taskpool_t *oapply = (parsec_dplasma_apply_taskpool_t *)tp;

    if ( oapply->_g_op_args ) {
        free( oapply->_g_op_args );
    }

    dplasma_data_collection_t *ddc_A = oapply->_g_ddescA;

    dplasma_clean_adtt_all_loc( ddc_A, MAX_SHAPES );

    parsec_taskpool_free(tp);

    /* free the dplasma_data_collection_t, after the tp stops referring to it */
    dplasma_unwrap_data_collection( ddc_A );
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma
 *
 * dplasma_apply - Applies the operator on each tile of A:
 *
 *    operator( A )
 *
 * See dplasma_apply_New() for the description of the parameters.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_apply_New
 * @sa dplasma_apply_Destruct
 *
 ******************************************************************************/
int
dplasma_apply( parsec_context_t *parsec,
               dplasma_enum_t uplo,
               parsec_tiled_matrix_t *A,
               parsec_tiled_matrix_unary_op_t operator,
               void *op_args )
{
    parsec_taskpool_t *parsec_apply = NULL;

    if ((uplo != dplasmaUpperLower) &&
        (uplo != dplasmaUpper)      &&
        (uplo != dplasmaLower))
    {
        dplasma_error("dplasma_apply", "illegal value of uplo");
        return -2;
    }

    parsec_apply = dplasma_apply_New( uplo, A, operator, op_args );

    if ( parsec_apply != NULL )
    {
        parsec_context_add_taskpool( parsec, parsec_apply );
        dplasma_wait_until_completion( parsec );
        dplasma_apply_Destruct( parsec_apply );
    }

    return 0;
}
