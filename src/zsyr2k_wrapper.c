/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> z c d s
 *
 */

#include <stddef.h>
#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"

#include "zsyr2k_LN.h"
#include "zsyr2k_LT.h"
#include "zsyr2k_UN.h"
#include "zsyr2k_UT.h"

#define MAX_SHAPES 3

/* The Destruct below reads the data collections through the LN taskpool type, for all
 * four variants: they must have the same layout. */
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescA) == offsetof(parsec_zsyr2k_LT_taskpool_t, _g_ddescA),
               "zsyr2k: the LT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescB) == offsetof(parsec_zsyr2k_LT_taskpool_t, _g_ddescB),
               "zsyr2k: the LT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescC) == offsetof(parsec_zsyr2k_LT_taskpool_t, _g_ddescC),
               "zsyr2k: the LT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescA) == offsetof(parsec_zsyr2k_UN_taskpool_t, _g_ddescA),
               "zsyr2k: the UN taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescB) == offsetof(parsec_zsyr2k_UN_taskpool_t, _g_ddescB),
               "zsyr2k: the UN taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescC) == offsetof(parsec_zsyr2k_UN_taskpool_t, _g_ddescC),
               "zsyr2k: the UN taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescA) == offsetof(parsec_zsyr2k_UT_taskpool_t, _g_ddescA),
               "zsyr2k: the UT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescB) == offsetof(parsec_zsyr2k_UT_taskpool_t, _g_ddescB),
               "zsyr2k: the UT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_ddescC) == offsetof(parsec_zsyr2k_UT_taskpool_t, _g_ddescC),
               "zsyr2k: the UT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_cuda_handles_infokey) == offsetof(parsec_zsyr2k_LT_taskpool_t, _g_cuda_handles_infokey),
               "zsyr2k: the LT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_hip_handles_infokey) == offsetof(parsec_zsyr2k_LT_taskpool_t, _g_hip_handles_infokey),
               "zsyr2k: the LT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_cuda_handles_infokey) == offsetof(parsec_zsyr2k_UN_taskpool_t, _g_cuda_handles_infokey),
               "zsyr2k: the UN taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_hip_handles_infokey) == offsetof(parsec_zsyr2k_UN_taskpool_t, _g_hip_handles_infokey),
               "zsyr2k: the UN taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_cuda_handles_infokey) == offsetof(parsec_zsyr2k_UT_taskpool_t, _g_cuda_handles_infokey),
               "zsyr2k: the UT taskpool does not have the layout of the LN one");
_Static_assert(offsetof(parsec_zsyr2k_LN_taskpool_t, _g_hip_handles_infokey) == offsetof(parsec_zsyr2k_UT_taskpool_t, _g_hip_handles_infokey),
               "zsyr2k: the UT taskpool does not have the layout of the LN one");


/**
 ******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zsyr2k_New - Generates the parsec taskpool to performs one of the
 *  syrmitian rank 2k operations
 *
 *    \f[ C = \alpha [ op( A ) \times conjg( op( B )' )] + conjg( \alpha ) [ op( B ) \times conjg( op( A )' )] + \beta C \f],
 *    or
 *    \f[ C = \alpha [ conjg( op( A )' ) \times op( B ) ] + conjg( \alpha ) [ conjg( op( B )' ) \times op( A ) ] + \beta C \f],
 *
 *  where op( X ) is one of
 *
 *    op( X ) = X  or op( X ) = conjg( X' )
 *
 *  where alpha and beta are real scalars, C is an n-by-n symmetric
 *  matrix and A and B are an n-by-k matrices the first case and k-by-n
 *  matrices in the second case.
 *
 *  WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          = dplasmaUpper: Upper triangle of C is stored;
 *          = dplasmaLower: Lower triangle of C is stored.
 *
 * @param[in] trans
 *          Specifies whether the matrix A is not transposed or conjugate transposed:
 *          = dplasmaNoTrans: \f[ C = \alpha [ op( A )  \times op( B )' ] + conjg( \alpha ) [ op( B )  \times op( A )' ] + \beta C \f]
 *          = dplasmaTrans:   \f[ C = \alpha [ op( A )' \times op( B )  ] + conjg( \alpha ) [ op( B )' \times op( A )  ] + \beta C \f]
 *
 * @param[in] alpha
 *          alpha specifies the scalar alpha.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A
 *
 * @param[in] B
 *          Descriptor of the distributed matrix B
 *
 * @param[in] beta
 *          beta specifies the scalar beta.
 *
 * @param[in,out] C
 *          Descriptor of the symmetric matrix C.
 *          On exit, the uplo part of the matrix described by C is overwritten
 *          by the result of the operation.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zsyr2k_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zsyr2k
 * @sa dplasma_zsyr2k_Destruct
 * @sa dplasma_csyr2k_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zsyr2k_New( dplasma_enum_t uplo,
                    dplasma_enum_t trans,
                    dplasma_complex64_t alpha,
                    const parsec_tiled_matrix_t* A,
                    const parsec_tiled_matrix_t* B,
                    dplasma_complex64_t beta,
                    parsec_tiled_matrix_t* C)
{
    parsec_taskpool_t* tp;

    /* Check input arguments */
    if ((uplo != dplasmaLower) && (uplo != dplasmaUpper)) {
        dplasma_error("dplasma_zsyr2k_New", "illegal value of uplo");
        return NULL;
    }
    if (trans != dplasmaConjTrans && trans != dplasmaTrans && trans != dplasmaNoTrans ) {
        dplasma_error("dplasma_zsyr2k_New", "illegal value of trans");
        return NULL;
    }

    if ( C->m != C->n ) {
        dplasma_error("dplasma_zsyr2k_New", "illegal descriptor C (C->m != C->n)");
        return NULL;
    }
    if ( A->m != B->m || A->n != B->n ) {
        dplasma_error("dplasma_zsyr2k_New", "illegal descriptor A or B, they must have the same dimensions");
        return NULL;
    }
    if ( (( trans == dplasmaNoTrans ) && ( A->m != C->m ))
         || (( trans != dplasmaNoTrans ) && ( A->n != C->m )) ) {
        dplasma_error("dplasma_zsyr2k_New", "illegal sizes for the matrices");
        return NULL;
    }

    dplasma_data_collection_t *ddc_A = dplasma_wrap_gpu_data_collection((parsec_tiled_matrix_t*)A);
    dplasma_data_collection_t *ddc_B = dplasma_wrap_gpu_data_collection((parsec_tiled_matrix_t*)B);
    dplasma_data_collection_t *ddc_C = dplasma_wrap_gpu_data_collection(C);

    if ( uplo == dplasmaLower ) {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)
                parsec_zsyr2k_LN_new(uplo, trans,
                                    alpha, ddc_A,
                                           ddc_B,
                                    beta,  ddc_C);
        }
        else {
            tp = (parsec_taskpool_t*)
                parsec_zsyr2k_LT_new(uplo, trans,
                                    alpha, ddc_A,
                                           ddc_B,
                                    beta,  ddc_C);
        }
    }
    else {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)
                parsec_zsyr2k_UN_new(uplo, trans,
                                    alpha, ddc_A,
                                           ddc_B,
                                    beta,  ddc_C);
        }
        else {
            tp = (parsec_taskpool_t*)
                parsec_zsyr2k_UT_new(uplo, trans,
                                    alpha, ddc_A,
                                           ddc_B,
                                    beta,  ddc_C);
        }
    }

    int shape = 0;
    dplasma_setup_adtt_all_loc(ddc_A,
                               parsec_datatype_double_complex_t,
                               PARSEC_MATRIX_FULL,
                               1,
                               &shape);
    dplasma_setup_adtt_all_loc(ddc_B,
                               parsec_datatype_double_complex_t,
                               PARSEC_MATRIX_FULL,
                               1,
                               &shape);
    dplasma_setup_adtt_all_loc(ddc_C,
                               parsec_datatype_double_complex_t,
                               PARSEC_MATRIX_FULL,
                               1,
                               &shape);
    assert(shape == MAX_SHAPES);

#if defined(DPLASMA_HAVE_CUDA)
    ((parsec_zsyr2k_LN_taskpool_t*)tp)->_g_cuda_handles_infokey =
        parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL);
#else
    ((parsec_zsyr2k_LN_taskpool_t*)tp)->_g_cuda_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif
#if defined(DPLASMA_HAVE_HIP)
    ((parsec_zsyr2k_LN_taskpool_t*)tp)->_g_hip_handles_infokey =
        parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::HIP::HANDLES", NULL);
#else
    ((parsec_zsyr2k_LN_taskpool_t*)tp)->_g_hip_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
#endif

    dplasma_taskpool_trim_chores_from_mca( tp );

    return tp;
}

/***************************************************************************//**
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zsyr2k_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zsyr2k_New().
 *
 *******************************************************************************
 *
 * @param[in] tp
 *          taskpool to destroy.
 *
 *******************************************************************************
 *
 * @sa dplasma_zsyr2k_New
 * @sa dplasma_zsyr2k
 *
 ******************************************************************************/
void
dplasma_zsyr2k_Destruct( parsec_taskpool_t *tp )
{
    parsec_zsyr2k_LN_taskpool_t *zsyr2k_tp = (parsec_zsyr2k_LN_taskpool_t*)tp;
    dplasma_data_collection_t *ddc_A = zsyr2k_tp->_g_ddescA;
    dplasma_data_collection_t *ddc_B = zsyr2k_tp->_g_ddescB;
    dplasma_data_collection_t *ddc_C = zsyr2k_tp->_g_ddescC;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_B, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_C, MAX_SHAPES);

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_B);
    dplasma_unwrap_data_collection(ddc_C);
}

/**
 ******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zsyr2k - Performs one of the symmetric rank 2k operations
 *
 *    \f[ C = \alpha [ op( A ) \times conjg( op( B )' )] + conjg( \alpha ) [ op( B ) \times conjg( op( A )' )] + \beta C \f],
 *    or
 *    \f[ C = \alpha [ conjg( op( A )' ) \times op( B ) ] + conjg( \alpha ) [ conjg( op( B )' ) \times op( A ) ] + \beta C \f],
 *
 *  where op( X ) is one of
 *
 *    op( X ) = X  or op( X ) = conjg( X' )
 *
 *  where alpha and beta are real scalars, C is an n-by-n symmetric
 *  matrix and A and B are an n-by-k matrices the first case and k-by-n
 *  matrices in the second case.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          = dplasmaUpper: Upper triangle of C is stored;
 *          = dplasmaLower: Lower triangle of C is stored.
 *
 * @param[in] trans
 *          Specifies whether the matrix A is not transposed or conjugate transposed:
 *          = dplasmaNoTrans:   \f[ C = \alpha [ op( A ) \times conjg( op( B )' )] + conjg( \alpha ) [ op( B ) \times conjg( op( A )' )] + \beta C \f]
 *          = dplasmaConjTrans: \f[ C = \alpha [ conjg( op( A )' ) \times op( B ) ] + conjg( \alpha ) [ conjg( op( B )' ) \times op( A ) ] + \beta C \f]
 *
 * @param[in] alpha
 *          alpha specifies the scalar alpha.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A
 *
 * @param[in] B
 *          Descriptor of the distributed matrix B
 *
 * @param[in] beta
 *          beta specifies the scalar beta.
 *
 * @param[in,out] C
 *          Descriptor of the symmetric matrix C.
 *          On exit, the uplo part of the matrix described by C is overwritten
 *          by the result of the operation.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zsyr2k_New
 * @sa dplasma_zsyr2k_Destruct
 * @sa dplasma_csyr2k
 *
 ******************************************************************************/
int
dplasma_zsyr2k( parsec_context_t *parsec,
                dplasma_enum_t uplo,
                dplasma_enum_t trans,
                dplasma_complex64_t alpha,
                const parsec_tiled_matrix_t *A,
                const parsec_tiled_matrix_t *B,
                dplasma_complex64_t beta,
                parsec_tiled_matrix_t *C)
{
    parsec_taskpool_t *parsec_zsyr2k = NULL;

    /* Check input arguments */
    if ((uplo != dplasmaLower) && (uplo != dplasmaUpper)) {
        dplasma_error("dplasma_zsyr2k", "illegal value of uplo");
        return -1;
    }
    if (trans != dplasmaConjTrans && trans != dplasmaTrans && trans != dplasmaNoTrans ) {
        dplasma_error("dplasma_zsyr2k", "illegal value of trans");
        return -2;
    }

    if ( A->m != B->m || A->n != B->n ) {
        dplasma_error("dplasma_zsyr2k", "illegal descriptor A or B, they must have the same dimensions");
        return -4;
    }
    if ( C->m != C->n ) {
        dplasma_error("dplasma_zsyr2k", "illegal descriptor C (C->m != C->n)");
        return -6;
    }
    if ( (( trans == dplasmaNoTrans ) && ( A->m != C->m )) ||
         (( trans != dplasmaNoTrans ) && ( A->n != C->m )) ) {
        dplasma_error("dplasma_zsyr2k", "illegal sizes for the matrices");
        return -6;
    }

    parsec_zsyr2k = dplasma_zsyr2k_New(uplo, trans,
                                      alpha, A, B,
                                      beta, C);

    if ( parsec_zsyr2k != NULL )
    {
        parsec_context_add_taskpool( parsec, parsec_zsyr2k);
        dplasma_wait_until_completion(parsec);
        dplasma_zsyr2k_Destruct( parsec_zsyr2k );
    }
    return 0;
}
