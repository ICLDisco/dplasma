/*
 * Copyright (c) 2010-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */
#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "dplasma_zkernels.h"

#include "zlauum_L.h"
#include "zlauum_U.h"

static const dplasma_incarnation_t zlauum_L_incarnations[] = {
    DPLASMA_INCARNATIONS("lauum_zherk", dplasma_zherk)
    DPLASMA_INCARNATIONS("lauum_zgemm", dplasma_zgemm)
    DPLASMA_INCARNATIONS("lauum_ztrmm", dplasma_ztrmm)
    DPLASMA_CPU_INCARNATION("lauum_zlauum", dplasma_zlauum)
};

static const dplasma_incarnation_t zlauum_U_incarnations[] = {
    DPLASMA_INCARNATIONS("zherk", dplasma_zherk)
    DPLASMA_INCARNATIONS("zgemm", dplasma_zgemm)
    DPLASMA_INCARNATIONS("ztrmm", dplasma_ztrmm)
    DPLASMA_CPU_INCARNATION("zlauum", dplasma_zlauum)
};

#define MAX_SHAPES 2

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlauum_New - Generates parsec taskpool to compute the product U * U' or
 *  L' * L, where the triangular factor U or L is stored in the upper or lower
 *  triangular part of the array A.
 *
 *  If UPLO = 'U' or 'u' then the upper triangle of the result is stored,
 *  overwriting the factor U in A.
 *  If UPLO = 'L' or 'l' then the lower triangle of the result is stored,
 *  overwriting the factor L in A.
 *
 *  WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies whether the matrix A is upper triangular or lower
 *          triangular:
 *          = dplasmaUpper: Upper triangle of A is stored;
 *          = dplasmaLower: Lower triangle of A is stored.
 *
 * @param[in,out] A
 *          Descriptor of the triangular matrix A of size N-by-N.
 *          If uplo = dplasmaUpper, the leading N-by-N upper triangular part of
 *          the array A contains the upper triangular matrix, and the strictly
 *          lower triangular part of A is not referenced. If uplo = dplasmaLower,
 *          the leading N-by-N lower triangular part of the array A contains the
 *          lower triangular matrix, and the strictly upper triangular part of A
 *          is not referenced.
 *          On exit, contains the result of the computation described above.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zlauum_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zlauum
 * @sa dplasma_zlauum_Destruct
 * @sa dplasma_clauum_New
 * @sa dplasma_dlauum_New
 * @sa dplasma_slauum_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zlauum_New( dplasma_enum_t uplo,
                    parsec_tiled_matrix_t *A )
{
    parsec_taskpool_t *parsec_lauum = NULL;
    dplasma_data_collection_t *ddc_A = dplasma_wrap_data_collection(A);
    int shape = 0;

    if ( uplo == dplasmaLower ) {
        parsec_lauum = (parsec_taskpool_t*)parsec_zlauum_L_new(
            uplo, ddc_A );

        /* Full tile, and lower part of A with diagonal part */
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_LOWER/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);
    } else {
        parsec_lauum = (parsec_taskpool_t*)parsec_zlauum_U_new(
            uplo, ddc_A );

        /* Full tile, and upper part of A with diagonal part */
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_UPPER/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);
    }
    assert(shape == MAX_SHAPES);

    if( PARSEC_SUCCESS != ((dplasmaLower == uplo)
                           ? dplasma_add_incarnations(parsec_lauum, zlauum_L_incarnations, DPLASMA_NB_INCARNATIONS(zlauum_L_incarnations))
                           : dplasma_add_incarnations(parsec_lauum, zlauum_U_incarnations, DPLASMA_NB_INCARNATIONS(zlauum_U_incarnations))) ) {
        dplasma_error("dplasma_zlauum_New", "the runtime refused an incarnation");
        dplasma_zlauum_Destruct(parsec_lauum);
        return NULL;
    }
    return parsec_lauum;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlauum_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zlauum_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlauum_New
 * @sa dplasma_zlauum
 *
 ******************************************************************************/
void
dplasma_zlauum_Destruct( parsec_taskpool_t *tp )
{
    parsec_zlauum_L_taskpool_t *olauum = (parsec_zlauum_L_taskpool_t *)tp;

    dplasma_data_collection_t *ddc_A = olauum->_g_ddescA;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    parsec_taskpool_free(tp);
    dplasma_unwrap_data_collection(ddc_A);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlauum - Computes the product U * U' or L' * L, where the triangular
 *  factor U or L is stored in the upper or lower triangular part of the array
 *  A.
 *
 *  If uplo = dplasmaUpper then the upper triangle of the result is stored,
 *  overwriting the factor U in A.
 *  If uplo = dplasmaLower then the lower triangle of the result is stored,
 *  overwriting the factor L in A.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies whether the matrix A is upper triangular or lower
 *          triangular:
 *          = dplasmaUpper: Upper triangle of A is stored;
 *          = dplasmaLower: Lower triangle of A is stored.
 *
 * @param[in,out] A
 *          Descriptor of the triangular matrix A of size N-by-N.
 *          If uplo = dplasmaUpper, the leading N-by-N upper triangular part of
 *          the array A contains the upper triangular matrix, and the strictly
 *          lower triangular part of A is not referenced. If uplo = dplasmaLower,
 *          the leading N-by-N lower triangular part of the array A contains the
 *          lower triangular matrix, and the strictly upper triangular part of A
 *          is not referenced.
 *          On exit, contains the result of the computation described above.
 *
 *******************************************************************************
 *
 * @return
 *          \retval 0 on success.
 *          \retval -i if the ith parameters is incorrect.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlauum_New
 * @sa dplasma_zlauum_Destruct
 * @sa dplasma_clauum
 * @sa dplasma_dlauum
 * @sa dplasma_slauum
 *
 ******************************************************************************/
int
dplasma_zlauum( parsec_context_t *parsec,
                dplasma_enum_t uplo,
                parsec_tiled_matrix_t *A )
{
    parsec_taskpool_t *parsec_zlauum = NULL;

    /* Check input arguments */
    if (uplo != dplasmaUpper && uplo != dplasmaLower) {
        dplasma_error("dplasma_zlauum", "illegal value of uplo");
        return -1;
    }

    if ( (A->m != A->n) ) {
        dplasma_error("dplasma_zlauum", "illegal matrix A");
        return -6;
    }

    parsec_zlauum = dplasma_zlauum_New(uplo, A);

    if ( parsec_zlauum != NULL )
    {
        parsec_context_add_taskpool( parsec, parsec_zlauum );
        dplasma_wait_until_completion( parsec );
        dplasma_zlauum_Destruct( parsec_zlauum );
        return 0;
    }
    else {
        return -101;
    }
}
