/*
 * Copyright (c) 2011-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> c d s
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"

#include "zprint.h"

#define MAX_SHAPES 1

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zprint - Print a matrix tile by tile.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies which part of the matrix is printed
 *          = dplasmaUpper: Upper part of A;
 *          = dplasmaLower: Lower part of A;
 *          = dplasmaUpperLower: ALL elements of A.
 *
 * @param[in] A
 *          Descriptor of the distributed matrix A to generate. Any tiled matrix
 *          descriptor can be used.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_cprint
 * @sa dplasma_dprint
 * @sa dplasma_sprint
 *
 ******************************************************************************/
int dplasma_zprint( parsec_context_t *parsec,
                    dplasma_enum_t uplo,
                    const parsec_tiled_matrix_t *A)
{
    parsec_zprint_taskpool_t* tp;

    /* Check input arguments */
    if ((uplo != dplasmaLower) &&
        (uplo != dplasmaUpper) &&
        (uplo != dplasmaUpperLower))
    {
        dplasma_error("dplasma_zplghe", "illegal value of type");
        return -3;
    }

    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection((parsec_tiled_matrix_t*)A);

    tp = parsec_zprint_new( uplo, ddc_A);

    if (tp != NULL) {
        int shape = 0;
        dplasma_setup_adtt_all_loc( ddc_A,
                                    parsec_datatype_double_complex_t,
                                    PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                    &shape);
        assert(shape == MAX_SHAPES);

        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)tp);
        dplasma_wait_until_completion(parsec);

        dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);

        parsec_taskpool_free( &tp->super );
        dplasma_unwrap_data_collection(ddc_A);
        return 0;
    }
    dplasma_unwrap_data_collection(ddc_A);
    return -101;
}
