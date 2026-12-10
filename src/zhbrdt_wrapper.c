/*
 * Copyright (c) 2011-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "cores/core_blas.h"

#include "parsec/data_dist/matrix/matrix.h"
#include "parsec/private_mempool.h"

#include "zhbrdt.h"

/* Number of shapes registered below; must match the *_SHAPE defines of
 * zhbrdt.jdf */
#define MAX_SHAPES 1

parsec_taskpool_t* dplasma_zhbrdt_New(parsec_tiled_matrix_t* A /* data A */)
{
    parsec_zhbrdt_taskpool_t *parsec_zhbrdt = NULL;

    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection(A);
    int shape = 0;

    parsec_zhbrdt = parsec_zhbrdt_new(ddc_A, A->mb-1);

    dplasma_setup_adtt_all_loc( ddc_A, parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/, &shape );
    assert(shape == MAX_SHAPES);

    return (parsec_taskpool_t*)parsec_zhbrdt;
}

void dplasma_zhbrdt_Destruct( parsec_taskpool_t *tp )
{
    parsec_zhbrdt_taskpool_t *zhbrdt_tp = (parsec_zhbrdt_taskpool_t*)tp;
    dplasma_data_collection_t * ddc_A = zhbrdt_tp->_g_ddescA;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    parsec_taskpool_free(tp);
    dplasma_unwrap_data_collection(ddc_A);
}

