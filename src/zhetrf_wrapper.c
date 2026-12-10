/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include <math.h>
#include <stdlib.h>
#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "cores/core_blas.h"
#include "parsec/private_mempool.h"

#include "zhetrf.h"

/* Number of shapes registered below; must match the *_SHAPE defines of
 * zhetrf.jdf */
#define MAX_SHAPES 1
#include "ztrmdm.h"

/*
 * dplasma_zhetrf_New()
 */
parsec_taskpool_t*
dplasma_zhetrf_New( parsec_tiled_matrix_t *A, int *INFO)
{
    int ldwork, lwork, ib;
    parsec_taskpool_t *parsec_zhetrf = NULL;
    parsec_memory_pool_t *pool_0, *pool_1;

    ib = A->mb;

    /* ldwork and lwork are necessary for the macros zhetrf_pool_0_SIZE and zhetrf_pool_1_SIZE */
    ldwork = (A->nb+1)*ib;
    lwork = (A->mb+1)*A->nb + ib*ib;

    pool_0 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( pool_0, zhetrf_pool_0_SIZE );

    pool_1 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( pool_1, zhetrf_pool_1_SIZE );

    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection(A);

    parsec_zhetrf = (parsec_taskpool_t *)parsec_zhetrf_new(dplasmaLower, ddc_A, ib, pool_1, pool_0, INFO);

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    assert(shape == MAX_SHAPES);

    return parsec_zhetrf;
}

void
dplasma_zhetrf_Destruct( parsec_taskpool_t *tp )
{
    parsec_zhetrf_taskpool_t *obut = (parsec_zhetrf_taskpool_t *)tp;

    dplasma_data_collection_t * ddc_A = obut->_g_ddescA;

    parsec_memory_pool_t *pool_0 = obut->_g_pool_0;
    parsec_memory_pool_t *pool_1 = obut->_g_pool_1;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);

    dplasma_private_memory_fini( pool_0 );
    dplasma_private_memory_fini( pool_1 );
    free( pool_0 );
    free( pool_1 );

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
}

/*
 * dplasma_ztrmdm_New()
 */
parsec_taskpool_t*
dplasma_ztrmdm_New( parsec_tiled_matrix_t *A)
{
    parsec_taskpool_t *parsec_ztrmdm = NULL;

    dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection(A);

    parsec_ztrmdm = (parsec_taskpool_t *)parsec_ztrmdm_new(ddc_A);

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    assert(shape == MAX_SHAPES);

    return parsec_ztrmdm;
}

void
dplasma_ztrmdm_Destruct( parsec_taskpool_t *tp )
{
    parsec_ztrmdm_taskpool_t *obut = (parsec_ztrmdm_taskpool_t *)tp;

    dplasma_data_collection_t * ddc_A = obut->_g_ddescA;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
}

/*
 * Blocking Interface
 */

int dplasma_zhetrf(parsec_context_t *parsec, parsec_tiled_matrix_t *A)
{
    parsec_taskpool_t *parsec_zhetrf/*, *parsec_ztrmdm*/;
    int info = 0, ginfo = 0;

    parsec_zhetrf = dplasma_zhetrf_New(A, &info);
    parsec_context_add_taskpool(parsec, (parsec_taskpool_t *)parsec_zhetrf);
    dplasma_wait_until_completion(parsec);
    dplasma_zhetrf_Destruct(parsec_zhetrf);

    /*
    parsec_ztrmdm = dplasma_ztrmdm_New(A);
    parsec_context_add_taskpool(parsec, (parsec_taskpool_t *)parsec_ztrmdm);
    dplasma_wait_until_completion(parsec);
    dplasma_ztrmdm_Destruct(parsec_ztrmdm);
    */

    /* This covers both cases when we have not compiled with MPI, or we don't need to do the reduce */
    ginfo = info;
#if defined(PARSEC_HAVE_MPI)
    /* If we don't need to reduce, don't do it, this way we don't require MPI to be initialized */
    if( A->super.nodes > 1 )
        MPI_Allreduce( &info, &ginfo, 1, MPI_INT, MPI_MAX, *(MPI_Comm*)dplasma_pcomm);
#endif
    return ginfo;
}
