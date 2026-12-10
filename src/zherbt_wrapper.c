/*
 * Copyright (c) 2011-2022 The University of Tennessee and The University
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

#include "parsec/private_mempool.h"

#include "zherbt_L.h"
#include "zherbt_U.h"

/* Number of shapes registered below; must match the *_SHAPE defines of
 * zherbt_L.jdf and zherbt_U.jdf */
#define MAX_SHAPES 2

parsec_taskpool_t *
dplasma_zherbt_New( dplasma_enum_t uplo, int IB,
                    parsec_tiled_matrix_t *A,
                    parsec_tiled_matrix_t *T)
{
    parsec_taskpool_t *tp = NULL;
    parsec_memory_pool_t *pool[4];
    dplasma_data_collection_t * ddc_A, * ddc_T;
    int shape = 0;

    if( (dplasmaLower != uplo) && (dplasmaUpper != uplo) ) {
        dplasma_error("dplasma_zherbt_New", "illegal value of uplo");
        return NULL;
    }

    pool[0] = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));  /* tau */
    parsec_private_memory_init( pool[0], (sizeof(dplasma_complex64_t)*T->nb) );

    pool[1] = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));  /* work */
    parsec_private_memory_init( pool[1], (sizeof(dplasma_complex64_t)*T->nb*IB) );

    pool[2] = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));  /* work for HERFB1 */
    parsec_private_memory_init( pool[2], (sizeof(dplasma_complex64_t)*T->nb*2 *T->nb) );

    pool[3] = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));  /* work for the TSMQRLR */
    parsec_private_memory_init( pool[3], (sizeof(dplasma_complex64_t)*T->nb*4 *T->nb) );

    ddc_A = dplasma_wrap_data_collection(A);
    ddc_T = dplasma_wrap_data_collection(T);

    if( dplasmaLower == uplo ) {
        tp = (parsec_taskpool_t*)parsec_zherbt_L_new(uplo, IB, ddc_A, ddc_T,
                                                     pool[3], pool[2], pool[1], pool[0]);
    }
    else {
        tp = (parsec_taskpool_t*)parsec_zherbt_U_new(uplo, IB, ddc_A, ddc_T,
                                                     pool[3], pool[2], pool[1], pool[0]);
    }

    /* The shapes must follow the order of the *_SHAPE defines of the JDFs */
    dplasma_setup_adtt_all_loc( ddc_A, parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/, &shape );
    dplasma_setup_adtt_all_loc( ddc_T, parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/, &shape );
    assert(shape == MAX_SHAPES);

    return tp;
}

void dplasma_zherbt_Destruct( parsec_taskpool_t *tp )
{
    /* Both taskpools have the same set of globals, thus the same layout */
    parsec_zherbt_L_taskpool_t *tp_L = (parsec_zherbt_L_taskpool_t *)tp;
    parsec_zherbt_U_taskpool_t *tp_U = (parsec_zherbt_U_taskpool_t *)tp;
    dplasma_data_collection_t * ddc_A, * ddc_T;
    parsec_memory_pool_t *pool[4];

    if( dplasmaLower == tp_L->_g_uplo ) {
        ddc_A = tp_L->_g_ddescA;
        ddc_T = tp_L->_g_ddescT;
        pool[0] = tp_L->_g_pool_0; pool[1] = tp_L->_g_pool_1;
        pool[2] = tp_L->_g_pool_2; pool[3] = tp_L->_g_pool_3;
    }
    else {
        ddc_A = tp_U->_g_ddescA;
        ddc_T = tp_U->_g_ddescT;
        pool[0] = tp_U->_g_pool_0; pool[1] = tp_U->_g_pool_1;
        pool[2] = tp_U->_g_pool_2; pool[3] = tp_U->_g_pool_3;
    }

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_T, MAX_SHAPES);

    for( int i = 0; i < 4; i++ ) {
        dplasma_private_memory_fini( pool[i] );
        free( pool[i] );
    }

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_T);
}
