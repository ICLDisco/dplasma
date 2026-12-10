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

/* Number of shapes registered below; must match the *_SHAPE defines of
 * zherbt_L.jdf */
#define MAX_SHAPES 2

parsec_taskpool_t *
dplasma_zherbt_New( dplasma_enum_t uplo, int IB,
                    parsec_tiled_matrix_t *A,
                    parsec_tiled_matrix_t *T)
{
    parsec_zherbt_L_taskpool_t *parsec_zherbt = NULL;
    parsec_memory_pool_t *pool[4];

    if( dplasmaLower != uplo ) {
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

    if( dplasmaLower == uplo ) {
        dplasma_data_collection_t * ddc_A = dplasma_wrap_data_collection(A);
        dplasma_data_collection_t * ddc_T = dplasma_wrap_data_collection(T);
        int shape = 0;

        parsec_zherbt = parsec_zherbt_L_new(uplo, IB,
                                          ddc_A,
                                          ddc_T,
                                          pool[3], pool[2], pool[1], pool[0]);

        dplasma_setup_adtt_all_loc( ddc_A, parsec_datatype_double_complex_t,
                                    PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/, &shape );
        dplasma_setup_adtt_all_loc( ddc_T, parsec_datatype_double_complex_t,
                                    PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/, &shape );
        assert(shape == MAX_SHAPES);
    }

    return (parsec_taskpool_t*)parsec_zherbt;
}

void dplasma_zherbt_Destruct( parsec_taskpool_t *tp )
{
    parsec_zherbt_L_taskpool_t *parsec_zherbt = (parsec_zherbt_L_taskpool_t *)tp;

    if( dplasmaLower == parsec_zherbt->_g_uplo ) {

        dplasma_data_collection_t * ddc_A = parsec_zherbt->_g_ddescA;
        dplasma_data_collection_t * ddc_T = parsec_zherbt->_g_ddescT;

        dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
        dplasma_clean_adtt_all_loc(ddc_T, MAX_SHAPES);

        parsec_private_memory_fini( parsec_zherbt->_g_pool_0 );
        free( parsec_zherbt->_g_pool_0 );
        parsec_private_memory_fini( parsec_zherbt->_g_pool_1 );
        free( parsec_zherbt->_g_pool_1 );
        parsec_private_memory_fini( parsec_zherbt->_g_pool_2 );
        free( parsec_zherbt->_g_pool_2 );
        parsec_private_memory_fini( parsec_zherbt->_g_pool_3 );
        free( parsec_zherbt->_g_pool_3 );

        parsec_taskpool_free(tp);

        dplasma_unwrap_data_collection(ddc_A);
        dplasma_unwrap_data_collection(ddc_T);
    }
}
