/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 *
 * @precisions normal z -> s d c
 *
 */


#include <string.h>
#include "dplasma.h"
#include "dplasmaaux.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "cores/core_blas.h"

#include "parsec/private_mempool.h"

#include "dplasma_zkernels.h"
#include "dplasmajdf_lapack_dtt.h"
#include "ztrsmpl_qrf.h"

/* The flow A of the GPU incarnations comes from A, the others from B */
static dplasma_data_collection_t *
ztrsmpl_qrf_lapack_collection(const parsec_task_t *task, const parsec_flow_t *flow)
{
    const parsec_ztrsmpl_qrf_taskpool_t *tp = (const parsec_ztrsmpl_qrf_taskpool_t*)task->taskpool;
    return (0 == strcmp(flow->name, "A")) ? tp->_g_ddescA : tp->_g_ddescB;
}
DPLASMA_LAPACK_STAGE_FUNCTIONS(ztrsmpl_qrf, ztrsmpl_qrf_lapack_collection)

static const dplasma_incarnation_t ztrsmpl_qrf_incarnations[] = {
    DPLASMA_LAPACK_INCARNATIONS("zgemm", dplasma_zgemm, ztrsmpl_qrf)
};

/* Number of shapes registered below; must match the A_SHAPE ... B_SHAPE
 * defines in ztrsmpl_qrf.jdf */
#define MAX_SHAPES 7

parsec_taskpool_t*
dplasma_ztrsmpl_qrf_New( dplasma_qrtree_t *qrtree,
                         parsec_tiled_matrix_t *A,
                         parsec_tiled_matrix_t *IPIV,
                         parsec_tiled_matrix_t *B,
                         parsec_tiled_matrix_t *TS,
                         parsec_tiled_matrix_t *TT,
                         int *lu_tab )
{
    parsec_ztrsmpl_qrf_taskpool_t* tp;
    int ib = TS->mb;

    /*
     * TODO: We consider ib is T->mb but can be incorrect for some tricks with GPU,
     * it should be passed as a parameter as in getrf
     */

    dplasma_data_collection_t * ddc_A    = dplasma_wrap_data_collection(A);
    dplasma_data_collection_t * ddc_IPIV = dplasma_wrap_data_collection(IPIV);
    dplasma_data_collection_t * ddc_TS   = dplasma_wrap_data_collection(TS);
    dplasma_data_collection_t * ddc_TT   = dplasma_wrap_data_collection(TT);
    dplasma_data_collection_t * ddc_B    = dplasma_wrap_data_collection(B);

    tp = parsec_ztrsmpl_qrf_new( ddc_A,
                                 ddc_IPIV,
                                 ddc_TS,
                                 ddc_TT,
                                 ddc_B,
                                 lu_tab,
                                 *qrtree, ib,
                                 NULL, NULL);

    tp->_g_p_work = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( tp->_g_p_work, ib * TS->nb * sizeof(dplasma_complex64_t) );

    tp->_g_p_tau = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( tp->_g_p_tau, TS->nb * sizeof(dplasma_complex64_t) );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_LOWER/*uplo*/, 0/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_UPPER/*uplo*/, 1/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_IPIV,
                                parsec_datatype_int_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_TS,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_TT,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    dplasma_setup_adtt_all_loc( ddc_B,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag*/,
                                &shape);
    assert(shape == MAX_SHAPES);

    if( PARSEC_SUCCESS != dplasma_add_incarnations((parsec_taskpool_t*)tp, ztrsmpl_qrf_incarnations,
                                                   DPLASMA_NB_INCARNATIONS(ztrsmpl_qrf_incarnations)) ) {
        dplasma_error("dplasma_ztrsmpl_qrf_New", "the runtime refused an incarnation");
        dplasma_ztrsmpl_qrf_Destruct((parsec_taskpool_t*)tp);
        return NULL;
    }

    return (parsec_taskpool_t*)tp;
}

void
dplasma_ztrsmpl_qrf_Destruct( parsec_taskpool_t *tp )
{
    parsec_ztrsmpl_qrf_taskpool_t *parsec_ztrsmpl_qrf = (parsec_ztrsmpl_qrf_taskpool_t *)tp;

    dplasma_data_collection_t * ddc_A    = parsec_ztrsmpl_qrf->_g_ddescA;
    dplasma_data_collection_t * ddc_IPIV = parsec_ztrsmpl_qrf->_g_ddescIPIV;
    dplasma_data_collection_t * ddc_TS   = parsec_ztrsmpl_qrf->_g_ddescTS;
    dplasma_data_collection_t * ddc_TT   = parsec_ztrsmpl_qrf->_g_ddescTT;
    dplasma_data_collection_t * ddc_B    = parsec_ztrsmpl_qrf->_g_ddescB;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_IPIV, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TS, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TT, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_B, MAX_SHAPES);

    parsec_private_memory_fini( parsec_ztrsmpl_qrf->_g_p_work );
    parsec_private_memory_fini( parsec_ztrsmpl_qrf->_g_p_tau  );

    free( parsec_ztrsmpl_qrf->_g_p_work );
    free( parsec_ztrsmpl_qrf->_g_p_tau  );

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_IPIV);
    dplasma_unwrap_data_collection(ddc_TS);
    dplasma_unwrap_data_collection(ddc_TT);
    dplasma_unwrap_data_collection(ddc_B);
}

int
dplasma_ztrsmpl_qrf( parsec_context_t *parsec,
                     dplasma_qrtree_t *qrtree,
                     parsec_tiled_matrix_t *A,
                     parsec_tiled_matrix_t *IPIV,
                     parsec_tiled_matrix_t *B,
                     parsec_tiled_matrix_t *TS,
                     parsec_tiled_matrix_t *TT,
                     int *lu_tab)
{
    parsec_taskpool_t *parsec_ztrsmpl_qrf = NULL;

    parsec_ztrsmpl_qrf = dplasma_ztrsmpl_qrf_New(qrtree, A, IPIV, B, TS, TT, lu_tab);

    parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_ztrsmpl_qrf);
    dplasma_wait_until_completion(parsec);

    dplasma_ztrsmpl_qrf_Destruct( parsec_ztrsmpl_qrf );
    return 0;
}

