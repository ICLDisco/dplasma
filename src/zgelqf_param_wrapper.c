/*
 * Copyright (c) 2011-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "parsec/private_mempool.h"

#include "zgelqf_param.h"

#define MAX_SHAPES 5

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zgelqf_param_New - Generates the taskpool that computes the
 * hierarchical LQ factorization of a M-by-N matrix A: A = L * Q.
 *
 * The method used in this algorithm is a hierachical tile LQ algorithm with
 * several level of reduction trees defined by the qrtree structure.
 * Thus it is possible with dplasma_hqr_init() to try different type of tree
 * that fits the machine caracteristics. See dplasma_hqr_init() for further
 * details on what kind of trees are well adapted to your problem.
 *
 * For tiling, MB=200, and IB=32 usually give good results. Super-tiling
 * parameters KP and KQ must be set to 1 for this algorithm.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] qrtree
 *          The structure that describes the trees used to perform the
 *          hierarchical LQ factorization.
 *          See dplasma_hqr_init() or dplasma_systolic_init().
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A to be factorized.
 *          On entry, describes the M-by-N matrix A.
 *          On exit, the elements on and below the diagonal of the array contain
 *          the M-by-min(M,N) lower trapezoidal matrix L (L is lower triangular
 *          if (N >= M); the elements above the diagonal represent the unitary
 *          matrix Q as a product of elementary reflectors stored by tiles.
 *          It cannot be used directly as in Lapack.
 *
 * @param[out] TS
 *          Descriptor of the matrix TS distributed exactly as the A matrix. TS.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * TS.mb - by - A.nt * TS.nb, with TS.nb == A.nb.
 *          On exit, contains auxiliary information computed through TS kernels
 *          at the lowest level and which are required to generate the Q matrix,
 *          and/or solve the problem.
 *
 * @param[out] TT
 *          Descriptor of the matrix TT distributed exactly as the A matrix. TT.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * TT.mb - by - A.nt * TT.nb, with TT.nb == A.nb.
 *          On exit, contains auxiliary information computed through TT kernels
 *          at higher levels and which are required to generate the Q matrix,
 *          and/or solve the problem.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zgelqf_param_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zgelqf_param
 * @sa dplasma_zgelqf_param_Destruct
 * @sa dplasma_cgelqf_param_New
 * @sa dplasma_dgelqf_param_New
 * @sa dplasma_sgelqf_param_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zgelqf_param_New( dplasma_qrtree_t *qrtree,
                          parsec_tiled_matrix_t *A,
                          parsec_tiled_matrix_t *TS,
                          parsec_tiled_matrix_t *TT )
{
    parsec_zgelqf_param_taskpool_t* tp;
    int ib = TS->mb;

    if ( (A->mt != TS->mt) || (A->nt != TS->nt) ) {
        dplasma_error("dplasma_zgelqf_param_New", "TS doesn't have the same number of tiles as A");
        return NULL;
    }
    if ( (A->mt != TT->mt) || (A->nt != TT->nt) ) {
        dplasma_error("dplasma_zgelqf_param_New", "TT doesn't have the same number of tiles as A");
        return NULL;
    }

    dplasma_data_collection_t *ddc_A = dplasma_wrap_gpu_data_collection(A);
    dplasma_data_collection_t *ddc_TS = dplasma_wrap_gpu_data_collection(TS);
    dplasma_data_collection_t *ddc_TT = dplasma_wrap_gpu_data_collection(TT);

    tp = parsec_zgelqf_param_new( ddc_A,
                                  ddc_TS,
                                  ddc_TT,
                                  *qrtree, ib, NULL, NULL);

    tp->_g_cuda_handles_infokey = dplasma_cuda_handles_infokey();
    tp->_g_hip_handles_infokey = dplasma_hip_handles_infokey();
    /* The device scratch of ztsmlq on each stream: WORK (mb x ib). */
    tp->_g_gpu_workspaces_infokey =
        dplasma_gpu_stream_workspaces_register("ZGELQF_PARAM", tp,
                                               (size_t)A->mb * ib * sizeof(dplasma_complex64_t));

    tp->_g_p_work = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( tp->_g_p_work, ib * TS->nb * sizeof(dplasma_complex64_t) );

    tp->_g_p_tau = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( tp->_g_p_tau, TS->nb * sizeof(dplasma_complex64_t) );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_LOWER/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_UPPER/*uplo*/, 0/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_TS,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_TT,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    assert(shape == MAX_SHAPES);

    return (parsec_taskpool_t*)tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgelqf_param_Destruct - Free the data structure associated to an
 *  taskpool created with dplasma_zgelqf_param_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgelqf_param_New
 * @sa dplasma_zgelqf_param
 *
 ******************************************************************************/
void
dplasma_zgelqf_param_Destruct( parsec_taskpool_t *tp )
{
    parsec_zgelqf_param_taskpool_t *parsec_zgelqf_param = (parsec_zgelqf_param_taskpool_t *)tp;
    dplasma_data_collection_t *ddc_A = parsec_zgelqf_param->_g_ddescA;
    dplasma_data_collection_t *ddc_TS = parsec_zgelqf_param->_g_ddescTS;
    dplasma_data_collection_t *ddc_TT = parsec_zgelqf_param->_g_ddescTT;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TS, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TT, MAX_SHAPES);

    parsec_private_memory_fini( parsec_zgelqf_param->_g_p_work );
    parsec_private_memory_fini( parsec_zgelqf_param->_g_p_tau  );
    free( parsec_zgelqf_param->_g_p_work );
    free( parsec_zgelqf_param->_g_p_tau  );

    dplasma_gpu_stream_workspaces_unregister(parsec_zgelqf_param->_g_gpu_workspaces_infokey);

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_TS);
    dplasma_unwrap_data_collection(ddc_TT);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zgelqf_param - Computes the hierarchical LQ factorization of a M-by-N
 * matrix A: A = L * Q.
 *
 * The method used in this algorithm is a parameterized tiled LQ algorithm with
 * several level of reduction trees defined by the qrtree structure.
 * Thus it is possible with dplasma_hqr_init() to try different type of tree
 * that fits the machine caracteristics. See dplasma_hqr_init() for further
 * details on what kind of trees are well adapted to your problem.
 *
 * For tiling, MB=200, and IB=32 usually give good results. Super-tiling
 * parameters KP and KQ must be set to 1 for this algorithm.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] qrtree
 *          The structure that describes the trees used to perform the
 *          hierarchical LQ factorization.
 *          See dplasma_hqr_init() or dplasma_systolic_init().
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A to be factorized.
 *          On entry, describes the M-by-N matrix A.
 *          On exit, the elements on and below the diagonal of the array contain
 *          the M-by-min(M,N) lower trapezoidal matrix L (L is lower triangular
 *          if (N >= M); the elements above the diagonal represent the unitary
 *          matrix Q as a product of elementary reflectors stored by tiles.
 *          It cannot be used directly as in Lapack.
 *
 * @param[out] TS
 *          Descriptor of the matrix TS distributed exactly as the A matrix. TS.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * TS.mb - by - A.nt * TS.nb, with TS.nb == A.nb.
 *          On exit, contains auxiliary information computed through TS kernels
 *          at the lowest level and which are required to generate the Q matrix,
 *          and/or solve the problem.
 *
 * @param[out] TT
 *          Descriptor of the matrix TT distributed exactly as the A matrix. TT.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * TT.mb - by - A.nt * TT.nb, with TT.nb == A.nb.
 *          On exit, contains auxiliary information computed through TT kernels
 *          at higher levels and which are required to generate the Q matrix,
 *          and/or solve the problem.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgelqf_param_New
 * @sa dplasma_zgelqf_param_Destruct
 * @sa dplasma_cgelqf_param
 * @sa dplasma_dgelqf_param
 * @sa dplasma_sgelqf_param
 *
 ******************************************************************************/
int
dplasma_zgelqf_param( parsec_context_t *parsec,
                      dplasma_qrtree_t *qrtree,
                      parsec_tiled_matrix_t *A,
                      parsec_tiled_matrix_t *TS,
                      parsec_tiled_matrix_t *TT)
{
    parsec_taskpool_t *parsec_zgelqf_param = NULL;

    if ( (A->mt != TS->mt) || (A->nt != TS->nt) ) {
        dplasma_error("dplasma_zgelqf_param", "TS doesn't have the same number of tiles as A");
        return -4;
    }
    if ( (A->mt != TT->mt) || (A->nt != TT->nt) ) {
        dplasma_error("dplasma_zgelqf_param", "TT doesn't have the same number of tiles as A");
        return -5;
    }

    parsec_zgelqf_param = dplasma_zgelqf_param_New(qrtree, A, TS, TT);

    if (parsec_zgelqf_param != NULL) {
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_zgelqf_param);
        dplasma_wait_until_completion(parsec);
        dplasma_zgelqf_param_Destruct( parsec_zgelqf_param );
        return 0;
    }
    else
        return -101;
}

