/*
 * Copyright (c) 2011-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "parsec/private_mempool.h"

#include "zgelqf.h"

#define MAX_SHAPES 4

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zgelqf_New - Generates the taskpool that computes the LQ factorization
 * a complex M-by-N matrix A: A = L * Q.
 *
 * The method used in this algorithm is a tile LQ algorithm with a flat
 * reduction tree. It is recommended to use the super tiling parameter (KQ) to
 * improve the performance of the factorization.
 * A high KQ parameter reduces the communication volume, but also deteriorates
 * the load balancing if too important. A small one increases the communication
 * volume, but improves load balancing.
 * A good KQ value should provide enough work to all available cores on one
 * node. It is then recommended to set it to 4 when creating the matrix
 * descriptor.
 * For tiling, MB=200, and IB=32 usually give good results.
 *
 * This variant is good for square large problems.
 * For other problems, see:
 *   - dplasma_zgelqf_param_New() parameterized with trees for tall and skinny
 *     matrices
 *   - dplasma_zgelqf_param_New() parameterized with systolic tree if
 *     computation load per node is very low.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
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
 * @param[out] T
 *          Descriptor of the matrix T distributed exactly as the A matrix. T.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * T.mb - by - A.nt * T.nb, with T.nb == A.nb.
 *          On exit, contains auxiliary information required to compute the Q
 *          matrix, and/or solve the problem.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zgelqf_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zgelqf
 * @sa dplasma_zgelqf_Destruct
 * @sa dplasma_cgelqf_New
 * @sa dplasma_dgelqf_New
 * @sa dplasma_sgelqf_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zgelqf_New( parsec_tiled_matrix_t *A,
                    parsec_tiled_matrix_t *T )
{
    parsec_zgelqf_taskpool_t* tp;
    int ib = T->mb;

    dplasma_data_collection_t *ddc_A = dplasma_wrap_gpu_data_collection(A);
    dplasma_data_collection_t *ddc_T = dplasma_wrap_gpu_data_collection(T);

    tp = parsec_zgelqf_new( ddc_A,
                            ddc_T,
                            ib, NULL, NULL );

    tp->_g_cuda_handles_infokey = dplasma_cuda_handles_infokey();
    tp->_g_hip_handles_infokey = dplasma_hip_handles_infokey();
    /* The device scratch of ztsmlq on each stream: WORK (mb x ib). */
    tp->_g_gpu_workspaces_infokey =
        dplasma_gpu_stream_workspaces_register("ZGELQF", tp,
                                               (size_t)A->mb * ib * sizeof(dplasma_complex64_t));

    tp->_g_p_tau = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( tp->_g_p_tau, T->nb * sizeof(dplasma_complex64_t) );

    tp->_g_p_work = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( tp->_g_p_work, ib * T->nb * sizeof(dplasma_complex64_t) );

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

    dplasma_setup_adtt_all_loc( ddc_T,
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
 *  dplasma_zgelqf_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zgelqf_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgelqf_New
 * @sa dplasma_zgelqf
 *
 ******************************************************************************/
void
dplasma_zgelqf_Destruct( parsec_taskpool_t *tp )
{
    parsec_zgelqf_taskpool_t *parsec_zgelqf = (parsec_zgelqf_taskpool_t *)tp;
    dplasma_data_collection_t *ddc_A = parsec_zgelqf->_g_ddescA;
    dplasma_data_collection_t *ddc_T = parsec_zgelqf->_g_ddescT;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_T, MAX_SHAPES);

    parsec_private_memory_fini( parsec_zgelqf->_g_p_work );
    parsec_private_memory_fini( parsec_zgelqf->_g_p_tau  );
    free( parsec_zgelqf->_g_p_work );
    free( parsec_zgelqf->_g_p_tau  );

    dplasma_gpu_stream_workspaces_unregister(parsec_zgelqf->_g_gpu_workspaces_infokey);

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_T);
}


/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zgelqf - Computes the LQ factorization a M-by-N matrix A:
 * A = L * Q.
 *
 * The method used in this algorithm is a tile LQ algorithm with a flat
 * reduction tree. It is recommended to use the super tiling parameter (KQ) to
 * improve the performance of the factorization.
 * A high KQ parameter reduces the communication volume, but also deteriorates
 * the load balancing if too important. A small one increases the communication
 * volume, but improves load balancing.
 * A good KQ value should provide enough work to all available cores on one
 * node. It is then recommended to set it to 4 when creating the matrix
 * descriptor.
 *
 * This variant is good for square large problems.
 * For other problems, see:
 *   - dplasma_zgelqf_param() parameterized with trees for tall and skinny
 *     matrices
 *   - dplasma_zgelqf_param() parameterized with systolic tree if computation
 *     load per node is very low.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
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
 * @param[out] T
 *          Descriptor of the matrix T distributed exactly as the A matrix. T.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * T.mb - by - A.nt * T.nb, with T.nb == A.nb.
 *          On exit, contains auxiliary information required to compute the Q
 *          matrix, and/or solve the problem.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgelqf_New
 * @sa dplasma_zgelqf_Destruct
 * @sa dplasma_cgelqf
 * @sa dplasma_dgelqf
 * @sa dplasma_sgelqf
 *
 ******************************************************************************/
int
dplasma_zgelqf( parsec_context_t *parsec,
                parsec_tiled_matrix_t *A,
                parsec_tiled_matrix_t *T )
{
    parsec_taskpool_t *parsec_zgelqf = NULL;

    if ( (A->mt != T->mt) || (A->nt != T->nt) ) {
        dplasma_error("dplasma_zgelqf", "T doesn't have the same number of tiles as A");
        return -101;
    }

    parsec_zgelqf = dplasma_zgelqf_New(A, T);

    if ( parsec_zgelqf != NULL ) {
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_zgelqf);
        dplasma_wait_until_completion(parsec);
        dplasma_zgelqf_Destruct( parsec_zgelqf );
    }

    return 0;
}
