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

#include "zunmlq_LN.h"
#include "zunmlq_LC.h"
#include "zunmlq_RN.h"
#include "zunmlq_RC.h"

#define MAX_SHAPES 4

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmlq_New - Generates the parsec taskpool that overwrites the general
 *  M-by-N matrix C with
 *
 *                  SIDE = 'L'     SIDE = 'R'
 *  TRANS = 'N':      Q * C          C * Q
 *  TRANS = 'C':      Q**H * C       C * Q**H
 *
 *  where Q is a unitary matrix defined as the product of k elementary
 *  reflectors
 *
 *        Q = H(1) H(2) . . . H(k)
 *
 *  as returned by dplasma_zgelqf(). Q is of order M if side = dplasmaLeft
 *  and of order N if side = dplasmaRight.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] side
 *          @arg dplasmaLeft:  apply Q or Q**H from the left;
 *          @arg dplasmaRight: apply Q or Q**H from the right.
 *
 * @param[in] trans
 *          @arg dplasmaNoTrans:   no transpose, apply Q;
 *          @arg dplasmaConjTrans: conjugate transpose, apply Q**H.
 *
 * @param[in] A
 *          Descriptor of the matrix A of size K-by-M factorized with the
 *          dplasma_zgelqf_New() routine.
 *          On entry, the i-th row must contain the vector which
 *          defines the elementary reflector H(i), for i = 1,2,...,k, as
 *          returned by dplasma_zgelqf_New() in the first k rows of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] T
 *          Descriptor of the matrix T distributed exactly as the A matrix. T.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * T.mb - by - A.nt * T.nb, with T.nb == A.nb.
 *          This matrix is initialized during the call to dplasma_zgelqf_New().
 *
 * @param[in,out] C
 *          Descriptor of the M-by-N matrix C.
 *          On exit, the matrix C is overwritten by the result.
 *
 *******************************************************************************
 *
 * @return
 *          \retval The parsec taskpool which describes the operation to perform
 *                  NULL if one of the parameter is incorrect
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmlq_Destruct
 * @sa dplasma_zunmlq
 * @sa dplasma_cunmlq_New
 * @sa dplasma_dormlq_New
 * @sa dplasma_sormlq_New
 * @sa dplasma_zgelqf_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zunmlq_New( dplasma_enum_t side, dplasma_enum_t trans,
                    parsec_tiled_matrix_t *A,
                    parsec_tiled_matrix_t *T,
                    parsec_tiled_matrix_t *C )
{
    parsec_taskpool_t* tp;
    int An, ib = T->mb;

    /* if ( !dplasma_check_desc(A) ) { */
    /*     dplasma_error("dplasma_zunmlq_New", "illegal A descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(T) ) { */
    /*     dplasma_error("dplasma_zunmlq_New", "illegal T descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(C) ) { */
    /*     dplasma_error("dplasma_zunmlq_New", "illegal C descriptor"); */
    /*     return NULL; */
    /* } */
    if ( side == dplasmaLeft ) {
        An = C->m;
    } else {
        An = C->n;
    }
    if ( A->n != An ) {
        dplasma_error("dplasma_zunmlq_New", "illegal value of A->n");
        return NULL;
    }
    if ( A->m > An ) {
        dplasma_error("dplasma_zunmlq_New", "illegal value of A->m");
        return NULL;
    }
    if ( (T->nt != A->nt) || (T->mt != A->mt) ) {
        dplasma_error("dplasma_zunmlq_New", "illegal size of T (T should have as many tiles as A)");
        return NULL;
    }

    dplasma_data_collection_t *ddc_A = dplasma_wrap_gpu_data_collection(A);
    dplasma_data_collection_t *ddc_C = dplasma_wrap_gpu_data_collection(C);
    dplasma_data_collection_t *ddc_T = dplasma_wrap_gpu_data_collection(T);

    if ( side == dplasmaLeft ) {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmlq_LN_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmlq_LC_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        }
    } else {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmlq_RN_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmlq_RC_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        }
    }

    ((parsec_zunmlq_LC_taskpool_t*)tp)->_g_cuda_handles_infokey = dplasma_cuda_handles_infokey();
    ((parsec_zunmlq_LC_taskpool_t*)tp)->_g_hip_handles_infokey = dplasma_hip_handles_infokey();
    /* The device scratch of ztsmlq on each stream: WORK (ib x nb) and
     * WORKC (mb x ib) on the Left, WORK (mb x ib) on the Right. */
    ((parsec_zunmlq_LC_taskpool_t*)tp)->_g_gpu_workspaces_infokey =
        dplasma_gpu_stream_workspaces_register("ZUNMLQ", tp,
                                               2 * (size_t)dplasma_imax(C->mb, C->nb) * ib * sizeof(dplasma_complex64_t));

    ((parsec_zunmlq_LC_taskpool_t*)tp)->_g_pool_0 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( ((parsec_zunmlq_LC_taskpool_t*)tp)->_g_pool_0, ib * T->nb * sizeof(dplasma_complex64_t) );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_UPPER/*uplo*/, 0/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_C,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_T,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    assert(shape == MAX_SHAPES);

    return tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmlq_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zunmlq_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmlq_New
 * @sa dplasma_zunmlq
 *
 ******************************************************************************/
void
dplasma_zunmlq_Destruct( parsec_taskpool_t *tp )
{
    parsec_zunmlq_LC_taskpool_t *parsec_zunmlq = (parsec_zunmlq_LC_taskpool_t *)tp;
    dplasma_data_collection_t *ddc_A = parsec_zunmlq->_g_ddescA;
    dplasma_data_collection_t *ddc_C = parsec_zunmlq->_g_ddescB;
    dplasma_data_collection_t *ddc_T = parsec_zunmlq->_g_ddescT;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_C, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_T, MAX_SHAPES);

    parsec_private_memory_fini( parsec_zunmlq->_g_pool_0 );
    free( parsec_zunmlq->_g_pool_0 );

    dplasma_gpu_stream_workspaces_unregister(parsec_zunmlq->_g_gpu_workspaces_infokey);

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_C);
    dplasma_unwrap_data_collection(ddc_T);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmlq_New - Overwrites the general M-by-N matrix C with
 *
 *                  SIDE = 'L'     SIDE = 'R'
 *  TRANS = 'N':      Q * C          C * Q
 *  TRANS = 'C':      Q**H * C       C * Q**H
 *
 *  where Q is a unitary matrix defined as the product of k elementary
 *  reflectors
 *
 *        Q = H(1) H(2) . . . H(k)
 *
 *  as returned by dplasma_zgelqf(). Q is of order M if side = dplasmaLeft
 *  and of order N if side = dplasmaRight.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] side
 *          @arg dplasmaLeft:  apply Q or Q**H from the left;
 *          @arg dplasmaRight: apply Q or Q**H from the right.
 *
 * @param[in] trans
 *          @arg dplasmaNoTrans:   no transpose, apply Q;
 *          @arg dplasmaConjTrans: conjugate transpose, apply Q**H.
 *
 * @param[in] A
 *          Descriptor of the matrix A of size K-by-(N,M) factorized with the
 *          dplasma_zgelqf_New() routine.
 *          On entry, the i-th row must contain the vector which
 *          defines the elementary reflector H(i), for i = 1,2,...,k, as
 *          returned by dplasma_zgelqf_New() in the first k rows of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] T
 *          Descriptor of the matrix T distributed exactly as the A matrix. T.mb
 *          defines the IB parameter of tile LQ algorithm. This matrix must be
 *          of size A.mt * T.mb - by - A.nt * T.nb, with T.nb == A.nb.
 *          This matrix is initialized during the call to dplasma_zgelqf_New().
 *
 * @param[in,out] C
 *          Descriptor of the M-by-N matrix C.
 *          On exit, the matrix C is overwritten by the result.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmlq_Destruct
 * @sa dplasma_zunmlq
 * @sa dplasma_cunmlq_New
 * @sa dplasma_dormlq_New
 * @sa dplasma_sormlq_New
 * @sa dplasma_zgelqf_New
 *
 ******************************************************************************/
int
dplasma_zunmlq( parsec_context_t *parsec,
                dplasma_enum_t side, dplasma_enum_t trans,
                parsec_tiled_matrix_t *A,
                parsec_tiled_matrix_t *T,
                parsec_tiled_matrix_t *C )
{
    parsec_taskpool_t *parsec_zunmlq = NULL;
    int An;

    if (parsec == NULL) {
        dplasma_error("dplasma_zunmlq", "dplasma not initialized");
        return -1;
    }

    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmlq_New", "illegal value of side");
        return -1;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmlq_New", "illegal value of trans");
        return -2;
    }

    if ( side == dplasmaLeft ) {
        An = C->m;
    } else {
        An = C->n;
    }
    if ( A->n != An ) {
        dplasma_error("dplasma_zunmlq_New", "illegal value of A->n");
        return -3;
    }
    if ( A->m > An ) {
        dplasma_error("dplasma_zunmlq_New", "illegal value of A->m");
        return -5;
    }
    if ( (T->nt != A->nt) || (T->mt != A->mt) ) {
        dplasma_error("dplasma_zunmlq_New", "illegal size of T (T should have as many tiles as A)");
        return -20;
    }

    if (dplasma_imin(C->m, dplasma_imin(C->n, A->m)) == 0)
        return 0;

    parsec_zunmlq = dplasma_zunmlq_New(side, trans, A, T, C);

    if ( parsec_zunmlq != NULL ){
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_zunmlq);
        dplasma_wait_until_completion(parsec);
        dplasma_zunmlq_Destruct( parsec_zunmlq );
    }
    return 0;
}
