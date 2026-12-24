/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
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

#include "zunmlq_param_LN.h"
#include "zunmlq_param_LC.h"
#include "zunmlq_param_RN.h"
#include "zunmlq_param_RC.h"

#define MAX_SHAPES 6

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmlq_param_New - Generates the parsec taskpool that overwrites the
 *  general M-by-N matrix C with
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
 *  as returned by dplasma_zgelqf_param(). Q is of order M if side = dplasmaLeft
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
 * @param[in] qrtree
 *          The structure that describes the trees used to perform the
 *          hierarchical QR factorization.
 *          See dplasma_hqr_init() or dplasma_systolic_init().
 *
 * @param[in] A
 *          Descriptor of the matrix A of size M-by-K factorized with the
 *          dplasma_zgelqf_param_New() routine.
 *          On entry, the i-th row must contain the vector which defines the
 *          elementary reflector H(i), for i = 1,2,...,k, as returned by
 *          dplasma_zgelqf_param_New_New() in the first k rows of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] TS
 *          Descriptor of the matrix TS distributed exactly as the A
 *          matrix. TS.mb defines the IB parameter of tile LQ algorithm. This
 *          matrix must be of size A.mt * TS.mb - by - A.nt * TS.nb, with TS.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgelqf_param_New().
 *
 * @param[in] TT
 *          Descriptor of the matrix TT distributed exactly as the A
 *          matrix. TT.mb defines the IB parameter of tile LQ algorithm. This
 *          matrix must be of size A.mt * TT.mb - by - A.nt * TT.nb, with TT.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgelqf_param_New().
 *
 * @param[in,out] C
 *          Descriptor of the M-by-N matrix C.
 *          On exit, the matrix C is overwritten by the result.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zunmlq_param_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmlq_param_Destruct
 * @sa dplasma_zunmlq_param
 * @sa dplasma_cunmlq_param_New
 * @sa dplasma_dormlq_param_New
 * @sa dplasma_sormlq_param_New
 * @sa dplasma_zgelqf_param_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zunmlq_param_New( dplasma_enum_t side, dplasma_enum_t trans,
                          dplasma_qrtree_t *qrtree,
                          parsec_tiled_matrix_t *A,
                          parsec_tiled_matrix_t *TS,
                          parsec_tiled_matrix_t *TT,
                          parsec_tiled_matrix_t *C)
{
    parsec_taskpool_t* tp = NULL;
    int An, ib = TS->mb;

    /* if ( !dplasma_check_desc(A) ) { */
    /*     dplasma_error("dplasma_zunmlq_param_New", "illegal A descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(T) ) { */
    /*     dplasma_error("dplasma_zunmlq_param_New", "illegal T descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(C) ) { */
    /*     dplasma_error("dplasma_zunmlq_param_New", "illegal C descriptor"); */
    /*     return NULL; */
    /* } */
    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmlq_param_New", "illegal value of side");
        return NULL;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmlq_param_New", "illegal value of trans");
        return NULL;
    }

    if ( side == dplasmaLeft ) {
        An = C->m;
    } else {
        An = C->n;
    }

    if ( A->m > An ) {
        dplasma_error("dplasma_zunmlq_param_New", "illegal value of A->m");
        return NULL;
    }
    if ( A->n != An ) {
        dplasma_error("dplasma_zunmlq_param_New", "illegal value of A->n");
        return NULL;
    }
    if ( (TS->nt != A->nt) || (TS->mt != A->mt) ) {
        dplasma_error("dplasma_zunmlq_param_New", "illegal size of TS (TS should have as many tiles as A)");
        return NULL;
    }
    if ( (TT->nt != A->nt) || (TT->mt != A->mt) ) {
        dplasma_error("dplasma_zunmlq_param_New", "illegal size of TT (TT should have as many tiles as A)");
        return NULL;
    }

    dplasma_data_collection_t *ddc_A = dplasma_wrap_gpu_data_collection(A);
    dplasma_data_collection_t *ddc_C = dplasma_wrap_gpu_data_collection(C);
    dplasma_data_collection_t *ddc_TS = dplasma_wrap_gpu_data_collection(TS);
    dplasma_data_collection_t *ddc_TT = dplasma_wrap_gpu_data_collection(TT);

    if ( side == dplasmaLeft ) {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmlq_param_LN_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmlq_param_LC_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        }
    } else {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmlq_param_RN_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmlq_param_RC_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        }
    }

    ((parsec_zunmlq_param_LC_taskpool_t*)tp)->_g_cuda_handles_infokey = dplasma_cuda_handles_infokey();
    ((parsec_zunmlq_param_LC_taskpool_t*)tp)->_g_hip_handles_infokey = dplasma_hip_handles_infokey();
    /* The device scratch of ztsmlq on each stream: WORK (ib x nb) and
     * WORKC (mb x ib) on the Left, WORK (mb x ib) on the Right. */
    ((parsec_zunmlq_param_LC_taskpool_t*)tp)->_g_gpu_workspaces_infokey =
        dplasma_gpu_stream_workspaces_register("ZUNMLQ_PARAM", tp,
                                               2 * (size_t)dplasma_imax(C->mb, C->nb) * ib * sizeof(dplasma_complex64_t));

    ((parsec_zunmlq_param_LC_taskpool_t*)tp)->_g_p_work = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( ((parsec_zunmlq_param_LC_taskpool_t*)tp)->_g_p_work, ib * TS->nb * sizeof(dplasma_complex64_t) );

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

    dplasma_setup_adtt_all_loc( ddc_C,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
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

    return tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmlq_param_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zunmlq_param_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmlq_param_New
 * @sa dplasma_zunmlq_param
 *
 ******************************************************************************/
void
dplasma_zunmlq_param_Destruct( parsec_taskpool_t *tp )
{
    parsec_zunmlq_param_LC_taskpool_t *parsec_zunmlq_param = (parsec_zunmlq_param_LC_taskpool_t *)tp;
    dplasma_data_collection_t *ddc_A = parsec_zunmlq_param->_g_ddescA;
    dplasma_data_collection_t *ddc_C = parsec_zunmlq_param->_g_ddescB;
    dplasma_data_collection_t *ddc_TS = parsec_zunmlq_param->_g_ddescTS;
    dplasma_data_collection_t *ddc_TT = parsec_zunmlq_param->_g_ddescTT;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_C, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TS, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TT, MAX_SHAPES);

    parsec_private_memory_fini( parsec_zunmlq_param->_g_p_work );
    free( parsec_zunmlq_param->_g_p_work );

    dplasma_gpu_stream_workspaces_unregister(parsec_zunmlq_param->_g_gpu_workspaces_infokey);

    parsec_taskpool_free(tp);

    dplasma_unwrap_data_collection(ddc_A);
    dplasma_unwrap_data_collection(ddc_C);
    dplasma_unwrap_data_collection(ddc_TS);
    dplasma_unwrap_data_collection(ddc_TT);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmlq_param - Generates the parsec taskpool that overwrites the general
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
 *  as returned by dplasma_zgelqf_param(). Q is of order M if side = dplasmaLeft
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
 * @param[in] qrtree
 *          The structure that describes the trees used to perform the
 *          hierarchical QR factorization.
 *          See dplasma_hqr_init() or dplasma_systolic_init().
 *
 * @param[in] qrtree
 *          The structure that describes the trees used to perform the
 *          hierarchical QR factorization.
 *          See dplasma_hqr_init() or dplasma_systolic_init().
 *
 * @param[in] A
 *          Descriptor of the matrix A of size M-by-K factorized with the
 *          dplasma_zgelqf_New() routine.
 *          On entry, the i-th row must contain the vector which
 *          defines the elementary reflector H(i), for i = 1,2,...,k, as
 *          returned by dplasma_zgelqf_New() in the first k rows of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] TS
 *          Descriptor of the matrix TS distributed exactly as the A
 *          matrix. TS.mb defines the IB parameter of tile LQ algorithm. This
 *          matrix must be of size A.mt * TS.mb - by - A.nt * TS.nb, with TS.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgelqf_param_New().
 *
 * @param[in] TT
 *          Descriptor of the matrix TT distributed exactly as the A
 *          matrix. TT.mb defines the IB parameter of tile LQ algorithm. This
 *          matrix must be of size A.mt * TT.mb - by - A.nt * TT.nb, with TT.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgelqf_param_New().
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
 * @sa dplasma_zunmlq_param_New
 * @sa dplasma_zunmlq_param_Destruct
 * @sa dplasma_cunmlq_param
 * @sa dplasma_dormlq_param
 * @sa dplasma_sormlq_param
 * @sa dplasma_zgelqf_param
 *
 ******************************************************************************/
int
dplasma_zunmlq_param( parsec_context_t *parsec,
                      dplasma_enum_t side, dplasma_enum_t trans,
                      dplasma_qrtree_t    *qrtree,
                      parsec_tiled_matrix_t *A,
                      parsec_tiled_matrix_t *TS,
                      parsec_tiled_matrix_t *TT,
                      parsec_tiled_matrix_t *C )
{
    parsec_taskpool_t *parsec_zunmlq_param = NULL;
    int An;

    if (parsec == NULL) {
        dplasma_error("dplasma_zunmlq_param", "dplasma not initialized");
        return -1;
    }

    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmlq_param", "illegal value of side");
        return -1;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmlq_param", "illegal value of trans");
        return -2;
    }

    if ( side == dplasmaLeft ) {
        An = C->m;
    } else {
        An = C->n;
    }
    if ( A->n != An ) {
        dplasma_error("dplasma_zunmlq_param", "illegal value of A->n");
        return -3;
    }
    if ( A->m > An ) {
        dplasma_error("dplasma_zunmlq_param", "illegal value of A->m");
        return -5;
    }
    if ( (TS->nt != A->nt) || (TS->mt != A->mt) ) {
        dplasma_error("dplasma_zunmlq_param", "illegal size of TS (TS should have as many tiles as A)");
        return -20;
    }
    if ( (TT->nt != A->nt) || (TT->mt != A->mt) ) {
        dplasma_error("dplasma_zunmlq_param", "illegal size of TT (TT should have as many tiles as A)");
        return -20;
    }

    if (dplasma_imin(C->m, dplasma_imin(C->n, A->m)) == 0)
        return 0;

    parsec_zunmlq_param = dplasma_zunmlq_param_New(side, trans, qrtree, A, TS, TT, C);

    if ( parsec_zunmlq_param != NULL ){
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_zunmlq_param);
        dplasma_wait_until_completion(parsec);
        dplasma_zunmlq_param_Destruct( parsec_zunmlq_param );
    }

    return 0;
}
