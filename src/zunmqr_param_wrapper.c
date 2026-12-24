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

#include "zunmqr_param_LN.h"
#include "zunmqr_param_LC.h"
#include "zunmqr_param_RN.h"
#include "zunmqr_param_RC.h"

#define MAX_SHAPES 6

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmqr_param_New - Generates the parsec taskpool that overwrites the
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
 *  as returned by dplasma_zgeqrf_param(). Q is of order M if side = dplasmaLeft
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
 *          dplasma_zgeqrf_param_New() routine.
 *          On entry, the i-th column must contain the vector which defines the
 *          elementary reflector H(i), for i = 1,2,...,k, as returned by
 *          dplasma_zgeqrf_param_New_New() in the first k columns of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] TS
 *          Descriptor of the matrix TS distributed exactly as the A
 *          matrix. TS.mb defines the IB parameter of tile QR algorithm. This
 *          matrix must be of size A.mt * TS.mb - by - A.nt * TS.nb, with TS.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgeqrf_param_New().
 *
 * @param[in] TT
 *          Descriptor of the matrix TT distributed exactly as the A
 *          matrix. TT.mb defines the IB parameter of tile QR algorithm. This
 *          matrix must be of size A.mt * TT.mb - by - A.nt * TT.nb, with TT.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgeqrf_param_New().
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
 *          destroy with dplasma_zunmqr_param_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmqr_param_Destruct
 * @sa dplasma_zunmqr_param
 * @sa dplasma_cunmqr_param_New
 * @sa dplasma_dormqr_param_New
 * @sa dplasma_sormqr_param_New
 * @sa dplasma_zgeqrf_param_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zunmqr_param_New( dplasma_enum_t side, dplasma_enum_t trans,
                          dplasma_qrtree_t *qrtree,
                          parsec_tiled_matrix_t *A,
                          parsec_tiled_matrix_t *TS,
                          parsec_tiled_matrix_t *TT,
                          parsec_tiled_matrix_t *C)
{
    parsec_taskpool_t* tp = NULL;
    int Am, ib = TS->mb;

    /* if ( !dplasma_check_desc(A) ) { */
    /*     dplasma_error("dplasma_zunmqr_param_New", "illegal A descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(T) ) { */
    /*     dplasma_error("dplasma_zunmqr_param_New", "illegal T descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(C) ) { */
    /*     dplasma_error("dplasma_zunmqr_param_New", "illegal C descriptor"); */
    /*     return NULL; */
    /* } */
    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmqr_param_New", "illegal value of side");
        return NULL;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmqr_param_New", "illegal value of trans");
        return NULL;
    }

    if ( side == dplasmaLeft ) {
        Am = C->m;
    } else {
        Am = C->n;
    }

    if ( A->n > Am ) {
        dplasma_error("dplasma_zunmqr_param_New", "illegal value of A->n");
        return NULL;
    }
    if ( A->m != Am ) {
        dplasma_error("dplasma_zunmqr_param_New", "illegal value of A->m");
        return NULL;
    }
    if ( (TS->nt != A->nt) || (TS->mt != A->mt) ) {
        dplasma_error("dplasma_zunmqr_param_New", "illegal size of TS (TS should have as many tiles as A)");
        return NULL;
    }
    if ( (TT->nt != A->nt) || (TT->mt != A->mt) ) {
        dplasma_error("dplasma_zunmqr_param_New", "illegal size of TT (TT should have as many tiles as A)");
        return NULL;
    }

    /* Only the Left variants have device bodies. */
    dplasma_data_collection_t *(*wrap)(parsec_tiled_matrix_t *) =
        (side == dplasmaLeft) ? dplasma_wrap_gpu_data_collection : dplasma_wrap_data_collection;
    dplasma_data_collection_t *ddc_A = wrap(A);
    dplasma_data_collection_t *ddc_C = wrap(C);
    dplasma_data_collection_t *ddc_TS = wrap(TS);
    dplasma_data_collection_t *ddc_TT = wrap(TT);

    if ( side == dplasmaLeft ) {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmqr_param_LN_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmqr_param_LC_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        }
        /* LN and LC share the layout of their globals. The device scratch of
         * ztsmqr on each stream: WORK (ib x nb) and WORKC (mb x ib). */
        parsec_zunmqr_param_LC_taskpool_t *tp_left = (parsec_zunmqr_param_LC_taskpool_t*)tp;
        tp_left->_g_cuda_handles_infokey = dplasma_cuda_handles_infokey();
        tp_left->_g_hip_handles_infokey = dplasma_hip_handles_infokey();
        tp_left->_g_gpu_workspaces_infokey =
            dplasma_gpu_stream_workspaces_register("ZUNMQR_PARAM", tp,
                                                   2 * (size_t)dplasma_imax(C->mb, C->nb) * ib * sizeof(dplasma_complex64_t));
    } else {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmqr_param_RN_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmqr_param_RC_new( side, trans,
                                                                 ddc_A,
                                                                 ddc_C,
                                                                 ddc_TS,
                                                                 ddc_TT,
                                                                 *qrtree,
                                                                 NULL);
        }
    }

    ((parsec_zunmqr_param_LC_taskpool_t*)tp)->_g_p_work = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( ((parsec_zunmqr_param_LC_taskpool_t*)tp)->_g_p_work, ib * TS->nb * sizeof(dplasma_complex64_t) );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_LOWER/*uplo*/, 0/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_UPPER/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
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
 *  dplasma_zunmqr_param_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zunmqr_param_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmqr_param_New
 * @sa dplasma_zunmqr_param
 *
 ******************************************************************************/
void
dplasma_zunmqr_param_Destruct( parsec_taskpool_t *tp )
{
    parsec_zunmqr_param_LC_taskpool_t *parsec_zunmqr_param = (parsec_zunmqr_param_LC_taskpool_t *)tp;
    dplasma_data_collection_t *ddc_A = parsec_zunmqr_param->_g_ddescA;
    dplasma_data_collection_t *ddc_C = parsec_zunmqr_param->_g_ddescB;
    dplasma_data_collection_t *ddc_TS = parsec_zunmqr_param->_g_ddescTS;
    dplasma_data_collection_t *ddc_TT = parsec_zunmqr_param->_g_ddescTT;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_C, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TS, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_TT, MAX_SHAPES);

    parsec_private_memory_fini( parsec_zunmqr_param->_g_p_work );
    free( parsec_zunmqr_param->_g_p_work );

    if( dplasmaLeft == parsec_zunmqr_param->_g_side )
        dplasma_gpu_stream_workspaces_unregister(parsec_zunmqr_param->_g_gpu_workspaces_infokey);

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
 *  dplasma_zunmqr_param - Generates the parsec taskpool at overwrites the general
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
 *  as returned by dplasma_zgeqrf_param(). Q is of order M if side = dplasmaLeft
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
 * @param[in] A
 *          Descriptor of the matrix A of size M-by-K factorized with the
 *          dplasma_zgeqrf_New() routine.
 *          On entry, the i-th column must contain the vector which
 *          defines the elementary reflector H(i), for i = 1,2,...,k, as
 *          returned by dplasma_zgeqrf_New() in the first k columns of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] TS
 *          Descriptor of the matrix TS distributed exactly as the A
 *          matrix. TS.mb defines the IB parameter of tile QR algorithm. This
 *          matrix must be of size A.mt * TS.mb - by - A.nt * TS.nb, with TS.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgeqrf_param_New().
 *
 * @param[in] TT
 *          Descriptor of the matrix TT distributed exactly as the A
 *          matrix. TT.mb defines the IB parameter of tile QR algorithm. This
 *          matrix must be of size A.mt * TT.mb - by - A.nt * TT.nb, with TT.nb
 *          == A.nb.  This matrix is initialized during the call to
 *          dplasma_zgeqrf_param_New().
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
 * @sa dplasma_zunmqr_param_New
 * @sa dplasma_zunmqr_param_Destruct
 * @sa dplasma_cunmqr_param
 * @sa dplasma_dormqr_param
 * @sa dplasma_sormqr_param
 * @sa dplasma_zgeqrf_param
 *
 ******************************************************************************/
int
dplasma_zunmqr_param( parsec_context_t *parsec,
                      dplasma_enum_t side, dplasma_enum_t trans,
                      dplasma_qrtree_t    *qrtree,
                      parsec_tiled_matrix_t *A,
                      parsec_tiled_matrix_t *TS,
                      parsec_tiled_matrix_t *TT,
                      parsec_tiled_matrix_t *C )
{
    parsec_taskpool_t *parsec_zunmqr_param = NULL;
    int Am;

    if (parsec == NULL) {
        dplasma_error("dplasma_zunmqr_param", "dplasma not initialized");
        return -1;
    }

    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmqr_param", "illegal value of side");
        return -1;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmqr_param", "illegal value of trans");
        return -2;
    }

    if ( side == dplasmaLeft ) {
        Am = C->m;
    } else {
        Am = C->n;
    }
    if ( A->m != Am ) {
        dplasma_error("dplasma_zunmqr_param", "illegal value of A->m");
        return -3;
    }
    if ( A->n > Am ) {
        dplasma_error("dplasma_zunmqr_param", "illegal value of A->n");
        return -5;
    }
    if ( (TS->nt != A->nt) || (TS->mt != A->mt) ) {
        dplasma_error("dplasma_zunmqr_param", "illegal size of TS (TS should have as many tiles as A)");
        return -20;
    }
    if ( (TT->nt != A->nt) || (TT->mt != A->mt) ) {
        dplasma_error("dplasma_zunmqr_param", "illegal size of TT (TT should have as many tiles as A)");
        return -20;
    }

    if (dplasma_imin(C->m, dplasma_imin(C->n, A->n)) == 0)
        return 0;

    parsec_zunmqr_param = dplasma_zunmqr_param_New(side, trans, qrtree, A, TS, TT, C);

    if ( parsec_zunmqr_param != NULL ){
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_zunmqr_param);
        dplasma_wait_until_completion(parsec);
        dplasma_zunmqr_param_Destruct( parsec_zunmqr_param );
    }

    return 0;
}
