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

#include "zunmqr_LN.h"
#include "zunmqr_LC.h"
#include "zunmqr_RN.h"
#include "zunmqr_RC.h"

#define MAX_SHAPES 4

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zunmqr_New - Generates the parsec taskpool that overwrites the general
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
 *  as returned by dplasma_zgeqrf(). Q is of order M if side = dplasmaLeft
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
 *          Descriptor of the matrix A of size M-by-K if side == dplasmaLeft, or
 *          N-by-K if side == dplasmaRight factorized with the
 *          dplasma_zgeqrf_New() routine.
 *          On entry, the i-th column must contain the vector which
 *          defines the elementary reflector H(i), for i = 1,2,...,k, as
 *          returned by dplasma_zgeqrf_New() in the first k columns of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] T
 *          Descriptor of the matrix T distributed exactly as the A matrix. T.mb
 *          defines the IB parameter of tile QR algorithm. This matrix must be
 *          of size A.mt * T.mb - by - A.nt * T.nb, with T.nb == A.nb.
 *          This matrix is initialized during the call to dplasma_zgeqrf_New().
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
 * @sa dplasma_zunmqr_Destruct
 * @sa dplasma_zunmqr
 * @sa dplasma_cunmqr_New
 * @sa dplasma_dormqr_New
 * @sa dplasma_sormqr_New
 * @sa dplasma_zgeqrf_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zunmqr_New( dplasma_enum_t side, dplasma_enum_t trans,
                    parsec_tiled_matrix_t *A,
                    parsec_tiled_matrix_t *T,
                    parsec_tiled_matrix_t *C )
{
    parsec_taskpool_t* tp;
    int Am, ib = T->mb;

    /* if ( !dplasma_check_desc(A) ) { */
    /*     dplasma_error("dplasma_zunmqr_New", "illegal A descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(T) ) { */
    /*     dplasma_error("dplasma_zunmqr_New", "illegal T descriptor"); */
    /*     return NULL; */
    /* } */
    /* if ( !dplasma_check_desc(C) ) { */
    /*     dplasma_error("dplasma_zunmqr_New", "illegal C descriptor"); */
    /*     return NULL; */
    /* } */
    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmqr_New", "illegal value of side");
        return NULL;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmqr_New", "illegal value of trans");
        return NULL;
    }

    if ( side == dplasmaLeft ) {
        Am = C->m;
    } else {
        Am = C->n;
    }

    if ( A->n > Am ) {
        dplasma_error("dplasma_zunmqr_New", "illegal value of A->n");
        return NULL;
    }
    if ( A->m != Am ) {
        dplasma_error("dplasma_zunmqr_New", "illegal value of A->m");
        return NULL;
    }
    if ( (T->nt != A->nt) || (T->mt != A->mt) ) {
        dplasma_error("dplasma_zunmqr_New", "illegal size of T (T should have as many tiles as A)");
        return NULL;
    }

    /* Only the Left variants have device bodies. */
    dplasma_data_collection_t *(*wrap)(parsec_tiled_matrix_t *) =
        (side == dplasmaLeft) ? dplasma_wrap_gpu_data_collection : dplasma_wrap_data_collection;
    dplasma_data_collection_t *ddc_A = wrap(A);
    dplasma_data_collection_t *ddc_C = wrap(C);
    dplasma_data_collection_t *ddc_T = wrap(T);

    if ( side == dplasmaLeft ) {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmqr_LN_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmqr_LC_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        }
        /* LN and LC share the layout of their globals. The device scratch of
         * ztsmqr on each stream: WORK (ib x nb) and WORKC (mb x ib). */
        parsec_zunmqr_LC_taskpool_t *tp_left = (parsec_zunmqr_LC_taskpool_t*)tp;
        tp_left->_g_cuda_handles_infokey = dplasma_cuda_handles_infokey();
        tp_left->_g_hip_handles_infokey = dplasma_hip_handles_infokey();
        tp_left->_g_gpu_workspaces_infokey =
            dplasma_gpu_stream_workspaces_register("ZUNMQR", tp,
                                                   2 * (size_t)dplasma_imax(C->mb, C->nb) * ib * sizeof(dplasma_complex64_t));
    } else {
        if ( trans == dplasmaNoTrans ) {
            tp = (parsec_taskpool_t*)parsec_zunmqr_RN_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        } else {
            tp = (parsec_taskpool_t*)parsec_zunmqr_RC_new( side, trans,
                                                           ddc_A,
                                                           ddc_C,
                                                           ddc_T,
                                                           NULL);
        }
    }

    ((parsec_zunmqr_LC_taskpool_t*)tp)->_g_pool_0 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( ((parsec_zunmqr_LC_taskpool_t*)tp)->_g_pool_0, ib * T->nb * sizeof(dplasma_complex64_t) );

    int shape = 0;
    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_FULL/*uplo*/, 1/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
                                &shape);

    dplasma_setup_adtt_all_loc( ddc_A,
                                parsec_datatype_double_complex_t,
                                PARSEC_MATRIX_LOWER/*uplo*/, 0/*diag:for PARSEC_MATRIX_UPPER or PARSEC_MATRIX_LOWER types*/,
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
 *  dplasma_zunmqr_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zunmqr_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zunmqr_New
 * @sa dplasma_zunmqr
 *
 ******************************************************************************/
void
dplasma_zunmqr_Destruct( parsec_taskpool_t *tp )
{
    parsec_zunmqr_LC_taskpool_t *parsec_zunmqr = (parsec_zunmqr_LC_taskpool_t *)tp;
    dplasma_data_collection_t *ddc_A = parsec_zunmqr->_g_ddescA;
    dplasma_data_collection_t *ddc_C = parsec_zunmqr->_g_ddescB;
    dplasma_data_collection_t *ddc_T = parsec_zunmqr->_g_ddescT;

    dplasma_clean_adtt_all_loc(ddc_A, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_C, MAX_SHAPES);
    dplasma_clean_adtt_all_loc(ddc_T, MAX_SHAPES);

    parsec_private_memory_fini( parsec_zunmqr->_g_pool_0 );
    free( parsec_zunmqr->_g_pool_0 );

    if( dplasmaLeft == parsec_zunmqr->_g_side )
        dplasma_gpu_stream_workspaces_unregister(parsec_zunmqr->_g_gpu_workspaces_infokey);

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
 *  dplasma_zunmqr_New - Overwrites the general M-by-N matrix C with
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
 *  as returned by dplasma_zgeqrf(). Q is of order M if side = dplasmaLeft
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
 *          Descriptor of the matrix A of size M-by-K if side == dplasmaLeft, or
 *          N-by-K if side == dplasmaRight factorized with the
 *          dplasma_zgeqrf_New() routine.
 *          On entry, the i-th column must contain the vector which
 *          defines the elementary reflector H(i), for i = 1,2,...,k, as
 *          returned by dplasma_zgeqrf_New() in the first k columns of its array
 *          argument A.
 *          If side == dplasmaLeft,  M >= K >= 0.
 *          If side == dplasmaRight, N >= K >= 0.
 *
 * @param[in] T
 *          Descriptor of the matrix T distributed exactly as the A matrix. T.mb
 *          defines the IB parameter of tile QR algorithm. This matrix must be
 *          of size A.mt * T.mb - by - A.nt * T.nb, with T.nb == A.nb.
 *          This matrix is initialized during the call to dplasma_zgeqrf_New().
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
 * @sa dplasma_zunmqr_Destruct
 * @sa dplasma_zunmqr
 * @sa dplasma_cunmqr_New
 * @sa dplasma_dormqr_New
 * @sa dplasma_sormqr_New
 * @sa dplasma_zgeqrf_New
 *
 ******************************************************************************/
int
dplasma_zunmqr( parsec_context_t *parsec,
                dplasma_enum_t side, dplasma_enum_t trans,
                parsec_tiled_matrix_t *A,
                parsec_tiled_matrix_t *T,
                parsec_tiled_matrix_t *C )
{
    parsec_taskpool_t *parsec_zunmqr = NULL;
    int Am;

    if (parsec == NULL) {
        dplasma_error("dplasma_zunmqr", "dplasma not initialized");
        return -1;
    }

    if ((side != dplasmaLeft) && (side != dplasmaRight)) {
        dplasma_error("dplasma_zunmqr", "illegal value of side");
        return -1;
    }
    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans)) {
        dplasma_error("dplasma_zunmqr", "illegal value of trans");
        return -2;
    }

    if ( side == dplasmaLeft ) {
        Am = C->m;
    } else {
        Am = C->n;
    }
    if ( A->m != Am ) {
        dplasma_error("dplasma_zunmqr", "illegal value of A->m");
        return -3;
    }
    if ( A->n > Am ) {
        dplasma_error("dplasma_zunmqr", "illegal value of A->n");
        return -5;
    }
    if ( (T->nt != A->nt) || (T->mt != A->mt) ) {
        dplasma_error("dplasma_zunmqr", "illegal size of T (T should have as many tiles as A)");
        return -20;
    }

    if (dplasma_imin(C->m, dplasma_imin(C->n, A->n)) == 0)
        return 0;

    parsec_zunmqr = dplasma_zunmqr_New(side, trans, A, T, C);

    if ( parsec_zunmqr != NULL ){
        parsec_context_add_taskpool(parsec, parsec_zunmqr);
        dplasma_wait_until_completion(parsec);
        dplasma_zunmqr_Destruct( parsec_zunmqr );
    }
    return 0;
}
