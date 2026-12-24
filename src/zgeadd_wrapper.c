/*
 * Copyright (c) 2011-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> c d s
 *
 */

#include <string.h>
#include "dplasma.h"
#include "dplasma/types.h"
#include "cores/dplasma_zcores.h"
#include "dplasmaaux.h"
#include "parsec/data_internal.h"
#include "parsec/mca/device/device.h"

#include "map2.h"

typedef struct ztradd_args_s {
    dplasma_enum_t       trans;
    dplasma_complex64_t alpha;
    dplasma_complex64_t beta;
    int cuda_handles_infokey;
    int hip_handles_infokey;
} ztradd_args_t;

static int
dplasma_ztradd_operator( parsec_execution_stream_t *es,
                         const parsec_tiled_matrix_t *descA,
                         const parsec_tiled_matrix_t *descB,
                         const void *_A, void *_B,
                         dplasma_enum_t uplo, int m, int n,
                         void *args )
{
    const dplasma_complex64_t *A     = (dplasma_complex64_t*)_A;
    dplasma_complex64_t       *B     = (dplasma_complex64_t*)_B;
    ztradd_args_t           *_args = (ztradd_args_t*)args;
    dplasma_enum_t              trans = _args->trans;
    dplasma_complex64_t        alpha = _args->alpha;
    dplasma_complex64_t        beta  = _args->beta;

    int tempmm, tempnn, ldam, ldbm;
    (void)es;

    tempmm = ((m)==((descB->mt)-1)) ? ((descB->m)-(m*(descB->mb))) : (descB->mb);
    tempnn = ((n)==((descB->nt)-1)) ? ((descB->n)-(n*(descB->nb))) : (descB->nb);
    if (trans == dplasmaNoTrans) {
        ldam = BLKLDD( descA, m );
    }
    else {
        ldam = BLKLDD( descA, n );
    }
    ldbm = BLKLDD( descB, m );

    return CORE_ztradd( uplo, trans, tempmm, tempnn,
                                alpha, A, ldam, beta, B, ldbm );
}

#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
/* With the device operator, map2 moves every tile to a GPU and brings B
 * back, which costs more than the update itself unless the data
 * is already on a GPU. Look for GPU preference or ownership of a local tile in
 * the part uplo of the matrix. Inspect only existing local handles: querying
 * data_of would create missing ones. */
static int
tradd_gpu_bound( const parsec_taskpool_t *taskpool, dplasma_enum_t uplo,
                 const parsec_tiled_matrix_t *matrix )
{
    unsigned int gpu_types = 0;
#if defined(DPLASMA_HAVE_CUDA)
    gpu_types |= PARSEC_DEV_CUDA;
#endif
#if defined(DPLASMA_HAVE_HIP)
    gpu_types |= PARSEC_DEV_HIP;
#endif
    if( NULL == matrix->data_map || 0 == matrix->lmt )
        return 0;

    for( int i = 0; i < matrix->nb_local_tiles; ++i ) {
        const parsec_data_t *tile = matrix->data_map[i];
        if( NULL == tile || NULL == parsec_select_device_for_write_data(taskpool, tile, gpu_types) )
            continue;

        /* Submatrices share the parent's data map and column-major keys. */
        int row = (int)(tile->key % matrix->lmt) - matrix->i / matrix->mb;
        int col = (int)(tile->key / matrix->lmt) - matrix->j / matrix->nb;
        if( row < 0 || row >= matrix->mt || col < 0 || col >= matrix->nt )
            continue;
        if( (uplo == dplasmaUpper && row > col) || (uplo == dplasmaLower && row < col) )
            continue;
        return 1;
    }
    return 0;
}

/* Full tiles go to geam, in place on B. The triangle of a diagonal tile needs
 * the tradd kernel, built only with the CUDA kernels (or for HIP). */
static int
dplasma_ztradd_gpu_operator( parsec_device_gpu_module_t *gpu_device,
                             parsec_gpu_exec_stream_t *gpu_stream,
                             const parsec_tiled_matrix_t *descA,
                             const parsec_tiled_matrix_t *descB,
                             const void *A, void *B,
                             int uplo, int m, int n,
                             void *args )
{
    ztradd_args_t *_args = (ztradd_args_t*)args;
    dplasma_enum_t trans = _args->trans;
    int tempmm = ((m)==((descB->mt)-1)) ? ((descB->m)-(m*(descB->mb))) : (descB->mb);
    int tempnn = ((n)==((descB->nt)-1)) ? ((descB->n)-(n*(descB->nb))) : (descB->nb);
    int ldam = (trans == dplasmaNoTrans) ? BLKLDD( descA, m ) : BLKLDD( descA, n );
    int ldbm = BLKLDD( descB, m );
#if defined(PRECISION_z) || defined(PRECISION_c)
    const int is_complex = 1;
#else
    const int is_complex = 0;
#endif

#if defined(DPLASMA_HAVE_CUDA)
    if( PARSEC_DEV_CUDA == gpu_device->super.type ) {
        cudaStream_t stream = ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream;
        if( dplasmaUpperLower != uplo ) {
#if defined(DPLASMA_HAVE_CUDA_KERNELS)
            return dplasma_cuda_tradd( uplo, trans, tempmm, tempnn,
                                       sizeof(dplasma_complex64_t), is_complex,
                                       &_args->alpha, A, ldam, &_args->beta, B, ldbm, stream );
#else
            return -1;
#endif
        }
        dplasma_cuda_handles_t *handles = parsec_info_get( &gpu_stream->infos, _args->cuda_handles_infokey );
        cublasStatus_t status;
        if( NULL == handles ) return -1;
        /* The BLAS may load the scalars with aligned vector moves. */
        cuDoubleComplex alpha, beta;
        memcpy( &alpha, &_args->alpha, sizeof(alpha) );
        memcpy( &beta,  &_args->beta,  sizeof(beta)  );
        cublasSetStream( handles->cublas_handle, stream );
        status = cublasZgeam( handles->cublas_handle,
                              dplasma_cublas_op( trans ), CUBLAS_OP_N, tempmm, tempnn,
                              (const cuDoubleComplex*)&alpha, (const cuDoubleComplex*)A, ldam,
                              (const cuDoubleComplex*)&beta,  (const cuDoubleComplex*)B, ldbm,
                              (cuDoubleComplex*)B, ldbm );
        return (CUBLAS_STATUS_SUCCESS == status) ? 0 : -1;
    }
#endif
#if defined(DPLASMA_HAVE_HIP)
    if( PARSEC_DEV_HIP == gpu_device->super.type ) {
        hipStream_t stream = ((parsec_hip_exec_stream_t*)gpu_stream)->hip_stream;
        if( dplasmaUpperLower != uplo ) {
            return dplasma_hip_tradd( uplo, trans, tempmm, tempnn,
                                      sizeof(dplasma_complex64_t), is_complex,
                                      &_args->alpha, A, ldam, &_args->beta, B, ldbm, stream );
        }
        dplasma_hip_handles_t *handles = parsec_info_get( &gpu_stream->infos, _args->hip_handles_infokey );
        hipblasStatus_t status;
        if( NULL == handles ) return -1;
        hipblasDoubleComplex alpha, beta;
        memcpy( &alpha, &_args->alpha, sizeof(alpha) );
        memcpy( &beta,  &_args->beta,  sizeof(beta)  );
        hipblasSetStream( handles->hipblas_handle, stream );
        status = hipblasZgeam( handles->hipblas_handle,
                               dplasma_hipblas_op( trans ), HIPBLAS_OP_N, tempmm, tempnn,
                               (const hipblasDoubleComplex*)&alpha, (const hipblasDoubleComplex*)A, ldam,
                               (const hipblasDoubleComplex*)&beta,  (const hipblasDoubleComplex*)B, ldbm,
                               (hipblasDoubleComplex*)B, ldbm );
        return (HIPBLAS_STATUS_SUCCESS == status) ? 0 : -1;
    }
#endif
    return -1;
}
#endif  /* defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP) */

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_ztradd_New - Generates an taskpool that computes the operation B =
 * alpha * op(A) + beta * B, where op(A) is one of op(A) = A or op(A) = A' or
 * op(A) = conj(A')
 * A and B are upper or lower trapezoidal matricesn or general matrices.
 * This function combines both pztradd and pzgeadd functionnalities from PBLAS
 * library.
 *
 * See dplasma_map2_New() for further information.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies the shape of A and B matrices:
 *          = dplasmaUpperLower: A and B are general matrices.
 *          = dplasmaUpper: op(A) and B are upper trapezoidal matrices.
 *          = dplasmaLower: op(A) and B are lower trapezoidal matrices.
 *
 * @param[in] trans
 *          Specifies whether the matrix A is non-transposed, transposed, or
 *          conjugate transposed
 *          = dplasmaNoTrans:   op(A) = A
 *          = dplasmaTrans:     op(A) = A'
 *          = dplasmaConjTrans: op(A) = conj(A')
 *
 * @param[in] alpha
 *          The scalar alpha
 *
 * @param[in] A
 *          The descriptor of the distributed matrix A.
 *
 * @param[in] beta
 *          The scalar beta
 *
 * @param[in,out] B
 *          The descriptor of the distributed matrix B of size M-by-N.
 *          On exit, the matrix B data are overwritten by the result of
 *          alpha * op(A) + beta * B
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_ztradd_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_ztradd
 * @sa dplasma_ztradd_Destruct
 * @sa dplasma_ctradd_New
 * @sa dplasma_dtradd_New
 * @sa dplasma_stradd_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_ztradd_New( dplasma_enum_t uplo, dplasma_enum_t trans,
                    dplasma_complex64_t alpha,
                    const parsec_tiled_matrix_t *A,
                    dplasma_complex64_t beta,
                    parsec_tiled_matrix_t *B)
{
    ztradd_args_t *args = (ztradd_args_t*)malloc(sizeof(ztradd_args_t));
    args->trans = trans;
    args->alpha = alpha;
    args->beta  = beta;
    args->cuda_handles_infokey = PARSEC_INFO_ID_UNDEFINED;
    args->hip_handles_infokey  = PARSEC_INFO_ID_UNDEFINED;

    parsec_taskpool_t *tp = dplasma_map2_New( uplo, trans, A, B,
                                              dplasma_ztradd_operator, (void *)args );
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
#if defined(DPLASMA_HAVE_CUDA)
    args->cuda_handles_infokey = parsec_info_lookup( &parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL );
#endif
#if defined(DPLASMA_HAVE_HIP)
    args->hip_handles_infokey = parsec_info_lookup( &parsec_per_stream_infos, "DPLASMA::HIP::HANDLES", NULL );
#endif
    /* op(A) reads the opposite triangle of a transposed A. */
    dplasma_enum_t uplo_A = uplo;
    if( dplasmaNoTrans != trans && dplasmaUpperLower != uplo )
        uplo_A = (dplasmaUpper == uplo) ? dplasmaLower : dplasmaUpper;
    if( NULL != tp
#if defined(DPLASMA_HAVE_CUDA) && !defined(DPLASMA_HAVE_CUDA_KERNELS)
        && dplasmaUpperLower == uplo
#endif
        && (tradd_gpu_bound(tp, uplo_A, A) || tradd_gpu_bound(tp, uplo, B)) )
        dplasma_map2_set_gpu_operator( tp, dplasma_ztradd_gpu_operator );
#endif
    return tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zgeadd_New - Generates an taskpool that computes the operation B =
 * alpha * op(A) + beta * B, where op(A) is one of op(A) = A or op(A) = A' or
 * op(A) = conj(A')
 * A and B are general matrices.
 *
 * See dplasma_ztradd_New() for further information.
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] trans
 *          Specifies whether the matrix A is non-transposed, transposed, or
 *          conjugate transposed
 *          = dplasmaNoTrans:   op(A) = A
 *          = dplasmaTrans:     op(A) = A'
 *          = dplasmaConjTrans: op(A) = conj(A')
 *
 * @param[in] alpha
 *          The scalar alpha
 *
 * @param[in] A
 *          The descriptor of the distributed matrix A.
 *
 * @param[in] beta
 *          The scalar beta
 *
 * @param[in,out] B
 *          The descriptor of the distributed matrix B of size M-by-N.
 *          On exit, the matrix B data are overwritten by the result of
 *          alpha * op(A) + beta * B
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zgeadd_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zgeadd
 * @sa dplasma_zgeadd_Destruct
 * @sa dplasma_cgeadd_New
 * @sa dplasma_dgeadd_New
 * @sa dplasma_sgeadd_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zgeadd_New( dplasma_enum_t trans,
                    dplasma_complex64_t alpha,
                    const parsec_tiled_matrix_t *A,
                    dplasma_complex64_t beta,
                    parsec_tiled_matrix_t *B)
{
    return dplasma_ztradd_New( dplasmaUpperLower, trans, alpha, A, beta, B );
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_ztradd_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_ztradd_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_ztradd_New
 * @sa dplasma_ztradd
 *
 ******************************************************************************/
void
dplasma_ztradd_Destruct( parsec_taskpool_t *tp )
{
    dplasma_map2_Destruct(tp);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zgeadd_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zgeadd_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgeadd_New
 * @sa dplasma_zgeadd
 *
 ******************************************************************************/
void
dplasma_zgeadd_Destruct( parsec_taskpool_t *tp )
{
    dplasma_ztradd_Destruct(tp);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_ztradd - Generates an taskpool that computes the operation B = alpha *
 * op(A) + beta * B, and op(A) is one of op(A) = A, or op(A) = A', or op(A) =
 * conj(A')
 *
 * See dplasma_map2() for further information.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies the shape of A and B matrices:
 *          = dplasmaUpperLower: A and B are general matrices.
 *          = dplasmaUpper: op(A) and B are upper trapezoidal matrices.
 *          = dplasmaLower: op(A) and B are lower trapezoidal matrices.
 *
 * @param[in] trans
 *          Specifies whether the matrix A is non-transposed, transposed, or
 *          conjugate transposed
 *          = dplasmaNoTrans:   op(A) = A
 *          = dplasmaTrans:     op(A) = A'
 *          = dplasmaConjTrans: op(A) = conj(A')
 *
 * @param[in] alpha
 *          The scalar alpha
 *
 * @param[in] A
 *          The descriptor of the distributed matrix A.
 *
 * @param[in] beta
 *          The scalar beta
 *
 * @param[in,out] B
 *          The descriptor of the distributed matrix B of size M-by-N.
 *          On exit, the matrix B data are overwritten by the result of
 *          alpha * op(A) + beta * B
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_ztradd_New
 * @sa dplasma_ztradd_Destruct
 * @sa dplasma_ctradd
 * @sa dplasma_dtradd
 * @sa dplasma_stradd
 *
 ******************************************************************************/
int
dplasma_ztradd( parsec_context_t *parsec,
                dplasma_enum_t uplo,
                dplasma_enum_t trans,
                dplasma_complex64_t alpha,
                const parsec_tiled_matrix_t *A,
                dplasma_complex64_t beta,
                parsec_tiled_matrix_t *B)
{
    parsec_taskpool_t *parsec_ztradd = NULL;

    if ((uplo != dplasmaUpperLower) &&
        (uplo != dplasmaUpper)      &&
        (uplo != dplasmaLower))
    {
        dplasma_error("dplasma_ztradd", "illegal value of uplo");
        return -1;
    }

    if ((trans != dplasmaNoTrans) &&
        (trans != dplasmaTrans)   &&
        (trans != dplasmaConjTrans))
    {
        dplasma_error("dplasma_ztradd", "illegal value of trans");
        return -2;
    }

    parsec_ztradd = dplasma_ztradd_New(uplo, trans, alpha, A, beta, B);

    if ( parsec_ztradd != NULL )
    {
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_ztradd);
        dplasma_wait_until_completion(parsec);
        dplasma_ztradd_Destruct( parsec_ztradd );
    }
    return 0;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zgeadd - Generates an taskpool that computes the operation B = alpha *
 * op(A) + beta * B, and op(A) is one of op(A) = A, or op(A) = A', or op(A) =
 * conj(A') with A and B two general matrices.
 *
 * See dplasma_tradd() for further information.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] trans
 *          Specifies whether the matrix A is non-transposed, transposed, or
 *          conjugate transposed
 *          = dplasmaNoTrans:   op(A) = A
 *          = dplasmaTrans:     op(A) = A'
 *          = dplasmaConjTrans: op(A) = conj(A')
 *
 * @param[in] alpha
 *          The scalar alpha
 *
 * @param[in] A
 *          The descriptor of the distributed matrix A.
 *
 * @param[in] beta
 *          The scalar beta
 *
 * @param[in,out] B
 *          The descriptor of the distributed matrix B of size M-by-N.
 *          On exit, the matrix B data are overwritten by the result of
 *          alpha * op(A) + beta * B
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zgeadd_New
 * @sa dplasma_zgeadd_Destruct
 * @sa dplasma_cgeadd
 * @sa dplasma_dgeadd
 * @sa dplasma_sgeadd
 *
 ******************************************************************************/
int
dplasma_zgeadd( parsec_context_t *parsec,
                dplasma_enum_t trans,
                dplasma_complex64_t alpha,
                const parsec_tiled_matrix_t *A,
                dplasma_complex64_t beta,
                parsec_tiled_matrix_t *B)
{
    return dplasma_ztradd( parsec, dplasmaUpperLower, trans,
                           alpha, A, beta, B );
}
