/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"
#include "dplasmaaux.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"
#include "parsec/data_dist/matrix/vector_two_dim_cyclic.h"

#if defined(PRECISION_z) || defined(PRECISION_c)
#define FLOPS_ZGER(__m, __n) (8. * (double)(__m) * (double)(__n))
#else
#define FLOPS_ZGER(__m, __n) (2. * (double)(__m) * (double)(__n))
#endif

static dplasma_complex64_t vector_value(int i, int seed)
{
    dplasma_complex64_t value = sin(0.37 * i + seed);
#if defined(PRECISION_z) || defined(PRECISION_c)
    value += I * cos(0.11 * i * seed + 1.);
#endif
    return value;
}

static void vector_fill(parsec_tiled_matrix_t *V, int seed)
{
    parsec_data_collection_t *dc = &V->super;
    for(int m = 0; m < V->mt; m++) {
        if( dc->rank_of(dc, m, 0) != dc->myrank ) continue;
        parsec_data_t *data = dc->data_of(dc, m, 0);
        dplasma_complex64_t *v = parsec_data_copy_get_ptr(parsec_data_get_copy(data, 0));
        int length = (m == V->mt-1) ? V->m - m * V->mb : V->mb;
        for(int i = 0; i < length; i++)
            v[i] = vector_value(m * V->mb + i, seed);
    }
}

static void vector_allocate(parsec_vector_two_dim_cyclic_t *V, int rank, int mb, int m, int P, int Q)
{
    parsec_vector_two_dim_cyclic_init(V, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_VECTOR_DISTRIB_DIAG,
                                      rank, mb, m, 0, m, P, Q);
    V->mat = parsec_data_allocate((size_t)V->super.nb_local_tiles * V->super.bsiz *
                                  parsec_datadist_getsizeoftype(V->super.mtype));
    parsec_data_collection_set_key(&V->super.super, "V");
}

static void vector_free(parsec_vector_two_dim_cyclic_t *V)
{
    parsec_data_free(V->mat);
    parsec_tiled_matrix_destroy(&V->super);
}

static int check_solution( parsec_context_t *parsec, int loud, dplasma_enum_t trans,
                           dplasma_complex64_t alpha, int Xseed, int Yseed,
                           parsec_tiled_matrix_t *dcA0, parsec_tiled_matrix_t *dcA );

/* GER uses the GPUs only for a matrix that is already on one, or prefers one. */
static void advise_on_gpus( parsec_context_t *parsec, parsec_tiled_matrix_t *A )
{
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
    dplasma_advise_data_on_device( parsec, dplasmaUpperLower, A,
                                   (parsec_tiled_matrix_unary_op_t)dplasma_advise_data_on_device_ops_2D, NULL );
#else
    (void)parsec; (void)A;
#endif
}

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int info_solution = 0;
    int Aseed = 3872;
    int Xseed = 7;
    int Yseed = 3;
    dplasma_complex64_t alpha = 0.51;

#if defined(PRECISION_z) || defined(PRECISION_c)
    alpha -= I * 0.32;
#endif

    /* Set defaults for non argv iparams */
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);
    PASTE_CODE_FLOPS(FLOPS_ZGER, ((DagDouble_t)M, (DagDouble_t)N));

    LDA = max(LDA, M);

    /* The diagonal vector distribution never terminates its setup when P < Q,
     * and the row and column ones disagree with their own rank_of on
     * rectangular grids. */
    if( P < nodes/P ) {
        if( 0 == rank ) fprintf(stderr, "#XXXXX testing_zger needs P >= Q (got %dx%d)\n", P, nodes/P);
        cleanup_parsec(parsec, iparam);
        return 2;
    }

    PASTE_CODE_ALLOCATE_MATRIX(dcA, 1,
        parsec_matrix_block_cyclic, (&dcA, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                               rank, MB, NB, LDA, N, 0, 0,
                               M, N, P, nodes/P, KP, KQ, IP, JQ));
    /* The tiles of X match the rows of A, those of Y its columns. Vector
     * collections have no memory range to register with the devices. */
    parsec_vector_two_dim_cyclic_t dcX, dcY;
    vector_allocate(&dcX, rank, MB, M, P, nodes/P);
    vector_allocate(&dcY, rank, NB, N, P, nodes/P);
    vector_fill(&dcX.super, Xseed);
    vector_fill(&dcY.super, Yseed);

    if(!check) {
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA, Aseed);
        PASTE_CODE_REGISTER_MATRIX(dcA);
        advise_on_gpus( parsec, (parsec_tiled_matrix_t *)&dcA );
        for(int t = 0; t < nruns; t++) {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, zgeru,
                (alpha, (parsec_tiled_matrix_t *)&dcX, (parsec_tiled_matrix_t *)&dcY,
                 (parsec_tiled_matrix_t *)&dcA),
                dplasma_zgeru_Destruct( PARSEC_zgeru ));
            parsec_devices_reset_load(parsec);
        }
    }
    else {
        PASTE_CODE_ALLOCATE_MATRIX(dcA0, 1,
            parsec_matrix_block_cyclic, (&dcA0, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                   rank, MB, NB, LDA, N, 0, 0,
                                   M, N, P, nodes/P, KP, KQ, IP, JQ));
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA0, Aseed);

#if defined(PRECISION_z) || defined(PRECISION_c)
        dplasma_enum_t transes[] = { dplasmaTrans, dplasmaConjTrans };
        int ntrans = 2;
#else
        dplasma_enum_t transes[] = { dplasmaTrans };
        int ntrans = 1;
#endif
        for(int t = 0; t < ntrans; t++) {
            int info;
            dplasma_zlacpy( parsec, dplasmaUpperLower,
                            (parsec_tiled_matrix_t *)&dcA0, (parsec_tiled_matrix_t *)&dcA );
            PASTE_CODE_REGISTER_MATRIX(dcA);
            advise_on_gpus( parsec, (parsec_tiled_matrix_t *)&dcA );
            if( dplasmaTrans == transes[t] ) {
                PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, zgeru,
                    (alpha, (parsec_tiled_matrix_t *)&dcX, (parsec_tiled_matrix_t *)&dcY,
                     (parsec_tiled_matrix_t *)&dcA),
                    dplasma_zgeru_Destruct( PARSEC_zgeru ));
            }
#if defined(PRECISION_z) || defined(PRECISION_c)
            else {
                PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, zgerc,
                    (alpha, (parsec_tiled_matrix_t *)&dcX, (parsec_tiled_matrix_t *)&dcY,
                     (parsec_tiled_matrix_t *)&dcA),
                    dplasma_zgerc_Destruct( PARSEC_zgerc ));
            }
#endif
            info = check_solution( parsec, (rank == 0) ? loud : 0, transes[t], alpha,
                                   Xseed, Yseed,
                                   (parsec_tiled_matrix_t *)&dcA0, (parsec_tiled_matrix_t *)&dcA );
            if ( rank == 0 ) {
                printf(" ---- TESTING ZGER (%s) ...... %s !\n",
                       transstr[transes[t] == dplasmaTrans ? 1 : 2], info ? "FAILED" : "PASSED");
            }
            info_solution |= info;
        }
        PASTE_CODE_FREE_MATRIX(dcA0);
    }

    PASTE_CODE_FREE_MATRIX(dcA);
    vector_free(&dcX);
    vector_free(&dcY);

    cleanup_parsec(parsec, iparam);

    return info_solution;
}

/*------------------------------------------------------------------------
 *  Check that A = A0 + alpha * x * op(y)^T, entry by entry
 */
static int check_solution( parsec_context_t *parsec, int loud, dplasma_enum_t trans,
                           dplasma_complex64_t alpha, int Xseed, int Yseed,
                           parsec_tiled_matrix_t *dcA0, parsec_tiled_matrix_t *dcA )
{
    int info_solution = 1;
    int M = dcA->m, N = dcA->n;
    int rank = dcA->super.myrank;
    double eps = LAPACKE_dlamch_work('e');

    PASTE_CODE_ALLOCATE_MATRIX(localA0, 1,
        parsec_matrix_block_cyclic_lap, (&localA0, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_LAPACK,
                                         rank, dcA->mb, dcA->nb, M, N, 0, 0,
                                         M, N, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_ALLOCATE_MATRIX(localA, 1,
        parsec_matrix_block_cyclic_lap, (&localA, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_LAPACK,
                                         rank, dcA->mb, dcA->nb, M, N, 0, 0,
                                         M, N, 1, 1, 1, 1, 0, 0));
    dplasma_zlacpy( parsec, dplasmaUpperLower, dcA0, (parsec_tiled_matrix_t *)&localA0 );
    dplasma_zlacpy( parsec, dplasmaUpperLower, dcA,  (parsec_tiled_matrix_t *)&localA  );

    if ( rank == 0 ) {
        dplasma_complex64_t *A0 = localA0.mat;
        dplasma_complex64_t *A  = localA.mat;
        dplasma_complex64_t *x = malloc(M * sizeof(dplasma_complex64_t));
        dplasma_complex64_t *y = malloc(N * sizeof(dplasma_complex64_t));
        double A0norm = 0., Rnorm = 0., xnorm = 0., ynorm = 0.;

        for(int i = 0; i < M; i++) { x[i] = vector_value(i, Xseed); xnorm = fmax(xnorm, cabs(x[i])); }
        for(int j = 0; j < N; j++) { y[j] = vector_value(j, Yseed); ynorm = fmax(ynorm, cabs(y[j])); }
        for(size_t k = 0; k < (size_t)M * N; k++) A0norm = fmax(A0norm, cabs(A0[k]));

#if defined(PRECISION_z) || defined(PRECISION_c)
        if( dplasmaConjTrans == trans )
            cblas_zgerc( CblasColMajor, M, N, CBLAS_SADDR(alpha), x, 1, y, 1, A0, M );
        else
#endif
            cblas_zgeru( CblasColMajor, M, N, CBLAS_SADDR(alpha), x, 1, y, 1, A0, M );
        for(size_t k = 0; k < (size_t)M * N; k++) Rnorm = fmax(Rnorm, cabs(A[k] - A0[k]));

        double result = Rnorm / ((A0norm + cabs(alpha) * xnorm * ynorm) * eps);
        if ( loud > 2 ) {
            printf("  ||A0||_max = %e, ||x||_max = %e, ||y||_max = %e, ||R||_max = %e, res = %e\n",
                   A0norm, xnorm, ynorm, Rnorm, result);
        }
        info_solution = (isnan(result) || isinf(result) || (result > 10.0)) ? 1 : 0;
        free(x);
        free(y);
    }

#if defined(PARSEC_HAVE_MPI)
    MPI_Bcast(&info_solution, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif
    (void)trans;

    PASTE_CODE_FREE_MATRIX(localA0);
    PASTE_CODE_FREE_MATRIX(localA);

    return info_solution;
}
