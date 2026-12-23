/*
 * Copyright (c) 2009-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"
#include "parsec/data_dist/matrix/apply.h"

static int check_solution( parsec_context_t *parsec, int loud,
                           parsec_tiled_matrix_t *dcA,
                           parsec_tiled_matrix_t *dcB,
                           parsec_tiled_matrix_t *dcX );

static int check_inverse( parsec_context_t *parsec, int loud,
                          parsec_tiled_matrix_t *dcA,
                          parsec_tiled_matrix_t *dcInvA,
                          parsec_tiled_matrix_t *dcI );

static int check_zero_pivot( parsec_context_t *parsec, int loud,
                             parsec_tiled_matrix_t *dcA, int p );

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int info = 0;
    int ret = 0;

    /* Set defaults for non argv iparams */
    iparam_default_facto(iparam);
    iparam_default_ibnbmb(iparam, 40, 200, 200);
    iparam[IPARAM_LDA] = -'m';
    iparam[IPARAM_LDB] = -'m';

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);
    PASTE_CODE_FLOPS(FLOPS_ZGETRF, ((DagDouble_t)M,(DagDouble_t)N));

    LDA = max(M, LDA);

    if ( M != N && check ) {
        fprintf(stderr, "Check is impossible if M != N\n");
        check = 0;
    }

    /* initializing matrix structure */
    PASTE_CODE_ALLOCATE_MATRIX(dcA, 1,
                               parsec_matrix_block_cyclic, (&dcA, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                                      rank, MB, NB, LDA, N, 0, 0,
                                                      M, N, P, nodes/P, KP, KQ, IP, JQ));

    int t;
    for(t = 0; t < nruns; t++) {
        /* matrix (re)generation */
        if(loud > 2) printf("+++ Generate matrices ... ");
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA, random_seed);
        PASTE_CODE_REGISTER_MATRIX(dcA);
        if(loud > 2) printf("Done\n");

        parsec_devices_release_memory();

        /* Create PaRSEC */
        if(loud > 2) printf("+++ Computing getrf ... ");

        PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, zgetrf_nopiv, 
                          ((parsec_tiled_matrix_t*)&dcA, &info),
                          dplasma_zgetrf_nopiv_Destruct( PARSEC_zgetrf_nopiv ));

        if(loud > 2) printf("Done.\n");

        parsec_devices_reset_load(parsec);

    }

    if ( info != 0 ) {
        if( rank == 0 && loud ) printf("-- Factorization is suspicious (info = %d) ! \n", info );
        ret |= 1;
    }
    else if ( check ) {
        /* check matrix generation, regenerate A0 from seed */
        PASTE_CODE_ALLOCATE_MATRIX(dcA0, check,
            parsec_matrix_block_cyclic, (&dcA0, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                   rank, MB, NB, LDA, N, 0, 0,
                                   M, N, P, nodes/P, KP, KQ, IP, JQ));
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA0, random_seed);
        PASTE_CODE_REGISTER_MATRIX(dcA0);

        /* First check: Ax=B check */
        PASTE_CODE_ALLOCATE_MATRIX(dcB, check,
            parsec_matrix_block_cyclic, (&dcB, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                   rank, MB, NB, LDB, NRHS, 0, 0,
                                   M, NRHS, P, nodes/P, KP, KQ, IP, JQ));
        PASTE_CODE_ALLOCATE_MATRIX(dcX, check,
            parsec_matrix_block_cyclic, (&dcX, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                   rank, MB, NB, LDB, NRHS, 0, 0,
                                   M, NRHS, P, nodes/P, KP, KQ, IP, JQ));
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcB, random_seed+1);
        PASTE_CODE_REGISTER_MATRIX(dcB);
        dplasma_zlacpy( parsec, dplasmaUpperLower,
                        (parsec_tiled_matrix_t *)&dcB,
                        (parsec_tiled_matrix_t *)&dcX );
        PASTE_CODE_REGISTER_MATRIX(dcX);
        /* Check the solution */
        dplasma_ztrsm( parsec, dplasmaLeft, dplasmaLower, dplasmaNoTrans, dplasmaUnit,    1.0,
                       (parsec_tiled_matrix_t*)&dcA,
                       (parsec_tiled_matrix_t*)&dcX);
        dplasma_ztrsm( parsec, dplasmaLeft, dplasmaUpper, dplasmaNoTrans, dplasmaNonUnit, 1.0,
                       (parsec_tiled_matrix_t*)&dcA,
                       (parsec_tiled_matrix_t*)&dcX);
        ret |= check_solution( parsec, (rank == 0) ? loud : 0,
                               (parsec_tiled_matrix_t *)&dcA0,
                               (parsec_tiled_matrix_t *)&dcB,
                               (parsec_tiled_matrix_t *)&dcX);
        PASTE_CODE_FREE_MATRIX(dcB);
        PASTE_CODE_FREE_MATRIX(dcX);

        /* Second check: Inverse check */
        if ( check_inv ) {
            PASTE_CODE_ALLOCATE_MATRIX(dcI, check_inv,
                parsec_matrix_block_cyclic, (&dcI, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                       rank, MB, NB, LDA, N, 0, 0,
                                       M, N, P, nodes/P, KP, KQ, IP, JQ));
            PASTE_CODE_ALLOCATE_MATRIX(dcInvA, check_inv,
                parsec_matrix_block_cyclic, (&dcInvA, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                       rank, MB, NB, LDA, N, 0, 0,
                                       M, N, P, nodes/P, KP, KQ, IP, JQ));
            dplasma_zlaset( parsec, dplasmaUpperLower, 0., 1., (parsec_tiled_matrix_t *)&dcI);
            PASTE_CODE_REGISTER_MATRIX(dcI);
            dplasma_zlaset( parsec, dplasmaUpperLower, 0., 1., (parsec_tiled_matrix_t *)&dcInvA);
            PASTE_CODE_REGISTER_MATRIX(dcInvA);
            /* Check the inverse */
            dplasma_ztrsm( parsec, dplasmaLeft, dplasmaLower, dplasmaNoTrans, dplasmaUnit,    1.0,
                           (parsec_tiled_matrix_t*)&dcA,
                           (parsec_tiled_matrix_t*)&dcInvA);
            dplasma_ztrsm( parsec, dplasmaLeft, dplasmaUpper, dplasmaNoTrans, dplasmaNonUnit, 1.0,
                           (parsec_tiled_matrix_t*)&dcA,
                           (parsec_tiled_matrix_t*)&dcInvA);
            ret |= check_inverse(parsec, (rank == 0) ? loud : 0,
                                 (parsec_tiled_matrix_t *)&dcA0,
                                 (parsec_tiled_matrix_t *)&dcInvA,
                                 (parsec_tiled_matrix_t *)&dcI);
            PASTE_CODE_FREE_MATRIX(dcInvA);
            PASTE_CODE_FREE_MATRIX(dcI);
        }

        PASTE_CODE_FREE_MATRIX(dcA0);

        /* Third check: a zero pivot is reported, wherever its tile runs */
        int pivots[3] = { 0, MB + 1, N - 1 };
        for( int i = 0; i < 3; i++ ) {
            if( pivots[i] < N )
                ret |= check_zero_pivot( parsec, (rank == 0) ? loud : 0,
                                         (parsec_tiled_matrix_t *)&dcA, pivots[i] );
        }
    }

    PASTE_CODE_FREE_MATRIX(dcA);

    cleanup_parsec(parsec, iparam);

    return ret;
}

static int check_solution( parsec_context_t *parsec, int loud,
                           parsec_tiled_matrix_t *dcA,
                           parsec_tiled_matrix_t *dcB,
                           parsec_tiled_matrix_t *dcX )
{
    int info_solution;
    double Rnorm = 0.0;
    double Anorm = 0.0;
    double Bnorm = 0.0;
    double Xnorm, result;
    int m = dcB->m;
    double eps = LAPACKE_dlamch_work('e');

    Anorm = dplasma_zlange(parsec, dplasmaInfNorm, dcA);
    Bnorm = dplasma_zlange(parsec, dplasmaInfNorm, dcB);
    Xnorm = dplasma_zlange(parsec, dplasmaInfNorm, dcX);

    /* Compute b - A*x */
    dplasma_zgemm( parsec, dplasmaNoTrans, dplasmaNoTrans, -1.0, dcA, dcX, 1.0, dcB);

    Rnorm = dplasma_zlange(parsec, dplasmaInfNorm, dcB);

    result = Rnorm / ( ( Anorm * Xnorm + Bnorm ) * m * eps ) ;

    if ( loud > 2 ) {
        printf("============\n");
        printf("Checking the Residual of the solution \n");
        if ( loud > 3 )
            printf( "-- ||A||_oo = %e, ||X||_oo = %e, ||B||_oo= %e, ||A X - B||_oo = %e\n",
                    Anorm, Xnorm, Bnorm, Rnorm );
        printf("-- ||Ax-B||_oo/((||A||_oo||x||_oo+||B||_oo).N.eps) = %e \n", result);
    }

    if (  isnan(Xnorm) || isinf(Xnorm) || isnan(result) || isinf(result) || (result > 60.0) ) {
        if( loud ) printf("-- Solution is suspicious ! \n");
        info_solution = 1;
    }
    else{
        if( loud ) printf("-- Solution is CORRECT ! \n");
        info_solution = 0;
    }

    return info_solution;
}

static int check_inverse( parsec_context_t *parsec, int loud,
                          parsec_tiled_matrix_t *dcA,
                          parsec_tiled_matrix_t *dcInvA,
                          parsec_tiled_matrix_t *dcI )
{
    int info_solution;
    double Anorm    = 0.0;
    double InvAnorm = 0.0;
    double Rnorm, result;
    int m = dcA->m;
    double eps = LAPACKE_dlamch_work('e');

    Anorm    = dplasma_zlange(parsec, dplasmaInfNorm, dcA   );
    InvAnorm = dplasma_zlange(parsec, dplasmaInfNorm, dcInvA);

    /* Compute I - A*A^{-1} */
    dplasma_zgemm( parsec, dplasmaNoTrans, dplasmaNoTrans, -1.0, dcA, dcInvA, 1.0, dcI);

    Rnorm = dplasma_zlange(parsec, dplasmaInfNorm, dcI);

    result = Rnorm / ( ( Anorm * InvAnorm ) * m * eps ) ;

    if ( loud > 2 ) {
        printf("============\n");
        printf("Checking the Residual of the solution \n");
        if ( loud > 3 )
            printf( "-- ||A||_oo = %e, ||A^{-1}||_oo = %e, ||A A^{-1} - I||_oo = %e\n",
                    Anorm, InvAnorm, Rnorm );
        printf("-- ||AA^{-1}-I||_oo/((||A||_oo||A^{-1}||_oo).N.eps) = %e \n", result);
    }

    if (  isnan(Rnorm) || isinf(Rnorm) || isnan(result) || isinf(result) || (result > 60.0) ) {
        if( loud ) printf("-- Solution is suspicious ! \n");
        info_solution = 1;
    }
    else{
        if( loud ) printf("-- Solution is CORRECT ! \n");
        info_solution = 0;
    }

    return info_solution;
}

static int zero_element_operator( parsec_execution_stream_t *es,
                                  const parsec_tiled_matrix_t *descA, void *_A,
                                  dplasma_enum_t uplo, int m, int n, void *args )
{
    int p = *(int *)args;
    dplasma_complex64_t *A = (dplasma_complex64_t *)_A;
    if( (m == p / descA->mb) && (n == p / descA->nb) )
        A[(p % descA->nb) * BLKLDD(descA, m) + (p % descA->mb)] = 0.;
    (void)es; (void)uplo;
    return 0;
}

/* The identity, with A(p,p) = 0. */
static void set_singular_identity( parsec_context_t *parsec,
                                   parsec_tiled_matrix_t *A, int p )
{
    parsec_taskpool_t *tp;

    dplasma_zlaset( parsec, dplasmaUpperLower, 0., 1., A );
    tp = parsec_apply_New( dplasmaUpperLower, A, zero_element_operator, &p );
    parsec_context_add_taskpool( parsec, tp );
    parsec_context_start( parsec );
    parsec_context_wait( parsec );
    parsec_apply_Destruct( tp );
}

/* The identity with A(p,p) = 0: the factorization must report p+1, on the
 * rank that factors the tile of p. */
static int check_zero_pivot( parsec_context_t *parsec, int loud,
                             parsec_tiled_matrix_t *dcA, int p )
{
    int info;

    set_singular_identity( parsec, dcA, p );

    info = dplasma_zgetrf_nopiv( parsec, dcA );
#if defined(PARSEC_HAVE_MPI)
    MPI_Allreduce( MPI_IN_PLACE, &info, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD );
#endif
    if( info != p + 1 ) {
        if( loud ) printf("-- Zero pivot %d is reported as info = %d, expected %d ! \n", p, info, p + 1);
        return 1;
    }
    if( loud ) printf("-- Zero pivot %d is reported CORRECTLY ! \n", p);
    return 0;
}
