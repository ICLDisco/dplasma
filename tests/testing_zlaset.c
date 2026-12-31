/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"
#include <float.h>
#include "dplasmaaux.h"

/* The memory-bound operations use the GPUs only for a matrix that is already
 * on one, or prefers one. */
static void advise_on_gpus( parsec_context_t *parsec, parsec_tiled_matrix_t *A )
{
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
    dplasma_advise_data_on_device( parsec, dplasmaUpperLower, A,
                                   (parsec_tiled_matrix_unary_op_t)dplasma_advise_data_on_device_ops_2D, NULL );
#else
    (void)parsec; (void)A;
#endif
}

static const dplasma_enum_t laset_uplos[3]   = { dplasmaUpperLower, dplasmaUpper, dplasmaLower };
static const char          *laset_uplostr[3] = { "UpperLower", "Upper", "Lower" };

enum { OP_LACPY, OP_LASET, OP_LASCAL };

/* Runs one operation on B, on the CPU only if asked. */
static void
run_op( parsec_context_t *parsec, int op, dplasma_enum_t uplo,
        dplasma_complex64_t alpha, dplasma_complex64_t beta,
        parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B, int cpu_only )
{
    parsec_taskpool_t *tp;
    switch( op ) {
    case OP_LACPY:  tp = dplasma_zlacpy_New( uplo, A, B ); break;
    case OP_LASET:  tp = dplasma_zlaset_New( uplo, alpha, beta, B ); break;
    default:        tp = dplasma_zlascal_New( uplo, alpha, B ); break;
    }
    if( cpu_only ) {
        tp->devices_index_mask = 1<<0; /* Only CPU ! */
    }
    parsec_context_add_taskpool( parsec, tp );
    parsec_context_start( parsec );
    parsec_context_wait( parsec );
    switch( op ) {
    case OP_LACPY:  dplasma_zlacpy_Destruct( tp ); break;
    case OP_LASET:  dplasma_zlaset_Destruct( tp ); break;
    default:        dplasma_zlascal_Destruct( tp ); break;
    }
}

/* The LAPACK reference, computed on the arrays. */
static void
reference_lapack( int op, dplasma_enum_t uplo,
                  dplasma_complex64_t alpha, dplasma_complex64_t beta,
                  int m, int n, dplasma_complex64_t *bref, int ldb )
{
    if( OP_LASET == op ) {
        LAPACKE_zlaset_work( LAPACK_COL_MAJOR, dplasma_lapack_const( uplo ),
                             m, n, alpha, beta, bref, ldb );
        return;
    }
    for( int j = 0; j < n; j++ ) {
        int ibeg = (dplasmaLower == uplo) ? j : 0;
        int iend = (dplasmaUpper == uplo) ? dplasma_imin( j+1, m ) : m;
        for( int i = ibeg; i < iend; i++ ) {
            bref[(size_t)j * ldb + i] *= alpha;
        }
    }
}

/* Apply the operation to a copy of B0, on any device, and compare it to a
 * reference. laset must match exactly; lascal may round differently on the
 * device, by an ulp or two of each product. */
static int
check_op( parsec_context_t *parsec, int loud, int op, dplasma_enum_t uplo,
          dplasma_complex64_t alpha, dplasma_complex64_t beta,
          parsec_tiled_matrix_t *B0, parsec_tiled_matrix_t *B,
          parsec_tiled_matrix_t *Bref )
{
    double B0norm, tol;

    run_op( parsec, OP_LACPY, dplasmaUpperLower, 0., 0., B0, B, 1 );
    advise_on_gpus( parsec, B );
    run_op( parsec, op, uplo, alpha, beta, NULL, B, 0 );

    B0norm = dplasma_zlange( parsec, dplasmaMaxNorm, B0 );
    tol = (OP_LASET == op) ? 0. : 4. * DBL_EPSILON * cabs(alpha) * B0norm;
#if defined(PRECISION_s) || defined(PRECISION_c)
    if( OP_LASET != op ) tol = 4. * FLT_EPSILON * cabs(alpha) * B0norm;
#endif

    if( PARSEC_MATRIX_LAPACK == B->storage ) {
        const dplasma_complex64_t *b0 = ((parsec_matrix_block_cyclic_t *)B0)->mat;
        const dplasma_complex64_t *b  = ((parsec_matrix_block_cyclic_t *)B)->mat;
        dplasma_complex64_t *bref = ((parsec_matrix_block_cyclic_t *)Bref)->mat;
        int ldb = B->llm;
        double maxdiff = 0.;

        memcpy( bref, b0, (size_t)ldb * B->n * sizeof(dplasma_complex64_t) );
        reference_lapack( op, uplo, alpha, beta, B->m, B->n, bref, ldb );
        for( int j = 0; j < B->n; j++ ) {
            for( int i = 0; i < B->m; i++ ) {
                double d = cabs( b[(size_t)j * ldb + i] - bref[(size_t)j * ldb + i] );
                maxdiff = (d > maxdiff) ? d : maxdiff;
            }
        }
        if( loud > 2 ) {
            printf("  max |B - Bref| = %e (tolerance %e)\n", maxdiff, tol);
        }
        return (maxdiff <= tol) ? 0 : 1;
    }

    run_op( parsec, OP_LACPY, dplasmaUpperLower, 0., 0., B0, Bref, 1 );
    run_op( parsec, op, uplo, alpha, beta, NULL, Bref, 1 );

    dplasma_zgeadd( parsec, dplasmaNoTrans, -1., Bref, 1., B );
    double Rnorm = dplasma_zlange( parsec, dplasmaMaxNorm, B );
    if( loud > 2 ) {
        printf("  ||B - Bref||_max = %e (tolerance %e)\n", Rnorm, tol);
    }
    return (Rnorm <= tol) ? 0 : 1;
}

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int info = 0;
    int Bseed = 2873;
    dplasma_complex64_t alpha = 0.43;
    dplasma_complex64_t beta  = -1.78;

#if defined(PRECISION_z) || defined(PRECISION_c)
    alpha -= I * 0.32;
    beta  += I * 0.21;
#endif

    /* Set defaults for non argv iparams */
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);

    LDA = max(LDA, M);

    for( int lapack = 0; lapack < 2; lapack++ ) {
        const char *layout = lapack ? "LAPACK" : "TILE";

        /* The LAPACK matrices are entirely local, as the reference works on
         * their arrays (see parsec_matrix_block_cyclic_lap_t in common.h). */
        if( lapack && nodes > 1 ) {
            if( rank == 0 ) {
                printf(" ---- TESTING ZLASET/ZLASCAL (LAPACK) ...... SKIPPED (single process only)\n");
            }
            continue;
        }

#define laset_matrix_init (lapack ? parsec_matrix_block_cyclic_lap_init : parsec_matrix_block_cyclic_init)
        typedef parsec_matrix_block_cyclic_t laset_matrix_t;
#define ALLOCATE_LASET_MATRIX(DC)                                                        \
        PASTE_CODE_ALLOCATE_MATRIX(DC, 1,                                                \
            laset_matrix, (&DC, PARSEC_MATRIX_COMPLEX_DOUBLE,                            \
                           lapack ? PARSEC_MATRIX_LAPACK : PARSEC_MATRIX_TILE,           \
                           rank, MB, NB, LDA, N, 0, 0,                                   \
                           M, N, P, nodes/P, KP, KQ, IP, JQ))
        ALLOCATE_LASET_MATRIX(dcB0);
        ALLOCATE_LASET_MATRIX(dcB);
        ALLOCATE_LASET_MATRIX(dcBref);
#undef ALLOCATE_LASET_MATRIX
#undef laset_matrix_init

        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcB0, Bseed );
        PASTE_CODE_REGISTER_MATRIX(dcB0);
        PASTE_CODE_REGISTER_MATRIX(dcB);
        PASTE_CODE_REGISTER_MATRIX(dcBref);

        for( int op = OP_LASET; op <= OP_LASCAL; op++ ) {
            for( int u = 0; u < 3; u++ ) {
                int rc = check_op( parsec, (rank == 0) ? loud : 0, op, laset_uplos[u],
                                   alpha, beta,
                                   (parsec_tiled_matrix_t *)&dcB0,
                                   (parsec_tiled_matrix_t *)&dcB,
                                   (parsec_tiled_matrix_t *)&dcBref );
                if( rank == 0 ) {
                    printf(" ---- TESTING %s (%s, %s) ...... %s\n",
                           (OP_LASET == op) ? "ZLASET" : "ZLASCAL",
                           laset_uplostr[u], layout, (0 == rc) ? "PASSED !" : "FAILED !");
                }
                info |= rc;
            }
        }

        PASTE_CODE_FREE_MATRIX(dcBref);
        PASTE_CODE_FREE_MATRIX(dcB);
        PASTE_CODE_FREE_MATRIX(dcB0);
    }

    cleanup_parsec(parsec, iparam);

    return info;
}
