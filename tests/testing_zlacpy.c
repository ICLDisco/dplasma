/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"

static const dplasma_enum_t lacpy_uplos[3]   = { dplasmaUpperLower, dplasmaUpper, dplasmaLower };
static const char          *lacpy_uplostr[3] = { "UpperLower", "Upper", "Lower" };

static void
run_zlacpy( parsec_context_t *parsec, dplasma_enum_t uplo,
            parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B, int cpu_only )
{
    parsec_taskpool_t *tp = dplasma_zlacpy_New( uplo, A, B );
    if( cpu_only ) {
        tp->devices_index_mask = 1<<0; /* Only CPU ! */
    }
    parsec_context_add_taskpool( parsec, tp );
    parsec_context_start( parsec );
    parsec_context_wait( parsec );
    dplasma_zlacpy_Destruct( tp );
}

/* Copy uplo of A into a copy of B0, on any device, and require the result to
 * match exactly a reference that still holds B0 outside of uplo. LAPACKE
 * computes the reference of a LAPACK matrix on the arrays themselves, so that
 * it does not share the conversions to and from the tiles with the result.
 * DPLASMA computes the reference of a tiled matrix on the CPU only. */
static int
check_zlacpy( parsec_context_t *parsec, int loud, dplasma_enum_t uplo,
              parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B0,
              parsec_tiled_matrix_t *B, parsec_tiled_matrix_t *Bref )
{
    run_zlacpy( parsec, dplasmaUpperLower, B0, B, 1 );
    run_zlacpy( parsec, uplo, A, B, 0 );

    if( PARSEC_MATRIX_LAPACK == B->storage ) {
        const dplasma_complex64_t *a  = ((parsec_matrix_block_cyclic_t *)A)->mat;
        const dplasma_complex64_t *b0 = ((parsec_matrix_block_cyclic_t *)B0)->mat;
        const dplasma_complex64_t *b  = ((parsec_matrix_block_cyclic_t *)B)->mat;
        dplasma_complex64_t *bref = ((parsec_matrix_block_cyclic_t *)Bref)->mat;
        int ldb = B->llm;
        long mismatches = 0;

        memcpy( bref, b0, (size_t)ldb * B->n * sizeof(dplasma_complex64_t) );
        LAPACKE_zlacpy_work( LAPACK_COL_MAJOR, dplasma_lapack_const( uplo ),
                             B->m, B->n, a, A->llm, bref, ldb );
        for( int j = 0; j < B->n; j++ ) {
            for( int i = 0; i < B->m; i++ ) {
                mismatches += (b[(size_t)j * ldb + i] != bref[(size_t)j * ldb + i]);
            }
        }
        if( loud > 2 ) {
            printf("  %ld elements of B differ from Bref\n", mismatches);
        }
        return (0 == mismatches) ? 0 : 1;
    }

    run_zlacpy( parsec, dplasmaUpperLower, B0, Bref, 1 );
    run_zlacpy( parsec, uplo, A, Bref, 1 );

    dplasma_zgeadd( parsec, dplasmaNoTrans, -1., Bref, 1., B );
    double Rnorm = dplasma_zlange( parsec, dplasmaMaxNorm, B );
    if( loud > 2 ) {
        printf("  ||B - Bref||_max = %e\n", Rnorm);
    }
    return (0. == Rnorm) ? 0 : 1;
}

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int info = 0;
    int Aseed = 3872;
    int Bseed = 2873;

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
                printf(" ---- TESTING ZLACPY (LAPACK) ...... SKIPPED (single process only)\n");
            }
            continue;
        }

        /* Both initializations take the same arguments; the LAPACK one also
         * sets the LAPACK tile datatype that the conversions rely on. */
#define lacpy_matrix_init (lapack ? parsec_matrix_block_cyclic_lap_init : parsec_matrix_block_cyclic_init)
        typedef parsec_matrix_block_cyclic_t lacpy_matrix_t;
#define ALLOCATE_LACPY_MATRIX(DC)                                                        \
        PASTE_CODE_ALLOCATE_MATRIX(DC, 1,                                                \
            lacpy_matrix, (&DC, PARSEC_MATRIX_COMPLEX_DOUBLE,                            \
                           lapack ? PARSEC_MATRIX_LAPACK : PARSEC_MATRIX_TILE,           \
                           rank, MB, NB, LDA, N, 0, 0,                                   \
                           M, N, P, nodes/P, KP, KQ, IP, JQ))
        ALLOCATE_LACPY_MATRIX(dcA);
        ALLOCATE_LACPY_MATRIX(dcB0);
        ALLOCATE_LACPY_MATRIX(dcB);
        ALLOCATE_LACPY_MATRIX(dcBref);
#undef ALLOCATE_LACPY_MATRIX
#undef lacpy_matrix_init

        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA,  Aseed );
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcB0, Bseed );

        for( int u = 0; u < 3; u++ ) {
            int rc = check_zlacpy( parsec, (rank == 0) ? loud : 0, lacpy_uplos[u],
                                   (parsec_tiled_matrix_t *)&dcA,
                                   (parsec_tiled_matrix_t *)&dcB0,
                                   (parsec_tiled_matrix_t *)&dcB,
                                   (parsec_tiled_matrix_t *)&dcBref );
            if( rank == 0 ) {
                printf(" ---- TESTING ZLACPY (%s, %s) ...... %s\n",
                       lacpy_uplostr[u], layout, (0 == rc) ? "PASSED !" : "FAILED !");
            }
            info |= rc;
        }

        PASTE_CODE_FREE_MATRIX(dcBref);
        PASTE_CODE_FREE_MATRIX(dcB);
        PASTE_CODE_FREE_MATRIX(dcB0);
        PASTE_CODE_FREE_MATRIX(dcA);
    }

    cleanup_parsec(parsec, iparam);

    return info;
}
