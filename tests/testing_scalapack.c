/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * Call the exported ScaLAPACK bindings, not the underlying DPLASMA routines.
 * Keep a small dense reference on each rank, independent of the wrapper's
 * descriptor translation, redistribution and GPU transfers.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include <cblas.h>
#include <lapacke.h>
#include "parsec.h"
#include "parsec/mca/device/device.h"
#include "../tools/cscalapack/myscalapack.h"

#ifdef SCALAPACK_SUP_UNDERSCORE
#define parsec_init_wrapper_ parsec_init_wrapper
#define parsec_fini_wrapper_ parsec_fini_wrapper
#endif
extern void parsec_init_wrapper_(void);
extern void parsec_fini_wrapper_(void);

static int context, grid_rows, grid_cols, my_row, my_col;
static const double padding = -12345.;
enum { BLOCK = 64 };

typedef struct {
    int desc[9];
    int local_rows, local_cols;
    double *local, *reference;
} matrix_t;

static int global_index(int index, int coord, int processes)
{
    return (index / BLOCK * processes + coord) * BLOCK + index % BLOCK;
}

static matrix_t make_matrix(int rows, int cols, int seed, int symmetric)
{
    int block = BLOCK, source = 0;
    int local_rows = numroc_(&rows, &block, &my_row, &source, &grid_rows);
    int local_cols = numroc_(&cols, &block, &my_col, &source, &grid_cols);
    int stride = local_rows + 7 + seed;
    matrix_t matrix = {
        .desc = {1, context, rows, cols, BLOCK, BLOCK, 0, 0, stride},
        .local_rows = local_rows, .local_cols = local_cols,
        .local = malloc((size_t)stride * local_cols * sizeof(double)),
        .reference = malloc((size_t)rows * cols * sizeof(double))
    };
    if( !matrix.local || !matrix.reference ) MPI_Abort(MPI_COMM_WORLD, 1);
    for(int j = 0; j < cols; ++j) {
        for(int i = 0; i < rows; ++i) {
            /* Strict diagonal dominance also keeps unit triangular solves
             * well-conditioned. General inputs must distinguish A from A'. */
            int phase = symmetric ? i + j : 3*i + 7*j + i*j;
            matrix.reference[j*rows+i] = (i == j ? 2. : 0.) + sin(phase + seed) / rows;
        }
    }
    for(int j = 0; j < local_cols; ++j) {
        int col = global_index(j, my_col, grid_cols);
        for(int i = 0; i < stride; ++i) {
            int row = global_index(i, my_row, grid_rows);
            matrix.local[j*stride+i] = i < local_rows ? matrix.reference[col*rows+row] : padding;
        }
    }
    return matrix;
}

static void destroy_matrix(matrix_t *matrix)
{
    free(matrix->local);
    free(matrix->reference);
}

static int check_matrix(const char *name, const matrix_t *matrix, int qr)
{
    int rows = matrix->desc[2], cols = matrix->desc[3], stride = matrix->desc[8];
    int failed = 0;
    double *actual = calloc((size_t)rows * cols, sizeof(double));
    if( !actual ) MPI_Abort(MPI_COMM_WORLD, 1);
    for(int j = 0; j < matrix->local_cols; ++j) {
        int col = global_index(j, my_col, grid_cols);
        for(int i = 0; i < matrix->local_rows; ++i) {
            int row = global_index(i, my_row, grid_rows);
            actual[col*rows+row] = matrix->local[j*stride+i];
        }
        for(int i = matrix->local_rows; i < stride; ++i) {
            if( matrix->local[j*stride+i] != padding ) failed = 1;
        }
    }
    if( failed ) fprintf(stderr, "%s overwrote padding on grid rank (%d,%d)\n", name, my_row, my_col);
    MPI_Allreduce(MPI_IN_PLACE, actual, rows * cols, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    /* PDLATSQR exposes R, but not the tiled reflector factors. The sign
     * of each row of R may differ between tiled and unblocked QR. */
    for(int i = 0; i < rows && !failed; ++i) {
        double sign = 1.;
        if( qr && i < cols && signbit(actual[i*rows+i]) != signbit(matrix->reference[i*rows+i]) )
            sign = -1.;
        for(int j = qr ? i : 0; j < cols; ++j) {
            double expected = sign * matrix->reference[j*rows+i];
            double value = actual[j*rows+i];
            if( !isfinite(value) || !isfinite(expected) || fabs(value - expected) > 1.e-10 * (1. + fabs(expected)) ) {
                if( my_row == 0 && my_col == 0 )
                    fprintf(stderr, "%s(%d,%d): got %.17g, expected %.17g\n", name, i, j, value, expected);
                failed = 1;
                break;
            }
        }
    }
    free(actual);
    return failed;
}

static int test_potrf(char uplo)
{
    int order = 253, first = 1, info = -1;
    matrix_t factor = make_matrix(order, order, 1, 1);
    pdpotrf_(&uplo, &order, factor.local, &first, &first, factor.desc, &info);
    int failed = info != 0;
    failed |= LAPACKE_dpotrf(LAPACK_COL_MAJOR, uplo, order, factor.reference, order) != 0;
    failed |= check_matrix(uplo == 'L' ? "pdpotrf L" : "pdpotrf U", &factor, 0);
    destroy_matrix(&factor);
    return failed;
}

static int test_geqrf(int rows, int cols)
{
    int first = 1, info = -1, lwork = -1;
    double query = 0.;
    matrix_t factor = make_matrix(rows, cols, 1, 0);
    double *tau = calloc(cols, sizeof(double));
    if( !tau ) MPI_Abort(MPI_COMM_WORLD, 1);
    pdlatsqr_(&rows, &cols, factor.local, &first, &first, factor.desc, tau, &query, &lwork, &info);
    int failed = info != 0 || query != BLOCK * (factor.local_rows + factor.local_cols + BLOCK);
    MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if( failed ) {
        fprintf(stderr, "pdlatsqr workspace query failed: info=%d work=%g\n", info, query);
    } else {
        lwork = (int)query;
        double *work = malloc((size_t)lwork * sizeof(double));
        if( !work ) MPI_Abort(MPI_COMM_WORLD, 1);
        pdlatsqr_(&rows, &cols, factor.local, &first, &first, factor.desc, tau, work, &lwork, &info);
        failed |= info != 0;
        failed |= LAPACKE_dgeqrf(LAPACK_COL_MAJOR, rows, cols, factor.reference, rows, tau) != 0;
        char name[64];
        snprintf(name, sizeof(name), "pdlatsqr %dx%d", rows, cols);
        failed |= check_matrix(name, &factor, 1);
        free(work);
    }
    free(tau);
    destroy_matrix(&factor);
    return failed;
}

static int test_gemm(char trans_left, char trans_right, int offset)
{
    /* The aligned NN case exceeds the device pool in the low-memory test. */
    int rows = 509, cols = 445, inner = 317, first = offset + 1;
    double alpha = 0.75, beta = -0.5;
    matrix_t left = make_matrix((trans_left == 'N' ? rows : inner) + offset,
                                (trans_left == 'N' ? inner : rows) + offset, 1, 0);
    matrix_t right = make_matrix((trans_right == 'N' ? inner : cols) + offset,
                                 (trans_right == 'N' ? cols : inner) + offset, 2, 0);
    matrix_t product = make_matrix(rows + offset, cols + offset, 3, 0);
    pdgemm_(&trans_left, &trans_right, &rows, &cols, &inner, &alpha,
            left.local, &first, &first, left.desc, right.local, &first, &first, right.desc,
            &beta, product.local, &first, &first, product.desc);
    cblas_dgemm(CblasColMajor, trans_left == 'N' ? CblasNoTrans : CblasTrans,
                trans_right == 'N' ? CblasNoTrans : CblasTrans, rows, cols, inner, alpha,
                left.reference + offset*(left.desc[2]+1), left.desc[2],
                right.reference + offset*(right.desc[2]+1), right.desc[2], beta,
                product.reference + offset*(product.desc[2]+1), product.desc[2]);
    char name[64];
    snprintf(name, sizeof(name), "pdgemm %c%c offset %d", trans_left, trans_right, offset);
    int failed = check_matrix(name, &product, 0);
    destroy_matrix(&product);
    destroy_matrix(&right);
    destroy_matrix(&left);
    return failed;
}

static int test_triangular(int solve, char side, char uplo, char trans, char diag)
{
    int rows = 253, cols = 181, first = 1;
    int order = side == 'L' ? rows : cols;
    double alpha = -0.75;
    matrix_t factor = make_matrix(order, order, 1, 0);
    matrix_t rhs = make_matrix(rows, cols, 2, 0);
    (solve ? pdtrsm_ : pdtrmm_)(&side, &uplo, &trans, &diag, &rows, &cols, &alpha,
                                factor.local, &first, &first, factor.desc,
                                rhs.local, &first, &first, rhs.desc);
    (solve ? cblas_dtrsm : cblas_dtrmm)(CblasColMajor, side == 'L' ? CblasLeft : CblasRight,
            uplo == 'L' ? CblasLower : CblasUpper, trans == 'N' ? CblasNoTrans : CblasTrans,
            diag == 'N' ? CblasNonUnit : CblasUnit, rows, cols, alpha,
            factor.reference, order, rhs.reference, rows);
    char name[64];
    snprintf(name, sizeof(name), "%s %c%c%c%c", solve ? "pdtrsm" : "pdtrmm", side, uplo, trans, diag);
    int failed = check_matrix(name, &rhs, 0);
    destroy_matrix(&rhs);
    destroy_matrix(&factor);
    return failed;
}

static int run_cases(const char *routine)
{
    int failed = 0;
    if( !strcmp(routine, "potrf") ) {
        failed |= test_potrf('L');
        failed |= test_potrf('U');
    } else if( !strcmp(routine, "geqrf") ) {
        failed |= test_geqrf(253, 253);
        failed |= test_geqrf(317, 181);
        failed |= test_geqrf(181, 317);
    } else if( !strcmp(routine, "gemm") ) {
        for(int i = 0; i < 3; ++i)
            for(int j = 0; j < 3; ++j)
                failed |= test_gemm("NTC"[i], "NTC"[j], 0);
        /* Two consecutive redistributions on the same BLACS grid. */
        failed |= test_gemm('N', 'N', 7);
        failed |= test_gemm('N', 'N', 7);
    } else if( !strcmp(routine, "trmm") || !strcmp(routine, "trsm") ) {
        int solve = !strcmp(routine, "trsm");
        for(int i = 0; i < 2; ++i)
            for(int j = 0; j < 2; ++j)
                for(int k = 0; k < 3; ++k)
                    for(int l = 0; l < 2; ++l)
                        failed |= test_triangular(solve, "LR"[i], "LU"[j], "NTC"[k], "NU"[l]);
    } else {
        return 1;
    }
    return failed;
}

int main(int argc, char **argv)
{
    int provided, ranks;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    if( argc != 3 || (ranks != 1 && ranks != 4) ) {
        fprintf(stderr, "Expected a routine and device on one or four ranks\n");
        MPI_Finalize();
        return 1;
    }
    grid_rows = grid_cols = ranks == 4 ? 2 : 1;
    Cblacs_get(-1, 0, &context);
    Cblacs_gridinit(&context, "Row", grid_rows, grid_cols);
    Cblacs_gridinfo(context, &grid_rows, &grid_cols, &my_row, &my_col);
    parsec_init_wrapper_();
    int failed = run_cases(argv[1]);
    if( strcmp(argv[2], "cpu") != 0 ) {
        uint64_t gpu_tasks = 0;
        for(unsigned int i = 0; i < parsec_nb_devices; ++i)
            if( parsec_mca_device_is_gpu(i) ) gpu_tasks += parsec_mca_device_get(i)->executed_tasks;
        MPI_Allreduce(MPI_IN_PLACE, &gpu_tasks, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
        if( gpu_tasks == 0 ) {
            fprintf(stderr, "%s: no GPU tasks executed\n", argv[1]);
            failed = 1;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    parsec_fini_wrapper_();
    Cblacs_gridexit(context);
    Cblacs_exit(1);
    MPI_Finalize();
    return failed;
}
