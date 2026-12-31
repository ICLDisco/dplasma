/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * Exercise the layout used by ScaLAPACK without requiring BLACS. The
 * leading dimension, tile pitch and size of the final tile all differ.
 */
#include <float.h>
#include "common.h"
#include "parsec/mca/device/device.h"

/* Entries within the matrix may differ by 1e-10 relative to the reference, or
 * by absolute when it is positive; the padding rows must be unchanged. */
static int compare_within(const char *operation, const double *actual, const double *reference,
                          int order, int stride, double absolute)
{
    for(int j = 0; j < order; ++j) {
        for(int i = 0; i < stride; ++i) {
            size_t index = (size_t)j * stride + i;
            double tolerance = i >= order ? 0.
                             : absolute > 0. ? absolute : 1.e-10 * (1. + fabs(reference[index]));
            if( !isfinite(actual[index]) || fabs(actual[index] - reference[index]) > tolerance ) {
                fprintf(stderr, "%s(%d,%d): got %.17g, expected %.17g\n",
                        operation, i, j, actual[index], reference[index]);
                return 1;
            }
        }
    }
    return 0;
}

static int compare(const char *operation, const double *actual, const double *reference,
                   int order, int stride)
{
    return compare_within(operation, actual, reference, order, stride, 0.);
}

/* Backward error of matrix * solution = rhs, and padding rows of solution
 * unchanged. */
static int check_solve(const char *operation, const double *matrix, const double *solution,
                       const double *rhs, int order, int stride)
{
    size_t bytes = (size_t)stride * order * sizeof(double);
    double *residual = malloc(bytes);
    double norm_residual = 0., norm_matrix = 0., norm_solution = 0.;
    memcpy(residual, rhs, bytes);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, order, order, order, 1.,
                matrix, stride, solution, stride, -1., residual, stride);
    for(int j = 0; j < order; ++j) {
        for(int i = 0; i < stride; ++i) {
            size_t index = (size_t)j * stride + i;
            if( i >= order ) {
                if( solution[index] != rhs[index] ) {
                    fprintf(stderr, "%s(%d,%d): padding changed to %.17g\n", operation, i, j, solution[index]);
                    free(residual);
                    return 1;
                }
                continue;
            }
            norm_residual = fmax(norm_residual, fabs(residual[index]));
            norm_matrix   = fmax(norm_matrix,   fabs(matrix[index]));
            norm_solution = fmax(norm_solution, fabs(solution[index]));
        }
    }
    free(residual);
    double error = norm_residual / (norm_matrix * norm_solution * order * DBL_EPSILON);
    if( !isfinite(error) || error > 60. ) {
        fprintf(stderr, "%s: backward error %g\n", operation, error);
        return 1;
    }
    return 0;
}

static uint64_t gpu_executed_tasks(void)
{
    uint64_t tasks = 0;
    for(unsigned int i = 0; i < parsec_nb_devices; ++i)
        if( parsec_mca_device_is_gpu(i) ) tasks += parsec_mca_device_get(i)->executed_tasks;
    return tasks;
}

int main(int argc, char **argv)
{
    int iparam[IPARAM_SIZEOF];
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 128, 128);
    parsec_context_t *parsec = setup_parsec(argc, argv, iparam);
    const int order = iparam[IPARAM_N], block = iparam[IPARAM_NB];
    const int stride = order + 13;
    const size_t bytes = (size_t)stride * order * sizeof(double);
    parsec_matrix_block_cyclic_t factor, rhs, product;
    parsec_matrix_block_cyclic_t *matrices[] = { &factor, &rhs, &product };
    double *reference[3];
    int failed = 0;

    if( iparam[IPARAM_NNODES] != 1 ) {
        fprintf(stderr, "The LAPACK layout test requires one rank\n");
        cleanup_parsec(parsec, iparam);
        return 1;
    }
    for(int k = 0; k < 3; ++k) {
        parsec_matrix_block_cyclic_t *matrix = matrices[k];
        parsec_matrix_block_cyclic_lapack_init(matrix, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_LAPACK,
            0, block, block, order, order, 0, 0, order, order, 1, 1, 1, 1, 0, 0, stride, order);
        matrix->mat = parsec_data_allocate(bytes);
        reference[k] = malloc(bytes);
        for(int j = 0; j < order; ++j) {
            for(int i = 0; i < stride; ++i) {
                double value = k == 0 ? (i == j ? order : 0.) + cos(i + j)
                                      : sin(i + 13*j + k);
                reference[k][(size_t)j * stride + i] = i < order ? value : -12345.;
            }
        }
        memcpy(matrix->mat, reference[k], bytes);
        int rc = parsec_data_collection_register_memory(&matrix->super.super, bytes, PARSEC_DEVICES_ALL);
        PARSEC_CHECK_ERROR(rc, "register LAPACK matrix");
    }

    failed |= dplasma_dgemm(parsec, dplasmaNoTrans, dplasmaNoTrans, 0.75,
                            &factor.super, &rhs.super, 0.5, &product.super);
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, order, order, order, 0.75,
                reference[0], stride, reference[1], stride, 0.5, reference[2], stride);
    failed |= compare("gemm", product.mat, reference[2], order, stride);

    failed |= dplasma_dpotrf(parsec, dplasmaLower, &factor.super);
    failed |= LAPACKE_dpotrf(LAPACK_COL_MAJOR, 'L', order, reference[0], stride);
    failed |= compare("potrf", factor.mat, reference[0], order, stride);

    failed |= dplasma_dtrmm(parsec, dplasmaLeft, dplasmaLower, dplasmaNoTrans, dplasmaNonUnit,
                           1., &factor.super, &rhs.super);
    cblas_dtrmm(CblasColMajor, CblasLeft, CblasLower, CblasNoTrans, CblasNonUnit,
                order, order, 1., reference[0], stride, reference[1], stride);
    failed |= compare("trmm", rhs.mat, reference[1], order, stride);

    failed |= dplasma_dtrsm(parsec, dplasmaRight, dplasmaLower, dplasmaTrans, dplasmaNonUnit,
                           1., &factor.super, &rhs.super);
    cblas_dtrsm(CblasColMajor, CblasRight, CblasLower, CblasTrans, CblasNonUnit,
                order, order, 1., reference[0], stride, reference[1], stride);
    failed |= compare("trsm", rhs.mat, reference[1], order, stride);

    /* LU with partial pivoting of product, then product X = rhs solved in
     * place. The trailing updates of both run on the device. product is
     * restored afterwards for the QR below. */
    PASTE_CODE_ALLOCATE_MATRIX(saved, 1,
        parsec_matrix_block_cyclic, (&saved, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     0, block, block, order, order, 0, 0,
                                     order, order, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_REGISTER_MATRIX(saved);
    failed |= dplasma_dlacpy(parsec, dplasmaUpperLower, &product.super, &saved.super);
    PASTE_CODE_ALLOCATE_MATRIX(pivots, 1,
        parsec_matrix_block_cyclic, (&pivots, PARSEC_MATRIX_INTEGER, PARSEC_MATRIX_TILE,
                                     0, 1, block, 1, order, 0, 0, 1, order, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_REGISTER_MATRIX(pivots);
    failed |= dplasma_dgetrf_ptgpanel(parsec, &product.super, &pivots.super);
    failed |= dplasma_dtrsmpl_ptgpanel(parsec, &product.super, &pivots.super, &rhs.super);
    failed |= dplasma_dtrsm(parsec, dplasmaLeft, dplasmaUpper, dplasmaNoTrans, dplasmaNonUnit,
                            1., &product.super, &rhs.super);
    failed |= check_solve("getrf_ptgpanel", reference[2], rhs.mat, reference[1], order, stride);
    PASTE_CODE_FREE_MATRIX(pivots);
    failed |= dplasma_dlacpy(parsec, dplasmaUpperLower, &saved.super, &product.super);
    PASTE_CODE_FREE_MATRIX(saved);

    /* QR of product, with Q built in rhs by ORGQR and then multiplied by its
     * transpose with ORMQR: Q R must give product back and Q^T Q the identity.
     * The trailing updates of all three run on the device. */
    const int ib = 32, tiles = (order + block - 1) / block;
    PASTE_CODE_ALLOCATE_MATRIX(tfactor, 1,
        parsec_matrix_block_cyclic, (&tfactor, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     0, ib, block, tiles * ib, order, 0, 0,
                                     tiles * ib, order, 1, 1, 1, 1, 0, 0));
    double *qr = malloc(bytes);
    double largest = 0.;
    for(int j = 0; j < order; ++j)
        for(int i = 0; i < order; ++i)
            largest = fmax(largest, fabs(reference[2][(size_t)j * stride + i]));
    failed |= dplasma_dlaset(parsec, dplasmaUpperLower, 0., 0., &tfactor.super);
    PASTE_CODE_REGISTER_MATRIX(tfactor);
    failed |= dplasma_dgeqrf(parsec, &product.super, &tfactor.super);
    failed |= dplasma_dlaset(parsec, dplasmaUpperLower, 0., 1., &rhs.super);
    failed |= dplasma_dorgqr(parsec, &product.super, &tfactor.super, &rhs.super);
    memcpy(qr, rhs.mat, bytes);
    cblas_dtrmm(CblasColMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit,
                order, order, 1., product.mat, stride, qr, stride);
    failed |= compare_within("geqrf+orgqr", qr, reference[2], order, stride,
                             1.e-13 * order * largest);
    failed |= dplasma_dormqr(parsec, dplasmaLeft, dplasmaTrans,
                             &product.super, &tfactor.super, &rhs.super);
    for(int j = 0; j < order; ++j)
        for(int i = 0; i < order; ++i)
            qr[(size_t)j * stride + i] = (i == j) ? 1. : 0.;
    failed |= compare_within("ormqr", rhs.mat, qr, order, stride, 1.e-13 * order);
    free(qr);
    PASTE_CODE_FREE_MATRIX(tfactor);

    uint64_t gpu_tasks = gpu_executed_tasks();
    if( (iparam[IPARAM_NGPUS] > 0) && !gpu_tasks ) {
        fprintf(stderr, "No LAPACK tasks ran on the GPU\n");
        failed = 1;
    }

    /* Memory that no GPU can use runs on the CPU, in the caller's array. The
     * startup of the taskpool checks the registration again, so the same
     * memory registered after the taskpool is built runs on the GPU. */
    {
        parsec_matrix_block_cyclic_t plain[3];
        double *expected = malloc(bytes);
        for(int k = 0; k < 3; ++k) {
            parsec_matrix_block_cyclic_lapack_init(&plain[k], PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_LAPACK,
                0, block, block, order, order, 0, 0, order, order, 1, 1, 1, 1, 0, 0, stride, order);
            plain[k].mat = malloc(bytes);
            for(int j = 0; j < order; ++j)
                for(int i = 0; i < stride; ++i)
                    ((double*)plain[k].mat)[(size_t)j * stride + i] = i < order ? cos(i + 7*j + k) : -12345.;
        }
        memcpy(expected, plain[2].mat, bytes);
        for(int pass = 0; pass < 2; ++pass) {
            cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, order, order, order, 0.75,
                        plain[0].mat, stride, plain[1].mat, stride, 0.5, expected, stride);
            parsec_taskpool_t *tp = dplasma_dgemm_New(dplasmaNoTrans, dplasmaNoTrans, 0.75,
                                                      &plain[0].super, &plain[1].super, 0.5, &plain[2].super);
            if( 1 == pass ) {
                for(int k = 0; k < 3; ++k) {
                    int rc = parsec_data_collection_register_memory(&plain[k].super.super, bytes, PARSEC_DEVICES_ALL);
                    PARSEC_CHECK_ERROR(rc, "register LAPACK matrix");
                }
            }
            PARSEC_CHECK_ERROR(parsec_context_add_taskpool(parsec, tp), "parsec_context_add_taskpool");
            PARSEC_CHECK_ERROR(parsec_context_start(parsec), "parsec_context_start");
            PARSEC_CHECK_ERROR(parsec_context_wait(parsec), "parsec_context_wait");
            dplasma_dgemm_Destruct(tp);
            failed |= compare(0 == pass ? "gemm (unregistered)" : "gemm (registered after New)",
                              plain[2].mat, expected, order, stride);
            uint64_t new_gpu_tasks = gpu_executed_tasks() - gpu_tasks;
            gpu_tasks += new_gpu_tasks;
            if( (0 == pass) && new_gpu_tasks ) {
                fprintf(stderr, "gemm on memory that no GPU can use ran on a GPU\n");
                failed = 1;
            }
            if( (1 == pass) && (iparam[IPARAM_NGPUS] > 0) && !new_gpu_tasks ) {
                fprintf(stderr, "gemm on memory registered after New did not run on a GPU\n");
                failed = 1;
            }
        }
        for(int k = 0; k < 3; ++k) {
            int rc = parsec_data_collection_unregister_memory(&plain[k].super.super, PARSEC_DEVICES_ALL);
            PARSEC_CHECK_ERROR(rc, "unregister LAPACK matrix");
            free(plain[k].mat);
            parsec_tiled_matrix_destroy(&plain[k].super);
        }
        free(expected);
    }
    for(int k = 0; k < 3; ++k) {
        int rc = parsec_data_collection_unregister_memory(&matrices[k]->super.super, PARSEC_DEVICES_ALL);
        PARSEC_CHECK_ERROR(rc, "unregister LAPACK matrix");
        parsec_data_free(matrices[k]->mat);
        parsec_tiled_matrix_destroy(&matrices[k]->super);
        free(reference[k]);
    }
    cleanup_parsec(parsec, iparam);
    return failed != 0;
}
