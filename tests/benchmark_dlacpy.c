/*
 * Copyright (c) 2026 NVIDIA Corporation. All rights reserved.
 *
 * Single-rank host-to-host FP64 copy. Run once per problem size, e.g.
 * DPLASMA_PEAK_GBS=307.2 ./benchmark_dlacpy -N 10000 -t 200 -c 16 -g 1 --nruns 9
 */
#include "common.h"
#include <time.h>

static double seconds(void)
{
    struct timespec stamp;
    clock_gettime(CLOCK_MONOTONIC, &stamp);
    return stamp.tv_sec + 1.e-9 * stamp.tv_nsec;
}

static int compare_seconds(const void *left, const void *right)
{
    double first = *(const double *)left, second = *(const double *)right;
    return (first > second) - (first < second);
}

static uint64_t gpu_task_count(void)
{
    uint64_t count = 0;
    for( unsigned int i = 0; i < parsec_nb_devices; ++i )
        if( parsec_mca_device_is_gpu(i) )
            count += parsec_mca_device_get(i)->executed_tasks;
    return count;
}

enum { COPY_MEMMOVE = -4, COPY_LAPACKE, COPY_DEFAULT };

int main(int argc, char **argv)
{
    int iparam[IPARAM_SIZEOF];
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);
    parsec_context_t *context = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);
    const char *peak_env = getenv("DPLASMA_PEAK_GBS");
    const double peak = peak_env ? strtod(peak_env, NULL) : 0.;
    const int workers = parsec_context_query(context, PARSEC_CONTEXT_QUERY_CORES);
    if( nodes != 1 || M <= 0 || N <= 0 || LDA != M || MB <= 0 || NB <= 0 ||
        (size_t)M > SIZE_MAX / sizeof(double) / N || (peak_env && !(peak > 0.)) ) {
        fprintf(stderr, "Use one rank, positive sizes, compact LAPACK arrays and a positive peak GB/s if supplied.\n");
        cleanup_parsec(context, iparam);
        return 1;
    }
    const size_t bytes = (size_t)M * N * sizeof(double);
    PASTE_CODE_ALLOCATE_MATRIX(source, 1, parsec_matrix_block_cyclic_lap,
        (&source, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_LAPACK, 0, MB, NB,
         M, N, 0, 0, M, N, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_ALLOCATE_MATRIX(dest, 1, parsec_matrix_block_cyclic_lap,
        (&dest, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_LAPACK, 0, MB, NB,
         M, N, 0, 0, M, N, 1, 1, 1, 1, 0, 0));
    double *samples = malloc((size_t)nruns * sizeof(*samples));
    int status = 1;
    if( !samples || !source.mat || !dest.mat )
        goto done;
    if( dplasma_dplrnt(context, 0, &source.super, 3872) ||
        dplasma_dlaset(context, dplasmaUpperLower, 0., 0., &dest.super) )
        goto done;
    PASTE_CODE_REGISTER_MATRIX(source);
    PASTE_CODE_REGISTER_MATRIX(dest);

    /* Ask for GPU execution without preloading. Data still starts on the
     * host and the timed call must return a host-readable result. */
    parsec_device_module_t *preferred = NULL;
    if( getenv("DPLASMA_BENCH_GPU") ) {
        for( unsigned int i = 0; i < parsec_nb_devices; ++i ) {
            if( parsec_mca_device_is_gpu(i) ) {
                preferred = parsec_mca_device_get(i);
                break;
            }
        }
        if( NULL == preferred ) {
            fprintf(stderr, "DPLASMA_BENCH_GPU requires an enabled GPU\n");
            goto done;
        }
        for( int i = 0; i < dest.super.nb_local_tiles; ++i ) {
            if( dest.super.data_map[i] )
                parsec_advise_data_on_device(dest.super.data_map[i], preferred->device_index,
                                             PARSEC_DEV_DATA_ADVICE_PREFERRED_DEVICE);
        }
    }

    double reference = 0.;
    printf("rows,cols,mb,nb,workers,runs,method,median_ms,GB_s,peak_pct,vs_memmove,gpu_tasks\n");
    for( int mode = COPY_MEMMOVE; ; mode = mode > 0 ? dplasma_imin(2 * mode, workers) : mode + 1 ) {
        const char *names[] = {"memmove", "LAPACKE", "default", "tiled", "auto", "serial"};
        char label[32];
        snprintf(label, sizeof(label), "regions_%d", mode);
        const char *method = mode <= 1 ? names[mode - COPY_MEMMOVE] : label;
        dplasma_args_t args = DPLASMA_ARGS_INITIALIZER;
        args.flags = DPLASMA_LACPY_REGIONS;
        args.lacpy.regions = mode;
        uint64_t gpu_tasks = 0;
        for( int trial = -2; trial < nruns; ++trial ) {
            /* An old result must never let an empty copy pass verification. */
            if( dplasma_dlaset(context, dplasmaUpperLower, 0., 0., &dest.super) )
                goto done;
            int rc = 0;
            uint64_t before = gpu_task_count();
            double start = seconds();
            switch( mode ) {
            case COPY_MEMMOVE:
                memmove(dest.mat, source.mat, bytes);
                break;
            case COPY_LAPACKE:
                rc = LAPACKE_dlacpy_work(LAPACK_COL_MAJOR, 'A', M, N, source.mat, M, dest.mat, M);
                break;
            case COPY_DEFAULT:
                rc = dplasma_dlacpy(context, dplasmaUpperLower, &source.super, &dest.super);
                break;
            default:
                rc = dplasma_dlacpy_ex(context, dplasmaUpperLower, &source.super, &dest.super, &args);
            }
            double elapsed = seconds() - start;
            uint64_t after = gpu_task_count();
            if( preferred && mode == COPY_DEFAULT && before == after ) {
                fprintf(stderr, "Requested GPU execution but no GPU task ran\n");
                goto done;
            }
            if( rc || memcmp(source.mat, dest.mat, bytes) ) {
                fprintf(stderr, "%s copy failed on trial %d (status %d)\n", method, trial, rc);
                goto done;
            }
            if( trial >= 0 ) {
                samples[trial] = elapsed;
                gpu_tasks += after - before;
            }
        }
        qsort(samples, nruns, sizeof(*samples), compare_seconds);
        double median = .5 * (samples[(nruns - 1) / 2] + samples[nruns / 2]);
        double bandwidth = 2.e-9 * bytes / median;
        if( mode == COPY_MEMMOVE )
            reference = median;
        printf("%d,%d,%d,%d,%d,%d,%s,%.6f,%.3f,", M, N, MB, NB, workers, nruns,
               method, median * 1.e3, bandwidth);
        if( peak > 0. )
            printf("%.2f", 100. * bandwidth / peak);
        printf(",%.3f,%llu\n", reference / median, (unsigned long long)gpu_tasks);
        fflush(stdout);
        if( mode == workers || (mode == COPY_DEFAULT && (preferred || getenv("DPLASMA_BENCH_DEFAULT_ONLY"))) )
            break;
    }
    status = 0;
done:
    free(samples);
    PASTE_CODE_FREE_MATRIX(dest);
    PASTE_CODE_FREE_MATRIX(source);
    cleanup_parsec(context, iparam);
    return status;
}
