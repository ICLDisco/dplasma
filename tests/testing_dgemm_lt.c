/*
 * Experimental single-GPU, full-tile FP64 NN SUMMA tuner.
 * Compare whole taskpools, not individual launches. See tests/cublaslt.md.
 */
#include "common.h"
#include "dplasma/types_lapack.h"
#include "dplasmaaux.h"
#include "dplasmaaux_cuda.h"
#include "dgemm_NN_summa.h"
#include <cublasLt.h>
#include <cuda_runtime_api.h>
#include <inttypes.h>

#define CHECK_LT(call) do {                                                \
    cublasStatus_t status = (call);                                         \
    if (status != CUBLAS_STATUS_SUCCESS)                                    \
        parsec_fatal("%s: cuBLAS status %d", #call, (int)status);           \
} while (0)

typedef struct {
    struct dplasma_cuda_gemm_plan base;
    cublasLtHandle_t handle;
    cublasLtMatmulDesc_t operation;
    cublasLtMatrixLayout_t layout;
    const cublasLtMatmulAlgo_t *algorithm;
    int tile;
} lt_plan_t;

static cublasStatus_t submit(const struct dplasma_cuda_gemm_plan *base,
                             cudaStream_t stream, int rows, int columns, int inner,
                             const void *alpha, const void *left, int ld_left,
                             const void *right, int ld_right,
                             const void *beta, void *output, int ld_output)
{
    const lt_plan_t *plan = (const lt_plan_t *)base;
    if (rows != plan->tile || columns != rows || inner != rows ||
        ld_left != rows || ld_right != rows || ld_output != rows)
        parsec_fatal("Unexpected DGEMM tile layout");

    /* The plan is read-only until completion. No workspace shared across streams. */
    return cublasLtMatmul(plan->handle, plan->operation, alpha, left, plan->layout,
                          right, plan->layout, beta, output, plan->layout,
                          output, plan->layout, plan->algorithm, NULL, 0, stream);
}

static void describe(const cublasLtMatmulAlgo_t *algorithm)
{
    int32_t family;
    uint32_t tile, stages, swizzle;
    uint16_t inner;
    size_t written;
#define GET_FIELD(field, value) CHECK_LT(cublasLtMatmulAlgoConfigGetAttribute( \
    algorithm, CUBLASLT_ALGO_CONFIG_##field, &value, sizeof(value), &written))
    GET_FIELD(ID, family);
    GET_FIELD(TILE_ID, tile);
    GET_FIELD(STAGES_ID, stages);
    GET_FIELD(INNER_SHAPE_ID, inner);
    GET_FIELD(CTA_SWIZZLING, swizzle);
#undef GET_FIELD
    printf("algorithm=%d tile_id=%u stages_id=%u inner_id=%u swizzle=%u ",
           family, tile, stages, inner, swizzle);
}

static void run_summa(parsec_context_t *context, parsec_tiled_matrix_t *left,
                      parsec_tiled_matrix_t *right, parsec_tiled_matrix_t *output,
                      double alpha, double beta, lt_plan_t *plan, int resident)
{
    parsec_taskpool_t *pool = dplasma_dgemm_New(dplasmaNoTrans, dplasmaNoTrans,
                                               alpha, left, right, beta, output);
    parsec_dgemm_NN_summa_taskpool_t *summa = (parsec_dgemm_NN_summa_taskpool_t *)pool;
    if (NULL == pool || summa->_g_gemm_type != DPLASMA_DGEMM_NN_SUMMA)
        parsec_fatal("Expected NN SUMMA; use a smaller matrix");
    summa->_g_keep_output_on_device = resident;
    summa->_g_cuda_plan = plan ? &plan->base : NULL;
    PARSEC_CHECK_ERROR(parsec_context_add_taskpool(context, pool), "enqueue SUMMA");
    dplasma_wait_until_completion(context);
    dplasma_dgemm_Destruct(pool);
}

/* The one-rank full-tile layout is column-major both within and across tiles. */
static double host_value(const parsec_matrix_block_cyclic_t *matrix, int row, int column)
{
    const int tile = matrix->super.mb;
    size_t index = row / tile + (size_t)(column / tile) * matrix->super.mt;
    return ((const double *)matrix->mat)[index * matrix->super.bsiz +
                                         (column % tile) * tile + row % tile];
}

static int compare_times(const void *left, const void *right)
{
    double first = *(const double *)left, second = *(const double *)right;
    return (first > second) - (first < second);
}

static double benchmark(parsec_context_t *context, parsec_device_module_t *device,
                        int order, int tile, int runs, lt_plan_t *plan)
{
    const double alpha = 0.51, beta = -0.42;
    const int tiles = order / tile;
    const uint64_t tasks = (uint64_t)tiles * tiles * tiles;
    double *times = calloc(runs, sizeof(*times));
    if (!times) parsec_fatal("Cannot allocate timing samples");

#define MAKE_MATRIX(matrix, seed)                                          \
    PASTE_CODE_ALLOCATE_MATRIX(matrix, 1, parsec_matrix_block_cyclic,       \
        (&matrix, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE, 0, tile, tile, \
         order, order, 0, 0, order, order, 1, 1, 1, 1, 0, 0));             \
    if (!matrix.mat) parsec_fatal("Cannot allocate " #matrix);              \
    dplasma_dplrnt(context, 0, &matrix.super, seed);                        \
    PASTE_CODE_REGISTER_MATRIX(matrix)
    MAKE_MATRIX(left, 3872);
    MAKE_MATRIX(right, 4674);
    MAKE_MATRIX(output, 2873);
#undef MAKE_MATRIX

    enum { samples = 64 };
    long double expected[samples];
    for (int index = 0; index < samples; ++index) {
        int row = (int64_t)index * (order - 1) / (samples - 1);
        int column = (int64_t)((37 * index) % samples) * (order - 1) / (samples - 1);
        long double dot = 0;
        for (int inner = 0; inner < order; ++inner)
            dot += (long double)host_value(&left, row, inner) * host_value(&right, inner, column);
        expected[index] = host_value(&output, row, column);
        for (int run = 0; run <= runs; ++run)
            expected[index] = alpha * dot + beta * expected[index];
    }

    /* The first call fills GPU memory. Only the subsequent calls are timed. */
    for (int run = 0; run <= runs; ++run) {
        parsec_devices_reset_load(context);
        uint64_t before_in = device->data_in_from_device[0];
        uint64_t before_out = device->data_out_to_host;
        uint64_t before_tasks = device->executed_tasks;
        double start = get_cur_time();
        run_summa(context, &left.super, &right.super, &output.super, alpha, beta, plan, 1);
        double elapsed = get_cur_time() - start;
        if (device->executed_tasks - before_tasks != tasks)
            parsec_fatal("Not all %" PRIu64 " DGEMM tasks ran on the GPU", tasks);
        if (run == 0) continue;
        if (device->data_in_from_device[0] != before_in || device->data_out_to_host != before_out)
            parsec_fatal("Transfers during timed DGEMM; reduce the matrix size");
        times[run - 1] = elapsed;
    }

    /* Restore the ordinary output edge with C <- 0 AB + C, outside timing. */
    uint64_t before_out = device->data_out_to_host;
    run_summa(context, &left.super, &right.super, &output.super, 0., 1., NULL, 0);
    if (device->data_out_to_host - before_out != (uint64_t)order * order * sizeof(double))
        parsec_fatal("Incomplete output writeback");
    for (int index = 0; index < samples; ++index) {
        int row = (int64_t)index * (order - 1) / (samples - 1);
        int column = (int64_t)((37 * index) % samples) * (order - 1) / (samples - 1);
        double actual = host_value(&output, row, column);
        if (!isfinite(actual) || fabsl(actual - expected[index]) > 1.e-10L * (1 + fabsl(expected[index])))
            parsec_fatal("DGEMM mismatch at (%d,%d): %.17g vs %.17Lg", row, column, actual, expected[index]);
    }
    parsec_devices_release_memory();
    PASTE_CODE_FREE_MATRIX(left);
    PASTE_CODE_FREE_MATRIX(right);
    PASTE_CODE_FREE_MATRIX(output);
    qsort(times, runs, sizeof(*times), compare_times);
    double elapsed = (times[(runs - 1) / 2] + times[runs / 2]) / 2.;
    free(times);
    return elapsed;
}

int main(int argc, char **argv)
{
    int iparam[IPARAM_SIZEOF];
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 768, 768);
    parsec_context_t *context = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);
    int visible;
    if (nodes != 1 || gpus != 1 || cudaGetDeviceCount(&visible) != cudaSuccess || visible != 1 ||
        M != N || K != N || MB != NB || NB <= 0 || N <= 0 || N % NB || check)
        parsec_fatal("Require one rank, one visible CUDA GPU, -g 1, M=N=K, full square tiles and no -x");
    parsec_device_module_t *device = NULL;
    for (unsigned index = 1; index < parsec_nb_devices; ++index)
        if (parsec_mca_device_get(index)->type == PARSEC_DEV_CUDA)
            device = parsec_mca_device_get(index);
    if (!device) parsec_fatal("No PaRSEC CUDA device");

    lt_plan_t plan = { .base.submit = submit, .tile = NB };
    CHECK_LT(cublasLtCreate(&plan.handle));
    CHECK_LT(cublasLtMatmulDescCreate(&plan.operation, CUBLAS_COMPUTE_64F, CUDA_R_64F));
    CHECK_LT(cublasLtMatrixLayoutCreate(&plan.layout, CUDA_R_64F, NB, NB, NB));
    cublasLtMatmulPreference_t preference;
    CHECK_LT(cublasLtMatmulPreferenceCreate(&preference));
    enum { capacity = 256 };
    cublasLtMatmulHeuristicResult_t candidates[capacity];
    int count;
    CHECK_LT(cublasLtMatmulAlgoGetHeuristic(plan.handle, plan.operation, plan.layout,
             plan.layout, plan.layout, plan.layout, preference, capacity, candidates, &count));
    CHECK_LT(cublasLtMatmulPreferenceDestroy(preference));

    int selected = -1;
    const char *choice = getenv("DPLASMA_LT_CANDIDATE");
    if (choice) {
        char *end;
        long value = strtol(choice, &end, 10);
        if (end == choice || *end || value < 0 || value > count)
            parsec_fatal("DPLASMA_LT_CANDIDATE must be 0 (cuBLAS) or 1..%d", count);
        selected = (int)value;
    }
    printf("NN DGEMM N=%d NB=%d runs=%d cuBLASLt=%zu\n", N, NB, nruns, cublasLtGetVersion());
    int best = -1;
    double fastest = 0.;
    for (int candidate = 0; candidate <= count; ++candidate) {
        if (selected >= 0 && selected != candidate) continue;
        if (candidate) {
            cublasLtMatmulHeuristicResult_t *result = &candidates[candidate - 1];
            if (result->state != CUBLAS_STATUS_SUCCESS || result->workspaceSize != 0) {
                fprintf(stderr, "Skipping unsupported candidate %d\n", candidate);
                continue;
            }
            plan.algorithm = &result->algo;
        }
        double elapsed = benchmark(context, device, N, NB, nruns, candidate ? &plan : NULL);
        printf("candidate=%d ", candidate);
        if (candidate) describe(plan.algorithm);
        else printf("cuBLAS ");
        printf("median=%.6f s  %.3f TFLOP/s\n", elapsed, 2.e-12 * N * N * N / elapsed);
        if (best < 0 || elapsed < fastest) {
            best = candidate;
            fastest = elapsed;
        }
    }
    if (best >= 0) printf("Best measured candidate: %d\n", best);
    CHECK_LT(cublasLtMatrixLayoutDestroy(plan.layout));
    CHECK_LT(cublasLtMatmulDescDestroy(plan.operation));
    CHECK_LT(cublasLtDestroy(plan.handle));
    cleanup_parsec(context, iparam);
    return best < 0 ? EXIT_FAILURE : EXIT_SUCCESS;
}
