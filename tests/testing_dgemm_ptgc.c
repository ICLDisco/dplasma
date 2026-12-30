/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * C = alpha A B + beta C (no transpose), with the DAG of zgemm_NN.jdf built
 * through the programmatic PTG construction API (ptg_construct.h) instead of
 * jdf2c, compared with the JDF version of the same DAG and with the one
 * dplasma_dgemm() selects.
 */

#include <string.h>

#include "common.h"
#include "dplasmaaux.h"
#include "floputils.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"
#include "parsec/interfaces/ptg/ptg_construct.h"

/* What zgemm_NN.jdf has as globals */
typedef struct {
    double                   alpha, beta;
    parsec_tiled_matrix_t   *A, *B, *C;
    int                      lookP, lookQ;
    int                      fA, fB, fC;      /* flow_index of the flows of GEMM */
    int                      fRA, fRB;        /* flow_index of the data flow of READ_A, READ_B */
    parsec_arena_datatype_t  adt;
#if defined(DPLASMA_HAVE_CUDA)
    parsec_info_id_t         cuda_handles;
#endif
} gemm_globals_t;

#define G(tp) ((const gemm_globals_t*)parsec_ptg_taskpool_user_data(tp))

/* The locals, as task->locals[i]: READ_A(m, k), READ_B(k, n), GEMM(m, n, k) */
static int32_t loc0(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return l[0].value; }
static int32_t loc1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return l[1].value; }
static int32_t loc2(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return l[2].value; }

static int32_t A_mt1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)l; return G(tp)->A->mt - 1; }
static int32_t A_nt1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)l; return G(tp)->A->nt - 1; }
static int32_t B_mt1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)l; return G(tp)->B->mt - 1; }
static int32_t B_nt1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)l; return G(tp)->B->nt - 1; }
static int32_t C_mt1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)l; return G(tp)->C->mt - 1; }
static int32_t C_nt1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)l; return G(tp)->C->nt - 1; }
static int32_t C_mt(const parsec_taskpool_t *tp, const parsec_assignment_t *l)  { (void)l; return G(tp)->C->mt; }
static int32_t C_nt(const parsec_taskpool_t *tp, const parsec_assignment_t *l)  { (void)l; return G(tp)->C->nt; }

/* READ_A(m, k) */
static int32_t ra_k_ge_lookQ(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[1].value >= G(tp)->lookQ; }
static int32_t ra_k_minus_lookQ(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[1].value - G(tp)->lookQ; }
/* READ_B(k, n) */
static int32_t rb_k_ge_lookP(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[0].value >= G(tp)->lookP; }
static int32_t rb_k_minus_lookP(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[0].value - G(tp)->lookP; }
/* GEMM(m, n, k) */
static int32_t g_k_is_0(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return 0 == l[2].value; }
static int32_t g_k_not_0(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return 0 != l[2].value; }
static int32_t g_k_minus_1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return l[2].value - 1; }
static int32_t g_k_plus_1(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { (void)tp; return l[2].value + 1; }
static int32_t g_k_is_last(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[2].value == G(tp)->A->nt - 1; }
static int32_t g_k_not_last(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[2].value != G(tp)->A->nt - 1; }
static int32_t g_k_lt_nt_lookQ(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[2].value < G(tp)->A->nt - G(tp)->lookQ; }
static int32_t g_k_lt_nt_lookP(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[2].value < G(tp)->A->nt - G(tp)->lookP; }
static int32_t g_k_plus_lookQ(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[2].value + G(tp)->lookQ; }
static int32_t g_k_plus_lookP(const parsec_taskpool_t *tp, const parsec_assignment_t *l) { return l[2].value + G(tp)->lookP; }

/* The expressions shared by the task classes */
static const parsec_expr_t zero  = PARSEC_EXPR_CST(0);
static const parsec_expr_t l0    = PARSEC_EXPR_FN(loc0);
static const parsec_expr_t l1    = PARSEC_EXPR_FN(loc1);
static const parsec_expr_t l2    = PARSEC_EXPR_FN(loc2);
static const parsec_expr_t c_mt1 = PARSEC_EXPR_FN(C_mt1);
static const parsec_expr_t c_nt1 = PARSEC_EXPR_FN(C_nt1);
static const parsec_expr_t a_nt1 = PARSEC_EXPR_FN(A_nt1);
static const parsec_expr_t all_m = PARSEC_EXPR_RANGE(&zero, &c_mt1, 1);
static const parsec_expr_t all_n = PARSEC_EXPR_RANGE(&zero, &c_nt1, 1);

/* With -v=3: print the first task of each class and the last GEMM */
static int print_tasks = 0;

static int32_t eval_expr(const parsec_expr_t *expr, const parsec_task_t *task)
{
    if( PARSEC_EXPR_OP_CST == expr->op ) return expr->u_expr.cst;
    return expr->u_expr.v_func.func.inline_func_int32(task->taskpool, task->locals);
}

static void print_task(const parsec_task_t *task)
{
    char str[MAX_TASK_STRLEN];
    int first = 1, last = 1;
    for( int p = 0; p < task->task_class->nb_parameters; p++ ) {
        const parsec_symbol_t *sym = task->task_class->params[p];
        int32_t value = task->locals[sym->context_index].value;
        first &= (0 == value);
        last  &= (value == eval_expr(sym->max, task));
    }
    if( print_tasks && (first || (last && (0 == strcmp(task->task_class->name, "GEMM")))) )
        printf("task: %s\n", parsec_task_snprintf(str, MAX_TASK_STRLEN, task));
}

/* A task of tc with all locals 0 and no data, to compare the formats of the task classes */
static void print_task_class(parsec_taskpool_t *tp, const parsec_task_class_t *tc)
{
    char str[MAX_TASK_STRLEN];
    parsec_task_t task;

    memset(&task, 0, sizeof(task));
    task.taskpool = tp;
    task.task_class = tc;
    parsec_task_class_print(stdout, tp, tc);
    printf("  as a task: %s\n", parsec_task_snprintf(str, MAX_TASK_STRLEN, &task));
}

static parsec_hook_return_t read_body(parsec_execution_stream_t *es, parsec_task_t *task)
{
    (void)es;
    print_task(task);
    return PARSEC_HOOK_RETURN_DONE;
}

static parsec_hook_return_t gemm_body(parsec_execution_stream_t *es, parsec_task_t *task)
{
    const gemm_globals_t *g = G(task->taskpool);
    const int m = task->locals[0].value, n = task->locals[1].value, k = task->locals[2].value;
    const double *A = PARSEC_DATA_COPY_GET_PTR(task->data[g->fA].data_in);
    const double *B = PARSEC_DATA_COPY_GET_PTR(task->data[g->fB].data_in);
    double *C = PARSEC_DATA_COPY_GET_PTR(task->data[g->fC].data_in);
    double lbeta = (0 == k) ? g->beta : 1.0;
    (void)es;
    print_task(task);

    CORE_dgemm(dplasmaNoTrans, dplasmaNoTrans,
               CLEAN_MB(g->C, m), CLEAN_NB(g->C, n), CLEAN_NB(g->A, k),
               g->alpha, A, g->A->mb,
                         B, g->B->mb,
               lbeta,    C, g->C->mb);
    return PARSEC_HOOK_RETURN_DONE;
}

#if defined(DPLASMA_HAVE_CUDA)
static int32_t nb_cuda_gemm = 0;

/* The data are on the device, in data_out: submit the GEMM on the stream */
static int gemm_cuda_body(parsec_device_gpu_module_t *gpu_device, parsec_gpu_task_t *gpu_task,
                          parsec_gpu_exec_stream_t *gpu_stream)
{
    parsec_task_t *task = gpu_task->ec;
    const gemm_globals_t *g = G(task->taskpool);
    const int m = task->locals[0].value, n = task->locals[1].value, k = task->locals[2].value;
    const double *A = PARSEC_DATA_COPY_GET_PTR(task->data[g->fA].data_out);
    const double *B = PARSEC_DATA_COPY_GET_PTR(task->data[g->fB].data_out);
    double *C = PARSEC_DATA_COPY_GET_PTR(task->data[g->fC].data_out);
    double lbeta = (0 == k) ? g->beta : 1.0;
    dplasma_cuda_handles_t *handles = parsec_info_get(&gpu_stream->infos, g->cuda_handles);
    cublasStatus_t status;
    (void)gpu_device;
    print_task(task);
    parsec_atomic_fetch_inc_int32(&nb_cuda_gemm);

    assert(NULL != handles);
    cublasSetStream(handles->cublas_handle, ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream);
    status = cublasDgemm_v2(handles->cublas_handle, CUBLAS_OP_N, CUBLAS_OP_N,
                            CLEAN_MB(g->C, m), CLEAN_NB(g->C, n), CLEAN_NB(g->A, k),
                            &g->alpha, A, g->A->mb,
                                       B, g->B->mb,
                            &lbeta,    C, g->C->mb);
    DPLASMA_CUBLAS_CHECK_STATUS("cublasDgemm_v2 ", status, {return PARSEC_HOOK_RETURN_ERROR;});
    return PARSEC_HOOK_RETURN_DONE;
}
#endif  /* defined(DPLASMA_HAVE_CUDA) */

#define EXPRS(...) ((const parsec_expr_t * const []){ __VA_ARGS__ })

static parsec_dep_t *dep_task(parsec_task_class_t *tc, parsec_flow_t *flow, uint8_t dir, const parsec_expr_t *cond,
                              parsec_task_class_t *peer, const char *peer_flow, int nb, const parsec_expr_t * const *params)
{
    parsec_dep_t *dep = parsec_dep_new(tc);
    if( NULL != cond ) parsec_dep_set_cond(dep, cond);
    parsec_dep_set_task(dep, peer, peer_flow, nb, params);
    parsec_flow_add_dep(flow, dep, dir);
    return dep;
}

static parsec_dep_t *dep_data(parsec_task_class_t *tc, parsec_flow_t *flow, uint8_t dir, const parsec_expr_t *cond,
                              parsec_tiled_matrix_t *dc, int nb, const parsec_expr_t * const *indices)
{
    parsec_dep_t *dep = parsec_dep_new(tc);
    if( NULL != cond ) parsec_dep_set_cond(dep, cond);
    parsec_dep_set_data(dep, (parsec_data_collection_t*)dc, nb, indices);
    parsec_flow_add_dep(flow, dep, dir);
    return dep;
}

static parsec_taskpool_t *
dplasma_dgemm_ptgc_New(double alpha, parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B,
                       double beta, parsec_tiled_matrix_t *C)
{
    gemm_globals_t *g = calloc(1, sizeof(gemm_globals_t));
    parsec_taskpool_t *tp;
    parsec_task_class_t *ra, *rb, *gemm;
    parsec_flow_t *raA, *ractl, *rbB, *rbctl, *fA, *fB, *fC, *fctla, *fctlb;
    parsec_dep_t *dep;

    g->alpha = alpha; g->beta = beta;
    g->A = A; g->B = B; g->C = C;
    g->lookP = g->lookQ = dplasma_aux_getGEMMLookahead(C);
    dplasma_add2arena_rectangle(&g->adt, C->mb * C->nb * sizeof(double), PARSEC_ARENA_ALIGNMENT_SSE,
                                parsec_datatype_double_t, C->mb, C->nb, -1);

    tp = parsec_ptg_taskpool_new("dgemm_ptgc", g);
    parsec_ptg_taskpool_set_default_adt(tp, &g->adt);
    ra   = parsec_task_class_new(tp, "READ_A");
    rb   = parsec_task_class_new(tp, "READ_B");
    gemm = parsec_task_class_new(tp, "GEMM");

    /* READ_A(m, k) : descA(m, k) */
    parsec_task_class_add_params(ra, "m", PARSEC_PTG_ITER(&zero, parsec_expr_fn(tp, A_mt1)),
                                     "k", PARSEC_PTG_ITER(&zero, &a_nt1), NULL);
    parsec_task_class_set_affinity(ra, (parsec_data_collection_t*)A, 2, EXPRS(&l0, &l1));
    raA = parsec_flow_new(ra, "A", PARSEC_FLOW_ACCESS_READ);
    dep_data(ra, raA, PARSEC_SYM_IN, NULL, A, 2, EXPRS(&l0, &l1));
    dep_task(ra, raA, PARSEC_SYM_OUT, NULL, gemm, "A", 3, EXPRS(&l0, &all_n, &l1));
    ractl = parsec_flow_new(ra, "ctla", PARSEC_FLOW_ACCESS_NONE);
    dep = dep_task(ra, ractl, PARSEC_SYM_IN, parsec_expr_fn(tp, ra_k_ge_lookQ), gemm, "ctla", 3,
                   EXPRS(&l0, &all_n, parsec_expr_fn(tp, ra_k_minus_lookQ)));
    parsec_dep_set_ctl_gather(dep, parsec_expr_fn(tp, C_nt));
    parsec_task_class_add_incarnation(ra, PARSEC_DEV_CPU, read_body);

    /* READ_B(k, n) : descB(k, n) */
    parsec_task_class_add_params(rb, "k", PARSEC_PTG_ITER(&zero, parsec_expr_fn(tp, B_mt1)),
                                     "n", PARSEC_PTG_ITER(&zero, parsec_expr_fn(tp, B_nt1)), NULL);
    parsec_task_class_set_affinity(rb, (parsec_data_collection_t*)B, 2, EXPRS(&l0, &l1));
    rbB = parsec_flow_new(rb, "B", PARSEC_FLOW_ACCESS_READ);
    dep_data(rb, rbB, PARSEC_SYM_IN, NULL, B, 2, EXPRS(&l0, &l1));
    dep_task(rb, rbB, PARSEC_SYM_OUT, NULL, gemm, "B", 3, EXPRS(&all_m, &l1, &l0));
    rbctl = parsec_flow_new(rb, "ctlb", PARSEC_FLOW_ACCESS_NONE);
    dep = dep_task(rb, rbctl, PARSEC_SYM_IN, parsec_expr_fn(tp, rb_k_ge_lookP), gemm, "ctlb", 3,
                   EXPRS(&all_m, &l1, parsec_expr_fn(tp, rb_k_minus_lookP)));
    parsec_dep_set_ctl_gather(dep, parsec_expr_fn(tp, C_mt));
    parsec_task_class_add_incarnation(rb, PARSEC_DEV_CPU, read_body);

    /* GEMM(m, n, k) : descC(m, n) */
    parsec_task_class_add_params(gemm, "m", PARSEC_PTG_ITER(&zero, &c_mt1),
                                       "n", PARSEC_PTG_ITER(&zero, &c_nt1),
                                       "k", PARSEC_PTG_ITER(&zero, &a_nt1), NULL);
    parsec_task_class_set_affinity(gemm, (parsec_data_collection_t*)C, 2, EXPRS(&l0, &l1));
    fA = parsec_flow_new(gemm, "A", PARSEC_FLOW_ACCESS_READ);
    dep_task(gemm, fA, PARSEC_SYM_IN, NULL, ra, "A", 2, EXPRS(&l0, &l2));
    fB = parsec_flow_new(gemm, "B", PARSEC_FLOW_ACCESS_READ);
    dep_task(gemm, fB, PARSEC_SYM_IN, NULL, rb, "B", 2, EXPRS(&l2, &l1));
    fC = parsec_flow_new(gemm, "C", PARSEC_FLOW_ACCESS_RW);
    dep_data(gemm, fC, PARSEC_SYM_IN, parsec_expr_fn(tp, g_k_is_0), C, 2, EXPRS(&l0, &l1));
    dep_task(gemm, fC, PARSEC_SYM_IN, parsec_expr_fn(tp, g_k_not_0), gemm, "C", 3,
             EXPRS(&l0, &l1, parsec_expr_fn(tp, g_k_minus_1)));
    dep_data(gemm, fC, PARSEC_SYM_OUT, parsec_expr_fn(tp, g_k_is_last), C, 2, EXPRS(&l0, &l1));
    dep_task(gemm, fC, PARSEC_SYM_OUT, parsec_expr_fn(tp, g_k_not_last), gemm, "C", 3,
             EXPRS(&l0, &l1, parsec_expr_fn(tp, g_k_plus_1)));
    fctla = parsec_flow_new(gemm, "ctla", PARSEC_FLOW_ACCESS_NONE);
    dep_task(gemm, fctla, PARSEC_SYM_OUT, parsec_expr_fn(tp, g_k_lt_nt_lookQ), ra, "ctla", 2,
             EXPRS(&l0, parsec_expr_fn(tp, g_k_plus_lookQ)));
    fctlb = parsec_flow_new(gemm, "ctlb", PARSEC_FLOW_ACCESS_NONE);
    dep_task(gemm, fctlb, PARSEC_SYM_OUT, parsec_expr_fn(tp, g_k_lt_nt_lookP), rb, "ctlb", 2,
             EXPRS(parsec_expr_fn(tp, g_k_plus_lookP), &l1));
#if defined(DPLASMA_HAVE_CUDA)
    g->cuda_handles = parsec_info_lookup(&parsec_per_stream_infos, "DPLASMA::CUDA::HANDLES", NULL);
    parsec_task_class_add_incarnation(gemm, PARSEC_DEV_CUDA, gemm_cuda_body);
#endif
    parsec_task_class_add_incarnation(gemm, PARSEC_DEV_CPU, gemm_body);

    if( PARSEC_SUCCESS != parsec_ptg_taskpool_finalize(tp) ) {
        parsec_taskpool_free(tp);
        dplasma_matrix_del2arena(&g->adt);
        free(g);
        return NULL;
    }
    g->fA = fA->flow_index; g->fB = fB->flow_index; g->fC = fC->flow_index;
    g->fRA = raA->flow_index; g->fRB = rbB->flow_index;
    (void)rbctl; (void)ractl; (void)fctla; (void)fctlb;
    return tp;
}

static void dplasma_dgemm_ptgc_Destruct(parsec_taskpool_t *tp)
{
    gemm_globals_t *g = (gemm_globals_t*)parsec_ptg_taskpool_user_data(tp);
    parsec_taskpool_free(tp);
    dplasma_matrix_del2arena(&g->adt);
    free(g);
}

/* The JDF of the same DAG, zgemm_NN.jdf: dplasma_dgemm() picks it only when C
 * is not block cyclic, so hide that while the taskpool is created */
static parsec_taskpool_t *
dplasma_dgemm_jdfnn_New(double alpha, parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B,
                        double beta, parsec_tiled_matrix_t *C)
{
    parsec_taskpool_t *tp;
    C->dtype &= ~parsec_matrix_block_cyclic_type;
    tp = dplasma_dgemm_New(dplasmaNoTrans, dplasmaNoTrans, alpha, A, B, beta, C);
    C->dtype |= parsec_matrix_block_cyclic_type;
    return tp;
}

static parsec_taskpool_t *
dplasma_dgemm_summa_New(double alpha, parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B,
                        double beta, parsec_tiled_matrix_t *C)
{
    return dplasma_dgemm_New(dplasmaNoTrans, dplasmaNoTrans, alpha, A, B, beta, C);
}

/* ||X - Y||_max / ||Y||_max, X being overwritten */
static double relative_difference(parsec_context_t *parsec, parsec_tiled_matrix_t *X, parsec_tiled_matrix_t *Y)
{
    double ynorm = dplasma_dlange(parsec, dplasmaMaxNorm, Y);
    dplasma_dgeadd(parsec, dplasmaNoTrans, -1.0, Y, 1.0, X);
    return dplasma_dlange(parsec, dplasmaMaxNorm, X) / ynorm;
}

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int Aseed = 3872, Bseed = 4674, Cseed = 2873;
    double alpha = 0.51, beta = -0.42;
    int ret = 0;

    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);
    PASTE_CODE_FLOPS(FLOPS_DGEMM, ((DagDouble_t)M, (DagDouble_t)N, (DagDouble_t)K));

    LDA = max(LDA, max(M, K));
    LDB = max(LDB, max(K, N));
    LDC = max(LDC, M);

    PASTE_CODE_ALLOCATE_MATRIX(dcA, 1,
        parsec_matrix_block_cyclic, (&dcA, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     rank, MB, NB, LDA, K, 0, 0, M, K, P, nodes/P, KP, KQ, IP, JQ));
    PASTE_CODE_ALLOCATE_MATRIX(dcB, 1,
        parsec_matrix_block_cyclic, (&dcB, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     rank, MB, NB, LDB, N, 0, 0, K, N, P, nodes/P, KP, KQ, IP, JQ));
    PASTE_CODE_ALLOCATE_MATRIX(dcC, 1,
        parsec_matrix_block_cyclic, (&dcC, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     rank, MB, NB, LDC, N, 0, 0, M, N, P, nodes/P, KP, KQ, IP, JQ));
    parsec_data_collection_set_key((parsec_data_collection_t*)&dcA, "A");
    parsec_data_collection_set_key((parsec_data_collection_t*)&dcB, "B");
    parsec_data_collection_set_key((parsec_data_collection_t*)&dcC, "C");
    dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcA, Aseed);
    PASTE_CODE_REGISTER_MATRIX(dcA);
    dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcB, Bseed);
    PASTE_CODE_REGISTER_MATRIX(dcB);
    dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcC, Cseed);
    PASTE_CODE_REGISTER_MATRIX(dcC);

    print_tasks = (loud >= 3);
    if( (loud >= 3) && (0 == rank) ) {
        parsec_taskpool_t *tp = dplasma_dgemm_ptgc_New(alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB,
                                                       beta, (parsec_tiled_matrix_t *)&dcC);
        printf("---- built with the API\n");
        for( uint32_t i = 0; i < tp->nb_task_classes; i++ )
            print_task_class(tp, tp->task_classes_array[i]);
        dplasma_dgemm_ptgc_Destruct(tp);

        tp = dplasma_dgemm_jdfnn_New(alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB,
                                     beta, (parsec_tiled_matrix_t *)&dcC);
        printf("---- generated by jdf2c (zgemm_NN.jdf)\n");
        for( uint32_t i = 0; i < tp->nb_task_classes; i++ )
            print_task_class(tp, tp->task_classes_array[i]);
        dplasma_dgemm_Destruct(tp);
    }

    if( check ) {
        PASTE_CODE_ALLOCATE_MATRIX(dcCnn, 1,
            parsec_matrix_block_cyclic, (&dcCnn, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                         rank, MB, NB, LDC, N, 0, 0, M, N, P, nodes/P, KP, KQ, IP, JQ));
        PASTE_CODE_ALLOCATE_MATRIX(dcCsumma, 1,
            parsec_matrix_block_cyclic, (&dcCsumma, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                         rank, MB, NB, LDC, N, 0, 0, M, N, P, nodes/P, KP, KQ, IP, JQ));
        dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcCnn, Cseed);
        PASTE_CODE_REGISTER_MATRIX(dcCnn);
        dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcCsumma, Cseed);
        PASTE_CODE_REGISTER_MATRIX(dcCsumma);

        {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, dgemm_ptgc,
                (alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB, beta, (parsec_tiled_matrix_t *)&dcC),
                dplasma_dgemm_ptgc_Destruct(PARSEC_dgemm_ptgc));
        }
        {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, dgemm_jdfnn,
                (alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB, beta, (parsec_tiled_matrix_t *)&dcCnn),
                dplasma_dgemm_Destruct(PARSEC_dgemm_jdfnn));
        }
        {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, dgemm_summa,
                (alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB, beta, (parsec_tiled_matrix_t *)&dcCsumma),
                dplasma_dgemm_Destruct(PARSEC_dgemm_summa));
        }

        /* The SUMMA difference first: dcC is overwritten by the comparisons */
        double diff_summa = relative_difference(parsec, (parsec_tiled_matrix_t*)&dcCsumma, (parsec_tiled_matrix_t*)&dcC);
        double diff_nn    = relative_difference(parsec, (parsec_tiled_matrix_t*)&dcC, (parsec_tiled_matrix_t*)&dcCnn);
        if( rank == 0 ) {
            printf("ptgc vs JDF NN    : max |diff| / max |C| = %e\n", diff_nn);
            printf("JDF SUMMA vs ptgc : max |diff| / max |C| = %e\n", diff_summa);
        }
        ret = (diff_nn > 1e-14 * K) || (diff_summa > 1e-14 * K);
        if( rank == 0 ) printf(" ---- TESTING DGEMM_PTGC (NoTrans, NoTrans) ... %s\n", ret ? "FAILED !" : "PASSED !");

        PASTE_CODE_FREE_MATRIX(dcCnn);
        PASTE_CODE_FREE_MATRIX(dcCsumma);
    } else {
        for( int t = 0; t < nruns; t++ ) {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, dgemm_ptgc,
                (alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB, beta, (parsec_tiled_matrix_t *)&dcC),
                dplasma_dgemm_ptgc_Destruct(PARSEC_dgemm_ptgc));
        }
        for( int t = 0; t < nruns; t++ ) {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, dgemm_jdfnn,
                (alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB, beta, (parsec_tiled_matrix_t *)&dcC),
                dplasma_dgemm_Destruct(PARSEC_dgemm_jdfnn));
        }
        for( int t = 0; t < nruns; t++ ) {
            PASTE_CODE_ENQUEUE_PROGRESS_DESTRUCT_KERNEL(parsec, dgemm_summa,
                (alpha, (parsec_tiled_matrix_t *)&dcA, (parsec_tiled_matrix_t *)&dcB, beta, (parsec_tiled_matrix_t *)&dcC),
                dplasma_dgemm_Destruct(PARSEC_dgemm_summa));
        }
    }
#if defined(DPLASMA_HAVE_CUDA)
    if( loud >= 2 ) printf("[%d] GEMM tasks of the API run on CUDA devices: %d\n", rank, nb_cuda_gemm);
#endif

    PASTE_CODE_FREE_MATRIX(dcA);
    PASTE_CODE_FREE_MATRIX(dcB);
    PASTE_CODE_FREE_MATRIX(dcC);

    cleanup_parsec(parsec, iparam);
    return ret;
}
