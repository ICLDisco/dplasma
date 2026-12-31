/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * Check the rule that decides where DPLASMA runs its tasks (see
 * dplasma_device_placement in dplasmaaux.h), for the policy given by the
 * dplasma_device_memory_bound MCA parameter, with and without a device.
 */
#include "common.h"
#include "dplasmaaux.h"
#include "parsec/data_internal.h"
#include "parsec/mca/device/device.h"
#include "parsec/utils/mca_param.h"

static int failures = 0;

#define EXPECT(cond) do {                                                   \
    if( !(cond) ) {                                                         \
        fprintf(stderr, "%s:%d: %s is false\n", __FILE__, __LINE__, #cond); \
        failures++;                                                         \
    }                                                                       \
} while(0)

static uint64_t device_executed_tasks(void)
{
    uint64_t tasks = 0;
    for( uint32_t i = 0; i < parsec_nb_devices; i++ ) {
        parsec_device_module_t *device = parsec_mca_device_get(i);
        if( NULL != device && (device->type & dplasma_device_types()) )
            tasks += device->executed_tasks;
    }
    return tasks;
}

static int first_device(void)
{
    for( uint32_t i = 0; i < parsec_nb_devices; i++ ) {
        parsec_device_module_t *device = parsec_mca_device_get(i);
        if( NULL != device && (device->type & dplasma_device_types()) )
            return (int)i;
    }
    return -1;
}

static int allowed(int uplo, const parsec_tiled_matrix_t *A, const parsec_tiled_matrix_t *B)
{
    return dplasma_device_allowed(DPLASMA_MEMORY_BOUND, uplo, A, B);
}

static int accepted(const parsec_data_t *tile)
{
    return PARSEC_HOOK_RETURN_DONE == dplasma_device_evaluate(tile);
}

int main(int argc, char **argv)
{
    int iparam[IPARAM_SIZEOF];
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 320, 320);
    /* The matrices below have a fixed shape in tiles: N is only for the parser. */
    iparam[IPARAM_N] = 4 * 320;
    parsec_context_t *parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);

    if( nodes != 1 ) {
        fprintf(stderr, "testing_ddevice_placement requires one rank\n");
        cleanup_parsec(parsec, iparam);
        return 1;
    }

    /* -g asks for devices: they must then be there, and only then. */
    const int available = (0 != dplasma_device_types());
    EXPECT( available == (gpus > 0) );

    /* A 4x4 tile matrix, with nothing on a device yet. */
    PASTE_CODE_ALLOCATE_MATRIX(dcA, 1,
        parsec_matrix_block_cyclic, (&dcA, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     rank, MB, NB, 4*MB, 4*NB, 0, 0,
                                     4*MB, 4*NB, 1, 1, 1, 1, 0, 0));
    parsec_tiled_matrix_t *A = (parsec_tiled_matrix_t *)&dcA;

    /* The policy is registered by the first decision, device or not. */
    EXPECT( dplasma_device_allowed(DPLASMA_COMPUTE_BOUND, dplasmaUpperLower, A, NULL) == available );
    char *policy = NULL;
    parsec_mca_param_lookup_string(parsec_mca_param_find("dplasma", NULL, "device_memory_bound"), &policy);
    const int data   = (NULL == policy || 0 == strcmp(policy, "data"));
    const int always = (NULL != policy && 0 == strcmp(policy, "always"));
    if( loud > 2 )
        printf("Device types: 0x%x, dplasma_device_memory_bound: %s\n",
               dplasma_device_types(), NULL == policy ? "data" : policy);

    EXPECT( allowed(dplasmaUpperLower, A, NULL) == (available && always) );
    EXPECT( accepted(NULL) == (available && always) );

    /* Tile (2,1), in the lower part, advised onto a device. */
    parsec_data_t *host_tile   = A->super.data_of(&A->super, 0, 0);
    parsec_data_t *device_tile = A->super.data_of(&A->super, 2, 1);
    if( available )
        parsec_advise_data_on_device(device_tile, first_device(), PARSEC_DEV_DATA_ADVICE_PREFERRED_DEVICE);

    const int follows = available && (data || always);
    EXPECT( accepted(host_tile) == (available && always) );
    EXPECT( accepted(device_tile) == follows );
    EXPECT( allowed(dplasmaUpperLower, A, NULL) == follows );
    EXPECT( allowed(dplasmaLower, A, NULL) == follows );
    EXPECT( allowed(dplasmaUpper, A, NULL) == (available && always) );
    EXPECT( dplasma_device_allowed(DPLASMA_COMPUTE_BOUND, dplasmaUpper, A, NULL) == available );

    /* A submatrix sees only the tiles in its range. */
    parsec_tiled_matrix_t *top = parsec_tiled_matrix_submatrix(A, 0, 0, 2*MB, 4*NB);
    parsec_tiled_matrix_t *bottom = parsec_tiled_matrix_submatrix(A, 2*MB, 0, 2*MB, 4*NB);
    EXPECT( allowed(dplasmaUpperLower, top, NULL) == (available && always) );
    EXPECT( allowed(dplasmaUpperLower, top, bottom) == follows );
    /* In bottom, the tile is (0,1): above the diagonal. */
    EXPECT( allowed(dplasmaUpper, bottom, NULL) == follows );
    EXPECT( allowed(dplasmaLower, bottom, NULL) == (available && always) );
    free(top);
    free(bottom);

    /* A GEMM uses the devices, unless its taskpool is set to the CPU. */
    PASTE_CODE_ALLOCATE_MATRIX(dcB, 1,
        parsec_matrix_block_cyclic, (&dcB, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     rank, MB, NB, 4*MB, 4*NB, 0, 0,
                                     4*MB, 4*NB, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_ALLOCATE_MATRIX(dcC, 1,
        parsec_matrix_block_cyclic, (&dcC, PARSEC_MATRIX_DOUBLE, PARSEC_MATRIX_TILE,
                                     rank, MB, NB, 4*MB, 4*NB, 0, 0,
                                     4*MB, 4*NB, 1, 1, 1, 1, 0, 0));
    dplasma_dplrnt(parsec, 0, A, 3872);
    dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcB, 2354);
    dplasma_dplrnt(parsec, 0, (parsec_tiled_matrix_t *)&dcC, 1871);
    PASTE_CODE_REGISTER_MATRIX(dcA);
    PASTE_CODE_REGISTER_MATRIX(dcB);
    PASTE_CODE_REGISTER_MATRIX(dcC);
    for( int on_device = 1; on_device >= 0; on_device-- ) {
        uint64_t before = device_executed_tasks();
        parsec_taskpool_t *tp = dplasma_dgemm_New(dplasmaNoTrans, dplasmaNoTrans, 1., A,
                                                  (parsec_tiled_matrix_t *)&dcB, 1.,
                                                  (parsec_tiled_matrix_t *)&dcC);
        dplasma_taskpool_set_devices(tp, on_device);
        parsec_context_add_taskpool(parsec, tp);
        parsec_context_start(parsec);
        parsec_context_wait(parsec);
        dplasma_dgemm_Destruct(tp);
        uint64_t ran = device_executed_tasks() - before;
        if( loud > 2 )
            printf("GEMM%s: %llu tasks on the devices\n", on_device ? "" : " set to the CPU",
                   (unsigned long long)ran);
        EXPECT( on_device ? ((0 != ran) == available) : (0 == ran) );
    }
    PASTE_CODE_FREE_MATRIX(dcC);
    PASTE_CODE_FREE_MATRIX(dcB);
    PASTE_CODE_FREE_MATRIX(dcA);

    if( 0 == rank )
        printf(" ---- TESTING DEVICE PLACEMENT ...... %s !\n", failures ? "FAILED" : "PASSED");
    cleanup_parsec(parsec, iparam);
    return failures ? 1 : 0;
}
