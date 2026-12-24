/*
 * Copyright (c) 2021-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 */

#include "common.h"
#include "dplasmaaux.h"


static void parsec_init_wrapper_internal(){
  if( parsec_ctx == NULL ){

    char *var_REDIS_BLOCKSZ = getenv("REDIS_BLOCKSZ");
    if(var_REDIS_BLOCKSZ!=NULL){
        REDIS_BLOCKSZ = atoi(var_REDIS_BLOCKSZ);
    }

    char *var_REDIS_BLOCKSZ_MIN = getenv("REDIS_BLOCKSZ_MIN");
    if(var_REDIS_BLOCKSZ_MIN!=NULL){
        REDIS_BLOCKSZ_MIN = atoi(var_REDIS_BLOCKSZ_MIN);
    }

    char *var_ncores = getenv("PARSEC_WRAPPER_CORES");
    int ncores=-1;
    if(var_ncores!=NULL){
        ncores = atoi(var_ncores);
    }
    int rank,size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

#ifdef MEASURE_INTERNAL_TIMES
    SYNC_TIME_START();
#endif

    parsec_ctx = parsec_init(ncores, NULL, NULL);
    dplasma_register_gpu_handles();

#ifdef MEASURE_INTERNAL_TIMES
    SYNC_TIME_PRINT(rank, ("PaRSEC initialized\n"));
#endif

  }
}

static void parsec_fini_wrapper_internal(){

#ifdef COUNT_WRAPPED_CALLS
    PARSEC_DEBUG_VERBOSE(1, parsec_debug_output,
      " WRAPPED CALLS "
      "count_PDGEMM %d count_PDPOTRF %d count_PDTRMM %d count_PDTRSM %d  count_PDLATSQR %d count_PDGETRF_1D %d count_PDGETRF_NOPIV %d"
      "REDIS [ IN %d, OUT %d]",
       count_PDGEMM,   count_PDPOTRF,   count_PDTRMM,   count_PDTRSM,    count_PDLATSQR,   count_PDGETRF_1D,   count_PDGETRF_NOPIV,
       count_REDIS_IN, count_REDIS_OUT);
#endif

	if( parsec_ctx != NULL ){
	    dplasma_unregister_gpu_handles();
	    parsec_fini(&parsec_ctx);
	}
}

#ifdef APPLEVEL
#define ALWAYSGENERATE_F77_BINDINGS(upper_case,\
                              lower_case,\
                              single_underscore,\
                              double_underscore,\
                              wrapper_function,\
                              signature,\
                              params)\
            void single_underscore signature { wrapper_function params; }


ALWAYSGENERATE_F77_BINDINGS (PARSEC_INIT_WRAPPER,
                           parsec_init_wrapper,
                           parsec_init_wrapper_,
                           parsec_init_wrapper__,
                           parsec_init_wrapper_internal,
                           (void), ())

ALWAYSGENERATE_F77_BINDINGS (PARSEC_FINI_WRAPPER,
                           parsec_fini_wrapper,
                           parsec_fini_wrapper_,
                           parsec_fini_wrapper__,
                           parsec_fini_wrapper_internal,
                           (void), ())
#endif

GENERATE_F77_BINDINGS (PARSEC_INIT_WRAPPER,
                           parsec_init_wrapper,
                           parsec_init_wrapper_,
                           parsec_init_wrapper__,
                           parsec_init_wrapper_internal,
                           (void), ())

GENERATE_F77_BINDINGS (PARSEC_FINI_WRAPPER,
                           parsec_fini_wrapper,
                           parsec_fini_wrapper_,
                           parsec_fini_wrapper__,
                           parsec_fini_wrapper_internal,
                           (void), ())

void parsec_init_wrapped_call(MPI_Comm comm){
    /* PaRSEC owns a duplicate of the grid communicator. Replacing it on
     * every call tears down the communication engine between taskpools,
     * even when the next redistribution uses the same ranks in order. */
    if( -1 != parsec_ctx->comm_ctx ) {
        int relation;
        MPI_Comm_compare((MPI_Comm)parsec_ctx->comm_ctx, comm, &relation);
        if( MPI_IDENT == relation || MPI_CONGRUENT == relation ) return;
    }
    int rc = parsec_remote_dep_set_ctx(parsec_ctx, (intptr_t)comm);
    PARSEC_CHECK_ERROR(rc, "set ScaLAPACK grid communicator");
}

void parsec_wrapper_devices_release_memory_(void){
    parsec_devices_release_memory();
}

void parsec_wrapper_devices_reset_load_(void){
	if( parsec_ctx != NULL ){
        parsec_devices_reset_load(parsec_ctx);
	}
}
