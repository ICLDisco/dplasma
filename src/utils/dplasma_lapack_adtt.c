/*
 * Copyright (c) 2021-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 */

#include "dplasma_lapack_adtt.h"
#include "parsec/mca/device/device.h"
#include <string.h>

/*************************************************************/
/* Management of LAPACK-TILED datatypes info and translation */
/*************************************************************/

static int dtt_key_equal(parsec_key_t keyA, parsec_key_t keyB, void *data)
{
    (void)data;
    return !strncmp((char*)keyA, (char*)keyB, LAPACK_ADT_KEY_STR_SZ);
}

static char * dtt_key_print(char *buffer, size_t buffer_size,
                 parsec_key_t k, void *data)
{
  (void)data;
  char *key = (char*)k;
  snprintf(buffer, buffer_size, "<%s>", key);
  return buffer;
}

static uint64_t dtt_key_hash(parsec_key_t key, void *data)
{
    (void)data;
    char *str = (char*)key;
    uint64_t h = 1125899906842597ULL; // Large prime

    for (int i = 0; 0 != str[i]; i++) {
        h = 31*h + str[i];
    }
    return h;
}

static parsec_key_fn_t dtt_lapack_key_fns = {
    .key_equal = dtt_key_equal,
    .key_print = dtt_key_print,
    .key_hash = dtt_key_hash
};

parsec_hash_table_t *dplasma_datatypes_lapack_helper = NULL;

/*************************************************************/
/* Per-thread cache of the lookups.                          */
/*************************************************************/

/*
 * The bodies of the tasks look up the LAPACK information of the copies they
 * get (LDA and the reshaping macros of dplasmajdf_lapack_dtt.h), several times
 * per task. All the tiles of a collection share one datatype, so these lookups
 * all go to one entry, in one bucket of the table, under one lock: with small
 * tiles, the workers spend more time waiting for that lock than computing.
 * So each thread keeps the last entries it found.
 *
 * When the entries go away. An entry is added by dplasma_set_datatype_info()
 * when a taskpool sets up the datatypes of one of the collections it wraps
 * (dplasma_setup_adtt_all_loc() in the *_New() functions); a later setup of
 * the same key keeps the entry already there. It is removed by
 * dplasma_cleanup_datatype_info() when that taskpool is destroyed
 * (dplasma_clean_adtt_all_loc() in the *_Destruct() functions), and the
 * entries left are removed when the PaRSEC context is finalized. A taskpool
 * can be destroyed while others run: the recursive algorithms destroy each
 * sub-taskpool in its completion callback, on a worker thread, while the
 * tasks of the parent taskpool and of the other sub-taskpools keep looking up
 * their own entries.
 *
 * What a cached entry relies on. The keys hold the address of the wrapped
 * collection, and each taskpool wraps its own collections, so the entries of
 * a taskpool are looked up only while it runs, and removed only once it is
 * done. A lookup therefore never runs at the same time as the removal of the
 * entry it finds. This is not new: the lookups have always returned pointers
 * into the entry, used after the bucket lock is released.
 *
 * What the generation is for. Once a taskpool is destroyed, a collection of a
 * later taskpool can be allocated at the address of one of its collections,
 * and then looks up the same keys, which now name new entries. A thread must
 * not find the old entries in its cache. So every removal starts a new
 * generation of the table before freeing the entry, and each thread tags the
 * entries it keeps with the generation it read before looking them up. The
 * *_Destruct() functions remove the entries of a collection before freeing
 * it, and a free() synchronizes with the malloc() that reuses its memory: the
 * tasks that use the later collection thus read the new generation, and miss
 * on the old entries.
 *
 * The cost of this is that destroying any taskpool makes each thread miss
 * once on every key it looks up next; with the recursive algorithms, this
 * happens for each task of the parent taskpool.
 *
 * The lookups read the generation with an atomic load, which is a plain load
 * on x86 and adds no read-modify-write to their path; only the removals write
 * it. It has 64 bits, so that it does not wrap.
 */
#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L) && !defined(__STDC_NO_ATOMICS__)
#include <stdatomic.h>
#define DPLASMA_ADTT_TLS _Thread_local
static _Atomic uint64_t dplasma_adtt_generation = 1;
#define DPLASMA_ADTT_GENERATION_READ() \
    atomic_load_explicit(&dplasma_adtt_generation, memory_order_acquire)
#define DPLASMA_ADTT_GENERATION_NEXT() \
    ((void)atomic_fetch_add_explicit(&dplasma_adtt_generation, 1, memory_order_seq_cst))
#elif defined(__GNUC__)
#define DPLASMA_ADTT_TLS __thread
static uint64_t dplasma_adtt_generation = 1;
#define DPLASMA_ADTT_GENERATION_READ() \
    __atomic_load_n(&dplasma_adtt_generation, __ATOMIC_ACQUIRE)
#define DPLASMA_ADTT_GENERATION_NEXT() \
    ((void)__atomic_fetch_add(&dplasma_adtt_generation, 1, __ATOMIC_SEQ_CST))
#else
/* Neither thread-local storage nor atomics: nothing is cached */
#define DPLASMA_ADTT_GENERATION_READ() ((uint64_t)0)
#define DPLASMA_ADTT_GENERATION_NEXT() ((void)0)
#endif

#if defined(DPLASMA_ADTT_TLS)
/* The slots are replaced round robin, so the cache only helps while the keys a
 * thread cycles through fit in it: with more, each key is replaced before it is
 * looked up again, and every lookup goes to the table, as without the cache.
 * A task on interior tiles stays under 8: a GEMM touches 3 collections, with 2
 * kinds of keys each. The loc and shape variants of the LAPACK edge tiles, and
 * the operations that combine several collections (dposv, dgesv, ...), can go
 * past it, which costs no correctness, only the speedup. */
#define DPLASMA_ADTT_CACHE_SIZE 8
typedef struct {
    uint64_t generation;            /* 0 for an empty slot */
    const dplasma_data_collection_t *dc;
    intptr_t key[4];                /* dtt, -1, -1, -1 or -1, loc, shape, layout */
    dplasma_datatype_lapack_helper_t *entry;
} dplasma_adtt_cache_slot_t;

static DPLASMA_ADTT_TLS dplasma_adtt_cache_slot_t dplasma_adtt_cache[DPLASMA_ADTT_CACHE_SIZE];
static DPLASMA_ADTT_TLS int dplasma_adtt_cache_next = 0;

static inline dplasma_datatype_lapack_helper_t *
dplasma_adtt_cache_find(uint64_t generation, const dplasma_data_collection_t *dc, const intptr_t key[4])
{
    for( int i = 0; i < DPLASMA_ADTT_CACHE_SIZE; i++ ) {
        dplasma_adtt_cache_slot_t *slot = &dplasma_adtt_cache[i];
        if( (slot->generation == generation) && (slot->dc == dc) &&
            (slot->key[0] == key[0]) && (slot->key[1] == key[1]) &&
            (slot->key[2] == key[2]) && (slot->key[3] == key[3]) )
            return slot->entry;
    }
    return NULL;
}

static inline void
dplasma_adtt_cache_store(uint64_t generation, const dplasma_data_collection_t *dc, const intptr_t key[4],
                         dplasma_datatype_lapack_helper_t *entry)
{
    dplasma_adtt_cache_slot_t *slot = &dplasma_adtt_cache[dplasma_adtt_cache_next];
    dplasma_adtt_cache_next = (dplasma_adtt_cache_next + 1) % DPLASMA_ADTT_CACHE_SIZE;
    slot->generation = generation;
    slot->dc = dc;
    for( int i = 0; i < 4; i++ ) slot->key[i] = key[i];
    slot->entry = entry;
}
#else
static inline dplasma_datatype_lapack_helper_t *
dplasma_adtt_cache_find(uint64_t generation, const dplasma_data_collection_t *dc, const intptr_t key[4])
{
    (void)generation; (void)dc; (void)key;
    return NULL;
}

static inline void
dplasma_adtt_cache_store(uint64_t generation, const dplasma_data_collection_t *dc, const intptr_t key[4],
                         dplasma_datatype_lapack_helper_t *entry)
{
    (void)generation; (void)dc; (void)key; (void)entry;
}
#endif  /* defined(DPLASMA_ADTT_TLS) */

/*************************************************************/
/* Static helper functions that are not protected.           */
/*************************************************************/

static void dplasma_datatypes_lapack_helper_release(void *item, void*cb_data)
{
    (void)cb_data;
    dplasma_datatype_lapack_helper_t * dtt_entry = (dplasma_datatype_lapack_helper_t *)item;
    assert(dplasma_datatypes_lapack_helper != NULL);
    /* The threads may have cached this entry: start a new generation before freeing it */
    DPLASMA_ADTT_GENERATION_NEXT();
    parsec_hash_table_nolock_remove(dplasma_datatypes_lapack_helper, dtt_entry->ht_item.key);
    free(((char*)dtt_entry->ht_item.key));
    free(dtt_entry);
}

static void dplasma_datatypes_info_fini()
{
    if(dplasma_datatypes_lapack_helper != NULL){
        parsec_hash_table_for_all(dplasma_datatypes_lapack_helper, dplasma_datatypes_lapack_helper_release, NULL);
        parsec_hash_table_fini(dplasma_datatypes_lapack_helper);
        PARSEC_OBJ_RELEASE(dplasma_datatypes_lapack_helper);
    }
}

/*************************************************************/
/* Static helper functions that are lock protected.          */
/*************************************************************/

static inline int
dplasma_set_helper_hash_table_atomic(void)
{
    if( NULL == dplasma_datatypes_lapack_helper ) {
        parsec_hash_table_t* new_ht = PARSEC_OBJ_NEW(parsec_hash_table_t);
        parsec_hash_table_init(new_ht,
                               offsetof(dplasma_datatype_lapack_helper_t, ht_item),
                               16, dtt_lapack_key_fns, NULL);
        if(parsec_atomic_cas_ptr(&dplasma_datatypes_lapack_helper, NULL, new_ht)) {
            parsec_context_at_fini(dplasma_datatypes_info_fini, NULL);
            return 1;
        }
        parsec_hash_table_fini(new_ht);
        PARSEC_OBJ_RELEASE(new_ht);
    }
    return 0;
}

static int
dplasma_set_dtt_to_info( const dplasma_data_collection_t *dc,
                         parsec_arena_datatype_t adt,
                         const lapack_info_t* info)
{
    dplasma_datatype_lapack_helper_t * dtt_entry = NULL;

    char static_desc[LAPACK_ADT_KEY_STR_SZ];
    snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|%"PRIxPTR"|-1|-1|-1", dc, (intptr_t)adt.opaque_dtt);
    parsec_key_t k = (uint64_t)static_desc;

    (void)dplasma_set_helper_hash_table_atomic();

    parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);  /* protect access to the hash table */
    /* Find the entry */
    dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
    if( NULL != dtt_entry ) {
        assert(dtt_entry->info.lda == info->lda);
        parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
        return 0;
    }

    dtt_entry = (dplasma_datatype_lapack_helper_t *)malloc(sizeof(dplasma_datatype_lapack_helper_t));
    dtt_entry->ht_item.key = (uint64_t)strdup(static_desc);
    dtt_entry->info = *info;
    dtt_entry->adt = adt;
    parsec_hash_table_nolock_insert(dplasma_datatypes_lapack_helper, &dtt_entry->ht_item);
    parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
    PARSEC_DEBUG_VERBOSE(27, parsec_debug_output,
        " insert dtt -> info lda %d rows %d cols %d loc %d shape %d layout %d dtt %p arena %p (%30s)",
        info->lda, info->rows, info->cols, info->loc, info->shape, info->layout, adt.opaque_dtt, adt.arena, static_desc);
    return 0;
}

static int
dplasma_set_info_to_dtt( const dplasma_data_collection_t *dc,
                         parsec_arena_datatype_t adt,
                         const lapack_info_t* info)
{
    dplasma_datatype_lapack_helper_t * dtt_entry = NULL;

    char static_desc[LAPACK_ADT_KEY_STR_SZ];
    snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|-1|%d|%d|%d", dc, info->loc, info->shape, info->layout);
    parsec_key_t k = (uint64_t)static_desc;

    (void)dplasma_set_helper_hash_table_atomic();

    parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);  /* protect access to the hash table */
    /* Find the entry */
    dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
    if( NULL != dtt_entry ) {
        assert(dtt_entry->adt.opaque_dtt == adt.opaque_dtt);
        parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
        return 0;
    }

    dtt_entry = (dplasma_datatype_lapack_helper_t *)malloc(sizeof(dplasma_datatype_lapack_helper_t));
    dtt_entry->ht_item.key = (uint64_t)strdup(static_desc);
    dtt_entry->info = *info;
    dtt_entry->adt = adt;
    parsec_hash_table_nolock_insert(dplasma_datatypes_lapack_helper, &dtt_entry->ht_item);
    parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
    PARSEC_DEBUG_VERBOSE(27, parsec_debug_output,
        " insert dtt <- info lda %d rows %d cols %d loc %d shape %d layout %d dtt %p arena %p (%30s)",
        info->lda, info->rows, info->cols, info->loc, info->shape, info->layout, adt.opaque_dtt, adt.arena, static_desc);
    return 0;
}

int dplasma_set_datatype_info( const dplasma_data_collection_t *dc,
                               parsec_arena_datatype_t adt,
                               const lapack_info_t* info)
{
    dplasma_set_dtt_to_info(dc, adt, info);
    dplasma_set_info_to_dtt(dc, adt, info);
    return 0;
}

int dplasma_get_info_from_datatype( const dplasma_data_collection_t *dc, parsec_datatype_t dtt,
                                    const lapack_info_t **info,
                                    const parsec_arena_datatype_t **adt)
{
    dplasma_datatype_lapack_helper_t * dtt_entry = NULL;
    const intptr_t cache_key[4] = { (intptr_t)dtt, -1, -1, -1 };
    uint64_t generation = DPLASMA_ADTT_GENERATION_READ();  /* before the lookup: a removal during it invalidates what it finds */

    dtt_entry = dplasma_adtt_cache_find(generation, dc, cache_key);
    if( NULL == dtt_entry ) {
        char static_desc[LAPACK_ADT_KEY_STR_SZ];
        snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|%"PRIxPTR"|-1|-1|-1", dc, (intptr_t)dtt);
        parsec_key_t k = (uint64_t)static_desc;
        assert(dplasma_datatypes_lapack_helper!= NULL);
        parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);  /* protect access to the hash table */
        dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
        parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
        if( NULL == dtt_entry ) {
            /* Not one of the datatypes this collection registered. Report it rather
             * than assert: a copy can legitimately carry a datatype built from
             * another arena, and a caller that can cope needs to be able to ask.
             * There is no entry to cache, so the next such lookup asks the table again. */
            *info = NULL;
            *adt  = NULL;
            return -1;
        }
        dplasma_adtt_cache_store(generation, dc, cache_key, dtt_entry);
    }
    *info = &dtt_entry->info;
    *adt  = &dtt_entry->adt;
    return 0;
}

int dplasma_get_datatype_from_info( const dplasma_data_collection_t *dc,
                                    lapack_info_t *info,
                                    const parsec_arena_datatype_t **adt)
{
    dplasma_datatype_lapack_helper_t * dtt_entry = NULL;
    const intptr_t cache_key[4] = { -1, info->loc, info->shape, info->layout };
    uint64_t generation = DPLASMA_ADTT_GENERATION_READ();  /* before the lookup: a removal during it invalidates what it finds */

    dtt_entry = dplasma_adtt_cache_find(generation, dc, cache_key);
    if( NULL == dtt_entry ) {
        char static_desc[LAPACK_ADT_KEY_STR_SZ];
        snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|-1|%d|%d|%d", dc, info->loc, info->shape, info->layout);
        parsec_key_t k = (uint64_t)static_desc;
        assert(dplasma_datatypes_lapack_helper!= NULL);
        parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);  /* protect access to the hash table */
        dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
        parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
        assert(dtt_entry != NULL);
        dplasma_adtt_cache_store(generation, dc, cache_key, dtt_entry);
    }
    *info = dtt_entry->info;
    *adt = &dtt_entry->adt;
    return 0;
}

int dplasma_cleanup_datatype_info( const dplasma_data_collection_t *dc,
                                   const lapack_info_t* info,
                                   parsec_arena_datatype_t *adt)
{
    dplasma_datatype_lapack_helper_t * dtt_entry = NULL;
    char static_desc[LAPACK_ADT_KEY_STR_SZ];
    parsec_key_t k;

    assert(dplasma_datatypes_lapack_helper!= NULL);

    /* Remove the two entries from the hash table */
    snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|-1|%d|%d|%d", dc, info->loc, info->shape, info->layout);
    k = (uint64_t)static_desc;
    parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);  /* protect access to the info bucket */
    dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
    if(dtt_entry != NULL) {
        *adt = dtt_entry->adt;
        PARSEC_DEBUG_VERBOSE(27, parsec_debug_output,
            " remove dtt <- info lda %d rows %d cols %d loc %d shape %d layout %d dtt %p arena %p (%30s)",
            info->lda, info->rows, info->cols, info->loc, info->shape, info->layout, adt->opaque_dtt, adt->arena, static_desc);
        dplasma_datatypes_lapack_helper_release((void*)dtt_entry, NULL);
        parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);  /* release the loc on the info bucket */

        snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|%"PRIxPTR"|-1|-1|-1", dc, (intptr_t)adt->opaque_dtt);
        k = (uint64_t)static_desc;
        parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);  /* protect access to the datatype bucket */
        dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
        if(dtt_entry != NULL){ /* same desc + dtt can be reuse for several loc & shape */
            PARSEC_DEBUG_VERBOSE(27, parsec_debug_output,
                " remove dtt -> info lda %d rows %d cols %d loc %d shape %d layout %d dtt %"PRIxPTR" arena %p (%30s)",
                dtt_entry->info.lda, dtt_entry->info.rows, dtt_entry->info.cols, dtt_entry->info.loc, dtt_entry->info.shape, dtt_entry->info.layout,
                (intptr_t)adt->opaque_dtt, adt->arena, static_desc);
            dplasma_datatypes_lapack_helper_release((void*)dtt_entry, NULL);
        }
        parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);  /* release the lock on the datatype bucket */
        return 0;
    }
    parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);  /* release the lock on the info bucket */
    /* No found */
    return -1;
}


/***************************************************************************/
/* Management of dplasma_data_collection_t to wrap parsec_data_collection  */
/***************************************************************************/

static parsec_data_t* data_of(parsec_data_collection_t *desc, ...)
{
    int m, n;
    va_list ap;
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;

    /* Get coordinates */
    va_start(ap, desc);
    m = (int)va_arg(ap, unsigned int);
    n = (int)va_arg(ap, unsigned int);
    va_end(ap);

    /* The data of a tile is the one of the wrapped collection. The datatype
     * that a flow needs for a tile (that depends on the location of the tile
     * and on the view of the matrix) comes from the dependency, it is not
     * carried by a second parsec_data_t describing the same memory. */
    return ((parsec_data_collection_t*)ddc->dc_original)->data_of(((parsec_data_collection_t *)ddc->dc_original), m, n);
}

static parsec_data_t* data_of_key(parsec_data_collection_t *desc, parsec_data_key_t key)
{
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;
    return ((parsec_data_collection_t*)ddc->dc_original)->data_of_key(((parsec_data_collection_t *)ddc->dc_original), key);
}

static uint32_t rank_of(parsec_data_collection_t *desc, ...)
{
    uint32_t ret;
    va_list ap;
    int m, n;
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;
    /* A va_list cannot be forwarded to a variadic function: extract the tile
     * coordinates and pass them explicitly. */
    va_start(ap, desc);
    m = (int)va_arg(ap, unsigned int);
    n = (int)va_arg(ap, unsigned int);
    va_end(ap);
    ret = ((parsec_data_collection_t*)ddc->dc_original)->rank_of(((parsec_data_collection_t *)ddc->dc_original), m, n);
    return ret;
}

static uint32_t rank_of_key(parsec_data_collection_t *desc, parsec_data_key_t key)
{
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;
    return ((parsec_data_collection_t*)ddc->dc_original)->rank_of_key(((parsec_data_collection_t *)ddc->dc_original), key);
}


static int32_t vpid_of(parsec_data_collection_t *desc, ...)
{
    int32_t ret;
    va_list ap;
    int m, n;
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;
    /* A va_list cannot be forwarded to a variadic function: extract the tile
     * coordinates and pass them explicitly. */
    va_start(ap, desc);
    m = (int)va_arg(ap, unsigned int);
    n = (int)va_arg(ap, unsigned int);
    va_end(ap);
    ret = ((parsec_data_collection_t*)ddc->dc_original)->vpid_of(((parsec_data_collection_t *)ddc->dc_original), m, n);
    return ret;
}

static int32_t vpid_of_key(parsec_data_collection_t *desc, parsec_data_key_t key)
{
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;
    return ((parsec_data_collection_t*)ddc->dc_original)->vpid_of_key(((parsec_data_collection_t *)ddc->dc_original), key);
}

/* A wrapper changes the tile datatypes, not the registered storage. */
static void *memory_base(parsec_data_collection_t *desc)
{
    dplasma_data_collection_t *ddc = (dplasma_data_collection_t *)desc;
    parsec_data_collection_t *original = &ddc->dc_original->super;
    return original->memory_base(original);
}

static int memory_range(parsec_data_collection_t *desc, void **ptr, size_t *length)
{
    dplasma_data_collection_t *ddc = (dplasma_data_collection_t *)desc;
    return parsec_data_collection_memory_range(&ddc->dc_original->super, ptr, length);
}

static int key_to_string(parsec_data_collection_t * desc, parsec_data_key_t datakey, char * buffer, uint32_t buffer_size)
{
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)desc;
    return ((parsec_data_collection_t*)ddc->dc_original)->key_to_string(((parsec_data_collection_t *)ddc->dc_original), datakey, buffer, buffer_size);
}

dplasma_data_collection_t *dplasma_wrap_data_collection(parsec_tiled_matrix_t *A)
{
    dplasma_data_collection_t * ddc = (dplasma_data_collection_t *)malloc(sizeof(dplasma_data_collection_t));
    parsec_data_collection_init((parsec_data_collection_t *)ddc,
                                 A->super.nodes,
                                 A->super.myrank );

#if defined(PARSEC_PROF_TRACE)
    if(NULL != A->super.key_dim) {
        asprintf(&ddc->super.key_dim, "%s_dplasmawrapped", A->super.key_dim);
    }
#endif
    if(NULL != A->super.key_base) {
        parsec_data_collection_set_key((parsec_data_collection_t*)ddc, A->super.key_base);
    }

    ddc->dc_original = A;
    ddc->task_layout = LAPACK;
    parsec_data_collection_t * dc   = (parsec_data_collection_t *)ddc;
    dc->rank_of      = rank_of;
    dc->vpid_of      = vpid_of;
    dc->data_of      = data_of;
    dc->rank_of_key  = rank_of_key;
    dc->vpid_of_key  = vpid_of_key;
    dc->data_of_key  = data_of_key;
    dc->memory_base       = (NULL != A->super.memory_base) ? memory_base : NULL;
    dc->memory_range      = (NULL != A->super.memory_range) ? memory_range : NULL;
    dc->key_to_string     = key_to_string;

    ((parsec_data_collection_t *)ddc)->default_dtt = ((parsec_data_collection_t *)A)->default_dtt;

    return ddc;
}

/* PaRSEC moves the tiles of a LAPACK-storage matrix to and from the devices
 * itself, into device copies that are packed full tiles with the datatype
 * packed_dtt of the matrix. Describe it as a full tile in tile layout, so
 * that the bodies find the leading dimension of the device copies. Only the
 * datatype to info direction: no flow asks for this datatype. */
void dplasma_set_device_datatype_info(const dplasma_data_collection_t *ddc,
                                      const parsec_arena_datatype_t *tile_adt, int shape)
{
    const parsec_tiled_matrix_t *desc = ddc->dc_original;
    parsec_arena_datatype_t adt = { .arena = tile_adt->arena, .opaque_dtt = desc->packed_dtt };
    lapack_info_t info = { .lda = desc->mb, .rows = desc->mb, .cols = desc->nb,
                           .loc = DFULL_T, .shape = shape, .layout = TILED };

    if( PARSEC_DATATYPE_NULL == desc->packed_dtt ) return;
    dplasma_set_dtt_to_info(ddc, adt, &info);
}

void dplasma_cleanup_device_datatype_info(const dplasma_data_collection_t *ddc)
{
    dplasma_datatype_lapack_helper_t *dtt_entry;
    char static_desc[LAPACK_ADT_KEY_STR_SZ];
    parsec_key_t k;

    if( (PARSEC_DATATYPE_NULL == ddc->dc_original->packed_dtt) || (NULL == dplasma_datatypes_lapack_helper) ) return;
    snprintf( static_desc, LAPACK_ADT_KEY_STR_SZ, "%p|%"PRIxPTR"|-1|-1|-1", ddc, (intptr_t)ddc->dc_original->packed_dtt);
    k = (uint64_t)static_desc;
    parsec_hash_table_lock_bucket(dplasma_datatypes_lapack_helper, k);
    dtt_entry = (dplasma_datatype_lapack_helper_t *)parsec_hash_table_nolock_find(dplasma_datatypes_lapack_helper, k);
    if( NULL != dtt_entry ) {
        /* The arena belongs to the full tiles, and the datatype to the matrix */
        dplasma_datatypes_lapack_helper_release((void*)dtt_entry, NULL);
    }
    parsec_hash_table_unlock_bucket(dplasma_datatypes_lapack_helper, k);
}

void dplasma_unwrap_data_collection(dplasma_data_collection_t *ddc)
{
    free(ddc);
}
