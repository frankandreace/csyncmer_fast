#ifndef CSYNCMER_FAST_H
#define CSYNCMER_FAST_H

// Fast closed syncmer detection using ntHash32 - Pure C implementation
// Includes AVX2 SIMD acceleration when available

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __cplusplus
#include <atomic>
#define CSYNCMER_ATOMIC_INT std::atomic<int>
#define CSYNCMER_ATOMIC_LOAD(x) (x).load()
#define CSYNCMER_ATOMIC_STORE(x, v) (x).store(v)
#define CSYNCMER_ATOMIC_CAS(x, expected, desired) \
    (x).compare_exchange_strong((expected), (desired))
#define CSYNCMER_THREAD_LOCAL thread_local
#define CSYNCMER_ALIGNAS(n) alignas(n)
#else
#include <stdatomic.h>
#include <stdalign.h>
#define CSYNCMER_ATOMIC_INT atomic_int
#define CSYNCMER_ATOMIC_LOAD(x) atomic_load(&(x))
#define CSYNCMER_ATOMIC_STORE(x, v) atomic_store(&(x), v)
#define CSYNCMER_ATOMIC_CAS(x, expected, desired) \
    atomic_compare_exchange_strong(&(x), &(expected), (desired))
#define CSYNCMER_THREAD_LOCAL _Thread_local
#define CSYNCMER_ALIGNAS(n) alignas(n)
#endif

#ifdef __AVX2__
#include <immintrin.h>
#endif

#ifdef __BMI2__
#include <x86intrin.h>
#endif

// Portable aligned allocation (MinGW lacks aligned_alloc in C11 mode)
#if defined(_WIN32)
#include <malloc.h>
#define CSYNCMER_ALIGNED_ALLOC(align, size) _aligned_malloc((size), (align))
#define CSYNCMER_ALIGNED_FREE(p) _aligned_free(p)
#else
static inline void* csyncmer_aligned_alloc(size_t alignment, size_t size) {
    if (size > SIZE_MAX - (alignment - 1)) return NULL;
    size_t rounded_size = (size + alignment - 1) & ~(alignment - 1);
    return aligned_alloc(alignment, rounded_size);
}
#define CSYNCMER_ALIGNED_ALLOC(align, size) csyncmer_aligned_alloc((align), (size))
#define CSYNCMER_ALIGNED_FREE(p) free(p)
#endif

#ifdef __cplusplus
extern "C" {
#endif

// ============================================================================
// ntHash32 Constants and Helpers
// ============================================================================

static const uint32_t CSYNCMER_NTHASH32_F[4] = {
    0x95c60474,  // A
    0x62a02b4c,  // C
    0x82572324,  // T
    0x4be24456   // G
};

static inline uint32_t csyncmer_rotl7_32(uint32_t x) {
    return (x << 7) | (x >> 25);
}

static inline void csyncmer_make_f_rot_32(size_t S, uint32_t f_rot[4]) {
    // ntHash uses (k-1)*R rotation, matching nthash.hpp::make_f_rot
    uint32_t rot = (uint32_t)(((S - 1) * 7) & 31);
    for (int i = 0; i < 4; i++) {
        uint32_t x = CSYNCMER_NTHASH32_F[i];
        f_rot[i] = rot ? ((x << rot) | (x >> (32 - rot))) : x;
    }
}

// ============================================================================
// ASCII Lookup Tables
// ============================================================================

static inline void csyncmer_init_ascii_hash_table(uint32_t table[256]) {
    memset(table, 0, 256 * sizeof(uint32_t));
    table['A'] = table['a'] = CSYNCMER_NTHASH32_F[0];
    table['C'] = table['c'] = CSYNCMER_NTHASH32_F[1];
    table['T'] = table['t'] = CSYNCMER_NTHASH32_F[2];
    table['G'] = table['g'] = CSYNCMER_NTHASH32_F[3];
}

static inline void csyncmer_init_ascii_to_idx(uint8_t table[256]) {
    memset(table, 0, 256);
    table['A'] = table['a'] = 0;
    table['C'] = table['c'] = 1;
    table['T'] = table['t'] = 2;
    table['G'] = table['g'] = 3;
}

// ============================================================================
// Scalar Implementation: Fused RESCAN with Branch-free Updates
// Macro-generated for forward (CANONICAL=0) and canonical (CANONICAL=1) variants.
// Count vs positions handled via runtime if(out_positions) — compiler eliminates
// the branch when inlined with NULL.
// ============================================================================

static inline uint32_t csyncmer_rotr7_32(uint32_t x) {
    return (x >> 7) | (x << 25);
}

#define CSYNCMER_DEFINE_RESCAN_32(FUNC_NAME, CANONICAL, HASH_MASK)             \
static inline size_t FUNC_NAME(                                                \
    const char* sequence,                                                      \
    size_t length,                                                             \
    size_t K,                                                                  \
    size_t S,                                                                  \
    uint32_t* out_positions,                                                   \
    uint8_t* out_strands,                                                      \
    size_t max_positions                                                        \
) {                                                                            \
    if (!sequence || length < K || S < 2 || S >= K) {                          \
        return 0;                                                              \
    }                                                                          \
    if (out_positions && max_positions == 0) return 0;                          \
                                                                               \
    /* Initialize lookup tables */                                             \
    uint32_t F_ASCII[256];                                                     \
    uint8_t IDX_ASCII[256];                                                    \
    uint32_t f_rot[4];                                                         \
    csyncmer_init_ascii_hash_table(F_ASCII);                                   \
    csyncmer_init_ascii_to_idx(IDX_ASCII);                                     \
    csyncmer_make_f_rot_32(S, f_rot);                                          \
                                                                               \
    /* Canonical-only: RC rotation tables */                                   \
    uint32_t c_rot[4];                                                         \
    uint32_t RC32[4];                                                          \
    uint32_t RC32_ROTR7[4];                                                    \
    if (CANONICAL) {                                                           \
        uint32_t rot = (uint32_t)(((S - 1) * 7) & 31);                        \
        RC32[0] = 0x82572324; RC32[1] = 0x4be24456;                            \
        RC32[2] = 0x95c60474; RC32[3] = 0x62a02b4c;                            \
        RC32_ROTR7[0] = 0x4904ae46; RC32_ROTR7[1] = 0xac97c488;               \
        RC32_ROTR7[2] = 0xe92b8c08; RC32_ROTR7[3] = 0x98c54056;              \
        for (int ci = 0; ci < 4; ci++) {                                       \
            c_rot[ci] = rot ? ((RC32[ci] << rot) | (RC32[ci] >> (32 - rot))) : RC32[ci]; \
        }                                                                      \
    } else {                                                                   \
        (void)c_rot; (void)RC32; (void)RC32_ROTR7;                            \
    }                                                                          \
                                                                               \
    size_t window_size = K - S + 1;                                            \
    size_t num_smers = length - S + 1;                                         \
    const uint8_t* seq = (const uint8_t*)sequence;                             \
                                                                               \
    /* Power-of-2 circular buffer */                                           \
    size_t buf_size = 1;                                                       \
    while (buf_size < window_size) buf_size <<= 1;                             \
    size_t buf_mask = buf_size - 1;                                            \
    uint32_t* hash_buffer = (uint32_t*)malloc(buf_size * sizeof(uint32_t));     \
    if (!hash_buffer) return 0;                                                \
    uint8_t* strand_buffer = NULL;                                             \
    if (CANONICAL && out_strands) {                                            \
        strand_buffer = (uint8_t*)malloc(buf_size * sizeof(uint8_t));          \
        if (!strand_buffer) {                                                  \
            free(hash_buffer);                                                 \
            return 0;                                                          \
        }                                                                      \
    }                                                                          \
                                                                               \
    size_t syncmer_count = 0;                                                  \
                                                                               \
    /* First s-mer hash (forward) */                                           \
    uint32_t fw_hash = 0;                                                      \
    for (size_t j = 0; j < S; ++j) {                                           \
        fw_hash = csyncmer_rotl7_32(fw_hash) ^ F_ASCII[seq[j]];               \
    }                                                                          \
                                                                               \
    /* Canonical: also compute RC hash for first s-mer */                      \
    uint32_t rc_hash = 0;                                                      \
    if (CANONICAL) {                                                           \
        for (size_t j = 0; j < S; ++j) {                                       \
            rc_hash = csyncmer_rotl7_32(rc_hash) ^ RC32[IDX_ASCII[seq[S - 1 - j]]]; \
        }                                                                      \
    }                                                                          \
                                                                               \
    uint32_t effective_hash = fw_hash;                                         \
    if (CANONICAL) {                                                           \
        effective_hash = (fw_hash <= rc_hash) ? fw_hash : rc_hash;             \
    }                                                                          \
    effective_hash &= HASH_MASK;                                               \
    hash_buffer[0] = effective_hash;                                           \
    if (strand_buffer) strand_buffer[0] = (fw_hash <= rc_hash) ? 0 : 1;        \
                                                                               \
    /* Rolling state for forward */                                            \
    uint32_t fw = fw_hash ^ f_rot[IDX_ASCII[seq[0]]];                         \
                                                                               \
    /* Fill initial window */                                                  \
    for (size_t i = 1; i < window_size; ++i) {                                 \
        uint8_t new_last = seq[i + S - 1];                                     \
        uint8_t new_first = seq[i];                                            \
                                                                               \
        /* Forward rolling */                                                  \
        fw_hash = csyncmer_rotl7_32(fw) ^ F_ASCII[new_last];                   \
        fw = fw_hash ^ f_rot[IDX_ASCII[new_first]];                           \
                                                                               \
        if (CANONICAL) {                                                       \
            /* RC rolling: rc = rotr7(rc) ^ rotr7(RC[old_first]) ^ c_rot[new_last] */ \
            uint8_t old_first = seq[i - 1];                                    \
            uint8_t idx_old = IDX_ASCII[old_first];                            \
            uint8_t idx_new = IDX_ASCII[new_last];                             \
            rc_hash = csyncmer_rotr7_32(rc_hash) ^ RC32_ROTR7[idx_old] ^ c_rot[idx_new]; \
            effective_hash = (fw_hash <= rc_hash) ? fw_hash : rc_hash;         \
        } else {                                                               \
            effective_hash = fw_hash;                                          \
        }                                                                      \
        effective_hash &= HASH_MASK;                                           \
        hash_buffer[i & buf_mask] = effective_hash;                            \
        if (strand_buffer) {                                                   \
            strand_buffer[i & buf_mask] = (fw_hash <= rc_hash) ? 0 : 1;        \
        }                                                                      \
    }                                                                          \
                                                                               \
    /* Find minimum in first window */                                         \
    uint32_t min_hash = UINT32_MAX;                                            \
    size_t min_pos = 0;                                                        \
    for (size_t i = 0; i < window_size; ++i) {                                 \
        if (hash_buffer[i] < min_hash) {                                       \
            min_hash = hash_buffer[i];                                         \
            min_pos = i;                                                       \
        }                                                                      \
    }                                                                          \
                                                                               \
    /* Check first k-mer */                                                    \
    if (min_pos == 0 || min_pos == window_size - 1) {                          \
        if (out_positions) {                                                   \
            if (syncmer_count >= max_positions) {                              \
                fprintf(stderr, "csyncmer error: output buffer too small"      \
                        " (max_positions=%zu)\n", max_positions);              \
                free(strand_buffer);                                           \
                free(hash_buffer);                                             \
                return 0;                                                      \
            }                                                                  \
            out_positions[syncmer_count] = 0;                                  \
            if (CANONICAL && out_strands) {                                    \
                out_strands[syncmer_count] = strand_buffer[min_pos & buf_mask]; \
            }                                                                  \
        }                                                                      \
        syncmer_count++;                                                       \
    }                                                                          \
                                                                               \
    /* Main loop with branch-free min update */                                \
    for (size_t kmer_idx = 1; kmer_idx < num_smers - window_size + 1; ++kmer_idx) { \
        size_t i = kmer_idx + window_size - 1;                                 \
        uint8_t new_last = seq[i + S - 1];                                     \
        uint8_t new_first = seq[i];                                            \
                                                                               \
        /* Forward rolling */                                                  \
        fw_hash = csyncmer_rotl7_32(fw) ^ F_ASCII[new_last];                   \
        fw = fw_hash ^ f_rot[IDX_ASCII[new_first]];                           \
                                                                               \
        if (CANONICAL) {                                                       \
            uint8_t old_first = seq[i - 1];                                    \
            uint8_t idx_old = IDX_ASCII[old_first];                            \
            uint8_t idx_new = IDX_ASCII[new_last];                             \
            rc_hash = csyncmer_rotr7_32(rc_hash) ^ RC32_ROTR7[idx_old] ^ c_rot[idx_new]; \
            effective_hash = (fw_hash <= rc_hash) ? fw_hash : rc_hash;         \
        } else {                                                               \
            effective_hash = fw_hash;                                          \
        }                                                                      \
        effective_hash &= HASH_MASK;                                           \
        hash_buffer[i & buf_mask] = effective_hash;                            \
        if (strand_buffer) {                                                   \
            strand_buffer[i & buf_mask] = (fw_hash <= rc_hash) ? 0 : 1;        \
        }                                                                      \
                                                                               \
        /* RESCAN: update minimum */                                           \
        if (min_pos < kmer_idx) {                                              \
            min_hash = UINT32_MAX;                                             \
            for (size_t j = kmer_idx; j <= i; ++j) {                           \
                uint32_t h = hash_buffer[j & buf_mask];                        \
                if (h < min_hash) {                                            \
                    min_hash = h;                                              \
                    min_pos = j;                                               \
                }                                                              \
            }                                                                  \
        } else {                                                               \
            if (effective_hash < min_hash) {                                   \
                min_hash = effective_hash;                                      \
                min_pos = i;                                                   \
            }                                                                  \
        }                                                                      \
                                                                               \
        /* Check closed syncmer condition */                                   \
        size_t min_offset = min_pos - kmer_idx;                                \
        if (min_offset == 0 || min_offset == window_size - 1) {                \
            if (out_positions) {                                               \
                if (syncmer_count >= max_positions) {                          \
                    fprintf(stderr, "csyncmer error: output buffer too small"  \
                            " (max_positions=%zu)\n", max_positions);          \
                    free(strand_buffer);                                       \
                    free(hash_buffer);                                         \
                    return 0;                                                  \
                }                                                              \
                out_positions[syncmer_count] = (uint32_t)kmer_idx;             \
                if (CANONICAL && out_strands) {                                \
                    out_strands[syncmer_count] =                               \
                        strand_buffer[min_pos & buf_mask];                     \
                }                                                              \
            }                                                                  \
            syncmer_count++;                                                   \
        }                                                                      \
    }                                                                          \
                                                                               \
    free(strand_buffer);                                                       \
    free(hash_buffer);                                                         \
    return syncmer_count;                                                      \
}

/* Internal functions. The 32-bit ones are behind csyncmer_exact_*. The 16-bit ones
   compare the same hash bits as the SIMD code, which uses them below 64 k-mers. */
CSYNCMER_DEFINE_RESCAN_32(csyncmer_rescan_32_, 0, 0xFFFFFFFFu)
CSYNCMER_DEFINE_RESCAN_32(csyncmer_canonical_rescan_32_, 1, 0xFFFFFFFFu)
CSYNCMER_DEFINE_RESCAN_32(csyncmer_rescan_16_, 0, 0xFFFF0000u)
CSYNCMER_DEFINE_RESCAN_32(csyncmer_canonical_rescan_16_, 1, 0xFFFF0000u)

// ============================================================================
// Scalar API, exact 32-bit hashes
// ============================================================================
// In the whole public API, plain names are canonical (strand-independent hash)
// and *_singlestrand names hash the forward strand only.
// *_unsafe names assume the sequence is only A/C/G/T; the others split at N's.

static inline size_t csyncmer_exact_count_singlestrand_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S
) {
    return csyncmer_rescan_32_(sequence, length, K, S, NULL, NULL, 0);
}

static inline size_t csyncmer_exact_positions_singlestrand_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S,
    uint32_t* out_positions,
    size_t max_positions
) {
    return csyncmer_rescan_32_(sequence, length, K, S, out_positions, NULL, max_positions);
}

static inline size_t csyncmer_exact_count_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S
) {
    return csyncmer_canonical_rescan_32_(sequence, length, K, S, NULL, NULL, 0);
}

static inline size_t csyncmer_exact_positions_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S,
    uint32_t* out_positions,
    uint8_t* out_strands,
    size_t max_positions
) {
    return csyncmer_canonical_rescan_32_(sequence, length, K, S, out_positions, out_strands, max_positions);
}

// ============================================================================
// ntHash64 Constants and Helpers
// ============================================================================

static const uint64_t CSYNCMER_NTHASH64_F[4] = {
    0x3c8bfbb395c60474ULL,  // A
    0x3193c18562a02b4cULL,  // C
    0x20323ed082572324ULL,  // T
    0x295549f54be24456ULL   // G
};

// Reverse complement constants: A↔T (0↔2), C↔G (1↔3)
// RC[base] = F[complement(base)]
// Index mapping: A=0, C=1, T=2, G=3
static const uint64_t CSYNCMER_NTHASH64_RC[4] = {
    0x20323ed082572324ULL,  // RC[A] (idx 0) = F[T] = F[2]
    0x295549f54be24456ULL,  // RC[C] (idx 1) = F[G] = F[3]
    0x3c8bfbb395c60474ULL,  // RC[T] (idx 2) = F[A] = F[0]
    0x3193c18562a02b4cULL   // RC[G] (idx 3) = F[C] = F[1]
};

// Pre-computed rotr7(RC[base]) for optimized canonical iterator
// Eliminates one rotation per iteration in RC rolling formula
static const uint64_t CSYNCMER_NTHASH64_RC_ROTR7[4] = {
    0x4840647da104ae46ULL,  // rotr7(RC[A]) = rotr7(0x20323ed082572324)
    0xac52aa93ea97c488ULL,  // rotr7(RC[C]) = rotr7(0x295549f54be24456)
    0xe87917f7672b8c08ULL,  // rotr7(RC[T]) = rotr7(0x3c8bfbb395c60474)
    0x986327830ac54056ULL   // rotr7(RC[G]) = rotr7(0x3193c18562a02b4c)
};

static inline uint64_t csyncmer_rotl7_64(uint64_t x) {
    return (x << 7) | (x >> 57);
}

static inline uint64_t csyncmer_rotr7_64(uint64_t x) {
    return (x >> 7) | (x << 57);
}

static inline void csyncmer_make_f_rot_64(size_t S, uint64_t f_rot[4]) {
    // ntHash uses (k-1)*R rotation
    uint32_t rot = (uint32_t)(((S - 1) * 7) & 63);
    for (int i = 0; i < 4; i++) {
        uint64_t x = CSYNCMER_NTHASH64_F[i];
        f_rot[i] = rot ? ((x << rot) | (x >> (64 - rot))) : x;
    }
}

// RC rotation table for canonical hashing
// Used for: rol(RC[new_last], (S-1)*7) in RC rolling formula
static inline void csyncmer_make_c_rot_64(size_t S, uint64_t c_rot[4]) {
    uint32_t rot = (uint32_t)(((S - 1) * 7) & 63);
    for (int i = 0; i < 4; i++) {
        uint64_t x = CSYNCMER_NTHASH64_RC[i];
        c_rot[i] = rot ? ((x << rot) | (x >> (64 - rot))) : x;  // left rotation
    }
}

static inline void csyncmer_init_ascii_hash_table_64(uint64_t table[256]) {
    memset(table, 0, 256 * sizeof(uint64_t));
    table['A'] = table['a'] = CSYNCMER_NTHASH64_F[0];
    table['C'] = table['c'] = CSYNCMER_NTHASH64_F[1];
    table['T'] = table['t'] = CSYNCMER_NTHASH64_F[2];
    table['G'] = table['g'] = CSYNCMER_NTHASH64_F[3];
}

static inline void csyncmer_init_ascii_rc_table_64(uint64_t table[256]) {
    memset(table, 0, 256 * sizeof(uint64_t));
    table['A'] = table['a'] = CSYNCMER_NTHASH64_RC[0];  // A→T
    table['C'] = table['c'] = CSYNCMER_NTHASH64_RC[1];  // C→G
    table['T'] = table['t'] = CSYNCMER_NTHASH64_RC[2];  // T→A
    table['G'] = table['g'] = CSYNCMER_NTHASH64_RC[3];  // G→C
}

// Pre-computed rotr7(RC[base]) lookup table for canonical iterator optimization
static inline void csyncmer_init_ascii_rc_rotr7_table_64(uint64_t table[256]) {
    memset(table, 0, 256 * sizeof(uint64_t));
    table['A'] = table['a'] = CSYNCMER_NTHASH64_RC_ROTR7[0];
    table['C'] = table['c'] = CSYNCMER_NTHASH64_RC_ROTR7[1];
    table['T'] = table['t'] = CSYNCMER_NTHASH64_RC_ROTR7[2];
    table['G'] = table['g'] = CSYNCMER_NTHASH64_RC_ROTR7[3];
}

// ============================================================================
// Shared Static Lookup Tables for 64-bit Iterator
// ============================================================================

static uint64_t CSYNCMER_F_ASCII_64[256];
static uint64_t CSYNCMER_RC_ASCII_64[256];
static uint64_t CSYNCMER_RC_ROTR7_ASCII_64[256];  // Pre-computed rotr7(RC[base])
static uint8_t CSYNCMER_IDX_ASCII[256];
static CSYNCMER_ATOMIC_INT CSYNCMER_TABLES_INITIALIZED
#ifdef __cplusplus
    = {0}
#else
    = 0
#endif
    ;

static inline void csyncmer_ensure_tables_initialized(void) {
    if (CSYNCMER_ATOMIC_LOAD(CSYNCMER_TABLES_INITIALIZED) == 2) return;

    int expected = 0;
    if (CSYNCMER_ATOMIC_CAS(CSYNCMER_TABLES_INITIALIZED, expected, 1)) {
        csyncmer_init_ascii_hash_table_64(CSYNCMER_F_ASCII_64);
        csyncmer_init_ascii_rc_table_64(CSYNCMER_RC_ASCII_64);
        csyncmer_init_ascii_rc_rotr7_table_64(CSYNCMER_RC_ROTR7_ASCII_64);
        csyncmer_init_ascii_to_idx(CSYNCMER_IDX_ASCII);
        CSYNCMER_ATOMIC_STORE(CSYNCMER_TABLES_INITIALIZED, 2);
        return;
    }

    while (CSYNCMER_ATOMIC_LOAD(CSYNCMER_TABLES_INITIALIZED) != 2) {
    }
}

// ============================================================================
// 64-bit Iterator API (scalar, portable, exact)
// ============================================================================
// Like the default functions, the iterators split at N's and other non-ACGT
// letters: they walk one ACGT-only segment after the other.

static inline int csyncmer_next_acgt_segment(
    const char* sequence, size_t length, size_t* cursor, size_t* beg, size_t* end);

// Optimized iterator state - shared lookup tables, local variable caching
typedef struct CsyncmerIteratorSinglestrand {
    size_t length;
    size_t K;
    size_t cursor;             // Where to look for the next segment
    size_t beg;                // Start of the current segment
    const uint8_t* seq;
    uint64_t* hash_buffer;
    uint64_t hash;
    uint64_t fw;
    uint64_t min_hash;
    size_t min_pos;
    size_t kmer_idx;
    size_t end_kmer;           // End of the current segment's k-mers
    size_t window_size;
    size_t S;
    size_t buf_mask;
    uint64_t f_rot[4];  // Small rotation table (fits in cache line)
} CsyncmerIteratorSinglestrand;

// Move to the next segment of at least K letters and hash its first window.
// Returns 0 if there is none.
static inline int csyncmer_iterator_next_segment_singlestrand_(CsyncmerIteratorSinglestrand* iter) {
    const size_t S = iter->S;
    size_t cursor = iter->cursor, beg, end;  // iter itself stays in registers
    do {
        if (!csyncmer_next_acgt_segment((const char*)iter->seq, iter->length,
                                        &cursor, &beg, &end)) return 0;
    } while (end - beg < iter->K);
    iter->cursor = cursor;
    iter->beg = beg;
    iter->end_kmer = end - iter->K + 1;

    // Use shared static tables for initialization
    const uint64_t* F_ASCII = CSYNCMER_F_ASCII_64;
    const uint8_t* IDX_ASCII = CSYNCMER_IDX_ASCII;

    // Compute first s-mer hash
    uint64_t hash = 0;
    for (size_t j = 0; j < S; ++j) {
        hash = csyncmer_rotl7_64(hash) ^ F_ASCII[iter->seq[beg + j]];
    }
    iter->hash = hash;
    iter->fw = hash ^ iter->f_rot[IDX_ASCII[iter->seq[beg]]];
    iter->hash_buffer[beg & iter->buf_mask] = hash;

    // Fill initial window with remaining s-mer hashes
    for (size_t i = beg + 1; i < beg + iter->window_size; ++i) {
        hash = csyncmer_rotl7_64(iter->fw) ^ F_ASCII[iter->seq[i + S - 1]];
        iter->fw = hash ^ iter->f_rot[IDX_ASCII[iter->seq[i]]];
        iter->hash_buffer[i & iter->buf_mask] = hash;
    }
    iter->hash = hash;

    // Find minimum in first window
    uint64_t min_hash = UINT64_MAX;
    size_t min_pos = beg;
    for (size_t i = beg; i < beg + iter->window_size; ++i) {
        uint64_t h = iter->hash_buffer[i & iter->buf_mask];
        if (h < min_hash) {
            min_hash = h;
            min_pos = i;
        }
    }
    iter->min_hash = min_hash;
    iter->min_pos = min_pos;
    iter->kmer_idx = beg;

    return 1;
}

// Create iterator for closed syncmer detection
// K = total syncmer length, S = smer size (window_size = K - S + 1)
static inline CsyncmerIteratorSinglestrand* csyncmer_iterator_create_singlestrand(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S
) {
    if (!sequence || length < K || S < 2 || S >= K) {
        return NULL;
    }

    // Ensure shared lookup tables are initialized
    csyncmer_ensure_tables_initialized();

    CsyncmerIteratorSinglestrand* iter = (CsyncmerIteratorSinglestrand*)malloc(sizeof(CsyncmerIteratorSinglestrand));
    if (!iter) return NULL;

    iter->seq = (const uint8_t*)sequence;
    iter->length = length;
    iter->K = K;
    iter->S = S;
    iter->window_size = K - S + 1;
    iter->cursor = 0;
    iter->beg = 0;
    iter->end_kmer = 0;
    iter->kmer_idx = 1;  // Exhausted, unless there is a segment

    // Initialize S-dependent rotation table
    csyncmer_make_f_rot_64(S, iter->f_rot);

    // Allocate power-of-2 circular buffer
    size_t buf_size = 1;
    while (buf_size < iter->window_size) buf_size <<= 1;
    iter->buf_mask = buf_size - 1;
    iter->hash_buffer = (uint64_t*)malloc(buf_size * sizeof(uint64_t));
    if (!iter->hash_buffer) {
        free(iter);
        return NULL;
    }

    csyncmer_iterator_next_segment_singlestrand_(iter);
    return iter;
}

// Get next syncmer position. Returns 1 if valid, 0 when exhausted.
static inline int csyncmer_iterator_next_singlestrand(
    CsyncmerIteratorSinglestrand* iter,
    size_t* pos
) {
    if (!iter) return 0;

next_segment:;
    // Cache hot state in local variables for register allocation
    const uint8_t* seq = iter->seq;
    size_t kmer_idx = iter->kmer_idx;
    const size_t end_kmer = iter->end_kmer;
    const size_t window_size = iter->window_size;
    const size_t S = iter->S;
    uint64_t hash = iter->hash;
    uint64_t fw = iter->fw;
    uint64_t min_hash = iter->min_hash;
    size_t min_pos = iter->min_pos;
    const size_t buf_mask = iter->buf_mask;
    uint64_t* hash_buffer = iter->hash_buffer;
    const uint64_t* f_rot = iter->f_rot;

    // Use shared static tables
    const uint64_t* F_ASCII = CSYNCMER_F_ASCII_64;
    const uint8_t* IDX_ASCII = CSYNCMER_IDX_ASCII;

    // Check first k-mer on first call
    if (kmer_idx == iter->beg) {
        size_t min_offset = min_pos - kmer_idx;
        if (min_offset == 0 || min_offset == window_size - 1) {
            *pos = kmer_idx;
            iter->kmer_idx = kmer_idx + 1;
            return 1;
        }
        kmer_idx++;
    }

    // Main loop
    while (kmer_idx < end_kmer) {
        size_t i = kmer_idx + window_size - 1;

        // Compute new hash for the new s-mer entering the window
        hash = csyncmer_rotl7_64(fw) ^ F_ASCII[seq[i + S - 1]];
        fw = hash ^ f_rot[IDX_ASCII[seq[i]]];
        hash_buffer[i & buf_mask] = hash;

        // RESCAN: update minimum
        if (min_pos < kmer_idx) {
            // Minimum fell out of window - rescan
            min_hash = UINT64_MAX;
            for (size_t j = kmer_idx; j <= i; ++j) {
                uint64_t h = hash_buffer[j & buf_mask];
                if (h < min_hash) {
                    min_hash = h;
                    min_pos = j;
                }
            }
        } else {
            // Check if new hash is smaller
            if (hash < min_hash) {
                min_hash = hash;
                min_pos = i;
            }
        }

        // Check closed syncmer condition
        size_t min_offset = min_pos - kmer_idx;
        size_t current_kmer = kmer_idx;
        kmer_idx++;

        if (min_offset == 0 || min_offset == window_size - 1) {
            // Write back modified state
            iter->hash = hash;
            iter->fw = fw;
            iter->min_hash = min_hash;
            iter->min_pos = min_pos;
            iter->kmer_idx = kmer_idx;
            *pos = current_kmer;
            return 1;
        }
    }

    iter->kmer_idx = kmer_idx;
    if (csyncmer_iterator_next_segment_singlestrand_(iter)) goto next_segment;
    return 0;  // Exhausted
}

// Free iterator
static inline void csyncmer_iterator_destroy_singlestrand(CsyncmerIteratorSinglestrand* iter) {
    if (iter) {
        if (iter->hash_buffer) {
            free(iter->hash_buffer);
        }
        free(iter);
    }
}

// ============================================================================
// 64-bit Canonical Iterator API (strand-independent, scalar, portable, exact)
// ============================================================================

// Canonical iterator state - computes min(forward, reverse_complement) hash
typedef struct CsyncmerIterator {
    size_t length;
    size_t K;
    size_t cursor;             // Where to look for the next segment
    size_t beg;                // Start of the current segment
    const uint8_t* seq;
    uint64_t* hash_buffer;     // Stores min(fw, rc) for each s-mer
    uint8_t* strand_buffer;    // Stores strand info: 0=forward, 1=RC
    uint64_t fw_hash;          // Current forward hash
    uint64_t rc_hash;          // Current reverse complement hash
    uint64_t min_hash;
    size_t min_pos;
    size_t kmer_idx;
    size_t end_kmer;           // End of the current segment's k-mers
    size_t window_size;
    size_t S;
    size_t buf_mask;
    uint64_t f_rot[4];         // Forward rotation table: F[base] << ((S-1)*7)
    uint64_t c_rot[4];         // RC rotation table: RC[base] << ((S-1)*7)
} CsyncmerIterator;

// Move to the next segment of at least K letters and hash its first window.
// Returns 0 if there is none.
static inline int csyncmer_iterator_next_segment_(CsyncmerIterator* iter) {
    const size_t S = iter->S;
    size_t cursor = iter->cursor, beg, end;  // iter itself stays in registers
    do {
        if (!csyncmer_next_acgt_segment((const char*)iter->seq, iter->length,
                                        &cursor, &beg, &end)) return 0;
    } while (end - beg < iter->K);
    iter->cursor = cursor;
    iter->beg = beg;
    iter->end_kmer = end - iter->K + 1;

    // Use shared static tables
    const uint64_t* F_ASCII = CSYNCMER_F_ASCII_64;
    const uint64_t* RC_ASCII = CSYNCMER_RC_ASCII_64;
    const uint64_t* RC_ROTR7_ASCII = CSYNCMER_RC_ROTR7_ASCII_64;
    const uint8_t* IDX_ASCII = CSYNCMER_IDX_ASCII;

    // Compute first s-mer hash (both forward and RC)
    // Forward: process bases left to right with rotl7
    // RC: process bases right to left with rotl7 (same rotation, different order)
    uint64_t fw_hash = 0;
    uint64_t rc_hash = 0;
    for (size_t j = 0; j < S; ++j) {
        fw_hash = csyncmer_rotl7_64(fw_hash) ^ F_ASCII[iter->seq[beg + j]];
        rc_hash = csyncmer_rotl7_64(rc_hash) ^ RC_ASCII[iter->seq[beg + S - 1 - j]];
    }

    // Canonical hash = min(fw, rc), track strand
    // Fused comparison: single compare for both hash selection and strand
    int is_fw = (fw_hash <= rc_hash);
    uint64_t canon_hash = is_fw ? fw_hash : rc_hash;
    uint8_t strand = !is_fw;

    iter->hash_buffer[beg & iter->buf_mask] = canon_hash;
    iter->strand_buffer[beg & iter->buf_mask] = strand;
    iter->fw_hash = fw_hash;
    iter->rc_hash = rc_hash;

    // Fill initial window with remaining s-mer hashes using rolling
    // Optimized: pre-computed rotr7(RC[base]) table eliminates one rotation
    // ILP: interleave fw/rc computations for parallel execution
    for (size_t i = beg + 1; i < beg + iter->window_size; ++i) {
        uint8_t old_first = iter->seq[i - 1];
        uint8_t new_last = iter->seq[i + S - 1];

        // Cache index lookups (computed once, used twice)
        uint8_t idx_old = IDX_ASCII[old_first];
        uint8_t idx_new = IDX_ASCII[new_last];

        // Forward rolling (start fw_state computation)
        uint64_t fw_state = fw_hash ^ iter->f_rot[idx_old];

        // RC rotation (start early for ILP - CPU can execute in parallel with fw)
        uint64_t rc_rotr = csyncmer_rotr7_64(rc_hash);

        // Complete forward rolling
        fw_hash = csyncmer_rotl7_64(fw_state) ^ F_ASCII[new_last];

        // Complete RC rolling (use pre-computed rotr7 table - no rotation needed!)
        rc_hash = rc_rotr ^ RC_ROTR7_ASCII[old_first] ^ iter->c_rot[idx_new];

        // Fused comparison: single compare for both hash selection and strand
        is_fw = (fw_hash <= rc_hash);
        canon_hash = is_fw ? fw_hash : rc_hash;
        strand = !is_fw;

        iter->hash_buffer[i & iter->buf_mask] = canon_hash;
        iter->strand_buffer[i & iter->buf_mask] = strand;
    }

    iter->fw_hash = fw_hash;
    iter->rc_hash = rc_hash;

    // Find minimum in first window
    uint64_t min_hash = UINT64_MAX;
    size_t min_pos = beg;
    for (size_t i = beg; i < beg + iter->window_size; ++i) {
        uint64_t h = iter->hash_buffer[i & iter->buf_mask];
        if (h < min_hash) {
            min_hash = h;
            min_pos = i;
        }
    }
    iter->min_hash = min_hash;
    iter->min_pos = min_pos;
    iter->kmer_idx = beg;

    return 1;
}

// Create canonical iterator for strand-independent syncmer detection
// K = total syncmer length, S = smer size (window_size = K - S + 1)
// Returns NULL on invalid input or allocation failure
static inline CsyncmerIterator* csyncmer_iterator_create(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S
) {
    if (!sequence || length < K || S < 2 || S >= K) {
        return NULL;
    }

    // Ensure shared lookup tables are initialized
    csyncmer_ensure_tables_initialized();

    CsyncmerIterator* iter = (CsyncmerIterator*)malloc(sizeof(CsyncmerIterator));
    if (!iter) return NULL;

    iter->seq = (const uint8_t*)sequence;
    iter->length = length;
    iter->K = K;
    iter->S = S;
    iter->window_size = K - S + 1;
    iter->cursor = 0;
    iter->beg = 0;
    iter->end_kmer = 0;
    iter->kmer_idx = 1;  // Exhausted, unless there is a segment

    // Initialize rotation tables
    csyncmer_make_f_rot_64(S, iter->f_rot);
    csyncmer_make_c_rot_64(S, iter->c_rot);

    // Allocate power-of-2 circular buffer for canonical hashes
    size_t buf_size = 1;
    while (buf_size < iter->window_size) buf_size <<= 1;
    iter->buf_mask = buf_size - 1;
    iter->hash_buffer = (uint64_t*)malloc(buf_size * sizeof(uint64_t));
    iter->strand_buffer = (uint8_t*)malloc(buf_size * sizeof(uint8_t));
    if (!iter->hash_buffer || !iter->strand_buffer) {
        free(iter->hash_buffer);
        free(iter->strand_buffer);
        free(iter);
        return NULL;
    }

    csyncmer_iterator_next_segment_(iter);
    return iter;
}

// Get next syncmer position and strand. Returns 1 if valid, 0 when exhausted.
// pos: output for syncmer position in sequence
// strand: output for which strand had minimal s-mer (0=forward, 1=RC)
static inline int csyncmer_iterator_next(
    CsyncmerIterator* iter,
    size_t* pos,
    int* strand
) {
    if (!iter) return 0;

next_segment:;
    // Cache hot state in local variables for register allocation
    const uint8_t* seq = iter->seq;
    size_t kmer_idx = iter->kmer_idx;
    const size_t end_kmer = iter->end_kmer;
    const size_t window_size = iter->window_size;
    const size_t S = iter->S;
    uint64_t fw_hash = iter->fw_hash;
    uint64_t rc_hash = iter->rc_hash;
    uint64_t min_hash = iter->min_hash;
    size_t min_pos = iter->min_pos;
    const size_t buf_mask = iter->buf_mask;
    uint64_t* hash_buffer = iter->hash_buffer;
    uint8_t* strand_buffer = iter->strand_buffer;
    const uint64_t* f_rot = iter->f_rot;
    const uint64_t* c_rot = iter->c_rot;

    // Use shared static tables
    const uint64_t* F_ASCII = CSYNCMER_F_ASCII_64;
    const uint64_t* RC_ROTR7_ASCII = CSYNCMER_RC_ROTR7_ASCII_64;
    const uint8_t* IDX_ASCII = CSYNCMER_IDX_ASCII;

    // Check first k-mer on first call
    if (kmer_idx == iter->beg) {
        size_t min_offset = min_pos - kmer_idx;
        if (min_offset == 0 || min_offset == window_size - 1) {
            *pos = kmer_idx;
            *strand = strand_buffer[min_pos & buf_mask];
            iter->kmer_idx = kmer_idx + 1;
            return 1;
        }
        kmer_idx++;
    }

    // Main loop - optimized with pre-computed rotr7 and ILP restructuring
    while (kmer_idx < end_kmer) {
        size_t i = kmer_idx + window_size - 1;  // s-mer position entering window

        // Rolling hash computation
        uint8_t old_first = seq[i - 1];
        uint8_t new_last = seq[i + S - 1];

        // Cache index lookups (computed once, used twice)
        uint8_t idx_old = IDX_ASCII[old_first];
        uint8_t idx_new = IDX_ASCII[new_last];

        // Forward rolling (start fw_state computation)
        uint64_t fw_state = fw_hash ^ f_rot[idx_old];

        // RC rotation (start early for ILP - CPU can execute in parallel with fw)
        uint64_t rc_rotr = csyncmer_rotr7_64(rc_hash);

        // Complete forward rolling
        fw_hash = csyncmer_rotl7_64(fw_state) ^ F_ASCII[new_last];

        // Complete RC rolling (use pre-computed rotr7 table - no rotation needed!)
        rc_hash = rc_rotr ^ RC_ROTR7_ASCII[old_first] ^ c_rot[idx_new];

        // Fused comparison: single compare for both hash selection and strand
        int is_fw = (fw_hash <= rc_hash);
        uint64_t canon_hash = is_fw ? fw_hash : rc_hash;
        uint8_t cur_strand = !is_fw;

        hash_buffer[i & buf_mask] = canon_hash;
        strand_buffer[i & buf_mask] = cur_strand;

        // RESCAN: update minimum
        if (min_pos < kmer_idx) {
            // Minimum fell out of window - rescan
            min_hash = UINT64_MAX;
            for (size_t j = kmer_idx; j <= i; ++j) {
                uint64_t h = hash_buffer[j & buf_mask];
                if (h < min_hash) {
                    min_hash = h;
                    min_pos = j;
                }
            }
        } else {
            // Check if new hash is smaller
            if (canon_hash < min_hash) {
                min_hash = canon_hash;
                min_pos = i;
            }
        }

        // Check closed syncmer condition
        size_t min_offset = min_pos - kmer_idx;
        size_t current_kmer = kmer_idx;
        kmer_idx++;

        if (min_offset == 0 || min_offset == window_size - 1) {
            // Write back modified state
            iter->fw_hash = fw_hash;
            iter->rc_hash = rc_hash;
            iter->min_hash = min_hash;
            iter->min_pos = min_pos;
            iter->kmer_idx = kmer_idx;
            *pos = current_kmer;
            *strand = strand_buffer[min_pos & buf_mask];
            return 1;
        }
    }

    iter->kmer_idx = kmer_idx;
    if (csyncmer_iterator_next_segment_(iter)) goto next_segment;
    return 0;  // Exhausted
}

// Free canonical iterator
static inline void csyncmer_iterator_destroy(CsyncmerIterator* iter) {
    if (iter) {
        free(iter->hash_buffer);
        free(iter->strand_buffer);
        free(iter);
    }
}

// ============================================================================
// Optimized Two-Stack with SIMD 2-bit Packing and Parallel Hash
#ifdef __AVX2__
// Uses techniques from simd-minimizers:
// - 2-bit DNA packing (4 bases/byte)
// - SIMD table lookup for parallel hash computation
// - SIMD gather for loading all chunks simultaneously
// ============================================================================

// 2-bit pack table: A=0, C=1, T=2, G=3
// Note: Uses the same layout as base_to_bits (A=65, a=97, etc.)
static inline uint8_t csyncmer_pack_base(char c) {
    // Simple branchless lookup: A/a=0, C/c=1, T/t=2, G/g=3
    static const uint8_t table[256] = {
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 0-15
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 16-31
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 32-47
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 48-63
        0,0,0,1,0,0,0,3,0,0,0,0,0,0,0,0, // 64-79:  A=65->0, C=67->1, G=71->3
        0,0,0,0,2,0,0,0,0,0,0,0,0,0,0,0, // 80-95:  T=84->2
        0,0,0,1,0,0,0,3,0,0,0,0,0,0,0,0, // 96-111: a=97->0, c=99->1, g=103->3
        0,0,0,0,2,0,0,0,0,0,0,0,0,0,0,0, // 112-127: t=116->2
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 128-143
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 144-159
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 160-175
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 176-191
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 192-207
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 208-223
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, // 224-239
        0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0  // 240-255
    };
    return table[(uint8_t)c];
}

// SIMD hash table (4 elements, repeated in both 128-bit halves)
// Using lower 32 bits of 64-bit ntHash constants
alignas(32) static const uint32_t CSYNCMER_SIMD_F32[8] = {
    0x95c60474,  // A (from 0x3c8bfbb395c60474)
    0x62a02b4c,  // C (from 0x3193c18562a02b4c)
    0x82572324,  // T (from 0x2032ed0082572324)
    0x4be24456,  // G (from 0x295549f54be24456)
    0x95c60474,  // A (repeated)
    0x62a02b4c,  // C
    0x82572324,  // T
    0x4be24456   // G
};

// 32-bit RC (reverse complement) constants: RC[base] = F[complement(base)]
// A↔T (0↔2), C↔G (1↔3)
alignas(32) static const uint32_t CSYNCMER_SIMD_RC32[8] = {
    0x82572324,  // RC[A] (idx 0) = F[T] = F[2]
    0x4be24456,  // RC[C] (idx 1) = F[G] = F[3]
    0x95c60474,  // RC[T] (idx 2) = F[A] = F[0]
    0x62a02b4c,  // RC[G] (idx 3) = F[C] = F[1]
    0x82572324,  // RC[A] (repeated)
    0x4be24456,  // RC[C]
    0x95c60474,  // RC[T]
    0x62a02b4c   // RC[G]
};

// Pre-computed rotr7(RC[base]) for optimized canonical SIMD computation
// Eliminates one rotation per iteration in RC rolling formula
// rotr7(x) = (x >> 7) | (x << 25) for 32-bit
alignas(32) static const uint32_t CSYNCMER_SIMD_RC32_ROTR7[8] = {
    0x4904ae46,  // rotr7(RC[A]) = rotr7(0x82572324)
    0xac97c488,  // rotr7(RC[C]) = rotr7(0x4be24456)
    0xe92b8c08,  // rotr7(RC[T]) = rotr7(0x95c60474)
    0x98c54056,  // rotr7(RC[G]) = rotr7(0x62a02b4c)
    0x4904ae46,  // repeated
    0xac97c488,
    0xe92b8c08,
    0x98c54056
};

// SIMD table lookup. Only the low 2 bits of each index are used, so the caller
// need not mask them. In-lane permute: the table must be repeated in both halves.
static inline __m256i csyncmer_simd_lookup(__m256i table, __m256i indices) {
    return _mm256_castps_si256(
        _mm256_permutevar_ps(_mm256_castsi256_ps(table), indices));
}

// SIMD rotate left by 7 bits (32-bit elements)
static inline __m256i csyncmer_simd_rotl7(__m256i x) {
    return _mm256_or_si256(_mm256_slli_epi32(x, 7), _mm256_srli_epi32(x, 25));
}

// SIMD rotate right by 7 bits (32-bit elements) - for canonical RC rolling
static inline __m256i csyncmer_simd_rotr7(__m256i x) {
    return _mm256_or_si256(_mm256_srli_epi32(x, 7), _mm256_slli_epi32(x, 25));
}

// 0xFF for each byte that is one of ACGTacgt, else 0. The low nibble selects the
// only (lowercased) letter that the byte may be.
static inline __m256i csyncmer_simd_acgt_mask(__m256i chars) {
    const __m256i letters = _mm256_setr_epi8(
        0, 'a', 0, 'c', 't', 0, 0, 'g', 0, 0, 0, 0, 0, 0, 0, 0,
        0, 'a', 0, 'c', 't', 0, 0, 'g', 0, 0, 0, 0, 0, 0, 0, 0);
    return _mm256_cmpeq_epi8(_mm256_shuffle_epi8(letters, chars),
                             _mm256_or_si256(chars, _mm256_set1_epi8(0x20)));
}

// Pack 32 ASCII bases into 8 bytes, 4 bases per byte, first base in the low bits.
// The base code is bits 1-2 of the ASCII byte: A=0, C=1, T=2, G=3.
static inline void csyncmer_pack_32(__m256i chars, uint8_t* out) {
#ifndef __BMI2__
    // Builds without BMI2 have always mapped non-ACGT to A here, and builds with
    // it to whatever bits 1-2 say. Keep both.
    chars = _mm256_and_si256(chars, csyncmer_simd_acgt_mask(chars));
#endif
    __m256i codes = _mm256_and_si256(_mm256_srli_epi16(chars, 1), _mm256_set1_epi8(3));
    __m256i nibbles = _mm256_maddubs_epi16(codes, _mm256_set1_epi16(0x0401));
    __m256i bytes = _mm256_madd_epi16(nibbles, _mm256_set1_epi32(0x00100001));
    __m128i packed = _mm_packs_epi32(_mm256_castsi256_si128(bytes),
                                     _mm256_extracti128_si256(bytes, 1));
    _mm_storel_epi64((__m128i*)out, _mm_packus_epi16(packed, packed));
}

// Pack sequence to 2-bit representation. `out` must be zeroed (the last bases are
// OR-ed in) and have 8 bytes to spare.
static inline void csyncmer_pack_seq_2bit(
    const char* seq,
    size_t len,
    uint8_t* out
) {
    size_t i = 0;
    for (; i + 32 <= len; i += 32)
        csyncmer_pack_32(_mm256_loadu_si256((const __m256i*)(seq + i)), out + i / 4);
    for (; i + 8 <= len; i += 8)
        csyncmer_pack_32(_mm256_setr_m128i(
            _mm_loadl_epi64((const __m128i*)(seq + i)), _mm_setzero_si128()), out + i / 4);
    for (; i < len; i++)
        out[i / 4] |= (uint8_t)(csyncmer_pack_base(seq[i]) << ((i % 4) * 2));
}

// ============================================================================
// Two-stack core: 16 lanes of 16-bit hashes
// ============================================================================
//
// The sequence is cut into tiles, and each tile into 16 chunks that advance in
// lockstep, one chunk per 16-bit lane. Only the upper 16 bits of each 32-bit
// ntHash are compared, and ties go to the leftmost s-mer. Results differ from a
// full 32-bit comparison where that ties: about 0.02% of canonical syncmers at
// K=31 S=15, 1.5% at K=1052 S=31.
// That makes a k-mer a closed syncmer iff, within its window,
//     first <= all the others    or    last < all the others
// which needs no positions, only the sliding minimum of the hashes.
//
// Falls back to scalar RESCAN, on the same 16 bits, when num_kmers < 64.
//
// Results are collected as bitmaps, one 16-bit word per lane for every 16
// iterations (a "row"), and turned into positions once the tile is done.

// Shift `bit_mask` (all-ones or zero per lane) into the top of a bitmap word.
// avg(a, b) = (a + b + 1) >> 1, which is (a >> 1) | (b & 0x8000) for such b as
// long as bit 0 of a is clear, i.e. for up to 16 pushes into a zeroed word.
static inline __m256i csyncmer_push_bit(__m256i word, __m256i bit_mask) {
    return _mm256_avg_epu16(word, bit_mask);
}

// Always called with constant CANONICAL and COLLECT, one instance per variant.
static inline __attribute__((always_inline)) size_t csyncmer_twostack_simd_32_(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S,
    uint32_t* out_positions,
    uint8_t* out_strands,
    size_t max_positions,
    const int CANONICAL,
    const int COLLECT
) {
    if (!sequence || length < K || S < 2 || S >= K) return 0;
    if (COLLECT && max_positions == 0) return 0;

    const size_t window_size = K - S + 1;
    const size_t num_kmers = length - K + 1;
    if (num_kmers < 64) {
        if (!COLLECT) { out_positions = NULL; out_strands = NULL; }
        return CANONICAL
            ? csyncmer_canonical_rescan_16_(sequence, length, K, S,
                                            out_positions, out_strands, max_positions)
            : csyncmer_rescan_16_(sequence, length, K, S,
                                  out_positions, NULL, max_positions);
    }

    // Tiles are small enough for the scratch area to stay in L2, and long enough
    // for the K-1 warm-up iterations of each to be cheap.
    size_t chunk_len = (num_kmers + 63) / 64 * 4;
    const size_t max_chunk_len = 4096 + 8 * (K / 4 * 4);
    if (chunk_len > max_chunk_len) chunk_len = max_chunk_len;
    const size_t tile_kmers = 16 * chunk_len;
    const size_t num_rows = (chunk_len + K - 1 + 15) / 16;

    // Scratch area, in vectors. `words` and `strands` are also read S and
    // window_size - 1 iterations back: rows before the tile are zero.
    const size_t word_lead = S / 16 + 1;
    const size_t strand_lead = (window_size - 1) / 16 + 1;
    const size_t packed_vecs = (tile_kmers + K + 32) / 128 + 3;
    const size_t total_vecs = packed_vecs + 2 * (word_lead + num_rows)
        + (strand_lead + num_rows) + 2 * num_rows + 2 * (window_size + 1);
    __m256i* scratch = (__m256i*)CSYNCMER_ALIGNED_ALLOC(32, total_vecs * sizeof(__m256i));
    if (!scratch) return 0;
    __m256i* packed = scratch;
    __m256i* words = packed + packed_vecs + 2 * word_lead;  // [row][2]: 16 bases per lane
    __m256i* strands = words + 2 * num_rows + strand_lead;  // [row]: strand of each s-mer
    __m256i* hits = strands + num_rows;                     // [row]: is a syncmer
    __m256i* hit_strands = hits + num_rows;                 // [row]: strand of its minimum
    __m256i* ring = hit_strands + num_rows;                 // hashes of the current window
    __m256i* suffix_min = ring + window_size + 1;           // [j]: min of ring[j..]
    memset(words - 2 * word_lead, 0, 2 * word_lead * sizeof(__m256i));
    memset(strands - strand_lead, 0, strand_lead * sizeof(__m256i));

    // Hash tables: contribution of the base entering and leaving an s-mer.
    // Each 128-bit half holds the 4 entries.
    alignas(32) uint32_t fw_in[8], fw_out[8], rc_in[8], rc_out[8];
    const uint32_t rot = (uint32_t)((S * 7) & 31);
    for (int i = 0; i < 8; i++) {
        uint32_t f = CSYNCMER_SIMD_F32[i], c = CSYNCMER_SIMD_RC32[i];
        fw_in[i] = f;
        fw_out[i] = rot ? (f << rot) | (f >> (32 - rot)) : f;
        rc_in[i] = csyncmer_rotr7_32(rot ? (c << rot) | (c >> (32 - rot)) : c);
        rc_out[i] = CSYNCMER_SIMD_RC32_ROTR7[i];
    }
    const __m256i fw_in_v = _mm256_load_si256((const __m256i*)fw_in);
    const __m256i fw_out_v = _mm256_load_si256((const __m256i*)fw_out);
    const __m256i rc_in_v = _mm256_load_si256((const __m256i*)rc_in);
    const __m256i rc_out_v = _mm256_load_si256((const __m256i*)rc_out);

    // Rolling starts from the hash of S 'A's (code 0, like the zeroed history),
    // so the first S iterations are not a special case.
    uint32_t fw_init = 0, rc_init = 0;
    for (size_t j = 0; j < S; j++) {
        fw_init = csyncmer_rotl7_32(fw_init) ^ CSYNCMER_SIMD_F32[0];
        rc_init = csyncmer_rotl7_32(rc_init) ^ CSYNCMER_SIMD_RC32[0];
    }

    // Chunk 2i is handled by 32-bit lane i of the "even" vectors, 2i+1 by "odd"
    const __m256i even_offsets = _mm256_mullo_epi32(
        _mm256_setr_epi32(0, 2, 4, 6, 8, 10, 12, 14),
        _mm256_set1_epi32((int)(chunk_len / 4)));
    const __m256i odd_offsets = _mm256_add_epi32(
        even_offsets, _mm256_set1_epi32((int)(chunk_len / 4)));

    const __m128i word_shl = _mm_cvtsi32_si128((int)(S % 16 * 2));
    const __m128i word_shr = _mm_cvtsi32_si128((int)(32 - S % 16 * 2));
    const __m128i strand_shl = _mm_cvtsi32_si128((int)((window_size - 1) % 16));
    const __m128i strand_shr = _mm_cvtsi32_si128((int)(16 - (window_size - 1) % 16));
    const __m256i all_ones = _mm256_set1_epi32(-1);

    size_t total = 0;
    for (size_t tile = 0; tile < num_kmers; tile += tile_kmers) {
        const size_t kmers_left = num_kmers - tile;

        size_t shortest_lane = 0;  // valid k-mers in the last lane
        if (kmers_left > 15 * chunk_len) shortest_lane = kmers_left - 15 * chunk_len;
        if (shortest_lane > chunk_len) shortest_lane = chunk_len;

        // Round up so that only the end of the sequence goes through the packer's
        // tail loop
        size_t tile_len = (tile_kmers + K - 1 + 31) / 32 * 32;
        if (tile_len > length - tile) tile_len = length - tile;
        memset((uint8_t*)packed + tile_len / 8 * 2, 0,
               packed_vecs * sizeof(__m256i) - tile_len / 8 * 2);
        csyncmer_pack_seq_2bit(sequence + tile, tile_len, (uint8_t*)packed);

        __m256i fw0 = _mm256_set1_epi32((int)fw_init), fw1 = fw0;
        __m256i rc0 = _mm256_set1_epi32((int)rc_init), rc1 = rc0;
        __m256i prefix_min = all_ones;
        size_t ring_idx = 0;
        for (size_t j = 0; j <= window_size; j++)
            ring[j] = suffix_min[j] = all_ones;

        for (size_t row = 0; row < num_rows; row++) {
            // Next 16 bases of each chunk, and the 16 that lag them by S
            __m256i* w = words + 2 * row;
            const __m256i row_offset = _mm256_set1_epi32((int)(4 * row));
            __m256i in0 = _mm256_i32gather_epi32((const int*)packed,
                _mm256_add_epi32(even_offsets, row_offset), 1);
            __m256i in1 = _mm256_i32gather_epi32((const int*)packed,
                _mm256_add_epi32(odd_offsets, row_offset), 1);
            w[0] = in0;
            w[1] = in1;
            const __m256i* wd = w - 2 * (S / 16);
            __m256i out0 = _mm256_or_si256(_mm256_sll_epi32(wd[0], word_shl),
                                           _mm256_srl_epi32(wd[-2], word_shr));
            __m256i out1 = _mm256_or_si256(_mm256_sll_epi32(wd[1], word_shl),
                                           _mm256_srl_epi32(wd[-1], word_shr));

            // Hashes of the 16 s-mers that these bases complete
            __m256i hashes[16];
            __m256i forward_bits = _mm256_setzero_si256();
            for (int it = 0; it < 16; it++) {
                // Roll the hashes
                fw0 = _mm256_xor_si256(csyncmer_simd_rotl7(fw0), _mm256_xor_si256(
                    csyncmer_simd_lookup(fw_in_v, in0), csyncmer_simd_lookup(fw_out_v, out0)));
                fw1 = _mm256_xor_si256(csyncmer_simd_rotl7(fw1), _mm256_xor_si256(
                    csyncmer_simd_lookup(fw_in_v, in1), csyncmer_simd_lookup(fw_out_v, out1)));
                __m256i h0 = fw0, h1 = fw1;
                if (CANONICAL) {
                    rc0 = _mm256_xor_si256(csyncmer_simd_rotr7(rc0), _mm256_xor_si256(
                        csyncmer_simd_lookup(rc_in_v, in0), csyncmer_simd_lookup(rc_out_v, out0)));
                    rc1 = _mm256_xor_si256(csyncmer_simd_rotr7(rc1), _mm256_xor_si256(
                        csyncmer_simd_lookup(rc_in_v, in1), csyncmer_simd_lookup(rc_out_v, out1)));
                    h0 = _mm256_min_epu32(fw0, rc0);
                    h1 = _mm256_min_epu32(fw1, rc1);
                    if (COLLECT)
                        forward_bits = csyncmer_push_bit(forward_bits, _mm256_blend_epi16(
                            _mm256_cmpeq_epi32(h0, fw0), _mm256_cmpeq_epi32(h1, fw1), 0xAA));
                }
                in0 = _mm256_srli_epi32(in0, 2);
                in1 = _mm256_srli_epi32(in1, 2);
                out0 = _mm256_srli_epi32(out0, 2);
                out1 = _mm256_srli_epi32(out1, 2);

                // Upper halves of the 16 hashes, in chunk order
                hashes[it] = _mm256_blend_epi16(_mm256_srli_epi32(h0, 16), h1, 0xAA);
            }

            // Slide the window over them
            __m256i not_hit_bits = _mm256_setzero_si256();
            __m256i first_bits = _mm256_setzero_si256();
            for (int it = 0; it < 16; it++) {
                const __m256i hash = hashes[it];

                // Ring full: recompute the suffix minima. ring[0] is mirrored to
                // ring[window_size], as ring[ring_idx + 1] is read below.
                if (ring_idx == window_size) {
                    __m256i m = all_ones;
                    for (size_t j = window_size - 1; j > 0; j--) {
                        m = _mm256_min_epu16(m, ring[j]);
                        suffix_min[j] = m;
                    }
                    prefix_min = all_ones;
                    ring[window_size] = hash;
                    ring_idx = 0;
                }

                // `hash` is the last s-mer of the window, ring[ring_idx + 1] the first
                const __m256i first = ring[ring_idx + 1];
                const __m256i others = _mm256_min_epu16(prefix_min, suffix_min[ring_idx + 1]);
                const __m256i window_min = _mm256_min_epu16(others, hash);
                ring[ring_idx] = hash;
                prefix_min = _mm256_min_epu16(prefix_min, hash);
                ring_idx++;

                const __m256i is_first = _mm256_cmpeq_epi16(window_min, first);
                const __m256i not_last = _mm256_cmpeq_epi16(window_min, others);
                not_hit_bits = csyncmer_push_bit(not_hit_bits,
                                                 _mm256_andnot_si256(is_first, not_last));
                if (CANONICAL && COLLECT)
                    first_bits = csyncmer_push_bit(first_bits, is_first);
            }

            // Bit b of this row is k-mer 16 * row + b - (K - 1) of the chunk. Drop
            // those before the first one, and past the end of each lane.
            const size_t row_start = 16 * row, row_end = row_start + 16;
            __m256i row_hits = _mm256_xor_si256(not_hit_bits, all_ones);
            if (row_start < K - 1)
                row_hits = _mm256_and_si256(row_hits, _mm256_set1_epi16((short)(
                    row_end <= K - 1 ? 0 : 0xFFFFu << (K - 1 - row_start))));
            if (row_end > K - 1 + shortest_lane) {
                alignas(32) uint16_t valid[16];
                for (size_t lane = 0; lane < 16; lane++) {
                    size_t start = lane * chunk_len;
                    size_t n = kmers_left > start ? kmers_left - start : 0;
                    size_t end = K - 1 + (n < chunk_len ? n : chunk_len);
                    valid[lane] = (uint16_t)(end >= row_end ? 0xFFFF :
                        end <= row_start ? 0 : (1u << (end - row_start)) - 1);
                }
                row_hits = _mm256_and_si256(row_hits, _mm256_load_si256((const __m256i*)valid));
            }
            hits[row] = row_hits;

            if (CANONICAL && COLLECT) {
                // Strand of the minimum: that of the first s-mer (window_size - 1
                // iterations ago) if it is the minimum, else that of the last
                __m256i last_strand = _mm256_xor_si256(forward_bits, all_ones);
                strands[row] = last_strand;
                const __m256i* sd = strands + row - (window_size - 1) / 16;
                __m256i first_strand = _mm256_or_si256(
                    _mm256_sll_epi16(sd[0], strand_shl),
                    _mm256_srl_epi16(sd[-1], strand_shr));
                hit_strands[row] = _mm256_or_si256(
                    _mm256_and_si256(first_bits, first_strand),
                    _mm256_andnot_si256(first_bits, last_strand));
            }
        }

        const size_t tile_start = total;
        for (size_t row = 0; row < num_rows; row++) {
            uint64_t h[4];
            memcpy(h, &hits[row], sizeof(h));
            for (int i = 0; i < 4; i++) total += (size_t)__builtin_popcountll(h[i]);
        }
        if (!COLLECT || total > max_positions) continue;  // too small: only count

        // Bitmaps to positions, 64 k-mers of a lane at a time
        const uint16_t* hit_words = (const uint16_t*)hits;
        const uint16_t* strand_words = (const uint16_t*)hit_strands;
        size_t n = tile_start;
        for (size_t lane = 0; lane < 16; lane++) {
            uint32_t base = (uint32_t)(tile + lane * chunk_len - (K - 1));
            for (size_t row = 0; row < num_rows; row += 4, base += 64) {
                uint64_t h = 0, s = 0;
                for (size_t i = 0; i < 4 && row + i < num_rows; i++) {
                    h |= (uint64_t)hit_words[16 * (row + i) + lane] << (16 * i);
                    if (CANONICAL)
                        s |= (uint64_t)strand_words[16 * (row + i) + lane] << (16 * i);
                }
                for (; h; h &= h - 1, n++) {
                    int bit = __builtin_ctzll(h);
                    out_positions[n] = base + (uint32_t)bit;
                    if (CANONICAL && out_strands) out_strands[n] = (uint8_t)((s >> bit) & 1);
                }
            }
        }
    }
    CSYNCMER_ALIGNED_FREE(scratch);

    if (COLLECT && total > max_positions) {
        fprintf(stderr, "csyncmer error: output buffer too small"
                " (need %zu, have %zu)\n", total, max_positions);
        return 0;
    }
    return total;
}

/* Public API */

static inline size_t csyncmer_simd_count_singlestrand_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S
) {
    return csyncmer_twostack_simd_32_(sequence, length, K, S,
                                             NULL, NULL, 0, 0, 0);
}

static inline size_t csyncmer_simd_positions_singlestrand_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S,
    uint32_t* out_positions,
    size_t max_positions
) {
    return csyncmer_twostack_simd_32_(sequence, length, K, S,
                                                 out_positions, NULL,
                                                 max_positions, 0, 1);
}

static inline size_t csyncmer_simd_count_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S
) {
    return csyncmer_twostack_simd_32_(sequence, length, K, S,
                                                       NULL, NULL, 0, 1, 0);
}

static inline size_t csyncmer_simd_positions_unsafe(
    const char* sequence,
    size_t length,
    size_t K,
    size_t S,
    uint32_t* out_positions,
    uint8_t* out_strands,
    size_t max_positions
) {
    return csyncmer_twostack_simd_32_(
        sequence, length, K, S, out_positions, out_strands, max_positions, 1, 1);
}

// Note on TG-count optimization (from simd-minimizers)
// ============================================================================
//
// simd-minimizers uses TG-count for strand SELECTION in minimizers:
// - "Canonical" in minimizers means: pick ONE strand consistently based on TG-count
// - TG-count > 0 means more TG bases, so pick RC strand (which has more AC)
//
// For canonical SYNCMERS, we use a different definition:
// - "Canonical" means: use min(forward_hash, rc_hash) for each s-mer
// - We need the ACTUAL minimum hash value to find the minimum s-mer position
// - TG-count can't skip hash computation because hash values are position-dependent
//
// The TG-count trick doesn't apply to canonical syncmer hash computation.

#endif  // __AVX2__

// ============================================================================
// Non-AVX2 stubs: compile but abort with a clear error message
// ============================================================================
#ifndef __AVX2__

static inline size_t csyncmer_simd_count_singlestrand_unsafe(
    const char* sequence, size_t length, size_t K, size_t S
) {
    (void)sequence; (void)length; (void)K; (void)S;
    fprintf(stderr, "csyncmer_simd_count_singlestrand_unsafe requires AVX2 (-march=native or -mavx2)\n");
    exit(1);
}

static inline size_t csyncmer_simd_positions_singlestrand_unsafe(
    const char* sequence, size_t length, size_t K, size_t S,
    uint32_t* out_positions, size_t max_positions
) {
    (void)sequence; (void)length; (void)K; (void)S;
    (void)out_positions; (void)max_positions;
    fprintf(stderr, "csyncmer_simd_positions_singlestrand_unsafe requires AVX2 (-march=native or -mavx2)\n");
    exit(1);
}

static inline size_t csyncmer_simd_count_unsafe(
    const char* sequence, size_t length, size_t K, size_t S
) {
    (void)sequence; (void)length; (void)K; (void)S;
    fprintf(stderr, "csyncmer_simd_count_unsafe requires AVX2 (-march=native or -mavx2)\n");
    exit(1);
}

static inline size_t csyncmer_simd_positions_unsafe(
    const char* sequence, size_t length, size_t K, size_t S,
    uint32_t* out_positions, uint8_t* out_strands, size_t max_positions
) {
    (void)sequence; (void)length; (void)K; (void)S;
    (void)out_positions; (void)out_strands; (void)max_positions;
    fprintf(stderr, "csyncmer_simd_positions_unsafe requires AVX2 (-march=native or -mavx2)\n");
    exit(1);
}

#endif  // !__AVX2__

// ============================================================================
// Default API: split at N's and other non-ACGT letters
// ============================================================================
// The *_unsafe routines above assume the input contains ONLY A/C/G/T (either
// case). Any other byte -- notably 'N' -- gives wrong syncmers: around it in the
// SIMD code, and in everything after it in the scalar code.
//
// The functions below run them on each ACGT-only segment, and translate the
// positions back into coordinates of the original sequence. Segments shorter than
// K produce no syncmers: a syncmer never spans an ambiguous base. The cost is one
// scan for the segment boundaries, 32 bytes at a time with AVX2.
//
// If the output buffer is too small they return 0 and print to stderr, like the
// *_unsafe routines -- never a truncated partial count.

static inline int csyncmer_is_acgt(char c) {
    switch (c) {
        case 'A': case 'a': case 'C': case 'c':
        case 'G': case 'g': case 'T': case 't': return 1;
        default: return 0;
    }
}

// End of the run starting at i of bytes for which csyncmer_is_acgt() == acgt.
static inline size_t csyncmer_acgt_run_end(
    const char* sequence, size_t length, size_t i, int acgt
) {
#ifdef __AVX2__
    for (; i + 32 <= length; i += 32) {
        uint32_t mask = (uint32_t)_mm256_movemask_epi8(csyncmer_simd_acgt_mask(
            _mm256_loadu_si256((const __m256i*)(sequence + i))));
        if (acgt) mask = ~mask;
        if (mask) return i + (size_t)__builtin_ctz(mask);
    }
#endif
    while (i < length && csyncmer_is_acgt(sequence[i]) == acgt) i++;
    return i;
}

// Returns 1 and sets [*beg,*end) to the next maximal ACGT-only run at or after
// *cursor, advancing *cursor past it; returns 0 when the sequence is exhausted.
static inline int csyncmer_next_acgt_segment(
    const char* sequence, size_t length, size_t* cursor,
    size_t* beg, size_t* end
) {
    size_t i = csyncmer_acgt_run_end(sequence, length, *cursor, 0);
    if (i >= length) { *cursor = length; return 0; }
    *beg = i;
    *end = *cursor = csyncmer_acgt_run_end(sequence, length, i, 1);
    return 1;
}

// True if the sequence is entirely A/C/G/T, i.e. safe for the core routines.
static inline int csyncmer_is_acgt_only(const char* sequence, size_t length) {
    return csyncmer_acgt_run_end(sequence, length, 0, 1) >= length;
}

#define CSYNCMER_DEFINE_SEGMENTED_COUNT(NAME)                                  \
static inline size_t NAME(                                                     \
    const char* sequence, size_t length, size_t K, size_t S                    \
) {                                                                            \
    if (!sequence) return 0;                                                   \
    size_t cursor = 0, beg = 0, end = 0, total = 0;                            \
    while (csyncmer_next_acgt_segment(sequence, length, &cursor, &beg, &end)) {\
        if (end - beg >= K)                                                    \
            total += NAME##_unsafe(sequence + beg, end - beg, K, S);           \
    }                                                                          \
    return total;                                                              \
}

/* STRANDS_PARAM and STRANDS_ARG are empty for single-strand functions */
#define CSYNCMER_DEFINE_SEGMENTED_POSITIONS(NAME, COUNT, STRANDS_PARAM, STRANDS_ARG)\
static inline size_t NAME(                                                     \
    const char* sequence, size_t length, size_t K, size_t S,                   \
    uint32_t* out_positions, STRANDS_PARAM size_t max_positions                \
) {                                                                            \
    if (!sequence || !out_positions) return 0;                                 \
    size_t cursor = 0, beg = 0, end = 0, total = 0;                            \
    while (csyncmer_next_acgt_segment(sequence, length, &cursor, &beg, &end)) {\
        size_t seg_len = end - beg;                                            \
        if (seg_len < K) continue;                                             \
        size_t room = max_positions - total;                                   \
        size_t n = NAME##_unsafe(sequence + beg, seg_len, K, S,                \
                                 out_positions + total, STRANDS_ARG room);     \
        /* 0 means either "no syncmers here" or "output buffer too small". Tell\
           them apart, so an overflow is never reported as a valid total. */   \
        if (n == 0 && room < seg_len - K + 1 &&                                \
            COUNT##_unsafe(sequence + beg, seg_len, K, S) > 0) return 0;       \
        for (size_t i = 0; i < n; i++)                                         \
            out_positions[total + i] += (uint32_t)beg;                         \
        total += n;                                                            \
    }                                                                          \
    return total;                                                              \
}

#define CSYNCMER_STRANDS_PARAM uint8_t* out_strands,
#define CSYNCMER_STRANDS_ARG out_strands ? out_strands + total : NULL,

#define CSYNCMER_DEFINE_SEGMENTED(API)                                         \
CSYNCMER_DEFINE_SEGMENTED_COUNT(API##_count)                                   \
CSYNCMER_DEFINE_SEGMENTED_COUNT(API##_count_singlestrand)                      \
CSYNCMER_DEFINE_SEGMENTED_POSITIONS(API##_positions, API##_count,              \
                                    CSYNCMER_STRANDS_PARAM, CSYNCMER_STRANDS_ARG) \
CSYNCMER_DEFINE_SEGMENTED_POSITIONS(API##_positions_singlestrand,              \
                                    API##_count_singlestrand, , )

CSYNCMER_DEFINE_SEGMENTED(csyncmer_simd)
CSYNCMER_DEFINE_SEGMENTED(csyncmer_exact)

// ============================================================================
// Deprecated names (v1.0.0)
// ============================================================================
// Mind the naming: here the plain names are the single-strand ones.

typedef CsyncmerIteratorSinglestrand CsyncmerIterator64;
typedef CsyncmerIterator CsyncmerIteratorCanonical64;

static inline size_t csyncmer_twostack_simd_32_canonical_positions(
    const char* sequence, size_t length, size_t K, size_t S, uint32_t* out_positions,
    uint8_t* out_strands, size_t max_positions
) {
    return csyncmer_simd_positions_unsafe(sequence, length, K, S, out_positions, out_strands, max_positions);
}
static inline size_t csyncmer_twostack_simd_32_canonical_count(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_simd_count_unsafe(sequence, length, K, S);
}
static inline size_t csyncmer_twostack_simd_32_positions(
    const char* sequence, size_t length, size_t K, size_t S,
    uint32_t* out_positions, size_t max_positions
) {
    return csyncmer_simd_positions_singlestrand_unsafe(sequence, length, K, S, out_positions, max_positions);
}
static inline size_t csyncmer_twostack_simd_32_count(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_simd_count_singlestrand_unsafe(sequence, length, K, S);
}
static inline size_t csyncmer_canonical_rescan_32_positions(
    const char* sequence, size_t length, size_t K, size_t S, uint32_t* out_positions,
    uint8_t* out_strands, size_t max_positions
) {
    return csyncmer_exact_positions_unsafe(sequence, length, K, S, out_positions, out_strands, max_positions);
}
static inline size_t csyncmer_canonical_rescan_32_count(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_exact_count_unsafe(sequence, length, K, S);
}
static inline size_t csyncmer_rescan_32_positions(
    const char* sequence, size_t length, size_t K, size_t S,
    uint32_t* out_positions, size_t max_positions
) {
    return csyncmer_exact_positions_singlestrand_unsafe(sequence, length, K, S, out_positions, max_positions);
}
static inline size_t csyncmer_rescan_32_count(
    const char* sequence, size_t length, size_t K, size_t S,
    size_t* num_syncmers
) {
    size_t n = csyncmer_exact_count_singlestrand_unsafe(sequence, length, K, S);
    if (num_syncmers) *num_syncmers = n;
    return n;
}
static inline size_t csyncmer_segmented_canonical_positions(
    const char* sequence, size_t length, size_t K, size_t S, uint32_t* out_positions,
    uint8_t* out_strands, size_t max_positions
) {
    return csyncmer_simd_positions(sequence, length, K, S, out_positions, out_strands, max_positions);
}
static inline size_t csyncmer_segmented_canonical_count(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_simd_count(sequence, length, K, S);
}
static inline size_t csyncmer_segmented_positions(
    const char* sequence, size_t length, size_t K, size_t S,
    uint32_t* out_positions, size_t max_positions
) {
    return csyncmer_simd_positions_singlestrand(sequence, length, K, S, out_positions, max_positions);
}
static inline size_t csyncmer_segmented_count(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_simd_count_singlestrand(sequence, length, K, S);
}
static inline CsyncmerIterator* csyncmer_iterator_create_canonical_64(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_iterator_create(sequence, length, K, S);
}
static inline int csyncmer_iterator_next_canonical_64(
    CsyncmerIterator* iter, size_t* out_position, int* out_strand
) {
    return csyncmer_iterator_next(iter, out_position, out_strand);
}
static inline void csyncmer_iterator_destroy_canonical_64(
    CsyncmerIterator* iter
) {
    csyncmer_iterator_destroy(iter);
}
static inline CsyncmerIteratorSinglestrand* csyncmer_iterator_create_64(
    const char* sequence, size_t length, size_t K, size_t S
) {
    return csyncmer_iterator_create_singlestrand(sequence, length, K, S);
}
static inline int csyncmer_iterator_next_64(
    CsyncmerIteratorSinglestrand* iter, size_t* out_position
) {
    return csyncmer_iterator_next_singlestrand(iter, out_position);
}
static inline void csyncmer_iterator_destroy_64(
    CsyncmerIteratorSinglestrand* iter
) {
    csyncmer_iterator_destroy_singlestrand(iter);
}

#ifdef __cplusplus
}
#endif

#endif // CSYNCMER_FAST_H
