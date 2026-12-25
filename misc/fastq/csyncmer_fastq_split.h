#ifndef CSYNCMER_FASTQ_SPLIT_H
#define CSYNCMER_FASTQ_SPLIT_H

// Split two-pass syncmer detection:
//   Pass 1: csyncmer_hash_only_multi (with out_hash_buf to retain buffer)
//   Pass 2: twostack sliding-window minimum (no strand tracking)
//
// Usage:
//   __m256i *hb;
//   size_t plk[8];
//   size_t mns = csyncmer_hash_only_multi(seqs, lens, K, S, wb, ws, &hb, plk);
//   __m256i *ring = csyncmer_split_ring_buf(wb, mns, S);
//   csyncmer_twostack_only_multi(hb, mns, plk, K, S, ...);

#include "../../csyncmer_fast.h"
#include "csyncmer_fastq_hash.h"

#ifdef __AVX2__

// Compute ring_buf pointer from work buffer layout (interleaved | 2KB pad | hash_buf | 2KB pad | ring_buf).
static inline __m256i* csyncmer_split_ring_buf(
    uint8_t* work_buf, size_t max_num_smers, size_t S
) {
    size_t max_len = max_num_smers + S - 1;
    size_t n_groups = (max_len + 15) / 16;
    size_t interleaved_size = (n_groups * 32 + 31) & ~(size_t)31;
    size_t interleaved_hash_pad = 2048;  // break 4K aliasing between interleaved and hash_buf
    size_t hash_size = (max_num_smers * sizeof(__m256i) + 31) & ~(size_t)31;
    size_t hash_ring_pad = 2048;  // break 4K aliasing between hash_buf and ring_buf
    return (__m256i*)(work_buf + interleaved_size + interleaved_hash_pad + hash_size + hash_ring_pad);
}

// Turn hit masks into positions: masks[i] has bit l set if k-mer first_kmer + i of
// lane l is a syncmer. Hits at or past limits[l] are dropped.
static inline void csyncmer_split_flush(
    const uint8_t* masks,   // 32-byte aligned
    size_t n_masks,
    size_t first_kmer,
    const size_t limits[8],
    uint32_t* out_positions[8],
    size_t max_per_read,
    size_t lane_counts[8]
) {
    for (size_t i = 0; i < n_masks; i += 32) {
        __m256i m = _mm256_load_si256((const __m256i*)(masks + i));
        if (_mm256_testz_si256(m, m)) continue;
        const size_t base = first_kmer + i;
        for (int lane = 7; lane >= 0; lane--) {
            uint32_t hits = (uint32_t)_mm256_movemask_epi8(m);
            m = _mm256_add_epi8(m, m);  // next lane's bit to the top
            if (base + 32 > limits[lane])
                hits &= base < limits[lane] ? (1u << (limits[lane] - base)) - 1 : 0;
            for (; hits; hits &= hits - 1) {
                size_t lc = lane_counts[lane]++;
                if (lc < max_per_read)
                    out_positions[lane][lc] = (uint32_t)(base + (size_t)__builtin_ctz(hits));
            }
        }
    }
}

// Twostack-only pass: sliding-window minimum on pre-computed hash_buf.
// No strand tracking — positions only.
//
// Only the upper 16 bits of each hash count, with ties going to the leftmost
// s-mer. So a k-mer is a closed syncmer iff, within its window,
//     first <= all the others    or    last < all the others
// and no positions need to be carried along. The hashes are compared with 16-bit
// operations: the result for the upper half of each 32-bit lane is the one used,
// the lower half is ignored.
static inline void csyncmer_twostack_only_multi(
    const __m256i* hash_buf,
    size_t max_num_smers,
    const size_t per_lane_kmers[8],
    size_t K,
    size_t S,
    uint32_t* out_positions[8],
    size_t max_per_read,
    size_t out_counts[8],
    __m256i* ring_buf       // pre-allocated, window_size + 1 elements
) {
    for (int i = 0; i < 8; i++) out_counts[i] = 0;

    // 0 when the hash pass rejected the batch: hash_buf is then not set
    if (max_num_smers == 0) return;

    // Number of s-mers in a window apart from the last one
    const size_t span = K - S;
    size_t max_num_kmers = 0, shortest = (size_t)-1;
    for (int i = 0; i < 8; i++) {
        size_t n = per_lane_kmers[i];
        if (n > max_num_kmers) max_num_kmers = n;
        if (n > 0 && n < shortest) shortest = n;
    }
    if (max_num_kmers == 0) return;

    // A lane without k-mers is only ignored from the end of the shortest other one
    size_t limits[8], lane_counts[8] = {0};
    for (int i = 0; i < 8; i++)
        limits[i] = per_lane_kmers[i] > 0 ? per_lane_kmers[i] : shortest;

    alignas(32) uint8_t masks[1024];
    size_t n_masks = 0;

    // The first s-mers of the windows of each block of `span` k-mers are the block
    // itself, their last s-mers the next one. The minimum over all but the last
    // s-mer is that of a suffix of the former and a prefix of the latter.
    __m256i* suffix_min = ring_buf;
    for (size_t block = 0; block < max_num_kmers; block += span) {
        const __m256i* firsts = hash_buf + block;
        const __m256i* lasts = firsts + span;

        __m256i min = _mm256_set1_epi32(-1);
        for (size_t j = span; j-- > 0; ) {
            min = _mm256_min_epu16(min, firsts[j]);
            suffix_min[j] = min;
        }

        __m256i prefix_min = _mm256_set1_epi32(-1);
        const size_t n = max_num_kmers - block < span ? max_num_kmers - block : span;
        for (size_t j = 0; j < n; ) {
            size_t end = j + (sizeof(masks) - n_masks);
            if (end > n) end = n;
            for (; j < end; j++) {
                const __m256i others = _mm256_min_epu16(prefix_min, suffix_min[j]);
                const __m256i window_min = _mm256_min_epu16(others, lasts[j]);
                prefix_min = _mm256_min_epu16(prefix_min, lasts[j]);
                const __m256i is_first = _mm256_cmpeq_epi16(window_min, firsts[j]);
                const __m256i not_last = _mm256_cmpeq_epi16(window_min, others);
                masks[n_masks++] = (uint8_t)~_mm256_movemask_ps(_mm256_castsi256_ps(
                    _mm256_andnot_si256(is_first, not_last)));
            }
            if (n_masks == sizeof(masks) || block + j == max_num_kmers) {
                memset(masks + n_masks, 0, sizeof(masks) - n_masks);
                csyncmer_split_flush(masks, n_masks, block + j - n_masks, limits,
                                     out_positions, max_per_read, lane_counts);
                n_masks = 0;
            }
        }
    }

    for (int i = 0; i < 8; i++)
        out_counts[i] = lane_counts[i] < max_per_read ? lane_counts[i] : max_per_read;
}

// Compute work buffer size for split two-pass.
// Layout: interleaved | 2KB pad | hash_buf | 2KB pad | ring_buf
static inline size_t csyncmer_split_work_buf_size(
    size_t max_read_len, size_t K, size_t S
) {
    if (S < 2 || S >= K) return 0;
    size_t window_size = K - S + 1;
    size_t max_num_smers = max_read_len - S + 1;
    size_t n_groups = (max_read_len + 15) / 16;
    size_t interleaved_size = (n_groups * 32 + 31) & ~(size_t)31;
    size_t interleaved_hash_pad = 2048;  // break 4K aliasing between interleaved and hash_buf
    size_t hash_size = (max_num_smers * sizeof(__m256i) + 31) & ~(size_t)31;
    size_t hash_ring_pad = 2048;  // break 4K aliasing between hash_buf and ring_buf
    size_t ring_size = ((window_size + 1) * sizeof(__m256i) + 31) & ~(size_t)31;  // +1 pre-load padding
    return interleaved_size + interleaved_hash_pad + hash_size + hash_ring_pad + ring_size;
}

#endif  // __AVX2__
#endif  // CSYNCMER_FASTQ_SPLIT_H
