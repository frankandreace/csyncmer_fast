#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "csyncmer_fast.h"

int main() {
    // Test sequence (random DNA)
    const char* seq =
        "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
        "TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA"
        "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAACCCCGGGGTTTT"
        "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTA";
    size_t len = strlen(seq);
    size_t K = 31, S = 15;

    printf("Sequence length: %zu\n", len);
    printf("K=%zu, S=%zu\n\n", K, S);

    size_t max_positions = len - K + 1;
    uint32_t* positions = (uint32_t*)malloc(max_positions * sizeof(uint32_t));

    uint8_t* strands = (uint8_t*)malloc(max_positions);

    // 1. AVX2 (requires -mavx2 or -march=native, compares 16-bit hashes)
#ifdef __AVX2__
    size_t n = csyncmer_simd_positions(seq, len, K, S, positions, strands, max_positions);
    printf("AVX2:            %zu syncmers\n", n);
#else
    // 2. Scalar (portable, exact 32-bit hashes)
    size_t n = csyncmer_exact_positions(seq, len, K, S, positions, strands, max_positions);
    printf("Scalar:          %zu syncmers\n", n);
#endif
    for (size_t i = 0; i < n && i < 3; i++)
        printf("  position %u, strand %c\n", positions[i], strands[i] ? '-' : '+');

    // 3. Streaming iterator (scalar, portable, exact 64-bit hashes)
    CsyncmerIterator* iter = csyncmer_iterator_create(seq, len, K, S);
    size_t count = 0, pos;
    int strand;
    while (csyncmer_iterator_next(iter, &pos, &strand)) {
        count++;
    }
    csyncmer_iterator_destroy(iter);
    printf("Iterator 64-bit: %zu syncmers\n", count);

    printf("\nNotes:\n");
    printf("- 32-bit and 64-bit counts may differ due to different hash tie-breaking\n");

    free(positions);
    free(strands);
    return 0;
}
