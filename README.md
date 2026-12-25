# csyncmer_fast

[![Build Docker Image for build and test](https://github.com/frankandreace/csyncmer_fast/actions/workflows/build-docker.yml/badge.svg)](https://github.com/frankandreace/csyncmer_fast/actions/workflows/build-docker.yml)
[![C speed benchmark build](https://github.com/frankandreace/csyncmer_fast/actions/workflows/c_speed_bench_build.yml/badge.svg)](https://github.com/frankandreace/csyncmer_fast/actions/workflows/c_speed_bench_build.yml)
[![Compile check](https://github.com/frankandreace/csyncmer_fast/actions/workflows/compile-check.yml/badge.svg)](https://github.com/frankandreace/csyncmer_fast/actions/workflows/compile-check.yml)
[![python package compilation](https://github.com/frankandreace/csyncmer_fast/actions/workflows/python-build.yml/badge.svg)](https://github.com/frankandreace/csyncmer_fast/actions/workflows/python-build.yml)

![Linux](https://img.shields.io/badge/Linux-supported-brightgreen) ![macOS](https://img.shields.io/badge/macOS-supported-brightgreen) ![Windows](https://img.shields.io/badge/Windows-supported-brightgreen)

Header-only pure C library for fast closed syncmer extraction from DNA sequences. Uses ntHash rolling hashes with two algorithms: **twostack** (for AVX2 SIMD) and **rescan** (scalar).

### Quick Start

```c
#include "csyncmer_fast.h"

const char* seq = "ACGTACGTACGT...";
size_t len = strlen(seq);
size_t K = 31, S = 15;

// AVX2 SIMD batch API (~4000 MB/s, 16-bit hash approximation)
#ifdef __AVX2__
size_t count = csyncmer_twostack_simd_32_count(seq, len, K, S);

uint32_t positions[10000];
uint8_t strands[10000];  // 0=forward, 1=RC had minimal s-mer
size_t n = csyncmer_twostack_simd_32_canonical_positions(
    seq, len, K, S, positions, strands, 10000);
#else
// Scalar rescan (~400 MB/s, exact 32-bit hashes)
size_t count = csyncmer_rescan_32_count(seq, len, K, S, NULL);
#endif

// Streaming iterator: scalar, portable, exact 64-bit hashes (~400 MB/s)
CsyncmerIterator64* iter = csyncmer_iterator_create_64(seq, len, K, S);
size_t pos;
while (csyncmer_iterator_next_64(iter, &pos)) {
    // process syncmer at seq[pos..pos+K)
}
csyncmer_iterator_destroy_64(iter);

// Canonical iterator: strand-independent, scalar
CsyncmerIteratorCanonical64* citer = csyncmer_iterator_create_canonical_64(seq, len, K, S);
int strand;
while (csyncmer_iterator_next_canonical_64(citer, &pos, &strand)) {
    // strand: 0=forward, 1=RC had minimal s-mer
}
csyncmer_iterator_destroy_canonical_64(citer);
```

Compile and run the example:
```bash
gcc -std=c11 -o example -march=native example.c
./example
```

### API

**Forward-only (single strand):**

| Function | Output | Speed | Notes |
|----------|--------|-------|-------|
| `csyncmer_twostack_simd_32_count` | Count | ~4000 MB/s | AVX2, fastest |
| `csyncmer_twostack_simd_32_positions` | Positions | ~2400 MB/s | AVX2 |
| `csyncmer_iterator_*_64` | Positions | ~380 MB/s | Scalar, portable, exact |

**Canonical (strand-independent):**

| Function | Output | Speed | Notes |
|----------|--------|-------|-------|
| `csyncmer_twostack_simd_32_canonical_count` | Count | ~3100 MB/s | AVX2 |
| `csyncmer_twostack_simd_32_canonical_positions` | Positions + strands | ~1900 MB/s | AVX2 |
| `csyncmer_iterator_*_canonical_64` | Positions + strands | ~285 MB/s | Scalar, portable, exact |

Parameters must satisfy `2 <= s < k` and `length >= k`; `s == 1` is rejected because a 1-base s-mer
degenerates the rolling-hash delay ring.

**Alphabet caveat:** The functions above are optimized for efficiency and assume the sequence contains **only**
`A/C/G/T/a/c/g/t`. N's are mapped to `A`. For general sequences containing N's, use:

| Function | Output |
|----------|--------|
| `csyncmer_segmented_count` / `csyncmer_segmented_canonical_count` | Count |
| `csyncmer_segmented_positions` | Positions |
| `csyncmer_segmented_canonical_positions` | Positions + strands |

These split the input at N's and other non-ACGT letters, so no syncmer spans one. Positions refer to the original sequence.

**Accuracy caveat:** the AVX2 functions compare 16-bit hashes, so a few syncmers differ from the exact
`csyncmer_rescan_32_*` functions: about 0.02% at k=31/s=15, 1.5% at k=1052/s=31. Don't mix the two in
one index. Ties go to the leftmost s-mer, so 0.4% (k=31) to 3% (k=1023) of canonical syncmers differ
between a sequence and its reverse complement. Avoid s=32, where this reaches 27%.

Speeds measured on chr19 (59 MB), k=31/s=15, best-of-6, Intel Core Ultra 5 135H (4.6 GHz).

The `simd` functions need AVX2 (`-march=native` or `-mavx2`). Without it, use `csyncmer_rescan_32_*` or the iterators.

On chr19 at k=31/s=15, positions are about 3.5x faster than [simd-minimizers](https://github.com/rust-seq/simd-minimizers) v2.3 (Rust SIMD), forward and canonical.

### Benchmarking

```bash
cd misc/tests
make
./benchmark --quick /path/to/sequence.fasta 31 15        # quick benchmark (best-of-3)
./benchmark /path/to/sequence.fasta 31 15 output.tsv     # full benchmark suite
```

Performance results are automatically generated in the [CI job summary](../../actions/workflows/c_speed_bench_build.yml) on every push.

### FASTQ Multi-Read Mode

Special code path for FASTQ reads (e.g. HiFi). This multi-read mode processes 8 reads simultaneously in AVX2 lanes, eliminating the ~60% warmup overhead that single-read SIMD has on kilobase-sized reads with kilobase-sized `-w` values. For k=63 and below, `-single` is faster.

```bash
cd misc/fastq
make
./bench_syncmer_fastq reads.fastq                      # 8 reads at once, with strands
./bench_syncmer_fastq -twopass-nostrand reads.fastq    # without strands, fastest (~2.1 GB/s)
./bench_syncmer_fastq -single reads.fastq              # one read at a time
./bench_syncmer_fastq -k 31 -w 993 reads.fastq         # custom k/w (k-mer length = k + w - 1)
```

`bench_syncmer_fastq.rs` runs the same benchmark with simd-minimizers.

### Closed Syncmers

A k-mer is a closed syncmer iff the minimal LEFTMOST s-mer (`2 <= s < k`) it contains is either at the first or last position (scanning left to right).

### Architecture

- **Twostack** (`csyncmer_twostack_simd_32_*`): AVX2, whole sequence at once, based on the two-stack sliding minimum of [Groot Koerkamp & Martayan](https://curiouscoding.nl/posts/fast-minimizers/). Runs 16 chunks of the sequence in parallel and tracks only the minimum hash, not its position.
- **Rescan** (`csyncmer_rescan_32_*`): scalar, whole sequence at once, exact 32-bit hashes. Rescans the window only when its minimum falls out.
- **Iterator** (`csyncmer_iterator_*_64`): scalar, one syncmer at a time, exact 64-bit hashes. These differ from the 32-bit ones, so it selects different syncmers.

**Canonical vs Forward-only**: Canonical implementations use `min(forward_hash, rc_hash)` for strand-independent results. Use canonical when you need consistent syncmer positions regardless of which DNA strand is sequenced.

### Project Structure

```
csyncmer_fast.h     # the library
example.c           # usage example
misc/
  tests/            # tests and benchmarks
  fastq/            # FASTQ multi-read mode
  code/             # reference implementations
  python/           # Python bindings
  syng/             # seqhash, from syng
  paper/, hprc/     # paper figure
```

### Python Bindings

```bash
cd misc/python
python -m build
```

Or using Docker:
```bash
cd misc/python
docker-compose run python-build
```

### References

- [Edgar RC (2021) "Syncmers are more sensitive than minimizers for selecting conserved k-mers in biological sequences." PeerJ 9:e10805](https://peerj.com/articles/10805/) - Original syncmer definition
- [Groot Koerkamp & Martayan (SEA 2025) "SimdMinimizers: Computing random minimizers, fast."](https://github.com/rust-seq/simd-minimizers) - twostack sliding minimum algorithm
- [Curiouscoding: Fast Minimizers](https://curiouscoding.nl/posts/fast-minimizers/) - Blog post describing the twostack approach
- [Sliding Window Minimum Algorithm](https://github.com/keegancsmith/Sliding-Window-Minimum)
- [SYNG (Durbin)](https://github.com/richarddurbin/syng/)
- [Strobealign](https://github.com/ksahlin/strobealign)
- [Minimap2](https://github.com/lh3/minimap2)
- [csyncmer_fast_benchmark](https://github.com/frankandreace/csyncmer_fast_benchmark) - Comparisons against other syncmer libraries

### TODO

- [ ] ARM NEON. An 8-lane version was slower than scalar rescan in our tests (NEON registers are half the width of AVX2).
