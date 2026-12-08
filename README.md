# Sequence mapper (BSc project)

A C++ program for mapping DNA reads onto a reference genome, written as my BSc project at the Faculty of
Electrical Engineering and Computing, University of Zagreb (2021).

Mapping a read means finding where it came from in a reference that can be millions of letters long, even though
the read has errors in it. The program does it in two steps, the same way tools like minimap2 do:

1. **Find candidate positions with short seeds.** Both the reference and each read are reduced to minimizers, the
   smallest k-mer in every window of `w` consecutive k-mers. Matching minimizers between a read and the reference
   point to where the read might sit. The most frequent minimizers are dropped from the index because they match
   everywhere and only add noise.
2. **Align with errors allowed.** Seed hits are grouped by strand and diagonal, and the longest increasing
   subsequence keeps the hits that appear in the same order in both sequences. Dynamic programming then aligns
   the read to that region, allowing mismatches, insertions and deletions.

## What's in it

| File | What it does |
|---|---|
| `src/alignment.cpp` | Global (Needleman-Wunsch), local (Smith-Waterman) and semi-global alignment with configurable match, mismatch and gap scores, a CIGAR string from the traceback, and Hirschberg's algorithm for global alignment in linear memory |
| `src/minimizers.cpp` | Minimizer extraction with 2-bit k-mer encoding |
| `mapper.cpp` | Command line, FASTA parsing, read statistics (average, N50, min and max length), the reference minimizer index with frequent-minimizer filtering, seed matching, clustering by diagonal, longest increasing subsequence and PAF-style output |
| `tests/alignment_tests.cpp` | GoogleTest tests for local, semi-global, global and Hirschberg alignment |

## Status

The alignment module is complete and covered by tests. Minimizer indexing, seed matching and clustering are
implemented, but the last step, running the alignment on each read's best cluster and writing a full PAF line per
read, was not finished when the course ended. The current `mapper` binary prints the read statistics, aligns two
random reads to demonstrate the aligner and runs seed matching for the first reads.

## Build

Requires CMake 3.10+, a C++11 compiler and GoogleTest. FASTA parsing uses
[bioparser](https://github.com/rvaser/bioparser) as a git submodule.

```bash
git clone --recurse-submodules https://github.com/matejmaricIA/BSc-projekt-Program-za-Pozicioniranje-Sekvenci-na-Referentni-Genom.git
cd BSc-projekt-Program-za-Pozicioniranje-Sekvenci-na-Referentni-Genom/sekvence_mapper
mkdir build && cd build
cmake .. && make
ctest   # alignment tests
```

## Usage

```bash
./mapper [options] reference.fasta reads.fasta
```

| Option | Meaning | Default |
|---|---|---|
| `-a` | alignment type: 0 global, 1 local, 2 semi-global | 0 |
| `-m`, `-n`, `-g` | match, mismatch and gap score | 1, -1, -1 |
| `-c` | print the CIGAR string | off |
| `-o` | use Hirschberg's linear-memory algorithm (global only) | off |
| `-k`, `-w` | k-mer length and window length for minimizers | 10, 15 |
| `-f` | fraction of the most frequent minimizers to ignore | 0.001 |
| `-h`, `-v` | help, version | |

## Credits

The thread pool in `sekvence_mapper/thread_pool` is [rvaser/thread_pool](https://github.com/rvaser/thread_pool).

MIT License.
