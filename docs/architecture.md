# SuffixSeed Architecture

SuffixSeed is a C++ prototype for compressed full-text search over genomic FASTA data. It builds an RLE-BWT/FM-index style structure for exact matching and uses that index as the seed lookup engine for approximate read search.

## High-Level Flow

```text
                 +--------------------+
                 |   Genome FASTA     |
                 +---------+----------+
                           |
                           v
                 +--------------------+
                 | FASTA Reader       |  src/io, include/io
                 +---------+----------+
                           | sequences
                           v
                 +--------------------+
                 | Preprocessor       |  concat sequences, add separators/sentinel
                 +---------+----------+
                           | text T
                           v
                 +--------------------+
                 | Suffix Array       |  SA-IS builder
                 +---------+----------+
                           | SA
                           v
                 +--------------------+
                 | BWT Builder        |
                 +---------+----------+
                           | BWT
                           v
        +------------------+------------------+
        |                                     |
        v                                     v
+--------------------+              +--------------------+
| RLE-BWT Rank Index |              | Sampled SA         |
| runs + occ queries |              | locate support     |
+---------+----------+              +---------+----------+
          |                                   |
          +--------------+--------------------+
                         v
               +--------------------+
               | .ssidx Index File  |
               +--------------------+
```

## Query Paths

### Exact Search

```text
pattern
  |
  v
Backward search over RLE-BWT
  |
  v
SA interval [sp, ep]
  |
  v
LF-mapping walks to sampled SA rows
  |
  v
reference positions
```

Exact search is implemented in `search::RleExactIndex`. It uses FM-index backward search with `C[c]` and `occ(c, i)` over the run-length encoded BWT. Locate avoids storing the full suffix array by walking LF-mapping until it reaches a sampled suffix-array row.

### Approximate Search

```text
reads FASTA
  |
  v
Extract non-overlapping k-mer seeds
  |
  v
Exact lookup of each seed in RLE index
  |
  v
Candidate reference positions
  |
  v
Extract local reference windows
  |
  v
Banded Smith-Waterman verification
  |
  v
verified approximate hits
```

Approximate search is seed-and-extend. Seeds are exact k-mer matches found through the same RLE-backed index. Candidate windows are then verified with banded Smith-Waterman alignment.

## Module Map

| Area | Files | Responsibility |
|---|---|---|
| CLI | `src/cli/main.cpp` | Parses commands for index build, exact query, and approximate query |
| FASTA input | `src/io/fasta_reader.cpp`, `include/io/fasta_reader.h` | Reads FASTA records into sequence objects |
| Preprocessing | `src/index/preprocessor.cpp`, `include/index/preprocessor.h` | Builds the indexed text with sequence separators and sentinel |
| Suffix array | `src/index/suffix_array.cpp`, `include/index/suffix_array.h` | SA-IS construction and test/reference naive builder |
| BWT | `src/index/bwt.cpp`, `include/index/bwt.h` | Derives BWT from text and suffix array |
| RLE-BWT | `src/index/rle_bwt.cpp`, `include/index/rle_bwt.h` | Stores BWT runs and answers occurrence/rank queries |
| Sampled SA | `src/index/sampled_sa.cpp`, `include/index/sampled_sa.h` | Stores every Nth suffix-array row for memory-reduced locate |
| Index I/O | `src/index/index_io.cpp`, `include/index/index_io.h` | Reads and writes `.ssidx` binary indexes |
| Exact search | `src/search/exact_search.cpp`, `include/search/exact_search.h` | FM-index backward search and locate |
| Approx seeds | `src/search/seed_generator.cpp`, `include/search/seed_generator.h` | Extracts non-overlapping k-mer seeds from reads |
| Candidates | `src/search/candidate_manager.cpp`, `include/search/candidate_manager.h` | Collects seed hits and extracts reference windows |
| Alignment | `src/align/smith_waterman.cpp`, `include/align/smith_waterman.h` | Banded Smith-Waterman verification |
| Benchmarks | `scripts/benchmark.py`, `scripts/plot_results.py` | Runs benchmark configs, writes CSVs, generates plots |
| Data helper | `scripts/download_genomes.py` | Python entry point for downloading/checking genome data |

## Current Implementation State

- Exact search and approximate search are both implemented and exposed through the CLI.
- The index uses RLE-BWT rank queries plus a sampled suffix array, rather than storing the full suffix array for locate.
- Benchmark outputs are kept under `results/`, including CSVs and plot images.
- The current shareable plots are generated from `results/local_samples_benchmark_no_synthetic.csv` so the synthetic repeat stress case does not dominate the real-genome charts.
- Local benchmark coverage includes phiX174, lambda phage, mycoplasma, E. coli K-12, MTB H37Rv, L. plantarum, P. falciparum chr13, sorghum, and synthetic repetitive data.
- Human chr1, grape, and zebrafish are intentionally skipped locally because of memory constraints.

## Regeneration Commands

```bash
# Download/check genome data
python3 scripts/download_genomes.py
python3 scripts/download_genomes.py --check

# Build and test
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure

# Recreate local benchmark CSV and plots
python3 scripts/benchmark.py --config configs/local_samples_benchmark.yaml --output results/local_samples_benchmark.csv
python3 scripts/plot_results.py --input results/local_samples_benchmark_no_synthetic.csv --outdir results/plots
```

## Repository

GitHub: <https://github.com/pshimanshu/SuffixSeed>
