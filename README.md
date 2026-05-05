# SuffixSeed

A compressed full-text index for exact and approximate pattern matching over genomic sequences. Built around a run-length encoded Burrows-Wheeler Transform (RLE-BWT) and a seed-and-extend approximate aligner with banded Smith-Waterman verification.

---

## What it does

Given a genome (or collection of sequences) in FASTA format, SuffixSeed builds a binary index. You can then query that index two ways:

- **Exact search** — find every position where a pattern appears verbatim.
- **Approximate search** — find positions where a short read aligns with mismatches or small indels, using k-mer seeds to narrow candidates and local alignment to verify them.

The index stores the BWT in run-length compressed form, so it uses space proportional to the number of BWT runs (*r*) for the rank structure rather than text length (*n*). On repetitive inputs, r ≪ n.

---

## Quick start

### 1. Build

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
```

Debug build (assertions + sanitizers):
```bash
cmake -B build-dbg -DCMAKE_BUILD_TYPE=Debug
cmake --build build-dbg -j$(nproc)
```

### 2. Download genome data

```bash
python3 scripts/download_genomes.py
```

Downloads or verifies the full benchmark genome set:

- phiX174, lambda phage, *Mycoplasma genitalium*, and *E. coli* K-12
- Repeat-rich genomes: *M. tuberculosis* H37Rv, *L. plantarum* WCFS1, and *P. falciparum* chr13
- Large genomes: human chr1 GRCh38, grape PN40024 12X.v2, zebrafish GRCz11, and *Sorghum bicolor* BTx623
- The included synthetic tandem-repeat FASTA is also checked for benchmark completeness

To verify that every FASTA is present without downloading:

```bash
python3 scripts/download_genomes.py --check
```

Expected check output format:

```text
=== Genome inventory ===
  OK      data/samples/phiX174.fa                       8.0K
  OK      data/samples/lambda_phage.fa                   52K
  OK      data/samples/mycoplasma.fa                    576K
  OK      data/samples/ecoli_k12.fa                     4.5M
  OK      data/samples/mtb_h37rv.fa                     4.3M
  OK      data/samples/lplantarum.fa                    3.2M
  OK      data/samples/pfalciparum_chr13.fa             2.8M
  OK      data/samples/human_chr1.fa                    242M
  OK      data/samples/grape.fa                         470M
  OK      data/samples/zebrafish.fa                     1.6G
  OK      data/samples/sorghum.fa                       685M
  OK      data/samples/synthetic_repetitive.fa          496K
```

### 3. Build an index

```bash
./build/suffixseed index build --input data/samples/phiX174.fa --out data/index/phiX174
```

Example output:
```
text len      : 5388 (including separators + sentinel)
SA built in   : 0.32 ms
RLE-BWT runs  : 3801
SA size       : 1352 B  (rate=32, 169 samples, 3.1% of full SA)
RLE total     : 247129 B
build time    : 1.56 ms
```

Use `--sample-rate N` to trade locate speed for SA memory (default 32; lower = faster, higher = smaller).

### 4. Exact query

```bash
./build/suffixseed query exact --index data/index/phiX174 --pattern GAGTTTTATCGCTTCC
```

```
pattern  : "GAGTTTTATCGCTTCC"
count    : 1
query    : 0.004 ms
positions (first 1):
  0
```

### 5. Approximate query (seed-and-extend)

```bash
./build/suffixseed query approx \
  --index data/index/phiX174 \
  --reads data/samples/reads_ecoli_k12.fa \
  --k 15 --band 8
```

```
reads          : 50
candidates     : 312
verified_hits  : 50
cands_per_read : 6.24
verif_rate     : 16.03%
```

### 6. Run benchmarks

```bash
/opt/homebrew/bin/python3 scripts/benchmark.py --config configs/local_samples_benchmark.yaml --output results/local_samples_benchmark.csv
/opt/homebrew/bin/python3 scripts/plot_results.py --input results/local_samples_benchmark.csv --outdir results/plots
```

The local benchmark config runs datasets one after another to avoid memory spikes. It covers phiX174, lambda phage, *Mycoplasma genitalium*, *E. coli* K-12, *M. tuberculosis* H37Rv, *L. plantarum*, *P. falciparum* chr13, *Sorghum bicolor*, and the synthetic tandem-repeat FASTA. Each local dataset has a matching approximate-search read set in `data/samples/reads_*.fa`.

`human_chr1.fa`, `grape.fa`, and `zebrafish.fa` are present in `data/samples/` and are intended future test targets, but they are intentionally skipped locally because this machine does not have enough memory headroom for those builds. Use the full scaling config only on a larger-memory machine:

```bash
python scripts/benchmark.py --config configs/scaling_benchmark.yaml
python scripts/plot_results.py --input results/scaling_benchmark.csv
```

Generated outputs are kept under `results/`:

- `results/scaling_benchmark.csv`
- `results/local_samples_benchmark.csv`
- `results/local_samples_benchmark_no_synthetic.csv`
- `results/repetitive_small.csv`
- `results/genome_inventory.txt`
- `results/plots/build_time.png`
- `results/plots/exact_latency.png`
- `results/plots/exact_qps.png`
- `results/plots/index_size.png`
- `results/plots/approx_metrics.png`

### 7. Run tests

```bash
ctest --test-dir build --output-on-failure
```

---

## Data flow

```
 FASTA file(s)
      │
      ▼
 ┌────────────────────┐
 │    Preprocessor    │  concatenate sequences; insert '#' separators; append '\0' sentinel
 └────────────────────┘
      │ text  T[0..n-1]
      ▼
 ┌────────────────────┐
 │   Suffix Array     │  SA-IS algorithm O(n) — SA[i] = start of i-th lexicographic suffix
 └────────────────────┘
      │ SA[0..n-1]
      ▼
 ┌────────────────────┐
 │   BWT derivation   │  BWT[i] = T[ SA[i]-1 ]  (character preceding the i-th suffix)
 └────────────────────┘
      │ BWT[0..n-1]
      ▼
 ┌────────────────────────────────────────────┐
 │   RLE-BWT  +  rank/occurrence tables       │  compress into r (char, length, start) triples
 │                                            │  char_prefix[c][run] = cumulative count of c
 └────────────────────────────────────────────┘
      │ r runs  (r ≤ n)
      ▼
 ┌────────────────────┐
 │   Sampled SA       │  keep SA[0], SA[s], SA[2s], ...  (s = sample_rate, default 32)
 └────────────────────┘
      │
      ▼
 ┌──────────────────────────────────────────────┐
 │   .ssidx  binary index  (format v3)          │
 │   magic(8) + n(8) + text(n) +                │
 │   sample_rate(4) + n_samples(8) +            │
 │   samples(n_samples×8) +                     │
 │   BWT.data(n) + primary_index(8)             │
 └──────────────────────────────────────────────┘
```

**Exact query path:**
```
pattern ──► backward search (FM-index)
                  │
                  ▼  SA interval [sp, ep]
            for each row i in [sp, ep]:
                LF-walk until sampled row  →  text position = sample + steps
                  │
                  ▼
            positions[]
```

**Approximate query path:**
```
reads.fa ──► extract k-mer seeds (non-overlapping, stride k)
                  │
                  ▼  exact backward search per seed
             collect (ref_pos, query_pos) candidates
                  │
                  ▼
             extract text window  (read_len + 2×band)
                  │
                  ▼
             banded Smith-Waterman alignment
                  │
                  ▼
             report verified hits  (score > threshold)
```

---

## Architecture

For a concise shareable overview of the implementation, see [`docs/architecture.md`](docs/architecture.md).

```
suffixseed/
├── include/
│   ├── align/
│   │   └── smith_waterman.h       banded SW result type + banded_sw()
│   ├── index/
│   │   ├── bwt.h                  BWT struct + build_bwt()
│   │   ├── index_io.h             binary index read/write, IndexData
│   │   ├── preprocessor.h         FASTA concat, separator/sentinel insertion
│   │   ├── rle_bwt.h              RleBWT struct, rle_occ(), rle_bwt_char()
│   │   ├── sampled_sa.h           SampledSA struct, build_sampled_sa()
│   │   └── suffix_array.h         naive O(n²logn) + SA-IS O(n) builders
│   ├── io/
│   │   └── fasta_reader.h         FASTA parser → vector<Sequence>
│   ├── search/
│   │   ├── candidate_manager.h    collect_candidates(), extract_window()
│   │   ├── exact_search.h         ExactIndex (plain BWT), RleExactIndex (RLE-BWT)
│   │   └── seed_generator.h       Seed struct, extract_seeds()
│   └── util/
│       └── timer.h                wall-clock timer (ms)
├── src/
│   ├── align/smith_waterman.cpp
│   ├── cli/main.cpp               CLI dispatcher (index build, query exact/approx)
│   └── index/ search/             implementations
├── tests/                         Catch2 unit tests (6 suites)
├── configs/
│   ├── scaling_benchmark.yaml     11 reference genomes + synthetic repeat
│   └── repetitive_genomes.yaml    3 repeat-rich genomes, compression-focused
├── scripts/
│   ├── benchmark.py               YAML-driven runner → CSV
│   ├── plot_results.py            CSV → matplotlib plots
│   ├── download_genomes.py        Python entry point for genome data
│   └── download_genomes.sh        download/check benchmark FASTAs
└── data/
    ├── samples/                   FASTA genomes + synthetic reads
    └── index/                     built .ssidx files (gitignored)
```

---

## Algorithm details

### Suffix Array — SA-IS (O(n) time, O(n) space)

`SA[i]` = starting position of the *i*-th lexicographically smallest suffix of text T.

SA-IS (Nong, Zhang & Chan 2009) builds this in linear time:

1. **Classify** each position as S-type (`T[i] ≤ T[i+1]`) or L-type. Sentinel `\0` is always S.
2. **Identify LMS** (Left-Most S) positions: positions where type switches L → S.
3. **Bucket-sort** LMS suffixes into character buckets at the back.
4. **Induced sort** L-types left-to-right, then S-types right-to-left.
5. **Name** LMS substrings. If names are not all unique, recurse on the reduced string.
6. Place final LMS positions and induce the complete SA.

Returns `vector<uint64_t>` — uint64_t indices support texts larger than 4 GB.

---

### BWT (Burrows-Wheeler Transform)

```
BWT[i] = T[ SA[i] - 1 ]     (wrap: if SA[i] == 0, use T[n-1])
```

Equal characters cluster into **runs** on repetitive text. A tandem repeat `ACGT×125000` produces r = 4 runs; random DNA produces r ≈ n.

---

### RLE-BWT + Occurrence Queries (O(r) rank structure)

The BWT is compressed into *r* runs, stored as three parallel arrays:

| Field | Type | Meaning |
|---|---|---|
| `run_chars[i]` | `uint8_t` | character of run i |
| `run_lengths[i]` | `uint64_t` | length of run i |
| `run_starts[i]` | `uint64_t` | BWT start position of run i |
| `char_prefix[c][i]` | `uint64_t` | count of c in BWT[0..run_starts[i]) |

**`rle_occ(c, pos)`** — count of `c` in BWT[0..pos):
```
run_idx ← upper_bound(run_starts, pos-1) - 1   // binary search  O(log r)
result  ← char_prefix[c][run_idx]               // complete runs
if run_chars[run_idx] == c:
    result += pos - run_starts[run_idx]          // partial run
```

**`rle_bwt_char(pos)`** — decode BWT character at position pos:
```
run_idx ← upper_bound(run_starts, pos) - 1
return run_chars[run_idx]
```

---

### FM-Index Backward Search (Exact Matching)

Two auxiliary structures enable O(m × log r) exact search:

- **C-table**: `C[c]` = total characters in BWT strictly less than `c`
- **Occurrence**: `occ(c, i)` = count of `c` in BWT[0..i-1]  (answered via `rle_occ`)

**Algorithm** — process pattern P right-to-left, maintaining SA interval [sp, ep]:

```
sp ← 0,  ep ← n-1

for i = m-1 downto 0:
    c  ← P[i]
    sp ← C[c] + occ(c, sp)
    ep ← C[c] + occ(c, ep+1) - 1
    if sp > ep:  no match → stop

// SA[sp..ep] are the match positions
```

The loop invariant: after iteration i, [sp, ep] is the SA interval of all suffixes matching P[i..m-1].

---

### Sampled Suffix Array + LF-Mapping Walk

The full SA (n × 8 bytes) is replaced by every *s*-th entry:

```
samples[k] = SA[k × s]    for k = 0, 1, ..., ⌈n/s⌉ − 1
```

**Locating** a match at SA row `i` uses the **LF-mapping**:

```
LF(i) = C[ BWT[i] ] + occ( BWT[i], i )
```

Property: `SA[ LF(i) ] = SA[i] − 1`. Walking LF backward:

```
steps ← 0
while  i mod s ≠ 0:
    i ← LF(i)       // one step back in text
    steps++
return  (samples[i/s] + steps)  mod n
```

At most *s − 1* steps. The `mod n` handles the cyclic case when `SA[row] = 0`.

Space: O(n/s) — at s = 32, SA uses 3.1% of its original footprint.

---

### K-mer Seed Extraction

Non-overlapping k-mers at stride k from a read of length L:

```
seeds = [ (read[i : i+k], i)   for i in 0, k, 2k, ...  while  i+k ≤ L ]
```

Each seed is queried exactly. Any SA-interval hit is a candidate alignment. Default: k = 15.

---

### Candidate Collection and Window Extraction

For each seed match at reference position `ref_pos`:

1. The seed started at `query_pos` within the read, so the alignment anchor is `ref_pos − query_pos`.
2. Extract a window of length `read_len + 2 × band` centered on the anchor (clamped to text bounds).
3. Pass the window and read to banded Smith-Waterman.

---

### Banded Smith-Waterman (Local Alignment)

Standard local alignment restricted to a diagonal band of ±`band` cells:

```
Scoring:  match = +2,  mismatch = −1,  gap open/extend = −2

H[i][j] = max(
    0,
    H[i-1][j-1] + score(ref[j], query[i]),   // match or mismatch
    H[i-1][j]   − 2,                           // gap in reference
    H[i][j-1]   − 2                            // gap in query
)
computed only for  |i − j| ≤ band
```

Reports the best-scoring cell and its reference coordinate. A candidate is **verified** if its score exceeds the threshold (default 0 = any positive alignment).

Time per candidate: O(m × band).

---

## Benchmark results

Current checked result artifacts:

```text
results/local_samples_benchmark.csv
results/local_samples_benchmark_no_synthetic.csv
results/repetitive_small.csv
results/scaling_benchmark.csv
results/genome_inventory.txt
results/plots/approx_metrics.png
results/plots/build_time.png
results/plots/exact_latency.png
results/plots/exact_qps.png
results/plots/index_size.png
```

### Index construction

Latest local run: `configs/local_samples_benchmark.yaml`, 3 repeats per dataset, run sequentially on May 5, 2026. The shareable cleaned folder keeps the result CSVs and plot images under `results/`; genome FASTAs and built indexes are regenerated with `python3 scripts/download_genomes.py` and the benchmark commands above.

The main plot images in `results/plots/` are generated from `results/local_samples_benchmark_no_synthetic.csv`, which removes the synthetic tandem-repeat stress case so the real-genome bars are readable. The full unfiltered run remains in `results/local_samples_benchmark.csv`.

| Genome | Text size | BWT runs r | r / n | Sampled SA (s=32) | Build time | Peak RAM |
|---|---|---|---|---|---|---|
| phiX174 (viral) | 5.4 KB | 3,801 | 70.5% | 1.3 KB | 1.1 ms | 2.0 MB |
| Lambda phage | 48.5 KB | 35,330 | 72.8% | 11.8 KB | 6.4 ms | 5.6 MB |
| *Mycoplasma genitalium* | 580 KB | 386,850 | 66.7% | 141.6 KB | 71.3 ms | 48.0 MB |
| *E. coli* K-12 | 4.6 MB | 3,277,409 | 70.6% | 1.1 MB | 642.0 ms | 386.1 MB |
| *M. tuberculosis* H37Rv | 4.4 MB | 3,007,781 | 68.2% | 1.1 MB | 602.3 ms | 361.7 MB |
| *L. plantarum* WCFS1 | 3.3 MB | 2,375,056 | 71.8% | 807.7 KB | 448.2 ms | 283.8 MB |
| *P. falciparum* chr 13 | 2.9 MB | 1,695,004 | 58.5% | 706.9 KB | 355.6 ms | 224.7 MB |
| Synthetic tandem repeat | 500 KB | 10 | < 0.01% | 122.1 KB | 19.2 ms | 25.9 MB |

Deferred local targets due insufficient memory headroom: human chr1, grape, and zebrafish. Their FASTAs can be downloaded into `data/samples/`, but their index builds should be run on a larger-memory machine.

### Exact query latency (median of 3 runs)

| Genome | Query time | Hits (Alu / telomere / present) |
|---|---|---|
| phiX174 | 0.0017 ms | 1 |
| Lambda phage | 0.0041 ms | 1 |
| *Mycoplasma genitalium* | 0.021 ms | 1 |
| *E. coli* K-12 | 0.063 ms | 1 |
| *M. tuberculosis* H37Rv | 0.051 ms | 1 |
| *L. plantarum* WCFS1 | 0.056 ms | 1 |
| *P. falciparum* chr 13 | 0.039 ms | 28 telomeric-repeat hits |
| Synthetic tandem repeat | 46 ms for the repeated 20-mer | 10,000 |

Long exact-query coverage now includes 24 bp and 28 bp search patterns in both the benchmark config and the unit tests.

### Approximate query results

Approximate search uses 50 reads per dataset, k = 15, band = 8, and 3 repeats. The latest `results/local_samples_benchmark.csv` has 315 rows and includes approximate-search results for phiX174, lambda, mycoplasma, E. coli, MTB, L. plantarum, P. falciparum chr13, sorghum, and synthetic repetitive data. Human chr1, grape, and zebrafish are not included in the local approximate-search run.

| Genome | Reads | Verified hits | Candidates/read | Mean total time |
|---|---|---:|---:|---:|
| phiX174 | `reads_phiX174.fa` | 50 | 4.00 | 2.0 ms |
| Lambda phage | `reads_lambda.fa` | 50 | 2.00 | 4.7 ms |
| *Mycoplasma genitalium* | `reads_mycoplasma.fa` | 56 | 2.12 | 45.1 ms |
| *E. coli* K-12 | `reads_ecoli_k12.fa` | 52 | 2.04 | 369.5 ms |
| *M. tuberculosis* H37Rv | `reads_mtb_h37rv.fa` | 68 | 4.36 | 342.0 ms |
| *L. plantarum* WCFS1 | `reads_lplantarum.fa` | 54 | 4.26 | 277.4 ms |
| *P. falciparum* chr 13 | `reads_pfalciparum_chr13.fa` | 58,514 | 1,174.5 | 1.27 s |
| *Sorghum bicolor* BTx623 | `reads_sorghum.fa` | 273 | 8.96 | 53.2 s |
| Synthetic tandem repeat | `reads_synthetic_repetitive.fa` | 5,389,791 | 209,999.0 | 103.4 s |

The repetitive synthetic case is intentionally pathological for seed-and-extend: the same short seeds occur at many positions, producing a very large candidate set before verification.

### Compression ratio across scales

In the local run, *P. falciparum* chr13 has the best real-genome compression at **r/n = 58.5%**, followed by *M. tuberculosis* H37Rv at 68.2%. Synthetic tandem repeats show the theoretical floor for this implementation: r = 10 over a 500 KB text.

---

## Notes

- **Index format v3** (`SSIDX\x03`): stores sampled SA. Old v2 indexes must be rebuilt.
- **BWT stored on disk**: the raw BWT is kept in the index for LF-mapping walks during locate. The RLE rank structure is rebuilt in memory at query time.
- **Alphabet**: arbitrary bytes; `\0` (sentinel) and `#` (separator) are reserved.
- A future r-index variant would store SA samples only at BWT run boundaries (O(r) samples), eliminating the raw BWT from disk and achieving full O(r + n/s → r) space.
