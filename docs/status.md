# SuffixSeed - Final Project Status

**Date:** 2026-05-05  
**Author:** Himanshu PS  
**State:** Shareable final artifact

---

## Final State

SuffixSeed is implemented as a compressed full-text genomic search prototype with exact search and seed-and-extend approximate search. The shareable `suffixseed/` folder has been cleaned so it keeps source code, configs, documentation, and final result artifacts, while large FASTA files and generated indexes are excluded.

Kept result artifacts:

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

Genome FASTAs and `.ssidx` indexes are regenerated locally when needed:

```bash
python3 scripts/download_genomes.py
python3 scripts/download_genomes.py --check
```

---

## Implemented

| Component | Status | Notes |
|---|---|---|
| FASTA reader | Complete | Single and multi-sequence parsing |
| Preprocessor | Complete | Concatenates sequences with `#` separators and `\0` sentinel |
| Suffix array | Complete | SA-IS builder plus naive builder for tests |
| BWT derivation | Complete | Built from suffix array |
| RLE-BWT rank structure | Complete | Run-length storage with `rle_occ` |
| Sampled suffix array | Complete | Default sample rate 32 for locate memory reduction |
| Exact search | Complete | RLE-backed FM-index count and locate |
| Approximate search | Complete | K-mer seeds, candidate collection, window extraction, banded SW verification |
| CLI | Complete | `index build`, `query exact`, `query approx` |
| Benchmark runner | Complete | YAML-driven CSV output; supports dataset filters and merge mode |
| Plot generator | Complete | Build time, index size, exact latency/QPS, approximate metrics |
| Genome download entry point | Complete | `scripts/download_genomes.py` wraps the downloader/checker |
| Tests | Complete | 6 Catch2 suites passing, including longer exact-query coverage |

---

## Latest Benchmark Coverage

Latest local benchmark file: `results/local_samples_benchmark.csv`

Run details:

- 315 CSV rows
- `results/local_samples_benchmark_no_synthetic.csv` has 276 rows and is used for the current plot images
- 3 repeats per measured operation
- Sequential execution to avoid memory spikes
- Exact search includes longer 24 bp and 28 bp queries
- Approximate search uses 50 reads per covered dataset, `k=15`, `band=8`

Datasets with local exact/approx coverage:

```text
phiX174
lambda_phage
mycoplasma
ecoli_k12
mtb_h37rv
lplantarum
pfalciparum_chr13
synthetic_rep_500kb
sorghum
```

Skipped locally due memory constraints:

```text
human_chr1
grape
zebrafish
```

---

## Headline Results

### Index construction

| Genome | Text size | BWT runs r | r / n | Build time | Peak RAM |
|---|---:|---:|---:|---:|---:|
| phiX174 | 5.4 KB | 3,801 | 70.5% | 1.1 ms | 2.0 MB |
| Lambda phage | 48.5 KB | 35,330 | 72.8% | 6.4 ms | 5.6 MB |
| Mycoplasma | 580 KB | 386,850 | 66.7% | 71.3 ms | 48.0 MB |
| E. coli K-12 | 4.6 MB | 3,277,409 | 70.6% | 642.0 ms | 386.1 MB |
| MTB H37Rv | 4.4 MB | 3,007,781 | 68.2% | 602.3 ms | 361.7 MB |
| L. plantarum | 3.3 MB | 2,375,056 | 71.8% | 448.2 ms | 283.8 MB |
| P. falciparum chr13 | 2.9 MB | 1,695,004 | 58.5% | 355.6 ms | 224.7 MB |
| Synthetic repeat | 500 KB | 10 | <0.01% | 19.2 ms | 25.9 MB |

Sorghum approximate-search rows were collected using the completed local `sorghum.ssidx`, but the build rows are not merged into `local_samples_benchmark.csv`.

### Exact search

Median exact-query latency remains sub-millisecond on all local real-genome datasets. The repeated synthetic query is intentionally slower because the repeated 20-mer returns 10,000 hits.

### Approximate search

| Genome | Reads | Verified hits | Candidates/read | Mean total time |
|---|---|---:|---:|---:|
| phiX174 | `reads_phiX174.fa` | 50 | 4.00 | 2.0 ms |
| Lambda phage | `reads_lambda.fa` | 50 | 2.00 | 4.7 ms |
| Mycoplasma | `reads_mycoplasma.fa` | 56 | 2.12 | 45.1 ms |
| E. coli K-12 | `reads_ecoli_k12.fa` | 52 | 2.04 | 369.5 ms |
| MTB H37Rv | `reads_mtb_h37rv.fa` | 68 | 4.36 | 342.0 ms |
| L. plantarum | `reads_lplantarum.fa` | 54 | 4.26 | 277.4 ms |
| P. falciparum chr13 | `reads_pfalciparum_chr13.fa` | 58,514 | 1,174.5 | 1.27 s |
| Sorghum | `reads_sorghum.fa` | 273 | 8.96 | 53.2 s |
| Synthetic repeat | `reads_synthetic_repetitive.fa` | 5,389,791 | 209,999.0 | 103.4 s |

The synthetic repeat case is a stress case for seed-and-extend: each seed occurs at many positions, creating a very large candidate set before verification.

The current plot images exclude the synthetic repeat dataset so real-genome build, size, exact-query, and approximate-query metrics are not visually dominated by the stress case.

---

## Verification

Last verification performed:

```bash
ctest --test-dir build --output-on-failure
/opt/homebrew/bin/python3 -m py_compile scripts/download_genomes.py scripts/benchmark.py scripts/plot_results.py
```

Result:

- 6/6 test suites passed
- Python helper scripts compile
- Plot images regenerated from `results/local_samples_benchmark.csv`
- Current plot images regenerated from `results/local_samples_benchmark_no_synthetic.csv`

---

## Reproduce

```bash
# Build
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4

# Download or verify data
python3 scripts/download_genomes.py
python3 scripts/download_genomes.py --check

# Test
ctest --test-dir build --output-on-failure

# Local benchmark
python3 scripts/benchmark.py --config configs/local_samples_benchmark.yaml --output results/local_samples_benchmark.csv
python3 scripts/plot_results.py --input results/local_samples_benchmark.csv --outdir results/plots
```

Use a larger-memory machine before running human chr1, grape, or zebrafish.

---

## Remaining Limitations

- This is a research prototype, not a production aligner.
- RLE-BWT helps most on repetitive inputs; non-repetitive genomes can have RLE overhead.
- Approximate search can produce very large candidate sets on highly repetitive inputs.
- Human chr1, grape, and zebrafish were intentionally skipped locally because of memory constraints.
- Future work: stronger r-index sampling, paired-end/batch query support, and large-machine/pangenome benchmarks.
