# TracEon Benchmarking Record and Methodology

This document consolidates TracEon's verified benchmark studies, explicitly distinguishes metrics and workloads, and reports both positive and negative results.

> **Historical note:** Earlier headline claims (`60,000×`/`64,000×` faster, `54×` faster vs `pyfastx`, `80% less RAM`) have been retired. See [PERFORMANCE.md](../PERFORMANCE.md), [docs/earliest-claims-rerun.md](earliest-claims-rerun.md), and [docs/mapped-cache-study.md](mapped-cache-study.md) for why they are not reproducible or not valid comparative evidence.

## Measurement Principles

1. **Throughput vs. latency vs. total workflow time**: Unconsumed `getView()` microbenchmarks measure hash-table probe rate, not payload delivery. Complete-workflow comparisons must account for cache build, `restore()` / index open, query consumption (e.g., SHA-256 hashing or downstream mapping), and process startup.
2. **RSS vs. PSS vs. total machine memory**: Process PSS (Proportional Set Size) divides shared file-backed pages across resident processes, whereas RSS counts them in full per process. PSS excludes unmapped OS page-cache pages and external controller processes.
3. **Single-host scope**: All studies below were run on a single non-exclusive Linux host (**Intel Core Ultra 5 125H**, 14 cores / 18 hardware threads, 18 MiB L3, Linux x86-64, warm OS page cache). Cross-host replication has not been performed.

---

## 1. Local Mapped vs. LZ4 Storage (`v3.0.0-dev`)

Source: [docs/mapped-storage-validation.md](mapped-storage-validation.md) and [docs/local-speed-study.md](local-speed-study.md) (2026-09-22).

- **Workload & Datasets**: Two synthetic single-line ACGT FASTA inputs (~100 decimal MB payload each): `666,666 × 150 bp` and `3,333 × 30,000 bp`.
- **Methodology**: Both arms use the identical `v3.0.0-dev` library and worker binary; 6 repetitions with shuffled arm order; CPU affinity pinned (CPU 8 for 1 worker, CPUs 8–11 for 4 workers); 10,000 warmup queries followed by 10,000 timed queries consuming every byte via length-framed SHA-256. Memory cohorts exec 1 or 4 independent processes, verify all records, and sample PSS. (Build times are single descriptive runs.)

| Metric | 150-bp (Mapped / LZ4) | 30-kb (Mapped / LZ4) | Notes |
|---|---:|---:|---|
| **Build time** (1 run, parse + save) | 0.706 s / 43.511 s | 0.408 s / 47.752 s | LZ4 uses `LZ4HC` for >10 MiB nucleotide data |
| **Cache file size** | 114.56 MB / 43.39 MB | 100.06 MB / 39.26 MB | Mapped trades disk size for speed & page sharing |
| **Restore median** (6 reps) | 198.92 ms / 318.82 ms | 27.27 ms / 138.82 ms | Mapped faster in 6/6 pairs for both inputs |
| **10,000 consuming queries** (median) | 11.54 ms / 12.87 ms | 170.83 ms / 163.02 ms | No resolved query-speed difference |
| **1-reader PSS** (median) | 160.35 MiB / 160.54 MiB | 98.05 MiB / 98.30 MiB | Single reader sees no sharing benefit |
| **4-reader aggregate PSS** (median) | 311.71 MiB / 639.78 MiB | 104.07 MiB / 390.67 MiB | ~51% lower (150-bp), ~73% lower (30-kb) |

In the companion local speed study ([docs/local-speed-study.md](local-speed-study.md)), both TracEon modes were faster than persistent HTSlib 1.24 on 10,000 consuming queries (e.g., 4 workers, 150-bp: `7.96 ms` mapped vs `156.50 ms` HTSlib; 30-kb: `164.75 ms` mapped vs `272.39 ms` HTSlib), while HTSlib opened the 30-kb `.fai` index much faster (`1.33 ms` vs `19.51 ms` mapped restore).

---

## 2. In-Memory Lock-Free Read Scaling (`v2.3.0`)

Source: [benchmarks/v2.3.0_benchmark_report.md](../benchmarks/v2.3.0_benchmark_report.md) and [benchmarks/read_scaling.cpp](../benchmarks/read_scaling.cpp) (2026-09-06, revision `e0275c9`).

- **Workload**: 100,000 in-memory records (`addEntry()`), 20 passes over 100,000 shuffled keys per thread after 2 warmup passes, 3 repetitions, unpinned OS scheduling.
- **What it measures**: Pure `getView()` lookup rate (L3-resident: ~8 MB index + ~3 MB keys in 18 MiB L3) **without consuming sequence bytes**.

| Threads | Median ops/s | Minimum ops/s | Scaling vs 1T | Median latency |
|---:|---:|---:|---:|---:|
| 1 | 10,325,628 | 7,794,964 | 1.00× | 0.097 µs/op |
| 2 | 19,433,220 | 16,567,291 | 1.88× | 0.103 µs/op |
| 4 | 52,464,280 | 44,857,518 | 5.08× | 0.074 µs/op |
| 8 | 75,143,269 | 64,244,940 | 7.28× | 0.099 µs/op |
| 14 | 99,215,411 | 81,244,482 | 9.61× | 0.128 µs/op |

This demonstrates scaling of the lock-free `data_ready_` + `ankerl::unordered_dense` read path on this 14-core hybrid CPU; it does not represent disk-backed, payload-consuming, or DRAM-bound throughput.

---

## 3. Remote TCP Service vs. Indexed Readers (HTSlib & `pyfastx`)

Sources: [docs/broader-record-study.md](broader-record-study.md) and [docs/resident-record-study.md](resident-record-study.md) (2026-09-22).

- **Setup**: Persistent `TraceonServer` (LZ4-restored) vs. persistent native HTSlib 1.24 and embedded CPython `pyfastx` 2.3.1 (plain and gzip). 6 paired sessions per condition, 4 workers (CPUs 8–11), SHA-256 payload consumption.
- **Primary condition** (4 workers, batch size 64, random IDs; 1,024 records/worker, 512 for long):

| Input | HTSlib (ms) | `pyfastx` plain (ms) | `pyfastx` gzip (ms) | TracEon service (ms) | TracEon vs `pyfastx` plain PSS (MiB) |
|---|---:|---:|---:|---:|---:|
| `drosophila` (100k FASTQ) | 19.03 | 15.55 | 1,054.47 | **2.55** | 36.07 vs 40.23 |
| `synthetic1m` (1M 150-bp FASTQ) | 27.18 | 18.64 | 3,407.78 | **4.31** | **439.52 vs 40.51** (~10.8×) |
| `long` (13,124 30-kb FASTA) | 15.47 | **15.41** | 584.78 | 21.66 | **141.73 vs 39.79** |

- **Key negative findings**:
  - **Long records & scalar access**: Across the 12 conditions in `broader-record-study.md`, TracEon won 6/12 vs plain `pyfastx` and 7/12 vs HTSlib, losing all primary long-record (30-kb) comparisons. In `resident-record-study.md`, scalar (batch 1) remote access lost **all 15** conditions against persistent HTSlib.
  - **Memory overhead & cgroup limits**: On `synthetic1m`, TracEon's server used **~10.8×** `pyfastx` plain PSS (`439.52` vs `40.51` MiB). Under a `256 MiB` systemd cgroup memory limit (zero swap), both TracEon and HTSlib suffered OOM kills (`0/6`), whereas `pyfastx` plain (`6/6`, 373.07 ms) and `pyfastx` gzip (`6/6`, 4,915.28 ms) completed.
  - **End-to-end mapping workflow**: In [docs/indexed-mapping-study.md](indexed-mapping-study.md) (CLI + `minimap2`), shared retrieval was faster than `samtools faidx`/`fqidx`, but total workflow time (including `minimap2`) showed no dependable speedup (e.g., `3,796.05 ms` vs `3,750.80 ms` on E. coli long reads).

---

## Reproduction

- **Local read scaling**:
  ```bash
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
  cmake --build build --target read_scaling -j4
  ./build/read_scaling
  ```
- **Mapped vs. LZ4 storage study**:
  ```bash
  python3 benchmarks/mapped_storage_study.py /tmp/traceon-mapped-check build/mapped-repro
  ```
- **Sustained service resource checks**: See [docs/service-resource-study.md](service-resource-study.md) and [benchmarks/service_resources.py](../benchmarks/service_resources.py).
- **Evidence archives**: Raw manifests, SHA-256 digests, and logs are preserved in [docs/results/](results).
