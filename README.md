# TracEon

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://isocpp.org/)
[![Stable Release](https://img.shields.io/badge/release-v2.3.0-blueviolet.svg)](RELEASE_v2.3.0.md)
[![Development Candidate](https://img.shields.io/badge/pre--release-v3.0.0--dev-orange.svg)](RELEASE_v3.0.0-dev.md)

TracEon is an independent **C++20 systems-engineering project** applied to scientific data retrieval—specifically, repeated whole-record lookup by identifier from large FASTA and FASTQ datasets.

Instead of re-scanning or re-parsing text files on every query, or performing disk seeks through out-of-core `.fai` indexes for every lookup, TracEon separates an explicit **prepare-and-validate phase** from an **immutable, lock-free local read phase**. Once loaded or restored from a portable `.traceon` binary cache, steady-state lookups probe an in-memory `ankerl::unordered_dense` hash index with non-owning `std::string_view` keys and return borrowed sequence views directly from the backing arena or memory-mapped file.

## Why TracEon's Engineering Is Interesting

- **Explicit ownership & lifetime model**: Keys and sequence views are non-owning `std::string_view`s backed by a contiguous arena (`std::vector<char>`), a read-only `mmap` region, or a reference-stable `std::deque<std::string>`. Steady-state reads perform a single `acquire` load of an `alignas(64)` atomic flag (`data_ready_`) with no read-side mutex, paired with an explicit caller **reader-quiescence** contract across teardown.
- **OS-shared mapped persistence (`v3.0.0-dev`)**: `CacheStorage::Mapped` stores raw little-endian payloads in `.traceon` v5 files so independent processes share clean payload pages through the OS page cache while maintaining private per-process hash indexes.
- **Failure atomicity & crash-safe replacement**: `AtomicFile` writes to a sibling temporary file, calls `fsync` / `_commit`, atomically renames, and `fsync`s the POSIX parent directory. Truncated GZIP/FASTA/FASTQ inputs and corrupt binary caches roll back cleanly without publishing partial state.
- **Portable hardware dispatch**: Runtime-dispatched AVX2 / AArch64 NEON newline scanning (`SimdUtils.h`) and SSE4.2 / AArch64 CRC-32C checksums (`Crc32c.h`) without requiring host-native compiler flags.

## Key Features (Verified)

- **FASTA, FASTQ, and GZIP ingestion**: Structural validation before publication, in-place multi-line FASTA normalization, and parallel multi-stream GZIP decompression via `zlib-ng` (`ZLIB_COMPAT`).
- **Transparent wyhash-style indexing**: Custom `TransparentStringHash` (`is_transparent`, `is_avalanching`) over `ankerl::unordered_dense::map` for allocation-free lookups with `std::string_view`, `const char*`, or `std::string`.
- **Portable `.traceon` v5 binary cache**: Explicit little-endian layout with whole-payload + header Castagnoli CRC-32C, supporting `CacheStorage::Lz4` (default, streamed LZ4 Frame) and `CacheStorage::Mapped` (raw mapped payload). Reads v4 caches for migration; rejects v1–v3.
- **Local borrowed & owned APIs**: `getView()` / `getRecordView()` for borrowed `std::string_view` access; `get()` / `getFastqRecord()` for owned `std::string` payloads.
- **Optional POSIX TCP service (`TracEon::remote`)**: Length-prefixed `TRO-RPC` v2/v1 protocol (`TraceonServer` / `TraceonClient` and `traceon` CLI) with canonical SHA-256 snapshot identity, bounded batching (`1–256` keys), and CRC-32C response checks. *Unauthenticated and unencrypted; trusted/loopback networks only.*
- **Experimental k-mer C API (`TracEon::kmer`)**: Opt-in C99-compatible static library (`kmerindex_c_api.h`) with minimap2-compatible bit-0 semantics and freeze-on-first-lookup pointer stability.

## Quick Start

### Dependencies
- CMake `3.20+` and a C++20 compiler (GCC, Clang, or MSVC; Apple Clang requires macOS `14.0+` deployment target)
- POSIX threads
- OpenSSL `Crypto` (`libssl-dev` on Debian/Ubuntu, `openssl@3` via Homebrew) for the optional remote service (`TRACEON_BUILD_SERVER=ON`, default on POSIX)
- Git/network access on first configure to fetch commit-pinned `zlib-ng`, `unordered_dense`, and `Catch2` (unless `BUILD_TESTING=OFF`)

### Build & Test

```bash
git clone https://github.com/woosflex/TracEon.git
cd TracEon

# Full Release build (portable: WITH_NATIVE_INSTRUCTIONS=OFF by default)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure
```

For a **core-only** build without OpenSSL or the remote CLI:

```bash
cmake -S . -B build-core -DCMAKE_BUILD_TYPE=Release -DTRACEON_BUILD_SERVER=OFF
cmake --build build-core -j4
```

### Install & Consume via CMake

```bash
cmake --install build --prefix "$PWD/build/install" --component TracEon
```

External CMake projects can link `TracEon::core` (and optionally `TracEon::remote` or `TracEon::kmer`) with `-DCMAKE_PREFIX_PATH=/path/to/install`:

```cmake
find_package(TracEon 3 REQUIRED COMPONENTS core)
target_link_libraries(my_app PRIVATE TracEon::core)
```

### Run the Minimal Example

```bash
./build/basic_retrieval test_data/simple.fasta example.traceon
```

Expected output:

```text
Loaded 2 records
First record: seq1 (7 bases)
```

*(Record iteration order in the underlying hash map is unspecified, so which key appears first may vary.)*

## Usage Example

See [examples/basic_retrieval.cpp](examples/basic_retrieval.cpp) and [examples/simple_usage.cpp](examples/simple_usage.cpp):

```cpp
#include <TracEon.h>
#include <iostream>

int main() {
    TracEon::Cache cache;
    cache.loadFile("reads.fastq");
    cache.save("reads.traceon", TracEon::CacheStorage::Mapped);

    TracEon::Cache reader;
    reader.restore("reads.traceon"); // validates CRC32C and rebuilds private index

    if (reader.hasSequence("read-1")) {
        // Borrowed view: valid only while `reader` keeps this snapshot installed.
        std::string_view seq = reader.getView("read-1");
        std::cout << "Length: " << seq.size() << '\n';

        // Owned copy: safe to retain across cache clear/reload/destruction.
        if (auto rec = reader.getFastqRecord("read-1")) {
            std::cout << rec->sequence << '\n' << rec->quality << '\n';
        }
    }
}
```

## Architecture Overview

```mermaid
flowchart LR
    In["FASTA / FASTQ / .gz"] -->|"loadFile()"| Parse["GZIP + Multithreaded SIMD Parser"]
    Parse --> Arena["text_arena_ / MMapHandle"]
    Arena --> Index["Private Hash Index (ankerl::unordered_dense)"]
    Index -->|"save()"| Disk[".traceon v5 (Lz4 or Mapped + CRC32C)"]
    Disk -->|"restore()"| Arena
    Index -->|"getView() (lock-free read)"| Local["Local C++ Reader"]
    Index -->|"optional TCP"| Remote["TraceonServer -> TraceonClient"]
```

For full details on component interactions, memory ownership, persistence layout, and concurrency contracts, see [docs/architecture.md](docs/architecture.md), [docs/persistence.md](docs/persistence.md), and [docs/concurrency.md](docs/concurrency.md).

## Performance Summary

All current comparative and scaling measurements were conducted on a single Linux host (Intel Core Ultra 5 125H, 14 cores / 18 threads, 18 MiB L3, warm OS page cache). Earlier historical claims (`60,000×`, `54×`, `80% less RAM`) have been retired.

| Study | Workload & Conditions | Verified Finding |
|---|---|---|
| **Local Mapped vs. LZ4** ([mapped-storage-validation.md](docs/mapped-storage-validation.md)) | 100 MB synthetic FASTA (`666k × 150 bp` & `3,333 × 30 kb`), 6 reps, SHA-256 consumed | Mapped restore is faster (`198.92` vs `318.82 ms` for 150-bp; `27.27` vs `138.82 ms` for 30-kb) and lowers 4-reader aggregate PSS (`311.71` vs `639.78 MiB` for 150-bp; `104.07` vs `390.67 MiB` for 30-kb). Query speed is comparable to LZ4. |
| **In-Memory Read Scaling** ([v2.3.0_benchmark_report.md](benchmarks/v2.3.0_benchmark_report.md)) | `100,000` records (`v2.3.0`), L3-resident, unconsumed `getView()`, 3 reps | Median `99.22M` ops/s at 14 threads (`9.61×` scaling over 1 thread's `10.33M` ops/s). Measures hash-probe scaling, not payload consumption. |
| **TCP Service vs. HTSlib / `pyfastx`** ([broader-record-study.md](docs/broader-record-study.md), [resident-record-study.md](docs/resident-record-study.md)) | 4 workers, batch 64, random IDs, SHA-256 consumed | **Wins** on batched random short-read queries (`2.55 ms` vs `15.55 ms` plain `pyfastx` on Drosophila 100k; `4.31 ms` vs `18.64 ms` on synthetic 1M). **Loses** on 30-kb long reads (`21.66 ms` vs `15.41 ms` plain `pyfastx`), all scalar (batch 1) comparisons vs HTSlib, and memory footprint (`439.52 MiB` vs `40.51 MiB` plain `pyfastx` PSS on synthetic 1M; OOM at `256 MiB` cgroup limit). |

See [docs/benchmarking.md](docs/benchmarking.md) for full methodology, negative results, and reproduction instructions.

## Limitations & Workload Fit

- **Where TracEon fits well**: Repeated, random-access whole-record lookups by ID against a memory-resident dataset (especially short-read batches or multi-process mapped workloads where setup/restore cost is amortized).
- **Where alternatives perform better**: Low-reuse lookups, long-record (e.g., 30-kb) retrieval, sequential streaming, or memory-constrained environments where out-of-core indexed readers (`samtools faidx`/`fqidx`, `pyfastx`) use a fraction of the RAM and open faster.
- **Memory & data model**: The decoded payload (or mapped file) plus each process's private hash index must fit in memory. FASTA header descriptions and FASTQ `+`-line metadata are discarded.
- **Reader quiescence**: `getView()` / `getRecordView()` return non-owning views; callers must stop using all views before `clearCache()`, reload, or `Cache` destruction.
- **Platform & security**: `TracEon::remote` is POSIX-only (excluded on Windows), **unauthenticated, and unencrypted (no TLS)**—use only on loopback or isolated trusted networks. `TracEon::kmer` and `TracEon::remote` remain experimental/optional components. Cross-host benchmark replication has not been performed.

## Project Status

- **Latest stable release**: [`v2.3.0`](RELEASE_v2.3.0.md)
- **Current development candidate**: [`v3.0.0-dev`](RELEASE_v3.0.0-dev.md) (tagged `v3.0.0-dev`, `CMakeLists.txt` `VERSION 3.0.0`, `TracEon::VERSION = "3.0.0-dev"`)
- **Platforms & CI**: Tested in CI across Linux (`x86_64`, `arm64`), macOS (`x86_64`, `arm64`, core + POSIX remote), and Windows (`x86_64`, `arm64`, core only), plus ThreadSanitizer on Linux/macOS and 6 libFuzzer targets.
- **Test suite**: 23 registered CTest targets on full Linux builds (`ctest --test-dir build --output-on-failure`).

## Documentation & Contributing

- [docs/architecture.md](docs/architecture.md) — System architecture, data flow, and component boundaries
- [docs/persistence.md](docs/persistence.md) — `.traceon` v5/v4 binary format, CRC-32C, and `AtomicFile` durability
- [docs/concurrency.md](docs/concurrency.md) — Lock-free read path, reader quiescence, and multi-process mapping
- [docs/network-protocol.md](docs/network-protocol.md) — `TRO-RPC` v2/v1 framing, snapshot SHA-256, and security boundaries
- [docs/design-decisions.md](docs/design-decisions.md) — Key engineering trade-offs and ADRs
- [docs/benchmarking.md](docs/benchmarking.md) — Consolidated benchmark methodology, tables, and reproduction
- [CONTRIBUTING.md](CONTRIBUTING.md) — Build/test expectations, DCO sign-off, and PR checklist

Distributed under the [MIT License](LICENSE).
