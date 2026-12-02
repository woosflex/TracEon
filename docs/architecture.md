# TracEon Architecture

TracEon is a C++20 systems-engineering library for repeated whole-record retrieval by identifier from large FASTA/FASTQ datasets. Its core design separates an explicit preparation/validation phase from an immutable, lock-free local read phase, with optional memory-mapped payload sharing across independent OS processes and an optional POSIX TCP service.

## Component Overview

```mermaid
flowchart TD
    Input["FASTA / FASTQ / .gz Input"] -->|"loadFile() / loadGzipFile()"| Gzip["GZIP Loader (zlib-ng, parallel multi-stream)"]
    Input -->|"Plain text read"| Arena["text_arena_ (std::vector<char>)"]
    Gzip -->|"Decompressed bytes"| Arena

    Arena -->|"validateInputArena() + normalizeFastaArena()"| Parser["Multithreaded Parser (>10 MiB) + SimdUtils (AVX2 / NEON / scalar)"]
    Manual["addEntry() / set()"] -->|"Build phase only"| Deque["manual_store_ (std::deque<std::string>)"]

    Parser -->|"Non-owning std::string_view keys & values"| Index["Private Hash Index (ankerl::unordered_dense + TransparentStringHash)"]
    Deque -->|"Non-owning std::string_view"| Index

    Index -->|"save(path, CacheStorage::Lz4)"| Lz4File[".traceon v5 (Codec 1: LZ4 Frame + CRC32C)"]
    Index -->|"save(path, CacheStorage::Mapped)"| MappedFile[".traceon v5 (Codec 0: Raw Payload + CRC32C)"]
    Lz4File -.->|"AtomicFile (temp + fsync + rename)"| Disk["POSIX / Windows Filesystem"]
    MappedFile -.->|"AtomicFile (temp + fsync + rename)"| Disk

    Disk -->|"restore() [LZ4 v4/v5]"| Lz4Restore["Temp mmap -> LZ4F decode -> CRC32C -> Arena"]
    Lz4Restore -->|"Rebuild private index"| Index
    Disk -->|"restore() [v5 Mapped]"| MMap["Retained Read-Only MMapHandle (OS shared pages)"]
    MMap -->|"Full-payload CRC32C + rebuild private index"| Index

    Index -->|"getView() / getRecordView() (acquire data_ready_)"| LocalReader["Local C++ Reader (borrowed std::string_view)"]
    Index -->|"get() / getFastqRecord()"| OwnedReader["Local C++ Reader (owned std::string)"]
    Index -->|"Optional POSIX TCP (TraceonServer)"| NetClient["TraceonClient / traceon CLI (owned strings, CRC32C)"]
```

## Core Components

### 1. Public Facade (`Cache`) and Engine (`SmartStrategy`)
- [include/Cache.h](../include/Cache.h) and [src/Cache.cpp](../src/Cache.cpp) expose the high-level `TracEon::Cache` API and delegate via `std::unique_ptr<SmartStrategy>` to [src/SmartStrategy.cpp](../src/SmartStrategy.cpp).
- `Cache` supports two index modes (`IndexMode::GENOME` and `IndexMode::NGS`). Both currently retain full identifiers as `std::string_view` keys in `ankerl::unordered_dense::map` (`GenomeIndex` / `NGSIndex` in [include/SmartStrategy.h](../include/SmartStrategy.h)); the enum distinction is preserved for API and v4/v5 format compatibility.

### 2. Input Parsing & SIMD Scanning
- **GZIP ingestion**: `loadFile()` detects `.gz` extensions or GZIP magic bytes (`0x1f 0x8b`) and dispatches to `loadGzipFile()`. Files ≥ 1 MiB with multiple concatenated GZIP members are scanned for member boundaries (`scanGzipStreams()`) and decompressed in parallel (`loadGzipParallel()`), bounded by available memory checks (`getAvailableMemory()`). Single-stream files decompress sequentially (`loadGzipSingleStream()`). Truncated streams and trailing garbage after the last member throw `std::runtime_error`.
- **Structural validation**: `validateInputArena()` verifies FASTA (`>` headers, non-empty sequence) or strict 4-line FASTQ framing (`@` header, sequence, `+` separator, equal-length quality) before any index is published.
- **FASTA normalization**: `normalizeFastaArena()` collapses multi-line FASTA sequences in place inside `text_arena_` so every sequence view is contiguous.
- **SIMD newline/marker scanning**: [include/SimdUtils.h](../include/SimdUtils.h) implements `simd_find_char()` with runtime dispatch: AVX2 (`__builtin_cpu_supports("avx2")` when `TRACEON_HAS_AVX2` is defined), AArch64 NEON (`TRACEON_HAS_NEON`), or `std::memchr` scalar fallback.
- **Parallel parsing**: Inputs larger than `10 MiB` are split across `std::thread::hardware_concurrency()` workers (`parseFastaMultithreadedTemplate()`, `parseFastqMultithreadedTemplate()`). Each thread populates a pre-reserved thread-local map (sized via `estimateAvgRecordBytes()` on a 1 MiB sample) before merging into `file_cache_`.

### 3. In-Memory Representation & Ownership
Every record in `file_cache_` maps a `std::string_view` identifier (first whitespace-delimited token; header descriptions and FASTQ `+` metadata are discarded) to `SequenceView { id, sequence, quality }`.

The backing storage for those views depends on how the snapshot was created:

| Snapshot Source | Backing Storage | Lifetime Owner | Shared Across Processes? |
|---|---|---|---|
| `loadFile()` / `loadGzipFile()` | `text_arena_` (`std::vector<char>`) | `SmartStrategy` (private heap) | No |
| `restore()` on LZ4 v4/v5 | `text_arena_` (`std::vector<char>`) | `SmartStrategy` (private heap; temp mmap released after decode) | No |
| `restore()` on v5 `Mapped` | `mmap_handle_` (`MMapHandle`, `PROT_READ` `MAP_PRIVATE` / `MapViewOfFile`) | `SmartStrategy` + OS page cache | Payload pages shared via OS page cache; hash index is private |
| `set()` / `addEntry()` | `manual_store_` (`std::deque<std::string>`) | `SmartStrategy` (`deque` preserves element references on `push_back`) | No |

- **Hashing**: [include/MapDefs.h](../include/MapDefs.h) defines `TransparentStringHash`, a wyhash-style 128-bit multiply-xor hash (`is_transparent`, `is_avalanching`) enabling heterogeneous lookup (`std::string_view`, `const char*`, `std::string`) without temporary `std::string` allocations.
- **Borrowed-view lifetimes**: `getView()` and `getRecordView()` return non-owning `std::string_view`s pointing directly into `text_arena_`, `mmap_handle_`, or `manual_store_`. Callers must stop using all borrowed views before `clearCache()`, any reload (`loadFile()`, `loadGzipFile()`, `restore()`), or `Cache` destruction begins. `get()` and `getFastqRecord()` copy bytes into owned `std::string`s.

### 4. Persistence & Integrity
- `.traceon` v5 (`TRO\x05`) uses explicit little-endian headers (27 bytes) and length-prefixed payload fields, supporting codec `0x00` (raw mapped payload) and codec `0x01` (streamed LZ4 Frame). See [docs/persistence.md](persistence.md).
- Whole-payload + header CRC32C ([include/Crc32c.h](../include/Crc32c.h)) detects accidental corruption (not cryptographic authentication).
- [src/AtomicFile.h](../src/AtomicFile.h) provides atomic replacement via temporary file creation, `fflush` + `fsync`/`_commit`, `rename`, and POSIX parent-directory `fsync`.

### 5. Concurrency Model
- Steady-state reads (`findRecord()`, `getView()`, `getRecordView()`, `hasSequence()`) perform an `acquire` load of `alignas(64) std::atomic<bool> data_ready_` and probe the immutable hash map without acquiring `cache_mutex_`.
- Writers (`loadFile()`, `loadGzipFile()`, `restore()`, `clearCache()`, `addEntry()`) serialize on `std::shared_mutex cache_mutex_`.
- Teardown (`clearInternal()`) clears `data_ready_` and `data_loaded_`, clears `file_cache_` **before** releasing `text_arena_`, `manual_store_`, or `mmap_handle_`. See [docs/concurrency.md](concurrency.md).

### 6. Optional Components
- **Remote TCP service (`TracEon::remote`)**: POSIX-only `TraceonServer` and `TraceonClient` implementing `TRO-RPC` v2/v1 over TCP with OpenSSL SHA-256 snapshot identity and CRC32C response checking. See [docs/network-protocol.md](network-protocol.md).
- **Experimental k-mer C API (`TracEon::kmer`)**: Separate opt-in static library ([include/kmerindex_c_api.h](../include/kmerindex_c_api.h), [src/kmerindex_c_api.cpp](../src/kmerindex_c_api.cpp)) implementing minimap2-compatible bit-0 key semantics with freeze-on-first-`get` pointer stability. It is not part of `TracEon::core` or [include/TracEon.h](../include/TracEon.h).

## Architecture Decision Records
Detailed historical and current ADRs are preserved in [docs/architecture/](architecture):
- [ADR-001](architecture/ADR-001-lock-free-reads.md): Lock-free reads and lifecycle contract
- [ADR-002](architecture/ADR-002-gzip-integration.md): GZIP integration
- [ADR-003](architecture/ADR-003-simd-parsing-hash-map.md): SIMD parsing and hash map
- [ADR-004](architecture/ADR-004-parallel-gzip-lz4-cache.md): Parallel GZIP and LZ4 cache
- [ADR-005](architecture/ADR-005-traceon-v4-binary-format.md): `.traceon` v4 streaming cache
- [ADR-006](architecture/ADR-006-traceon-remote-access.md): Remote access protocol v1
- [ADR-007](architecture/ADR-007-traceon-v5-portable-format.md): Portable `.traceon` v5 format
- [ADR-008](architecture/ADR-008-snapshot-fastq-protocol.md): Snapshot identity and FASTQ protocol v2
