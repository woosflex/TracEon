# Design Decisions and Engineering Trade-offs

This document summarizes the key architectural decisions implemented in TracEon, based on the source code and Architecture Decision Records ([ADR-001](architecture/ADR-001-lock-free-reads.md) through [ADR-008](architecture/ADR-008-snapshot-fastq-protocol.md)).

## 1. Whole-Dataset Memory Residency vs Out-of-Core Indexing
- **Decision**: Load or map the full dataset payload and build an in-memory hash index (`ankerl::unordered_dense::map`) in each reader process.
- **Trade-off**: Eliminates disk seeks and per-query parsing during repeated random lookups, yielding sub-microsecond local lookups when hot in cache. However, total dataset + index size must fit in virtual/physical memory, and index construction is paid on every `loadFile()` or `restore()`. For low-reuse workloads or tight memory budgets, out-of-core `.fai`/`.fqi` readers (`samtools`, `pyfastx`) use substantially less memory and open faster on long-read datasets.

## 2. Non-Owning `std::string_view` Keys & Values with Reader Quiescence
- **Decision**: `GenomeIndex` and `NGSIndex` store `std::string_view` keys and `SequenceView` values pointing into `text_arena_`, `mmap_handle_`, or `manual_store_` ([include/MapDefs.h](../include/MapDefs.h)), and `getView()` returns a borrowed `std::string_view` without reference counting or hazard pointers.
- **Trade-off**: Zero `std::string` heap allocations on both index insertion and `getView()` lookup, and no read-side atomic RMWs in default builds. The cost is a strict caller contract: applications must guarantee reader quiescence before calling `clearCache()`, reloading, or destroying `Cache` ([docs/concurrency.md](concurrency.md)). Callers needing independent lifetimes must use `get()` or `getFastqRecord()`.

## 3. Portable v5 Format: `CacheStorage::Lz4` vs `CacheStorage::Mapped`
- **Decision**: v5 (`TRO\x05`) encodes explicit little-endian headers/payloads with full identifier strings in both `GENOME` and `NGS` modes, and offers two codecs: streamed LZ4 Frame (codec `0x01`, default for one-argument `save()`) and raw uncompressed mapped payload (codec `0x00`, `CacheStorage::Mapped`).
- **Trade-off**:
  - `Lz4` shrinks disk artifacts (especially with `LZ4HC` on >10 MiB nucleotide data) at the cost of slow build times (~43–48 s for 100 MB in [mapped-storage-validation.md](mapped-storage-validation.md)) and private per-process decoded heap arenas on `restore()`.
  - `Mapped` avoids compression/decompression CPU cost and lets independent POSIX/Windows processes share clean file-backed payload pages via the OS page cache, at the cost of larger cache files and requiring strict file immutability (enforced via `AtomicFile` replacement).
  - Both modes still validate the full payload CRC-32C and rebuild a private hash index on `restore()`, so `restore()` is O(bytes + records), not O(1).

## 4. Private Per-Process Hash Index Over Shared-Memory Hash Table
- **Decision**: Even with `CacheStorage::Mapped`, only the raw record payload is memory-mapped; each process constructs its own private `ankerl::unordered_dense::map` on the heap.
- **Trade-off**: Avoids cross-process pointer-relocation complexity, custom shared-memory allocators, and ABI-fragile on-disk hash layouts (the reason v4's persisted `std::hash` was retired in [ADR-007](architecture/ADR-007-traceon-v5-portable-format.md)). The downside is duplicated index memory across processes, which reduces multi-process PSS savings on datasets with many short records (e.g., 150-bp reads) compared to long records (30-kb reads).

## 5. Custom Wyhash-Style `TransparentStringHash`
- **Decision**: Implement `TransparentStringHash` with `is_transparent` and `is_avalanching` in [include/MapDefs.h](../include/MapDefs.h) with overloads for `std::string_view`, `const char*`, and `std::string`.
- **Trade-off**: Enables heterogeneous lookup without temporary `std::string` construction and avoids double-hashing inside `ankerl::unordered_dense`. Requires maintaining a small, self-contained hash implementation tested for collision/avalanche behavior.

## 6. Discarding FASTA Descriptions and FASTQ `+` Metadata
- **Decision**: Retain only the first whitespace-delimited identifier token, sequence, and quality string.
- **Trade-off**: Reduces memory footprint and simplifies the binary payload and protocol, but makes TracEon unsuitable for workflows that require full FASTA header descriptions or FASTQ `+` comments.

## 7. Bounded Thread-Per-Connection TCP Service (Optional)
- **Decision**: Keep `TracEon::remote` (`TraceonServer` / `TraceonClient`) as an optional POSIX-only library separate from `TracEon::core`, using a bounded thread-per-connection model (`max_connections = 64`), length-prefixed framing, and OpenSSL SHA-256 snapshot identity.
- **Trade-off**: Keeps `TracEon::core` free of socket/OpenSSL dependencies and preserves Windows portability for the core library. The service is intentionally simple (no TLS, authentication, or epoll event loop) and is suited only for trusted-network or loopback deployments where a single resident snapshot is preferable to local mapped files.
