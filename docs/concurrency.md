# Concurrency, Ownership, and Memory Safety

TracEon uses an **immutable-after-load, single-writer / multi-reader** concurrency model. Understanding what is synchronized—and what remains the caller's responsibility—is essential for using `getView()` safely.

See [ADR-001](architecture/ADR-001-lock-free-reads.md) for the original design record.

## State Machine & Synchronization Primitives

`SmartStrategy` ([include/SmartStrategy.h](../include/SmartStrategy.h)) separates write serialization from the read fast path:

- **`cache_mutex_` (`std::shared_mutex`)**: Serializes mutating lifecycle operations (`loadFile()`, `loadGzipFile()`, `loadBinary()`, `clearCache()`, `addEntry()`) and metadata queries (`getFileCacheSize()`, `getAllKeys()`, `saveBinary()`). It is **never** acquired on `findRecord()`, `getView()`, `getRecordView()`, `getSequence()`, `getQuality()`, or `hasSequence()`.
- **`data_ready_` (`alignas(64) std::atomic<bool>`)**: Published with `memory_order_release` only after the arena/mapping and hash map are completely constructed. Readers perform a single `memory_order_acquire` load of `data_ready_`. If `false`, they return empty/`std::nullopt`.
- **`data_loaded_` (`alignas(64) std::atomic<bool>`)**: Set to `true` only by `loadFile()`, `loadGzipFile()`, and `loadBinary()`. Once `true`, `addEntry()` / `set()` throws `std::logic_error`, enforcing immutability until `clearCache()` resets the state.

### Cache-Line Separation
`data_ready_`, `data_loaded_`, and the optional `active_readers_` counter are each `alignas(64)`-aligned and declared after `cache_mutex_`. In default (non-debug) builds, steady-state concurrent readers only perform shared `acquire` loads on `data_ready_` and read-only probes on `file_cache_`—generating no read-side atomic RMWs or cache-line bouncing.

## What "Lock-Free Reads" Means (and Does Not Mean)

- **What IS lock-free**: Once a snapshot is published (`data_ready_ == true`), concurrent calls to `getView()`, `getRecordView()`, `get()`, `getFastqRecord()`, and `hasSequence()` across any number of threads execute without locks, mutexes, or reference-count RMWs (unless `TRACEON_DEBUG_LIFECYCLE` is enabled).
- **What is NOT lock-free**:
  - `loadFile()`, `loadGzipFile()`, `restore()`, `save()`, `clearCache()`, `size()`, and `getAllKeys()` acquire `cache_mutex_`.
  - **Lifecycle transitions are NOT safe against concurrent readers without external coordination.**

## Reader Quiescence Contract & `std::string_view` Lifetimes

`getView()` and `getRecordView()` return non-owning `std::string_view`s pointing directly into `text_arena_`, `mmap_handle_`, or `manual_store_`.

```
  [Load / Restore] ──▶ [Snapshot Published (data_ready_ = true)]
                              │
                              ▼
                    Concurrent Lock-Free Reads
                    (getView / getRecordView)
                              │
       Caller MUST stop using ALL returned string_views
       BEFORE calling clearCache(), reload, or ~Cache()
                              │
                              ▼
                    [Teardown (clearInternal)]
                    1. data_ready_ = false (release)
                    2. file_cache_.clear()  (views in map cleared first)
                    3. release text_arena_ / manual_store_ / mmap_handle_
```

- **Why `cache_mutex_` does not protect views**: Even if `clearCache()` acquires `cache_mutex_` exclusively, a caller that already obtained a `std::string_view` from `getView()` holds a raw `(pointer, length)` pair with no reference count or hazard pointer. Releasing `text_arena_` or `mmap_handle_` immediately makes any retained `std::string_view` dangle.
- **Required discipline**: Applications must ensure **reader quiescence**—all reader threads must finish using every borrowed `std::string_view` (and exit any lookup calls) before any thread calls `clearCache()`, `loadFile()`, `loadGzipFile()`, `restore()`, or destroys the `Cache`.
- **When ownership is needed**: Use `Cache::get()` or `Cache::getFastqRecord()`, which copy payloads into owned `std::string`s before returning.
- **Opt-in diagnostic (`TRACEON_DEBUG_LIFECYCLE`)**: Compiling with `-DTRACEON_DEBUG_LIFECYCLE` adds an `active_readers_` atomic counter incremented/decremented around `getView()`. `clearInternal()` prints a warning to `std::cerr` if a lookup is in flight during teardown. This detects overlapping lookups only; it cannot detect a retained `std::string_view` dereferenced after `getView()` has returned.

## Multi-Process Memory Sharing (`CacheStorage::Mapped`)

When multiple independent OS processes call `cache.restore("reads.traceon")` on a v5 mapped file:
1. Each process maps the same file read-only (`MAP_PRIVATE`, `PROT_READ` on POSIX). The OS shares the clean file-backed payload pages across all processes in the page cache.
2. Each process still allocates and populates its **own private hash index** (`file_cache_`) on the heap, containing `(std::string_view key, SequenceView)` entries.
3. Because hash-table entries are private per process, aggregate memory savings from mapping are largest when record payloads are large relative to the number of records (e.g., 30-kb reads vs 150-bp reads; see [docs/benchmarking.md](benchmarking.md)).

## Remote Client/Server Thread Safety

- **`TraceonServer`**: Uses a bounded thread-per-connection model (`max_connections`, default 64). Worker threads only call read-only `Cache` methods against an immutable snapshot kept alive by the caller for the server's entire lifetime. `start()` and `stop()` serialize via `lifecycle_mu_`.
- **`TraceonClient`**: Serializes each request/response pair with `io_mu_` (`std::mutex`), so concurrent calls on one client will not interleave frames. However, for throughput, use one `TraceonClient` per thread. Object destruction requires external quiescence. All remote methods return owned `std::string` or `DecodedFastqRecord` values.
