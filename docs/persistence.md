# Persistence, Binary Formats, and Integrity

TracEon's persistence layer serializes an in-memory snapshot into a self-contained binary artifact (`.traceon`) with whole-payload integrity checking and atomic file replacement.

For formal specification history, see [ADR-005](architecture/ADR-005-traceon-v4-binary-format.md) and [ADR-007](architecture/ADR-007-traceon-v5-portable-format.md).

## Format Versions

| Version | Magic | Write Support | Read Support | Endianness & Key Encoding |
|---|---|---|---|---|
| **v5** | `TRO\x05` | Canonical default (`Cache::save`) | Full (`Cache::restore`) | Little-endian headers & payload fields; full identifiers in both `GENOME` and `NGS` modes; exact `FileFormat` byte |
| **v4** | `TRO\x04` | None | Migration reader only | Little-endian header, native-endian payload fields; legacy NGS 8-byte hash skipped on read |
| **v1–v3** | `TRO\x01`–`\x03` | None | Rejected | Unsupported; caches must be regenerated |

## `.traceon` v5 Binary Layout

### Header (27 bytes)

| Offset | Size | Field | Description |
|---:|---:|---|---|
| 0 | 4 | Magic | `54 52 4f 05` (`TRO\x05`) |
| 4 | 1 | Codec | `0x00` = raw mapped payload (`CacheStorage::Mapped`), `0x01` = streamed LZ4 Frame (`CacheStorage::Lz4`) |
| 5 | 1 | Index Mode | `0x00` = `GENOME`, `0x01` = `NGS` |
| 6 | 1 | `FileFormat` | `0x00`–`0x05` (DNA/RNA/Protein FASTA/FASTQ), `0xFF` = `UNKNOWN` |
| 7 | 8 | `logical_len` | Uncompressed payload size in bytes (`uint64_t` LE) |
| 15 | 8 | `frame_len` | Stored payload/frame size in bytes (`uint64_t` LE); for codec `0x00`, must equal `logical_len` |
| 23 | 4 | `crc32c` | Castagnoli CRC-32C (`uint32_t` LE) |

### Payload Encoding
Both codecs encode the exact same logical payload structure:
1. `record_count` (`uint64_t` LE)
2. For each record (iteration order of the hash map is unspecified, so two saves of identical logical content are not guaranteed byte-identical):
   - `id_len` (`uint32_t` LE) + `id` bytes
   - `seq_len` (`uint32_t` LE) + `sequence` bytes
   - `qual_len` (`uint32_t` LE) + `quality` bytes (0 length for FASTA)

## Storage Modes: `Lz4` vs `Mapped`

- **`CacheStorage::Lz4` (default `save(path)`)**:
  - **Write**: Streams serialized chunks (`STREAM_CHUNK_SIZE = 1 MiB`) through `LZ4F_compressUpdate`. Uses `LZ4HC_CLEVEL_DEFAULT` when `estimated_size > 10 MiB` for nucleotide FASTA/FASTQ formats, and default fast LZ4 otherwise. Peak extra buffer memory is bounded by `STREAM_CHUNK_SIZE`, avoiding full-payload intermediate copies.
  - **Restore**: Maps the file temporarily, allocates `text_arena_` (`logical_len` bytes, guarded by `getAvailableMemory()`), streams `LZ4F_decompress` into `text_arena_`, verifies `crc32c`, unmaps the file, and rebuilds the private hash index.
- **`CacheStorage::Mapped` (`save(path, CacheStorage::Mapped)` / `--mapped`)**:
  - **Write**: Streams the raw little-endian payload directly to disk with no compression.
  - **Restore**: Opens a read-only mapping (`mmap` `PROT_READ | MAP_PRIVATE` on POSIX; `CreateFileMappingA` / `MapViewOfFile` `FILE_MAP_READ` on Windows), verifies `crc32c` over the entire payload, and builds the private hash index with `std::string_view`s pointing directly into the mapped region. Independent processes reading the same mapped file share its physical payload pages through the OS page cache, while each process owns its private hash index.

## Integrity Validation & Failure Atomicity

### CRC-32C Checksum
Implemented in [include/Crc32c.h](../include/Crc32c.h) using the Castagnoli polynomial (`0x1EDC6F41`, reflected `0x82F63B78`, init `0xFFFFFFFF`, final XOR `0xFFFFFFFF`), with runtime dispatch to x86 SSE4.2 (`_mm_crc32_u*`), AArch64 CRC32 intrinsics (excluding Apple Clang), or a `constexpr` 256-entry lookup table.

To allow single-pass streaming without buffering the entire compressed frame, CRC-32C is computed over **the entire uncompressed payload first, followed by header bytes `[0, 23)`** (excluding the checksum field itself). On `save()`, `frame_len` and `crc32c` are patched via `seek()` after streaming completes.

> **Important:** CRC-32C detects accidental bit corruption and truncation; it is **not** a cryptographic MAC and does not protect against deliberate tampering.

### Strict Validation on `restore()`
`SmartStrategy::loadBinary()` rejects and rolls back to an empty state on:
- Missing/invalid magic or unsupported version (`!= 4 && != 5`).
- Invalid codec flags, index mode, or `FileFormat` byte.
- Implausible `logical_len` (`< 8` or exceeding `size_t` / `avail_mem / 2` OOM guard).
- Truncated frame or **trailing physical bytes** after `frame_len`.
- LZ4 decompression size mismatch or incomplete frame termination.
- CRC-32C mismatch.
- Implausible `record_count`, out-of-bounds field lengths, trailing payload bytes, or duplicate identifiers within a binary payload.

## Atomic Replacement & Durability (`AtomicFile`)

[src/AtomicFile.h](../src/AtomicFile.h) ensures that `save()` never truncates or partially overwrites an existing cache file:
1. Rejects non-regular destinations (symlinks, devices).
2. Creates a unique temporary file (`.traceon-tmp-XXXXXX` via `mkstemp` on POSIX; `_wsopen_s` on Windows) in the destination's parent directory, preserving existing file permissions on POSIX.
3. Writes header and payload, flushes (`std::fflush`), and synchronizes file data (`::fsync` on POSIX, `_commit` on Windows).
4. Closes the stream and atomically replaces the target (`::rename` on POSIX, `std::filesystem::rename` on Windows).
5. On POSIX, calls `::fsync` on the parent directory descriptor (ignoring `EINVAL`/`ENOTSUP`/`EOPNOTSUPP`/`EROFS`/`EBADF` for filesystems like NFS/exFAT). If directory sync fails otherwise, it throws an error explicitly stating `"cache replacement completed, but directory durability is uncertain"`.

### Immutability Requirement for Mapped Readers
Never modify or truncate an open mapped `.traceon` file in place: the OS may deliver torn bytes or `SIGBUS` to active readers after initial validation. Always update mapped caches via `AtomicFile` replacement (`save()`): on POSIX, existing readers retain the unlinked inode until they close or reload, while new readers open the replacement file.
