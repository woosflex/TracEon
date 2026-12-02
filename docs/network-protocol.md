# Network Protocol (`TRO-RPC`) and Remote Service

TracEon's optional remote component (`TracEon::remote`) provides a minimal, length-prefixed TCP service (`TraceonServer`, `TraceonClient`, and the `traceon` CLI) for serving an immutable `Cache` snapshot across processes.

- **Availability**: POSIX-only (`TRACEON_BUILD_SERVER=ON`, `NOT WIN32`). Requires OpenSSL `Crypto` for SHA-256 snapshot identity.
- **Specifications**: [include/TraceonProto.h](../include/TraceonProto.h), [ADR-006](architecture/ADR-006-traceon-remote-access.md), and [ADR-008](architecture/ADR-008-snapshot-fastq-protocol.md).

## Security & Deployment Boundaries

> **Warning:** The protocol is **unauthenticated, unencrypted (no TLS), and has no authorization or rate limiting**. Deploy it only on loopback (`127.0.0.1`) or an administratively isolated trusted network.

- CRC-32C protects against accidental wire corruption, not malicious tampering.
- Snapshot SHA-256 pinning (`--expect-snapshot`) verifies dataset identity against a trusted manifest or server launch line, not peer identity.

## Wire Framing & Limits

Every message on the wire uses an 8-byte little-endian length prefix:

```
[ uint64_t LE payload_len ][ payload (payload_len bytes) ]
```

- `payload_len` includes the 1-byte message type plus the body (`1 <= payload_len <= kMaxMessageSize`).
- **`kMaxMessageSize`**: `64 MiB` (`67,108,864` bytes). Any peer advertising a larger frame receives `BAD_REQUEST` (or triggers client disconnect) without allocating the buffer.
- **Batch cap (`kMaxBatchRecords`)**: `256` keys per `GET_BATCH` request.
- **Default timeouts**: `5000 ms` (`kReadTimeoutMs` / `--timeout-ms`). On `TraceonServer`, this is a per-frame read/write deadline (covering idle clients and slow readers). On `TraceonClient` (v3.0.0-dev), it is one absolute operation deadline covering the complete request/response exchange.
- **Admission cap (`max_connections`)**: Default `64` retained connection worker threads (`TraceonServer`). Excess connections are closed before `HELLO` without spawning a thread or allocating a request buffer.

## Message Types

| Opcode | Name | Direction | Protocol | Body Layout |
|---|---|---|---|---|
| `0x01` | `HELLO` | Client → Server | v1, v2 | `"TRO-RPC"` (7 bytes) + `version` (`u8`: `1` or `2`) |
| `0x02` | `GET` | Client → Server | v1, v2 | Raw key bytes |
| `0x05` | `BYE` | Client → Server | v1, v2 | Empty |
| `0x06` | `GET_FASTQ` | Client → Server | v2 only | Raw key bytes (requires `kFastq` capability) |
| `0x07` | `GET_BATCH` | Client → Server | v2 only | `fastq` (`u8`), `count` (`u32` LE, 1–256), repeated `key_len` (`u32` LE) + key bytes |
| `0x81` | `OK` | Server → Client | v1, v2 | `status` (`u8`: `0`=OK, `1`=NOT_FOUND, `2`=BAD_REQUEST) \| `plen` (`u32` LE) \| `payload[plen]` \| `crc32c` (`u32` LE) |
| `0x82` | `ERROR` | Server → Client | v1, v2 | `status` (`u8`) \| `mlen` (`u32` LE) \| `message[mlen]` (no CRC) |

*(Opcodes `0x03` and `0x04` remain reserved.)*

## Protocol v2 Snapshot Identity & Capabilities

Before listening, `TraceonServer::start()` computes a canonical SHA-256 digest (`identifySnapshot()` in [src/TraceonServer.cpp](../src/TraceonServer.cpp)) over:
1. `"TracEon snapshot v1\n"` (no NUL)
2. `FileFormat` byte (`0x00`–`0x05`, or `0xFF`)
3. `record_count` (`uint64_t` LE)
4. Records sorted lexicographically by unsigned ID bytes: for each record, `(id_len, id, seq_len, seq, qual_len, qual)` with `uint64_t` LE lengths.

Hashing is startup work (temporarily copying and sorting all keys) and is never performed per query. `HELLO` `OK` in v2 returns a 45-byte payload: `version(u8=2) | capabilities(u32 LE) | record_count(u64 LE) | sha256(32 bytes)`. Capability bits are `kSequence = 1`, `kFastq = 2` (set only for FASTQ formats), and `kBatch = 4`.

`TraceonClient` defaults to v2 (`kProtocolVersion = 2`) with no silent downgrade. Connecting to a v1 server requires explicit `protocol_version = 1` (or `traceon query --protocol 1`), which disables snapshot pinning, `GET_FASTQ`, and `GET_BATCH`.

## Error Handling & Ownership

- Every `OK` response is CRC-32C verified by `TraceonClient`; a checksum mismatch throws `std::runtime_error` and closes the socket.
- `GET_FASTQ` validates that `sequence_len == quality_len` and that the total frame fits within `kMaxMessageSize` (`floor((64 MiB - 18) / 2)` max sequence length).
- Unlike local `Cache::getView()`, all `TraceonClient` methods (`getView()`, `getFastqRecord()`, `getBatch()`) return **owned** `std::string` / `DecodedFastqRecord` values.
