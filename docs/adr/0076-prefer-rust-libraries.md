# ADR 0076 Prefer Rust libraries to C ones

RNAA linked aws-lc (TLS), libdeflate (gzip of trimmed reads), CRoaring and mimalloc (through
kallistors), zlib-ng (through fasterp) and SQLite. 0.10.0 replaces the first four:

- TLS uses graviola, whose assembler is translated from formally verified code and needs only the Rust
  compiler. It is a young library, and it needs a processor from about 2015. RNAA sends no secrets, and it
  checks downloads against published checksums where they exist. rustls-rustcrypto works on all
  processors, but its authors advise against production use.
- Trimmed reads are compressed with zenflate, a port of libdeflate. Its output is byte-identical. It
  compresses at 157 to 278 MB/s for each thread instead of 205 to 304.
- kallistors 0.9.1 reads and writes the bitmaps of an index itself. Indexes and counts are identical.

SQLite stays. It holds the catalog, and no Rust database reads its files with the same record of
reliability. zlib-ng stays until a fasterp release makes it optional.
