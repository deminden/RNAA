# ADR 0072 Extract in blocks and read archives in place

RNAA parsed xsra's output, hashed it and wrote it on one thread, with five
small writes for each read and a change of the shared disk reservation every
64 KiB. It also slept for 5 ms whenever the connection to xsra was empty, which
limited the output to one socket buffer for each sleep. The decoder mostly
waited. A run of 21 million pairs reached 15 MB/s on an Apple M5, with three
quarters of the time spent in system calls.

RNAA now waits for the connection itself and asks for a buffer of 1 MiB. The
same run writes its 9.4 GB in 18.5 seconds, including the archive's verification
and the publication, with the same bytes as xsra's own output.

Each output file now has its own thread that hashes and writes blocks of 1 MiB.
The disk reservation changes once per 64 MiB. Decoding uses the three CPUs that
it already reserved. xsra itself stays at one thread, because its threads write
their ranges to the output in arbitrary order.

The archive is no longer copied next to the original. RNAA verifies its digest,
lets xsra read it through a link with a private name, and requires the same file
identity afterwards.

`xsra describe` now covers 100,000 spots and answers two questions before
decoding. The number of biological reads must match the declared layout. The
expected FASTQ size must fit the free disk space and any configured maximum.

SHA-256 stays the only digest. Without SHA instructions in the CPU, an AVX2
implementation was only a quarter faster than the current one.
