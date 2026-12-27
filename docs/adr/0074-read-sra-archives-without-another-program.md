# ADR 0074 Read SRA archives without another program

RNAA decoded archives with xsra 0.2.29, which wraps NCBI's C library. Users had to install it.
It crashed on some archives of aligned reads, because the library starts a thread and sets a
pointer that this thread may already have used. It ran with one thread. RNAA
needed a guarding process that ended it with the parent, a private local web server that gave it
reference sequences, and restarts after crashes.

RNAA now uses rsra, a crate in pure Rust that was written from NCBI's public-domain sources.
It gives the same bytes, so the request for an extraction names a version of the output
(`rnaa_sra_reader`) instead of a program. Requests with xsra 0.2.29 and otherwise the same
content count as equal, and extractions and counts of RNAA 0.9 stay valid.

Read lengths are stored apart from bases. RNAA reads all of them first, which takes a second for
60 million spots. It then knows the layout, incomplete spots, joined mates and the exact size of the
output before it decodes a read. Errors that came after an hour come at once, and the
estimate from 100,000 spots is gone.

RNAA starts no other programs any more. The guarding process and the inheritance of locks are
removed. This ends the interfaces of [ADR 0049](0049-retire-unguarded-subprocess-supervision.md) and
replaces the parts of [ADR 0072](0072-extract-in-blocks-and-read-archives-in-place.md) about xsra.
