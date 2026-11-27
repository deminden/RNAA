# 0012. Fence HTTP transfer checkpoints and replacement

HTTP transfers and origin validation receive the owning job's `Fence`.
The transfer checks its deadline independently of the ownership probe
interval. A canceled prefix hash returns its error directly. An unreadable,
truncated, or mismatching prefix remains eligible for a fresh transfer.

RNAA forces ownership checks before truncating a partial file, replacing a
checkpoint, publishing a private download cache or deleting a checkpoint
during transfer. The writer lock protects cache cleanup after the catalog
commit completes the lease. The download job shares its fence through FASTQ
validation and publication.
Reference source transfers, copies, and planning share the reference build's
fence, which checks both the parent job and the reference lease. FASTA, GTF,
and FASTQ readers use the same bounded line reader for long records.

The resume and receipt formats retain their existing layout. Rust callers of
the internal transfer functions pass `&Fence` in place of a callback.
