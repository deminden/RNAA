# ADR 0075 Take a layout from the reads if the user allows it

In a survey of about 98,000 human samples, 59 runs had a declared layout that their archive
contradicts. RNAA refused each with the remedy in the message, and a person or a script applied it.

`extract.layout_mismatch` lets RNAA apply it. The default stays `fail`, because a wrong choice gives wrong
counts without an error: two reads can be a mate and a barcode, and joined mates are paired by an assumed
order. For this reason two reads need similar lengths and the pairing check, and joined mates need
a value of their own.

The change is stored in the run's source files (`layout_change`), with the declared layout, the rule and the
read lengths. Every stage already reads that record, so manifests, lineage and status take it from one
place, and it lasts when a run is resolved again. The download request of an archive keeps the declared
layout, so the archive is not downloaded twice. The request of the counts says that the layout
came from the reads, so counts that were made without the check do not answer it.

A metadata table always wins. RNAA reads the tables when it decides, so a table that only repeats the
declared layout counts too.

The decision needs the archive. NCBI's metadata lists the reads of each spot for many runs, but not
whether a read is technical or in which order mates are stored. One request for each run would also cost more
time than the few downloads it saves.
