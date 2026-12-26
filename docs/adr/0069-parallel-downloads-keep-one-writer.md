# ADR 0069 Parallel downloads keep one writer

A single connection to NCBI or ENA often delivers 2 to 4 MB/s, while the
network carries ten times that. `download.concurrency` helps only when several
files wait. Files with 64 MB or more left to fetch now use `download.parts`
connections, 8 by default.

Workers fetch blocks of 8 MiB into a window of two blocks per connection. One
writer still appends, hashes and checkpoints the file in order. The resume
file, the publisher's MD5 and the recorded SHA-256 therefore work as before,
and an interrupted file has no holes. At most the window is fetched again.
Writing blocks at their final offsets would lose less on interruption, but it
needs a second pass over the file to hash it.

Each block must be exactly the requested range of the same size, ETag and
modification date as the first response. A server that ignores ranges is read to
the end over the first connection. That connection also continues past its first
block until another one has an answer, because a server can keep extra
connections waiting instead of refusing them. After a failed attempt the number of
connections is halved, because some servers limit them. The window is part of
the memory reservation, which also lowers the number when memory is short.

ENA files that have an MD5 alternate between HTTPS and HTTP after a failure.
Some networks cut ENA's HTTPS connections. The MD5 comes from ENA's metadata
service over HTTPS, so a changed file is still detected.

## Connections from idle slots (0.9.0)

A project with one large run left the other download slots unused. The budget is now
`concurrency` × `parts` for the whole command, divided over the files being fetched.
A file starts with `parts` connections and tries twice as many while its speed rises.
The count therefore ends where the network, the server or the budget sets the limit,
and a server that limits each client is not given more connections for nothing.
