# ADR 0058 Bind external counts to the run directory

Opening a project through a directory alias used to make declared external
abundance paths compare unequal. Normalization could then mark valid runs as
failed. The check now accepts a path alias when both spellings resolve to the
same run directory and name the declared abundance file. It verifies the
payload at the path requested by the current invocation.

The TSV reader now requires the physical `length` column in every caller.
External declarations already required that column. Callers of the Rust
reader with older four-column files must supply physical lengths from the
matching reference. The reader shares one row type with native import.
