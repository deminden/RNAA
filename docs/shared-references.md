# One reference for many projects

A prepared human reference takes about ten minutes to build and has 2.2 GB. Projects that
run side by side on a cluster should not build it again, and RNAA must still know
exactly which reference each project used.

```bash
# Once, in any project:
rnaa refs prepare
rnaa refs export /shared/refs/human_v50

# In every other project, also on another machine:
rnaa init
rnaa refs import /shared/refs/human_v50
```

`refs import` needs no network. It writes the reference settings of the exported project
into `[refs]` of `rnaa.toml`, and prints each setting that it changes.

## Design

**Format.** The directory has the five files of a reference (transcripts, annotation,
index, transcript-to-gene map and gene table), the manifest of their preparation as
`manifest.json`, and `reference.json`. The last one lists the size and SHA-256 of each file,
the settings, and the scientific request of the reference: the SHA-256 of its sources, the index
options and the version of the engine. `refs export` writes it last, so an interrupted
export is not accepted. The directory can be read-only afterwards.

**Identity.** `refs import` checks every file against `reference.json` and computes the
request again. If the request differs, for example because this RNAA has another version of
kallistors, the import is refused and names the reason. An imported reference therefore has the
same identity as one that is prepared here. Counts made with either have the same request
and the same values, and a shared store can exchange them.

**Copy or link.** The project gets files of its own, so that nothing depends on a directory that somebody can delete. On one
file system they take no space: RNAA clones them, or gives the same file a second name. It does the latter only if the file is write-protected,
as those of references are, because a change in one place would then be a change in all. RNAA re-checks the inputs of
results in any case. Between file systems it copies.

**From another project.** `rnaa refs import OTHER_PROJECT` does the same without an export. The reference is then also under `refs/imported/` in the new project.

**Your own transcripts.** A reference from `custom_cdna` and `custom_gtf` can be exported too. RNAA
checks such source files before each use, so the project's settings then point to the files in
the exported directory. It must stay available.

**Not chosen.** A `rnaa.toml` setting for a shared store that projects read in place would
save the copy. It would need rules for removal and for projects that
outlive the store. The existing `storage.shared_root` already shares identical files between
the projects of one machine.
