#!/usr/bin/env python3
"""Calibrate admitted memory estimates against measured peak resident memory.

Runs the correlation and module scale probes (release examples in
`crates/rnaa-stages/examples`) on synthetic matrices of increasing size,
records each process's peak resident set size, and checks for every run that

    measured peak  <=  admitted memory  <=  MULTIPLE * measured peak

where admitted memory is the probe's working estimate plus what the stage adds
to it when it reserves (`RESERVED_EXTRA`).

The peak includes the process baseline (allocator, thread stacks, binary), so
the lower bound is conservative. Exit status is non-zero if any run violates
either bound.

    cargo build --release -p rnaa-bench
    python3 bench/calibrate.py [--target-dir DIR] [--quick] [--json out.json]

With --refs it instead runs `rnaa refs prepare` (release binary) on the
benchmark transcriptomes in bench/.cache/datasets (micro, matrix-ci, matrix;
create them with bench/run.py) and on two generated stress transcriptomes
(`branchy`: transcripts assembled from a shared pool of short exons, so
unitigs are short; `tiny`: 1.5 million 40 bp transcripts), at 1 and 8 index
threads, and applies the same bounds to the reference-build reservation.
With --refs-human DIRECTORY it uses the pinned GENCODE 48 human files in
that directory and checks equality of the published digests across both builds.

With --refs-shared it measures local and shared reference builds across
scaled synthetic transcriptomes. It checks RSS against each phase's claim,
including short phases at release, then verifies the published payloads.

With --de it measures Wald fits on 12- to 200-sample cohorts, likelihood-ratio
fits on 12- to 96-sample cohorts, and Cook's refitting with ashr shrinkage.
The probe checks the completed fit, its registered HDF5 outputs, and its peak
combined reservation. Use --quick for the 12-sample Wald and likelihood-ratio
fits and the 48-sample shrinkage fit, or --de debug for the debug profile.

With --de-reference-rebuild it removes an annotation from the prepared
reference in a disposable project. It measures the rebuild and subsequent DE
within the same process.
With --corr-reference-rebuild it exercises the same repair with and without
correlation history, including the validation of the historical candidate.
With --shared-analysis-reference-rebuild it measures DE and correlation
consumers that repair a reference before reusing another project's results.
With --shared-quant-reference-rebuild it measures the same handoff for
shared count results.

With --normalize it measures native normalization over 12-, 48-, and
96-sample cohorts with four fitting threads and records all pool claims
and the digests of the resulting matrices. Use --normalize debug for a
locally built debug binary.

With --de-request it samples RSS while preparing normalization requests
for increasingly wide designs and sample sheets. With --de-publication it
measures final publication. Use --de-phases to check all seven reservations
in the same run of each fixture.

With --quant it tests micro-ci, micro, and reads-large at 1 and 8 threads.
Quantification runs with one worker and records the largest combined memory
reservation in the resource pool, including index loading. The preprocess probe
runs fasterp on one registered run in its own process and reads the actual engine
reservation. Add --quant-auto to measure quantification with automatic strand
inference and the positional index.
Use --quick to check only micro-ci or --quant-dataset NAME to select one
fixture. Use --quant-profile debug to measure locally built debug binaries.
With --quant-phase, check cold index loading, input scanning, mapping,
publication inspection and publication separately. Each phase checks the
combined reservation. Use --quant-phase debug for local debug binaries.
With --quant-reference-rebuild, check the same-process reference repair and
quantification handoff with one or two workers.

With --quant-concurrent it measures overlapping quantification and
preprocessing reservations. It compares one- and four-worker runs on the
same cohort, checks scientific request and output digests, and records
overlap from the resource catalog. Use --quick for micro-ci alone or
--quant-concurrent-mb to measure a particular pool capacity.

With --preprocess-long it measures isolated paired preprocessing with reads
up to 262,144 bases. It checks output digests and one decode per mate.

With --preprocess-publication it measures native preprocessing through the
quantification command, including publication with inactive run metadata.
Use --preprocess-publication debug to measure locally built debug binaries.

With --export it normalizes synthetic matrix datasets and measures TSV, CSV,
and AnnData exports. Each measured export reserves its own resources.
--quick checks only the 12-sample matrix.

With --export-large it measures the same formats on sealed native expression
matrices, including a source over 512 MiB, with separate inspection and write
measurements. Use --export-large debug for debug binaries or --quick for the
smaller matrix.

With --export-edges it measures TSV and CSV exports of sealed native sparse
edge tables by phase. Use --export-edges debug for debug binaries.

With --annotations it measures correlation annotation planning and writing
on prepared native edge tables and gene annotations. Use --annotations debug
for debug binaries.

With --selection it measures gene-selection inspection separately, then
checks the process peak of inspection plus writing against the selection
execution estimate. Use --selection debug for locally built debug binaries.

With --adjustment it measures residualization against a prepared nuisance
design, including a wide design with many batch levels. Use --adjustment
debug for locally built debug binaries.

With --corr-metadata it measures fresh CLI correlation over custom matrices
with wide samplesheets. It records the highest simultaneous reservation,
the admitted phases, and the model and numerical output digests.
With --corr-metadata-phase it samples resident memory during metadata
preparation, model planning, and model preparation on wider cohorts.
With --corr-execution-phase it measures model preparation, request
verification, adjustment, and top-k network preparation and execution.
With --corr-modules-phase it measures module enrichment, network preparation,
network execution, annotation, and publication in the same correlation command.

With --corr-publication it samples RSS during publication of dense results
from scaled native matrices, including a matrix with 8,192 samples.

With --module-pathways it measures module enrichment with many narrow
pathways and with wide pathways in the parallel permutation engine.

With --survey it measures combined exports and stratified surveys over
synthetic DE and correlation outputs, plus strict exports that validate
external matrices. Use --survey debug for debug binaries.

With --report it measures project Markdown over sealed analysis outputs and
wide run catalogs. The wide-run cases use a 128 MiB pool.
Use --report debug for debug binaries.

With --shared-quant and --shared-analysis it samples source discovery,
verification, copying, and publication under their combined active claims.
It verifies each consumer's scientific request and copied bytes.

With --retained it measures retained-view preview, migration and verification
over sealed correlation histories. Use --retained debug for debug binaries.

With --download one worker downloads synthetic gzip FASTQs and opaque
archives from a loopback server. The temporary resource pool records the
highest combined reservation. The RSS probe covers prefix scanning, transfer,
verification, and publication in local and shared stores.
Use --download debug for a locally built debug binary.

With --download-resume it interrupts an archive download, then samples
RSS while a new worker verifies the durable prefix before requesting a range.

With --download-verify it samples the verification phase in fresh
multi-lane downloads and when reusing complete archive caches offline.

With --download-publication it measures publication separately for
increasingly wide paired FASTQ groups in local and shared stores.

With --download-history it measures replacement publication with unrelated
scientific requests already recorded in the project catalog.

With --download-storage it measures the admitted active-size scan on
deep and wide synthetic project inventories. The gate refuses the download
before transfer and the RSS probe observes the active inspection claim.

With --archive-lookup PATH it gives the rnaa-ingest test executable a
loopback archive descriptor and checks its memory reservation and result.

With --extract it measures the owned extraction adapter and its child
processes on the two pinned public SRA archives. Supply --sra-data.
Add --extract-retained to measure fresh extraction, reuse, and downstream
source validation with retained generations for each run.
"""
import argparse
import json
import os
import platform
import sys
from functools import partial
from pathlib import Path

from calibration.common import MULTIPLE
from calibration.correlation import (
    adjustment_runs,
    annotation_runs,
    correlation_publication_runs,
    correlation_runs,
    module_pathway_runs,
    scale_runs,
    selection_runs,
)
from calibration.de import (
    DE_PHASES,
    build_de_runs,
    de_reference_rebuild_runs,
    de_request_runs,
    normalization_runs,
)
from calibration.download import (
    download_history_runs,
    download_publication_runs,
    download_resume_runs,
    download_runs,
    download_storage_runs,
    download_verify_runs,
)
from calibration.export import (
    edge_export_runs,
    export_runs,
    large_export_runs,
    report_runs,
    survey_runs,
)
from calibration.extract import extract_runs
from calibration.quant import (
    QUANT_DATASETS,
    preprocess_long_runs,
    preprocess_publication_runs,
    quant_concurrent_runs,
    quant_reference_rebuild_runs,
    quant_runs,
    shared_quant_runs,
)
from calibration.reference import (
    archive_lookup_runs,
    reference_runs,
    reference_source_runs,
    shared_reference_runs,
)
from calibration.shared import retained_view_runs, shared_analysis_runs


def selected_runs(args):
    quick = args.quick

    def cli(probe):
        return lambda directory: probe(directory / "rnaa", quick)

    def bench_probe(probe):
        return lambda directory: probe(directory / "rnaa-bench", quick)

    def quant(directory):
        dataset = args.quant_dataset or (QUANT_DATASETS[0] if quick else None)
        return quant_runs(directory / "rnaa", (dataset,) if dataset else QUANT_DATASETS, args.quant_auto)

    # Preserve precedence for callers that supply multiple probe flags.
    modes = {
        "refs": lambda directory: reference_runs(
            directory / "rnaa", args.refs_human.resolve() if args.refs_human else None),
        "refs_shared": cli(shared_reference_runs),
        "refs_source": lambda _: reference_source_runs(args.refs_source.resolve(strict=True), quick),
        "de": lambda directory: build_de_runs(directory, quick),
        "de_reference_rebuild": cli(de_reference_rebuild_runs),
        "normalize": cli(normalization_runs),
        "de_request": cli(de_request_runs),
        "de_publication": cli(partial(de_request_runs, phases=("publication",))),
        "de_phases": cli(partial(de_request_runs, phases=DE_PHASES)),
        "quant": quant,
        "quant_phase": cli(lambda binary, quick: quant_runs(
            binary, QUANT_DATASETS[:1] if quick else QUANT_DATASETS, args.quant_auto, phase_samples=True)),
        "quant_reference_rebuild": cli(quant_reference_rebuild_runs),
        "quant_concurrent": cli(partial(quant_concurrent_runs, memory_mib=args.quant_concurrent_mb)),
        "preprocess_long": cli(preprocess_long_runs),
        "preprocess_publication": cli(preprocess_publication_runs),
        "preprocess_phase": cli(partial(preprocess_publication_runs, phase_samples=True)),
        "export": lambda _: export_runs(args.target_dir, quick),
        "export_large": cli(large_export_runs),
        "export_edges": cli(edge_export_runs),
        "annotations": bench_probe(annotation_runs),
        "selection": bench_probe(selection_runs),
        "adjustment": bench_probe(adjustment_runs),
        "corr_metadata": cli(correlation_runs),
        "corr_metadata_phase": cli(partial(correlation_runs, phase_samples="metadata")),
        "corr_cache": cli(partial(correlation_runs, phase_samples="cache")),
        "corr_reference_rebuild": cli(partial(correlation_runs, phase_samples="reference-rebuild")),
        "corr_execution_phase": cli(partial(correlation_runs, phase_samples="execution")),
        "corr_modules_phase": cli(partial(correlation_runs, phase_samples="modules")),
        "corr_publication": cli(correlation_publication_runs),
        "module_pathways": bench_probe(module_pathway_runs),
        "survey": cli(survey_runs),
        "report": cli(report_runs),
        "retained": cli(retained_view_runs),
        "shared_analysis": cli(shared_analysis_runs),
        "shared_analysis_reference_rebuild": cli(partial(shared_analysis_runs, rebuild=True)),
        "shared_quant": cli(shared_quant_runs),
        "shared_quant_reference_rebuild": cli(partial(shared_quant_runs, rebuild=True)),
        "download": cli(download_runs),
        "download_resume": cli(download_resume_runs),
        "download_verify": cli(download_verify_runs),
        "download_publication": cli(download_publication_runs),
        "download_history": cli(download_history_runs),
        "download_storage": cli(download_storage_runs),
        "archive_lookup": lambda _: archive_lookup_runs(args.archive_lookup.resolve(strict=True), quick),
        "extract": lambda directory: extract_runs(
            directory / "rnaa-bench",
            args.sra_data.resolve(), quick, args.extract_retained),
    }
    for name, run in modes.items():
        selected = getattr(args, name)
        if selected:
            profile = selected if isinstance(selected, str) else None
            if name == "quant":
                profile = args.quant_profile
            target = Path(args.target_dir).resolve()
            return run(target / profile if profile else target), profile
    return scale_runs(Path(args.target_dir).resolve() / "release" / "rnaa-bench", quick), "release"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--target-dir", default=os.environ.get("CARGO_TARGET_DIR", "target"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--json")
    def profile_option(name, help_text):
        parser.add_argument(name, nargs="?", const="release", choices=("release", "debug"),
                            help=help_text)

    profile_option("--refs", "calibrate reference index builds")
    profile_option("--refs-shared", "calibrate local and shared reference publication")
    parser.add_argument("--refs-source", type=Path,
                        help="calibrate cached reference verification with the rnaa-ingest test executable")
    parser.add_argument("--refs-human", type=Path, help="use pinned GENCODE 48 inputs from this directory")
    profile_option("--de", "calibrate the DE stage with default and shrinkage fits")
    profile_option("--de-reference-rebuild", "measure an automatic reference rebuild followed by DE")
    profile_option("--normalize", "calibrate normalization across cohort sizes")
    profile_option("--de-request", "calibrate normalization request preparation for wide designs")
    profile_option("--de-publication", "calibrate normalization publication for wide designs")
    profile_option("--de-phases", "calibrate all seven normalization reservations on the same fixtures")
    parser.add_argument("--quant", action="store_true", help="calibrate quantification and preprocessing")
    parser.add_argument("--quant-dataset", choices=QUANT_DATASETS,
                        help="measure only this fixture in quant mode")
    parser.add_argument("--quant-profile", choices=("release", "debug"), default="release",
                        help="binary profile for quant mode")
    parser.add_argument("--quant-auto", action="store_true",
                        help="calibrate positional quantification with automatic strand inference")
    profile_option("--quant-concurrent", "calibrate overlapping preprocessing and mapping claims")
    profile_option("--quant-phase", "calibrate index loading, scanning, mapping and quantification publication")
    profile_option("--quant-reference-rebuild", "measure FASTQ capture and mapping after reference repair")
    parser.add_argument("--quant-concurrent-mb", type=int, help="memory capacity for the concurrent ingest pool")
    profile_option("--preprocess-long", "calibrate paired preprocessing with long reads")
    profile_option("--preprocess-publication", "calibrate preprocessing publication with inactive run metadata")
    profile_option("--preprocess-phase", "calibrate preprocessing capture, engine and publication phases")
    parser.add_argument("--export", action="store_true", help="calibrate analysis exports")
    profile_option("--export-large", "calibrate export of sealed native matrices above 512 MiB")
    profile_option("--export-edges", "calibrate export of sealed native sparse edge tables")
    profile_option("--annotations", "calibrate correlation annotation on native edge tables")
    profile_option("--selection", "calibrate gene selection on native matrices")
    profile_option("--adjustment", "calibrate residual adjustment against a prepared design")
    profile_option("--corr-metadata", "calibrate custom correlation with wide samplesheet metadata")
    profile_option("--corr-metadata-phase", "calibrate correlation metadata and model preparation by phase")
    profile_option("--corr-cache", "sample correlation selection, publication inspection and local cache reuse")
    profile_option("--corr-reference-rebuild", "measure reference repair with and without correlation history")
    profile_option("--corr-execution-phase", "calibrate correlation adjustment and network execution by phase")
    profile_option("--corr-modules-phase", "calibrate module enrichment through the correlation command")
    profile_option("--corr-publication", "calibrate dense correlation publication on scaled matrices")
    profile_option("--module-pathways", "calibrate module enrichment across pathway widths and permutation counts")
    profile_option("--survey", "calibrate combined exports and stratified surveys")
    profile_option("--report", "calibrate the sealed project report")
    profile_option("--retained", "calibrate retained-view migration of sealed correlation histories")
    profile_option("--shared-analysis", "calibrate cross-project DE and correlation reuse")
    profile_option("--shared-analysis-reference-rebuild", "measure cross-project analysis reuse after reference repair")
    profile_option("--shared-quant", "calibrate cross-project quantification reuse with unrelated producer history")
    profile_option("--shared-quant-reference-rebuild", "measure shared count reuse after reference repair")
    profile_option("--download", "calibrate local and shared loopback downloads")
    profile_option("--download-resume", "sample memory while authenticating a saved download prefix")
    profile_option("--download-verify", "sample download verification for fresh files and cached archives")
    profile_option("--download-publication", "sample publication for wide FASTQ groups and run annotations")
    profile_option("--download-history", "sample replacement downloads with unrelated catalog history")
    profile_option("--download-storage", "calibrate the download active-size gate on scaled inventories")
    parser.add_argument("--archive-lookup", type=Path,
                        help="calibrate admitted archive lookup with the rnaa-ingest test executable")
    profile_option("--extract", "calibrate extraction against pinned public archives")
    parser.add_argument("--extract-retained", action="store_true",
                        help="measure fresh extraction and reuse with retained generations")
    parser.add_argument("--sra-data", type=Path)
    args = parser.parse_args()
    if args.refs_human and not args.refs:
        parser.error("--refs-human requires --refs")
    if not args.quant and (args.quant_dataset or args.quant_profile != "release"):
        parser.error("--quant-dataset and --quant-profile require --quant")
    if args.quant_auto and not (args.quant or args.quant_phase):
        parser.error("--quant-auto requires --quant or --quant-phase")
    if args.quant_dataset and args.quick:
        parser.error("choose --quant-dataset or --quick")
    if args.quant_concurrent_mb is not None and (not args.quant_concurrent or args.quant_concurrent_mb < 1):
        parser.error("--quant-concurrent-mb requires a positive capacity and --quant-concurrent")
    if args.extract and not args.sra_data:
        parser.error("--extract requires --sra-data")
    if not args.extract and (args.sra_data or args.extract_retained):
        parser.error("--sra-data and --extract-retained require --extract")
    runs, profile = selected_runs(args)
    results, failed = [], False
    for label, estimate, peak, extra in runs:
        ratio = estimate / peak
        minimum_peak = extra.get("minimum_peak_bytes", peak)
        ok = peak <= estimate <= MULTIPLE * minimum_peak and not extra.get("uncovered_rss_samples", 0)
        failed |= not ok
        results.append({"probe": label, "estimate_bytes": estimate, "peak_bytes": peak,
                        "ratio": round(ratio, 2), "ok": ok, **extra})
        print(f"{label:22} reserved {estimate / 2**20:9.1f} MiB  peak {peak / 2**20:8.1f} MiB  "
              f"ratio {ratio:5.2f}  {'ok' if ok else 'OUT OF BOUNDS'}")
    if args.json:
        report = {"multiple": MULTIPLE, "machine": platform.platform(), "runs": results}
        if profile:
            report["profile"] = profile
        with open(args.json, "w") as handle:
            json.dump(report, handle, indent=2)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
