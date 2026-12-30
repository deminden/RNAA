"""Preparation of references and lookups of archives."""
import gzip
import random
import tempfile
import json
import os
import re
from hashlib import md5, sha256
from io import TextIOWrapper
from itertools import product
from pathlib import Path

import run as runner
from calibration.common import (
    ReservationRss,
    digest_file,
    instrument_memory,
    loopback_origin,
    measure,
    measure_project,
    record_release_samples,
    reservation_peaks,
    reservation_release_readings,
    rewrite_settings,
    sampled_memory_runs,
    verify_published_files,
)


def stress_transcriptome(kind, directory, transcripts):
    """Write a synthetic transcriptome and matching GTF (deterministic)."""
    if os.path.exists(os.path.join(directory, "transcripts.fa.gz")):
        return
    os.makedirs(directory, exist_ok=True)
    rng = random.Random(11)
    exons = ["".join(rng.choice("ACGT") for _ in range(rng.randint(35, 120))) for _ in range(20000)] \
        if kind == "branchy" else []
    def writer(name):
        gzip_file = gzip.GzipFile(Path(directory) / name, "wb", compresslevel=1, mtime=0)
        return TextIOWrapper(gzip_file, encoding="ascii")

    with writer("transcripts.fa.gz") as fasta, writer("annotation.gtf.gz") as gtf:
        for t in range(transcripts):
            if kind == "branchy":
                sequence = "".join(rng.choice(exons) for _ in range(rng.randint(4, 12)))
            else:
                sequence = "".join(rng.choice("ACGT") for _ in range(40))
            name = f"T{t:08d}"
            fasta.write(f">{name}\n{sequence}\n")
            gtf.write(f'chrS\tsynthetic\ttranscript\t1\t{len(sequence)}\t.\t+\t.\tgene_id "G{t // 3:08d}"; '
                      f'transcript_id "{name}"; gene_name "S{t // 3}"; gene_type "protein_coding"; '
                      f'transcript_type "protein_coding";\n')


def reference_runs(binary, human_dir):
    source_digests = {}
    if human_dir:
        cdna = human_dir / "gencode.v48.transcripts.fa.gz"
        gtf = human_dir / "gencode.v48.annotation.gtf.gz"
        for source, expected in (
            (cdna, "2eba5229ac297477577af52cd1e6ac7d9e353c741abfa5a8757d9af24331367f"),
            (gtf, "37a298c2b57e41988cfe12667134106523c69c24a1807347679d19e88aa1f4a9"),
        ):
            actual = digest_file(source, sha256())
            if actual != expected:
                raise ValueError(f"GENCODE 48 SHA-256 differs for {source}")
            source_digests[source.name] = actual
        cases = [("gencode-human-v48", cdna, gtf)]
    else:
        datasets = runner.ROOT / "bench" / ".cache" / "datasets"
        stress_transcriptome("branchy", datasets / "branchy", 150_000)
        stress_transcriptome("tiny", datasets / "tiny", 1_500_000)
        cases = [(name, datasets / name / "transcripts.fa.gz", datasets / name / "annotation.gtf.gz")
                 for name in ("micro", "matrix-ci", "matrix", "branchy", "tiny")]
    verified = {}
    memory_mb = 24 * 1024 if human_dir else 400000
    for threads, (name, cdna, gtf) in product((1, 8), cases):
        if not cdna.exists():
            print(f"skipping {name}: dataset not generated (bench/run.py --dataset {name})")
            continue
        with tempfile.TemporaryDirectory() as work:
            project = Path(work) / "project"
            command = [binary, "--root", project]
            runner.run([*command, "init"])
            config = project / "rnaa.toml"
            settings = config.read_text()
            for label, path in [("custom_cdna", cdna), ("custom_gtf", gtf), ("pool_root", project / "resources")]:
                value = json.dumps(str(path), ensure_ascii=False)
                settings = re.sub(rf'^{label} = .*$', lambda _: f"{label} = {value}", settings,
                                  flags=re.MULTILINE)
            settings = re.sub(r"^memory_mb = \d+", f"memory_mb = {memory_mb}", settings, flags=re.MULTILINE)
            settings = re.sub(r"^index_threads = \d+", f"index_threads = {threads}", settings, flags=re.MULTILINE)
            config.write_text(settings)
            _, wall, peak = measure([*command, "refs", "prepare"])
            manifest_path, = project.glob(".rnaa_generations/*/payload/manifests/refs/*.json")
            manifest = json.loads(manifest_path.read_text())
            params = manifest["parameters"]
            reservation = params["resource_execution"]["build_reservation"]["requested"]["memory_bytes"]
            estimate = params["resource_execution"]["estimate"]
            index, = project.glob(".rnaa_generations/*/payload/refs/*/kallisto.index")
            if params["index_threads"] != threads or index.stat().st_size > estimate["index_bytes"]:
                raise ValueError(f"{name} build differs from its admitted thread count or output size")
            extra = {"index_estimate_bytes": estimate["index_bytes"], "index_bytes": index.stat().st_size,
                     "kmer_positions": estimate["fasta"]["kmer_positions"],
                     "unique_kmers_upper": estimate["fasta"]["unique_kmers_upper"],
                     "transcripts": estimate["fasta"]["transcripts"], "wall_seconds": wall}
            if human_dir:
                payload = {Path(file["path"]).name: file["checksum"] for file in manifest["output_artifacts"]}
                if set(payload) != {"transcriptome.fa.gz", "annotations.gtf.gz", "kallisto.index",
                                    "tx2gene.tsv", "gene_annotation.tsv"} or len(manifest["output_artifacts"]) != 5:
                    raise ValueError(f"{name} reference manifest has an incomplete payload inventory")
                for file in manifest["output_artifacts"]:
                    actual = digest_file(Path(file["path"]), sha256())
                    if actual != file["checksum"]:
                        raise ValueError(f"published digest differs for {file['path']}")
                science = {"request_sha256": params["request_sha256"], "output_sha256": payload}
                if verified and verified != science:
                    raise ValueError(f"{name} reference changed with the index thread count")
                verified = science
                extra.update(science, input_sha256=source_digests, pool_memory_mb=memory_mb)
            yield f"refs {name} t{threads}", reservation, peak, extra


def shared_reference_runs(binary, quick):
    cases = [(20_000, 1), (80_000, 4)]
    if not quick:
        cases.append((320_000, 8))
    roles = {"transcriptome.fa.gz", "annotations.gtf.gz", "kallisto.index",
             "tx2gene.tsv", "gene_annotation.tsv"}
    phases = ("planning_setup", "fasta_plan", "gtf_plan", "build", "publication")
    for transcripts, threads in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-shared-ref-") as work:
            root = Path(work).resolve()
            inputs = root / "inputs"
            stress_transcriptome("tiny", inputs, transcripts)
            fasta = inputs / "transcripts.fa.gz"
            gtf = inputs / "annotation.gtf.gz"
            stable = None
            for shared in (None, root / "shared"):
                project = root / ("shared-project" if shared else "local-project")
                command = [binary, "--root", project]
                runner.run([*command, "init"])
                pool = project / "resources" / "reservations.sqlite"
                settings = {
                    "custom_cdna": json.dumps(str(fasta)), "custom_gtf": json.dumps(str(gtf)),
                    "pool_root": json.dumps(str(pool.parent)), "cpu_threads": str(threads),
                    "index_threads": str(threads), "memory_mb": "4096", "disk_headroom_mb": "64",
                }
                if shared:
                    settings["shared_root"] = json.dumps(str(shared))
                rewrite_settings(project / "rnaa.toml", settings)
                instrument_memory(pool)
                # The build owner keeps a zero-CPU control frame during publication.
                samplers = [ReservationRss(pool, f"refs.{phase}", active_cpu=(phase == "build") or None)
                            for phase in phases]
                log = project / "calibration.log"
                _, seconds, peak = measure_project(binary, project, ["refs", "prepare"], samplers, log=log)
                claims = reservation_peaks(pool)
                if "refs.source_verify" in claims:
                    raise RuntimeError("local reference calibration used remote source verification")
                trace = log.read_text()
                release_order = [phase for phase, _, _ in reservation_release_readings(trace)
                                 if phase in ("refs.publication", "refs.build")]
                if release_order != ["refs.publication", "refs.build"]:
                    raise RuntimeError(f"reference work outlived retained build memory: {release_order}")
                releases = record_release_samples(trace, claims, samplers, {"refs.planning_setup": 1})
                manifest_path, = project.glob(".rnaa_generations/*/payload/manifests/refs/*.json")
                manifest = json.loads(manifest_path.read_text())
                params = manifest["parameters"]
                files = manifest["output_artifacts"]
                expected = {Path(file["path"]).name: (file["bytes"], file["checksum"]) for file in files}
                if (expected.keys() != roles or len(files) != len(roles)
                        or params["index_threads"] != threads
                        or params["resource_execution"]["estimate"]["fasta"]["transcripts"] != transcripts):
                    raise RuntimeError("reference calibration did not produce the expected reference")
                verify_published_files(project, "kind GLOB 'REFERENCE_*'", expected, shared, "reference")
                science = {"request_sha256": params["request_sha256"],
                           "payload_sha256": {name: digest for name, (_, digest) in expected.items()}}
                if stable is not None and science != stable:
                    raise RuntimeError("shared reference publication changed the scientific payloads")
                stable = science
                kind = "shared" if shared else "local"
                details = {"transcripts": transcripts, "threads": threads, "shared": bool(shared),
                           "seconds": round(seconds, 3), "phase_max_admitted_bytes": claims,
                           "release_rss_samples": releases,
                           "process_peak_bytes": peak, **science}
                observed = (f"refs {kind} {transcripts} t{threads}", max(claims.values()), peak, details)
                yield from sampled_memory_runs(observed, samplers)


def reference_source_runs(probe, quick):
    phase = "refs.source_verify"
    block = (b"ACGT" * 31 + b"ACG\n") * 8192
    for mib in ((8,) if quick else (8, 32, 96)):
        with tempfile.TemporaryDirectory(prefix="rnaa-reference-source-") as work:
            root = Path(work).resolve()
            source = root / "reference.fa"
            with source.open("wb") as stream:
                stream.write(b">calibration\n")
                for _ in range(mib):
                    stream.write(block)
            size = source.stat().st_size
            publisher = digest_file(source, md5())
            expected = digest_file(source, sha256())
            pool = root / "pool" / "reservations.sqlite"
            instrument_memory(pool)
            samplers = [ReservationRss(pool, phase, interval=0.0005)]
            result, wall, peak = measure([
                "env", f"RNAA_CALIBRATION_ROOT={root}", f"RNAA_CALIBRATION_MD5={publisher}",
                probe, "--ignored", "--exact", "refs::source::tests::calibrate_cached_reference_source",
                "--nocapture",
            ], samplers)
            [resolution] = [line.removeprefix("reference source ") for line in result.stdout.splitlines()
                            if line.startswith("reference source ")]
            witness = json.loads(resolution)
            claims = reservation_peaks(pool)
            if (claims.keys() != {phase} or witness["kind"] != "REFERENCE_CDNA"
                    or witness["bytes"] != size or witness["checksum"] != expected):
                raise RuntimeError(f"reference source calibration observed an unexpected claim or input: {claims}")
            details = {"source_bytes": size, "publisher_md5": publisher, "source_sha256": expected,
                       "phase_max_admitted_bytes": claims, "seconds": round(wall, 3)}
            observed = f"cached reference {mib} MiB", claims[phase], peak, details
            yield from sampled_memory_runs(observed, samplers)


def archive_lookup_runs(probe, quick):
    ignored_counts = [500_000] if quick else [16_000, 128_000, 500_000]
    location_counts = [86_000] if quick else [86_000, 2_000, 24_000]
    cases = [("ordinary", 0, 0)]
    cases.extend(("ignored numbers", count, 0) for count in ignored_counts)
    cases.extend(("dense locations", 0, count) for count in location_counts)
    for name, ignored, locations in cases:
        archive = {"accession": "SRR1", "type": "sra", "name": "SRR1", "size": 123,
                   "md5": "d2c228a8b87c39dbc14a4a8840a23454",
                   "locations": [{"link": "https://archive.example/SRR1"}] +
                                [{"link": ""}] * locations}
        descriptor = {"version": "2", "result": [{"bundle": "SRR1", "status": 200,
                                                 "files": [archive]}]}
        if ignored:
            descriptor["ignored"] = [0] * ignored
        payload = json.dumps(descriptor, separators=(",", ":")).encode()
        with tempfile.TemporaryDirectory(prefix="rnaa-archive-lookup-") as work:
            root = Path(work).resolve()
            origin = root / "origin"
            origin.mkdir()
            (origin / "descriptor.json").write_bytes(payload)
            pool = root / "pool" / "reservations.sqlite"
            instrument_memory(pool)
            with loopback_origin(origin) as base_url:
                endpoint = f"{base_url}/descriptor.json"
                _, wall, peak = measure([
                    "env", f"RNAA_CALIBRATION_ROOT={root}", f"RNAA_CALIBRATION_ENDPOINT={endpoint}",
                    probe, "--ignored", "--exact", "resolver::sra::tests::calibrate_archive_lookup",
                ])
            claims = reservation_peaks(pool)
            phase = "resolve.sra-source.archive-lookup"
            if claims.keys() != {phase}:
                raise RuntimeError(f"archive lookup calibration missed its admission: {claims}")
            yield f"archive lookup {name} {ignored + locations}", claims[phase], peak, {
                "response_bytes": len(payload), "response_sha256": sha256(payload).hexdigest(),
                "ignored_numbers": ignored, "extra_locations": locations,
                "phase_max_admitted_bytes": claims, "seconds": round(wall, 3),
            }
