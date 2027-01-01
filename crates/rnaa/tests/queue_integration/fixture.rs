//! A project with runs on a local server, and its queue.
use super::*;

pub(super) const RUNS: [&str; 5] = [
    "SRR9000001",
    "SRR9000002",
    "SRR9000003",
    "SRR9000004",
    "SRR9000005",
];

pub(super) fn run_name(index: usize) -> String {
    format!("SRR90000{:02}", index + 1)
}

pub(super) fn origin(run: &str) -> String {
    format!("/{run}.fastq")
}

pub(super) struct Fixture {
    pub(super) root: tempfile::TempDir,
    pub(super) server: Server,
    pub(super) queue: PathBuf,
}

pub(super) fn reads(transcripts: &[String], run: usize) -> Vec<u8> {
    let mut text = String::new();
    let mut state = run as u64 + 1;
    for index in 0..6000 {
        // Uneven, and different in each run, so that dispersions can be estimated.
        let mut random = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as usize % transcripts.len()
        };
        let transcript = &transcripts[random().min(random())];
        let start = (index * 37) % (transcript.len() - 90);
        let read = &transcript[start..start + 90];
        writeln!(text, "@r{index}\n{read}\n+\n{}", "I".repeat(90)).unwrap();
    }
    text.into_bytes()
}

impl Fixture {
    /// A project whose runs are resolved, and none of them downloaded.
    pub(super) fn new() -> Self {
        Self::with_runs(RUNS.len())
    }

    pub(super) fn with_runs(count: usize) -> Self {
        Self::with_reads(count, reads)
    }

    /// An archive in place of FASTQ text has pairs.
    pub(super) fn with_reads(count: usize, reads: impl Fn(&[String], usize) -> Vec<u8>) -> Self {
        let root = tempfile::tempdir().unwrap();
        let project = root.path().join("project");
        let server = Server::new();
        let (paths, db) = TestProject::new(&project).parts();
        let mut state = 71;
        let transcripts: Vec<_> = (0..200)
            .map(|_| fixture_sequence(700, &mut state))
            .collect();
        configure_project(&paths, &db, |config| {
            let (mut fasta, mut gtf) = (String::new(), String::new());
            for (index, sequence) in transcripts.iter().enumerate() {
                writeln!(fasta, ">tx{index}\n{sequence}").unwrap();
                writeln!(gtf, "chr1\tx\ttranscript\t1\t700\t.\t+\t.\tgene_id \"G{}\"; transcript_id \"tx{index}\";", index / 2).unwrap();
            }
            write_reference_sources(&project, config, &fasta, &gtf);
            config.resources.pool_root = root.path().join("pool").display().to_string();
            config.resources.disk_headroom_mb = 64;
            config.resources.cpu_threads = 2;
            config.download.retries = 0;
            config.quant.preprocess = true;
            config.deseq2.design = "~ condition".into();
        });
        let names: Vec<_> = (0..count).map(run_name).collect();
        let mut arguments = vec!["add"];
        arguments.extend(names.iter().map(String::as_str));
        success(&project, &arguments);
        let runs: Vec<_> = names
            .iter()
            .enumerate()
            .map(|(index, run)| {
                let path = origin(run);
                let reads = reads(&transcripts, index);
                let archive = reads.starts_with(b"NCBI");
                server.origin(&path, reads, Some("\"v1\""), 200);
                let name = format!("{run}.{}", if archive { "sra" } else { "fastq" });
                let mut file = server.remote(&project, &path, &name, true);
                let mut record = RunRecord {
                    metadata: [("condition".into(), ["A", "B"][index % 2].into())].into(),
                    ..run_record(db.project_id(), "SRP900000", run, RunState::Resolved)
                };
                if archive {
                    file.kind = RemoteFileKind::Sra;
                    record.library_layout = LibraryLayout::Paired;
                }
                record.remote_files = vec![file];
                record
            })
            .collect();
        let known = root.path().join("known.json");
        fs::write(&known, serde_json::to_vec(&runs).unwrap()).unwrap();
        success(&project, &["resolve", "--known", known.to_str().unwrap()]);
        success(&project, &["refs", "prepare"]);
        let queue = root.path().join("queue");
        let fixture = Self {
            root,
            server,
            queue,
        };
        success(&project, &["queue", "create", fixture.queue()]);
        fixture
    }

    pub(super) fn queue(&self) -> &str {
        self.queue.to_str().unwrap()
    }

    pub(super) fn project(&self) -> PathBuf {
        self.root.path().join("project")
    }

    pub(super) fn work(&self, options: &[&str]) -> Command {
        let mut command = Command::new(env!("CARGO_BIN_EXE_rnaa"));
        command
            .args(["queue", "work", self.queue()])
            .args(["--cpu-threads", "2", "--disk", "8"])
            .args(options)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        if !options.contains(&"--memory") {
            command.args(["--memory", "4"]);
        }
        for name in ["SLURM_JOB_ID", "SLURM_JOB_END_TIME"] {
            command.env_remove(name);
        }
        if !options.contains(&"--local") {
            let local = self.root.path().join("local");
            command.args(["--keep-free", "0.5", "--local"]).arg(local);
        }
        command
    }

    pub(super) fn status(&self) -> Value {
        let output = checked_output(
            self.root.path(),
            &["queue", "status", self.queue(), "--json"],
        );
        serde_json::from_slice(&output.stdout).unwrap()
    }

    pub(super) fn records(&self, ending: &str) -> Vec<String> {
        let mut names: Vec<_> = fs::read_dir(self.queue.join("records"))
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .filter(|name| name.ends_with(ending))
            .collect();
        names.sort();
        names
    }

    /// Counted runs in the order in which they were taken.
    pub(super) fn claimed(&self) -> Vec<String> {
        let records = self.records(".done.json");
        let records = records.iter().map(|name| {
            let record: Value = read_json(self.queue.join("records").join(name));
            let text = |field: &str| record[field].as_str().unwrap().to_owned();
            (text("claimed_at"), text("run"))
        });
        let mut claims: Vec<_> = records.collect();
        claims.sort();
        claims.into_iter().map(|(_, run)| run).collect()
    }

    pub(super) fn logs(&self) -> String {
        let mut text = String::new();
        for entry in fs::read_dir(self.queue.join("logs")).unwrap() {
            text += &fs::read_to_string(entry.unwrap().path()).unwrap();
        }
        text
    }
}

#[track_caller]
pub(super) fn finish(child: std::process::Child, fixture: &Fixture) -> String {
    let output = child.wait_with_output().unwrap();
    let text = String::from_utf8_lossy(&output.stdout).into_owned();
    assert!(
        output.status.success(),
        "{text}\n{}\n{}",
        String::from_utf8_lossy(&output.stderr),
        fixture.logs()
    );
    text
}
