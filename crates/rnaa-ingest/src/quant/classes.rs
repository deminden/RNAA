//! Reads of a run by the set of transcripts that they fit, its equivalence classes.
//! They take a few megabytes and are all that bootstrap samples need of the reads.
use super::{bootstraps, *};
use kallistors::{
    classes::{
        ClassCounts, ClassFile, Fragments, Keep, Merger, Reference, SampleInfo, StrandCounts,
    },
    ec::EcList,
    pseudoalign::{BifrostIndex, OrientationCounts, StrandSpecific},
    quant::{EcCountsInput, QuantOptions},
};
use rnaa_formats::bootstrap_h5::BootstrapSummary;
use rnaa_storage::config::QuantConfig;
use std::io::Write;

fn engine(error: kallistors::Error) -> anyhow::Error {
    anyhow::anyhow!("the file of classes failed: {error}")
}

/// Drop empty classes and order the others as the file does. Samples drawn from
/// classes in another order have other random numbers.
pub(super) fn sorted(input: EcCountsInput) -> EcCountsInput {
    let mut pairs: Vec<_> = input
        .ec_list
        .classes
        .into_iter()
        .zip(input.counts)
        .filter(|(_, count)| *count > 0)
        .collect();
    pairs.sort_unstable_by(|(left, _), (right, _)| left.cmp(right));
    let (classes, counts) = pairs.into_iter().unzip();
    EcCountsInput {
        ec_list: EcList { classes },
        counts,
    }
}

/// The classes of a run that was just mapped.
pub(super) struct Mapped(ClassCounts);

/// Names and lengths of the transcripts that classes refer to by number, by which a file
/// of another index is told.
pub struct Transcripts {
    pub names: Vec<String>,
    pub lengths: Vec<u32>,
    pub k: u32,
    pub index_version: u64,
}

impl From<Transcripts> for Reference {
    fn from(transcripts: Transcripts) -> Self {
        Self {
            names: transcripts.names,
            lengths: transcripts.lengths,
            k: transcripts.k,
            index_version: transcripts.index_version,
        }
    }
}

pub(super) struct Info<'a> {
    pub run: &'a str,
    pub processed: u64,
    pub strand: Option<StrandSpecific>,
    pub fragments: Fragments,
    pub config: &'a QuantConfig,
    pub start_time: &'a str,
}

const SEED: &str = "bootstrap_seed";

impl Mapped {
    /// `orientations` are there if the run was counted in both.
    pub fn new(input: EcCountsInput, orientations: Option<OrientationCounts>) -> Self {
        let EcCountsInput {
            ec_list: EcList { mut classes },
            mut counts,
        } = input;
        let strands = orientations.map(|sides| {
            // Those without reads after the run's own filter.
            classes.extend(sides.extra_classes);
            counts.resize(classes.len(), 0);
            StrandCounts {
                unstranded: sides.unstranded,
                forward: sides.forward,
                reverse: sides.reverse,
            }
        });
        Self(ClassCounts {
            classes,
            counts,
            strands,
        })
    }

    /// For samples that are the same as those from the file.
    pub fn into_input(self) -> EcCountsInput {
        sorted(EcCountsInput {
            ec_list: EcList {
                classes: self.0.classes,
            },
            counts: self.0.counts,
        })
    }

    pub fn write(
        &self,
        output: &mut dyn Write,
        directory: &Path,
        index: &BifrostIndex,
        info: Info<'_>,
    ) -> Result<()> {
        let reference = Reference::from(Transcripts {
            names: index.transcript_names.clone(),
            lengths: index.transcript_lengths.clone(),
            k: index.k as u32,
            index_version: index.index_version,
        });
        let seed = bootstraps::seed_for(info.config.bootstrap_seed, info.run);
        let mut notes = vec![
            (
                "version",
                format!("kallistors {}", rnaa_storage::engines::KALLISTORS),
            ),
            ("call", format!("rnaa quant {}", info.run)),
            ("start_time", info.start_time.to_owned()),
            ("rnaa_version", env!("CARGO_PKG_VERSION").to_owned()),
            (SEED, seed.to_string()),
        ];
        if let Fragments::Observed(lengths) = &info.fragments {
            let samples: u64 = lengths.iter().map(|&count| u64::from(count)).sum();
            let threads = info.config.sampling_threads();
            notes.push(("fragment_length_samples", samples.to_string()));
            notes.push(("fragment_length_threads", threads.to_string()));
        }
        let info = SampleInfo {
            name: info.run.into(),
            reads_processed: info.processed,
            strand: info.strand,
            fragments: info.fragments,
            notes: notes
                .into_iter()
                .map(|(name, value)| (name.to_owned(), value))
                .collect(),
        };
        let staged = tempfile::NamedTempFile::new_in(directory)?;
        Merger::write_sample(staged.path(), &reference, None, info, &self.0).map_err(engine)?;
        std::io::copy(&mut fs::File::open(staged.path())?, output)?;
        Ok(())
    }
}

/// The classes of one run from its file.
pub struct RunClasses {
    input: EcCountsInput,
    /// The seed that the project had when it counted the run.
    pub seed: Option<u64>,
}

impl RunClasses {
    /// Read the file at `path`, which must be of `run` and of the index of `transcripts`.
    pub fn read(path: &Path, run: &str, transcripts: Transcripts) -> Result<Self> {
        let read = || -> Result<Self> {
            let file = ClassFile::open(path).map_err(engine)?;
            file.check_reference(&transcripts.into()).map_err(engine)?;
            let names: Vec<_> = file.sample_names().collect();
            anyhow::ensure!(names == [run], "it is of {}", names.join(", "));
            let (info, stored) = file.sample(run, None).map_err(engine)?;
            let mut notes = info.notes.iter();
            let seed = notes.find(|(name, _)| name == SEED);
            Ok(Self {
                seed: seed.and_then(|(_, seed)| seed.parse().ok()),
                input: sorted(EcCountsInput {
                    ec_list: EcList {
                        classes: stored.classes,
                    },
                    counts: stored.counts,
                }),
            })
        };
        read().with_context(|| format!("the classes of {run} in {} cannot be used", path.display()))
    }

    /// Memory for drawing samples from these classes. The second value says whether all
    /// samples are wanted, or only their mean and spread.
    pub fn draw_bytes(path: &Path, samples: (u32, bool)) -> Result<u64> {
        let file = ClassFile::open(path).map_err(engine)?;
        let classes = file.own_classes() as u128;
        let transcripts = file.transcripts() as u128;
        let bytes = bootstraps::memory_bytes(samples, transcripts, classes)
            // The lists of the classes compress very well.
            + 64 * classes
            + 32 * u128::from(path.metadata()?.len());
        Ok(bytes.try_into()?)
    }

    fn source<'a>(&'a self, seed: u64, effective_lengths: &'a [f64]) -> bootstraps::Source<'a> {
        bootstraps::Source {
            input: &self.input,
            effective_lengths,
            options: QuantOptions::default(),
            seed,
        }
    }

    /// Bootstrap samples, the same as if they had been drawn with the counts.
    /// `effective_lengths` are those of the run's abundance file.
    pub fn draw(
        &self,
        (samples, seed): (u32, u64),
        effective_lengths: &[f64],
        threads: usize,
    ) -> Result<Vec<Vec<f64>>> {
        self.source(seed, effective_lengths).all(samples, threads)
    }

    /// The mean and spread of samples that were drawn with `seed`.
    pub fn summary_of(samples: &[Vec<f64>], seed: u64) -> Result<BootstrapSummary> {
        bootstraps::summary_of(samples, seed)
    }

    /// Their mean and spread.
    pub fn summary(
        &self,
        (samples, seed): (u32, u64),
        effective_lengths: &[f64],
        threads: usize,
        fence: &Fence<'_>,
    ) -> Result<BootstrapSummary> {
        let source = self.source(seed, effective_lengths);
        source.summary(samples, threads, fence)
    }
}

/// The seed in the notes of a file of classes, without reading the classes.
pub fn kept_seed(path: &Path, run: &str) -> Result<Option<u64>> {
    let file = ClassFile::open(path).map_err(engine)?;
    let info = file.info(run).map_err(engine)?;
    let seed = info.notes.iter().find(|(name, _)| name == SEED);
    Ok(seed.and_then(|(_, seed)| seed.parse().ok()))
}

/// The seed of one run in a project with this `quant.bootstrap_seed`.
pub fn run_seed(seed: u64, run: &str) -> u64 {
    bootstraps::seed_for(seed, run)
}

/// Put the classes of many runs into one file, which kallistors reads. Sets of
/// transcripts that runs share are in it once.
pub fn merge<'a>(
    target: &Path,
    index: &Path,
    files: impl IntoIterator<Item = &'a Path> + Send,
    threads: usize,
    fence: &Fence<'_>,
) -> Result<()> {
    let reference = Reference::from_index(index).map_err(engine)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()?;
    pool.install(|| {
        let mut merger = Merger::create(target, &reference, None, Keep::Samples).map_err(engine)?;
        for path in files {
            fence.poll()?;
            let file = ClassFile::open(path).map_err(engine)?;
            merger
                .add_file(&file, None, None)
                .map_err(engine)
                .with_context(|| format!("cannot add {}", path.display()))?;
        }
        merger.finish().map_err(engine).map(drop)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn transcripts(names: &[&str]) -> Transcripts {
        Transcripts {
            names: names.iter().map(|name| (*name).to_owned()).collect(),
            lengths: vec![900; names.len()],
            k: 31,
            index_version: 13,
        }
    }

    #[test]
    fn only_the_classes_of_the_run_and_its_index_are_used() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("classes.kec");
        let counts = ClassCounts {
            classes: vec![vec![1, 2], vec![0], vec![0, 1]],
            counts: vec![5, 7, 0],
            strands: None,
        };
        let info = SampleInfo {
            name: "RUN1".into(),
            reads_processed: 12,
            strand: None,
            fragments: Fragments::Given {
                mean: 200.0,
                sd: 20.0,
            },
            notes: vec![(SEED.into(), "9".into())],
        };
        let index = ["a", "b", "c"];
        let reference = transcripts(&index).into();
        Merger::write_sample(&path, &reference, None, info, &counts).map_err(engine)?;
        let read = |run, names| RunClasses::read(&path, run, transcripts(names));
        let classes = read("RUN1", &index)?;
        assert_eq!(classes.seed, Some(9));
        // In the order of the file, without the empty one.
        assert_eq!(classes.input.ec_list.classes, [vec![0], vec![1, 2]]);
        assert_eq!(classes.input.counts, [7, 5]);

        let refused = |run, names, reason: &str| {
            let error = format!("{:#}", read(run, names).err().expect("refused"));
            assert!(error.contains(run) && error.contains(reason), "{error}");
        };
        refused("RUN2", &index, "it is of RUN1");
        refused("RUN1", &["a", "c", "b"], "another index");
        let bytes = fs::read(&path)?;
        for damaged in [&bytes[..bytes.len() / 2], b""] {
            fs::write(&path, damaged)?;
            refused("RUN1", &index, "");
        }
        Ok(())
    }
}
