//! Runs whose reads are too short for trimming, and what to say about them.
use rnaa_storage::ProjectConfig;

/// fasterp drops a read with fewer bases, and with it its mate.
pub const LEAST_LENGTH: u32 = 15;
/// The setting with the limits of trimming.
pub const GATE: &str = "quant.qc_gate";

/// The environment variable with which a worker of a queue asks to refuse such runs before
/// they are decoded. Its record then says that trimming excludes them. A project decodes
/// and trims them, as its table of excluded runs comes from the reports of trimming.
pub const REFUSE_EARLY: &str = "RNAA_REFUSE_SHORT_READS";

/// The limit for a run that is to be refused early, if any.
pub fn least_pass_rate(config: &ProjectConfig) -> Option<f64> {
    std::env::var_os(REFUSE_EARLY)
        .and(config.quant.qc_gate.min_pass_rate)
        .filter(|_| config.quant.preprocess)
}

/// Name the likely library if one of two mates, given by their mean lengths, is only a tag.
pub fn short_mate_advice([first, second]: [f64; 2]) -> Option<String> {
    let (long, short, mate) = if first < second {
        (second, first, 2)
    } else {
        (first, second, 1)
    };
    (short <= 32.0 && long >= 2.0 * short).then(|| {
        format!(
            "mate 1 has {first:.0} bases on average and mate 2 has {second:.0}. A mate this short is usually a barcode or a UMI, as in single-cell and tag libraries, and not a part of the transcript. Leave the run out with `rnaa remove`, or, if the cells may be counted together, add the file of mate {mate} alone with `rnaa add --fastq FILE --run NAME`"
        )
    })
}
