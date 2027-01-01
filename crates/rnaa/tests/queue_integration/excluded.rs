//! Runs whose reads are of no use.
use super::*;

#[test]
fn a_run_that_trimming_excludes_is_recorded_once() {
    let fixture = Fixture::with_reads(4, |transcripts, run| {
        let reads = String::from_utf8(reads(transcripts, run)).unwrap();
        if run > 0 {
            return reads.into_bytes();
        }
        // One read of five cannot be used.
        let lines = reads.lines().enumerate().map(|(at, line)| match at % 20 {
            1 => format!("{}{}{}", &line[..40], "N".repeat(10), &line[50..]),
            _ => line.to_owned(),
        });
        (lines.collect::<Vec<_>>().join("\n") + "\n").into_bytes()
    });
    let bad = RUNS[0];
    let text = finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert!(text.contains("worker_failed\t0"), "{text}");
    assert!(text.contains("worker_excluded\t1"), "{text}");

    let status = fixture.status();
    assert_eq!(status["done"], 3, "{status}\n{}", fixture.logs());
    assert_eq!(status["failed_by_class"]["excluded_by_quality"], 1);
    let attempts = serde_json::json!({"done": 3, "excluded_by_quality": 1});
    assert_eq!(status["attempts"], attempts);
    // The name is one that older workers know, and they leave the run alone.
    let name = format!("{bad}.1.needs_setting.json");
    let records = fixture.records(".json");
    let own: Vec<_> = records
        .iter()
        .filter(|name| name.starts_with(bad))
        .collect();
    assert_eq!(own, [&name]);
    let record: Value = read_json(fixture.queue.join("records").join(name));
    assert_eq!(record["outcome"], "excluded_by_quality");
    assert_eq!(record["needs"], "quant.qc_gate");
    let reason = record["reason"].as_str().unwrap();
    assert!(
        reason.starts_with("too_many_n_rate 0.2000 > 0.1000. Of 6000"),
        "{reason}"
    );

    // Nobody takes it again, unless it is named.
    let retry = |runs: &[&str]| {
        let arguments = [&["queue", "retry", fixture.queue()], runs].concat();
        let output = checked_output(fixture.root.path(), &arguments);
        String::from_utf8(output.stdout).unwrap()
    };
    assert!(retry(&[]).contains("put_back\t0"));
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert_eq!(fixture.records(".json").len(), 4);
    let settings = fixture.queue.join("rnaa.toml");
    let text = fs::read_to_string(&settings).unwrap();
    let changed = text.replace("max_too_many_n_rate = 0.1", "max_too_many_n_rate = 0.3");
    assert_ne!(text, changed);
    fs::write(&settings, changed).unwrap();
    assert!(retry(&[bad]).contains("put_back\t1"));
    finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    let status = fixture.status();
    assert_eq!(status["done"], 4, "{status}\n{}", fixture.logs());
    assert_eq!(status["failed"], 0);
}

#[test]
fn a_run_with_a_barcode_for_a_mate_is_excluded_before_it_is_decoded() {
    use rsra::fixture::{Read, archive};
    let pairs = |transcripts: &[String], length: usize| {
        let spot = |spot: usize| {
            let transcript = &transcripts[spot % transcripts.len()];
            let quality = "I".repeat(75);
            vec![
                Read::new(&transcript[..75], &quality),
                Read::new(&transcript[200..200 + length], &quality[..length]),
            ]
        };
        archive(&(0..3000).map(spot).collect::<Vec<_>>())
    };
    let fixture = Fixture::with_reads(2, |transcripts, run| pairs(transcripts, [8, 75][run]));
    let text = finish(fixture.work(&[]).spawn().unwrap(), &fixture);
    assert!(text.contains("worker_excluded\t1"), "{text}");
    let status = fixture.status();
    let attempts = serde_json::json!({"done": 1, "excluded_by_quality": 1});
    assert_eq!(status["attempts"], attempts, "{}", fixture.logs());
    let name = format!("{}.1.needs_setting.json", RUNS[0]);
    let record: Value = read_json(fixture.queue.join("records").join(name));
    assert_eq!(record["outcome"], "excluded_by_quality");
    assert_eq!(record["stage"], "extract");
    let reason = record["reason"].as_str().unwrap();
    for part in [
        "pass_rate at most 0.0000 < 0.6000",
        "mate 2 has 8",
        "usually a barcode",
    ] {
        assert!(reason.contains(part), "{reason}");
    }
}
