//! Speeds from the recorded events of a project.
use super::*;
use crate::analysis::{CORR_EVENTS, DE_EVENTS};
use chrono::{DateTime, Utc};
use rnaa_storage::model::{EventRecord, RunRecord};
use rnaa_storage::state::RunState;
use std::collections::{BTreeMap, BTreeSet};

/// Bytes of the downloads that ended after this time.
pub(super) fn finished_since(events: &[EventRecord], time: DateTime<Utc>) -> u64 {
    events
        .iter()
        .filter(|event| event.stage == "download" && event.message == "download verified")
        .filter(|event| event_time(event).is_some_and(|end| end >= time))
        .map(|event| download_bytes(event) as u64)
        .sum()
}

#[derive(Default)]
pub(super) struct EventWindow {
    first_started: Option<DateTime<Utc>>,
    pub(super) last_started: Option<DateTime<Utc>>,
    pub(super) last_completed: Option<DateTime<Utc>>,
    completed: u64,
    completed_bytes: f64,
}

impl EventWindow {
    fn observe(&mut self, started: bool, time: Option<DateTime<Utc>>, bytes: f64) {
        if started {
            self.first_started = self.first_started.into_iter().chain(time).min();
            self.last_started = self.last_started.max(time);
        } else {
            self.last_completed = self.last_completed.max(time);
            self.completed += 1;
            self.completed_bytes += bytes;
        }
    }

    /// Nothing until the window is long enough for an estimate.
    pub(super) fn bytes_per_second(&self) -> f64 {
        self.elapsed()
            .filter(|seconds| *seconds >= MEANINGFUL_SECONDS)
            .map_or(0.0, |seconds| self.completed_bytes / seconds)
    }

    fn elapsed(&self) -> Option<f64> {
        elapsed_seconds(self.first_started?, self.last_completed?).filter(|seconds| *seconds > 0.0)
    }

    pub(super) fn rate(&self) -> f64 {
        self.elapsed()
            .map_or(0.0, |seconds| self.completed as f64 / seconds)
    }
}

#[derive(Default)]
pub(super) struct EventHistory {
    pub(super) preprocess: EventWindow,
    pub(super) quant: EventWindow,
    pub(super) de: EventWindow,
    pub(super) corr: EventWindow,
    pub(super) download_bps: f64,
}

impl EventHistory {
    /// Summarize the stages within the original event window.
    pub(super) fn observe(
        runs: &[RunRecord],
        events: &[EventRecord],
        sizes: &BTreeMap<String, f64>,
    ) -> Self {
        let active: BTreeSet<_> = runs.iter().map(|run| run.run_accession.as_str()).collect();
        let mut history = Self::default();
        let mut attempts = BTreeMap::<_, [Option<_>; 2]>::new();
        for event in events {
            let run = event.run_accession.as_deref();
            let (window, labels) = match event.stage.as_str() {
                "download" => {
                    if let Some((run, role)) = download_event(event, &active) {
                        // Keep the newest event for each role even if its timestamp is invalid.
                        attempts.entry(run).or_default()[role].get_or_insert(event);
                    }
                    continue;
                }
                "preprocess" => (
                    &mut history.preprocess,
                    ["preprocessing started", "preprocessing completed"],
                ),
                "quant" => (
                    &mut history.quant,
                    ["quantification started", "quantification completed"],
                ),
                "deseq2" => (&mut history.de, DE_EVENTS),
                "corr" => (&mut history.corr, CORR_EVENTS),
                _ => continue,
            };
            let Some(role) = labels.iter().position(|label| event.message == *label) else {
                continue;
            };
            let ingest = matches!(event.stage.as_str(), "preprocess" | "quant");
            if run.map_or(!ingest, |run| active.contains(run)) {
                let bytes = run.and_then(|run| sizes.get(run)).copied();
                window.observe(role == 0, event_time(event), bytes.unwrap_or(0.0));
            }
        }
        // Several runs arrive at the same time, so the speed of one is not the speed
        // of the project. Downloads that still go on count for that.
        let now = Utc::now();
        let arriving = runs
            .iter()
            .filter(|run| run.state == RunState::Downloading)
            .map(|run| run.run_accession.as_str())
            .collect::<BTreeSet<_>>();
        let parallel = mean_parallel(
            attempts
                .iter()
                .filter_map(|(run, [start, end])| {
                    let start = event_time((*start)?)?;
                    match end.and_then(event_time) {
                        Some(end) if end > start => Some((start, end)),
                        _ if arriving.contains(run) && now > start => Some((start, now)),
                        _ => None,
                    }
                })
                .collect(),
        );
        let (bytes, elapsed) = attempts
            .into_values()
            .filter_map(|[start, end]| {
                let end = end?;
                Some((
                    download_bytes(end),
                    elapsed_seconds(event_time(start?)?, event_time(end)?)?,
                ))
            })
            .filter(|(_, seconds)| *seconds > 0.0)
            .fold((0.0, 0.0), |(bytes, elapsed), (size, seconds)| {
                (bytes + size, elapsed + seconds)
            });
        history.download_bps = if bytes > 0.0 && elapsed > 0.0 {
            bytes / elapsed * parallel
        } else {
            // Use the full window only if a complete per-run estimate is unavailable.
            let mut window = EventWindow::default();
            let mut bytes = 0.0;
            for event in events {
                if let Some((_, role)) = download_event(event, &active) {
                    window.observe(role == 0, event_time(event), 0.0);
                    if role == 1 {
                        bytes += download_bytes(event);
                    }
                }
            }
            let completed = window.completed as f64;
            window
                .elapsed()
                .map_or(0.0, |seconds| (bytes / completed * completed) / seconds)
        };
        history
    }
}

/// How many of these periods overlap on average while there is at least one.
pub(super) fn mean_parallel(mut periods: Vec<(DateTime<Utc>, DateTime<Utc>)>) -> f64 {
    periods.sort_unstable();
    let (mut sum, mut covered) = (0.0, 0.0);
    let mut end = DateTime::<Utc>::MIN_UTC;
    for (from, to) in periods {
        sum += elapsed_seconds(from, to).unwrap_or(0.0);
        covered += elapsed_seconds(from.max(end), to).unwrap_or(0.0);
        end = end.max(to);
    }
    if covered > 0.0 { sum / covered } else { 1.0 }
}

pub(super) fn download_event<'a>(
    event: &'a EventRecord,
    active: &BTreeSet<&str>,
) -> Option<(&'a str, usize)> {
    if event.stage != "download" {
        return None;
    }
    let role = match event.message.as_str() {
        "download started" => 0,
        "download verified" => 1,
        _ => return None,
    };
    let run = event.run_accession.as_deref()?;
    active.contains(run).then_some((run, role))
}

pub(super) fn event_time(event: &EventRecord) -> Option<DateTime<Utc>> {
    DateTime::parse_from_rfc3339(&event.ts)
        .ok()
        .map(|value| value.with_timezone(&Utc))
}

pub(super) fn download_bytes(event: &EventRecord) -> f64 {
    event
        .context
        .get("bytes")
        .and_then(|value| value.as_f64())
        .unwrap_or_default()
}

pub(super) fn elapsed_seconds(start: DateTime<Utc>, done: DateTime<Utc>) -> Option<f64> {
    (done > start).then(|| (done - start).num_milliseconds() as f64 / 1000.0)
}
