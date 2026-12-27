//! Archives from FASTQ text whose names are `@archive.SPOT.READ`.
use rsra::fixture::{self, Read};
use std::path::Path;

/// Reads that the text lacks are empty and technical, as in real archives.
pub fn archive(text: &str, spots: usize) -> Vec<u8> {
    let lines: Vec<_> = text.lines().collect();
    let records: Vec<_> = lines
        .chunks(4)
        .map(|record| {
            let mut name = record[0].split('.').skip(1);
            let mut number = || name.next().unwrap().parse::<usize>().unwrap();
            (number(), number(), Read::new(record[1], record[3]))
        })
        .collect();
    let places = records.iter().map(|record| record.1 + 1).max().unwrap_or(1);
    let mut empty = Read::new("", "");
    empty.biological = false;
    let mut archive = vec![vec![empty; places]; spots];
    for (spot, place, read) in records {
        archive[spot - 1][place] = read;
    }
    fixture::archive(&archive)
}

/// Whether a directory has FASTQ files that are not trimmed.
pub fn plain_fastqs(directory: &Path) -> usize {
    std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            if path.is_dir() {
                plain_fastqs(&path)
            } else {
                usize::from(path.extension().is_some_and(|name| name == "fastq"))
            }
        })
        .sum()
}
