use super::*;
use crate::test_support::run_record;
use rnaa_storage::RunState;

fn read(length: u32) -> ReadShape {
    ReadShape {
        length,
        biological: true,
    }
}

const BARCODE: ReadShape = ReadShape {
    length: 8,
    biological: false,
};

fn survey(layout: LibraryLayout, skip: bool, spots: &[&[ReadShape]]) -> Result<Survey> {
    let run = run_record("project", "RUN1", layout, RunState::Verified);
    let rules = Rules {
        skip_incomplete: skip,
        max_line: 64,
    };
    let mut surveyor = Surveyor::new(&run, rules, spots.len() as u64)?;
    for (reads, spot) in spots.iter().zip(1..) {
        surveyor.add(spot, reads);
    }
    surveyor.finish()
}

#[test]
fn mates_too_short_for_trimming_are_known_before_decoding() {
    // Reads of 14 bases are dropped, and those of 15 may pass.
    let spots = |short: usize| -> Vec<[ReadShape; 2]> {
        let spot = |at| [read(60), read(if at < short { 14 } else { 15 })];
        (0..10).map(spot).collect()
    };
    for (short, refused) in [(0, false), (4, false), (5, true), (10, true)] {
        let spots = spots(short);
        let spots: Vec<&[ReadShape]> = spots.iter().map(<[_; 2]>::as_slice).collect();
        let survey = survey(LibraryLayout::Paired, false, &spots).unwrap();
        let found = survey.require_long_reads(0.6);
        assert_eq!(found.is_err(), refused, "{short}");
        if let Err(error) = found {
            let text = error.to_string();
            assert!(text.contains("mate 1 has 60 bases"), "{text}");
            assert!(text.contains("usually a barcode"), "{text}");
        }
    }
    let single: &[&[ReadShape]] = &[&[read(12)], &[read(12)]];
    let single = survey(LibraryLayout::Single, false, single).unwrap();
    assert!(single.require_long_reads(0.6).is_err());
}

#[test]
fn a_layout_conflict_names_both_sides_and_what_to_do() {
    // BGISEQ-500 runs hold one read and an empty technical segment.
    let mut empty = BARCODE;
    empty.length = 0;
    let single: &[&[ReadShape]] = &[&[read(50), empty], &[read(50), empty]];
    let message = survey(LibraryLayout::Paired, false, single)
        .unwrap_err()
        .to_string();
    for part in [
        "declared PAIRED",
        "1 biological read per spot",
        "length 50",
        "SINGLE",
    ] {
        assert!(message.contains(part), "{message}");
    }
    survey(LibraryLayout::Single, false, single).unwrap();
    let two: &[&[ReadShape]] = &[&[BARCODE, read(50), read(51)]];
    survey(LibraryLayout::Paired, false, two).unwrap();
    assert!(survey(LibraryLayout::Single, false, two).is_err());
    let three: &[&[ReadShape]] = &[&[read(50), read(51), read(52)]];
    let message = survey(LibraryLayout::Paired, false, three).unwrap_err();
    assert!(message.to_string().contains("supports one or two"));
}

#[test]
fn spots_without_all_reads_are_an_error_or_are_left_out_and_counted() {
    // Spot 2 is empty, 4 has only mate 2 and 6 only mate 1.
    let (pair, empty) = ([read(4), read(5)], [read(0), read(0)]);
    let spots: &[&[ReadShape]] = &[
        &pair,
        &empty,
        &pair,
        &[read(0), read(5)],
        &pair,
        &[read(4), read(0)],
    ];
    let found = survey(LibraryLayout::Paired, true, spots).unwrap();
    assert_eq!((found.spots, found.records), (6, 6));
    let expected = SkippedSpots {
        one_mate: 2,
        absent: 1,
    };
    assert_eq!(found.skipped, expected);
    // "@RUN1.1/1", four bases and their qualities, a plus and line ends.
    assert_eq!(
        found.text_bytes,
        3 * (10 + 4 + 3 + 5) + 3 * (10 + 5 + 3 + 6)
    );

    let message = |layout, spots: &[&[ReadShape]]| {
        let error = survey(layout, false, spots).unwrap_err();
        let need = rnaa_storage::error::need(&error);
        assert_eq!(need, Some(Need::Setting("extract.incomplete_spots")));
        let problem = rnaa_storage::error::find::<IncompleteSpot>(&error);
        problem.unwrap().to_string()
    };
    assert_eq!(
        message(LibraryLayout::Paired, spots),
        "spot 2 of 6 in the archive has no read"
    );
    assert_eq!(
        message(LibraryLayout::Paired, &[&pair, &[read(4), read(0)]]),
        "spot 2 of 2 in the archive has a read of only one mate"
    );
    assert_eq!(
        message(LibraryLayout::Single, &[&[read(4)], &[read(0)]]),
        "spot 2 of 2 in the archive has no read"
    );
}

#[test]
fn mates_keep_their_places_and_long_reads_are_refused() {
    let moved: &[&[ReadShape]] = &[&[read(4), read(4), BARCODE], &[BARCODE, read(4), read(4)]];
    let error = survey(LibraryLayout::Paired, true, moved).unwrap_err();
    assert!(error.to_string().contains("changes between"));
    let long: &[&[ReadShape]] = &[&[read(64)]];
    let error = survey(LibraryLayout::Single, true, long).unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::ResourceRefused)
    );
    assert!(survey(LibraryLayout::Unknown, true, long).is_err());
    assert!(survey(LibraryLayout::Single, true, &[]).is_err());
}

#[test]
fn joined_mates_are_recognised_in_every_layout() {
    let (first, second) = ([read(4), read(0)], [read(0), read(4)]);
    let spots: &[&[ReadShape]] = &[&first, &first, &second, &second];
    let refusal = survey(LibraryLayout::Paired, false, spots).unwrap_err();
    assert!(refusal.to_string().contains("PAIRED_JOINED"));
    for layout in [LibraryLayout::Single, LibraryLayout::PairedJoined] {
        let joined = survey(layout, false, spots).unwrap().joined.unwrap();
        assert_eq!(joined.reads_per_mate, 2);
        assert_eq!(joined.first_block_mate, 1);
    }
    let uneven = survey(LibraryLayout::PairedJoined, false, &spots[..3]);
    assert!(uneven.is_err());
}

#[test]
fn single_reads_can_lie_in_blocks_of_any_size() {
    let (first, second) = ([read(4), read(0)], [read(0), read(4)]);
    let uneven: &[&[ReadShape]] = &[&first, &first, &second];
    let longer: &[&[ReadShape]] = &[&first, &second, &second];
    let back: &[&[ReadShape]] = &[&first, &second, &first];
    for spots in [uneven, longer, back] {
        let found = survey(LibraryLayout::Single, false, spots).unwrap();
        assert_eq!(found.records, 3);
        assert!(found.joined.is_none());
        assert!(survey(LibraryLayout::PairedJoined, false, spots).is_err());
        // Declared paired, they are not used as single reads without a word.
        let refusal = survey(LibraryLayout::Paired, false, spots).unwrap_err();
        let mismatch = rnaa_storage::error::find::<LayoutMismatch>(&refusal).unwrap();
        let suggested = mismatch.advice.suggested_layout;
        assert_eq!(suggested, Some(LibraryLayout::Single));
        assert!(mismatch.rule.is_none());
        assert!(mismatch.message.contains("two places"), "{refusal}");
    }
}
