use super::*;
use crate::quant::index_group::test_reference;

fn clip(fragment: &[u8]) -> Vec<u8> {
    fragment
        .iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => unreachable!(),
        })
        .collect()
}

fn reads(fragment: &[u8], count: usize) -> Vec<u8> {
    format!(
        "@read\n{}\n+\n{}\n",
        String::from_utf8_lossy(fragment),
        "I".repeat(fragment.len())
    )
    .repeat(count)
    .into_bytes()
}

#[test]
fn directional_single_and_paired_samples_use_transcript_strand() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (bundle, reference) = test_reference(root.path())?;
    let index = kallistors::pseudoalign::build_bifrost_index_quant_threaded(
        &bundle.kallisto_index_path,
        true,
        1,
    )?;
    assert!(index.has_strand_annotations());
    let forward = reads(&reference.as_bytes()[210..290], 120);
    let reverse = reads(&clip(&reference.as_bytes()[412..492]), 120);
    let fence = Fence::never();
    let options = PseudoalignOptions::default();
    for (left, right, expected) in [
        (forward.as_slice(), None, QuantStrand::Forward),
        (reverse.as_slice(), None, QuantStrand::Reverse),
        (
            forward.as_slice(),
            Some(reverse.as_slice()),
            QuantStrand::Forward,
        ),
        (
            reverse.as_slice(),
            Some(forward.as_slice()),
            QuantStrand::Reverse,
        ),
    ] {
        let evidence = infer(&index, left, right, options, &fence)?;
        assert_eq!(evidence.sampled_fragments, 120, "{evidence:?}");
        assert_eq!(evidence.inferred, Some(expected), "{evidence:?}");
        if right.is_some() {
            assert_eq!(
                evidence.fragment_lengths,
                BTreeMap::from([(282, 120)]),
                "{evidence:?}"
            );
        }
    }
    let combined = [forward.clone(), reverse.clone()].concat();
    let paired = [reverse, forward].concat();
    let balanced = infer(&index, &combined, Some(&paired), options, &fence)?;
    assert_eq!(
        balanced.inferred,
        Some(QuantStrand::Unstranded),
        "{balanced:?}"
    );
    Ok(())
}

#[test]
fn orientation_ignores_an_incomplete_sampled_record() {
    let prefix = b"@first\nACGT\n+\nIIII\n@second\nCGTA\n+\nII";
    assert_eq!(complete_sequences(prefix).collect::<Vec<_>>(), [b"ACGT"]);
}
