use super::*;
use proptest::prelude::*;

#[test]
fn hellcor_tiles_match_the_engine_value_in_both_directions() -> Result<()> {
    let x = [
        0.6809576014879937,
        0.015996914150196107,
        0.42925555022643347,
        0.04949224946917641,
        0.9385337616999977,
        0.22462945663743394,
    ];
    let y = [
        0.21609630235094013,
        0.8031339559887354,
        0.4639188271953145,
        0.832142837553697,
        0.6976826775898164,
        0.21923447977883637,
    ];
    let expected = Correlator::new(Method::Hellcor(Default::default()))
        .pair(&x, &y)?
        .corr
        .to_bits();
    let prepared = Prepared::new([x, y], CorrelationMethod::Hellcor, &Fence::never())?;
    for (rows, cols, cell) in [
        (0..2, 0..2, [1, 0]),
        (0..1, 1..2, [0, 0]),
        (1..2, 0..1, [0, 0]),
        (0..2, 0..1, [1, 0]),
        (1..2, 0..2, [0, 0]),
    ] {
        assert_eq!(prepared.block(rows, cols)?[cell].to_bits(), expected);
    }
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn native_methods_are_bit_symmetric_across_overlapping_tiles(
        mut rows in prop::collection::vec(prop::array::uniform6(-7_i16..=7), 4..10),
        start in 0_usize..4,
        trim in 0_usize..2,
    ) {
        rows[0] = [1; 6];
        let n = rows.len();
        rows[1] = rows[2];
        for method in [CorrelationMethod::Kendall, CorrelationMethod::Hellcor,
            CorrelationMethod::Dcor, CorrelationMethod::Xi] {
            let prepared = Prepared::new(rows.iter().map(|row| row.map(f64::from)),
                method, &Fence::never()).unwrap();
            let whole = prepared.block(0..n, 0..n).unwrap();
            let a = 0..n - trim;
            let b = start..n;
            let forward = prepared.block(a.clone(), b.clone()).unwrap();
            let reverse = prepared.block(b.clone(), a.clone()).unwrap();
            for (i, gene) in a.enumerate() {
                for (j, target) in b.clone().enumerate() {
                    let cell = forward[[i, j]].to_bits();
                    prop_assert_eq!(cell, reverse[[j, i]].to_bits(), "{}", method);
                    prop_assert_eq!(cell, whole[[gene, target]].to_bits(), "{}", method);
                }
            }
        }
    }
}

#[test]
fn added_methods_match_mincorr_on_rows_with_ties() -> Result<()> {
    let x = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0];
    let y = [9.0, 4.0, 1.0, 0.0, 1.0, 4.0, 9.0, 16.0];
    for (method, upstream) in [
        (CorrelationMethod::GaussianRank, Method::GaussianRank),
        (CorrelationMethod::Dcor, Method::DistanceCorrelation),
        (
            CorrelationMethod::Xi,
            Method::Chatterjee(ChatterjeeParams { symmetric: true }),
        ),
    ] {
        let actual = Prepared::new([x, y], method, &Fence::never())?.block(0..1, 1..2)?[[0, 0]];
        let expected = Correlator::new(upstream).pair(&x, &y)?.corr;
        assert!(
            (actual - expected).abs() <= 1e-14,
            "{method}: {actual} != {expected}"
        );
    }
    Ok(())
}

#[test]
fn rejects_empty_ragged_and_nonfinite_input_rows() {
    for rows in [
        vec![],
        vec![vec![]],
        vec![vec![1.0, 2.0], vec![3.0]],
        vec![vec![1.0, f64::NAN]],
    ] {
        assert!(Prepared::new(rows, CorrelationMethod::Pearson, &Fence::never()).is_err());
    }
}

#[test]
fn parallel_preparation_reuses_the_flat_buffer_and_preserves_row_order() -> Result<()> {
    let input = [
        [2.0, 3.0, -4.0, 3.0, 5.0],
        [8.0, 8.0, 8.0, 8.0, 8.0],
        [1.0, 1.0, 2.0, 1.0, 3.0],
        [2.0, 3.0, -4.0, 3.0, 5.0],
    ];
    let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build()?;
    let fence = &Fence::never();
    for method in [
        CorrelationMethod::Pearson,
        CorrelationMethod::Spearman,
        CorrelationMethod::Bicor,
        CorrelationMethod::Kendall,
        CorrelationMethod::Hellcor,
    ] {
        let serial = Prepared::new(input, method, fence)?;
        let flat = input.into_iter().flatten().collect::<Vec<_>>();
        let allocation = flat.as_ptr();
        let parallel = Prepared::from_flat(flat, input[0].len(), method, &pool, fence)?;
        assert_eq!(parallel.values.as_ptr(), allocation);
        assert_eq!(parallel.constant_rows(), [false, true, false, false]);
        for (a, b) in parallel.values.iter().zip(serial.values.iter()) {
            assert_eq!(a.to_bits(), b.to_bits(), "{method}");
        }
    }
    Ok(())
}
