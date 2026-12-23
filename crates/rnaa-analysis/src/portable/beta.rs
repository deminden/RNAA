//! Regularized incomplete beta function with fixed shapes and pure-Rust math.
//!
//! Adapted from `statrs` 0.19.1 (`function::beta::checked_beta_reg` and
//! `function::gamma::ln_gamma`), MIT licensed, Copyright (c) 2016 Michael Ma.
//! Elementary functions come from `libm` so results do not depend on the
//! platform's system math library. The arithmetic order matches statrs, so
//! values are bit-identical to the former `statrs` `PortableBeta` patch.
// Constants are kept digit for digit as statrs writes them.
#![allow(clippy::excessive_precision)]

/// Module precision used by statrs for the `x == 1` boundary.
const MODULE_EPS: f64 = 1e-15;
/// statrs `prec::F64_PREC`.
const F64_PREC: f64 = 0.000_000_000_000_000_111_022_302_462_515_65;
/// statrs `consts::LN_PI`.
const LN_PI: f64 = 1.144_729_885_849_400_174_143_427_351_353_058_711_647_294_812_915_3;
/// statrs `consts::LN_2_SQRT_E_OVER_PI`.
const LN_2_SQRT_E_OVER_PI: f64 =
    0.620_782_237_635_245_222_345_518_445_781_647_212_251_852_727_902_597_8;
/// Lanczos approximation parameters from statrs `function::gamma`.
const GAMMA_R: f64 = 10.900_511;
const GAMMA_DK: &[f64] = &[
    2.485_740_891_387_535_655_46e-5,
    1.051_423_785_817_219_742_10,
    -3.456_870_972_220_162_354_69,
    4.512_277_094_668_948_237_00,
    -2.982_852_253_235_766_557_21,
    1.056_397_115_771_267_130_77,
    -1.954_287_731_916_458_695_83e-1,
    1.709_705_434_044_412_243_07e-2,
    -5.719_261_174_043_057_812_83e-4,
    4.633_994_733_599_056_367_08e-6,
    -2.719_949_084_886_077_039_10e-9,
];

/// Natural log of the gamma function (Lanczos), statrs `ln_gamma` with `libm`.
fn ln_gamma(x: f64) -> f64 {
    use std::f64::consts::{E, PI};
    if x < 0.5 {
        let s = GAMMA_DK
            .iter()
            .enumerate()
            .skip(1)
            .fold(GAMMA_DK[0], |s, t| s + t.1 / (t.0 as f64 - x));

        LN_PI
            - libm::log(libm::sin(PI * x))
            - libm::log(s)
            - LN_2_SQRT_E_OVER_PI
            - (0.5 - x) * libm::log((0.5 - x + GAMMA_R) / E)
    } else {
        let s = GAMMA_DK
            .iter()
            .enumerate()
            .skip(1)
            .fold(GAMMA_DK[0], |s, t| s + t.1 / (x + t.0 as f64 - 1.0));

        libm::log(s) + LN_2_SQRT_E_OVER_PI + (x - 0.5) * libm::log((x - 0.5 + GAMMA_R) / E)
    }
}

/// The regularized incomplete beta function `I_x(a, b)` for fixed shapes,
/// with the log normalization computed once.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PortableBeta {
    a: f64,
    b: f64,
    log_scale: f64,
}

impl PortableBeta {
    /// Prepare two positive shapes; `None` otherwise.
    pub(crate) fn new(a: f64, b: f64) -> Option<Self> {
        if a <= 0.0 || b <= 0.0 || a.is_nan() || b.is_nan() {
            return None;
        }
        let log_scale = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b);
        Some(Self { a, b, log_scale })
    }

    /// Evaluate for `x` in `[0, 1]`; `None` outside it (including NaN).
    pub(crate) fn evaluate(self, x: f64) -> Option<f64> {
        if !(0.0..=1.0).contains(&x) {
            return None;
        }
        // statrs tests `ulps_eq!(x, 1.0, epsilon = 1e-15)`; on [0, 1] the
        // absolute check always decides, because 5 ulps below 1 are < 1e-15.
        let bt = if x == 0.0 || 1.0 - x <= MODULE_EPS {
            0.0
        } else {
            libm::exp(self.log_scale + self.a * libm::log(x) + self.b * libm::log(1.0 - x))
        };
        Some(continued_fraction(self.a, self.b, x, bt))
    }
}

/// Continued-fraction evaluation from statrs `checked_beta_reg`.
fn continued_fraction(a: f64, b: f64, x: f64, bt: f64) -> f64 {
    let symm_transform = x >= (a + 1.0) / (a + b + 2.0);
    let eps = F64_PREC;
    let fpmin = f64::MIN_POSITIVE / eps;

    let (a, b, x) = if symm_transform {
        (b, a, 1.0 - x)
    } else {
        (a, b, x)
    };

    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;

    if d.abs() < fpmin {
        d = fpmin;
    }
    d = 1.0 / d;
    let mut h = d;

    for m in 1..141 {
        let m = f64::from(m);
        let m2 = m * 2.0;
        let mut aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        h = h * d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() <= eps {
            break;
        }
    }

    if symm_transform {
        1.0 - bt * h / a
    } else {
        bt * h / a
    }
}

#[cfg(test)]
mod tests {
    use super::PortableBeta;

    /// Bit patterns recorded from the former statrs `PortableBeta` patch.
    #[test]
    fn preserves_boundaries_and_probability_bits() {
        let beta = PortableBeta::new(1.0, 0.5).expect("positive shapes");
        assert_eq!(beta.evaluate(0.0), Some(0.0));
        assert_eq!(beta.evaluate(1.0), Some(1.0));
        assert_eq!(beta.evaluate(f64::NAN), None);
        for (correlation, expected) in [
            (0.947430312835738_f64, 0x3faaea69fe434e55_u64),
            (0.9819353900034138_f64, 0x3f927f877499f0c4),
            (0.9927534699478563_f64, 0x3f7dae899955c37f),
        ] {
            let x = 1.0 - correlation * correlation;
            let probability = beta.evaluate(x).expect("unit interval");
            assert_eq!(probability.to_bits(), expected);
        }
    }

    #[test]
    fn rejects_nonpositive_shapes() {
        assert!(PortableBeta::new(0.0, 0.5).is_none());
        assert!(PortableBeta::new(1.0, -1.0).is_none());
    }
}
