//! Sorted SVD of a dynamic `f64` matrix with a caller-chosen `hypot`.
//!
//! Adapted from nalgebra 0.35.0 `linalg::svd` (`SVD::try_new_unordered` and
//! `compute_2x2_uptrig_svd`), Copyright Sébastien Crozet and the nalgebra
//! contributors, licensed under the Apache License, Version 2.0
//! (<http://www.apache.org/licenses/LICENSE-2.0>).
//!
//! Changes from the original: specialised to `f64` and dynamic dimensions,
//! the iteration limit is removed (nalgebra's `SVD::new` uses none), and the
//! two hypotenuses of the final 2-by-2 subproblems use the supplied function.
//! Bidiagonalisation, Givens rotations and the Wilkinson shift are nalgebra's
//! own public routines, so with `f64::hypot` the result equals `SVD::new`.
use nalgebra::{
    DMatrix, DVector, Dyn, Matrix2x3, Vector2,
    linalg::{Bidiagonal, SVD, givens::GivensRotation, wilkinson_shift},
};

/// nalgebra's `SVD::new` followed by its descending sort, with `hypot` used
/// for the closed-form 2-by-2 steps.
pub(crate) fn sorted_svd_with_hypot(
    mut matrix: DMatrix<f64>,
    compute_u: bool,
    compute_v: bool,
    hypot: impl Fn(f64, f64) -> f64,
) -> SVD<f64, Dyn, Dyn> {
    assert!(
        !matrix.is_empty(),
        "Cannot compute the SVD of an empty matrix."
    );
    let eps = f64::EPSILON * 5.0;
    let dim = matrix.nrows().min(matrix.ncols());

    let m_amax = matrix.camax();
    if m_amax != 0.0 {
        matrix.unscale_mut(m_amax);
    }

    let bi_matrix = Bidiagonal::new(matrix);
    let upper = bi_matrix.is_upper_diagonal();
    let mut u = compute_u.then(|| bi_matrix.u());
    let mut v_t = compute_v.then(|| bi_matrix.v_t());
    let mut diagonal = bi_matrix.diagonal();
    let mut off_diagonal = bi_matrix.off_diagonal();

    let mut state = State {
        diagonal: &mut diagonal,
        off_diagonal: &mut off_diagonal,
        u: &mut u,
        v_t: &mut v_t,
        upper,
    };
    let (mut start, mut end) = state.delimit_subproblem(dim - 1, eps);

    while end != start {
        let subdim = end - start + 1;
        if subdim > 2 {
            state.implicit_shift_sweep(start, end);
        } else if subdim == 2 {
            state.solve_2x2(start, compute_u, compute_v, &hypot);
            end -= 1;
        }
        (start, end) = state.delimit_subproblem(end, eps);
    }

    diagonal *= m_amax;
    for i in 0..dim {
        let sval = diagonal[i];
        if sval < 0.0 {
            diagonal[i] = -sval;
            if let Some(u) = u.as_mut() {
                u.column_mut(i).neg_mut();
            }
        }
    }

    let mut svd = SVD {
        u,
        v_t,
        singular_values: diagonal,
    };
    svd.sort_by_singular_values();
    svd
}

struct State<'a> {
    diagonal: &'a mut DVector<f64>,
    off_diagonal: &'a mut DVector<f64>,
    u: &'a mut Option<DMatrix<f64>>,
    v_t: &'a mut Option<DMatrix<f64>>,
    upper: bool,
}

impl State<'_> {
    /// One implicit-shift QR sweep over `start..=end` (subproblem larger than 2).
    fn implicit_shift_sweep(&mut self, start: usize, end: usize) {
        let (diagonal, off_diagonal) = (&mut *self.diagonal, &mut *self.off_diagonal);
        let m = end - 1;
        let n = end;

        let mut vec = {
            let dm = diagonal[m];
            let dn = diagonal[n];
            let fm = off_diagonal[m];
            let tmm = dm * dm + off_diagonal[m - 1] * off_diagonal[m - 1];
            let tmn = dm * fm;
            let tnn = dn * dn + fm * fm;
            let shift = wilkinson_shift(tmm, tnn, tmn);
            Vector2::new(
                diagonal[start] * diagonal[start] - shift,
                diagonal[start] * off_diagonal[start],
            )
        };

        for k in start..n {
            let m12 = if k == n - 1 { 0.0 } else { off_diagonal[k + 1] };
            let mut subm =
                Matrix2x3::new(diagonal[k], off_diagonal[k], 0.0, 0.0, diagonal[k + 1], m12);

            let Some((rot1, norm1)) = GivensRotation::cancel_y(&vec) else {
                break;
            };
            rot1.inverse()
                .rotate_rows(&mut subm.fixed_columns_mut::<2>(0));
            if k > start {
                // This is not the first iteration.
                off_diagonal[k - 1] = norm1;
            }

            let v = Vector2::new(subm[(0, 0)], subm[(1, 0)]);
            let (rot2, norm2) =
                GivensRotation::cancel_y(&v).unwrap_or((GivensRotation::identity(), subm[(0, 0)]));
            rot2.rotate(&mut subm.fixed_columns_mut::<2>(1));
            subm[(0, 0)] = norm2;

            if let Some(v_t) = self.v_t.as_mut() {
                let rot = if self.upper { &rot1 } else { &rot2 };
                rot.rotate(&mut v_t.fixed_rows_mut::<2>(k));
            }
            if let Some(u) = self.u.as_mut() {
                let rot = if self.upper { &rot2 } else { &rot1 };
                rot.inverse().rotate_rows(&mut u.fixed_columns_mut::<2>(k));
            }

            diagonal[k] = subm[(0, 0)];
            diagonal[k + 1] = subm[(1, 1)];
            off_diagonal[k] = subm[(0, 1)];
            if k != n - 1 {
                off_diagonal[k + 1] = subm[(1, 2)];
            }
            vec.x = subm[(0, 1)];
            vec.y = subm[(0, 2)];
        }
    }

    /// Solve the remaining 2-by-2 subproblem at `start`.
    fn solve_2x2(
        &mut self,
        start: usize,
        compute_u: bool,
        compute_v: bool,
        hypot: &impl Fn(f64, f64) -> f64,
    ) {
        let upper = self.upper;
        let (u2, s, v2) = compute_2x2_uptrig_svd(
            self.diagonal[start],
            self.off_diagonal[start],
            self.diagonal[start + 1],
            compute_u && upper || compute_v && !upper,
            compute_v && upper || compute_u && !upper,
            hypot,
        );
        self.diagonal[start] = s[0];
        self.diagonal[start + 1] = s[1];
        self.off_diagonal[start] = 0.0;

        if let Some(u) = self.u.as_mut() {
            let rot = if upper { u2 } else { v2 }.expect("rotation computed for U");
            rot.rotate_rows(&mut u.fixed_columns_mut::<2>(start));
        }
        if let Some(v_t) = self.v_t.as_mut() {
            let rot = if upper { v2 } else { u2 }.expect("rotation computed for V");
            rot.inverse().rotate(&mut v_t.fixed_rows_mut::<2>(start));
        }
    }

    /// Zero negligible entries ending at `end` and return the unreduced block.
    fn delimit_subproblem(&mut self, end: usize, eps: f64) -> (usize, usize) {
        let mut n = end;

        while n > 0 {
            let m = n - 1;
            if self.off_diagonal[m] == 0.0
                || self.off_diagonal[m].abs()
                    <= eps * (self.diagonal[n].abs() + self.diagonal[m].abs())
            {
                self.off_diagonal[m] = 0.0;
            } else if self.diagonal[m].abs() <= eps {
                self.diagonal[m] = 0.0;
                self.cancel_horizontal_off_diagonal_elt(m, m + 1);
                if m != 0 {
                    self.cancel_vertical_off_diagonal_elt(m - 1);
                }
            } else if self.diagonal[n].abs() <= eps {
                self.diagonal[n] = 0.0;
                self.cancel_vertical_off_diagonal_elt(m);
            } else {
                break;
            }
            n -= 1;
        }

        if n == 0 {
            return (0, 0);
        }

        let mut new_start = n - 1;
        while new_start > 0 {
            let m = new_start - 1;
            if self.off_diagonal[m].abs()
                <= eps * (self.diagonal[new_start].abs() + self.diagonal[m].abs())
            {
                self.off_diagonal[m] = 0.0;
                break;
            } else if self.diagonal[m].abs() <= eps {
                self.diagonal[m] = 0.0;
                self.cancel_horizontal_off_diagonal_elt(m, n);
                if m != 0 {
                    self.cancel_vertical_off_diagonal_elt(m - 1);
                }
                break;
            }
            new_start -= 1;
        }

        (new_start, n)
    }

    /// Cancel the i-th off-diagonal element with Givens rotations.
    fn cancel_horizontal_off_diagonal_elt(&mut self, i: usize, end: usize) {
        let mut v = Vector2::new(self.off_diagonal[i], self.diagonal[i + 1]);
        self.off_diagonal[i] = 0.0;

        for k in i..end {
            let Some((rot, norm)) = GivensRotation::cancel_x(&v) else {
                break;
            };
            self.diagonal[k + 1] = norm;
            if self.upper {
                if let Some(u) = self.u.as_mut() {
                    rot.inverse()
                        .rotate_rows(&mut u.fixed_columns_with_step_mut::<2>(i, k - i));
                }
            } else if let Some(v_t) = self.v_t.as_mut() {
                rot.rotate(&mut v_t.fixed_rows_with_step_mut::<2>(i, k - i));
            }
            if k + 1 != end {
                v.x = -rot.s() * self.off_diagonal[k + 1];
                v.y = self.diagonal[k + 2];
                self.off_diagonal[k + 1] *= rot.c();
            }
        }
    }

    /// Cancel the i-th off-diagonal element with Givens rotations.
    fn cancel_vertical_off_diagonal_elt(&mut self, i: usize) {
        let mut v = Vector2::new(self.diagonal[i], self.off_diagonal[i]);
        self.off_diagonal[i] = 0.0;

        for k in (0..i + 1).rev() {
            let Some((rot, norm)) = GivensRotation::cancel_y(&v) else {
                break;
            };
            self.diagonal[k] = norm;
            if self.upper {
                if let Some(v_t) = self.v_t.as_mut() {
                    rot.rotate(&mut v_t.fixed_rows_with_step_mut::<2>(k, i - k));
                }
            } else if let Some(u) = self.u.as_mut() {
                rot.inverse()
                    .rotate_rows(&mut u.fixed_columns_with_step_mut::<2>(k, i - k));
            }
            if k > 0 {
                v.x = self.diagonal[k - 1];
                v.y = rot.s() * self.off_diagonal[k - 1];
                self.off_diagonal[k - 1] *= rot.c();
            }
        }
    }
}

// Explicit formulae inspired from the paper "Computing the Singular Values of 2-by-2 Complex
// Matrices", Sanzheng Qiao and Xiaohong Wang.
// http://www.cas.mcmaster.ca/sqrl/papers/sqrl5.pdf
fn compute_2x2_uptrig_svd(
    m11: f64,
    m12: f64,
    m22: f64,
    compute_u: bool,
    compute_v: bool,
    hypot: &impl Fn(f64, f64) -> f64,
) -> (
    Option<GivensRotation<f64>>,
    Vector2<f64>,
    Option<GivensRotation<f64>>,
) {
    let denom = hypot(m11 + m22, m12) + hypot(m11 - m22, m12);

    // v1 is the singular value closest to m22, which avoids cancellation in
    // `v1 * v1 - m11 * m11` below when m12 is small.
    let mut v1 = m11 * m22 * 2.0 / denom;
    let mut v2 = 0.5 * denom;

    let mut u = None;
    let mut v_t = None;

    if compute_u || compute_v {
        let (csv, sgn_v) = GivensRotation::new(m11 * m12, v1 * v1 - m11 * m11);
        v1 *= sgn_v;
        v2 *= sgn_v;
        if compute_v {
            v_t = Some(csv);
        }

        let cu = (m11 * csv.c() + m12 * csv.s()) / v1;
        let su = (m22 * csv.s()) / v1;
        let (csu, sgn_u) = GivensRotation::new(cu, su);
        v1 *= sgn_u;
        v2 *= sgn_u;
        if compute_u {
            u = Some(csu);
        }
    }

    (u, Vector2::new(v1, v2), v_t)
}

#[cfg(test)]
mod tests {
    use super::sorted_svd_with_hypot;
    use nalgebra::DMatrix;

    /// With the platform `hypot` the routine must reproduce nalgebra's own SVD.
    #[test]
    fn std_hypot_matches_nalgebra_svd_bit_for_bit() {
        let shapes = [(12, 4), (7, 7), (5, 9), (40, 6), (3, 1), (1, 3)];
        for (seed, (rows, cols)) in shapes.into_iter().enumerate() {
            let mut state = 0x9e37_79b9_7f4a_7c15_u64 ^ seed as u64;
            let matrix = DMatrix::from_fn(rows, cols, |_, _| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
            });
            let ours = sorted_svd_with_hypot(matrix.clone(), true, true, f64::hypot);
            let theirs = matrix.svd(true, true);
            assert_eq!(
                ours.singular_values, theirs.singular_values,
                "{rows}x{cols}"
            );
            assert_eq!(ours.u, theirs.u, "{rows}x{cols}");
            assert_eq!(ours.v_t, theirs.v_t, "{rows}x{cols}");
        }
    }

    #[test]
    fn rank_deficient_design_keeps_zero_singular_value() {
        // Third column = first + second.
        let matrix = DMatrix::from_fn(8, 3, |row, col| match col {
            0 => 1.0,
            1 => row as f64,
            _ => 1.0 + row as f64,
        });
        let svd = sorted_svd_with_hypot(matrix, false, false, libm::hypot);
        assert!(svd.singular_values[2] < 1e-12 * svd.singular_values[0]);
    }
}
