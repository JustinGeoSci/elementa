// src/algebraic/wide_ext.rs

//! The 192-bit accurate-path number's square root, which seeds its Newton
//! iteration with the crate's correctly rounded `rsqrt`. It lives in the
//! algebraic tier, beside `rsqrt`, as a second inherent `impl` block of
//! [`Wide`]; the number itself and every other operation are in the
//! private `arith` tier.

#![allow(
    clippy::many_single_char_names,
    reason = "the iteration's v, y, t, s and i are the derivation's own symbols"
)]

use crate::arith::wide::Wide;

impl Wide {
    /// The square root of a positive value, by a correctly rounded
    /// reciprocal-square-root seed and two multiply-only Newton steps
    /// y ← y + y·(1 − v·y²)/2, then s = v·y.
    ///
    /// **Precondition:** self is positive (nonzero). Any exponent is
    /// admitted: with self = M·2ᵉ, M in [1, 2), the iteration runs on
    /// v = M (e even) or 2M (e odd), in [1, 4), and the root's exponent is
    /// then raised by ⌊e/2⌋, which is exact.
    ///
    /// **Bound:** the relative error is at most 2⁻¹⁸⁸. Write eᵢ = 1 − v·yᵢ²
    /// for the defect after step i, u = 2⁻⁵³:
    /// - The seed: v rounds once to a double (relative u, moving 1/√v by at
    ///   most u/2) and the crate's `rsqrt` rounds once more (u), so
    ///   y₀ = (1/√v)·(1 + γ) with |γ| ≤ 1.51u, and |e₀| = |2γ + γ²| ≤ 3.03u.
    /// - Exactly, y′ = y·(1 + e/2) gives 1 − v·y′² = (1 − e)·… expanded:
    ///   e′ = (3/4)·e² + e³/4, so |e′| ≤ (3/4)·e²·(1 + |e|/3).
    /// - Each step's bracket t = 1 − fl(fl(v·y)·y): two products truncate by
    ///   at most 2⁻¹⁹¹ each of a value within 2⁻⁵⁰ of 1, and the subtraction
    ///   by at most 2⁻¹⁹¹ of the small result, so t = e + α with
    ///   |α| ≤ 2.1·2⁻¹⁹¹. Halving t is exact. A relative error β in the update
    ///   y′ moves the defect by 2β, and α/2 enters y′ relatively, so α reaches
    ///   e′ undamped; the update's product and sum add at most 2.1·2⁻¹⁹¹ more.
    /// - Step one: |e₁| ≤ (3/4)·(3.03u)²·(1 + u) + 4.2·2⁻¹⁹¹ < 2⁻¹⁰². Step two:
    ///   |e₂| ≤ (3/4)·2⁻²⁰⁴ + 4.2·2⁻¹⁹¹ < 2⁻¹⁸⁸·⁹: the truncations set the
    ///   floor. Then y₂ = (1/√v)·(1 − e₂)^(−1/2), within 2⁻¹⁸⁹·⁸ relative, and
    ///   s = fl(v·y₂) adds 2⁻¹⁹¹: under 2⁻¹⁸⁹·² in all, stated as 2⁻¹⁸⁸.
    #[inline]
    pub(crate) const fn square_root(self) -> Self {
        let odd = self.exp & 1 != 0;
        let half = (self.exp - if odd { 1 } else { 0 }) / 2; // ⌊e/2⌋, exact
        let v = Self {
            sign: false,
            limbs: self.limbs,
            exp: if odd { 1 } else { 0 },
        };
        let one = Self::from_f64(1.0);
        let mut y = Self::from_f64(crate::algebraic::rsqrt::rsqrt(v.to_f64()));
        let mut i = 0;
        while i < 2 {
            let mut t = one.sub(v.mul(y).mul(y));
            t.exp -= 1; // halving, exact (a zero's exponent is never read)
            y = y.add(y.mul(t));
            i += 1;
        }
        let mut s = v.mul(y);
        s.exp += half;
        s
    }
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
#[allow(
    clippy::unreadable_literal,
    reason = "192-bit significands are written as whole 64-bit limbs"
)]
mod tests {
    use crate::arith::wide::Wide;
    use crate::arith::wide::tests::Rng;

    /// The square root against its derived bound, on dense significands
    /// (products of three dense doubles, spread over exponents −60 to 60 and
    /// beyond the double range): the residual s·s − v, formed with the
    /// existing multiplication and subtraction, must stay within
    /// 2·2⁻¹⁸⁸ of v plus their own truncations. Also checks that the
    /// result's scale is right far outside the double range, and that the
    /// reciprocal, which normalizes its exponent the same way, holds there.
    #[test]
    fn wide_sqrt_stays_within_its_stated_bound() {
        let mut rng = Rng(0x00D1_CE5E_ED00_0005);
        for i in 0..1000 {
            let mut v = Wide::from_f64(rng.dense())
                .mul(Wide::from_f64(rng.dense()))
                .mul(Wide::from_f64(rng.dense()));
            if i % 4 == 0 {
                v.exp += 1500; // beyond the double range
            } else if i % 4 == 1 {
                v.exp -= 1501;
            }
            let s = v.square_root();
            let res = s.mul(s).sub(v);
            assert!(
                res.is_zero() || res.exp - v.exp <= -186,
                "sqrt residual 2^{} relative at exponent {}",
                res.exp - v.exp,
                v.exp
            );
            assert!(
                (2 * s.exp - v.exp).abs() <= 1,
                "sqrt scale: root exponent {} for radicand exponent {}",
                s.exp,
                v.exp
            );
            // The reciprocal admits any exponent too.
            let r = v.recip();
            let res_r = v.mul(r).sub(Wide::from_f64(1.0));
            assert!(
                res_r.is_zero() || res_r.exp <= -187,
                "recip residual 2^{} at exponent {}",
                res_r.exp,
                v.exp
            );
        }
    }

    /// Perfect squares and powers of four come out exact (the seed is exact
    /// or the residual vanishes), and closed-form roots round correctly.
    #[test]
    fn wide_sqrt_exact_and_closed_form_roots() {
        for (v, want) in [
            (4.0_f64, 2.0_f64),
            (0.25, 0.5),
            (9.0, 3.0),
            (152_399_025.0, 12_345.0),
            (f64::from_bits(1), f64::from_bits(0x1E60_0000_0000_0000)), // √2^-1074 = 2^-537
        ] {
            let s = Wide::from_f64(v).square_root();
            assert_eq!(s.to_f64().to_bits(), want.to_bits(), "sqrt {v:e}");
        }
        // √2 and √3, correctly rounded.
        for (v, want) in [
            (2.0_f64, 0x3FF6_A09E_667F_3BCD_u64),
            (3.0, 0x3FFB_B67A_E858_4CAA),
        ] {
            assert_eq!(
                Wide::from_f64(v).square_root().to_f64().to_bits(),
                want,
                "sqrt {v}"
            );
        }
    }
}
