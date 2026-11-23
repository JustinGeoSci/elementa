// src/transcendental/ziv.rs

//! Ziv's rounding test: decide whether a double-double approximation
//! determines the correctly rounded result, or whether the accurate path
//! is needed.
//!
//! A fast path returns a double-double `y = hi + lo` together with a
//! **rigorous** bound `rel` on its relative error: the true value `v`
//! satisfies |v − (hi + lo)| ≤ rel·|v|. [`round_dd`] turns that into an
//! absolute uncertainty and asks whether the whole interval
//! `[v−, v+]` rounds to a single double. Because IEEE addition is
//! correctly rounded and monotone, when both ends round to the same double
//! that double is the correct rounding of `v`.
//!
//! The test assumes a **normal** result. A caller whose result may be
//! subnormal skips the fast path entirely and evaluates in the accurate
//! path, where the final rounding is done at subnormal precision; that
//! removes any possibility of a double rounding.

use super::dd::Dd;

/// The correctly rounded value of `y`'s true value when the double-double
/// `y`, carrying relative error at most `rel`, determines it; `None` when
/// the interval straddles a rounding boundary and the accurate path is
/// needed.
///
/// # The interval, and why it encloses
///
/// The true value is `v = hi + lo + θ` with |θ| ≤ rel·|v|. Since
/// |lo| ≤ ½ulp(hi), |v| ≤ |hi|·(1 + 2⁻⁵²), so the absolute uncertainty is
/// at most `rel·|hi|·(1 + 2⁻⁵²)`. The code forms
///
/// ```text
/// err = fl(rel·|hi|)·(1 + 2⁻⁴⁰) + |hi|·2⁻¹⁰⁵
/// ```
///
/// The `(1 + 2⁻⁴⁰)` factor covers both the `(1 + 2⁻⁵²)` and the single
/// rounding of `fl(rel·|hi|)`; the `|hi|·2⁻¹⁰⁵` floor covers the rounding
/// of forming `lo ± err` (whose own error is below `2⁻⁵³·|lo| ≤ 2⁻¹⁰⁶·|hi|`),
/// so that `fl(lo − err) ≤ lo − |θ|` and `fl(lo + err) ≥ lo + |θ|`. Both
/// terms are far below one ulp of `hi`, so they do not change which inputs
/// are accepted; they only make the enclosure sound. The two outer
/// additions `fl(hi + ·)` are the correctly rounded roundings the test is
/// about, and need no slack.
#[inline]
pub(crate) const fn round_dd(y: Dd, rel: f64) -> Option<f64> {
    // INFLATE and FLOOR_SCALE are exact powers of two (one plus one, one
    // alone); the arithmetic below uses only IEEE +, −, × on finite values.
    const INFLATE: f64 = 1.0 + f64::from_bits((1023_u64 - 40) << 52); // 1 + 2^-40
    const FLOOR_SCALE: f64 = f64::from_bits((1023_u64 - 105) << 52); // 2^-105
    let hi = y.hi;
    let lo = y.lo;
    let abs_hi = if hi < 0.0 { -hi } else { hi };
    let err = rel * abs_hi * INFLATE + abs_hi * FLOOR_SCALE;
    let lower = hi + (lo - err);
    let upper = hi + (lo + err);
    if lower.to_bits() == upper.to_bits() {
        Some(lower)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::round_dd;
    use crate::transcendental::dd::Dd;

    #[test]
    fn ziv_accepts_when_far_from_a_boundary() {
        // A value solidly inside a double's rounding interval: lo tiny, rel
        // tiny, so both ends round to hi.
        let y = Dd {
            hi: 1.25,
            lo: f64::from_bits((1023_u64 - 70) << 52),
        };
        let got = round_dd(y, f64::from_bits((1023_u64 - 63) << 52));
        assert_eq!(got, Some(1.25));
    }

    #[test]
    fn ziv_rejects_at_a_half_ulp_boundary() {
        // hi + lo sits essentially on the midpoint between two doubles: lo =
        // ½ulp(hi) = 2^-53·1.0. The uncertainty interval straddles the
        // boundary, so the test must decline.
        let half_ulp = f64::from_bits((1023_u64 - 53) << 52); // 2^-53
        let y = Dd {
            hi: 1.0,
            lo: half_ulp,
        };
        let got = round_dd(y, f64::from_bits((1023_u64 - 60) << 52));
        assert_eq!(
            got, None,
            "a value on a rounding boundary cannot be decided"
        );
    }

    #[test]
    fn ziv_eps_zero_is_not_a_license_to_accept_everything() {
        // With rel = 0 the only slack is the floor term; a value a hair above
        // the midpoint is still accepted (it should round up), and one a hair
        // below rounds down: the test stays correct, it does not blindly
        // accept. Here lo just past the midpoint rounds hi up by one ulp.
        let ulp = f64::from_bits((1023_u64 - 52) << 52); // 2^-52 = ulp(1.0)
        let past = f64::from_bits((1023_u64 - 53) << 52) + f64::from_bits((1023_u64 - 90) << 52);
        let y = Dd { hi: 1.0, lo: past };
        assert_eq!(round_dd(y, 0.0), Some(1.0 + ulp));
    }
}
