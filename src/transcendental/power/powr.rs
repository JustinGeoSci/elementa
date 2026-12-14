// src/transcendental/power/powr.rs

//! The power function `powr(x, y) = e^(y·ln x)`, in the `empirical` tier:
//! correctly rounded on every known hard case, with an estimated chance
//! below 2⁻¹⁰⁰ that any input is misrounded. The claim is an estimate,
//! never a proof; the regimes listed under "What is proven" are proven.
//!
//! # Specification
//!
//! IEEE 754-2019 section 9.2 (the powr operation, Table 9.1, p. 59) and
//! section 9.2.1 (its special cases, pp. 63-64), with N3220 section
//! 7.12.7.7 (p. 258) and F.10.4.7 (p. 531). powr is defined through
//! exp(y × log(x)), so its domain excludes negative x (IEEE section 9.2.1,
//! the note on p. 64). ±0 are treated alike: −0 is a zero, not a negative
//! x. The special values, checked in this order (every NaN result is the
//! canonical quiet NaN):
//!
//! | x | y | Result | Source |
//! |---|---|---|---|
//! | NaN | any | NaN | IEEE p. 64 |
//! | any | NaN | NaN | IEEE p. 64 |
//! | x < 0, −∞ included | any | NaN | IEEE p. 63; N3220 p. 531 |
//! | ±0 | ±0 | NaN | IEEE p. 63; N3220 p. 531 |
//! | ±0 | y < 0, −∞ included | +∞ | IEEE p. 63; N3220 p. 531 |
//! | ±0 | y > 0, +∞ included | +0 | IEEE p. 63; N3220 p. 531 |
//! | +∞ | ±0 | NaN | IEEE p. 64; N3220 p. 531 |
//! | +∞ | y < 0 / y > 0 | +0 / +∞ | the definition, as for pow |
//! | +1 | ±∞ | NaN | IEEE p. 64; N3220 p. 531 |
//! | +1 | finite | 1 | IEEE p. 63; N3220 p. 531 |
//! | finite x > 0 | ±0 | 1 | IEEE p. 63; N3220 p. 531 |
//! | 0 < x < 1 | +∞ / −∞ | +0 / +∞ | the definition, as for pow |
//! | x > 1 | +∞ / −∞ | +∞ / +0 | the definition, as for pow |
//!
//! The three rows marked "the definition" are the limits of e^(y·ln x),
//! which neither source lists for powr; they are the values pow gives for
//! the same inputs (IEEE pp. 63-64).
//!
//! Where pow differs: pow(NaN, ±0), pow(1, NaN), pow(±0, ±0), pow(+∞, ±0),
//! and pow(1, ±∞) are 1; pow has values for negative x under integer y and
//! for −∞; and pow(−0, y) keeps the zero's sign for an odd integer y.
//!
//! # The general case
//!
//! Every other input has x > 0 finite with x ≠ 1, and y finite and
//! nonzero. For those, powr(x, y) and pow(x, y) are the same real number:
//! xʸ = e^(y·ln x) for x > 0. A correctly rounded result is unique, so the
//! result is `pow(x, y)`, bit for bit. None of pow's own special values
//! applies to these inputs, so each reaches one of its routes: integer y
//! with |y| < 2⁶³ by the integer power, y = ±1/2 by `sqrt` and `rsqrt`,
//! |y| ≥ 2⁶³ by sign, and everything else by its two-step method.
//!
//! # The correct-rounding claim
//!
//! **What is proven.**
//! - Every special value in the table above.
//! - Every regime pow proves, restricted to x > 0: |y| ≥ 2⁶³; y = ±1/2;
//!   integer y wherever the integer power is proven (exactly wherever its
//!   comparison fits its 2,048-bit decider, every |y| up to 37 at least,
//!   and for 3 ≤ y ≤ 1,035 at any result precision); x = 2ᴱ with E·y an
//!   integer; x a perfect 2ᵏ-th power with y = ±n·2⁻ᵏ, n odd and k ≤ 5,
//!   wherever the integer power is proven for that n, which includes every
//!   exact and midpoint result; every result decided by pow's overflow and
//!   underflow thresholds; and every result its fast path accepts.
//!
//! **The estimate.** Everything else rests on pow's accurate path, with
//! pow's estimate on the same inputs: about 2⁻¹¹⁴ of all input pairs
//! expected to lie closer to a rounding breakpoint than the accurate path
//! resolves, below 2⁻¹⁰⁰. This is an estimate, never a proof.

use super::pow::pow;

/// The canonical quiet NaN.
const CANONICAL_NAN: f64 = f64::from_bits(0x7FF8_0000_0000_0000);

/// A double's sign bit, and the bits that are not it.
const SIGN: u64 = 1 << 63;
const MAGNITUDE: u64 = !SIGN;

/// The bits of +∞, and of 1.
const INF_BITS: u64 = 0x7FF0_0000_0000_0000;
const ONE_BITS: u64 = 0x3FF0_0000_0000_0000;

/// The route that decided a result, for the self-check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Route {
    /// A special value.
    Special,
    /// The general case, by `pow`.
    Pow,
}

/// The power function e^(y·ln x), correctly rounded on every known hard
/// case, with an estimated chance below 2⁻¹⁰⁰ that any input is misrounded;
/// see the module documentation for the regimes that are proven and the
/// estimate that covers the rest. The special values follow IEEE 754-2019
/// section 9.2.1 and N3220 F.10.4.7: powr(x, y) is NaN for negative x, and
/// for powr(±0, ±0), powr(+∞, ±0), and powr(1, ±∞). Elsewhere, for x > 0,
/// it equals [`pow`](crate::f64::empirical::pow) bit for bit.
#[must_use]
pub const fn powr(x: f64, y: f64) -> f64 {
    powr_routed(x, y).0
}

/// [`powr`] with the route that decided it.
pub(crate) const fn powr_routed(x: f64, y: f64) -> (f64, Route) {
    match special(x, y) {
        Some(v) => (v, Route::Special),
        None => (pow(x, y), Route::Pow),
    }
}

/// The special values, in the order of the module's table; `None` for the
/// general case (x > 0 finite, x ≠ 1, y finite and nonzero). Read from the
/// bits, so −0 is a zero and never a negative x, and no comparison can
/// quiet a signaling NaN.
const fn special(x: f64, y: f64) -> Option<f64> {
    let xb = x.to_bits();
    let yb = y.to_bits();
    let xa = xb & MAGNITUDE;
    let ya = yb & MAGNITUDE;
    if xa > INF_BITS || ya > INF_BITS {
        return Some(CANONICAL_NAN); // a NaN argument
    }
    let y_neg = yb & SIGN != 0;
    if xa == 0 {
        // powr(+-0, y): NaN for y = +-0, +inf for y < 0, +0 for y > 0.
        return Some(if ya == 0 {
            CANONICAL_NAN // powr(+-0, +-0)
        } else if y_neg {
            f64::INFINITY // powr(+-0, y < 0)
        } else {
            0.0 // powr(+-0, y > 0)
        });
    }
    if xb & SIGN != 0 {
        return Some(CANONICAL_NAN); // x < 0, -inf included
    }
    if xb == INF_BITS {
        // powr(+inf, y): NaN for y = +-0, +0 for y < 0, +inf for y > 0.
        return Some(if ya == 0 {
            CANONICAL_NAN // powr(+inf, +-0)
        } else if y_neg {
            0.0 // powr(+inf, y < 0)
        } else {
            f64::INFINITY // powr(+inf, y > 0)
        });
    }
    if xb == ONE_BITS {
        // powr(1, y): NaN for y = +-inf, 1 for finite y.
        return Some(if ya == INF_BITS { CANONICAL_NAN } else { 1.0 });
    }
    if ya == 0 {
        return Some(1.0); // powr(x, +-0) for finite x > 0
    }
    if ya == INF_BITS {
        // 0 < x < 1: +0 under +inf, +inf under -inf; x > 1 the reverse.
        let small = xb < ONE_BITS;
        return Some(if small == y_neg { f64::INFINITY } else { 0.0 });
    }
    None
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::{Route, powr_routed};
    use crate::transcendental::power::pow::pow;

    fn splitmix64(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Routing: every special row decides as tabulated, and the general
    /// case is handed to `pow`, its integer and half-integer routes
    /// included.
    #[test]
    fn powr_routes_each_case() {
        let nan = f64::NAN.to_bits() | 0x5;
        let inf = f64::INFINITY;
        let special: [(f64, f64, u64); 22] = [
            (f64::from_bits(nan), 0.0, f64::NAN.to_bits()),
            (1.0, f64::from_bits(nan), f64::NAN.to_bits()),
            (-2.0, 2.0, f64::NAN.to_bits()),
            (-inf, 2.0, f64::NAN.to_bits()),
            (-1.0, 0.0, f64::NAN.to_bits()),
            (0.0, 0.0, f64::NAN.to_bits()),
            (-0.0, -0.0, f64::NAN.to_bits()),
            (-0.0, -3.0, inf.to_bits()),
            (0.0, -inf, inf.to_bits()),
            (-0.0, 3.0, 0),
            (-0.0, inf, 0),
            (inf, 0.0, f64::NAN.to_bits()),
            (inf, -0.0, f64::NAN.to_bits()),
            (inf, -2.5, 0),
            (inf, 2.5, inf.to_bits()),
            (1.0, inf, f64::NAN.to_bits()),
            (1.0, -inf, f64::NAN.to_bits()),
            (1.0, -7.5, 1.0_f64.to_bits()),
            (3.0, -0.0, 1.0_f64.to_bits()),
            (0.5, inf, 0),
            (0.5, -inf, inf.to_bits()),
            (2.0, -inf, 0),
        ];
        for (x, y, want) in special {
            let (v, route) = powr_routed(x, y);
            assert_eq!(route, Route::Special, "powr({x:e}, {y:e})");
            assert_eq!(v.to_bits(), want, "powr({x:e}, {y:e})");
        }
        let general: [(f64, f64); 6] = [
            (3.0, 5.0),
            (0.75, -40.0),
            (7.0, 0.5),
            (7.0, -0.5),
            (3.0, 1.3),
            (0.75, 9.3e18),
        ];
        for (x, y) in general {
            let (v, route) = powr_routed(x, y);
            assert_eq!(route, Route::Pow, "powr({x:e}, {y:e})");
            assert_eq!(v.to_bits(), pow(x, y).to_bits(), "powr({x:e}, {y:e})");
        }
    }

    /// The general case equals `pow` bit for bit on seeded pairs with
    /// x > 0: raw positive bits against raw finite y, and a moderate band.
    #[test]
    fn powr_equals_pow_for_positive_x() {
        let mut state = 0x5EED_0080_0000_0001;
        let mut general = 0_u32;
        for i in 0..20_000_u32 {
            let (x, y) = if i % 2 == 0 {
                let xb = splitmix64(&mut state) >> 1;
                let yb = splitmix64(&mut state);
                (f64::from_bits(xb), f64::from_bits(yb))
            } else {
                let xb = (0x3F50_u64 + splitmix64(&mut state) % 0x0150) << 48
                    | splitmix64(&mut state) >> 16;
                let y = f64::from_bits(splitmix64(&mut state) >> 12 | 0x3FF0_0000_0000_0000) * 6.0
                    - 9.0;
                (f64::from_bits(xb), y)
            };
            let (v, route) = powr_routed(x, y);
            if route == Route::Pow {
                general += 1;
                assert_eq!(v.to_bits(), pow(x, y).to_bits(), "powr({x:e}, {y:e})");
            }
        }
        assert!(
            general > 15_000,
            "only {general} pairs reached the general case"
        );
    }
}
