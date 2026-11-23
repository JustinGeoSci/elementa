// src/primitives/bits.rs

//! Bit-level primitives: functions whose results are defined directly on the
//! binary64 representation, without floating-point arithmetic.
//!
//! Every function here is exact or (for `ldexp`/`scalbn` alone) correctly
//! rounded, and every result is produced by bit manipulation and integer
//! arithmetic, so the returned bits are a fixed function of the input bits
//! on every target, toolchain, and optimization level.

use crate::primitives::repr::{
    CANONICAL_NAN, EXP_MASK, FRAC_MASK, SIGN_MASK, biased_exp, is_nan, normalize, order_key,
};

// ===========================================================================
// copysign
// ===========================================================================

/// Returns a value with the magnitude of `x` and the sign of `y`.
///
/// This is IEEE 754-2019 `copySign` (§5.5.1, sign bit operations): the
/// result's bits are `x`'s bits with the sign bit replaced by `y`'s sign
/// bit. The C23 name is `copysign` (Annex F.10.8.1).
///
/// # Exactness and determinism
///
/// The result is exact, because it is defined on the representation itself:
/// no rounding is involved, and every possible output is by construction a
/// valid binary64 bit pattern. The implementation is
/// `(x_bits & !SIGN) | (y_bits & SIGN)`, built only from `to_bits`,
/// `from_bits`, and integer operations, which Rust guarantees preserve bits
/// exactly. The output bits are therefore a fixed function of the input
/// bits on every target, toolchain, and optimization level.
///
/// # Special values
///
/// `copySign` is one of the sign-bit operations that IEEE 754-2019 §5.5.1
/// defines on every input, NaN included, by manipulating the sign bit alone.
/// So, unlike every other function in this crate, a NaN is not canonicalized
/// here: `copysign(NaN, y)` keeps the NaN's payload and takes `y`'s sign,
/// and `copysign(x, NaN)` takes the NaN's sign bit. No arithmetic touches
/// the value, so this is deterministic. Zeros and infinities follow the same
/// rule: `copysign(-0.0, 1.0) == 0.0` and `copysign(-inf, 1.0) == inf`.
#[must_use]
#[inline]
pub const fn copysign(x: f64, y: f64) -> f64 {
    f64::from_bits((x.to_bits() & !SIGN_MASK) | (y.to_bits() & SIGN_MASK))
}

// ===========================================================================
// frexp
// ===========================================================================

/// Splits `x` into a fraction `m` with 0.5 ≤ |m| < 1 and an exponent `e`
/// with x = m·2^e, both exact.
///
/// The C23 name is `frexp` (N3220 §7.12.6.7; Annex F.10.3.7).
///
/// # Exactness
///
/// A finite nonzero x is first written |x| = M·2^k with 2^52 ≤ M < 2^53,
/// which is exact: a normal number's fields read off that form, and a
/// subnormal's significand is shifted left (exactly) until its top bit is
/// set. The fraction is then ±M·2^−53, built by writing biased exponent
/// 1022 next to M's fraction bits, and the exponent is k + 53. Reassembling
/// m·2^e gives back exactly x, which the oracle suite checks in exact
/// rational arithmetic.
///
/// # Special values
///
/// - `frexp(±0)` returns `(±0, 0)` (N3220 F.10.3.7).
/// - `frexp(±∞)` returns `(±∞, 0)` and `frexp(NaN)` returns the canonical
///   NaN with exponent 0. C leaves the stored exponent unspecified for
///   infinities and NaN, so the 0 is a project rule that C permits, fixed
///   so the result cannot vary.
#[must_use]
#[inline]
pub const fn frexp(x: f64) -> (f64, i32) {
    let bits = x.to_bits();
    if is_nan(bits) {
        return (f64::from_bits(CANONICAL_NAN), 0);
    }
    let magnitude = bits & !SIGN_MASK;
    if magnitude == 0 || magnitude == EXP_MASK {
        return (x, 0); // ±0 and ±∞ pass through with exponent 0
    }
    let (m, e) = normalize(bits);
    // m·2^e = |x| with 2^52 ≤ m < 2^53, so the fraction ±m·2^−53 lies in
    // [1/2, 1): its biased exponent is 1022 and its fraction bits are m's.
    let frac_bits = (bits & SIGN_MASK) | (1022 << 52) | (m & FRAC_MASK);
    // The exponent satisfies (m·2^−53)·2^(e+53) = m·2^e. Range of e + 53:
    // [−1073, 1024], so the cast to i32 is lossless.
    #[allow(clippy::cast_possible_truncation)]
    (f64::from_bits(frac_bits), (e + 53) as i32)
}

// ===========================================================================
// ldexp / scalbn
// ===========================================================================

/// Returns x·2^n, correctly rounded to nearest, ties to even.
///
/// This is IEEE 754-2019 `scaleB` (§5.3.3): computed "as if the exact
/// product were formed and then rounded". The C23 names are `ldexp`
/// (N3220 §7.12.6.9) and `scalbn`, which are equivalent on binary formats
/// (N3220 F.10.3.9); both names are public here with identical results.
///
/// # Correct rounding: one rounding, never two
///
/// With |x| = M·2^e exactly (2^52 ≤ M < 2^53) and t = e + n computed in
/// 64-bit integers (no overflow: |e| ≤ 1126 and |n| ≤ 2^31):
///
/// - **t + 52 > 1023:** the exact value's magnitude is at least 2^1024, so
///   round-to-nearest returns ±∞ (IEEE 754-2019 §4.3.1).
/// - **t ≥ −1074:** M·2^t is a normal number (its magnitude is at least
///   2^52·2^−1074 = 2^−1022), composed exactly. No rounding occurs.
/// - **otherwise:** the result is subnormal or vanishes. Let k = −1074 − t,
///   the number of significand bits below the subnormal quantum 2^−1074.
///   For k ≥ 54 even the round-up candidate is below half the smallest
///   subnormal (the remainder M < 2^53 is under half = 2^(k−1) ≥ 2^53), so
///   the result is ±0. For 1 ≤ k ≤ 53 the significand is shifted right by
///   k with one integer round-to-nearest-even on the shifted-out bits,
///   which is exactly IEEE rounding of the exact value M·2^t, applied once.
///   k = 53 matters: M > 2^52 has remainder above half and rounds *up* to
///   the smallest subnormal, while M = 2^52 ties to even, giving 0.
///   A rounded significand of 2^52 carries into the exponent field and
///   composes the smallest normal number, which the bit layout gives for
///   free.
///
/// Scaling in two float multiplications can round twice in the subnormal
/// range; the single integer rounding here is what makes the result
/// correctly rounded over the whole domain.
///
/// # Special values
///
/// `ldexp(NaN, n)` is the canonical NaN; `ldexp(±0, n) = ±0` and
/// `ldexp(±∞, n) = ±∞` (IEEE 754-2019 §5.3.3). Underflow keeps the sign.
#[must_use]
#[inline]
pub const fn ldexp(x: f64, n: i32) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN);
    }
    let magnitude = bits & !SIGN_MASK;
    if magnitude == 0 || magnitude == EXP_MASK {
        return x; // ±0 and ±∞ are fixed points of scaling
    }
    let sign = bits & SIGN_MASK;
    let (sig, exp) = normalize(bits);
    let target = exp + n as i64;
    if target + 52 > 1023 {
        return f64::from_bits(sign | EXP_MASK); // overflow to ±∞
    }
    if target >= -1074 {
        // Normal result, exact: biased exponent target + 1075 ≥ 1.
        #[allow(clippy::cast_sign_loss)] // target + 1075 ≥ 1 on this path
        return f64::from_bits(sign | (((target + 1075) as u64) << 52) | (sig & FRAC_MASK));
    }
    let shift = -1074 - target; // ≥ 1: bits below the subnormal quantum
    if shift >= 54 {
        return f64::from_bits(sign); // ±0: below half the smallest subnormal
    }
    #[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)] // 1 ≤ shift ≤ 53
    let shift = shift as u32;
    let quotient = sig >> shift;
    let remainder = sig & ((1_u64 << shift) - 1);
    let half = 1_u64 << (shift - 1);
    let quotient = if remainder > half || (remainder == half && quotient & 1 == 1) {
        quotient + 1
    } else {
        quotient
    };
    // quotient ≤ 2^52; 2^52 flows into the exponent field: the smallest
    // normal number.
    f64::from_bits(sign | quotient)
}

/// Returns x·2^n, correctly rounded; identical to [`ldexp`] in every bit.
///
/// IEEE 754-2019 calls this operation `scaleB` (§5.3.3), and C23 specifies
/// `scalbn` as equivalent to `ldexp` on binary formats (N3220 F.10.3.9).
#[must_use]
#[inline]
pub const fn scalbn(x: f64, n: i32) -> f64 {
    ldexp(x, n)
}

// ===========================================================================
// logb / ilogb
// ===========================================================================

/// Returns ⌊log₂ |x|⌋ as an `f64`, exact.
///
/// This is IEEE 754-2019 `logB` with a floating-point logBFormat (§5.3.3);
/// the C23 name is `logb` (N3220 §7.12.6.17; Annex F.10.3.17). Subnormals
/// report their true exponent, down to −1074 for the smallest.
///
/// # Exactness
///
/// The exponent comes from the normalized form |x| = M·2^e as the integer
/// e + 52 ∈ [−1074, 1023], far inside the range where integer-to-`f64`
/// conversion is exact (|v| ≤ 2^53), so the result is the mathematical
/// value with no rounding.
///
/// # Special values
///
/// `logb(±0) = −∞`, `logb(±∞) = +∞` (both per §5.3.3 and N3220 F.10.3.17);
/// `logb(NaN)` is the canonical NaN.
#[must_use]
#[inline]
pub const fn logb(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN);
    }
    let magnitude = bits & !SIGN_MASK;
    if magnitude == 0 {
        return f64::NEG_INFINITY;
    }
    if magnitude == EXP_MASK {
        return f64::INFINITY;
    }
    let (_, e) = normalize(bits);
    // e + 52 = ⌊log₂ |x|⌋ ∈ [−1074, 1023]: exact as f64.
    #[allow(clippy::cast_precision_loss)]
    {
        (e + 52) as f64
    }
}

/// Returns ⌊log₂ |x|⌋ as an `i32`, exact.
///
/// This is IEEE 754-2019 `logB` with an integer logBFormat (§5.3.3); the
/// C23 name is `ilogb` (N3220 §7.12.6.8; Annex F.10.3.8).
///
/// # Special values
///
/// `ilogb(±0)` and `ilogb(NaN)` return `i32::MIN`; `ilogb(±∞)` returns
/// `i32::MAX`. C mandates `INT_MAX` for infinity and leaves the zero and
/// NaN constants to the implementation (`FP_ILOGB0`, `FP_ILOGBNAN`);
/// `i32::MIN` is this crate's fixed choice. All three satisfy IEEE
/// §5.3.3's rule that they lie outside ±2×(emax+p−1) = ±2150.
#[must_use]
#[inline]
pub const fn ilogb(x: f64) -> i32 {
    let bits = x.to_bits();
    let magnitude = bits & !SIGN_MASK;
    if magnitude == 0 || is_nan(bits) {
        return i32::MIN;
    }
    if magnitude == EXP_MASK {
        return i32::MAX;
    }
    let (_, e) = normalize(bits);
    #[allow(clippy::cast_possible_truncation)] // e + 52 ∈ [−1074, 1023]
    {
        (e + 52) as i32
    }
}

// ===========================================================================
// next_up / next_down
// ===========================================================================

/// Returns the least value that compares greater than `x`, exact.
///
/// This is IEEE 754-2019 `nextUp` (§5.3.1).
///
/// # Why one bit step works
///
/// Within one sign, binary64 bit patterns and values are ordered the same
/// way: incrementing the bits of a positive finite number yields the next
/// float, carrying from fraction into exponent exactly at binade
/// boundaries, and stepping `MAX` to +∞. Negative numbers mirror this with
/// a decrement, stepping −`MIN_SUBNORMAL` to −0 and −∞ to −`MAX`. The two
/// zeros both step to the smallest positive subnormal, which needs its own
/// branch because −0's increment would otherwise stay negative.
///
/// # Special values
///
/// `next_up(±0)` is the smallest positive subnormal; `next_up(+∞) = +∞`;
/// `next_up(−∞) = −MAX`; `next_up(NaN)` is the canonical NaN (all but the
/// last per §5.3.1; the NaN result is the crate's canonical quiet NaN).
#[must_use]
#[inline]
pub const fn next_up(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN);
    }
    if bits == EXP_MASK {
        return x; // +∞ is its own successor
    }
    if bits & !SIGN_MASK == 0 {
        return f64::from_bits(1); // both zeros step to +MIN_SUBNORMAL
    }
    if bits & SIGN_MASK == 0 {
        f64::from_bits(bits + 1)
    } else {
        f64::from_bits(bits - 1)
    }
}

/// Returns the greatest value that compares less than `x`, exact.
///
/// This is IEEE 754-2019 `nextDown` (§5.3.1), which defines it as
/// −`nextUp`(−x); the implementation mirrors [`next_up`] through sign-bit
/// flips, which are bit operations, not arithmetic. The NaN case is handled
/// first so the canonical NaN's sign is never flipped.
///
/// # Special values
///
/// `next_down(±0)` is the negative subnormal of least magnitude;
/// `next_down(−∞) = −∞`; `next_down(+∞) = MAX`; `next_down(NaN)` is the
/// canonical NaN.
#[must_use]
#[inline]
pub const fn next_down(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN);
    }
    let mirrored = next_up(f64::from_bits(bits ^ SIGN_MASK)).to_bits();
    f64::from_bits(mirrored ^ SIGN_MASK)
}

// ===========================================================================
// nextafter
// ===========================================================================

/// Returns the next representable value after `x` in the direction of `y`,
/// exact; returns `y` when the two are numerically equal.
///
/// The C23 name is `nextafter` (N3220 §7.12.11.3; Annex F.10.8.3). C's
/// rule "return y if x equals y" is what gives `nextafter(+0, −0) = −0`
/// and `nextafter(−0, +0) = +0`: the zeros compare equal, so y itself is
/// returned.
///
/// # How direction is decided
///
/// Values are compared through a total-order key on the bits (negative
/// values order-reversed), never through a float comparison, so the
/// comparison a target compiles cannot affect the result. Numeric equality
/// is equal keys, or both operands zero: +0 and −0 have different keys but
/// are numerically equal. Otherwise the step is [`next_up`] or
/// [`next_down`] toward `y`.
///
/// # Special values
///
/// A NaN in either argument gives the canonical NaN. `nextafter(MAX, ∞)`
/// is +∞ and `nextafter(∞, 0)` is `MAX`, from the stepping rules.
#[must_use]
#[inline]
pub const fn nextafter(x: f64, y: f64) -> f64 {
    let xb = x.to_bits();
    let yb = y.to_bits();
    if is_nan(xb) || is_nan(yb) {
        return f64::from_bits(CANONICAL_NAN);
    }
    let both_zero = xb & !SIGN_MASK == 0 && yb & !SIGN_MASK == 0;
    if both_zero || order_key(xb) == order_key(yb) {
        return y;
    }
    if order_key(xb) < order_key(yb) {
        next_up(x)
    } else {
        next_down(x)
    }
}

// ===========================================================================
// ulp
// ===========================================================================

/// Returns the unit in the last place of `x`, always positive, exact.
///
/// The definition is Goldberg's, extended to reals (Muller et al.,
/// *Handbook of Floating-Point Arithmetic*, 2010, §2.6.1, Definition 5,
/// p. 33): for |x| ∈ [2^e, 2^(e+1)), ulp(x) = 2^(max(e, −1022) − 52). The
/// results for ±0, ±∞, NaN, and the always-positive rule for negative x are
/// project rules beyond Definition 5, which covers positive finite x only.
///
/// # Construction
///
/// With biased exponent field E of |x|:
/// - E = 0 (zero or subnormal): e < −1022, so the max clamps to −1022 and
///   the result is 2^−1074, the subnormal quantum (bit pattern `0x1`).
/// - 1 ≤ E ≤ 52: the result 2^(E−1075) is itself subnormal; its single set
///   bit is bit E−1 (check: E = 1 gives 2^−1074; E = 52 gives 2^−1023).
/// - E ≥ 53: the result is the normal power 2^(E−1075), whose biased
///   exponent field is E − 52 (check: E = 53 gives 2^−1022, the smallest
///   normal; E = 2046 gives ulp(MAX) = 2^971).
///
/// Every case writes a single bit pattern, so the result is exact.
///
/// # Special values
///
/// `ulp(±0) = 2^−1074`; `ulp(±∞) = +∞`; `ulp(NaN)` is the canonical NaN.
#[must_use]
#[inline]
pub const fn ulp(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN);
    }
    if bits & !SIGN_MASK == EXP_MASK {
        return f64::INFINITY;
    }
    let e_field = biased_exp(bits);
    if e_field == 0 {
        f64::from_bits(1) // zero and subnormals: the subnormal quantum
    } else if e_field <= 52 {
        f64::from_bits(1 << (e_field - 1)) // a subnormal power of two
    } else {
        f64::from_bits((e_field - 52) << 52) // a normal power of two
    }
}

// ===========================================================================
// fabs
// ===========================================================================

/// The absolute value |x|: x with its sign bit cleared.
///
/// This is IEEE 754-2019 `abs` (§5.5.1, p. 35) and C23's `fabs` (N3220
/// §7.12.7.3, pp. 256–257; F.10.4.3, p. 530): `fabs(±0)` is +0 and
/// `fabs(±∞)` is +∞. Like `copysign`, it is a sign-bit operation that does
/// no arithmetic, so it is one of the two documented exceptions to the
/// canonical-NaN rule: a NaN keeps its payload and only loses its sign bit
/// (IEEE §6.3 treats sign-bit operations on NaNs like those on numbers).
/// Its bits are identical to `core`'s `f64::abs` on every input.
#[doc(alias = "abs")]
#[must_use]
#[inline]
pub const fn fabs(x: f64) -> f64 {
    f64::from_bits(x.to_bits() & !SIGN_MASK)
}

// ===========================================================================
// signum
// ===========================================================================

/// The sign of x as a number: 1.0 carrying x's sign bit, so +0 and +∞ give
/// +1 and −0 and −∞ give −1; any NaN gives the canonical NaN.
///
/// No standard defines it; the semantics are `std`'s `f64::signum`, with
/// the one difference that a NaN result is always the canonical NaN, so its
/// bits are fixed.
#[must_use]
#[inline]
pub const fn signum(x: f64) -> f64 {
    let bits = x.to_bits();
    if is_nan(bits) {
        return f64::from_bits(CANONICAL_NAN); // signum of a NaN
    }
    // 1.0's bits with x's sign: +-0 and +-inf are included on purpose.
    f64::from_bits((bits & SIGN_MASK) | 0x3FF0_0000_0000_0000)
}
