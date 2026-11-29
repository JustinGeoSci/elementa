// src/transcendental/dd.rs

//! Double-double arithmetic: a value carried as an unevaluated sum
//! `hi + lo` of two doubles with |lo| ≤ ½ulp(hi), giving about 106
//! significand bits.
//!
//! Every operation is built from the error-free transformations in
//! [`super::eft`] and plain IEEE arithmetic, with no fused multiply-add, so
//! the bits are identical on every target. The algorithms are the classical
//! ones, confirmed against the Handbook of Floating-Point Arithmetic
//! (Muller et al., 2010): [`Dd::add`] is Algorithm 14.3 (p. 497, the most
//! accurate QD addition, attributed there to Briggs and Kahan) with its
//! renormalizations made unconditional, and [`Dd::mul`] and [`Dd::mul_f64`]
//! follow Dekker's multiplication, Algorithm 14.2 (p. 496).
//!
//! # The bounds, and who turns them into relative ones
//!
//! Each operation's bound below is **rigorous, derived here** from one
//! principle: every step is an error-free transformation (exact) except the
//! named plain roundings, and a plain rounding errs by at most u·|its exact
//! operand|, with u = 2⁻⁵³. The bounds hold for **every sign combination**;
//! no step has a precondition. Additions carry an *absolute* bound scaled
//! by the operands, because cancellation can make any relative bound
//! meaningless; each call site states how far its result can cancel below
//! its operands and converts the bound to a relative one in its budget.
//! Multiplications cannot cancel (|product| tracks |a|·|b| to within 1 + 2u),
//! so they carry unconditional relative bounds.
//!
//! [`Dd::from_pair`] renormalizes with the four-operation fast two-sum,
//! whose |hi| ≥ |lo| precondition holds **structurally** for the pair kinds
//! it is given: the output of a two-sum or two-product (|error| ≤ ½ulp(head)),
//! or such a head with corrections summing to at most a few u·|head|. Pairs
//! without that structure are renormalized with the unconditional two-sum
//! inside the operations themselves.

use super::eft::{fast_two_sum, two_product, two_sum};

/// A double-double value `hi + lo`, with |lo| ≤ ½ulp(hi) after
/// normalization.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Dd {
    pub(crate) hi: f64,
    pub(crate) lo: f64,
}

impl Dd {
    /// A double-double from one double, exactly.
    #[inline]
    pub(crate) const fn from_f64(a: f64) -> Self {
        Self { hi: a, lo: 0.0 }
    }

    /// A double-double from an exact pair whose head dominates: the output
    /// of a two-sum or two-product, or such a head with a correction of at
    /// most a few u·|head| folded in. That structure is the fast two-sum's
    /// precondition, so this renormalization is exact; a pair that might
    /// cancel instead goes through [`Dd::from_sum`].
    #[inline]
    pub(crate) const fn from_pair(hi: f64, lo: f64) -> Self {
        let (h, l) = fast_two_sum(hi, lo);
        Self { hi: h, lo: l }
    }

    /// A double-double from any two finite doubles, exactly: the
    /// six-operation two-sum has no precondition, so this is the
    /// renormalization for pairs whose relative magnitudes are unknown.
    #[inline]
    pub(crate) const fn from_sum(a: f64, b: f64) -> Self {
        let (h, l) = two_sum(a, b);
        Self { hi: h, lo: l }
    }

    /// Scaling by a power of two `p` (p = 2ᵏ passed as a double): exact
    /// while neither component over- or underflows, because multiplying by
    /// a power of two only shifts the exponent.
    #[inline]
    pub(crate) const fn scale(self, p: f64) -> Self {
        Self {
            hi: self.hi * p,
            lo: self.lo * p,
        }
    }

    /// Adds a double. **Bound:** the error is at most 2u²·(|self| + |b|),
    /// absolute, for every sign combination.
    ///
    /// The two-sums are exact, so the only error is the rounding of
    /// `e + self.lo`: at most u·|e + self.lo|, with |e| ≤ u·|s| ≤
    /// u·(|self.hi| + |b|) and |self.lo| ≤ u·|self.hi|, so at most
    /// 2u²·(|self| + |b|) after absorbing (1 + u) factors into the slack of
    /// the stated constant.
    #[inline]
    pub(crate) const fn add_f64(self, b: f64) -> Self {
        let (s, e) = two_sum(self.hi, b);
        Self::from_sum(s, e + self.lo)
    }

    /// Adds a double-double (Handbook Algorithm 14.3, p. 497, with the
    /// final renormalization unconditional). **Bound:** the error is at
    /// most 4u²·(|self| + |b|), absolute, for every sign combination.
    ///
    /// Both two-sums are exact, splitting the true sum into
    /// sh + sl + th + tl. The roundings are `c` (error ≤ u·|sl + th|, and
    /// |sl| ≤ u·|sh| ≤ u·(|self.hi| + |b.hi|), |th| ≤ |self.lo| + |b.lo| ≤
    /// u·(|self.hi| + |b.hi|), so ≤ 2u²·(|self| + |b|)) and `w` (error ≤
    /// u·|tl + vl|, with |tl| ≤ u·|th| and |vl| ≤ u·|vh| ≤ u·(1 + 3u)·
    /// (|self| + |b|), so ≤ 2u²·(|self| + |b|)). The renormalizing
    /// two-sums add nothing.
    #[inline]
    pub(crate) const fn add(self, b: Self) -> Self {
        let (sh, sl) = two_sum(self.hi, b.hi);
        let (th, tl) = two_sum(self.lo, b.lo);
        let c = sl + th;
        let (vh, vl) = two_sum(sh, c);
        let w = tl + vl;
        Self::from_sum(vh, w)
    }

    /// Multiplies by a double (Dekker's form, one cross term). **Bound:**
    /// the relative error is at most 3u², unconditionally.
    ///
    /// The two-product is exact: p + e = self.hi·b, and no term is
    /// dropped. The roundings are `self.lo·b` (≤ u·|self.lo·b| ≤
    /// u²·|self.hi·b|) and the fold `e + fl(self.lo·b)` (≤ u·(u + u)·
    /// |self.hi·b|). Relative to the product |self·b| ≥ |self.hi·b|·(1 − u),
    /// the total is below 3u². The renormalization's precondition holds:
    /// the folded term is at most 3u·|p|.
    #[inline]
    pub(crate) const fn mul_f64(self, b: f64) -> Self {
        let (p, e) = two_product(self.hi, b);
        Self::from_pair(p, e + self.lo * b)
    }

    /// Multiplies by a double-double (Handbook Algorithm 14.2, p. 496).
    /// **Bound:** the relative error is at most 7u², unconditionally.
    ///
    /// The two-product is exact. The roundings: the two cross products
    /// (each ≤ u·u·|self.hi·b.hi|), their sum (≤ u·2u·|self.hi·b.hi|), and
    /// the fold into `e` (≤ u·3u·|self.hi·b.hi|); the dropped term
    /// self.lo·b.lo is ≤ u²·|self.hi·b.hi|. Against |self·b| ≥
    /// |self.hi·b.hi|·(1 − 3u), the total stays below 7u². The
    /// renormalization's precondition holds: |e + cross| ≤ 4u·|p|.
    #[inline]
    pub(crate) const fn mul(self, b: Self) -> Self {
        let (p, e) = two_product(self.hi, b.hi);
        Self::from_pair(p, e + (self.hi * b.lo + self.lo * b.hi))
    }

    /// Divides by a double-double: one rounded quotient, then one Newton-style
    /// correction from the exact remainder. The algorithm is the classical
    /// long-division form (a rounded head quotient, an exact remainder, a
    /// correction quotient); its bound is derived here in full, as the
    /// addition's was, rather than cited.
    ///
    /// **Precondition, proven at each call site:** `b.hi` is nonzero and the
    /// quotient `self.hi/b.hi` and every intermediate (`q1·b.hi`, the
    /// remainder terms) stay normal, far from overflow and underflow. `tanh`,
    /// the first caller, divides E by E + 2 with E in (2⁻²⁷, 2⁵⁶), so every
    /// quantity sits between 2⁻³⁰ and 2⁵⁷ in magnitude.
    ///
    /// **Bound:** the relative error is at most 16u², under the precondition.
    ///
    /// Write a = self, b = the divisor, u = 2⁻⁵³. Step by step:
    /// - `q1` = fl(aₕ/bₕ): |q1 − aₕ/bₕ| ≤ u·|aₕ/bₕ|, so |aₕ − q1·bₕ| ≤ u·|aₕ|.
    /// - `two_product` is exact: p + e = q1·bₕ, |e| ≤ u·|p|.
    /// - `aₕ − p` is exact by Sterbenz's lemma: |p − q1·bₕ| ≤ u·(1 + u)·|aₕ|
    ///   and |q1·bₕ − aₕ| ≤ u·|aₕ| put p within (2u + u²)·|aₕ| of aₕ, so p and
    ///   aₕ share a sign and p/2 ≤ |aₕ| ≤ 2p in magnitude.
    /// - `t2` = fl(t1 − e): t1 − e = aₕ − q1·bₕ exactly, at most u·|aₕ|, so
    ///   the rounding is at most u²·|aₕ|.
    /// - `t3` = fl(t2 + aₗ): |t2| ≤ u·(1 + u)·|aₕ| and |aₗ| ≤ u·|aₕ|, so the
    ///   rounding is at most 2u²·(1 + u)·|aₕ|.
    /// - `c` = fl(q1·bₗ): |q1·bₗ| ≤ u·|q1·bₕ| ≤ u·(1 + u)·|aₕ|, so the
    ///   rounding is at most u²·(1 + u)·|aₕ|.
    /// - `r` = fl(t3 − c): |t3 − c| ≤ 3u·(1 + 3u)·|aₕ|, so the rounding is at
    ///   most 3u²·(1 + 3u)·|aₕ|.
    ///
    /// So r = R + η with R = (aₕ − q1·bₕ) + aₗ − q1·bₗ = a − q1·b exactly,
    /// |R| ≤ 3u·(1 + u)·|aₕ| and |η| ≤ 7u²·(1 + 3u)·|aₕ|. With
    /// q2 = fl(r/bₕ) = (R + η)·(1 + δ)/bₕ, |δ| ≤ u, and q1 + R/b = a/b
    /// exactly:
    ///
    /// ```text
    /// q1 + q2 − a/b = R·(1/bₕ − 1/b) + R·δ/bₕ + η·(1 + δ)/bₕ
    /// ```
    ///
    /// |1/bₕ − 1/b| = |bₗ|/(|bₕ|·|b|) ≤ u·(1 + u)/|b|, so the three terms are
    /// at most 3u², 3u², and 7u² of |a/b|, each times (1 + O(u)) factors
    /// (|aₕ|/|bₕ| ≤ |a/b|·(1 + 2u + O(u²)) among them): 13u²·(1 + O(u)),
    /// stated as 16u² with the factors absorbed. The renormalization is
    /// exact: |q2| ≤ (3u + 8u²)·(1 + u)·|a/b| ≤ 4u·|q1|, so the head
    /// dominates and [`Dd::from_pair`]'s precondition holds.
    #[inline]
    pub(crate) const fn div(self, b: Self) -> Self {
        let q1 = self.hi / b.hi;
        let (p, e) = two_product(q1, b.hi);
        let t1 = self.hi - p; // exact: Sterbenz
        let t2 = t1 - e;
        let t3 = t2 + self.lo;
        let r = t3 - q1 * b.lo;
        let q2 = r / b.hi;
        Self::from_pair(q1, q2)
    }

    /// The square root of a positive double-double: a multiply-only head
    /// ([`sqrt_head`]), then one correction from the exact remainder. As
    /// for [`Dd::div`], the algorithm is the classical one (an approximate
    /// head root, an exact remainder v − s₀², a Newton correction) and its
    /// bound is derived here in full rather than cited.
    ///
    /// **Precondition, proven at each call site:** self is normalized and
    /// positive, and `self.hi` is in [1, 2⁵⁷] ([`sqrt_head`]'s range), so
    /// its root and every intermediate stay normal, far from overflow and
    /// underflow. `asinh`, the first caller, takes the root of v = 1 + a²
    /// with a < 2²⁸, so v is in [1, 2⁵⁶] and every quantity sits between
    /// 2⁻¹⁰⁶ (the remainder terms) and 2⁵⁷.
    ///
    /// **Bound:** the relative error is at most 64u², under the
    /// precondition.
    ///
    /// Write v = self, u = 2⁻⁵³. The head `s0` = [`sqrt_head`]`(vₕ)` is
    /// s₀ = √vₕ·(1 + γ) with |γ| ≤ 6u. Step by step:
    /// - `two_product` is exact: p + e = s₀², |e| ≤ u·|p|.
    /// - `vₕ − p` is exact by Sterbenz's lemma: s₀² = vₕ·(1 + γ)² puts p
    ///   within (12u + 37u²)·vₕ of vₕ, so vₕ/2 ≤ p ≤ 2vₕ.
    /// - `t2` = fl(t1 − e): t1 − e = vₕ − s₀² exactly, at most 12.1u·vₕ,
    ///   so the rounding is at most 12.1u²·vₕ.
    /// - `r` = fl(t2 + vₗ): |t2| ≤ 12.2u·vₕ and |vₗ| ≤ u·vₕ, so the
    ///   rounding is at most 13.2u²·vₕ.
    ///
    /// So r = R + η with R = v − s₀² exactly, |R| ≤ 13.1u·vₕ and
    /// |η| ≤ 25.3u²·vₕ. `s1` = fl(r/(2s₀)) = (R + η)·(1 + δ)/(2s₀), |δ| ≤ u
    /// (2s₀ is exact). With x = R/s₀² (|x| ≤ 13.1u·(1 + 13u)), √v =
    /// s₀·√(1 + x) = s₀ + R/(2s₀) − s₀·x²/8 + ρ, |ρ| ≤ s₀·|x|³/16, so
    ///
    /// ```text
    /// s₀ + s₁ − √v = s₀·x²/8 − ρ + R·δ/(2s₀) + η·(1 + δ)/(2s₀)
    /// ```
    ///
    /// and relative to √v ≥ s₀·(1 − 6.1u) the terms are at most 21.5u²,
    /// O(u³), 6.6u² and 12.7u², each times (1 + O(u)): 40.8u²·(1 + O(u)),
    /// stated as 64u². The renormalization is exact: |s₁| ≤ 6.6u·(1 + O(u))·s₀,
    /// so the head dominates and [`Dd::from_pair`]'s precondition holds.
    #[inline]
    pub(crate) const fn square_root(self) -> Self {
        let s0 = sqrt_head(self.hi);
        let (p, e) = two_product(s0, s0);
        let t1 = self.hi - p; // exact: Sterbenz
        let t2 = t1 - e;
        let r = t2 + self.lo;
        let s1 = r / (2.0 * s0);
        Self::from_pair(s0, s1)
    }
}

/// A multiply-only head for [`Dd::square_root`]: √h within 6u relative,
/// for a normal h in [2⁻⁵⁰⁰, 2⁵⁰⁰] (the call sites pass v = 1 + a² in
/// [1, 2⁵⁶]; the self-checks go further down; the reduction below is exact
/// throughout and nothing can underflow).
///
/// # The bound
///
/// h = t·4^j exactly, with t in [1, 4): subtracting the even part 2j from
/// the exponent field changes only that field. The starting line
/// y₀ = 1 − t/8 lies within −12.5%..+8.9% of 1/√t on [1, 4): its relative
/// error e(t) = (1 − t/8)·√t − 1 has one interior extremum, at t = 8/3,
/// where e = +0.0887, with e(1) = −0.125 and e(4) = 0. Write eᵢ for yᵢ's
/// relative error against 1/√t. One Newton step y ← y·(1.5 − 0.5·t·y²)
/// maps e to −(3/2)e² − (1/2)e³ exactly, and its four rounded operations
/// (0.5·t is exact) perturb the result by at most 4.1u relatively, so
///
/// ```text
/// e_next ≤ 1.5·e²·(1 + |e|) + 4.1u.
/// ```
///
/// From e₀ ≤ 0.125: e₁ ≤ 0.0264, e₂ ≤ 0.00108, e₃ ≤ 1.76·10⁻⁶,
/// e₄ ≤ 4.7·10⁻¹², e₅ ≤ 4.2u. The head fl(t·y₅) adds one more rounding
/// and the factor 2^j is exact, so the result is √h·(1 + γ) with
/// |γ| ≤ 5.3u, stated as 6u.
///
/// The crate's correctly rounded `sqrt` is not used here: its integer
/// phase buys correct rounding of the head, which [`Dd::square_root`]'s
/// correction step does not need.
#[inline]
#[allow(
    clippy::many_single_char_names,
    reason = "e, j and t are the derivation's own symbols"
)]
const fn sqrt_head(h: f64) -> f64 {
    let bits = h.to_bits();
    #[allow(clippy::cast_possible_wrap, reason = "the field is 523..=1523")]
    let e = ((bits >> 52) as i64) - 1023;
    let j = if e >= 0 { e / 2 } else { (e - 1) / 2 }; // floor(e/2)
    #[allow(clippy::cast_possible_wrap, clippy::cast_sign_loss)]
    // Shifting the exponent field by the even amount 2j is exact; for j < 0
    // the signed subtraction adds. The result's field is 1023 or 1024.
    let t = f64::from_bits((bits as i64 - ((2 * j) << 52)) as u64);
    let mut y = 1.0 - 0.125 * t;
    let mut i = 0;
    while i < 5 {
        y = y * (1.5 - 0.5 * t * y * y);
        i += 1;
    }
    #[allow(clippy::cast_sign_loss, reason = "j + 1023 is in 773..=1273")]
    let scale = f64::from_bits(((j + 1023) as u64) << 52); // 2^j, exact
    (t * y) * scale
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::Dd;
    use crate::primitives::exact::Exact;

    /// A deterministic xorshift64* stream, so failures reproduce.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }

        /// A finite double with exponent in [-30, 30] and random significand
        /// and sign.
        fn double(&mut self) -> f64 {
            let e = 993 + self.next() % 61; // biased exponent 993..=1053
            f64::from_bits(
                (e << 52) | (self.next() & 0x000F_FFFF_FFFF_FFFF) | ((self.next() & 1) << 63),
            )
        }
    }

    /// Adds ±d to the accumulator exactly: hi + lo is an exact two-term
    /// sum of doubles.
    fn dd_into(acc: &mut Exact, d: Dd, negate: bool) {
        acc.add_f64(d.hi, negate);
        acc.add_f64(d.lo, negate);
    }

    /// ⌊log₂ |v|⌋ of the true value that `true_value` adds, or `None`
    /// when it is zero.
    fn exponent_of(true_value: &dyn Fn(&mut Exact, bool)) -> Option<i64> {
        let mut acc = Exact::zero();
        true_value(&mut acc, false);
        acc.exponent()
    }

    /// ⌊log₂ |got − v|⌋ for the true value v, or `None` when the
    /// operation was exact. Both sides are held exactly in the crate's
    /// accumulator: v is a sum of doubles and of products of doubles, so no
    /// rounding enters the reference.
    fn error_exponent(got: Dd, true_value: &dyn Fn(&mut Exact, bool)) -> Option<i64> {
        let mut acc = Exact::zero();
        dd_into(&mut acc, got, false);
        true_value(&mut acc, true);
        acc.exponent()
    }

    /// Asserts the stated absolute bound of the additions: the error's
    /// exponent sits at least 102 below the larger operand's
    /// (4u²·(|a| + |b|) < 2^(max exponent − 102)), for every sign
    /// combination, cancellation included.
    fn assert_add_bound(got: Dd, true_value: &dyn Fn(&mut Exact, bool), op_exp: i64, what: &str) {
        if let Some(err) = error_exponent(got, true_value) {
            assert!(
                err <= op_exp - 102,
                "{what}: error exponent {err} against operand exponent {op_exp}"
            );
        }
    }

    /// Asserts the stated relative bound of the multiplications: the
    /// error's exponent sits at least 103 below the value's
    /// (7u²·|v| < 2^(value exponent + 1 − 103)).
    fn assert_mul_bound(got: Dd, true_value: &dyn Fn(&mut Exact, bool), what: &str) {
        if let Some(err) = error_exponent(got, true_value) {
            let want = exponent_of(true_value)
                .unwrap_or_else(|| panic!("{what}: zero product with nonzero error"));
            assert!(
                err <= want - 103,
                "{what}: error exponent {err} against value exponent {want}"
            );
        }
    }

    /// The larger of two dd operands' exponents.
    fn max_exponent(a: Dd, b: Dd) -> i64 {
        let ea = exponent_of(&|acc, neg| dd_into(acc, a, neg)).unwrap_or(i64::MIN);
        let eb = exponent_of(&|acc, neg| dd_into(acc, b, neg)).unwrap_or(i64::MIN);
        ea.max(eb)
    }

    #[test]
    fn dd_add_and_mul_stay_within_their_stated_bounds() {
        let mut rng = Rng(0x00D1_CE5E_ED00_0001);
        for _ in 0..2000 {
            let a = Dd::from_pair(
                rng.double(),
                rng.double() * f64::from_bits((1023_u64 - 55) << 52),
            );
            let b = Dd::from_pair(
                rng.double(),
                rng.double() * f64::from_bits((1023_u64 - 55) << 52),
            );
            let c = rng.double();
            let cd = Dd::from_f64(c);
            assert_add_bound(
                a.add(b),
                &|acc, neg| {
                    dd_into(acc, a, neg);
                    dd_into(acc, b, neg);
                },
                max_exponent(a, b),
                "add",
            );
            assert_add_bound(
                a.add_f64(c),
                &|acc, neg| {
                    dd_into(acc, a, neg);
                    acc.add_f64(c, neg);
                },
                max_exponent(a, cd),
                "add_f64",
            );
            assert_mul_bound(
                a.mul(b),
                &|acc, neg| {
                    acc.add_product(a.hi, b.hi, neg);
                    acc.add_product(a.hi, b.lo, neg);
                    acc.add_product(a.lo, b.hi, neg);
                    acc.add_product(a.lo, b.lo, neg);
                },
                "mul",
            );
            assert_mul_bound(
                a.mul_f64(c),
                &|acc, neg| {
                    acc.add_product(a.hi, c, neg);
                    acc.add_product(a.lo, c, neg);
                },
                "mul_f64",
            );
        }
    }

    /// The additions under deliberate deep cancellation: operands built so
    /// the high parts annihilate, where the sloppy one-two-sum form loses
    /// its bound. The absolute bound must still hold.
    #[test]
    fn dd_add_bound_survives_deep_cancellation() {
        let mut rng = Rng(0xCAFE_F00D_0000_0001);
        for _ in 0..2000 {
            let hi = rng.double();
            let a = Dd::from_pair(hi, rng.double() * f64::from_bits((1023_u64 - 55) << 52));
            // b.hi within one ulp of -a.hi, b.lo fighting a.lo too.
            #[allow(
                clippy::cast_possible_wrap,
                clippy::cast_sign_loss,
                reason = "bit-adjacent nudge"
            )]
            let bh =
                f64::from_bits(((-hi).to_bits() as i64 + ((rng.next() % 3) as i64 - 1)) as u64);
            let b = Dd::from_pair(
                bh,
                -a.lo + rng.double() * f64::from_bits((1023_u64 - 80) << 52),
            );
            let op = max_exponent(a, b);
            assert_add_bound(
                a.add(b),
                &|acc, neg| {
                    dd_into(acc, a, neg);
                    dd_into(acc, b, neg);
                },
                op,
                "add under cancellation",
            );
            assert_add_bound(
                a.add_f64(bh),
                &|acc, neg| {
                    dd_into(acc, a, neg);
                    acc.add_f64(bh, neg);
                },
                op,
                "add_f64 under cancellation",
            );
        }
    }

    /// The division's stated error exponent: 16u²·|a| < 2^(a's exponent − 101),
    /// the derived bound of [`Dd::div`]. Lowering it by 8 bits makes the
    /// self-check fail, which shows the check would catch an understated
    /// bound.
    const DIV_ERR_SHIFT: i64 = 101;

    /// Q·b − a is a sum of four products of doubles and the two parts of −a,
    /// so the crate's exact accumulator holds it with no rounding; its
    /// exponent against a's checks the derived relative bound, since
    /// |Q − a/b| ≤ 16u²·|a/b| exactly when |Q·b − a| ≤ 16u²·|a|.
    fn assert_div_bound(q: Dd, a: Dd, b: Dd, what: &str) {
        let mut acc = Exact::zero();
        acc.add_product(q.hi, b.hi, false);
        acc.add_product(q.hi, b.lo, false);
        acc.add_product(q.lo, b.hi, false);
        acc.add_product(q.lo, b.lo, false);
        acc.add_f64(a.hi, true);
        acc.add_f64(a.lo, true);
        if let Some(err) = acc.exponent() {
            let a_exp = exponent_of(&|t, neg| dd_into(t, a, neg)).expect("nonzero numerator");
            assert!(
                err <= a_exp - DIV_ERR_SHIFT,
                "{what}: error exponent {err} against numerator exponent {a_exp}"
            );
        }
    }

    #[test]
    fn dd_div_stays_within_its_stated_bound() {
        let mut rng = Rng(0x00D1_CE5E_ED00_0002);
        for _ in 0..1000 {
            let a = Dd::from_pair(
                rng.double(),
                rng.double() * f64::from_bits((1023_u64 - 55) << 52),
            );
            let b = Dd::from_pair(
                rng.double(),
                rng.double() * f64::from_bits((1023_u64 - 55) << 52),
            );
            assert_div_bound(a.div(b), a, b, "div on dense pairs");
        }
    }

    /// The adversarial operands of the derivation: denominators within a few
    /// ulps of a power of two, where the head quotient's rounding is worst,
    /// and numerators whose low part is at its largest, half an ulp of the
    /// head.
    #[test]
    fn dd_div_bound_holds_at_adversarial_operands() {
        let mut rng = Rng(0xCAFE_F00D_0000_0002);
        let half_ulp = f64::from_bits((1023_u64 - 53) << 52); // 2^-53
        for _ in 0..1000 {
            let ah = rng.double();
            // a.lo just under half an ulp of a.hi, both signs.
            let al = ah * half_ulp * if rng.next() & 1 == 0 { 0.999 } else { -0.999 };
            let a = Dd::from_pair(ah, al);
            // b.hi a power of two nudged by up to 2 ulps either way.
            let e = 993 + rng.next() % 61;
            #[allow(
                clippy::cast_possible_wrap,
                clippy::cast_sign_loss,
                reason = "bit-adjacent nudge"
            )]
            let bh = f64::from_bits(((e << 52) as i64 + ((rng.next() % 5) as i64 - 2)) as u64);
            let b = Dd::from_pair(bh, bh * half_ulp * 0.5);
            assert_div_bound(a.div(b), a, b, "div near powers of two");
        }
    }

    /// The square root's stated error exponent: |S − √v| ≤ 64u²·√v gives
    /// |S² − v| = |S − √v|·|S + √v| ≤ 128u²·v·(1 + O(u²)) < 2^(v's exponent
    /// − 98). Raising it by 8 bits makes the self-check fail, which shows
    /// the check would catch an understated bound.
    const SQRT_ERR_SHIFT: i64 = 98;

    /// S² − v is a sum of four products of doubles and the two parts of −v,
    /// held exactly by the crate's accumulator; its exponent against v's
    /// checks the derived relative bound.
    fn assert_sqrt_bound(s: Dd, v: Dd, what: &str) {
        let mut acc = Exact::zero();
        acc.add_product(s.hi, s.hi, false);
        acc.add_product(s.hi, s.lo, false);
        acc.add_product(s.lo, s.hi, false);
        acc.add_product(s.lo, s.lo, false);
        acc.add_f64(v.hi, true);
        acc.add_f64(v.lo, true);
        if let Some(err) = acc.exponent() {
            let v_exp = exponent_of(&|t, neg| dd_into(t, v, neg)).expect("nonzero radicand");
            assert!(
                err <= v_exp - SQRT_ERR_SHIFT,
                "{what}: error exponent {err} against radicand exponent {v_exp}"
            );
        }
    }

    /// `Dd::square_root` within its stated 64u² on 1,000 dense positive operands.
    #[test]
    fn dd_sqrt_stays_within_its_stated_bound() {
        let mut rng = Rng(0x00D1_CE5E_ED00_0004);
        for _ in 0..1000 {
            let h = rng.double().abs();
            let v = Dd::from_pair(h, h * rng.double() * f64::from_bits((1023_u64 - 84) << 52));
            assert_sqrt_bound(v.square_root(), v, "sqrt on dense operands");
        }
    }

    /// The adversarial operands of the derivation: radicands within a few
    /// ulps of a power of four (where the head root's rounding is worst and
    /// the root sits at a binade edge) and on either side of one, and low
    /// parts at their largest, half an ulp of the head, both signs.
    #[test]
    fn dd_sqrt_bound_holds_at_adversarial_operands() {
        let mut rng = Rng(0xCAFE_F00D_0000_0004);
        let half_ulp = f64::from_bits((1023_u64 - 53) << 52); // 2^-53
        for _ in 0..1000 {
            // An odd biased exponent is an even unbiased one: a power of four.
            let e = 2 * (497 + rng.next() % 30) + 1;
            #[allow(
                clippy::cast_possible_wrap,
                clippy::cast_sign_loss,
                reason = "bit-adjacent nudge"
            )]
            let h = f64::from_bits(((e << 52) as i64 + ((rng.next() % 9) as i64 - 4)) as u64);
            let l = h * half_ulp * if rng.next() & 1 == 0 { 0.999 } else { -0.999 };
            let v = Dd::from_pair(h, l);
            assert_sqrt_bound(v.square_root(), v, "sqrt near powers of four");
        }
    }

    #[test]
    fn dd_from_pair_normalizes_the_low_part() {
        // After from_pair, hi is the rounded sum and lo the residue:
        // adding them back in a double changes nothing.
        let cases = [
            (1.0, f64::from_bits((1023_u64 - 53) << 52)), // 1 + 2^-53 (a half-ulp)
            (3.0, -f64::from_bits((1023_u64 - 51) << 52)), // overlapping negative low
            (1.5e300, 1.0),
            (-2.0, f64::from_bits(1)), // the smallest subnormal
        ];
        for (hi, lo) in cases {
            let d = Dd::from_pair(hi, lo);
            assert_eq!((d.hi + d.lo).to_bits(), d.hi.to_bits(), "({hi:e}, {lo:e})");
        }
    }
}
