// src/algebraic/powers/engine.rs

//! The fixed-width integer engine behind the integer-power family: a
//! 2,048-bit unsigned integer, exact where the integers fit and truncating,
//! with a counted shift, where they don't.
//!
//! # The number
//!
//! [`Nat`] holds `L` limbs of 64 bits, least significant first, with a
//! used-limb count, so every loop runs over the operands' actual length
//! rather than the full width. [`Big`] is the 32-limb (2,048-bit) operand
//! and [`Product`] the 64-limb buffer a full product of two operands needs.
//! There is no allocation and no recursion, and every loop has a fixed
//! bound.
//!
//! # Exact operations
//!
//! [`mul`] forms the full product of two operands; shifts, comparison,
//! subtraction, bit length, and the top-bits window ([`Nat::top64`]) are
//! exact. [`div_pow2`] divides a power of two by an operand of at most
//! [`DIV_MAX_BITS`] bits by restoring division, giving a 55-bit quotient
//! and whether the remainder is nonzero: enough for one correct rounding
//! of the quotient at any precision up to 53 bits.
//!
//! # Truncation, and its bound
//!
//! [`power`] raises an odd integer M to the power N by the iterated
//! product of Kornerup, Lauter, Lefèvre, Louvet, and Muller (Computing
//! Correctly Rounded Integer Powers in Floating-Point Arithmetic, ACM
//! TOMS 37(1), 2010, Algorithm 5, p. 4:9; Handbook of Floating-Point
//! Arithmetic, Muller et al., 2010, Algorithm 5.5, p. 178). After each
//! product, if the product has more than `cap` bits, it is truncated
//! toward zero to its top `cap` bits and the dropped bit count is added to
//! a shift. A product of L > `cap` bits is at least 2^(L−1), and the
//! dropped part is below 2^(L−cap), so each truncation multiplies the
//! value by a factor in (1 − 2^(1−cap), 1]. A product that fits is kept
//! whole.
//!
//! The induction of Kornerup et al. Theorem 3 (p. 4:9; Handbook Theorem
//! 25, p. 179) then applies with η = 2^(1−cap): the computed value is
//! M^N·(1 + α) with |α| ≤ (1 + η)^(N−1) − 1. Every factor is at most 1,
//! so α ≤ 0 and the result is a lower bound. For N < 2⁶³ and cap ≥ 1,984,
//! (N − 1)·η < 2^(64−cap) ≤ 2⁻¹⁹²⁰, so (1 + η)^(N−1) − 1 ≤
//! (N − 1)·η/(1 − (N − 1)·η) < 2^(65−cap). The function also reports
//! whether any truncation dropped a nonzero bit; when none did, the result
//! is M^N exactly.
//!
//! When M^N has at most `cap` bits, every intermediate M^k (k ≤ N) does
//! too, so nothing is truncated and the result is exact.

#![allow(
    clippy::many_single_char_names,
    reason = "a, b, p, q, r, k, m, n and s are the derivations' own symbols"
)]
#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "limb indices and shift counts below 2¹³, and the low limb of a u128, argued at each site"
)]

/// Limbs in the operand: 32 × 64 = 2,048 bits.
pub(super) const LIMBS: usize = 32;

/// The operand's width in bits.
pub(super) const BITS: u64 = 2048;

/// The largest divisor [`div_pow2`] accepts: the dividend 2^(L+53) and the
/// shifted divisor P·2⁵⁴ must both fit in [`BITS`] bits.
pub(super) const DIV_MAX_BITS: u64 = BITS - 54;

/// An unsigned integer of `L` 64-bit limbs, least significant first.
/// `len` is the number of limbs up to and including the highest nonzero
/// one (0 for zero); limbs at and above `len` are zero.
#[derive(Clone, Copy)]
pub(super) struct Nat<const L: usize> {
    limb: [u64; L],
    len: usize,
}

/// The 2,048-bit operand.
pub(super) type Big = Nat<LIMBS>;

/// The 4,096-bit product buffer.
pub(super) type Product = Nat<{ 2 * LIMBS }>;

impl<const L: usize> Nat<L> {
    /// Zero.
    pub(super) const ZERO: Self = Self {
        limb: [0; L],
        len: 0,
    };

    /// The integer `v`.
    pub(super) const fn from_u64(v: u64) -> Self {
        let mut r = Self::ZERO;
        r.limb[0] = v;
        r.len = if v == 0 { 0 } else { 1 };
        r
    }

    /// 2ᵏ, for k < 64·L.
    pub(super) const fn pow2(k: u64) -> Self {
        let mut r = Self::ZERO;
        #[allow(clippy::cast_possible_truncation, reason = "k < 64·L")]
        let q = (k / 64) as usize;
        if q < L {
            r.limb[q] = 1 << (k % 64);
            r.len = q + 1;
        }
        r
    }

    /// Recomputes `len` after the limbs changed.
    const fn trim(&mut self) {
        let mut n = L;
        while n > 0 && self.limb[n - 1] == 0 {
            n -= 1;
        }
        self.len = n;
    }

    /// Whether the value is zero.
    pub(super) const fn is_zero(&self) -> bool {
        self.len == 0
    }

    /// The number of significant bits (0 for zero).
    pub(super) const fn bit_len(&self) -> u64 {
        if self.len == 0 {
            0
        } else {
            64 * (self.len as u64 - 1) + (64 - self.limb[self.len - 1].leading_zeros() as u64)
        }
    }

    /// Whether any bit below position k is set.
    pub(super) const fn any_below(&self, k: u64) -> bool {
        let mut i = 0;
        while i < self.len {
            let base = 64 * i as u64;
            if base >= k {
                return false;
            }
            let lim = k - base;
            let mask = if lim >= 64 { u64::MAX } else { (1 << lim) - 1 };
            if self.limb[i] & mask != 0 {
                return true;
            }
            i += 1;
        }
        false
    }

    /// ⌊self / 2ᵏ⌋.
    #[cfg(test)]
    pub(super) const fn shr(&self, k: u64) -> Self {
        let mut r = Self::ZERO;
        #[allow(clippy::cast_possible_truncation, reason = "a limb count")]
        let q = if k / 64 > L as u64 {
            L
        } else {
            (k / 64) as usize
        };
        let s = (k % 64) as u32;
        let mut i = 0;
        while i + q < self.len {
            let lo = self.limb[i + q] >> s;
            let hi = if s == 0 || i + q + 1 >= self.len {
                0
            } else {
                self.limb[i + q + 1] << (64 - s)
            };
            r.limb[i] = lo | hi;
            i += 1;
        }
        r.trim();
        r
    }

    /// self·2ᵏ. **Precondition:** `bit_len` + k ≤ 64·L, so no set bit moves
    /// past the top limb; the callers prove it at each site.
    pub(super) const fn shl(&self, k: u64) -> Self {
        let mut r = Self::ZERO;
        #[allow(clippy::cast_possible_truncation, reason = "a limb count")]
        let q = if k / 64 > L as u64 {
            L
        } else {
            (k / 64) as usize
        };
        let s = (k % 64) as u32;
        let mut i = 0;
        while i < self.len && i + q < L {
            r.limb[i + q] |= self.limb[i] << s;
            if s != 0 && i + q + 1 < L {
                r.limb[i + q + 1] = self.limb[i] >> (64 - s);
            }
            i += 1;
        }
        r.trim();
        r
    }

    /// −1, 0, or 1 as self is below, equal to, or above `other`.
    pub(super) const fn cmp(&self, other: &Self) -> i32 {
        if self.len != other.len {
            return if self.len < other.len { -1 } else { 1 };
        }
        let mut i = self.len;
        while i > 0 {
            i -= 1;
            if self.limb[i] != other.limb[i] {
                return if self.limb[i] < other.limb[i] { -1 } else { 1 };
            }
        }
        0
    }

    /// self += other. **Precondition:** the sum fits in 64·L bits; the
    /// caller proves it at its site.
    pub(super) const fn add_assign(&mut self, other: &Self) {
        let n = if self.len > other.len {
            self.len
        } else {
            other.len
        };
        let mut carry = 0_u64;
        let mut i = 0;
        while i < n {
            let (s1, c1) = self.limb[i].overflowing_add(other.limb[i]);
            let (s2, c2) = s1.overflowing_add(carry);
            self.limb[i] = s2;
            carry = (c1 | c2) as u64;
            i += 1;
        }
        if carry != 0 && n < L {
            self.limb[n] = carry;
        }
        self.trim();
    }

    /// self −= other. **Precondition:** self ≥ other.
    pub(super) const fn sub_assign(&mut self, other: &Self) {
        let mut borrow = 0_u64;
        let mut i = 0;
        while i < self.len {
            let (d1, b1) = self.limb[i].overflowing_sub(other.limb[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            self.limb[i] = d2;
            borrow = (b1 | b2) as u64;
            i += 1;
        }
        self.trim();
    }

    /// self·m, exactly. **Precondition:** the product fits in 64·L bits;
    /// the caller proves it at its site.
    pub(super) const fn mul_u64(&self, m: u64) -> Self {
        let mut r = Self::ZERO;
        let mut carry = 0_u64;
        let mut i = 0;
        while i < self.len {
            // At most (2⁶⁴ − 1)² + (2⁶⁴ − 1) < 2¹²⁸: no overflow.
            let t = (self.limb[i] as u128) * (m as u128) + carry as u128;
            r.limb[i] = t as u64; // the low limb
            carry = (t >> 64) as u64;
            i += 1;
        }
        if carry != 0 && self.len < L {
            r.limb[self.len] = carry;
        }
        r.trim();
        r
    }

    /// 2ᵏ − self, exactly. **Preconditions:** 1 ≤ self ≤ 2ᵏ and
    /// k ≤ 64·L. For k = 64·L, 2ᵏ itself doesn't fit, so the difference is
    /// formed as the complement of self within the width, plus one.
    pub(super) const fn pow2_minus(&self, k: u64) -> Self {
        if k < 64 * L as u64 {
            let mut r = Self::pow2(k);
            r.sub_assign(self);
            return r;
        }
        let mut r = Self::ZERO;
        let mut carry = 1_u64;
        let mut i = 0;
        while i < L {
            let (s, c) = (!self.limb[i]).overflowing_add(carry);
            r.limb[i] = s;
            carry = c as u64;
            i += 1;
        }
        r.trim();
        r
    }

    /// self = ⌊self/2⌋.
    pub(super) const fn shr1_assign(&mut self) {
        let mut i = 0;
        while i < self.len {
            let hi = if i + 1 < self.len {
                self.limb[i + 1] << 63
            } else {
                0
            };
            self.limb[i] = (self.limb[i] >> 1) | hi;
            i += 1;
        }
        self.trim();
    }

    /// The 64 bits from bit k up: ⌊self/2ᵏ⌋ mod 2⁶⁴.
    pub(super) const fn bits_at(&self, k: u64) -> u64 {
        let q = (k / 64) as usize;
        let s = (k % 64) as u32;
        let lo = if q < self.len { self.limb[q] >> s } else { 0 };
        let hi = if s != 0 && q + 1 < self.len {
            self.limb[q + 1] << (64 - s)
        } else {
            0
        };
        lo | hi
    }

    /// The top 64 bits as an integer w, the shift s with
    /// w·2ˢ ≤ self < (w + 1)·2ˢ, and whether self > w·2ˢ. A value of at
    /// most 64 bits is returned whole with s = 0.
    pub(super) const fn top64(&self) -> (u64, u64, bool) {
        let n = self.bit_len();
        if n <= 64 {
            return (self.limb[0], 0, false);
        }
        let s = n - 64;
        (self.bits_at(s), s, self.any_below(s))
    }
}

/// The full product of two operands, exact, written into `r`.
#[inline(never)]
pub(super) const fn mul_into(a: &Big, b: &Big, r: &mut Product) {
    let mut k = 0;
    while k < 2 * LIMBS {
        r.limb[k] = 0;
        k += 1;
    }
    let mut i = 0;
    while i < a.len {
        let ai = a.limb[i] as u128;
        let mut carry = 0_u64;
        let mut j = 0;
        while j < b.len {
            // At most (2⁶⁴ − 1)² + 2·(2⁶⁴ − 1) = 2¹²⁸ − 1: no overflow.
            let t = ai * (b.limb[j] as u128) + (r.limb[i + j] as u128) + (carry as u128);
            r.limb[i + j] = t as u64; // the low limb
            carry = (t >> 64) as u64;
            j += 1;
        }
        r.limb[i + b.len] = carry;
        i += 1;
    }
    r.trim();
}

/// The product truncated toward zero to at most `cap` bits (cap ≤
/// [`BITS`]), written into `r`: returns the number of bits dropped and
/// whether a dropped bit was nonzero.
const fn narrow_into(p: &Product, cap: u64, r: &mut Big) -> (u64, bool) {
    let d = p.bit_len().saturating_sub(cap);
    let q = (d / 64) as usize;
    let s = (d % 64) as u32;
    let mut i = 0;
    while i < LIMBS {
        let lo = if i + q < p.len { p.limb[i + q] >> s } else { 0 };
        let hi = if s != 0 && i + q + 1 < p.len {
            p.limb[i + q + 1] << (64 - s)
        } else {
            0
        };
        r.limb[i] = lo | hi;
        i += 1;
    }
    r.trim();
    (d, p.any_below(d))
}

/// M^N by the iterated product, truncated to `cap` bits wherever a product
/// is longer (module docs): returns P and s with P·2ˢ = M^N·(1 + α),
/// −((1 + 2^(1−cap))^(N−1) − 1) ≤ α ≤ 0, which is above −2^(65−cap) for
/// N < 2⁶³ and cap ≥ 1,984, and whether any truncation was inexact (α = 0
/// exactly when it is false). **Preconditions:** M ≥ 1, N ≥ 1,
/// 64 ≤ cap ≤ [`BITS`]; the callers in this crate pass cap ≥ 1,984.
///
/// The two running values and one product buffer are the only large
/// locals: each product is formed in the buffer and narrowed back into the
/// value it replaces.
#[inline(never)]
pub(super) const fn power(m: u64, n: u64, cap: u64) -> (Big, i128, bool) {
    power_from(Big::from_u64(m), n, cap)
}

/// [`power`] for a base B of more than 64 bits: B^N, with the same bound
/// and the same report. **Preconditions:** B ≥ 1 with at most `cap` bits,
/// N ≥ 1, 64 ≤ cap ≤ [`BITS`]. B is exact, so the bound counts only the
/// products, as for [`power`].
#[inline(never)]
pub(super) const fn power_big(b: &Big, n: u64, cap: u64) -> (Big, i128, bool) {
    power_from(*b, n, cap)
}

/// The iterated product shared by [`power`] and [`power_big`], inlined
/// into each so that neither frame holds a second copy of the base.
#[allow(
    clippy::inline_always,
    reason = "inlined into both entry points so the base is built in place, keeping the stack as measured"
)]
#[inline(always)]
const fn power_from(base: Big, n: u64, cap: u64) -> (Big, i128, bool) {
    let mut u = base;
    let mut su: i128 = 0;
    let mut h = Big::ZERO;
    let mut sh: i128 = 0;
    let mut have_h = false;
    let mut inexact = false;
    let mut prod = Product::ZERO;
    let mut i = n;
    while i > 1 {
        if i & 1 == 1 {
            if have_h {
                mul_into(&h, &u, &mut prod);
                let (d, x) = narrow_into(&prod, cap, &mut h);
                sh += su + d as i128;
                inexact |= x;
            } else {
                h = u;
                sh = su;
                have_h = true;
            }
        }
        mul_into(&u, &u, &mut prod);
        let (d, x) = narrow_into(&prod, cap, &mut u);
        su = 2 * su + d as i128;
        inexact |= x;
        i >>= 1;
    }
    if have_h {
        mul_into(&h, &u, &mut prod);
        let (d, x) = narrow_into(&prod, cap, &mut h);
        (h, sh + su + d as i128, inexact | x)
    } else {
        (u, su, inexact)
    }
}

/// ⌊2ᴷ/P⌋ with K = L + 53, L the bit length of P, by restoring division: returns the
/// quotient q, K, and whether the remainder is nonzero. **Precondition:**
/// P ≥ 1 with at most [`DIV_MAX_BITS`] bits.
///
/// P ≥ 2^(L−1), so 2ᴷ/P ≤ 2⁵⁴ and q has at most 55
/// bits; P > 2^(L−1) unless P is a power of two, and then q = 2⁵⁴. Either
/// way q ≥ 2^(K−L) = 2⁵³ has at least 54 bits, 53 plus a guard, and the
/// remainder flag supplies the sticky bit, so the rounding of q with that
/// flag is the correct rounding of 2ᴷ/P at any precision up to 53. The
/// dividend 2ᴷ has L + 54 ≤ [`BITS`] bits, and the first shifted divisor
/// P·2⁵⁴ has L + 54 bits, so every value fits. The invariant r < P·2^(i+1)
/// before step i holds initially (2ᴷ < 2^(L+54) ≤ P·2⁵⁵) and is kept by
/// each step, so 55 steps leave 0 ≤ r < P.
#[inline(never)]
pub(super) const fn div_pow2(p: &Big) -> (u64, u64, bool) {
    let k = p.bit_len() + 53;
    let mut r = Big::pow2(k);
    let mut d = p.shl(54);
    let mut q = 0_u64;
    let mut i = 0;
    while i < 55 {
        q <<= 1;
        if r.cmp(&d) >= 0 {
            r.sub_assign(&d);
            q |= 1;
        }
        d.shr1_assign();
        i += 1;
    }
    (q, k, !r.is_zero())
}

#[cfg(test)]
mod tests {
    use super::{
        BITS, Big, DIV_MAX_BITS, LIMBS, Nat, Product, div_pow2, mul_into, power, power_big,
    };

    fn mul(a: &Big, b: &Big) -> Product {
        let mut r = Product::ZERO;
        // Start from a dirty buffer: the product must not depend on it.
        r.limb = [0xA5A5_A5A5_A5A5_A5A5; 64];
        mul_into(a, b, &mut r);
        r
    }

    impl<const L: usize> Nat<L> {
        fn sub(&self, other: &Self) -> Self {
            let mut r = *self;
            r.sub_assign(other);
            r
        }
    }

    /// A test-only sum, for checking quotients and remainders.
    fn add<const L: usize>(a: &Nat<L>, b: &Nat<L>) -> Nat<L> {
        let mut r = Nat::<L>::ZERO;
        let mut carry = 0_u128;
        for i in 0..L {
            let t = u128::from(a.limb[i]) + u128::from(b.limb[i]) + carry;
            r.limb[i] = t as u64;
            carry = t >> 64;
        }
        assert_eq!(carry, 0, "sum overflowed the width");
        r.trim();
        r
    }

    /// 2ᵏ − 1 in L limbs.
    fn ones<const L: usize>(k: u64) -> Nat<L> {
        let p = Nat::<L>::pow2(k);
        if k as usize >= 64 * L {
            let mut r = Nat::<L>::ZERO;
            r.limb = [u64::MAX; L];
            r.trim();
            return r;
        }
        p.sub(&Nat::<L>::from_u64(1))
    }

    fn big_of(v: u128) -> Big {
        let lo = Big::from_u64(v as u64);
        let hi = Big::from_u64((v >> 64) as u64).shl(64);
        add(&lo, &hi)
    }

    fn widen(a: &Big) -> Product {
        let mut r = Product::ZERO;
        r.limb[..32].copy_from_slice(&a.limb);
        r.trim();
        r
    }

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn big(&mut self, limbs: usize) -> Big {
            let mut r = Big::ZERO;
            for i in 0..limbs {
                r.limb[i] = self.next();
            }
            r.trim();
            r
        }
    }

    #[test]
    fn engine_full_width_product_is_exact() {
        // (2²⁰⁴⁸ − 1)² = 2⁴⁰⁹⁶ − 2²⁰⁴⁹ + 1: limb 0 is 1, limbs 1..31 are 0,
        // limb 32 is 2⁶⁴ − 2 (bit 2048 clear, the rest set), limbs 33..63
        // all set. Every column carries.
        let a = ones::<32>(BITS);
        assert_eq!(a.bit_len(), BITS);
        let p = mul(&a, &a);
        assert_eq!(p.bit_len(), 2 * BITS);
        assert_eq!(p.limb[0], 1);
        assert!(p.limb[1..32].iter().all(|&l| l == 0));
        assert_eq!(p.limb[32], u64::MAX - 1);
        assert!(p.limb[33..64].iter().all(|&l| l == u64::MAX));
    }

    #[test]
    fn engine_products_carry_across_every_limb() {
        // (2ᵏ − 1)·(2ᵏ + 1) = 2²ᵏ − 1 for every limb boundary k = 64·i, so
        // the carries ripple through the whole partial-product column.
        for i in 1..=32 {
            let k = 64 * i as u64;
            let a = ones::<32>(k);
            let b = if k < BITS {
                add(&ones::<32>(k), &Big::from_u64(2))
            } else {
                continue;
            };
            let p = mul(&a, &b);
            assert_eq!(p.cmp(&ones::<64>(2 * k)), 0, "k = {k}");
        }
        // Small products against native arithmetic.
        let mut rng = Rng(7);
        for _ in 0..2000 {
            let x = u128::from(rng.next());
            let y = u128::from(rng.next());
            let p = mul(&big_of(x), &big_of(y));
            let want = widen(&big_of(x * y));
            assert_eq!(p.cmp(&want), 0);
        }
    }

    #[test]
    fn engine_shifts_move_every_bit_exactly() {
        let mut rng = Rng(11);
        let v = rng.big(1).shr(1); // 63 bits
        for k in [0_u64, 1, 63, 64, 65, 127, 1000, 1984] {
            let up = v.shl(k);
            assert_eq!(up.bit_len(), v.bit_len() + k, "k = {k}");
            assert_eq!(up.shr(k).cmp(&v), 0, "round trip k = {k}");
            assert!(!up.any_below(k), "k = {k}");
            assert_eq!(up.any_below(k + 1), v.limb[0] & 1 == 1, "k = {k}");
        }
        let one = Big::from_u64(1);
        let top = one.shl(2047);
        assert_eq!(top.bit_len(), 2048);
        assert_eq!(top.cmp(&Big::pow2(2047)), 0);
        assert_eq!(top.shr(2047).cmp(&one), 0);
        assert!(top.shr(2048).is_zero());
        let full = rng.big(32);
        assert_eq!(full.shr(0).cmp(&full), 0);
        assert_eq!(full.shl(0).cmp(&full), 0);
        let (w, s, sticky) = full.top64();
        assert_eq!(s, full.bit_len() - 64);
        assert!(Big::from_u64(w).shl(s).cmp(&full) <= 0);
        assert_eq!(sticky, full.any_below(s));
    }

    #[test]
    fn engine_power_is_exact_within_the_width() {
        // 3³⁴ (a tie at 53 bits) and 3⁸⁰ against native arithmetic, then
        // M^N for a 53-bit odd M at N = 38 (2,014 bits): exact, no
        // truncation, and equal to the product of the halves.
        let (p, s, inexact) = power(3, 34, BITS);
        assert!(!inexact && s == 0);
        assert_eq!(p.cmp(&big_of(3_u128.pow(34))), 0);
        let (p, s, inexact) = power(3, 80, BITS);
        assert!(!inexact && s == 0);
        assert_eq!(p.cmp(&big_of(3_u128.pow(80))), 0);
        let m = (1_u64 << 53) - 1;
        let (p38, s, inexact) = power(m, 38, BITS);
        assert!(!inexact && s == 0);
        assert!(p38.bit_len() <= 53 * 38);
        let (p19, _, _) = power(m, 19, BITS);
        let sq = mul(&p19, &p19);
        assert_eq!(widen(&p38).cmp(&sq), 0);
        // At N = 39 (2,067 bits) the power no longer fits and truncates.
        let (_, s, inexact) = power(m, 39, BITS);
        assert!(inexact && s > 0);
    }

    #[test]
    fn engine_sums_and_wide_bases_are_exact() {
        // add_assign against the test's own wide addition, carries across
        // every limb included, and power_big against power on a one-limb
        // base and against repeated products on a 1,024-bit base.
        let mut rng = Rng(31);
        for limbs in [1_usize, 2, 16, 31] {
            let a = rng.big(limbs);
            let b = rng.big(limbs);
            let mut c = a;
            c.add_assign(&b);
            assert_eq!(c.cmp(&add(&a, &b)), 0, "limbs = {limbs}");
        }
        let mut c = ones::<LIMBS>(1000);
        c.add_assign(&Big::from_u64(1));
        assert_eq!(c.cmp(&Big::pow2(1000)), 0);
        for (m, n) in [(3_u64, 80_u64), ((1 << 53) - 1, 39)] {
            let (p, s, x) = power(m, n, BITS);
            let (q, t, y) = power_big(&Big::from_u64(m), n, BITS);
            assert!(p.cmp(&q) == 0 && s == t && x == y, "m = {m}, n = {n}");
        }
        let mut b = Big::pow2(1023);
        b.add_assign(&Big::from_u64(1));
        let (p, s, inexact) = power_big(&b, 2, BITS);
        assert!(!inexact && s == 0);
        assert_eq!(widen(&p).cmp(&mul(&b, &b)), 0);
        let (_, s, inexact) = power_big(&b, 3, BITS);
        assert!(inexact && s > 0);
    }

    #[test]
    fn engine_small_products_and_complements_are_exact() {
        // mul_u64 against the full product, carries across every limb
        // included, and pow2_minus against pow2 and subtraction, at every
        // limb boundary and at the full width, where 2ᵏ doesn't fit.
        let mut rng = Rng(41);
        for limbs in [1_usize, 2, 17, 31] {
            let a = rng.big(limbs);
            for m in [1_u64, 3, u64::MAX, rng.next() | 1] {
                let p = a.mul_u64(m);
                assert_eq!(
                    widen(&p).cmp(&mul(&a, &Big::from_u64(m))),
                    0,
                    "limbs = {limbs}"
                );
            }
        }
        let a = ones::<LIMBS>(BITS - 64);
        let p = a.mul_u64(u64::MAX);
        assert_eq!(widen(&p).cmp(&mul(&a, &Big::from_u64(u64::MAX))), 0);
        for k in [1_u64, 63, 64, 65, 1000, 2047] {
            let a = add(&Big::pow2(k - 1), &Big::from_u64(1));
            let d = a.pow2_minus(k);
            assert_eq!(add(&d, &a).cmp(&Big::pow2(k)), 0, "k = {k}");
            assert!(Big::pow2(k).pow2_minus(k).is_zero(), "k = {k}");
        }
        // k = 2,048: (2²⁰⁴⁸ − a) + a wraps to zero in the width, and
        // 2²⁰⁴⁸ − (2²⁰⁴⁸ − 1) = 1.
        let full = rng.big(32);
        let d = full.pow2_minus(BITS);
        let mut s = d;
        s.add_assign(&full);
        assert!(s.is_zero() && d.cmp(&Big::ZERO) > 0);
        assert_eq!(
            ones::<LIMBS>(BITS).pow2_minus(BITS).cmp(&Big::from_u64(1)),
            0
        );
        let top = Big::pow2(BITS - 1);
        assert_eq!(top.pow2_minus(BITS).cmp(&top), 0);
    }

    #[test]
    fn engine_truncated_power_stays_within_its_bound() {
        // With a narrow cap the truncated power must be a lower bound on the
        // exact one, within (N − 1)·2^(1−cap) relative (module docs). The
        // exact value is formed at the full width. The caps here sit below
        // the production floor so that the truncations are frequent; the
        // bound's derivation doesn't depend on the cap's size.
        let mut rng = Rng(23);
        for _ in 0..200 {
            let m = (rng.next() >> 11) | 1;
            let n = 2 + rng.next() % 30;
            let (exact, se, inexact) = power(m, n, BITS);
            assert!(!inexact && se == 0);
            let cap = 64 + rng.next() % 200;
            let (t, s, _) = power(m, n, cap);
            let low = t.shl(u64::try_from(s).expect("shift"));
            assert!(low.cmp(&exact) <= 0, "not a lower bound: m = {m}, n = {n}");
            // (exact − low)·2^(cap − 1) ≤ (n − 1)·exact·(1 + tiny): compare
            // bit lengths with one bit of slack for the (1 + tiny).
            let diff = exact.sub(&low);
            let lg = 64 - u64::from((n - 1).leading_zeros());
            if !diff.is_zero() {
                assert!(
                    diff.bit_len() + cap - 1 <= exact.bit_len() + lg + 1,
                    "error past the bound: m = {m}, n = {n}, cap = {cap}"
                );
            }
        }
    }

    #[test]
    fn engine_division_by_a_power_of_two_is_exact() {
        // q·P ≤ 2ᴷ < (q + 1)·P, the remainder flag says whether 2ᴷ = q·P,
        // and q has 54 or 55 bits, for divisors from 1 bit to the limit.
        let mut rng = Rng(31);
        let ps: [Big; 11] = [
            Big::from_u64(1),
            Big::from_u64(3),
            Big::pow2(100),
            rng.big(1),
            rng.big(2),
            rng.big(5),
            rng.big(17),
            rng.big(31).shr(10),
            ones::<32>(DIV_MAX_BITS),
            Big::pow2(DIV_MAX_BITS - 1),
            add(&Big::pow2(DIV_MAX_BITS - 1), &Big::from_u64(1)),
        ];
        for p in &ps {
            assert!(p.bit_len() <= DIV_MAX_BITS);
            let (q, k, rem) = div_pow2(p);
            assert_eq!(k, p.bit_len() + 53);
            assert!((1 << 53..=1 << 54).contains(&q), "q has 54 or 55 bits");
            let qp = mul(&Big::from_u64(q), p);
            let two_k = Nat::<64>::pow2(k);
            assert!(qp.cmp(&two_k) <= 0, "q too large");
            let next = add(&qp, &widen(p));
            assert!(next.cmp(&two_k) > 0, "q too small");
            assert_eq!(rem, qp.cmp(&two_k) != 0);
        }
    }
}
