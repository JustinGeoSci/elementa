// src/algebraic/u256.rs

//! A minimal 256-bit unsigned integer, private to the crate: four
//! little-endian `u64` limbs, the same limb order as the accumulator.
//!
//! It holds only what its callers need: `cbrt` forms N = M·2^s, cubes a
//! root candidate and compares; `rsqrt` forms 2^162 and divides it by a
//! significand. Every value those operations form stays below 2^192, far
//! inside the 256-bit capacity, so no operation here can overflow.
//! Everything is `const fn` over integer arithmetic only.

/// Four little-endian limbs: `limbs[0]` is bits 0–63.
pub(crate) struct U256 {
    limbs: [u64; 4],
}

impl U256 {
    /// m·2^s for m < 2^53 and s <= 109. The widened value spans at most
    /// two limbs starting at limb s/64 (s <= 109 puts the top bit at
    /// 52 + 109 = 161, inside limb 2).
    pub(crate) const fn from_u64_shl(m: u64, s: u32) -> Self {
        let limb = (s / 64) as usize;
        let bit = s % 64;
        // bit <= 63 and m < 2^53, so the product fits a u128 with room.
        let wide = (m as u128) << bit;
        let mut limbs = [0_u64; 4];
        #[allow(clippy::cast_possible_truncation)] // low 64 bits, by intent
        {
            limbs[limb] = wide as u64;
            limbs[limb + 1] = (wide >> 64) as u64;
        }
        Self { limbs }
    }

    /// a·b for any a < 2^128 and b < 2^64; the product is below 2^192 and
    /// fills at most three limbs. Schoolbook over a's two limbs: the second
    /// partial product is at most (2^64 − 1)² = 2^128 − 2^65 + 1, and the
    /// first's carry is below 2^64, so their u128 sum cannot overflow.
    /// Callers: the cube step c³ = (c²)·c (a < 2^108, b < 2^54), and the
    /// division self-checks' re-multiplication q·d (q ≤ 2^110, d < 2^54).
    pub(crate) const fn mul_u128_u64(a: u128, b: u64) -> Self {
        #[allow(clippy::cast_possible_truncation)] // low 64 bits, by intent
        let a0 = a as u64;
        #[allow(clippy::cast_possible_truncation)] // bits 64..128, by intent
        let a1 = (a >> 64) as u64;
        let p0 = (a0 as u128) * (b as u128);
        let p1 = (a1 as u128) * (b as u128) + (p0 >> 64);
        #[allow(clippy::cast_possible_truncation)] // limb extraction
        {
            Self {
                limbs: [p0 as u64, p1 as u64, (p1 >> 64) as u64, 0],
            }
        }
    }

    /// 2^k for k <= 255: a single set bit in limb k/64.
    pub(crate) const fn pow2(k: u32) -> Self {
        let mut limbs = [0_u64; 4];
        limbs[(k / 64) as usize] = 1 << (k % 64);
        Self { limbs }
    }

    /// (⌊n/d⌋, n mod d) for d ≠ 0: schoolbook long division by one limb,
    /// from the top limb down. Each step divides cur = rem·2^64 + limb by
    /// d; since rem < d < 2^64, cur < 2^128 fits a `u128`, and both the
    /// quotient limb (cur/d < 2^64, again because rem < d) and the new
    /// remainder are exact. Callers pass d < 2^54.
    pub(crate) const fn div_rem_u64(n: &Self, d: u64) -> (Self, u64) {
        let mut quot = [0_u64; 4];
        let mut rem: u64 = 0;
        let mut limb = 4;
        while limb > 0 {
            limb -= 1;
            let cur = ((rem as u128) << 64) | n.limbs[limb] as u128;
            #[allow(clippy::cast_possible_truncation)] // both below 2^64, argued above
            {
                quot[limb] = (cur / d as u128) as u64;
                rem = (cur % d as u128) as u64;
            }
        }
        (Self { limbs: quot }, rem)
    }

    /// The value as a `u128`, for n < 2^128 (the top two limbs are zero).
    pub(crate) const fn to_u128(&self) -> u128 {
        ((self.limbs[1] as u128) << 64) | self.limbs[0] as u128
    }

    /// self <= other, comparing limbs from the highest down.
    pub(crate) const fn le(&self, other: &Self) -> bool {
        let mut i = 4;
        while i > 0 {
            i -= 1;
            if self.limbs[i] < other.limbs[i] {
                return true;
            }
            if self.limbs[i] > other.limbs[i] {
                return false;
            }
        }
        true // equal
    }

    /// self == other.
    pub(crate) const fn eq(&self, other: &Self) -> bool {
        self.limbs[0] == other.limbs[0]
            && self.limbs[1] == other.limbs[1]
            && self.limbs[2] == other.limbs[2]
            && self.limbs[3] == other.limbs[3]
    }
}

// ===========================================================================
// Self-checks
// ===========================================================================

#[cfg(test)]
mod tests {
    use super::U256;

    /// Products small enough to fit a u128 must match the native product.
    #[test]
    fn u256_small_products_match_native() {
        let cases: [(u128, u64); 4] = [
            (0, 17),
            (1, 1),
            (0xFFFF_FFFF, 0xFFFF_FFFF),
            ((1 << 64) - 1, (1 << 53) - 1),
        ];
        for (a, b) in cases {
            let got = U256::mul_u128_u64(a, b);
            let want = a * u128::from(b);
            #[allow(clippy::cast_possible_truncation)]
            let want_limbs = [want as u64, (want >> 64) as u64, 0, 0];
            assert!(got.eq(&U256 { limbs: want_limbs }), "mismatch at {a} * {b}");
        }
    }

    /// A carry must cross each limb boundary: (2^64 - 1)·2 crosses the
    /// first, and (2^128 - 2^64)·2^54 reaches limb 2 with carries through
    /// limb 1.
    #[test]
    fn u256_carries_cross_limb_boundaries() {
        let got = U256::mul_u128_u64(u128::from(u64::MAX), 2);
        assert!(got.eq(&U256 {
            limbs: [u64::MAX - 1, 1, 0, 0]
        }));
        let a = u128::MAX; // 2^128 - 1
        let got = U256::mul_u128_u64(a, 1 << 54);
        // (2^128 - 1)·2^54 = 2^182 - 2^54: ones from bit 54 through 181
        assert!(got.eq(&U256 {
            limbs: [u64::MAX << 54, u64::MAX, 0x003F_FFFF_FFFF_FFFF, 0]
        }));
    }

    /// The extreme product this step's caller can form.
    #[test]
    fn u256_extreme_product_is_exact() {
        let a: u128 = (1 << 108) - 1;
        let b: u64 = (1 << 54) - 1;
        let got = U256::mul_u128_u64(a, b);
        // (2^108 - 1)(2^54 - 1) = 2^162 - 2^108 - 2^54 + 1, limbs computed
        // by exact integer arithmetic during the build session.
        let want = U256 {
            limbs: [
                0xFFC0_0000_0000_0001,
                0xFFFF_EFFF_FFFF_FFFF,
                0x0000_0003_FFFF_FFFF,
                0,
            ],
        };
        assert!(got.eq(&want));
    }

    /// le and eq must weight the limbs from the top: values differing only
    /// in the lowest limb order by that limb, and a difference in the
    /// highest limb outweighs all lower ones.
    #[test]
    fn u256_comparisons_weight_limbs_correctly() {
        let low_small = U256 {
            limbs: [1, 7, 7, 7],
        };
        let low_large = U256 {
            limbs: [2, 7, 7, 7],
        };
        assert!(low_small.le(&low_large) && !low_large.le(&low_small));
        assert!(!low_small.eq(&low_large));
        let high_small = U256 {
            limbs: [u64::MAX, u64::MAX, u64::MAX, 0],
        };
        let high_large = U256 {
            limbs: [0, 0, 0, 1],
        };
        assert!(high_small.le(&high_large) && !high_large.le(&high_small));
        let same = U256 {
            limbs: [5, 6, 7, 8],
        };
        assert!(
            same.le(&U256 {
                limbs: [5, 6, 7, 8]
            }) && same.eq(&U256 {
                limbs: [5, 6, 7, 8]
            })
        );
    }

    /// Adds a u64 with carry: a test-only helper for re-checking q·d + r.
    fn add_u64(n: &U256, r: u64) -> U256 {
        let mut limbs = n.limbs;
        let mut carry = r;
        let mut i = 0;
        while carry != 0 && i < 4 {
            let (sum, over) = limbs[i].overflowing_add(carry);
            limbs[i] = sum;
            carry = u64::from(over);
            i += 1;
        }
        U256 { limbs }
    }

    /// Division must match native u128 division where the dividend fits.
    #[test]
    fn u256_division_matches_native() {
        let cases: [(u128, u64); 6] = [
            (0, 7),
            (1, 1),
            (u128::MAX, 3),
            (u128::MAX, (1 << 54) - 1),
            ((1 << 100) + 12_345, 1 << 52),
            (
                0xDEAD_BEEF_CAFE_F00D_0123_4567_89AB_CDEF,
                0x0012_3456_789A_BCDF,
            ),
        ];
        for (n, d) in cases {
            #[allow(clippy::cast_possible_truncation)]
            let wide = U256 {
                limbs: [n as u64, (n >> 64) as u64, 0, 0],
            };
            let (q, r) = U256::div_rem_u64(&wide, d);
            assert!(q.to_u128() == n / u128::from(d), "quotient at {n} / {d}");
            assert!(u128::from(r) == n % u128::from(d), "remainder at {n} / {d}");
        }
    }

    /// q·d + r = n and r < d, for dividends spanning all four limbs,
    /// including rsqrt's 2^162 against its divisor extremes.
    #[test]
    fn u256_division_reconstructs_the_dividend() {
        let dividends = [
            U256::pow2(162),
            U256::pow2(191),
            U256 {
                limbs: [
                    0x0123_4567_89AB_CDEF,
                    0xFEDC_BA98_7654_3210,
                    0x0000_0000_FFFF_FFFF,
                    0,
                ],
            },
            U256 {
                limbs: [1, 0, 0, 1 << 20],
            },
        ];
        let divisors = [
            1_u64 << 52,
            1 << 53,
            (1 << 54) - 1,
            3,
            0x000F_FFFF_FFFF_FFFB,
            (1 << 52) + 1,
        ];
        for n in &dividends {
            for &d in &divisors {
                let (q, r) = U256::div_rem_u64(n, d);
                assert!(r < d, "remainder bound");
                // The quotient can exceed a u128 (2^191 / 3 does), so it is
                // re-multiplied in two u128 halves and the halves summed.
                let q_lo = u128::from(q.limbs[0]) | u128::from(q.limbs[1]) << 64;
                let lo = U256::mul_u128_u64(q_lo, d);
                let q_hi = u128::from(q.limbs[2]) | u128::from(q.limbs[3]) << 64;
                let hi = U256::mul_u128_u64(q_hi, d);
                // product = lo + hi·2^128; hi·2^128 fits only when hi's two
                // low limbs fill the top limbs, which the dividends allow.
                assert!(
                    hi.limbs[2] == 0 && hi.limbs[3] == 0,
                    "dividends stay below 2^256"
                );
                let mut sum = lo.limbs;
                let (s2, c2) = sum[2].overflowing_add(hi.limbs[0]);
                sum[2] = s2;
                let (s3, _) = sum[3].overflowing_add(hi.limbs[1] + u64::from(c2));
                sum[3] = s3;
                let rebuilt = add_u64(&U256 { limbs: sum }, r);
                assert!(rebuilt.eq(n), "q·d + r must reconstruct n");
            }
        }
    }

    /// pow2 sets exactly one bit, at each limb boundary and inside limbs.
    #[test]
    fn u256_pow2_lands_on_the_right_limb() {
        assert!(U256::pow2(0).eq(&U256 {
            limbs: [1, 0, 0, 0]
        }));
        assert!(U256::pow2(63).eq(&U256 {
            limbs: [1 << 63, 0, 0, 0]
        }));
        assert!(U256::pow2(64).eq(&U256 {
            limbs: [0, 1, 0, 0]
        }));
        assert!(U256::pow2(127).eq(&U256 {
            limbs: [0, 1 << 63, 0, 0]
        }));
        assert!(U256::pow2(128).eq(&U256 {
            limbs: [0, 0, 1, 0]
        }));
        assert!(U256::pow2(162).eq(&U256 {
            limbs: [0, 0, 1 << 34, 0]
        }));
        assert!(U256::pow2(192).eq(&U256 {
            limbs: [0, 0, 0, 1]
        }));
        assert!(U256::pow2(255).eq(&U256 {
            limbs: [0, 0, 0, 1 << 63]
        }));
    }
}
