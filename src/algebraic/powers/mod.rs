// src/algebraic/powers/mod.rs

//! The integer-power family: the 2,048-bit engine and the functions built
//! on it, `pown`, `compoundn`, and `rootn`, with the double-double bounds
//! their fast paths share.

pub(crate) mod compoundn;
pub(crate) mod engine;
pub(crate) mod pown;
mod pown_tables;
pub(crate) mod rootn;

/// 2⁻ᵏ for k ≤ 1022, exactly.
pub(super) const fn neg_pow2(k: u64) -> f64 {
    f64::from_bits((1023 - k) << 52)
}

/// The double-double multiplication's proven relative bound, 7u² with
/// u = 2⁻⁵³ (`Dd::mul`).
pub(super) const ETA: f64 = 7.0 * neg_pow2(106);

/// The double-double division's proven relative bound, 16u² (`Dd::div`).
pub(super) const DIV: f64 = neg_pow2(102);
