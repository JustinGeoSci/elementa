// src/algebraic/mod.rs

//! The algebraic tier: correctly rounded algebraic functions, decided by
//! exact integer comparison. This tier may use `primitives` and the
//! private `arith` tier, and nothing above it.

pub(crate) mod cbrt;
pub(crate) mod fma;
pub(crate) mod hypot;
pub(crate) mod hypot3;
pub(crate) mod midpoint;
pub(crate) mod powers;
pub(crate) mod root;
pub(crate) mod rsqrt;
pub(crate) mod sqrt;
pub(crate) mod u256;
pub(crate) mod wide_ext;
