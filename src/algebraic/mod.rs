// src/algebraic/mod.rs

//! The algebraic tier: correctly rounded algebraic functions, decided by
//! exact integer comparison. This tier may use `primitives` and nothing
//! above it.

pub(crate) mod cbrt;
pub(crate) mod eft;
pub(crate) mod fma;
pub(crate) mod hypot;
pub(crate) mod hypot3;
pub(crate) mod midpoint;
pub(crate) mod root;
pub(crate) mod rsqrt;
pub(crate) mod sqrt;
pub(crate) mod u256;
