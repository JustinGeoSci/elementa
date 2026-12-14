// src/transcendental/power/mod.rs

//! The power family: `pow`, built on the logarithm's and the exponential's
//! kernels, with the integer and square-root cases handed to the
//! `algebraic` tier, and `powr`, which has its own special values and is
//! `pow` everywhere else.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod pow;
pub(crate) mod pow_tables;
pub(crate) mod powr;
