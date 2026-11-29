// src/transcendental/exponential/mod.rs

//! The exponential family: `exp` and `expm1`, with the 2^(j/128) table and
//! reduction constants they share with the other families.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod exp;
pub(crate) mod exp_tables;
pub(crate) mod expm1;
