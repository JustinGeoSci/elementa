// src/transcendental/exponential/mod.rs

//! The exponential family: `exp`, `expm1`, `exp10`, `exp2`, `exp10m1`, and
//! `exp2m1`, with the 2^(j/128) table and reduction constants they share
//! with the other families.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod exp;
pub(crate) mod exp10;
pub(crate) mod exp10_tables;
pub(crate) mod exp10m1;
pub(crate) mod exp2;
pub(crate) mod exp2_tables;
pub(crate) mod exp2m1;
pub(crate) mod exp2m1_exp10m1_tables;
pub(crate) mod exp320;
pub(crate) mod exp320_tables;
pub(crate) mod exp_tables;
pub(crate) mod expm1;
