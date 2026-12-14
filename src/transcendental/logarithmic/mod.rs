// src/transcendental/logarithmic/mod.rs

//! The logarithmic family: `log`, `log1p`, `log10`, `log2`, `log2p1`, and
//! `log10p1`, with the table of their reduction points.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod log;
pub(crate) mod log10;
pub(crate) mod log10_tables;
pub(crate) mod log10p1;
pub(crate) mod log1p;
pub(crate) mod log2;
pub(crate) mod log2_tables;
pub(crate) mod log2p1;
pub(crate) mod log2p1_log10p1_tables;
pub(crate) mod log320;
pub(crate) mod log320_tables;
pub(crate) mod log_pow_tables;
pub(crate) mod log_tables;
