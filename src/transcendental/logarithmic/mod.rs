// src/transcendental/logarithmic/mod.rs

//! The logarithmic family: `log` and `log1p`, with the table of their
//! reduction points.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod log;
pub(crate) mod log1p;
pub(crate) mod log_tables;
