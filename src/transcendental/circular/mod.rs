// src/transcendental/circular/mod.rs

//! The circular family: `sin`, `cos`, and `sincos`, `tan`, `atan`, and
//! `empirical::atan2`, with the argument reduction they share (Cody–Waite and
//! Payne–Hanek) and their tables.
//!
//! The `*_tables.rs` files are generated constant tables. Each is written by
//! a generator that cites its equations, and regenerating it must reproduce
//! the committed file byte for byte; none is edited by hand.

pub(crate) mod atan;
pub(crate) mod atan2;
pub(crate) mod atan2_tables;
pub(crate) mod atan_tables;
pub(crate) mod reduce;
pub(crate) mod sincos;
pub(crate) mod tan;
pub(crate) mod tan_tables;
pub(crate) mod trig_tables;
