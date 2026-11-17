// src/primitives/mod.rs

//! The exact primitives tier: operations whose results are exactly
//! representable, computed on bits and integers. This tier uses nothing
//! else in the crate.

pub(crate) mod bits;
pub(crate) mod exact;
pub(crate) mod fdim;
pub(crate) mod minmax;
pub(crate) mod rem;
pub(crate) mod repr;
pub(crate) mod round;
