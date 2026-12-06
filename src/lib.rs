// src/lib.rs

//! Deterministic, correctly rounded elementary functions for `f64`.
//!
//! `elementa` works on IEEE 754 binary64 (`f64`) values. The name follows
//! Euclid's *Elementa*: the elements other things are built from. Its
//! functions fall into three groups today:
//!
//! - **Exact primitives**: operations whose result is always representable,
//!   such as decomposition into significand and exponent, stepping to the
//!   neighboring float, rounding to an integer, exact remainders, and
//!   minimum and maximum.
//! - **Correctly rounded algebraic functions**: functions such as the square
//!   root, whose exact result is rounded once, to the nearest `f64`.
//! - **Correctly rounded transcendental functions**: the exponential and
//!   logarithm with their `expm1` and `log1p` variants, the hyperbolic
//!   functions and their inverses, the sine and cosine (with `sincos`, which
//!   returns both), the tangent, and the arctangent. Each is evaluated by a
//!   fast path with a rigorous error bound and a rounding test, backed by a
//!   192-bit accurate path whose precision is proven sufficient by
//!   worst-case data.
//!
//! The remaining circular functions and their inverses will be added under
//! the same guarantees.
//!
//! One module stands apart: [`f64::empirical`] holds elementary functions,
//! today the two-argument arctangent `atan2`, the integer power `pown`, the
//! compound interest function `compoundn`, and the nth root `rootn`, that
//! have no route to a proof of correct rounding over the whole domain. Each is correctly rounded on every known hard case and carries
//! an accurate path wide enough that a missed hard case is implausible;
//! that claim is an estimate, never a proof, and such a function may change
//! its returned bits in a patch release, only to correct a misrounding.
//!
//! # Guarantees
//!
//! - **Determinism.** The same input produces the same bits on every
//!   supported target, at every optimization level. This is structural: the
//!   crate uses only operations that IEEE 754 defines exactly, together with
//!   bit manipulation and integer arithmetic, and it contains no
//!   target-conditional code.
//! - **Correct rounding.** Every function outside [`f64::empirical`]
//!   returns either its exact result or the exact result rounded to
//!   nearest, ties to even, over its whole domain. Each function's
//!   documentation states which, with the argument that proves it. Because
//!   a correctly rounded result is unique, the bits a function returns
//!   never change from one release to the next. Functions in
//!   [`f64::empirical`] state their correct-rounding claim as an estimate.
//! - **One rounding mode.** Round to nearest, ties to even. IEEE exception
//!   flags are not raised.
//! - **Canonical NaN.** Every NaN result is the quiet NaN with bits
//!   `0x7FF8_0000_0000_0000`, whatever NaN was passed in. The two exceptions
//!   are `copysign` and `fabs`, which follow IEEE 754 `copySign` and `abs`
//!   and keep the payload of their first argument.
//! - **Total functions.** No function panics on any input, including NaN,
//!   infinities, and subnormals. Exceptional input yields a documented value.
//! - **`no_std`, no allocator, no `unsafe` code.**
//!
//! # Targets outside the guarantee
//!
//! 32-bit x86 targets without SSE2, such as `i586-unknown-linux-gnu`,
//! evaluate floating-point arithmetic in x87 extended-precision registers
//! and can round twice. They are outside the determinism guarantee.

#![no_std]

pub mod f64;

mod algebraic;
mod arith;
mod primitives;
mod transcendental;
