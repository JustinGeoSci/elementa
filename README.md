# elementa

Deterministic, correctly rounded elementary functions for `no_std` Rust: the
same bits on every target.

`elementa` is a pure-Rust library of floating-point functions on IEEE 754
binary64 (`f64`) values: the exact operations IEEE 754 and C define for
working with floating-point numbers (decomposition and scaling, neighbors and
spacing, rounding to integer, remainders, minimum and maximum), and the
elementary functions, each correctly rounded. It has no dependencies, needs
no allocator, and builds for `no_std` targets.

Rust's standard library delegates these functions to the platform math
library, so results differ by OS, by libm version, and sometimes by CPU. For
anything whose outputs are compared or diffed across machines, that divergence 
is a silent correctness failure. `elementa` exists to remove it.
 
`f32` support is planned for a future release, using `elementa::f32` with the
same function names.
 
## The guarantee
 
Every function returns the correctly rounded result, and therefore the same bits 
on every supported target.
 
- **Determinism is structural.** The same input produces the same bits on every supported 
target, with every toolchain and at every optimization level. This is structural, not tested 
in: the crate computes only with operations IEEE 754 defines exactly, bit manipulation and 
integer arithmetic, and contains no target-conditional code.
- **Correct rounding is proven.** Every function returns its exact result, or the exact result 
rounded once to the nearest `f64` (ties to even), over its whole domain. Each function's 
documentation carries the argument that proves it. Because a correctly rounded result is unique, 
the bits a function returns never change from one release to the next.
- **One canonical NaN,** with the bits `0x7FF8_0000_0000_0000`, whatever NaN came in. The exception 
is `copysign`, which follows IEEE 754 `copySign` and preserves the payload: it does no arithmetic, 
so its output bits are a fixed function of its input bits.
- **Every function is total.** No input panics, and exceptional input yields a documented value. 
[`SPECIAL_VALUES.md`](SPECIAL_VALUES.md) tabulates every function's result at zeros, subnormal 
boundaries, infinities and NaN, and every row is enforced by a named test.
- **One rounding mode:** round to nearest with ties to even, and no IEEE exception flags are raised.

32-bit x86 targets without SSE2 (x87 floating point, e.g. `i586`) are outside the guarantee, because 
they can round twice through extended-precision registers.

## Functions

All functions live under `elementa::f64` as free `const fn`s, under their C23
names, with `#[doc(alias)]` entries for the Rust standard library names.

| Group | Functions |
|---|---|
| Decomposition and scaling | `frexp`, `ldexp`, `scalbn`, `logb`, `ilogb` |
| Neighbors and spacing | `next_up`, `next_down`, `nextafter`, `ulp` |
| Sign | `copysign` |
| Rounding to integer | `floor`, `ceil`, `trunc`, `round`, `roundeven` |
| Remainders | `fmod`, `remainder`, `remquo` |
| Minimum and maximum | `fmin`, `fmax` (IEEE `minimumNumber` / `maximumNumber`), `fminimum`, `fmaximum` (IEEE `minimum` / `maximum`) |
| Roots | `sqrt` (IEEE `squareRoot`) |

Everything except `sqrt` is exact — the result is always representable, so no
rounding happens at all (`ldexp`/`scalbn` round once when the result is
subnormal). `sqrt` is correctly rounded, computed from an exact integer square
root; ties are impossible, and the proof is in its documentation.

## Examples

```rust
use elementa::f64::{fmin, remquo, roundeven, sqrt};

// Correctly rounded: the f64 nearest to the square root of 2.
assert_eq!(sqrt(2.0), 1.4142135623730951);

// Every function is a `const fn`.
const ROOT_2: f64 = sqrt(2.0);
assert_eq!(ROOT_2, sqrt(2.0));

// Ties round to even.
assert_eq!(roundeven(2.5), 2.0);
assert_eq!(roundeven(3.5), 4.0);

// -0 orders below +0.
assert!(fmin(0.0, -0.0).is_sign_negative());

// The remainder and the low bits of the nearest quotient: 7 = 4 * 2 - 1.
assert_eq!(remquo(7.0, 2.0), (-1.0, 4));

// Every NaN result is the same canonical NaN.
assert_eq!(sqrt(-1.0).to_bits(), 0x7FF8_0000_0000_0000);
```

## Tested targets

Byte-identical output on the determinism suite across:

| Target | How it was tested |
|---|---|
| `x86_64-pc-windows-msvc` | Native; release and debug profiles |
| `x86_64-unknown-linux-gnu` | Native, in WSL |
| `aarch64-unknown-linux-gnu` | Under QEMU user-mode emulation |
| `wasm32-wasip1` | Under wasmtime |
| `thumbv7m-none-eabi` | Build only (`no_std` check); not executed |

## Design
 
- `#![no_std]`, with no allocator and no dependencies.
- `#![forbid(unsafe_code)]`.
- Minimum supported Rust version: 1.88, edition 2024.

## Documentation

API documentation is on [docs.rs](https://docs.rs/elementa). The special-value
table is [`SPECIAL_VALUES.md`](SPECIAL_VALUES.md).

## References

- *IEEE Standard for Floating-Point Arithmetic.* IEEE Std 754-2019, 22 July 2019. doi:10.1109/IEEESTD.2019.8766229.
- ISO/IEC JTC1/SC22/WG14. *N3220: Working draft of ISO/IEC 9899:2024, Programming languages — C.* 2024. Annex F, IEC 60559 floating-point arithmetic.
- J.-M. Muller, N. Brisebarre, F. de Dinechin, C.-P. Jeannerod, V. Lefèvre, G. Melquiond, N. Revol, D. Stehlé, S. Torres. *Handbook of Floating-Point Arithmetic.* Birkhäuser, 2010. doi:10.1007/978-0-8176-4705-6.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option. See also [NOTICE](NOTICE).

Unless you explicitly state otherwise, any contribution intentionally
submitted for inclusion in the work by you, as defined in the Apache-2.0
license, shall be dual licensed as above, without any additional terms or
conditions.