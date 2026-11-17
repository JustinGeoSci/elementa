# Changelog

## [0.1.1] - 2026-11-16

### Added

#### Primitives
 
- `fabs`: the absolute value (IEEE 754 `abs`); exact, and a NaN keeps its payload.
- `signum`: 1.0 carrying the sign bit of x; the canonical NaN for any NaN.
- `clamp`: x restricted to [lo, hi]; never panics, orders −0 below +0, and returns the canonical NaN for a NaN 
argument or an empty interval.
- `rem_euclid`: the Euclidean remainder, in [0, |y|], correctly rounded.
- `fdim`: the positive difference, correctly rounded.

#### Algebraic functions
 
- `rsqrt`: the reciprocal square root (IEEE 754 `rSqrt`), correctly rounded.
- `cbrt`: the cube root, correctly rounded.
- `hypot`: √(x² + y²) (IEEE 754 `hypot`), correctly rounded, with no intermediate overflow or underflow.
- `hypot3`: √(x² + y² + z²), correctly rounded.
- `hypotn`: the Euclidean norm of a slice, correctly rounded, independent of the slice's order.
- `fma`: the fused multiply-add x·y + z (IEEE 754 `fusedMultiplyAdd`), rounded once.
- `midpoint`: (x + y) / 2 without overflow, correctly rounded.

### Changed

- `sqrt` faster: Now starts from a fast floating-point estimate, built from multiplications only, and corrects 
it with a few exact integer steps. An exact test still decides the result, so the estimate affects only the speed.
- `fmin`, `fmax`, `fminimum` and `fmaximum` faster: Now compare their operands' bit patterns as integers ordered 
like the values themselves, and select the result with integer masks instead of a branch, so their speed no longer 
depends on how predictable the inputs are. `clamp` uses them too.
- No returned bit of any 0.1.0 function changed.

### Tested on

Byte-identical output on the determinism suite across:

| Target | How it was tested |
|---|---|
| `x86_64-pc-windows-msvc` | Native; release and debug profiles |
| `x86_64-unknown-linux-gnu` | Native, in WSL |
| `aarch64-unknown-linux-gnu` | Under QEMU user-mode emulation |
| `armv7-unknown-linux-gnueabi` | Under QEMU user-mode emulation; soft-float (software floating-point and 128-bit integer arithmetic on a 32-bit core) |
| `wasm32-wasip1` | Under wasmtime |
| `thumbv7m-none-eabi` | Build only (`no_std` check); not executed |

## [0.1.0] - 2026-11-14

The initial release: exact floating-point primitives and a correctly rounded
square root for `f64`, all `const fn`, `no_std` with no allocator.

Functions: `frexp`, `ldexp`, `scalbn`, `logb`, `ilogb`, `next_up`,
`next_down`, `nextafter`, `ulp`, `copysign`, `floor`, `ceil`, `trunc`,
`round`, `roundeven`, `fmod`, `remainder`, `remquo`, `fmin`, `fmax`,
`fminimum`, `fmaximum`, `sqrt`.

Byte-identical output on the determinism suite across:

| Target | How it was tested |
|---|---|
| `x86_64-pc-windows-msvc` | Native; release and debug profiles |
| `x86_64-unknown-linux-gnu` | Native, in WSL |
| `aarch64-unknown-linux-gnu` | Under QEMU user-mode emulation |
| `wasm32-wasip1` | Under wasmtime |
| `thumbv7m-none-eabi` | Build only (`no_std` check); not executed |

[0.1.1]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.1
[0.1.0]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.0