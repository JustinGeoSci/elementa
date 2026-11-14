# Changelog

All notable changes to `elementa` are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the crate follows
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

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

[0.1.0]: https://github.com/JustinGeoSci/elementa/releases/tag/v0.1.0