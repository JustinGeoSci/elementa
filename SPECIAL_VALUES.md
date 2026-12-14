<!-- Generated from the special-value table; every row is a named test. Do not edit by hand. -->

# Special values

Every function's result at the edges of its domain: zeros, subnormal
boundaries, infinities, NaN, and each function's own exceptional inputs.
Each row is enforced by a named test.

The rules every row follows:

- Every NaN result is the one canonical quiet NaN, bits `0x7FF8_0000_0000_0000`,
  whatever NaN came in. The two exceptions are `copysign` and `fabs`, which
  follow IEEE 754 `copySign` and `abs` and preserve the payload.
- No IEEE exception flags are raised.
- One rounding mode: round to nearest, ties to even.
- The `empirical::atan2` rows are IEEE 754-2019's case table for `atan2`
  (§9.2.1), with which C23 (N3220 F.10.1.4) agrees row for row.
- The `empirical::pown` rows follow C23 (N3220 F.10.4.6); `pown(x, 0)` is 1
  for every x, NaN included.
- The `empirical::compoundn` rows follow C23 (N3220 F.10.4.2); `compoundn(x, 0)`
  is 1 for x ≥ −1 and for every NaN, and x < −1 gives the canonical NaN for every n.
- The `empirical::rootn` rows follow C23 (N3220 F.10.4.8); `rootn(x, 0)` is the
  canonical NaN for every x, and x < 0 with even n gives the canonical NaN.
- The `empirical::pow` rows follow C23 (N3220 F.10.4.5) and IEEE 754-2019
  §9.2.1; `pow(x, ±0)` and `pow(+1, y)` are 1 for every x and y, NaN included.
- The `empirical::powr` rows follow C23 (N3220 F.10.4.7) and IEEE 754-2019
  §9.2.1; x < 0, `powr(±0, ±0)`, `powr(+∞, ±0)`, and `powr(+1, ±∞)` give the
  canonical NaN.

## `copysign`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| +0 | 1 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.5.1 |
| +0 | -1 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.5.1 |
| -0 | 1 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.5.1 |
| -0 | -1 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.5.1 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.5.1 |
| +∞ | -1 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.5.1 |
| -∞ | 1 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.5.1 |
| -∞ | -1 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.5.1 |
| 2^-1074 | 1 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.5.1 |
| 2^-1074 | -1 | -2^-1074 | `0x8000000000000001` | IEEE 754-2019 §5.5.1 |
| -2^-1074 | 1 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.5.1 |
| -2^-1074 | -1 | -2^-1074 | `0x8000000000000001` | IEEE 754-2019 §5.5.1 |
| 9007199254740991 × 2^971 | 1 | 9007199254740991 × 2^971 | `0x7fefffffffffffff` | IEEE 754-2019 §5.5.1 |
| 9007199254740991 × 2^971 | -1 | -9007199254740991 × 2^971 | `0xffefffffffffffff` | IEEE 754-2019 §5.5.1 |
| -9007199254740991 × 2^971 | 1 | 9007199254740991 × 2^971 | `0x7fefffffffffffff` | IEEE 754-2019 §5.5.1 |
| -9007199254740991 × 2^971 | -1 | -9007199254740991 × 2^971 | `0xffefffffffffffff` | IEEE 754-2019 §5.5.1 |
| NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §5.5.1 |
| NaN (canonical) | -1 | NaN | `0xfff8000000000000` | IEEE 754-2019 §5.5.1 |
| NaN | 1 | NaN | `0x7ff800000000beef` | IEEE 754-2019 §5.5.1 |
| NaN | -1 | NaN | `0xfff800000000beef` | IEEE 754-2019 §5.5.1 |

## `fabs`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | N3220 F.10.4.3, p. 530 |
| -0 | +0 | `0x0000000000000000` | N3220 F.10.4.3, p. 530 |
| -∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.4.3, p. 530 |
| -2^-1074 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.5.1, p. 35 |
| NaN | NaN | `0x7ffdead000000001` | IEEE 754-2019 §5.5.1, p. 35 |
| NaN | NaN | `0x7ff800000000beef` | IEEE 754-2019 §5.5.1, p. 35 |

## `signum`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | 1 | `0x3ff0000000000000` | Library definition (see the function's documentation) |
| -0 | -1 | `0xbff0000000000000` | Library definition (see the function's documentation) |
| +∞ | 1 | `0x3ff0000000000000` | Library definition (see the function's documentation) |
| -∞ | -1 | `0xbff0000000000000` | Library definition (see the function's documentation) |
| -2^-1074 | -1 | `0xbff0000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |

## `frexp`

| Input x | Result | Result bits | Integer result | Source |
|---|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | 0 | N3220 F.10.3.7, p. 527 |
| -0 | -0 | `0x8000000000000000` | 0 | N3220 F.10.3.7, p. 527 |
| +∞ | +∞ | `0x7ff0000000000000` | 0 | Library definition (see the function's documentation) |
| -∞ | -∞ | `0xfff0000000000000` | 0 | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | 0 | Library definition (see the function's documentation) |
| 1 | 2^-1 | `0x3fe0000000000000` | 1 | N3220 F.10.3.7, p. 527 |
| -1.5 | -0.75 | `0xbfe8000000000000` | 1 | N3220 F.10.3.7, p. 527 |
| 2^-1074 | 2^-1 | `0x3fe0000000000000` | -1073 | N3220 F.10.3.7, p. 527 |
| 4503599627370495 × 2^-1074 | 4503599627370495 × 2^-52 | `0x3feffffffffffffe` | -1022 | N3220 F.10.3.7, p. 527 |
| 2^-1022 | 2^-1 | `0x3fe0000000000000` | -1021 | N3220 F.10.3.7, p. 527 |
| 9007199254740991 × 2^971 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | 1024 | N3220 F.10.3.7, p. 527 |

## `ldexp`

| Input x | Input n | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 5 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| +0 | 7 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| -∞ | -9 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | 1023 | 2^1023 | `0x7fe0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | 1024 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 9007199254740991 × 2^971 | 1 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | -1074 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | -1075 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 1.5 | -1075 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.3.3, p. 32 |
| 9007199254740991 × 2^-52 | -1023 | 2^-1022 | `0x0010000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | -1076 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| -9007199254740991 × 2^-52 | -1076 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | -1073 | 2^-1073 | `0x0000000000000002` | IEEE 754-2019 §5.3.3, p. 32 |
| 1 | -2147483648 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 2^-1074 | 2147483647 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |

## `scalbn`

| Input x | Input n | Result | Result bits | Source |
|---|---|---|---|---|
| 1 | -1075 | +0 | `0x0000000000000000` | N3220 F.10.3.9, p. 528 |
| 1 | 1024 | +∞ | `0x7ff0000000000000` | N3220 F.10.3.9, p. 528 |
| 9007199254740991 × 2^-52 | -1023 | 2^-1022 | `0x0010000000000000` | N3220 F.10.3.9, p. 528 |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.9, p. 528 |

## `logb`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.17, p. 528 |
| -0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.17, p. 528 |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| -∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| -2 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 2^-1 | -1 | `0xbff0000000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 2^-1074 | -1074 | `0xc090c80000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 4503599627370495 × 2^-1074 | -1023 | `0xc08ff80000000000` | IEEE 754-2019 §5.3.3, p. 32 |
| 9007199254740991 × 2^971 | 1023 | `0x408ff80000000000` | IEEE 754-2019 §5.3.3, p. 32 |

## `ilogb`

| Input x | Result | Result bits | Integer result | Source |
|---|---|---|---|---|
| +0 | - | - | -2147483648 | Library definition (see the function's documentation) |
| -0 | - | - | -2147483648 | Library definition (see the function's documentation) |
| NaN | - | - | -2147483648 | Library definition (see the function's documentation) |
| +∞ | - | - | 2147483647 | N3220 F.10.3.8, p. 528 |
| -∞ | - | - | 2147483647 | N3220 F.10.3.8, p. 528 |
| 1 | - | - | 0 | N3220 F.10.3.8, p. 528 |
| 2^-1074 | - | - | -1074 | N3220 F.10.3.8, p. 528 |
| 9007199254740991 × 2^971 | - | - | 1023 | N3220 F.10.3.8, p. 528 |

## `next_up`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.1, p. 31 |
| -∞ | -9007199254740991 × 2^971 | `0xffefffffffffffff` | IEEE 754-2019 §5.3.1, p. 31 |
| +0 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.3.1, p. 31 |
| -0 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §5.3.1, p. 31 |
| -2^-1074 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.3.1, p. 31 |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.3.1, p. 31 |
| 1 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | IEEE 754-2019 §5.3.1, p. 31 |
| -1 | -9007199254740991 × 2^-53 | `0xbfefffffffffffff` | IEEE 754-2019 §5.3.1, p. 31 |
| 4503599627370495 × 2^-1074 | 2^-1022 | `0x0010000000000000` | IEEE 754-2019 §5.3.1, p. 31 |

## `next_down`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.3.1, p. 31 |
| +∞ | 9007199254740991 × 2^971 | `0x7fefffffffffffff` | IEEE 754-2019 §5.3.1, p. 31 |
| +0 | -2^-1074 | `0x8000000000000001` | IEEE 754-2019 §5.3.1, p. 31 |
| -0 | -2^-1074 | `0x8000000000000001` | IEEE 754-2019 §5.3.1, p. 31 |
| 2^-1074 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.3.1, p. 31 |
| 2^-1022 | 4503599627370495 × 2^-1074 | `0x000fffffffffffff` | IEEE 754-2019 §5.3.1, p. 31 |
| 1 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | IEEE 754-2019 §5.3.1, p. 31 |

## `nextafter`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | -0 | `0x8000000000000000` | N3220 §7.12.11.3, p. 267 |
| -0 | +0 | +0 | `0x0000000000000000` | N3220 §7.12.11.3, p. 267 |
| 1 | 1 | 1 | `0x3ff0000000000000` | N3220 §7.12.11.3, p. 267 |
| 1 | 2 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | N3220 §7.12.11.3, p. 267 |
| 1 | +0 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | N3220 §7.12.11.3, p. 267 |
| 9007199254740991 × 2^971 | +∞ | +∞ | `0x7ff0000000000000` | N3220 §7.12.11.3, p. 267 |
| +∞ | +0 | 9007199254740991 × 2^971 | `0x7fefffffffffffff` | N3220 §7.12.11.3, p. 267 |
| +0 | 1 | 2^-1074 | `0x0000000000000001` | N3220 §7.12.11.3, p. 267 |
| +0 | -1 | -2^-1074 | `0x8000000000000001` | N3220 §7.12.11.3, p. 267 |
| -1 | +0 | -9007199254740991 × 2^-53 | `0xbfefffffffffffff` | N3220 §7.12.11.3, p. 267 |

## `ulp`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | 2^-1074 | `0x0000000000000001` | Library definition (see the function's documentation) |
| -0 | 2^-1074 | `0x0000000000000001` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| -∞ | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 2^-52 | `0x3cb0000000000000` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |
| -1 | 2^-52 | `0x3cb0000000000000` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |
| 9007199254740991 × 2^971 | 2^971 | `0x7ca0000000000000` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |
| 2^-1022 | 2^-1074 | `0x0000000000000001` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |
| 2^-971 | 2^-1023 | `0x0008000000000000` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |
| 2^-970 | 2^-1022 | `0x0010000000000000` | Handbook of Floating-Point Arithmetic §2.6.1, Definition 5, p. 33 |

## `floor`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | +0 | `0x0000000000000000` | N3220 F.10.6.2, p. 533 |
| -2^-1 | -1 | `0xbff0000000000000` | N3220 F.10.6.2, p. 533 |
| 5404319552844595 × 2^-54 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -5404319552844595 × 2^-54 | -1 | `0xbff0000000000000` | IEEE 754-2019 §6.3, p. 50 |

## `ceil`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | 1 | `0x3ff0000000000000` | N3220 F.10.6.1, p. 532 |
| -2^-1 | -0 | `0x8000000000000000` | N3220 F.10.6.1, p. 532 |
| 5404319552844595 × 2^-54 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -5404319552844595 × 2^-54 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |

## `trunc`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | +0 | `0x0000000000000000` | N3220 F.10.6.9, p. 534 |
| -2^-1 | -0 | `0x8000000000000000` | N3220 F.10.6.9, p. 534 |
| 5404319552844595 × 2^-54 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -5404319552844595 × 2^-54 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |

## `round`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | 1 | `0x3ff0000000000000` | N3220 F.10.6.6, p. 533 |
| -2^-1 | -1 | `0xbff0000000000000` | N3220 F.10.6.6, p. 533 |
| 5404319552844595 × 2^-54 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -5404319552844595 × 2^-54 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |

## `roundeven`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §5.9, p. 41 |
| +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.9, p. 41 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | +0 | `0x0000000000000000` | N3220 F.10.6.8, p. 534 |
| -2^-1 | -0 | `0x8000000000000000` | N3220 F.10.6.8, p. 534 |
| 5404319552844595 × 2^-54 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -5404319552844595 × 2^-54 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |

## `fmod`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| -∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| 1 | +0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| 1 | -0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| +0 | 3 | +0 | `0x0000000000000000` | N3220 F.10.7.1, p. 533 |
| -0 | 3 | -0 | `0x8000000000000000` | N3220 F.10.7.1, p. 533 |
| 5.5 | +∞ | 5.5 | `0x4016000000000000` | N3220 F.10.7.1, p. 533 |
| -5.5 | -∞ | -5.5 | `0xc016000000000000` | N3220 F.10.7.1, p. 533 |
| -6 | 3 | -0 | `0x8000000000000000` | N3220 F.10.7.1, p. 533 |
| 6 | -3 | +0 | `0x0000000000000000` | N3220 F.10.7.1, p. 533 |
| 3 × 2^-1023 | 2^-1022 | 2^-1023 | `0x0008000000000000` | N3220 F.10.7.1, p. 533 |

## `remainder`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| -∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| 1 | +0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| 1 | -0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| +0 | 3 | +0 | `0x0000000000000000` | N3220 F.10.7.2, p. 534 |
| -0 | 3 | -0 | `0x8000000000000000` | N3220 F.10.7.2, p. 534 |
| 5.5 | +∞ | 5.5 | `0x4016000000000000` | N3220 F.10.7.2, p. 534 |
| -5.5 | -∞ | -5.5 | `0xc016000000000000` | N3220 F.10.7.2, p. 534 |
| -6 | 3 | -0 | `0x8000000000000000` | N3220 F.10.7.2, p. 534 |
| 6 | -3 | +0 | `0x0000000000000000` | N3220 F.10.7.2, p. 534 |
| 7 | 2 | -1 | `0xbff0000000000000` | IEEE 754-2019 §5.3.1, p. 31 |

## `remquo`

| Input x | Input y | Result | Result bits | Integer result | Source |
|---|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | 0 | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | 0 | Library definition (see the function's documentation) |
| +∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | 0 | IEEE 754-2019 §7.2, p. 52 |
| -∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | 0 | IEEE 754-2019 §7.2, p. 52 |
| 1 | +0 | NaN (canonical) | `0x7ff8000000000000` | 0 | IEEE 754-2019 §7.2, p. 52 |
| 1 | -0 | NaN (canonical) | `0x7ff8000000000000` | 0 | IEEE 754-2019 §7.2, p. 52 |
| +0 | 3 | +0 | `0x0000000000000000` | 0 | N3220 F.10.7.3, p. 534 |
| -0 | 3 | -0 | `0x8000000000000000` | 0 | N3220 F.10.7.3, p. 534 |
| 5.5 | +∞ | 5.5 | `0x4016000000000000` | 0 | N3220 F.10.7.3, p. 534 |
| -5.5 | -∞ | -5.5 | `0xc016000000000000` | 0 | N3220 F.10.7.3, p. 534 |
| -6 | 3 | -0 | `0x8000000000000000` | -2 | N3220 F.10.7.3, p. 534 |
| 6 | -3 | +0 | `0x0000000000000000` | -2 | N3220 F.10.7.3, p. 534 |
| 5 | 2 | 1 | `0x3ff0000000000000` | 2 | IEEE 754-2019 §5.3.1, p. 31 |
| 7 | 2 | -1 | `0xbff0000000000000` | 4 | IEEE 754-2019 §5.3.1, p. 31 |
| 3 | 4 | -1 | `0xbff0000000000000` | 1 | IEEE 754-2019 §5.3.1, p. 31 |
| 5.5 | 2 | -2^-1 | `0xbfe0000000000000` | 3 | IEEE 754-2019 §5.3.1, p. 31 |
| 2^31 | 1 | +0 | `0x0000000000000000` | 0 | IEEE 754-2019 §5.3.1, p. 31 |
| 2147483647 | 1 | +0 | `0x0000000000000000` | 2147483647 | IEEE 754-2019 §5.3.1, p. 31 |
| -5 | 2 | -1 | `0xbff0000000000000` | -2 | IEEE 754-2019 §5.3.1, p. 31 |

## `rem_euclid`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | 1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.7.1, pp. 533-534 |
| 1 | +0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.7.1, pp. 533-534 |
| 1 | -0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.7.1, pp. 533-534 |
| -0 | 3 | -0 | `0x8000000000000000` | N3220 F.10.7.1, pp. 533-534 |
| +0 | 3 | +0 | `0x0000000000000000` | N3220 F.10.7.1, pp. 533-534 |
| 1 | +∞ | 1 | `0x3ff0000000000000` | N3220 F.10.7.1, pp. 533-534 |
| -1 | +∞ | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| -1 | -∞ | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |

## `fmin`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| 1 | NaN | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| NaN | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | -0 | `0x8000000000000000` | N3220 F.10.9, pp. 536-537 |
| -0 | +0 | -0 | `0x8000000000000000` | N3220 F.10.9, pp. 536-537 |
| 2 | 2 | 2 | `0x4000000000000000` | IEEE 754-2019 §9.6, p. 69 |
| -∞ | 1 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| +∞ | 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |

## `fmax`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| 1 | NaN | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| NaN | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | +0 | `0x0000000000000000` | N3220 F.10.9, pp. 536-537 |
| -0 | +0 | +0 | `0x0000000000000000` | N3220 F.10.9, pp. 536-537 |
| 2 | 2 | 2 | `0x4000000000000000` | IEEE 754-2019 §9.6, p. 69 |
| -∞ | 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |

## `fminimum`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.6, p. 69 |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.6, p. 69 |
| NaN | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | -0 | `0x8000000000000000` | N3220 F.10.9, pp. 536-537 |
| -0 | +0 | -0 | `0x8000000000000000` | N3220 F.10.9, pp. 536-537 |
| 2 | 2 | 2 | `0x4000000000000000` | IEEE 754-2019 §9.6, p. 69 |
| -∞ | 1 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| +∞ | 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |

## `fmaximum`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.6, p. 69 |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.6, p. 69 |
| NaN | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | +0 | `0x0000000000000000` | N3220 F.10.9, pp. 536-537 |
| -0 | +0 | +0 | `0x0000000000000000` | N3220 F.10.9, pp. 536-537 |
| 2 | 2 | 2 | `0x4000000000000000` | IEEE 754-2019 §9.6, p. 69 |
| -∞ | 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.6, p. 69 |

## `clamp`

| Input x | Input lo | Input hi | Result | Result bits | Source |
|---|---|---|---|---|---|
| NaN | +0 | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | +0 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | 2 | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | +0 | -0 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -0 | +0 | 1 | +0 | `0x0000000000000000` | Library definition (see the function's documentation) |
| +0 | -1 | -0 | -0 | `0x8000000000000000` | Library definition (see the function's documentation) |
| 5 | 2 | 2 | 2 | `0x4000000000000000` | Library definition (see the function's documentation) |
| -∞ | -1 | 1 | -1 | `0xbff0000000000000` | Library definition (see the function's documentation) |
| +∞ | -1 | 1 | 1 | `0x3ff0000000000000` | Library definition (see the function's documentation) |
| 2^-1 | -∞ | +∞ | 2^-1 | `0x3fe0000000000000` | Library definition (see the function's documentation) |

## `fdim`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 2 | +0 | `0x0000000000000000` | N3220 §7.12.12.1, p. 269 |
| 3 | 3 | +0 | `0x0000000000000000` | N3220 §7.12.12.1, p. 269 |
| +0 | -0 | +0 | `0x0000000000000000` | N3220 §7.12.12.1, p. 269 |
| -0 | +0 | +0 | `0x0000000000000000` | N3220 §7.12.12.1, p. 269 |
| +∞ | +∞ | +0 | `0x0000000000000000` | N3220 §7.12.12.1, p. 269 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | N3220 §7.12.12.1, p. 269 |
| 1 | -∞ | +∞ | `0x7ff0000000000000` | N3220 §7.12.12.1, p. 269 |
| 3 | 1 | 2 | `0x4000000000000000` | N3220 §7.12.12.1, p. 269 |
| 9007199254740991 × 2^971 | -9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1, p. 27 |

## `sqrt`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.4.10, p. 532 |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §5.4.1, p. 33 |
| -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| -2^-1074 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| 2^-1074 | 2^-537 | `0x1e60000000000000` | IEEE 754-2019 §5.4.1, p. 33 |
| 9007199254740991 × 2^971 | 9007199254740991 × 2^459 | `0x5fefffffffffffff` | IEEE 754-2019 §5.4.1, p. 33 |
| 4 | 2 | `0x4000000000000000` | N3220 §7.12.7.10, p. 259 |
| 9 | 3 | `0x4008000000000000` | N3220 §7.12.7.10, p. 259 |
| 2^-2 | 2^-1 | `0x3fe0000000000000` | N3220 §7.12.7.10, p. 259 |

## `hypot`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| +∞ | NaN | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 62 |
| NaN | -∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 62 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.4, p. 530 |
| 1 | -∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.4.4, p. 530 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -5 | +0 | 5 | `0x4014000000000000` | N3220 F.10.4.4, p. 530 |
| -0 | 3 | 3 | `0x4008000000000000` | N3220 F.10.4.4, p. 530 |
| -0 | -0 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 62 |
| 3 | 4 | 5 | `0x4014000000000000` | N3220 §7.12.7.4, p. 257 |
| 9007199254740991 × 2^971 | 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | N3220 §7.12.7.4, p. 257 |

## `hypot3`

| Input x | Input y | Input z | Result | Result bits | Source |
|---|---|---|---|---|---|
| +∞ | NaN (canonical) | 1 | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -∞ | NaN (canonical) | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 1 | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -0 | +0 | -0 | +0 | `0x0000000000000000` | Library definition (see the function's documentation) |

## `hypotn`

| Input slice | Result | Result bits | Source |
|---|---|---|---|
| [ ] | +0 | `0x0000000000000000` | Library definition (see the function's documentation) |
| [NaN (canonical)] | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| [NaN (canonical), +∞] | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| [-∞] | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| [-0] | +0 | `0x0000000000000000` | Library definition (see the function's documentation) |
| [-0, -0] | +0 | `0x0000000000000000` | Library definition (see the function's documentation) |

## `midpoint`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | +∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| -∞ | 9007199254740991 × 2^971 | -∞ | `0xfff0000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | +∞ | `0x7ff0000000000000` | Library definition (see the function's documentation) |
| -∞ | -∞ | -∞ | `0xfff0000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -0 | +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -0 | -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| 2.5 | -2.5 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |

## `cbrt`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +0 | `0x0000000000000000` | N3220 F.10.4.1, p. 529 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.4.1, p. 529 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.4.1, p. 529 |
| -∞ | -∞ | `0xfff0000000000000` | N3220 F.10.4.1, p. 529 |
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |

## `fma`

| Input x | Input y | Input z | Result | Result bits | Source |
|---|---|---|---|---|---|
| NaN (canonical) | 1 | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 1 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +0 | 1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| -0 | +∞ | 1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| +∞ | +0 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.10.1, p. 537 |
| +∞ | 1 | -∞ | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| -∞ | -1 | -∞ | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §7.2, p. 52 |
| +∞ | -1 | +0 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §6.3, p. 50 |
| +∞ | 1 | +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §5.4.1, p. 33 |
| 1 | 1 | -∞ | -∞ | `0xfff0000000000000` | IEEE 754-2019 §5.4.1, p. 33 |
| +0 | 1 | +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -0 | 1 | +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| +0 | 1 | -0 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -0 | 1 | -0 | -0 | `0x8000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| -0 | -1 | -0 | +0 | `0x0000000000000000` | IEEE 754-2019 §6.3, p. 50 |
| +0 | 5 | 3 | 3 | `0x4008000000000000` | IEEE 754-2019 §5.4.1, p. 33 |
| -0 | 5 | 3 | 3 | `0x4008000000000000` | IEEE 754-2019 §5.4.1, p. 33 |
| +0 | 5 | -2^-1074 | -2^-1074 | `0x8000000000000001` | IEEE 754-2019 §5.4.1, p. 33 |
| -0 | 5 | -2^-1074 | -2^-1074 | `0x8000000000000001` | IEEE 754-2019 §5.4.1, p. 33 |

## `rsqrt`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| +0 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 62 |
| -0 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §9.2.1, p. 62 |
| +∞ | +0 | `0x0000000000000000` | N3220 F.10.4.9, p. 532 |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.9, p. 532 |
| -1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.9, p. 532 |
| -2^-1074 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.9, p. 532 |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |

## `exp`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | 1 | `0x3ff0000000000000` | N3220 F.10.3.1 |
| -0 | 1 | `0x3ff0000000000000` | N3220 F.10.3.1 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.1 |
| -∞ | +0 | `0x0000000000000000` | N3220 F.10.3.1 |
| 9007199254740991 × 2^-107 | 1 | `0x3ff0000000000000` | Lefèvre and Muller (2003), Table 2, p. 9 |
| -2^-54 | 1 | `0x3ff0000000000000` | Lefèvre and Muller (2003), Table 2, p. 9 |
| 6243314768165359 × 2^-43 | 4503599627370389 × 2^972 | `0x7fefffffffffff2a` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 390207173010335 × 2^-39 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -3277130554578985 × 2^-42 | +0 | `0x0000000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6554261109157969 × 2^-43 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | +0 | `0x0000000000000000` | IEEE 754-2019 §7.5 |

## `expm1`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.3.6 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.3.6 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.6 |
| -∞ | -1 | `0xbff0000000000000` | N3220 F.10.3.6 |
| 1592262918131443 × 2^-103 | 1592262918131443 × 2^-103 | `0x3ca6a09e667f3bcc` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6369051672525773 × 2^-105 | 3184525836262887 × 2^-104 | `0x3ca6a09e667f3bce` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6369051672525773 × 2^-105 | -1592262918131443 × 2^-103 | `0xbca6a09e667f3bcc` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-54 | -2^-54 | `0xbc90000000000000` | correctly rounded value, decided by a high-precision reference; see the function's documentation |
| -2633898417819761 × 2^-46 | -1 | `0xbff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -5267796835639521 × 2^-47 | -9007199254740991 × 2^-53 | `0xbfefffffffffffff` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6243314768165359 × 2^-43 | 4503599627370389 × 2^972 | `0x7fefffffffffff2a` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 390207173010335 × 2^-39 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | -1 | `0xbff0000000000000` | N3220 F.10.3.6 |

## `exp10`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | 1 | `0x3ff0000000000000` | N3220 F.10.3.2 |
| -0 | 1 | `0x3ff0000000000000` | N3220 F.10.3.2 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.2 |
| -∞ | +0 | `0x0000000000000000` | N3220 F.10.3.2 |
| 1 | 10 | `0x4024000000000000` | IEEE 754-2019 §4.3.1; exact |
| 22 | 2384185791015625 × 2^22 | `0x4480f0cf064dd592` | IEEE 754-2019 §4.3.1; exact |
| 23 | 2980232238769531 × 2^25 | `0x44b52d02c7e14af6` | correctly rounded value, decided by a high-precision reference; exactly halfway and rounds to even |
| 2711437152599295 × 2^-43 | 9007199254739873 × 2^971 | `0x7feffffffffffba1` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 5422874305198591 × 2^-44 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -5692958865320787 × 2^-44 | +0 | `0x0000000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2846479432660393 × 2^-43 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -5687663089632115 × 2^-44 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -1421915772408029 × 2^-42 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 7823553867474189 × 2^-107 | 1 | `0x3ff0000000000000` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| 3911776933737095 × 2^-106 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| -3911776933737095 × 2^-107 | 1 | `0x3ff0000000000000` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| -7823553867474191 × 2^-108 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | +0 | `0x0000000000000000` | IEEE 754-2019 §7.5 |

## `exp2`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | 1 | `0x3ff0000000000000` | N3220 F.10.3.4 |
| -0 | 1 | `0x3ff0000000000000` | N3220 F.10.3.4 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.4 |
| -∞ | +0 | `0x0000000000000000` | N3220 F.10.3.4 |
| 1 | 2 | `0x4000000000000000` | IEEE 754-2019 §4.3.1; exact |
| -1074 | 2^-1074 | `0x0000000000000001` | IEEE 754-2019 §4.3.1; exact |
| 1023 | 2^1023 | `0x7fe0000000000000` | IEEE 754-2019 §4.3.1; exact |
| -1075 | +0 | `0x0000000000000000` | exactly halfway between 0 and 2^-1074; rounds to even |
| -4727899999436799 × 2^-42 | 2^-1074 | `0x0000000000000001` | 2^-1075 < 2^x < 2^-1074; correctly rounded value, decided by a high-precision reference |
| -4723501952925697 × 2^-42 | 2^-1074 | `0x0000000000000001` | 2^-1075 < 2^x < 2^-1074; correctly rounded value, decided by a high-precision reference |
| 1024 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| 9007199254740991 × 2^-43 | 4503599627370141 × 2^972 | `0x7feffffffffffd3a` | correctly rounded value, decided by a high-precision reference; the largest finite input |
| 6497320848556797 × 2^-105 | 1 | `0x3ff0000000000000` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| 3248660424278399 × 2^-104 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| -3248660424278399 × 2^-105 | 1 | `0x3ff0000000000000` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| -6497320848556799 × 2^-106 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | Handbook Table 12.4 p. 417; correctly rounded value, decided by a high-precision reference |
| 2^-52 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | correctly rounded value, decided by a high-precision reference; the tiny band's edge |
| 9007199254740991 × 2^-105 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | correctly rounded value, decided by a high-precision reference; the tiny band's edge |
| -2^-52 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | correctly rounded value, decided by a high-precision reference; the tiny band's edge |
| -9007199254740991 × 2^-105 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | correctly rounded value, decided by a high-precision reference; the tiny band's edge |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | +0 | `0x0000000000000000` | IEEE 754-2019 §7.5 |

## `exp2m1`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.3.5 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.3.5 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.5 |
| -∞ | -1 | `0xbff0000000000000` | N3220 F.10.3.5 |
| 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §4.3.1; exact |
| -1 | -2^-1 | `0xbfe0000000000000` | IEEE 754-2019 §4.3.1; exact |
| 53 | 9007199254740991 | `0x433fffffffffffff` | IEEE 754-2019 §4.3.1; exact |
| 54 | 2^54 | `0x4350000000000000` | correctly rounded value, decided by a high-precision reference; exactly halfway and rounds to even |
| 55 | 2^55 | `0x4360000000000000` | IEEE 754-2019 §4.3.1; correctly rounded value, decided by a high-precision reference |
| 1023 | 2^1023 | `0x7fe0000000000000` | IEEE 754-2019 §4.3.1; correctly rounded value, decided by a high-precision reference |
| -53 | -9007199254740991 × 2^-53 | `0xbfefffffffffffff` | IEEE 754-2019 §4.3.1; exact |
| -54 | -1 | `0xbff0000000000000` | correctly rounded value, decided by a high-precision reference; exactly halfway and rounds to even |
| -7599824371187711 × 2^-47 | -9007199254740991 × 2^-53 | `0xbfefffffffffffff` | correctly rounded value, decided by a high-precision reference |
| -7599824371187713 × 2^-47 | -1 | `0xbff0000000000000` | IEEE 754-2019 §4.3.1 |
| 1024 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| 9007199254740991 × 2^-43 | 4503599627370141 × 2^972 | `0x7feffffffffffd3a` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | -1 | `0xbff0000000000000` | N3220 F.10.3.5 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | correctly rounded value, decided by a high-precision reference |
| 2^-960 | 6243314768165359 × 2^-1013 | `0x03e62e42fefa39ef` | Generated threshold; correctly rounded value, decided by a high-precision reference |

## `exp10m1`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.3.3 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.3.3 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.3 |
| -∞ | -1 | `0xbff0000000000000` | N3220 F.10.3.3 |
| 1 | 9 | `0x4022000000000000` | IEEE 754-2019 §4.3.1; exact |
| 15 | 999999999999999 | `0x430c6bf52633fff8` | IEEE 754-2019 §4.3.1; exact |
| 16 | 10000000000000000 | `0x4341c37937e08000` | correctly rounded value, decided by a high-precision reference; exactly halfway and rounds to even |
| 22 | 2384185791015625 × 2^22 | `0x4480f0cf064dd592` | IEEE 754-2019 §4.3.1; correctly rounded value, decided by a high-precision reference |
| 2711437152599295 × 2^-43 | 9007199254739873 × 2^971 | `0x7feffffffffffba1` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 5422874305198591 × 2^-44 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -285971887188207 × 2^-44 | -1 | `0xbff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -4575550195011311 × 2^-48 | -9007199254740991 × 2^-53 | `0xbfefffffffffffff` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | -1 | `0xbff0000000000000` | N3220 F.10.3.3 |
| 2^-1074 | 2^-1073 | `0x0000000000000002` | correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1073 | `0x8000000000000002` | correctly rounded value, decided by a high-precision reference |
| 2^-960 | 2592480341699211 × 2^-1010 | `0x04026bb1bbb55516` | Generated threshold; correctly rounded value, decided by a high-precision reference |

## `log`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.11 |
| -0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.11 |
| 1 | +0 | `0x0000000000000000` | N3220 F.10.3.11 |
| -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -2^-1074 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.11 |
| 2^-1074 | -6548164122079683 × 2^-43 | `0xc0874385446d71c3` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 6243314768165359 × 2^-43 | `0x40862e42fefa39ef` | correctly rounded value, decided by a high-precision reference |
| 4503599627370497 × 2^-52 | 9007199254740991 × 2^-105 | `0x3cafffffffffffff` | correctly rounded value, decided by a high-precision reference; the smallest positive result |
| 9007199254740991 × 2^-53 | -2^-53 | `0xbca0000000000000` | correctly rounded value, decided by a high-precision reference; the smallest negative result |

## `log1p`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.3.14 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.3.14 |
| -1 | -∞ | `0xfff0000000000000` | N3220 F.10.3.14 |
| -4503599627370497 × 2^-52 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -9007199254740991 × 2^971 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.14 |
| 1592262918131443 × 2^-103 | 1592262918131443 × 2^-103 | `0x3ca6a09e667f3bcc` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -1592262918131443 × 2^-103 | -1592262918131443 × 2^-103 | `0xbca6a09e667f3bcc` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6369051672525773 × 2^-105 | 1592262918131443 × 2^-103 | `0x3ca6a09e667f3bcc` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6369051672525773 × 2^-105 | -3184525836262887 × 2^-104 | `0xbca6a09e667f3bce` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2^-53 | 2^-53 | `0x3ca0000000000000` | correctly rounded value, decided by a high-precision reference; see the function's documentation |
| -9007199254740991 × 2^-53 | -2585122521193469 × 2^-46 | `0xc0425e4f7b2737fa` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 6243314768165359 × 2^-43 | `0x40862e42fefa39ef` | correctly rounded value, decided by a high-precision reference |

## `log10`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.12 |
| -0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.12 |
| 1 | +0 | `0x0000000000000000` | N3220 F.10.3.12 |
| -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -2^-1074 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.12 |
| 10 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §4.3.1; exact |
| 2384185791015625 × 2^22 | 22 | `0x4036000000000000` | IEEE 754-2019 §4.3.1; exact |
| 2^-1074 | -1421915772408029 × 2^-42 | `0xc07434e6420f4374` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 5422874305198591 × 2^-44 | `0x40734413509f79ff` | correctly rounded value, decided by a high-precision reference |
| 4503599627370497 × 2^-52 | 7823553867474189 × 2^-106 | `0x3c9bcb7b1526e50d` | correctly rounded value, decided by a high-precision reference; the smallest positive result |
| 9007199254740991 × 2^-53 | -7823553867474191 × 2^-107 | `0xbc8bcb7b1526e50f` | correctly rounded value, decided by a high-precision reference; the smallest negative result |

## `log2`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.15 |
| -0 | -∞ | `0xfff0000000000000` | N3220 F.10.3.15 |
| 1 | +0 | `0x0000000000000000` | N3220 F.10.3.15 |
| -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -2^-1074 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.15 |
| 2 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §4.3.1; exact |
| 2^-1074 | -1074 | `0xc090c80000000000` | IEEE 754-2019 §4.3.1; exact |
| 2^-1022 | -1022 | `0xc08ff00000000000` | IEEE 754-2019 §4.3.1; exact |
| 2^1023 | 1023 | `0x408ff80000000000` | IEEE 754-2019 §4.3.1; exact |
| 9007199254740991 × 2^971 | 1024 | `0x4090000000000000` | correctly rounded value, decided by a high-precision reference |
| 685265247718837 × 2^-1074 | -1126687535561751 × 2^-40 | `0xc09002dd8951f05c` | correctly rounded value, decided by a high-precision reference; the subnormal search's deepest case; 51 identical bits |
| 4503599627370497 × 2^-52 | 6497320848556797 × 2^-104 | `0x3cb71547652b82fd` | correctly rounded value, decided by a high-precision reference; the smallest positive result |
| 9007199254740991 × 2^-53 | -3248660424278399 × 2^-104 | `0xbca71547652b82fe` | correctly rounded value, decided by a high-precision reference; the smallest negative result |

## `log2p1`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.3.16 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.3.16 |
| -1 | -∞ | `0xfff0000000000000` | N3220 F.10.3.16 |
| -4503599627370497 × 2^-52 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.16 |
| -9007199254740991 × 2^971 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.16 |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.16 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.16 |
| 1 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §4.3.1; exact |
| 3 | 2 | `0x4000000000000000` | IEEE 754-2019 §4.3.1; exact |
| -2^-1 | -1 | `0xbff0000000000000` | IEEE 754-2019 §4.3.1; exact |
| 9007199254740991 | 53 | `0x404a800000000000` | IEEE 754-2019 §4.3.1; exact |
| -9007199254740991 × 2^-53 | -53 | `0xc04a800000000000` | IEEE 754-2019 §4.3.1; exact |
| 2^49 | 49 | `0x4048800000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2^48 | 6755399441055745 × 2^-47 | `0x4048000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2^1023 | 1023 | `0x408ff80000000000` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 1024 | `0x4090000000000000` | correctly rounded value, decided by a high-precision reference |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | correctly rounded value, decided by a high-precision reference |
| 2^-960 | 3248660424278399 × 2^-1011 | `0x03f71547652b82fe` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2^-8 | 6484663719341175 × 2^-60 | `0x3f7709c46d7aac77` | correctly rounded value, decided by a high-precision reference |
| -2^-8 | -6510044072543071 × 2^-60 | `0xbf7720d9c06a835f` | correctly rounded value, decided by a high-precision reference |

## `log10p1`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.3.13 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.3.13 |
| -1 | -∞ | `0xfff0000000000000` | N3220 F.10.3.13 |
| -4503599627370497 × 2^-52 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.13 |
| -9007199254740991 × 2^971 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.13 |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.3.13 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.3.13 |
| 9 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §4.3.1; exact |
| 999999999999999 | 15 | `0x402e000000000000` | IEEE 754-2019 §4.3.1; exact |
| 99 | 2 | `0x4000000000000000` | IEEE 754-2019 §4.3.1; exact |
| 2^-1073 | 2^-1074 | `0x0000000000000001` | correctly rounded value, decided by a high-precision reference |
| -2^-1073 | -2^-1074 | `0x8000000000000001` | correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^-53 | -4490817783992583 × 2^-48 | `0xc02fe8bffd88220e` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 5422874305198591 × 2^-44 | `0x40734413509f79ff` | correctly rounded value, decided by a high-precision reference |
| 2^-1074 | +0 | `0x0000000000000000` | correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -0 | `0x8000000000000000` | correctly rounded value, decided by a high-precision reference |
| 2^-960 | 3911776933737095 × 2^-1013 | `0x03dbcb7b1526e50e` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2^-8 | 7808313165262601 × 2^-62 | `0x3f5bbd9e9482af09` | correctly rounded value, decided by a high-precision reference |
| -2^-8 | -1959718538929967 × 2^-60 | `0xbf5bd96a1d7d9cbc` | correctly rounded value, decided by a high-precision reference |

## `sinh`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.2.5 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.2.5 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.2.5 |
| -∞ | -∞ | `0xfff0000000000000` | N3220 F.10.2.5 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 3247657313705851 × 2^-77 | 3247657313705851 × 2^-77 | `0x3e57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6495314627411703 × 2^-78 | 811914328426463 × 2^-75 | `0x3e57137449123ef8` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6495314627411703 × 2^-78 | -811914328426463 × 2^-75 | `0xbe57137449123ef8` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6249411755243645 × 2^-43 | 9007199254740283 × 2^971 | `0x7feffffffffffd3b` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 3124705877621823 × 2^-42 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1; generated threshold |
| -3124705877621823 × 2^-42 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §4.3.1; generated threshold |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| -9007199254740991 × 2^971 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §4.3.1 |
| 1 | 2646317828889793 × 2^-51 | `0x3ff2cd9fc44eb982` | correctly rounded value, decided by a high-precision reference |

## `cosh`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | 1 | `0x3ff0000000000000` | N3220 F.10.2.4 |
| -0 | 1 | `0x3ff0000000000000` | N3220 F.10.2.4 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.2.4 |
| -∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.2.4 |
| 2^-1074 | 1 | `0x3ff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^-79 | 1 | `0x3ff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2^-26 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-26 | 4503599627370497 × 2^-52 | `0x3ff0000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6249411755243645 × 2^-43 | 9007199254740283 × 2^971 | `0x7feffffffffffd3b` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 3124705877621823 × 2^-42 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1; generated threshold |
| -3124705877621823 × 2^-42 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1; generated threshold |
| 9007199254740991 × 2^971 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §4.3.1 |
| 1 | 434338585747285 × 2^-48 | `0x3ff8b07551d9f550` | correctly rounded value, decided by a high-precision reference |

## `tanh`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.2.6 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.2.6 |
| +∞ | 1 | `0x3ff0000000000000` | N3220 F.10.2.6 |
| -∞ | -1 | `0xbff0000000000000` | N3220 F.10.2.6 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 8183583624766079 × 2^-79 | 8183583624766079 × 2^-79 | `0x3e4d12ed0af1a27f` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 63934247068485 × 2^-72 | 8183583624766079 × 2^-79 | `0x3e4d12ed0af1a27f` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -63934247068485 × 2^-72 | -8183583624766079 × 2^-79 | `0xbe4d12ed0af1a27f` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 5365348628892105 × 2^-48 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2682674314446053 × 2^-47 | 1 | `0x3ff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2682674314446053 × 2^-47 | -1 | `0xbff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 1 | `0x3ff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^971 | -1 | `0xbff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 1 | 1714957578484965 × 2^-51 | `0x3fe85efab514f394` | correctly rounded value, decided by a high-precision reference |

## `asinh`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.2.2, p. 526 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.2.2, p. 526 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.2.2, p. 526 |
| -∞ | -∞ | `0xfff0000000000000` | N3220 F.10.2.2, p. 526 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 3247657313705851 × 2^-77 | 3247657313705851 × 2^-77 | `0x3e57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6495314627411703 × 2^-78 | 3247657313705851 × 2^-77 | `0x3e57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6495314627411703 × 2^-78 | -3247657313705851 × 2^-77 | `0xbe57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 3124705877621823 × 2^-42 | `0x408633ce8fb9f87e` | correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^971 | -3124705877621823 × 2^-42 | `0xc08633ce8fb9f87e` | correctly rounded value, decided by a high-precision reference |
| 1 | 7938707516150823 × 2^-53 | `0x3fec34366179d427` | correctly rounded value, decided by a high-precision reference |

## `acosh`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | +0 | `0x0000000000000000` | N3220 F.10.2.1 |
| 9007199254740991 × 2^-53 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.1 |
| +0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.1 |
| -0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.1 |
| -1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.1 |
| 2^-1074 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.1 |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.1 |
| +∞ | +∞ | `0x7ff0000000000000` | N3220 F.10.2.1 |
| 4503599627370497 × 2^-52 | 1592262918131443 × 2^-76 | `0x3e56a09e667f3bcc` | correctly rounded value, decided by a high-precision reference |
| 2 | 5931051093853237 × 2^-52 | `0x3ff5124271980435` | correctly rounded value, decided by a high-precision reference |
| 2^28 | 5658004008649857 × 2^-48 | `0x403419ecb712c481` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^-25 | 5658004008649857 × 2^-48 | `0x403419ecb712c481` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 3124705877621823 × 2^-42 | `0x408633ce8fb9f87e` | correctly rounded value, decided by a high-precision reference |

## `atanh`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.2.3, p. 526 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.2.3, p. 526 |
| 1 | +∞ | `0x7ff0000000000000` | N3220 F.10.2.3, p. 526 |
| -1 | -∞ | `0xfff0000000000000` | N3220 F.10.2.3, p. 526 |
| 4503599627370497 × 2^-52 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.3, p. 526 |
| -4503599627370497 × 2^-52 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.3, p. 526 |
| +∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.3, p. 526 |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.2.3, p. 526 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 4091791812383039 × 2^-78 | 4091791812383039 × 2^-78 | `0x3e4d12ed0af1a27e` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 8183583624766079 × 2^-79 | 63934247068485 × 2^-72 | `0x3e4d12ed0af1a280` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -8183583624766079 × 2^-79 | -63934247068485 × 2^-72 | `0xbe4d12ed0af1a280` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^-53 | 2633898417819761 × 2^-47 | `0x4032b708872320e2` | correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^-53 | -2633898417819761 × 2^-47 | `0xc032b708872320e2` | correctly rounded value, decided by a high-precision reference |
| 2^-1 | 4947709893870347 × 2^-53 | `0x3fe193ea7aad030b` | correctly rounded value, decided by a high-precision reference |

## `sin`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.1.6, p. 525 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.1.6, p. 525 |
| +∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 3247657313705851 × 2^-77 | 3247657313705851 × 2^-77 | `0x3e57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6495314627411703 × 2^-78 | 3247657313705851 × 2^-77 | `0x3e57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6495314627411703 × 2^-78 | -3247657313705851 × 2^-77 | `0xbe57137449123ef6` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-49 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-48 | 4967757600021511 × 2^-105 | `0x3ca1a62633145c07` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 5720744381337239 × 2^-60 | `0x3f7452fc98b34e97` | correctly rounded value, decided by a high-precision reference |

## `cos`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | 1 | `0x3ff0000000000000` | N3220 F.10.1.5, p. 525 |
| -0 | 1 | `0x3ff0000000000000` | N3220 F.10.1.5, p. 525 |
| +∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1074 | 1 | `0x3ff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 1592262918131443 × 2^-77 | 1 | `0x3ff0000000000000` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 6369051672525773 × 2^-79 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -6369051672525773 × 2^-79 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-49 | 4967757600021511 × 2^-106 | `0x3c91a62633145c07` | correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-48 | -1 | `0xbff0000000000000` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | -9007088370953077 × 2^-53 | `0xbfefffe62ecfab75` | correctly rounded value, decided by a high-precision reference |

## `sincos`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | [NaN (canonical), NaN (canonical)] | `[0x7ff8000000000000, 0x7ff8000000000000]` | Library definition (see the function's documentation) |
| NaN | [NaN (canonical), NaN (canonical)] | `[0x7ff8000000000000, 0x7ff8000000000000]` | Library definition (see the function's documentation) |
| NaN | [NaN (canonical), NaN (canonical)] | `[0x7ff8000000000000, 0x7ff8000000000000]` | Library definition (see the function's documentation) |
| NaN | [NaN (canonical), NaN (canonical)] | `[0x7ff8000000000000, 0x7ff8000000000000]` | Library definition (see the function's documentation) |
| +0 | [+0, 1] | `[0x0000000000000000, 0x3ff0000000000000]` | Library definition (see the function's documentation) |
| -0 | [-0, 1] | `[0x8000000000000000, 0x3ff0000000000000]` | Library definition (see the function's documentation) |
| +∞ | [NaN (canonical), NaN (canonical)] | `[0x7ff8000000000000, 0x7ff8000000000000]` | Library definition (see the function's documentation) |
| -∞ | [NaN (canonical), NaN (canonical)] | `[0x7ff8000000000000, 0x7ff8000000000000]` | Library definition (see the function's documentation) |
| 2^-1074 | [2^-1074, 1] | `[0x0000000000000001, 0x3ff0000000000000]` | Library definition (see the function's documentation) |
| 6369051672525773 × 2^-79 | [6369051672525773 × 2^-79, 9007199254740991 × 2^-53] | `[0x3e46a09e667f3bcd, 0x3fefffffffffffff]` | Library definition (see the function's documentation) |
| 6495314627411703 × 2^-78 | [3247657313705851 × 2^-77, 4503599627370495 × 2^-52] | `[0x3e57137449123ef6, 0x3feffffffffffffe]` | Library definition (see the function's documentation) |
| 884279719003555 × 2^-49 | [1, 4967757600021511 × 2^-106] | `[0x3ff0000000000000, 0x3c91a62633145c07]` | Library definition (see the function's documentation) |
| 9007199254740991 × 2^971 | [5720744381337239 × 2^-60, -9007088370953077 × 2^-53] | `[0x3f7452fc98b34e97, 0xbfefffe62ecfab75]` | Library definition (see the function's documentation) |

## `tan`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.1.7, p. 525 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.1.7, p. 525 |
| +∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 4091791812383039 × 2^-78 | 4091791812383039 × 2^-78 | `0x3e4d12ed0af1a27e` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 8183583624766079 × 2^-79 | 63934247068485 × 2^-72 | `0x3e4d12ed0af1a280` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -8183583624766079 × 2^-79 | -63934247068485 × 2^-72 | `0xbe4d12ed0af1a280` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-50 | 9007199254740991 × 2^-53 | `0x3fefffffffffffff` | correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-49 | 16331239353195370 | `0x434d02967c31cdb5` | correctly rounded value, decided by a high-precision reference |
| 884279719003555 × 2^-48 | -4967757600021511 × 2^-105 | `0xbca1a62633145c07` | correctly rounded value, decided by a high-precision reference |
| 1 | 3506970424209875 × 2^-51 | `0x3ff8eb245cbee3a6` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | -1430203701962017 × 2^-58 | `0xbf74530cfe729484` | correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^971 | 1430203701962017 × 2^-58 | `0x3f74530cfe729484` | correctly rounded value, decided by a high-precision reference |

## `atan`

| Input x | Result | Result bits | Source |
|---|---|---|---|
| NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | +0 | `0x0000000000000000` | N3220 F.10.1.3, p. 524 |
| -0 | -0 | `0x8000000000000000` | N3220 F.10.1.3, p. 524 |
| +∞ | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | N3220 F.10.1.3, p. 524 |
| -∞ | -884279719003555 × 2^-49 | `0xbff921fb54442d18` | N3220 F.10.1.3, p. 524 |
| 2^-1074 | 2^-1074 | `0x0000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -2^-1074 | -2^-1074 | `0x8000000000000001` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 8183583624766079 × 2^-79 | 8183583624766079 × 2^-79 | `0x3e4d12ed0af1a27f` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 63934247068485 × 2^-72 | 8183583624766079 × 2^-79 | `0x3e4d12ed0af1a27f` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| -63934247068485 × 2^-72 | -8183583624766079 × 2^-79 | `0xbe4d12ed0af1a27f` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 1 | 884279719003555 × 2^-50 | `0x3fe921fb54442d18` | correctly rounded value, decided by a high-precision reference |
| -1 | -884279719003555 × 2^-50 | `0xbfe921fb54442d18` | correctly rounded value, decided by a high-precision reference |
| 2536144836019041.5 | 3537118876014219 × 2^-51 | `0x3ff921fb54442d16` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 2536144836019042 | 7074237752028439 × 2^-52 | `0x3ff921fb54442d17` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 5805358775541310 | 7074237752028439 × 2^-52 | `0x3ff921fb54442d17` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 5805358775541311 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | Generated threshold; correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^971 | -884279719003555 × 2^-49 | `0xbff921fb54442d18` | correctly rounded value, decided by a high-precision reference |

## `empirical::atan2`

| Input y | Input x | Result | Result bits | Source |
|---|---|---|---|---|
| NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | +∞ | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| +0 | -0 | 884279719003555 × 2^-48 | `0x400921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -0 | -0 | -884279719003555 × 2^-48 | `0xc00921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +0 | +0 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| -0 | +0 | -0 | `0x8000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| +0 | -1 | 884279719003555 × 2^-48 | `0x400921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -0 | -1 | -884279719003555 × 2^-48 | `0xc00921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +0 | 1 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| -0 | 1 | -0 | `0x8000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| -1 | +0 | -884279719003555 × 2^-49 | `0xbff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -1 | -0 | -884279719003555 × 2^-49 | `0xbff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| 1 | +0 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| 1 | -0 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| 2^-1074 | +0 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| 1 | -∞ | 884279719003555 × 2^-48 | `0x400921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -1 | -∞ | -884279719003555 × 2^-48 | `0xc00921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| 1 | +∞ | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| -1 | +∞ | -0 | `0x8000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| 2^-1074 | +∞ | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 61 |
| 9007199254740991 × 2^971 | -∞ | 884279719003555 × 2^-48 | `0x400921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +∞ | 1 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -∞ | 1 | -884279719003555 × 2^-49 | `0xbff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +∞ | -1 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -∞ | -1 | -884279719003555 × 2^-49 | `0xbff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +∞ | +0 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +∞ | +∞ | 884279719003555 × 2^-50 | `0x3fe921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| -∞ | +∞ | -884279719003555 × 2^-50 | `0xbfe921fb54442d18` | IEEE 754-2019 §9.2.1, p. 61 |
| +∞ | -∞ | 2652839157010665 × 2^-50 | `0x4002d97c7f3321d2` | IEEE 754-2019 §9.2.1, p. 61 |
| -∞ | -∞ | -2652839157010665 × 2^-50 | `0xc002d97c7f3321d2` | IEEE 754-2019 §9.2.1, p. 61 |
| 1 | 1 | 884279719003555 × 2^-50 | `0x3fe921fb54442d18` | correctly rounded value, decided by a high-precision reference |
| -1 | 1 | -884279719003555 × 2^-50 | `0xbfe921fb54442d18` | correctly rounded value, decided by a high-precision reference |
| 1 | -1 | 2652839157010665 × 2^-50 | `0x4002d97c7f3321d2` | correctly rounded value, decided by a high-precision reference |
| -1 | -1 | -2652839157010665 × 2^-50 | `0xc002d97c7f3321d2` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 2^-1074 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | correctly rounded value, decided by a high-precision reference; the exponent-difference regimes in the function's documentation |
| 9007199254740991 × 2^971 | -2^-1074 | 884279719003555 × 2^-49 | `0x3ff921fb54442d18` | correctly rounded value, decided by a high-precision reference; the exponent-difference regimes in the function's documentation |
| 2^-1074 | 9007199254740991 × 2^971 | +0 | `0x0000000000000000` | correctly rounded value, decided by a high-precision reference; the tiny-ratio rule in the function's documentation |
| 2^-1074 | -9007199254740991 × 2^971 | 884279719003555 × 2^-48 | `0x400921fb54442d18` | correctly rounded value, decided by a high-precision reference; the exponent-difference regimes in the function's documentation |
| -2^-1074 | 9007199254740991 × 2^971 | -0 | `0x8000000000000000` | correctly rounded value, decided by a high-precision reference; the tiny-ratio rule in the function's documentation |

## `empirical::pown`

| Input x | Input n | Result | Result bits | Source |
|---|---|---|---|---|
| +0 | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | 1 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | -1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | 2 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | -2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | 3 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | -3 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | 9223372036854775807 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +0 | -9223372036854775808 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | 1 | -0 | `0x8000000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | -1 | -∞ | `0xfff0000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | 2 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | -2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | 3 | -0 | `0x8000000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | -3 | -∞ | `0xfff0000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | 9223372036854775807 | -0 | `0x8000000000000000` | N3220 F.10.4.6, p. 531 |
| -0 | -9223372036854775808 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | -1 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | 2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | -2 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | 3 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | -3 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | 9223372036854775807 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| +∞ | -9223372036854775808 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | 1 | -∞ | `0xfff0000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | -1 | -0 | `0x8000000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | 2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | -2 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | 3 | -∞ | `0xfff0000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | -3 | -0 | `0x8000000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | 9223372036854775807 | -∞ | `0xfff0000000000000` | N3220 F.10.4.6, p. 531 |
| -∞ | -9223372036854775808 | +0 | `0x0000000000000000` | N3220 F.10.4.6, p. 531 |
| NaN (canonical) | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.6, p. 531 |
| NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | 1 | `0x3ff0000000000000` | Library definition (see the function's documentation) |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | 1 | `0x3ff0000000000000` | Library definition (see the function's documentation) |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | 1 | `0x3ff0000000000000` | Library definition (see the function's documentation) |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2 | 1023 | 2^1023 | `0x7fe0000000000000` | correctly rounded value, decided by a high-precision reference |
| 2 | 1024 | +∞ | `0x7ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| 2 | -1074 | 2^-1074 | `0x0000000000000001` | correctly rounded value, decided by a high-precision reference |
| 2 | -1075 | +0 | `0x0000000000000000` | correctly rounded value, decided by a high-precision reference |
| -2 | -1075 | -0 | `0x8000000000000000` | correctly rounded value, decided by a high-precision reference |
| 2^-1 | 1074 | 2^-1074 | `0x0000000000000001` | correctly rounded value, decided by a high-precision reference |
| 3 | 34 | 16677181699666568 | `0x434d9fe779881944` | correctly rounded value, decided by a high-precision reference |

## `empirical::compoundn`

| Input x | Input n | Result | Result bits | Source |
|---|---|---|---|---|
| +0 | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +0 | 1 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | -1 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | 2 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | -2 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | 3 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | -3 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | 9223372036854775807 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| +0 | -9223372036854775808 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| -0 | 1 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | -1 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | 2 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | -2 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | 3 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | -3 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | 9223372036854775807 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -0 | -9223372036854775808 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -1 | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | 1 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | -1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | 2 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | -2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | 3 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | -3 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | 9223372036854775807 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| -1 | -9223372036854775808 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | -1 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | 2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | -2 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | 3 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | -3 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | 9223372036854775807 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.2, p. 530 |
| +∞ | -9223372036854775808 | +0 | `0x0000000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | 1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | -1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | 3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | -3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -∞ | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | 1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | -1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | 3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | -3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -2 | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | 1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | -1 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | 3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | -3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| -4503599627370497 × 2^-52 | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.2, p. 530 |
| NaN (canonical) | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.2, p. 530 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | 1023 | 2^1023 | `0x7fe0000000000000` | correctly rounded value, decided by a high-precision reference |
| 1 | 1024 | +∞ | `0x7ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -2^-1 | 1074 | 2^-1074 | `0x0000000000000001` | correctly rounded value, decided by a high-precision reference |
| -2^-1 | 1075 | +0 | `0x0000000000000000` | correctly rounded value, decided by a high-precision reference |
| 2 | 34 | 16677181699666568 | `0x434d9fe779881944` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 1 | 9007199254740991 × 2^971 | `0x7fefffffffffffff` | correctly rounded value, decided by a high-precision reference |
| -9007199254740991 × 2^-53 | -1 | 2^53 | `0x4340000000000000` | correctly rounded value, decided by a high-precision reference |

## `empirical::rootn`

| Input x | Input n | Result | Result bits | Source |
|---|---|---|---|---|
| +0 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | 1 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | -1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | 2 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | -2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | 3 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | -3 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | 9223372036854775807 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +0 | -9223372036854775808 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | 1 | -0 | `0x8000000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | -1 | -∞ | `0xfff0000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | 2 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | -2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | 3 | -0 | `0x8000000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | -3 | -∞ | `0xfff0000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | 9223372036854775807 | -0 | `0x8000000000000000` | N3220 F.10.4.8, p. 531 |
| -0 | -9223372036854775808 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | 1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | -1 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | 2 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | -2 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | 3 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | -3 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | 9223372036854775807 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.8, p. 531 |
| +∞ | -9223372036854775808 | +0 | `0x0000000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | 1 | -∞ | `0xfff0000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | -1 | -0 | `0x8000000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | 3 | -∞ | `0xfff0000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | -3 | -0 | `0x8000000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | 9223372036854775807 | -∞ | `0xfff0000000000000` | N3220 F.10.4.8, p. 531 |
| -∞ | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| NaN (canonical) | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| NaN (canonical) | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN (canonical) | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| NaN | 1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -1 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 9223372036854775807 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -1 | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -1 | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -1 | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -1 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -9007199254740991 × 2^971 | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -9007199254740991 × 2^971 | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -9007199254740991 × 2^971 | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -9007199254740991 × 2^971 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -2^-1074 | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -2^-1074 | -2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -2^-1074 | -9223372036854775808 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -2^-1074 | 0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.8, p. 531 |
| -8 | 3 | -2 | `0xc000000000000000` | correctly rounded value, decided by a high-precision reference |
| -8 | -3 | -2^-1 | `0xbfe0000000000000` | correctly rounded value, decided by a high-precision reference |
| 2^-1074 | 2 | 2^-537 | `0x1e60000000000000` | correctly rounded value, decided by a high-precision reference |
| 9007199254740991 × 2^971 | 2 | 9007199254740991 × 2^459 | `0x5fefffffffffffff` | correctly rounded value, decided by a high-precision reference |
| 1 | -9223372036854775808 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| 1 | 9223372036854775807 | 1 | `0x3ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| -1 | 9223372036854775807 | -1 | `0xbff0000000000000` | correctly rounded value, decided by a high-precision reference |
| 2 | -1 | 2^-1 | `0x3fe0000000000000` | correctly rounded value, decided by a high-precision reference |
| 2^-1074 | -1 | +∞ | `0x7ff0000000000000` | correctly rounded value, decided by a high-precision reference |
| 2 | 37 | 4588763977171453 × 2^-52 | `0x3ff04d74ded141fd` | correctly rounded value, decided by a high-precision reference |

## `empirical::pow`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN (canonical) | +0 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| NaN (canonical) | -0 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| NaN | +0 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +∞ | +0 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 1 | NaN (canonical) | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 1 | -∞ | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 1 | +∞ | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| NaN (canonical) | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 2 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 2^-1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -1 | +∞ | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -1 | -∞ | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 2^-1 | +∞ | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -2^-1 | -∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -2 | +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 2 | -∞ | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +0 | -3 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | -3 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | -2 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | -2^-1 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +0 | 3 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | 3 | -0 | `0x8000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | 2 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | 2^-1 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | 9007199254740994 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -∞ | -3 | -0 | `0x8000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -∞ | -2 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -∞ | 3 | -∞ | `0xfff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -∞ | 2.5 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +∞ | -2^-1 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +∞ | 2^-1074 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -2 | 2^-1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -2 | 2^-1074 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -1 | -5 | -1 | `0xbff0000000000000` | N3220 F.10.4.5, p. 530 |
| -1.5 | 2^63 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.5, p. 530 |
| 2^-1 | -2^63 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.5, p. 530 |
| -1 | 4503599627370497 | -1 | `0xbff0000000000000` | N3220 F.10.4.5, p. 530 |

## `empirical::powr`

| Input x | Input y | Result | Result bits | Source |
|---|---|---|---|---|
| NaN (canonical) | 2 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 2 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| NaN (canonical) | +0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| NaN | -0 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| 1 | NaN (canonical) | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 2^-1 | NaN | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| NaN | 3 | NaN (canonical) | `0x7ff8000000000000` | Library definition (see the function's documentation) |
| -2 | 2 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| -2 | 3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| -2 | 2^-1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -1 | +0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -1 | +∞ | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -2^-1074 | 1 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -∞ | 3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| -∞ | -3 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| +0 | +0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +0 | -0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| -0 | +0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| -0 | -0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +0 | -3 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | -3 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | -2^-1 | +∞ | `0x7ff0000000000000` | N3220 F.10.4.7, p. 531 |
| -0 | -∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| +0 | 3 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | 3 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| -0 | +∞ | +0 | `0x0000000000000000` | N3220 F.10.4.7, p. 531 |
| +∞ | +0 | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| +∞ | -0 | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| +∞ | -2^-1 | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| +∞ | 2^-1074 | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 1 | +∞ | NaN (canonical) | `0x7ff8000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 1 | -∞ | NaN (canonical) | `0x7ff8000000000000` | N3220 F.10.4.7, p. 531 |
| 1 | -7.5 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 3 | +0 | 1 | `0x3ff0000000000000` | IEEE 754-2019 §9.2.1, p. 63 |
| 2^-1074 | -0 | 1 | `0x3ff0000000000000` | N3220 F.10.4.7, p. 531 |
| 2^-1 | +∞ | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 2^-1 | -∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 2 | +∞ | +∞ | `0x7ff0000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
| 9007199254740991 × 2^971 | -∞ | +0 | `0x0000000000000000` | IEEE 754-2019 §9.2.1, p. 64 |
