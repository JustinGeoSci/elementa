// src/transcendental/tables/atan_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: atan (IEEE 754-2019 Table 9.1 (continued) p. 60); atan x = atan c +
// atan((x - c)/(1 + x c)) and, for x > 1, atan x = atan(1/c) - atan((1 - c x)/(x + c));
// the series atan u = sum (-1)^i u^(2i+1)/(2i+1).
// Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::transcendental::wide::Wide;

/// The bound on the reduced argument |u| on every branch, 2^-7 + 2^-20: the
/// row spacing's half plus room for the rounded reciprocal that picks j.
pub(crate) const R_U: f64 = f64::from_bits(0x3F80008000000000);

/// Test-only: pi/2 at 192 bits, rounded to nearest (within 2^-192 relative);
/// the tables' B₀ rows carry the same values.
#[cfg(test)]
pub(crate) const PI_2_WIDE: Wide = Wide {
    sign: false,
    limbs: [0xC90FDAA22168C234, 0xC4C6628B80DC1CD1, 0x29024E088A67CC74],
    exp: 0,
};
/// pi/2 as a double-double: hi is RN(pi/2), the result for x at least `X_SAT2`,
/// and lo (test-only) the nearest double to the rest.
pub(crate) const PI_2_HI: f64 = f64::from_bits(0x3FF921FB54442D18);
#[cfg(test)]
pub(crate) const PI_2_LO: f64 = f64::from_bits(0x3C91A62633145C07);
/// The double below RN(pi/2).
pub(crate) const PRED_PI_2: f64 = f64::from_bits(0x3FF921FB54442D17);

/// For |x| below this, atan x rounds to x (refined against that predicate at 400
/// bits; about cbrt(3) 2^(-80/3)).
pub(crate) const X_TINY_ATAN: f64 = f64::from_bits(0x3E4D12ED0AF1A280);
/// The first double whose arctangent rounds to the double below RN(pi/2).
pub(crate) const X_SAT1: f64 = f64::from_bits(0x43220538781986C4);
/// The first double whose arctangent rounds to RN(pi/2).
pub(crate) const X_SAT2: f64 = f64::from_bits(0x43349FF16B9C1E3F);

/// (Aⱼ hi, Aⱼ lo, Bⱼ hi, Bⱼ lo) for j = 0..64: Aⱼ = atan(j/64) and
/// Bⱼ = pi/2 - atan(j/64) = atan(64/j) (B₀ = pi/2), each hi the nearest double
/// and lo the nearest to the rest (within 2^-106 relative).
pub(crate) static ATAN_TABLE: [(f64, f64, f64, f64); 65] = [
    (
        f64::from_bits(0x0000000000000000),
        f64::from_bits(0x0000000000000000),
        f64::from_bits(0x3FF921FB54442D18),
        f64::from_bits(0x3C91A62633145C07),
    ),
    (
        f64::from_bits(0x3F8FFF555BBB729B),
        f64::from_bits(0xBC2220C39D4DFF50),
        f64::from_bits(0x3FF8E1FCA98CB633),
        f64::from_bits(0x3C71299EE93BE016),
    ),
    (
        f64::from_bits(0x3F9FFD55BBA97625),
        f64::from_bits(0xBC35EC431444912C),
        f64::from_bits(0x3FF8A205FD558740),
        f64::from_bits(0xBC930228C09A91B4),
    ),
    (
        f64::from_bits(0x3FA7FB818430DA2A),
        f64::from_bits(0xBC086EF8F794F105),
        f64::from_bits(0x3FF8621F4822A647),
        f64::from_bits(0xBC626D12837ECC05),
    ),
    (
        f64::from_bits(0x3FAFF55BB72CFDEA),
        f64::from_bits(0xBC3C934D86D23F1D),
        f64::from_bits(0x3FF82250768AC529),
        f64::from_bits(0xBC5E78C96D05AFCB),
    ),
    (
        f64::from_bits(0x3FB3F59F0E7C559D),
        f64::from_bits(0x3C5AC4CE285DF847),
        f64::from_bits(0x3FF7E2A1635C67BE),
        f64::from_bits(0x3C9BF9D9508E7C82),
    ),
    (
        f64::from_bits(0x3FB7EE182602F10F),
        f64::from_bits(0xBC5CFB654C0C3D98),
        f64::from_bits(0x3FF7A319D1E3FE07),
        f64::from_bits(0x3C9775DC87D51FE0),
    ),
    (
        f64::from_bits(0x3FBBE39EBE6F07C3),
        f64::from_bits(0x3C5F7B8F29A05987),
        f64::from_bits(0x3FF763C1685D3C9C),
        f64::from_bits(0x3C6D736A03D2B373),
    ),
    (
        f64::from_bits(0x3FBFD5BA9AAC2F6E),
        f64::from_bits(0xBC4CD37686760C17),
        f64::from_bits(0x3FF7249FAA996A21),
        f64::from_bits(0x3C9A8CC1E7480C68),
    ),
    (
        f64::from_bits(0x3FC1E1FAFB043727),
        f64::from_bits(0xBC4B485914DACF8C),
        f64::from_bits(0x3FF6E5BBF4E3A633),
        f64::from_bits(0x3C9A8068FBBB3283),
    ),
    (
        f64::from_bits(0x3FC3D6EEE8C6626C),
        f64::from_bits(0x3C661A3B0CE9281B),
        f64::from_bits(0x3FF6A71D772B60CB),
        f64::from_bits(0xBC911D212E88C8FD),
    ),
    (
        f64::from_bits(0x3FC5C9811E3EC26A),
        f64::from_bits(0xBC5054AB2C010F3D),
        f64::from_bits(0x3FF668CB307C54CB),
        f64::from_bits(0x3C655B872EA367D6),
    ),
    (
        f64::from_bits(0x3FC7B97B4BCE5B02),
        f64::from_bits(0x3C5347B0B4F881CA),
        f64::from_bits(0x3FF62ACBEACA61B8),
        f64::from_bits(0x3C3C6AC9F134FA91),
    ),
    (
        f64::from_bits(0x3FC9A6A8E96C8626),
        f64::from_bits(0x3C4CF601E7B4348E),
        f64::from_bits(0x3FF5ED2637169C54),
        f64::from_bits(0xBC9F4189DC29459E),
    ),
    (
        f64::from_bits(0x3FCB90D7529260A2),
        f64::from_bits(0x3C217B10D2E0E5AB),
        f64::from_bits(0x3FF5AFE069F1E104),
        f64::from_bits(0x3C58330116E9A3B9),
    ),
    (
        f64::from_bits(0x3FCD77D5DF205736),
        f64::from_bits(0x3C6C648D1534597E),
        f64::from_bits(0x3FF5730098602231),
        f64::from_bits(0x3C9E1994906DD0D7),
    ),
    (
        f64::from_bits(0x3FCF5B75F92C80DD),
        f64::from_bits(0x3C68AB6E3CF7AFBD),
        f64::from_bits(0x3FF5368C951E9CFD),
        f64::from_bits(0xBC996F47948A99F1),
    ),
    (
        f64::from_bits(0x3FD09DC597D86362),
        f64::from_bits(0x3C762E47390CB865),
        f64::from_bits(0x3FF4FA89EE4E1440),
        f64::from_bits(0xBC93E56B9B2ED212),
    ),
    (
        f64::from_bits(0x3FD18BF5A30BF178),
        f64::from_bits(0x3C630CA4748B1BF9),
        f64::from_bits(0x3FF4BEFDEB8130BA),
        f64::from_bits(0x3C8E89234905F110),
    ),
    (
        f64::from_bits(0x3FD278372057EF46),
        f64::from_bits(0xBC7077CDD36DFC81),
        f64::from_bits(0x3FF483ED8C2E3147),
        f64::from_bits(0xBC8477CCB02049B2),
    ),
    (
        f64::from_bits(0x3FD362773707EBCC),
        f64::from_bits(0xBC6963A544B672D8),
        f64::from_bits(0x3FF4495D86823225),
        f64::from_bits(0x3C94D29ADBAB2A62),
    ),
    (
        f64::from_bits(0x3FD44AA436C2AF0A),
        f64::from_bits(0xBC75D5E43C55B3BA),
        f64::from_bits(0x3FF40F5246938156),
        f64::from_bits(0xBC81C8C17BAC6E15),
    ),
    (
        f64::from_bits(0x3FD530AD9951CD4A),
        f64::from_bits(0xBC62566480884082),
        f64::from_bits(0x3FF3D5CFEDEFB9C6),
        f64::from_bits(0xBC881E1A79B537D2),
    ),
    (
        f64::from_bits(0x3FD614840309CFE2),
        f64::from_bits(0xBC7A725715711F00),
        f64::from_bits(0x3FF39CDA5381B920),
        f64::from_bits(0xBC7EF5101E3D70E5),
    ),
    (
        f64::from_bits(0x3FD6F61941E4DEF1),
        f64::from_bits(0xBC7C63AAE6F6E918),
        f64::from_bits(0x3FF3647503CAF55C),
        f64::from_bits(0x3C817E21D9A42C9A),
    ),
    (
        f64::from_bits(0x3FD7D5604B63B3F7),
        f64::from_bits(0x3C769C885C2B249A),
        f64::from_bits(0x3FF32CA3416B401A),
        f64::from_bits(0x3C9BFF041C0992E0),
    ),
    (
        f64::from_bits(0x3FD8B24D394A1B25),
        f64::from_bits(0x3C7B6D0BA3748FA8),
        f64::from_bits(0x3FF2F56805F1A64F),
        f64::from_bits(0xBC74D472D7231F8D),
    ),
    (
        f64::from_bits(0x3FD98CD5454D6B18),
        f64::from_bits(0x3C79E6C988FD0A77),
        f64::from_bits(0x3FF2BEC602F0D252),
        f64::from_bits(0x3C8658E7A1AA32D2),
    ),
    (
        f64::from_bits(0x3FDA64EEC3CC23FD),
        f64::from_bits(0xBC724DEC1B50B7FF),
        f64::from_bits(0x3FF288BFA3512419),
        f64::from_bits(0x3C78E684E7A2281B),
    ),
    (
        f64::from_bits(0x3FDB3A911DA65C6C),
        f64::from_bits(0x3C7AE187B1CA5040),
        f64::from_bits(0x3FF253570CDA95FD),
        f64::from_bits(0x3C85DB888D438FEE),
    ),
    (
        f64::from_bits(0x3FDC0DB4C94EC9F0),
        f64::from_bits(0xBC7CC1CE70934C34),
        f64::from_bits(0x3FF21E8E21F07A9C),
        f64::from_bits(0x3C98D699CF392F14),
    ),
    (
        f64::from_bits(0x3FDCDE53432C1351),
        f64::from_bits(0xBC7A2CFA4418F1AD),
        f64::from_bits(0x3FF1EA6683792844),
        f64::from_bits(0x3C8062C9883530E4),
    ),
    (
        f64::from_bits(0x3FDDAC670561BB4F),
        f64::from_bits(0x3C7A2B7F222F65E2),
        f64::from_bits(0x3FF1B6E192EBBE44),
        f64::from_bits(0x3C9B1B466A88828E),
    ),
    (
        f64::from_bits(0x3FDE77EB7F175A34),
        f64::from_bits(0x3C70E53DC1BF3435),
        f64::from_bits(0x3FF18400747E568B),
        f64::from_bits(0x3C8AD9AD85491DF3),
    ),
    (
        f64::from_bits(0x3FDF40DD0B541418),
        f64::from_bits(0xBC6A3992DC382A23),
        f64::from_bits(0x3FF151C4116F2812),
        f64::from_bits(0x3C94ED588E9B614B),
    ),
    (
        f64::from_bits(0x3FE0039C73C1A40C),
        f64::from_bits(0xBC8B32C949C9D593),
        f64::from_bits(0x3FF1202D1A635B12),
        f64::from_bits(0x3C9F3F8AD7F946D1),
    ),
    (
        f64::from_bits(0x3FE0657E94DB30D0),
        f64::from_bits(0xBC7D5B495F6349E6),
        f64::from_bits(0x3FF0EF3C09D694B0),
        f64::from_bits(0x3C98FCF88AED2E80),
    ),
    (
        f64::from_bits(0x3FE0C6145B5B43DA),
        f64::from_bits(0x3C5974FA13B5404F),
        f64::from_bits(0x3FF0BEF126968B2B),
        f64::from_bits(0x3C900ED691D90802),
    ),
    (
        f64::from_bits(0x3FE1255D9BFBD2A9),
        f64::from_bits(0xBC52BDAEE1C0EE35),
        f64::from_bits(0x3FF08F4C864643C4),
        f64::from_bits(0xBC8A5BFDBD9F2A2C),
    ),
    (
        f64::from_bits(0x3FE1835A88BE7C13),
        f64::from_bits(0x3C8C621CEC00C301),
        f64::from_bits(0x3FF0604E0FE4EF0F),
        f64::from_bits(0xBC9C8AE842EC057A),
    ),
    (
        f64::from_bits(0x3FE1E00BABDEFEB4),
        f64::from_bits(0xBC5928DF287A668F),
        f64::from_bits(0x3FF031F57E54ADBE),
        f64::from_bits(0x3C9338B4259C0270),
    ),
    (
        f64::from_bits(0x3FE23B71E2CC9E6A),
        f64::from_bits(0x3C6C421C9F38224E),
        f64::from_bits(0x3FF0044262DDDDE3),
        f64::from_bits(0x3C8C3BC53E5AAF7A),
    ),
    (
        f64::from_bits(0x3FE2958E59308E31),
        f64::from_bits(0xBC709E73B0C6C087),
        f64::from_bits(0x3FEFAE684F57CC00),
        f64::from_bits(0xBC846479C173E7AF),
    ),
    (
        f64::from_bits(0x3FE2EE628406CBCA),
        f64::from_bits(0x3C8C5D5E9FF0CF8D),
        f64::from_bits(0x3FEF559424818E66),
        f64::from_bits(0x3C6BBBB718DFA201),
    ),
    (
        f64::from_bits(0x3FE345F01CCE37BB),
        f64::from_bits(0x3C81021137C71102),
        f64::from_bits(0x3FEEFE068BBA2275),
        f64::from_bits(0x3C824A3B2E61A70B),
    ),
    (
        f64::from_bits(0x3FE39C391CD4171A),
        f64::from_bits(0xBC82304331D8BF46),
        f64::from_bits(0x3FEEA7BD8BB44317),
        f64::from_bits(0xBC7506E0CFFD1159),
    ),
    (
        f64::from_bits(0x3FE3F13FB89E96F4),
        f64::from_bits(0x3C7ECF8B492644F0),
        f64::from_bits(0x3FEE52B6EFE9C33C),
        f64::from_bits(0x3C83E486C1959596),
    ),
    (
        f64::from_bits(0x3FE445065B795B56),
        f64::from_bits(0xBC7F76D0163F79C8),
        f64::from_bits(0x3FEDFEF04D0EFEDB),
        f64::from_bits(0xBC79F0971D6F161C),
    ),
    (
        f64::from_bits(0x3FE4978FA3269EE1),
        f64::from_bits(0x3C72419A87F2A458),
        f64::from_bits(0x3FEDAC670561BB4F),
        f64::from_bits(0x3C8A2B7F222F65E2),
    ),
    (
        f64::from_bits(0x3FE4E8DE5BB6EC04),
        f64::from_bits(0x3C84A33DBEB3796C),
        f64::from_bits(0x3FED5B184CD16E2C),
        f64::from_bits(0x3C7D521D4EEA7D44),
    ),
    (
        f64::from_bits(0x3FE538F57B89061F),
        f64::from_bits(0xBC81BB74ABDA520C),
        f64::from_bits(0x3FED0B012CFF5412),
        f64::from_bits(0xBC75F07DDBF9EBCC),
    ),
    (
        f64::from_bits(0x3FE587D81F732FBB),
        f64::from_bits(0xBC75E5C9D8C5A950),
        f64::from_bits(0x3FECBC1E89152A76),
        f64::from_bits(0xBC81C0CEAD74734A),
    ),
    (
        f64::from_bits(0x3FE5D58987169B18),
        f64::from_bits(0x3C60028E4BC5E7CA),
        f64::from_bits(0x3FEC6E6D2171BF18),
        f64::from_bits(0x3C8F4BA8D3373E1B),
    ),
    (
        f64::from_bits(0x3FE6220D115D7B8E),
        f64::from_bits(0xBC62B785350EE8C1),
        f64::from_bits(0x3FEC21E9972ADEA3),
        f64::from_bits(0xBC8805D24C938DC2),
    ),
    (
        f64::from_bits(0x3FE66D663923E087),
        f64::from_bits(0xBC76EA6FEBE8BBBA),
        f64::from_bits(0x3FEBD6906F6479AA),
        f64::from_bits(0xBC813E7BA3E2EA15),
    ),
    (
        f64::from_bits(0x3FE6B798920B3D99),
        f64::from_bits(0xBC8A80386188C50E),
        f64::from_bits(0x3FEB8C5E167D1C98),
        f64::from_bits(0xBC519BD9C2741720),
    ),
    (
        f64::from_bits(0x3FE700A7C5784634),
        f64::from_bits(0xBC78C34D25AADEF6),
        f64::from_bits(0x3FEB434EE31013FD),
        f64::from_bits(0xBC80520D0701D877),
    ),
    (
        f64::from_bits(0x3FE748978FBA8E0F),
        f64::from_bits(0x3C47B2A6165884A1),
        f64::from_bits(0x3FEAFB5F18CDCC22),
        f64::from_bits(0xBC8E2EDDFB3CD03C),
    ),
    (
        f64::from_bits(0x3FE78F6BBD5D315E),
        f64::from_bits(0x3C8406A089803740),
        f64::from_bits(0x3FEAB48AEB2B28D2),
        f64::from_bits(0x3C7E8B57B951019B),
    ),
    (
        f64::from_bits(0x3FE7D528289FA093),
        f64::from_bits(0x3C8560821E2F3AA9),
        f64::from_bits(0x3FEA6ECE7FE8B99D),
        f64::from_bits(0x3C7BD7948FF2FAC9),
    ),
    (
        f64::from_bits(0x3FE819D0B7158A4D),
        f64::from_bits(0xBC7BF76229D3B917),
        f64::from_bits(0x3FEA2A25F172CFE4),
        f64::from_bits(0xBC7D700509DAD6CE),
    ),
    (
        f64::from_bits(0x3FE85D69576CC2C5),
        f64::from_bits(0x3C66B66E7FC8B8C3),
        f64::from_bits(0x3FE9E68D511B976B),
        f64::from_bits(0x3C8D9EB0C63689DD),
    ),
    (
        f64::from_bits(0x3FE89FF5FF57F1F8),
        f64::from_bits(0xBC855B9A5E177A1B),
        f64::from_bits(0x3FE9A400A9306839),
        f64::from_bits(0xBC6D6064EEFF375D),
    ),
    (
        f64::from_bits(0x3FE8E17AA99CC05E),
        f64::from_bits(0xBC7EC182AB042F61),
        f64::from_bits(0x3FE9627BFEEB99D3),
        f64::from_bits(0xBC7AA5E488AA6084),
    ),
    (
        f64::from_bits(0x3FE921FB54442D18),
        f64::from_bits(0x3C81A62633145C07),
        f64::from_bits(0x3FE921FB54442D18),
        f64::from_bits(0x3C81A62633145C07),
    ),
];

/// Aⱼ = atan(j/64) at 192 bits (nearest; A₀ = 0).
pub(crate) static ATAN_A_WIDE: [Wide; 65] = [
    Wide {
        sign: false,
        limbs: [0x0000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xFFFAAADDDB94D5BB, 0xE78C564015F76048, 0x20EF65C10DEEF460],
        exp: -7,
    },
    Wide {
        sign: false,
        limbs: [0xFFEAADDD4BB12542, 0x779D776DDA8C6213, 0x806D0294C0DB8816],
        exp: -6,
    },
    Wide {
        sign: false,
        limbs: [0xBFDC0C2186D14FCF, 0x220E10D61DF56EC7, 0x1DDDD64F807F208A],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xFFAADDB967EF4E36, 0xCB2792DC0E2E0D51, 0x319C12CF59D4B2DC],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0x9FACF873E2ACEB58, 0x99C50BBF08E6CDF6, 0x4F5987DA5F9BC867],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xBF70C13017887460, 0x93567E784CF83676, 0x7E0A847982AE0DC3],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xDF1CF5F3783E1BEF, 0x71E5340B30E5D9EE, 0x90D7E50E91A213EE],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xFEADD4D5617B6E32, 0xC897989F3E888EF7, 0x8B3957D95D9AD923],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0x8F0FD7D821B93725, 0xBD37592983A0AF99, 0xE2A15AC29FC00C8E],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x9EB77746331362C3, 0x47619D250360FE85, 0x7752F4F8BADD28DC],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xAE4C08F1F6134EFA, 0xB54D3FEF0C2DE994, 0x2D3E6DD51B06B4CC],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xBDCBDA5E72D81134, 0x7B0B4F881C9C7487, 0x93AD00D6838A2B2B],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xCD35474B643130E7, 0xB00F3DA1A46EEB3A, 0xABF1264C1BC2761C],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xDC86BA9493051022, 0xF621A5C1CB552F02, 0x8645128D3A4B1255],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xEBBEAEF902B9B38C, 0x91A2A68B2FBD78E7, 0xB12CEC2A032FF006],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xFADBAFC96406EB15, 0x6DC79EF5F7A217E5, 0xAA7FA90388B3836B],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x84EE2CBEC31B12C5, 0xC8E721970CABD3A2, 0xAE250AA0B6FD05B1],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x8C5FAD185F8BC130, 0xCA4748B1BF88298D, 0x0FD2E29BC1A4FBD0],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x93C1B902BF7A2DF1, 0x064592406FE1447A, 0x447C219F20D6322C],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x9B13B9B83F5E5E69, 0xC5ABB498D27AF328, 0x08A48F850B2F5600],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xA25521B615784D45, 0x4378754988B8D9E3, 0x4E8278A4345D860C],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xA9856CCA8E6A4EDA, 0x99B7F77BF7D9E8C1, 0x212C39D31EF4D7D4],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xB0A420184E7F0CB1, 0xB51D51DC200A0FC2, 0xB4085CDE97AD6D70],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xB7B0CA0F26F78473, 0x8AA32122DCFE4483, 0x3D843977AE5455CC],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xBEAB025B1D9FBAD3, 0x910B856493411026, 0x25C13C1D5E5DF740],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xC59269CA50D92B6D, 0xA1746E91F50A28DD, 0xC4B7C9E50D3AA1F7],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xCC66AA2A6B58C33C, 0xD9311FA14ED9B7C3, 0x927A005488219614],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xD327761E611FE5B6, 0x427C95E9001E7136, 0x6E0040DD2161A73C],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xD9D488ED32E3635C, 0x30F6394A0806345D, 0x55481118BFB7044D],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xE06DA64A764F7C67, 0xC631ED96798CB803, 0xB614BF2F5F3EB824],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xE6F29A19609A84BA, 0x60B77CE1CA6DC2C8, 0x64B24E873CF283B4],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xED63382B0DDA7B45, 0x6FE445ECBC3A8D03, 0x6E141587261CDF01],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xF3BF5BF8BAD1A21C, 0xA7B837E686ADF3FA, 0x2F20A0B8805D8E48],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xFA06E85AA0A0BE5C, 0x66D23C7D5DC8ECC2, 0x100C92DF8B8B5583],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x801CE39E0D205C99, 0xA6D6C6C54D938596, 0x692486326FE2E1CC],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x832BF4A6D9867E2A, 0x4B6A09CB61A515C0, 0xF1155CD8774DDFBC],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x8630A2DADA1ED065, 0xD3E84ED5013CA37D, 0x92A950DA94553291],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x892AECDFDE9547B5, 0x094478FC472B4AFB, 0x8FBE7B9FB9DDF67F],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x8C1AD445F3E09B8C, 0x439D801860205920, 0xF8E244490311CE07],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x8F005D5EF7F59F9B, 0x5C835E1665C43747, 0x918A67E0652B375D],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x91DB8F1664F350E2, 0x10E4F9C1126E021F, 0xD995E8D1FC353437],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x94AC72C9847186F6, 0x18C4F393F78A32F8, 0xF38AE0F47A945EDA],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x97731420365E538B, 0xABD3FE19F1AEB6B2, 0x9798DB274070578E],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x9A2F80E671BDDA20, 0x4226F8E2204FF3BC, 0xDAE46F0617489D5C],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x9CE1C8E6A0B8CDB9, 0xF799C4E8174CF11C, 0x5A2AC6A3B26E793F],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0x9F89FDC4F4B7A1EC, 0xF8B492644F0701DF, 0x9D743D1BC801ACAA],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xA22832DBCADAAE08, 0x92FE9C08637AF0E5, 0xD084146D4FD55BE4],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xA4BC7D1934F70924, 0x19A87F2A457DAC9E, 0xE3F08689EEB2B9E7],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xA746F2DDB7602294, 0x67B7D66F2D74E019, 0x21B81774D87A36A5],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xA9C7ABDC4830F5C8, 0x916A84B5BE7933F5, 0xF9971655E427BF1C],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xAC3EC0FB997DD6A1, 0xA36273A56AFA8EF4, 0x183DB5406C42068D],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xAEAC4C38B4D8C080, 0x14725E2F3E52070A, 0x03742B4643EFFE26],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xB110688AEBDC6F6A, 0x43D65788B9F6A7B5, 0x09E2828D4DF9E1C7],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xB36B31C91F043691, 0x590141744462F939, 0xE469FF280783F6FE],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xB5BCC49059ECC4AF, 0xF8F3CEE75E3907D5, 0x75216F47B3891E08],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xB8053E2BC2319E73, 0xCB2DA55210A4443D, 0x3D7AECC114C79A81],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xBA44BC7DD470782F, 0x654C2CB10942E386, 0x23228454D454A343],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xBC7B5DEAE98AF280, 0xD4113006E80FB290, 0x13FAB81F5BA4AB8A],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xBEA94144FD049AAC, 0x1043C5E755282E7D, 0x01438341F13D5C3A],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xC0CE85B8AC526640, 0x89DD62C46E92FA24, 0xD58EE867AEF436F6],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xC2EB4ABB661628B5, 0xB373FE45C61BB9FA, 0xE970EC0E0E4BAA67],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xC4FFAFFABF8FBD54, 0x8CB43D10BC9E0221, 0x4DA621B60039834F],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xC70BD54CE602EE13, 0xE7D54FBD09F2BE38, 0x0E9C986EAF9B702B],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xC90FDAA22168C234, 0xC4C6628B80DC1CD1, 0x29024E088A67CC74],
        exp: -1,
    },
];

/// Bⱼ = pi/2 - atan(j/64) at 192 bits (nearest; B₀ = pi/2).
pub(crate) static ATAN_B_WIDE: [Wide; 65] = [
    Wide {
        sign: false,
        limbs: [0xC90FDAA22168C234, 0xC4C6628B80DC1CD1, 0x29024E088A67CC74],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC70FE54C65B19889, 0x4CF749DF00B02E10, 0x98C06F3D084BEE8B],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC5102FEAAC39FD9F, 0xBAE7ECADC971EB48, 0xDB0099FE37645E54],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC310FA41153237B6, 0x4BB5F204CFEC715A, 0xF0135F560E63D370],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC11283B4562947C3, 0x0E6D25F4A06AAC66, 0x9F756D720F9926DD],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBF150B1AE33DF37F, 0x3B2A11CF904DAFF1, 0xC40CB58AE46E0FEE],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBD18CE8F1FF03AEE, 0xBB90FAA3FC0C9969, 0xC121A5C0F23CEB98],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBB1E0B42E9E4E075, 0xCDA80F4ACDCDBF32, 0x3FF4CFB7A14DAB35],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB924FD54CB510B51, 0x983CE9018CF393E1, 0xB04EB88AF48E1EE2],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB72DDFA71D319B50, 0x0D1F7766506806DD, 0xECAE22B0366FCAE2],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB538EBB95B0655DC, 0x5BDA2EE6E06FFD00, 0x7A17EF69730C2758],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB3465983E2A65855, 0x6E1CBA8D9F565F9E, 0xA35A804DE706F5DA],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB1565F56530DC00E, 0x3564F89A7D488E40, 0x368CADEDB9F6870F],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAF6931B8B4E29C17, 0xCEC47AD74C4E3F69, 0xD384293F06EF7DB1],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAD7F034F8F082030, 0x66022DD3477176F0, 0xD839ABB6E31E6A29],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAB9804C301118BC3, 0x32920DBA1AE46DB4, 0x32DCB0834A01CE73],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA9B464A8F4E7E4D2, 0x170D6EACC1E7D9D4, 0x73B258E819515C07],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA7D44F7270A1FD83, 0x528C9A25BDB127E8, 0x7D790B605CA88B08],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA5F7EF5C0985D1E8, 0x9234905F10FA126D, 0xE50D956199FE8D80],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA41F6C61718A36B8, 0x8334FDFB64E3CBB2, 0x97E345A0C2323FE9],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA24AEC3411912A9A, 0x535B75654C3D6007, 0x26D92A27479BF6F4],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA07A92349C0AAEE3, 0x73E845391EADE658, 0x5561AFDF7D506AF1],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9EAE7F6F7DCE2E7E, 0x1E5864AC82E5A2A0, 0xE0B73F93C2AA967F],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9CE6D29C0DC8FF08, 0x577F0E1478D998E0, 0x7C0036D0E47C7118],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9B23A81E57AAE117, 0xE21D9A42C99C8BB0, 0x59A13FAA9ED2B701],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x99651A0B5A00D37F, 0xE08381325C0BD8C7, 0x9F91FF0132D04EA4],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x97AB402F8D327759, 0x5C6946E703999299, 0xB7D45B8F471923F6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x95F6301786929165, 0x8E7A1AA32D25AEE0, 0x4463CDF3685F66EF],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9445FD1A8920C8C7, 0x34273D1140D48083, 0x8D823DD1420F62A5],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x929AB866D4AFE95D, 0xB888D438FEDA8FB9, 0xD3B049C25A7A0B61],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x90F4710F83D4E31A, 0xD339E725E278EED0, 0x3B7D1E3CB2981E6B],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8F53341BC9422106, 0x2C9883530E40AC1F, 0x0FD5BA66BB2B2B87],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8DB70C975DF22363, 0x68CD511051CD7990, 0x4D7D48A6C0E094B4],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8C2003A3F2B459AD, 0x9AD85491DF309FD2, 0x9D3A25DA6A5068E2],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8A8E208B7940929D, 0xAB11D36C2969E1A0, 0xA4FF2950A784F713],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x890168D31AD893E7, 0xF15AFF28DA125A05, 0xF4700AEF52765B8E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8779E04EB4A5831F, 0x9F115DA5D00991F0, 0xB0779F9C4EC0DC96],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x85F78934B4595A01, 0xDAD23B21003DCB12, 0x5FADA59B403D332C],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x847A6432321E1E5A, 0x4024260D5D467753, 0x61231038AD78D134],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8302707F2778746E, 0xA2F7A27F50CBF040, 0xAC912BE408DEE571],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x818FABF2A56DF267, 0x1684B3804DFA012D, 0x603D1A1857D230C6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x80221316EEEF19C3, 0xBC53E5AAF7A51BC1, 0x3C37599F8C4D3258],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xFD73427ABE5FFD73, 0x70C7D1830A2E06A9, 0x5E79BB1C9A3B3A0E],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xFAACA1240C7330DD, 0xDDB8C6FD100982EF, 0xBA6BC0E9D45F415A],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xF7F0345DD113AA49, 0x4765CC34E16845E5, 0x77202D0AFD86FB8C],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xF53DEC5DA218B6AF, 0x91F3002EEA6B4885, 0xF7D9D56D62611FA9],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xF295B77F4E19E27C, 0x90D832B2B2B137C2, 0xB4905EF54CCDEC3E],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xEFF7826877F6D660, 0xF68E290E9E3D48BC, 0x818087A3C4FA3D04],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xED63382B0DDA7B45, 0x6FE445ECBC3A8D03, 0x6E141587261CDF01],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xEAD8C2668B7161D5, 0x21D4EEA7D4435989, 0x304C849C3C556243],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xE8580967FAA08EA0, 0xF8224061433F05AC, 0x586D85BB30A7D9CC],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xE5E0F448A953ADC7, 0xE62A517196BDAAAE, 0x39C6E6D0A88D925B],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xE373690B8DF8C3E9, 0x751A66E7C3663298, 0x4E9070CAD0DF9AC2],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xE10F4CB956F514FF, 0x45B66D8E47C191ED, 0x48221983C6D5B721],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xDEB4837B23CD4DD8, 0x308B83A2BD554068, 0x6D9A9CE90D4BA1EA],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xDC62F0B3E8E4BFB9, 0x9098F62FA37F31CC, 0xDCE32CC961467AE0],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xDA1A7718809FE5F5, 0xBE5F1FC4F113F565, 0x1489AF500007FE67],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xD7DAF8C66E610C3A, 0x24409865F875561C, 0x2EE217BC407AF5A5],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xD5A45759594691E8, 0xB57B951019A88712, 0x3E09E3F1B92AED5E],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xD37673FF45CCE9BD, 0x7948FF2FAC900B25, 0x50C118CF23923CAE],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xD1512F8B967F1E28, 0xFFAF625293253F7D, 0x7C75B3A965DB61F2],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xCF346A88DCBB5BB3, 0xD618C6D13B9C7FA7, 0x6893B0030683EE81],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xCD2005498341C714, 0xFCD88806451A3781, 0x045E7A5B14961599],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xCB13DFF75CCE9655, 0xA1B77559F7C57B6A, 0x436803A2653428BD],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xC90FDAA22168C234, 0xC4C6628B80DC1CD1, 0x29024E088A67CC74],
        exp: -1,
    },
];

/// The fast polynomial atan u = u + u^3 P(u^2): P's coefficients -1/3, 1/5,
/// -1/7, 1/9, each rounded to the nearest double.
pub(crate) static ATAN_FAST: [f64; 4] = [
    f64::from_bits(0xBFD5555555555555),
    f64::from_bits(0x3FC999999999999A),
    f64::from_bits(0xBFC2492492492492),
    f64::from_bits(0x3FBC71C71C71C71C),
];

/// The accurate series' coefficients (-1)^i/(2i + 1), i = 0..13, at 192 bits.
pub(crate) static ATAN_WIDE: [Wide; 14] = [
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: true,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCD],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x9249249249249249, 0x2492492492492492, 0x4924924924924925],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xE38E38E38E38E38E, 0x38E38E38E38E38E3, 0x8E38E38E38E38E39],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xBA2E8BA2E8BA2E8B, 0xA2E8BA2E8BA2E8BA, 0x2E8BA2E8BA2E8BA3],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0x9D89D89D89D89D89, 0xD89D89D89D89D89D, 0x89D89D89D89D89D9],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0x8888888888888888, 0x8888888888888888, 0x8888888888888889],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xF0F0F0F0F0F0F0F0, 0xF0F0F0F0F0F0F0F0, 0xF0F0F0F0F0F0F0F1],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xD79435E50D79435E, 0x50D79435E50D7943, 0x5E50D79435E50D79],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xC30C30C30C30C30C, 0x30C30C30C30C30C3, 0x0C30C30C30C30C31],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xB21642C8590B2164, 0x2C8590B21642C859, 0x0B21642C8590B216],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xA3D70A3D70A3D70A, 0x3D70A3D70A3D70A3, 0xD70A3D70A3D70A3D],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0x97B425ED097B425E, 0xD097B425ED097B42, 0x5ED097B425ED097B],
        exp: -5,
    },
];

/// The `atan_fast` claim: 1/2^76 (absolute, over |u| <= `R_U`).
pub(crate) const ATAN_FAST_POLY_BOUND: f64 = f64::from_bits(0x3B30000000000000);
/// The `atan_accurate` claim: 1/2^205 (absolute, over |u| <= `R_U`).
pub(crate) const ATAN_ACCURATE_POLY_BOUND: f64 = f64::from_bits(0x3320000000000000);

/// Test-only: atan x at 192 bits (nearest), as (x, atan x).
#[cfg(test)]
pub(crate) static ATAN_REFERENCE: [(u64, Wide); 6] = [
    (
        0x3F747AE147AE147B,
        Wide {
            sign: false,
            limbs: [0xA3D6B0C34A95A64D, 0xA2DE036D79A10F31, 0x34564585897E8B5D],
            exp: -8,
        },
    ),
    (
        0x3FD3333333333333,
        Wide {
            sign: false,
            limbs: [0x9539D330F5782DA1, 0x27C94741FA753DE1, 0x051568AE6ECE409B],
            exp: -2,
        },
    ),
    (
        0x3FEFAE147AE147AE,
        Wide {
            sign: false,
            limbs: [0xC7C687B990A33A76, 0x581EEA7C97C105D1, 0x61A9B6D2EAC88219],
            exp: -1,
        },
    ),
    (
        0x3FF8000000000000,
        Wide {
            sign: false,
            limbs: [0xFB985E940FB4D900, 0x7887AF0CBBC9E141, 0xA9936652560DCE43],
            exp: -1,
        },
    ),
    (
        0x4059000000000000,
        Wide {
            sign: false,
            limbs: [0xC7C82F596F790C5F, 0x6E62874F403F7419, 0x4638743F5D54D15E],
            exp: 0,
        },
    ),
    (
        0x4202A05F20000000,
        Wide {
            sign: false,
            limbs: [0xC90FDAA1EA6F0281, 0x154AED1BD6E0ADCD, 0x64560002C6C90ADA],
            exp: 0,
        },
    ),
];

/// Test-only: the named cases as (x, RN(atan x)): the Lefevre-Muller 2003 and
/// Handbook rows, the 25 deepest cases of the worst-case file, its listed inputs
/// at the tiny regime's ends and in the saturation regimes, and each threshold
/// with its neighbors.
#[cfg(test)]
pub(crate) static ATAN_NAMED: [(u64, u64); 41] = [
    (0x3EAE000000000546, 0x3EADFFFFFFFFFC7C),
    (0x3F422E8D75E2BC7F, 0x3F422E8D5694AD2C),
    (0x3FCA933FE176B375, 0x3FCA33F32AC5CEB5),
    (0x3FE7BA49F739829F, 0x3FE46AC372243536),
    (0x42806B2E7E1699E9, 0x3FF921FB5444254D),
    (0x3EBE000000001518, 0x3EBDFFFFFFFFF1F0),
    (0x3ECE000000005460, 0x3ECDFFFFFFFFC7C0),
    (0x3ED6800000008E62, 0x3ED67FFFFFFFA114),
    (0x4006298B5896ED3C, 0x3FF3970E827504C7),
    (0x412C721FD48F4418, 0x3FF921FA3447AF56),
    (0x41CEB19A7B5C3292, 0x3FF921FB540173D7),
    (0x42ECCDA26AD0CD1C, 0x3FF921FB54442D06),
    (0x4007C1B13A563FFB, 0x3FF3EF83E3F4ECA7),
    (0x405951AEA9307F55, 0x3FF8F98A0C1EEA2C),
    (0x4063E450E3933B22, 0x3FF9083E300CF545),
    (0x408528D5482FEB35, 0x3FF91BEEB637F560),
    (0x4192F42B6404AA19, 0x3FF921FB50E3C204),
    (0x41A3CA8628823BA0, 0x3FF921FB52A640BF),
    (0x420A90614216A467, 0x3FF921FB543F5B8C),
    (0x421440A26DA37AB5, 0x3FF921FB5441041B),
    (0x3E881C5052D64A35, 0x3E881C5052D649EC),
    (0x3F7184191AA31A6F, 0x3F7184121B4A9F21),
    (0x4080FFDECAE7B75C, 0x3FF91A73BE95A45D),
    (0x41C853AE4161433D, 0x3FF921FB53EFFD4C),
    (0x422962E0F25FDCCD, 0x3FF921FB5442EA66),
    (0x43349FF16B9C1E3E, 0x3FF921FB54442D17),
    (0x3E57137449123EF7, 0x3E57137449123EF6),
    (0x3E4D12ED0AF1A14A, 0x3E4D12ED0AF1A14A),
    (0x3E4D12ED0AF1A14B, 0x3E4D12ED0AF1A14B),
    (0x3E4D12ED0AF1A14C, 0x3E4D12ED0AF1A14C),
    (0x3E4D12ED0AF1A27D, 0x3E4D12ED0AF1A27D),
    (0x3E4D12ED0AF1A27E, 0x3E4D12ED0AF1A27E),
    (0x3E4D12ED0AF1A27F, 0x3E4D12ED0AF1A27F),
    (0x43220538781986C3, 0x3FF921FB54442D16),
    (0x4329153D9443ED0B, 0x3FF921FB54442D17),
    (0x3E4D12ED0AF1A280, 0x3E4D12ED0AF1A27F),
    (0x3E4D12ED0AF1A281, 0x3E4D12ED0AF1A280),
    (0x43220538781986C4, 0x3FF921FB54442D17),
    (0x43220538781986C5, 0x3FF921FB54442D17),
    (0x43349FF16B9C1E3F, 0x3FF921FB54442D18),
    (0x43349FF16B9C1E40, 0x3FF921FB54442D18),
];
