// src/transcendental/tables/exp_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: exp(x) = 2^(k/128) e^r, r = x - (k/128) ln 2 (the exponent
// identity; exp is IEEE 754-2019 Table 9.1 p. 59). Coefficients are 1/k!
// from the exponential series. Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::transcendental::wide::Wide;

/// 128 / ln 2, for computing k = roundeven(x * `INV_LN2_128`).
pub(crate) const INV_LN2_128: f64 = f64::from_bits(0x40671547652B82FE);
/// ln 2 / 128, high part (low 20 significand bits zero, so k*L1 is exact for |k| < 2^18).
pub(crate) const L1: f64 = f64::from_bits(0x3F762E42FEF00000);
pub(crate) const L2: f64 = f64::from_bits(0x3D6473DE6AF278ED);
pub(crate) const L3: f64 = f64::from_bits(0xB9E9FF0342542FC3);

/// Fast-path Taylor coefficients 1/3!, 1/4!, 1/5!, 1/6!.
pub(crate) static EXP_FAST: [f64; 4] = [
    f64::from_bits(0x3FC5555555555555),
    f64::from_bits(0x3FA5555555555555),
    f64::from_bits(0x3F81111111111111),
    f64::from_bits(0x3F56C16C16C16C17),
];

pub(crate) static EXP2_J_DD: [(f64, f64); 128] = [
    (
        f64::from_bits(0x3FF0000000000000),
        f64::from_bits(0x0000000000000000),
    ),
    (
        f64::from_bits(0x3FF0163DA9FB3335),
        f64::from_bits(0x3C9B61299AB8CDB7),
    ),
    (
        f64::from_bits(0x3FF02C9A3E778061),
        f64::from_bits(0xBC719083535B085D),
    ),
    (
        f64::from_bits(0x3FF04315E86E7F85),
        f64::from_bits(0xBC90A31C1977C96E),
    ),
    (
        f64::from_bits(0x3FF059B0D3158574),
        f64::from_bits(0x3C8D73E2A475B465),
    ),
    (
        f64::from_bits(0x3FF0706B29DDF6DE),
        f64::from_bits(0xBC8C91DFE2B13C27),
    ),
    (
        f64::from_bits(0x3FF0874518759BC8),
        f64::from_bits(0x3C6186BE4BB284FF),
    ),
    (
        f64::from_bits(0x3FF09E3ECAC6F383),
        f64::from_bits(0x3C91487818316136),
    ),
    (
        f64::from_bits(0x3FF0B5586CF9890F),
        f64::from_bits(0x3C98A62E4ADC610B),
    ),
    (
        f64::from_bits(0x3FF0CC922B7247F7),
        f64::from_bits(0x3C901EDC16E24F71),
    ),
    (
        f64::from_bits(0x3FF0E3EC32D3D1A2),
        f64::from_bits(0x3C403A1727C57B53),
    ),
    (
        f64::from_bits(0x3FF0FB66AFFED31B),
        f64::from_bits(0xBC6B9BEDC44EBD7B),
    ),
    (
        f64::from_bits(0x3FF11301D0125B51),
        f64::from_bits(0xBC96C51039449B3A),
    ),
    (
        f64::from_bits(0x3FF12ABDC06C31CC),
        f64::from_bits(0xBC51B514B36CA5C7),
    ),
    (
        f64::from_bits(0x3FF1429AAEA92DE0),
        f64::from_bits(0xBC932FBF9AF1369E),
    ),
    (
        f64::from_bits(0x3FF15A98C8A58E51),
        f64::from_bits(0x3C82406AB9EEAB0A),
    ),
    (
        f64::from_bits(0x3FF172B83C7D517B),
        f64::from_bits(0xBC819041B9D78A76),
    ),
    (
        f64::from_bits(0x3FF18AF9388C8DEA),
        f64::from_bits(0xBC911023D1970F6C),
    ),
    (
        f64::from_bits(0x3FF1A35BEB6FCB75),
        f64::from_bits(0x3C8E5B4C7B4968E4),
    ),
    (
        f64::from_bits(0x3FF1BBE084045CD4),
        f64::from_bits(0xBC995386352EF607),
    ),
    (
        f64::from_bits(0x3FF1D4873168B9AA),
        f64::from_bits(0x3C9E016E00A2643C),
    ),
    (
        f64::from_bits(0x3FF1ED5022FCD91D),
        f64::from_bits(0xBC91DF98027BB78C),
    ),
    (
        f64::from_bits(0x3FF2063B88628CD6),
        f64::from_bits(0x3C8DC775814A8495),
    ),
    (
        f64::from_bits(0x3FF21F49917DDC96),
        f64::from_bits(0x3C82A97E9494A5EE),
    ),
    (
        f64::from_bits(0x3FF2387A6E756238),
        f64::from_bits(0x3C99B07EB6C70573),
    ),
    (
        f64::from_bits(0x3FF251CE4FB2A63F),
        f64::from_bits(0x3C8AC155BEF4F4A4),
    ),
    (
        f64::from_bits(0x3FF26B4565E27CDD),
        f64::from_bits(0x3C82BD339940E9D9),
    ),
    (
        f64::from_bits(0x3FF284DFE1F56381),
        f64::from_bits(0xBC9A4C3A8C3F0D7E),
    ),
    (
        f64::from_bits(0x3FF29E9DF51FDEE1),
        f64::from_bits(0x3C8612E8AFAD1255),
    ),
    (
        f64::from_bits(0x3FF2B87FD0DAD990),
        f64::from_bits(0xBC410ADCD6381AA4),
    ),
    (
        f64::from_bits(0x3FF2D285A6E4030B),
        f64::from_bits(0x3C90024754DB41D5),
    ),
    (
        f64::from_bits(0x3FF2ECAFA93E2F56),
        f64::from_bits(0x3C71CA0F45D52383),
    ),
    (
        f64::from_bits(0x3FF306FE0A31B715),
        f64::from_bits(0x3C86F46AD23182E4),
    ),
    (
        f64::from_bits(0x3FF32170FC4CD831),
        f64::from_bits(0x3C8A9CE78E18047C),
    ),
    (
        f64::from_bits(0x3FF33C08B26416FF),
        f64::from_bits(0x3C932721843659A6),
    ),
    (
        f64::from_bits(0x3FF356C55F929FF1),
        f64::from_bits(0xBC8B5CEE5C4E4628),
    ),
    (
        f64::from_bits(0x3FF371A7373AA9CB),
        f64::from_bits(0xBC963AEABF42EAE2),
    ),
    (
        f64::from_bits(0x3FF38CAE6D05D866),
        f64::from_bits(0xBC9E958D3C9904BD),
    ),
    (
        f64::from_bits(0x3FF3A7DB34E59FF7),
        f64::from_bits(0xBC75E436D661F5E3),
    ),
    (
        f64::from_bits(0x3FF3C32DC313A8E5),
        f64::from_bits(0xBC9EFFF8375D29C3),
    ),
    (
        f64::from_bits(0x3FF3DEA64C123422),
        f64::from_bits(0x3C8ADA0911F09EBC),
    ),
    (
        f64::from_bits(0x3FF3FA4504AC801C),
        f64::from_bits(0xBC97D023F956F9F3),
    ),
    (
        f64::from_bits(0x3FF4160A21F72E2A),
        f64::from_bits(0xBC5EF3691C309278),
    ),
    (
        f64::from_bits(0x3FF431F5D950A897),
        f64::from_bits(0xBC81C7DDE35F7999),
    ),
    (
        f64::from_bits(0x3FF44E086061892D),
        f64::from_bits(0x3C489B7A04EF80D0),
    ),
    (
        f64::from_bits(0x3FF46A41ED1D0057),
        f64::from_bits(0x3C9C944BD1648A76),
    ),
    (
        f64::from_bits(0x3FF486A2B5C13CD0),
        f64::from_bits(0x3C73C1A3B69062F0),
    ),
    (
        f64::from_bits(0x3FF4A32AF0D7D3DE),
        f64::from_bits(0x3C99CB62F3D1BE56),
    ),
    (
        f64::from_bits(0x3FF4BFDAD5362A27),
        f64::from_bits(0x3C7D4397AFEC42E2),
    ),
    (
        f64::from_bits(0x3FF4DCB299FDDD0D),
        f64::from_bits(0x3C98ECDBBC6A7833),
    ),
    (
        f64::from_bits(0x3FF4F9B2769D2CA7),
        f64::from_bits(0xBC94B309D25957E3),
    ),
    (
        f64::from_bits(0x3FF516DAA2CF6642),
        f64::from_bits(0xBC8F768569BD93EF),
    ),
    (
        f64::from_bits(0x3FF5342B569D4F82),
        f64::from_bits(0xBC807ABE1DB13CAD),
    ),
    (
        f64::from_bits(0x3FF551A4CA5D920F),
        f64::from_bits(0xBC8D689CEFEDE59B),
    ),
    (
        f64::from_bits(0x3FF56F4736B527DA),
        f64::from_bits(0x3C99BB2C011D93AD),
    ),
    (
        f64::from_bits(0x3FF58D12D497C7FD),
        f64::from_bits(0x3C8295E15B9A1DE8),
    ),
    (
        f64::from_bits(0x3FF5AB07DD485429),
        f64::from_bits(0x3C96324C054647AD),
    ),
    (
        f64::from_bits(0x3FF5C9268A5946B7),
        f64::from_bits(0x3C3C4B1B816986A2),
    ),
    (
        f64::from_bits(0x3FF5E76F15AD2148),
        f64::from_bits(0x3C9BA6F93080E65E),
    ),
    (
        f64::from_bits(0x3FF605E1B976DC09),
        f64::from_bits(0xBC93E2429B56DE47),
    ),
    (
        f64::from_bits(0x3FF6247EB03A5585),
        f64::from_bits(0xBC9383C17E40B497),
    ),
    (
        f64::from_bits(0x3FF6434634CCC320),
        f64::from_bits(0xBC8C483C759D8933),
    ),
    (
        f64::from_bits(0x3FF6623882552225),
        f64::from_bits(0xBC9BB60987591C34),
    ),
    (
        f64::from_bits(0x3FF68155D44CA973),
        f64::from_bits(0x3C6038AE44F73E65),
    ),
    (
        f64::from_bits(0x3FF6A09E667F3BCD),
        f64::from_bits(0xBC9BDD3413B26456),
    ),
    (
        f64::from_bits(0x3FF6C012750BDABF),
        f64::from_bits(0xBC72895667FF0B0D),
    ),
    (
        f64::from_bits(0x3FF6DFB23C651A2F),
        f64::from_bits(0xBC6BBE3A683C88AB),
    ),
    (
        f64::from_bits(0x3FF6FF7DF9519484),
        f64::from_bits(0xBC883C0F25860EF6),
    ),
    (
        f64::from_bits(0x3FF71F75E8EC5F74),
        f64::from_bits(0xBC816E4786887A99),
    ),
    (
        f64::from_bits(0x3FF73F9A48A58174),
        f64::from_bits(0xBC90A8D96C65D53C),
    ),
    (
        f64::from_bits(0x3FF75FEB564267C9),
        f64::from_bits(0xBC90245957316DD3),
    ),
    (
        f64::from_bits(0x3FF780694FDE5D3F),
        f64::from_bits(0x3C9866B80A02162D),
    ),
    (
        f64::from_bits(0x3FF7A11473EB0187),
        f64::from_bits(0xBC841577EE04992F),
    ),
    (
        f64::from_bits(0x3FF7C1ED0130C132),
        f64::from_bits(0x3C9F124CD1164DD6),
    ),
    (
        f64::from_bits(0x3FF7E2F336CF4E62),
        f64::from_bits(0x3C705D02BA15797E),
    ),
    (
        f64::from_bits(0x3FF80427543E1A12),
        f64::from_bits(0xBC927C86626D972B),
    ),
    (
        f64::from_bits(0x3FF82589994CCE13),
        f64::from_bits(0xBC9D4C1DD41532D8),
    ),
    (
        f64::from_bits(0x3FF8471A4623C7AD),
        f64::from_bits(0xBC88D684A341CDFB),
    ),
    (
        f64::from_bits(0x3FF868D99B4492ED),
        f64::from_bits(0xBC9FC6F89BD4F6BA),
    ),
    (
        f64::from_bits(0x3FF88AC7D98A6699),
        f64::from_bits(0x3C9994C2F37CB53A),
    ),
    (
        f64::from_bits(0x3FF8ACE5422AA0DB),
        f64::from_bits(0x3C96E9F156864B27),
    ),
    (
        f64::from_bits(0x3FF8CF3216B5448C),
        f64::from_bits(0xBC70D55E32E9E3AA),
    ),
    (
        f64::from_bits(0x3FF8F1AE99157736),
        f64::from_bits(0x3C85CC13A2E3976C),
    ),
    (
        f64::from_bits(0x3FF9145B0B91FFC6),
        f64::from_bits(0xBC9DD6792E582524),
    ),
    (
        f64::from_bits(0x3FF93737B0CDC5E5),
        f64::from_bits(0xBC675FC781B57EBC),
    ),
    (
        f64::from_bits(0x3FF95A44CBC8520F),
        f64::from_bits(0xBC764B7C96A5F039),
    ),
    (
        f64::from_bits(0x3FF97D829FDE4E50),
        f64::from_bits(0xBC9D185B7C1B85D1),
    ),
    (
        f64::from_bits(0x3FF9A0F170CA07BA),
        f64::from_bits(0xBC9173BD91CEE632),
    ),
    (
        f64::from_bits(0x3FF9C49182A3F090),
        f64::from_bits(0x3C7C7C46B071F2BE),
    ),
    (
        f64::from_bits(0x3FF9E86319E32323),
        f64::from_bits(0x3C7824CA78E64C6E),
    ),
    (
        f64::from_bits(0x3FFA0C667B5DE565),
        f64::from_bits(0xBC9359495D1CD533),
    ),
    (
        f64::from_bits(0x3FFA309BEC4A2D33),
        f64::from_bits(0x3C96305C7DDC36AB),
    ),
    (
        f64::from_bits(0x3FFA5503B23E255D),
        f64::from_bits(0xBC9D2F6EDB8D41E1),
    ),
    (
        f64::from_bits(0x3FFA799E1330B358),
        f64::from_bits(0x3C9BCB7ECAC563C7),
    ),
    (
        f64::from_bits(0x3FFA9E6B5579FDBF),
        f64::from_bits(0x3C90FAC90EF7FD31),
    ),
    (
        f64::from_bits(0x3FFAC36BBFD3F37A),
        f64::from_bits(0xBC8F9234CAE76CD0),
    ),
    (
        f64::from_bits(0x3FFAE89F995AD3AD),
        f64::from_bits(0x3C97A1CD345DCC81),
    ),
    (
        f64::from_bits(0x3FFB0E07298DB666),
        f64::from_bits(0xBC9BDEF54C80E425),
    ),
    (
        f64::from_bits(0x3FFB33A2B84F15FB),
        f64::from_bits(0xBC62805E3084D708),
    ),
    (
        f64::from_bits(0x3FFB59728DE5593A),
        f64::from_bits(0xBC9C71DFBBBA6DE3),
    ),
    (
        f64::from_bits(0x3FFB7F76F2FB5E47),
        f64::from_bits(0xBC75584F7E54AC3B),
    ),
    (
        f64::from_bits(0x3FFBA5B030A1064A),
        f64::from_bits(0xBC9EFCD30E54292E),
    ),
    (
        f64::from_bits(0x3FFBCC1E904BC1D2),
        f64::from_bits(0x3C823DD07A2D9E84),
    ),
    (
        f64::from_bits(0x3FFBF2C25BD71E09),
        f64::from_bits(0xBC9EFDCA3F6B9C73),
    ),
    (
        f64::from_bits(0x3FFC199BDD85529C),
        f64::from_bits(0x3C811065895048DD),
    ),
    (
        f64::from_bits(0x3FFC40AB5FFFD07A),
        f64::from_bits(0x3C9B4537E083C60A),
    ),
    (
        f64::from_bits(0x3FFC67F12E57D14B),
        f64::from_bits(0x3C92884DFF483CAD),
    ),
    (
        f64::from_bits(0x3FFC8F6D9406E7B5),
        f64::from_bits(0x3C71ACBC48805C44),
    ),
    (
        f64::from_bits(0x3FFCB720DCEF9069),
        f64::from_bits(0x3C7503CBD1E949DB),
    ),
    (
        f64::from_bits(0x3FFCDF0B555DC3FA),
        f64::from_bits(0xBC8DD83B53829D72),
    ),
    (
        f64::from_bits(0x3FFD072D4A07897C),
        f64::from_bits(0xBC9CBC3743797A9C),
    ),
    (
        f64::from_bits(0x3FFD2F87080D89F2),
        f64::from_bits(0xBC9D487B719D8578),
    ),
    (
        f64::from_bits(0x3FFD5818DCFBA487),
        f64::from_bits(0x3C82ED02D75B3707),
    ),
    (
        f64::from_bits(0x3FFD80E316C98398),
        f64::from_bits(0xBC911EC18BEDDFE8),
    ),
    (
        f64::from_bits(0x3FFDA9E603DB3285),
        f64::from_bits(0x3C9C2300696DB532),
    ),
    (
        f64::from_bits(0x3FFDD321F301B460),
        f64::from_bits(0x3C92DA5778F018C3),
    ),
    (
        f64::from_bits(0x3FFDFC97337B9B5F),
        f64::from_bits(0xBC91A5CD4F184B5C),
    ),
    (
        f64::from_bits(0x3FFE264614F5A129),
        f64::from_bits(0xBC97B627817A1496),
    ),
    (
        f64::from_bits(0x3FFE502EE78B3FF6),
        f64::from_bits(0x3C839E8980A9CC8F),
    ),
    (
        f64::from_bits(0x3FFE7A51FBC74C83),
        f64::from_bits(0x3C92D522CA0C8DE2),
    ),
    (
        f64::from_bits(0x3FFEA4AFA2A490DA),
        f64::from_bits(0xBC9E9C23179C2893),
    ),
    (
        f64::from_bits(0x3FFECF482D8E67F1),
        f64::from_bits(0xBC9C93F3B411AD8C),
    ),
    (
        f64::from_bits(0x3FFEFA1BEE615A27),
        f64::from_bits(0x3C9DC7F486A4B6B0),
    ),
    (
        f64::from_bits(0x3FFF252B376BBA97),
        f64::from_bits(0x3C93A1A5BF0D8E43),
    ),
    (
        f64::from_bits(0x3FFF50765B6E4540),
        f64::from_bits(0x3C99D3E12DD8A18B),
    ),
    (
        f64::from_bits(0x3FFF7BFDAD9CBE14),
        f64::from_bits(0xBC9DBB12D006350A),
    ),
    (
        f64::from_bits(0x3FFFA7C1819E90D8),
        f64::from_bits(0x3C874853F3A5931E),
    ),
    (
        f64::from_bits(0x3FFFD3C22B8F71F1),
        f64::from_bits(0x3C62EB74966579E7),
    ),
];

pub(crate) static EXP2_J_WIDE: [Wide; 128] = [
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x80B1ED4FD999AB6C, 0x25335719B6E6FD20, 0x01F60261B05F1202],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8164D1F3BC030773, 0x7BE56527BD14DEF4, 0x9EB851655E2E5C4E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8218AF4373FC25EB, 0x9C7CD106D23F3768, 0x205DA5FE02D7B22B],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x82CD8698AC2BA1D7, 0x3E2A475B46520BFF, 0x29F1A4AFBEFA5D7C],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8383594EEFB6EE36, 0xE201D4EC3D93F683, 0xE5C5849563AF188C],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x843A28C3ACDE4046, 0x1AF92ECA13FD1582, 0x0D96B414EC4C9D07],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x84F1F656379C1A29, 0x0F03062C26B5BA5D, 0x17011ED39873FE66],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x85AAC367CC487B14, 0xC5C95B8C2154C1B2, 0x148A0459E7585151],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8664915B923FBA03, 0xDB82DC49EE2F4556, 0x2B2737F1778EA190],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x871F61969E8D1010, 0x3A1727C57B52A956, 0x259AC58894F4FCB3],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x87DB357FF698D791, 0x9048EEC50A1328A7, 0x05B13DED34A52005],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x88980E8092DA8527, 0x5DF8D76C98C67562, 0xE623D58B3772BA14],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8955EE03618E5FDC, 0x95D69926B4717B93, 0x85EFBE76FCA758E6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8A14D575496EFD9A, 0x080CA1D92C3680C2, 0x259C4DF53D76E911],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8AD4C6452C728924, 0x06AB9EEAB09DFC95, 0x15B0C7718D9BB613],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8B95C1E3EA8BD6E6, 0xFBE4628758A53C90, 0x1AA84FFBEBAC34A0],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8C57C9C4646F4DDD, 0xFB85CD1E1282E4BE, 0x008172F8908CA0E9],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8D1ADF5B7E5BA9E5, 0xB4C7B4968E41AD36, 0x183926AE7D718DC2],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8DDF042022E69CD5, 0x8F395A213F1AFCD6, 0x5ABF239C8AA8CD0E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8EA4398B45CD53C0, 0x2DC0144C8783D4C5, 0xA11037230B367829],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8F6A8117E6C8E5C4, 0x0CFFB0890E8F2826, 0x9B623A3A64DBEF30],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9031DC431466B1DC, 0x775814A8494E87E2, 0x43E90E15C2002132],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x90FA4C8BEEE4B12A, 0x97E9494A5EDA5B0F, 0x53123BE550EE7412],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x91C3D373AB11C336, 0x0FD6D8E0AE5AC9D8, 0x1942B34816FB4F27],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x928E727D9531F9AC, 0x155BEF4F4A408D4E, 0x457EE7BCB49A5E33],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x935A2B2F13E6E92B, 0xD339940E9D924EE7, 0x2748C36EEAFFA273],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9426FF0FAB1C04B6, 0x78AE781E504B3FED, 0x517296BE40837971],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x94F4EFA8FEF70961, 0x2E8AFAD12551DE54, 0x4856046901FF6C05],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x95C3FE86D6CC7FEE, 0xF52329C7E55C4221, 0x7EE1E5B6F228C8B3],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x96942D3720185A00, 0x48EA9B683A9C22C4, 0xE0E68D9F200C5359],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x97657D49F17AB08E, 0x507A2EA91C19D7B0, 0x8DEE6D129E2AA679],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9837F0518DB8A96F, 0x46AD23182E42F6F6, 0x5E139A1B14FA8179],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x990B87E266C189A9, 0xCE78E18047C36EF1, 0x910570BD002DB209],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x99E0459320B7FA64, 0xE43086CB34B5FCAE, 0x8AC981CA9CECA6B3],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9AB62AFC94FF864A, 0x311A3B1B9D79C6B6, 0xC6B7CA8364DDE49E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9B8D39B9D54E5538, 0xA2A817A2A3CC3F1F, 0x0928B5FCE34CDF22],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9C6573682EC32C2D, 0x4E586CDF686429DE, 0x985013C8498F5974],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9D3ED9A72CFFB750, 0xDE494CF050E99B0B, 0x1FF17C29677589A0],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9E196E189D472420, 0x00F9145AC79BBAF0, 0x355B31A9800FD750],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9EF5326091A111AD, 0xA0911F09EBB9FDD1, 0x65C15C122133E2A2],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x9FD228256400DD05, 0xFB80D520C197DC60, 0xE46DEFF9624C84F3],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA0B0510FB9714FC2, 0x192DC79EDB0FD9A9, 0x782A0735D02B1A21],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA18FAECA8544B6E3, 0x8221CA08667640F1, 0x258657FBAC0F7A09],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA27043030C496818, 0x9B7A04EF80CFDEA7, 0x9DA4384DBC2C8EAE],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA3520F68E802BB92, 0x897A2C914ECBEFA0, 0x27F90F9CE0DACA6A],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA43515AE09E6809E, 0x0D1DB4831781E1EE, 0xBAE743ABFBC07376],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA5195786BE9EF339, 0x6C5E7A37CAC3230E, 0xD8EC3C58E8A45E9E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA5FED6A9B15138EA, 0x1CBD7F621710701B, 0x1DD170ACE2BCFC17],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA6E594CFEEE86B1D, 0x9B778D4F06624259, 0x2D2AB3685EAFAC57],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA7CD93B4E9653569, 0x9EC5B4D5039F72AF, 0x01424BD194D3999F],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA8B6D5167B320E08, 0x97A96426C110C873, 0x8C1130BBEBB04690],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xA9A15AB4EA7C0EF8, 0x541E24EC3531FA73, 0x3951F214C02D824A],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAA8D2652EC907629, 0x76310121A6533932, 0x2EE360926B30CD44],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAB7A39B5A93ED337, 0x658023B2759E0079, 0x7AD59EC00EBE6394],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAC6896A4BE3FE929, 0x5E15B9A1DE797649, 0xB54B86CE61337804],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAD583EEA42A14AC6, 0x4980A8C8F59A2EC4, 0x6BE409407034FDEE],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAE493452CA35B80E, 0x258DC0B4C35101EC, 0x2735254978BCF38C],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xAF3B78AD690A4374, 0xDF26101CCBB35032, 0xA4502C14F429DED9],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB02F0DCBB6E04583, 0xB7AC9524371D9A75, 0x68DA3B4EFC33DCE4],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB123F581D2AC258F, 0x87D037E96D215D8E, 0x757CFB9913ADC578],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB21A31A66618FE3B, 0x7C38A6276CD27208, 0x00183881D0C67BD3],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB311C412A9112489, 0x3ECF14DC798A519B, 0xFA6E051D6F8BC400],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB40AAEA2654B9840, 0xE2B913DCF993835F, 0xF27313EC04D42EE6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB504F333F9DE6484, 0x597D89B3754ABE9F, 0x1D6F60BA893BA84D],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB60093A85ED5F76B, 0xB54CC007A799FEF5, 0xC58766C188837ABE],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB6FD91E328D17791, 0x07165F0DDD541A59, 0xF88ABBE777DF360E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB7FBEFCA8CA41E7C, 0x3F0DA79F109DFFCD, 0xB816AD523BE09292],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB8FBAF4762FB9EE9, 0x1B879778566B65A1, 0xA5AB16CF451056ED],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xB9FCD2452C0B9DEA, 0xE4D27345588C1571, 0x0BF9D3B40BACAA9F],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBAFF5AB2133E45FB, 0x74D519D24593838C, 0x02F30D0BDCAA516D],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBC034A7EF2E9FB0C, 0xD7014042C595D95E, 0xE7C3668471AFD826],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBD08A39F580C36BE, 0xA8811FB66D0FAF7A, 0x15B34BBCB0298F41],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBE0F6809860993E2, 0x499A22C9BAB1596E, 0x499EA27E41477EA6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xBF1799B67A731082, 0xE815D0ABCBF0B850, 0xA13FC7E6FAF9C831],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC0213AA1F0D08DB0, 0x6F33B24D1AA75383, 0x5C726C5B8C533960],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC12C4CCA66709456, 0x7C457D59A50087B5, 0x6B2E5DD607A9969D],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC238D2311E3D6672, 0x97B5CBE3204A9B87, 0xA8FA440BC8A6EBC3],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC346CCDA24976407, 0x20EC856128B83A42, 0x6B9F89B7DABBCB2B],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC4563ECC5334CB32, 0x985E6F96A74EB094, 0x1F79C2EF0B855908],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC5672A115506DADD, 0x3E2AD0C964DD9F37, 0x6B0F939998251A37],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC67990B5AA245F79, 0x550E68B0E2AEC254, 0xC247C6229D9E5465],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC78D74C8ABB9B15C, 0xC13A2E3976C0277E, 0x4DA570A2C574A305],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC8A2D85C8FFE2C45, 0x30DA34FB5B8700E1, 0x548114D262184F54],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC9B9BD866E2F27A2, 0x80E1F92A0511697E, 0x257AC0DB1F419378],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xCAD2265E4290774D, 0xA41B4AD07E37BE3E, 0xB0D959D115075596],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xCBEC14FEF2727C5C, 0xF4907C8F45EBF6DC, 0xEB8A25B7B40C0426],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xCD078B86503DCDD1, 0x884DC62339BDF58C, 0xF0F56D3412E9E2AC],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xCE248C151F8480E3, 0xE235838F95F2C6ED, 0x6F28610B8C36485A],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xCF4318CF191918C1, 0x2653C7326370087C, 0x960415DD6FD7B02E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD06333DAEF2B2594, 0xD6D45C6559A4D502, 0x11546D3EA28976D6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD184DF6251699AC6, 0x0B8FBB86D56AA3FD, 0x1161368B4753B16C],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD2A81D91F12AE45A, 0x12248E57C3DE4028, 0x52029C0B81F7BE58],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD3CCF099859AC379, 0x6FD958AC78D4C3CB, 0x6744845742911B65],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD4F35AABCFEDFA1F, 0x5921DEFFA6262C5A, 0xB8E7A32E5783DA5D],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD61B5DFE9F9BCE06, 0xDCB3518932FE39F2, 0x403896907C2CBD47],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD744FCCAD69D6AF4, 0x39A68BB9902D3FDE, 0x1D733AF522058B17],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD870394C6DB32C84, 0x21566FE37B65072E, 0xE571557FFD3D02AA],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xD99D15C278AFD7B5, 0xFE873DECA3E12BAB, 0xC0EDDA4D891BE43E],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xDACB946F2AC9CC71, 0xC40888B2439E38B8, 0xFF7E20820B5F0533],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xDBFBB797DAF23755, 0x3D840D5A9E29AA64, 0x481E1AB725B12D56],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xDD2D818508324C20, 0x659E357ADA3F94B9, 0x01BABF0E63756E46],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xDE60F4825E0E9123, 0xDD07A2D9E8466859, 0x01438495EACDF257],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xDF9612DEB8F04420, 0x46B8128C71A24FD0, 0x39D9AB3B36FDAB48],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE0CCDEEC2A94E111, 0x065895048DD333CA, 0x224B251B33092002],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE2055AFFFE83D368, 0xA6FC1078C14529B3, 0x7E9C3D3DEEAA66FC],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE33F8972BE8A5A51, 0x09BFE90795980EEC, 0xF358A8D368FCEAEB],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE47B6CA0373DA88D, 0x65E24402E2216EDA, 0xAC100B8F98CECF28],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE5B906E77C8348A8, 0x1E5E8F4A4EDBB0EC, 0xAACD6065B6E9F6AD],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE6F85AAAEE1FCE22, 0x7C4AC7D628DF28AF, 0xC62C5EFDB7ABA052],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE8396A503C4BDC68, 0x791790D0AC70C7DD, 0xFE312F84FA665204],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xE97C38406C4F8C56, 0xF091CC4F51012DA6, 0x2B2A9FAE6F726492],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xEAC0C6E7DD24392E, 0xD02D75B3706E54FA, 0xC4FAACE043B7F91C],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xEC0718B64C1CBDDC, 0x27CE824402FC25F6, 0x30A6F134C806EFCC],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xED4F301ED9942B84, 0x600D2DB6A64BFB12, 0x3787630A764AE4CA],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xEE990F980DA3025B, 0x4AEF1E031851C990, 0xA94CF186A7DB9A82],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xEFE4B99BDCDAF5CB, 0x46561CF6948DB912, 0xD4A277EADDAA925D],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF13230A7AD094509, 0x3B0FD0BD6D3233F3, 0xBFB9DFB2F0264AF1],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF281773C59FFB139, 0xE8980A9CC8F47A4B, 0x2CF0B49DF0BD70E9],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF3D28FDE3A641A5A, 0xA4594191BC33AC54, 0x27A4AB1AA31A520B],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF5257D152486CC2C, 0x7B9D0C7AED980FC3, 0x6F510308677709F6],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF67A416C733F846D, 0x81897DCA4E77A310, 0x085DA5E267395480],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF7D0DF730AD13BB8, 0xFE90D496D60FB6EA, 0xE914FFB4723793F2],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xF92959BB5DD4BA74, 0x34B7E1B1C86A6356, 0xAA3B5A8B17A070ED],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xFA83B2DB722A033A, 0x7C25BB14315D7FCC, 0x8006FE21A95D14DC],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xFBDFED6CE5F09C48, 0x9DA5FF395ECAE2E7, 0x39407D2691A251FB],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xFD3E0C0CF486C174, 0x853F3A5931E0EE03, 0x061B7BB285A60792],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xFE9E115C7B8F884B, 0xADD25995E79D2F09, 0x6934EC56BE0D2544],
        exp: 0,
    },
];

pub(crate) static INV_FACT: [Wide; 23] = [
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0x8888888888888888, 0x8888888888888888, 0x8888888888888889],
        exp: -7,
    },
    Wide {
        sign: false,
        limbs: [0xB60B60B60B60B60B, 0x60B60B60B60B60B6, 0x0B60B60B60B60B61],
        exp: -10,
    },
    Wide {
        sign: false,
        limbs: [0xD00D00D00D00D00D, 0x00D00D00D00D00D0, 0x0D00D00D00D00D01],
        exp: -13,
    },
    Wide {
        sign: false,
        limbs: [0xD00D00D00D00D00D, 0x00D00D00D00D00D0, 0x0D00D00D00D00D01],
        exp: -16,
    },
    Wide {
        sign: false,
        limbs: [0xB8EF1D2AB6399C7D, 0x560E4472800B8EF1, 0xD2AB6399C7D560E4],
        exp: -19,
    },
    Wide {
        sign: false,
        limbs: [0x93F27DBBC4FAE397, 0x780B69F5333C725B, 0x0EEF82E16CAAB3EA],
        exp: -22,
    },
    Wide {
        sign: false,
        limbs: [0xD7322B3FAA271C7F, 0x3A3F25C1BEE38F10, 0x15B9788DB55562C8],
        exp: -26,
    },
    Wide {
        sign: false,
        limbs: [0x8F76C77FC6C4BDAA, 0x26D4C3D67F425F60, 0x0E7BA5B3CE38EC86],
        exp: -29,
    },
    Wide {
        sign: false,
        limbs: [0xB092309D43684BE5, 0x1C198E91D7B4269D, 0x9BABDFA238E39942],
        exp: -33,
    },
    Wide {
        sign: false,
        limbs: [0xC9CBA54603E4E905, 0xD6F8A2EFD1F27546, 0x68C46D4BAEBAF84B],
        exp: -37,
    },
    Wide {
        sign: false,
        limbs: [0xD73F9F399DC0F88E, 0xC32B58774657F48F, 0x5EAF6383ED943C0C],
        exp: -41,
    },
    Wide {
        sign: false,
        limbs: [0xD73F9F399DC0F88E, 0xC32B58774657F48F, 0x5EAF6383ED943C0C],
        exp: -45,
    },
    Wide {
        sign: false,
        limbs: [0xCA963B81856A5359, 0x3028CBBB8D7FF53B, 0xA468D621D08B83CF],
        exp: -49,
    },
    Wide {
        sign: false,
        limbs: [0xB413C31DCBECBBDD, 0x8024435161554BC3, 0x3CCEF73A807C0363],
        exp: -53,
    },
    Wide {
        sign: false,
        limbs: [0x97A4DA340A0AB926, 0x50F61DBDCB3A5ABF, 0x5BA0D03143C6BF7C],
        exp: -57,
    },
    Wide {
        sign: false,
        limbs: [0xF2A15D201011283D, 0x4E5695FC785D5DFE, 0xF9014D1B9FA46593],
        exp: -62,
    },
    Wide {
        sign: false,
        limbs: [0xB8DC77B6E7AB8C5F, 0x78A37E77372290C2, 0x43D03ABFB695A2B9],
        exp: -66,
    },
    Wide {
        sign: false,
        limbs: [0x8671CB6DBFC294A2, 0x86485BF99C763ABB, 0xD43A59459C0FBC29],
        exp: -70,
    },
];

pub(crate) const LN2_128_HI: Wide = Wide {
    sign: false,
    limbs: [0xB17217F7D1CF79AB, 0xC9E3B39803F2F6AF, 0x40F343267298B62E],
    exp: -8,
};
pub(crate) const LN2_128_LO: Wide = Wide {
    sign: true,
    limbs: [0xEBE5D148E8AA0BA8, 0x308F13BF2428A6CF, 0x54D55A096A0BC9DE],
    exp: -201,
};

/// exp overflows to +inf above this (refined against its defining
/// predicate at generation; the seam tests verify it again).
pub(crate) const X_OVF: f64 = f64::from_bits(0x40862E42FEFA39EF);
pub(crate) const X_UNF: f64 = f64::from_bits(0xC0874910D52D3052);
pub(crate) const X_SUB: f64 = f64::from_bits(0xC086232BDD7ABCD2);
pub(crate) const X_M1: f64 = f64::from_bits(0xC042B708872320E2);
pub(crate) const X_TINY_EXP: f64 = f64::from_bits(0x3C90000000000000);
pub(crate) const X_TINY_M1: f64 = f64::from_bits(0x3CA6A09E667F3BCD);

/// The polynomial-bound claims, absolute, each proven by the bound checker
/// in exact rational arithmetic (a series majorant or interval
/// subdivision) and tied to its proof by a test. The fast paths' eps and
/// the accurate paths' budgets are built from these.
/// The `exp_fast` claim: 3/2^73.
pub(crate) const EXP_FAST_POLY_BOUND: f64 = f64::from_bits(0x3B78000000000000);
/// The `expm1_small` claim: 1/2^75.
pub(crate) const EXPM1_SMALL_POLY_BOUND: f64 = f64::from_bits(0x3B40000000000000);
/// The `exp_accurate` claim: 1/2^192.
pub(crate) const EXP_ACCURATE_POLY_BOUND: f64 = f64::from_bits(0x33F0000000000000);
/// The `expm1_accurate` claim: 1/2^187.
pub(crate) const EXPM1_ACCURATE_POLY_BOUND: f64 = f64::from_bits(0x3440000000000000);
