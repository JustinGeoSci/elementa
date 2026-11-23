// src/transcendental/tables/log_tables.rs

// Generated at high precision with mpmath 1.4.1 (pure-Python backend)
// equations: log x = e ln 2 - log r_j + log1p(m r_j - 1) (the reduction
// identity; log is IEEE 754-2019 Table 9.1 p. 59) and the log1p series
// sum (-1)^(k+1) z^k / k. Do not edit by hand.

#![allow(clippy::unreadable_literal, clippy::excessive_precision)]

use crate::transcendental::wide::Wide;

/// The double nearest sqrt 2 (it lies above sqrt 2): a mantissa at or
/// above it is halved, so the reduced m lies in [sqrt2/2, sqrt2).
pub(crate) const SQRT2_FRAC: u64 = 0x6A09E667F3BCD;
/// The first top-7 index used in the lower half; entries 0..75 cover m < 1.
pub(crate) const LOWER_FIRST: usize = 53;
/// Entries for m in [sqrt2/2, 1); the upper half starts at this index.
pub(crate) const N_LOWER: usize = 75;

/// ln 2 to 42 significant bits (e * `LN2_HI` is exact for |e| < 2^11), and
/// the nearest double to the rest.
pub(crate) const LN2_HI: f64 = f64::from_bits(0x3FE62E42FEFA3800);
pub(crate) const LN2_LO: f64 = f64::from_bits(0x3D2EF35793C76730);

/// `r_j`, the 9-significant-bit reduction multipliers (1 next to m = 1).
pub(crate) static R: [f64; 129] = [
    f64::from_bits(0x3FF6900000000000),
    f64::from_bits(0x3FF6700000000000),
    f64::from_bits(0x3FF6500000000000),
    f64::from_bits(0x3FF6300000000000),
    f64::from_bits(0x3FF6100000000000),
    f64::from_bits(0x3FF5F00000000000),
    f64::from_bits(0x3FF5E00000000000),
    f64::from_bits(0x3FF5C00000000000),
    f64::from_bits(0x3FF5A00000000000),
    f64::from_bits(0x3FF5800000000000),
    f64::from_bits(0x3FF5600000000000),
    f64::from_bits(0x3FF5400000000000),
    f64::from_bits(0x3FF5300000000000),
    f64::from_bits(0x3FF5100000000000),
    f64::from_bits(0x3FF4F00000000000),
    f64::from_bits(0x3FF4E00000000000),
    f64::from_bits(0x3FF4C00000000000),
    f64::from_bits(0x3FF4A00000000000),
    f64::from_bits(0x3FF4800000000000),
    f64::from_bits(0x3FF4700000000000),
    f64::from_bits(0x3FF4500000000000),
    f64::from_bits(0x3FF4400000000000),
    f64::from_bits(0x3FF4200000000000),
    f64::from_bits(0x3FF4000000000000),
    f64::from_bits(0x3FF3F00000000000),
    f64::from_bits(0x3FF3D00000000000),
    f64::from_bits(0x3FF3C00000000000),
    f64::from_bits(0x3FF3A00000000000),
    f64::from_bits(0x3FF3900000000000),
    f64::from_bits(0x3FF3700000000000),
    f64::from_bits(0x3FF3600000000000),
    f64::from_bits(0x3FF3400000000000),
    f64::from_bits(0x3FF3300000000000),
    f64::from_bits(0x3FF3200000000000),
    f64::from_bits(0x3FF3000000000000),
    f64::from_bits(0x3FF2F00000000000),
    f64::from_bits(0x3FF2D00000000000),
    f64::from_bits(0x3FF2C00000000000),
    f64::from_bits(0x3FF2B00000000000),
    f64::from_bits(0x3FF2900000000000),
    f64::from_bits(0x3FF2800000000000),
    f64::from_bits(0x3FF2700000000000),
    f64::from_bits(0x3FF2500000000000),
    f64::from_bits(0x3FF2400000000000),
    f64::from_bits(0x3FF2300000000000),
    f64::from_bits(0x3FF2100000000000),
    f64::from_bits(0x3FF2000000000000),
    f64::from_bits(0x3FF1F00000000000),
    f64::from_bits(0x3FF1E00000000000),
    f64::from_bits(0x3FF1C00000000000),
    f64::from_bits(0x3FF1B00000000000),
    f64::from_bits(0x3FF1A00000000000),
    f64::from_bits(0x3FF1900000000000),
    f64::from_bits(0x3FF1700000000000),
    f64::from_bits(0x3FF1600000000000),
    f64::from_bits(0x3FF1500000000000),
    f64::from_bits(0x3FF1400000000000),
    f64::from_bits(0x3FF1300000000000),
    f64::from_bits(0x3FF1200000000000),
    f64::from_bits(0x3FF1000000000000),
    f64::from_bits(0x3FF0F00000000000),
    f64::from_bits(0x3FF0E00000000000),
    f64::from_bits(0x3FF0D00000000000),
    f64::from_bits(0x3FF0C00000000000),
    f64::from_bits(0x3FF0B00000000000),
    f64::from_bits(0x3FF0A00000000000),
    f64::from_bits(0x3FF0900000000000),
    f64::from_bits(0x3FF0800000000000),
    f64::from_bits(0x3FF0700000000000),
    f64::from_bits(0x3FF0600000000000),
    f64::from_bits(0x3FF0500000000000),
    f64::from_bits(0x3FF0400000000000),
    f64::from_bits(0x3FF0300000000000),
    f64::from_bits(0x3FF0200000000000),
    f64::from_bits(0x3FF0000000000000),
    f64::from_bits(0x3FF0000000000000),
    f64::from_bits(0x3FEFA00000000000),
    f64::from_bits(0x3FEF600000000000),
    f64::from_bits(0x3FEF200000000000),
    f64::from_bits(0x3FEEF00000000000),
    f64::from_bits(0x3FEEB00000000000),
    f64::from_bits(0x3FEE700000000000),
    f64::from_bits(0x3FEE400000000000),
    f64::from_bits(0x3FEE000000000000),
    f64::from_bits(0x3FEDD00000000000),
    f64::from_bits(0x3FED900000000000),
    f64::from_bits(0x3FED600000000000),
    f64::from_bits(0x3FED200000000000),
    f64::from_bits(0x3FECF00000000000),
    f64::from_bits(0x3FECC00000000000),
    f64::from_bits(0x3FEC900000000000),
    f64::from_bits(0x3FEC600000000000),
    f64::from_bits(0x3FEC200000000000),
    f64::from_bits(0x3FEBF00000000000),
    f64::from_bits(0x3FEBC00000000000),
    f64::from_bits(0x3FEB900000000000),
    f64::from_bits(0x3FEB600000000000),
    f64::from_bits(0x3FEB300000000000),
    f64::from_bits(0x3FEB100000000000),
    f64::from_bits(0x3FEAE00000000000),
    f64::from_bits(0x3FEAB00000000000),
    f64::from_bits(0x3FEA800000000000),
    f64::from_bits(0x3FEA500000000000),
    f64::from_bits(0x3FEA300000000000),
    f64::from_bits(0x3FEA000000000000),
    f64::from_bits(0x3FE9D00000000000),
    f64::from_bits(0x3FE9B00000000000),
    f64::from_bits(0x3FE9800000000000),
    f64::from_bits(0x3FE9600000000000),
    f64::from_bits(0x3FE9300000000000),
    f64::from_bits(0x3FE9100000000000),
    f64::from_bits(0x3FE8E00000000000),
    f64::from_bits(0x3FE8C00000000000),
    f64::from_bits(0x3FE8A00000000000),
    f64::from_bits(0x3FE8700000000000),
    f64::from_bits(0x3FE8500000000000),
    f64::from_bits(0x3FE8300000000000),
    f64::from_bits(0x3FE8000000000000),
    f64::from_bits(0x3FE7E00000000000),
    f64::from_bits(0x3FE7C00000000000),
    f64::from_bits(0x3FE7A00000000000),
    f64::from_bits(0x3FE7800000000000),
    f64::from_bits(0x3FE7500000000000),
    f64::from_bits(0x3FE7300000000000),
    f64::from_bits(0x3FE7100000000000),
    f64::from_bits(0x3FE6F00000000000),
    f64::from_bits(0x3FE6D00000000000),
    f64::from_bits(0x3FE6B00000000000),
    f64::from_bits(0x3FE6A00000000000),
];

/// -log `r_j` as double-doubles.
pub(crate) static NEG_LOG_R_DD: [(f64, f64); 129] = [
    (
        f64::from_bits(0xBFD5FF3070A793D4),
        f64::from_bits(0x3C6BC60EFAFC6F6E),
    ),
    (
        f64::from_bits(0xBFD5A42AB0F4CFE2),
        f64::from_bits(0x3C78EBCB7DEE9A3D),
    ),
    (
        f64::from_bits(0xBFD548A2C3ADD263),
        f64::from_bits(0x3C6819CF7E308DDB),
    ),
    (
        f64::from_bits(0xBFD4EC973260026A),
        f64::from_bits(0x3C742A87D977DC5E),
    ),
    (
        f64::from_bits(0xBFD49006804009D1),
        f64::from_bits(0x3C69FFC341F177DC),
    ),
    (
        f64::from_bits(0xBFD432EF2A04E814),
        f64::from_bits(0x3C729931715AC903),
    ),
    (
        f64::from_bits(0xBFD404308686A7E4),
        f64::from_bits(0x3C70BCFB6082CE6D),
    ),
    (
        f64::from_bits(0xBFD3A64C556945EA),
        f64::from_bits(0x3C6C68651945F97C),
    ),
    (
        f64::from_bits(0xBFD347DD9A987D55),
        f64::from_bits(0x3C64DD4C580919F8),
    ),
    (
        f64::from_bits(0xBFD2E8E2BAE11D31),
        f64::from_bits(0x3C78F4CDB95EBDF9),
    ),
    (
        f64::from_bits(0xBFD2895A13DE86A3),
        f64::from_bits(0xBC77AD24C13F040E),
    ),
    (
        f64::from_bits(0xBFD22941FBCF7966),
        f64::from_bits(0x3C776F5EB09628AF),
    ),
    (
        f64::from_bits(0xBFD1F8FF9E48A2F3),
        f64::from_bits(0x3C7C9FDF9A0C4B07),
    ),
    (
        f64::from_bits(0xBFD1980D2DD4236F),
        f64::from_bits(0xBC79D3D1B0E4D147),
    ),
    (
        f64::from_bits(0xBFD136870293A8B0),
        f64::from_bits(0xBC77B66298EDD24A),
    ),
    (
        f64::from_bits(0xBFD1058BF9AE4AD5),
        f64::from_bits(0xBC589FA0AB4CB31D),
    ),
    (
        f64::from_bits(0xBFD0A324E27390E3),
        f64::from_bits(0xBC77DCFDE8061C03),
    ),
    (
        f64::from_bits(0xBFD0402594B4D041),
        f64::from_bits(0x3C628EC217A5022D),
    ),
    (
        f64::from_bits(0xBFCFB9186D5E3E2B),
        f64::from_bits(0x3C6CAAAE64F21ACB),
    ),
    (
        f64::from_bits(0xBFCF550A564B7B37),
        f64::from_bits(0xBC2C5F6DFD018C37),
    ),
    (
        f64::from_bits(0xBFCE8C0252AA5A60),
        f64::from_bits(0x3C46E03A39BFC89B),
    ),
    (
        f64::from_bits(0xBFCE27076E2AF2E6),
        f64::from_bits(0x3C461578001E0162),
    ),
    (
        f64::from_bits(0xBFCD5C216B4FBB91),
        f64::from_bits(0xBC66E443597E4D40),
    ),
    (
        f64::from_bits(0xBFCC8FF7C79A9A22),
        f64::from_bits(0x3C64F689F8434012),
    ),
    (
        f64::from_bits(0xBFCC2968558C18C1),
        f64::from_bits(0x3C673DEE38A3FB6B),
    ),
    (
        f64::from_bits(0xBFCB5B519E8FB5A4),
        f64::from_bits(0xBC6BA27FDC19E1A0),
    ),
    (
        f64::from_bits(0xBFCAF3C94E80BFF3),
        f64::from_bits(0x3C5398CFF3641985),
    ),
    (
        f64::from_bits(0xBFCA23BC1FE2B563),
        f64::from_bits(0xBC493711B07A998C),
    ),
    (
        f64::from_bits(0xBFC9BB362E7DFB83),
        f64::from_bits(0xBC6575E31F003E0C),
    ),
    (
        f64::from_bits(0xBFC8E928DE886D41),
        f64::from_bits(0x3C6569D851A56770),
    ),
    (
        f64::from_bits(0xBFC87FA06520C911),
        f64::from_bits(0x3C6BF7FDBFA08D9A),
    ),
    (
        f64::from_bits(0xBFC7AB890210D909),
        f64::from_bits(0xBC4BE36B2D6A0608),
    ),
    (
        f64::from_bits(0xBFC740F8F54037A5),
        f64::from_bits(0x3C5B264062A84CDB),
    ),
    (
        f64::from_bits(0xBFC6D60FE719D21D),
        f64::from_bits(0x3C6CAAE268ECD179),
    ),
    (
        f64::from_bits(0xBFC5FF3070A793D4),
        f64::from_bits(0x3C5BC60EFAFC6F6E),
    ),
    (
        f64::from_bits(0xBFC59338D9982086),
        f64::from_bits(0x3C565D22AA8AD7CF),
    ),
    (
        f64::from_bits(0xBFC4BA36F39A55E5),
        f64::from_bits(0xBC668981BCC36756),
    ),
    (
        f64::from_bits(0xBFC44D2B6CCB7D1E),
        f64::from_bits(0xBC69F4F6543E1F88),
    ),
    (
        f64::from_bits(0xBFC3DFC2B0ECC62A),
        f64::from_bits(0x3C5AB3A8E7D81017),
    ),
    (
        f64::from_bits(0xBFC303D718E47FD3),
        f64::from_bits(0x3C06B9C7D96091FA),
    ),
    (
        f64::from_bits(0xBFC29552F81FF523),
        f64::from_bits(0xBC6301771C407DBF),
    ),
    (
        f64::from_bits(0xBFC2266F190A5ACB),
        f64::from_bits(0xBC6F547BF1809E88),
    ),
    (
        f64::from_bits(0xBFC14785846742AC),
        f64::from_bits(0xBC6A28813E3A7F07),
    ),
    (
        f64::from_bits(0xBFC0D77E7CD08E59),
        f64::from_bits(0xBC69A5DC5E9030AC),
    ),
    (
        f64::from_bits(0xBFC0671512CA596E),
        f64::from_bits(0xBC550C647EB86499),
    ),
    (
        f64::from_bits(0xBFBF0A30C01162A6),
        f64::from_bits(0xBC585F325C5BBACD),
    ),
    (
        f64::from_bits(0xBFBE27076E2AF2E6),
        f64::from_bits(0x3C361578001E0162),
    ),
    (
        f64::from_bits(0xBFBD4313D66CB35D),
        f64::from_bits(0xBC5790DD951D90FA),
    ),
    (
        f64::from_bits(0xBFBC5E548F5BC743),
        f64::from_bits(0xBC35D617EF8161B1),
    ),
    (
        f64::from_bits(0xBFBA926D3A4AD563),
        f64::from_bits(0xBC5942F48AA70EA9),
    ),
    (
        f64::from_bits(0xBFB9AB42462033AD),
        f64::from_bits(0x3C42099E1C184E8E),
    ),
    (
        f64::from_bits(0xBFB8C345D6319B21),
        f64::from_bits(0x3C24A697AB3424A9),
    ),
    (
        f64::from_bits(0xBFB7DA766D7B12CD),
        f64::from_bits(0x3C5EEEDFCDD94131),
    ),
    (
        f64::from_bits(0xBFB60658A93750C4),
        f64::from_bits(0x3C5388458EC21B6A),
    ),
    (
        f64::from_bits(0xBFB51B073F06183F),
        f64::from_bits(0xBC5A49E39A1A8BE4),
    ),
    (
        f64::from_bits(0xBFB42EDCBEA646F0),
        f64::from_bits(0xBC4DDD4F935996C9),
    ),
    (
        f64::from_bits(0xBFB341D7961BD1D1),
        f64::from_bits(0x3C5B599F227BECBB),
    ),
    (
        f64::from_bits(0xBFB253F62F0A1417),
        f64::from_bits(0x3C1C125963FC4CFD),
    ),
    (
        f64::from_bits(0xBFB16536EEA37AE1),
        f64::from_bits(0x3C379DA3E8C22CDA),
    ),
    (
        f64::from_bits(0xBFAF0A30C01162A6),
        f64::from_bits(0xBC485F325C5BBACD),
    ),
    (
        f64::from_bits(0xBFAD276B8ADB0B52),
        f64::from_bits(0xBC21E3C53257FD47),
    ),
    (
        f64::from_bits(0xBFAB42DD711971BF),
        f64::from_bits(0x3C3EB9759C130499),
    ),
    (
        f64::from_bits(0xBFA95C830EC8E3EB),
        f64::from_bits(0xBC4F5A0E80520BF2),
    ),
    (
        f64::from_bits(0xBFA77458F632DCFC),
        f64::from_bits(0xBC418D3CA87B9296),
    ),
    (
        f64::from_bits(0xBFA58A5BAFC8E4D5),
        f64::from_bits(0x3C4CE55C2B4E2B72),
    ),
    (
        f64::from_bits(0xBFA39E87B9FEBD60),
        f64::from_bits(0x3C45BFA937F551BB),
    ),
    (
        f64::from_bits(0xBFA1B0D98923D980),
        f64::from_bits(0x3C3E9AE889BAC481),
    ),
    (
        f64::from_bits(0xBF9F829B0E783300),
        f64::from_bits(0xBC333E3F04F1EF23),
    ),
    (
        f64::from_bits(0xBF9B9FC027AF9198),
        f64::from_bits(0x3BF0AE69229DC868),
    ),
    (
        f64::from_bits(0xBF97B91B07D5B11B),
        f64::from_bits(0x3C35B602ACE3A510),
    ),
    (
        f64::from_bits(0xBF93CEA44346A575),
        f64::from_bits(0x3C10CB5A902B3A1C),
    ),
    (
        f64::from_bits(0xBF8FC0A8B0FC03E4),
        f64::from_bits(0x3C183092C59642A1),
    ),
    (
        f64::from_bits(0xBF87DC475F810A77),
        f64::from_bits(0x3C116D7687D3DF21),
    ),
    (
        f64::from_bits(0xBF7FE02A6B106789),
        f64::from_bits(0x3BCE44B7E3711EBF),
    ),
    (
        f64::from_bits(0x0000000000000000),
        f64::from_bits(0x0000000000000000),
    ),
    (
        f64::from_bits(0x0000000000000000),
        f64::from_bits(0x0000000000000000),
    ),
    (
        f64::from_bits(0x3F882448A388A2AA),
        f64::from_bits(0x3C104B16137F09A0),
    ),
    (
        f64::from_bits(0x3F9432A925980CC1),
        f64::from_bits(0xBC38CDAF39004192),
    ),
    (
        f64::from_bits(0x3F9C63D2EC14AAF2),
        f64::from_bits(0xBC3CE030A686BD86),
    ),
    (
        f64::from_bits(0x3FA149E3E4005A8D),
        f64::from_bits(0xBC253482D1F9D7D7),
    ),
    (
        f64::from_bits(0x3FA5715C4C03CEEF),
        f64::from_bits(0xBC2BBF88EC501B56),
    ),
    (
        f64::from_bits(0x3FA9A187B573DE7C),
        f64::from_bits(0xBC4727626C86B3AB),
    ),
    (
        f64::from_bits(0x3FACCB73CDDDB2CC),
        f64::from_bits(0xBC4E48FB0500EFD4),
    ),
    (
        f64::from_bits(0x3FB08598B59E3A07),
        f64::from_bits(0xBC5DD7009902BF32),
    ),
    (
        f64::from_bits(0x3FB2207B5C78549E),
        f64::from_bits(0xBC5CC0FBCE104EAA),
    ),
    (
        f64::from_bits(0x3FB4485E03DBDFAD),
        f64::from_bits(0x3C51BA349AADBC6E),
    ),
    (
        f64::from_bits(0x3FB5E95A4D9791CB),
        f64::from_bits(0x3C5F38745C5C450A),
    ),
    (
        f64::from_bits(0x3FB8197E2F40E3F0),
        f64::from_bits(0x3C3B9F2DFFBEED43),
    ),
    (
        f64::from_bits(0x3FB9C0C32D4D2548),
        f64::from_bits(0x3C4FB0BE3CCC1532),
    ),
    (
        f64::from_bits(0x3FBB6AC88DAD5B1C),
        f64::from_bits(0xBC40057EED1CA59F),
    ),
    (
        f64::from_bits(0x3FBD179788219364),
        f64::from_bits(0x3C49DAF7DF76AD2A),
    ),
    (
        f64::from_bits(0x3FBEC739830A1120),
        f64::from_bits(0xBC4A2BF991780D3F),
    ),
    (
        f64::from_bits(0x3FC08598B59E3A07),
        f64::from_bits(0xBC6DD7009902BF32),
    ),
    (
        f64::from_bits(0x3FC160C8024B27B1),
        f64::from_bits(0xBC62D56FF61C2BFB),
    ),
    (
        f64::from_bits(0x3FC23D712A49C202),
        f64::from_bits(0xBC66E38161051D69),
    ),
    (
        f64::from_bits(0x3FC31B994D3A4F85),
        f64::from_bits(0xBC5C4716BDFC0CC9),
    ),
    (
        f64::from_bits(0x3FC3FB45A59928CC),
        f64::from_bits(0xBC6D87E6A354D056),
    ),
    (
        f64::from_bits(0x3FC4DC7B897BC1C8),
        f64::from_bits(0xBC6927D47803C5F4),
    ),
    (
        f64::from_bits(0x3FC5737CC9018CDD),
        f64::from_bits(0x3C64F4D710FEC38E),
    ),
    (
        f64::from_bits(0x3FC6574EBE8C133A),
        f64::from_bits(0xBC3D34F0F4621BED),
    ),
    (
        f64::from_bits(0x3FC73CB9074FD14D),
        f64::from_bits(0xBC6521A000B4CF01),
    ),
    (
        f64::from_bits(0x3FC823C16551A3C2),
        f64::from_bits(0xBC61232CE70BE781),
    ),
    (
        f64::from_bits(0x3FC90C6DB9FCBCD9),
        f64::from_bits(0x3C6054473941AD99),
    ),
    (
        f64::from_bits(0x3FC9A8778DEBAA38),
        f64::from_bits(0x3C6F47DFD871F87F),
    ),
    (
        f64::from_bits(0x3FCA93ED3C8AD9E3),
        f64::from_bits(0x3C6BCAFA9DE97203),
    ),
    (
        f64::from_bits(0x3FCB811730B823D2),
        f64::from_bits(0x3C3A0EE735D9F0EC),
    ),
    (
        f64::from_bits(0x3FCC2028AB17F9B4),
        f64::from_bits(0x3C6F11AA3853A5F1),
    ),
    (
        f64::from_bits(0x3FCD1037F2655E7B),
        f64::from_bits(0x3C660629242471A2),
    ),
    (
        f64::from_bits(0x3FCDB13DB0D48940),
        f64::from_bits(0x3C5AA11D49F96CB9),
    ),
    (
        f64::from_bits(0x3FCEA4449F04AAF5),
        f64::from_bits(0xBC6D33919AB94074),
    ),
    (
        f64::from_bits(0x3FCF474B134DF229),
        f64::from_bits(0xBC527C77DED76AAD),
    ),
    (
        f64::from_bits(0x3FD01EAE5626C691),
        f64::from_bits(0xBC418290BD2932E2),
    ),
    (
        f64::from_bits(0x3FD07138604D5862),
        f64::from_bits(0x3C7CDB16ED4E9138),
    ),
    (
        f64::from_bits(0x3FD0C42D676162E3),
        f64::from_bits(0x3C5162C79D5D11EE),
    ),
    (
        f64::from_bits(0x3FD14167EF367783),
        f64::from_bits(0x3C1E0936ABD4FA6E),
    ),
    (
        f64::from_bits(0x3FD1956D3B9BC2FA),
        f64::from_bits(0x3C77B9D68D50A15D),
    ),
    (
        f64::from_bits(0x3FD1E9E1678899F4),
        f64::from_bits(0x3C7512C3749A1E4E),
    ),
    (
        f64::from_bits(0x3FD269621134DB92),
        f64::from_bits(0x3C7E0EFADD9DB02B),
    ),
    (
        f64::from_bits(0x3FD2BEF07CDC9354),
        f64::from_bits(0xBC782DAD7FD86088),
    ),
    (
        f64::from_bits(0x3FD314F1E1D35CE4),
        f64::from_bits(0xBC73D69909E5C3DC),
    ),
    (
        f64::from_bits(0x3FD36B6776BE1117),
        f64::from_bits(0xBC5324F0E883858E),
    ),
    (
        f64::from_bits(0x3FD3C25277333184),
        f64::from_bits(0xBC72AD27E50A8EC6),
    ),
    (
        f64::from_bits(0x3FD44591E0539F49),
        f64::from_bits(0xBC72B125247B0FA5),
    ),
    (
        f64::from_bits(0x3FD49DA7F3BCC41F),
        f64::from_bits(0xBC69964A168CCACA),
    ),
    (
        f64::from_bits(0x3FD4F637EBBA9810),
        f64::from_bits(0xBC758CB3124B9245),
    ),
    (
        f64::from_bits(0x3FD54F431B7BE1A9),
        f64::from_bits(0xBC7AACFDBBDAB914),
    ),
    (
        f64::from_bits(0x3FD5A8CADBBEDFA1),
        f64::from_bits(0xBC5E6C2BDFB3E037),
    ),
    (
        f64::from_bits(0x3FD602D08AF091EC),
        f64::from_bits(0xBC56E8920C09B73F),
    ),
    (
        f64::from_bits(0x3FD630030B3AAC49),
        f64::from_bits(0x3C6DC18CE51FFF99),
    ),
];

/// -log `r_j` at 192 bits.
pub(crate) static NEG_LOG_R_WIDE: [Wide; 129] = [
    Wide {
        sign: true,
        limbs: [0xAFF983853C9E9E43, 0x9F105039091DD7F3, 0x5571CD57F7CF98C7],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xAD215587A67F0CE2, 0x8690422CB86B7CAE, 0xACAE5F972B93F260],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xAA45161D6E93167E, 0x63081CF72249F5AF, 0xB388A3AF639E3596],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xA764B99300134D7A, 0xAF04D10474301860, 0xCD9B9945CA8D239F],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xA4803402004E8660, 0x03CBE0E8824116C8, 0x675AD963CB934050],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xA197795027409DAC, 0xD9D1D4A6DF960354, 0xB41B201F12DAC53E],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xA0218434353F1DE8, 0x6093EFA632530AC8, 0x304FB3B2345B41AA],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x9D3262AB4A2F4E39, 0x79AE6BA06846FADE, 0x8F3B9F80A791B84D],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x9A3EECD4C3EAA6B2, 0x2B3A7F6E6087B944, 0x29602CECC3BD5FE1],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x974715D708E984E1, 0x6648D42840D9E6F6, 0xEF5ADF644DE2A427],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x944AD09EF4351AF5, 0xA49827E081CB16B5, 0x1D565F2C2BD5BF13],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x914A0FDE7BCB2D12, 0x1429ED3AEA197A5D, 0x355A6F4F0EC5CE90],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x8FC7FCF24517946C, 0x040CBE769F2C6791, 0xF21B11585B771BEB],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x8CC0696EA11B7B3A, 0x7A361C9A28D38A66, 0x2AB7F5BCCA3CCE0D],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x89B438149D4582F6, 0xCC531DBA493EB5A4, 0xC6B9D84D74969CC4],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x882C5FCD7256A8C4, 0xFD055A6598E7C299, 0xCB1737E2722569A8],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x851927139C871AFB, 0x9FBD00C38061C51B, 0xC06B5F7C12E5BC6E],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x82012CA5A68206D7, 0x13DE85AFDD2BC888, 0xECC19781DF423907],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0xFDC8C36AF1F1546A, 0xAA3361BCA6965049, 0x01611156C8B205EC],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xFAA852B25BD9B838, 0xBEDBFA03186E0662, 0x8052D87543E80B37],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xF460129552D2FF48, 0xFE2E3201BB2BBDC6, 0xC9A6A4113E28539D],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xF1383B7157972F4F, 0x543FFF0FF4F0AAED, 0xCA75E200BFB7CABF],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xEAE10B5A7DDC8ADC, 0x886B2FC9A803878D, 0x9CF44AFE71A5D4B7],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xE47FBE3CD4D10D61, 0x2EC0F797FDCD1257, 0x1D97A9D046B706C6],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xE14B42AC60C60518, 0x4238EB8092A01F00, 0xF527D3346714F682],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xDADA8CF47DAD2374, 0x4FFB833C3409EE78, 0x3713DF786BE7D7A0],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xD79E4A7405FF96C6, 0x7300C9BE67AE5D9D, 0xA6E2E6975432852A],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xD11DE0FF15AB18C9, 0xB88D83D4CC613F1F, 0x8DB36C5996F30E02],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xCDD9B173EFDC1AAE, 0xBC63E007C184A1E4, 0xAB86AAF20915AD72],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xC74946F4436A0552, 0xC4F5CB531201C0D0, 0xE377C62941756DDB],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xC3FD032906488481, 0x00480BEE4CBBD695, 0x5C12DADFAD3AFA8A],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xBD5C481086C848DF, 0x1B596B503040323F, 0xF0A4A6C408595ABB],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xBA07C7AA01BD264D, 0x9BF9D57B324BD05A, 0xA03BC28125C863AA],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xB6B07F38CE90E46A, 0xA3B2E265D0DE37DA, 0x325825CE36B07BB9],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xAFF983853C9E9E43, 0x9F105039091DD7F3, 0x5571CD57F7CF98C7],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xAC99C6CCC1042E9A, 0x2DD5575283158387, 0xC436C9F2A6529651],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xA5D1B79CD2AF2AD1, 0x3037986CEABFBED0, 0x0425D28C770DBE15],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xA2695B665BE8F33E, 0x9ECA87C3F0F0620B, 0x2BE645D3D82A93E0],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x9EFE158766314E54, 0xC571827EFE892FC4, 0x05FB87AB4717A500],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x981EB8C723FE97F4, 0xA31C134FB702D431, 0xA1267633D7A950A7],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x94AA97C0FFA91A60, 0x2EE3880FB7D34427, 0xEF241C3DF8A7EEB5],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x913378C852D65BEA, 0x8F7E3013D10F7522, 0x7629C4D27D58F791],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x8A3C2C233A156345, 0x1027C74FE0E6F64C, 0xDE079CF32767C36A],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x86BBF3E68472CB34, 0xBB8BD20615747121, 0x32D3F6340E183BE2],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x8338A89652CB7150, 0xC647EB86498C2CE1, 0x6FDAAACD24ED99FC],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xF85186008B15330B, 0xE64B8B775997898D, 0x3474D3375B525967],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xF1383B7157972F4F, 0x543FFF0FF4F0AAED, 0xCA75E200BFB7CABF],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xEA189EB3659AEAF2, 0x1BB2A3B21F448256, 0x4DA24A3547F4F769],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xE2F2A47ADE3A18AE, 0xB0BF7C0B0D8BB4EC, 0xB357C6E1BB965609],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xD49369D256AB1B28, 0x5E9154E1D5263CD4, 0xFB3F11769CC680EF],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xCD5A1231019D66DF, 0x661E3E7B171E44AD, 0x3468A341538740DB],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xC61A2EB18CD907AD, 0x65A1532F6D5A1AB8, 0x1301F206BE2625A4],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xBED3B36BD8966422, 0x240644D7D9ED08AE, 0x8BD331E0F0163A58],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xB032C549BA861D8E, 0xF74E27BC92CE336A, 0x476C441F8CBFB248],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xA8D839F830C1FB49, 0x3C7343517C8AC25E, 0x4E3F04DE1F086F5D],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xA176E5F5323781DD, 0xD4F935996C92E8CB, 0xB1ED0CD9E5EB16C5],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0x9A0EBCB0DE8E8494, 0xCC1BB082689BA810, 0xD07652DBC233CA87],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0x929FB17850A0B7C7, 0xDB4D38076605169E, 0x052DB40DE0383390],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0x8B29B7751BD70743, 0x12E0B9EE992F236D, 0x21482D3342D3556A],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xF85186008B15330B, 0xE64B8B775997898D, 0x3474D3375B525967],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xE93B5C56D85A908F, 0x1E2992BFEA38E766, 0x3EDCCEC34ECFAB3A],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xDA16EB88CB8DF614, 0x68A63ECFB66E94AB, 0xCE26340FC53DC9E7],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xCAE41876471F5BEB, 0x41D00A417E330F88, 0x3DDBAEFEC66D057C],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xBBA2C7B196E7E231, 0xA7950F7252C163C9, 0xBF701B2A89D8CB08],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xAC52DD7E4726A463, 0x547A963A91BB3012, 0x6146C24C8704D775],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0x9CF43DCFF5EAFD48, 0x0AD90155C8A72355, 0xEB87846F4C603A3D],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0x8D86CC491ECBFE16, 0x51776453B7E8254D, 0x1FE3399D400C4229],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xFC14D873C1980267, 0xC7E09E3DE453F5D5, 0xDF5C299BBE6B5A3C],
        exp: -6,
    },
    Wide {
        sign: true,
        limbs: [0xDCFE013D7C8CBFDE, 0xA32DBAC46F30CFFE, 0xDA998FA29B9BB98B],
        exp: -6,
    },
    Wide {
        sign: true,
        limbs: [0xBDC8D83EAD88D549, 0x3FAA638B5E00EE6A, 0x78815290E8CC44D3],
        exp: -6,
    },
    Wide {
        sign: true,
        limbs: [0x9E75221A352BA779, 0xA52B7EA62F2198D0, 0x797189A4CEFFB772],
        exp: -6,
    },
    Wide {
        sign: true,
        limbs: [0xFE054587E01F1E7C, 0xF6D3A69BD5EAB6FA, 0xC0EFA40F7714CD74],
        exp: -7,
    },
    Wide {
        sign: true,
        limbs: [0xBEE23AFC0853B6E9, 0x289782C20DF350A1, 0x4943001D3F0647D2],
        exp: -7,
    },
    Wide {
        sign: true,
        limbs: [0xFF015358833C47E1, 0xBB481C8EE1416959, 0xED961F7CD039D43B],
        exp: -8,
    },
    Wide {
        sign: false,
        limbs: [0x0000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x0000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0xC122451C45155104, 0xB16137F09A002B3C, 0x114425F06F494D46],
        exp: -7,
    },
    Wide {
        sign: false,
        limbs: [0xA195492CC06604E6, 0x4A18DFF7CDB4AE5C, 0x1B120E15CA3DCEB7],
        exp: -6,
    },
    Wide {
        sign: false,
        limbs: [0xE31E9760A5578C63, 0xF9EB2F284F31C35C, 0x739276A47BC0067F],
        exp: -6,
    },
    Wide {
        sign: false,
        limbs: [0x8A4F1F2002D46756, 0x5BE970314148C644, 0xD7177B23DAFC1E78],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xAB8AE2601E777722, 0x03B89D7F254F8D4D, 0x7FEA49ADED4406BE],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xCD0C3DAB9EF3DD1B, 0x13B26F298AA357C8, 0x307B8EE396D79EF7],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xE65B9E6EED965C36, 0xE09F5FE2058D6005, 0xB58F9A65C1043B42],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0x842CC5ACF1D03445, 0x1FECDFA819B96097, 0xE362C7F8DD18E5CB],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0x9103DAE3C2A4EC67, 0xE0863DF62AB56719, 0xE0C7D4D12DB021B8],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xA242F01EDEFD6A37, 0x469355B78DC796E2, 0xB3C575A2031956EC],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xAF4AD26CBC8E5BE7, 0x0E8B8B88A14FF0CD, 0x9AD6B7F2DEAA8AE6],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xC0CBF17A071F80DC, 0xF96FFDF76A147CCC, 0x3700761CA4FB5279],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xCE06196A692A41FB, 0x0BE3CCC15326765F, 0x733187C6D6F39BB9],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xDB56446D6AD8DEFF, 0xA8112E35A60E6374, 0xDD62571DDA9CE603],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xE8BCBC410C9B219D, 0xAF7DF76AD29E5B5F, 0xE6A09F8913389334],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xF639CC185088FE5D, 0x4066E87F2C0F733F, 0x8296A39B87519924],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0x842CC5ACF1D03445, 0x1FECDFA819B96097, 0xE362C7F8DD18E5CB],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x8B064012593D85A5, 0x52013C7A80AD089B, 0x42ADA32F6B02AF2E],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x91EB89524E100D23, 0x8FD3DF5C52D67E7B, 0x2024F18EBC9B8AF7],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x98DCCA69D27C263B, 0x8E94203F336FC8C4, 0xCFE4E777E9932F10],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x9FDA2D2CC9465C4F, 0x032B9565F5355181, 0xDC751798A72B3DC9],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xA6E3DC4BDE0E3CDB, 0x0570FF874170D2A8, 0xC7BE23C834886157],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xAB9BE6480C66EA9E, 0x9AE21FD871B8D27C, 0x7851F4E516E5C9C0],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xB2BA75F46099CF8B, 0x2C3C2E77904AFA78, 0x077FA400E7E689A3],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xB9E5C83A7E8A655B, 0xCBFFE9661FE72421, 0x2096B17331FAC5DC],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xC11E0B2A8D1E0DDB, 0x9A631E830FD30903, 0xD59EDB68F6B3F63C],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xC8636DCFE5E6CA0A, 0x88E72835B3292D4F, 0xD07FB98B088395EE],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xCD43BC6F5D51C3E8, 0xFBFB0E3F0FD23074, 0x435C6598BE364FAC],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xD49F69E456CF1B79, 0x5F53BD2E406E66E7, 0x7188AF8F4F45B9EE],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xDC08B985C11E9068, 0x3B9CD767C3B1AC52, 0x81FDD139EE15996D],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xE1014558BFCDA3E2, 0x35470A74BE1230EC, 0x7EA4F73313D9CEF6],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xE881BF932AF3DAC0, 0xC524848E3443E03F, 0xC22BD8FEDE6EE352],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xED89ED86A44A01AA, 0x11D49F96CB88317A, 0xB09CAC07EAB378A9],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xF52224F82557A459, 0x8DCCA8D7F17FA2A9, 0x330D7E7FE8C1C62A],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xFA3A589A6F9146D8, 0x388212895529A6FA, 0x937D820ED16D615E],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x80F572B1363487B9, 0xF5BD0B5B3479D5F4, 0x501B8B4A63FD6F67],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x8389C3026AC3139B, 0x62DDA9D2270FA1F4, 0x29AEC44C9EBB0732],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x86216B3B0B17188B, 0x163CEAE88F720F1D, 0x9A8FFA0CA490B652],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x8A0B3F79B3BC180F, 0x049B55EA7D3730D7, 0x1F95D048AE9871B7],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x8CAB69DCDE17D2F7, 0x3AD1AA142B94F169, 0x82D7E38D0CE7657D],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x8F4F0B3C44CFA2A2, 0x586E9343C9CFDBAC, 0x1FEE2E686760D585],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x934B1089A6DC93C1, 0xDF5BB3B60554E151, 0x87A486E65AA1BCD6],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x95F783E6E49A9CFA, 0x4A5004F3EF063312, 0xCAC9F0589AFF46A5],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x98A78F0E9AE71D85, 0x2CDEC34784707839, 0x4861CAB8C5EE1C95],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x9B5B3BB5F088B766, 0xD878BBE3D392BE25, 0x024F04843D0F8F42],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0x9E1293B9998C1DAA, 0x5B035EAE273A855E, 0xF58182E4DB06261C],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xA22C8F029CFA45A9, 0xDB5B709E0B69E773, 0x5E171935B5381C37],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xA4ED3F9DE620F666, 0x9B5E973353638C10, 0xD81763D28DB5C03A],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xA7B1BF5DD4C07D4E, 0x699DB68DB75E9A7E, 0x8E98852150EA76B5],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xAA7A18DBDF0D44AA, 0x604884A8DD76D08A, 0x6C40E044972EEEB3],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xAD4656DDF6FD070C, 0x9EA10260FE452BA2, 0x59B0B64ABAC9CB07],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xB0168457848F5F48, 0xBB6F9FB246068D52, 0x3E567A3312C2443E],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xB1801859D56249DC, 0x18CE51FFF99479CD, 0x4BBB97BA258F11DB],
        exp: -2,
    },
];

/// 1/3 as a double-double, the cubic coefficient of the fast series.
pub(crate) const THIRD_HI: f64 = f64::from_bits(0x3FD5555555555555);
pub(crate) const THIRD_LO: f64 = f64::from_bits(0x3C75555555555555);
/// The fast series' tail coefficients (-1)^(k+1)/k for k = 4..10, as doubles.
pub(crate) static LOG1P_FAST_TAIL: [f64; 7] = [
    f64::from_bits(0xBFD0000000000000),
    f64::from_bits(0x3FC999999999999A),
    f64::from_bits(0xBFC5555555555555),
    f64::from_bits(0x3FC2492492492492),
    f64::from_bits(0xBFC0000000000000),
    f64::from_bits(0x3FBC71C71C71C71C),
    f64::from_bits(0xBFB999999999999A),
];

/// The accurate series' coefficients (-1)^(k+1)/k for k = 0..26 at 192 bits
/// (entry 0 is 0).
pub(crate) static LOG1P_WIDE: [Wide; 27] = [
    Wide {
        sign: false,
        limbs: [0x0000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: false,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: 0,
    },
    Wide {
        sign: true,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: -1,
    },
    Wide {
        sign: false,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -2,
    },
    Wide {
        sign: true,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: -2,
    },
    Wide {
        sign: false,
        limbs: [0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCD],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0x9249249249249249, 0x2492492492492492, 0x4924924924924925],
        exp: -3,
    },
    Wide {
        sign: true,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: -3,
    },
    Wide {
        sign: false,
        limbs: [0xE38E38E38E38E38E, 0x38E38E38E38E38E3, 0x8E38E38E38E38E39],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCD],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xBA2E8BA2E8BA2E8B, 0xA2E8BA2E8BA2E8BA, 0x2E8BA2E8BA2E8BA3],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0x9D89D89D89D89D89, 0xD89D89D89D89D89D, 0x89D89D89D89D89D9],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0x9249249249249249, 0x2492492492492492, 0x4924924924924925],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0x8888888888888888, 0x8888888888888888, 0x8888888888888889],
        exp: -4,
    },
    Wide {
        sign: true,
        limbs: [0x8000000000000000, 0x0000000000000000, 0x0000000000000000],
        exp: -4,
    },
    Wide {
        sign: false,
        limbs: [0xF0F0F0F0F0F0F0F0, 0xF0F0F0F0F0F0F0F0, 0xF0F0F0F0F0F0F0F1],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xE38E38E38E38E38E, 0x38E38E38E38E38E3, 0x8E38E38E38E38E39],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xD79435E50D79435E, 0x50D79435E50D7943, 0x5E50D79435E50D79],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCC, 0xCCCCCCCCCCCCCCCD],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xC30C30C30C30C30C, 0x30C30C30C30C30C3, 0x0C30C30C30C30C31],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xBA2E8BA2E8BA2E8B, 0xA2E8BA2E8BA2E8BA, 0x2E8BA2E8BA2E8BA3],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xB21642C8590B2164, 0x2C8590B21642C859, 0x0B21642C8590B216],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAA, 0xAAAAAAAAAAAAAAAB],
        exp: -5,
    },
    Wide {
        sign: false,
        limbs: [0xA3D70A3D70A3D70A, 0x3D70A3D70A3D70A3, 0xD70A3D70A3D70A3D],
        exp: -5,
    },
    Wide {
        sign: true,
        limbs: [0x9D89D89D89D89D89, 0xD89D89D89D89D89D, 0x89D89D89D89D89D9],
        exp: -5,
    },
];

/// ln 2 at about 384 bits, as two 192-bit words.
pub(crate) const LN2_WIDE_HI: Wide = Wide {
    sign: false,
    limbs: [0xB17217F7D1CF79AB, 0xC9E3B39803F2F6AF, 0x40F343267298B62E],
    exp: -1,
};
pub(crate) const LN2_WIDE_LO: Wide = Wide {
    sign: true,
    limbs: [0xEBE5D148E8AA0BA8, 0x308F13BF2428A6CF, 0x54D55A096A0BC9DE],
    exp: -194,
};

/// The largest |z| = |m `r_j` - 1| over every entry, rounded up to a multiple
/// of 2^-20: the radius the fast and accurate claims are stated over.
pub(crate) const LOG_Z_RADIUS: f64 = f64::from_bits(0x3F80000000000000);
/// log1p's small-branch threshold, 2^-8.
pub(crate) const LOG1P_SMALL: f64 = f64::from_bits(0x3F70000000000000);
/// For |x| below this, log1p(x) rounds to x (refined against that predicate at
/// 400 bits, for each sign; both signs give this value).
pub(crate) const X_TINY_L: f64 = f64::from_bits(0x3CA6A09E667F3BCD);

/// The polynomial-bound claims, absolute, each proven by the bound checker
/// in exact rational arithmetic (a series majorant or interval
/// subdivision) and tied to its proof by a test. The fast paths' eps and
/// the accurate paths' budgets are built from these.
/// The `log_fast` claim: 1/2^80.
pub(crate) const LOG_FAST_POLY_BOUND: f64 = f64::from_bits(0x3AF0000000000000);
/// The `log1p_small` claim: 1/2^91.
pub(crate) const LOG1P_SMALL_POLY_BOUND: f64 = f64::from_bits(0x3A40000000000000);
/// The `log_accurate` claim: 1/2^193.
pub(crate) const LOG_ACCURATE_POLY_BOUND: f64 = f64::from_bits(0x33E0000000000000);
/// The `log1p_accurate` claim: 1/2^218.
pub(crate) const LOG1P_ACCURATE_POLY_BOUND: f64 = f64::from_bits(0x3250000000000000);
