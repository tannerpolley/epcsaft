//! Elementary functions with 128 extra significand bits. Reduction,
//! series evaluation and reconstruction all precede public rounding.
use super::{Base, HIGH, Scalar, WiderFloat as Float, limbs::*};
use core::ops::{Add, Div, Mul, Neg, Sub};

#[derive(Copy, Clone)]
struct Work {
    negative: bool,
    e: i32,
    m: [u64; 3],
}

impl Work {
    const ZERO: Self = Self::positive(0, [0; 3]);
    const ONE: Self = Self::positive(0, [0, 0, HIGH]);
    const fn positive(e: i32, m: [u64; 3]) -> Self {
        Self {
            negative: false,
            e,
            m,
        }
    }
    fn zero(self) -> bool {
        self.m[2] == 0
    }
    fn integer(x: u64) -> Self {
        if x == 0 {
            return Self::ZERO;
        }
        let n = x.leading_zeros();
        Self::positive(63 - n as i32, [0, 0, x << n])
    }
    fn from(x: Float) -> Self {
        if x.zero() {
            return Self::ZERO;
        }
        let (e, m) = x.normalized();
        Self {
            negative: x.negative,
            e,
            m: [0, 0, m],
        }
    }
    #[inline]
    fn scale(mut self, k: i32) -> Self {
        self.e += k;
        self
    }
    #[inline]
    fn finish(self) -> Float {
        let [lo, mid, hi] = self.m;
        Float::pack(
            self.negative,
            (hi as u128) << 64 | mid as u128 | u128::from(lo != 0),
            self.e - 127,
        )
    }
    #[inline]
    fn rounded(negative: bool, words: &[u64], scale: i32) -> Self {
        let Some(bit) = top(words) else {
            return Self::ZERO;
        };
        let cut = bit - 191;
        let m = core::array::from_fn(|i| window(words, cut + 64 * i as i32));
        let up = window(words, cut - 1) & 1 != 0 && (below(words, cut - 1) || m[0] & 1 != 0);
        Self::round_significand(negative, scale + bit, m, up)
    }

    #[inline]
    fn round_significand(negative: bool, mut e: i32, mut m: [u64; 3], up: bool) -> Self {
        if up {
            let carry;
            (m, carry) = combine(m, [1, 0, 0], false);
            if carry {
                m[2] = HIGH;
                e += 1;
            }
        }
        Self { negative, e, m }
    }
    // Only used after the exp range check.
    fn nearest_integer(self) -> i32 {
        if self.zero() || self.e < -1 {
            return 0;
        }
        let cut = 191 - self.e;
        let n = window(&self.m, cut) as i32;
        let up = window(&self.m, cut - 1) & 1 != 0 && (n & 1 != 0 || below(&self.m, cut - 1));
        let value = n + i32::from(up);
        if self.negative { -value } else { value }
    }
}
impl Neg for Work {
    type Output = Self;
    #[inline]
    fn neg(mut self) -> Self {
        self.negative = !self.negative;
        self
    }
}
impl Add for Work {
    type Output = Self;
    #[inline]
    fn add(self, b: Self) -> Self {
        if self.zero() {
            return b;
        }
        if b.zero() {
            return self;
        }
        let (x, y) = if self.e < b.e || self.e == b.e && cmp(&self.m, &b.m).is_lt() {
            (b, self)
        } else {
            (self, b)
        };
        let d = x.e - y.e;
        if d > 193 {
            return x;
        }
        // Retain a full limb below the significand for ties and cancellation.
        let [l, m, h] = y.m;
        let aligned = if d == 0 {
            [0, l, m, h]
        } else if d < 64 {
            [
                l << (64 - d),
                l >> d | m << (64 - d),
                m >> d | h << (64 - d),
                h >> d,
            ]
        } else {
            shift(&y.m, d - 64)
        };
        let [l, m, h] = x.m;
        let ([tail, lo, mid, hi], carry) = combine([0, l, m, h], aligned, x.negative != y.negative);
        if carry {
            let up = lo & 1 != 0 && (tail != 0 || lo & 2 != 0);
            let words = [lo >> 1 | mid << 63, mid >> 1 | hi << 63, hi >> 1 | HIGH];
            return Self::round_significand(x.negative, x.e + 1, words, up);
        }
        if (HIGH >> 1..HIGH).contains(&hi) {
            let words = [
                lo << 1 | tail >> 63,
                mid << 1 | lo >> 63,
                hi << 1 | mid >> 63,
            ];
            let up = tail << 1 > HIGH || (tail << 1 == HIGH && tail & HIGH != 0);
            return Self::round_significand(x.negative, x.e - 1, words, up);
        }
        if hi < HIGH {
            // Cancellation may remove arbitrarily many leading bits.
            return Self::rounded(x.negative, &[tail, lo, mid, hi], x.e - 255);
        }
        let up = tail > HIGH || (tail == HIGH && lo & 1 != 0);
        Self::round_significand(x.negative, x.e, [lo, mid, hi], up)
    }
}
impl Sub for Work {
    type Output = Self;
    #[inline]
    fn sub(self, b: Self) -> Self {
        self + (-b)
    }
}
impl Mul for Work {
    type Output = Self;
    #[inline]
    fn mul(self, b: Self) -> Self {
        if self.zero() || b.zero() {
            return Self::ZERO;
        }
        let [a0, a1, a2, lo, mid, hi] = product(self.m, b.m);
        let sign = self.negative != b.negative;
        let e = self.e + b.e;
        // A normalized 192 x 192 product has its top bit at 382 or 383.
        if hi >= HIGH {
            let up = a2 > HIGH || (a2 == HIGH && (a0 | a1 | (lo & 1)) != 0);
            Self::round_significand(sign, e + 1, [lo, mid, hi], up)
        } else {
            let words = [lo << 1 | a2 >> 63, mid << 1 | lo >> 63, hi << 1 | mid >> 63];
            let up = a2 << 1 > HIGH || (a2 << 1 == HIGH && (a0 | a1 | (a2 >> 63)) != 0);
            Self::round_significand(sign, e, words, up)
        }
    }
}
// One base-2^64 digit of (r * 2^64 + next) / d, with r < d.
// Since d is normalized, the leading-limb estimate is never low and
// overshoots by at most two. Add d back until the borrow is repaid.
fn div_digit(r: &mut [u64; 3], next: u64, d: [u64; 3]) -> u64 {
    let [lo, mid, hi] = *r;
    let mut q = if hi == d[2] {
        u64::MAX
    } else {
        (((hi as u128) << 64 | mid as u128) / d[2] as u128) as u64
    };
    let mut carry = 0;
    let mut p = [0; 4];
    for i in 0..3 {
        let v = q as u128 * d[i] as u128 + carry;
        p[i] = v as u64;
        carry = v >> 64;
    }
    p[3] = carry as u64;
    let (mut rem, mut borrow) = combine([next, lo, mid, hi], p, true);
    while borrow {
        q -= 1;
        let overflow;
        (rem, overflow) = combine(rem, [d[0], d[1], d[2], 0], false);
        borrow = !overflow;
    }
    debug_assert_eq!(rem[3], 0);
    *r = [rem[0], rem[1], rem[2]];
    q
}

impl Div for Work {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        debug_assert!(!b.zero());
        if self.zero() {
            return Self::ZERO;
        }
        // Normalize to [1/2, 1) before extracting three quotient digits.
        // Preserve the bit shifted out of the numerator in the next digit.
        let [lo, mid, hi] = self.m;
        let less = cmp(&self.m, &b.m).is_lt();
        let e = self.e - b.e - i32::from(less);
        let (mut r, next) = if less {
            (self.m, 0)
        } else {
            (
                [lo >> 1 | mid << 63, mid >> 1 | hi << 63, hi >> 1],
                lo << 63,
            )
        };
        let mut m = [0; 3];
        let half = if let [0, 0, d] = b.m {
            // Integer series divisors have only one significant limb.
            let mut rem = r[2] as u128;
            for (q, word) in m.iter_mut().rev().zip([r[1], r[0], next]) {
                let n = rem << 64 | word as u128;
                *q = (n / d as u128) as u64;
                rem = n % d as u128;
            }
            (rem << 1).cmp(&(d as u128))
        } else {
            for (q, word) in m.iter_mut().rev().zip([next, 0, 0]) {
                *q = div_digit(&mut r, word, b.m);
            }
            // Compare r to d - r without overflowing a three-limb sum.
            cmp(&r, &combine(b.m, r, true).0)
        };
        let up = half.is_gt() || half.is_eq() && m[0] & 1 != 0;
        Self::round_significand(self.negative != b.negative, e, m, up)
    }
}

const ONE: Work = Work::ONE;
fn int(n: u64) -> Work {
    Work::integer(n)
}

// Little-endian reduction digits. The three short constants are rounded
// to nearest. The last array is floor(2^16896 * 2/pi).
const LN_2: Work = Work::positive(
    -1,
    [0x40f343267298b62e, 0xc9e3b39803f2f6af, 0xb17217f7d1cf79ab],
);
const INV_LN_2: Work = Work::positive(
    0,
    [0xeb577aa8dd695a59, 0xbe87fed0691d3e88, 0xb8aa3b295c17f0bb],
);
const HALF_PI: Work = Work::positive(
    0,
    [0x29024e088a67cc74, 0xc4c6628b80dc1cd1, 0xc90fdaa22168c234],
);
const TWO_OVER_PI: [u64; 264] = [
    0x7e8a31bb365895b7,
    0x6052dd34f8563aeb,
    0x47270babc3a734ba,
    0xa74b38fc4ceab2bb,
    0x89b295f364a8f1ae,
    0x4d59018071e0e13f,
    0x34007700d255f4fc,
    0x825c326b5b2746ed,
    0x6ded727a8d39a9b8,
    0x36169f3ac4a1a283,
    0xb5d6df8261dd9602,
    0x4d7e6f5119a5abf9,
    0x561408f1212a9db5,
    0x7e32b90f8ef5a7e7,
    0xca984e638270237c,
    0xce68b4ed09209f44,
    0x6919949a9529a828,
    0xdc51a463dd27dde1,
    0xa365b1933d0b7cbd,
    0x268a67f7bf920d2b,
    0x7bdbe5c23ac4eaf4,
    0x2688893c78e4c4a8,
    0x2a1a2c8012bf4390,
    0x94792c8761107b4c,
    0xc5476243853b8621,
    0xd3cfc50fae5adb86,
    0x8a59c52bfa94c5c1,
    0xfb49e956ffca0f1c,
    0x39e6e389d49ee540,
    0x086e59862a218347,
    0xf65523882b55ba41,
    0x5ea4677b7aacbaa2,
    0x42eb67df9dfe5fd4,
    0x9f405547dc3a74e1,
    0x214a827b21cf98dc,
    0x974c8836d1f9b392,
    0x0569f0b265a7887f,
    0x51b133990ed7a948,
    0x3826829be7caa40d,
    0xad38dc9367aae855,
    0x56ae79e536228922,
    0xc0549efa864ffc06,
    0x2c21d7f359987ad9,
    0xdddd1c2da118af46,
    0xc68351103ed84871,
    0x17c99b5861bc57e1,
    0xdd9b8e67ef3392b8,
    0xeebc34cc5de8605e,
    0xb5f4f5cbfc2dbc34,
    0x26ee523f0f117f11,
    0xb8701a649569605a,
    0x552ad6c6c096190b,
    0x538c994ecc2254dc,
    0x6a4afbd81c2f84b4,
    0x2138c8d91b0afc81,
    0xefc9352e61392f44,
    0x84d4e9a9b4fcd1ee,
    0xf4e16d3b8e2c86e2,
    0x3ecc5f114a0bfdfb,
    0xb920d6aa5e6b9c2a,
    0x576f89562ce3ce99,
    0xb40ecccf2d891234,
    0x36c59456a8d8b5a8,
    0x97c427a831c36ef1,
    0xd913d9ecb9ba8bfc,
    0xbefdfdef4556367e,
    0x667e162901767a9f,
    0x742c150d0c188194,
    0x24ba74607de58ad8,
    0xc9b55100b70db2e2,
    0xc6a9cff7df7329ba,
    0x9d6ecd7b723e6a11,
    0x0893745d7cb2ad6b,
    0xffe26a6ec6fdb0c1,
    0x35916fc5e0088dd7,
    0xfd29f3d6e7ca7c22,
    0x0e423e1c87c461e9,
    0xc6926e5d2eaced44,
    0x18465f7555f5bdd2,
    0x6913daf03c3aba46,
    0xc397a4d45877c5e3,
    0x647cd8649b31bed9,
    0x4ec8cad641f3e8de,
    0x7bdc06cc45e0fa29,
    0x72953b06a33540c0,
    0xb24855510efb1ec3,
    0x6b0701acb08cd0c0,
    0xdec9f560bf11654d,
    0x800120cc86dd71b6,
    0x5f57a4b13f149538,
    0xc7f48d4d0da63a20,
    0x4fbcf82d985ad795,
    0x4f6a68a82a4a5ac4,
    0x897bfef3059ebfb9,
    0x872afddab6256b34,
    0x640b148d4196debe,
    0x0027f0147f8607e1,
    0xca5c6a0817552e55,
    0xc1db9bbd17ab81a2,
    0xf9b4cbda11d0be7d,
    0x20d3a2b30a5d2f42,
    0x2d408da0cd4f99a5,
    0x698f77ff2780030c,
    0x08d4b1ea21f716e4,
    0xc3b21d3632a1a4b7,
    0x6e13e4305da92e85,
    0x50b7d51ec4f1335f,
    0xe0566b0152993755,
    0x1262845cb9496170,
    0x05a0dd5a476f21d2,
    0xfd6cbfa200a4e46c,
    0x6125ce70c9b8cb30,
    0x8416df30432dc735,
    0x3967955bbf3148d7,
    0xbd4dafe7b36e6d8f,
    0x2833676186182aea,
    0x156e85ff87fd073e,
    0x76e4fca90670803e,
    0xfafedb89fdbe896c,
    0x2a12162db7dcfde5,
    0x07da0eaa76a1597b,
    0xb6b42d297e804ba7,
    0x9aaf009353ad0457,
    0xc790b6db2a3a25a3,
    0xddbc5c3f6dded01f,
    0xf480c62ff0ac9aec,
    0xadc3da4886a05df7,
    0xd12df1b1c1998c77,
    0xba66aacfcf761d02,
    0xebef584a9bb7dac4,
    0x8953a6c6e26e6f00,
    0x76f923048b7b7217,
    0xc1d20f3f0bcd785b,
    0x331aaaf0a8654fa5,
    0xe9424ea4be13b523,
    0xb33d8f1b5709cd36,
    0x040622fa1de4d9a4,
    0x3080abf68c6615cb,
    0xf96af3be75df9328,
    0x29bf56573aff47b9,
    0x664d64b705ed3065,
    0x15dfa1ae00dafb0c,
    0x6837dbfcaba1ae31,
    0xde6319ef8c76528b,
    0xa9e69492ab6842dd,
    0xc6a5ca4ecd37a736,
    0x5bc3d8c492f54bad,
    0x316d07b43915200c,
    0x03f6f0098c402b99,
    0x9c7a2d9756c0833f,
    0xedaf12265c4dc26d,
    0x0eaa3a51c2a31dae,
    0x768364333b091a94,
    0x22dbaa140a2f2689,
    0xd2277549f6b6ebbb,
    0xb989c7bd401004f2,
    0x185915a562bbcb61,
    0x6c4bffdb0f903876,
    0x921110d8e80faf80,
    0x3715a0805c93805a,
    0xdde7b7173bdf082b,
    0xde41319d39928c70,
    0x3fa3fd94438c860d,
    0x663de06483dd9797,
    0x27fc00a871ea49c2,
    0xa4049407777030f3,
    0x9089d98850722cbe,
    0xacccc65414ad6ae2,
    0x6b49ba271d296996,
    0xb4c576ea17f9877d,
    0x9d072750045ddb3b,
    0x090b69f52ad56614,
    0x5bd4714e6e5445c1,
    0x10d86d324832754c,
    0x8985295255c06437,
    0xb25f3edd035d407f,
    0x3398207e4bf56863,
    0x91b45153d1f20acf,
    0x6eef169fa6948ef6,
    0x24d6bda67df77248,
    0xee2c90aa4702e774,
    0x30010c0d68084b58,
    0x25318d3974f71c05,
    0x5d8db8159f09e5bc,
    0x486ca46742727132,
    0x365f5f0efdbbb49a,
    0xe6e29731996bed88,
    0x4189dff49794e884,
    0x96cb314a1679e279,
    0x550c90a7721fe76b,
    0x2ec292472f327b6d,
    0x9c12887b20ab9fb5,
    0x71c1b3092ef3450b,
    0xb328f8c79405933e,
    0xf53e1380f1ecc3e7,
    0xbe00cc941eeece70,
    0xd4e5492910d5fdfc,
    0x91b24df31700ad43,
    0x4612c459c444c5c8,
    0xc277c9121426049b,
    0x36d9cad2a8288d61,
    0x818d67c12645ca55,
    0x6f63a62dcbbff4ef,
    0x78738a5a8cafbdd7,
    0x775c83c2a3883c61,
    0x0ab499d3f2a6067f,
    0x425faece616aa428,
    0x4a48d36710d8ddaa,
    0xf57fb0adf2e91e43,
    0x6212830148835b8e,
    0x1df35be01834132e,
    0x08cb7de050c017a7,
    0x4d58e232cac616e3,
    0x9bde2822d2e88628,
    0x5dd7de16de3b5892,
    0xcdc4ef09366cd43f,
    0x652289e83260bfe6,
    0x9947fbacd87f7eb7,
    0xff319f6a1e666157,
    0x1f001b0af1dfce19,
    0x24778ad623545ab9,
    0xd9d63b3884a7cb23,
    0xb07ae715175649c0,
    0x64abd770f87c6357,
    0x1810a3fc764d2a9d,
    0xa7b4d55537f63ed7,
    0x9b0062337cd2b497,
    0x467d862d71e39ac6,
    0xc4ad414d2c5d000c,
    0x15c614b59d19c3c2,
    0xfa6ed5772d30433b,
    0x87f121907c7c246a,
    0x9f3a1f35caf27f1d,
    0xc33d26ef6b1e5ef8,
    0x32c2de4f98327dbb,
    0xa5ff07053f7e33e8,
    0xddaf44d15719053e,
    0x8359c4768b961ca6,
    0x19c367cddce8092a,
    0x60e27bc08c6b47c4,
    0x06061556ca73a8c9,
    0x8dffd8804d732731,
    0x6599855f14a06840,
    0xa9e391615ee61b08,
    0xf0cfbc209af4361d,
    0x56033046fc7b6bab,
    0x6bfb5fb11f8d5d08,
    0x3d0739f78a5292ea,
    0x7527bac7ebe5f17b,
    0x4f463f669e5fea2d,
    0x6d367ecf27cb09b7,
    0xef2f118b5a0a6d1f,
    0x1ff897ffde05980f,
    0x9c845f8bbdf9283b,
    0x3991d639835339f4,
    0xe99c7026b45f7e41,
    0xe88235f52ebb4484,
    0xfe1deb1cb129a73e,
    0x06492eea09d1921c,
    0xb7246e3a424dd2e0,
    0xfe5163abdebbc561,
    0xdb6295993c439041,
    0xfc2757d1f534ddc0,
    0xa2f9836e4e441529,
];

// Round 2^(191 + j/64) to nearest, least significant limb first.
// The integer interval test certifies every entry by raising the rounding
// cell endpoints to the 64th power. Both reductions use the same grid.
#[rustfmt::skip]
const EXP2: [[u64; 3]; 64] = [
    [0x0000000000000000, 0x0000000000000000, 0x8000000000000000],
    [0x9eb851655e2e5c4e, 0x7be56527bd14def4, 0x8164d1f3bc030773],
    [0x29f1a4afbefa5d7c, 0x3e2a475b46520bff, 0x82cd8698ac2ba1d7],
    [0x0d96b414ec4c9d07, 0x1af92eca13fd1582, 0x843a28c3acde4046],
    [0x148a0459e7585151, 0xc5c95b8c2154c1b2, 0x85aac367cc487b14],
    [0x259ac58894f4fcb3, 0x3a1727c57b52a956, 0x871f61969e8d1010],
    [0xe623d58b3772ba14, 0x5df8d76c98c67562, 0x88980e8092da8527],
    [0x259c4df53d76e911, 0x080ca1d92c3680c2, 0x8a14d575496efd9a],
    [0x1aa84ffbebac34a0, 0xfbe4628758a53c90, 0x8b95c1e3ea8bd6e6],
    [0x183926ae7d718dc2, 0xb4c7b4968e41ad36, 0x8d1adf5b7e5ba9e5],
    [0xa11037230b367829, 0x2dc0144c8783d4c5, 0x8ea4398b45cd53c0],
    [0x43e90e15c2002132, 0x775814a8494e87e2, 0x9031dc431466b1dc],
    [0x1942b34816fb4f27, 0x0fd6d8e0ae5ac9d8, 0x91c3d373ab11c336],
    [0x2748c36eeaffa273, 0xd339940e9d924ee7, 0x935a2b2f13e6e92b],
    [0x4856046901ff6c05, 0x2e8afad12551de54, 0x94f4efa8fef70961],
    [0xe0e68d9f200c5359, 0x48ea9b683a9c22c4, 0x96942d3720185a00],
    [0x5e139a1b14fa8179, 0x46ad23182e42f6f6, 0x9837f0518db8a96f],
    [0x8ac981ca9ceca6b3, 0xe43086cb34b5fcae, 0x99e0459320b7fa64],
    [0x0928b5fce34cdf22, 0xa2a817a2a3cc3f1f, 0x9b8d39b9d54e5538],
    [0x1ff17c29677589a0, 0xde494cf050e99b0b, 0x9d3ed9a72cffb750],
    [0x65c15c122133e2a2, 0xa0911f09ebb9fdd1, 0x9ef5326091a111ad],
    [0x782a0735d02b1a21, 0x192dc79edb0fd9a9, 0xa0b0510fb9714fc2],
    [0x9da4384dbc2c8eae, 0x9b7a04ef80cfdea7, 0xa27043030c496818],
    [0xbae743abfbc07376, 0x0d1db4831781e1ee, 0xa43515ae09e6809e],
    [0x1dd170ace2bcfc17, 0x1cbd7f621710701b, 0xa5fed6a9b15138ea],
    [0x01424bd194d3999f, 0x9ec5b4d5039f72af, 0xa7cd93b4e9653569],
    [0x3951f214c02d824a, 0x541e24ec3531fa73, 0xa9a15ab4ea7c0ef8],
    [0x7ad59ec00ebe6394, 0x658023b2759e0079, 0xab7a39b5a93ed337],
    [0x6be409407034fdee, 0x4980a8c8f59a2ec4, 0xad583eea42a14ac6],
    [0xa4502c14f429ded9, 0xdf26101ccbb35032, 0xaf3b78ad690a4374],
    [0x757cfb9913adc578, 0x87d037e96d215d8e, 0xb123f581d2ac258f],
    [0xfa6e051d6f8bc400, 0x3ecf14dc798a519b, 0xb311c412a9112489],
    [0x1d6f60ba893ba84d, 0x597d89b3754abe9f, 0xb504f333f9de6484],
    [0xf88abbe777df360e, 0x07165f0ddd541a59, 0xb6fd91e328d17791],
    [0xa5ab16cf451056ed, 0x1b879778566b65a1, 0xb8fbaf4762fb9ee9],
    [0x02f30d0bdcaa516d, 0x74d519d24593838c, 0xbaff5ab2133e45fb],
    [0x15b34bbcb0298f41, 0xa8811fb66d0faf7a, 0xbd08a39f580c36be],
    [0xa13fc7e6faf9c831, 0xe815d0abcbf0b850, 0xbf1799b67a731082],
    [0x6b2e5dd607a9969d, 0x7c457d59a50087b5, 0xc12c4cca66709456],
    [0x6b9f89b7dabbcb2b, 0x20ec856128b83a42, 0xc346ccda24976407],
    [0x6b0f939998251a37, 0x3e2ad0c964dd9f37, 0xc5672a115506dadd],
    [0x4da570a2c574a305, 0xc13a2e3976c0277e, 0xc78d74c8abb9b15c],
    [0x257ac0db1f419378, 0x80e1f92a0511697e, 0xc9b9bd866e2f27a2],
    [0xeb8a25b7b40c0426, 0xf4907c8f45ebf6dc, 0xcbec14fef2727c5c],
    [0x6f28610b8c36485a, 0xe235838f95f2c6ed, 0xce248c151f8480e3],
    [0x11546d3ea28976d6, 0xd6d45c6559a4d502, 0xd06333daef2b2594],
    [0x52029c0b81f7be58, 0x12248e57c3de4028, 0xd2a81d91f12ae45a],
    [0xb8e7a32e5783da5d, 0x5921deffa6262c5a, 0xd4f35aabcfedfa1f],
    [0x1d733af522058b17, 0x39a68bb9902d3fde, 0xd744fccad69d6af4],
    [0xc0edda4d891be43e, 0xfe873deca3e12bab, 0xd99d15c278afd7b5],
    [0x481e1ab725b12d56, 0x3d840d5a9e29aa64, 0xdbfbb797daf23755],
    [0x01438495eacdf257, 0xdd07a2d9e8466859, 0xde60f4825e0e9123],
    [0x224b251b33092002, 0x065895048dd333ca, 0xe0ccdeec2a94e111],
    [0xf358a8d368fceaeb, 0x09bfe90795980eec, 0xe33f8972be8a5a51],
    [0xaacd6065b6e9f6ad, 0x1e5e8f4a4edbb0ec, 0xe5b906e77c8348a8],
    [0xfe312f84fa665204, 0x791790d0ac70c7dd, 0xe8396a503c4bdc68],
    [0xc4faace043b7f91c, 0xd02d75b3706e54fa, 0xeac0c6e7dd24392e],
    [0x3787630a764ae4ca, 0x600d2db6a64bfb12, 0xed4f301ed9942b84],
    [0xd4a277eaddaa925d, 0x46561cf6948db912, 0xefe4b99bdcdaf5cb],
    [0x2cf0b49df0bd70e9, 0xe8980a9cc8f47a4b, 0xf281773c59ffb139],
    [0x6f510308677709f6, 0x7b9d0c7aed980fc3, 0xf5257d152486cc2c],
    [0xe914ffb4723793f2, 0xfe90d496d60fb6ea, 0xf7d0df730ad13bb8],
    [0x8006fe21a95d14dc, 0x7c25bb14315d7fcc, 0xfa83b2db722a033a],
    [0x061b7bb285a60792, 0x853f3a5931e0ee03, 0xfd3e0c0cf486c174],
];

// Nearest 192-bit reciprocals of integer polynomial denominators.
// The remainder after each limb stays below d, so the dividend fits u128.
const fn reciprocal(d: u64) -> Work {
    let shift = 64 - (d - 1).leading_zeros();
    let mut r = 1u128 << (63 + shift);
    let mut m = [0; 3];
    let mut i = 3;
    while i > 0 {
        i -= 1;
        m[i] = (r / d as u128) as u64;
        r = (r % d as u128) << 64;
    }
    // A dyadic reciprocal is exact. Non-dyadic ones cannot be ties.
    if r >> 63 > d as u128 {
        m[0] += 1;
    }
    Work::positive(-(shift as i32), m)
}

const EXP_COEFF: [Work; 16] = {
    let mut c = [ONE; 16];
    let mut d = 1;
    let mut i = 1;
    while i < c.len() {
        d *= (i + 1) as u64;
        c[i] = reciprocal(d);
        i += 1;
    }
    c
};

fn ln_grid(k: i32) -> Work {
    let v = (int(k.unsigned_abs() as u64) * LN_2).scale(-6);
    if k < 0 { -v } else { v }
}

fn exp_series(x: Work, minus_one: bool) -> Work {
    let k = (x * INV_LN_2).scale(6).nearest_integer();
    let r = x - ln_grid(k);
    // |r| <= ln(2)/128. The relative tail for expm1 is bounded by
    // exp(2|r|) |r|^16 / 17! < 2^-168, including near-zero arguments.
    let mut p = EXP_COEFF[15];
    for &c in EXP_COEFF[..15].iter().rev() {
        p = c + r * p;
    }
    let delta = r * p;
    let factor = Work::positive(k.div_euclid(64), EXP2[k.rem_euclid(64) as usize]);
    if minus_one {
        (factor - ONE) + factor * delta
    } else {
        factor * (ONE + delta)
    }
}

fn exp_work(x: Work, minus_one: bool) -> Float {
    if x.e >= 14 && !x.zero() {
        if !x.negative {
            return Float::INFINITY;
        }
        return if minus_one { -Float::ONE } else { Float::ZERO };
    }
    exp_series(x, minus_one).finish()
}

pub(super) fn exp(x: Float, minus_one: bool) -> Float {
    if x.is_nan() {
        return x;
    }
    if x.is_infinite() {
        return if !x.negative {
            x
        } else if minus_one {
            -Float::ONE
        } else {
            Float::ZERO
        };
    }
    if x.zero() {
        return if minus_one { x } else { Float::ONE };
    }
    exp_work(Work::from(x), minus_one)
}

// For |t| <= tanh(ln(2)/128), the omitted tail relative to 2t is
// bounded by |t|^22 / (23 (1-t²)) < 2^-169.
fn twice_atanh(t: Work) -> Work {
    const COEFF: [Work; 11] = {
        let mut c = [ONE; 11];
        let mut i = 1;
        while i < c.len() {
            c[i] = reciprocal(2 * i as u64 + 1);
            i += 1;
        }
        c
    };
    let square = t * t;
    let mut p = COEFF[10];
    for &c in COEFF[..10].iter().rev() {
        p = c + square * p;
    }
    (t * p).scale(1)
}

fn logarithm(x: Work) -> Work {
    let m = x.scale(-x.e);
    // Select the lower grid point by its high limb. In the last cell use
    // 2 instead, so log just below 1 needs no subtractive reconstruction.
    let j = EXP2.partition_point(|c| c[2] <= m.m[2]) - 1;
    let (c, k) = if j == 63 {
        (ONE.scale(1), 64)
    } else {
        (Work::positive(0, EXP2[j]), j as i32)
    };
    ln_grid(64 * x.e + k) + twice_atanh((m - c) / (m + c))
}
pub(super) fn log(x: Float, plus_one: bool) -> Float {
    let pole = if plus_one { -Float::ONE } else { Float::ZERO };
    if x.is_nan() || x < pole {
        return Float::NAN;
    }
    if x == pole {
        return -Float::INFINITY;
    }
    if x.is_infinite() || plus_one && x.zero() {
        return x;
    }
    if !plus_one && x == Float::ONE {
        return Float::ZERO;
    }
    let v = Work::from(x);
    // Keep x directly when 1 + x could discard significant bits.
    if plus_one && x.exponent < -7 {
        twice_atanh(v / (int(2) + v)).finish()
    } else {
        logarithm(if plus_one { ONE + v } else { v }).finish()
    }
}

pub(super) fn pow(x: Float, y: Float) -> Float {
    if y.zero() || x == Float::ONE {
        return Float::ONE;
    }
    if x.is_nan() || y.is_nan() {
        return Float::NAN;
    }
    if y.is_infinite() {
        if x.abs() == Float::ONE {
            return Float::ONE;
        }
        return if (x.abs() > Float::ONE) != y.negative {
            Float::INFINITY
        } else {
            Float::ZERO
        };
    }
    let shift = 63 - y.exponent;
    let integer = shift <= 0 || shift < 64 && y.significand.trailing_zeros() >= shift as u32;
    let odd = integer && shift >= 0 && y.significand >> shift & 1 != 0;
    let negative = x.negative && odd;
    if x.zero() || x.is_infinite() {
        return if x.zero() == y.negative {
            Float::INFINITY
        } else {
            Float::ZERO
        }
        .signed(negative);
    }
    if x.negative && !integer {
        return Float::NAN;
    }
    if x.abs() == Float::ONE {
        return Float::ONE.signed(negative);
    }
    let base = Work::from(x.abs());
    let result = if integer && y.exponent <= 63 {
        let mut n = y.significand >> shift;
        let mut power = if y.negative { ONE / base } else { base };
        let mut result = ONE;
        while n != 0 {
            // Every remaining factor moves in the same direction.
            if power.e >= 16384 {
                return Float::INFINITY.signed(negative);
            }
            if power.e < -16446 {
                return Float::ZERO.signed(negative);
            }
            if n & 1 != 0 {
                result = result * power;
            }
            n >>= 1;
            power = power * power;
        }
        result.finish()
    } else {
        exp_work(Work::from(y) * logarithm(base), false)
    };
    result.signed(negative)
}

fn reduce(x: Float) -> (u64, Work) {
    if x <= Float::ONE.scalbn(-1) {
        return (0, Work::from(x));
    }
    // At e = -1 the binary point is just above all 265 product limbs.
    let mut digits = [0u64; 266];
    let mut carry = 0;
    for (word, digit) in digits.iter_mut().zip(TWO_OVER_PI.iter()) {
        let v = *digit as u128 * x.significand as u128 + carry;
        *word = v as u64;
        carry = v >> 64;
    }
    digits[264] = carry as u64;
    let point = 16896 + 63 - x.exponent;
    let up = window(&digits, point - 1) & 1 != 0;
    let quadrant = (window(&digits, point).wrapping_add(u64::from(up))) & 3;
    let (whole, partial) = (point as usize / 64, point % 64);
    if up {
        // Complement before normalization, even for a near-zero remainder.
        let mut carry = true;
        for d in &mut digits[..=whole] {
            (*d, carry) = (!*d).overflowing_add(carry as u64);
        }
    }
    digits[whole] &= (1 << partial) - 1;
    let fraction = Work::rounded(up, &digits[..=whole], -point);
    (quadrant, fraction * HALF_PI)
}
pub(super) fn trig(x: Float, cosine: bool) -> Float {
    if !x.is_finite() {
        return Float::NAN;
    }
    if x.zero() {
        return if cosine { Float::ONE } else { x };
    }
    let (q, r) = reduce(x.abs());
    let phase = (q + u64::from(cosine)) & 3;
    let sine = phase & 1 == 0;
    let square = r * r;
    // Through degree 33 for sine, 32 for cosine. The first omitted
    // term bounds the alternating tail by (pi/4)^34 / 34! < 2^-139.
    let mut p = ONE;
    for j in (1..=16).rev() {
        let n = 2 * j + u64::from(sine);
        p = ONE - square * p / int(n * (n - 1));
    }
    let v = if sine { r * p } else { p };
    if (phase >= 2) != (x.negative && !cosine) {
        -v.finish()
    } else {
        v.finish()
    }
}

pub(super) fn hyperbolic(x: Float, cosine: bool) -> Float {
    if x.is_nan() {
        return x;
    }
    if x.zero() {
        return if cosine { Float::ONE } else { x };
    }
    if x.exponent >= 14 {
        return Float::INFINITY.signed(!cosine && x.negative);
    }
    let t = exp_series(Work::from(x.abs()), true);
    let ratio = t / (ONE + t);
    if cosine {
        (ONE + (t * ratio).scale(-1)).finish()
    } else {
        (t + ratio).scale(-1).finish().signed(x.negative)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::jet::StateJet;
    use std::{hint::black_box, time::Instant};

    #[test]
    fn work_sum_and_product_match_general_rounding() {
        let mut seed = 47u64;
        let mut word = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            seed
        };
        let parts = |v: Work| (v.negative, v.e, v.m);
        for gap in [0, 1, 2, 31, 63, 64, 65, 127, 128, 191, 192, 193, 194] {
            for _ in 0..512 {
                let mut sample = |e| Work::positive(e, [word(), word(), word() | HIGH]);
                let (a, b) = (sample(0), sample(-gap));
                let (a, b) = if gap == 0 && cmp(&a.m, &b.m).is_lt() {
                    (b, a)
                } else {
                    (a, b)
                };
                for b in [b, -b] {
                    let x = shift::<4>(&a.m, -63);
                    let y = shift::<4>(&b.m, gap - 63);
                    let sum = Work::rounded(false, &combine(x, y, b.negative).0, -254);
                    assert_eq!(parts(a + b), parts(sum), "gap {gap}");
                    let p = Work::rounded(b.negative, &product(a.m, b.m), -gap - 382);
                    assert_eq!(parts(a * b), parts(p));
                }
            }
        }
    }

    #[test]
    fn work_quotient_matches_restoring_division() {
        fn check(a: Work, b: Work) {
            let mut r = a.m;
            let mut high = false;
            let mut q = [0; 4];
            for i in (1..=194).rev() {
                if high || !cmp(&r, &b.m).is_lt() {
                    r = combine(r, b.m, true).0;
                    q[i / 64] |= 1 << (i % 64);
                }
                (r, high) = combine(r, r, false);
            }
            q[0] |= u64::from(high || r != [0; 3]);
            let expected = Work::rounded(a.negative != b.negative, &q, a.e - b.e - 194);
            let actual = a / b;
            assert_eq!(
                (actual.negative, actual.e, actual.m),
                (expected.negative, expected.e, expected.m),
                "{:?} / {:?}",
                a.m,
                b.m
            );
        }
        let edges = [
            ONE,
            int(3),
            Work::positive(0, [1, 0, HIGH]),
            Work::positive(0, [0, u64::MAX, HIGH]),
            Work::positive(0, [u64::MAX; 3]),
        ];
        for a in edges {
            for b in edges {
                check(a, b);
            }
        }
        let mut seed = 1u64;
        let mut word = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            seed
        };
        for j in 1..=4096 {
            let mut sample = || Work::positive(0, [word(), word(), word() | HIGH]);
            let a = sample();
            check(-a, sample());
            check(a, int(j));
        }
    }

    // cargo test --release -p epcsaft-core --lib arithmetic_timings -- --ignored --nocapture
    #[test]
    #[ignore = "manual microbenchmark"]
    fn arithmetic_timings() {
        fn measure<T>(label: &str, n: u32, mut op: impl FnMut() -> T) {
            let mut samples: [f64; 7] = core::array::from_fn(|_| {
                let start = Instant::now();
                for _ in 0..n {
                    black_box(op());
                }
                start.elapsed().as_secs_f64() * 1e9 / f64::from(n)
            });
            samples.sort_by(f64::total_cmp);
            println!("{label} {:.2} ns/op", samples[3]);
        }
        fn jet<const N: usize>() {
            let a = StateJet::<f64, N>::from_lanes(core::array::from_fn(|i| i as f64 + 0.3));
            let b = StateJet::<f64, N>::from_lanes(core::array::from_fn(|i| i as f64 + 1.7));
            measure(&format!("StateJet<{N}>::mul"), 200_000, || {
                *black_box(&a) * *black_box(&b)
            });
            measure(&format!("StateJet<{N}>::exp"), 200_000, || {
                black_box(&a).exp()
            });
            measure(&format!("StateJet<{N}>::log"), 200_000, || {
                black_box(&a).log()
            });
            let mut sum = a;
            measure(&format!("StateJet<{N}>::add_assign"), 200_000, || {
                *black_box(&mut sum) += *black_box(&b);
            });
            measure(&format!("StateJet<{N}>::div"), 200_000, || {
                *black_box(&a) / *black_box(&b)
            });
        }
        let x = Float::from_f64(0.375);
        let y = Float::from_f64(1.7);
        measure("WiderFloat::add", 500_000, || black_box(x) + black_box(y));
        measure("WiderFloat::mul", 500_000, || black_box(x) * black_box(y));
        measure("Work::add", 200_000, || {
            black_box(LN_2) + black_box(HALF_PI)
        });
        measure("Work::mul", 200_000, || {
            black_box(LN_2) * black_box(HALF_PI)
        });
        measure("WiderFloat::div", 200_000, || black_box(x) / black_box(y));
        measure("Work::div", 20_000, || black_box(LN_2) / black_box(HALF_PI));
        measure("exp", 1000, || black_box(x).exp());
        measure("log", 1000, || black_box(x).log());
        measure("log1p", 1000, || black_box(x).log1p());
        measure("pow", 1000, || black_box(x).pow(black_box(y)));
        jet::<36>();
        jet::<66>();
    }
}
