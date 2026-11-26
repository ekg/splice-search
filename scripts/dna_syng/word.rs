pub const K: usize = 31;
pub const MASK: u64 = (1u64 << (2 * K)) - 1;
#[inline]
pub fn base(x: u8) -> Option<u64> {
    match x.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}
#[allow(dead_code)]
pub fn whole(s: &[u8]) -> Option<(u64, bool)> {
    if s.len() != K {
        return None;
    }
    let (mut f, mut r) = (0, 0);
    for &x in s {
        let b = base(x)?;
        f = ((f << 2) | b) & MASK;
        r = (r >> 2) | ((3 - b) << (2 * (K - 1)));
    }
    Some((f.min(r), r < f))
}
#[inline]
pub fn hash(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}
