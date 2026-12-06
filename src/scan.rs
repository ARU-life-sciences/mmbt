//! Finding tabs and newlines 64 bytes at a time: one bit per byte, so a
//! parser walks separators with `trailing_zeros` instead of calling a
//! search per field. SSE2 on x86_64 (always there), SWAR elsewhere.

/// Bit `i` is set in `.0` where `block[i]` is a tab and in `.1` where it
/// is a newline. `block` may be shorter than 64 bytes (the end of a text).
#[inline(always)]
pub fn tab_nl_masks(block: &[u8]) -> (u64, u64) {
    match <&[u8; 64]>::try_from(block) {
        Ok(b) => masks64(b),
        Err(_) => {
            let mut b = [0u8; 64];
            b[..block.len()].copy_from_slice(block);
            masks64(&b)
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn masks64(b: &[u8; 64]) -> (u64, u64) {
    use std::arch::x86_64::*;
    let (mut tm, mut nm) = (0u64, 0u64);
    // Safety: SSE2 is part of the x86_64 baseline; the loads read 16 bytes
    // at offsets 0, 16, 32 and 48 of a 64-byte array
    unsafe {
        let tab = _mm_set1_epi8(b'\t' as i8);
        let nl = _mm_set1_epi8(b'\n' as i8);
        for i in 0..4 {
            let v = _mm_loadu_si128(b.as_ptr().add(16 * i) as *const __m128i);
            tm |= (_mm_movemask_epi8(_mm_cmpeq_epi8(v, tab)) as u32 as u64) << (16 * i);
            nm |= (_mm_movemask_epi8(_mm_cmpeq_epi8(v, nl)) as u32 as u64) << (16 * i);
        }
    }
    (tm, nm)
}

#[cfg(not(target_arch = "x86_64"))]
#[inline(always)]
fn masks64(b: &[u8; 64]) -> (u64, u64) {
    swar_masks64(b)
}

/// The portable version (also tested on x86_64 against SSE2).
#[allow(dead_code)]
#[inline(always)]
fn swar_masks64(b: &[u8; 64]) -> (u64, u64) {
    let (mut tm, mut nm) = (0u64, 0u64);
    for (i, w) in b.as_chunks::<8>().0.iter().enumerate() {
        let x = u64::from_le_bytes(*w);
        tm |= eq_bits(x, 0x0909_0909_0909_0909) << (8 * i);
        nm |= eq_bits(x, 0x0a0a_0a0a_0a0a_0a0a) << (8 * i);
    }
    (tm, nm)
}

/// One bit per byte of `x` equal to the byte repeated in `pat`, byte 0
/// in bit 0. Exact: the per-byte add can't carry into the next byte.
#[allow(dead_code)]
#[inline(always)]
fn eq_bits(x: u64, pat: u64) -> u64 {
    const LO7: u64 = 0x7f7f_7f7f_7f7f_7f7f;
    let t = x ^ pat;
    let y = ((t & LO7).wrapping_add(LO7)) | t;
    let hi = !y & 0x8080_8080_8080_8080;
    // gather the eight flags (bits 7, 15, ..., 63) into the top byte
    (hi >> 7).wrapping_mul(0x0102_0408_1020_4080) >> 56
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive(b: &[u8]) -> (u64, u64) {
        let (mut t, mut n) = (0, 0);
        for (i, &c) in b.iter().enumerate() {
            t |= ((c == b'\t') as u64) << i;
            n |= ((c == b'\n') as u64) << i;
        }
        (t, n)
    }

    #[test]
    fn masks_match_naive() {
        let mut z = 1u64;
        for case in 0..20_000 {
            let len = case % 65;
            let b: Vec<u8> = (0..len)
                .map(|_| {
                    z ^= z << 13;
                    z ^= z >> 7;
                    z ^= z << 17;
                    // separators, their neighbours, and anything
                    [b'\t', b'\n', 8, 10, 11, 9 + 128, 10 + 128, (z >> 32) as u8][(z % 8) as usize]
                })
                .collect();
            assert_eq!(tab_nl_masks(&b), naive(&b), "{b:?}");
            let mut full = [0u8; 64];
            full[..len].copy_from_slice(&b);
            assert_eq!(swar_masks64(&full), naive(&full), "{b:?}");
        }
    }
}
