//! Fixed-point dot products for the scaled Taylor proof. Inputs are the
//! initialized coefficients of two contiguous C++ polynomials. No allocation.
#![no_std]
use core::ffi::c_void;

#[repr(C, align(16))]
#[derive(Clone, Copy)]
struct Words<const L: usize>([u64; L]);

#[repr(C)]
#[derive(Clone, Copy)]
struct Ball<const L: usize> {
    words: Words<L>,
    radius: f64,
    magnitude: f64,
}

#[inline(always)]
fn accumulate<const L: usize>(sum: &mut [i128; 7], a: &[u64; L], b: &[u64; L]) {
    for i in 0..L {
        for j in 0..L {
            let d = i + j;
            if d < L - 2 {
                continue;
            }
            if d == L - 2 {
                sum[0] += (((a[i] as u128) * (b[j] as u128)) >> 101) as i128;
                continue;
            }
            let left = if i + 1 == L {
                a[i] as i64 as i128
            } else {
                a[i] as i128
            };
            let right = if j + 1 == L {
                b[j] as i64 as i128
            } else {
                b[j] as i128
            };
            // Unsigned products can set bit 127. Extract their high part
            // with a logical shift; use an arithmetic shift for signed terms.
            let v = left.wrapping_mul(right);
            let signed = i + 1 == L || j + 1 == L;
            if d == L - 1 {
                sum[0] += if signed {
                    v >> 37
                } else {
                    ((v as u128) >> 37) as i128
                };
            } else {
                let k = d - L + 1;
                sum[k] += v as u64 as i128;
                sum[k + 1] += if signed {
                    v >> 64
                } else {
                    ((v as u128) >> 64) as i128
                };
            }
        }
    }
}
#[inline(always)]
fn scale<const L: usize>(x: &mut Ball<L>, w: u64) -> bool {
    if !(x.magnitude * (w as f64) < 8388608.0) {
        return false;
    }
    let mut carry = 0u128;
    for a in &mut x.words.0 {
        let q = (*a as u128) * (w as u128) + carry;
        *a = q as u64;
        carry = q >> 64;
    }
    for number in [&mut x.radius, &mut x.magnitude] {
        let t = *number * (w as f64);
        if !(t >= 0.0 && t < 1e180) {
            return false;
        }
        *number = t * 1.0000000001 + 1e-260;
    }
    true
}

#[inline(always)]
unsafe fn compute<const L: usize, const WEIGHTED: bool>(
    a: *const c_void,
    b: *const c_void,
    out: *mut c_void,
    k: usize,
    weight: usize,
) -> bool {
    let a = a.cast::<Ball<L>>();
    let b = b.cast::<Ball<L>>();
    // SAFETY: the caller supplies valid, aligned initialized elements 0..=k
    // (1..=k for the weighted left side) and an initialized accumulator.
    let dst = unsafe { &mut *out.cast::<Ball<L>>() };
    let mut s = [0i128; 7];
    let er = (L * L) as f64 * f64::from_bits(((1023 + 27 - 64 * L) as u64) << 52);
    let start = if WEIGHTED { 1 } else { 0 };
    let mut r = dst.radius;
    let mut m = dst.magnitude;
    for j in start..=k {
        let mut x = unsafe { *a.add(j) };
        let y = unsafe { &*b.add(k - j) };
        if WEIGHTED && !scale(&mut x, (2 * k + weight * j) as u64) {
            return false;
        }
        accumulate(&mut s, &x.words.0, &y.words.0);
        r += x.magnitude * y.radius + y.magnitude * x.radius + x.radius * y.radius + er;
        m += x.magnitude * y.magnitude + er;
    }
    let mut carry = s[0];
    for i in 0..L {
        let value = carry + (dst.words.0[i] as i128) + (s[i + 1] << 27);
        dst.words.0[i] = value as u64;
        carry = value >> 64;
    }
    dst.radius = r;
    dst.magnitude = m;
    true
}

// SAFETY: called only by the checked fixed-point bridge with disjoint
// destination and input arrays, native little-endian limbs and f64 metadata.
#[no_mangle]
pub unsafe extern "C" fn trisolaris_dot(
    l: usize,
    a: *const c_void,
    b: *const c_void,
    out: *mut c_void,
    k: usize,
    w: usize,
) -> bool {
    if k >= 110 || (w != 0 && w != 1 && w != 3) {
        return false;
    }
    macro_rules! go {
        ($len:expr) => {
            if w == 0 {
                unsafe { compute::<$len, false>(a, b, out, k, w) }
            } else {
                unsafe { compute::<$len, true>(a, b, out, k, w) }
            }
        };
    }
    match l {
        2 => go!(2),
        3 => go!(3),
        4 => go!(4),
        5 => go!(5),
        6 => go!(6),
        _ => false,
    }
}
