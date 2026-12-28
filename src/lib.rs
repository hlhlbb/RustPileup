//! Serial sparse pileup over a full CSR matrix, with per-bin masks and O/E.
mod reader;
use std::slice;
#[no_mangle]
pub unsafe extern "C" fn pileup_csr(
    ptr: *const i64,
    idx: *const i32,
    val: *const f64,
    pairs: *const i64,
    weights: *const f64,
    expected: *const f64,
    n: usize,
    nnz: usize,
    np: usize,
    half: usize,
    use_expected: usize,
    min_diag: i64,
    sums: *mut f64,
    counts: *mut u64,
) -> i32 {
    if [
        ptr.cast::<u8>(),
        idx.cast(),
        val.cast(),
        pairs.cast(),
        weights.cast(),
        expected.cast(),
        sums.cast(),
        counts.cast(),
    ]
    .iter()
    .any(|p| p.is_null())
    {
        return 1;
    }
    let Some(w) = half.checked_mul(2).and_then(|x| x.checked_add(1)) else {
        return 1;
    };
    let Some(size) = w.checked_mul(w) else {
        return 1;
    };
    let p = slice::from_raw_parts(ptr, n + 1);
    let ix = slice::from_raw_parts(idx, nnz);
    let v = slice::from_raw_parts(val, nnz);
    let ps = slice::from_raw_parts(pairs, np * 2);
    let weights = slice::from_raw_parts(weights, n);
    let exp = slice::from_raw_parts(expected, n);
    let out = slice::from_raw_parts_mut(sums, size);
    let ct = slice::from_raw_parts_mut(counts, size);
    if p[0] != 0
        || p[n] != nnz as i64
        || p.windows(2).any(|x| x[0] > x[1] || x[0] < 0)
        || ix.iter().any(|&x| x < 0 || x as usize >= n)
    {
        return 2;
    }
    for r in 0..n {
        if ix[p[r] as usize..p[r + 1] as usize]
            .windows(2)
            .any(|x| x[0] >= x[1])
        {
            return 2;
        }
    }
    out.fill(0.);
    ct.fill(0);
    for pair in ps.chunks_exact(2) {
        if pair[0] < 0 || pair[1] < 0 || pair[0] >= n as i64 || pair[1] >= n as i64 {
            return 3;
        }
        let start = pair[1] - half as i64;
        let end = (start + w as i64).min(n as i64);
        for i in 0..w {
            let row = pair[0] + i as i64 - half as i64;
            if row < 0 || row >= n as i64 {
                continue;
            }
            let r = row as usize;
            if !weights[r].is_finite() {
                continue;
            }
            let lo = start.max(0).max(row.saturating_add(min_diag));
            if lo >= end {
                continue;
            }
            let a = p[r] as usize;
            let b = p[r + 1] as usize;
            let mut k = a + ix[a..b].partition_point(|&col| col < lo as i32);
            for col in lo..end {
                let c = col as usize;
                let x = if k < b && ix[k] as usize == c {
                    k += 1;
                    v[k - 1]
                } else {
                    0.0
                };
                let e = if use_expected != 0 {
                    exp[r.abs_diff(c)]
                } else {
                    1.0
                };
                if !e.is_finite() || e <= 0.0 {
                    continue;
                }
                let value = x * weights[r] * weights[c] / e;
                let pos = i * w + (col - start) as usize;
                if value.is_finite() {
                    out[pos] += value;
                    ct[pos] += 1
                }
            }
        }
    }
    0
}
