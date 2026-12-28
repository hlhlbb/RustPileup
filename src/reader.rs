//! Borrow HDF5 handles only while the Python caller holds h5py's global lock.
use std::{ffi::c_void, slice};
type Read = unsafe extern "C" fn(i64, i64, i64, i64, i64, *mut c_void) -> i32;

// The caller selects matching 1-D file and memory spaces for both datasets.
// Map each row boundary to the number of retained pixels preceding it.
fn compact(
    cols: &[i64],
    vals: &[f64],
    lo: i64,
    hi: i64,
    boundaries: &mut [i64],
    indices: &mut [i32],
    data: &mut [f64],
) -> usize {
    let (mut row, mut used) = (0, 0);
    for (k, &col) in cols.iter().enumerate() {
        while row < boundaries.len() && boundaries[row] == k as i64 {
            boundaries[row] = used as i64;
            row += 1;
        }
        if (lo..hi).contains(&col) {
            indices[used] = (col - lo) as i32;
            data[used] = vals[k];
            used += 1;
        }
    }
    boundaries[row..].fill(used as i64);
    used
}

/// # Safety
/// read must be H5Dread from the library owning all IDs. mem is a contiguous
/// selection of len elements, types are native i64/f64. Output buffers must be
/// disjoint, writable and sized for n_boundaries, len and len respectively.
#[no_mangle]
pub unsafe extern "C" fn read_cis_batch(
    read: Read,
    col_id: i64,
    val_id: i64,
    int_type: i64,
    float_type: i64,
    mem: i64,
    file: i64,
    lo: i64,
    hi: i64,
    len: usize,
    n_boundaries: usize,
    bounds: *mut i64,
    ix: *mut i32,
    out: *mut f64,
) -> i64 {
    if len > 262144
        || lo < 0
        || hi <= lo
        || hi - lo > i32::MAX as i64
        || bounds.is_null()
        || ix.is_null()
        || out.is_null()
    {
        return -1;
    }
    let mut cols = vec![0i64; len];
    let mut vals = vec![0f64; len];
    if read(col_id, int_type, mem, file, 0, cols.as_mut_ptr().cast()) < 0
        || read(val_id, float_type, mem, file, 0, vals.as_mut_ptr().cast()) < 0
    {
        return -2;
    }
    compact(
        &cols,
        &vals,
        lo,
        hi,
        slice::from_raw_parts_mut(bounds, n_boundaries),
        slice::from_raw_parts_mut(ix, len),
        slice::from_raw_parts_mut(out, len),
    ) as i64
}

#[test]
fn split_and_empty_rows() {
    let mut bounds = [0, 0, 2, 4, 4];
    let mut ix = [0; 4];
    let mut data = [0.; 4];
    assert_eq!(
        compact(
            &[5, 9, 6, 8],
            &[1., 2., 0., 4.],
            5,
            8,
            &mut bounds,
            &mut ix,
            &mut data
        ),
        2
    );
    assert_eq!(bounds, [0, 0, 1, 2, 2]);
    assert_eq!(&ix[..2], &[0, 1]);
    assert_eq!(&data[..2], &[1., 0.]);
}
