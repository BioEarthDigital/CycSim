use std::ffi::{c_char, c_int};

unsafe extern "C" {
    fn cycsim_edlib_align_path(
        ref_seq: *const c_char,
        ref_len: c_int,
        read_seq: *const c_char,
        read_len: c_int,
        path: *mut u8,
        path_capacity: c_int,
    ) -> c_int;
}

pub(crate) fn align_path(ref_seq: &[u8], read_seq: &[u8]) -> Option<Vec<u8>> {
    if ref_seq.is_empty() || read_seq.is_empty() {
        return None;
    }

    let ref_len = c_int::try_from(ref_seq.len()).ok()?;
    let read_len = c_int::try_from(read_seq.len()).ok()?;
    let capacity = ref_len.checked_add(read_len)?;
    let mut path = Vec::<u8>::with_capacity(capacity as usize);

    // SAFETY: Both input slices and the output buffer cover the supplied lengths.
    let length = unsafe {
        cycsim_edlib_align_path(
            ref_seq.as_ptr().cast(),
            ref_len,
            read_seq.as_ptr().cast(),
            read_len,
            path.as_mut_ptr(),
            capacity,
        )
    };

    if length == 0 {
        return None;
    }

    // SAFETY: The bridge returns the number of bytes it initialized.
    unsafe { path.set_len(length as usize) };
    Some(path)
}
