//! A minimal, safe wrapper around CPython's buffer protocol.
//!
//! PyO3 ships a `pyo3::buffer::PyBuffer<T>` type, but it is only compiled
//! when the crate is *not* built against the limited API.  The Python
//! bindings are built as `abi3-py38` wheels, so `pyo3::buffer` and the
//! `pyo3::ffi` buffer declarations are both compiled out.
//!
//! This module therefore declares the two CPython entry points it needs
//! itself.  `PyObject_GetBuffer` and `PyBuffer_Release` have been exported
//! by every CPython build since 2.6, so the symbols resolve at load time
//! exactly like the rest of the CPython API that PyO3 already calls.
//!
//! The wrapper is deliberately small:
//!
//! * it requests a **writable** buffer and refuses read-only ones,
//! * it refuses any element type other than `float64`,
//! * it refuses non-contiguous or multi-dimensional buffers,
//! * it releases the buffer in `Drop`, so a Python exception can never leak
//!   the view.
//!
//! # Core change needed
//!
//! Building the crate with `abi3-py311` (or without `abi3` at all) makes
//! `pyo3::buffer::PyBuffer<f64>` available and lets this module be replaced
//! by the upstream type.  That change belongs to `crates/python/Cargo.toml`,
//! which is owned by the packaging work stream.

use std::ffi::{c_char, c_int, c_void};

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// CPython's `Py_buffer` view structure.
///
/// Layout-compatible with `CPython/Include/object.h`; the fields are the
/// ones the buffer protocol documents.
#[repr(C)]
struct CPyBuffer {
    buf: *mut c_void,
    obj: *mut c_void,
    len: isize,
    itemsize: isize,
    readonly: c_int,
    ndim: c_int,
    format: *mut c_char,
    shape: *mut isize,
    strides: *mut isize,
    suboffsets: *mut isize,
    internal: *mut c_void,
}

/// `PyBUF_WRITABLE`: the exporter must provide a writable buffer.
const PYBUF_WRITABLE: c_int = 0x0001;
/// `PyBUF_FORMAT`: the view must carry the element format string.
const PYBUF_FORMAT: c_int = 0x0004;
/// `PyBUF_ND`: the view must carry `ndim` and `shape`.
const PYBUF_ND: c_int = 0x0008;
/// `PyBUF_STRIDES`: the view must carry `strides` (implies `PyBUF_ND`).
const PYBUF_STRIDES: c_int = 0x0018;

extern "C" {
    /// Request a buffer view of `obj`.
    ///
    /// Returns 0 on success and -1 with a Python exception set on failure.
    fn PyObject_GetBuffer(
        obj: *mut pyo3::ffi::PyObject,
        view: *mut CPyBuffer,
        flags: c_int,
    ) -> c_int;

    /// Release a buffer view previously obtained with `PyObject_GetBuffer`.
    fn PyBuffer_Release(view: *mut CPyBuffer);
}

/// A borrowed, writable, contiguous `float64` buffer.
pub(crate) struct F64Buffer {
    view: Option<CPyBuffer>,
    len: usize,
}

impl F64Buffer {
    /// Borrow `obj` as a writable, contiguous `float64` buffer.
    pub(crate) fn writable_f64(obj: &Bound<'_, PyAny>) -> PyResult<Self> {
        // SAFETY: `PyObject_GetBuffer` fills every field of the view on
        // success.  `MaybeUninit` avoids initialising a struct that holds
        // raw pointers.
        let mut view = unsafe {
            let mut uninit = std::mem::MaybeUninit::<CPyBuffer>::uninit();
            let ptr = uninit.as_mut_ptr();
            let flags = PYBUF_WRITABLE | PYBUF_FORMAT;
            if PyObject_GetBuffer(obj.as_ptr(), ptr, flags) != 0 {
                // A read-only, non-contiguous or otherwise incompatible
                // exporter raises BufferError; the public contract calls
                // this caller input, so surface a ValueError with the
                // original diagnostic instead of leaking an unexpected
                // Python exception type.
                return Err(PyValueError::new_err(PyErr::fetch(obj.py()).to_string()));
            }
            uninit.assume_init()
        };
        let itemsize = view.itemsize as usize;
        let len = (view.len as usize).checked_div(itemsize).unwrap_or(0);
        let format = if view.format.is_null() {
            String::new()
        } else {
            // SAFETY: `view.format` is a NUL-terminated string owned by the
            // exporter, valid until the view is released.
            unsafe { std::ffi::CStr::from_ptr(view.format) }
                .to_string_lossy()
                .trim_end_matches('\0')
                .to_string()
        };
        // Without `PyBUF_STRIDES` the exporter must hand out a C-contiguous
        // buffer, and without `PyBUF_ND` the view is one-dimensional.
        let layout_ok = view.ndim <= 1 && itemsize == 8 && format == "d";
        if !layout_ok {
            // SAFETY: the view was filled by `PyObject_GetBuffer` and has not
            // been released yet.
            unsafe {
                PyBuffer_Release(&mut view);
            }
            return Err(PyValueError::new_err(format!(
                "Invalid buffer: expected a writable, contiguous float64 (64-bit) array, \
                 got format '{format}' with {len} element(s)."
            )));
        }
        Ok(Self {
            view: Some(view),
            len,
        })
    }

    /// Number of `f64` elements in the buffer.
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    /// The buffer contents as a mutable slice.
    pub(crate) fn as_mut_slice(&mut self) -> &mut [f64] {
        let ptr = self
            .view
            .as_ref()
            .expect("the view is released only in Drop")
            .buf as *mut f64;
        // SAFETY: the buffer is writable, contiguous and `len` elements long.
        unsafe { std::slice::from_raw_parts_mut(ptr, self.len) }
    }
}

impl Drop for F64Buffer {
    fn drop(&mut self) {
        if let Some(mut view) = self.view.take() {
            // SAFETY: `view` was filled by `PyObject_GetBuffer` and has not
            // been released yet.
            unsafe {
                PyBuffer_Release(&mut view);
            }
        }
    }
}

/// Outcome of attempting to borrow a read-only `float64` buffer.
pub(crate) enum ReadBufferAttempt {
    /// Object does not support the buffer protocol (e.g. a Python `list`).
    NotABuffer,
    /// Object supports the buffer protocol and was borrowed zero-copy.
    Borrowed(F64ReadBuffer),
}

/// A borrowed, read-only, C-contiguous `float64` buffer in 1D `(3N,)` or 2D `(N, 3)` layout.
pub(crate) struct F64ReadBuffer {
    view: Option<CPyBuffer>,
    len: usize,
}

impl F64ReadBuffer {
    /// Try borrowing `obj` as a C-contiguous `float64` buffer (`(3N,)` or `(N, 3)`).
    pub(crate) fn try_read_f64(obj: &Bound<'_, PyAny>) -> PyResult<ReadBufferAttempt> {
        let view = unsafe {
            let mut uninit = std::mem::MaybeUninit::<CPyBuffer>::uninit();
            let ptr = uninit.as_mut_ptr();
            let flags = PYBUF_FORMAT | PYBUF_STRIDES;
            if PyObject_GetBuffer(obj.as_ptr(), ptr, flags) != 0 {
                // Clear the Python BufferError/TypeError and let callers fall back
                // to sequence extraction for lists/tuples.
                let _ = PyErr::fetch(obj.py());
                return Ok(ReadBufferAttempt::NotABuffer);
            }
            uninit.assume_init()
        };

        let itemsize = view.itemsize as usize;
        let format = if view.format.is_null() {
            String::new()
        } else {
            unsafe { std::ffi::CStr::from_ptr(view.format) }
                .to_string_lossy()
                .trim_end_matches('\0')
                .to_string()
        };

        let release_err = |mut v: CPyBuffer, msg: String| -> PyErr {
            unsafe {
                PyBuffer_Release(&mut v);
            }
            PyValueError::new_err(msg)
        };

        if itemsize != 8 || format != "d" {
            return Err(release_err(
                view,
                format!(
                    "Invalid array dtype: expected float64 (format 'd', itemsize 8), got format '{format}' (itemsize {itemsize})."
                ),
            ));
        }

        let ndim = view.ndim;
        if ndim != 1 && ndim != 2 {
            return Err(release_err(
                view,
                format!(
                    "Invalid coordinate array rank: expected 1D (3N,) or 2D (N, 3), got {ndim}D."
                ),
            ));
        }

        let shape = unsafe { std::slice::from_raw_parts(view.shape, ndim as usize) };
        let strides = unsafe { std::slice::from_raw_parts(view.strides, ndim as usize) };
        let _ = PYBUF_ND;

        let c_contiguous = match ndim {
            1 => shape[0] == 0 || strides[0] == 8,
            2 => {
                if shape[1] != 3 {
                    return Err(release_err(
                        view,
                        format!(
                            "Invalid 2D coordinate array shape ({}, {}): expected (N, 3).",
                            shape[0], shape[1]
                        ),
                    ));
                }
                shape[0] == 0 || (strides[1] == 8 && strides[0] == 24)
            }
            _ => unreachable!(),
        };

        if !c_contiguous {
            return Err(release_err(
                view,
                "Invalid coordinate array layout: expected a C-contiguous float64 array (use np.ascontiguousarray(..., dtype=np.float64)).".to_string(),
            ));
        }

        let len = match ndim {
            1 => usize::try_from(shape[0]).unwrap_or(0),
            2 => usize::try_from(shape[0]).unwrap_or(0) * 3,
            _ => 0,
        };

        Ok(ReadBufferAttempt::Borrowed(Self {
            view: Some(view),
            len,
        }))
    }

    /// The borrowed buffer contents as an immutable `f64` slice.
    pub(crate) fn as_slice(&self) -> &[f64] {
        if self.len == 0 {
            return &[];
        }
        let ptr = self
            .view
            .as_ref()
            .expect("the view is released only in Drop")
            .buf as *const f64;
        // SAFETY: validated C-contiguous float64 buffer of `self.len` elements.
        unsafe { std::slice::from_raw_parts(ptr, self.len) }
    }
}

impl Drop for F64ReadBuffer {
    fn drop(&mut self) {
        if let Some(mut view) = self.view.take() {
            unsafe {
                PyBuffer_Release(&mut view);
            }
        }
    }
}
