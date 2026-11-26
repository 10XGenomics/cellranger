//! Constants used for ShardIO operations in align_and_count and barcode_sort.

/// Send buffer size for alignment/barcode sorting.
pub const ALN_BC_SEND_BUFFER_SZ: usize = 256;

/// Item buffer size for alignment/barcode sorting.
pub const ALN_BC_ITEM_BUFFER_SZ: usize = 1_048_576;

/// Disk chunk size for alignment/barcode sorting.
pub const ALN_BC_DISK_CHUNK_SZ: usize = 8_192;

/// Bytes in a gibibyte.
pub const ALN_BC_GIB: f64 = 1_073_741_824.0;

/// BAM buffer size.
pub const ALN_BAM_BUFFER_SZ: usize = 500_000;
