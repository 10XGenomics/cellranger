//! slide_design
#![deny(missing_docs)]

#[cfg(feature = "tenx_internal")]
mod internal;
#[cfg(feature = "tenx_source_available")]
mod stubs;

#[cfg(feature = "tenx_internal")]
pub use self::internal::*;
#[cfg(feature = "tenx_source_available")]
pub use self::stubs::*;
