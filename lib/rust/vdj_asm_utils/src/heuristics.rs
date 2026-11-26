//! Control over the algorithm.

/// Switches controlling the assembly algorithm
pub struct Heuristics {
    /// Do denovo assembly?
    pub free: bool,
    /// Trim after primers?
    pub prim_trim: bool,
    /// Call a contig productive without requiring the start of V?
    pub allow_partial_v: bool,
}

impl Heuristics {
    /// Create a new `Heuristics` with the default settings
    pub fn new() -> Heuristics {
        Heuristics {
            free: false,
            prim_trim: true,
            allow_partial_v: false,
        }
    }
}

impl Default for Heuristics {
    fn default() -> Self {
        Self::new()
    }
}
