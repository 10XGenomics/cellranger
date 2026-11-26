//! Logging options.

/// Switches controlling what is logged during assembly
#[derive(Default)]
pub struct LogOpts {
    /// Print UMIs
    pub print_umi: bool,
    /// Show read support for each graph edge
    pub show_supp: bool,
    /// Print sequence for each graph edge
    pub print_seq_edges: bool,
    /// Don't show rejected contigs
    pub nreject: bool,
    /// Don't show good contigs
    pub ngood: bool,
    /// Print reads for each UMI
    pub umi_seq: bool,
    /// Log details about surviving UMIs
    pub survive: bool,
    /// Show visual align of V+J ref to contig
    pub vis: bool,
    /// Print JSON annotations for each contig
    pub json: bool,
    /// Print edges in strong paths
    pub strong_edges: bool,
    /// Don't print UMI counts
    pub nucounts: bool,
    /// Trace the given DNA sequence through the graph
    pub trace_seq: String,
    /// Trace all UMIs through the graph
    pub trace_umis: bool,
    /// Print strong paths
    pub print_strong: bool,
    /// Print paths for contigs
    pub paths: bool,
}
