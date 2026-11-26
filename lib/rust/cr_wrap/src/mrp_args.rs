use clap::Parser;
use clap::builder::NonEmptyStringValueParser;

/// Martian parameters
#[derive(Parser, Debug, Clone)]
pub struct MrpArgs {
    /// Job manager to use. Valid options: local (default), sge,
    /// lsf, slurm or path to a .template file. Search for help on "Cluster Mode"
    /// at support.10xgenomics.com for more details on configuring
    /// the pipeline to use a compute cluster.
    #[clap(
        long,
        value_name = "MODE",
        value_parser = NonEmptyStringValueParser::new(),
    )]
    jobmode: Option<String>,

    /// Set max cores the pipeline may request at one time. Only
    /// applies to local jobs.
    #[clap(long, value_name = "NUM")]
    localcores: Option<usize>,

    /// Set max GB the pipeline may request at one time. Only
    /// applies to local jobs.
    #[clap(long, value_name = "NUM")]
    localmem: Option<usize>,

    /// Set max virtual address space in GB for the pipeline.
    /// Only applies to local jobs.
    #[clap(long, value_name = "NUM")]
    localvmem: Option<usize>,

    /// Reserve enough threads for each job to ensure enough
    /// memory will be available, assuming each core on your
    /// cluster has at least this much memory available. Only
    /// applies to cluster jobmodes.
    #[clap(long, value_name = "NUM")]
    mempercore: Option<usize>,

    /// Set max jobs submitted to cluster at one time. Only
    /// applies to cluster jobmodes.
    #[clap(long, value_name = "NUM")]
    maxjobs: Option<usize>,

    /// Set delay between submitting jobs to cluster, in ms.
    /// Only applies to cluster jobmodes.
    #[clap(long, value_name = "NUM")]
    jobinterval: Option<usize>,

    /// The path to a JSON file that specifies stage-level
    /// overrides for cores and memory. Finer-grained
    /// than --localcores, --mempercore and --localmem.
    /// Consult https://10xgen.com/resource-override
    /// for an example override file.
    #[clap(long, value_name = "PATH")]
    overrides: Option<String>,

    /// Enables Volatile Data Removal. Valid options:
    /// rolling (default), post, strict, or disable
    #[clap(
        long,
        hide = true,
        value_name = "MODE",
        value_parser = ["rolling", "post", "disable", "strict"],
    )]
    vdrmode: Option<String>,

    /// Output the results to this directory.
    #[clap(long, value_name = "PATH")]
    pub output_dir: Option<String>,

    /// Serve web UI at http://localhost:PORT
    #[clap(long, value_name = "PORT")]
    uiport: Option<usize>,

    /// Do not serve the web UI.
    #[clap(long)]
    disable_ui: bool,

    /// Keep web UI running after pipestance completes or fails.
    #[clap(long)]
    noexit: bool,

    /// Skip preflight checks.
    #[clap(long)]
    pub nopreflight: bool,
}

impl MrpArgs {
    /// Convert this struct into a vector of command line arguments.
    pub(super) fn get_args(&self) -> Vec<String> {
        [
            optional_arg(self.jobmode.as_ref(), "jobmode"),
            optional_arg(self.jobinterval.as_ref(), "jobinterval"),
            optional_arg(self.localcores.as_ref(), "localcores"),
            optional_arg(self.localmem.as_ref(), "localmem"),
            optional_arg(self.localvmem.as_ref(), "localvmem"),
            optional_arg(self.maxjobs.as_ref(), "maxjobs"),
            optional_arg(self.mempercore.as_ref(), "mempercore"),
            optional_arg(self.overrides.as_ref(), "overrides"),
            optional_arg(self.uiport.as_ref(), "uiport"),
            optional_arg(self.vdrmode.as_ref(), "vdrmode"),
            optional_arg(self.output_dir.as_ref(), "psdir"),
            self.disable_ui.then_some("--disable-ui".to_string()),
            self.noexit.then_some("--noexit".to_string()),
            self.nopreflight.then_some("--nopreflight".to_string()),
        ]
        .into_iter()
        .flatten()
        .collect()
    }
}

fn optional_arg<T: std::fmt::Display>(arg: Option<&T>, param_name: &str) -> Option<String> {
    arg.as_ref().map(|x| format!("--{param_name}={x}"))
}
