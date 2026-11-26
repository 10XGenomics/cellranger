use crate::PkgEnv;
use crate::mkgtf::Mkgtf;
use crate::mkref::{Mkref, Mkvdjref};
use crate::shared_cmd::{run_mkgtf, run_mkref, run_mkvdjref};
use crate::telemetry::TelemetryCollector;
use anyhow::Result;
use clap::Subcommand;
use std::process::ExitCode;

/// Reference-building subcommands of `buildref`.
#[derive(Subcommand, Debug)]
pub enum BuildrefCmd {
    /// Build a gene expression reference. Requires a GTF and FASTA.
    #[clap(name = "gex")]
    Gex(Mkref),

    /// Build a reference for use with Cell Ranger VDJ.
    ///
    /// Build a Cell Ranger V(D)J-compatible reference folder from:
    /// 1. A user-supplied genome FASTA and gene GTF files.
    ///    For example, using files from ENSEMBL.
    ///
    /// OR
    ///
    /// 2. A FASTA file containing V(D)J segments as per the mkvdjref spec.
    ///    For example, using files from IMGT.
    ///
    /// Creates a new folder named after the genome.
    #[clap(name = "vdj")]
    Vdj(Mkvdjref),

    /// Filter a GTF file by attribute prior to building a gene expression reference.
    #[clap(name = "gtf")]
    Gtf(Mkgtf),
}

/// Run a `buildref` subcommand.
pub fn run_buildref(
    pkg_env: &PkgEnv,
    cmd: BuildrefCmd,
    telemetry: &mut TelemetryCollector,
) -> Result<ExitCode> {
    match cmd {
        BuildrefCmd::Gex(args) => run_mkref(pkg_env, args, telemetry),
        BuildrefCmd::Vdj(args) => run_mkvdjref(pkg_env, args, telemetry),
        BuildrefCmd::Gtf(args) => run_mkgtf(pkg_env, &args),
    }
}
