//! Command line executables
#![deny(missing_docs)]

use self::telemetry::TelemetryCollector;
use anyhow::{Context, Result, ensure};
use serde::Serialize;
use std::fs::create_dir;
use std::io::Write;
use std::os::unix::process::ExitStatusExt;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, ExitStatus, Stdio};
use std::time::Instant;

mod annotate;
pub mod arc;
mod buildref;
mod chemistry_arg;
mod cloud;
mod create_bam_arg;
mod env;
mod fastqs;
mod mkfastq;
mod mkgtf;
mod mkref;
mod mrp_args;
mod multi_config;
mod shared_cmd;
mod telemetry;
mod utils;

pub use self::annotate::AnnotateMro;
pub use self::buildref::{BuildrefCmd, run_buildref};
pub use self::chemistry_arg::validate_chemistry;
pub use self::cloud::run_cloud;
pub use self::create_bam_arg::CreateBam;
pub use self::env::{EnvModType, EnvironmentMod, Initialize, PkgEnv, get_version};
pub use self::fastqs::{FastqArgs, FastqArgsNoLibraries};
pub use self::mkfastq::run_mkfastq;
pub use self::mkgtf::Mkgtf;
pub use self::mkref::{Mkref, Mkvdjref};
pub use self::mrp_args::MrpArgs;
pub use self::multi_config::MultiConfigInput;
pub use self::shared_cmd::{
    HiddenCmd, RnaSharedCmd, SharedCmd, run_hidden, run_mkgtf, run_mkref, run_mkvdjref,
    run_rna_shared, run_shared,
};
pub use self::telemetry::CollectTelemetry;
pub use self::utils::{AllArgs, CliPath, print_error_chain, validate_id};

/// Convert something to an ExitCode.
trait IntoExitCode {
    fn into_u8(self) -> u8;
    fn into_exit_code(self) -> ExitCode;
}

impl IntoExitCode for ExitStatus {
    /// Return the exit code, or 128 + the signal number, or 255.
    fn into_u8(self) -> u8 {
        if let Some(code) = self.code() {
            code as u8
        } else if let Some(signal) = self.signal() {
            128 + signal as u8
        } else {
            255
        }
    }

    /// Convert an ExitStatus to an ExitCode.
    fn into_exit_code(self) -> ExitCode {
        ExitCode::from(self.into_u8())
    }
}

/// Generate an MRO invocation string
/// Args:
///  - `call`: the pipeline to invoke.
///  - `args`: the pipeline argument - will be serialized to json and passed to mrg
///  - `pipeline_mro_file`: the MRO file declaring the pipeline. Must be on the MROPATH.
pub fn make_mro<T: Serialize>(call: &str, args: &T, pipeline_mro_file: &str) -> Result<String> {
    let args =
        serde_json::to_value(args).with_context(|| "error serializing pipeline args to json")?;

    let json = serde_json::json!({
        "call": call,
        "args": args,
        "mro_file": pipeline_mro_file,
    });

    let msg = serde_json::to_string_pretty(&json)?;

    let mro_string =
        call_mrg(&msg).with_context(|| format!("failure calling mrg on json:\n {msg}"))?;
    Ok(mro_string)
}

/// Make an MRO file with a comment
pub fn make_mro_with_comment<T: Serialize>(
    call: &str,
    args: &T,
    pipeline_mro_file: &str,
    comment: &str,
) -> Result<String> {
    let comment_with_hashes: String = comment
        .lines()
        .map(|line| "# ".to_string() + line + "\n")
        .collect();
    Ok(comment_with_hashes + &make_mro(call, args, pipeline_mro_file)?)
}

fn call_mrg(msg: &str) -> Result<String> {
    let mut child = Command::new("mrg")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .with_context(|| "Failed to run mrg")?;

    {
        let stdin = child.stdin.as_mut().expect("Failed to open stdin of mrg");
        stdin
            .write_all(msg.as_bytes())
            .with_context(|| "Failed to write to stdin of mrg")?;
    }

    let invocation = child
        .wait_with_output()
        .with_context(|| "Failed to read stdout of mrg")?;
    let result = String::from_utf8(invocation.stdout)?;

    ensure!(
        invocation.status.success(),
        "Creating MRO invocation: {result}"
    );

    Ok(result)
}

/// A Martian MRO file stored either in a string or a file.
pub enum MroInvocation {
    /// A Martian MRO file stored in a string.
    MroString(String),
    /// A Martian MRO file stored in a file.
    File(PathBuf),
}

/// Execute a Martian pipeline with mrp and return an ExitCode.
/// Args:
///  - `job_id` the job name. Job results will be written to this directory.
///  - `invocation`: string of the MRO invocation to run.
///  - `mrg_args`: additional parameters to pass to mrp controlling the job execution
///  - `dry_run`: emit the MRO that would be run but don't invoke with mrp.
pub fn execute(
    job_id: &str,
    invocation: &str,
    mrp_args: &MrpArgs,
    dry_run: bool,
    telemetry: &mut TelemetryCollector,
) -> Result<ExitCode> {
    Ok(execute_to_status(job_id, invocation, mrp_args, dry_run, telemetry)?.into_exit_code())
}

/// Execute a Martian pipeline with mrp and return an ExitStatus.
pub fn execute_to_status(
    job_id: &str,
    invocation: &str,
    mrp_args: &MrpArgs,
    dry_run: bool,
    telemetry: &mut TelemetryCollector,
) -> Result<ExitStatus> {
    let inv = MroInvocation::MroString(invocation.to_string());
    let start = Instant::now();
    let mrp_exit_status = execute_any(job_id, inv, mrp_args, dry_run)?;
    telemetry.collect(
        Some(&format!("{} {job_id}", mrp_args.get_args().join(" "))),
        Some(&mrp_exit_status),
        Some(start.elapsed()),
    );
    Ok(mrp_exit_status)
}

fn execute_any(
    job_id: &str,
    invocation: MroInvocation,
    mrp_args: &MrpArgs,
    dry_run: bool,
) -> Result<ExitStatus> {
    let (mro_file, tmp) = match invocation {
        MroInvocation::MroString(mro) => {
            let filename: PathBuf = format!("__{job_id}.mro").into();
            std::fs::write(&filename, &mro).with_context(|| filename.display().to_string())?;
            (filename, true)
        }
        MroInvocation::File(f) => (f, false),
    };

    if dry_run {
        println!("Dry Run Mode");
        println!();
        println!(
            "mrp command: {:?} {} {}",
            mro_file,
            job_id,
            mrp_args.get_args().join(" ")
        );
        println!("mro file: {mro_file:?}");

        return Ok(Command::new("mro")
            .arg("check")
            .arg(mro_file)
            .output()?
            .status);
    }

    let exit_status = run_mrp(job_id, &mro_file, mrp_args)?;
    if tmp {
        std::fs::remove_file(mro_file)?;
    }
    let output_dir = mrp_args.output_dir.as_deref().unwrap_or(job_id);
    let _ = run_tarmri(output_dir, exit_status)?;
    Ok(exit_status)
}

fn run_mrp(job_id: &str, mro_path: &Path, mrp_args: &MrpArgs) -> Result<ExitStatus> {
    if let Some(output_dir) = &mrp_args.output_dir {
        // Create output_dir to ensure that it is created successfully.
        match create_dir(output_dir) {
            Ok(()) => (),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => (),
            Err(error) => return Err(error).context(output_dir.clone()),
        }
    };

    let args = mrp_args.get_args();
    Command::new("mrp")
        .arg(mro_path)
        .arg(job_id)
        .args(&args)
        .status()
        .context(format!(
            "running mrp {} {job_id} {}",
            mro_path.display(),
            args.join(" ")
        ))
}

fn run_tarmri(output_dir: &str, exit_status: ExitStatus) -> Result<ExitCode> {
    let mut cmd = Command::new("tarmri");

    // mro and output path
    cmd.arg(output_dir);
    cmd.arg(exit_status.code().unwrap_or(1).to_string());

    let cmdline: Vec<String> = std::env::args().collect();
    let cmdline = cmdline.join(" ");
    cmd.arg(cmdline);

    Ok(cmd
        .status()
        .with_context(|| "Error reading from tarmri")?
        .into_exit_code())
}

/// Replacement guidance for commands deprecated in favor of Sentira.
pub const SENTIRA_DEPRECATION_MESSAGE: &str = "Similar functionality is supported in Sentira Single Cell Analysis at https://cloud.10xgenomics.com/";

/// Format a command's deprecation warning for execution output or help.
pub fn deprecation_warning(old: &str, msg: &str) -> String {
    format!("⚠ `{old}` is deprecated and will be removed in a future release. {msg}")
}

/// Run a deprecated command, printing the deprecation warning before and after
/// so it isn't lost in the command's output.
pub fn run_deprecated(
    old: &str,
    msg: &str,
    run: impl FnOnce() -> Result<ExitCode>,
) -> Result<ExitCode> {
    let print_msg = || {
        eprintln!("\n{}\n", deprecation_warning(old, msg));
    };

    print_msg();
    let result = run();
    print_msg();
    result
}

/// Run a commmand that has been deprecated in favor of Sentira.
pub fn run_deprecated_sentira(
    old: &str,
    run: impl FnOnce() -> Result<ExitCode>,
) -> Result<ExitCode> {
    run_deprecated(old, SENTIRA_DEPRECATION_MESSAGE, run)
}

/// Check for a deprecated OS
pub fn check_deprecated_os() -> Result<()> {
    if std::env::var("TENX_IGNORE_DEPRECATED_OS").is_ok_and(|s| s != "0") {
        return Ok(());
    }
    // by running this check in a separate subprocess we can do so inside a
    // sanitized environment sans e.g. LD_PRELOAD or LD_LIBRARY_PATH,
    // which could render these checks unreliable
    // if we're running `cellranger oscheck`, don't recurse
    let output = Command::new(std::env::current_exe()?)
        .arg("oscheck")
        .env("TENX_IGNORE_DEPRECATED_OS", "1")
        .output()
        .expect("failed to run oscheck");

    let msg = format!(
        "{}\n{}\n",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let msg = msg.trim_matches('\n');
    ensure!(output.status.success(), "{msg}");
    if !msg.is_empty() {
        eprintln!("{msg}");
    }
    Ok(())
}
