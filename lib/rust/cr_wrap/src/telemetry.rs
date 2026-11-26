use crate::{IntoExitCode, PkgEnv};
use std::ffi::OsString;
use std::io::Write;
use std::os::unix::process::ExitStatusExt;
use std::path::PathBuf;
use std::process::{Child, Command, ExitStatus, Stdio};
use std::sync::Arc;
use std::sync::mpsc::sync_channel;
use std::thread;
use std::time::{Duration, Instant};

/// Path to the collector binary, relative to the tarball root.
pub const TELEMETRY_BIN_PATH: &str = "lib/bin/telemetry";

/// Command wrappers should implement this to determine if we should collect
/// telemetry for a particular executing command.
pub trait CollectTelemetry {
    /// Return true if we should collect telemetry for this command.
    fn should_collect_telemetry(&self) -> bool;
}

/// How long the telemetry collection should wait for all child processes to complete.
const JOIN_TIMEOUT: Duration = Duration::from_secs(5);

pub struct TelemetryCollector {
    /// The path to the telemetry collector binary.
    collector_binary: PathBuf,
    /// The CLI subcommand we're executing.
    subcommand: String,
    /// The CLI args, in a canonical --foo=bar form.
    cli_args: Vec<OsString>,
    /// True if the collector should run.
    should_run: bool,
    /// A document to hand to the collector on its stdin, for metrics that
    /// read from it as if it were a file. It is passed to every collector
    /// process spawned after it is set.
    stdin_document: Option<Arc<[u8]>>,
    /// Handles to any collector child processes we've spawned, and the time
    /// at which we spawned them.
    procs: Vec<(Child, Instant)>,
}

impl TelemetryCollector {
    /// Initialize a telemetry collector for a particular command.
    pub fn new_for_command<T: CollectTelemetry>(
        cmd: &T,
        subcommand: String,
        cli_args: Vec<OsString>,
        pkg_env: &PkgEnv,
    ) -> Self {
        Self {
            collector_binary: pkg_env.subcmd_path(TELEMETRY_BIN_PATH),
            cli_args,
            subcommand,
            should_run: cmd.should_collect_telemetry(),
            stdin_document: None,
            procs: Vec::default(),
        }
    }

    /// Set a document to pass to the collector on stdin.
    ///
    /// This is for data the wrapper has but the collector cannot find on
    /// disk, such as a config loaded from a remote path. It applies to
    /// collectors spawned after this call.
    pub fn set_stdin_document(&mut self, document: impl Into<Arc<[u8]>>) {
        self.stdin_document = Some(document.into());
    }

    /// Start telemetry collection if configured to do so.
    pub fn collect(
        &mut self,
        mrp_args: Option<&str>,
        mrp_exit_status: Option<&ExitStatus>,
        wall_time: Option<Duration>,
    ) {
        if !self.should_run {
            return;
        }
        let mut command = Command::new(&self.collector_binary);
        command.arg("collect");
        if let Some(mrp_args) = mrp_args {
            command.arg("-mrp_flags").arg(mrp_args);
        }
        if let Some(mrp_exit_status) = mrp_exit_status {
            command
                .arg("-mrp_exit_code")
                .arg(mrp_exit_status.into_u8().to_string());
        }
        if let Some(wall_time) = wall_time {
            command
                .arg("-walltime")
                .arg(wall_time.as_secs_f64().to_string());
        }
        if self.stdin_document.is_some() {
            command.arg("-stdin").stdin(Stdio::piped());
        } else {
            command.stdin(Stdio::null());
        }
        // Pass the canonicalized CLI args into the collector.
        command.arg("--").arg(&self.subcommand).args(&self.cli_args);

        match command.spawn() {
            Ok(mut child) => {
                if let (Some(document), Some(mut stdin)) =
                    (self.stdin_document.clone(), child.stdin.take())
                {
                    // Write from a thread so that a document larger than the
                    // pipe buffer cannot block us on a slow collector. Dropping
                    // stdin at the end of the thread signals EOF.
                    thread::spawn(move || {
                        let _ = stdin.write_all(&document);
                    });
                }
                self.procs.push((child, Instant::now()));
            }
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
                eprintln!("The telemetry collector is not available.");
            }
            Err(err) => eprintln!("Telemetry collection will not run: {err}"),
        }
    }

    /// Await completion of all telemetry collection processes, or time out.
    ///
    /// The timeout will be `JOIN_TIMEOUT` minus the time elapsed since we last
    /// spawned a telemetry collector process.
    ///
    /// This method is called when this type is dropped, so if the location of
    /// the wait isn't critical, this method does not need to be manually called.
    pub fn join(&mut self) {
        let Some((_, last_spawned_at)) = self.procs.iter().max_by_key(|(_, spawned_at)| spawned_at)
        else {
            return;
        };
        let timeout = JOIN_TIMEOUT.saturating_sub(last_spawned_at.elapsed());
        // Spawn a thread to wait on the child procs, then wait on that process
        // for at most the configured timeout.
        let children = std::mem::take(&mut self.procs);
        let (send, recv) = sync_channel::<()>(1);
        thread::spawn(move || {
            for (mut child, _) in children {
                let Ok(exit_status) = child.wait() else {
                    continue;
                };
                if let Some(sig) = exit_status.signal() {
                    eprintln!("telemetry collector terminated by signal: {sig}");
                }
            }
            let _ = send.send(());
        });
        let _ = recv.recv_timeout(timeout);
    }
}

impl Drop for TelemetryCollector {
    fn drop(&mut self) {
        self.join();
    }
}
