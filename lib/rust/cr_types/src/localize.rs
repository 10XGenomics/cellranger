//! Make a possibly remote input available on local disk for a stage.

use anyhow::Result;
use martian::MartianRover;
use std::path::PathBuf;
use universal_io::UniversalPath;

/// Return a local path to the file `path`.
///
/// A local file is used in place. A remote one is fetched into this stage's
/// outputs as `name`.
pub fn localize_file(path: &UniversalPath, rover: &MartianRover, name: &str) -> Result<PathBuf> {
    match path.local_path() {
        Some(local) => Ok(local.to_path_buf()),
        None => path.fetch_to_local(&rover.make_path::<PathBuf>(name)),
    }
}

/// Return a local path to the directory `path`.
///
/// A local directory is used in place. A remote one is fetched into this
/// stage's outputs as `name`.
pub fn localize_dir(path: &UniversalPath, rover: &MartianRover, name: &str) -> Result<PathBuf> {
    match path.local_path() {
        Some(local) => Ok(local.to_path_buf()),
        None => {
            let dst: PathBuf = rover.make_path(name);
            path.fetch_dir_to_local(&dst)?;
            Ok(dst)
        }
    }
}
