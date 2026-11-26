//! Shared I/O helpers
#![deny(missing_docs)]

use anyhow::{Context, Result};
use martian::{MartianFileType, MartianRover};
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

mod compression;

pub use self::compression::{open_maybe_compressed, wrap_maybe_compressed};

/// Create a hard link of a file and fall back to copying.
pub fn hard_link_file(source: &Path, dest: &Path) -> Result<()> {
    std::fs::hard_link(source, dest).or_else(|err| match err.kind() {
        ErrorKind::AlreadyExists | ErrorKind::NotFound => {
            Err(err).with_context(|| format!("linking {source:?} to {dest:?}"))
        }
        _ => std::fs::copy(source, dest)
            .map(|_bytes| ())
            .with_context(|| format!("copying {source:?} to {dest:?}")),
    })
}

/// Create a hard link of a directory and fall back to copying.
pub fn hard_link_recursive(source_dir: &Path, dest_dir: PathBuf) -> Result<PathBuf> {
    std::fs::create_dir(&dest_dir).with_context(|| dest_dir.display().to_string())?;
    for entry in std::fs::read_dir(source_dir).with_context(|| source_dir.display().to_string())? {
        let entry = entry?;
        let source = entry.path();
        let dest = dest_dir.join(entry.file_name());
        let file_type = entry.file_type()?;
        if file_type.is_dir() {
            hard_link_recursive(&source, dest)?;
        } else if file_type.is_file() {
            hard_link_file(&source, &dest)?;
        } else if file_type.is_symlink() {
            unimplemented!();
        } else {
            unreachable!();
        }
    }
    Ok(dest_dir)
}

/// Create a hard link of a `MartianFileType` and fall back to copying.
pub fn hard_link_martianfile_into_dir<P: MartianFileType>(p: P, dest_dir: &Path) -> Result<P> {
    let stem: &str = p.as_ref().file_stem().unwrap().to_str().unwrap();
    let new_link = P::new(dest_dir, stem);
    hard_link_file(p.as_ref(), new_link.as_ref())?;
    Ok(new_link)
}

/// Create a hard link of a `MartianFileType` and fall back to copying.
pub fn hard_link_martianfile<P: MartianFileType>(p: P, rover: &MartianRover) -> Result<P> {
    hard_link_martianfile_into_dir(p, rover.files_path())
}
