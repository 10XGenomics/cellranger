use anyhow::Result;
use std::path::Path;

/// Ensure that two files are identical, panic if they differ.
pub fn ensure_no_diff(actual: &Path, expected: &Path) {
    println!("Comparing {} and {}", actual.display(), expected.display());
    assert!(
        file_diff::diff(actual.to_str().unwrap(), expected.to_str().unwrap()),
        "Files {:?} and {:?} differ",
        actual.display(),
        expected.display()
    );
    println!(
        "Files {} and {} are identical",
        actual.display(),
        expected.display()
    );
}

/// Set group write permission on coped files (linux only)
pub fn set_permissions(path: &Path) -> Result<()> {
    assert!(
        path.exists(),
        "Path {} does not exist to set any permission",
        path.display()
    );
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::PermissionsExt;
        let permissions = std::fs::Permissions::from_mode(0o775);
        std::fs::set_permissions(path, permissions)?;
    }
    Ok(())
}
