use crate::utils::AllArgs;
use clap::Parser;
use std::path::PathBuf;

/// Filter a GTF file by attribute
#[derive(Parser, Debug, Clone)]
pub struct Mkgtf {
    /// Path to input genes GTF file.
    pub input_gtf: PathBuf,

    /// Path to filtered output genes GTF file.
    pub output_gtf: PathBuf,

    /// Key-value pair in attributes field to be kept in the GTF file.
    /// Specify multiple attributes by specifying this argument multiple times.
    #[clap(long, value_name = "KEY:VALUE", value_parser = parse_attribute)]
    pub attribute: Vec<String>,
}

fn parse_attribute(s: &str) -> Result<String, String> {
    match s.split(':').collect::<Vec<_>>()[..] {
        [key, value] if !key.is_empty() && !value.is_empty() => Ok(s.to_string()),
        _ => Err("must have the format KEY:VALUE".to_string()),
    }
}

impl Mkgtf {
    /// Arguments to pass through to the mkgtf script.
    pub fn to_subcmd_args(&self) -> AllArgs {
        let mut input = vec![
            self.input_gtf.display().to_string(),
            self.output_gtf.display().to_string(),
        ];
        input.extend(self.attribute.iter().map(|a| format!("--attribute={a}")));
        AllArgs { input }
    }
}
