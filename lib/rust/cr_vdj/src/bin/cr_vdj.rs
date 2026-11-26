//! cr_vdj

use anyhow::Result;
use docopt::Docopt;
use martian::prelude::*;
use serde::Deserialize;

const HEADER: &str = "# Copyright 2023 10x Genomics, Inc. All rights reserved.";

const USAGE: &str = "
Test Rust stage
Usage:
  cr_vdj martian <adapter>...
  cr_vdj mro [--file=<filename>] [--rewrite]
  cr_vdj --help
Options:
     --help            Show this screen.
";

#[derive(Debug, Deserialize)]
struct Args {
    // Martian interface
    cmd_martian: bool,
    cmd_mro: bool,
    arg_adapter: Vec<String>,
    flag_file: Option<String>,
    flag_rewrite: bool,
}

fn main() -> Result<()> {
    let args: Args = Docopt::new(USAGE)
        .and_then(|d| d.deserialize())
        .unwrap_or_else(|e| e.exit());

    let (stage_registry, mro_registry) = martian_stages![
        cr_vdj::CopyVdjReference,
        cr_vdj::SummarizeVdjFilters,
        cr_vdj::SummarizeInsertPriming,
        cr_vdj::CreateBarcodeCsv,
        cr_vdj::MakeVdjPlots,
        clonotype_assigner::Assigner,
        clonotype_assigner::WriteClonotypeOuts,
        clonotype_assigner::FillClonotypeInfo,
        clonotype_assigner::HandleNoClonotyping,
        clonotype_assigner::WriteConcatRefOuts,
        clonotype_assigner::WriteConsensusBam,
        clonotype_assigner::WriteConsensusTxt,
        vdj_asm_asm::Assembly,
        vdj_asm_asm::SplitContigBam,
        vdj_asm_asm::AsmCallCells,
        vdj_asm_asm::MakeExactClonotypes,
        vdj_asm_asm::FilterExactClonotypes,
        vdj_asm_asm::AirrFilter,
        vdj_asm_asm::WriteContigOuts,
        vdj_asm_asm::FilterSampleSpecific,
        vdj_asm_asm::MakeFilterSwitch,
        vdj_asm_asm::MergePerSampleAnnotations,
        vdj_asm_asm::WriteAnnCsv,
        vdj_asm_asm::SubsetAssemblyOuts,
        vdj_asm_asm::AsmMetrics,
    ];

    if args.cmd_martian {
        // Call the martian adapter
        let adapter = MartianAdapter::new(stage_registry);

        // Suppress any logging that would be emitted via crate log.
        let adapter = adapter.log_level(LevelFilter::Warn);

        let retcode = adapter.run(args.arg_adapter);
        std::process::exit(retcode);
    } else if args.cmd_mro {
        // Create the mro for all the stages in this adapter
        martian_make_mro(HEADER, args.flag_file, args.flag_rewrite, mro_registry)?;
    } else {
        // If you need custom commands, implement them here
        unimplemented!()
    }
    Ok(())
}
