//! Martian stage ASM_CALL_CELLS

use crate::assembly::BarcodeDataBriefFile;
use anyhow::Result;
use cr_types::MetricsFile;
use martian::prelude::*;
use martian_derive::{MartianStruct, make_mro};
use martian_filetypes::json_file::JsonFile;
use martian_filetypes::{LazyFileTypeIO, LazyWrite};
use metric::JsonReporter;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::path::PathBuf;
use vdj_ann::ContigAnnotation;
use vdj_asm_utils::generate_exact_contigs;
use vdj_filter_barcodes::{
    BarcodeCellInfo, BarcodeFilteringParams, Contigs, FilterLogger, FilterSwitch,
    VdjFilterLogFormat, analyze_barcode_data_brief, barcode_has_chimeric_contig, cell_filter,
    confidence_filter, whitelist_indel_filter,
};
use vdj_reference::VdjReceptor;
use vdj_types::VdjChain;
use vector_utils::bin_member;

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
#[expect(missing_docs)]
pub struct AsmCallCellsStageInputs {
    pub receptor: Option<VdjReceptor>,
    pub denovo: bool,
    pub min_junction_umis: usize,
    pub min_assembled_umis: usize,
    pub vdj_reference_path: Option<PathBuf>,
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    pub barcode_brief: BarcodeDataBriefFile,
    pub n50_n50_rpu: u32,
    pub filter_switch: FilterSwitch,
}

#[derive(Debug, Clone, Serialize, Deserialize, MartianStruct)]
pub struct AsmCallCellsStageOutputs {
    pub contig_annotations: JsonFile<Vec<ContigAnnotation>>,
    #[mro_retain]
    pub filter_diagnostics: VdjFilterLogFormat,
    /// Library-level metrics reported by cell calling: `VDJ_min_junction_umis` and
    /// `VDJ_min_assembled_umis`.
    pub summary: MetricsFile,
}

/// Martian stage ASM_CALL_CELLS
pub struct AsmCallCells;

/// Minimum memory reservation of the join in GiB.
const MIN_JOIN_MEM_GIB: f64 = 4.0;
/// Join memory in GiB independent of the input sizes.
const JOIN_FIXED_GIB: f64 = 1.0;
/// Join memory reserved in GiB per GiB of the contig annotations JSON.
/// Every contig annotation is deserialized and held for the whole join.
const JOIN_GIB_PER_CONTIG_ANNOTATIONS_GIB: f64 = 1.75;
/// Join memory reserved in GiB per GiB of the barcode brief.
/// One `BarcodeCellInfo` is built and held per barcode in the brief.
const JOIN_GIB_PER_BARCODE_BRIEF_GIB: f64 = 3.0;

/// Return the memory reservation of the join in GiB, given the sizes of the
/// contig annotations JSON and the barcode brief in bytes.
fn join_mem_gib(contig_annotations_bytes: u64, barcode_brief_bytes: u64) -> isize {
    const GIB: f64 = (1u64 << 30) as f64;
    let mem_gib = JOIN_FIXED_GIB
        + JOIN_GIB_PER_CONTIG_ANNOTATIONS_GIB * contig_annotations_bytes as f64 / GIB
        + JOIN_GIB_PER_BARCODE_BRIEF_GIB * barcode_brief_bytes as f64 / GIB;
    mem_gib.max(MIN_JOIN_MEM_GIB).ceil() as isize
}

#[make_mro(volatile = strict)]
impl MartianStage for AsmCallCells {
    type StageInputs = AsmCallCellsStageInputs;
    type StageOutputs = AsmCallCellsStageOutputs;
    type ChunkInputs = MartianVoid;
    type ChunkOutputs = MartianVoid;

    fn split(
        &self,
        args: Self::StageInputs,
        _rover: MartianRover,
    ) -> Result<StageDef<Self::ChunkInputs>> {
        let contig_annotations_bytes = std::fs::metadata(&args.contig_annotations)?.len();
        let barcode_brief_bytes = std::fs::metadata(&args.barcode_brief)?.len();
        let mem_gib = join_mem_gib(contig_annotations_bytes, barcode_brief_bytes);
        println!(
            "contig_annotations_bytes={contig_annotations_bytes} \
             barcode_brief_bytes={barcode_brief_bytes} mem_gib={mem_gib}"
        );
        Ok(StageDef::with_join_resource(Resource::with_mem_gb(mem_gib)))
    }

    fn main(
        &self,
        _args: Self::StageInputs,
        _chunk_args: Self::ChunkInputs,
        _rover: MartianRover,
    ) -> Result<Self::ChunkOutputs> {
        unreachable!()
    }

    fn join(
        &self,
        args: Self::StageInputs,
        _chunk_defs: Vec<Self::ChunkInputs>,
        _chunk_outs: Vec<Self::ChunkOutputs>,
        rover: MartianRover,
    ) -> Result<Self::StageOutputs> {
        let n50_n50_rpu: i32 = args.n50_n50_rpu.try_into().unwrap();
        let mut contigs_by_bc = HashMap::<String, Contigs>::new();
        for ann in args.contig_annotations.lazy_reader()? {
            let ann: ContigAnnotation = ann?;

            let contig = contigs_by_bc.entry(ann.barcode.clone()).or_default();
            match ann.junction_support.is_some() {
                true => contig.good_contigs.push(ann),
                false => contig.reject_contigs.push(ann),
            };
        }
        let is_tcr =
            args.receptor == Some(VdjReceptor::TR) || args.receptor == Some(VdjReceptor::TRGD);
        let is_bcr = args.receptor == Some(VdjReceptor::IG);
        let gd_mode = args.receptor == Some(VdjReceptor::TRGD);
        let filter_diagnostics_file: VdjFilterLogFormat = rover.make_path("filter_diagnostics");
        let mut filter_logger = FilterLogger::new(&filter_diagnostics_file)?;
        let mut barcode_cell_info = Vec::<BarcodeCellInfo>::new();

        let mut confident_bcs = HashSet::new();
        let mut initial_cell_bcs = HashSet::new();
        let reader = args.barcode_brief.lazy_reader()?;
        let contigs_by_bc = contigs_by_bc; // make it immutable.
        for brief in reader {
            let mut bc: BarcodeCellInfo = brief?.into();
            let default_contigs = Contigs::default();
            let contigs = contigs_by_bc.get(&bc.barcode).unwrap_or(&default_contigs);
            let filtering_params = BarcodeFilteringParams::build(
                contigs,
                &bc,
                args.denovo,
                n50_n50_rpu,
                gd_mode,
                args.min_junction_umis,
                args.min_assembled_umis,
            )?;
            let mut low_confidence_reasons = Vec::new();
            bc.high_confidence = confidence_filter(
                &filtering_params,
                n50_n50_rpu,
                args.min_junction_umis,
                args.min_assembled_umis,
                &mut low_confidence_reasons,
            );

            if bc.high_confidence {
                confident_bcs.insert(bc.barcode.clone());
            }
            bc.now_a_cell = cell_filter(
                &filtering_params,
                &bc,
                args.denovo,
                is_tcr,
                is_bcr,
                args.min_junction_umis,
                args.min_assembled_umis,
                n50_n50_rpu,
                Some(&mut filter_logger),
                low_confidence_reasons,
            );
            if bc.now_a_cell {
                initial_cell_bcs.insert(bc.barcode.clone());
            }
            bc.paired = filtering_params.paired;
            bc.chimdata = contigs.build_chimdata(bc.now_a_cell, args.denovo)?;
            bc.jundata = contigs.build_jundata(bc.high_confidence)?;
            barcode_cell_info.push(bc);
        }

        // Filter contaminating indel errors in gel bead oligos on the set of initial cell bcs
        let exact_contigs =
            generate_exact_contigs(&args.contig_annotations, initial_cell_bcs).unwrap();
        let indel_contam_bcs = whitelist_indel_filter(exact_contigs, Some(&mut filter_logger));
        for bc in &mut barcode_cell_info {
            if bc.now_a_cell && indel_contam_bcs.contains(&bc.barcode) {
                bc.now_a_cell = false;
                bc.chimdata = bc
                    .chimdata
                    .iter()
                    .map(|c| c.clone().update_productive(false))
                    .collect();
            }
        }

        let mut kills = Vec::<String>::new();
        let mut killsc = Vec::<String>::new();
        analyze_barcode_data_brief(
            &barcode_cell_info,
            args.filter_switch,
            &mut kills,
            &mut killsc,
            Some(&mut filter_logger),
        );

        // Update now_a_cell field in barcode_cell_info.
        for bc in &mut barcode_cell_info {
            // We are deliberately including the chimera filter here so that the
            // behavior of the library level filtering does not change.
            let default_contigs = Contigs::default();
            let contigs = contigs_by_bc.get(&bc.barcode).unwrap_or(&default_contigs);

            let all_contigs: Vec<ContigAnnotation> = contigs
                .good_contigs
                .iter()
                .chain(contigs.reject_contigs.iter())
                .cloned()
                .collect();
            let has_chimeric_contigs = barcode_has_chimeric_contig(
                &all_contigs,
                bc.barcode.clone(),
                Some(&mut filter_logger),
            );
            if bc.now_a_cell && (bin_member(&kills, &bc.barcode) || has_chimeric_contigs) {
                bc.now_a_cell = false;
            }
        }

        let mut asm_cell_barcodes = BTreeSet::new();
        for x in &barcode_cell_info {
            if x.now_a_cell {
                asm_cell_barcodes.insert(x.barcode.clone());
            }
        }

        // In GD mode, take a pass to identify cells which have at least one productive G/D chain
        let mut gd_barcodes = HashSet::new();
        if gd_mode {
            for can in args.contig_annotations.clone().lazy_reader()? {
                let can: ContigAnnotation = can?;
                if can.productive.unwrap_or(false)
                    && can
                        .annotations
                        .iter()
                        .any(|ann| matches!(ann.feature.chain, VdjChain::TRG | VdjChain::TRD))
                {
                    gd_barcodes.insert(can.barcode);
                }
            }
        }

        // Update contig annotation json file:
        // 1. Adjust high_confidence and is_cell values.
        // 2. Filter unrelated chains based on Gamma/Delta mode
        //      -> in GD mode, filter all AB (NOT VICE VERSA)
        //      -> in AB mode, no filter is applied to maintain consistency

        let contig_annotations_file: JsonFile<_> = rover.make_path("contig_annotations");
        let mut ann_writer = contig_annotations_file.lazy_writer()?;

        let reader = args.contig_annotations.lazy_reader()?;
        for can in reader {
            let mut can: ContigAnnotation = can?;
            can.high_confidence = confident_bcs.contains(&can.barcode);
            if bin_member(&killsc, &can.contig_name) || bin_member(&kills, &can.barcode) {
                can.high_confidence = false;
            }
            can.is_cell =
                asm_cell_barcodes.contains(&can.barcode) && !bin_member(&kills, &can.barcode);
            if gd_mode {
                can.is_cell = can.is_cell && gd_barcodes.contains(&can.barcode);
                can.productive = can.productive.map(|prod| {
                    prod && can
                        .annotations
                        .iter()
                        .any(|ann| matches!(ann.feature.chain, VdjChain::TRG | VdjChain::TRD))
                });
            }
            ann_writer.write_item(&can)?;
        }
        ann_writer.finish()?;

        let summary = MetricsFile::from_reporter(
            &rover,
            "summary",
            &cell_calling_metrics(args.min_junction_umis, args.min_assembled_umis),
        )?;

        Ok(AsmCallCellsStageOutputs {
            contig_annotations: contig_annotations_file,
            filter_diagnostics: filter_diagnostics_file,
            summary,
        })
    }
}

/// Return the library-level cell calling metrics: the minimum junction UMIs and the minimum
/// assembled UMIs that cell calling applied.
fn cell_calling_metrics(min_junction_umis: usize, min_assembled_umis: usize) -> JsonReporter {
    JsonReporter::from_iter([
        ("VDJ_min_junction_umis", min_junction_umis),
        ("VDJ_min_assembled_umis", min_assembled_umis),
    ])
}
