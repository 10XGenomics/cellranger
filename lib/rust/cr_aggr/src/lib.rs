//! cr_aggr
#![deny(missing_docs)]

mod create_antigen_clonotype_clustermap;
mod errors;
mod match_vdj_outs;
mod merge_molecules;
mod parse_aggr_csv;
mod process_vdj_proto;
mod run_enclone_aggr;
mod setup_vdj_aggr;
mod websummary;
mod write_aggr_ann;
mod write_contig_proto;
mod write_ws_json;

pub use self::create_antigen_clonotype_clustermap::CreateClonotypeClustermap;
pub use self::match_vdj_outs::MatchVdjOuts;
pub use self::merge_molecules::MergeMolecules;
pub use self::parse_aggr_csv::ParseAggrCsv;
pub use self::process_vdj_proto::ProcessVdjProto;
pub use self::run_enclone_aggr::RunEncloneAggr;
pub use self::setup_vdj_aggr::SetupVdjAggr;
pub use self::write_aggr_ann::WriteAggrAnn;
pub use self::write_contig_proto::WriteContigProto;
pub use self::write_ws_json::WriteWsJson;

#[cfg(test)]
#[ctor::ctor(unsafe)]
fn init() {
    // this ensures insta knows where to find its snap tests
    let cwd = std::env::current_dir().unwrap();
    let workspace_root = cwd.parent().unwrap();
    unsafe { std::env::set_var("INSTA_WORKSPACE_ROOT", workspace_root) }
}
