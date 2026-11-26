// Copyright (c) 2024 10x Genomics, Inc. All rights reserved.

//! `DupInput` trait and implementations for the deduplication pipeline.
//!
//! Defines the minimum per-read data surface that `DupBuilder::observe` and
//! `BarcodeDupMarker::process` need. Generified so the UMI-correction
//! algorithm can run against either a fully-populated `ReadAnnotations`
//! (ALIGN_AND_COUNT path) or a compact `LocalAlignedRead` wrapper
//! (COUNT_UMIS_BY_BARCODE / align-first path).

use crate::mark_dups::ReadId;
use crate::read::{AnnotationInfo, ReadAnnotations, RecordAnnotation};
use bytes::Bytes;
use cr_types::{FeatureReference, LibraryType, LocalAlignedRead, ProbeSetReference, RnaChunk};
use umi::UmiSeq;

/// Feature identity within which UMI correction and duplicate marking operate.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum UmiCorrectionUnit {
    /// A matrix feature for a non-probe assay.
    Feature(usize),
    /// A probe and its associated gene for a probe-based assay.
    Probe {
        /// Probe index in the probe-set reference.
        probe_idx: i32,
        /// Associated gene's feature index.
        feature_idx: usize,
    },
}

impl UmiCorrectionUnit {
    /// Return the associated matrix-feature index.
    pub fn feature_idx(self) -> usize {
        match self {
            Self::Feature(feature_idx) | Self::Probe { feature_idx, .. } => feature_idx,
        }
    }

    /// Return the probe index for a probe-scoped unit.
    pub fn probe_idx(self) -> Option<i32> {
        match self {
            Self::Feature(_) => None,
            Self::Probe { probe_idx, .. } => Some(probe_idx),
        }
    }
}

/// Minimum per-read data surface that `DupBuilder::observe` and
/// `BarcodeDupMarker::process` need. Generified so the UMI-correction
/// algorithm can run against either a fully-populated `ReadAnnotations`
/// (ALIGN_AND_COUNT) or a compact `LocalAlignedRead` wrapper
/// (COUNT_UMIS_BY_BARCODE).
pub trait DupInput {
    /// Raw UMI sequence used as a correction-key component.
    fn umi_seq(&self) -> UmiSeq;

    /// Whether this read's UMI passed quality filtering. Short-circuits
    /// the observe/process loops when false.
    fn umi_is_valid(&self) -> bool;

    /// Return the feature identity used for UMI correction and duplicate marking.
    ///
    /// `probe_set_reference` must be present when this input can contain
    /// confidently mapped probe reads.
    fn umi_correction_unit(
        &self,
        feature_reference: &FeatureReference,
        probe_set_reference: Option<&ProbeSetReference>,
    ) -> Option<UmiCorrectionUnit>;

    /// True iff this read is confidently mapped unambiguously to a
    /// transcriptomic feature (as opposed to intergenic / intronic /
    /// antisense). Drives the `UmiType::Txomic` vs `UmiType::NonTxomic`
    /// classification inside `UmiSelectKey`.
    fn is_conf_mapped_unique_txomic(&self) -> bool;

    /// Tiebreaker identity for `UmiSelectKey`. Must be unique within a
    /// single `DupBuilder` / `BarcodeDupMarker` lifetime (i.e. within
    /// one barcode group's dedup pass); cross-barcode uniqueness is
    /// not required.
    fn read_id(&self) -> ReadId;

    /// `UmiCount::library_idx` output for this read. Must match the
    /// numeric `library_id` assigned upstream by `multi_setup_chunks`;
    /// downstream consumers (molecule_info.h5) use this as a table
    /// index.
    fn library_id(&self, chunks: &[RnaChunk]) -> u16;
}

// ─── impl DupInput for ReadAnnotations ──────────────────────────────────────

impl DupInput for ReadAnnotations {
    fn umi_seq(&self) -> UmiSeq {
        self.umi_info.seq
    }

    fn umi_is_valid(&self) -> bool {
        self.umi_info.is_valid
    }

    fn umi_correction_unit(
        &self,
        feature_reference: &FeatureReference,
        probe_set_reference: Option<&ProbeSetReference>,
    ) -> Option<UmiCorrectionUnit> {
        match &self.primary {
            RecordAnnotation::Probe(_, data) => {
                if !data.is_conf_mapped() {
                    return None;
                }
                let probe_set_reference = probe_set_reference
                    .expect("probe-set reference is required for a mapped probe read");
                let probe = data
                    .lhs_probe()
                    .expect("a confidently mapped probe read must have a mapped left probe");
                Some(UmiCorrectionUnit::Probe {
                    probe_idx: probe_set_reference.probe_id_to_index(&probe.probe_id) as i32,
                    feature_idx: feature_reference.gene_index(&probe.gene),
                })
            }
            _ => <ReadAnnotations as AnnotationInfo>::conf_mapped_feature(self, feature_reference)
                .map(UmiCorrectionUnit::Feature),
        }
    }

    fn is_conf_mapped_unique_txomic(&self) -> bool {
        <ReadAnnotations as AnnotationInfo>::is_conf_mapped_unique_txomic(self)
    }

    fn read_id(&self) -> ReadId {
        ReadId::from_annotations(self)
    }

    fn library_id(&self, chunks: &[RnaChunk]) -> u16 {
        self.read.read_chunk(chunks).library_id()
    }
}

// ─── impl DupInput for LocalAlignedRead<'_> ─────────────────────────────────

impl DupInput for LocalAlignedRead<'_> {
    fn umi_seq(&self) -> UmiSeq {
        self.umi_seq
    }

    fn umi_is_valid(&self) -> bool {
        // ALIGN_FIRST_PROCESS_READS filters invalid-UMI reads before
        // emitting AlignedRead, so anything reaching COUNT_UMIS_BY_BARCODE
        // has a valid UMI. Return true unconditionally.
        true
    }

    fn umi_correction_unit(
        &self,
        _feature_reference: &FeatureReference,
        _probe_set_reference: Option<&ProbeSetReference>,
    ) -> Option<UmiCorrectionUnit> {
        let feature_idx = self.gene?;
        Some(match self.library_type {
            LibraryType::GeneExpression => UmiCorrectionUnit::Probe {
                probe_idx: self.record.feature_or_probe_idx.index() as i32,
                feature_idx,
            },
            _ => UmiCorrectionUnit::Feature(feature_idx),
        })
    }

    fn is_conf_mapped_unique_txomic(&self) -> bool {
        // Must match `ReadAnnotations::is_conf_mapped_unique_txomic` at
        // `read.rs:901-941`:
        //   - Probe variant (GEX): `data.is_conf_mapped()` (read.rs:937) —
        //     always true for reads that reach this code path because
        //     ALIGN_FIRST_PROCESS_READS drops unmapped probes.
        //   - FeatureExtracted variant: `false` unconditionally (read.rs:938).
        // Drives the UmiType::Txomic vs UmiType::NonTxomic classification
        // in UmiSelectKey.
        matches!(self.library_type, LibraryType::GeneExpression)
    }

    fn read_id(&self) -> ReadId {
        ReadId::new(Bytes::new(), self.local_idx as usize)
    }

    fn library_id(&self, _chunks: &[RnaChunk]) -> u16 {
        // Carried verbatim from RnaChunk::library_id at ingestion time.
        // The `chunks` argument is unused because we've already resolved.
        self.record.library_id
    }
}

// ─── Tests ───────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use cr_types::{
        AlignedRead, CanonicalPrimaryBcIdx, CanonicalSecondaryBcIdx, FeatureBarcodeType,
        FeatureDef, FeatureReference, FeatureType, GenomeName, LocalAlignedRead,
        PackedFeatureOrProbeIdx, Probe, TargetSetPath, encode_umi_2bit,
    };
    use fastq_set::WhichRead;
    use std::collections::HashMap;
    use std::io::{BufWriter, Write};
    use transcriptome::Gene;

    // ─── Fixtures ─────────────────────────────────────────────────────────────

    fn minimal_feature_reference() -> FeatureReference {
        let gene = Gene {
            id: "GENE0".to_string(),
            name: "Gene0".to_string(),
        };
        let fdef = FeatureDef {
            index: 0,
            id: gene.id.clone(),
            name: gene.name.clone(),
            genome: GenomeName::from("GRCh38"),
            sequence: String::new(),
            pattern: String::new(),
            read: WhichRead::R2,
            feature_type: FeatureType::Gene,
            tags: HashMap::new(),
        };
        let mut gene_to_index = HashMap::new();
        gene_to_index.insert(gene, 0usize);
        FeatureReference {
            feature_defs: vec![fdef],
            feature_maps: HashMap::new(),
            gene_to_index,
            target_set: None,
        }
    }

    fn minimal_probe_set_reference() -> (ProbeSetReference, tempfile::NamedTempFile) {
        let lhs = "AAAAAAAAAAAAAAAAAAAAAAAAA"; // 25 A's
        let rhs = "TTTTTTTTTTTTTTTTTTTTTTTTT"; // 25 T's
        let probe_seq = format!("{lhs}{rhs}");

        let mut f = tempfile::NamedTempFile::with_suffix(".csv").unwrap();
        {
            let mut w = BufWriter::new(&mut f);
            writeln!(w, "#probe_set_file_format=3.0").unwrap();
            writeln!(w, "#panel_name=test").unwrap();
            writeln!(w, "#panel_type=predesigned").unwrap();
            writeln!(w, "#reference_genome=GRCh38").unwrap();
            writeln!(w, "#reference_version=2020-A").unwrap();
            writeln!(w, "gene_id,probe_seq,probe_id,included,region,gene_name").unwrap();
            writeln!(w, "GENE0,{probe_seq},GENE0|Gene0|probe0,TRUE,spliced,Gene0").unwrap();
            writeln!(w, "GENE0,{probe_seq},GENE0|Gene0|probe1,TRUE,spliced,Gene0").unwrap();
        }

        let psr = ProbeSetReference::from_path(&TargetSetPath::from(f.path()), None, 0)
            .expect("minimal PSR construction failed");
        (psr, f)
    }

    fn minimal_aligned_read(
        feature_or_probe_idx: u32,
        umi: UmiSeq,
        library_id: u16,
    ) -> AlignedRead {
        AlignedRead {
            primary_bc_idx: CanonicalPrimaryBcIdx::valid(0),
            secondary_bc_idx: CanonicalSecondaryBcIdx::valid(0),
            library_id,
            feature_or_probe_idx: PackedFeatureOrProbeIdx::new(feature_or_probe_idx),
            umi_packed: encode_umi_2bit(umi),
        }
    }

    /// Helper to wrap an `AlignedRead` using GEX lib type and pre-computed probes.
    fn wrap_gex<'a>(
        record: &'a AlignedRead,
        local_idx: u32,
        sorted_probes: &[&Probe],
        fr: &FeatureReference,
    ) -> LocalAlignedRead<'a> {
        let lib_types = vec![LibraryType::GeneExpression];
        LocalAlignedRead::wrap(record, local_idx, &lib_types, 4, sorted_probes, fr)
    }

    /// Helper to wrap an `AlignedRead` using Antibody lib type.
    fn wrap_antibody<'a>(
        record: &'a AlignedRead,
        local_idx: u32,
        sorted_probes: &[&Probe],
        fr: &FeatureReference,
    ) -> LocalAlignedRead<'a> {
        let lib_types = vec![LibraryType::FeatureBarcodes(FeatureBarcodeType::Antibody)];
        LocalAlignedRead::wrap(record, local_idx, &lib_types, 4, sorted_probes, fr)
    }

    // ─── LocalAlignedRead::umi_seq ─────────────────────────────────────────────

    #[test]
    fn localalignedread_umi_seq_matches_decoded() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"ACGT");
        let record = minimal_aligned_read(0, umi, 0);
        let wrapped = wrap_gex(&record, 0, &sorted_probes, &fr);
        assert_eq!(wrapped.umi_seq(), umi);
    }

    // ─── LocalAlignedRead::umi_is_valid ───────────────────────────────────────

    #[test]
    fn localalignedread_umi_is_valid_always_true() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"ACGT");
        let record = minimal_aligned_read(0, umi, 0);
        let wrapped = wrap_gex(&record, 0, &sorted_probes, &fr);
        assert!(wrapped.umi_is_valid());
    }

    // ─── LocalAlignedRead::is_conf_mapped_unique_txomic ───────────────────────

    #[test]
    fn localalignedread_is_conf_mapped_unique_txomic_gex_true() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"AAAA");
        let record = minimal_aligned_read(0, umi, 0);
        let wrapped = wrap_gex(&record, 0, &sorted_probes, &fr);
        assert!(wrapped.is_conf_mapped_unique_txomic());
    }

    #[test]
    fn localalignedread_is_conf_mapped_unique_txomic_antibody_false() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"AAAA");
        let record = minimal_aligned_read(0, umi, 0);
        let wrapped = wrap_antibody(&record, 0, &sorted_probes, &fr);
        assert!(!wrapped.is_conf_mapped_unique_txomic());
    }

    // ─── LocalAlignedRead::read_id ────────────────────────────────────────────

    #[test]
    fn localalignedread_read_id_uses_local_idx_as_index() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"AAAA");
        let record = minimal_aligned_read(0, umi, 0);
        let rid1 = wrap_gex(&record, 7, &sorted_probes, &fr).read_id();
        let rid2 = wrap_gex(&record, 8, &sorted_probes, &fr).read_id();
        // Higher local_idx should sort higher (empty data, falls back to index).
        assert!(rid1 < rid2);
    }

    // ─── LocalAlignedRead::library_id ─────────────────────────────────────────

    #[test]
    fn localalignedread_library_id_returns_record_field() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"AAAA");
        // library_id=0 is GEX; the lib_types vec must have index 0 = GEX.
        let record = minimal_aligned_read(0, umi, 0);
        let wrapped = wrap_gex(&record, 0, &sorted_probes, &fr);
        // chunks arg is ignored; library_id comes from record.library_id.
        assert_eq!(wrapped.library_id(&[]), 0u16);
    }

    // ─── LocalAlignedRead::umi_correction_unit ────────────────────────────────

    #[test]
    fn localalignedread_gex_correction_unit_is_probe() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"AAAA");
        // feature_or_probe_idx=1 for a GEX read (probe index 1)
        let record = minimal_aligned_read(1, umi, 0);
        let wrapped = wrap_gex(&record, 0, &sorted_probes, &fr);
        assert_eq!(
            wrapped.umi_correction_unit(&fr, None),
            Some(UmiCorrectionUnit::Probe {
                probe_idx: 1,
                feature_idx: 0
            })
        );
    }

    #[test]
    fn localalignedread_antibody_correction_unit_is_gene() {
        let fr = minimal_feature_reference();
        let (psr, _f) = minimal_probe_set_reference();
        let sorted_probes = psr.sorted_probes();
        let umi = UmiSeq::from_bytes(b"AAAA");
        let record = minimal_aligned_read(0, umi, 0);
        let wrapped = wrap_antibody(&record, 0, &sorted_probes, &fr);
        assert_eq!(
            wrapped.umi_correction_unit(&fr, Some(&psr)),
            Some(UmiCorrectionUnit::Feature(0))
        );
    }
}
