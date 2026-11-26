use crate::aligner::BarcodeSummary;
use anyhow::Result;
use barcode::Barcode;
use cr_types::{
    GenomeName, LibraryType, MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR, MAPQ_HALF_MAPPED,
    MAPQ_SPLIT_MAPPED, Probe, RnaRead,
};
use itertools::Itertools;
use json_report_derive::JsonReport;
use metric::{
    CountMetric, JsonReport, JsonReporter, MeanMetric, Metric, PercentMetric, ToMetricPrefix,
    TxHashMap,
};
use metric_derive::Metric;
use serde::{Deserialize, Serialize};
use shardio::ShardSender;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashSet};
use std::convert::From;
use std::fmt;
use std::fs::File;
use std::io::{BufWriter, Write};
use strum::{Display, EnumIter, IntoEnumIterator};
use transcriptome::Gene;
use tx_annotation::{
    AnnotatedReadVisitor, AnnotationInfo, AnnotationRegion, DupInfo, ReadAnnotations,
    walk_read_annotation,
};

/// The genome name used for multi-genome metrics.
pub const MULTI_GENOME: &str = "multi";

fn distinct_pair<T: Copy + Eq>(first: Option<T>, second: Option<T>) -> impl Iterator<Item = T> {
    first
        .into_iter()
        .chain(second.filter(|value| Some(*value) != first))
}

#[derive(Copy, Clone, PartialEq, Eq, Serialize, Deserialize, Display, EnumIter, Hash)]
#[strum(serialize_all = "snake_case")]
pub enum MappingRegion {
    Genome,
    Transcriptome,
    Exonic,
    Intronic,
    Intergenic,
}

impl From<AnnotationRegion> for MappingRegion {
    fn from(item: AnnotationRegion) -> Self {
        match item {
            AnnotationRegion::Exonic => MappingRegion::Exonic,
            AnnotationRegion::Intronic => MappingRegion::Intronic,
            AnnotationRegion::Intergenic => MappingRegion::Intergenic,
        }
    }
}

#[derive(Serialize, Deserialize, Clone, Hash, PartialEq, Eq)]
pub struct GenomeMapping {
    pub genome: GenomeName,
    pub region: MappingRegion,
}

impl GenomeMapping {
    fn new(genome: GenomeName, region: MappingRegion) -> Self {
        GenomeMapping { genome, region }
    }
    fn multi(region: MappingRegion) -> Self {
        GenomeMapping::new(MULTI_GENOME.into(), region)
    }
}

impl fmt::Display for GenomeMapping {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}_{}", self.genome, self.region)
    }
}

impl ToMetricPrefix for GenomeMapping {
    fn to_metric_prefix(&self) -> Option<String> {
        Some(self.to_string())
    }
}

// When there is a target set, a read is targeted if it is annotated
// with at least one targeted gene, and untargeted otherwise
#[derive(Copy, Clone, PartialEq, Eq, Serialize, Deserialize, Display, EnumIter, Hash)]
#[strum(serialize_all = "snake_case")]
pub enum TargetingStatus {
    Targeted,
    Untargeted,
}

// When there is a target set, each read is bucketed for metrics
// based on genomic/transcriptomic alignment and targeting status
#[derive(Serialize, Deserialize, Clone, Hash, PartialEq, Eq)]
struct TargetedMapping {
    genome: GenomeName,
    region: MappingRegion,
    targeting: TargetingStatus,
}

impl TargetedMapping {
    fn new(genome: GenomeName, region: MappingRegion, targeting: TargetingStatus) -> Self {
        TargetedMapping {
            genome,
            region,
            targeting,
        }
    }
    fn multi(region: MappingRegion, targeting: TargetingStatus) -> Self {
        TargetedMapping::new(MULTI_GENOME.into(), region, targeting)
    }
}

impl fmt::Display for TargetedMapping {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}_{}_{}", self.genome, self.region, self.targeting)
    }
}

impl ToMetricPrefix for TargetedMapping {
    fn to_metric_prefix(&self) -> Option<String> {
        Some(self.to_string())
    }
}

/// Each AlignAndCountVisitor processes one library type
pub struct AlignAndCountVisitor {
    /// Buffer to store metrics for the current barcode
    metrics: VisitorMetrics,
    /// The visitor is expected to process a single library type
    library_type: LibraryType,
    /// If targeted, the set of genes which are on target
    target_genes: Option<HashSet<Gene>>,
    pub barcode_summaries: Option<Vec<BarcodeSummary>>,
    pub last_barcode: Option<Barcode>,
    metrics_sender: ShardSender<BarcodeMetrics, LibFeatThenBarcodeOrder>,
}

impl AlignAndCountVisitor {
    pub fn new(
        library_type: LibraryType,
        metrics_sender: ShardSender<BarcodeMetrics, LibFeatThenBarcodeOrder>,
        target_genes: Option<HashSet<Gene>>,
        is_spatial: bool,
    ) -> Self {
        AlignAndCountVisitor {
            metrics: VisitorMetrics::default(),
            library_type,
            target_genes,
            barcode_summaries: (!is_spatial).then_some(vec![]),
            last_barcode: None,
            metrics_sender,
        }
    }

    fn final_send(&mut self) -> Result<()> {
        if let Some(bc) = self.last_barcode {
            self.metrics_sender.send(BarcodeMetrics {
                barcode: bc.into(),
                library_type: self.library_type,
                metrics: self.metrics.clone(),
            })?;
        }
        self.metrics_sender.finished()?;
        self.last_barcode = None;
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        self.final_send()
    }
}

impl Drop for AlignAndCountVisitor {
    fn drop(&mut self) {
        self.final_send().unwrap();
    }
}

/// One `per_barcode_metrics` shard row: the alignment metrics accumulated for a
/// single (barcode, library type).
#[derive(Serialize, Deserialize, Clone)]
pub struct BarcodeMetrics {
    /// The barcode, or `Invalid` for the aggregate no-barcode row.
    pub barcode: BarcodeKind,
    /// The library the metrics were accumulated over.
    pub library_type: LibraryType,
    /// The accumulated counters.
    pub metrics: VisitorMetrics,
}

impl BarcodeMetrics {
    /// Write the GEX `per_barcode_metrics.csv` header row.
    pub fn to_csv_header(genomes: &[GenomeName], stream: &mut BufWriter<File>) -> Result<()> {
        let mut per_genome_metrics = [
            "mapped_reads",
            "conf_reads",
            "ontarget_reads",
            "offtarget_reads",
            "conf_ontarget_reads",
            "conf_offtarget_reads",
            "conf_intergenic_reads",
            "conf_exonic_reads",
            "conf_intronic_reads",
        ]
        .map(String::from)
        .to_vec();
        for region in ["exonic", "intronic"] {
            per_genome_metrics.push(format!("conf_{region}_unique_reads"));
            per_genome_metrics.push(format!("conf_{region}_antisense_reads"));
            per_genome_metrics.push(format!("conf_{region}_low_support_umi_reads"));
            per_genome_metrics.push(format!("conf_{region}_dup_reads"));
            per_genome_metrics.push(format!("{region}_umis"));
        }
        per_genome_metrics.push("conf_txomic_unique_reads".to_string());
        let mut header = [
            "barcode",
            "sequenced_reads",
            "barcode_corrected_sequenced_reads",
            "raw_reads",
        ]
        .map(String::from)
        .to_vec();
        header.reserve_exact(1 + per_genome_metrics.len() * genomes.len());
        for genome in genomes {
            for metric in &per_genome_metrics {
                header.push(format!("{metric}_{genome}"));
            }
        }
        header.push("mean_insert_size".to_string());
        Ok(writeln!(stream, "{}", header.join(","))?)
    }

    /// Write this row to `per_barcode_metrics.csv`. Non-GEX rows are skipped.
    pub fn to_csv_row(&self, genomes: &[GenomeName], stream: &mut BufWriter<File>) -> Result<()> {
        if self.library_type != LibraryType::Gex {
            return Ok(());
        }

        let bc_string = match self.barcode {
            BarcodeKind::Valid(bc) => bc.to_string(),
            BarcodeKind::Invalid => String::from("NO_BARCODE"),
        };
        let mut csv_row = vec![
            bc_string,
            self.metrics.total_reads.count().to_string(),
            self.metrics
                .barcode_corrected_sequenced_reads
                .count()
                .to_string(),
            self.metrics.total_reads.count().to_string(),
        ];
        let zero_count = CountMetric::default();
        for genome in genomes {
            let per_genome_mapping_metrics = self
                .metrics
                .per_genome_mapping
                .get(&GenomeMapping {
                    genome: genome.clone(),
                    region: MappingRegion::Genome,
                })
                .cloned()
                .unwrap_or_default();
            // mapped_reads
            csv_row.push(per_genome_mapping_metrics.mapped.count().to_string());

            // conf reads
            csv_row.push(per_genome_mapping_metrics.conf_mapped.count().to_string());

            // on and off target mapped and conf_mapped reads
            for which_metric in [
                |m: &PerMappingStatusMetrics| m.mapped,
                |m: &PerMappingStatusMetrics| m.conf_mapped,
            ] {
                for targeting in [TargetingStatus::Targeted, TargetingStatus::Untargeted] {
                    csv_row.push(
                        self.metrics
                            .per_targeted_mapping
                            .get(&TargetedMapping {
                                genome: genome.clone(),
                                region: MappingRegion::Transcriptome,
                                targeting,
                            })
                            .map_or(zero_count, which_metric)
                            .count()
                            .to_string(),
                    );
                }
            }

            // conf <region> reads
            for region in [
                MappingRegion::Intergenic,
                MappingRegion::Exonic,
                MappingRegion::Intronic,
            ] {
                csv_row.push(
                    self.metrics
                        .per_genome_mapping
                        .get(&GenomeMapping {
                            genome: genome.clone(),
                            region,
                        })
                        .map_or(zero_count, |m| m.conf_mapped)
                        .count()
                        .to_string(),
                );
            }

            // region metrics
            for region in [AnnotationRegion::Exonic, AnnotationRegion::Intronic] {
                let PerGenomeAnnotationRegionMetrics {
                    conf_mapped_unique_region,
                    low_support_umi_region,
                    dup_reads_region,
                    antisense_region,
                    umis_region,
                    ..
                } = self
                    .metrics
                    .per_genome_annotation_region
                    .get(&GenomeAnnotationRegion {
                        genome: genome.clone(),
                        region,
                    })
                    .cloned()
                    .unwrap_or_default();

                csv_row.push(conf_mapped_unique_region.count().to_string());
                csv_row.push(antisense_region.count().to_string());
                csv_row.push(low_support_umi_region.count().to_string());
                csv_row.push(dup_reads_region.count().to_string());
                csv_row.push(umis_region.count().to_string());
            }
            csv_row.push(
                self.metrics
                    .per_genome_name
                    .get(genome)
                    .map_or(zero_count, |f| f.txomic_unique)
                    .count()
                    .to_string(),
            );
        }
        // insert sizes
        let insert_size_string = format!("{:?}", self.metrics.insert_sizes.mean());
        csv_row.push(insert_size_string);
        Ok(writeln!(stream, "{}", csv_row.join(","))?)
    }
}
/// Metrics are sorted by library features and then by barcode.
pub struct LibFeatThenBarcodeOrder;
impl shardio::SortKey<BarcodeMetrics> for LibFeatThenBarcodeOrder {
    type Key = (LibraryType, BarcodeKind);
    fn sort_key(barcode_metrics: &BarcodeMetrics) -> Cow<'_, Self::Key> {
        Cow::Owned((barcode_metrics.library_type, barcode_metrics.barcode))
    }
}

/// The barcode a `BarcodeMetrics` row is keyed on. Every read without a valid
/// barcode collates into the single `Invalid` row.
#[derive(Serialize, Deserialize, Clone, Copy, PartialOrd, Ord, PartialEq, Eq, Hash)]
pub enum BarcodeKind {
    /// A whitelist-valid barcode.
    Valid(Barcode),
    /// Any read whose barcode is not whitelist-valid.
    Invalid,
}

impl From<Barcode> for BarcodeKind {
    fn from(barcode: Barcode) -> BarcodeKind {
        if barcode.is_valid() {
            BarcodeKind::Valid(barcode)
        } else {
            BarcodeKind::Invalid
        }
    }
}

#[derive(Serialize, Deserialize, Clone, Hash, PartialEq, Eq)]
pub struct GenomeAnnotationRegion {
    pub genome: GenomeName,
    pub region: AnnotationRegion,
}

impl GenomeAnnotationRegion {
    pub(crate) fn new(genome: GenomeName, region: AnnotationRegion) -> Self {
        GenomeAnnotationRegion { genome, region }
    }
}

#[derive(Clone, Default, Serialize, Deserialize, Metric)]
pub struct PerGenomeNameMetrics {
    antisense: CountMetric,
    txomic_unique: CountMetric,
    /// Total UMI counts
    pub umi_counts: CountMetric,
    /// Total reads that contributed to UMI counts.
    pub usable_reads: CountMetric,
}

#[derive(Clone, Default, Serialize, Deserialize, Metric)]
struct PerGenomeAnnotationRegionMetrics {
    conf_mapped_unique_region: CountMetric,
    low_support_umi_region: CountMetric,
    filtered_target_umi_region: CountMetric,
    dup_reads_region: CountMetric,
    antisense_region: CountMetric,
    umis_region: CountMetric,
}

#[derive(Clone, Default, Serialize, Deserialize, Metric)]
pub struct PerMappingStatusMetrics {
    /// Mapped reads
    mapped: CountMetric,

    /// Confidently mapped reads
    conf_mapped: CountMetric,

    /// Confidently mapped reads with a valid barcode
    conf_mapped_bc: CountMetric,

    /// Half-mapped probe reads (MAPQ = 1)
    pub half_mapped: CountMetric,

    /// Split-mapped probe reads (MAPQ = 3)
    pub split_mapped: CountMetric,

    /// LHS and RHS map, but the gap sequence is not within max error of expected gap(MAPQ = 5)
    pub gap_mapped_not_within_max_error: CountMetric,

    /// Reads rescued by the Smith-Waterman fallback path. These are a subset of
    /// the MAPQ = 255 confidently-mapped reads.
    fallback_rescue: CountMetric,
}

impl PerMappingStatusMetrics {
    /// Emit every counter under `prefix` into a flat `name -> value` sink.
    ///
    /// A helper for [`VisitorMetrics::flat_counters`], and used only by the
    /// align-first / sort-first per-barcode metric comparison.
    ///
    /// Destructured exhaustively: a new counter on this struct is a compile
    /// error here until it is projected, so the sink cannot silently lose a
    /// field.
    ///
    /// TODO: delete along with [`VisitorMetrics::flat_counters`] once the
    /// align-first per-barcode metric comparison is retired.
    fn put_flat(&self, prefix: &str, put: &mut impl FnMut(String, i64)) {
        let Self {
            mapped,
            conf_mapped,
            conf_mapped_bc,
            half_mapped,
            split_mapped,
            gap_mapped_not_within_max_error,
            fallback_rescue,
        } = self;
        put(format!("{prefix}/mapped"), mapped.count());
        put(format!("{prefix}/conf_mapped"), conf_mapped.count());
        put(format!("{prefix}/conf_mapped_bc"), conf_mapped_bc.count());
        put(format!("{prefix}/half_mapped"), half_mapped.count());
        put(format!("{prefix}/split_mapped"), split_mapped.count());
        put(
            format!("{prefix}/gap_mapped_not_within_max_error"),
            gap_mapped_not_within_max_error.count(),
        );
        put(format!("{prefix}/fallback_rescue"), fallback_rescue.count());
    }
}

/// How a feature-barcode read's extracted barcode resolved against the whitelist.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum FeatureExtraction {
    /// Extracted feature matched the whitelist exactly.
    Exact,
    /// Extracted feature was corrected to a different whitelist entry.
    Corrected,
    /// Extracted feature could not be resolved to a whitelist entry.
    Invalid,
}

/// The alignment counters accumulated over one (barcode, library type).
#[derive(Clone, Default, Metric, Serialize, Deserialize)]
pub struct VisitorMetrics {
    /// Number of sequenced reads where the raw barcode was corrected
    pub barcode_corrected_sequenced_reads: CountMetric,
    /// Number of reads
    pub total_reads: CountMetric,
    /// Reads not mapped to any of the genomes
    pub unmapped_reads: CountMetric,
    /// Total number or reads with a valid barcode where the UMI was corrected
    /// TODO: Not sure if we are intentionally conditioning on reads with valid barcodes
    corrected_umi_reads: CountMetric,
    /// Total number of reads with a valid barcode where the UMI was marked as low support
    low_support_umi_reads: CountMetric,
    candidate_dup_reads: CountMetric,
    /// Candidate dup reads which are not used for UMI counts
    dup_reads: CountMetric,
    /// Feature barcode metrics
    corrected_feature_bc_reads: CountMetric,
    extracted_feature_bc_reads: CountMetric,
    invalid_feature_bc_reads: CountMetric,
    total_feature_bc_reads: CountMetric,
    // Per-barcode insert sizes
    insert_sizes: MeanMetric,
    /// Number of reads that match the template-switching oligo (TSO) sequence.
    tso_reads: CountMetric,
    /// Per-genome UMI, usable-read, antisense and transcriptome-unique tallies.
    pub per_genome_name: TxHashMap<GenomeName, PerGenomeNameMetrics>,
    // Additional metrics split by region needed for per barcode metrics
    per_genome_annotation_region:
        TxHashMap<GenomeAnnotationRegion, PerGenomeAnnotationRegionMetrics>,
    /// Per-(genome, mapping region) mapping-status tallies.
    pub per_genome_mapping: TxHashMap<GenomeMapping, PerMappingStatusMetrics>,
    /// Additional metrics split by targeting status
    per_targeted_mapping: TxHashMap<TargetedMapping, PerMappingStatusMetrics>,
    /// Fraction of reads with a valid UMI among the reads that have a valid barcode
    good_umi_with_good_bc: PercentMetric,
    /// Total UMI counts
    pub umi_counts: i64,
    /// Total reads that contributed to UMI counts.
    pub usable_reads: i64,
}

/// The confidently-mapped gene of one read, plus the tallies that hang off the
/// same visitor callback: the targeting decision, the unique annotation region,
/// the transcriptome-unique bit and the insert size.
pub(crate) struct ConfMappedGene<'a> {
    /// The genome the read confidently mapped to.
    pub genome: &'a GenomeName,
    /// The gene the read confidently mapped to.
    pub gene: &'a Gene,
    /// The on-target gene set, when the library is targeted.
    pub target_genes: Option<&'a HashSet<Gene>>,
    /// The read's unique annotation region, when it has one.
    pub conf_mapped_region: Option<AnnotationRegion>,
    /// Whether the read maps uniquely to the transcriptome.
    pub is_conf_mapped_unique_txomic: bool,
    /// The read's insert size, when paired-end and measurable.
    pub insert_size: Option<i64>,
}

impl VisitorMetrics {
    fn increment_mapped(
        &mut self,
        genome_mapping: GenomeMapping,
        mapq: u8,
        is_fallback_rescue: bool,
    ) {
        let metric = self.per_genome_mapping.entry(genome_mapping).or_default();
        metric.mapped.increment();

        match mapq {
            MAPQ_HALF_MAPPED => metric.half_mapped.increment(),
            MAPQ_SPLIT_MAPPED => metric.split_mapped.increment(),
            MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR => {
                metric.gap_mapped_not_within_max_error.increment();
            }
            _ => (),
        };
        if is_fallback_rescue {
            metric.fallback_rescue.increment();
        }
    }

    fn increment_conf_mapped(&mut self, barcode_is_valid: bool, genome_mapping: GenomeMapping) {
        let entry = self.per_genome_mapping.entry(genome_mapping).or_default();
        if barcode_is_valid {
            entry.conf_mapped_bc.increment();
        }
        entry.conf_mapped.increment();
    }

    fn increment_mapped_targeting(
        &mut self,
        targeted_mapping: TargetedMapping,
        mapq: u8,
        is_fallback_rescue: bool,
    ) {
        let metric = self
            .per_targeted_mapping
            .entry(targeted_mapping)
            .or_default();
        metric.mapped.increment();

        match mapq {
            MAPQ_HALF_MAPPED => metric.half_mapped.increment(),
            MAPQ_SPLIT_MAPPED => metric.split_mapped.increment(),
            MAPQ_GAP_MAPPED_NOT_WITHIN_MAX_ERR => {
                metric.gap_mapped_not_within_max_error.increment();
            }
            _ => (),
        }
        if is_fallback_rescue {
            metric.fallback_rescue.increment();
        }
    }

    fn increment_conf_mapped_targeting(
        &mut self,
        barcode_is_valid: bool,
        targeted_mapping: TargetedMapping,
    ) {
        let entry = self
            .per_targeted_mapping
            .entry(targeted_mapping)
            .or_default();
        if barcode_is_valid {
            entry.conf_mapped_bc.increment();
        }
        entry.conf_mapped.increment();
    }

    /// Tally one read into `total_reads`, and into
    /// `barcode_corrected_sequenced_reads` when its barcode was corrected.
    ///
    /// Exactly one caller per read owns this; it is the sole writer of
    /// `total_reads`.
    pub(crate) fn observe_every_read(&mut self, barcode_was_corrected: bool) {
        self.total_reads.increment();
        if barcode_was_corrected {
            self.barcode_corrected_sequenced_reads.increment();
        }
    }

    /// Tally a read that mapped to no genome.
    pub(crate) fn observe_unmapped_read(&mut self) {
        self.unmapped_reads.increment();
    }

    /// Tally the genome(s) a mapped read aligned to, into the `Genome` mapping
    /// region — once per distinct genome plus once into the `multi` aggregate.
    pub(crate) fn observe_mapped_read_genomes(
        &mut self,
        genomes: &HashSet<&GenomeName>,
        mapq: u8,
        is_fallback_rescue: bool,
    ) {
        if !genomes.is_empty() {
            self.increment_mapped(
                GenomeMapping::multi(MappingRegion::Genome),
                mapq,
                is_fallback_rescue,
            );
        }
        for genome in genomes {
            self.increment_mapped(
                GenomeMapping::new((*genome).clone(), MappingRegion::Genome),
                mapq,
                is_fallback_rescue,
            );
        }
    }

    /// Tally the (genome, gene) pairs a mapped read aligned to, into the
    /// `Transcriptome` mapping region and, when a target-gene set is supplied,
    /// into the targeting buckets.
    ///
    /// `genes` is deduplicated on value, so two distinct probes for one gene
    /// contribute a single increment.
    pub(crate) fn observe_mapped_read_genes(
        &mut self,
        genes: &HashSet<(&GenomeName, &Gene)>,
        target_genes: Option<&HashSet<Gene>>,
        mapq: u8,
        is_fallback_rescue: bool,
    ) {
        let genomes: HashSet<_> = genes.iter().copied().map(|(g, _)| g).collect();
        if !genomes.is_empty() {
            self.increment_mapped(
                GenomeMapping::multi(MappingRegion::Transcriptome),
                mapq,
                is_fallback_rescue,
            );
        }
        for &genome in &genomes {
            self.increment_mapped(
                GenomeMapping::new(genome.clone(), MappingRegion::Transcriptome),
                mapq,
                is_fallback_rescue,
            );
        }
        if let Some(target_genes) = target_genes {
            // If mapped to more than one gene, count on-target if at least one gene is targeted
            let is_targeted = genes.iter().any(|(_, g)| target_genes.contains(g));
            let targeting = if is_targeted {
                TargetingStatus::Targeted
            } else {
                TargetingStatus::Untargeted
            };
            if !genomes.is_empty() {
                self.increment_mapped_targeting(
                    TargetedMapping::multi(MappingRegion::Transcriptome, targeting),
                    mapq,
                    is_fallback_rescue,
                );
            };
            for genome in genomes {
                self.increment_mapped_targeting(
                    TargetedMapping::new(genome.clone(), MappingRegion::Transcriptome, targeting),
                    mapq,
                    is_fallback_rescue,
                );
            }
        }
    }

    /// Tally the (genome, annotation region) pairs a mapped read aligned to.
    pub(crate) fn observe_mapped_read_regions(
        &mut self,
        genome_regions: &HashSet<(&GenomeName, AnnotationRegion)>,
        mapq: u8,
        is_fallback_rescue: bool,
    ) {
        for region in genome_regions.iter().map(|&(_g, r)| r).unique() {
            self.increment_mapped(
                GenomeMapping::multi(region.into()),
                mapq,
                is_fallback_rescue,
            );
        }
        for &(genome, region) in genome_regions {
            self.increment_mapped(
                GenomeMapping::new(genome.clone(), region.into()),
                mapq,
                is_fallback_rescue,
            );
        }
    }

    /// Tally a probe-mapped read without allocating per-read deduplication sets.
    pub(crate) fn observe_mapped_probes(
        &mut self,
        lhs: Option<&Probe>,
        rhs: Option<&Probe>,
        target_genes: Option<&HashSet<Gene>>,
        mapq: u8,
        is_fallback_rescue: bool,
    ) {
        debug_assert!(lhs.is_some() || rhs.is_some());

        self.increment_mapped(
            GenomeMapping::multi(MappingRegion::Genome),
            mapq,
            is_fallback_rescue,
        );
        for genome in distinct_pair(lhs.map(|p| &p.genome), rhs.map(|p| &p.genome)) {
            self.increment_mapped(
                GenomeMapping::new(genome.clone(), MappingRegion::Genome),
                mapq,
                is_fallback_rescue,
            );
        }

        self.increment_mapped(
            GenomeMapping::multi(MappingRegion::Transcriptome),
            mapq,
            is_fallback_rescue,
        );
        for genome in distinct_pair(lhs.map(|p| &p.genome), rhs.map(|p| &p.genome)) {
            self.increment_mapped(
                GenomeMapping::new(genome.clone(), MappingRegion::Transcriptome),
                mapq,
                is_fallback_rescue,
            );
        }

        if let Some(target_genes) = target_genes {
            let is_targeted = distinct_pair(
                lhs.map(|p| (&p.genome, &p.gene)),
                rhs.map(|p| (&p.genome, &p.gene)),
            )
            .any(|(_, gene)| target_genes.contains(gene));
            let targeting = if is_targeted {
                TargetingStatus::Targeted
            } else {
                TargetingStatus::Untargeted
            };
            self.increment_mapped_targeting(
                TargetedMapping::multi(MappingRegion::Transcriptome, targeting),
                mapq,
                is_fallback_rescue,
            );
            for genome in distinct_pair(lhs.map(|p| &p.genome), rhs.map(|p| &p.genome)) {
                self.increment_mapped_targeting(
                    TargetedMapping::new(genome.clone(), MappingRegion::Transcriptome, targeting),
                    mapq,
                    is_fallback_rescue,
                );
            }
        }

        self.increment_mapped(
            GenomeMapping::multi(MappingRegion::Exonic),
            mapq,
            is_fallback_rescue,
        );
        for genome in distinct_pair(lhs.map(|p| &p.genome), rhs.map(|p| &p.genome)) {
            self.increment_mapped(
                GenomeMapping::new(genome.clone(), MappingRegion::Exonic),
                mapq,
                is_fallback_rescue,
            );
        }
    }

    /// Tally a confidently-mapped read's genome.
    pub(crate) fn observe_conf_mapped_read_genome(
        &mut self,
        barcode_is_valid: bool,
        genome: &GenomeName,
    ) {
        self.increment_conf_mapped(
            barcode_is_valid,
            GenomeMapping::multi(MappingRegion::Genome),
        );
        self.increment_conf_mapped(
            barcode_is_valid,
            GenomeMapping::new(genome.clone(), MappingRegion::Genome),
        );
    }

    /// Tally a confidently-mapped read's gene, along with the targeting,
    /// unique-region, transcriptome-unique and insert-size tallies that hang off
    /// the same callback.
    pub(crate) fn observe_conf_mapped_read_gene(
        &mut self,
        barcode_is_valid: bool,
        ConfMappedGene {
            genome,
            gene,
            target_genes,
            conf_mapped_region,
            is_conf_mapped_unique_txomic,
            insert_size,
        }: ConfMappedGene<'_>,
    ) {
        self.increment_conf_mapped(
            barcode_is_valid,
            GenomeMapping::multi(MappingRegion::Transcriptome),
        );
        self.increment_conf_mapped(
            barcode_is_valid,
            GenomeMapping::new(genome.clone(), MappingRegion::Transcriptome),
        );
        if let Some(target_genes) = target_genes {
            let targeting = if target_genes.contains(gene) {
                TargetingStatus::Targeted
            } else {
                TargetingStatus::Untargeted
            };
            self.increment_conf_mapped_targeting(
                barcode_is_valid,
                TargetedMapping::multi(MappingRegion::Transcriptome, targeting),
            );
            self.increment_conf_mapped_targeting(
                barcode_is_valid,
                TargetedMapping::new(genome.clone(), MappingRegion::Transcriptome, targeting),
            );
        }
        if let Some(region) = conf_mapped_region {
            self.per_genome_annotation_region
                .entry(GenomeAnnotationRegion::new(genome.clone(), region))
                .or_default()
                .conf_mapped_unique_region
                .increment();
        }
        if is_conf_mapped_unique_txomic {
            for g in [genome.clone(), MULTI_GENOME.into()] {
                self.per_genome_name
                    .entry(g)
                    .or_default()
                    .txomic_unique
                    .increment();
            }
        }
        if let Some(insert_size) = insert_size {
            self.insert_sizes.record(insert_size as f64);
        }
    }

    /// Tally a confidently-mapped read's annotation region.
    pub(crate) fn observe_conf_mapped_read_region(
        &mut self,
        barcode_is_valid: bool,
        genome: &GenomeName,
        region: AnnotationRegion,
    ) {
        self.increment_conf_mapped(barcode_is_valid, GenomeMapping::multi(region.into()));
        self.increment_conf_mapped(
            barcode_is_valid,
            GenomeMapping::new(genome.clone(), region.into()),
        );
    }

    /// Tally a feature-barcode read's extraction outcome. `None` is a read whose
    /// feature barcode was not extracted at all.
    pub(crate) fn observe_feature_read(&mut self, extraction: Option<FeatureExtraction>) {
        self.total_feature_bc_reads.increment();
        let Some(extraction) = extraction else {
            return;
        };
        self.extracted_feature_bc_reads.increment();
        match extraction {
            FeatureExtraction::Corrected => self.corrected_feature_bc_reads.increment(),
            FeatureExtraction::Invalid => self.invalid_feature_bc_reads.increment(),
            FeatureExtraction::Exact => (),
        }
    }

    /// Tally a valid UMI on a valid-barcode read.
    pub(crate) fn observe_valid_umi(&mut self) {
        self.good_umi_with_good_bc.increment(true);
    }

    /// Tally an invalid UMI on a valid-barcode read.
    pub(crate) fn observe_invalid_umi(&mut self) {
        self.good_umi_with_good_bc.increment(false);
    }

    /// A flat `name -> value` projection of every counter this struct holds,
    /// including the struct-keyed per-genome / per-region / per-targeting maps.
    ///
    /// This exists solely so that the `count_slfe_diff` development binary can
    /// compare the per-barcode metrics produced by the align-first and
    /// sort-first code paths counter-by-counter. Nothing in the pipeline itself
    /// consumes it; the pipeline reports these metrics through [`JsonReport`].
    ///
    /// This is deliberately not the `JsonReport` projection: that one collapses
    /// [`PercentMetric`] and [`MeanMetric`] into a single ratio, whereas a
    /// per-barcode comparison needs the numerator and denominator separately in
    /// order to localize where the two paths diverge.
    ///
    /// The struct is destructured exhaustively, so adding a counter to
    /// [`VisitorMetrics`] is a compile error here until it is projected. The
    /// projection can therefore never silently stop covering a field.
    ///
    /// TODO: delete this, [`PerMappingStatusMetrics::put_flat`] and the
    /// `cr_lib` re-exports that exist to reach them, once the align-first
    /// per-barcode metric comparison is retired.
    pub fn flat_counters(&self) -> BTreeMap<String, i64> {
        let Self {
            barcode_corrected_sequenced_reads,
            total_reads,
            unmapped_reads,
            corrected_umi_reads,
            low_support_umi_reads,
            candidate_dup_reads,
            dup_reads,
            corrected_feature_bc_reads,
            extracted_feature_bc_reads,
            invalid_feature_bc_reads,
            total_feature_bc_reads,
            insert_sizes,
            tso_reads,
            per_genome_name,
            per_genome_annotation_region,
            per_genome_mapping,
            per_targeted_mapping,
            good_umi_with_good_bc,
            umi_counts,
            usable_reads,
        } = self;

        let mut out = BTreeMap::new();
        let mut put = |k: String, v: i64| {
            out.insert(k, v);
        };
        put(
            "barcode_corrected_sequenced_reads".to_string(),
            barcode_corrected_sequenced_reads.count(),
        );
        put("total_reads".to_string(), total_reads.count());
        put("unmapped_reads".to_string(), unmapped_reads.count());
        put(
            "corrected_umi_reads".to_string(),
            corrected_umi_reads.count(),
        );
        put(
            "low_support_umi_reads".to_string(),
            low_support_umi_reads.count(),
        );
        put(
            "candidate_dup_reads".to_string(),
            candidate_dup_reads.count(),
        );
        put("dup_reads".to_string(), dup_reads.count());
        put(
            "corrected_feature_bc_reads".to_string(),
            corrected_feature_bc_reads.count(),
        );
        put(
            "extracted_feature_bc_reads".to_string(),
            extracted_feature_bc_reads.count(),
        );
        put(
            "invalid_feature_bc_reads".to_string(),
            invalid_feature_bc_reads.count(),
        );
        put(
            "total_feature_bc_reads".to_string(),
            total_feature_bc_reads.count(),
        );
        put(
            "insert_sizes_denominator".to_string(),
            insert_sizes.denominator() as i64,
        );
        put(
            "insert_sizes_numerator".to_string(),
            insert_sizes.numerator() as i64,
        );
        put("tso_reads".to_string(), tso_reads.count());
        put(
            "good_umi_with_good_bc_numerator".to_string(),
            good_umi_with_good_bc.numerator.count(),
        );
        put(
            "good_umi_with_good_bc_denominator".to_string(),
            good_umi_with_good_bc.denominator.count(),
        );
        put("umi_counts".to_string(), *umi_counts);
        put("usable_reads".to_string(), *usable_reads);

        for (genome, m) in per_genome_name {
            let p = format!("per_genome_name/{genome}");
            put(format!("{p}/antisense"), m.antisense.count());
            put(format!("{p}/txomic_unique"), m.txomic_unique.count());
            put(format!("{p}/umi_counts"), m.umi_counts.count());
            put(format!("{p}/usable_reads"), m.usable_reads.count());
        }
        for (key, m) in per_genome_annotation_region {
            let p = format!(
                "per_genome_annotation_region/{}/{:?}",
                key.genome, key.region
            );
            put(
                format!("{p}/conf_mapped_unique_region"),
                m.conf_mapped_unique_region.count(),
            );
            put(
                format!("{p}/low_support_umi_region"),
                m.low_support_umi_region.count(),
            );
            put(
                format!("{p}/filtered_target_umi_region"),
                m.filtered_target_umi_region.count(),
            );
            put(format!("{p}/dup_reads_region"), m.dup_reads_region.count());
            put(format!("{p}/antisense_region"), m.antisense_region.count());
            put(format!("{p}/umis_region"), m.umis_region.count());
        }
        for (key, m) in per_genome_mapping {
            m.put_flat(&format!("per_genome_mapping/{key}"), &mut put);
        }
        for (key, m) in per_targeted_mapping {
            m.put_flat(&format!("per_targeted_mapping/{key}"), &mut put);
        }
        out
    }

    /// Collapse these counters into the JSON metric report for `library_type`.
    pub fn make_report(
        self,
        library_type: LibraryType,
        genomes: &[GenomeName],
        has_targeted_gex: bool,
    ) -> JsonReporter {
        match library_type {
            LibraryType::Gex => {
                AlignCountReport::Gex(GexReport::new(self, genomes, has_targeted_gex))
                    .to_json_reporter()
            }
            LibraryType::FeatureBarcodes(_) => {
                AlignCountReport::Feature(FeatureReport::from(self)).to_json_reporter()
            }
            LibraryType::Vdj(_) | LibraryType::Atac => unreachable!("{library_type}"),
        }
    }

    /// Accumulate the dedup metrics for one `(read, DupInfo)` pair.
    ///
    /// `genome` gates the per-genome UMI/usable-read tallies and `region_key`
    /// (the caller-built genome+region key) gates the region-split tallies;
    /// a caller with no genome/region annotation passes `None` for both, and
    /// only the genome/region-independent scalars are updated. `total_reads` is
    /// not touched here — its owner increments it once per read.
    pub(crate) fn observe_dup_info(
        &mut self,
        dup_info: &DupInfo,
        genome: Option<&GenomeName>,
        region_key: Option<GenomeAnnotationRegion>,
    ) {
        self.corrected_umi_reads += CountMetric::from(dup_info.is_corrected);

        if let Some(umi_count) = dup_info.umi_count() {
            if let Some(genome) = genome {
                for g in [genome.clone(), MULTI_GENOME.into()] {
                    let entry = self.per_genome_name.entry(g).or_default();
                    entry.umi_counts.increment();
                    entry.usable_reads.increment_by(umi_count.read_count);
                }
            }
            self.umi_counts += 1;
            self.usable_reads += umi_count.read_count as i64;
        }

        if dup_info.is_low_support_umi {
            self.low_support_umi_reads.increment();
            if let Some(region_key) = region_key {
                self.per_genome_annotation_region
                    .entry(region_key)
                    .or_default()
                    .low_support_umi_region
                    .increment();
            }
        } else {
            self.candidate_dup_reads.increment();
            self.dup_reads += CountMetric::from(!dup_info.is_umi_count());
            if let Some(region_key) = region_key {
                if dup_info.is_umi_count() {
                    self.per_genome_annotation_region
                        .entry(region_key)
                        .or_default()
                        .umis_region
                        .increment();
                } else {
                    self.per_genome_annotation_region
                        .entry(region_key)
                        .or_default()
                        .dup_reads_region
                        .increment();
                }
            }
        }
    }
}

impl AnnotatedReadVisitor for AlignAndCountVisitor {
    fn visit_mapped_read_genomes(&mut self, ann: &ReadAnnotations, genomes: HashSet<&GenomeName>) {
        self.metrics
            .observe_mapped_read_genomes(&genomes, ann.mapq(), ann.is_fallback_rescue());
    }

    fn visit_mapped_read_genes(
        &mut self,
        ann: &ReadAnnotations,
        genes: HashSet<(&GenomeName, &Gene)>,
    ) {
        self.metrics.observe_mapped_read_genes(
            &genes,
            self.target_genes.as_ref(),
            ann.mapq(),
            ann.is_fallback_rescue(),
        );
    }

    fn visit_mapped_read_regions(
        &mut self,
        ann: &ReadAnnotations,
        genome_regions: HashSet<(&GenomeName, AnnotationRegion)>,
    ) {
        self.metrics.observe_mapped_read_regions(
            &genome_regions,
            ann.mapq(),
            ann.is_fallback_rescue(),
        );
    }

    fn visit_conf_mapped_read_genome(
        &mut self,
        ReadAnnotations { read, .. }: &ReadAnnotations,
        genome: &GenomeName,
    ) {
        self.metrics
            .observe_conf_mapped_read_genome(read.barcode().is_valid(), genome);
    }

    fn visit_conf_mapped_read_gene(
        &mut self,
        annotation: &ReadAnnotations,
        genome: &GenomeName,
        gene: &Gene,
    ) {
        self.metrics.observe_conf_mapped_read_gene(
            annotation.read.barcode().is_valid(),
            ConfMappedGene {
                genome,
                gene,
                target_genes: self.target_genes.as_ref(),
                conf_mapped_region: annotation.primary.conf_mapped_region().map(|(_, r)| r),
                is_conf_mapped_unique_txomic: annotation.primary.is_conf_mapped_unique_txomic(),
                insert_size: annotation.insert_size(),
            },
        );
    }

    fn visit_conf_mapped_read_region(
        &mut self,
        ReadAnnotations { read, .. }: &ReadAnnotations,
        genome: &GenomeName,
        region: AnnotationRegion,
    ) {
        self.metrics
            .observe_conf_mapped_read_region(read.barcode().is_valid(), genome, region);
    }

    fn visit_antisense_conf_mapped_read(&mut self, annotation: &ReadAnnotations) {
        let genome = annotation.conf_mapped_genome().unwrap();
        let region = match annotation.conf_mapped_region() {
            Some(reg) => reg.1,
            // it is possible for conf mapped paired end reads to map to different genomes
            // conf_mapped_region() may return None in that case
            None => {
                return;
            }
        };
        for g in [genome.clone(), MULTI_GENOME.into()] {
            self.metrics
                .per_genome_name
                .entry(g)
                .or_default()
                .antisense
                .increment();
        }
        self.metrics
            .per_genome_annotation_region
            .entry(GenomeAnnotationRegion::new(genome.clone(), region))
            .or_default()
            .antisense_region
            .increment();
    }

    fn visit_every_read(&mut self, read: &RnaRead) {
        self.metrics.observe_every_read(
            read.segmented_barcode
                .is_valid_and_at_least_one_segment_corrected(),
        );
    }

    fn visit_read_annotation(&mut self, annotation: &ReadAnnotations) {
        let barcode = annotation.read.barcode();

        match self.last_barcode {
            // If the barcode has changed, send the metrics for the previous barcode
            Some(last_barcode) if BarcodeKind::from(last_barcode) != BarcodeKind::from(barcode) => {
                if !last_barcode.is_valid() {
                    // This metric is only defined for valid barcodes
                    assert_eq!(self.metrics.good_umi_with_good_bc.denominator.count(), 0);
                }
                self.metrics_sender
                    .send(BarcodeMetrics {
                        barcode: last_barcode.into(),
                        library_type: self.library_type,
                        metrics: self.metrics.clone(),
                    })
                    .expect("Error while sending metrics");
                // Reset metrics for the new barcode
                self.metrics = VisitorMetrics::default();
            }
            Some(_) | None => {}
        };

        if barcode.is_valid() {
            if let Some(bc_summaries) = self.barcode_summaries.as_mut() {
                if self.last_barcode.is_none_or(|x| x != barcode) {
                    // Add a BarcodeSummary element for the first barcode
                    bc_summaries.push(BarcodeSummary::new(barcode.to_string(), self.library_type));
                }
                bc_summaries.last_mut().unwrap().observe(annotation);
            }
            if annotation.umi_info.is_valid {
                self.metrics.observe_valid_umi();
            } else {
                self.metrics.observe_invalid_umi();
            }
        }

        self.last_barcode = Some(barcode);

        debug_assert!(annotation.read.library_type == self.library_type);
        walk_read_annotation(self, annotation);
        self.metrics.tso_reads += CountMetric::from(annotation.matched_tso);
    }

    fn visit_feature_read(&mut self, annotation: &ReadAnnotations) {
        // `is_feature_corrected` / `is_feature_invalid` are only defined for an
        // extracted read; they panic otherwise.
        let extraction = annotation.is_feature_extracted().then(|| {
            if annotation.is_feature_corrected() {
                FeatureExtraction::Corrected
            } else if annotation.is_feature_invalid() {
                FeatureExtraction::Invalid
            } else {
                FeatureExtraction::Exact
            }
        });
        self.metrics.observe_feature_read(extraction);
    }

    fn visit_unmapped_read(&mut self, _: &ReadAnnotations) {
        self.metrics.observe_unmapped_read();
    }

    fn visit_dup_info(&mut self, annotation: &ReadAnnotations, dup_info: &DupInfo) {
        let genome = annotation.conf_mapped_genome();
        let region_key = match (genome, annotation.conf_mapped_region()) {
            (Some(g), Some((_, region))) => Some(GenomeAnnotationRegion::new(g.clone(), region)),
            _ => None,
        };
        self.metrics.observe_dup_info(dup_info, genome, region_key);
    }
}

#[derive(JsonReport)]
struct MappingMetrics {
    antisense_reads: PercentMetric,
}

#[derive(JsonReport)]
struct RegionMetrics {
    /// Mapped reads
    mapped_reads: PercentMetric,

    // Confidently mapped reads
    conf_mapped_reads: PercentMetric,

    // Confidently mapped reads with a valid barcode
    conf_mapped_barcoded_reads: PercentMetric,

    /// Half-mapped probe reads (MAPQ = 1)
    half_mapped_reads: PercentMetric,

    /// Split-mapped probe reads (MAPQ = 3)
    split_mapped_reads: PercentMetric,

    /// LHS and RHS map, but the gap sequence is not within max error of expected gap (MAPQ = 5)
    gap_mapped_not_within_max_error_reads: PercentMetric,

    /// Reads rescued by the Smith-Waterman fallback path (subset of MAPQ = 255 conf-mapped reads).
    fallback_rescue_reads: PercentMetric,
}

impl RegionMetrics {
    fn with_total_and_mapping(
        total: CountMetric,
        PerMappingStatusMetrics {
            mapped,
            conf_mapped,
            conf_mapped_bc,
            half_mapped,
            split_mapped,
            gap_mapped_not_within_max_error,
            fallback_rescue,
        }: PerMappingStatusMetrics,
    ) -> Self {
        RegionMetrics {
            mapped_reads: PercentMetric::from_parts(mapped, total),
            conf_mapped_reads: PercentMetric::from_parts(conf_mapped, total),
            conf_mapped_barcoded_reads: PercentMetric::from_parts(conf_mapped_bc, total),
            half_mapped_reads: PercentMetric::from_parts(half_mapped, total),
            split_mapped_reads: PercentMetric::from_parts(split_mapped, total),
            gap_mapped_not_within_max_error_reads: PercentMetric::from_parts(
                gap_mapped_not_within_max_error,
                total,
            ),
            fallback_rescue_reads: PercentMetric::from_parts(fallback_rescue, total),
        }
    }

    fn with_total(total: CountMetric) -> RegionMetrics {
        RegionMetrics::with_total_and_mapping(total, PerMappingStatusMetrics::default())
    }
}

/// Metrics which need to be reported for both gene expression
/// and feature barcoding
#[derive(JsonReport)]
pub struct CommonReport {
    /// Number of analyzed reads.
    total_read_pairs: i64,

    /// - Numerator: Total number of reads with a valid barcode where the UMI was corrected
    /// - Denominator: Total number of reads in the gene expression library
    corrected_umi: PercentMetric,

    /// - Numerator: Total number of reads with a valid barcode where the UMI was marked as low support
    /// - Denominator: candidate_dup_reads
    low_support_umi_reads: PercentMetric,

    /// - Numerator: Total number of dup reads
    /// - Denominator: candidate_dup_reads
    multi_cdna_pcr_dupe_reads: PercentMetric,

    /// - Numerator: Number of read with a valid UMI among the reads with a valid barcode
    /// - Denominator: Number of reads with a valid barcode
    good_umi_with_good_bc: PercentMetric,
}

impl From<&VisitorMetrics> for CommonReport {
    fn from(visitor: &VisitorMetrics) -> Self {
        CommonReport {
            total_read_pairs: visitor.total_reads.count(),
            corrected_umi: PercentMetric::from_parts(
                visitor.corrected_umi_reads,
                visitor.total_reads,
            ),
            low_support_umi_reads: PercentMetric::from_parts(
                visitor.low_support_umi_reads,
                visitor.candidate_dup_reads + visitor.low_support_umi_reads,
            ),
            multi_cdna_pcr_dupe_reads: PercentMetric::from_parts(
                visitor.dup_reads,
                visitor.candidate_dup_reads,
            ),
            good_umi_with_good_bc: visitor.good_umi_with_good_bc,
        }
    }
}

/// Metrics which are reported for gene expression
#[derive(JsonReport)]
pub struct GexReport {
    #[json_report(inline)]
    common: CommonReport,
    #[json_report(inline)]
    targeted: Option<TargetedGexReport>,
    #[json_report(inline)]
    antisense: TxHashMap<GenomeName, MappingMetrics>,
    #[json_report(inline)]
    mapping: TxHashMap<GenomeMapping, RegionMetrics>,
    unmapped_reads: PercentMetric,
    /// - Numerator: Number of reads that match the template-switching oligo (TSO) sequence.
    /// - Denominator: Total number of reads in the gene expression library.
    tso: PercentMetric,
}

impl GexReport {
    fn new(mut visitor: VisitorMetrics, genomes: &[GenomeName], is_targeted: bool) -> Self {
        let common = CommonReport::from(&visitor);
        let targeted = if is_targeted {
            Some(TargetedGexReport::from_visitor(&mut visitor, genomes))
        } else {
            None
        };

        let den = visitor.total_reads; // denominator

        let mut antisense: TxHashMap<GenomeName, MappingMetrics> = visitor
            .per_genome_name
            .into_iter()
            .map(|(k, PerGenomeNameMetrics { antisense, .. })| {
                (
                    k,
                    MappingMetrics {
                        antisense_reads: PercentMetric::from_parts(antisense, den),
                    },
                )
            })
            .collect();

        let mut mapping: TxHashMap<_, _> = visitor
            .per_genome_mapping
            .into_iter()
            .map(|(genome_mapping, per_mapping_status_metrics)| {
                (
                    genome_mapping,
                    RegionMetrics::with_total_and_mapping(den, per_mapping_status_metrics),
                )
            })
            .collect();

        // It is possible that visitor do not see all the genomes for all
        // metrics. Explicitly set the missing metrics to zero.
        for g in genomes
            .iter()
            .cloned()
            .chain(std::iter::once(MULTI_GENOME.into()))
        {
            for m in MappingRegion::iter() {
                mapping
                    .entry(GenomeMapping::new(g.clone(), m))
                    .or_insert_with(|| RegionMetrics::with_total(den));
            }
            antisense.entry(g).or_insert_with(|| MappingMetrics {
                antisense_reads: PercentMetric::from_parts(0, den.count()),
            });
        }

        GexReport {
            common,
            targeted,
            antisense,
            mapping,
            unmapped_reads: PercentMetric::from_parts(visitor.unmapped_reads, visitor.total_reads),
            tso: PercentMetric::from_parts(visitor.tso_reads, visitor.total_reads),
        }
    }
}

/// Metrics which are reported for targeted gene expression
#[derive(JsonReport)]
pub struct TargetedGexReport {
    #[json_report(inline)]
    mapping: TxHashMap<TargetedMapping, RegionMetrics>,
}

impl TargetedGexReport {
    /// Construct a TargetedGexReport from a VisitorMetrics.
    /// This method consumes (drains) its *_targeting member variables.
    fn from_visitor(visitor: &mut VisitorMetrics, genomes: &[GenomeName]) -> Self {
        let den = visitor.total_reads; // denominator

        let mut mapping: TxHashMap<_, _> = visitor
            .per_targeted_mapping
            .drain()
            .map(|(genome_mapping, per_mapping_status_metrics)| {
                (
                    genome_mapping,
                    RegionMetrics::with_total_and_mapping(den, per_mapping_status_metrics),
                )
            })
            .collect();

        // Same as in GexReport, set the missing metrics to zero in case
        // we do not observe all genomes.
        for g in genomes
            .iter()
            .cloned()
            .chain(std::iter::once(MULTI_GENOME.into()))
        {
            for ts in TargetingStatus::iter() {
                mapping
                    .entry(TargetedMapping::new(
                        g.clone(),
                        MappingRegion::Transcriptome,
                        ts,
                    ))
                    .or_insert_with(|| RegionMetrics::with_total(den));
            }
        }

        TargetedGexReport { mapping }
    }
}

/// Things which are reported when we have Feature Barcoding
#[derive(JsonReport)]
pub struct FeatureReport {
    corrected_feature_bc: PercentMetric,
    feature_bc_extracted: PercentMetric,
    recognized_feature_bc: PercentMetric,
    unrecognized_feature_bc: PercentMetric,
    #[json_report(inline)]
    common: CommonReport,
}

impl From<VisitorMetrics> for FeatureReport {
    fn from(visitor: VisitorMetrics) -> Self {
        let corrected = visitor.corrected_feature_bc_reads.count();
        let extracted = visitor.extracted_feature_bc_reads.count();
        let invalid = visitor.invalid_feature_bc_reads.count();
        let valid = extracted - invalid;
        let total = visitor.total_feature_bc_reads.count();
        FeatureReport {
            corrected_feature_bc: PercentMetric::from_parts(corrected, extracted),
            feature_bc_extracted: PercentMetric::from_parts(extracted, total),
            recognized_feature_bc: PercentMetric::from_parts(valid, total),
            unrecognized_feature_bc: PercentMetric::from_parts(invalid, extracted),
            common: CommonReport::from(&visitor),
        }
    }
}

enum AlignCountReport {
    Gex(GexReport),
    Feature(FeatureReport),
}

impl JsonReport for AlignCountReport {
    fn to_json_reporter(&self) -> JsonReporter {
        match self {
            AlignCountReport::Gex(gex_report) => gex_report.to_json_reporter(),
            AlignCountReport::Feature(feature_report) => feature_report.to_json_reporter(),
        }
    }
}

/// Test-only view of the module-private dedup scalar counters, so wiring tests
/// in sibling modules can assert them.
#[cfg(test)]
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct DedupScalarSnapshot {
    pub corrected_umi_reads: i64,
    pub low_support_umi_reads: i64,
    pub candidate_dup_reads: i64,
    pub dup_reads: i64,
}

#[cfg(test)]
impl VisitorMetrics {
    /// Snapshot the module-private dedup scalar counters for cross-module tests.
    pub(crate) fn dedup_scalar_snapshot(&self) -> DedupScalarSnapshot {
        DedupScalarSnapshot {
            corrected_umi_reads: self.corrected_umi_reads.count(),
            low_support_umi_reads: self.low_support_umi_reads.count(),
            candidate_dup_reads: self.candidate_dup_reads.count(),
            dup_reads: self.dup_reads.count(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pretty_assertions::assert_eq;

    #[test]
    fn valid_and_invalid_umis_share_the_percentage_denominator() {
        let mut metrics = VisitorMetrics::default();
        metrics.observe_valid_umi();
        metrics.observe_invalid_umi();
        assert_eq!(metrics.good_umi_with_good_bc.numerator.count(), 1);
        assert_eq!(metrics.good_umi_with_good_bc.denominator.count(), 2);
    }

    #[test]
    fn test_default_keys() {
        let visitor_metrics = VisitorMetrics {
            total_reads: CountMetric::from(100),
            candidate_dup_reads: CountMetric::from(1),
            good_umi_with_good_bc: PercentMetric::from_parts(45, 90),
            ..VisitorMetrics::default()
        };
        let genomes = ["multi", "GRCh38", "mm10"].map(GenomeName::from);
        // Note: barnyard + targeting not fully supported, but VisitorMetrics works
        let has_targeted_gex = true;

        let report = visitor_metrics.make_report(LibraryType::Gex, &genomes, has_targeted_gex);
        let actual = report.to_json_reporter();
        let mut expected = JsonReporter::default();
        expected.insert("corrected_umi_frac", 0.0f64);
        expected.insert("low_support_umi_reads_frac", 0.0f64);
        expected.insert("multi_cdna_pcr_dupe_reads_frac", 0.0f64);
        expected.insert("total_read_pairs", 100);
        expected.insert("tso_frac", 0.0f64);
        expected.insert("unmapped_reads_frac", 0.0f64);
        expected.insert("good_umi_with_good_bc_frac", 0.5f64);
        for g in genomes {
            expected.insert(format!("{g}_antisense_reads_frac"), 0.0f64);
            for m in MappingRegion::iter() {
                let gm = GenomeMapping::new(g.clone(), m);
                expected.insert(format!("{gm}_mapped_reads_frac"), 0.0f64);
                expected.insert(format!("{gm}_conf_mapped_reads_frac"), 0.0f64);
                expected.insert(format!("{gm}_conf_mapped_barcoded_reads_frac"), 0.0f64);
                expected.insert(format!("{gm}_half_mapped_reads_frac"), 0.0f64);
                expected.insert(format!("{gm}_split_mapped_reads_frac"), 0.0f64);
                expected.insert(
                    format!("{gm}_gap_mapped_not_within_max_error_reads_frac"),
                    0.0f64,
                );
                expected.insert(format!("{gm}_fallback_rescue_reads_frac"), 0.0f64);
            }
            for ts in TargetingStatus::iter() {
                let tm = TargetedMapping::new(g.clone(), MappingRegion::Transcriptome, ts);
                expected.insert(format!("{tm}_mapped_reads_frac"), 0.0f64);
                expected.insert(format!("{tm}_conf_mapped_reads_frac"), 0.0f64);
                expected.insert(format!("{tm}_conf_mapped_barcoded_reads_frac"), 0.0f64);
                expected.insert(format!("{tm}_half_mapped_reads_frac"), 0.0f64);
                expected.insert(format!("{tm}_split_mapped_reads_frac"), 0.0f64);
                expected.insert(
                    format!("{tm}_gap_mapped_not_within_max_error_reads_frac"),
                    0.0f64,
                );
                expected.insert(format!("{tm}_fallback_rescue_reads_frac"), 0.0f64);
            }
        }
        assert_eq!(actual, expected);
    }
}
