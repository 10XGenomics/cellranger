use crate::fit_piecewise_linear_model::{EstimatedModel, PiecewiseLinearData};
use crate::probe_barcode_matrix::ProbeCounts;
use anyhow::{Result, ensure};
use barcode::Barcode;
use cr_types::{
    CountShardFile, Probe, ProbeBarcodeCount, ProbeRegion, ProbeSetReference, TargetSetPath,
};
use itertools::zip_eq;
use metric::{MeanMetric, TxHashMap, TxHashSet};
use ndarray::Array2;
use ndarray::prelude::*;
use serde::{Deserialize, Serialize};
use shardio::UnsortedShardReader;
use stats::calculate_median_of_unsorted;
use std::collections::BTreeMap;

#[derive(Serialize)]
pub struct GdnaCorrectedMetrics {
    mean_gdna_corrected_genes: f64,
    mean_gdna_corrected_umis: f64,
    median_gdna_corrected_genes: usize,
    median_gdna_corrected_umis: usize,
}

/// GDNA_GENE_THRESHOLD is the minimum number of genes with both spliced and
/// unspliced probes necessary to run gDNA analysis.
/// Also used in mro/rna/stages/targeted/disable_targeted_stages/__init__.py
const GDNA_GENE_THRESHOLD: usize = 10;
/// Struct returned to the stage. Has estimates and things needed to plot
pub struct MetricsComputed {
    pub estimated_gdna_per_probe: f64,
    pub estimated_percentage_of_gdna_umi: f64,
    pub unspliced_counts: Vec<f64>,
    pub spliced_counts: Vec<f64>,
    pub estimated_model: EstimatedModel<f64>,
}

/// Compute the gDNA metrics and the data needed to plot the fitted model.
/// `umis_per_probe`: The number of UMIs in cells for each probe, indexed by probe index.
pub fn compute_gdna_metrics(
    umis_per_probe: &[usize],
    probe_set_path: &TargetSetPath,
) -> Result<MetricsComputed> {
    // Reading the probe set reference
    let probe_set_reference: ProbeSetReference =
        ProbeSetReference::from_path(probe_set_path, None, 1)?;
    let probes = &probe_set_reference.sorted_probes();

    // Dictionary with number of spliced probes that every gene has
    let mut num_spliced_probes_per_gene = TxHashMap::default();
    // Dictionary with number of unspliced probes that every gene has
    let mut num_unspliced_probes_per_gene = TxHashMap::default();
    let mut number_of_unspliced_probes = 0.0;
    let mut total_number_of_umis = 0usize;

    // Going over the list of probes and figuring out the number of spliced
    // and unspliced probes each gene has
    for x in probes {
        if x.is_excluded_probe() {
            continue;
        }
        match &x.region {
            Some(ProbeRegion::Spliced) => {
                *num_spliced_probes_per_gene
                    .entry(x.gene.id.as_str())
                    .or_insert(0) += 1;
            }
            Some(ProbeRegion::Unspliced) => {
                number_of_unspliced_probes += 1.0;
                *num_unspliced_probes_per_gene
                    .entry(x.gene.id.as_str())
                    .or_insert(0) += 1;
            }
            _ => (),
        }
    }

    // Computing the set of genes which have both spliced and unspliced probes
    let set_of_genes_with_spliced_probes: TxHashSet<_> =
        num_spliced_probes_per_gene.keys().copied().collect();
    let set_of_genes_with_unspliced_probes: TxHashSet<_> =
        num_unspliced_probes_per_gene.keys().copied().collect();
    let set_of_genes_with_spliced_unspliced_probes: TxHashSet<_> = set_of_genes_with_spliced_probes
        .intersection(&set_of_genes_with_unspliced_probes)
        .copied()
        .collect();

    // Number of unspliced umis seen in a gene - averaged by the number of unspliced probes the gene has
    // Initialising it here. Only computing on genes with both spliced and unspliced probes.
    // Need to initialise as need things not seen as zero counts.
    let mut num_unspliced_umis_per_gene: TxHashMap<_, _> =
        set_of_genes_with_spliced_unspliced_probes
            .iter()
            .map(|&x| (x, 0))
            .collect();

    // Number of spliced umis seen in a gene - averaged by the number of unspliced probes the gene has
    // Initialising it here. Only computing on genes with both spliced and unspliced probes.
    // Need to initialise as need things not seen as zero counts.
    let mut num_spliced_umis_per_gene: TxHashMap<_, _> = set_of_genes_with_spliced_unspliced_probes
        .iter()
        .map(|&x| (x, 0))
        .collect();

    ensure!(
        umis_per_probe.len() == probes.len(),
        "the probe barcode matrix has {} probes but the probe set has {}",
        umis_per_probe.len(),
        probes.len()
    );

    for (probe, &umis) in zip_eq(probes, umis_per_probe) {
        if umis == 0 || probe.is_excluded_probe() {
            continue;
        }

        total_number_of_umis += umis;
        let gene_id = probe.gene.id.as_str();
        if !set_of_genes_with_spliced_unspliced_probes.contains(gene_id) {
            continue;
        }

        match &probe.region {
            Some(ProbeRegion::Spliced) => {
                *num_spliced_umis_per_gene.get_mut(gene_id).unwrap() += umis;
            }
            Some(ProbeRegion::Unspliced) => {
                *num_unspliced_umis_per_gene.get_mut(gene_id).unwrap() += umis;
            }
            _ => (),
        }
    }

    // Sorting the genes which have both spliced and unspliced counts by name
    let mut sorted_control_genes: Vec<_> = set_of_genes_with_spliced_unspliced_probes
        .into_iter()
        .collect();
    sorted_control_genes.sort();

    // Getting the spliced and unspliced counts from the dicts in the same order
    // and log transforming them
    let control_log_spliced_umis: Vec<_> = sorted_control_genes
        .iter()
        .map(|&x| {
            (num_spliced_umis_per_gene[x] as f64 / num_spliced_probes_per_gene[x] as f64).ln_1p()
        })
        .collect();

    let control_log_unspliced_umis: Vec<_> = sorted_control_genes
        .iter()
        .map(|&x| {
            (num_unspliced_umis_per_gene[x] as f64 / num_unspliced_probes_per_gene[x] as f64)
                .ln_1p()
        })
        .collect();

    // fit the piecewise linear model
    let data_to_fit =
        PiecewiseLinearData::new(control_log_spliced_umis, control_log_unspliced_umis);
    let estimated_model = data_to_fit.fit();

    // Compute the two metrics needed
    let estimated_gdna_per_probe = estimated_model.model.constant.exp() - 1.0;
    let estimated_percentage_of_gdna_umi = total_number_of_umis
        .min((estimated_gdna_per_probe * number_of_unspliced_probes).round() as usize)
        as f64
        / total_number_of_umis as f64;

    Ok(MetricsComputed {
        unspliced_counts: data_to_fit.get_unspliced_counts(),
        spliced_counts: data_to_fit.get_spliced_counts(),
        estimated_gdna_per_probe,
        estimated_percentage_of_gdna_umi,
        estimated_model,
    })
}

/// Struct to store spliced and unspliced counts corresponding
/// to a gene. We use floats as the counts are averaged across
/// number of spliced and unspliced probes
#[derive(Default, Clone, Copy)]
struct SplicedUnsplicedCounts {
    spliced: f64,
    unspliced: f64,
}

/// Total UMIs of one probe over all barcodes and over the filtered barcodes.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct ProbeUmiSum {
    pub probe_idx: u32,
    pub umis_in_all_barcodes: usize,
    pub umis_in_filtered_barcodes: usize,
}

/// Sum the UMIs of each probe over all barcodes and over the filtered barcodes in the shard
/// files. Return one entry per probe that has records, in order of probe index.
/// Records are visited in file order, so no sorted merge is performed.
pub fn sum_probe_umis(
    shards: &[CountShardFile],
    filtered_barcodes: &TxHashSet<Barcode>,
) -> Result<Vec<ProbeUmiSum>> {
    // Indexed by probe index: the UMIs in all barcodes and in the filtered barcodes.
    let mut umis: Vec<(usize, usize)> = Vec::new();
    for shard in shards {
        let reader: UnsortedShardReader<ProbeBarcodeCount> = UnsortedShardReader::open(shard);
        for count in reader {
            let count = count?;
            let probe_index = count.probe_idx as usize;
            if probe_index >= umis.len() {
                umis.resize(probe_index + 1, (0, 0));
            }
            let umi_count = count.umi_count as usize;
            umis[probe_index].0 += umi_count;
            if filtered_barcodes.contains(&count.barcode) {
                umis[probe_index].1 += umi_count;
            }
        }
    }
    Ok(umis
        .into_iter()
        .enumerate()
        .filter(|&(_, (all, _))| all > 0)
        .map(
            |(probe_idx, (umis_in_all_barcodes, umis_in_filtered_barcodes))| ProbeUmiSum {
                probe_idx: probe_idx as u32,
                umis_in_all_barcodes,
                umis_in_filtered_barcodes,
            },
        )
        .collect())
}

/// Collate pseudobulk probe counts from the per-probe UMI sums.
/// `probe_umi_sums`: sums of any number of shard sets, which are added together.
/// Will work for all probe sets.
fn collate_probe_metrics(
    probe_umi_sums: &[ProbeUmiSum],
    psr: &ProbeSetReference,
) -> Vec<ProbeCounts> {
    // Get the probes in sorted order - the order of the probe_idx
    let probes: Vec<_> = psr.sorted_probes();
    let num_probes = probes.len();

    let mut umis_in_all_barcodes = vec![0; num_probes];
    let mut umis_in_filtered_barcodes = vec![0; num_probes];
    for sum in probe_umi_sums {
        umis_in_all_barcodes[sum.probe_idx as usize] += sum.umis_in_all_barcodes;
        umis_in_filtered_barcodes[sum.probe_idx as usize] += sum.umis_in_filtered_barcodes;
    }

    per_probe_metrics_from_counts(&probes, &umis_in_all_barcodes, &umis_in_filtered_barcodes)
}

/// Return a vector of probes and their counts, in the order of `probes`.
/// `umis_in_all_barcodes` and `umis_in_filtered_barcodes` are indexed by probe index.
/// Set `pass_filter` to `false` when it is an excluded probe.
pub fn per_probe_metrics_from_counts(
    probes: &[&Probe],
    umis_in_all_barcodes: &[usize],
    umis_in_filtered_barcodes: &[usize],
) -> Vec<ProbeCounts> {
    probes
        .iter()
        .enumerate()
        .map(|(probe_idx, probe)| ProbeCounts {
            umis_in_filtered_barcodes: umis_in_filtered_barcodes[probe_idx],
            umis_in_all_barcodes: umis_in_all_barcodes[probe_idx],
            probe_id: probe.probe_id.clone(),
            region: probe.region,
            included: probe.included,
            gene_id: probe.gene.id.clone(),
            gene_name: probe.gene.name.clone(),
            pass_filter: !probe.is_excluded_probe(),
            probe_idx,
            probe_type: probe.probe_type,
            ref_sequence_name: probe.ref_sequence_name.clone(),
            ref_sequence_pos: probe.ref_sequence_pos,
            cigar_string: probe.cigar_string.clone(),
            genome: probe.genome.clone(),
        })
        .collect()
}

/// Determine which probes are excluded by the gDNA filter and set `pass_filter` to `false`.
/// `pass_filter` is `true` when the probe
/// - is not deprecated and
/// - passes the gDNA filter
fn compute_filtered_probes(per_probe_metrics: Vec<ProbeCounts>) -> Vec<ProbeCounts> {
    // Dictionary with number of spliced probes that every gene has
    let mut num_spliced_probes_per_gene = TxHashMap::default();
    // Dictionary with number of unspliced probes that every gene has
    let mut num_unspliced_probes_per_gene = TxHashMap::default();

    // Going over the list of probes and figuring out the number of spliced
    // and unspliced probes each gene has
    for probe_record in &per_probe_metrics {
        if probe_record.is_excluded() {
            continue;
        }
        match &probe_record.region {
            Some(ProbeRegion::Spliced) => {
                *num_spliced_probes_per_gene
                    .entry(probe_record.gene_id.as_str())
                    .or_insert(0) += 1;
            }
            Some(ProbeRegion::Unspliced) => {
                *num_unspliced_probes_per_gene
                    .entry(probe_record.gene_id.as_str())
                    .or_insert(0) += 1;
            }
            _ => (),
        }
    }

    // Computing the set of genes which have both spliced and unspliced probes
    let set_of_genes_with_spliced_probes: TxHashSet<_> =
        num_spliced_probes_per_gene.keys().copied().collect();
    let set_of_genes_with_unspliced_probes: TxHashSet<_> =
        num_unspliced_probes_per_gene.keys().copied().collect();

    // Number of unspliced umis and spliced umis seen in a gene -
    // averaged by the number of unspliced and spliced probes the gene has
    // Initialising it here. Only computing on genes with both spliced and unspliced probes.
    // Need to initialise as need things not seen as zero counts.
    // Use a BTreeMap instead of a HashMap as it preserves the order in every iteration
    // for a given set of keys.
    let mut num_spliced_and_unspliced_umis_per_gene: BTreeMap<_, _> =
        set_of_genes_with_spliced_probes
            .intersection(&set_of_genes_with_unspliced_probes)
            .map(|&x| (x, SplicedUnsplicedCounts::default()))
            .collect();

    // Iterating over the probe records
    for probe_record in &per_probe_metrics {
        // Probe IDX cant be -ve as we have set the dtype to usize
        // PROBE_SENTINEL_VALUE is handled upstream
        if probe_record.is_excluded() {
            continue; // ignoring probes with prefixes we ignore
        }
        let gene_id = probe_record.gene_id.as_str();
        if let Some(num_spliced_and_unspliced) =
            num_spliced_and_unspliced_umis_per_gene.get_mut(gene_id)
        {
            // only considering genes with both spliced and unspliced probes
            match &probe_record.region {
                Some(ProbeRegion::Spliced) => {
                    num_spliced_and_unspliced.spliced += (probe_record.umis_in_filtered_barcodes
                        as f64)
                        / (num_spliced_probes_per_gene[gene_id] as f64);
                }
                Some(ProbeRegion::Unspliced) => {
                    num_spliced_and_unspliced.unspliced += (probe_record.umis_in_filtered_barcodes
                        as f64)
                        / (num_unspliced_probes_per_gene[gene_id] as f64);
                }
                _ => (),
            }
        }
    }

    // Getting the spliced and unspliced counts from the dicts in the same order
    // and log transforming them. We can do this over two different iterations of
    // num_spliced_and_unspliced_umis_per_gene as it is a BTreeMap (rather than a HashMap)
    // and thus preserves the order in which iteration is done
    let control_log_spliced_unspliced_umis: Vec<[f64; 2]> = num_spliced_and_unspliced_umis_per_gene
        .into_values()
        .map(|x| [x.spliced.ln_1p(), x.unspliced.ln_1p()])
        .collect();
    let control_log_spliced_unspliced_umis_to_pass: Array2<_> =
        control_log_spliced_unspliced_umis.into();

    // fit the piecewise linear model
    let data_to_fit = PiecewiseLinearData::new(
        control_log_spliced_unspliced_umis_to_pass
            .slice(s![.., 0])
            .to_vec(),
        control_log_spliced_unspliced_umis_to_pass
            .slice(s![.., 1])
            .to_vec(),
    );

    // Compute the two metrics needed
    let estimated_model = data_to_fit.fit();
    let estimated_gdna_per_probe = (estimated_model.model.constant.exp() - 1.0).ceil() as usize;

    // Determine which probes are excluded by the gDNA filter. Deprecated probes are also excluded.
    per_probe_metrics
        .into_iter()
        .map(|x| ProbeCounts {
            pass_filter: x.pass_filter
                && !(x.region == Some(ProbeRegion::Unspliced)
                    && x.umis_in_filtered_barcodes <= estimated_gdna_per_probe),
            ..x
        })
        .collect()
}

/// Take in per-probe UMI sums and the probe set reference.
/// Decide if gDNA analysis should be run, collate the probe metrics, and run it if so.
/// `probe_umi_sums`: sums of any number of shard sets, which are added together.
pub fn get_filtered_per_probe_metrics_from_sums(
    probe_umi_sums: &[ProbeUmiSum],
    psr: &ProbeSetReference,
) -> Vec<ProbeCounts> {
    apply_gdna_filter(collate_probe_metrics(probe_umi_sums, psr))
}

/// Decides if gDNA analysis should be run on the collated probe metrics and,
/// if so, runs it and sets `pass_filter` accordingly.
pub fn apply_gdna_filter(raw_per_probe_metrics: Vec<ProbeCounts>) -> Vec<ProbeCounts> {
    // IDs of genes with spliced probes
    let genes_with_spliced_probes: TxHashSet<_> = raw_per_probe_metrics
        .iter()
        .filter(|&x| x.is_spliced())
        .map(|x| x.gene_id.as_str())
        .collect();
    // IDs of genes with unspliced probes
    let genes_with_unspliced_probes: TxHashSet<_> = raw_per_probe_metrics
        .iter()
        .filter(|&x| x.is_unspliced())
        .map(|x| x.gene_id.as_str())
        .collect();
    // Number of genes with spliced and unspliced probes
    let num_genes_with_spliced_and_unspliced_probes = genes_with_unspliced_probes
        .intersection(&genes_with_spliced_probes)
        .count();

    // We run the gDNA analysis only if there are at least GDNA_GENE_THRESHOLD genes
    // with spliced and unspliced probes
    if num_genes_with_spliced_and_unspliced_probes >= GDNA_GENE_THRESHOLD {
        compute_filtered_probes(raw_per_probe_metrics)
    } else {
        raw_per_probe_metrics
    }
}

/// Accumulate, over the filtered barcodes, the number of genes and UMIs that come
/// only from filtered probes. Barcodes may be added in any order, one call per barcode.
/// Filtered barcodes that are never added have zero genes and zero UMIs.
pub struct GdnaCorrectedCounter<'a> {
    filtered_barcodes: &'a TxHashSet<Barcode>,
    /// The index of the gene of each probe that passes the filter, indexed by probe index.
    probe_to_gene: Vec<Option<usize>>,
    /// The stamp of the last barcode in which each gene was seen, indexed by gene index.
    gene_last_seen: Vec<usize>,
    /// The number of barcodes added so far, which is the stamp of the latest barcode.
    num_barcodes_added: usize,
    bc_gene_counts: TxHashMap<&'a Barcode, usize>,
    bc_umi_counts: TxHashMap<&'a Barcode, usize>,
}

impl<'a> GdnaCorrectedCounter<'a> {
    /// Create a counter over `filtered_barcodes` that counts only the probes of
    /// `filtered_per_probe_metrics` that pass the filter.
    pub fn new(
        filtered_per_probe_metrics: &'a [ProbeCounts],
        filtered_barcodes: &'a TxHashSet<Barcode>,
    ) -> Self {
        let mut gene_indices: TxHashMap<&str, usize> = TxHashMap::default();
        let mut probe_to_gene: Vec<Option<usize>> = Vec::new();
        for probe in filtered_per_probe_metrics.iter().filter(|x| x.pass_filter) {
            let num_genes = gene_indices.len();
            let gene = *gene_indices
                .entry(probe.gene_id.as_str())
                .or_insert(num_genes);
            if probe.probe_idx >= probe_to_gene.len() {
                probe_to_gene.resize(probe.probe_idx + 1, None);
            }
            probe_to_gene[probe.probe_idx] = Some(gene);
        }
        // Initialize the counts to zero as filtered barcodes may have no records.
        let bc_gene_counts: TxHashMap<_, _> = filtered_barcodes.iter().map(|x| (x, 0)).collect();
        let bc_umi_counts = bc_gene_counts.clone();
        GdnaCorrectedCounter {
            filtered_barcodes,
            probe_to_gene,
            gene_last_seen: vec![0; gene_indices.len()],
            num_barcodes_added: 0,
            bc_gene_counts,
            bc_umi_counts,
        }
    }

    /// Record the probe-barcode counts of one barcode. Ignore the barcode if it is not
    /// a filtered barcode.
    pub fn add_barcode(&mut self, barcode: &Barcode, counts: &[ProbeBarcodeCount]) {
        if !self.filtered_barcodes.contains(barcode) {
            return;
        }
        self.num_barcodes_added += 1;
        let mut num_genes = 0;
        let mut num_umis = 0;
        for count in counts {
            let Some(&Some(gene)) = self.probe_to_gene.get(count.probe_idx as usize) else {
                continue;
            };
            num_umis += count.umi_count;
            if self.gene_last_seen[gene] != self.num_barcodes_added {
                self.gene_last_seen[gene] = self.num_barcodes_added;
                num_genes += 1;
            }
        }
        *self.bc_gene_counts.get_mut(barcode).unwrap() = num_genes;
        *self.bc_umi_counts.get_mut(barcode).unwrap() = num_umis as usize;
    }

    /// Return the mean and median of the gene and UMI counts over the filtered barcodes.
    pub fn finish(self) -> GdnaCorrectedMetrics {
        let mean_gdna_corrected_genes: MeanMetric =
            self.bc_gene_counts.values().map(|&x| x as i64).collect();
        let mean_gdna_corrected_umis: MeanMetric =
            self.bc_umi_counts.values().map(|&x| x as i64).collect();
        GdnaCorrectedMetrics {
            mean_gdna_corrected_genes: mean_gdna_corrected_genes.mean(),
            mean_gdna_corrected_umis: mean_gdna_corrected_umis.mean(),
            median_gdna_corrected_genes: calculate_median_of_unsorted(
                self.bc_gene_counts.into_values(),
            )
            .unwrap_or(0),
            median_gdna_corrected_umis: calculate_median_of_unsorted(
                self.bc_umi_counts.into_values(),
            )
            .unwrap_or(0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::probe_barcode_matrix::with_barcode_counts;
    use cr_types::{GenomeName, ProbeType};
    use itertools::Itertools;
    use shardio::{Compressor, ShardWriter};
    use tempfile::TempDir;

    fn barcode(index: usize) -> Barcode {
        let bases = *b"ACGT";
        let seq: Vec<u8> = (0..8).map(|i| bases[(index >> (2 * i)) & 3]).collect();
        format!("{}-1", String::from_utf8(seq).unwrap())
            .parse()
            .unwrap()
    }

    fn probe(probe_idx: usize, gene_id: &str, pass_filter: bool) -> ProbeCounts {
        ProbeCounts {
            probe_idx,
            probe_id: format!("{gene_id}|{probe_idx}"),
            gene_name: gene_id.to_string(),
            gene_id: gene_id.to_string(),
            included: true,
            region: None,
            umis_in_all_barcodes: 0,
            umis_in_filtered_barcodes: 0,
            pass_filter,
            probe_type: ProbeType::default(),
            ref_sequence_name: String::new(),
            ref_sequence_pos: None,
            cigar_string: String::new(),
            genome: GenomeName::from("GRCh38"),
        }
    }

    fn record(bc_idx: usize, probe_idx: u32, umi_count: u32) -> ProbeBarcodeCount {
        ProbeBarcodeCount {
            barcode: barcode(bc_idx),
            probe_idx,
            umi_count,
        }
    }

    #[test]
    fn test_gdna_corrected_counter() {
        // Probes 0 and 1 are of gene A, probe 2 is of gene B, and probe 3 fails the filter.
        let probes = [
            probe(0, "A", true),
            probe(1, "A", true),
            probe(2, "B", true),
            probe(3, "C", false),
        ];
        // Barcodes 0, 1 and 2 are filtered. Barcode 2 has no records. Barcode 9 is not filtered.
        let filtered_barcodes: TxHashSet<_> = (0..3).map(barcode).collect();
        let mut counter = GdnaCorrectedCounter::new(&probes, &filtered_barcodes);
        // Barcode 0: genes A and B, 3 + 4 + 5 UMIs; the filtered probe 3 is ignored.
        counter.add_barcode(
            &barcode(0),
            &[
                record(0, 0, 3),
                record(0, 1, 4),
                record(0, 2, 5),
                record(0, 3, 100),
            ],
        );
        // Barcode 1: gene B only, 7 UMIs.
        // Probe 9 is not in the probe set, so it is ignored.
        counter.add_barcode(&barcode(1), &[record(1, 2, 7), record(1, 9, 50)]);
        counter.add_barcode(&barcode(9), &[record(9, 0, 1000)]);
        let metrics = counter.finish();
        // Genes per barcode are 2, 1 and 0. UMIs per barcode are 12, 7 and 0.
        assert_eq!(metrics.mean_gdna_corrected_genes, 1.0);
        assert_eq!(metrics.mean_gdna_corrected_umis, 19.0 / 3.0);
        assert_eq!(metrics.median_gdna_corrected_genes, 1);
        assert_eq!(metrics.median_gdna_corrected_umis, 7);
    }

    #[test]
    fn test_with_barcode_counts_groups_by_barcode_across_shards() -> Result<()> {
        let dir = TempDir::new()?;
        // Barcodes alternate between two shards and each has probes 0 to its index.
        let mut shards: Vec<CountShardFile> = Vec::new();
        for shard_idx in 0..2 {
            let path: CountShardFile = dir.path().join(format!("{shard_idx}.csf")).into();
            let mut writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
                &path,
                16,
                64,
                256,
                Compressor::Lz4,
            )?;
            let mut sender = writer.get_sender();
            for bc_idx in (0..6).filter(|bc_idx| bc_idx % 2 == shard_idx) {
                for probe_idx in 0..=bc_idx {
                    sender.send(record(bc_idx, u32::try_from(probe_idx).unwrap(), 1))?;
                }
            }
            sender.finished()?;
            writer.finish()?;
            shards.push(path);
        }

        let groups = with_barcode_counts(&shards, |barcode_counts| {
            Ok(barcode_counts
                .map(|(barcode, counts)| (barcode, counts.len()))
                .collect_vec())
        })?;

        let expected = (0..6)
            .map(|bc_idx| (barcode(bc_idx), bc_idx + 1))
            .sorted()
            .collect_vec();
        assert_eq!(groups, expected);
        Ok(())
    }

    #[test]
    fn test_sum_probe_umis() -> Result<()> {
        const NUM_PROBES: usize = 7;
        let dir = TempDir::new()?;
        let mut expected_all = vec![0; NUM_PROBES];
        let mut expected_filtered = vec![0; NUM_PROBES];
        let filtered_barcodes: TxHashSet<_> = (0..40).step_by(3).map(barcode).collect();
        let mut shards: Vec<CountShardFile> = Vec::new();
        for shard_idx in 0..5 {
            let path: CountShardFile = dir.path().join(format!("{shard_idx}.csf")).into();
            let mut writer = ShardWriter::<ProbeBarcodeCount>::with_compressor(
                &path,
                16,
                64,
                256,
                Compressor::Lz4,
            )?;
            let mut sender = writer.get_sender();
            for bc_idx in (shard_idx * 8)..((shard_idx + 1) * 8) {
                for probe_idx in (0..NUM_PROBES).filter(|p| (p + bc_idx) % 2 == 0) {
                    let umi_count = u32::try_from(bc_idx + probe_idx + 1).unwrap();
                    let bc = barcode(bc_idx);
                    expected_all[probe_idx] += umi_count as usize;
                    if filtered_barcodes.contains(&bc) {
                        expected_filtered[probe_idx] += umi_count as usize;
                    }
                    sender.send(ProbeBarcodeCount {
                        barcode: bc,
                        probe_idx: u32::try_from(probe_idx).unwrap(),
                        umi_count,
                    })?;
                }
            }
            sender.finished()?;
            writer.finish()?;
            shards.push(path);
        }

        let sums = sum_probe_umis(&shards, &filtered_barcodes)?;
        let expected: Vec<_> = (0..NUM_PROBES)
            .map(|probe_idx| ProbeUmiSum {
                probe_idx: probe_idx as u32,
                umis_in_all_barcodes: expected_all[probe_idx],
                umis_in_filtered_barcodes: expected_filtered[probe_idx],
            })
            .collect();
        assert_eq!(sums, expected);

        // The sums of two halves of the shards add up to the sums of all of the shards.
        let (first, second) = shards.split_at(2);
        let mut added = vec![(0, 0); NUM_PROBES];
        for sum in sum_probe_umis(first, &filtered_barcodes)?
            .into_iter()
            .chain(sum_probe_umis(second, &filtered_barcodes)?)
        {
            added[sum.probe_idx as usize].0 += sum.umis_in_all_barcodes;
            added[sum.probe_idx as usize].1 += sum.umis_in_filtered_barcodes;
        }
        assert_eq!(
            added,
            zip_eq(&expected_all, &expected_filtered)
                .map(|(&all, &filtered)| (all, filtered))
                .collect::<Vec<_>>()
        );
        Ok(())
    }
}
