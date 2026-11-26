local os_hw = import 'os_hardware_metrics.libsonnet';
local shared = import 'shared.libsonnet';

local count_vdj_groups = [
  'count_success',
  'vdj_success',
];
local failure_groups = [
  'aggr_failure',
  'annotate_failure',
  'count_failure',
  'mkfastq_failure',
  'mkref_failure',
  'mkvdjref_failure',
  'reanalyze_failure',
  'vdj_failure',
];
local sample_metrics_groups = [
  'sample_metrics',
];

// VDJ library types. Each has its own glob key so that every packet carries the
// metrics of all VDJ libraries side by side, as one object per library type named
// `prefix` that holds the source keys.
// A library type absent from the run matches nothing and reads as null.
local vdj_lib_types = [
  { prefix: 'VDJ_T_GD', dir: 'VDJ_T_GD', key: 'vdj_t_gd' },
  { prefix: 'VDJ_T', dir: 'VDJ_T', key: 'vdj_t' },
  { prefix: 'VDJ_B', dir: 'VDJ_B', key: 'vdj_b' },
];
local vdj_gwp_dir = 'SC_*/SC_MULTI_CORE/MULTI_GEM_WELL_PROCESSOR/';
local vdj_lib_globs = {
  [t.key + '_lib_metrics']: vdj_gwp_dir + t.dir + '_GEM_WELL_PROCESSOR/VDJ_GEM_WELL_PROCESSOR/LIB_VDJ_ANALYZER/MERGE_METRICS/fork0/files/summary.json'
  for t in vdj_lib_types
};
local vdj_sample_globs = {
  [t.key + '_sample_metrics']: vdj_gwp_dir + t.dir + '_GEM_WELL_PROCESSOR/VDJ_GEM_WELL_PROCESSOR/KEY_VDJ_ANALYZER_BY_SAMPLE/fork0/files/sample_metrics/${sample_id}_summary.json'
  for t in vdj_lib_types
};
// Outcome of the insert priming chimeric contig filter, reported both for a library and for
// each sample. Counts are always present in a summary.json from a version that has them;
// fractions are absent when their denominator is zero. All read as null otherwise.
local vdj_insert_priming_keys = [
  'vdj_insert_priming_candidate_contigs',
  'vdj_insert_priming_filtered_bcs',
  'vdj_insert_priming_filtered_bcs_frac',
  'vdj_insert_priming_filtered_bcs_in_cells',
  'vdj_insert_priming_filtered_contigs',
  'vdj_insert_priming_filtered_contigs_frac',
  'vdj_insert_priming_filtered_umis_frac',
  'vdj_insert_priming_kept_high_ratio_contigs',
  'vdj_insert_priming_kept_no_source_contigs',
];
// Keys of a VDJ library's summary.json, shared by `library_metrics_vdj` (vdj command)
// and the per-library objects in `count_success`.
local vdj_library_keys = [
  'IGH_vdj_recombinome_mapped_reads_frac',
  'IGK_vdj_recombinome_mapped_reads_frac',
  'IGL_vdj_recombinome_mapped_reads_frac',
  'TRA_vdj_recombinome_mapped_reads_frac',
  'TRB_vdj_recombinome_mapped_reads_frac',
  'VDJ_bc_bases_with_q30_frac',
  'VDJ_read_bases_with_q30_frac',
  'VDJ_total_read_pairs',
  'VDJ_umi_bases_with_q30_frac',
  'VDJ_unprocessed_read_pairs',
  'multi_vdj_recombinome_mapped_reads_frac',
  'vdj_assemblable_read_pairs_per_filtered_bc',
  'vdj_filtered_bcs',
  'vdj_filtered_bcs_cum_frac',
  'vdj_good_bc_frac',
  'vdj_good_bc_in_gel_bead_frac',
  'vdj_good_bc_in_probe_frac',
  'vdj_total_raw_read_pairs_per_filtered_bc',
] + vdj_insert_priming_keys;
local vdj_sample_keys = [
  'IGH_vdj_assembly_prod_cdr_bc_frac',
  'IGH_vdj_assembly_umis_per_cell_median',
  'IGK_IGH_vdj_assembly_contig_pair_productive_full_len_bc_frac',
  'IGK_vdj_assembly_prod_cdr_bc_frac',
  'IGK_vdj_assembly_umis_per_cell_median',
  'IGL_IGH_vdj_assembly_contig_pair_productive_full_len_bc_frac',
  'IGL_vdj_assembly_prod_cdr_bc_frac',
  'IGL_vdj_assembly_umis_per_cell_median',
  'TRA_TRB_vdj_assembly_contig_pair_productive_full_len_bc_frac',
  'TRA_vdj_assembly_prod_cdr_bc_frac',
  'TRA_vdj_assembly_umis_per_cell_median',
  'TRB_vdj_assembly_prod_cdr_bc_frac',
  'TRB_vdj_assembly_umis_per_cell_median',
  'TRD_vdj_assembly_prod_cdr_bc_frac',
  'TRD_vdj_assembly_umis_per_cell_median',
  'TRG_TRD_vdj_assembly_contig_pair_productive_full_len_bc_frac',
  'TRG_vdj_assembly_prod_cdr_bc_frac',
  'TRG_vdj_assembly_umis_per_cell_median',
  'barcodes_with_productive_contig',
  'multi_raw_vdj_paired_clonotype_diversity',
  'multi_vdj_assembly_contig_pair_productive_full_len_bc_count',
  'multi_vdj_assembly_contig_pair_productive_full_len_bc_frac',
  'productive_contig_umis_in_cells_frac',
  'vdj_filtered_bcs',
] + vdj_insert_priming_keys;
// Per-sample VDJ metrics that are maps from a label to a count in summary.json. The map named
// by each field holds one entry per label that occurred, so a label absent from a sample's
// summary.json is simply not reported. Each (map, label) pair becomes one metric named
// `<metric_prefix>_<label>`.
local vdj_barcode_categories = [
  'asm_filter',
  'asm_gex_filter',
  'cell',
  'enclone_filter',
  'enclone_gex_filter',
  'gex_filter',
  'unknown_filter',
];
local vdj_sample_map_keys = [
  {
    map: 'barcodes_with_productive_contig_per_filter_category',
    metric_prefix: 'bcs_per_filter_category',
    labels: vdj_barcode_categories,
  },
  {
    map: 'productive_contig_umis_per_filter_category',
    metric_prefix: 'umis_per_filter_category',
    labels: vdj_barcode_categories,
  },
  {
    map: 'barcodes_with_productive_contig_per_asm_filter',
    metric_prefix: 'bcs_per_asm_filter',
    labels: [
      'CHIMERIC',
      'COMMON_CLONE',
      'DIFFERENT_SAMPLE_BARCODE',
      'GB_CONTAMINATION',
      'GB_INDEL',
      'INSERT_PRIMING',
      'LOW_JUNCTION_SUPPORT',
      'LOW_RPU',
      'LOW_UMI',
      'NON_DOMINANT_JUNCTION',
      'NO_CONF_CONTIG',
      'NO_V_REGION',
      'WEAK_JUNCTION',
    ],
  },
  {
    map: 'barcodes_with_productive_contig_per_enclone_filter',
    metric_prefix: 'bcs_per_enclone_filter',
    labels: [
      'CROSS',
      'DOUBLET',
      'FOURSIE_KILL',
      'GEX',
      'GRAPH_FILTER',
      'IMPROPER',
      'QUAL',
      'SIGNATURE',
      'UMI',
      'UMI_RATIO',
      'WEAK_CHAINS',
    ],
  },
  {
    map: 'unique_cdr3s_per_chain',
    metric_prefix: 'unique_cdr3s',
    labels: ['IGH', 'IGK', 'IGL', 'TRA', 'TRB', 'TRD', 'TRG'],
  },
];

// Counts of features by how their pattern anchors the barcode within the read.
local pattern_anchoring_count_names = [
  '%s_raw_matrix_feature_type_%s_count' % [feature_type, anchoring]
  for feature_type in ['ANTIBODY', 'ANTIGEN', 'CRISPR', 'Custom', 'MULTIPLEXING']
  for anchoring in ['5p_pos1_anchored', '5p_pos2plus_anchored', 'seq_anchored', 'untethered', 'other']
];

local named_re_matcher = shared.named_re_matcher;
local path_metric_float = shared.path_metric_float;
// A metric read from the multi config CSV on stdin. `section` and `key` address the
// parsed config JSON, whose keys are the snake_case field names of the Rust config
// structs (for example the CSV key `no-secondary-analysis` is `no_secondary_analysis`).
// `key` is a key or a list of nested keys. The metric is named after the `parameter`
// unless `name` is given, which is used where the same parameter exists in more than one
// section or the name clashes with another metric of the group.
local multi_config_metric(section, key, parameter, values, name=null) = {
  file_content: {
    converter: 'multicsv',
    json_path: [section] + (if std.isArray(key) then key else [key]),
    stdin: true,
  },
  groups: ['count_success', 'count_failure'],
  name: if name == null then parameter else name,
  values: values,
};
// Reports only whether a multi config parameter was set, never its value: "set" if a
// non-empty value was given, null if not. The match bucketer reports the key `set`
// instead of the matched text, so a path or other free text cannot reach a packet,
// and a value that is literally `false` still counts as set.
local multi_config_specified(section, key, parameter, name=null) =
  multi_config_metric(section, key, parameter, { match: [{ exp: '.', key: 'set' }] }, name);
// Like path_metric_float, but the value is reported under the key `name` of the
// object `object` in the packet's properties rather than at the top level.
local object_path_metric_float(object, name, path, groups) = path_metric_float(name, path, groups) {
  object: object,
};
// Reports the count stored under `label` of the map `map` in the file at `path` as the metric
// `name` of the object `object`.
local object_map_entry_metric_float(object, name, map, label, path, groups) = {
  file_content: {
    json_path: [map, label],
    path: [path],
  },
  groups: groups,
  name: name,
  object: object,
  values: {
    float: true,
  },
};
local lib_metrics_float(name, groups=count_vdj_groups) = {
  local metric = path_metric_float(name, '${lib_metrics}', groups),
  file_content: metric.file_content,
  groups: metric.groups,
  name: metric.name,
  values: metric.values,
};
local lib_metrics_preset(name, json_path, preset, groups=count_vdj_groups) = {
  file_content: {
    json_path: [json_path],
    path: ['${lib_metrics}'],
  },
  groups: groups,
  name: name,
  preset: preset,
};
local sample_tag_codes =
  [
    std.format('%s-%s%02d', [plate, row, col])
    for plate in ['A', 'B', 'C', 'D']
    for row in ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    for col in std.range(1, 12)
  ] +
  [
    std.format('BC%03d', [idx])
    for idx in std.range(1, 16)
  ] +
  [
    std.format('AB%03d', [idx])
    for idx in std.range(1, 16)
  ] +
  [
    std.format('OB%d', [idx])
    for idx in std.range(1, 4)
  ] +
  [
    std.format('CMO%03d', [idx])
    for idx in std.range(301, 312)
  ];
local sample_tag_matches = [
  {
    exp: '^$',
    key: 'None',
  },
  {
    exp: '\\|',
    key: 'multiple_tags',
  },
] + [
  {
    exp: code,
  }
  for code in sample_tag_codes
];
local sample_metrics_float(name) = path_metric_float(name, '${sample_metrics}', sample_metrics_groups);

// Knee slope/intercept of the barcode rank curve, one pair per library type. The GEX metrics
// are unprefixed; the other library types use their metric prefix.
local barcode_rank_knee_metric_names = [
  prefix + suffix
  for prefix in ['', 'ANTIBODY_', 'ANTIGEN_', 'CRISPR_', 'Custom_', 'MULTIPLEXING_']
  for suffix in ['barcode_rank_knee_slope', 'barcode_rank_knee_intercept']
];

local cell_annotation_families = [
  { model: 'Azimuth', key: 'azimuth_v1_top_fine_cell_types', preset: 'azimuth_fine_cell_types', species: 'human' },
  { model: 'Azimuth', key: 'azimuth_v1_top_coarse_cell_types', preset: 'azimuth_coarse_cell_types', species: 'human' },
  { model: '10x_Cloud', key: 'human_pca_v1_beta_top_fine_cell_types', preset: 'pca_v1_beta_fine_cell_types', species: 'human' },
  { model: '10x_Cloud', key: 'human_pca_v1_beta_top_coarse_cell_types', preset: 'pca_v1_beta_coarse_cell_types', species: 'human' },
  { model: '10x_Cloud', key: 'mouse_pca_v1_beta_top_fine_cell_types', preset: 'pca_v1_beta_fine_cell_types', species: 'mouse' },
  { model: '10x_Cloud', key: 'mouse_pca_v1_beta_top_coarse_cell_types', preset: 'pca_v1_beta_coarse_cell_types', species: 'mouse' },
];
local cell_annotation_metrics(path_var, groups) = std.flattenArrays([
  [
    {
      file_content: {
        json_path: ['cell_annotation_analysis_metrics', f.model, f.key, std.toString(rank)],
        path: [path_var],
      },
      groups: groups,
      name: f.key + '.' + f.species + '.' + std.toString(rank),
      preset: f.preset,
    }
    for rank in std.range(1, 10)
  ]
  for f in cell_annotation_families
]);
{
  config_version: 1,
  product: 'cellranger',
  version: '11.0.0',

  groups: shared.groups {
    aggr_success: {
      globs: {
        aggr_metrics: 'SC_RNA_AGGREGATOR_CS/COUNT_AGGR/SC_RNA_AGGREGATOR/SUMMARIZE_AGGREGATED_REPORTS/fork0/files/summary.json',
      },
      subcommands: [
        'aggr',
      ],
      when: 'success',
    },
    annotate_failure: {
      subcommands: [
        'annotate',
      ],
      when: 'failure',
    },
    annotate_success: {
      globs: {
        lib_metrics: 'CELLRANGER_ANNOTATE_CS*/MERGE_ALL_CELL_TYPE_METRICS/fork0/files/merged_cell_annotation_metrics.json',
      },
      subcommands: [
        'annotate',
      ],
      when: 'success',
    },
    count_failure: {
      subcommands: [
        'count',
      ],
      when: 'failure',
    },
    count_success: {
      globs: {
        lib_metrics: 'SC_*/SC_MULTI_CORE/MERGE_METRICS/fork0/files/summary.json',
      } + vdj_lib_globs,
      subcommands: [
        'count',
      ],
      when: 'success',
    },
    library_metrics_vdj: {
      globs: {
        vdj_lib_metrics: 'SC_*/SC_MULTI_CORE/MULTI_GEM_WELL_PROCESSOR/VDJ_*_GEM_WELL_PROCESSOR/VDJ_GEM_WELL_PROCESSOR/LIB_VDJ_ANALYZER/MERGE_METRICS/fork0/files/summary.json',
      },
      subcommands: [
        'vdj',
      ],
      when: 'success',
    },
    mkvdjref_failure: {
      subcommands: [
        'mkvdjref',
      ],
      when: 'failure',
    },
    mkvdjref_success: {
      subcommands: [
        'mkvdjref',
      ],
      when: 'success',
    },
    sample_metrics: {
      captures: {
        // One replica per sample, taken from the per-sample outs directory, which exists
        // for every library mix (the per-sample GEX summary does not exist in VDJ-only runs).
        sample_id: { glob: 'sample_dirs', regexp: '/([^/]+)$' },
      },
      globs: {
        lib_metrics: 'SC_*/SC_MULTI_CORE/MERGE_METRICS/fork0/files/summary.json',
        sample_dirs: 'outs/per_sample_outs/*',
        sample_metrics: 'SC_*/SC_MULTI_CORE/SAMPLE_REPORTER/MERGE_METRICS/fork_${sample_id}/files/summary.json',
      } + vdj_sample_globs,
      subcommands: [
        'count',
      ],
      when: 'success',
    },
    vdj_failure: {
      subcommands: [
        'vdj',
      ],
      when: 'failure',
    },
    vdj_success: {
      globs: {
        lib_metrics: 'SC_*/SC_MULTI_CORE/MERGE_METRICS/fork0/files/summary.json',
        vdj_lib_metrics: 'SC_*/SC_MULTI_CORE/MULTI_GEM_WELL_PROCESSOR/VDJ_*_GEM_WELL_PROCESSOR/VDJ_GEM_WELL_PROCESSOR/LIB_VDJ_ANALYZER/MERGE_METRICS/fork0/files/summary.json',
      },
      subcommands: [
        'vdj',
      ],
      when: 'success',
    },
  },

  metrics:
    os_hw.os_hardware_metrics([
      'count_success',
      'vdj_success',
      'aggr_success',
      'annotate_success',
      'reanalyze_success',
      'mkvdjref_success',
      'mkfastq_success',
      'mkref_success',
      'count_failure',
      'vdj_failure',
      'aggr_failure',
      'annotate_failure',
      'reanalyze_failure',
      'mkvdjref_failure',
      'mkfastq_failure',
      'mkref_failure',
    ]) +
    [
      {
        groups: [
          'count_failure',
          'vdj_failure',
          'aggr_failure',
          'annotate_failure',
          'reanalyze_failure',
          'mkvdjref_failure',
          'mkfastq_failure',
          'mkref_failure',
        ],
        name: 'failed_stage',
        special: 'failed_stage',
      },
      {
        groups: [
          'count_failure',
          'vdj_failure',
          'aggr_failure',
          'annotate_failure',
          'reanalyze_failure',
          'mkvdjref_failure',
          'mkfastq_failure',
          'mkref_failure',
        ],
        name: 'logged_failed_stage',
        special: 'logged_failed_stage',
      },
      {
        file_content: {
          last_line: std.join('|', [x.exp for x in shared.error_matches]),
          path: ['_log'],
        },
        groups: failure_groups,
        name: 'log_error',
        values: { match: shared.error_matches },
      },
      {
        file_content: {
          last_line: std.join('|', [x.exp for x in shared.error_matches]),
          path: ['_errors'],
          stage_relative: true,
        },
        groups: failure_groups,
        name: 'error',
        values: { match: shared.error_matches },
      },
      {
        groups: [
          'count_success',
          'vdj_success',
          'aggr_success',
          'annotate_success',
          'reanalyze_success',
          'mkvdjref_success',
          'mkfastq_success',
          'mkref_success',
          'count_failure',
          'vdj_failure',
          'aggr_failure',
          'annotate_failure',
          'reanalyze_failure',
          'mkvdjref_failure',
          'mkfastq_failure',
          'mkref_failure',
        ],
        name: 'subcommand',
        special: 'subcommand',
      },
      // A legacy-argument flag with no multi config key. Everything else the old `count` flags
      // reported is a config metric, because the config is built from them.
      {
        flag: '--no-libraries',
        groups: [
          'count_success',
          'count_failure',
        ],
        name: 'no_libraries',
        values: {
          boolean: true,
        },
      },
      // True when `count` was run with `--config` (or `--csv`), null otherwise.
      {
        flag: '--config',
        groups: [
          'count_success',
          'count_failure',
        ],
        name: 'config_flag',
        values: {
          boolean: true,
        },
      },
      {
        flag: '--denovo',
        groups: [
          'vdj_success',
          'vdj_failure',
        ],
        name: 'denovo',
        values: {
          boolean: true,
        },
      },
      {
        flag: '--skip-clonotyping',
        groups: [
          'vdj_success',
          'vdj_failure',
        ],
        name: 'skip_clonotyping',
        values: {
          boolean: true,
        },
      },
      {
        flag: '--chain',
        groups: [
          'vdj_success',
          'vdj_failure',
        ],
        name: 'chain',
        values: {
          match: [
            named_re_matcher('auto'),
            named_re_matcher('TR'),
            named_re_matcher('IG'),
            named_re_matcher('TR_GD'),
          ],
        },
      },
      {
        flag: '--memgb',
        groups: [
          'mkref_success',
          'mkref_failure',
          'mkvdjref_success',
          'mkvdjref_failure',
        ],
        name: 'memgb',
        values: {
          float: true,
        },
      },
      {
        flag: '--nthreads',
        groups: [
          'mkref_success',
          'mkref_failure',
          'mkvdjref_success',
          'mkvdjref_failure',
        ],
        name: 'nthreads',
        values: {
          float: true,
        },
      },
      {
        flag: '--normalize',
        groups: [
          'aggr_success',
          'aggr_failure',
        ],
        name: 'normalize',
        values: {
          match: [
            named_re_matcher('mapped'),
            named_re_matcher('none'),
          ],
        },
      },
      {
        flag: '--normalize',
        groups: [
          'aggr_success',
          'aggr_failure',
        ],
        name: 'nosecondary',
        values: {
          boolean: true,
        },
      },
      {
        flag: '--min-crispr-umi',
        groups: [
          'aggr_success',
          'aggr_failure',
        ],
        name: 'min-crispr-umi',
        values: {
          float: true,
        },
      },
      {
        flag: '--enable-tsne',
        groups: [
          'aggr_success',
          'aggr_failure',
        ],
        name: 'enable-tsne',
        values: {
          boolean: true,
        },
      },
      // [gene-expression] parameters.
      multi_config_metric('gene_expression', 'aligner', 'aligner', {
        match: [
          named_re_matcher('hurtle'),
          named_re_matcher('star'),
        ],
      }),
      multi_config_specified('gene_expression', 'barcode_sample_assignment', 'barcode_sample_assignment'),
      // A custom model name is free text: only the automatic selection is reported by
      // name, and a custom model is reported as present.
      multi_config_metric('gene_expression', 'cell_annotation_model', 'cell_annotation_model', {
        match: [named_re_matcher('Auto')],
      }),
      multi_config_specified('gene_expression', ['cell_annotation_model', 'Custom'], 'cell_annotation_model_custom'),
      multi_config_metric('gene_expression', 'cell_calling_mode', 'cell_calling_mode', {
        match: [
          named_re_matcher('gradient'),
          named_re_matcher('ordmag_nonambient'),
          named_re_matcher('ordmag'),
        ],
      }),
      multi_config_metric('gene_expression', 'check_library_compatibility', 'check_library_compatibility', { boolean: true }),
      {
        file_content: {
          converter: 'multicsv',
          json_path: [
            'gene_expression',
            'chemistry',
          ],
          stdin: true,
        },
        groups: [
          'count_success',
          'count_failure',
        ],
        name: 'chemistry',
        preset: 'chemistry',
      },
      multi_config_specified('gene_expression', 'cmo_set', 'cmo_set'),
      multi_config_metric('gene_expression', 'create_bam', 'create_bam', { boolean: true }),
      multi_config_metric('gene_expression', 'detect_chemistry_sample_reads', 'detect_chemistry_sample_reads', { float: true }),
      multi_config_metric('gene_expression', 'detect_chemistry_total_reads', 'detect_chemistry_total_reads', { float: true }),
      multi_config_metric('gene_expression', 'emptydrops_minimum_umis', 'emptydrops_minimum_umis', { float: true }),
      multi_config_metric('gene_expression', 'enable_tsne', 'enable_tsne', { boolean: true }),
      multi_config_metric('gene_expression', 'expect_cells', 'expect_cells', { float: true }),
      multi_config_metric('gene_expression', 'filter_high_occupancy_gems', 'filter_high_occupancy_gems', { boolean: true }),
      multi_config_metric('gene_expression', 'filter_probes', 'filter_probes', { boolean: true }),
      multi_config_metric('gene_expression', 'force_cells', 'force_cells', { float: true }),
      multi_config_metric('gene_expression', 'align_first', 'align_first', { boolean: true }, name='gene_expression_align_first'),
      multi_config_metric('gene_expression', 'r1_length', 'r1_length', { float: true }, name='gene_expression_r1_length'),
      multi_config_metric('gene_expression', 'r2_length', 'r2_length', { float: true }, name='gene_expression_r2_length'),
      multi_config_specified('gene_expression', 'reference_path', 'reference', name='gene_expression_reference'),
      multi_config_metric('gene_expression', 'global_minimum_umis', 'global_minimum_umis', { float: true }),
      multi_config_metric('gene_expression', 'include_introns', 'include_introns', { boolean: true }),
      multi_config_metric('gene_expression', 'max_mito_percent', 'max_mito_percent', { float: true }),
      multi_config_metric('gene_expression', 'min_assignment_confidence', 'min_assignment_confidence', { float: true }),
      multi_config_metric('gene_expression', 'min_major_probe_bc_frac', 'min_major_probe_bc_frac', { float: true }),
      multi_config_metric('gene_expression', 'minimap_preset', 'minimap_preset', {
        match: [
          { exp: '^splice$', key: 'splice' },
          { exp: '^splice:hq$', key: 'splice_hq' },
          { exp: '^splice:sr$', key: 'splice_sr' },
        ],
      }),
      multi_config_metric('gene_expression', 'no_secondary_analysis', 'no_secondary_analysis', { boolean: true }, name='nosecondary'),
      multi_config_specified('gene_expression', 'probe_set', 'probe_set'),
      multi_config_metric('gene_expression', 'skip_cell_annotation', 'skip_cell_annotation', { boolean: true }),
      multi_config_specified('gene_expression', 'star_parameters', 'star_parameters'),
      multi_config_specified('gene_expression', 'tenx_cloud_token_path', 'tenx_cloud_token_path'),
      multi_config_metric('gene_expression', 'umi_min_read_length', 'umi_min_read_length', { float: true }),
      // [feature] parameters.
      multi_config_metric('feature', 'crispr_probe_barcode_location', 'crispr_probe_barcode_location', { float: true }),
      multi_config_metric('feature', 'r1_length', 'r1_length', { float: true }, name='feature_r1_length'),
      multi_config_metric('feature', 'r2_length', 'r2_length', { float: true }, name='feature_r2_length'),
      multi_config_specified('feature', 'reference_path', 'reference', name='feature_reference'),
      multi_config_metric('feature', 'filter_aggregates', 'filter_aggregates', { boolean: true }),
      multi_config_metric('feature', 'min_crispr_reads_per_umi', 'min_crispr_reads_per_umi', { float: true }),
      multi_config_metric('feature', 'min_crispr_umi', 'min_crispr_umi', { float: true }),
      // [vdj] parameters.
      multi_config_metric('vdj', 'denovo', 'denovo', { boolean: true }),
      multi_config_specified('vdj', 'inner_enrichment_primers', 'inner_enrichment_primers'),
      multi_config_metric('vdj', 'max_reads_per_barcode', 'max_reads_per_barcode', { float: true }, name='max_reads_per_barcode'),
      multi_config_metric('vdj', 'min_assembled_umis', 'min_assembled_umis', { float: true }),
      multi_config_metric('vdj', 'min_contig_length', 'min_contig_length', { float: true }),
      multi_config_metric('vdj', 'min_junction_umis', 'min_junction_umis', { float: true }),
      multi_config_metric('vdj', 'multiplet_filter', 'multiplet_filter', { boolean: true }),
      multi_config_metric('vdj', 'r1_length', 'r1_length', { float: true }),
      multi_config_metric('vdj', 'r2_length', 'r2_length', { float: true }),
      multi_config_metric('vdj', 'shared_contig_filter', 'shared_contig_filter', { boolean: true }),
      multi_config_metric('vdj', 'skip_clonotyping', 'skip_clonotyping', { boolean: true }),
      multi_config_metric('vdj', 'umi_baseline_filter', 'umi_baseline_filter', { boolean: true }),
      multi_config_specified('vdj', 'reference_path', 'reference', name='vdj_reference'),
    ] + shared.martian_metrics(
      [
        'count_success',
        'vdj_success',
        'aggr_success',
        'annotate_success',
        'reanalyze_success',
        'mkvdjref_success',
        'mkfastq_success',
        'mkref_success',
      ],
      [
        'count_failure',
        'vdj_failure',
        'aggr_failure',
        'annotate_failure',
        'reanalyze_failure',
        'mkvdjref_failure',
        'mkfastq_failure',
        'mkref_failure',
      ],
      no_perf_success_groups=['mkref_success', 'mkvdjref_success'],
    ) + [
      {
        file_content: { json_path: ['samples_count'], path: ['${aggr_metrics}'] },
        groups: ['aggr_success'],
        name: 'samples_count',
        values: { float: true },
      },
      {
        file_content: { json_path: ['reference_genomes'], path: ['${lib_metrics}'] },
        groups: ['count_success', 'vdj_success'],
        name: 'reference_genomes',
        preset: 'reference_genomes',
      },
      {
        file_content: { json_path: ['vdj_reference_genomes'], path: ['${vdj_lib_metrics}'] },
        groups: ['library_metrics_vdj'],
        name: 'vdj_reference_genomes',
        preset: 'reference_genomes',
      },
      {
        file_content: { json_path: ['target_panel_hash'], path: ['${lib_metrics}'] },
        groups: ['count_success'],
        name: 'target_panel_hash',
        preset: 'target_panel_hash',
      },
      {
        file_content: { json_path: ['target_panel_name'], path: ['${lib_metrics}'] },
        groups: ['count_success'],
        name: 'target_panel_name',
        preset: 'target_panel_name',
      },
      {
        file_content: { json_path: ['chemistry_name'], path: ['${lib_metrics}'] },
        groups: ['count_success', 'vdj_success'],
        name: 'chemistry_name',
        preset: 'chemistry',
      },
    ] +
    [
      {
        file_content: { json_path: ['chemistry_defs', x[1], 'name'], path: ['${lib_metrics}'] },
        groups: ['count_success', 'sample_metrics'],
        name: x[0] + '_chemistry',
        preset: 'chemistry',
      }
      for x in [
        ['ANTIBODY', 'Antibody Capture'],
        ['ANTIGEN', 'Antigen Capture'],
        ['CRISPR', 'CRISPR Guide Capture'],
        ['Custom', 'Custom'],
        ['GEX', 'Gene Expression'],
        ['MULTIPLEXING', 'Multiplexing Capture'],
        ['VDJ', 'VDJ'],
        ['VDJ_B', 'VDJ-B'],
        ['VDJ_T', 'VDJ-T'],
        ['VDJ_T_GD', 'VDJ-T-GD'],
      ]
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'barcode_subseq_0_tot_count',
        'barcode_subseq_0_obs_count',
        'barcode_subseq_0_exp_count',
        'barcode_subseq_0_logp',
        'barcode_subseq_0_ge_0_count',
        'barcode_subseq_0_ge_1_count',
        'barcode_subseq_0_ge_2_count',
        'barcode_subseq_0_ge_3_count',
        'barcode_subseq_0_ge_4_count',
        'barcode_subseq_0_ge_5_count',
        'barcode_subseq_1_tot_count',
        'barcode_subseq_1_obs_count',
        'barcode_subseq_1_exp_count',
        'barcode_subseq_1_logp',
        'barcode_subseq_1_ge_0_count',
        'barcode_subseq_1_ge_1_count',
        'barcode_subseq_1_ge_2_count',
        'barcode_subseq_1_ge_3_count',
        'barcode_subseq_1_ge_4_count',
        'barcode_subseq_1_ge_5_count',
        'barcode_subseq_sum_logp',
      ]
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'ANTIBODY_bc_bases_with_q30_frac',
        'ANTIBODY_bc_bases_with_q30_in_gel_bead_frac',
        'ANTIBODY_bc_bases_with_q30_in_probe_frac',
        'ANTIBODY_feature_reads_in_cells',
        'ANTIBODY_filtered_bcs_transcriptome_union',
        'ANTIBODY_frac_feature_reads_usable',
        'ANTIBODY_good_bc_frac',
        'ANTIBODY_good_bc_in_gel_bead_frac',
        'ANTIBODY_good_bc_in_probe_frac',
        'ANTIBODY_good_umi_frac',
        'ANTIBODY_multi_cdna_pcr_dupe_reads_frac',
        'ANTIBODY_read_bases_with_q30_frac',
        'ANTIBODY_reads_lost_to_aggregate_GEMs',
        'ANTIBODY_reads_per_cell',
        'ANTIBODY_recognized_feature_bc_frac',
        'ANTIBODY_total_read_pairs',
        'ANTIBODY_umi_bases_with_q30_frac',
        'ANTIBODY_unprocessed_read_pairs',
      ]
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'ANTIGEN_bc_bases_with_q30_frac',
        'ANTIGEN_bc_bases_with_q30_in_gel_bead_frac',
        'ANTIGEN_bc_bases_with_q30_in_probe_frac',
        'ANTIGEN_feature_reads_in_cells',
        'ANTIGEN_good_bc_frac',
        'ANTIGEN_good_umi_frac',
        'ANTIGEN_multi_cdna_pcr_dupe_reads_frac',
        'ANTIGEN_read_bases_with_q30_frac',
        'ANTIGEN_reads_per_cell',
        'ANTIGEN_total_read_pairs',
        'ANTIGEN_umi_bases_with_q30_frac',
        'ANTIGEN_unprocessed_read_pairs',
      ]
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'CRISPR_bc_bases_with_q30_frac',
        'CRISPR_bc_bases_with_q30_in_gel_bead_frac',
        'CRISPR_bc_bases_with_q30_in_probe_frac',
        'CRISPR_feature_bc_extracted_frac',
        'CRISPR_feature_reads_in_cells',
        'CRISPR_frac_feature_reads_usable',
        'CRISPR_good_bc_frac',
        'CRISPR_good_bc_in_gel_bead_frac',
        'CRISPR_good_bc_in_probe_frac',
        'CRISPR_good_umi_frac',
        'CRISPR_multi_cdna_pcr_dupe_reads_frac',
        'CRISPR_read_bases_with_q30_frac',
        'CRISPR_reads_per_cell',
        'CRISPR_recognized_feature_bc_frac',
        'CRISPR_total_read_pairs',
        'CRISPR_umi_bases_with_q30_frac',
        'CRISPR_unprocessed_read_pairs',
        'CRISPR_unrecognized_feature_bc_frac',
      ]
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'Custom_bc_bases_with_q30_frac',
        'Custom_bc_bases_with_q30_in_gel_bead_frac',
        'Custom_bc_bases_with_q30_in_probe_frac',
        'Custom_feature_reads_in_cells',
        'Custom_frac_feature_reads_usable',
        'Custom_good_bc_frac',
        'Custom_good_bc_in_gel_bead_frac',
        'Custom_good_bc_in_probe_frac',
        'Custom_good_umi_frac',
        'Custom_multi_cdna_pcr_dupe_reads_frac',
        'Custom_read_bases_with_q30_frac',
        'Custom_reads_per_cell',
        'Custom_recognized_feature_bc_frac',
        'Custom_total_read_pairs',
        'Custom_umi_bases_with_q30_frac',
        'Custom_unprocessed_read_pairs',
      ]
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'MULTIPLEXING_bc_bases_with_q30_frac',
        'MULTIPLEXING_bc_bases_with_q30_in_gel_bead_frac',
        'MULTIPLEXING_bc_bases_with_q30_in_probe_frac',
        'MULTIPLEXING_feature_reads_in_cells',
        'MULTIPLEXING_good_bc_frac',
        'MULTIPLEXING_good_umi_frac',
        'MULTIPLEXING_multi_cdna_pcr_dupe_reads_frac',
        'MULTIPLEXING_read_bases_with_q30_frac',
        'MULTIPLEXING_reads_per_cell',
        'MULTIPLEXING_total_read_pairs',
        'MULTIPLEXING_umi_bases_with_q30_frac',
        'MULTIPLEXING_unprocessed_read_pairs',
      ]
    ] +
    [
      // Whether the run used the align-first ingest path.
      {
        file_content: {
          json_path: ['align_first'],
          path: ['${lib_metrics}'],
        },
        groups: ['count_success'],
        name: 'align_first',
        values: {
          boolean: true,
        },
      },
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'bc_bases_with_q30_frac',
        'bc_bases_with_q30_in_gel_bead_frac',
        'bc_bases_with_q30_in_probe_frac',
        'estimated_gdna_content',
        'estimated_gdna_unspliced_threshold',
        'filtered_bcs_mean_counts',
        'filtered_bcs_median_counts',
        'filtered_bcs_transcriptome_union',
        'filtered_reads_per_filtered_bc',
        'good_bc_frac',
        'good_umi_frac',
        'multi_cdna_pcr_dupe_reads_frac',
        'multi_filtered_bcs_conf_mapped_barcoded_reads_cum_frac',
        'multi_transcriptome_conf_mapped_reads_frac',
        'multi_transcriptome_half_mapped_reads_frac',
        'multi_transcriptome_mapped_reads_frac',
        'multi_transcriptome_split_mapped_reads_frac',
        'multi_transcriptome_targeted_conf_mapped_reads_frac',
        'read_bases_with_q30_frac',
        'reads_per_cell',
        'total_cell_associated_partitions',
        'total_read_pairs',
        'total_singlets',
        'umi_bases_with_q30_frac',
        'unprocessed_read_pairs',
      ]
    ] +
    [
      lib_metrics_float(name, ['count_success'])
      for name in barcode_rank_knee_metric_names
    ] +
    [
      sample_metrics_float(name)
      for name in barcode_rank_knee_metric_names
    ] +
    [
      lib_metrics_float(name, ['count_success'])
      for name in [
        'samples_with_any_singlets',
        'sample_tags_count',
      ]
    ] +
    [
      {
        file_content: { json_path: ['sample_multiplexing_method'], path: ['${lib_metrics}'] },
        groups: ['count_success'],
        name: 'sample_multiplexing_method',
        values: {
          match: [
            { exp: 'CMO' },
            { exp: 'Hashtag' },
            { exp: 'None' },
            { exp: 'OH' },
            { exp: 'RTL' },
          ],
        },
      },
    ] +
    [
      lib_metrics_float(name, ['count_success'])
      for name in [
        'raw_matrix_barcodes_count',
        'raw_matrix_features_count',
        'raw_matrix_nonzero_entries_count',
        'filtered_matrix_barcodes_count',
        'filtered_matrix_features_count',
        'filtered_matrix_nonzero_entries_count',
        'raw_matrix_feature_type_count',
        'filtered_matrix_feature_type_count',
        'ANTIBODY_raw_matrix_feature_type_count',
        'ANTIBODY_filtered_matrix_feature_type_count',
        'ANTIGEN_raw_matrix_feature_type_count',
        'ANTIGEN_filtered_matrix_feature_type_count',
        'CRISPR_raw_matrix_feature_type_count',
        'CRISPR_filtered_matrix_feature_type_count',
        'Custom_raw_matrix_feature_type_count',
        'Custom_filtered_matrix_feature_type_count',
        'MULTIPLEXING_raw_matrix_feature_type_count',
        'MULTIPLEXING_filtered_matrix_feature_type_count',
        'raw_probe_matrix_features_count',
        'raw_probe_matrix_nonzero_entries_count',
        'raw_probe_matrix_gapfill_probes_count',
        'detected_hashtag_feature_count',
        'hashtag_reference_version',
      ] + pattern_anchoring_count_names
    ] +
    [
      path_metric_float(name, '${vdj_lib_metrics}', ['library_metrics_vdj'])
      for name in vdj_library_keys
    ] +
    [
      object_path_metric_float(t.prefix, name, '${' + t.key + '_lib_metrics}', ['count_success'])
      for t in vdj_lib_types
      for name in vdj_library_keys + ['VDJ_fastq_id_components']
    ] +
    [
      {
        file_content: { json_path: ['vdj_reference_genomes'], path: ['${' + t.key + '_lib_metrics}'] },
        groups: ['count_success'],
        name: 'vdj_reference_genomes',
        object: t.prefix,
        preset: 'reference_genomes',
      }
      for t in vdj_lib_types
    ] +
    [
      {
        file_content: { json_path: [key], path: ['${' + t.key + '_lib_metrics}'] },
        groups: ['count_success'],
        name: key,
        object: t.prefix,
        preset: 'sequencer_platform',
      }
      for t in vdj_lib_types
      for key in ['VDJ_inferred_platform', 'config_declared_platform']
    ] +
    [
      sample_metrics_float(name)
      for name in [
        'ANTIBODY_feature_reads_in_cells',
        'ANTIBODY_multi_filtered_bcs',
        'ANTIBODY_multi_filtered_bcs_mean_counts',
        'ANTIBODY_multi_filtered_bcs_median_counts',
        'ANTIBODY_multi_usable_reads_per_filtered_bc',
        'ANTIBODY_reads_lost_to_aggregate_GEMs',
        'ANTIBODY_recognized_feature_bc_frac_in_filtered_barcodes',
        'ANTIBODY_total_read_pairs_in_filtered_barcodes',
        'ANTIGEN_feature_reads_in_cells',
        'ANTIGEN_multi_filtered_bcs',
        'ANTIGEN_multi_filtered_bcs_mean_counts',
        'ANTIGEN_multi_filtered_bcs_median_counts',
        'ANTIGEN_multi_usable_reads_per_filtered_bc',
        'ANTIGEN_total_read_pairs_in_filtered_barcodes',
        'CRISPR_feature_bc_extracted_frac_in_filtered_barcodes',
        'CRISPR_feature_reads_in_cells',
        'CRISPR_frac_cells_with_multiple_protospacer',
        'CRISPR_frac_cells_with_protospacer',
        'CRISPR_multi_filtered_bcs',
        'CRISPR_multi_filtered_bcs_mean_counts',
        'CRISPR_multi_filtered_bcs_median_counts',
        'CRISPR_multi_usable_reads_per_filtered_bc',
        'CRISPR_recognized_feature_bc_frac_in_filtered_barcodes',
        'CRISPR_total_read_pairs_in_filtered_barcodes',
        'CRISPR_unrecognized_feature_bc_frac_in_filtered_barcodes',
        'Custom_feature_reads_in_cells',
        'Custom_multi_filtered_bcs',
        'Custom_multi_filtered_bcs_mean_counts',
        'Custom_multi_filtered_bcs_median_counts',
        'Custom_multi_usable_reads_per_filtered_bc',
        'Custom_recognized_feature_bc_frac_in_filtered_barcodes',
        'Custom_total_read_pairs_in_filtered_barcodes',
        'MULTIPLEXING_multi_filtered_bcs',
        'MULTIPLEXING_multi_filtered_bcs_mean_counts',
        'MULTIPLEXING_multi_filtered_bcs_median_counts',
        'MULTIPLEXING_multi_usable_reads_per_filtered_bc',
        'estimated_gdna_content',
        'estimated_gdna_unspliced_threshold',
        'filtered_bcs_mean_counts',
        'filtered_bcs_median_counts',
        'filtered_reads_per_filtered_bc',
        'median_genes_per_singlet',
        'median_umi_per_singlet',
        'multi_filtered_bcs_conf_mapped_barcoded_reads_cum_frac',
        'multi_transcriptome_conf_mapped_reads_frac_in_filtered_barcodes',
        'multi_transcriptome_half_mapped_reads_frac_in_filtered_barcodes',
        'multi_transcriptome_mapped_reads_frac_in_filtered_barcodes',
        'multi_transcriptome_split_mapped_reads_frac_in_filtered_barcodes',
        'multi_transcriptome_targeted_conf_mapped_reads_frac_in_filtered_barcodes',
        'sample_tags_count',
        'singlets_assigned_to_other_samples',
        'singlets_assigned_to_this_sample',
        'total_genes_detected',
        'total_read_pairs_in_filtered_barcodes',
        'total_singlets',
      ]
    ] +
    [
      {
        file_content: {
          json_path: [
            'sample_multiplexing_method',
          ],
          path: [
            '${sample_metrics}',
          ],
        },
        groups: [
          'sample_metrics',
        ],
        name: 'sample_multiplexing_method',
        values: {
          match: [
            {
              exp: 'None',
            },
            {
              exp: 'RTL',
            },
            {
              exp: 'OH',
            },
            {
              exp: 'CMO',
            },
            {
              exp: 'Hashtag',
            },
          ],
        },
      },
      {
        file_content: {
          json_path: [
            'sample_tags',
          ],
          path: [
            '${sample_metrics}',
          ],
        },
        groups: [
          'sample_metrics',
        ],
        name: 'sample_tags',
        values: {
          match: sample_tag_matches,
        },
      },
    ] +
    [
      object_path_metric_float(t.prefix, name, '${' + t.key + '_sample_metrics}', ['sample_metrics'])
      for t in vdj_lib_types
      for name in vdj_sample_keys
    ] +
    [
      object_map_entry_metric_float(
        t.prefix,
        m.metric_prefix + '_' + label,
        m.map,
        label,
        '${' + t.key + '_sample_metrics}',
        ['sample_metrics'],
      )
      for t in vdj_lib_types
      for m in vdj_sample_map_keys
      for label in m.labels
    ] +
    cell_annotation_metrics('${lib_metrics}', ['annotate_success']) +
    cell_annotation_metrics('${sample_metrics}', ['sample_metrics']) +
    // metrics related to the sequencing platform(s)
    [
      {
        file_content: {
          json_path: ['fastq_id_components'],
          path: ['${lib_metrics}'],
        },
        groups: count_vdj_groups,
        name: 'GEX_fastq_id_components',
        values: { float: true },
      },
    ] +
    [
      lib_metrics_float(name)
      for name in [
        'ANTIBODY_fastq_id_components',
        'ANTIGEN_fastq_id_components',
        'CRISPR_fastq_id_components',
        'MULTIPLEXING_fastq_id_components',
        'Custom_fastq_id_components',
      ]
    ] +
    [
      path_metric_float(name, '${vdj_lib_metrics}', ['vdj_success'])
      for name in [
        'VDJ_fastq_id_components',
      ]
    ] +
    // sequencer platform inferred from FASTQ headers
    [
      lib_metrics_preset('GEX_inferred_platform', 'inferred_platform', 'sequencer_platform'),
    ] +
    [
      lib_metrics_preset(name, name, 'sequencer_platform')
      for name in [
        'ANTIBODY_inferred_platform',
        'ANTIGEN_inferred_platform',
        'CRISPR_inferred_platform',
        'MULTIPLEXING_inferred_platform',
        'Custom_inferred_platform',
      ]
    ] +
    // sequencing platform declared for the library in the multi config CSV
    [
      lib_metrics_preset(
        'GEX_config_declared_platform', 'config_declared_platform', 'sequencer_platform'
      ),
    ] +
    [
      lib_metrics_preset(name, name, 'sequencer_platform')
      for name in [
        'ANTIBODY_config_declared_platform',
        'ANTIGEN_config_declared_platform',
        'CRISPR_config_declared_platform',
        'MULTIPLEXING_config_declared_platform',
        'Custom_config_declared_platform',
      ]
    ] +
    [
      {
        file_content: {
          json_path: [name],
          path: ['${vdj_lib_metrics}'],
        },
        groups: ['vdj_success'],
        name: name,
        preset: 'sequencer_platform',
      }
      for name in [
        'VDJ_inferred_platform',
      ]
    ] +
    // sequencing platform declared for the VDJ library in the multi config CSV
    [
      {
        file_content: {
          json_path: ['config_declared_platform'],
          path: ['${vdj_lib_metrics}'],
        },
        groups: ['vdj_success'],
        name: 'VDJ_config_declared_platform',
        preset: 'sequencer_platform',
      },
    ],

  presets: shared.presets + shared.cr_sr_presets + {
    chemistry: {
      match: [
        named_re_matcher(k, insensitive=true)
        for k in [
          'auto',
          'custom',
          'threeprime',
          'fiveprime',
          'sc3pv1',
          'sc3pv2',
          'sc3pv3-polya',
          'sc3pv3-cs1',
          'sc3pv4-polya',
          'sc3pv4-cs1',
          'sc3pv4-polya-ocm',
          'sc3pv4-cs1-ocm',
          'sc3pv3ht-polya',
          'sc3pv3ht-cs1',
        ]
      ] + [
        {
          exp: '(?i)^%s$' % std.strReplace(k, '-', '-?'),
          key: k,
        }
        for k in [
          'sc5p-pe',
          'sc5p-pe-v3',
          'sc5p-pe-ocm-v3',
          'sc5p-r2',
          'sc5p-r2-v3',
          'sc5p-r2-ocm-v3',
          'sc5pht',
          'sc-fb',
        ]
      ] + [
        named_re_matcher(k, insensitive=true)
        for k in [
          'sfrp',
          'sfrp-no-trim-r2',
          'mfrp-rna',
          'mfrp-ab',
          'mfrp-crispr',
          'mfrp-47',
          'mfrp-96-r1',
          'mfrp-96-rna-r2',
          'mfrp-uncollapsed',
          'mfrp-rna-r1',
          'mfrp-ab-r1',
          'mfrp-ab-r2pos50',
          'mfrp-r1-48-uncollapsed',
          'mfrp-r1-no-trim-r2',
          'flex-v2-96-r1',
          'flex-v2-96-rna-r2',
          'flex-v2-r1',
          'flex-v2-r1:71',
          'flex-v2-rna-r2',
          'flex-v2-ab-r2:45',
          'flex-v2-ab-r2:64',
          'flex-v2-crispr-r2:1',
          'flex-v2-singleplex',
          'arc-v1',
          'scvdj',
          'scvdj-v3',
          'scvdj-v3-ocm',
          'scvdj-r2',
          'scvdj-r2-v3',
          'scvdj-r2-ocm-v3',
          'mfrp',
          'mfrp-r1',
          'flex-v2-r2',
          'sc3pv3',
          'sc3pv3ht',
          'sc3pv4',
          'sc3pv4ocm',
        ]
      ] + [
        {
          exp: '.*',
          key: 'unknown',
        },
      ],
    },
  },
}
