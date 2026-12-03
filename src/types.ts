export interface BioModule {
  id: string;
  title: string;
  color: string;
  direction_mix: string;
  new_genes: string[];
  beyond207_genes: string[];
  summary: string;
}

export interface GiantAuditRow {
  gene: string;
  category: string;
  n_variants: number;
  n_plof: number;
  bf_joint: number;
  kosmicki_gene_p: string;
}

export interface HeightSummary {
  cohort: string;
  n_samples: number;
  n_common_conditioned: number;
  n_raw_variants_file: number;
  n_coding_variants_raw: number;
  n_coding_variants_pruned: number;
  n_ld_pruned_removed: number;
  n_genes_tested: number;
  cm_per_sd: number;
  calibration: {
    n_variants_total: number;
    med_z_raw: number;
    mad_z_raw: number;
    lam_meta: number;
    mu_meta: number;
    gene_level_lambda_gc: number;
    tau0_trim005: number;
    tau0_trim025: number;
    tau0_used: number;
    prior_scales: number[];
  };
  igll5_audit: {
    n_variants: number;
    bf_joint: number;
  };
  counts: {
    total_ge_4: number;
    total_ge_3: number;
    total_ge_2: number;
    short_ge_2: number;
    tall_ge_2: number;
    new_genep_ge_4: number;
    new_genep_ge_3: number;
    new_genep_ge_2: number;
    new_all_masks_ge_3: number;
    new_all_masks_ge_2: number;
    beyond_top207_ge_4: number;
    beyond_top207_ge_3: number;
    beyond_top207_ge_2: number;
    short_new_ge_2: number;
    tall_new_ge_2: number;
    kosmicki_exome_bonf_genes: number;
    kosmicki_top207_genes: number;
  };
  driver_counts_228: Record<string, number>;
  driver_counts_new43: Record<string, number>;
  giant_and_chip_audit: GiantAuditRow[];
  bio_modules: BioModule[];
}

export interface HeightDiscovery {
  gene_id: string;
  gene: string;
  chr: string;
  n_variants: number;
  n_plof: number;
  n_missense: number;
  sum_mac: number;
  mad_gene: number;
  bf_joint: number;
  bf_joint_s010: number | null;
  bf_joint_af0001: number | null;
  bf_intercept: number;
  bf_beta_bma: number;
  bf_lof: number;
  bf_am: number;
  bf_con: number;
  bf_m4: number;
  bf_m5: number;
  bf_m6: number;
  bf_m7: number;
  alpha_map: number;
  beta_lof_map: number;
  beta_am_map: number;
  beta_con_map: number;
  primary_driver: string;
  primary_key: string;
  driver_profile: string;
  is_multi_driver: boolean;
  direction: string;
  driver_effect_sd: number;
  driver_effect_cm: number;
  best_slope_model: string;
  best_slope_bf: number;
  kosmicki_gene_p: string;
  kosmicki_gene_p_num: number | null;
  kosmicki_gene_p_rank: number | null;
  kosmicki_min_all_p: string;
  kosmicki_min_all_p_num: number | null;
  kosmicki_strongest_mask: string;
  novelty_tier: string;
  is_new_beyond_genep: boolean;
  is_new_beyond_all_masks: boolean;
  is_beyond_top207: boolean;
  bf_loo1: number | null;
  bio_note: string;
}

export interface GradientBin {
  label: string;
  n: number;
  mean_sd: number | null;
  se_sd: number | null;
  mean_cm: number | null;
  sum_mac: number;
}

export interface GeneGradient {
  gene: string;
  n_variants: number;
  n_plof: number;
  bins: GradientBin[];
  top_variant_z: number;
  top_variant_mac: number;
  bf_loo1_max_axis: number;
}

export interface PathwayRow {
  db: string;
  term: string;
  k: number;
  K: number;
  fe: number;
  fe_vc: number;
  p: string;
  q: number;
  genes: string[];
}

export interface PathwayBucket {
  n_genes: number;
  n_terms_fdr05: number;
  mechanistic: PathwayRow[];
  clinical: PathwayRow[];
}

export interface VideoChapter {
  id: number;
  title: string;
  short: string;
  start: number;
  duration: number;
  timestamp: string;
}

export interface VideoChaptersData {
  total_duration: number;
  total_mmss: string;
  chapters: VideoChapter[];
}
