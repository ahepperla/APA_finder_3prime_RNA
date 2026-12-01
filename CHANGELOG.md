# Changelog

What each PACusage version changes, newest first, and what that means for an
analysis started with an earlier version. After any update, rebuild the
Apptainer image. The README's
[Reproducibility and -resume](README.md#reproducibility-and--resume) section
says which steps `-resume` reruns.

## 0.11.2 (2026-12-01)

Makes the documentation, `--help`, and the report quicker to read. Tables and
figures are those of 0.11.1.

- `nextflow run . --help` lists the 36 common parameters, and
  `--help --show_hidden` lists all 96. Hidden parameters work as before.
  `manifest/resolved_params.yaml` gains `show_hidden: false`.
- Each figure in the report has a short caption, with the rest of its
  explanation under "How to read it", and a guide at the top links to the
  report's main sections.
- The README is a quick start. The version notes moved here, and the caveats
  in reading APA patterns to `docs/output_columns.md`.
- The parameter schema changed, so `-resume` of an analysis started with
  0.11.1 reruns every step from the alignment scan.

## 0.11.1 (2026-10-06)

Fixes a crash in ANNOTATE_PACS. A proximal-tag PAC near a contig's end can
have a merged peak off the contig, and 0.11.0 failed when it checked that peak
for internal priming. Nothing lies past such a peak, so it is never flagged.
Results are otherwise those of 0.11.0.

## 0.11.0 (2026-10-05)

Checks a proximal-tag PAC for internal priming past each of its merged peaks,
and lets a run of A's count up to half a discovery bin past the 20-nt window.
Exact-boundary flags are unchanged.

- Proximal-tag results move. In one Plasmidsaurus data set, the flagged
  share of intronic PACs rose from 32% to 46%, of PACs downstream of
  genes from 24% to 34%, and of last-exon PACs from 10% to 15%. About 3%
  of last-exon PACs with a poly(A) signal were newly flagged.
- Flagged PACs are still tested. Their gains and losses become candidates,
  and the patterns they alone support take the
  `_potential_internal_priming` suffix.
- The atlas gains `internal_priming_coordinates`, which reseeds the
  statistics of every run. A rerun starts from discovery; alignments are
  not read again.

## 0.10.0 (2026-10-04)

Gives usage that moves past a gene's annotated end its own APA patterns,
`downstream_gain` and `downstream_loss`. Calls and p-values are unchanged.

- `downstream_of_gene` PACs no longer join the gene's 3′-most last exon
  for patterns. Genes labeled `utr_lengthening` or `utr_shortening`
  because of such a PAC now get a downstream pattern.
- The `.genes` tables gain `delta_downstream_share` after
  `delta_intronic_share`. Scripts that select columns by position need
  updating.
- The shared-pattern grid centers its legend on the figure, in four rows,
  and wraps its subtitle, so it fits two comparisons with long gene names.
- A concordance figure one panel wide, as with two comparisons, breaks its
  subtitle and axis titles into shorter lines and is 3/8 inch taller, so
  its text stays on the page.

## 0.9.1 (2026-10-03)

Adds `min_group_gene_cpm` (default 0, off), an optional expression floor for
the depth rule of 0.9.0. Results are unchanged at the default.

## 0.9.0 (2026-10-03)

Tests a gene in a comparison only when both groups have depth:
`event_min_supporting_samples` samples with `min_site_usage_gene_reads` reads
at the gene. Calls change: genes nearly silent in a group are no longer tested
there, and each comparison's corrections run over fewer genes. The skipped
genes, including those turned on or off, are in the new
`CONDITION_vs_CONTROL.genes_without_depth.tsv.gz` and in `event_counts`.

## 0.8.2 (2026-10-03)

Keeps figure text on the page. The PCA legend sits beside the panel, every
figure has room for its last axis label, long comparison titles wrap, and gene
labels are pushed apart harder so they no longer overlap. Figures only; tables
are unchanged.

## 0.8.1 (2026-10-03)

Adds a panel for all tested PACs, unflagged and flagged, to the APA pattern
counts in `event_counts`. Tables are unchanged.

## 0.8.0 (2026-10-02)

Names each gene's shift once. The calls and every existing column are
unchanged.

- The `.genes` tables gain seven `shift_` columns after `apa_pattern`.
  Scripts that select columns by position need updating.
- The `CONDITION_vs_CONTROL.calls_by_gene_region` figures are now
  `CONDITION_vs_CONTROL.shifts_by_gene_region`, which count genes by
  where their usage moved from and to.
- `event_counts` counts genes rather than PACs. The volcano labels each
  gene once.

## 0.7.0 (2026-10-01)

Raises the `active_pac_min_pau` default from 0.05 to 0.10, the same as
`min_abs_delta_pau`. At 0.05 a PAC could count as active yet never be called
gained or lost, since its change could not reach 0.10. `active_pacs_change`
results change; set 0.05 to keep the old counts.

## 0.6.1 (2026-10-01)

Adds `min_site_usage_dropouts` (default 0), which lets the usage filter's
default count fall short by that many samples. Results are unchanged at the
defaults.

## 0.6.0 (2026-10-01)

Changes which PACs are tested again. The usage filter counts qualifying
samples over the whole family, as in the DRIMSeq workflow, instead of
replicates within one condition, so it no longer depends on which sample
belongs to which condition.

- `min_site_usage_samples` (default empty: the family's smallest
  condition size) replaces `min_site_usage_replicates`, which is ignored
  if still set.
- The filtering reason `replicate_usage<F` is now `sample_usage<F`.

## 0.5.0 (2026-10-01)

Changes which PACs are tested. `min_site_usage` now applies per replicate
within a condition, not to the family's pooled reads, so results change even
with the same settings. The atlas is unchanged.

- New parameters: `min_site_usage_replicates` (default 0.75) and
  `min_site_usage_gene_reads` (default 10).
- The filtering reason `site_usage<F` is now `replicate_usage<F`.
- APA patterns take their threshold from the new
  `apa_pattern_min_change` (default 0.10), not from
  `min_abs_delta_pau`. With both at 0.10, patterns are unchanged.
- The figures are redrawn. Labels are placed with ggrepel, a new
  dependency, so rebuild the image or the Conda environment.
  `concordance` is a matrix of panels.

## 0.4.0 (2026-09-30)

Renames output columns and values so they read without knowing the pipeline.
Scripts written against earlier names need updating. The atlas columns change,
which reseeds the statistics.

- `CONDITION_vs_CONTROL.events.tsv.gz` is now `.calls.tsv.gz`, and
  `event_type` holds only PAC calls.
- The `CONDITION_vs_CONTROL.site_classes` figures are now
  `CONDITION_vs_CONTROL.calls_by_gene_region`.
- In the atlas and `.pacs`: `assignment_class` is `gene_region`, with
  values `last_exon`, `internal_exon`, `intron`, `downstream_of_gene`,
  and `intergenic`; `last_exon` is `last_exon_locus`;
  `supporting_condition` is `best_supporting_condition`.
- In `.pacs`: `pvalue_pac`, `pvalue_gene`, `lr`, and `df` are
  `pac_pvalue`, `gene_pvalue`, `pac_likelihood_ratio`, and
  `pac_degrees_of_freedom`; `control_detected_complexity` and
  `treatment_detected_complexity` are `control_active_pacs` and
  `treatment_active_pacs`.
- In `.genes` and `FAMILY.gene_omnibus`: `pvalue`, `lr`, and `df` are
  `gene_pvalue`, `gene_likelihood_ratio`, and `gene_degrees_of_freedom`;
  `complexity_change` (`gain`, `loss`) is `active_pacs_change` (`more`,
  `fewer`), counted with the new `active_pac_min_pau`.
- `apa_pattern` `other` is `unclassified_change`; `model_status`
  `drimseq` is `fitted`, and `drimseq_add_uniform` is
  `fitted_with_zero_count_stabilization`; the motif tables' `p_value` is
  `pvalue`.

## 0.3.0 (2026-09-30)

Changes proximal-tag atlases. Two discovery filters now reject peaks at
internal exon ends and pooled readthrough, which also reseeds the statistics.

- `constitutive_readthrough_min_replicate_support` is gone, and is
  ignored if still set.
- The `.genes` tables gain the `_potential_internal_priming` patterns.

## 0.2.0 (2026-09-29)

Changes the atlas (the `last_exon` column and refined terminal exons). The
atlas checksum seeds the statistics, so a rerun moves stabilized genes'
p-values and bootstrap intervals slightly.
