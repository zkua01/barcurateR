# Changelog

## barcurateR 0.3.2

### Changes

#### `classify.R`

- Removed outdated `fallback_label` from classification labels.
- [`rb_sequence_features()`](https://zkua01.github.io/barcurateR/reference/rb_classification.md)
  updated to use standardized sequence feature function
  [`rb_sequence_composition()`](https://zkua01.github.io/barcurateR/reference/rb_sequence_composition.md).
- Relabel ML classification results for clarity: `"ML_too_short"` for
  sequences that do not meet length requirements; `"ML_low_confidence"`
  for classifications that do not meet the confidence threshold
  (`confidence_threshold`).

#### `curate.R`

- [`rb_curate_reference()`](https://zkua01.github.io/barcurateR/reference/rb_curate_reference.md)
  now also stores the ML classification model metrics, ML classification
  model prediction confusion matrix, and the ML classification
  prediction results.
- [`rb_curate_reference()`](https://zkua01.github.io/barcurateR/reference/rb_curate_reference.md)
  now stores QC1 results as the `qc_table` instead of QC2 results.
- Fixed bug where ML classifier is skipped when any sequence type
  (`seq_type`) has length \< 2 in
  [`rb_curate_reference()`](https://zkua01.github.io/barcurateR/reference/rb_curate_reference.md).
- `is_numt` typo corrected from `"is_numts"` to `"is_numt"`.

#### `db-write.R`

- Replace `qc_reference` with `qc_pass1`.
- New functions `rb_prepare_predictions_table()` and
  [`rb_write_predictions_table()`](https://zkua01.github.io/barcurateR/reference/rb_write_db.md)
  to document the ML classification prediction result.

#### `diagnostics.R`

- [`rb_qc_summary()`](https://zkua01.github.io/barcurateR/reference/rb_diagnostics.md)
  to use `"qc_pass1"` instead of the outdated `"qc_reference"`.

#### `parse.R`

- [`rb_sequence_composition()`](https://zkua01.github.io/barcurateR/reference/rb_sequence_composition.md)
  updated to count A, C, G, T codes individually as well.

#### `qc.R`

- `system2(stdout = TRUE)` from `system2(stdout = FALSE)` to avoid
  warning messages.

## barcurateR 0.3.1

### Changes

#### `parse.r`

- [`rb_default_marker_patterns()`](https://zkua01.github.io/barcurateR/reference/rb_parse_sources.md)
  REGEX patterns updated to improve precision for categorizing sequence
  markers.
- Added context option for
  [`rb_extract_markers()`](https://zkua01.github.io/barcurateR/reference/rb_parse_sources.md)
  to use mitochondrial and nuclear sequence metadata to improve
  classification of sequences.

#### `qc.R`

- [`rb_check_rrna_integrity()`](https://zkua01.github.io/barcurateR/reference/rb_qc_checks.md)
  updated to include `18S` and `28S` as `rrna_genes` options.

#### `assignment.R`

*[`rb_score_assignments()`](https://zkua01.github.io/barcurateR/reference/rb_assignment.md)
scoring logic updated to reflect more realistic assignment confidence.
Current assignment result selection is sequentially based on 1) highest
`bitscore`, 2) highest percent identity (`pident`), 3) query coverage
(`qcov`). Ties are now determined based on relative (fractional)
tolerance of `bitscore` and `qcov` along with threshold for `pident`.*
Default `min_identity` for
[`rb_assign_blastn()`](https://zkua01.github.io/barcurateR/reference/rb_assignment.md)
and
[`rb_assign_edna()`](https://zkua01.github.io/barcurateR/reference/rb_assignment.md)
changed from `99` to `97`.

## barcurateR 0.3.0

### Key changes

- `sequence_gap` is now informational: gap characters and IUPAC codes no
  longer exclude a record from the passing set. Re-curate existing
  databases.
- `frameshifted` is now determined by internal stop codons in the best
  of six reading frames, not by sequence length modulo 3. Partial
  in-frame CDS (including the 658 bp Folmer barcode) are no longer
  flagged.
- [`rb_compile_qc_flags()`](https://zkua01.github.io/barcurateR/reference/rb_qc_pipeline.md)
  replaces the `extra_flag_fn` mechanism. `qc_flag` contains only
  excluding flags; informational conditions are in the new `qc_note`
  column.

### New features

- [`rb_sequence_composition()`](https://zkua01.github.io/barcurateR/reference/rb_sequence_composition.md)
  reports character-class composition without modifying sequences.
- [`rb_check_codons()`](https://zkua01.github.io/barcurateR/reference/rb_qc_checks.md)
  evaluates six frames, tolerates ambiguous codons, and ignores terminal
  stops. New metadata: `n_internal_stops`, `best_frame`,
  `coding_strand`, `frame_complete`, `codon_check_run`.
- [`rb_check_rrna_integrity()`](https://zkua01.github.io/barcurateR/reference/rb_qc_checks.md)
  reports `n_gap_chars`, `n_ambiguous`, `n_base`, `frac_ambig`,
  `max_gap_run`; length checks use biological length.
- Optional `max_ambiguous_frac` exclusion threshold in
  [`rb_compile_qc_flags()`](https://zkua01.github.io/barcurateR/reference/rb_qc_pipeline.md).

### Bug fixes

- Alignment padding no longer crashes
  [`DECIPHER::AlignSeqs()`](https://rdrr.io/pkg/DECIPHER/man/AlignSeqs.html)
  in
  [`rb_build_gene_tree()`](https://zkua01.github.io/barcurateR/reference/rb_build_gene_tree.md)
  and
  [`rb_run_barcode_gap()`](https://zkua01.github.io/barcurateR/reference/rb_barcode_gap_analysis.md).
- Classifier length feature uses biological rather than stored string
  length.
