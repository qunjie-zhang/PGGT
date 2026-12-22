# Changelog

All notable PGGT changes are documented in this file.

## 2.6.5

- Added `all_SV_position.tsv` to standalone `pggt-sv`, mapping all size-filtered
  VCF SV records to each occurrence of their graph segments on GFA W paths.
- Included SVs outside annotated genes and retained explicit statuses for graph
  segments without a resolvable W-path position.
- Added standalone `pggt-gene-search` to map requested GFF gene IDs to their
  overlapping graph segments and path coordinates.
- Avoided dense arrays for sparse numeric graph IDs and bounded graph parsing
  task queues to reduce memory peaks.
- Reused a disk-backed filtered-SV spool between component summaries and
  `all_SV_position.tsv`; gene search now retains only requested genes and
  streams overlap rows to the output.

## 2.6.0 pre-release audit - 2026-12-01

- Fixed SV multi-gene summary aggregation, missing VCF samples, reference-region
  handling and silent missing gene mappings; added output-level regression tests.
- Restrict the ML coding profile to the actual training set and retain it in the
  model audit; document the all-data fallback and pre-rescue feature table.
- Derive Swiss-Prot search prefilters from user thresholds.
- Use the installed CLI Python interpreter by default for shell subprocesses.
- Updated current and historical documentation status, SV usage, MIT license,
  author Junhao Cai, and source-distribution documentation coverage.
- Use a new output directory with this build; existing 2.6.0 done markers do not
  identify these source changes.

## 2.6.0 - 2026-11-21

- Integrated optional or required Swiss-Prot rescue into mode 2 after PU and
  same-component transfer.
- Ported the frozen 139-maize structural-completeness, short-protein,
  strong-homology and TE-title exclusion rules with configurable thresholds.
- Added unique-protein DIAMOND queries and retained raw-hit, rescue-table and
  JSON database/rule audit outputs.
- Preserved mode 1 and mode-2-without-database behavior. `auto` skips rescue
  when no database is supplied; `required` fails fast; `off` disables rescue.

## 2.5.0 - 2026-11-17

- Added `-m / --scoring-mode`; mode `1` preserves the original evidence-rule
  classifier and remains the default, while mode `2` enables k-mer Bagging-PU.
- Added independent positive seeds based on complete CDS structure, usable
  frame-aware hexamers and Pfam evidence. Legacy decisions are not training labels.
- Added component-hash train/validation/test splitting, component-balanced
  coding profiles, deterministic ensemble fitting and same-component transfer.
- Set the default mode-2 coding-like score cutoff to `0.18`; the score is
  explicitly reported as a ranking score rather than a calibrated probability.
- Removed any 200-aa exclusion from mode 2. Complete short CDS models with
  strong Pfam evidence can be independent positive seeds.
- Preserved module-3 table contracts and added retained ML model/feature audits.
- Generalized noncoding ID marking for other species: maize-style terminal
  `g` IDs still become `ng`, while other ID formats receive a `.ng` suffix.

## 1.4.0 - 2026-09-15

- Made expression input optional in the main workflow and module-3 shell/Python
  entries. Omission skips expression scoring while retaining other evidence,
  existing thresholds and strong coding-evidence rescue.
- Added skipped/missing/observed expression states and retained the expression
  audit table. Resume checks expression mode and file fingerprints.
- Added all-gene GFF3 alongside PASS-only GFF3. Lowercase ng IDs reuse the
  classification mapping; Parent references and multi-parent filtering are
  validated without requiring parent-first annotation order.
- Added the integer PAV/CNV matrix and dual W-only GFA views, with deterministic
  PASS representative reselection and valid empty coding outputs.
- Preserved legacy W paths as all-gene compatibility copies. Module 5 now
  requires classification mapping even when all genes are PASS.
- Added coverage and export checks on completion and resume. Use a new output
  directory when upgrading from 1.3.0 or changing expression mode/inputs.

## 1.3.0 - 2026-09-03

### Gene scoring

- Replaced the single `1.0` decision threshold with component-specific
  thresholds: `1.0` for singleton, `0.9` for one-to-one partial, and `0.8`
  for one-to-one allele and supported one-to-many components.
- Added a score-independent PASS rule requiring a complete CDS, a passing
  Pfam hit, and total exon length strictly greater than 200 bp.
- Added the applied threshold, strong-evidence rescue flag, and decision reason
  to the per-gene score table and summary counts.
- GFF biotype labels remain annotation metadata and do not override the
  evidence-based decision.

### Protein-coding GFF output

- Added module 6 and the `pggt-module6` command to create one filtered GFF3
  file per sample from module-3 PASS decisions.
- Module 6 selects `original_gene_id` values from
  `13.gene_id_mapping.tsv`, retains complete descendant feature hierarchies,
  preserves original identifiers and source order, and validates that every
  selected gene exists exactly once in the source GFF.
- Added `06.coding_gene_gff/coding_gene_gff_summary.tsv` with per-sample source,
  output, gene-count, feature-count, ID-policy, and order-policy auditing.

### Compatibility

- PGGT 1.2.0 output directories must not be resumed in place with PGGT 1.3.0.
  Start a new result directory; compatible prior Pfam results may still be
  reused with `--previous-pfam-results`.

## 1.2.0 - 2026-08-26

### Scoring

- Expanded module-3 scoring from singleton and eligible partial components to
  every gene in every component class.
- Corrected Pfam best-hit selection to prefer the smallest independent
  E-value, followed by the largest HMM coverage and domain name.
- Removed the obsolete `--partial-na-ratio` option because all genes are
  always scored.
- Renamed module-3 output to `03.gene_score` and its main table to
  `11.scored_gene_component_table.txt`; renamed module-4 output to
  `04.component_cnv`.
- Corrected the component-class spelling from `one_to_one_allel` to
  `one_to_one_allele`, including derived singleton ortholog class names.

### Pfam reuse

- Added `--previous-pfam-results` for a prior compact Pfam table, module-3
  directory, or complete PGGT result directory.
- Reuse is validated by the Pfam HMM fingerprint and protein sequence SHA256;
  only missing or changed protein sequences are scanned.
- Added the HMM fingerprint to new `07.pfam_scores.tsv` files.

### Noncoding IDs

- Changed the terminal `g` marker to `ng` for genes scoring below `1.0`.
- Added `13.gene_id_mapping.tsv` with the original ID, output ID, and decision.
- Propagated marked IDs through module-4 CNV regrouping and module-5 compact
  tables and W-only GFA output while retaining original GFF/protein lookup.

### Compatibility

- PGGT 1.1.0 result directories may be supplied to
  `--previous-pfam-results` when their module-3 Pfam log is retained and the
  Pfam HMM fingerprint matches.
- Legacy multi-domain rows use exact shared-cache hits or are rescanned because
  the 1.1 compact table cannot reconstruct the corrected best hit; no-domain
  and single-domain legacy rows remain directly reusable.
- PGGT 1.1.0 result directories must not be resumed in place with PGGT 1.2.0;
  use a new output directory.

## 1.1.0 - 2026-08-14

### Performance

- Replaced module-1 threaded W parsing with a bounded Linux fork process pool.
- Removed the multi-gigabyte `sample_segment_all_test.txt` intermediate.
- Added direct per-sample segment sharding and concurrent sorting.
- Replaced module-2 whole-genome FASTA loading with indexed `.fai` access.
- Added DIAMOND identity/coverage prefilters matching existing weak-evidence
  lower bounds.
- Streamed DIAMOND output into candidate filtering instead of writing the raw
  all-vs-all table.
- Replaced fixed Miniprot batches with a rolling task scheduler.

### Observability

- Added `00.run_info/module_timings.tsv` with per-module wall-clock timing and
  exit status.
- Added regression tests for every new runtime path.

### Compatibility

- Command-line options and biological scoring thresholds are unchanged.
- Low-scoring singleton and eligible partial genes are still marked as
  nocoding and retained in the main component table.
- PGGT 1.0.0 result directories should not be resumed with PGGT 1.1.0; start a
  new output directory.

## Versioning policy

Each major workflow change must be made in a new versioned package directory.
The package version, runtime version, README, workflow principles, changelog,
tests, wheel, and source distribution must be updated together. Published
version directories are retained unchanged.
