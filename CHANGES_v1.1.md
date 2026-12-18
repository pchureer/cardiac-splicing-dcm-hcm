# Changes in version 1.1

Version 1.1, 2026-12-17. DOI of this version: 10.5281/zenodo.25318954. Version 1.0 (27 October 2026) is 10.5281/zenodo.23681815.
The DOI 10.5281/zenodo.23681814 always points to the latest version.

No result of the main analysis changed between the two versions. Version 1.1 adds what the revised manuscript adds,
and gives the figure scripts and figures with their final wording.

## Added

**Additional cohorts.** Three small public cohorts with control hearts (Amsterdam PRJNA533243, Naples PRJNA291619,
GSE89714 / PRJNA352990) were analysed under a plan written before any of their results was seen
(Supplementary Information M11, Table S13).

- `tables/small_cohorts_REPORT.txt` and `tables/small_cohorts_concordance.tsv`: the results behind Table S13,
  written by `scripts/cluster/199_small_cohorts_phase2.sbatch`.
- 25 event tables `events/<type>_<cohort contrast>.all_events.tsv` (Zenodo only, in
  `events-additional-cohorts-v1.1.zip`): the per-event output of the same statistical script as for the main cohorts.
- rMATS was run by `194_small_cohorts_rmats.sbatch` / `194s_split_rmats.sh`; the screen for shared individuals was
  extended by `198_screen_extension.sbatch`. As for the main screen, the genotypes and the per-pair table of the
  extension are not deposited; the script that regenerates them from the public reads is.

**Direction concordance by cohort and event type** (Table S14).

- `tables/concordance_by_cohort_and_type.tsv` and `tables/concordance_by_type_REPORT.txt`, written by
  `scripts/cluster/200_concordance_by_cohort_and_type.sh`. The script first reproduces Table 2 exactly and stops if it does not.

**The panel of the identity screen.** `tables/identity_screen_panel_3820_sites.tsv`: the 3,820 sites at which genotypes were called.
It lists positions only and holds no genotype of any sample.

**Scripts new in this version (24).**

- `scripts/187_b3_b4_facts.py`
- `scripts/188_b5_b6_facts.py`
- `scripts/189_b7_tissue_source.py`
- `scripts/204_compare_lvef_regenerated.py`
- `scripts/208_deposit_v1_1.py`
- `scripts/cluster/186_b1_b2_facts.sh`
- `scripts/cluster/190_zenodo_upload.sh`
- `scripts/cluster/192_capture_software_versions.sh`
- `scripts/cluster/193_provenance_and_small_cohort_inventory.sh`
- `scripts/cluster/194_small_cohorts_rmats.sbatch`
- `scripts/cluster/194i_run_interactive.sh`
- `scripts/cluster/194s_split_rmats.sh`
- `scripts/cluster/195_remaining_facts.sh`
- `scripts/cluster/196_trimming_record_and_interfaces.sh`
- `scripts/cluster/197_condense_trimming_record.sh`
- `scripts/cluster/198_screen_extension.sbatch`
- `scripts/cluster/199_small_cohorts_phase2.sbatch`
- `scripts/cluster/200_concordance_by_cohort_and_type.sh`
- `scripts/cluster/205_regenerate_f5.sh`
- `scripts/cluster/206_regenerate_all_figures.sh`
- `scripts/patches/201_patch_figure_wording.py`
- `scripts/patches/202_patch_figure_wording_rest.py`
- `scripts/patches/203_patch_f5_titles.py`
- `scripts/patches/207_patch_f1_quiet_style.py`

**Scripts that version 1.0 should have held (8).** They are named in the manuscript or called by deposited
scripts, and were left out of version 1.0 by mistake: a script whose name contains `genotyp` was excluded by the
repository's own `.gitignore`, and scripts without a number were not collected.

- `scripts/cluster/27_genotype_concordance.sbatch`
- `scripts/cluster/VERIFY_HCM_RUN.sh`
- `scripts/cluster/rebuild_hcm_covariates.sh`
- `scripts/cluster/run_replication_rmats.sh`
- `scripts/lvef_correlation.py`
- `scripts/phase2_diffsplice.py`
- `scripts/phase2_diffsplice_v2.py`
- `scripts/replication_concordance.py`

**Early driver scripts (5).** The unnumbered batch scripts of the first runs in September 2026: rMATS for the
MAGNet comparisons with `--readLength 50`, BAM indexing for the replication cohorts, and the drivers of the first
statistical model (`phase2_diffsplice.py`). The published counts come from the later numbered scripts (125 bp
quantification, `phase2_diffsplice_v2.py`); these scripts are deposited as the record of the 50 bp runs.

- `scripts/cluster/index_replication.sh`
- `scripts/cluster/run_hcm_rmats.sh`
- `scripts/cluster/run_phase2.sh`
- `scripts/cluster/run_phase2_rest.sh`
- `scripts/cluster/torunrmatsmagnet.sh`

## Changed

**Scripts (7).** Scripts that changed since version 1.0. Among them are the figure scripts, which
received the final wording of titles and labels (the new `*_patch_*` scripts record each change).
The deposit holds each script as it is now:

- `scripts/171_build_deposit.py`
- `scripts/37_figure3_etiology.py`
- `scripts/38_figure4_replication.py`
- `scripts/39_figure2_discovery.py`
- `scripts/41_figure6_enrichment.py`
- `scripts/43_figure1_design.py`
- `scripts/90_build_f5.py`

**Figures (6).** Regenerated from the same inputs with the new wording; no plotted value changed.
The settings for each figure are in column 5 of `tables/verify_spec.tsv`; `206_regenerate_all_figures.sh` reads them from there.
Figure 5 in particular must be built with those settings, or it silently falls back to the 50 bp tables.

- `figures/F1_design_rl125.png`
- `figures/F2_discovery_rl125.png`
- `figures/F3_etiology_rl125.png`
- `figures/F4_replication_rl125.png`
- `figures/F6_enrichment_rl125.png`
- `figures/legend_check/f5_rl125.png`

## Not changed

Every table of version 1.0 is deposited unchanged.

A regeneration check on 15 December 2026 found the three LVEF tables reproduced to better than 1e-9 relative
difference, not bit for bit (floating-point differences after an update of the software environment); no P value
or FDR crossed a threshold. `environment.yml` in this version is the environment as it is now.

## Script numbering

Numbers absent from `scripts/`: 94, 153, 154, 191.
94, 153 and 154 are explained in the README. Any other absent number was not deposited or was never used.

## Still not deposited

Genotype calls, the per-pair kinship tables (main screen and extension), per-sample variant tables and
allele-specific counts. See README section 5.

## Added before publication

Three files were added to version 1.1 on the day it was made, before the Zenodo record was published. The tag v1.1
was moved to the commit that holds them; the archive on Zenodo is made from that commit.

- `tables/adapters.fa`: the adapter file named by all 720 per-sample trimming scripts of this project (158 sequences, md5 `bc8695df12649aa8dc45b784a3e4bddc`). Version 1.0 did not hold it.
- `scripts/cluster/209_pre_appeal_checks.sh`: read-only checks of Table S13 and of the adapter file.
- `scripts/210_add_adapter_to_v1_1.py`: the script that added these files.
