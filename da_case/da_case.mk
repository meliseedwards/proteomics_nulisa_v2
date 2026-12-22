# da_case: PD vs Control differential abundance.
#   per cohort and plate model: 01 da -> 02 qc
#   across cohorts: 03 combine -> 04 meta (per model);  05 interaction
# Included by the root Makefile, which defines CONFIG, STAMP, run_r and the cohort lists.
# Uses the preprocessing stamps (merge_metadata, sc_drift) as inputs.

CASE := da_case

# What the combined steps need, whatever COHORTS is set to:
#   combine reads every combined cohort without plate, and the plate-covariate ones with it
#   interaction reads the meta-analysis cohorts' merged metadata
CASE_COMBINE_NONE := $(call config_list,2)
CASE_COMBINE_ADJ  := $(filter $(call config_list,3),$(call config_list,2))
CASE_INTERACT     := $(call config_list,4)

define CASE_RULES
$(STAMP)/$(1).da_$(2): $(CASE)/01_da.R R/da_functions.R $(CONFIG) $(STAMP)/$(1).merge_metadata $(STAMP)/$(1).sc_drift
	@$(call run_r,$(1),$(2),$(1).da_$(2),$(CASE)/01_da.R)
	@touch $$@

$(STAMP)/$(1).qc_$(2): $(CASE)/02_qc.R $(CONFIG) $(STAMP)/$(1).da_$(2)
	@$(call run_r,$(1),$(2),$(1).qc_$(2),$(CASE)/02_qc.R)
	@touch $$@
endef

$(foreach c,$(ALL_COHORTS),$(foreach p,none covariate,$(eval $(call CASE_RULES,$(c),$(p)))))

CASE_COHORT_DONE := $(foreach c,$(COHORTS),$(foreach p,$(call plates,$(c)),$(STAMP)/$(c).qc_$(p)))
CASE_COMBINE_DEPS := $(foreach c,$(CASE_COMBINE_NONE),$(STAMP)/$(c).qc_none) \
                     $(foreach c,$(CASE_COMBINE_ADJ),$(STAMP)/$(c).qc_covariate)

$(STAMP)/combine: $(CASE)/03_combine.R $(CONFIG) $(CASE_COMBINE_DEPS)
	@$(call run_r,,,combine,$(CASE)/03_combine.R)
	@touch $@

$(STAMP)/meta_%: $(CASE)/04_meta.R $(CONFIG) $(STAMP)/combine
	@$(call run_r,,,meta_$*,$(CASE)/04_meta.R,META_INPUT=$*)
	@touch $@

$(STAMP)/interaction: $(CASE)/05_interaction.R $(CONFIG) $(foreach c,$(CASE_INTERACT),$(STAMP)/$(c).merge_metadata)
	@$(call run_r,,,interaction,$(CASE)/05_interaction.R)
	@touch $@

CASE_DONE := $(CASE_COHORT_DONE) $(STAMP)/meta_plate_adj $(STAMP)/meta_plate_none $(STAMP)/interaction
