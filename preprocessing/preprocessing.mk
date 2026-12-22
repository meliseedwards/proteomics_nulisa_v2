# preprocessing: per cohort, independent of the DA model.
#   01 load_filter -> 02 merge_metadata;  03 sc_drift (independent of both)
# Included by the root Makefile, which defines CONFIG, STAMP, run_r and the cohort lists.

PRE := preprocessing

define PREPROCESSING_RULES
.PHONY: inputs-$(1)
inputs-$(1):
	@PROJECT_DIR=$(OUT) COHORT=$(1) $(RSCRIPT) tools/check_inputs.R

$(STAMP)/$(1).load_filter: $(PRE)/01_load_filter.R $(CONFIG) | inputs-$(1)
	@$(call run_r,$(1),none,$(1).load_filter,$(PRE)/01_load_filter.R)
	@touch $$@

$(STAMP)/$(1).merge_metadata: $(PRE)/02_merge_metadata.R $(CONFIG) $(STAMP)/$(1).load_filter
	@$(call run_r,$(1),none,$(1).merge_metadata,$(PRE)/02_merge_metadata.R)
	@touch $$@

$(STAMP)/$(1).sc_drift: $(PRE)/03_sc_drift.R $(CONFIG) | inputs-$(1)
	@$(call run_r,$(1),none,$(1).sc_drift,$(PRE)/03_sc_drift.R)
	@touch $$@
endef

$(foreach c,$(ALL_COHORTS),$(eval $(call PREPROCESSING_RULES,$(c))))

PREPROCESSING_DONE := $(foreach c,$(COHORTS),$(STAMP)/$(c).merge_metadata $(STAMP)/$(c).sc_drift)
