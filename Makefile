# NULISA pipeline driver.
#
#   make OUT=<results dir> check                 inputs present for every cohort in COHORTS?
#   make OUT=<results dir> -j4                   cohorts 01-04, then 05, 06 (both inputs), 06b
#   make OUT=<results dir> cohorts COHORTS="p118 p_ppmi"   01-04 for these cohorts only
#   make OUT=<new dir> compare BASELINE=<old dir>          compare every CSV between two runs
#   make OUT=<results dir> clean-stamps          forget what has run (results are kept)
#
# Each step writes a stamp under $(OUT)/.stamps once its script finishes without
# error, and a log under $(OUT)/logs. A step re-runs when its script, the config
# or an upstream step is newer than its stamp.

SHELL       := /bin/bash
.SHELLFLAGS := -o pipefail -c

ifndef OUT
$(error Set OUT to the results folder, e.g. make OUT=/mnt/output/proteomics/results/nulisa_v2_baseline)
endif

RSCRIPT ?= Rscript
CONFIG  := 00_config_v2.R

# Cohorts that `make cohorts` runs. Override on the command line.
COHORTS   ?= p111 p118 p121 p136 p143 p149
# Of those, the ones that also get a plate-covariate run (all get plate_none).
PLATE_ADJ ?= p111 p118 p136 p149

# Cohorts the meta steps read. These are hardcoded in the scripts, so they are
# fixed here too and built whatever COHORTS is set to.
#   05:  `cohorts` and `plate_rule` in 05_combine_da_results.R
#   06b: `cohorts` in 06b_interaction_v2.R
META_NONE := p111 p118 p121 p136 p143 p149
META_ADJ  := p111 p118 p136 p149
INTERACT  := p111 p118 p121 p136 p149

# Every cohort defined in the config. Rules exist for all of them; only the
# ones requested are run.
ALL_COHORTS := p111 p118 p121 p136 p143 p148 p149 p144 p146 p144_p146 p_ppmi p_ppmi_v10

STAMP := $(OUT)/.stamps
LOG   := $(OUT)/logs

plates = none $(if $(filter $(1),$(PLATE_ADJ)),covariate)

# run_r: $(1) cohort, $(2) plate correction, $(3) log name, $(4) script, $(5) extra env
run_r = mkdir -p $(STAMP) $(LOG) && echo ">> $(3)" && \
  PROJECT_DIR=$(OUT) COHORT=$(1) PLATE_CORRECTION=$(2) $(5) \
  $(RSCRIPT) $(4) > $(LOG)/$(3).log 2>&1 \
  || { echo "FAILED: $(3) - see $(LOG)/$(3).log"; exit 1; }

# Steps that run once per cohort (01, 02a and 02b do not depend on the plate model)
define COHORT_RULES
$(STAMP)/$(1).01: 01_load_filter_v2.R $(CONFIG)
	@$(call run_r,$(1),none,$(1).01,01_load_filter_v2.R)
	@touch $$@

$(STAMP)/$(1).02a: 02a_merge_v2.R $(CONFIG) $(STAMP)/$(1).01
	@$(call run_r,$(1),none,$(1).02a,02a_merge_v2.R)
	@touch $$@

$(STAMP)/$(1).02b: 02b_SC_drift_v2.R $(CONFIG)
	@$(call run_r,$(1),none,$(1).02b,02b_SC_drift_v2.R)
	@touch $$@
endef

# Steps that run once per cohort and plate model
define PLATE_RULES
$(STAMP)/$(1).03_$(2): 03_DA_v2.R R/da_functions.R $(CONFIG) $(STAMP)/$(1).02a $(STAMP)/$(1).02b
	@$(call run_r,$(1),$(2),$(1).03_$(2),03_DA_v2.R)
	@touch $$@

$(STAMP)/$(1).04_$(2): 04_QC_v2.R $(CONFIG) $(STAMP)/$(1).03_$(2)
	@$(call run_r,$(1),$(2),$(1).04_$(2),04_QC_v2.R)
	@touch $$@
endef

$(foreach c,$(ALL_COHORTS),$(eval $(call COHORT_RULES,$(c))))
$(foreach c,$(ALL_COHORTS),$(foreach p,none covariate,$(eval $(call PLATE_RULES,$(c),$(p)))))

COHORT_DONE := $(foreach c,$(COHORTS),$(foreach p,$(call plates,$(c)),$(STAMP)/$(c).04_$(p)))
META_DEPS   := $(foreach c,$(META_NONE),$(STAMP)/$(c).04_none) \
               $(foreach c,$(META_ADJ),$(STAMP)/$(c).04_covariate)

# Meta steps
$(STAMP)/05: 05_combine_da_results.R $(CONFIG) $(META_DEPS)
	@$(call run_r,,,05_combine,05_combine_da_results.R)
	@touch $@

$(STAMP)/06_%: 06_meta_v2.R $(CONFIG) $(STAMP)/05
	@$(call run_r,,,06_meta_$*,06_meta_v2.R,META_INPUT=$*)
	@touch $@

$(STAMP)/06b: 06b_interaction_v2.R $(CONFIG) $(foreach c,$(INTERACT),$(STAMP)/$(c).02a)
	@$(call run_r,,,06b_interaction,06b_interaction_v2.R)
	@touch $@

# Entry points
.DEFAULT_GOAL := all
.PHONY: all cohorts meta check compare clean-stamps

all: cohorts meta
cohorts: $(COHORT_DONE)
meta: $(STAMP)/06_plate_adj $(STAMP)/06_plate_none $(STAMP)/06b

check:
	@for c in $(COHORTS); do \
	  PROJECT_DIR=$(OUT) COHORT=$$c $(RSCRIPT) tools/check_inputs.R || exit 1; \
	done

compare:
ifndef BASELINE
	$(error Set BASELINE to the results folder to compare against)
endif
	@$(RSCRIPT) tools/compare_results.R "$(BASELINE)" "$(OUT)"

clean-stamps:
	rm -rf $(STAMP)
