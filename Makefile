# Pipeline driver. Run from the repo root; `make help` lists the commands.
#
#   make            run full workflow: scripts 01-04 per cohort; then 05, 06, and 06b
#   make help       print commands and settings
#
# Results are saved to PROJECT_DIR in 00_config_v2.R; set OUT=<dir> to override.
#
# Each step writes a stamp under $(OUT)/.stamps once its script finishes without
# error, and a log under $(OUT)/logs. A step re-runs when its script, the config
# or an upstream step is newer than its stamp. Before a cohort's first step runs,
# its input files are checked (tools/check_inputs.R).

SHELL       := /bin/bash
.SHELLFLAGS := -o pipefail -c

RSCRIPT ?= Rscript
CONFIG  := 00_config_v2.R

# Read settings from 00_config_v2.R by sourcing it (one R call), so make uses the
# values the scripts use. Printed as 4 words; cohort lists are comma-separated:
#   1 PROJECT_DIR  2 COHORT_LABELS (codes)  3 PLATE_ADJ_COHORTS  4 META_COHORTS (codes)
comma := ,
empty :=
space := $(empty) $(empty)
CONFIG_VALS := $(shell PROJECT_DIR= $(RSCRIPT) -e 'invisible(capture.output(source("$(CONFIG)"))); \
  codes <- function(x) paste(x, collapse = ","); \
  cat(PROJECT_DIR, codes(names(COHORT_LABELS)), codes(PLATE_ADJ_COHORTS), \
      codes(names(COHORT_LABELS)[COHORT_LABELS %in% META_COHORTS]))')
config_list = $(subst $(comma),$(space),$(word $(1),$(CONFIG_VALS)))
ifneq ($(words $(CONFIG_VALS)),4)
$(error Could not read settings from $(CONFIG); check that it runs: Rscript -e 'source("$(CONFIG)")')
endif

# Set results folder: PROJECT_DIR in the config, unless OUT=<dir> is given.
OUT ?= $(word 1,$(CONFIG_VALS))

# Steps run in parallel, up to JOBS at a time; JOBS=1 runs one step at a time.
# Limits: each R step uses about 1 core and about 1 GB of memory (03 on PPMI, the
# largest cohort: 0.8 GB peak). With the default cohorts at most about 12 steps
# are ever ready at once, so more than 12 gains nothing. On a smaller machine,
# keep JOBS at or below the number of cores and (memory in GB) / 2.
JOBS ?= 12
MAKEFLAGS += -j$(JOBS)

# Limit one BLAS thread per R process. OpenBLAS otherwise starts a thread per core in
# every process, and parallel steps then compete for the same cores.
export OPENBLAS_NUM_THREADS ?= 1

# Cohort lists come from the config (COHORT_LABELS, PLATE_ADJ_COHORTS, META_COHORTS),
# the same lists 05, 06 and 06b read.
# Cohorts for scripts 01-04 (default: every cohort 05 combines).
COHORTS ?= $(call config_list,2)

# Cohorts also run with a plate covariate (every cohort is run without one).
COHORTS_ADJ ?= $(call config_list,3)

# What the combined steps need, whatever COHORTS is set to:
#   05 reads every combined cohort without plate, and the plate-covariate ones with it
#   06b reads the meta-analysis cohorts' 02a output
META_NONE := $(call config_list,2)
META_ADJ  := $(filter $(call config_list,3),$(call config_list,2))
INTERACT  := $(call config_list,4)

# Every cohort defined in the config.
ALL_COHORTS := p111 p118 p121 p136 p143 p148 p149 p144 p146 p144_p146 p_ppmi p_ppmi_v10

# Define output paths for stamps and logs
STAMP := $(OUT)/.stamps
LOG   := $(OUT)/logs

plates = none $(if $(filter $(1),$(COHORTS_ADJ)),covariate)

# Define function for running R scripts
# run_r: $(1) cohort, $(2) plate correction, $(3) log name, $(4) script, $(5) extra env
run_r = mkdir -p $(STAMP) $(LOG) && echo ">> $(3)" && \
  PROJECT_DIR=$(OUT) COHORT=$(1) PLATE_CORRECTION=$(2) $(5) \
  $(RSCRIPT) $(4) > $(LOG)/$(3).log 2>&1 \
  || { echo "FAILED: $(3) - see $(LOG)/$(3).log"; exit 1; }

# Define workflow for steps that run once per cohort (01, 02a and 02b)
define COHORT_RULES
.PHONY: inputs-$(1)
inputs-$(1):
	@PROJECT_DIR=$(OUT) COHORT=$(1) $(RSCRIPT) tools/check_inputs.R

$(STAMP)/$(1).01: 01_load_filter_v2.R $(CONFIG) | inputs-$(1)
	@$(call run_r,$(1),none,$(1).01,01_load_filter_v2.R)
	@touch $$@

$(STAMP)/$(1).02a: 02a_merge_v2.R $(CONFIG) $(STAMP)/$(1).01
	@$(call run_r,$(1),none,$(1).02a,02a_merge_v2.R)
	@touch $$@

$(STAMP)/$(1).02b: 02b_SC_drift_v2.R $(CONFIG) | inputs-$(1)
	@$(call run_r,$(1),none,$(1).02b,02b_SC_drift_v2.R)
	@touch $$@
endef

# Define workflow for steps 3 and 4
define PLATE_RULES
$(STAMP)/$(1).03_$(2): 03_DA_v2.R R/da_functions.R $(CONFIG) $(STAMP)/$(1).02a $(STAMP)/$(1).02b
	@$(call run_r,$(1),$(2),$(1).03_$(2),03_DA_v2.R)
	@touch $$@

$(STAMP)/$(1).04_$(2): 04_QC_v2.R $(CONFIG) $(STAMP)/$(1).03_$(2)
	@$(call run_r,$(1),$(2),$(1).04_$(2),04_QC_v2.R)
	@touch $$@
endef

# Create rules for steps 01–04 for every cohort
$(foreach c,$(ALL_COHORTS),$(eval $(call COHORT_RULES,$(c))))
$(foreach c,$(ALL_COHORTS),$(foreach p,none covariate,$(eval $(call PLATE_RULES,$(c),$(p)))))

COHORT_DONE := $(foreach c,$(COHORTS),$(foreach p,$(call plates,$(c)),$(STAMP)/$(c).04_$(p)))
META_DEPS   := $(foreach c,$(META_NONE),$(STAMP)/$(c).04_none) \
               $(foreach c,$(META_ADJ),$(STAMP)/$(c).04_covariate)

# Create rules for steps 5-6b (meta-analysis)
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
.PHONY: all help

all: $(COHORT_DONE) $(STAMP)/06_plate_adj $(STAMP)/06_plate_none $(STAMP)/06b

help:
	@echo 'Usage (from the repo root):'
	@echo '  make            run full workflow: scripts 01-04 per cohort; then 05, 06, and 06b'
	@echo '  make help       this message'
	@echo ''
	@echo 'Settings (add to the command, e.g. make JOBS=2):'
	@echo '  OUT              results folder (now: $(OUT))'
	@echo '                   default is PROJECT_DIR in 00_config_v2.R'
	@echo '  JOBS             steps run at once (default $(JOBS))'
	@echo '  COHORTS          cohorts for 01-04 (default: $(COHORTS))'
	@echo '  COHORTS_ADJ      cohorts also run with a plate covariate (default: $(COHORTS_ADJ))'
	@echo ''
	@echo 'Only out-of-date steps run; stamps can be removed to re-run with `make`.'
	@echo '  Re-run everything:     rm -rf <OUT>/.stamps'
	@echo '  Re-run one step:       rm <OUT>/.stamps/<cohort>.<step>   (e.g. p118.03_covariate)'
	@echo ''
	@echo 'Results can be compared between two runs e.g. after refactoring'
	@echo '  Compare two runs:      Rscript tools/compare_results.R <old OUT> <new OUT>'
