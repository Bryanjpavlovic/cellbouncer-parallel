SHELL = bash
COMP = g++
CCOMP = gcc
PREFIX ?= /usr/local
SOURCE_REVISION ?= $(shell git rev-parse --short HEAD 2>/dev/null || echo archive)

# Cluster HTSlib installation. Override these variables for another system.
HTSLIB_PREFIX ?= /nvme/software/packages/htslib/1.20
HTSLIB_INCLUDE ?= $(HTSLIB_PREFIX)/include
HTSLIB_LIB ?= $(HTSLIB_PREFIX)/lib
HTSLIB_RPATH_FLAG = -Wl,-rpath,$(HTSLIB_LIB)

# One build is deployed across Zen3 and Zen4 cluster nodes.
CPU_ARCH ?= znver3
CPU_TUNE ?= znver3
ARCHFLAGS ?= -march=$(CPU_ARCH) -mtune=$(CPU_TUNE)
# LTO shares make's jobserver through the + prefixed link recipes below.
PANEL_RUNTIME_FLAGS ?= -flto=auto -fno-semantic-interposition

BC_LENX2 = 32
KX2 = 16
NBITS ?= 2048
MAX_SITES ?= 2000
MAKE = make
PROJROOT = $(shell pwd)

CXXFLAGS_STD = -std=c++11 -fPIC -D_REENTRANT -DBC_LENX2=$(BC_LENX2) -DKX2=$(KX2)
CXXFLAGS_PARALLEL = -std=c++11 -fPIC -D_REENTRANT -DBC_LENX2=$(BC_LENX2) -DKX2=$(KX2) -DNBITS=$(NBITS) \
                    -DCELLBOUNCER_SOURCE_REVISION=\"$(SOURCE_REVISION)\" \
                    -O3 $(ARCHFLAGS) -fopenmp
CXXFLAGS_TET = -std=c++11 -fPIC -D_REENTRANT -DBC_LENX2=$(BC_LENX2) -DKX2=$(KX2) -DNBITS=$(NBITS) \
               -O3 $(ARCHFLAGS) -fopenmp
CXXFLAGS_CACHE = -std=c++17 -fPIC -D_REENTRANT -O3 $(ARCHFLAGS) -Wall -Wextra -pedantic
CXXFLAGS_MT = -std=c++17 -fPIC -D_REENTRANT -DCELLBOUNCER_SOURCE_REVISION=\"$(SOURCE_REVISION)\" -O3 $(ARCHFLAGS) -Wall -Wextra -pedantic
CXXFLAGS_SCRUB = -std=c++11 -fPIC -D_REENTRANT -O3 $(ARCHFLAGS) -Wall -Wextra
CFLAGS = -fPIC -DBC_LENX2=$(BC_LENX2) -DKX2=$(KX2) -O3 $(ARCHFLAGS)

# Refactored sources include the unified headers directly.
CXXIFLAGS = -I$(HTSLIB_INCLUDE) -I$(PREFIX)/include -Iinclude -Isrc
CIFLAGS = -I$(HTSLIB_INCLUDE) -I$(PREFIX)/include -Iinclude
LFLAGS = -L$(HTSLIB_LIB) $(HTSLIB_RPATH_FLAG) -L$(PREFIX)/lib -Llib
LFLAGS_PARALLEL = -L$(HTSLIB_LIB) $(HTSLIB_RPATH_FLAG) -L$(PREFIX)/lib -Llib -fopenmp -flto=auto
LFLAGS_TET = -L$(HTSLIB_LIB) $(HTSLIB_RPATH_FLAG) -L$(PREFIX)/lib -Llib -fopenmp

ifeq ($(findstring cellbouncer,${CONDA_PREFIX}),cellbouncer)
    CXXIFLAGS += -I${CONDA_PREFIX}/include
    CIFLAGS += -I${CONDA_PREFIX}/include
    LFLAGS += -L${CONDA_PREFIX}/lib
    LFLAGS_PARALLEL += -L${CONDA_PREFIX}/lib
    LFLAGS_TET += -L${CONDA_PREFIX}/lib
endif

DEPS = lib/libmixturedist.a lib/libhtswrapper.a lib/liboptimml.a
DEPS2 = -lz -lhts -lpthread
DEPS2_PARALLEL = -lz -lhts -lpthread -lrt
DEPS_CACHE = -lhts -lz -lpthread
DEPS_MT = -lhts -lz -lpthread
DEPS_SCRUB = -lhts -lz -lpthread
BUILD_DIR_STAMP = build/.directory_ready
HTSWRAPPER_HEADER_STAMP = include/htswrapper/.headers_installed

# optimML is patched only in a private build copy. The vendored source remains
# unchanged, and the patch is rebuilt when this Makefile changes.
OPTIMML_PATCH_DIR = build/optimML_cellbouncer
OPTIMML_PATCH_STAMP = $(OPTIMML_PATCH_DIR)/.cellbouncer_patch_v7_weighted_score
OPTIMML_SOURCE_FILES = $(shell find dependencies/optimML -type f \
    -not -path '*/build/*' -not -path '*/lib/*' 2>/dev/null)

# Executables installed for orchestrated production stages.
ORCHESTRATOR_BINS = demux_parallel atac_fragment_evidence atac_ambient_model vcf_loader_daemon tet_ambient_profile \
                    tet_contam_estimate legacy2c_contam_estimate \
                    tetra_score_calls tetra_refine mt_identity_score \
                    bam_window_coverage downsample_vcf_parallel atac_rna_cb_split atac_bam_verify
AUX_ROOT_BINS = demux_mt demux_species demux_tags doublet_dragon bulkprops \
                bam_ram_host_daemon genotype_scrub_bam snps_per_read
# Include retired tools now owned by tet-mito or align_pipelines.
DEPRECATED_BINS = demux_vcf quant_contam quant3_contam quant3_contam_ap \
                  quant3_contam_empty_drops downsample_vcf \
                  mt_fusion_ratio mt_molecule_extract libmt_nuclear_bridge.so \
                  atac_fq_preprocess split_read_files
UTIL_BINS = utils/refine_vcf utils/bam_indiv_rg utils/bam_split_bcs \
            utils/bam_cb_cache_extract utils/combine_species_counts \
            utils/composite_bam2counts \
            utils/nuclear_panel_distinguishability

# Preserve the unrelated FASTK utility when the full upstream source subtree is
# present in the real checkout. The lean source bundle does not carry FASTK, so
# this target is selected only where it was already available.
ifneq ($(and $(wildcard src/FASTK/libfastk.c),$(wildcard src/FASTK/libfastk.h)),)
UTIL_BINS += utils/get_unique_kmers
endif

# Explicit inventories preserve sibling imports without exposing modules as commands.
RUNTIME_COMMANDS = $(addprefix scripts/, \
    ambient_fit_receipt.py analyze_unexpected_component_nn.py atac_ambient.py \
    atac_joint_pileup.py atac_mate_inputs.py atac_posthoc.py \
    atac_refresh.py atac_secondary_input.py build_interindividual_union.py \
    controlled_ambient_evidence.py droplet_cohort.py droplet_evidence.py \
    final_identity_assessment.py four_arm_evidence.py geometry_gated_contam_estimate.py \
    hybrid_posthoc_reconcile.py identity_candidate_axis_aggregate.py identity_job_contracts.py \
    identity_occupancy_audit.py identity_reconciliation.py identity_replay_only.py \
    identity_tail_receipts.py identity_targeted_donor_scores.py joint_atac_rna.py \
    legacy_orchestrator.py orchestrate_atac_rna_cb_split.py orchestrate_doublet.py \
    orchestrate_joint_atac_rna.py orchestrate_tetraploid.py orchestrate_tetraploid_swap.py \
    orchestrate_vcf_panel_build.py prepare_scenicplus_rna.py refresh_identity_ploidy.py \
    run_ploidy_nn_inference.py run_tetra_refine_for_library.py selection_audit_compare.py \
    swap_audit_aggregate.py swap_audit_prepare.py swap_audit_summarize.py \
    tet_ambient_identifiability_preflight.py tetra_fusebox_metadata.py validate_identity_reconciliation.py)

RUNTIME_MODULES = $(addprefix scripts/, \
    atac_binary_provenance.py droplet_evidence_background.py droplet_evidence_scores.py \
    droplet_inputs.py droplet_rna.py evidence_files.py \
    identity_assay_evidence.py identity_chain_timing.py identity_copy_controls.py \
    identity_direct_comparison.py identity_file_checks.py identity_initial_mt.py \
    identity_initial_rules.py identity_measured_endpoint.py identity_parent_import.py \
    identity_parent_measurements.py identity_parent_scores.py identity_plan_inputs.py \
    identity_plan_preview.py identity_ploidy_candidates.py identity_reconciliation_common.py \
    identity_release_receipts.py identity_release_replay.py identity_replay_comparisons.py \
    identity_replay_context.py identity_replay_pipeline.py identity_replay_proposals.py \
    identity_saved_sources.py identity_session_tasks.py identity_submission.py \
    identity_targeted_requests.py identity_workload.py mt_pairwise_contract.py \
    occupancy_cassette_support.py occupancy_culture_composition.py occupancy_culture_source.py \
    occupancy_cultures.py occupancy_diploid_origin.py occupancy_empirical.py \
    occupancy_origin_cohort.py occupancy_origin_evidence.py occupancy_population.py \
    occupancy_reconcile_io.py orchestrator_full_inputs.py orchestrator_jobs.py \
    orchestrator_workers.py pipeline_figures.py ploidy_nn_input.py \
    ploidy_refresh_assessment.py ploidy_refresh_coverage.py reconcile_run_reuse.py \
    run_parameters.py swap_audit_lib.py)

EXPERIMENT_COMMANDS = $(addprefix scripts/, \
    joint_doublet_no_rescore.py joint_doublet_validation.py)

EXPERIMENT_MODULES = $(addprefix scripts/, \
    joint_doublet_runtime.py)

RUNTIME_PARAMETERS = Run_Parameters/tetraploid_defaults.json Run_Parameters/legacy_workflow_defaults.json
EXPERIMENT_PARAMETERS = Run_Parameters/joint_doublet_experiment.json
RUNTIME_SCRIPTS = $(RUNTIME_COMMANDS) $(RUNTIME_MODULES) $(EXPERIMENT_COMMANDS) $(EXPERIMENT_MODULES)

all: dependencies orchestrator_tools auxiliary_tools utilities

ORCHESTRATOR_LIBS =

# Track executable timestamps at their actual build destination.
BIN_TARGETS = $(addprefix bin/,$(ORCHESTRATOR_BINS) $(AUX_ROOT_BINS)) \
              $(patsubst utils/%,bin/%,$(UTIL_BINS))

$(ORCHESTRATOR_BINS) $(AUX_ROOT_BINS): %: bin/%
$(sort $(UTIL_BINS) utils/get_unique_kmers): utils/%: bin/%

$(sort $(BIN_TARGETS) bin/get_unique_kmers bin/test_ambient_math): | bin

bin:
	mkdir -p $@

orchestrator_tools: $(ORCHESTRATOR_BINS) $(ORCHESTRATOR_LIBS)

bin/atac_fragment_evidence: src/atac_fragment_evidence.cpp src/atac_template.hpp
	$(COMP) -O3 -std=c++17 $(ARCHFLAGS) -I$(HTSLIB_INCLUDE) $< -o $@ \
	    -L$(HTSLIB_LIB) $(HTSLIB_RPATH_FLAG) -lhts -lz -lpthread

bin/atac_rna_cb_split: src/atac_rna_cb_split.cpp src/split_checkpoint.hpp src/atac_template.hpp
	$(COMP) -std=c++17 -O3 -DNDEBUG $(ARCHFLAGS) -Wall -Wextra -pthread $(CXXIFLAGS) \
	    $< -o $@ $(LFLAGS) -lhts -lz

bin/atac_bam_verify: src/atac_bam_verify.cpp src/atac_bam_digest.hpp src/atac_template.hpp
	$(COMP) -std=c++17 -O3 $(ARCHFLAGS) $(CXXIFLAGS) $< -o $@ $(LFLAGS) -lhts -lz -pthread

bin/atac_ambient_model: src/atac_ambient_model.cpp src/ambient_selected_profile.h src/identity_file_sha256.h
	$(COMP) -O3 -std=c++11 $(ARCHFLAGS) -fopenmp $< -o $@

.PHONY: test_atac_cell_memory
test_atac_cell_memory: bin/atac_ambient_model
	python3 -B tests/test_atac_fit_cell_memory.py ./bin/atac_ambient_model --deep

auxiliary_tools: $(AUX_ROOT_BINS)
utilities: $(UTIL_BINS)
dependencies: $(DEPS)

source_inventory:
	@echo "Unified implementation modules:"; \
	for f in src/io.cpp src/vcf_hts.cpp src/genotype_llr.cpp src/ambient_rna_three_ap.cpp; do \
	    if [ -s "$$f" ]; then echo "  PRESENT $$f"; else echo "  MISSING $$f"; fi; \
	done; \
	echo; echo "Orchestrator executables:"; \
	for f in $(ORCHESTRATOR_BINS); do echo "  $$f"; done

print_flags:
	@echo "HTSLIB_PREFIX=$(HTSLIB_PREFIX)"
	@echo "CPU_ARCH=$(CPU_ARCH)"
	@echo "CPU_TUNE=$(CPU_TUNE)"
	@echo "ARCHFLAGS=$(ARCHFLAGS)"
	@echo "PANEL_RUNTIME_FLAGS=$(PANEL_RUNTIME_FLAGS)"
	@echo "SOURCE_REVISION=$(SOURCE_REVISION)"
	@echo "CXXFLAGS_PARALLEL=$(CXXFLAGS_PARALLEL)"
	@echo "CXXFLAGS_TET=$(CXXFLAGS_TET)"

check_required_ambient_source:
	@if [ ! -s src/ambient_rna_three_ap.cpp ]; then \
	    echo "ERROR: src/ambient_rna_three_ap.cpp is missing." >&2; \
	    exit 2; \
	fi

# -----------------------------------------------------------------------------
# Orchestrator-facing executables
# -----------------------------------------------------------------------------

bin/demux_parallel: src/demux_parallel.cpp src/atac_template.hpp src/io.h src/vcf_hts.h src/genotype_llr.h \
    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
    $(DEPS) $(HTSWRAPPER_HEADER_STAMP)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g \
	    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
	    src/demux_parallel.cpp -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

bin/vcf_loader_daemon: src/vcf_loader_daemon.cpp src/vcf_hts.h \
    build/common_parallel.o build/vcf_hts.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g \
	    build/common_parallel.o build/vcf_hts.o src/vcf_loader_daemon.cpp \
	    -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

build/ambient_rna_three_ap_tet.o: src/ambient_rna_three_ap.cpp \
    src/ambient_rna_three_ap.h src/genotype_llr.h src/common.h $(DEPS) \
    $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP) check_required_ambient_source
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_TET) -g \
	    src/ambient_rna_three_ap.cpp -c -o $@

bin/tet_ambient_profile: src/tet_ambient_profile.cpp src/ambient_rna_three_ap.h src/io.h \
    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
    build/ambient_rna_three_ap_tet.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g \
	    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
	    build/ambient_rna_three_ap_tet.o src/tet_ambient_profile.cpp \
	    -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

bin/tet_contam_estimate: src/tet_contam_estimate.cpp src/identity_file_sha256.h src/identity_capture_keys.h src/ambient_rna_three_ap.h src/ambient_selected_profile.h \
    src/ambient_rna_gex.h src/io.h build/common_parallel.o build/io_parallel.o \
    build/vcf_hts.o build/genotype_llr.o build/ambient_rna_three_ap_tet.o \
    build/ambient_rna_gex.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g \
	    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
	    build/ambient_rna_three_ap_tet.o build/ambient_rna_gex.o \
	    src/tet_contam_estimate.cpp -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

build/legacy2c_model.o: src/legacy2c_model.cpp src/legacy2c_model.h \
    src/genotype_llr.h src/common.h $(DEPS) $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g src/legacy2c_model.cpp -c -o $@

bin/legacy2c_contam_estimate: src/legacy2c_contam_estimate.cpp src/legacy2c_model.h src/io.h \
    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
    build/legacy2c_model.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g \
	    build/common_parallel.o build/io_parallel.o build/vcf_hts.o build/genotype_llr.o \
	    build/legacy2c_model.o src/legacy2c_contam_estimate.cpp \
	    -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

bin/tetra_refine: src/tetra_refine.cpp lib/libhtswrapper.a $(HTSWRAPPER_HEADER_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) -O3 src/tetra_refine.cpp \
	    -o $@ $(LFLAGS) lib/libhtswrapper.a -lz

bin/tetra_score_calls: src/tetra_score_calls.cpp src/identity_file_sha256.h src/identity_capture_keys.h src/final_call_axis.h \
    src/final_call_dictionary.h src/final_call_evidence.h \
    src/joint_doublet_bounded.h src/ambient_selected_profile.h \
    lib/libhtswrapper.a $(HTSWRAPPER_HEADER_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_TET) -g src/tetra_score_calls.cpp \
	    -o $@ $(LFLAGS_TET) lib/libhtswrapper.a -lz

bin/bam_window_coverage: src/bam_window_coverage.cpp src/atac_template.hpp
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_MT) $(PANEL_RUNTIME_FLAGS) src/bam_window_coverage.cpp \
	    -o $@ $(LFLAGS) $(DEPS_MT)

bin/downsample_vcf_parallel: src/downsample_vcf_parallel.cpp \
    src/downsample_vcf_parallel.h build/common_parallel.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g build/common_parallel.o \
	    src/downsample_vcf_parallel.cpp -o $@ \
	    $(PANEL_RUNTIME_FLAGS) $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

# -----------------------------------------------------------------------------
# Build-target compatibility for the existing compcb shell function
# -----------------------------------------------------------------------------
# The retired quant3 source files and executables are intentionally gone.  These
# names remain as phony make targets only because the established compcb command
# invokes them explicitly after `make all`.  They build the production
# replacements without recreating or installing deprecated quant3 binaries.
quant3_contam: tet_contam_estimate
	@echo "quant3_contam compatibility target satisfied by tet_contam_estimate"

quant3_contam_ap: tet_contam_estimate
	@echo "quant3_contam_ap compatibility target satisfied by tet_contam_estimate"

quant3_contam_empty_drops: tet_ambient_profile
	@echo "quant3_contam_empty_drops compatibility target satisfied by tet_ambient_profile"

# -----------------------------------------------------------------------------
# Retained auxiliary tools, all linked through the unified modules where relevant
# -----------------------------------------------------------------------------

bin/demux_mt: src/demux_mt.cpp src/genotype_llr.h build/common_parallel.o \
    build/vcf_hts.o build/genotype_llr.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -D MAX_SITES=$(MAX_SITES) \
	    build/common_parallel.o build/vcf_hts.o build/genotype_llr.o src/demux_mt.cpp \
	    -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

bin/demux_species: src/demux_species.cpp build/common.o build/demux_species_io.o \
    build/species_kmers.o build/reads_demux.o $(DEPS)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) -O3 -g build/common.o \
	    build/demux_species_io.o build/species_kmers.o build/reads_demux.o \
	    src/demux_species.cpp $(LFLAGS) $(DEPS) -pthread -o $@ $(DEPS2)

bin/demux_tags: src/demux_tags.cpp build/common.o $(DEPS)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) build/common.o src/demux_tags.cpp \
	    $(LFLAGS) $(DEPS) -D PROJ_ROOT=$(PROJROOT) -o $@ $(DEPS2)

bin/doublet_dragon: src/doublet_dragon.cpp build/common.o $(DEPS)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) build/common.o src/doublet_dragon.cpp \
	    $(LFLAGS) $(DEPS) -o $@ $(DEPS2)

bin/bulkprops: src/bulkprops.cpp src/vcf_hts.h src/io.h build/common_parallel.o \
    build/io_parallel.o build/vcf_hts.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) build/common_parallel.o \
	    build/io_parallel.o build/vcf_hts.o src/bulkprops.cpp \
	    -o $@ $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

bin/bam_ram_host_daemon: src/bam_ram_host_daemon.cpp
	$(COMP) -std=c++11 -O3 $(ARCHFLAGS) src/bam_ram_host_daemon.cpp -o $@ -lpthread

build/genotype_scrub_bam.o: src/genotype_scrub_bam.cpp Makefile | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_SCRUB) -c src/genotype_scrub_bam.cpp -o $@

bin/genotype_scrub_bam: build/genotype_scrub_bam.o
	$(COMP) $< -o $@ $(LFLAGS) $(DEPS_SCRUB)

bin/snps_per_read: src/snps_per_read.cpp $(HTSWRAPPER_HEADER_STAMP) | lib/libhtswrapper.a
	$(COMP) $(CXXIFLAGS) -std=c++17 -fPIC -D_REENTRANT -O3 $(ARCHFLAGS) \
	    -fopenmp -Wall -Wextra src/snps_per_read.cpp -o $@ \
	    $(LFLAGS) -lhts -lz -lpthread

bin/mt_identity_score: src/mt_identity_score.cpp src/mt_evidence.cpp src/mt_evidence.h src/identity_capture_keys.h src/identity_file_sha256.h
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_MT) src/mt_identity_score.cpp src/mt_evidence.cpp \
	    -o $@ $(LFLAGS) $(DEPS_MT)

# -----------------------------------------------------------------------------
# Utilities
# -----------------------------------------------------------------------------

bin/nuclear_panel_distinguishability: src/nuclear_panel_distinguishability.cpp
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_MT) src/nuclear_panel_distinguishability.cpp \
	    -o $@ $(LFLAGS) $(DEPS_MT)

bin/refine_vcf: src/refine_vcf.cpp src/refine_vcf.h src/vcf_hts.h \
    build/common_parallel.o build/vcf_hts.o $(DEPS)
	+$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) -g build/common_parallel.o \
	    build/vcf_hts.o src/refine_vcf.cpp -o $@ \
	    $(LFLAGS_PARALLEL) $(DEPS) $(DEPS2_PARALLEL)

bin/get_unique_kmers: src/get_unique_kmers.c src/FASTK/libfastk.c \
    src/FASTK/libfastk.h build/libfastk.o
	$(CCOMP) $(CIFLAGS) $(CFLAGS) build/libfastk.o src/get_unique_kmers.c \
	    -o $@ $(LFLAGS) -lz

bin/bam_indiv_rg: src/bam_indiv_rg.cpp build/common.o $(DEPS)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) build/common.o src/bam_indiv_rg.cpp \
	    $(LFLAGS) $(DEPS) -o $@ $(DEPS2)

bin/bam_split_bcs: src/bam_split_bcs.cpp build/common.o $(DEPS)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) build/common.o src/bam_split_bcs.cpp \
	    $(LFLAGS) $(DEPS) -o $@ $(DEPS2)

bin/bam_cb_cache_extract: src/bam_cb_cache_extract.cpp
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_CACHE) src/bam_cb_cache_extract.cpp \
	    -o $@ $(LFLAGS) $(DEPS_CACHE)

bin/combine_species_counts: src/combine_species_counts.cpp build/common.o $(DEPS)
	$(COMP) $(CXXFLAGS_STD) $(CXXIFLAGS) build/common.o \
	    src/combine_species_counts.cpp $(LFLAGS) $(DEPS) -o $@ $(DEPS2)

bin/composite_bam2counts: src/composite_bam2counts.cpp $(DEPS) $(HTSWRAPPER_HEADER_STAMP)
	$(COMP) $(CXXFLAGS_STD) $(CXXIFLAGS) src/composite_bam2counts.cpp \
	    $(LFLAGS) $(DEPS) -o $@ $(DEPS2)

# -----------------------------------------------------------------------------
# Shared object modules
# -----------------------------------------------------------------------------

$(BUILD_DIR_STAMP):
	mkdir -p build
	touch $@

build/common.o: src/common.cpp src/common.h $(DEPS) $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) src/common.cpp -c -o $@

build/common_parallel.o: src/common.cpp src/common.h $(DEPS) \
    $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) src/common.cpp -c -o $@

build/io_parallel.o: src/io.cpp src/io.h src/common.h \
    $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) src/io.cpp -c -o $@

build/vcf_hts.o: src/vcf_hts.cpp src/vcf_hts.h src/common.h \
    lib/libhtswrapper.a $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) src/vcf_hts.cpp -c -o $@

build/genotype_llr.o: src/genotype_llr.cpp src/genotype_llr.h src/vcf_hts.h \
    src/common.h $(DEPS) $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_PARALLEL) src/genotype_llr.cpp -c -o $@

build/ambient_rna_gex.o: src/ambient_rna_gex.cpp src/ambient_rna_gex.h \
    src/common.h $(DEPS) $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) src/ambient_rna_gex.cpp -c -o $@

build/species_kmers.o: src/species_kmers.cpp src/species_kmers.h src/common.h \
    $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) -O3 -g src/species_kmers.cpp -c -o $@

build/reads_demux.o: src/reads_demux.cpp src/reads_demux.h src/common.h \
    lib/libhtswrapper.a $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) -O3 -g src/reads_demux.cpp -c -o $@

build/demux_species_io.o: src/demux_species_io.cpp src/demux_species_io.h \
    src/common.h lib/libhtswrapper.a $(HTSWRAPPER_HEADER_STAMP) | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_STD) -g src/demux_species_io.cpp -c -o $@

build/libfastk.o: src/FASTK/libfastk.c src/FASTK/libfastk.h | $(BUILD_DIR_STAMP)
	$(CCOMP) $(CIFLAGS) $(CFLAGS) src/FASTK/libfastk.c -c -o $@

# -----------------------------------------------------------------------------
# Dependencies
# -----------------------------------------------------------------------------

lib/libhtswrapper.a:
	mkdir -p dependencies/htswrapper/build dependencies/htswrapper/lib bin/htswrapper
	cd dependencies/htswrapper && \
	    sed -E 's@\<(hash_bc|unhash_bc|khashtable_test|kmsuftree_test)([[:space:]:]|$$)@$(abspath bin/htswrapper)/\1\2@g' Makefile | \
	    $(MAKE) -f - PREFIX=../.. BC_LENX2=$(BC_LENX2) KX2=$(KX2)
	cd dependencies/htswrapper && $(MAKE) install PREFIX=../..

$(HTSWRAPPER_HEADER_STAMP): lib/libhtswrapper.a
	mkdir -p include/htswrapper
	cd dependencies/htswrapper && $(MAKE) install PREFIX=../..
	test -s include/htswrapper/bc.h
	test -s include/htswrapper/bam.h
	test -s include/htswrapper/gzreader.h
	test -s include/htswrapper/robin_hood/robin_hood.h
	touch $@

lib/libmixturedist.a:
	mkdir -p dependencies/mixtureDist/build dependencies/mixtureDist/lib
	cd dependencies/mixtureDist && $(MAKE) PREFIX=../..
	cd dependencies/mixtureDist && $(MAKE) install PREFIX=../..

$(OPTIMML_PATCH_STAMP): $(OPTIMML_SOURCE_FILES) Makefile build_support/repair_optimml_scalar.py
	rm -rf $(OPTIMML_PATCH_DIR)
	mkdir -p build
	cp -a dependencies/optimML $(OPTIMML_PATCH_DIR)
	rm -rf $(OPTIMML_PATCH_DIR)/build $(OPTIMML_PATCH_DIR)/lib
	mkdir -p $(OPTIMML_PATCH_DIR)/build $(OPTIMML_PATCH_DIR)/lib
	sed -i \
	    -e 's/assert(-dot(g, p)<0);/if (-dot(g, p) >= 0) throw 1;/' \
	    -e 's/assert(-dot(g, p) < 0);/if (-dot(g, p) >= 0) throw 1;/' \
	    -e 's/assert(std::isfinite(alpha));/if (!std::isfinite(alpha)) throw 2;/' \
	    $(OPTIMML_PATCH_DIR)/src/stlbfgs/stlbfgs.cpp
	sed -i \
	    -e 's|mixcompsum_f += mixcompfracs_sparse\[i\]\[k\] / (exp(-x\[k\]) + 1);|mixcompsum_f += mixcompfracs_sparse[i][k] / (exp(-x[n_param - nmixcomp + k]) + 1);|' \
	    -e 's|mixcompsum_f += mixcompfracs\[i\]\[k\] / (exp(-x\[k\]) + 1);|mixcompsum_f += mixcompfracs[i][k] / (exp(-x[n_param - nmixcomp + k]) + 1);|' \
	    $(OPTIMML_PATCH_DIR)/src/multivar_ml.cpp
	# STLBFGS interprets ftol as a relative objective tolerance. Change only the
	# multivar_ml_solver default; explicit caller set_delta() values still win.
	sed -i \
	    -e '/multivar_ml_solver::multivar_ml_solver(){/a\        delta_thresh = 1e-6;' \
	    -e '/init(params_init, ll, dll);/a\        delta_thresh = 1e-6;' \
	    $(OPTIMML_PATCH_DIR)/src/multivar_ml.cpp
	sed -i \
	    -e 's|mixcompsum_f += mixcompfracs_sparse\[jid\]\[k\] / (exp(-x\[k\]) + 1);|mixcompsum_f += mixcompfracs_sparse[jid][k] / (exp(-x[n_param - nmixcomp + k]) + 1);|' \
	    $(OPTIMML_PATCH_DIR)/src/multivar.cpp
	# eval_ll_x(i) already returns w_i * ll_i. Rank restarts on the
	# same objective as the gradient, without weighting that score again.
	sed -i '/double multivar::eval_ll_all()/,/^    }/ { /if (this->weights.size() > 0){/,+2d; }' $(OPTIMML_PATCH_DIR)/src/multivar.cpp
	grep -Fq 'if (-dot(g, p) >= 0) throw 1;' $(OPTIMML_PATCH_DIR)/src/stlbfgs/stlbfgs.cpp
	grep -Fq 'if (!std::isfinite(alpha)) throw 2;' $(OPTIMML_PATCH_DIR)/src/stlbfgs/stlbfgs.cpp
	grep -Fq 'mixcompsum_f += mixcompfracs_sparse[i][k] / (exp(-x[n_param - nmixcomp + k]) + 1);' $(OPTIMML_PATCH_DIR)/src/multivar_ml.cpp
	grep -Fq 'mixcompsum_f += mixcompfracs[i][k] / (exp(-x[n_param - nmixcomp + k]) + 1);' $(OPTIMML_PATCH_DIR)/src/multivar_ml.cpp
	test "$$(grep -Fc 'delta_thresh = 1e-6;' $(OPTIMML_PATCH_DIR)/src/multivar_ml.cpp)" -eq 2
	grep -Fq 'mixcompsum_f += mixcompfracs_sparse[jid][k] / (exp(-x[n_param - nmixcomp + k]) + 1);' $(OPTIMML_PATCH_DIR)/src/multivar.cpp
	python3 build_support/repair_optimml_scalar.py $(OPTIMML_PATCH_DIR)
	touch $@

lib/liboptimml.a: $(OPTIMML_PATCH_STAMP)
	mkdir -p lib include/optimML
	$(MAKE) -C $(OPTIMML_PATCH_DIR) PREFIX=$(abspath .)
	$(MAKE) -C $(OPTIMML_PATCH_DIR) install PREFIX=$(abspath .)
	test -s $@

# -----------------------------------------------------------------------------
# Ambient mathematical tests
# -----------------------------------------------------------------------------

include/htswrapper/robin_hood/robin_hood.h: dependencies/htswrapper/src/robin_hood/robin_hood.h
	mkdir -p include/htswrapper/robin_hood
	cp $< $@

include/htswrapper/bc.h: dependencies/htswrapper/src/bc.h include/htswrapper/robin_hood/robin_hood.h
	mkdir -p include/htswrapper
	cp $< $@

build/ambient_rna_three_ap_test.o: check_required_ambient_source \
    src/ambient_rna_three_ap.h src/common.h lib/liboptimml.a lib/libmixturedist.a \
    include/htswrapper/bc.h include/htswrapper/robin_hood/robin_hood.h | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_TET) -ffunction-sections -fdata-sections \
	    src/ambient_rna_three_ap.cpp -c -o $@

build/test_ambient_support.o: src/test_ambient_support.cpp | $(BUILD_DIR_STAMP)
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_TET) -ffunction-sections -fdata-sections \
	    src/test_ambient_support.cpp -c -o $@

bin/test_ambient_math: src/test_ambient_gradients.cpp build/ambient_rna_three_ap_test.o \
    build/test_ambient_support.o lib/liboptimml.a lib/libmixturedist.a
	$(COMP) $(CXXIFLAGS) $(CXXFLAGS_TET) -ffunction-sections -fdata-sections \
	    src/test_ambient_gradients.cpp build/ambient_rna_three_ap_test.o \
	    build/test_ambient_support.o -o $@ $(LFLAGS_TET) -Wl,--gc-sections \
	    lib/liboptimml.a lib/libmixturedist.a -lz -lpthread

test_ambient_math: bin/test_ambient_math
	./bin/test_ambient_math

# -----------------------------------------------------------------------------
# Clean and install
# -----------------------------------------------------------------------------

clean: clean_build clean_binaries

clean_build:
	rm -f build/*.o

clean_binaries:
	rm -f $(BIN_TARGETS) $(addprefix bin/,$(DEPRECATED_BINS)) bin/get_unique_kmers bin/test_ambient_math bin/atac_ambient_model.compat.json
	rm -f bin/htswrapper/hash_bc bin/htswrapper/unhash_bc bin/htswrapper/khashtable_test bin/htswrapper/kmsuftree_test
	rm -f $(ORCHESTRATOR_BINS) $(ORCHESTRATOR_LIBS) $(AUX_ROOT_BINS) $(DEPRECATED_BINS) test_ambient_math atac_ambient_model.compat.json
	rm -f $(UTIL_BINS) utils/get_unique_kmers
	rm -f dependencies/htswrapper/hash_bc dependencies/htswrapper/unhash_bc dependencies/htswrapper/khashtable_test dependencies/htswrapper/kmsuftree_test
	# Remove old FASTQ utilities now built and installed by align_pipelines.
	rm -f utils/atac_fq_preprocess utils/split_read_files bin/atac_fq_preprocess bin/split_read_files

# Move old products only after compcb has completed the new build. Keep any
# optional tool not rebuilt by all; never replace a new bin product with it.
relocate_legacy_binaries: | bin
	rm -f $(DEPRECATED_BINS) $(addprefix bin/,$(DEPRECATED_BINS))
	rm -f utils/atac_fq_preprocess utils/split_read_files
	@for old in $(ORCHESTRATOR_BINS) $(AUX_ROOT_BINS) $(UTIL_BINS) utils/get_unique_kmers test_ambient_math; do \
	    if [ -f "$$old" ]; then \
	        new="bin/$${old##*/}"; \
	        if [ -e "$$new" ]; then rm -f "$$old" || exit; else mv "$$old" "$$new" || exit; fi; \
	    fi; \
	done
	@for tool in hash_bc unhash_bc khashtable_test kmsuftree_test; do \
	    old="dependencies/htswrapper/$$tool"; new="bin/htswrapper/$$tool"; \
	    if [ -f "$$old" ]; then \
	        mkdir -p bin/htswrapper || exit; \
	        if [ -e "$$new" ]; then rm -f "$$old" || exit; else mv "$$old" "$$new" || exit; fi; \
	    fi; \
	done

clean_deps:
	cd dependencies/htswrapper && $(MAKE) clean || true
	rm -f bin/htswrapper/hash_bc bin/htswrapper/unhash_bc bin/htswrapper/khashtable_test bin/htswrapper/kmsuftree_test
	rm -f dependencies/htswrapper/hash_bc dependencies/htswrapper/unhash_bc dependencies/htswrapper/khashtable_test dependencies/htswrapper/kmsuftree_test
	cd dependencies/mixtureDist && $(MAKE) clean || true
	rm -rf $(OPTIMML_PATCH_DIR)

clean_all: clean clean_deps
	rm -f lib/libmixturedist.a lib/liboptimml.a lib/libhtswrapper.a

install: all
	$(MAKE) install_runtime
	install -m 0755 $(BIN_TARGETS) $(ORCHESTRATOR_LIBS) $(PREFIX)/bin/

# The default install retains all existing entrypoints. Either subset can also
# be installed explicitly; experiment implementation loads only when selected.
install_runtime: install_core_runtime install_experiments

install_core_runtime: $(RUNTIME_COMMANDS) $(RUNTIME_MODULES) $(RUNTIME_PARAMETERS)
	install -d -m 0755 $(PREFIX)/bin $(PREFIX)/plot $(PREFIX)/Run_Parameters
	install -m 0644 $(RUNTIME_PARAMETERS) $(PREFIX)/Run_Parameters/
	install -m 0755 $(RUNTIME_COMMANDS) $(PREFIX)/bin/
	install -m 0644 $(RUNTIME_MODULES) $(PREFIX)/bin/
	cp -a plot/. $(PREFIX)/plot/
	install -m 0755 plot/identity_reconciliation_figures.py $(PREFIX)/bin/identity_reconciliation_figures.py

install_experiments: $(EXPERIMENT_COMMANDS) $(EXPERIMENT_MODULES) $(EXPERIMENT_PARAMETERS)
	install -d -m 0755 $(PREFIX)/bin $(PREFIX)/Run_Parameters
	install -m 0755 $(EXPERIMENT_COMMANDS) $(PREFIX)/bin/
	install -m 0644 $(EXPERIMENT_MODULES) $(PREFIX)/bin/
	install -m 0644 $(EXPERIMENT_PARAMETERS) $(PREFIX)/Run_Parameters/

.PHONY: all orchestrator_tools auxiliary_tools utilities dependencies \
        quant3_contam quant3_contam_ap quant3_contam_empty_drops \
        source_inventory print_flags check_required_ambient_source \
        test_ambient_math clean clean_build clean_binaries relocate_legacy_binaries clean_deps clean_all install install_runtime install_core_runtime install_experiments \
        $(ORCHESTRATOR_BINS) $(AUX_ROOT_BINS) $(UTIL_BINS) utils/get_unique_kmers
