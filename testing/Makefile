.PHONY: help test test_annotations test_modes test_intx test_viz test_wdl test_sc test_sc_stability test_sc_termini test_bulk_regression clean

help:
	@echo "Testing targets:"
	@echo ""
	@echo "  make test      - Run the Diff-Splice-Finder quick test"
	@echo "  make test_annotations - Run interval-tree and annotation-artifact tests"
	@echo "  make test_modes - Run the offset-mode refactor fixture test"
	@echo "  make test_intx - Run interaction-engine fixture tests"
	@echo "  make test_viz  - Run the DEXSeq-like PDF visualization test"
	@echo "  make test_sc   - Run the synthetic single-cell UMI test"
	@echo "  make test_sc_stability - Run the within-specimen pseudo-replicate stability test"
	@echo "  make test_sc_termini - Run the synthetic termini (TSS / PolyA site usage) test"
	@echo "  make test_bulk_regression - Bulk tests, then compare with the master snapshot (expected_bulk/)"
	@echo "  make test_wdl  - Run the WDL count_introns execution test (needs docker + miniwdl)"
	@echo "  make clean     - Remove test outputs via cleanMe.sh"

test:
	@python3 run_site_depth_strand_test.py
	@python3 test_intron_annotations.py
	@python3 run_bam_introns_test.py
	@./run_quick_test.sh

test_annotations:
	@python3 test_intron_annotations.py

test_modes:
	@./run_mode_refactor_test.sh

test_intx:
	@./run_intx_engine_test.sh

test_sc:
	@python3 run_sc_umi_test.py

test_sc_stability:
	@python3 run_sc_stability_test.py

test_sc_termini:
	@python3 run_sc_termini_test.py

test_bulk_regression: test test_modes test_intx
	@python3 run_bulk_regression_test.py

test_wdl:
	@python3 run_wdl_count_introns_test.py

test_viz:
	@./run_plot_quick_test.sh

clean:
	@bash ./cleanMe.sh
