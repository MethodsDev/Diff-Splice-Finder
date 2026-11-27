#!/usr/bin/env python3
"""Bulk regression: the outputs of the existing bulk tests must equal the snapshot taken on master (f825e38)
before the single-cell mode was added (testing/expected_bulk/). Run after `make test test-modes test-intx`.
Numeric columns are compared with a relative tolerance of 1e-9, everything else exactly."""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
PAIRS = {
    "intx_DEXSeq.edgeR_results.all.tsv": "mode_refactor_inputs/intx_engine_runs/DEXSeq/edgeR_results.all.tsv",
    "intx_edgeR.edgeR_results.all.tsv": "mode_refactor_inputs/intx_engine_runs/edgeR/edgeR_results.all.tsv",
    "quick.edgeR_results.all.tsv": "quick_test_output/edgeR_results.all.tsv",
    "mode_spr.edgeR_results.all.tsv": "mode_refactor_inputs/mode_runs/splice_plus_retained/edgeR_results.all.tsv",
    "mode_svr.edgeR_results.all.tsv": "mode_refactor_inputs/mode_runs/splice_vs_rest/edgeR_results.all.tsv",
}
bad = 0
for exp, got in PAIRS.items():
    e = os.path.join(HERE, "expected_bulk", exp); g = os.path.join(HERE, got)
    if not os.path.exists(e):
        continue
    if not os.path.exists(g):
        print(f"[bulk-regression] missing {got} (run make test test-modes test-intx first)"); bad += 1; continue
    E = pd.read_csv(e, sep="\t"); G = pd.read_csv(g, sep="\t")
    ok = list(E.columns) == list(G.columns) and len(E) == len(G)
    if ok:
        for c in E.columns:
            if pd.api.types.is_numeric_dtype(E[c]) and pd.api.types.is_numeric_dtype(G[c]):
                ok &= np.allclose(E[c].values, G[c].values, rtol=1e-9, atol=0, equal_nan=True)
            else:
                ok &= E[c].astype(str).equals(G[c].astype(str))
    print(f"[bulk-regression] {'ok' if ok else 'DIFFERS'}: {got}")
    bad += not ok
sys.exit(1 if bad else 0)
