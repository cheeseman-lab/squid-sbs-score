"""Score a single-cycle Squid SBS acquisition with brieflow read calling and no ground truth."""

import os
import sys

BRIEFLOW_WORKFLOW = os.environ.get(
    "BRIEFLOW_WORKFLOW",
    "/lab/ops_analysis_ssd/test_matteo/zion-squid-analysis/brieflow/workflow",
)
if BRIEFLOW_WORKFLOW not in sys.path:
    sys.path.insert(0, BRIEFLOW_WORKFLOW)

CHANNELS = ["DAPI", "MiSeq_G", "MiSeq_T", "MiSeq_A", "MiSeq_C"]
BASES = "GTAC"
PAIRS = {"GT": ("G", "T"), "AC": ("A", "C")}
