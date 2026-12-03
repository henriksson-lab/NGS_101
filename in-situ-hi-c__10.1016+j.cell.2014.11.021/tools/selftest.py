#!/usr/bin/env python3
"""Source-boundary checks for the Rao et al. in situ Hi-C model."""
from __future__ import annotations
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import insitu_hic as H
from checks import Check, run_common
check = Check()
check.section("Rao et al. protocol choices")
check("restriction enzyme", H.DEMO.enzyme.name, "MboI")
check("biotinylated fill-in nucleotide", H.FILLED.biotin_base, "A")
check("sheared library range", H.SHEAR_RANGE_BP, (300, 500))
geometry = H.protocol_graph().steps["adapter_ligation"].geometry
adapter, insert = geometry.scenes
end = adapter.ligation_ends[0]
tail = adapter.strands[end.strand].segs[-1]
check("Indexed donor end is an inferred 3′ dT",
      (end.polarity, tail.top, tail.inferred), ("3-prime", "T", True))
check("Both genomic substrate ends carry the source 3′ dA orientation",
      [(end.owner, end.polarity) for end in insert.ligation_ends],
      [("substrate", "3-prime"), ("substrate", "3-prime")])
run_common(check)
check.report()
