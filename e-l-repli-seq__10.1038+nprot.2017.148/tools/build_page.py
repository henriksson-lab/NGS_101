import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import chem
from batch_page import render

OUT = HERE.parent / "el-repli-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem.SPEC, compact_first_view=True, link_readout=True,
                          collapse_precursors=True), encoding="utf-8")
    print(f"wrote {OUT}")
