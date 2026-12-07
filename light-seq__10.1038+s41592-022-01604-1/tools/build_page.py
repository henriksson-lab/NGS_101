from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import render

OUT = HERE.parent / "light-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                          first_view=(("indexed", "released"),)), encoding="utf-8")
    print(f"wrote {OUT}")
