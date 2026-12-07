import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / "lib"))
import chem
from batch_page import render

OUT = HERE.parent / "umi-4c.html"
OUT.write_text(render(chem.SPEC, compact_first_view=True, link_readout=True,
                      first_view=(("sequencing_library", "contact_product"),)),
               encoding="utf-8")
print(f"wrote {OUT}")
