from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from batch_page import render
OUT=H.parent/"scgro-seq.html"
if __name__ == "__main__":
    OUT.write_text(render(chem, compact_first_view=True, link_readout=True,
                          first_view=(("library", "fragmented_clicked_rna"),)),
                   encoding="utf-8")
    print(OUT)
