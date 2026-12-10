from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem

OUT = HERE.parent / "tsa-seq.html"
if __name__ == "__main__":
    OUT.write_text(chem.render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
