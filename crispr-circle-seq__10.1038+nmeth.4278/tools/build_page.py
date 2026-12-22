#!/usr/bin/env python3
from pathlib import Path
import sys

H = Path(__file__).resolve().parent
sys.path[:0] = [str(H), str(H.parents[1] / "lib")]

import crispr_circle as M
from batch_page import render
from page import info

OUT = H.parent / "crispr-circle-seq.html"
CONTROL = "SRR5439504"
CONTROL_URL = "https://www.ncbi.nlm.nih.gov/sra/" + CONTROL
CONTROL_SECTION = "\n".join((
    '<details><summary>Archived HEK293 control run</summary>',
    info("The selected control archive declares a paired library on MiSeq and "
         "lists one fixed 302-base stored read field. The archive leaves the allocation "
         "of that field to instrument reads unresolved."),
    '<p>The associated manuscript leaves the accession as a placeholder. '
    'The published data statement identifies study SRP103697, which includes the '
    'selected HEK293 control.</p>',
    '<p><a href="' + CONTROL_URL + '">Selected control metadata</a> · '
    '<a href="https://doi.org/10.1038/nmeth.4278">Published article</a></p>',
    '</details>'))


def render_page():
    return render(M, compact_first_view=True, link_readout=True, collapse_precursors=True,
                  first_view=(("sequencing_library", "user_opened_library"),),
                  supporting_sections=(CONTROL_SECTION,))


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
