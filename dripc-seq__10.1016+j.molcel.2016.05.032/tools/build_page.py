#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem
from batch_page import oligo_rows
from chemdraw import protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT=H.parent/"dripc-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        f'<p><a href="{chem.NOTES}">Research notes</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>How the reads are built</h2>',
        '<p>S9.6 selects the hybrids. DNase releases the RNA template by digesting the DNA. '
        'Reverse transcription copies the RNA into cDNA, and dUTP marks the opposite DNA strand. '
        'The published schematic places Y adapters on the cDNA before UDG. The indexed arm below '
        'is supported by adapter read-through from the original NT2 experiments.</p>',
        protocol_graph_panels(
            graph, collapse_precursors=True,
            first_view=(("loaded_library", "extracted"),),
        ),
        SequencingReadout("loaded_library",
            note="The inferred NT2 replicate 1 library carries ATCACG on the P7 side. "
                 "The same indexed arm carries GATCAG in replicate 2.",
            caption=chem.FINAL_CAPTION,
            reads=(SourceRead("Read 1", "50 bases deposited",
                "Reports the retained first-cDNA fragment from RNA in the captured hybrids. "
                "The arrow shows the compatible TruSeq entry in the inferred library.",
                "include"),)).render(graph),
        '<details><summary>Replicate evidence and separate 2019 primer comparison</summary>',
        info(chem.CAVEAT), render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
