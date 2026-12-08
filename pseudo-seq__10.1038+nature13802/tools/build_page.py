#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
from seqprimers import read_spec_table

OUT = HERE.parent / "pseudo-seq.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.materials["loaded_library"].state
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>Map pseudouridine in endogenous yeast and HeLa RNA by comparing reverse-transcription '
        f'stops in separate treated and mock libraries. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>A treated-library peak of mapped 5′ read ends one nucleotide 3′ of a candidate '
        'uridine supports a Ψ-dependent stop relative to the mock. The HiSeq 2000 run roles, '
        'acquired cycles and occupied primer site remain open. The reverse PCR primer has a '
        'six-base sample-index window.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(duplex_rows(library, label="library", unpaired=unpaired),
              cls="long", caption=chem.FINAL_CAPTION),
        AnnotationSlot.SEQUENCING,
        '<p>The source calls the 3′ adapter pre-adenylated and prints an order specifying a '
        '5′ phosphate. The diagram retains the published order and leaves the adapter '
        'activation in the ligation unresolved.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>The treated route starts from RNA with persistent Ψ–CMC adducts. RNA end '
        'preparation and the 3′ adapter enable copying, then stop-defined cDNA is circularized '
        'for PCR. The mock follows a separate preparation.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("library_amplified", "reverse_cmc_product"),)),
        '<details><summary>Printed oligos, 3′ adapter discrepancy and RT-primer contact</summary>',
        f'<p>{chem.CAVEAT}</p>',
        f'<p>{chem.SEQUENCING_UNAVAILABLE}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ], collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
