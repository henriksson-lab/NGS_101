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

OUT = HERE.parent / "gro-cap.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    library = graph.sequencing["library_library"].library
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        '<p>Select capped 5′ ends from nascent run-on RNA to map initiation at promoters and '
        'enhancers. <a href="https://doi.org/10.1038/ng.3142">Core et al. (2014)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The first informative cDNA base reports the RNA 5′ end next to the RNA 5′ adapter '
        'junction. K562 and GM12878 GRO-cap deposits report a single-end HiSeq 2000 run. '
        'Analysis trimmed Read 1 to 30 bases before alignment. Exact acquisition cycles, '
        'primer contacts and sample index remain open.</p>',
        read_spec_table(chem.READ_SPECS),
        panel(duplex_rows(library, label='library',
                          unpaired=tuple(segment.name + "'" for segment in library
                                         if segment.is_role_token())), cls='long',
              caption="Recovered TAP+ GRO-cap library. The assay-derived insert is shown "
                      "between unresolved physical ends."),
        AnnotationSlot.SEQUENCING,
        '<p>The original Kruesi Methods and repository metadata give different volume units '
        'for RA3 ligation. The retained route uses the original method order.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>BrU-labelled RNA enters this view after the 3′ RA3 ligation and second affinity '
        'capture. Cap selection and TAP expose the RNA 5′ end for RA5 ligation. The PCR '
        'product is recovered from the selected PAGE fraction.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("library_page_band", "twice_enriched_rna"),)),
        '<details><summary>Historical adapter orders, source discrepancy and RP1 comparison</summary>',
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
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
