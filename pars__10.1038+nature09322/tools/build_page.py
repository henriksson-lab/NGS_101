#!/usr/bin/env python3
"""Build the original yeast PARS library workflow and SOLiD readout."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info

OUT = HERE.parent / "pars.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    parts = [
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        info("The original yeast libraries use SOLiD. V1 preferentially cleaves paired "
             "RNA, and S1 preferentially cleaves single-stranded RNA. The mapped read starts "
             "mark cleavage sites. Comparing V1 and S1 read starts estimates local "
             "base-pairing propensity."),
    ]
    for terminal, enzyme in (("v1_library", "V1"), ("s1_library", "S1")):
        library = graph.sequencing[terminal].library
        unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        parts.extend((f'<h3>{enzyme} library</h3>',
                      panel(duplex_rows(library, label=f"{enzyme} library", unpaired=unpaired),
                            caption="Regional SOLiD endpoint with the common P1 sequence and unresolved selected P2 end")))
    parts.extend((
        '<h2>From structure-sensitive cleavage to separate SOLiD libraries</h2>',
        info("Refolded poly(A) RNA enters independent V1 and S1 reactions. "
             "The first adapter ligation selects RNA with a nuclease-generated 5′ "
             "phosphate after fragmentation. The second ligation follows phosphatase "
             "treatment. Reverse transcription and PCR supply the libraries for "
             "bead templating. The V1 drawings show the shared finishing logic."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("folded", "supplemented_rna"),
            ("v1_cleaved", "v1_aliquot"),
            ("s1_cleaved", "s1_aliquot"),
            ("v1_size_selected", "v1_cleaved"),
            ("v1_adapted", "v1_precipitated_rna"),
            ("v1_pcr_library", "v1_adapted"),
            ("v1_library", "v1_pcr_library"),
        )),
        '<details><summary>Historical Mix A, P1/P2 and SOLiD acquisition limits</summary>',
        info(M.CAVEAT), info(M.SEQUENCING_ENDING),
        '<seq>', *oligo_rows(M.oligos()), '</seq></details></div>',
    ))
    return "\n".join(parts)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
