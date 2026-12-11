#!/usr/bin/env python3
"""Build the sc-end5-seq library workflow and paired-read declaration."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as S
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations

OUT = HERE.parent / "sc-end5-seq.html"


def render() -> str:
    graph = S.protocol_graph().require_publishable()
    library_views = []
    for terminal, heading in (("dt_library", "Oligo(dT)-primed library"),
                              ("random_library", "Random-hexamer-primed library")):
        library = graph.sequencing[terminal].library
        unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
        library_views.extend((f'<h3>{heading}</h3>',
                              panel(duplex_rows(library, label=heading, unpaired=unpaired),
                                    caption="INFERRED — regional 5′ GEX library with a copied template-switch interval")))
    return "\n".join([
        head(S.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{S.TITLE}</h1>', info(S.SOURCE),
        f'<p class="research-notes"><a href="{S.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(tuple(
            sp.read_spec(role, 75, 'Paired cDNA mate; exact primer site and insert entry remain unassigned',
                         'include')
            for role in ("Read 1", "Read 2")
        ), 'Both preparations use paired 75-base reads on HiSeq 2500. '
           'The original primer sites and acquired index cycles remain unassigned.'),
        *library_views,
        info("The cDNA 5′ boundary supplies a candidate transcription start site. Cell barcode "
             "and UMI support single-cell counting. The two priming routes are separate preparations."),
        '<p>The preprint compares reads to the <code>' + S.TS_OLIGO_ANALYSIS_3PRIME +
        '</code> template-switch interval. The cDNA panels show a compatible copy. '
        'Its full bead-oligo order and exact junction remain unassigned.</p>',
        '<h2>From two priming routes to 5′ cDNA libraries</h2>',
        info("Oligo(dT) and random-hexamer priming produce distinct first-strand cDNAs. "
             "Template switching adds the bead-derived 5′ handle to each. The oligo(dT) "
             "branch below illustrates the shared 5′ GEX reference through selected cDNA "
             "fragments and index PCR."),
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.BEFORE_WORKFLOW),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("dt_switched", "dt_input"),
            ("dt_amplified_cdna", "dt_switched"),
            ("dt_gex_prepared", "dt_pre_fragment_kept"),
            ("dt_gex_ligated", "dt_gex_size_selection_eluate"),
            ("dt_indexed", "dt_gex_ligation_cleanup_eluate"),
            ("dt_library", "dt_indexed"),
            ("random_library", "random_input"),
        )),
        '<details><summary>Separate sc-end3 control and sc-end5 source limits</summary>',
        info(S.CAVEAT), '</details>',
        '<details><summary>Printed primer orders and conditional kit contacts</summary>',
        '<seq>', *(f'<p>{oligo}</p>' for oligo in S.oligos()), '</seq>',
        '<p>The historical 10x reference supplies the 5′ GEX end preparation, '
        'and the later revision illustrates bead architecture. The checked '
        'primer contacts depend on copying the displayed handles.</p>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
