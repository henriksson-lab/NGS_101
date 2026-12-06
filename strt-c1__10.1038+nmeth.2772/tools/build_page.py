#!/usr/bin/env python3
from pathlib import Path

from chem import PRIMERS, READ_LENGTHS, S, protocol_graph
from chemdraw import protocol_graph_panels
from page import head, info
from page_parts import oligos
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page
import seqprimers as sp

OUT = Path(__file__).resolve().parents[1] / "strt-c1.html"

if __name__ == "__main__":
    graph = protocol_graph()
    introduction = (
        '<div class="wrap" data-protocol-complete="true">'
        '<h1>STRT-C1 — 5′-end single-cell RNA sequencing</h1>'
        '<p class="research-notes"><a href="01_strt-c1.html">Research notes</a></p>'
        + info('Defining source <a href="https://doi.org/10.1038/nmeth.2772">Islam et al., Nature Methods</a>.')
        + '<div class="caveat">The fragment diagrams show the reconstructed transcript-5′ member of each mixture. '
          'Online Methods describes the selection and release operations and identifies the released library as single-stranded.</div>'
    )
    read_layout = (
        '<h2>Read layout</h2>'
        + sp.diagram(S.c1_library(), PRIMERS)
        + sp.read_spec_table([
            sp.read_spec("Read 1", READ_LENGTHS["Read 1"],
                         "5-nt UMI, GGG and transcript 5′ sequence", "extract_then_include"),
            sp.read_spec("Index 1 (i7)", READ_LENGTHS["Index 1 (i7)"],
                         "Chamber-specific transposase index", "extract"),
        ], "Online Methods specifies the two acquired read roles and lengths. Supplementary Table 2 gives the primer orders.")
        + '</div>'
    )
    OUT.write_text(assemble_page(graph, [
        head("STRT-C1 library chemistry"), introduction, AnnotationSlot.INTRO,
        oligos(S.C1), "<h2>Library generation</h2>" + protocol_graph_panels(graph),
        AnnotationSlot.AFTER_WORKFLOW, read_layout,
    ]), encoding="utf-8")
