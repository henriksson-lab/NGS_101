#!/usr/bin/env python3
"""Build native mouse FragSeq readout and retained library route."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "fragseq.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    library = graph.materials["treated_library"].state
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.READ_SPECS_NOTE),
        panel(duplex_rows(library, label="P1-treated FragSeq library"),
              caption="INFERRED — P1-treated undifferentiated-ES-cell library (kit barcode 2) with kit primer ends"),
        info("A SOLiD3 read identifies the sampled RNA 5′ end. Reads that reach the "
             "3′ adapter identify both fragment ends. The analysis uses untreated RNA "
             "to account for endogenous 5′ phosphates and the PNK control to detect "
             "additional endogenous breaks with otherwise incompatible ends."),
        '<h2>From nuclease-accessible mouse RNA to the barcoded pool</h2>',
        info("The diagrams follow the P1-treated material. Size selection and adapter "
             "ligation retain compatible RNA fragments for reverse transcription. "
             "The treated and two control libraries are barcoded separately in PCR "
             "before pooling for SOLiD bead amplification."),
        info("The physical primer ends are the cited kit primers. Supplementary Table 1 "
             "assigns kit barcode 2 to this P1-treated undifferentiated sample."),
        AnnotationSlot.INTRO,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("p1_fragments", "treated_branch"),
            ("treated_anode_collection", "p1_extracted"),
            ("treated_ligated", "treated_selected"),
            ("treated_rt_product", "treated_ligated"),
            ("treated_library", "treated_cdna"),
            ("solid_amplified_emulsion", "treated_library"),
        )),
        '<details><summary>ABI primer reference and computational filter differences</summary>',
        info(M.CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
