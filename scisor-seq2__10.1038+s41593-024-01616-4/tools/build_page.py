#!/usr/bin/env python3
"""Build ScISOr-seq2 workflow and source-qualified long-read outputs."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page, sequencing_limitation

OUT = HERE.parent / "scisor-seq2.html"


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    pacbio = graph.sequencing["pacbio_library"]
    ont = graph.sequencing["ont_loaded_library"]
    rows = (
        sp.ReadContent(pacbio.acquired_roles[0], "variable",
                       "PacBio cDNA observations used for circular consensus", sp.READ_USES["include"]),
        sp.ReadContent(ont.acquired_roles[0], "variable",
                       "PromethION basecalled cDNA strand", sp.READ_USES["include"]),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(rows, "PacBio and Nanopore libraries come from separate preparations."),
        info("Long reads report exon-enriched transcript cDNA carrying cell barcodes and UMIs "
             "from the original 10x 3′ v3 cDNA. Their exact widths and positions in the native "
             "library remain unassigned."),
        '<h3>PacBio SMRTbell library</h3>',
        panel(graph.materials["pacbio_library"].state.rows(),
              caption="Closed SMRTbell library class; the complete hairpin sequence remains unresolved"),
        sequencing_limitation(pacbio),
        '<h3>Nanopore PromethION library</h3>',
        panel(graph.materials["ont_loaded_library"].state.rows(),
              caption="SQK-LSK110 library and unplaced adapter context"),
        sequencing_limitation(ont),
        '<h2>From barcoded cDNA to exon-enriched long-read libraries</h2>',
        info("Each platform preparation independently enriches native barcoded cDNA by "
             "asymmetric amplification followed by two-primer PCR. The PacBio-directed "
             "preparation below illustrates the shared exon-enrichment procedure. Mouse exon "
             "probe complexes are captured on streptavidin beads, amplified on the beads, "
             "and the amplified supernatant is physically separated. The platform-specific "
             "finishing diagrams start from each experiment’s separate enriched cDNA."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("pb_linear", "pac_source"),
            ("pb_exponential_out", "pb_linear_spri_retained"),
            ("pb_captured", "pb_blocked"),
            ("pb_supernatant", "pb_hold_out"),
            ("pb_ligated", "pac_aliquot"),
            ("ont_library", "ont_aliquot"),
        )),
        '<details><summary>Partial Read 1 and Partial TSO primer orders</summary><seq>',
        *oligo_rows(M.oligos()), '</seq></details>',
        '<details><summary>Separate platform preparations and historical kit scope</summary>',
        info(M.CAVEAT), info(M.LIMIT),
        '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
