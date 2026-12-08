#!/usr/bin/env python3
"""Build a retained-nuclei view of sci-Space and its reported cycle mask."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import assemble_page

OUT = HERE.parent / "sci-space.html"


def render() -> str:
    graph = M.protocol_graph()
    daughters = graph.materials["amplified"].state
    structures = []
    for kind, caption in (
        ("transcript", "Expected indexed transcript cDNA duplex"),
        ("spot", "Expected indexed spot-hash duplex, shown separately from transcript cDNA"),
    ):
        strand = "daughter " + kind
        retained = {strand, strand + " complement"}
        omit = tuple(name for name in daughters.strands if name not in retained)
        structures.append(panel(daughters.rows(omit=omit), caption=caption))
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<p>The mouse embryo workflow links cellular RNA to three independent DNA hashes '
        'through a shared nucleus barcode. This view follows slides 1–6, where 200 nuclei '
        'were sorted into each downstream PCR well.</p>',
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(M.READ_SPECS, M.SEQUENCING_ENDING),
        '<p>The inferred duplexes show how the RT barcode and PCR-well index pair '
        'link separate sequencing molecules to a nucleus. Read 2 identifies the source '
        'molecule: a transcript or one of the spot, sector and section hashes.</p>',
        *structures,
        '<h2>How the transcript and hashes acquire their identifiers</h2>',
        '<p>Section DNA labels the tissue, then the grid supplies separate spot and sector '
        'hashes. The same indexed RT primer copies cellular RNA and each DNA hash. '
        'Custom n7 tagmentation and PCR add the downstream well identifiers.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("grid_transfer_out", "section_label_out"),
            ("rt_out", "rt_anneal_out"),
            ("tagment_out", "seeded"),
            ("amplified", "index_pcr_input"),
        )),
        '<details><summary>Full oligo orders, cohort scope and capture evidence</summary>',
        f'<div class="caveat">{M.CAVEAT}</div>',
        '<p>Slides 7–14 used an independent dilution to 250 nuclei per well.</p><seq>',
        *oligo_rows(M.oligos()), '</seq></details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
