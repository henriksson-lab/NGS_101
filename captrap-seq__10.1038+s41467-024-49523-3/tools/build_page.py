#!/usr/bin/env python3
"""Build the CapTrap-seq workflow and the two platform readouts."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem as M
import seqprimers as sp
from batch_page import oligo_rows
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page, sequencing_limitation

OUT = HERE.parent / "captrap-seq.html"


def render() -> str:
    graph = M.protocol_graph()
    ont = graph.sequencing["loaded_ont_library"]
    pacbio = graph.sequencing["loaded_pacbio_library"]
    readout = sp.read_spec_table((
        sp.ReadContent(ont.acquired_roles[0], "not fixed",
                       "Basecalled transcript cDNA from MinION R9.4", sp.READ_USES["include"]),
        sp.ReadContent(pacbio.acquired_roles[0], "unassigned",
                       "SMRTbell cDNA from Sequel I or II", sp.READ_USES["include"]),
    ), "The two platforms use separately prepared aliquots of the shared LA-PCR cDNA.")
    caveat = (
        "The linker-strand directions are inferred by antiparallel pairing. The native cDNA terminal "
        "bases remain open. The ONT branch names SQK-LSK108/109 without assigning historical adapter "
        "geometry. The PacBio branch uses a same-kit SMRTbell comparator for inferred local contacts."
    )
    return assemble_page(graph, (
        head(M.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE), info(M.SUMMARY),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        f'<div class="caveat">{caveat}</div>',
        '<h2>Sequencing readout</h2>', readout,
        sequencing_limitation(ont), sequencing_limitation(pacbio),
        '<h2>Library preparation</h2>', WorkflowSection('CapTrap-seq library preparation'),
        '<details><summary>Source oligo orders and platform preparation references</summary><seq>',
        *oligo_rows(M.oligos()), '</seq>', info(M.SEQUENCING_ENDING),
        AnnotationSlot.AFTER_WORKFLOW, '</details></div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
