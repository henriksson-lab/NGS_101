#!/usr/bin/env python3
"""Build the sparse BD Rhapsody WTA chemistry page."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import rhapsody as R
import seqprimers as sp
from chemdraw import Construct,oligo,panel,protocol_graph_panels,strand_row
from page import head,info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
OUT=HERE.parent/"bd-rhapsody.html"

def render():
    final=R.final_library()
    graph=R.protocol_graph()
    plan = graph.sequencing["library"]
    contents = {
        "Read 1": "cell label, UMI, then poly(T)",
        "Index 1 (i7)": "library index",
        "Read 2": "cDNA from the random-primed end",
    }
    r1=Construct([R._s("cell label","[CELL LABEL]","cbc",inferred=True,placeholder=True),
                  R._s("UMI","[UMI]","umi",inferred=True,placeholder=True),
                  R._s("poly(T)","TTT",placeholder=True)])
    r2=Construct([R._s("cDNA","XXXXXXXX...",placeholder=True)])
    return "\n".join([head("BD Rhapsody WTA library chemistry"),'<div class="wrap" data-protocol-complete="true">',
      '<h1>BD Rhapsody WTA &mdash; microwell bead capture and random-primer second strand</h1>',
      '<p>The December 2018 BD Whole Transcriptome Analysis Alpha Protocol (23-21179-00) '
      'uses random-primer extension to make sequencing libraries from microwell-captured RNA.</p>',
      '<h2>Sequencing readout</h2>',
      sp.read_spec_table([
          sp.read_spec(role, plan.read_lengths.get(role), contents[role], plan.read_uses[role])
          for role in plan.acquired_roles],
      "The application study reported 101-base paired reads on HiSeq 2500. "
      "The WTA alpha guide gives platform loading recommendations, with cycle counts unassigned "
      "for the displayed chemistry. The read-to-feature mapping is inferred from the bead "
      "architecture and the Randomer TruSeq Read 2 handle."),
      panel([strand_row(final, prefix="5'- ", suffix=" -3'")], cls="long",
            caption="Inferred regional library order. Read 1 enters from the bead end "
                    "(left); Read 2 enters cDNA from the Randomer end (right). The i7 "
                    "library index belongs to the P7 arm. Primer placements remain unresolved."),
      render_annotations(graph,AnnotationSlot.INTRO),
      '<h2>How the reads are built</h2>',
      '<p>Bead capture and reverse transcription link each cDNA to its cell label and UMI. '
      'The printed Randomer places the Read 2 handle at a variable site in the cDNA. '
      'After amplification of the extension products, library PCR adds the sample index '
      'and flow-cell arms. Size selection determines which indexed DNA reaches sequencing.</p>',
      protocol_graph_panels(
          graph, cls="long", collapse_precursors=True,
          first_view=(("first_strand", "cells"),
                      ("rpe_product", "cleaned_first_strand"),
                      ("index_pcr_product", "rpe_index_template"),
                      ("library", "index_cleanup_transfer")),
      ),
      '<details><summary>Source scope and unresolved oligos</summary>',
      info('<a href="https://doi.org/10.1038/s41592-018-0255-0">Yoon et al., “Reliability '
           'of human cortical organoid generation”</a> is the application paper for the '
           'catalogue entry. The chemistry shown here follows the BD alpha guide. That '
           'guide prints the Randomer; the bead, Universal Oligo and library-primer '
           'sequences remain unresolved in the reviewed material. Other relevant BD '
           'kit documents remain unchecked or unavailable.'),
      '</details>',
      '<details><summary>Oligo orders and supporting read drawings</summary><seq>',
      oligo("BD Randomer",R.randomer_segments()),
      oligo("bead capture oligo — published architecture",R.bead_capture_segments()), '</seq>',
      sp.unavailable_diagram(final,'Primer-binding bases are unresolved in the checked BD sources'),
      panel([strand_row(r1,prefix="Read 1  ",suffix=""),strand_row(r2,prefix="Read 2  ",suffix="")],
            cls="small",caption="INFERRED — read-to-feature assignment from the bead and randomer architecture."),
      '</details>', '</div>'])

if __name__=="__main__":
    OUT.write_text(render(),encoding="utf-8");print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
