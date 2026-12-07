#!/usr/bin/env python3
"""Build the sparse BD Rhapsody WTA chemistry page."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import rhapsody as R
import seqprimers as sp
from chemdraw import Construct,oligo,panel,protocol_graph_panels,strand_row,workflow_from_protocol_graph,workflow_panel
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
      info('Application paper and stable catalogue key: <a href="https://doi.org/10.1038/s41592-018-0255-0">Yoon et al., “Reliability of human cortical organoid generation”, <i>Nature Methods</i> (2019)</a>. Its Methods explicitly used BD Rhapsody; it is not a platform-development paper. For the chemistry drawn here, cite BD Whole Transcriptome Analysis Alpha Protocol 23-21179-00 (December 2018). The DOI in this page’s URL identifies the application-paper catalogue entry, not the authority for every reaction.'),
      '<div class="caveat"><b>Workflow and sequence boundary.</b> This page follows BD\'s documented random-primer-extension workflow, not the older ligation route summarized in the paper. The checked BD alpha protocol prints the Randomer but does not resolve the bead, Universal Oligo or library-primer sequences; other relevant BD kit documents remain unchecked or unavailable. Dotted regions are architecture placeholders, not a claim that BD never published those bases.</div>',
      render_annotations(graph,AnnotationSlot.INTRO),
      '<h2>Sequencing readout</h2>',
      sp.read_spec_table([
          sp.read_spec(role, plan.read_lengths.get(role), contents[role], plan.read_uses[role])
          for role in plan.acquired_roles],
      "The application study reported 101-base paired reads on HiSeq 2500. "
      "The WTA alpha guide gives platform loading recommendations, with cycle counts unassigned "
      "for the displayed chemistry. The read-to-feature mapping is inferred from the bead "
      "architecture and the Randomer TruSeq Read 2 handle."),
      '<h2>Library preparation</h2>',
      info("The view starts with the retained bead-barcoded first-strand cDNA before random-primer extension."),
      workflow_panel(workflow_from_protocol_graph(graph, "library", stop_steps={"cleanup"}), cls="long"),
      '<details><summary>Full preparation and material outcomes</summary>',
      protocol_graph_panels(graph, cls="long"), '</details>',
      '<details><summary>Oligo orders and supporting read drawings</summary><seq>',
      oligo("BD Randomer",R.randomer_segments()),
      oligo("bead capture oligo — published architecture",R.bead_capture_segments()), '</seq>',
      sp.unavailable_diagram(final,'Primer-binding bases are unresolved in the checked BD sources'),
      panel([strand_row(r1,prefix="Read 1  ",suffix=""),strand_row(r2,prefix="Read 2  ",suffix="")],
            cls="small",caption="INFERRED — read-to-feature assignment from the bead and randomer architecture."),
      '</details>', '</div>'])

if __name__=="__main__":
    OUT.write_text(render(),encoding="utf-8");print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
