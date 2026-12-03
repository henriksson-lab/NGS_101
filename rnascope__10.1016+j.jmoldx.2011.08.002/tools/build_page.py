#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import rnascope as M
from branched_dna_page import render
from chemdraw import MolecularState, Scene, Segment, Workflow, workflow_panel
from page import info
OUT=HERE.parent/"rnascope.html"


def patent_docking_workflow():
    """Show only the local docking regions of the historical GAPD reagents."""
    before = Scene()
    before.strand("left", [Segment("GAPD217 Z tail", M.Z_TAIL_1)],
                  label="Tail of target-bound GAPD217")
    before.strand("right", [Segment("GAPD218 Z tail", M.Z_TAIL_2)],
                  label="Tail of adjacent target-bound GAPD218")
    before.strand("preamplifier", [Segment("preamplifier docking site", M.PREAMPLIFIER_DOCKING)],
                  label="Free preamplifier docking region")
    workflow = Workflow(MolecularState("Patent GAPD example before docking", tuple(before.rows())),
                        track_graph=False)
    example = M.sequence_example()
    workflow.react("Hybridize the preamplifier to both adjacent Z tails",
                   example.scene.rows(), name="Local double-Z docking duplex",
                   note="The two tails still belong to separate target-bound probes.")
    return workflow_panel(workflow, caption="Preamplifier docking in the patent GAPD example")


def render_page():
    page = render(M)
    heading = '<h2>(3) Assemble the branched-DNA signal tree</h2>'
    fold = ('<h3>Nucleotide-resolved double-Z fold</h3>'
            + M.SEQUENCE_TOPOLOGY.folded_panel(
                "The patent example with every disclosed base shown. Target RNA is "
                "kept straight; five-thymidine spacers are flexible joints, and the "
                "two 14-nt Z tails jointly form the preamplifier docking duplex."))
    if heading not in page:
        raise ValueError("branched-DNA page no longer exposes the topology insertion point")
    return page.replace(heading, patent_docking_workflow() + fold + heading + "\n" + info(M.HYBRIDIZATION_SERIES), 1)


if __name__=="__main__": OUT.write_text(render_page(),encoding="utf-8"); print(f"wrote {OUT}")
