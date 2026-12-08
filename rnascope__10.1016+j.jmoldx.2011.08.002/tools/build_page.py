#!/usr/bin/env python3
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import rnascope as M
import seqprimers as sp
from branched_dna import tree_panel
from chemdraw import MolecularState, Scene, Segment, Workflow, oligo, panel, workflow_panel
from page import head, info
OUT=HERE.parent/"rnascope.html"


def patent_target_contacts():
    topology = M.SEQUENCE_TOPOLOGY
    scene = Scene()
    scene.strand("target", [
        Segment("GAPD217 RNA interval", topology.left_target.replace("T", "U"), inferred=True),
        Segment("GAPD218 RNA interval", topology.right_target.replace("T", "U"), inferred=True),
    ], label="Complementary GAPD RNA window")
    for probe, arm in (("GAPD217", M.GAPD217_TARGET), ("GAPD218", M.GAPD218_TARGET)):
        scene.anneal(probe, [Segment("target arm", arm)], to="target",
                     pair=("target arm", f"{probe} RNA interval"), label=f"{probe} binding arm")
    return scene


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
    right_len = len(M.Z_TAIL_2)
    docked = Scene()
    docked.strand("preamplifier", [
        Segment("right docking half", M.PREAMPLIFIER_DOCKING[:right_len], "r1"),
        Segment("left docking half", M.PREAMPLIFIER_DOCKING[right_len:], "r1"),
    ], label="One preamplifier")
    docked.anneal("left", [Segment("left Z tail", M.Z_TAIL_1, "cbc")],
                  to="preamplifier", pair=("left Z tail", "left docking half"),
                  label="Tail of target-bound GAPD217")
    docked.anneal("right", [Segment("right Z tail", M.Z_TAIL_2, "cbc")],
                  to="preamplifier", pair=("right Z tail", "right docking half"),
                  label="Tail of adjacent target-bound GAPD218")
    workflow.react("Hybridize the preamplifier to both adjacent Z tails",
                   docked.rows(), name="Local double-Z docking duplex",
                   note="The two tails still belong to separate target-bound probes.")
    return workflow_panel(workflow, caption="Preamplifier docking in the patent GAPD example")


def render_page():
    example = M.sequence_example()
    return "\n".join((
        head(M.TITLE), '<div class="wrap">', f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        '<h2 id="assay-readout">Microscopy readout</h2>',
        '<p>Fluorescent label probes give puncta in fluorescence microscopy. '
        'Enzyme-linked probes produce colored dots for bright-field microscopy. '
        'Spot positions and counts per cell report the RNA signal in the tissue.</p>',
        panel(patent_target_contacts().rows(),
              caption="Historical human GAPD example. Two patent-disclosed probe arms "
                      "bind complementary RNA intervals inferred from the orders."),
        '<h2>How adjacent probes create a signal</h2>',
        '<p>Two adjacent 14-base Z tails form a 28-base docking site for '
        'one preamplifier in the patent GAPD example. The amplifier and label '
        'probes multiply the signal at that site. Current kit sequences remain unassigned.</p>',
        patent_docking_workflow(),
        tree_panel(M.MODEL, "The docked preamplifier recruits amplifier strands, which "
                   "recruit fluorescent or enzyme-linked label probes."),
        '<details><summary>Patent GAPD probe and preamplifier orders</summary>',
        M.SEQUENCE_TOPOLOGY.folded_panel(
            "Full probe topology with DNA letters for the target in this reference view."),
        '<seq>', *(oligo(name, segs) for name, segs in example.oligos), '</seq></details>',
        '<details><summary>Specimen handling and hybridization conditions</summary>',
        '<p>The paper prints 10 nmol/L for the citrate retrieval buffer. '
        'The intended concentration remains unverified.</p>',
        info(M.PREPARATION_CAPTION), info(M.TARGET_CAPTION), info(M.HYBRIDIZATION_SERIES),
        info(M.DETECTION_CAPTION), '</details>',
        '<details><summary>Assay classification</summary>',
        sp.read_spec_table((sp.read_spec("Sequencing output", "not applicable",
                                         "Spatial microscopy signal", "not_applicable"),),
                           "The measured output is fluorescence or a chromogenic dot."),
        '</details>',
        f'<p><a href="{M.NOTES}">Research notes</a></p></div>',
    ))


if __name__=="__main__": OUT.write_text(render_page(),encoding="utf-8"); print(f"wrote {OUT}")
