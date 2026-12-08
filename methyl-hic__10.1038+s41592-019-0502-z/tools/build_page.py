#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import methyl_hic as M
import seqprimers as sp
from chemdraw import MolecularState, Workflow, duplex_rows, panel, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page, handoff_section

OUT = HERE.parent / "methyl-hic.html"


def bulk_walkthrough(graph):
    states = graph.materials
    workflow = Workflow(MolecularState("DpnII-cut chromatin fragments",
                                       tuple(states["digest_out"].state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("contact_ligation_out", "Fill the DpnII ends and join nearby chromatin fragments", ""),
        ("captured", "Shear and enrich DNA that carries a biotin-marked contact",
         "The joined DNA is recovered after reversal of crosslinks."),
        ("da_tail_out", "Repair the retained ends and add 3′ dA", ""),
        ("adapter_ligation_out", "Ligate compatible adapters to the retained contacts", ""),
        ("convert_out", "Convert unprotected cytosines in the adapted DNA", ""),
        ("purified_converted", "Recombine the recovered column eluate and treated beads",
         "Column recovery uses the supernatant from the same conversion. The separated "
         "bead fraction is treated before it is added back."),
        ("size_selection_out", "Copy the converted DNA and recover the size-selected library", ""),
    ):
        workflow.react(title, states[endpoint].state.rows(), note=note)
    return workflow


def render() -> str:
    graph = M.protocol_graph().require_publishable()
    plan, = graph.sequencing.values()
    rows = duplex_rows(
        plan.library, label="selected daughter duplex",
        unpaired=tuple(part.name + "'" for part in plan.library if part.is_role_token()),
    )
    return assemble_page(graph, (
        head(M.TITLE), '<main class="wrap" data-protocol-complete="true">',
        f'<h1>{M.TITLE}</h1>', info(M.SOURCE),
        f'<p class="research-notes"><a href="{M.NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 and Read 2 locate the two genomic arms of a contact. '
        'C/T calls on either arm report covered CpG methylation. The physical '
        'sample-index region supports multiplexing. Its read assignment remains open.</p>',
        sp.read_spec_table(M.READ_SPECS,
                           "The bulk preparation references 2×100. Acquired mate and index "
                           "cycles are unassigned."),
        panel(rows, cls="long",
              caption="Inferred bulk library daughter from the bisulfite route. It carries "
                      "the copied DpnII contact junction. Native primer-derived strands and "
                      "the index-bearing end remain regional."),
        '<h2>From the bulk DpnII contact to the bisulfite library</h2>',
        '<p>Biotin retains the ligated contact through library preparation. '
        'Bisulfite yields physical uracil where unprotected cytosines convert. '
        'PCR copies that signal into DNA for sequencing.</p>',
        info('The article describes purified converted DNA. The bulk supplement '
             'recombines the column eluate and treated beads before PCR. The diagram '
             'follows the supplement and leaves each fraction’s composition open.'),
        workflow_panel(bulk_walkthrough(graph), cls="long"),
        '<details><summary>Bulk preparation, conversion fractions and controls</summary>',
        WorkflowSection("Source bulk molecular workflow and material outcomes"),
        '<p>The <a href="../scmethyl-hic__10.1038+s41592-019-0502-z/scmethyl-hic.html">'
        'single-nucleus scMethyl-HiC library</a> uses an independent Adaptase route. '
        'The WGBS and optional conventional Hi-C preparations are separate controls.</p>',
        '</details>',
        '<details><summary>Adapter, multiplexing and sequencing evidence</summary>',
        info(M.CAVEAT), info(M.SEQUENCING_ENDING), handoff_section(graph),
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        '</details></main>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
