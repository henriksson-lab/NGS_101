#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import qbc as M
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
from page import head,info,table
OUT=H.parent/"qbc.html"
def render():
  rows=[("1: SC1","7-nt cell subcode"),("2: SCN","7-nt cell subcode"),("3: SC2","7-nt cell subcode"),("4: SC3","10-nt UMI + 7-nt cell subcode")]
  graph = M.protocol_graph()
  libraries = []
  for terminal, heading in (("protein_library", "Antibody reporter library"),
                             ("rna_library", "Targeted-RNA library")):
    plan = graph.sequencing[terminal]
    libraries.extend([
      f"<details><summary>{heading} and compatible primer sites</summary>",
      panel(duplex_rows(plan.library), cls="long"),
      sp.section(plan.library, plan.primers, required_roles=plan.required_roles,
                 read_lengths=plan.read_lengths, read_uses=plan.read_uses,
                 unplaced_reads=plan.unplaced_reads, acquisition_unspecified=plan.acquisition_unspecified,
                 unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis),
      info(plan.limitation),
      '</details>',
    ])
  return "\n".join([head("Quantum Barcoding chemistry"),'<div class="wrap" data-protocol-complete="true">','<h1>Quantum Barcoding (QBC)</h1>',
    '<p class="research-notes"><a href="01_qbc.html">Research notes</a></p>',info('Defining source: <a href="https://doi.org/10.1038/s42003-020-0896-2">O’Huallachain et al., <i>Communications Biology</i> (2020)</a>.'),
    '<h2>Sequencing readout</h2>',
    '<p>The compatible Read 1 path crosses the UMI and four cell subcodes before '
    'reaching the antibody code or target cDNA. The paper reports 151–258 bases '
    'across its runs. The acquisition mode and cycle counts for the two library '
    'examples remain unassigned.</p>',
    table(("Library", "Encoded index positions"), (
      ("Targeted RNA, E7600S", "Two 8-base positions"),
      ("Antibody reporter, E7335", "One 6-base position"),
    )),
    *libraries,
    '<h2>Splint-directed split-pool indexing</h2>',panel(M.splint_scene().rows(),cls="long"),
    '<details><summary>Nucleotide-resolved Splint6 assembly</summary>',M.SPLINT6_TOPOLOGY.folded_panel(
      'Splint6 is one DNA scaffold interrupted by four non-nucleotide C3 spacers. Exact '
      'published docking arms place SC1, SCN, SC2 and SC3 antiparallel; N marks only the '
      'published variable UMI and cell-subcode positions. Dots mark the four ligation '
      'junctions that produce the continuous reporter shown above the splint.'),
    table(("Round","Molecular content"),rows),
    '</details>',
    '<h2>From barcoded cDNA to the targeted-RNA library</h2>',
    protocol_graph_panels(graph, cls="long", annotations=True,
                          first_view=(("rna_library", "rna_released"),)),
    '<details><summary>Antibody reporter library preparation</summary>',
    workflow_panel(workflow_from_protocol_graph(graph, "protein_library",
                                               stop_steps={"separate_branches"})),
    '</details></div>'])
if __name__=="__main__": OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}")
