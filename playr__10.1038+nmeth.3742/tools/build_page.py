#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import playr as M
import seqprimers as sp
from chemdraw import workflow_panel
from page import head,info,table
OUT=H.parent/"playr.html"
def render():
  oligos=[("Probe 1 reporter tail",f"5′-{M.PROBE1_TAIL}-3′"),("Probe 2 reporter tail",f"5′-{M.PROBE2_TAIL}-3′"),("Insert 1",f"5′-p-{M.INSERT}-3′"),("Universal backbone",f"5′-p-{M.BACKBONE}-3′"),("Detection 1",f"5′-Z-{M.DETECTION}-3′"),("Backbone detection (listed, not drawn)",f"5′-Z-{M.BACKBONE_DETECTION}-3′")]
  return "\n".join([
    head(M.TITLE), '<div class="wrap" data-assay-complete="true">', f'<h1>{M.TITLE}</h1>',
    '<p class="research-notes"><a href="01_playr.html">Research notes</a></p>', info(M.SOURCE),
    '<h2>Flow cytometry readout</h2>',
    '<p>A labeled detection probe binds repeated reporter sequences associated with a target transcript. '
    'Flow cytometry measures fluorescence per cell. The mass-cytometry route measures the isotope signal '
    'from a metal-conjugated probe.</p>',
    '<p>The drawing follows published reporter system 1. Transcript-specific target arms remain symbolic.</p>',
    '<details><summary>Readout classification</summary>',
    sp.read_spec_table([sp.read_spec("Sequencing output", None, "None", "not_applicable")],
                       "PLAYR measures reporter signals by cytometry."),
    '</details>',
    '<h2>Build and label the reporter</h2>', workflow_panel(M.workflow(), cls="long"),
    '<details><summary>Probe and reporter topology</summary>',
    M.TOPOLOGY.panel('Probe 2 binds upstream and Probe 1 downstream. Their tails position the insert and '
                     'backbone. The dots mark the ligation junctions.'),
    M.TOPOLOGY.folded_panel('The ligation-ready complex with the modelled nucleotides. N marks the '
                            'unassigned transcript-specific target bases.'),
    '</details>',
    '<details><summary>Published reporter-system oligos</summary>',
    table(("Oligo", "Sequence as modelled"), oligos),
    '<p>Z marks a 5′ C6 thiol for the metal conjugate or a fluorophore. P marks a 5′ phosphate.</p>',
    '</details>', '</div>',
  ])
if __name__=="__main__": OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}")
