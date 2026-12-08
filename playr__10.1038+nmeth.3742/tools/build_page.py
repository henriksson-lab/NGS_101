#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import playr as M
import seqprimers as sp
from chemdraw import panel, workflow_panel
from page import head,info,table
OUT=H.parent/"playr.html"
def render():
  oligos=[("Probe 1 reporter tail",f"5′-{M.PROBE1_TAIL}-3′"),("Probe 2 reporter tail",f"5′-{M.PROBE2_TAIL}-3′"),("Insert 1",f"5′-p-{M.INSERT}-3′"),("Universal backbone",f"5′-p-{M.BACKBONE}-3′"),("Detection 1",f"5′-Z-{M.DETECTION}-3′"),("Backbone detection (listed, not drawn)",f"5′-Z-{M.BACKBONE_DETECTION}-3′")]
  return "\n".join([
    head(M.TITLE), '<div class="wrap" data-assay-complete="true">', f'<h1>{M.TITLE}</h1>',
    '<p class="research-notes"><a href="01_playr.html">Research notes</a></p>', info(M.SOURCE),
    '<h2 id="assay-readout">Cytometry readout</h2>',
    '<p>Detection probes bind repeated copies of the reporter insert. Flow cytometry measures '
    'the fluorescent label per cell. Mass cytometry measures the metal isotope attached to '
    'the corresponding probe. Each label reports its assigned RNA target.</p>',
    panel(M.detection_scene(compact=True).rows(), cls="small",
          caption="One detection site in the amplified reporter from published system 1. The Z label is at the probe’s 5′ end."),
    '<h2>How adjacent RNA probes produce the reporter</h2>',
    workflow_panel(M.workflow(compact=True), cls="long"),
    '<details><summary>Adjacent RNA probes and the two ligation junctions</summary>',
    M.TOPOLOGY.panel('Probe 2 binds upstream and Probe 1 downstream. Their tails position the insert and '
                     'backbone.'),
    M.TOPOLOGY.folded_panel('The published reporter system with symbolic RNA-binding arms.'),
    '</details>',
    '<details><summary>Probe 1 priming contact on the closed circle</summary>',
    panel(M.rca_priming_scene().rows(), cls="long",
          caption="INFERRED — the Probe 1 tail fits across the insert–backbone junction."),
    '</details>',
    '<details><summary>Published reporter-system oligos</summary>',
    table(("Oligo", "Sequence as modelled"), oligos),
    '<p>Z marks a 5′ C6 thiol for the metal conjugate or a fluorophore. P marks a 5′ phosphate.</p>',
    '</details>',
    '<details><summary>Assay classification</summary>',
    sp.read_spec_table([sp.read_spec("Sequencing output", "not applicable", "Per-cell fluorescence or metal isotope signal", "not_applicable")],
                       "PLAYR measures reporter signals by cytometry."),
    '</details>', '</div>',
  ])
if __name__=="__main__": OUT.write_text(render(),encoding="utf-8"); print(f"wrote {OUT}")
