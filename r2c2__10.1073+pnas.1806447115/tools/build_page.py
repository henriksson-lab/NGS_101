#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import r2c2 as R
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_views import handoff_section

OUT = HERE.parent / "r2c2.html"


def render():
    human = R.protocol_graph(human=True)
    library = human.materials["human_loaded_library"]
    plan = human.sequencing[library.id]
    sirv = R.protocol_graph()
    return "\n".join([
        head(R.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{R.TITLE}</h1>',
        '<p class="research-notes"><a href="01_r2c2.html">Research notes</a></p>',
        info(R.SOURCE),
        '<p>R2C2 generates a transcript consensus from repeated copies of one '
        'cDNA molecule. The native human B-cell run used RAD004.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "Nanopore concatemer of cDNA and splint copies. The 7-base TSO "
                         "and 8-base Nextera A indexes together identify the B cell.",
                         "extract_then_include"),
        ], "C3POa locates splint copies and computes a consensus from the cDNA repeats. "
           "Repeat count and read length vary by molecule."),
        panel(library.state.rows(), cls="long",
              caption="Representative RAD004 B-cell fragment with one internal repeat junction. "
                      "The cut position, RAP attachment and first translocated bases remain open."),
        '<h2>How indexed cDNA becomes a tandem-repeat read</h2>',
        '<p>The splint closes the indexed cDNA into a circle. Rolling-circle '
        'copying repeats the cDNA and splint together. Debranching releases the '
        'linear concatemer for rapid motor attachment.</p>',
        protocol_graph_panels(human, cls="long", collapse_precursors=True, first_view=(
            ("circle", "human_r2c2_reamplified"),
            ("rca_sample", "rca_selected_aliquot"),
            ("debranched", "retained_branched"),
            ("sequencing_library", "long_concatemers"),
        )),
        '<details><summary>Tn5Prime handoff, rapid kit reference and source limits</summary>',
        handoff_section(human),
        info(plan.limitation),
        '<p>The ISPCR end is inferred from the Table S3 primer and complementary '
        'splint overlap. Other cDNA end and splint backbone regions remain schematic. '
        'The archived RAD004 guide is a later reference. The study revision remains open.</p>',
        '</details>',
        '<details><summary>SIRV E2 ligation workflow and final library reference</summary>',
        handoff_section(sirv), protocol_graph_panels(sirv, cls="long"),
        panel(R.final_rows(), cls="long",
              caption="Debranched tandem repeats receive the paper’s ONT 1D ligation adapters. "
                      "Three repeat units are drawn. Molecular copy number varies."),
        '</details></div>',
    ])


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
