#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import starmap as M
import seqprimers as sp
from chemdraw import panel, protocol_graph_panels
from page import head, info, table
from protocol_views import sequencing_limitation

OUT = HERE.parent / "starmap.html"


def render() -> str:
    graph = M.protocol_graph()
    image = graph.materials["sedal_imaging_complex"]
    plan = graph.sequencing[image.id]
    cycle_rows = [(i, f"{i}–{i + 1}", pair, f"R{i}", *M.cycle_decoder(pair))
                  for i, pair in enumerate(M.optical_cycle_pairs(), 1)]
    return "\n".join([
        head("STARmap chemistry"), '<div class="wrap" data-protocol-complete="true">',
        '<h1>STARmap</h1>',
        info('Wang et al. use a padlock circle to encode the target gene and read the encoded '
             'sequence in tissue. <a href="https://doi.org/10.1126/science.aat5691">Defining article</a>.'),
        '<p>The selected thin-section view follows the <i>Actb</i> gene code reported in the '
        'original mouse visual-cortex comparison. <a href="#sequencing-readout">In situ readout</a></p>',
        info('INFERRED: the probe, reader and decoder bases are the published Table S1/S2 orders '
             '(Actb_01 padlock, Actb_11 primer, R1–R6, two-base decoders). Pairing Actb_01 with '
             'Actb_11 follows the table numbering. The RNA is drawn as the complement of the two '
             'target arms. The bases shown at degenerate N positions of the reader and decoder are '
             'the matched pool members, and the decoder positions outside the reporter contact '
             'remain unassigned.'),
        '<h2>From adjacent RNA-bound probes to an imaged rolony</h2>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("sedal_imaging_complex", "hybridized_probes"),)),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>In situ sequencing readout</h2>',
        panel(image.state.rows(), cls="long",
              caption="INFERRED — Actb cycle 4. Reader R4 and decoder 2base_F3 (Alexa 488) "
                      "ligate across the internal CC pair."),
        sp.read_spec_table((sp.read_spec("Sequencing output", "6 imaging cycles",
            "Five-base Actb code CACCG bounded by two G bases", "include"),),
            "The original mouse visual-cortex experiment used two-base SEDAL encoding."),
        table(("Image", "Positions in the optical window", "Decoded rolony bases",
               "Reading probe", "Matching decoder", "Dye"), cycle_rows),
        '<p>Each image records a color class shared by four dinucleotides. The known first G '
        'and the shared base between successive cycles determine the decoded pairs. The final G '
        'checks the resulting code. Formamide strips the reporter between images. '
        'The spot’s position locates the transcript in the tissue.</p>',
        sequencing_limitation(plan),
        info('Published discrepancy: Table S2 prints reading probes R1 '
             '(/5Phos/ATACACTAAAG) and R2 (/5Phos/CATACACTAAA) without the 3′ inverted dT '
             'carried by R3–R6, whereas the Fig. S3A legend describes every reading probe '
             'with a 3′ inverted dT. The cycle-4 model uses R4, which carries it in both sources. '
             'Whether the ordered R1 and R2 were blocked is unresolved.'),
        '</section>',
        '<details><summary>Paired SNAIL recognition and probe topology</summary>',
        info('Published discrepancy: the probe-design methods give 20–25 nt target half-lengths, '
             'while Fig. S1A gives 19–25 nt per arm. The 160-gene, 1020-gene and Fig. S3 rows of '
             'Table S1 have 19–25-nt target arms on both probes, so the model follows the table.'),
        panel(graph.materials["hybridized_probes"].state.rows(), cls="long"),
        M.SNAIL_TOPOLOGY.folded_panel(
            'The primer probe supplies the splint and the RCA primer. Both padlock ends dock on it.'),
        '</details>',
        '<details><summary>Original cycle 4 ligation example</summary>',
        panel(M.sedal_scene(M.WORKED_OPTICAL_EXAMPLE).rows(), cls="long",
              caption="Supplementary Fig. S3A/H illustration with the GGTTATG register"),
        '</details>',
        '<details><summary>Alternative thick-tissue route</summary>',
        '<p>The supplementary thick-tissue procedure embeds and digests before ligation '
        'and rolling-circle amplification and uses 5′-amino primer probes and one-base decoders.</p>',
        '</details>',
        '<p class="research-notes"><a href="01_starmap.html">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
