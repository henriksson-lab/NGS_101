#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import seqprimers as sp
import telobait as M
from chemdraw import panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "pacbio-telobait.html"
TITLE = "PacBio telobait HiFi sequencing"
CITATION = ('Tham et al. 2023, <a href="https://doi.org/10.1038/s41467-023-35823-7">'
            'doi:10.1038/s41467-023-35823-7</a>.')
CAVEAT = ("The TeloBait paper shows paired AATT at the tag end of the closed library. "
          "The June 2020 and August 2021 PacBio guides clip single-stranded overhangs before "
          "repair and tailing. That operation would remove AATT from the released EcoRI end. "
          "The study's preparation revision and exact end-processing reaction remain open.")
HAIRPIN_CAVEAT = ("INFERRED caps: the paper names SMRTbell Express Template Prep Kit 2.0 but "
                  "prints no hairpin. Both caps are drawn as the standard SMRTbell overhang "
                  "hairpin with a 3′ dT, the established PacBio sequence used for this unmodified "
                  "kit chemistry. The dA/dT contacts and the hairpin bases are inferred.")


def render():
    graph = M.protocol_graph()
    library = graph.materials["library"]
    plan = graph.sequencing[library.id]
    if plan.library.top() != library.chemical_state.pass_sequence:
        raise ValueError("the representative SMRTbell must match the modeled sequencing pass")
    observed_bait = M.FIGURE_S3_TAIL[:-len(M.ECORI.overhang)]
    observed_flank = M.FIGURE_S3_TAIL[len(observed_bait):]
    wi38_deposit_links = ' · '.join(
        f'<a href="{url.replace("&", "&amp;")}">{accession}, {spots:,} spots</a>'
        for _, accession, url, spots in M.WI38_EXPERIMENTS
    )
    return assemble_page(graph, (
        head(TITLE),
        '<div class="wrap" data-protocol-complete="true" '
        f'data-check-reaction-output-sequence="true"><h1>{TITLE}</h1>',
        '<p class="research-notes"><a href="01_pacbio-telobait.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(CITATION),
        '<p>TeloBaits enrich native chromosome ends from cultured human cells for '
        'PacBio HiFi sequencing. The workflow shows the published F01 and RsaI examples. '
        'The matched WI38 archive identifies the sequencing output.</p>',
        '<h2>How the native chromosome end gets a sequenceable tag</h2>',
        '<p>The barcode and biotin travel on the same bait. Biotin captures the tagged '
        'chromosome end on beads. The Methods put T4 gap filling on the beads, while '
        'the Results describe gap filling before capture.</p>',
        f'<p class="caveat">{CAVEAT}</p>',
        f'<p class="caveat">{HAIRPIN_CAVEAT}</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("tagged_telomeres", "genomic_dna"),
            ("captured", "tagged_telomeres"),
            ("gap_filled", "captured"),
            ("released", "gap_filled"),
            ("paired_ecori_end", "released"),
            ("tailed", "paired_ecori_end"),
            ("closed_library", "tailed"),
            ("library", "closed_library"),
        )),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(library.state, cls="long",
              caption="INFERRED — Representative closed template with the paired EcoRI boundary "
                      "drawn in Figure 1a. Both caps are the standard SMRTbell overhang hairpin "
                      "(inferred). The Sequencing Primer V4 contact is an inferred standard PacBio primer."),
        sp.read_spec_table([
            sp.read_spec("Sequencing output", "variable",
                         "Polymerase reads across both insert strands. A HiFi consensus contains "
                         "the subtelomere, telomeric repeats and inline 8-base TeloBait barcode.",
                         "extract_then_include"),
        ], plan.limitation),
        f'<p>The published HiFi consensus example ends in '
        f'<code>{observed_bait}<strong>{observed_flank}</strong></code>. '
        'The retained AATT supports the illustrated insert boundary. '
        'The authors leave the example’s sample and run unassigned, so its WI38 origin '
        'and its exact end-processing reaction remain unresolved. '
        f'<a href="{M.SUPPLEMENT_URL}">Supplementary Fig. S3</a></p>',
        '<p>Telomap orients the HiFi insert by the capture oligo. The panel shows '
        'the measured telomere interval and the inline F01 barcode.</p>',
        panel(M.telomap_orientation().rows(), cls="long",
              caption="Illustrative insert window in Telomap orientation.").replace(
                  "<svg ", '<svg data-chem-reference="true" ', 1),
        '<p>The two archived WI38 libraries share the July 2021 movie and ENA labels '
        'them Sequel. Each replicate has one submitted HiFi BAM. Supplementary Data 1 gives '
        '8,008,939 sequencing ZMWs for the cultured-cell run. The records leave the SMRT Cell '
        'configuration and guide revision unstated; the primer is inferred as V4 from the Sequel label. ' + wi38_deposit_links + '</p>',
        AnnotationSlot.SEQUENCING,
        '</section>',
        '<details><summary>Capture-order evidence and the PacBio kit comparison</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        f'<p>PacBio shows a T-overhang on the unbarcoded v3 adapter and an A/T pair at '
        f'each ligation junction. <a href="{M.LARGE_INSERT_GUIDE}#page=7">February 2019 training</a></p>',
        f'<p><a href="{M.LOW_INPUT_GUIDE}">June 2020 low-input guide</a> · '
        f'<a href="{M.KIT_GUIDE}">August 2021 guide</a></p>',
        '</details>',
        '<details><summary>Inferred Sequencing Primer V4 contact</summary>',
        panel(M.v4_primer_reference().rows(), caption="The paired window is calculated from "
              "the printed primer order. It lies in the loop of the inferred standard hairpin; the study does not name its primer."),
        f'<p>The June 2020 low-input guide names V4 for the original Sequel diffusion '
        f'example. <a href="{M.V4_SOURCE}">PacBio slide 14</a> prints the same primer '
        'beside a separate barcoded adapter design. The April 2021 HiFi checklist '
        'changed to Primer v5. PacBio identifies the v5 stock as 102-023-300. '
        'The study does not name its primer; the model draws V4 because both WI38 runs are archived as Sequel. '
        '<a href="https://pacbio.cn/wp-content/uploads/SDS-Sequencing-Primer-v5.pdf">'
        'PacBio Primer v5 safety data sheet, Rev. 01</a></p>',
        '</details></div>',
    ), collapse_detail_views=True)


def main():
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
