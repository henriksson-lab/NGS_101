#!/usr/bin/env python3
"""Build the default DMS-seq workflow and readout."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from batch_page import oligo_rows
from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

OUT = HERE.parent / "dms-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    workflow = workflow_from_protocol_graph(
        graph, "library_submitted", stop_steps={"rna_size_precipitate"},
        omit_unchanged={"ligation_gel_elute", "ligation_gel_precipitate", "recover_stop_cdna"},
    )
    observed = (
        f'<p>The ligation stock has {chem.LINKER_STOCK_BASES} nucleotides including terminal ddC. '
        f'The stored reads show the {len(chem.DMS_LINKER.top)} bases preceding that block, then '
        f'an eight-base interval <code>{chem.POST_LINKER_WINDOW}</code>. '
        f'All {sum(chem.POST_LINKER_COUNTS)} reads that have at least '
        '25 bases before the linker and room for that eight-base overlap carry this sequence. '
        'Five other 50-base reads contain the complete linker followed by '
        f'<code>{chem.P7_READ_THROUGH}</code>. '
        f'Those 50-base reads can have at most {chem.MAX_PREFIX_BEFORE_OBSERVED_LINKER} bases before '
        'the linker, below the selected 25–45-base cDNA extension.</p>'
        '<p>The full 21-base match is complementary to both the linker-side interval of the '
        'older Ingolia RT primer and its reverse PCR primer. The ordered yeast primers, '
        'the occupied sequencing-primer site and any index remain open. The outer ends '
        'are drawn inferred from the standard Illumina P7 and P5/TruSeq Read 1 sequences and the cited Ingolia 2012 primers. '
        f'<a href="{chem.INGOLIA_2011_PDF}">Ingolia 2011, Supplementary pp. S2–S3</a></p>'
        '<p>The archive lists an original file named '
        f'<code>{chem.ORIGINAL_RUN_FILENAME}</code> for the displayed replicate. '
        f'The second yeast replicate uses the same prefix in <code>{chem.REPLICATE_2_FILENAME}</code>. '
        'The record leaves the physical index, strand orientation and index acquisition open. '
        f'<a href="{chem.RUN_XML_URL.replace("&", "&amp;")}">Replicate 1 archive record</a> · '
        f'<a href="{chem.REPLICATE_2_RUN_XML_URL.replace("&", "&amp;")}">Replicate 2 archive record</a></p>'
    )
    return "\n".join([
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE),
        '<p>Reverse-transcription stops in the selected in-vivo yeast library report '
        'DMS accessibility.</p>',
        '<details><summary>Yeast probing and recovery of 60–70-nt RNA</summary>',
        f'<p>{chem.CAVEAT}</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "rna_size_recovered")),
        '</details>',
        '<h2>From the recovered RNA fragment to a library of cDNA stops</h2>',
        '<p>The linker-tagged RNA and the new cDNA leave reverse transcription together. '
        'The gel band retains the stopped cDNA. That strand closes into a circle and supplies '
        'the stop-derived interval of the final duplex during library PCR.</p>',
        workflow_panel(workflow),
        SequencingReadout(
            "library_submitted", caption=chem.PARTIAL_LIBRARY_CAPTION,
            note="Read 1 starts at the stop-derived end of the insert. The GEO record gives CASAVA 1.7 "
                 "base calling. The yeast analysis aligns the first 25 stored bases to ribosomal RNA "
                 "first and sends the remaining reads to genome alignment. The reported coordinate "
                 "identifies the modified A or C where reverse transcription stopped. "
                 "The sequencing-primer contact is inferred as the standard TruSeq Read 1 site; the terminal arms are inferred, not Rouskin-ordered.",
            reads=(SourceRead("Read 1", None, "Stop-derived sequence for mapping RNA accessibility",
                              "include"),),
            after_html=observed,
        ).render(graph),
        '<details><summary>RNA outside the selected gel band and original cDNA circles</summary>',
        panel(graph.materials["cdna_size_excluded"].state.rows(),
              caption="RNA–DNA-linker template outside the selected cDNA fraction"),
        '<p>PCR copies the circularized cDNA. The later fate of the original circles remains open.</p>',
        panel(graph.materials["pcr_original_circles"].state.rows(),
              caption="Possible original circles after PCR"),
        '</details>',
        '<details><summary>Linker order and inferred RT contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '<seq>', *oligo_rows(chem.oligos()), '</seq>',
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        '</div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
