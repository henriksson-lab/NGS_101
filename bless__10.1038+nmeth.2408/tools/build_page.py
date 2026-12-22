#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, assemble_page
from seqprimers import read_spec, read_spec_table

OUT = HERE.parent / "bless.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    tagged_insert = graph.materials["kit_input"]
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>The proximal tag identifies a native DNA break in fixed nuclei. {chem.SOURCE}</p>',
        '<h2>Retained molecular route</h2>',
        '<p>A proximal tag labels an existing break before fragmentation. After affinity '
        'selection, a distal tag marks the fragmentation end. Both tags survive release '
        'and amplification. The guide-based finishing example shows how the tagged insert '
        'can acquire the outer sequencing arms.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("retained_hiseq_library", "repaired_breaks"),)),
        SequencingReadout(
            "retained_hiseq_library", caption="Inferred paired-end library for the N1/N2 HiSeq preparation",
            note="The compatible TruSeq arms follow the guide-based reconstruction. Supplementary "
                 "Table 1 reports paired-end acquisition for N1/N2. The paper does not report the index assigned to each sample.",
            reads=(SourceRead("Read 1", None, "End tag and adjacent genomic DNA", "extract_then_include"),
                   SourceRead("Read 2", None, "Opposite end tag and adjacent genomic DNA", "extract_then_include")),
        ),
        '<details><summary>Untreated HeLa sequencing and the tagged pre-library insert</summary>',
        '<p>The untreated HeLa samples C1 and C2 used Genome Analyzer II and C3 and C4 used '
        'HiSeq 2000, each in single-end mode. The reported break is the genomic junction '
        'next to the proximal tag. The distal tag identifies a fragmentation end. '
        'Supplementary Table 1 does not report read lengths or index reads.</p>',
        read_spec_table((
            read_spec("Read 1", "not reported",
                      "Proximal or distal 11-nt end tag and adjacent genomic DNA",
                      "extract_then_include"),
        ), "Untreated HeLa C1–C4, Supplementary Table 1 and Illumina data analysis. "
           "Select the proximal-tagged sequence for break-end mapping."),
        panel(tagged_insert.state.rows(), cls="long",
              caption="Retained genomic insert with its proximal and distal tags, before "
                      "sequencing-kit adapter installation."),
        '</details>',
        '<details><summary>Hairpin and initial linker-primer references</summary>',
        chem.PROXIMAL_TOPOLOGY.folded_panel(
            "Published L1 proximal adaptor: a 42-bp stem surrounding the seven-base loop. "
            "The internal biotin-dT lies in that loop and is retained in the selectable adaptor."),
        chem.DISTAL_TOPOLOGY.folded_panel(
            "Published L3 distal adaptor: the same 42-bp stem and seven-base loop with its "
            "distinct terminal barcode. Both drawings retain the complete ordered sequence."),
        panel(chem.released_pcr_geometry().rows(),
              caption="P1 and P3 on the paired region retained after I-SceI release."),
        f'<p>{chem.CAVEAT}</p>',
        '<seq>',
        *oligo_rows(chem.oligos()),
        '</seq>',
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
