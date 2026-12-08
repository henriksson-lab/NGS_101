#!/usr/bin/env python3
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head
from protocol_graph import AnnotationSlot
from protocol_views import PrimerBindingSection, assemble_page
from seqprimers import read_spec, read_spec_table

OUT = HERE.parent / "bless.html"


def render_page():
    graph = chem.protocol_graph().require_publishable()
    tagged_insert = graph.materials["kit_input"]
    paired_library = graph.sequencing["retained_hiseq_library"].library
    unpaired = tuple(segment.name + "'" for segment in paired_library if segment.is_role_token())
    return assemble_page(graph, [
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p>The proximal tag identifies a native DNA break in fixed nuclei. {chem.SOURCE}</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The untreated HeLa samples C1 and C2 used Genome Analyzer II and C3 and C4 used '
        'HiSeq 2000, each in single-end mode. The reported break is the genomic junction '
        'next to the proximal tag. The distal tag identifies a fragmentation end. '
        'Acquired cycles and technical index reads remain open.</p>',
        read_spec_table((
            read_spec("Read 1", "unassigned",
                      "Proximal or distal 11-nt end tag and adjacent genomic DNA",
                      "extract_then_include"),
        ), "Untreated HeLa C1–C4, Supplementary Table 1 and Illumina data analysis. "
           "Select the proximal-tagged sequence for break-end mapping."),
        panel(tagged_insert.state.rows(), cls="long",
              caption="Retained genomic insert with its proximal and distal tags, before "
                      "sequencing-kit adapter installation."),
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        '<p>Label an existing break before fragmentation. After affinity selection, mark the '
        'fragmentation end with a different tag. The two tags persist on the insert during '
        'release and amplification. Outer sequencing-kit regions remain historical inference.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("kit_input", "repaired_breaks"),)),
        '<details><summary>Existing paired-end reference and calculated TruSeq contacts</summary>',
        panel(duplex_rows(paired_library, label="library", unpaired=unpaired),
              cls="long", caption=chem.FINAL_CAPTION),
        PrimerBindingSection("retained_hiseq_library", "Sequencing primer reference",
                             "Sequencing primers", intro_html=chem.SEQUENCING_INTRO),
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
        '</details>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p></div>',
    ])


if __name__ == "__main__":
    OUT.write_text(render_page(), encoding="utf-8")
    print(f"wrote {OUT}")
