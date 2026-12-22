#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from chemdraw import duplex_rows, panel, protocol_graph_panels
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "shape-seq.html"


def render():
    graph = chem.protocol_graph()
    plan = graph.sequencing["loaded_library"]
    variable = tuple(part.name + "'" for part in plan.library if part.is_role_token())
    return assemble_page(graph, (
        head(chem.TITLE),
        f'<div class="wrap" data-protocol-complete="true"><h1>{chem.TITLE}</h1>',
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        info(chem.SOURCE),
        '<p>The barcode experiment followed the wild-type <i>Bacillus subtilis</i> RNase P '
        'specificity domain. The drawing follows its barcoded transcripts, which carry a '
        '3′ assay cassette. The study also sequenced an unbarcoded wild-type transcript.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table([
            sp.read_spec("Read 1", plan.read_lengths["Read 1"],
                         "Four-base treatment handle, RT-primer interval, then the four-base cassette barcode", "include"),
            sp.read_spec("Read 2", plan.read_lengths["Read 2"],
                         "Enters from the ligated A_adapter_b end to locate the reverse-transcription stop", "include"),
        ], "Genome Analyzer IIx, paired 50-base reads. RRRY identifies treated RNA and YYYR "
           "identifies the solvent control. Both identifiers are inline in Read 1."),
        panel(duplex_rows(plan.library, label="SHAPE-Seq v1 read-site reference", unpaired=variable),
              cls="long", caption="Read 1 enters beside the treatment handle. Read 2 enters from the "
              "opposite end beside the cDNA stop. The RT-primer region is inferred from the printed cassette and the PCR primers from the matching Illumina PE adapters."),
        '<h2>How the cDNA records a stop and an identifier</h2>',
        '<p>Reverse transcription adds the treatment handle and copies the RNA cassette barcode. '
        'RNA hydrolysis leaves the cDNA available for adapter ligation. The ligated arm puts '
        'the stop at the opposite read entry before library amplification.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True, first_view=(
            ("stop_cdna", "heated_rna"), ("hydrolysed", "stop_cdna"),
            ("adapted", "cdna_precipitation_out"), ("library", "adapter_cleanup_out"),
        )),
        '<details><summary>Oligos, primer contacts and source differences</summary>',
        f'<p>{chem.CAVEAT}</p><p>{chem.FINAL_CAPTION}</p><p>{chem.SEQUENCING_ENDING}</p>',
        '<ul>' + ''.join(f'<li>{oligo}</li>' for oligo in chem.oligos()) + '</ul>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING,
        sp.section(plan.library, plan.primers, required_roles=plan.acquired_roles,
                   read_lengths=plan.read_lengths, show_read_content=False),
        '</details></div>',
    ), collapse_detail_views=True)


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
