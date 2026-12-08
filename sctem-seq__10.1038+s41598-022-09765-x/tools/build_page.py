#!/usr/bin/env python3
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
import seqprimers as sp
from batch_page import oligo_rows
from chemdraw import duplex_rows, panel, protocol_graph_panels, strand_row
from page import head, info
from protocol_graph import AnnotationSlot
from protocol_views import assemble_page

OUT = HERE.parent / "sctem-seq.html"


def render() -> str:
    graph = chem.protocol_graph()
    dna = graph.sequencing["dna_sequencing_pool"]
    rna = graph.sequencing["rna_sequencing_pool"]
    unpaired = tuple(segment.name + "'" for segment in dna.library if segment.is_role_token())
    dna_reads = tuple(
        sp.read_spec(role, dna.read_lengths.get(role), content, dna.read_uses[role])
        for role, content in (
            ("Read 1", "Alu CpG interval and internal well index"),
            ("Index 1 (i7)", "Outer Illumina pool index"),
            ("Index 2 (i5)", "Outer Illumina pool index"),
            ("Read 2", "Alu CpG interval and opposite internal well index"),
        )
    )
    rna_reads = tuple(
        sp.read_spec(role, rna.read_lengths.get(role), "Transcript-derived cDNA", rna.read_uses[role])
        for role in rna.acquired_roles
    )
    rna_library = graph.materials["rna_library"].state
    return assemble_page(graph, (
        head(chem.TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{chem.TITLE}</h1>', info(chem.SOURCE), info(chem.SUMMARY),
        f'<p class="research-notes"><a href="{chem.NOTES}">Research notes</a></p>',
        AnnotationSlot.INTRO, '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Targeted genomic DNA · MiSeq</h3>',
        sp.read_spec_table(dna_reads, dna.limitation),
        panel(duplex_rows(dna.library, label="library", unpaired=unpaired),
              caption="Second-generation SINE Alu well A1 example. "
                      "The two internal well indexes are separate from the outer pool indexes."),
        '<h3>Matched transcriptome · NextSeq</h3>',
        sp.read_spec_table(rna_reads, rna.limitation),
        panel([strand_row(rna_library, prefix="", suffix="")],
              caption="Matched transcriptome library regions. Library ends and primer contacts remain open."),
        AnnotationSlot.SEQUENCING,
        AnnotationSlot.BEFORE_WORKFLOW, '<h2>How the two libraries are made from one cell</h2>',
        info("The Alu primers add well indexes to bisulfite-converted DNA before pooled PCR adds "
             "the outer Illumina indexes. The matched RNA follows a separate Smart-seq2 cDNA "
             "route with inferred Nextera XT library finishing."),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("te_amplicons", "converted_dna"),
            ("dna_library", "pooled_amplicons"),
            ("rna_switched_cdna", "rna_branch"),
            ("rna_tagged_cdna", "rna_purified_cdna"),
            ("rna_xt_indexed", "rna_xt_neutralized"),
        )),
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Oligo orders, Alu scope and matched-RNA evidence</summary>',
        f'<div class="caveat">{chem.CAVEAT}</div><seq>', *oligo_rows(chem.oligos()),
        '</seq></details>', '</div>',
    ))


if __name__ == "__main__":
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT}")
