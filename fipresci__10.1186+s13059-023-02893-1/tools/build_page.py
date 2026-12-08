#!/usr/bin/env python3
"""Build the diagram-centric FIPRESCI chemistry page."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import fipresci as F
import seqprimers as sp
from chemdraw import annotation_rows, oligo, panel, protocol_graph_panels, strand_row
from page import head, info

OUT = HERE.parent / "fipresci.html"


def oligos() -> str:
    rows = [
        oligo("Round-1 indexed Tn5 top", F.indexed_tn5_top()),
        oligo("Tn5 ME bottom", [F.seg("ME reverse complement", F.nx.ME_RC, "me")],
              mods="/5Phos/", three="-/3ddC/-3'"),
        oligo("10x 5-prime gel-bead TSO", F.bead_tso()),
        oligo("S5R-P5 enrichment primer", [F.seg("P5", F.il.P5, "p5"),
                                            F.seg("Read-1 tail", F.S5R_TAIL, "r1")]),
        oligo("S-P7 sample-index primer", [F.seg("P7", F.il.P7, "p7"),
                                            F.seg("i7", F.SAMPLE_INDEX_OLIGO, "cbc"),
                                            F.seg("TruSeq Read 2", F.il.TRUSEQ_READ2, "r2")],
              three="-s-T-3'"),
    ]
    return "<seq>" + "".join(rows) + "</seq>"


def construction() -> str:
    lib = F.final_library()
    return f'''<h3>First-strand cDNA</h3>
{panel([strand_row([F.seg("first-strand cDNA", "X" * 28, placeholder=True),
                    F.seg("untemplated C", "CCC")])], cls="small",
       caption="No TSO is present yet; reverse transcriptase leaves the 3' C tail used in droplets.")}
<h3>Indexed tagmentation</h3>
{panel(F.hybrid_tagment_scene().rows(), cls="small",
       caption="A homodimeric Tn5 adaptor installs the 6-nt round-1 barcode and TruSeq Read-2 handle.")}
<h3>Gel-bead template switch oligo</h3>
{panel([strand_row(F.bead_tso()), *annotation_rows(F.bead_tso())], cls="small",
       caption="The 16-nt droplet barcode and 10-nt UMI form the second cell index on the transcript's 5' fragment.")}
<h3>Selected 5′ transcript fragment</h3>
{panel([*F.final_scene().rows(), *annotation_rows(lib)], cls="small",
       caption="Only the 5'-terminal transcript fragment carries both the indexed Tn5 end and the droplet TSO end.")}'''


def main() -> None:
    graph = F.protocol_graph().require_publishable()
    plan = graph.sequencing["cleaned_library"]
    page = "\n".join([
        head("FIPRESCI library chemistry"),
        '<div class="wrap" data-protocol-complete="true">',
        '<h1>FIPRESCI — plate-indexed hybrid tagmentation plus 10x 5′ barcoding</h1>',
        '<p>Profile cellular RNA with a cell identifier assembled from a plate barcode and a '
        'droplet barcode. <a href="https://doi.org/10.1186/s13059-023-02893-1">'
        'Luo et al. (2023)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 starts with the 16-base droplet barcode and 10-base UMI, then enters the '
        'transcript’s 5′ region. Read 2 starts with the six-base well barcode. The separate '
        'i7 sequence identifies the library sample in the illustrated Illumina layout.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths, plan.read_uses,
                              acquired_roles=plan.acquired_roles),
        panel(F.final_scene().rows(), cls="long",
              caption="Selected transcript 5′ fragment carrying both cell-index components "
                      "and the PCR-supplied sample index."),
        '<p>The article’s Results and Methods name different cell lines in the three-line '
        'benchmark. That identity is unresolved and does not determine the molecular path.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>In-cell reverse transcription produces a hybrid with a terminal cDNA C tail. '
        'Well-indexed tagmentation adds the first cell identifier before droplet '
        'template switching adds the second cell identifier and the UMI. '
        'Biotin-directed enrichment and final PCR retain the dual-marked fragment.</p>',
        protocol_graph_panels(graph, cls="long", collapse_precursors=True,
                              first_view=(("library", "rna_cdna_hybrids"),)),
        '<details><summary>Calculated sequencing-primer placement</summary>',
        sp.section(plan.library, plan.primers, heading="Sequencing primers",
                   required_roles=plan.acquired_roles, read_lengths=plan.read_lengths,
                   read_uses=plan.read_uses, show_read_content=False),
        '</details>',
        '<details><summary>Oligo orders</summary>', oligos(), '</details>',
        '<details><summary>Supporting molecular diagrams</summary>', construction(), '</details>',
        '<details><summary>Original benchmark cell-line discrepancy</summary>',
        info('The Results paragraph "FIPRESCI validation" names HEK293T, Jurkat and K562. '
             'The proof-of-concept Methods, Fig. 1e–f legend, Supplementary Table 3 '
             'and Supplementary file 6 name HEK293(T), HeLa and K562. The '
             '<a href="https://doi.org/10.1186/s13059-023-02944-7">publisher correction</a> '
             'restores lost layers in Fig. 1. The middle benchmark cell line remains unresolved.'),
        '</details>',
        '<p class="research-notes"><a href="01_fipresci.html">Research notes</a></p>',
        '</div>',
    ])
    OUT.write_text(page, encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
