#!/usr/bin/env python3
"""Build the diagram-centric ASTAR-seq chemistry page."""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import astar as A
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, annotation_rows,
                      complement_segments, duplex_rows, oligo, panel, workflow_panel)
import illumina as il
import nextera as nx
from page import head, info
import seqprimers as sp
from protocol_graph import AnnotationSlot
from protocol_views import WorkflowSection, assemble_page

OUT = HERE.parent / "astar-seq.html"


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def oligos() -> str:
    rows = [
        oligo("Biotin oligo-dT (C1-P2-T31)",
              [seg("handle", A.C1_HANDLE, "tso"), seg("CG", A.C1_DT_SPACER),
               seg("T31", "T" * A.C1_DT_LEN)], mods=A.C1_DT_MOD),
        oligo("RNA template-switching oligo (C1-P2-RNA-TSO)",
              [seg("handle", A.C1_HANDLE, "tso"), seg("rGrGrG", "rGrGrG", placeholder=True)],
              mods="all-ribo"),
        oligo("Biotin C1 PCR primer (C1-P2-PCR-2)",
              [seg("handle", A.C1_PCR, "tso")], mods=A.C1_PCR_MOD),
        oligo("ATAC adaptor 1 / qPCR primer", [seg("s5", nx.S5, "s5"), seg("ME", nx.ME, "me")]),
        oligo("ATAC adaptor 2 / qPCR primer", [seg("s7", nx.S7, "s7"), seg("ME", nx.ME, "me")]),
        oligo("v2_Ad1.N i5 indexing primer",
              [seg("P5", il.P5, "p5"), seg("i5", "N" * A.INDEX_LEN, "cbc", placeholder=True),
               seg("s5", nx.S5, "s5"), seg("ME prefix", nx.ME[:10], "me")]),
        oligo("v2_Ad2.N i7 indexing primer",
              [seg("P7", il.P7, "p7"), seg("i7 as ordered", "N" * A.INDEX_LEN, "cbc", placeholder=True),
               seg("s7", nx.S7, "s7"), seg("ME prefix", nx.ME[:7], "me")]),
    ]
    return "<h2>Key oligos</h2>\n<seq>\n" + "\n".join(rows) + "\n</seq>"


BODY = "XXXXXXXX...XXXXXXXX"


def tagmentation_scene() -> Scene:
    """Representative s5/s7 product with the two 9-nt gaps still open."""
    g = nx.TAGMENTATION_GAP
    top = [seg("s5", nx.S5, "s5"), seg("ME-L", nx.ME, "me"),
           seg("top gap-facing", "X" * g, placeholder=True),
           seg("genomic core", BODY, placeholder=True)]
    bottom = [seg("s7", nx.S7, "s7"), seg("ME-R", nx.ME, "me"),
              seg("bottom gap-facing", "x" * g, placeholder=True),
              *complement_segments([top[-1]])]
    sc = Scene()
    sc.strand("top", top, label="DNA")
    sc.anneal("bottom", bottom, to="top", pair=("genomic core'", "genomic core"), label="DNA")
    sc.anneal("left ME'", complement_segments([top[1]], suffix=""), to="top",
              pair=("ME-L", "ME-L"), label="")
    sc.anneal("right ME'", complement_segments([bottom[1]], suffix=""), to="bottom",
              pair=("ME-R", "ME-R"), label="", above=True)
    sc.mark("top", "top gap-facing", "9-nt gap opposite this end")
    sc.mark("bottom", "bottom gap-facing", "9-nt gap opposite this end")
    return sc


def rt_scenes() -> tuple[Scene, Scene]:
    mrna = [seg("body", BODY, placeholder=True), seg("poly(A)", "A" * A.C1_DT_LEN)]
    primer = [seg("handle", A.C1_HANDLE, "tso"), seg("CG", A.C1_DT_SPACER),
              seg("dT", "T" * A.C1_DT_LEN)]
    first = [*primer, *complement_segments([mrna[0]]), seg("CCC", "CCC", "tso")]

    p = Scene()
    p.strand("mRNA", mrna)
    p.anneal("biotin oligo-dT", primer, to="mRNA", pair=("dT", "poly(A)"),
             mod5="biotin")
    p.arrow("biotin oligo-dT", "SuperScript IV")

    sw = Scene()
    sw.strand("mRNA", mrna)
    sw.anneal("first-strand cDNA", first, to="mRNA", pair=("dT", "poly(A)"),
              mod5="biotin")
    sw.anneal("all-RNA TSO", [seg("TSO handle", A.C1_HANDLE, "tso"),
                               seg("GGG", "GGG", "tso")],
              to="first-strand cDNA", pair=("GGG", "CCC"), above=True)
    sw.arrow("first-strand cDNA", "template switch")
    return p, sw


def cdna_pcr_scene() -> Scene:
    con = A.c1_cdna()
    sc = Scene()
    sc.strand("top", list(con), label="cDNA", mod5="biotin")
    sc.anneal("bottom", complement_segments(list(con)), to="top",
              pair=("C1 handle, oligo-dT end'", "C1 handle, oligo-dT end"),
              label="cDNA", mod5="biotin")
    sc.labels("top")
    return sc


def separated_scene() -> Scene:
    con = A.c1_cdna()
    sc = Scene()
    sc.strand("released strand", [replace(s, inferred=True) for s in complement_segments(list(con))], label="RNA-side cDNA")
    sc.note("released strand", "INFERRED: this strand-specific heat-release model requires the full off-IFC Methods PDF")
    return sc


def final_panel(lib, caption: str) -> str:
    sc = Scene.duplex(lib.segments)
    sc.strands["top"].label = sc.strands["bottom"].label = ""
    return panel([*sc.rows(), *annotation_rows(lib)], caption=caption)


def steps() -> str:
    prime, switch = rt_scenes()
    atac = A.atac_library()
    rna = A.rna_library()
    return f'''<h2>Library generation</h2>
<h3>(1) Lyse and tagment chromatin in each C1 chamber</h3>
{panel(tagmentation_scene().rows(), cls="small", caption="Tn5 inserts s5/ME or s7/ME ends at accessible genomic DNA. The representative amplifiable product is shown before gap fill.")}

<h3>(2) Stop Tn5, anneal the biotin oligo-dT, then reverse-transcribe</h3>
{panel(prime.rows(), cls="small", caption="EDTA stops Tn5. MgCl2 is then supplied with the RT mix; the unanchored T31 primer can anneal within the poly(A) tract.")}
{panel(switch.rows(), cls="small", caption="MMLV adds CCC at the RNA 5' end; the all-RNA TSO's GGG pairs there and contributes the same C1 handle as the oligo-dT primer.")}

<h3>(3) Five cycles of on-chip PCR add biotin to both cDNA strands</h3>
{panel(cdna_pcr_scene().rows(), caption="The single C1 handle primer amplifies between the two terminal handle copies. ATAC fragments lack this handle and are not amplified.")}

<h3>(4) Streptavidin separates the modalities</h3>
{panel(separated_scene().rows(), cls="small", caption="INFERRED — the preprint supplement, lines 1618–1621, confirms cDNA elution in water at 90 °C for 10 min. It does not identify the released strand, so the drawn non-biotinylated strand remains a provisional molecular interpretation. The full later publisher off-IFC Methods could not be checked.")}

<h3>(5a) ATAC-DNA: gap-fill and index PCR</h3>
{final_panel(atac, "One s5/s7 ATAC product after PCR with a per-cell v2_Ad1.N / v2_Ad2.N index pair.")}

<h3>(5b) cDNA: finish amplification, retagment, and Nextera XT index PCR</h3>
{final_panel(rna, "The separated full-length cDNA is tagmented anew. Only an s5/s7 fragment becomes a dual-indexed RNA library molecule.")}
'''


def read_scene(lib, primer, arrow: str) -> str:
    hit = sp.locate(lib, primer)
    if hit is None:
        raise ValueError(f"{primer.name} does not land")
    sc = Scene.duplex(list(lib), label="")
    if primer.role == "Read 1":
        pseg = [seg("s5 primer", nx.S5, "s5"), seg("ME primer", nx.ME, "me")]
        sc.anneal("primer", pseg, to="bottom", pair=("s5 primer", "s5'"))
    elif primer.role == "Read 2":
        pseg = [seg("s7 primer", nx.S7, "s7"), seg("ME primer", nx.ME, "me")]
        sc.anneal("primer", pseg, to="top", pair=("s7 primer", "s7'"), above=True)
    else:
        raise ValueError(f"no read drawing for {primer.role}")
    sc.arrow("primer", arrow)
    return panel(sc.rows(), cls="small")


def sequencing(graph) -> str:
    atac_plan = graph.sequencing["atac_library"]
    rna_plan = graph.sequencing["rna_library"]
    atac, rna = atac_plan.library, rna_plan.library
    return f'''<h2 id="sequencing-readout">Sequencing readout</h2>
{info("The ATAC library uses paired 50-base reads and the RNA library paired 101-base reads. The chamber’s dual-index pair identifies the cell. The index cycle counts remain unassigned.")}
<h3>ATAC read layout</h3>
{sp.read_content_table(atac, atac_plan.primers, atac_plan.read_lengths,
    read_uses=atac_plan.read_uses, acquired_roles=atac_plan.acquired_roles,
    unassigned_roles=atac_plan.unassigned_roles, read_length_basis=atac_plan.read_length_basis)}
{final_panel(atac, "Accessible genomic DNA between the Nextera ends. The paired indexes identify its C1 chamber.")}
<h3>RNA read layout</h3>
{sp.read_content_table(rna, rna_plan.primers, rna_plan.read_lengths,
    read_uses=rna_plan.read_uses, acquired_roles=rna_plan.acquired_roles,
    unassigned_roles=rna_plan.unassigned_roles, read_length_basis=rna_plan.read_length_basis)}
{final_panel(rna, "Transcript-derived cDNA between the Nextera ends. The paired indexes identify the same C1 chamber.")}
<details><summary>Computed read directions and Nextera primer positions</summary>
<h3>ATAC Read 1 and Read 2</h3>
{read_scene(atac, sp.NEXTERA["R1"], "Read 1 into accessible genomic DNA")}
{read_scene(atac, sp.NEXTERA["R2"], "Read 2 into the opposite end")}
<h3>RNA Read 1 and Read 2</h3>
{read_scene(rna, sp.NEXTERA["R1"], "Read 1 into cDNA")}
{read_scene(rna, sp.NEXTERA["R2"], "Read 2 into the opposite end")}
{sp.section(atac, atac_plan.primers, heading="Nextera primer positions",
    intro="The ATAC and RNA libraries share this adapter geometry.",
    required_roles=atac_plan.required_roles, read_lengths=atac_plan.read_lengths,
    read_uses=atac_plan.read_uses, unassigned_roles=atac_plan.unassigned_roles,
    read_length_basis=atac_plan.read_length_basis, show_read_content=False)}
</details>'''


def material_rows(state):
    if isinstance(state, Construct):
        return duplex_rows(state, label=state.name)
    return state.rows()


def retained_routes(graph):
    atac_fraction = graph.materials["atac_fraction"]
    atac = Workflow(MolecularState("Unbound accessible genomic fragments",
                                   tuple(material_rows(atac_fraction.state))), track_graph=False)
    for endpoint, action, note in (
        ("filled_atac", "Fill gaps in the retained ATAC fragments",
         "The first tagmentation supplies the accessible DNA ends."),
        ("atac_library", "Index and recover the ATAC library",
         "Index PCR records the original chamber. Separate pooling and cleanup recover the finished ATAC library."),
    ):
        atac.react(action, material_rows(graph.materials[endpoint].state), note=note)
    bead_cdna = graph.materials["bead_cdna"]
    rna = Workflow(MolecularState("Streptavidin-bound biotinylated cDNA",
                                  tuple(material_rows(bead_cdna.state))), track_graph=False)
    for endpoint, action, note in (
        ("reamplified_cdna", "Recover and reamplify the separated cDNA",
         "Washing precedes heat release, off-chip PCR and cleanup. The strand form of the eluate remains unresolved."),
        ("rna_tagged", "Tagment the amplified transcript cDNA",
         "This second tagmentation supplies the RNA library’s own sequencing ends."),
        ("rna_library", "Index and recover the transcript library",
         "Index PCR records the chamber. The finished transcript library is recovered after cleanup."),
    ):
        rna.react(action, material_rows(graph.materials[endpoint].state), note=note)
    return [
        '<h3>Accessible genomic DNA</h3>',
        workflow_panel(atac, cls="long"),
        '<h3>Transcript-derived cDNA</h3>',
        workflow_panel(rna, cls="long"),
    ]


def main() -> None:
    graph = A.protocol_graph().require_publishable()
    OUT.write_text(assemble_page(graph, [
        head("ASTAR-seq library chemistry"),
        '<main class="wrap" data-protocol-complete="true"><h1>ASTAR-seq</h1>',
        '<p>Measure accessible chromatin and endogenous transcripts from one cell. '
        '<a href="https://doi.org/10.1101/gr.257840.119">Xing et al. (2020)</a>.</p>',
        sequencing(graph), AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular routes</h2>',
        '<p>The first tagmentation marks accessible DNA. On-chip cDNA amplification '
        'introduces biotin so streptavidin separates the two product classes.</p>',
        *retained_routes(graph),
        '<details><summary>Full chamber preparation and separate library workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Oligo orders, contacts and preparation source limits</summary>',
        f'<p>{A.SOURCE}</p>',
        '<p>The bioRxiv v1 preparation describes 5.5 µL of harvest reagent. The exact '
        'value and strand composition of the eluate in the published off-chip Methods '
        'remain unverified. The older archive is used only as labelled support for '
        'preparation already described in the published account.</p>',
        oligos(),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<p class="research-notes"><a href="01_astar-seq.html">Research notes</a></p></main>',
    ], collapse_detail_views=True), encoding="utf-8")
    print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
