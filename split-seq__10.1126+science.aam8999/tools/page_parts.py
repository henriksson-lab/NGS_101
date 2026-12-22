"""Individual sparse pages for SPLiT-seq and microSPLiT."""
from __future__ import annotations
import sys
import html
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import splitseq as S
import seqprimers as sp
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, annotation_rows,
                      duplex_rows, oligo, panel, protocol_graph_panels, strand_row, workflow_panel)
from page import head, info, table
from protocol_graph import AnnotationSlot
from protocol_views import SequencingReadout, SourceRead, render_annotations

PAPERS={"SPLiT-seq":("10.1126/science.aam8999","Rosenberg et al.","2018"),
        "microSPLiT":("10.1126/science.aba5257","Kuchina et al.","2021")}
def seg(n,t,g=None,**kw): return Segment(n,t,g,**kw)

def _splint_panels(graph):
    """Render the graph-owned splinted-ligation scenes for the SPLiT-seq rounds."""
    parts=['<h2>Splinted barcode ligations</h2>']
    for n in (2,3):
        geometry=graph.steps[f"ligate_round{n}"].geometry
        ready,sealed=geometry.scenes
        parts.append(panel(ready.rows(),cls="long",
                           caption=f"Round {n}, ligation-ready: {geometry.statement}"))
        parts.append(panel(sealed.rows(),cls="long",
                           caption=f"Round {n}, sealed junction on its linker (computed from Table S12)."))
    return "\n".join(parts)

def native_library_rows(library):
    unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
    return duplex_rows(library, label="library", unpaired=unpaired)


def native_retained_route(graph, library_rows):
    start = graph.materials["round1_cdna"]
    workflow = Workflow(MolecularState(start.label, (strand_row(start.state, prefix="5'-P "),)), track_graph=False)
    for endpoint, title, note in (
        ("round2_cdna", "Ligate the round-2 barcode",
         "The second well barcode joins the retained RT strand. A blocker sequesters residual "
         "unligated barcode before the cells are pooled."),
        ("round3_cdna", "Ligate the round-3 barcode",
         "The third barcode adds biotin, the UMI and the last part of the cellular identifier. "
         "Blocking precedes pooling and allocation to sublibraries."),
        ("sublibrary_lysate", "Release the barcoded cDNA from one sublibrary",
         "Lysis and crosslink reversal release the three-barcode material for capture."),
        ("captured_cdna", "Recover the biotinylated cDNA",
         "Streptavidin selects the cDNA carrying the round-3 oligo."),
        ("switched_cdna", "Retain the barcoded cDNA and add the opposite amplification handle",
         "The distal template-switch contact is inferred from the source orders."),
        ("amplified_cdna", "Amplify the three-barcode cDNA",
         "The first PCR cycles take place with the capture beads present. The beads are then removed "
         "and amplification continues to yield duplexes carrying the UMI and three cell barcodes."),
        ("cleaned_cdna", "Purify the amplified cDNA",
         "The barcode-bearing duplexes recovered from the preamp go into Nextera XT."),
        ("tagged_cdna", "Tagment the amplified cDNA",
         "A selected cut transfers S5 opposite the uncut round-3 end, preserving the UMI and barcode tract."),
    ):
        material = graph.materials[endpoint]
        state = material.state
        if isinstance(state, Construct):
            prefix = "5'-P " if endpoint == "round2_cdna" else "5'-biotin "
            rows = [strand_row(state, prefix=prefix)]
        else:
            rows = state.rows()
        workflow.react(title, rows, name=material.label, note=note)
    workflow.react("Add the sublibrary barcode by PCR", library_rows,
                   name=graph.materials["library"].label,
                   note="TSBC07 first copies the S5-bearing strand from its round-3 end. "
                        "N501 adds P5 and the fixed i5 on the reciprocal copy.")
    workflow.react("Recover the indexed duplex", library_rows,
                   name=graph.materials["recovered_library"].label,
                   note="The recovered PCR aliquot retains both terminal arms and the sublibrary index.")
    return workflow_panel(workflow, cls="long")


def render_page(protocol, *, graph_factory=None):
    doi,author,year=PAPERS[protocol]; micro=protocol=="microSPLiT"
    if micro:
        # Keep the published adapter transcription in the microSPLiT module.
        from microsplit_graph import (BC_0243_CORE, BC_0243_TOP, BC_0244_BOTTOM,
                                      BLOCKERS, SPLINTS, hexamer_round1)
    notes=("01_split-seq.html" if not micro else
           "../split-seq__10.1126+science.aam8999/01_split-seq.html")
    caveat=("Supplementary Table S12 supplies the barcoding oligos, splints, blocking "
            "strands and PCR primers. The published Supplementary Methods describe post-capture template "
            "switching and both amplifications. The inferred preamplification panels trace BC_0108 and "
            "BC_0062 from the template-switch product. The selected Nextera XT S5 transfer and the "
            "junction with the transcript are inferred from the published reaction and terminal orders."
            if not micro else
            "A mirrored copy of the authors' 2021 Supplementary Table S3 supplies the "
            "barcoding oligos, adapter duplex and terminal indexed PCR pair. The later 2024 "
            "protocol supplies BC_0062/BC_0108 cDNA-amplification primers. The original "
            "publisher Table S3 attachment remains inaccessible for byte comparison. "
            "TSBC07 is the representative sublibrary index below.")
    oligos=[oligo("round-1 oligo-dT primer",S.round1(protocol),mods="/5Phos/")]
    if not micro:
        oligos += [oligo("round-2 barcode oligo",S.round2(),mods="/5Phos/"),
                   oligo("round-3 barcode oligo",S.round3(),mods="/5Biosg/"),
                   oligo("BC_0215 round-2 splint",[seg("",S.SPLIT_LINK2)]),
                   oligo("BC_0216 round-2 blocker",[seg("",S.revcomp(S.SPLIT_LINK2))]),
                   oligo("BC_0060 round-3 splint",[seg("",S.SPLIT_LINK3)]),
                   oligo("BC_0066 round-3 blocker",[seg("",S.revcomp(S.SPLIT_LINK3))]),
                   oligo("BC_0127 template-switch oligo",[seg("",S.TSO_BODY,"tso"),
                                                              seg("","rGrG+G",placeholder=True)]),
                   oligo("BC_0062 cDNA PCR",[seg("",S.MICRO_PREAMP_FWD)]),
                   oligo("BC_0108 cDNA PCR",[seg("",S.MICRO_PREAMP_REV)]),
                   oligo("BC_0118 library PCR",[seg("",S.SPLIT_LIBRARY_FWD)]),
                   oligo("BC_0076 / TSBC07 library PCR",[seg("",S.SPLIT_LIBRARY_REV)])]
    if micro:
        oligos += [oligo("Round1_49 random-hexamer RT primer (1:2 with dT per well)",
                         list(hexamer_round1()),mods="/5Phos/"),
                   oligo("round-2 barcode oligo",S.round2(),mods="/5Phos/"),
                   oligo(f"{SPLINTS[2][0]} round-2 barcode linker",[seg("",SPLINTS[2][1])]),
                   oligo(f"{BLOCKERS[2][0]} round-2 blocking strand",[seg("",BLOCKERS[2][1])]),
                   oligo("round-3 barcode oligo",S.round3(),mods="/5Biosg/"),
                   oligo(f"{SPLINTS[3][0]} round-3 barcode linker",[seg("",SPLINTS[3][1])]),
                   oligo(f"{BLOCKERS[3][0]} round-3 blocking strand",[seg("",BLOCKERS[3][1])]),
                   oligo("template-switching oligo",[seg("",S.TSO_BODY,"tso"),
                                                       seg("","rGrG+G",placeholder=True)]),
                   oligo("BC_0062 cDNA PCR",[seg("",S.MICRO_PREAMP_FWD)]),
                   oligo("BC_0108 cDNA PCR",[seg("",S.MICRO_PREAMP_REV)]),
                   oligo("BC_0243 adapter top — terminal C*T phosphorothioate",
                         [seg("",BC_0243_TOP)]),
                   oligo("BC_0244 adapter bottom, written 5′ to 3′",
                         [seg("",BC_0244_BOTTOM)]),
                   oligo("BC_0027 library PCR",[seg("",S.MICRO_LIBRARY_FWD)]),
                   oligo("BC_0076 / TSBC07 library PCR",[seg("",S.MICRO_LIBRARY_REV)])]
    b1=S.barcoded_first_strand(protocol,1); b2=S.barcoded_first_strand(protocol,2)
    b3=S.barcoded_first_strand(protocol,3)
    r1=Construct([seg("transcript", "XXXXXXXX...",placeholder=True)])
    r2=Construct([seg("UMI", "N"*10,"umi",placeholder=True),
                  seg("barcode 3", "N"*8,"cbc",placeholder=True),
                  seg("link/barcode 2/barcode 1", "[LINK / BC2 / BC1]", "cbc",
                      placeholder=True,inferred=not micro)])
    rows=[("Read 1","transcript sequence"),
          ("Read 2","UMI, barcode 3, barcode 2, barcode 1"),
          ("Index","sublibrary barcode (round 4)")]
    graph=graph_factory() if graph_factory else S.graph_for(protocol)
    final = graph.materials["library"].state
    library_rows = None if micro else native_library_rows(final)
    wrap = '<div class="wrap" data-protocol-complete="true"' + (
        ' data-check-reaction-output-sequence="true"' if not micro else '') + '>'
    return "\n".join([head(f"{protocol} library chemistry"), wrap,
      f'<h1>{protocol} &mdash; split-pool ligation barcoding in fixed cells</h1>',
      f'<p class="research-notes"><a href="{notes}">Research notes</a></p>',
      info(f'Defining source: <a href="https://doi.org/{doi}">{author}, <i>Science</i> ({year})</a>.'),
      (f'<div class="caveat"><b>Sequence boundary.</b> {caveat}</div>' if micro else ''),
      (render_annotations(graph, AnnotationSlot.INTRO) if micro else ''),
      (f'<div class="caveat"><b>Source-version difference.</b> The mirrored 2021 '
       f'<i>Science</i> Table S3, General Oligonucleotides row BC_0243, prints '
       f'<code>{html.escape(BC_0243_CORE + "*T")}</code> and labels the asterisk '
       f'“phosphorothioated base.” The 2019 bioRxiv v2 Auxiliary Table line 14 and '
       f'2024 <i>Nature Protocols</i> Table 3 line 121 print the same bases as '
       f'<code>{html.escape(BC_0243_TOP)}</code> without the mark. This model uses the '
       f'2021 Table S3 terminal C*T modification. Whether the difference reflects a '
       f'version change or omitted notation is unresolved; the official 2021 publisher '
       f'attachment has not been compared byte for byte.</div>' if micro else ''),
      (f'<h2>Key oligos</h2><seq>{"".join(oligos)}</seq>' if micro else ''),
      ('<h2>Reaction workflow</h2>' + protocol_graph_panels(graph,cls="long") if micro else ''),
      (sp.diagram(final,S.MICRO_SEQ_PRIMERS) if micro else ''),
      ('<h2>Read layout</h2>' if micro else ''),
      (panel([strand_row(r1,prefix="Read 1  ",suffix=""),
              strand_row(r2,prefix="Read 2  ",suffix="")], cls="small",
             caption="Read lengths (Read 1 74 nt, Read 2 86 nt, index 6 nt) are from the 2019 bioRxiv v2 supplementary methods and the authors' 2024 <i>Nature Protocols</i> procedure (Read 1 74 nt or longer); the 2021 <i>Science</i> supplementary methods were not available.")
       if micro else ''),
      (table(("Read","Reports"),rows) if micro else ''),
      (sp.read_spec_table([
          sp.read_spec("Read 1", 74, "transcript sequence", "include"),
          sp.read_spec("Read 2", 86, "UMI, barcode 3, barcode 2, barcode 1", "extract"),
          sp.read_spec("Index 1 (i7)", 6, "sublibrary barcode (round 4)", "demultiplex"),
      ], "Read contents and primer landing sites are derived from Supplementary Table S3; "
         "cycle numbers are from the 2019 bioRxiv v2 supplement and 2024 protocol.") if micro else ""),
      ('' if micro else '<p><a href="#sequencing-readout">Sequencing readout</a></p>'
       '<h2>Retained molecular route</h2>'
       '<p>The first state is cDNA from a selected RT well carrying barcode 1. '
       'The reaction uses both oligo-dT and random hexamer primers. The diagram follows an oligo-dT cDNA. '
       'Fixed cells or nuclei are pooled and redistributed before each of the two splinted ligations. '
       'The round-3 oligo adds the UMI and biotin capture handle. Library PCR '
       'supplies the fourth sublibrary barcode.</p>'
       + native_retained_route(graph, library_rows)
       + '<details><summary>Full split-pool preparation and material outcomes</summary>'
       + protocol_graph_panels(graph, cls="long", collapse_precursors=True) + '</details>'),
      ('' if micro else '<details><summary>Splinted ligation junctions</summary>'
       + _splint_panels(graph) + '</details>'),
      ('' if micro else '<details><summary>Oligo orders and fourth-barcode source limits</summary>'
       + f'<p>{caveat}</p>' + render_annotations(graph, AnnotationSlot.INTRO)
       + f'<seq>{"".join(oligos)}</seq></details>'),
      ('' if micro else '<details><summary>Reciprocal library-PCR contact</summary>'
       + render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW) + '</details>'),
      ('' if micro else SequencingReadout(
          "recovered_library", caption="Inferred S5/barcode terminal product with representative TSBC07",
          note="The study reports paired-end MiSeq or NextSeq sequencing. The published text describes "
               "24 possible fourth-round PCR barcodes and 14 used in the brain experiment. "
               "The Supplementary Methods and Table S12 specify eight i7 primers and one fixed i5 primer.",
          reads=(SourceRead("Read 1", S.SPLIT_READ_LENGTHS["Read 1"], "Transcript sequence", "include"),
                 SourceRead("Index 1 (i7)", S.SPLIT_READ_LENGTHS["Index 1 (i7)"],
                            "Sublibrary index (fourth barcode)", "demultiplex"),
                 SourceRead("Read 2", S.SPLIT_READ_LENGTHS["Read 2"],
                            "UMI and barcodes 3, 2 and 1", "extract")),
      ).render(graph)),
      '</div>'])
