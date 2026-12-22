"""Native SureCell WTA 3′ PBMC route with scoped N712 library evidence."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from tagmentation import loaded_tn5_adapter
import illumina
import nextera
import seqprimers as sp

PBMC_SOURCE = "Illumina SureCell WTA 3′ PBMC demonstrated protocol 1000000044179 v00"
REGIONAL_SOURCE = (
    "PBMC protocol 1000000044179 v00 and Kit Contents; Illumina Adapter Sequences "
    "1000000002694 v14, Nextera and N7xx; native PBMC ENA SRR13632311 read-through"
)
BARCODE_SOURCE = "Romagnoli et al. ddSeeker Fig. 1 and native PBMC ENA SRR13632311 Read 1"
BEAD_END_SOURCE = (
    "Bio-Rad WO2017123770A1 pp. 34–35, SEQ ID 11 and 16; Yamawaki et al. 2021 "
    "GSM4987493/SRR13296895 150-base mate read-through on the same kit"
)
SPACER_1 = "TAGCCATCGCATTGC"
SPACER_2 = "TACCTCTGAGCTGAA"
N712 = "TCCTCTAC"
N712_COPIED = "GTAGAGGA"
INDEX = feature("sample_i7", "sample_index", "fixed", note="N712 in the matched PBMC run")


BEAD_READ1 = "GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAC"
TPP1 = Construct([
    Segment("P5", illumina.P5, "p5", inferred=True),
    Segment("Bead-side Read 1 arm", BEAD_READ1, "r1", inferred=True),
], name="Compatible SureCell TPP1")
N712_PRIMER = Construct([
    Segment("P7", illumina.P7, "p7", inferred=True),
    Segment("N712 sample index", N712, "cbc", feature=INDEX, inferred=True),
    Segment("Nextera s7", nextera.S7, "r2", inferred=True),
], name="Compatible N712 PCR primer")
SP_CANDIDATE = sp.SeqPrimer("Read 1", "Candidate SP contact interval", BEAD_READ1,
                           BEAD_END_SOURCE)


def variable_region(name, width=12, tag=None):
    return Segment(name, "N" * width, tag, placeholder=True, inferred=True,
                   note="Schematic width. The exact ordered interval remains open.")


def barcode_regions():
    parts = []
    for i, spacer in enumerate((SPACER_1, SPACER_2, ""), 1):
        block = feature(f"cell_barcode_{i}", "cell_barcode", "unknown",
                        note="One of three six-base blocks in the cell barcode")
        parts.append(Segment(f"cell barcode {i}", "N" * 6, "cbc", placeholder=True,
                             inferred=True, feature=block))
        if spacer:
            parts.append(Segment(f"spacer {i}", spacer, inferred=True))
    return [
        variable_region("phase block", 4), *parts,
        Segment("ACG before UMI", "ACG", inferred=True),
        Segment("UMI", "N" * 8, "umi", placeholder=True, inferred=True,
                feature=feature("surecell_umi", "umi", "random")),
        Segment("GAC after UMI", "GAC", inferred=True),
    ]


def bead_primer():
    return Construct([
        variable_region("bead linkage and proximal chemistry"),
        Segment("Bead-side Read 1 arm", BEAD_READ1, "r1", inferred=True),
        *barcode_regions(),
        Segment("poly(dT) window", "T" * 12, inferred=True,
                note="Representative poly(dT) window; complete tract length remains open."),
    ], name="INFERRED SureCell bead oligo, variable barcodes")


def first_strand():
    return Construct([
        *bead_primer().segments,
        variable_region("antisense cDNA", 22),
    ], name="INFERRED bead-barcoded first-strand cDNA")


def rna_hybrid(copied=False):
    sc = Scene()
    sc.strand("RNA template", [
        variable_region("RNA transcript body", 22),
        Segment("poly(A) window", "A" * 12),
    ], label="Native poly(A) RNA")
    sc.anneal("barcoded DNA", (first_strand() if copied else bead_primer()).segments,
              to="RNA template", pair=("poly(dT) window", "poly(A) window"),
              label="First-strand cDNA" if copied else "Barcoded capture primer")
    return sc


def selected_fragment(tagged):
    copied_arm = complement_segments(tagged.strands["transferred strand"].segs[:2], suffix="")
    return Construct([
        *TPP1.segments,
        *tagged.strands["bead-derived strand"].segs[2:],
        variable_region("copied bases at the stagger", nextera.TAGMENTATION_GAP),
        *copied_arm,
        Segment("N712 sample index", N712_COPIED, "cbc", feature=INDEX, inferred=True),
        Segment("P7 reverse complement", illumina.P7_RC, "p7", inferred=True),
    ], name="INFERRED bead-end PBMC library with N712")


def loaded_adapter():
    return loaded_tn5_adapter([
        Segment("Nextera s7", nextera.S7, "r2", inferred=True),
        Segment("Nextera mosaic end", nextera.ME, "me", inferred=True),
    ], mosaic_end="Nextera mosaic end", mod5="")


def tagged_fragment(parent):
    """Show the transferred strand and recessed opposite 3′ end in the bead-retaining class."""
    body = parent.strands["top"].segs
    scene = Scene()
    scene.strand("bead-derived strand", body, label="Bead-derived strand, recessed at the cut")
    adapter = loaded_adapter().strands["Tn5 top"].segs
    opposite = [*adapter, variable_region("nine-base stagger", nextera.TAGMENTATION_GAP),
                *complement_segments(body)]
    scene.anneal("transferred strand", opposite, to="bead-derived strand",
                 pair=("antisense cDNA'", "antisense cDNA"),
                 label="INFERRED Nextera arm transferred to cDNA 5′ end")
    scene.anneal("mosaic-end complement", [Segment("mosaic-end complement", nextera.ME_RC,
                                                   "me", inferred=True)],
                 to="transferred strand", pair=("mosaic-end complement", "Nextera mosaic end"),
                 label="Compatible non-transferred oligo")
    scene.same_line("bead-derived strand", "mosaic-end complement", inner_ends=False)
    scene.mark("transferred strand", "nine-base stagger", "9-base gap at the recessed 3′ end")
    scene.junction("transferred strand", "Nextera mosaic end", "nine-base stagger",
                   "Inferred transfer junction")
    return scene


def schematic_duplex(con: Construct) -> Scene:
    return Scene.duplex(list(con), label=con.name)


def protocol_graph() -> ProtocolGraph:
    source = PBMC_SOURCE + "; SureCell Reference Guide 1000000021452 v01"
    guide = PBMC_SOURCE
    graph=ProtocolGraph("SureCell WTA 3' for ddSEQ",authority=source)
    cells=graph.input("cells","Endogenous human PBMC suspension",MaterialKind.BIOLOGICAL,primary=True)
    beads=graph.input("barcode_beads","3-prime Barcode Mix beads",MaterialKind.ADAPTER,
                      state=bead_primer(),inferred=True,
                      source=BARCODE_SOURCE + "; " + BEAD_END_SOURCE)
    droplets=graph.input("droplet_device","ddSEQ Single-Cell Isolator cartridge (Cell and Barcode Suspension Mixes)",
                         MaterialKind.CONDITION)
    captured=graph.product("captured_rna","droplet-confined bead-captured poly(A) RNA",
                           MaterialKind.MOLECULAR, state=rna_hybrid(), inferred=True,
                           source=BARCODE_SOURCE)
    empty=graph.product("empty_droplets","droplets without a productive cell-bead pairing",
                        MaterialKind.MOLECULAR)
    graph.react("partition","Co-encapsulate cells, lysis/RT mix and barcode beads",
                StepKind.PARTITION,
                ((cells,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (droplets,InputRole.CONDITION)),(captured,empty),
                source=f"{guide}, Prepare Cell/Barcode Suspension Mixes and Load Cartridge")
    graph.mark_terminal(Terminal(empty.id,Disposition.UNRESOLVED,
        "Empty or bead-free droplets are not physically separated; the emulsion is broken in bulk and only short unbound barcodes are named as removed by the SPB clean-up."))
    rt=graph.input("reverse_transcriptase","reverse transcriptase in the Cell Suspension Mix (enzyme not named)",
                   MaterialKind.CATALYST)
    first=graph.product("first_strand",first_strand().name,MaterialKind.MOLECULAR,
                        state=rna_hybrid(copied=True), inferred=True,
                        source=BARCODE_SOURCE)
    graph.react("reverse_transcribe", "Reverse transcription copies RNA from the barcode-bearing primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((captured, InputRole.TEMPLATE), (beads, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (first,), source=f"{guide}, Reverse Transcription (RT program)")
    disruptor=graph.input("droplet_disruptor","Droplet Disruptor",MaterialKind.CONDITION)
    purification=graph.input("purification_beads","Purification Beads (SPB)",
                             MaterialKind.SELECTION)
    cleaned=graph.product("cleaned_first_strand","purified bead-barcoded first-strand cDNA",
                          MaterialKind.MOLECULAR,state=first_strand(),inferred=True,
                          source=BARCODE_SOURCE)
    free_reagent=graph.product("free_barcode_reagent","oil layer and SPB supernatant with short fragments (unbound barcodes)",
                               MaterialKind.WASTE)
    graph.react("cleanup", "Emulsion release and cleanup recover the barcoded cDNA",
                StepKind.CLEANUP,
                ((first,InputRole.TEMPLATE),(disruptor,InputRole.CONDITION),
                 (purification,InputRole.SELECTION)),(cleaned,free_reagent),
                source=f"{guide}, Break Emulsion and Clean Up First Strand Synthesis")
    graph.discard(free_reagent,"SPB supernatant (short fragments/unbound barcodes) is removed and discarded")
    ssb=graph.input("second_strand_buffer","Second Strand Buffer (SSB)",MaterialKind.CONDITION)
    sse=graph.input("second_strand_enzyme","Second Strand Enzyme (SSE; enzymes not named)",
                    MaterialKind.CATALYST)
    duplex=graph.product("double_stranded_cdna","replacement-strand SureCell cDNA",
                         MaterialKind.MOLECULAR,state=schematic_duplex(first_strand()),inferred=True,
                         source=source+" (second-strand sequence unresolved)")
    graph.react("second_strand", "Replacement-strand synthesis makes a cDNA duplex",
                StepKind.EXTENSION,
                ((cleaned,InputRole.TEMPLATE),(ssb,InputRole.CONDITION),(sse,InputRole.CATALYST)),
                (duplex,),source=f"{guide}, Synthesize Second Strand cDNA")
    clean_cdna=graph.product("clean_cdna","purified double-stranded cDNA",MaterialKind.MOLECULAR,
                             state=duplex.state,inferred=True,
                             source=source+" (second-strand sequence unresolved)")
    cdna_waste=graph.product("cdna_cleanup_waste","SPB supernatant with short fragments",
                             MaterialKind.WASTE)
    graph.react("cdna_cleanup", "Bead selection retains duplex cDNA", StepKind.CLEANUP,
                ((duplex,InputRole.TEMPLATE),(purification,InputRole.SELECTION)),(clean_cdna,cdna_waste),
                source=f"{guide}, Clean Up cDNA")
    graph.discard(cdna_waste,"SPB supernatant removed and discarded")
    transposome = graph.input("transposome", "INFERRED compatible SureCell s7-bearing adapter",
                              MaterialKind.ADAPTER, state=loaded_adapter(), inferred=True,
                              source=REGIONAL_SOURCE)
    tn5=graph.input("tn5","Tn5 transposase",MaterialKind.CATALYST)
    tagged=graph.product("tagmented_cdna","tagmented SureCell cDNA",MaterialKind.MOLECULAR,
                         state=tagged_fragment(clean_cdna.state), inferred=True, source=REGIONAL_SOURCE)
    graph.react("tagment","Tagment double-stranded cDNA (55 °C, 5 min)",StepKind.TAGMENTATION,
                ((clean_cdna,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST)),(tagged,),source=f"{guide}, Tagment cDNA")
    tsb=graph.input("tagment_stop_buffer","Tagment Stop Buffer (TSB)",MaterialKind.CONDITION)
    stopped=graph.product("stopped_tagmentation","stopped tagmentation reaction",MaterialKind.MOLECULAR,
                          state=tagged.state, inferred=True, source=REGIONAL_SOURCE)
    graph.react("stop_tagment", "Stop adapter transfer", StepKind.QUENCHING,
                ((tagged,InputRole.TEMPLATE),(tsb,InputRole.CONDITION)),(stopped,),
                changes_molecule=False,source=f"{guide}, Tagment cDNA steps 7-9")
    tpp1 = graph.input("tpp1", "Compatible Tagment PCR Adapter TPP1", MaterialKind.OLIGO,
                       state=TPP1, inferred=True, source=BEAD_END_SOURCE)
    n7 = graph.input("n7xx", "Compatible N712 primer for the matched sample", MaterialKind.OLIGO,
                     state=N712_PRIMER, inferred=True, source=REGIONAL_SOURCE)
    polymerase=graph.input("pcr_polymerase","Tagmentation PCR Mix (TPM)",MaterialKind.CATALYST)
    tpp1_geometry = StrandPCRGeometry(
        stopped.state,
        (PCRStrandContact("transferred strand", tpp1.id, TPP1, len(BEAD_READ1)),),
        "The candidate TPP1 contact pairs with the bead-derived end on the transferred strand. "
        "Its extension copies across the stagger and the s7–ME arm.",
    )
    forward_copy = tpp1_geometry.bindings()[0].product("First P5-bearing copy")
    n712_contact = PrimerExtension(
        forward_copy, N712_PRIMER, len(nextera.S7),
        "N712 binds the copied s7 interval and supplies the index and P7.",
    )
    indexed_copy = n712_contact.product("Reciprocal N712-indexed copy")
    final_copy = PrimerExtension(
        indexed_copy, TPP1, len(BEAD_READ1),
        "The bead-side primer copies the indexed strand to complete the shown product.",
    )
    final = selected_fragment(stopped.state)
    if not PrimerExtension.matches_reference(final, final_copy.product()):
        raise ValueError("The compatible reciprocal PCR must yield the shown N712 library")
    amplified=graph.product("amplified_library","Amplified bead-end products with possible co-present unamplified fragments",MaterialKind.MOLECULAR,
                            state=final, inferred=True, source=REGIONAL_SOURCE + "; " + BEAD_END_SOURCE)
    graph.react("library_pcr", "Library PCR supplies the P5 and N712-indexed P7 ends",
                StepKind.PCR,
                ((stopped,InputRole.TEMPLATE),(tpp1,InputRole.STRUCTURAL),
                 (n7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(amplified,),
                source=f"{guide}, Amplify Tagmented cDNA (LA program)",
                geometry=tpp1_geometry)
    graph.annotate(DetailView("library_pcr", "N712 contact on the first P5-bearing copy",
                              n712_contact.statement, n712_contact))
    once=graph.product("once_cleaned_library","library after the first SPB clean-up",MaterialKind.MOLECULAR,
                       state=final, inferred=True, source=REGIONAL_SOURCE)
    library=graph.product("library",final.name,MaterialKind.LIBRARY,state=final,
                          inferred=True, source=REGIONAL_SOURCE)
    for ident,inp,out,label,section in (
            ("library_cleanup",amplified,once,"First bead cleanup retains the indexed library","Clean Up Libraries: Bind/Wash/Elute"),
            ("library_second_cleanup",once,library,"Second bead cleanup depletes additional short fragments","Clean Up Libraries: Second Bind/Wash/Elute")):
        waste=graph.product(f"{ident}_waste","SPB supernatant with short library fragments",MaterialKind.WASTE)
        graph.react(ident,label,StepKind.CLEANUP,((inp,InputRole.TEMPLATE),(purification,InputRole.SELECTION)),
                    (out,waste),source=f"{guide}, {section}")
        graph.discard(waste,"SPB supernatant removed and discarded")
    graph.sequence(library, SequencingPlan(
        library=final, primers=(SP_CANDIDATE, sp.NEXTERA["I1"], sp.NEXTERA["R2"]),
        acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
        read_lengths={"Read 1": 68, "Read 2": 75}, read_length_basis="recommended",
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"},
        deposited_reads=(DepositedReadLayout(
            "SRR13632311", (("Sampled barcode read", 68),),
            "https://www.ebi.ac.uk/ena/browser/view/SRR13632311",
        ),),
        limitation="The selected PBMC archive supports the Nextera arm, N712 and P7. Four long "
                   "mates from an independently matched same-kit sample phase across two barcode "
                   "spacers and the full P5-side arm. The modeled SP contact ends immediately "
                   "before the phase block. The ordered stock primer and exact occupied length "
                   "remain open. The selected PBMC insert mate and index read were not sampled.",
    ))
    graph.declare_reviewed_scope((
        "cells","barcode_beads","droplet_device","partition","reverse_transcriptase",
        "reverse_transcribe","droplet_disruptor","purification_beads","cleanup",
        "second_strand_buffer","second_strand_enzyme","second_strand","cdna_cleanup",
        "transposome","tn5","tagment","tagment_stop_buffer","stop_tagment","tpp1","n7xx",
        "pcr_polymerase","library_pcr","library_cleanup","library_second_cleanup","library"),source)
    return graph.require_publishable()
