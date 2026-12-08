"""Molecular model for Drop-seq.

Provenance.  Every library oligo is transcribed from the defining paper's own
Supplemental Information (Macosko et al., Cell 2015, Elsevier
1-s2.0-S0092867415005498-mmc1.pdf, Table S6 p. 29 and Supplemental Experimental
Procedures pp. 3-5).  Table S6 prints two bead batches:

    Barcoded Bead SeqA  5'-Bead-Linker-TTTTTTT + SMART handle + ACGT + J12 + N8 + T30
    Barcoded Bead SeqB  5'-Bead-Linker-TTTTTTT + SMART handle + AC   + J12 + N8 + T30
    Template_Switch_Oligo  SMART handle + GAAT + rGrGrG
    TSO_PCR                SMART handle
    P5-TSO_Hybrid          P5 + GCCTGTCCGCGG + SMART handle + *A*C
    Nextera_N701..N703     P7 + i7 + s7
    Read1CustomSeqA / B    GCCTGTCCGCGG + SMART handle + ACGT / AC

The Supplemental note "Bead Surface Primers and Custom Sequencing Primers" assigns SeqA
to the human-mouse experiments and retina replicates 1-3, SeqB to retina replicates 4-7,
and pairs each bead with its Read 1 primer.  The drawn library uses SeqB (the bead the
note says ChemGenes would manufacture); `final_library(variant="SeqA")` builds the other batch.
The `SMART handle` is the canonical `rt.SMART_HANDLE`; P5, P7, s7 and the mosaic end are
canonical `illumina` / `nextera` constants.  Only the untemplated `CCC` added by the
reverse transcriptase is an inference (standard template-switching mechanism; its length
is not printed).

The scg_lib_structs drawn page is **not** a source here.
"""
from __future__ import annotations

from dataclasses import replace

from assembly_geometry import pcr_product
import illumina as il
import nextera as nx
import rt
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, Terminal,
                            StepKind)

CELL_BARCODE = feature("cell_barcode", "cell_barcode", "random")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed",
                     note="Nextera_N701 is the member specified for the main library route.")
FEATURES = {"cell barcode": CELL_BARCODE, "UMI": UMI_FEATURE,
            "i7 reverse complement": I7_FEATURE}
READ_LENGTHS = {"Read 1": 20, "Read 2": 50}
UNASSIGNED_INDEX_ROLES = ("Index 1 (i7)", "Index 2 (i5)")


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


def inferred(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    """A base supplied by mechanism rather than printed by the source."""
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, inferred=True, **kw)


LINKER="T"*7
SPACER="GCCTGTCCGCGG"
# Cell 2015 Table S6: Barcoded Bead SeqA / SeqB and Read1CustomSeqA / SeqB.
BEAD_CONSTANT={"SeqA":"ACGT","SeqB":"AC"}
DRAWN_BEAD="SeqB"
N701_I7="TCGCCTTA"       # Table S6 Nextera_N701, between P7 and s7


def bead_primer(variant: str=DRAWN_BEAD) -> list[Segment]:
    return [seg("bead linker",LINKER),seg("SMART handle",rt.SMART_HANDLE,"tso"),
            seg("bead constant",BEAD_CONSTANT[variant]),
            seg("cell barcode","B"*12,"cbc",placeholder=True),
            seg("UMI","U"*8,"umi",placeholder=True),seg("dT30","T"*30)]


def tso() -> list[Segment]:
    return [seg("SMART handle",rt.SMART_HANDLE,"tso"),seg("GAAT","GAAT"),
            seg("rGrGrG","GGG","tso")]


def tso_pcr() -> list[Segment]:
    return [seg("SMART handle",rt.SMART_HANDLE,"tso")]


def p5_hybrid() -> list[Segment]:
    """P5-TSO_Hybrid; its 3' AC (phosphorothioate-linked) matches both bead batches."""
    return [seg("P5",il.P5,"p5"),seg("spacer",SPACER,"r1"),
            seg("SMART handle",rt.SMART_HANDLE,"tso"),seg("bead constant",BEAD_CONSTANT["SeqB"])]


def n701() -> list[Segment]:
    return [seg("P7",il.P7,"p7"),seg("N701 i7",N701_I7,"cbc",feature=I7_FEATURE),seg("s7",nx.S7,"s7")]


def custom_r1(variant: str=DRAWN_BEAD) -> str:
    return SPACER+rt.SMART_HANDLE+BEAD_CONSTANT[variant]


def capture_scene(variant: str=DRAWN_BEAD) -> Scene:
    mrna=[seg("RNA body","X"*28,placeholder=True),seg("poly(A)","A"*30)]
    sc=Scene(); sc.strand("mRNA",mrna,label="captured mRNA")
    sc.anneal("bead primer",bead_primer(variant),to="mRNA",pair=("dT30","poly(A)"),
              label="barcoded bead",mod5="bead")
    return sc


def first_strand(variant: str=DRAWN_BEAD) -> Construct:
    return Construct([*bead_primer(variant),seg("antisense cDNA","X"*28,placeholder=True),
                      inferred("CCC","CCC","tso")],name="Drop-seq first strand")


def template_switch_scene() -> Scene:
    first=first_strand(); sc=Scene(); sc.strand("first strand",list(first),label="first strand",mod5="bead")
    sc.anneal("TSO",tso(),to="first strand",pair=("rGrGrG","CCC"),label="TSO",above=True)
    sc.arrow("first strand","RT switches template"); return sc


def wta_product(variant: str=DRAWN_BEAD) -> Construct:
    return Construct([*first_strand(variant),seg("copied GAAT",revcomp("GAAT")),
                      seg("copied SMART handle",revcomp(rt.SMART_HANDLE),"tso")],
                     name="Drop-seq template-switched cDNA")


def bead_cdna_view(cdna: Construct) -> Scene:
    scene = Scene()
    scene.strand("bead cDNA", cdna.segments, label=cdna.name, mod5="bead")
    return scene


def selected_tagmented_strand(insert_nt: int=34,variant: str=DRAWN_BEAD, *,
                               amplicon: Construct | None = None) -> Construct:
    bead_end = [seg("SMART handle",rt.SMART_HANDLE,"tso"),
        seg("bead constant",BEAD_CONSTANT[variant]),seg("cell barcode","B"*12,"cbc",placeholder=True),
        seg("UMI","U"*8,"umi",placeholder=True),seg("poly(T)","T"*30),
        seg("antisense cDNA","X"*insert_nt,placeholder=True)]
    if amplicon is not None:
        # WTA is drawn in the founding daughter's orientation. Follow its
        # opposite strand from the bead-derived SMART site to the variable cut.
        bead_side = complement_segments(amplicon.segments)
        template_interval = bead_side[:len(bead_end)]
        retained = [(part.top.upper(), part.feature) for part in template_interval[:-1]]
        expected = [(part.top, part.feature) for part in bead_end[:-1]]
        if (len(template_interval) != len(bead_end) or retained != expected
                or not template_interval[-1].placeholder):
            raise ValueError("the retained tagmentation class needs the WTA bead handle and cDNA")
        bead_end = [replace(source, name=shown.name, top=source.top.upper())
                    for shown, source in zip(bead_end, template_interval, strict=True)]
    return Construct([*bead_end, seg("mosaic end reverse complement",nx.ME_RC,"me"),
        seg("s7 reverse complement",nx.S7_RC,"s7")],name="Drop-seq bead-end fragment")


def seq_primers(variant: str=DRAWN_BEAD):
    return (sp.custom("Read 1",f"Read1CustomSeq{variant[-1]}",custom_r1(variant),
                      f"Cell 2015 Table S6 Read1CustomSeq{variant[-1]}, paired with "
                      f"Barcoded Bead {variant} in the Supplemental note on bead primers"),
            sp.NEXTERA["I1"],sp.NEXTERA["R2"])


def final_library(insert_nt: int=34,variant: str=DRAWN_BEAD, *,
                  selected: Construct | None = None) -> Construct:
    if selected is None:
        selected = selected_tagmented_strand(insert_nt, variant)
    lib=Construct([seg("P5",il.P5,"p5"),seg("spacer",SPACER,"r1"),*list(selected),
                   seg("i7 reverse complement",revcomp(N701_I7),"cbc"),
                   seg("P7 reverse complement",il.P7_RC,"p7")],name=f"Drop-seq library ({variant} bead)")
    for p in seq_primers(variant):
        if sp.locate(lib,p) is None: raise ValueError(f"{p.name} does not land on {lib.name}")
    return lib


def primer_landings():
    lib=final_library(); out=[]
    for p in seq_primers():
        h=sp.locate(lib,p)
        if h is None: raise ValueError(f"{p.name} does not land on {lib.name}")
        out.append((p,h))
    return out


def read1_layout() -> list[tuple[str,str]]:
    return [(x.cycles,x.feature.label) for x in
            sp.feature_spans(final_library(),seq_primers(),{"Read 1":20})]


SI=("Macosko et al. 2015 Cell Supplemental Information (Elsevier "
    "1-s2.0-S0092867415005498-mmc1.pdf)")
TS_INFERENCE=("the untemplated CCC added by the reverse transcriptase and paired by the "
              "TSO rGrGrG is the standard template-switching mechanism; its length is not "
              "printed in "+SI)


def protocol_graph() -> ProtocolGraph:
    variant = "SeqA"
    source=("Defining source: https://doi.org/10.1016/j.cell.2015.05.002 and its "+SI+
            ": Table S6 oligos and Supplemental Experimental Procedures (Drop-Seq)")
    graph=ProtocolGraph("Drop-seq",authority=source)
    cells=graph.input("cells","Human and mouse cultured-cell suspension for the species comparison",MaterialKind.BIOLOGICAL,primary=True)
    beads=graph.input("barcoded_beads",f"Barcoded Bead {variant} in Drop-Seq Lysis Buffer + 50 mM DTT",
                      MaterialKind.ADAPTER,state=tuple(bead_primer(variant)),source=source)
    droplets=graph.input("droplet_device","125 um co-flow device, ~1 nL droplets",MaterialKind.CONDITION)
    captured=graph.product("captured_rna","droplet-confined bead-captured poly(A) RNA",
                           MaterialKind.MOLECULAR,state=capture_scene(variant),source=source)
    empty=graph.product("empty_droplets","Co-present droplets outside the representative capture class",
                        MaterialKind.MOLECULAR)
    graph.react("partition_capture","Co-encapsulate cells and barcoded beads; lyse and hybridize poly(A) RNA in droplets",StepKind.PARTITION,
                ((cells,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (droplets,InputRole.CONDITION)),(captured,empty),
                source=SI+" Droplet Generation")
    microscopy_source = SI + " Droplet Generation, bright-field aliquot checks."
    check = graph.product("droplet_microscopy_sample", "Emulsion aliquot for size and bead-occupancy checks",
                          MaterialKind.QC)
    production = graph.product("retained_droplet_emulsion", "Remaining collected emulsion for droplet breakage",
                               MaterialKind.MOLECULAR, state=captured.state)
    graph.react("allocate_droplet_microscopy", "Sample collected droplets for bright-field microscopy",
                StepKind.SPLIT, ((captured, InputRole.TEMPLATE), (empty, InputRole.TEMPLATE)),
                (check, production), changes_molecule=False, source=microscopy_source)
    graph.mark_terminal(Terminal(check.id, Disposition.QC, "Independent optical assessment."))
    graph.declare_reviewed_scope(("allocate_droplet_microscopy",), microscopy_source)
    breakage_reagents = graph.input("breakage_reagents", "6× SSC and perfluoro-1-octanol",
                                    MaterialKind.SELECTION, source=SI + " Droplet Breakage")
    released_beads = graph.product("released_beads", "Recovered bead pellet carrying annealed poly(A) RNA",
                                  MaterialKind.MOLECULAR, state=captured.state)
    breakage_waste = graph.product("breakage_waste", "Removed oil and bulk liquid fractions",
                                  MaterialKind.WASTE)
    graph.react("break_droplets", "Break the emulsion and recover the RNA-bearing bead pellet",
                StepKind.CLEANUP,
                ((production, InputRole.TEMPLATE), (breakage_reagents, InputRole.SELECTION)),
                (released_beads, breakage_waste), changes_molecule=False,
                source=SI + " Droplet Breakage: remove bulk oil, add 30 mL 6× SSC and "
                          "600 µL perfluoro-1-octanol, shake and centrifuge. Wash with more "
                          "6× SSC and transfer the aqueous layer before pelleting again.")
    graph.discard(breakage_waste, "Removed during emulsion breakage and bead recovery")
    capture_washes = graph.input("capture_washes", "6× SSC and 5× Maxima RT buffer",
                                 MaterialKind.SELECTION, source=SI + " Droplet Breakage")
    rt_beads = graph.product("rt_ready_beads", "Washed bead pellet carrying annealed poly(A) RNA",
                            MaterialKind.MOLECULAR, state=released_beads.state)
    capture_waste = graph.product("capture_waste", "Removed bead wash fractions", MaterialKind.WASTE)
    graph.react("wash_capture_beads", "Wash the recovered bead pellet before bulk reverse transcription",
                StepKind.CLEANUP,
                ((released_beads, InputRole.TEMPLATE), (capture_washes, InputRole.SELECTION)),
                (rt_beads, capture_waste), changes_molecule=False,
                source=SI + " Droplet Breakage: wash twice in 6× SSC and once in 5× Maxima RT buffer")
    graph.discard(capture_waste, "Removed in the final bead washes")
    rt_source = SI + " Reverse Transcription and Exonuclease I Treatment, lines 121–132"
    reverse_transcriptase=graph.input("reverse_transcriptase","Maxima H- reverse transcriptase",
                                     MaterialKind.CATALYST)
    tso_input=graph.input("tso","Template_Switch_Oligo (2.5 uM)",
                          MaterialKind.OLIGO,state=tuple(tso()),source=rt_source)
    first_reference = first_strand(variant)
    first=graph.product("first_strand",first_reference.name,MaterialKind.MOLECULAR,
                        state=bead_cdna_view(first_reference), chemical_state=first_reference,
                        inferred=True,source=TS_INFERENCE)
    carried_tso=graph.product("tso_in_rt_mix","TSO already present in the RT mixture",
                              MaterialKind.OLIGO,state=tso_input.state)
    rt_in_mix=graph.product("rt_in_rt_mix","Maxima H- RT carried in the same reaction",
                            MaterialKind.CATALYST)
    graph.react("reverse_transcribe","INFERRED — Synthesize bead-barcoded first-strand cDNA (untemplated CCC by mechanism)",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rt_beads,InputRole.TEMPLATE),(beads,InputRole.STRUCTURAL),
                 (tso_input,InputRole.STRUCTURAL),(reverse_transcriptase,InputRole.CATALYST)),
                (first,carried_tso,rt_in_mix),source=rt_source)
    switched_reference = wta_product(variant)
    switched=graph.product("template_switched",switched_reference.name,MaterialKind.MOLECULAR,
                           state=bead_cdna_view(switched_reference), chemical_state=switched_reference,
                           inferred=True,source=TS_INFERENCE)
    graph.react("template_switch","INFERRED — Install the distal SMART handle in the same RT mixture",
                StepKind.TEMPLATE_SWITCHING,
                ((first,InputRole.TEMPLATE),(carried_tso,InputRole.STRUCTURAL),
                 (rt_in_mix,InputRole.CATALYST)),(switched,))
    post_rt_washes=graph.input("post_rt_wash_medium","TE/SDS, TE/TW and Tris washes before Exonuclease I",
                               MaterialKind.SELECTION,source=rt_source)
    pre_exo=graph.product("pre_exo_beads","Washed bead pellet retaining the switched cDNA",
                          MaterialKind.MOLECULAR,state=switched.state,
                          chemical_state=switched.chemical_state,inferred=True)
    rt_waste=graph.product("post_rt_waste","Removed post-RT wash fractions",MaterialKind.WASTE)
    graph.react("post_rt_wash","Wash the RT bead pellet before Exonuclease I treatment",
                StepKind.CLEANUP,((switched,InputRole.TEMPLATE),(post_rt_washes,InputRole.SELECTION)),
                (pre_exo,rt_waste),changes_molecule=False,source=rt_source)
    graph.discard(rt_waste,"The washed bead pellet is resuspended in Exonuclease I mix.")
    graph.declare_reviewed_scope(("post_rt_wash_medium","post_rt_wash"),rt_source)
    exo=graph.input("exonuclease_i","exonuclease I (1 U/uL)",MaterialKind.CATALYST)
    exo_view = Scene()
    exo_view.strand("retained cDNA", pre_exo.chemical_state.segments, mod5="bead",
                    label="Bead-bound template-switched cDNA")
    exo_view.strand("primer digestion products",
                    [seg("unextended bead-primer fragments", "[primer fragments]", placeholder=True)],
                    label="Copresent before the source bead washes")
    exo_beads=graph.product("exo_treated","bead-bound template-switched cDNA after exonuclease I",
                            MaterialKind.MOLECULAR,state=exo_view, chemical_state=pre_exo.chemical_state,
                            inferred=True, source=TS_INFERENCE)
    graph.react("exo_digest","Treat washed beads with exonuclease I to remove unextended primers",
                StepKind.DIGESTION,
                ((pre_exo,InputRole.TEMPLATE),(exo,InputRole.CATALYST)),(exo_beads,),
                source=(SI+" Exonuclease I Treatment: 1x Exonuclease I buffer, 1 U/uL "
                        "Exonuclease I, 37 C 45 min, then TE/SDS, TE/TW and water washes"))
    wash = graph.input("exo_wash_medium", "TE/SDS, TE/TW and water washes",
                       MaterialKind.SELECTION, source=SI)
    washed_beads = graph.product("exo_washed", "Washed beads carrying template-switched cDNA",
                                 MaterialKind.MOLECULAR, state=bead_cdna_view(exo_beads.chemical_state),
                                 chemical_state=exo_beads.chemical_state, inferred=True)
    exo_waste = graph.product("unextended_primer_digest", "Removed wash fractions including digestion products",
                              MaterialKind.WASTE)
    graph.react("exo_wash", "Wash exonuclease-treated beads before counting and PCR", StepKind.CLEANUP,
                ((exo_beads, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
                (washed_beads, exo_waste), changes_molecule=False)
    graph.discard(exo_waste, "Removed by washing the beads")
    smart=graph.input("smart_primer","TSO_PCR primer (0.8 uM)",MaterialKind.OLIGO,
                      state=Construct(tso_pcr(), name="TSO_PCR"),source=source)
    preamp_pol=graph.input("preamp_polymerase","Kapa HiFi HotStart ReadyMix",
                           MaterialKind.CATALYST)
    copied_strand = washed_beads.chemical_state
    founding_copy = PrimerExtension(
        copied_strand, smart.state, len(rt.SMART_HANDLE),
        "The selected copy starts at the distal copied SMART handle.",
    )
    daughter = founding_copy.product("TSO_PCR founding daughter")
    founded = graph.product("wta_founded", "Representative paired daughter in WTA",
                            MaterialKind.MOLECULAR, state=daughter, inferred=True)
    available_primer = graph.product("wta_retained_primer", "TSO_PCR remaining in the same WTA reaction",
                                     MaterialKind.OLIGO, state=smart.state)
    available_mix = graph.product("wta_retained_polymerase", "KAPA polymerase in the same WTA reaction",
                                  MaterialKind.CATALYST)
    graph.react("wta_found", "INFERRED — make the first copy within WTA",
                StepKind.EXTENSION, ((washed_beads,InputRole.TEMPLATE),(smart,InputRole.STRUCTURAL),
                (preamp_pol,InputRole.CATALYST)),(founded,available_primer,available_mix),
                geometry=founding_copy, source=SI+" PCR")
    graph.declare_reviewed_scope(("wta_found",), SI+" PCR")
    wta_geometry = PCRGeometry.symmetric(
        founded.state, PCRPrimer("TSO_PCR", rt.SMART_HANDLE),
        statement="One TSO_PCR primer species binds the inward SMART sites. The bead linker lies outside the amplified interval.")
    amplicon = pcr_product(wta_geometry, smart.state, smart.state,
                           name="Drop-seq WTA amplicon", whole_placeholders=True)
    amplified=graph.product("amplified_cdna","amplified full-length barcoded cDNA",
                            MaterialKind.MOLECULAR,state=amplicon,inferred=True,
                            source=TS_INFERENCE)
    graph.react("preamp","INFERRED — WTA copies the interval between the two SMART sites",StepKind.PCR,
                ((founded,InputRole.TEMPLATE),(available_primer,InputRole.STRUCTURAL),
                 (available_mix,InputRole.CATALYST)),(amplified,),
                source=SI+" PCR: 4 cycles at 65 C annealing then X cycles at 67 C "
                       "(X = 8 human-mouse, 9 retina); 0.6x AMPure",
                geometry=wta_geometry, relations=(MolecularRelation.PCR_PRODUCT,))
    def clean_pair(ident, first, second, *, state):
        combined = graph.product(ident + "_combined", "Pooled products from two PCR aliquots",
                                 MaterialKind.MOLECULAR, state=state)
        graph.react(ident + "_pool", "Pool two independently amplified aliquots",
                    StepKind.POOL, ((first, InputRole.TEMPLATE), (second, InputRole.TEMPLATE)),
                    (combined,))
        beads = graph.input(ident + "_beads", "0.6× AMPure XP", MaterialKind.SELECTION)
        eluate = graph.product(ident + "_eluate", "Retained 10 µl eluate",
                               MaterialKind.MOLECULAR, state=state)
        waste = graph.product(ident + "_waste", "Removed bead cleanup fractions", MaterialKind.WASTE)
        graph.react(ident + "_cleanup", "Recover the paired PCR pool by bead cleanup",
                    StepKind.CLEANUP, ((combined, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (eluate, waste))
        graph.discard(waste, "Removed during the source-reported cleanup.")
        return eluate

    partner = graph.input("preamp_partner", "Second 1,000-bead preamplification, same source workflow",
                          MaterialKind.MOLECULAR, state=amplified.state)
    cleaned = clean_pair("preamp_pair", amplified, partner, state=amplified.state)
    qc_source = "Macosko et al. 2015, Methods, Drop-seq cDNA preparation"
    qc = graph.product("cdna_bioanalyzer_sample", "BioAnalyzer sample of amplified cDNA",
                       MaterialKind.QC)
    retained = graph.product("cdna_after_qc", "Amplified cDNA retained for library preparation",
                             MaterialKind.MOLECULAR, state=cleaned.state)
    graph.react("allocate_cdna_qc", "Withdraw a BioAnalyzer aliquot from the purified cDNA pool",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (qc, retained),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Used to quantify the amplified cDNA."))
    graph.declare_reviewed_scope(("allocate_cdna_qc", retained.id), qc_source)
    tagment_input = graph.product("tagment_input", "Selected 600 pg cDNA aliquot",
                                  MaterialKind.MOLECULAR, state=cleaned.state)
    other_aliquots = graph.product("other_cdna", "Batch cDNA outside this tagmentation aliquot",
                                   MaterialKind.MOLECULAR, state=cleaned.state)
    graph.react("allocate_tagment", "Select one 600 pg aliquot for the represented tagmentation",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE),), (tagment_input, other_aliquots))
    graph.mark_terminal(Terminal(other_aliquots.id, Disposition.UNRESOLVED,
                                 "The individual pool-to-aliquot assignments are unassigned."))
    stock = graph.input("tag_reagent", "Loaded Nextera XT Amplicon Tagment Mix",
                        MaterialKind.MOLECULAR)
    transposome = graph.product("transposome", "Adapter contribution of the loaded stock", MaterialKind.ADAPTER)
    tn5 = graph.product("tn5", "Catalytic contribution of the same stock", MaterialKind.CATALYST)
    graph.react("tag_reagent_roles", "Identify adapter and catalytic roles of the Nextera XT reagent",
                StepKind.GENERIC, ((stock,InputRole.TEMPLATE),), (transposome,tn5),
                changes_molecule=False)
    buffer = graph.input("tag_buffer", "Tagment DNA Buffer", MaterialKind.CONDITION)
    tag_source = "Cell 2015 Table S6 and Extended Experimental Procedures; standard Nextera XT tagmentation"
    graph.declare_reviewed_scope((stock.id,buffer.id,"tag_reagent_roles"),tag_source)
    selected=selected_tagmented_strand(variant=variant, amplicon=tagment_input.state)
    tagged=graph.product("selected_tagmented",selected.name,MaterialKind.MOLECULAR,
                         state=selected,source=source)
    waste=graph.product("tagment_waste","tagmentation products without the bead end",
                        MaterialKind.MOLECULAR)
    graph.react("tagment","Tagment cDNA; the bead end nearest an s7 insertion is the selectable fragment",
                StepKind.TAGMENTATION,
                ((tagment_input,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),
                 (tn5,InputRole.CATALYST),(buffer,InputRole.CONDITION)),(tagged,waste))
    stop_source = "Cell 2015 supplement, standard Nextera XT tagmentation; author protocol v3.1, tagmentation step 5 (comparator)"
    stop = graph.input("tagment_stop_buffer", "Nextera XT Neutralization Buffer",
                       MaterialKind.CONDITION, source=stop_source, inferred=True)
    stopped_view = Scene()
    stopped_view.strand("retained bead-end class", list(tagged.state), label=tagged.state.name)
    stopped_view.strand("nonselected tagmented fragments",
                        [Segment("cDNA fragments without the selectable bead end",
                                 "[relative end geometry unassigned]", placeholder=True, inferred=True)],
                        label="Co-present cDNA fragments after neutralization")
    stopped = graph.product("stopped_tagmentation", "Neutralized preparation containing both fragment classes",
                            MaterialKind.MOLECULAR, state=stopped_view,
                            chemical_state=selected, inferred=True)
    graph.react("stop_tagmentation", "INFERRED — neutralize the tagmentation mixture before PCR",
                StepKind.QUENCHING, ((tagged,InputRole.TEMPLATE),(waste,InputRole.TEMPLATE),
                                   (stop,InputRole.CONDITION)), (stopped,),
                changes_molecule=False, source=stop_source)
    graph.declare_reviewed_scope(("tagment_stop_buffer", "stop_tagmentation"), stop_source)
    p5=graph.input("p5_primer","P5-TSO_Hybrid (200 nM)",MaterialKind.OLIGO,
                   state=Construct(p5_hybrid(), name="P5-TSO_Hybrid"),source=source)
    p7=graph.input("p7_primer","Nextera_N701 (200 nM, main preparation)",MaterialKind.OLIGO,
                   state=Construct(n701(), name="Nextera_N701"),source=source)
    polymerase=graph.input("library_polymerase","Nextera XT PCR mix",MaterialKind.CATALYST)
    final=final_library(variant=variant, selected=selected)
    indexed=graph.product("indexed_aliquot",final.name,MaterialKind.MOLECULAR,state=final,
                          source=source)
    p5_sequence=il.P5+SPACER+rt.SMART_HANDLE+BEAD_CONSTANT["SeqB"]
    graph.react("library_pcr","Select the bead-end fragment and add P5/P7 (11 cycles)",StepKind.PCR,
                ((stopped,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                 (p7,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(indexed,),
                source=SI+" Preparation of Drop-Seq cDNA Library: custom P5_TSO_Hybrid and "
                       "Nextera_N701 replace the kit oligos; 95 C 30 s, 11 x (95 C 10 s, 55 C "
                       "30 s, 72 C 30 s), 72 C 5 min",
                geometry=PCRGeometry.exact(
                    selected,PCRPrimer("P5-TSO_Hybrid",p5_sequence,
                                       anneal_nt=len(rt.SMART_HANDLE)+len(BEAD_CONSTANT["SeqB"])),
                    PCRPrimer("Nextera N701",il.P7+N701_I7+nx.S7,anneal_nt=len(nx.S7)),
                    statement="Cell 2015 Table S6 prints P5-TSO_Hybrid and Nextera_N701-N703; the hybrid's 3' AC matches the bead end, so only bead-end fragments with an s7 end amplify exponentially."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    indexed_partner = graph.input("indexed_partner", "Companion indexed 600 pg tagmentation reaction",
                                  MaterialKind.MOLECULAR, state=indexed.state)
    first_pool = clean_pair("indexed_pair", indexed, indexed_partner, state=indexed.state)
    other_pool = graph.input("other_indexed_pair", "Second purified pair of indexed aliquots (10 µl)",
                             MaterialKind.MOLECULAR, state=first_pool.state)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=first_pool.state)
    graph.react("combine_library", "Combine the two separately purified 10 µl eluates",
                StepKind.POOL, ((first_pool, InputRole.TEMPLATE), (other_pool, InputRole.TEMPLATE)),
                (library,))
    acquisition_source = SI + " Preparation of Drop-Seq cDNA Library for Sequencing, pp. 3–4."
    sample = graph.product("final_bioanalyzer_sample", "Aliquot of combined indexed library for BioAnalyzer HS",
                           MaterialKind.MOLECULAR)
    retained = graph.product("library_stock", "Indexed library retained for loading",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_qc", "Withdraw a BioAnalyzer aliquot from the two combined eluates",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sample, retained),
                changes_molecule=False, source=acquisition_source)
    measured = graph.product("final_concentration", "Concentration estimate for the indexed pool",
                             MaterialKind.CONDITION)
    measured_sample = graph.product("assayed_final_library", "Assayed BioAnalyzer aliquot",
                                    MaterialKind.QC)
    graph.react("measure_final_library", "Measure the concentration on a BioAnalyzer High Sensitivity chip",
                StepKind.GENERIC, ((sample, InputRole.TEMPLATE),), (measured_sample, measured),
                changes_molecule=False, source=acquisition_source)
    graph.mark_terminal(Terminal(measured_sample.id, Disposition.QC, "Outside the sequencing preparation."))
    ht1 = graph.input("ht1", "Reported NextSeq HT1 loading buffer", MaterialKind.CONDITION)
    loaded = graph.product("nextseq_input", "Measured SeqA library diluted to 4.67 pM for NextSeq 500",
                           MaterialKind.LIBRARY, state=retained.state)
    graph.react("dilute_for_loading", "Dilute the retained indexed library in HT1 for sequencing",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (ht1, InputRole.CONDITION),
                                   (measured, InputRole.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
    r1_stock = graph.input("nextseq_custom_r1", "Separately supplied Read1CustomSeqA for NextSeq Read 1",
                           MaterialKind.OLIGO, state=Construct([seg("Custom Read 1", custom_r1(variant))]),
                           source=acquisition_source)
    flow_cell = graph.product("nextseq_ready", "SeqA indexed library with separate instrument priming stock",
                              MaterialKind.LIBRARY, state=loaded.state)
    instrument = graph.input("nextseq_500", "Illumina NextSeq 500",
                             MaterialKind.CONDITION, source=acquisition_source)
    graph.react("configure_custom_read1", "Submit the library and supply the separate custom Read 1 primer",
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (r1_stock, InputRole.STRUCTURAL),
                                   (instrument, InputRole.CONDITION)),
                (flow_cell,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("nextseq_custom_r1", instrument.id, "configure_custom_read1",
                                  "nextseq_ready"), acquisition_source)
    graph.sequence(flow_cell, SequencingPlan(
        library=final, primers=seq_primers(variant), acquired_roles=("Read 1", "Read 2"),
        read_lengths=READ_LENGTHS, unassigned_roles=UNASSIGNED_INDEX_ROLES,
        read_uses={"Read 1": "extract", "Read 2": "include"},
        limitation="Human–mouse comparison with SeqA and Read1CustomSeqA. The original "
                   "supplement specifies paired 20/50-base reads. GEO GSE66693 identifies "
                   "GSM1629192 as a corresponding human–mouse Drop-seq library on NextSeq 500. "
                   "The deposit identity does not specify instrument index cycles."))
    graph.declare_reviewed_scope(("allocate_final_qc", "measure_final_library", "ht1",
                                  "dilute_for_loading", "nextseq_input"), acquisition_source)
    graph.declare_reviewed_scope((
        "cells","barcoded_beads","droplet_device","partition_capture","breakage_reagents",
        "break_droplets","released_beads","capture_washes","wash_capture_beads","rt_ready_beads",
        "reverse_transcriptase",
        "reverse_transcribe","tso","template_switch","exonuclease_i","exo_digest","exo_wash_medium",
        "exo_wash","smart_primer","preamp_polymerase",
        "preamp","preamp_partner","preamp_pair_pool","preamp_pair_beads","preamp_pair_cleanup",
        "allocate_tagment","transposome","tn5","tagment","p5_primer","p7_primer",
        "library_polymerase","library_pcr","indexed_partner","indexed_pair_pool",
        "indexed_pair_beads","indexed_pair_cleanup","other_indexed_pair","combine_library","library"),source)
    return graph.require_publishable()
