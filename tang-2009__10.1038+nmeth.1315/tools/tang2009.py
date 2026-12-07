"""Sequence model for Tang 2009 single-cell mRNA sequencing.

The defining 2009 method used an unbarcoded SOLiD fragment library.  The 16-plex
P2 adapter belongs to the 2010 Nature Protocols extension and is deliberately not
part of :func:`final_library`.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, revcomp, complement_segments
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, Terminal, InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind)
UP1_HANDLE = "ATATGGATCCGGCGCGCCGTCGAC"
UP2_HANDLE = "ATATCTCGAGGGCGCGCCGGATCC"
DT_LEN = 24
UP1 = UP1_HANDLE + "T" * DT_LEN
UP2 = UP2_HANDLE + "T" * DT_LEN
AUP1, AUP2 = UP1, UP2


def amplified_cdna():
    return Construct([Segment("UP2 handle", UP2_HANDLE), Segment("poly(T)", "T"*24),
                      role("cDNA", "transcript-derived DNA"), Segment("poly(A)", "A"*24),
                      Segment("UP1 handle'", revcomp(UP1_HANDLE))], name="Tang native cDNA PCR daughter")


def role(name, text):
    return Segment(name, "["+text+"]", placeholder=True)


def native_state(stage):
    sc=Scene()
    if stage == "sample":
        sc.strand("rna", [role("RNA", "cellular RNA; poly(A) transcripts are RT substrates")])
        sc.strand("other", [role("other", "other lysate polymers; recovery not class-resolved")])
        return sc
    if stage in ("rt", "exo", "tail"):
        parts=[Segment("UP1",UP1),role("copy","first-strand DNA copy of RNA")]
        if stage == "tail": parts += [role("TdT tail","variable 3′ poly(dA) tail; length unassigned")]
        sc.strand("first",parts,label="native first-strand cDNA")
    elif stage == "second":
        sc.strand("second",list(amplified_cdna()),label="representative complete UP2-extended second strand")
        sc.strand("original",[Segment("UP1",UP1),role("first copy","original first-strand DNA"),role("tail","variable TdT poly(dA)")],label="original first strand; annealed extent unassigned")
    elif stage in ("pcr", "blocked"):
        parts=list(amplified_cdna())
        sc.strand("daughter",parts,label="PCR daughter",mod5="NH2-C6" if stage=="blocked" else "")
        sc.anneal("daughter_complement",complement_segments(parts),to="daughter",pair=("UP2 handle'","UP2 handle"),unpaired=("cDNA'",),mod5="NH2-C6" if stage=="blocked" else "")
        sc.strand("originals",[role("originals","possible co-carried original cDNA / prior PCR templates; amine status is lineage-specific")])
    elif stage in ("fragment", "repaired"):
        sc.strand("fragments",[role("fragments","80–130 bp sheared DNA; internal fragments plus possible NH2-C6 terminal fragments")])
        sc.strand("opposite",[role("opposite","opposite fragment strands; exact repair geometry unassigned" if stage=="repaired" else "opposite fragment strands / shearing ends unassigned")])
        sc.strand("blocked_end",[role("blocked WTA end","separate NH2-C6-primer-derived terminal fragment; blocking survives shearing and is not automatically removed by end repair")],mod5="NH2-C6")
    elif stage in ("ligated", "library"):
        if stage=="ligated":
            sc.strand("top",[Segment("P1",P1_TOP),role("insert","sheared DNA fragment"),Segment("native P2 upper including distal TT",P2_TOP)],label="native ligated strand; nick/fill extent unassigned")
            sc.strand("opposite",[Segment("native P2 lower",P2_BOTTOM),role("opposite insert","opposite fragment strand"),Segment("P1 lower",P1_BOTTOM)],label="opposite native strand; not completed PCR duplex")
            sc.junction("top", "P1", "insert", "Selected P1-to-insert bond")
            sc.junction("opposite", "native P2 lower", "opposite insert",
                        "Selected P2-to-insert bond")
        else:
            parts=list(final_library());sc.strand("daughter",parts,label="SOLiD PCR daughter")
            sc.anneal("opposite",complement_segments(parts),to="daughter",pair=("SOLiD P1'","SOLiD P1"))
        sc.strand("residuals",[role("residuals","possible unligated / blocked terminal fragments and original ligated templates; recovery unassigned")])
    sc.strand("rna",[role("RNA residual","original RNA or RNA fragments; this capped source does not assign its chemical/physical fate")])
    sc.strand("other",[role("lysate residual","possible co-carried lysate polymers; recoveries not class-resolved")])
    if stage not in ("rt",):
        sc.strand("primer_fragments",[role("primer fragments","ExoI products / surviving oligo; digestion is not physical removal")])
    return sc



# Unbarcoded SOLiD adapters, verbatim from the 2009 Nature Methods Supplementary Table
# (Supplementary Data, `41592_2009_BFnmeth1315_MOESM306_ESM.xls`), which prints
# "P1 Adaptor (Upper/Lower strand)", "P2 Adaptor (Upper/Lower strand)" and
# "Library PCR Primer 1/2" in spaced triplets; the lower strands are written 3'->5'
# there and are stored here 5'->3'.
P1_TOP = "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"
P1_BOTTOM = "ATCACCGACTGCCCATAGAGAGGAAAGCGGAGGCGTAGTGGTT"
P2_TOP = "AGAGAATGAGGAACCCGGGGCAGTT"
P2_BOTTOM = "CTGCCCCGGGTTCCTCATTCTCT"
LIBRARY_PCR_1 = "CCACTACGCCTCCGCTTTCCTCTCTATG"
LIBRARY_PCR_2 = "CTGCCCCGGGTTCCTCATTCT"

# The later 2010 protocol adds a 19-nt internal adapter and one of sixteen 6-nt
# barcodes to P2.  These constants identify the extension without presenting it
# as part of the defining 2009 construct.  Source: Tang et al. 2010, Nat Protoc
# 5:516-535 (PMC3847604), which prints all sixteen "CGCCTTGGCCGTACAGCAG<6-nt
# barcode>AGAGAATGAGGAACCCGGGGCAGTT" P2 adapters and the two 16Barcode library
# PCR primers.
BARCODE2010_INTERNAL = "CGCCTTGGCCGTACAGCAG"
BARCODE2010_LEN = 6
BARCODE2010_COUNT = 16


def final_library() -> Construct:
    """2009 unbarcoded SOLiD library, shown in the orientation P1 -> insert -> P2."""
    return Construct([
        Segment("SOLiD P1", P1_TOP, "p5"),
        Segment("cDNA fragment", "XXXXXXXX...XXXXXXXX", placeholder=True),
        # PCR primer 2 leaves this 23-nt P2-derived end in the amplified library.
        Segment("SOLiD P2", revcomp(P2_BOTTOM), "p7"),
    ], name="Tang 2009 unbarcoded SOLiD library")


def solid_adapter_geometry():
    scenes=[]
    for name,top,bottom in (("P1",P1_TOP,P1_BOTTOM),("P2",P2_TOP,P2_BOTTOM)):
        sc=Scene();sc.strand("top",[Segment("top",top)])
        if name=="P1":
            lower=[Segment("paired",bottom[:-2]),Segment("distal TT",bottom[-2:])]
            sc.anneal("lower",lower,to="top",pair=("paired","top"))
        else:
            sc=Scene();sc.strand("top",[Segment("paired",top[:-2]),Segment("distal TT",top[-2:])])
            sc.anneal("lower",[Segment("paired lower",bottom)],to="top",pair=("paired lower","paired"))
        sc.ligation_end("top","top" if name=="P1" else "paired",kind="blunt",owner="adapter",text="fragment-facing blunt end; distal 3′ TT retained")
        scenes.append(sc)
    return AdapterLigationGeometry.known("blunt",*scenes,statement="Published Table9 gives both unbarcoded adapter strands; fragment-facing blunt end and distal 3′ TT are distinct ends. No unreported adapter phosphorylation is assigned.")


def protocol_graph():
    source="https://doi.org/10.1038/nmeth.1315; Online Methods Single-cell cDNA preparation and mRNA-Seq library preparation; published Table9"
    g=ProtocolGraph("Tang 2009",authority=source)
    M,R,K=MaterialKind,InputRole,StepKind
    def inp(i,label,kind=M.CATALYST,state=None):return g.input(i,label,kind,state=state)
    def prod(i,label,stage,kind=M.MOLECULAR,*,chemical_state=None):
        return g.product(i,label,kind,state=native_state(stage),chemical_state=chemical_state)
    def cleanup(i,label,x):
        reagent=inp(i+"_selection",label+" recovery; exact chemistry unassigned",M.SELECTION)
        y=g.product(i+"_retained",label+" retained mixture",x.kind,state=x.state,chemical_state=x.chemical_state)
        waste=g.product(i+"_waste","unretained fraction; class composition unassigned",M.WASTE)
        g.react(i,label,K.CLEANUP,((x,R.TEMPLATE),(reagent,R.SELECTION)),(y,waste));g.discard(waste,"physically unretained fraction; no complete RNA/oligo clearance asserted")
        return y
    def allocate(identifier, label, material, amount):
        aliquot = g.product(identifier + "_aliquot", amount, material.kind,
                            state=material.state, chemical_state=material.chemical_state)
        remainder = g.product(identifier + "_remainder", "Remaining stock, if any",
                              material.kind, state=material.state, chemical_state=material.chemical_state)
        g.react(identifier, label, K.SPLIT, ((material, R.TEMPLATE),),
                (aliquot, remainder), changes_molecule=False)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Residual amount and fate are unassigned."))
        return aliquot

    cell=g.input("cell","single-cell lysate",M.BIOLOGICAL,state=native_state("sample"),primary=True)
    up1=inp("up1","UP1",M.OLIGO,Construct([Segment("UP1",UP1)]));up2=inp("up2","UP2",M.OLIGO,Construct([Segment("UP2",UP2)]))
    rt=inp("rt","reverse transcriptase; enzyme identity deferred to cited predecessor")
    first=prod("first","UP1-primed ss cDNA plus original RNA","rt")
    excess_up1=g.product("excess_up1","Unincorporated UP1 from reverse transcription",
                         M.OLIGO,state=up1.state)
    g.react("reverse_transcribe","UP1 reverse transcription 50°C30min; 70°C15min inactivation",K.REVERSE_TRANSCRIPTION,((cell,R.TEMPLATE),(up1,R.STRUCTURAL),(rt,R.CATALYST)),(first,excess_up1))
    exo=inp("exoi","Exonuclease I");clean=prod("primer_digested","cDNA mixture plus primer hydrolysates","exo")
    g.react("remove_up1","Digest nonreactive UP1 with Exonuclease I",K.DIGESTION,((first,R.TEMPLATE),(excess_up1,R.TEMPLATE),(exo,R.CATALYST)),(clean,))
    tdt=inp("tdt","TdT");datp=inp("datp","dATP",M.CONDITION);tail=prod("tailed","poly(dA)-tailed native first strand","tail")
    g.react("tail","TdT poly(dA) tailing; native tail length unassigned",K.TAILING,((clean,R.TEMPLATE),(tdt,R.CATALYST),(datp,R.CONDITION)),(tail,))
    poly_a = Segment("representative poly(dA) tail window", "A" * DT_LEN, inferred=True)
    up2_contact = Scene()
    up2_contact.strand("tailed first strand", [poly_a], label="INFERRED — sufficient poly(dA) interval")
    up2_contact.anneal("UP2", [Segment("UP2 5′ handle", UP2_HANDLE), Segment("UP2 dT arm", "T" * DT_LEN)],
                       to="tailed first strand", pair=("UP2 dT arm", poly_a.name),
                       unpaired=("UP2 5′ handle",))
    g.annotate(DetailView(tail.id, "INFERRED — UP2 contact on the first-strand poly(dA) tail",
                          "Tang’s defining methods assign UP2 to the first-strand tail. This reference shows "
                          "a full dT arm on a sufficient window, with the actual tail length and register unresolved.",
                          state=up2_contact))
    pol=inp("cdna_polymerase","cDNA DNA polymerase; cited predecessor conditions not reread")
    second=prod("second","actual UP2-extended strands plus original first strands","second")
    g.react("second_strand","Extend UP2 on poly(dA)-tailed cDNA",K.EXTENSION,((tail,R.TEMPLATE),(up2,R.STRUCTURAL),(pol,R.CATALYST)),(second,))
    pcr_up1=inp("pcr_up1","UP1 supplied for cDNA amplification after Exonuclease I",
                M.OLIGO,up1.state)
    copied_up1 = Segment("UP1 complement in a complete UP2 copy", revcomp(UP1), inferred=True)
    source_contact = Segment("UP1 PCR primer", UP1)
    contact_view = Scene()
    contact_view.strand("complete_copy", [copied_up1],
                        label="INFERRED — UP1 copy window on a complete second strand")
    contact_view.anneal("pcr_up1", [source_contact], to="complete_copy",
                        pair=(source_contact.name, copied_up1.name))
    g.annotate(DetailView(
        second.id, "INFERRED — UP1 contact after a complete UP2 extension",
        "This pairing follows if UP2 extension copied through the full UP1 region. "
        "The selected source does not establish the copied extent or the original poly(dA) tail register.",
        state=contact_view,
    ))
    amp=prod("cdna_amplified","20-cycle cDNA daughters plus residual originals","pcr",
             chemical_state=amplified_cdna())
    pcr_program=inp("cdna_pcr_program","20 cycles: 95 °C 30 s, 67 °C 1 min, 72 °C 6 min plus 6 s per cycle",M.CONDITION)
    g.react("cdna_pcr","Amplify the UP2-extended cDNA with UP1 and UP2",K.PCR,((second,R.TEMPLATE),(pcr_up1,R.STRUCTURAL),(up2,R.STRUCTURAL),(pol,R.CATALYST),(pcr_program,R.CONDITION)),(amp,),geometry=PCRGeometry.unavailable(second.state,reason="Actual UP2-extended native strands, first-strand originals and residual RNA enter PCR; variable tail/landing positions are not assigned exact geometry."))
    recovered=cleanup("cdna_cleanup","Purify first PCR product",amp)
    blocked_input = allocate("allocate_blocked_pcr", "Draw a portion for blocked-primer PCR",
                             recovered, "Portion of purified first PCR product")
    astate=Scene();astate.strand("aup1",[Segment("AUP1",AUP1)],mod5="NH2-C6")
    bstate=Scene();bstate.strand("aup2",[Segment("AUP2",AUP2)],mod5="NH2-C6")
    a1=inp("aup1","NH2-C6-UP1",M.OLIGO,astate);a2=inp("aup2","NH2-C6-UP2",M.OLIGO,bstate)
    blocked=prod("blocked","amine-primer-derived daughters; prior templates distinct","blocked")
    blocked_geometry = PCRGeometry.exact(
        blocked_input.chemical_state,
        PCRPrimer("NH2-C6-UP2", AUP2, len(AUP2)),
        PCRPrimer("NH2-C6-UP1", AUP1, len(AUP1)),
        statement="Both full primers face inward on the representative purified PCR daughter. "
                  "Their 5′ amines are carried by newly synthesized strands.",
    )
    blocked_program=inp("blocked_pcr_program","Nine source-reported amplification cycles",M.CONDITION)
    g.react("blocked_pcr","Amplify the purified aliquot with NH2-C6-UP1 and NH2-C6-UP2",K.PCR,((blocked_input,R.TEMPLATE),(a1,R.STRUCTURAL),(a2,R.STRUCTURAL),(pol,R.CATALYST),(blocked_program,R.CONDITION)),(blocked,),geometry=blocked_geometry)
    g.declare_reviewed_scope((pcr_program.id,blocked_program.id),source)
    recovered=cleanup("blocked_cleanup","Purify amine-primer PCR products",blocked)
    library_input = allocate("allocate_solid", "Draw the selected cDNA for SOLiD preparation",
                             recovered, "Typically 200–500 ng of purified cDNA")
    shear=inp("covaris","Covaris S2; 200–500ng cDNA (0.5–3kb) to80–130bp",M.CONDITION)
    fragments=prod("fragments","sheared internal and end-blocked fragments","fragment")
    g.react("fragment","Shear cDNA to80–130bp",K.FRAGMENTATION,((library_input,R.TEMPLATE),(shear,R.CONDITION)),(fragments,))
    repair=inp("end_repair_mix","SOLiD low-input end repair; vendor implementation unread")
    repaired=prod("repaired","repaired native fragments; detailed end chemistry bounded","repaired")
    g.react("repair","Repair fragment ends; low-input kit details deferred",K.END_REPAIR,((fragments,R.TEMPLATE),(repair,R.CATALYST)),(repaired,))
    adapters=inp("adapters","published P1/P2 strands; no index",M.ADAPTER,(P1_TOP,P1_BOTTOM,P2_TOP,P2_BOTTOM))
    ligase=inp("ligase","DNA ligase");ligated=prod("ligated","native P1/P2 ligated strands and residual classes","ligated")
    g.react("ligate","Ligate unbarcoded P1/P2 adapters",K.LIGATION,((repaired,R.TEMPLATE),(adapters,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),geometry=solid_adapter_geometry())
    gel=inp("gel","6%PAGE;150–200bp fraction",M.SELECTION)
    selected=g.product("selected","selected native ligated population",M.MOLECULAR,state=ligated.state)
    w=g.product("offsize","unselected gel fractions",M.WASTE)
    g.react("size_select","Excise150–200bp gel fraction",K.SELECTION,((ligated,R.TEMPLATE),(gel,R.SELECTION)),(selected,w));g.discard(w,"outside excised gel fraction")
    f=inp("lib_primer_1","Library PCR Primer1",M.OLIGO,Construct([Segment("primer1",LIBRARY_PCR_1)]));r=inp("lib_primer_2","Library PCR Primer2",M.OLIGO,Construct([Segment("primer2",LIBRARY_PCR_2)]))
    lib=prod("amplified_library","SOLiD daughters plus possibly co-carried native substrates","library",M.LIBRARY)
    g.react("library_pcr", "Amplify the selected library by PCR (8–10 cycles)", K.PCR,
            ((selected, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
             (pol, R.CATALYST)), (lib,), geometry=StrandPCRGeometry(
                selected.state, (
                    PCRStrandContact("opposite", f.id, f.state, len(f.state)),
                    PCRStrandContact("top", r.id, r.state, len(r.state)),
                ),
                "The source table gives the P1/P2 adapter strands and the two library PCR "
                "primers. These checks cover separate local matches on the retained adapter-bearing "
                "strands. Native nick/fill topology and full heterogeneous product geometry remain open.",
            ))
    qc = g.product("flashgel_aliquot", "PCR aliquot for FlashGel", M.QC)
    retained = g.product("library_after_flashgel", "PCR product retained for library purification",
                         M.LIBRARY, state=lib.state)
    g.react("allocate_flashgel", "Withdraw a PCR aliquot to check cycle sufficiency",
            K.SPLIT, ((lib, R.TEMPLATE),), (qc, retained), changes_molecule=False)
    flashgel = inp("flashgel", "Standard Lonza FlashGel", M.CONDITION)
    result = g.product("flashgel_result", "Visualized PCR aliquot", M.QC)
    g.react("measure_flashgel", "Check amplification by FlashGel", K.GENERIC,
            ((qc, R.TEMPLATE), (flashgel, R.CONDITION)), (result,), changes_molecule=False)
    g.mark_terminal(Terminal(result.id, Disposition.QC,
                             "Visualization determines the necessary cycle count within the reported 8–10 range."))
    final=cleanup("library_cleanup","Purify SOLiD fragment library",retained)
    g.sequence(final,SequencingPlan(acquired_roles=("Read 1",),read_uses={"Read 1":"include"},read_lengths={"Read 1":50},limitation="Online Methods declares50-base SOLiD; supplementary runs also35mer. Emulsion PCR uses500pg library and1.6billion P1-primed beads; bead-primer/linkage/full emulsion chemistry and loaded sequencing oligo remain outside this library-preparation graph."))
    g.declare_reviewed_scope(("blocked_cleanup_selection","cdna_cleanup_selection","cdna_polymerase","covaris","datp","end_repair_mix","exoi","gel","library_cleanup_retained","library_cleanup_selection","ligase","rt","tdt","cell","up1","up2","pcr_up1","reverse_transcribe","remove_up1","tail","second_strand","cdna_pcr","cdna_cleanup","aup1","aup2","blocked_pcr","blocked_cleanup","fragment","repair","adapters","ligate","size_select","lib_primer_1","lib_primer_2","library_pcr","library_cleanup"),source)
    g.declare_reviewed_scope(("allocate_blocked_pcr", "allocate_solid", "allocate_flashgel",
                              "flashgel", "measure_flashgel"), source)
    return g.require_publishable()
