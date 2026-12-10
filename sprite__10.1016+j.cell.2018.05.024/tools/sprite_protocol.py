from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Row, Scene, Segment, bases_pair, feature, revcomp
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from assembly_geometry import pcr_product
from interaction_capture import FixedMolecularComplex
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind, Terminal)
from sprite import CompositeIdentifier, ligation_round_rows

def tag(name: str, part: int):
    return Segment(name, "["+name+"]", "cbc", placeholder=True,
        feature=feature(name.lower().replace(" ", "_"), "inline_barcode", "combinatorial",
                        group="sprite_cluster", part=f"round {part}",
                        whitelist="original 2018 Table S5 tag families"))


def bulk_barcode() -> tuple[list[Segment], CompositeIdentifier]:
    parts=[tag(name,i) for i,name in enumerate(
        ("DPM tag", "Odd tag 1", "Even tag", "Odd tag 2", "Terminal tag"),1)]
    return parts, CompositeIdentifier("sprite_cluster", "spatial complex", tuple(x.name for x in parts))


# Original 2018 Methods, Final Library Amplification Primers. The source calls
# these Read1/Read2 primers, but they are library PCR oligos, not loaded primers.
PCR_FORWARD=il.TRUSEQ_P5_FULL
ARTICLE_PRIMER_INDEX="GCCTAGCC"
PCR_REVERSE=il.P7+ARTICLE_PRIMER_INDEX+il.TRUSEQ_READ2
DPM_QC_FORWARD="TACACGACGCTCTTCCGATCT"
DPM_QC_REVERSE="TGACTTGTCATGTCTTCCGATCT"
AUTHOR_GUIDE="Guttman lab DNA SPRITE guide, last edited August 9, 2018, sections 3.5 and 5.4 (pp. 9, 20–22)"
ORDERING_OLIGOS=(
 ("DPM Top Plate6-A1", "/5Phos/AAACACCCAAGATCGGAAGAGCGTCGTGTA/3SpC3/"),
 ("DPM Bottom DPM6bot1", "/5Phos/TGACTTGTCATGTCTTCCGATCTTGGGTGTTTT"),
 ("Odd Top Odd2Top1", "/5Phos/CAAGTCAAGCTAGATTCCACGAAG"),
 ("Odd Bottom Odd2Bo1", "/5Phos/GACAACTCTTCGTGGAATCTAGCT"),
 ("Even Top Even2Top1", "/5Phos/AGTTGTCACGTCAGCCGCAGTATC"),
 ("Even Bottom Even2Bo1", "/5Phos/TGACTTGGATACTGCGGCTGACGT"),
 ("Terminal Top NYTop1_Stg", "/5Phos/AGTTGTCACCATAATAAGATCGGAAGA"),
 ("Terminal Bottom NYBot1_Stg", "CAGACGTGTGCTCTTCCGATCTTATTATGGT"),
)


def oligos():
    return ["Representative first-well ordering oligos from original Table S5; these do not assign one well to every library.",
            *[name+": "+seq for name,seq in ORDERING_OLIGOS],
            "Library PCR forward: "+PCR_FORWARD,
            "Library PCR reverse (article example; guide name 2P_barcoded_85): "+PCR_REVERSE,
            "DPMQCprimerF (historical author-guide QC branch): "+DPM_QC_FORWARD,
            "DPMQCprimerR (historical author-guide QC branch): "+DPM_QC_REVERSE]


TITLE="SPRITE — split-pool tagging of spatial complexes"
NOTES="01_sprite.html"
SOURCE='Defining source: <a href="https://doi.org/10.1016/j.cell.2018.05.024">Quinodoz et al., <i>Cell</i> (2018)</a>.'
SUMMARY="Crosslinked multi-molecule complexes are immobilized and repeatedly split across 96 tag wells; molecules that remain in one complex acquire the same five-part barcode without proximity-ligating the genomic fragments to one another."
CAVEAT="This page models the DNA branch. Barcode-tag ligations are covalent; genomic fragments in a cluster remain separate. The displayed PCR arms follow the original 2018 printed primers, with one i7 and no i5. Internal tag roles and unassembled junctions are bracketed rather than assigned physical barcode widths."
TAGS,CLUSTER_ID=bulk_barcode()
# Methods final-DNA diagram establishes DPM at both genomic ends. Retain
# this distinction; source tag roles are not stand-ins for all intervening bases.
FINAL_LIBRARY=Construct([
    Segment("PCR forward arm",PCR_FORWARD,"p5"), TAGS[0],
    Segment("DPM/genome junction", "[junction]",placeholder=True),
    Segment("genomic DNA", "[genomic DNA]",placeholder=True),
    Segment("opposite DPM and junction", "[opposite DPM/junction]",placeholder=True),
    TAGS[1],Segment("Odd/Even junction","[junction]",placeholder=True),
    TAGS[2],Segment("Even/Odd junction","[junction]",placeholder=True),
    TAGS[3],Segment("Odd/Terminal junction","[junction]",placeholder=True),
    TAGS[4],Segment("Terminal/PCR junction","[junction]",placeholder=True),
    Segment("Read2 arm reverse complement",revcomp(il.TRUSEQ_READ2),"r2"),
    Segment("i7 reverse complement",revcomp(ARTICLE_PRIMER_INDEX),"cbc",
            feature=feature("sample_index_i7","sample_index","fixed")),
    Segment("P7 reverse complement",il.P7_RC,"p7")],name="SPRITE DNA endpoint: known PCR arms, logical tag roles")
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.TRUSEQ["I1"],sp.TRUSEQ["R2"])
CLUSTER_ID.bind(FINAL_LIBRARY)
FINAL_CAPTION="Known PCR arms flank a schematic DNA/tag chain. DPM is present at both genomic ends; five logical tag roles define the cluster identifier. Bracketed junctions and tag roles do not assign physical lengths or exact barcode-cycle coordinates."
SEQUENCING_INTRO="The original article specifies paired-end reads of at least 115 bases in Read 1 and 100 in Read 2 on HiSeq 2500 or NextSeq 500. Read 1 supplies DPM and genomic information; Read 2 supplies the remaining tag chain. The model does not substitute these minima for an exact acquired cycle count."
READ_MINIMUMS={"Read 1":115,"Read 2":100}
READ_LENGTHS={}
READ_SPECS=(sp.read_spec("Read 1","at least 115","DPM at beginning, then genomic information; exact modeled spans unresolved","extract_then_include"),
            sp.read_spec("Read 2","at least 100","remaining split-pool tags; physical junction spans not reconstructed","extract"),
            sp.read_spec("Index 1 (i7)","unassigned run; "+str(len(ARTICLE_PRIMER_INDEX))+"-base index","sample index from printed PCR primer example","undetermined"))
SHOW_READ_CONTENT=False
SEQUENCING_UNAVAILABLE="The full physical tag and junction chain is not reconstructed here. Known PCR arms establish standard sequencing-primer sites, but bracketed interior roles cannot establish exact barcode-cycle coordinates. This is a model limitation, not a claim of absent source sequences."

COMPLEX=FixedMolecularComplex(("DNA fragment A","DNA fragment B","RNA/protein-associated nucleic acid"),"DSG/formaldehyde",label="spatial complex")
INITIAL_ROWS=tuple(COMPLEX.complex().rows())
INITIAL_NAME="Native multi-molecule chromatin complex"

def sections(): return [
 ("Crosslink, isolate and fragment chromatin",COMPLEX.complex().rows(),"DSG and formaldehyde preserve separate molecules in one multiway complex; sonication and DNase make sequenceable fragments."),
 ("Immobilize intact complexes and repair DNA ends",COMPLEX.complex().rows(),"The drawn members remain separate molecules in one bead-bound complex. Low complex loading and detergent washes reduce accidental co-barcoding. T4 PNK, NEBNext End Repair and Klenow exo− dA-tailing create a common ligation substrate."),
 ("Perform five split-pool tag ligations",ligation_round_rows(TAGS),"The published order is DPM, Odd, Even, Odd, Terminal. Original Table S5 supplies the actual ordering oligos; barcode-column lengths and invariant flanks must be distinguished from complete tag lengths."),
 ("Reverse crosslinks and PCR-complete the library",[Row(chunks=[("PCR arm → DPM → genomic DNA → opposite DPM → Odd → Even → Odd → Terminal → PCR arm",None,False)])],"Terminal and DPM arms provide the two library-PCR entry sites; molecules are grouped after sequencing by the full tag combination."),
]


def _dpm_domains():
    top = ORDERING_OLIGOS[0][1].removeprefix("/5Phos/").removesuffix("/3SpC3/")
    bottom = ORDERING_OLIGOS[1][1].removeprefix("/5Phos/")
    tag_top = top[:-len(DPM_QC_FORWARD)]
    bottom_tag = bottom[len(DPM_QC_REVERSE):-1]
    if revcomp(tag_top) != bottom_tag or not bottom.endswith("T"):
        raise ValueError("The chosen source DPM pair must have one 3′ T overhang.")
    return top, bottom, tag_top, bottom_tag


def _tag_stock(index):
    top_name, top_order = ORDERING_OLIGOS[2 * index]
    bottom_name, bottom_order = ORDERING_OLIGOS[2 * index + 1]
    sc = Scene()
    if index == 0:
        top, bottom, core, complement = _dpm_domains()
        sc.strand(top_name, [Segment("top DPM core", core, feature=TAGS[0].feature),
                             Segment("top PCR arm", top[len(core):])], mod5="P", mod3="SpC3")
        sc.anneal(bottom_name, [Segment("bottom PCR arm", bottom[:len(DPM_QC_REVERSE)]),
                                Segment("bottom DPM core", complement, feature=TAGS[0].feature),
                                Segment("3′ T", bottom[-1:])],
                  to=top_name, pair=("bottom DPM core", "top DPM core"),
                  unpaired=("bottom PCR arm", "3′ T"), mod5="P")
        sc.overhang(bottom_name, "3′ T", polarity="3-prime", owner="adapter", text="DPM 3′ T")
    else:
        top = top_order.removeprefix("/5Phos/")
        bottom = bottom_order.removeprefix("/5Phos/")
        incoming = Segment("incoming 5′ tip", top[:7])
        top_core = Segment("paired top domain", top[7:])
        bottom_core = Segment("paired bottom domain", bottom[-len(top_core.top):])
        outer = Segment("bottom 5′ arm", bottom[:-len(top_core.top)])
        sc.strand(top_name, [incoming, top_core], mod5="P")
        sc.anneal(bottom_name, [outer, bottom_core], to=top_name,
                  pair=(bottom_core.name, top_core.name), unpaired=(outer.name,),
                  mod5="P" if bottom_order.startswith("/5Phos/") else "")
        sc.ligation_end(top_name, incoming.name, kind="cohesive", polarity="5-prime",
                        owner="adapter")
        if bottom_order.startswith("/5Phos/"):
            sc.mark(bottom_name, outer.name, "Outgoing 5′ tip for next round")
    return sc


def _tag_contact(previous_index, stock_index):
    """Check the conserved 5′ tips on the selected successive stock members."""
    previous = ORDERING_OLIGOS[2 * previous_index + 1][1].removeprefix("/5Phos/")[:7]
    incoming = ORDERING_OLIGOS[2 * stock_index][1].removeprefix("/5Phos/")[:7]
    if revcomp(previous) != incoming:
        raise ValueError("Successive SPRITE tag tips must pair antiparallel")
    joined = Scene()
    joined.strand("incoming", [Segment("incoming 5′ tip", incoming),
                               Segment("next tag", "[next tag]", placeholder=True)],
                  label="Incoming 5′-phosphorylated tag end", mod5="P")
    joined.anneal("recipient", [Segment("outgoing 5′ tip", previous),
                                Segment("preceding tag", "[preceding tag]", placeholder=True)],
                   to="incoming", pair=("outgoing 5′ tip", "incoming 5′ tip"),
                   label="Outgoing 5′-phosphorylated preceding tag end", mod5="P")
    donor = joined.overhang("incoming", "incoming 5′ tip", polarity="5-prime", owner="adapter")
    recipient = joined.overhang("recipient", "outgoing 5′ tip", polarity="5-prime", owner="substrate")
    return joined, (donor, recipient)


def _tagged_scene(completed_rounds, genomic_fragment):
    """One inferred continuous strand using representative Table S5 orders."""
    top, bottom, top_core, bottom_core = _dpm_domains()
    segments = [
        Segment("DPM distal arm", bottom[:len(DPM_QC_REVERSE)], inferred=True),
        Segment("DPM barcode-side core", bottom_core, inferred=True),
        Segment("DPM 3′ ligation T", bottom[-1:], inferred=True),
        genomic_fragment,
        Segment("Genomic 3′ dA", "A", inferred=True),
        Segment("Opposite DPM core", top_core, inferred=True),
        Segment("DPM forward-primer site", top[len(top_core):], inferred=True),
    ]
    distal_tags = [
        Segment(f"{label} bottom oligo", ORDERING_OLIGOS[2 * index + 1][1].removeprefix("/5Phos/"),
                inferred=True)
        for label, index in reversed(completed_rounds)
    ]
    scene = Scene()
    scene.strand("retained strand", [*distal_tags, *segments], mod3="SpC3",
                 label="INFERRED — continuous strand for representative tag orders")
    for left, right in zip(distal_tags, (*distal_tags[1:], segments[0])):
        scene.junction("retained strand", left.name, right.name, "Sealed tag-strand junction")
    scene.junction("retained strand", segments[2].name, genomic_fragment.name, "DPM to fragment")
    scene.junction("retained strand", segments[4].name, segments[5].name, "Fragment to opposite DPM")
    return scene


def _dpm_qc_branch(graph, tagged):
    """The author guide tests a separate aliquot before the four remaining tags."""
    remaining=graph.product("dpm_remaining", "DPM-tagged complexes continuing to split-pool tagging",
                            MaterialKind.MOLECULAR, state=tagged.state)
    aliquot=graph.product("dpm_qc_aliquot", "author-guide DPM QC aliquot", MaterialKind.MOLECULAR,
                          state=tagged.state)
    graph.react("split_dpm_qc", "Author guide: separate DPM-ligation QC aliquot", StepKind.SPLIT,
                ((tagged,InputRole.TEMPLATE),), (remaining,aliquot),
                source=AUTHOR_GUIDE, changes_molecule=False)
    release=graph.input("dpm_qc_release", "crosslink reversal and Proteinase K for QC aliquot",
                        MaterialKind.CONDITION, source=AUTHOR_GUIDE)
    top, bottom, tag_top, bottom_tag = _dpm_domains()
    template = Construct([
        Segment("DPM bottom primer region", bottom[:len(DPM_QC_REVERSE)]),
        Segment("Left DPM barcode complement", bottom_tag, "cbc", feature=TAGS[0].feature),
        Segment("DPM 3′ ligation T", bottom[-1:]),
        Segment("Genomic fragment", "[genomic fragment]", placeholder=True),
        Segment("Right DPM barcode", tag_top, "cbc", feature=TAGS[0].feature),
        Segment("DPM top primer region", top[-len(DPM_QC_FORWARD):]),
    ], name="Representative DNA strand with DPM at both ends")
    native = Scene()
    native.strand("DPM-tagged strand", list(template), label=template.name, mod3="SpC3")
    released=graph.product("dpm_qc_released", "released DPM-tagged DNA for QC",
                           MaterialKind.MOLECULAR, state=native, chemical_state=template)
    graph.react("release_dpm_qc", "Release DPM-tagged DNA from the QC aliquot", StepKind.DEPROTEINIZATION,
                ((aliquot,InputRole.TEMPLATE),(release,InputRole.CONDITION)), (released,),source=AUTHOR_GUIDE)
    column = graph.input("dpm_qc_column", "Clean and Concentrator column for released QC DNA",
                         MaterialKind.SELECTION, source=AUTHOR_GUIDE)
    cleaned = graph.product("dpm_qc_cleaned", "Column-cleaned DPM QC template",
                            MaterialKind.MOLECULAR, state=native, chemical_state=template)
    column_reject = graph.product("dpm_qc_column_reject", "Excluded column cleanup fraction",
                                  MaterialKind.WASTE)
    graph.react("clean_dpm_qc_template", "Column-clean released DPM QC template",
                StepKind.CLEANUP, ((released, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (cleaned, column_reject), source=AUTHOR_GUIDE)
    graph.discard(column_reject, "Outside the retained QC template fraction.")
    fwd_body = Construct([Segment("DPMQCprimerF", DPM_QC_FORWARD)], name="DPMQCprimerF")
    rev_body = Construct([Segment("DPMQCprimerR", DPM_QC_REVERSE)], name="DPMQCprimerR")
    fwd = graph.input("dpm_qc_forward", "DPMQCprimerF stock", MaterialKind.OLIGO,
                      state=fwd_body, source=AUTHOR_GUIDE)
    rev = graph.input("dpm_qc_reverse", "DPMQCprimerR", MaterialKind.OLIGO,
                      state=rev_body, source=AUTHOR_GUIDE)
    polymerase=graph.input("dpm_qc_polymerase", "Q5 Hot Start Master Mix for QC", MaterialKind.CATALYST,
                           source=AUTHOR_GUIDE)
    reagents = ((fwd, InputRole.STRUCTURAL), (rev, InputRole.STRUCTURAL),
                (polymerase, InputRole.CATALYST))
    extension = PrimerExtension(template, fwd_body, len(DPM_QC_FORWARD),
        "The QC forward primer binds the DPM top arm to make a complementary copy.",
        template_mod3="SpC3")
    copy = extension.product("Representative first DPM QC copy")
    duplex = Scene()
    duplex.strand("DPM-tagged strand", list(template), label=template.name, mod3="SpC3")
    duplex.anneal("QC copy", list(copy), to="DPM-tagged strand",
                  pair=(copy.segments[0].name, template.segments[-1].name),
                  unpaired=("5′ / Genomic fragment'",))
    paired = graph.product("dpm_qc_paired", "Paired intermediate within the DPM QC PCR",
                           MaterialKind.MOLECULAR, state=duplex, chemical_state=copy)
    graph.react("dpm_qc_first_copy", "Extend the forward QC primer on the released strand",
                StepKind.EXTENSION, ((cleaned, InputRole.TEMPLATE), *reagents), (paired,), geometry=extension, source=AUTHOR_GUIDE)
    geometry = PCRGeometry.exact(
        template, PCRPrimer("DPMQCprimerR", DPM_QC_REVERSE, anneal_nt=len(DPM_QC_REVERSE)),
        PCRPrimer("DPMQCprimerF", DPM_QC_FORWARD, anneal_nt=len(DPM_QC_FORWARD)),
        statement="The source QC primers use the two DPM strand regions. The DNA insert "
                  "and junction occupancy across the source population remain unassigned.",
        amplicon_id="dpm_qc_amplicons")
    product=graph.product("dpm_qc_amplicons", "DPM QC amplicons for concentration/size assessment",
                          MaterialKind.MOLECULAR, state=pcr_product(
                              geometry, rev_body, fwd_body, name="Representative DPM QC amplicon",
                              whole_placeholders=True))
    graph.react("dpm_qc_pcr", "Author guide: amplify DPM-ligation QC aliquot", StepKind.PCR,
                ((paired, InputRole.TEMPLATE), *reagents),(product,),
                source=AUTHOR_GUIDE, geometry=geometry)
    beads = graph.input("dpm_qc_ampure", "AMPure XP for the analytical PCR product",
                        MaterialKind.SELECTION, source=AUTHOR_GUIDE)
    qc = graph.product("dpm_qc_assessment", "Purified DPM QC material for concentration and size assessment",
                       MaterialKind.QC, state=product.state)
    excluded = graph.product("dpm_qc_ampure_reject", "Excluded post-PCR QC cleanup fraction",
                             MaterialKind.WASTE)
    graph.react("clean_dpm_qc_amplicons", "Bead-clean analytical amplicons before assessment",
                StepKind.CLEANUP, ((product, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (qc, excluded), source=AUTHOR_GUIDE)
    graph.discard(excluded, "Outside the retained QC assay fraction.")
    graph.mark_terminal(Terminal(qc.id, Disposition.QC,
        "The author guide assesses DPM-ligation yield and size on this analytical branch."))
    targets = ("split_dpm_qc", "dpm_qc_aliquot", "dpm_qc_release", "release_dpm_qc",
               "dpm_qc_column", "clean_dpm_qc_template", "dpm_qc_forward", "dpm_qc_reverse",
               "dpm_qc_polymerase", "dpm_qc_first_copy", "dpm_qc_pcr", "dpm_qc_amplicons",
               "dpm_qc_ampure", "clean_dpm_qc_amplicons", "dpm_qc_assessment")
    graph.declare_reviewed_scope(targets,AUTHOR_GUIDE)
    return remaining


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    chromatin=graph.input("chromatin_complex","native multi-molecule chromatin complex",
                          MaterialKind.BIOLOGICAL,state=INITIAL_ROWS,primary=True)
    crosslinker=graph.input("crosslinkers","DSG and formaldehyde",MaterialKind.CONDITION)
    fixed=graph.product("fixed_complex","crosslinked spatial complex",MaterialKind.MOLECULAR,state=COMPLEX.complex())
    graph.react("crosslink","Preserve multiway chromatin complexes",StepKind.CROSS_LINKING,
                ((chromatin,InputRole.TEMPLATE),(crosslinker,InputRole.CONDITION)),(fixed,))
    fragmentation=graph.input("fragmentation_condition","sonication and DNase fragmentation",
                              MaterialKind.CONDITION)
    fragmented=graph.product("fragmented_complex","fragmented but intact spatial complex",
                              MaterialKind.MOLECULAR,state=COMPLEX.complex())
    graph.react("fragment","Fragment nucleic acids within each fixed complex",
                StepKind.FRAGMENTATION,
                ((fixed,InputRole.TEMPLATE),(fragmentation,InputRole.CONDITION)),(fragmented,))
    nhs=graph.input("nhs_beads","NHS-functionalized beads",MaterialKind.SELECTION)
    immobilized=graph.product("immobilized_complex","bead-immobilized spatial complex",
                              MaterialKind.MOLECULAR,state=COMPLEX.complex())
    unbound=graph.product("unbound_complex","unbound spatial complexes",MaterialKind.WASTE)
    graph.react("immobilize","Covalently immobilize intact complexes on NHS beads",
                StepKind.AFFINITY_CAPTURE,
                ((fragmented,InputRole.TEMPLATE),(nhs,InputRole.SELECTION)),
                (immobilized,unbound))
    graph.discard(unbound,"complexes not immobilized on the sparsely loaded beads are washed away")
    # 2018 Methods "DNA Repair" (JATS lines 953-967): three bead-bound enzymatic
    # steps, each quenched with Modified RLT and buffer-exchanged.
    pnk=graph.input("t4_pnk","T4 Polynucleotide Kinase (NEB), 37 °C 1 h",MaterialKind.CATALYST)
    fragment_body = Segment("Retained genomic duplex interior", "XXXX", placeholder=True)
    phosphorylated_ends = Scene()
    phosphorylated_ends.strand(
        "top", [Segment("unassigned native end geometry", "X", placeholder=True),
                fragment_body, Segment("unassigned opposite native end", "X", placeholder=True)],
        mod5="p", label="Bead-associated fragment, 5′ phosphorylated")
    phosphorylated_ends.anneal(
        "bottom", [Segment("unassigned native end geometry", "x", placeholder=True),
                   Segment("paired genomic interior", "xxxx", placeholder=True),
                   Segment("unassigned opposite native end", "x", placeholder=True)],
        to="top", pair=("paired genomic interior", fragment_body.name), mod5="p",
        unpaired=("unassigned native end geometry", "unassigned opposite native end"),
        label="Opposing retained strand; initial end shape unassigned")
    phosphorylated=graph.product("phosphorylated_complex","immobilized complex with 5′-phosphorylated DNA ends",
                                 MaterialKind.MOLECULAR, state=phosphorylated_ends)
    graph.react("phosphorylate","Phosphorylate DNA ends with T4 PNK",StepKind.PHOSPHORYLATION,
                ((immobilized,InputRole.TEMPLATE),(pnk,InputRole.CATALYST)),(phosphorylated,))
    end_enzyme=graph.input("end_repair_enzymes","NEBNext End Repair Enzyme cocktail (T4 DNA polymerase, T4 PNK), 20 °C 1 h",
                           MaterialKind.CATALYST)
    insert = Construct([phosphorylated.state.strands["top"].segs[1]],
                       name="Retained bead-associated DNA fragment")
    blunt_view = blunt_duplex_scene(
        insert, label="Bead-associated DNA with repaired blunt ends",
        five_prime_phosphates=(True, True))
    blunted=graph.product("blunted_complex","immobilized complex with blunt, phosphorylated DNA ends",
                          MaterialKind.MOLECULAR, state=blunt_view)
    graph.react("end_repair","Blunt and phosphorylate DNA ends",StepKind.END_REPAIR,
                ((phosphorylated,InputRole.TEMPLATE),(end_enzyme,InputRole.CATALYST)),(blunted,))
    klenow=graph.input("klenow_exo_minus","Klenow fragment 3′→5′ exo− (NEBNext dA-tailing Module), 37 °C 1 h",
                       MaterialKind.CATALYST)
    duplex = repair_and_dA_tail(Construct(blunted.state.strands["top"].segs))
    repaired=graph.product("repaired_complex","immobilized complex with dA-tailed DNA ends",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(duplex))
    graph.react("da_tail","dA-tail DNA ends",StepKind.TAILING,
                ((blunted,InputRole.TEMPLATE),(klenow,InputRole.CATALYST)),(repaired,))
    ligase=graph.input("dna_ligase","2X Instant Sticky End Ligation Master Mix (NEB), 20 °C 1 h per round",MaterialKind.CATALYST)
    wash=graph.input("tag_wash","Modified RLT inactivation, pooling and three 45 °C SPRITE Wash Buffer washes",
                     MaterialKind.SELECTION)
    current=repaired
    round_ids=("dpm","odd_1","even","odd_2","terminal")
    round_labels=("DPM","Odd 1","Even","Odd 2","Terminal")
    previous_index = 0
    completed_rounds = []
    for identifier,label,stock_index in zip(round_ids,round_labels,(0,1,2,1,3)):
        stock = _tag_stock(stock_index)
        adapter=graph.input(identifier+"_adapter",label+" split-pool tag adapter",
                            MaterialKind.ADAPTER,state=stock)
        if stock_index == 0:
            if not bases_pair(_dpm_domains()[1][-1], duplex.three_prime_overhang):
                raise ValueError("The DPM adapter and genomic overhang must pair.")
            geometry = AdapterLigationGeometry.known(
                "cohesive", current.state, stock,
                statement="The source gives the DPM and dA-tail contact; Table S5 verifies the representative DPM 3′ T.")
        else:
            contact_scene, pair = _tag_contact(previous_index, stock_index)
            geometry = AdapterLigationGeometry.known(
                "cohesive", current.state, stock, contact_scene, contact_pairs=(pair,),
                statement="Cell Table S5 and the July 2018 DNA SPRITE guide §3.1–3.3 support "
                          "this local seven-base 5′ contact. The first DPM spacer blocks the "
                          "opposing seal, and the final "
                          "Terminal bottom strand lacks a 5′ phosphate.")
        previous_index = stock_index
        if stock_index:
            completed_rounds.append((label, stock_index))
        product=graph.product(identifier+"_tagged",label+"-tagged bead complex",
                              MaterialKind.MOLECULAR,
                              state=_tagged_scene(completed_rounds, fragment_body), inferred=True)
        graph.react("ligate_"+identifier,"Ligate the "+label+" split-pool tag",
                    StepKind.LIGATION,
                    ((current,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                     (ligase,InputRole.CATALYST)),(product,),
                    geometry=geometry)
        washed=graph.product(identifier+"_washed",label+"-tagged complexes after pooling and washes",
                             MaterialKind.MOLECULAR,state=product.state)
        free=graph.product(identifier+"_free_tags","unligated "+label+" tags",MaterialKind.WASTE)
        graph.react("wash_"+identifier,"Inactivate ligase, pool and wash away free "+label+" tags",
                    StepKind.CLEANUP,((product,InputRole.TEMPLATE),(wash,InputRole.SELECTION)),(washed,free))
        graph.discard(free,"Methods: free tags are removed by three 45 °C SPRITE Wash Buffer washes after each round")
        current=washed
        if identifier=="dpm":
            current=_dpm_qc_branch(graph,current)
    reversal=graph.input("crosslink_reversal","Proteinase K (NEB) 50 °C 1 h, then crosslink reversal overnight at 65 °C",
                         MaterialKind.CONDITION)
    released=graph.product("released_tagged_dna","released five-part-tagged DNA",
                           MaterialKind.MOLECULAR,
                           state=current.state, inferred=True)
    graph.react("reverse_crosslinks","Reverse crosslinks and release tagged DNA",
                StepKind.DEPROTEINIZATION,
                ((current,InputRole.TEMPLATE),(reversal,InputRole.CONDITION)),(released,))
    zymo=graph.input("zymo_column","Zymo DNA Clean and Concentrator, 7x Binding Buffer",MaterialKind.SELECTION)
    purified=graph.product("purified_tagged_dna","column-purified five-part-tagged DNA",
                           MaterialKind.MOLECULAR,state=released.state)
    zymo_flow=graph.product("zymo_flowthrough","column flow-through and washes",MaterialKind.WASTE)
    graph.react("column_cleanup","Isolate released DNA on Zymo columns",StepKind.CLEANUP,
                ((released,InputRole.TEMPLATE),(zymo,InputRole.SELECTION)),(purified,zymo_flow))
    graph.discard(zymo_flow,"unbound digestion material removed by the column")
    released=purified
    fwd_body = Construct([Segment("PCR forward", PCR_FORWARD)], name="DPM-arm library PCR primer")
    rev_body = Construct([Segment("PCR reverse", PCR_REVERSE)], name="Terminal-arm library PCR primer")
    fwd = graph.input("dpm_pcr_primer", fwd_body.name, MaterialKind.OLIGO, state=fwd_body)
    rev = graph.input("terminal_pcr_primer", rev_body.name, MaterialKind.OLIGO, state=rev_body)
    pol=graph.input("pcr_polymerase","Q5 Hot-Start Mastermix (NEB)",MaterialKind.CATALYST)
    amplified=graph.product("amplified_library","amplified SPRITE library before bead cleanup",MaterialKind.LIBRARY,state=FINAL_LIBRARY)
    geometry = StrandPCRGeometry(
        released.state, (PCRStrandContact("retained strand", fwd.id, fwd_body, len(DPM_QC_FORWARD)),),
        "The 2018 DNA guide §3.4 starts with the forward primer on the opposite DPM arm. "
        "Only the terminal 21 bases are used for that contact.")
    graph.react("library_pcr","PCR-complete the SPRITE library",StepKind.PCR,
                ((released,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                 (rev,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amplified,), geometry=geometry)
    first_copy = geometry.bindings()[0].product("Representative first library copy")
    terminal_overlap = ORDERING_OLIGOS[-1][1].removesuffix("TATTATGGT")
    reverse_contact = PrimerExtension(
        first_copy, rev_body, len(terminal_overlap),
        "The reverse primer's 3′ suffix pairs after the forward primer copies the Terminal bottom arm.")
    graph.annotate(DetailView("library_pcr", "Reverse PCR contact on the first library copy",
                              reverse_contact.statement, state=reverse_contact.rows()))
    library = amplified
    cleanup_scope = []
    for repeat, recovered_id in ((1, "first_spri_eluate"), (2, "library")):
        step = f"spri_cleanup_{repeat}"
        spri = graph.input(f"spri_beads_{repeat}", f"0.7× AMPure XP for pass {repeat}",
                           MaterialKind.SELECTION)
        recovered = graph.product(recovered_id, f"SPRITE library recovered after SPRI pass {repeat}",
                                  MaterialKind.LIBRARY, state=FINAL_LIBRARY)
        spri_waste = graph.product(f"spri_supernatant_{repeat}", "Bead-cleanup supernatant and washes",
                                   MaterialKind.WASTE)
        graph.react(step, f"Recover the SPRITE library by SPRI pass {repeat}", StepKind.CLEANUP,
                    ((library, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                    (recovered, spri_waste), changes_molecule=False)
        graph.discard(spri_waste, "Physical 0.7× SPRI cleanup fractions.")
        cleanup_scope.extend((spri.id, step, spri_waste.id))
        library = recovered
    qc_source = "Guttman lab DNA SPRITE guide, August 9 2018, §6.2, steps 9–11"
    qubit = graph.product("final_qubit_aliquot", "Final SPRITE concentration aliquot", MaterialKind.QC)
    sizing = graph.product("final_sizing_aliquot", "Final SPRITE size-distribution aliquot", MaterialKind.QC)
    retained = graph.product("library_after_qc", "SPRITE library retained for sequencing",
                             MaterialKind.LIBRARY,state=library.state)
    graph.react("allocate_final_qc","Reserve separate concentration and size aliquots",StepKind.SPLIT,
                ((library,InputRole.TEMPLATE),),(qubit,sizing,retained),
                changes_molecule=False,source=qc_source)
    for key, aliquot, assay in (
        ("final_qubit",qubit,"Qubit dsDNA HS"),
        ("final_sizing",sizing,"Agilent High Sensitivity DNA Bioanalyzer"),
    ):
        instrument = graph.input(key+"_assay",assay,MaterialKind.CONDITION,source=qc_source)
        result = graph.product(key+"_result",f"{assay} library QC result",MaterialKind.QC)
        graph.react(key,f"Measure the separate library aliquot with {assay}",StepKind.GENERIC,
                    ((aliquot,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)),(result,),
                    changes_molecule=False,source=qc_source)
        graph.mark_terminal(Terminal(result.id,Disposition.QC,"Analytical input for molarity calculation."))
        graph.declare_reviewed_scope((instrument.id,key),qc_source)
    graph.declare_reviewed_scope(("allocate_final_qc",retained.id),qc_source)
    graph.sequence(retained, SequencingPlan(
        library=FINAL_LIBRARY, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)",),
        read_lengths=READ_MINIMUMS, read_length_basis="minimum",
        read_uses={"Read 1": "extract_then_include", "Read 2": "extract"},
        limitation=SEQUENCING_INTRO + " Native mouse embryonic stem cell library GSM3154192 identifies HiSeq 2500 and "
        "single-index preparation. Acquired index-read settings remain unassigned.",
    ))
    graph.annotate(SourceDiscrepancy(
        target="dpm_adapter", title="DPM sequencing-read labels disagree",
        claims=(
            SourceClaim("2018 Methods, DNA Phosphate Modified tag; JATS lines 1123–1126",
                        "Says the barcode is read only in Read 2."),
            SourceClaim("2018 Methods, Barcode identification and Alignment to genome; JATS lines 1222–1250",
                        "Parses DPM at the beginning of Read 1 and trims 11 bases from Read 1 before alignment.")),
        model_choice="The displayed read roles follow the explicit Read 1 parsing and alignment instructions.",
        evidence="Those processing sections agree with the preceding library-read description and accepted manuscript.",
        uncertainty="The earlier Read 2 label is an apparent source error; no correction is established here.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(Highlight(
        target="terminal_pcr_primer", title="The displayed index is the article's primer example",
        explanation="The article's PCR reverse primer contains GCCTAGCC. Table S5 primer 2P_657 contains GGCTAGGC, with GCCTAGCC in its Barcode column. The article does not name its example as 2P_657. These reverse-complement strings are retained as distinct source examples; they do not establish an error or the index used by every library.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(SourceDiscrepancy(
        target="ligate_odd_1", title="Historical guide assigns conflicting Odd strands",
        claims=(
            SourceClaim("July 2018 DNA SPRITE guide §3.1",
                        "Describes the bottom Odd 5′ end as the DPM partner."),
            SourceClaim("July 2018 DNA SPRITE guide §3.2 and Cell Table S5",
                        "§3.2 assigns this contact to the top Odd strand. The Table S5 top "
                        "Odd tip pairs with the DPM bottom tip.")),
        model_choice="Pair the top Odd tip to the bottom DPM tip.",
        evidence="The representative Table S5 ordering strands establish the seven-base "
                 "antiparallel match.",
        uncertainty="The complete tagged complex and opposing-strand product remain unassembled."))
    graph.annotate(SourceDiscrepancy(
        target="library_pcr",title="Historical author-guide primer lengths and PCR cycles",
        claims=(
            SourceClaim("April 5 and August 9, 2018 DNA guides, section 3.4 (pp. 10 and 9)",
                        "Describe both full primers as around 30 nucleotides and five further cycles after the initial four."),
            SourceClaim("The same guides, printed 2P_universal/2P_barcoded_85 strands in section 3.4; PCR program in section 6.2",
                        f"The literal full strands are {len(PCR_FORWARD)} and {len(PCR_REVERSE)} bases; the program specifies seven further cycles after the initial four.")),
        model_choice="Keep the literal full primer sequences; leave the final PCR cycle count unassigned.",
        evidence="The named full strands agree with the original article's PCR examples. Their lengths are computed from those strands.",
        uncertainty="The shorter length wording may refer to a primer subregion, but the guide does not identify one. No source correction is established.",
        slot=AnnotationSlot.INTRO))
    graph.annotate(Highlight(
        target="da_tail",title="Historical guide overhang wording remains qualified",
        explanation="Both 2018 DNA guides, section 3.1, call the target end a 5-prime A overhang, while their diagram places A at the genomic 3-prime ends. This page records the stated dA-tailing operation without resolving the physical DPM junction or silently adopting the conflicting polarity label.",
        slot=AnnotationSlot.INTRO))
    scope=["chromatin_complex","crosslinkers","crosslink","fragmentation_condition",
           "fragment","nhs_beads","immobilize","t4_pnk","phosphorylate",
           "end_repair_enzymes","end_repair","klenow_exo_minus","da_tail","dna_ligase","tag_wash"]
    for identifier in round_ids:
        scope.extend((identifier+"_adapter","ligate_"+identifier,"wash_"+identifier,identifier+"_free_tags"))
    scope.extend(("crosslink_reversal","reverse_crosslinks","zymo_column","column_cleanup",
                  "zymo_flowthrough","dpm_pcr_primer","terminal_pcr_primer","pcr_polymerase",
                  "library_pcr","amplified_library",*cleanup_scope,"library"))
    graph.declare_reviewed_scope(scope,SOURCE)
    return graph.require_publishable()
