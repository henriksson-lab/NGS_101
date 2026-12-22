"""MATQ-seq source-owned mixed priming, tailing, conversion and library graph."""
from dataclasses import replace

from chemdraw import Construct,Scene,Segment,complement_segments,oligo,revcomp,feature
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule,role
import seqprimers as sp
import illumina as il
import re
from endprep import repair_and_dA_tail,dA_tailed_scene
seg=Segment
GAT27 = "GTGAGTGATGGTTGAGGATGTGTGGAG"
GAT27_DT = GAT27 + "N" * 5 + "T" * 20
GAT27_5N3G = GAT27 + "N" * 5 + "GGG"
GAT27_5N3T = GAT27 + "N" * 5 + "TTT"
GAT21_HANDLE = "GATGGTTGAGGATGTGTGGAG"
GAT21_6N3G = GAT21_HANDLE + "N" * 6 + "GGG"
THREE_N_GAT24 = "N" * 3 + "AGTGATGGTTGAGGATGTGTGGAG"
GAT27_PRIMER = Construct([Segment("GAT27", GAT27, "tso")], "GAT27 primer")
SECOND_STRAND_PRIMER = Construct([
    Segment("GAT21", GAT21_HANDLE, "tso"),
    Segment("amplicon UMI", "N" * 6, "umi", placeholder=True,
            feature=feature("matq_amplicon_umi", "umi", "random")),
    Segment("terminal GGG", "GGG"),
], "GAT21-6N3G primer")
CONVERSION_PRIMER = Construct([
    Segment("degenerate N3", "N" * 3, placeholder=True),
    Segment("GAT24", THREE_N_GAT24[3:], "tso"),
], "3NGAT24 primer pool")

TITLE="MATQ-seq — multiple annealing and dC-tailing single-cell RNA-seq"
NOTES="01_matq-seq.html"
SOURCE='Sheng et al., Nature Methods(2017), <a href="https://doi.org/10.1038/nmeth.4145">doi:10.1038/nmeth.4145</a>; published supplementary protocol.'
SUMMARY = ("The selected NextSeq 500 layout reads both ends of a total-RNA-derived cDNA "
           "fragment with 75 bases per mate. Supplementary Figure 21 reports 85 bases per mate. "
           "The relation between these records, the native primer sites and index acquisition "
           "remain unassigned.")
CAVEAT = (
    "INFERRED — the displayed copies track one successfully extended oligo(dT)-primed class. "
    "Transcript length, dC tail length, folding, and other outcomes of repeated priming remain unassigned. "
    "The 3NGAT24 view checks the common 24-base footprint for both roles of one primer pool. "
    "The degenerate 5′ bases and the native TruSeq adapter/index species remain unassigned."
)
TRUSEQ_SOURCE = (
    "Sheng et al., Online Methods, Library preparation and sequencing; "
    "Illumina Adapter Sequences #1000000002694 v00 pp. 15–17, shared TruSeq LT/HT intervals."
)
TRUSEQ_GUIDE_URL = ("https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/"
                    "illumina-adapter-sequences_1000000002694-00.pdf")
# LT shares the terminal ACAC of P5 with Read 1. HT inserts the i5
# interval before the complete Read 1 arm. The first 25 P5 bases are shared.
SHARED_P5 = il.TRUSEQ_P5_FULL.removesuffix(il.TRUSEQ_READ1)
P5_CONTACT = Construct((seg("Common P5 contact window", SHARED_P5, "p5", inferred=True),),
                       name="Inferred P5 common annealing window")
P7_CONTACT = Construct((seg("Common P7 contact window", il.P7, "p7", inferred=True),),
                       name="Inferred P7 common annealing window")
SEQ_PRIMERS = (
    sp.custom("Read 1", "Inferred common TruSeq Read 1 contact", il.TRUSEQ_READ1, TRUSEQ_SOURCE),
    sp.custom("Read 2", "Inferred common TruSeq Read 2 contact", il.TRUSEQ_READ2, TRUSEQ_SOURCE),
)
READ_LENGTHS = {"Read 1": 75, "Read 2": 75}
SEQUENCING_UNAVAILABLE = (
    "The pictured contacts and fixed terminal bases are inferred from the shared HT/LT arms. "
    "Adapter variant, index sizes and sequences, index reads and study-loaded primer orders "
    "remain unassigned. The UMI originates during second-strand synthesis. Its placement in "
    "acquired reads after conversion and shearing remains unassigned."
)


def truseq_arms():
    r1_fork, r1_stem, tail = il.TRUSEQ_READ1[:-13], il.TRUSEQ_READ1[-13:-1], il.TRUSEQ_READ1[-1]
    r2_stem, r2_fork = il.INDEX1_PRIMER[:12], il.INDEX1_PRIMER[12:]
    if tail != "T" or revcomp(r1_stem) != r2_stem:
        raise ValueError("The reference TruSeq adapter arms must form the shared 12-bp stem and dT tail")
    return (
        [
            *P5_CONTACT.segments,
            role("HT ACAC and i5 interval; absent in LT", inferred=True),
            seg("Read 1 fork", r1_fork, "r1", inferred=True),
            seg("Read 1 stem", r1_stem, "r1", inferred=True),
            seg("Adapter dT", tail, inferred=True),
        ],
        [
            seg("Indexed-side stem", r2_stem, "r2", inferred=True),
            seg("Indexed-side fork", r2_fork, "r2", inferred=True),
            role("Variable i7 region", inferred=True,
                 molecular_feature=feature("matq_sample_index", "sample_index", "unknown")),
            seg("P7 complement", il.P7_RC, "p7", inferred=True),
        ],
    )


def forked_adapter_scene():
    left, right = truseq_arms()
    scene = Scene()
    scene.strand("Universal arm", left, label="Shared TruSeq dT arm")
    scene.anneal("Indexed arm", right, to="Universal arm", pair=(right[0].name, left[-2].name),
                 unpaired=tuple(part.name for part in right[1:]), label="Shared indexed arm")
    scene.overhang("Universal arm", left[-1].name, polarity="3-prime", owner="adapter")
    return scene


def ligated_truseq_scene(tailed: Scene) -> Scene:
    left, right = truseq_arms()
    top = [*left, *tailed.strands["top"].segs, *right]
    bottom = [*left, *tailed.strands["bottom"].segs, *right]
    scene = Scene()
    scene.strand("selected ligated strand", top, label="Inferred TruSeq-ligated cDNA")
    scene.anneal("opposite ligated strand", bottom, to="selected ligated strand",
                 pair=(tailed.strands["bottom"].segs[0].name, tailed.strands["top"].segs[0].name),
                 unpaired=tuple(part.name for part in (*left[:-2], *right[1:])))
    for strand, parts in (("selected ligated strand", tailed.strands["top"].segs),
                          ("opposite ligated strand", tailed.strands["bottom"].segs)):
        scene.junction(strand, left[-1].name, parts[0].name, text="Adapter dT-to-cDNA seal")
        scene.junction(strand, parts[-1].name, right[0].name, text="cDNA dA-to-adapter seal")
    return scene


def oligos():
    yield oligo("GAT27dT", [seg("GAT27", GAT27, "tso"),
                             seg("N5", "N" * 5, placeholder=True), seg("dT20", "T" * 20)])
    yield oligo("GAT27-5N3G", [seg("GAT27", GAT27, "tso"),
                                seg("N5", "N" * 5, placeholder=True), seg("3G", "GGG")])
    yield oligo("GAT27-5N3T", [seg("GAT27", GAT27, "tso"),
                                seg("N5", "N" * 5, placeholder=True), seg("3T", "TTT")])
    yield oligo("GAT21-6N3G", list(SECOND_STRAND_PRIMER))
    yield oligo("GAT27 PCR", list(GAT27_PRIMER))
    yield oligo("3NGAT24", list(CONVERSION_PRIMER))


def rt_primers():
    sc=Scene()
    for key,seq in (("dT",GAT27_DT),("3G",GAT27_5N3G),("3T",GAT27_5N3T)):
        sc.strand(key,[Segment("GAT27 "+key,seq)],label="source RT primer "+key)
    return sc

def target_copies(*,tailed=False):
    sc=Scene()
    for key,primer in rt_primers().strands.items():
        parts=[*primer.segs,role("RNA-derived first-strand cDNA; variable extent")]
        if tailed:parts.append(role("TdT dC tract; length unassigned"))
        sc.strand(key,parts,label="independent "+key+"-primed cDNA target class")
    return sc

def representative_second_strand():
    first = Construct([
        Segment("GAT27 in RT primer", GAT27, "tso"),
        Segment("RT primer N5", "N" * 5, placeholder=True),
        Segment("oligo(dT)", GAT27_DT[-20:]),
        role("RNA-derived cDNA of variable extent", inferred=True),
        role("remaining variable dC tract", inferred=True),
        Segment("three paired tail bases", "CCC", inferred=True),
    ], "Representative oligo(dT)-primed cDNA with a dC tail")
    return PrimerExtension(
        first, SECOND_STRAND_PRIMER, 3,
        "INFERRED — one successful copy initiated at the dC tail. The terminal GGG site "
        "is shown. The N6 pairing and tail length remain unassigned."
    )


def duplex_products(label):
    sc=Scene()
    sc.strand("representative strand",[role(label+" cDNA product; native handle/loop extents unassigned")],label=label+" representative strand")
    sc.strand("opposite strand",[role(label+" complementary product; native geometry unassigned")],label=label+" opposite strand")
    return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    rna=g.input("rna","single-cell total RNA",MaterialKind.BIOLOGICAL,state=molecule("total RNA",(role("poly(A) and other RNA templates"),)),primary=True)
    primers=g.input("mixed_rt_primers","GAT27dT1.5µM/GAT27-5N3G5µM/GAT27-5N3T5µM mix",MaterialKind.OLIGO,state=rt_primers())
    rt=g.input("reverse_transcriptase","SuperScriptIII;10stepped8–50°Ccycles,then50°C15min",MaterialKind.CATALYST)
    first=g.product("first_strand","three priming classes of first-strand cDNA",MaterialKind.MOLECULAR,state=target_copies())
    template=g.product("rt_template_rna","RNA templates remaining after RT",MaterialKind.MOLECULAR,state=rna.state)
    g.react("reverse_transcribe","Repeated mixed-primer RT",StepKind.REVERSE_TRANSCRIPTION,((rna,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(first,template))
    cleanup=g.input("cleanup_enzymes","T4DNApolymerase primer digestion;RNaseH/RNaseI37°C15min,72°C15min",MaterialKind.CATALYST)
    cleaned=g.product("cleaned","cDNA targets after source primer/RNA digestion",MaterialKind.MOLECULAR,state=first.state)
    debris=g.product("digestion_products","RNA/unused-primer hydrolysis products; not physically removed by digestion",MaterialKind.MOLECULAR)
    g.react("cleanup","Digest unused primers and RNA templates in the same tube",StepKind.DIGESTION,((first,InputRole.TEMPLATE),(template,InputRole.TEMPLATE),(cleanup,InputRole.CATALYST)),(cleaned,debris))
    g.mark_terminal(Terminal(debris.id,Disposition.UNRESOLVED,"Source enzyme digestion/heat treatment changes molecules; physical handling of small products through later preparation is not reconstructed."))
    tailing_stock = g.input("tailing_stock", "Prepared TdT mix in supplementary protocol step 5",
                           MaterialKind.MOLECULAR)
    tdt = g.product("tdt", "TdT terminal transferase contribution", MaterialKind.CATALYST)
    dctp = g.product("tail_dctp", "dCTP substrate for the cDNA tail", MaterialKind.MOLECULAR)
    tail_buffer = g.product("tail_buffer", "TdT buffer and water", MaterialKind.CONDITION)
    g.react("tailing_components", "Identify co-present contributions of the TdT mix",
            StepKind.GENERIC, ((tailing_stock, InputRole.TEMPLATE),),
            (tdt, dctp, tail_buffer), changes_molecule=False)
    tailed = g.product("tailed", "Variable dC-tailed cDNA target populations",
                       MaterialKind.MOLECULAR, state=target_copies(tailed=True))
    g.react("tail", "Add terminal dC tract at 37 °C, then heat-inactivate", StepKind.TAILING,
            ((cleaned, InputRole.TEMPLATE), (tdt, InputRole.CATALYST),
             (dctp, InputRole.STRUCTURAL), (tail_buffer, InputRole.CONDITION)), (tailed,))
    secondp = g.input("second_strand_primer", "GAT21-6N3G", MaterialKind.OLIGO,
                      state=SECOND_STRAND_PRIMER)
    vent = g.input("deep_vent", "Deep Vent exo− DNA polymerase", MaterialKind.CATALYST)
    second_copy = representative_second_strand()
    second_ref = second_copy.product("Representative completed second strand")
    second = g.product("second_strand_product", second_ref.name, MaterialKind.MOLECULAR,
                       state=molecule(second_ref.name, tuple(second_ref)),
                       chemical_state=second_ref, inferred=True)
    g.react("second_strand", "GAT21-6N3G priming and ten second-strand extension cycles",
            StepKind.EXTENSION, ((tailed, InputRole.TEMPLATE), (secondp, InputRole.STRUCTURAL),
                                 (vent, InputRole.CATALYST)), (second,))
    g.annotate(DetailView(second.id, "INFERRED — GAT21-6N3G tail landing",
                          second_copy.statement, state=second_copy.rows()))

    wta_primer = g.input("gat27_primer", "Single GAT27 PCR primer", MaterialKind.OLIGO,
                        state=GAT27_PRIMER)
    wta_source = "Published MATQ-seq MOESM227 supplementary protocol step 7"
    wta_vent = g.input("wta_deep_vent", "Fresh Deep Vent exo− polymerase in the amplification mix",
                       MaterialKind.CATALYST,source=wta_source)
    first_wta = PrimerExtension(
        second_ref, GAT27_PRIMER, len(GAT27),
        "INFERRED — full GAT27 landing on the complement of the RT-primer handle."
    )
    daughter = first_wta.product("First GAT27 copy with a copied GAT21 site")
    first = g.product("wta_first_copy", daughter.name, MaterialKind.MOLECULAR,
                      state=molecule(daughter.name, tuple(daughter)),
                      chemical_state=daughter, inferred=True)
    g.react("copy_gat27", "INFERRED — extend GAT27 from the copied RT handle",
            StepKind.EXTENSION, ((second, InputRole.TEMPLATE), (wta_primer, InputRole.STRUCTURAL),
                                 (wta_vent, InputRole.CATALYST)), (first,), geometry=first_wta)

    second_wta = PrimerExtension(
        daughter, GAT27_PRIMER, len(GAT21_HANDLE),
        "INFERRED — the same primer lands on the copied GAT21 site. The six remaining "
        "bases at its 5′ end form a tail."
    )
    duplex_ref = second_wta.product("Representative duplex with two GAT27 sites")
    duplex = g.product("duplex", duplex_ref.name, MaterialKind.MOLECULAR,
                       state=duplex_ref, inferred=True)
    g.react("copy_gat21", "INFERRED — extend the same GAT27 primer from the copied GAT21 site",
            StepKind.EXTENSION, ((first, InputRole.TEMPLATE), (wta_primer, InputRole.STRUCTURAL),
                                 (wta_vent, InputRole.CATALYST)), (duplex,), geometry=second_wta)
    wta_geometry = PCRGeometry.symmetric(
        duplex_ref, PCRPrimer("GAT27", GAT27, len(GAT27)),
        statement="Both full GAT27 sites face inward in the derived duplex."
    )
    g.annotate(DetailView(duplex.id, "INFERRED — paired GAT27 sites in the derived duplex",
                          wta_geometry.statement, state=wta_geometry.rows()))
    wta = g.product("wta_product", "Representative GAT27-amplified cDNA", MaterialKind.MOLECULAR,
                    state=duplex_ref, inferred=True)
    g.react("wta", "Amplify the duplex class in the same 24-cycle GAT27 reaction",
            StepKind.PCR, ((duplex, InputRole.TEMPLATE), (wta_primer, InputRole.STRUCTURAL),
                           (wta_vent, InputRole.CATALYST)), (wta,), geometry=wta_geometry)
    column=g.input("wta_column","QiagenPCR purification",MaterialKind.SELECTION)
    cleanw=g.product("wta_clean","column-purified WTA product",MaterialKind.MOLECULAR,state=wta.state)
    cw=g.product("wta_column_waste","column flowthrough/washes",MaterialKind.WASTE)
    g.react("wta_cleanup","Purify WTA product",StepKind.CLEANUP,((wta,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(cleanw,cw),changes_molecule=False);g.discard(cw,"source column exclusion")

    allocation = g.input("conversion_input_mass", "200 ng of amplified cDNA per conversion",
                         MaterialKind.CONDITION)
    conversion_input = g.product("conversion_input", "Selected 200 ng of column-purified cDNA",
                                 MaterialKind.MOLECULAR, state=cleanw.state)
    remainder = g.product("conversion_stock_remainder", "Any untransferred purified WTA stock",
                          MaterialKind.MOLECULAR, state=cleanw.state)
    g.react("select_conversion_input", "Select the source 200 ng for 3NGAT24 conversion",
            StepKind.SAMPLING, ((cleanw, InputRole.TEMPLATE), (allocation, InputRole.CONDITION)),
            (conversion_input, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "Total WTA yield and any remaining stock are unassigned."))

    conv = g.input("gat24_primer", "3NGAT24 conversion primer pool",
                   MaterialKind.OLIGO, state=CONVERSION_PRIMER)
    forward_role = g.product("gat24_forward", "Forward-facing role of the 3NGAT24 pool",
                             MaterialKind.OLIGO, state=conv.state)
    reverse_role = g.product("gat24_reverse", "Reverse-facing role of the same 3NGAT24 pool",
                             MaterialKind.OLIGO, state=conv.state)
    g.react("conversion_primer_roles", "Show two facing roles within one 3NGAT24 pool",
            StepKind.GENERIC, ((conv, InputRole.TEMPLATE),),
            (forward_role, reverse_role), changes_molecule=False)
    shared_footprints = PCRGeometry.symmetric(
        duplex_ref, PCRPrimer("3NGAT24", THREE_N_GAT24, len(THREE_N_GAT24) - 3),
        statement="Both common 24-base 3′ footprints face inward on the WTA duplex. "
                  "Either role can use a member of the same pool. The N3 choices at "
                  "the two ends and the conversion product ends remain unassigned."
    )
    # The helper locates the common tract on each strand; N3 members can differ.
    conversion_geometry = replace(shared_footprints, symmetric_species=False)
    # The final PCR row marks amplicon boundaries. Only show the binding footprint here.
    g.annotate(DetailView(conversion_input.id, "INFERRED — 3NGAT24 binding windows on the WTA duplex",
                          conversion_geometry.statement, state=conversion_geometry.rows()[:-1]))
    first_conversion = PrimerExtension(
        conversion_input.state, CONVERSION_PRIMER, len(THREE_N_GAT24) - 3,
        "One member of the 3NGAT24 pool extends a retained WTA strand from the "
        "shared GAT24 footprint. Its three 5′ bases enter this founder copy; their "
        "identity and the reciprocal founder copy remain unassigned.",
    )
    founder = first_conversion.product("Representative first 3NGAT24 copy")
    conversion_state = duplex_products("post-3NGAT24 conversion")
    conversion_state.strand("conversion founder", list(founder),
                            label="INFERRED — one first 3NGAT24 daughter in the conversion reaction")
    converted = g.product("converted", "3NGAT24 converted duplex target population",
                          MaterialKind.MOLECULAR, state=conversion_state, inferred=True)
    conversion_source = "Published MATQ-seq MOESM227 supplementary protocol step 8"
    conversion_vent = g.input("conversion_deep_vent", "Fresh Deep Vent exo− polymerase for conversion",
                              MaterialKind.CATALYST,source=conversion_source)
    g.declare_reviewed_scope((wta_vent.id,),wta_source)
    g.declare_reviewed_scope((conversion_vent.id,),conversion_source)
    g.react("conversion", "3NGAT24 conversion in two 20-cycle blocks with intervening denaturation",
            StepKind.PCR, ((conversion_input, InputRole.TEMPLATE), (forward_role, InputRole.STRUCTURAL),
                           (reverse_role, InputRole.STRUCTURAL),
                           (conversion_vent, InputRole.CATALYST)), (converted,), geometry=conversion_geometry)
    g.annotate(DetailView(converted.id, "INFERRED — first 3NGAT24 daughter from the retained WTA duplex",
                          first_conversion.statement, state=first_conversion.rows()))
    cb=g.input("conversion_beads","1.2×AMPureXP",MaterialKind.SELECTION)
    amplified=g.product("amplified","purified converted MATQ cDNA",MaterialKind.MOLECULAR,state=converted.state)
    cwater=g.product("conversion_waste","AMPure supernatant/washes",MaterialKind.WASTE)
    g.react("conversion_cleanup","Purify converted cDNA",StepKind.CLEANUP,((converted,InputRole.TEMPLATE),(cb,InputRole.SELECTION)),(amplified,cwater),changes_molecule=False);g.discard(cwater,"source1.2×bead cleanup")
    finishing_source = "Sheng et al., Nature Methods 2017, Online Methods: Library preparation and sequencing"
    shear_input = g.product("shear_input", "Selected 500 ng converted cDNA",
                            MaterialKind.MOLECULAR, state=amplified.state)
    shear_reserve = g.product("shear_reserve", "Remaining converted cDNA from the 500 ng allocation",
                              MaterialKind.MOLECULAR, state=amplified.state)
    g.react("select_shear_input", "Allocate 500 ng converted cDNA to library preparation",
            StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (shear_input, shear_reserve),
            changes_molecule=False, source=finishing_source)
    g.mark_terminal(Terminal(shear_reserve.id, Disposition.UNRESOLVED,
                             "The Methods do not assign an onward route for any remainder."))
    shear = g.input("shear_condition", "Covaris S220 shearing to about 200 bp", MaterialKind.CONDITION)
    fragments = g.product("fragments", "sheared cDNA fragments", MaterialKind.MOLECULAR,
                          state=molecule("fragment target population",
                                         (role("sheared MATQ cDNA; inherited handles may be fragmented"),)))
    g.react("shear", "Shear converted amplicons", StepKind.FRAGMENTATION,
            ((shear_input, InputRole.TEMPLATE), (shear, InputRole.CONDITION)),
            (fragments,), source=finishing_source)
    er = g.input("end_repair_mix", "NEBNext End Repair Module", MaterialKind.CATALYST)
    insert = Segment("sheared MATQ cDNA", "XXXX", placeholder=True)
    repaired = g.product("repaired", "blunt, end-repaired fragments",
                         MaterialKind.MOLECULAR, state=Scene.duplex((insert,), mod5="P", mod3="OH"))
    g.react("end_repair", "Repair fragment ends", StepKind.END_REPAIR,
            ((fragments, InputRole.TEMPLATE), (er, InputRole.CATALYST)), (repaired,))
    selection_source = "Sheng et al., Nature Methods 2017, Online Methods: Library preparation and sequencing"
    first_beads = g.input("fragment_size_beads", "0.75× AMPure beads",
                          MaterialKind.SELECTION, source=selection_source)
    first_supernatant = g.product("first_size_supernatant", "Repaired cDNA remaining in the first supernatant",
                                   MaterialKind.MOLECULAR, state=repaired.state)
    first_pellet = g.product("oversize_fragments", "First bead-bound fraction", MaterialKind.WASTE)
    g.react("fragment_size_first_cut", "Discard the first bead fraction and retain its supernatant",
            StepKind.SELECTION, ((repaired, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
            (first_supernatant, first_pellet), changes_molecule=False, source=selection_source)
    g.discard(first_pellet, "Discard beads from the initial 0.75× selection")

    second_beads = g.input("additional_size_beads", "0.45× additional AMPure beads (1.2× total)",
                           MaterialKind.SELECTION, source=selection_source)
    selected = g.product("size_selected", "Repaired cDNA recovered from the second bead fraction",
                         MaterialKind.MOLECULAR, state=first_supernatant.state)
    second_supernatant = g.product("undersize_fragments", "Second supernatant", MaterialKind.WASTE)
    g.react("fragment_size_selection", "Add AMPure beads to the first supernatant and recover the bead-bound cDNA",
            StepKind.SELECTION,
            ((first_supernatant, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION)),
            (selected, second_supernatant), changes_molecule=False, source=selection_source)
    g.discard(second_supernatant, "Discard supernatant after the second bead addition")
    k = g.input("klenow_exo", "Klenow exo− dA-tailing", MaterialKind.CATALYST)
    tailed2 = g.product("da_tailed", "dA-tailed fragments", MaterialKind.MOLECULAR,
                        state=dA_tailed_scene(repair_and_dA_tail(Construct((insert,)))))
    g.react("da_tail", "dA-tail the size-selected fragments", StepKind.TAILING,
            ((selected, InputRole.TEMPLATE), (k, InputRole.CATALYST)), (tailed2,))
    adapter = g.input("illumina_adapter", "historical TruSeq adapters (shared LT/HT view)",
                      MaterialKind.ADAPTER, state=forked_adapter_scene(), inferred=True,
                      source=TRUSEQ_SOURCE)
    ligase = g.input("adapter_ligase", "T4 DNA Quick Ligase", MaterialKind.CATALYST)
    joined = ligated_truseq_scene(tailed2.state)
    ligated = g.product("ligated", "adapter-ligated fragments", MaterialKind.MOLECULAR,
                        state=joined, inferred=True, source=SOURCE)
    g.react("ligate_adapter", "Ligate source-named TruSeq adapters", StepKind.LIGATION,
            ((tailed2, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (ligated,), geometry=AdapterLigationGeometry.known(
                "cohesive", tailed2.state, adapter.state,
                statement="The published Methods specify dA-tailing and TruSeq adapters. "
                          "The period TruSeq guide documents the complementary adapter 3′ dT. "
                          "The inferred duplex and seals use sequences shared by the period "
                          "LT and HT adapter families. Index-bearing intervals remain unresolved."))
    cleanup_beads = g.input("ligation_beads", "1× AMPure beads", MaterialKind.SELECTION)
    cleanup_source = "Sheng et al., Online Methods, Library preparation and sequencing"
    bead_bound = g.product("ligation_bead_bound", "Adapter-ligated DNA retained on AMPure beads",
                           MaterialKind.MOLECULAR, state=ligated.state)
    cleanup_waste = g.product("ligation_cleanup_waste", "AMPure supernatant and washes", MaterialKind.WASTE)
    g.react("ligation_cleanup", "Retain adapter-ligated fragments on AMPure beads", StepKind.CLEANUP,
            ((ligated, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
            (bead_bound, cleanup_waste), changes_molecule=False, source=cleanup_source)
    g.discard(cleanup_waste, "Discard bead-cleanup supernatant and washes")
    elution_water = g.input("ligation_elution_water", "30 µL PCR-grade water", MaterialKind.CONDITION)
    cleaned_ligation = g.product("cleaned_ligation", "Purified adapter-ligated DNA in PCR-grade water",
                                 MaterialKind.MOLECULAR, state=bead_bound.state)
    g.react("elute_cleaned_ligation", "Recover adapter-ligated DNA from the beads",
            StepKind.EXTRACTION, ((bead_bound, InputRole.TEMPLATE), (elution_water, InputRole.CONDITION)),
            (cleaned_ligation,), changes_molecule=False, source=cleanup_source)
    g.declare_reviewed_scope((elution_water.id, "elute_cleaned_ligation"), cleanup_source)
    primer_mix = g.input("library_primer_mix", "Source TruSeq PCR primer mix", MaterialKind.MOLECULAR)
    f = g.product("library_forward", "Shared P5 contact window of the supplied mix",
                  MaterialKind.OLIGO, state=P5_CONTACT, inferred=True, source=TRUSEQ_SOURCE)
    r = g.product("library_reverse", "Shared P7 contact window of the supplied mix",
                  MaterialKind.OLIGO, state=P7_CONTACT, inferred=True, source=TRUSEQ_SOURCE)
    g.react("library_primer_inventory", "Represent the two primer roles in the same TruSeq stock",
            StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (f, r), changes_molecule=False)
    g.declare_reviewed_scope(("library_primer_mix", "library_primer_inventory"),
                             "Defining Online Methods, preparation of the MATQ-seq sequencing library")
    pcr_source = "Sheng et al., Online Methods, Library preparation and sequencing"
    pcr_input = g.product("library_pcr_input", "4 µL adapter-ligated DNA for library PCR",
                          MaterialKind.MOLECULAR, state=cleaned_ligation.state)
    reserve = g.product("untransferred_ligation", "Untransferred adapter-ligated preparation",
                        MaterialKind.MOLECULAR, state=cleaned_ligation.state)
    g.react("allocate_library_pcr", "Withdraw a PCR aliquot from the purified ligation",
            StepKind.SPLIT, ((cleaned_ligation, InputRole.TEMPLATE),), (pcr_input, reserve),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             "The source does not assign a downstream use."))
    pol = g.input("library_polymerase", "KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST)
    water = g.input("library_pcr_water", "PCR-grade water added to the library PCR", MaterialKind.CONDITION)
    contacts = StrandPCRGeometry(
        pcr_input.state,
        (PCRStrandContact("selected ligated strand", r.id, P7_CONTACT, len(P7_CONTACT)),),
        "The common P7 window supports extension on the indexed arm of a ligated strand. "
        "Only shared contact sequence is assigned.",
    )
    first_copy, = contacts.bindings()
    reciprocal = PrimerExtension(
        first_copy.product("Inferred P7-side PCR daughter"), P5_CONTACT, len(P5_CONTACT),
        "The subsequent P5 window can pair to the copied shared outer arm of that daughter.",
    )
    copied = reciprocal.product()
    copied_library = Construct(
        tuple(replace(part, name=re.sub(r"^(?:(?:5′|site) / )+", "", part.name).rstrip("'"),
                      top=part.top.upper() if part.placeholder else part.top)
              for part in copied), name="MATQ library with shared TruSeq ends",
    )
    amplified = g.product("amplified_library", "Library PCR products before bead cleanup",
                          MaterialKind.MOLECULAR, state=copied_library, inferred=True)
    g.react("library_pcr", "INFERRED ends — amplify the sequencing library for five cycles", StepKind.PCR,
            ((pcr_input, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL), (r, InputRole.STRUCTURAL),
             (pol, InputRole.CATALYST), (water, InputRole.CONDITION)), (amplified,),
            source=TRUSEQ_SOURCE, geometry=contacts)
    g.annotate(DetailView("library_pcr", "Reciprocal P5-side contact on the inferred PCR daughter",
                          reciprocal.statement, state=reciprocal))
    lib = g.product("library", copied_library.name, MaterialKind.LIBRARY, state=amplified.state)
    pcr_beads = g.input("library_pcr_cleanup_beads", "1× AMPure beads", MaterialKind.SELECTION)
    pcr_waste = g.product("library_pcr_cleanup_waste", "Material removed by final AMPure cleanup",
                          MaterialKind.WASTE)
    g.react("library_pcr_cleanup", "Purify library PCR products with AMPure beads", StepKind.CLEANUP,
            ((amplified, InputRole.TEMPLATE), (pcr_beads, InputRole.SELECTION)), (lib, pcr_waste),
            changes_molecule=False, source=pcr_source)
    g.discard(pcr_waste, "Removed physically during the final cleanup.")
    g.declare_reviewed_scope(("allocate_library_pcr", water.id, pcr_beads.id, "library_pcr_cleanup"),
                             pcr_source)
    qc_aliquot = g.product("quantification_aliquot", "Small analytical library aliquot", MaterialKind.QC)
    library_for_pool = g.product("library_for_pool", "Purified library retained for pooling",
                                MaterialKind.LIBRARY, state=lib.state)
    g.react("allocate_quantification", "Reserve an aliquot for library quantification",
            StepKind.SPLIT, ((lib, InputRole.TEMPLATE),), (qc_aliquot, library_for_pool),
            changes_molecule=False, source=finishing_source)
    quantification = g.input("kapa_library_quantification", "KAPA Library Quantification Kit",
                             MaterialKind.MOLECULAR, source=finishing_source)
    assay = g.product("quantification_readout", "Analyzed KAPA quantification sample", MaterialKind.QC)
    concentration = g.product("library_concentration", "Measured library concentration",
                              MaterialKind.CONDITION)
    g.react("quantify_library", "Determine library concentration before pooling",
            StepKind.GENERIC, ((qc_aliquot, InputRole.TEMPLATE), (quantification, InputRole.STRUCTURAL)),
            (assay, concentration), changes_molecule=False, source=finishing_source)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, "Independent library quantification reaction."))
    other_libraries = g.input("other_indexed_libraries", "Other libraries in the reported pool",
                              MaterialKind.LIBRARY, source=finishing_source)
    sequencing_pool = g.product("sequencing_pool", "Pooled library, represented by one MATQ fragment",
                                MaterialKind.LIBRARY, state=lib.state)
    g.react("pool_libraries", "Pool the quantified indexing libraries",
            StepKind.POOL, ((library_for_pool, InputRole.TEMPLATE),
                            (other_libraries, InputRole.TEMPLATE), (concentration, InputRole.CONDITION)),
            (sequencing_pool,), changes_molecule=False, source=finishing_source)
    g.declare_reviewed_scope(("select_shear_input", quantification.id, "allocate_quantification",
                              "quantify_library", other_libraries.id, "pool_libraries", sequencing_pool.id), finishing_source)
    g.sequence(sequencing_pool, SequencingPlan(library=sequencing_pool.state, primers=SEQ_PRIMERS,
                                   acquired_roles=("Read 1", "Read 2"), read_lengths=READ_LENGTHS,
                                   limitation=SEQUENCING_UNAVAILABLE))
    g.annotate(SourceDiscrepancy("library","Source run alternatives remain unresolved",(SourceClaim("Prior defining OnlineMethods cost paragraph","NextSeq5002×75 midoutput kit"),SourceClaim("Published SupplementaryFig21","paired85×2 bases")),"Select2×75; keep85×2 as separate source claim.","Existing article/facet source review retained; Supplementary figure source inspected in this round.","Exact relation between those statements remains unassigned."))
    g.annotate(SourceDiscrepancy(
        "wta", "Published GAT27 amplification programs differ",
        (SourceClaim("Defining Online Methods, PCR amplification and purification",
                     "Eight PCR tubes; 60 °C annealing"),
         SourceClaim("Supplementary MATQ-seq protocol, step 7",
                     "Four PCR tubes; 62 °C annealing")),
        "Use the supplementary protocol for the representative WTA-to-conversion path.",
        "Both versions use the printed GAT27 sequence and 24 cycles.",
        "The study-wide assignment of these program variants remains unassigned."
    ))
    g.declare_reviewed_scope(("rna","mixed_rt_primers","reverse_transcriptase","reverse_transcribe","cleanup_enzymes","cleanup","tailing_stock","tailing_components","tdt","tail_dctp","tail_buffer","tail","second_strand_primer","deep_vent","second_strand","gat27_primer","copy_gat27","copy_gat21","wta","wta_column","wta_cleanup","conversion_input_mass","select_conversion_input","gat24_primer","conversion_primer_roles","gat24_forward","gat24_reverse","conversion","conversion_beads","conversion_cleanup","shear_condition","shear","end_repair_mix","end_repair","fragment_size_beads","fragment_size_first_cut","first_size_supernatant","additional_size_beads","fragment_size_selection","klenow_exo","da_tail","illumina_adapter","adapter_ligase","ligate_adapter","ligation_beads","ligation_cleanup","library_polymerase","library_pcr","library"),SOURCE)
    return g.require_publishable()
