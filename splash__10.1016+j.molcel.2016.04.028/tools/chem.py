"""SPLASH source-specific page specification and psoralen choices."""
from copy import deepcopy
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, panel, revcomp
from illumina import P7, TRUSEQ_READ1, TRUSEQ_READ2
from circular import CircularizationGeometry, circularize_ssdna
from interaction_capture import ReversibleDuplexCrosslink
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Highlight, Disposition, Terminal)
from protocol_specs import Definition
from protocol_model import molecule, role
import seqprimers as sp
from splash_oligos import (INDEX1_PCR_PRIMER, REFERENCE_INDEX, REFERENCE_INDEX_FEATURE, RNA_LINKER,
                           UNIVERSAL_PCR_PRIMER, RT_LEFT, RT_MIDDLE, RT_RIGHT, oligos)

DEFINITION = Definition(
    "SPLASH — sequencing psoralen-crosslinked RNA hybrids",
    "10.1016/j.molcel.2016.04.028", "Aw et al., Molecular Cell (2016)",
    "Biotinylated psoralen photocrosslinks RNA duplexes for streptavidin selection, proximity ligation and sequencing.",
    "custom", ("RNA A-derived cDNA", "RNA B-derived cDNA"),
    "Aw et al. 2016 Experimental Procedures sequence the libraries on a NextSeq 500 after 9–12 PCR cycles with NEB Primers Set 1; Figure S2G specifies 2×150-base paired-end reads, as does the 2017 JoVE protocol. The official JoVE Materials table names NEB E7335L for library PCR. The period primer family and Figure S2F support the inferred two-ended amplicon.",
    "RNA",
    "The official 2017 JoVE Materials table prints the custom adapter and RT primer, including 5rApp, 3ddC and two internal iSp18 modifications, and names the NEB E7335L PCR primer kit. NEB E7335S/L manual version 3.1 (April 2016) supplies the universal and indexed primer references. The study's selected primer member and lot remain unresolved. The recovered 2016 Molecular Cell supplement (Figure S2F and Supplemental Experimental Procedures) independently prints the same adapter and two-spacer RT primer, labels the cDNA 5′-phosphate, and shows circularization/PCR. Its 3′ adapter string does not annotate the activation/blocking groups supplied by the later author protocol. The defining 2016 main article (Experimental Procedures, read 2026-10-17) gives the reaction order and conditions the graph now uses where it differs from the 2017 protocol (Q5 PCR, 200–220 nt cDNA band); those differences are shown as source notices. The inferred read sites assume the matched legacy multiplex architecture.",
)

# Workflow reagent, workflow selection, graph reagent and graph selection.
PSORALEN = ("biotinylated psoralen",
            "streptavidin selects biotin-psoralen RNA duplexes",
            "biotinylated psoralen", "streptavidin capture")

NEB_SET1_SOURCE = "NEB E7335S/L Index Primers Set 1 manual v3.1 (April 2016), pp. 7–9"

TITLE=DEFINITION.title
NOTES='01_splash.html'
SOURCE='<a href="https://doi.org/10.1016/j.molcel.2016.04.028">Aw et al., Molecular Cell2016</a>, Experimental Procedures and original supplement; JoVE2017 identified explicitly as later detailed reference.'
SUMMARY = ("Paired-end 150-base cDNA reads report RNA region pairs joined during proximity "
           "ligation. The defining study used NextSeq 500. The later detailed protocol "
           "also describes PE150. Native index acquisition and sequencing-primer positions "
           "remain unassigned.")
CAVEAT = DEFINITION.caveat + " The 2016 E7335 guide supplies the primer-family reference. " \
    "The study's selected index and loaded sequencing oligos remain unresolved."
INDEX=feature('splash_sample_index','sample_index','unknown',note='Native selected member/physical width unassigned')
SEQUENCING_ENDING = (
    "Figure S2G and the Experimental Procedures describe paired 150-base reads on NextSeq 500. "
    "The reference uses the documented NEB Set 1 universal sequence and Index 1 as an example. "
    "The selected index, index acquisition and loaded sequencing oligos remain open."
)
UNIVERSAL = Construct([
    Segment("P5 extension", UNIVERSAL_PCR_PRIMER[:-len(TRUSEQ_READ1)], "p5", inferred=True),
    Segment("Read 1 priming arm", TRUSEQ_READ1, "r1", inferred=True),
], name="NEB E7335 universal PCR primer")
INDEXED = Construct([
    Segment("P7 extension", P7, "p7", inferred=True),
    Segment("Example E7335 Index 1", REFERENCE_INDEX, "cbc", inferred=True, feature=REFERENCE_INDEX_FEATURE),
    Segment("Read 2 priming arm", TRUSEQ_READ2, "r2", inferred=True),
], name="NEB E7335 Index 1 PCR primer")


def library_copies(circle, forward, reverse):
    head, _, _, _, right_flank, linker_site, *copied_insert = circle.linear.segments
    if head.top != revcomp(forward.top()[-len(head):]):
        raise ValueError("The E7335 universal primer must contact the source 5′ RT arm")
    right_arm = right_flank.top + linker_site.top
    if right_arm != RT_RIGHT:
        raise ValueError("The circle must retain the original split 3′ RT arm")
    anneal_nt = next(
        length for length in range(len(right_arm), 0, -1)
        if right_arm.startswith(reverse.top()[-length:])
    )
    remaining_linker = Segment("Copied RNA linker", revcomp(right_arm[anneal_nt:]),
                               "r2", inferred=True)
    first = Construct([
        *forward, *complement_segments(copied_insert),
        remaining_linker,
        Segment("Copied indexed-primer footprint", revcomp(right_arm[:anneal_nt]), inferred=True),
    ], name="Universal-primer copy across the circle closure")
    indexed = PrimerExtension(
        first, reverse, anneal_nt,
        "The indexed primer binds the copied RT arm and supplies its 5′ P7 and index. "
        "Only DNA from the arc between the two non-nucleotide spacers is required.")
    library = Construct([
        *first.segments[:-1], *complement_segments(reverse.segments, suffix=" complement"),
    ], name="Inferred NEB Set 1 SPLASH sequencing duplex")
    if not PrimerExtension.matches_reference(
            Construct(complement_segments(indexed.product().segments)), library):
        raise ValueError("The copied circular arc and indexed primer must supply both library ends")
    return library, indexed


def rt_segments():
    return [Segment('RT primer left arm',RT_LEFT),role('internal iSp18 spacer1'),Segment('central tract',RT_MIDDLE),role('internal iSp18 spacer2'),Segment('RT primer right arm',RT_RIGHT)]

def rt_state():
    view = Scene()
    view.strand('primer', rt_segments(), label='Source RT/circularization primer',
                mod5='p', mod3='OH')
    return view


def rt_product_state(template):
    view = deepcopy(template)
    contact = revcomp(RNA_LINKER)
    if not RT_RIGHT.endswith(contact):
        raise ValueError('The source RT primer must pair to the source RNA linker')
    parts = rt_segments()
    tail = Segment('RT primer right arm upstream of the linker contact', RT_RIGHT[:-len(contact)])
    site = Segment('RT primer 3′ linker-contact interval', contact)
    extension = role('Antisense copy of linked RNA (length varies per molecule)')
    view.anneal('cDNA', [*parts[:-1], tail, site, extension], to='linked RNA',
                pair=(site.name, '3-prime RNA linker'),
                unpaired=tuple(part.name for part in [*parts[:-1], tail, extension]),
                label='First cDNA primed on the RNA linker; RNA–cDNA pairing beyond the linker not drawn',
                mod5='p', mod3='OH')
    return view


def conditional_universal_site():
    """Verify the kit reference footprint on an uninterrupted arc of the circle."""
    handle = Segment("RT primer 5′ arm", RT_LEFT)
    copied = role("Linked RNA-derived cDNA")
    footprint = Segment("E7335 universal primer 3′ footprint",
                        UNIVERSAL_PCR_PRIMER[-len(RT_LEFT):], inferred=True)
    overhang = Segment("E7335 universal primer 5′ tail",
                       UNIVERSAL_PCR_PRIMER[:-len(RT_LEFT)], inferred=True)
    scene = Scene()
    scene.strand("circle arc", [copied, handle], label="Local arc of the native circle")
    scene.anneal("reference primer", [overhang, footprint], to="circle arc",
                 pair=(footprint.name, handle.name), label="Conditional kit-family primer",
                 unpaired=(overhang.name,))
    scene.junction("circle arc", copied.name, handle.name, "CircLigase closure")
    return scene


def conditional_indexed_site():
    """Verify the indexed primer on the copied RT arm preceding the spacer."""
    copied_arm = revcomp(RT_RIGHT)
    footprint = next(
        length for length in range(len(RT_RIGHT), 0, -1)
        if copied_arm.endswith(revcomp(INDEX1_PCR_PRIMER[-length:]))
    )
    site = Segment("Copied RT primer 3′ arm binding interval", copied_arm[-footprint:],
                   inferred=True)
    flank = Segment("Adjacent copied RT primer 3′ arm", copied_arm[:-footprint],
                    inferred=True)
    primer = [
        Segment("P7", P7, "p7", inferred=True),
        Segment("Index 1 reference", REFERENCE_INDEX, "cbc", inferred=True,
                feature=REFERENCE_INDEX_FEATURE),
        Segment("Read 2 arm before this contact", TRUSEQ_READ2[:-footprint], "r2", inferred=True),
        Segment("E7335 Index 1 primer 3′ footprint", INDEX1_PCR_PRIMER[-footprint:],
                inferred=True, note="Source phosphorothioate bond preceding terminal T"),
    ]
    scene = Scene()
    scene.strand("copied arm", [flank, site], label="Local reference copy of the RT primer arm")
    scene.anneal("reference index primer", primer, to="copied arm",
                 pair=(primer[-1].name, site.name), unpaired=(primer[0].name,),
                 label="Conditional kit-family Index 1 primer")
    scene.arrow("reference index primer", "Extend toward the copied chimera")
    return scene


def published_pcr_overlap():
    """Paired intervals drawn after PCR in the defining Figure S2F."""
    left = Segment("Universal primer overlap", UNIVERSAL_PCR_PRIMER[-len(RT_LEFT):])
    if left.top != revcomp(RT_LEFT):
        raise ValueError("Figure S2F universal overlap must pair to the source RT arm")
    insert = Segment("Chimera-derived insert", "X" * 30, placeholder=True)
    right = Segment("Linker and adjacent primer-derived sequence", revcomp(RT_RIGHT))
    right_tail = Segment("Figure S2F indexed extension", TRUSEQ_READ2[:-24])
    scene = Scene()
    scene.strand("plus", (left, insert, right), label="Upper strand as drawn in Fig. S2F",
                 mod5="…", mod3="…")
    scene.anneal("minus", (
        Segment("P7 sequence", P7),
        role("native sample index; member unassigned", molecular_feature=INDEX),
        right_tail,
        Segment("Original RT primer right arm", RT_RIGHT),
        insert,
        Segment("Original RT primer left arm", RT_LEFT),
    ), to="plus", pair=("Original RT primer left arm", left.name),
        label="Lower strand as drawn in Fig. S2F")
    return scene


TOPOLOGY_PANELS = ((
    "Paired sequence drawn after PCR in Figure S2F",
    panel(published_pcr_overlap().rows(),
          caption="The original figure depicts 49 paired bases at the universal end and the "
                  "opposite continuation into an indexed arm. The figure omits nine 5′ bases "
                  "of the full NEB Universal PCR primer. The displayed intervals preserve "
                  "the figure’s boundaries; the complete physical termini remain unresolved."),
), (
    "Conditional universal PCR primer footprint",
    panel(conditional_universal_site().rows(),
          caption="INFERRED — the E7335 universal primer pairs with the source RT "
                  "arm across its full 49-base footprint. The historical primer lot, "
                  "first-cycle order and full amplicon remain unresolved."),
), (
    "Conditional indexed PCR primer footprint",
    panel(conditional_indexed_site().rows(),
          caption="INFERRED — if extension from the universal primer reaches the RT primer's "
                  "3′ arm, the E7335 Index 1 reference can pair with its first copy. "
                  "This footprint lies within one uninterrupted DNA arm."),
),)


def recover(g,key,template,label,state=None):
    reagent=g.input(key+'_reagent',label,MaterialKind.SELECTION)
    out=g.product(key+'_out','source recovered '+template.label,MaterialKind.LIBRARY if template.kind==MaterialKind.LIBRARY else MaterialKind.MOLECULAR,state=template.state if state is None else state)
    waste=g.product(key+'_waste','physically removed selection supernatant/washes or gel fraction',MaterialKind.WASTE)
    g.react(key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(out,waste),changes_molecule=False)
    g.discard(waste,'Source physical separation; no presumed complete depletion of every off-target class.')
    return out

SOURCE_OLIGO_EXCEPTIONS = {
    "rna_linker": ("The retrieved JoVE author PDF contains the reaction protocol but "
                   "omits the web article's materials-list sequences; the author's "
                   "HTML materials list prints 5rApp-CTGTAGGCACCATCAAT-3ddC."),
}


def linker_input():
    sc=Scene();sc.strand('linker',[Segment('activated RNA linker',RNA_LINKER)],mod5='rApp',mod3='ddC');return sc


def rna_linker_geometry(chimera: Scene) -> AdapterLigationGeometry:
    """The author protocol's activated linker meets a repaired RNA 3′-OH."""
    adapter = linker_input()
    adapter.ligation_end("linker", "activated RNA linker", kind="single-strand",
                         polarity="5-prime", owner="adapter", text="linker 5′-rApp")
    return AdapterLigationGeometry.known(
        "single-strand", chimera, adapter,
        statement="Aw et al. JoVE 2017 section 5 repairs RNA 3′ ends to OH; section 7 "
                  "ligates the printed 5′-rApp, 3′-ddC RNA linker with T4 Rnl2(tr).")


def repaired_duplex(topology, five_prime):
    scene = topology.duplex()
    for strand in scene.strands.values():
        strand.mod5 = five_prime
        strand.mod3 = "OH"
    scene.note("RNA A", "Selected repair-compatible ends. Other RNA fragments may remain.")
    return scene


def protocol_graph():
    source = f"{DEFINITION.source_label}; doi:{DEFINITION.doi}"
    graph = ProtocolGraph(DEFINITION.title, authority=source)
    reagent, selection_label = PSORALEN[2:]
    topology = ReversibleDuplexCrosslink(reagent, selection_label)
    rna = graph.input("rna", "cellular RNA containing paired regions",
                      MaterialKind.BIOLOGICAL,
                      state=molecule("cellular RNA", (role("RNA strand classes; paired regions selected subsequently"),)), primary=True)
    crosslinker = graph.input("crosslinker", reagent, MaterialKind.MOLECULAR)
    irradiation = graph.input("crosslink_irradiation", "Long-wave UV photocrosslinking",
                              MaterialKind.CONDITION)
    crosslinked = graph.product("crosslinked", reagent + "-crosslinked RNA duplexes",
                                MaterialKind.MOLECULAR, state=topology.duplex())
    graph.react("crosslink", "Photocrosslink paired RNA with " + reagent,
                StepKind.CROSS_LINKING,
                ((rna, InputRole.TEMPLATE), (crosslinker, InputRole.STRUCTURAL),
                 (irradiation, InputRole.CONDITION)),
                (crosslinked,))
    fragmentation = graph.input("fragmentation_condition", "Mg-based RNA fragmentation:9mM MgCl2/225mM KCl/150mM TrisHCl pH8.3;95°C5min",
                                MaterialKind.CONDITION)
    fragments = graph.product("fragments", "fragmented crosslinked RNA duplexes",
                              MaterialKind.MOLECULAR, state=crosslinked.state)
    graph.react("fragment", "Fragment the crosslinked RNA", StepKind.FRAGMENTATION,
                ((crosslinked, InputRole.TEMPLATE),
                 (fragmentation, InputRole.CONDITION)), (fragments,))
    fragments=recover(graph,"fragment_size",fragments,"6%TBE8Murea PAGE:90–110nt RNA fraction, defining2016")
    selector = graph.input("selector", selection_label, MaterialKind.SELECTION)
    selected = graph.product("selected", "enriched crosslinked RNA duplexes",
                             MaterialKind.MOLECULAR, state=fragments.state)
    rejected = graph.product("rejected", "nonselected RNA fragments", MaterialKind.WASTE)
    graph.react("select_duplexes", "Enrich crosslinked RNA duplexes",
                StepKind.SELECTION,
                ((fragments, InputRole.TEMPLATE), (selector, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "does not retain the selected crosslinked duplex population")
    phosphatase = graph.input("end_phosphatase", "T4 PNK 3′-cyclic-phosphate repair",
                              MaterialKind.CATALYST)
    three_oh = graph.product("three_oh", "crosslinked RNA duplexes with 3′-OH ends",
                             MaterialKind.MOLECULAR, state=repaired_duplex(topology, "OH"))
    graph.react("repair_three_prime", "Convert RNA 3′ cyclic phosphates to 3′-OH",
                StepKind.DEPHOSPHORYLATION,
                ((selected, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)),
                (three_oh,))
    kinase = graph.input("end_kinase", "Fresh T4 PNK for RNA 5′ phosphorylation",
                         MaterialKind.CATALYST)
    atp = graph.input("end_repair_atp", "Fresh ATP phosphate donor for 5′ phosphorylation",
                      MaterialKind.MOLECULAR)
    five_phosphate = graph.product("five_phosphate", "ligatable RNA duplex ends",
                                   MaterialKind.MOLECULAR, state=repaired_duplex(topology, "P"))
    graph.react("phosphorylate_five_prime", "Convert RNA 5′-OH ends to 5′ phosphate",
                StepKind.PHOSPHORYLATION,
                ((three_oh, InputRole.TEMPLATE), (kinase, InputRole.CATALYST),
                 (atp, InputRole.STRUCTURAL)),
                (five_phosphate,))
    ligase = graph.input("proximity_ligase", "T4 RNA ligase 1 (NEB M0204L), 2.5 U/µL, 16 °C overnight",
                         MaterialKind.CATALYST)
    chimera = graph.product("chimera", "proximity-ligated RNA chimera",
                            MaterialKind.MOLECULAR, state=topology.chimera())
    graph.react("proximity_ligation", "Proximity-ligate the paired RNA fragments",
                StepKind.PROXIMITY_LIGATION,
                ((five_phosphate, InputRole.TEMPLATE),
                 (ligase, InputRole.CATALYST)), (chimera,))
    chimera=recover(graph,"release_chimeras",chimera,"Elute from streptavidin95°C10min inPKbuffer; TRIzol extraction and RNeasy cleanup")
    reversal = graph.input("photoreversal", "254 nm UV, 5 min on ice (2016 Experimental Procedures; JoVE section 6.1)",
                           MaterialKind.CONDITION)
    reversed_state = Scene()
    reversed_state.strand("chimera", [role("RNA partner A fragment"), role("RNA partner B fragment")], label="photoreversed RNA proximity-ligation product", mod5="P", mod3="OH")
    reversed_state.junction("chimera", "RNA partner A fragment", "RNA partner B fragment", "retained RNA proximity-ligation junction")
    reversed_state.ligation_end("chimera", "RNA partner B fragment", kind="single-strand",
                                polarity="3-prime", owner="substrate", text="RNA 3′-OH")
    reversed_state.note("chimera", "Psoralen crosslink photoreversed; the covalent RNA ligation junction remains.")
    reversed_chimera = graph.product("reversed_chimera", "photoreversed RNA chimera",
                                     MaterialKind.MOLECULAR, state=reversed_state)
    graph.react("photoreverse", "Photoreverse the psoralen crosslink",
                StepKind.CHEMICAL_CONVERSION,
                ((chimera, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)),
                (reversed_chimera,))
    linker = graph.input("rna_linker", "published activated 3′ RNA linker",
                         MaterialKind.ADAPTER, state=linker_input(),
                         source="Aw et al. JoVE 2017, materials list")
    linker_ligase = graph.input("linker_ligase", "T4 RNA ligase 2, truncated KQ (NEB M0373L), 25 °C, 2.5 h",
                                MaterialKind.CATALYST)
    linked_state = Scene()
    linked_state.strand("linked RNA", [
        *reversed_state.strands["chimera"].segs,
        Segment("3-prime RNA linker", RNA_LINKER)], label="3′-linker-ligated RNA", mod5="P", mod3="ddC")
    linked_state.junction("linked RNA", "RNA partner A fragment", "RNA partner B fragment",
                          "retained RNA proximity-ligation junction")
    linked_state.junction("linked RNA", "RNA partner B fragment", "3-prime RNA linker",
                          "RNA 3′-OH to linker 5′-rApp")
    linked_rna = graph.product("linked_rna", "3′-linker-ligated RNA chimera",
                               MaterialKind.MOLECULAR, state=linked_state)
    graph.react("ligate_rna_linker", "Ligate the activated 3′ RNA linker",
                StepKind.LIGATION,
                ((reversed_chimera, InputRole.TEMPLATE),
                 (linker, InputRole.STRUCTURAL),
                 (linker_ligase, InputRole.CATALYST)),
                (linked_rna,), geometry=rna_linker_geometry(reversed_chimera.state))
    linked_rna=recover(graph,"linked_rna_size",linked_rna,"6%TBE8Murea PAGE:110–130nt linked RNA, defining2016")
    rt_primer = graph.input("library_rt_primer", "published 96-nt RT primer",
                            MaterialKind.OLIGO, state=rt_state(),
                            source="Original2016 supplement two-iSp18 primer; retained5′P interpretation from prior FigureS2F review; laterJoVE materials agrees on sequence")
    rt_enzyme = graph.input("library_rt_enzyme",
                            "SuperScript III, 208 nM RT primer (50 °C, 30 min)",
                            MaterialKind.CATALYST)
    cdna = graph.product("library_cdna", "RT-primer-extended SPLASH cDNA",
                         MaterialKind.MOLECULAR,
                         state=rt_product_state(linked_rna.state))
    graph.react("library_rt", "Reverse-transcribe the linker-ligated RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((linked_rna, InputRole.TEMPLATE),
                 (rt_primer, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST)), (cdna,))
    hydrolysis = graph.input("rna_hydrolysis", "100 mM NaOH, 98 °C for 20 min (2016 Experimental Procedures; JoVE 7.13 adds 1 N stock)",
                             MaterialKind.CONDITION)
    copied_strand = cdna.state.strands['cDNA']
    linear_copy = Scene()
    linear_copy.strand('cDNA', copied_strand.segs, mod5=copied_strand.mod5, mod3=copied_strand.mod3,
                       label='Retained linear cDNA after RNA hydrolysis')
    free_cdna = graph.product("rna_free_cdna", "single-stranded SPLASH cDNA without RNA template",
                              MaterialKind.MOLECULAR, state=linear_copy)
    hydrolysed = graph.product("hydrolysed_rna", "alkali-hydrolysed RNA template",
                               MaterialKind.MOLECULAR)
    graph.react("hydrolyse_rna", "Hydrolyse the RNA template with NaOH",
                StepKind.CHEMICAL_CONVERSION,
                ((cdna, InputRole.TEMPLATE), (hydrolysis, InputRole.CONDITION)),
                (free_cdna, hydrolysed))
    graph.mark_terminal(Terminal(hydrolysed.id,Disposition.UNRESOLVED,"Chemical hydrolysis precedes physical PAGE. Exact hydrolysate recovery/clearance is not quantified; no complete removal assumed."))
    cdna_gel = graph.input("cdna_gel", "6% TBE-urea gel, excise 200–220 nt (2016; JoVE 7.17: 200–240 nt)",
                           MaterialKind.SELECTION)
    sized_cdna = graph.product("sized_cdna", "gel-purified 200–220 nt SPLASH cDNA",
                               MaterialKind.MOLECULAR, state=free_cdna.state)
    off_size = graph.product("off_size_cdna", "cDNA and primer outside the excised band",
                             MaterialKind.WASTE)
    graph.react("select_cdna", "Gel-select cDNA 96 nt longer than the ligated RNA",
                StepKind.SELECTION,
                ((free_cdna, InputRole.TEMPLATE), (cdna_gel, InputRole.SELECTION)),
                (sized_cdna, off_size))
    graph.discard(off_size, "left in the urea gel outside the excised slice")
    sized_cdna=recover(graph,"recover_cdna",sized_cdna,"Ethanol precipitation of eluted cDNA, defining2016")
    circle_ligase = graph.input("circle_ligase", "CircLigase II ssDNA ligase",
                                MaterialKind.CATALYST)
    incoming = sized_cdna.state.strands['cDNA']
    closed = circularize_ssdna(
        Construct(incoming.segs, name='Selected spacer-bearing SPLASH cDNA'),
        five_prime_phosphate=incoming.mod5 == 'p', three_prime_oh=incoming.mod3 == 'OH',
    )
    circle = graph.product("circular_cdna", "circularized SPLASH cDNA",
                           MaterialKind.MOLECULAR,state=closed,
                           source="Aw et al. Molecular Cell2016 circularization; source5′P previously read in FigureS2F")
    graph.react("circularize_cdna", "Circularize single-stranded cDNA",
                StepKind.CIRCULARIZATION,
                ((sized_cdna, InputRole.TEMPLATE),
                 (circle_ligase, InputRole.CATALYST)), (circle,),
                geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="Aw et al. 2016 original Figure S2F labels first-strand cDNA 5′P and shows its circularization; "
                              "the 2017 detailed protocol section 7/Table 6 names CircLigase II. "
                              "A base-resolved circular junction is not assembled in this model."))
    circle=recover(graph,"circle_cleanup",circle,"DNA Clean&Concentrator-5 column after CircLigaseII, defining2016")
    reviewed = ["rna", "crosslinker", "crosslink", "fragmentation_condition", "fragment",
                "selector", "select_duplexes", "end_phosphatase", "repair_three_prime",
                "end_kinase", "phosphorylate_five_prime", "proximity_ligase",
                "proximity_ligation", "photoreversal", "photoreverse", "rna_linker",
                "linker_ligase", "ligate_rna_linker", "library_rt_primer",
                "library_rt_enzyme", "library_rt", "rna_hydrolysis", "hydrolyse_rna",
                "cdna_gel", "select_cdna", "circle_ligase", "circularize_cdna"]
    forward = graph.input("library_forward", UNIVERSAL.name, MaterialKind.OLIGO,
                          state=UNIVERSAL, inferred=True, source=NEB_SET1_SOURCE)
    reverse = graph.input("library_reverse", INDEXED.name + " (example)", MaterialKind.OLIGO,
                          state=INDEXED, inferred=True, source=NEB_SET1_SOURCE)
    reference, indexed_copy = library_copies(circle.state, forward.state, reverse.state)
    unmapped = tuple(seg.name + "'" for seg in reference if seg.is_role_token())
    reference_state = Scene.duplex(reference.segments, label=reference.name, unpaired=unmapped)
    polymerase = graph.input("library_polymerase",
                             "Q5 DNA polymerase (2016 Experimental Procedures)",
                             MaterialKind.CATALYST)
    pcr_program = graph.input("library_pcr_program", "9–12 PCR cycles (2016 Experimental Procedures)",
                              MaterialKind.CONDITION, source=SOURCE)
    graph.declare_reviewed_scope((pcr_program.id,), SOURCE)
    library = graph.product("library_library", "SPLASH sequencing library",
                            MaterialKind.LIBRARY, state=reference_state, inferred=True)
    pcr_residual=graph.product('pcr_residual','native circular template strands and other PCR species; recovery unassigned',MaterialKind.MOLECULAR,state=circle.state)
    graph.react("library_pcr", "Amplify and index the SPLASH cDNA circle",
                StepKind.PCR,
                ((circle, InputRole.TEMPLATE),
                 (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (pcr_program, InputRole.CONDITION)),
                (library,pcr_residual), geometry=StrandPCRGeometry(
                    circle.state,
                    (PCRStrandContact("circle", forward.id, forward.state, len(RT_LEFT)),),
                    "The universal primer pairs with the 49-base RT arm in the modeled circle. "
                    "Copying across the closure reaches the opposing RT arm through the chimera.",
                    template_id=circle.id))
    graph.annotate(DetailView("library_pcr", "Index primer on the copied circular DNA arc",
                              indexed_copy.statement, state=indexed_copy))
    graph.mark_terminal(Terminal(pcr_residual.id,Disposition.UNRESOLVED,'PCR does not establish destruction/removal of the modified originalcircle or off-target products. Native class recovery at final gel selection remains unassigned.'))
    graph.annotate(SourceDiscrepancy(
        "photoreverse", "Photoreversal wavelength in the 2017 author protocol",
        (SourceClaim("Aw et al. JoVE 2017, section 6.1",
                     "irradiate the eluted RNA under UV 254 nm for 5 min on ice"),
         SourceClaim("Aw et al. JoVE 2017, Figure 1 legend",
                     "reverse crosslinking under UV light at 265 nm")),
        model_choice="The graph uses 254 nm, the value in the executable procedure step.",
        evidence="The numbered procedure gives the irradiation condition, duration and "
                 "temperature; the figure legend is a workflow summary.",
        uncertainty="The defining 2016 Molecular Cell Experimental Procedures also "
                    "irradiate at UV 254 nm for 5 min on ice, supporting the model "
                    "choice; the 265 nm legend value remains unexplained."))
    graph.annotate(Highlight('linked_rna_size','Defining2016 route and later2017 reference','The model selects2016 linkedRNA110–130nt, cDNA200–220nt and Q5 9–12PCR. Later2017JoVE uses110–140nt,200–240nt and Phusion/testPCR. These are version-scoped choices; ordinary later method changes do not establish errors in either publication.'))
    final_gel = graph.input("final_agarose_gel", "3% NuSieve GTG agarose gel",
                            MaterialKind.SELECTION, source=source)
    excised = graph.product("excised_final_band", "Excised 200–300 bp interval with indexed DNA",
                            MaterialKind.MOLECULAR, state=library.state)
    rest = graph.product("unselected_final_bands", "Agarose outside the selected interval", MaterialKind.WASTE)
    graph.react("excise_final_band", "Resolve final PCR products and retain the target gel interval",
                StepKind.SELECTION, ((library, InputRole.TEMPLATE), (final_gel, InputRole.SELECTION)),
                (excised, rest), changes_molecule=False, source=source)
    graph.discard(rest, "Unselected gel remains outside the sequencing stock.")
    graph.declare_reviewed_scope((final_gel.id, "excise_final_band"), source)
    library = recover(graph, 'final_size', excised, 'Recover the excised products with QIAGEN gel extraction',
                      state=excised.state)
    aliquot = graph.product("final_qc_aliquot", "Library aliquot for Qubit DNA HS quantification",
                            MaterialKind.QC, state=library.state)
    retained = graph.product("retained_library", "Gel-purified SPLASH library retained for acquisition",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_final_qc", "Withdraw a Qubit sample and retain the sequencing library",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (aliquot, retained),
                changes_molecule=False, source=source)
    qubit = graph.input("qubit_assay", "Qubit DNA HS assay", MaterialKind.CONDITION, source=source)
    measured = graph.product("measured_aliquot", "Library aliquot after Qubit DNA HS quantification",
                             MaterialKind.QC, state=aliquot.state)
    graph.react("quantify_library", "Measure the withdrawn library sample by Qubit",
                StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (qubit, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Used for Qubit DNA HS quantification."))
    instrument = graph.input("nextseq", "Illumina NextSeq 500", MaterialKind.CONDITION, source=source)
    loaded = graph.product("loaded_library", "Gel-purified SPLASH library presented for acquisition",
                           MaterialKind.LIBRARY, state=retained.state)
    graph.react("load_library", "Present the gel-purified library for paired-end acquisition",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=source)
    graph.declare_reviewed_scope(("allocate_final_qc", aliquot.id, retained.id,
                                  qubit.id, "quantify_library", measured.id, instrument.id,
                                  "load_library", loaded.id), source)
    graph.annotate(Highlight(
        "final_qc_aliquot", "Independent control libraries",
        "The 2016 Supplemental Experimental Procedures prepare the DMSO and "
        "non-biotin psoralen controls separately. Their size-selected RNA bypasses "
        "streptavidin enrichment before ligation and library preparation. They are "
        "comparators distinct from the captured production eluate and its Qubit aliquot."))
    graph.sequence(loaded, SequencingPlan(
        library=reference, primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["R2"], sp.TRUSEQ["I1"]),
        acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1":150, "Read 2":150},
        read_uses={"Read 1":"include", "Read 2":"include"}, unassigned_roles=("Index 1 (i7)",),
        limitation=SEQUENCING_ENDING))
    reviewed.extend(("library_forward", "library_reverse", "library_polymerase",
                     "library_pcr", "library_library"))
    graph.declare_reviewed_scope(REVIEWED_TARGETS, source)
    return graph.require_publishable()


REVIEWED_TARGETS=('rna','crosslinker','crosslink_irradiation','crosslink','fragmentation_condition','fragment','fragment_size_reagent','fragment_size','selector','select_duplexes','end_phosphatase','repair_three_prime','end_kinase','end_repair_atp','phosphorylate_five_prime','proximity_ligase','proximity_ligation','release_chimeras_reagent','release_chimeras','photoreversal','photoreverse','rna_linker','linker_ligase','ligate_rna_linker','linked_rna_size_reagent','linked_rna_size','library_rt_primer','library_rt_enzyme','library_rt','rna_hydrolysis','hydrolyse_rna','cdna_gel','select_cdna','recover_cdna_reagent','recover_cdna','circle_ligase','circularize_cdna','circle_cleanup_reagent','circle_cleanup','library_forward','library_reverse','library_polymerase','library_pcr','final_size_reagent','final_size','final_size_out')
