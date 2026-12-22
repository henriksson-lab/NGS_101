"""Original 2012 mouse ES-cell oxRRBS route."""

from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, P7, STEM, STEM_COMPLEMENT, TRUSEQ_READ1
from protocol_model import role
from seqprimers import SeqPrimer
from pcr import PCRGeometry
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from restriction import MSPI

SUPPLEMENT_URL = (
    "https://web.archive.org/web/20121021075630id_/"
    "http://www.sciencemag.org:80/content/suppl/2012/04/25/"
    "science.1220671.DC1/Booth-SOM.revision.1.pdf"
)
SOURCE = f'<a href="{SUPPLEMENT_URL}">Corrected 2012 Science supplement</a>'
METHODS = SOURCE + ", Methods on oxidation and oxRRBS."
FFPE_SOURCE = (
    METHODS + " Delegated QIAGEN EpiTect FFPE method. September 2009 handbook pp. 26–31, "
    "with the May 2020 handbook pp. 29–34 as a same-product comparator. The Booth study "
    "does not specify its handbook revision."
)
LEGACY_SOURCE = (
    "E-MTAB-1042 submitter protocol P-MTAB-25984 cites Gu et al. 2011 for the "
    "selected library preparation. Gu Table 2 and Figure 4 give the legacy "
    "standard and paired-end orders. Meissner et al. 2008 Methods and Figure S2 "
    "give the earlier RRBS design."
)
COMMON_ADAPTER_SCOPE = (
    "INFERRED shared window of the legacy standard and paired-end methylated "
    "Illumina designs. The study-selected full orders remain open."
)
READ1_CONTACT = SeqPrimer("Read 1", "Shared legacy Illumina Read 1 contact",
                          TRUSEQ_READ1, LEGACY_SOURCE)
READ_LIMIT = (
    "The 2012 supplement and E-MTAB-1042 report one 40-base GAIIx read. "
    "Both outer windows and the Read 1 contact are inferred from the shared "
    "standard and paired-end orders in the cited method. The study-selected full "
    "orders and the interval between the opposite stem and outer window remain open."
)
SHARED_FORWARD_CAP = P5[:-4]  # The rest of P5 overlaps the displayed Read 1 arm.
SHARED_REVERSE_CAP = P7[:21]  # Exclude the possible one-base overlap with the stem.
INSERT = Segment("Abbreviated endogenous mouse insert", "X" * 24, placeholder=True)
LEFT = MSPI.site[MSPI.top_cut:]
RIGHT = MSPI.site[:MSPI.bottom_cut]


def digest_scene():
    parts = [Segment("5′ MspI overhang", MSPI.overhang), Segment("Left paired base", LEFT[-1]),
             INSERT, Segment("Right paired base", RIGHT[0])]
    scene = Scene()
    scene.strand("fragment top", parts)
    scene.anneal("fragment bottom", parts, to="fragment top",
                 pair=("Left paired base", "Right paired base"))
    for strand in ("fragment top", "fragment bottom"):
        scene.overhang(strand, "5′ MspI overhang", polarity="5-prime", owner="substrate")
    return scene


def adapted_parts(conversion, *, sulfonated=False):
    """Regional top strand with the common legacy adapter intervals."""
    left, right = LEFT, RIGHT
    if conversion:
        left, right = (bases.replace("C", conversion) for bases in (left, right))
    converted_c = ""
    if conversion == "U":
        converted_c = ("U denotes sulfonated deoxyuridine before column desulfonation." if sulfonated
                       else "U denotes deoxyuridine after column desulfonation.")
    phase = ("Protected 5mC at every C in the historical comparator oligo."
             if conversion != "T" else "Ordinary bases in the PCR copy of the historical comparator arm.")
    return [
        role("5′ platform end"),
        Segment("Shared Read 1 arm before ligating dT", TRUSEQ_READ1[:-1], "r1",
                inferred=True, note=phase),
        Segment("Adapter-derived dT", "T", inferred=True),
        Segment("MspI start", left, inferred=conversion is not None, note=converted_c),
        INSERT,
        Segment("Klenow-filled MspI boundary", right, inferred=conversion is not None, note=converted_c),
        Segment("Klenow-added dA", "A", inferred=True),
        Segment("Shared opposite stem", STEM, "r2", inferred=True, note=phase),
        role("Opposite outer adapter region"),
    ]


def adapted_fragment(*, conversion=None, duplex=False, sulfonated=False):
    """Keep the original adapter arms forked before denaturation and PCR."""
    parts = adapted_parts(conversion, sulfonated=sulfonated)
    label = "Representative fragment with unmodified insert cytosines at the shown sites"
    if conversion == "U":
        label = ("Residual sulfonated deoxyuridine at the shown sites" if sulfonated
                 else "Desulfonated deoxyuridine at the shown sites")
    if not duplex:
        scene = Scene()
        scene.strand("retained strand", parts, label=label)
        return scene

    scene = Scene()
    # Split the pre-PCR Read 1 arm so the known paired stem stays on the
    # substrate track, with only the outer single-stranded arms unpaired.
    head, read_arm, *middle, tail = parts
    left_distal = Segment("Known legacy fork interval", read_arm.top[:-len(STEM_COMPLEMENT)],
                          "r1", inferred=True, note=read_arm.note)
    left_stem = Segment("Read 1-side stem", STEM_COMPLEMENT,
                        "r1", inferred=True, note=read_arm.note)
    one_strand = [head, left_distal, left_stem, *middle, tail]
    _, opposite_insert, _ = complement_segments((middle[1], middle[2], middle[3]))
    opposite = [head, left_distal, left_stem, *middle[:2], opposite_insert, *middle[3:], tail]
    scene.strand("top", one_strand, label=label)
    scene.anneal("bottom", opposite, to="top", pair=(opposite_insert.name, INSERT.name),
                 unpaired=(head.name, left_distal.name, tail.name),
                 label="Opposite strand of the same inferred forked class")
    scene.note("top", COMMON_ADAPTER_SCOPE)
    return scene


def pcr_product():
    parts = adapted_parts("T")
    return Construct([
        Segment("Shared PCR-derived 5′ end", SHARED_FORWARD_CAP, inferred=True),
        *parts[1:-1],
        role("Unassigned opposite arm", inferred=True),
        Segment("Shared PCR-derived 3′ end", revcomp(SHARED_REVERSE_CAP), inferred=True),
    ], name="INFERRED common PCR-derived library windows")


def protocol_graph():
    graph = ProtocolGraph("Booth 2012 mouse ES-cell oxRRBS", authority=SOURCE)
    source_dna = Scene.duplex([
        Segment("MspI site", MSPI.site), INSERT, Segment("Opposite MspI site", MSPI.site),
    ], label="Representative genomic interval bracketed by MspI sites")
    genomic = graph.input("mouse_dna", "Endogenous mouse ES-cell genomic DNA",
                          MaterialKind.BIOLOGICAL, state=source_dna, primary=True)
    mspi = graph.input("mspi", "MspI (Fermentas)", MaterialKind.CATALYST)
    cut = graph.product("cut", "MspI fragment with opposed 5′ CG overhangs",
                        MaterialKind.MOLECULAR, state=digest_scene())
    graph.react("digest_mspi", "MspI releases fragments with 5′ CG overhangs", StepKind.FRAGMENTATION,
                ((genomic, InputRole.TEMPLATE), (mspi, InputRole.CATALYST)), (cut,))

    klenow = graph.input("klenow", "Klenow (Fermentas)", MaterialKind.CATALYST)
    insert = Construct([Segment("MspI start", LEFT), INSERT, Segment("Distal filled MspI end", RIGHT)],
                       name="Repaired MspI fragment")
    blunt = graph.product("filled", "Filled blunt MspI fragment", MaterialKind.MOLECULAR,
                          state=Scene.duplex(list(insert)))
    graph.react("fill", "Klenow fills the recessed MspI ends", StepKind.END_REPAIR,
                ((cut, InputRole.TEMPLATE), (klenow, InputRole.CATALYST)), (blunt,))
    tailed = graph.product("tailed", "Filled fragment with two 3′ dA tails", MaterialKind.MOLECULAR,
                           state=dA_tailed_scene(EndPreparedDuplex(insert)))
    graph.react("tail", "Klenow adds 3′ dA tails for adapter ligation", StepKind.TAILING,
                ((blunt, InputRole.TEMPLATE), (klenow, InputRole.CATALYST)), (tailed,))

    contact = reported_adapter_end(
        "Historical methylated Illumina adapter", kind="cohesive", terminal_sequence="T",
        polarity="3-prime", body_sequence=STEM_COMPLEMENT,
        substrate_scenes=(tailed.state,), inferred=True,
        statement="The source joins methylated Illumina adapters to Klenow dA-tailed fragments. "
                  "A complementary 3′ dT and adjacent shared stem are inferred from the two legacy Figure 4 orders. The study stock remains unassigned.")
    adapter = graph.input("methyl_adapter", "Methylated Illumina adapters",
                          MaterialKind.ADAPTER, state=contact.scenes[0])
    ligase = graph.input("t4", "T4 DNA ligase (NEB)", MaterialKind.CATALYST)
    adapted = graph.product("adapted", "Methylated adapter-ligated MspI DNA", MaterialKind.MOLECULAR,
                            state=adapted_fragment(duplex=True), inferred=True)
    graph.react("ligate", "Methylated adapters join the dA-tailed fragment", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,), geometry=contact)

    gel = graph.input("gel", "110–380 bp gel selection followed by QIAquick and ethanol recovery",
                      MaterialKind.SELECTION)
    selected = graph.product("selected", "Recovered 110–380 bp adapter-ligated fraction",
                             MaterialKind.MOLECULAR, state=adapted.state)
    excluded = graph.product("excluded", "Fragments outside the selected gel interval",
                             MaterialKind.WASTE)
    graph.react("size_select", "Select the adapter-ligated size fraction and recover it from the gel",
                StepKind.SELECTION, ((adapted, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (selected, excluded), changes_molecule=False)
    graph.discard(excluded, "Only the selected gel interval is carried forward.")

    column = graph.input("spin_column", "Water-equilibrated mini quick spin oligo column",
                         MaterialKind.SELECTION)
    exchanged = graph.product("exchanged", "Eluate in water before division",
                              MaterialKind.MOLECULAR, state=selected.state)
    retained_salts = graph.product("salts", "Column-retained buffer and salts", MaterialKind.WASTE)
    graph.react("desalt", "Recover adapter-ligated DNA in water",
                StepKind.CLEANUP, ((selected, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (exchanged, retained_salts), changes_molecule=False)
    graph.discard(retained_salts, "Removed from the library by column exchange.")
    ox = graph.product("ox_aliquot", "Aliquot designated for oxidation", MaterialKind.MOLECULAR,
                       state=exchanged.state)
    bs = graph.product("bs_aliquot", "Reserved aliquot for nonoxidized BS", MaterialKind.MOLECULAR,
                       state=exchanged.state)
    reserve = graph.input("bs_reserve_volume", "5 µL reserved for the nonoxidized BS library",
                          MaterialKind.CONDITION)
    graph.react("split", "Divide the library into oxidized and matched nonoxidized aliquots",
                StepKind.SPLIT, ((exchanged, InputRole.TEMPLATE), (reserve, InputRole.CONDITION)),
                (ox, bs), changes_molecule=False)

    alkali = graph.input("alkali", "NaOH denaturation for the oxidation reaction",
                         MaterialKind.CONDITION)
    denatured = graph.product("denatured", "Denatured adapted DNA strands",
                               MaterialKind.MOLECULAR, state=adapted_fragment())
    opposite = graph.product("denatured_complement", "Denatured complementary strand population",
                             MaterialKind.MOLECULAR, state=adapted_fragment())
    graph.react("denature", "Denature the oxidation aliquot to expose single-stranded DNA",
                StepKind.STRAND_SEPARATION, ((ox, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)),
                (denatured, opposite,))
    perruthenate = graph.input("perruthenate", "Potassium perruthenate", MaterialKind.CONDITION)
    oxidized = graph.product("oxidized", "Adapted strands after 5hmC oxidation to 5fC",
                             MaterialKind.MOLECULAR, state=denatured.state)
    graph.react("oxidize", "Oxidize 5hmC to 5fC on the denatured strands",
                StepKind.CHEMICAL_CONVERSION, ((denatured, InputRole.TEMPLATE),
                                                (opposite, InputRole.TEMPLATE),
                                                (perruthenate, InputRole.CONDITION)), (oxidized,))
    ox_ready = graph.product("oxidized_recovered", "Recovered oxidized strands",
                             MaterialKind.MOLECULAR, state=oxidized.state)
    oxidant_waste = graph.product("oxidant_waste", "Removed oxidation reagents", MaterialKind.WASTE)
    graph.react("recover_oxidized", "Recover oxidized DNA through the water-equilibrated column",
                StepKind.CLEANUP, ((oxidized, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (ox_ready, oxidant_waste), changes_molecule=False)
    graph.discard(oxidant_waste, "Removed during recovery before bisulfite.")

    bisulfite = graph.input("bisulfite", "EpiTect bisulfite with two complete FFPE thermal programs",
                            MaterialKind.CONDITION)
    bind = graph.input("epitect_bind", "EpiTect membrane, Buffer BL with carrier RNA, ethanol and Buffer BW",
                       MaterialKind.SELECTION, source=FFPE_SOURCE)
    desulfonation = graph.input("epitect_bd", "EpiTect Buffer BD", MaterialKind.CONDITION,
                                source=FFPE_SOURCE)
    elution = graph.input("epitect_elute", "EpiTect Buffer BW washes and Buffer EB elution",
                          MaterialKind.SELECTION, source=FFPE_SOURCE)
    polymerase = graph.input("pfu", "Pfu Turbo Cx", MaterialKind.CATALYST)
    forward = graph.input("ill_forward", "Forward member of Illumina adapter-specific primers",
                          MaterialKind.OLIGO)
    reverse = graph.input("ill_reverse", "Reverse member of Illumina adapter-specific primers",
                          MaterialKind.OLIGO)
    ampure = graph.input("ampure", "AMPure XP beads", MaterialKind.SELECTION)
    for branch, material in (("oxrrbs", ox_ready), ("rrbs", bs)):
        treated = graph.product(branch + "_sulfonated", "Bisulfite-treated strands before desulfonation",
                                MaterialKind.MOLECULAR, state=adapted_fragment(conversion="U", sulfonated=True))
        graph.react(branch + "_convert", "Treat the " + branch + " strands with bisulfite",
                    StepKind.CHEMICAL_CONVERSION, ((material, InputRole.TEMPLATE),
                                                   (bisulfite, InputRole.CONDITION)), (treated,))
        bound = graph.product(branch + "_column_bound", "Membrane-bound sulfonated DNA",
                              MaterialKind.MOLECULAR, state=treated.state, inferred=True)
        flowthrough = graph.product(branch + "_column_flowthrough", "Binding flow-through and first wash",
                                    MaterialKind.WASTE)
        graph.react(branch + "_bind", "INFERRED — bind the bisulfite-treated strands and wash",
                    StepKind.CLEANUP, ((treated, InputRole.TEMPLATE), (bind, InputRole.SELECTION)),
                    (bound, flowthrough), changes_molecule=False, source=FFPE_SOURCE)
        graph.discard(flowthrough, "Separated during EpiTect binding and initial wash.")
        desulfonated = graph.product(branch + "_desulfonated", "Membrane-bound DNA after desulfonation",
                                     MaterialKind.MOLECULAR, state=adapted_fragment(conversion="U"),
                                     inferred=True)
        graph.react(branch + "_desulfonate", "INFERRED — desulfonate DNA on the membrane",
                    StepKind.CHEMICAL_CONVERSION, ((bound, InputRole.TEMPLATE),
                                                   (desulfonation, InputRole.CONDITION)),
                    (desulfonated,), source=FFPE_SOURCE)
        converted = graph.product(branch + "_converted", "Recovered " + branch + " DNA before PCR",
                                  MaterialKind.MOLECULAR, state=desulfonated.state, inferred=True)
        washes = graph.product(branch + "_column_washes", "Post-desulfonation column waste",
                               MaterialKind.WASTE)
        graph.react(branch + "_elute", "INFERRED — wash and elute DNA for PCR", StepKind.CLEANUP,
                    ((desulfonated, InputRole.TEMPLATE), (elution, InputRole.SELECTION)),
                    (converted, washes), changes_molecule=False, source=FFPE_SOURCE)
        graph.discard(washes, "Separated during on-column recovery before PCR.")
        amplified = graph.product(branch + "_amplified", "Amplified " + branch + " library",
                                  MaterialKind.LIBRARY, state=pcr_product())
        graph.react(branch + "_pcr", "PCR copies the converted " + branch + " insert and "
                    "adds inferred outer library ends",
                    StepKind.PCR, ((converted, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
                                   (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL)),
                    (amplified,),
                    geometry=PCRGeometry.unavailable(converted.state,
                        reason="The original specifies 18 cycles with Illumina adapter-specific primers. "
                               "E-MTAB-1042 cites Gu Table 2 and Figure 4 for the library method. "
                               "The standard and paired-end sets support common outer windows but "
                               "leave the study-selected reverse order open."))
        stock = graph.product(branch + "_stock", "Recovered " + branch + " library for GAIIx",
                              MaterialKind.LIBRARY, state=amplified.state)
        waste = graph.product(branch + "_waste", "Removed " + branch + " bead cleanup liquids",
                              MaterialKind.WASTE)
        graph.react(branch + "_clean", "Recover the amplified " + branch + " library with AMPure XP",
                    StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                    (stock, waste), changes_molecule=False)
        graph.discard(waste, "Physically separated during bead purification.")
        graph.sequence(stock, SequencingPlan(
            library=stock.state, primers=(READ1_CONTACT,), acquired_roles=("Read 1",),
            read_lengths={"Read 1": 40}, read_uses={"Read 1": "include"},
            limitation=READ_LIMIT))
    ffpe_steps = (bind.id, desulfonation.id, elution.id,
                  "oxrrbs_bind", "oxrrbs_desulfonate", "oxrrbs_elute",
                  "rrbs_bind", "rrbs_desulfonate", "rrbs_elute")
    graph.declare_reviewed_scope((key for key in (*graph.materials, *graph.steps)
                                  if key not in ffpe_steps), METHODS)
    graph.declare_reviewed_scope(ffpe_steps, FFPE_SOURCE)
    return graph.require_publishable()

PCR_PRIMER_EXCEPTIONS = {
    step: "Corrected 2012 supplement, oxRRBS Methods, names Illumina adapter-specific primers "
          "after EpiTect treatment. Exact stock orders and occupancy remain unassigned."
    for step in ("oxrrbs_pcr", "rrbs_pcr")
}
