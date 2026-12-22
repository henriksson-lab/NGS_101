"""Ramani et al. 2017 sci-Hi-C chemistry."""
from __future__ import annotations
import sys
from copy import deepcopy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, MolecularState, Row, Scene, Segment, Workflow, complement_segments, feature, revcomp
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, SourceClaim, SourceDiscrepancy, DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from restriction import DPNII, Digest
from single_cell_hic import ContactWorkflow
WORKFLOW = ContactWorkflow("sci-Hi-C", DPNII, "combinatorial indexing", "bridge-adaptor", "PCR", barcoding_rounds=2)
TITLE = "sci-Hi-C — two-level combinatorial indexing of contacts"
NOTES = "01_sci-hi-c.html"
CITATION = 'Defining source: <a href="https://doi.org/10.1038/nmeth.4155">Ramani et al., <i>Nature Methods</i> (2017)</a>.'
SUMMARY = "A first well barcode enters through indexed bridge adaptors before proximity ligation; a second well barcode enters through indexed library adaptors after redistribution."
LIBRARY_CAVEAT = ("<b>Right-arm PCR junction from the printed oligos.</b> The supplementary "
    "protocol p.22 (Buffers and Materials) prints Barcoded Illumina R as "
    "P7–[10 bp barcode]–TGACTGGAGTTCAGACGTGTGCT. Its 23-base 3′ arm pairs with the "
    "Supplementary Data SeqShort_BC1_LO arm ...AGCACACGTCTGAACTCCAGTCA, one base short "
    "of the LO 3′-terminal C. The PCR product therefore carries ...CCAGTCA directly before "
    "the ten-base PCR barcode; a standard TruSeq Read 2 primer anneals with only its "
    "5′-terminal G unpaired. Whether the authors intended a GTGACTGG... arm is not "
    "stated; the model follows the printed primer. The ten individual PCR-barcode "
    "sequences are not printed in the article or supplements, and no index-read "
    "recipe is reported. The ten-base PCR barcode is separate from inline BC2 and "
    "internal BC1.")
LIBRARY_CAVEAT += (" The native bead-bound view checks the 13-base terminal contact "
                   "of printed Illumina F and the 23-base arm of printed Barcoded "
                   "Illumina R on the ordered SeqShort_BC1_LO arm.")
READ_LENGTHS = {"Read 1": 250, "Read 2": 250}
PCR_FORWARD = il.P5 + il.TRUSEQ_READ1[4:]
PCR_REVERSE_WRITTEN = il.P7 + "[10 bp barcode]" + "TGACTGGAGTTCAGACGTGTGCT"
PCR_REVERSE_ARM = PCR_REVERSE_WRITTEN.partition("[10 bp barcode]")[2]
STEPS = (("Digest in 96 wells", "Distribute fixed nuclei and digest chromatin with DpnII."),
         ("Barcode round 1", "Ligate biotinylated indexed bridge adaptors to restriction ends in each first-round well."),
         ("Pool, ligate, redistribute", "Pool nuclei, proximity-ligate bridged ends, then sort a small number of nuclei into second-round wells."),
         ("Barcode round 2 and PCR", "Reverse-crosslink, digest with MseI/HaeIII, end-repair and dA-tail in the second wells; add indexed Illumina Y adaptors, enrich biotin-bearing molecules and PCR-amplify."))
READOUT = "The first eight bases of each genomic read carry BC2; the two BC1 copies flank the internal bridge. The barcode pair assigns the contact to a nucleus."
JUNCTION_CAPTION = "The contact junction contains the first-round indexed bridge (BC1); ** marks each ligation boundary."
LIBRARY_CAPTION = "BC1 remains internal. BC2 is an 8-bp inline barcode at both read starts, followed by the source-printed CGT fixed bases; BC2 is not the separate ten-base PCR barcode. The right arm is the printed SeqShort LO sequence up to the 3′ end of the printed Barcoded Illumina R arm; the ten PCR-barcode bases are not printed by the source."
JUNCTIONS = (("locus A", "DpnII end A", "restriction end"),
             ("DpnII end A", "round-1 barcode A", "adapter ligation"),
             ("round-1 barcode B", "DpnII end B", "adapter ligation"))
BC1_EXAMPLE = "GAGCTCGA"  # A1 bridge-adaptor barcode, Supplementary Spreadsheet 1
BRIDGE_CORE = BC1_EXAMPLE + "G"  # pairs to MKVII_R_1; final G begins the EcoRI site
BRIDGE_ECORI_OVERHANG = "AATT"
BRIDGE_F_A1 = "GATC" + BRIDGE_CORE + BRIDGE_ECORI_OVERHANG
BRIDGE_R_A1 = revcomp(BRIDGE_CORE)

def contact_product():
    return Construct([Segment("locus A", "X"*22, placeholder=True), Segment("DpnII end A", "GATC", "me"),
        Segment("round-1 barcode A", BC1_EXAMPLE, "cbc",
                feature=feature("cell_bc1_a", "cell_barcode", "combinatorial", group="cell_id", part="round 1, end A")), Segment("bridge EcoRI site", "GAATTC", "me"),
        Segment("round-1 barcode B", revcomp(BC1_EXAMPLE), "cbc",
                feature=feature("cell_bc1_b", "cell_barcode", "combinatorial", group="cell_id", part="round 1, end B")), Segment("DpnII end B", "GATC", "me"),
        Segment("locus B", "X"*22, placeholder=True)], name="sci-Hi-C bridged contact")


def bridge_adapter_geometry():
    """MKVII_F_1/MKVII_R_1: DpnII-compatible end, BC1 and EcoRI overhang."""
    sc = Scene()
    barcode = Segment("BC1", BC1_EXAMPLE, "cbc",
                      feature=feature("cell_bc1_a", "cell_barcode", "combinatorial",
                                      group="cell_id", part="round 1, end A"))
    core_tail = Segment("paired EcoRI G", BRIDGE_CORE[-1], "me")
    sc.strand("MKVII_F_1", [Segment("5′ GATC", "GATC", "me"),
                             barcode, core_tail,
                             Segment("3′ AATT", BRIDGE_ECORI_OVERHANG, "me")],
              mod3="internal biotin-dT in AATT")
    reverse = complement_segments((barcode, core_tail))
    sc.anneal("MKVII_R_1", reverse, to="MKVII_F_1", pair=(reverse[-1].name, barcode.name))
    sc.ligation_end("MKVII_F_1", "5′ GATC", kind="cohesive", polarity="5-prime",
                    owner="adapter", text="5′-GATC DpnII-compatible end")
    sc.mark("MKVII_F_1", "3′ AATT",
            "Outgoing overhang retained for the later proximity ligation")
    return AdapterLigationGeometry.known(
        "cohesive", sc,
        statement="Ramani et al. Supplementary Spreadsheet 1 prints MKVII_F_1 and MKVII_R_1, including the 5′ GATC end, eight-base barcode and internal biotin-dT.")


def dpnii_recipient():
    """Representative 5′ DpnII terminus of the retained chromatin fragment."""
    tip = Segment("DpnII 5′ GATC", DPNII.site, "me")
    body = Segment("genomic flank", "X" * 20, placeholder=True)
    opposite, = complement_segments((body,))
    scene = Scene()
    scene.strand("recipient", (tip, body), label="DpnII cut strand", mod5="phosphate")
    scene.anneal("recipient opposite", (opposite,), to="recipient",
                 pair=(opposite.name, body.name), label="DpnII recessed strand")
    scene.overhang("recipient", tip.name, polarity="5-prime", owner="substrate")
    return scene


def other_bridge_stock():
    scene = Scene()
    scene.strand("other bridge", (Segment("5′ GATC", DPNII.site), Segment(
        "well-dependent bridge", "[variable BC1 and bridge body]", placeholder=True),
        Segment("3′ AATT", BRIDGE_ECORI_OVERHANG)),
        label="Conserved ends across the other 95 distinct BC1 duplexes")
    scene.overhang("other bridge", "5′ GATC", polarity="5-prime", owner="adapter")
    return scene


def bc1_contact(recipient, bridge, statement):
    return AdapterLigationGeometry.known(
        "cohesive", recipient, bridge,
        contact_pairs=((bridge.overhangs[0], recipient.overhangs[0]),),
        statement=statement)


def a1_bridged_end(recipient, bridge):
    """Seal the DpnII recipient 5′ end onto the A1 bridge's paired reverse strand."""
    top = recipient.strands["recipient"]
    opposite = recipient.strands["recipient opposite"]
    donor = bridge.strands["MKVII_F_1"]
    reverse = bridge.strands["MKVII_R_1"]
    scene = Scene()
    scene.strand("bridged recipient", (*reverse.segs, *top.segs),
                 label="A1 bridge reverse joined to the original DpnII strand")
    scene.anneal("A1 bridge forward", donor.segs, to="bridged recipient",
                 pair=(donor.segs[1].name, reverse.segs[-1].name),
                 mod3=donor.mod3, label="A1 barcode and retained biotin-dT")
    scene.anneal("recipient opposite", opposite.segs, to="bridged recipient",
                 pair=(opposite.segs[0].name, top.segs[-1].name),
                 label="Recessed genomic strand at the other nick")
    scene.junction("bridged recipient", reverse.segs[-1].name, top.segs[0].name,
                   "BC1 bridge–genomic junction")
    scene.mark("A1 bridge forward", donor.segs[-1].name,
               "Distal 3′ AATT remains available for the proximity step")
    scene.note("recipient opposite", "Reciprocal sealing is outside this representative nick view.")
    return scene


def y_adapter_geometry():
    """SeqShort_BC1 HI/LO: forked TruSeq adapter with a one-base 3′ dT end."""
    hi = il.TRUSEQ_READ1 + BC2_EXAMPLE + "CGT"
    # The printed LO arm joins ``...AAG`` directly to ``ATCG...``: it omits the first G
    # of the standalone 34-nt Index-1 primer constant.
    lo = "CGCAAGGTCAAG" + il.INDEX1_PRIMER[1:]
    paired_hi = hi[-24:-1]
    paired_lo = lo[:23]
    if paired_hi != revcomp(paired_lo):
        raise ValueError("sci-Hi-C Y-adapter HI/LO core does not pair")
    sc = Scene()
    sc.strand("SeqShort_BC1_HI", [Segment("unpaired Read-1 arm", hi[:-24], "r1"),
                                  Segment("paired HI core", paired_hi, "cbc"),
                                  Segment("3′ dT", hi[-1], "me")], mod3="phosphorothioate")
    sc.anneal("SeqShort_BC1_LO paired end", [Segment("paired LO core", paired_lo, "cbc")],
              to="SeqShort_BC1_HI", pair=("paired LO core", "paired HI core"), mod5="phosphate")
    sc.ligation_end("SeqShort_BC1_HI", "3′ dT", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="3′-dT pairs with a dA-tailed insert")
    lo_sc = Scene()
    lo_sc.strand("complete SeqShort_BC1_LO",
                 [Segment("paired LO core", paired_lo, "cbc"),
                  Segment("unpaired Index-1 arm", lo[23:], "r2")], mod5="phosphate")
    lo_sc.note("complete SeqShort_BC1_LO",
               "The forked unpaired arm is shown separately so its bases remain readable.")
    return AdapterLigationGeometry.known(
        "cohesive", sc, lo_sc,
        statement="Ramani et al. Supplementary Spreadsheet 1 prints the complete SeqShort_BC1 HI/LO pair and its modifications; BC1 is representative of 96 Y adapters.")

def indexed_end_geometry(round_number):
    """Check the conserved ligating overlap seen across the workbook variants."""
    scene = Scene()
    adapter_body = Segment("indexed adapter", "[indexed adapter]", placeholder=True)
    genomic_body = Segment("genomic flank", "[genomic flank]", placeholder=True)
    if round_number == 1:
        adapter_tip = Segment("bridge GATC", BRIDGE_F_A1[:4], "me")
        substrate_tip = Segment("DpnII GATC", DPNII.site, "me")
        scene.strand("bridge", [adapter_tip, adapter_body], label="BC1 bridge, ligating end")
        scene.anneal("recipient", [substrate_tip, genomic_body], to="bridge",
                     pair=(substrate_tip.name, adapter_tip.name),
                     label="DpnII end", mod5="phosphate")
        polarity = "5-prime"
        adapter = "bridge"
        statement = ("Every MKVII_F/R pair in Supplementary Spreadsheet 1 has the same "
                     "5′ GATC bridge end. The window shows the overlap with a DpnII "
                     "recipient; the well-specific index is outside the window.")
    else:
        adapter_tip = Segment("Y-adapter dT", Y_HI_A1[-1], "me")
        substrate_tip = Segment("insert dA", "A", "me")
        scene.strand("Y adapter", [adapter_body, adapter_tip],
                     label="BC2 Y adapter, ligating end", mod3="phosphorothioate")
        scene.anneal("recipient", [genomic_body, substrate_tip], to="Y adapter",
                     pair=(substrate_tip.name, adapter_tip.name), label="dA-tailed end")
        polarity = "3-prime"
        adapter = "Y adapter"
        statement = ("Every SeqShort_HI/LO pair in Supplementary Spreadsheet 1 has the "
                     "same 3′ dT end. The window shows the overlap with the dA-tailed "
                     "recipient from Supplementary Methods steps 9–11.")
    donor = scene.overhang(adapter, adapter_tip.name, polarity=polarity,
                           text=f"adapter {adapter_tip.name}")
    recipient = scene.overhang("recipient", substrate_tip.name, polarity=polarity,
                               owner="substrate", text=f"recipient {substrate_tip.name}")
    return AdapterLigationGeometry.known("cohesive", scene, statement=statement,
                                         contact_pairs=((donor, recipient),))



def adapter_workflow():
    start=Scene.duplex([Segment("DpnII fragment", "X"*20+"GATC", placeholder=True)],label="DpnII-digested chromatin")
    w=Workflow(MolecularState("DpnII restriction ends",tuple(start.rows())))
    bridge=bridge_adapter_geometry()
    w.ligate_adapter("Ligate first-round bridge adapters",bridge,Scene.duplex(list(contact_product()),label="bridged contact").rows(),name="bridge-adapter contact",note="BC1 remains internal after proximity ligation.")
    yend=y_adapter_geometry()
    w.ligate_adapter("Ligate second-round indexed Y adapters",yend,Scene.duplex(list(final_library()),label="sci-Hi-C library").rows(),name="BC2 library",note="BC2 begins each genomic read.")
    return w
BC2_EXAMPLE = "TGACCTTG"  # A1 adapter, Supplementary Data oligo table
Y_HI_A1 = il.TRUSEQ_READ1 + BC2_EXAMPLE + "CGT"
Y_LO_A1 = "CGCAAGGTCAAG" + il.INDEX1_PRIMER[1:]
# The printed reverse-primer arm anneals inside the LO 3' arm; the product's Read 2
# side is the LO sequence from the BC2 junction up to the primer's 3'-paired end.
_lo_arm = Y_LO_A1[len("CGCAAGGTCA"):]
_arm_site = _lo_arm.find(revcomp(PCR_REVERSE_ARM))
if _arm_site < 0:
    raise ValueError("printed Barcoded Illumina R arm must pair with SeqShort LO")
R2_ARM_FROM_PRIMER = _lo_arm[:_arm_site + len(PCR_REVERSE_ARM)]
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"])
REQUIRED_ROLES = ("Read 1", "Read 2")
def final_library(retained_interval=None):
    if retained_interval is None:
        retained_interval = bc2_contact_interval(contact_product())
    lib = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("Read 1 arm", il.TRUSEQ_READ1[4:], "r1"),
        *retained_interval,
        Segment("Read 2 site (LO arm to primer 3′ end)", R2_ARM_FROM_PRIMER, "r2",
                note="SeqShort LO bases copied by printed Barcoded Illumina R; LO 3′-terminal C not carried"),
        Segment("PCR sample barcode (sequences not printed)", "I" * 10, "cbc", placeholder=True,
                feature=feature("pcr_sample_index", "sample_index", "unknown")),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="sci-Hi-C two-barcode library")
    errors = sp.verify(lib, SEQ_PRIMERS, required_roles=REQUIRED_ROLES)
    if errors: raise ValueError("invalid sci-Hi-C library: " + "; ".join(errors))
    return lib


def bc2_contact_interval(contact):
    return Construct([
        Segment("BC2 A1", BC2_EXAMPLE, "cbc",
                feature=feature("cell_bc2_a", "cell_barcode", "combinatorial", group="cell_id", part="round 2, end A")), Segment("fixed read prefix", "CGT", "me"),
        *contact,
        Segment("opposite fixed prefix", revcomp("CGT"), "me"),
        Segment("BC2 end B", revcomp(BC2_EXAMPLE), "cbc",
                feature=feature("cell_bc2_b", "cell_barcode", "combinatorial", group="cell_id", part="round 2, end B")),
    ], name="Representative BC1/BC2 contact interval")


def protocol_graph() -> ProtocolGraph:
    """The two published barcode rounds and their retained contact path."""
    source = "Ramani et al. 2017; doi:10.1038/nmeth.4155"
    graph = ProtocolGraph(TITLE, authority=source)
    nuclei = graph.input("nuclei", "fixed nuclei containing chromosomal DNA",
                         MaterialKind.BIOLOGICAL, primary=True)
    dpnii = graph.input("dpnii", "DpnII restriction enzyme", MaterialKind.CATALYST)
    digested = graph.product("digested", "DpnII-digested nuclei",
                             MaterialKind.MOLECULAR,
                             state=dpnii_recipient(),
                             chemical_state=Digest(DPNII, "X" * 18, "X" * 18))
    graph.react("digest", "Digest chromatin with DpnII", StepKind.DIGESTION,
                ((nuclei, InputRole.TEMPLATE), (dpnii, InputRole.CATALYST)),
                (digested,))

    first_plate = graph.input("first_plate", "first 96-well barcode plate",
                              MaterialKind.CONDITION)
    round1 = graph.product("round1_a1", "DpnII fragments in representative A1 well",
                           MaterialKind.MOLECULAR, state=digested.state,
                           chemical_state=digested.chemical_state)
    other_round1 = graph.product("round1_other", "fragments in the other 95 first wells",
                                 MaterialKind.MOLECULAR, state=digested.state,
                                 chemical_state=digested.chemical_state)
    graph.react("partition_round1", "Distribute intact nuclei into first-round wells",
                StepKind.PARTITION,
                ((digested, InputRole.TEMPLATE), (first_plate, InputRole.CONDITION)),
                (round1, other_round1), changes_molecule=False)
    a1_bridge = bridge_adapter_geometry()
    bridge = graph.input("bridge_adapter", "A1 indexed biotinylated bridge duplex",
                         MaterialKind.ADAPTER, state=a1_bridge.scenes[0],
                         source=source + " Supplementary Data, MKVII_F_1/MKVII_R_1")
    bridge_ligase = graph.input("bridge_ligase", "T4 DNA ligase for bridge-adaptor ligation",
                                MaterialKind.CATALYST)
    bridged = graph.product("bridged", "first-round A1 indexed restriction fragments",
                            MaterialKind.MOLECULAR, state=a1_bridged_end(round1.state, bridge.state))
    graph.react("ligate_bridge", "Ligate biotinylated BC1 bridge adaptors",
                StepKind.LIGATION,
                ((round1, InputRole.TEMPLATE), (bridge, InputRole.STRUCTURAL),
                 (bridge_ligase, InputRole.CATALYST)), (bridged,),
                geometry=bc1_contact(round1.state, bridge.state, a1_bridge.statement))
    other_bridges = graph.input("other_bridges", "the other 95 indexed bridge duplexes",
                                MaterialKind.ADAPTER, state=other_bridge_stock(), inferred=True,
                                source=source + " Supplementary Data lists all 96 members")
    other_bridged = graph.product("other_bridged", "other first-round indexed fragments",
                                  MaterialKind.MOLECULAR)
    graph.react("ligate_other_bridges", "Ligate the other BC1 bridge adaptors",
                StepKind.LIGATION,
                ((other_round1, InputRole.TEMPLATE),
                 (other_bridges, InputRole.STRUCTURAL),
                 (bridge_ligase, InputRole.CATALYST)), (other_bridged,),
                geometry=bc1_contact(other_round1.state, other_bridges.state,
                    "The other BC1 duplexes carry the conserved 5′ GATC. Their distinct "
                    "barcode-bearing regions and products remain separate from the A1 view."))

    pool_condition = graph.input("pool_condition", "pool intact first-round nuclei",
                                 MaterialKind.CONDITION)
    mixed = deepcopy(bridged.state)
    mixed.strand("other wells", (Segment("Other BC1-bearing ends", "[distinct well-specific products]",
                                        placeholder=True),),
                 label="Other 95 wells contribute independent indexed nuclei")
    pooled = graph.product("pooled_round1", "pooled BC1-tagged nuclei",
                           MaterialKind.MOLECULAR, state=mixed)
    graph.react("pool_round1", "Pool first-round wells before contact ligation",
                StepKind.POOL,
                ((bridged, InputRole.TEMPLATE),
                 (other_bridged, InputRole.TEMPLATE),
                 (pool_condition, InputRole.CONDITION)), (pooled,),
                changes_molecule=False)
    pnk = graph.input("pnk", "T4 polynucleotide kinase", MaterialKind.CATALYST)
    phosphorylated = graph.product("phosphorylated", "phosphorylated first-round bridge ends",
                                   MaterialKind.MOLECULAR)
    graph.react("phosphorylate", "Phosphorylate pooled bridged nuclei before in-situ ligation",
                StepKind.PHOSPHORYLATION,
                ((pooled, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (phosphorylated,))
    contact_ligase = graph.input("contact_ligase", "T4 DNA ligase for in-situ ligation",
                                 MaterialKind.CATALYST)
    contacts = graph.product("contacts", "BC1-flanked proximity-ligation products",
                             MaterialKind.MOLECULAR, state=contact_product())
    graph.react("proximity_ligation", "Ligate spatially adjacent bridged fragments",
                StepKind.PROXIMITY_LIGATION,
                ((phosphorylated, InputRole.TEMPLATE),
                 (contact_ligase, InputRole.CATALYST)), (contacts,))

    second_plate = graph.input("second_plate", "dilute into second 96-well plate",
                               MaterialKind.CONDITION)
    round2 = graph.product("round2_wells", "contact molecules in second-round wells",
                           MaterialKind.MOLECULAR, state=contacts.state)
    other_round2 = graph.product("round2_other", "contacts in the other second-round wells",
                                 MaterialKind.MOLECULAR, state=contacts.state)
    graph.react("partition_round2", "Redistribute at most 25 nuclei per second well",
                StepKind.PARTITION,
                ((contacts, InputRole.TEMPLATE), (second_plate, InputRole.CONDITION)),
                (round2, other_round2), changes_molecule=False)
    crosslink_reversal = graph.input("crosslink_reversal", "SDS and proteinase K reverse-crosslinking mix",
                                     MaterialKind.CONDITION)
    ampure = graph.input("ampure", "AMPure bead cleanup", MaterialKind.SELECTION)
    msei = graph.input("msei", "MseI four-cutter", MaterialKind.CATALYST)
    haeiii = graph.input("haeiii", "HaeIII four-cutter", MaterialKind.CATALYST)
    repair = graph.input("end_repair_klenow", "Klenow end-repair polymerase",
                         MaterialKind.CATALYST)
    datp = graph.input("datp", "dATP tailing substrate", MaterialKind.MOLECULAR)
    exo_minus = graph.input("tailing_klenow_exo_minus", "Klenow exo- dA-tailing polymerase",
                            MaterialKind.CATALYST)
    tailed_wells = []
    for suffix, well in (("a1", round2), ("other", other_round2)):
        deproteinized = graph.product("deproteinized_" + suffix,
                                      "reverse-crosslinked contact DNA in " + suffix,
                                      MaterialKind.MOLECULAR, state=well.state)
        graph.react("reverse_crosslink_" + suffix, "Reverse crosslinks after second-well dilution",
                    StepKind.DEPROTEINIZATION,
                    ((well, InputRole.TEMPLATE),
                     (crosslink_reversal, InputRole.CONDITION)), (deproteinized,))
        purified = graph.product("purified_" + suffix, "AMPure-cleaned contact DNA in " + suffix,
                                 MaterialKind.MOLECULAR, state=deproteinized.state)
        cleanup_waste = graph.product("cleanup_waste_" + suffix,
                                      "unretained cleanup material in " + suffix,
                                      MaterialKind.WASTE)
        graph.react("ampure_cleanup_" + suffix, "Clean contact DNA on AMPure beads",
                    StepKind.CLEANUP,
                    ((deproteinized, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                    (purified, cleanup_waste), changes_molecule=False)
        graph.discard(cleanup_waste, "unretained material leaves the well")
        # Select a contact-bearing fragment. Actual distal cut positions remain open.
        selected_interval = purified.state.slice("DpnII end A", "DpnII end B")
        core = Construct([
            Segment("locus A", "XXX...XXX", placeholder=True),
            *selected_interval,
            Segment("locus B", "XXX...XXX", placeholder=True),
        ], name="Selected four-cutter fragment carrying the junction")
        digested_again = graph.product("four_cutter_product_" + suffix,
                                       "Selected contact-bearing MseI/HaeIII fragment in " + suffix,
                                       MaterialKind.MOLECULAR, state=core, inferred=True)
        graph.react("four_cutter_digest_" + suffix,
                    "Digest second-well contact DNA with MseI and HaeIII",
                    StepKind.DIGESTION,
                    ((purified, InputRole.TEMPLATE), (msei, InputRole.CATALYST),
                     (haeiii, InputRole.CATALYST)), (digested_again,))
        repaired_view = blunt_duplex_scene(digested_again.state, label="Representative blunt contact duplex")
        repaired = graph.product("repaired_" + suffix, "end-repaired contact DNA in " + suffix,
                                 MaterialKind.MOLECULAR, state=repaired_view)
        end_source = source + " Supplementary Protocol §§9–10"
        repair_buffer = graph.input("repair_buffer_" + suffix, "NEBuffer 2 in the end-repair mix",
                                    MaterialKind.CONDITION, source=end_source)
        repair_nt = graph.input("repair_dntps_" + suffix, "End-repair dNTPs",
                                MaterialKind.MOLECULAR, source=end_source)
        carrier = graph.input("repair_carrier_" + suffix, "Carrier DNA in the end-repair mix",
                              MaterialKind.MOLECULAR, source=end_source)
        tail_buffer = graph.input("tail_buffer_" + suffix, "NEBuffer 2 in the separate tailing mix",
                                  MaterialKind.CONDITION, source=end_source)
        graph.declare_reviewed_scope(
            (repair_buffer.id, repair_nt.id, carrier.id, tail_buffer.id), end_source)
        graph.react("end_repair_" + suffix, "End-repair four-cutter fragments",
                    StepKind.END_REPAIR,
                    ((digested_again, InputRole.TEMPLATE),
                     (repair, InputRole.CATALYST), (repair_buffer, InputRole.CONDITION),
                     (repair_nt, InputRole.STRUCTURAL), (carrier, InputRole.STRUCTURAL)),
                    (repaired,), source=end_source)
        tailed_view = dA_tailed_scene(EndPreparedDuplex(
            core, five_prime_phosphate=None, three_prime_overhang="A"),
            label="Representative dA-tailed contact duplex")
        tailed = graph.product("da_tailed_" + suffix, "dA-tailed contact DNA in " + suffix,
                               MaterialKind.MOLECULAR, state=tailed_view)
        graph.react("da_tail_" + suffix, "Add dA to repaired contact ends",
                    StepKind.TAILING,
                    ((repaired, InputRole.TEMPLATE), (datp, InputRole.STRUCTURAL),
                     (exo_minus, InputRole.CATALYST), (tail_buffer, InputRole.CONDITION)),
                    (tailed,), source=end_source)
        tailed_wells.append(tailed)
    y_adapter = graph.input("y_adapter", "A1 barcoded SeqShort HI/LO Y adapter",
                            MaterialKind.ADAPTER, state=(Y_HI_A1, Y_LO_A1),
                            source=source + " Supplementary Data, SeqShort_BC1 HI/LO")
    y_ligase = graph.input("y_ligase", "T4 DNA ligase for Y-adaptor ligation",
                           MaterialKind.CATALYST)
    tailed_contact = Construct(tailed_wells[0].state.strands["top"].segs)
    tagged_region = bc2_contact_interval(tailed_contact.slice("locus A", "locus B"))
    tagged_contact = Scene()
    # The insert dA completes the overhang offset immediately before the LO 5′ end.
    lo_prefix = tagged_region.segments[-2].top + tagged_region.segments[-1].top
    lo_overlap = lo_prefix[1:]
    if not Y_LO_A1.startswith(lo_overlap):
        raise ValueError("The LO oligo must retain the selected BC2 end")
    lo_body = Segment("Retained LO arm", Y_LO_A1[len(lo_overlap):], "r1", inferred=True)
    tagged_contact.strand("top", [*tagged_region, lo_body],
                          label="Selected contact strand continuing into the ordered LO arm")
    complement = Scene.duplex(tagged_region.segments).strands["bottom"].segs
    tagged_contact.anneal("bottom", complement, to="top", pair=("DpnII end A'", "DpnII end A"),
                          label="Complementary contact strand; its own HI and LO arms mirror the drawn ends and are omitted")
    adapter_ligated = graph.product("adapter_ligated", "BC2-tagged contact DNA",
                                    MaterialKind.MOLECULAR, state=tagged_contact, inferred=True)
    round2_end = indexed_end_geometry(2)
    a1_y = y_adapter_geometry()
    graph.react("ligate_y_adapter", "Ligate second-round indexed Y adaptors",
                StepKind.LIGATION,
                ((tailed_wells[0], InputRole.TEMPLATE), (y_adapter, InputRole.STRUCTURAL),
                 (y_ligase, InputRole.CATALYST)), (adapter_ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed_wells[0].state, *round2_end.scenes, *a1_y.scenes,
                    contact_pairs=round2_end.contact_pairs, statement=a1_y.statement + " " + round2_end.statement +
                    " The inner BC1 contact is pre-existing; the current seal adds BC2 at an outer end."))
    other_y_adapters = graph.input("other_y_adapters", "the other 95 indexed Y duplexes",
                                   MaterialKind.ADAPTER, inferred=True,
                                   source=source + " Supplementary Data lists all 96 members")
    peer_parts = [
        Segment(seg.name, "N" * len(seg), seg.tag, placeholder=True, feature=seg.feature)
        if seg.feature else seg
        for seg in tagged_region
    ]
    peer_contact = Scene.duplex(
        peer_parts, label="INFERRED — other tagged contacts, individual BC1/BC2 assignments open",
    )
    other_ligated = graph.product("other_adapter_ligated", "other BC2-tagged contacts",
                                  MaterialKind.MOLECULAR, state=peer_contact, inferred=True)
    graph.react("ligate_other_y_adapters", "Ligate the other BC2 Y adaptors",
                StepKind.LIGATION,
                ((tailed_wells[1], InputRole.TEMPLATE),
                 (other_y_adapters, InputRole.STRUCTURAL),
                 (y_ligase, InputRole.CATALYST)), (other_ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed_wells[1].state, *round2_end.scenes,
                    contact_pairs=round2_end.contact_pairs, statement=round2_end.statement))

    pull_down_source = source + " Supplementary Protocol §§12.1–12.16"
    pool2_condition = graph.input("pool2_condition", "EB for rinsing the second-round wells",
                                  MaterialKind.CONDITION)
    pooled_columns = deepcopy(adapter_ligated.state)
    pooled_columns.strand("other tagged contacts", other_ligated.state.strands["top"].segs,
                          label="Separate contact duplexes; BC1/BC2 member assignments open")
    pooled_columns.anneal("other tagged contact complements", other_ligated.state.strands["bottom"].segs,
                         to="other tagged contacts", pair=("DpnII end A'", "DpnII end A"),
                         label="Complement of the independently indexed contact class")
    pooled2 = graph.product("pooled_round2", "Twelve separate column pools",
                            MaterialKind.MOLECULAR, state=pooled_columns)
    graph.react("pool_round2", "Combine second-round wells by column and retain the EB rinses",
                StepKind.POOL,
                ((adapter_ligated, InputRole.TEMPLATE),
                 (other_ligated, InputRole.TEMPLATE),
                 (pool2_condition, InputRole.CONDITION)), (pooled2,),
                changes_molecule=False, source=pull_down_source)
    precipitant = graph.input("column_precipitant", "Sodium acetate, GlycoBlue and isopropanol",
                              MaterialKind.CONDITION)
    pellet = graph.product("column_pellet", "DNA pellet from the representative column pool",
                           MaterialKind.MOLECULAR, state=adapter_ligated.state)
    other_pellets = graph.product("other_column_pellets", "DNA pellets from the other eleven column pools",
                                  MaterialKind.MOLECULAR, state=other_ligated.state)
    column_waste = graph.product("column_supernatants", "Removed precipitation supernatants",
                                 MaterialKind.WASTE)
    graph.react("precipitate_column_pools", "Precipitate and pellet the column pools separately",
                StepKind.CLEANUP,
                ((pooled2, InputRole.TEMPLATE), (precipitant, InputRole.CONDITION)),
                (pellet, other_pellets, column_waste), changes_molecule=False, source=pull_down_source)
    graph.discard(column_waste, "Removed while the column pellets are recovered.")
    combined = graph.product("combined_column_pellets", "Twelve DNA pellets combined in EB",
                             MaterialKind.MOLECULAR, state=pooled2.state)
    graph.react("combine_column_pellets", "Combine the resuspended pellets and tube rinses",
                StepKind.POOL,
                ((pellet, InputRole.TEMPLATE), (other_pellets, InputRole.TEMPLATE),
                 (pool2_condition, InputRole.CONDITION)),
                (combined,), changes_molecule=False, source=pull_down_source)
    pre_capture_beads = graph.input("pre_capture_ampure", "AMPure beads with PEG-8000",
                                    MaterialKind.SELECTION)
    pre_capture = graph.product("pre_capture_dna", "AMPure-recovered DNA resuspended in water",
                                MaterialKind.MOLECULAR, state=combined.state)
    pre_capture_waste = graph.product("pre_capture_waste", "Removed binding liquid and ethanol washes",
                                      MaterialKind.WASTE)
    graph.react("clean_before_capture", "Clean the combined DNA on AMPure beads",
                StepKind.CLEANUP,
                ((combined, InputRole.TEMPLATE), (pre_capture_beads, InputRole.SELECTION)),
                (pre_capture, pre_capture_waste), changes_molecule=False, source=pull_down_source)
    graph.discard(pre_capture_waste, "Removed before the streptavidin binding step.")
    beads = graph.input("streptavidin", "M-280 streptavidin beads in B&W buffer",
                        MaterialKind.SELECTION)
    bound = graph.product("capture_bead_fraction", "DNA retained on the streptavidin beads",
                          MaterialKind.MOLECULAR, state=pre_capture.state)
    rejected = graph.product("uncaptured", "Separated streptavidin binding supernatant",
                             MaterialKind.WASTE)
    graph.react("capture", "Capture biotinylated bridge junctions",
                StepKind.AFFINITY_CAPTURE,
                ((pre_capture, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (bound, rejected), source=pull_down_source)
    graph.discard(rejected, "Binding supernatant leaves the preparation.")
    wash = graph.input("capture_wash_buffer", "B&W buffer with Tween-20, followed by EB",
                       MaterialKind.CONDITION)
    captured = graph.product("captured", "Washed streptavidin beads resuspended in EB for PCR",
                             MaterialKind.MOLECULAR, state=bound.state)
    capture_waste = graph.product("capture_wash_waste", "Separated streptavidin wash liquids",
                                  MaterialKind.WASTE)
    graph.react("wash_capture", "Wash the captured DNA and resuspend the beads in EB",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (captured, capture_waste), changes_molecule=False, source=pull_down_source)
    graph.discard(capture_waste, "Removed before bead-bound DNA enters PCR.")
    graph.declare_reviewed_scope((
        "column_precipitant", "precipitate_column_pools", "combine_column_pellets",
        "pre_capture_ampure", "clean_before_capture", "capture_wash_buffer", "wash_capture",
    ), pull_down_source)

    forward = graph.input("pcr_forward", "published Illumina F PCR primer",
                          MaterialKind.OLIGO, state=Construct([Segment("Illumina F", PCR_FORWARD)]))
    reverse_prefix, barcode_token, reverse_arm = PCR_REVERSE_WRITTEN.partition("[10 bp barcode]")
    if not barcode_token:
        raise ValueError("The published Illumina R order must retain its 10-base barcode window")
    reverse_order = Construct([
        Segment("P7 sequence in Illumina R", reverse_prefix),
        Segment("10-base PCR sample barcode (member sequences not printed)", "N" * 10, placeholder=True,
                feature=feature("pcr_sample_index", "sample_index", "unknown")),
        Segment("Printed Illumina R terminal arm", reverse_arm),
    ], name="Supplementary Protocol barcoded Illumina R")
    reverse = graph.input("pcr_reverse", "Exact printed barcoded Illumina R family",
                          MaterialKind.OLIGO, state=reverse_order,
                          source=source + " Supplementary Protocol, Buffers and Materials, Primers")
    polymerase = graph.input("pcr_polymerase", "KAPA Hi-Fi library-PCR master mix",
                             MaterialKind.MOLECULAR)
    pcr_source = source + " Supplementary Protocol §§12.16 and 13.1–13.3"
    aliquots = tuple(graph.product(f"library_pcr_input_{n}", f"Bead suspension aliquot for tube {n}",
                                   MaterialKind.MOLECULAR, state=captured.state)
                     for n in (1, 2, 3))
    graph.react("allocate_bead_pcrs", "Allocate the resuspended beads among three library PCRs",
                StepKind.SPLIT, ((captured, InputRole.TEMPLATE),), aliquots,
                changes_molecule=False, source=pcr_source)
    water = graph.input("pcr_water", "Water for library PCR", MaterialKind.MOLECULAR)
    supplies = []
    for stock, kind, role, label, volume in (
        (forward, MaterialKind.OLIGO, InputRole.STRUCTURAL, "forward primer", 4),
        (reverse, MaterialKind.OLIGO, InputRole.STRUCTURAL, "barcoded reverse primer", 4),
        (polymerase, MaterialKind.CATALYST, InputRole.CATALYST, "KAPA Hi-Fi master mix", 40),
        (water, MaterialKind.CONDITION, InputRole.CONDITION, "water", 22),
    ):
        portions = tuple(graph.product(
            f"{stock.id}_{n}", f"{volume} µl {label} for tube {n}", kind, state=stock.state)
            for n in (1, 2, 3))
        step_id = f"allocate_{stock.id}"
        graph.react(step_id, f"Dispense {label} separately into three reactions", StepKind.SPLIT,
                    ((stock, InputRole.TEMPLATE),), portions,
                    changes_molecule=False, source=pcr_source)
        graph.declare_reviewed_scope((step_id,), pcr_source)
        supplies.append(tuple((portion, role) for portion in portions))
    tube_inputs = tuple(zip(*supplies))
    retained = Construct(captured.state.strands["top"].segs).slice("BC2 A1", "BC2 end B")
    final = final_library(retained)
    libraries = []
    for n, aliquot in enumerate(aliquots, start=1):
        product_id = "library" if n == 1 else f"library_{n}"
        library = graph.product(product_id, f"Two-barcode contact library from tube {n}",
                                MaterialKind.LIBRARY, state=final)
        pcr_id = "library_pcr" if n == 1 else f"library_pcr_{n}"
        graph.react(pcr_id, f"Amplify the bead suspension in tube {n}",
                    StepKind.PCR, ((aliquot, InputRole.TEMPLATE), *tube_inputs[n-1]),
                    (library,), source=pcr_source, geometry=StrandPCRGeometry(
                        aliquot.state,
                        (PCRStrandContact("top", f"pcr_forward_{n}", forward.state, 13),
                         PCRStrandContact("top", f"pcr_reverse_{n}", reverse.state,
                                          len(PCR_REVERSE_ARM))),
                        "The terminal 13 bases of printed Illumina F pair with the "
                        "double-stranded stem region of the ordered SeqShort_BC1_LO arm, and "
                        "the 23-base 3′ arm of printed Barcoded Illumina R pairs with its "
                        "single-stranded LO tail, leaving the LO 3′-terminal C unpaired. "
                        "Illumina F reaches its full Read 1 site only on the copy of the "
                        "SeqShort HI strand, which this bead-bound view does not draw.",
                        template_id=aliquot.id))
        libraries.append(library)
    pooled = graph.product("pooled_pcr_library", "Combined products from the three PCR reactions",
                           MaterialKind.LIBRARY, state=final)
    graph.react("pool_library_pcrs", "Pool the three library PCR products", StepKind.POOL,
                tuple((library, InputRole.TEMPLATE) for library in libraries), (pooled,),
                changes_molecule=False, source=pcr_source)
    graph.declare_reviewed_scope(("allocate_bead_pcrs", "pcr_water", "library_pcr_2", "library_pcr_3"), pcr_source)
    cleanup = graph.input("post_pcr_beads", "AMPure beads and binding buffer",
                          MaterialKind.SELECTION)
    initial = graph.product("initial_library_bead_fraction", "PCR pool retained on washed AMPure beads",
                            MaterialKind.MOLECULAR, state=final)
    initial_waste = graph.product("initial_library_cleanup_waste", "Initial binding supernatant and wash",
                                  MaterialKind.WASTE)
    graph.react("bind_library_pool", "Bind the pooled PCR products to AMPure beads and wash",
                StepKind.CLEANUP, ((pooled, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (initial, initial_waste), changes_molecule=False)
    graph.discard(initial_waste, "Removed while the initial bead fraction is retained.")
    cleanup_source = source + " Supplementary Protocol §§13.4–13.9"
    retained_beads = initial
    for pass_number in range(1, 5):
        key = f"library_wash_{pass_number}"
        buffer = graph.input(key + "_buffer", "Water and AMPure buffer for this resuspension",
                             MaterialKind.CONDITION, source=cleanup_source)
        ethanol = graph.input(key + "_ethanol", "80% ethanol for two washes",
                              MaterialKind.CONDITION, source=cleanup_source)
        washed = graph.product(key + "_retained", "DNA on the retained AMPure beads",
                               MaterialKind.MOLECULAR, state=retained_beads.state)
        waste = graph.product(key + "_waste", "Removed wash liquids", MaterialKind.WASTE)
        graph.react(key, f"Resuspend and wash the retained beads, pass {pass_number}",
                    StepKind.CLEANUP, ((retained_beads, InputRole.TEMPLATE),
                                       (buffer, InputRole.CONDITION), (ethanol, InputRole.CONDITION)),
                    (washed, waste), changes_molecule=False, source=cleanup_source)
        graph.discard(waste, "Removed while the bead-bound library is retained.")
        graph.declare_reviewed_scope((key, buffer.id, ethanol.id), cleanup_source)
        retained_beads = washed
    elution = graph.input("post_pcr_elution_buffer", "Elution Buffer for the final recovery",
                           MaterialKind.CONDITION, source=cleanup_source)
    cleaned = graph.product("sequencing_pool", "Purified sci-Hi-C PCR pool in EB",
                            MaterialKind.LIBRARY, state=retained_beads.state)
    residual = graph.product("post_pcr_waste", "Beads and material outside the final eluate",
                             MaterialKind.WASTE)
    graph.react("clean_library_pool", "Elute the library from the washed beads",
                StepKind.CLEANUP, ((retained_beads, InputRole.TEMPLATE), (elution, InputRole.CONDITION)),
                (cleaned, residual), changes_molecule=False, source=cleanup_source)
    graph.discard(residual, "Excluded by the final elution transfer.")
    graph.declare_reviewed_scope(("bind_library_pool", elution.id), cleanup_source)
    qc_source = source + " Supplementary Protocol §§13.9 and 14.1"
    qubit = graph.product("library_qubit", "Qubit concentration aliquot", MaterialKind.QC)
    junction_qc = graph.product("library_junction_qc", "Library aliquot for EcoRI junction validation",
                               MaterialKind.QC)
    retained = graph.product("retained_sequencing_pool", "Purified sci-Hi-C stock for sequencing",
                             MaterialKind.LIBRARY, state=cleaned.state)
    graph.react("allocate_final_qc", "Separate concentration and junction-validation samples",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (qubit, junction_qc, retained),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(qubit.id, Disposition.QC, "Used for Qubit measurement."))
    validation_source = source + " Supplementary Protocol §§14.1–14.3"
    test = graph.product("junction_digest_aliquot","Aliquot exposed to EcoRI",MaterialKind.MOLECULAR)
    control = graph.product("junction_control_aliquot","Matched aliquot without EcoRI",MaterialKind.MOLECULAR)
    graph.react("split_junction_validation","Allocate independent test and undigested control aliquots",
                StepKind.SPLIT,((junction_qc,InputRole.TEMPLATE),),(test,control),
                changes_molecule=False,source=validation_source)
    ecori = graph.input("junction_ecori","EcoRI-HF",MaterialKind.CATALYST,source=validation_source)
    digest_buffer = graph.input("junction_digest_buffer","CutSmart reaction buffer",MaterialKind.CONDITION,
                                source=validation_source)
    digested = graph.product("junction_validation_digest","EcoRI-treated analytical library",MaterialKind.QC)
    graph.react("digest_validation_junctions","Cut restored EcoRI sites in the analytical aliquot",
                StepKind.DIGESTION,((test,InputRole.TEMPLATE),(ecori,InputRole.CATALYST),
                                    (digest_buffer,InputRole.CONDITION)),(digested,),source=validation_source)
    gel = graph.input("junction_validation_gel","6% TBE-PAGE gel",MaterialKind.CONDITION,source=validation_source)
    outcome = graph.product("junction_validation_result","Treated and control library size profiles",MaterialKind.QC)
    graph.react("compare_validation_profiles","Compare the EcoRI-treated and undigested size profiles",
                StepKind.GENERIC,((digested,InputRole.TEMPLATE),(control,InputRole.TEMPLATE),
                                  (gel,InputRole.CONDITION)),(outcome,),
                changes_molecule=False,source=validation_source)
    graph.mark_terminal(Terminal(outcome.id,Disposition.QC,"Shift indicates cleavage at the restored restriction site."))
    graph.declare_reviewed_scope(("split_junction_validation",ecori.id,digest_buffer.id,
                                 "digest_validation_junctions",gel.id,"compare_validation_profiles"),
                                 validation_source)
    graph.declare_reviewed_scope(("allocate_final_qc", retained.id), qc_source)
    graph.annotate(SourceDiscrepancy(
        "four_cutter_product_a1", "Published processing-order conflict",
        (SourceClaim("Ramani et al. 2017 main text, sci-Hi-C overview (PMC5330809 text)",
                     "Pooled dual-barcoded material is captured with streptavidin beads and then "
                     "restriction-digested."),
         SourceClaim("Supplementary Methods (MOESM254) steps 8–12",
                     "MseI + HaeIII digestion, end repair and dA-tailing happen in the second-round "
                     "wells before indexed Y-adaptor ligation, pooling and biotin pull-down.")),
        "The workflow follows the detailed Supplementary Methods order.",
        "The supplement gives the operational step-by-step protocol with volumes and enzymes; "
        "the overview is a summary sentence.",
        "Whether the overview compresses or reverses the laboratory order actually used for "
        "the published libraries is not stated.",
        slot=AnnotationSlot.INTRO))
    graph.sequence(retained, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=REQUIRED_ROLES,
        read_lengths=READ_LENGTHS, limitation="The published ten-base PCR barcode has no acquired index-read recipe assigned here; the printed reverse-primer junction differs from the canonical Read-2 arm shown."))
    graph.declare_reviewed_scope((
        "nuclei", "dpnii", "digest", "first_plate", "partition_round1",
        "bridge_adapter", "bridge_ligase", "ligate_bridge", "other_bridges",
        "ligate_other_bridges", "pool_condition",
        "pool_round1", "pnk", "phosphorylate", "contact_ligase", "proximity_ligation", "second_plate",
        "partition_round2", "y_adapter", "y_ligase", "ligate_y_adapter",
        "other_y_adapters", "ligate_other_y_adapters",
        "pool2_condition", "pool_round2", "streptavidin", "capture",
        "crosslink_reversal", "ampure", "msei", "haeiii", "end_repair_klenow",
        "datp", "tailing_klenow_exo_minus",
        *(name + suffix for suffix in ("a1", "other") for name in (
            "reverse_crosslink_", "ampure_cleanup_", "four_cutter_digest_",
            "end_repair_", "da_tail_")),
        "pcr_forward",
        "pcr_reverse", "pcr_polymerase", "library_pcr", "library",
        "pool_library_pcrs", "post_pcr_beads", "clean_library_pool",
        "sequencing_pool",
    ), source)
    return graph.require_publishable()
