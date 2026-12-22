from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Row, Scene, Segment, feature
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
import seqprimers as sp
from sprite import CompositeIdentifier, ligation_round_rows
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from illumina import NEBNEXT_UNIVERSAL_PRIMER, P7, TRUSEQ_READ2
from chemdraw import revcomp
from protocol_graph import (DepositedReadLayout, Disposition, Terminal, DetailView, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)
from interaction_capture import FixedMolecularComplex

def tag(name: str, part: int, *, group: str, role: str):
    # The biological identifier role/order is known; physical tag lengths and
    # junctions are not assembled from the scSPRITE ordering oligos here.
    return Segment(name, "[" + name + "]", "cbc", placeholder=True,
        feature=feature(name.lower().replace(" ", "_"), role, "combinatorial",
                        group=group, part=f"round {part}",
                        whitelist="source-linked 96-well SPRITE/scSPRITE tag families"))


def single_cell_barcode() -> tuple[list[Segment], tuple[CompositeIdentifier, ...]]:
    names = ("DPM tag", "Odd cell tag", "Even cell tag", "Odd spatial tag",
             "Even spatial tag", "Y-even terminal tag")
    parts=[]
    for i,name in enumerate(names,1):
        role="cell_barcode" if i <= 3 else "inline_barcode"
        group="cell_id" if i <= 3 else "spatial_extension"
        parts.append(tag(name,i,group=group,role=role))
    ids=(CompositeIdentifier("cell_id","cell",tuple(x.name for x in parts[:3])),
         CompositeIdentifier("spatial_cluster","spatial complex",tuple(x.name for x in parts)))
    return parts,ids


TITLE="scSPRITE — cell and spatial-complex barcoding"
NOTES="01_scsprite.html"
SOURCE='Defining source (published version): Arrastia et al., <a href="https://doi.org/10.1038/s41587-021-00998-1"><i>Nature Biotechnology</i> (2022)</a>, Methods; the catalogue directory is named for the superseded <a href="https://doi.org/10.1101/2020.08.11.242081">bioRxiv preprint (2020)</a>.'
SUMMARY="Three split-pool ligations barcode intact nuclei; after selecting individual nuclei and fragmenting chromatin, three more rounds extend the same molecules with a spatial-cluster barcode."
CAVEAT="The first three tag parts identify the cell and participate again in the full six-part spatial-cluster identifier. The original SPRITE Supplementary Table S5 prints the DPM, Odd, Even and Terminal oligo families; the scSPRITE authors' read parser lists all 96 Y barcode strings, which match the older Terminal Bottom barcodes. The first five joins show source-qualified local end windows. The DPM-to-Odd window preserves the spacer-blocked opposing strand. The inherited SPRITE guide §3.1 calls the genomic dA overhang 5′ in prose, while its diagram places the matching DPM dT at 3′. For scSPRITE, the published dA-tailing reaction supports the inferred 3′ genomic dA shown here. The companion view checks one historical SPRITE primer contact on the DPM reference. The complete scSPRITE Y-even ligation oligo and study PCR primer pair remain unassigned. The open endpoint shows a source-qualified P7-side interval and candidate Read 2 entry. The distal end is an inferred standard P5 plus Read 1 arm copy (NEBNext universal primer order); the study's primer orders, complete tag spans and exact barcode-cycle coordinates remain open. Source-scope discrepancy: the author pipeline's embedded tag_layout.png shows a five-part DPM–Odd–Even–Odd–Y chain, whereas the published Methods specify six scSPRITE parts. This model follows the scSPRITE Methods; the embedded image's experimental scope remains unassigned."
PCR_PRIMER_EXCEPTIONS = {
    "library_pcr": (
        "Published Methods, Library preparation, and matched GEO sample GSM4669508 "
        "identify Illumina-standard indexed PCR primers. The GEO record describes "
        "different Illumina primer groups before computational pooling. The original "
        "SPRITE primer contact is a comparator; the actual scSPRITE pair is open."
    )
}

TAGS,IDENTIFIERS=single_cell_barcode()
# This is a logical identifier model, not a reconstructed physical library.
# Do not acquire a TruSeq shell or exact cycle spans from a family helper.
FINAL_LIBRARY=Construct([Segment("genomic payload", "[genomic DNA]", placeholder=True),
                         *TAGS], name="scSPRITE payload and logical identifier order")
SEQ_PRIMERS=()
PARSER_PREFIX="TCATGTCTTCCGATCT"
for x in IDENTIFIERS: x.bind(FINAL_LIBRARY)
FINAL_CAPTION="Logical identifier order DPM–Odd–Even–Odd–Even–Y-even: first three parts identify the nucleus and all six identify a spatial cluster. The panel does not specify physical adapter placement, tag lengths or sequencing-primer sites."
SEQUENCING_INTRO="The published article specifies at least 120 bases in Read 1 and 95 in Read 2. Read 1 supplies DPM and genomic information; Read 2 supplies the remaining tag information. Biological identifier order is distinct from parser matching order."
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE=("Matched archived pairs support a P7-side interval and a candidate Read 2 "
                        "contact. The distal end is drawn as an inferred standard indexed-Illumina "
                        "forward-primer copy (P5 plus TruSeq Read 1 arm, NEBNext universal primer order), "
                        "supported by six read-through pairs that join a P5 complement to the reciprocal Read 1 arm. "
                        "The study's own PCR primer orders and any index on the P5 side remain unpublished.")
READ_MINIMUMS={"Read 1":120,"Read 2":95}
ARCHIVE_RUN = "SRR12212044"
ARCHIVE_SAMPLE = "GSM4669508"
ARCHIVE_READ_BASES = 150
ARCHIVE_RUN_XML = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra"
                   "&id=SRR12212044&rettype=full&retmode=xml")
READ_SPECS=(sp.read_spec("Read 1", f"at least {READ_MINIMUMS['Read 1']}",
                         "DPM at the beginning and genomic information; exact modeled spans unresolved",
                         "extract_then_include"),
            sp.read_spec("Read 2", f"at least {READ_MINIMUMS['Read 2']}",
                         "remaining barcode information; exact physical cycle spans unresolved",
                         "extract"))
SHOW_READ_CONTENT=False
COMPLEX=FixedMolecularComplex(("cell-barcoded DNA fragment A","cell-barcoded DNA fragment B","associated RNA/protein"),"formaldehyde",label="spatial complex")

def sections(): return [
 ("Crosslink, isolate nuclei, HpyCH4V-digest and dA-tail",[Row(chunks=[("intact nucleus: blunt HpyCH4V fragments, dA-tailed, remain compartmentalized",None,False)])],"Keeping nuclei intact makes the first barcode rounds cell-specific."),
 ("Add three in-nucleus split-pool tags",ligation_round_rows(TAGS[:3]),"DPM, Odd and Even across three 96-well rounds form the cell barcode."),
 ("Select nuclei, lyse and immobilize spatial complexes",COMPLEX.complex().rows(),"The members drawn separately share the first three-part cell barcode and remain together as one bead-bound complex. About 1,500 filtered nuclei were taken forward."),
 ("Extend each complex with three spatial tags",ligation_round_rows(TAGS[3:]),"Odd, Even and Y-even tags distinguish complexes while retaining the first three-part cell identity."),
 ("Reverse crosslinks and PCR-complete the library",[Row(chunks=[("genomic payload + identifier: DPM → Odd → Even → Odd → Even → Y-even",None,False)])],"Only reads with the complete six-tag order are usable for cell and cluster assignment."),
]

PUBLISHED="Arrastia et al., Nature Biotechnology 40:64–73 (2022), doi:10.1038/s41587-021-00998-1 (PMC11588347 author manuscript), Methods"

# Quoted terminal substrings from original SPRITE Table S5, representative well 1.
_HPY_LEFT = "CA"
_HPY_RIGHT = "TG"
_DPM_GENOMIC = "T"  # DPM6bot1 3′ end (Table S5 plus 2018 guide §3.1)
_DPM_OUT = "TGACTTG"  # DPM6bot1 5′ tip
_ODD_IN, _ODD_OUT = "CAAGTCA", "GACAACT"  # Odd2Top1 / Odd2Bo1 5′ tips
_EVEN_IN, _EVEN_OUT = "AGTTGTC", "TGACTTG"  # Even2Top1 / Even2Bo1 5′ tips
_END_SOURCE = ("Arrastia et al. Methods cite the original SPRITE tags. Ligating ends "
               "use representative Table S5 ordering oligos and the 2018 SPRITE guide §3.1–3.2.")


_DPM_TOP_A1 = "AAACACCCAAGATCGGAAGAGCGTCGTGTA"
_INHERITED_BOTTOM = {
    "DPM": "TGACTTGTCATGTCTTCCGATCTTGGGTGTTTT",  # DPM6bot1
    "Odd": "GACAACTCTTCGTGGAATCTAGCT",  # Odd2Bo1
    "Even": "TGACTTGGATACTGCGGCTGACGT",  # Even2Bo1
}


def _retained_tag_interval(rounds, genomic_interval, terminal_region=None):
    """Selected strand through the reviewed tag intervals, distal end first."""
    ordered_tags = [
        Segment(f"{label} bottom interval", _INHERITED_BOTTOM[family], inferred=True)
        for label, family in reversed(rounds)
    ]
    distal = [terminal_region] if terminal_region is not None else []
    cut_flank = Segment("Inherited 5′ HpyCH4V cut flank", _HPY_LEFT, inferred=True)
    view = Scene()
    view.strand("retained strand", [*distal, *ordered_tags, cut_flank, genomic_interval],
                label="INFERRED — representative tag-bearing strand interval",
                mod5="P" if terminal_region is None else "", mod3="…")
    for left, right in zip(ordered_tags, ordered_tags[1:]):
        view.junction("retained strand", left.name, right.name, "Sealed tag-strand junction")
    view.junction("retained strand", ordered_tags[-1].name, cut_flank.name,
                  "DPM 3′OH to genomic 5′ phosphate")
    if terminal_region is not None:
        view.note("retained strand", "The physical Y-even strand and its junction remain open.")
    return view



def predecessor_forward_contact():
    """Check the old guide's forward primer against the inherited DPM window."""
    strand = Construct([
        Segment("Genomic side", "[genomic side]", placeholder=True, inferred=True),
        Segment("DPM Plate 6 A1 top", _DPM_TOP_A1),
    ], name="Conditional DPM Plate 6 A1 genomic strand")
    primer = Construct([Segment("SPRITE 2P universal", NEBNEXT_UNIVERSAL_PRIMER)],
                       name="2018 SPRITE 2P universal reference primer")
    return PrimerExtension(
        strand, primer, 21,
        "Original SPRITE guide §3.4 identifies the DPM contact. The local 21-base match "
        "is shown on a strand drawn with the Table S5 3′ spacer and a genomic side. "
        "The scSPRITE PCR orderings and occupied contacts remain unresolved.",
        template_mod3="C3 spacer")



def local_tag_join(recipient, adapter, recipient_tip, adapter_tip, *, dpm_to_odd=False,
                   polarity="5-prime"):
    recipient_body = Segment(recipient, f"[{recipient}]", placeholder=True)
    adapter_body = Segment(adapter, f"[{adapter}]", placeholder=True)
    incoming = Segment(adapter + " overhang", adapter_tip)
    outgoing = Segment(recipient + " overhang", recipient_tip, inferred=polarity == "3-prime")
    ready = Scene()
    if polarity == "3-prime":
        ready.strand("incoming", [adapter_body, incoming], label=adapter + " 3′ tip")
        ready.anneal("recipient", [recipient_body, outgoing], to="incoming",
                     pair=(outgoing.name, incoming.name), label=recipient + " 3′ tip")
    else:
        ready.strand("incoming", [incoming, adapter_body], label=adapter + " 5′P tip", mod5="phosphate")
        ready.anneal("recipient", [outgoing, recipient_body], to="incoming",
                     pair=(outgoing.name, incoming.name), label=recipient + " 5′P tip",
                     mod5="phosphate")
    donor_end = ready.ligation_end("incoming", incoming.name, kind="cohesive",
                                   polarity=polarity, text=adapter + " ligating overhang")
    recipient_end = ready.ligation_end("recipient", outgoing.name, kind="cohesive",
                                       polarity=polarity, owner="substrate",
                                       text=recipient + " matching overhang")
    product = Scene()
    if polarity == "3-prime":
        parts = [recipient_body, outgoing, adapter_body]
        junction = (outgoing.name, adapter_body.name)
        label = "Genomic 3′ dA to DPM 5′P"
    elif dpm_to_odd:
        parts = [adapter_body, outgoing, recipient_body]
        junction = (adapter_body.name, outgoing.name)
        label = "Odd 3′OH to DPM 5′P; opposing DPM strand has a 3′ spacer"
    else:
        parts = [recipient_body, incoming, adapter_body]
        junction = (recipient_body.name, incoming.name)
        label = recipient + " 3′OH to " + adapter + " 5′P"
    product.strand("joined", parts, label="Selected continuous product strand")
    product.junction("joined", *junction, text=label)
    return ready, product, (donor_end, recipient_end)



def protocol_graph():
 source=PUBLISHED
 graph=ProtocolGraph("scSPRITE",authority=source)
 cells=graph.input("cells","trypsinized mESC single-cell suspension",
                   MaterialKind.BIOLOGICAL,primary=True)
 dsg=graph.input("dsg","2 mM DSG in PBS, 45 min RT, then glycine quench",MaterialKind.CONDITION)
 formaldehyde=graph.input("formaldehyde","1% formaldehyde in PBS, 10 min RT, then glycine quench",
                          MaterialKind.CONDITION)
 crosslinked=graph.product("crosslinked_cells","DSG/formaldehyde-crosslinked cells",MaterialKind.BIOLOGICAL)
 graph.react("crosslink","Dual-crosslink cells with DSG then formaldehyde",StepKind.CROSS_LINKING,
             ((cells,InputRole.TEMPLATE),(dsg,InputRole.CONDITION),(formaldehyde,InputRole.CONDITION)),
             (crosslinked,))
 nuclear=graph.input("nuclei_isolation","lysis buffers #1 and #2, 1.2× CutSmart, 0.3% SDS 37 °C 60 min, "
                     "Triton X-100 quench 37 °C 60 min",MaterialKind.CONDITION)
 nuclei=graph.product("nuclei","isolated permeabilized crosslinked nuclei",MaterialKind.BIOLOGICAL)
 graph.react("isolate_nuclei","Lyse cells and isolate permeabilized nuclei",StepKind.PERMEABILIZATION,
             ((crosslinked,InputRole.TEMPLATE),(nuclear,InputRole.CONDITION)),(nuclei,))
 hpy=graph.input("hpych4v","HpyCH4V (NEB R0620L), in nuclei 4 h 37 °C",MaterialKind.CATALYST)
 insert = Segment("Unassigned chromatin duplex interval", "XXXXXXXX", placeholder=True)
 restriction_fragment = Construct([
     Segment("5′ HpyCH4V cut flank", _HPY_LEFT, inferred=True), insert,
     Segment("3′ HpyCH4V cut flank", _HPY_RIGHT, inferred=True),
 ])
 blunt = blunt_duplex_scene(restriction_fragment, label="Representative blunt HpyCH4V fragment",
                            five_prime_phosphates=(True, True))
 digested = graph.product("digested_nuclei", "Nuclei containing blunt HpyCH4V fragments",
                          MaterialKind.BIOLOGICAL, state=blunt)
 graph.react("digest", "Digest chromatin in nuclei with blunt-cutting HpyCH4V", StepKind.DIGESTION,
             ((nuclei, InputRole.TEMPLATE), (hpy, InputRole.CATALYST)), (digested,))
 wash_buffer = graph.input("tailing_wash_buffer", "PBS with EDTA, EGTA and Triton X-100",
                           MaterialKind.CONDITION)
 washed = graph.product("washed_digest", "Washed nuclei after HpyCH4V digestion",
                        MaterialKind.BIOLOGICAL, state=blunt)
 discarded = graph.product("digest_wash_waste", "Removed digest supernatant and washes", MaterialKind.WASTE)
 graph.react("wash_digest", "Pellet the digested nuclei and wash three times", StepKind.CLEANUP,
             ((digested, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)), (washed, discarded))
 graph.discard(discarded, "Separated supernatant and wash solutions.")
 selected = graph.product("tailing_input", "Counted aliquot of 500,000 washed nuclei",
                          MaterialKind.BIOLOGICAL, state=blunt)
 remainder = graph.product("tailing_remainder", "Remaining washed nuclear preparation",
                           MaterialKind.BIOLOGICAL, state=blunt)
 graph.react("allocate_tailing", "Allocate counted nuclei to A-tailing", StepKind.SPLIT,
             ((washed, InputRole.TEMPLATE),), (selected, remainder), changes_molecule=False)
 graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                              "Material outside the selected A-tailing aliquot."))
 tailing = graph.input("tailing_polymerase", "NEBNext dA-Tailing Module (E6053L) Klenow fragment",
                       MaterialKind.CATALYST)
 tail_buffer = graph.input("tailing_buffer", "Module tailing buffer, 37 °C for 90 min", MaterialKind.CONDITION)
 tailed_view = dA_tailed_scene(dA_tail_only(
     restriction_fragment, top_five_prime_phosphate=True, bottom_five_prime_phosphate=True, inferred=True,
 ), label="Representative HpyCH4V fragment after 3′ dA tailing")
 tailed = graph.product("tailed_nuclei", "Nuclei containing dA-tailed genomic fragments",
                        MaterialKind.BIOLOGICAL, state=tailed_view)
 graph.react("da_tail", "dA-tail the blunt fragments in nuclei", StepKind.TAILING,
             ((selected, InputRole.TEMPLATE), (tailing, InputRole.CATALYST),
              (tail_buffer, InputRole.CONDITION)), (tailed,))
 stop = graph.input("tailing_stop", "PBS with 50 mM EDTA, 50 mM EGTA and Triton X-100",
                    MaterialKind.CONDITION)
 stopped = graph.product("tailing_stopped", "Nuclei after stopping the tailing reaction",
                         MaterialKind.BIOLOGICAL, state=tailed_view)
 graph.react("stop_tailing", "Quench the A-tailing reaction", StepKind.QUENCHING,
             ((tailed, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped,))
 ready = graph.product("washed_tailed_nuclei", "Washed nuclei for barcoding",
                       MaterialKind.BIOLOGICAL, state=tailed_view)
 post_wash = graph.product("tail_wash_waste", "Removed tailing supernatant and washes", MaterialKind.WASTE)
 graph.react("wash_tailed", "Pellet, wash twice and resuspend A-tailed nuclei", StepKind.CLEANUP,
             ((stopped, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)), (ready, post_wash))
 graph.discard(post_wash, "Separated tailing supernatant and wash fractions.")
 genomic_dpm, genomic_dpm_product, genomic_dpm_pair = local_tag_join("genomic flank", "DPM", "A", _DPM_GENOMIC,
                                                    polarity="3-prime")
 dpm_odd, dpm_odd_product, dpm_odd_pair = local_tag_join("DPM", "Odd", _DPM_OUT, _ODD_IN, dpm_to_odd=True)
 odd_even, odd_even_product, odd_even_pair = local_tag_join("Odd", "Even", _ODD_OUT, _EVEN_IN)
 cell_tags=graph.input("cell_tags","DPM, Odd and Even tag plates (2.4 µl of 45 µM per well; tags of the original SPRITE paper)",
                       MaterialKind.ADAPTER)
 ligase=graph.input("ligase","Instant Sticky-end Ligase Master Mix + Quick Ligase Buffer + 1,2-propanediol, 20 °C",
                    MaterialKind.CATALYST)
 cell_rounds = (("DPM cell", "DPM"), ("Odd cell", "Odd"), ("Even cell", "Even"))
 cell_view = _retained_tag_interval(cell_rounds, insert)
 cell_barcoded=graph.product("cell_barcoded_nuclei","nuclei carrying three-part cell barcodes",
                             MaterialKind.BIOLOGICAL, state=cell_view, inferred=True)
 graph.react("cell_tag_ligation","Three in-nucleus split-pool ligations add the cell barcode",
             StepKind.LIGATION,
             ((ready,InputRole.TEMPLATE),(cell_tags,InputRole.STRUCTURAL),
              (ligase,InputRole.CATALYST),(graph.input("cell_tag_ligation_program","3 h per round; EDTA/EGTA stop, pool and wash between rounds",MaterialKind.CONDITION),InputRole.CONDITION)),(cell_barcoded,),
             geometry=AdapterLigationGeometry.known("cohesive", genomic_dpm, dpm_odd, odd_even,
                                                     contact_pairs=(genomic_dpm_pair, dpm_odd_pair, odd_even_pair),
                                                     statement=_END_SOURCE + " INFERRED — the genomic dA tip is shown at 3′ from the published dA-tailing reaction."))
 graph.annotate(DetailView(cell_barcoded.id, "Selected local strand junctions in the cell barcode",
                           "INFERRED — sequence windows follow their checked end overlaps; the original spacer blocks the opposing DPM–Odd bond.",
                           state=[*genomic_dpm_product.rows(), Row(), *dpm_odd_product.rows(),
                                  Row(), *odd_even_product.rows()]))
 mesh=graph.input("mesh_filter","10 µm pluriStrainer mesh",MaterialKind.SELECTION)
 filtered=graph.product("filtered_nuclei","filtered single nuclei",MaterialKind.BIOLOGICAL,
                        state=cell_view, inferred=True)
 clumps=graph.product("nucleus_clumps","nucleus aggregates retained by the mesh",MaterialKind.WASTE)
 graph.react("filter_nuclei","Filter nuclei through a 10 µm mesh to remove aggregates",StepKind.SELECTION,
             ((cell_barcoded,InputRole.TEMPLATE),(mesh,InputRole.SELECTION)),(filtered,clumps),
             changes_molecule=False)
 graph.discard(clumps,"retained on the mesh filter")
 selection=graph.input("nucleus_selection","count and withdraw 1,500 nuclei after lysis buffer #3 washes",
                       MaterialKind.SELECTION)
 selected=graph.product("selected_nuclei","1,500 selected cell-barcoded nuclei",MaterialKind.BIOLOGICAL,
                        state=cell_view, inferred=True)
 excluded=graph.product("excluded_nuclei","nuclei not withdrawn for the spatial branch",
                        MaterialKind.WASTE)
 graph.react("select_nuclei","Withdraw 1,500 nuclei for spatial-complex indexing",StepKind.SAMPLING,
             ((filtered,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),
             (selected,excluded),changes_molecule=False)
 graph.discard(excluded,"nuclei outside the withdrawn 1,500 are not carried into the library")
 recovered_insert = Segment("Retained genomic interval after sonication", "XXXXXXXX", placeholder=True)
 recovered_cell_view = _retained_tag_interval(cell_rounds, recovered_insert)
 sonication=graph.input("sonication","Covaris M220, 15 µl lysis buffer #3, 2 min (30 W, duty 3.3, 6 °C)",
                        MaterialKind.CONDITION)
 complexes=graph.product("spatial_complexes","released crosslinked chromatin complexes",
                         MaterialKind.MOLECULAR,state=recovered_cell_view, inferred=True)
 graph.react("sonicate","Sonicate all selected nuclei to release chromatin complexes",StepKind.FRAGMENTATION,
             ((selected,InputRole.TEMPLATE),(sonication,InputRole.CONDITION)),(complexes,))
 bead_source = PUBLISHED + ", N-hydroxysuccinimide beads coupling."
 stock_beads = graph.input("beads", "NHS-activated magnetic bead stock", MaterialKind.MOLECULAR)
 bead_prepare = graph.input("bead_prepare_conditions", "Cold HCl and PBS washes; resuspend in PBS/SDS",
                            MaterialKind.CONDITION)
 activated_beads = graph.product("prepared_nhs_beads", "Magnetically recovered NHS beads in PBS/SDS",
                                 MaterialKind.SELECTION)
 bead_prepare_waste = graph.product("bead_prepare_waste", "Removed bead storage liquid and washes",
                                     MaterialKind.WASTE)
 graph.react("prepare_nhs_beads", "Wash NHS beads with HCl and PBS, then resuspend in PBS/SDS",
             StepKind.CLEANUP, ((stock_beads, InputRole.TEMPLATE), (bead_prepare, InputRole.CONDITION)),
             (activated_beads, bead_prepare_waste), source=bead_source)
 graph.discard(bead_prepare_waste, "Removed while the beads are held on the magnet.")
 coupling = graph.input("nhs_coupling_conditions", "PBS/SDS; overnight at 4 °C with mixing",
                         MaterialKind.CONDITION)
 coupled_mix = graph.product("coupled_nhs_mix", "Bead-coupled complexes and coupling liquid",
                              MaterialKind.MOLECULAR, state=recovered_cell_view, inferred=True)
 graph.react("immobilize", "Covalently couple spatial complexes to the prepared NHS beads",
             StepKind.CHEMICAL_CONVERSION,
             ((complexes, InputRole.TEMPLATE), (activated_beads, InputRole.SELECTION),
              (coupling, InputRole.CONDITION)), (coupled_mix,), source=bead_source)
 coupled = graph.product("coupled_nhs_beads", "Bead-associated complexes after flow-through removal",
                          MaterialKind.MOLECULAR, state=recovered_cell_view, inferred=True)
 uncaptured = graph.product("uncaptured_complexes", "Separated coupling flow-through",
                             MaterialKind.WASTE)
 graph.react("remove_coupling_flow", "Remove the coupling flow-through on the magnet",
             StepKind.CLEANUP, ((coupled_mix, InputRole.TEMPLATE),), (coupled, uncaptured),
             source=bead_source)
 graph.discard(uncaptured, "Separated coupling liquid; exact molecular recovery is unassigned.")
 quench = graph.input("nhs_quench_conditions", "Tris-HCl with EDTA, EGTA and Triton X-100",
                       MaterialKind.CONDITION)
 quenched = graph.product("quenched_nhs_beads", "Coupled complexes with residual NHS groups quenched",
                           MaterialKind.MOLECULAR, state=recovered_cell_view, inferred=True)
 graph.react("quench_nhs", "Quench the remaining NHS groups with Tris", StepKind.QUENCHING,
             ((coupled, InputRole.TEMPLATE), (quench, InputRole.CONDITION)), (quenched,),
             source=bead_source)
 wash = graph.input("nhs_wash_conditions", "Cold RLT2+ and M2 buffers; final M2 and water suspension",
                     MaterialKind.CONDITION)
 immobilized = graph.product("immobilized_complexes", "Washed bead-coupled spatial complexes in M2",
                              MaterialKind.MOLECULAR, state=recovered_cell_view, inferred=True)
 wash_waste = graph.product("nhs_wash_waste", "Separated quench liquid and subsequent bead washes",
                             MaterialKind.WASTE)
 graph.react("wash_nhs_complexes", "Wash the quenched beads twice in RLT2+ and three times in M2",
             StepKind.CLEANUP, ((quenched, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
             (immobilized, wash_waste), source=bead_source)
 graph.discard(wash_waste, "Separated wash liquids before spatial barcoding.")
 even_odd, even_odd_product, even_odd_pair = local_tag_join("Even", "Odd", _EVEN_OUT, _ODD_IN)
 spatial_source = PUBLISHED + ", Spatial barcoding, PMC11588347 lines 181–185"
 current = immobilized
 retained_rounds = list(cell_rounds)
 for slug, label, contact, contact_pair in (
     ("odd", "Odd", even_odd, even_odd_pair),
     ("even", "Even", odd_even, odd_even_pair),
 ):
  incoming = contact.strands["incoming"]
  stock_view = Scene()
  stock_view.strand("incoming", list(incoming.segs), mod5=incoming.mod5,
                    label=f"Selected {label} plate member; full barcode unassigned")
  stock = graph.input(f"spatial_{slug}_plate", f"Separate {label} spatial-tag plate",
                      MaterialKind.ADAPTER, state=stock_view, source=spatial_source)
  aliquot = graph.input(f"spatial_{slug}_ligase", f"Ligation mix dispensed for the {label} round",
                        MaterialKind.CATALYST, source=spatial_source)
  retained_rounds.append((label + " spatial", label))
  retained_view = _retained_tag_interval(retained_rounds, recovered_insert)
  joined = graph.product(f"spatial_{slug}_tagged", f"Bead complexes after spatial {label} ligation",
                         MaterialKind.MOLECULAR, state=retained_view, inferred=True)
  ligation_id = f"ligate_spatial_{slug}"
  graph.react(ligation_id, f"Split and ligate the on-bead spatial {label} tags",
              StepKind.LIGATION,
              ((current,InputRole.TEMPLATE),(stock,InputRole.STRUCTURAL),(aliquot,InputRole.CATALYST)),
              (joined,), geometry=AdapterLigationGeometry.known(
                  "cohesive", current.state, stock.state, contact, contact_pairs=(contact_pair,),
                  statement=_END_SOURCE),
              source=spatial_source)
  rinse = graph.input(f"spatial_{slug}_workup", "RLT2+ stop/rinse followed by M2 washes",
                      MaterialKind.CONDITION, source=spatial_source)
  kept = graph.product(f"spatial_{slug}_washed", f"Recombined and washed complexes after {label} ligation",
                       MaterialKind.MOLECULAR, state=joined.state, inferred=True)
  liquor = graph.product(f"spatial_{slug}_wash", "Magnetically separated wash liquid", MaterialKind.WASTE)
  cleanup_id = f"cleanup_spatial_{slug}"
  graph.react(cleanup_id, f"Stop, pool and wash the {label} ligation before the next plate",
              StepKind.CLEANUP, ((joined,InputRole.TEMPLATE),(rinse,InputRole.CONDITION)),
              (kept, liquor), source=spatial_source, changes_molecule=False)
  graph.discard(liquor, "Separated from the retained bead complexes.")
  current = kept
 internal_tagged = current
 graph.annotate(DetailView(internal_tagged.id, "Selected local junctions for the two internal spatial tags",
                           "INFERRED — these strand windows follow the checked conserved overlaps.",
                           state=[*even_odd_product.rows(), Row(), *odd_even_product.rows()]))
 terminal_tag_view=Scene()
 y_region = Segment("Y-even tag", "[Y-even strand and junction unresolved]", placeholder=True)
 terminal_tag_view.strand("Y-even stock", [y_region],
                          label="Printed Y barcode identities do not assign a physical stock strand")
 terminal_tag_view.note("Y-even stock",
                        "The productive 3′ acceptor side faces the terminal Even 5′ phosphate. "
                        "The exact terminal bases, hydroxyl preparation and pairing remain open.")
 terminal_tag=graph.input("y_even_tag","Y-even terminal tag plate (2.4 µl of 4.5 µM per well)",
                          MaterialKind.ADAPTER,state=terminal_tag_view,source=spatial_source)
 six_tag_view = _retained_tag_interval(retained_rounds, recovered_insert, y_region)
 six_tagged=graph.product("six_tagged_complexes","six-part cell and spatial tagged complexes",
                          MaterialKind.MOLECULAR,state=six_tag_view,inferred=True)
 terminal_ligase=graph.input("terminal_ligation_mix", "Independently dispensed ligation mix for the Y-even plate",
                             MaterialKind.CATALYST,source=spatial_source)
 graph.react("terminal_tag_ligation","Add Y-even in the final on-bead split-pool ligation (60 min)",
             StepKind.LIGATION,
             ((internal_tagged,InputRole.TEMPLATE),(terminal_tag,InputRole.STRUCTURAL),
              (terminal_ligase,InputRole.CATALYST)),(six_tagged,),
             geometry=AdapterLigationGeometry.unavailable(
                 "Table S5 and SPRITE guide §3.2 identify the outgoing 5′-phosphorylated "
                 "tip of the representative Even tag. The Y-even ordering strands "
                 "and sealed junction remain open.", internal_tagged.state, terminal_tag.state),
             source=spatial_source)
 final_wash = graph.input("final_tag_workup", "RLT2+ stop and rinse, M2 washes and MyK resuspension",
                         MaterialKind.CONDITION)
 washed_six_tagged = graph.product("washed_six_tagged", "Washed six-tag complexes on beads in MyK",
                                   MaterialKind.MOLECULAR, state=six_tag_view)
 tag_waste = graph.product("final_tag_waste", "Magnetically separated final wash liquids",
                          MaterialKind.WASTE)
 graph.react("final_tag_cleanup", "Stop, pool and wash the final ligation, then resuspend beads in MyK",
             StepKind.CLEANUP,
             ((six_tagged, InputRole.TEMPLATE), (final_wash, InputRole.CONDITION)),
             (washed_six_tagged, tag_waste), source=PUBLISHED + ", Spatial barcoding.")
 graph.discard(tag_waste, "Removed while the tagged complexes remain on beads.")
 recovery_source = PUBLISHED + ", Library preparation."
 reversal_input = graph.product("selected_reversal_tube", "Representative tube from the ten-tube bead allocation",
                                MaterialKind.MOLECULAR, state=washed_six_tagged.state)
 peers = graph.product("other_reversal_tubes", "Nine parallel bead tubes",
                       MaterialKind.MOLECULAR, state=washed_six_tagged.state)
 graph.react("allocate_reversal_tubes", "Split the beads across ten reversal tubes",
             StepKind.SPLIT, ((washed_six_tagged, InputRole.TEMPLATE),), (reversal_input, peers),
             changes_molecule=False, source=recovery_source)
 reversal = graph.input("crosslink_reversal", "Proteinase K for crosslink reversal",
                        MaterialKind.CATALYST, source=recovery_source)
 reversal_conditions = graph.input("crosslink_reversal_conditions",
                                   "MyK buffer, 60 °C overnight with shaking",
                                   MaterialKind.CONDITION, source=recovery_source)
 released = graph.product("released_tagged_dna", "Released six-tag DNA in reversal liquid with the beads",
                          MaterialKind.MOLECULAR, state=reversal_input.state)
 graph.react("reverse_crosslinks", "Reverse crosslinks and release tagged DNA",
             StepKind.DEPROTEINIZATION,
             ((reversal_input,InputRole.TEMPLATE),(reversal,InputRole.CATALYST),
              (reversal_conditions,InputRole.CONDITION)),(released,),source=recovery_source)
 peer_released = graph.product("released_peer_tubes", "Nine bead tubes after independent crosslink reversal",
                              MaterialKind.MOLECULAR, state=peers.state)
 graph.react("reverse_peer_crosslinks", "Reverse crosslinks independently in the nine parallel tubes",
             StepKind.DEPROTEINIZATION,
             ((peers,InputRole.TEMPLATE),(reversal,InputRole.CATALYST),
              (reversal_conditions,InputRole.CONDITION)),(peer_released,), source=recovery_source)
 graph.mark_terminal(Terminal(peer_released.id, Disposition.UNRESOLVED,
                             "Methods report separate rinses, columns and PCRs for these tubes. "
                             "The representative downstream path shows one tube. Sequencing pool composition is unassigned."))
 aqueous = graph.product("reversal_liquid", "DNA-bearing reversal liquid from one representative tube",
                         MaterialKind.MOLECULAR, state=released.state)
 bead_residue = graph.product("reversal_beads", "Beads retained for the water rinse",
                              MaterialKind.MOLECULAR)
 graph.react("collect_reversal_liquid", "Transfer the reversal liquid from magnet-held beads",
             StepKind.SPLIT, ((released, InputRole.TEMPLATE),), (aqueous, bead_residue),
             source=recovery_source, changes_molecule=False)
 rinse = graph.input("reversal_rinse_water", "Water rinse of the same bead tube",
                     MaterialKind.CONDITION, source=recovery_source)
 rinse_liquid = graph.product("reversal_rinse", "DNA-bearing bead rinse from the same tube",
                               MaterialKind.MOLECULAR, state=released.state)
 spent_beads = graph.product("spent_reversal_beads", "Beads remaining after the rinse",
                             MaterialKind.WASTE)
 graph.react("recover_bead_rinse", "Rinse the original beads and collect the rinse liquid",
             StepKind.CLEANUP,
             ((bead_residue, InputRole.TEMPLATE), (rinse, InputRole.CONDITION)),
             (rinse_liquid, spent_beads), source=recovery_source, changes_molecule=False)
 graph.discard(spent_beads, "The recovered liquids enter column purification separately from the beads.")
 combined = graph.product("combined_reversal_liquids", "Reversal liquid and rinse from the same tube",
                          MaterialKind.MOLECULAR, state=released.state)
 graph.react("pool_reversal_liquids", "Combine each reversal liquid with its own bead rinse",
             StepKind.POOL,
             ((aqueous, InputRole.TEMPLATE), (rinse_liquid, InputRole.TEMPLATE)),
             (combined,), source=recovery_source, changes_molecule=False)
 column=graph.input("zymo_column","Zymo Clean & Concentrator-5 (5× binding buffer), elute 12 µl",MaterialKind.SELECTION)
 purified=graph.product("purified_tagged_dna","column-purified six-tag DNA",MaterialKind.MOLECULAR,state=combined.state)
 column_waste=graph.product("column_waste","column flow-through and washes",MaterialKind.WASTE)
 graph.react("column_cleanup","Purify DNA on Zymo columns",StepKind.CLEANUP,
             ((combined,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(purified,column_waste))
 graph.discard(column_waste,"removed by the spin column")
 primer_source = PUBLISHED + ", Library preparation, PMC11588347 line 189"
 primer_mix = graph.input("indexed_primer_mix", "Indexed Illumina primers supplied to this tube",
                          MaterialKind.MOLECULAR, source=primer_source)
 forward = graph.product("pcr_forward", "Indexed Illumina forward primer role", MaterialKind.OLIGO)
 reverse = graph.product("pcr_reverse", "Indexed Illumina reverse primer role", MaterialKind.OLIGO)
 graph.react("indexed_primer_inventory", "Identify the two supplied index primer roles",
             StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (forward, reverse),
             changes_molecule=False, source=primer_source)
 water = graph.input("pcr_added_water", "0.3 µL water added separately to the PCR",
                     MaterialKind.CONDITION, source=primer_source)
 mix=graph.input("q5_master_mix","Reported Q5 Hot Start 2× mix, with catalogue number unresolved",
                 MaterialKind.MOLECULAR, inferred=True, source=primer_source)
 polymerase=graph.product("polymerase","Q5 Hot Start polymerase",MaterialKind.CATALYST)
 nucleotides=graph.product("pcr_nucleotides","dNTPs modelled in the reported master mix",
                           MaterialKind.MOLECULAR, inferred=True)
 buffer=graph.product("pcr_buffer","Buffer modelled in the reported master mix",
                      MaterialKind.CONDITION, inferred=True)
 graph.react("q5_inventory","Track components of the reported Q5 master-mix formulation",StepKind.GENERIC,
             ((mix,InputRole.TEMPLATE),),(polymerase,nucleotides,buffer),changes_molecule=False,
             source=primer_source,
             reason="The model follows the product description. The printed M0493S catalogue number names standalone polymerase in the NEB catalogue.")
 dye=graph.input("evagreen","Separately added EvaGreen real-time reporter",MaterialKind.CONDITION)
 pcr_companions = Scene()
 for key, label in (
     ("primer_dimers", "Possible primer dimers"),
     ("small_nonspecific", "Possible small nonspecific amplicons"),
     ("long_amplicons", "Possible long amplicons"),
 ):
  pcr_companions.strand(key, [Segment(label, "[structure unassigned]", placeholder=True)])
 original = purified.state.strands["retained strand"]
 # Ten matched tag-bearing pairs extend through Read 2, the eight-base
 # interval and P7. The actual PCR orders and opposite end remain open.
 copied_parts = [
     Segment("P7-side sequence", P7, "p7", inferred=True),
     Segment("Eight-base P7-side interval", "N" * 8, placeholder=True, inferred=True),
     Segment("Candidate Read 2 arm", TRUSEQ_READ2, "r2", inferred=True),
     *original.segs,
     # INFERRED standard indexed-Illumina forward-primer copy (P5 + TruSeq Read 1 arm,
    # NEBNext universal primer order). Six matched read-through pairs show a P5
    # complement joined to the reciprocal Read 1 arm; the study's own primer order is unpublished.
    Segment("Inferred Read 1 arm complement", revcomp(NEBNEXT_UNIVERSAL_PRIMER)[:-len("AATGATACGGCGACCACCGAGATCTACAC")],
            inferred=True),
    Segment("Inferred P5 complement", revcomp(NEBNEXT_UNIVERSAL_PRIMER)[-29:], inferred=True),
 ]
 archive_library = Construct(copied_parts, name="Inferred scSPRITE P7-side library interval")
 paired_library = Scene.duplex(
     copied_parts, label="INFERRED — duplex carrying the retained tag intervals",
     unpaired=tuple(part.name + "'" for part in copied_parts if part.is_role_token()),
 )
 pcr_companions.strand("original six-tag DNA", original.segs,
                       label="Retained strand interval from original six-tag DNA")
 pcr_products = (*paired_library.rows(), *pcr_companions.rows())
 amplified=graph.product("amplified","Amplified six-tag DNA and possible off-size PCR products",
                         MaterialKind.LIBRARY,state=pcr_products)
 graph.react("library_pcr","Amplify the six-tag library in the 14-cycle real-time PCR",StepKind.PCR,
             ((purified,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),
              (polymerase,InputRole.CATALYST),(nucleotides,InputRole.NUCLEOTIDES),
              (buffer,InputRole.CONDITION),(dye,InputRole.CONDITION),(water,InputRole.CONDITION)),(amplified,),
             geometry=PCRGeometry.unavailable(
                 purified.state,reason="The study names indexed Illumina primers. The companion view shows "
                                       "a historical primer contact on the inherited DPM reference. The actual "
                                       "scSPRITE primer pair, occupied sites and Y-even-side copy remain open."))
 historical_contact = predecessor_forward_contact()
 graph.annotate(DetailView(purified.id, "INFERRED — Historical SPRITE forward contact on DPM",
                           historical_contact.statement, state=historical_contact.rows()))
 dilution_source = PUBLISHED + ", Library preparation."
 gel_dilution = graph.input("gel_dilution_condition", "Fourfold dilution before E-gel loading",
                             MaterialKind.CONDITION, source=dilution_source)
 diluted = graph.product("diluted_library", "Amplified six-tag DNA diluted for electrophoresis",
                         MaterialKind.MOLECULAR, state=amplified.state)
 graph.react("dilute_for_gel", "Dilute each amplified library before gel loading",
             StepKind.GENERIC, ((amplified,InputRole.TEMPLATE),(gel_dilution,InputRole.CONDITION)),
             (diluted,),changes_molecule=False,source=dilution_source)
 gel=graph.input("gel_selection","1% agarose E-gel",MaterialKind.SELECTION,source=dilution_source)
 excision=graph.input("gel_excision_interval","300–1,000 bp interval defined by the separate E-Gel ladder",
                     MaterialKind.CONDITION,source=dilution_source)
 selected=graph.product("gel_slice","Excised 300–1,000 bp agarose fraction",
                        MaterialKind.MOLECULAR,state=paired_library)
 gel_waste=graph.product("gel_waste","Gel material outside the selected interval",
                         MaterialKind.WASTE)
 graph.react("gel_select","Run the E-gel and excise the desired interval",StepKind.SELECTION,
             ((diluted,InputRole.TEMPLATE),(gel,InputRole.SELECTION),
              (excision,InputRole.CONDITION)),(selected,gel_waste),
             changes_molecule=False,source=dilution_source)
 graph.discard(gel_waste,"Left outside the excised interval. Recovery of original strands and individual PCR species is unassigned.")
 kit=graph.input("gel_purification_kit","Zymo Gel Purification Kit D4002",MaterialKind.SELECTION)
 water=graph.input("gel_elution_water","20 µL water for eluting the gel-purified DNA",
                   MaterialKind.CONDITION,source=dilution_source)
 eluate=graph.product("gel_library_eluate","Recovered six-tag library eluate",MaterialKind.LIBRARY,
                     state=selected.state)
 residue=graph.product("gel_extraction_waste","Material excluded from the column eluate",MaterialKind.WASTE)
 graph.react("extract_gel_library","Purify the gel fraction on a column and elute in water",
             StepKind.CLEANUP,((selected,InputRole.TEMPLATE),(kit,InputRole.SELECTION),
                               (water,InputRole.CONDITION)),
             (eluate,residue),changes_molecule=False,source=dilution_source)
 graph.discard(residue,"Excluded from the recovered library eluate.")
 qc_source=PUBLISHED + ", Library preparation."
 concentration=graph.product("qubit_aliquot","Library aliquot for Qubit dsDNA HS",MaterialKind.QC,
                             state=eluate.state)
 sizing=graph.product("tapestation_aliquot","Library aliquot for High Sensitivity D1000 ScreenTape",
                      MaterialKind.QC,state=eluate.state)
 retained=graph.product("library_after_qc_allocation","Library retained for sequencing",
                        MaterialKind.LIBRARY,state=eluate.state)
 graph.react("allocate_library_qc","Allocate separate concentration and size assessments",
             StepKind.SPLIT,((eluate,InputRole.TEMPLATE),),(concentration,sizing,retained),
             changes_molecule=False,source=qc_source)
 observations=[]
 for key,sample,assay in (
     ("measure_library_concentration",concentration,"Qubit 3.0 with dsDNA HS"),
     ("measure_library_size",sizing,"TapeStation 2200 with High Sensitivity D1000"),
 ):
  result=graph.product(key+"_result",assay+" measurement",MaterialKind.CONDITION)
  analyzed=graph.product(key+"_sample",assay+" analyzed sample",MaterialKind.QC)
  graph.react(key,"Assess the library using "+assay,StepKind.GENERIC,
              ((sample,InputRole.TEMPLATE),),(result,analyzed),changes_molecule=False,source=qc_source)
  graph.mark_terminal(Terminal(analyzed.id,Disposition.QC,"Analytical portion outside the retained library."))
  observations.append((result,InputRole.CONDITION))
 estimate=graph.product("library_molarity_estimate","Analytical estimate of library molarity",
                        MaterialKind.QC)
 graph.react("estimate_library_molarity","Estimate molarity from the concentration and fragment size",
             StepKind.GENERIC,tuple(observations),(estimate,),
             changes_molecule=False,source=qc_source)
 graph.mark_terminal(Terminal(estimate.id,Disposition.QC,
     "Used with estimated cleanup losses to estimate the number of unique library molecules."))
 run_source=PUBLISHED + ", scSPRITE data generation; exact " + ARCHIVE_SAMPLE + "/" + ARCHIVE_RUN + "."
 instrument=graph.input("sequencing_platform",
                        "Illumina NovaSeq 6000 for the matched mouse stem-cell run",
                        MaterialKind.CONDITION,source=run_source)
 library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=retained.state)
 graph.react("submit_library","Submit the retained library for paired-end sequencing",
             StepKind.GENERIC,((retained,InputRole.TEMPLATE),(instrument,InputRole.CONDITION)),
             (library,),changes_molecule=False,source=run_source)
 graph.sequence(library,SequencingPlan(
     library=archive_library,primers=(sp.TRUSEQ["R2"],),
     acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 2": READ_MINIMUMS["Read 2"]},
     deposited_reads=(DepositedReadLayout(ARCHIVE_RUN,
                      (("Read 1", ARCHIVE_READ_BASES), ("Read 2", ARCHIVE_READ_BASES)),
                      ARCHIVE_RUN_XML),),
     read_length_basis="minimum", limitation=SEQUENCING_UNAVAILABLE,
     unplaced_reads=(READ_SPECS[0],),
     read_uses={"Read 2":"extract"}))
 graph.declare_reviewed_scope(tuple(graph.materials)+tuple(graph.steps),source)
 return graph.require_publishable()
