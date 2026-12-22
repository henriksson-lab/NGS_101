"""Molecular model for restriction-enzyme Pore-C."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from restriction import RestrictionEnzyme
from endprep import LigationJunction, dA_tailed_scene, repair_and_dA_tail
from adapter_ligation import reported_adapter_end
from nanopore_library import MOTOR_NOT_PUBLISHED, motor_library, motor_sequencing_plan
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role

def seg(name,top,tag=None,**kw): return Segment(name,top,tag,**kw)

NLAIII=RestrictionEnzyme('NlaIII','CATG',4,0)
MYC_NLAIII_FLANK = Segment(
    'MYC reference flank', 'GTAGGCGCGCGTAGTTAATT',
    note='GRCh38 chr8:127735837–127735856, immediately upstream of a CATG site'
)
MYC_REFERENCE_URL = (
    'https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&amp;position=chr8%3A127735837-127735860'
)

def fragment_body(letter):
    body = [Segment(f"contact fragment {letter}", "X" * 24, placeholder=True)]
    if letter == "A":
        body.append(MYC_NLAIII_FLANK)
    return body


def chromatin_locus(letter):
    """Show the precursor windows for both selected ligation interfaces."""
    left = [
        Segment(f"{letter} exterior left flank", "X" * 12, placeholder=True),
        Segment(f"{letter} left NlaIII site", NLAIII.site, "me"),
    ] if letter in "BC" else []
    right = [
        Segment(f"{letter} right NlaIII site", NLAIII.site, "me"),
        Segment(f"{letter} exterior right flank", "X" * 12, placeholder=True),
    ] if letter in "AB" else []
    return Construct([*left, *fragment_body(letter), *right], name=f"crosslinked locus {letter}")


def chromatin_rows():
    rows = []
    for letter in "ABC":
        rows.extend(Scene.duplex(list(chromatin_locus(letter)), label=f"proximal locus {letter}").rows())
    return rows


def restriction_fragment_scene(letter):
    """Show the NlaIII ends that face the adjacent partners in this example."""
    body = fragment_body(letter)
    has_left_contact = letter in "BC"
    has_right_contact = letter in "AB"
    left_tip = Segment(f"{letter} left 3′ cohesive end", revcomp(NLAIII.overhang), "me")
    right_tip = Segment(f"{letter} right 3′ cohesive end", NLAIII.overhang, "me")
    top = [*body, right_tip] if has_right_contact else body
    bottom = complement_segments(body)
    if has_left_contact:
        bottom.append(left_tip)
    scene = Scene()
    scene.strand("top", top, label=f"Fragment {letter}", mod5="p" if has_left_contact else "")
    scene.anneal("bottom", bottom, to="top", pair=(body[-1].name + "'", body[-1].name),
                 mod5="p" if has_right_contact else "")
    if has_left_contact:
        scene.overhang("bottom", left_tip.name, polarity="3-prime", owner="substrate")
    if has_right_contact:
        scene.overhang("top", right_tip.name, polarity="3-prime", owner="substrate")
    return scene


def digested_rows():
    out=[]
    for letter in 'ABC':
        out.extend(restriction_fragment_scene(letter).rows())
    return out
CONCATEMER = Construct([
    *fragment_body("A"),
    Segment("A-B NlaIII ligation junction", NLAIII.site, "me"),
    *fragment_body("B"),
    Segment("B-C NlaIII ligation junction", NLAIII.site, "me"),
    *fragment_body("C"),
], name="multiway Pore-C concatemer")
TA_JUNCTION = LigationJunction("T", "A")


def concatemer_scene():
    scene = Scene.duplex(list(CONCATEMER), label="Representative NlaIII concatemer")
    for left, junction, right in (
        (MYC_NLAIII_FLANK.name, "A-B NlaIII ligation junction", "contact fragment B"),
        ("contact fragment B", "B-C NlaIII ligation junction", "contact fragment C"),
    ):
        scene.junction("top", junction, right, "Top-strand ligation seal")
        scene.junction("bottom", left + "'", junction + "'", "Opposite-strand ligation seal")
    return scene


LSK109_GUIDE = ("https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/"
                "gDNA-sqk-lsk109-GDE_9063_v109_revAJ_14Aug2019-minion.pdf.pdf")
LSK109_SCOPE = ("ONT SQK-LSK109 Genomic DNA by Ligation, GDE_9063_v109_revAJ_14Aug2019, "
                "pp. 7–14, an older guide for the kit named in the paper. "
                "The exact study revision remains open.")
LSK109_REV_T_GUIDE = (
    "https://raw.githubusercontent.com/chrishah/AMEB_2020_practical/"
    "253cd8ba81c82aadbc0970288bc2acdf22a130c3/assembly-long/MinION/Lab/"
    "gDNA-sqk-lsk109-GDE_9063_v109_revT_14Aug2019-minion.pdf"
)
LSK109_REV_T_SCOPE = (
    "ONT SQK-LSK109 GDE_9063_v109_revT_14Aug2019 printed pp. 8–10, "
    "representative cleanup and pre-ligation allocation from a period guide. " + LSK109_REV_T_GUIDE
)
GM12878_SAMPLE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4490689"
GUPPY_GUIDE = "https://nanoporetech.com/document/Guppy-protocol"
DORADO_LSK109_EXAMPLE = "https://software-docs.nanoporetech.com/dorado/2.1.0/barcoding/custom_primers/"
GM12878_RUN_REPORT = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRX8156771&result=read_run"
    "&fields=run_accession,instrument_model,library_layout"
)
AUTHOR_READ_FILTER = (
    "https://github.com/nanoporetech/pore-c/blob/d59231ada5923e99182bcf0efb65bc35f2cc26c8"
    "/src/pore_c/analyses/reads.py#L89"
)
NLAIII_SOURCE = "https://media.neb.com/m/bd28765a734dba9/original/us_neb_catalog_technicalreference_2025_26.pdf#page=46"


# Inferred AMX arm.  ONT's later Dorado 2.1.0 SQK-LSK109 example searches for the front motif
# AATGTACTTCGTTCAGTTACGTATTGCT near read starts and for the rear motif AGCAATACGTAACTGAACGAAGT near
# read ends.  The last 23 front bases and the reverse complement of the rear motif are the same
# interval; with the first rear base read as the insert dA and the last front base as the adapter dT,
# the adapter arm is ACTTCGTTCAGTTACGTATTGC.  These are software recognition templates, not oligo orders.
AMX_TOP_ARM = "ACTTCGTTCAGTTACGTATTGC"
AMX_BOTTOM_ARM = revcomp(AMX_TOP_ARM)
DORADO_FRONT = "AATGTACTTCGTTCAGTTACGTATTGCT"
DORADO_REAR = "AGCAATACGTAACTGAACGAAGT"
DORADO_MOTIF_SUPPORT = (DORADO_FRONT.endswith(AMX_TOP_ARM + TA_JUNCTION.adapter_overhang)
                        and DORADO_REAR == TA_JUNCTION.insert_overhang + AMX_BOTTOM_ARM)


def adapted_concatemer(tailed):
    """Depict both inferred AMX ends of one doubly adapted molecule; occupancy of molecules with one adapter stays open."""
    insert = [s for s in CONCATEMER.segments]
    left_dt = Segment("left AMX dT:insert dA", TA_JUNCTION.adapter_overhang,
                      bottom=TA_JUNCTION.insert_overhang, inferred=True)
    right_da = Segment("right insert dA:AMX dT", TA_JUNCTION.insert_overhang,
                       bottom=TA_JUNCTION.adapter_overhang, inferred=True)
    left_arm = Segment("left AMX arm (inferred)", AMX_TOP_ARM, "r2", inferred=True)
    right_arm = Segment("right AMX arm (inferred)", AMX_BOTTOM_ARM, "r2", inferred=True)
    # The Dorado LSK109 front template supplies five more 5' bases (AATGT) beyond the arm
    # (ref/concepts/ont_adapter_disclosure.md, class b).  ONT does not publish the partner
    # strand beyond the 22-nt arm, nor the leader, spacers or motor 5' of AATGT (class e).
    leader_bases = DORADO_FRONT[:-len(AMX_TOP_ARM + TA_JUNCTION.adapter_overhang)]
    left_lead = Segment("left AMX AATGT start (inferred)", leader_bases, "r2", inferred=True)
    right_lead = Segment("right AMX AATGT start (inferred)", leader_bases, "r2", inferred=True)
    top = [left_lead, left_arm, left_dt, *insert, right_da, right_arm]
    bottom = [right_lead, *complement_segments(top)[:-1]]
    label = "Doubly AMX-adapted concatemer, inferred"
    scene = Scene()
    scene.strand("top", top, label=label, mod5=MOTOR_NOT_PUBLISHED)
    scene.anneal("bottom", bottom, to="top", pair=(left_arm.name + "'", left_arm.name),
                 label=label, mod5=MOTOR_NOT_PUBLISHED)
    scene.junction("top", left_dt.name, insert[0].name, "Inferred AMX ligation bond")
    scene.junction("top", insert[-1].name, right_da.name, "Inferred AMX ligation bond")
    return scene


def lsk109_geometry(substrate):
    return reported_adapter_end(
        "SQK-LSK109 Adapter Mix (AMX)", kind="cohesive", polarity="3-prime",
        terminal_sequence=TA_JUNCTION.adapter_overhang, inferred=True, substrate_scenes=(substrate,),
        statement=(LSK109_SCOPE + " Direct AMX ligation to dA-tailed DNA with Quick T4 supports "
                   "a compatible 3′ dT end. Exact adapter strands, motor assembly and end occupancy remain open."),
    )


def protocol_graph():
    source="Defining source: https://doi.org/10.1038/s41587-022-01289-z"
    vendor=LSK109_SCOPE
    graph=ProtocolGraph("Pore-C",authority=source)
    chromatin=graph.input("chromatin","formaldehyde-crosslinked proximal chromatin",
                          MaterialKind.BIOLOGICAL,state=tuple(chromatin_rows()),primary=True)
    permeabilization = graph.input("permeabilization_buffer", "IGEPAL permeabilization buffer",
                                   MaterialKind.CONDITION)
    sds = graph.input("chromatin_denaturant", "SDS denaturation", MaterialKind.CONDITION)
    triton = graph.input("chromatin_sds_quench", "Triton X-100 quench before digestion",
                          MaterialKind.CONDITION)
    accessible = graph.product("digestible_chromatin", "Crosslinked chromatin accessible to NlaIII",
                               MaterialKind.MOLECULAR, state=chromatin.state)
    graph.react("prepare_chromatin_for_digest", "Expose crosslinked chromatin to the restriction enzyme",
                StepKind.PERMEABILIZATION,
                ((chromatin, InputRole.TEMPLATE), (permeabilization, InputRole.CONDITION),
                 (sds, InputRole.CONDITION), (triton, InputRole.CONDITION)),
                (accessible,), changes_molecule=False, source=source,
                reason="The cells are permeabilized, then SDS-denatured and Triton-quenched before NlaIII is added.")
    nla=graph.input("nlaiii","NlaIII restriction enzyme",MaterialKind.CATALYST)
    fragments=graph.product("restriction_fragments","crosslinked NlaIII restriction fragments",
                            MaterialKind.MOLECULAR,state=tuple(digested_rows()))
    graph.react("digest", "Cut the exposed crosslinked chromatin with NlaIII", StepKind.DIGESTION,
                ((accessible, InputRole.TEMPLATE), (nla, InputRole.CATALYST)), (fragments,))
    ligase=graph.input("t4_ligase","T4 DNA ligase",MaterialKind.CATALYST)
    heat = graph.input("inactivation_heat", "NlaIII inactivation at 65 °C", MaterialKind.CONDITION)
    inactive = graph.product("inactivated_nlaiii", "Restriction fragments after NlaIII inactivation",
                             MaterialKind.MOLECULAR, state=fragments.state)
    graph.react("inactivate_nlaiii", "Heat-inactivate NlaIII before proximity ligation", StepKind.THERMAL_TREATMENT,
                ((fragments, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (inactive,), changes_molecule=False)
    concatemer = graph.product("crosslinked_concatemer", "crosslinked multiway proximity concatemer",
                               MaterialKind.MOLECULAR, state=concatemer_scene())
    graph.react("proximity_ligation", "Ligate proximal NlaIII fragments in intact nuclei", StepKind.PROXIMITY_LIGATION,
                ((inactive, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (concatemer,))
    proteinase=graph.input("proteinase_k","proteinase K and reverse-crosslink conditions",
                           MaterialKind.CATALYST)
    released=graph.product("released_concatemer","Intact concatemer in the reverse-crosslink mixture",
                           MaterialKind.MOLECULAR,state=concatemer.state)
    graph.react("deproteinize","Reverse crosslinks with proteinase K/SDS (56 °C, 18 h)",
                StepKind.DEPROTEINIZATION,
                ((concatemer,InputRole.TEMPLATE),(proteinase,InputRole.CATALYST)),(released,))
    rinse = graph.input("extraction_tube_rinse", "Water rinse of the original tube",
                        MaterialKind.CONDITION, source=source)
    transferred = graph.product("transferred_concatemer", "Transferred concatemer and original-tube rinse",
                                MaterialKind.MOLECULAR, state=released.state)
    graph.react("transfer_extraction_input", "Collect the transferred DNA and original-tube rinse",
                StepKind.EXTRACTION, ((released, InputRole.TEMPLATE), (rinse, InputRole.CONDITION)),
                (transferred,), changes_molecule=False, source=source)
    solvent=graph.input("extraction_solvent","Phenol–chloroform",MaterialKind.CONDITION)
    aqueous=graph.product("aqueous_concatemer","Transferred DNA-bearing aqueous phase",
                          MaterialKind.MOLECULAR,state=concatemer.state)
    organic=graph.product("organic_waste","Excluded organic and interphase material",MaterialKind.WASTE)
    graph.react("extract_concatemer","Recover the aqueous phase after phenol–chloroform extraction",
                StepKind.EXTRACTION,
                ((transferred,InputRole.TEMPLATE),(solvent,InputRole.CONDITION)),(aqueous,organic))
    graph.discard(organic,"Excluded at aqueous phase transfer; exact carryover open.")
    ethanol=graph.input("precipitation_ethanol","Ethanol precipitation supplies",MaterialKind.SELECTION)
    recovered=graph.product("precipitated_concatemer","DNA recovered for long-fragment SPRI selection",
                            MaterialKind.MOLECULAR,state=concatemer.state)
    liquid=graph.product("precipitation_waste","Excluded precipitation liquid",MaterialKind.WASTE)
    graph.react("precipitate_concatemer","Precipitate and recover the extracted DNA",StepKind.CLEANUP,
                ((aqueous,InputRole.TEMPLATE),(ethanol,InputRole.SELECTION)),(recovered,liquid))
    graph.discard(liquid,"Excluded during recovery of precipitated DNA; recovery remains open.")
    selector=graph.input("long_fragment_selection","SPRI beads selecting fragments >1.5 kb (published Methods; GEO GSE149117)",
                         MaterialKind.SELECTION)
    selected=graph.product("selected_concatemer","long selected multiway concatemer",
                           MaterialKind.MOLECULAR,state=concatemer.state)
    rejected=graph.product("short_fragments","rejected short DNA fragments",MaterialKind.WASTE)
    graph.react("size_selection","SPRI-select purified concatemers >1.5 kb (published Methods; GEO GSE149117)",StepKind.SELECTION,
                ((recovered,InputRole.TEMPLATE),(selector,InputRole.SELECTION)),(selected,rejected))
    graph.discard(rejected,"short fragments are removed to preserve multi-contact molecules")
    endprep = graph.input("end_repair_mix", "Guide-reference NEBNext FFPE DNA Repair Mix and Ultra II End Prep",
                          MaterialKind.CATALYST, inferred=True, source=vendor)
    prepared_insert = Construct(selected.state.strands["top"].segs, name=CONCATEMER.name)
    tailed = graph.product("a_tailed_concatemer", "End-repaired dA-tailed concatemer",
                           MaterialKind.MOLECULAR, state=dA_tailed_scene(repair_and_dA_tail(prepared_insert, inferred=True)),
                           inferred=True)
    graph.react("end_prepare", "Infer end repair and dA-tailing from the same-kit guide", StepKind.END_REPAIR,
                ((selected, InputRole.TEMPLATE), (endprep, InputRole.CATALYST)), (tailed,), source=vendor)
    endprep_beads = graph.input("endprep_cleanup_beads", "AMPure XP for the optional Rev AJ end-prep cleanup",
                                MaterialKind.SELECTION, inferred=True, source=vendor)
    cleaned_tailed = graph.product("cleaned_tailed_concatemer", "dA-tailed concatemer in the retained eluate",
                                   MaterialKind.MOLECULAR, state=tailed.state, inferred=True, source=vendor)
    endprep_waste = graph.product("endprep_cleanup_waste", "Removed end-prep supernatant, washes and beads",
                                  MaterialKind.WASTE, inferred=True, source=vendor)
    graph.react("recover_end_prepared",
                "INFERRED — recover the end-prepared concatemer from beads",
                StepKind.CLEANUP, ((tailed, InputRole.TEMPLATE), (endprep_beads, InputRole.SELECTION)),
                (cleaned_tailed, endprep_waste), changes_molecule=False, source=vendor,
                reason="Rev AJ recommends this cleanup and permits direct entry into ligation. "
                       "The path shown includes cleanup and its use in the study remains unassigned.")
    graph.discard(endprep_waste, "Removed while recovering the end-prepared DNA eluate.")
    preligation = graph.product("preligation_concatemer", "60 µL of end-prepared DNA for AMX ligation",
                                MaterialKind.MOLECULAR, state=cleaned_tailed.state, inferred=True)
    preligation_qc = graph.product("endprep_qc_aliquot", "1 µL of cleaned end-prepared DNA for Qubit",
                                   MaterialKind.MOLECULAR, state=cleaned_tailed.state, inferred=True)
    graph.react("allocate_end_prepared_dna", "INFERRED — reserve a pre-ligation Qubit aliquot",
                StepKind.SPLIT, ((cleaned_tailed, InputRole.TEMPLATE),), (preligation, preligation_qc),
                changes_molecule=False, source=LSK109_REV_T_SCOPE)
    qubit = graph.input("lsk109_qubit", "Guide-reference Qubit fluorometer", MaterialKind.CONDITION)
    assayed_endprep = graph.product("assayed_endprep_aliquot", "Assayed end-prepared DNA aliquot", MaterialKind.QC)
    graph.react("quantify_end_prepared_dna", "INFERRED — assay the end-prepared DNA aliquot by Qubit",
                StepKind.GENERIC, ((preligation_qc, InputRole.ANALYTE), (qubit, InputRole.CONDITION)),
                (assayed_endprep,), changes_molecule=False, source=LSK109_REV_T_SCOPE)
    graph.mark_terminal(Terminal(assayed_endprep.id, Disposition.QC, "Separate pre-ligation concentration measurement."))
    graph.declare_reviewed_scope(("allocate_end_prepared_dna", preligation.id, preligation_qc.id,
                                  qubit.id, "quantify_end_prepared_dna"), LSK109_REV_T_SCOPE)
    adapter=graph.input("ont_adapter","SQK-LSK109 Adapter Mix (AMX)",MaterialKind.ADAPTER,
                        inferred=True,source=vendor)
    adapter_ligase = graph.input("ont_quick_t4_ligase", "Quick T4 DNA Ligase from the guide",
                                 MaterialKind.CATALYST, inferred=True, source=vendor)
    ligation_buffer = graph.input("ont_lnb", "Separate LSK109 Ligation Buffer (LNB)",
                                   MaterialKind.CONDITION, inferred=True, source=vendor)
    ligated = graph.product("amx_ligated", "AMX-ligated concatemers before cleanup",
                            MaterialKind.MOLECULAR, state=adapted_concatemer(preligation.state), inferred=True, source=vendor)
    graph.react("adapter_ligation", "Infer SQK-LSK109 AMX ligation at both ends of one concatemer",
                StepKind.LIGATION,
                ((preligation, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION)),
                (ligated,), geometry=lsk109_geometry(preligation.state), source=vendor)
    cleanup = graph.input("ont_postligation_cleanup", "Guide-reference post-ligation AMPure XP",
                          MaterialKind.SELECTION, inferred=True, source=vendor)
    wash = graph.input("ont_postligation_wash", "Guide-reference LFB or SFB; study choice open",
                       MaterialKind.SELECTION, inferred=True, source=vendor)
    pellet = graph.product("ont_postligation_pellet", "Washed bead fraction retaining adapted concatemers",
                           MaterialKind.MOLECULAR,state=ligated.state,inferred=True,source=vendor)
    rejected = graph.product("ont_postligation_rejected", "Separated supernatant and washes",
                             MaterialKind.WASTE, inferred=True, source=vendor)
    graph.react("recover_amx_library", "INFERRED — retain ligated DNA on washed beads",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE),(cleanup,InputRole.SELECTION),
                                   (wash,InputRole.SELECTION)), (pellet,rejected),
                changes_molecule=False,source=vendor,
                reason="The guide permits short- or long-fragment buffer. Study-specific use is unassigned.")
    graph.discard(rejected, "Guide-reference workup fractions outside the retained beads.")
    eb = graph.input("ont_postligation_eb", "Guide-reference Elution Buffer",
                     MaterialKind.CONDITION,inferred=True,source=vendor)
    library = graph.product("library", "Pore-C nanopore library in recovered eluate", MaterialKind.LIBRARY,
                            state=pellet.state,inferred=True,source=vendor)
    spent = graph.product("ont_spent_beads", "Separated beads after recovering the cleared eluate",
                          MaterialKind.WASTE)
    graph.react("elute_amx_library", "INFERRED — recover the cleared ligated DNA eluate",
                StepKind.EXTRACTION, ((pellet,InputRole.TEMPLATE),(eb,InputRole.CONDITION)),
                (library,spent),changes_molecule=False,source=vendor)
    graph.discard(spent,"Magnetically separated beads outside the recovered eluate.")
    graph.declare_reviewed_scope((wash.id,eb.id,"elute_amx_library"),vendor)
    graph.declare_reviewed_scope(("nlaiii",), NLAIII_SOURCE)
    qc = graph.product("adapted_library_qc", "1 µL of adapted library reserved for Qubit",
                       MaterialKind.MOLECULAR, state=library.state, inferred=True, source=vendor)
    retained = graph.product("retained_adapted_library", "Adapter-ligated DNA retained for loading",
                             MaterialKind.LIBRARY, state=library.state, inferred=True, source=vendor)
    graph.react("allocate_adapted_library_qc", "INFERRED — reserve a Qubit aliquot of the adapted library",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, qc),
                changes_molecule=False, source=vendor)
    assayed = graph.product("assayed_adapted_library", "Assayed adapted-library aliquot", MaterialKind.QC)
    graph.react("quantify_adapted_library", "INFERRED — assay the reserved DNA aliquot by Qubit",
                StepKind.GENERIC, ((qc, InputRole.ANALYTE), (qubit, InputRole.CONDITION)),
                (assayed,), changes_molecule=False, source=vendor)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Separate concentration measurement."))
    graph.declare_reviewed_scope((qc.id, retained.id, "allocate_adapted_library_qc",
                                  "quantify_adapted_library"), vendor)
    flow_cell = graph.input("minion_flow_cell", "MinION flow cell for the matched GM12878 runs",
                            MaterialKind.CONDITION, source=GM12878_RUN_REPORT)
    flush = graph.input("minion_priming_mix", "Guide-reference Flush Buffer and Flush Tether",
                        MaterialKind.MOLECULAR, inferred=True, source=vendor)
    first_flush = graph.product("first_minion_flush", "800 µL first priming-port portion",
                                MaterialKind.CONDITION)
    second_flush = graph.product("second_minion_flush", "200 µL second priming-port portion",
                                 MaterialKind.CONDITION)
    remaining_flush = graph.product("remaining_minion_flush", "Remaining priming mixture", MaterialKind.MOLECULAR)
    graph.react("allocate_minion_flush", "Separate the guide's two priming-port portions",
                StepKind.SPLIT, ((flush, InputRole.TEMPLATE),), (first_flush, second_flush, remaining_flush),
                changes_molecule=False, source=vendor)
    graph.mark_terminal(Terminal(remaining_flush.id, Disposition.UNRESOLVED,
                                 "The guide does not state the fate of leftover priming mixture."))
    first_primed = graph.product("minion_first_primed", "Flow cell after the first priming-port addition",
                                 MaterialKind.CONDITION)
    graph.react("prime_minion", "INFERRED — make the first addition through the priming port",
                StepKind.GENERIC, ((flow_cell, InputRole.CONDITION), (first_flush, InputRole.CONDITION)),
                (first_primed,), changes_molecule=False, source=vendor)
    primed = graph.product("primed_minion", "SpotON flow cell prepared for library loading",
                           MaterialKind.CONDITION, inferred=True, source=vendor)
    graph.react("finish_minion_priming", "INFERRED — complete the second priming-port addition",
                StepKind.GENERIC, ((first_primed, InputRole.CONDITION), (second_flush, InputRole.CONDITION)),
                (primed,), changes_molecule=False, source=vendor)
    loading_mix = graph.input("minion_loading_mix", "Guide-reference Sequencing Buffer and Loading Beads",
                              MaterialKind.CONDITION, inferred=True, source=vendor)
    load_aliquot = graph.product("minion_loading_aliquot", "12 µL of retained adapted DNA",
                                 MaterialKind.LIBRARY, state=retained.state, inferred=True)
    loading_remainder = graph.product("minion_loading_remainder", "Remaining adapted DNA",
                                      MaterialKind.MOLECULAR, state=retained.state, inferred=True)
    graph.react("allocate_minion_library", "INFERRED — take the DNA portion for the loading mix",
                StepKind.SPLIT, ((retained, InputRole.TEMPLATE),), (load_aliquot, loading_remainder),
                changes_molecule=False, source=vendor)
    graph.mark_terminal(Terminal(loading_remainder.id, Disposition.UNRESOLVED,
                                 "The guide does not state the fate of DNA left after this transfer."))
    load_input = graph.product("minion_loading_input", "Recovered concatemer library in loading mix",
                               MaterialKind.LIBRARY, state=load_aliquot.state, inferred=True, source=vendor)
    graph.react("prepare_minion_library", "INFERRED — bring the adapted library into loading buffer",
                StepKind.GENERIC, ((load_aliquot, InputRole.TEMPLATE), (loading_mix, InputRole.CONDITION)),
                (load_input,), changes_molecule=False, source=vendor)
    loaded = graph.product("loaded_library", "Recovered concatemer library loaded on MinION",
                           MaterialKind.LIBRARY, state=load_input.state, inferred=True)
    graph.react("load_minion", "Load the recovered concatemer library through the SpotON sample port",
                StepKind.GENERIC, ((load_input, InputRole.TEMPLATE), (primed, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=GM12878_RUN_REPORT + " " + vendor)
    graph.declare_reviewed_scope((flush.id, "allocate_minion_flush", primed.id, "prime_minion",
                                  "finish_minion_priming", "allocate_minion_library", loading_mix.id, load_input.id,
                                  "prepare_minion_library"), vendor)
    graph.declare_reviewed_scope((flow_cell.id, "load_minion", loaded.id), GM12878_RUN_REPORT + " " + vendor)
    entry = Construct(loaded.state.strands["top"].segs, name="Representative AMX motor-entry strand")
    graph.sequence(loaded, SequencingPlan(
        library=entry, primers=(), acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "include"},
        limitation="The motor entering at the 5′ AMX arm meters the strand through the pore. The "
        "drawn strand starts at the inferred AATGT start of the AMX top strand and ends at the inferred "
        "distal AMX arm; both are view boundaries. ONT does not publish the AMX leader 5′ of the "
        "Dorado template bases, its spacers or its motor protein, and the occupancy of the distal end is not reported. Molecules with one adapter are not drawn."))
    graph.declare_reviewed_scope((
        "chromatin", permeabilization.id, sds.id, triton.id, "prepare_chromatin_for_digest",
        "digest", "inactivation_heat", "inactivate_nlaiii", "t4_ligase",
        "proximity_ligation", "proteinase_k", "deproteinize", "extraction_tube_rinse",
        "transfer_extraction_input", "transferred_concatemer", "extraction_solvent", "extract_concatemer",
        "precipitation_ethanol", "precipitate_concatemer", "long_fragment_selection", "size_selection",
    ), source)
    graph.declare_reviewed_scope((
        "end_repair_mix", "end_prepare", "endprep_cleanup_beads", "recover_end_prepared", "ont_adapter",
        "ont_quick_t4_ligase", "ont_lnb", "adapter_ligation", "ont_postligation_cleanup", "recover_amx_library", "library",
    ), vendor)
    return graph.require_publishable()
