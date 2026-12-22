"""Altemose et al. DiMeLo-seq directed-methylation model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry
from chromatin_epigenetics import dimelo_mark_rows
import nanopore_library as ont
from chemdraw import Construct, Scene, Segment
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import (AnnotationSlot, Highlight, InputRole, MaterialKind,
                            Disposition, ProtocolGraph, SequencingPlan, StepKind, Terminal)

TITLE = "DiMeLo-seq — antibody-directed methylation on long DNA"
NOTES = "01_dimelo-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/s41592-022-01475-6">Altemose et al., <i>Nature Methods</i> (2022)</a>.'
SUMMARY = ("The view starts with unamplified long DNA. Earlier antibody-recruited Hia5 "
           "deposits m6A near the chromatin target. The sequencing library retains those "
           "marks and endogenous CpG methylation on the same molecules.")
CAVEAT = ("The selected LSK110 library shows the INFERRED AMX-F DNA strands: the CCTGT top strand "
          "of ONT's Dorado LSK110 template, supported by independent LSK110 read analysis, and the "
          "ONT-printed Kit 14 Ligation Adapter bottom strand. ONT does not publish the motor, leader "
          "or spacers; the ligation junction remains open. The recipient for "
          "ligation is the 30 µL aliquot of the study's cleaned, end-prepared native DNA.")
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
MOTOR_ADAPTER_NAME = "ligation-sequencing motor adapter"
SEQUENCING_ENDING = "Extract high-molecular-weight native DNA, attach the chosen Oxford Nanopore ligation-sequencing motor adapter, and feed one strand through the pore. Modified-base calling reports exogenous m6A together with endogenous CpG methylation on the same molecule; no sequencing primer binds."


METHODS = "Altemose et al. 2022 Methods (PMC9189060 JATS 'DiMeLo-seq', 'Nanopore library preparation and sequencing')"
PROTOCOLSIO = "author protocols.io DiMeLo-seq v2 (dx.doi.org/10.17504/protocols.io.b2u8qezw) materials list and steps 10-14"
END_PREP_SOURCE = "NEB E7546S/L manual v4.0 (September 2022), p. 1, Applications"


ADAPTER_SOURCE = ("ONT LSK110 guide, Adapter ligation; ONT Chemistry Technical Document "
                  "§§10 and 15; Bonenfant et al. 2022, Table 1 and Fig. 2")
# INFERRED SQK-LSK110 AMX-F DNA strands (ref/concepts/ont_adapter_disclosure.md): CCTGT
# start + 22-nt arm + dT from ONT's Dorado LSK110 template (class b; the read-start
# interval GTACTTCGTTCAGTTACGTATTGCT of Bonenfant et al. 2022 lies inside it) and the 27-nt
# partner printed as the Kit 14 LA bottom strand (CHTD rev AV section 15, class a), assumed
# unchanged.  ONT does not publish the motor, leader, spacers or tether contact (class e).
AMX_F = ont.ligation_adapter("SQK-LSK110")
AMX_F_INTERVAL = Segment("LSK110 start-adapter interval", "GTACTTCGTTCAGTTACGTATTGCT",
                         inferred=True)
if AMX_F_INTERVAL.top not in ont.LSK110_FRONT + "T":
    raise AssertionError("read-supported LSK110 interval no longer lies in the Dorado template")


def amx_f_scene(sc=None, name="AMX-F interval"):
    sc = Scene() if sc is None else sc
    sc.strand(name, ont.adapter_top_segments(AMX_F, prefix="AMX-F"), mod5=ont.MOTOR_NOT_PUBLISHED,
              label="INFERRED — AMX-F top strand (Dorado LSK110 template)")
    sc.anneal(name + " partner", ont.adapter_bottom_segments(AMX_F, prefix="AMX-F"), to=name,
              pair=ont.adapter_pair_names("AMX-F"),
              label="INFERRED AMX-F partner (Kit 14 LA bottom strand)")
    return sc


def adapted_library(recipient, adapter):
    top = recipient.strands["top"].segs
    opposite = recipient.strands["bottom"].segs
    scene = Scene()
    scene.strand("retained native strand", top,
                 label="Retained genomic interval and terminal dA contribution")
    scene.anneal("retained native complement", opposite, to="retained native strand",
                 pair=(opposite[0].name, top[0].name), unpaired=(opposite[-1].name,),
                 label="Opposing retained genomic interval and dA contribution")
    scene.note("retained native strand", "The dA contributions are inherited from the actual "
               "recipient aliquot. Which ends retained free phosphates or formed covalent "
               "links to AMX-F remains unresolved.")
    amx_f_scene(scene, "adapter")
    scene.note("adapter", "Drawn as a separate group: the study does not show the attachment register.")
    return scene


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    cells=graph.input("cells","1-5 million live, frozen or lightly fixed cells per condition",
                      MaterialKind.BIOLOGICAL,primary=True)
    dig_wash=graph.input("dig_wash","Dig-Wash: 0.02% digitonin, 20 mM HEPES-KOH pH 7.5, 150 mM NaCl, 0.5 mM spermidine, protease inhibitor, 0.1% BSA; 5 min on ice",
                         MaterialKind.CONDITION,source=METHODS)
    nuclei=graph.product("nuclei","permeabilized nuclei with native chromatin",MaterialKind.BIOLOGICAL)
    graph.react("permeabilize","Permeabilize nuclei in digitonin Dig-Wash",StepKind.PERMEABILIZATION,
                ((cells,InputRole.TEMPLATE),(dig_wash,InputRole.CONDITION)),(nuclei,),
                source=METHODS,changes_molecule=False)
    antibody=graph.input("primary_antibody","Protein A-compatible primary antibody, 1:50 in Tween-Wash, 4 °C 2 h",
                         MaterialKind.MOLECULAR,source=METHODS)
    bound=graph.product("antibody_bound","antibody-bound nuclei",MaterialKind.BIOLOGICAL)
    free_ab=graph.product("unbound_antibody","unbound antibody removed in two Tween-Wash washes",MaterialKind.WASTE)
    graph.react("bind_antibody","Bind primary antibody, then wash twice",StepKind.BINDING,
                ((nuclei,InputRole.TEMPLATE),(antibody,InputRole.STRUCTURAL)),(bound,free_ab),
                source=METHODS,changes_molecule=False)
    graph.discard(free_ab,"supernatant of the Tween-Wash washes")
    hia5=graph.input("pa_hia5","200 nM Protein A-Hia5 in Tween-Wash (v1: RT 1 h; v2: 4 °C 2 h)",
                     MaterialKind.CATALYST,source=METHODS)
    tethered=graph.product("tethered","antibody-targeted pA-Hia5 chromatin",
                           MaterialKind.MOLECULAR)
    free_hia5=graph.product("unbound_pa_hia5","unbound pA-Hia5 removed in two Tween-Wash washes",MaterialKind.WASTE)
    graph.react("target_hia5","Recruit pA-Hia5 to antibody-bound chromatin, then wash twice",
                StepKind.GENERIC,
                ((bound,InputRole.TEMPLATE),(hia5,InputRole.CATALYST)),(tethered,free_hia5),
                source=METHODS,changes_molecule=False)
    graph.discard(free_hia5,"supernatant of the Tween-Wash washes")
    sam=graph.input("sam","Activation Buffer with 800 µM SAM, 37 °C (v1: 30 min; v2: 2 h, SAM replenished halfway, 0.05 mM spermidine)",
                    MaterialKind.CONDITION,source=METHODS)
    marked=graph.product("marked_chromatin","m6A-marked native chromatin",
                         MaterialKind.MOLECULAR,state=tuple(dimelo_mark_rows()))
    graph.react("directed_methylation","Deposit m6A near the antibody-bound target",
                StepKind.CHEMICAL_CONVERSION,
                ((tethered,InputRole.TEMPLATE),(hia5,InputRole.CATALYST),
                 (sam,InputRole.CONDITION)),(marked,),source=METHODS)
    extraction=graph.input("extraction_condition","NEB Monarch Genomic DNA Purification (T3010S) or Monarch HMW DNA Extraction (T3050L) kit",
                           MaterialKind.CONDITION,source=METHODS)
    native_dna=graph.product("native_dna","long native m6A-marked DNA",
                             MaterialKind.MOLECULAR)
    graph.react("extract_dna","Extract marked genomic DNA without amplification",StepKind.EXTRACTION,
                ((marked,InputRole.TEMPLATE),(extraction,InputRole.CONDITION)),
                (native_dna,),source=METHODS)
    end_prep=graph.input("end_prep_module","NEBNext End Repair/dA-tailing module (E7546S); 3 µg DNA input",
                         MaterialKind.CATALYST,source=PROTOCOLSIO+"; "+METHODS)
    insert = Construct([Segment("marked genomic duplex", "XXXX", placeholder=True,
                                note="Representative region; sequence, length and marks unassigned")])
    prepared_view = dA_tailed_scene(
        repair_and_dA_tail(insert),
        label="Representative native duplex with 5′ phosphates and 3′ dA tails",
    )
    prepared=graph.product("end_prepared","end-prepared native DNA",
                           MaterialKind.MOLECULAR,state=prepared_view)
    graph.react("end_prep","End-prepare DNA for the modified LSK110 library",
                StepKind.END_REPAIR,
                ((native_dna,InputRole.TEMPLATE),(end_prep,InputRole.CATALYST)),(prepared,),
                source=METHODS+"; "+PROTOCOLSIO+"; "+END_PREP_SOURCE)
    heat = graph.input("end_prep_deactivation", "30-minute end-prep deactivation",
                       MaterialKind.CONDITION, source=METHODS+"; "+PROTOCOLSIO)
    stopped = graph.product("end_prepared_deactivated", "Deactivated end-prep mixture",
                            MaterialKind.MOLECULAR, state=prepared.state)
    graph.react("deactivate_end_prep", "Deactivate the end-prep reaction before pelleting",
                StepKind.QUENCHING, ((prepared,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),
                (stopped,), changes_molecule=False, source=METHODS+"; "+PROTOCOLSIO)
    graph.declare_reviewed_scope((heat.id, "deactivate_end_prep"), METHODS+"; "+PROTOCOLSIO)
    sre=graph.input("sre_buffer","Circulomics SRE buffer pelleting, 70% ethanol washes",MaterialKind.SELECTION,source=METHODS)
    prepared_clean=graph.product("end_prepared_clean","pelleted end-prepared DNA resuspended in elution buffer",
                                 MaterialKind.MOLECULAR,state=stopped.state)
    sre_waste=graph.product("end_prep_supernatant","end-prep reaction supernatant and ethanol washes",MaterialKind.WASTE)
    graph.react("end_prep_cleanup","Pellet DNA with SRE buffer and resuspend in elution buffer (LSK110 branch)",StepKind.CLEANUP,
                ((stopped,InputRole.TEMPLATE),(sre,InputRole.SELECTION)),(prepared_clean,sre_waste),source=METHODS)
    graph.discard(sre_waste,"supernatant after centrifugation at 10,000 g")
    equilibrate=graph.input("end_prep_equilibration", "Elution-buffer warming and cold hold",
                        MaterialKind.CONDITION, source=METHODS+"; "+PROTOCOLSIO)
    ligation_ready=graph.product("ligation_ready", "Resuspended and conditioned end-prepared DNA",
                                  MaterialKind.MOLECULAR, state=prepared_clean.state)
    graph.react("condition_end_prep", "Warm the resuspended DNA and hold cold before ligation",
                StepKind.THERMAL_TREATMENT,
                ((prepared_clean,InputRole.TEMPLATE),(equilibrate,InputRole.CONDITION)),
                (ligation_ready,), source=METHODS+"; "+PROTOCOLSIO)
    ligation_input = graph.product("ligation_dna_aliquot", "30 µL of conditioned end-prepared DNA",
                                   MaterialKind.MOLECULAR, state=ligation_ready.state)
    retained_stock = graph.product("ligation_dna_remainder", "End-prepared DNA outside the ligation aliquot",
                                   MaterialKind.MOLECULAR, state=ligation_ready.state)
    graph.react("allocate_ligation_dna", "Transfer the source's 30 µL DNA aliquot to ligation",
                StepKind.SPLIT, ((ligation_ready, InputRole.TEMPLATE),),
                (ligation_input, retained_stock), changes_molecule=False, source=METHODS+"; "+PROTOCOLSIO)
    graph.mark_terminal(Terminal(retained_stock.id, Disposition.UNRESOLVED,
                                 "Amount and fate of DNA remaining outside the selected aliquot are unassigned."))
    graph.declare_reviewed_scope(("allocate_ligation_dna",), METHODS+"; "+PROTOCOLSIO)
    adapter_view = amx_f_scene()
    adapter=graph.input("ont_adapter","SQK-LSK110 motor-loaded Adapter Mix F",
                        MaterialKind.ADAPTER, state=adapter_view, inferred=True,
                        source=ADAPTER_SOURCE)
    ligase=graph.input("adapter_ligase","Quick T4 DNA Ligase from NEBNext module E6056S",
                       MaterialKind.CATALYST,source=PROTOCOLSIO+"; "+METHODS)
    buffer_source = "Delegated ONT SQK-LSK110 genomic DNA guide, §5 Adapter ligation and clean-up"
    ligation_buffer = graph.input("ligation_buffer", "ONT Ligation Buffer (LNB)",
                                  MaterialKind.CONDITION, inferred=True, source=buffer_source)
    graph.declare_reviewed_scope((ligation_buffer.id,), buffer_source)
    library=graph.product("library","motor-adapted marked native-DNA library",
                          MaterialKind.LIBRARY, state=adapted_library(ligation_input.state, adapter.state))
    geometry=AdapterLigationGeometry.unavailable(
        "The actual ligation aliquot carries the E7546-derived recipient geometry: "
        "opposed 3′ dA overhangs and 5′ phosphates on the native duplex. The AMX-F "
        "sequence shown is an independent internal interval. Its ligating terminus, "
        "occupied recipient end, sealed junction and motor-bearing strand remain open.",
        ligation_input.state, adapter.state)
    graph.react("attach_motor_adapter","INFERRED adapter interval — ligate the SQK-LSK110 motor adapter",
                StepKind.LIGATION,
                ((ligation_input,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST),(ligation_buffer,InputRole.CONDITION)),
                (library,),geometry=geometry, source=METHODS+"; "+buffer_source)
    spin = graph.input("ligation_pellet_spin", "Centrifugation of the completed LSK110 ligation",
                       MaterialKind.CONDITION, source=METHODS)
    pellet = graph.product("ligation_pellet", "Adapted DNA pellet after centrifugation",
                           MaterialKind.MOLECULAR, state=library.state)
    initial_supernatant = graph.product("ligation_supernatant", "Removed ligation supernatant",
                                        MaterialKind.WASTE)
    graph.react("pellet_ligation", "Pellet the adapted DNA before washing", StepKind.CLEANUP,
                ((library, InputRole.TEMPLATE), (spin, InputRole.CONDITION)), (pellet, initial_supernatant),
                changes_molecule=False, source=METHODS)
    graph.discard(initial_supernatant, "Removed after pelleting the ligation reaction.")
    lfb = graph.input("lfb_wash", "Long Fragment Buffer for the two pellet washes",
                      MaterialKind.SELECTION, source=METHODS)
    washed = graph.product("washed_library_pellet", "Adapted DNA pellet retained after both LFB washes",
                            MaterialKind.MOLECULAR, state=pellet.state)
    washes = graph.product("removed_lfb_washes", "Removed Long Fragment Buffer washes", MaterialKind.WASTE)
    wash_spin = graph.input("lfb_wash_spin", "Brief centrifugation between LFB washes",
                            MaterialKind.CONDITION,source=METHODS)
    graph.react("library_cleanup", "Wash the adapted DNA pellet twice with LFB", StepKind.CLEANUP,
                ((pellet, InputRole.TEMPLATE), (lfb, InputRole.SELECTION), (wash_spin, InputRole.CONDITION)), (washed, washes),
                changes_molecule=False, source=METHODS)
    graph.discard(washes, "Separated from the retained DNA pellet.")
    elution_buffer = graph.input("post_ligation_eb", "Elution Buffer for the final pellet resuspension",
                                 MaterialKind.CONDITION, source=METHODS)
    library_clean = graph.product("library_clean", "Adapted library resuspended in Elution Buffer",
                                  MaterialKind.LIBRARY, state=washed.state)
    graph.react("resuspend_ligated_dna", "Resuspend the washed pellet and hold at 4 °C",
                StepKind.GENERIC, ((washed, InputRole.TEMPLATE), (elution_buffer, InputRole.CONDITION)),
                (library_clean,), changes_molecule=False, source=METHODS)
    graph.declare_reviewed_scope((spin.id, "pellet_ligation", wash_spin.id, elution_buffer.id, "resuspend_ligated_dna"), METHODS)
    selected = graph.product("selected_load", "500 ng of adapted host DNA selected for the initial load",
                             MaterialKind.MOLECULAR,state=library_clean.state)
    rest = graph.product("unloaded_library", "Library stock outside the initial loading allocation",
                         MaterialKind.MOLECULAR,state=library_clean.state)
    graph.react("allocate_load", "Select the initial LSK110 loading aliquot", StepKind.SPLIT,
                ((library_clean,InputRole.TEMPLATE),), (selected,rest),
                changes_molecule=False,source=METHODS)
    graph.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,
                                 "Stock outside this loading allocation. Subsequent reload allocations are unassigned."))
    flowcell = graph.input("minion_flowcell", "MinION v9.4 flow cell FLO-MIN106.1", MaterialKind.CONDITION,
                          source=METHODS)
    loaded = graph.product("loaded_library", "Initial flow-cell load of motor-adapted host DNA",
                            MaterialKind.LIBRARY,state=selected.state)
    graph.react("load_minion", "Load the selected host DNA on the MinION flow cell", StepKind.GENERIC,
                ((selected,InputRole.TEMPLATE),(flowcell,InputRole.CONDITION)), (loaded,),
                changes_molecule=False,source=METHODS)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=("Read 1",),
        read_uses={"Read 1": "Read the native DNA signal at variable length for base and modification calling."},
        limitation="SQK-LSK110 route. The Methods report EXP-WSH004 wash and reload every 24 h. "
                   "Nanopore translocation uses a motor-loaded adapter; exact loading mix and adapter junction remain open."))
    graph.annotate(Highlight("end_prep","Library branches named in the Methods",
        "The drawn path is the stated LSK110 method (2) with DNA pelleting cleanups, used for CTCF, H3K9me3 and their controls. "
        "Method (1), used for optimization and CENP-A/AlphaHOR-RES samples, follows SQK-LSK109 with EXP-NBD104/114 native barcode ligation "
        "(1 µg end-repaired DNA per barcode ligation, ligations at least 20 min, 3 µg pooled into the final ligation, LFB cleanup, 1 µg loaded). "
        "Native barcode bases and the PacBio SMRTbell Express 2.0/Sequel II comparison branch are not drawn.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    graph.annotate(Highlight("allocate_load", "Later Step 41 library QC reference",
        "Maslan et al. 2024, Step 41 option B, describes reserving a separate final-eluate "
        "sample for concentration and optional sizing before LSK110 loading. This later "
        "procedure serves as a reference. The amount of the 2022 QC sample remains unassigned."))
    graph.declare_reviewed_scope((
        "cells","dig_wash","permeabilize","primary_antibody","bind_antibody","pa_hia5",
        "target_hia5","sam","directed_methylation","extraction_condition","extract_dna",
        "end_prep_module","end_prep","sre_buffer","end_prep_cleanup",
        "end_prep_equilibration","condition_end_prep","ont_adapter","adapter_ligase","attach_motor_adapter","lfb_wash","library_cleanup","library_clean",
        "allocate_load","minion_flowcell","load_minion","loaded_library"),SOURCE)
    return graph.require_publishable()
