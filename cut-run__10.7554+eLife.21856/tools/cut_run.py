"""Source-owned CUT&RUN 2017 soluble-yeast branch."""
from __future__ import annotations
import sys
from os.path import commonprefix
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import PE_READ2_PRIMER, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry
from protocol_graph import (AnnotationSlot, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import role

TITLE="CUT&RUN — antibody-tethered MNase chromatin profiling"
NOTES="01_cut-run.html"
SOURCE='Defining source: <a href="https://doi.org/10.7554/eLife.21856">Skene &amp; Henikoff, <i>eLife</i> (2017)</a>, Methods and Appendix 2; library-preparation paragraph and its cited predecessors.'
SUMMARY=("An antibody tethers Protein A–MNase to native chromatin. This view selects the "
         "yeast soluble-fragment branch: stop digestion, release fragments, physically separate "
         "the supernatant, then extract DNA and prepare a sequencing library. The pellet has an optional QC route.")
CAVEAT=("The amplified product shows an inferred Read 1 adapter interval shared by the "
        "Illumina TruSeq and historical paired-end DNA adapter families named by the cited methods. "
        "The CUT&RUN source names a KAPA library kit, 8 or more PCR cycles and 25-base paired reads on HiSeq 2500. The period KR0961 guide lists adapters as separately supplied. "
        "The exact 2017 kit order, adapter junctions, PCR primer sites and index configuration remain open. "
        "The mammalian, total-DNA and high-salt variants are distinguished in source annotations.")
PAIRED_READ_CYCLES=25
LIBRARY_MIN_PCR_CYCLES=8
READ_LENGTHS={"Read 1":PAIRED_READ_CYCLES,"Read 2":PAIRED_READ_CYCLES}
ACQUIRED_ROLES=tuple(READ_LENGTHS)
SEQ_PRIMERS=()
SEQUENCING_ENDING="The source specifies 25 cycles paired-end on HiSeq 2500. Exact molecular primer sites and index-read acquisition are unassigned; no single-index eight-base shell is supplied by a shared recipe."
SEQUENCING_UNAVAILABLE="The selected 2017 adapter, physical oligos and complete ordered library are not assigned by this model. This is not accepted publication absence."
READ_SPECS=(sp.read_spec("Read 1",25,"released DNA from one end; exact primer boundary unassigned","include"),
            sp.read_spec("Read 2",25,"released DNA from the other end; exact primer boundary unassigned","include"),
            sp.read_spec("Index 1 (i7)",None,"acquisition, width, location and member unassigned","undetermined"),
            sp.read_spec("Index 2 (i5)",None,"acquisition, width, location and member unassigned","undetermined"))


def state(name: str, *parts: str) -> Construct:
    return Construct([role(part) for part in parts],name=name)


FRAGMENT = Segment("released CUT&RUN DNA fragment", "X" * 24, placeholder=True,
                   note="Schematic width; fragment length and sequence vary")
RELEASED_DNA=state("released CUT&RUN DNA","target-associated fragments, soluble background and optional spike-in DNA")
LIGATED_LIBRARY=state("adapter-ligated CUT&RUN DNA","unassembled ligation adapter region",
                      "released CUT&RUN fragment","unassembled opposite ligation adapter region")
READ1_INTERVAL = Segment("Shared Illumina Read 1 adapter interval", TRUSEQ_READ1, inferred=True)
READ2_COMMON_SUFFIX = commonprefix((PE_READ2_PRIMER[::-1], TRUSEQ_READ2[::-1]))[::-1]
READ2_OTHER_STRAND = Segment("Complement of the shared Read 2 primer suffix",
                             revcomp(READ2_COMMON_SUFFIX), inferred=True)
FINAL_LIBRARY = Construct([
    role("unassigned outer arm"), READ1_INTERVAL,
    role("released CUT&RUN fragment and unassigned junctions"),
    role("unassigned opposite adapter-to-insert boundary"), READ2_OTHER_STRAND,
    role("unassigned opposite outer arm"),
], name="Amplified CUT&RUN library")
FINAL_CAPTION = "INFERRED — shared comparator intervals on the two read-facing arms. Exact boundaries, primer stocks and indexes remain open."


def protocol_graph() -> ProtocolGraph:
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    nuclei=graph.input("nuclei","native yeast nuclei (selected bead-based branch)",MaterialKind.BIOLOGICAL,
                        primary=True,state=state("native yeast nuclei","chromatin in permeabilized nuclei"))
    bead_stock = graph.input("cona_beads", "Bio-Mag Plus Concanavalin A coated beads",
                             MaterialKind.MOLECULAR)
    activation_buffer = graph.input("cona_activation_buffer", "Appendix 2 HNT with calcium and manganese",
                                    MaterialKind.CONDITION)
    beads = graph.product("equilibrated_cona_beads", "Equilibrated ConA beads in HNT",
                          MaterialKind.SELECTION)
    spent_buffer = graph.product("cona_equilibration_waste", "Removed bead-equilibration liquid",
                                 MaterialKind.WASTE)
    graph.react("equilibrate_cona", "Equilibrate the ConA beads before adding nuclei",
                StepKind.CLEANUP, ((bead_stock, InputRole.TEMPLATE),
                                   (activation_buffer, InputRole.CONDITION)),
                (beads, spent_buffer), changes_molecule=False)
    graph.discard(spent_buffer, "Bead equilibration liquid outside the retained bead suspension.")
    antibody=graph.input("primary_antibody","target-specific primary antibody",MaterialKind.SELECTION)
    secondary=graph.input("secondary_antibody","secondary IgG for the selected mouse-antibody example",MaterialKind.SELECTION)
    mnase=graph.input("pa_mnase","Protein A–MNase",MaterialKind.CATALYST)
    tethered=graph.product("tethered_nuclei","washed antibody/pA–MNase nuclei",MaterialKind.MOLECULAR)
    immobilized = graph.product("immobilized_nuclei", "Concanavalin A bead-associated nuclei",
                                MaterialKind.MOLECULAR, state=nuclei.state)
    decanted = graph.product("cona_capture_supernatant", "Decanted nuclei-binding supernatant",
                             MaterialKind.WASTE)
    graph.react("immobilize_nuclei", "Bind nuclei to ConA beads and decant on a magnet",
                StepKind.AFFINITY_CAPTURE,
                ((nuclei, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (immobilized, decanted), changes_molecule=False)
    graph.discard(decanted, "The yeast Methods removes the non-retained liquid on a magnet.")
    targeting_wash = graph.input("targeting_wash_buffer", "HNT-Pi wash buffer", MaterialKind.SELECTION)
    bound = immobilized
    for key, reagent, port, kind, label, wash_label in (
        ("bind_primary", antibody, InputRole.SELECTION, StepKind.BINDING, "Bind the primary antibody",
         "Wash once after primary antibody binding"),
        ("bind_secondary", secondary, InputRole.SELECTION, StepKind.BINDING,
         "Bind the secondary antibody on the selected mouse-antibody route",
         "Wash once after secondary antibody binding"),
        ("bind_mnase", mnase, InputRole.CATALYST, StepKind.GENERIC,
         "Bind Protein A–MNase to the antibody-targeted nuclei",
         "Wash twice after Protein A–MNase binding"),
    ):
        prepared = graph.product(key + "_product", label + " preparation", MaterialKind.MOLECULAR)
        graph.react(key, label, kind,
                    ((bound, InputRole.TEMPLATE), (reagent, port)),
                    (prepared,), changes_molecule=False)
        bound = graph.product(key + "_washed", "Bead-associated nuclei after wash",
                              MaterialKind.MOLECULAR)
        wash = graph.product(key + "_wash_waste", "Removed HNT-Pi wash fraction", MaterialKind.WASTE)
        graph.react(key + "_wash", wash_label, StepKind.CLEANUP,
                    ((prepared, InputRole.TEMPLATE), (targeting_wash, InputRole.SELECTION)),
                    (bound, wash), changes_molecule=False)
        graph.discard(wash, "Removed at this targeting-stage wash; carryover remains unassigned.")
    digestion_buffer = graph.input("digestion_buffer", "Appendix 2 digestion buffer",
                                  MaterialKind.CONDITION)
    buffer_waste = graph.product("digestion_exchange_waste", "Removed digestion-buffer wash",
                                 MaterialKind.WASTE)
    graph.react("target_chromatin", "Wash and resuspend tethered nuclei in digestion buffer",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (digestion_buffer, InputRole.CONDITION)),
                (tethered, buffer_waste), changes_molecule=False)
    graph.discard(buffer_waste, "Removed during buffer exchange before calcium activation.")
    graph.declare_reviewed_scope(("cona_activation_buffer", "equilibrate_cona", "immobilize_nuclei", "bind_primary", "bind_secondary",
                                  "bind_mnase", "targeting_wash_buffer",
                                  "bind_primary_wash", "bind_secondary_wash", "bind_mnase_wash",
                                  "digestion_buffer"), SOURCE)
    aliquot_source = 'Published eLife v3, Appendix 2, Digestion'
    selected_timepoint = graph.product("selected_digest_aliquot",
                                       "One 150 µL time-point aliquot of tethered nuclei",
                                       MaterialKind.MOLECULAR)
    other_timepoints = graph.product("other_digest_aliquots", "Seven other time-point aliquots",
                                     MaterialKind.MOLECULAR)
    graph.react("allocate_timepoints", "Divide the nuclei suspension into eight time-point aliquots",
                StepKind.SPLIT, ((tethered, InputRole.TEMPLATE),),
                (selected_timepoint, other_timepoints), source=aliquot_source,
                changes_molecule=False)
    graph.mark_terminal(Terminal(
        other_timepoints.id, Disposition.UNRESOLVED,
        "Other time points undergo independent digestion. This branch follows one aliquot."))
    graph.declare_reviewed_scope(("allocate_timepoints",), aliquot_source)
    calcium=graph.input("calcium","2 mM CaCl2 added at 0°C in ice-water (Appendix 2 digestion step)",MaterialKind.CONDITION)
    cut=graph.product("cleaved_nuclei","digested nuclei before stopping/release",MaterialKind.MOLECULAR)
    graph.react("targeted_cleavage","Activate antibody-tethered MNase",StepKind.DIGESTION,
                ((selected_timepoint,InputRole.TEMPLATE),(mnase,InputRole.CATALYST),(calcium,InputRole.CONDITION)),(cut,))
    stop=graph.input("stop_buffer","equal-volume 2XSTOP: 200 mM NaCl, 20 mM EDTA, 4 mM EGTA, 50 ug/ml RNase A, 40 ug/ml glycogen",MaterialKind.CONDITION)
    rnase=graph.input("rnase_a","RNase A in the selected yeast STOP workflow",MaterialKind.CATALYST)
    spike=graph.input("spike_in_dna","heterologous spike-in carried in 2XSTOP: 5-50 pg/ml mononucleosome-sized DNA from crosslinked MNase-treated Drosophila chromatin (optional)",MaterialKind.MOLECULAR,
                       state=state("optional spike-in","heterologous DNA fragments"))
    stopped=graph.product("stopped_nuclei","quenched digest with optional DNA spike-in",MaterialKind.MOLECULAR)
    graph.react("stop_digest","Stop MNase with chelators; optional heterologous DNA is added here",StepKind.QUENCHING,
                ((cut,InputRole.TEMPLATE),(stop,InputRole.CONDITION),(rnase,InputRole.CATALYST),
                 (spike,InputRole.SPIKE_IN)),(stopped,))
    release=graph.input("release_condition","37°C for 20 min to let excised fragments leave the nuclei",MaterialKind.CONDITION)
    slurry=graph.product("released_slurry","released fragments plus residual nuclei",MaterialKind.MOLECULAR)
    graph.react("release","Allow excised fragments to enter the soluble phase",StepKind.THERMAL_TREATMENT,
                ((stopped,InputRole.TEMPLATE),(release,InputRole.CONDITION)),(slurry,),changes_molecule=False)
    separator=graph.input("fractionation","5 min 13,000 rpm spin at 4°C, then magnet stand",MaterialKind.SELECTION)
    soluble=graph.product("soluble_fraction","recovered supernatant",MaterialKind.MOLECULAR,state=RELEASED_DNA)
    pellet=graph.product("residual_pellet","residual bead/nuclear pellet",MaterialKind.MOLECULAR)
    graph.react("fractionate","Recover supernatant; retain the separate pellet for optional QC",StepKind.SELECTION,
                ((slurry,InputRole.TEMPLATE),(separator,InputRole.SELECTION)),(soluble,pellet),changes_molecule=False)
    pk=graph.input("proteinase_k","Proteinase K",MaterialKind.CATALYST)
    sds=graph.input("extraction_sds","Appendix 2 SDS contribution for deproteinization",MaterialKind.MOLECULAR)
    extraction=graph.input("extraction_conditions","70 °C for 10 minutes",MaterialKind.CONDITION)
    digest=graph.product("deproteinized_dna","Deproteinized supernatant mixture before extraction",
                         MaterialKind.MOLECULAR,state=RELEASED_DNA)
    graph.react("recover_dna","Treat soluble DNA with SDS and Proteinase K",StepKind.DEPROTEINIZATION,
                ((soluble,InputRole.TEMPLATE),(pk,InputRole.CATALYST),
                 (sds,InputRole.STRUCTURAL),(extraction,InputRole.CONDITION)),(digest,))
    extraction_scope=[]
    aqueous=digest
    for key,label,solvent in (
        ("phenol_extract","Transfer aqueous DNA from the phase-lock tube",
         "Phenol–chloroform–isoamyl alcohol"),
        ("chloroform_extract","Re-extract with chloroform and transfer the aqueous phase",
         "Chloroform"),
    ):
        reagent=graph.input(key+"_solvent",solvent,MaterialKind.MOLECULAR)
        spin=graph.input(key+"_spin","Phase-separation centrifugation",MaterialKind.CONDITION)
        retained=graph.product(key+"_aqueous","Transferred aqueous DNA",MaterialKind.MOLECULAR,
                               state=RELEASED_DNA)
        other=graph.product(key+"_excluded","Excluded nonaqueous fractions",MaterialKind.WASTE)
        graph.react(key,label,StepKind.EXTRACTION,((aqueous,InputRole.TEMPLATE),
                    (reagent,InputRole.STRUCTURAL),(spin,InputRole.CONDITION)),(retained,other))
        graph.discard(other,"Excluded during the source aqueous transfer.")
        aqueous=retained
        extraction_scope.extend((key,reagent.id,spin.id))
    ethanol = graph.input("precipitation_ethanol", "Ethanol for DNA precipitation",
                          MaterialKind.MOLECULAR)
    glycogen = graph.input("precipitation_glycogen", "Glycogen in the recovery tube",
                           MaterialKind.MOLECULAR)
    dna_pellet = graph.product("precipitated_dna", "Pelleted soluble DNA with carrier",
                               MaterialKind.MOLECULAR, state=RELEASED_DNA)
    waste = graph.product("precipitation_waste", "Removed precipitation supernatant",
                          MaterialKind.WASTE)
    graph.react("precipitate", "Add ethanol, chill and collect the DNA pellet",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (ethanol, InputRole.STRUCTURAL),
                (glycogen, InputRole.STRUCTURAL)), (dna_pellet, waste))
    graph.discard(waste, "Removed after pelleting the DNA.")

    wash_ethanol = graph.input("pellet_wash_ethanol", "100% ethanol wash",
                               MaterialKind.CONDITION)
    washed_dna = graph.product("washed_dna_pellet", "Washed soluble-DNA pellet",
                                MaterialKind.MOLECULAR, state=RELEASED_DNA)
    wash_waste = graph.product("pellet_wash_waste", "Removed ethanol wash",
                               MaterialKind.WASTE)
    graph.react("wash_dna_pellet", "Wash the pellet in ethanol and remove the wash",
                StepKind.CLEANUP, ((dna_pellet, InputRole.TEMPLATE), (wash_ethanol, InputRole.CONDITION)),
                (washed_dna, wash_waste))
    graph.discard(wash_waste, "Removed after washing the pellet.")

    recovery_source = "Skene and Henikoff, eLife 2017, Appendix 2, Extract supernatant DNA for libraries"
    dried = graph.product("dry_dna_pellet", "Air-dried soluble DNA pellet",
                          MaterialKind.MOLECULAR, state=washed_dna.state)
    graph.react("dry_dna_pellet_step", "Air-dry the washed DNA pellet",
                StepKind.GENERIC, ((washed_dna, InputRole.TEMPLATE),),
                (dried,), changes_molecule=False, source=recovery_source)
    graph.declare_reviewed_scope(("dry_dna_pellet_step",), recovery_source)
    resuspend = graph.input("precipitation_resuspend", "25 µL 0.1× TE8",
                            MaterialKind.CONDITION)
    recovered = graph.product("recovered_dna", "Recovered supernatant DNA for library preparation",
                              MaterialKind.MOLECULAR, state=RELEASED_DNA)
    graph.react("resuspend_dna", "Dissolve the dried pellet in TE",
                StepKind.GENERIC, ((dried, InputRole.TEMPLATE), (resuspend, InputRole.CONDITION)),
                (recovered,), changes_molecule=False)
    graph.declare_reviewed_scope(extraction_scope,SOURCE)
    pellet_conditions=graph.input("pellet_conditions","Separate Appendix 2 pellet workup beginning "
                                  "in 1× STOP without RNase or glycogen",MaterialKind.CONDITION)
    pellet_source = "Skene and Henikoff, eLife 2017, Appendix 2, optional pellet gel analysis"
    pellet_pk = graph.input("pellet_qc_proteinase", "Proteinase K for the separately handled bead pellet",
                            MaterialKind.CATALYST, source=pellet_source)
    digested_pellet = graph.product("digested_qc_pellet", "Deproteinized bead-pellet preparation",
                                    MaterialKind.MOLECULAR)
    graph.react("pellet_qc_extraction", "Optional — deproteinize the separate bead pellet",
                StepKind.DEPROTEINIZATION,
                ((pellet, InputRole.TEMPLATE), (pellet_pk, InputRole.CATALYST),
                 (pellet_conditions, InputRole.CONDITION)), (digested_pellet,), source=pellet_source)
    pellet_solvent = graph.input("pellet_qc_solvent", "Phenol–chloroform–isoamyl alcohol extraction",
                                 MaterialKind.CONDITION, source=pellet_source)
    aqueous_qc = graph.product("aqueous_qc_pellet_dna", "Aqueous DNA from the bead pellet",
                                MaterialKind.MOLECULAR)
    excluded_qc = graph.product("excluded_qc_phase", "Other extracted phases and bead material",
                                 MaterialKind.WASTE)
    graph.react("recover_pellet_qc_aqueous", "Transfer the separately extracted aqueous pellet fraction",
                StepKind.EXTRACTION, ((digested_pellet, InputRole.TEMPLATE),
                                      (pellet_solvent, InputRole.CONDITION)),
                (aqueous_qc, excluded_qc), changes_molecule=False, source=pellet_source)
    graph.discard(excluded_qc, "Excluded during the separate pellet workup.")
    carrier = graph.input("pellet_qc_carrier", "Glycogen added after the aqueous transfer",
                          MaterialKind.MOLECULAR, source=pellet_source)
    qc_conditions = graph.input("pellet_qc_recovery", "Ethanol precipitation, wash and TE recovery",
                                MaterialKind.CONDITION, source=pellet_source)
    qc = graph.product("recovered_pellet_qc_dna", "Optional recovered pellet DNA for gel analysis", MaterialKind.QC)
    excluded_qc = graph.product("excluded_qc_recovery", "Precipitation liquids and insoluble pellet debris",
                                 MaterialKind.WASTE)
    graph.react("recover_pellet_qc_dna", "Precipitate, wash and clear the analytical pellet DNA",
                StepKind.CLEANUP, ((aqueous_qc, InputRole.TEMPLATE), (carrier, InputRole.STRUCTURAL),
                                   (qc_conditions, InputRole.CONDITION)),
                (qc, excluded_qc), changes_molecule=False, source=pellet_source)
    graph.discard(excluded_qc, "Excluded while recovering the analytical DNA.")
    gel = graph.input("pellet_qc_gel", "Analytical agarose gel", MaterialKind.CONDITION,
                       source=pellet_source)
    profile = graph.product("pellet_qc", "Measured pellet DNA size distribution",
                             MaterialKind.QC)
    graph.react("measure_pellet_qc", "Run the optional pellet DNA gel",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (gel, InputRole.CONDITION)), (profile,),
                changes_molecule=False, source=pellet_source)
    graph.mark_terminal(Terminal(profile.id, Disposition.QC, "Optional analytical material."))
    graph.declare_reviewed_scope((pellet_pk.id, pellet_solvent.id, "recover_pellet_qc_aqueous",
                                  carrier.id, qc_conditions.id, "recover_pellet_qc_dna", gel.id,
                                  "measure_pellet_qc"), pellet_source)
    end_prep = graph.input("end_prep_mix", "KAPA Hyper Prep End Repair & A-Tailing mix",
                           MaterialKind.CATALYST)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(Construct((FRAGMENT,))),
                                  label="5′-phosphorylated CUT&RUN DNA with 3′ dA ends")
    tailed = graph.product("da_tailed_dna", "End-repaired and dA-tailed CUT&RUN DNA",
                           MaterialKind.MOLECULAR, state=tailed_view)
    graph.react("end_prep", "Repair the DNA ends and add 3′ dA in one kit reaction",
                StepKind.END_REPAIR,
                ((recovered, InputRole.TEMPLATE), (end_prep, InputRole.CATALYST)), (tailed,))

    adapter_view = Scene()
    core = Segment("unassigned library adapter duplex window", "X" * 8, placeholder=True)
    opposite = complement_segments([core])[0]
    dt = Segment("adapter 3′ dT", "T")
    adapter_view.strand("adapter strand", (core, dt), label="KAPA-compatible adapter end")
    adapter_view.anneal("opposite adapter strand", (opposite,), to="adapter strand",
                        pair=(opposite.name, core.name))
    adapter_view.overhang("adapter strand", dt.name, polarity="3-prime", owner="adapter")
    adapters = graph.input("library_adapters", "Library adapter stock with a 3′ dT ligating end",
                           MaterialKind.ADAPTER, state=adapter_view)
    ligase = graph.input("dna_ligase", "KAPA Hyper Prep DNA ligase", MaterialKind.CATALYST)
    # At the selected end the adapter 3′ dT can seal to the insert 5′ P.
    # The other backbone depends on the unassigned adapter strand chemistry.
    sealed = Scene()
    fragment = tailed.state.strands["top"].segs[0]
    sealed.strand("selected ligated strand", (core, dt, fragment),
                  label="INFERRED — selected adapter-to-insert seal")
    sealed.anneal("opposite adapter strand", (opposite,), to="selected ligated strand",
                  pair=(opposite.name, core.name))
    fragment_complement, insert_da = tailed.state.strands["bottom"].segs
    sealed.anneal("opposite insert strand", (fragment_complement, insert_da),
                  to="selected ligated strand", pair=(insert_da.name, dt.name))
    sealed.junction("selected ligated strand", dt.name, fragment.name,
                    text="Selected dT-to-insert junction")
    ligated = graph.product("adapter_ligated_dna", LIGATED_LIBRARY.name,
                            MaterialKind.MOLECULAR, state=sealed, inferred=True, source=SOURCE)
    graph.react("adapter_ligation", "Ligate adapters to the dA-tailed fragments",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapters.state,
                    statement="The cited KAPA Hyper Prep protocol specifies a duplex adapter "
                              "with a 3′ dT overhang complementary to the insert 3′ dA. "
                              "The inferred product shows one seal. The full stock and opposite backbone remain open."))
    post_ligation_source = "KAPA Hyper Prep KR0961 v5.16, section 3, conditional kit workup"
    post_ligation = graph.input("post_ligation_workup","Reference KAPA Pure Beads for post-ligation cleanup",
                                MaterialKind.SELECTION,source=post_ligation_source,inferred=True)
    retained_precursor = graph.product("retained_ligation_precursor","Conditional cleaned ligation product for PCR",
                                       MaterialKind.MOLECULAR,state=ligated.state,inferred=True)
    ligation_reject = graph.product("post_ligation_reject","Reference cleanup reject fractions",
                                    MaterialKind.WASTE)
    graph.react("recover_ligation_precursor","INFERRED — recover the ligated precursor before amplification",
                StepKind.CLEANUP,((ligated,InputRole.TEMPLATE),(post_ligation,InputRole.SELECTION)),
                (retained_precursor,ligation_reject),changes_molecule=False,source=post_ligation_source,
                reason="The June 2016 guide retains the bead-bound DNA before amplification. The study bead ratio, reagent identity and recovery remain unassigned.")
    graph.discard(ligation_reject,"Excluded in this reference workup.")
    graph.declare_reviewed_scope((post_ligation.id,"recover_ligation_precursor"),post_ligation_source)
    primer_source = "KAPA Hyper Prep KR0961 v5.16, section 4, conditional kit workup"
    primer_mix = graph.input("library_primer_mix", "KAPA Library Amplification Primer Mix reference",
                             MaterialKind.MOLECULAR, inferred=True, source=primer_source)
    forward = graph.product("library_forward_primer", "Forward PCR role in the reference mix",
                            MaterialKind.OLIGO, inferred=True)
    reverse = graph.product("library_reverse_primer", "Reverse PCR role in the same reference mix",
                            MaterialKind.OLIGO, inferred=True)
    graph.react("library_primer_components", "INFERRED — identify primer roles in the reference mix",
                StepKind.GENERIC, ((primer_mix, InputRole.STRUCTURAL),), (forward, reverse),
                changes_molecule=False, source=primer_source)
    graph.declare_reviewed_scope((primer_mix.id, "library_primer_components"), primer_source)
    ready_mix = graph.input("library_ready_mix", "KAPA HiFi HotStart ReadyMix in the KR0961 comparator",
                            MaterialKind.MOLECULAR, inferred=True, source=primer_source)
    polymerase = graph.product("library_polymerase", "Polymerase from the reference ReadyMix",
                                MaterialKind.CATALYST, inferred=True)
    nucleotides = graph.product("library_dntps", "Nucleotides from the same ReadyMix",
                                 MaterialKind.MOLECULAR, inferred=True)
    pcr_buffer = graph.product("library_pcr_buffer", "Buffer components from the same ReadyMix",
                               MaterialKind.CONDITION, inferred=True)
    graph.react("library_ready_mix_components", "Identify the components of one reference ReadyMix aliquot",
                StepKind.GENERIC, ((ready_mix, InputRole.TEMPLATE),),
                (polymerase, nucleotides, pcr_buffer), changes_molecule=False, source=primer_source)
    graph.declare_reviewed_scope((ready_mix.id, "library_ready_mix_components"), primer_source)
    carried_fragment = retained_precursor.state.strands["selected ligated strand"].segs[-1]
    final = Construct([
        role("unassigned outer arm"), READ1_INTERVAL,
        role("unassigned adapter-to-insert boundary"), carried_fragment,
        role("unassigned opposite adapter-to-insert boundary"), READ2_OTHER_STRAND,
        role("unassigned opposite outer arm"),
    ], name=FINAL_LIBRARY.name)
    library=graph.product("cut_run_library",final.name,MaterialKind.LIBRARY,state=final)
    run_source = "Skene and Henikoff, eLife v3, Library preparation, sequencing and data processing"
    amplification_program = graph.input(
        "library_amplification_cycles", f"At least {LIBRARY_MIN_PCR_CYCLES} amplification cycles for this soluble branch",
        MaterialKind.CONDITION, source=run_source)
    graph.declare_reviewed_scope((amplification_program.id,), run_source)
    graph.react("library_pcr","INFERRED — amplify the soluble-branch library",StepKind.PCR,
                ((retained_precursor,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
                 (nucleotides,InputRole.NUCLEOTIDES),(pcr_buffer,InputRole.CONDITION),
                 (amplification_program,InputRole.CONDITION)),(library,),
                geometry=PCRGeometry.unavailable(retained_precursor.state,
                    reason="The cited adapter families share the depicted interval in their amplified library products. The exact ordered PCR primers and first-copy pairing remain open."))
    cleanup_source = "KAPA Hyper Prep KR0961 v5.16, section 5, conditional workup"
    cleanup = graph.input("kit_pcr_cleanup", "Reference 1× bead cleanup, ethanol washes and aqueous elution",
                          MaterialKind.CONDITION, source=cleanup_source, inferred=True)
    purified = graph.product("purified_cut_run_library", "Soluble-branch library in the aqueous kit eluate",
                             MaterialKind.LIBRARY, state=library.state, inferred=True)
    rejected = graph.product("kit_pcr_cleanup_waste", "Removed supernatant, washes and beads", MaterialKind.WASTE)
    graph.react("purify_kit_library", "INFERRED — clean up the amplified DNA and retain the aqueous eluate",
                StepKind.CLEANUP, ((library, InputRole.TEMPLATE),(cleanup, InputRole.CONDITION)),
                (purified,rejected), changes_molecule=False, source=cleanup_source)
    graph.discard(rejected, "Separated during the referenced kit workup.")
    graph.declare_reviewed_scope(("kit_pcr_cleanup","purify_kit_library",purified.id), cleanup_source)
    instrument = graph.input("hiseq_2500", "Illumina HiSeq 2500 paired-end run",
                             MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("submitted_cut_run_library", "Soluble-branch library submitted for sequencing",
                              MaterialKind.LIBRARY,state=purified.state)
    graph.react("submit_cut_run_library", "Submit the recovered library for paired-end sequencing",
                StepKind.GENERIC, ((purified, InputRole.TEMPLATE),(instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, "submit_cut_run_library", submitted.id), run_source)
    graph.sequence(submitted,SequencingPlan(library=submitted.state,primers=(),acquired_roles=ACQUIRED_ROLES,
                   read_lengths=READ_LENGTHS,
                   read_uses={"Read 1": "released DNA from one fragment end",
                              "Read 2": "released DNA from the opposite fragment end"},
                   limitation=SEQUENCING_UNAVAILABLE))
    graph.annotate(Highlight("cut_run_library", "Human acquisition cross-check",
        "GEO GSM2247138 (SRX1963097), the human CTCF sample, records HiSeq 2500 paired 25 bp reads "
        "mapped to hg19 and separately to fly spike-in. Its Bowtie2 fragment-length thresholds are "
        "computational alignment settings. The separate K562 total-DNA protocol places AMPure "
        "selection before library construction."))
    graph.annotate(Highlight("fractionate","Other extraction branches are distinct",
        "Appendix 3 uses a separate K562 protocol with 4°C leaching or whole-reaction DNA extraction. "
        "Its Option B and the yeast total-DNA route use 0.5× AMPure, retain the SUPERNATANT and exclude bead-bound large DNA. "
        "Those physical-selection variants are not applied to this selected soluble yeast route."))
    graph.annotate(Highlight("library_pcr","Amplification preference is not physical discard",
        "The Methods library paragraph raises total-DNA samples to 14 PCR cycles, with adapter concentrations increased accordingly, to favor short-fragment amplification. "
        "Appendix 2 also notes some soluble high-MW DNA is not appreciably amplified. "
        "Neither statement proves physical removal of every long or background fragment; no analysis length bin is modeled as a discarded molecule."))
    graph.annotate(SourceDiscrepancy("fractionate", "Deposited total-DNA protocol label and body differ",
        (SourceClaim("eLife v3 Appendix 2, total-DNA paragraph", "Extract the total digestion reaction before negative AMPure selection."),
         SourceClaim("GSE84474_Cut-and-Run_total_DNA_protocol.rtf, complete body", "The file labeled total DNA instead instructs centrifugation and recovery of the supernatant before extraction and negative AMPure selection.")),
        "This page selects the article's soluble yeast branch; the deposited total-DNA file is not used to define whole-reaction extraction.",
        "Original article Appendix 2 and deposited GEO protocol, independently read.",
        "The filename/body difference remains unresolved; no typographical error is assumed.",
        slot=AnnotationSlot.BEFORE_WORKFLOW))
    graph.declare_reviewed_scope((
        "nuclei","cona_beads","primary_antibody","secondary_antibody","pa_mnase",
        "target_chromatin","calcium","targeted_cleavage","stop_buffer","rnase_a",
        "spike_in_dna","stop_digest","release_condition","release","fractionation",
        "fractionate","proteinase_k","extraction_sds","extraction_conditions","recover_dna",
        "precipitation_ethanol","precipitation_glycogen","precipitation_resuspend","precipitate",
        "precipitated_dna","pellet_wash_ethanol","washed_dna_pellet","pellet_wash_waste",
        "wash_dna_pellet","resuspend_dna",
        "pellet_conditions","pellet_qc_extraction",
        "end_prep_mix","end_prep","library_adapters",
        "dna_ligase","adapter_ligation","library_forward_primer","library_reverse_primer",
        "library_polymerase","library_pcr","cut_run_library"),SOURCE)
    return graph.require_publishable()
