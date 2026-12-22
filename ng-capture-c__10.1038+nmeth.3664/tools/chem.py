"""NG Capture-C native source-owned graph; accepted-manuscript Methods and published probe workbook."""
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import NEBNEXT_UNIVERSAL_PRIMER, P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRGeometry, PCRPrimer
from protocol_model import role
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal, Disposition)

TITLE="NG Capture-C — next-generation Capture-C"
NOTES = "01_ng_capture_c.html"
SOURCE='Davies et al., <a href="https://doi.org/10.1038/nmeth.3664">Nature Methods (2016)</a>; PMC4724891 accepted manuscript and Online Methods; published Supplementary Data probe workbook.'
SUMMARY="DpnII 3C contacts are sonicated and converted with NEBNext reagents and TruSeq indexed adapters, then selected by two rounds of biotin-probe hybridization, streptavidin capture and PCR from beads."
NEB_INDEX_REFERENCE = ("NEB E6000 manual §1.8A, E7335/E7500 oligo sets: an index-bearing primer "
                       "and a universal primer are added to adapter-ligated DNA.")
TRUSEQ_REFERENCE = ("Illumina Adapter Sequences, document 1000000002694 v00 (October 2015), "
                    "pp. 15–16 and 30–31")
CAVEAT = ("INFERRED: the Online Methods name TruSeq indices added in the first Herculase II PCR, "
          "before pooling, with NEBNext E7335/E7500 reagents. The page draws that PCR with the "
          "standard NEBNext Universal PCR Primer and the 6-base NEBNext index primer family of "
          "those single-index sets, and the ligated arms of the NEBNext adaptor they are used "
          "with; a ligated TruSeq adapter would carry the same Read 1 and Read 2 arms. "
          "The study does not print which index primer each library "
          "received, so the six index bases stay a placeholder. Roche does not print the sequences "
          "of its SeqCap EZ Post-LM-PCR Oligos 1 & 2, which are supplied as one tube; Figure 1a "
          "states only that this bead PCR primes from the P5 and P7 adapter sequences.")
SEQUENCING = ("INFERRED: standard single-index TruSeq-compatible library from the NEBNext "
              "E7335/E7500 primers. The study does not report index-read length.")
PCR_PRIMER_EXCEPTIONS = {
    **{
        f"post_capture_pcr_round{n}{suffix}": (
            "Figure 1a and Online Methods, Oligonucleotide Capture, p. 19 assign this bead "
            "PCR to the P5/P7 ends and name the SeqCap Post LM-PCR and KAPA branches. Roche's "
            "SeqCap EZ HyperCap guide v2.3, Chapter 7 Step 1, supplies Post-LM-PCR Oligos 1 & 2 "
            "in one tube and prints no sequence for either, so no bases can be assigned."
        )
        for n in (1, 2) for suffix in ("", "_parallel")
    },
}
HBA_PROBE="GATCCATGGTAGCACAGGGCAGCTAAGATGCAAGTCTGAAGGAGGAGTCTGGCGAGCTGCTCCTGCAGTTCCCTGGACCCAGAAGGATGAGCTAGCAGATTCACTTGAGCCAAAGGATTC"

def contact_parts():
 return (role("captured viewpoint fragment; native boundaries unassigned"),Segment("DpnII contact junction","GATC"),role("reporter fragment; native boundaries unassigned"))

def contact_scene():
 parts=contact_parts()
 sc=Scene.duplex(parts,unpaired=tuple(x.name+"'" for x in parts if x.is_role_token()))
 sc.junction("top",parts[0].name,parts[1].name,"proximity ligation; DpnII GATC junction")
 return sc

def truseq_end(*, sealed=False):
    """Local TruSeq ligating end, without assigning the full indexed stock."""
    core = Segment("Compatible TruSeq adapter stem", TRUSEQ_READ1[-13:-1], inferred=True)
    opposite = complement_segments([core])[0]
    dt = Segment("TruSeq 3′ dT", "T")
    insert = Segment("3C fragment end window", "X" * 12, placeholder=True)
    scene = Scene()
    scene.strand("adapter strand", (core, dt, insert) if sealed else (core, dt),
                 label="INFERRED — selected local seal" if sealed else "TruSeq ligation end")
    scene.anneal("opposite adapter strand", (opposite,), to="adapter strand",
                 pair=(opposite.name, core.name))
    if sealed:
        insert_da = Segment("3C fragment 3′ dA", "A")
        opposite_insert = complement_segments([insert])[0]
        scene.anneal("opposite 3C fragment strand", (opposite_insert, insert_da),
                     to="adapter strand", pair=(insert_da.name, dt.name))
        scene.junction("adapter strand", dt.name, insert.name,
                       text="Selected adapter dT-to-fragment seal")
    else:
        scene.overhang("adapter strand", dt.name, polarity="3-prime", owner="adapter")
    return scene


def independent_regions(label):
 sc=Scene()
 for name in ("viewpoint","proximal reporter"):
  sc.strand(name,[role(name+" chromatin DNA; native ends unassigned")],label=label)
 return sc

# A primer-borne index added by PCR implies an index-free ligation adapter. The
# NEBNext adaptor of the cited E7335/E7500 workflow leaves exactly the full Read 1
# arm and Read 2 minus its first two bases (NEB truncated design). A ligated TruSeq
# adapter would carry these same arms plus outer sequence; the primers bind the same sites.
READ2_SHARED = TRUSEQ_READ2[2:]
LIGATED_LIBRARY = Construct((
    Segment("Read 1 arm of the ligated adapter", TRUSEQ_READ1, "r1", inferred=True),
    *contact_parts(),
    Segment("Read 2 arm of the ligated adapter", revcomp(READ2_SHARED), "r2", inferred=True),
), name="Adapter-ligated contact fragment (NEBNext adaptor arms, inferred)")
SAMPLE_INDEX = Segment("6-base sample index", "N" * 6, "cbc", placeholder=True,
                       inferred=True, feature=feature(
                           "ngcapture_sample_index", "sample_index", "unknown"))
UNIVERSAL_PRIMER = PCRPrimer("NEBNext Universal PCR Primer", NEBNEXT_UNIVERSAL_PRIMER,
                             len(TRUSEQ_READ1), inferred=True)
INDEX_PRIMER = PCRPrimer("NEBNext index primer (6-base index)",
                         P7 + "N" * 6 + TRUSEQ_READ2, len(READ2_SHARED), inferred=True)
FINAL_LIBRARY = Construct((
    Segment("P5 end", P5[:-4], "p5", inferred=True),
    Segment("Read 1 site", TRUSEQ_READ1, "r1", inferred=True),
    *contact_parts(),
    Segment("Read 2 site", revcomp(TRUSEQ_READ2), "r2", inferred=True),
    SAMPLE_INDEX,
    Segment("P7 end", revcomp(P7), "p7", inferred=True),
), name="NG Capture-C indexed library with inferred NEBNext single-index arms")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"])


def probe_pool():
 sc=Scene()
 sc.strand("Hba-1 example",[Segment("source Hba-1 capture probe",HBA_PROBE)],label="published pool member example; viewpoint-specific",mod5="Biosg")
 sc.strand("other viewpoints",[role("other independently ordered pool members",length_bp=120)],label="separate probe population",mod5="Biosg")
 return sc

def captured_state(template):
 sc=Scene()
 sc.strand("captured library strand", list(template),
           label="representative retained library strand; captured orientation and probe footprint unassigned")
 sc.mark("captured library strand", template.segments[0].name, "P5-containing adapter region")
 sc.mark("captured library strand", template.segments[-1].name, "P7-containing adapter region")
 sc.strand("biotin capture probe", [Segment("source Hba-1 capture probe", HBA_PROBE)],
           label="Published Hba-1 probe, one example of a hybridizing pool member", mod5="Biosg")
 sc.note("biotin capture probe",
         "Noncovalent capture. The generic library drawing leaves the probe footprint and its overlap with this fragment unassigned.")
 return sc

SOURCE_METHODS = ("Online Methods of the accepted author manuscript, "
                  "PMC4724891 supplementary file NIHMS65861-supplement-01")
RESTRICTION_ENZYME = "DpnII"


def protocol_graph() -> ProtocolGraph:
    """NG Capture-C graph from the Online Methods (3C, library prep, two captures)."""
    source=SOURCE
    final=FINAL_LIBRARY
    graph=ProtocolGraph(TITLE,authority=source)
    fixed = graph.input("fixed_chromatin", "2% formaldehyde-fixed cells, lysed to nuclei",
                        MaterialKind.BIOLOGICAL,
                        state=independent_regions("formaldehyde-fixed chromatin; independent DNA regions"), primary=True)
    restriction = graph.input("primary_restriction_enzyme",
                              RESTRICTION_ENZYME, MaterialKind.CATALYST)
    digest_setting = graph.input("primary_digest_setting",
                                 "3 x 500 U DpnII, 37 °C, 16–24 h, after SDS/Triton X-100",
                                 MaterialKind.CONDITION, source=source)
    digested = graph.product(
        "restriction_fragments", "DpnII-digested fixed chromatin",
        MaterialKind.MOLECULAR,
        state=independent_regions("independent DpnII fragments in fixed chromatin"))
    graph.react("primary_digest", f"Digest fixed chromatin with {RESTRICTION_ENZYME}",
                StepKind.DIGESTION,
                ((fixed, InputRole.TEMPLATE),
                 (restriction, InputRole.CATALYST),
                 (digest_setting, InputRole.CONDITION)), (digested,))
    ligase = graph.input("proximity_ligase",
                         "high-concentration T4 DNA ligase (Thermo Scientific)",
                         MaterialKind.CATALYST)
    ligation_setting = graph.input("proximity_ligation_setting", "16 °C overnight",
                                   MaterialKind.CONDITION, source=source)
    inactivation = graph.input("dpnii_inactivation", "Heat-inactivate DpnII at 65 °C",
                               MaterialKind.CONDITION, source=source)
    contact_state=contact_scene()
    contact = graph.product("contact_product", "proximity-ligated 3C contact",
                            MaterialKind.MOLECULAR, state=contact_state)
    graph.react("proximity_ligation",
                "Proximity-ligate the DpnII restriction fragments",
                StepKind.PROXIMITY_LIGATION,
                ((digested, InputRole.TEMPLATE),
                 (ligase, InputRole.CATALYST), (inactivation, InputRole.CONDITION),
                 (ligation_setting, InputRole.CONDITION)), (contact,))
    proteinase = graph.input("crosslink_reversal",
                             "Proteinase K at 65 °C overnight, RNase, phenol-chloroform and ethanol precipitation",
                             MaterialKind.CONDITION)
    deproteinized = graph.product("deproteinized_3c_dna", "deproteinized 3C library DNA",
                                  MaterialKind.MOLECULAR, state=contact_state)
    graph.react("reverse_crosslinks", "Reverse cross-links and recover 3C DNA",
                StepKind.DEPROTEINIZATION,
                ((contact, InputRole.TEMPLATE),
                 (proteinase, InputRole.CONDITION)), (deproteinized,))
    sonication = graph.input("sonication",
                             "Covaris S220 sonication of 5 µg 3C DNA to about 200 bp",
                             MaterialKind.CONDITION)
    sonicated = graph.product("sonicated_3c_dna", "sonicated 3C DNA",
                              MaterialKind.MOLECULAR, state=deproteinized.state)
    graph.react("sonicate", "Sonicate recovered 3C DNA", StepKind.FRAGMENTATION,
                ((deproteinized, InputRole.TEMPLATE),
                 (sonication, InputRole.CONDITION)), (sonicated,))
    repair = graph.input("end_repair_enzymes", "NEBNext end-repair reagents",
                         MaterialKind.CATALYST)
    parts = contact_parts()
    blunt = Scene.duplex(parts, unpaired=tuple(x.name + "'" for x in parts if x.is_role_token()),
                         label="Blunt fragment ends", mod5="P", mod3="OH")
    repaired = graph.product("end_repaired_dna", "end-repaired sonicated 3C DNA",
                             MaterialKind.MOLECULAR, state=blunt)
    graph.react("end_repair", "End-repair sonicated 3C DNA", StepKind.END_REPAIR,
                ((sonicated, InputRole.TEMPLATE),
                 (repair, InputRole.CATALYST)), (repaired,))
    prep_source = ("Davies et al. Supplementary Methods, Addition of Sequencing Adaptors, p. 18; "
                   "NEBNext E6000 manufacturer protocol §§1.2 and 1.4")
    def recover_prepared_dna(key, substrate, label):
        beads = graph.input(key + "_beads", "AMPure XP following source-stated cleanup ratio",
                            MaterialKind.SELECTION, source=prep_source)
        eluate = graph.product(key + "_eluate", label, MaterialKind.MOLECULAR, state=substrate.state,
                               inferred=True)
        removed = graph.product(key + "_removed", "Separated purification fractions", MaterialKind.WASTE)
        graph.react(key, "INFERRED inherited cleanup — " + label, StepKind.CLEANUP,
                    ((substrate,InputRole.TEMPLATE),(beads,InputRole.SELECTION)), (eluate,removed),
                    changes_molecule=False, source=prep_source,
                    reason="Cleanup placement follows the guide; the study gives the cleanup ratio collectively.")
        graph.discard(removed, "Outside the recovered DNA eluate.")
        graph.declare_reviewed_scope((beads.id,key),prep_source)
        return eluate

    repaired = recover_prepared_dna("recover_end_repair", repaired, "Recover the end-repaired duplex")
    tailing = graph.input("a_tailing_enzyme", "NEBNext dA-tailing reagents",
                          MaterialKind.CATALYST)
    tailed_state=dA_tailed_scene(EndPreparedDuplex(Construct(contact_parts(),name="end-repaired 3C fragment"),five_prime_phosphate=True,three_prime_overhang="A"),"dA-tailed source 3C fragment; terminal phosphate derived")
    tailed = graph.product("da_tailed_dna", "dA-tailed 3C DNA",
                           MaterialKind.MOLECULAR, state=tailed_state)
    graph.react("da_tail", "Add one 3-prime dA to each end", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE),
                 (tailing, InputRole.CATALYST)), (tailed,))
    tailed = recover_prepared_dna("recover_datailed_dna", tailed, "Recover the dA-tailed duplex")
    adapter_stock = truseq_end()
    adapters = graph.input("illumina_adapters", "Illumina TruSeq sequencing adapters",
                           MaterialKind.ADAPTER, state=adapter_stock)
    adapter_ligase = graph.input("adapter_ligase", "NEBNext adapter-ligation reagents",
                                 MaterialKind.CATALYST)
    adapted = graph.product("adapter_ligated_dna", "adapter-ligated 3C DNA",
                            MaterialKind.MOLECULAR, state=LIGATED_LIBRARY)
    graph.react("adapter_ligation", "Ligate TruSeq adapters",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE),
                 (adapters, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapters.state,
                    statement="The TruSeq-compatible terminal stem positions the adapter 3′ dT against the "
                              "NEBNext-prepared 3′ dA. Complete starting arms and the opposite seal remain open."))
    graph.annotate(DetailView(
        "adapter_ligation", "INFERRED — selected adapter-to-fragment seal",
        "This local view joins the adapter 3′ dT to the fragment 5′ phosphate. "
        "The study does not print its adapter stock, so only the shared TruSeq stem and dT are drawn.",
        truseq_end(sealed=True),
    ))
    prep_beads = graph.input("post_ligation_beads", "AMPure XP, 1:1.8 sample-to-beads",
                             MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_adapter_ligated_dna", "Recovered adapter-ligated 3C DNA",
                            MaterialKind.MOLECULAR, state=adapted.state)
    prep_excluded = graph.product("post_ligation_excluded", "Material excluded during cleanup",
                                 MaterialKind.WASTE)
    graph.react("post_ligation_cleanup", "Recover ligated DNA before indexing", StepKind.CLEANUP,
                ((adapted, InputRole.TEMPLATE), (prep_beads, InputRole.SELECTION)),
                (cleaned, prep_excluded))
    graph.discard(prep_excluded, "Excluded during AMPure cleanup; composition is unassigned.")
    graph.declare_reviewed_scope(("post_ligation_cleanup", prep_beads.id),
                                 "Supplementary Methods, Addition of Sequencing Adaptors; "
                                 "NEBNext E6000 manufacturer protocol §1.6")
    graph.annotate(DetailView("post_ligation_cleanup", "INFERRED — cleanup placement",
                              "E6000 §1.6 places a cleanup after ligation. The study supplement "
                              "gives the bead ratio for its cleanups collectively.", state=cleaned.state))
    polymerase = graph.input("pcr_polymerase", "Herculase II PCR kit (Agilent)",
                             MaterialKind.CATALYST, source=prep_source)
    index_cycles = graph.input("index_pcr_cycles", "6–8 cycles during sample indexing",
                                MaterialKind.CONDITION, source=prep_source)
    graph.declare_reviewed_scope((index_cycles.id,), prep_source)
    forward = graph.input("index_forward_primer", "NEBNext Universal PCR Primer (inferred)",
                          MaterialKind.OLIGO, inferred=True, source=NEB_INDEX_REFERENCE,
                          state=Construct((Segment("NEBNext Universal PCR Primer",
                                                   NEBNEXT_UNIVERSAL_PRIMER, inferred=True),),
                                          name="NEBNext Universal PCR Primer"))
    reverse = graph.input("index_reverse_primer", "NEBNext 6-base index primer (inferred)",
                          MaterialKind.OLIGO, inferred=True, source=NEB_INDEX_REFERENCE,
                          state=Construct((Segment("P7 tail", P7, inferred=True),
                                           Segment("6-base index", "N" * 6, placeholder=True,
                                                   inferred=True),
                                           Segment("Read 2 primer body", TRUSEQ_READ2,
                                                   inferred=True)),
                                          name="NEBNext index primer"))
    indexed = graph.product("indexed_library", "indexed 3C library",
                            MaterialKind.MOLECULAR, state=final)
    graph.react("index_pcr", "Index and amplify the 3C library", StepKind.PCR,
                ((cleaned, InputRole.TEMPLATE),
                 (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST),(index_cycles, InputRole.CONDITION)),
                (indexed,), source=prep_source, geometry=PCRGeometry.exact(
                    cleaned.state, UNIVERSAL_PRIMER, INDEX_PRIMER, statement=(
                        "INFERRED — the study adds TruSeq indices by Herculase II PCR with the "
                        "NEBNext E7335/E7500 sets, whose Universal and index primers anneal to "
                        "the Read 1 and Read 2 arms.")))
    graph.annotate(DetailView(adapted.id, "Indexing starts from the ligated 3C fragment",
                              "The ligated arms carry the Read 1 and Read 2 sequences used by the "
                              "index PCR. " + NEB_INDEX_REFERENCE,
                              state=adapted.state))

    beads = graph.input("streptavidin_beads",
                        "M270 streptavidin beads",
                        MaterialKind.SELECTION)
    lm_forward = graph.input("post_capture_primer_1",
                             "Roche Post-LM-PCR Oligo 1, P5 end (Roche does not print its sequence)",
                             MaterialKind.OLIGO)
    lm_reverse = graph.input("post_capture_primer_2",
                             "Roche Post-LM-PCR Oligo 2, P7 end (Roche does not print its sequence)",
                             MaterialKind.OLIGO)
    multiplex_source = "Davies et al. publisher Online Methods, Multiplexed library capture"
    peers = graph.input("other_indexed_libraries", "Independently prepared and differently indexed 3C libraries",
                        MaterialKind.LIBRARY, source=multiplex_source)
    template = graph.product("indexed_capture_pool", "Multiplexed indexed 3C libraries for first capture",
                             MaterialKind.MOLECULAR, state=indexed.state)
    graph.react("pool_indexed_libraries", "Pool distinct indexed 3C libraries before the first capture",
                StepKind.POOL, ((indexed, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (template,), changes_molecule=False, source=multiplex_source)
    graph.declare_reviewed_scope((peers.id, "pool_indexed_libraries"), multiplex_source)
    for n, hours in ((1, "64–72 h"), (2, "24 h")):
        probes = graph.input(f"capture_oligo_round{n}",
                             f"5′-biotinylated 120-nt viewpoint capture oligo pool, round {n}",
                             MaterialKind.OLIGO,state=probe_pool())
        blockers = graph.input(
            f"hybridization_blockers_round{n}",
            "COT DNA, NimbleGen HE universal and index-specific blocking oligos, NimbleGen hybridization buffer",
            MaterialKind.CONDITION)
        hybridization_setting = graph.input(f"hybridization_setting_round{n}",
                                            f"13 pmol probe pool; hybridize at 47 °C for {hours}", MaterialKind.CONDITION,
                                            source=multiplex_source)
        graph.declare_reviewed_scope((hybridization_setting.id,), multiplex_source)
        hybrid = graph.product(f"capture_hybrid_round{n}",
                               f"round-{n} library hybridized to biotinylated probes",
                               MaterialKind.MOLECULAR, state=captured_state(template.state))
        substrate = "the indexed library" if n == 1 else "the first-capture products"
        graph.react(f"capture_hybridization_round{n}",
                    f"Denature and hybridize {substrate} to round-{n} viewpoint probes",
                    StepKind.HYBRIDIZATION,
                    ((template, InputRole.TEMPLATE),
                     (probes, InputRole.STRUCTURAL),
                     (blockers, InputRole.CONDITION), (hybridization_setting, InputRole.CONDITION)), (hybrid,))
        bound = graph.product(f"capture_round{n}", f"round-{n} streptavidin-bead-bound library",
                              MaterialKind.MOLECULAR, state=hybrid.state)
        reject = graph.product(f"capture_round{n}_reject", f"uncaptured round-{n} library",
                               MaterialKind.WASTE)
        graph.react(f"capture_round{n}_step",
                    f"Round-{n} streptavidin pull-down",
                    StepKind.AFFINITY_CAPTURE,
                    ((hybrid, InputRole.TEMPLATE),
                     (beads, InputRole.SELECTION)), (bound, reject))
        graph.discard(reject, "Unbound supernatant from bead capture.")
        wash_scope = []
        for number, buffer in enumerate(
            ("warmed Wash Buffer I", "warm Stringent Wash Buffer", "warm Stringent Wash Buffer",
             "Wash Buffer I", "Wash Buffer II", "Wash Buffer III"), start=1,
        ):
            step = f"capture_round{n}_wash_{number}"
            stock = graph.input(step + "_buffer", f"SeqCap EZ {buffer}", MaterialKind.SELECTION)
            if "Stringent" in buffer:
                warm = graph.input(step + "_setting", "Stringent wash at 47 °C",
                                   MaterialKind.CONDITION, source=source)
                graph.declare_reviewed_scope((warm.id,), source)
            retained = graph.product(step + "_retained", f"Captured library retained after wash {number}",
                                     MaterialKind.MOLECULAR, state=bound.state)
            waste = graph.product(step + "_waste", "Separated bead-wash supernatant", MaterialKind.WASTE)
            graph.react(step, f"Wash the round-{n} captured beads with {buffer} (wash {number})",
                        StepKind.CLEANUP,
                        ((bound, InputRole.TEMPLATE), (stock, InputRole.SELECTION),
                         *(((warm, InputRole.CONDITION),) if "Stringent" in buffer else ())),
                        (retained, waste),
                        changes_molecule=False)
            graph.discard(waste, "Physical wash supernatant.")
            wash_scope.extend((step, stock.id))
            bound = retained
        water = graph.input(f"capture_round{n}_resuspension_water", "PCR-grade water",
                            MaterialKind.CONDITION)
        suspended = graph.product(f"capture_round{n}_resuspended", "Washed capture beads for PCR",
                                  MaterialKind.MOLECULAR, state=bound.state)
        resuspend = f"resuspend_capture_round{n}"
        graph.react(resuspend, f"Resuspend the round-{n} beads for amplification", StepKind.GENERIC,
                    ((bound, InputRole.TEMPLATE), (water, InputRole.CONDITION)), (suspended,),
                    changes_molecule=False)
        graph.declare_reviewed_scope((*wash_scope, water.id, resuspend), source)
        bound = suspended
        last = n == 2
        lm_polymerase = graph.input(
            f"round{n}_post_capture_pcr_mix",
            "SeqCap EZ Post-Capture LM-PCR master mix or KAPA accessory kit v2 mix",
            MaterialKind.CATALYST, source=source)
        capture_cycles = graph.input(f"round{n}_post_capture_cycles",
                                     "18 cycles with SeqCap EZ mix or 14 with KAPA accessory kit v2",
                                     MaterialKind.CONDITION, source=source)
        graph.declare_reviewed_scope((lm_polymerase.id,capture_cycles.id), source)
        primary = graph.product(f"capture_round{n}_pcr_aliquot", f"One round-{n} bead-PCR contribution",
                                MaterialKind.MOLECULAR, state=bound.state)
        parallel = graph.product(f"capture_round{n}_parallel_beads",
                                 f"Remaining round-{n} bead-PCR contributions",
                                 MaterialKind.MOLECULAR, state=bound.state)
        split = f"allocate_capture_round{n}_pcr"
        graph.react(split, f"Allocate washed beads among the parallel round-{n} PCRs",
                    StepKind.SPLIT, ((bound, InputRole.TEMPLATE),), (primary, parallel),
                    changes_molecule=False, source=multiplex_source)
        graph.declare_reviewed_scope((split,), multiplex_source)
        recovered_parts = []
        for suffix, portion in (("", primary), ("_parallel", parallel)):
            well_id = f"{n}{suffix}"
            captured = portion.state.strands["captured library strand"]
            copied = Construct(captured.segs, name=f"Representative copied round-{n} captured DNA")
            amplified = graph.product(f"capture_round{well_id}_amplified",
                                      f"Round-{n} PCR products from the selected bead contribution",
                                      MaterialKind.MOLECULAR, state=copied)
            pcr_id = f"post_capture_pcr_round{well_id}"
            graph.react(pcr_id, f"Amplify round-{n} captured material from the allocated beads",
                        StepKind.PCR,
                        ((portion, InputRole.TEMPLATE), (lm_forward, InputRole.STRUCTURAL),
                         (lm_reverse, InputRole.STRUCTURAL), (lm_polymerase, InputRole.CATALYST),
                         (capture_cycles, InputRole.CONDITION)),
                        (amplified,), source=source,
                        geometry=PCRGeometry.unavailable(
                            portion.state, reason="The washed bead aliquot is the PCR template. "
                            "Figure 1a places amplification at P5 and P7. The represented copy preserves "
                            "both fixed arms and its sample index. Roche does not print the "
                            "Post-LM-PCR Oligo sequences, so their footprints cannot be drawn."))
            cleanup_id = f"post_capture_cleanup_{well_id}"
            cleanup_beads = graph.input(cleanup_id + "_beads", "AMPure XP", MaterialKind.SELECTION)
            recovered = graph.product(f"capture_round{well_id}_eluate",
                                      f"Recovered round-{n} amplified DNA",
                                      MaterialKind.MOLECULAR, state=amplified.state)
            excluded = graph.product(cleanup_id + "_excluded", "Fractions not recovered in the eluate",
                                      MaterialKind.WASTE)
            graph.react(cleanup_id, f"Recover round-{n} PCR products with AMPure",
                        StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                           (cleanup_beads, InputRole.SELECTION)),
                        (recovered, excluded))
            graph.discard(excluded, "Excluded during AMPure cleanup; class-specific recovery is unassigned.")
            graph.declare_reviewed_scope((cleanup_id, cleanup_beads.id), source)
            if suffix:
                graph.declare_reviewed_scope((pcr_id,), source)
            recovered_parts.append(recovered)
        template = graph.product("sequencing_library" if last else "second_capture_input",
                                 "Combined second-capture library for sequencing" if last
                                 else "Combined first-capture products for a single recapture",
                                 MaterialKind.LIBRARY if last else MaterialKind.MOLECULAR, state=recovered_parts[0].state)
        pool_id = f"pool_capture_round{n}_pcr"
        graph.react(pool_id, f"Combine the recovered round-{n} PCR products",
                    StepKind.POOL, tuple((stock, InputRole.TEMPLATE) for stock in recovered_parts),
                    (template,), changes_molecule=False, source=multiplex_source if not last else source)
        graph.declare_reviewed_scope((pool_id,), multiplex_source if not last else source)
    graph.sequence(template, SequencingPlan(template.state, SEQ_PRIMERS,
        acquired_roles=("Read 1", "Read 2"), limitation=SEQUENCING))
    graph.declare_reviewed_scope(("fixed_chromatin","primary_restriction_enzyme","primary_digest","proximity_ligase","proximity_ligation","crosslink_reversal","reverse_crosslinks","sonication","sonicate","end_repair_enzymes","end_repair","a_tailing_enzyme","da_tail","illumina_adapters","adapter_ligase","adapter_ligation","pcr_polymerase","index_forward_primer","index_reverse_primer","index_pcr","streptavidin_beads","post_capture_primer_1","post_capture_primer_2","capture_oligo_round1","hybridization_blockers_round1","capture_hybridization_round1","capture_round1_step","post_capture_pcr_round1","capture_oligo_round2","hybridization_blockers_round2","capture_hybridization_round2","capture_round2_step","post_capture_pcr_round2","sequencing_library"),source)
    graph.declare_reviewed_scope((inactivation.id, digest_setting.id, ligation_setting.id), source)
    graph.declare_reviewed_scope(("adapter_ligated_dna", "indexed_library"),
                                 TRUSEQ_REFERENCE)
    return graph.require_publishable()


def oligos():
 return (oligo("Published Hba-1 viewpoint probe example (Supplementary Data, oligo sheet row94)",[Segment("Hba-1 probe",HBA_PROBE)],five="5′-/5Biosg/-"),)
