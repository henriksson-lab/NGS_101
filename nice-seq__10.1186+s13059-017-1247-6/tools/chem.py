"""Protocol-owned source, oligos, workflow and reaction graph."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature
import illumina as il
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp
from protocol_graph import DepositedReadLayout, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene, ligation_product_scene


HISTORICAL_ADAPTER = (
    "NEB E7370 v4.0 (June 2016), §1.2, and NEB E7335 2016 manual, Figure 1 and p. 5 "
    "(NEBNext Adaptor for Illumina E7337A)."
)


def historical_adapter_junction(substrate):
    """Illustrate the cohesive end for the named kit's recommended adaptor."""
    hairpin = il.NEBNEXT_HAIRPIN_MODEL
    insert, adenine = substrate.strands["top"].segs
    thymine = Segment("candidate adaptor 3′ dT", hairpin.overhang_3, inferred=True)
    stem_3 = Segment("candidate adaptor 3′ stem", hairpin.right_stem, inferred=True)
    stem_5 = Segment("candidate adaptor 5′ stem", hairpin.left_stem, inferred=True)
    pairing = Scene()
    pairing.strand("fragment", [insert, adenine], label="dA-tailed genomic DNA")
    pairing.anneal("adaptor", [stem_3, thymine], to="fragment",
                   pair=(thymine.name, adenine.name), label="INFERRED NEBNext adaptor end")
    donor = pairing.ligation_end("adaptor", thymine.name, kind="cohesive", polarity="3-prime")
    recipient = next(end for end in substrate.overhangs if end.strand == "top")
    sealed = ligation_product_scene(
        Construct([stem_3, thymine, insert, adenine, stem_5]), insert.name, adenine.name,
        label="INFERRED regional junctions for the recommended NEBNext adaptor")
    return pairing, sealed, (donor, recipient)


PCR_SOURCE = (
    "NEB E7370 v4.0 (June 2016), §§1.2 and 1.4; NEB E7335 v3.1 (April 2016), pp. 5, 7–8; "
    "Ponnaluri et al. 2017, NicE-seq library construction; ENA SRR5453766 paired read-through."
)
ARCHIVE_URL = "https://www.ebi.ac.uk/ena/browser/view/SRR5453766"
DEPOSIT = DepositedReadLayout("SRR5453766", (("Read 1", 76), ("Read 2", 76)), ARCHIVE_URL)
UNIVERSAL = Construct((
    Segment("P5 continuation", il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
    Segment("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
), name="Inferred NEBNext universal PCR primer")
INDEXED = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("Sample index", "TGGTCA", "cbc", inferred=True,
            feature=feature("nice.srr5453766.i7", "sample_index", "fixed")),
    Segment("Read 2 arm", il.TRUSEQ_READ2, "r2", inferred=True),
), name="Inferred NEBNext Index 4 PCR primer")


def library_reference():
    """Compute the compatible PCR daughters from a hypothetical opened adapter strand."""
    opened = il.NEBNEXT_USER_OPENED
    insert = Segment("copied genomic DNA", "X" * 22, placeholder=True)
    tail = Segment("ligation-derived dA", "A", inferred=True)
    template = Construct((
        Segment("5′ adapter arm", opened.right_arm, "r1", inferred=True),
        insert, tail,
        Segment("3′ adapter arm after loop opening", opened.left_arm, "r2", inferred=True),
    ), name="Conditional opened NEBNext template")
    indexed = PrimerExtension(template, INDEXED, len(opened.left_arm) + 1,
                              "Indexed PCR adds i7 and P7 after adapter opening.")
    universal = PrimerExtension(indexed.product(), UNIVERSAL, len(opened.right_arm),
                                "Universal PCR adds P5 to the reciprocal daughter.")
    library = Construct((
        *UNIVERSAL.segments, insert, tail,
        Segment("completed Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True),
        *complement_segments(INDEXED.segments[:2]),
    ), name="Inferred HCT116 NicE-seq library")
    if not PrimerExtension.matches_reference(universal.product(), library):
        raise ValueError("The two compatible PCR copies must supply both HCT116 library arms")
    return library, indexed, universal


USER_SOURCE = (
    "NEB E7370 v4.0 (June 2016), §§2.4–2.5: USER is added to the ligation mixture before cleanup "
    "when NEBNext hairpin adaptors are used. NicE-seq Methods name the E7370S adaptor and capture "
    "the ligation product without further purification; they do not mention USER."
)
BEAD_RESUSPENSION_UL = 40
PCR_ALIQUOT_UL = 4
BEAD_REMAINDER_UL = BEAD_RESUSPENSION_UL - PCR_ALIQUOT_UL

FINAL_LIBRARY, INDEX_COPY, UNIVERSAL_COPY = library_reference()
SEQ_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "R2", "I1"))
ACQUIRED_ROLES = ("Read 1", "Read 2")
TITLE = 'NicE-seq — nick-translation labelling of accessible chromatin'
NOTES = '01_nice_seq.html'
SOURCE = '<a href="https://doi.org/10.1186/s13059-017-1247-6">Ponnaluri et al., Genome Biology (2017)</a>; downstream library reagents from the named NEBNext Ultra DNA E7370 kit.'
SUMMARY = ('Nt.CviPII nicks accessible chromatin, where DNA polymerase I introduces biotin-labelled '
           'bases. The standard preparation ligates adapters to sheared fragments and then enriches '
           'the labelled DNA on streptavidin for library PCR.')
CAVEAT = ("<b>Published article/deposit differences.</b> The article Methods specify "
          "10 U DNA polymerase I, overnight SDS/proteinase K treatment at 65°C, and "
          "0.05% Triton X-100 in B&W washes. The authors' GSE97889 NicE-seq sample "
          "extraction metadata, including GSM2579632, instead specify 50 U, 1 hour, "
          "and 0.005%, respectively. The model retains the shared operations without "
          "assigning universal amounts, duration or detergent concentration. Whether "
          "these differences reflect run variants or transcription errors remains unresolved. "
          "<b>INFERRED accessible-site example.</b> The CCA motif illustrates the documented "
          "Nt.CviPII nick and possible nick-translation tract. The genomic coordinates, "
          "tract length and biotin occupancy remain open. "
          "The deposited HCT116 read-through supports the two insert-facing read arms and "
          "the sequence between the Read 2 arm and the start of P7. The historical NEBNext "
          "orders support the inferred terminal continuations.")
FINAL_CAPTION = "Inferred HCT116 library for GSM2579632, with a six-base sample index and modelled Read 1 and Read 2 contacts."
SEQUENCING_ENDING = (
    "The SRR5453766 sample contained 76-base paired archive reads. Read-through supports the "
    "opposite read arms, TGACCA, and part of each outer arm. The distal P5 and P7 bases are "
    "inferred from the compatible NEBNext primer orders. The Methods do not mention the USER "
    "opening step, the oligo stock, instrument cycles or whether an index read was acquired."
)


def cellular_residuals(sc):
    sc.strand("rna",[role("independent cellularRNA orstage-dependenthydrolysates")],label="RNA-derived population")
    sc.strand("protein",[role("independent associatedproteins orproteolysisproducts")],label="protein-derived population")


def sample_state(label):
    sc=Scene();sc.strand("dna",[role(label)],label="native original DNA; pairing/ends unassigned")
    cellular_residuals(sc)
    return sc


def accessible_site(*, stage):
    """Regional CCA example for the source Nt.CviPII / Pol I labeling reaction."""
    left = Segment("upstream genomic DNA", "X" * 11, placeholder=True)
    site = Segment("representative Nt.CviPII CCA site", "CCA", inferred=True)
    right = Segment("downstream genomic DNA", "X" * 11, placeholder=True)
    if stage == "nicked":
        sc = Scene()
        sc.strand("upstream", [left], label="INFERRED nick upstream terminus", mod3="OH")
        sc.anneal("template", complement_segments([left, site, right]), to="upstream",
                  pair=(left.name + "'", left.name), label="intact complementary DNA strand")
        sc.anneal("downstream", [site, right], to="template", pair=(site.name, site.name + "'"),
                  above=True, label="INFERRED nick downstream terminus", mod5="P")
        sc.note("downstream", "Nt.CviPII cuts immediately before this CCA; the opposite strand stays intact.")
    else:
        sc = Scene.duplex([left, site, right], label="INFERRED representative accessible duplex")
        if stage == "translated":
            sc.mark("top", site.name, "new C/A bases can carry biotin")
            sc.note("top", "Pol I can copy this interval from the nick. Label occupancy and the final nick position are open.")
    cellular_residuals(sc)
    return sc

def protocol_graph() -> ProtocolGraph:
    final = FINAL_LIBRARY
    source = ("Ponnaluri et al., Genome Biology (2017); doi:10.1186/s13059-017-1247-6; "
              "downstream library kit: NEBNext Ultra DNA E7370")
    graph = ProtocolGraph("NicE-seq", authority=source)
    cells = graph.input(
        "cells", "native or formaldehyde-fixed cells",
        MaterialKind.BIOLOGICAL,
        state=sample_state("nuclear chromatin DNA; fixed/native variants"),
        primary=True)
    isolation = graph.input("nuclei_isolation", "NP-40 nuclei-isolation condition",
                            MaterialKind.CONDITION)
    nuclei = graph.product(
        "nuclei", "intact nuclei with accessible chromatin exposed",
        MaterialKind.MOLECULAR,
        state=accessible_site(stage="intact"))
    graph.react("isolate_nuclei", "Isolate nuclei with NP-40", StepKind.EXTRACTION,
                ((cells, InputRole.TEMPLATE), (isolation, InputRole.CONDITION)), (nuclei,))
    nickase = graph.input("nickase", "Nt.CviPII nicking endonuclease",
                          MaterialKind.CATALYST, source="NEB R0626: top-strand cut 5′ of CCD")
    nicked = graph.product(
        "nicked_chromatin", "accessible CCD sites carrying single-strand nicks",
        MaterialKind.MOLECULAR,
        state=accessible_site(stage="nicked"))
    graph.react("nick", "INFERRED CCA example — nick exposed CCD sites", StepKind.DIGESTION,
                ((nuclei, InputRole.TEMPLATE), (nickase, InputRole.CATALYST)), (nicked,))
    biotin_dntps = graph.input("biotin_dntps", "dNTPs including biotin-14-dATP and biotin-16-dCTP",
                               MaterialKind.MOLECULAR)
    polymerase_i = graph.input("polymerase_i", "DNA polymerase I",
                               MaterialKind.CATALYST)
    labelled = graph.product(
        "labelled_chromatin", "internally biotin-labelled open chromatin",
        MaterialKind.MOLECULAR,
        state=accessible_site(stage="translated"))
    graph.react("nick_translation", "INFERRED CCA example — perform biotin nick translation in the same reaction",
                StepKind.EXTENSION,
                ((nicked, InputRole.TEMPLATE), (biotin_dntps, InputRole.STRUCTURAL),
                 (polymerase_i, InputRole.CATALYST)), (labelled,))
    stop = graph.input("edta", "EDTA labelling stop", MaterialKind.CONDITION)
    rnase = graph.input("rnase", "RNase A", MaterialKind.CATALYST)
    stopped = graph.product("stopped_labelled_dna", "stopped reaction with digested RNA",
                            MaterialKind.MOLECULAR, state=labelled.state)
    graph.react("stop_and_rnase", "Stop with EDTA and digest RNA", StepKind.DIGESTION,
                ((labelled, InputRole.TEMPLATE), (stop, InputRole.CONDITION),
                 (rnase, InputRole.CATALYST)), (stopped,))
    reversal = graph.input("crosslink_reversal", "SDS and proteinase K at 65°C",
                           MaterialKind.CONDITION)
    deproteinized = graph.product("deproteinized_dna", "deproteinized labelled DNA mixture",
                                  MaterialKind.MOLECULAR, state=labelled.state)
    graph.react("deproteinize", "Remove proteins and reverse fixed-cell cross-links",
                StepKind.DEPROTEINIZATION,
                ((stopped, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)),
                (deproteinized,))
    extraction = graph.input("dna_extraction", "phenol/chloroform DNA extraction",
                             MaterialKind.CONDITION)
    purified = graph.product(
        "purified_dna", "purified biotin-marked genomic DNA",
        MaterialKind.MOLECULAR,
        state=molecule("purified biotin-marked genomic DNA", (
            role("long genomic molecule with sparse internal biotin labels"),)))
    extraction_waste = graph.product("extraction_waste", "DNA extraction removed fraction",
                                    MaterialKind.WASTE)
    graph.react("purify", "Extract labelled genomic DNA", StepKind.EXTRACTION,
                ((deproteinized, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (purified, extraction_waste))
    graph.discard(extraction_waste, "is removed during phenol/chloroform DNA recovery")
    sonication = graph.input("sonication", "approximately 150-bp sonication condition",
                             MaterialKind.CONDITION)
    fragments = graph.product(
        "fragments", "randomly sheared internally labelled fragments",
        MaterialKind.MOLECULAR,
        state=molecule("randomly sheared labelled fragments", (
            role("random shear end"), role("biotin-labelled accessible-chromatin tract"),
            role("random shear end"))))
    graph.react("sonicate", "Sonicate labelled genomic DNA", StepKind.FRAGMENTATION,
                ((purified, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (fragments,))
    repair = graph.input("end_repair_mix", "NEBNext Ultra end-repair enzyme mix",
                         MaterialKind.CATALYST)
    genomic_insert = Segment(
        "genomic DNA insert", "XXXX", placeholder=True,
        note="Representative paired region; sequence, length and internal biotin positions unassigned")
    repaired = graph.product(
        "repaired_fragments", "end-repaired labelled fragments", MaterialKind.MOLECULAR,
        state=blunt_duplex_scene(Construct([genomic_insert]),
                                 label="Representative blunt repaired genomic duplex"))
    graph.react("end_repair", "End-repair labelled fragments", StepKind.END_REPAIR,
                ((fragments, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
                (repaired,))
    tailing = graph.input("tailing_enzyme", "NEBNext Ultra dA-tailing enzyme",
                          MaterialKind.CATALYST)
    tailed = graph.product(
        "tailed_fragments", "dA-tailed labelled genomic fragments",
        MaterialKind.MOLECULAR,
        state=dA_tailed_scene(
            dA_tail_only(Construct([genomic_insert]), top_five_prime_phosphate=None,
                         bottom_five_prime_phosphate=None),
            label="Representative genomic duplex with opposed 3′ dA overhangs"))
    graph.react("a_tail", "Add one 3-prime dA to each end", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)), (tailed,))
    pairing, sealed, contact = historical_adapter_junction(tailed.state)
    adapter = graph.input("nebnext_adapter", "NEB Illumina adaptor named with E7370S",
                          MaterialKind.ADAPTER,
                          state=Construct((
                              Segment("NEBNext hairpin candidate", il.NEBNEXT_HAIRPIN, inferred=True),
                          ), name="Compatible NEBNext adaptor"), inferred=True,
                          source=HISTORICAL_ADAPTER)
    ligase = graph.input("adapter_ligase", "NEBNext Ultra adapter ligase",
                         MaterialKind.CATALYST)
    adapted = graph.product("adapted_pool", "adapter-ligated labelled and unlabelled fragments",
                            MaterialKind.MOLECULAR, state=sealed, inferred=True)
    graph.react("adapter_ligation", "INFERRED — ligate at the recommended NEBNext adaptor junction",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                source=HISTORICAL_ADAPTER,
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, pairing, contact_pairs=(contact,),
                    statement="Conditional local dA:dT contact with the "
                    "recommended vendor adaptor. Its distal loop and study lot are unassigned."))
    user = graph.input("user_enzyme", "USER enzyme (UDG + Endo VIII) added to the ligation mixture",
                       MaterialKind.CATALYST, inferred=True, source=USER_SOURCE)
    user_conditions = graph.input("user_conditions", "37 °C for 15 min (E7370 §2.5)",
                                  MaterialKind.CONDITION, inferred=True, source=USER_SOURCE)
    opened = graph.product("opened_pool", "INFERRED — adaptor loops opened at the dU",
                           MaterialKind.MOLECULAR, state=INDEX_COPY.template, inferred=True,
                           source=USER_SOURCE)
    graph.react("user_open", "INFERRED — open the adaptor hairpins at the dU before capture",
                StepKind.DIGESTION,
                ((adapted, InputRole.TEMPLATE), (user, InputRole.CATALYST),
                 (user_conditions, InputRole.CONDITION)), (opened,), source=USER_SOURCE)
    graph.declare_reviewed_scope((user.id, user_conditions.id, "user_open"), USER_SOURCE)
    streptavidin = graph.input("streptavidin", "streptavidin affinity beads",
                              MaterialKind.SELECTION)
    bound = graph.product("bound_library", "bead-bound internally biotinylated molecules",
                          MaterialKind.MOLECULAR, state=opened.state, inferred=True)
    unlabelled = graph.product("unlabelled_library", "unbound liquid separated after streptavidin capture",
                               MaterialKind.WASTE)
    graph.react("capture", "Capture internally biotinylated molecules directly after ligation",
                StepKind.AFFINITY_CAPTURE,
                ((opened, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (bound, unlabelled))
    graph.discard(unlabelled, "Removed from the beads after affinity capture.")
    wash_source = "PMC5488340 Methods, NicE-seq library construction"
    wash = graph.input("capture_wash_buffers", "B&W with Triton X-100, then TE with Triton X-100",
                       MaterialKind.CONDITION, source=wash_source)
    washed = graph.product("washed_bound_library", "Internally biotinylated library retained on washed beads",
                           MaterialKind.MOLECULAR, state=bound.state, inferred=bound.inferred)
    wash_waste = graph.product("capture_wash_waste", "Physically removed washes", MaterialKind.WASTE)
    graph.react("wash_capture", "Wash four times with B&W/Triton and once with TE/Triton",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (washed, wash_waste), changes_molecule=False, source=wash_source)
    graph.discard(wash_waste, "Wash liquids are excluded from the bead suspension used for PCR.")
    graph.declare_reviewed_scope((wash.id, "wash_capture"), wash_source)
    aliquot_rule = graph.input("aliquot_rule", f"Resuspend beads in {BEAD_RESUSPENSION_UL} µL water; take {PCR_ALIQUOT_UL} µL",
                               MaterialKind.CONDITION)
    aliquot = graph.product("pcr_aliquot", f"{PCR_ALIQUOT_UL}-µL bead-suspension PCR aliquot",
                            MaterialKind.MOLECULAR, state=washed.state, inferred=washed.inferred)
    remainder = graph.product("bead_remainder", f"{BEAD_REMAINDER_UL}-µL bead-suspension remainder",
                              MaterialKind.MOLECULAR, state=washed.state, inferred=washed.inferred)
    graph.react("sample_beads", "Take a bead-suspension aliquot for PCR",
                StepKind.SAMPLING, ((washed, InputRole.TEMPLATE), (aliquot_rule, InputRole.CONDITION)),
                (aliquot, remainder), changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "The standard source says 4 µL of the 40-µL suspension was used; subsequent handling of the remainder is not assigned."))
    forward = graph.input("pcr_forward", "Inferred NEBNext universal primer supplies P5",
                          MaterialKind.OLIGO, state=UNIVERSAL, inferred=True, source=PCR_SOURCE)
    reverse = graph.input("pcr_reverse", "Inferred NEBNext Index 4 primer supplies P7 and i7",
                          MaterialKind.OLIGO, state=INDEXED, inferred=True, source=PCR_SOURCE)
    mix_source = "NEB E7370 v4.0 (June 2016), §1.4, reagent roles"
    master_mix = graph.input("pcr_master_mix", "E7370 guide-reference amplification master mix",
                             MaterialKind.MOLECULAR, inferred=True, source=mix_source)
    pcr_polymerase = graph.product("pcr_polymerase", "Polymerase role in the master mix",
                                   MaterialKind.CATALYST, inferred=True)
    mix_components = graph.product("pcr_mix_components", "Other components of the same master mix",
                                   MaterialKind.MOLECULAR, inferred=True)
    graph.react("inventory_pcr_mix", "INFERRED — identify PCR master mix contributions",
                StepKind.GENERIC, ((master_mix, InputRole.TEMPLATE),),
                (pcr_polymerase, mix_components), changes_molecule=False, source=mix_source)
    graph.declare_reviewed_scope((master_mix.id, "inventory_pcr_mix"), mix_source)
    library = graph.product("sequencing_library", "NicE-seq library",
                            MaterialKind.LIBRARY, state=final, inferred=True, source=PCR_SOURCE)
    residual=graph.product("pcr_originals","original bead-bound internally biotinylated DNA and co-carried products after copying",MaterialKind.MOLECULAR,state=aliquot.state,inferred=aliquot.inferred)
    graph.react("library_pcr", "Amplify captured DNA and complete the inferred P5 and P7 ends",
                StepKind.PCR,
                ((aliquot, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (pcr_polymerase, InputRole.CATALYST),
                 (mix_components, InputRole.STRUCTURAL)),
                (library,residual), source=PCR_SOURCE, geometry=PCRGeometry.exact(
                    aliquot.state,
                    PCRPrimer("NEBNext universal primer", UNIVERSAL.top(), len(il.NEBNEXT_USER_OPENED.right_arm), inferred=True),
                    PCRPrimer("NEBNext Index 4 primer", INDEXED.top(), len(il.NEBNEXT_USER_OPENED.left_arm) + 1, inferred=True),
                    statement="INFERRED — the NEBNext universal and Index 4 primers anneal to the USER-opened "
                              "adaptor arms of the bead-bound substrate; the deposited SRR5453766 read-through "
                              "supports both read arms and TGACCA."))
    graph.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,"PCR does not consume internally biotinylated bead-bound originals; source-specific recovery after amplification is unassigned."))
    graph.sequence(library, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=ACQUIRED_ROLES,
        read_uses={"Read 1": "include", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)",), deposited_reads=(DEPOSIT,),
        limitation=SEQUENCING_ENDING,
    ))
    graph.declare_reviewed_scope((
        "cells", "nuclei_isolation", "isolate_nuclei", "nickase", "nick",
        "biotin_dntps", "polymerase_i", "nick_translation", "crosslink_reversal",
        "edta", "rnase", "stop_and_rnase", "deproteinize", "dna_extraction",
        "purify", "sonication", "sonicate", "end_repair_mix", "end_repair",
        "tailing_enzyme", "a_tail", "nebnext_adapter", "adapter_ligase",
        "adapter_ligation", "streptavidin", "capture", "sample_beads", "aliquot_rule", "bead_remainder", "pcr_forward", "pcr_reverse",
        "pcr_polymerase", "library_pcr", "sequencing_library",
    ), source)
    return graph.require_publishable()
