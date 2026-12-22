"""Protocol-owned source, oligos, workflow and reaction graph."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import Disposition, Terminal

CHEC_UNIVERSAL_ADAPTER = il.P5[:-4] + il.TRUSEQ_READ1

CHEC_INDEXED_ADAPTER = il.CANONICAL_ARM_READ2 + "N" * 6 + il.P7_RC

CHEC_P5_PCR = il.P5[:21]

CHEC_P7_PCR = il.P7[:22]

SAMPLE_INDEX = feature("orsi_illustrative_i7", "sample_index", "unknown")


def indexed_adapter_segments():
    return [Segment("Orsi Read 2 adapter arm", CHEC_INDEXED_ADAPTER[:33], "r2"),
            Segment("six-position sample index; oligo orientation", "N" * 6, "i7",
                    placeholder=True, feature=SAMPLE_INDEX),
            Segment("Orsi P7 complement", CHEC_INDEXED_ADAPTER[39:], "p7")]


def orsi_adapter_scene():
    # The universal terminal T is a one-base 3′ overhang, not part of the paired core.
    scene = Scene()
    scene.strand("universal", [Segment("Orsi P5/Read1 Y arm", CHEC_UNIVERSAL_ADAPTER[:-13]),
                                Segment("universal paired core", CHEC_UNIVERSAL_ADAPTER[-13:-1]),
                                Segment("adapter terminal dT", CHEC_UNIVERSAL_ADAPTER[-1])],
                 label="Orsi Universal Adapter", mod3="terminal phosphorothioate")
    bottom = [Segment("indexed paired core", CHEC_INDEXED_ADAPTER[:12]),
              Segment("indexed Read2 Y arm", CHEC_INDEXED_ADAPTER[12:33]),
              *indexed_adapter_segments()[1:]]
    scene.anneal("indexed", bottom, to="universal",
                 pair=("indexed paired core", "universal paired core"),
                 unpaired=("indexed Read2 Y arm", "six-position sample index; oligo orientation", "Orsi P7 complement"),
                 label="Orsi Indexed Adapter", mod5="/5Phos/", mod3="terminal phosphorothioate")
    scene.overhang("universal", "adapter terminal dT", polarity="3-prime", owner="adapter",
                   text="unpaired source terminal dT")
    return scene


ORSI_DA_LIGATION = AdapterLigationGeometry.known("cohesive", orsi_adapter_scene(),
    dA_tailed_scene(EndPreparedDuplex(Construct([role("reference ChEC insert")]), five_prime_phosphate=True, three_prime_overhang="A")),
    statement="Separate Orsi Basic Protocol3 supplies both protected Y-adapter oligos and the dA-tailed insert workflow. The universal adapter's terminal T is unpaired and complements the fragment dA; these exact oligos are an illustrated variant, not a demonstrated 2015 sample-index assignment.")


def chec_library():
    library = Construct([Segment("complete Orsi Universal Adapter; P5/Read1 overlap", CHEC_UNIVERSAL_ADAPTER, "r1"),
                         role("DNA released by two nearby protein-tethered MNase cuts"),
                         Segment("fragment-derived dA junction", "A"), *indexed_adapter_segments()],
                        name="ChEC readout illustrated with the separately documented Orsi adapter variant")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    errors = sp.verify(library, primers, required_roles=tuple(p.role for p in primers))
    if errors:
        raise ValueError("Orsi-derived ChEC readout: " + "; ".join(errors))
    return library, primers


def oligos():
    return (
        f"TruSeq Universal Adapter — 5′-{CHEC_UNIVERSAL_ADAPTER[:-1]}*{CHEC_UNIVERSAL_ADAPTER[-1]}-3′",
        f"TruSeq Indexed Adapter — 5′-/5Phos/{CHEC_INDEXED_ADAPTER[:-1]}*{CHEC_INDEXED_ADAPTER[-1]}-3′",
        f"P5 library-enrichment primer — 5′-{CHEC_P5_PCR}-3′",
        f"P7 library-enrichment primer — 5′-{CHEC_P7_PCR}-3′",
    )


ORSI_REFERENCE, ORSI_REFERENCE_PRIMERS = chec_library()
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"])
TRUSEQ_SOURCE = (
    "Zentner and Henikoff 2013, Deep Sequencing, and Illumina Adapter Sequences "
    "1000000002694 v22, TruSeq Single Indexes (representative multiplex candidate)."
)
PCR_PRIMER_EXCEPTIONS: dict[str, str] = {}
# The 2015 ChEC article does not print its enrichment primers. The same laboratory's
# 2015 Orsi Basic Protocol 3 (PMC4410783, oligo list) prints the P5/P7 enrichment
# primers it uses with KAPA HiFi on TruSeq-arm Y adapters; they are the outer P5/P7
# sequences shared by Illumina TruSeq enrichment.  Scope: inferred for ChEC, not a
# recovered 2015 ChEC order.
PCR_PRIMER_SOURCE = ("Inferred from Orsi et al. 2015 Basic Protocol 3 enrichment primers "
                     "(same laboratory, KAPA HiFi PCR of TruSeq-arm adapters); outer P5/P7 "
                     "flow-cell sequences of the Illumina TruSeq family.")
TITLE = 'ChEC-seq — calcium-triggered chromatin endogenous cleavage sequencing'
NOTES = '01_chec_seq.html'
HENIKOFF_SI_URL = "https://www.ebi.ac.uk/biostudies/files/S-EPMC3215028/1110731108_pnas.201110731SI.pdf"
END_WORKUP_SOURCE = ("Henikoff et al. 2011 Supporting Information, p. 1 steps 1–3; "
                     "Zentner and Henikoff 2013 Deep Sequencing; ChEC Methods.")
SOURCE = ('<a href="https://doi.org/10.1038/ncomms9733">Zentner et al., Nature Communications (2015)</a>. '
          'Candidate adapter ends follow the cited 2013 multiplex preparation and '
          '<a href="https://support-docs.illumina.com/SHARE/AdapterSequences/Content/SingleIndexes.htm">'
          'Illumina’s TruSeq Single Indexes table</a>.')
SUMMARY = 'A protein of interest is genetically fused to MNase. Digitonin admits calcium into living yeast, activating cleavage beside occupied binding sites; short two-cut fragments are selected and converted into a paired-end Illumina library.'
CAVEAT = (
    "The open workflow starts with the short DNA fragments recovered from the original digest. "
    "The cited 2013 workflow directly names TruSeq for multiplexing. Its single-index family supports the inferred route shown. "
    "The enrichment primers shown are the same laboratory's 2015 Orsi P5/P7 primers, an inference: the 2015 ChEC article does not print its adapter, primer or index orders."
)
FINAL_CAPTION = 'The selected insert is bounded by two MNase-created ends near a protein-binding event. End repair and dA-tailing erase the original overhang geometry but retain both genomic boundary coordinates; the illustrated Orsi variant has one six-base i7 index and no i5 index. This does not identify the exact adapters/index member in the defining 2015 ChEC experiment.'
READ_LENGTHS = {'Read 1': 25, 'Read 2': 25}
SEQUENCING_INTRO = 'The defining data set used 25-base paired-end reads. Standard TruSeq Read 1 and Read 2 sites are computed here on the separately illustrated Orsi-derived construct. Its six-position index is shown with six Index1 cycles; this is not a recovered 2015 instrument mask or sample-index assignment.'
SEQUENCING_ENDING = ''
SEQUENCING_UNAVAILABLE = ''

def dna_population(label, *, rna=False, protein=False, carrier=False):
    sc=Scene();sc.strand("dna",[role(label)],label="native DNA population; strand pairing/ends unassigned")
    if rna:sc.strand("rna",[role("independent native RNA/hydrolysates; stage-dependent")],label="separate RNA-derived population")
    if protein:sc.strand("protein",[role("associated protein/proteolysis products; stage-dependent")],label="separate non-DNA material")
    if carrier:sc.strand("carrier",[role("GlycoBlue carrier; component-specific recovery unassigned")],label="independent recovery carrier")
    return sc

def truseq_parts():
    """Vendor single-index family with a representative common i7 flank."""
    top = (
        Segment("P5/Read 1 divergent arm", il.TRUSEQ_P5_FULL[:-13], "r1", inferred=True),
        Segment("Universal paired core", il.TRUSEQ_P5_FULL[-13:-1], inferred=True),
        Segment("Adapter 3′ dT", il.TRUSEQ_P5_FULL[-1], inferred=True),
    )
    bottom = (
        Segment("Indexed paired core", il.CANONICAL_ARM_READ2[:12], inferred=True),
        Segment("Read 2 divergent arm", il.CANONICAL_ARM_READ2[12:], "r2", inferred=True),
        Segment("Single-index family window", "N" * 6, "i7", placeholder=True, inferred=True,
                feature=feature("candidate_i7", "sample_index", "whitelist",
                                whitelist="Illumina TruSeq Single Indexes, adapters 1–12")),
        Segment("P7 complement", il.P7_RC, "p7", inferred=True),
    )
    return top, bottom


def historical_join(insert):
    """Build the ligation-ready and selected product states for the cited TruSeq option."""
    ready = EndPreparedDuplex(Construct([insert]), overhang_inferred=True)
    target = dA_tailed_scene(ready, label="INFERRED dA-tailed ChEC substrate")
    p5, p7 = truseq_parts()
    p7_wings = tuple(part.name for part in p7[1:])
    adapter = Scene()
    adapter.strand("universal", p5, label="INFERRED TruSeq single-index universal adapter")
    adapter.anneal("indexed", p7, to="universal",
                   pair=(p7[0].name, p5[1].name), mod5="p",
                   unpaired=p7_wings, label="INFERRED TruSeq single-index indexed adapter")
    adapter.overhang("universal", p5[-1].name, polarity="3-prime", owner="adapter", text="3′ dT")
    geometry = AdapterLigationGeometry.known(
        "cohesive", target, adapter,
        statement="The published 2013 multiplex route names TruSeq adapters. This single-index "
                  "candidate shows the published Y arms and the complementary dA/dT ends.",
    )
    joined = Scene()
    top_a = Segment("Insert 3′ dA", "A", inferred=True)
    bottom_a = Segment("Opposite insert 3′ dA", "A", inferred=True)
    opposite, = complement_segments((insert,))
    joined.strand("ligated top", (*p5, insert, top_a, *p7), label="INFERRED ligated strand")
    joined.anneal("ligated bottom", (*p5, opposite, bottom_a, *p7), to="ligated top",
                  pair=(opposite.name, insert.name), unpaired=(p5[0].name, *p7_wings),
                  label="INFERRED opposite ligated strand")
    joined.junction("ligated top", p5[-1].name, insert.name, "Adapter-to-insert bond")
    joined.junction("ligated top", top_a.name, p7[0].name, "Insert-to-adapter bond")
    return target, geometry, joined


def recover_end_workup(graph, material, stage):
    wash = graph.input(f"native_{stage}_cleanup_reagents",
                       "Phenol extraction and S-300 spin-column cleanup in the cited method",
                       MaterialKind.CONDITION, source=END_WORKUP_SOURCE, inferred=True)
    recovered = graph.product(f"native_{stage}_recovered", f"Recovered {stage} DNA",
                              MaterialKind.MOLECULAR, state=material.state, inferred=True)
    waste = graph.product(f"native_{stage}_cleanup_waste", "Excluded extraction and column fractions",
                          MaterialKind.WASTE)
    step = f"recover_native_{stage}"
    graph.react(step, f"INFERRED — recover the {stage} DNA before the next reaction",
                StepKind.CLEANUP, ((material, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
                (recovered, waste), changes_molecule=False, source=END_WORKUP_SOURCE)
    graph.discard(waste, "Excluded fractions in the cited workup.")
    graph.declare_reviewed_scope((wash.id, step, recovered.id), END_WORKUP_SOURCE)
    return recovered


def protocol_graph() -> ProtocolGraph:
    source = "Zentner et al., Nature Communications (2015); doi:10.1038/ncomms9733"
    graph = ProtocolGraph("ChEC-seq", authority=source)
    cells = graph.input(
        "fusion_cells", "living yeast expressing the chromatin-protein–MNase fusion",
        MaterialKind.BIOLOGICAL,
        state=dna_population("native chromatin DNA",rna=True,protein=True),
        primary=True)
    digitonin = graph.input("digitonin", "0.1% digitonin permeabilization condition",
                            MaterialKind.CONDITION)
    chromatin = graph.product(
        "permeabilized_chromatin", "accessible intracellular chromatin",
        MaterialKind.MOLECULAR,
        state=dna_population("accessible intracellular DNA",rna=True,protein=True))
    tethered_mnase = graph.product("tethered_mnase", "inactive protein-tethered MNase",
                                   MaterialKind.CATALYST)
    graph.react("permeabilize", "Permeabilize cells with digitonin",
                StepKind.PERMEABILIZATION,
                ((cells, InputRole.TEMPLATE), (digitonin, InputRole.CONDITION)),
                (chromatin, tethered_mnase))
    calcium = graph.input("calcium", "2 mM calcium activation condition",
                          MaterialKind.CONDITION)
    cut = graph.product(
        "cut_chromatin", "chromatin cut near occupied protein sites",
        MaterialKind.MOLECULAR,
        state=dna_population("MNase-cut DNA fragment population",rna=True,protein=True))
    graph.react("timed_digest", "Activate tethered MNase and remove timed aliquots",
                StepKind.DIGESTION,
                ((chromatin, InputRole.TEMPLATE), (tethered_mnase, InputRole.CATALYST),
                 (calcium, InputRole.CONDITION)), (cut,))
    quench = graph.input("quench_reagents", "EDTA/EGTA, SDS and high-salt quench",
                         MaterialKind.CONDITION)
    stopped = graph.product(
        "stopped_digest", "stopped ChEC digest", MaterialKind.MOLECULAR,
        state=dna_population("quenched MNase-cut DNA",rna=True,protein=True))
    graph.react("quench", "Quench each timed digestion aliquot", StepKind.QUENCHING,
                ((cut, InputRole.TEMPLATE), (quench, InputRole.CONDITION)), (stopped,))
    proteinase = graph.input("proteinase_k", "proteinase K", MaterialKind.CATALYST)
    pk_condition = graph.input("proteinase_k_condition", "55 °C for 30 min", MaterialKind.CONDITION)
    deproteinized = graph.product("deproteinized", "deproteinized ChEC digest", MaterialKind.MOLECULAR, state=dna_population("DNA after proteolysis; digestion products remain until extraction",rna=True,protein=True))
    graph.react("deproteinize", "Digest proteins before nucleic-acid extraction", StepKind.DEPROTEINIZATION,
                ((stopped, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST), (pk_condition, InputRole.CONDITION)), (deproteinized,))
    extraction=graph.input("extraction_condition","phenol/chloroform/isoamyl extraction",MaterialKind.CONDITION)
    extracted=graph.product("extracted_nucleic_acids","aqueous extracted ChEC nucleic acid",MaterialKind.MOLECULAR,state=dna_population("native cut DNA after organic extraction",rna=True))
    waste=graph.product("extraction_waste","removed organic/interface fraction",MaterialKind.WASTE)
    graph.react("extract","Extract nucleic acids",StepKind.EXTRACTION,((deproteinized,InputRole.TEMPLATE),(extraction,InputRole.CONDITION)),(extracted,waste))
    graph.discard(waste,"Physical phenol/chloroform extraction fraction; proteolysis itself is not discard.")
    etoh=graph.input("ethanol","ethanol precipitation and ethanol wash",MaterialKind.SELECTION)
    carrier=graph.input("glycoblue","GlycoBlue recovery carrier",MaterialKind.MOLECULAR)
    precip=graph.product("precipitated","recovered nucleic acids and carrier",MaterialKind.MOLECULAR,state=dna_population("native recovered DNA",rna=True,carrier=True))
    sup=graph.product("precipitation_waste","removed precipitation supernatant/wash fraction",MaterialKind.WASTE)
    graph.react("precipitate","Precipitate and wash extracted nucleic acids",StepKind.CLEANUP,((extracted,InputRole.TEMPLATE),(carrier,InputRole.SPIKE_IN),(etoh,InputRole.SELECTION)),(precip,sup))
    graph.discard(sup,"Physical source ethanol recovery fraction.")
    rnase=graph.input("rnase","RNase A",MaterialKind.CATALYST)
    rnase_condition=graph.input("rnase_condition","37 °C for 20 min",MaterialKind.CONDITION)
    extracted=graph.product("extracted_dna","DNA and RNA hydrolysates after RNase",MaterialKind.MOLECULAR,state=dna_population("native ChEC DNA",rna=True,carrier=True))
    graph.react("digest_rna","Digest RNA after nucleic-acid recovery",StepKind.DIGESTION,((precip,InputRole.TEMPLATE),(rnase,InputRole.CATALYST),(rnase_condition,InputRole.CONDITION)),(extracted,))
    beads = graph.input("ampure_selection", "2.5:1 AMPure size-selection rule",
                        MaterialKind.SELECTION)
    selected = graph.product(
        "selected_fragments", "short ChEC DNA fragments", MaterialKind.MOLECULAR,
        state=dna_population("selected short MNase fragments",rna=True,protein=True,carrier=True))
    large = graph.product("large_genomic_dna", "large bead-bound genomic DNA",
                          MaterialKind.WASTE)
    graph.react("size_select", "Retain the small-DNA supernatant", StepKind.SELECTION,
                ((extracted, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (selected, large))
    graph.discard(large, "binds the AMPure beads while the short ChEC fragments remain in supernatant")
    reviewed = [
        "fusion_cells", "digitonin", "permeabilize", "calcium", "timed_digest",
        "proteinase_k", "proteinase_k_condition", "deproteinize", "quench_reagents", "quench", "extraction_condition", "extract","ethanol","glycoblue","precipitate","rnase","rnase_condition","digest_rna",
        "ampure_selection", "size_select",
    ]
    recovery = graph.input("postselect_recovery", "Phenol/chloroform/isoamyl alcohol extraction",
                           MaterialKind.CONDITION)
    aqueous = graph.product("postselect_aqueous", "Small DNA in the recovered aqueous phase",
                            MaterialKind.MOLECULAR, state=selected.state)
    phases = graph.product("postselect_phases", "Excluded extraction phases", MaterialKind.WASTE)
    graph.react("reextract_selected", "Re-extract the small-DNA supernatant to remove RNase",
                StepKind.EXTRACTION,
                ((selected, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (aqueous, phases))
    graph.discard(phases, "Only the aqueous fraction enters ethanol precipitation.")
    precipitant = graph.input("postselect_ethanol", "Ethanol precipitation and wash",
                              MaterialKind.CONDITION)
    carrier = graph.input("postselect_carrier", "GlycoBlue carrier for precipitation",
                          MaterialKind.MOLECULAR)
    recovered = graph.product("recovered_chec", "Recovered short ChEC DNA",
                              MaterialKind.MOLECULAR,
                              state=dna_population("recovered selected fragments", rna=True, carrier=True))
    removed = graph.product("postselect_removed", "Precipitation supernatant and wash", MaterialKind.WASTE)
    graph.react("recover_selected", "Precipitate small DNA from the recovered aqueous phase",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (carrier, InputRole.STRUCTURAL),
                                   (precipitant, InputRole.CONDITION)), (recovered, removed))
    graph.discard(removed, "Physical recovery retains precipitated DNA and possible carryover.")
    predecessor = "ChEC Methods and cited Henikoff 2011 and Zentner 2013 library preparation"
    insert = Segment("short ChEC DNA interior", "X" * 22, placeholder=True)
    ready_state, ligation_geometry, joined_state = historical_join(insert)
    preparation = graph.input("native_end_reagents", "T4 DNA polymerase, Klenow and T4 PNK in the cited end repair",
                              MaterialKind.CATALYST, inferred=True, source=END_WORKUP_SOURCE)
    blunt = Scene.duplex(
        [insert],
        label="INFERRED blunt end-repaired ChEC fragment")
    repaired = graph.product("native_repaired", "Representative blunt end-repaired DNA",
                             MaterialKind.MOLECULAR, state=blunt, inferred=True, source=predecessor)
    graph.react("native_end_prepare", "INFERRED — polish the recovered fragment ends",
                StepKind.END_REPAIR,
                ((recovered, InputRole.TEMPLATE), (preparation, InputRole.CATALYST)), (repaired,),
                source=END_WORKUP_SOURCE)
    clean_repaired = recover_end_workup(graph, repaired, "repaired")
    tailing = graph.input("native_tail_reagents", "Exonuclease-deficient Klenow and dATP in the cited A-tailing step",
                          MaterialKind.CATALYST, inferred=True, source=END_WORKUP_SOURCE)
    ready = graph.product("native_ready", "Representative ligation-ready ChEC fragments",
                          MaterialKind.MOLECULAR, state=ready_state, inferred=True, source=predecessor)
    graph.react("native_a_tail", "INFERRED — add opposing 3′ dA overhangs",
                StepKind.TAILING,
                ((clean_repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)), (ready,),
                source=END_WORKUP_SOURCE)
    clean_tailed = recover_end_workup(graph, ready, "tailed")
    adapter = graph.input("native_adapter", "Candidate Illumina TruSeq single-index library adapter",
                          MaterialKind.ADAPTER, state=ligation_geometry.scenes[1],
                          inferred=True, source=TRUSEQ_SOURCE)
    ligase = graph.input("native_ligase", "Historical adapter ligation enzyme",
                         MaterialKind.CATALYST, inferred=True, source=predecessor)
    joined_state.strand("carrier", [role("possible co-carried GlycoBlue; recovery unassigned")],
                        label="independent carrier")
    joined_state.strand("rna_residual", [role("possible co-carried RNA hydrolysates; recovery unassigned")],
                        label="independent RNA-derived residuals")
    adapted = graph.product("native_ligated", "Representative native adapter-ligated DNA",
                            MaterialKind.MOLECULAR,
                            state=joined_state,
                            inferred=True, source=predecessor)
    graph.react("native_ligate", "INFERRED — ligate library adapters",
                StepKind.LIGATION,
                ((clean_tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=ligation_geometry)
    cleanup = graph.input("native_ligation_beads", "Post-ligation AMPure cleanup",
                          MaterialKind.SELECTION, inferred=True, source=predecessor)
    prepared = graph.product("native_prepared", "Recovered adapter-ligated library-PCR precursor",
                             MaterialKind.MOLECULAR, state=adapted.state)
    ligation_waste = graph.product("native_ligation_waste", "Removed post-ligation material",
                                  MaterialKind.WASTE)
    graph.react("native_ligation_cleanup", "INFERRED — clean up the adapter ligation",
                StepKind.CLEANUP,
                ((adapted, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (prepared, ligation_waste))
    graph.discard(ligation_waste, "Removed post-ligation material in the cited workflow.")
    p5_primer = PCRPrimer("INFERRED P5 enrichment primer", CHEC_P5_PCR, inferred=True)
    p7_primer = PCRPrimer("INFERRED P7 enrichment primer", CHEC_P7_PCR, inferred=True)
    forward=graph.input("native_forward", "INFERRED P5 enrichment primer (outer P5 end)", MaterialKind.OLIGO,
                        state=Construct([Segment("P5 enrichment primer", CHEC_P5_PCR, "p5", inferred=True)]),
                        inferred=True, source=PCR_PRIMER_SOURCE)
    reverse=graph.input("native_reverse", "INFERRED P7 enrichment primer (outer P7 end)", MaterialKind.OLIGO,
                        state=Construct([Segment("P7 enrichment primer", CHEC_P7_PCR, "p7", inferred=True)]),
                        inferred=True, source=PCR_PRIMER_SOURCE)
    polymerase=graph.input("native_kapa", "KAPA polymerase named by defining ChEC Methods", MaterialKind.CATALYST)
    pcr_template = Construct(prepared.state.strands["ligated top"].segs,
                             name="Ligated TruSeq-arm strand")
    amplified = Construct(prepared.state.strands["ligated top"].segs,
                          name="Inferred ChEC TruSeq single-index amplicon")
    library = graph.product("native_library", "Inferred amplified ChEC library",
                            MaterialKind.LIBRARY, state=amplified,
                            source=TRUSEQ_SOURCE, inferred=True)
    residual=graph.product("native_residual", "original pre-PCR molecules/carrier after copying", MaterialKind.MOLECULAR, state=prepared.state)
    graph.react("native_pcr", "Amplify the ligated library with KAPA", StepKind.PCR,
                ((prepared,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (library,residual), geometry=PCRGeometry.exact(pcr_template, p5_primer, p7_primer,
                    statement="INFERRED — the P5 and P7 enrichment primers bind the outer ends "
                              "of the TruSeq-arm adapters, so only adapter-flanked fragments "
                              "are amplified. The 2015 ChEC article names KAPA but does not "
                              "print its primers; these are the same laboratory's 2015 "
                              "Orsi enrichment primers."))
    graph.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,"Copying does not erase original templates or carrier; source-specific final recovery is unassigned."))
    final_beads = graph.input("native_post_pcr_beads", "Post-PCR AMPure beads in the cited workflow",
                              MaterialKind.SELECTION, source=predecessor, inferred=True)
    final = graph.product("native_sequenced", "Recovered candidate ChEC library", MaterialKind.LIBRARY,
                          state=library.state, inferred=True)
    removed = graph.product("native_post_pcr_removed", "Removed post-PCR material", MaterialKind.WASTE)
    graph.react("native_post_pcr_cleanup", "Recover amplified DNA after post-PCR cleanup",
                StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)),
                (final, removed), source=predecessor, changes_molecule=False)
    graph.discard(removed, "Physical fraction removed by the cited post-PCR cleanup.")
    graph.declare_reviewed_scope(("native_post_pcr_beads", "native_post_pcr_cleanup",
                                  final.id), predecessor)
    graph.sequence(final, SequencingPlan(library=final.state, primers=SEQ_PRIMERS,
                                        acquired_roles=("Read 1", "Read 2"), read_lengths=READ_LENGTHS,
                                        limitation=SEQUENCING_ENDING))
    reviewed.extend(("postselect_recovery","reextract_selected","postselect_ethanol","postselect_carrier",
                     "recover_selected","native_end_reagents","native_end_prepare","native_tail_reagents","native_a_tail",
                     "native_adapter","native_ligase","native_ligate","native_ligation_beads",
                     "native_ligation_cleanup","native_forward","native_reverse","native_kapa","native_pcr","native_library"))
    graph.declare_reviewed_scope(reviewed, source)
    graph.annotate(SourceDiscrepancy(
        "fusion_cells", "Published correction: original Reb1 result table",
        (SourceClaim("Original Supplementary Data 1, Reb1 sheet",
                     "The initially published workbook sorted columns E, F, G, H and K independently of the other columns."),
         SourceClaim("2015 corrigendum, doi:10.1038/ncomms10264, sole correction paragraph",
                     "The authors replaced that workbook and state that the incorrect version was not used in the paper's analyses.")),
        "This page describes molecular preparation and uses no peak values from the original result table.",
        "The defining article links the original corrigendum, which identifies the affected sheet and columns.",
        "A historical downloaded result workbook needs its own version check; the correction does not identify an adapter or reaction change."))
    graph.annotate(SourceDiscrepancy(
        "timed_digest", "Published correction: DNA-shape interpretation",
        (SourceClaim("Defining article Fig. 7 and DNA-shape Methods",
                     "High- and low-scoring sites were motif-centered, whereas random controls were not."),
         SourceClaim("2017 corrigendum, doi:10.1038/ncomms15723, correction paragraphs",
                     "With motif-centered random controls, the reported analysis cannot establish shape-dependent, sequence-independent binding at low-scoring sites.")),
        "The schematic retains calcium-triggered MNase cleavage and makes no sequence-independent DNA-shape binding claim.",
        "The authors' correction withdraws that interpretation and states that it does not invalidate ChEC-seq as a method to identify binding sites.",
        "Cleavage kinetics alone do not establish the molecular basis of a particular binding event; the linked correspondence and reply are separate analysis sources."))
    return graph.require_publishable()

# The separate 2015 ordering reference above is not the defining experiment's endpoint.
SHOW_READ_CONTENT=False
READ_SPECS=(sp.read_spec("Read 1", 25, "Genomic sequence inward from one MNase-created fragment end", "include"),
            sp.read_spec("Read 2", 25, "Genomic sequence inward from the opposite MNase-created end", "include"))
SEQUENCING_ENDING = (
    "The 25-base mates identify opposite ends of each recovered yeast DNA fragment. "
    "The pictured TruSeq sites are candidate contacts. The 2015 ChEC article does not print its adapter stock, PCR primers or index member, or report index cycles."
)
SEQUENCING_INTRO=""
