"""Source-owned protocol definition and reaction graph.

Authority: Meyer, Nat. Methods 16, 1275 (2019), doi:10.1038/s41592-019-0570-0
(PMC6884681 Methods "Next-generation sequencing" and "Data analysis"), and its
Supplementary Protocol (Springer MOESM10 = PMC NIHMS1537259-supplement-2, same md5).
The model uses the named NEBNext vendor workflow and identifies regional adapter
geometry without assigning study-specific primer stocks or index sequences.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import replace

from chemdraw import Construct, Scene, Segment, feature
from types import SimpleNamespace
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from dumbbell import Dumbbell, OpenedDumbbell
import illumina as il
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import molecule, role
from protocol_graph import Disposition, Terminal

DEFINITION = SimpleNamespace(
    title='DART-seq — antibody-free m6A mapping',
    doi='10.1038/s41592-019-0570-0',
    source_label='Meyer, Nature Methods (2019)',
    summary='APOBEC1 fused to the YTH m6A-binding domain of YTHDF2 is expressed in cells and writes nearby C-to-U marks; total RNA is then made into a standard directional RNA-seq library, where the marks appear as C-to-T mismatches.',
    sequencing='Typically single-read 50-bp Illumina HiSeq 4000 sequencing (Supplementary Protocol C); reads are reverse-complemented before C-to-U calling (Methods, Data analysis).',
)

KIT = "NEBNext Ultra II Directional RNA Library Prep Kit for Illumina"
LOW_INPUT_KIT = "NEBNext Single Cell/Low Input RNA Library Prep Kit"
TITLE=DEFINITION.title
NOTES="01_dart_seq.html"
SOURCE=f'<a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.source_label}</a>.'
SUMMARY=DEFINITION.summary
CAVEAT = (
    "The 1 µg endogenous RNA route uses NEBNext Ultra II Directional and NEBNext "
    "Multiplex Oligos. The period guide lists the E7730 set. The selected GEO sample's "
    "CGGAAT barcode matches the reverse complement of the printed Set 4 Index 37 "
    "word, ATTCCG. The historical stock revision and cycle mask remain open."
)
PERIOD_GUIDE = "NEB E7760/E7765 Version 1.0 April 2017, §§ 1.3–1.10 (period copy preserved by ENCODE)"
INDEX_SOURCE = "NEBNext Multiplex Oligos v8.0 6/24 p. 8, period E7760 manual §1.9, GEO GSM4024125"
READ_LENGTHS = {"Read 1": 50}
INDEX_WORD = "ATTCCG"
SAMPLE_INDEX = "CGGAAT"
INDEX_FORWARD = Construct((
    Segment("P5-side end", il.P5[:-4], "p5", inferred=True),
    Segment("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True,
            note="Phosphorothioate bond immediately 5′ of the terminal T"),
), name="Compatible NEBNext universal PCR primer")
INDEX_REVERSE = Construct((
    Segment("P7 end", il.P7, "p7", inferred=True),
    Segment("i7 • Index 37", INDEX_WORD, "idx", inferred=True,
            feature=feature("dart.i7", "sample_index", "fixed")),
    Segment("Read 2 arm", il.TRUSEQ_READ2, "r2", inferred=True,
            note="Phosphorothioate bond immediately 5′ of the terminal T"),
), name="Compatible NEBNext Set 4 Index 37 reverse primer")
SEQ_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "I1"))
FINAL_CAPTION = "Inferred NEBNext directional library for GSM4024125 with the reported i7 barcode."
SEQUENCING_ENDING = (
    "Supplementary Protocol C gives a typical 50-base single-end HiSeq 4000 run. "
    "The selected archive run SRR9940470 averages 51 bases per submitted read."
)
SEQUENCING_UNAVAILABLE = (
    "The Read 1 and i7 primer contacts are inferred from the matched NEBNext oligo "
    "family. GEO reports CGGAAT for the selected sample. The instrument index-cycle "
    "mask and historical oligo lot remain open."
)

def oligos():
    hairpin = il.NEBNEXT_HAIRPIN
    modified = hairpin[:il.NEBNEXT_HAIRPIN_DU_POS] + "[dU]" + hairpin[il.NEBNEXT_HAIRPIN_DU_POS + 1:]
    return (
        "NEBNext hairpin — 5′-/5Phos/" + modified[:-1] + "*T-3′",
        "Compatible universal PCR primer — 5′-" + INDEX_FORWARD.top()[:-1] + "*T-3′",
        "Compatible Set 4 Index 37 reverse primer — 5′-" + INDEX_REVERSE.top()[:-1] + "*T-3′",
    )

def extraction_mixture():
    sc=Scene()
    sc.strand("RNA",[role("edited and unedited total RNA")],label="RNA population")
    sc.strand("DNA",[role("contaminating genomic DNA")],label="independent genomic DNA")
    return sc


def _state(label, *names):
    return molecule(label, tuple(role(n) for n in names))


def protocol_graph():
    d = DEFINITION
    source = f"{d.source_label}; doi:{d.doi}"
    g = ProtocolGraph(d.title, authority=source)
    cells = g.input("cells", "HEK293T cells (plated ~1:8, transfected 12–24 h later)",
                    MaterialKind.BIOLOGICAL, primary=True,
                    state=_state("HEK293T cell RNA", "cellular RNA containing m6A"))
    plasmid = g.input("fusion_plasmid",
                      "pCMV APOBEC1–YTH plasmid (rat APOBEC1, 15-aa linker, YTHDF2 aa 385–579, HA)",
                      MaterialKind.SELECTION)
    fugene = g.input("fugene", "FuGENE HD transfection reagent", MaterialKind.CONDITION)
    expressing = g.product("expressing", "cells expressing APOBEC1–YTH",
                           MaterialKind.MOLECULAR,
                           state=_state("cellular RNA", "cellular RNA containing m6A"))
    g.react("transfect", "Transfect the APOBEC1–YTH expression plasmid",
            StepKind.GENERIC,
            ((cells, InputRole.TEMPLATE), (plasmid, InputRole.SELECTION),
             (fugene, InputRole.CONDITION)), (expressing,), changes_molecule=False)
    growth = g.input("growth", "24 h at 37 °C, 5% CO2 (DMEM, 10% FBS)", MaterialKind.CONDITION)
    marked = g.product("marked", "total cellular RNA with C-to-U marks beside YTH-bound m6A",
                       MaterialKind.MOLECULAR,
                       state=_state("marked RNA", "RNA", "C-to-U mark near m6A"))
    g.react("deaminate", "APOBEC1–YTH binds m6A and deaminates nearby cytidines in cells",
            StepKind.CHEMICAL_CONVERSION,
            ((expressing, InputRole.TEMPLATE), (growth, InputRole.CONDITION)), (marked,),
            reason="Editing is not a selection: RNA without YTH-bound m6A stays in the total "
                   "RNA and is sequenced; background APOBEC1 sites are removed computationally "
                   "using APOBEC1-alone and APOBEC1–YTHmut controls (Methods, Data analysis).")
    trizol = g.input("trizol", "TRIzol (or RNeasy Plus Mini; Supplementary Protocol B)",
                     MaterialKind.CONDITION)
    extracted = g.product("extracted", "total RNA with genomic DNA", MaterialKind.MOLECULAR,
                          state=extraction_mixture())
    g.react("extract", "Isolate total RNA", StepKind.EXTRACTION,
            ((marked, InputRole.TEMPLATE), (trizol, InputRole.CONDITION)), (extracted,),
            changes_molecule=False)
    dnase = g.input("dnase", "RNase-free DNase I, 20 min at 37 °C", MaterialKind.CATALYST)
    rna = g.product("total_rna", "DNase-treated total RNA preparation, with DNA hydrolysis products",
                    MaterialKind.MOLECULAR, state=marked.state)
    g.react("dnase_step", "Digest contaminating DNA", StepKind.DIGESTION,
            ((extracted, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (rna,))
    library_input = g.product("directional_kit_input", "1 µg total RNA contribution",
                              MaterialKind.MOLECULAR, state=rna.state)
    remainder = g.product("rna_stock_remaining", "Any remaining DNase-treated RNA stock",
                          MaterialKind.MOLECULAR, state=rna.state)
    g.react("allocate_rna", "Select the reported RNA contribution for the directional library",
            StepKind.SPLIT, ((rna, InputRole.TEMPLATE),), (library_input, remainder),
            source=source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "The amount and fate of any remaining stock are unreported."))
    vendor = PERIOD_GUIDE + "; E7335 Multiplex Oligos manual, adapter table"
    synthesis_reference = PERIOD_GUIDE + "; first-strand synthesis through end preparation"
    primer = g.input("kit_rt_primer", "Guide random RT primer role; occupied sites open",
                     MaterialKind.OLIGO, inferred=True)
    rt_enzyme = g.input("kit_rt_enzyme", "Guide first-strand synthesis enzyme mix",
                        MaterialKind.CATALYST, inferred=True)
    first_strand = g.product("first_cdna", "Reference first-strand cDNA and RNA template mixture",
                             MaterialKind.MOLECULAR, inferred=True)
    g.react("kit_first_strand", "INFERRED — synthesize the first cDNA strand",
            StepKind.REVERSE_TRANSCRIPTION, ((library_input, InputRole.TEMPLATE),
                                              (primer, InputRole.STRUCTURAL),
                                              (rt_enzyme, InputRole.CATALYST)),
            (first_strand,), source=synthesis_reference,
            reason="The guide starts from fragmented and primed RNA. The selected RNA input "
                   "processing and occupied primer sites in this study remain open.")
    second_enzyme = g.input("kit_second_enzyme", "Guide second-strand enzyme mix",
                            MaterialKind.CATALYST, inferred=True)
    dutp_buffer = g.input("kit_dutp_buffer", "Guide second-strand buffer with dUTP",
                          MaterialKind.MOLECULAR, inferred=True)
    insert = Segment("Transcript-derived insert", "X" * 71, placeholder=True)
    duplex = Scene.duplex([insert], label="INFERRED — directional cDNA duplex interval")
    second_strand = g.product("directional_cdna", "Reference paired cDNA with a dUTP-marked second strand",
                              MaterialKind.MOLECULAR, state=duplex, inferred=True)
    g.react("kit_second_strand", "INFERRED — synthesize the dUTP-marked second strand",
            StepKind.EXTENSION, ((first_strand, InputRole.TEMPLATE), (dutp_buffer, InputRole.STRUCTURAL),
                                 (second_enzyme, InputRole.CATALYST)),
            (second_strand,), source=synthesis_reference)
    beads = g.input("kit_cdna_beads", "Guide double-stranded cDNA cleanup beads",
                    MaterialKind.SELECTION, inferred=True)
    recovered = g.product("kit_recovered_cdna", "Reference recovered double-stranded cDNA",
                          MaterialKind.MOLECULAR, state=duplex, inferred=True)
    waste = g.product("kit_cdna_cleanup_waste", "Excluded bead cleanup fractions", MaterialKind.WASTE)
    g.react("kit_purify_cdna", "INFERRED — recover the paired cDNA before end preparation",
            StepKind.CLEANUP, ((second_strand, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (recovered, waste), source=synthesis_reference)
    g.discard(waste, "Excluded by the reference bead cleanup; molecular recovery remains open.")
    end_prep = g.input("kit_end_prep_mix", "Guide Ultra II End Prep enzyme mix",
                       MaterialKind.CATALYST, inferred=True)
    ready = EndPreparedDuplex(Construct([insert]), overhang_inferred=True)
    tailed = g.product("tailed_cdna", "Directional, dA-tailed cDNA", MaterialKind.MOLECULAR,
                       state=dA_tailed_scene(ready), inferred=True)
    g.react("kit_prep", "INFERRED — prepare and dA-tail the cDNA ends",
            StepKind.END_REPAIR, ((recovered, InputRole.TEMPLATE), (end_prep, InputRole.CATALYST)),
            (tailed,), source=synthesis_reference)
    g.declare_reviewed_scope((
        "kit_rt_primer", "kit_rt_enzyme", "kit_first_strand", "kit_second_enzyme",
        "kit_dutp_buffer", "kit_second_strand", "kit_cdna_beads", "kit_purify_cdna",
        "kit_end_prep_mix", "kit_prep",
    ), synthesis_reference)
    hairpin = il.NEBNEXT_HAIRPIN_MODEL
    adapter_window = (
        Segment("hairpin stem interval", hairpin.right_stem, inferred=True),
        Segment("dT", hairpin.overhang_3, inferred=True),
    )
    adapter_view = Scene()
    adapter_view.strand("reference adapter end", adapter_window)
    adapter = g.input("multiplex_oligos", "Inferred dT-ended NEBNext hairpin family",
                      MaterialKind.ADAPTER, state=adapter_view, source=vendor, inferred=True)

    ready_to_ligate = deepcopy(tailed.state)
    contacts = []
    for recipient in tuple(ready_to_ligate.overhangs):
        donor_strand = f"hairpin at {recipient.strand} strand end"
        ready_to_ligate.anneal(donor_strand, adapter_window, to=recipient.strand,
                               pair=("dT", recipient.first),
                               label="Regional NEBNext adaptor")
        donor = ready_to_ligate.ligation_end(donor_strand, "dT", kind="cohesive",
                                             polarity="3-prime", owner="adapter")
        contacts.append((donor, recipient))
    ligase = g.input("kit_ligase", "NEBNext ligation mix", MaterialKind.CATALYST, source=vendor)
    closed = Dumbbell(
        Construct((insert,)), hairpin.sequence, hairpin.sequence,
        name="Inferred full hairpins on the dA-tailed directional cDNA",
        left_stem_length=hairpin.stem_len, right_stem_length=hairpin.stem_len,
    )
    ligated = g.product("ligated_cdna", "Hairpin-ligated directional cDNA",
                        MaterialKind.MOLECULAR, state=closed, inferred=True)
    g.react("kit_ligate", "INFERRED — ligate NEBNext hairpin adapters", StepKind.LIGATION,
            ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
            (ligated,), source=vendor, geometry=AdapterLigationGeometry.known(
                "cohesive", ready_to_ligate, contact_pairs=tuple(contacts),
                statement="Both modeled dA:dT contacts are on opposite ends of the same "
                          "retained cDNA. E7335 prints the folded sequence used in this "
                          "compatible reference. Actual kit stock remains open."))
    user = g.input("user_enzyme", "NEBNext USER enzyme", MaterialKind.CATALYST, source=vendor)
    opened = OpenedDumbbell(closed, il.NEBNEXT_USER_OPENED, il.NEBNEXT_USER_OPENED,
                             name="Inferred USER-opened cDNA bearing both adapter contacts")
    template = g.product("opened_cdna", "USER-opened directional cDNA", MaterialKind.MOLECULAR,
                         state=opened, inferred=True)
    g.react("kit_user", "INFERRED adapter regions — open the distal loops with USER",
            StepKind.DIGESTION, ((ligated, InputRole.TEMPLATE), (user, InputRole.CATALYST)),
            (template,), source=vendor)
    cleanup_reference = PERIOD_GUIDE + "; § 1.8 adapter-ligated DNA cleanup"
    cleanup_beads = g.input("opened_cdna_beads", "Guide SPRIselect or NEBNext beads",
                            MaterialKind.SELECTION, inferred=True, source=cleanup_reference)
    bound = g.product("opened_cdna_bound", "Reference adapter-ligated DNA retained on beads",
                      MaterialKind.MOLECULAR, state=template.state, inferred=True)
    depleted = g.product("opened_cdna_supernatant", "Removed reference bead supernatant",
                         MaterialKind.WASTE, inferred=True)
    g.react("kit_capture_opened_cdna", "INFERRED — bind the USER-opened cDNA to beads",
            StepKind.AFFINITY_CAPTURE,
            ((template, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
            (bound, depleted), source=cleanup_reference)
    g.discard(depleted, "This solution is removed in the reference cleanup.")
    ethanol = g.input("opened_cdna_wash", "Guide ethanol wash solution",
                      MaterialKind.CONDITION, inferred=True, source=cleanup_reference)
    washed = g.product("opened_cdna_washed", "Reference DNA retained on washed beads",
                       MaterialKind.MOLECULAR, state=bound.state, inferred=True)
    wash_waste = g.product("opened_cdna_wash_waste", "Removed ethanol wash fractions",
                           MaterialKind.WASTE, inferred=True)
    g.react("kit_wash_opened_cdna", "INFERRED — wash the retained bead fraction",
            StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
            (washed, wash_waste), source=cleanup_reference)
    g.discard(wash_waste, "The guide removes the wash fractions before elution.")
    eluent = g.input("opened_cdna_eluent", "Guide dilute TE elution solution",
                     MaterialKind.CONDITION, inferred=True, source=cleanup_reference)
    eluate = g.product("opened_cdna_eluate", "Reference adapter-ligated DNA eluate for PCR",
                       MaterialKind.MOLECULAR, state=washed.state, inferred=True)
    bead_residue = g.product("opened_cdna_bead_residue", "Used beads and possible DNA carryover",
                             MaterialKind.MOLECULAR, inferred=True)
    g.react("kit_elute_opened_cdna", "INFERRED — transfer the recovered DNA solution for PCR",
            StepKind.EXTRACTION, ((washed, InputRole.TEMPLATE), (eluent, InputRole.CONDITION)),
            (eluate, bead_residue), source=cleanup_reference)
    g.mark_terminal(Terminal(bead_residue.id, Disposition.UNRESOLVED,
                             "Used beads lie outside the recovered PCR input."))
    g.declare_reviewed_scope((
        "opened_cdna_beads", "kit_capture_opened_cdna", "opened_cdna_wash",
        "kit_wash_opened_cdna", "opened_cdna_eluent", "kit_elute_opened_cdna",
    ), cleanup_reference)
    polymerase = g.input("pcr_polymerase", "NEBNext Ultra II Q5 Master Mix",
                         MaterialKind.CATALYST, source=vendor)
    forward = g.input("pcr_forward", INDEX_FORWARD.name, MaterialKind.OLIGO,
                      state=INDEX_FORWARD, source=INDEX_SOURCE, inferred=True)
    reverse = g.input("pcr_reverse", INDEX_REVERSE.name, MaterialKind.OLIGO,
                      state=INDEX_REVERSE, source=INDEX_SOURCE, inferred=True)
    single = Construct((
        Segment("USER-opened Read 1 arm", opened.left.right_arm, "r1", inferred=True),
        insert, Segment("Retained insert dA", closed.insert_overhang),
        Segment("USER-opened Read 2 arm", opened.right.left_arm, "r2", inferred=True),
    ), name="Representative unmarked strand after separation")
    separated = g.product("pcr_strand", single.name, MaterialKind.MOLECULAR,
                          state=single, chemical_state=single, inferred=True)
    initial_heat = g.input("pcr_initial_heat", "Initial PCR denaturation",
                           MaterialKind.CONDITION, source=PERIOD_GUIDE)
    g.react("kit_separate_strand", "Separate the USER-opened strands in the PCR reaction",
            StepKind.THERMAL_TREATMENT, ((eluate, InputRole.TEMPLATE),
                                         (initial_heat, InputRole.CONDITION)), (separated,),
            source=PERIOD_GUIDE, changes_molecule=False,
            reason="This view follows the representative productive strand. The dUTP-marked "
                   "second-strand population is not assigned a physical removal.")
    i7_contact_len = len(opened.right.left_arm) + len(closed.insert_overhang)
    first = PrimerExtension(single, INDEX_REVERSE, i7_contact_len,
                            "The i7 primer can pair across the retained dA and opened adapter arm.")
    daughter = first.product("First strand copied from the indexed i7 primer")
    i7_copy = g.product("index_first_copy", daughter.name, MaterialKind.MOLECULAR,
                        state=daughter, chemical_state=daughter, inferred=True)
    g.react("kit_index_first_copy", "Extend the i7 primer to copy the opposite opened arm",
            StepKind.EXTENSION, ((separated, InputRole.TEMPLATE), (reverse, InputRole.STRUCTURAL),
                                 (polymerase, InputRole.CATALYST)),
            (i7_copy,), geometry=first, source=INDEX_SOURCE)
    reciprocal = PrimerExtension(daughter, INDEX_FORWARD, len(il.TRUSEQ_READ1),
                                 "The universal primer pairs with the new complementary Read 1 arm.")
    completed = reciprocal.product("Compatible full NEBNext directional library strand")
    library_pcr = g.product("kit_indexed", "Indexed directional library before final cleanup",
                            MaterialKind.MOLECULAR, state=completed, inferred=True)
    g.react("kit_pcr", "Amplify and complete the P5-side end from the universal primer",
            StepKind.PCR, ((i7_copy, InputRole.TEMPLATE), (polymerase, InputRole.CATALYST),
                           (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL)),
            (library_pcr,), source=INDEX_SOURCE,
            geometry=PCRGeometry.exact(
                daughter, PCRPrimer(reverse.label, INDEX_REVERSE.top(), i7_contact_len),
                PCRPrimer(forward.label, INDEX_FORWARD.top(), len(il.TRUSEQ_READ1)),
                statement="Both source-supported candidate primers pair on the inferred "
                          "daughter. The forward primer adds the P5-side outer sequence.",
            ))
    indexed_beads = g.input("indexed_cdna_beads", "Post-PCR library cleanup beads",
                            MaterialKind.SELECTION, source=PERIOD_GUIDE)
    wasted = g.product("indexed_cleanup_waste", "Removed PCR cleanup fractions", MaterialKind.WASTE)
    library = g.product("library", "Recovered DART-seq directional indexed library",
                        MaterialKind.LIBRARY, state=completed, inferred=True)
    g.react("kit_cleanup_indexed", "Recover the indexed directional library",
            StepKind.CLEANUP, ((library_pcr, InputRole.TEMPLATE),
                               (indexed_beads, InputRole.SELECTION)), (library, wasted),
            source=PERIOD_GUIDE, changes_molecule=False)
    g.discard(wasted, "Removed during the guide's final PCR cleanup.")
    g.declare_reviewed_scope((initial_heat.id, "kit_separate_strand", "kit_index_first_copy",
                             indexed_beads.id, "kit_cleanup_indexed"), PERIOD_GUIDE)
    acquisition_source = "Meyer 2019, Next-generation sequencing, PMC6884681 JATS line 197"
    platform = g.input("hiseq_4000", "Illumina HiSeq 4000",
                       MaterialKind.CONDITION, source=acquisition_source)
    loaded = g.product("loaded_library", "Indexed RNA-derived library presented for acquisition",
                       MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
    g.react("load_library", "Present the completed directional library for sequencing",
            StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((platform.id,"load_library",loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(
        library=completed, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Index 1 (i7)"),
        read_lengths=READ_LENGTHS,
        limitation=SEQUENCING_UNAVAILABLE + " " + SEQUENCING_ENDING,
    ))
    reviewed = ["cells", "fusion_plasmid", "fugene", "transfect", "growth", "deaminate",
                "trizol", "extract", "dnase", "dnase_step", "allocate_rna",
                "multiplex_oligos", "kit_ligase", "kit_ligate", "user_enzyme", "kit_user",
                "pcr_polymerase", "pcr_forward", "pcr_reverse", "kit_pcr", "library"]
    g.declare_reviewed_scope(reviewed, source)
    return g.require_publishable()
