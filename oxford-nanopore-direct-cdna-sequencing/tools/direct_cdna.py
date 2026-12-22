"""Oxford Nanopore SQK-DCS109 direct-cDNA workflow."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import reported_adapter_end
import nanopore_library as ont
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, complement_segments, oligo, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import SequencingPlan, Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal
from protocol_model import molecule, role as molecular_role

TITLE = "Oxford Nanopore Direct cDNA Sequencing — SQK-DCS109"
NOTES = "01_direct-cdna.html"
VENDOR_PROTOCOL = ('Oxford Nanopore <a href="https://content.protocols.io/files/c2egbafcf.pdf">Direct cDNA Sequencing</a> '
                   '(DCS_9090_v109_revL_14Aug2019, last update 22 December 2020).')
VNP_EVIDENCE = ('<a href="https://doi.org/10.1038/s41592-022-01714-w">Begik et al., Nature Methods</a>, '
                'Methods “Annealing-based dcDNA-seq library preparation with TGIRT”; printed DCS109-derived VNP.')
BERNARD_SSP_NOTEBOOK = (
    "https://github.com/FlorianBrnrd/elegans-trans-splicing/blob/"
    "053459e186b7229a786088fa7552613a5e7ab2b8/notebooks/pre-processing.ipynb")
PYCHOPPER_PRIMER_REFERENCE = (
    "https://github.com/nanoporetech/pychopper/blob/"
    "b72e7b013f2421dccab8ee556722b5ae317fb37b/pychopper/primer_data/cDNA_SSP_VNP.fas"
)
RESTRANDER_DCS109_REFERENCE = (
    "https://raw.githubusercontent.com/mritchielab/restrander/"
    "c82851414b3c9471b44a5dcbc1ff1133db22936c/config/DCS109.json"
)
SSP_EVIDENCE = (
    '<a href="https://doi.org/10.1038/s41467-023-36915-0">Bernard et al. 2023</a>, '
    f'<a href="{BERNARD_SSP_NOTEBOOK}">publication-day preprocessing notebook, §4</a>. '
    "The 26-base motif was used to recognize the supplied-SSP interval in kit-matched MinION reads. "
    f'<a href="{PYCHOPPER_PRIMER_REFERENCE}">ONT September 2019 Pychopper</a> and '
    f'<a href="{RESTRANDER_DCS109_REFERENCE}">the DCS109 Restrander configuration</a> '
    "use the same recognition target.")
V14_PR2_SOURCE = (
    "https://nanoporetech.com/document/ligation-sequencing-v14-direct-cdna-sequencing"
)
DCS109_WORKFLOW = (
    "https://nanoporetech.com/api/assets/f/196663/d2a606a80c/"
    "2019_01_07_sqk_dcs109_workflow_v1-g4jzdb0pmrgkmvabouvye-3047d6747c69bf20de37e9c76169d02c.svg"
)
DUAL_ENTRY_EVIDENCE = (
    f'<a href="{DCS109_WORKFLOW}">ONT historical SQK-DCS109 workflow artwork v1</a>, '
    '"Ligation of sequencing adapters" panel.'
)
PR2_CONTACT_EVIDENCE = (
    f'<a href="{V14_PR2_SOURCE}">ONT V14 direct-cDNA primer table</a> and '
    + SSP_EVIDENCE
)
SOURCE = ('Commercial protocol: Oxford Nanopore <a href="https://nanoporetech.com/document/chemistry-technical-document">Chemistry Technical Document</a> '
          '(CHTD_500_v1_revAV_24July2026, historical "Direct cDNA Sequencing Kit" SQK-DCS109 section) and kit comparison in the Oxford Nanopore '
          '<a href="https://store.nanoporetech.jp/sites/default/files/s3/literature/product-brochure.pdf">product brochure</a> (BR_1009(EN)_V5_30Nov2020, "Which RNA kit?"). ' + VENDOR_PROTOCOL)
END_PREP_SOURCE = "NEB #E7546S/L v4.0, September 2022, p. 1, Applications"
CAVEAT = (
    "The conditional VNP sequence comes from the Begik et al. DCS109 adaptation with TGIRT and a complementary oligo. "
    "Bernard et al. use a recognition motif for the supplied SSP in a separate DCS109 MinION workflow. "
    "The VNP and copied SSP regions in this Rev L PromethION diagram are conditional. "
    "The V14 PR2 order supplies a candidate historical contact on the copied SSP interval. "
    "Exact SSP chemistry, the supplied Rev L PR2 order and both native outer sequencing boundaries remain open. "
    "The Rev L manual also allows an independent prepared-cDNA entry at end preparation."
)
SEQUENCING_MECHANISM = "nanopore_motor"
SEQUENCING_LIMITATION = (
    "A motor drives one cDNA strand through the pore from its adapter-bearing 5′ end. "
    "The kit artwork shows a motor at each duplex end, so either strand can supply a read. "
    "Both motor arms and the first and last base retained by base calling remain open."
)
# Begik et al. report these bases in an adaptation of SQK-DCS109. The
# vendor manual documents the component name, but does not print its bases.
VNP_HANDLE = Segment("VNP 5′ handle", "ACTTGCCTGTCGCTCTATCTTC", "r1", inferred=True)
VNP_DT = Segment("VNP dT tract", "T" * 20, "r1", inferred=True)
VNP_ANCHOR = Segment("VNP degenerate VN anchor", "VN", "r1", placeholder=True, inferred=True)
VNP_PARTS = (VNP_HANDLE, VNP_DT, VNP_ANCHOR)
RNA_BODY = molecular_role("transcript and variable 3′ anchoring context")
RNA_TAIL = Segment("paired region of RNA poly(A) tail", "A" * len(VNP_DT.top), "r1", inferred=True)
# The positive read motif supports a regional inference. It gives no
# chemical ordering or modification specification for the Rev L stock.
SSP_HANDLE = "TTTCTGTTGGTGCTGATATTGCT"
SSP_ANCHOR = "GGG"
SSP_MOTIF = SSP_HANDLE + SSP_ANCHOR
C_TRACT = Segment("Illustrated template-switch C tract", revcomp(SSP_ANCHOR), "r2",
                  inferred=True, note="Representative C tract; the length in a native reaction can vary.")
FIRST_COPY_PARTS = (*VNP_PARTS, molecular_role("first-strand cDNA"), C_TRACT)
COPIED_SSP = Segment("Conditional copied SSP interval", revcomp(SSP_HANDLE), "r2", inferred=True,
                     note="Reverse complement of the SSP-associated handle from the kit-matched study.")
# V14 prints this full primer with a 5′ phosphate. The Rev L model uses
# only the bases that match the same-kit Bernard recognition interval.
V14_PR2 = "TTTCTGTTGGTGCTGATATTGC"
PR2_CANDIDATE = Segment("Candidate Rev L PR2", V14_PR2, "r3", inferred=True)
PR2_SITE = Segment("Candidate PR2 window in copied SSP", revcomp(V14_PR2), "r2", inferred=True)
CDNA_PARTS = (*FIRST_COPY_PARTS, COPIED_SSP)
CDNA = Construct(CDNA_PARTS, name="strand-switched first-strand sequence")


def vnp_sequence():
    return "".join(part.top for part in VNP_PARTS)


def oligos():
    return (oligo("INFERRED — Rev L VNP assignment", VNP_PARTS, mods="/5Phos/"),)


def pr2_contact(first_strand):
    """Place the fully paired candidate on the retained first strand."""
    parts = first_strand.strands["first strand"].segs
    handle = parts[-1].top
    if not handle.endswith(PR2_SITE.top):
        raise ValueError("the candidate PR2 must pair at the copied SSP terminus")
    toward_transcript = Segment("Copied SSP base on the extension side of PR2",
                                handle[:-len(PR2_SITE.top)], "r2", inferred=True)
    view = Scene()
    view.strand("first strand", [*parts[:-1], toward_transcript, PR2_SITE],
                label="Retained first cDNA", mod5="P")
    view.anneal("PR2", [PR2_CANDIDATE], to="first strand",
                pair=(PR2_CANDIDATE.name, PR2_SITE.name), label="Conditional PR2 contact")
    view.mark("PR2", PR2_CANDIDATE.name, "3′ extension ←")
    return view


MOTOR_FIVE_PRIME = {
    "top": "[motor + leader (not published) + AMX AATGT…arm (inferred, adapter stock)] …",
    "bottom": "… [motor + leader (not published) + AMX AATGT…arm (inferred, adapter stock)]",
}
# INFERRED SQK-DCS109 AMX DNA strands (ref/concepts/ont_adapter_disclosure.md, class b):
# ONT's Dorado SQK-LSK109 templates give the R9-era top strand AATGT + 22-nt arm + dT and a
# 22-nt partner strand.  Drawn inferred for the R9-era DCS109 Adapter Mix.
AMX = ont.ligation_adapter("SQK-DCS109")


def amx_stock():
    """INFERRED DCS109 Adapter Mix DNA strands with the motor and leader left unpublished."""
    sc = Scene()
    sc.strand("AMX top", ont.adapter_top_segments(AMX, prefix="AMX"), mod5=ont.MOTOR_NOT_PUBLISHED,
              label="INFERRED — AMX top strand (Dorado LSK109 template)")
    sc.anneal("AMX partner", ont.adapter_bottom_segments(AMX, prefix="AMX"), to="AMX top",
              pair=ont.adapter_pair_names("AMX"),
              label="INFERRED 22-nt partner strand (3′ continuation not published)")
    sc.ligation_end("AMX top", "AMX 3′ dT", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def ligated_cdna(tailed):
    """Draw each cDNA strand from its ligation junction, with its adapter side labelled.

    The vendor does not print the Rev L adapter strands, so their bodies stay in the 5′
    label. Each displayed strand starts at the adapter-donated 3′ dT of the seam and runs
    through the retained cDNA to its end-prep 3′ dA; the ligation chemistry for that distal
    dA end is not documented for this kit and is not drawn as a joined strand.
    """
    first = tailed.strands["top"].segs
    second = tailed.strands["bottom"].segs
    first_t = Segment("adapter dT at the VNP-side joint", "T", "r2")
    second_t = Segment("adapter dT at the PR2-side joint", "T", "r2")
    scene = Scene()
    scene.strand("top", [first_t, *first], mod5=MOTOR_FIVE_PRIME["top"],
                 label="Conditional VNP-bearing motor-entry strand")
    scene.anneal("bottom", [second_t, *second], to="top", pair=(second[-1].name, first_t.name),
                 unpaired=tuple(part.name for part in second if part.is_role_token()),
                 mod5=MOTOR_FIVE_PRIME["bottom"],
                 label="Conditional PR2-bearing motor-entry strand")
    scene.junction("top", first_t.name, first[0].name, "VNP-side ligation bond")
    scene.junction("bottom", second_t.name, second[0].name, "PR2-side ligation bond")
    return scene


def _hybrid(parts, *, label):
    scene = Scene()
    scene.strand("poly(A) RNA", (RNA_BODY, RNA_TAIL))
    # Only the A:T contact is assigned. Native transcript and anchor bases vary.
    scene.anneal(label, parts, to="poly(A) RNA",
                 pair=(VNP_DT.name, RNA_TAIL.name), mod5="P",
                 unpaired=tuple(part.name for part in parts if part != VNP_DT))
    return scene


def _cleanup(g, key, template, beads, wash, elution, *, source, state=None):
    selection = g.input(key + "_beads", beads + " AMPure XP; " + wash, MaterialKind.SELECTION, source=source)
    kept = g.product(key + "_cleaned", template.label + "; purified in " + elution,
                     template.kind, state=template.state if state is None else state)
    waste = g.product(key + "_waste", "AMPure supernatant and washes", MaterialKind.WASTE)
    g.react(key, "AMPure XP cleanup; elute in " + elution, StepKind.CLEANUP,
            ((template, InputRole.TEMPLATE), (selection, InputRole.SELECTION)), (kept, waste),
            changes_molecule=False, source=source)
    g.discard(waste, "Discarded during bead purification.")
    return kept


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna = g.input("rna", "100 ng poly(A) RNA", MaterialKind.MOLECULAR,
                  state=molecule("poly(A) RNA", (RNA_BODY, molecular_role("poly(A) tail"))),
                  primary=True)
    primer = g.input("rt_primer", "VNP reverse transcription primer",
                     MaterialKind.OLIGO, state=vnp_sequence(),
                     inferred=True, source=VNP_EVIDENCE)
    dntps = g.input("dntps", "dNTPs", MaterialKind.MOLECULAR)
    annealed = g.product("annealed", "RNA with annealed VNP", MaterialKind.MOLECULAR,
                         state=_hybrid(VNP_PARTS, label="VNP"), inferred=True)
    carried_vnp = g.product("carried_vnp", "VNP in the same annealed complex", MaterialKind.OLIGO,
                            state=primer.state, inferred=True, source=VNP_EVIDENCE)
    g.react("anneal_vnp", "VNP pairs with the poly(A) RNA tail",
            StepKind.HYBRIDIZATION, ((rna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                                     (dntps, InputRole.NUCLEOTIDES)),
            (annealed, carried_vnp), source=VENDOR_PROTOCOL)
    ssp = g.input("strand_switch_primer", "SSP with a conditional recognition interval",
                  MaterialKind.OLIGO, inferred=True, source=VENDOR_PROTOCOL + " " + SSP_EVIDENCE)
    rt = g.input("rt", "Maxima H Minus Reverse Transcriptase", MaterialKind.CATALYST)
    strand_switch_buffer = g.input("strand_switch_buffer", "RT buffer and RNaseOUT",
                                   MaterialKind.CONDITION)
    rt_mix = g.product("rt_mix", "VNP-primed RNA mixed with SSP", MaterialKind.MOLECULAR,
                       state=annealed.state, inferred=True)
    mixed_ssp = g.product("mixed_ssp", "SSP present in the reverse-transcription mixture",
                          MaterialKind.OLIGO, inferred=True, source=ssp.source)
    g.react("mix_ssp", "Mix the VNP-primed RNA with SSP before adding reverse transcriptase",
            StepKind.GENERIC, ((annealed, InputRole.TEMPLATE), (ssp, InputRole.STRUCTURAL),
                               (strand_switch_buffer, InputRole.CONDITION)),
            (rt_mix, mixed_ssp), changes_molecule=False, source=VENDOR_PROTOCOL,
            reason="Rev L pre-incubates this mixture at 42 °C for 2 min before adding reverse transcriptase.")
    copied = g.product("first_copy_hybrid", "Transient RNA:cDNA hybrid before copying the SSP handle",
                       MaterialKind.MOLECULAR, state=_hybrid(FIRST_COPY_PARTS, label="first cDNA"),
                       inferred=True)
    g.react("reverse_transcribe", "Reverse transcriptase copies the RNA and adds terminal cytosines",
            StepKind.REVERSE_TRANSCRIPTION,
            ((rt_mix, InputRole.TEMPLATE), (carried_vnp, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST), (dntps, InputRole.NUCLEOTIDES)), (copied,),
            source=VENDOR_PROTOCOL + " " + SSP_EVIDENCE)
    hybrid = g.product("hybrid", "strand-switched RNA:cDNA hybrid", MaterialKind.MOLECULAR,
                       state=_hybrid(CDNA_PARTS, label="strand-switched cDNA"), inferred=True)
    g.react("copy_ssp", "Template switching copies the SSP-derived region at the cDNA end",
            StepKind.TEMPLATE_SWITCHING, ((copied, InputRole.TEMPLATE), (mixed_ssp, InputRole.STRUCTURAL),
                                         (rt, InputRole.CATALYST)), (hybrid,),
            source=VENDOR_PROTOCOL + " " + SSP_EVIDENCE,
            reason="The SSP already present in the reverse-transcription mix supplies the copied region.")
    rnase = g.input("rnase", "RiboShredder or RNase Cocktail Enzyme Mix", MaterialKind.CATALYST)
    first_strand = Scene()
    first_strand.strand("first strand", CDNA_PARTS, mod5="P")
    digest = deepcopy(first_strand)
    digest.strand("RNA-derived material", [molecular_role("RNA digestion products and possible residual template")],
                  label="Separate RNA lineage before AMPure recovery")
    single = g.product("single_cdna", "single-stranded cDNA and RNA digestion products",
                       MaterialKind.MOLECULAR, state=digest, inferred=True)
    g.react("remove_rna", "Digest the RNA strand of the hybrid",
            StepKind.DIGESTION, ((hybrid, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
            (single,), source=VENDOR_PROTOCOL)
    clean_first = _cleanup(g, "clean_first", single, "17 µL", "two 70% ethanol washes",
                           "20 µL water", source=VENDOR_PROTOCOL, state=first_strand)

    pr2 = g.input("pr2", "PR2 second-strand primer with candidate contact", MaterialKind.OLIGO,
                  state=V14_PR2, inferred=True, source=PR2_CONTACT_EVIDENCE)
    second_pol = g.input("second_strand_polymerase", "LongAmp Taq 2× Master Mix",
                         MaterialKind.CATALYST)
    primed = g.product("primed_cdna", "First cDNA with a candidate PR2 contact",
                       MaterialKind.MOLECULAR, state=pr2_contact(clean_first.state), inferred=True)
    g.react("anneal_pr2", "INFERRED — PR2 pairs with the copied SSP end",
            StepKind.HYBRIDIZATION, ((clean_first, InputRole.TEMPLATE), (pr2, InputRole.STRUCTURAL)),
            (primed,), source=VENDOR_PROTOCOL + " " + PR2_CONTACT_EVIDENCE)
    first_parts = primed.state.strands["first strand"].segs
    extended = Scene()
    extended.strand("top", first_parts, label="Retained first cDNA", mod5="P")
    second_parts = complement_segments(first_parts[:-1])
    extended.anneal("bottom", [PR2_CANDIDATE, *second_parts], to="top",
                    pair=(PR2_CANDIDATE.name, PR2_SITE.name),
                    unpaired=tuple(part.name for part in second_parts if part.is_role_token()),
                    label="Complementary cDNA extended from the candidate PR2")
    duplex = g.product("duplex", "duplex cDNA retaining both conditional primer-derived regions", MaterialKind.MOLECULAR,
                       state=extended, inferred=True)
    g.react("second_strand", "Extend the annealed PR2 to copy the first cDNA",
            StepKind.EXTENSION, ((primed, InputRole.TEMPLATE), (second_pol, InputRole.CATALYST)),
            (duplex,), source=VENDOR_PROTOCOL + " " + PR2_CONTACT_EVIDENCE,
            reason="The manual combines PR2 and LongAmp in the same one-cycle reaction. "
                   "Separate molecular panels distinguish annealing and extension; the PR2 register is conditional.")
    clean_duplex = _cleanup(g, "clean_duplex", duplex, "40 µL", "two 70% ethanol washes",
                            "21 µL water", source=VENDOR_PROTOCOL)

    qc_source = VENDOR_PROTOCOL + " Strand-switched DNA recovery and End-prep, p. 4."
    cdna_sample = g.product("cdna_qc_sample", "1 µL strand-switched cDNA for analytical QC",
                            MaterialKind.QC, state=clean_duplex.state)
    prep_cdna = g.product("cdna_for_end_prep", "20 µL retained duplex cDNA for end preparation",
                          MaterialKind.MOLECULAR, state=clean_duplex.state)
    g.react("sample_duplex_cdna", "Separate the size, quantity and quality assay sample",
            StepKind.SPLIT, ((clean_duplex, InputRole.TEMPLATE),), (cdna_sample, prep_cdna),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(cdna_sample.id, Disposition.QC,
                             "Source analytical aliquot outside end preparation."))

    end_mix = g.input("end_prep_mix", "NEBNext Ultra II End Prep enzyme mix and buffer",
                      MaterialKind.CATALYST)
    repaired_insert = Construct([*prep_cdna.state.strands["top"].segs[:-2], COPIED_SSP],
                                name="Representative retained cDNA")
    end_prep_molecule = EndPreparedDuplex(repaired_insert, five_prime_phosphate=True,
                                       three_prime_overhang="A", overhang_inferred=False)
    tailed = g.product("tailed", "End-repaired dA-tailed duplex cDNA", MaterialKind.MOLECULAR,
                       state=dA_tailed_scene(end_prep_molecule, label="Inferred VNP-bearing end-prepared cDNA"),
                       inferred=True)
    g.react("end_prep", "Repair and dA-tail recovered cDNA",
            StepKind.END_REPAIR, ((prep_cdna, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
            (tailed,), source=VENDOR_PROTOCOL + " " + END_PREP_SOURCE)
    clean_tailed = _cleanup(g, "clean_end", tailed, "60 µL", "two 70% ethanol washes",
                            "30 µL water", source=VENDOR_PROTOCOL)
    adapter = g.input("adapter", "SQK-DCS109 Adapter Mix; motor-loaded dT ends (DNA strands inferred)",
                      MaterialKind.ADAPTER, state=amx_stock(), inferred=True,
                      source=VENDOR_PROTOCOL + "; DNA strands INFERRED from " + ont.DORADO_LOCATOR)
    ligase = g.input("ligase", "NEB Blunt/TA Ligase Master Mix", MaterialKind.CATALYST)
    library = g.product("library", "motor-adapted PCR-free cDNA library",
                        MaterialKind.LIBRARY, state=ligated_cdna(clean_tailed.state), inferred=True,
                        source=DUAL_ENTRY_EVIDENCE + " Complete adapter bases unassigned.")
    adapter_end = reported_adapter_end(
        "SQK-DCS109 sequencing adapter", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", substrate_scenes=(clean_tailed.state,),
        statement="Historical DCS109 section of CHTD_500 Rev AV documents cDNA dA and adapter dT. "
                  "VNP identity remains conditional, and insert length and complete adapter structure remain open.")
    g.react("ligate", "Ligate motor-loaded dT adapters at the two cDNA ends",
            StepKind.LIGATION,
            ((clean_tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (library,), geometry=adapter_end,
            source=VENDOR_PROTOCOL + " " + DUAL_ENTRY_EVIDENCE)
    clean_library = _cleanup(g, "clean_library", library, "40 µL", "two Wash Buffer washes",
                             "25 µL Elution Buffer", source=VENDOR_PROTOCOL)
    load_source = VENDOR_PROTOCOL + " PromethION priming and loading, p. 6."
    aliquot = g.product("promethion_aliquot", "24 µL of cleaned cDNA for loading",
                        MaterialKind.MOLECULAR,state=clean_library.state)
    quant = g.product("library_quant_sample", "1 µL final library for Qubit quantification",
                      MaterialKind.QC, state=clean_library.state)
    g.react("select_cdna_for_load", "Separate Qubit sample and retained loading stock",
            StepKind.SPLIT, ((clean_library,InputRole.TEMPLATE),), (aliquot,quant),
            changes_molecule=False,source=VENDOR_PROTOCOL + " Final library recovery and loading, pp. 5–6.")
    g.mark_terminal(Terminal(quant.id,Disposition.QC, "Independent analytical aliquot."))
    sqb = g.input("sequencing_buffer", "75 µL Sequencing Buffer", MaterialKind.CONDITION,
                  source=load_source)
    lb = g.input("loading_beads", "51 µL Loading Beads", MaterialKind.CONDITION, source=load_source)
    load_mix = g.product("promethion_load_mix", "150 µL prepared library loading mixture",
                         MaterialKind.MOLECULAR,state=aliquot.state)
    g.react("prepare_load", "Mix selected cDNA with Sequencing Buffer and Loading Beads",
            StepKind.GENERIC, ((aliquot,InputRole.TEMPLATE),(sqb,InputRole.CONDITION),(lb,InputRole.CONDITION)),
            (load_mix,),changes_molecule=False,source=load_source)
    flow_cell = g.input("promethion_flow_cell", "PromethION flow cell with inlet port 1 exposed", MaterialKind.CONDITION,
                        source=load_source)
    priming_mix = g.input("priming_mix", "Rev L Flush Buffer and Flush Tether priming mix",
                          MaterialKind.MOLECULAR, source=load_source)
    first_flush = g.product("first_promethion_flush", "First 500 µL inlet flush", MaterialKind.CONDITION)
    second_flush = g.product("second_promethion_flush", "Second 500 µL inlet flush", MaterialKind.CONDITION)
    g.react("allocate_promethion_flushes", "Allocate two portions of the same priming mix",
            StepKind.SPLIT, ((priming_mix, InputRole.TEMPLATE),), (first_flush, second_flush),
            changes_molecule=False, source=load_source)
    once_flushed = g.product("promethion_once_flushed", "PromethION flow cell after its first inlet flush",
                             MaterialKind.CONDITION)
    g.react("first_prime_promethion", "Flush inlet port 1 and wait before the second flush", StepKind.GENERIC,
            ((flow_cell, InputRole.CONDITION), (first_flush, InputRole.CONDITION)), (once_flushed,),
            changes_molecule=False, source=load_source)
    primed = g.product("primed_promethion", "PromethION flow cell ready for library loading", MaterialKind.CONDITION)
    g.react("second_prime_promethion", "Complete the second flush through inlet port 1", StepKind.GENERIC,
            ((once_flushed, InputRole.CONDITION), (second_flush, InputRole.CONDITION)), (primed,),
            changes_molecule=False, source=load_source)
    loaded = g.product("promethion_loaded", "PCR-free cDNA loaded through PromethION inlet port 1",
                       MaterialKind.LIBRARY,
                       state=load_mix.state)
    g.react("load_promethion", "Apply the prepared library through the inlet port", StepKind.GENERIC,
            ((load_mix,InputRole.TEMPLATE),(primed,InputRole.CONDITION)), (loaded,),
            changes_molecule=False,source=load_source)
    acquisition = g.product("loaded_cdna_library", "Loaded PromethION library ready for sequencing",
                            MaterialKind.LIBRARY, state=loaded.state)
    g.react("hold_promethion_before_sequencing", "Seal the inlet and hold the loaded library before sequencing",
            StepKind.GENERIC, ((loaded, InputRole.TEMPLATE),), (acquisition,),
            changes_molecule=False, source=load_source,
            reason="Rev L specifies at least 10 minutes between loading and acquisition.")
    strand = Construct(acquisition.state.strands["top"].segs,
                       name="Conditional VNP-bearing pore-entry strand")
    g.sequence(acquisition, SequencingPlan(
        library=strand, primers=(), acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "include"}, limitation=SEQUENCING_LIMITATION))
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    return g.require_publishable()
