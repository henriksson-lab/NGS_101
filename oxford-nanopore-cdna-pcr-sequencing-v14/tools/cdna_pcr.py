"""Oxford Nanopore SQK-PCS114 cDNA-PCR workflow."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import SequencingPlan, Terminal, Disposition
# Source-qualified ONT CHTD_500 v1 revAV section15; not inherited kit defaults.
RAPID_ADAPTER = "CCTGTACTTCGTTCAGTTACGTATTGCT"
RTP = "CTTGCCTGTCGCTCTATCTTCAGAGGAG"
CRTA = "CTTGCGGGCGGCGGACTCTCCTCTGAAGATAGAGCGACAGGCAAG"
SSPII_HANDLE = "TTTCTGTTGGTGCTGATATTGCT"
SSPII_UMI = "TTVVVVTTVVVVTTVVVVTTVVVVTTT"
SSPII_AS_WRITTEN = SSPII_HANDLE + SSPII_UMI + "mGmGmG"
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import DetailView, Highlight, InputRole, MaterialKind, ProtocolGraph, StepKind
from protocol_model import molecule, role

TITLE = "Oxford Nanopore cDNA-PCR Sequencing V14 — SQK-PCS114"
NOTES = "01_cdna-pcr.html"
SOURCE = 'Commercial protocol: Oxford Nanopore <a href="https://nanoporetech.com/document/pcr-cdna-sequencing-v14-sqk-pcs114">cDNA-PCR Sequencing V14, SQK-PCS114</a>; separately dated sequence reference: <a href="https://nanoporetech.com/document/chemistry-technical-document">CHTD_500 v1 revAV, section15</a>.'
SUMMARY = "Strand-switch reverse transcription adds a UMI and terminal handles, PCR selects and amplifies full-length cDNA while adding rapid-attachment tags, and a motor-loaded Rapid Adapter prepares one cDNA strand for nanopore sequencing."
CAVEAT = ("Modelled from protocol revision PCS_9200_v114_revF_31Mar2026 (the March 2026 "
          "method) and CHTD_500 rev AV. ONT publishes CRTA, RTP, SSPII, both cDNA primers "
          "and the Rapid Adapter top strand. The RNA–CRTA junction and CRTA overhang polarity "
          "are inferred from RTP extension. ONT does not print the CRTA poly(T)-overhang strand, "
          "the enzyme-free chemistry that joins the Rapid Adapter to the cPRM tags, or the "
          "Rapid Adapter's bottom strand and motor protein (CHTD_500 section 15 lists only RAP T). The July 2026 sequence reference does not by itself establish complete March 2026 reagent-lot identity. Model correction (2026-10-17): the "
          "cPRM reverse primer now includes the published CTTTGTG segment that an earlier "
          "repository transcription omitted.")
# cPRM forward/reverse transcribed from CHTD_500 Rev AV section 15 (local text lines
# 2108 and 2110).  The shared lib reverse constant lacks the 7-nt CTTTGTG tag segment,
# so the published sequences are declared here.
CDNA_PRIMER_FORWARD = ("ATCGCCTACCGTGACAAGAAAGTTGTCGGTGT"
                       "CTTTGTGACTTGCCTGTCGCTCTATCTTC")
CDNA_PRIMER_REVERSE = ("ATCGCCTACCGTGACAAGAAAGTTGTCGGTGT"
                       "CTTTGTGTTTCTGTTGGTGCTGATATTGC")
# Shared 5' tag on both cPRM sequences, computed rather than typed.
CPRM_TAG = CDNA_PRIMER_FORWARD[:next(i for i, (x, y) in enumerate(
    zip(CDNA_PRIMER_FORWARD, CDNA_PRIMER_REVERSE)) if x != y)]
# 3' priming portions: forward matches the RTP 5' end, reverse the SSPII handle.
FORWARD_ANNEAL = next(n for n in range(len(RTP), 0, -1)
                      if CDNA_PRIMER_FORWARD.endswith(RTP[:n]))
REVERSE_ANNEAL = next(n for n in range(len(SSPII_HANDLE), 0, -1)
                      if CDNA_PRIMER_REVERSE.endswith(SSPII_HANDLE[:n]))
_IUPAC = str.maketrans("ACGTVBHDKMRYSWN", "TGCABVDHMKYRSWN")


def _iupac_revcomp(seq: str) -> str:
    return seq.translate(_IUPAC)[::-1]


# RTP pairs with the CRTA 3' end; reverse transcription then copies the remaining
# CRTA 5' region and the poly(A) tail before the transcript (derived, not printed).
CRTA_PAIRED = next(n for n in range(len(RTP), 0, -1) if CRTA.endswith(revcomp(RTP[:n])))
FULL_CDNA = Construct([
    Segment("RT Primer (RTP)", RTP, "r1"),
    Segment("copy of CRTA 5' region", revcomp(CRTA[:len(CRTA) - CRTA_PAIRED]),
            inferred=True),
    Segment("poly(T) copy of poly(A) tail", "T" * 12, placeholder=True),
    Segment("full-length cDNA", "X" * 36, placeholder=True),
    Segment("non-templated C opposite SSPII mGmGmG", "CCC", inferred=True),
    Segment("strand-switch UMI", _iupac_revcomp(SSPII_UMI), "umi", placeholder=True,
            feature=feature("umi", "umi", "degenerate",
                            note="complement of the published SSPII V/T pattern")),
    Segment("SSPII handle complement", revcomp(SSPII_HANDLE), "r2"),
], name="SQK-PCS114 strand-switched cDNA as PCR substrate")
# Derived duplex reference only; not the incoming RT-mixture PCR geometry.
for _part in FULL_CDNA:
    _part.inferred = True
REFERENCE_PCR_GEOMETRY = PCRGeometry.exact(
    FULL_CDNA,
    PCRPrimer("cDNA Primer forward", CDNA_PRIMER_FORWARD, anneal_nt=FORWARD_ANNEAL),
    PCRPrimer("cDNA Primer reverse", CDNA_PRIMER_REVERSE, anneal_nt=REVERSE_ANNEAL),
    statement=("Both cPRM sequences are published in ONT CHTD_500 section 15; their "
               "3' ends match the RTP 5' end and the SSPII handle."))
PCR_TEMPLATE = Construct([
    Segment("cPRM forward 5' tag", CDNA_PRIMER_FORWARD[:-FORWARD_ANNEAL], "r1", inferred=True),
    *FULL_CDNA.segments,
    Segment("cPRM reverse 5' tag complement",
            revcomp(CDNA_PRIMER_REVERSE[:-REVERSE_ANNEAL]), "r2", inferred=True),
], name="SQK-PCS114 PCR product")
FINAL_LIBRARY = None
AMPLIFIED_CDNA = PCR_TEMPLATE


def single(name, segments):
    sc=Scene(); sc.strand(name, list(segments), label=name); return sc


def reaction_state(stage):
    sc = Scene()
    rna = [role("transcript RNA"), Segment("poly(A) tail", "A" * 12, placeholder=True)]
    joined = stage in {"ligated", "trimmed", "first", "switched"}
    if joined:
        rna.append(Segment("retained CRTA", CRTA, inferred=True))
    sc.strand("RNA", rna, label="RNA–CRTA" if joined else "RNA population")
    if stage in {"annealed", "ligated"}:
        sc.anneal("CRTA bottom", [
            role("CRTA bottom-strand body (not printed by ONT)", inferred=True),
            Segment("CRTA poly(T) overhang", "T" * 12, placeholder=True, inferred=True),
        ], to="RNA", pair=("CRTA poly(T) overhang", "poly(A) tail"),
            unpaired=("CRTA bottom-strand body (not printed by ONT)",),
            label="CRTA bottom, 3′ poly(T) paired; ONT does not print its stem")
    if stage == "annealed":
        sc.strand("CRTA retained", [
            Segment("CRTA 5′ end", CRTA[:1], inferred=True),
            Segment("CRTA remaining bases", CRTA[1:]),
        ], label="Retained CRTA strand shown separately; ONT does not print the stem pairing")
        sc.ligation_end("RNA", "poly(A) tail", kind="splinted", polarity="3-prime",
                        owner="substrate", text="RNA 3′ ligation end")
        sc.ligation_end("CRTA retained", "CRTA 5′ end", kind="splinted",
                        polarity="5-prime", text="inferred CRTA 5′ ligation end")
    if joined:
        sc.junction("RNA", "poly(A) tail", "retained CRTA", "inferred RNA–CRTA junction")
    if stage in {"first", "switched"}:
        parts = FULL_CDNA.segments if stage=="switched" else FULL_CDNA.segments[:4]
        sc.strand("cDNA", list(parts), label="INFERRED first-strand structure")
    if stage=="switched":
        sc.strand("SSPII", [Segment("SSPII handle", SSPII_HANDLE),
                  Segment("SSPII UMI", SSPII_UMI, "umi", placeholder=True,
                          feature=feature("umi", "umi", "degenerate")),
                  Segment("SSPII terminal2′O-methyl guanosines", "GGG", note="RNA guanosines;2′O-methyl modification on each G")],
                  label="SSPII component", mod3="mGmGmG (2′O-methyl G3 shown above)")
        sc.note("SSPII", "Terminal3RNA guanosines are2′O-methyl modified; native hybrid alignment unassigned")
    return sc


def amplified_state(segments, *, adapted=False, digested=False):
    sc = Scene.duplex(segments, label="INFERRED selected cPRM product reference")
    if digested:
        sc.strand("residual digestion constituents", [role("possible free primers and ExoI hydrolysates; partition unassigned", inferred=True)],
                  label="independent residual molecular class")
    if adapted:
        sc.strand("motor boundary", [role("Rapid Adapter + motor on the cPRM tag; ONT does not publish the attachment chemistry, RA bottom strand or motor", inferred=True)],
                  label="associated complex; no covalent DNA placement")
    return sc


SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
MOTOR_ADAPTER_NAME = "Rapid Adapter"
SEQUENCING_ENDING = "There is no synthesis sequencing primer. The motor-loaded Rapid Adapter captures one strand of amplified cDNA at the pore and meters that strand through the nanopore; the adapter-bearing end enters first."

def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna = g.input("rna", "poly(A)+ RNA (10 ng) or total RNA (500 ng)", MaterialKind.MOLECULAR,
                  state=reaction_state("rna"), primary=True)
    crta = g.input("crta", f"cDNA RT Adapter (CRTA), double stranded with poly(T) overhang; printed strand {CRTA}",
                   MaterialKind.ADAPTER, state=single("CRTA printed strand", [Segment("CRTA", CRTA)]),
                   source=SOURCE + " (poly(T)-overhang strand bases not printed)")
    anneal_buffer = g.input("annealing_buffer", "Annealing Buffer (AB), 60 °C 5 min then RT 5 min",
                            MaterialKind.CONDITION)
    annealed = g.product("crta_annealed", "CRTA annealed at the end of the poly(A) tail",
                         MaterialKind.MOLECULAR, state=reaction_state("annealed"), inferred=True)
    g.react("anneal_crta", "Anneal the CRTA poly(T) overhang to the poly(A) tail end",
            StepKind.HYBRIDIZATION,
            ((rna, InputRole.TEMPLATE), (crta, InputRole.STRUCTURAL),
             (anneal_buffer, InputRole.CONDITION)), (annealed,))
    t3 = g.input("t3_ligase", "T3 DNA Ligase in StickTogether ligase buffer, RNaseOUT",
                 MaterialKind.CATALYST)
    ligated = g.product("crta_ligated", "RNA ligated to CRTA", MaterialKind.MOLECULAR, state=reaction_state("ligated"), inferred=True)
    # The structural input names the adapter already present in the annealed pool.
    ligation_time = g.input("crta_ligation_setting", "10 min at room temperature",
                            MaterialKind.CONDITION, source=SOURCE)
    g.react("ligate_crta", "INFERRED — Seal the CRTA 5′ end to the RNA 3′ tail",
            StepKind.LIGATION,
            ((annealed, InputRole.TEMPLATE), (crta, InputRole.STRUCTURAL),
             (t3, InputRole.CATALYST), (ligation_time, InputRole.CONDITION)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "splinted", annealed.state,
                statement=("Rev F places CRTA poly(T) at the terminal RNA poly(A), "
                           "then digests the bottom strand before RTP binding. The "
                           "published RTP anneals at the retained CRTA 3′ region and "
                           "extends through its 5′ end toward the RNA. This supports "
                           "the inferred junction and opposite 3′ poly(T) overhang. "
                           "ONT does not print the bottom-strand stem or its modifications.")))
    lexo = g.input("lambda_exo_user", "Lambda Exonuclease and USER enzyme", MaterialKind.CATALYST)
    trimmed = g.product("crta_bottom_removed", "RNA–CRTA with the CRTA bottom strand digested",
                        MaterialKind.MOLECULAR, state=reaction_state("trimmed"), inferred=True)
    hydrolysates = g.product("crta_hydrolysates", "CRTA bottom-strand digestion products", MaterialKind.MOLECULAR)
    digest_time = g.input("crta_digest_setting", "37 °C for 5 min", MaterialKind.CONDITION, source=SOURCE)
    g.react("digest_crta_bottom", "Digest the CRTA bottom strand",
            StepKind.DIGESTION,
            ((ligated, InputRole.TEMPLATE), (lexo, InputRole.CATALYST),
             (digest_time, InputRole.CONDITION)), (trimmed, hydrolysates))
    g.mark_terminal(Terminal(hydrolysates.id, Disposition.UNRESOLVED, "Digested oligo products; component-specific recovery unassigned."))
    rnaclean = g.input("rnaclean_xp", "RNAClean XP beads (42 µl), Short Fragment Buffer washes",
                       MaterialKind.SELECTION)
    purified = g.product("crta_purified", "bead-purified CRTA-ligated RNA", MaterialKind.MOLECULAR, state=reaction_state("trimmed"), inferred=True)
    rnaclean_waste = g.product("rnaclean_supernatant", "RNAClean XP supernatant and SFB washes",
                               MaterialKind.WASTE)
    rnaclean_elution = g.input("rnaclean_elution", "Elute in 12 µl water", MaterialKind.CONDITION, source=SOURCE)
    g.react("purify_crta", "Purify the CRTA-ligated RNA on RNAClean XP beads", StepKind.CLEANUP,
            ((trimmed, InputRole.TEMPLATE), (rnaclean, InputRole.SELECTION),
             (rnaclean_elution, InputRole.CONDITION)),
            (purified, rnaclean_waste))
    g.discard(rnaclean_waste, "removed with the bead supernatant and washes")
    rt_primer = g.input("rt_primer", f"RT Primer (RTP): {RTP}",
                        MaterialKind.OLIGO, state=single("RTP", [Segment("RTP", RTP)]), source=SOURCE)
    rt = g.input("rt", "Maxima H Minus Reverse Transcriptase", MaterialKind.CATALYST)
    first = g.product("first_strand", "first-strand cDNA reaching the RNA 5' end",
                      MaterialKind.MOLECULAR, state=reaction_state("first"), inferred=True)
    rt_setting = g.input("rt_setting", "RTP annealing 5 min at room temperature; RT at 42 °C",
                         MaterialKind.CONDITION, source=SOURCE)
    g.react("reverse_transcribe", "Anneal RTP to the CRTA and reverse-transcribe",
            StepKind.REVERSE_TRANSCRIPTION,
            ((purified, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST), (rt_setting, InputRole.CONDITION)), (first,))
    tso = g.input("tso", f"Strand Switching Primer II (SSPII): {SSPII_AS_WRITTEN}",
                  MaterialKind.OLIGO, state=single("SSPII", [Segment("SSPII handle", SSPII_HANDLE), Segment("SSPII UMI", SSPII_UMI, "umi", placeholder=True, feature=feature("umi", "umi", "degenerate")), Segment("terminal2′O-methyl G3", "GGG", note="RNA guanosines;2′O-methyl modification on each G")]), source=SOURCE)
    full = g.product("full_cdna", "full-length UMI-bearing strand-switched cDNA",
                     MaterialKind.MOLECULAR, state=reaction_state("switched"), inferred=True,
                     source=SOURCE + " (derived first-strand reference; native second-strand/hybrid boundary unassigned)")
    switch_setting = g.input("switch_setting", "42 °C, 30 min total", MaterialKind.CONDITION, source=SOURCE)
    g.react("template_switch", "SSPII pairs with the growing cDNA 3′-end C's; strand switch",
            StepKind.TEMPLATE_SWITCHING,
            ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
             (rt, InputRole.CATALYST), (switch_setting, InputRole.CONDITION)), (full,))
    heat = g.input("rt_heat_kill", "85 °C for 5 min", MaterialKind.CONDITION)
    inactivated = g.product("rt_inactivated", "heat-inactivated RT reaction",
                            MaterialKind.MOLECULAR, state=full.state, inferred=True)
    g.react("heat_inactivate", "Heat-inactivate the reverse transcriptase",
            StepKind.THERMAL_TREATMENT,
            ((full, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (inactivated,))
    ampure1 = g.input("ampure_rt", "AMPure XP beads (40 µl), 80% ethanol washes",
                      MaterialKind.SELECTION)
    rt_clean = g.product("rt_purified", "bead-purified cDNA (22.5 µl; residual hybrid components unassigned)", MaterialKind.MOLECULAR, state=full.state, inferred=True)
    rt_waste = g.product("ampure_rt_supernatant", "AMPure supernatant and ethanol washes",
                         MaterialKind.WASTE)
    g.react("purify_rt", "Purify the RT reaction on AMPure XP beads", StepKind.CLEANUP,
            ((inactivated, InputRole.TEMPLATE), (ampure1, InputRole.SELECTION)),
            (rt_clean, rt_waste))
    g.discard(rt_waste, "removed with the bead supernatant and washes")
    forward = g.input("forward_primer", f"cDNA Primer (cPRM) forward: {CDNA_PRIMER_FORWARD}",
                      MaterialKind.OLIGO, state=single("cPRM forward", [Segment("cPRM forward", CDNA_PRIMER_FORWARD)]),
                      source=SOURCE + " (CHTD_500 section 15)")
    reverse_order = Construct([Segment("cPRM reverse", CDNA_PRIMER_REVERSE)], name="cPRM reverse")
    reverse = g.input("reverse_primer", f"cDNA Primer (cPRM) reverse: {CDNA_PRIMER_REVERSE}",
                      MaterialKind.OLIGO, state=single("cPRM reverse", reverse_order.segments), chemical_state=reverse_order,
                      source=SOURCE + " (CHTD_500 section 15; same cPRM tube)")
    polymerase = g.input("polymerase", "TaKaRa Ex Premier DNA Polymerase", MaterialKind.CATALYST)
    allocation = g.input("pcr_allocation", "Four5µl aliquots from22.5µl eluate", MaterialKind.CONDITION)
    aliquots = [g.product(f"pcr_input_{i}", f"5µl cDNA aliquot {i}", MaterialKind.MOLECULAR,
                         state=rt_clean.state, inferred=True) for i in range(1,5)]
    remainder = g.product("rt_remainder", "2.5µl RT eluate not allocated to PCR", MaterialKind.MOLECULAR,
                          state=rt_clean.state, inferred=True)
    g.react("allocate_pcr", "Allocate cDNA to four independent PCR tubes", StepKind.SAMPLING,
            ((rt_clean, InputRole.TEMPLATE),(allocation, InputRole.CONDITION)),
            (*aliquots, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Not sampled into PCR; disposal unspecified."))
    exo = g.input("thermolabile_exo1", "Thermolabile Exonuclease I", MaterialKind.CATALYST)
    exo_setting = g.input("exo1_setting", "37 °C 5 min, then 80 °C 2 min", MaterialKind.CONDITION, source=SOURCE)
    pcr_program = g.input("pcr_program", "5 cycles 98/50/68 °C, then 17 cycles 98/68 °C",
                          MaterialKind.CONDITION, source=SOURCE)
    reverse_contact = PCRStrandContact("cDNA", reverse.id, reverse_order, REVERSE_ANNEAL)
    reactions=[]
    for i, aliquot in enumerate(aliquots,1):
        amplified=g.product(f"amplified_{i}", f"PCR{i} cPRM-selected cDNA and residual original templates",
                            MaterialKind.MOLECULAR, state=amplified_state(AMPLIFIED_CDNA.segments), inferred=True)
        original=g.product(f"original_{i}", f"PCR{i} RNA/SSPII/original cDNA and unselected molecules",
                           MaterialKind.MOLECULAR, state=aliquot.state, inferred=True)
        g.react(f"pcr_{i}", f"PCR{i}: amplify cDNA with the tagged cPRM primers", StepKind.PCR,
                ((aliquot, InputRole.TEMPLATE),(forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL),(polymerase, InputRole.CATALYST),
                 (pcr_program, InputRole.CONDITION)),
                (amplified,original), geometry=StrandPCRGeometry(
                    aliquot.state, (reverse_contact,),
                    "The cPRM reverse primer pairs with the copied SSPII handle at the 3′ end of the "
                    "first-strand cDNA. The cPRM forward primer's 3′ end repeats the RTP 5′ region, "
                    "so its site is the RTP complement made when the reverse primer copies the cDNA; "
                    "both sites are shown on the derived duplex in the reference PCR view."))
        g.mark_terminal(Terminal(original.id, Disposition.UNRESOLVED,
                                 "Amplification does not physically remove original templates; later component-specific partition unassigned."))
        digested=g.product(f"digested_{i}", f"PCR{i} after excess-ss-primer digestion; hydrolysates remain in reaction",
                           MaterialKind.MOLECULAR,
                           state=amplified_state(amplified.state.strands["top"].segs, digested=True),
                           inferred=True)
        g.react(f"exo1_{i}", "Digest excess single-stranded primers; heat-inactivate", StepKind.DIGESTION,
                ((amplified, InputRole.TEMPLATE),(exo, InputRole.CATALYST),
                 (exo_setting, InputRole.CONDITION)), (digested,))
        reactions.append(digested)
    exo_done = g.product("primers_digested", "204 µL pool of four digested PCR reactions",
                         MaterialKind.MOLECULAR, state=reactions[0].state, inferred=True)
    g.react("pool_pcr", "Pool the four PCR/ExoI reactions", StepKind.POOL,
            tuple((item, InputRole.TEMPLATE) for item in reactions), (exo_done,),
            changes_molecule=False,
            reason="All four reactions carry the same representative product class from one cDNA eluate. "
                   "The figure draws the class once; the pool contains four separate reaction outputs.")
    ampure2 = g.input("ampure_pcr", "AMPure XP beads (140 µl to the 204 µl pool), 80% ethanol washes",
                      MaterialKind.SELECTION)
    pcr_clean = g.product("pcr_purified", "purified amplified cDNA in 15 µl EB",
                          MaterialKind.MOLECULAR,
                          state=amplified_state(exo_done.state.strands["top"].segs), inferred=True)
    pcr_waste = g.product("ampure_pcr_supernatant", "AMPure supernatant and ethanol washes",
                          MaterialKind.WASTE)
    g.react("purify_pcr", "Purify the pooled cDNA on AMPure XP beads", StepKind.CLEANUP,
            ((exo_done, InputRole.TEMPLATE), (ampure2, InputRole.SELECTION)),
            (pcr_clean, pcr_waste),
            reason="The guide retains the bead-purified cDNA. Partition of other molecular constituents remains unassigned.")
    g.discard(pcr_waste, "removed with the bead supernatant and washes")
    take50 = g.input("take50", "50fmol amplified cDNA in11µlEB", MaterialKind.CONDITION)
    selected = g.product("selected50", "50fmol for adapter addition", MaterialKind.MOLECULAR,
                         state=pcr_clean.state, inferred=True)
    excess = g.product("excess_cdna", "amplified cDNA exceeding50fmol if present", MaterialKind.MOLECULAR,
                       state=pcr_clean.state, inferred=True)
    g.react("sample50", "Take50fmol for adapter addition", StepKind.SAMPLING,
            ((pcr_clean,InputRole.TEMPLATE),(take50,InputRole.CONDITION)), (selected,excess), changes_molecule=False)
    g.mark_terminal(Terminal(excess.id,Disposition.STORED,"Source permits freezing excess amplified cDNA for another run."))
    rapid = g.input("rapid_adapter", "Rapid Adapter (RA) stock",
                    MaterialKind.ADAPTER, inferred=True,
                    state=single("Later Rapid Adapter reference top strand",
                                 [Segment("RA top", RAPID_ADAPTER, inferred=True)]),
                    source=SOURCE + " (later Rapid Adapter DNA component; motor assembly unverified)")
    dilution_source = "ONT SQK-PCS114 Rev F, Adapter ligation"
    adapter_buffer = g.input("adapter_buffer", "Adapter Buffer (ADB) for Rapid Adapter dilution",
                             MaterialKind.CONDITION, source=dilution_source)
    diluted = g.product("diluted_rapid_adapter", "Prepared 5 µL Rapid Adapter dilution",
                        MaterialKind.ADAPTER, state=rapid.state, inferred=True)
    g.react("dilute_rapid_adapter", "Dilute 1.5 µL Rapid Adapter with 3.5 µL Adapter Buffer",
            StepKind.GENERIC, ((rapid, InputRole.TEMPLATE),(adapter_buffer, InputRole.CONDITION)), (diluted,),
            changes_molecule=False, source=dilution_source)
    addition = g.product("rapid_adapter_aliquot", "1 µL of diluted Rapid Adapter",
                         MaterialKind.ADAPTER, state=diluted.state, inferred=True)
    remainder = g.product("rapid_adapter_remainder", "Remaining diluted Rapid Adapter",
                          MaterialKind.ADAPTER, state=diluted.state, inferred=True)
    g.react("allocate_rapid_adapter", "Select the adapter aliquot for the cDNA library",
            StepKind.SPLIT, ((diluted, InputRole.TEMPLATE),), (addition,remainder),
            changes_molecule=False, source=dilution_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Remainder stays outside this preparation."))
    g.declare_reviewed_scope((adapter_buffer.id, "dilute_rapid_adapter", "allocate_rapid_adapter"),
                             dilution_source)
    library = g.product("library", "motor-adapted amplified-cDNA library",
                        MaterialKind.LIBRARY,
                        state=amplified_state(selected.state.strands["top"].segs, adapted=True), inferred=True,
                        source=SOURCE + " (complete motor-bearing assembly unverified in inspected sources)")
    attach_setting = g.input("attach_setting", "1 µl diluted RA to 50 fmol cDNA, 5 min at room temperature",
                             MaterialKind.CONDITION, source=SOURCE)
    g.react("attach", "Attach the Rapid Adapter to the cPRM-tagged cDNA",
            StepKind.ADAPTER_ATTACHMENT,
            ((selected, InputRole.TEMPLATE), (addition, InputRole.STRUCTURAL),
             (attach_setting, InputRole.CONDITION)), (library,))
    limitation = ("Rev F section 7 describes MinKNOW acquisition and basecalling of variable-length "
                  "amplified-cDNA strand signals. Nanopore sequencing is motor-driven; "
                  "ONT publishes the RA top strand (RAP T) but not its bottom strand, motor "
                  "protein or the enzyme-free chemistry that attaches it to the cPRM tags.")
    loading_source = "ONT SQK-PCS114 Rev F, Priming and loading the MinION/GridION Flow Cell"
    sequencing_buffer = g.input("sequencing_buffer", "Sequencing Buffer",
                                MaterialKind.CONDITION, source=loading_source)
    loading_beads = g.input("loading_beads", "Resuspended Library Beads",
                            MaterialKind.CONDITION, source=loading_source)
    loading_mix = g.product("cdna_loading_mix", "Motor-adapted cDNA in the bead-based loading mixture",
                            MaterialKind.MOLECULAR, state=library.state, inferred=True)
    g.react("mix_for_loading", "Prepare the cDNA library with Sequencing Buffer and Library Beads",
            StepKind.GENERIC, ((library, InputRole.TEMPLATE),
                               (sequencing_buffer, InputRole.CONDITION),
                               (loading_beads, InputRole.CONDITION)),
            (loading_mix,), source=loading_source, changes_molecule=False)
    flowcell = g.input("primed_flowcell", "Primed MinION or GridION flow cell",
                       MaterialKind.CONDITION, source=loading_source)
    loaded = g.product("loaded_cdna_library", "Motor-adapted cDNA applied to the flow cell",
                       MaterialKind.LIBRARY, state=loading_mix.state, inferred=True)
    g.react("load_flowcell", "Load the prepared library through the SpotON sample port",
            StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE), (flowcell, InputRole.CONDITION)),
            (loaded,), source=loading_source, changes_molecule=False)
    g.declare_reviewed_scope(("sequencing_buffer", "loading_beads", "mix_for_loading",
                              "primed_flowcell", "load_flowcell", "loaded_cdna_library"), loading_source)
    g.sequence(loaded, SequencingPlan(acquired_roles=("Nanopore strand",),
               read_uses={"Nanopore strand":"include"}, limitation=limitation))
    g.annotate(DetailView(
        "pcr_1", "INFERRED — both cPRM primer sites on the derived cDNA duplex",
        "Reference view, not the input mixture: the cPRM reverse primer pairs with the copied "
        "SSPII handle and the cPRM forward primer with the RTP complement. Both primers carry "
        "the shared 5′ rapid-attachment tag.", state=REFERENCE_PCR_GEOMETRY))
    g.annotate(Highlight(
        "template_switch", "Where the non-templated C's sit",
        "SQK-PCS114 Rev F (strand-switching step, local text line 888) says SSPII pairs with deoxycytidines "
        "\"at the 5' end of the first cDNA strand\". Reverse transcriptase adds them at the "
        "growing 3' end, opposite the RNA 5' end; the model places them there and treats "
        "the vendor phrase as referring to the RNA 5' end. Their number is drawn as three "
        "to match the published mGmGmG and is not stated by the vendor."))
    g.declare_reviewed_scope((
        "rna", "crta", "annealing_buffer", "anneal_crta", "t3_ligase", "ligate_crta",
        "lambda_exo_user", "digest_crta_bottom", "rnaclean_xp", "purify_crta", "rt_primer",
        "rt", "reverse_transcribe", "tso", "template_switch", "rt_heat_kill",
        "heat_inactivate", "ampure_rt", "purify_rt", "forward_primer", "reverse_primer", "polymerase",
        "pcr_allocation", "allocate_pcr", "pcr_1", "pcr_2", "pcr_3", "pcr_4",
        "thermolabile_exo1", "exo1_1", "exo1_2", "exo1_3", "exo1_4", "pool_pcr", "ampure_pcr", "take50", "sample50", "purify_pcr", "rapid_adapter", "attach",
        "library", "crta_ligation_setting", "crta_digest_setting", "rnaclean_elution",
        "rt_setting", "switch_setting", "exo1_setting", "pcr_program", "attach_setting"), SOURCE)
    return g.require_publishable()


def oligos():
    return [
        f"CRTA: 5′-{CRTA}-3′",
        f"RTP: 5′-{RTP}-3′",
        f"SSPII (as published): 5′-{SSPII_AS_WRITTEN}-3′",
        f"cDNA Primer forward: 5′-{CDNA_PRIMER_FORWARD}-3′",
        f"cDNA Primer reverse: 5′-{CDNA_PRIMER_REVERSE}-3′",
        f"Rapid Adapter (RA) top strand / RAP T: 5′-{RAPID_ADAPTER}-3′",
    ]
