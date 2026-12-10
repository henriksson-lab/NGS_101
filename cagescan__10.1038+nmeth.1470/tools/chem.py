"""CAGEscan source-owned oligos, handling decisions and ordered reactions."""
from dataclasses import replace
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from assembly_geometry import pcr_product
import illumina as il
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy,
                            StepKind, Terminal)
from protocol_model import molecule, role
import seqprimers as sp

CAGE_OLIGOS = (
    "5′-TAGTCGAACTGAAGGTCTCCAGCAXnrGrGrG-3′ — CAGEscan template-switch primer (Xn is a 3- or 6-base DNA barcode; terminal rGrGrG is RNA)",
    "5′-TAGTCGAACGAAGGTCTCCGAACCGCTCTTCCGATCTN6-3′ — CAGEscan RT primer",
    "5′-TAGTCGAACTGAAGGTCTCCAGC-3′ — CAGEscan semi-suppressive PCR forward primer",
    "5′-TGACGTCGTCTAGTCGAACTGAAGGTCTCCGAACC-3′ — CAGEscan semi-suppressive PCR reverse primer",
    "5′-AATGATACGGCGACCACCGAGATCTACACTAGTCGAACTGAAGG-3′ — CAGEscan forward PCR primer",
    f"5′-{il.PE_PCR_PRIMER_2}-3′ — CAGEscan reverse PCR primer",
    "5′-TAGTCGAACTGAAGGTCTCCAGCA-3′ — CAGEscan forward paired-end sequencing primer",
    f"5′-{il.PE_READ2_PRIMER}-3′ — CAGEscan reverse paired-end sequencing primer",
)
ORDERED_OLIGOS = tuple(row.split("5′-", 1)[1].split("-3′", 1)[0] for row in CAGE_OLIGOS)
FINAL_FORWARD = il.P5 + ORDERED_OLIGOS[4][len(il.P5):]
FINAL_REVERSE = il.P7 + ORDERED_OLIGOS[5][len(il.P7):]
FINAL_POOL_UL = 30
FINAL_QC_UL = 5
FINAL_REMAINDER_UL = FINAL_POOL_UL - FINAL_QC_UL


def oligo_state(name, sequence):
    return Construct([Segment(name, sequence)], name=name)


def rt_oligo():
    return Construct([Segment("source RT handle", ORDERED_OLIGOS[1][:-2]),
                      Segment("random-priming N6", "N" * 6, placeholder=True, length_bp=6)], name="CAGEscan RT primer")


def tso_oligo():
    return Construct([Segment("source TSO handle", ORDERED_OLIGOS[0].split("Xn")[0]),
                      role("source DNA barcode, three or six positions", molecular_feature=feature("cagescan_sample_barcode", "sample_index", "unknown")),
                      Segment("RNA rGrGrG tail", "rGrGrG", placeholder=True, length_bp=3, note="Three terminal riboguanosines as ordered")], name="CAGEscan TSO")


def switched_reference():
    handle = ORDERED_OLIGOS[0].split("Xn")[0]
    return Construct([
        Segment("RT-primer handle", ORDERED_OLIGOS[1][:-2]),
        role("random N6", length_bp=6),
        role("cDNA"),
        role("TS junction"),
        role("inline barcode",
             molecular_feature=feature("cagescan_sample_barcode", "sample_index", "unknown")),
        Segment("copied TSO handle", revcomp(handle), inferred=True),
    ], name="INFERRED selected template-switched first strand")


def first_strand_pool(reference):
    sc = Scene()
    sc.strand("cap_linked", list(reference), label=reference.name)
    sc.strand("template_rna", [role("Possible source RNA or RNA–cDNA hybrids")],
              label="RNA is not consumed by copying; its recovery is unassigned")
    sc.strand("other_cdna", [role("other first-strand cDNA")], label="other first-strand class")
    sc.strand("primer_artifacts", [role("primer-derived short templates")], label="primer-artifact class")
    sc.note("primer_artifacts", "Conceptual classes in the same pool; not covalently joined or physically separated.")
    return sc

FIRST_POOL_UL = 30
FIRST_PILOT_UL = 1.2
FIRST_PRODUCTION_UL = 3
FIRST_REMAINDER_UL = FIRST_POOL_UL - FIRST_PILOT_UL - FIRST_PRODUCTION_UL

TITLE = "CAGEscan — paired-end cap-to-transcript sequencing"
NOTES = "01_cagescan.html"
SOURCE = '<a href="https://doi.org/10.1038/nmeth.1470">Plessy et al., Nature Methods (2010)</a>; original Online Methods pp.16–18 and Supplementary Table 8.'
SUMMARY = ("Random-primed reverse transcription and preferential template switching at capped RNA "
           "are followed by RNAClean, pilot qPCR, semi-suppressive PCR, AMPure and an agarose purity check, a second pilot qPCR, "
           "adapter-replacement PCR and a second AMPure cleanup. CAGEscan does not use the separate nanoCAGE EcoP15I route.")
CAVEAT = ("All eight source oligos, including custom paired-end sequencing primers, are published below. "
          "A representative semi-suppressive PCR path is derived from these oligos. "
          "The adapter-replacement PCR and final sequencing sites remain unassigned. The barcode is an inline three- "
          "or six-base DNA sequence in the template-switch oligo, not a generic eight-base instrument index.")
FINAL_LIBRARY = Construct([role("TSO end unresolved"),
                           role("inline barcode", molecular_feature=feature("cagescan_sample_barcode", "sample_index", "unknown")),
                           role("cap-linked cDNA"), role("random-primed end"),
                           role("opposite end unresolved")], name="CAGEscan library roles")
SEQ_PRIMERS = ()
READ_LENGTHS = None
ACQUIRED_ROLES = ("Read 1", "Read 2")
CANDIDATE_READ_PRIMERS = (
    sp.custom("Read 1", "Table 8 forward sequencing primer", ORDERED_OLIGOS[6], "Supplementary Table 8"),
    sp.custom("Read 2", "Table 8 reverse sequencing primer", ORDERED_OLIGOS[7], "Supplementary Table 8"),
)
READ_SPECS = (sp.read_spec("Read 1", None, "TSO/cap-proximal end and inline sample barcode; exact assembled boundary under review", "extract_then_include"),
              sp.read_spec("Read 2", None, "random-primer-defined downstream transcript end", "include"))
FINAL_CAPTION = "Published library roles. The inferred primer contacts are shown with the candidate PCR product below."
SEQUENCING_INTRO = ""
SEQUENCING_ENDING = "The original uses Genome Analyzer II with custom forward and reverse paired-end sequencing primers (Table 8). Exact cycle counts and study barcode members remain unassigned here; no separate index read is invented."
SEQUENCING_UNAVAILABLE = "Exact end assembly and primer landings remain model questions despite the source-positive custom sequencing primers."


def oligos():
    return CAGE_OLIGOS


def candidate_read_contact(product, primer):
    hit = sp.locate(product, primer)
    if hit is None or hit.free5:
        raise ValueError(f"{primer.name} needs a full exact site on the conditional amplicon")
    reverse = hit.strand == "bottom"
    segments = complement_segments(tuple(product)) if reverse else tuple(product)
    template = Scene()
    template.strand("template", segments, rev=reverse, label="Candidate template strand")
    template.anneal("primer", [Segment("sequencing primer", primer.seq, inferred=True)],
                    to="template", pair=("sequencing primer", segments[-1 if reverse else 0].name),
                    shift=hit.start, label=primer.name, above=reverse)
    template.arrow("primer", primer.role)
    return template


def _state(label, *parts):
    return molecule(label, tuple(role(part) for part in parts))


def _cleanup(graph, prefix, template, reagent, *, source=None):
    beads = graph.input(prefix + "_beads", reagent, MaterialKind.SELECTION, source=source)
    kept = graph.product(prefix + "_kept", "cleaned DNA fraction", MaterialKind.MOLECULAR,
                         state=template.state, chemical_state=template.chemical_state)
    removed = graph.product(prefix + "_removed", "cleanup removed fraction", MaterialKind.WASTE)
    graph.react(prefix, "Clean DNA using " + reagent, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, removed),
                changes_molecule=False, source=source)
    graph.discard(removed, "is separated from the source DNA fraction during bead cleanup")
    return kept


def _pcr(graph, prefix, template, forward, reverse, enzyme, label, *, geometry, program, qc=False, state=None, catalyst=None, extra=()):
    if catalyst is None:
        catalyst = graph.input(prefix + "_enzyme", enzyme, MaterialKind.CATALYST)
    cycling = graph.input(prefix + "_program", program, MaterialKind.CONDITION) if isinstance(program, str) else program
    out = graph.product(prefix + "_product", "pilot qPCR products" if qc else label,
                        MaterialKind.QC if qc else MaterialKind.MOLECULAR, state=state or template.state)
    graph.react(prefix, label, StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (catalyst, InputRole.CATALYST),
                 (cycling, InputRole.CONDITION), *extra), (out,),
                geometry=geometry)
    return out


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    rna = graph.input("rna", "RNA containing capped and uncapped transcripts", MaterialKind.BIOLOGICAL,
                      state=_state("source RNA", "capped and uncapped RNA"), primary=True)
    rt_primer = graph.input("rt_primer", "Table 8 CAGEscan N6 RT primer", MaterialKind.OLIGO, state=rt_oligo())
    rtase = graph.input("rtase", "source SuperScript III or PrimeScript reverse transcriptase", MaterialKind.CATALYST)
    first = graph.product("first", "random-primed first-strand cDNA", MaterialKind.MOLECULAR,
                          state=_state("first strand", "RT-primer handle", "RNA-derived cDNA"))
    graph.react("reverse_transcribe", "Random-prime reverse transcription", StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rtase, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "Table 8 TSO: inline three/six-base DNA barcode and terminal rGrGrG", MaterialKind.OLIGO, state=tso_oligo())
    reference = switched_reference()
    switched = graph.product("switched", "template-switched first-strand pool", MaterialKind.MOLECULAR,
                             state=first_strand_pool(reference))
    graph.react("template_switch", "Template-switch in the source reverse-transcription reaction", StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL), (rtase, InputRole.CATALYST)), (switched,))
    clean_first = _cleanup(
        graph, "rna_clean", switched, "Agencourt RNAClean XP first-strand capture and recovery",
        source="Plessy et al. Supplementary Methods, CAGEscan reverse-transcription, pp. 16–17. ""Historical wash and elution volumes unassigned.",
    )
    sampling = graph.input("first_sampling_rule", "source 30-µL first-strand pool: 1.2-µL pilot and 3-µL production aliquots", MaterialKind.CONDITION)
    pilot1 = graph.product("pilot1", "1.2-µL first-strand pilot aliquot", MaterialKind.MOLECULAR, state=clean_first.state)
    production_strand = Construct(clean_first.state.strands["cap_linked"].segs,
                                  name="Representative cap-linked strand in the production aliquot")
    production1 = graph.product("production1", "3-µL first-strand production aliquot",
                                MaterialKind.MOLECULAR, state=production_strand)
    remainder1 = graph.product("remainder1", f"remaining first-strand pool ({FIRST_REMAINDER_UL:g} µL in this declared split)", MaterialKind.MOLECULAR, state=clean_first.state)
    graph.react("sample_first", "Take first-strand pilot and production aliquots", StepKind.SAMPLING,
                ((clean_first, InputRole.TEMPLATE), (sampling, InputRole.CONDITION)), (pilot1, production1, remainder1), changes_molecule=False)
    graph.annotate(Highlight("sample_first", "Production aliquot includes the original mixture",
                             "The production row follows the cap-linked strand that can be copied. "
                             "The volume allocation leaves the other molecular classes eligible to be carried."))
    graph.mark_terminal(Terminal(remainder1.id, Disposition.UNRESOLVED, "Subsequent handling of the rest of the named 30-µL pool is not assigned; no storage or discard is invented."))
    semi_f = graph.input("semi_forward", "Table 8 semi-suppressive forward primer", MaterialKind.OLIGO, state=oligo_state("semi-suppressive forward", ORDERED_OLIGOS[2]))
    semi_r = graph.input("semi_reverse", "Table 8 semi-suppressive reverse primer", MaterialKind.OLIGO, state=oligo_state("semi-suppressive reverse", ORDERED_OLIGOS[3]))
    first_copy = PrimerExtension(
        production1.state, semi_f.state, len(semi_f.state),
        "Table 8 semi-suppressive forward primer on the copied TSO handle.",
    )
    second_strand = first_copy.product("INFERRED semi-suppressive forward copy")
    semi_geometry = PCRGeometry.exact(
        second_strand, PCRPrimer("semi-suppressive forward", ORDERED_OLIGOS[2], 23),
        PCRPrimer("semi-suppressive reverse", ORDERED_OLIGOS[3], 15),
        statement="Representative duplex after the first forward copy; Table 8 supports "
                  "a 15-base exact reverse 3′ footprint on the RT-primer-derived region.",
    )
    semi_product = pcr_product(semi_geometry, semi_f.state, semi_r.state,
                               name="INFERRED representative semi-suppressive amplicon",
                               whole_placeholders=True)
    initial_reason = ("The recovered material is first-strand cDNA. Both later-cycle "
                      "primer sites belong to the inferred duplex after a first forward copy.")
    semi_assay = _pcr(graph, "pilot_semi", pilot1, semi_f, semi_r, "SYBR Premix Ex Taq",
         "Pilot qPCR for semi-suppressive cycle selection",
         geometry=StrandPCRGeometry(
             pilot1.state,
             (PCRStrandContact("cap_linked", semi_f.id, semi_f.state, len(semi_f.state)),),
             "The Table 8 forward primer contacts the representative cap-linked strand. "
             + initial_reason),
         program="40 cycles after initial denaturation, with 65 °C annealing", qc=True)
    semi_cycles = graph.product("semi_pcr_program", "Production cycle count selected from the semi-suppressive pilot",
                                MaterialKind.CONDITION)
    semi_remnant = graph.product("pilot_semi_remnant", "Assayed pilot material outside production",
                                 MaterialKind.QC)
    graph.react("choose_semi_cycles", "Select the production cycle count from the pilot qPCR",
                StepKind.GENERIC, ((semi_assay, InputRole.TEMPLATE),), (semi_remnant, semi_cycles),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(semi_remnant.id, Disposition.QC, "Analytical pilot material."))
    polymerase = graph.input("semi_pcr_enzyme", "TaKaRa Ex Taq HS", MaterialKind.CATALYST)
    founding_view = Scene()
    founding_view.strand("forward daughter",list(second_strand),label="New semi-suppressive forward copy")
    founding_view.anneal("first cDNA",list(reference),to="forward daughter",
                          pair=(reference.segments[-1].name,second_strand.segments[0].name),
                          label="Retained source first-strand template",
                          unpaired=tuple(part.name for part in reference if part.is_role_token()))
    founding = graph.product("semi_copy", "Representative first forward-created duplex",
                             MaterialKind.MOLECULAR, state=founding_view,
                             chemical_state=second_strand,inferred=True)
    nucleotides = graph.input("semi_pcr_dntps", "200 µM each dNTP in the production PCR",
                              MaterialKind.MOLECULAR)
    buffer = graph.input("semi_pcr_buffer", "1× Ex Taq buffer in the production PCR",
                         MaterialKind.CONDITION)
    carried_nucleotides = graph.product("carried_semi_pcr_dntps", "Remaining nucleotide supply in this PCR",
                                        MaterialKind.MOLECULAR)
    carried_buffer = graph.product("carried_semi_pcr_buffer", buffer.label, MaterialKind.CONDITION)
    carried_forward = graph.product("carried_semi_forward", "Semi-suppressive forward primer in the same PCR",
                                    MaterialKind.OLIGO, state=semi_f.state)
    carried_reverse = graph.product("carried_semi_reverse", "Semi-suppressive reverse primer in the same PCR",
                                    MaterialKind.OLIGO, state=semi_r.state)
    carried_enzyme = graph.product("carried_semi_pcr_enzyme", "TaKaRa Ex Taq HS in the same PCR",
                                   MaterialKind.CATALYST)
    carried_cycles = graph.product("carried_semi_pcr_program", "Program selected for this PCR",
                                   MaterialKind.CONDITION)
    graph.react("make_semi_copy", "INFERRED — founding copy in the same semi-suppressive PCR",
                StepKind.EXTENSION,
                ((production1, InputRole.TEMPLATE), (semi_f, InputRole.STRUCTURAL),
                 (semi_r, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (semi_cycles, InputRole.CONDITION), (nucleotides, InputRole.STRUCTURAL),
                 (buffer, InputRole.CONDITION)),
                (founding, carried_forward, carried_reverse, carried_enzyme, carried_cycles,
                 carried_nucleotides, carried_buffer),
                geometry=first_copy)
    graph.declare_reviewed_scope((nucleotides.id, buffer.id, "make_semi_copy"), SOURCE)
    semi = _pcr(graph, "semi_pcr", founding, carried_forward, carried_reverse, "TaKaRa Ex Taq HS",
                "Semi-suppressive second-strand synthesis/amplification",
                geometry=semi_geometry, state=semi_product, catalyst=carried_enzyme,
                program=carried_cycles,
                extra=((carried_nucleotides, InputRole.STRUCTURAL),
                       (carried_buffer, InputRole.CONDITION)))
    cleaned_ampure = _cleanup(graph, "ampure_first", semi, "Agencourt AMPure XP")
    gel_source = "Published CAGEscan supplementary method, CAGEscan cDNA amplification"
    gel1_rule = graph.input("semi_gel_rule", "1% SeaKem GTG agarose electrophoresis",
                            MaterialKind.CONDITION, source=gel_source)
    gel1 = graph.product("semi_gel_qc", "gel-check aliquot of cleaned semi-suppressive product (volume not stated)", MaterialKind.QC, state=cleaned_ampure.state)
    cleaned_semi = graph.product("semi_after_gel", "cleaned semi-suppressive product after gel check", MaterialKind.MOLECULAR, state=cleaned_ampure.state)
    graph.react("sample_semi_gel", "Allocate an aliquot for the first gel purity check",
                StepKind.SPLIT, ((cleaned_ampure, InputRole.TEMPLATE),), (gel1, cleaned_semi),
                changes_molecule=False, source=gel_source)
    gel_trace = graph.product("semi_gel_trace", "Analytical gel profile of the first PCR product",
                              MaterialKind.QC)
    graph.react("assess_semi_gel", "Check the aliquot on the 1% agarose gel",
                StepKind.GENERIC, ((gel1, InputRole.TEMPLATE), (gel1_rule, InputRole.CONDITION)),
                (gel_trace,), changes_molecule=False, source=gel_source)
    graph.mark_terminal(Terminal(gel_trace.id, Disposition.QC,
                                 "Analytical gel result after the first AMPure cleanup."))
    graph.declare_reviewed_scope((gel1_rule.id, "assess_semi_gel"), gel_source)
    sampling2 = graph.input("second_sampling_rule", "source 8-ng pilot and remaining 20-ng production split", MaterialKind.CONDITION)
    pilot2 = graph.product("pilot2", "8-ng adapter-PCR pilot aliquot", MaterialKind.MOLECULAR, state=cleaned_semi.state)
    production2 = graph.product("production2", "remaining 20-ng adapter-PCR production aliquot", MaterialKind.MOLECULAR, state=cleaned_semi.state)
    graph.react("sample_second", "Take adapter-PCR pilot and production aliquots", StepKind.SAMPLING,
                ((cleaned_semi, InputRole.TEMPLATE), (sampling2, InputRole.CONDITION)), (pilot2, production2), changes_molecule=False)
    forward = graph.input("forward", "Table 8 CAGEscan final forward PCR primer", MaterialKind.OLIGO, state=oligo_state("final forward", FINAL_FORWARD))
    reverse = graph.input("reverse", "Table 8 CAGEscan final reverse PCR primer", MaterialKind.OLIGO, state=oligo_state("final reverse", FINAL_REVERSE))
    def final_reverse_contact(template):
        return PCRGeometry.single_contact(
            template, PCRPrimer("Table 8 final reverse primer", FINAL_REVERSE, 18),
            strand="top",
            statement="The published reverse primer has one 18-base 3′ contact across the "
                      "RT-side boundary of the representative semi-suppressive amplicon. "
                      "The forward register competes with an opposite-strand site. "
                      "The complete PCR product remains unresolved.",
        )
    forward_reference = PCRGeometry.single_contact(
        production2.state, PCRPrimer("Table 8 final forward primer, 3′ footprint only", FINAL_FORWARD[-15:], 15),
        strand="bottom", statement="One exact 15-base terminal register on the TSO-side of "
        "the representative semi-suppressive amplicon. The whole primer also has a "
        "16-base match on the opposite strand, so occupancy remains unresolved.",
    )
    adapter_assay = _pcr(graph, "pilot_final", pilot2, forward, reverse, "SYBR Premix Ex Taq",
         "Pilot qPCR for adapter-replacement amplification", geometry=final_reverse_contact(pilot2.state),
         program="One 55 °C annealing cycle followed by 20 amplification cycles with 65 °C annealing", qc=True)
    graph.mark_terminal(Terminal(adapter_assay.id, Disposition.QC, "The publication gives the same program for production."))
    adapted = _pcr(graph, "adapter_pcr", production2, forward, reverse, "TaKaRa Ex Taq HS",
                   "Replace semi-suppressive ends by paired-end library PCR",
                   geometry=final_reverse_contact(production2.state), state=FINAL_LIBRARY,
                   program="Use the same program as the adapter-replacement pilot, as printed in the Methods")
    graph.annotate(DetailView("adapter_pcr", "INFERRED — candidate forward-primer register",
                              forward_reference.statement, state=forward_reference))
    reverse_reference = final_reverse_contact(production2.state)
    forward_candidate = PCRPrimer("Table 8 final forward primer", FINAL_FORWARD, 15, inferred=True)
    candidate_geometry = PCRGeometry(
        production2.state, forward_candidate, reverse_reference.reverse, "exact",
        "Conditional product if the Table 8 forward primer occupies its inward 15-base register "
        "and the reverse primer occupies the opposite 18-base register.",
        replace(forward_reference.forward_hit, free5=len(FINAL_FORWARD) - forward_candidate.anneal_nt),
        reverse_reference.reverse_hit,
    )
    candidate_product = pcr_product(
        candidate_geometry, forward.state, reverse.state,
        name="INFERRED — candidate inward adapter-replacement amplicon",
        whole_placeholders=True,
    )
    candidate_product = Construct(
        tuple(replace(segment, inferred=True) for segment in candidate_product),
        name=candidate_product.name,
    )
    graph.annotate(DetailView(
        "adapter_pcr", "INFERRED — product of the inward primer pair",
        candidate_geometry.statement + " This reference retains the inline barcode and shows "
        "the PCR-installed arms. The native reaction has unresolved forward-primer occupancy.",
        state=candidate_product,
    ))
    for primer, caption in zip(CANDIDATE_READ_PRIMERS, (
        "On this candidate, Read 1 starts in the inline barcode and proceeds toward the cap-proximal insert.",
        "On this candidate, Read 2 starts in the random N6 region and proceeds into the downstream insert.",
    )):
        graph.annotate(DetailView(
            "adapter_pcr", f"INFERRED — {primer.role} contact on the inward-pair product",
            caption, state=candidate_read_contact(candidate_product, primer),
        ))
    cleaned = _cleanup(graph, "ampure_final", adapted, "Agencourt AMPure XP")
    final_sampling = graph.input("final_sampling_rule", "source 5-of-30-µL gel aliquot", MaterialKind.CONDITION)
    qc = graph.product("gel_qc", "5-µL library gel-check aliquot", MaterialKind.QC, state=FINAL_LIBRARY)
    library = graph.product("library", f"remaining CAGEscan sequencing library ({FINAL_REMAINDER_UL:g} µL before concentration adjustment)", MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("sample_final", "Take the source agarose-gel check aliquot", StepKind.SAMPLING,
                ((cleaned, InputRole.TEMPLATE), (final_sampling, InputRole.CONDITION)), (qc, library), changes_molecule=False)
    gel_assay = graph.input("final_qc_gel", "1% agarose gel", MaterialKind.CONDITION)
    checked = graph.product("final_qc_checked", "Library aliquot after analytical gel assessment",
                            MaterialKind.QC, state=qc.state)
    graph.react("check_final_gel", "Check the selected aliquot by agarose electrophoresis",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE),(gel_assay, InputRole.CONDITION)),
                (checked,), changes_molecule=False)
    graph.mark_terminal(Terminal(checked.id, Disposition.QC, "Analytical gel material."))
    graph.annotate(Highlight("sample_final", "Reported spectrophotometry",
                             "The source names the ND-1000 but does not identify which aliquot was measured."))
    concentration = graph.input("library_concentration_rule", "ND-1000 concentration measurement informs adjustment to 10 nM; sampled material unassigned",
                                MaterialKind.CONDITION)
    adjusted = graph.product("adjusted_library", "CAGEscan library after concentration adjustment",
                             MaterialKind.LIBRARY, state=library.state)
    graph.react("adjust_library_concentration", "Adjust the production library to 10 nM",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (concentration, InputRole.CONDITION)),
                (adjusted,), changes_molecule=False)
    sequencing_source = "Original CAGEscan Online Methods, p. 17, CAGEscan cDNA sequencing."
    peer_libraries = graph.input("other_barcoded_libraries", "Other independently barcoded CAGEscan libraries",
                                 MaterialKind.LIBRARY, source=sequencing_source)
    pooled = graph.product("multiplexed_library", "CAGEscan pool with independently barcoded libraries",
                           MaterialKind.LIBRARY, state=adjusted.state)
    graph.react("pool_barcoded_libraries", "Pool libraries identified by their template-switch barcodes",
                StepKind.POOL, ((adjusted, InputRole.TEMPLATE), (peer_libraries, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False, source=sequencing_source)
    loading_rule = graph.input("ga2_loading_concentration", "Genome Analyzer II final 10 pM load",
                               MaterialKind.CONDITION, source=sequencing_source)
    loaded = graph.product("loaded_cagescan_pool", "Multiplexed CAGEscan pool presented for sequencing",
                           MaterialKind.LIBRARY, state=pooled.state)
    graph.react("prepare_ga2_load", "Prepare the pooled library at the reported final concentration",
                StepKind.GENERIC, ((pooled, InputRole.TEMPLATE), (loading_rule, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=sequencing_source)
    forward_read = graph.input("ga2_forward_primer", "Table 8 custom forward sequencing primer",
                               MaterialKind.OLIGO, state=oligo_state("Forward primer", ORDERED_OLIGOS[6]),
                               source=sequencing_source)
    reverse_read = graph.input("ga2_reverse_primer", "Table 8 custom reverse sequencing primer",
                               MaterialKind.OLIGO, state=oligo_state("Reverse primer", ORDERED_OLIGOS[7]),
                               source=sequencing_source)
    ready = graph.product("ga2_ready_library", "CAGEscan pool with separate instrument primer stocks",
                          MaterialKind.LIBRARY, state=loaded.state)
    graph.react("configure_ga2_primers", "Supply the study's two custom GA2 sequencing primers",
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE), (forward_read, InputRole.STRUCTURAL),
                                   (reverse_read, InputRole.STRUCTURAL)), (ready,),
                changes_molecule=False, source=sequencing_source)
    graph.declare_reviewed_scope(("other_barcoded_libraries", "pool_barcoded_libraries", "ga2_loading_concentration",
                                  "prepare_ga2_load", "loaded_cagescan_pool", "ga2_forward_primer",
                                  "ga2_reverse_primer", "configure_ga2_primers", "ga2_ready_library"), sequencing_source)
    graph.sequence(ready, SequencingPlan(library=FINAL_LIBRARY, acquired_roles=ACQUIRED_ROLES,
                   read_uses={"Read 1": "extract_then_include", "Read 2": "include"},
                   limitation=SEQUENCING_UNAVAILABLE + " Genome Analyzer II final sequencing concentration was 10 pM. "
                              "The analysis connects a cap-proximal alignment to a random-primed downstream "
                              "alignment. Properly paired mappings define that interval and identical mapped "
                              "pairs are collapsed. Transcript 3′ ends remain unresolved."))
    graph.annotate(SourceDiscrepancy("semi_pcr", "Publisher correction to CAGEscan primer concentrations",
                    (SourceClaim("Initial Online Methods, CAGEscan cDNA amplification and sequencing", "100 mM per semi-suppressive primer and 200 mM per adapter-replacement primer"),
                     SourceClaim("Corrected Online Methods, publisher change history dated 6 October 2010", "100 nM per semi-suppressive primer and 200 nM per adapter-replacement primer")),
                    "Use the corrected concentrations for the respective pilot and production PCRs.",
                    "The publisher corrected the concentration units to nanomolar in both methods sections.",
                    "The correction addresses the primer concentration units."))
    graph.annotate(Highlight("semi_pcr", "Preferential amplification is not physical artifact removal",
                            "The source describes shorter/homoadapter templates as less efficiently amplified. They are not declared a discarded physical fraction at PCR; cleanup fates are represented separately."))
    graph.annotate(Highlight("adjusted_library", "Published custom primers; unfinished molecular assembly",
                            "Both sequencing primers and all RT/PCR oligos are source-positive. The RT and semi-reverse sequences differ upstream of a shorter exact 3′ match; this is retained without claiming a proven oligo typo. The first copy and later semi-suppressive primer sites are drawn for a representative class. Final PCR has a checked representative reverse contact; one compatible forward register is shown separately from the opposite-strand alternative.", slot=AnnotationSlot.SEQUENCING))
    targets = ["choose_semi_cycles", "rna", "rt_primer", "rtase", "reverse_transcribe", "tso", "template_switch", "first_sampling_rule", "sample_first", "remainder1", "semi_forward", "semi_reverse", "second_sampling_rule", "sample_second", "sample_semi_gel", "semi_gel_qc", "forward", "reverse", "final_sampling_rule", "sample_final", "gel_qc", "final_qc_gel", "check_final_gel", "library_concentration_rule", "adjust_library_concentration", "adjusted_library"]
    for prefix in ("rna_clean", "ampure_first", "ampure_final"):
        targets.extend((prefix, prefix + "_beads"))
    for prefix in ("pilot_semi", "semi_pcr", "pilot_final", "adapter_pcr"):
        targets.extend((prefix, prefix + "_enzyme", prefix + "_program"))
    graph.declare_reviewed_scope(targets, SOURCE)
    return graph.require_publishable()

SPEC = SimpleNamespace(**{name: globals()[name] for name in (
    "TITLE", "NOTES", "SOURCE", "SUMMARY", "CAVEAT", "FINAL_LIBRARY", "SEQ_PRIMERS", "READ_LENGTHS", "ACQUIRED_ROLES", "READ_SPECS",
    "FINAL_CAPTION", "SEQUENCING_INTRO", "SEQUENCING_ENDING", "SEQUENCING_UNAVAILABLE", "oligos", "protocol_graph")})
