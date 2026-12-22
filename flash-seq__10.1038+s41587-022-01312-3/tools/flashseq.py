"""FLASH-seq standard branch, declared from its own article and author protocol."""
from __future__ import annotations

import re
from dataclasses import replace
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
from storage import data_root

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, panel, revcomp
from checks import Check, Source, have
from page import head, info
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from rt import UNTEMPLATED_TAIL
from protocol_graph import (AnnotationSlot, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind, Terminal)
from protocol_views import assemble_page
from chemdraw import protocol_graph_panels

PAGE_FILE = "flash-seq.html"
SOURCE = "Hahaut et al. 2022 doi:10.1038/s41587-022-01312-3, Methods and Supplementary Fig.1/Note2"
HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
DT_LENGTH = 30
RT_SEQUENCE = HANDLE + "T" * DT_LENGTH + "VN"
TSO_AS_WRITTEN = HANDLE + "rGrGrG"
TSO_SEQUENCE = HANDLE + "GGG"
# Own author table, article-linked standard v3 pp5-6. An example, not a well map.
I5_S502 = "CTCTCTAT"
I7_N714 = "TCATGAGC"
INDEX_FORWARD = il.P5 + I5_S502 + nx.S5
INDEX_REVERSE = il.P7 + I7_N714 + nx.S7
SEQ_PRIMERS = tuple(sp.NEXTERA[k] for k in ("R1", "I1", "I2"))
READ_LENGTHS = {"Read 1": 75, "Index 1 (i7)": 8, "Index 2 (i5)": 8}
I5_FEATURE = feature("sample_index_i5", "sample_index", "fixed")
I7_FEATURE = feature("sample_index_i7", "sample_index", "fixed")


def rt_primer():
    return Construct([Segment("FS handle", HANDLE), Segment("dT30", "T" * DT_LENGTH),
                      Segment("VN anchor", "VN", placeholder=True)], "FS dT30VN")


def tso():
    return Construct([Segment("FS handle", HANDLE), Segment("RNA G tail", "GGG")], "FS TSO")


def amplified_cdna(founder, primer):
    """Primer-derived duplex reference with the retained first-strand interval."""
    handle, polyt, anchor, insert, *_ = founder.strands["switched cDNA"].segs
    insert_copy, anchor_copy, polya, handle_copy = complement_segments(
        (handle, polyt, anchor, insert))
    return Construct([
        *primer.segments,
        replace(insert_copy, name="cDNA insert"),
        replace(anchor_copy, name="anchor complement", top=revcomp(anchor.top)),
        replace(polya, name="polyA"),
        replace(handle_copy, name="FS handle reverse complement"),
    ], "FS semi-suppressive amplification product reference")


def _commercial_me(name, sequence):
    # The author prints these arms for its separate in-house option. Their complete
    # commercial transposome/junction assignment has not been source-checked here.
    return Segment(name, sequence, "me", inferred=True)


def final_library():
    library = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("illustrative S502 i5", I5_S502, "cbc",
                feature=I5_FEATURE),
        Segment("s5", nx.S5, "s5"), _commercial_me("canonical ME", nx.ME),
        Segment("cDNA insert", "X" * 32, placeholder=True),
        _commercial_me("canonical ME reverse complement", nx.ME_RC),
        Segment("s7 reverse complement", nx.S7_RC, "s7"),
        Segment("illustrative N714 i7 reverse complement", revcomp(I7_N714), "cbc",
                feature=I7_FEATURE),
        Segment("P7 reverse complement", il.P7_RC, "p7")],
        "FS commercial-XT endpoint; illustrative S502/N714, inferred ME assignment")
    problems = sp.verify(library, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS))
    if problems:
        raise ValueError("; ".join(problems))
    return library


def indexing_template():
    return Construct([
        Segment("s5", nx.S5, "s5", inferred=True),
        _commercial_me("ME", nx.ME),
        Segment("cDNA insert", "X" * 32, placeholder=True),
        _commercial_me("ME reverse complement", nx.ME_RC),
        Segment("s7 reverse complement", nx.S7_RC, "s7", inferred=True),
    ], name="INFERRED filled commercial-XT fragment")


def index_geometry(template):
    return PCRGeometry.exact(
        template,
        PCRPrimer("S502", INDEX_FORWARD, anneal_nt=len(nx.S5)),
        PCRPrimer("N714", INDEX_REVERSE, anneal_nt=len(nx.S7)),
        statement="INFERRED — the ordered S502 and N714 terminal arms face "
                  "inward on the selected gap-filled fragment. The P5/P7 "
                  "and sample-index tails are added by PCR.")


def protocol_graph():
    graph = ProtocolGraph("FLASH-seq — standard commercial Nextera XT branch", authority=SOURCE)
    rna = graph.input("rna", "Single-cell poly(A) RNA", MaterialKind.MOLECULAR,
        state=Construct([Segment("transcript", "X" * 32, placeholder=True),
                         Segment("polyA", "A" * DT_LENGTH)]), primary=True)
    lysis_source = "Hahaut et al., published Methods, Lysis buffer preparation for FS and FS-LA"
    lysis = graph.input("lysis_primers", "Preloaded Flash-seq lysis mix",
                        MaterialKind.MOLECULAR, source=lysis_source)
    dt = graph.product("dt", "Biotinylated FS dT30VN from the lysis mix",
                       MaterialKind.OLIGO, state=rt_primer(), source=lysis_source)
    switch = graph.product("tso", "Biotinylated FS TSO ending in rGrGrG from the lysis mix",
                           MaterialKind.OLIGO, state=tso(), source=lysis_source)
    graph.react("identify_lysis_primers", "Identify preloaded oligos in the lysis well",
                StepKind.GENERIC, ((lysis, InputRole.TEMPLATE),), (dt, switch),
                changes_molecule=False, source=lysis_source)

    mix_source = "Hahaut et al., published Methods, RT-PCR reaction for FS and FS-LA"
    mix = graph.input("rt_pcr_mix", "Combined RT-PCR mix added once",
                      MaterialKind.MOLECULAR, source=mix_source)
    rt = graph.product("rt", "SuperScript IV from the combined mix", MaterialKind.CATALYST)
    kapa = graph.product("kapa", "KAPA HiFi HotStart from the combined mix", MaterialKind.CATALYST)
    graph.react("identify_rt_pcr_components", "Identify the RT and PCR contributions of the same stock",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (rt, kapa),
                changes_molecule=False, source=mix_source)

    founder_parts = [*dt.state.segments,
                     Segment("Copied transcript", "[copied span]", placeholder=True),
                     Segment("Untemplated C tail", UNTEMPLATED_TAIL, inferred=True,
                             note="INFERRED — the usual three untemplated C added by MMLV-family "
                                  "RT (SuperScript IV here); the article does not report the count.")]
    founder = Scene()
    founder.strand("first cDNA", founder_parts,
                   label="Selected first-strand cDNA with incorporated FS dT primer")
    first = graph.product("first", "First-strand cDNA with an inferred untemplated CCC end",
                          MaterialKind.MOLECULAR, state=founder, inferred=True)
    retained_dt = graph.product("dt_after_rt", "Co-present FS dT30VN after RT",
                                dt.kind, state=dt.state)
    retained_tso = graph.product("tso_after_rt", "Co-present FS TSO after RT",
                                 switch.kind, state=switch.state)
    retained_rt = graph.product("rt_after_rt", "Co-present reverse transcriptase", rt.kind)
    retained_kapa = graph.product("kapa_after_rt", "Co-present KAPA HiFi", kapa.kind)
    graph.react("reverse_transcription", "Reverse-transcribe in the combined RT-PCR mix",
                StepKind.REVERSE_TRANSCRIPTION, ((rna, InputRole.TEMPLATE), (dt, InputRole.STRUCTURAL),
                 (switch, InputRole.STRUCTURAL), (rt, InputRole.CATALYST),
                 (kapa, InputRole.CATALYST)),
                (first, retained_dt, retained_tso, retained_rt, retained_kapa), source=mix_source)
    first_strand = Scene()
    first_strand.strand(
        "switched cDNA", [*first.state.strands["first cDNA"].segs,
                          Segment("Copied FS TSO DNA handle", revcomp(switch.state.segments[0].top),
                                  inferred=True)],
        label="Selected first-strand cDNA with incorporated FS dT primer",
    )
    switched = graph.product("switched", "Template-switched cDNA ending in the copied FS TSO handle",
                             MaterialKind.MOLECULAR, state=first_strand, inferred=True)
    pcr_tso = graph.product("tso_in_pcr", "FS TSO co-present at preamplification",
                            retained_tso.kind, state=retained_tso.state)
    pcr_dt = graph.product("dt_in_pcr", "FS dT30VN co-present at preamplification",
                           retained_dt.kind, state=retained_dt.state)
    pcr_kapa = graph.product("kapa_in_pcr", "KAPA HiFi co-present at preamplification",
                             retained_kapa.kind)
    graph.react("template_switch", "INFERRED — Copy the FS TSO handle after template switching", StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (retained_tso, InputRole.STRUCTURAL),
                 (retained_rt, InputRole.CATALYST), (retained_dt, InputRole.STRUCTURAL),
                 (retained_kapa, InputRole.CATALYST)),
                (switched, pcr_tso, pcr_dt, pcr_kapa), source=mix_source)
    heat_source = "Hahaut et al. published Methods, RT-PCR reaction for FS and FS-LA"
    activation = graph.input("preamp_initial_heat", "Initial 98 °C hold for 3 min",
                             MaterialKind.CONDITION, source=heat_source)
    heated = graph.product("heated_switched_cdna", "Switched first-strand cDNA after the initial heat hold",
                           MaterialKind.MOLECULAR, state=switched.state, inferred=True)
    heated_tso = graph.product("heated_tso", pcr_tso.label, pcr_tso.kind, state=pcr_tso.state)
    heated_dt = graph.product("heated_dt", pcr_dt.label, pcr_dt.kind, state=pcr_dt.state)
    heated_kapa = graph.product("heated_kapa", pcr_kapa.label, pcr_kapa.kind)
    graph.react("preamp_initial_denaturation", "Apply the initial high-temperature hold before cycling",
                StepKind.THERMAL_TREATMENT,
                ((switched, InputRole.TEMPLATE), (pcr_tso, InputRole.STRUCTURAL),
                 (pcr_dt, InputRole.STRUCTURAL), (pcr_kapa, InputRole.CATALYST),
                 (activation, InputRole.CONDITION)),
                (heated, heated_tso, heated_dt, heated_kapa), source=heat_source, changes_molecule=False,
                reason="The source performs the hold in the combined RT-PCR vessel. The primer and "
                       "polymerase stocks remain available to cycling without new additions.")
    graph.declare_reviewed_scope((activation.id,), heat_source)
    preamp = amplified_cdna(heated.state, heated_tso.state)
    amplified = graph.product("amplified", "Semi-suppressive amplified FS cDNA", MaterialKind.MOLECULAR, state=preamp)
    geometry = PCRGeometry.exact(preamp,
        PCRPrimer("FS TSO, DNA-alphabet reference", TSO_SEQUENCE, anneal_nt=len(TSO_SEQUENCE)),
        PCRPrimer("FS dT30VN", RT_SEQUENCE, anneal_nt=len(RT_SEQUENCE)),
        statement="Source Fig.1 uses FS TSO and FS-dT for amplification and crosses out ISPCR. Sites are checked on a primer-derived product reference; this does not prove RNA-primer extension or the complete first-cycle mechanism.")
    graph.react("preamp", "Semi-suppressive PCR in the same vessel; no separate ISPCR addition", StepKind.PCR,
                ((heated, InputRole.TEMPLATE), (heated_tso, InputRole.STRUCTURAL),
                 (heated_dt, InputRole.STRUCTURAL), (heated_kapa, InputRole.CATALYST)), (amplified,),
                geometry=StrandPCRGeometry(
                    heated.state,
                    (PCRStrandContact("switched cDNA", heated_tso.id, heated_tso.state,
                                      len(TSO_SEQUENCE)),),
                    "In the first cycle only the FS TSO has a site: its DNA handle pairs with the "
                    "copied handle and its rGrGrG tail with the inferred untemplated CCC on the "
                    "switched first strand. The copy then carries the FS dT30VN site. Fig. 1 uses "
                    "FS TSO and FS-dT for amplification and omits ISPCR."))
    known_arm = Scene()
    incoming = switched.state.strands["switched cDNA"]
    known_arm.strand("selected cDNA", incoming.segs, label=incoming.label)
    tso_parts = pcr_tso.state.segments
    known_arm.anneal("FS TSO", tso_parts, to="selected cDNA",
                     pair=(tso_parts[0].name, "Copied FS TSO DNA handle"), mod5="biotin",
                     label="FS TSO, rGrGrG paired with the inferred CCC")
    graph.annotate(DetailView(
        "preamp", "INFERRED — FS TSO pairing on the switched first strand",
        "The FS TSO DNA handle pairs with the copied handle, and its 3′ rGrGrG pairs with the "
        "untemplated CCC added by the reverse transcriptase (count inferred, not reported). "
        "This contact switches the RT template and later primes the first PCR copy.",
        state=known_arm))
    graph.annotate(DetailView("preamp", "Conditional amplified reference", geometry.statement,
                              state=geometry))
    beads = graph.input("beads", "SeraMag cleanup beads", MaterialKind.SELECTION)
    clean = graph.product("clean", "Purified cDNA for QC and normalization", MaterialKind.MOLECULAR, state=preamp)
    rejected = graph.product("cleanup_waste", "Material outside the retained cDNA fraction", MaterialKind.WASTE)
    graph.react("cleanup", "Clean up amplified cDNA with 0.8:1 SeraMag beads", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (clean, rejected))
    graph.discard(rejected, "Removed in the standard-FS cDNA cleanup; no quantitative recovery is asserted.")
    qc_source = "Hahaut et al. published Methods, Sample QC and Sample normalization"
    assay_sample = graph.product("picogreen_sample", "Separate amplified cDNA QC sample",
                                 MaterialKind.QC, state=clean.state)
    prep_stock = graph.product("cdna_stock", "Amplified cDNA retained for library preparation",
                                MaterialKind.MOLECULAR, state=clean.state)
    graph.react("sample_for_picogreen", "Allocate a separate PicoGreen assay sample", StepKind.SPLIT,
                ((clean, InputRole.TEMPLATE),), (assay_sample, prep_stock),
                changes_molecule=False, source=qc_source)
    assay = graph.input("picogreen", "Quant-iT PicoGreen dsDNA assay and Hidex Sense measurement",
                        MaterialKind.CONDITION, source=qc_source)
    assayed = graph.product("assayed_cdna", "Analytical sample after PicoGreen measurement",
                            MaterialKind.QC)
    concentration = graph.product("cdna_concentration", "Measured cDNA concentration",
                                  MaterialKind.CONDITION)
    graph.react("measure_picogreen", "Measure amplified cDNA concentration", StepKind.GENERIC,
                ((assay_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                (assayed, concentration), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical material."))
    normalized = graph.product("normalized_cdna", "100–200 pg/µL cDNA working dilution",
                               MaterialKind.MOLECULAR, state=prep_stock.state)
    graph.react("normalize_cdna", "Normalize the retained cDNA using its measured concentration",
                StepKind.GENERIC, ((prep_stock, InputRole.TEMPLATE),
                                   (concentration, InputRole.CONDITION)), (normalized,),
                changes_molecule=False, source=qc_source)
    transferred = graph.product("cdna_for_tagmentation", "1 µL cDNA working dilution",
                                MaterialKind.MOLECULAR, state=normalized.state)
    remainder = graph.product("remaining_cdna_dilution", "Working dilution left in original plate",
                              MaterialKind.MOLECULAR, state=normalized.state)
    graph.react("allocate_tagmentation_input", "Transfer the production sample to a new plate",
                StepKind.SPLIT, ((normalized, InputRole.TEMPLATE),), (transferred, remainder),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Later use of the remainder is unstated in the selected route."))
    graph.declare_reviewed_scope((assay.id,), qc_source)
    adapter = graph.input("transposome", "Commercial Nextera XT ATM transposome", MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 activity in ATM", MaterialKind.CATALYST)
    tagged = graph.product("tagged", "Tagmented cDNA; its Nextera XT ends are drawn after the initial extension", MaterialKind.MOLECULAR)
    graph.react("tagment", "Tagment using the commercial Nextera XT option", StepKind.TAGMENTATION,
                ((transferred, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)), (tagged,))
    nt = graph.input("nt", "Nextera NT neutralization buffer", MaterialKind.CONDITION)
    neutralized = graph.product("neutralized", "Neutralized tagmentation mixture", MaterialKind.MOLECULAR)
    graph.react("neutralize", "Neutralize with NT", StepKind.QUENCHING,
                ((tagged, InputRole.TEMPLATE), (nt, InputRole.CONDITION)), (neutralized,))
    npm = graph.input("npm", "Nextera PCR Master mix (NPM)", MaterialKind.CATALYST)
    forward = graph.input("s502", "Biotinylated S502 primer with terminal phosphorothioate", MaterialKind.OLIGO,
                          state=Construct([
                              Segment("P5", il.P5, "p5"),
                              Segment("S502 i5", I5_S502, "cbc", feature=I5_FEATURE),
                              Segment("s5", nx.S5, "s5"),
                          ], name="S502"))
    reverse = graph.input("n714", "Biotinylated N714 primer with terminal phosphorothioate", MaterialKind.OLIGO,
                          state=Construct([
                              Segment("P7", il.P7, "p7"),
                              Segment("N714 i7", I7_N714, "cbc", feature=I7_FEATURE),
                              Segment("s7", nx.S7, "s7"),
                          ], name="N714"))
    filled = graph.product("filled", "INFERRED selected initial-extension intermediate",
                           MaterialKind.MOLECULAR, state=indexing_template())
    graph.react("gap_fill", "Initial extension in the NPM/index-primer mixture", StepKind.EXTENSION,
                ((neutralized, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (npm, InputRole.CATALYST)), (filled,))
    final = final_library()
    library = graph.product("library", "Illustrative indexed FS library", MaterialKind.LIBRARY, state=final)
    graph.react("index_pcr", "INFERRED — primer-derived endpoint with canonical commercial ME assignment", StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (npm, InputRole.CATALYST)), (library,), geometry=index_geometry(filled.state))
    pool_source = "Hahaut et al. FLASH-seq standard protocol protocols.io kxygxzkrwv8j/v3, final cleanup"
    aliquot = graph.product("pool_contribution", "Indexed library aliquot for the final pool",
                            MaterialKind.MOLECULAR, state=library.state)
    spare = graph.product("indexed_library_remainder", "Remaining indexed library from this well",
                          MaterialKind.MOLECULAR, state=library.state)
    graph.react("sample_indexed_well", "Take this well's aliquot for final library cleanup", StepKind.SPLIT,
                ((library, InputRole.TEMPLATE),), (aliquot, spare),
                changes_molecule=False, source=pool_source)
    graph.mark_terminal(Terminal(spare.id, Disposition.STORED, "The detailed protocol permits storage."))
    peers = graph.input("other_indexed_aliquots", "Indexed contributions from other wells",
                        MaterialKind.MOLECULAR, source=pool_source)
    raw_pool = graph.product("raw_library_pool", "Pool of indexed well aliquots before cleanup",
                             MaterialKind.MOLECULAR, state=library.state)
    graph.react("pool_indexed_aliquots", "Pool the indexed contributions", StepKind.POOL,
                ((aliquot, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (raw_pool,),
                changes_molecule=False, source=pool_source)
    pooled = graph.product("pooled_library", "Pooled and bead-purified FS sequencing library", MaterialKind.LIBRARY, state=library.state)
    pool_beads = graph.input("pool_cleanup_beads", "SeraMag working solution for the pooled library",
                             MaterialKind.SELECTION, source=pool_source)
    final_waste = graph.product("final_waste", "Material removed in pooled-library cleanup", MaterialKind.WASTE)
    graph.react("pool_cleanup", "Clean the pooled indexed library with SeraMag beads", StepKind.CLEANUP,
                ((raw_pool, InputRole.TEMPLATE), (pool_beads, InputRole.SELECTION)), (pooled, final_waste),
                changes_molecule=False, source=pool_source)
    graph.discard(final_waste, "Removed during the source pooled-library bead cleanup.")
    graph.sequence(pooled, SequencingPlan(library=final, primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS))
    graph.declare_reviewed_scope((pool_beads.id,), pool_source)
    graph.declare_reviewed_scope((lysis.id,), lysis_source)
    graph.declare_reviewed_scope((mix.id,), mix_source)
    graph.declare_reviewed_scope(tuple(graph.steps) + ("rna", "dt", "rt", "tso", "kapa", "beads", "transposome", "tn5", "nt", "npm", "s502", "n714", "pooled_library", "other_indexed_aliquots"), SOURCE)
    graph.annotate(Highlight("preamp", "FLASH-seq removes the separate ISPCR reagent", "Original Supplementary Fig.1 visibly crosses out ISPCR and labels the amplifying oligos TSO and FS-dT. The article and detailed standard recipe list the same two oligos in one combined SSIV/KAPA reaction."))
    graph.annotate(SourceDiscrepancy(
        "tagment", "Commercial tagmentation recipe has inconsistent volumes",
        (SourceClaim("Author standard protocol v3, p21, step10.1 reagent table",
                     "ATM 0.250 µl + TD 2.000 µl + water 0.500 µl sums to 2.750 µl."),
         SourceClaim("Same v3 protocol, p22, continuation of step10.1",
                     "The table declares 3.000 µl total and instructs dispensing 3 µl mix before adding 1 µl cDNA."),
         SourceClaim("Defining article, standard tagmentation Methods; later author v4 pp21–22",
                     "The article specifies 0.5 µl ATM + 2 µl TD + 1 µl cDNA, with water to 4 µl. The later v4 table retains the 0.250/2.000/0.500 entries and 3.000 µl total.")),
        "The graph follows the commercial XT/NT/NPM reagent route without assigning reagent volumes or silently correcting a row.",
        "Both readers inspected the historical v3 original, including its printed table and continuation; the article independently identifies this route.",
        "The protocol table does not establish which component supplies its missing 0.250 µl. A volume or concentration cannot be selected from that inconsistent table alone."))
    return graph.require_publishable()


def retained_route(graph, library_rows):
    from chemdraw import MolecularState, Workflow, duplex_rows, strand_row, workflow_panel

    start = graph.materials["rna"]
    workflow = Workflow(MolecularState(start.label, (strand_row(start.state.segments),)),
                        track_graph=False)
    for endpoint, title, note in (
        ("first", "Copy polyadenylated RNA from the FS dT primer",
         "The oligo(dT) primer supplies the first FS handle."),
        ("switched", "Template-switch at the opposite end",
         "The FS template-switch oligo supplies the second handle."),
        ("amplified", "Preamplify cDNA with the two FS oligos",
         "The same dT and switching oligos support the combined RT-PCR preparation."),
        ("filled", "Fragment and prepare the selected Nextera end structure",
         "Commercial tagmentation creates the new ends. The diagram shows their "
         "conditional structure after the first filling extension."),
    ):
        material = graph.materials[endpoint]
        state = material.state
        if isinstance(state, Construct):
            unpaired = tuple(segment.name + "'" for segment in state if segment.is_role_token())
            rows = duplex_rows(state, unpaired=unpaired)
        else:
            rows = state.rows()
        workflow.react(title, rows, name=material.label, note=note)
    workflow.react("Complete both sample indexes and flow-cell arms", library_rows,
                   name=graph.materials["library"].label,
                   note="The S502 and N714 sequences illustrate the two index positions.")
    return workflow_panel(workflow, cls="long")


def render_page():
    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["pooled_library"]
    library_rows = Scene.duplex(plan.library.segments).rows()
    ordered = [oligo("FS dT30VN", rt_primer().segments, mods="/5Biosg/"),
        oligo("FS TSO", [Segment("FS handle", HANDLE), Segment("RNA G tail", "rGrGrG", placeholder=True)], mods="/5Biosg/")]
    for name, sequence in (("S502, illustrative", INDEX_FORWARD), ("N714, illustrative", INDEX_REVERSE)):
        ordered.append(oligo(name, [Segment("primer", sequence[:-1]), Segment("terminal bond", "*" + sequence[-1], placeholder=True)], mods="/5Biosg/"))
    return assemble_page(graph, [
        head("FLASH-seq library chemistry"),
        '<div class="wrap" data-protocol-complete="true"><h1>FLASH-seq — standard full-length single-cell RNA</h1>',
        '<p>Copy cellular polyadenylated RNA with the standard FLASH-seq preparation and commercial '
        'Nextera XT library finishing. <a href="https://doi.org/10.1038/s41587-022-01312-3">'
        'Hahaut et al. (2022)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The standard NextSeq 550 run uses 75 cycles of transcript Read 1 and two '
        'eight-cycle sample indexes. The original acquisition is 75–8–8–0. '
        'The S502 and N714 sequences illustrate library positions. The graph leaves their '
        'experimental well assignments open.</p>',
        sp.read_content_table(plan.library, plan.primers, plan.read_lengths,
                              acquired_roles=plan.acquired_roles),
        panel(library_rows, cls="long",
              caption="Conditional S502/N714 endpoint for the standard Nextera XT route."),
        '<p>The commercial tagmentation volumes differ between the defining paper and detailed '
        'v3 protocol. The graph leaves them open. The commercial terminal regions are inferred.</p>',
        AnnotationSlot.SEQUENCING,
        '<h2>Retained molecular route</h2>',
        retained_route(graph, library_rows),
        '<details><summary>Full standard preparation and material outcomes</summary>',
        protocol_graph_panels(graph), '</details>',
        '<details><summary>Calculated sequencing-primer placement</summary>',
        sp.section(plan.library, plan.primers, heading="Primer placement on the illustrative library",
                   read_lengths=plan.read_lengths, required_roles=plan.acquired_roles,
                   show_read_content=False),
        '</details>',
        '<details><summary>Source discrepancy, protocol scope and printed oligo orders</summary>',
        info('The <a href="https://doi.org/10.17504/protocols.io.kxygxzkrwv8j/v3">linked author standard '
             'protocol v3</a> supplies the oligo ordering example. FS-LA, FS-UMI, in-house '
             'Tn5/KAPA enrichment and plexWell are distinct options. This standard branch has '
             'no assigned UMI. Other commercial tagmentation product structures and fates remain open.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        '<seq>' + "".join(ordered) + '</seq></details>',
        '<p class="research-notes"><a href="01_flash-seq.html">Research notes</a></p></div>',
    ], collapse_detail_views=True)


def selftest():
    c = Check()
    bundle = data_root() / "sources" / HERE.parent.name
    original = Source(bundle / "s41587-022-01312-3_PMC9546769.xml.txt", "https://doi.org/10.1038/s41587-022-01312-3")
    if have(c, original, label="FLASH defining Methods transcription"):
        text = original.path.read_text()
        dt = text.split("FS-dT30VN (5′Bio-", 1)[1].split("-3′", 1)[0]
        dt = re.sub(r"T(\d+)", lambda m: "T" * int(m[1]), dt)
        c("FS dT30VN literal source expansion", RT_SEQUENCE, dt)
        source_tso = text.split("FS-TSO (5′Bio-", 1)[1].split("-3′", 1)[0]
        c("FS TSO modifications and RNA G tail", TSO_AS_WRITTEN, source_tso)
        c("standard source acquisition", "75-8-8-0" in text.split("Sample pooling and sequencing (all protocols)", 1)[1])
    author = Source(bundle / "protocolsio_flash-seq-protocol-kxygxzkrwv8j_v3.pdf.txt",
                    "https://doi.org/10.17504/protocols.io.kxygxzkrwv8j/v3")
    if have(c, author, label="article-linked v3 modified index oligos"):
        compact = re.sub(r"\s+", "", author.path.read_text())
        for name, sequence in (("S502", INDEX_FORWARD), ("N714", INDEX_REVERSE)):
            c(name + " full modified primer in original v3 table",
              "/5Biosg/" + sequence[:-1] + "*" + sequence[-1] in compact)
    protocol_graph()
    raise SystemExit(c.report())
