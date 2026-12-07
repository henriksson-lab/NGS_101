"""Source-owned reaction graphs for SCRB-seq and its mcSCRB successor."""
from __future__ import annotations

import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import scrb as S
import illumina as il
import nextera as nx
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

PAPERS = {
    S.SCRB: ("10.1101/003236", "SCRB-seq"),
    S.MCSCRB: ("10.1038/s41467-018-05347-6", "mcSCRB-seq"),
}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def rt_scenes(protocol: str) -> tuple[Scene, Scene]:
    mrna = [seg("body", "XXXXXXXX...XXXXXXXX", placeholder=True), seg("poly(A)", "A" * S.DT_LEN)]
    primer = [seg("R1 handle", S.FULL_HANDLE, "r1"),
              seg("cell barcode", "B" * S.BARCODE_LEN, "cbc", placeholder=True),
              seg("UMI", "N" * S.UMI_LEN, "umi", placeholder=True),
              seg("dT", "T" * S.DT_LEN)]
    first = [*primer, *complement_segments([mrna[0]]), seg("CCC", "CCC", "tso")]
    tso = [seg("PCR handle", S.PCR_HANDLE, "r1"), seg("GGG", "GGG", "tso")]
    p = Scene(); p.strand("mRNA", mrna); p.anneal("barcoded oligo-dT", primer, to="mRNA", pair=("dT", "poly(A)"), mod5="biotin"); p.arrow("barcoded oligo-dT", "reverse transcriptase")
    sw = Scene(); sw.strand("mRNA", mrna); sw.anneal("first-strand cDNA", first, to="mRNA", pair=("dT", "poly(A)"), mod5="biotin"); sw.anneal("TSO", tso, to="first-strand cDNA", pair=("GGG", "CCC"), above=True); sw.arrow("first-strand cDNA", "template switch")
    return p, sw


def scrb_rt_products() -> tuple[Scene, Scene]:
    mrna = [seg("body", "X" * 16 + "NN", placeholder=True), seg("poly(A)", "A" * S.DT_LEN)]
    primer = S.oligo_dt_segments()
    first = Scene()
    first.strand("mRNA", mrna)
    first.anneal("first-strand cDNA", [*primer, *complement_segments([seg("body", "X" * 16, placeholder=True)]),
                                     seg("CCC", "CCC", "tso")],
                 to="mRNA", pair=("T30", "poly(A)"), mod5="biotin")
    switched = Scene()
    switched.strand("switched cDNA", [*first.strands["first-strand cDNA"].segs,
                                      seg("copied TSO handle", revcomp(S.PCR_HANDLE), "r1")],
                    mod5="biotin")
    return first, switched



def tagmented_enrichment_scene(template: Construct) -> Scene:
    """One retained capture-side fragment with a staggered s7 end."""
    retained = list(template)[:-2]
    gap_size = nx.TAGMENTATION_GAP
    insert = retained[-1]
    retained[-1] = seg(insert.name, "X" * (len(insert.top) - gap_size), placeholder=True)
    complement = complement_segments(retained)
    scene = Scene()
    scene.strand("retained capture-side strand", retained,
                 label="recessed cDNA 3′ end")
    scene.anneal("transferred s7 strand", [
        seg("s7", nx.S7, "s7"),
        seg("mosaic end", nx.ME, "me"),
        seg("exposed cDNA across the gap", "X" * gap_size, placeholder=True),
        *complement,
    ], to="retained capture-side strand", pair=("cDNA'", "cDNA"),
       unpaired=tuple(part.name for part in complement if part.placeholder),
       label="s7-tagged opposite strand")
    scene.anneal("short transposon strand", [seg("short ME complement", nx.ME_RC, "me")],
                 to="transferred s7 strand", pair=("short ME complement", "mosaic end"),
                 above=True, mod5="p")
    return scene


def graph_for(protocol: str) -> ProtocolGraph:
    if protocol != S.SCRB:
        raise ValueError(f"unknown SCRB protocol: {protocol!r}")
    source = "https://doi.org/" + PAPERS[protocol][0]
    graph = ProtocolGraph(protocol, authority=source)
    first_state, switched_state = scrb_rt_products()
    pre_rt_scope = source + "; Supplementary Information p. 2, SCRB-Seq of sorted single cells"
    rna = Scene()
    rna.strand("mRNA", first_state.strands["mRNA"].segs, label="Representative cellular RNA")
    frozen = graph.input("mrna", "Frozen sorted-cell preparation in one well",
                         MaterialKind.BIOLOGICAL, state=rna, primary=True)
    thaw_conditions = graph.input("cell_thaw_conditions", "Source five-minute thaw at room temperature",
                                  MaterialKind.CONDITION)
    thawed = graph.product("thawed_cell", "Thawed well material", MaterialKind.BIOLOGICAL,
                           state=frozen.state)
    graph.react("thaw_cell", "Thaw the sorted-cell preparation",
                StepKind.THERMAL_TREATMENT,
                ((frozen, InputRole.TEMPLATE), (thaw_conditions, InputRole.CONDITION)),
                (thawed,), changes_molecule=False, source=pre_rt_scope)
    ercc = graph.input("ercc_spike_in", "Diluted ERCC RNA Spike-In Mix",
                       MaterialKind.BIOLOGICAL, source=pre_rt_scope)
    with_spike = Scene()
    with_spike.strand("mRNA", rna.strands["mRNA"].segs, label="Representative cellular RNA")
    with_spike.strand("ERCC", [seg("ERCC RNA species", "[ERCC RNA]", placeholder=True)])
    mrna = graph.product("spiked_well", "One thawed well with added ERCC RNA",
                         MaterialKind.MOLECULAR, state=with_spike)
    graph.react("add_ercc", "Add ERCC RNA to the well before reverse transcription",
                StepKind.GENERIC, ((thawed, InputRole.TEMPLATE), (ercc, InputRole.SPIKE_IN)),
                (mrna,), changes_molecule=False, source=pre_rt_scope)
    graph.declare_reviewed_scope(("cell_thaw_conditions", "thaw_cell", "ercc_spike_in", "add_ercc"),
                                 pre_rt_scope)
    oligo_dt = graph.input("barcoded_oligo_dt", "barcoded oligo-dT E3V6NEXT",
                           MaterialKind.OLIGO,
                           state=S.FULL_HANDLE + "N" * (S.BARCODE_LEN + S.UMI_LEN)
                                 + "T" * S.DT_LEN + "VN",
                           source=source + "; E3V6NEXT in Supplementary Methods")
    reverse_transcriptase = graph.input("reverse_transcriptase",
                                       "template-switching reverse transcriptase",
                                       MaterialKind.CATALYST)
    switched_strand = Construct(switched_state.strands["switched cDNA"].segs)
    first = graph.product("first_strand", "barcoded first-strand cDNA",
                          MaterialKind.MOLECULAR, state=first_state)
    graph.react("reverse_transcription",
                "Reverse-transcribe from the barcoded oligo-dT primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((mrna, InputRole.TEMPLATE),
                 (oligo_dt, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "E5V6NEXT template-switching oligo",
                      MaterialKind.OLIGO, state=Construct(S.tso_segments(protocol)))
    switched = graph.product("template_switched_cdna",
                             "template-switched barcoded cDNA",
                             MaterialKind.MOLECULAR, state=switched_state)
    graph.react("template_switch", "Install the opposite preamplification handle",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (switched,))

    peers = graph.input("peer_wells", "barcoded cDNA from the other wells",
                        MaterialKind.MOLECULAR, state=switched_state)
    pooled = graph.product("pooled_cdna", "pooled barcoded cDNA",
                           MaterialKind.MOLECULAR, state=switched_state)
    graph.react("pool", "Pool wells after cell-barcode installation", StepKind.POOL,
                ((switched, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pooled,), changes_molecule=False)
    concentrator = graph.input("cdna_column", "DNA Clean & Concentrator-5 column",
                               MaterialKind.SELECTION)
    concentrated = graph.product("concentrated_cdna", "Concentrated pooled cDNA",
                                 MaterialKind.MOLECULAR, state=pooled.state)
    excluded = graph.product("cdna_column_waste", "Unretained column fractions", MaterialKind.WASTE)
    graph.react("concentrate_cdna", "Purify and concentrate pooled cDNA", StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE),(concentrator, InputRole.SELECTION)),
                (concentrated, excluded), changes_molecule=False)
    graph.discard(excluded, "Excluded during column recovery.")
    exonuclease = graph.input("exonuclease_i", "exonuclease I",
                              MaterialKind.CATALYST)
    cleaned = graph.product("cleaned_cdna", "Pooled cDNA after primer digestion",
                            MaterialKind.MOLECULAR, state=concentrated.state, chemical_state=switched_strand)
    digest_view = Scene()
    digest_view.strand("primer-derived fragments",
                       [seg("primer-derived degradation products", "[primer fragments]", placeholder=True)],
                       label="Copresent after enzymatic digestion")
    debris = graph.product("primer_digest_debris", "Primer-derived material carried into PCR",
                           MaterialKind.MOLECULAR, state=digest_view)
    graph.react("remove_unused_primers", "Digest unused primers with exonuclease I",
                StepKind.DIGESTION,
                ((concentrated, InputRole.TEMPLATE),
                 (exonuclease, InputRole.CATALYST)), (cleaned, debris),
                reason="PCR follows the digestion. Exact primer products and their later partition are unassigned.")

    preamp_primer = PCRPrimer("SINGV6", S.PCR_HANDLE)
    preamp_oligo = graph.input("preamp_primer", "SINGV6 preamplification primer",
                               MaterialKind.OLIGO,
                               state=Construct([seg("SINGV6", S.PCR_HANDLE)]))
    preamp_polymerase = graph.input("preamp_polymerase", "Advantage 2 Polymerase Mix (Clontech)",
                                    MaterialKind.CATALYST)
    founding = PrimerExtension(switched_strand, preamp_oligo.state, len(S.PCR_HANDLE),
                               "SINGV6 binds the copied TSO handle before the opposite site is available.")
    founding_copy = founding.product("Representative SINGV6 founding strand")
    founding_state = Scene()
    founding_state.strand("founding strand", list(founding_copy), mod5="biotin")
    founding_state.anneal("source first strand", list(switched_strand), to="founding strand",
                         pair=(switched_strand.segments[-1].name, founding_copy.segments[0].name),
                         mod5="biotin")
    founder = graph.product("founding_cdna", "Paired cDNA after first SINGV6 extension",
                            MaterialKind.MOLECULAR, state=founding_state, chemical_state=founding_copy)
    graph.react("copy_singv6", "Extend SINGV6 on the recovered first strand in the PCR mixture",
                StepKind.EXTENSION, ((cleaned, InputRole.TEMPLATE),
                                     (preamp_oligo, InputRole.STRUCTURAL),
                                     (preamp_polymerase, InputRole.CATALYST)),
                (founder,), geometry=founding)
    graph.declare_reviewed_scope(("copy_singv6",), source + "; Supplementary Methods, SINGV6")
    preamp_state = S.preamp_product()
    amplified = graph.product("amplified_cdna", "amplified full-length cDNA",
                              MaterialKind.MOLECULAR, state=preamp_state)
    graph.react("preamp", "Continue SINGV6 amplification in the same PCR mixture",
                StepKind.PCR,
                ((founder, InputRole.TEMPLATE), (debris, InputRole.STRUCTURAL),
                 (preamp_oligo, InputRole.STRUCTURAL),
                 (preamp_polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.symmetric(
                    founding_copy, preamp_primer,
                    statement="SINGV6 binds the shared handle at both cDNA ends."))

    cdna_beads = graph.input("preamp_ampure", "0.6× AMPure XP for full-length cDNA", MaterialKind.SELECTION)
    purified = graph.product("purified_preamp", "Purified full-length cDNA",
                             MaterialKind.MOLECULAR, state=preamp_state)
    wash = graph.product("preamp_cleanup_waste", "Excluded bead cleanup fractions", MaterialKind.WASTE)
    graph.react("purify_preamp", "Purify full-length cDNA on AMPure XP", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE),(cdna_beads, InputRole.SELECTION)),
                (purified, wash), changes_molecule=False)
    graph.discard(wash, "Excluded during bead cleanup.")
    preamp_qc = graph.product("preamp_qubit_sample", "Qubit sample of purified full-length cDNA",
                              MaterialKind.QC)
    xt_input = graph.product("quantified_cdna", "Full-length cDNA retained for Nextera XT",
                             MaterialKind.MOLECULAR, state=preamp_state)
    graph.react("quantify_preamp", "Reserve material to quantify purified cDNA", StepKind.SPLIT,
                ((purified, InputRole.TEMPLATE),), (preamp_qc, xt_input), changes_molecule=False)
    graph.mark_terminal(Terminal(preamp_qc.id, Disposition.QC, "Used for Qubit dsDNA HS quantification."))

    transposome = graph.input("transposome", "s7-loaded Nextera transposome",
                              MaterialKind.ADAPTER,
                              state=Construct([seg("s7", nx.S7, "s7"),
                                               seg("ME", nx.ME, "me")]))
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    template = S.enrichment_template()
    tagmented = graph.product(
        "tagmented_capture_fragment", "oligo-dT/s7 tagmentation product",
        MaterialKind.MOLECULAR, state=tagmented_enrichment_scene(template))
    tagment_waste = graph.product(
        "tagment_waste", "other tagmentation topologies",
        MaterialKind.WASTE)
    graph.react("tagment", "Tagment amplified full-length cDNA",
                StepKind.TAGMENTATION,
                ((xt_input, InputRole.TEMPLATE),
                 (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)),
                (tagmented, tagment_waste))
    graph.discard(tagment_waste,
                  "lacks the selected oligo-dT-handle/s7 primer combination")

    p5_primer = PCRPrimer("P5NEXTPT5", S.P5_ENRICH, anneal_nt=len(S.FULL_HANDLE))
    n7_sequence = il.P7 + "N" * 8 + nx.S7
    n7_primer = PCRPrimer("N7xx", n7_sequence, anneal_nt=len(nx.S7))
    p5 = graph.input("p5_enrichment_primer", "P5NEXTPT5 enrichment primer",
                     MaterialKind.OLIGO,
                     state=Construct([seg("P5NEXTPT5", S.P5_ENRICH)]))
    n7 = graph.input("n7_index_primer", "N7xx indexed enrichment primer",
                     MaterialKind.OLIGO,
                     state=Construct([seg("N7xx", n7_sequence, placeholder=True)]))
    library_polymerase = graph.input("library_polymerase", "library-PCR polymerase",
                                     MaterialKind.CATALYST)
    enrichment_template = graph.product(
        "enrichment_template", "gap-filled oligo-dT/s7 PCR precursor",
        MaterialKind.MOLECULAR, state=template)
    graph.react("index_gap_fill", "Fill the recessed strand at the Nextera opening hold",
                StepKind.EXTENSION,
                ((tagmented, InputRole.TEMPLATE), (library_polymerase, InputRole.CATALYST)),
                (enrichment_template,))
    final = S.final_library(protocol)
    enriched = graph.product("enriched_library", "Indexed library after enrichment PCR",
                             MaterialKind.MOLECULAR, state=final)
    graph.react("enrichment_pcr", "Select the 3′ cDNA end and add P5, P7 and i7",
                StepKind.PCR,
                ((enrichment_template, InputRole.TEMPLATE),
                 (p5, InputRole.STRUCTURAL), (n7, InputRole.STRUCTURAL),
                 (library_polymerase, InputRole.CATALYST)), (enriched,),
                geometry=PCRGeometry.exact(
                    template, p5_primer, n7_primer,
                    statement="P5NEXTPT5 pairs to the inherited oligo-dT Read 1 handle "
                              "and N7xx pairs to the copied s7 site after the opening hold. "
                              "The index member remains unassigned."))
    beads = graph.input("library_ampure", "0.6× AMPure XP for post-PCR purification",
                        MaterialKind.SELECTION)
    eluate = graph.product("library_bead_eluate", "Recovered bead-cleaned library",
                           MaterialKind.MOLECULAR, state=final)
    washes = graph.product("library_bead_waste", "Excluded bead cleanup fractions",
                           MaterialKind.WASTE)
    graph.react("library_bead_cleanup", "Purify enriched PCR product by 0.6× AMPure XP",
                StepKind.CLEANUP, ((enriched, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (eluate, washes), changes_molecule=False)
    graph.discard(washes, "Physical cleanup fractions; species recovery unassigned.")
    gel = graph.input("library_gel", "2% E-Gel EX", MaterialKind.SELECTION)
    selected = graph.product("library_gel_slice", "Excised 300–800 bp library fraction",
                             MaterialKind.MOLECULAR, state=final)
    outside = graph.product("library_outside_gel", "Gel fractions outside the collected interval",
                            MaterialKind.WASTE)
    graph.react("library_gel_select", "Select the 300–800 bp interval on E-Gel EX",
                StepKind.SELECTION, ((eluate, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (selected, outside), changes_molecule=False)
    graph.discard(outside, "Uncollected gel fractions; recovery and carryover unassigned.")
    column = graph.input("library_gel_column", "QIAquick Gel Extraction Kit", MaterialKind.SELECTION)
    eluate = graph.product("gel_eluate", "Recovered size-selected DNA",
                           MaterialKind.MOLECULAR, state=selected.state)
    residue = graph.product("gel_extraction_waste", "Removed gel and column fractions",
                            MaterialKind.WASTE)
    graph.react("extract_gel_library", "Recover the selected DNA with QIAquick",
                StepKind.CLEANUP, ((selected, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (eluate, residue), changes_molecule=False)
    graph.discard(residue, "Excluded during column recovery.")
    qc = graph.product("qubit_sample", "Qubit concentration sample", MaterialKind.QC)
    library = graph.product("library", f"{protocol} sequencing library",
                            MaterialKind.LIBRARY, state=eluate.state)
    graph.react("allocate_qubit", "Withdraw a Qubit sample from the recovered library",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (qc, library),
                changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Used for the concentration measurement."))
    lengths = {"Read 1": 17, "Index 1 (i7)": 8, "Read 2": 34}
    acquisition_source = "Soumillon et al. original Supplementary Information, pp. 2–3."
    flow_cell = graph.input("hiseq_flow_cell", "Illumina HiSeq paired-end flow cell",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("hiseq_library", "Gel-recovered, quantified library presented to HiSeq",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("present_hiseq_library", "Present the quantified library for the reported HiSeq reads",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (flow_cell, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("hiseq_flow_cell", "present_hiseq_library", "hiseq_library"),
                                  acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=final, primers=S.READ_PRIMERS,
        acquired_roles=tuple(p.role for p in S.READ_PRIMERS),
        read_lengths=lengths,
        read_uses={"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Read 2": "include"}))
    reviewed = [
        "mrna", "barcoded_oligo_dt", "reverse_transcriptase",
        "reverse_transcription", "tso", "template_switch", "peer_wells", "pool",
        "cdna_column", "concentrate_cdna", "exonuclease_i", "remove_unused_primers", "preamp_primer",
        "preamp_polymerase", "preamp", "preamp_ampure", "purify_preamp", "quantify_preamp", "transposome", "tn5", "tagment",
        "p5_enrichment_primer", "n7_index_primer", "library_polymerase", "index_gap_fill",
        "enrichment_pcr", "library_ampure", "library_bead_cleanup", "library_gel",
        "library_gel_select", "library_gel_column", "extract_gel_library", "allocate_qubit", "library",
    ]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph() -> ProtocolGraph:
    """The named original SCRB-seq method, for independent audits."""
    return graph_for(S.SCRB)
