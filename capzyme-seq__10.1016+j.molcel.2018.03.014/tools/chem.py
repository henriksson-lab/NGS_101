"""Private reference drawing for the in vitro CapZyme-Seq i107 ligation."""
from pathlib import Path
from dataclasses import replace
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, workflow_from_protocol_graph, workflow_panel)
from illumina import P5, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal
from protocol_views import render_annotations
from page import head, info
from seqprimers import SeqPrimer, diagram, feature_spans, read_spec, read_spec_table

PAGE_FILE = "capzyme-seq.html"
TABLE_S1 = "Vvedenskaya et al. 2018, original Table S1, library oligo rows"
S1115 = SeqPrimer("Read 1", "s1115", "CTACAC" + TRUSEQ_SMALL_RNA_RA5, TABLE_S1)
S128A = "CCTTGGCACCCGAGAATTCCA"
RPI1_P7 = "CAAGCAGAAGACGGCATACGAGAT"
RPI1_INDEX = "CGTGAT"
RPI1_CONTACT = "GTGACTGGAGTT" + S128A


def i107():
    return [
        Segment("i107 fixed RNA arm", "GUUCAGAGUUCUACAGUCCGACGAUC", "r1"),
        Segment("treatment barcode", "AGUC", "cbc",
                feature=feature("capzyme.treatment", "inline_barcode", "whitelist",
                                whitelist="CapZyme-Seq i105–i108")),
        Segment("molecular tag", "N" * 11, "umi", placeholder=True,
                feature=feature("capzyme.molecule", "umi", "random")),
    ]


def ligation_scenes():
    target = Segment("processed RNA", "[RNA body]", placeholder=True)
    before = Scene()
    before.strand("i107", i107(), mod3="OH")
    before.strand("substrate", [target], mod5="P")
    before.ligation_end("i107", "molecular tag", kind="single-strand", polarity="3-prime",
                       owner="adapter", text="i107 3′ hydroxyl")
    before.ligation_end("substrate", target.name, kind="single-strand", polarity="5-prime",
                       owner="substrate", text="Processed RNA 5′ monophosphate")
    after = Scene()
    after.strand("product", [*i107(), target])
    after.junction("product", "molecular tag", "processed RNA")
    return before, after


def protocol_graph():
    graph = ProtocolGraph("CapZyme-Seq i107 in vitro library handoff",
                          authority="Associated study PMC5935523, 5′ adaptor ligation Methods")
    before, after = ligation_scenes()
    substrate = Scene()
    substrate.strand("substrate", before.strands["substrate"].segs, mod5="P")
    donor = Scene()
    donor.strand("i107", i107(), mod3="OH")
    rna = graph.input("processed_rna", "Representative processed in vitro RNA",
                      MaterialKind.MOLECULAR, state=substrate, primary=True)
    adapter = graph.input("i107", "Published i107 RNA adapter", MaterialKind.ADAPTER,
                          state=donor, source=TABLE_S1)
    ligase = graph.input("rna_ligase", "T4 RNA ligase 1", MaterialKind.CATALYST)
    adapted = graph.product("adapted_rna", "i107-bearing representative RNA",
                            MaterialKind.MOLECULAR, state=after, inferred=True)
    graph.react("attach_i107", "INFERRED — i107 covalently joined to the RNA 5′ end",
                StepKind.LIGATION,
                ((rna, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "single-strand", before,
                    statement="The i107 3′ hydroxyl meets the processed RNA 5′ monophosphate.",
                ))
    downstream = "Vvedenskaya et al. 2018 associated manuscript, Methods: 5′ adaptor ligation through sequencing"

    def recover(key, template, label, material, *, select=False):
        reagent = graph.input(key + "_reagent", material, MaterialKind.SELECTION)
        kept = graph.product(key + "_kept", label, MaterialKind.MOLECULAR, state=template.state)
        waste = graph.product(key + "_reject", "Excluded workup fractions", MaterialKind.WASTE)
        graph.react(key, label, StepKind.SELECTION if select else StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (reagent, InputRole.SELECTION)),
                    (kept, waste), changes_molecule=False, source=downstream)
        graph.discard(waste, "Outside the recovered production fraction.")
        graph.declare_reviewed_scope((key, reagent.id), downstream)
        return kept

    other_rna = graph.input("other_treatment_rna", "Other three independently ligated treatment reactions",
                            MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_rna", "Combined four-reaction adapter-ligated RNA pool",
                           MaterialKind.MOLECULAR, state=adapted.state)
    graph.react("pool_rna", "Combine the four adapter-ligated treatment reactions before PAGE", StepKind.POOL,
                ((adapted, InputRole.TEMPLATE), (other_rna, InputRole.TEMPLATE)), (pooled,),
                changes_molecule=False, source=downstream)
    selected_rna = recover("rna_gel", pooled, "Recover the approximately 150 nt RNA band",
                           "10% denaturing urea PAGE and gel recovery", select=True)
    rt_primer = graph.input("s128a", "Published s128A RT primer; occupied RNA site unassigned",
                            MaterialKind.OLIGO, state=Construct([Segment("s128A", S128A)]),
                            source=TABLE_S1)
    primer_conditions = graph.input("rt_preincubation", "Heat and cool before adding reverse transcriptase",
                                    MaterialKind.CONDITION)
    prepared_rna = graph.product("prepared_rt_template", "Recovered RNA mixed with s128A after heating and cooling",
                                 MaterialKind.MOLECULAR, state=selected_rna.state)
    retained_primer = graph.product("retained_s128a", "s128A retained in the prepared mixture",
                                    MaterialKind.OLIGO, state=rt_primer.state)
    graph.react("prepare_rt", "Heat and cool the recovered RNA with s128A",
                StepKind.THERMAL_TREATMENT,
                ((selected_rna, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (primer_conditions, InputRole.CONDITION)), (prepared_rna, retained_primer),
                changes_molecule=False, source=downstream)
    rt_enzyme = graph.input("rt_enzyme", "SuperScript III reverse transcriptase", MaterialKind.CATALYST)
    copied_rna = [replace(part, top=part.top.replace("U", "T"), inferred=True)
                  for part in prepared_rna.state.strands["product"].segs]
    copied_regions = complement_segments(copied_rna)
    copied_regions[0] = Segment("Transcript-derived DNA region", "[cDNA insert]",
                                placeholder=True, inferred=True)
    cdna_view = Scene()
    cdna_view.strand("i107 cDNA", [
        Segment("s128A", S128A, inferred=True),
        *copied_regions,
    ], label="INFERRED — representative first-strand cDNA reaching i107")
    first_strand_view = Scene()
    first_strand_view.strand("original RNA", prepared_rna.state.strands["product"].segs,
                            label="Retained i107-ligated RNA template")
    first_strand_view.anneal(
        "i107 cDNA", cdna_view.strands["i107 cDNA"].segs, to="original RNA",
        pair=(copied_regions[-1].name, "i107 fixed RNA arm"),
        unpaired=("s128A", copied_regions[0].name),
        label=cdna_view.strands["i107 cDNA"].label,
    )
    first_strand = graph.product("rt_product", "First-strand cDNA and RNA template",
                                 MaterialKind.MOLECULAR, state=first_strand_view, inferred=True)
    graph.react("reverse_transcribe", "Make first-strand cDNA from the recovered RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((prepared_rna, InputRole.TEMPLATE), (retained_primer, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST)), (first_strand,), source=downstream)
    rnase = graph.input("rnase_h", "RNase H", MaterialKind.CATALYST)
    cdna = graph.product("rnase_treated_cdna", "First-strand cDNA after RNase H treatment",
                          MaterialKind.MOLECULAR, state=cdna_view, inferred=True)
    graph.react("remove_rna", "Digest RNA in the first-strand mixture", StepKind.DIGESTION,
                ((first_strand, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)), (cdna,),
                source=downstream)
    selected_cdna = recover("cdna_gel", cdna, "Recover the approximately 80–150 nt cDNA band",
                            "10% denaturing urea PAGE and gel recovery", select=True)
    dilution = graph.input("cdna_diluent", "Nuclease-free water for cDNA dilution", MaterialKind.CONDITION)
    diluted = graph.product("diluted_cdna", "Diluted selected cDNA stock", MaterialKind.MOLECULAR,
                            state=selected_cdna.state)
    graph.react("dilute_cdna", "Dilute selected cDNA before emulsion PCR",
                StepKind.GENERIC, ((selected_cdna, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=downstream)
    pcr_input = graph.product("epcr_cdna_aliquot", "Selected 2 µL cDNA aliquot for emulsion PCR",
                              MaterialKind.MOLECULAR, state=diluted.state)
    remainder = graph.product("cdna_remainder", "Remaining diluted cDNA stock", MaterialKind.MOLECULAR,
                              state=diluted.state)
    graph.react("allocate_epcr", "Transfer the source cDNA aliquot into emulsion PCR",
                StepKind.SPLIT, ((diluted, InputRole.TEMPLATE),), (pcr_input, remainder),
                changes_molecule=False, source=downstream)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred stock remains outside the depicted reaction."))
    rp1 = graph.input("rp1", "RP1 common PCR primer from the original Table S1",
                      MaterialKind.OLIGO,
                      state=Construct([Segment("RP1", P5 + TRUSEQ_SMALL_RNA_RA5[:-5], inferred=True)]),
                      source=TABLE_S1)
    indexed_primer = graph.input("index_pcr_primer", "Table S1 RPI1 index example",
                                  MaterialKind.OLIGO, state=Construct([
                                      Segment("RPI1 P7 arm", RPI1_P7),
                                      Segment("RPI1 sample-index example", RPI1_INDEX,
                                              feature=feature("capzyme.rpi1", "sample_index", "fixed")),
                                      Segment("RPI1 3′ arm", RPI1_CONTACT),
                                  ]),
                                  source=TABLE_S1)
    polymerase = graph.input("epcr_polymerase", "Phusion HF for Micellula emulsion PCR",
                             MaterialKind.CATALYST)
    binding = StrandPCRGeometry(
        pcr_input.state,
        (PCRStrandContact("i107 cDNA", rp1.id, rp1.state, len(TRUSEQ_SMALL_RNA_RA5[:-5])),),
        "RP1 pairs to the copied i107 interval on the representative cDNA.",
    )
    first_copy, = binding.bindings()
    reciprocal = PrimerExtension(
        first_copy.product("Conditional full RP1 copy"),
        indexed_primer.state, len(S128A),
        "The original RPI1 3′ arm can pair on a copy that extends through s128A. "
        "The study sample-to-index assignment remains open.",
    )
    product = reciprocal.product("Conditional i107 amplicon with the Table S1 RPI1 example")
    amplified = graph.product("amplified_cdna", "Emulsion PCR products with conditional i107 read end",
                              MaterialKind.MOLECULAR, state=product, inferred=True)
    graph.react("emulsion_pcr", "Amplify the selected cDNA with Illumina index primers",
                StepKind.PCR, ((pcr_input, InputRole.TEMPLATE), (rp1, InputRole.STRUCTURAL),
                               (indexed_primer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=binding, source=downstream)
    graph.annotate(DetailView("emulsion_pcr", "INFERRED — reciprocal RPI1 contact",
                              reciprocal.statement, state=reciprocal))
    aqueous = recover("recover_epcr", amplified, "Break the emulsion and recover aqueous DNA",
                      "Micellula emulsion workup")
    recovered = recover("precipitate_cdna", aqueous, "Recover DNA by ethanol precipitation",
                        "Ethanol precipitation and water resuspension")
    others = graph.input("other_indexed_libraries", "Other indexed libraries reported in the sequencing pool",
                         MaterialKind.LIBRARY)
    pool = graph.product("pooled_dna", "Reported pool of indexed CapZyme DNA libraries",
                         MaterialKind.LIBRARY, state=recovered.state, inferred=True)
    graph.react("pool_libraries", "Pool indexed libraries", StepKind.POOL,
                ((recovered, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (pool,),
                changes_molecule=False, source=downstream)
    platform = graph.input("nextseq", "Illumina NextSeq high-output mode",
                           MaterialKind.CONDITION, source=downstream)
    loaded = graph.product("library_pool", "Reported pool submitted for high-output NextSeq sequencing",
                           MaterialKind.LIBRARY, state=pool.state, inferred=True)
    graph.react("submit_pool", "Submit the indexed pool using the custom s1115 read primer",
                StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=downstream)
    graph.declare_reviewed_scope((platform.id, "submit_pool"), downstream)
    graph.sequence(loaded, SequencingPlan(
        library=product, primers=(S1115,),
        acquired_roles=("Read 1",),
        read_uses={"Read 1": "extract_then_include"},
        limitation="The conditional s1115 contact places treatment barcode at bases 1–4, molecular tag at 5–15, and RNA start at base 16. Total cycles and separate index acquisition remain open.",
    ))
    graph.declare_reviewed_scope(("processed_rna", "i107", "rna_ligase", "attach_i107"),
                                 graph.authority + "; " + TABLE_S1)
    graph.declare_reviewed_scope(("other_treatment_rna", "pool_rna", "s128a", "rt_preincubation", "prepare_rt", "rt_enzyme",
                                 "reverse_transcribe", "rnase_h", "remove_rna", "cdna_diluent", "dilute_cdna",
                                 "allocate_epcr", "rp1",
                                 "index_pcr_primer", "epcr_polymerase", "emulsion_pcr",
                                 "other_indexed_libraries", "pool_libraries", "library_pool"),
                                 downstream + "; " + TABLE_S1)
    graph.add_source_item(SourceItem(
        "remaining_library", "Defining study library sequence and precursor",
        "Table S1 supplies i107, s128A, RP1, RPI1 and s1115. Native s128A and PCR "
        "occupancy, the exact Micellula revision and sample-index assignment remain open.",
    ))
    graph.cover_source_item(SourceCoverage("remaining_library", "modelled", "emulsion_pcr", reason=(
        "Reviewed 2026-12-20: Table S1 orders, STAR Methods (cDNA amplification, sequencing) and "
        "the bench protocol supplement (NIHMS952835 supplement 2, section 5) agree on ePCR with RP1 "
        "and an RPI index primer. The Micellula kit (Chimerx 3600-02) only forms and breaks the "
        "emulsion and purifies DNA; it contributes no sequence, so no exact revision is needed "
        "(user rule 2026-12-20). The s128A and RP1/RPI1 contacts are drawn as labelled "
        "inferences; RPI1 is the printed example and per-sample index assignment stays open.")))
    return graph


def render_page():
    graph = protocol_graph()
    start = graph.materials["processed_rna"]
    route = Workflow(MolecularState("Processed RNA with a ligation-competent 5′ monophosphate",
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ("adapted_rna", "Join i107 to the processed RNA 5′ end",
         "The inline treatment barcode and molecular tag now precede the original RNA start."),
        ("rnase_treated_cdna", "Copy the tagged end into first-strand DNA",
         "The selected copy retains both identifiers and the RNA-start boundary. The s128A "
         "RNA binding site remains open. RNA is digested after copying."),
        ("library_pool", "Recover the amplified library for NextSeq",
         "The inferred duplex carries both inline identifiers and a separate index-primer end."),
    ):
        output = graph.materials[key]
        state = output.state
        if isinstance(state, Construct):
            unknown = tuple(s.name + "'" for s in state if s.is_role_token())
            state = Scene.duplex(state.segments, label=state.name, unpaired=unknown)
        route.react(title, state.rows(), name=title, note=caption)
    return "".join([
        head("CapZyme-Seq"), '<main class="wrap"' + (' data-protocol-complete="true"' if graph.publishable else '') + '><h1>CapZyme-Seq</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>',
        '<p>The molecular view follows the reported i107 reference library. The '
        'endogenous small-RNA archive is an independent analytical comparison.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec("Read 1", "unassigned",
                      "Bases 1–4 treatment barcode; 5–15 molecular tag; base 16 RNA 5′ start.",
                      "extract_then_include"),
        ), note="The custom s1115 read places the treatment label and molecular tag before "
                "the first base of the transcript. The treatment label links the read to "
                "the processing reaction used to distinguish 5′ end classes. NextSeq "
                "cycles and separate index acquisition remain open."),
        '<h2>From the processed RNA end to the indexed cDNA library</h2>',
        workflow_panel(route),
        '<details><summary>Full selected RNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library_pool")),
        '</details>',
        '<details><summary>Endogenous small-RNA archive</summary>',
        '<p>Replicate 1 (SRR6410526) is a single-end NextSeq 550 run. Its populated '
        'field averages 79.74 bases with a standard deviation of 0.48. The other archive '
        'field is empty. This record supplies no cycle count for the illustrated i107 '
        'reference or a separate index acquisition.</p>',
        '</details>',
        '<details><summary>Custom sequencing and reciprocal PCR primer contacts</summary>',
        diagram(graph.sequencing["library_pool"].library, (S1115,),
                caption="INFERRED — s1115 contact across the RP1 and i107 reference end"),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        "</main>",
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    check = Check()
    check("i107 ordering from the original Table S1",
          "".join(segment.top for segment in i107()),
          "GUUCAGAGUUCUACAGUCCGACGAUCAGUC" + "N" * 11)
    check("Preview renders the covalent junction",
          "Join i107 to the processed RNA 5′ end" in render_page(), True)
    graph = protocol_graph()
    material = graph.sequencing["library_pool"].library
    spans = feature_spans(material, (S1115,), {"Read 1": 15})
    check("The retained amplicon gives the two inline identifiers the reported positions",
          sorted((span.feature.role, span.cycle_start, span.cycle_end) for span in spans),
          [("inline_barcode", 1, 4), ("umi", 5, 15)])
    workbook = sources_root() / Path(__file__).resolve().parents[1].name / "NIHMS952835-supplement-3.xlsx.txt"
    if have(check, Source(workbook, "https://doi.org/10.1016/j.molcel.2018.03.014")):
        orders = dict(tuple(line.split("\t", 2)[:2])
                      for line in workbook.read_text().splitlines() if "\t" in line)
        check("All five analytical library oligos match the original Table S1",
              ("".join(part.top for part in i107()), S128A, S1115.seq,
               graph.materials["rp1"].state.top(), graph.materials["index_pcr_primer"].state.top()),
              tuple(orders[name] for name in ("i107", "s128A", "s1115", "RP1", "RPI1")))
    check("Reviewed i107 reference route is publishable", graph.publication_problems(), [])
    check("Finished page carries the completion marker",
          'data-protocol-complete="true"' in render_page(), True)
    check.report()
