"""Private reference drawing for the in vitro CapZyme-Seq i107 ligation."""
from pathlib import Path
from dataclasses import replace
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, workflow_from_protocol_graph, workflow_panel
from illumina import P5, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
from page import head, info
from seqprimers import SeqPrimer, diagram, locate, read_spec, read_spec_table

PAGE_FILE = "capzyme-seq.html"
COMPANION_TABLE = "Published STAR Protocols 1, 100002, Key Resources Table"
S1115 = SeqPrimer("Read 1", "s1115", "CTACAC" + TRUSEQ_SMALL_RNA_RA5, COMPANION_TABLE)


def i107():
    return [
        Segment("i107 fixed RNA arm", "GUUCAGAGUUCUACAGUCCGACGAUC", "r1", inferred=True),
        Segment("treatment barcode", "AGUC", "cbc", inferred=True,
                feature=feature("capzyme.treatment", "sample_index", "whitelist",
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
    adapter = graph.input("i107", "INFERRED study i107 order from the published companion", MaterialKind.ADAPTER,
                          state=donor, inferred=True, source=COMPANION_TABLE)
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
    rt_primer = graph.input("s128a", "Defining study s128A; occupied site unassigned", MaterialKind.OLIGO)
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
        Segment("s128A region, order open", "[s128A]", placeholder=True, inferred=True),
        *copied_regions,
    ], label="INFERRED — representative first-strand cDNA reaching i107")
    first_strand_view = Scene()
    first_strand_view.strand("original RNA", prepared_rna.state.strands["product"].segs,
                            label="Retained i107-ligated RNA template")
    first_strand_view.strand("i107 cDNA", cdna_view.strands["i107 cDNA"].segs,
                            label=cdna_view.strands["i107 cDNA"].label)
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
    rp1 = graph.input("rp1", "RP1 common PCR primer from the companion reagent table",
                      MaterialKind.OLIGO,
                      state=Construct([Segment("RP1", P5 + TRUSEQ_SMALL_RNA_RA5[:-5], inferred=True)]),
                      source=COMPANION_TABLE)
    indexed_primer = graph.input("index_pcr_primer", "Illumina indexed PCR primer; study member open",
                                  MaterialKind.OLIGO)
    polymerase = graph.input("epcr_polymerase", "Phusion HF for Micellula emulsion PCR",
                             MaterialKind.CATALYST)
    amplified = graph.product("amplified_cdna", "Emulsion PCR products with conditional i107 read end",
                              MaterialKind.MOLECULAR, state=sequencing_reference(), inferred=True)
    graph.react("emulsion_pcr", "Amplify the selected cDNA with Illumina index primers",
                StepKind.PCR, ((pcr_input, InputRole.TEMPLATE), (rp1, InputRole.STRUCTURAL),
                               (indexed_primer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=StrandPCRGeometry(
                    pcr_input.state,
                    (PCRStrandContact("i107 cDNA", rp1.id, rp1.state, len(TRUSEQ_SMALL_RNA_RA5[:-5])),),
                    "The companion RP1 3′ arm can pair to the copied i107 interval on the "
                    "retained representative cDNA. Native occupancy, the s128A contact and "
                    "the opposite index-primer assignment remain open.",
                ),
                source=downstream)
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
        library=sequencing_reference(), primers=(S1115,),
        acquired_roles=("Read 1",),
        read_uses={"Read 1": "extract_then_include"},
        limitation="The conditional s1115 contact places treatment barcode at bases 1–4, molecular tag at 5–15, and RNA start at base 16. Total cycles and separate index acquisition remain open.",
    ))
    graph.declare_reviewed_scope(("processed_rna", "i107", "rna_ligase", "attach_i107"),
                                 graph.authority + "; " + COMPANION_TABLE)
    graph.declare_reviewed_scope(("other_treatment_rna", "pool_rna", "s128a", "rt_preincubation", "prepare_rt", "rt_enzyme",
                                 "reverse_transcribe", "rnase_h", "remove_rna", "cdna_diluent", "dilute_cdna",
                                 "allocate_epcr", "rp1",
                                 "index_pcr_primer", "epcr_polymerase", "emulsion_pcr",
                                 "other_indexed_libraries", "pool_libraries", "library_pool"),
                                 downstream + "; " + COMPANION_TABLE)
    graph.add_source_item(SourceItem(
        "remaining_library", "Defining study library sequence and precursor",
        "Original Table S1, occupied s128A/PCR contacts, Micellula revision and full index assignment remain open.",
    ))
    return graph


def sequencing_reference():
    """The sequenced end of the conditional RP1/i107 amplified product."""
    arm, barcode, tag = i107()
    rp1 = P5 + TRUSEQ_SMALL_RNA_RA5[:-5]
    read_dna = Construct([
        Segment("RP1", rp1, inferred=True),
        Segment("Copied remainder of i107 fixed arm", arm.top[-5:].replace("U", "T"),
                inferred=True),
        Segment(barcode.name, barcode.top.replace("U", "T"), feature=barcode.feature,
                inferred=True),
        Segment(tag.name, tag.top, placeholder=True, feature=tag.feature, inferred=True),
        Segment("Transcript-derived DNA region", "X" * 8, placeholder=True),
    ], name="Conditional amplified i107 end")
    site = locate(read_dna, S1115)
    if site is None or site.free5 or not site.reads.startswith(barcode.top.replace("U", "T")):
        raise ValueError("s1115 must pair in full immediately before the i107 treatment barcode")
    return read_dna


def render_page():
    graph = protocol_graph()
    return "".join([
        head("CapZyme-Seq"), '<main class="wrap"><h1>CapZyme-Seq</h1>',
        '<p><a href="01_pending_review.html">Research notes</a></p>',
        info("Private preview from i107 ligation on representative monophosphorylated RNA to NextSeq acquisition. "
             "The treatment assignment comes from the 2018 study and the oligo ordering "
             "from its companion protocol's Key Resources Table."),
        workflow_panel(workflow_from_protocol_graph(graph, "library_pool")),
        diagram(sequencing_reference(), (S1115,),
                caption="INFERRED — s1115 contact across the RP1 and i107 reference end"),
        read_spec_table((
            read_spec("Read 1", None,
                      "Bases 1–4 treatment barcode; 5–15 molecular tag; base 16 RNA 5′ start.",
                      "extract_then_include"),
        ), note="The 2018 associated manuscript reports high-output Illumina NextSeq sequencing "
                "with custom primer s1115. The reference leaves the total cycles and index acquisition open."),
        "</main>",
    ])


def selftest():
    from checks import Check

    check = Check()
    check("i107 ordering from the companion Key Resources Table",
          "".join(segment.top for segment in i107()),
          "GUUCAGAGUUCUACAGUCCGACGAUCAGUC" + "N" * 11)
    check("Preview renders the covalent junction",
          "i107 covalently joined to the RNA" in render_page(), True)
    check.report()
