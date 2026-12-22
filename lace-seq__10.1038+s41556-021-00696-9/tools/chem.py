"""Low-input LACE-seq model from first-strand cDNA to the indexed library."""
from copy import deepcopy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, panel, protocol_graph_panels, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P5, P7, TRUSEQ_READ1
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from page import head, info
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal
import seqprimers as sp
from protocol_model import role

PAGE_FILE = "lace-seq.html"
SOURCE = "Su et al., directly cited Protocol Exchange v1, doi:10.21203/rs.3.pex-1499/v1, Oligos and low-input steps 24–55"
PUBLISHED_METHODS = ("Su et al., Nature Cell Biology 23, 664–675 (2021), Methods, "
                     "doi:10.1038/s41556-021-00696-9")
T7_RT_PREFIX = "GATCACTAATACGACTCACTATAGGG"
T7_RT_BODY = T7_RT_PREFIX + TRUSEQ_READ1
LINKER_CONTACT = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
DDX4_SAMPLE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4094532"
DDX4_DEPOSIT = DepositedReadLayout(
    'SRR10173387', (('Read 1', 58),),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX6895031&rettype=full&retmode=xml',
)


def cdna_scene(label):
    sc = Scene()
    sc.strand("cdna", [Segment("T7-RT primer-derived DNA", T7_RT_BODY),
                       Segment("Copied randomized linker bases", "NNNN", placeholder=True),
                       role("mouse RNA-derived cDNA")], label=label, mod5="Biotin")
    return sc


def protocol_graph():
    graph = ProtocolGraph("LACE-seq: low-input cDNA and transcript handoffs", authority=SOURCE,
                          representation="published_instance")
    on_bead_rt = PUBLISHED_METHODS + ", Reverse transcription on beads and Figure 1a"
    rna_region = Segment("RNA from a selected crosslink-proximal stop to the linker", "X" * 24,
                         placeholder=True)
    variable = Segment("Four randomized linker bases", "NNNN", placeholder=True)
    linker = Segment("Printed linker interval complementary to the T7-RT primer", LINKER_CONTACT)
    priming_site = Segment("Linker-binding segment of the T7-RT primer", TRUSEQ_READ1)
    t7_tail = Segment("Upstream T7-RT primer handle", T7_RT_PREFIX)
    bound_rna = Scene()
    bound_rna.strand("ligated RNA", (rna_region, variable, linker), mod3="ddC",
                     label="Linker-bearing RNA on the original Protein A/G beads")
    rna = graph.input("linked_ip_rna", "Purified linker-ligated RNA on the immunoprecipitation beads",
                      MaterialKind.MOLECULAR, state=bound_rna, primary=True, source=on_bead_rt)
    primer_view = Scene()
    primer_view.strand("T7-RT primer", (t7_tail, priming_site), mod5="Biotin")
    primer = graph.input("on_bead_t7_rt_primer", "Printed 5′-biotin T7-RT primer",
                         MaterialKind.OLIGO, state=primer_view, source=on_bead_rt)
    enzyme = graph.input("on_bead_superscript", "Source SuperScript II reaction mixture",
                         MaterialKind.CATALYST, source=on_bead_rt)
    copy = deepcopy(bound_rna)
    copy.anneal("cdna", (t7_tail, priming_site, *complement_segments((rna_region, variable))),
                to="ligated RNA", pair=(priming_site.name, linker.name), mod5="Biotin",
                label="INFERRED — selected cDNA stopped near the crosslink")
    original = graph.product("ip_template", "First-strand preparation on the original Protein A/G beads",
                             MaterialKind.MOLECULAR, state=copy, inferred=True)
    graph.react("copy_ip_rna", "INFERRED — copy from the attached linker to a crosslink-proximal stop",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (enzyme, InputRole.CATALYST)), (original,), source=on_bead_rt)
    graph.declare_reviewed_scope((rna.id, primer.id, enzyme.id, "copy_ip_rna"), on_bead_rt)
    exo = graph.input("exonuclease_i", "Exonuclease I for the post-RT mixture",
                      MaterialKind.CATALYST, source=PUBLISHED_METHODS)
    exo_state = deepcopy(original.state)
    exo_state.strand("reaction companions", [role("digested DNA and possible unconsumed T7-RT primer")])
    exo_treated = graph.product("exo_i_treated", "Retained on-bead RT material after Exonuclease I",
                                MaterialKind.MOLECULAR, state=exo_state)
    graph.react("digest_unpaired_dna", "Treat the on-bead RT mixture with Exonuclease I",
                StepKind.DIGESTION, ((original, InputRole.TEMPLATE), (exo, InputRole.CATALYST)),
                (exo_treated,), source=PUBLISHED_METHODS)
    nuclease = graph.input("rnase_h", "RNase H", MaterialKind.CATALYST)
    released = graph.product("released_cdna", "RNase H-treated cDNA in the bead reaction mixture",
                             MaterialKind.MOLECULAR, state=cdna_scene("First strand released from RNA"))
    graph.react("release_cdna", "Release first-strand cDNA by degrading the RNA in the RNA–DNA duplex",
                StepKind.DIGESTION, ((exo_treated, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)), (released,))
    moved = graph.product("moved_supernatant", "Transferred cDNA-containing supernatant", MaterialKind.MOLECULAR,
                          state=released.state)
    ip_remainder = graph.product("original_beads", "Separated Protein A/G beads and residual material",
                                 MaterialKind.MOLECULAR)
    graph.react("transfer", "Magnetically separate the original beads and transfer the supernatant",
                StepKind.CLEANUP, ((released, InputRole.TEMPLATE),), (moved, ip_remainder))
    graph.mark_terminal(Terminal(ip_remainder.id, Disposition.UNRESOLVED,
                                 "Outside the transferred fraction; exact partition is unquantified."))

    beads = graph.input("streptavidin", "Streptavidin beads", MaterialKind.SELECTION)
    captured = graph.product("captured_cdna", "Biotinylated first-strand cDNA retained on streptavidin beads",
                             MaterialKind.MOLECULAR, state=cdna_scene("Streptavidin-retained cDNA"))
    flowthrough = graph.product("capture_supernatant", "Streptavidin capture supernatant", MaterialKind.WASTE)
    graph.react("capture_cdna", "Recover biotinylated cDNA on the second bead type",
                StepKind.AFFINITY_CAPTURE,
                ((moved, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (captured, flowthrough))
    graph.discard(flowthrough, "The cited procedure discards this supernatant.")

    wash = graph.input("wash_buffer", "Source streptavidin-bead wash solutions", MaterialKind.CONDITION)
    retained = graph.product("tailing_input", "Washed bead-bound cDNA for 3′ tailing and pre-PCR",
                             MaterialKind.MOLECULAR, state=captured.state)
    remainder = graph.product("wash_remainder", "Physically separated wash fractions", MaterialKind.WASTE)
    graph.react("wash", "Wash the captured cDNA and retain it on the beads", StepKind.CLEANUP,
                ((captured, InputRole.TEMPLATE), (wash, InputRole.CONDITION)), (retained, remainder))
    graph.discard(remainder, "Outside the retained bead preparation.")
    td_t = graph.input("terminal_transferase", "Terminal transferase", MaterialKind.CATALYST)
    d_atp = graph.input("tailing_datp", "dATP for 3′ tailing", MaterialKind.MOLECULAR)
    first_strand = retained.state.strands["cdna"].segs
    sc = Scene()
    sc.strand("tailed cdna", (*first_strand,
                            role("3′ poly(dA) tail; length varies")),
              label="Selected tailed cDNA still on streptavidin", mod5="Biotin")
    tailed = graph.product("tailed_cdna", "Tailed cDNA and co-present bead preparation",
                           MaterialKind.MOLECULAR, state=sc)
    graph.react("tail", "Add a 3′ poly(dA) tail to first-strand cDNA", StepKind.TAILING,
                ((retained, InputRole.TEMPLATE), (td_t, InputRole.CATALYST),
                 (d_atp, InputRole.NUCLEOTIDES)), (tailed,))
    second_primer = Construct((Segment("Second-strand P7 handle", P7),
                               Segment("Poly(dT)", "T" * 20),
                               Segment("VN anchor", "VN", placeholder=True)),
                              name="Source second-strand primer")
    a_primer = Construct((Segment("Primer A", "GATCACTAATACGACTCACTATAGG"),),
                         name="Source Primer A")
    second = graph.input("second_primer", second_primer.name, MaterialKind.OLIGO,
                         state=second_primer)
    primer_a = graph.input("primer_a", a_primer.name, MaterialKind.OLIGO, state=a_primer)
    polymerase = graph.input("pre_pcr_mix", "KAPA HiFi HotStart ReadyMix", MaterialKind.CATALYST)
    copied = [Segment(part.name, part.top, placeholder=part.placeholder, inferred=True)
              for part in complement_segments(first_strand)]
    completion = Construct((*second_primer, *copied), name="Conditional second-strand copy")
    a_copy = PrimerExtension(
        completion, a_primer, len(a_primer.top()),
        "Primer A pairs to the copied T7-RT prefix if the second strand extends through it.")
    copied_prefix = a_copy.product().top()
    expected_prefix = T7_RT_PREFIX + TRUSEQ_READ1
    if not copied_prefix.startswith(expected_prefix):
        raise ValueError("Primer A extension must retain the complete T7 prefix and copied handle")
    distal_p7 = revcomp(P7)
    if not copied_prefix.endswith(distal_p7):
        raise ValueError("The complete pre-PCR copy must end with the copied P7 handle")
    coding_region = [Segment("Reconstructed T7 region", T7_RT_PREFIX, inferred=True),
                     Segment("Copied source handle", TRUSEQ_READ1, inferred=True),
                     Segment("Copied randomized linker bases", "NNNN", placeholder=True, inferred=True),
                     role("Mouse cDNA and distal copy region"),
                     Segment("Copied distal P7 interval", distal_p7, inferred=True)]
    selected_duplex = Scene.duplex(
        coding_region, label="Selected promoter-complete pre-PCR duplex",
        unpaired=("Mouse cDNA and distal copy region'",))
    mixed_products = deepcopy(selected_duplex)
    mixed_products.strand("Primer A-contact daughter", completion.segments,
                          label="INFERRED — second-strand class exposing the Primer A site")
    amplified = graph.product("pre_pcr_product", "Pre-PCR products in the bead preparation",
                              MaterialKind.MOLECULAR, state=mixed_products, inferred=True)
    graph.react("pre_pcr", "Amplify with the second-strand primer and Primer A", StepKind.PCR,
                ((tailed, InputRole.TEMPLATE), (second, InputRole.STRUCTURAL),
                 (primer_a, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    tailed.state, reason="The source second-strand oligo has a poly(dT) tract "
                    "followed by a 3′ VN anchor. The variable dA tail supports the poly(dT) contact, "
                    "while the particular VN member and its template register remain unknown. "
                    "Primer A's complementary T7 site first occurs on the second-strand copy."),
                source="Published LACE-seq Methods, pre-amplification and Supplementary oligo table")
    graph.annotate(DetailView("pre_pcr", "INFERRED — Primer A on the copied T7 prefix",
                             a_copy.statement, state=a_copy.rows()))
    supernatant = graph.product("pre_pcr_supernatant", "Soluble pre-PCR products moved to a fresh tube",
                                MaterialKind.MOLECULAR, state=selected_duplex, inferred=True)
    bead_residue = graph.product("pre_pcr_bead_residue",
                                 "Original streptavidin beads with possible retained RNA and cDNA",
                                 MaterialKind.MOLECULAR)
    pre_pcr_source = "LACE-seq linked Protocol Exchange v1, steps 32–34"
    graph.react("remove_streptavidin", "Recover the pre-PCR liquid above the immobilized streptavidin beads",
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (supernatant, bead_residue),
                changes_molecule=False, source=pre_pcr_source)
    graph.mark_terminal(Terminal(bead_residue.id, Disposition.UNRESOLVED,
                                 "Pre-PCR liquid is transferred; the later fate of the original beads is unstated."))

    def bead_cleanup(key, label, material, bead_label, product_label):
        beads = graph.input(key + "_beads", bead_label, MaterialKind.SELECTION)
        recovered = graph.product(key + "_eluate", product_label, MaterialKind.MOLECULAR,
                                  state=material.state, inferred=material.inferred)
        waste = graph.product(key + "_waste", "Discarded beads, supernatant and wash fractions",
                              MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (recovered, waste),
                    changes_molecule=False)
        graph.discard(waste, "Pre-elution liquid and wash fractions are discarded. The final water eluate is transferred away from the beads.")
        return recovered

    ivt_template = bead_cleanup("pre_ivt_cleanup", "Clean soluble pre-PCR DNA and recover the water eluate",
                                supernatant, "AMPure XP, 1.8:1",
                                "Pre-PCR DNA eluate for in vitro transcription")
    t7 = graph.input("t7_polymerase", "T7 RNA polymerase", MaterialKind.CATALYST)
    ntp = graph.input("ivt_ntp", "Source IVT NTP mix", MaterialKind.MOLECULAR)
    template_region = Construct(ivt_template.state.strands["top"].segs)
    handle = next(part for part in template_region if part.name == "Copied source handle")
    transcript_region = [Segment("Copied source handle", handle.top.replace("T", "U"), inferred=True),
                         Segment("Copied randomized linker bases", "NNNN", placeholder=True, inferred=True),
                         role("Copy of mouse cDNA insert and downstream region"),
                         Segment("Copied distal P7 interval", distal_p7.replace("T", "U"), inferred=True)]
    transcript = Scene()
    transcript.strand("rna", transcript_region, label="Selected RNA interval; endpoints unassigned")
    ivt_scene = deepcopy(ivt_template.state)
    ivt_scene.strand("rna", transcript_region,
                     label="Independent released RNA from the selected DNA template")
    ivt = graph.product("ivt_mixture", "T7 transcript products with residual DNA template",
                        MaterialKind.MOLECULAR, state=ivt_scene, inferred=True)
    graph.react("transcribe", "INFERRED — T7 copies a selected promoter-complete pre-PCR DNA product",
                StepKind.TRANSCRIPTION, ((ivt_template, InputRole.TEMPLATE),
                                         (t7, InputRole.CATALYST), (ntp, InputRole.NUCLEOTIDES)), (ivt,))
    dnase = graph.input("turbo_dnase", "TURBO DNase I mix", MaterialKind.CATALYST)
    transcript.strand("DNase products", [role("Template DNA digestion products; residual DNA unassigned")],
                      label="Independent possible DNA carryover")
    digest = graph.product("dnase_mixture", "Transcripts after digestion of DNA template",
                           MaterialKind.MOLECULAR, state=transcript, inferred=True)
    graph.react("digest_ivt_dna", "Degrade DNA template after transcription", StepKind.DIGESTION,
                ((ivt, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (digest,))
    cleaned = bead_cleanup("ivt_cleanup", "Clean IVT RNA and recover the water eluate", digest,
                           "Agencourt RNA Clean beads, 2.2:1",
                           "Purified IVT RNA")
    rt_input = graph.product("rt_input", "Purified IVT RNA retained for final reverse transcription",
                             MaterialKind.MOLECULAR, state=cleaned.state, inferred=True)
    qc = graph.product("ivt_qubit", "1 µL RNA aliquot for Qubit RNA HS",
                       MaterialKind.QC, state=cleaned.state, inferred=True)
    graph.react("allocate_ivt_qc", "Withdraw 1 µL of IVT RNA before the next RT",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (rt_input, qc),
                changes_molecule=False,
                source="Protocol Exchange LACE-seq v1, low-input steps 44–46")
    rna_assay = graph.input("qubit_rna_hs", "Qubit RNA HS assay, Q32852", MaterialKind.CONDITION)
    measured_rna = graph.product("ivt_rna_measured", "Measured IVT RNA concentration", MaterialKind.QC)
    assayed_rna = graph.product("ivt_rna_assayed", "Assayed RNA aliquot", MaterialKind.QC,
                                state=qc.state, inferred=True)
    graph.react("measure_ivt_rna", "Quantify the separate IVT RNA aliquot", StepKind.GENERIC,
                ((qc, InputRole.TEMPLATE), (rna_assay, InputRole.CONDITION)), (measured_rna, assayed_rna),
                changes_molecule=False)
    graph.mark_terminal(Terminal(measured_rna.id, Disposition.QC, "Analytical material outside the final RT."))
    graph.mark_terminal(Terminal(assayed_rna.id, Disposition.QC, "Physical RNA assay aliquot."))
    p7 = Construct((Segment("Source P7 primer", P7),), name="Source P7 primer")
    rt_primer = graph.input("final_rt_p7", p7.name, MaterialKind.OLIGO, state=p7)
    final_rt_source = 'Cited LACE-seq Protocol Exchange v1, low-input steps 46–48'
    priming_temperature = graph.input("final_rt_priming_temperature", "Reported heat and cooling before RT",
                                      MaterialKind.CONDITION, source=final_rt_source)
    primed_view = deepcopy(rt_input.state)
    primed_view.anneal("P7 primer", p7.segments, to="rna",
                       pair=("Source P7 primer", "Copied distal P7 interval"),
                       label="INFERRED — P7 on the retained reference IVT RNA")
    primed = graph.product("final_rt_primed", "Purified IVT RNA primed for final reverse transcription",
                           MaterialKind.MOLECULAR, state=primed_view, inferred=True)
    carried_p7 = graph.product("final_rt_carried_p7", "Same P7 contribution carried in the annealed preparation",
                               MaterialKind.OLIGO, state=p7)
    graph.react("prime_final_rt", "Anneal P7 to the recovered IVT RNA after heating and cooling",
                StepKind.HYBRIDIZATION, ((rt_input, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                                         (priming_temperature, InputRole.CONDITION)),
                (primed, carried_p7), source=final_rt_source)
    rt_mix = graph.input("final_rt_mix", "SuperScript II in the added final RT mixture",
                        MaterialKind.CATALYST, source=final_rt_source)
    rt_nucleotides = graph.input("final_rt_dntps", "dNTPs in the added final RT mixture",
                                 MaterialKind.MOLECULAR, source=final_rt_source)
    rt_buffer = graph.input("final_rt_buffer", "First-strand buffer, DTT and RNase inhibitor in the RT mixture",
                            MaterialKind.CONDITION, source=final_rt_source)
    graph.declare_reviewed_scope(("prime_final_rt", priming_temperature.id, rt_nucleotides.id, rt_buffer.id),
                                 final_rt_source)
    rna_as_dna = Construct((
        Segment("Read 1 interval in DNA notation", handle.top, inferred=True),
        role("RNA-derived insert and unassigned flanking regions", inferred=True),
        Segment("Distal P7 interval in DNA notation", distal_p7, inferred=True),
    ), name="Conditional IVT RNA through the distal P7 region")
    final_rt_copy = PrimerExtension(
        rna_as_dna, p7, len(P7),
        "If transcription traverses the distal P7 region, the retained RNA can be "
        "copied from this primer through the original Read 1 handle.",
    )
    final_cdna_view = Scene()
    final_cdna_view.strand("final cDNA", list(final_rt_copy.product()),
                           label="INFERRED — P7-primed complete cDNA reference")
    final_cdna_view.strand("retained RNA", transcript_region,
                           label="Independent IVT RNA template; native occupancy open")
    final_cdna = graph.product("final_cdna", "P7-primed cDNA in the final RT mixture",
                               MaterialKind.MOLECULAR, state=final_cdna_view, inferred=True)
    graph.react("final_rt", "Reverse-transcribe the P7-primed IVT RNA",
                StepKind.REVERSE_TRANSCRIPTION, ((primed, InputRole.TEMPLATE), (carried_p7, InputRole.STRUCTURAL),
                                                (rt_mix, InputRole.CATALYST),
                                                (rt_nucleotides, InputRole.NUCLEOTIDES),
                                                (rt_buffer, InputRole.CONDITION)),
                (final_cdna,), source=final_rt_source)

    indexed = Construct((
        Segment("P5 arm", P5),
        Segment("Source five-base index", "NNNNN", placeholder=True,
                feature=feature("lace_index", "sample_index", "unknown")),
        Segment("Source primer foot", TRUSEQ_READ1),
    ), name="Source P5 index primer")
    p5_primer = graph.input("library_p5", indexed.name, MaterialKind.OLIGO, state=indexed)
    p7_primer = graph.input("library_p7", "Additional source P7 PCR primer", MaterialKind.OLIGO,
                            state=p7)
    pfx = graph.input("library_pfx", "Source Pfx PCR mixture", MaterialKind.CATALYST)
    indexed_copy = PrimerExtension(
        final_rt_copy.product(), indexed, len(TRUSEQ_READ1),
        "The indexed P5 primer copies the illustrated cDNA if its complete contact is present.",
    )
    indexed_daughter = indexed_copy.product()
    p7_copy = PrimerExtension(indexed_daughter, p7, len(P7),
                              "P7 can contact the complementary interval after the P5-primed copy.")
    p7_daughter = p7_copy.product()
    indexed_product = Scene()
    indexed_product.strand("indexed daughter", list(indexed_daughter),
                           label="INFERRED — P5-indexed daughter from the illustrated contact")
    indexed_product.anneal("P7 daughter", list(p7_daughter), to="indexed daughter",
                           pair=(p7_daughter.segments[0].name, indexed_daughter.segments[-1].name),
                           label="INFERRED — P7-primed copy of the indexed daughter",
                           unpaired=tuple(part.name for part in p7_daughter if part.is_role_token()))
    final_pcr = graph.product("final_pcr_product", "Indexed PCR reaction products",
                              MaterialKind.MOLECULAR, state=indexed_product, inferred=True)
    cycle_source = 'Cited LACE-seq Protocol Exchange v1, low-input step 50'
    program = graph.input(
        "library_pcr_program",
        "94 °C for 3 min; 8–12 cycles of 94 °C for 15 s, 62 °C for 30 s and 72 °C for 30 s; 72 °C for 10 min",
        MaterialKind.CONDITION, source=cycle_source)
    graph.declare_reviewed_scope((program.id,), cycle_source)
    graph.react("library_pcr", "Amplify with P7 and the P5 index primer", StepKind.PCR,
                ((final_cdna, InputRole.TEMPLATE), (p7_primer, InputRole.STRUCTURAL),
                 (p5_primer, InputRole.STRUCTURAL), (pfx, InputRole.CATALYST),
                 (program, InputRole.CONDITION)), (final_pcr,), source=cycle_source, geometry=StrandPCRGeometry(
                    final_cdna.state, (PCRStrandContact(
                        "final cDNA", p5_primer.id, indexed, len(TRUSEQ_READ1),
                    ),),
                    "The indexed P5 primer contacts the conditional complete final-RT copy. "
                    "The P7 primer contacts its P5-primed daughter in a following cycle. "
                    "Native template occupancy remains open.",
                ))
    gel = graph.input("size_selection_gel", "Source agarose gel for 130–300 bp recovery",
                      MaterialKind.SELECTION)
    gel_slice = graph.product("library_gel_slice", "130–300 bp DNA in the excised gel",
                              MaterialKind.MOLECULAR, state=final_pcr.state, inferred=True)
    gel_remainder = graph.product("remaining_gel", "Gel outside the excised interval",
                                  MaterialKind.WASTE)
    graph.react("select_gel_slice", "Excise the 130–300 bp DNA from the gel",
                StepKind.SELECTION, ((final_pcr, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (gel_slice, gel_remainder), changes_molecule=False)
    graph.discard(gel_remainder, "Outside the transferred gel slice.")
    gel_source = "Cited LACE-seq Protocol Exchange v1, low-input step 53 and reagent 20"
    gel_kit = graph.input("gel_extraction_kit", "Qiagen MinElute Gel Extraction Kit (28604)",
                          MaterialKind.SELECTION, source=gel_source)
    elution = graph.input("gel_elution_buffer", "Elution buffer for the 16 µL library eluate",
                          MaterialKind.CONDITION, source=gel_source)
    library = graph.product("gel_extracted_library", "Library DNA recovered from the gel slice",
                            MaterialKind.LIBRARY, state=gel_slice.state, inferred=True)
    graph.react("extract_library", "Recover the excised DNA in 16 µL of elution buffer",
                StepKind.EXTRACTION, ((gel_slice, InputRole.TEMPLATE), (gel_kit, InputRole.SELECTION),
                                      (elution, InputRole.CONDITION)), (library,), source=gel_source)
    graph.declare_reviewed_scope((elution.id,), gel_source)
    loading = graph.product("sequencing_stock", "Retained sequencing library",
                            MaterialKind.LIBRARY, state=library.state, inferred=True)
    library_qc = graph.product("library_qc", "Qubit dsDNA HS analytical sample", MaterialKind.QC)
    graph.react("sample_final_qc", "Sample the recovered library for Qubit dsDNA HS",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (loading, library_qc),
                changes_molecule=False,
                source="Protocol Exchange LACE-seq v1, low-input steps 53–55, "
                       "QC withdrawal inferred with volume unassigned")
    dna_assay = graph.input("qubit_dsdna_hs", "Qubit dsDNA HS assay, Q32851", MaterialKind.CONDITION)
    qc_source = "Protocol Exchange LACE-seq v1, low-input step 54"
    measured_dna = graph.product("library_dna_measured", "Assayed library DNA aliquot", MaterialKind.QC)
    concentration = graph.product("library_dna_concentration", "Qubit library DNA measurement",
                                  MaterialKind.CONDITION)
    graph.react("measure_library_dna", "Quantify the separate library DNA aliquot", StepKind.GENERIC,
                ((library_qc, InputRole.TEMPLATE), (dna_assay, InputRole.CONDITION)),
                (measured_dna, concentration), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured_dna.id, Disposition.QC, "Analytical material outside sequencing stock."))
    acquisition_source = PUBLISHED_METHODS + ", RT, PCR barcoding and deep sequencing"
    platform = graph.input("sequencing_platform", "Illumina HiSeq 2500 at Novogene",
                           MaterialKind.CONDITION, source=acquisition_source)
    acquired = graph.product("library_on_instrument", "Retained low-input library at single-end acquisition",
                             MaterialKind.LIBRARY, state=loading.state, inferred=True)
    graph.react("submit_library", "Submit the retained library for single-end acquisition",
                StepKind.GENERIC, ((loading, InputRole.TEMPLATE), (concentration, InputRole.CONDITION),
                                   (platform, InputRole.CONDITION)),
                (acquired,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", acquired.id), acquisition_source)
    graph.sequence(acquired, SequencingPlan(
        library=sequenced_construct(acquired.state),
        primers=(sp.TRUSEQ["R1"],),
        acquired_roles=("Read 1",),
        deposited_reads=(DDX4_DEPOSIT,),
        read_uses={"Read 1": "include"},
        limitation="The defining article reports single-end HiSeq 2500 at Novogene. "
                   "GSM4094532 / SRR10173387 stores one fixed 58-base read per spot. "
                   "Protocol Exchange v1 also permits NextSeq 500. The standard TruSeq Read 1 "
                   "primer is inferred from the Read 1 site printed in the P5 index primer. "
                   "The acquired cycle count, the index member and how the five-base index "
                   "was read are not reported.",
    ))
    graph.declare_reviewed_scope(
        ("final_rt_p7", "final_rt_mix", "final_rt", "library_p5", "library_p7", "library_pfx",
         "library_pcr", "size_selection_gel", "select_gel_slice", "gel_extraction_kit",
         "extract_library", "sample_final_qc", "sequencing_stock"),
        SOURCE,
    )
    graph.declare_reviewed_scope(
        ("ip_template", "rnase_h", "release_cdna", "transfer", "streptavidin", "capture_cdna", "wash_buffer", "wash",
         "terminal_transferase", "tailing_datp", "tail", "second_primer", "primer_a",
         "pre_pcr_mix", "pre_pcr", "remove_streptavidin", "pre_ivt_cleanup_beads",
         "pre_ivt_cleanup", "t7_polymerase", "ivt_ntp", "transcribe", "turbo_dnase",
         "digest_ivt_dna", "ivt_cleanup_beads", "ivt_cleanup", "allocate_ivt_qc"),
        SOURCE,
    )
    graph.declare_reviewed_scope(("qubit_rna_hs", "measure_ivt_rna", "qubit_dsdna_hs", "measure_library_dna"),
                                 "Cited Protocol Exchange v1, steps 45 and 54; author reagent inventory")
    graph.declare_reviewed_scope((exo.id, "digest_unpaired_dna"), PUBLISHED_METHODS)
    graph.add_source_item(SourceItem(
        "native_copy_occupancy", "Occupied native primer contacts after IVT",
        "Published Methods, RT, PCR barcoding and deep sequencing, and Protocol Exchange v1 "
        "steps 46–50 give the primer classes. Native full-copy occupancy remains open."))
    graph.add_source_item(SourceItem(
        "selected_sample_index", "Selected P5 index member",
        "Published Methods give a five-base P5 index window. The submitted SRR10173387 "
        "FASTQ filename contains AACCC, a candidate sample index. Physical primer assignment and index-read "
        "orientation remain open."))
    graph.add_source_item(SourceItem(
        "sequencing_acquisition", "Sequencing primer landing and acquired Read 1 cycles",
        "Published Methods identify single-end HiSeq 2500. GEO GSE137925 includes the "
        "Ddx4 single-oocyte sample GSM4094532 (SRX6895031). The study run mask and primer "
        "landing remain open."))
    graph.cover_source_item(SourceCoverage(
        "native_copy_occupancy", "modelled", "library_pcr",
        "Reviewed 2026-12-20 against the published Methods (RT, PCR barcoding and deep "
        "sequencing) and Protocol Exchange v1 steps 46–50. They name the P7 RT primer, "
        "P7 and the P5 index primer and their order. The graph follows one representative "
        "full-length copy through these primers, marked inferred. Which molecules in the "
        "population carry complete contacts is a property of each preparation, not a "
        "missing source value, and the page states it as open."))
    graph.cover_source_item(SourceCoverage(
        "selected_sample_index", "modelled", "library_p5",
        "Protocol Exchange v1 reagent 6 prints the P5 index primer with a five-base NNNNN "
        "window. The model keeps that window as a sample-index placeholder. Neither the "
        "Methods, the Protocol Exchange procedure nor GSE137925 assigns index members to "
        "samples. The SRR10173387 filename (AACCC) is reported on the page as a candidate only."))
    graph.cover_source_item(SourceCoverage(
        "sequencing_acquisition", "modelled", "submit_library",
        "Published Methods: single-end HiSeq 2500 at Novogene; Protocol Exchange v1 step 55 "
        "also allows NextSeq 500; SRX6895031 stores one 58-base read. The P5 index primer "
        "contains the complete TruSeq Read 1 site, so the standard Read 1 primer is drawn "
        "as inferred vendor chemistry (user decision of 2026-12-20). The cycle count and "
        "index read are not reported and stay open on the page."))
    return graph


def sequenced_construct(state):
    """The P5-indexed strand of the representative final duplex."""
    from dataclasses import replace
    names = {"Source primer foot": "Read 1 site from the P5 index primer"}
    segments = []
    for segment in state.strands["indexed daughter"].segs:
        if segment.is_role_token() or "RNA-derived insert" in segment.name:
            segment = replace(segment, name="Linker, RNA-derived insert and poly(A) region")
        elif "P7" in segment.name:
            segment = replace(segment, name="P7 site")
        else:
            segment = replace(segment, name=names.get(segment.name, segment.name))
        segments.append(segment)
    return Construct(segments, name="INFERRED — representative LACE-seq library")


def render_page():
    from protocol_views import SequencingReadout, assemble_page, sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["library_on_instrument"]
    start = graph.materials['tailing_input']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, caption in (
        ('tailed_cdna', 'Mark the cDNA stop with a poly(dA) tail',
         'The new tail lies at the crosslink-proximal end of the first-strand cDNA.'),
        ('pre_pcr_supernatant', 'Copy the tailed strand and recover a promoter-bearing duplex',
         'The source primer copies reach the T7 handle in this representative product. The native VN register remains open.'),
        ('ivt_mixture', 'Transcribe RNA from the T7 promoter',
         'The selected RNA copy carries the reporter interval. The DNA template remains present after transcription.'),
        ('final_rt_primed', 'Remove DNA and pair P7 to the recovered RNA',
         'The selected RNA carries the distal P7 interval. Its original transcription endpoints remain unassigned.'),
        ('final_cdna', 'Copy the P7-primed RNA into DNA',
         'The representative cDNA retains the stop-derived interval.'),
        ('gel_extracted_library', 'Amplify and recover the indexed DNA library',
         'The selected size fraction retains the conditional indexed library. The actual index member stays open.'),
    ):
        output = graph.materials[endpoint]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return assemble_page(graph, [
        head("LACE-seq"), '<main class="wrap" data-protocol-complete="true"><h1>LACE-seq</h1>',
        '<p><a href="01_lace_seq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>', info(SOURCE),
        info("Low-input mouse RNA library. The inferred transcript represents a promoter-complete "
             "product; its exact endpoints and which molecules carry complete primer contacts remain open."),
        "<h2>Capture the crosslink-proximal cDNA boundary</h2>",
        workflow_panel(retained),
        "<details><summary>Full low-input preparation and material outcomes</summary>",
        protocol_graph_panels(graph, private_preview=False, annotations=False),
        "</details>",
        "<details><summary>Separate RNA and DNA concentration assays</summary>",
        workflow_panel(workflow_from_protocol_graph(
            graph, "ivt_rna_measured", stop_steps={"allocate_ivt_qc"}), reference=True),
        workflow_panel(workflow_from_protocol_graph(
            graph, "library_dna_measured", stop_steps={"sample_final_qc"}), reference=True),
        "</details>",
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            "library_on_instrument",
            caption="INFERRED — representative final library with the standard Read 1 primer",
            after_html=(
                sequencing_limitation(plan)
                + info(f'The <a href="{DDX4_SAMPLE}">Ddx4 single-oocyte sample GSM4094532</a> has a '
                       'submitted FASTQ filename with AACCC, a candidate for the five-base sample index. '
                       'The paper does not assign index members to samples or say how the index was read.')
                + '<p>Read 1 starts after the Read 1 site supplied by the T7-RT primer and copies the cDNA '
                  'toward its stalled end. After the adapter and the 3′ poly(A) are trimmed, the end of the '
                  'mapped insert marks the RNA position just downstream of the crosslink.</p>')),
        "</main>",
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("Printed linker interval is complementary to the T7-RT primer's 3′ arm",
          revcomp(LINKER_CONTACT), TRUSEQ_READ1)
    check("Tailing receives a first strand retaining the four copied linker bases",
          graph.materials["tailing_input"].state.strands["cdna"].segs[1].top, "NNNN")
    check("Streptavidin receives the transferred Protein A/G supernatant",
          graph.steps["capture_cdna"].inputs[0].material, "moved_supernatant")
    check("The capture supernatant is discarded", graph.terminals["capture_supernatant"].disposition,
          Disposition.DISCARD)
    check("The tailing input remains on streptavidin beads",
          graph.steps["wash"].inputs[0].material, "captured_cdna")
    ivt = graph.materials["ivt_mixture"].state
    rna = ivt.strands["rna"]
    coding = next(part for part in ivt.strands["top"].segs if part.name == "Copied source handle")
    copied_handle = rna.segs[0].top
    check("Released RNA carries the coding handle as an independent strand",
          (copied_handle, rna.partner), (coding.top.replace("T", "U"), None))
    check("Final RT consumes the retained RNA already carrying P7",
          (graph.steps['final_rt'].inputs[0].material, graph.materials['final_rt_primed'].state.strands['P7 primer'].partner),
          ('final_rt_primed', 'rna'))
    check("Graph is publishable and the page carries the marker", (graph.publication_problems(), "data-protocol-complete=\"true\"" in render_page()), ([], True))
    source = Source(sources_root() / HERE.parent.name / "source_pdf_e38dad7d0011c07c4fd1.pdf.txt",
                    "https://doi.org/10.21203/rs.3.pex-1499/v1")
    if have(check, source):
        check("T7-RT body and biotin are transcribed from the exact cited revision",
              "/Biotin/" + T7_RT_BODY in source.path.read_text(), True)
    check.report()
