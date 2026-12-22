"""Squires RNA-BS-seq SOLiD Whole Transcriptome library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph,
                            Disposition, DepositedReadLayout, SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, StepKind, Terminal)
from protocol_model import molecule, role

PAGE_FILE = "rna-bs-seq-squires2012.html"
SOURCE = "Squires et al. 2012, doi:10.1093/nar/gks144, Materials and Methods"
KIT = "Applied Biosystems SOLiD Whole Transcriptome Analysis Kit, PN 4409491 Rev. F"
BEAD_GUIDE = "Applied Biosystems SOLiD 3 Templated Bead Preparation Guide, PN 4407421 Rev. B, pp. 8–11"
RUN_XML = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
           "db=sra&id=SRR088928&rettype=full&retmode=xml")
P1 = "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"
P2 = "CTGCCCCGGGTTCCTCATTCTCTGTGTAAGAGGCTGCTGTACGGCCAAGGCG"
if P2[:21] != "CTGCCCCGGGTTCCTCATTCT":
    raise AssertionError("Rev. F 3′ PCR primer must begin with the SOLiD P2 21-mer")


def recover(graph, name, label, material, *, selection=False, kind=MaterialKind.MOLECULAR):
    reagent = graph.input(name + "_method", label, MaterialKind.SELECTION)
    kept = graph.product(name, "Retained " + material.label, kind,
                         state=material.state, inferred=material.inferred, source=material.source)
    waste = graph.product(name + "_waste", "Separated workup fraction", MaterialKind.WASTE)
    graph.react(name + "_step", label, StepKind.SELECTION if selection else StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (reagent, InputRole.SELECTION)),
                (kept, waste), changes_molecule=False)
    graph.discard(waste, "The retained fraction proceeds to the next preparation step.")
    return kept


def protocol_graph():
    graph = ProtocolGraph("Squires RNA-BS-seq SOLiD library handoff", authority=SOURCE)
    preparation_source = SOURCE + ", p. 5025, Library preparation and SOLiD sequencing"
    fragment = role("Selected bisulfite-converted HeLa RNA fragment")
    converted_view = Scene()
    converted_view.strand("fragment", [fragment],
                           label="Converted RNA fragment with initially unassigned termini")
    converted = graph.input("converted_rna", "500 ng of bisulfite-converted HeLa RNA fragments",
                            MaterialKind.MOLECULAR, primary=True, state=converted_view,
                            source=preparation_source)
    tap = graph.input("tap", "Tobacco acid pyrophosphatase", MaterialKind.CATALYST,
                      source=preparation_source)
    tap_conditions = graph.input("tap_conditions", "5 units TAP, 37 °C for 45 min",
                                 MaterialKind.CONDITION, source=preparation_source)
    decapped_view = Scene()
    decapped_view.strand("fragment", [fragment], label="Selected decapped RNA class")
    decapped = graph.product("decapped", "Decapped RNA fragment preparation",
                            MaterialKind.MOLECULAR, state=decapped_view)
    graph.react("decap", "Decap bisulfite-converted RNA",
                StepKind.CHEMICAL_CONVERSION,
                ((converted, InputRole.TEMPLATE), (tap, InputRole.CATALYST),
                 (tap_conditions, InputRole.CONDITION)), (decapped,), source=preparation_source)
    decapped = recover(graph, "decap_recovery", "Phenol/chloroform workup after decapping", decapped)

    pnk = graph.input("pnk", "T4 polynucleotide kinase", MaterialKind.CATALYST)
    prepared_rna = Scene()
    prepared_rna.strand("fragment", decapped.state.strands["fragment"].segs,
                        label="Selected 5′-phosphorylated RNA class", mod5="p")
    phosphorylated = graph.product("phosphorylated", "RNA prepared for kit adapter ligation",
                                    MaterialKind.MOLECULAR, state=prepared_rna)
    graph.react("phosphorylate", "Prepare 5′-phosphorylated RNA ends",
                StepKind.PHOSPHORYLATION,
                ((decapped, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (phosphorylated,))
    ready = recover(graph, "ready", "Phenol/chloroform workup after kinase treatment", phosphorylated)

    graph.declare_reviewed_scope((
        converted.id, tap.id, tap_conditions.id, "decap", "decap_recovery_step",
        "decap_recovery_method", pnk.id, "phosphorylate", "ready_step", "ready_method",
    ), preparation_source)

    adapters = graph.input("adapters", "INFERRED — SOLiD kit Adaptor Mix A (oligo bases not printed by the vendor)",
                           MaterialKind.ADAPTER, inferred=True, source=KIT + ", pp. 9 and 25",
                           state=molecule("Adaptor Mix A; vendor-undisclosed oligo bases",
                                          (role("Kit adapter stock"),)))
    hybrid_view = Scene()
    hybrid_view.strand("fragment", ready.state.strands["fragment"].segs,
                       label="Selected 5′-phosphorylated RNA fragment", mod5="p")
    hybrid_view.strand("adapter context", next(iter(adapters.state.strands.values())).segs,
                       label="Adapter component in the same hybridization; contact unresolved")
    hybrid = graph.product("hybrid", "Mixed adapter and RNA hybridization preparation",
                           MaterialKind.MOLECULAR, state=hybrid_view)
    retained_adapters = graph.product("retained_adapters", "Adapter component of the existing hybridization mix",
                                      MaterialKind.ADAPTER, state=adapters.state)
    hybridization = graph.input(
        "hybridization_conditions",
        "Reference hybridization solution and thermal program (65 °C, then 16 °C)",
        MaterialKind.CONDITION, source=KIT + ", p. 10", inferred=True)
    graph.react("hybridize", "Hybridize the prepared RNA with kit adapters",
                StepKind.HYBRIDIZATION,
                ((ready, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (hybridization, InputRole.CONDITION)),
                (hybrid, retained_adapters), source=SOURCE + "; " + KIT + ", p. 10")
    graph.declare_reviewed_scope((hybridization.id, "hybridize"), KIT + ", pp. 10 and 25")
    ligase = graph.input("ligase", "SOLiD kit ligation enzyme mix", MaterialKind.CATALYST)
    ligation_buffer = graph.input("ligation_buffer", "Reference SOLiD kit 2× ligation buffer",
                                  MaterialKind.CONDITION, inferred=True, source=KIT)
    ligation_program = graph.input(
        "ligation_conditions", "Reference ligation hold at 16 °C for 16 hours",
        MaterialKind.CONDITION, source=KIT + ", p. 10", inferred=True)
    adapted_rna = Scene()
    adapted_rna.strand("Adapted RNA", (
        role("Kit-associated 5′ adapter region"),
        *hybrid.state.strands["fragment"].segs,
        role("Kit-associated 3′ adapter region"),
    ), label="INFERRED — selected kit-adapted RNA template")
    adapted_rna.strand("possible unligated RNA", hybrid.state.strands["fragment"].segs,
                       label="Possible original RNA in the mixture carried into RT", mod5="p")
    adapted_rna.note("Adapted RNA", "Rev. F, pages 14 and 25, supports the adapted template class. "
                     "The exact mix and both occupied strand junctions remain unassigned.")
    ligated = graph.product("ligated", "RNA fragments with kit adapters",
                            MaterialKind.MOLECULAR, state=adapted_rna, inferred=True)
    graph.react("ligate", "Ligate adapters to the already fragmented RNA", StepKind.LIGATION,
                ((hybrid, InputRole.TEMPLATE), (retained_adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (ligation_buffer, InputRole.CONDITION),
                 (ligation_program, InputRole.CONDITION)),
                (ligated,), source=KIT + ", pp. 10–11",
                geometry=AdapterLigationGeometry.unavailable(
                    "The Rev. F guide describes a degenerate single-stranded end on the reference "
                    "SOLiD adaptor mixes and adds ligase to the existing hybridization. The study "
                    "omits kit fragmentation and does not assign Mix A or B, so the actual "
                    "occupied adaptor ends and sealed junctions remain unresolved.",
                    hybrid.state, retained_adapters.state))
    graph.declare_reviewed_scope((ligation_program.id, "ligate"), KIT + ", pp. 10 and 25")

    reverse_transcriptase = graph.input("rt_enzyme", "Reference ArrayScript reverse transcriptase",
                                        MaterialKind.CATALYST, inferred=True, source=KIT)
    cdna = graph.product(
        "cdna", "Single-stranded cDNA from adapter-ligated RNA",
        MaterialKind.MOLECULAR, inferred=True, source=KIT,
        state=molecule("Reference cDNA strand", (role("copied RNA and adapter regions"),)))
    rt_template = graph.product("rt_template", "Adapter-ligated RNA in the existing ligation reaction",
                                MaterialKind.MOLECULAR, state=ligated.state,
                                source=KIT, inferred=True)
    rt_priming = graph.product("rt_priming", "Carried RT-priming component; order and contact unassigned",
                               MaterialKind.OLIGO, source=KIT, inferred=True)
    graph.react("identify_rt_input", "Identify the template and priming contributions in the ligation reaction",
                StepKind.GENERIC, ((ligated, InputRole.TEMPLATE),), (rt_template, rt_priming),
                changes_molecule=False, source=KIT)
    rt_supplies = graph.input("rt_supplies", "Rev. F reverse transcription buffer and nuclease-free water",
                              MaterialKind.CONDITION, source=KIT, inferred=True)
    rt_nucleotides = graph.input("rt_nucleotides", "dNTPs in the guide's one RT master mix",
                                 MaterialKind.MOLECULAR, source=KIT + ", p. 11", inferred=True)
    rt_hold = graph.input("rt_hold", "Guide RT hold at 42 °C for 30 min",
                          MaterialKind.CONDITION, source=KIT + ", p. 11", inferred=True)
    graph.react("copy", "INFERRED — copy the adapter-ligated RNA to cDNA", StepKind.REVERSE_TRANSCRIPTION,
                ((rt_template, InputRole.TEMPLATE), (rt_priming, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST), (rt_supplies, InputRole.CONDITION),
                 (rt_nucleotides, InputRole.NUCLEOTIDES), (rt_hold, InputRole.CONDITION)),
                (cdna,), source=KIT)
    purified = recover(graph, "purified_cdna", "Reference MinElute cleanup of cDNA", cdna)
    selected = recover(graph, "selected_cdna", "PAGE-select cDNA with 50–120 nt inserts",
                       purified, selection=True)
    p1 = graph.input("p1", "Rev. F SOLiD 5′ PCR primer P1", MaterialKind.OLIGO,
                     state=Construct([Segment("P1",P1,inferred=True)]),source=KIT,inferred=True)
    p2 = graph.input("p2", "Rev. F SOLiD 3′ PCR primer", MaterialKind.OLIGO,
                     state=Construct([Segment("3′ PCR primer",P2,inferred=True)]),source=KIT,inferred=True)
    polymerase = graph.input("pcr_polymerase", "Reference AmpliTaq DNA polymerase",
                             MaterialKind.CATALYST)
    reference = Scene.duplex([
        Segment("P1-derived end",P1,inferred=True),
        Segment("Insert and unresolved inner adapter intervals","XXXX...XXXX",placeholder=True),
        Segment("Opposing primer-derived end",revcomp(P2),inferred=True),
    ],label="INFERRED — product of the Rev. F kit primer pair")
    slices = tuple(graph.product(f"gel_slice_{index}", f"Central cDNA gel slice {index}",
                                 MaterialKind.MOLECULAR, state=selected.state,
                                 inferred=True, source=KIT)
                   for index in (1, 2))
    reserve = graph.product("outer_gel_slices", "Outer cDNA gel slices reserved in the kit guide",
                            MaterialKind.MOLECULAR, state=selected.state, inferred=True, source=KIT)
    graph.react("allocate_gel_slices", "INFERRED — allocate the two central gel slices separately",
                StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (*slices, reserve),
                changes_molecule=False, source=KIT)
    graph.mark_terminal(Terminal(reserve.id, Disposition.STORED, "Optional backup gel slices in Rev. F."))
    products = []
    for index, gel_slice in enumerate(slices, 1):
        amplified = graph.product(f"amplified_{index}", f"Reference in-gel PCR product {index}",
                                  MaterialKind.MOLECULAR, state=reference, source=KIT, inferred=True)
        graph.react(f"amplify_{index}", f"INFERRED — amplify central gel slice {index}",
                    StepKind.PCR, ((gel_slice, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                                   (p2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                    (amplified,), geometry=PCRGeometry.unavailable(
                        gel_slice.state, reason="Each physical gel slice retains the size-selected "
                        "pre-PCR cDNA. The standard Rev. F pair belongs to the kit comparator. "
                        "Its sites on the bisulfite-study adapter mix and its use remain unresolved."),
                    source=KIT)
        products.append(amplified)
    amplified = graph.product("amplified", "Combined standard-kit in-gel PCR products",
                              MaterialKind.MOLECULAR, state=reference, source=KIT, inferred=True)
    graph.react("combine_pcr_products", "INFERRED — combine the standard-primer PCR products",
                StepKind.POOL, tuple((product, InputRole.TEMPLATE) for product in products),
                (amplified,), changes_molecule=False, source=KIT)
    library = recover(graph, "library", "Reference PureLink cleanup of amplified cDNA",
                      amplified,kind=MaterialKind.LIBRARY)
    p1_beads = graph.input("p1_beads", "SOLiD P1 DNA beads", MaterialKind.SELECTION,
                          source=BEAD_GUIDE, inferred=True)
    epcr_polymerase = graph.input("epcr_polymerase", "SOLiD ePCR kit polymerase",
                                  MaterialKind.CATALYST, source=BEAD_GUIDE, inferred=True)
    epcr_forward = graph.input("epcr_forward", "SOLiD ePCR primer 1",
                               MaterialKind.OLIGO, state=p1.state, source=KIT, inferred=True)
    # INFERRED — standard SOLiD P2 21-mer: the 5′ end of the Rev. F 3′ PCR primer (Appendix A),
    # printed as Library PCR Primer 2 in the SOLiD 4 Library Preparation Guide PN 4445673B.
    epcr_reverse = graph.input("epcr_reverse", "INFERRED — SOLiD ePCR primer 2 (P2)",
                               MaterialKind.OLIGO, source=BEAD_GUIDE + "; P2 bases from " + KIT
                               + " Appendix A and SOLiD 4 Library Preparation Guide PN 4445673B",
                               state=Construct([Segment("P2", P2[:21], inferred=True)]),
                               inferred=True)
    epcr_contact = StrandPCRGeometry(
        library.state,
        (PCRStrandContact("bottom", epcr_forward.id, epcr_forward.state, len(P1)),),
        "Rev. F Appendix A identifies the in-gel 5′ primer as ePCR P1. Its site is checked "
        "on the cleaned library in the standard-kit comparison. The study ends and "
        "the opposing ePCR primer order remain unresolved.",
    )
    founding_copy, = epcr_contact.bindings()
    bead_strand = Scene()
    bead_strand.strand("bead template", founding_copy.product().segments,
                       label="INFERRED — guide-reference P1-founded strand", mod5="P1 bead")
    emulsion = graph.product("templated_emulsion", "Reference emulsion with templated and untemplated beads",
                             MaterialKind.MOLECULAR, state=bead_strand, source=BEAD_GUIDE,
                             inferred=True)
    graph.react("emulsion_pcr", "INFERRED — amplify library DNA onto P1 beads",
                StepKind.PCR, ((library, InputRole.TEMPLATE), (p1_beads, InputRole.SELECTION),
                               (epcr_forward, InputRole.STRUCTURAL), (epcr_reverse, InputRole.STRUCTURAL),
                               (epcr_polymerase, InputRole.CATALYST)), (emulsion,),
                geometry=epcr_contact,
                source=BEAD_GUIDE)
    beads = recover(graph, "washed_beads", "Break the emulsion and recover washed beads", emulsion)
    enriched = recover(graph, "enriched_beads", "Select templated beads by P2-mediated enrichment",
                       beads, selection=True)
    td_t = graph.input("bead_tdt", "Terminal transferase for the bead-bound 3′ end",
                       MaterialKind.CATALYST, source=BEAD_GUIDE, inferred=True)
    dutp = graph.input("bead_dutp", "Guide dUTP bead-linker substrate",
                       MaterialKind.MOLECULAR, source=BEAD_GUIDE, inferred=True)
    bound_strand = enriched.state.strands["bead template"]
    modified_bead = Scene()
    linker_residue = Segment(
        "3′ deoxyuridine linker residue", "U", inferred=True,
        note="Guide-reference dUTP-derived bead linker residue. This does not assign a read base.")
    modified_bead.strand("bead template", (*bound_strand.segs, linker_residue),
                          label="Reference bead-associated strand after linker addition",
                          mod5=bound_strand.mod5, mod3="Guide bead linker")
    prepared = graph.product("prepared_beads", "Reference templated beads prepared for deposition",
                             MaterialKind.LIBRARY, state=modified_bead,
                             source=BEAD_GUIDE, inferred=True)
    graph.react("bead_3prime", "INFERRED — modify bead-bound strands at the 3′ end for deposition",
                StepKind.TAILING, ((enriched, InputRole.TEMPLATE), (td_t, InputRole.CATALYST),
                                   (dutp, InputRole.NUCLEOTIDES)), (prepared,), source=BEAD_GUIDE)
    graph.declare_reviewed_scope((
        p1_beads.id, epcr_polymerase.id, epcr_forward.id, epcr_reverse.id, "emulsion_pcr",
        "washed_beads_method", "washed_beads_step", "enriched_beads_method",
        "enriched_beads_step", td_t.id, dutp.id, "bead_3prime",
    ), BEAD_GUIDE + "; conditional reference only. The study bead scale, revision and contacts remain open.")
    acquisition_source = "Squires et al. 2012, p. 5025, Library preparation and SOLiD sequencing"
    instrument = graph.input("solid_v3", "Applied Biosystems SOLiD version 3", MaterialKind.CONDITION,
                             source=acquisition_source)
    deposited = graph.product("deposited_beads", "Study templated beads deposited for acquisition",
                              MaterialKind.LIBRARY, state=prepared.state, source=acquisition_source)
    graph.react("deposit_beads", "Deposit prepared templated beads for color-space acquisition",
                StepKind.GENERIC, ((prepared, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (deposited,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((instrument.id, "deposit_beads", deposited.id), acquisition_source)
    graph.sequence(deposited, SequencingPlan(
        acquired_roles=("SOLiD color-space read",),
        read_lengths={"SOLiD color-space read": 50},
        read_uses={"SOLiD color-space read": "Map color transitions to the human transcriptome to assess RNA cytosine retention."},
        deposited_reads=(DepositedReadLayout(
            "SRR088928", (("SOLiD color-space read", 50),), RUN_XML),),
        limitation="The study reports SOLiD v3 templated beads and 50-nt color-space reads. "
                   "The paper cites submission SRA027832.1. The linked SRR088928 run "
                   "reports a single-end SOLiD System 3.0 run with a fixed 50-position color-space read. "
                   "Its taxon field conflicts with the human HeLa sample description. "
                   "The unbarcoded kit route is drawn; the SOLiD P1 sequencing-primer "
                   "landing depends on undisclosed adaptor bases and is not drawn."))
    graph.annotate(SourceDiscrepancy(
        deposited.id, "Taxon label in the archived run differs from the paper",
        (SourceClaim("Squires et al. 2012, Methods and SRA027832 submission description",
                     "Human HeLa RNA."),
         SourceClaim("NCBI SRA experiment package for SRR088928, SRS150871",
                     "Sample name describes human RNA, while the scientific name is Phasianidae sp.")),
        "Model the human HeLa sample described in the paper and submission.",
        "The paper names this submission and the run is linked through its experiment SRX036806.",
        "The reason for the conflicting taxon field is unresolved."))
    graph.declare_reviewed_scope(
        (adapters.id, ligase.id, ligation_buffer.id, 'identify_rt_input', reverse_transcriptase.id,
         rt_supplies.id, rt_nucleotides.id, rt_hold.id, 'copy',
         'purified_cdna_method', 'purified_cdna_step'),
        KIT + ', pp. 10–12. Guide-specific functional components and processing only.')
    graph.declare_reviewed_scope(
        ('selected_cdna_method', 'selected_cdna_step', p1.id, p2.id, polymerase.id,
         'allocate_gel_slices', 'amplify_1', 'amplify_2', 'combine_pcr_products',
         'library_method', 'library_step'),
        KIT + ', printed pp. 19–21 and Appendix A; Squires et al. p. 5025 for the '
        'selected 50–120 nt inserts. Native PCR orders and occupancies remain unassigned.')
    graph.add_source_item(SourceItem(
        "open", "Study-specific adapter and bead workflow",
        "Squires et al. 2012, p. 5025, enters the SOLiD Whole Transcriptome Analysis kit at "
        "adapter hybridization with already fragmented bisulfite-converted RNA after decapping, "
        "kinase treatment and workup; no other kit modification is reported. Reviewed 2026-12-20 "
        "under the standard-vendor-chemistry rule: PN 4409491 Rev. F (pp. 9, 25–27, Appendix A) "
        "and the PN 4407421 Rev. B bead guide are drawn as inferred with the kit named; an exact "
        "study-era revision is not required. Adaptor Mix A is inferred: the study made one library, "
        "Rev. F directs a single library to Mix A, and the paper discards reads mapping antisense to "
        "the transcript reference, which Mix B would produce. Rev. F prints only the 5′ (P1) and 3′ "
        "PCR primers, so the adaptor oligo bases, the internal-adaptor interval and the first-copy "
        "PCR contacts stay drawn as placeholders."))
    graph.cover_source_item(SourceCoverage("open", "modelled", "deposited_beads"))
    return graph


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import READ_USES, ReadContent, read_spec_table

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["deposited_beads"]
    read, = plan.acquired_roles
    return "\n".join((
        head("Squires RNA-BS-seq"),
        '<main class="wrap" data-protocol-complete="true" '
        'data-check-reaction-output-sequence="true"><h1>Squires RNA-BS-seq</h1>',
        '<p><a href="01_pending_review.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info("The transcriptome-wide library starts with bisulfite-treated HeLa RNA and follows the "
             "SOLiD Whole Transcriptome Analysis kit without its fragmentation step. INFERRED — the "
             "kit route, Adaptor Mix A and the bead preparation are drawn from the vendor guides. "
             "The vendor prints only the two PCR primers, so the adaptor bases and internal-adaptor "
             "interval stay as placeholders."),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the recovered gel slice to deposited beads</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "deposited_beads", stop_steps={"allocate_gel_slices"},
            omit_unchanged={"combine_pcr_products", "library_step", "washed_beads_step"})),
        '<details><summary>Adapter ligation, cDNA recovery and bead preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "deposited_beads")),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        read_spec_table((ReadContent(read, str(plan.read_lengths[read]), plan.read_uses[read],
                                     READ_USES["include"]),),
                        "Squires et al., p. 5026. Each reported color encodes a base transition."),
        info("Adaptor Mix A places P1 at the RNA 5′ end, so the color-space read starts in the "
             "RNA-sense insert. On the RNA-sense reference, a converted RNA cytosine is represented "
             "as T in the mapped DNA sequence. A retained C is a candidate modification signal. "
             "The raw SOLiD output is a series of colors."),
        info(plan.limitation),
        '</section>',
        '<details><summary>Archived acquisition and layout</summary>',
        deposited_read_layouts(plan), '</details>', '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Prepared RNA moves into adapter hybridization without another fragmentation",
          graph.steps["hybridize"].inputs[0].material, "ready")
    check("Independent PCR reactions use the central gel slices",
          tuple(graph.steps[f"amplify_{index}"].inputs[0].material for index in (1, 2)),
          ("gel_slice_1", "gel_slice_2"))
    check("Defining Methods account for the deposited bead material",
          graph.source_coverage["source_deposited_beads"].target, "deposited_beads")
    check("The archived layout records one fixed-length color-space read",
          graph.sequencing["deposited_beads"].deposited_reads[0].reads,
          (("SOLiD color-space read", 50),))
    check("Every authoritative source item is accounted for", graph.publication_problems(), [])
    check("Publishable page carries the graph-complete marker",
          'data-protocol-complete="true"' in render_page(), True)
    check.report()


if __name__ == "__main__":
    selftest()
