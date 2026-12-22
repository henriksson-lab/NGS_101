from types import SimpleNamespace
from chemdraw import MolecularState, Scene, Construct, Segment, circle_rows, complement_segments, feature, revcomp
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from circular import CircularizationGeometry
from multimodal_protocols import Definition
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import chain, molecule, role
from protocol_views import SourceRead

# Published Cell Methods assign cell/UMI identity to Read 1; chemistry SC3Pv2.
# Their individual lengths are not reconstructed here from a vendor model.
CELL = role("10x 3′ v2 cell barcode", molecular_feature=feature("cell_barcode", "cell_barcode", "unknown"))
UMI = role("10x 3′ v2 UMI", tag="umi", molecular_feature=feature("umi", "umi", "unknown"))
SAMPLE = role("sample index on scCC_P7_adapter (member-specific length)",
              molecular_feature=feature("sample_index", "sample_index", "unknown"))
EXPRESSION_INDEX = role("10x expression-library sample index (member unassigned)",
                       molecular_feature=feature("expression_index", "sample_index", "unknown"))

PCR_PRIMER_EXCEPTIONS = {
    "expression_amplification": (
        "Cell STAR Methods delegate expression cDNA amplification to the Chromium v2 workflow. "
        "CG00052 Rev D's cDNA Amplification specifies the kit amplification mix and primer stock. "
        "This expression branch leaves the complete ordered oligos unassigned."
    ),
}

# INFERRED 10x Chromium 3′ v2 expression-library oligos (standard vendor chemistry).
# The Cell Methods delegate this branch to the v2 kit (CG00052 Rev D: Adaptor Mix 220026,
# SI-PCR Primer 220111, Chromium i7 Sample Index). 10x CG000108 Rev A prints them.
V2_SOURCE = "10x CG000108 Rev A, Protocols 3.3 and 3.5 (Chromium 3′ v2 assay configuration)"
V2_PARTIAL_READ1 = "CTACACGACGCTCTTCCGATCT"          # gel-bead primer 5′ handle
V2_ADAPTOR_LONG = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"  # Adaptor PN-220026
V2_ADAPTOR_SHORT = "GCTCTTCCGATCT"                     # printed 3′-TCTAGCCTTCTCG-5′
V2_SI_PCR_PRIMER = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"  # PN-220111
V2_I7_PREFIX = "CAAGCAGAAGACGGCATACGAGAT"
V2_I7_ARM = "GTGACTGGAGTTCAGACGTGT"
V2_P7_RC = "ATCTCGTATGCCGTCTTCTGCTTG"


def v2_adaptor_scene():
    sc = Scene()
    sc.strand("long oligo", (Segment("Adaptor 220026 long strand", V2_ADAPTOR_LONG, "r2", inferred=True),),
              label="INFERRED — v2 Adaptor 220026")
    sc.anneal("short oligo", (Segment("Adaptor 220026 stem", V2_ADAPTOR_SHORT[:-1], "r2", inferred=True),
                              Segment("Adaptor 3′ T", "T", "r2", inferred=True)),
              to="long oligo", pair=("Adaptor 220026 stem", "Adaptor 220026 long strand"),
              label="INFERRED — short strand")
    sc.ligation_end("short oligo", "Adaptor 3′ T", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="inferred 3′-T overhang")
    return sc


def v2_index_primer():
    return Construct((Segment("P7", V2_I7_PREFIX, "p7", inferred=True),
                      Segment("i7 sample index", "N" * 8, "cbc", placeholder=True, inferred=True,
                              feature=EXPRESSION_INDEX.feature),
                      Segment("partial Read 2", V2_I7_ARM, "r2", inferred=True)),
                     name="Chromium i7 Sample Index primer family")


DEFINITION = Definition("scCC — single-cell calling cards", "10.1016/j.cell.2020.06.037",
        "Moudgil et al., Cell (2020)", "Self-reporting transposons encode their genomic insertion flank in RNA; circularization brings droplet identifiers next to that junction so TF-binding history can be joined to gene expression.",
        "The calling-card read resolves the insertion flank and retains the same cell barcode and UMI as the parent 10x cDNA.", "01_sccc.html")


def population_state(label, *populations):
    """Each supplied tuple is one molecule/population, not a shared covalent chain."""
    sc=Scene()
    for index,parts in enumerate(populations):
        sc.strand(f"population {index+1}",parts,label=f"{label}: population {index+1}")
    return sc



SCCC_P5 = "AATGATACGGCGACCACCGAGATCTTCACTCATTCCACACGACTCCTTGCCAGTCTCT"
SCCC_P7_PREFIX = "GAGACTGGCAAGTACACGTCGCACTCACCATGA"
SCCC_P7_SUFFIX = "ATCTCGTATGCCGTCTTCTGCTTG"

ENRICH_FORWARD = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
ENRICH_REVERSE = "GCGTCAATTTTACGCAGACTATCTTTCTAG"
CUSTOM_READ2 = "CGTGTAGGGAAAGAGTGTGCGTCAATTTTACGCAGACTATCTTTCTAG"
READ2_MOTIF = "GGTTAA"
SEQ_PRIMERS = (
    sp.SeqPrimer("Read 1", "BP10-compatible enrichment arm", ENRICH_FORWARD),
    sp.SeqPrimer("Read 2", "scCC_PB_CustomRead2", CUSTOM_READ2),
    sp.SeqPrimer("Index 1 (i7)", "scCC_CustomIndex1", SCCC_P7_PREFIX),
)


def enrichment_amplicon():
    return Construct((
        Segment("Enrichment forward arm / candidate BP10 site", ENRICH_FORWARD, "r1"),
        CELL, UMI,
        role("cell-side cDNA flank"),
        role("intervening cDNA outside the selected sheared fragment"),
        role("genomic flank on the insertion side"),
        Segment("Copied Read 2 entry motif", revcomp(READ2_MOTIF), inferred=True),
        Segment("Copied terminal-repeat arm", revcomp(ENRICH_REVERSE), "r2"),
    ), name="Inferred enrichment duplex")


def selected_circle_fragment(amplicon):
    # A productive shear fragment crosses the amplicon closure and keeps
    # both read-entry sites. Its actual two cut coordinates are unassigned.
    fragment = Construct((
        *amplicon.slice("genomic flank on the insertion side"),
        *amplicon.slice(last="cell-side cDNA flank"),
    ), name="Inferred shear fragment retaining the circle closure")
    if revcomp(CUSTOM_READ2) not in fragment.top():
        raise ValueError("The published Read 2 primer must span the circle closure")
    return fragment


def fragment_duplex(fragment):
    return Scene.duplex(fragment.segments, on="Copied Read 2 entry motif", label=fragment.name,
                        unpaired=tuple(part.name + "'" for part in fragment if part.is_role_token()))


def junction_endpoint(fragment):
    return Construct((
        Segment("scCC P5 adapter arm", SCCC_P5, "p5"),
        *fragment,
        Segment("Copied ligation dA", "A", inferred=True),
        Segment("scCC P7 adapter arm / Index 1 site", SCCC_P7_PREFIX),
        SAMPLE,
        Segment("P7 outer handle", SCCC_P7_SUFFIX, "p7"),
    ), name="Inferred scCC insertion-junction library")




def custom_adapter_parts():
    # Table S4 writes the terminal P5 linkage as C*T. The * is the
    # phosphorothioate bond, so only T extends beyond the paired core.
    span = 12
    p5_core = SCCC_P5[-span-1:-1]
    p7_core = SCCC_P7_PREFIX[:span]
    if revcomp(p5_core) != p7_core:
        raise ValueError("The published scCC adapter strands must pair at the ligating end")
    return (
        [Segment("P5 arm", SCCC_P5[:-span-1], "p5"), Segment("P5 paired core", p5_core),
         Segment("P5 terminal T", SCCC_P5[-1], note="Terminal C*T phosphorothioate linkage in Table S4")],
        [Segment("P7 paired core", p7_core), Segment("P7 arm", SCCC_P7_PREFIX[span:]),
         SAMPLE, Segment("P7 outer handle", SCCC_P7_SUFFIX, "p7")],
    )


def custom_adapter_scene():
    p5, p7 = custom_adapter_parts()
    scene = Scene()
    scene.strand("P5 adapter", p5, label="Table S4 scCC P5 adapter")
    scene.anneal("P7 adapter", p7, to="P5 adapter", pair=("P7 paired core", "P5 paired core"),
                 label="Table S4 scCC P7 adapter", mod5="/5Phos/",
                 unpaired=("P7 arm", SAMPLE.name, "P7 outer handle"))
    scene.overhang("P5 adapter", "P5 terminal T", polarity="3-prime", text="3′ T ligating overhang")
    return scene


def captured_adapter_end(insert):
    p5, p7 = custom_adapter_parts()
    top = insert.segments
    bottom = (*complement_segments(top), Segment("3′ dA tail", "A", inferred=True))
    scene = Scene()
    scene.strand("joined", [*bottom, *p7], rev=True, label="INFERRED — local P7-side sealed strand")
    scene.anneal("P5", p5, to="joined", pair=("P5 paired core", "P7 paired core"),
                 label="paired P5 strand", unpaired=("P5 arm",))
    anchor = "Copied Read 2 entry motif"
    scene.anneal("fragment top", top, to="joined", pair=(anchor, anchor + "'"),
                 unpaired=tuple(part.name for part in top if part.is_role_token()),
                 label="fragment companion strand")
    scene.junction("joined", "3′ dA tail", "P7 paired core", "fragment dA 3′OH → P7 5′P")
    scene.note("joined", "Reciprocal sealing requires a fragment 5′ phosphate. The inspected kit step leaves that end unassigned.")
    return scene

def _sccc_graph(d):
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    cell = graph.input("cell", "cell carrying an integrated self-reporting transposon",
                       MaterialKind.BIOLOGICAL, state=_sccc().initial, primary=True)
    rna_polymerase = graph.input("rna_polymerase", "cellular RNA polymerase",
                                 MaterialKind.CATALYST)
    transcript = graph.product("srt_transcript", "self-reporting transcript containing the insertion flank",
                               MaterialKind.MOLECULAR,
                               state=molecule("SRT transcript", (role("reporter transcript"),
                                   role("terminal repeat"), role("genomic insertion flank"), role("poly(A)"))))
    graph.react("transcribe_srt", "Transcribe through the SRT into flanking genomic DNA",
                StepKind.TRANSCRIPTION,
                ((cell, InputRole.TEMPLATE), (rna_polymerase, InputRole.CATALYST)),
                (transcript,))
    bead_primer = graph.input("bead_primer", "droplet oligo(dT) cell-barcode/UMI primer",
                              MaterialKind.OLIGO)
    rt = graph.input("reverse_transcriptase", "reverse transcriptase", MaterialKind.CATALYST)
    division_source = "Published Cell STAR Methods, Single cell RNA-seq library preparation, lines 222–226"
    host_rna = graph.input("endogenous_rna_at_rt", "Endogenous polyadenylated RNA within the same GEMs",
                           MaterialKind.MOLECULAR, source=division_source)
    mixed_cdna = Scene()
    mixed_cdna.strand("endogenous cDNA", (CELL, UMI, role("endogenous transcript cDNA")),
                      label="Cellular transcript-derived first strand")
    mixed_cdna.strand("other cDNA", (CELL, UMI, role("insertion-flank cDNA"),
                      role("terminal-repeat cDNA")), label="Independent junction-derived cDNA")
    cdna = graph.product("barcoded_cdna", "Mixed cDNA made during GEM-RT with TSO omitted",
                         MaterialKind.MOLECULAR, state=mixed_cdna)
    graph.react("reverse_transcribe", "Reverse-transcribe the co-present RNA templates",
                StepKind.REVERSE_TRANSCRIPTION,
                ((transcript, InputRole.TEMPLATE), (host_rna, InputRole.TEMPLATE),
                 (bead_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (cdna,),
                source=division_source)
    gem_cleanup = graph.input("initial_gem_cleanup_supply",
                              "Post GEM-RT cleanup; elute with 36.5 µL Elution Solution I",
                              MaterialKind.SELECTION, source=division_source)
    recovered_gem = graph.product("recovered_mixed_gem_cdna", "36 µL mixed GEM-RT eluate transferred",
                                  MaterialKind.MOLECULAR, state=cdna.state)
    initial_waste = graph.product("initial_gem_workup", "Workup fractions outside transferred eluate",
                                  MaterialKind.WASTE)
    graph.react("recover_before_expression_split", "Transfer the Post GEM-RT eluate before splitting",
                StepKind.CLEANUP, ((cdna, InputRole.TEMPLATE), (gem_cleanup, InputRole.SELECTION)),
                (recovered_gem, initial_waste), source=division_source)
    graph.discard(initial_waste, "Physical workup fractions excluded from the transferred eluate")
    expression = graph.product("expression_branch", "18 µL expression-library aliquot",
                               MaterialKind.MOLECULAR, state=recovered_gem.state)
    junction = graph.product("junction_branch", "18 µL SRT-junction aliquot",
                             MaterialKind.MOLECULAR, state=recovered_gem.state)
    graph.react("split_branches", "Split the recovered cDNA for expression and junction libraries",
                StepKind.SPLIT, ((recovered_gem, InputRole.TEMPLATE),), (expression, junction),
                changes_molecule=False, source=division_source)
    graph.declare_reviewed_scope((host_rna.id, gem_cleanup.id, "recover_before_expression_split"),
                                  division_source)
    reviewed = ["cell", "rna_polymerase", "transcribe_srt", "bead_primer",
                "reverse_transcriptase", "reverse_transcribe", "split_branches"]
    tso = graph.input("expression_tso", "10x_TSO added back only to expression aliquot", MaterialKind.OLIGO)
    expression_rt = graph.input("expression_rt", "expression-branch reverse transcriptase", MaterialKind.CATALYST)
    switched = graph.product("expression_switched", "TSO-completed expression aliquot", MaterialKind.MOLECULAR,
        state=molecule("Native transcript cDNA class", (CELL, UMI, role("native transcript cDNA"))))
    graph.react("restore_expression_tso", "Add back TSO and complete expression-branch RT", StepKind.TEMPLATE_SWITCHING,
                ((expression, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (expression_rt, InputRole.CATALYST)), (switched,))
    reviewed.extend(("expression_tso", "expression_rt", "restore_expression_tso"))
    silane = graph.input("expression_silane", "DynaBeads MyOne Silane cleanup mix",
                         MaterialKind.SELECTION)
    cleaned = graph.product("expression_cleaned", "Silane-cleaned expression cDNA eluate",
                            MaterialKind.MOLECULAR, state=switched.state)
    residual = graph.product("expression_cleanup_waste", "Excluded Silane wash and workup fractions",
                             MaterialKind.WASTE)
    graph.react("expression_cleanup", "Clean the TSO-completed expression aliquot with Silane beads",
                StepKind.CLEANUP, ((switched, InputRole.TEMPLATE), (silane, InputRole.SELECTION)),
                (cleaned, residual))
    graph.discard(residual, "Excluded cleanup fractions; retained yield and carryover unassigned")
    graph.declare_reviewed_scope(("expression_silane", "expression_cleanup"),
        "Published Cell Methods, Single cell RNA-seq library preparation, explicitly resumes at step D "
        "of 10x Post GEM-RT Cleanup – Silane DynaBeads. Historical kit reference: CG00052 Rev D, step 2.")
    expression_source = ("Published scCC Methods, single cell RNA-seq library preparation and Key Resources; "
                         "10x Chromium 3′ v2 CG00052 Rev D, cDNA Amplification and cleanup")
    amp_stock = graph.input("expression_amp_stock", "Expression cDNA amplification stock",
                            MaterialKind.MOLECULAR, source=expression_source)
    amp_f = graph.product("expression_amp_f", "Forward primer role in cDNA amplification stock",
                          MaterialKind.OLIGO)
    amp_r = graph.product("expression_amp_r", "Reverse primer role in cDNA amplification stock",
                          MaterialKind.OLIGO)
    amp_pol = graph.product("expression_amp_pol", "Polymerase in the same cDNA amplification stock",
                            MaterialKind.CATALYST)
    graph.react("expression_amp_components", "Identify expression amplification stock components",
                StepKind.GENERIC, ((amp_stock, InputRole.TEMPLATE),), (amp_f, amp_r, amp_pol),
                changes_molecule=False, source=expression_source)
    expression_insert = Segment("Native transcript cDNA interval", "XXXX...XXXX", placeholder=True)
    amplified_expression_view = Scene.duplex(
        [CELL, UMI, expression_insert, role("Native opposite PCR end unassigned")],
        on=expression_insert.name,
        unpaired=(CELL.name + "'", UMI.name + "'", "Native opposite PCR end unassigned'"),
        label="INFERRED — endogenous expression amplicon class",
    )
    amplified_expression_view.strand(
        "co-carried material", [role("Possible original strands and other PCR material")],
        label="Separate population. Cleanup recovery unresolved.",
    )
    amplified_expression = graph.product("expression_amp_product", "Amplified native expression cDNA",
                                         MaterialKind.MOLECULAR, state=amplified_expression_view, inferred=True)
    graph.react("expression_amplification", "Amplify the retained expression-branch cDNA",
                StepKind.PCR, ((cleaned, InputRole.TEMPLATE), (amp_f, InputRole.STRUCTURAL),
                               (amp_r, InputRole.STRUCTURAL), (amp_pol, InputRole.CATALYST)),
                (amplified_expression,), source=expression_source,
                geometry=PCRGeometry.unavailable(cleaned.state,
                    reason="The expression-branch source delegates to the v2 kit. "
                           "Actual ordered cDNA amplification primers and occupied sites remain open."))
    amp_beads = graph.input("expression_amp_beads", "SPRIselect cleanup of expression cDNA",
                            MaterialKind.SELECTION, source=expression_source, inferred=True)
    retained_expression = graph.product("expression_amp_retained", "Cleaned expression cDNA for fragmentation",
                                        MaterialKind.MOLECULAR, state=amplified_expression.state)
    amp_waste = graph.product("expression_amp_waste", "Excluded expression cDNA workup fractions",
                             MaterialKind.WASTE)
    graph.react("recover_expression_amp", "Recover amplified expression cDNA using the cited kit cleanup",
                StepKind.CLEANUP, ((amplified_expression, InputRole.TEMPLATE),
                                   (amp_beads, InputRole.SELECTION)),
                (retained_expression, amp_waste), source=expression_source)
    graph.discard(amp_waste, "Excluded SPRIselect fractions; exact recovery remains open.")
    graph.declare_reviewed_scope((amp_stock.id, "expression_amp_components", "expression_amplification",
                                  amp_beads.id, "recover_expression_amp"), expression_source)
    fragmentation_source = ("Published scCC Methods, single cell RNA-seq library preparation; "
                            "10x CG00052 Rev D §§3.1–3.2 historical kit reference")
    cdna_aliquot = graph.product("expression_fragment_input", "Purified cDNA aliquot for fragmentation",
                                 MaterialKind.MOLECULAR, state=retained_expression.state)
    rest = graph.product("expression_fragment_remainder", "Purified cDNA outside the transferred aliquot",
                         MaterialKind.MOLECULAR, state=retained_expression.state)
    aliquot_condition = graph.input("expression_fragment_volume", "Guide-reference 35 µl transfer",
                                    MaterialKind.CONDITION, source=fragmentation_source, inferred=True)
    graph.react("allocate_expression_fragmentation", "Transfer purified cDNA to the fragmentation tube",
                StepKind.SPLIT, ((retained_expression, InputRole.TEMPLATE),
                                 (aliquot_condition, InputRole.CONDITION)), (cdna_aliquot, rest),
                changes_molecule=False, source=fragmentation_source)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 "Amount and fate of cDNA outside the transferred fraction are open."))
    fragment_mix = graph.input("expression_fragment_mix", "Chromium 3′ v2 Fragmentation Mix",
                               MaterialKind.CATALYST, source=fragmentation_source, inferred=True)
    segment = Segment("Retained interval of expression cDNA", "XXXX...XXXX", placeholder=True)
    bead_handle = Segment("Gel-bead Partial Read 1", V2_PARTIAL_READ1, "r1", inferred=True)
    fragments = dA_tailed_scene(
        EndPreparedDuplex(Construct([bead_handle, CELL, UMI, segment]), five_prime_phosphate=None,
                          overhang_inferred=True),
        label="INFERRED — tag-bearing expression cDNA class after end preparation",
    )
    fragments.strand("other fragments", [role("Other cDNA fragments; tag and ends unassigned")])
    prepared = graph.product("expression_prepared_fragments",
                             "Fragmented, end-prepared expression cDNA mixture",
                             MaterialKind.MOLECULAR, state=fragments, inferred=True)
    graph.react("fragment_expression_cdna", "INFERRED — fragment, end-repair and A-tail expression cDNA",
                StepKind.FRAGMENTATION, ((cdna_aliquot, InputRole.TEMPLATE),
                                         (fragment_mix, InputRole.CATALYST)),
                (prepared,), source=fragmentation_source,
                reason="The guide incubates one fragmentation mixture through end repair and A-tailing. "
                       "The selected fragment interval and individual 5′ end states remain open.")
    graph.declare_reviewed_scope((aliquot_condition.id, "allocate_expression_fragmentation",
                                  fragment_mix.id, "fragment_expression_cdna"), fragmentation_source)

    finish_source = ("Published scCC Methods, single cell RNA-seq library preparation; "
                     "10x Chromium 3′ v2 CG00052 Rev D §§3.2–3.6")
    def recover_expression_library(key, label, material, kind, *, library_id=None):
        beads = graph.input(key + "_beads", "SPRIselect for " + label.lower(),
                            MaterialKind.SELECTION, source=finish_source)
        recovered = graph.product(
            library_id or key + "_retained", label,
            MaterialKind.LIBRARY if library_id else MaterialKind.MOLECULAR,
            state=material.state,
        )
        excluded = graph.product(key + "_excluded", "Excluded bead workup fractions", MaterialKind.WASTE)
        graph.react(key, label, kind, ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, excluded), source=finish_source, changes_molecule=False)
        graph.discard(excluded, "Only the selected eluate proceeds. Species-specific recovery is open.")
        graph.declare_reviewed_scope((beads.id, key, recovered.id), finish_source)
        return recovered

    selected = recover_expression_library(
        "expression_pre_ligation_size_select", "Select end-prepared expression fragments on both size boundaries",
        prepared, StepKind.SELECTION,
    )
    adaptor = graph.input("expression_adaptor", "10x Adaptor Mix (220026)",
                          MaterialKind.ADAPTER, state=v2_adaptor_scene(), inferred=True,
                          source=finish_source + "; oligos from " + V2_SOURCE)
    ligase = graph.input("expression_ligase", "DNA Ligase in the v2 Adaptor Ligation Mix",
                          MaterialKind.CATALYST, source=finish_source)
    dA = Segment("insert 3′ dA", "A", inferred=True)
    adaptor_strand = Segment("Adaptor 220026 long strand", V2_ADAPTOR_LONG, "r2", inferred=True)
    ligated_view = molecule("INFERRED — adaptor-ligated expression fragment class",
                            (bead_handle, CELL, UMI, segment, dA, adaptor_strand),
                            junctions=((dA.name, adaptor_strand.name, "inferred ligation"),))
    ligated = graph.product("expression_adapter_ligated", "Adaptor-ligated expression fragments",
                            MaterialKind.MOLECULAR, state=ligated_view, inferred=True)
    graph.react("expression_ligate", "INFERRED — ligate the v2 Adaptor Mix after size selection",
                StepKind.LIGATION,
                ((selected, InputRole.TEMPLATE), (adaptor, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), source=finish_source,
                geometry=AdapterLigationGeometry.known(
                    "cohesive", selected.state, adaptor.state,
                    statement="CG00052 Rev D A-tails the fragments before ligating Adaptor Mix 220026. "
                              "INFERRED: CG000108 Rev A prints that adaptor as the 33-nt Partial Read 2 "
                              "strand paired over 12 nt with a single 3′-T overhang; 5′ terminal "
                              "groups are not stated."))
    graph.declare_reviewed_scope((adaptor.id, ligase.id, "expression_ligate"), finish_source)
    purified = recover_expression_library("expression_post_ligation_cleanup", "Recover the ligation eluate",
                                           ligated, StepKind.CLEANUP)
    common = graph.input("expression_si_primer", "v2 SI-PCR Primer (220111)",
                         MaterialKind.OLIGO, inferred=True, source=V2_SOURCE,
                         state=Construct((Segment("SI-PCR Primer 220111", V2_SI_PCR_PRIMER, "p5", inferred=True),),
                                         name="SI-PCR Primer 220111"))
    index = graph.input("expression_i7_primer", "Chromium i7 Sample Index primer; member not reported",
                        MaterialKind.OLIGO, inferred=True, source=V2_SOURCE, state=v2_index_primer())
    mix = graph.input("expression_index_mix", "v2 Amplification Master Mix",
                      MaterialKind.CATALYST, source=finish_source)
    expression_final = Construct([
        Segment("P5 and Read 1 addition", V2_SI_PCR_PRIMER[:-len(V2_PARTIAL_READ1) + 9], "p5", inferred=True),
        *purified.state.strands["molecule"].segs,
        Segment("i7 sample index (copy)", "N" * 8, "cbc", placeholder=True, inferred=True,
                feature=EXPRESSION_INDEX.feature),
        Segment("P7 (copy)", V2_P7_RC, "p7", inferred=True),
    ], name="INFERRED scCC 10x v2 expression library")
    indexed = graph.product("expression_indexed", "Indexed expression library before final size selection",
                            MaterialKind.MOLECULAR, state=expression_final, inferred=True)
    graph.react("expression_index_pcr", "INFERRED — index and amplify the recovered expression fragments",
                StepKind.PCR,
                ((purified, InputRole.TEMPLATE), (common, InputRole.STRUCTURAL),
                 (index, InputRole.STRUCTURAL), (mix, InputRole.CATALYST)),
                (indexed,), source=finish_source,
                geometry=PCRGeometry.exact(
                    expression_final,
                    PCRPrimer("SI-PCR Primer 220111", V2_SI_PCR_PRIMER, anneal_nt=13, inferred=True),
                    PCRPrimer("Chromium i7 Sample Index primer", v2_index_primer().top(),
                              anneal_nt=len(V2_I7_ARM), inferred=True),
                    statement="INFERRED CG000108 Rev A v2 primers. SI-PCR Primer 220111 pairs with the "
                              "gel-bead Partial Read 1; the i7 primer arm pairs with the Adaptor 220026 "
                              "strand. The guide varies cycle count with amplified cDNA amount."))
    graph.declare_reviewed_scope((common.id, index.id, mix.id, "expression_index_pcr"), finish_source)
    expression_library = recover_expression_library(
        "expression_post_index_size_select", "Recover the indexed expression library by two-sided size selection",
        indexed, StepKind.SELECTION, library_id="expression_library",
    )
    graph.sequence(expression_library, SequencingPlan(limitation=
                   "Expression library sequenced on HiSeq 2500 or NovaSeq; linked to the scCC branch "
                   "by cell barcode. Run lengths and the i7 member are not reported."))
    junction_forward = graph.input("srt_enrich_forward",
        "Bio_Illumina_Seq1_scCC_10X_3xPT (5′ phosphate, internal biotin-dT, three 3′ phosphorothioates)",
        MaterialKind.OLIGO,
        state=Construct((Segment("Bio_Illumina_Seq1_scCC_10X_3xPT", ENRICH_FORWARD),)))
    junction_reverse = graph.input("srt_enrich_reverse",
        "Bio_Long_PB_LTR_3xPT (5′ phosphate, internal biotin-dT, three 3′ phosphorothioates)",
        MaterialKind.OLIGO,
        state=Construct((Segment("Bio_Long_PB_LTR_3xPT", ENRICH_REVERSE),)))
    junction_polymerase = graph.input("srt_enrich_polymerase", "Kapa HiFi HotStart ReadyMix", MaterialKind.CATALYST)
    enrich_source = "Published Cell STAR Methods, single-cell self-reporting transcript amplification, JATS line 230"
    junction_program = graph.input(
        "srt_enrich_program", "98 °C for 3 min, then 20–22 cycles of 98 °C for 20 s, 67 °C "
        "for 30 s and 72 °C for 5 min, then 72 °C for 10 min and hold at 4 °C",
        MaterialKind.CONDITION, source=enrich_source,
    )
    linear = enrichment_amplicon()
    junction_view = fragment_duplex(linear)
    amplicon = graph.product("junction_amplicon", "Phosphorylated internally biotinylated SRT amplicons",
                             MaterialKind.MOLECULAR, state=junction_view)
    graph.react("amplify_junction", "Amplify the SRT junction from 9 µl RT product with the two phosphorylated biotinylated primers", StepKind.PCR,
                ((junction, InputRole.TEMPLATE), (junction_forward, InputRole.STRUCTURAL),
                 (junction_reverse, InputRole.STRUCTURAL), (junction_polymerase, InputRole.CATALYST),
                 (junction_program, InputRole.CONDITION)), (amplicon,),
                geometry=PCRGeometry.unavailable(junction.state, reason="Original Table S4 publishes both primers; their source-exact cDNA binding geometry has not yet been assembled in this graph."))
    reviewed.extend(("srt_enrich_forward", "srt_enrich_reverse", "srt_enrich_polymerase", "amplify_junction"))
    cleanup_beads = graph.input("junction_enrich_cleanup_beads", "0.6× AMPure XP",
                                MaterialKind.SELECTION, source=enrich_source)
    purified_amplicon = graph.product("junction_enrich_eluate", "Recovered SRT amplicons",
                                      MaterialKind.MOLECULAR, state=amplicon.state)
    cleanup_waste = graph.product("junction_enrich_cleanup_waste", "Excluded PCR cleanup fractions",
                                  MaterialKind.WASTE)
    graph.react("junction_enrich_cleanup", "Recover amplified SRT cDNA before circularization",
                StepKind.CLEANUP, ((amplicon, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
                (purified_amplicon, cleanup_waste), changes_molecule=False, source=enrich_source)
    graph.discard(cleanup_waste, "Physical 0.6× bead cleanup fractions.")
    graph.declare_reviewed_scope((junction_program.id, cleanup_beads.id, "junction_enrich_cleanup"),
                                 enrich_source)
    circle_ligase = graph.input("circle_ligase", "Nextera Mate Pair Circularization Ligase, 1 nM final in Circularization Buffer (300 fmol DNA in 300 µl, 30 °C for 12–16 h)",
                                MaterialKind.CATALYST)
    circle_view = MolecularState(
        "Closure of the SRT duplex shown on one strand",
        tuple(circle_rows(linear, "Ligation joins the terminal-repeat arm to the forward arm")),
    )
    circle = graph.product("circle", "circular SRT amplicon", MaterialKind.MOLECULAR,
                           state=circle_view, inferred=True)
    graph.react("circularize", "Circularize the SRT amplicon", StepKind.CIRCULARIZATION,
                ((purified_amplicon, InputRole.TEMPLATE), (circle_ligase, InputRole.CATALYST)), (circle,),
                geometry=CircularizationGeometry.known(
                    "double-strand intramolecular ligation",
                    statement="The SRT branch circularizes its amplicon before exonuclease selection."))
    exonuclease = graph.input("exonuclease", "linear-DNA exonuclease",
                              MaterialKind.CATALYST)
    cleaned = graph.product("clean_circle", "exonuclease-resistant SRT circles",
                            MaterialKind.MOLECULAR, state=circle.state)
    linear_waste = graph.product("linear_waste", "digested linear DNA", MaterialKind.MOLECULAR)
    graph.react("remove_linear", "Remove residual linear DNA (Nextera Mate Pair exonuclease step)", StepKind.DIGESTION,
                ((circle, InputRole.TEMPLATE), (exonuclease, InputRole.CATALYST)),
                (cleaned, linear_waste))
    graph.mark_terminal(Terminal(linear_waste.id, Disposition.UNRESOLVED,
        "Exonuclease digests linear DNA, but this graph does not resolve the physical partition "
        "of hydrolysis products at subsequent bead capture and washing."))
    shear = graph.input("shear_condition", "Covaris E220 shearing: peak power 200, duty factor 20%, 200 cycles/burst, 40 s at 6 °C", MaterialKind.CONDITION)
    insert = selected_circle_fragment(linear)
    fragments = graph.product("junction_fragments", "Selected shear fragment crossing the circle closure",
                              MaterialKind.MOLECULAR, state=fragment_duplex(insert), inferred=True)
    graph.react("shear", "Shear the circularized product on a Covaris E220", StepKind.FRAGMENTATION,
                ((cleaned, InputRole.TEMPLATE), (shear, InputRole.CONDITION)), (fragments,))
    capture = graph.input("capture_probe", "streptavidin-coated magnetic beads binding the internal biotin of the enrichment primers", MaterialKind.SELECTION)
    captured = graph.product("captured_junction", "captured insertion-junction fragments",
                             MaterialKind.MOLECULAR, state=fragments.state)
    uncaptured = graph.product("uncaptured", "uncaptured circle fragments", MaterialKind.WASTE)
    graph.react("capture_junction", "Capture the biotinylated junction-bearing fragments on streptavidin beads",
                StepKind.AFFINITY_CAPTURE,
                ((fragments, InputRole.TEMPLATE), (capture, InputRole.SELECTION)),
                (captured, uncaptured))
    graph.discard(uncaptured, "does not carry the selected SRT junction")
    reviewed.extend(("circle_ligase", "circularize", "exonuclease", "remove_linear",
                     "shear_condition", "shear", "capture_probe", "capture_junction"))
    endrepair = graph.input("end_repair_enzyme", "end-repair enzyme mixture", MaterialKind.CATALYST)
    blunt = fragment_duplex(insert)
    repaired = graph.product("repaired_junction", "End-repaired captured junction fragments",
                             MaterialKind.MOLECULAR, state=blunt, inferred=True)
    graph.react("end_repair", "INFERRED — blunt ends after on-bead repair", StepKind.END_REPAIR,
                ((captured, InputRole.TEMPLATE), (endrepair, InputRole.CATALYST)), (repaired,))
    for suffix, label, buffer_name in (
        ("bwb", "Wash captured beads four times with BWB", "Bead Wash Buffer"),
        ("rsb", "Wash captured beads twice with RSB", "Resuspension Buffer"),
    ):
        wash_buffer = graph.input(f"end_repair_{suffix}_buffer", buffer_name, MaterialKind.CONDITION)
        retained = graph.product(f"end_repair_{suffix}_retained", "Washed repaired DNA on beads",
                                 MaterialKind.MOLECULAR, state=blunt, inferred=True)
        waste = graph.product(f"end_repair_{suffix}_waste", "Removed wash solution", MaterialKind.WASTE)
        graph.react(f"end_repair_{suffix}_wash", label, StepKind.CLEANUP,
                    ((repaired, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)), (retained, waste))
        graph.discard(waste, "Separated wash fractions.")
        reviewed.extend((wash_buffer.id, f"end_repair_{suffix}_wash"))
        repaired = retained
    tailase = graph.input("tailing_enzyme", "A-tailing enzyme mixture", MaterialKind.CATALYST)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None,
                                                  overhang_inferred=True),
                                  label="Selected A-tailed junction-fragment duplex")
    tailed = graph.product("tailed_junction", "A-tailed captured junction fragments",
                           MaterialKind.MOLECULAR, state=tailed_view, inferred=True)
    graph.react("a_tail", "INFERRED — opposing 3′ dA ends after on-bead tailing", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailase, InputRole.CATALYST)), (tailed,))
    adapters = graph.input("custom_adapters", "1 µl preannealed scCC_P5_adapter + scCC_P7_adapter (95 °C 5 min, 70 °C 15 min, 1% ramp to 25 °C) used in place of the kit DNA Adaptor Index", MaterialKind.ADAPTER, state=custom_adapter_scene())
    ligase = graph.input("adapter_ligase", "Nextera Mate Pair on-bead adapter ligase", MaterialKind.CATALYST)
    tagged = graph.product("adapter_tagged_junction", "custom-adapter-tagged junction fragments", MaterialKind.MOLECULAR, state=captured_adapter_end(insert), inferred=True)
    graph.react("ligate_custom_adapters", "INFERRED — join the custom scCC adapter to an A-tailed end", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (tagged,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapters.state,
                    statement="Cell Table S4 and author protocol steps 55–58 establish the adapter arms, the A-tailed "
                              "substrate class, and ligation. The paired 3′ T and local dA-to-P7 bond are derived."))
    reviewed.extend(("end_repair_enzyme", "end_repair", "tailing_enzyme", "a_tail", "custom_adapters", "adapter_ligase", "ligate_custom_adapters"))
    # The sample index is on the scCC_P7_adapter; this PCR adds none.
    forward = graph.input("junction_forward", "scCC_P5_primer", MaterialKind.OLIGO,
        state=Construct((Segment("scCC_P5_primer", "AATGATACGGCGACCACCGAGATC", "p5"),)), source=source + " Table S4")
    reverse = graph.input("junction_reverse", "scCC_P7_primer", MaterialKind.OLIGO,
        state=Construct((Segment("scCC_P7_primer", "CAAGCAGAAGACGGCATACGAGAT", "p7"),)), source=source + " Table S4")
    mix = graph.input("junction_polymerase", "Enhanced PCR Mix", MaterialKind.CATALYST)
    final = junction_endpoint(insert)
    amp = graph.product("junction_amplicon_final", "Inferred PCR product with both custom adapter arms",
                         MaterialKind.MOLECULAR, state=final)
    graph.react("junction_pcr", "Amplify bead-bound library with scCC P5/P7 primers, 15 cycles",
                StepKind.PCR, ((tagged, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                              (reverse, InputRole.STRUCTURAL), (mix, InputRole.CATALYST)), (amp,),
                geometry=PCRGeometry.unavailable(tagged.state,
                    reason="Exact Table S4 primer states are supplied, but the custom-adapter "
                           "ligation model checks one local end. The occupied opposite end and complete PCR template remain unassigned. PCR adds no sample index."))
    spri = graph.input("junction_final_spri", "0.7× AMPure XP beads", MaterialKind.SELECTION)
    library = graph.product("junction_library", "scCC insertion-junction sequencing library",
                            MaterialKind.LIBRARY, state=final)
    waste = graph.product("junction_final_waste", "unbound final-PCR cleanup fraction", MaterialKind.WASTE)
    graph.react("junction_final_cleanup", "Transfer PCR supernatant; 0.7× AMPure; elute 25 µL",
                StepKind.CLEANUP, ((amp, InputRole.TEMPLATE), (spri, InputRole.SELECTION)), (library, waste))
    graph.discard(waste, "removed in the final 0.7× AMPure cleanup")
    graph.sequence(library, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=tuple(row.read for row in READ_SPECS),
        unplaced_reads=(next(row for row in READ_SPECS if row.read == "Index 2 (i5)"),),
        limitation="Table S4 and the published read directions support the displayed productive "
        "junction class. Exact shearing endpoints, reciprocal adapter sealing, the BP14 footprint "
        "and run-cycle counts remain open.",
    ))
    reviewed.extend(("junction_forward", "junction_reverse", "junction_polymerase", "junction_pcr",
                     "junction_amplicon_final", "junction_final_spri", "junction_final_cleanup", "junction_library"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _sccc_graph(DEFINITION)


def _sccc():
    return chain(population_state('cell carrying self-reporting transposons',(role("TF-directed piggyBac transposase"),),(role("integrated SRT"),)), (
        ("Transcribe through the SRT terminal repeat into flanking genomic DNA",
         molecule("self-reporting RNA", (role("reporter transcript"),
                                          role("transposon terminal repeat"),
                                          role("genomic insertion flank"), role("poly(A)"))),
         "Removing the transposon's polyadenylation signal makes the insertion junction part of the RNA 3′ UTR."),
        ("Run droplet RT, recover the eluate and split it",
         molecule("SRT cDNA", (CELL, UMI, role("insertion-flank cDNA"),
                                role("terminal-repeat cDNA"))),
         "One aliquot becomes the expression library; the other is amplified specifically for SRT transcripts."),
        ("Circularize the SRT amplicon, remove linear DNA and shear",
         molecule("junction-proximal fragment", (CELL, UMI,
                                                  role("genomic insertion flank"),
                                                  role("terminal repeat"))),
         "Circularization moves the 3′ cell barcode and UMI next to the transposon–genome junction before short-read library construction."),
        ("Capture the junction-bearing branch and add custom Illumina adapters",
         molecule("scCC library", (role("custom P5 end"), CELL, UMI,
                                    role("insertion flank"), role("terminal repeat"),
                                    role("custom P7 end"))),
         "The shared droplet barcode joins insertion sites to the separately sequenced transcriptome."),
    ))

d = DEFINITION
FINAL_LIBRARY = junction_endpoint(selected_circle_fragment(enrichment_amplicon()))
AUTHOR_PROTOCOL = "https://dx.doi.org/10.17504/protocols.io.xwifpce"
OLIGOS = (
    "<b>Biotinylated junction primer</b> — 5′-/5Phos/ACACTCTTTCCC/iBiodT/ACACGACGCTCTTCCGA*T*C*T-3′",
    "<b>Biotinylated piggyBac primer</b> — 5′-/5Phos/GCGTCAATTTTACGCAGAC/iBiodT/ATCTTTC*T*A*G-3′",
    "<b>scCC P5 adapter</b> — 5′-AATGATACGGCGACCACCGAGATCTTCACTCATTCCACACGACTCCTTGCCAGTCTC*T-3′",
    "<b>scCC P7 adapter</b> — 5′-/5Phos/GAGACTGGCAAGTACACGTCGCACTCACCATGA[index]ATCTCGTATGCCGTCTTCTGCTTG-3′",
    "<b>scCC P5 PCR primer</b> — 5′-AATGATACGGCGACCACCGAGATC-3′",
    "<b>scCC P7 PCR primer</b> — 5′-CAAGCAGAAGACGGCATACGAGAT-3′",
    "<b>scCC custom Read 2 primer</b> — 5′-CGTGTAGGGAAAGAGTGTGCGTCAATTTTACGCAGACTATCTTTCTAG-3′",
    "<b>scCC custom Index 1 primer</b> — 5′-GAGACTGGCAAGTACACGTCGCACTCACCATGA-3′",
)
SOURCE_READS = (
    SourceRead("Read 1", None, "standard Illumina BP10 primer; 10x cell barcode and UMI of the self-reporting transcript", "extract"),
    SourceRead("Index 1 (i7)", None, "custom scCC_CustomIndex1 primer; sample index carried on the scCC_P7 adapter", "demultiplex"),
    SourceRead("Index 2 (i5)", None, "standard Illumina BP14 primer; reads into the piggyBac terminal repeat (GCGTCAAT) and so reports successful circularization; a fallback demultiplexing read", "technical"),
    SourceRead("Read 2", None, "custom scCC_PB_CustomRead2 primer annealing at the end of the piggyBac 5′ TR; begins GGTTAA (TR end plus TTAA insertion-site tetramer), then genomic sequence", "extract_then_include"),
)
READ_SPECS = tuple(read.spec() for read in SOURCE_READS)
SPEC = SimpleNamespace(
    READ_SPECS=READ_SPECS,
    TITLE=d.title,
    NOTES=d.notes,
    SOURCE=(f'Defining source: <a href="https://doi.org/{d.doi}">{d.citation}</a>; '
            f'author <a href="{AUTHOR_PROTOCOL}">single-cell calling-cards library protocol</a>.'),
    SUMMARY=d.summary,
    CAVEAT="INFERRED — Table S4 and the author protocol support the local 3′ T/A adapter join. The readout follows one productive fragment retaining both primer sites across circle closure. Reciprocal adapter sealing and native cut positions remain unassigned.",
    FINAL_LIBRARY=FINAL_LIBRARY,
    SEQ_PRIMERS=SEQ_PRIMERS,
    FINAL_CAPTION=d.endpoint,
    SEQUENCING_INTRO=d.endpoint,
    READ_LENGTHS=None,
    SEQUENCING_ENDING=d.endpoint,
    SEQUENCING_UNAVAILABLE="Article Methods (sequencing and analysis: scCC libraries) and the author protocol give the run layout shown below: NextSeq 500, v2 cartridge, 50% PhiX, standard BP10/BP14 for Read 1 and Index 2 and the two custom Table S4 primers for Read 2 and Index 1. The run-cycle counts and BP14 footprint remain unassigned. The sample index remains variable.",
    workflow=_sccc,
    oligos=lambda: OLIGOS,
)
SPEC.protocol_graph = protocol_graph
globals().update(vars(SPEC))
