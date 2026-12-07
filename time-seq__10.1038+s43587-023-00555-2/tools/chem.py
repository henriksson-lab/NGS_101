"""Protocol-owned source, oligos, workflow and reaction graph."""
import illumina as il
import nextera as nx
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
from circular import CircularizationGeometry
from endprep import ThreePrimeOverhangAdapter, ligation_product_scene, react_dA_tail_then_ligate, repair_and_dA_tail
from protocol_model import closed_circle, molecule, role
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)
from accuracy_protocols import _workflow

TIME_B_PREFIX = "TGGGTGGAGGGTGG"

TIME_BARCODE = "AAAGA"                 # TS301, one published representative

TIME_TN5_REVERSE = "/5Phos/CTGTCTCTTATACACATCT"

TIME_METHYLATED_A = "T/iMe-dC/GT/iMe-dC/GG/iMe-dC/AG/iMe-dC/GT/iMe-dC/AGATGTGTATAAGAGA/iMe-dC/AG"

TIME_B_TS301 = TIME_B_PREFIX + TIME_BARCODE + nx.ME

TIME_B_TS302 = TIME_B_PREFIX + "AAGTA" + nx.ME   # second published member, used for sample B

TIME_BLOCK_B = "CTGTCTCTTATACACATCTHHHHHCCACCCTCCACCCA"

TIME_BLOCK_A = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"

TIME_N501 = "AATGATACGGCGACCACCGAGATCTACACTAGATCGCTCGTCGGCAGCGTC"

TIME_N701 = "CAAGCAGAAGACGGCATACGAGATTCGCCTTAAAGCAGTGGTATCAACGCAGATCTGGGTGGAGGGTGG"

TIME_I5 = "TAGATCGC"

TIME_I7 = "TCGCCTTA"

TIME_CUSTOM_R2 = "AAGCAGTGGTATCAACGCAGATC" + TIME_B_PREFIX

TIME_CUSTOM_I1 = revcomp(TIME_CUSTOM_R2)


def _time_library():
    lib = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("i5 (N501)", TIME_I5, "cbc",
            feature=feature("pool_index_i5", "sample_index", "whitelist",
                            whitelist="TIME-seq Supplementary Table 5 indexed PCR primers")),
        Segment("S5", nx.S5, "s5"), Segment("left mosaic end", nx.ME, "me"),
        role("bisulfite-converted captured insert"),
        Segment("right mosaic end reverse complement", nx.ME_RC, "me"),
        Segment("Tn5 sample barcode reverse complement", revcomp(TIME_BARCODE), "cbc",
            feature=feature("tn5_sample_barcode", "inline_barcode", "whitelist",
                            whitelist="TIME-seq Supplementary Table 5 TS301–TS364")),
        Segment("B-adaptor prefix reverse complement", revcomp(TIME_B_PREFIX)),
        Segment("custom sequencing handle reverse complement",
            revcomp("AAGCAGTGGTATCAACGCAGATC"), "r2"),
        Segment("i7 reverse complement (N701)", revcomp(TIME_I7), "cbc",
            feature=feature("pool_index_i7", "sample_index", "whitelist",
                            whitelist="TIME-seq Supplementary Table 5 indexed PCR primers")),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="TIME-seq final library")
    primers = (sp.NEXTERA["R1"],
               sp.custom("Index 1 (i7)", "TIME-seq custom Index 1", TIME_CUSTOM_I1,
                         "Griffin et al. Supplementary Table 5"),
               sp.NEXTERA["I2"],
               sp.custom("Read 2", "TIME-seq custom Read 2", TIME_CUSTOM_R2,
                         "Griffin et al. Supplementary Table 5"))
    errors = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if errors:
        raise ValueError("TIME-seq final library: " + "; ".join(errors))
    return lib, primers


def workflow() -> Workflow:
    dna = molecule("sample genomic DNA", (role("genomic DNA"),))
    tagged = molecule("sample-indexed tagmentation product", (
        role("methylated A adapter"), role("genomic fragment"),
        role("5-nt Tn5 sample barcode", tag="cbc",
             molecular_feature=feature("tn5_sample_barcode", "inline_barcode", "whitelist",
                                       whitelist="TIME-seq Supplementary Table 5 TS301–TS364")),
        role("B adapter")),
        junctions=(("methylated A adapter", "genomic fragment", "Tn5 strand transfer"),
                   ("genomic fragment", "5-nt Tn5 sample barcode", "Tn5 strand transfer")))
    pooled = molecule("pooled indexed DNA", (role("many Tn5-barcoded samples"),))
    captured = molecule("hybrid-captured pool", (role("biotin-RNA bait"), role("target loci")))
    converted = molecule("bisulfite-converted captured DNA", (role("converted target loci"),))
    return _workflow(dna, (
        ("Tagment each sample with methylated A and indexed B transposomes", tagged,
         "The 5-nt B-adapter barcode identifies the sample before pooling."),
        ("Pool samples and perform methylated end repair", pooled,
         "5-methyl-dCTP replaces dCTP so adapter cytosines survive bisulfite treatment."),
        ("Hybridize biotinylated RNA baits and enrich target loci", captured,
         "Capture occurs before bisulfite conversion."),
        ("Bisulfite-convert the captured DNA", converted,
         "Unmethylated cytosines become uracils while protected methylcytosines remain."),
        ("PCR with indexed P5 and P7 primers", molecule("final TIME-seq library", (
            role("P5/i5 end"), role("converted captured insert"), role("Tn5 sample barcode"),
            role("P7/i7 end"))),
         "Pool indices and the internal Tn5 barcode support two-level demultiplexing."),
    ))


FINAL_LIBRARY, SEQ_PRIMERS = _time_library()
TITLE = 'TIME-seq — tagmentation-based indexing for methylation sequencing'
NOTES = '01_time_seq.html'
SOURCE = '<a href="https://doi.org/10.1038/s43587-023-00555-2">Griffin et al., <i>Nature Aging</i> (2024)</a>, Supplementary Information and Supplementary Table 5.'
SUMMARY = ('Read 2 identifies the original sample through the five-base barcode that '
           'bisulfite-resistant Tn5 adapters added before the opening pool was assembled. '
           'Read 1 reports converted genomic DNA. Later PCR indexes identify the pool.')
CAVEAT = ('The displayed B-adapter uses published representative TS301; the paper publishes 64 alternative 5-nt sample indexes. '
          'N501 and N701 are drawn as representatives of the published N501–N506 and N701–N704 pool-index primers; '
          'pool-to-index assignments are study specific. '
          'SOURCE DISCREPANCY — Supplementary Table 5, sheet “Hyb Blocking Oligos”, lists the “Adaptor A Blocking Oligo” as '
          'CTGTCTCTTATACACATCTCCGAGCCCACGAGAC, the reverse complement of the Nextera Tn5ME-B arm GTCTCGTGGGCTCGG plus the '
          'mosaic end, whereas TIME-seq methylated adaptor A (same table, sheet “TIME-Seq TN5 Adaptors”) carries the TCGTCGGCAGCGTC arm; '
          'only its 19-nt mosaic-end part is complementary to adaptor A. The adaptor B blocker is the exact B-adaptor reverse complement '
          '(HHHHH opposite DDDDD). The model transcribes the blocker as published, uses it only as a hybridization input, and does not '
          'infer which sequence was intended or how well it blocks adaptor A. Minor table inconsistencies: the P5 primer structure row shows a '
          '7-N i5 placeholder under an “i5 Index (8-nt)” header while every listed N50x index has 8 nt (the model uses 8), and the adaptor B '
          'structure row labels its 14-nt TGGGTGGAGGGTGG prefix “Adaptor A”. '
          'Tagmentation fragments carrying the same adaptor at both ends have an unresolved fate; no inspected source removes them.')
READ_LENGTHS = {'Read 1': 145, 'Index 1 (i7)': 8, 'Index 2 (i5)': 8, 'Read 2': 5}
SHOW_READ_CONTENT = True
FINAL_CAPTION = 'The internal five-base Tn5 barcode identifies the pre-pooling sample; i5 and i7 identify the PCR pool. TS301 is drawn as one published representative.'
SEQUENCING_INTRO = 'Read 2 and Index 1 use the two published custom sequencing primers; Read 1 and Index 2 use the matching Nextera sites. The economical run described in the Supplementary Information uses 145–153 Read 1 cycles, 8 i7 cycles, optional 8 i5 cycles and 5 Read 2 cycles; this view uses the 145-cycle Read 1 endpoint.'
def oligos():
    return (f'<p><b>Tn5 reverse</b>: 5′-{TIME_TN5_REVERSE}-3′</p>', f'<p><b>Methylated adaptor A</b>: 5′-{TIME_METHYLATED_A}-3′</p>', f'<p><b>Indexed adaptor B, TS301</b>: 5′-{TIME_B_TS301}-3′</p>', f'<p><b>Adaptor B blocking oligo</b>: 5′-{TIME_BLOCK_B}-3′</p>', f'<p><b>Adaptor A blocking oligo</b>: 5′-{TIME_BLOCK_A}-3′</p>', f'<p><b>Indexed PCR primer N501</b>: 5′-{TIME_N501}-3′</p>', f'<p><b>Indexed PCR primer N701</b>: 5′-{TIME_N701}-3′</p>', f'<p><b>Custom Read 2 sequencing primer</b>: 5′-{TIME_CUSTOM_R2}-3′</p>', f'<p><b>Custom Index 1 sequencing primer</b>: 5′-{TIME_CUSTOM_I1}-3′</p>')

def protocol_graph():
    library = FINAL_LIBRARY
    primers = SEQ_PRIMERS
    source = ("Griffin et al., Nature Aging (2024), Supplementary Information and "
              "Supplementary Table 5; doi:10.1038/s43587-023-00555-2")
    graph = ProtocolGraph("TIME-seq", authority=source)
    batch = graph.input(
        "sample_batch", "batch of genomic-DNA samples",
        MaterialKind.BIOLOGICAL,
        state=molecule("sample genomic DNA batch", (role("independent genomic-DNA samples"),)),
        primary=True)
    sample_a = graph.product("sample_a", "representative genomic-DNA sample A",
                             MaterialKind.MOLECULAR, state=batch.state)
    sample_b = graph.product("sample_b", "representative genomic-DNA sample B",
                             MaterialKind.MOLECULAR, state=batch.state)
    graph.react("separate_samples", "Keep samples separate for Tn5 indexing",
                StepKind.SPLIT, ((batch, InputRole.TEMPLATE),), (sample_a, sample_b),
                changes_molecule=False)
    reviewed = ["sample_batch", "separate_samples"]

    def tagment(prefix: str, sample, barcode_label: str, adaptor_b: str, member: str):
        adapters = graph.input(
            prefix + "_adapters",
            "Tn5 reverse annealed separately to methylated adaptor A and indexed adaptor B " + member
            + " (" + barcode_label + ")",
            MaterialKind.ADAPTER, state=(TIME_TN5_REVERSE, TIME_METHYLATED_A, adaptor_b),
            source=source + " (Supplementary Table 5, TIME-Seq TN5 Adaptors; Supplementary Note II)")
        tn5 = graph.input(
            prefix + "_tn5",
            "in-house Tn5 loaded with these adaptors, 2× TD buffer, 55 °C 15 min; STOP buffer 55 °C 5 min ("
            + barcode_label + ")", MaterialKind.CATALYST)
        tagged = graph.product(
            prefix + "_tagged", barcode_label + " tagmented genomic DNA",
            MaterialKind.MOLECULAR,
            state=molecule("sample-indexed tagmentation product", (
                role("methylated A adapter"), role("genomic fragment"),
                role("5-nt Tn5 sample barcode", tag="cbc",
                     molecular_feature=feature(
                         "tn5_sample_barcode", "inline_barcode", "whitelist",
                         whitelist="TIME-seq Supplementary Table 5 TS301–TS364")),
                role("B adapter"))))
        same_adaptor = graph.product(prefix + "_same_adaptor", barcode_label
                               + " possible A/A and B/B tagmentation fragments",
                               MaterialKind.MOLECULAR, inferred=True)
        graph.react(
            prefix + "_tagment", "Tagment " + barcode_label + " with its indexed B transposome",
            StepKind.TAGMENTATION,
            ((sample, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
             (tn5, InputRole.CATALYST)), (tagged, same_adaptor))

        reviewed.extend((prefix + "_adapters", prefix + "_tn5", prefix + "_tagment"))
        return tagged, same_adaptor

    tagged_a, other_a = tagment("a", sample_a, "sample A", TIME_B_TS301, "TS301")
    tagged_b, other_b = tagment("b", sample_b, "sample B", TIME_B_TS302, "TS302")
    pooled = graph.product(
        "pooled_samples", "pooled pre-indexed TIME-seq DNA",
        MaterialKind.MOLECULAR,
        state=molecule("pooled indexed DNA", (
            role("many Tn5-barcoded samples; possible same-adapter fragments"),)))
    lambda_dna = graph.input(
        "lambda_spike", "100 ng unmethylated lambda DNA tagmented with each pool (conversion-efficiency control)",
        MaterialKind.MOLECULAR,
        state=molecule("tagmented lambda DNA", (role("unmethylated lambda fragments"),)),
        source=source + " (Methods, TIME-seq library preparation)")
    graph.react("pool_samples", "Pool samples after Tn5 barcode installation",
                StepKind.POOL,
                ((tagged_a, InputRole.TEMPLATE), (other_a, InputRole.TEMPLATE),
                 (tagged_b, InputRole.TEMPLATE), (other_b, InputRole.TEMPLATE),
                 (lambda_dna, InputRole.SPIKE_IN)),
                (pooled,), changes_molecule=False)
    pool_column = graph.input(
        "pool_column", "Zymo DNA binding buffer (118 µL/sample) and Clean & Concentrator-25 column, 41 µL elution",
        MaterialKind.SELECTION)
    pooled_clean = graph.product("pooled_clean", "column-purified tagmented pool",
                                 MaterialKind.MOLECULAR, state=pooled.state)
    pool_flow = graph.product("pool_flowthrough", "Tn5, STOP buffer and column washes",
                              MaterialKind.WASTE)
    graph.react("pool_cleanup", "Purify each stopped pool on a column", StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (pool_column, InputRole.SELECTION)),
                (pooled_clean, pool_flow), changes_molecule=False)
    graph.discard(pool_flow, "denatured transposase, buffer and unbound material removed by the column")
    reviewed.extend(("lambda_spike", "pool_samples", "pool_column", "pool_cleanup"))

    repair = graph.input("methylated_repair_enzymes",
                         "Klenow fragment (3′→5′ exo−), NEBuffer 2, 37 °C 30 min",
                         MaterialKind.CATALYST)
    methylated_dctp = graph.input("methylated_dctp",
                                  "5 mM dNTP mix with 5-methyl-dCTP replacing dCTP",
                                  MaterialKind.MOLECULAR)
    repaired = graph.product("repaired_pool", "methylated-end-repaired indexed DNA pool",
                             MaterialKind.MOLECULAR,
                             state=molecule("Klenow-treated pooled DNA", (
                                 role("end-repaired, preindexed sample fragments"),
                                 role("Possible same-adapter fragments and independent control DNA"),
                             )))
    graph.react("methylated_end_repair", "Perform methylated end repair",
                StepKind.END_REPAIR,
                ((pooled_clean, InputRole.TEMPLATE), (methylated_dctp, InputRole.STRUCTURAL),
                 (repair, InputRole.CATALYST)), (repaired,))
    repair_column = graph.input(
        "repair_column", "Clean & Concentrator-25 column, double elution, SpeedVac to 5 µL",
        MaterialKind.SELECTION)
    repaired_clean = graph.product("repaired_clean", "purified, concentrated end-repaired pool",
                                   MaterialKind.MOLECULAR, state=repaired.state)
    repair_flow = graph.product("repair_flowthrough", "Klenow reaction components and column washes",
                                MaterialKind.WASTE)
    graph.react("repair_cleanup", "Purify and concentrate the end-repaired pool", StepKind.CLEANUP,
                ((repaired, InputRole.TEMPLATE), (repair_column, InputRole.SELECTION)),
                (repaired_clean, repair_flow), changes_molecule=False)
    graph.discard(repair_flow, "enzyme, nucleotides and buffer removed by the column")
    baits = graph.input("biotin_rna_baits",
                        "750 ng in-house biotin-16-UTP IVT RNA baits (target-set specific, Supplementary Table 5)",
                        MaterialKind.OLIGO)
    blockers = graph.input(
        "hyb_blockers", "TIME-seq adaptor A and adaptor B hybridization blocking oligos (0.6 µL of 100 µM)",
        MaterialKind.OLIGO, state=(TIME_BLOCK_A, TIME_BLOCK_B),
        source=source + " (Supplementary Table 5, Hyb Blocking Oligos)")
    cot1 = graph.input(
        "hyb_conditions", "mouse or human Cot-1 DNA; 95 °C 5 min denaturation; SSPE/Denhardt's/SDS/EDTA, SUPERase•In, 65 °C 4 h",
        MaterialKind.CONDITION)
    hybrids = graph.product(
        "bait_hybrids", "DNA hybridized to biotinylated target baits",
        MaterialKind.MOLECULAR,
        state=molecule("target-bait hybrids", (role("biotin-RNA bait"), role("target loci"))))
    graph.react("bait_hybridization", "Hybridize biotinylated RNA baits",
                StepKind.HYBRIDIZATION,
                ((repaired_clean, InputRole.TEMPLATE), (baits, InputRole.STRUCTURAL),
                 (blockers, InputRole.STRUCTURAL), (cot1, InputRole.CONDITION)),
                (hybrids,))
    capture = graph.input(
        "capture_beads",
        "streptavidin magnetic beads; 1× SSC/0.1% SDS wash, three 65 °C 0.1× SSC/0.1% SDS washes; 0.1 M NaOH elution",
        MaterialKind.SELECTION)
    captured = graph.product(
        "captured_pool", "NaOH-eluted single-stranded captured target DNA", MaterialKind.MOLECULAR,
        state=molecule("hybrid-captured pool", (role("biotin-RNA bait"), role("target loci"))))
    uncaptured = graph.product("uncaptured_pool", "uncaptured off-target DNA",
                               MaterialKind.WASTE)
    graph.react("target_capture", "Enrich bait-bound target loci", StepKind.AFFINITY_CAPTURE,
                ((hybrids, InputRole.TEMPLATE), (capture, InputRole.SELECTION)),
                (captured, uncaptured))
    graph.discard(uncaptured, "does not hybridize to the target-locus bait panel")
    bisulfite = graph.input(
        "bisulfite", "EpiTect Fast Bisulfite Conversion Kit (DNA protect buffer, carrier RNA, kit cleanup, 23 µL elution)",
        MaterialKind.CONDITION)
    features = {part.feature.id: part.feature for part in library if part.feature}
    protected_a = TIME_METHYLATED_A.replace("/iMe-dC/", "C")
    converted_reference = Construct([
        Segment("protected methylated A arm", protected_a, "s5", inferred=True),
        role("bisulfite-converted target interval"),
        Segment("B-side mosaic-end interval", "[B-side mosaic end]", placeholder=True),
        Segment("Previously installed Tn5 barcode", "N" * len(TIME_BARCODE), "cbc",
                placeholder=True, feature=features["tn5_sample_barcode"]),
        Segment("B prefix reverse complement", revcomp(TIME_B_PREFIX), "r2", inferred=True),
    ], name="INFERRED converted A/B fragment")
    converted_strand = Scene()
    converted_strand.strand("converted", list(converted_reference),
                            label="INFERRED selected converted single strand")
    converted = graph.product(
        "converted_pool", "bisulfite-converted captured DNA", MaterialKind.MOLECULAR,
        state=converted_strand, chemical_state=converted_reference)
    graph.react("bisulfite_conversion", "Bisulfite-convert captured DNA",
                StepKind.CHEMICAL_CONVERSION,
                ((captured, InputRole.TEMPLATE), (bisulfite, InputRole.CONDITION)),
                (converted,))
    primer_source = source + " (Supplementary Table 5, Indexed PCR Primers)"
    forward = Construct([
        Segment("P5", il.P5),
        Segment("i5", TIME_I5, "cbc", feature=features["pool_index_i5"]),
        Segment("S5 contact", nx.S5),
    ])
    reverse = Construct([
        Segment("P7", il.P7),
        Segment("i7", TIME_I7, "cbc", feature=features["pool_index_i7"]),
        Segment("Read 2 handle", TIME_N701[len(il.P7) + len(TIME_I7):-len(TIME_B_PREFIX)]),
        Segment("B-side contact", TIME_B_PREFIX),
    ])
    if (forward.top(), reverse.top()) != (TIME_N501, TIME_N701):
        raise ValueError("The segmented TIME-seq primers must reproduce their source orders")
    n501 = graph.input("n501_primer", "Indexed PCR primer N501", MaterialKind.OLIGO,
                       state=forward, source=primer_source)
    n701 = graph.input("n701_primer", "Indexed PCR primer N701", MaterialKind.OLIGO,
                       state=reverse, source=primer_source)
    polymerase = graph.input(
        "pcr_polymerase", "NEB Q5U 2× Master Mix; 19 cycles (98 °C 30 s, 65 °C 30 s, 72 °C 1 min)",
        MaterialKind.CATALYST)
    first = PrimerExtension(converted_reference, reverse, len(TIME_B_PREFIX),
                            "The N701 3′ arm contacts the complementary B-side prefix.")
    first_copy = first.product("Representative first N701-initiated strand")
    first_view = Scene()
    first_view.strand("N701 copy", list(first_copy))
    copied = graph.product("first_n701_copy", first_copy.name, MaterialKind.MOLECULAR,
                           state=first_view, chemical_state=first_copy, inferred=True)
    graph.react("copy_n701", "INFERRED within PCR — copy from the B-side contact",
                StepKind.EXTENSION, ((converted,InputRole.TEMPLATE),(n701,InputRole.STRUCTURAL),
                                     (polymerase,InputRole.CATALYST)),(copied,),
                source=primer_source, geometry=first)
    second=PrimerExtension(first_copy, forward, len(nx.S5),
                           "N501 contacts the copied complement of the protected A-side S5 region.")
    complete=second.product("Representative dual-indexed founder")
    pair=Scene()
    pair.strand("N501 copy",list(complete))
    pair.anneal("N701 copy",list(first_copy),to="N501 copy",
                pair=(first_copy.segments[0].name,complete.segments[-1].name),
                unpaired=tuple(part.name for part in first_copy if part.placeholder))
    founded=graph.product("paired_pcr_founder",complete.name,MaterialKind.MOLECULAR,
                          state=pair,chemical_state=complete,inferred=True)
    graph.react("copy_n501", "INFERRED within PCR — copy from the new complementary S5 site",
                StepKind.EXTENSION, ((copied,InputRole.TEMPLATE),(n501,InputRole.STRUCTURAL),
                                     (polymerase,InputRole.CATALYST)),(founded,),
                source=primer_source, geometry=second)
    graph.declare_reviewed_scope(("copy_n701", "copy_n501", copied.id, founded.id), primer_source)
    amplified = graph.product("amplified_pool", "Indexed PCR product of one pool",
                              MaterialKind.MOLECULAR, state=complete)
    geometry = PCRGeometry.exact(
        complete, PCRPrimer("N501", TIME_N501, len(nx.S5)),
        PCRPrimer("N701", TIME_N701, len(TIME_B_PREFIX)),
        statement="The two representative copies supply both primer contacts and preserve "
                  "the inline Tn5 barcode interval and outer PCR indexes.")
    graph.react("indexed_pcr", "Amplify the representative paired founder", StepKind.PCR,
                ((founded, InputRole.TEMPLATE), (n501, InputRole.STRUCTURAL),
                 (n701, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=geometry, relations=(MolecularRelation.PCR_PRODUCT,))
    spri = graph.input("spri_beads", "1.8× CleanNGS SPRI beads", MaterialKind.SELECTION)
    cleaned_pcr = graph.product("cleaned_indexed_pool", "Cleaned indexed TIME-seq pool",
                                MaterialKind.MOLECULAR, state=amplified.state)
    spri_waste = graph.product("spri_supernatant", "SPRI supernatant and ethanol washes",
                               MaterialKind.WASTE)
    graph.react("pcr_cleanup", "Clean the PCR with 1.8× SPRI beads", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                (cleaned_pcr, spri_waste), changes_molecule=False)
    graph.discard(spri_waste, "primers and reaction components not retained by 1.8× SPRI")
    assay = graph.product("tapestation_qc", "TapeStation analytical material",
                          MaterialKind.QC, state=cleaned_pcr.state)
    retained = graph.product("checked_indexed_pool", "Indexed pool retained after QC allocation",
                             MaterialKind.MOLECULAR, state=cleaned_pcr.state)
    graph.react("allocate_pool_qc", "Reserve material for TapeStation size and yield checks", StepKind.SPLIT,
                ((cleaned_pcr, InputRole.TEMPLATE),), (assay, retained), changes_molecule=False)
    tapestation = graph.input("tapestation", "Agilent TapeStation with D1000 or High Sensitivity D1000 ScreenTape",
                              MaterialKind.CONDITION)
    measured = graph.product("tapestation_measured", "Assayed size and yield aliquot",
                             MaterialKind.QC, state=assay.state)
    graph.react("measure_pool_qc", "Measure library fragment size and yield",
                StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (tapestation, InputRole.CONDITION)),
                (measured,), changes_molecule=False)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Assayed material stays outside the sequencing pool."))
    peers = graph.input("other_checked_pools", "Other independently indexed and checked pools",
                        MaterialKind.MOLECULAR)
    final = graph.product("sequencing_library", "Combined TIME-seq sequencing pools",
                          MaterialKind.LIBRARY, state=retained.state)
    graph.react("combine_pools", "Combine indexed pools for sequencing", StepKind.POOL,
                ((retained, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (final,),
                changes_molecule=False)
    graph.sequence(final, SequencingPlan(
        final.state, tuple(primers), tuple(p.role for p in primers),
        {"Read 1": 145, "Index 1 (i7)": 8, "Index 2 (i5)": 8, "Read 2": 5},
        {"Read 1": "include", "Index 1 (i7)": "demultiplex",
         "Index 2 (i5)": "demultiplex", "Read 2": "extract"}))
    reviewed.extend((
        "methylated_repair_enzymes", "methylated_dctp", "methylated_end_repair",
        "repair_column", "repair_cleanup", "hyb_blockers", "hyb_conditions",
        "biotin_rna_baits", "bait_hybridization", "capture_beads", "target_capture",
        "bisulfite", "bisulfite_conversion", "n501_primer", "n701_primer",
        "pcr_polymerase", "indexed_pcr", "spri_beads", "pcr_cleanup", "allocate_pool_qc", "tapestation", "measure_pool_qc", "other_checked_pools",
        "combine_pools", "sequencing_library",
    ))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
