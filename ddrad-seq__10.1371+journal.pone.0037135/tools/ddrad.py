"""Peterson et al. ddRAD-seq library chemistry."""
from itertools import takewhile
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Row, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from restriction import ECORI, MSPI

TITLE = "ddRAD-seq — double-digest RAD sequencing"
NOTES = "01_ddrad-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1371/journal.pone.0037135">'
          'Peterson et al., <i>PLOS ONE</i> (2012)</a>.')
SUMMARY = ("Read 1 starts with the inline sample barcode and the EcoRI end. The opening DNA "
           "already carries distinct EcoRI and MspI ends from the double digest. Adapter "
           "ligation, size selection and PCR produce the represented P1–insert–P2 library.")
CAVEAT = ("The displayed GCATG inline barcode and ATCACG i7 are examples from published "
          "Sequences S1. This graph follows the route without optional biotin-P2 capture; "
          "same-end products are not physically removed at digestion. Protocol S1 says "
          "P1/P1 products can amplify but do not cluster. Their downstream recovery is unresolved here. "
          "The primer sites show compatibility with single- or paired-end sequencing, "
          "with or without an index read; no single acquired cycle recipe is assigned.")

INLINE = "GCATG"
I7 = "ATCACG"
P1_TOP = il.TRUSEQ_READ1 + INLINE
P1_BOTTOM = ECORI.overhang + "CATGC" + il.INDEX2_PRIMER_RC
P2_TOP = il.TRUSEQ_READ2
P2_BOTTOM = MSPI.overhang + "AGATCGGAAGAGCGAGAACAA"
PCR1 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACG"
PCR2 = "CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGC"

INLINE_FEATURE = feature("inline_sample_barcode", "sample_index", "whitelist",
                         whitelist="published P1 adapter barcode set")
I7_FEATURE = feature("sample_i7", "sample_index", "whitelist",
                     whitelist="published indexed PCR primer set")


def pcr_p1_contact(paired_end):
    # Check only the paired P1 interval of the actual forked input.
    return PCRGeometry.single_contact(
        paired_end, PCRPrimer("PCR1", PCR1, anneal_nt=21), strand="bottom",
        statement="PCR1 pairs to the P1.2 arm of the selected P1/P2 molecule. "
                  "PCR2 requires the newly copied P2 arm; other recovered classes remain unresolved.",
    )


def native_p2_to_p1(*, mspi=MSPI.overhang, ecori=ECORI.overhang):
    return Construct([
        Segment("P2.1 strand", P2_TOP),
        Segment("MspI junction remnant", mspi),
        Segment("Unknown restriction fragment", "X" * 34, placeholder=True),
        Segment("EcoRI junction remnant", ecori),
        Segment("Complementary P1 barcode", revcomp(INLINE), feature=INLINE_FEATURE),
        Segment("P1.2 primer site", il.INDEX2_PRIMER_RC),
    ], name="Representative ligated P2.1-to-P1.2 strand")



def pcr_first_copies(template):
    first = PrimerExtension(template, Construct([Segment("PCR1", PCR1)]), 21,
                            "PCR1 occupies the P1.2 arm.")
    index_start = len(il.P7)
    index_end = index_start + len(I7)
    second = PrimerExtension(first.product("First PCR1 extension"), Construct([
        Segment("PCR2 flow-cell arm", PCR2[:index_start]),
        Segment("PCR2 ordering index", PCR2[index_start:index_end], feature=I7_FEATURE),
        Segment("PCR2 binding arm", PCR2[index_end:]),
    ]), 23, "PCR2 occupies the copied P2.1 sequence.")
    return first, second


def ligated_precursor(native):
    # The source P2.2 junction-facing portion pairs to P2.1; their distal
    # arms have different orders and must not be completed by complement.
    p2_arm, *native_remainder = native
    p2_body = P2_BOTTOM[len(MSPI.overhang):]
    paired_width = sum(1 for _ in takewhile(lambda pair: pair[0] == pair[1],
                                          zip(p2_body, revcomp(p2_arm.top))))
    p2_pair = Segment("P2.2 paired region", p2_body[:paired_width])
    p2_tail = Segment("P2.2 unmatched 3′ arm", p2_body[paired_width:])
    opposite = [Segment("P2.1 unmatched 5′ arm", p2_arm.top[:-paired_width]),
                Segment("P2.1 paired region", p2_arm.top[-paired_width:]),
                *native_remainder]
    top = complement_segments(native_remainder)
    scene = Scene()
    scene.strand("P1-to-P2", [*top, p2_pair, p2_tail],
                 label="Representative pre-PCR P1/P2 ligation product")
    scene.anneal("P2-to-P1", opposite, to="P1-to-P2",
                 pair=(opposite[-1].name, top[0].name),
                 unpaired=(opposite[0].name,),
                 label="Ligated P2.1-to-P1.2 strand")
    scene.junction("P1-to-P2", top[1].name, top[2].name, "P1.1 ligation")
    scene.junction("P1-to-P2", top[3].name, top[4].name, "P2.2 ligation")
    scene.junction("P2-to-P1", opposite[1].name, opposite[2].name, "P2.1 ligation")
    scene.junction("P2-to-P1", opposite[3].name, opposite[4].name, "P1.2 ligation")
    return scene


_FIRST_COPY, _SECOND_COPY = pcr_first_copies(native_p2_to_p1())
# A source transcription is accepted only through the enzyme-derived end model.
P1_END = ECORI.adapter_end(P1_BOTTOM[:len(ECORI.overhang)])
P2_END = MSPI.adapter_end(P2_BOTTOM[:len(MSPI.overhang)])


def oligos():
    return [f"P1.1: 5′-{P1_TOP}-3′",
            f"P1.2: 5′-/5Phos/{P1_BOTTOM}-3′",
            f"P2.1: 5′-{P2_TOP}-3′",
            f"P2.2: 5′-/5Phos/{P2_BOTTOM}-3′"]


def adapter_scenes():
    p1=Scene(); p1.strand("P1",[
        Segment("P1 EcoRI overhang",P1_END.written_overhang),
        Segment("P1 adapter body",P1_BOTTOM[len(P1_END.written_overhang):])],
        label="P1.2 adapter strand", mod5="p")
    p1.ligation_end("P1","P1 EcoRI overhang",kind="cohesive",polarity="5-prime",
                    owner="adapter",text="EcoRI-compatible 5-prime overhang")
    p2=Scene(); p2.strand("P2",[
        Segment("P2 MspI overhang",P2_END.written_overhang),
        Segment("P2 adapter body",P2_BOTTOM[len(P2_END.written_overhang):])],
        label="P2.2 adapter strand", mod5="p")
    p2.ligation_end("P2","P2 MspI overhang",kind="cohesive",polarity="5-prime",
                    owner="adapter",text="MspI-compatible 5-prime overhang")
    return p1, p2


def final_library() -> tuple[Construct, tuple]:
    lib = Construct([
        Segment("P5 before shared ACAC", il.P5[:-4], "p5"),
        Segment("Read 1 site (shares ACAC with P5)", il.TRUSEQ_READ1, "r1"),
        Segment("inline sample barcode", INLINE, "cbc",
                feature=INLINE_FEATURE),
        Segment("EcoRI remnant", ECORI.overhang),
        Segment("size-selected genomic insert", "X" * 34, placeholder=True),
        Segment("MspI remnant", MSPI.overhang),
        Segment("Read 2 site start", "A", "r2"),
        Segment("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        Segment("6-nt i7", I7, "cbc",
                feature=I7_FEATURE),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="ddRAD-seq library")
    copies = Construct(complement_segments(_SECOND_COPY.product().segments))
    if not PrimerExtension.matches_reference(copies, lib):
        raise ValueError("the successive ddRAD PCR copies must retain both identifiers and produce the selected library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("invalid ddRAD-seq endpoint: " + "; ".join(problems))
    for primer, prefix in zip(primers, (INLINE + ECORI.overhang, I7, MSPI.overhang), strict=True):
        if not sp.locate(lib, primer, n=len(prefix)).reads.startswith(prefix):
            raise ValueError(f"{primer.role} must start at the expected barcode or restriction remnant")
    return lib, primers


FINAL_LIBRARY, SEQ_PRIMERS = final_library()
FINAL_CAPTION = ("A P1–insert–P2 molecule after PCR. Read 1 encounters the inline barcode "
                 "before the EcoRI-associated genomic end; Index 1 reports i7, and Read 2 "
                 "enters from the MspI-associated end.")
SEQUENCING_INTRO = ("The representative Read 1 starts with GCATG and the EcoRI remnant AATT. "
                    "The compatible opposite read enters through the MspI remnant CG. "
                    "The ATCACG i7 example is a six-base physical index. Separate i7 and "
                    "Read 2 acquisition remain unassigned for the selected library.")


def sections():
    digest = [
        Row(chunks=[(f"EcoRI  G^{ECORI.overhang}C  →  5′-{ECORI.overhang} cohesive end", None, False)]),
        Row(chunks=[(f"MspI   C^{MSPI.overhang}G    →  5′-{MSPI.overhang} cohesive end", None, False)]),
    ]
    lib = FINAL_LIBRARY
    sc = Scene.duplex(list(lib), label="selected ddRAD molecule")
    sc.junction("top", "inline sample barcode", "EcoRI remnant", "P1 ligation")
    sc.junction("top", "MspI remnant", "Read 2 site start", "P2 ligation")
    sc.labels("top")
    return [
        ("Double digest", digest,
         "EcoRI-HF and MspI make distinguishable 5′ cohesive ends; their overhangs are derived from the cut sites."),
        ("Ligate end-selective adapters", sc.rows(),
         "P1 carries the inline barcode and fits the EcoRI end; P2 fits the MspI end. ** marks each ligation."),
        ("Pool, size-select and PCR", [Row(chunks=[
            ("barcoded ligation products → pooled size window → 8–12 PCR cycles → indexed library", None, False)])],
         "Pooling occurs after inline barcoding; a narrow size window defines the reduced genomic representation."),
    ]


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("genomic_dna","genomic DNA",MaterialKind.MOLECULAR,primary=True)
    ecori=graph.input("ecori","EcoRI-HF",MaterialKind.CATALYST)
    mspi=graph.input("mspi","MspI",MaterialKind.CATALYST)
    digest_ends = Scene()
    for enzyme in (ECORI, MSPI):
        overhang = Segment(f"{enzyme.name} cut-derived overhang", enzyme.overhang)
        digest_ends.strand(enzyme.name, (overhang,), mod5="phosphate",
                           label=f"{enzyme.name} cohesive recipient end, local view")
        digest_ends.ligation_end(enzyme.name, overhang.name, kind="cohesive",
                                polarity="5-prime", owner="substrate")
    compatible=graph.product("compatible","double-digest fragments, including unlike- and same-enzyme ends",
                             MaterialKind.MOLECULAR, state=digest_ends)
    graph.react("double_digest","Digest genomic DNA with EcoRI-HF and MspI",
                StepKind.DIGESTION,
                ((dna,InputRole.TEMPLATE),(ecori,InputRole.CATALYST),
                 (mspi,InputRole.CATALYST)),(compatible,))
    p1, p2 = adapter_scenes()
    adapters=graph.input("adapters","barcoded P1 and P2 cohesive-end adapters",
                         MaterialKind.ADAPTER,state=tuple([*p1.rows(), *p2.rows()]))
    eco_end, msp_end = compatible.state.overhangs
    geometry = AdapterLigationGeometry.known(
        "cohesive", compatible.state, p1, p2,
        contact_pairs=((p1.overhangs[0], eco_end), (p2.overhangs[0], msp_end)),
        statement="The retained double-digest ends and the published adapters define the "
                  "two contacts of the representative unlike-end class: EcoRI–P1 and MspI–P2. "
                  "The digestion and ligation mixtures also include other fragment classes.")
    ligase=graph.input("ligase","T4 DNA ligase",MaterialKind.CATALYST)
    native_template = ligated_precursor(native_p2_to_p1(
        mspi=compatible.state.strands[msp_end.strand].segs[0].top,
        ecori=compatible.state.strands[eco_end.strand].segs[0].top,
    ))
    ligated=graph.product("ligated","P1/P2-ligated fragments with possible same-end and free adapter classes",
                          MaterialKind.MOLECULAR,state=native_template)
    graph.react("ligate","Ligate end-selective P1 and P2 adapters",StepKind.LIGATION,
                ((compatible,InputRole.TEMPLATE),(adapters,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(ligated,),geometry=geometry)
    workup_source = SOURCE + ", Supporting Protocol S1, Adapter ligation step 4 and Pooling"
    heat_program = graph.input("ligase_heat_stop", "Post-ligation heat inactivation and return to room temperature",
                               MaterialKind.CONDITION, source=workup_source)
    stopped = graph.product("stopped_ligation", "Representative individual ligation after heat inactivation",
                            MaterialKind.MOLECULAR, state=ligated.state)
    graph.react("stop_ligase", "Heat-inactivate the ligase in the indexed sample before pooling",
                StepKind.THERMAL_TREATMENT,
                ((ligated, InputRole.TEMPLATE), (heat_program, InputRole.CONDITION)),
                (stopped,), changes_molecule=False, source=workup_source)
    graph.declare_reviewed_scope((heat_program.id, "stop_ligase"), workup_source)
    other=graph.input("other_ligations","Distinct indexed per-sample ligations after the same heat stop",
                      MaterialKind.MOLECULAR,primary=True,source=workup_source)
    pooled=graph.product("pooled","Combined independently barcoded ligation preparations",
                         MaterialKind.MOLECULAR,state=ligated.state)
    equal_input = graph.input("normalized_pool_goal",
                             "Equal starting-DNA contribution per sample; equal volumes after standardization",
                             MaterialKind.CONDITION,source=workup_source)
    graph.react("pool","Combine contributions from independently barcoded ligation preparations",
                StepKind.POOL,
                ((stopped,InputRole.TEMPLATE),(other,InputRole.TEMPLATE),(equal_input,InputRole.CONDITION)),
                (pooled,),changes_molecule=False,source=workup_source)
    graph.declare_reviewed_scope((equal_input.id,),workup_source)
    beads=graph.input("pool_beads","AMPure XP for the pooled ligations",MaterialKind.SELECTION)
    cleaned=graph.product("pool_cleaned","Recovered pool containing adapter-ligated fragments",
                          MaterialKind.MOLECULAR,state=pooled.state)
    removed=graph.product("pool_removed","Material physically removed in bead cleanup",MaterialKind.WASTE)
    graph.react("pool_cleanup","Clean the pool with AMPure XP before size selection",
                StepKind.CLEANUP,((pooled,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (cleaned,removed))
    graph.discard(removed,"Excluded liquid and wash fractions; exact composition unresolved.")
    size_rule=graph.input("size_rule","narrow size-selection interval",
                          MaterialKind.SELECTION)
    selected=graph.product("selected","Size-selected pool including representative P1/P2 fragments",
                           MaterialKind.MOLECULAR,state=cleaned.state,
                           chemical_state=Construct(cleaned.state.strands["P1-to-P2"].segs[:4],
                                                    name="Selected paired P1 end of the P1/P2 duplex"))
    offsize=graph.product("offsize","Off-size ligation products",MaterialKind.WASTE)
    graph.react("size_select","Recover the intended fragment-size window",
                StepKind.SELECTION,
                ((cleaned,InputRole.TEMPLATE),(size_rule,InputRole.SELECTION)),
                (selected,offsize))
    graph.discard(offsize,"Material outside the retained size window.")
    forward=graph.input("pcr_forward","Published PCR1",MaterialKind.OLIGO,
                        state=Construct([Segment("PCR1", PCR1)]))
    reverse=graph.input("pcr_reverse","Published PCR2_Idx_1_ATCACG",
                        MaterialKind.OLIGO, state=Construct([Segment("PCR2", PCR2)]))
    pcr_source = "Peterson et al., Analysis S1, PCR Amplification, steps 1–3"
    polymerase = graph.input("pcr_polymerase", "Phusion DNA polymerase", MaterialKind.CATALYST,
                             source=pcr_source)
    buffer = graph.input("pcr_hf_buffer", "Phusion HF Buffer", MaterialKind.CONDITION,
                         source=pcr_source)
    nucleotides = graph.input("pcr_dntps", "PCR dNTP mix", MaterialKind.MOLECULAR,
                              source=pcr_source)
    water = graph.input("pcr_water", "Water for PCR setup", MaterialKind.CONDITION, source=pcr_source)
    amplified = graph.product("representative_amplification", "Products in one representative PCR tube",
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    other_amplifications = graph.product("other_amplifications", "Products in the other parallel PCR tubes",
                                         MaterialKind.MOLECULAR)
    graph.react("library_pcr", "Complete the outer arms and add the i7 index in parallel PCRs",
                StepKind.PCR,
                ((selected, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (buffer, InputRole.CONDITION), (nucleotides, InputRole.STRUCTURAL),
                 (water, InputRole.CONDITION)), (amplified, other_amplifications),
                geometry=pcr_p1_contact(selected.chemical_state), source=pcr_source)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=amplified.state)
    graph.react("pool_amplifications", "Combine the completed PCR reactions",
                StepKind.POOL, ((amplified, InputRole.TEMPLATE), (other_amplifications, InputRole.TEMPLATE)),
                (library,),
                changes_molecule=False, source=pcr_source)
    graph.declare_reviewed_scope((buffer.id, nucleotides.id, water.id, "pool_amplifications"), pcr_source)
    native_strand = Construct(selected.state.strands["P2-to-P1"].segs,
                              name="Retained representative P2.1-to-P1.2 strand")
    first_copy, second_copy = pcr_first_copies(native_strand)
    graph.annotate(DetailView("library_pcr", "INFERRED — PCR1 extension on the recovered P1.2 strand",
                              first_copy.statement, state=first_copy))
    graph.annotate(DetailView("library_pcr", "INFERRED — PCR2 extension on the subsequent PCR1 daughter",
                              second_copy.statement, state=second_copy))
    finish_source = 'Peterson et al., Analysis S1, PCR Amplification, steps 3–4'
    cleanup_beads = graph.input("post_pcr_beads", "AMPure XP, 1.5× beads to sample",
                               MaterialKind.SELECTION, source=finish_source)
    cleaned_library = graph.product("cleaned_library", "Recovered library after PCR cleanup",
                                   MaterialKind.MOLECULAR, state=library.state)
    cleanup_waste = graph.product("post_pcr_waste", "Excluded PCR cleanup material", MaterialKind.WASTE)
    graph.react("post_pcr_cleanup", "Clean the combined PCR products and elute in 30–40 μL",
                StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
                (cleaned_library, cleanup_waste), source=finish_source, changes_molecule=False)
    graph.discard(cleanup_waste, "Removed beads, washes and unretained material.")
    qc = graph.product("bioanalyzer_qc", "Bioanalyzer molarity and size-profile aliquot", MaterialKind.QC)
    ready = graph.product("checked_library", "Cleaned library retained after analytical allocation",
                          MaterialKind.LIBRARY, state=cleaned_library.state)
    graph.react("allocate_bioanalyzer", "Take material for Bioanalyzer library QC",
                StepKind.SPLIT, ((cleaned_library, InputRole.TEMPLATE),), (qc, ready),
                source=finish_source, changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Input amount and chip model are unassigned."))
    graph.declare_reviewed_scope(("post_pcr_beads", "post_pcr_cleanup", "allocate_bioanalyzer",
                                  "checked_library"), finish_source)
    graph.sequence(ready, SequencingPlan(
        library=ready.state,
        primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1",),
        unassigned_roles=("Index 1 (i7)", "Read 2"),
        limitation="The Peromyscus experiments used Illumina GAII. The paper describes optional "
                   "i7 multiplexing and analysis for paired libraries where applicable, without "
                   "assigning those acquisitions or cycle counts to the selected library.",
    ))
    graph.declare_reviewed_scope((
        "genomic_dna","ecori","mspi","double_digest","adapters","ligase",
        "ligate","other_ligations","pool","pool_beads","pool_cleanup","size_rule","size_select","pcr_forward","pcr_reverse",
        "pcr_polymerase","library_pcr"),SOURCE)
    return graph.require_publishable()
