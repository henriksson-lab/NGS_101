"""DR-seq co-amplification and source-backed branch intermediates."""
from __future__ import annotations

from adapter_ligation import AdapterLigationGeometry
from dataclasses import replace
from copy import deepcopy
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow,
                      complement_segments, duplex_rows, feature)
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, TRUSEQ_SMALL_RNA_RA3
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SourceClaim, SourceDiscrepancy, StepKind, SequencingPlan, Disposition, Terminal)

import seqprimers as sp
from protocol_model import molecule,role
seg=Segment

TITLE = "DR-seq — genome and transcriptome without physical separation"
NOTES = "01_dr-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/nbt.3129">'
          'Dey et al., <i>Nature Biotechnology</i> (2015)</a>.')
SUMMARY = ("A cell-barcoded oligo(dT) first makes cDNA in the same lysate as genomic DNA. "
           "Ad-2 random primers then quasilinearly copy both analytes before the pool is "
           "split into genome and transcriptome finishing reactions.")
CAVEAT = ("The checked DR-seq paper prints P1, P2 and P3, but not the complete Ad-1x "
          "or Ad-2 oligos, so their full working sequences are inferred. "
          "The cited CEL-Seq protocol supports the inferred RA3 junction. DNA "
          "library finishing names historical NEBNext Ultra; their native outer adapter/index geometry remains unassigned, with no canonical shell substituted. "
          "The article gives Ad-2 eight random 3′ nucleotides, while the supplement says "
          "its 3′ end is GGG or TTT; see the source discrepancy below.")

AD1_SPACER = "CGATTGAGGCCGG"
T7_PROMOTER = "TAATACGACTCACTATAGGG"
RA5 = "GTTCAGAGTTCTACAGTCCGACGATC"
CELL_BARCODE_NT = 8
POLYT_NT = 24
AD2_HANDLE = "GTGAGTGATGGTTGAGGTAGTGTGGAG"
AD2_RANDOM_NT = 8          # article line 77: 27-nt defined sequence + 8 random nt
AD2_TERMINAL = "NNN"       # supplement Fig. 3 legend / Note: 3' end GGG or TTT (placeholder)
AD2_VARIABLE_NT = AD2_RANDOM_NT - len(AD2_TERMINAL)
P1 = "CGATTGAGGCCGGTAATAC"
P2 = AD2_HANDLE
P3 = "GTGAGCTGGAGTTGAGGTAGTGTGGAG"


def ad1_segments():
    return [seg("Ad-1x spacer", AD1_SPACER, inferred=True),
            seg("T7 promoter", T7_PROMOTER, "t7", inferred=True),
            seg("RA5", RA5, "r1", inferred=True),
            seg("cell barcode", "B" * CELL_BARCODE_NT, "cbc", placeholder=True,
                feature=feature("cell_barcode", "cell_barcode", "fixed"), inferred=True),
            seg("oligo(dT)24", "T" * POLYT_NT, inferred=True),
            seg("V anchor", "V", placeholder=True, inferred=True)]


def ad2_segments():
    return [seg("Ad-2 common handle", AD2_HANDLE, "tso", inferred=True),
            seg("Ad-2 random N5", "N" * AD2_VARIABLE_NT, placeholder=True,
                inferred=True),
            seg("Ad-2 3' GGG or TTT end", AD2_TERMINAL, placeholder=True,
                inferred=True)]


def p3_mismatch_positions() -> list[int]:
    """1-based positions where printed P3 differs from printed P2 (Ad-2 handle)."""
    return [i + 1 for i, (a, b) in enumerate(zip(P2, P3)) if a != b]


def rt_scene() -> Scene:
    mrna = [seg("transcript", "X" * 34, placeholder=True),
            seg("poly(A)", "A" * POLYT_NT)]
    sc = Scene(); sc.strand("mRNA", mrna, label="poly(A) RNA")
    sc.anneal("Ad-1x", ad1_segments(), to="mRNA",
              pair=("oligo(dT)24", "poly(A)"), label="cell-barcoded Ad-1x",
              unpaired=("V anchor",))
    sc.arrow("Ad-1x", "reverse transcription")
    sc.mark("Ad-1x", "cell barcode", "8-nt cell identity")
    sc.labels("Ad-1x")
    return sc


def ad2_priming_scene(template_name: str) -> Scene:
    template = [seg(template_name, "X" * 40, placeholder=True),
                seg("CCC or AAA priming site", "NNN", placeholder=True),
                seg("random priming site", "N" * AD2_VARIABLE_NT, placeholder=True)]
    sc = Scene(); sc.strand("template", template, label=template_name)
    sc.anneal("Ad-2", ad2_segments(), to="template",
              pair=("Ad-2 random N5", "random priming site"), label="Ad-2 random primer")
    sc.arrow("Ad-2", "strand-displacing extension")
    sc.labels("Ad-2")
    return sc


def gdna_amplicon() -> Construct:
    left = [*ad2_segments(), seg("genomic copy", "X" * 40, placeholder=True)]
    return Construct([*left, *complement_segments(ad2_segments(), suffix=" right complement")],
                     name="Ad-2/Ad-2 genomic full amplicon")


def cdna_amplicon() -> Construct:
    # The productive transcript-derived species is Ad-2 at its random-primed end and
    # retains Ad-1x at the poly(A)-primed end.
    return Construct([*ad2_segments(), seg("cDNA", "X" * 38, placeholder=True),
                      seg("copied poly(A)", "A" * POLYT_NT),
                      seg("cell barcode complement", "b" * CELL_BARCODE_NT, "cbc",
                          placeholder=True,
                          feature=feature("cell_barcode", "cell_barcode", "fixed")),
                      *complement_segments(ad1_segments()[:3], suffix=" complement")],
                     name="Ad-2/Ad-1x transcript amplicon")


GDNA_AMPLICON = gdna_amplicon()
CDNA_AMPLICON = cdna_amplicon()


def p3_amplicon() -> Construct:
    # Methods lines 402-404 list one primer, 5'-biotin P3, so both ends of the
    # re-amplified genomic products carry P3; the internal genomic copy is symbolic.
    p3 = [seg("5'-biotin P3", P3, "tso")]
    return Construct([*p3, seg("genomic copy", "X" * 40, placeholder=True),
                      *complement_segments(p3, suffix=" right complement")],
                     name="biotin-P3/P3 genomic amplicon")


P3_AMPLICON = p3_amplicon()


def arna_product() -> Construct:
    return Construct([
        seg("T7 initial G-rich end", T7_PROMOTER[-3:], "t7",inferred=True),
        seg("RA5", RA5.replace("T", "U"), "r1",inferred=True),
        seg("cell barcode", "B" * CELL_BARCODE_NT, "cbc", placeholder=True,
            feature=feature("cell_barcode", "cell_barcode", "fixed"),inferred=True),
        seg("poly(U) and antisense transcript", "UUU" + "X" * 38, placeholder=True),
        *(replace(part, top=part.top.replace("T", "U")) if not part.placeholder else part
          for part in complement_segments(ad2_segments(), suffix=" complement")),
    ], name="cell-barcoded antisense RNA")


ARNA = arna_product()


def arna_rows():
    sc = Scene(); sc.strand("aRNA", list(ARNA), label="cell-barcoded aRNA")
    sc.labels("aRNA")
    return sc.rows()

# The exact post-sonication DNA insert and exact post-IVT RNA insert are retained, while
# outer Illumina completion is marked inferred because those oligos are not printed here.
DNA=Construct([role("NEBNext Ultra genome library; native outer adapter/index architecture unassigned",inferred=True,
                    molecular_feature=feature("genome_library_cell_index","sample_index","unknown",note="Source uses different index primers for each single cell"))],name="DR-seq genome endpoint (bounded NEBNext route)")
RNA=Construct([role("CEL-Seq outer left end; unassigned",inferred=True),
    role("Ad-1x cell barcode",length_bp=CELL_BARCODE_NT,inferred=True,molecular_feature=feature("cell_barcode","cell_barcode","fixed")),
    role("RNA-derived insert; variable extent"),role("CEL-Seq outer right end; unassigned",inferred=True)],name="DR-seq transcriptome endpoint (bounded CEL-Seq route)")
DP=RP=()
READ_SPECS={"Genome library":(sp.read_spec("Read 1","50 or100","genomic fragment; exact native primer/index geometry unassigned","include"),sp.read_spec("Read 2","50 or100","opposite genomic fragment end","include")),
 "Transcriptome library":(sp.read_spec("Read 1",100,"CEL-Seq-derived cell identity/transcript readout; exact allocation unassigned","undetermined"),sp.read_spec("Read 2",100,"CEL-Seq-derived paired readout; exact allocation unassigned","undetermined"))}
SEQUENCING_UNAVAILABLE="Defining paper specifies paired HiSeq2500 runs; versioned NEBNext/CEL-Seq adapter, index and sequencing-primer architecture remain unassigned."

FINAL_LIBRARIES = (
    ("Genome library", DNA, DP,
     "NEBNext Ultra library from sonicated, Ad-2-depleted genomic amplicons; outer shell is inferred because its lot-specific oligos are not printed.",
     "Physical NEBNext adapter/index geometry remains unassigned; no canonical TruSeq shell is substituted."),
    ("Transcriptome library", RNA, RP,
     "Directional CEL-Seq-derived library retaining the 8-nt Ad-1x cell barcode; outer small-RNA completion is shown as inferred.",
     "Native CEL-Seq primer/index geometry remains unassigned; paired100-cycle readout is source-declared."),
)


def oligos():
    return (
        f"<b>INFERRED — Ad-1x working model</b> — 5′-<inf>{AD1_SPACER}{T7_PROMOTER}{RA5}[8-nt cell barcode]{'T' * POLYT_NT}V</inf>-3′",
        f"<b>INFERRED — Ad-2 working model</b> — 5′-<inf>{AD2_HANDLE}[5 random nt]GGG or TTT</inf>-3′",
        f"<b>P1</b> — 5′-{P1}-3′",
        f"<b>P2</b> — 5′-{P2}-3′",
        f"<b>5′-biotin P3</b> — 5′-biotin-{P3}-3′",
    )


def workflow() -> Workflow:
    start = Scene.duplex([seg("genomic DNA", "X" * 42, placeholder=True)],
                         label="single-cell genomic DNA")
    wf = Workflow(MolecularState("One lysed cell: genomic DNA plus poly(A) RNA",
                                 tuple(start.rows())))
    wf.react("INFERRED — Reverse-transcribe RNA with the working Ad-1x oligo",
             rt_scene().rows(), name="Ad-1x-tagged cDNA beside genomic DNA",
             note="The 5′ tail installs the T7 promoter, RA5 and cell barcode; genomic DNA remains in the tube.")
    wf.react("INFERRED — Random-prime genomic DNA and cDNA with working Ad-2 oligo",
             [*ad2_priming_scene("genomic DNA").rows(),
              *ad2_priming_scene("Ad-1x-tagged cDNA").rows()],
             name="First Ad-2 semi-amplicons")
    wf.react("Run seven MALBAC-like quasilinear cycles",
             [*duplex_rows(GDNA_AMPLICON, label="genome-derived Ad-2/Ad-2 species"),
              *duplex_rows(CDNA_AMPLICON, label="transcript-derived Ad-2/Ad-1x species"),
              Row(chunks=[("full Ad-2/Ad-2 amplicons self-anneal through complementary ends and leave the quasilinear pool", None, False)])],
             name="Co-amplified genome and transcript products")
    wf.react("Split the common amplification pool into DNA and RNA aliquots",
             [Row(chunks=[("DNA aliquot → P2 PCR → 5′-biotin P3 PCR → sonicate → streptavidin depletion", None, False)]),
              Row(chunks=[("RNA aliquot → P1 second strand → T7 IVT", None, False)])],
             name="Modality-specific finishing reactions")
    wf.react("Select the RNA branch with P1 and amplify it by T7 transcription",
             [*duplex_rows(CDNA_AMPLICON, label="P1-completed T7 template"),
              Row(chunks=[("T7 RNA polymerase →", "t7", False)]),
              *arna_rows()],
             name="Antisense RNA copies from transcript-derived templates",
             note="Genomic Ad-2/Ad-2 products lack the Ad-1x T7 end and do not make this aRNA.")
    wf.react("Finish the DNA and RNA aliquots as separate Illumina libraries",
             [*duplex_rows(DNA, label="genome library"),
              *duplex_rows(RNA, label="transcriptome library")],
             name="DR-seq genome and transcriptome libraries",
             note="The source names NEBNext Ultra for DNA and the CEL-Seq workflow for RNA; the unprinted outer oligos are marked inferred.")
    return wf


def common_population(*, pcr_product=None):
    scene = Scene()
    genomic = tuple(pcr_product if pcr_product is not None else GDNA_AMPLICON)
    scene.strand("genome population", genomic, label="Genome-derived representative amplicons")
    if pcr_product is not None:
        opposite = complement_segments(genomic)
        scene.anneal("opposite genomic strand", opposite, to="genome population",
                     pair=(genomic[0].name + "'", genomic[0].name),
                     label="INFERRED — opposite strand of the selected PCR duplex")
        scene.note("opposite genomic strand", "The transcript-derived strand below is a separate population.")
    scene.strand("transcript population", tuple(CDNA_AMPLICON),
                 label="Transcript-derived material in the same tube; recovery and amplification open")
    return scene


def cell_population(*,copied=False):
    sc=Scene.duplex([role("genomic DNA population")],unpaired=("genomic DNA population'",))
    sc.strand("RNA or cDNA",[*ad1_segments(),role("first-strand cDNA")] if copied else [role("poly(A) mRNA")],label="independent first-strand cDNA" if copied else "independent mRNA")
    return sc


def dna_column_recovery(graph, key, template, label, source):
    column = graph.input(key + "_column", "Qiagen PCR purification column",
                         MaterialKind.SELECTION, source=source)
    recovered = graph.product(key + "_recovered", label,
                              MaterialKind.MOLECULAR, state=template.state)
    waste = graph.product(key + "_waste", "Removed column flow-through and washes",
                          MaterialKind.WASTE)
    graph.react(key, "Recover DNA from the PCR purification column", StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (recovered, waste), changes_molecule=False, source=source)
    graph.discard(waste, "Removed while the DNA eluate is retained.")
    graph.declare_reviewed_scope((key, column.id), source)
    return recovered


def protocol_graph():
    """Typed provenance for DR-seq's common amplification and two finishes."""
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cell = g.input(
        "cell_lysate", "one lysed cell containing genomic DNA and poly(A) RNA",
        MaterialKind.BIOLOGICAL,
        state=cell_population(),primary=True)

    ad1 = g.input("ad1", "cell-barcoded Ad-1x oligo(dT)24V primer",
                  MaterialKind.OLIGO, state=molecule("INFERRED Ad-1x",tuple(ad1_segments())))
    rt = g.input("rt", "ArrayScript reverse transcriptase (MessageAmp II), 42 °C then 80 °C 10 min",
                 MaterialKind.CATALYST)
    copied = g.product(
        "copied", "Ad-1x-tagged cDNA beside genomic DNA",
        MaterialKind.MOLECULAR,
        state=cell_population(copied=True))
    g.react(
        "reverse_transcribe", "INFERRED Ad-1x model — reverse-transcribe RNA",
        StepKind.REVERSE_TRANSCRIPTION,
        ((cell, InputRole.TEMPLATE), (ad1, InputRole.STRUCTURAL),
         (rt, InputRole.CATALYST)), (copied,))

    ad2 = g.input("ad2", "Ad-2 common-handle random-N8 primer",
                  MaterialKind.OLIGO)
    strand_polymerase = g.input(
        "strand_polymerase",
        "Bst large fragment + Pyrophage 3173 exo- (fresh mix before each cycle)",
        MaterialKind.CATALYST)
    primed = g.product(
        "ad2_primed", "Ad-2-primed genomic DNA and cDNA copies",
        MaterialKind.MOLECULAR,
        state=[*ad2_priming_scene("genomic DNA").rows(),
               *ad2_priming_scene("Ad-1x-tagged cDNA").rows()])
    g.react(
        "random_prime", "INFERRED Ad-2 model — random-prime genomic DNA and cDNA",
        StepKind.EXTENSION,
        ((copied, InputRole.TEMPLATE), (ad2, InputRole.STRUCTURAL),
         (strand_polymerase, InputRole.CATALYST)), (primed,))
    coamplified = g.product(
        "coamplified", "quasilinearly co-amplified genome and transcript products",
        MaterialKind.MOLECULAR,
        state=common_population())
    g.react(
        "quasilinear_cycles", "INFERRED representative products — seven quasilinear cycles",
        StepKind.EXTENSION,
        ((primed, InputRole.TEMPLATE), (ad2, InputRole.STRUCTURAL),
         (strand_polymerase, InputRole.CATALYST)), (coamplified,))

    dna = g.product("dna_branch", "genome finishing aliquot",
                    MaterialKind.MOLECULAR, state=coamplified.state)
    rna = g.product("rna_branch", "transcriptome finishing aliquot",
                    MaterialKind.MOLECULAR, state=coamplified.state)
    g.react("split", "Split the common amplification pool into DNA and RNA aliquots",
            StepKind.SPLIT, ((coamplified, InputRole.TEMPLATE),), (dna, rna),
            changes_molecule=False)

    p2_forward = g.input("p2_forward", "P2 genome-amplification primer",
                         MaterialKind.OLIGO, state=Construct([seg("P2", P2)], name="P2"))
    p2_polymerase = g.input("p2_polymerase", "Deep VentR (exo-) DNA polymerase",
                            MaterialKind.CATALYST)
    p2_product = g.product(
        "p2_product", "P2-amplified genomic products", MaterialKind.MOLECULAR,
        state=common_population(pcr_product=GDNA_AMPLICON))
    p2_reference = PCRGeometry.symmetric(
        GDNA_AMPLICON, PCRPrimer("P2", P2, len(P2)),
        statement="The published P2 primer faces inward at both ends of the inferred "
                  "Ad-2/Ad-2 genomic class. The mixed aliquot also contains transcript-derived material.")
    g.annotate(DetailView(
        dna.id, "INFERRED — P2 sites on the representative genomic amplicon",
        p2_reference.statement, state=p2_reference.rows()))
    p2_geometry = StrandPCRGeometry(
        dna.state,
        (PCRStrandContact("genome population", p2_forward.id, p2_forward.state, len(P2)),),
        "The source P2 primer contacts the representative genome-derived strand in the retained mixture. "
        "Opposite-strand occupancy and the co-present transcript material remain unresolved.",
        symmetric_species=True)
    g.react(
        "p2_pcr", "Amplify the genome aliquot with P2 (21 cycles)", StepKind.PCR,
        ((dna, InputRole.TEMPLATE), (p2_forward, InputRole.STRUCTURAL),
         (p2_polymerase, InputRole.CATALYST)), (p2_product,),
        geometry=p2_geometry)

    dna_methods = "Dey et al., associated PMC4374170 PDF, Methods, For DNA sequencing, p. 8"
    p2_qc = g.product("p2_gel_qc", "P2 product aliquot for analytical agarose gel",
                       MaterialKind.QC)
    p2_bulk = g.product("p2_bulk", "P2 product retained for preparative cleanup",
                        MaterialKind.MOLECULAR, state=p2_product.state)
    g.react("p2_assay_allocation", "Reserve an agarose gel sample from the P2 product",
            StepKind.SPLIT, ((p2_product, InputRole.TEMPLATE),), (p2_qc, p2_bulk),
            changes_molecule=False, source=dna_methods)
    g.mark_terminal(Terminal(p2_qc.id, Disposition.QC, "Agarose gel check of P2 product."))
    p2_clean = dna_column_recovery(g, "p2_cleanup", p2_bulk, "Column-purified P2 product",
                                  dna_methods)

    p3_input = g.product("p3_input", "80 ng of the column-purified P2 product for P3",
                         MaterialKind.MOLECULAR, state=p2_clean.state)
    p2_remainder = g.product("p2_remainder", "P2 product outside the selected 80 ng aliquot",
                             MaterialKind.MOLECULAR, state=p2_clean.state)
    g.react("p3_allocation", "Allocate 80 ng of purified P2 product for P3 amplification",
            StepKind.SPLIT, ((p2_clean, InputRole.TEMPLATE),), (p3_input, p2_remainder),
            changes_molecule=False, source=dna_methods)
    g.mark_terminal(Terminal(p2_remainder.id, Disposition.UNRESOLVED, "Outside the selected P3 aliquot."))

    p3_order = Construct([seg("P3 primer body", P3)], name="5′-biotin P3")
    p3_state = Scene()
    p3_state.strand("P3", p3_order.segments, mod5="Biotin")
    p3 = g.input("p3_biotin", "5′-biotin P3 primer", MaterialKind.OLIGO,
                 state=p3_state, chemical_state=p3_order, source=dna_methods)
    p3_product = g.product(
        "p3_product", "biotin-P3/P3 genomic amplicons",
        MaterialKind.MOLECULAR, state=common_population(pcr_product=P3_AMPLICON))
    matched_suffix = len(P3) - max(p3_mismatch_positions())
    p3_contacts = StrandPCRGeometry(
        p3_input.state,
        tuple(PCRStrandContact(strand, p3.id, p3_order, matched_suffix, primer_mod5="Biotin")
              for strand in ("genome population", "opposite genomic strand")),
        "The exact 3′ suffix of biotin-P3 contacts each strand of the selected P2 duplex. "
        "Printed differences upstream of the suffix occur at positions "
        + ", ".join(map(str, p3_mismatch_positions()))
        + ". Those positions are outside the verified contact. First-cycle extension "
          "and all native template occupancy remain open.",
        symmetric_species=True)
    p3_program = g.input("p3_program", "80 ng input, four cycles at 46 °C and nine cycles at 59 °C",
                         MaterialKind.CONDITION, source=dna_methods)
    g.react(
        "p3_pcr", "Re-amplify the genomic DNA with 5′-biotin P3",
        StepKind.PCR,
        ((p3_input, InputRole.TEMPLATE), (p3, InputRole.STRUCTURAL),
         (p2_polymerase, InputRole.CATALYST), (p3_program, InputRole.CONDITION)), (p3_product,),
        geometry=p3_contacts)
    shear = g.input("shearing", "Bioruptor low, 15 one-minute cycles with cooling", MaterialKind.CONDITION)
    fragmented = g.product("fragmented_dna", "sonicated genome amplicons",
                           MaterialKind.MOLECULAR, state=molecule("sonicated population",(role("internal fragments and biotin-P3 end fragments; lengths/end positions unassigned"),)))
    g.react("sonicate", "Sonicate genomic amplicons with the Bioruptor",
            StepKind.FRAGMENTATION,
            ((p3_product, InputRole.TEMPLATE), (shear, InputRole.CONDITION)),
            (fragmented,))
    sheared_clean = dna_column_recovery(g, "sheared_cleanup", fragmented,
                                       "Column-purified sheared DNA in water", dna_methods)
    sheared_qc = g.product("sheared_dna_qc", "Sheared DNA for Bioanalyzer sizing",
                           MaterialKind.QC)
    sheared_bulk = g.product("sheared_dna_bulk", "Sheared DNA retained for depletion",
                             MaterialKind.MOLECULAR, state=sheared_clean.state)
    g.react("sheared_dna_assay_allocation", "Reserve a Bioanalyzer High Sensitivity DNA sample",
            StepKind.SPLIT, ((sheared_clean, InputRole.TEMPLATE),), (sheared_qc, sheared_bulk),
            changes_molecule=False, source=dna_methods)
    bioanalyzer = g.input("sheared_dna_bioanalyzer", "Agilent Bioanalyzer High Sensitivity DNA chip",
                          MaterialKind.CONDITION, source=dna_methods)
    sized = g.product("sheared_dna_size_profile", "Analytical profile of the sheared DNA sample",
                      MaterialKind.QC)
    g.react("measure_sheared_dna", "Verify the size distribution of the withdrawn DNA sample",
            StepKind.GENERIC, ((sheared_qc, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
            (sized,), changes_molecule=False, source=dna_methods)
    g.mark_terminal(Terminal(sized.id, Disposition.QC, "Source reported mean fragment size of approximately 300 bp."))
    g.declare_reviewed_scope((bioanalyzer.id, "measure_sheared_dna"), dna_methods)
    streptavidin = g.input("streptavidin", "MyOne Streptavidin C1 beads in binding/wash buffer",
                          MaterialKind.SELECTION)
    supernatant = g.product("first_depletion_supernatant", "Saved first magnetic supernatant",
                            MaterialKind.MOLECULAR)
    bound = g.product("bound_ad2", "Beads with immobilized biotinylated DNA",
                      MaterialKind.MOLECULAR)
    g.react("deplete_ad2", "Collect the first supernatant after streptavidin capture",
            StepKind.AFFINITY_CAPTURE,
            ((sheared_bulk, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
            (supernatant, bound), source=dna_methods)
    digest_agent = g.input("bound_digest_reagent", "Source on-bead DNA digestion reagent, identity unassigned",
                           MaterialKind.CATALYST)
    digested = g.product("digested_bound_ad2", "Magnetic bead preparation after bound DNA digestion",
                         MaterialKind.MOLECULAR)
    g.react("digest_bound_ad2", "Digest the immobilized DNA on the magnetic beads",
            StepKind.DIGESTION,
            ((bound, InputRole.TEMPLATE), (digest_agent, InputRole.CATALYST)),
            (digested,), source=dna_methods)
    wash_buffer = g.input("depletion_wash_buffer", "1× binding/wash buffer",
                          MaterialKind.CONDITION)
    washes = g.product("depletion_washes", "Saved liquid from both bead washes",
                       MaterialKind.MOLECULAR)
    spent = g.product("depletion_spent_beads", "Bead fraction outside the recovered washes",
                      MaterialKind.WASTE)
    g.react("wash_depletion_beads", "Wash the magnetic beads twice and save both washes",
            StepKind.CLEANUP,
            ((digested, InputRole.TEMPLATE), (wash_buffer, InputRole.CONDITION)),
            (washes, spent), source=dna_methods, changes_molecule=False)
    g.discard(spent, "The remaining bead fraction is outside the saved liquids.")
    combined = g.product("combined_depletion_liquids", "Pooled supernatant and both washes",
                         MaterialKind.MOLECULAR,
                         state=molecule("retained supernatant and wash DNA", (
                             role("Sonicated Ad-2-depleted DNA, with carryover unassigned"),)))
    g.react("pool_depletion_liquids", "Combine both washes with the first saved supernatant",
            StepKind.POOL,
            ((supernatant, InputRole.TEMPLATE), (washes, InputRole.TEMPLATE)),
            (combined,), source=dna_methods, changes_molecule=False)
    depleted = dna_column_recovery(g, "depletion_cleanup", combined,
                                   "Column-purified Ad-2-depleted DNA", dna_methods)
    g.declare_reviewed_scope((
        "p2_assay_allocation", "p3_allocation", "sheared_dna_assay_allocation",
        "bound_digest_reagent",
        "digest_bound_ad2", "depletion_wash_buffer", "wash_depletion_beads",
        "pool_depletion_liquids",
    ), dna_methods)
    indexes = g.input("genome_index_primer_supply", "Separate index-primer contribution for the selected cell",
                      MaterialKind.OLIGO, source=dna_methods)
    g.declare_reviewed_scope((indexes.id,), dna_methods)
    end_reference = "NEBNext Ultra DNA Library Prep Kit for Illumina E7370 v9.1_1/23, §1, conditional guide reference"
    end_mix = g.input("dna_end_prep_mix", "Guide-reference end preparation enzyme mix",
                      MaterialKind.CATALYST, inferred=True, source=end_reference)
    insert = Construct([Segment("Ad-2-depleted DNA interval", "XXXX", placeholder=True)])
    prepared_state = dA_tailed_scene(
        EndPreparedDuplex(insert, five_prime_phosphates=(None, None), overhang_inferred=True),
        label="INFERRED — guide-reference end-prepared duplex",
    )
    prepared = g.product("dna_end_prepared", "Conditionally end-prepared Ad-2-depleted fragments",
                         MaterialKind.MOLECULAR, state=prepared_state, inferred=True)
    g.react("dna_end_prepare", "INFERRED — prepare fragment ends with the Ultra guide reaction",
            StepKind.END_REPAIR, ((depleted, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
            (prepared,), source=end_reference)
    g.declare_reviewed_scope((end_mix.id, "dna_end_prepare"), end_reference)
    ligation_source = "NEBNext Ultra DNA Library Prep E7370 v9.1_1/23, §2, conditional guide reference"
    adapter_stock = molecule("Separately supplied adapter contribution", (
        role("Study adapter strand orders and ends unassigned"),))
    adapter = g.input("dna_adapter_contribution", "Guide-reference adapter contribution",
                      MaterialKind.ADAPTER, state=adapter_stock, source=ligation_source, inferred=True)
    ligase = g.input("dna_ligase_contribution", "Guide-reference ligase contribution",
                     MaterialKind.CATALYST, source=ligation_source, inferred=True)
    enhancer = g.input("dna_ligation_enhancer", "E7370 guide-reference ligation enhancer",
                       MaterialKind.CONDITION, source=ligation_source, inferred=True)
    *retained_insert, retained_tail = prepared.state.strands["top"].segs
    ligated_state = Scene.duplex(retained_insert, label="Retained DNA interval; adapter junctions unassigned")
    ligated_state.note("top", "The paired interior is carried from the prepared fragment. "
                       "The ordered oligo stock and native seals are unresolved.")
    ligated = g.product("dna_ligated", "Conditionally adapter-ligated DNA fragments",
                        MaterialKind.MOLECULAR, state=ligated_state, inferred=True)
    g.react("dna_adapter_ligation", "INFERRED — ligate adapters to prepared DNA fragments",
            StepKind.LIGATION, ((prepared, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                (ligase, InputRole.CATALYST), (enhancer, InputRole.CONDITION)),
            (ligated,), source=ligation_source,
            geometry=AdapterLigationGeometry.unavailable(
                "The guide supplies the end-prepared duplex reference and specifies a separate adapter. "
                "Study-specific adapter ends, pairing and sealed product remain unassigned.",
                prepared.state, adapter.state))
    conditional_end = deepcopy(prepared.state)
    hairpin_dt = Segment("Reference NEBNext adapter 3′ dT", "T", inferred=True)
    hairpin_body = role("Reference NEBNext hairpin body; historical kit identity unassigned")
    conditional_end.anneal("reference hairpin", (hairpin_body, hairpin_dt), to="top",
                           pair=(hairpin_dt.name, retained_tail.name), unpaired=(hairpin_body.name,),
                           label="Conditional NEBNext hairpin contact")
    conditional_end.ligation_end("reference hairpin", hairpin_dt.name, kind="cohesive",
                                 polarity="3-prime", owner="adapter")
    g.annotate(DetailView(
        "dna_adapter_ligation", "INFERRED — conditional NEBNext hairpin contact",
        "E7370 v9.1_1/23 sections 1–2 describes dA end prep, a separate adapter and optional "
        "USER treatment for NEBNext adapters. The NEB E7335 oligo guide, p. 3, prints a "
        "hairpin with a 3′ dT that pairs with this modeled recipient. The original study "
        "adapter, junction and any USER workup remain unresolved.",
        state=conditional_end,
    ))
    g.declare_reviewed_scope((adapter.id, ligase.id, enhancer.id, "dna_adapter_ligation"), ligation_source)
    cleanup_source = "NEBNext Ultra DNA Library Prep E7370 v9.1_1/23, §3 and §4, conditional guide reference"
    cleanup = g.input("dna_adapter_recovery_reagent",
                      "Guide-reference SPRIselect or AMPure XP recovery; branch unassigned",
                      MaterialKind.SELECTION, inferred=True, source=cleanup_source)
    preindex = g.product("dna_preindex", "Conditionally recovered adapter-bearing DNA for index PCR",
                         MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    excluded = g.product("dna_adapter_recovery_excluded", "Excluded fraction in the guide-reference recovery",
                         MaterialKind.WASTE, inferred=True)
    g.react("dna_preindex_recovery", "INFERRED — recover the ligated DNA before cell-specific indexing",
            StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
            (preindex, excluded), source=cleanup_source, changes_molecule=False)
    g.discard(excluded, "Conditional guide cleanup or size-selection fraction. The original study does not assign partition efficiencies.")
    g.declare_reviewed_scope((cleanup.id, "dna_preindex_recovery"), cleanup_source)
    forward = g.input("genome_index_partner", "Opposing amplification primer; study order unassigned",
                      MaterialKind.OLIGO, source=dna_methods)
    catalyst = g.input("genome_index_polymerase", "Polymerase activity for the cell-specific index PCR",
                       MaterialKind.CATALYST, source=dna_methods)
    dna_endpoint = Construct([*preindex.state.strands["top"].segs, *DNA], name=DNA.name)
    dna_library = g.product("dna_library", "Indexed genome sequencing library",
                            MaterialKind.LIBRARY, state=dna_endpoint)
    g.react("dna_library_prep", "Amplify the selected cell’s DNA with its assigned index primer",
            StepKind.PCR, ((preindex, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                           (indexes, InputRole.STRUCTURAL), (catalyst, InputRole.CATALYST)),
            (dna_library,), source=dna_methods,
            geometry=PCRGeometry.unavailable(preindex.state, reason="Native index primer identity, "
                                             "the opposing contact and adapter processing remain open."))
    g.declare_reviewed_scope((forward.id, catalyst.id), dna_methods)
    g.sequence(dna_library,SequencingPlan(library=dna_endpoint,acquired_roles=("Read 1","Read 2"),limitation="HiSeq2500 paired50 or100 DNA runs; no particular alternative or physical primer/index architecture is assigned."))

    p1 = g.input("p1", "P1 transcript-branch primer", MaterialKind.OLIGO,
                 state=Construct([seg("P1", P1)], name="P1"))
    second_polymerase = g.input("second_polymerase", "second-strand polymerase",
                                MaterialKind.CATALYST)
    rna_methods = "Dey et al. 2015, associated manuscript PMC4374170, For mRNA sequencing, JATS line 74"
    p1_copy = PrimerExtension(
        Construct(rna.state.strands["transcript population"].segs), p1.state, len(P1),
        "The printed P1 footprint crosses the inferred Ad-1x spacer and T7 promoter. "
        "This view selects the transcript-derived strand from the mixed RNA aliquot.")
    p1_coding = p1_copy.product("Representative completed T7 coding strand")
    copied_scene = Scene.duplex(list(p1_coding), label=p1_coding.name)
    genomic = rna.state.strands["genome population"]
    copied_scene.strand("genome population", genomic.segs, label=genomic.label)
    copied_template = g.product(
        "p1_copied_template", "P1-completed cell-barcoded T7 template",
        MaterialKind.MOLECULAR, state=copied_scene, inferred=True)
    g.react("second_strand", "Use P1 to copy the second strand in one cycle", StepKind.EXTENSION,
            ((rna, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
             (second_polymerase, InputRole.CATALYST)), (copied_template,), source=rna_methods)
    other_cells = g.input("other_cdna_templates", "Other P1-completed cDNA samples with non-overlapping barcodes",
                          MaterialKind.MOLECULAR, source=rna_methods)
    pool = g.product("barcoded_cdna_pool", "Pool of independently barcoded cDNA samples",
                     MaterialKind.MOLECULAR, state=copied_template.state)
    g.react("pool_cdna", "Combine barcoded cDNA from independent samples", StepKind.POOL,
            ((copied_template, InputRole.TEMPLATE), (other_cells, InputRole.TEMPLATE)), (pool,),
            changes_molecule=False, source=rna_methods)
    column = g.input("cdna_purification_column", "MessageAmp II cDNA purification column",
                     MaterialKind.SELECTION, source=rna_methods)
    t7_template = g.product("t7_template", "Column-recovered barcoded cDNA pool for IVT",
                            MaterialKind.MOLECULAR, state=pool.state)
    discarded = g.product("cdna_column_reject", "Excluded column flowthrough and washes",
                           MaterialKind.WASTE)
    g.react("recover_cdna_pool", "Purify pooled cDNA on the column before transcription",
            StepKind.CLEANUP, ((pool, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
            (t7_template, discarded), changes_molecule=False, source=rna_methods)
    g.discard(discarded, "Outside the recovered production pool.")
    g.declare_reviewed_scope((other_cells.id, "pool_cdna", column.id, "recover_cdna_pool"), rna_methods)
    g.annotate(DetailView(
        rna.id, "INFERRED — P1 landing on the Ad-1x-bearing strand",
        p1_copy.statement, state=p1_copy.rows()))
    t7_polymerase = g.input("t7_polymerase", "T7 RNA polymerase",
                            MaterialKind.CATALYST)
    arna_state = Scene()
    coding = Construct(t7_template.state.strands["top"].segs).top()
    start = coding.index(T7_PROMOTER) + len(T7_PROMOTER) - len(ARNA.segments[0].top)
    copied_head = "".join(part.top for part in ARNA.segments[:2]).replace("U", "T")
    if coding[start:start + len(copied_head)] != copied_head:
        raise ValueError("The released RNA head must match the P1-completed template")
    arna_state.strand("molecule", tuple(ARNA), at=start, mod3="OH",
                      label="Released single-stranded aRNA in the transcribed register")
    arna_state.ligation_end("molecule", ARNA.segments[-1].name, kind="single-strand",
                            polarity="3-prime", owner="substrate", text="aRNA 3′ hydroxyl")
    arna = g.product("arna", "cell-barcoded antisense RNA copies",
                     MaterialKind.MOLECULAR, state=arna_state)
    ivt_residual = g.product("ivt_residual", "Co-present DNA templates and other IVT carryover",
                             MaterialKind.MOLECULAR, state=t7_template.state, inferred=True)
    g.react("ivt", "T7 transcription for 13 hours with MessageAmp II",
            StepKind.TRANSCRIPTION,
            ((t7_template, InputRole.TEMPLATE),
             (t7_polymerase, InputRole.CATALYST)), (arna,ivt_residual))
    arna_column = g.input("arna_column", "MessageAmp II aRNA cleanup column",
                          MaterialKind.SELECTION, source=rna_methods)
    eluted = g.product("arna_eluate", "Recovered aRNA after unfragmented column cleanup",
                       MaterialKind.MOLECULAR, state=arna.state)
    residual = g.product("arna_column_removed", "Nonretained fraction after aRNA column cleanup",
                         MaterialKind.WASTE)
    g.react("recover_arna", "Recover unfragmented aRNA in two warm column elutions",
            StepKind.CLEANUP, ((arna, InputRole.TEMPLATE), (ivt_residual, InputRole.TEMPLATE),
                               (arna_column, InputRole.SELECTION)), (eluted, residual),
            source=rna_methods)
    g.discard(residual, "Nonretained physical fraction; quantitative DNA partition is unassigned.")
    trace_input = g.product("arna_trace_input", "aRNA analytical aliquot for Bioanalyzer",
                            MaterialKind.QC)
    arna = g.product("arna_retained", "Recovered aRNA retained for native RNA library preparation",
                    MaterialKind.MOLECULAR, state=eluted.state)
    g.react("allocate_arna_trace", "Reserve a separate RNA Pico trace aliquot",
            StepKind.SPLIT, ((eluted, InputRole.TEMPLATE),), (trace_input, arna),
            changes_molecule=False, source=rna_methods)
    pico = g.input("arna_rna_pico", "Bioanalyzer Eukaryote Total RNA Pico chip",
                   MaterialKind.CONDITION, source=rna_methods)
    trace = g.product("arna_measured_trace", "Assessed aRNA aliquot", MaterialKind.QC)
    g.react("assess_arna_trace", "Assess the recovered aRNA quality",
            StepKind.GENERIC, ((trace_input, InputRole.TEMPLATE), (pico, InputRole.CONDITION)),
            (trace,), changes_molecule=False, source=rna_methods)
    g.mark_terminal(Terminal(trace.id, Disposition.QC, "Independent analytical material; no trace acceptance threshold assigned."))
    g.declare_reviewed_scope((arna_column.id, "recover_arna", "allocate_arna_trace",
                              pico.id, "assess_arna_trace"), rna_methods)
    cel_ligation_source = ("Dey et al. Methods cite Hashimshony et al. 2012, "
                           "Detailed Protocol, ‘Ligate 3’ adapter’; Illumina TruSeq Small RNA oligo reference")
    ra3 = Segment("TruSeq RA3", TRUSEQ_SMALL_RNA_RA3, inferred=True)
    ra3_stock = Scene()
    ra3_stock.strand("RA3", (ra3,), label="INFERRED — cited TruSeq RA3 body")
    ra3_stock.ligation_end("RA3", ra3.name, kind="single-strand", polarity="5-prime",
                           text="RA3 5′ ligating terminus; modification unassigned")
    cel_adapter = g.input(
        "cel_adapter", "Illumina RA3 from the cited CEL-Seq method",
        MaterialKind.ADAPTER, state=ra3_stock, source=cel_ligation_source)
    cel_ligase = g.input("cel_ligase", "Truncated T4 RNA ligase 2",
                         MaterialKind.CATALYST, source=cel_ligation_source)
    retained_rna = arna.state.strands["molecule"].segs
    ligated_rna = Construct((*retained_rna, *cel_adapter.state.strands["RA3"].segs),
                            name="RA3-ligated antisense RNA")
    rna_ligated = g.product(
        "rna_ligated", "3-prime-adapter-ligated antisense RNA",
        MaterialKind.MOLECULAR, state=molecule("adapter-ligated aRNA", tuple(ligated_rna),
            junctions=((retained_rna[-1].name, ra3.name, "INFERRED — 3′ aRNA to RA3"),)),
        inferred=True, source=cel_ligation_source)
    g.react(
        "adapt_rna", "INFERRED aRNA sequence — ligate the cited RA3 adapter at the RNA 3′ end",
        StepKind.LIGATION,
        ((arna, InputRole.TEMPLATE), (cel_adapter, InputRole.STRUCTURAL),
         (cel_ligase, InputRole.CATALYST)),
        (rna_ligated,), geometry=AdapterLigationGeometry.known(
            "single-strand", arna.state, cel_adapter.state,
            statement="The inferred TruSeq RA3 arm follows the named historical reagent. "
                      "RA3 joins at its 5′ end to the aRNA 3′ hydroxyl. "
                      "The ligating modifications and genomic junction base remain unassigned."))
    rtp = Construct((seg("TruSeq RTP", "GCCTTGGCACCCGAGAATTCCA", inferred=True),),
                    name="TruSeq RNA RT primer")
    rna_rt_primer = g.input(
        "rna_rt_primer", "CEL-Seq library RT primer (RTP)", MaterialKind.OLIGO, inferred=True,
        state=rtp, source=cel_ligation_source)
    rtp_copy = PrimerExtension(
        ligated_rna,
        rtp, len(ra3.top),
        "The cited CEL-Seq protocol uses TruSeq RTP, whose 3′ end spans the RA3 adapter.")
    cdna_reference = rtp_copy.product("Inferred CEL-Seq library cDNA")
    library_rt_enzyme=g.input("rna_library_rt_enzyme","historical CEL-Seq library reverse transcriptase; exact component unassigned",MaterialKind.CATALYST,
        source=SOURCE+" cites historical CEL-Seq finishing; no component-specific enzyme inheritance established")
    rna_adapted = g.product(
        "rna_adapted", "reverse-transcribed CEL-Seq library template",
        MaterialKind.MOLECULAR, state=cdna_reference, chemical_state=cdna_reference, inferred=True,
        source=SOURCE + " (CEL-Seq finishing delegated)")
    g.react(
        "rna_library_rt", "Reverse-transcribe the adapter-ligated aRNA",
        StepKind.REVERSE_TRANSCRIPTION,
        ((rna_ligated, InputRole.TEMPLATE), (rna_rt_primer, InputRole.STRUCTURAL),
         (library_rt_enzyme, InputRole.CATALYST)), (rna_adapted,))

    reviewed = [
        "cell_lysate", "ad1", "rt", "reverse_transcribe", "ad2",
        "strand_polymerase", "random_prime", "quasilinear_cycles", "split",
        "p2_forward", "p2_polymerase", "p2_pcr", "p3_biotin",
        "p3_program", "p3_pcr", "shearing", "sonicate", "streptavidin",
        "deplete_ad2", "dna_library_prep", "dna_library", "p1", "second_polymerase",
        "second_strand", "t7_polymerase", "ivt", "cel_adapter", "cel_ligase", "adapt_rna",
        "rna_ligated", "rna_rt_primer", "rna_library_rt_enzyme", "rna_library_rt",
    ]
    rp1_contact = seg("RP1 3′ annealing region", RA5[:21], inferred=True)
    rp1 = Construct((seg("RP1 5′ P5 arm", P5, inferred=True), rp1_contact),
                    name="TruSeq RP1")
    first_pcr_copy = PrimerExtension(
        cdna_reference, rp1, len(rp1_contact.top),
        "RP1 can copy the selected single-stranded cDNA from the inferred RA5-derived "
        "region. The indexed primer member and full amplicon remain unassigned.")
    rna_forward = g.input("rna_forward", "CEL-Seq RP1 reference primer",
                          MaterialKind.OLIGO, state=rp1, inferred=True, source=cel_ligation_source)
    rna_reverse = g.input("rna_reverse", "CEL-Seq RPIX indexed primer family; member unassigned",
                          MaterialKind.OLIGO, source=cel_ligation_source)
    rna_pol=g.input("rna_polymerase","CEL-Seq library PCR reagent; versioned recipe not reconstructed",MaterialKind.CATALYST)
    daughter = first_pcr_copy.product("Inferred CEL-Seq RP1 first PCR daughter")
    daughter_view = Scene()
    daughter_view.strand("RP1 daughter", list(daughter))
    daughter_view.strand("original cDNA", list(cdna_reference),
                         label="Original cDNA still present in the PCR reaction")
    seeded = g.product("rna_pcr_first_daughter", "Representative first copy and retained original",
                       MaterialKind.MOLECULAR, state=daughter_view,
                       chemical_state=daughter, inferred=True)
    prior_ports = ((rna_forward, InputRole.STRUCTURAL),
                   (rna_reverse, InputRole.STRUCTURAL), (rna_pol, InputRole.CATALYST))
    carried_ports = tuple(
        (g.product(stock.id + "_carried", stock.label + " in the same PCR mixture",
                   stock.kind, state=stock.state, inferred=stock.inferred, source=stock.source), port)
        for stock, port in prior_ports
    )
    g.react("rna_pcr_first_extension", "INFERRED — extend the cited RP1 on selected cDNA",
            StepKind.EXTENSION, ((rna_adapted, InputRole.TEMPLATE), *prior_ports),
            (seeded, *(stock for stock, _ in carried_ports)),
            geometry=first_pcr_copy, source=cel_ligation_source)
    rna_library=g.product("rna_library","cell-barcoded transcriptome sequencing library",MaterialKind.LIBRARY,state=RNA)
    g.react("rna_library_pcr","PCR-complete the CEL-Seq-derived library",StepKind.PCR,
        ((seeded,InputRole.TEMPLATE), *carried_ports), (rna_library,),
        geometry=StrandPCRGeometry(
            seeded.state, (PCRStrandContact(
                "original cDNA", carried_ports[0][0].id, rp1, first_pcr_copy.anneal_nt,
            ),),
            "The same RT-derived strand supports the checked RP1 contact in the selected "
            "inferred lineage. The exact indexed primer, its landing on the daughter and "
            "the full PCR product remain unassigned.",
        ), source=cel_ligation_source)
    g.sequence(rna_library,SequencingPlan(library=RNA,acquired_roles=("Read 1","Read 2"),read_lengths={"Read 1":100,"Read 2":100},limitation="Published paired100 RNA run retained; actual CEL-Seq primer/index geometry and exact read allocations remain unassigned."))
    reviewed.extend(("rna_forward","rna_reverse","rna_polymerase","rna_pcr_first_extension","rna_library_pcr","rna_library"))
    g.annotate(SourceDiscrepancy(
        "ad2", "Ad-2 3′ end: eight random nucleotides or GGG/TTT?",
        (SourceClaim("Article main text p.2 (PMC PDF text line 77)",
                     "Ad-2 has a defined 27-nt 5′ sequence followed by 8 random nucleotides"),
         SourceClaim("Supplementary Fig. 3 legend and Supplementary Note (publisher supplement text lines 268, 1404)",
                     "the 3′ end of Ad-2 has the sequence GGG or TTT (citing Zong et al. MALBAC)")),
        "Draw the 8-nt variable region as 5 random nt plus a named terminal GGG-or-TTT placeholder triplet; total length 8 nt.",
        "Both statements are printed in the published article and its supplement; the supplement also reports GGG/TTT as the dominant observed 3-mer binding sites (~70% of reads).",
        "The complete Ad-2 primer mix is not printed in DR-seq; whether the 8 variable positions include the fixed triplet is taken from the supplement, not from an order sheet."))
    g.annotate(Highlight(
        "p3_pcr", "Biotin-P3 is not identical to P2",
        "Printed P3 differs from printed P2 (the Ad-2 handle) at positions "
        + ", ".join(map(str, p3_mismatch_positions()))
        + "; the first four cycles anneal at 46 °C. The Methods do not explain the difference, so the page keeps both printed sequences."))
    g.annotate(Highlight("reverse_transcribe","RNA-template disposition remains unassigned",
        "The state tracks the co-amplification substrates, genomic DNA and first-strand cDNA. RNA-template recovery after initial RT is not reconstructed, and no physical removal/destruction is declared."))
    g.annotate(Highlight("rna_library_rt","Separate historical library-RT component and RNA fate",
        "ArrayScript belongs to the original cellular RT. Its use is not inferred for the later CEL-Seq library RT; that catalyst is unassigned. The library RT produces ssDNA, while the RNA template's subsequent disposition remains unassigned, not a presumed physical discard."))
    g.declare_reviewed_scope(reviewed, SOURCE)
    return g.require_publishable()
