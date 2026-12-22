"""AIRR Community bulk UMI 5-prime-RACE BCR library."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from batch_ngs import seg
import illumina as il
import seqprimers as sp
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

TITLE = "Bulk UMI 5′-RACE AIRR-seq — B-cell receptor repertoires"
NOTES = "01_airr-umi-5-race.html"
SOURCE = ('Authoritative protocol: <a href="https://doi.org/10.1007/978-1-0716-2115-8_19">Gupta et al., AIRR Community (2022)</a>, '
          'Methods Mol Biol 2453, chapter 19 (open access as NCBI Bookshelf NBK586949), describing the Takara SMARTer Human BCR IgG IgM H/K/L Profiling Kit.')
SUMMARY = "Oligo(dT)-primed SMART reverse transcription places a 12-nt UMI and universal handle at the transcript 5′ end. Semi-nested constant-region PCR then captures complete BCR V(D)J regions and adds dual Illumina indices."
VENDOR_OVERVIEW = "https://catalog.takara-bio.co.jp/PDFS/smarter_hbcr_kit.pdf"
ILLUMINA_HT = ("https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/"
              "illumina-adapter-sequences_1000000002694-00.pdf")
END_EVIDENCE = ("Chapter Fig. 5 and §2.2, Takara kit 634467 2019 workflow and Illumina "
                "1000000002694 v00 pp. 15–16 (compatible TruSeq HT arms)")
PCR_PRIMER_EXCEPTIONS = {
    "pcr1": "Chapter §3.4 names the hBCR universal forward and chain-specific reverse stocks. "
            "Neither the chapter nor the Takara kit 634467 workflow prints these oligos.",
    "pcr2": "Chapter §2.2 lists the D-series index words and §3.5 names the stocks. "
            "The compatible 5′ tails are shown. The chapter and Takara kit overview do not print the 3′ hBCR annealing portions.",
}
READ2_LINKER_EXAMPLE = "GTACGGG"
READ2_EXAMPLE_SOURCE = "Gupta et al., chapter 19, §3.10 step 5, published Read 2 FASTQ annotation"
UMI_LENGTH = 12
SMART_LINKER_LENGTH = 7  # "-len 7": linker + template switch (Subheading 3.10 step 5)
C_PRIMER_SPAN = "27–30 bp"  # Fig. 5: "C-region primer + 7N"
# Section 2.2.2: hBCR PCR2 Universal Forward 1-12 carry these Illumina i7 indexes.
I7_INDEXES = (("D701", "ATTACTCG"), ("D702", "TCCGGAGA"), ("D703", "CGCTCATT"),
              ("D704", "GAGATTCC"), ("D705", "ATTCAGAA"), ("D706", "GAATTCGT"),
              ("D707", "CTGAAGCT"), ("D708", "TAATGCGC"), ("D709", "CGGCTATG"),
              ("D710", "TCCGCGAA"), ("D711", "TCTCGCGC"), ("D712", "AGCGATAG"))
# Section 2.2.3: hBCR PCR2 IgG/IgM/IgK/IgL Reverse 1-4 carry these i5 indexes,
# "as read on a MiSeq instrument" (read strings, not placed as library bases).
I5_INDEXES = (("D501", "TATAGCCT"), ("D502", "ATAGAGGC"), ("D503", "CCTATCCT"),
              ("D504", "GGCTCTGA"))

UMI_REGION = seg("twelve-base molecular UMI", "U" * UMI_LENGTH, "umi", placeholder=True,
                 feature=feature("bcr_molecule_umi", "umi", "random"))

I7_EXAMPLE = "CGCTCATT"
I5_EXAMPLE = "TATAGCCT"
COPIED_INTERVAL = Segment(
    "Copied linker/template-switch interval in the published Read 2 example",
    revcomp(READ2_LINKER_EXAMPLE), inferred=True,
    note="Complementary library-strand orientation. The original does not separate the two contributions.",
)

P5_TAIL = (
    Segment("inferred P5", il.P5, "p5", inferred=True),
    Segment("D501 i5", I5_EXAMPLE, "cbc", inferred=True,
            feature=feature("sample_index_i5", "sample_index", "fixed")),
    Segment("inferred Read 1 footprint", il.TRUSEQ_READ1, "r1", inferred=True),
)
P7_TAIL = (
    Segment("inferred P7", il.P7, "p7", inferred=True),
    Segment("D703 i7 on the PCR primer", revcomp(I7_EXAMPLE), "cbc", inferred=True),
    Segment("inferred Read 2 footprint", il.TRUSEQ_READ2, "r2", inferred=True),
)
FINAL_LIBRARY = Construct([
    *P5_TAIL,
    seg("C-region primer + 7N (27–30 bp, Fig. 5)", "N" * 30, placeholder=True),
    seg("constant/CDR3/V(D)J/leader region (length variable)", "XXXXXXXX...", placeholder=True),
    COPIED_INTERVAL,
    UMI_REGION,
    Segment("inferred Read 2 footprint complement", revcomp(P7_TAIL[2].top), "r2", inferred=True),
    Segment("D703 i7", revcomp(P7_TAIL[1].top), "cbc", inferred=True,
            feature=feature("sample_index_i7", "sample_index", "fixed")),
    Segment("inferred P7 complement", revcomp(P7_TAIL[0].top), "p7", inferred=True),
], name="Compatible D501/D703 bulk BCR AIRR-seq library")
SWITCHED_CDNA = Construct([
    seg("RT primer and constant-side cDNA", "[RT primer and constant-region cDNA]", placeholder=True),
    seg("BCR cDNA", "[BCR cDNA]", placeholder=True),
    COPIED_INTERVAL,
    UMI_REGION,
    seg("SMART universal handle", "[SMART universal handle]", placeholder=True),
], name="Template-switched first strand")
PCR1_TEMPLATE = Construct([
    seg("outer constant-region PCR1 end", "[outer constant-region end]", placeholder=True),
    *list(SWITCHED_CDNA)[1:],
], name="Chain-specific PCR1 product before indexing")

SEQ_PRIMERS = tuple(sp.TRUSEQ[role] for role in ("R1", "I1", "R2"))
FINAL_CAPTION = ("Inferred TruSeq HT-compatible duplex for the chapter’s D501/D703 example. "
                 "Read 1 enters the constant-region side. Read 2 enters the 12-base UMI "
                 "and the seven-base copied interval before the leader and V region.")
SEQUENCING_LIMITATION = ("The chapter identifies the primer and adapter roles. "
                        "The outer arms and illustrated mate contacts are inferred from the matched "
                        "Illumina index family. the chapter states that the vendor primers are not available, "
                        "and the chapter reports neither native footprint boundaries nor an instrument run record.")

_initial = Scene()
_initial.strand("mRNA", [seg("BCR transcript", "R" * 54, placeholder=True),
                         seg("representative poly(A) interval", "A" * 18)],
                label="polyadenylated BCR mRNA")
INITIAL_ROWS = tuple(_initial.rows()); INITIAL_NAME = "Bulk BCR mRNA"


def workflow(graph):
    states = graph.materials
    cdna_product = states["switched"].state
    cdna = Scene()
    cdna.strand("cDNA", list(cdna_product), label=cdna_product.name)
    cdna.mark("cDNA", UMI_REGION.name, "one UMI per parental cDNA")
    pcr1_product = states["pcr1_product"].state
    pcr1 = Scene.duplex(list(pcr1_product), label=pcr1_product.name,
                        unpaired=tuple(s.name + "'" for s in pcr1_product if s.is_role_token()))
    pcr1.mark("top", "outer constant-region PCR1 end", "IgG / IgM / IgK / IgL reverse primer")
    amplified = library_scene(states["pcr2_product"].state)
    final = library_scene(states["library"].state)
    w = Workflow(MolecularState(INITIAL_NAME, states["bcr_mrna"].state), track_graph=False)
    w.react("Copy the RNA and add a UMI by template switching", cdna.rows(), name="UMI-tagged first-strand cDNA",
            note="Reverse transcription starts at poly(A). Template switching copies the 12-base "
                 "UMI and universal handle onto the first strand.")
    w.react("PCR1 from universal handle to constant region", pcr1.rows(), name="Chain-specific PCR1 amplicon",
            note="Separate IgG, IgM, kappa and lambda reverse primers retain complete V(D)J plus part of the constant region.")
    w.react("Add both sample-indexed arms by semi-nested PCR", amplified.rows(),
            name="Dual-index PCR2 product",
            note="The constant-region PCR2 primer adds the candidate P5–D501 arm. "
                 "The universal PCR2 primer adds the candidate P7–D703 arm at the SMART end.")
    w.react("Retain the library size fraction", final.rows(), name="Size-selected dual-index library",
            note="The selected duplex retains both arms and the example interval after bead cleanup.")
    return w


def library_scene(construct):
    return Scene.duplex(list(construct), label="semi-nested PCR2 library",
                        unpaired=tuple(s.name + "'" for s in construct if s.is_role_token()))


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    rna=graph.input("bcr_mrna","polyadenylated BCR mRNA",MaterialKind.MOLECULAR,
                    primary=True, state=INITIAL_ROWS)
    oligo_dt=graph.input("oligo_dt","kit dT Primer (chapter: “Primers from the vendor are not available”)",
                         MaterialKind.OLIGO,inferred=True,
                         source=SOURCE+" §2.1 item 3 and Takara kit 634467 workflow; neither prints the dT Primer")
    rt=graph.input("reverse_transcriptase","SMARTScribe reverse transcriptase",
                   MaterialKind.CATALYST)
    rt_program=graph.input("rt_program","72 °C 3 min denaturation with BCR enhancer; RT 42 °C 90 min, 70 °C 10 s",
                           MaterialKind.CONDITION, source=SOURCE+" Subheading 3.3")
    first=graph.product("first_strand","oligo-dT-primed BCR cDNA",MaterialKind.MOLECULAR,
                        inferred=True,source=SOURCE+" (vendor handle bases unavailable)")
    graph.react("reverse_transcribe","Prime reverse transcription from poly(A)",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna,InputRole.TEMPLATE),(oligo_dt,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST),(rt_program,InputRole.CONDITION)),(first,))
    smart=graph.input("smart_umi","12-nt-UMI SMART template-switch oligo",
                      MaterialKind.OLIGO,inferred=True,
                      source=SOURCE+" (vendor sequence unavailable)")
    switched=graph.product("switched","UMI-tagged template-switched BCR cDNA",
                           MaterialKind.MOLECULAR, state=SWITCHED_CDNA)
    graph.react("template_switch","Install the UMI and universal 5-prime handle",
                StepKind.TEMPLATE_SWITCHING,
                ((first,InputRole.TEMPLATE),(smart,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(switched,))
    universal=graph.input("universal_primer","universal SMART PCR1 primer",
                          MaterialKind.OLIGO,inferred=True,
                          source=SOURCE+" (vendor sequence unavailable)")
    constant=graph.input("constant_primer","One chain-specific constant-region PCR1 reverse primer",
                         MaterialKind.OLIGO,inferred=True,
                         source=SOURCE+" (vendor sequences unavailable)")
    polymerase=graph.input("pcr_polymerase","PrimeSTAR GXL DNA polymerase",
                           MaterialKind.CATALYST)
    pcr_reagent_source = SOURCE + " Subheadings 3.4 and 3.5"
    buffer = graph.input("pcr_buffer", "PrimeSTAR GXL PCR buffer added separately",
                         MaterialKind.CONDITION, source=pcr_reagent_source)
    dntps = graph.input("pcr_dntps", "dNTP mixture added separately", MaterialKind.MOLECULAR,
                        source=pcr_reagent_source)
    water = graph.input("pcr_water", "Nuclease-free reaction water", MaterialKind.CONDITION,
                        source=pcr_reagent_source)
    graph.declare_reviewed_scope((buffer.id, dntps.id, water.id), pcr_reagent_source)
    pcr_mix = ((polymerase, InputRole.CATALYST), (buffer, InputRole.CONDITION),
               (dntps, InputRole.STRUCTURAL), (water, InputRole.CONDITION))
    pcr1=graph.product("pcr1_product","chain-specific complete-V(D)J PCR1 amplicons",
                       MaterialKind.MOLECULAR, state=PCR1_TEMPLATE)
    pcr1_cycles=graph.input("pcr1_cycles","18 PCR1 cycles",MaterialKind.CONDITION,
                            source=SOURCE+" Subheading 3.4")
    pcr2_cycles=graph.input("pcr2_cycles","16–25 PCR2 cycles per Table 1",MaterialKind.CONDITION,
                            source=SOURCE+" Subheading 3.5, Table 1")
    graph.declare_reviewed_scope((pcr1_cycles.id,), SOURCE+" Subheading 3.4")
    graph.declare_reviewed_scope((pcr2_cycles.id,), SOURCE+" Subheading 3.5, Table 1")
    graph.declare_reviewed_scope((rt_program.id,), SOURCE+" Subheading 3.3")
    graph.react("pcr1","PCR1 with one IgG/IgM/IgK/IgL reverse primer per reaction",
                StepKind.PCR,
                ((switched,InputRole.TEMPLATE),(universal,InputRole.STRUCTURAL),
                 (constant,InputRole.STRUCTURAL),*pcr_mix,(pcr1_cycles,InputRole.CONDITION)),
                (pcr1,),geometry=PCRGeometry.unavailable(
                    switched.state, reason="PCR1 uses the universal SMART handle and chain-specific "
                    "constant-region primer on the template-switched cDNA. the chapter and the Takara kit "
                    "overview do not print either primer, so their sites cannot be placed."))
    aliquot = graph.product("pcr1_aliquot", "1 µL of the matching PCR1 product",
                            MaterialKind.MOLECULAR, state=pcr1.state)
    remainder = graph.product("pcr1_remainder", "Remaining chain-specific PCR1 material",
                              MaterialKind.MOLECULAR, state=pcr1.state)
    graph.react("allocate_pcr2", "Transfer the matching PCR1 aliquot to the PCR2 tube",
                StepKind.SPLIT, ((pcr1, InputRole.TEMPLATE),), (aliquot, remainder))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Only the selected PCR2 transfer is represented."))
    nested_f=graph.input("nested_forward","indexed universal PCR2 forward primer",
                         MaterialKind.OLIGO,inferred=True, source=END_EVIDENCE,
                         state=Construct([*P7_TAIL, seg("universal annealing portion", "[3′ part not printed in chapter or kit overview]", placeholder=True)]))
    nested_r=graph.input("nested_reverse","One matching chain-specific indexed PCR2 reverse primer",
                         MaterialKind.OLIGO,inferred=True, source=END_EVIDENCE,
                         state=Construct([*P5_TAIL, seg("constant-region annealing portion", "[3′ part not printed in chapter or kit overview]", placeholder=True)]))
    amplified=graph.product("pcr2_product","indexed PCR2 BCR amplicons",MaterialKind.MOLECULAR,
                          state=FINAL_LIBRARY,inferred=True,
                          source=READ2_EXAMPLE_SOURCE + "; " + END_EVIDENCE)
    graph.react("pcr2","Semi-nested PCR2 adds P7/i7 (forward) and P5/i5 (reverse)",StepKind.PCR,
                ((aliquot,InputRole.TEMPLATE),(nested_f,InputRole.STRUCTURAL),
                 (nested_r,InputRole.STRUCTURAL),*pcr_mix,(pcr2_cycles,InputRole.CONDITION)),
                (amplified,),geometry=PCRGeometry.unavailable(
                    aliquot.state, reason="The chapter gives the primer roles and index strings. the chapter and Takara kit overview do not "
                    "print the 3′ hBCR annealing portions of the PCR2 oligos, so their sites cannot be placed."))
    beads=graph.input("nucleomag","NucleoMag NGS beads: 25 µL then 10 µL to the supernatant",
                      MaterialKind.SELECTION)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                          state=FINAL_LIBRARY,inferred=True,
                          source=END_EVIDENCE)
    first_beads=graph.product("first_bead_fraction","material bound by the first 25 µL bead addition",
                              MaterialKind.WASTE)
    final_sup=graph.product("second_supernatant","supernatant left unbound after the 10 µL bead addition",
                            MaterialKind.WASTE)
    graph.react("size_select","Two-sided bead size selection; elute library in 17 µL",
                StepKind.SELECTION,((amplified,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (library,first_beads,final_sup))
    graph.discard(first_beads,"first bead pellet is discarded; the library stays in its supernatant")
    graph.discard(final_sup,"second-binding supernatant is discarded; the library is bead-bound")
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS, limitation=SEQUENCING_LIMITATION,
        acquisition="declared", acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        unplaced_reads=(sp.read_spec("Index 2 (i5)", "8-nt identifier", "D501 in the reported MiSeq orientation", "demultiplex"),),
        read_lengths={"Read 1": 300, "Read 2": 300}, read_length_basis="recommended",
        read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex", "Read 2": "extract_then_include"},
    ))
    graph.declare_reviewed_scope((
        "bcr_mrna","oligo_dt","reverse_transcriptase","reverse_transcribe",
        "smart_umi","template_switch","universal_primer","constant_primer",
        "pcr_polymerase","pcr1","allocate_pcr2","nested_forward","nested_reverse","pcr2",
        "pcr2_product","nucleomag","size_select","library"),SOURCE)
    return graph.require_publishable()
