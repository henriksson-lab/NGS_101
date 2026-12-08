"""AIRR Community bulk UMI 5-prime-RACE BCR library."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

TITLE = "Bulk UMI 5′-RACE AIRR-seq — B-cell receptor repertoires"
NOTES = "01_airr-umi-5-race.html"
SOURCE = ('Authoritative protocol: <a href="https://doi.org/10.1007/978-1-0716-2115-8_19">Gupta et al., AIRR Community (2022)</a>, '
          'Methods Mol Biol 2453, chapter 19 (open access as NCBI Bookshelf NBK586949), describing the Takara SMARTer Human BCR IgG IgM H/K/L Profiling Kit.')
SUMMARY = "Oligo(dT)-primed SMART reverse transcription places a 12-nt UMI and universal handle at the transcript 5′ end. Semi-nested constant-region PCR then captures complete BCR V(D)J regions and adds dual Illumina indices."
CAVEAT = ("The chapter states that “primers from the vendor are not available”: the dT primer, SMART UMI Oligo, PCR1 and PCR2 primer bases "
          "and the complete adapter arms are not printed. Published molecular roles, lengths, index sequences and Read 1/Read 2 orientation are shown "
          "without inventing bases or primer landing sites. Figure 5 labels the post-UMI linker as 4 bp followed by an unsized "
          "template-switch block, while the text trims 12 + 7 = 19 Read 2 bases; the model keeps the published 7-base linker/template-switch total.")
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

FINAL_LIBRARY = Construct([
    seg("P5 arm", "[P5 arm]", "p5", placeholder=True),
    seg("eight-base i5 sample index", "J" * 8, "cbc", placeholder=True,
        feature=feature("sample_index_i5", "sample_index", "whitelist",
                        whitelist="chapter section 2.2.3: D501-D504 on hBCR PCR2 Ig reverse 1-4 (MiSeq read strings)")),
    seg("Read 1 entry site", "[Read 1 site]", "r1", placeholder=True),
    seg("C-region primer + 7N (27–30 bp, Fig. 5)", "C" * 30, placeholder=True),
    seg("constant/CDR3/V(D)J/leader region (length variable)", "V" * 300, placeholder=True),
    Segment("Copied linker/template-switch interval in the published Read 2 example",
            revcomp(READ2_LINKER_EXAMPLE), inferred=True,
            note="Complementary library-strand orientation. Contributions of the kit linker "
                 "and template-switch junction are not separately assigned."),
    UMI_REGION,
    seg("Read 2 entry site", "[Read 2 site]", "r2", placeholder=True),
    seg("eight-base i7 sample index", "I" * 8, "cbc", placeholder=True,
        feature=feature("sample_index_i7", "sample_index", "whitelist",
                        whitelist="chapter section 2.2.2: D701-D712 on hBCR PCR2 Universal Forward 1-12")),
    seg("P7 arm", "[P7 arm]", "p7", placeholder=True),
], name="dual-index bulk BCR AIRR-seq library")
SWITCHED_CDNA = Construct([
    seg("RT primer and constant-side cDNA", "[RT primer and constant-region cDNA]", placeholder=True),
    seg("BCR cDNA", "[BCR cDNA]", placeholder=True),
    seg("template-switch linker", "L" * SMART_LINKER_LENGTH, placeholder=True),
    UMI_REGION,
    seg("SMART universal handle", "[SMART universal handle]", placeholder=True),
], name="Template-switched first strand")
PCR1_TEMPLATE = Construct([
    seg("outer constant-region PCR1 end", "[outer constant-region end]", placeholder=True),
    *list(SWITCHED_CDNA)[1:],
], name="Chain-specific PCR1 product before indexing")

SEQ_PRIMERS = ()
FINAL_CAPTION = ("Read 1 starts in the BCR constant-region side (C-region primer + 7N, 27–30 bp in Fig. 5); Read 2 starts at the SMART end, "
                 "reads the 12-base UMI and then the seven-base linker/template-switch sequence before the leader and V region. "
                 "Fig. 5 draws each adapter end (P5 + i5 + Read 1, P7 + i7 + Read 2) as about 70 bp; their bases are not printed.")
SEQUENCING_ENDING = ("The chapter specifies MiSeq Reagent Kit v3, paired-end 2 × 300 with a 10% PhiX spike-in. Paired reads cover constant-region identity and the rearranged variable region. "
                     "The first 19 Read 2 bases are the 12-nt UMI followed by the seven-base linker/template-switch sequence. "
                     "Dual eight-base indexes (D701–D712 i7 on the universal forward primers, D501–D504 i5 on the constant-region reverse primers) identify the sample.")
SEQUENCING_UNAVAILABLE = "The source explicitly says the vendor primers are unavailable. It gives the read orientation and index/UMI lengths, but not exact sequencing-primer sequences from which binding could be computed."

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
    final = library_scene(states["library"].state)
    w = Workflow(MolecularState(INITIAL_NAME, states["bcr_mrna"].state), track_graph=False)
    w.react("Copy the RNA and add a UMI by template switching", cdna.rows(), name="UMI-tagged first-strand cDNA",
            note="Reverse transcription starts at poly(A). Template switching copies the 12-base "
                 "UMI and universal handle onto the first strand.")
    w.react("PCR1 from universal handle to constant region", pcr1.rows(), name="Chain-specific PCR1 amplicon",
            note="Separate IgG, IgM, kappa and lambda reverse primers retain complete V(D)J plus part of the constant region.")
    w.react("Add sample-indexed ends and recover the library size fraction", final.rows(),
            name="Retained dual-index library",
            note="Semi-nested PCR2 adds the platform arms and both indexes. Two-sided bead "
                 "selection recovers the retained size fraction.")
    return w


def library_scene(construct):
    return Scene.duplex(list(construct), label="semi-nested PCR2 library",
                        unpaired=tuple(s.name + "'" for s in construct if s.is_role_token()))


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    rna=graph.input("bcr_mrna","polyadenylated BCR mRNA",MaterialKind.MOLECULAR,
                    primary=True, state=INITIAL_ROWS)
    oligo_dt=graph.input("oligo_dt","proprietary oligo-dT RT primer",MaterialKind.OLIGO,
                         inferred=True,source=SOURCE+" (vendor sequence unavailable)")
    rt=graph.input("reverse_transcriptase","SMARTScribe reverse transcriptase (42 °C 90 min, 70 °C 10 s)",
                   MaterialKind.CATALYST)
    first=graph.product("first_strand","oligo-dT-primed BCR cDNA",MaterialKind.MOLECULAR,
                        inferred=True,source=SOURCE+" (vendor handle bases unavailable)")
    graph.react("reverse_transcribe","Denature RNA with dT primer and BCR enhancer (72 °C 3 min), then prime RT from poly(A)",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna,InputRole.TEMPLATE),(oligo_dt,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(first,))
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
    graph.react("pcr1","PCR1 (18 cycles, one IgG/IgM/IgK/IgL reverse primer per reaction)",
                StepKind.PCR,
                ((switched,InputRole.TEMPLATE),(universal,InputRole.STRUCTURAL),
                 (constant,InputRole.STRUCTURAL),*pcr_mix),
                (pcr1,),geometry=PCRGeometry.unavailable(
                    switched.state, reason="PCR1 uses the universal SMART handle and chain-specific "
                    "constant-region primer on the template-switched cDNA; exact sites remain open."))
    aliquot = graph.product("pcr1_aliquot", "1 µL of the matching PCR1 product",
                            MaterialKind.MOLECULAR, state=pcr1.state)
    remainder = graph.product("pcr1_remainder", "Remaining chain-specific PCR1 material",
                              MaterialKind.MOLECULAR, state=pcr1.state)
    graph.react("allocate_pcr2", "Transfer the matching PCR1 aliquot to the PCR2 tube",
                StepKind.SPLIT, ((pcr1, InputRole.TEMPLATE),), (aliquot, remainder))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Only the selected PCR2 transfer is represented."))
    nested_f=graph.input("nested_forward","indexed universal PCR2 forward primer",
                         MaterialKind.OLIGO,inferred=True,
                         source=SOURCE+" (vendor sequence unavailable)")
    nested_r=graph.input("nested_reverse","One matching chain-specific indexed PCR2 reverse primer",
                         MaterialKind.OLIGO,inferred=True,
                         source=SOURCE+" (vendor sequences unavailable)")
    amplified=graph.product("pcr2_product","indexed PCR2 BCR amplicons",MaterialKind.MOLECULAR,
                          state=FINAL_LIBRARY,inferred=True,
                          source=READ2_EXAMPLE_SOURCE)
    graph.react("pcr2","Semi-nested PCR2 adds P7/i7 (forward) and P5/i5 (reverse); 16–25 cycles per Table 1",StepKind.PCR,
                ((aliquot,InputRole.TEMPLATE),(nested_f,InputRole.STRUCTURAL),
                 (nested_r,InputRole.STRUCTURAL),*pcr_mix),
                (amplified,),geometry=PCRGeometry.unavailable(
                    aliquot.state, reason="The chapter gives the primer roles and index strings; the complete PCR2 oligos and sites remain open."))
    beads=graph.input("nucleomag","NucleoMag NGS beads: 25 µL then 10 µL to the supernatant",
                      MaterialKind.SELECTION)
    library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                          state=FINAL_LIBRARY,inferred=True,
                          source=SOURCE+" (adapter/primer bases not printed)")
    first_beads=graph.product("first_bead_fraction","material bound by the first 25 µL bead addition",
                              MaterialKind.WASTE)
    final_sup=graph.product("second_supernatant","supernatant left unbound after the 10 µL bead addition",
                            MaterialKind.WASTE)
    graph.react("size_select","Two-sided bead size selection; elute library in 17 µL",
                StepKind.SELECTION,((amplified,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                (library,first_beads,final_sup))
    graph.discard(first_beads,"first bead pellet is discarded; the library stays in its supernatant")
    graph.discard(final_sup,"second-binding supernatant is discarded; the library is bead-bound")
    graph.sequence(library,SequencingPlan(
        limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope((
        "bcr_mrna","oligo_dt","reverse_transcriptase","reverse_transcribe",
        "smart_umi","template_switch","universal_primer","constant_primer",
        "pcr_polymerase","pcr1","allocate_pcr2","nested_forward","nested_reverse","pcr2",
        "pcr2_product","nucleomag","size_select","library"),SOURCE)
    return graph.require_publishable()
