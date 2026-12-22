"""Zubradt et al. genome-wide DMS-MaPseq molecular model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import (Construct, Row, Scene, Segment, circle_rows, feature,
                      oligo, revcomp)
from circular import circularize_ssdna
from circular import CircularizationGeometry
import illumina as il
from protocol_model import role
from adapter_ligation import reported_adapter_end
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
import seqprimers as sp

TITLE = "DMS-MaPseq — mutations report RNA structure"
NOTES = "01_dms-mapseq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nmeth.4057">Zubradt et al., <i>Nature Methods</i> (2017)</a>.'
SUMMARY = "The walkthrough starts with size-selected, DMS-modified RNA carrying the ligated 3′ linker. TGIRT records lesions as cDNA substitutions. A custom oNTI202 primer reads the mutation-bearing cDNA in 50 cycles of Read 1. The indexing PCR primer adds a six-base TruSeq sample index; the Methods report only the 50-nt Read 1 and do not state the index-read cycles."
CAVEAT = ("This page follows the genome-wide TGIRT branch. Targeted and UMI-targeted branches have different conversion. "
          "The 3′ dideoxy-C of linker-2 is a nucleotide, while the RT primer's internal iSp18 is a non-nucleotide spacer. "
          "Physical circles retain that spacer; the displayed PCR product is the primer-derived candidate excluding it. "
          "The model checks a first-copy path through the native circle up to P7 and both "
          "primer contacts on its derived duplex. Polymerase behavior at iSp18 remains open.")
LINKER = "CACTCGGGCACCAAGGA"
RT_HANDLE = "GATCGTCGGACTGTAGAACTCTGAACCTGTCG"
RT_PRIMER = (RT_HANDLE + il.P7 + revcomp(LINKER))
PCR_FORWARD = "CAAGCAGAAGACGGCATACGA"
INDEX_PCR_PREFIX = il.P5 + il.INDEX1_PRIMER
INDEX_PCR_ANNEAL = "CGACAGGTTCAGAGTTC"
INDEX_PCR = INDEX_PCR_PREFIX + "N" * 6 + INDEX_PCR_ANNEAL
READ1 = revcomp(RT_HANDLE)
INSERT_VIEW = "X" * 42
RNA_INSERT = Segment("size-selected modified RNA fragment", INSERT_VIEW, placeholder=True,
                     note="Schematic span. Insert sequence and lesion positions are unknown.")
CDNA = Construct([Segment("RT-primer handle", RT_HANDLE, "r1"),
                  role("non-nucleotide iSp18 spacer; not 18 bases"),
                  Segment("P7 in RT primer", il.P7, "p7"),
                  Segment("linker-2 complement", revcomp(LINKER), "r2"),
                  Segment("mutation-bearing cDNA", INSERT_VIEW, placeholder=True)],
                 name="DMS-MaPseq cDNA")
FINAL_LIBRARY = Construct([
    Segment("P7", il.P7, "p7"),
    Segment("linker-2 complement", revcomp(LINKER), "r2"),
    Segment("mutation-bearing cDNA", INSERT_VIEW, placeholder=True),
    Segment("oNTI202 binding site", RT_HANDLE, "r1"),
    Segment("sample index", "N"*6, "i7", placeholder=True,
            feature=feature("dms_mapseq_sample_index", "sample_index", "unknown",
                            note="six-base TruSeq index selected in the PCR primer")),
    Segment("Index 1 primer site", revcomp(il.INDEX1_PRIMER), "r2"),
    Segment("P5 reverse complement", il.P5_RC, "p5"),
], name="PCR-completed DMS-MaPseq library")
SEQ_PRIMERS = (
    sp.custom("Read 1", "oNTI202", READ1, "Zubradt et al. Supplementary Table 1"),
    sp.TRUSEQ["I1"],
)
ACQUIRED_ROLES = ("Read 1",)
READ_LENGTHS = {"Read 1": 50}
READ_USES = {"Read 1": "include", "Index 1 (i7)": "demultiplex"}
SEQUENCING_INTRO = "The source-exact custom oNTI202 primer reads into mutation-bearing cDNA; the compatible Index 1 primer faces the six-base sample index introduced by the indexing PCR primer. The physical index width does not specify the programmed run."
FINAL_CAPTION = "Source-exact PCR endpoint, linearized from P7 to P5. The insert is schematic; every oligo-derived region is sequence exact."


def oligos():
    return (
        oligo("Linker 2", (Segment("linker-2", LINKER),),
              mods="/5rApp/", three="/3ddC/-3′"),
        oligo("oCJ200-link2 RT primer",
              (Segment("custom handle", RT_HANDLE),
               Segment("internal spacer", "/iSp18/", placeholder=True),
               Segment("P7", il.P7),
               Segment("linker-2 annealing region", revcomp(LINKER))),
              mods="/5Phos/", three="-3′"),
        oligo("oNTI231 library PCR primer", (Segment("oNTI231", PCR_FORWARD),)),
        oligo("indexing PCR primer",
              (Segment("P5", il.P5), Segment("Index 1 primer site", il.INDEX1_PRIMER),
               Segment("six-base TruSeq index", "N"*6, placeholder=True,
                       feature=feature("dms_mapseq_sample_index", "sample_index", "unknown")),
               Segment("circle annealing region", INDEX_PCR_ANNEAL))),
        oligo("oNTI202 custom Read 1 primer", (Segment("oNTI202", READ1),)),
    )

def final_primer_scene():
    primer = [Segment("oNTI202", READ1, "r1")]
    sc=Scene(); sc.strand("library",list(FINAL_LIBRARY),label="PCR-completed library")
    sc.anneal("Read 1 primer",primer,to="library",pair=("oNTI202","oNTI202 binding site"),label="oNTI202")
    sc.arrow("Read 1 primer","Read 1 enters cDNA")
    sc.labels("library")
    return sc

def linker_parts():
    return [Segment("linker-2 core", LINKER, "r2"),
            Segment("blocked terminal dideoxy-C", "C", "r2", note="/3ddC/: terminal nucleotide has no 3′ hydroxyl")]

def rt_primer_parts():
    return list(CDNA)[:-1]

def _single(parts, label, *, mod5="", mod3=""):
    scene = Scene()
    scene.strand("strand", list(parts), label=label, mod5=mod5, mod3=mod3)
    return scene

def linker_ligation_product():
    scene = _single([RNA_INSERT, *linker_parts()],
                    "3′-linker-ligated RNA", mod3="ddC")
    scene.junction("strand", "size-selected modified RNA fragment", "linker-2 core", "ligation")
    return scene


def reverse_transcription_product(linked_rna):
    """Keep the original template with the copy until the hydrolysis step."""
    template = linked_rna.strands["strand"]
    scene = _single(CDNA, "cDNA strand", mod5="P", mod3="OH")
    scene.anneal("template", template.segs, to="strand",
                 pair=("linker-2 core", "linker-2 complement"),
                 unpaired=("blocked terminal dideoxy-C",),
                 label="original RNA with its ligated DNA linker", mod3=template.mod3)
    scene.note("template", "The linker core anchors the hybrid. The terminal ddC is outside "
                           "that contact. Insert sequence and lesion-related mismatches are unassigned.")
    return scene


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    rna=graph.input("rna","cellular RNA in vivo",MaterialKind.MOLECULAR,state=_single([role("cellular RNA")], "cellular RNA"),primary=True)
    dms=graph.input("dms","dimethyl sulfate modification condition",
                    MaterialKind.CONDITION)
    modified=graph.product("modified","DMS-modified cellular RNA",MaterialKind.MOLECULAR)
    graph.react("modify","Modify exposed RNA A and C bases with DMS",
                StepKind.CHEMICAL_CONVERSION,
                ((rna,InputRole.TEMPLATE),(dms,InputRole.CONDITION)),(modified,))
    zinc=graph.input("zinc","zinc fragmentation condition",MaterialKind.CONDITION)
    fragmented=graph.product("fragmented","zinc-fragmented DMS-modified RNA",
                             MaterialKind.MOLECULAR)
    graph.react("fragment","Fragment modified RNA",StepKind.FRAGMENTATION,
                ((modified,InputRole.TEMPLATE),(zinc,InputRole.CONDITION)),(fragmented,))
    size_rule=graph.input("size_rule","6% TBU PAGE, retain 100–170-nt RNA fragments",MaterialKind.SELECTION)
    selected=graph.product("selected","size-selected RNA fragments",MaterialKind.MOLECULAR)
    offsize=graph.product("offsize","off-size RNA fragments",MaterialKind.WASTE)
    graph.react("size_select","Select the intended RNA fragment sizes",StepKind.SELECTION,
                ((fragmented,InputRole.TEMPLATE),(size_rule,InputRole.SELECTION)),
                (selected,offsize))
    graph.discard(offsize,"off-size fragments are excluded")
    phosphatase=graph.input("phosphatase","rSAP",MaterialKind.CATALYST)
    dephosphorylated=graph.product("dephosphorylated","3-prime-dephosphorylated RNA fragments",
                                  MaterialKind.MOLECULAR, state=_single([role("modified RNA fragment; free 3′ hydroxyl")], "ligation-ready RNA"))
    graph.react("dephosphorylate","Prepare RNA 3-prime ends for linker ligation",
                StepKind.DEPHOSPHORYLATION,
                ((selected,InputRole.TEMPLATE),(phosphatase,InputRole.CATALYST)),
                (dephosphorylated,))
    linker=graph.input("linker","5-prime-rApp linker-2 with blocked 3-prime end",
                       MaterialKind.ADAPTER, state=_single(linker_parts(), "linker-2 reagent", mod5="rApp", mod3="ddC"))
    ligase=graph.input("ligase","truncated T4 RNA ligase 2",MaterialKind.CATALYST)
    linked=graph.product("linked","3-prime-linker-ligated modified RNA",
                         MaterialKind.MOLECULAR, state=linker_ligation_product())
    geometry=reported_adapter_end(
        "linker-2",kind="single-strand",polarity="5-prime",terminal_sequence=LINKER,
        substrate_scenes=(dephosphorylated.state,),
        statement="Supplementary Table S1 prints 5rApp/core/3ddC; Methods ligates this single-stranded adapter to RNA 3′ hydroxyls. The ddC is a terminal C beyond the core RT-primer binding site.")
    graph.react("ligate_linker","Ligate preadenylated linker-2",StepKind.LIGATION,
                ((dephosphorylated,InputRole.TEMPLATE),(linker,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(linked,),geometry=geometry)
    deadenylase=graph.input("deadenylase","5-prime deadenylase",MaterialKind.CATALYST)
    recj=graph.input("recj","RecJ exonuclease",MaterialKind.CATALYST)
    cleaned=graph.product("linker_depleted","RNA after excess-linker digestion",MaterialKind.MOLECULAR,state=linked.state)
    linker_fragments=graph.product("linker_fragments","digested excess linker",MaterialKind.MOLECULAR)
    digest_condition=graph.input("digest_linker_condition","30 °C for 1 h",MaterialKind.CONDITION)
    graph.react("digest_linker","Digest excess linker with deadenylase/RecJ",StepKind.DIGESTION,
                ((linked,InputRole.TEMPLATE),(deadenylase,InputRole.CATALYST),(recj,InputRole.CATALYST),
                 (digest_condition,InputRole.CONDITION)),(cleaned,linker_fragments))
    graph.mark_terminal(Terminal(linker_fragments.id,Disposition.UNRESOLVED,reason="Recovery of each digested linker fragment is not represented."))
    ribozero=graph.input("ribozero","RiboZero rRNA-depletion reagent",MaterialKind.SELECTION)
    depleted=graph.product("rrna_depleted","rRNA-depleted linker-ligated RNA",MaterialKind.MOLECULAR,state=cleaned.state)
    rrna=graph.product("rrna_fraction","rRNA-depletion fraction",MaterialKind.MOLECULAR)
    graph.react("deplete_rrna","Deplete rRNA with RiboZero before RT",StepKind.SELECTION,
                ((cleaned,InputRole.TEMPLATE),(ribozero,InputRole.SELECTION)),(depleted,rrna))
    graph.mark_terminal(Terminal(rrna.id,Disposition.UNRESOLVED,reason="Exact capture and recovery fractions are not modeled."))
    rt_primer=graph.input("rt_primer","phosphorylated TGIRT reverse-transcription primer",
                          MaterialKind.OLIGO, state=_single(rt_primer_parts(), "oCJ200link2", mod5="P"))
    tgirt=graph.input("tgirt","TGIRT reverse transcriptase",MaterialKind.CATALYST)
    cdna=graph.product("cdna","RNA–cDNA hybrid with the mutation-bearing copy",
                       MaterialKind.MOLECULAR,
                       state=reverse_transcription_product(depleted.state))
    rt_condition=graph.input("rt_condition","57 °C for 1.5 h",MaterialKind.CONDITION)
    graph.react("reverse_transcribe","Read through DMS lesions with TGIRT",
                StepKind.REVERSE_TRANSCRIPTION,
                ((depleted,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
                 (tgirt,InputRole.CATALYST),(rt_condition,InputRole.CONDITION)),(cdna,))
    rnase=graph.input("rnase","NaOH RNA hydrolysis condition",MaterialKind.CONDITION)
    clean_cdna=graph.product("clean_cdna","Phosphorylated cDNA after RNA hydrolysis",
                             MaterialKind.MOLECULAR,state=_single(CDNA, "cDNA strand; iSp18 retained", mod5="P", mod3="OH"), chemical_state=CDNA)
    rna_waste=graph.product("rna_waste","Hydrolyzed RNA fragments",
                            MaterialKind.MOLECULAR)
    # Alkaline hydrolysis cuts the RNA backbone, so the DNA linker is released from the
    # former RNA 3' end with a 5'-hydroxyl and its 3' ddC; it cannot circularize.
    released_linker=graph.product("released_linker","Released 18-nt linker-2 DNA",
                                  MaterialKind.WASTE, inferred=True,
                                  state=_single(linker_parts(), "released linker-2 DNA", mod5="OH", mod3="ddC"))
    hydrolysis_condition=graph.input("hydrolysis_condition","95 °C for 3 min",MaterialKind.CONDITION)
    graph.react("remove_rna","Hydrolyze RNA with NaOH",StepKind.CHEMICAL_CONVERSION,
                ((cdna,InputRole.TEMPLATE),(rnase,InputRole.CONDITION),(hydrolysis_condition,InputRole.CONDITION)),
                (clean_cdna,rna_waste,released_linker))
    graph.mark_terminal(Terminal(
        rna_waste.id, Disposition.UNRESOLVED,
        reason="NaOH degrades the RNA template; the Methods then precipitate and gel-purify the cDNA and do not say how much RNA hydrolysate is carried along."))
    graph.discard(released_linker,
        "INFERRED — the released 18-nt linker DNA is shorter than the excess RT primer that the Methods remove by gel purification after precipitation.")
    precipitated=graph.product("precipitated_cdna","Ethanol-precipitated cDNA fraction",
                               MaterialKind.MOLECULAR,state=clean_cdna.state,chemical_state=CDNA)
    ethanol=graph.input("cdna_precipitation_ethanol","Ethanol precipitation condition",MaterialKind.CONDITION)
    precipitation_waste=graph.product("cdna_precipitation_waste","Removed precipitation fraction",
                                     MaterialKind.WASTE)
    graph.react("precipitate_cdna","Recover cDNA by ethanol precipitation",StepKind.CLEANUP,
                ((clean_cdna,InputRole.TEMPLATE),(ethanol,InputRole.CONDITION)),(precipitated,precipitation_waste))
    graph.discard(precipitation_waste,"The Methods carries the precipitated material into gel purification.")
    purified=graph.product("purified_cdna","Gel-purified cDNA for circularization",
                          MaterialKind.MOLECULAR,state=precipitated.state,chemical_state=precipitated.chemical_state)
    primer_waste=graph.product("removed_rt_primer","Excess RT primer removed by gel purification",
                              MaterialKind.WASTE,state=rt_primer.state)
    gel=graph.input("cdna_gel","Gel purification to remove excess primer",MaterialKind.SELECTION)
    graph.react("gel_purify_cdna","Gel-purify cDNA to remove excess RT primer",StepKind.SELECTION,
                ((precipitated,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(purified,primer_waste))
    graph.mark_terminal(Terminal(primer_waste.id,Disposition.DISCARD,
                                 reason="Methods specifies removal of excess RT primer by gel purification."))
    circligase=graph.input("circligase","CircLigase",MaterialKind.CATALYST)
    selected = purified.state.strands["strand"]
    closed = circularize_ssdna(Construct(selected.segs, name=CDNA.name),
                              five_prime_phosphate=selected.mod5 == "P",
                              three_prime_oh=selected.mod3 == "OH")
    parts = list(closed.linear)
    arc = Construct([*parts[2:], parts[0]], name="Uninterrupted arc of the native circle")
    circle=graph.product("circle","circular mutation-bearing cDNA",MaterialKind.MOLECULAR,
                         state=closed, chemical_state=arc)
    graph.react("circularize","Circularize phosphorylated cDNA",
                StepKind.CIRCULARIZATION,
                ((purified,InputRole.TEMPLATE),(circligase,InputRole.CATALYST)),
                (circle,),geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="CircLigase closes the RT-primer-supplied 5-prime phosphate to the cDNA 3-prime hydroxyl."))
    forward_primer = Construct([Segment("oNTI231", PCR_FORWARD)], name="oNTI231")
    forward=graph.input("pcr_forward","oNTI231 circle PCR primer",MaterialKind.OLIGO,
                        state=forward_primer)
    index_primer = Construct([
        Segment("Index PCR 5′ tail", INDEX_PCR_PREFIX),
        Segment("Sample index", "N" * 6, placeholder=True,
                feature=next(part.feature for part in FINAL_LIBRARY if part.name == "sample index")),
        Segment("Index primer 3′ arm", INDEX_PCR_ANNEAL),
    ], name="Six-base-index circle PCR primer family")
    reverse=graph.input("pcr_reverse","six-base-index circle PCR primer stock",
                        MaterialKind.OLIGO,state=index_primer)
    initial_reverse=graph.product("initial_index_primer","Index primer consumed by the first copy",
                                  MaterialKind.OLIGO,state=index_primer)
    later_reverse=graph.product("later_index_primer","Remaining primer from the same addition",
                                MaterialKind.OLIGO,state=index_primer)
    graph.react("allocate_index_primer","Account for indexed-primer use within one PCR",
                StepKind.SPLIT,((reverse,InputRole.TEMPLATE),),(initial_reverse,later_reverse))
    polymerase=graph.input("pcr_polymerase","Phusion HF polymerase",MaterialKind.CATALYST)
    initial=PrimerExtension(
        arc,index_primer,len(INDEX_PCR_ANNEAL),
        "The indexed primer copies across the circle closure and through the P7 region "
        "along the uninterrupted arc. This view does not cross the iSp18 spacer.")
    daughter=initial.product("Representative first indexed PCR copy")
    if revcomp(daughter.top()).upper() != FINAL_LIBRARY.top().upper():
        raise ValueError("The indexed first copy must reproduce the selected library sequence")
    copy=graph.product("index_first_copy",daughter.name,MaterialKind.MOLECULAR,
                       state=_single(daughter,daughter.name),chemical_state=daughter)
    remaining_circle = graph.product("original_pcr_circle", "Original cDNA circle after the first copy",
                                     MaterialKind.MOLECULAR, state=closed)
    graph.react("copy_indexed","Extend the indexed primer within the source PCR",
                StepKind.EXTENSION,((circle,InputRole.TEMPLATE),(initial_reverse,InputRole.STRUCTURAL),
                (polymerase,InputRole.CATALYST)),(copy,remaining_circle),geometry=initial)
    graph.mark_terminal(Terminal(
        remaining_circle.id, Disposition.UNRESOLVED,
        reason="The original circle is still present. Its full PCR product distribution is unresolved."))
    first_forward = graph.product("initial_forward_primer", "oNTI231 used to form the complementary strand",
                                  MaterialKind.OLIGO, state=forward_primer)
    later_forward = graph.product("later_forward_primer", "Remaining oNTI231 from the same addition",
                                  MaterialKind.OLIGO, state=forward_primer)
    graph.react("allocate_forward_primer", "Account for oNTI231 use within one PCR",
                StepKind.SPLIT, ((forward, InputRole.TEMPLATE),), (first_forward, later_forward))
    complementary = PrimerExtension(
        daughter, forward_primer, len(PCR_FORWARD),
        "oNTI231 extends across the representative indexed copy. The copy has no iSp18.")
    second = complementary.product("Complement of the first indexed PCR copy")
    if not PrimerExtension.matches_reference(second, FINAL_LIBRARY):
        raise ValueError("The complementary PCR strand must retain the selected sequence and index")
    duplex = Scene()
    duplex.strand("complement", list(second), label="oNTI231 extension product")
    duplex.anneal("indexed_copy", list(daughter), to="complement",
                  pair=(daughter.segments[-1].name, "oNTI231"), label="first indexed PCR copy")
    pcr_template = graph.product(
        "first_pcr_duplex", "Representative first double-stranded PCR product",
        MaterialKind.MOLECULAR, state=duplex, chemical_state=second, inferred=True)
    graph.react("copy_complement", "Extend oNTI231 across the first indexed copy",
                StepKind.EXTENSION, ((copy, InputRole.TEMPLATE),
                                    (first_forward, InputRole.STRUCTURAL),
                                    (polymerase, InputRole.CATALYST)),
                (pcr_template,), geometry=complementary)
    library=graph.product("library","PCR-completed DMS-MaPseq library",
                          MaterialKind.LIBRARY,state=FINAL_LIBRARY)
    pcr_program=graph.input("pcr_program","9–13 cycles of Phusion PCR",MaterialKind.CONDITION)
    graph.react("library_pcr","Complete indexing in the remaining PCR cycles",
                StepKind.PCR,
                ((pcr_template,InputRole.TEMPLATE),(later_forward,InputRole.STRUCTURAL),
                 (later_reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST),
                 (pcr_program,InputRole.CONDITION)),
                (library,),geometry=StrandPCRGeometry(
                    duplex,
                    (PCRStrandContact("indexed_copy", later_forward.id, forward_primer, len(PCR_FORWARD)),
                     PCRStrandContact("complement", later_reverse.id, index_primer, len(INDEX_PCR_ANNEAL))),
                    "Both primers contact the derived duplex after denaturation. This check is "
                    "limited to the uninterrupted first-copy path."))
    graph.sequence(library,SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=ACQUIRED_ROLES, read_lengths=READ_LENGTHS,
        read_uses=READ_USES, unassigned_roles=("Index 1 (i7)",),
        limitation="Published genome-wide Methods assign 50-base single-end Read 1 to oNTI202 "
                   "on HiSeq 4000 and specify a six-base TruSeq PCR index. They do not state "
                   "the index-read primer or its cycle count."))
    graph.declare_reviewed_scope((
        "deadenylase","recj","digest_linker_condition","digest_linker","ribozero","deplete_rrna",
        "rna","dms","modify","zinc","fragment","size_rule","size_select",
        "phosphatase","dephosphorylate","linker","ligase","ligate_linker",
        "rt_primer","tgirt","rt_condition","reverse_transcribe","rnase","hydrolysis_condition","remove_rna","released_linker",
        "cdna_precipitation_ethanol","precipitate_cdna","cdna_gel","gel_purify_cdna","circligase","circularize","pcr_forward","pcr_reverse","pcr_polymerase",
        "allocate_index_primer","copy_indexed","allocate_forward_primer","copy_complement",
        "pcr_program","library_pcr","library"),SOURCE)
    return graph.require_publishable()
