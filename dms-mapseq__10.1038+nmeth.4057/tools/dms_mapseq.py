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
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
import seqprimers as sp

TITLE = "DMS-MaPseq — mutations report RNA structure"
NOTES = "01_dms-mapseq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nmeth.4057">Zubradt et al., <i>Nature Methods</i> (2017)</a>.'
SUMMARY = "DMS modifies exposed A and C bases in living cells; TGIRT reads through those lesions and records them as substitutions before cDNA circularization and custom-primer Illumina sequencing."
CAVEAT = ("This page follows the genome-wide TGIRT branch. Targeted and UMI-targeted branches have different conversion. "
          "The 3′ dideoxy-C of linker-2 is a nucleotide, while the RT primer's internal iSp18 is a non-nucleotide spacer. "
          "Physical circles retain that spacer; the displayed PCR product is the primer-derived candidate excluding it. "
          "The model checks one first-copy path through the native circle up to the P7 region. Behavior at iSp18 and later paired cycles remain unresolved.")
LINKER = "CACTCGGGCACCAAGGA"
RT_HANDLE = "GATCGTCGGACTGTAGAACTCTGAACCTGTCG"
RT_PRIMER = (RT_HANDLE + il.P7 + revcomp(LINKER))
PCR_FORWARD = "CAAGCAGAAGACGGCATACGA"
INDEX_PCR_PREFIX = il.P5 + il.INDEX1_PRIMER
INDEX_PCR_ANNEAL = "CGACAGGTTCAGAGTTC"
INDEX_PCR = INDEX_PCR_PREFIX + "N" * 6 + INDEX_PCR_ANNEAL
READ1 = revcomp(RT_HANDLE)
CDNA = Construct([Segment("RT-primer handle", RT_HANDLE, "r1"),
                  role("non-nucleotide iSp18 spacer; not 18 bases"),
                  Segment("P7 in RT primer", il.P7, "p7"),
                  Segment("linker-2 complement", revcomp(LINKER), "r2"),
                  Segment("mutation-bearing cDNA", "X"*42, placeholder=True)],
                 name="DMS-MaPseq cDNA")
CIRCLE = circularize_ssdna(CDNA, five_prime_phosphate=True)
FINAL_LIBRARY = Construct([
    Segment("P7", il.P7, "p7"),
    Segment("linker-2 complement", revcomp(LINKER), "r2"),
    Segment("mutation-bearing cDNA", "X"*42, placeholder=True),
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
ACQUIRED_ROLES = ("Read 1", "Index 1 (i7)")
READ_LENGTHS = {"Read 1": 50, "Index 1 (i7)": 6}
READ_USES = {"Read 1": "include", "Index 1 (i7)": "demultiplex"}
SEQUENCING_INTRO = "The source-exact custom oNTI202 primer reads into mutation-bearing cDNA; the standard Index 1 primer reads the six-base sample index introduced by the indexing PCR primer."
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
    scene = _single([role("size-selected modified RNA fragment"), *linker_parts()],
                    "3′-linker-ligated RNA", mod3="ddC")
    scene.junction("strand", "size-selected modified RNA fragment", "linker-2 core", "ligation")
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
        statement="Supplementary Table S1 prints 5rApp/core/3ddC; Methods ligates this single-stranded adapter to RNA 3′ hydroxyls. The ddC is a terminal C beyond the core RT-primer binding site.")
    graph.react("ligate_linker","Ligate preadenylated linker-2",StepKind.LIGATION,
                ((dephosphorylated,InputRole.TEMPLATE),(linker,InputRole.STRUCTURAL),
                 (ligase,InputRole.CATALYST)),(linked,),geometry=geometry)
    deadenylase=graph.input("deadenylase","5-prime deadenylase",MaterialKind.CATALYST)
    recj=graph.input("recj","RecJ exonuclease",MaterialKind.CATALYST)
    cleaned=graph.product("linker_depleted","RNA after excess-linker digestion",MaterialKind.MOLECULAR,state=linked.state)
    linker_fragments=graph.product("linker_fragments","digested excess linker",MaterialKind.MOLECULAR)
    graph.react("digest_linker","Digest excess linker with deadenylase/RecJ (30°C, 1 h)",StepKind.DIGESTION,
                ((linked,InputRole.TEMPLATE),(deadenylase,InputRole.CATALYST),(recj,InputRole.CATALYST)),(cleaned,linker_fragments))
    graph.mark_terminal(Terminal(linker_fragments.id,Disposition.UNRESOLVED,reason="Recovery of each digested linker fragment is not represented."))
    ribozero=graph.input("ribozero","RiboZero rRNA-depletion reagent",MaterialKind.SELECTION)
    depleted=graph.product("rrna_depleted","rRNA-depleted linker-ligated RNA",MaterialKind.MOLECULAR,state=linked.state)
    rrna=graph.product("rrna_fraction","rRNA-depletion fraction",MaterialKind.MOLECULAR)
    graph.react("deplete_rrna","Deplete rRNA with RiboZero before RT",StepKind.SELECTION,
                ((cleaned,InputRole.TEMPLATE),(ribozero,InputRole.SELECTION)),(depleted,rrna))
    graph.mark_terminal(Terminal(rrna.id,Disposition.UNRESOLVED,reason="Exact capture and recovery fractions are not modeled."))
    rt_primer=graph.input("rt_primer","phosphorylated TGIRT reverse-transcription primer",
                          MaterialKind.OLIGO, state=_single(rt_primer_parts(), "oCJ200link2", mod5="P"))
    tgirt=graph.input("tgirt","TGIRT reverse transcriptase",MaterialKind.CATALYST)
    cdna=graph.product("cdna","mutation-bearing phosphorylated cDNA",
                       MaterialKind.MOLECULAR,state=_single(CDNA, "cDNA strand; iSp18 retained", mod5="P"), chemical_state=CDNA)
    graph.react("reverse_transcribe","Read through DMS lesions with TGIRT (57°C, 1.5 h)",
                StepKind.REVERSE_TRANSCRIPTION,
                ((depleted,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
                 (tgirt,InputRole.CATALYST)),(cdna,))
    rnase=graph.input("rnase","NaOH RNA hydrolysis condition",MaterialKind.CONDITION)
    clean_cdna=graph.product("clean_cdna","Phosphorylated cDNA after RNA hydrolysis",
                             MaterialKind.MOLECULAR,state=_single(CDNA, "cDNA strand; iSp18 retained", mod5="P"), chemical_state=CDNA)
    rna_waste=graph.product("rna_waste","hydrolyzed RNA template",MaterialKind.MOLECULAR)
    graph.react("remove_rna","Hydrolyze RNA with NaOH (95°C, 3 min)",StepKind.CHEMICAL_CONVERSION,
                ((cdna,InputRole.TEMPLATE),(rnase,InputRole.CONDITION)),
                (clean_cdna,rna_waste))
    graph.mark_terminal(Terminal(rna_waste.id,Disposition.UNRESOLVED,reason="The source does not assign individual RNA hydrolysis fragments to recovered fractions."))
    precipitated=graph.product("precipitated_cdna","Ethanol-precipitated cDNA fraction",
                               MaterialKind.MOLECULAR,state=clean_cdna.state,chemical_state=CDNA)
    ethanol=graph.input("cdna_precipitation_ethanol","Ethanol precipitation condition",MaterialKind.CONDITION)
    precipitation_waste=graph.product("cdna_precipitation_waste","Removed precipitation fraction",
                                     MaterialKind.WASTE)
    graph.react("precipitate_cdna","Recover cDNA by ethanol precipitation",StepKind.CLEANUP,
                ((clean_cdna,InputRole.TEMPLATE),(ethanol,InputRole.CONDITION)),(precipitated,precipitation_waste))
    graph.discard(precipitation_waste,"The Methods carries the precipitated material into gel purification.")
    purified=graph.product("purified_cdna","Gel-purified cDNA for circularization",
                          MaterialKind.MOLECULAR,state=clean_cdna.state,chemical_state=CDNA)
    primer_waste=graph.product("removed_rt_primer","Excess RT primer removed by gel purification",
                              MaterialKind.WASTE,state=rt_primer.state)
    gel=graph.input("cdna_gel","Gel purification to remove excess primer",MaterialKind.SELECTION)
    graph.react("gel_purify_cdna","Gel-purify cDNA to remove excess RT primer",StepKind.SELECTION,
                ((precipitated,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(purified,primer_waste))
    graph.mark_terminal(Terminal(primer_waste.id,Disposition.DISCARD,
                                 reason="Methods specifies removal of excess RT primer by gel purification."))
    circligase=graph.input("circligase","CircLigase",MaterialKind.CATALYST)
    parts = list(CDNA)
    arc = Construct([*parts[2:], parts[0]], name="Uninterrupted arc of the native circle")
    circle=graph.product("circle","circular mutation-bearing cDNA",MaterialKind.MOLECULAR,
                         state=CIRCLE, chemical_state=arc)
    graph.react("circularize","Circularize phosphorylated cDNA",
                StepKind.CIRCULARIZATION,
                ((purified,InputRole.TEMPLATE),(circligase,InputRole.CATALYST)),
                (circle,),geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="CircLigase closes the RT-primer-supplied 5-prime phosphate to the cDNA 3-prime hydroxyl."))
    forward=graph.input("pcr_forward","oNTI231 circle PCR primer",MaterialKind.OLIGO,state=PCR_FORWARD)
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
    graph.react("copy_indexed","Extend the indexed primer within the source PCR",
                StepKind.EXTENSION,((circle,InputRole.TEMPLATE),(initial_reverse,InputRole.STRUCTURAL),
                (polymerase,InputRole.CATALYST)),(copy,),geometry=initial)
    library=graph.product("library","PCR-completed DMS-MaPseq library",
                          MaterialKind.LIBRARY,state=FINAL_LIBRARY)
    graph.react("library_pcr","Complete indexing within the 9–13-cycle Phusion program",
                StepKind.PCR,
                ((copy,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (later_reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (library,),geometry=PCRGeometry.unavailable(
                    copy.state,
                    reason="The initial indexed copy is checked. Subsequent paired occupancy "
                           "and polymerase behavior at iSp18 remain unresolved."))
    # The first copy carries the complement of the source P7-side primer.
    # This check is local to that copied strand and asserts no later extension.
    contact = Scene()
    contact.strand("indexed copy", daughter.segments, label="Indexed first-copy strand")
    paired_bases = revcomp(PCR_FORWARD)
    site = next(part for part in daughter.segments if paired_bases in part.top)
    contact.anneal("oNTI231", [Segment("oNTI231 contact", PCR_FORWARD)],
                   to="indexed copy", pair=("oNTI231 contact", site.name),
                   shift=site.top.index(paired_bases))
    graph.annotate(DetailView("library_pcr", "oNTI231 contact on the indexed first copy",
                              "The local pairing is shown on the copied strand. Later extension, "
                              "opposite primer occupancy and iSp18 bypass remain unresolved.",
                              state=contact))
    graph.sequence(library,SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=ACQUIRED_ROLES, read_lengths=READ_LENGTHS,
        read_uses=READ_USES))
    graph.declare_reviewed_scope((
        "deadenylase","recj","digest_linker","ribozero","deplete_rrna",
        "rna","dms","modify","zinc","fragment","size_rule","size_select",
        "phosphatase","dephosphorylate","linker","ligase","ligate_linker",
        "rt_primer","tgirt","reverse_transcribe","rnase","remove_rna",
        "cdna_precipitation_ethanol","precipitate_cdna","cdna_gel","gel_purify_cdna","circligase","circularize","pcr_forward","pcr_reverse","pcr_polymerase",
        "allocate_index_primer","copy_indexed","library_pcr","library"),SOURCE)
    return graph.require_publishable()
