"""Original TAIL-seq molecular model (Chang et al. 2014, Molecular Cell)."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_model import molecule, role
from protocol_graph import (DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

TITLE="TAIL-seq — poly(A)-tail length and terminal-base sequencing"
NOTES="01_tail-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1016/j.molcel.2014.02.007">Chang et al., <i>Molecular Cell</i> (2014)</a>.'
SI="Chang et al. 2014 Supplemental Information (mmc1), Extended Experimental Procedures: 'Construction of TAIL-seq library' and 'Oligonucleotide sequences for TAIL-seq'"
ARTICLE="Chang et al. 2014, Molecular Cell 53:1044-1052, Results (TAIL-seq features 1-8) and Experimental Procedures"
CAVEAT=("Reaction order, reagents, every adapter and primer base and the 51 &times; 251 HiSeq 2500 run come from the article and its Supplemental Experimental Procedures (mmc1). "
 "The 3′ adapter is a 5′-adenylated DNA oligo with 15 degenerate bases after the delimiter CTGAC (read as GTCAG in read 2), two internal biotin-dT and a 3′ dideoxy-C; the 5′ adapter is RNA. "
 "The ligases and the RT and PCR conditions are not stated, and no sequencing primer is printed: the Read 1 and Read 2 primer sites drawn below are derived from the 5′-adapter and RT-primer sequences. "
 "The reverse PCR primer's base opposite the terminal C of the adapter RTP-binding arm (before the modified TTC suffix) is T, so the amplified library carries A at that position. Native poly(A) and terminal additions have variable lengths; displayed placeholder widths are not read-cycle counts. The source does not say whether the 6-nt index was read.")

# mmc1 'Oligonucleotide sequences for TAIL-seq' (text lines 1349-1430), verbatim bases.
# Reverse primer 2 represents the set: primer 1 wraps across the page-14 number in the
# extracted text (verified by eye), so the source guard cannot match it.
ADAPTER_5P_RNA="GUUCAGAGUUCUACAGUCCGACGAUC"
DELIMITER_TOP="CTGAC"                      # read as 'GTCAG' in read-2 direction (mmc1 Sequence processing)
DEGENERATE_LEN=15
RTP_SITE="TGGAATTCTCGGGTGCCAAGGC"         # 3′-adapter 3′ arm, before /iBiodT//iBiodT//3ddC/
ADAPTER_3P_CORE=DELIMITER_TOP+"N"*DEGENERATE_LEN+RTP_SITE
# Both /iBiodT/ tokens and /3ddC/ are nucleotides, not zero-length decorations.
ADAPTER_3P=ADAPTER_3P_CORE+"TTC"

def three_prime_adapter_segments():
    return [Segment("3′-adapter delimiter",DELIMITER_TOP,"r2"),
            Segment("3′-adapter degenerate bases","N"*DEGENERATE_LEN,"umi",placeholder=True,feature=DEGENERATE),
            Segment("RTP site",RTP_SITE,"r2"),*modified_three_prime_tail()]

def modified_three_prime_tail():
    return [Segment("first internal biotin-dT","T",note="/iBiodT/"),
            Segment("second internal biotin-dT","T",note="/iBiodT/"),
            Segment("blocked terminal dideoxy-C","C",note="/3ddC/: no 3′-OH")]
RT_PRIMER="GCCTTGGCACCCGAGAATTCCA"
RP1_TAIL="GTTCAGAGTTCTACAGTCCGA"
PCR_FORWARD=il.P5+RP1_TAIL
RPI_TAIL="GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
RPI_INDEXES=("CGTGAT","ACATCG","GCCTAA","TGGTCA","CACTGT","ATTGGC","GATCTG","TCAAGT","TACAAG")
def pcr_reverse(n:int=1)->str:
    """mmc1 'PCR primer (reverse) n', n = 1-9."""
    return il.P7+RPI_INDEXES[n-1]+RPI_TAIL

if ADAPTER_5P_RNA.replace("U","T")!=il.TRUSEQ_SMALL_RNA_RA5:
    raise ValueError("5′ adapter no longer matches the RA5 constant used for the drawn arm")
if revcomp(RT_PRIMER)!=RTP_SITE:
    raise ValueError("RT primer is not the complement of the 3′-adapter arm")
if not ADAPTER_5P_RNA.replace("U","T").startswith(RP1_TAIL):
    raise ValueError("forward PCR primer does not end on the 5′-adapter sequence")
if not RT_PRIMER.endswith(RPI_TAIL[-21:]):
    raise ValueError("reverse PCR primer does not overlap the RT-primer site")

DEGENERATE=feature("tail_seq_3p_degenerate","umi","random",note="3′-adapter degenerate bases (deduplication with read-1 cycles 21-35; mmc1 Sequence processing)")
INDEX=feature("tail_seq_rpi_index","sample_index","fixed",note="6-nt index of reverse PCR primers 1-9 (mmc1); acquisition not stated")

# PCR installs RP1 on the 5′-adapter side and RPI on the 3′-adapter side, so the library is
# P5 | RA5 (DNA copy) | insert | CTGAC | N15 | revcomp(RPI tail) | revcomp(index) | P7′.
RPI_ARM=revcomp(RPI_TAIL)
NATIVE_FRAGMENT = (
    Segment("gene-proximal RNA fragment","X"*34,placeholder=True),
    Segment("native poly(A) tail (variable length)","A"*24),
    Segment("optional native terminal additions (variable length)","X"*6,placeholder=True),
)
THREE_PRIME_PREFIX = (
    Segment("3′-adapter delimiter",DELIMITER_TOP,"r2"),
    Segment("3′-adapter degenerate bases","N"*DEGENERATE_LEN,"umi",placeholder=True,feature=DEGENERATE),
)
FINAL_LIBRARY=Construct([
    Segment("P5","" + il.P5,"p5"),
    Segment("5′-adapter copy",il.TRUSEQ_SMALL_RNA_RA5,"r1"),
    *NATIVE_FRAGMENT,
    *THREE_PRIME_PREFIX,
    Segment("RTP site / reverse-primer arm",RPI_ARM,"r2"),
    Segment("index (reverse complement)","I"*6,"cbc",placeholder=True,feature=INDEX),
    Segment("P7 reverse complement",il.P7_RC,"p7"),
],name="TAIL-seq library")
SEQ_PRIMERS=(
    sp.custom("Read 1","Read 1 site (5′-adapter sequence)",il.TRUSEQ_SMALL_RNA_RA5,
              SI,"Derived: no sequencing primer is printed; read 1 must start at the insert (51-nt read 1 maps the transcript)."),
    sp.custom("Read 2","Read 2 site (RT-primer sequence)",RT_PRIMER,
              SI,"Derived: no sequencing primer is printed; read-2 cycles 1-15 are the degenerate bases (mmc1). The primer's 5′ G faces the PCR-installed A."),
)
READ_LENGTHS={"Read 1":51,"Read 2":251}
FINAL_CAPTION="Read 1 identifies the gene-proximal fragment; read 2 reads the 15 degenerate bases, GTCAG, then terminal additions and the poly(A) tract from the native 3-prime end."
SHOW_READ_CONTENT=True


def indexed_reverse_primer():
    return Construct([Segment("P7", il.P7, "p7"),
                      Segment("Index 2", RPI_INDEXES[1], "cbc", feature=INDEX),
                      Segment("RTP arm", RPI_TAIL, "r2")],
                     name="PCR primer (reverse) 2")


def oligos():
    return [
        f"<b>3′ adapter</b> — <code>5′-/5App/{ADAPTER_3P_CORE}/iBiodT//iBiodT//3ddC/-3′</code>",
        oligo("5′ adapter (RNA)",[Segment("5′ adapter",ADAPTER_5P_RNA,"r1")]),
        oligo("RT primer",[Segment("RTP",RT_PRIMER,"r2")]),
        oligo("PCR primer (forward)",[Segment("P5",il.P5,"p5"),Segment("5′-adapter arm",RP1_TAIL,"r1")]),
        oligo("PCR primer (reverse) 2",indexed_reverse_primer().segments),
    ]


def _three_prime_ligation(substrate, adapter)->AdapterLigationGeometry:
    return AdapterLigationGeometry.known("single-strand",substrate,adapter,statement="mmc1 prints the 3′ adapter as a 5′-adenylated (/5App/) DNA oligo blocked by 3′ dideoxy-C, ligated to native RNA 3′ ends before fragmentation; the ligase is not named.")


def _five_prime_ligation(substrate:list[Segment])->AdapterLigationGeometry:
    sc=Scene()
    sc.strand("adapter",[Segment("5′ adapter",ADAPTER_5P_RNA)],label="mmc1 5′ RNA adapter")
    sc.strand("rna",substrate,label="PNK-phosphorylated captured fragment",mod5="P",mod3="ddC")
    sc.ligation_end("adapter","5′ adapter",kind="single-strand",polarity="3-prime",owner="adapter")
    sc.ligation_end("rna",substrate[0].name,kind="single-strand",polarity="5-prime",owner="substrate")
    return AdapterLigationGeometry.known("single-strand",sc,statement="mmc1 prints the 5′ adapter as RNA, ligated after PNK phosphorylation and 500-1000-nt gel purification; the ligase and the adapter's 3′-end chemistry are not stated.")


def _rna_state(segments, *, label="single-stranded RNA with DNA 3′ adapter", mod5=""):
    sc=Scene()
    sc.strand("rna",list(segments),label=label,mod5=mod5,mod3="ddC")
    return sc


def pcr_first_copies():
    """Track the two initial copies within the same indexing PCR."""
    insert = [Segment("5′-adapter DNA copy", ADAPTER_5P_RNA.replace("U", "T"), "r1"),
              *NATIVE_FRAGMENT, *THREE_PRIME_PREFIX]
    cdna = Construct([Segment("RT primer", RT_PRIMER, "r2"),
                      *complement_segments(insert)], name="First-strand TAIL-seq cDNA")
    forward = PrimerExtension(
        cdna, Construct([Segment("Forward PCR primer", PCR_FORWARD, "p5")]),
        len(RP1_TAIL), "The forward primer binds the copied 5′ RNA adapter.")
    positive = forward.product("First PCR copy from the forward primer")
    reverse = PrimerExtension(
        positive, indexed_reverse_primer(),
        len(RT_PRIMER) - 1,
        "The reverse primer uses the 20 matched bases at its 3′ end on the first PCR copy.")
    expected = FINAL_LIBRARY.top().replace("I" * len(RPI_INDEXES[1]), revcomp(RPI_INDEXES[1]))
    if revcomp(reverse.product().top()).upper() != expected.upper():
        raise ValueError("The indexed reverse copy does not reproduce the selected library strand")
    return forward, reverse


def _single_strand(construct):
    scene = Scene()
    scene.strand("copy", list(construct), label=construct.name)
    return scene


def protocol_graph():
    authority=SOURCE+" Reaction order, reagents and oligos: "+SI+"; run: "+ARTICLE+"."
    graph=ProtocolGraph(TITLE,authority=authority)
    total_view = Scene()
    total_view.strand("rRNA", [role("rRNA")])
    total_view.strand("other", [role("other RNA with native 3′ ends")])
    total_view.blank("other")
    total=graph.input("total_rna","total RNA (TRIzol, RNeasy MinElute; >200 nt fraction)",MaterialKind.BIOLOGICAL,
                      state=total_view,primary=True,source=ARTICLE)
    ribozero=graph.input("ribozero","Ribo-Zero rRNA removal kit (Epicentre MRZH11124)",MaterialKind.SELECTION,source=SI)
    upstream = role("upstream part of transcript")
    native = (upstream, *NATIVE_FRAGMENT)
    native_view = Scene()
    native_view.strand("rna", native, mod3="OH", label="Selected native RNA 3′ end")
    native_view.ligation_end("rna", native[-1].name, kind="single-strand",
                             polarity="3-prime", owner="substrate")
    rna=graph.product("rna","rRNA-depleted RNA with native 3-prime ends",MaterialKind.MOLECULAR,state=native_view)
    rrna=graph.product("rrna","removed rRNA",MaterialKind.WASTE)
    graph.react("deplete","Deplete rRNA",StepKind.SELECTION,((total,InputRole.TEMPLATE),(ribozero,InputRole.SELECTION)),(rna,rrna))
    graph.discard(rrna,"removed by Ribo-Zero before 3-prime-adapter ligation")
    donor = Scene()
    donor.strand("adapter", three_prime_adapter_segments(), mod5="App", mod3="ddC",
                 label="Published mmc1 3′ adapter")
    donor.ligation_end("adapter", "3′-adapter delimiter", kind="single-strand",
                       polarity="5-prime", owner="adapter")
    adapter3=graph.input("three_prime_adapter","3′ adapter /5App/CTGAC-N15-TGGAATTCTCGGGTGCCAAGGC/iBiodT//iBiodT//3ddC/",MaterialKind.ADAPTER,state=donor,source=SI)
    ligase3=graph.input("three_prime_ligase","3′-adapter ligase (not named in the source)",MaterialKind.CATALYST)
    tagged_con=Construct([*native,*three_prime_adapter_segments()],name="biotin-adapter-tagged RNA")
    sealed = _rna_state(tagged_con)
    sealed.junction("rna", native[-1].name, "3′-adapter delimiter", "RNA–adapter bond")
    tagged=graph.product("tagged","biotin-adapter-tagged native RNA termini",MaterialKind.MOLECULAR,state=sealed)
    graph.react("ligate_three_prime","The biotinylated adapter joins the native RNA 3′ end",StepKind.LIGATION,
                ((rna,InputRole.TEMPLATE),(adapter3,InputRole.STRUCTURAL),(ligase3,InputRole.CATALYST)),
                (tagged,),geometry=_three_prime_ligation(rna.state, adapter3.state),source=SI)
    rnase=graph.input("rnase_t1","RNase T1 at low concentration (Ambion AM2283; cleaves after G, sparing poly(A))",MaterialKind.CATALYST,source=SI)
    # Follow the same native 3′ end after a cut upstream of the retained fragment.
    terminal_segments = tagged_con.segments[1:]
    terminal_view = _rna_state(terminal_segments, label="Terminal fragment with its original 3′ adapter")
    terminal_view.junction("rna", NATIVE_FRAGMENT[-1].name, "3′-adapter delimiter", "retained RNA–adapter bond")
    fragments=graph.product("fragments","digest with tagged terminal and untagged RNA fragments",
                            MaterialKind.MOLECULAR,state=terminal_view)
    graph.react("digest","RNase T1 cuts upstream of the tagged terminal region",StepKind.DIGESTION,
                ((tagged,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),(fragments,),source=SI)
    beads=graph.input("streptavidin","streptavidin beads (Invitrogen 11206D)",MaterialKind.SELECTION,source=SI)
    captured=graph.product("captured","captured native-terminal RNA fragments",MaterialKind.MOLECULAR,state=fragments.state)
    rejected=graph.product("rejected","non-terminal RNA fragments",MaterialKind.WASTE)
    graph.react("capture","Streptavidin retains the tagged terminal fragment",StepKind.AFFINITY_CAPTURE,
                ((fragments,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(captured,rejected),source=SI)
    graph.discard(rejected,"lacks the biotinylated native 3-prime-end adapter")
    repair=graph.input("end_repair","polynucleotide kinase (Takara 2021B)",MaterialKind.CATALYST,source=SI)
    phosphorylated=graph.product("phosphorylated","5-prime-phosphorylated captured RNA",MaterialKind.MOLECULAR,
                                state=_rna_state(terminal_segments, mod5="p"))
    graph.react("repair","PNK phosphorylates the new 5′ end",StepKind.PHOSPHORYLATION,
                ((captured,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),(phosphorylated,),source=SI)
    gel=graph.input("gel_selection","Gel selection, 500–1000 nt",MaterialKind.SELECTION,source=SI)
    selected_band=graph.product("selected_band","500–1000-nt PNK-treated RNA in the selected gel fraction",
                                MaterialKind.MOLECULAR,state=phosphorylated.state)
    repaired=graph.product("repaired","Recovered 500–1000-nt PNK-treated RNA",
                           MaterialKind.MOLECULAR,state=selected_band.state)
    offsize=graph.product("offsize","RNA outside 500-1000 nt",MaterialKind.WASTE)
    graph.react("size_select","The gel separates the retained 500–1000-nt fraction",StepKind.SELECTION,
                ((phosphorylated,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),
                (selected_band,offsize),changes_molecule=False,source=SI)
    spent_gel=graph.product("spent_selection_gel","Residual material after gel recovery",MaterialKind.WASTE)
    graph.react("recover_selected_rna","Recover the selected RNA for 5′ adapter ligation",StepKind.CLEANUP,
                ((selected_band,InputRole.TEMPLATE),),(repaired,spent_gel),changes_molecule=False,source=SI)
    graph.discard(spent_gel,"Only the recovered RNA is carried into ligation.")
    graph.declare_reviewed_scope(("recover_selected_rna",), SI)
    graph.discard(offsize,"outside the 500-1000-nt gel window")
    adapter5=graph.input("five_prime_adapter","5′ RNA adapter",MaterialKind.ADAPTER,state=ADAPTER_5P_RNA,source=SI)
    ligase5=graph.input("five_prime_ligase","5′-adapter ligase (not named in the source)",MaterialKind.CATALYST)
    selected = list(repaired.state.strands["rna"].segs)
    dual_con=Construct([Segment("5′ adapter",ADAPTER_5P_RNA,"r1"),*selected],name="two-adapter terminal RNA")
    dual=graph.product("dual_adapter","two-adapter terminal RNA",MaterialKind.MOLECULAR,state=_rna_state(dual_con))
    graph.react("ligate_five_prime","The RNA 5′ adapter joins the phosphorylated fragment",StepKind.LIGATION,
                ((repaired,InputRole.TEMPLATE),(adapter5,InputRole.STRUCTURAL),(ligase5,InputRole.CATALYST)),
                (dual,),geometry=_five_prime_ligation(selected),source=SI)
    rt_primer=graph.input("rt_primer","RT primer",MaterialKind.OLIGO,state=RT_PRIMER,source=SI)
    rt=graph.input("reverse_transcriptase","reverse transcriptase (Invitrogen 18080085; conditions not stated)",MaterialKind.CATALYST,source=SI)
    rt_input = _rna_state(dual_con)
    rt_input.anneal("bound RT primer", [Segment("RTP", RT_PRIMER, "r2")],
                    to="rna", pair=("RTP", "RTP site"))
    primed = graph.product("primed_rna", "Two-adapter RNA with RTP on its complementary interval",
                          MaterialKind.MOLECULAR, state=rt_input)
    carried = graph.product("carried_rtp", "RT primer already in the annealed preparation",
                            MaterialKind.OLIGO, state=rt_primer.state)
    graph.react("anneal_rtp", "The RT primer pairs to the 3′ adapter",
                StepKind.HYBRIDIZATION,
                ((dual, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)),
                (primed, carried), source=SI)
    first_copy, second_copy = pcr_first_copies()
    first_view = _single_strand(first_copy.template)
    first_view.note("copy", "The original RNA template can persist. The post-RT hybrid extent is unassigned.")
    cdna=graph.product("cdna","TAIL-seq first-strand cDNA and possible retained RNA",MaterialKind.MOLECULAR,
                       state=first_view,chemical_state=first_copy.template)
    graph.react("reverse_transcribe","The selected RNA fragment is copied into first-strand cDNA",StepKind.REVERSE_TRANSCRIPTION,
                ((primed,InputRole.TEMPLATE),(carried,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,),source=SI)
    fwd=graph.input("pcr_forward","PCR primer (forward)",MaterialKind.OLIGO,state=first_copy.primer,source=SI)
    rev=graph.input("pcr_reverse","PCR primer (reverse) 2, a representative of the nine indexed primers (per-sample member not stated)",MaterialKind.OLIGO,state=second_copy.primer,source=SI)
    pol=graph.input("pcr_polymerase","Phusion DNA polymerase (Thermo F-530L; cycles not stated)",MaterialKind.CATALYST,source=SI)
    copied_view = _single_strand(second_copy.template)
    copied_view.note("copy", "The first cDNA template is not consumed by copying.")
    copied = graph.product("forward_copy","First PCR copy from forward primer and co-present templates",
                           MaterialKind.MOLECULAR,
                           state=copied_view,chemical_state=second_copy.template)
    graph.react("pcr_first_copy","Within indexing PCR, extend the forward primer on first-strand cDNA",
                StepKind.EXTENSION,((cdna,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                (pol,InputRole.CATALYST)),(copied,),geometry=first_copy,source=SI)
    reverse_copy = second_copy.product("Indexed reverse PCR copy")
    indexed_view = _single_strand(reverse_copy)
    indexed = graph.product("reverse_copy",reverse_copy.name,MaterialKind.MOLECULAR,
                            state=indexed_view,chemical_state=reverse_copy)
    graph.react("pcr_second_copy","The indexed reverse primer adds the sample index to its daughter strand",
                StepKind.EXTENSION,((copied,InputRole.TEMPLATE),(rev,InputRole.STRUCTURAL),
                (pol,InputRole.CATALYST)),(indexed,),geometry=second_copy,source=SI)
    graph.annotate(DetailView(
        "pcr_second_copy", "Co-present first PCR copy",
        "The first PCR copy remains in the reaction. The next extension tracks the selected indexed strand.",
        state=copied_view.rows(),
    ))
    reciprocal = PrimerExtension(
        reverse_copy, first_copy.primer, len(PCR_FORWARD),
        "The full forward primer binds its copied complement on the indexed reverse strand.",
    )
    forward_daughter = reciprocal.product("Reciprocal copy of the indexed reverse strand")
    if forward_daughter.top().upper() != revcomp(reverse_copy.top()).upper():
        raise ValueError("The reciprocal TAIL-seq copy must reproduce the selected duplex")
    indexed_duplex = graph.product(
        "indexed_duplex", "Representative indexed PCR duplex",
        MaterialKind.MOLECULAR, state=Scene.duplex(list(forward_daughter)),
        chemical_state=forward_daughter, inferred=True,
    )
    graph.react("pcr_reciprocal_copy", "INFERRED — a reciprocal copy completes the indexed duplex",
                StepKind.EXTENSION, ((indexed,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                (pol,InputRole.CATALYST)), (indexed_duplex,), geometry=reciprocal, source=SI)
    graph.declare_reviewed_scope(("pcr_reciprocal_copy",), SI)
    amplified = graph.product("amplified_library", "Indexed PCR products before purification",
                              MaterialKind.MOLECULAR, state=indexed_duplex.state,
                              chemical_state=forward_daughter, source=SI)
    graph.react("library_pcr","Amplify the indexed descendants",StepKind.PCR,
                ((indexed_duplex,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                 (rev,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.exact(
                    indexed_duplex.chemical_state,
                    PCRPrimer("Forward PCR primer", PCR_FORWARD, len(PCR_FORWARD)),
                    PCRPrimer("Reverse PCR primer 2", second_copy.primer.top(),
                              len(second_copy.primer.top())),
                    statement="Both full primers face inward on the derived indexed duplex.",
                ),
                source=SI)
    cleanup = graph.input("library_cleanup_medium", "Post-PCR purification (method unspecified)",
                          MaterialKind.SELECTION, source=SI)
    purified = graph.product("purified_sample_library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                             state=FINAL_LIBRARY, source=SI)
    excluded = graph.product("library_cleanup_excluded", "Fractions excluded by purification",
                             MaterialKind.WASTE, source=SI)
    graph.react("library_cleanup", "Purify PCR products before sequencing", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (purified, excluded), source=SI)
    graph.discard(excluded, "Excluded by post-PCR purification; composition unspecified")
    controls_source = SI + "; ‘Preparation of spike-ins’, printed p. 6"
    phix_source = (controls_source + "; Illumina 2013 technical note, ‘Using a PhiX Control "
                   "for HiSeq Sequencing Runs’, FC-110-3001")
    phix_state = molecule("Prepared PhiX control", (role("Commercial sequencing library fragments"),))
    phix = graph.input("phix_library", "Prepared PhiX Control v3 library (FC-110-3001)",
                       MaterialKind.LIBRARY, state=phix_state, source=phix_source)
    calibration_state = molecule("Synthetic TAIL-seq calibrators",
                                 (role("Independently amplified and gel-purified calibrator molecules"),))
    controls = graph.input("poly_a_controls", "Independently amplified and gel-purified barcoded poly(A) calibrators",
                           MaterialKind.LIBRARY, state=calibration_state, source=controls_source)
    mixture = Scene.duplex(purified.state.segments, label="Selected sample TAIL-seq library duplex")
    for stock in (phix, controls):
        strand, = stock.state.strands.values()
        mixture.strand(stock.id, strand.segs, label=stock.label)
        mixture.blank(stock.id)
    library = graph.product("library", "TAIL-seq sequencing mixture with independent controls",
                            MaterialKind.LIBRARY, state=mixture, chemical_state=purified.state, source=controls_source)
    graph.react("pool_controls", "Combine the sample library with the prepared PhiX and poly(A) controls",
                StepKind.POOL,
                ((purified, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE),
                 (controls, InputRole.TEMPLATE)), (library,), source=controls_source)
    acquisition_source = SI + "; ‘Construction of TAIL-seq library’, printed p. 6"
    instrument = graph.input("hiseq_2500", "Illumina HiSeq 2500",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_pool", "TAIL-seq pool presented for paired-end acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_pool", "Present the prepared sample and control pool for 51 × 251 acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((instrument.id, "load_pool", loaded.id), acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=purified.state, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        read_lengths=READ_LENGTHS, read_uses={"Read 1": "include", "Read 2": "extract_then_include"},
        unassigned_roles=("Index 1 (i7)",),
        limitation="Supplementary Methods give the 51 × 251 paired-end run and barcoded spike-ins. "
                   "GSM1242324 (NIH3T3; SRX361906) reports HiSeq 2500 base calls and a separate intensity-derived tail-length analysis. "
                   "Separate i7 acquisition and its cycle count remain unassigned.",
    ))
    graph.declare_reviewed_scope(["total_rna","ribozero","deplete","gel_selection","size_select","three_prime_adapter","three_prime_ligase","ligate_three_prime","rnase_t1","digest","streptavidin","capture","end_repair","repair","five_prime_adapter","five_prime_ligase","ligate_five_prime","rt_primer","anneal_rtp","reverse_transcriptase","reverse_transcribe","pcr_forward","pcr_reverse","pcr_polymerase","pcr_first_copy","pcr_second_copy","library_pcr","amplified_library","library_cleanup_medium","library_cleanup","library_cleanup_excluded","phix_library","poly_a_controls","pool_controls","library"],authority)
    return graph.require_publishable()
