"""Molecular model for CH-ATAC-seq from Supplementary Table 1."""
from __future__ import annotations

import nextera as nx
import rt
import seqprimers as sp
from chemdraw import Construct, Segment, Scene, feature, revcomp, MolecularState, Workflow
from protocol_model import role
from circular import CircularizationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


MGI_P5 = "GAACGACATGGCTACGATCCGACTT"
MGI_P7 = "TGTGAGCCAAGGAGTTGTTGTCTTC"
HY_BARCODE = "TTCTCGCATG"       # representative CH-ATAC Barcoded_HY_oligo_1
TN5_BARCODE = "TCCTACCAGT"      # representative Tn5_barcode_primer_1
I7_OLIGO_INDEX = "TAGGTCCGAT"   # representative MGI_P7_index_1


def indexed_tn5_transfer() -> list[Segment]:
    """Tn5_barcode_primer_1 as Supplementary Table 1 prints it: 52 bases.

    The table writes it `A*AGCAGTGGTATCAACGCAGAGT...` with the Modification column
    reading `*:Phosphorthioate`. The `*` marks the phosphorothioate **bond** between
    the first and second base, in the same notation the table uses elsewhere; the
    base string therefore begins `AAGCAGTGG...` and is exactly `rt.SMART_HANDLE`.
    (Confirmed inside the same table: `Barcoded_HY_oligo_*` opens with
    `ACTCTGCGTTGATACCACTGCTT`, the 23-nt reverse complement of that handle.)
    """
    return [seg("SMART handle", rt.SMART_HANDLE, "tso", note="Source first A*A bond phosphorothioate; not a 5prime group"),
            seg("Tn5 barcode", TN5_BARCODE, "cbc", feature=feature("cell_tn5", "cell_barcode", "combinatorial", group="cell_id", part="Tn5")),
            seg("mosaic end", nx.ME, "me")]


def primer_c() -> list[Segment]:
    return [seg("s7", nx.S7, "s7"), seg("mosaic end", nx.ME, "me")]


def hy_head() -> list[Segment]:
    return [seg("s5", nx.S5, "s5"), seg("mosaic end", nx.ME, "me")]


def barcoded_hy() -> list[Segment]:
    return [seg("SMART-handle reverse complement", revcomp(rt.SMART_HANDLE), "tso"),
            seg("HY barcode", HY_BARCODE, "cbc", feature=feature("cell_hy", "cell_barcode", "combinatorial", group="cell_id", part="HY")),
            seg("HY-head reverse complement", revcomp(nx.ADAPTOR_S5), "s5")]



def hy_complex(*,capture=False,block=False):
    """Source HY duplex, optionally paired to one source SMART handle.

    Binding is computed; unmodelled genomic ends, Tn5 gaps and occupancy are not
    supplied by this local window. The blocker and capture are separate classes.
    """
    if capture and block:raise ValueError('Capture and blocker compete for the same HY overhang')
    sc=Scene();sc.strand('hy',barcoded_hy(),label='Source barcoded HY oligo')
    sc.anneal('head',[seg('HY head',nx.ADAPTOR_S5,'s5')],to='hy',
              pair=('HY head','HY-head reverse complement'),label='Source HY head')
    if capture:
        sc.anneal('transfer',indexed_tn5_transfer(),to='hy',
                  pair=('SMART handle','SMART-handle reverse complement'),
                  label='Source indexed Tn5 handle; DNA continuation omitted')
    if block:
        sc.anneal('block',[seg('SMART blocker',rt.SMART_HANDLE,'tso')],to='hy',
                  pair=('SMART blocker','SMART-handle reverse complement'),label='Source free-HY blocker')
    return sc


def loaded_adapter_inventory():
    sc=Scene();sc.strand('indexed',indexed_tn5_transfer(),label='Indexed Tn5 transfer')
    sc.anneal('short',[seg('short ME',nx.ME_RC,'me')],to='indexed',pair=('short ME','mosaic end'),mod5='P',label='Source ME complement')
    return sc


def filled_reference(*,indexed=False):
    """Expected molecular ends, not a simulation of undisclosed gaps or nicks."""
    source=list(final_library())
    if indexed:return Construct([Segment(x.name,x.top,x.tag,x.placeholder,True,feature=x.feature) for x in source])
    # Remove the outer MGI arms and final PCR index; retain both binding arms.
    return Construct([Segment(x.name,x.top,x.tag,x.placeholder,True,feature=x.feature)
                      for x in source[1:-2]])


def filled_scene(*,indexed=False):
    c=filled_reference(indexed=indexed)
    return Scene.duplex(list(c),label='INFERRED — '+('indexed DNA reference' if indexed else 'filled end reference'))


def library_pcr_reference(con=None):
    if con is None:con=filled_reference()
    geom=PCRGeometry.exact(con,PCRPrimer('MGI P5 primer',MGI_P5+nx.S5,len(nx.S5)),
        PCRPrimer('indexed MGI P7 primer',MGI_P7+I7_OLIGO_INDEX+nx.S7,len(nx.S7)),
        statement='Conditional pre-PCR filled-end reference; both source3prime feet and5prime overhangs checked without assigning initial Tn5 gap/ligation products.')
    wanted=geom.forward.sequence+con.top()[geom.forward_hit.end:geom.reverse_hit.start]+revcomp(geom.reverse.sequence)
    if wanted.upper()!=filled_reference(indexed=True).top().upper():
        raise ValueError('CH-ATAC reference loses a source primer/template contribution')
    return geom


def walkthrough():
    sc=Scene();sc.strand('dna',[role('nuclear genomic DNA')],label='Input nuclei')
    w=Workflow(MolecularState('0 · Isolated nuclei',tuple(sc.rows())),track_graph=False)
    def add(action,state,name,note):w.react(action,state.rows(),name=name,note=note)
    add('1 · Prepare indexed transposomes and split nuclei',loaded_adapter_inventory(),
        'Source first-round adapter inventory; active transposome not drawn',
        'Four96-well plates supply384 distinct Tn5-index wells. Anneal the indexed transfer oligo and Primer C with source5′phosphorylated ME complement at95°C2 min, cool to10°C at0.1°C/s, load Tn5 at30°C60 min. This local duplex shows the indexed transfer type; Primer C is the other source end type. The indexed oligo starts A*AG, with a phosphorothioate bond after its first A; it is not an extra base or5′phosphate.')
    tagged=Scene();tagged.strand('end',[*indexed_tn5_transfer(),role('genomic continuation / Tn5 junction',inferred=True)],label='INFERRED — indexed-end reference')
    add('2 · Tagment in each first-round well',tagged,
        'INFERRED — first barcode-bearing end class; exact gaps unassembled',
        'Tagment55°C30 min, then ice5 min. Source23 µl nuclei plus2 µl indexed Tn5 per well. Productive end classes have indexed SMART/Tn5-barcode at one end and Primer-C s7 at the other. This is an end-composition reference, not a reconstructed first integration/gap-fill reaction. Same-ended molecules are not assumed physically removed or absent.')
    add('3 · Pool, wash and split into768 HY wells',tagged,
        'INFERRED — same first-round DNA class in redistributed nuclei',
        'Pool the first-round wells, pellet500×g5 min, wash twice and resuspend in hybridization buffer. Redistribute to eight96-well plates;8 µl nuclei and2 µl25 µM preannealed HY duplex per well. Pooling changes the population, not the barcode already attached to a molecule. The shown first-round barcode is one representative, not a barcode assigned to every nucleus.')
    add('4 · Capture the first handle with a second barcode duplex',hy_complex(capture=True),
        'Known local three-strand binding reference; genomic continuation omitted',
        'Hybridize37°C90 min. The barcoded HY oligo pairs the HY head through its3′34nt arm and pairs the SMART handle through its5′23nt arm, leaving its10nt barcode between them. Scene computes all three source-strand alignments. The HY barcode is copied in reverse-complement orientation into the drawn sequencing strand; neither barcode is an RNA UMI.')
    add('5 · Block free HY duplexes before pooling',hy_complex(block=True),
        'Separate unbound-HY class; not blocker added to the occupied capture site',
        'Add0.5 µl100 µM Block_tail_primer_oligo,37°C30 min. The SMART-only blocker can occupy the free HY23nt overhang. It is a separate molecular class from the captured three-strand reference above. Then pool, pellet and wash nuclei twice. Neither blocking nor washing establishes perfect specificity or quantitative removal.')
    add('6 · PNK in the pool; split again into PCR wells',hy_complex(capture=True),
        'Source local binding reference retained; exact phosphorylated ends unassembled',
        'T4 PNK plus ATP,37°C30 min; stop with ice-cold OMNI-ATAC wash buffer, filter40 µm, pellet and remove supernatant. Redistribute into one or more96-well plates at8 µl/well. The source does not establish the whole occupied end map in this model; no particular nick is silently declared healed. Source loading-range and PCR-index-count discrepancies remain stated above.')
    add('7 · Gap-fill and ligate, then lyse nuclei',filled_scene(),
        'INFERRED — conditional filled, mixed-end DNA reference',
        'Add2 µl gap-fill mix containing Ampligase, T4 DNA polymerase, dNTPs and buffer;37°C60 min. The unique23nt HY/Tn5 overlap yields this expected end order, but does not prove a complete enzyme trajectory or every nick/gap fate. Lyse with Proteinase K/SDS55°C15 min, then the source-printed10%Tween-10 quench. Opposite s7 derives from Primer C; this is not an additional barcode-writing round.')
    add('8 · Add MGI arms and final-well index by PCR',filled_scene(indexed=True),
        'INFERRED — source-primer-compatible indexed reference',
        'Use5′phosphorylated MGI-P5+s5 primer and MGI-P7+10nt index+s7 primer with KAPA HiFi. The3′s5/s7 portions bind; the MGI arms/index begin as5′overhangs.72°C5 min,98°C3 min;12 cycles98°C10 s/65°C15 s/72°C1 min;72°C5 min,4°C hold. Both primer/template contributions are checked on the conditional filled-end reference. Pool products and purify0.5–1.0×VAHTS DNA Clean Beads; quantify dsDNA.')
    add('9 · Circularize and make DNBs for DNBSEQ-T7',filled_scene(indexed=True),
        'INFERRED — same PCR DNA reference; kit circle/DNB products unassembled',
        'The source uses VAHTS Circularization Kit for MGI followed by DNA nanoballs. The exact selected circular strand, junction and DNB architecture are not reconstructed by this linear library view. Read1 uses100cycles with dark windows11–33 and44–62, then Read2 100cycles. The10nt final index is a molecular width, not a source-transcribed index-read programme. Standard Nextera primer placements below are computational references; actual custom TM primer polymers remain unassembled.')
    return w

SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["R2"])


def hy_tn5_junction() -> str:
    """The HY/Tn5 junction, computed as the unique overlap of the two printed oligos.

    `revcomp(Barcoded_HY_oligo)` reads `s5 · ME · HY-barcode' · SMART handle` and the
    indexed Tn5 transfer strand reads `SMART handle · Tn5 barcode · ME`. Their maximal
    overlap is the shared handle, so the order in a conditional filled-in P5-side reference can be computed.
    Matching overlap does not prove the occupied intermediate or the exact enzyme trajectory. Raises if the
    overlap ever stops being unique or stops being the handle.
    """
    hy_top = revcomp("".join(s.top for s in barcoded_hy()))
    transfer = "".join(s.top for s in indexed_tn5_transfer())
    overlaps = [n for n in range(1, min(len(hy_top), len(transfer)) + 1)
                if hy_top[-n:] == transfer[:n]]
    if overlaps != [len(rt.SMART_HANDLE)]:
        raise ValueError("CH-ATAC HY/Tn5 oligos no longer share exactly one overlap")
    return rt.SMART_HANDLE


def final_library(insert_nt: int = 32) -> Construct:
    lib = Construct([
        seg("MGI P5", MGI_P5, "p5"), seg("s5", nx.S5, "s5"),
        seg("mosaic end", nx.ME, "me"),
        seg("HY barcode, read orientation", revcomp(HY_BARCODE), "cbc",
            feature=feature("cell_hy", "cell_barcode", "combinatorial", group="cell_id", part="HY")),
        seg("SMART handle shared by the HY and Tn5 oligos", hy_tn5_junction(), "tso"),
        seg("Tn5 barcode", TN5_BARCODE, "cbc",
            feature=feature("cell_tn5", "cell_barcode", "combinatorial", group="cell_id", part="Tn5")),
        seg("mosaic end after barcodes", nx.ME, "me"),
        seg("accessible genomic DNA", "X" * insert_nt, placeholder=True),
        seg("opposite mosaic end", nx.ME_RC, "me"),
        seg("s7 reverse complement", nx.S7_RC, "s7"),
        seg("i7, read orientation", revcomp(I7_OLIGO_INDEX), "cbc",
            feature=feature("sample_i7", "sample_index", "whitelist", whitelist="published MGI P7 index set")),
        seg("MGI P7 reverse complement", revcomp(MGI_P7), "p7"),
    ], name="CH-ATAC sequencing library")
    problems = sp.verify(lib, SEQ_PRIMERS,
                         required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if problems:
        raise ValueError("invalid CH-ATAC library: " + "; ".join(problems))
    return lib


def primer_landings(lib: Construct | None = None):
    lib = lib or final_library()
    return [(p, sp.locate(lib, p)) for p in SEQ_PRIMERS]


def read1_layout() -> list[tuple[str, str]]:
    return [("1&ndash;10", "HY barcode"), ("11&ndash;33", "SMART handle — dark"),
            ("34&ndash;43", "Tn5 barcode"), ("44&ndash;62", "mosaic end — dark"),
            ("63&ndash;", "accessible genomic DNA")]


METHODS = ("STAR Methods, 'Library construction of CH-ATAC-seq' "
           "(doi:10.1016/j.devcel.2024.01.015, p. e4)")

# STAR Methods, 'MGI library preparation and sequencing' (p. e5) prints the read 1 and
# read 2 cycle counts and the dark windows, but neither the index-read length nor the
# bases of the "custom TM (Tn5 modified) sequencing primers".
READ_RECIPE = ("The defining STAR Methods print the DNBSEQ-T7 recipe: 100 cycles of read 1 "
               "with a dark reaction from cycles 11-33 and 44-62, and 100 cycles of read 2, "
               "after circularization with a VAHTS Circularization Kit for MGI and DNB "
               "preparation. Those dark windows match the modelled read 1 (HY barcode 1-10, "
               "shared handle 11-33, Tn5 barcode 34-43, mosaic end 44-62). The custom TM "
               "sequencing primer polymers remain unassembled in this model: the Nextera primers drawn here are "
               "placed by computation on the modelled library, and the 10-nt i7 in the library establishes the encoded index width. "
               "The printed run recipe does not assign index-read acquisition or cycles.")

def protocol_graph() -> ProtocolGraph:
    source="Defining source: https://doi.org/10.1016/j.devcel.2024.01.015"
    graph=ProtocolGraph("CH-ATAC-seq",authority=source)
    nuclei=graph.input("nuclei","isolated nuclei",MaterialKind.BIOLOGICAL,primary=True)
    t_a=graph.product("tn5_well_a","representative Tn5-index well A nuclei",MaterialKind.BIOLOGICAL)
    t_b=graph.product("tn5_well_b","representative Tn5-index well B nuclei",MaterialKind.BIOLOGICAL)
    graph.react("tn5_split","Split nuclei across 384 indexed-Tn5 wells",StepKind.SPLIT,
                ((nuclei,InputRole.TEMPLATE),),(t_a,t_b))
    transposomes_a = graph.input("transposomes_a", "Well A indexed-handle and Primer-C transposomes",
                                 MaterialKind.ADAPTER)
    transposomes_b = graph.input("transposomes_b", "Well B indexed-handle and Primer-C transposomes",
                                 MaterialKind.ADAPTER)
    well_roles = []
    for well, stock in (("a", transposomes_a), ("b", transposomes_b)):
        adapter = graph.product(f"transposome_adapter_{well}",
                                f"Adapter contribution of well {well.upper()} transposomes", MaterialKind.ADAPTER)
        enzyme = graph.product(f"transposome_enzyme_{well}",
                               f"Tn5 activity of the same well {well.upper()} transposomes", MaterialKind.CATALYST)
        graph.react(f"transposome_roles_{well}", "Identify the adapter and catalyst roles of the well stock",
                    StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (adapter, enzyme),
                    changes_molecule=False)
        well_roles.append(((adapter, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)))
    tagged_a=graph.product("tagged_a","Tn5-indexed nuclei from well A",MaterialKind.MOLECULAR)
    tagged_b=graph.product("tagged_b","Tn5-indexed nuclei from well B",MaterialKind.MOLECULAR)
    other_a = graph.product("other_tagmentation_a", "Other tagmentation products co-present in well A",
                            MaterialKind.MOLECULAR)
    other_b = graph.product("other_tagmentation_b", "Other tagmentation products co-present in well B",
                            MaterialKind.MOLECULAR)
    graph.react("tagment_a","Tagment with indexed-handle and Primer-C transposomes in well A",
                StepKind.TAGMENTATION,
                ((t_a,InputRole.TEMPLATE), *well_roles[0]),(tagged_a,other_a))
    graph.react("tagment_b","Tagment with indexed-handle and Primer-C transposomes in well B",
                StepKind.TAGMENTATION,
                ((t_b,InputRole.TEMPLATE), *well_roles[1]),(tagged_b,other_b))
    pool1=graph.product("tn5_pool","pooled Tn5-indexed nuclei",MaterialKind.MOLECULAR)
    graph.react("tn5_pooling","Pool the indexed-Tn5 wells",StepKind.POOL,
                ((tagged_a,InputRole.TEMPLATE),(other_a,InputRole.TEMPLATE),
                 (tagged_b,InputRole.TEMPLATE),(other_b,InputRole.TEMPLATE)),(pool1,),
                changes_molecule=False)
    h_a=graph.product("hy_well_a","representative HY-index well A nuclei",MaterialKind.MOLECULAR)
    h_b=graph.product("hy_well_b","representative HY-index well B nuclei",MaterialKind.MOLECULAR)
    graph.react("hy_split","Redistribute nuclei across 768 HY-barcode wells",StepKind.SPLIT,
                ((pool1,InputRole.TEMPLATE),),(h_a,h_b))
    hy=graph.input("hy_duplex","pre-annealed barcoded HY capture duplex",MaterialKind.ADAPTER)
    captured_a=graph.product("hy_captured_a","HY-barcode-captured fragments from well A",
                             MaterialKind.MOLECULAR)
    captured_b=graph.product("hy_captured_b","HY-barcode-captured fragments from well B",
                             MaterialKind.MOLECULAR)
    graph.react("hybridize_a","Hybridize HY duplex to the SMART handle in well A",
                StepKind.HYBRIDIZATION,
                ((h_a,InputRole.TEMPLATE),(hy,InputRole.STRUCTURAL)),(captured_a,))
    graph.react("hybridize_b","Hybridize HY duplex to the SMART handle in well B",
                StepKind.HYBRIDIZATION,
                ((h_b,InputRole.TEMPLATE),(hy,InputRole.STRUCTURAL)),(captured_b,))
    # Supplementary Table 1, common primers: Block_tail_primer_oligo, "Block free
    # annealing hybridization primers". Its bases equal the SMART handle, so it can
    # occupy the free HY duplexes' handle-complementary overhang. STAR Methods
    # "Library construction of CH-ATAC-seq" (mmc3 p. e4): hybridization 37 C 90 min,
    # then 0.5 ul of 100 uM block tail primer oligo per well, 30 min at 37 C, then pool.
    block=graph.input("block_tail_oligo","Block_tail_primer_oligo (SMART-handle blocker)",
                      MaterialKind.OLIGO,state=(seg("SMART handle",rt.SMART_HANDLE,"tso"),))
    blocked_a=graph.product("hy_blocked_a","HY-captured nuclei from well A with free HY overhangs blocked",
                            MaterialKind.MOLECULAR)
    blocked_b=graph.product("hy_blocked_b","HY-captured nuclei from well B with free HY overhangs blocked",
                            MaterialKind.MOLECULAR)
    graph.react("block_a","Block free HY duplexes with Block_tail_primer_oligo in well A",
                StepKind.HYBRIDIZATION,
                ((captured_a,InputRole.TEMPLATE),(block,InputRole.STRUCTURAL)),(blocked_a,))
    graph.react("block_b","Block free HY duplexes with Block_tail_primer_oligo in well B",
                StepKind.HYBRIDIZATION,
                ((captured_b,InputRole.TEMPLATE),(block,InputRole.STRUCTURAL)),(blocked_b,))
    pool2=graph.product("hy_pool","pooled Tn5/HY dual-barcoded nuclei",MaterialKind.MOLECULAR)
    graph.react("hy_pooling","Pool the HY-index wells",StepKind.POOL,
                ((blocked_a,InputRole.TEMPLATE),(blocked_b,InputRole.TEMPLATE)),(pool2,))
    # STAR Methods (mmc3 p. e4): the pooled, washed nuclei get a T4 PNK + ATP mix,
    # 37 C 30 min, before they are re-split for the final indexed PCR.
    pnk=graph.input("t4_pnk","T4 polynucleotide kinase with ATP",MaterialKind.CATALYST)
    phosphorylated=graph.product("pnk_pool","pooled dual-barcoded nuclei after T4 PNK",
                                 MaterialKind.MOLECULAR)
    graph.react("pnk","Phosphorylate 5' ends with T4 PNK in the pool",StepKind.PHOSPHORYLATION,
                ((pool2,InputRole.TEMPLATE),(pnk,InputRole.CATALYST)),(phosphorylated,),
                source=METHODS)
    stop_buffer = graph.input("pnk_stop_buffer", "Ice-cold OMNI-ATAC wash buffer",
                              MaterialKind.CONDITION)
    stopped = graph.product("pnk_stopped_pool", "Pooled nuclei after stopping the PNK reaction",
                            MaterialKind.MOLECULAR)
    graph.react("stop_pnk", "Stop the PNK treatment with cold wash buffer", StepKind.QUENCHING,
                ((phosphorylated, InputRole.TEMPLATE), (stop_buffer, InputRole.CONDITION)),
                (stopped,), source=METHODS)
    recovery = graph.input("pnk_recovery_conditions", "Nuclear filtration and centrifugation",
                           MaterialKind.CONDITION)
    recovered = graph.product("recovered_pnk_pool", "Recovered nuclei for redistribution",
                              MaterialKind.MOLECULAR)
    excluded = graph.product("pnk_recovery_waste", "Removed strainer residue and supernatant",
                             MaterialKind.WASTE)
    graph.react("recover_pnk_nuclei", "Filter and pellet the nuclei before redistribution",
                StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)),
                (recovered, excluded), source=METHODS, changes_molecule=False)
    graph.discard(excluded, "Excluded during filtration and pellet recovery.")
    graph.declare_reviewed_scope(("pnk_stop_buffer", "stop_pnk", "pnk_recovery_conditions",
                                  "recover_pnk_nuclei"), METHODS)
    pcr_a=graph.product("pcr_well_a","representative final-index PCR well A input",MaterialKind.MOLECULAR)
    pcr_b=graph.product("pcr_well_b","representative final-index PCR well B input",MaterialKind.MOLECULAR)
    graph.react("pcr_split","Divide dual-barcoded material across final indexed-PCR wells",
                StepKind.SPLIT,((recovered,InputRole.TEMPLATE),),(pcr_a,pcr_b))
    # STAR Methods (mmc3 p. e4): in each final well, a gap-fill mix of Ampligase DNA
    # ligase with its buffer, dNTP and T4 DNA polymerase, 37 C 60 min. Placement and
    # reagents are printed. The represented fill product uses the expected end
    # order derived from the oligo layout, with actual nick completion unresolved.
    t4_pol = graph.input("t4_dna_polymerase", "T4 DNA polymerase", MaterialKind.CATALYST)
    ampligase = graph.input("ampligase", "Ampligase thermostable DNA ligase", MaterialKind.CATALYST)
    fill_nucleotides = graph.input("fill_nucleotides", "dNTPs in the reported gap-fill mix",
                                   MaterialKind.MOLECULAR)
    fill_buffer = graph.input("fill_buffer", "Ampligase DNA ligase buffer",
                              MaterialKind.CONDITION)
    filled_a=graph.product("hy_filled_a","Conditional filled mixed-end fragments in PCR well A",
                           MaterialKind.MOLECULAR,state=filled_reference(),inferred=True)
    filled_b=graph.product("hy_filled_b","Conditional filled mixed-end fragments in PCR well B",
                           MaterialKind.MOLECULAR,state=filled_reference(),inferred=True)
    for suffix,template,filled in (("a",pcr_a,filled_a),("b",pcr_b,filled_b)):
        graph.react("hy_fill_"+suffix,
                    "Gap-fill with T4 DNA polymerase and seal with Ampligase in PCR well "+suffix.upper(),
                    StepKind.EXTENSION,
                    ((template, InputRole.TEMPLATE), (fill_nucleotides, InputRole.STRUCTURAL),
                     (t4_pol, InputRole.CATALYST), (ampligase, InputRole.CATALYST),
                     (fill_buffer, InputRole.CONDITION)), (filled,),
                    source=METHODS)
    # STAR Methods (mmc3 p. e4): proteinase K/SDS nuclei lysis 55 C 15 min, Tween
    # quench, then PCR mix in the same well.
    lysis=graph.input("nuclei_lysis","proteinase K/SDS nuclei lysis buffer",MaterialKind.CATALYST)
    released={}
    for suffix,filled in (("a",filled_a),("b",filled_b)):
        lysate=graph.product("released_"+suffix,"released fragments in PCR well "+suffix.upper(),
                                       MaterialKind.MOLECULAR,state=filled.state,inferred=True)
        graph.react("lyse_"+suffix,"Release fragments with proteinase K/SDS in PCR well "+suffix.upper(),
                    StepKind.DEPROTEINIZATION,
                    ((filled,InputRole.TEMPLATE),(lysis,InputRole.CATALYST)),(lysate,),
                    source=METHODS,changes_molecule=False)
        tween = graph.input("tween_" + suffix, "Tween-10 allocation for SDS quench",
                            MaterialKind.CONDITION, source=METHODS)
        released[suffix] = graph.product("quenched_" + suffix, "Quenched lysate in the same PCR well",
                                         MaterialKind.MOLECULAR, state=lysate.state, inferred=True)
        step_id = "quench_sds_" + suffix
        graph.react(step_id, "Quench SDS before adding PCR mix", StepKind.QUENCHING,
                    ((lysate, InputRole.TEMPLATE), (tween, InputRole.CONDITION)),
                    (released[suffix],), source=METHODS, changes_molecule=False)
        graph.declare_reviewed_scope((tween.id, step_id), METHODS)
    # Supplementary Table 1, "PCR P5 primer" (5'-phosphorylated) and MGI_P7_index_1.
    p5=graph.input("mgi_p5_primer","MGI P5-side PCR primer",MaterialKind.OLIGO,
                   state=(seg("MGI P5",MGI_P5,"p5"),seg("s5",nx.S5,"s5")))
    p7=graph.input("indexed_mgi_p7_primer","indexed MGI P7-side PCR primer",
                   MaterialKind.OLIGO,
                   state=(seg("MGI P7",MGI_P7,"p7"),seg("i7",I7_OLIGO_INDEX,"cbc"),
                          seg("s7",nx.S7,"s7")))
    kapa=graph.input("kapa_hifi","KAPA HiFi HotStart ReadyMix",MaterialKind.CATALYST)
    final=final_library()
    indexed_wells = []
    for suffix,template in (("a",released["a"]),("b",released["b"])):
        library=graph.product("library_"+suffix,final.name+" sublibrary "+suffix.upper(),
                              MaterialKind.LIBRARY,state=final)
        graph.react("library_pcr_"+suffix,"Add indexed MGI ends in a 12-cycle PCR in well "+suffix.upper(),
                    StepKind.PCR,
                    ((template,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
                     (p7,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),(library,),
                    source=METHODS,
                    geometry=library_pcr_reference(template.state))
        indexed_wells.append(library)
    pooled = graph.product("pcr_pool", "Pool of indexed PCR products from final wells",
                           MaterialKind.LIBRARY, state=final)
    graph.react("pool_pcr", "Pool the indexed PCR products", StepKind.POOL,
                tuple((well, InputRole.TEMPLATE) for well in indexed_wells), (pooled,),
                source=METHODS)
    beads = graph.input("library_cleanup_beads", "0.5–1.0× VAHTS DNA Clean Beads",
                        MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_linear_library", "Purified linear library for MGI preparation",
                            MaterialKind.LIBRARY, state=final)
    waste = graph.product("library_cleanup_waste", "Nonretained bead cleanup material",
                          MaterialKind.WASTE)
    graph.react("clean_pcr_pool", "Purify the DNA library pool with VAHTS beads", StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (cleaned, waste),
                source=METHODS)
    graph.discard(waste, "Material outside the retained library fraction.")
    conversion_source = (METHODS + "; VAHTS Circularization Kit NM201 v22.1, §§8.1–8.4 "
                         "as a same-named comparator")
    circularization_mix = graph.input(
        "mgi_circularization_mix", "Named VAHTS MGI circularization kit",
        MaterialKind.MOLECULAR, source=conversion_source)
    splint = graph.product("mgi_splint", "Splint Oligo, exact study order unassigned",
                           MaterialKind.OLIGO)
    circle_ligase = graph.product("mgi_circle_ligase", "Rapid DNA Ligase component",
                                  MaterialKind.CATALYST)
    splint_buffer = graph.product("mgi_splint_buffer", "Rapid Splint Buffer component",
                                   MaterialKind.CONDITION)
    graph.react("mgi_circularization_components", "Identify the relevant kit contributions by role",
                StepKind.GENERIC,((circularization_mix,InputRole.TEMPLATE),),
                (splint,circle_ligase,splint_buffer),changes_molecule=False,source=conversion_source)
    circle = graph.product("mgi_circle", "Single-stranded circular DNA library",
                           MaterialKind.MOLECULAR, source=conversion_source)
    graph.react("circularize_mgi", "Convert the purified linear library to single-stranded circles",
                StepKind.CIRCULARIZATION,
                ((cleaned, InputRole.TEMPLATE),(splint,InputRole.STRUCTURAL),
                 (circle_ligase,InputRole.CATALYST),(splint_buffer,InputRole.CONDITION)),
                (circle,), source=conversion_source,
                geometry=CircularizationGeometry.known(
                    "splinted single-strand ligation",
                    statement="The paper names the VAHTS kit and ssDNA circularization. The "
                              "same-named NM201 guide supports the splinted mechanism; "
                              "the selected CH-ATAC strand and joined sequence remain open."))
    dnb_source = (METHODS + "; MGI DNBSEQ-T7RS Quick Operation Guide H-020-000579-00 "
                  "v1.0, December 2022, pp. 1–3, period platform-family comparator")
    dnb_mix = graph.input("dnb_mix", "DNB synthesis enzyme mix; study reagent revision unassigned",
                          MaterialKind.CATALYST, source=dnb_source)
    dnb = graph.product("dnb_library", "CH-ATAC DNA nanoballs for DNBSEQ-T7",
                        MaterialKind.LIBRARY, source=dnb_source)
    graph.react("make_dnb", "Generate DNA nanoballs from the circular library",
                StepKind.EXTENSION, ((circle, InputRole.TEMPLATE),(dnb_mix, InputRole.CATALYST)),
                (dnb,), source=dnb_source)
    graph.sequence(dnb,SequencingPlan(
        library=final,primers=SEQ_PRIMERS,
        acquired_roles=("Read 1","Read 2"),
        unassigned_roles=("Index 1 (i7)","Index 2 (i5)"),
        read_lengths={"Read 1":100,"Read 2":100},
        read_uses={"Read 1":"extract_then_include","Read 2":"include"},
        limitation=READ_RECIPE))
    graph.declare_reviewed_scope((
        "nuclei","tn5_split","transposomes_a","transposomes_b","transposome_roles_a","transposome_roles_b",
        "tagment_a","tagment_b",
        "tn5_pooling","hy_split","hy_duplex","hybridize_a","hybridize_b","block_tail_oligo",
        "block_a","block_b","hy_pooling","t4_pnk","pnk","pcr_split","t4_dna_polymerase","ampligase","fill_nucleotides","fill_buffer",
        "hy_fill_a","hy_fill_b","nuclei_lysis","lyse_a","lyse_b","kapa_hifi","mgi_p5_primer",
        "indexed_mgi_p7_primer","library_pcr_a","library_pcr_b","library_a","library_b",
        "pool_pcr","library_cleanup_beads","clean_pcr_pool","cleaned_linear_library"),source)
    graph.declare_reviewed_scope(("mgi_circularization_mix", "mgi_circularization_components", "circularize_mgi"), conversion_source)
    graph.declare_reviewed_scope(("dnb_mix", "make_dnb", "dnb_library"), dnb_source)
    return graph.require_publishable()
