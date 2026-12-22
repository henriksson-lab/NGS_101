"""Protocol-owned source, oligos, workflow and reaction graph."""
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
from circular import CircularizationGeometry
from endprep import repair_and_dA_tail
from protocol_model import closed_circle, molecule, role
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind

import illumina as il
from adapter_ligation import reported_adapter_end
from chemdraw import complement_segments
from endprep import dA_tailed_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import SourceClaim, SourceDiscrepancy

# Standard TruSeq single-index chemistry (user rule 2026-12-20): Step 35 and the
# REAGENTS list name TruSeq indexed adapters and PCR primer cocktail FC-121-4001.
# The adapter and primer bases are drawn from the Illumina Adapter Sequences
# document through lib/illumina, marked inferred, with the kit named.
KIT = "TruSeq indexed adapters and PCR primer cocktail, Illumina FC-121-4001"
VENDOR = "Illumina Adapter Sequences #1000000002694, TruSeq single-index adapters"
UNIVERSAL = il.TRUSEQ_P5_FULL                     # 58 nt, 3′-T ligating end
INDEX_ADAPTER_5 = il.INDEX1_PRIMER                # 33 nt, begins with the 12-nt stem


def _s(name, text, tag=None, **kw):
    return Segment(name, text, tag, inferred=True, **kw)


U_P5 = _s("P5", il.P5, "p5")
U_ARM = _s("Read 1 arm", UNIVERSAL[len(il.P5):-13], "r1")
U_STEM = _s("Read 1 site 3′ end with ligating T", UNIVERSAL[-13:], "r1")
I_STEM = _s("Index adapter stem", INDEX_ADAPTER_5[:12], "r2")
I_ARM = _s("Index read primer site", INDEX_ADAPTER_5[12:], "r2")
I7 = _s("i7 index", "N" * 6, "cbc", placeholder=True,
        feature=feature("cirseq_sample_index", "sample_index", "whitelist",
                        whitelist="Illumina TruSeq LT single-index adapter set"))
P7_END = _s("P7", il.P7_RC, "p7")
TANDEM = (Segment("RNA copy 1", "X" * 10, placeholder=True, length_bp=90),
          Segment("RNA copy 2", "X" * 10, placeholder=True, length_bp=90),
          Segment("RNA copy 3", "X" * 10, placeholder=True, length_bp=90))
INSERT_DA = Segment("insert 3′ dA", "A")
LEFT = (U_P5, U_ARM, U_STEM)
RIGHT = (I_STEM, I_ARM, I7, P7_END)
FINAL_LIBRARY = Construct([*LEFT, *TANDEM, INSERT_DA, *RIGHT],
                          name="INFERRED — TruSeq single-index CirSeq library")
SEQ_PRIMERS = (sp.TRUSEQ["R1"],)
ADAPTER_BASES = len(UNIVERSAL) + len(INDEX_ADAPTER_5) + len(I7) + len(il.P7_RC)
TANDEM_DUPLEX = Construct(list(TANDEM), name="tandem-repeat cDNA")
TAILED = dA_tailed_scene(repair_and_dA_tail(TANDEM_DUPLEX),
                         label="blunted, 5′-phosphorylated, dA-tailed tandem-repeat cDNA")
TRUSEQ_DA_LIGATION = reported_adapter_end(
    "TruSeq indexed adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
    inferred=True, substrate_scenes=(TAILED,),
    statement=("Step 31 dA-tails the cDNA and Step 35 ligates TruSeq indexed adapters "
               f"({KIT}). The standard universal oligo ends in a 3′ T that pairs with "
               "the substrate 3′ dA; bases are from the vendor adapter table."))
TITLE = 'CirSeq — circular resequencing of RNA virus populations'
NOTES = '01_cirseq.html'
SOURCE = '<a href="https://doi.org/10.1038/nprot.2014.118">Acevedo and Andino, <i>Nature Protocols</i> (2014)</a>.'
SUMMARY = 'Short viral RNA fragments are circularized and copied repeatedly by rolling-circle reverse transcription, placing at least three linked template copies inside one Illumina read.'
CAVEAT = ('INFERRED — The protocol names TruSeq indexed adapters and the PCR primer cocktail (FC-121-4001) '
          'without printing their bases. The adapter and primer sequences shown are the standard '
          'TruSeq single-index sequences from the Illumina adapter table. The study index member '
          'and any index read are not reported. Repeat copies are drawn as three placeholders of '
          'one 85–100-nt circle.')
READ_LENGTHS = {'Read 1': 300}
FINAL_CAPTION = ('INFERRED — standard TruSeq single-index adapters flank tandem copies of one '
                 'circularized RNA fragment; Read 1 enters the first copy.')
SEQUENCING_INTRO = ("The protocol recommends 300-nt single reads on MiSeq. "
                    "Read 1 covers at least three tandem copies, which are aligned into a consensus. "
                    "The indexed adapter carries a sample index; the protocol reports no index-read settings.")


def oligos():
    return ()


def adapter_ligated_scene():
    """The two TruSeq Y-adapters sealed onto the dA-tailed tandem cDNA."""
    top = [*LEFT, *TANDEM, INSERT_DA, *RIGHT]
    insert_comp = complement_segments(list(TANDEM))
    bottom = [_s("right universal adapter 3′ end with T", UNIVERSAL[-13:], "r1"),
              *insert_comp, Segment("bottom insert 3′ dA", "A"),
              _s("left index adapter stem", INDEX_ADAPTER_5[:12], "r2")]
    sc = Scene()
    sc.strand("top", top, label="INFERRED — adapter-ligated strand (Y arms unpaired)")
    sc.anneal("bottom", bottom, to="top", pair=(insert_comp[-1].name, TANDEM[0].name),
              unpaired=tuple(seg.name for seg in insert_comp if seg.is_role_token()),
              label="opposite strand: adapter stems and insert")
    sc.junction("top", U_STEM.name, TANDEM[0].name, "adapter ligation")
    sc.junction("top", INSERT_DA.name, I_STEM.name, "adapter ligation")
    sc.note("bottom", "The opposite strand continues into its own universal and index arms, not drawn.")
    return sc


def protocol_graph():
    library = FINAL_LIBRARY
    primers = SEQ_PRIMERS
    source = "Acevedo and Andino, Nature Protocols (2014); doi:10.1038/nprot.2014.118"
    graph = ProtocolGraph("CirSeq", authority=source)
    viral_rna = graph.input(
        "viral_rna", "purified viral RNA", MaterialKind.BIOLOGICAL,
        state=molecule("purified viral RNA", (role("viral RNA"),)), primary=True)
    zinc = graph.input("zinc_fragmentation", "Zn2+ fragmentation condition",
                       MaterialKind.CONDITION)
    fragments = graph.product(
        "rna_fragments", "fragmented viral RNA", MaterialKind.MOLECULAR,
        state=molecule("fragmented viral RNA", (role("short viral RNA fragments"),)))
    graph.react("fragment", "Fragment viral RNA with Zn2+", StepKind.FRAGMENTATION,
                ((viral_rna, InputRole.TEMPLATE), (zinc, InputRole.CONDITION)),
                (fragments,))
    size_rule = graph.input("size_selection", "85–100-nt size-selection rule",
                            MaterialKind.SELECTION)
    selected = graph.product(
        "selected_rna", "85–100-nt viral RNA fragments", MaterialKind.MOLECULAR,
        state=molecule("size-selected RNA", (role("RNA fragment selected within 85–100nt; variable length"),)))
    rejected = graph.product("rejected_sizes", "RNA outside the 85–100-nt window",
                             MaterialKind.WASTE)
    graph.react("select_size", "Select 85–100-nt RNA fragments", StepKind.SELECTION,
                ((fragments, InputRole.TEMPLATE), (size_rule, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "does not fit at least three linked copies within the long read")

    kinase = graph.input("polynucleotide_kinase", "T4 polynucleotide kinase (Step 18 mix)",
                         MaterialKind.CATALYST)
    phosphorylated = graph.product("phosphorylated_rna", "5-prime-phosphorylated RNA fragments",
                                   MaterialKind.MOLECULAR, state=selected.state)
    graph.react("phosphorylate", "5-prime-phosphorylate selected RNA (same Step 18 mix as ligation)",
                StepKind.PHOSPHORYLATION,
                ((selected, InputRole.TEMPLATE), (kinase, InputRole.CATALYST)),
                (phosphorylated,))
    rna_ligase = graph.input("rna_ligase", "T4 RNA ligase 1 with 1 mM ATP", MaterialKind.CATALYST)
    circle_state = closed_circle("circular RNA template", (role("RNA fragment"),),
                                 closure_label="RNA intramolecular ligation")
    circles = graph.product("rna_circles", "circularized viral RNA fragments",
                            MaterialKind.MOLECULAR, state=circle_state)
    graph.react("circularize", "Circularize RNA fragments", StepKind.CIRCULARIZATION,
                ((phosphorylated, InputRole.TEMPLATE), (rna_ligase, InputRole.CATALYST)),
                (circles,), geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The protocol circularizes phosphorylated RNA fragments with T4 RNA ligase 1."))

    random_rt = graph.input("random_rt_primer", "random hexamers (Invitrogen N8080127)",
                            MaterialKind.OLIGO, state=Construct([Segment("random hexamer", "N" * 6, placeholder=True, length_bp=6)]))
    reverse_transcriptase = graph.input("reverse_transcriptase", "SuperScript III reverse transcriptase",
                                       MaterialKind.CATALYST)
    rnase_h = graph.input("rnase_h", "RNase H (added after 2 min at 42 °C)", MaterialKind.CATALYST)
    tandem_state = molecule("rolling-circle cDNA", (
        role("template copy 1"), role("template copy 2"), role("template copy 3")))
    tandem = graph.product("tandem_cdna", "rolling-circle tandem-repeat cDNA",
                           MaterialKind.MOLECULAR, state=tandem_state)
    graph.react("rolling_circle_rt", "Random-prime rolling-circle reverse transcription",
                StepKind.REVERSE_TRANSCRIPTION,
                ((circles, InputRole.TEMPLATE), (random_rt, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST),
                 (rnase_h, InputRole.CATALYST)), (tandem,))
    dna_polymerase = graph.input("second_strand_polymerase",
                                 "NEBNext second-strand synthesis enzyme mix (E6111)",
                                 MaterialKind.CATALYST)
    ds_construct = TANDEM_DUPLEX
    double_stranded = graph.product("double_stranded_cdna", ds_construct.name,
                                    MaterialKind.MOLECULAR, state=Scene.duplex(
                                        list(TANDEM), label="double-stranded tandem-repeat cDNA",
                                        unpaired=tuple(seg.name + "'" for seg in TANDEM if seg.is_role_token())))
    graph.react("second_strand", "Synthesize the second cDNA strand", StepKind.EXTENSION,
                ((tandem, InputRole.TEMPLATE),
                 (dna_polymerase, InputRole.CATALYST)), (double_stranded,),
                reason="Step 25 uses the NEBNext second-strand module at 16 °C for 2.5 h; its priming mechanism remains unassigned pending applicable module-original review.")
    repair = graph.input("end_repair_mix", "NEBNext end-repair enzyme mix", MaterialKind.CATALYST)
    repaired = graph.product("repaired_cdna", "blunt tandem-repeat cDNA",
                             MaterialKind.MOLECULAR, state=double_stranded.state)
    graph.react("end_repair", "Blunt the double-stranded cDNA", StepKind.END_REPAIR,
                ((double_stranded, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
                (repaired,))
    tailing = graph.input("a_tailing_enzyme", "Klenow fragment (3′→5′ exo−)", MaterialKind.CATALYST)
    tailed = graph.product("tailed_cdna", "dA-tailed tandem-repeat cDNA",
                           MaterialKind.MOLECULAR,
                           state=TAILED)
    graph.react("a_tail", "Add one 3-prime dA to each cDNA end", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)), (tailed,))
    adapter_view = Scene()
    adapter_view.strand("universal oligo", list(LEFT), label="TruSeq universal adapter oligo")
    adapter_view.anneal("index oligo", list(RIGHT), to="universal oligo",
                        pair=(I_STEM.name, U_STEM.name),
                        unpaired=(I_ARM.name, I7.name, P7_END.name, U_P5.name, U_ARM.name),
                        label="TruSeq indexed adapter oligo")
    adapters = graph.input("truseq_adapters", "TruSeq indexed adapter (FC-121-4001), standard sequences",
                           MaterialKind.ADAPTER, state=adapter_view, inferred=True, source=VENDOR)
    ligase = graph.input("adapter_ligase", "NEBNext Quick T4 DNA ligase", MaterialKind.CATALYST)
    ligated = graph.product("ligated_library", "TruSeq-ligated CirSeq library",
                            MaterialKind.MOLECULAR, state=adapter_ligated_scene(), inferred=True)
    graph.react("adapter_ligation", "Ligate TruSeq indexed adapters", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=TRUSEQ_DA_LIGATION)
    ligated_rule = graph.input("ligated_size_selection",
                               "10% urea-PAGE excision of 450–600-nt ligated DNA",
                               MaterialKind.SELECTION)
    ligated_selected = graph.product("selected_ligated_library",
                                     "450–600-nt adapter-ligated library",
                                     MaterialKind.MOLECULAR, state=ligated.state)
    ligated_rejected = graph.product("rejected_ligated_sizes",
                                     "ligation products outside the excised 450–600-nt band",
                                     MaterialKind.WASTE)
    graph.react("select_ligated", "Excise 450–600-nt adapter-ligated DNA (Steps 36–45)",
                StepKind.SELECTION,
                ((ligated, InputRole.TEMPLATE), (ligated_rule, InputRole.SELECTION)),
                (ligated_selected, ligated_rejected))
    graph.discard(ligated_rejected, "left in the urea-PAGE gel; excised fragments must be at least 435 bases (135 adapter bases plus at least 300 insert bases)")
    ppc1 = Construct([_s("PPC P5 primer", il.P5[:20], "p5")], name="TruSeq PPC P5 member")
    ppc2 = Construct([_s("PPC P7 primer", il.P7[:21], "p7")], name="TruSeq PPC P7 member")
    pcr_primers = graph.input("pcr_primer_cocktail", "TruSeq PCR primer cocktail (FC-121-4001), P5 member",
                              MaterialKind.OLIGO, state=ppc1, inferred=True, source=VENDOR)
    pcr_primers_p7 = graph.input("pcr_primer_cocktail_p7",
                                 "TruSeq PCR primer cocktail (FC-121-4001), P7 member",
                                 MaterialKind.OLIGO, state=ppc2, inferred=True, source=VENDOR)
    phusion = graph.input("phusion", "Phusion high-fidelity DNA polymerase", MaterialKind.CATALYST)
    final_state = Scene.duplex(list(library), label=FINAL_CAPTION,
                               unpaired=tuple(seg.name + "'" for seg in library if seg.is_role_token()))
    amplified = graph.product("amplified_library", "amplified CirSeq library",
                              MaterialKind.MOLECULAR, state=final_state, inferred=True)
    cycling = graph.input("pcr_cycling", "15 amplification cycles at 98/65/72 °C (Steps 46–47)",
                          MaterialKind.CONDITION)
    graph.react("library_pcr", "Amplify the adapter-ligated library with the TruSeq PCR primers", StepKind.PCR,
                ((ligated_selected, InputRole.TEMPLATE), (pcr_primers, InputRole.STRUCTURAL),
                 (pcr_primers_p7, InputRole.STRUCTURAL), (phusion, InputRole.CATALYST),
                 (cycling, InputRole.CONDITION)), (amplified,),
                geometry=StrandPCRGeometry(
                    ligated_selected.state,
                    (PCRStrandContact("top", pcr_primers_p7.id, ppc2, len(ppc2)),),
                    "The standard PPC P7 member pairs with the index-adapter 3′ end of the ligated "
                    "strand. The P5 member pairs only with the copy of the universal arm. "
                    "Bases are the vendor PPC sequences for FC-121-4001."))
    page_rule = graph.input("native_page_purification", "7.5% native PAGE excision",
                            MaterialKind.SELECTION)
    final = graph.product("sequencing_library", "PAGE-purified CirSeq library",
                          MaterialKind.LIBRARY, state=final_state, inferred=True)
    page_rejected = graph.product("rejected_amplified_sizes",
                                  "amplified DNA outside the excised band",
                                  MaterialKind.WASTE)
    graph.react("purify_amplified", "Gel-purify the amplified library (Steps 48–53)",
                StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (page_rule, InputRole.SELECTION)),
                (final, page_rejected))
    graph.discard(page_rejected, "left in the 7.5% PAGE gel (Step 52 repeats Steps 42–44)")
    graph.sequence(final, SequencingPlan(library=library, acquired_roles=("Read 1",),
        read_lengths=READ_LENGTHS, read_uses={"Read 1": "include"},
        primers=SEQ_PRIMERS,
        limitation="The protocol recommends single 300-nt reads so that one read contains at least three tandem copies. "
                   "The TruSeq Read 1 site is inferred from the standard adapter. No paired Read 2 or index-read settings are reported."))
    graph.annotate(SourceDiscrepancy(
        "truseq_adapters", "Combined indexed-adapter length",
        (SourceClaim("Acevedo and Andino 2014, Procedure Step 43 CRITICAL STEP",
                     "Excised fragments of at least 435 bases account for the combined length of the indexed adapters (135 bases)."),
         SourceClaim("Illumina Adapter Sequences #1000000002694, TruSeq single-index adapters",
                     f"The universal (58 nt) and indexed (63 nt) adapter oligos add {ADAPTER_BASES} bases to an insert.")),
        "The drawing uses the vendor adapter sequences.",
        "The protocol names FC-121-4001 but prints no adapter bases; the vendor table gives the full standard oligos.",
        "The protocol does not say how it counted 135 bases or whether separately ordered equivalent oligos were longer."))
    graph.declare_reviewed_scope((
        "viral_rna", "zinc_fragmentation", "fragment", "size_selection", "select_size",
        "polynucleotide_kinase", "phosphorylate", "rna_ligase", "circularize",
        "random_rt_primer", "reverse_transcriptase", "rnase_h", "rolling_circle_rt",
        "second_strand_polymerase", "second_strand",
        "end_repair_mix", "end_repair", "a_tailing_enzyme", "a_tail",
        "truseq_adapters", "adapter_ligase", "adapter_ligation", "ligated_library",
        "ligated_size_selection", "selected_ligated_library", "rejected_ligated_sizes",
        "select_ligated", "pcr_primer_cocktail", "pcr_primer_cocktail_p7", "phusion", "amplified_library",
        "library_pcr", "pcr_cycling", "native_page_purification", "rejected_amplified_sizes",
        "purify_amplified", "sequencing_library",
    ), source)
    return graph.require_publishable()
