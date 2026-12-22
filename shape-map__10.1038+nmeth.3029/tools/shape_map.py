"""Source-owned fragmented, random-nonamer SHAPE-MaP preparation."""
from dataclasses import replace

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import seqprimers as sp
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import role
from protocol_graph import (ProtocolGraph, MaterialKind as M, InputRole as I,
                            StepKind as K, SequencingPlan)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer

TITLE = 'SHAPE-MaP — RNA structure by mutational profiling'
NOTES = '01_shape-map.html'
SOURCE = '<a href="https://doi.org/10.1038/nmeth.3029">Siegfried et al. (2014)</a>, published author manuscript PMC4259394, Online Methods pp. 8–10.'
SUMMARY = 'SHAPE RNA 2′-O-adducts cause mutations during MaP reverse transcription. This graph selects the fragmented E. coli 16S rRNA branch with random nonamer DNA primers.'
CAVEAT = (
    "The 16S rRNA sequence window shows reference positions 20–39 from the "
    "model-RNA supplement. The copied DNA is a reference example. The exact "
    "fragment ends, adducts, mutations and recovery of residual material vary."
)
TRUSEQ_MANUFACTURER = (
    "Illumina TruSeq v2 datasheet 770-2009-039, Fig. 4D–E; 15026486 Rev. A, p. 89; "
    "and Illumina Adapter Sequences #1000000002694 v22 p. 80. "
    "The paper names TruSeq forked adapters and uses its own emulsion PCR."
)
SEQUENCING_ENDING = (
    "This candidate uses the complete TruSeq single-index fork named by family "
    "in the 2014 study. Index 1 is an example of a physical six-base index. "
    "The sample’s historical stock, actual index assignment, assigned instrument, "
    "acquired reads and cycle counts remain open."
)
PCR_STATEMENT = (
    "Siegfried et al. (2014), Online Methods p. 9, specifies Q5 emulsion PCR after "
    "TruSeq forked-adapter ligation but does not print the PCR primers. Illumina 15026486 "
    "Rev. A p. 89 states that TruSeq enrichment uses primers that anneal to the ends of the "
    "adapters. INFERRED: the forks already carry complete P5 and P7 ends, so the shown "
    "primers are the standard Illumina P5 and P7 terminal sequences (Illumina Adapter "
    "Sequences #1000000002694). The study's exact primer orders and any 5′ extensions "
    "beyond P5/P7 are not published."
)
P5_PRIMER = PCRPrimer("P5 terminal primer", il.P5, anneal_nt=len(il.P5), inferred=True)
P7_PRIMER = PCRPrimer("P7 terminal primer", il.P7, anneal_nt=len(il.P7), inferred=True)
READ_SPECS_NOTE = ('The processing method retains reads with at least 25 bases after quality '
                   'trimming at Q10. In the random-nonamer route it excludes ten bases '
                   'at the 3′ end from mutation counting. These are processing boundaries.')


# Model-RNA supplement, model_RNAs_DATA/16S.1m7.map, rows 20–39, sequence column.
RIBOSOMAL_WINDOW = 'UGGCUCAGAUUGAACGCUGG'


RNA_WINDOW = Segment("16S rRNA positions 20–39", RIBOSOMAL_WINDOW)
DNA_WINDOW = Segment("16S cDNA reference window", revcomp(RIBOSOMAL_WINDOW.replace("U", "T")),
                     inferred=True)
CDNA = Construct([
    Segment("Unknown 5′ cDNA flank", "X" * 12, placeholder=True),
    DNA_WINDOW,
    Segment("Unknown 3′ cDNA flank", "X" * 12, placeholder=True),
], name="Representative 16S cDNA")
UNIVERSAL_CORE = Segment("Universal paired stem", il.STEM_COMPLEMENT, inferred=True)
INDEXED_CORE = Segment("Indexed paired stem", il.STEM, inferred=True)
ADAPTER_T = Segment("Adapter 3′ dT", "T", inferred=True)
INSERT_A = Segment("Transferred cDNA dA", "A", inferred=True)
UNIVERSAL = (
    Segment("P5 and Read 1 arm", il.TRUSEQ_P5_FULL[:-(len(il.STEM) + 1)], inferred=True),
    UNIVERSAL_CORE,
    ADAPTER_T,
)
INDEXED = (
    INDEXED_CORE,
    Segment("Read 2 arm remainder", il.CANONICAL_ARM_READ2[len(il.STEM):], inferred=True),
    Segment("Example i7", "ATCACG", inferred=True,
            feature=feature("shape_truseq_index_reference", "sample_index", "fixed")),
    Segment("P7 complement", il.P7_RC, inferred=True),
)
FINISHED = Construct([*UNIVERSAL, *CDNA, INSERT_A, *INDEXED], name="Compatible TruSeq 16S library")
CANDIDATE_PRIMERS = tuple(sp.TRUSEQ[role] for role in ("R1", "I1", "R2"))


def truseq_reference():
    """The two ordered Illumina reference strands."""
    branch_arms = (UNIVERSAL[0].name, *(part.name for part in INDEXED[1:]))
    scene = Scene()
    scene.strand("universal strand", list(UNIVERSAL), label="Inferred full TruSeq fork")
    scene.anneal("indexed strand", list(INDEXED), to="universal strand",
                 pair=(INDEXED_CORE.name, UNIVERSAL_CORE.name), unpaired=branch_arms, mod5="p")
    scene.ligation_end("universal strand", ADAPTER_T.name, kind="cohesive",
                       polarity="3-prime", owner="adapter", text="Reference 3′ dT end")
    return scene


def ligated_scene():
    """The selected cDNA duplex receives a reference fork at each end."""
    bottom_insert = complement_segments(list(CDNA))
    bottom_universal = [replace(part, name=part.name + " (opposite)") for part in UNIVERSAL]
    bottom_indexed = [replace(part, name=part.name + " (opposite)") for part in INDEXED]
    bottom_a = replace(INSERT_A, name=INSERT_A.name + " (opposite)")
    scene = Scene()
    scene.strand("top", list(FINISHED), label="Inferred 16S cDNA with both TruSeq forks")
    scene.anneal("bottom", [*bottom_universal, *bottom_insert, bottom_a, *bottom_indexed],
                 to="top", pair=(bottom_insert[1].name, DNA_WINDOW.name),
                 unpaired=(UNIVERSAL[0].name, bottom_universal[0].name,
                           *(part.name for part in INDEXED[1:]),
                           *(part.name for part in bottom_indexed[1:])))
    for strand, universal_t, insert, added_a, indexed_core in (
        ("top", ADAPTER_T, list(CDNA), INSERT_A, INDEXED_CORE),
        ("bottom", bottom_universal[-1], bottom_insert, bottom_a, bottom_indexed[0]),
    ):
        scene.junction(strand, universal_t.name, insert[0].name, "TruSeq-to-cDNA seal")
        scene.junction(strand, added_a.name, indexed_core.name, "cDNA-to-TruSeq seal")
    return scene


def native(stage):
    if stage == "tailed":
        prepared = EndPreparedDuplex(CDNA, five_prime_phosphate=True, three_prime_overhang="A")
        return dA_tailed_scene(prepared, label="A-tailed representative 16S cDNA")
    if stage in ("duplex", "repaired"):
        return Scene.duplex(list(CDNA), label="Representative 16S cDNA duplex")
    scene = Scene()
    if stage in ("rna", "modified", "fragmented"):
        scene.strand("RNA", [role("upstream 16S rRNA context"), RNA_WINDOW,
                             role("downstream 16S rRNA context")], label={
                                 "rna": "16S rRNA reference window",
                                 "modified": "16S rRNA with variable 2′-O-adduct positions",
                                 "fragmented": "RNA fragment with unassigned ends",
                             }[stage])
    else:
        scene.strand("original RNA", [role("possible residual RNA; adducts remain on RNA")])
        scene.strand("cDNA", [Segment("Incorporated random nonamer", "N" * 9), *CDNA],
                     label="First-strand cDNA; mutations vary")
        scene.strand("residual oligos", [role("possible residual free nonamers")])
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    def inp(i, label, kind=M.CONDITION, state=None):
        return g.input(i, label, kind, state=state)
    def op(i, label, kind, x, extra, stage):
        y = g.product(i+'_out', label+' mixture', M.MOLECULAR, state=native(stage))
        g.react(i, label, kind, ((x,I.TEMPLATE), *extra), (y,))
        return y
    def cleanup(i, label, x):
        selection = inp(i+'_selection', label, M.SELECTION)
        y = g.product(i+'_out', label+' retained mixture', x.kind, state=x.state)
        waste = g.product(i+'_waste', label+' nonretained fraction', M.WASTE)
        g.react(i, label, K.CLEANUP, ((x,I.TEMPLATE),(selection,I.SELECTION)), (y,waste))
        g.discard(waste, 'Physical cleanup fraction. The source reports no recoveries, so the removed material is not assumed to be one class.')
        return y
    raw = g.input('rna', 'folded E. coli DH5α 16S rRNA aliquot', M.MOLECULAR, state=native('rna'), primary=True)
    reagent = inp('shape', 'SHAPE reagent condition; untreated/denatured controls independently prepared')
    x = op('modify', 'Acylate flexible RNA 2′ hydroxyls', K.CHEMICAL_CONVERSION, raw, ((reagent,I.CONDITION),), 'modified')
    x = cleanup('modification_cleanup', 'RNeasy MinElute or G-50 purification named by source; selection unresolved', x)
    frag = inp('fragment_condition', 'Mg-containing fragmentation condition; source Online Methods p. 9')
    x = op('fragment', 'Fragment original modified RNA', K.FRAGMENTATION, x, ((frag,I.CONDITION),), 'fragmented')
    x = cleanup('fragment_desalt', 'G-50 spin-column desalting', x)
    primer_scene = Scene(); primer_scene.strand('primer', [Segment('random nonamer DNA','N'*9)], label='source random nonamer DNA pool')
    primer = inp('rt_primer', 'random nonamer DNA primers for fragmented 16S rRNA', M.OLIGO, primer_scene)
    rt = inp('map_rt', 'SuperScript II under source Mn-containing MaP conditions', M.CATALYST)
    x = op('reverse_transcribe', 'Copy RNA into mutationally encoded DNA', K.REVERSE_TRANSCRIPTION, x, ((primer,I.STRUCTURAL),(rt,I.CATALYST)), 'rt')
    x = cleanup('rt_desalt', 'G-50 spin-column desalting after RT', x)
    second = inp('second_mix', 'NEBNext E6111 second-strand synthesis module', M.CATALYST)
    x = op('second_strand', 'Synthesize independent second DNA strand', K.EXTENSION, x, ((second,I.CATALYST),), 'duplex')
    x = cleanup('second_cleanup', 'PureLink Micro PCR cleanup', x)
    repair = inp('repair_mix', 'NEBNext E6050 end repair', M.CATALYST)
    x = op('end_repair', 'Repair double-stranded cDNA ends', K.END_REPAIR, x, ((repair,I.CATALYST),), 'repaired')
    x = cleanup('repair_cleanup', 'AMPure XP 1.6:1 bead cleanup', x)
    tail = inp('tail_mix', 'NEBNext E6053 dA tailing', M.CATALYST)
    x = op('da_tail', 'Add 3′ dA overhangs to the repaired duplex', K.TAILING, x, ((tail,I.CATALYST),), 'tailed')
    adapter = inp("truseq_adapters", "Study's TruSeq-compatible forked adapters, shown by vendor reference",
                  M.ADAPTER, truseq_reference())
    ligase = inp('ligation_mix', 'NEB M2200 quick ligation module', M.CATALYST)
    ligated = g.product("adapted", "Representative doubly ligated 16S cDNA",
                        M.MOLECULAR, state=ligated_scene(),
                        inferred=True, source=TRUSEQ_MANUFACTURER)
    g.react("ligate_adapters", "Infer both TruSeq fork attachments", K.LIGATION,
            ((x, I.TEMPLATE), (adapter, I.STRUCTURAL), (ligase, I.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", x.state, adapter.state,
                statement="TruSeq v2 Fig. 4 and its published orders support applying this fork "
                          "at both dA-tailed ends. The illustrated six-base index is a vendor example.",
            ), source=TRUSEQ_MANUFACTURER)
    f, r = (g.input(i, label, M.OLIGO, inferred=True, source=TRUSEQ_MANUFACTURER,
                    state=Construct([Segment(p.name, p.sequence, tag, inferred=True)], name=p.name))
            for i, label, p, tag in (
                ("pcr_forward", "Inferred P5 terminal enrichment primer", P5_PRIMER, "p5"),
                ("pcr_reverse", "Inferred P7 terminal enrichment primer", P7_PRIMER, "p7")))
    pol = inp("pcr_polymerase", "Q5 Hot Start High-Fidelity DNA Polymerase (NEB M0493)", M.CATALYST)
    emulsion = inp("pcr_program", "Thirty cycles in emulsion")
    amplified = g.product("amplified", "Inferred completed TruSeq duplex after enrichment",
                          M.MOLECULAR, state=Scene.duplex(list(FINISHED)),
                          inferred=True, source=TRUSEQ_MANUFACTURER)
    g.react("library_pcr", "Enrich the doubly adapted fragment by emulsion PCR", K.PCR,
            ((ligated, I.TEMPLATE), (f, I.STRUCTURAL), (r, I.STRUCTURAL),
             (pol, I.CATALYST), (emulsion, I.CONDITION)), (amplified,),
            geometry=PCRGeometry.exact(FINISHED, P5_PRIMER, P7_PRIMER, statement=PCR_STATEMENT))
    library = g.product("library", "Pooled library class after Qubit and Bioanalyzer checks",
                        M.LIBRARY, state=amplified.state, inferred=True, source=TRUSEQ_MANUFACTURER)
    companions = inp("companion_libraries", "Other libraries in the reported pool; assignment open", M.MOLECULAR)
    g.react("library_pool", "Pool qualified libraries for sequencing", K.POOL,
            ((amplified, I.TEMPLATE), (companions, I.TEMPLATE)), (library,), changes_molecule=False,
            reason="The depicted class is carried in the pool. Actual companion libraries and QC aliquots remain open.")
    g.sequence(library, SequencingPlan(FINISHED, CANDIDATE_PRIMERS,
                                      acquisition="unspecified", limitation=SEQUENCING_ENDING))
    g.declare_reviewed_scope(REVIEWED, SOURCE)
    return g.require_publishable()

REVIEWED = ('rna','shape','modify','modification_cleanup_selection','modification_cleanup','fragment_condition','fragment','fragment_desalt_selection','fragment_desalt','rt_primer','map_rt','reverse_transcribe','rt_desalt_selection','rt_desalt','second_mix','second_strand','second_cleanup_selection','second_cleanup','repair_mix','end_repair','repair_cleanup_selection','repair_cleanup','tail_mix','da_tail','truseq_adapters','ligation_mix','ligate_adapters','pcr_forward','pcr_reverse','pcr_polymerase','pcr_program','library_pcr','companion_libraries','library_pool','library')
