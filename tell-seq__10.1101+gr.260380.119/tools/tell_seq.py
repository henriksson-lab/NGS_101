"""Molecular architecture of the original TELL-seq linked-read protocol."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, revcomp,
                      annotation_rows, feature, strand_row)
import illumina as il
import seqprimers as sp
from pcr import PCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

TITLE = "TELL-seq — single-tube bead-linked reads"
NOTES = "01_tell-seq.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1101/gr.260380.119">Chen et al., <i>Genome Research</i> (2020)</a>.'
SUMMARY = "Stable MuA strand-transfer complexes and hybrid capture keep fragments from one long DNA molecule associated with one clonally barcoded bead in an unpartitioned tube."

def seg(name, top, tag=None, **kw): return Segment(name, top, tag, **kw)

LINKED = feature("tell.linked-molecule", "linked_read_barcode", "random",
                 note="18-base TELL bead molecular barcode read as Index 1")
SAMPLE = feature("tell.sample", "sample_index", "combinatorial",
                 note="8-base library multiplex barcode read as Index 2")

# Read-backed intervals (2026-12-20).  Bounded sample: first 4 MB of each FASTQ of
# SRR10584145 (C. jejuni TELL-seq library, MiniSeq, BioProject PRJNA591637 of this
# paper; 78,648 Read 1 and 76,656 Read 2 records).  Read 1 read-through after the
# insert (26,544 reads) gives the Mu-end complement and the constant tract before
# the 18-nt barcode, then a constant tract before the P7 complement (about 450-800
# reads reach it).  Read 2 read-through (25,891 reads) gives a constant 33-nt tract,
# the T503 sample index (TGTTCTCT in top-strand orientation, Tell-Read guide) and
# the P5 complement.  These are sequenced intervals; UST does not publish the bead
# adaptor, transposon or primer oligos, so their physical boundaries stay open.
READ_SAMPLE = ("ENA SRR10584145 (PRJNA591637, C. jejuni, MiniSeq), first 4 MB of each "
               "FASTQ; consensus of adapter read-through, ≥90% per base")
READ1_REGION = "ACACTCTTTCCCTACATTAACTGCACCGGCCCA"
MU_END_COMPLEMENT = "TGAAGCGGCGCACGAAAAACGCGAAAGCGTTTCACGATAAATGCGAAAAC"
READ2_TRACT = "GGGAACGGATGGAGGTGGAGTAAGTGACCTGTCCCAGCGTCTCCACATGACCA"
BEAD_P7_TRACT = "ATCACCGACTGCCCATAGAGAGGCTCTGG"
assert revcomp(MU_END_COMPLEMENT).endswith("CA")  # transferred Mu strand ends CA-3'

LONG_DNA = Construct([seg("high-molecular-weight genomic DNA", "X"*58, placeholder=True,
                          length_bp=50000)], name="long genomic molecule")
# Figure 1B (published, rendered p. 899): P5 | 8-base Index 2 | Read 1 region | insert
# (100-400 bp) | Read 2 region | 18-base Index 1 | P7.  Figure 1A shows the bead barcode
# oligo joined to the first (blue) transposon end, which is therefore the Read 2 region;
# the second transpososome (red) supplies the Read 1 region.  Bead constructs are drawn
# from the bead-tethered 5' end, i.e. the strand opposite to the final top strand.
def bead_side_intervals():
    """Read-backed bead-side tracts, drawn on the bead strand (reverse complement of the library top strand)."""
    return [
        seg("bead-tethered adaptor, 5′ part not published", "[bead adaptor]", "p7", placeholder=True),
        seg("bead-side tract before P7 (read-backed)", revcomp(BEAD_P7_TRACT), "p7", inferred=True),
        seg("18-nt linked-read barcode", "N"*18, "cbc", placeholder=True, feature=LINKED),
        seg("Read 2-side tract (read-backed)", revcomp(READ2_TRACT), "r2", inferred=True),
        seg("first transposon Mu end (read-backed)", revcomp(MU_END_COMPLEMENT), "r2", inferred=True),
    ]

CAPTURED = Construct([
    *bead_side_intervals(),
    seg("captured long genomic DNA", "X"*58, placeholder=True, length_bp=50000),
], name="bead-captured strand-transfer complex")
SECOND_TAGGED = Construct([
    *bead_side_intervals(),
    seg("genomic subfragment", "X"*34, placeholder=True),
    seg("second end, Read 1-region complement (read-backed; joining chemistry not described)",
        revcomp(READ1_REGION), "r1", inferred=True),
], name="two-ended bead-captured linked fragment")
RELEASED = Construct(list(SECOND_TAGGED), name="bead-retained barcoded subfragment after STC disruption")

AMPLIFICATION_GUIDE = (
    "UST TELL-Seq WGS Library Prep User Guide, document 100005 v5, pp. 17–19"
)
SEQUENCING_GUIDE = "UST TELL-Seq Library Sequencing User Guide, Rev B, pp. 4–7"
PCR_PRIMER_EXCEPTIONS = {
    "library_pcr": "UST WGS guide 100005 v5, pp. 17–19, names Primer I and the T5-series Primer II "
                   "(8-nt sample index) without sequences; the paper and its supplements print no "
                   "primer bodies. Read-through in SRR10584145 shows the library tracts they create, "
                   "not the primer boundaries.",
}


def pcr_precursor() -> Scene:
    """Trace the bead-associated native strand and the regional primer targets."""
    scene = Scene()
    scene.strand("bead strand", RELEASED.segments,
                 label="Bead-associated fragment entering PCR")
    scene.mark("bead strand", "bead-side tract before P7 (read-backed)",
               "Inferred P7-side target region, outside the retained linked barcode")
    scene.mark("bead strand", "second end, Read 1-region complement (read-backed; joining chemistry not described)",
               "Second end supplies the P5-side target region")
    return scene

FINAL = Construct([
    seg("P5", il.P5, "p5"),
    seg("8-nt sample index", "N"*8, "cbc", placeholder=True, feature=SAMPLE),
    seg("Read 1 region (read-backed)", READ1_REGION, "r1", inferred=True),
    seg("genomic insert (100-400 bp)", "X"*34, placeholder=True),
    seg("Mu end complement (read-backed)", MU_END_COMPLEMENT, "r2", inferred=True),
    seg("Read 2-side tract (read-backed)", READ2_TRACT, "r2", inferred=True),
    seg("18-nt linked-read barcode", "N"*18, "cbc", placeholder=True, feature=LINKED),
    seg("bead-side tract before P7 (read-backed)", BEAD_P7_TRACT, "p7", inferred=True),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="TELL-seq Illumina library")
FINAL_LIBRARY = FINAL
SEQ_PRIMERS = ()
FINAL_CAPTION = ("Figure 1B order: P5, 8-base sample index (Index 2), Read 1 region, 100–400 bp insert, Read 2 region, "
                 "18-base molecular barcode (Index 1), P7. INFERRED — the region bases are read-through consensus from a "
                 "deposited TELL-seq run of this paper; a 29-base tract between the barcode and P7, absent from Figure 1B, "
                 "is also observed.")
FORMATTED_READS = (
    "Index 2 demultiplexing leaves one Index 1 barcode stream and two genomic streams per sample. "
    "For the human Long Ranger analysis, the pipeline maps each corrected 18-base barcode "
    "to a 16-base compatible identifier, then prefixes that identifier and seven Ns to the "
    "genomic Read 1 sequence. The prefixed Read 1 is a processed FASTQ record."
)
SEQUENCING_ENDING = (
    "The paper reports 2 × 146 paired-end reads, an 18-cycle Index 1 read and an "
    "8-cycle Index 2 read. The vendor Rev B guide specifies custom primers for "
    "Read 1, Read 2 and Index 1. Its custom Index 2 primer is platform-dependent: "
    "NextSeq requires it for the multiplex index read. MiSeq and NovaSeq use flow-cell P5. "
    "The guide also allows omitting Index 2 for a single-sample run. The published run shown here acquired it. "
    + FORMATTED_READS)

SEQUENCING_UNAVAILABLE = (
    "UST does not publish its custom Read 1, Read 2 and Index 1 primers. The region bases "
    "beside the insert and barcode are read-through consensus from a deposited run of this "
    "paper (" + READ_SAMPLE + "), so the primer footprints within them are not assigned.")

READ_SPECS = (
    sp.read_spec("Read 1",146,"genomic insert","include"),
    sp.read_spec("Index 1 (i7)",18,"linked-molecule barcode","extract"),
    sp.read_spec("Index 2 (i5)",8,"sample index","demultiplex"),
    sp.read_spec("Read 2",146,"genomic insert","include"),
)

def rows(con, label=""):
    unknown = tuple(s.name + "'" for s in con if s.is_role_token())
    return [*Scene.duplex(list(con), label=label, unpaired=unknown).rows(),
            *annotation_rows(con)]

INITIAL_NAME = "High-molecular-weight genomic DNA"
INITIAL_ROWS = tuple(rows(LONG_DNA,"HMW DNA"))

def workflow():
    wf=Workflow(MolecularState(INITIAL_NAME, INITIAL_ROWS))
    wf.react("Simultaneous MuA strand transfer and bead capture", rows(CAPTURED,"on bead"),
             note="0.1–5 ng DNA, 3–10 million barcoded TELL beads, non-barcoded spacer beads and transpososomes in one 0.2-mL tube; "
                  "STCs are captured on bead barcode oligos by hybridization (Supplemental Fig. S1A also lists a ligase in this mix).")
    wf.react("Second transpososome tags between STCs", rows(SECOND_TAGGED,"on bead"),
             note="The second transposon end supplies the other library-amplification priming site (Read 1 region in Figure 1B).")
    wf.react("Break STCs and wash the magnetic beads", pcr_precursor().rows(),
             note="Disrupting the protein complexes fragments the target; captured barcoded DNA stays on the TELL beads.")
    wf.react("Amplify off beads; add P5 with sample index and P7", rows(FINAL,"library"),
             note="Eight cycles for human DNA and 13–14 for microbial DNA in the defining paper.")
    return wf


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    dna=graph.input("hmw_dna","high-molecular-weight human genomic DNA",
                    MaterialKind.MOLECULAR,state=LONG_DNA,primary=True)
    bead_adapter=graph.input("bead_adapter","clonally barcoded TELL bead oligos (3-µm magnetic beads)",
                             MaterialKind.ADAPTER,inferred=True,
                             source=SOURCE+" (adapter bases not published)")
    spacer=graph.input("spacer_beads","non-barcoded spacer beads and viscous reaction solution",
                       MaterialKind.CONDITION)
    mua=graph.input("mua","MuA transpososomes",MaterialKind.CATALYST)
    ligase=graph.input("capture_ligase","ligase in the simultaneous barcoding mix",MaterialKind.CATALYST,
                       source=SOURCE+" (Supplemental Fig. S1A Method 1 lists transpososomes, barcoded beads, ligase and genomic DNA; "
                              "mapped to TELL-seq by the Results description of the simultaneous reaction; ligated junction not described)")
    captured=graph.product("captured","bead-captured strand-transfer complexes",
                           MaterialKind.MOLECULAR,state=CAPTURED,inferred=True,
                           source=SOURCE+" (adapter bases not published)")
    graph.react("capture_transfer","Combine MuA strand transfer with bead capture in one tube",
                StepKind.TAGMENTATION,
                ((dna,InputRole.TEMPLATE),(bead_adapter,InputRole.STRUCTURAL),
                 (mua,InputRole.CATALYST),(ligase,InputRole.CATALYST),
                 (spacer,InputRole.CONDITION)),(captured,))
    second_adapter=graph.input("second_adapter","second MuA transpososome (Read 1 region end)",
                               MaterialKind.ADAPTER,inferred=True,
                               source=SOURCE+" (adapter bases not published)")
    double_tagged=graph.product("double_tagged","two-ended bead-captured linked fragments",
                                MaterialKind.MOLECULAR,state=SECOND_TAGGED,inferred=True,
                                source=SOURCE+" (adapter bases not published)")
    like_ended=graph.product("like_ended_candidates",
                             "candidate fragments lacking one of the two unlike priming ends",
                             MaterialKind.MOLECULAR,inferred=True,
                             source=SOURCE+" (candidate from end geometry; not described in the paper)")
    graph.react("second_transfer","Second transpososome tags DNA between STCs",
                StepKind.TAGMENTATION,
                ((captured,InputRole.TEMPLATE),(second_adapter,InputRole.STRUCTURAL),
                 (mua,InputRole.CATALYST)),(double_tagged,like_ended))
    graph.mark_terminal(Terminal(like_ended.id,Disposition.UNRESOLVED,
        "Candidate only: such fragments would not be amplified exponentially, but the paper describes no step that removes them."))
    disruption=graph.input("disruption_condition","STC disruption condition (kit-specific; paper names heat, protease or SDS as STC-disassembling treatments)",
                           MaterialKind.CONDITION)
    native_precursor = pcr_precursor()
    released=graph.product("released","barcoded subfragments retained on TELL beads",
                           MaterialKind.MOLECULAR,state=native_precursor,inferred=True,
                           source=SOURCE+" (adapter bases not published)")
    graph.react("release","Break strand-transfer complexes",
                StepKind.DEPROTEINIZATION,
                ((double_tagged,InputRole.TEMPLATE),(disruption,InputRole.CONDITION)),
                (released,))
    magnet=graph.input("magnetic_wash","magnetic separation and bead washes",MaterialKind.SELECTION)
    washed=graph.product("washed_beads","washed TELL beads with captured barcoded DNA",
                         MaterialKind.MOLECULAR,state=native_precursor,inferred=True,
                         source=SOURCE+" (Fig. 1A, breaking and washing)")
    wash_waste=graph.product("wash_supernatant","bead wash supernatant: unbound DNA, released proteins and reagents",
                             MaterialKind.WASTE)
    graph.react("wash_beads","Wash the magnetic TELL beads",StepKind.CLEANUP,
                ((released,InputRole.TEMPLATE),(magnet,InputRole.SELECTION)),(washed,wash_waste))
    graph.discard(wash_waste,"removed with the bead wash supernatant")
    allocation_source = AMPLIFICATION_GUIDE + "; Amplify Library, procedure steps 1–5"
    allocated = graph.product("pcr_bead_contribution", "Transferred suspension containing retained TELL beads",
                              MaterialKind.MOLECULAR, state=washed.state, inferred=True)
    unused = graph.product("unallocated_beads", "Possible remaining washed bead suspension",
                           MaterialKind.MOLECULAR, state=washed.state, inferred=True)
    graph.react("allocate_pcr_beads", "INFERRED — transfer the bead contribution for library PCR",
                StepKind.SPLIT, ((washed, InputRole.TEMPLATE),), (allocated, unused),
                changes_molecule=False, source=allocation_source,
                reason="The guide transfers a resuspended bead aliquot. The exact aliquot and "
                       "whether this preparation needed the conditional supernatant withdrawal "
                       "are unassigned for the published human samples.")
    graph.mark_terminal(Terminal(unused.id, Disposition.UNRESOLVED,
                                 "Any remaining beads have no assigned use in the selected reaction."))
    graph.declare_reviewed_scope(("allocate_pcr_beads",), allocation_source)
    forward=graph.input("pcr_forward","Primer II (T5 series), P5-side library PCR primer with 8-nt sample index",
                        MaterialKind.OLIGO,inferred=True,
                        source=AMPLIFICATION_GUIDE + "; " + SEQUENCING_GUIDE)
    reverse=graph.input("pcr_reverse","Primer I, P7-side library PCR primer",
                        MaterialKind.OLIGO,inferred=True,
                        source=AMPLIFICATION_GUIDE + "; Fig. 1B inferred end assignment")
    polymerase=graph.input("pcr_polymerase","library PCR polymerase in vendor 2× master mix",MaterialKind.CATALYST,
                            source=AMPLIFICATION_GUIDE)
    amplification_mix = MolecularState(
        "New library copies and bead-associated material before magnetic recovery",
        (strand_row(FINAL, prefix="New library copy 5′–", suffix="–3′"), Row(),
         *allocated.state.rows()),
    )
    amplified=graph.product("amplified_library",FINAL.name,MaterialKind.MOLECULAR,state=amplification_mix,
                          inferred=True,source=SOURCE+" (Figure 1B architecture; region bases from read-through in " + READ_SAMPLE + ")")
    graph.react("library_pcr","Amplify the human library off beads (8 cycles); add P5, sample index and P7",StepKind.PCR,
                ((allocated,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                 (reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (amplified,),geometry=PCRGeometry.unavailable(
                    allocated.state,
                    reason="The wash retains bead-bound DNA after the second transfer shown in Figure 1A. "
                           "Figure 1B constrains the P7-side region to the bead side of "
                           "the retained barcode. UST does not publish Primer I or Primer II; "
                           "the read-backed library tracts do not show where the primer "
                           "bodies end."), source=SOURCE + " Fig. 1A–B and Library preparation Methods")
    cleanup_source = "UST WGS Guide 100005 v5, Clean Up Library, pp. 19–20"
    magnet_after_pcr = graph.input("post_pcr_magnet", "Magnet for the reference post-PCR transfer",
                                  MaterialKind.SELECTION, inferred=True, source=cleanup_source)
    cleared = graph.product("cleared_amplicons", "PCR product in the transferred supernatant",
                            MaterialKind.MOLECULAR, state=FINAL, inferred=True)
    spent_beads = graph.product("post_pcr_tell_beads", "Separated TELL beads with residual material",
                               MaterialKind.WASTE, state=allocated.state, inferred=True)
    graph.react("transfer_pcr_supernatant", "INFERRED — transfer amplicon supernatant off the TELL beads",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                   (magnet_after_pcr, InputRole.SELECTION)),
                (cleared, spent_beads), changes_molecule=False, source=cleanup_source)
    graph.discard(spent_beads, "Reference workup leaves the TELL beads behind. Residual DNA is unassigned.")
    cleanup_beads = graph.input("post_pcr_ampure", "AMPure XP for the reference library cleanup",
                                MaterialKind.SELECTION, inferred=True, source=cleanup_source)
    clean = graph.product("purified_amplicons", "Cleaned TELL-seq library eluate",
                          MaterialKind.LIBRARY, state=cleared.state, inferred=True)
    cleanup_waste = graph.product("ampure_library_waste", "Unretained cleanup material", MaterialKind.WASTE)
    graph.react("purify_off_bead_library", "INFERRED — recover the library from the AMPure workup",
                StepKind.CLEANUP, ((cleared, InputRole.TEMPLATE),
                                   (cleanup_beads, InputRole.SELECTION)),
                (clean, cleanup_waste), changes_molecule=False, source=cleanup_source)
    graph.discard(cleanup_waste, "Reference cleanup separates DNA outside the recovered eluate.")
    graph.declare_reviewed_scope((magnet_after_pcr.id, "transfer_pcr_supernatant",
                                  cleanup_beads.id, "purify_off_bead_library"), cleanup_source)
    assay = graph.product("qubit_aliquot", "Library aliquot for Qubit dsDNA BR quantification",
                          MaterialKind.QC)
    library = graph.product("library", "Retained quantified library for sequencing-pool contribution",
                            MaterialKind.LIBRARY, state=clean.state)
    graph.react("allocate_qubit", "Allocate a library aliquot for Qubit quantification",
                StepKind.SPLIT, ((clean, InputRole.TEMPLATE),), (assay, library),
                changes_molecule=False)
    acquisition_source = "Chen et al. 2020, TELL-seq library construction and sequencing, PMC7370886 line 180."
    assay_kit = graph.input("qubit_assay", "Qubit dsDNA BR Assay kit",
                            MaterialKind.CONDITION, source=acquisition_source)
    measured = graph.product("measured_library_aliquot", "Assayed aliquot and concentration result",
                             MaterialKind.QC)
    graph.react("measure_library", "Measure the withdrawn library sample by Qubit",
                StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (assay_kit, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=acquisition_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC,
                                 "The publication does not identify a target concentration or pooling rule."))
    graph.declare_reviewed_scope((assay_kit.id, "measure_library"), acquisition_source)
    peers = graph.input("other_human_libraries", "Other independently prepared human libraries",
                        MaterialKind.LIBRARY, source=acquisition_source)
    pool = graph.product("human_novaseq_pool", "Pool of separately quantified human TELL-seq libraries",
                         MaterialKind.LIBRARY, state=library.state)
    graph.react("pool_human_libraries", "Pool the human libraries for NovaSeq",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((peers.id, "pool_human_libraries", pool.id), acquisition_source)
    graph.sequence(pool, SequencingPlan(
        library=pool.state,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        limitation=SEQUENCING_UNAVAILABLE + " The selected acquisition is the pooled human NovaSeq route.",
        read_lengths={"Read 1": 146, "Index 1 (i7)": 18, "Index 2 (i5)": 8, "Read 2": 146},
        read_uses={"Read 1": "include", "Index 1 (i7)": "extract",
                   "Index 2 (i5)": "demultiplex", "Read 2": "include"}))
    graph.declare_reviewed_scope((
        "hmw_dna","bead_adapter","spacer_beads","mua","capture_ligase","capture_transfer",
        "second_adapter","second_transfer","like_ended_candidates","disruption_condition",
        "release","magnetic_wash","wash_beads","pcr_forward",
        "pcr_reverse","pcr_polymerase","library_pcr","allocate_qubit","library"),SOURCE)
    return graph.require_publishable()
