"""Original CITE-seq with 10x 3-prime transcriptome and ADT readout."""
from __future__ import annotations
from dataclasses import replace
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "lib"), str(ROOT / "10x-chromium-single-cell-3-ge-v2" / "tools")]
# Stoeckius et al. Online Methods and the 2017 author protocol p. 6 explicitly
# delegate the post-separation CBMC transcript library to Chromium 3′ v2.
import tenx_v2 as v2
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import dA_tail_only, dA_tailed_scene
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role

TITLE="CITE-seq"
NOTES="01_cite-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/nmeth.4380">Stoeckius et al., <i>Nature Methods</i> (2017)</a>.'
ADT_GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2695379"
RNA_GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2695380"
AUTHOR_SCHEME = "https://citeseq.wordpress.com/wp-content/uploads/2018/02/cite-seq-assay-scheme.pdf"
SUMMARY="Antibodies carry poly(A)-tailed DNA tags containing an antibody identity and an amplification handle. The same oligo-dT bead primer that captures mRNA also copies these antibody-derived tags, transferring the droplet cell barcode and UMI before ADT and transcript libraries are separated by size."
CAVEAT=(
    "The original paper demonstrates both Drop-seq and 10x implementations. This page follows its 10x 3′ v2 CBMC implementation. "
    "Its Online Methods, ‘Antibody-oligo sequences’ and ‘10x – CITE-seq’, identify the v2 CBMC branch; "
    "<a href='https://pmc.ncbi.nlm.nih.gov/articles/PMC5669064/bin/NIHMS891423-supplement-1.pdf'>Supplementary Table 2</a> maps its 13 antibodies to six-base identifiers. "
    "Those identifiers crosswalk to the author <a href='https://static-content.springer.com/esm/art%3A10.1038%2Fnmeth.4380/MediaObjects/41592_2017_BFnmeth4380_MOESM3_ESM.pdf'>protocol's v2_BC1–6 and v2_BC8–14</a>; "
    "v2_BC7 appears only in the protocol list and is not assigned to the 13-antibody panel. "
    "The construct below uses a role placeholder for whichever panel antibody is selected. "
    "CD8a FACS comparison aliquots are a separate version/assay scope. "
    "INFERRED — the ADT library is assembled from the printed v2_BC oligo, PE 1.0 P5 and RPI1 primers. The historical 10x v2 technical note prints the bead’s 22-base Read 1 handle and T30VN anchor. The ADT precursor panel keeps the native anchor register and template-switch outcome open. "
    "The transcript library uses the adapter and primer architecture from the delegated 10x v2 assay scheme. Its insert and sample-index well are unassigned. "
    "The matched CBMC deposits name the two read files for both libraries. Instrument cycle counts and separate index acquisition remain open. The ADT diagram shows a compatible TruSeq Read 1 primer."
)
CELL=feature("cell_barcode","cell_barcode","whitelist",whitelist="10x-chromium-3prime")
UMI=feature("umi","umi","random")
ADT_FEATURE=feature("antibody_barcode","feature_barcode","unknown")
ADT_I7=feature("adt_sample_index","sample_index","fixed",note="Printed RPI1 exemplar; native sample assignment open.")

# Author protocol (MOESM3, version 2017-07-11) p.6-7, text lines 403-442: printed oligos.
BEAD_R1_V2 = "CTACACGACGCTCTTCCGATCT"  # 10x CG000108 Rev A Fig. 4, PN-220104.
V2_CDNA_REVERSE = "AAGCAGTGGTATCAACGCAGAGTACAT"  # CG000108 Fig. 4, Step 2.2.
ADT_HANDLE="CCTTGGCACCCGAGAATTCC"   # TruSeq small-RNA Read-2 handle in every v2_BC oligo
V2_BC1="/5AmMC12/CCTTGGCACCCGAGAATTCCAATCACGBAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"
PE1_P5="AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGAT*C*T"
RPI1="CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA"
_RPI_P7, _RPI_INDEX, RPI_ARM = RPI1[:24], RPI1[24:30], RPI1[30:]
if _RPI_P7 != il.P7 or not RPI_ARM.endswith(ADT_HANDLE+"A"):
    raise ValueError("RPI1 transcription no longer splits into P7, six-base index and handle arm")
if PE1_P5.replace("*","") != il.P5[:-4]+il.TRUSEQ_READ1:
    raise ValueError("PE 1.0 P5 transcription differs from the P5 + TruSeq Read 1 arm")

# Guide-derived library architecture. The study's transcript, index well,
# occupied fragment termini and acquired cycles are not assigned by the guide.
GEX_INDEX = v2.FEATURES["i7 reverse complement"]
GEX = Construct([
    replace(segment, top="N" * len(segment.top)) if segment.feature == GEX_INDEX else segment
    for segment in v2.final_library(insert_nt=24)
], name="CITE-seq 10x v2 transcript library reference")
GEX_P = v2.SEQ_PRIMERS


def oligos():
    return [
        "<b>v2_BC1 antibody oligo</b> — 5′-"+V2_BC1+"-3′",
        "<b>10x v2 ADT P5 PCR primer (Illumina PE 1.0)</b> — 5′-"+PE1_P5+"-3′",
        "<b>ADT RPI1 index primer (TruSeq Small RNA)</b> — 5′-"+RPI1+"-3′",
    ]

def population(label, *groups):
    sc=Scene()
    for index,parts in enumerate(groups):
        sc.strand(f"population {index+1}",parts,label=f"{label}: population {index+1}")
    return sc


def adt_copy_parts():
    return [Segment("10x v2 bead Read 1 partial handle", BEAD_R1_V2, "r1"),
            Segment("cell barcode","N"*16,placeholder=True,length_bp=16,feature=CELL),
            Segment("UMI","N"*10,placeholder=True,length_bp=10,feature=UMI),
            Segment("bead poly(dT) and copied poly(A) boundary","T"*30,placeholder=True,inferred=True,
                    note="CG000108 prints T30VN; the exact anchor placement on ADT poly(A) is unassigned."),
            Segment("complement of ordered B","V",placeholder=True),
            Segment("copied antibody identifier","N"*6,placeholder=True,length_bp=6,feature=ADT_FEATURE),
            Segment("complement of shared A","T"),
            Segment("copied small-RNA handle",revcomp(ADT_HANDLE))]


def adt_precursor():
    """Represent the retained capture-derived strand within the short ADT pool."""
    return Construct([
        *adt_copy_parts(),
        role("possible post-RT 3′ extension; occupancy and sequence unassigned"),
    ], name="retained ADT lineage before dedicated PCR")


RPI_PRIMER = Construct([
    Segment("RPI P7 end", _RPI_P7, "p7"),
    Segment("RPI1 sample index", _RPI_INDEX, "cbc", feature=ADT_I7),
    Segment("RPI annealing arm", RPI_ARM, "r2"),
], name="TruSeq Small RNA RPI1")
P5_PRIMER = Construct([
    Segment("PE1.0 P5 primer", PE1_P5.replace("*", ""), "p5",
            note="Two terminal phosphorothioate bonds"),
], name="PE1.0 P5 primer")


def copy_single_strand(reference):
    strand = Scene()
    strand.strand("selected strand", tuple(reference), label=reference.name)
    return strand


FIRST_ADT_COPY = PrimerExtension(
    adt_precursor(), RPI_PRIMER, len(ADT_HANDLE) + 1,
    "RPI1 pairs to the copied ADT handle and the adjacent fixed base.",
)
INDEXED_DAUGHTER = FIRST_ADT_COPY.product("INFERRED — RPI1-initiated ADT strand")
SECOND_ADT_COPY = PrimerExtension(
    INDEXED_DAUGHTER, P5_PRIMER, len(BEAD_R1_V2),
    "PE1.0 P5 pairs to the complement of the 22-base bead handle on the RPI1 copy.",
)

# Display the read-1 region independently of the rest of the new P5 end.
_second = SECOND_ADT_COPY.product()
_p5_flank = len(il.P5) - 4
ADT = Construct((
    Segment("P5 flank", _second.segments[0].top[:_p5_flank], "p5", inferred=True),
    Segment("TruSeq Read 1", _second.segments[0].top[_p5_flank:], "r1", inferred=True),
    *(replace(part, top=part.top.upper(), inferred=True) for part in _second.segments[1:]),
), name="CITE-seq ADT library (RPI1 exemplar)")
THIRD_ADT_COPY = PrimerExtension(
    ADT, RPI_PRIMER, len(ADT_HANDLE) + 1,
    "Copy the new P5 end into the fully paired reference within the same source PCR program.",
)
ADT_COMPLEMENT = THIRD_ADT_COPY.product("INFERRED — fully copied RPI1-facing ADT strand")
ADT_P=(sp.TRUSEQ["R1"],)
_problems=sp.verify(ADT,ADT_P,required_roles=("Read 1",))
if _problems:
    raise ValueError("; ".join(_problems))
FINAL_LIBRARIES=(
    ("Final transcript library",GEX,GEX_P,"The 10x cell barcode and UMI identify each transcript molecule.","The transcript library follows the delegated 10x v2 workflow. The sample-index identity and study acquisition remain open."),
    ("Final antibody-derived-tag library",ADT,ADT_P,"INFERRED — the same cell barcode and UMI are followed by the copied antibody tag, its small-RNA handle and the RPI index arm.","The compatible TruSeq Read 1 footprint is a reference. The native Read 2 primer and original cycle counts remain open."),)
READ_LENGTHS={
    "Final transcript library":{},
    "Final antibody-derived-tag library":{},
}
READ_USES={
    "Final antibody-derived-tag library":{},
}
SHOW_READ_CONTENT=True
IDENTIFIER_READ = sp.read_spec("Read 1", "unassigned", "Cell barcode and UMI", "extract")
TAG_READ = sp.read_spec("Read 2", "unassigned", "Antibody-derived tag", "extract")
READ_SPECS = {
    "Final transcript library": (
        IDENTIFIER_READ, sp.read_spec("Read 2", "unassigned", "Transcript sequence", "include"),
    ),
    "Final antibody-derived-tag library": (IDENTIFIER_READ, TAG_READ),
}
DATA_READ_ROLES = ("Read 1", "Read 2")
UNKNOWN_INDEX_ROLES = ("Index 1 (i7)", "Index 2 (i5)")
SEQUENCING_UNAVAILABLE = {"Final transcript library": "The study's transcript-library read cycles and acquired index roles remain unassigned."}

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input("cells","cells containing poly(A) RNA",MaterialKind.BIOLOGICAL,state=population("cells",(role("surface proteins"),),(role("poly(A) RNA"),)),primary=True)
    fc_block=g.input("fc_block","TruStain FcX Fc-receptor block (10 min, 4 °C)",MaterialKind.CONDITION)
    antibodies=g.input("antibodies","streptavidin-antibody conjugates carrying S-S-biotinylated poly(A) DNA tags",MaterialKind.SELECTION)
    stained=g.product("stained","cells bearing antibody-derived DNA tags",MaterialKind.MOLECULAR,state=population("CITE-seq stained cells",(role("poly(A) RNA"),),(role("poly(A)-tailed antibody tag"),)))
    unbound=g.product("unbound","unbound antibody tags",MaterialKind.WASTE)
    g.react("stain","Label surface proteins (30 min, 4 °C) and wash 3×",StepKind.BINDING,((cells,InputRole.TEMPLATE),(fc_block,InputRole.CONDITION),(antibodies,InputRole.SELECTION)),(stained,unbound))
    g.discard(unbound,"removed in three staining-buffer washes")
    droplets=g.input("droplets","10x Single Cell 3′ v2 droplet partitioning",MaterialKind.CONDITION)
    occupied=g.product("occupied","occupied GEM products",MaterialKind.MOLECULAR,state=stained.state)
    failed=g.product("failed","empty or unresolved droplet products",MaterialKind.MOLECULAR)
    g.react("partition","Partition stained cells with barcoded beads",StepKind.PARTITION,((stained,InputRole.TEMPLATE),(droplets,InputRole.CONDITION)),(occupied,failed),changes_molecule=False)
    g.mark_terminal(Terminal(failed.id,Disposition.UNRESOLVED,"Cell assignment is computational; unresolved droplets are not a demonstrated physical discard fraction."))
    cdna_primer_source = "10x CG000108 Rev A Fig. 4, Steps 1.5 and 2.2, and CG00052 Rev D."
    bead=g.input("bead_primer","10x v2 cell-barcode/UMI oligo(dT) bead primer",MaterialKind.OLIGO)
    rt=g.input("rt","10x reverse transcription (MMLV-type DNA-dependent polymerase activity)",MaterialKind.CATALYST)
    tso = g.input("v2_rt_primer", "Chromium 3′ v2 RT primer (TSO), PN-310354",
                  MaterialKind.OLIGO, source=cdna_primer_source)
    cdna_view = Scene()
    cdna_view.strand("switched transcript cDNA", (
        Segment("Bead-side handle", BEAD_R1_V2),
        role("cell barcode", molecular_feature=CELL),
        role("UMI", molecular_feature=UMI),
        role("Native oligo(dT) interval and transcript cDNA"),
        Segment("Copied TSO terminal interval", revcomp(V2_CDNA_REVERSE + "GGG"), inferred=True),
    ), label="INFERRED — successfully switched transcript cDNA following v2 Figure 4")
    cdna=g.product("cdna","Cell-barcoded transcript cDNA, represented switched class",
                   MaterialKind.MOLECULAR,state=cdna_view,inferred=True)
    copied=g.product("copied_adt","cell-barcoded, UMI-tagged antibody-tag copies",MaterialKind.MOLECULAR,state=molecule("single-stranded CITE-seq ADT copy",tuple(adt_copy_parts())))
    g.react("reverse_transcribe","The bead primer gives mRNA and antibody-tag copies the same cell barcode",StepKind.REVERSE_TRANSCRIPTION,((occupied,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,copied),source=cdna_primer_source)
    g.declare_reviewed_scope((tso.id,), cdna_primer_source)
    cdna_mix = g.input("cdna_primer_mix", "10x v2 cDNA Primer Mix", MaterialKind.MOLECULAR,
                       source=cdna_primer_source)
    pool = g.product("cdna_primers", "Forward member of the cDNA Primer Mix", MaterialKind.OLIGO,
                     state=Construct([Segment("cDNA forward primer", BEAD_R1_V2)]), source=cdna_primer_source)
    pool_r = g.product("cdna_primers_reverse", "Reverse member of the same cDNA Primer Mix", MaterialKind.OLIGO,
                       state=Construct([Segment("cDNA reverse primer", V2_CDNA_REVERSE)]), source=cdna_primer_source)
    g.react("inventory_cdna_primer_mix", "Identify both oligos in the supplied cDNA Primer Mix",
            StepKind.GENERIC, ((cdna_mix, InputRole.TEMPLATE),), (pool, pool_r),
            changes_molecule=False, source=cdna_primer_source)
    g.declare_reviewed_scope((cdna_mix.id, "inventory_cdna_primer_mix", pool.id, pool_r.id), cdna_primer_source)
    amp_pol=g.input("cdna_polymerase","10x cDNA amplification master mix",MaterialKind.CATALYST)
    transcript = cdna.state.strands["switched transcript cDNA"]
    retained_transcript = (*transcript.segs[:-1], role("amplified distal cDNA end"))
    amplified=g.product("amplified_pool","amplified cDNA with antibody-derived tags",
                        MaterialKind.MOLECULAR,
                        state=population("post-cDNA-PCR CITE-seq products",
                                         retained_transcript, tuple(adt_precursor().segments)))
    preamp_geometry = StrandPCRGeometry(
        cdna.state,
        (PCRStrandContact("switched transcript cDNA", pool_r.id, pool_r.state, len(V2_CDNA_REVERSE)),),
        "The v2 reverse primer pairs with the copied TSO on the switched transcript class. "
        "The forward primer requires the first complementary daughter. The ADT switch-derived "
        "site and occupancy remain unassigned.",
        template_id=cdna.id,
    )
    g.react("amplify_cdna","Shared PCR amplifies cDNA before the library split",StepKind.PCR,
            ((cdna,InputRole.TEMPLATE),(copied,InputRole.TEMPLATE),(pool,InputRole.STRUCTURAL),
             (pool_r,InputRole.STRUCTURAL),(amp_pol,InputRole.CATALYST)),(amplified,),
            geometry=preamp_geometry,source=cdna_primer_source)
    fractionation_source = "Stoeckius et al., published CITE-seq protocol, p. 4, post-amplification SPRI selection"
    spri=g.input("spri_06x","0.6X SPRI beads",MaterialKind.SELECTION,source=fractionation_source)
    rna=g.product("rna_branch","bead-bound cDNA >300 bp",MaterialKind.MOLECULAR,state=molecule("post-PCR transcript fraction", amplified.state.strands["population 1"].segs))
    adt=g.product("adt_branch","supernatant ADTs ~180 bp",MaterialKind.MOLECULAR,state=population("short ADT fraction", amplified.state.strands["population 2"].segs,
                                                   (role("potential partner strands and carryover species"),)))
    g.react("split","Long cDNA stays on beads while ADTs remain in the supernatant",StepKind.SELECTION,
            ((amplified,InputRole.TEMPLATE),(spri,InputRole.SELECTION)),(rna,adt),
            changes_molecule=False,source=fractionation_source)
    cdna_recovery_source = "Published CITE-seq protocol p. 4; 10x CG00052 Rev D §2.3, steps e–m"
    wash = g.input("rna_bead_wash", "Ethanol washes followed by Buffer EB elution",
                   MaterialKind.SELECTION)
    recovered_cdna = g.product("rna_cdna_eluate", "Recovered transcript cDNA for fragmentation",
                               MaterialKind.MOLECULAR, state=rna.state)
    residue = g.product("rna_bead_residue", "Removed washes and residual beads",
                        MaterialKind.WASTE)
    g.react("recover_rna_cdna", "INFERRED v2 workup — wash the cDNA beads and transfer the eluate",
            StepKind.CLEANUP, ((rna,InputRole.TEMPLATE),(wash,InputRole.SELECTION)),
            (recovered_cdna,residue), changes_molecule=False, source=cdna_recovery_source)
    g.discard(residue, "Physical wash and bead fractions after cDNA transfer.")
    g.declare_reviewed_scope((wash.id,"recover_rna_cdna"),cdna_recovery_source)
    adt_clean = adt
    adt_cleanup_scope = []
    for repeat in (1, 2):
        cleanup_id = f"purify_adt_{repeat}"
        clean = g.input(f"spri_2x_{repeat}", f"2× SPRI for ADT cleanup {repeat}",
                        MaterialKind.SELECTION)
        recovered = g.product(f"adt_clean_{repeat}", f"Recovered ADTs after 2× SPRI pass {repeat}",
                              MaterialKind.MOLECULAR, state=adt_clean.state)
        carry = g.product(f"adt_cleanup_excluded_{repeat}", "Excluded supernatant and washes",
                          MaterialKind.WASTE)
        g.react(cleanup_id, f"Recover ADTs by 2× SPRI cleanup {repeat}", StepKind.CLEANUP,
                ((adt_clean, InputRole.TEMPLATE), (clean, InputRole.SELECTION)), (recovered, carry),
                changes_molecule=False)
        g.discard(carry, "Physical SPRI fractions. Primer carryover is reduced across both passes.")
        adt_cleanup_scope.extend((clean.id, cleanup_id, recovered.id, carry.id))
        adt_clean = recovered
    reviewed=["cells","fc_block","antibodies","stain","unbound","droplets","partition","occupied","failed","bead_primer","rt","reverse_transcribe","cdna","copied_adt","cdna_polymerase","amplify_cdna","amplified_pool","spri_06x","split","rna_branch","adt_branch",*adt_cleanup_scope]
    # The defining Methods delegate the complete transcript library preparation;
    # an invented generic terminal PCR cannot stand in for that multi-operation route.
    v2_source = 'CITE-seq Online Methods, 10x single cell run, and 10x CG00052 Rev D §§3.1–3.6, CG000108 Rev A Fig. 4 (v2 library reference)'
    fragmentation=g.input("gex_fragmentation_mix","Chromium v2 fragmentation and end-preparation mixture",
                          MaterialKind.CATALYST, inferred=True, source=v2_source)
    fragments=g.product("gex_fragments","Enzymatically fragmented cDNA before end preparation",
                        MaterialKind.MOLECULAR, inferred=True)
    g.react("gex_fragment","INFERRED — fragment the transcript cDNA enzymatically",StepKind.FRAGMENTATION,
            ((recovered_cdna,InputRole.TEMPLATE),(fragmentation,InputRole.CATALYST)),(fragments,),source=v2_source)
    transcript_insert = Construct([
        *v2.bead_oligo(), Segment("Selected cDNA fragment, bases unknown", "X" * 24, placeholder=True),
    ], name="Representative selected 10x v2 barcode-bearing cDNA fragment")
    prepared_fragment = dA_tail_only(
        transcript_insert, top_five_prime_phosphate=None,
        bottom_five_prime_phosphate=None, inferred=True)
    ended=g.product("gex_prepared_ends","Fragmented cDNA after kit end repair and A-tailing",
                    MaterialKind.MOLECULAR, state=dA_tailed_scene(prepared_fragment), inferred=True)
    g.react("gex_end_prep","INFERRED — repair fragment ends and A-tail in the same kit mixture",StepKind.END_REPAIR,
            ((fragments,InputRole.TEMPLATE),(fragmentation,InputRole.CATALYST)),(ended,),source=v2_source)
    beads=g.input("gex_spri","SPRIselect cleanup stock",MaterialKind.SELECTION, inferred=True, source=v2_source)

    def gex_cleanup(key, label, material, *, output=None):
        retained = g.product(output or key + "_retained", label, MaterialKind.LIBRARY if output else MaterialKind.MOLECULAR,
                             state=material.state, inferred=True)
        removed = g.product(key + "_waste", "Physically excluded workup fractions", MaterialKind.WASTE)
        g.react(key, "INFERRED — " + label, StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (retained, removed), source=v2_source)
        g.discard(removed, "Excluded by the versioned kit reference workup.")
        return retained

    selected = gex_cleanup("gex_fragment_selection", "Select the adapter-ready transcript cDNA size class", ended)
    adapter = g.input("gex_adapter", "Chromium v2 Adaptor Mix PN-220026", MaterialKind.ADAPTER,
                      state=v2.adapter_scene(), inferred=True, source=v2_source)
    enzyme = g.input("gex_ligase", "Chromium v2 DNA ligase", MaterialKind.CATALYST,
                     inferred=True, source=v2_source)
    ligated = g.product("gex_ligated", "Transcript cDNA after adaptor ligation", MaterialKind.MOLECULAR,
                        state=v2.pre_index_library(insert_nt=24), inferred=True, source=v2_source)
    g.react("gex_ligate", "INFERRED — ligate the versioned kit adapter stock", StepKind.LIGATION,
            ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST)),
            (ligated,), source=v2_source, geometry=v2.read2_adapter_end(selected.state, adapter.state))
    purified = gex_cleanup("gex_ligation_cleanup", "Recover adapter-bearing transcript cDNA", ligated)
    forward, reverse = v2.index_primers()
    primer = g.input("gex_si_pcr_primer", "Chromium v2 SI-PCR Primer PN-220111", MaterialKind.OLIGO,
                     state=Construct([Segment(forward.name, forward.sequence)]),
                     inferred=True, source=v2_source)
    index_primer = g.input("gex_index_primer", "Chromium v2 i7 Sample Index plate PN-220103", MaterialKind.OLIGO,
                           state=Construct([
                               Segment("P7", reverse.sequence[:len(il.P7)], "p7"),
                               Segment("Sample index", "N" * 8, "cbc", placeholder=True, feature=GEX_INDEX),
                               Segment("Annealing arm", reverse.sequence[len(il.P7) + 8:]),
                           ]), inferred=True, source=v2_source)
    polymerase = g.input("gex_index_mix", "Chromium v2 Amplification Master Mix", MaterialKind.CATALYST,
                         inferred=True, source=v2_source)
    indexed = g.product("gex_indexed", "Sample-indexed transcript library from the reference workflow",
                        MaterialKind.MOLECULAR, state=GEX, inferred=True)
    g.react("gex_index_pcr", "INFERRED — amplify and index the transcript library", StepKind.PCR,
            ((purified, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (index_primer, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (indexed,), source=v2_source,
            geometry=PCRGeometry.exact(
                purified.state, forward, reverse,
                statement="Both guide-printed primer architectures match the representative v2 ligated precursor. "
                          "The CITE-seq sample-index well is unspecified."),
            relations=(MolecularRelation.PCR_PRODUCT,))
    gex_final = gex_cleanup("gex_index_cleanup", "Recover the selected indexed transcript library", indexed,
                            output="gex_library")
    g.declare_reviewed_scope(("gex_fragmentation_mix", "gex_fragment", "gex_end_prep", "gex_spri",
                              "gex_fragment_selection", "gex_adapter", "gex_ligase", "gex_ligate",
                              "gex_ligation_cleanup", "gex_si_pcr_primer", "gex_index_primer", "gex_index_mix",
                              "gex_index_pcr", "gex_index_cleanup", "gex_library"), v2_source)
    g.sequence(gex_final, SequencingPlan(library=GEX, primers=GEX_P,
               acquired_roles=DATA_READ_ROLES, unassigned_roles=UNKNOWN_INDEX_ROLES,
               read_uses={"Read 1": "extract", "Read 2": "include"},
               limitation="GEO GSM2695380 assigns the two transcript read files. Primers follow the "
                          "10x v2 reference. The study's index well and instrument cycles remain open."))
    primer_source = "Published author protocol MOESM3 version2017-07-11 pp5/8"
    p5=g.input("adt_forward","Illumina PE1.0 P5 (two 3′ phosphorothioates)",
                MaterialKind.OLIGO,state=P5_PRIMER,source=primer_source)
    rpi=g.input("adt_reverse","TruSeq Small RNA RPI1 (representative RPIx member)",
                 MaterialKind.OLIGO,state=RPI_PRIMER,source=primer_source)
    kapa=g.input("adt_polymerase","50µl 2×KAPA HiFi in100µl; 95°C3min,8–12×(95°C20s,60°C30s,72°C20s),72°C5min",MaterialKind.CATALYST)
    selected = g.product("adt_selected_strand", "Capture-derived strand represented within the ADT mixture",
                         MaterialKind.MOLECULAR,state=copy_single_strand(FIRST_ADT_COPY.template),
                         chemical_state=FIRST_ADT_COPY.template,inferred=True)
    g.react("adt_stock_view","INFERRED — track the capture-derived strand in the recovered mixture",
            StepKind.GENERIC,((adt_clean,InputRole.TEMPLATE),),(selected,),changes_molecule=False)
    indexed = g.product("adt_indexed_strand","INFERRED — RPI1 copy with sample index",MaterialKind.MOLECULAR,
                        state=copy_single_strand(INDEXED_DAUGHTER),chemical_state=INDEXED_DAUGHTER,inferred=True)
    g.react("adt_rpi_copy","INFERRED — RPI1 copies the capture-derived strand",StepKind.EXTENSION,
            ((selected,InputRole.TEMPLATE),(rpi,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),
            (indexed,),geometry=FIRST_ADT_COPY)
    extended = g.product("adt_p5_strand","INFERRED — PE1.0 P5 copy",MaterialKind.MOLECULAR,
                         state=copy_single_strand(ADT),chemical_state=ADT,inferred=True)
    g.react("adt_p5_copy","INFERRED — PE1.0 P5 copies the indexed strand",StepKind.EXTENSION,
            ((indexed,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),
            (extended,),geometry=SECOND_ADT_COPY)
    founder = g.product("adt_duplex","INFERRED — fully copied ADT duplex",MaterialKind.MOLECULAR,
                        state=ADT,chemical_state=ADT_COMPLEMENT,inferred=True)
    g.react("adt_duplex_copy","INFERRED — RPI1 copies through the new P5 end",StepKind.EXTENSION,
            ((extended,InputRole.TEMPLATE),(rpi,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),
            (founder,),geometry=THIRD_ADT_COPY)
    adt_raw=g.product("adt_pcr_product","amplified indexed ADT library",MaterialKind.MOLECULAR,
                      state=ADT,chemical_state=ADT_COMPLEMENT,inferred=True)
    g.react("adt_pcr","INFERRED — amplify the founder within the same ADT PCR program",StepKind.PCR,
            ((founder,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),
             (rpi,InputRole.STRUCTURAL),(kapa,InputRole.CATALYST)),(adt_raw,),
            geometry=PCRGeometry.exact(
                ADT_COMPLEMENT,PCRPrimer("RPI1",RPI1,len(ADT_HANDLE)+1),
                PCRPrimer("PE1.0 P5",P5_PRIMER.top(),len(BEAD_R1_V2)),
                statement="Both primer sites are formed on the selected RPI1 example. "
                          "The reported shared cDNA-PCR mixture and actual sample index remain open."),
            relations=(MolecularRelation.PCR_PRODUCT,))
    reviewed.extend(("adt_selected_strand","adt_stock_view","adt_indexed_strand","adt_rpi_copy",
                     "adt_p5_strand","adt_p5_copy","adt_duplex","adt_duplex_copy"))
    final_beads=g.input("adt_final_beads","1.6×SPRI, two80%EtOH washes,20µl water eluate",MaterialKind.SELECTION)
    adt_final=g.product("adt_library","purified ADT sequencing library",MaterialKind.LIBRARY,state=ADT)
    final_waste=g.product("adt_final_waste","1.6×SPRI supernatant and ethanol washes",MaterialKind.WASTE)
    g.react("adt_final_cleanup","Purify the ADT PCR with1.6×SPRI",StepKind.CLEANUP,
            ((adt_raw,InputRole.TEMPLATE),(final_beads,InputRole.SELECTION)),(adt_final,final_waste),changes_molecule=False)
    g.discard(final_waste,"Author protocol p5 physically removes supernatant and ethanol washes")
    adt_qc_source = "Stoeckius et al., published CITE-seq protocol MOESM3, ADT library finishing, p. 6"
    sizing = g.product("adt_sizing_aliquot", "ADT library aliquot for sizing", MaterialKind.QC,
                       state=adt_final.state)
    quantification = g.product("adt_quant_aliquot", "ADT library aliquot for quantification", MaterialKind.QC,
                               state=adt_final.state)
    retained_adt = g.product("adt_sequencing_stock", "ADT library retained for sequencing",
                             MaterialKind.LIBRARY,state=adt_final.state)
    g.react("allocate_adt_qc", "Reserve ADT library aliquots for sizing and quantification",
            StepKind.SPLIT, ((adt_final,InputRole.TEMPLATE),), (sizing,quantification,retained_adt),
            changes_molecule=False,source=adt_qc_source)
    for name, aliquot, assay in (("size",sizing,"Bioanalyzer sizing"),
                                 ("concentration",quantification,"Qubit or qPCR quantification")):
        analytical = g.input("adt_" + name + "_assay", assay, MaterialKind.CONDITION,source=adt_qc_source)
        result = g.product("adt_" + name + "_result", assay + " result",MaterialKind.QC)
        g.react("measure_adt_" + name, assay, StepKind.GENERIC,
                ((aliquot,InputRole.TEMPLATE),(analytical,InputRole.CONDITION)), (result,),
                changes_molecule=False,source=adt_qc_source)
        g.mark_terminal(Terminal(result.id,Disposition.QC,"Independent analytical result."))
        g.declare_reviewed_scope((analytical.id,"measure_adt_" + name),adt_qc_source)
    g.declare_reviewed_scope(("allocate_adt_qc",retained_adt.id),adt_qc_source)
    g.sequence(retained_adt, SequencingPlan(library=ADT, primers=ADT_P,
               acquired_roles=DATA_READ_ROLES, unplaced_reads=(TAG_READ,),
               unassigned_roles=UNKNOWN_INDEX_ROLES, read_uses={"Read 1": "extract"},
               limitation="GEO GSM2695379 assigns the two ADT read files. The shown Read 1 site is "
                          "compatible with the inferred library. The native Read 2 primer and "
                          "instrument cycles remain open."))
    reviewed.extend(("adt_forward","adt_reverse","adt_polymerase","adt_pcr","adt_pcr_product","adt_final_beads","adt_final_cleanup","adt_library","adt_final_waste"))
    g.declare_reviewed_scope(reviewed,SOURCE)
    return g.require_publishable()
