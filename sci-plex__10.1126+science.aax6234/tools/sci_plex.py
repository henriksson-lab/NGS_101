"""sci-Plex nuclear-hashing model.

Source scope (bounded pass 2026-10-17): Srivatsan et al. Science 2020 author
manuscript PMC7289078 main text and figure legends, plus the authors' twelve IDT
hash-oligo order forms.  The Science Supplementary Materials (Materials and
Methods, Tables S1-S8) are gated and were not read, so the version-specific
sci-RNA-seq RT, ligation and PCR oligos are not drawn here.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import nextera as nx
import seqprimers as sp
from pcr import PCRGeometry, PrimerExtension
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from protocol_model import role
from protocol_graph import (DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal,
                            AnnotationSlot)

# Author IDT plate-1 order form, well A1 (sciPlex_0), transcribed 5'->3'.
HASH_HANDLE="GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
HASH_BARCODE="TTCTCGCATG"
if HASH_HANDLE!=nx.READ2_PRIMER:
    raise AssertionError("the order form's 'Nextera Read2' arm must equal nextera.READ2_PRIMER")
HASH_FEATURE=feature("sciplex_hash","sample_index","whitelist",
                     whitelist="author IDT hash oligo plates 1-12 (1,152 rows)")
CELL_FEATURE=feature("sciplex_cell","cell_barcode","combinatorial",group="cell",
                     part="RT well index")
UMI_FEATURE=feature("sciplex_umi","umi","random")


def hash_oligo():
    return [Segment("Nextera Read 2 handle",HASH_HANDLE,"r2"),
            Segment("10-base hash",HASH_BARCODE,"cbc",feature=HASH_FEATURE),
            Segment("B as printed in IDT form","B",placeholder=True),
            Segment("poly(A)32","A"*32)]


def copied_hash_regions():
    """Retain the source barcode identity when drawing the copied hash."""
    return [
        Segment("oligo-dT copy of hash poly(A)", "[oligo-dT · poly(T)]", placeholder=True),
        Segment("complement of printed B", "[B complement]", placeholder=True),
        Segment("hash barcode (reverse complement)", revcomp(HASH_BARCODE), "cbc",
                feature=HASH_FEATURE, inferred=True),
        Segment("Nextera Read 2 handle (reverse complement)", revcomp(HASH_HANDLE), "r2",
                inferred=True),
    ]


def hash_library():
    """Hash-derived molecule: oligo-dT-primed copy of the hash, P5 side left.

    The right-hand arm is the reverse complement of the order-form hash oligo; the
    sci-RNA-seq RT primer, cell-index rounds and both outer PCR arms are role tokens
    because the inspected sci-Plex sources do not print them.
    """
    return Construct([
        Segment("P5-side sci-RNA-seq arm","[P5 · i5 · Read 1 site]",placeholder=True),
        role("RT-primer UMI", molecular_feature=UMI_FEATURE),
        role("RT well barcode", molecular_feature=CELL_FEATURE),
        *copied_hash_regions(),
        Segment("P7-side sci-RNA-seq arm","[i7 · P7]",placeholder=True),
    ],name="hash-derived sci-Plex library molecule")


FINAL_LIBRARY=hash_library()
SEQ_PRIMERS=(sp.NEXTERA["R2"],)
TITLE="sci-Plex — nuclear hashing before combinatorial RNA indexing"
NOTES="01_sci-plex.html"
SOURCE='<a href="https://doi.org/10.1126/science.aax6234">Srivatsan et al., <i>Science</i> 367:45–51 (2020)</a>; hash oligos from the authors\' IDT order forms (github.com/cole-trapnell-lab/sci-plex).'
SUMMARY=("The two-level pilot starts with the recovered fixed nuclei, which already "
         "carry sample-specific polyadenylated hash oligos from lysis. The first "
         "RT primer supplies both the UMI and RT-well barcode. The parser extracts "
         "these from Read 1 FASTQ bases 1–8 and 9–18, keeping the PCR well in the "
         "demultiplexed filename. Total acquired cycles and Read 1 primer placement "
         "remain open. The three-level screen is a separate workflow.")
CAVEAT="The reaction graph follows the two-level pilot and draws the source-supported first-index handoff. Exact study RT primer and index oligos and outer PCR arms remain unassembled. The displayed endpoint represents one hash-derived sequence class."
FINAL_CAPTION="Hash-derived molecule: the right-hand arm is the reverse complement of the order-form hash oligo, so its Nextera Read 2 handle supplies the Read 2 site without tagmentation. Bracketed regions are version-specific sci-RNA-seq parts that are not drawn. Transcript-derived molecules share the left-hand arm but are not drawn."
SEQUENCING_INTRO="The released two-level workflow takes the eight-base UMI and ten-base RT well barcode from Read 1. Read 2 enters the hash-derived molecule from the modeled Nextera handle. The PCR well combination is supplied to the parser in the demultiplexed file name. The physical Read 1 primer and acquired index cycles remain open."
SHOW_READ_CONTENT=False
_HASH_READ_PREFIX = sp.locate(FINAL_LIBRARY, SEQ_PRIMERS[0], n=10).reads
READ_SPECS=(
    sp.read_spec("Read 1",None,"Two-level author parser: UMI at FASTQ bases 1–8 and RT well barcode at bases 9–18. Total acquisition length and primer contact are unassigned.","extract"),
    sp.read_spec("Index 1 (i7)",None,"P7-side sci-RNA-seq arm; acquisition, primer, index content and cycles unassigned","undetermined"),
    sp.read_spec("Index 2 (i5)",None,"P5-side sci-RNA-seq arm; acquisition, primer, index content and cycles unassigned","undetermined"),
    sp.read_spec("Read 2",None,f"The modeled example starts with {_HASH_READ_PREFIX}. The author parser "
                 "takes FASTQ bases 1–10 as the candidate hash and checks for AAAA at "
                 "bases 12–15. Transcript-derived mates carry cDNA.","extract_then_include"),
)


def oligos():
    """Author IDT plate-1 ordering form, well A1 (sciPlex_0)."""
    yield oligo("sciPlex_0 nuclear hash",hash_oligo())


def protocol_graph():
    source=("Srivatsan2020 author manuscript PMC7289078 Results/Fig. 1; GEO GSM4150376; "
            "Cao et al. 2017, DOI10.1126/science.aam8940, two-level indexing workflow")
    graph=ProtocolGraph("sci-Plex",authority=source)
    nuclei=graph.input("nuclei","A representative human or mouse pilot well",
                       MaterialKind.BIOLOGICAL,primary=True)
    hash_in=graph.input("hash_oligo","well-specific polyadenylated ssDNA hash (sciPlex_0 shown)",
                        MaterialKind.OLIGO,state=tuple(hash_oligo()))
    pfa=graph.input("paraformaldehyde","paraformaldehyde fixation",MaterialKind.CONDITION)
    hashed=graph.product("hashed_nuclei","hash-labelled fixed nuclei",MaterialKind.BIOLOGICAL)
    unbound=graph.product("unbound_hash","hash oligo not associated with nuclei",
                          MaterialKind.MOLECULAR)
    graph.react("hash_lysis_fixation",
                "Lyse cells in the presence of the well-specific hash oligo, then fix nuclei",
                StepKind.BINDING,
                ((nuclei,InputRole.TEMPLATE),(hash_in,InputRole.STRUCTURAL),
                 (pfa,InputRole.CONDITION)),(hashed,unbound),
                source="PMC7289078 Results ¶3 (nuclear lysis with 96 well-specific hash oligos, paraformaldehyde fixation) and Fig. 1B legend")
    graph.mark_terminal(Terminal(unbound.id,Disposition.UNRESOLVED,
        "The inspected main text does not describe washing or removal of free hash oligo; "
        "the supplementary Materials and Methods were not read."))
    other_wells=graph.input("other_fixed_wells","Other fixed and hashed nuclei from the pilot wells",
                            MaterialKind.BIOLOGICAL)
    pooled=graph.product("pooled_nuclei","Pooled fixed nuclei for the two-level pilot",
                         MaterialKind.BIOLOGICAL)
    graph.react("pool_fixed_nuclei","Pool the separately labelled and fixed pilot nuclei",
                StepKind.POOL,((hashed,InputRole.TEMPLATE),(other_wells,InputRole.TEMPLATE)),(pooled,))
    conditions=graph.input("pellet_conditions","Pellet recovery before library preparation, GEO GSM4150376",
                            MaterialKind.CONDITION)
    pellet=graph.product("nuclei_pellet","Recovered fixed nucleus pellet",
                         MaterialKind.BIOLOGICAL)
    leftover=graph.product("pool_supernatant","Supernatant separated from the nucleus pellet",
                            MaterialKind.WASTE)
    graph.react("recover_pellet","Recover the pooled nucleus pellet for library preparation",
                StepKind.CLEANUP,((pooled,InputRole.TEMPLATE),(conditions,InputRole.CONDITION)),
                (pellet,leftover))
    graph.discard(leftover,"Separates from the retained nucleus pellet; composition is unassigned.")
    storage_source = "GEO GSM4150376, Sample_extract_protocol_ch1, post-fixation preparation."
    cold_storage = graph.input("pilot_pellet_storage_condition", "Flash-freezing and storage before the library preparation",
                               MaterialKind.CONDITION, source=storage_source)
    frozen_pellet = graph.product("stored_pilot_pellet", "Fixed nucleus pellet held for library preparation",
                                 MaterialKind.BIOLOGICAL, source=storage_source)
    graph.react("hold_pilot_pellet", "Flash-freeze the pooled nucleus pellet before library preparation",
                StepKind.THERMAL_TREATMENT, ((pellet, InputRole.TEMPLATE), (cold_storage, InputRole.CONDITION)),
                (frozen_pellet,), changes_molecule=False, source=storage_source)
    graph.declare_reviewed_scope((cold_storage.id, frozen_pellet.id, "hold_pilot_pellet"), storage_source)
    primer=graph.input("rt_primer","First-index oligo(dT) class from the delegated two-level workflow",
                       MaterialKind.OLIGO)
    rt=graph.input("rt_enzyme","Reverse transcriptase of the two-level workflow",
                   MaterialKind.CATALYST)
    first_index=Scene()
    first_round_barcode = role("RT well barcode", molecular_feature=CELL_FEATURE)
    umi = role("RT-primer UMI", molecular_feature=UMI_FEATURE)
    first_index.strand("transcript cDNA", [umi, first_round_barcode,
        role("poly(dT) primed endogenous transcript cDNA"),
    ], label="Endogenous transcript-derived first copy")
    first_index.strand("hash copy", [umi, first_round_barcode, *copied_hash_regions()],
                       label="INFERRED — hash-derived first-copy class")
    copied=graph.product("first_index_copies","First-indexed transcript and hash copies in the same nuclear preparation",
                         MaterialKind.MOLECULAR,state=first_index)
    graph.react("sci_rna_rt","Copy endogenous poly(A) RNA and the polyadenylated hash with the first-index primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((frozen_pellet,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),
                (copied,),source="Srivatsan Fig. 1; GSM4150376; Cao et al. 2017 two-level Figure 1 and text.")
    sorting=graph.input("second_well_sort","Second-round well redistribution in the named two-level protocol",
                        MaterialKind.CONDITION)
    redistributed=graph.product("second_round_wells","Repooled first-indexed nuclei redistributed into second-round wells",
                                MaterialKind.MOLECULAR,state=copied.state)
    outside_wells=graph.product("not_redistributed","Material outside the transferred second-round wells",
                                MaterialKind.MOLECULAR)
    graph.react("redistribute_after_rt","Repool indexed nuclei and distribute into second-round wells",
                StepKind.PARTITION,((copied,InputRole.TEMPLATE),(sorting,InputRole.CONDITION)),
                (redistributed,outside_wells),source="Cao et al. 2017, overview and Fig. 1A.")
    graph.mark_terminal(Terminal(outside_wells.id,Disposition.UNRESOLVED,
        "The sci-Plex pilot sources do not assign the other material's fate."))
    pilot_predecessor = (
        "Srivatsan et al. pilot Results and Fig. 1B; deposited GSM4150376; "
        "Cao et al. 2017, two-level overview and Fig. 1A."
    )
    second_strand_mix = graph.input("pilot_second_strand_mix", "Second-strand synthesis enzyme supply",
                                    MaterialKind.CATALYST)
    copied_regions = redistributed.state.strands["hash copy"].segs
    paired_hash = Scene.duplex(
        copied_regions, on="hash barcode (reverse complement)",
        unpaired=tuple(region.name + "'" for region in copied_regions if region.is_role_token()),
        label="INFERRED — representative duplex interval from the hash-derived copy",
    )
    duplexes = graph.product("pilot_duplexes", "Endogenous transcript-derived and hash-derived cDNA duplex classes",
                             MaterialKind.MOLECULAR, state=paired_hash, inferred=True)
    graph.react("make_pilot_duplexes", "Synthesize second strands in the redistributed nuclei",
                StepKind.EXTENSION, ((redistributed, InputRole.TEMPLATE),
                                     (second_strand_mix, InputRole.CATALYST)), (duplexes,),
                source=pilot_predecessor)
    tn5 = graph.input("pilot_tn5", "Tn5 for the delegated two-level workflow", MaterialKind.CATALYST)
    tagmentation_adapter = graph.input("pilot_tn5_adapter", "Tn5-loaded adaptor contribution",
                                       MaterialKind.ADAPTER)
    tagged_interval = Scene.duplex(
        [Segment("cDNA insert interval", "X" * 24, placeholder=True, inferred=True)],
        label="INFERRED — representative duplex interval within tagmented cDNA")
    tagged_interval.strand(
        "co-carried hash-derived DNA", duplexes.state.strands["top"].segs,
        label="Representative hash-derived strand; tagmentation on this class is unassigned",
    )
    tagged_interval.note("top", "Local cDNA interval only. Inserted adapter sequences, strand "
                                "ends and occupied PCR contacts are unassigned.")
    tagged = graph.product("pilot_tagged_duplexes", "Tagmented cDNA in the second-round wells",
                           MaterialKind.MOLECULAR, state=tagged_interval, inferred=True)
    graph.react("tagment_pilot_cdna", "Tagment the duplex cDNA within each second-round well",
                StepKind.TAGMENTATION, ((duplexes, InputRole.TEMPLATE), (tn5, InputRole.CATALYST),
                                       (tagmentation_adapter, InputRole.STRUCTURAL)), (tagged,),
                source=pilot_predecessor)
    lysis = graph.input("pilot_lysis_conditions", "Pre-PCR lysis conditions of the delegated route",
                        MaterialKind.CONDITION)
    lysed = graph.product("pilot_cdna_lysate", "Tagmented material released from nuclei",
                          MaterialKind.MOLECULAR, state=tagged.state, inferred=True)
    graph.react("lyse_second_round_nuclei", "Release tagmented cDNA from nuclei",
                StepKind.PERMEABILIZATION, ((tagged, InputRole.TEMPLATE), (lysis, InputRole.CONDITION)),
                (lysed,), source=pilot_predecessor)
    rt_side = graph.input("pilot_pcr_rt_side", "PCR primer targeting the RT-derived handle",
                          MaterialKind.OLIGO)
    transposon_side = graph.input("pilot_pcr_tn5_side", "PCR primer targeting the inserted adapter",
                                  MaterialKind.OLIGO)
    polymerase = graph.input("pilot_pcr_polymerase", "Polymerase for the pilot indexing PCR",
                             MaterialKind.CATALYST)
    hash_precursor = Construct(lysed.state.strands["co-carried hash-derived DNA"].segs,
                               name="Representative carried hash-derived strand")
    indexed_hash = Construct(
        (FINAL_LIBRARY.segments[0], *hash_precursor, FINAL_LIBRARY.segments[-1]),
        name=FINAL_LIBRARY.name,
    )
    indexed_plate = graph.product("indexed_pilot_plate", "Independent second-indexed pilot well libraries",
                                 MaterialKind.MOLECULAR, state=indexed_hash)
    graph.react("sci_rna_indexing", "Amplify and add the second well index",
                StepKind.PCR, ((lysed, InputRole.TEMPLATE), (rt_side, InputRole.STRUCTURAL),
                               (transposon_side, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (indexed_plate,), geometry=PCRGeometry.unavailable(lysed.state,
                    reason="The delegated workflow identifies the two target regions. "
                           "The pilot's primer orders, assignments and occupied contacts remain unresolved."),
                source=pilot_predecessor)
    p7_reference = PrimerExtension(
        hash_precursor,
        Construct([Segment("S7 PCR footprint", nx.S7, inferred=True)],
                  name="Cao two-level preprint P7 3′ arm"),
        len(nx.S7),
        "The original Cao two-level preprint (bioRxiv 104844 v1, Methods, "
        "PCR reactions) prints the S7 arm. The sci-Plex A1 hash order supplies "
        "its complement after copying. This compatibility check leaves the "
        "pilot's P7 stock, native occupancy and RT-side contact open.",
    )
    graph.annotate(DetailView("sci_rna_indexing", "INFERRED — P7 reference contact on the carried hash strand",
                              p7_reference.statement, state=p7_reference.rows()))
    reference_daughter = p7_reference.product("Representative first S7-initiated daughter")
    daughter_view = Scene()
    daughter_view.strand("reference daughter", list(reference_daughter), label=reference_daughter.name)
    graph.annotate(DetailView(
        "sci_rna_indexing", "INFERRED — daughter from the P7 reference contact",
        "This reference copy carries the hash and first-round identifier regions. "
        "The sequence projects only the known S7 primer arm and copied interval.",
        state=daughter_view,
    ))
    graph.declare_reviewed_scope((
        "pilot_second_strand_mix", "make_pilot_duplexes", "pilot_tn5", "pilot_tn5_adapter",
        "tagment_pilot_cdna", "pilot_lysis_conditions", "lyse_second_round_nuclei",
        "pilot_pcr_rt_side", "pilot_pcr_tn5_side", "pilot_pcr_polymerase", "sci_rna_indexing",
    ), pilot_predecessor)
    pooling_source = "sci-Plex pilot Results and Fig. 1B; cited Cao et al. 2017, Fig. 1A"
    indexed_well = graph.product("indexed_pilot_well", "Representative second-indexed pilot well",
                                 MaterialKind.MOLECULAR, state=indexed_plate.state)
    peers = Scene()
    for payload, name in ((role("transcript-derived insert"), "transcript class"),
                          (role("copied sample hash of this pool member", molecular_feature=HASH_FEATURE),
                           "hash class")):
        peers.strand(name, (
            role("unassigned peer-well PCR arm"),
            role("peer molecule UMI", molecular_feature=UMI_FEATURE),
            role("peer RT well barcode", molecular_feature=CELL_FEATURE),
            payload, role("unassigned opposite PCR arm"),
        ), label="Independently indexed peer-well " + name)
    other_wells = graph.product("other_indexed_pilot_wells", "Second-indexed products from other pilot wells",
                               MaterialKind.MOLECULAR, state=peers, source=pooling_source)
    graph.react("collect_indexed_pilot_wells", "Collect indexed pilot-well libraries separately before pooling",
                StepKind.SPLIT, ((indexed_plate, InputRole.TEMPLATE),), (indexed_well, other_wells),
                changes_molecule=False, source=pooling_source)
    library=graph.product("library","Shared pilot sequencing library containing transcript and hash classes",
                          MaterialKind.LIBRARY,state=indexed_well.state)
    graph.react("pool_indexed_pilot", "Pool the indexed pilot-well libraries", StepKind.POOL,
                ((indexed_well, InputRole.TEMPLATE), (other_wells, InputRole.TEMPLATE)),
                (library,), source=pooling_source, changes_molecule=False)
    graph.declare_reviewed_scope(("collect_indexed_pilot_wells", "pool_indexed_pilot"), pooling_source)
    graph.sequence(library,SequencingPlan(
        library=library.state,primers=SEQ_PRIMERS,acquired_roles=("Read 2",),
        read_uses={"Read 2":"extract_then_include"},
        unplaced_reads=(READ_SPECS[0],),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation=("The modeled two-level pilot corresponds to the species-mixing sample GSM4150376. "
                    "The two-level author parser establishes Read 1 FASTQ content without establishing "
                    "its physical primer site or total cycle count. Read 2 has a computed contact on the "
                    "representative hash-derived molecule. Physical index acquisition remains unresolved.")))
    graph.annotate(Highlight("library","Model correction (2026-10-17)",
        "An earlier model drew a TruSeq Read 2 arm after a dA junction. The author hash oligo "
        "instead carries the Nextera Read 2 handle (s7 + mosaic end), so the hash-derived "
        "molecule ends in that handle; a TruSeq Read 2 arm is not supported.",
        slot=AnnotationSlot.SEQUENCING))
    graph.declare_reviewed_scope((
        "nuclei","hash_oligo","paraformaldehyde","hash_lysis_fixation","unbound_hash",
        "other_fixed_wells","pool_fixed_nuclei","pellet_conditions","recover_pellet",
        "rt_primer","rt_enzyme","sci_rna_rt","second_well_sort","redistribute_after_rt","library"),source)
    return graph.require_publishable()
