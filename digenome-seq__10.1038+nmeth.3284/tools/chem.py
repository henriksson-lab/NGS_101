"""Digenome-seq: source-owned WGS boundary with explicit version limits."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
import illumina as il
from protocol_graph import DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

TITLE = "Digenome-seq — digested-genome whole-genome sequencing"
NOTES = "01_digenome_seq.html"
SOURCE = ('<a href="https://doi.org/10.1038/nmeth.3284">Kim et al., Nature Methods (2015)</a>, '
          'Online Methods, Whole-genome and digenome sequencing.')
SUMMARY = ("The human whole-genome sequencing library uses Covaris fragmentation, "
           "blunt-end polishing, adapter ligation and HiSeq X Ten sequencing.")
CAVEAT = ("INFERRED — the reaction view shows the common Illumina adapter stem. "
          "The 2015 Methods gives corresponding Isaac clipping motifs, and Illumina's "
          "methods collection identifies the TruSeq library family for this paper. "
          "The historical adapter member, exact ligating ends and index architecture remain open.")
WGS_INSERT = Segment("unassigned human genomic insert", "X" * 24, placeholder=True)
FINAL_LIBRARY = Construct([
    role("unassigned left adapter arm"),
    Segment("left shared Illumina adapter stem", revcomp(il.STEM), inferred=True),
    role("unassigned left junction"),
    WGS_INSERT,
    role("unassigned right junction"),
    Segment("right shared Illumina adapter stem", il.STEM, inferred=True),
    role("unassigned right adapter arm"),
], name="Digenome-seq WGS library with inferred stem windows")
SEQ_PRIMERS = ()
FINAL_CAPTION = ("INFERRED adapter stem windows. Complete adapter strands, "
                 "ligation junctions and sample index positions remain open.")
READ_LENGTHS = None
SEQUENCING_INTRO = ("The 2015 Online Methods reports HiSeq X Ten WGS at Macrogen. "
                    "Acquired genomic and index cycles and exact primer landing sites remain open.")
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = "Isaac trimming parameters do not identify the complete physical library."


def oligos():
    return ()


def fragment_populations():
    scene = Scene()
    scene.strand("cas9_shear", [role("representative fragment with a Cas9-created end and a shear-created end")], label="Cas9/shear boundary class")
    scene.strand("shear_shear", [role("independent fragment with random shearing boundaries")], label="random-shear background class")
    return scene


def protocol_graph():
    source = "Kim et al. 2015, Online Methods; Illumina DNA Sequencing Methods Collection, Digenome-seq entry; Illumina document 1000000002694, TruSeq adapters"
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    dna = graph.input("dna", "purified cell-free genomic DNA", MaterialKind.BIOLOGICAL,
                      state=molecule("genomic DNA", (role("genomic DNA"),)), primary=True)
    sgrna = graph.input("sgrna", "study-specific sgRNA; sequence not assigned to one target", MaterialKind.OLIGO)
    cas9 = graph.input("cas9", "Cas9 nuclease for in-vitro cleavage", MaterialKind.CATALYST)
    cut = graph.product("cut", "Cas9-digested whole genomic population", MaterialKind.MOLECULAR,
                        state=molecule("digested genomic DNA", (role("genomic DNA retaining cut and uncut regions"),)))
    graph.react("cleave", "Cleave purified genomic DNA with Cas9–sgRNA", StepKind.DIGESTION,
                ((dna,InputRole.TEMPLATE),(sgrna,InputRole.STRUCTURAL),(cas9,InputRole.CATALYST)), (cut,), source=source)
    cleanup = graph.input("cleanup_condition", "RNase A and DNeasy Tissue repurification (2015 Online Methods)", MaterialKind.CONDITION)
    clean = graph.product("clean", "repurified genomic DNA retaining nuclease boundaries", MaterialKind.MOLECULAR, state=cut.state)
    graph.react("cleanup", "Remove sgRNA and repurify digested DNA", StepKind.EXTRACTION,
                ((cut,InputRole.TEMPLATE),(cleanup,InputRole.CONDITION)), (clean,), source=source)
    shear = graph.input("shear_condition", "Covaris fragmentation of 1 µg DNA (2015 Online Methods)", MaterialKind.CONDITION)
    fragments = graph.product("fragments", "independent Cas9/shear and shear/shear WGS fragments", MaterialKind.MOLECULAR, state=fragment_populations())
    graph.react("shear", "Shear the unenriched genomic DNA population", StepKind.FRAGMENTATION,
                ((clean,InputRole.TEMPLATE),(shear,InputRole.CONDITION)), (fragments,), source=source)
    repair_mix = graph.input("end_repair_mix", "End Repair Mix (2015 Online Methods)",
                             MaterialKind.CATALYST)
    # The source states that polishing makes blunt ends for the WGS library.
    polished = Scene.duplex([WGS_INSERT], label="Blunt polished genomic fragment")
    repaired = graph.product("polished_fragments", "blunt polished human DNA fragments",
                             MaterialKind.MOLECULAR, state=polished)
    graph.react("polish", "Polish the sheared fragments to blunt ends",
                StepKind.END_REPAIR, ((fragments, InputRole.TEMPLATE),
                                      (repair_mix, InputRole.CATALYST)), (repaired,))
    adapters = graph.input("truseq_adapters", "Illumina WGS adapters; historical member unassigned",
                           MaterialKind.ADAPTER)
    ligation = graph.input("adapter_ligase", "WGS adapter ligation reagent; identity unassigned",
                           MaterialKind.CATALYST)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=FINAL_LIBRARY, inferred=True)
    graph.react("prepare_wgs_library", "INFERRED adapter stems — ligate adapters to prepare the WGS library",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (ligation, InputRole.CATALYST)), (library,), source=source,
                geometry=AdapterLigationGeometry.unavailable(
                    "The polished input is blunt. The 2015 article does not specify whether "
                    "there was another end-conditioning reaction before ligation. "
                    "The adapter clipping motifs and the corroborating TruSeq family reference "
                    "support common stem windows, while exact ligating ends remain open.",
                    repaired.state))
    comparison = dA_tailed_scene(
        EndPreparedDuplex(Construct([WGS_INSERT]), five_prime_phosphate=False),
        label="TruSeq DNA PCR-Free reference fragment")
    comparison.anneal("reference adapter end", [Segment("Adapter 3′ dT", "T")],
                      to="top", pair=("Adapter 3′ dT", "top 3-prime dA"),
                      label="Complementary adapter terminal base")
    graph.annotate(DetailView(
        "prepare_wgs_library", "TruSeq DNA PCR-Free vendor reference",
        "Illumina document 1000000039279-00, Adenylate 3′ Ends, describes "
        "adding opposed 3′ dA tails after polishing and a complementary adapter 3′ dT. "
        "The original study is assigned to the TruSeq family. Its exact kit and "
        "the historical ligation-facing ends remain unresolved.", state=comparison))
    graph.sequence(library, SequencingPlan(library=FINAL_LIBRARY, acquisition="unspecified", limitation=SEQUENCING_INTRO+" "+SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(("dna","sgrna","cas9","cleave","cleanup_condition","cleanup","shear_condition","shear",
                                  "end_repair_mix","polish","truseq_adapters","adapter_ligase","prepare_wgs_library","library"), source)
    return graph.require_publishable()
