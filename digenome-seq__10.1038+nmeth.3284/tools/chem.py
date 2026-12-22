"""Digenome-seq: source-owned WGS library with an inferred TruSeq adapter route."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from endprep import EndPreparedDuplex, dA_tailed_scene
import illumina as il
import seqprimers as sp
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

TITLE = "Digenome-seq — digested-genome whole-genome sequencing"
NOTES = "01_digenome_seq.html"
SOURCE = ('<a href="https://doi.org/10.1038/nmeth.3284">Kim et al., Nature Methods (2015)</a>, '
          'Online Methods, Whole-genome and digenome sequencing.')
SUMMARY = ("The human whole-genome sequencing library uses Covaris fragmentation, "
           "blunt-end polishing, adapter ligation and HiSeq X Ten sequencing.")
TRUSEQ_SOURCE = ("Illumina DNA Sequencing Methods Collection, Digenome-seq entry (TruSeq family); "
                 "Kim et al. 2016 Genome Research Methods (TruSeq DNA library prep kit); "
                 "Illumina document 1000000002694 v22, TruSeq Single Indexes; "
                 "Illumina document 1000000039279-00, Adenylate 3′ Ends")
CAVEAT = ("INFERRED — the 2015 Methods report blunt polishing and adapter ligation only. "
          "Illumina's methods collection assigns the paper to the TruSeq library family, and the "
          "authors' 2016 companion names a TruSeq DNA library prep kit. The dA tail, the TruSeq "
          "Y-adapter arms and the 3′ dT junction are therefore drawn from the vendor's TruSeq "
          "documents. The single six-base index is a representative TruSeq LT layout; the "
          "papers do not report the kit member, the index bases or whether a dual-index HT adapter was used.")
WGS_INSERT = Segment("unassigned human genomic insert", "X" * 24, placeholder=True)
SAMPLE_INDEX = feature("digenome_i7", "sample_index", "whitelist",
                       whitelist="Illumina TruSeq single-index adapters; study member not reported")


def truseq_adapter_parts():
    """TruSeq universal (P5/Read 1) and single-index (Read 2/i7/P7) adapter oligos."""
    universal = (
        Segment("P5/Read 1 adapter arm", il.TRUSEQ_P5_FULL[:-13], "r1", inferred=True),
        Segment("universal paired core", il.TRUSEQ_P5_FULL[-13:-1], inferred=True),
        Segment("adapter 3′ dT", il.TRUSEQ_P5_FULL[-1], inferred=True),
    )
    indexed = (
        Segment("indexed paired core", il.CANONICAL_ARM_READ2[:12], inferred=True),
        Segment("Read 2 adapter arm", il.CANONICAL_ARM_READ2[12:], "r2", inferred=True),
        Segment("i7 sample index", "N" * 6, "i7", placeholder=True, inferred=True,
                feature=SAMPLE_INDEX),
        Segment("P7 adapter end", il.P7_RC, "p7", inferred=True),
    )
    return universal, indexed


def truseq_adapter_scene():
    universal, indexed = truseq_adapter_parts()
    adapter = Scene()
    adapter.strand("universal", universal, label="INFERRED TruSeq universal adapter")
    adapter.anneal("indexed", indexed, to="universal",
                   pair=(indexed[0].name, universal[1].name), mod5="p",
                   unpaired=tuple(part.name for part in indexed[1:]),
                   label="INFERRED TruSeq indexed adapter")
    adapter.overhang("universal", universal[-1].name, polarity="3-prime", owner="adapter",
                     text="3′ dT")
    return adapter


def dA_tailed_fragment():
    return dA_tailed_scene(EndPreparedDuplex(Construct([WGS_INSERT]), overhang_inferred=True),
                           label="INFERRED dA-tailed genomic fragment")


def ligated_library():
    """Both strands of the Y-adapter product carry P5 at one end and P7 at the other."""
    universal, indexed = truseq_adapter_parts()
    top_a = Segment("insert 3′ dA", "A", inferred=True)
    bottom_a = Segment("opposite insert 3′ dA", "A", inferred=True)
    opposite, = complement_segments((WGS_INSERT,))
    wings = tuple(part.name for part in indexed[1:])
    joined = Scene()
    joined.strand("ligated top", (*universal, WGS_INSERT, top_a, *indexed),
                  label="INFERRED adapter-ligated strand")
    joined.anneal("ligated bottom", (*universal, opposite, bottom_a, *indexed), to="ligated top",
                  pair=(opposite.name, WGS_INSERT.name), unpaired=(universal[0].name, *wings),
                  label="INFERRED opposite adapter-ligated strand")
    joined.junction("ligated top", universal[-1].name, WGS_INSERT.name, "adapter-to-insert bond")
    joined.junction("ligated top", top_a.name, indexed[0].name, "insert-to-adapter bond")
    return joined


def final_library():
    universal, indexed = truseq_adapter_parts()
    library = Construct([*universal, WGS_INSERT, Segment("insert 3′ dA", "A", inferred=True), *indexed],
                        name="INFERRED Digenome-seq TruSeq whole-genome library")
    errors = sp.verify(library, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS))
    if errors:
        raise ValueError("Digenome-seq TruSeq library: " + "; ".join(errors))
    return library


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
FINAL_LIBRARY = final_library()
FINAL_CAPTION = ("INFERRED — TruSeq single-index library drawn from the vendor adapter orders. "
                 "The papers do not report the index member, its width or any i5 index.")
READ_LENGTHS = None
SEQUENCING_INTRO = ("The 2015 Online Methods reports HiSeq X Ten WGS at Macrogen. "
                    "Neither paper reports read lengths or index cycles.")
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = (
    "The TruSeq Read 1, Index 1 and Read 2 sites are computed on the inferred vendor adapters. "
    "The study does not state which reads or index cycles were acquired on HiSeq X Ten. "
    "A dual-index HT adapter would add an i5 index between P5 and the Read 1 arm without "
    "changing either library terminus."
)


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
    tailing = graph.input("tailing_mix", "TruSeq A-tailing enzyme mix and dATP (inferred kit step)",
                          MaterialKind.CATALYST, inferred=True, source=TRUSEQ_SOURCE)
    tailed = graph.product("tailed_fragments", "INFERRED dA-tailed human DNA fragments",
                           MaterialKind.MOLECULAR, state=dA_tailed_fragment(), inferred=True,
                           source=TRUSEQ_SOURCE)
    graph.react("a_tail", "INFERRED — add opposing 3′ dA overhangs to the polished fragments",
                StepKind.TAILING, ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
                (tailed,), source=TRUSEQ_SOURCE)
    adapter_state = truseq_adapter_scene()
    adapters = graph.input("truseq_adapters", "INFERRED TruSeq single-index Y adapter",
                           MaterialKind.ADAPTER, state=adapter_state, inferred=True,
                           source=TRUSEQ_SOURCE)
    ligation = graph.input("adapter_ligase", "TruSeq ligation mix (inferred kit reagent)",
                           MaterialKind.CATALYST, inferred=True, source=TRUSEQ_SOURCE)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=ligated_library(), inferred=True, source=TRUSEQ_SOURCE)
    graph.react("prepare_wgs_library", "INFERRED — ligate TruSeq Y adapters to both dA-tailed ends",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (ligation, InputRole.CATALYST)), (library,), source=source,
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapter_state,
                    statement="The 2015 Methods report blunt polishing and adapter ligation. "
                              "The TruSeq family assignment supports the vendor dA-tailing step "
                              "and the universal adapter's 3′ dT, which pairs with each fragment "
                              "dA. Neither the 2015 Methods nor the 2016 companion names the "
                              "TruSeq adapter index used; a representative six-base TruSeq LT "
                              "index window is drawn."))
    sequencing_source = "Kim et al. 2015, Online Methods, Whole-genome and digenome sequencing"
    platform = graph.input("hiseq_x_ten", "Macrogen Illumina HiSeq X Ten",
                           MaterialKind.CONDITION, source=sequencing_source)
    submitted = graph.product("submitted_library", "Digenome library submitted for HiSeq X Ten",
                              MaterialKind.LIBRARY, state=library.state, inferred=library.inferred)
    graph.react("submit_library", "Submit the ligated whole-genome library for sequencing", StepKind.GENERIC,
                ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)), (submitted,),
                changes_molecule=False, source=sequencing_source)
    graph.sequence(submitted, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
                                             acquisition="unspecified",
                                             limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(("dna", "sgrna", "cas9", "cleave", "cleanup_condition", "cleanup",
                                  "shear_condition", "shear", "end_repair_mix", "polish",
                                  "prepare_wgs_library"), source)
    graph.declare_reviewed_scope(("tailing_mix", "a_tail", "tailed_fragments", "truseq_adapters",
                                  "adapter_ligase", "library"), TRUSEQ_SOURCE)
    graph.declare_reviewed_scope(("hiseq_x_ten", "submit_library", "submitted_library"), sequencing_source)
    return graph.require_publishable()
