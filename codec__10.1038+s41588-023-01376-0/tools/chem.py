"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from dataclasses import replace

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from types import SimpleNamespace
from adapter_ligation import AdapterLigationGeometry
from adapter_ligation import reported_adapter_end
from protocol_graph import InputRole
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import StepKind, SequencingPlan, Highlight, AnnotationSlot, Disposition, Terminal
from endprep import repair_and_dA_tail, dA_tailed_scene
from protocol_model import role

# Bae et al. 2023, Supplementary Table 5.  The paper publishes eight matched
# matched index pairs in two groups; the oligos ending in -1 are the representative. The three Ns
# are the per-molecule UMI, not an undisclosed sequence.
UMI5_FEATURE = feature("codec_umi5","umi","random")
UMI7_FEATURE = feature("codec_umi7","umi","random")
SID5_FEATURE = feature("sample_index_sid5","sample_index","whitelist",whitelist="CODEC Supplementary Table5 LD4 sets")
SID7_FEATURE = feature("sample_index_sid7","sample_index","whitelist",whitelist="CODEC Supplementary Table5 LD4 sets")

CODEC_SID5_1 = "CTTGAACGGACTGTCCAC"
CODEC_SID7_1 = "CACCGAGCGTTAGACTAC"
CODEC_ADAP5_1 = il.P5 + CODEC_SID5_1 + "T"
CODEC_ADAP7_1 = il.P7 + CODEC_SID7_1 + "T"
CODEC_LINKER_CORE_5 = "GCTAGACTCTGACGTGTTGATCCTCGAAGC"
CODEC_LINKER_CORE_7 = revcomp(CODEC_LINKER_CORE_5)
CODEC_SPACER_5 = "TTACATAGTTATCC"
CODEC_SPACER_7 = "CAATCTATAAGTT"
CODEC_BRID5_1 = (revcomp(CODEC_SID5_1) + "NNN" + revcomp(il.TRUSEQ_READ1)
                 + CODEC_SPACER_5 + CODEC_LINKER_CORE_5)
CODEC_BRID7_1 = (revcomp(CODEC_SID7_1) + "NNN" + revcomp(il.TRUSEQ_READ2)
                 + CODEC_SPACER_7 + CODEC_LINKER_CORE_7)
# Methods exception (5) names IDT xGen Library Amplification Primer Mix 1077677 without
# printing its strands. The mix amplifies P5/P7-ended libraries; the standard Illumina
# P5/P7 amplification primers are drawn as inferred vendor chemistry (2026-12-20 rule).
XGEN_P5_PRIMER = Construct((Segment("P5 amplification primer", il.P5[:20], "p5", inferred=True),),
                           name="Inferred xGen P5 amplification primer")
XGEN_P7_PRIMER = Construct((Segment("P7 amplification primer", il.P7[:21], "p7", inferred=True),),
                           name="Inferred xGen P7 amplification primer")

def codec_oligos():
    """Copyable representative CODEC adapter set, preserving ordering modifications."""
    return (
        oligo("LD4-adap5-1", [Segment("published ordering sequence",
                                      CODEC_ADAP5_1[:-1] + "*T", placeholder=True)],
              three="-3′"),
        oligo("LD4-adap7-1", [Segment("published ordering sequence",
                                      CODEC_ADAP7_1[:-1] + "*T", placeholder=True)],
              three="-3′"),
        oligo("LD4-brid5-1", [Segment("5-prime bridge", CODEC_BRID5_1)],
              five="5′-/5Phos/-", three="-3′"),
        oligo("LD4-brid7-1", [Segment("7-prime bridge", CODEC_BRID7_1)],
              five="5′-/5Phos/-", three="-3′"),
    )


def codec_adapter_scene() -> Scene:
    """Source Table 5 set-1 bridge pair; the central duplex is checked."""
    sc = Scene()
    sc.strand("bridge5", [Segment("SID5 complement", revcomp(CODEC_SID5_1),feature=SID5_FEATURE),
        Segment("UMI5", "NNN", "umi", feature=UMI5_FEATURE,placeholder=True,length_bp=3),
        Segment("Read 1 site complement", revcomp(il.TRUSEQ_READ1), "r1"),
        Segment("bridge5 spacer", "TTACATAGTTATCC"),
        Segment("central duplex5", CODEC_LINKER_CORE_5)], label="LD4-brid5-1", mod5="P-")
    sc.anneal("bridge7", [Segment("SID7 complement", revcomp(CODEC_SID7_1),feature=SID7_FEATURE),
        Segment("UMI7", "NNN", "umi", feature=UMI7_FEATURE,placeholder=True,length_bp=3),
        Segment("Read 2 site complement", revcomp(il.TRUSEQ_READ2), "r2"),
        Segment("bridge7 spacer", "CAATCTATAAGTT"),
        Segment("central duplex7", CODEC_LINKER_CORE_7)],
        to="bridge5", pair=("central duplex7", "central duplex5"), label="LD4-brid7-1", mod5="P-")
    for key,sid,prefix in (("adap5",CODEC_SID5_1,il.P5),("adap7",CODEC_SID7_1,il.P7)):
        sc.anneal(key,[Segment(key+" flow-cell arm",prefix),Segment(key+" SID",sid,feature=SID5_FEATURE if key=="adap5" else SID7_FEATURE),
            Segment(key+" terminal T","T",note="source terminal phosphorothioate bond")],
            to="bridge"+key[-1],pair=(key+" SID","SID"+key[-1]+" complement"),label="LD4-"+key+"-1",
            unpaired=(key+" flow-cell arm",))
    return sc


def codec_final_library() -> Construct:
    """Primer-addressable linear view of the linked product in Fig. 1b.

    The source establishes the outward read order on both sides of the central bridge:
    primer, 3-nt UMI, 18-nt matched sample index, terminal T, original-strand copy.
    The central bridge is computed, not printed: bridge7 (Read 2 complement, spacer7, core7)
    continues by copying bridge5 across the paired core, giving spacer7 + core7 + the
    reverse complement of spacer5 before the Read 1 site. Fig. 1b does not print the
    extended product as one strand, so these bases are inferred.
    """
    # Preserve bridge7's printed SID7rc–NNN–Read2rc local region. Read2
    # extends toward its 5′ end and therefore reports the source SID7 in sense.
    # Fig. 1b and Extended Data Fig. 1c use Table 5 colors: the top strand
    # starts with purple P5 and orange SID5 and finishes at the teal P7 complement.
    library = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("Outer P5-side ligation arm", CODEC_ADAP5_1[len(il.P5):]),
        Segment("Original top strand region", "X" * 20, placeholder=True),
        Segment("adap7 terminal T complement", revcomp(CODEC_ADAP7_1[-1])),
        Segment("SID7 reverse complement", revcomp(CODEC_SID7_1), "cbc",
                feature=SID7_FEATURE),
        Segment("Read 2 UMI", "N" * 3, "umi",
                feature=UMI7_FEATURE,placeholder=True,length_bp=3),
        Segment("Read 2 primer site reverse complement", revcomp(il.TRUSEQ_READ2), "r2"),
        Segment("bridge7 spacer", CODEC_SPACER_7, inferred=True),
        Segment("central bridge duplex (core7)", CODEC_LINKER_CORE_7, "me", inferred=True),
        Segment("copied bridge5 spacer", revcomp(CODEC_SPACER_5), inferred=True),
        Segment("Read 1 primer site", il.TRUSEQ_READ1, "r1"),
        Segment("Read 1 UMI", "N" * 3, "umi",
                feature=UMI5_FEATURE,placeholder=True,length_bp=3),
        Segment("SID5", CODEC_SID5_1, "cbc",
                feature=SID5_FEATURE),
        Segment("adap5 terminal T", CODEC_ADAP5_1[-1]),
        Segment("Original bottom strand region", "x" * 20, placeholder=True),
        Segment("Outer P7-side ligation arm complement", revcomp(CODEC_ADAP7_1[len(il.P7):])),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="CODEC linked-duplex sequencing library")
    top = library.top()
    start, end = top.index(revcomp(il.TRUSEQ_READ2)), top.index(il.TRUSEQ_READ1) + len(il.TRUSEQ_READ1)
    bridge7_tail = CODEC_BRID7_1[len(CODEC_SID7_1) + 3:]
    bridge5_copy = revcomp(CODEC_BRID5_1[len(CODEC_SID5_1) + 3:-len(CODEC_LINKER_CORE_5)])
    if top[start:end] != bridge7_tail + bridge5_copy:
        raise ValueError("the central bridge must be bridge7 continued by a copy of bridge5")
    for role, sid in (("R1", CODEC_SID5_1), ("R2", CODEC_SID7_1)):
        prefix = "NNN" + sid + "T"
        landing = sp.locate(library, sp.TRUSEQ[role], n=len(prefix))
        if landing is None or landing.reads.upper()[:len(prefix)] != prefix:
            raise ValueError(f"{role} must read the set-1 UMI, matched inline index and terminal T")
    return library


def _p(name: str, base: str, n: int, tag: str | None = None) -> Segment:
    return Segment(name, base * n, tag, placeholder=True)


def codec_linked_duplex(adapted: Scene, reference: Construct) -> Construct:
    """Carry both insert regions into the source-defined linear library reference."""
    top, bottom = (
        next(seg for seg in adapted.strands[strand].segs if seg.name == "original genomic strand")
        for strand in ("P5-linked strand", "P7-linked strand")
    )
    copies = {"Original top strand region": top, "Original bottom strand region": bottom}
    return Construct(tuple(replace(copies[part.name], name=part.name) if part.name in copies else part
                           for part in reference), name=reference.name)



DEFINITION = SimpleNamespace(
    title='CODEC — single-duplex error correction',
    doi='10.1038/s41588-023-01376-0',
    source_label='Bae et al., Nature Genetics (2023)',
    summary='Each mate reads one original strand from a single cluster molecule. The opening DNA comes from a sheared duplex whose ends were repaired and recovered before adapter ligation.',
    sequencing='Standard TruSeq Read 1 and Read 2 primers bind within the two published bridge oligos and read outward through a 3-nt UMI, an 18-nt inline sample index and one original strand copy.',
    caveat=('Supplementary Table 5 prints eight matched index pairs in two groups. The four oligos ending in -1 '
            'illustrate the source-supported arms and contacts; Supplementary Table 1 does not say which '
            'quartet the SPM library used. INFERRED: the central bridge between the Read 2 and Read 1 sites is '
            'computed from the two printed bridge oligos, because Fig. 1b does not print the extended '
            'product as one strand. The xGen '
            'amplification primers are inferred standard Illumina P5/P7 primers; IDT 1077677 is named '
            'without printed strands.'),
)

TITLE = DEFINITION.title
NOTES = "01_codec.html"
SOURCE = f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.source_label}</a>.'
SUMMARY = DEFINITION.summary
CAVEAT = DEFINITION.caveat
FINAL_LIBRARY = codec_final_library()
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"])
FINAL_CAPTION = DEFINITION.sequencing
SEQUENCING_INTRO = DEFINITION.sequencing
READ_LENGTHS = {"Read 1": 260, "Read 2": 260}
SEQUENCING_ENDING = ("Supplementary Table 1, CODEC WGS, assigns 260 bases per mate on "
                     "NovaSeq SP to the native SPM sperm genomic DNA sample with commercial end repair/dA-tailing. "
                     "The same sample’s ddBTP-blocked preparation uses 166 bases per mate.")
oligos = codec_oligos


def adapter_bound_scene():
    """Local sealed insert ends in Fig. 1b, before strand displacement."""
    sc = Scene()
    def joined_arm(sequence, sid, sid_feature, insert_symbol):
        prefix = sequence[:-(len(sid) + 1)]
        return [
            Segment("flow-cell arm", prefix),
            Segment("sample index", sid, feature=sid_feature),
            Segment("adapter terminal T", sequence[-1], note="terminal phosphorothioate bond in the adapter"),
            _p("original genomic strand", insert_symbol, 20),
            Segment("insert 3-prime dA", "A"),
        ]

    p5 = joined_arm(CODEC_ADAP5_1, CODEC_SID5_1, SID5_FEATURE, "X")
    p7 = joined_arm(CODEC_ADAP7_1, CODEC_SID7_1, SID7_FEATURE, "x")
    sc.strand("P5-linked strand", p5, label="LD4-adap5-1 joined to one genomic 5′ end")
    sc.anneal("P7-linked strand", p7, to="P5-linked strand",
              pair=("insert 3-prime dA", "adapter terminal T"),
              label="LD4-adap7-1 joined to the opposite genomic 5′ end")
    for strand in ("P5-linked strand", "P7-linked strand"):
        sc.junction(strand, "adapter terminal T", "original genomic strand", "sealed ligation bond")
        sc.note(strand, "The insert 3′ dA remains available for strand-displacing extension.")
    return sc


def _local_graph(d, final, primers):
    source = f"{d.source_label}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    duplex = graph.input("duplex", "native SPM sperm genomic duplex",
                         MaterialKind.BIOLOGICAL,
                         state=Scene.duplex([role("original genomic strand")],unpaired=("original genomic strand'",)),
                         primary=True)
    methods = source + "; Methods 'DNA samples' and 'CODEC' (PMC10181940 JATS lines 202, 210)"
    covaris = graph.input("covaris", "Covaris ultrasonication to a mean of 150 bp (not cfDNA)",
                          MaterialKind.CONDITION, source=methods)
    sheared = graph.product("sheared", "sheared genomic duplex", MaterialKind.MOLECULAR,
                            state=duplex.state)
    graph.react("shear", "Shear genomic DNA (2.5-20 ng input to CODEC)", StepKind.FRAGMENTATION,
                ((duplex, InputRole.TEMPLATE), (covaris, InputRole.CONDITION)), (sheared,),
                source=methods)
    repair = graph.input("end_repair_enzyme", "NEBNext Ultra II End Prep (E7103L)", MaterialKind.CATALYST,
                         source=methods)
    end_prepped = graph.product("end_prepped", "end-repaired, dA-tailed genomic duplex",
                                MaterialKind.MOLECULAR, state=dA_tailed_scene(repair_and_dA_tail(Construct([role("original genomic strand")])) ))
    graph.react("end_repair", "End-repair and dA-tail the original duplex", StepKind.END_REPAIR,
                ((sheared, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (end_prepped,))
    pre_beads = graph.input("pre_ligation_ampure", "1.8x AMPure XP, elute in 40 µl low TE",
                            MaterialKind.SELECTION, source=methods + " exception (1)")
    repaired = graph.product("repaired", "purified end-prepped duplex", MaterialKind.MOLECULAR,
                             state=end_prepped.state)
    end_prep_waste = graph.product("end_prep_waste", "End Prep reaction components",
                                   MaterialKind.WASTE)
    graph.react("pre_ligation_cleanup", "AMPure cleanup before ligation (CODEC exception 1)",
                StepKind.CLEANUP,
                ((end_prepped, InputRole.TEMPLATE), (pre_beads, InputRole.SELECTION)),
                (repaired, end_prep_waste), source=methods)
    graph.discard(end_prep_waste, "removed in the 1.8x bead supernatant")
    adapter_source = source + "; Methods 'CODEC' and Supplementary Table 5"
    adapter_state = codec_adapter_scene()
    oligo_stocks = []
    for key, strand in adapter_state.strands.items():
        stock_view = Scene()
        stock_view.strand(key, strand.segs, label=strand.label, mod5=strand.mod5, mod3=strand.mod3)
        oligo_stocks.append(graph.input("adapter_" + key, "100 µM " + strand.label,
                                        MaterialKind.OLIGO, state=stock_view, source=adapter_source))
    anneal_conditions = graph.input(
        "adapter_anneal_conditions",
        "5 µM each oligo in low TE and 100 mM NaCl. Heat at 85 °C for 3 min, "
        "cool at 1 °C/min to 20 °C, incubate 12 h at room temperature",
        MaterialKind.CONDITION, source=adapter_source)
    annealed = graph.product("annealed_codec_adapter", "Annealed CODEC quadruplex stock, stored at −20 °C",
                             MaterialKind.ADAPTER, state=adapter_state)
    graph.react("anneal_codec_adapter", "Anneal the four matched CODEC adapter oligos",
                StepKind.HYBRIDIZATION,
                ((oligo_stocks[0], InputRole.TEMPLATE),
                 *((stock, InputRole.STRUCTURAL) for stock in oligo_stocks[1:]),
                 (anneal_conditions, InputRole.CONDITION)),
                (annealed,), source=adapter_source)
    dilution = graph.input("adapter_diluent", "Adapter dilution buffer with Tris–HCl, EDTA and NaCl",
                           MaterialKind.CONDITION, source=adapter_source)
    adapter = graph.product("codec_adapter", "CODEC adapter quadruplex diluted to 500 nM",
                            MaterialKind.ADAPTER, state=annealed.state)
    graph.react("dilute_codec_adapter", "Dilute the annealed adapter stock for ligation",
                StepKind.GENERIC, ((annealed, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                (adapter,), changes_molecule=False, source=adapter_source)
    graph.declare_reviewed_scope(
        (*(stock.id for stock in oligo_stocks), "adapter_anneal_conditions", "anneal_codec_adapter",
         "adapter_diluent", "dilute_codec_adapter"), adapter_source)
    ligase = graph.input("ligase", "NEBNext Ultra II ligation mix (ligation extended to 1 h)", MaterialKind.CATALYST)
    deadenylase = graph.input("deadenylase", "5′-deadenylase added to ligation", MaterialKind.CATALYST,
                             source="Bae et al. 2023 CODEC Methods; NEB M0331S")
    adapted = graph.product("adapted", "CODEC-adapter-bound duplex", MaterialKind.MOLECULAR,
                            state=adapter_bound_scene())
    blank = graph.product("blank_ligation", "Putative blank-ligation byproduct (no insert)", MaterialKind.MOLECULAR,inferred=True)
    double = graph.product("double_ligation", "Putative double-ligation byproduct", MaterialKind.MOLECULAR,inferred=True)
    p5_end_view, = reported_adapter_end(
        "LD4-adap5-1 arm", kind="cohesive", polarity="3-prime",
        terminal_sequence=CODEC_ADAP5_1[-1], body_sequence=CODEC_ADAP5_1[:-1],
        statement="Supplementary Table 5 prints the phosphorothioate-linked terminal T.",
    ).scenes
    p7_end_view, = reported_adapter_end(
        "LD4-adap7-1 arm", kind="cohesive", polarity="3-prime",
        terminal_sequence=CODEC_ADAP7_1[-1], body_sequence=CODEC_ADAP7_1[:-1],
        statement="Supplementary Table 5 prints the phosphorothioate-linked terminal T.",
    ).scenes
    p5_end, = p5_end_view.overhangs
    p7_end, = p7_end_view.overhangs
    top_dA = next(end for end in repaired.state.overhangs if end.strand == "top")
    bottom_dA = next(end for end in repaired.state.overhangs if end.strand == "bottom")
    graph.react("ligate", "Ligate the preassembled CODEC adapter quadruplex",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST), (deadenylase, InputRole.CATALYST)), (adapted, blank, double),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", repaired.state, adapter.state, p5_end_view, p7_end_view,
                    contact_pairs=((p5_end, bottom_dA), (p7_end, top_dA)),
                    statement="Figure 1b shows the two adapter arms on opposite sides "
                              "of the insert. In the orientation of the sealed reference, "
                              "the P5-arm dT contacts the bottom dA and the P7-arm dT "
                              "contacts the top dA. Supplementary Table 5 prints both T ends."))
    graph.mark_terminal(Terminal(blank.id,Disposition.UNRESOLVED,"Extended Data Fig.2b candidate insert-free T/T mismatch mechanism; sequencing/structural filtering does not establish physical discard."))
    graph.mark_terminal(Terminal(double.id,Disposition.UNRESOLVED,"Extended Data Fig.2b candidate double ligation; exact products and physical recovery unassigned, not a source-supported discard."))
    strand_polymerase = graph.input("strand_polymerase", "phi29 DNA polymerase (M0269L), 0.2 mM dNTP, 30 °C 20 min",
                                    MaterialKind.CATALYST, source=methods + " exception (4)")
    retained_final = codec_linked_duplex(adapted.state, final)
    linked_scene = Scene()
    linked_scene.strand("linked duplex", retained_final.segments,
                        label="One strand with both original-strand regions and the central bridge")
    linked = graph.product("linked", "physically linked copies of both original complements",
                           MaterialKind.MOLECULAR, state=linked_scene,
                           chemical_state=retained_final, inferred=True)
    intermolecular = graph.product("intermolecular", "Putative intermolecular-extension byproduct", MaterialKind.MOLECULAR,inferred=True)
    graph.react("link_duplex", "Copy and physically link both complements by strand displacement",
                StepKind.EXTENSION,
                ((adapted, InputRole.TEMPLATE), (strand_polymerase, InputRole.CATALYST)),
                (linked, intermolecular))
    graph.mark_terminal(Terminal(intermolecular.id,Disposition.UNRESOLVED,"Extended Data Fig.2b candidate intermolecular extension; no exact sequence or physical removal assigned."))
    ext_beads = graph.input("extension_ampure", "0.75x AMPure XP", MaterialKind.SELECTION,
                            source=methods + " exception (4)")
    linked_clean = graph.product("linked_clean", "purified linked-duplex products", MaterialKind.MOLECULAR,
                                 state=linked.state, chemical_state=linked.chemical_state)
    ext_waste = graph.product("extension_waste", "extension reaction components and short material",
                              MaterialKind.WASTE)
    graph.react("extension_cleanup", "0.75x AMPure cleanup after strand-displacing extension",
                StepKind.CLEANUP, ((linked, InputRole.TEMPLATE), (ext_beads, InputRole.SELECTION)),
                (linked_clean, ext_waste), source=methods)
    graph.discard(ext_waste, "removed in the 0.75x bead supernatant")
    reviewed = ["duplex", "covaris", "shear", "end_repair_enzyme", "end_repair",
                "pre_ligation_ampure", "pre_ligation_cleanup", "codec_adapter", "ligase",
                "ligate", "strand_polymerase", "link_duplex", "extension_ampure", "extension_cleanup"]
    primer_source = "Bae et al. 2023 CODEC Methods, IDT 1077677"
    primer_mix = graph.input("amplification_primer_mix", "xGen Library Amplification Primer Mix",
                             MaterialKind.MOLECULAR, source=primer_source)
    amplification_primers = graph.product("amplification_primers", "Inferred P5 primer from the xGen mix",
                                           MaterialKind.OLIGO, state=XGEN_P5_PRIMER, inferred=True,
                                           source=primer_source)
    amplification_partner = graph.product("amplification_partner", "Inferred P7 primer from the same xGen mix",
                                           MaterialKind.OLIGO, state=XGEN_P7_PRIMER, inferred=True,
                                           source=primer_source)
    graph.react("amplification_primer_inventory", "Identify the two primer roles in the supplied xGen mix",
                StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),),
                (amplification_primers, amplification_partner), changes_molecule=False,
                source=primer_source)
    pcr_enzyme = graph.input("pcr_enzyme", "KAPA HiFi HotStart ReadyMix (KAPA Library Amplification manual, 2 min extension)", MaterialKind.CATALYST,
                             source="Bae et al. 2023 CODEC Methods; Roche 07958935001")
    amplified = graph.product("amplified", "amplified CODEC library before cleanup",
                              MaterialKind.MOLECULAR, state=linked_clean.chemical_state, inferred=True)
    graph.react("library_pcr", "Amplify the concatenated library with xGen primers", StepKind.PCR,
                ((linked_clean, InputRole.TEMPLATE), (amplification_primers, InputRole.STRUCTURAL),
                 (amplification_partner, InputRole.STRUCTURAL), (pcr_enzyme, InputRole.CATALYST)), (amplified,),
                geometry=StrandPCRGeometry(linked_clean.state, (
                    PCRStrandContact("linked duplex", "amplification_partner", XGEN_P7_PRIMER,
                                     len(XGEN_P7_PRIMER.top())),),
                    "The inferred P7 primer pairs with the P7 complement at the 3′ end of the "
                    "linked strand. The P5 primer then binds the copy of the P5 arm."),
                source=primer_source)
    library = amplified
    post_cleanup_scope = []
    for repeat, recovered_id in ((1, "first_pcr_eluate"), (2, "library")):
        step = f"post_pcr_cleanup_{repeat}"
        post_beads = graph.input(f"post_pcr_ampure_{repeat}", f"0.65× AMPure XP for pass {repeat}",
                                 MaterialKind.SELECTION, source=methods + " exception (6)")
        recovered = graph.product(recovered_id, f"CODEC library recovered after AMPure pass {repeat}",
                                  MaterialKind.LIBRARY, state=library.state)
        pcr_waste = graph.product(f"pcr_waste_{repeat}", "Bead-cleanup supernatant and washes",
                                  MaterialKind.WASTE)
        graph.react(step, f"Recover genomic DNA library by AMPure pass {repeat}",
                    StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (post_beads, InputRole.SELECTION)),
                    (recovered, pcr_waste), changes_molecule=False, source=methods)
        graph.discard(pcr_waste, "Physical bead-cleanup fractions.")
        post_cleanup_scope.extend((post_beads.id, step))
        library = recovered
    graph.annotate(Highlight("post_pcr_cleanup_2", "Cell-free DNA uses a different second cleanup",
        "Methods exception (6) specifies a 0.5×/0.65× double-sided size selection in the second "
        "pass for cfDNA. The depicted input is sheared genomic DNA."))
    qc_source = "Published CODEC Methods, PMC10181940 JATS line 212"
    qc_aliquot = graph.product("library_qc", "Analytical material from the final CODEC library",
                               MaterialKind.QC, state=library.state)
    stock = graph.product("library_stock", "Retained production CODEC library",
                          MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_library_qc", "Reserve analytical material from the final library", StepKind.SPLIT,
                ((library, InputRole.TEMPLATE),), (qc_aliquot, stock),
                changes_molecule=False, source=qc_source)
    qubit = graph.input("qubit", "Qubit dsDNA HS assay", MaterialKind.CONDITION, source=qc_source)
    bioanalyzer = graph.input("bioanalyzer", "Bioanalyzer DNA High Sensitivity chip",
                               MaterialKind.CONDITION, source=qc_source)
    measured = graph.product("measured_library_qc", "Analytical library quantity and size assessment",
                             MaterialKind.QC, state=qc_aliquot.state)
    graph.react("measure_library_qc", "Quantify and assess the analytical library material",
                StepKind.GENERIC, ((qc_aliquot, InputRole.TEMPLATE), (qubit, InputRole.CONDITION),
                                   (bioanalyzer, InputRole.CONDITION)),
                (measured,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate analytical material."))
    acquisition_source = ("Published CODEC Methods, Sequencing and Supplementary Table 1, "
                          "CODEC WGS, SPM commercial ER/AT row")
    novaseq = graph.input("novaseq_6000", "Illumina NovaSeq 6000 SP, 2 × 260 for SPM commercial ER/AT",
                          MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "Retained CODEC library presented for paired-end acquisition",
                           MaterialKind.LIBRARY, state=stock.state)
    graph.react("load_library", "Present the retained library for sequencing", StepKind.GENERIC,
                ((stock, InputRole.TEMPLATE), (novaseq, InputRole.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("allocate_library_qc", qubit.id, bioanalyzer.id, "measure_library_qc"),
                                 qc_source)
    graph.declare_reviewed_scope((novaseq.id, "load_library", loaded.id), acquisition_source)
    graph.sequence(loaded, SequencingPlan(library=loaded.state, primers=tuple(primers),
                    acquired_roles=("Read 1", "Read 2"),
                    read_lengths=READ_LENGTHS,
                    read_uses={"Read 1":"extract_then_include", "Read 2":"extract_then_include"}))
    reviewed.extend(("deadenylase", "amplification_primer_mix", "amplification_primer_inventory", "amplification_primers", "amplification_partner", "pcr_enzyme", "library_pcr", "amplified",
                     *post_cleanup_scope, "library"))
    graph.annotate(Highlight(target="library", title="Representative adapter set and sequencing run",
        explanation=("Supplementary Table 5 prints eight matched index pairs in two groups. The -1 quartet "
                     "represents the primer and read geometry. Extended Data Fig. 1f and "
                     "Supplementary Text describe NNNA/NNNT read-start variants. The three "
                     "positions illustrated apply to the -1 quartet. " + SEQUENCING_ENDING
                     + " Sample indexes are inline in both reads. The concatenated endpoint "
                       "shows the central bridge computed from bridge7 and a copy of bridge5; "
                       "Fig. 1b does not print it as one contiguous strand."),
        slot=AnnotationSlot.AFTER_WORKFLOW))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION, FINAL_LIBRARY, SEQ_PRIMERS)
