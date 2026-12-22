"""Source-owned protocol definition and reaction graph.

Authority: Abascal et al., Nature 593, 405-410 (2021), doi:10.1038/s41586-021-03477-4.
Uses the published Methods for qPCR, the cited Protocol Exchange v1 for the
production UDI primer families, and the accepted manuscript and published
Supplementary Information for the previously reviewed reaction details.
"""
from __future__ import annotations

from types import SimpleNamespace
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
import illumina as il
from nanoseq_chem import (oligo_scene, a_tailed_fragment, ddbtp_blocked_nick, duplex_adapter_end,
                          hpych4v_fragment, umi, R1_FORK, R1_STEM, R2_STEM, R2_FORK,
                          NANOQPCR1, NANOQPCR2, NANOQPCR2_PROTOCOL)
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from pcr import PCRGeometry
from chemdraw import complement_segments
from protocol_model import molecule, role

AM = "Abascal et al. 2021 author manuscript"
SI = "Abascal et al. 2021 published Supplementary Information"
VOR = "Abascal et al. 2021 version of record, DNA quantification, dilution and PCR amplification"
PE = "Lensing et al. 2021 Protocol Exchange v1, doi:10.21203/rs.3.pex-1298/v1, Reagents"
I5 = feature("nanoseq_udi_left", "sample_index", "unknown")
I7 = feature("nanoseq_udi_right", "sample_index", "unknown")
SOURCE_OLIGO_EXCEPTIONS = {
    "nanoqpcr2": "The accessible version-of-record PDF prints the longer NanoPCR2. "
                 "The local source cache has the shorter accepted manuscript sequence. "
                 "The published transcription is checked by the local protocol suite.",
}

TITLE="NanoSeq — nanorate duplex sequencing"
SOURCE='Abascal et al., <a href="https://doi.org/10.1038/s41586-021-03477-4">Nature (2021)</a>; published Methods, accepted manuscript and published SI Notes 2/4; <a href="https://doi.org/10.21203/rs.3.pex-1298/v1">Protocol Exchange v1</a>.'
SUMMARY = ("The view starts with 3′ dA-tailed genomic fragments. Earlier HpyCH4V cleavage "
           "provides the genomic CA at the start of the selected read, and Klenow tailing "
           "provides the ligation end. Duplex-adapter ligation adds the random three-base "
           "barcode used for consensus analysis.")
CAVEAT="Selected HpyCH4V plus ddBTP route, without the optional diversity spacer. IDT does not print the xGen 1080799 adapter strands; the TruSeq-type Read 1 and Read 2 arms are inferred from the published NanoPCR primers, the cited UDI primer arms and reads that start with the barcode. UDI index widths remain unassigned. The expected product shows primer-derived ends from the cited dried UDI families. Proposed nick-termination chemistry remains a candidate mechanism (SI Note4)."
SEQUENCING="The instrument acquires 150 bases per mate on HiSeq 2500, HiSeq X or NovaSeq. Barcode extraction and adapter clipping happen after acquisition. Source read starts NNNTCA or NNNXTCA: 3 random barcode bases, optional spacer, adapter T and HpyCH4V CA. The no-spacer representative is drawn; index acquisition and cycles remain unassigned."
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
READ_SPECS = (
    sp.read_spec("Read 1", READ_LENGTHS["Read 1"],
                 "NNN barcode, adapter T, HpyCH4V CA then genomic sequence; optional spacer in the alternative route",
                 "extract_then_include"),
    sp.read_spec("Read 2", READ_LENGTHS["Read 2"],
                 "Opposite NNN barcode, adapter T, HpyCH4V CA then genomic sequence; optional spacer in the alternative route",
                 "extract_then_include"),
)


def core_parts():
 return (umi("random barcode A","nanoseq_umi_a"),Segment("adapter T","T"),Segment("HpyCH4V 5′ end","CA"),role("genomic insert; variable length"),Segment("HpyCH4V 3′ end","TG"),Segment("dA tail","A"),Segment("random barcode B complement","nnn","umi",placeholder=True,length_bp=3,feature=feature("nanoseq_umi_b","umi","random")))


def adapted_precursor():
    """Each ligated strand carries the Read 1 arm 5′ and the Read 2-complement arm 3′."""
    core = core_parts()
    bottom_core = complement_segments(core)
    scene = Scene()
    scene.strand("top", (R1_FORK, R1_STEM, *core, R2_STEM, R2_FORK),
                 label="INFERRED — ligated strand with TruSeq-type adapter arms")
    scene.anneal("bottom", (R1_FORK, R1_STEM, *bottom_core, R2_STEM, R2_FORK), to="top",
                 pair=(bottom_core[3].name, core[3].name),
                 unpaired=(R1_FORK.name, R2_FORK.name, bottom_core[3].name),
                 label="INFERRED — complementary ligated strand")
    scene.note("top", "Adapter stems pair; the Read 1 and Read 2 forks stay single-stranded.")
    return scene


QPCR_AMPLICON = Construct((
    Segment("NanoPCR1", NANOQPCR1.top(), "r1"),
    Segment("Read 1 arm beyond NanoPCR1", il.TRUSEQ_READ1[len(NANOQPCR1.top()):], "r1", inferred=True),
    *core_parts(),
    Segment("Read 2 arm complement inside NanoPCR2", revcomp(il.TRUSEQ_READ2)[:-len(NANOQPCR2.top())], "r2", inferred=True),
    Segment("NanoPCR2 complement", revcomp(NANOQPCR2.top()), "r2"),
), name="INFERRED — NanoPCR1/NanoPCR2 qPCR amplicon")
assert il.TRUSEQ_READ1.startswith(NANOQPCR1.top()) and il.TRUSEQ_READ2.startswith(NANOQPCR2.top())


def udi_parts(platform, arm, index_feature):
    return [Segment("flow-cell arm", platform),
            role("UDI member and width unassigned", molecular_feature=index_feature),
            Segment("constant PCR arm", arm, note="terminal phosphorothioate bond in source reagent")]


UDI_I5 = Construct(udi_parts(il.P5, il.TRUSEQ_READ1, I5), name="Protocol Exchange i5 family")
UDI_I7 = Construct(udi_parts(il.P7, il.TRUSEQ_READ2, I7), name="Protocol Exchange i7 family")


def nanoseq_oligos():
    """Distinguish the published analytical primers from the production families."""
    return (
        oligo("NanoPCR1 (published Methods; HPLC)", list(NANOQPCR1)),
        oligo("NanoPCR2 (published Methods; HPLC)", list(NANOQPCR2)),
        oligo("Production i5 (Protocol Exchange v1; terminal phosphorothioate)", list(UDI_I5)),
        oligo("Production i7 (Protocol Exchange v1; terminal phosphorothioate)", list(UDI_I7)),
    )


def final_library():
    return Construct([
        Segment("i5-derived P5", il.P5, inferred=True),
        role("unassigned i5", molecular_feature=I5),
        Segment("i5-derived constant arm", il.TRUSEQ_READ1, inferred=True),
        *core_parts(),
        Segment("i7-derived constant arm complement", revcomp(il.TRUSEQ_READ2), inferred=True),
        role("unassigned i7", molecular_feature=I7),
        Segment("i7-derived P7 complement", il.P7_RC, inferred=True),
    ], name="NanoSeq HpyCH4V final target library"), ()


FINAL,PRIMERS=final_library()


def _cleanup(graph, ident, label, template, beads, state, kind=MaterialKind.MOLECULAR):
    kept = graph.product(ident, label, kind, state=state)
    waste = graph.product(ident + "_supernatant", label + ": bead supernatant/washes",
                          MaterialKind.WASTE)
    graph.react(ident + "_cleanup", "AMPure XP recovery: " + label, StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, waste))
    graph.discard(waste, "unbound reaction components removed with the bead supernatant")
    return kept


def protocol_graph():
    source=SOURCE
    graph=ProtocolGraph(TITLE,authority=source)
    dna = graph.input("dna", "10 ng genomic DNA or LCM lysate in 20 µl", MaterialKind.BIOLOGICAL,
                      state=molecule("genomic DNA", (role("genomic DNA"),)), primary=True,
                      source=AM + " Methods, NanoSeq library preparation")
    beads = graph.input("ampure", "AMPure XP beads (50:50 water mix; later 2.5x, 1x, 2x 0.7x)",
                        MaterialKind.SELECTION)
    bound = _cleanup(graph, "bead_bound", "bead-bound input DNA (eluted, beads retained)",
                     dna, beads, None)
    hpy = graph.input("hpych4v", "HpyCH4V (5 U/µl, 0.5 µl) in CutSmart, 37 °C 15 min",
                      MaterialKind.CATALYST, source=AM + " Methods; " + SI + " Note 2")
    fragments = graph.product("fragments", "blunt HpyCH4V fragments (5'-CA…TG-3')",
                              MaterialKind.MOLECULAR, state=hpych4v_fragment())
    graph.react("digest", "On-bead HpyCH4V fragmentation", StepKind.DIGESTION,
                ((bound, InputRole.TEMPLATE), (hpy, InputRole.CATALYST)), (fragments,))
    frag_clean = _cleanup(graph, "fragments_clean", "2.5x AMPure-purified fragments",
                          fragments, beads, fragments.state)
    klenow = graph.input("klenow", "Klenow fragment (3'→5' exo-) in NEBuffer 4",
                         MaterialKind.CATALYST)
    nts = graph.input("datp_ddbtp", "1 mM equimolar dATP/ddBTPs (ddCTP, ddGTP, ddTTP)",
                      MaterialKind.CONDITION, source=AM + " Methods; " + SI + " Note 4")
    tailed = graph.product("a_tailed", "3'-dA-tailed HpyCH4V fragments", MaterialKind.MOLECULAR,
                           state=a_tailed_fragment())
    blocked = graph.product("ddbtp_blocked", "candidate: nick-extended strand ending in a ddBTP",
                            MaterialKind.MOLECULAR, state=ddbtp_blocked_nick(),
                            source=SI + " Note 4 (proposed mechanism)",inferred=True)
    graph.react("a_tail", "A-tail with dATP/ddBTPs; INFERRED nick-termination candidate (37 °C 30 min)", StepKind.TAILING,
                ((frag_clean, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                 (nts, InputRole.CONDITION)), (tailed, blocked))
    adapters = graph.input("duplex_adapters", "xGen Duplex Seq Adapters (IDT 1080799), 15 µM",
                           MaterialKind.ADAPTER, state=duplex_adapter_end(),
                           source=AM + " Methods (adapter strands not printed)")
    ligase = graph.input("ligase", "T4 DNA ligase (400 U/µl) + ATP, NEBuffer 4",
                         MaterialKind.CATALYST)
    ligation_view = adapted_precursor()
    adapted = graph.product("adapted", "adapter-ligated duplex-barcoded fragments",
                            MaterialKind.MOLECULAR,
                            state=(*ligation_view.rows(), *blocked.state.rows()))
    graph.react("ligate", "Ligate duplex adapters (20 °C 20 min)", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (blocked, InputRole.TEMPLATE),
                 (adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", tailed.state, adapters.state,
                    statement="3' dA-tailed fragment ends meet the adapter 3' T overhang that "
                              "follows the 3-nt random barcode (AM read-processing Methods: "
                              "'T is the adapter overhang'); remaining adapter strands unprinted."))
    ligated = _cleanup(graph, "ligated_clean", "1x AMPure-purified ligation product",
                       adapted, beads, adapted.state)
    kapa_source = "Roche KAPA Library Quantification Kit KR0405 v8.17 (January 2017), pp. 1–2, KK4835."
    qpcr_mix = graph.input("kapa_qpcr", "KK4835 SYBR FAST ABI Prism qPCR Master Mix",
                           MaterialKind.MOLECULAR, source=kapa_source)
    premix = graph.input("kapa_primer_premix", "KK4835 library quantification primer premix",
                         MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = graph.product("kapa_p5", "Supplied KAPA Primer 1", MaterialKind.OLIGO,
                       state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = graph.product("kapa_p7", "Supplied KAPA Primer 2", MaterialKind.OLIGO,
                       state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    graph.react("inventory_kapa_primers", "Identify the two supplied KAPA primer components",
                StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
                changes_molecule=False, source=kapa_source)
    standards = graph.input("kapa_standards", "KK4835 reference DNA standards in independent wells",
                            MaterialKind.MOLECULAR, source=kapa_source)
    curve = graph.product("kapa_calibration_curve", "Concentration calibration curve",
                          MaterialKind.CONDITION)
    measured_standards = graph.product("kapa_standards_qc", "Analyzed standard wells", MaterialKind.QC)
    qpcr1 = graph.input("nanoqpcr1", "Published NanoPCR1 (HPLC), added to the KAPA mix", MaterialKind.OLIGO,
                        state=oligo_scene(NANOQPCR1),
                        source=VOR)
    qpcr2 = graph.input("nanoqpcr2", "Published NanoPCR2 (HPLC), added to the KAPA mix", MaterialKind.OLIGO,
                        state=oligo_scene(NANOQPCR2),
                        source=VOR)
    assay_mix = graph.product("supplemented_qpcr_mix", "KAPA master mix with both supplied and NanoPCR oligos",
                              MaterialKind.MOLECULAR)
    graph.react("prepare_qpcr_mix", "Supplement one master mix for sample and standard wells",
                StepKind.GENERIC, ((qpcr_mix, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                                   (p7, InputRole.STRUCTURAL), (qpcr1, InputRole.STRUCTURAL),
                                   (qpcr2, InputRole.STRUCTURAL)), (assay_mix,),
                changes_molecule=False, source=VOR)
    sample_mix = graph.product("sample_qpcr_mix", "Master mix allocated to the sample assay",
                               MaterialKind.MOLECULAR)
    standard_mix = graph.product("standard_qpcr_mix", "Master mix allocated to standard wells",
                                 MaterialKind.MOLECULAR)
    graph.react("allocate_qpcr_mix", "Allocate the prepared mix to sample and standard wells",
                StepKind.SPLIT, ((assay_mix, InputRole.TEMPLATE),), (sample_mix, standard_mix),
                changes_molecule=False, source=VOR)
    graph.react("calibrate_kapa", "Calibrate separately with the supplied DNA standards",
                StepKind.GENERIC, ((standards, InputRole.TEMPLATE), (standard_mix, InputRole.STRUCTURAL)),
                (measured_standards, curve), changes_molecule=False, source=VOR)
    graph.mark_terminal(Terminal(measured_standards.id, Disposition.QC, "Independent reference wells."))
    graph.declare_reviewed_scope((premix.id, standards.id, "inventory_kapa_primers"), kapa_source)
    graph.declare_reviewed_scope(("prepare_qpcr_mix", "allocate_qpcr_mix", "calibrate_kapa"), VOR)
    sample_primers = tuple(
        graph.product(primer.id + "_sample", primer.label, MaterialKind.OLIGO, state=primer.state)
        for primer in (qpcr1, qpcr2, p5, p7)
    )
    sample_enzyme = graph.product("sample_qpcr_enzyme", "Polymerase activity in the allocated master mix",
                                  MaterialKind.CATALYST)
    graph.react("identify_sample_qpcr_components", "Identify components of the sample-well allocation",
                StepKind.GENERIC, ((sample_mix, InputRole.TEMPLATE),), (*sample_primers, sample_enzyme),
                changes_molecule=False, source=VOR)
    graph.declare_reviewed_scope(("identify_sample_qpcr_components",), VOR)
    dilution_500=graph.input("qpcr_dilution","1:500 aliquot dilution; 2µl sample in10µl qPCR",MaterialKind.CONDITION)
    aliquot=graph.product("qpcr_aliquot","diluted qPCR aliquot",MaterialKind.MOLECULAR,state=ligated.state)
    quantified=graph.product("quantified","retained main library stock; concentration inferred from aliquot",MaterialKind.MOLECULAR,state=ligated.state)
    graph.react("sample_qpcr","Sample and dilute aliquot; retain main stock",StepKind.SAMPLING,((ligated,InputRole.TEMPLATE),(dilution_500,InputRole.CONDITION)),(aliquot,quantified),changes_molecule=False)
    readout = graph.product("qpcr_readout", "qPCR concentration (fmol/µl, 1:500 dilution)",
                            MaterialKind.CONDITION)
    qpcr_products=graph.product("qpcr_products","quantification PCR amplicons in assay aliquot",MaterialKind.MOLECULAR,
                                state=Scene.duplex(list(QPCR_AMPLICON), on=QPCR_AMPLICON.segments[0].name,
                                                   label=QPCR_AMPLICON.name,
                                                   unpaired=tuple(p.name + "'" for p in QPCR_AMPLICON if p.is_role_token())),
                                inferred=True)
    graph.react("qpcr", "qPCR-quantify a 1:500 aliquot", StepKind.PCR,
                ((aliquot, InputRole.TEMPLATE),
                 *((primer, InputRole.STRUCTURAL) for primer in sample_primers),
                 (sample_enzyme, InputRole.CATALYST)),
                (qpcr_products,),
                geometry=PCRGeometry.unavailable(
                    aliquot.state, reason="Only the diluted analytical aliquot enters this reaction. "
                                          "Its measured concentration sets the bottleneck for the retained "
                                          "ligated stock. NanoPCR2 can prime on the inferred Read 2-complement "
                                          "arm of each ligated strand; NanoPCR1 primes on the copied Read 1 "
                                          "arm. The KAPA P5/P7 primers have no site before UDI PCR."))
    graph.annotate(SourceDiscrepancy(
        "nanoqpcr2", "NanoPCR2 sequence differs across sources",
        (SourceClaim(VOR, NANOQPCR2.top()),
         SourceClaim("Accepted manuscript Methods and the cited Protocol Exchange v1 Reagents",
                     NANOQPCR2_PROTOCOL)),
        "The qPCR reagent uses the version-of-record sequence.",
        "The final published Methods control the represented NanoSeq preparation.",
        "The historical stock used in the experiments and the native xGen site remain unverified."))
    measured = graph.product("assayed_qpcr_sample", "Analytical qPCR products after measurement",
                             MaterialKind.QC, state=qpcr_products.state)
    graph.react("read_qpcr", "Estimate library concentration against the independent standards",
                StepKind.GENERIC, ((qpcr_products, InputRole.TEMPLATE),
                                   (curve, InputRole.CONDITION)),
                (measured, readout), changes_molecule=False, source=VOR)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Outside the production library."))
    graph.declare_reviewed_scope(("read_qpcr",), VOR)
    diluted = graph.product("diluted", "library diluted to ~0.3 fmol in 25 µl (bottleneck)",
                            MaterialKind.MOLECULAR, state=ligated.state)
    target = graph.input("dilution_target", "volume from qPCR fmol/µl and r_opt ≈ 5.1 read pairs "
                         "per fragment (typically 0.3 fmol for a 15x run)", MaterialKind.CONDITION,
                         source=AM + " Methods, library dilution and sequencing efficiency")
    remainder = graph.product("undiluted_remainder", "ligated library not taken into the dilution",
                              MaterialKind.MOLECULAR, state=ligated.state)
    graph.react("bottleneck", "Dilute to the target fmol (typically 0.3 fmol)",
                StepKind.SAMPLING, ((quantified, InputRole.TEMPLATE), (target, InputRole.CONDITION),
                                    (readout, InputRole.CONDITION)),
                (diluted, remainder), changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Library not taken into the diluted PCR input; its storage or "
                                 "reuse (e.g. undiluted matched-normal libraries) is not assigned "
                                 "per sample."))
    production_source = AM + " Methods, DNA quantification, dilution and PCR amplification"
    udi_well = graph.input("dried_udi_well", "Dried paired UDI PCR primers from one selected well",
                           MaterialKind.MOLECULAR, source=production_source)
    fwd = graph.product("udi_forward", UDI_I5.name, MaterialKind.OLIGO, state=UDI_I5, source=PE)
    rev = graph.product("udi_reverse", UDI_I7.name, MaterialKind.OLIGO, state=UDI_I7, source=PE)
    graph.react("identify_udi_well", "Identify the two dried primer contributions from one UDI well",
                StepKind.GENERIC, ((udi_well, InputRole.TEMPLATE),), (fwd, rev),
                changes_molecule=False, source=production_source)
    q5 = graph.input("q5", "25 µL NEBNext Ultra II Q5 Master Mix",
                     MaterialKind.CATALYST, source=production_source)
    programme = graph.input("production_pcr_programme", "98/65 °C cycling, 14 cycles at the modeled 0.3 fmol input",
                             MaterialKind.CONDITION, source=production_source)
    graph.declare_reviewed_scope((udi_well.id, "identify_udi_well", programme.id), production_source)
    retained_core = ligation_view.strands["top"].segs[2:-2]
    copied_library = Construct((*FINAL.segments[:3], *retained_core, *FINAL.segments[-3:]),
                               name=FINAL.name)
    amplified = graph.product("amplified", "UDI-indexed NanoSeq library", MaterialKind.LIBRARY,
                              state=copied_library)
    graph.react("library_pcr", "INFERRED — UDI PCR with the cited primer-defined product ends", StepKind.PCR,
                ((diluted, InputRole.TEMPLATE), (fwd, InputRole.STRUCTURAL),
                 (rev, InputRole.STRUCTURAL), (q5, InputRole.CATALYST),
                 (programme, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    diluted.state, reason="Production uses the bottlenecked ligated stock. Quantification PCR "
                    "products are separate and do not supply sites for the UDI primers. The cited arms "
                    "define product ends. The i7 primer's Read 2 end can prime on the inferred adapter "
                    "arm; the i5 primer's Read 1 end primes on the copied Read 1 arm."),
                source=PE)
    first_recovery = _cleanup(graph, "post_pcr_first", "first 0.7x AMPure cleanup",
                              amplified, beads, amplified.state, kind=MaterialKind.LIBRARY)
    final = _cleanup(graph, "library", "second 0.7x AMPure cleanup",
                     first_recovery, beads, first_recovery.state, kind=MaterialKind.LIBRARY)
    graph.declare_reviewed_scope(("post_pcr_first", "post_pcr_first_cleanup"),
                                 AM + " NanoSeq library preparation, two successive post-PCR cleanups.")
    graph.sequence(final, SequencingPlan(library=final.state, acquired_roles=("Read 1","Read 2"), read_lengths=READ_LENGTHS,
        limitation="Paired 150-base reads are reported. UDI acquisition cycles and native primer landing sites remain unresolved."))
    graph.declare_reviewed_scope(("dna","ampure","bead_bound_cleanup","hpych4v","digest","fragments_clean_cleanup","klenow","datp_ddbtp","a_tail","duplex_adapters","ligase","ligate","ligated_clean_cleanup","kapa_qpcr","qpcr_dilution","sample_qpcr","nanoqpcr1","nanoqpcr2","qpcr","dilution_target","bottleneck","udi_forward","udi_reverse","q5","library_pcr","library_cleanup","library"),source)
    return graph.require_publishable()


SPEC=SimpleNamespace(TITLE=TITLE,NOTES="01_nanoseq.html",SOURCE=SOURCE,SUMMARY=SUMMARY,CAVEAT=CAVEAT,FINAL_LIBRARY=FINAL,SEQ_PRIMERS=PRIMERS,READ_LENGTHS=READ_LENGTHS,ACQUIRED_ROLES=("Read 1","Read 2"),SHOW_READ_CONTENT=False,READ_SPECS=READ_SPECS,SEQUENCING_INTRO=SEQUENCING,SEQUENCING_ENDING=SEQUENCING,SEQUENCING_UNAVAILABLE="Native sequencing-primer geometry and UDI index acquisition remain unassigned.",FINAL_CAPTION="INFERRED — primer-derived production ends flank the source-reported HpyCH4V/barcode core.",oligos=nanoseq_oligos,protocol_graph=protocol_graph)
