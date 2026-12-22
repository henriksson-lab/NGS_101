"""Source-owned protocol definition and reaction graph."""
from __future__ import annotations

from types import SimpleNamespace
from dataclasses import replace
import illumina as il
import seqprimers as sp
from chil_chem import AD1_NOMX as CHIL_AD1_NOMX
from chil_chem import AD2_INDEX as CHIL_AD2_INDEX
from chil_chem import CHIL_V1_FW, CHIL_V1_RV, MEDSB_FW, MEDSB_RV, READ2_N11
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import DetailView, Disposition, Highlight, InputRole, Terminal
from protocol_graph import MaterialKind
from protocol_graph import ProtocolGraph
from protocol_graph import SequencingPlan
from protocol_graph import StepKind
from protocol_model import molecule as role_molecule, role
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp

DEFINITION = SimpleNamespace(
    title="ChIL-seq — chromatin integration labeling", doi="10.1038/s41596-020-0375-8",
    source_label="Handa et al., Nature Protocols (2020)",
    summary="The walkthrough starts after antibody-directed ChIL probe labeling and nearby Tn5 integration. T7 transcription carries target-proximal sequence into the RNA used for library preparation. Standard ChIL uses 51-cycle single-end Read 1 from the probe-derived side. The library carries an 8-nt Ad2 sample index; Step 84 specifies only 51 single-end cycles and does not state an index read.",
    sequencing="51-cycle single-end sequencing begins at the ChIL-probe-derived side. Ad2 supplies a physical 8-nt sample index; Step 84 does not state whether it is read.",
    caveat=("INFERRED — the final primer/probe-derived endpoint and compatible canonical Nextera sequencing sites are reconstructed locally from source-printed physical inputs; the first two PCR copies are shown on a representative RT product. Source scope: the defining Nature Protocols article (Handa et al. 2020, Procedure Steps 11\u201384, "
            "Reagent setup, Figs. 1\u20132) and its Supplementary Information (Table 4 oligos) were read. Drawn: "
            "sequential in situ Tn5 (90 ng/well) then 20 nM MEDS-B loading, 37\u00b0C transposition in TAPS-DMF, "
            "SDS stop, in situ fill-in with T4 DNA polymerase + T4 DNA ligase + dNTPs (RT, 30 min), overnight "
            "in situ T7 transcription, DNase I and RNeasy MinElute RNA recovery, Read2+N11-primed SMARTScribe "
            "first strand (42\u00b0C 90 min, SMART-Seq v4 template-switching oligonucleotide present), SeqAmp PCR "
            "with Ad1_noMX + Ad2_index (12\u201317 cycles; 17 for \u22641k cells), two 1:1 AMPure XP cleanups, "
            "E-Gel 250\u2013350-bp size selection and MinElute, then 51-cycle single-end sequencing. The "
            "SMART-Seq v4 Oligonucleotide is a proprietary Takara kit component whose sequence the protocol and supplements do not print; its template-switched "
            "cDNA end lies beyond the Ad1_noMX binding site, outside the amplified library, and is left symbolic. The construct carries the 8-nt Ad2 sample index; Step 84 does not state "
            "whether it is read. The optional MinElute pooling of "
            "libraries and the multitarget (mtChIL-seq, v3 probes, Ad1_mt, dual-index) branch are not drawn. "
            "Supplement caption slips that do not change the drawn library: Supplementary Fig. 4e cites "
            "\u2018Supplementary Table 4\u2019 for the Gapdh/Neurod6 promoter primers, which are printed in "
            "Supplementary Table 3; Supplementary Fig. 2 says \u2018in situ transcription\u2019 for a genomic-PCR "
            "transposition assay."))


from chil_chem import oligos as chil_oligos


def molecule(label, names):
    """Ordered regions of one source-qualified molecule, with no default lengths."""
    return role_molecule(label, tuple(role(name) for name in names))


def independent_materials(label, *names):
    scene = Scene()
    for i, name in enumerate(names):
        strand = "material_" + str(i)
        scene.strand(strand, [role(name)], label=label + ": " + name)
        scene.labels(strand)
    return scene


def final_library():
    # Procedure49A specifies these physical primers. Table4 gives the probe
    # continuation copied between the Ad1 3′ end and the adjacent genomic DNA.
    # No canonical library constructor supplies a strand, gap or index choice.
    if not CHIL_AD1_NOMX.startswith(il.P5):
        raise ValueError("published Ad1_noMX does not carry the declared P5 sequence")
    if not CHIL_AD2_INDEX.startswith(il.P7):
        raise ValueError("published Ad2_index does not carry the declared P7 sequence")
    left_site = CHIL_AD1_NOMX[len(il.P5):]
    at = CHIL_V1_FW.index(left_site)
    copied_probe_remainder = CHIL_V1_FW[at + len(left_site):]
    right_site = CHIL_AD2_INDEX[len(il.P7) + 8:]
    if not MEDSB_FW.startswith(right_site) or READ2_N11 != MEDSB_FW + "N" * 11:
        raise ValueError("source RT/PCR sequence overlap is inconsistent")
    parts = [
        Segment("complete source Ad1_noMX primer", CHIL_AD1_NOMX, "p5"),
        Segment("remaining probe-derived mosaic-end bases", copied_probe_remainder, "me"),
        role("target-proximal genomic DNA; variable length"),
        Segment("N11 random-priming footprint; not an identifier", "N" * 11, length_bp=11),
        Segment("copied Read2+N11 primer arm reverse complement", revcomp(MEDSB_FW), "r2"),
        Segment("Ad2 i7 reverse complement", "N" * 8, "cbc", placeholder=True,
                feature=feature("sample_index_i7", "sample_index", "unknown")),
        Segment("Ad2 P7 reverse complement", revcomp(CHIL_AD2_INDEX[:len(il.P7)]), "p7"),
    ]
    final = Construct([replace(part, inferred=True) for part in parts],
                      name="INFERRED — source-primer/probe-derived ChIL v1 endpoint")
    # Canonical site references match the locally reconstructed source geometry;
    # this does not identify a sequencer's physical reagent formulation.
    primers = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["R2"])
    errors = sp.verify(final, primers, required_roles=tuple(p.role for p in primers))
    if errors:
        raise ValueError("ChIL endpoint: " + "; ".join(errors))
    return final, primers


def probe_reagent_scene():
    scene = Scene()
    scene.strand("forward", [Segment("ChILv1 forward", CHIL_V1_FW)], label="IgG-linked ChILv1 forward")
    scene.anneal("reverse", [Segment("ChILv1 reverse", CHIL_V1_RV)], to="forward",
                 pair=("ChILv1 reverse", "ChILv1 forward"), mod5="P", mod3="TMR")
    scene.note("forward", "5′-azido oligo precursor is click-conjugated to DBCO-IgG; the DBCO-azide triazole linker is not drawn (the protocol does not print its structure).")
    scene.labels("forward")
    return scene


def meds_b_scene():
    scene = Scene()
    scene.strand("forward", [Segment("MEDSB forward extension", MEDSB_FW[:-len(MEDSB_RV)]),
                              Segment("MEDSB paired mosaic end", MEDSB_FW[-len(MEDSB_RV):])])
    scene.anneal("reverse", [Segment("MEDSB reverse", MEDSB_RV)], to="forward",
                 pair=("MEDSB reverse", "MEDSB paired mosaic end"), mod5="P")
    scene.labels("forward")
    return scene


def rt_primer_parts():
    return (Segment("source Read2 arm", MEDSB_FW, "r2"),
            Segment("N11 random-primer sequence; not a UMI", "N" * 11, length_bp=11))


def first_strand_cdna():
    ad1_arm = CHIL_AD1_NOMX[len(il.P5):]
    probe_span = CHIL_V1_FW[CHIL_V1_FW.index(ad1_arm):]
    return Construct((
        *rt_primer_parts(), role("target-proximal genomic DNA; variable length"),
        Segment("copied probe mosaic-end suffix", revcomp(probe_span[len(ad1_arm):]), "me", inferred=True),
        Segment("copied probe Ad1 site", revcomp(ad1_arm), "r1", inferred=True),
        role("distal probe and template-switch region", inferred=True),
    ), name="Inferred representative ChIL first-strand cDNA")


FINAL_LIBRARY, SEQ_PRIMERS = final_library()
SPEC = SimpleNamespace(
    TITLE=DEFINITION.title, NOTES="01_chil_seq.html",
    SOURCE=f'<a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.source_label}</a>; published Supplementary Table4.',
    SUMMARY=DEFINITION.summary, CAVEAT=DEFINITION.caveat,
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=SEQ_PRIMERS,
    FINAL_CAPTION="INFERRED — source Ad1_noMX/probe extension and Read2+N11/Ad2_index-derived product. N11 is a random-priming footprint, not a UMI. The representative RT precursor provides the checked Ad1_noMX site and installs an Ad2_index site after copying.",
    SEQUENCING_INTRO=DEFINITION.sequencing,
    READ_LENGTHS={"Read 1":51}, SEQUENCING_ENDING="", SEQUENCING_UNAVAILABLE="",
    oligos=chil_oligos,
)


def _local_graph(d, final, primers):
    source = f"{d.source_label}; doi:{d.doi}"
    proc = source + "; Procedure Step "
    graph = ProtocolGraph(d.title, authority=source)
    chromatin = graph.input("chromatin", "fixed, permeabilized cells in a 96-well plate",
                            MaterialKind.BIOLOGICAL,
                            state=independent_materials("fixed chromatin", "antibody target", "nearby DNA"),
                            primary=True)
    antibody = graph.input("antibody",
                           "primary antibody, then secondary ChIL probe (azido ChIL-DNA on DBCO-IgG) "
                           "at 1 \u00b5g/ml in 0.5 M NaCl, 4\u00b0C overnight",
                           MaterialKind.SELECTION,
                           state=probe_reagent_scene(),
                           source=proc + "7A; Box 3; Supplementary Table 4")
    bound = graph.product("bound", "ChIL-probe-targeted chromatin", MaterialKind.MOLECULAR,
                          state=independent_materials("targeted chromatin",
                              "antibody\u2013ChIL probe", "nearby genomic DNA"))
    unbound = graph.product("unbound", "unbound antibody and ChIL probe", MaterialKind.WASTE)
    graph.react("bind", "Bind the ChIL-oligo-conjugated antibody, then wash",
                StepKind.BINDING,
                ((chromatin, InputRole.TEMPLATE), (antibody, InputRole.SELECTION)),
                (bound, unbound), source=proc + "7\u20138")
    graph.discard(unbound, "removed with the antibody solution and three PBS washes (Step 8)")
    tn5 = graph.input("tn5", "Tn5 transposase, 90 ng/well, added first (10 min RT)",
                      MaterialKind.CATALYST, source=proc + "11")
    transposome = graph.input("transposome",
                              "20 nM annealed MEDS-B (MEDSB-Fw/Rv), added after Tn5 (1 h RT); "
                              "the bound ChIL-DNA supplies the other mosaic end",
                              MaterialKind.ADAPTER,
                              state=meds_b_scene(),
                              source=proc + "12; Reagent setup; Supplementary Table 4")
    taps = graph.input("taps_dmf", "1\u00d7 TAPS-DMF buffer (Mg2+), 37\u00b0C 1 h; then 0.2% SDS 10 min",
                       MaterialKind.CONDITION, source=proc + "13\u201317")
    tagged = graph.product("tagged", "ChIL-DNA integrated into target-proximal genomic DNA",
                           MaterialKind.MOLECULAR,
                           state=molecule("tagged target DNA", (
                               "ChIL probe", "target-proximal genomic DNA", "Tn5 end")))
    waste = graph.product("tn5_waste", "unbound Tn5 and MEDS-B, removed by washes",
                          MaterialKind.WASTE)
    graph.react("tagment", "Load Tn5 and MEDS-B in situ, then transpose at 37\u00b0C",
                StepKind.TAGMENTATION,
                ((bound, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST), (taps, InputRole.CONDITION)), (tagged, waste),
                source=proc + "11\u201317")
    graph.discard(waste, "supernatant and PBS/dialysis-buffer washes discarded (Steps 13\u201314, 17)")
    # deferred-followup-03: the defining Procedure (Steps 18-22) replaces the earlier
    # MAGIC boundary with an in situ fill-in by T4 DNA polymerase + T4 DNA ligase.
    # The molecular states stay role-level: the gap/overhang lengths at the
    # integration junction are not printed, so no base geometry is asserted.
    fill_mix = graph.input("fill_in_enzymes",
                           "T4 DNA polymerase (0.015 U/\u00b5l) + T4 DNA ligase (2 U/\u00b5l), "
                           "0.1 mM dNTPs in 1\u00d7 T4 DNA ligase buffer, RT 30 min; then 0.2% SDS",
                           MaterialKind.CATALYST, source=proc + "18\u201322")
    extended = graph.product("transcription_ready",
                             "filled-in, sealed integrated ChIL probe ready for in situ T7 transcription",
                             MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("post_transposition", "Fill in and seal the integration junctions in situ",
                StepKind.EXTENSION, ((tagged, InputRole.TEMPLATE),
                                     (fill_mix, InputRole.CATALYST)), (extended,),
                source=proc + "18\u201322")
    t7 = graph.input("t7_polymerase",
                     "T7 RNA polymerase (2 U/\u00b5l), 2 mM each NTP, RNase inhibitor, 37\u00b0C overnight",
                     MaterialKind.CATALYST, source=proc + "23\u201325")
    ivt_view = independent_materials("in situ IVT mixture", "released target-proximal RNA",
                                     "integrated promoter-bearing DNA")
    rna = graph.product("rna", "mixture of released ChIL RNA and the integrated DNA template",
                        MaterialKind.MOLECULAR, state=ivt_view)
    graph.react("transcribe", "Linearly amplify with in situ T7 transcription",
                StepKind.TRANSCRIPTION,
                ((extended, InputRole.TEMPLATE), (t7, InputRole.CATALYST)), (rna,),
                source=proc + "23\u201325")
    dnase = graph.input("dnase", "recombinant DNase I, 37\u00b0C 30 min in the transcription well",
                        MaterialKind.CATALYST, source=proc + "26")
    rna_treated = graph.product("rna_dnase", "DNase-treated ChIL RNA in well supernatant",
                                MaterialKind.MOLECULAR, state=molecule("DNase-treated ChIL RNA", ("probe-derived RNA", "target-proximal RNA")))
    dna_digest = graph.product("dna_digest", "Products of DNase I treatment and possible residual template DNA",
                               MaterialKind.MOLECULAR,
                               state=molecule("DNA digestion material", ("DNA fragments or undigested DNA",)))
    graph.react("dnase_digest", "Digest template DNA in the transcription well",
                StepKind.DIGESTION, ((rna, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)),
                (rna_treated, dna_digest), source=proc + "26")
    rlt = graph.input("well_rinse_buffer", "RLT buffer for the transcription well rinse",
                      MaterialKind.CONDITION, source=proc + "28")
    collected = graph.product("rna_collected", "Transferred supernatant plus the recovered well rinse",
                              MaterialKind.MOLECULAR,
                              state=independent_materials("Recovered well material", "ChIL RNA",
                                                          "Possible accompanying DNA products"))
    graph.react("recover_rna_with_rinse", "Combine the supernatant and well rinse in one tube",
                StepKind.EXTRACTION, ((rna_treated, InputRole.TEMPLATE),
                                      (dna_digest, InputRole.TEMPLATE), (rlt, InputRole.CONDITION)),
                (collected,), changes_molecule=False, source=proc + "27–28")
    rneasy = graph.input("rneasy", "RNeasy MinElute column", MaterialKind.SELECTION,
                         source=proc + "28\u201341")
    rneasy_condition = graph.input("rneasy_condition", "RLT + ethanol binding, RPE and 80% ethanol washes; "
                                   "10 \u00b5l water elution, re-eluted", MaterialKind.CONDITION,
                                   source=proc + "28\u201341")
    rna_pure = graph.product("rna_purified", "purified ChIL RNA", MaterialKind.MOLECULAR,
                             state=rna_treated.state)
    rna_flow = graph.product("rna_column_flow", "RNeasy flow-through and washes",
                             MaterialKind.WASTE)
    graph.react("rna_cleanup", "Purify ChIL RNA on an RNeasy MinElute column",
                StepKind.CLEANUP, ((collected, InputRole.TEMPLATE),
                                   (rneasy, InputRole.SELECTION),
                                   (rneasy_condition, InputRole.CONDITION)),
                (rna_pure, rna_flow), source=proc + "28\u201341")
    graph.discard(rna_flow, "column flow-through and washes discarded (Steps 31\u201336)")
    rt_primer = graph.input("library_rt_primer",
                            "Read2+N11 first-strand primer",
                            MaterialKind.OLIGO, state=Construct(rt_primer_parts(), name="source Read2+N11 RT primer"),
                            source=proc + "43\u201345; Supplementary Table 4")
    tso = graph.input("library_tso",
                      "SMART-Seq v4 Oligonucleotide (proprietary Takara template-switching oligo; sequence not printed in the protocol or its supplements)",
                      MaterialKind.OLIGO, source=proc + "46")
    rt = graph.input("library_rt_enzyme",
                     "SMARTScribe reverse transcriptase",
                     MaterialKind.CATALYST, source=proc + "46\u201348")
    rt_condition = graph.input("library_rt_condition",
                               "Read2+N11 at 0.96 \u00b5M in the annealing mix, 72\u00b0C 3 min; "
                               "RT 42\u00b0C 90 min then 70\u00b0C 10 min", MaterialKind.CONDITION,
                               source=proc + "43\u201348")
    rt_reference = first_strand_cdna()
    cdna = graph.product("library_cdna", "ChIL target-proximal cDNA",
                         MaterialKind.MOLECULAR,
                         state=role_molecule(rt_reference.name, tuple(rt_reference)),
                         chemical_state=rt_reference, inferred=True)
    graph.react("library_rt", "Reverse-transcribe ChIL RNA with Read2+N11",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna_pure, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (tso, InputRole.STRUCTURAL), (rt, InputRole.CATALYST),
                 (rt_condition, InputRole.CONDITION)), (cdna,),
                source=proc + "43\u201348")
    forward = graph.input("library_forward", "Ad1_noMX PCR primer", MaterialKind.OLIGO,
                          state=Construct([Segment("complete source Ad1_noMX", CHIL_AD1_NOMX)]),
                          source=proc + "49A; Supplementary Table 4")
    reverse = graph.input("library_reverse", "Ad2_index PCR primer (8-nt index)",
                          MaterialKind.OLIGO, state=Construct([
                              Segment("Ad2 P7", il.P7),
                              Segment("Ad2 i7 index", "N" * 8, "cbc", placeholder=True,
                                      feature=feature("sample_index_i7", "sample_index", "unknown")),
                              Segment("Ad2 source annealing arm", CHIL_AD2_INDEX[len(il.P7)+8:])]),
                          source=proc + "49A; Supplementary Table 4")
    pcr_polymerase = graph.input("library_polymerase",
                                 "SeqAmp DNA polymerase",
                                 MaterialKind.CATALYST, source=proc + "49A")
    pcr_condition = graph.input("library_pcr_condition",
                                "Ad1_noMX and Ad2_index 0.24 \u00b5M each; 95\u00b0C 1 min, 12\u201317 \u00d7 "
                                "(98\u00b0C 10 s, 65\u00b0C 30 s, 68\u00b0C 3 min), 72\u00b0C 10 min",
                                MaterialKind.CONDITION, source=proc + "49A")
    ad1_copy = PrimerExtension(
        rt_reference, forward.state, len(CHIL_AD1_NOMX) - len(il.P5),
        "The Ad1_noMX 3′ arm pairs to the copied v1 probe upstream of the variable cDNA insert.")
    ad1_reference = ad1_copy.product("Representative ChIL copy carrying an Ad2_index site")
    copied = graph.product("ad1_copy", ad1_reference.name, MaterialKind.MOLECULAR,
                           state=role_molecule(ad1_reference.name, tuple(ad1_reference)),
                           chemical_state=ad1_reference, inferred=True)
    graph.react("copy_ad1", "INFERRED — extend Ad1_noMX on probe-derived cDNA",
                StepKind.EXTENSION, ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                                     (pcr_polymerase, InputRole.CATALYST)), (copied,),
                geometry=ad1_copy, source=proc + "49A")
    ad2_arm = CHIL_AD2_INDEX[len(il.P7) + 8:]
    ad2_copy = PrimerExtension(
        ad1_reference, reverse.state, len(ad2_arm),
        "Ad2_index pairs to the copied Read2+N11 primer handle and supplies the selected index tail.")
    indexed_reference = ad2_copy.product("Representative ChIL duplex with Ad1 and Ad2 sites")
    library_orientation = Construct(complement_segments(indexed_reference.segments))
    if not PrimerExtension.matches_reference(library_orientation, final):
        raise ValueError("ChIL first-copy duplex must preserve the library sequence and index placement")
    duplex = graph.product("ad2_duplex", indexed_reference.name, MaterialKind.MOLECULAR,
                           state=indexed_reference, inferred=True)
    graph.react("copy_ad2", "INFERRED — extend Ad2_index on the Ad1 copy in the same PCR",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (reverse, InputRole.STRUCTURAL),
                                     (pcr_polymerase, InputRole.CATALYST)), (duplex,),
                geometry=ad2_copy, source=proc + "49A")
    geometry = PCRGeometry.exact(
        indexed_reference,
        PCRPrimer("Ad2_index 3′ arm", ad2_arm, len(ad2_arm)),
        PCRPrimer("Ad1_noMX", CHIL_AD1_NOMX, len(CHIL_AD1_NOMX) - len(il.P5)),
        statement="Both primer binding arms face inward on the derived duplex. "
                  "The Ad2 5′ tail carries the sample index and is shown in the preceding extension.")
    graph.annotate(DetailView(duplex.id, "INFERRED — paired PCR sites on the representative duplex",
                              geometry.statement, state=geometry.rows()))
    library = graph.product("library_library", "ChIL target-proximal sequencing library",
                            MaterialKind.LIBRARY, state=final)
    graph.react("library_pcr", "INFERRED — continue amplification in the same PCR",
                StepKind.PCR,
                ((duplex, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL),
                 (pcr_polymerase, InputRole.CATALYST),
                 (pcr_condition, InputRole.CONDITION)), (library,),
                geometry=geometry, source=proc + "49A")
    cleaned = library
    ampure_scope = []
    for repeat, label, locator in (
        (1, "1:1 AMPure XP with added 10× SMART-Seq lysis buffer", "50–60"),
        (2, "1:1 AMPure XP without added lysis buffer", "61"),
    ):
        step_id = f"ampure_cleanup_{repeat}"
        ampure = graph.input(f"ampure_{repeat}", label, MaterialKind.SELECTION, source=proc + locator)
        eluate = graph.product(f"library_cleaned_{repeat}", f"ChIL library recovered after AMPure pass {repeat}",
                               MaterialKind.LIBRARY, state=final)
        bead_waste = graph.product(f"ampure_supernatant_{repeat}", "AMPure supernatant and ethanol washes",
                                   MaterialKind.WASTE)
        graph.react(step_id, f"Recover the ChIL library by AMPure pass {repeat}",
                    StepKind.CLEANUP, ((cleaned, InputRole.TEMPLATE), (ampure, InputRole.SELECTION)),
                    (eluate, bead_waste), source=proc + locator)
        graph.discard(bead_waste, "Physical supernatant and ethanol washes.")
        ampure_scope.extend((ampure.id, step_id))
        cleaned = eluate
    qc_source = proc + "62, Evaluation of the ChIL library"
    gel_qc = graph.product("preselection_gel_qc", "1 µL analytical library sample for agarose gel",
                           MaterialKind.QC, state=cleaned.state)
    qc_stock = graph.product("preselection_stock", "Library stock retained before recovery of the sequencing size fraction",
                             MaterialKind.MOLECULAR, state=cleaned.state)
    graph.react("allocate_preselection_qc", "Reserve a library sample for the analytical gel before size selection",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (gel_qc, qc_stock),
                changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(gel_qc.id, Disposition.QC, "Analytical gel; optional individual quantification also described."))
    graph.declare_reviewed_scope(("allocate_preselection_qc",), qc_source)
    graph.annotate(Highlight("allocate_preselection_qc", "Published QC and the Figure 2c correction",
        "The protocol recommends individual Bioanalyzer and fluorometric measurements before optional "
        "library pooling. The 2023 correction replaces a mispaired control image in Figure 2c; "
        "the notice leaves these library evaluation steps intact."))
    egel = graph.input("egel", "2% E-Gel Size Select II, recover 250–350 bp",
                       MaterialKind.SELECTION, source=proc + "72")
    fraction = graph.product("egel_selected_fraction", "Recovered 250–350 bp E-Gel fraction",
                             MaterialKind.MOLECULAR, state=final)
    off_size = graph.product("off_size", "Fragments outside 250–350 bp", MaterialKind.WASTE)
    graph.react("size_selection", "Collect the 250–350 bp fraction from the E-Gel",
                StepKind.SELECTION, ((qc_stock, InputRole.TEMPLATE), (egel, InputRole.SELECTION)),
                (fraction, off_size), changes_molecule=False, source=proc + "72")
    graph.discard(off_size, "Outside the selected gel interval.")
    column = graph.input("size_selection_minelute", "MinElute column with PB binding, PE wash and EB elution",
                         MaterialKind.SELECTION, source=proc + "73–81")
    selected = graph.product("library_selected", "Size-selected ChIL library in MinElute eluate",
                             MaterialKind.LIBRARY, state=final)
    flowthrough = graph.product("size_selection_flowthrough", "Column flow-through and wash fractions",
                                MaterialKind.WASTE)
    graph.react("recover_selected_library", "Bind, wash and elute selected library DNA",
                StepKind.CLEANUP, ((fraction, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (selected, flowthrough), changes_molecule=False, source=proc + "73–81")
    graph.discard(flowthrough, "Removed while the selected library is recovered in the eluate.")
    graph.declare_reviewed_scope((column.id,"recover_selected_library"),proc + "73–81")
    quant_scope = proc + "82–84"
    size_assay = graph.product("final_size_assay", "Library aliquot for Bioanalyzer", MaterialKind.QC)
    qpcr_assay = graph.product("final_concentration_assay", "Library aliquot for concentration qPCR",
                               MaterialKind.QC)
    retained = graph.product("retained_chil_library", "Size-selected library retained after QC sampling",
                             MaterialKind.LIBRARY, state=selected.state)
    graph.react("allocate_final_qc", "Sample the recovered library for size and concentration",
                StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (size_assay, qpcr_assay, retained),
                changes_molecule=False, source=quant_scope)
    for key, aliquot, instrument, outcome in (
        ("size", size_assay, "Bioanalyzer High Sensitivity DNA Kit or equivalent",
         "Library size distribution"),
        ("concentration", qpcr_assay, "Takara library quantification qPCR kit",
         "Estimated library concentration"),
    ):
        assay = graph.input(f"final_{key}_instrument", instrument, MaterialKind.CONDITION,
                            source=quant_scope)
        measured = graph.product(f"final_{key}_measurement", outcome, MaterialKind.QC)
        reaction_id = f"measure_final_{key}"
        graph.react(reaction_id, f"Determine {outcome.lower()} using the analytical aliquot",
                    StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                    (measured,), changes_molecule=False, source=quant_scope)
        graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Post-selection measurement."))
        graph.declare_reviewed_scope((assay.id, reaction_id), quant_scope)
    phix = graph.input("sequencing_phix", "Independent PhiX sequencing spike-in", MaterialKind.LIBRARY,
                       source=quant_scope)
    sequencing_pool = graph.product("sequencing_pool", "ChIL library with the usual PhiX control",
                                    MaterialKind.LIBRARY, state=retained.state)
    graph.react("add_sequencing_phix", "Add the PhiX control for the selected acquisition route",
                StepKind.POOL, ((retained, InputRole.TEMPLATE), (phix, InputRole.TEMPLATE)),
                (sequencing_pool,), changes_molecule=False, source=quant_scope)
    graph.declare_reviewed_scope(("allocate_final_qc", "sequencing_phix", "add_sequencing_phix",
                                  "sequencing_pool"), quant_scope)
    run_source = "Ohkawa et al. published ChIL-seq protocol, Procedure Step 84"
    instrument = graph.input("standard_chil_instrument", "Illumina sequencer (for example, HiSeq 1500)",
                             MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("standard_chil_loaded", "Retained ChIL pool submitted for sequencing",
                              MaterialKind.LIBRARY, state=sequencing_pool.state)
    graph.react("submit_standard_chil", "Submit the standard ChIL pool with its PhiX control",
                StepKind.GENERIC, ((sequencing_pool, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, "submit_standard_chil", submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        library=final, primers=tuple(primers),
        acquired_roles=("Read 1",),
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_lengths={"Read 1": 51},
        limitation="Canonical Nextera sites are compatible references for this endpoint. "
                   "Step 84 reports 51 single-end cycles for standard ChIL. Step 85 assigns "
                   "separate index reads to mtChIL-seq. Ad2 supplies a physical i7 region; "
                   "Step 84 does not state an index read for standard ChIL."))
    reviewed = ["chromatin", "antibody", "bind", "tn5", "transposome", "taps_dmf", "tagment",
                "fill_in_enzymes", "post_transposition", "t7_polymerase", "transcribe",
                "dnase", "dnase_digest", "rna_dnase", "well_rinse_buffer",
                "recover_rna_with_rinse", "rna_collected", "rneasy", "rneasy_condition", "rna_cleanup", "library_rt_primer",
                "library_tso", "library_rt_enzyme", "library_rt_condition", "library_rt",
                "library_forward", "library_reverse", "library_polymerase", "library_pcr_condition",
                "copy_ad1", "copy_ad2", "library_pcr", "library_library", *ampure_scope,
                "egel", "size_selection", "library_selected"]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def protocol_graph():
    return _local_graph(DEFINITION, SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)

SPEC.protocol_graph = protocol_graph
