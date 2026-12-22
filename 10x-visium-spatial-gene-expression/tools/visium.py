"""CG000239 Rev F owns the Visium fresh-frozen molecular route and readout."""
from dataclasses import replace
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from adapter_ligation import AdapterLigationGeometry
import illumina as il
import seqprimers as sp
from pcr import PCRStrandContact, StrandPCRGeometry, PCRGeometry, PCRPrimer, PrimerExtension
from protocol_handoff import export_material
from protocol_graph import DetailView, Disposition, Highlight, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
TITLE = "10x Visium Spatial Gene Expression — array capture"
NOTES = "01_visium.html"
SOURCE = ('Commercial protocol: 10x Genomics <a href="https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/CG000239_Visium_Spatial_Gene_Expression_User_Guide_Rev_F.pdf">CG000239 Rev F</a>. '
          'The <a href="https://cdn.10xgenomics.com/raw/upload/v1655151898/support/in-line%20documents/Dual_Index_Kit_TT_Set_A.json">Dual Index TT Set A table</a> publishes the 96 well-specific i7/i5 pairs.')

SUMMARY = ("Array-bound oligo-dT captures local RNA. In the Rev F readout, Read 1 uses "
           "28 cycles for the 16-base spot barcode and 12-base UMI, both index reads use "
           "10 cycles, and Read 2 uses 90 cycles for the transcript.")
CAVEAT = ("INFERRED — KOH-released strand identity: the guide prints both cDNA strands but does not "
          "establish the slide attachment chemistry. The model follows transfer of the complementary "
          "second strand. Printed oligo/library patterns are known; individual spot, UMI and index "
          "members vary. The inferred index-copy states follow the printed fork through one sample-index PCR program. Fragment classes and pre-fragmentation PCR geometry remain bounded below.")
SLIDE_READ1 = il.TRUSEQ_READ1[-22:]
TSO = "AAGCAGTGGTATCAACGCAGAGTACATrGrGrG"
SECOND_STRAND_PRIMER = "AAGCAGTGGTATCAACGCAGAG"
CDNA_PCR_FORWARD = SLIDE_READ1
CDNA_PCR_REVERSE = SECOND_STRAND_PRIMER
ADAPTER_TOP = il.INDEX1_PRIMER
ADAPTER_BOTTOM = il.STEM_COMPLEMENT + "T"
INDEX_I5_PREFIX = il.P5
INDEX_I5_SUFFIX = "ACACTCTTTCCCTACACGACGCTC"
INDEX_I7_PREFIX = il.P7
INDEX_I7_SUFFIX = "GTGACTGGAGTTCAGACGTGT"
SPATIAL = feature("spatial_barcode", "spatial_barcode", "whitelist", whitelist="10x-visium-spot-barcode-set")
UMI_FEATURE = feature("umi", "umi", "random")
I5_FEATURE = feature("sample_index_i5", "sample_index", "unknown")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")
READ_LENGTHS = {"Read 1":28, "Index 1 (i7)":10, "Index 2 (i5)":10, "Read 2":90}
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
SEQUENCING_INTRO = "Rev F: R1 28 cycles (spatial barcode16, UMI12), i7/i5 each10, R2 90 cycles (transcript)."
SEQUENCING_ENDING = "Exact spot and TT well members are run-specific; the guide prints the complete pattern."


def capture_parts():
    return [Segment("partial Read 1", SLIDE_READ1, "r1"),
            Segment("spatial barcode", "N"*16, "cbc", placeholder=True, length_bp=16, feature=SPATIAL),
            Segment("UMI", "N"*12, "umi", placeholder=True, length_bp=12, feature=UMI_FEATURE),
            Segment("poly(dT)30", "T"*30), Segment("anchoring V", "V", placeholder=True, length_bp=1, bottom="b"), Segment("anchoring N", "N", placeholder=True, length_bp=1, bottom="n")]


def full_cdna_parts():
    return [*capture_parts(), Segment("captured cDNA", "X"*24, placeholder=True, note="Variable transcript; glyph count is drawing width, not length"), Segment("untemplated CCC", "CCC"),
            Segment("copied TSO", revcomp(TSO[:-6]), "tso")]


def reversed_parts(parts, *, inferred=False):
    return [replace(s, name=s.name+" complement", top=(s.bottom_text() if s.name in ("anchoring V", "anchoring N") else s.top) if s.placeholder else revcomp(s.top),
                    bottom=None, inferred=inferred or s.inferred) for s in reversed(parts)]


def tso_state():
    return Construct([Segment("DNA part", TSO[:-6], "tso"),
                      Segment("terminal rGrGrG", "GGG", "tso", note="Three RNA guanosines")], name="PN-3000228 TSO")


def printed(name, *parts):
    return Construct([Segment(part, bases) for part, bases in parts], name=name)


def capture_scene():
    sc = Scene(); sc.strand("RNA", [role("transcript"), Segment("poly(A) docking span", "A"*30)], label="tissue mRNA")
    sc.anneal("primer", capture_parts(), to="RNA", pair=("poly(dT)30", "poly(A) docking span"),
              label="source slide-primer pattern", unpaired=("anchoring V", "anchoring N"))
    sc.arrow("primer", "on-slide reverse transcription")
    return sc


def adapter_scene():
    sc = Scene(); sc.strand("top", [Segment("Read 2 adapter", ADAPTER_TOP, "r2")], label="PN-2000094 top")
    sc.anneal("bottom", [Segment("paired stem", ADAPTER_BOTTOM[:-1], "r2"), Segment("3′ T", "T", "r2")],
              to="top", pair=("paired stem", "Read 2 adapter"), label="PN-2000094 bottom")
    sc.ligation_end("bottom", "3′ T", kind="cohesive", polarity="3-prime", owner="adapter", text="source 3′-T overhang")
    return sc


def pre_index_parts():
    return [*capture_parts(), Segment("captured cDNA", "X"*24, placeholder=True, note="Variable transcript; glyph count is drawing width, not length"), Segment("dA junction", "A"),
            Segment("adapter paired stem", ADAPTER_TOP[:12], "r2"),
            Segment("adapter fork arm", ADAPTER_TOP[12:], "r2")]


def pre_index_scene():
    # Rev F Appendix p71 shows a full cDNA duplex with unequal adapter arms.
    sc = Scene(); sc.strand("top", pre_index_parts(), label="adapter-ligated cDNA, before indexing")
    bottom = [Segment("bottom adapter stem", ADAPTER_BOTTOM[:-1], "r2"), Segment("bottom dT junction", "T"),
              *reversed_parts([*capture_parts(), Segment("captured cDNA", "X"*24, placeholder=True, note="Variable transcript; glyph count is drawing width, not length")])]
    # The guide prints the reciprocal B/V classes. Keep both when a strand is copied.
    bottom = [replace(s, bottom="V") if s.name == "anchoring V complement" else s for s in bottom]
    sc.anneal("bottom", bottom, to="top", pair=("bottom adapter stem", "adapter paired stem"), label="cDNA strand with short adapter arm")
    sc.junction("top", "dA junction", "adapter paired stem", "adapter ligation")
    return sc


def index_primer(which):
    if which=="i5":
        return Construct([Segment("P5 arm", INDEX_I5_PREFIX, "p5"),
            Segment("i5", "N"*10, "cbc", placeholder=True, length_bp=10, feature=I5_FEATURE),
            Segment("i5 3′ footprint", INDEX_I5_SUFFIX, "r1")], name="TT i5 primer")
    return Construct([Segment("P7 arm", INDEX_I7_PREFIX, "p7"),
        Segment("i7", "N"*10, "cbc", placeholder=True, length_bp=10, feature=I7_FEATURE),
        Segment("i7 3′ footprint", INDEX_I7_SUFFIX, "r2")], name="TT i7 primer")


def _index_copy(graph, key, template, primer, polymerase, footprint, label, scope, *, duplex=None):
    geometry = PrimerExtension(template.chemical_state, primer.state, footprint, scope)
    copy = geometry.product(label)
    state = duplex if duplex is not None else molecule(label, tuple(replace(s, inferred=True) for s in copy))
    product = graph.product(key + "_product", label, MaterialKind.MOLECULAR,
                            state=state, chemical_state=copy)
    graph.react(key, label, StepKind.EXTENSION,
                ((template, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (product,), geometry=geometry)
    return product


def _index_amplification(graph, native, forward, reverse, polymerase, cdna_yield):
    location = "CG000239 Rev F §4.5 and Appendix p71"
    denaturation = graph.input("index_heat", "Initial 98 °C for 45 s in the sample-index PCR",
                               MaterialKind.CONDITION, source=location)
    strands = []
    for side, label in (("top", "long Read 2 arm"), ("bottom", "short adapter arm")):
        con = Construct(native.state.strands[side].segs, name=f"Native strand with {label}")
        strands.append(graph.product("index_" + side, con.name, MaterialKind.MOLECULAR,
                                      state=molecule(con.name, tuple(con)), chemical_state=con))
    top, bottom = strands
    graph.react("index_denature", "Denature the native fork in the sample-index PCR", StepKind.STRAND_SEPARATION,
                ((native, InputRole.TEMPLATE), (denaturation, InputRole.CONDITION)), strands)
    short_copy = _index_copy(graph, "index_i5_short", bottom, forward, polymerase, 13,
                             "INFERRED — first i5 copy ends at the short adapter stem",
                             location + " supports 13 paired bases at the i5 primer's 3′ end.")
    if revcomp(INDEX_I7_SUFFIX) in short_copy.chemical_state.top():
        raise ValueError("The starter copied from the short arm must lack the full i7 footprint")
    graph.mark_terminal(Terminal(short_copy.id, Disposition.UNRESOLVED,
                      "Its 3′ end lacks the full i7 primer site, so the model copies it no further; the guide does not describe this by-product."))
    first_i7 = _index_copy(graph, "index_i7_first", top, reverse, polymerase, len(INDEX_I7_SUFFIX),
                           "INFERRED — i7 copies the native long-arm strand",
                           location + " gives the full i7 footprint on the native long-arm strand.")
    full_i5 = _index_copy(graph, "index_i5_second", first_i7, forward, polymerase, 13,
                          "INFERRED — i5 copies the i7-extended strand",
                          location + " gives the shared 13-base i5 footprint; copying now retains the i7 tail.")
    duplex = Scene.duplex(list(FINAL_LIBRARY), label="Rev F indexed product pattern")
    full_i7 = _index_copy(graph, "index_i7_complete", full_i5, reverse, polymerase, len(INDEX_I7_SUFFIX),
                          "INFERRED — i7 copies the fully indexed top strand",
                          location + " gives the i7 footprint retained on the copied strand.", duplex=duplex)
    for actual, expected in ((full_i5.chemical_state, duplex.strands["top"].segs),
                             (full_i7.chemical_state, duplex.strands["bottom"].segs)):
        if not PrimerExtension.matches_reference(actual, Construct(expected)):
            raise ValueError("The derived indexed strand must retain the Rev F p71 product sequence and feature positions")
    indexed = graph.product("visium_amplified", "sample-indexed Visium PCR product",
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("visium_pcr", "Amplify the indexed duplex in the same thermal program", StepKind.PCR,
                ((full_i7, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (cdna_yield, InputRole.CONDITION)), (indexed,),
                geometry=PCRGeometry.exact(
                    Construct(full_i7.state.strands["top"].segs, name="Derived indexed duplex top strand"),
                    PCRPrimer(forward.label, forward.state.top(), 13),
                    PCRPrimer(reverse.label, reverse.state.top(), len(INDEX_I7_SUFFIX)),
                    statement=location + " supports inward primer binding on the derived indexed duplex."))
    graph.annotate(DetailView(short_copy.id, "First copy from the short adapter strand",
                       "INFERRED — i5 installs its tail on this strand. The copied short adapter stem lacks the full i7 footprint, so no primer in the mix can copy this strand to completion."))
    return indexed


def final_library():
    con = Construct([Segment("P5", il.P5, "p5"),
        Segment("i5", "N"*10, "cbc", placeholder=True, length_bp=10, feature=I5_FEATURE),
        Segment("Read 1 arm", il.TRUSEQ_READ1, "r1"), *capture_parts()[1:], Segment("captured cDNA", "X"*24, placeholder=True, note="Variable transcript; glyph count is drawing width, not length"),
        Segment("dA junction", "A"), Segment("Read 2 arm", ADAPTER_TOP, "r2"),
        Segment("i7 reverse complement", "N"*10, "cbc", placeholder=True, length_bp=10, feature=I7_FEATURE),
        Segment("P7 reverse complement", il.P7_RC, "p7")], name="CG000239 Rev F indexed Visium library")
    problems = sp.verify(con, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS))
    if problems: raise ValueError("invalid source Visium library: "+"; ".join(problems))
    return con

FINAL_LIBRARY = final_library()
FINAL_CAPTION = "Rev F Appendix p71 indexed library pattern; the pre-index molecule lacks its P5/P7/index additions."


def oligos():
    return [oligo("slide capture primer pattern", capture_parts()),
        "template-switch oligo: 5′-"+TSO+"-3′",
        oligo("second-strand/cDNA PCR reverse", [Segment("primer", SECOND_STRAND_PRIMER)]),
        oligo("cDNA PCR forward", [Segment("primer", CDNA_PCR_FORWARD)]),
        oligo("ligation adapter top", [Segment("adapter", ADAPTER_TOP)]),
        oligo("ligation adapter bottom, ordering orientation", [Segment("adapter", ADAPTER_BOTTOM)]),
        oligo("TT i5 primer", list(index_primer("i5"))), oligo("TT i7 primer", list(index_primer("i7")))]


def _cleanup(g, key, template, label, *, final=False, double=False):
    if double:
        first_beads = g.input(key + "_first_beads", "SPRIselect for the first cut",
                              MaterialKind.SELECTION, source=SOURCE)
        transferred = g.product(key + "_supernatant", "Transferred first-cut supernatant",
                                MaterialKind.MOLECULAR, state=template.state,
                                chemical_state=template.chemical_state)
        pellet = g.product(key + "_large", "First-cut beads left behind", MaterialKind.WASTE)
        g.react(key + "_first_cut", "Transfer the first-cut supernatant", StepKind.CLEANUP,
                ((template, InputRole.TEMPLATE), (first_beads, InputRole.SELECTION)),
                (transferred, pellet), changes_molecule=False)
        g.discard(pellet, "Left behind during the first supernatant transfer.")
        g.declare_reviewed_scope((first_beads.id, key + "_first_cut"), SOURCE)
        template = transferred
    beads = g.input(key + "_beads", "SPRIselect for the second cut" if double else label,
                    MaterialKind.SELECTION, source=SOURCE)
    kept = g.product(key + "_product", label + " retained cDNA",
                     MaterialKind.LIBRARY if final else MaterialKind.MOLECULAR,
                     state=template.state, chemical_state=template.chemical_state)
    waste = g.product(key + "_small", "Removed supernatant and washes", MaterialKind.WASTE)
    g.react(key, label, StepKind.CLEANUP,
            ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (kept, waste), changes_molecule=False)
    g.discard(waste, "Removed while the retained beads are washed and the DNA is eluted.")
    return kept


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    tissue=g.input("tissue","imaged tissue section",MaterialKind.BIOLOGICAL,state=molecule("tissue",(role("local poly(A) RNA"),)),primary=True)
    permeabilization=g.input("permeabilization","Rev F tissue permeabilization",MaterialKind.CONDITION)
    released=g.product("released_rna","locally released RNA",MaterialKind.MOLECULAR,state=molecule("RNA",(role("transcript"),role("poly(A)"))))
    g.react("permeabilize","Permeabilize tissue over the array",StepKind.EXTRACTION,((tissue,InputRole.TEMPLATE),(permeabilization,InputRole.CONDITION)),(released,))
    surface=g.input("surface_oligo","Slide capture primer, attached at its Read 1 end (10x does not disclose the attachment chemistry)",MaterialKind.OLIGO,
                    state=molecule("capture primer",tuple(capture_parts())),source=SOURCE+" Appendix p70")
    tso=g.input("tso","PN-3000228 template-switch oligo",MaterialKind.OLIGO,state=tso_state(),source=SOURCE+" Appendix p70")
    rt=g.input("rt","on-slide reverse transcription mix",MaterialKind.CATALYST)
    first_state=molecule("first-strand cDNA on slide",tuple(full_cdna_parts()))
    first=g.product("surface_cdna","single-stranded spatially barcoded cDNA",MaterialKind.MOLECULAR,state=first_state)
    g.react("reverse_transcribe","Reverse-transcribe and template-switch on the slide",StepKind.REVERSE_TRANSCRIPTION,
            ((released,InputRole.TEMPLATE),(surface,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(first,))
    second_primer=g.input("second_primer","PN-2000217 second-strand primer",MaterialKind.OLIGO,state=printed("second-strand primer",("primer",SECOND_STRAND_PRIMER)),source=SOURCE+" Appendix p70")
    second_pol=g.input("second_polymerase","Second Strand Enzyme; 65 °C15 min",MaterialKind.CATALYST)
    duplex_state=Scene.duplex(full_cdna_parts())
    duplex=g.product("surface_duplex","double-stranded cDNA on slide",MaterialKind.MOLECULAR,state=duplex_state)
    g.react("second_strand","Synthesize the second cDNA strand on the slide",StepKind.EXTENSION,
            ((first,InputRole.TEMPLATE),(second_primer,InputRole.STRUCTURAL),(second_pol,InputRole.CATALYST)),(duplex,))
    koh=g.input("koh","0.08 M KOH10 minRT; transfer into1 M Tris pH7.0",MaterialKind.CONDITION)
    second_reference = Construct(reversed_parts(full_cdna_parts(), inferred=True),
                                 name="Inferred released second strand")
    second_state=molecule("INFERRED released second strand",tuple(second_reference))
    cdna=g.product("released_cdna","INFERRED second-strand cDNA transferred from slide",MaterialKind.MOLECULAR,
                   state=second_state,inferred=True,source=SOURCE+" Step2.2 transfer; overview figure draws the capture strand on the slide, so the transferred strand is inferred to be the second strand")
    residue=g.product("slide_residue","discarded slide and retained material",MaterialKind.WASTE)
    g.react("denature","INFERRED released strand — denature and transfer cDNA",StepKind.STRAND_SEPARATION,
            ((duplex,InputRole.TEMPLATE),(koh,InputRole.CONDITION)),(cdna,residue))
    g.discard(residue,"Step2.2h permits discarding slide/cassette after transfer; exact retained strand chemistry unresolved")
    aliquoting=g.input("qpcr_aliquot_condition","Step3.1:1 µL qPCR aliquot; ~35 µL retained for amplification",MaterialKind.CONDITION)
    main=g.product("main_cdna","cDNA retained for production amplification",MaterialKind.MOLECULAR,state=cdna.state)
    qc=g.product("qpcr_aliquot","qPCR aliquot for Cq determination",MaterialKind.MOLECULAR,state=cdna.state)
    g.react("qpcr_sampling","Take the source qPCR aliquot",StepKind.SAMPLING,((cdna,InputRole.TEMPLATE),(aliquoting,InputRole.CONDITION)),(main,qc),changes_molecule=False)
    primer_source = SOURCE + " Steps 3.1–3.2 and Appendix p70"
    primer_supply = g.input("cdna_primer_mix","PN-2000089 cDNA primer stock",
                            MaterialKind.MOLECULAR,source=primer_source)
    qc_primers = g.product("qc_cdna_primer_mix","cDNA primer mix contribution for analytical qPCR",
                           MaterialKind.MOLECULAR)
    wta_primers = g.product("wta_cdna_primer_mix","15 µL cDNA primer mix contribution for production",
                            MaterialKind.MOLECULAR)
    g.react("allocate_cdna_primers","Take separate contributions from the cDNA primer stock",
            StepKind.SPLIT,((primer_supply,InputRole.TEMPLATE),),(qc_primers,wta_primers),
            changes_molecule=False,source=primer_source)
    wf_state = printed("forward",("primer",CDNA_PCR_FORWARD))
    wr_state = printed("reverse",("primer",CDNA_PCR_REVERSE))
    def cdna_primer_components(key, stock, label):
        f = g.product(key+"_forward", "Forward cDNA primer in "+label,
                      MaterialKind.OLIGO,state=wf_state)
        r = g.product(key+"_reverse", "Reverse cDNA primer in "+label,
                      MaterialKind.OLIGO,state=wr_state)
        g.react(key+"_primer_components","Identify the two co-present primer species in "+label,
                StepKind.GENERIC,((stock,InputRole.TEMPLATE),),(f,r),
                changes_molecule=False,source=primer_source)
        return f,r

    af,ar = cdna_primer_components("qc",qc_primers,"the analytical PCR")
    wta_source = SOURCE + " Step 3.2a–d"
    amp_mix = g.input("wta_amp_mix", "50 µL Amp Mix (PN-2000047 or PN-2000103)",
                      MaterialKind.MOLECULAR, source=wta_source)
    prepared_mix = g.product("wta_prepared_mix", "65 µL prepared cDNA amplification mix",
                             MaterialKind.MOLECULAR)
    g.react("prepare_wta_mix", "Combine Amp Mix with 15 µL production primer stock on ice",
            StepKind.GENERIC, ((amp_mix,InputRole.TEMPLATE),(wta_primers,InputRole.STRUCTURAL)),
            (prepared_mix,),changes_molecule=False,source=wta_source)
    wf,wr = cdna_primer_components("wta",prepared_mix,"the prepared production mix")
    wp = g.product("wta_polymerase", "Polymerase activity carried in the same production mix",
                   MaterialKind.CATALYST)
    g.react("wta_amp_components", "Identify polymerase activity within the production mix",
            StepKind.GENERIC, ((prepared_mix,InputRole.TEMPLATE),),(wp,),
            changes_molecule=False,source=wta_source)
    g.declare_reviewed_scope((primer_supply.id,"allocate_cdna_primers","qc_primer_components"),
                             primer_source)
    g.declare_reviewed_scope((amp_mix.id,"prepare_wta_mix","wta_primer_components",
                              "wta_amp_components"),wta_source)
    first_copy = PrimerExtension(
        second_reference, wf.state, len(CDNA_PCR_FORWARD),
        "The printed forward primer has a full contact on the modeled released "
        "second strand. This contact applies to both the qPCR aliquot and the production PCR "
        "if the recovered strand has the orientation shown.")
    g.annotate(DetailView(
        "qpcr_sampling", "INFERRED — first PCR primer contact on the modeled transferred strand",
        first_copy.statement, state=first_copy.rows()))
    qpcr_mix = g.input("qpcr_mix", "KAPA SYBR FAST qPCR Master Mix", MaterialKind.CATALYST,
                       source=SOURCE + " Step 3.1")
    qpcr_water = g.input("qpcr_water", "Nuclease-free water in the analytical master mix",
                         MaterialKind.CONDITION, source=SOURCE + " Step 3.1a")
    qpcr_source = "10x CG000239 Rev F §3.1a–e, analytical qPCR"
    qpcr_program = g.input(
        "qpcr_program", "98 °C for 3 min, then 25 cycles of 98 °C for 5 s and 63 °C "
        "for 30 s. Read fluorescence during the 63 °C step.",
        MaterialKind.CONDITION, source=qpcr_source,
    )
    qpcr_allocation = g.input("qpcr_allocation", "1 µL cDNA with 9 µL analytical mix per well",
                              MaterialKind.CONDITION, source=qpcr_source)
    g.declare_reviewed_scope((qpcr_program.id, qpcr_allocation.id), qpcr_source)
    qpcr_product = g.product("qpcr_product", "Amplified analytical aliquot", MaterialKind.MOLECULAR)
    g.react("qpcr_amplify", "Amplify the separate aliquot for 25 cycles and measure Cq", StepKind.PCR,
            ((qc, InputRole.TEMPLATE), (af, InputRole.STRUCTURAL), (ar, InputRole.STRUCTURAL),
             (qpcr_mix, InputRole.CATALYST), (qpcr_water, InputRole.CONDITION),
             (qpcr_program, InputRole.CONDITION), (qpcr_allocation, InputRole.CONDITION)), (qpcr_product,), source=SOURCE + " Step 3.1",
            geometry=PCRGeometry.unavailable(
                qc.state, reason="The guide gives the same PN-2000089 primer mix for this assay. "
                                 "The first-copy contact on the inferred released strand is shown with the sampling step."))
    assessed = g.product("qpcr_assessment", "Analytical qPCR readout", MaterialKind.QC)
    cycles = g.product("wta_cycle_count", "Production cycle count from the rounded Cq",
                       MaterialKind.CONDITION)
    g.react("qpcr_cycle_choice", "Use the rounded Cq to set production cycles", StepKind.GENERIC,
            ((qpcr_product, InputRole.TEMPLATE),), (assessed, cycles),
            changes_molecule=False, source=SOURCE + " Steps 3.1–3.2")
    g.mark_terminal(Terminal(assessed.id, Disposition.QC, "Analytical qPCR material from the sampled cDNA."))
    programme = g.input("wta_programme",
                        "Rev F cDNA PCR programme in a nominal 100 µL reaction (~35 µL cDNA with 65 µL amplification mix)",
                        MaterialKind.CONDITION, source=wta_source)
    amp=g.product("amplified","amplified double-stranded spatial cDNA",MaterialKind.MOLECULAR,state=duplex_state,chemical_state={"stage":"amplified_full_length_cdna","polymer":"DNA","strandedness":"duplex_pattern","fragmented":False,"spatial_barcode_nt":16,"umi_nt":12,"sample_index_present":False})
    g.react("wta","Amplify the retained cDNA with the prepared amplification mix",StepKind.PCR,
            ((main,InputRole.TEMPLATE),(wf,InputRole.STRUCTURAL),(wr,InputRole.STRUCTURAL),(wp,InputRole.CATALYST),(cycles,InputRole.CONDITION),
             (programme,InputRole.CONDITION)),(amp,),source=wta_source,
            geometry=StrandPCRGeometry(main.state,(PCRStrandContact("molecule",wf.id,wf.state,len(CDNA_PCR_FORWARD)),),
                "INFERRED: the forward primer pairs with the 3′ partial Read 1 complement of the transferred "
                "second strand; the reverse primer then pairs with the copy of the TSO end, giving the printed duplex.",
                template_id=main.id))
    g.declare_reviewed_scope((programme.id, "wta"), wta_source)
    clean=_cleanup(g,"cdna_cleanup",amp,"Step3.3 SPRIselect cleanup")
    cdna_qc_source = "10x CG000239 Rev F §3.4 and §§4.1, 4.5"
    assay = g.product("amplified_cdna_qc", "1 µL amplified cDNA analytical aliquot",
                      MaterialKind.QC, state=clean.state)
    stock = g.product("amplified_cdna_stock", "Recovered cDNA remaining after QC sampling",
                      MaterialKind.MOLECULAR, state=clean.state, chemical_state=clean.chemical_state)
    g.react("sample_amplified_cdna", "Reserve the separate amplified-cDNA assay aliquot",
            StepKind.SPLIT, ((clean, InputRole.TEMPLATE),), (assay,stock),
            changes_molecule=False, source=cdna_qc_source)
    sizing = g.input("cdna_sizing_chip", "Agilent Bioanalyzer High Sensitivity chip",
                     MaterialKind.CONDITION, source=cdna_qc_source)
    assayed = g.product("assayed_amplified_cdna", "Assayed cDNA sample", MaterialKind.QC)
    cdna_yield = g.product("measured_cdna_yield", "Measured amplified cDNA yield for selecting index PCR cycles",
                           MaterialKind.CONDITION)
    g.react("measure_amplified_cdna", "Measure size and concentration on the separate cDNA aliquot",
            StepKind.GENERIC, ((assay, InputRole.TEMPLATE),(sizing, InputRole.CONDITION)),
            (assayed,cdna_yield), changes_molecule=False, source=cdna_qc_source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent cDNA quality assessment."))
    fragmentation_input = g.product("cdna_fragmentation_input", "10 µL of amplified cDNA for fragmentation",
                                    MaterialKind.MOLECULAR, state=stock.state)
    saved = g.product("remaining_amplified_cdna", "Untransferred amplified cDNA",
                      MaterialKind.MOLECULAR, state=stock.state)
    g.react("allocate_cdna_fragmentation", "Withdraw the fixed production cDNA volume",
            StepKind.SPLIT, ((stock, InputRole.TEMPLATE),), (fragmentation_input,saved),
            changes_molecule=False, source=cdna_qc_source)
    g.mark_terminal(Terminal(saved.id, Disposition.STORED, "The guide permits storage of the remainder."))
    g.declare_reviewed_scope(("sample_amplified_cdna", sizing.id, "measure_amplified_cdna",
                              "allocate_cdna_fragmentation"), cdna_qc_source)
    fragmentase=g.input("fragmentation","Step4.1 Fragmentation Mix/Enzyme",MaterialKind.CATALYST)
    fragments=g.product("fragments","fragmented cDNA population (end classes unresolved)",MaterialKind.MOLECULAR,
                         state=molecule("fragment population",(role("variable cDNA fragments; barcode-retention classes not reconstructed"),)))
    g.react("fragment","Fragment amplified cDNA",StepKind.FRAGMENTATION,((fragmentation_input,InputRole.TEMPLATE),(fragmentase,InputRole.CATALYST)),(fragments,))
    endmix=g.input("endprep","Step4.1 end-repair/A-tailing components in same tube",MaterialKind.CATALYST)
    da_view = Scene()
    body = Segment("Variable cDNA duplex interval", "N" * 12, placeholder=True)
    da_view.strand("top", [body, Segment("top dA", "A")], label="Representative dA-tailed duplex")
    other = replace(body, name="Complementary cDNA interval")
    da_view.anneal("bottom", [other, Segment("bottom dA", "A")], to="top",
                   pair=(other.name, body.name))
    da_view.ligation_end("top", "top dA", kind="cohesive", polarity="3-prime", owner="substrate")
    da_view.ligation_end("bottom", "bottom dA", kind="cohesive", polarity="3-prime", owner="substrate")
    tailed=g.product("tailed","end-repaired dA-tailed fragments",MaterialKind.MOLECULAR,
                      state=da_view)
    g.react("end_prep","End-repair and A-tail in the Step4.1 reaction",StepKind.END_REPAIR,((fragments,InputRole.TEMPLATE),(endmix,InputRole.CATALYST)),(tailed,))
    sized=_cleanup(g,"frag_size_select",tailed,"Recover end-prepared cDNA from the second bead cut (§4.2)",double=True)
    adapter=g.input("adapter","PN-2000094 top/bottom adapter",MaterialKind.ADAPTER,state=adapter_scene(),source=SOURCE+" Appendix p71")
    ligase=g.input("ligase","Step4.3 DNA ligase",MaterialKind.CATALYST)
    adapted=g.product("adapted","source barcode-bearing adapter-ligated precursor (no sample indexes)",MaterialKind.MOLECULAR,state=pre_index_scene())
    g.react("ligate","Ligate source adapters; show barcode-bearing precursor",StepKind.LIGATION,
            ((sized,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(adapted,),
            geometry=AdapterLigationGeometry.known("cohesive",adapter.state,sized.state,statement="RevF Appendix p71 prints the3′T adapter and ligated product. Fragment-class fates remain unresolved."))
    ligclean=_cleanup(g,"ligation_cleanup",adapted,"Step4.4 post-ligation SPRIselect cleanup")
    index_source = SOURCE + " §4.5 and Appendix p71"
    index_well = g.input("visium_index_well", "One PN-1000215 Dual Index TT Set A well",
                         MaterialKind.MOLECULAR, source=index_source)
    forward = g.product("visium_forward", "i5 primer component from the selected well",
                        MaterialKind.OLIGO, state=index_primer("i5"))
    reverse = g.product("visium_reverse", "i7 primer component from the same well",
                        MaterialKind.OLIGO, state=index_primer("i7"))
    g.react("inventory_visium_index", "Identify the paired primer contributions of one TT Set A well",
            StepKind.GENERIC, ((index_well, InputRole.TEMPLATE),), (forward, reverse),
            changes_molecule=False, source=index_source)
    pol=g.input("visium_polymerase","Step4.5 Amp Mix; cycles input-dependent per guide table",MaterialKind.CATALYST)
    indexed=_index_amplification(g,ligclean,forward,reverse,pol,cdna_yield)
    library=_cleanup(g,"index_size_select",indexed,"Recover the indexed library from the second bead cut (§4.6)",final=True,double=True)
    kapa_source = "Roche KAPA Library Quantification KR0405 v8.17 (January 2017), pp. 1–2, KK4824."
    premix = g.input("kapa_primer_premix", "KK4824 Library Quantification Primer Premix",
                     MaterialKind.MOLECULAR, source=kapa_source)
    p5_sequence, p7_sequence = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS
    p5 = g.product("kapa_p5", "Primer 1 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 1", p5_sequence)]))
    p7 = g.product("kapa_p7", "Primer 2 in the KAPA premix", MaterialKind.OLIGO,
                   state=Construct([Segment("KAPA Primer 2", p7_sequence)]))
    g.react("inventory_kapa_primers", "Identify the two primer components in the supplied premix",
            StepKind.GENERIC, ((premix, InputRole.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=kapa_source)
    master_mix = g.input("kapa_master_mix", "KK4824 Universal SYBR FAST qPCR Master Mix",
                         MaterialKind.CATALYST, source=kapa_source)
    standards = g.input("kapa_calibration_standards", "KK4824 DNA standards for separate reference wells",
                        MaterialKind.MOLECULAR, source=kapa_source)
    standard_curve = g.product("kapa_standard_curve", "Separate calibration curve",
                               MaterialKind.CONDITION)
    analyzed_standards = g.product("kapa_assayed_standards", "Assayed KAPA standards", MaterialKind.QC)
    g.react("kapa_calibration", "Obtain the standard curve from the independent reference wells",
            StepKind.GENERIC, ((standards, InputRole.TEMPLATE),), (standard_curve, analyzed_standards),
            changes_molecule=False, source=kapa_source)
    g.mark_terminal(Terminal(analyzed_standards.id, Disposition.QC, "Independent reference wells."))
    g.declare_reviewed_scope((premix.id, "inventory_kapa_primers", master_mix.id, standards.id,
                              "kapa_calibration"), kapa_source)
    qc_source = SOURCE + " §4.7 and Appendix, Post Library Construction Quantification"
    sizing = g.product("final_sizing_aliquot", "1 µL of 1:10 diluted library for Bioanalyzer sizing",
                       MaterialKind.QC, state=library.state)
    assay = g.product("final_quantification_aliquot", "2 µL library stock for KAPA qPCR quantification",
                      MaterialKind.QC, state=library.state)
    retained = g.product("retained_sequencing_library", "Indexed library retained for sequencing",
                         MaterialKind.LIBRARY, state=library.state)
    g.react("final_library_qc", "Allocate indexed library material for sizing and quantification",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (sizing, assay, retained),
            changes_molecule=False, source=qc_source)
    fragment_assay = g.input("library_sizing_assay", "Agilent Bioanalyzer High Sensitivity DNA chip",
                             MaterialKind.CONDITION, source=qc_source)
    sized = g.product("final_sizing_measured", "Assayed size aliquot", MaterialKind.QC)
    fragment_size = g.product("average_fragment_size", "Mean fragment size from the trace",
                              MaterialKind.CONDITION)
    g.react("measure_final_fragment_size", "Measure the average library fragment size",
            StepKind.GENERIC, ((sizing, InputRole.TEMPLATE), (fragment_assay, InputRole.CONDITION)),
            (sized, fragment_size), source=qc_source, changes_molecule=False)
    g.mark_terminal(Terminal(sized.id, Disposition.QC, "Independent analytical aliquot."))
    diluent = g.input("library_quantification_water", "Deionized water for analytical dilution",
                      MaterialKind.CONDITION, source=qc_source)
    diluted = g.product("diluted_library_quantification_sample", "Diluted library aliquot for KAPA qPCR",
                        MaterialKind.QC, state=assay.state)
    g.react("dilute_library_quantification", "Dilute the withdrawn sample for the KAPA reference range",
            StepKind.GENERIC, ((assay, InputRole.TEMPLATE), (diluent, InputRole.CONDITION)),
            (diluted,), changes_molecule=False, source=qc_source)
    amplified_qc = g.product("kapa_qpcr_product", "Amplified analytical aliquot",
                             MaterialKind.MOLECULAR, state=diluted.state)
    g.react("library_quantification_pcr", "Amplify the separate library aliquot for quantification",
            StepKind.PCR, ((diluted, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                           (p7, InputRole.STRUCTURAL), (master_mix, InputRole.CATALYST)),
            (amplified_qc,), geometry=PCRGeometry.exact(
                diluted.state, PCRPrimer("KAPA Primer 1", p5_sequence),
                PCRPrimer("KAPA Primer 2", p7_sequence),
                statement="Both KK4824 primer components match the represented P5 and P7 ends."),
            relations=(MolecularRelation.PCR_PRODUCT,),
            source=qc_source)
    measured = g.product("kapa_measured_qc", "Analyzed KAPA qPCR aliquot", MaterialKind.QC)
    g.react("measure_library_concentration", "Estimate concentration against the separate standard curve",
            StepKind.GENERIC, ((amplified_qc, InputRole.TEMPLATE), (standard_curve, InputRole.CONDITION),
                               (fragment_size, InputRole.CONDITION)),
            (measured,), changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Independent analytical material."))
    g.annotate(Highlight("measure_library_concentration", "Fragment size used for library quantification",
                         "Rev F uses the mean fragment size from the Bioanalyzer trace as the insert size. "
                         "The retained indexed library remains separate from the analyzed aliquots."))
    g.declare_reviewed_scope(("library_quantification_pcr", "measure_library_concentration",
                              "final_library_qc", "measure_final_fragment_size", fragment_assay.id,
                              retained.id, diluent.id, "dilute_library_quantification"), qc_source)
    g.sequence(retained, SequencingPlan(library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=tuple(p.role for p in SEQ_PRIMERS), read_lengths=READ_LENGTHS,
        limitation="Rev F permits pools based on tissue-covered spots and required per-spot read depth. "
                   "Samples with the same index require separate flow-cell lanes."))
    g.declare_reviewed_scope(("tissue","permeabilization","permeabilize","surface_oligo","tso","rt","reverse_transcribe",
        "second_primer","second_polymerase","second_strand","koh","denature","qpcr_aliquot_condition","qpcr_sampling","qpcr_mix","qpcr_water","qpcr_amplify","qpcr_cycle_choice","wta_cycle_count","wta_forward","wta_reverse",
        "cdna_cleanup_beads","cdna_cleanup","fragmentation","fragment","endprep","end_prep","frag_size_select_beads","frag_size_select",
        "adapter","ligase","ligate","ligation_cleanup_beads","ligation_cleanup","visium_index_well","inventory_visium_index","visium_forward","visium_reverse","visium_polymerase",
        "index_heat","index_denature","index_i5_short","index_i7_first","index_i5_second","index_i7_complete","visium_pcr",
        "index_size_select_beads","index_size_select","index_size_select_product"),SOURCE)
    g.annotate(DetailView("reverse_transcribe","Slide-primer docking","Sequence pattern is printed; the overview figure draws its Read 1 end on the slide. 10x does not disclose the attachment chemistry.",state=capture_scene()))
    g.require_publishable()
    export_material(g,'full_length_cdna_rev_f',clean,protocol='10x-visium-spatial-gene-expression',version='CG000239 Rev F',page='visium.html',source=SOURCE+' Step3.3, Appendix p70',limitation='Source-printed amplified duplex pattern before fragmentation. Native released-strand/PCR geometry is unresolved; spot/UMI/transcript members vary. This Rev F export is not substituted for the Rev A preparation cited by Spatial VDJ.')
    return g


# Separately source-owned older intermediate, not a revision override on Rev F.
from visium_rev_a import full_length_export as rev_a_export
from protocol_views import export_section
from chemdraw import workflow_from_protocol_graph,workflow_panel
_rev_a=rev_a_export()
TOPOLOGY_PANELS=(("Earlier Visium revision used by Spatial VDJ",
    '<p><a href="../spatial-vdj__10.1126+science.adf8486/spatial-vdj.html">Engblom Spatial VDJ</a> cites CG000239 Rev A. Its full-length cDNA is exposed below from an independent Rev A declaration; it is not taken from the Rev F indexed library above.</p>'
    +export_section(_rev_a)
    +'<details><summary>Rev A cDNA amplification and cleanup</summary>'
    +workflow_panel(workflow_from_protocol_graph(_rev_a.graph,_rev_a.reference.material),cls='long')+'</details>'),)

ADDITIONAL_MATERIAL_EXPORTS=(_rev_a,)
