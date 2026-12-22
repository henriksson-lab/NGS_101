"""TruSeq Stranded mRNA v00 owns its workflow and conditional CD endpoint."""
from dataclasses import replace

import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature
from endprep import dA_tail_only, dA_tailed_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import role

TITLE = "TruSeq Stranded mRNA"
NOTES = "01_truseq_stranded_mrna.html"
GUIDE_URL = "https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-stranded-mrna-workflow/truseq-stranded-mrna-workflow-reference-1000000040498-00.pdf"
SOURCE = f'Illumina <a href="{GUIDE_URL}">TruSeq Stranded mRNA Reference Guide 1000000040498 v00</a> (October 2017).'
SUMMARY = ("Two rounds of poly(A) capture precede random-primed first-strand synthesis, "
           "dUTP-marked second-strand synthesis, dA-tailing, indexed-adapter ligation and selective PCR.")
CAVEAT = ("The workflow follows the standard HS handling branch, omitting optional inline DNA controls. "
           "INFERRED — the ligated precursor and final duplex use a source-compatible RNA combinatorial-dual (CD) reference, "
          "using the later official Adapter Sequences v22 templates. It does not establish a particular 2017 adapter revision or D-index pair. "
          "The PCR Primer Cocktail strands are drawn as the standard P5/P7 amplification primers, inferred; "
          "the guide does not print them. The guide delegates cluster generation and read cycles to the "
          "instrument guide, so this page selects no instrument or index-2 workflow.")
# TruSeq PCR Primer Cocktail (PPC): standard Illumina P5/P7 amplification primers,
# inferred vendor chemistry (2026-12-20 rule); the v00 guide names PPC without bases.
PPC_P5 = Construct((Segment("PPC P5 primer", il.P5[:20], "p5", inferred=True),),
                   name="Inferred PPC P5 primer")
PPC_P7 = Construct((Segment("PPC P7 primer", il.P7[:21], "p7", inferred=True),),
                   name="Inferred PPC P7 primer")
PCR_CYCLES = 15
SEQ_PRIMERS = ()
READ_SPECS = (
    sp.read_spec("Read 1", None, "Antisense to the original RNA; length set by the chosen run.", "undetermined"),
    sp.read_spec("Read 2", None, "Sense to the original RNA in a paired-end run.", "undetermined"),
    sp.read_spec("Index 1 (i7)", None, "8-nt CD i7 index of the chosen D7xx adapter.", "undetermined"),
    sp.read_spec("Index 2 (i5)", None, "8-nt CD i5 index of the chosen D5xx adapter; read orientation depends on the instrument.", "undetermined"),
)
SEQUENCING_ENDING = ("The v00 guide defines Read 1 as antisense and Read 2 as sense. It delegates cluster generation to the selected instrument guide. "
                     "No acquisition mask or universal index-2 primer is assigned here; source-compatible adapter sites do not prove an acquired run.")
SEQUENCING_UNAVAILABLE = ("The reference guide delegates sequencing to the instrument guides, so this page "
                          "selects no instrument, run or sequencing-primer set.")


def state(name, *parts):
    return Construct([role(p) for p in parts], name=name)


def cd_library(*, inferred=True):
    """Positive v22 CD templates; historical reagent assignment is conditional."""
    return Construct([
        Segment("P5", il.P5, "p5", inferred=inferred),
        role("i5 CD member", length_bp=8, inferred=inferred,
             molecular_feature=feature("sample_i5", "sample_index", "unknown")),
        Segment("Read 1 adapter arm", il.TRUSEQ_READ1, "r1", inferred=inferred),
        role("variable antisense-derived cDNA interval"),
        Segment("insert dA junction", "A"),
        Segment("i7 adapter arm", il.INDEX1_PRIMER, "r2", inferred=inferred),
        role("i7 CD member", length_bp=8, inferred=inferred,
             molecular_feature=feature("sample_i7", "sample_index", "unknown")),
        Segment("P7 reverse complement", il.P7_RC, "p7", inferred=inferred),
    ], name="conditional RNA CD library")


FINAL_LIBRARY = cd_library()
FINAL_CAPTION = ("INFERRED — RNA CD reference assembled from the official v22 adapter templates, with a variable cDNA interval. "
                 "Each library carries the indexes of its chosen D5xx/D7xx adapter; no fixed biological insert length is implied.")


def cd_ligated_precursor(insert):
    """Conditional CD fork geometry before selection against the dUTP strand."""
    stem_nt = 12
    i5_arm = il.TRUSEQ_READ1
    i7_arm = il.INDEX1_PRIMER

    def joined_strand(insert):
        return [
            Segment("P5 fork", il.P5, "p5", inferred=True),
            Segment("i5 member", "J" * 8, "cbc", placeholder=True, inferred=True,
                    feature=feature("sample_i5", "sample_index", "unknown")),
            Segment("unpaired Read 1 arm", i5_arm[:-(stem_nt + 1)], "r1", inferred=True),
            Segment("i5 stem and terminal T", i5_arm[-(stem_nt + 1):], inferred=True),
            insert, Segment("insert dA", "A"),
            Segment("i7 stem", i7_arm[:stem_nt], inferred=True),
            Segment("unpaired i7 arm", i7_arm[stem_nt:], "r2", inferred=True),
            Segment("i7 member", "I" * 8, "cbc", placeholder=True, inferred=True,
                    feature=feature("sample_i7", "sample_index", "unknown")),
            Segment("P7 complement fork", il.P7_RC, "p7", inferred=True),
        ]

    scene = Scene()
    scene.strand("antisense cDNA", joined_strand(replace(insert, name="antisense insert")),
                 label="INFERRED — ligated antisense-derived strand")
    scene.anneal("marked cDNA", joined_strand(replace(insert, name="marked insert", top=insert.top.lower())),
                 to="antisense cDNA", pair=("insert dA", "i5 stem and terminal T"), shift=stem_nt,
                 label="INFERRED — ligated dUTP-bearing strand",
                 unpaired=("P5 fork", "i5 member", "unpaired Read 1 arm",
                           "unpaired i7 arm", "i7 member", "P7 complement fork"))
    for strand, insert in (("antisense cDNA", "antisense insert"), ("marked cDNA", "marked insert")):
        scene.junction(strand, "i5 stem and terminal T", insert, "ligation")
        scene.junction(strand, "insert dA", "i7 stem", "ligation")
    return scene


def cd_adapter():
    """Inferred TruSeq CD forked adapter (Adapter Sequences v22 templates) with its 3′-T end."""
    stem_nt = 12
    i5_arm, i7_arm = il.TRUSEQ_READ1, il.INDEX1_PRIMER
    scene = Scene()
    scene.strand("i5 strand", [
        Segment("P5", il.P5, "p5", inferred=True),
        Segment("i5 member", "J" * 8, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_i5", "sample_index", "unknown")),
        Segment("unpaired Read 1 arm", i5_arm[:-(stem_nt + 1)], "r1", inferred=True),
        Segment("i5 stem", i5_arm[-(stem_nt + 1):-1], inferred=True),
        Segment("3-prime T", "T", inferred=True),
    ], label="INFERRED — TruSeq CD i5 adapter strand")
    scene.anneal("i7 strand", [
        Segment("i7 stem", i7_arm[:stem_nt], inferred=True),
        Segment("unpaired i7 arm", i7_arm[stem_nt:], "r2", inferred=True),
        Segment("i7 member", "I" * 8, "cbc", placeholder=True, inferred=True,
                feature=feature("sample_i7", "sample_index", "unknown")),
        Segment("P7 complement fork", il.P7_RC, "p7", inferred=True),
    ], to="i5 strand", pair=("i7 stem", "i5 stem"),
        unpaired=("unpaired i7 arm", "i7 member", "P7 complement fork"),
        label="INFERRED — TruSeq CD i7 adapter strand")
    scene.overhang("i5 strand", "3-prime T", polarity="3-prime", owner="adapter")
    return scene


def final_rows():
    unknown = tuple(s.name + "'" for s in FINAL_LIBRARY if s.is_role_token())
    sc = Scene.duplex(list(FINAL_LIBRARY), label=FINAL_LIBRARY.name, unpaired=unknown)
    sc.junction("top", "Read 1 adapter arm", "variable antisense-derived cDNA interval", "ligation boundary")
    sc.junction("top", "insert dA junction", "i7 adapter arm", "ligation boundary")
    return sc.rows()


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    reviewed = []
    def reagent(mid, label, kind, *, drawing=None):
        m = g.input(mid, label, kind, state=drawing); reviewed.append(mid); return m
    def product(mid, label, *, drawing=None, kind=MaterialKind.MOLECULAR):
        return g.product(mid, label, kind, state=drawing)
    def react(mid, label, kind, inputs, outputs, **kwargs):
        reviewed.append(mid); return g.react(mid, label, kind, inputs, outputs, **kwargs)
    def cleanup(mid, template, label, *, co_carried=()):
        beads = reagent(mid + "_beads", "AMPure XP beads / wash and elution", MaterialKind.SELECTION)
        clean = product(mid + "_clean", label, drawing=template.state)
        waste = product(mid + "_waste", "nonretained supernatant and washes; composition unassigned", kind=MaterialKind.WASTE)
        react(mid, "AMPure purification: " + label, StepKind.CLEANUP,
              ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
               *((population, InputRole.TEMPLATE) for population in co_carried)), (clean, waste))
        g.discard(waste, "The source discards nonretained supernatants/washes and elutes retained material; exact excluded species and complete removal are unassigned.")
        return clean

    rna = g.input("rna", "total RNA", MaterialKind.BIOLOGICAL,
                  state=state("total RNA", "variable RNA pool"), primary=True)
    reviewed.append("rna")
    beads = reagent("polyt_beads", "RNA Purification Beads (oligo-dT)", MaterialKind.SELECTION)
    selected_state = state("selected RNA", "variable poly(A)-containing RNA")
    first = product("first_polya_capture", "Bead-associated RNA after the first capture",
                    drawing=selected_state)
    rejected = product("selection_waste", "Initial capture supernatant and bead wash",
                       kind=MaterialKind.WASTE)
    react("select_polya", "Capture poly(A) RNA on oligo-dT beads and wash",
          StepKind.AFFINITY_CAPTURE,
          ((rna, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (first, rejected))
    g.discard(rejected, "Physical first-capture supernatant and wash.")
    elution = reagent("first_polya_elution", "ELB and the mRNA Elution 1 program",
                      MaterialKind.CONDITION)
    eluted = product("first_polya_eluate", "Eluted RNA in the original bead-containing well",
                     drawing=selected_state)
    react("elute_polya", "Elute the RNA in the original bead-containing well",
          StepKind.THERMAL_TREATMENT,
          ((first, InputRole.TEMPLATE), (elution, InputRole.CONDITION)), (eluted,))
    binding = reagent("polya_rebinding_buffer", "BBB added to the same bead suspension",
                      MaterialKind.SELECTION)
    selected = product("selected", "Bead-enriched RNA after the second capture", drawing=selected_state)
    second_waste = product("second_selection_waste", "Second capture supernatant and bead wash",
                           kind=MaterialKind.WASTE)
    react("recapture_polya", "Rebind the eluted RNA and wash the retained beads",
          StepKind.AFFINITY_CAPTURE,
          ((eluted, InputRole.TEMPLATE), (binding, InputRole.SELECTION)), (selected, second_waste))
    g.discard(second_waste, "Physical second-capture supernatant and wash.")
    condition = reagent("fragmentation", "FPF: divalent-cation fragmentation and priming, Elution 2-Frag-Prime 94 °C 8 min", MaterialKind.CONDITION)
    fragmented = product("fragmented", "fragmented selected RNA", drawing=state("fragmented RNA", "variable selected RNA fragments"))
    primer = product("rt_primer", "Random hexamer priming contribution carried with the FPF-treated RNA",
                     kind=MaterialKind.OLIGO)
    react("fragment", "Fragment and prime during the second elution", StepKind.FRAGMENTATION,
          ((selected, InputRole.TEMPLATE), (condition, InputRole.CONDITION)),
          (fragmented, primer))
    rt = reagent("rt", "SuperScript II with FSA / Actinomycin D; selected listed option; 25 °C 10 min, 42 °C 15 min, 70 °C 15 min", MaterialKind.CATALYST)
    first_state = Scene()
    first_state.strand("source RNA", [role("Fragmented poly(A)-selected RNA")],
                       label="Source RNA template during first-strand synthesis")
    first_state.strand("antisense cDNA", [role("First DNA strand copied from RNA")],
                       label="Antisense cDNA; primer position and hybrid extent unassigned")
    first = product("first", "first-strand cDNA / RNA mixture", drawing=first_state)
    react("reverse_transcribe", "Random-prime first-strand cDNA synthesis", StepKind.REVERSE_TRANSCRIPTION,
          ((fragmented, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (first,))
    smm = reagent("smm", "SMM: RNase H, DNA polymerase I and dUTP marking / end repair; 16 °C 1 h", MaterialKind.CATALYST)
    body = Segment("Variable marked cDNA interval", "XXXX...XXXX", placeholder=True)
    marked_state = Scene.duplex([body], mod5="p", mod3="OH",
                                label="Blunt phosphorylated cDNA; variable interior")
    marked_state.strands["top"].mod5 = "p"
    marked_state.strands["top"].mod3 = "OH"
    marked_state.note("bottom", "dUTP marks the second strand; individual positions are unassigned.")
    marked = product("marked", "blunt-ended, dUTP-marked cDNA duplex", drawing=marked_state)
    degraded = product("removed_rna", "RNA-template degradation products; subsequent recovery unassigned")
    react("second_strand", "Remove RNA and synthesize the dUTP-marked blunt second strand", StepKind.EXTENSION,
          ((first, InputRole.TEMPLATE), (smm, InputRole.CATALYST)), (marked, degraded))
    g.mark_terminal(Terminal(degraded.id, Disposition.UNRESOLVED,
        "RNA removal occurs during SMM synthesis; downstream cleanup is shown, but the specific degradation products and their individual recovery are unassigned."))
    clean = cleanup("clean_cdna", marked, "cleaned blunt cDNA")
    atl = reagent("atl", "ATL A-Tailing Mix; 37 °C 30 min, then 70 °C 5 min", MaterialKind.CATALYST)
    top, bottom = (clean.state.strands[name] for name in ("top", "bottom"))
    ends = dA_tail_only(
        Construct(top.segs, name="Cleaned blunt cDNA"),
        top_five_prime_phosphate=top.mod5 == "p",
        bottom_five_prime_phosphate=bottom.mod5 == "p",
    )
    tailed_state = dA_tailed_scene(ends)
    tailed_state.note("bottom", "Retained second strand with dUTP at unassigned positions.")
    tailed = product("tailed", "dA-tailed cDNA", drawing=tailed_state)
    react("tail", "Add one 3′ dA to blunt cDNA ends", StepKind.TAILING,
          ((clean, InputRole.TEMPLATE), (atl, InputRole.CATALYST)), (tailed,))
    adapter = reagent("adapter", "Inferred TruSeq RNA CD indexed adapter (one D5xx/D7xx pair per library)",
                      MaterialKind.ADAPTER, drawing=cd_adapter())
    ligase = reagent("ligase", "LIG Ligation Mix, 30 °C 10 min", MaterialKind.CATALYST)
    adapted = product("adapted", "indexed-adapter-ligated marked cDNA", drawing=cd_ligated_precursor(ends.insert.segments[0]))
    react("ligate", "INFERRED — ligate indexed CD reference adapters", StepKind.LIGATION,
          ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (adapted,),
          geometry=AdapterLigationGeometry.known("cohesive", tailed.state, adapter.state,
              statement="The v00 guide gives complementary single 3′-A substrate and 3′-T adapter ends. "
                        "The adapter bases follow the Illumina Adapter Sequences v22 TruSeq CD templates (inferred)."))
    stop = reagent("stl", "STL Stop Ligation Buffer added after ligation", MaterialKind.CONDITION)
    stopped = product("stopped_ligation", "Quenched adapter-ligation mixture", drawing=adapted.state)
    react("stop_ligation", "Stop the adapter ligation with STL", StepKind.QUENCHING,
          ((adapted, InputRole.TEMPLATE), (stop, InputRole.CONDITION)), (stopped,),
          changes_molecule=False)
    clean = cleanup("clean_ligation_1", stopped, "first-round purified ligated cDNA")
    clean = cleanup("clean_ligation_2", clean, "second-round purified ligated cDNA")
    transfer = reagent("pcr_aliquot_volume", "20 µL of cleared second-round eluate per PCR well",
                       MaterialKind.CONDITION)
    pcr_input = product("pcr_input", "Selected 20 µL of purified adapter-ligated DNA", drawing=clean.state)
    remainder = product("ligation_remainder", "Any untransferred second-round eluate", drawing=clean.state)
    react("sample_pcr_input", "Transfer the source aliquot into the PCR plate", StepKind.SAMPLING,
          ((clean, InputRole.TEMPLATE), (transfer, InputRole.CONDITION)), (pcr_input, remainder),
          changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "Any material outside the specified transfer has an unassigned fate."))
    ppc_stock = reagent("ppc_stock", "5 µL of PCR Primer Cocktail (PPC)", MaterialKind.MOLECULAR)
    ppc = product("ppc", "Inferred PPC P5 primer", kind=MaterialKind.OLIGO, drawing=PPC_P5)
    ppc_reverse = product("ppc_reverse", "Inferred PPC P7 primer", kind=MaterialKind.OLIGO,
                          drawing=PPC_P7)
    react("describe_ppc", "Represent the two priming roles in the supplied cocktail",
          StepKind.GENERIC, ((ppc_stock, InputRole.TEMPLATE),), (ppc, ppc_reverse),
          changes_molecule=False)
    pmm = reagent("pmm", "25 µL PCR Master Mix (PMM); its polymerase does not incorporate past dUTP", MaterialKind.CATALYST)
    pcr_program = reagent(
        "pcr_program",
        f"mRNA PCR program, 100 °C preheat lid, 98 °C for 30 s, then {PCR_CYCLES} cycles "
        "of 98 °C for 10 s / 60 °C for 30 s / 72 °C for 30 s, 72 °C for 5 min and 4 °C hold",
        MaterialKind.CONDITION,
    )
    amplified = product("amplified", "PCR-enriched library", drawing=FINAL_LIBRARY)
    carryover = product("pcr_carryover", "Possible original forked DNA and blocked extension products",
                        drawing=state("Separate PCR populations",
                                      "dUTP-bearing precursor and products that fail to copy past dUTP"))
    react("pcr", f"INFERRED — selectively enrich the CD reference in {PCR_CYCLES} PCR cycles", StepKind.PCR,
          ((pcr_input, InputRole.TEMPLATE), (ppc, InputRole.STRUCTURAL), (ppc_reverse, InputRole.STRUCTURAL),
           (pmm, InputRole.CATALYST), (pcr_program, InputRole.CONDITION)),
          (amplified, carryover),
          geometry=StrandPCRGeometry(pcr_input.state, (
              PCRStrandContact("antisense cDNA", ppc_reverse.id, PPC_P7, len(PPC_P7.top())),),
              "The inferred PPC P7 primer pairs with the P7 complement at the 3′ end of the ligated "
              "antisense strand. The P5 primer binds the copied P5 fork. PMM does not copy past dUTP, "
              "so the marked strand is not amplified."))
    cleaned = cleanup("clean_pcr", amplified, "purified stranded RNA CD reference library",
                      co_carried=(carryover,))
    quant_sample = product("quantification_sample", "Separate library aliquot for qPCR",
                           drawing=cleaned.state, kind=MaterialKind.QC)
    size_sample = product("sizing_sample", "Separate aliquot for size and purity assessment",
                          drawing=cleaned.state, kind=MaterialKind.QC)
    retained = product("retained_stock", "Indexed library stock retained for normalization",
                       drawing=cleaned.state)
    react("allocate_qc", "Withdraw separate aliquots for quantification and sizing", StepKind.SPLIT,
          ((cleaned, InputRole.TEMPLATE),), (quant_sample, size_sample, retained), changes_molecule=False)
    qpcr_source = "Illumina Sequencing Library qPCR Quantification Guide 11322363 Rev. C, pp. 6 and 9–12"
    diluent = reagent("qpcr_sample_diluent", "Tween 20 analytical library diluent",
                       MaterialKind.CONDITION)
    diluted = product("diluted_qpcr_sample", "Diluted library aliquot for qPCR",
                      drawing=quant_sample.state, kind=MaterialKind.QC)
    react("dilute_qpcr_sample", "Dilute the withdrawn library sample for the reference assay",
          StepKind.GENERIC, ((quant_sample, InputRole.TEMPLATE), (diluent, InputRole.CONDITION)),
          (diluted,), changes_molecule=False, source=qpcr_source)
    qpcr = reagent("qpcr_assay", "Separate qPCR assay with a control-template standard curve",
                   MaterialKind.CONDITION)
    measured = product("measured_library_aliquot", "Measured analytical qPCR sample", kind=MaterialKind.QC)
    concentration = product("library_concentration", "Library concentration calculated from qPCR",
                            kind=MaterialKind.CONDITION)
    react("measure_concentration", "Determine concentration from analytical qPCR", StepKind.GENERIC,
          ((diluted, InputRole.TEMPLATE), (qpcr, InputRole.CONDITION)),
          (measured, concentration), changes_molecule=False, source=qpcr_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate quantification sample."))
    chip = reagent("sizing_chip", "Agilent Bioanalyzer DNA 1000 chip", MaterialKind.CONDITION)
    profile = product("size_and_purity_profile", "Measured size and purity profile", kind=MaterialKind.QC)
    react("measure_size_and_purity", "Assess size and purity on a separate Bioanalyzer sample",
          StepKind.GENERIC, ((size_sample, InputRole.TEMPLATE), (chip, InputRole.CONDITION)),
          (profile,), changes_molecule=False)
    g.mark_terminal(Terminal(profile.id, Disposition.QC, "Analytical sizing sample."))
    dct_volume = reagent("dct_volume", "10 µL per original library", MaterialKind.CONDITION)
    dct = product("dct_library", "Library aliquot transferred to the DCT plate", drawing=cleaned.state)
    reserve = product("stock_reserve", "Retained stock outside the DCT transfer", drawing=cleaned.state)
    react("allocate_dct", "Transfer the source aliquot to the DCT plate", StepKind.SAMPLING,
          ((retained, InputRole.TEMPLATE), (dct_volume, InputRole.CONDITION)), (dct, reserve),
          changes_molecule=False)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, "Remainder stays outside this transfer."))
    dilution = reagent("normalization_buffer", "Tris–HCl with Tween 20 for DCT normalization",
                       MaterialKind.CONDITION)
    library = product("library", "Unpooled normalized indexed library", drawing=cleaned.state,
                      kind=MaterialKind.LIBRARY)
    react("normalize_library", "Normalize the retained library to 10 nM", StepKind.GENERIC,
          ((dct, InputRole.TEMPLATE), (dilution, InputRole.CONDITION),
           (concentration, InputRole.CONDITION)), (library,), changes_molecule=False)
    reviewed.append(library.id)
    g.sequence(library, SequencingPlan(library=FINAL_LIBRARY, acquisition="unspecified",
        limitation="The reference guide delegates sequencing to the instrument guides; this page selects no instrument, run or acquisition mask."))
    g.annotate(Highlight("second_strand", "Marking controls amplification, not immediate physical strand removal",
        "SMM removes the RNA template and produces blunt-ended cDNA; its dUTP-marked second strand is quenched during later PCR. "
        "The model assigns no enzyme-based destruction of the entire marked strand and no complete background elimination."))
    g.annotate(Highlight("adapter", "Index family is a separate choice from HS/LS handling",
        "The overview illustrates LS single-index and describes HS dual-index libraries; the purchasable components separately include RNA single, CD and UD families. "
        "This page selects HS handling with a compatible CD reference. It does not assign an individual D index, force UD pairing, or infer acquisition from adapter compatibility."))
    g.annotate(Highlight("pcr", "Ligation installs the indexes",
        "PPC anneals to the adapter ends and PCR enriches fragments bearing adapters at both ends. "
        "The source says zero-adapter fragments do not hybridize to the flow cell and one-adapter fragments cannot form clusters; "
        "their remaining abundance and molecular fate are unassigned. The two ligation cleanups are physical recovery steps, not proof that every off-product is gone."))
    g.declare_reviewed_scope(reviewed, SOURCE)
    return g.require_publishable()
