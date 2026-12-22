"""m7G-MaP-seq human small-RNA library."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, protocol_graph_panels, revcomp
from page import head, info
from illumina import P5, P7, TRUSEQ_READ2, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import AnnotationSlot, DetailView, Highlight, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S
from protocol_model import role

ARTICLE = "https://doi.org/10.1093/nar/gkz736"
MANUAL = "NEBNext Multiplex Small RNA Library Prep manual, E7300/E7580/E7560/E7330, revision 9.0, July 2025"
READ_EVIDENCE = "Exact NEB 3′-adapter body in the first 50,000 reads of ENA SRR8130782"
TRIZOL_GUIDE = "Thermo Fisher TRIzol RNA isolation guidance, MAN0001271 Rev D, pp. 1–2 and p. 4 revision history"
DNASE_GUIDE = "Qiagen RNase-Free DNase Set 79254, HB-0456-004 June 2018, and RNeasy MinElute Cleanup Handbook Appendix C"
THREE = "AGATCGGAAGAGCACACGTCT"
RT = "AGACGTGTGCTCTTCCGATCT"
FIVE = "GUUCAGAGUUCUACAGUCCGACGAUC"
# Index observed as Read 1 read-through after the 3′ adapter and index-primer arm
# (AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC + ACTTGA + AT...) in SRR8130782.
OBSERVED_INDEX = "ACTTGA"
INDEX_EVIDENCE = ("ENA SRR8130782, first 100,000 reads (2026-12-20): 29,847 contain the 3′ adapter "
                  "body; 20,379 continue AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC + ACTTGAAT")
# NEBNext index primer 8 (= Enroth et al. Supplementary Table 1 PCR_reverse_index8;
# NEB adds a terminal phosphorothioate) carries the reverse complement of the index read.
INDEX8_BODY = "TCAAGT"


def single(name, parts, **mods):
    sc = Scene()
    sc.strand(name, parts, **mods)
    return sc


def rna_with_three():
    rna = role("treated human small RNA")
    adapter = Segment("3′ adaptor", THREE, inferred=True)
    view = single("RNA with 3′ adaptor", [rna, adapter], mod5="p", mod3="amine block")
    view.note("RNA with 3′ adaptor", "Conditional kit-compatible RNA class with a 5′ monophosphate.")
    view.junction("RNA with 3′ adaptor", rna.name, adapter.name)
    return view


def primer_site(retained):
    if revcomp(RT) != THREE:
        raise ValueError("The vendor RT primer must complement the entire 3′ adaptor body")
    sc = deepcopy(retained)
    sc.anneal("kit RT primer", [Segment("RT primer", RT, inferred=True)],
              to="RNA with 3′ adaptor", pair=("RT primer", "3′ adaptor"))
    return sc


def protocol_graph():
    g = ProtocolGraph("m7G-MaP-seq — treated HeLa small-RNA library", authority=ARTICLE)
    preparation = ARTICLE + " Published Methods, Cell culture and RNA isolation and DNase treatment, p. 2"
    cells = g.input("hela_cells", "HeLa cells for the selected human library",
                    K.MOLECULAR, primary=True, source=preparation)
    trizol = g.input("trizol", "Invitrogen TRIzol (15596026)", K.CONDITION,
                     source=preparation)
    lysate = g.product("hela_lysate", "HeLa lysate in the named TRIzol reagent", K.MOLECULAR)
    g.react("extract_hela_rna", "Lyse HeLa cells in the named TRIzol reagent",
            S.EXTRACTION, ((cells, R.TEMPLATE), (trizol, R.CONDITION)), (lysate,),
            source=preparation + ". " + TRIZOL_GUIDE)
    chloroform = g.input("phase_solvent", "Chloroform in the TRIzol reference workup",
                        K.CONDITION, source=TRIZOL_GUIDE, inferred=True)
    aqueous = g.product("aqueous_rna", "Retained RNA-bearing aqueous phase", K.MOLECULAR,
                        inferred=True)
    other_phase = g.product("other_phases", "Interphase and lower organic phase", K.WASTE)
    g.react("separate_trizol_phases", "INFERRED — recover the aqueous RNA phase",
            S.EXTRACTION, ((lysate, R.TEMPLATE), (chloroform, R.CONDITION)),
            (aqueous, other_phase), source=TRIZOL_GUIDE)
    g.discard(other_phase, "Separated from the RNA extraction route.")
    recovery = g.input("trizol_recovery", "Isopropanol precipitation, ethanol wash and RNA resuspension",
                       K.SELECTION, source=TRIZOL_GUIDE, inferred=True)
    extracted = g.product("extracted_hela_rna", "Recovered HeLa total RNA", K.MOLECULAR,
                          inferred=True)
    recovery_waste = g.product("trizol_recovery_waste", "Precipitation supernatant and wash", K.WASTE)
    g.react("recover_trizol_rna", "INFERRED — precipitate and recover total RNA",
            S.CLEANUP, ((aqueous, R.TEMPLATE), (recovery, R.SELECTION)),
            (extracted, recovery_waste), source=TRIZOL_GUIDE)
    g.discard(recovery_waste, "Removed while recovering total RNA.")
    dnase = g.input("rnase_free_dnase", "Qiagen RNase-Free DNase Set (79254)",
                    K.CATALYST, source=preparation)
    rdd = g.input("dnase_buffer", "Buffer RDD from the named RNase-Free DNase Set",
                  K.CONDITION, source=DNASE_GUIDE, inferred=True)
    untreated = g.product("input_total_rna", "DNase-treated HeLa total RNA selected at RIN ≥9.8",
                          K.MOLECULAR)
    g.react("digest_residual_dna", "DNase-treat the isolated RNA",
            S.DIGESTION, ((extracted, R.TEMPLATE), (dnase, R.CATALYST), (rdd, R.CONDITION)),
            (untreated,), source=preparation + ". " + DNASE_GUIDE,
            reason="The small-RNA library accepts total RNA with RIN ≥9.8. The Bioanalyzer "
                   "assay assesses the preparation without becoming library input.")
    g.declare_reviewed_scope((cells.id, trizol.id, "extract_hela_rna", dnase.id,
                              "digest_residual_dna"), preparation)
    g.declare_reviewed_scope((chloroform.id, "separate_trizol_phases", recovery.id,
                              "recover_trizol_rna"), TRIZOL_GUIDE)
    g.declare_reviewed_scope((rdd.id,), DNASE_GUIDE)
    treatment_source = ARTICLE + " Methods, Small RNA library preparation and NaBH₄ reduction"
    reductant = g.input("borohydride", "Source sodium borohydride reductant", K.MOLECULAR,
                        source=treatment_source)
    reduction_conditions = g.input("reduction_conditions", "Source alkaline reduction on ice in darkness",
                                   K.CONDITION, source=treatment_source)
    reacted = g.product("reduced_rna_mixture", "Treated total RNA and reaction companions", K.MOLECULAR)
    g.react("reduce_total_rna", "Treat the selected total RNA by the cited borohydride procedure",
            S.CHEMICAL_CONVERSION, ((untreated, R.TEMPLATE), (reductant, R.STRUCTURAL),
                                    (reduction_conditions, R.CONDITION)),
            (reacted,), source=treatment_source)
    precipitation = g.input("rna_precipitation", "Ethanol precipitation of treated RNA",
                            K.SELECTION, source=treatment_source)
    treated = g.product("treated_rna", "Recovered treated human total RNA for the small-RNA library",
                        K.MOLECULAR)
    excluded = g.product("rna_recovery_fractions", "Separated ethanol-workup fractions", K.WASTE)
    g.react("recover_treated_rna", "Recover treated RNA by ethanol precipitation before kit entry",
            S.CLEANUP, ((reacted, R.TEMPLATE), (precipitation, R.SELECTION)), (treated, excluded),
            source=treatment_source)
    g.discard(excluded, "Outside the recovered RNA preparation.")
    g.declare_reviewed_scope((untreated.id, reductant.id, reduction_conditions.id, "reduce_total_rna",
                              precipitation.id, "recover_treated_rna"), treatment_source)

    sc = single("RNA substrate", [role("representative human small RNA")], mod5="p", mod3="OH")
    sc.ligation_end("RNA substrate", "representative human small RNA",
                    kind="single-strand", polarity="3-prime", owner="substrate")
    sc.strand("3′ kit adaptor", [Segment("3′ kit adaptor", THREE, inferred=True)],
              mod5="rApp", mod3="amine block")
    sc.ligation_end("3′ kit adaptor", "3′ kit adaptor",
                    kind="single-strand", polarity="5-prime", owner="adapter")
    adapter3 = g.input("adapter3", "Kit 3′ adaptor body supported by the HeLa deposit",
                       K.ADAPTER, state=single("3′ adapter", [Segment("body", THREE, inferred=True)],
                                               mod5="rApp", mod3="amine block"),
                       inferred=True, source=MANUAL + ". " + READ_EVIDENCE)
    ligase3 = g.input("ligase3", "Kit 3′ ligation enzyme mix", K.CATALYST, source=MANUAL)
    ligated = g.product("ligated3", "Representative small RNA bearing the 3′ adaptor",
                        K.MOLECULAR, state=rna_with_three())
    g.react("ligate3", "INFERRED — attach the read-supported 3′ adaptor",
            S.LIGATION, ((treated, R.TEMPLATE), (adapter3, R.STRUCTURAL), (ligase3, R.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.known(
                "single-strand", sc, statement="The kit family supplies the inferred modifications. "
                                                "The HeLa deposit corroborates the adaptor base interval.")
            )

    primer = g.input("rt_primer", "Compatible kit RT primer", K.OLIGO,
                     state=single("RT primer", [Segment("body", RT)]),
                     inferred=True, source=MANUAL)
    annealed = g.product("annealed", "RT primer annealed to the 3′ adaptor", K.MOLECULAR,
                         state=primer_site(ligated.state))
    g.react("anneal_rt", "INFERRED — anneal the RT primer to the 3′ adaptor",
            S.HYBRIDIZATION, ((ligated, R.TEMPLATE), (primer, R.STRUCTURAL)), (annealed,))

    free_adapter = single("free 3′ adaptor", [Segment("3′ adaptor body", THREE, inferred=True)],
                          mod3="amine block")
    free_adapter.anneal("kit RT primer", [Segment("RT primer", RT, inferred=True)],
                        to="free 3′ adaptor", pair=("RT primer", "3′ adaptor body"))
    g.annotate(DetailView(
        "anneal_rt", "INFERRED — RT primer captures excess 3′ adaptor",
        MANUAL + ", p. 8. This independent duplex illustrates how the kit limits adaptor-dimer "
        "formation during the subsequent 5′ ligation. Its abundance and the exact historical "
        "study stock are unassigned.", state=free_adapter))

    five_arm = Segment("Conditional 5′ adaptor", FIVE, inferred=True)
    adapter5_view = single("5′ adapter", [five_arm], mod3="OH")
    adapter5_view.ligation_end("5′ adapter", five_arm.name, kind="single-strand",
                               polarity="3-prime", owner="adapter")
    adapter5 = g.input("adapter5", "Compatible kit 5′ RNA adaptor", K.ADAPTER,
                       state=adapter5_view,
                       inferred=True, source=MANUAL)
    ligase5 = g.input("ligase5", "Kit 5′ ligation enzyme mix", K.CATALYST, source=MANUAL)
    before_five = annealed.state.strands["RNA with 3′ adaptor"]
    substrate5_view = deepcopy(annealed.state)
    substrate5_view.ligation_end("RNA with 3′ adaptor", before_five.segs[0].name,
                                 kind="single-strand", polarity="5-prime", owner="substrate")
    dual = single("RNA with 3′ adaptor", [five_arm, *before_five.segs],
                  mod3=before_five.mod3)
    dual.junction("RNA with 3′ adaptor", five_arm.name, before_five.segs[0].name)
    dual.junction("RNA with 3′ adaptor", before_five.segs[0].name, before_five.segs[1].name)
    existing_primer = annealed.state.strands["kit RT primer"]
    dual.anneal("kit RT primer", existing_primer.segs, to="RNA with 3′ adaptor",
                pair=("RT primer", "3′ adaptor"))
    twice = g.product("ligated5", "Conditional dual-adapter RNA carrying the annealed primer",
                      K.MOLECULAR, state=dual, inferred=True)
    g.react("ligate5", "INFERRED — attach the kit 5′ RNA adaptor after RT-primer annealing",
            S.LIGATION, ((annealed, R.TEMPLATE), (adapter5, R.STRUCTURAL), (ligase5, R.CATALYST)),
            (twice,), geometry=AdapterLigationGeometry.known(
                "single-strand", substrate5_view, adapter5.state,
                statement="Conditional kit-reference contact between a 5′-phosphorylated RNA "
                          "and the 3′ hydroxyl of the 5′ adaptor. Study-specific occupancy is unassigned."))
    polymerase = g.input("rt", "Kit reverse transcriptase", K.CATALYST, source=MANUAL)
    cdna_scene = single("representative cDNA", [Segment("RT primer-derived DNA", RT, inferred=True),
                        role("human RNA-derived cDNA; base-call outcome unassigned"),
                        Segment("copied 5′ adaptor", revcomp(FIVE.replace("U", "T")), inferred=True)])
    cdna_reference = Construct(cdna_scene.strands["representative cDNA"].segs,
                               name="Conditional kit first-strand cDNA")
    cdna = g.product("cdna", "First-strand cDNA", K.MOLECULAR, state=cdna_scene,
                     chemical_state=cdna_reference)
    g.react("reverse_transcribe", "INFERRED — extend the pre-annealed RT primer",
            S.REVERSE_TRANSCRIPTION, ((twice, R.TEMPLATE), (twice, R.SELF_PRIMER),
                                      (polymerase, R.CATALYST)), (cdna,))
    sr_landing = TRUSEQ_SMALL_RNA_RA5[:21]
    sr_primer = Construct((Segment("NEB SR primer", P5 + sr_landing, inferred=True,
                                    note="Vendor prints a terminal phosphorothioate linkage"),),
                          name="NEBNext SR reference primer")
    first_copy = PrimerExtension(
        cdna_reference, sr_primer, len(sr_landing),
        "The SR primer binds the copied 5′ adapter and copies the first cDNA strand.")
    later_template = first_copy.product("Conditional first PCR copy")
    fw = g.input("forward", "NEBNext SR reference primer", K.OLIGO,
                 state=sr_primer, inferred=True, source=MANUAL)
    if revcomp(INDEX8_BODY) != OBSERVED_INDEX:
        raise ValueError("index primer 8 must carry the reverse complement of the observed index")
    index_primer = Construct((
        Segment("P7", P7, inferred=True),
        Segment("Index 8", INDEX8_BODY, inferred=True,
                feature=feature("m7g_map_seq.neb_index", "sample_index", "fixed")),
        Segment("Shared index-primer landing arm", TRUSEQ_READ2, inferred=True,
                note="NEB prints a terminal phosphorothioate bond"),
    ), name="NEBNext Index Primer 8 (read-supported)")
    rv = g.input("reverse", "NEBNext Index Primer 8 (index read ACTTGA in the deposit)",
                 K.OLIGO, state=index_primer, inferred=True, source=MANUAL + ". " + INDEX_EVIDENCE)
    mix = g.input("pcr_mix", "Kit PCR mix", K.CATALYST, source=MANUAL)
    first_product = g.product("first_pcr_copy", "Conditional first PCR copy in the same reaction",
                             K.MOLECULAR, state=later_template, inferred=True, source=MANUAL)
    g.react("pcr_first_copy", "INFERRED — first copy with the kit SR primer", S.EXTENSION,
            ((cdna, R.TEMPLATE), (fw, R.STRUCTURAL), (mix, R.CATALYST)),
            (first_product,), geometry=first_copy, source=MANUAL)
    index_copy = PrimerExtension(
        later_template, index_primer, len(RT),
        "Index Primer 8 pairs to the copied 3′ adapter (RT-primer) arm on the first PCR copy.")
    g.annotate(DetailView(
        "first_pcr_copy", "INFERRED — Index Primer 8 contact on the first PCR copy",
        INDEX_EVIDENCE + ". The read-through identifies index ACTTGA, carried by NEBNext Index "
        "Primer 8 and by the identical PCR_reverse_index8 in the study's Supplementary Table 1. "
        "The study does not name the NEB index set.", state=index_copy.rows()))
    copied = index_copy.product()
    duplex_parts = [
        replace(part, top="X" * 24, note="Schematic width for the variable insert")
        if part.is_role_token() else part
        for part in copied
    ]
    amplicon = Scene.duplex(duplex_parts, label="INFERRED — representative kit-amplified duplex")
    amplicon.note("top", "Kit SR and Index Primer 8 ends. The 3′ adapter body and index 8 are "
                         "observed in the treated HeLa reads.")
    lib = g.product("amplified", "Kit-amplified small-RNA library", K.LIBRARY,
                    state=amplicon)
    g.react("pcr", "INFERRED — amplify library using the kit index primer family", S.PCR,
            ((first_product, R.TEMPLATE), (fw, R.STRUCTURAL), (rv, R.STRUCTURAL), (mix, R.CATALYST)),
            (lib,), geometry=PCRGeometry.exact(
                later_template,
                PCRPrimer("NEBNext SR primer", P5 + sr_landing, len(sr_landing), inferred=True),
                PCRPrimer("NEBNext Index Primer 8", P7 + INDEX8_BODY + TRUSEQ_READ2, len(RT), inferred=True),
                statement="The SR primer pairs to the copied 5′ adapter and Index Primer 8 to the "
                          "copied 3′ adapter arm. Index 8 is read-supported; both primer bodies are "
                          "NEBNext kit references."))
    other_libraries = g.input("other_libraries", "Other independently prepared sample libraries",
                              K.LIBRARY, source=ARTICLE)
    pooled = g.product("pooled", "Pooled small-RNA libraries", K.LIBRARY, state=amplicon)
    g.react("pool", "Pool sample libraries before the reported gel selection", S.POOL,
            ((lib, R.TEMPLATE), (other_libraries, R.TEMPLATE)), (pooled,))
    gel = g.input("gel", "Thermo Fisher E-Gel iBase Power System, SizeSelect 2% program",
                  K.SELECTION, source=ARTICLE)
    kept = g.product("gel_selected", "Selected human small-RNA pool", K.LIBRARY, state=amplicon)
    removed = g.product("gel_removed", "Rejected library fractions, including material selected against as 5.8S-rRNA-derived or above 250 bp", K.WASTE)
    g.react("gel_select", "Collect the small-RNA pool after selection against 5.8S rRNA and fragments above 250 bp", S.SELECTION,
            ((pooled, R.TEMPLATE), (gel, R.SELECTION)), (kept, removed), source=ARTICLE)
    g.annotate(Highlight(
        "gel_select", "Published pool size selection",
        "The small-RNA Methods give the E-Gel iBase program, targeted removal of 5.8S rRNA and the 250 bp upper exclusion. "
        "May 2018 NEB E7300 Set 1 manual sections 6A–6C cover PAGE, Pippin Prep "
        "and bead workflows. The study does not report the lower E-Gel collection cutoff.",
    ))
    g.discard(removed, "Physical band selection; class-specific exclusions not quantified")
    ethanol = g.input("ethanol", "Reported ethanol precipitation treatment", K.SELECTION, source=ARTICLE)
    recovered = g.product("library", "Recovered human small-RNA sequencing pool", K.LIBRARY, state=amplicon)
    wash = g.product("ethanol_removed", "Ethanol precipitation workup fractions", K.WASTE)
    g.react("ethanol_recover", "Recover the selected library by ethanol precipitation", S.CLEANUP,
            ((kept, R.TEMPLATE), (ethanol, R.SELECTION)), (recovered, wash))
    g.discard(wash, "Physical recovery; class-specific purity unquantified")
    run_source = ARTICLE + ' Methods and GEO GSM3450081 (treated HeLa small-RNA replicate 2)'
    platform = g.input("nextseq", "Illumina NextSeq 500 for the matched HeLa small-RNA sample",
                       K.CONDITION, source=run_source)
    loaded = g.product("sequencing_input", "Selected human small-RNA library on the NextSeq",
                       K.LIBRARY, state=recovered.state)
    g.react("submit_library", "Submit the recovered small-RNA pool to the NextSeq",
            S.GENERIC, ((recovered, R.TEMPLATE), (platform, R.CONDITION)), (loaded,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(
        ('adapter3', 'ligase3', 'ligate3', 'rt_primer', 'anneal_rt',
         'adapter5', 'ligase5', 'ligate5', 'rt', 'reverse_transcribe',
         'forward', 'reverse', 'pcr_mix', 'pcr_first_copy', 'pcr'),
        MANUAL + ' rev. 9, pp. 7–12 and 31. Kit-family sequence and operation reference only. '
        'The local PCR copy models one compatible template. The index member is read-supported '
        '(Index 8); the study does not report its kit lot or RT conditions.',
    )
    g.declare_reviewed_scope((treated.id, 'other_libraries', 'pool', 'gel', 'gel_select',
                              'ethanol', 'ethanol_recover',
                              platform.id, 'submit_library', loaded.id),
                             ARTICLE + ' published Methods, Small RNA library preparation, p. 3')
    g.sequence(loaded, SequencingPlan(
        acquired_roles=("Read 1",),
        limitation="GEO GSM3450081 links the treated HeLa small-RNA sample to SRX4951904. "
                   "ENA run SRR8130782 reports a single-end NextSeq 500 deposit averaging 76 bases "
                   "per read. Short inserts read through the 3′ adapter into index ACTTGA "
                   "(NEBNext Index Primer 8). The deposit holds Read 1 only; the study does not "
                   "report programmed cycles or whether a separate index read was acquired. "
                   "The GEO record reports adapter removal and "
                   "NextSeq-specific quality trimming after sequencing. Regular RNA's "
                   "7-base barcode removal and deduplication were excluded for small RNA."))
    observed = single("Read 1 interval", [Segment("Observed 3′ adaptor body", THREE)])
    g.annotate(DetailView(
        loaded.id, "3′ adaptor sequence observed in the treated HeLa reads",
        "The exact interval appears in 14,852 of the first 50,000 76-base single-end reads "
        "from SRR8130782. In the first 100,000 reads, 20,379 continue through the index-primer "
        "arm into index ACTTGA. The 5′ adaptor and SR primer are shown at manufacturer-reference scope.",
        state=observed, slot=AnnotationSlot.SEQUENCING,
    ))
    return g.require_publishable()


PAGE_FILE = 'm7g-map-seq.html'


def render_page():
    from chemdraw import panel
    from protocol_views import assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["sequencing_input"]
    library = graph.materials["sequencing_input"].state
    return assemble_page(graph, (
        head('m7G-MaP-seq'), '<main class="wrap" data-protocol-complete="true"><h1>m7G-MaP-seq</h1>',
        '<p>Map internal N7-methylguanosine in treated HeLa small RNA. '
        '<a href="' + ARTICLE + '">Enroth et al. (2019)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 carries cDNA from treated small RNA. Reduction converts susceptible m7G '
        'sites to abasic sites, which can cause a cDNA mismatch on copying. Analysis compares '
        'aligned mismatch frequencies in treated and mock libraries. Index 8 (ACTTGA), seen in '
        'adapter read-through, identifies this small-RNA library in the pool. The regular-RNA seven-base read barcode belongs '
        'to a different branch.</p>',
        read_spec_table((read_spec("Read 1", "76 bases on average (deposited)",
                                   "Single-end sequence from the selected treated HeLa small-RNA library",
                                   "include"),), plan.limitation),
        panel(library.rows(), cls="long",
              caption="INFERRED — treated HeLa small-RNA library with kit SR and Index Primer 8 ends; "
                      "the 3′ adapter body and index are read-observed."),
        '<h2>Retained molecular route</h2>',
        '<p>The recovered treated RNA acquires two adapters, is copied into cDNA, and '
        'enters the gel-selected small-RNA pool. The resulting cDNA contains the mismatch '
        'signal used in the readout.</p>',
        protocol_graph_panels(graph, collapse_precursors=True,
                              first_view=(("gel_selected", "treated_rna"),)),
        '<details><summary>Historical kit scope and original sample adapter evidence</summary>',
        info('Manufacturer guides support the inferred extraction and library contacts. '
             'The HeLa reads corroborate the 3′ adapter interval and index 8. The study does '
             'not report its kit guide revision or DNase format.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        AnnotationSlot.SEQUENCING,
        '</details>',
        '<p class="research-notes"><a href="01_m7g-map-seq.html">Research notes</a></p></main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("The recovered library feeds the NextSeq submission",
          graph.steps["submit_library"].inputs[0].material, "library")
    check("The selected adapter and RT-primer reference shares one binding scene",
          set(primer_site(rna_with_three()).strands), {"RNA with 3′ adaptor", "kit RT primer"})
    check.report()
