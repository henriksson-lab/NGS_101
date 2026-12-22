"""Nechaev2010 Start-seq owns two independent end-reading library routes."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import DetailView, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

TITLE="Start-seq — start-site-associated RNA sequencing"
NOTES="01_start_seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1126/science.1181421">Nechaev et al., Science (2010)</a>; '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463298">original 5′-read deposit</a> and '
         '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463299">original untreated 3′-read deposit</a>. '
        '<a href="https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/11251913_smallrna_sample_prep.pdf">'
        'Illumina 11251913 Rev. A</a> and '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/">contemporary SRA kit preparation</a> '
        'support the inferred 5′ linker body for the standard branch.')
KIT_SOURCE = (
    "Illumina Adapter Sequences, Oligonucleotide Sequences for the Small RNA v1 and v1.5 Kits"
)
KIT_URL = "https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm"
RNA_RANGE = (25, 100)
SOM_URL = (
    "https://www.ebi.ac.uk/biostudies/files/S-EPMC3435875/"
    "NIHMS401007-supplement-supp_material.pdf"
)
SOM = f'<a href="{SOM_URL}">Nechaev et al. original Supporting Online Material</a>, pp. 3–4 and Fig. S1A'

STANDARD_LINKER_5 = Segment(
    "Standard Illumina 5′ RNA linker", "GUUCAGAGUUCUACAGUCCGACGAUC", inferred=True,
)
LINKER_V1 = Segment("Compatible v1 3′ linker", "UCGUAUGCCGUCUUCUGCUUGU", inferred=True)
LINKER_V15 = Segment("Compatible v1.5 3′ linker", "ATCTCGTATGCCGTCTTCTGCTTG", inferred=True)
RT_PCR1_SEQ = "CAAGCAGAAGACGGCATACGA"
STANDARD_RT = Construct((Segment("SRA RT primer", RT_PCR1_SEQ, inferred=True),), "SRA RT primer")
PCR1 = Construct((Segment("Small RNA PCR Primer 1", RT_PCR1_SEQ, inferred=True),),
                 "Small RNA PCR Primer 1")
PCR2 = Construct((Segment("Small RNA PCR Primer 2",
                         "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA", inferred=True),),
                 "Small RNA PCR Primer 2")
SEQ_PRIMERS = (
    sp.custom("Read 1", "Small RNA Sequencing Primer", "CGACAGGTTCAGAGTTCTACAGTCCGACGATC",
              KIT_SOURCE),
)


def state(name, *parts):
    return Construct([role(p) for p in parts], name=name)


def standard_copying(linked_parts):
    # The base pairing uses DNA equivalents of the RNA letters. The visible
    # substrate and stocks retain their RNA letters and terminal chemistry.
    template = Construct(tuple(
        replace(part, top=part.top.replace("U", "T")) if not part.placeholder else part
        for part in linked_parts
    ), name="DNA-equivalent base order of two-linker RNA")
    rt = PrimerExtension(template, STANDARD_RT, len(STANDARD_RT),
                         "The historical SRA RT 3′ end anneals to the ligated 3′ linker.")
    gx2 = PrimerExtension(rt.product("Antisense first strand"), PCR2, 21,
                          "The GX2 3′ interval anneals to the copied 5′ linker.")
    sense = gx2.product("Sense strand of compatible 5′-read product")
    gx1 = PrimerExtension(sense, PCR1, len(PCR1),
                          "GX1 anneals to the copied RT-primer interval on the GX2 daughter.")
    return rt, gx2, gx1


def reciprocal_linkers(standard_right):
    """Use reversed complementary arms in the candidate opposite-orientation library."""
    paired_left = sp.revcomp(standard_right.top.replace("U", "T")).replace("T", "U")
    paired_right = sp.revcomp(STANDARD_LINKER_5.top.replace("U", "T")).replace("T", "U")
    return (Segment("Reciprocal 5′ RNA linker window", paired_left, inferred=True),
            Segment("Reciprocal 3′ RNA linker window", paired_right, inferred=True))


def reciprocal_copying(linked_parts):
    template = Construct(tuple(
        replace(part, top=part.top.replace("U", "T")) if not part.placeholder else part
        for part in linked_parts
    ), name="DNA-equivalent linked RNA in the reciprocal model")
    right = template.segments[-1]
    primer = Construct((Segment("Candidate custom RT primer",
                                sp.revcomp(right.top), inferred=True),),
                       "Candidate custom RT primer based on the reciprocal linker")
    rt = PrimerExtension(template, primer, len(primer),
                         "The inferred reciprocal RNA 3′ linker provides an RT contact.")
    gx1 = PrimerExtension(rt.product("Custom first cDNA with reciprocal arms"), PCR1, len(PCR1),
                          "GX1 initiates from the reciprocal 5′ linker copy.")
    gx2 = PrimerExtension(gx1.product("GX1 daughter of the custom first cDNA"), PCR2, 21,
                          "GX2 copies the GX1 daughter, preserving the RNA 3′-end-facing read entry.")
    return rt, gx1, gx2


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    polyphosphatase=g.input("polyphosphatase","5-prime polyphosphatase",MaterialKind.CATALYST)
    reviewed=[polyphosphatase.id]

    def branch(prefix,source_sample,condition,kind):
        def mid(name):return prefix+'_'+name
        def reagent(name,label,material_kind, *, scene=None):
            m=g.input(mid(name),label,material_kind,state=scene)
            reviewed.append(m.id)
            return m
        def product(name, label, material_kind=MaterialKind.MOLECULAR, parts=(), *, scene=None):
            drawing = scene if scene is not None else state(label, *parts) if parts else None
            return g.product(mid(name), label, material_kind, state=drawing)
        def react(name,label,step_kind,inputs,outputs,**kw):
            reviewed.append(mid(name))
            g.react(mid(name),label,step_kind,inputs,outputs,**kw)
        rna=g.input(mid('nuclear_rna'),f"10 µg Trizol nuclear RNA (hypotonic lysis, 2 M sucrose cushion) from {source_sample}: {condition}",MaterialKind.BIOLOGICAL,
                    primary=True,source=f"GEO {source_sample}, original extraction protocol",
                    state=state('nuclear RNA','short capped and other nuclear RNAs'))
        reviewed.append(rna.id)
        gel=reagent('size_rule',f"{RNA_RANGE[0]}–{RNA_RANGE[1]}-nt nuclear RNA gel selection",MaterialKind.SELECTION)
        slice_ = product('selected_rna_gel', 'Excised gel containing the 25–100-nt RNA interval',
                         parts=('25–100-nt nuclear RNA within the gel',))
        excluded = product('excluded_sizes', 'Gel left outside the excised interval', MaterialKind.WASTE)
        react('select_size', 'Excise the 25–100-nt gel interval', StepKind.SELECTION,
              ((rna, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (slice_, excluded))
        g.discard(excluded, 'Gel left outside the excised interval.')
        recovery = reagent('extract_rna_condition', 'RNA extraction from selected gel; reagent unassigned',
                           MaterialKind.CONDITION)
        short = product('short_rna', 'RNA recovered from the selected gel',
                        parts=('variable 25–100-nt nuclear RNA',))
        spent = product('spent_rna_gel', 'Gel and material outside the recovered RNA fraction', MaterialKind.WASTE)
        react('extract_short_rna', 'Recover the selected RNA from the excised gel', StepKind.CLEANUP,
              ((slice_, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (short, spent))
        g.discard(spent, 'Separated material outside the recovered input to polyphosphatase.')
        poly=polyphosphatase
        treated=product('poly_treated','polyphosphatase-treated short RNA')
        react('treat_polyphosphate','Treat short RNA with 5′ polyphosphatase',StepKind.DEPHOSPHORYLATION,
              ((short,InputRole.TEMPLATE),(poly,InputRole.CATALYST)),(treated,))
        terminator=reagent('terminator','Terminator 5-prime exonuclease',MaterialKind.CATALYST)
        enriched_view = Scene()
        enriched_view.strand("substrate", [role("cap-enriched short RNA")],
                             label="Representative 3′-linker acceptor", mod3="OH")
        enriched_view.strand("Other RNA", [role("Digested uncapped RNA and possible residual substrates")],
                             label="Co-carried RNA; exact partition remains unassigned")
        enriched=product('cap_enriched','Cap-enriched short RNA and co-carried digestion products',
                         scene=enriched_view)
        react('digest_uncapped','Digest susceptible RNA with Terminator exonuclease',StepKind.DIGESTION,
              ((treated,InputRole.TEMPLATE),(terminator,InputRole.CATALYST)),(enriched,))
        custom_left, custom_right = reciprocal_linkers(LINKER_V1)
        linker3 = LINKER_V1 if prefix == "five" else custom_right
        linker3_block = "inverted dT" if prefix == "five" else ""
        adapter3_view = Scene()
        adapter3_view.strand("adapter", [linker3], label=kind + " 3′ linker stock",
                             mod5="P" if prefix == "five" else "", mod3=linker3_block)
        enriched_view.ligation_end("substrate", "cap-enriched short RNA", kind="single-strand",
                                   polarity="3-prime", owner="substrate", text="RNA 3′ hydroxyl")
        if prefix == "five":
            adapter3_view.ligation_end("adapter", linker3.name, kind="single-strand",
                                       polarity="5-prime", text="Compatible v1 5′ phosphate")
            geometry3 = AdapterLigationGeometry.known(
                "single-strand", enriched_view, adapter3_view,
                statement="Both historical Illumina small-RNA 3′ linkers join at their 5′ termini "
                          "to the RNA 3′ hydroxyl. The study stock and 5′ activation remain unassigned.")
        else:
            adapter3_view.ligation_end("adapter", linker3.name, kind="single-strand",
                                       polarity="5-prime", text="5′ joining end; activation unassigned")
            geometry3 = AdapterLigationGeometry.known(
                "single-strand", enriched_view, adapter3_view,
                statement=f"{source_sample} specifies 3′ linker ligation to the capped RNA. The "
                          "reciprocal window follows the original supplement and the v1 arm model. "
                          "Both end activations and the exact stock order remain open.")
        linker3_label = ("Illumina small RNA kit 3′ linker (v1 sequence, inferred standard part)" if prefix == "five"
                         else "Custom 3′ linker (not printed; reciprocal window inferred from the v1 linkers)")
        adapter3 = reagent('adapter3', linker3_label, MaterialKind.ADAPTER, scene=adapter3_view)
        ligase3 = reagent('ligase3', 'ssRNA ligase 1 with RNA ligase buffer and RNase inhibitor', MaterialKind.CATALYST)
        insert = enriched.state.strands["substrate"].segs[0]
        linked3_view = Scene()
        linked3_view.strand("molecule", (insert, linker3), label=kind + " 3′-linked RNA",
                            mod3=linker3_block)
        linked3_view.junction("molecule", insert.name, linker3.name, "RNA 3′–linker 5′ junction")
        ligation_mix = deepcopy(linked3_view)
        ligation_mix.strand("Other ligation material", [
            role("Possible unligated RNA, free linker and reaction companions"),
        ])
        linked3 = product('linked3', '3′-linker-bearing RNA and co-carried reaction products',
                          scene=ligation_mix)
        react('ligate3', 'Ligate the branch-specific 3′ linker', StepKind.LIGATION,
              ((enriched, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
               (ligase3, InputRole.CATALYST)), (linked3,), geometry=geometry3)
        interval = "47–145" if prefix == "five" else "51–150"
        cleanup = reagent('post_ligation_gel',
                          f"15% urea-TBE gel selects {interval} nt after 3′ ligation",
                          MaterialKind.SELECTION)
        clean=product('clean_linked3','gel-purified 3-prime-linked RNA',scene=linked3_view)
        gel_waste=product('post_ligation_excluded','gel-excluded material; composition unassigned',MaterialKind.WASTE)
        react('purify_linked3', f'Gel-purify the {interval}-nt 3′-linker product',StepKind.CLEANUP,
              ((linked3,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),(clean,gel_waste))
        g.discard(gel_waste,'Gel fractions outside the excised 3′-linker product interval; the supplement does not characterise the excluded species.')
        ap=reagent('alkaline_phosphatase','alkaline phosphatase',MaterialKind.CATALYST)
        cap_view = Scene()
        cap_view.strand("cap retained", [insert, linker3], mod5="5′ cap", mod3=linker3_block,
                        label="INFERRED — capped 3′-linked RNA prior to TAP")
        cap_view.junction("cap retained", insert.name, linker3.name, "3′ linker junction")
        cap_view.note("cap retained", "This class retains its cap through phosphatase. "
                      "The uncapped population and its proportions remain unassigned.")
        dephos=product('dephosphorylated','phosphatase-treated linked RNA',scene=cap_view)
        react('dephosphorylate','Treat with alkaline phosphatase',StepKind.DEPHOSPHORYLATION,
              ((clean,InputRole.TEMPLATE),(ap,InputRole.CATALYST)),(dephos,))
        tap=reagent('tap','tobacco acid pyrophosphatase',MaterialKind.CATALYST)
        decapped_view = Scene()
        decapped_view.strand("substrate", [insert, linker3],
                             label="TAP-treated 3′-linked RNA", mod5="P", mod3=linker3_block)
        decapped_view.junction("substrate", insert.name, linker3.name, "retained 3′ linker junction")
        decapped_view.ligation_end("substrate", insert.name, kind="single-strand",
                                   polarity="5-prime", owner="substrate", text="5′ phosphate")
        decapped=product('decapped','TAP-treated linked RNA ready for 5-prime-linker ligation',scene=decapped_view)
        react('decap','Remove the cap with tobacco acid pyrophosphatase',StepKind.CHEMICAL_CONVERSION,
              ((dephos,InputRole.TEMPLATE),(tap,InputRole.CATALYST)),(decapped,))
        if prefix == "five":
            linker5 = STANDARD_LINKER_5
            linker5_label = "Illumina small RNA kit 5′ linker (v1 sequence, inferred standard part)"
            adapter5_view = Scene()
            adapter5_view.strand("adapter", [linker5], label="Historical 5′ RNA linker")
            adapter5_view.ligation_end("adapter", linker5.name, kind="single-strand",
                               polarity="3-prime", owner="adapter", text="3′ OH")
            geometry5 = AdapterLigationGeometry.known(
                "single-strand", decapped.state, adapter5_view,
                statement="The kit linker 3′ hydroxyl joins the TAP-exposed RNA 5′ phosphate. "
                          "The 5′ linker body is inferred from historical kit evidence.")
            linked = Scene()
            linked.strand("molecule", (linker5, insert, linker3),
                          label="Two-linker RNA, compatible v1 model", mod3=linker3_block)
            linked.junction("molecule", linker5.name, insert.name, "5′ linker junction")
            linked.junction("molecule", insert.name, linker3.name, "retained 3′ linker junction")
            ligation_label = "INFERRED — standard 5′ linker body at ligation"
            rt_contact, gx2_contact, gx1_contact = standard_copying(linked.strands["molecule"].segs)
            first_cdna = gx2_contact.template
            final = gx1_contact.template
        else:
            linker5_label = "Custom 5′ linker (not printed; reciprocal window inferred from the v1 linkers)"
            linker5 = custom_left
            adapter5_view = molecule("Custom 5′ linker stock", (linker5,))
            adapter5_view.ligation_end("molecule", linker5.name, kind="single-strand",
                                       polarity="3-prime", owner="adapter", text="3′ joining end")
            geometry5 = AdapterLigationGeometry.known(
                "single-strand", decapped.state, adapter5_view,
                statement=f"{source_sample} specifies TAP before the custom 5′ linker. The regional "
                          "view joins the linker 3′ end to the TAP-exposed RNA 5′ phosphate. "
                          "The drawn window is inferred by reciprocal complementarity. Exact stock termini remain open.")
            linked = molecule("Custom two-linker RNA", (linker5, insert, linker3),
                              junctions=((linker5.name, insert.name, "5′ linker junction"),
                                         (insert.name, linker3.name, "retained 3′ linker junction")))
            ligation_label = "Ligate the custom 5′ linker"
            rt_contact, gx1_contact, gx2_contact = reciprocal_copying(linked.strands["molecule"].segs)
            first_cdna = gx1_contact.template
            final = gx2_contact.product("Proposed full-ended reciprocal 3′-read library")
        adapter5 = reagent("adapter5", linker5_label, MaterialKind.ADAPTER, scene=adapter5_view)
        ligase5 = reagent("ligase5", "ssRNA ligase 1, as for the 3′ linker",
                          MaterialKind.CATALYST)
        linked5 = product("linked5", "two-linker RNA", scene=linked)
        react("ligate5", ligation_label, StepKind.LIGATION,
              ((decapped, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL),
               (ligase5, InputRole.CATALYST)), (linked5,), geometry=geometry5)
        page = reagent("linked5_page", "10% urea-TBE gel and 70–170 nt two-linker RNA recovery",
                       MaterialKind.SELECTION)
        gel_rna = product("linked5_recovered", "Recovered 70–170-nt two-linker RNA", scene=linked5.state)
        gel_remainder = product("linked5_page_waste", "Other gel fractions", MaterialKind.WASTE)
        react("gel_recover_linked5", "Recover the 70–170-nt two-linker RNA from the gel",
              StepKind.CLEANUP, ((linked5, InputRole.TEMPLATE), (page, InputRole.SELECTION)),
              (gel_rna, gel_remainder), source=SOM, changes_molecule=False)
        g.discard(gel_remainder, "Other gel fractions do not feed the displayed RT reaction.")
        standard = prefix == "five"
        primer = reagent(
            "rt_primer", "Inferred standard Illumina SRA RT primer" if standard
            else "Candidate custom RT primer", MaterialKind.OLIGO,
            scene=rt_contact.primer,
        )
        rt = reagent("rt_enzyme", "Source kit reverse transcriptase", MaterialKind.CATALYST)
        rt_mixture = deepcopy(linked5.state)
        rt_mixture.strand("first cDNA", tuple(first_cdna),
                          label="Antisense first strand; residual RNA recovery unassigned")
        cdna = product("cdna", "Branch-specific first-strand cDNA and linked RNA", scene=rt_mixture)
        react("reverse_transcribe", "Reverse-transcribe with the branch-specific primer",
              StepKind.REVERSE_TRANSCRIPTION,
              ((gel_rna, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
               (rt, InputRole.CATALYST)), (cdna,))
        forward = reagent("pcr_forward", "Compatible historical Small RNA PCR Primer 2",
                          MaterialKind.OLIGO, scene=PCR2)
        reverse = reagent("pcr_reverse", "Compatible historical Small RNA PCR Primer 1",
                          MaterialKind.OLIGO, scene=PCR1)
        polymerase = reagent("pcr_enzyme", "Source kit PCR reagents", MaterialKind.CATALYST)
        library = g.product(mid("library"), final.name, MaterialKind.LIBRARY, state=final,
                            inferred=True)
        limitation = (
            "The calculated founding GX2 contact is on single-stranded cDNA. GX1 copies the GX2 "
            "daughter, as shown in the separate contact views." if standard else
            "The original supplement specifies reciprocal linker arms and the historical kit PCR. "
            "The compatible reciprocal model is shown in separate GX1 and GX2 contact views."
        )
        react("library_pcr", "Amplify the branch-specific cDNA library", StepKind.PCR,
              ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
               (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (library,),
              geometry=PCRGeometry.unavailable(cdna.state, reason=limitation))
        if standard:
            for target, label, extension in (
                ("five_reverse_transcribe", "Compatible v1 RT contact", rt_contact),
                ("five_library_pcr", "GX2 contact on the copied standard 5′ linker", gx2_contact),
                ("five_library_pcr", "GX1 contact on the GX2 daughter", gx1_contact),
            ):
                g.annotate(DetailView(target, label, extension.statement, extension))
            _, _, alternate = standard_copying((linker5, insert, LINKER_V15))
            g.annotate(DetailView(
                "five_library_pcr", "Compatible v1.5 library with three additional junction bases",
                "The v1.5 rApp linker contributes ATC on the displayed strand at the RNA 3′ "
                "junction. The outer termini and the RNA 5′ Read 1 entry agree with the v1 model.",
                alternate.template,
            ))
        else:
            for target, label, extension in (
                ("three_reverse_transcribe", "Inferred reciprocal RT contact", rt_contact),
                ("three_library_pcr", "GX1 contact on the reciprocal first cDNA", gx1_contact),
                ("three_library_pcr", "GX2 contact on the GX1 daughter", gx2_contact),
            ):
                g.annotate(DetailView(target, label, extension.statement, extension))
        gel = reagent("library_page", "6% TBE gel and 90–190 bp DNA excision", MaterialKind.SELECTION)
        band = product("library_band", "Excised 90–190-bp library band",
                       scene=library.state)
        excluded = product("library_page_waste", "Gel outside the excised band", MaterialKind.WASTE)
        react("library_size_selection", "Select the 90–190-bp library band after PCR",
              StepKind.SELECTION, ((library, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
              (band, excluded), source=SOM, changes_molecule=False)
        g.discard(excluded, "Gel outside the selected size interval.")
        elution = reagent("library_gel_elution", "Gel elution, ethanol recovery and MinElute cleanup",
                           MaterialKind.SELECTION)
        recovered = product("library_recovered", "Purified library DNA eluted in EB",
                            MaterialKind.LIBRARY, scene=band.state)
        debris = product("library_gel_debris", "Separated gel and cleanup liquids", MaterialKind.WASTE)
        react("library_recover_eluate", "Recover the gel-selected DNA and purify it on MinElute",
              StepKind.CLEANUP, ((band, InputRole.TEMPLATE), (elution, InputRole.SELECTION)),
              (recovered, debris), source=SOM, changes_molecule=False)
        g.discard(debris, "Separated during gel extraction and column purification.")
        library = recovered
        reviewed.append(library.id)
        instrument_source = f"Original GEO sample {source_sample}, instrument and sequencing strategy"
        platform = g.input(prefix + '_genome_analyzer', 'Illumina Genome Analyzer II',
                           MaterialKind.CONDITION, source=instrument_source)
        loaded = g.product(prefix + '_loaded_library', 'Separate library presented for single-end acquisition',
                           MaterialKind.LIBRARY, state=library.state)
        g.react(prefix + '_load_library', 'Present this independently prepared library for sequencing',
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=instrument_source)
        g.declare_reviewed_scope((platform.id, prefix + '_load_library', loaded.id), instrument_source)
        g.sequence(loaded, SequencingPlan(
            library=loaded.state,
            primers=SEQ_PRIMERS,
            acquired_roles=("Read 1",),
            read_uses={"Read 1": "include"},
            limitation=(
                "The compatible v1 variant is shown. v1.5 gives the same termini and primer "
                "entry, with three extra bases at the opposite insert junction. The actual "
                "kit revision, acquired cycles and index acquisition remain open." if standard
                else "The original supplement supports reciprocal linker orientation and kit PCR. "
                "The displayed primer register uses a compatible inferred v1 arm model. Exact custom linker "
                "orders, termini, RT-primer order, and the acquired cycle count remain open."
            ),
        ))
        return library

    branch("five", "GSM463298", "untreated 5-prime-read sample", "standard Illumina small-RNA")
    branch("three", "GSM463299", "untreated 3-prime-read sample", "custom")
    g.annotate(Highlight('five_library_pcr','Separate single-end preparations from untreated S2 cells',
        'The article states that its 3′-read libraries were prepared from the same RNA samples as its '
        '5′-read libraries. GSM463298 and GSM463299 identify the untreated condition and separate library '
        'preparations. Both report Genome Analyzer II acquisition and 26-nt trimming before alignment.'))
    g.annotate(Highlight('three_ligate3','Historical kit and custom branch remain distinct',
        'The August 2010 manufacturer Rev. D guide is later than the original experiment and uses standard 5′-then-3′ ligation. '
        'The original deposits explicitly use 3′-then-5′ ligation with intervening gel, alkaline phosphatase and TAP. '
        'The supplement distinguishes the custom oligos and specifies reciprocal complementarity. The representative model derives the contacts from compatible reciprocal arms.'))
    g.declare_reviewed_scope(tuple(reviewed), SOURCE + " " + SOM)
    return g.require_publishable()
