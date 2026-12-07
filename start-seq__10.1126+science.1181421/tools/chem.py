"""Nechaev2010 Start-seq owns two independent end-reading library routes."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from illumina import TRUSEQ_SMALL_RNA_RA5
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import DetailView, Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

TITLE="Start-seq — start-site-associated RNA sequencing"
NOTES="01_start_seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1126/science.1181421">Nechaev et al., Science (2010)</a>; '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463298">original 5′-read deposit</a> and '
         '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM463301">original 3′-read deposit</a>. '
        '<a href="https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/11251913_smallrna_sample_prep.pdf">'
        'Illumina 11251913 Rev. A</a> and '
        '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3680220/">contemporary SRA kit preparation</a> '
        'support the inferred 5′ linker body for the standard branch.')
SUMMARY = ("Separate Genome Analyzer II libraries report the RNA 5′ and 3′ ends. "
           "Their analysis trims reads to 26 bases. Native acquisition cycles and "
           "index reads remain unassigned. The opening cap-enriched RNA owes its "
           "selection to the earlier polyphosphatase and exonuclease treatment, "
           "shown for each preparation in the full workflow.")
CAVEAT = (
    "The untreated 5′-read and LacZ-depleted 3′-read deposits represent independent "
    "samples. The standard branch's 5′ linker body is inferred from historical "
    "Illumina reagent continuity and a contemporary preparation. Its exact kit "
    "revision, 3′ linker, primers, and acquisition masks remain open. The original "
    "Science supporting methods remain inaccessible. The custom branch retains "
    "its own linker and primer roles."
)
# Rev. A and Rev. D both identify the original SRA 5′ stock as part 1000595.
# The historical RNA body is printed in the contemporary miRNA Methods.
STANDARD_LINKER_5 = Segment(
    "Standard Illumina 5′ RNA linker", TRUSEQ_SMALL_RNA_RA5.replace("T", "U"), inferred=True
)
STANDARD_LINKER_5_CDNA = Segment(
    "cDNA copy of standard 5′ linker", revcomp(TRUSEQ_SMALL_RNA_RA5), inferred=True
)
RNA_RANGE=(25,100)
SEQ_PRIMERS=()
FINAL_LIBRARY=None
READ_LENGTHS={}
READ_SPECS=(sp.read_spec("Read 1",None,"Separate 5′-read library: RNA 5′ end; separate 3′-read library: RNA 3′ end. Actual acquisition masks unassigned.","include"),)

SEQUENCING_ENDING=("The deposits report Illumina Genome Analyzer II and separate 5′- and 3′-end libraries. "
                   "Trimming reads to 26 nt is a processing rule, not an acquisition-cycle declaration. "
                   "The ordered library ends, sequencing-primer sites and index acquisition are unassembled in this model.")


def state(name,*parts):
    return Construct([role(p) for p in parts],name=name)


FIVE_LIBRARY = Construct(
    [role("standard-library outer primer region"),
     Segment("Standard 5′ linker-derived DNA", TRUSEQ_SMALL_RNA_RA5, inferred=True),
     role("variable cDNA encoding the RNA 5′ end"),
     role("opposite standard-library primer/adapter region")],
    name="5′-read Start-seq library",
)
THREE_LIBRARY=state("3′-read Start-seq library — ordered ends unassembled","custom-library outer primer/adapter region",
                    "variable cDNA encoding the RNA 3-prime end","opposite custom-library primer/adapter region")
EXTRA_MOLECULAR_STATES=(("5′-read library",FIVE_LIBRARY,"The standard Illumina 5′ linker body is inferred; opposite adapter and run assignments remain open."),
                        ("3′-read library",THREE_LIBRARY,"Source-known roles from the custom-linker/custom-RT branch; no standard kit sequence is substituted."))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    polyphosphatase=g.input("polyphosphatase","5-prime polyphosphatase",MaterialKind.CATALYST)
    reviewed=[polyphosphatase.id]

    def branch(prefix,source_sample,condition,kind,final):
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
        linker3 = role(kind + " 3′ linker")
        adapter3_view = Scene()
        adapter3_view.strand("adapter", [linker3], label=kind + " 3′ linker stock")
        enriched_view.ligation_end("substrate", "cap-enriched short RNA", kind="single-strand",
                                   polarity="3-prime", owner="substrate", text="RNA 3′ hydroxyl")
        if prefix == "five":
            adapter3_view.ligation_end("adapter", linker3.name, kind="single-strand",
                                       polarity="5-prime", text="5′ phosphate or 5′ rApp, depending on kit")
            geometry3 = AdapterLigationGeometry.known(
                "single-strand", enriched_view, adapter3_view,
                statement="Both historical Illumina small-RNA 3′ linkers join at their 5′ termini "
                          "to the RNA 3′ hydroxyl. The study stock and 5′ activation remain unassigned.")
        else:
            adapter3_view.ligation_end("adapter", linker3.name, kind="single-strand",
                                       polarity="5-prime", text="5′ joining end; activation unassigned")
            geometry3 = AdapterLigationGeometry.known(
                "single-strand", enriched_view, adapter3_view,
                statement="GSM463301 specifies 3′ linker ligation to the capped RNA. The "
                          "regional view identifies the RNA 3′ and linker 5′ joining polarity. "
                          "The ordered custom linker and activation chemistry remain open.")
        adapter3 = reagent('adapter3', kind + ' 3′ small-RNA linker; ordered strand unassigned',
                           MaterialKind.ADAPTER, scene=adapter3_view)
        ligase3 = reagent('ligase3', '3′-linker ligase; actual formulation unassigned', MaterialKind.CATALYST)
        insert = enriched.state.strands["substrate"].segs[0]
        linked3_view = molecule(kind + " 3′-linked RNA", (insert, linker3),
                                junctions=((insert.name, linker3.name, "RNA 3′–linker 5′ junction"),))
        ligation_mix = deepcopy(linked3_view)
        ligation_mix.strand("Other ligation material", [
            role("Possible unligated RNA, free linker and reaction companions"),
        ])
        linked3 = product('linked3', '3′-linker-bearing RNA and co-carried reaction products',
                          scene=ligation_mix)
        react('ligate3', 'Ligate the branch-specific 3′ linker', StepKind.LIGATION,
              ((enriched, InputRole.TEMPLATE), (adapter3, InputRole.STRUCTURAL),
               (ligase3, InputRole.CATALYST)), (linked3,), geometry=geometry3)
        cleanup=reagent('post_ligation_gel','gel purification after 3-prime ligation',MaterialKind.SELECTION)
        clean=product('clean_linked3','gel-purified 3-prime-linked RNA',scene=linked3_view)
        gel_waste=product('post_ligation_excluded','gel-excluded material; composition unassigned',MaterialKind.WASTE)
        react('purify_linked3','Gel-purify the 3′-linker product',StepKind.CLEANUP,
              ((linked3,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),(clean,gel_waste))
        g.discard(gel_waste,'The source explicitly gel-purifies after 3-prime ligation; exact excluded species and complete removal are unassigned.')
        ap=reagent('alkaline_phosphatase','alkaline phosphatase',MaterialKind.CATALYST)
        cap_view = Scene()
        cap_view.strand("cap retained", [insert, linker3], mod5="5′ cap",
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
                             label="TAP-treated 3′-linked RNA", mod5="P")
        decapped_view.junction("substrate", insert.name, linker3.name, "retained 3′ linker junction")
        decapped_view.ligation_end("substrate", insert.name, kind="single-strand",
                                   polarity="5-prime", owner="substrate", text="5′ phosphate")
        decapped=product('decapped','TAP-treated linked RNA ready for 5-prime-linker ligation',scene=decapped_view)
        react('decap','Remove the cap with tobacco acid pyrophosphatase',StepKind.CHEMICAL_CONVERSION,
              ((dephos,InputRole.TEMPLATE),(tap,InputRole.CATALYST)),(decapped,))
        if prefix == "five":
            linker5 = STANDARD_LINKER_5
            linker5_label = "Standard Illumina 5′ linker, historical body inferred"
            adapter5_view = Scene()
            adapter5_view.strand("adapter", [linker5], label="Historical 5′ RNA linker")
            adapter5_view.ligation_end("adapter", linker5.name, kind="single-strand",
                               polarity="3-prime", owner="adapter", text="3′ OH")
            geometry5 = AdapterLigationGeometry.known(
                "single-strand", decapped.state, adapter5_view,
                statement="The kit linker 3′ hydroxyl joins the TAP-exposed RNA 5′ phosphate. "
                          "The 5′ linker body is inferred from historical kit evidence.")
            linked = molecule("Standard two-linker RNA", (linker5, insert, linker3),
                              junctions=((linker5.name, insert.name, "ligation"),
                                         (insert.name, linker3.name, "ligation")))
            ligation_label = "INFERRED — standard 5′ linker body at ligation"
            cdna_state = molecule("Standard first-strand cDNA", (
                role("3′ linker-derived tract"), role("Variable RNA-derived cDNA"),
                STANDARD_LINKER_5_CDNA))
        else:
            linker5_label = "Custom 5′ linker, ordered strand unassigned"
            linker5 = role("Custom 5′ linker; ordered strand and ends unassigned")
            adapter5_view = molecule("Custom 5′ linker stock", (linker5,))
            adapter5_view.ligation_end("molecule", linker5.name, kind="single-strand",
                                       polarity="3-prime", owner="adapter", text="3′ joining end")
            geometry5 = AdapterLigationGeometry.known(
                "single-strand", decapped.state, adapter5_view,
                statement="GSM463301 specifies TAP before the custom 5′ linker. The regional "
                          "view joins the linker 3′ end to the TAP-exposed RNA 5′ phosphate. "
                          "The ordered custom linker and its other terminus remain open.")
            linked = molecule("Custom two-linker RNA", (linker5, insert, linker3),
                              junctions=((linker5.name, insert.name, "5′ linker junction"),
                                         (insert.name, linker3.name, "retained 3′ linker junction")))
            ligation_label = "Ligate the custom 5′ linker"
            cdna_state = molecule("Custom first-strand cDNA", (
                role("3′ linker-derived tract"), role("Variable RNA-derived cDNA"),
                role("5′ linker-derived tract")))
        adapter5 = reagent("adapter5", linker5_label, MaterialKind.ADAPTER, scene=adapter5_view)
        ligase5 = reagent("ligase5", "5′-linker ligase; actual formulation unassigned",
                          MaterialKind.CATALYST)
        linked5 = product("linked5", "two-linker RNA", scene=linked)
        react("ligate5", ligation_label, StepKind.LIGATION,
              ((decapped, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL),
               (ligase5, InputRole.CATALYST)), (linked5,), geometry=geometry5)
        rt_label='custom 3-prime-read RT primer' if prefix=='three' else 'standard Illumina small-RNA kit RT primer'
        primer=reagent('rt_primer',rt_label+'; ordered strand unassigned',MaterialKind.OLIGO)
        rt=reagent('rt_enzyme','source kit reverse transcriptase; actual experimental identity unassigned',MaterialKind.CATALYST)
        reference_cdna = next(iter(cdna_state.strands.values()))
        rt_mixture = deepcopy(linked5.state)
        rt_mixture.strand("first cDNA", reference_cdna.segs,
                          label="Antisense first strand; pairing and residual RNA recovery unassigned")
        cdna = product('cdna', 'branch-specific first-strand cDNA and linked RNA',
                       scene=rt_mixture)
        react('reverse_transcribe','Reverse-transcribe with the branch-specific primer',StepKind.REVERSE_TRANSCRIPTION,
              ((linked5,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
        forward=reagent('pcr_forward','source kit PCR forward strand; actual ordered oligo unassigned',MaterialKind.OLIGO)
        reverse=reagent('pcr_reverse','source kit PCR reverse strand; actual ordered oligo unassigned',MaterialKind.OLIGO)
        polymerase=reagent('pcr_enzyme','source kit PCR reagents; actual formulation unassigned',MaterialKind.CATALYST)
        library=g.product(mid('library'),final.name,MaterialKind.LIBRARY,state=final)
        react('library_pcr','Amplify the branch-specific cDNA library',StepKind.PCR,
              ((cdna,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(library,),
              geometry=PCRGeometry.unavailable(cdna.state,reason='The model has not assigned the ordered experimental PCR strands and binding sites. This is not a claim that no source prints a primer.'))
        if prefix == 'five':
            retained_cdna = cdna.state.strands["first cDNA"].segs
            sra_rt = Segment("Contemporary SRA RT primer", "CAAGCAGAAGACGGCATACGA",
                             inferred=True)
            reference = PrimerExtension(
                Construct((sra_rt, *retained_cdna[1:]),
                          name="Conditional SRA first strand"),
                Construct([Segment("Historical Small RNA PCR Primer 2",
                                   "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA",
                                   inferred=True)], name="Illumina v1/v1.5 reference primer"),
                anneal_nt=21,
                statement="Illumina Small RNA v1/v1.5 oligo reference, conditional on copying the standard 5′ linker.",
            )
            g.annotate(DetailView(
                'five_library_pcr', 'INFERRED — historical Small RNA PCR Primer 2 contact',
                'The reference primer pairs to the copied standard 5′ linker. The historical '
                'study primer assignment remains open.',
                reference,
            ))
            gx2_daughter = reference.product("Conditional full-length GX2 daughter")
            gx1 = Construct((Segment("Contemporary GX1", sra_rt.top, inferred=True),),
                            name="Contemporary SRA GX1 primer")
            gx1_contact = PrimerExtension(
                gx2_daughter, gx1, len(sra_rt.top),
                "Contemporary SRA preparation, PMC3680220, Illumina miRNA sequencing. "
                "GX1 pairs to the copied SRA RT-primer interval if the GX2 daughter reaches it.",
            )
            g.annotate(DetailView(
                'five_library_pcr', 'INFERRED — contemporary GX1 contact on the GX2 daughter',
                gx1_contact.statement + ' The Start-seq study primer assignments remain unconfirmed.',
                state=gx1_contact.rows(),
            ))
        if prefix == 'five':
            guide_source = 'Illumina Small RNA Sample Prep Guide 1004239 Rev D, pp. 29–31'
            gel = g.input('five_library_page', 'Reference 6% Novex TBE PAGE gel',
                          MaterialKind.SELECTION, source=guide_source)
            band = g.product('five_library_band', 'Excised reference DNA band in gel',
                             MaterialKind.MOLECULAR, state=library.state, inferred=True)
            excluded = g.product('five_library_page_waste', 'Gel outside the excised band',
                                 MaterialKind.WASTE, inferred=True)
            g.react('five_library_size_selection', 'INFERRED — excise the reference library band',
                    StepKind.SELECTION, ((library, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                    (band, excluded), source=guide_source, changes_molecule=False)
            g.discard(excluded, 'Gel outside the excision. The study band assignment is open.')
            elution = g.input('five_library_gel_elution', 'Gel elution buffer and Spin-X filter',
                              MaterialKind.CONDITION, source=guide_source)
            eluate = g.product('five_library_band_eluate', 'Filtered library DNA eluate',
                               MaterialKind.MOLECULAR, state=band.state, inferred=True)
            debris = g.product('five_library_gel_debris', 'Retained gel debris',
                               MaterialKind.WASTE, inferred=True)
            g.react('five_library_elute_band', 'INFERRED — elute from the gel and retain the filtrate',
                    StepKind.CLEANUP, ((band, InputRole.TEMPLATE), (elution, InputRole.CONDITION)),
                    (eluate, debris), source=guide_source, changes_molecule=False)
            g.discard(debris, 'The filter separates residual gel from the eluate.')
            precipitation = g.input('five_library_precipitation', 'Glycogen, sodium acetate and ethanol',
                                      MaterialKind.SELECTION, source=guide_source)
            recovered = g.product('five_library_recovered', 'Reference gel-recovered 5′-read library',
                                  MaterialKind.LIBRARY, state=eluate.state, inferred=True)
            supernatant = g.product('five_library_precipitation_waste', 'Removed supernatant and wash',
                                    MaterialKind.WASTE, inferred=True)
            g.react('five_library_recover_eluate', 'INFERRED — precipitate and resuspend library DNA',
                    StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (precipitation, InputRole.SELECTION)),
                    (recovered, supernatant), source=guide_source, changes_molecule=False)
            g.discard(supernatant, 'The recovered library is the resuspended pellet.')
            g.declare_reviewed_scope((
                gel.id, 'five_library_size_selection', elution.id, 'five_library_elute_band',
                precipitation.id, 'five_library_recover_eluate',
            ), guide_source)
            library = recovered
        reviewed.append(library.id)
        read_use = 'RNA 5′ end' if prefix == 'five' else 'RNA 3′ end'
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
            acquired_roles=('Read 1',),
            read_uses={'Read 1': read_use},
            limitation='The original sample-linked submission reports single-end Genome Analyzer II acquisition. '
                       'Exact cycles, native primer contacts and any index reads remain unassigned.',
        ))
        return library

    branch('five','GSM463298','untreated 5-prime-read sample','standard Illumina small-RNA',FIVE_LIBRARY)
    branch('three','GSM463301','LacZ-depleted 3-prime-read sample','custom',THREE_LIBRARY)
    g.annotate(Highlight('five_library_pcr','Separate source preparations, not a paired-end run',
        'The displayed 5′ and 3′ libraries come from different deposited sample conditions. No literal split of one physical RNA sample is asserted for this displayed pair; '
        'the article (main text, 3′-adapter paragraph) states its 3′-read libraries were prepared from the same RNA samples as its 5′-read libraries, which the unread GEO children may match. '
        'Both records report Genome Analyzer II; their 26-nt trimming rule is computational, not proof of acquisition length or a sample-index read.'))
    g.annotate(Highlight('three_ligate3','Historical kit and custom branch remain distinct',
        'The August 2010 manufacturer Rev. D guide is later than the original experiment and uses standard 5′-then-3′ ligation. '
        'The original deposits explicitly use 3′-then-5′ ligation with intervening gel, alkaline phosphatase and TAP. '
        'The custom 3′-read branch retains its own linkers and RT primer; no standard or TruSeq Small RNA bases, enzyme choices or index are substituted.'))
    g.declare_reviewed_scope(tuple(reviewed),SOURCE)
    return g.require_publishable()
