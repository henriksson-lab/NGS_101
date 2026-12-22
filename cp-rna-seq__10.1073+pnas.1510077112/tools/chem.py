"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SMALL_RNA_PCR_ARM
from page import head, info
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SourceCoverage, DepositedReadLayout, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from protocol_views import deposited_read_layouts, render_annotations
from seqprimers import read_spec, read_spec_table, SeqPrimer

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None, pcr_geometry=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        if pcr_geometry is None or len(structural) != 2:
            raise ValueError(f"{key} requires explicit PCR geometry and both primer stocks")
        kwargs['geometry'] = pcr_geometry
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR,
                  state=x.state if kind is S.QUENCHING else state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR, state=x.state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

SOURCE = ('Published 2016 Nature Protocols detailed method, DOI10.1038/nprot.2016.025, '
          'Figs. 1–2 and Procedure; 2015 defining PNAS Materials and Methods reviewed separately.')


def end_selection(cyclic_end, other_end, *, cyclic_5prime='OH', other_5prime='OH'):
    view = Scene()
    view.strand('cP-derived RNA', [role('Representative cP-derived RNA')],
                mod5=cyclic_5prime, mod3=cyclic_end)
    view.strand('cis-diol-derived RNA', [role('Representative cis-diol-derived RNA')],
                mod5=other_5prime, mod3=other_end)
    if cyclic_end == 'OH':
        view.ligation_end('cP-derived RNA', 'Representative cP-derived RNA',
                          kind='single-strand', polarity='3-prime', owner='substrate')
    return view


def split(g,key,x,label,used,remaining,*,state=None,chemical_state=None):
    a=g.product(key+'_used',used,K.MOLECULAR,state=state,chemical_state=chemical_state);b=g.product(key+'_remainder',remaining,K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.UNRESOLVED,'Actualremainingfraction;fatenotassigned'));return a

PAGE_FILE = "cp-rna-seq.html"
READ_PRIMER = SeqPrimer(
    "Read 1", "Candidate RA5 sequencing contact", TRUSEQ_SMALL_RNA_RA5,
    "Illumina TruSeq Small RNA adapter table; RA5-facing read start")
ADAPTER_SOURCE = ("Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA RA3, RA5, RTP, RP1 and RPIX. "
                  "The 2016 manuscript names the same components in kit RS-200-0012; "
                  "the published vendor sequences are a conditional historical reconstruction.")


def add_rna_adapter(graph, template, key, label, reagent, *, incoming, adapter, at_five_prime,
                    chemical_state=None):
    adapter_scene = Scene()
    adapter_scene.strand("adapter", [adapter], label=adapter.name)
    boundary = "3-prime" if at_five_prime else "5-prime"
    adapter_scene.ligation_end("adapter", adapter.name, kind="single-strand",
                               polarity=boundary, owner="adapter", text="Ligating terminus")
    donor = graph.input(key + "_adapter", adapter.name, K.ADAPTER,
                        state=adapter_scene, source=ADAPTER_SOURCE, inferred=True)
    ligase = graph.input(key + "_reagent", reagent, K.CATALYST)
    parts = [adapter, *incoming] if at_five_prime else [*incoming, adapter]
    product = Scene()
    product.strand("target", parts, label="Representative adapted target RNA",
                   mod5="" if at_five_prime else "P")
    adjacent = incoming[0] if at_five_prime else incoming[-1]
    product.junction("target", adapter.name, adjacent.name, "Inferred adapter junction")
    if at_five_prime:
        product.junction("target", incoming[-2].name, incoming[-1].name,
                         "Inferred RA3 junction retained")
    product.strand("background", [Segment("background", "[independent residual species]",
                                          placeholder=True)], label="Other RNA and adapters")
    out = graph.product(key + "_product", label, K.MOLECULAR, state=product,
                        chemical_state=chemical_state, source=ADAPTER_SOURCE, inferred=True)
    ready = (template.state, adapter_scene)
    graph.react(key, label, S.LIGATION, ((template, R.TEMPLATE), (donor, R.STRUCTURAL),
                (ligase, R.CATALYST)), (out,),
                geometry=AdapterLigationGeometry.known("single-strand", *ready,
                                                       statement=ADAPTER_SOURCE))
    return out


ORIGINAL_SOURCE = ("Honda et al. PNAS 2015, cP-RNA-Seq Materials and Methods, "
                   "https://pmc.ncbi.nlm.nih.gov/articles/PMC4517238/")
HISTORICAL_GUIDE = (
    'Illumina TruSeq Small RNA Sample Preparation Guide, 15004197 Rev. F (February 2014), '
    'pp. 11–17 and 31–34; exact study revision unresolved'
)


def protocol_graph():
    graph = ProtocolGraph("cP-RNA-seq original BT-474 input preparation", authority=ORIGINAL_SOURCE)
    rna = graph.input("original_total_rna", "Extracted total RNA from BT-474 cells",
                      K.MOLECULAR, primary=True, source=ORIGINAL_SOURCE)
    window = graph.input("original_input_window", "35–50 nt, source Methods window",
                         K.SELECTION, source=ORIGINAL_SOURCE)
    band = graph.product("original_selected_rna", "RNA recovered from the selected gel interval",
                         K.MOLECULAR)
    rejected = graph.product("original_other_gel_fractions", "Other gel fractions",
                             K.WASTE)
    graph.react("original_size_select", "Select the reported RNA input interval",
                S.SELECTION, ((rna,R.TEMPLATE),(window,R.SELECTION)), (band,rejected),
                source=ORIGINAL_SOURCE)
    graph.discard(rejected, "Only the selected window feeds phosphatase treatment.")
    treated = op(graph,"original_cip",band,"Treat the gel-purified RNA with calf intestinal alkaline phosphatase",
                 S.DEPHOSPHORYLATION,reagent="NEB calf intestinal alkaline phosphatase",
                 state=end_selection("2′,3′-cyclic phosphate","2′,3′-cis-diol"))
    recovered = clean(graph,"original_cip_recovery",treated,"Recover RNA by phenol–chloroform purification")
    oxidized = op(graph,"original_periodate",recovered,"Oxidize accessible RNA termini with sodium periodate",
                  S.CHEMICAL_CONVERSION,reagent="Sodium periodate",
                  state=end_selection("2′,3′-cyclic phosphate","2′,3′-dialdehyde"))
    recovered = clean(graph,"original_periodate_recovery",oxidized,"Recover RNA by ethanol precipitation")
    repaired = op(graph,"original_pnk",recovered,"T4 PNK opens the cyclic phosphate to a 3′ hydroxyl",
                  S.END_REPAIR,reagent="T4 PNK",
                  state=end_selection("OH","2′,3′-dialdehyde",cyclic_5prime="P",other_5prime="P"))
    kit_input = clean(graph,"original_kit_input",repaired,"Recover PNK-treated RNA by phenol–chloroform purification")
    # TruSeq Small RNA kit components are standard vendor chemistry (user rule
    # 2026-12-20); the 2015 Methods name the kit and print the RA3 trimming motif.
    target = role('Selected cP-derived RNA')
    ra3 = Segment('RA3', TRUSEQ_SMALL_RNA_RA3, 'r2', inferred=True)
    ra5 = Segment('RA5', TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), 'r1', inferred=True)
    adapted = add_rna_adapter(graph, kit_input, 'original_3', 'INFERRED — RA3 joins the newly opened 3′ end',
                              'TruSeq Small RNA 3′ ligation reagents (truncated T4 RNA ligase 2)',
                              incoming=[target], adapter=ra3, at_five_prime=False)
    doubly_tagged = add_rna_adapter(graph, adapted, 'original_5', 'INFERRED — RA5 joins the 5′ end',
                                    'TruSeq Small RNA 5′ ligation reagents (T4 RNA ligase)',
                                    incoming=[target, ra3], adapter=ra5, at_five_prime=True,
                                    chemical_state=Construct([ra5, target, ra3],
                                                             name='Selected doubly ligated RNA'))
    adapted_rna = doubly_tagged.chemical_state
    rtp = Construct([Segment('TruSeq RTP', 'G' + revcomp(TRUSEQ_SMALL_RNA_RA3), inferred=True)],
                    name='TruSeq Small RNA RT primer (RTP)')
    rtp_view = Scene(); rtp_view.strand('RTP', list(rtp))
    rt_primer = graph.input('original_rt_primer', rtp.name, K.OLIGO, state=rtp_view,
                            chemical_state=rtp, source=ADAPTER_SOURCE, inferred=True)
    adapted_view = Scene()
    adapted_view.strand('Selected RNA', list(adapted_rna), label='Representative doubly ligated RNA')
    primed = graph.product('original_rt_primed', 'RTP-primed doubly ligated RNA', K.MOLECULAR,
                           state=adapted_view, chemical_state=adapted_rna, inferred=True)
    carried_rtp = graph.product('original_carried_rtp', 'RTP in the primed mixture', K.OLIGO,
                                state=rtp_view, chemical_state=rtp, inferred=True)
    graph.react('original_anneal_rtp', 'INFERRED — RTP pairs with RA3', S.HYBRIDIZATION,
                ((doubly_tagged, R.TEMPLATE), (rt_primer, R.STRUCTURAL)), (primed, carried_rtp),
                source=ORIGINAL_SOURCE + '; ' + ADAPTER_SOURCE)
    rt = graph.input('original_rt_reagents', 'TruSeq Small RNA kit reverse transcriptase and dNTPs',
                     K.CATALYST, source=ORIGINAL_SOURCE)
    copying = PrimerExtension(adapted_rna, rtp, len(ra3),
                              'The vendor RTP 3′ end covers the full RA3 sequence.')
    copied = copying.product('Selected first-strand DNA')
    cdna_view = Scene()
    cdna_view.strand('cDNA', list(copied), label='INFERRED — first-strand cDNA')
    cdna_view.strand('original RNA', list(adapted_rna),
                     label='Adapter-bearing RNA template, still present')
    original_cdna = graph.product('original_cdna', 'First-strand cDNA for kit PCR', K.MOLECULAR,
                                  state=cdna_view, chemical_state=copied, inferred=True,
                                  source=ADAPTER_SOURCE)
    graph.react('original_rt', 'INFERRED — RTP primes cDNA on RA3', S.EXTENSION,
                ((primed, R.TEMPLATE), (carried_rtp, R.STRUCTURAL), (rt, R.CATALYST)),
                (original_cdna,), geometry=copying, source=ORIGINAL_SOURCE + '; ' + ADAPTER_SOURCE)
    rp1_contact = TRUSEQ_SMALL_RNA_RA5[:-5]
    rp1 = Construct([Segment('P5', P5, 'p5', inferred=True),
                     Segment('RP1 RA5-derived arm', rp1_contact, 'r1', inferred=True)],
                    name='TruSeq Small RNA PCR primer RP1')
    rpi = Construct([
        Segment('P7', P7, 'p7', inferred=True),
        Segment('i7 index', 'NNNNNN', 'cbc', placeholder=True, inferred=True,
                feature=feature('cp_rna.original_index', 'sample_index', 'whitelist',
                                whitelist='Illumina TruSeq Small RNA RPI index table')),
        Segment('RPI common arm', TRUSEQ_SMALL_RNA_PCR_ARM, 'r2', inferred=True),
    ], name='TruSeq Small RNA index primer RPI')
    forward = graph.input('original_pcr_forward', rp1.name, K.OLIGO, state=rp1,
                          source=ADAPTER_SOURCE, inferred=True)
    reverse = graph.input('original_pcr_reverse', rpi.name, K.OLIGO, state=rpi,
                          source=ADAPTER_SOURCE, inferred=True)
    polymerase = graph.input('original_pcr_polymerase', 'TruSeq Small RNA PCR mix', K.CATALYST,
                             source=ORIGINAL_SOURCE)
    first = PrimerExtension(copied, rp1, len(rp1_contact),
                            'RP1 anneals on the copied RA5 interval of the first-strand cDNA.')
    second = PrimerExtension(first.product('RP1-initiated strand'), rpi, len(ra3),
                             'RPI anneals on the copied RA3 interval of the RP1-initiated strand.')
    final = PrimerExtension(second.product('RPI-initiated strand'), rp1, len(rp1_contact),
                            'Reciprocal copying carries both primer tails into the duplex.').product()
    names = ('P5', 'RP1 RA5-derived arm', 'RA5 3′ end', 'cP-derived RNA insert',
             'RA3 and RPI arm complement', 'i7 index', 'P7')
    library_parts = tuple(replace(part, name=name, inferred=True,
                                  top='XXX...XXX' if part.is_role_token() else part.top,
                                  bottom=None if part.is_role_token() else part.bottom)
                          for name, part in zip(names, final, strict=True))
    library_construct = Construct(library_parts, name='INFERRED — TruSeq Small RNA library')
    library_state = Scene.duplex(list(library_parts), label='INFERRED — indexed TruSeq Small RNA library')
    pcr_geometry = StrandPCRGeometry(
        cdna_view, (PCRStrandContact('cDNA', forward.id, rp1, len(rp1_contact)),),
        'RP1 pairs with the copied RA5 interval of the first-strand cDNA. RPI pairs with the '
        'RP1-initiated copy. Primer orders are the vendor TruSeq Small RNA sequences; the study '
        'index member is not reported.')
    amplified = graph.product('original_amplified', 'Amplified cDNA from the 2015 kit preparation',
                              K.LIBRARY, state=library_state, chemical_state=library_construct,
                              inferred=True, source=ORIGINAL_SOURCE + '; Figure 5B legend; ' + ADAPTER_SOURCE)
    graph.react('original_library_preparation', 'INFERRED — RP1 and RPI add the flow-cell ends',
                S.PCR, ((original_cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                        (polymerase, R.CATALYST)), (amplified,), geometry=pcr_geometry,
                source=ORIGINAL_SOURCE)
    graph.annotate(DetailView(
        'original_library_preparation', 'INFERRED — RPI contact after the first RP1 copy',
        second.statement, state=second.rows()))
    hiseq = graph.input('original_hiseq', 'Illumina HiSeq 2000', K.CONDITION,
                        source=ORIGINAL_SOURCE)
    sequenced = graph.product('original_sequencing_library', 'Reported BT-474 library at acquisition',
                              K.LIBRARY, state=amplified.state, chemical_state=library_construct,
                              inferred=True)
    graph.react('original_submit_library', 'Submit amplified cDNA to the reported sequencer',
                S.GENERIC, ((amplified, R.TEMPLATE), (hiseq, R.CONDITION)), (sequenced,),
                changes_molecule=False, source=ORIGINAL_SOURCE)
    graph.sequence(sequenced, SequencingPlan(
        library=library_construct, primers=(READ_PRIMER,), acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        deposited_reads=(DepositedReadLayout(
            'SRR2064659', (('Read 1', 50),),
            'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2064659&rettype=full&retmode=xml'),),
        limitation='The 2015 paper reports the HiSeq 2000 and trims the RA3 motif '
                   'TGGAATTCTCGGGTGCCAAGG from reads. The matched BT-474 experiment SRX1060214 '
                   'archives one fixed 50-base read per spot in SRR2064659. The Read 1 contact is '
                   'the standard RA5-facing site of the TruSeq Small RNA kit; index cycles are not reported.',
    ))
    graph.declare_reviewed_scope((
        rna.id, window.id, 'original_size_select',
        'original_cip_reagent', 'original_cip', 'original_cip_recovery_condition',
        'original_cip_recovery', 'original_periodate_reagent', 'original_periodate',
        'original_periodate_recovery_condition', 'original_periodate_recovery',
        'original_pnk_reagent', 'original_pnk', 'original_kit_input_condition', 'original_kit_input',
    ), ORIGINAL_SOURCE)
    graph.declare_reviewed_scope((
        'original_3_adapter', 'original_3_reagent', 'original_3', 'original_5_adapter',
        'original_5_reagent', 'original_5', rt.id, rt_primer.id, 'original_anneal_rtp', 'original_rt',
        forward.id, reverse.id, polymerase.id, 'original_library_preparation', hiseq.id,
        'original_submit_library', sequenced.id,
    ), ORIGINAL_SOURCE + '; Bioinformatics Analyses and Figure 5B; ' + ADAPTER_SOURCE +
       '. The kit is named; its standard component sequences are drawn as inferred.')
    graph.add_source_item(SourceItem(
        'pending', '2015 appendix and native TruSeq primer assignments',
        'The 2015 main article (PMC4517238, publisher-deposited version) assigns SI Appendix '
        'Tables S1–S6 to RACE, Northern probes, siRNAs and qRT-PCR. Its cP-RNA-seq Methods name '
        'the TruSeq Small RNA Sample Prep kit and print the RA3 trimming motif.'))
    graph.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'original_library_preparation',
        'Reviewed 2026-12-21: the cP-RNA-seq Methods cite no SI Appendix material; the kit '
        'components are standard TruSeq Small RNA chemistry drawn from the Illumina adapter '
        'table as inferred (user rule 2026-12-20). The study index member is not reported.'))
    return graph


def original_walkthrough(original):
    start = original.materials["original_cip_recovery_kept"]
    route = Workflow(MolecularState('Size-selected BT-474 RNA after phosphatase',
                                    tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ("original_periodate_product", "Periodate oxidizes the unprotected 3′ ends",
         "A 2′,3′-cyclic phosphate protects its RNA; cis-diol ends become dialdehydes."),
        ("original_pnk_product", "T4 PNK opens the cyclic phosphate to a 3′ hydroxyl",
         "Only the formerly cyclic-phosphate class now carries a ligatable 3′ end."),
        ("original_3_product", "INFERRED — RA3 joins the newly opened 3′ end", ""),
        ("original_5_product", "INFERRED — RA5 joins the 5′ end", ""),
        ("original_cdna", "INFERRED — RTP primes cDNA on RA3", ""),
        ("original_amplified", "INFERRED — RP1 and RPI add the flow-cell ends",
         "The Figure 5B band (~153 bp) fits these adapter arms around a ~35-nt insert."),
    ):
        route.react(action, original.materials[key].state.rows(), name=action, note=note)
    return route


def render_page():
    from protocol_views import assemble_page, SequencingReadout, SourceRead, WorkflowSection
    graph = detailed_protocol_graph()
    original = protocol_graph()
    title = "cP-RNA-seq — BT-474 library"
    return assemble_page(original, (
        head(title),
        f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>'
        '<p>Periodate removes ligation-competent ends from ordinary RNA, so only RNA that carried '
        'a 2′,3′-cyclic phosphate receives the 3′ adapter after T4 PNK treatment.</p>'
        '<p><a href="https://doi.org/10.1073/pnas.1510077112">Honda et al., PNAS 2015</a></p>',
        info('INFERRED — The 2015 Methods name the TruSeq Small RNA Sample Prep kit and print the '
             'RA3 trimming motif. The RA5, RTP, RP1 and RPI sequences are the standard kit '
             'sequences from the Illumina adapter table; the study index member is not reported. '
             'The 2015 paper prints 35–50 nt in Methods and 30–50 nt in Results; the diagram uses the Methods window.'),
        AnnotationSlot.INTRO,
        '<h2>2015 BT-474 library route</h2>',
        workflow_panel(original_walkthrough(original)),
        SequencingReadout(
            'original_sequencing_library',
            caption='INFERRED — TruSeq Small RNA library from the 2015 BT-474 preparation.',
            note='Read 1 starts at the RNA 5′ end, next to RA5. The archive SRR2064659 stores one '
                 'fixed 50-base read per spot; the RA3 motif is trimmed before alignment.',
            reads=(SourceRead('Read 1', '50 (archived)', 'cP-derived RNA insert from its 5′ end',
                              'include'),),
        ),
        '<details><summary>Full 2015 graph and archived read layout</summary>',
        WorkflowSection('2015 BT-474 preparation'),
        deposited_read_layouts(original.sequencing['original_sequencing_library']),
        info(original.sequencing['original_sequencing_library'].limitation),
        '</details>',
        '<details><summary>RPI contact after the first copy</summary>',
        info(HISTORICAL_GUIDE),
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>2016 detailed procedure</summary>',
        info("The 2016 Nature Protocols procedure is a separate, later version of the method."),
        workflow_panel(workflow_from_protocol_graph(graph, "library"), reference=True),
        info(graph.sequencing["library"].limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ))


def detailed_protocol_graph():
    g=ProtocolGraph('cP-RNA-seq —published 2016 detailed procedure',authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','SourceextractedtotalRNA;targetsizeclassesstillmixedbyterminalchemistry',K.MOLECULAR,primary=True)
    x = clean(g, 'rna_page', x, 'Excise the target interval of the 15% denaturing RNA gel')
    x = clean(g, 'elute_initial_rna', x, 'Recover RNA from the crushed gel through a spin filter')
    x = clean(g, 'precipitate_initial_rna', x,
              'Precipitate recovered RNA with isopropanol and recover the washed RNA')
    x=split(g,'cip_input',x,'20ulof50ulexamplepurifiedRNA','20ulCIPinput','30ulremainingRNA')
    x=op(g,'cip',x,'CIP37C40min;removesaccessible5prime/3primephosphates,not3primecP',S.DEPHOSPHORYLATION,reagent='CIP/CutSmart/RNasin',product='RNA classes after phosphatase treatment',
         state=end_selection('2′,3′-cyclic phosphate', '2′,3′-cis-diol'))
    x=clean(g,'cip_clean',x,'Acidphenol-chloroform/ethanolprecipitation;45ulelution')
    x=op(g,'periodate',x,'FreshNaIO4final10mM40minoniceindark',S.CHEMICAL_CONVERSION,reagent='NaIO4',product='Oxidized ends and protected cyclic-phosphate ends',
         state=end_selection('2′,3′-cyclic phosphate', '2′,3′-dialdehyde'))
    x=clean(g,'periodate_clean',x,'Ethanolprecipitation;10ulelution')
    x=op(g,'pnk',x,'T4PNK/ATP37C40min restores5primeP/opens3primecP',S.END_REPAIR,reagent='T4PNK/ATP/RNasin',product='Ligation-competent cP-derived RNA and other retained species',
         state=end_selection('OH', '2′,3′-dialdehyde', cyclic_5prime='P', other_5prime='P'))
    x=clean(g,'pnk_clean',x,'Phenol-chloroform/ethanolprecipitation;10ulelution')
    x=split(g,'ligation_input',x,'5ulof10ulPNK-treatedRNA','5ulRA3ligationinput','5ulremainingPNK-treatedRNA', state=x.state)
    target = role("Selected cP-derived RNA")
    ra3 = Segment("RA3", TRUSEQ_SMALL_RNA_RA3, "r2", inferred=True)
    ra5 = Segment("RA5", TRUSEQ_SMALL_RNA_RA5.replace("T", "U"), "r1", inferred=True)
    x = add_rna_adapter(g, x, "ra3", "INFERRED — anneal RA3 at 70 °C for 2 min, chill 1 min, and ligate at 28 °C for 1 h and 4 °C overnight",
                        "HML/RNase inhibitor/truncated T4 RNA ligase 2",
                        incoming=[target], adapter=ra3, at_five_prime=False)
    x = op(g, 'stop', x, 'Quench the RA3 reaction with STP for 15 min at 28 °C',
           S.QUENCHING, reagent='Source STP stop buffer',
           product='Stopped RA3 reaction including unligated RNA, adapter and reagents',
           state=x.state)
    chill = g.input('ra3_chill', 'Place the quenched RA3 reaction on ice', K.CONDITION)
    cooled = g.product('cooled_ra3', 'Chilled RA3 reaction retaining its reaction constituents',
                       K.MOLECULAR, state=x.state)
    g.react('cool_ra3', 'Cool the quenched RA3 reaction before the RA5 addition',
            S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (chill, R.CONDITION)), (cooled,),
            changes_molecule=False)
    x = cooled
    x = add_rna_adapter(g, x, "ra5", "INFERRED — condition RA5 separately, add 3 µL of the ligation mix, and ligate at 28 °C for 1 h and 4 °C overnight",
                        "RA5/ATP/T4 RNA ligase mix", incoming=[target, ra3],
                        adapter=ra5, at_five_prime=True)
    adapted = Construct([ra5, target, ra3], name='Selected doubly ligated RNA')
    adapted_view = Scene()
    adapted_view.strand('Selected RNA', list(adapted))
    x = split(g, 'rt_input', x, 'Take the 6 µl portion of the adapter ligation reaction',
              '6 µl RT input', 'Remaining ligation reaction, fate unresolved',
              state=adapted_view, chemical_state=adapted)
    rtp = Construct([Segment('Inferred TruSeq RTP', 'G' + revcomp(TRUSEQ_SMALL_RNA_RA3),
                             inferred=True)], name='TruSeq RTP reference')
    primer_view = Scene()
    primer_view.strand('RTP reference', list(rtp))
    primer = g.input('rt_primer', rtp.name, K.OLIGO, state=primer_view,
                     chemical_state=rtp, source=ADAPTER_SOURCE, inferred=True)
    rt_anneal_conditions = g.input('rt_anneal_conditions', 'Heating and chilling after adding RTP',
                                   K.CONDITION)
    primed = g.product('rt_primed', 'RTP-primed target RNA preparation', K.MOLECULAR,
                        state=adapted_view, chemical_state=adapted)
    carried_rtp = g.product('carried_rtp', 'RTP retained in the pre-annealed mixture', K.OLIGO,
                            state=primer_view, chemical_state=rtp, inferred=True)
    g.react('anneal_rtp', 'Add RTP and anneal before the reverse-transcription mix',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL),
                              (rt_anneal_conditions, R.CONDITION)), (primed, carried_rtp))
    rt_enzyme = g.input('rt_reagent', 'SuperScript III reverse transcriptase', K.CATALYST)
    dntps = g.input('rt_dntps', 'Source RT dNTP mix', K.MOLECULAR)
    copying = PrimerExtension(primed.chemical_state, carried_rtp.chemical_state, len(ra3),
                               'The vendor-derived RTP 3′ end covers the full RA3 sequence.')
    copied = copying.product('Selected first-strand DNA')
    rt_view = Scene()
    rt_view.strand('cDNA', list(copied), label=copied.name)
    rt_view.strand('original RNA', list(primed.chemical_state),
                   label='Original target RNA in the first-strand mixture; hybrid occupancy unassigned')
    cdna = g.product('rt_product', 'First-strand reaction preparation', K.MOLECULAR,
                     state=rt_view, chemical_state=copied)
    g.react('rt', 'INFERRED — extend the RA3-bound TruSeq RTP',
            S.EXTENSION, ((primed, R.TEMPLATE), (carried_rtp, R.STRUCTURAL),
                          (rt_enzyme, R.CATALYST), (dntps, R.STRUCTURAL)),
            (cdna,), geometry=copying)
    x = cdna
    rp1_contact = TRUSEQ_SMALL_RNA_RA5[:-5]
    rp1 = Construct([Segment('P5',P5,inferred=True),
                     Segment('RP1 RA5-derived arm',rp1_contact,inferred=True)],
                    name='Illumina RP1 kit reference')
    rpix = Construct([
        Segment('P7',P7,inferred=True),
        Segment('Unassigned six-base index','NNNNNN',placeholder=True,inferred=True,
                feature=feature('cp_rna.vendor_index','sample_index','whitelist',
                                whitelist='Illumina TruSeq Small RNA index table')),
        Segment('RPIX common arm',TRUSEQ_SMALL_RNA_PCR_ARM,inferred=True),
    ],name='Illumina RPIX kit reference')
    forward = g.input('pcr_f', rp1.name, K.OLIGO, state=rp1, source=ADAPTER_SOURCE, inferred=True)
    reverse = g.input('pcr_r', rpix.name, K.OLIGO, state=rpix, source=ADAPTER_SOURCE, inferred=True)
    first = PrimerExtension(cdna.chemical_state, rp1, len(rp1_contact),
                            'RP1 can anneal on the copied RA5 interval of a fully extended RTP product.')
    next_contact = PrimerExtension(
        first.product('Selected RP1-origin extension'), rpix, len(ra3),
        'A complete opposite copy exposes the common RPIX contact.')
    daughter = next_contact.product('Conditional TruSeq Small RNA daughter')
    duplex = Scene.duplex([
        replace(part, top='XXX...XXX', bottom=None, inferred=True)
        if part.is_role_token() else replace(part, inferred=True)
        for part in daughter
    ], label='Conditional kit-reference indexed DNA')
    duplex.note('top', 'One representative amplicon class.')
    duplex.strand('co-present RNA lineages', [role('Possible original adapter-bearing RNA and fragments')],
                  label='RNA fate remains open during amplification')
    pcr_contact = StrandPCRGeometry(
        cdna.state, (PCRStrandContact('cDNA', forward.id, rp1, len(rp1_contact)),),
        'Conditional RP1 contact on the retained first strand in the 2016 procedural model. '
        'RPIX contact requires a selected RP1-initiated copy. The 2015 kit orders, actual '
        'occupancy and selected index member remain open.')
    x=op(g,'pcr',x,'INFERRED product — amplify the selected cDNA for 11–15 cycles',S.PCR,
         reagent='37.5 µL of PCR mixture containing TruSeq PML',
         structural=(forward,reverse),state=duplex,pcr_geometry=pcr_contact)
    g.annotate(DetailView('pcr', 'INFERRED — RPIX contact after a selected first copy',
                          next_contact.statement + ' Study-specific occupancy and index member remain open.',
                          state=next_contact.rows()))
    page = g.input('native_page_condition', 'Native 8% PAGE, target band guided by negative-control lane',
                   K.SELECTION)
    marker = g.input('native_page_markers', 'High-resolution ladder and phiX174 HaeIII digest in marker lanes',
                     K.MOLECULAR)
    comparator = g.input('native_page_negative_control',
                         'Separately prepared negative-control cDNA for band selection',
                         K.MOLECULAR)
    page_source = 'Honda, Morichika and Kirino 2016, accepted manuscript PMC4852555, steps 60–66'
    resolved = g.product('native_page_resolved', 'Amplified cDNA in the resolved native gel',
                         K.MOLECULAR, state=x.state)
    dye = g.input('native_page_loading_dye', 'Loading dye added to the amplified cDNA samples',
                  K.CONDITION, source=page_source)
    g.react('run_native_page', 'Resolve cDNA alongside marker and negative-control lanes',
            S.GENERIC, ((x, R.TEMPLATE), (page, R.SELECTION), (dye, R.CONDITION),
                        (marker, R.STRUCTURAL), (comparator, R.STRUCTURAL)),
            (resolved,), changes_molecule=False, source=page_source)
    stain = g.input('native_page_stain', 'SYBR Gold staining solution',
                    K.MOLECULAR, source=page_source)
    stained = g.product('native_page_stained', 'Stained native gel with resolved cDNA',
                        K.MOLECULAR, state=resolved.state)
    g.react('stain_native_page', 'Stain the resolved cDNA gel',
            S.BINDING, ((resolved, R.TEMPLATE), (stain, R.STRUCTURAL)), (stained,),
            changes_molecule=False, source=page_source)
    visual = g.input('native_page_visual', 'Gel image and blue-light transillumination',
                     K.CONDITION, source=page_source)
    band = g.product('native_page_kept', 'Excised target cDNA-containing gel pieces',
                     K.MOLECULAR, state=stained.state)
    other_bands = g.product('native_page_waste', 'Gel regions outside the chosen bands', K.WASTE)
    g.react('native_page', 'Use the negative-control lane to locate and excise the target cDNA bands',
            S.SELECTION, ((stained, R.TEMPLATE), (page, R.SELECTION), (visual, R.CONDITION)),
            (band, other_bands), changes_molecule=False, source=page_source)
    g.discard(other_bands, 'Outside the selected gel pieces.')
    g.declare_reviewed_scope((dye.id, 'run_native_page', stain.id, 'stain_native_page', visual.id),
                             page_source)
    water = g.input('gel_elution_water', 'Nuclease-free water for overnight elution from crushed gel',
                    K.CONDITION)
    slurry = g.product('gel_eluate_slurry', 'Eluted cDNA in the presence of crushed gel',
                       K.MOLECULAR, state=band.state)
    g.react('elute_cdna', 'Elute cDNA from crushed gel overnight', S.EXTRACTION,
            ((band, R.TEMPLATE), (water, R.CONDITION)), (slurry,), changes_molecule=False)
    eluate = clean(g, 'gel_recovery', slurry, 'Clarify the eluate and collect it through the spin filter')
    pellet = clean(g, 'final_precipitation', eluate,
                   'Recover the cDNA pellet by precipitation (step 70 names ethanol; '
                   'the referenced step 23 names isopropanol)')
    washed = clean(g, 'final_pellet_wash', pellet, 'Wash the retained cDNA pellet with 70% ethanol')
    dry_source = 'Honda, Morichika and Kirino 2016, accepted manuscript PMC4852555, steps 25–26 and 70'
    concentrator = g.input('final_pellet_concentrator', 'Vacuum centrifuge concentrator',
                           K.CONDITION, source=dry_source)
    dried = g.product('final_dried_cdna', 'Retained cDNA pellet after drying',
                      K.MOLECULAR, state=washed.state)
    g.react('final_pellet_dry', 'Dry the washed pellet before resuspension', S.GENERIC,
            ((washed, R.TEMPLATE), (concentrator, R.CONDITION)), (dried,),
            changes_molecule=False, source=dry_source)
    g.declare_reviewed_scope((concentrator.id, 'final_pellet_dry'), dry_source)
    water = g.input('final_resuspension_water', '10 µL nuclease-free water', K.CONDITION)
    x = g.product('resuspended_cdna', 'Resuspended cDNA for library quality assessment',
                  K.MOLECULAR, state=dried.state)
    g.react('final_resuspension', 'Dissolve the washed cDNA pellet', S.GENERIC,
            ((dried, R.TEMPLATE), (water, R.CONDITION)), (x,), changes_molecule=False)
    procedure = 'Honda, Morichika and Kirino 2016, accepted manuscript PMC4852555, Procedure'
    qc_stock = g.product('library_qc_stock', 'Representative analytical library aliquot', K.MOLECULAR, state=x.state, inferred=True)
    retained = g.product('library_for_acquisition', 'Library retained for sequencing',
                         K.MOLECULAR, state=x.state)
    g.react('allocate_library_qc', 'INFERRED — reserve analytical material for the reported quality check',
            S.SPLIT, ((x, R.TEMPLATE),), (qc_stock, retained),
            changes_molecule=False, source=procedure + ' step 72')
    checked = g.product('library_qc_result', 'Library quality check; assay and result unassigned', K.QC)
    assayed = g.product('library_qc_assayed', 'Assayed library aliquot', K.QC,
                        state=qc_stock.state, inferred=True)
    g.react('check_library_quality', 'Perform the reported library quality check', S.GENERIC,
            ((qc_stock, R.TEMPLATE),), (checked, assayed), changes_molecule=False,
            source=procedure + ' step 72')
    g.mark_terminal(Terminal(checked.id, Disposition.QC, 'Assay and result unassigned.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical material.'))
    lib = g.product('library', 'Selected cP-RNA-seq preparation for Illumina sequencing',
                    K.LIBRARY, state=retained.state, inferred=True)
    platform = g.input('illumina_platform', 'Illumina next-generation sequencing',
                       K.CONDITION, source=procedure + ' step 72')
    g.react('library_identity', 'Submit the retained library for Illumina sequencing',
            S.GENERIC, ((retained, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
            changes_molecule=False, source=procedure + ' step 72')
    g.sequence(lib, SequencingPlan(limitation='The 2016 procedure sends the recovered library to '
        'Illumina after quality assessment and gives no run mask. Its separate biochemical '
        'validation uses total RNA. The defining 2015 experiment reports HiSeq 2000 and '
        'computational adapter trimming separately.'))
    g.declare_reviewed_scope(('allocate_library_qc', 'check_library_quality'), procedure + ' step 72')
    procedure = 'Honda, Morichika and Kirino 2016, accepted manuscript PMC4852555, Procedure'
    g.declare_reviewed_scope(('total_rna','rna_page_condition','rna_page','elute_initial_rna_condition',
                              'elute_initial_rna','precipitate_initial_rna_condition','precipitate_initial_rna'),
                             procedure + ' steps 1–27.')
    g.declare_reviewed_scope(('cip_input','cip_reagent','cip','cip_clean_condition','cip_clean'),
                             procedure + ' steps 28–36.')
    g.declare_reviewed_scope(('periodate_reagent','periodate','periodate_clean_condition',
                              'periodate_clean'), procedure + ' steps 37–40.')
    g.declare_reviewed_scope(('pnk_reagent','pnk','pnk_clean_condition','pnk_clean'),
                             procedure + ' steps 41–43.')
    g.declare_reviewed_scope(('ligation_input','ra3_adapter','ra3_reagent','ra3','stop_reagent',
                              'stop','ra3_chill','cool_ra3','ra5_adapter','ra5_reagent','ra5'),
                             procedure + ' steps 44–53; ' + ADAPTER_SOURCE)
    g.declare_reviewed_scope(('rt_input','rt_primer','rt_anneal_conditions','anneal_rtp',
                              'rt_reagent','rt_dntps','rt','pcr_f','pcr_r','pcr_reagent','pcr'),
                             procedure + ' steps 54–59; ' + ADAPTER_SOURCE)
    g.declare_reviewed_scope(('native_page_condition','native_page_markers','native_page_negative_control',
                              'native_page','gel_elution_water','elute_cdna','gel_recovery_condition',
                              'gel_recovery','final_precipitation_condition','final_precipitation',
                              'final_pellet_wash_condition','final_pellet_wash',
                              'final_resuspension_water','final_resuspension',
                              'illumina_platform','library_identity','library'), procedure + ' steps 60–72, referring to 21–26.')
    return g

def selftest():
    from checks import Check
    c=Check();g=detailed_protocol_graph()
    c('PeriodateactsafterCIPcleanup',g.steps['periodate'].inputs[0].material,'cip_clean_kept')
    c('PNKactsafterperiodatecleanup',g.steps['pnk'].inputs[0].material,'periodate_clean_kept')
    c('RA3usesphysicalhalfinput',g.steps['ra3'].inputs[0].material,'ligation_input_used')
    c('RA5retainsstoppedRA3reaction',g.steps['ra5'].inputs[0].material,'cooled_ra3')
    c('RTP anneals in the physical aliquot', g.steps['anneal_rtp'].inputs[0].material, 'rt_input_used')
    c('RT uses the primed aliquot', g.steps['rt'].inputs[0].material, 'rt_primed')
    c('PCRdirectlyreceivesRTreaction',g.steps['pcr'].inputs[0].material,'rt_product')
    c('The printed TruSeq RP1 order includes the exact 21-base RA5 footprint',
      g.materials['pcr_f'].state.top(),
      P5+'GTTCAGAGTTCTACAGTCCGA')
    c('RemainingPNKRNAexplicit',g.terminals['ligation_input_remainder'].disposition,Disposition.UNRESOLVED)
    native = protocol_graph()
    c('The upstream PNK-selected RNA reaches the original library route',
      native.steps['original_3'].inputs[0].material, 'original_kit_input_kept')
    library = native.sequencing['original_sequencing_library'].library
    c('The amplicon retains the source RA3 trimming interval',
      TRUSEQ_SMALL_RNA_RA3 in library.top(), True)
    c('The finished library carries both flow-cell ends', (library.top()[:len(P5)], library.top()[-len(P7):]),
      (P5, revcomp(P7)))
    c('Read 1 enters the RNA insert at its 5′ end',
      __import__('seqprimers').locate(library, READ_PRIMER).reads_from, 'cP-derived RNA insert')
    arms = [len(part) for part in library]
    c('Kit arms match the Figure 5B legend adapter lengths (55 and 63 bp)',
      (sum(arms[:3]), sum(arms[4:])), (55, 63))
    c('Native preparation is publishable', native.publication_problems(), [])
    c('The BT-474 deposit contains one fixed 50-base mate',
      native.sequencing['original_sequencing_library'].deposited_reads[0].reads,
      (('Read 1', 50),))
    c.report()
if __name__=='__main__':selftest()
