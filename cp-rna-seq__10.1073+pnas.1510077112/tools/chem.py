"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SMALL_RNA_PCR_ARM
from page import head, info
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, DepositedReadLayout, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from protocol_views import deposited_read_layouts, render_annotations
from seqprimers import read_spec, read_spec_table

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
    if cyclic_end == 'OH' and cyclic_5prime == 'P':
        view.ligation_end('cP-derived RNA', 'Representative cP-derived RNA',
                          kind='single-strand', polarity='3-prime', owner='substrate')
    return view


def split(g,key,x,label,used,remaining,*,state=None,chemical_state=None):
    a=g.product(key+'_used',used,K.MOLECULAR,state=state,chemical_state=chemical_state);b=g.product(key+'_remainder',remaining,K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.UNRESOLVED,'Actualremainingfraction;fatenotassigned'));return a

PAGE_FILE = "cp-rna-seq.html"
ADAPTER_SOURCE = ("Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA RA3, RA5, RTP, RP1 and RPIX. "
                  "The 2016 manuscript names the same components in kit RS-200-0012; "
                  "the published vendor sequences are a conditional historical reconstruction.")


def add_rna_adapter(graph, template, key, label, reagent, *, incoming, adapter, at_five_prime):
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
                        source=ADAPTER_SOURCE, inferred=True)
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
    repaired = op(graph,"original_pnk",recovered,"Treat RNA with T4 PNK before library preparation",
                  S.END_REPAIR,reagent="T4 PNK",
                  state=end_selection("OH","2′,3′-dialdehyde",cyclic_5prime="",other_5prime=""))
    kit_input = clean(graph,"original_kit_input",repaired,"Recover PNK-treated RNA by phenol–chloroform purification")
    # The source trimming motif and kit-family RA3 body identify this region only.
    rna_region = Segment('PNK-treated RNA body', '[RNA]', placeholder=True)
    adapter_region = Segment('Source-reported RA3 trimming interval', TRUSEQ_SMALL_RNA_RA3,
                             inferred=True)
    donor_view = Scene()
    donor_view.strand('adapter region', [adapter_region],
                      label='INFERRED — matching RA3 body in the kit reference')
    adapter = graph.input('original_3_adapter', 'TruSeq Small RNA 3′ adapter, full stock unassigned',
                          K.ADAPTER, state=donor_view, source=ORIGINAL_SOURCE, inferred=True)
    attached_view = Scene()
    attached_view.strand('selected adapted RNA', [rna_region, adapter_region],
                         label='INFERRED — regional 3′-adapted RNA')
    attached_view.junction('selected adapted RNA', rna_region.name, adapter_region.name,
                           'Conditional RNA–RA3 junction')
    adapted = graph.product('original_3_adapted', 'Selected representative 3′-adapted RNA',
                            K.MOLECULAR, state=attached_view, inferred=True)
    ligation_stock = graph.input('original_3_ligation_stock', 'Historical kit ligation stock',
                                 K.CATALYST, source=ORIGINAL_SOURCE)
    graph.react('original_3_ligation', 'INFERRED — attach the 3′ adapter in the named kit workflow',
                S.LIGATION, ((kit_input, R.TEMPLATE), (adapter, R.STRUCTURAL),
                             (ligation_stock, R.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The printed read-trimming interval matches the vendor RA3 body. '
                    'The kit revision, modified stock and native sealed junction remain open.',
                    kit_input.state, adapter.state),
                source=ORIGINAL_SOURCE + '; Bioinformatics Analyses and ' + ADAPTER_SOURCE)
    five_adapter = graph.input('original_5_adapter', 'TruSeq Small RNA 5′ adapter; historical order unassigned',
                               K.ADAPTER, source=ORIGINAL_SOURCE)
    five_ligase = graph.input('original_5_ligation_stock', 'Historical 5′ adapter ligation reagent',
                              K.CATALYST, source=ORIGINAL_SOURCE)
    five_region = role('5′ adapter region; order unassigned')
    both_view = Scene()
    both_view.strand('selected doubly adapted RNA', [five_region, rna_region, adapter_region],
                     label='INFERRED — regional adapter-bearing kit product')
    both_view.junction('selected doubly adapted RNA', rna_region.name, adapter_region.name,
                       'Conditional RNA–RA3 junction retained')
    doubly_tagged = graph.product('original_both_adapted', 'Directional adapter-ligated RNA for cDNA synthesis',
                                  K.MOLECULAR, state=both_view, inferred=True)
    graph.react('original_5_ligation', 'Attach the second directional adapter in the named kit',
                S.LIGATION, ((adapted,R.TEMPLATE),(five_adapter,R.STRUCTURAL),
                             (five_ligase,R.CATALYST)),(doubly_tagged,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The historical adapter order and precursor contacts remain unresolved.', adapted.state),
                source=ORIGINAL_SOURCE)
    rt = graph.input('original_rt_reagents', 'Named kit cDNA-generation step; exact orders unassigned',
                     K.CATALYST, source=ORIGINAL_SOURCE)
    rt_primer = graph.input('original_rt_primer','Historical kit RT primer; occupied register unassigned',
                            K.OLIGO,source=ORIGINAL_SOURCE)
    primer_arm = Segment('RTP 3′ arm', revcomp(adapter_region.top), inferred=True)
    cdna_view = Scene()
    cdna_view.strand('first cDNA', [
        role('Unassigned 5′ primer extent'),
        primer_arm,
        Segment('RNA-derived first-strand DNA', 'XXX...XXX', placeholder=True),
        role('Copied 5′ adapter region'),
    ], label='INFERRED — regional cDNA supported by the RA3/RTP comparison')
    cdna_view.strand('original RNA', both_view.strands['selected doubly adapted RNA'].segs,
                     label='Possible original adapter-bearing RNA')
    cdna_view.blank('original RNA')
    original_cdna = graph.product('original_cdna', 'First-strand cDNA for kit PCR',
                         K.MOLECULAR, state=cdna_view, inferred=True)
    graph.react('original_rt', 'Generate cDNA from the directionally adapted RNA',
                S.REVERSE_TRANSCRIPTION, ((doubly_tagged,R.TEMPLATE),(rt_primer,R.STRUCTURAL),(rt,R.CATALYST)),
                (original_cdna,), source=ORIGINAL_SOURCE)
    extra_base = Segment('RTP 5′ base beyond RA3', 'G', inferred=True)
    contact = Scene()
    contact.strand('adapter-bearing RNA', both_view.strands['selected doubly adapted RNA'].segs,
                   label='Representative adapter-bearing RNA')
    contact.anneal('reference RTP', [extra_base, primer_arm], to='adapter-bearing RNA',
                   pair=(primer_arm.name, adapter_region.name),
                   label='Vendor RTP reference', unpaired=(extra_base.name,))
    graph.annotate(DetailView(
        'original_rt', 'INFERRED — TruSeq kit RTP contact on the reported RA3 interval',
        'The contemporary Rev. F guide places RTP after both adapter joins. The vendor '
        'RTP order complements the reported RA3 interval through its 3′ arm. '
        'The specific 2015 stock and occupied contact remain open.',
        state=contact,
    ))
    forward = graph.input('original_pcr_forward','Historical kit PCR forward primer',K.OLIGO,source=ORIGINAL_SOURCE)
    reverse = graph.input('original_pcr_reverse','Historical kit PCR reverse primer',K.OLIGO,source=ORIGINAL_SOURCE)
    polymerase = graph.input('original_pcr_polymerase','Historical kit PCR polymerase',K.CATALYST,source=ORIGINAL_SOURCE)
    observed_band = Scene.duplex([
        Segment('5′ adapter-derived span reported for the cDNA band', 'N' * 55, placeholder=True),
        Segment('Approximate BT-474 insert span', 'N' * 35, placeholder=True, inferred=True),
        replace(adapter_region, name='Inferred RA3-derived bases within the 3′ library arm'),
        Segment('Remainder of the reported 3′ adapter-derived span',
                'N' * (63 - len(adapter_region)), placeholder=True),
    ], label='INFERRED — regional duplex consistent with the Figure 5B band')
    observed_band.footer('The alignment trim supports this interval. Complete library arms '
                         'and occupied primer sites remain open.', 'top')
    amplified = graph.product('original_amplified', 'Amplified cDNA from the 2015 kit preparation',
                              K.LIBRARY, state=observed_band, inferred=True,
                              source=ORIGINAL_SOURCE + '; Figure 5B legend')
    graph.react('original_library_preparation', 'Amplify cDNA using the reported kit',
                S.PCR, ((original_cdna,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                        (polymerase,R.CATALYST)),(amplified,),
                geometry=PCRGeometry.unavailable(
                    cdna_view, reason='The historical primer orders and occupied contacts remain unresolved.'),
                source=ORIGINAL_SOURCE)
    hiseq = graph.input('original_hiseq', 'Illumina HiSeq 2000', K.CONDITION,
                        source=ORIGINAL_SOURCE)
    sequenced = graph.product('original_sequencing_library', 'Reported BT-474 library at acquisition',
                              K.LIBRARY, state=amplified.state, inferred=True)
    graph.react('original_submit_library', 'Submit amplified cDNA to the reported sequencer',
                S.GENERIC, ((amplified, R.TEMPLATE), (hiseq, R.CONDITION)), (sequenced,),
                changes_molecule=False, source=ORIGINAL_SOURCE)
    graph.sequence(sequenced, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Trim the reported 3′ adapter and align the RNA-derived insert.'},
        deposited_reads=(DepositedReadLayout(
            'SRR2064659', (('Read 1', 50),),
            'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR2064659&rettype=full&retmode=xml'),),
        limitation='The 2015 paper reports the HiSeq 2000 and a computational 3′ adapter '
                   'trimming interval. The matched BT-474 experiment SRX1060214 archives '
                   'a single fixed 50-base biological read per spot in SRR2064659. '
                   'The library junction, loaded primers and index cycles remain open.',
    ))
    graph.declare_reviewed_scope((
        rna.id, window.id, 'original_size_select',
        'original_cip_reagent', 'original_cip', 'original_cip_recovery_condition',
        'original_cip_recovery', 'original_periodate_reagent', 'original_periodate',
        'original_periodate_recovery_condition', 'original_periodate_recovery',
        'original_pnk_reagent', 'original_pnk', 'original_kit_input_condition', 'original_kit_input',
    ), ORIGINAL_SOURCE)
    graph.declare_reviewed_scope((
        adapter.id, ligation_stock.id, 'original_3_ligation', five_adapter.id, five_ligase.id,
        'original_5_ligation', rt.id, rt_primer.id, 'original_rt',
        forward.id, reverse.id, polymerase.id, 'original_library_preparation', hiseq.id,
        'original_submit_library', sequenced.id,
    ), ORIGINAL_SOURCE + '; Bioinformatics Analyses and Figure 5B. '
       'The kit handoff and amplified product are reported. Kit-internal orders remain inferred or open.')
    graph.add_source_item(SourceItem(
        'pending', '2015 appendix and native TruSeq primer assignments',
        'The linked pnas.1510077112.sapp.pdf appendix remains inaccessible. '
        'The 2015 main article assigns Tables S1 and S6 to RACE and mature-tRNA qRT-PCR. '
        'Its cP-RNA-seq methods name the kit and give the 3′ adapter trimming interval. '
        'The 2016 workflow is a separate reference. The specific 2015 stocks, '
        'occupied RT/PCR contacts, index assignment and acquired cycle mask remain open.'))
    return graph


def render_page():
    graph = detailed_protocol_graph()
    original = protocol_graph()
    plan = original.sequencing["original_sequencing_library"]
    title = "cP-RNA-seq — BT-474 library"
    start = original.materials["original_cip_recovery_kept"]
    route = Workflow(MolecularState('Size-selected BT-474 RNA after phosphatase',
                                    tuple(start.state.rows())), track_graph=False)
    for key, action in (
        ("original_periodate_product", "Periodate oxidizes the unprotected 3′ ends"),
        ("original_pnk_product", "The cyclic-phosphate class gains a 3′ hydroxyl"),
        ("original_3_adapted", "A 3′ adapter marks the newly available end"),
        ("original_both_adapted", "The second adapter supplies the other library flank"),
        ("original_cdna", "Reverse transcription copies the adapter-bearing RNA"),
        ("original_amplified", "PCR produces the size-observed library duplex"),
    ):
        output = original.materials[key]
        route.react(action, output.state.rows(), name=action)
    return "\n".join((
        head(title), '<main class="wrap">', f"<h1>{title}</h1>",
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', None, plan.read_uses['Read 1'], 'include'),),
                        'The BT-474 HiSeq 2000 archive stores one fixed 50-base read. '
                        'Mapped insert ends describe RNA fragments selected for an original '
                        '3′ cyclic phosphate. Instrument cycles and index acquisition remain open.'),
        '<h2>2015 BT-474 input preparation</h2>',
        info('The 2015 paper prints 35–50 nt in Methods and 30–50 nt in Results. '
             'The original preparation diagram uses the procedural Methods window.'),
        workflow_panel(route),
        '<details><summary>Full 2015 workflow and archived read layout</summary>',
        workflow_panel(workflow_from_protocol_graph(original, "original_sequencing_library")),
        deposited_read_layouts(plan), info(plan.limitation), '</details>',
        '<details><summary>Historical kit primer comparison</summary>',
        info(HISTORICAL_GUIDE),
        render_annotations(original, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>2016 detailed procedure</summary>',
        info("The 2015 study prints a 3′ adapter trimming interval matching the vendor RA3 body. "
             "The RA5 sequence and primer contacts shown here are inferred for the 2016 procedure."),
        workflow_panel(workflow_from_protocol_graph(graph, "library"), reference=True),
        info(graph.sequencing["library"].limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>', "</main>",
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
      native.steps['original_3_ligation'].inputs[0].material, 'original_kit_input_kept')
    native_rt = native.materials['original_cdna'].state.strands['first cDNA'].segs
    native_amplicon = native.materials['original_amplified'].state.strands['top'].segs
    c('The conditional amplicon retains the source trimming interval copied at RT',
      (revcomp(native_rt[1].top), native_amplicon[2].top,
       sum(len(segment) for segment in native_amplicon)),
      (TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA3, 153))
    c('Audit publication gate follows the native preparation',
      native.publication_problems(),
      ["authoritative source item 'pending' is not accounted for"])
    c('The BT-474 deposit contains one fixed 50-base mate',
      native.sequencing['original_sequencing_library'].deposited_reads[0].reads,
      (('Read 1', 50),))
    c.report()
if __name__=='__main__':selftest()
