"""Private source-owned CC-seq selected human post-extraction component."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, Workflow, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry

HUMAN_READ_STATISTICS = (
    ("SRR8670109", "NextSeq 500, replicate 1", "41.49 ± 0.77", "41.49 ± 0.77"),
    ("SRR8670118", "MiSeq, replicate 3", "74.49 ± 0.89", "74.49 ± 0.94"),
)

class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned', *, state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy = tuple(self.g.product(key+'_'+name, txt, K.QC if disp is Disposition.QC else K.MOLECULAR,
                                 state=self.x.state)
                   for name, txt, disp in branches)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def qubit(self, key, label, production_label, reagent):
        source = 'Published CC-seq DNA library preparation and PCR Methods, PMC6813358'
        production = self.g.product(key + '_production', production_label, K.MOLECULAR,
                                    state=self.x.state)
        qc = self.g.product(key + '_qc', '2 µL Qubit analytical aliquot', K.QC, state=self.x.state)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), (production, qc),
                     changes_molecule=False, source=source)
        self.x = production
        instrument = self.g.input(key + '_instrument', reagent,
                                  K.CONDITION, source=source)
        measured = self.g.product(key + '_measured', 'Assayed Qubit aliquot', K.QC)
        self.g.react(key + '_measure', 'Measure DNA concentration in the analytical aliquot',
                     S.GENERIC, ((qc, R.TEMPLATE), (instrument, R.CONDITION)),
                     (measured,), changes_molecule=False, source=source)
        self.g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material outside production.'))
        self.g.declare_reviewed_scope((key, instrument.id, key + '_measure'), source)

    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y
    def finish(self,limitation):
        self.split('loading_split','Source library aliquot for loading/pooling; amounts unassembled',[('aliquot','Selected library loading aliquot',None),('remainder','Untransferred library stock',Disposition.UNRESOLVED)])
        graph = self.g
        other = graph.input('other_library_aliquots', 'Other multiplexed library aliquots', K.MOLECULAR)
        pool = graph.product('sequencing_pool', 'Multiplexed library pool',
                             K.LIBRARY, state=self.x.state)
        graph.react('pool', 'Combine multiplexed libraries', S.POOL,
                    ((self.x, R.TEMPLATE), (other, R.TEMPLATE)), (pool,))
        source = 'Published PMC6813358, Deep sequencing and data analysis of CC-seq libraries, line 225'
        instrument = graph.input('sequencer', 'Illumina MiSeq or NextSeq 500', K.CONDITION,
                                 source=source)
        library = graph.product('library', 'CC-seq pool at sequencing submission',
                                K.LIBRARY, state=pool.state)
        graph.react('submit_pool', 'Submit multiplexed libraries for paired-end sequencing',
                    S.GENERIC, ((pool, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                    changes_molecule=False, source=source)
        graph.declare_reviewed_scope(('loading_split', other.id, 'pool', instrument.id,
                                      'submit_pool', library.id), source)
        graph.sequence(library, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_uses={
                'Read 1': 'Map the formerly protein-linked 5′ terminus at the P5 end.',
                'Read 2': 'Map the sheared end at P7 and retain the paired alignment.',
            },
            limitation=limitation,
        ))
        graph.add_source_item(SourceItem(
            'native_cc_library_geometry', 'Native human CC-seq assembly and instrument acquisition',
            'The selected human preparation uses a custom P7 before TDP2 and a custom P5 afterward. '
            'Supplementary Figure 1 supports the represented P5-side substrate, strand '
            'joins and mate directions. The historical Ultra II protocol revision, PCR oligo '
            'stock, exact sequencing-primer contacts and selected mate and index cycles remain open.'))
        return graph

from illumina import TRUSEQ_READ1, TRUSEQ_READ2, NEBNEXT_ARM_READ2
P5TOP=TRUSEQ_READ1
P5BOTTOM=revcomp(P5TOP[:-1])+'T'
P7TOP=NEBNEXT_ARM_READ2+'ACT'
P7BOTTOM=revcomp(P7TOP[:-1])+'T'
SOURCE_ORDERINGS={'p5top':P5TOP,'p5bottom':'5P-'+P5BOTTOM[:-1]+'-3invdT','p7top':'5P-'+P7TOP[:-1]+'-3invdT','p7bottom':P7BOTTOM}
SOURCE_OLIGO_EXCEPTIONS={'p5':'PublishedSI actualTable5p17 originalrender read: P5upper ACACTCTTTCCCTACACGACGCTCTTCCGATCT; lower drawn3to5 TiTGTGAGAAAGGGATGTGCTGCGAGAAGGCTAGp, actual5to3 GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT-invdT. Parser cannot match additional inverted terminalT in reverse displayed orientation. Local wholeoriginalordering+modification source fixtures retain every fixedbase andTi, with32bpcomputedpair and3Tcohesiveupperend; no hidden mismatch repaired.'}
def adapter(n):
    s=Scene()
    if n==5:
        s.strand('top',[Segment('core',P5TOP[:-1],note='Source firstAterminalnucleoside3OH; linkagechemistryunassembled'),Segment('cohesive_T','T')],mod5='A nucleoside3OH',mod3='OH')
        s.anneal('bottom',[Segment('core_rc',P5BOTTOM[:-1]),Segment('inverted_dT','T',note='Source inverted dT with3prime–3prime bond, not conventional terminalT')],to='top',pair=('core_rc','core'),unpaired=('inverted_dT',),mod5='P',mod3='inverted dT3prime–3prime')
    else:
        s.strand('top',[Segment('core',P7TOP[:-1]),Segment('inverted_dT','T',note='Source inverted dT with3prime–3prime bond')],mod5='P',mod3='inverted dT3prime–3prime')
        s.anneal('bottom',[Segment('core_rc',P7BOTTOM[:-1]),Segment('cohesive_T','T')],to='top',pair=('core_rc','core'),unpaired=('cohesive_T',),mod5='G nucleoside3OH',mod3='OH')
    return s
def p7_contact(donor, recipient):
    scene = deepcopy(donor)
    parts = recipient.strands['Tailed strand'].segs
    interval, tail = parts
    scene.anneal('substrate', parts, to='bottom', pair=(tail.name, 'cohesive_T'),
                 unpaired=(interval.name,), mod3='OH')
    adapter_end = scene.ligation_end('bottom', 'cohesive_T', kind='cohesive', polarity='3-prime',
                                     owner='adapter', text='Source P7 3′ dT at the sheared end')
    substrate_end = scene.ligation_end('substrate', tail.name, kind='cohesive', polarity='3-prime',
                                       owner='substrate', text='Source sheared-end dA contribution')
    return AdapterLigationGeometry.known(
        'cohesive', recipient, scene, contact_pairs=((adapter_end, substrate_end),),
        statement='Table 5 P7 dT pairs to the retained sheared-end dA. '
                  'The reciprocal seal in the eligible Figure 1a,d class requires the '
                  'sheared genomic companion’s 5′ phosphate.')


def p5_adapter_end():
    scene = adapter(5)
    scene.ligation_end('top', 'cohesive_T', kind='cohesive', polarity='3-prime',
                       owner='adapter', text='Table 5 P5 terminal dT adjacent to the partner 5′ P')
    return scene


def sealed_p7_reference(sheared, *, tdp2_unmasked=False):
    """Preserve the sheared-end junction while the opposite 5′ end is unmasked."""
    donor = adapter(7)
    view = Scene()
    view.strand('sealed strand', (*sheared.strands['Tailed strand'].segs, *donor.strands['top'].segs),
                label='INFERRED — P7 sealed to the sheared end',
                mod5='P after TDP2' if tdp2_unmasked else 'Top2-linked end',
                mod3=donor.strands['top'].mod3)
    genomic_partner, acceptor_a = sheared.strands["Companion strand"].segs
    genomic_interval = sheared.strands["Tailed strand"].segs[0]
    p7_partner = donor.strands['bottom']
    view.anneal('Regional genomic partner', (*p7_partner.segs, genomic_partner, acceptor_a),
                to='sealed strand', pair=(genomic_partner.name, genomic_interval.name),
                label='INFERRED — companion strand joins P7 at the sheared end',
                mod5=p7_partner.mod5, mod3='OH')
    view.junction('sealed strand', 'Sheared-end dA', 'core',
                  'Genomic 3′ hydroxyl sealed to P7 5′ phosphate')
    view.junction('Regional genomic partner', p7_partner.segs[-1].name, genomic_partner.name,
                  'P7 3′ hydroxyl joins the eligible sheared genomic 5′ phosphate')
    view.note('sealed strand', 'Supplementary Figure 1a,d shows the opposite 3′ dA '
                               'already present before TDP2 in this selected class.')
    return view


def p5_contact_and_seal(precursor, donor):
    """Selected P5-side junction supported by Supplementary Figure 1a,d."""
    donor_top, donor_bottom = (donor.strands[key] for key in ('top', 'bottom'))
    acceptor = precursor.strands['sealed strand']
    partner = precursor.strands['Regional genomic partner']
    interval, p5_side_a = partner.segs[-2:]
    ready = deepcopy(donor)
    ready.anneal('Formerly protein-linked genomic end', (interval, p5_side_a), to='top',
                 pair=(p5_side_a.name, 'cohesive_T'), mod3=partner.mod3)
    d_a = ready.overhang('Formerly protein-linked genomic end', p5_side_a.name,
                         polarity='3-prime', owner='substrate')
    geometry = AdapterLigationGeometry.known(
        'cohesive', precursor, ready, contact_pairs=((ready.overhangs[0], d_a),),
        statement='INFERRED — Supplementary Figure 1a,d places the pre-existing genomic '
                  '3′ dA opposite the P5 donor dT. The TDP2-unmasked genomic 5′ phosphate '
                  'is adjacent to the P5 3′ hydroxyl. No second end repair enters this route.',
    )
    p5_top = [replace(s, name='P5 ' + s.name, inferred=True) for s in donor_top.segs]
    p5_bottom = [replace(s, name='P5 ' + s.name, inferred=True) for s in donor_bottom.segs]
    product = Scene()
    product.strand('sealed strand', (*p5_top, *acceptor.segs),
                   label='INFERRED — P5 joins the formerly protein-linked end',
                   mod5=donor_top.mod5, mod3=acceptor.mod3)
    product.anneal('Regional genomic partner', (*partner.segs, *p5_bottom),
                   to='sealed strand', pair=(interval.name, acceptor.segs[0].name),
                   label='INFERRED — companion strand across the P5 junction',
                   mod5=partner.mod5, mod3=donor_bottom.mod3)
    product.junction('sealed strand', p5_top[-1].name, acceptor.segs[0].name,
                     'P5 3′ hydroxyl joins the TDP2-unmasked genomic 5′ phosphate')
    product.junction('Regional genomic partner', p5_side_a.name, p5_bottom[0].name,
                     'Genomic 3′ dA joins the P5 5′ phosphate')
    product.junction('sealed strand', 'Sheared-end dA', 'core',
                     'Retained P7-side genomic 3′ seal')
    product.junction('Regional genomic partner', 'cohesive_T', interval.name,
                     'Retained P7-side adapter 3′ seal')
    return geometry, product


PAGE_FILE = 'cc-seq.html'


def render_page():
    from page import head, info, table
    from seqprimers import unresolved_read_content_table

    graph = protocol_graph()
    title = 'CC-seq — private human library schematic'
    plan = graph.sequencing['library']
    retained = workflow_from_protocol_graph(graph, 'library', stop_steps={'qubit1'})
    workflow = Workflow(retained.initial, track_graph=False)
    for material, caption in (
        ('endprep_product', 'The sheared end gains a 3′ dA'),
        ('ligate_p7_product', 'INFERRED — the P7 adapter joins the sheared end'),
        ('tdp2_product', 'TDP2 unmasks the formerly protein-linked end'),
        ('ligate_p5_product', 'INFERRED — P5 joins the TDP2-unmasked end'),
        ('pcr_product', 'INFERRED — copy the library interval between the two adapter joins'),
        ('size_select_kept', 'The 200–600 bp library fraction is retained'),
    ):
        workflow.react(caption, graph.materials[material].state.rows())
    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="01_cc-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 starts at the formerly protein-linked 5′ end next to P5. '
        'Read 2 starts at the sheared end next to P7 and supports the paired '
        'alignment to the human reference. The Methods report paired 42-base '
        'NextSeq 500 or 75-base MiSeq acquisition. Sample-specific instrument '
        'cycles and index reads remain unassigned.</p>',
        '<p>The two matched untreated RPE-1 deposits have variable-length mates. '
        'Mean deposited lengths are about 41.5 bases per mate on NextSeq 500 and '
        '74.5 on MiSeq.</p>',
        info('In the untreated RPE-1 route, P7 marks the sheared end and P5 marks the '
             'formerly protein-linked end. Supplementary Figure 1 shows both joins for '
             'the eligible class. The precise sequencing-primer sites remain open.'),
        panel(graph.materials['library'].state.rows(),
              caption='INFERRED — retained library copy spanning the P5 and P7 ends'),
        unresolved_read_content_table(None, plan.limitation, acquired_roles=plan.acquired_roles,
                                      read_uses=plan.read_uses, declared_only=True),
        '<h2>From the recovered DNA to the CC-seq library</h2>',
        workflow_panel(workflow),
        '<details><summary>Archive statistics</summary>',
        table(("Run", "Matched sample", "Read 1 mean ± SD (bases)", "Read 2 mean ± SD (bases)"),
              [(f'<a href="https://www.ncbi.nlm.nih.gov/sra/{run}">{run}</a>',
                sample, read1, read2) for run, sample, read1, read2 in HUMAN_READ_STATISTICS]),
        '</details>',
        '<details><summary>Full retained preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>DNA concentration and library molarity measurements</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'qubit1_measured', stop_steps={'qubit1'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'qubit2_measured', stop_steps={'qubit2'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'bioanalyzer_measured', stop_steps={'bioanalyzer'}), reference=True),
        '</details>',
        '</main>',
    ))


def protocol_graph():
    b = B('CC-seq untreated asynchronous RPE-1',
          'Published PMC6813358, Methods and Supplementary Table 5. This graph begins after extraction.',
          'Pooled nonproteolysed, RNase-treated DNA from untreated asynchronous wild-type RPE-1 cells')
    g = b.g
    enrichment_source = 'Published CC-seq, Enrichment of covalent protein-linked DNA, PMC6813358 line 213'
    b.op('sonicate','Source Covaris300–400bp 15min',S.FRAGMENTATION,(b.cond('covaris','10percentduty75W200cycles/burst'),))
    b.op('binding_buffer','Source1mlTE dilution plus.3MNaCl/.2percentTriton/.1percentsarcosyl',S.GENERIC,(b.cond('binding_conditions','Source protein-binding buffer'),))
    selected, peers = b.split(
        'column_aliquot', 'Divide the DNA across silica columns at approximately 20 µg per column',
        [('selected', 'Selected column input', None),
         ('others', 'Inputs to the other columns, kept separate', None)])
    eluates = []
    for prefix, aliquots, scope in (('', selected, 'selected column'),
                                    ('peer_', peers, 'other columns independently')):
        membrane = g.input(prefix + 'silica_membrane', 'Source silica-fibre membranes',
                           K.SELECTION, source=enrichment_source)
        bound = g.product(prefix + 'silica_first_bound', 'Silica membrane carrying the first-pass retained material',
                          K.SELECTION)
        flowthrough = g.product(prefix + 'silica_flowthrough', 'First-pass flowthrough for reapplication', K.MOLECULAR)
        g.react(prefix + 'silica', 'Load the DNA onto the silica membrane: ' + scope,
                S.AFFINITY_CAPTURE, ((aliquots, R.TEMPLATE), (membrane, R.SELECTION)),
                (bound, flowthrough), source=enrichment_source)
        captured = g.product(prefix + 'silica_bound', 'Membrane-retained material after reapplication', K.MOLECULAR)
        unretained = g.product(prefix + 'silica_unbound', 'Unretained material after reapplication', K.MOLECULAR)
        g.react(prefix + 'reapply_flowthrough', 'Reapply the first flowthrough to its membrane: ' + scope,
                S.AFFINITY_CAPTURE, ((flowthrough, R.TEMPLATE), (bound, R.SELECTION)),
                (captured, unretained), source=enrichment_source)
        g.mark_terminal(Terminal(unretained.id, Disposition.UNRESOLVED, 'Later fate unassigned.'))
        b.x = captured
        b.clean(prefix + 'wash', 'Wash each membrane six times with TEN: ' + scope)
        eluate = g.product(prefix + 'tes_eluate', 'Retained TES eluates: ' + scope, K.MOLECULAR)
        residual = g.product(prefix + 'silica_residual', 'Residual membranes: ' + scope, K.MOLECULAR)
        g.react(prefix + 'elute', 'Elute with 100 µL TES per column: ' + scope, S.CLEANUP,
                ((b.x, R.TEMPLATE), b.cond(prefix + 'tes', '10 mM Tris, 1 mM EDTA, 0.5% SDS')),
                (eluate, residual))
        g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED, 'Residual membrane fraction'))
        eluates.append(eluate)
        g.declare_reviewed_scope(
            (membrane.id, prefix + 'silica', prefix + 'reapply_flowthrough', prefix + 'wash_condition',
             prefix + 'wash', prefix + 'tes', prefix + 'elute'), enrichment_source)
    pool = g.product('pooled_eluates', 'Source 500 µL pooled TES eluates', K.MOLECULAR)
    g.react('elution_pool', 'Pool the separate column eluates', S.POOL,
            tuple((eluate, R.TEMPLATE) for eluate in eluates), (pool,), changes_molecule=False)
    g.declare_reviewed_scope(('source', 'covaris', 'sonicate', 'binding_conditions',
                              'binding_buffer', 'column_aliquot', 'elution_pool'),
                             enrichment_source + '; extraction input and pooled eluates in Methods lines 209–217.')
    b.x = pool
    b.op('proteinase','Source1mg/mlPK30min60C',S.DEPROTEINIZATION,(b.stock('pk','SourceProteinaseK'),))
    b.op('carrier','Source.2mg/mlglycogen/200mMNaOAc/1.41mlethanol−80Covernight',S.GENERIC,(b.stock('glycogen','Sourcephysicalglycogencarrier',K.MOLECULAR,R.STRUCTURAL),b.cond('precip_conditions','Sourceethanol/acetate/temperature')))
    b.clean('precipitate','Source20,000g1h4C/1.5ml70percentethanol/airdry10min/resuspend52ulTris')
    b.qubit('qubit1', 'Withdraw 2 µL from the 52 µL recovered stock', '50 µL end-prep input',
            'Qubit with High Sensitivity reagents')
    kit_source = 'NEB E7645/E7103 Ultra II manual version 6.1_5/20, §§1–2 and revision history'
    kit = g.input('kit_stock', 'Ultra II end-preparation reagents', K.MOLECULAR,
                  source=kit_source, inferred=True)
    cat = g.product('kit_endprep_enzyme', 'Reference End Prep Enzyme Mix', K.CATALYST, inferred=True)
    nt = g.product('kit_nucleotides', 'Nucleotide contribution including dATP', K.MOLECULAR,
                   inferred=True)
    prep_buffer = g.product('kit_prep_buffer', 'Reference End Prep Reaction Buffer', K.CONDITION,
                            inferred=True)
    g.react('kit_components', 'Identify the end-preparation supplies and nucleotide contribution',
            S.GENERIC, ((kit, R.TEMPLATE),), (cat, nt, prep_buffer),
            changes_molecule=False, source=kit_source)
    ligase = g.input('kit_ligase', 'Reference Ultra II Ligation Master Mix, added after end preparation',
                     K.CATALYST, source=kit_source, inferred=True)
    sheared_end = Scene()
    insert = Segment('Unassigned insert interval near the sheared end', 'XXXXXXXX', placeholder=True)
    sheared_end.strand('Tailed strand', [insert, Segment('Sheared-end dA', 'A')],
                       label='Selected P7-side local DNA duplex')
    opposite = Segment('Opposite insert interval', 'XXXXXXXX', placeholder=True)
    sheared_end.anneal('Companion strand', [opposite, Segment('P5-side dA', 'A', inferred=True)],
                       to='Tailed strand', pair=(opposite.name, insert.name),
                       mod5='P (inferred at the sheared end)', mod3='OH')
    sheared_end.overhang('Tailed strand', 'Sheared-end dA', polarity='3-prime', owner='substrate')
    sheared_end.note('Companion strand', 'INFERRED — Supplementary Figure 1a,d depicts '
                     'a 3′ dA opposite the still protein-linked 5′ end.')
    b.op('endprep', 'Repair and A-tail the eligible 3′ genomic ends', S.END_REPAIR,
         ((cat, R.CATALYST), (nt, R.NUCLEOTIDES), (prep_buffer, R.CONDITION)), state=sheared_end)
    p7=g.input('p7','SourceTable5preparedcustomP7 selectedreactiondose; stockpreparationoutsideboundary',K.ADAPTER,state=adapter(7),chemical_state={'source_ordering':SOURCE_ORDERINGS['p7top']+' ; '+SOURCE_ORDERINGS['p7bottom'],'nonstandard_ends':'invdT3prime–3prime andGterminalnucleoside3OH'})
    b.op('ligate_p7','SourcecustomP7 ligation BEFORETDP2',S.LIGATION,((p7,R.STRUCTURAL),(ligase,R.CATALYST)),p7_contact(p7.state, b.x.state), state=sealed_p7_reference(sheared_end))
    b.clean('p7_clean','SourceAMPure78:90/elute50ulTris')
    unmasked_end = sealed_p7_reference(sheared_end, tdp2_unmasked=True)
    b.op('tdp2','Source3ul10uMhumanTDP2+50ulreactionbuffer/50ulDNA1h37C',S.CHEMICAL_CONVERSION,(b.stock('tdp2_enzyme','Source recombinant humanTDP2'),b.stock('bsa','SourcephysicalBSAinTDP2buffer',K.MOLECULAR,R.STRUCTURAL),b.cond('tdp2_buffer','Source100mMTrisOAc/100mMNaOAc/2mMMgOAc/2mMDTT/200ug/mlBSA addedbuffer; final dilution sourcequalified')), state=unmasked_end)
    b.clean('tdp2_clean','SourceAMPure103:103/elute52ulTris')
    p5=g.input('p5','SourceTable5customP5 selecteddose; wholekitdoseunassembled',K.ADAPTER,state=p5_adapter_end(),chemical_state={'source_ordering':SOURCE_ORDERINGS['p5top']+' ; '+SOURCE_ORDERINGS['p5bottom'],'nonstandard_ends':'invdT3prime–3prime andAterminalnucleoside3OH'})
    p5_geometry, p5_product = p5_contact_and_seal(b.x.state, p5.state)
    b.op('ligate_p5', 'INFERRED — ligate P5 at the TDP2-unmasked DNA end', S.LIGATION,
         ((p5,R.STRUCTURAL),b.stock('p5_ligase','Source secondligation preparation catalyst; exacthistoricalstockunassembled')),
         p5_geometry, state=p5_product)
    b.clean('p5_clean','SourceAMPure78:90/elute17ul')
    g.declare_reviewed_scope(
        ('pk', 'proteinase', 'glycogen', 'precip_conditions', 'carrier', 'precipitate_condition',
         'precipitate', 'endprep', 'p7', 'ligate_p7',
         'p7_clean_condition', 'p7_clean', 'tdp2_enzyme', 'tdp2_buffer', 'bsa', 'tdp2',
         'tdp2_clean_condition', 'tdp2_clean', 'p5', 'p5_ligase', 'ligate_p5',
         'p5_clean_condition', 'p5_clean'),
        'Published CC-seq, DNA end repair and adapter ligation, PMC6813358 line 217 and '
        'Supplementary Figure 1a,d and Table 5. The paper names the initial kit and the later reaction classes. '
        'Exact historical kit and second ligation stocks remain unassigned.')
    g.declare_reviewed_scope((kit.id, 'kit_components', ligase.id),
                             kit_source + '; same-kit comparison without assigning the study revision.')
    b.qubit('qubit2', 'Withdraw 2 µL from the 17 µL P5-ligated stock', '15 µL PCR input',
            'Qubit; assay kit unassigned')
    pcr_source = 'NEB E7645/E7103 Ultra II manual version 6.1_5/20, p. 7; historical study formulation unresolved'
    master_mix = g.input('pcr_master_mix', 'Ultra II PCR master mix; exact historical stock open',
                         K.MOLECULAR, source=pcr_source)
    enzyme = g.product('pcr_enzyme', 'Polymerase contribution in the master mix', K.CATALYST)
    nucleotide = g.product('pcr_nucleotides', 'Nucleotide contribution in the same mix', K.MOLECULAR)
    g.react('pcr_mix_components', 'Identify the amplification functions in the PCR master mix',
            S.GENERIC, ((master_mix, R.TEMPLATE),), (enzyme, nucleotide),
            changes_molecule=False, source=pcr_source)
    g.declare_reviewed_scope((master_mix.id, 'pcr_mix_components'), pcr_source)
    p5_footprint = Construct([Segment('Reference P5 universal-primer 3′ tract', TRUSEQ_READ1,
                                      inferred=True)], name='Compatible P5 universal-primer tract')
    forward_primer = b.stock('p5_pcr_primer', 'Universal primer at P5; reference pairing tract only',
                            K.OLIGO, R.STRUCTURAL, state=p5_footprint, inferred=True)
    p7_footprint = Construct([Segment('Reference P7 indexed-primer 3′ tract', TRUSEQ_READ2,
                                      inferred=True)], name='Compatible P7 indexed-primer tract')
    reverse_primer = b.stock('p7_pcr_primers', 'Indexed pool at P7; reference pairing tract only',
                            K.OLIGO, R.STRUCTURAL, state=p7_footprint, inferred=True)
    geometry = StrandPCRGeometry(
        b.x.state, (
            PCRStrandContact('sealed strand', reverse_primer[0].id, p7_footprint, len(p7_footprint)),
            PCRStrandContact('Regional genomic partner', forward_primer[0].id,
                             p5_footprint, len(p5_footprint)),
        ),
        'INFERRED — each compatible primer 3′ tract spans its corresponding custom '
        'adapter core and genomic-side dA in the selected ligated class. Exact study '
        'primer stocks, 5′ tails and occupied sites remain open.',
    )
    p7_copy, _ = geometry.bindings()
    amplified = Scene.duplex(
        p7_copy.product().segments,
        label='INFERRED — regional amplified duplex with both adapter intervals',
    )
    amplified.note('top', 'The two reference tracts delimit this represented region. '
                           'Full flow-cell tails and study index are outside the model.')
    b.op('pcr', 'INFERRED — two compatible regional contacts in Ultra II enrichment', S.PCR, (
        forward_primer, reverse_primer,
        (enzyme, R.CATALYST), (nucleotide, R.NUCLEOTIDES),
    ), state=amplified, geometry=geometry)
    b.op('pcr_dilution', 'Dilute the amplified library with 50 μL of 10 mM Tris-HCl',
         S.GENERIC, (b.cond('pcr_dilution_buffer', '10 mM Tris-HCl'),), state=b.x.state)
    b.clean('pcr_clean', 'Isolate amplified DNA with AMPure XP at 84:100 beads to input '
            'and elute in 30 μL of 1 mM Tris-HCl, pH 8.1')
    qc_source = 'Gittens et al., PCR and deep sequencing Methods, PMC6813358 lines 221–225'
    size_window = g.input('size_select_window', 'BluePippin 200–600 bp selection window',
                          K.SELECTION, source=qc_source)
    selected = g.product('size_select_kept', 'Recovered 200–600 bp library fraction',
                         K.MOLECULAR, state=b.x.state)
    excluded = g.product('size_select_waste', 'Physically excluded size-selection fraction',
                         K.WASTE)
    g.react('size_select', 'Recover the selected 200–600 bp library fraction', S.SELECTION,
            ((b.x, R.TEMPLATE), (size_window, R.SELECTION)), (selected, excluded), source=qc_source)
    g.discard(excluded, 'Outside the collected BluePippin fraction.')
    g.declare_reviewed_scope(('p5_pcr_primer', 'p7_pcr_primers', 'pcr', 'pcr_dilution_buffer',
                              'pcr_dilution', 'pcr_clean_condition', 'pcr_clean', size_window.id,
                              'size_select'), qc_source)
    b.x = selected
    qc_aliquot = g.product('bioanalyzer_qc', 'Bioanalyzer molarity-measurement aliquot', K.QC, state=b.x.state)
    production = g.product('bioanalyzer_production', 'Size-selected production stock', K.MOLECULAR,
                           state=b.x.state)
    g.react('bioanalyzer', 'Allocate size-selected DNA for molarity assessment',
            S.SPLIT, ((b.x,R.TEMPLATE),), (production,qc_aliquot),
            changes_molecule=False, source=qc_source)
    analyzer = g.input('bioanalyzer_instrument', 'Agilent Bioanalyzer', K.CONDITION, source=qc_source)
    measured = g.product('bioanalyzer_measured', 'Assayed Bioanalyzer aliquot', K.QC)
    g.react('measure_molarity', 'Measure molarity on the analytical aliquot',
            S.GENERIC, ((qc_aliquot,R.TEMPLATE),(analyzer,R.CONDITION)), (measured,),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC,
                             'The study does not give a Bioanalyzer-based allocation rule for the pool.'))
    g.declare_reviewed_scope(('bioanalyzer', analyzer.id, 'measure_molarity'), qc_source)
    b.x = production
    return b.finish(
        'The Methods report 75-base MiSeq or 42-base NextSeq 500 mates. The matched '
        'untreated RPE-1 archive runs SRR8670109 and SRR8670118 have variable '
        'deposited mate lengths. The instrument cycle masks, index acquisition and '
        'occupied sequencing-primer sites remain open.')
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import re
    c=Check();g=protocol_graph();c('P7 before unmask',g.steps['tdp2'].inputs[0].material,'p7_clean_kept');c('No secondendprep',g.steps['ligate_p5'].inputs[0].material,'tdp2_clean_kept');c('Qubitactualaliquot',g.terminals['qubit1_measured'].disposition,Disposition.QC);c('Qubitnotwholeproduction',g.steps['endprep'].inputs[0].material,'qubit1_production');c('SecondQubitnotPCR',g.steps['pcr'].inputs[0].material,'qubit2_production');c('Silicaunretainedopen',g.terminals['silica_unbound'].disposition,Disposition.UNRESOLVED);c('Actualcolumnpool',g.steps['elution_pool'].kind,S.POOL);c('OthercolumneluatesderivefromsameinitialDNA',g.steps['peer_silica'].inputs[0].material,'column_aliquot_others')
    c('P5wholeupper',P5TOP,'ACACTCTTTCCCTACACGACGCTCTTCCGATCT');c('P5wholelowerinclinvT',P5BOTTOM,'GATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTT');c('P7wholeupperinclinvT',P7TOP,'GATCGGAAGAGCACACGTCTGAACTCCAGTCACT');c('P7wholelower',P7BOTTOM,'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT')
    c('Invertedbaseinventoryretained',sum(len(z.top)for z in adapter(7).strands['top'].segs),len(P7TOP));c('Privatepartial',bool(g.publication_problems()),True)
    c('Each column receives its own first-pass flowthrough before washing',
      [(g.steps[key + 'reapply_flowthrough'].inputs[0].material,
        g.steps[key + 'wash'].inputs[0].material) for key in ('', 'peer_')],
      [('silica_flowthrough', 'silica_bound'), ('peer_silica_flowthrough', 'peer_silica_bound')])
    c('Separate ligation supply enters after the Ultra II end-prep contributions',
      (tuple(port.material for port in g.steps['endprep'].inputs[1:]),
       g.steps['ligate_p7'].inputs[-1].material),
      (('kit_endprep_enzyme', 'kit_nucleotides', 'kit_prep_buffer'), 'kit_ligase'))
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-019-12802-5_supp_41467_2019_12802_MOESM1_ESM.pdf.txt'
    if have(c,Source(path,'https://doi.org/10.1038/s41467-019-12802-5')):
        text=re.sub(r'\s+','',path.read_text())
        c('SourceP5wholeupper',P5TOP in text,True)
        c('SourceP5loweroriginalorientationmods',('Ti'+P5BOTTOM[:-1][::-1]+'p') in text,True)
        c('SourceP7upperwholemods',('p'+P7TOP[:-1]+'Ti') in text,True)
        c('SourceP7loweroriginalorientation',P7BOTTOM[::-1] in text,True)
    c.report()
if __name__=='__main__':selftest()
