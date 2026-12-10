"""Historical LoopSeq SSC v1.7 operational route; proprietary chemistry unassembled."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment,MolecularState,Workflow,workflow_from_protocol_graph,workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from adapter_ligation import AdapterLigationGeometry
from page import head,info
import seqprimers as sp
PAGE_FILE='chem.html'
TITLE='LoopSeq — historical SSC v1.7 operational library model'
SOURCE='Published DOI10.1186/s40168-021-01072-3 PMC8179091 Methods; directly linked LoopSeq16S/16S18S MicrobiomeSSC24Plex manual printedVersion1.7(July2019),SectionsI–IV'
MANUAL='gh_LoopSeq_16S_16S18S_Microbiome_SSC_Manual_v1p7.pdf.txt'
LIMIT='Private partial historical v1.7 model. The intended A-tailing geometry is inferred from Section 4.1. Kit polymers, barcode widths, mix/enzyme identities, full strand/end geometry and exact read-primer and index placement remain unassembled. Barcode distribution is the source-declared operation, not a computed transposase, circularization or nicking mechanism. The current vendor protocol is not substituted.'
POOL_INDEXES = (
    ('P1', 'D701', 'ATTACTCG'),
    ('P2', 'D702', 'TCCGGAGA'),
    ('P3', 'D703', 'CGCTCATT'),
    ('P4', 'D704', 'GAGATTCC'),
)

def unknown_scene():
    sc=Scene();sc.strand('unknown',[Segment('source polymers','[unassembled kit and molecular geometry]',placeholder=True)])
    sc.note('unknown','Unassembled scope, not a source-disclosure absence claim.');return sc

def a_tailed_fragment():
    """Representative substrate end geometry for the manual's §4.1 operation."""
    fragment = Segment('unknown paired fragment', 'N' * 24, placeholder=True)
    tail = Segment('3′ dA', 'A', inferred=True)
    scene = Scene()
    scene.strand('fragment', [fragment, tail], label='INFERRED end-prepared fragment')
    scene.anneal('opposite strand', [fragment, tail], to='fragment',
                 pair=(fragment.name, fragment.name))
    for strand in scene.strands:
        scene.ligation_end(strand, tail.name, kind='cohesive',
                           polarity='3-prime', owner='substrate')
    return scene


def sequence_class(label, *, umi=False, sample=False):
    """Show an identifier on a selected material class without assigning its register."""
    sc = Scene()
    sc.strand('molecule', [Segment('Source fragment class', 'N' * 24, placeholder=True)], label=label)
    if umi:
        sc.note('molecule', 'Parent-molecule UMI retained. Its sequence and position remain open.')
    if sample:
        sc.note('molecule', 'The source declares a distinct sample tag for demultiplexing.')
    return sc


def pool_index_interval(label):
    """Show P1 in the orientation printed in the manual's Illumina Index Table."""
    primer, illumina_id, bases = POOL_INDEXES[0]
    scene = Scene()
    scene.strand('index', [
        Segment('unplaced 5′ flank', '[unknown flank]', placeholder=True),
        Segment(f'{primer} / {illumina_id}', bases),
        Segment('unplaced 3′ flank', '[unknown flank]', placeholder=True),
    ], label=label)
    scene.note('index', 'Only the reported pool-index interval is shown. Its position relative '
               'to the sample tag, parent UMI and read sites remains open.')
    return scene


def cleanup(g,key,x,label,*,kind=K.MOLECULAR):
    sel=g.input(key+'_selection',label,K.SELECTION)
    out=g.product(key+'_kept','Eluted DNA after '+label,kind,state=x.state)
    waste=g.product(key+'_waste','Removed unbound/wash fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(out,waste));g.discard(waste,'Discard unbound supernatant/washes at bead separation; retained DNA eluted into fresh tube')
    return out

def transform(g,key,x,label,reagents,kind=S.GENERIC,*,state=None):
    catalyst=g.input(key+'_reagents',reagents,K.CATALYST)
    y=g.product(key+'_product',label+' reaction including residual reagents/products',K.MOLECULAR,state=x.state if state is None else state)
    g.react(key,label,kind,((x,R.TEMPLATE),(catalyst,R.CATALYST)),(y,));return y

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='illustrative_example',example_description='Two symbolic sample classes a/b illustrate the historical up-to24well workflow. Sample count/identities are not an actual experiment; no sequence-exact kit molecule invented.')
    products=[]
    for key in ('a','b'):
        x=g.input(key+'_dna','Independent genomic DNA sample '+key+'; symbolic class from source24well workflow',K.MOLECULAR,state=sequence_class('Independent input DNA aliquot'),primary=True)
        mix=g.input(key+'_barcoding','Source predispensed Barcoding Adapters: actual molecular stock, sequences and other mix constituents unassembled',K.MOLECULAR)
        y=g.product(key+'_assigned','Sample/molecule-barcoded target material in '+key+'; other reaction species retained',K.MOLECULAR,state=sequence_class('Barcoded original DNA', umi=True, sample=True))
        # The kit's source-named PCR is intentionally a coarse operation here:
        # neither two primers nor a single symmetric primer species is assigned.
        g.react(key+'_assignment','Section1.2 Barcode Assignment PCR,2cycles; internal kit reactants unassembled',S.GENERIC,((x,R.TEMPLATE),(mix,R.STRUCTURAL)),(y,))
        z=transform(g,key+'_inactivation',y,'Section1.3 PCR inactivation','Source Inactivation Enzyme SSC; chemical mechanism unassembled')
        clean=cleanup(g,key+'_cleanup',z,'Section1.4 SPRIselect cleanup')
        q=g.product(key+'_qc','Separate aliquot for destructive calibration qPCR',K.QC)
        rest=g.product(key+'_remaining','Untransferred cleaned sample '+key,K.MOLECULAR,state=clean.state)
        g.react(key+'_qc_aliquot','Take calibration qPCR aliquot',S.SPLIT,((clean,R.TEMPLATE),),(q,rest))
        g.mark_terminal(Terminal(q.id,Disposition.QC,'Dedicated analytical aliquot; calibration amplicons do not enter library pool.'))
        chosen=g.product(key+'_calibrated','Source-calibrated input aliquot for barcode amplification',K.MOLECULAR,state=rest.state)
        unused=g.product(key+'_unused','Sample not transferred after calibration',K.MOLECULAR)
        g.react(key+'_normalization','Dilute and choose molecule-count-based aliquot',S.SPLIT,((rest,R.TEMPLATE),),(chosen,unused))
        g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferred sample fate not assigned; no disposal inferred.'))
        amp=g.input(key+'_ampmix','Source Amplification Mix SSC; exact oligos/polymerase unassembled',K.CATALYST)
        amplified=g.product(key+'_amplified','Barcoded sample '+key+' after22cycle PCR',K.MOLECULAR,state=chosen.state)
        g.react(key+'_amplification','Section3.1 Barcode Amplification PCR,22cycles; internal kit reactants unassembled',S.GENERIC,((chosen,R.TEMPLATE),(amp,R.CATALYST)),(amplified,))
        aliquot=g.product(key+'_pool_aliquot','5uL from amplified sample '+key,K.MOLECULAR,state=amplified.state)
        remainder=g.product(key+'_amp_remainder','Unpooled amplified sample '+key,K.MOLECULAR)
        g.react(key+'_take_pool_aliquot','Take5uL for physical pool',S.SPLIT,((amplified,R.TEMPLATE),),(aliquot,remainder))
        g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Amplification remainder not presumed discarded.'))
        products.append(aliquot)
    pool=g.product('pool','Physical pool of distinct sample-tagged amplification aliquots',K.MOLECULAR,state=products[0].state)
    g.react('sample_pool','Section3.2:combine5uL from each source24well sample;two symbolic classes shown',S.POOL,tuple((x,R.TEMPLATE) for x in products),(pool,))
    clean=cleanup(g,'pooled_cleanup',pool,'Section3.2 SPRIselect cleanup')
    distributed=transform(g,'distribution',clean,'Section3.3 intramolecular barcode distribution20C15min then75C5min','Distribution Mix and Distribution Enzyme; exact chemistry unassembled',
                          state=sequence_class('Copies with distributed parent molecule identifiers', umi=True, sample=True))
    activated=transform(g,'activation',distributed,'Section3.4 activation20C2h','Activation Mix and Activation Enzyme; molecular mechanism unassembled')
    neutralized=transform(g,'neutralization',activated,'Section3.4 neutralization37C15min','Neutralization Enzyme; molecular mechanism unassembled')
    out=cleanup(g,'postactivation_cleanup',neutralized,'Section3.5 SPRIselect cleanup')
    fragmented_view = a_tailed_fragment()
    fragmented_view.note('fragment', 'The kit reports fragments carrying the parent UMI. Individual '
                         'barcode positions and geometry remain open.')
    fragmented=transform(g,'fragment_endprep',out,'INFERRED — Section 4.1 combined fragmentation, end repair and A-tailing (32°C for 5 min, 65°C for 30 min)','Fragmentation Mix and Fragmentation Enzyme; substrate end geometry shown, enzymatic identities open',S.FRAGMENTATION,state=fragmented_view)
    ligase=g.input('ligation_enzyme','Source Ligation Enzyme10uL',K.CATALYST)
    mix=g.input('ligation_mix','Source Ligation Mix40uL; ligating adapter polymers and other constituents unassembled',K.ADAPTER,state=unknown_scene())
    ligated=g.product('ligated','Section4.2 ligation reaction including residual fragments/reagents',K.MOLECULAR,
                      state=sequence_class('Adapter-bearing fragment class', umi=True, sample=True))
    g.react('ligation','Section4.2 Adapter Ligation20C15min',S.LIGATION,((fragmented,R.TEMPLATE),(mix,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
        geometry=AdapterLigationGeometry.unavailable(
            'Section 4.1 supports a representative dA-tailed substrate. The kit adapter end and sealed junction remain open.',
            fragmented.state, mix.state))
    clean=cleanup(g,'postligation_cleanup',ligated,'Section4.3 SPRIselect cleanup')
    indexmix = g.input('index_mix', 'Section 4.4 Index Master Mix (25 µL). '
                       'Internal oligos and other constituents remain open.', K.MOLECULAR)
    index_primer = g.input('index_primer', 'Section 4.4 selects one Index Primer (5 µL). '
                           'P1 illustrates the four options.', K.OLIGO,
                           state=pool_index_interval('P1 primer interval'))
    indexed = g.product('indexed', 'Section 4.4 amplified library with parent UMI, '
                        'sample tag and selected pool index', K.MOLECULAR,
                        state=pool_index_interval('Indexed library strand interval'))
    g.react('index_pcr', 'Section 4.4 adds the pool index by PCR', S.GENERIC,
            ((clean, R.TEMPLATE), (indexmix, R.STRUCTURAL), (index_primer, R.STRUCTURAL)),
            (indexed,))
    final = cleanup(g, 'postindex_cleanup', indexed, 'Section 4.5 SPRIselect cleanup', kind=K.LIBRARY)
    g.sequence(final, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='The published mock-community 16S run demonstrates NextSeq 500 paired-end 150 bp '
                   'acquisition. This is a reference acquisition for the illustrative kit workflow. '
                   'The matched public archive provides assembled synthetic long reads. Exact '
                   'read-primer contacts, UMI cycle placement and acquired index roles remain open.',
    ))
    # Literal source-reviewed recipe inventory, parameterized only over the two
    # explicitly illustrative sample classes; never discovered from graph nodes.
    for k in ('a','b'):
        g.declare_reviewed_scope(tuple(k+t for t in ('_dna','_barcoding','_assignment','_inactivation_reagents','_inactivation','_cleanup_selection','_cleanup','_qc_aliquot','_normalization','_ampmix','_amplification','_take_pool_aliquot')),SOURCE)
    g.declare_reviewed_scope(('sample_pool','pooled_cleanup_selection','pooled_cleanup','distribution_reagents','distribution','activation_reagents','activation','neutralization_reagents','neutralization','postactivation_cleanup_selection','postactivation_cleanup','fragment_endprep_reagents','fragment_endprep','ligation_enzyme','ligation_mix','ligation','postligation_cleanup_selection','postligation_cleanup','index_mix','index_primer','index_pcr','postindex_cleanup_selection','postindex_cleanup'),SOURCE)
    g.declare_reviewed_scope(('postindex_cleanup_kept',),
                             'Historical manual §4.5 final elution and p. 10 Sequencing.')
    g.add_source_item(SourceItem('unassembled_source','Remaining original/kit chemistry and complete sequenced library',LIMIT))
    return g

def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['postindex_cleanup_kept']
    start = graph.materials['a_dna'].state
    route = Workflow(MolecularState('Representative analytical DNA aliquot',
                                     tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('a_assigned', 'The kit assigns a parent-molecule UMI and a sample tag',
         'The two identifiers distinguish the source molecule and source sample. The molecular contacts remain open.'),
        ('pool', 'Amplified copies from the separately identified samples are pooled',
         'The calibration qPCR uses its own aliquot. The estimated molecule count guides the retained input allocation.'),
        ('distribution_product', 'Copies retain the parent identifier at distributed positions',
         'The source reports intramolecular distribution. Its reaction geometry and exact registers remain open.'),
        ('fragment_endprep_product', 'INFERRED — fragmentation and end preparation produce adapter-ready DNA',
         'The selected duplex illustrates opposing 3′ dA ends. Barcode-bearing fragments retain the parent association.'),
        ('ligated', 'Adapter ligation adds sequencing adapters to the fragments',
         'The kit reports this ligation. The exact junction remains open.'),
        ('postindex_cleanup_kept', 'Index PCR adds a pool identifier',
         'P1 illustrates one pool-index choice. Its register and the index acquisition in the study remain open.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p><a href="01_loopseq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', 150, 'One end of a fragment used in UMI-grouped consensus assembly.', 'include'),
            sp.read_spec('Read 2', 150, 'Opposite fragment end for the same assembly.', 'include'),
        ), plan.limitation),
        info('<a href="https://www.ncbi.nlm.nih.gov/sra/SRX8668195">SRX8668195 / SRR12148161</a> '
             'identifies an assembled synthetic-long-read deposit. The run lists 30,912,267 bases '
             'across 21,528 records, about 1,436 bases per record. These are stored assemblies.'),
        info('The parent UMI groups reads before reconstruction. The sample tag separates the contributing '
             'libraries. Exact barcode cycles and dedicated index reads remain open.'),
        '<h2>From the barcoded analytical aliquot to the short-read library</h2>',
        workflow_panel(route),
        '<details><summary>Full illustrative barcode assignment, calibration and cleanup</summary>',
        workflow_panel(workflow_from_protocol_graph(graph,'postindex_cleanup_kept')), '</details>',
        '<details><summary>Historical kit pool-index choices</summary>',
        '<table><thead><tr><th>Index Primer</th><th>Illumina ID</th><th>Indexing sequence</th></tr></thead><tbody>',
        *(f'<tr><td>{primer}</td><td>{ident}</td><td><code>{bases}</code></td></tr>'
          for primer, ident, bases in POOL_INDEXES),
        '</tbody></table></details>',
        info('The candidate fragment geometry is inferred from the historical kit description.'),
        '</main>',
    ))

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Private incomplete model',g.publishable,False)
    c('Two sample classes are explicitly illustrative',g.representation,'illustrative_example')
    c('Source barcoding reagent is a physical molecular contribution',(g.materials['a_barcoding'].kind,next(p.role for p in g.steps['a_assignment'].inputs if p.material=='a_barcoding')),(K.MOLECULAR,R.STRUCTURAL))
    c('Source index allocations are molecular supplies',g.materials['index_mix'].kind,K.MOLECULAR)
    c('No false completion marker','data-protocol-complete=' in render_page(),False)
    c('Sample pool contains only post-amplification aliquots',[i.material for i in g.steps['sample_pool'].inputs],['a_pool_aliquot','b_pool_aliquot'])
    c('Distribution starts after physical pool cleanup',g.steps['distribution'].inputs[0].material,'pooled_cleanup_kept')
    c('Neutralization follows activation',g.steps['neutralization'].inputs[0].material,'activation_product')
    c('Ligation follows combined fragmentation/end preparation',g.steps['ligation'].inputs[0].material,'fragment_endprep_product')
    c('IndexPCR follows physical ligation cleanup',g.steps['index_pcr'].inputs[0].material,'postligation_cleanup_kept')
    c('Unassembled geometry does not assert undisclosed ends','[adapter overhang not reported]' in render_page(),False)
    c('Calibration aliquot stays outside pool',g.terminals['a_qc'].disposition,Disposition.QC)
    p=sources_root()/Path(__file__).resolve().parents[1].name/MANUAL
    if p.exists():
        text=' '.join(p.read_text().split())
        for part in ('Version 1.7','July 2019','3.3. Barcode Distribution','3.4. Barcode Activation and Neutralization'):
            c('Historical manual identity/operation '+part,part in text,True)
        c('Printed pool index sequence column',
          ' '.join(bases for _, _, bases in POOL_INDEXES) in text, True)
    else:c.skip('Historical manual identity','External original unavailable')
    c.report()
