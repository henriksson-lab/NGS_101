"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SourceCoverage, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry
import seqprimers as sp
from circular import CircularizationGeometry
from protocol_model import closed_circle, role

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), catalyst_stock=None, state=None, condition=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION, S.CIRCULARIZATION}
    stock = catalyst_stock or g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    if condition is not None:
        inputs.append((g.input(key + '_condition', condition, K.CONDITION), R.CONDITION))
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = PCRGeometry.unavailable(x.state, reason='The upstream circle-derived cDNA is the template. Native junction sequence and occupied primer sites remain open.')
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    if kind == S.CIRCULARIZATION:
        kwargs['geometry'] = CircularizationGeometry.known(
            'single-strand intramolecular ligation',
            statement='Representative RNA circles join the transcript 3′ and 5′ ends in the T4 RNA ligase reaction. '
                      'Native termini and the composition of the reaction mixture remain open.')
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, source=None):
    condition = g.input(key + '_condition', label, K.CONDITION, source=source)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR, state=x.state, source=source)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE, source=source)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste), source=source)
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR, state=x.state)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay), changes_molecule=False)
    return kept, assay


from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
from chemdraw import feature
PAGE_FILE = 'circtail-seq.html'
SOURCE='PublishedPMC4748824 Results60–78/Methods150–160; publishedSupplementaryMethodsteps1–12/TableS1p2rendered. Riley et al. 2014, PMC4265583 author manuscript §3.4 steps 5–7 reviewed for gel recovery.'
RT={'co1':'GTAATGAGTACGTTGTAAAACTG','co3p':'AAACCCTCCTCCTCTGGCGGT'}
REV={'co1':'ACTTAAGCACACAAGACATAG','co3p':'GCCTTTTTATTCAATTTTAAACAATCC'}
FWD={'co1':'TTTTATATTTTTTTTTGACAAG','co3p':'AGGGTTTAGTTGGAATGAA'}
INDEX={('co1','a'):'CGATGT',('co1','b'):'TGACCA',('co3p','a'):'ACAGTG',('co3p','b'):'CAGATC'}

def primer_scenes(gene,replicate):
    if gene not in RT or replicate not in {'a','b'}:raise ValueError('Source-definedgene/primerpair required')
    rev=Scene();rev.strand('rev',[Segment('P5',P5),Segment('SourceRead1arm',TRUSEQ_READ1[4:]),Segment('Source5Ndiversityoffset','N'*5,placeholder=True),Segment('Sourcegene-specificreverse',REV[gene])])
    fwd=Scene();fwd.strand('fwd',[Segment('P7',P7),Segment('Source6ntsampleindex',INDEX[gene,replicate],feature=feature('circtail.sample','sample_index','fixed',note='TableS1boldsamplebarcode;notUMI')),Segment('SourceRead2arm',TRUSEQ_READ2),Segment('SourceNNdiversityoffset','N'*(4 if replicate=='a' else 6),placeholder=True),Segment('Sourcegene-specificforward',FWD[gene])])
    return rev,fwd

def aliquot(g,key,x,used,rest):
    a=g.product(key+'_used',used,K.MOLECULAR,state=x.state);b=g.product(key+'_rest',rest,K.MOLECULAR,state=x.state)
    g.react(key,'Physicalsourcealiquot;remainderallocationunassigned',S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.UNRESOLVED,'Unusedsourcefraction,notchemicalwaste'));return a

def protocol_graph_for(gene='co1',replicate='a'):
    rev,fwd=primer_scenes(gene,replicate)
    g=ProtocolGraph('circTAIL-seq '+gene+' primer'+replicate+' — source-selected partial path',authority=SOURCE,representation='published_instance')
    x=g.input('rna','Source5ugDNase-treatedtotalTbruceiRNA;oneindependentbiologicalsample',K.MOLECULAR,primary=True)
    x=op(g,'circle',x,'T4 RNA ligase joins each RNA 3′ end to its own 5′ end',S.CIRCULARIZATION,reagent='T4RNAligase/RNaseinhibitor/Tris-acetate/ammonium-acetate/Mg/DTT/ATP',condition='200 µL reaction, overnight at room temperature, 25 µM ATP',state=closed_circle('Representative RNA circle',(role('transcript 5′ region'),role('3′ end with non-templated tail')),closure_label='3′ end joined to the 5′ end'),product='RNAcirclespluslinearRNA/intermolecularchimeras/reagents; no perfectintramolecularpuritypredicted')
    rna_workup_source = 'Gazestani et al., Methods: Generation of circTAIL amplicon libraries'
    x = clean(g, 'rna_aqueous', x, 'Extract the ligation mixture with phenol:chloroform at pH 5.2',
              source=rna_workup_source)
    x = clean(g, 'rna_precipitate', x, 'Precipitate the RNA overnight and retain the pellet',
              source=rna_workup_source)
    x = clean(g, 'rna_pellet_wash', x, 'Wash the RNA pellet and remove the wash liquid',
              source=rna_workup_source)
    water = g.input('rna_resuspension_water', '20 µL water', K.CONDITION,
                    source=rna_workup_source)
    recovered = g.product('resuspended_rna', 'RNA resuspended for reverse transcription',
                          K.MOLECULAR, state=x.state, source=rna_workup_source)
    g.react('resuspend_rna', 'Resuspend the washed RNA pellet in water', S.GENERIC,
            ((x, R.TEMPLATE), (water, R.CONDITION)), (recovered,),
            changes_molecule=False, source=rna_workup_source)
    x = recovered
    x=aliquot(g,'rt_input',x,'Source1ugrecoveredRNAinto20ulRT','RemainingrecoveredRNA;mass/yieldnotinferredfrom5uginput')
    primers=[]
    for target,bases in RT.items():
        sc=Scene();sc.strand(target,[Segment('SourceRTprimer',bases)]);primers.append(g.input('rt_'+target,'Published'+target+'cDNAprimer;allgene-specificprimerssourcepoolmembershipbeyondTableS1unassigned',K.OLIGO,state=sc))
    precursor = scene('Representative circle-derived cDNA', '[gene 3′ region and tail / gene 5′ region]')
    precursor.strand('parent RNA', [Segment('Source circular RNA and possible off-path templates',
                                           '[retained RNA]', placeholder=True)],
                     label='The parent RNA remains in the direct RT mixture')
    precursor.note('Representative circle-derived cDNA', 'The source places each RT primer 3′ of the reverse PCR primer site. '
                             'The occupied sites and junction bases remain unassigned.')
    x=op(g,'rt',x,'Episcript RT with the gene-specific primer pool',S.REVERSE_TRANSCRIPTION,
         reagent='Episcript/source RT buffer; 2 pmol each primer',structural=tuple(primers),
         product='Circle-derived cDNA with residual RNA, primers and other reaction components',
         state=precursor)
    x=aliquot(g,'production_input',x,'SourcecDNAproductioninput;0.25ulperstatedreaction/scalingto100ulunassigned','Remaining20ulRTpreparationafteroptimization/productionallocations;exactvolumenotassigned')
    fp=g.input('fwd','Published'+gene+'3primefwd'+replicate+'indexedprimer',K.OLIGO,state=fwd);rp=g.input('rev','Published'+gene+'5primereverseprimer',K.OLIGO,state=rev)
    aliquots=tuple(g.product('reaction_'+str(i),'One20ulaliquotofsource100ulproductionPCR',K.MOLECULAR,state=x.state) for i in range(5))
    c=g.input('pcr_mix','SourceKAPA2GRobust/buffer/weighted8mMdGTP,dCTP/12mMdTTP,dATP;whetherprintedstockorfinalunassigned',K.CATALYST)
    mix=g.product('production_mix','Source100ulPCRmastermixwithtemplateandpairedprimers',K.MOLECULAR,state=x.state)
    production_source = ('Gazestani et al., Methods: Generation of circTAIL amplicon libraries; '
                         'Supplementary Method step 12 and Supplementary Table 1.')
    g.react('assemble_pcr','Combine the production cDNA and PCR supplies',S.GENERIC,
            ((x,R.TEMPLATE),(fp,R.STRUCTURAL),(rp,R.STRUCTURAL),(c,R.CATALYST)),(mix,),
            changes_molecule=False,source=production_source)
    g.react('split_reactions','Divide the production mix into five PCR aliquots',S.SPLIT,
            ((mix,R.TEMPLATE),),aliquots,changes_molecule=False,source=production_source)
    g.declare_reviewed_scope(('production_input','fwd','rev','pcr_mix','assemble_pcr','split_reactions'),
                             production_source)
    junction = Segment('Circle junction interval', 'N' * 24, placeholder=True,
                       note='Illustrative span. Native sequence and interval length remain open.')
    reverse_end = rev.strands['rev'].segs
    forward_end_copy = complement_segments(fwd.strands['fwd'].segs, suffix=' copy')
    duplex = Scene.duplex(
        [replace(part, inferred=True) for part in [*reverse_end, junction, *forward_end_copy]],
        label='Representative full-length amplicon with primer-derived ends',
    )
    products = []
    cycle_count = 33 if gene == 'co1' else 32
    for i, reaction in enumerate(aliquots):
        key = 'pcr_' + str(i)
        forward = g.product(key + '_forward', 'Forward primer contribution in this aliquot',
                            K.OLIGO, state=fp.state)
        reverse = g.product(key + '_reverse', 'Reverse primer contribution in this aliquot',
                            K.OLIGO, state=rp.state)
        enzyme = g.product(key + '_enzyme', 'KAPA contribution in this aliquot', K.CATALYST)
        g.react(key + '_components', 'Identify the co-present aliquot components',
                S.GENERIC, ((reaction, R.TEMPLATE),), (forward, reverse, enzyme),
                changes_molecule=False,source=production_source)
        products.append(op(g, key, reaction, 'INFERRED — PCR adds both primer-derived ends in one aliquot',
                           S.PCR, structural=(forward, reverse), catalyst_stock=enzyme,
                           state=duplex, condition=f'{cycle_count} PCR cycles'))
        g.declare_reviewed_scope((key + '_components', key, key + '_condition'), production_source)
    x = g.product('recombined', 'Recombined products from the five PCR aliquots',
                  K.MOLECULAR, state=duplex)
    g.react('recombine', 'Recombine the amplified aliquots', S.POOL,
            tuple((product, R.TEMPLATE) for product in products), (x,),
            changes_molecule=False,source=production_source)
    g.declare_reviewed_scope(('recombine',), production_source)
    gel_source = 'Gazestani et al., Methods: Generation of circTAIL amplicon libraries'
    gel = g.input('size_selection_gel', '6% native polyacrylamide–TBE gel',
                  K.SELECTION, source=gel_source)
    selected = g.product('selected_gel_slabs', 'Excised slabs containing the selected amplicons',
                         K.MOLECULAR, state=x.state, source=gel_source)
    excluded = g.product('unselected_gel', 'Gel outside the excised slabs', K.WASTE,
                         source=gel_source)
    g.react('page', 'Excise from just below the expected minimum size through 150 bp above it',
            S.SELECTION, ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded),
            changes_molecule=False, source=gel_source)
    g.discard(excluded, 'Gel outside the selected interval does not enter the elution.')
    x = selected
    recovery_source = ('Gazestani et al., Methods: library generation, adapting Riley et al. '
                       '2014, PMC4265583 author manuscript §3.4 steps 5–7')
    eluent = g.input('gel_eluent', 'DNA elution buffer; circTAIL-seq uses 400 µL',
                     K.CONDITION, source=recovery_source)
    eluate = g.product('gel_eluate', 'DNA eluate with gel debris present',
                       K.MOLECULAR, state=x.state, source=recovery_source)
    g.react('elute_dna', 'Disperse the excised gel and elute DNA', S.EXTRACTION,
            ((x, R.TEMPLATE), (eluent, R.CONDITION)), (eluate,),
            changes_molecule=False, source=recovery_source)
    x = clean(g, 'gel_recovery', eluate, 'Recover DNA eluate through two spin columns',
              source=recovery_source)
    pellet = clean(g, 'dna_precipitation', x, 'Ethanol-precipitate the recovered DNA',
                   source=gel_source)
    water = g.input('dna_resuspension_water', '15 µL water per sample', K.CONDITION,
                    source=gel_source)
    x = g.product('resuspended_dna', 'Recovered amplicons in water for library QC',
                  K.MOLECULAR, state=pellet.state, source=gel_source)
    g.react('resuspend_dna', 'Resuspend the DNA pellet for library QC', S.GENERIC,
            ((pellet, R.TEMPLATE), (water, R.CONDITION)), (x,),
            changes_molecule=False, source=gel_source)
    x, bioanalyzer = qc(g, 'bioanalyzer', x, 'Allocate a Bioanalyzer quality and quantity aliquot')
    measured = g.product('bioanalyzer_measured', 'Assayed amplicon material', K.QC)
    amount = g.product('bioanalyzer_pool_amount', 'Bioanalyzer-derived quantity for pool allocation', K.CONDITION)
    g.react('measure_bioanalyzer', 'Measure quality and quantity for pooling',
            S.GENERIC, ((bioanalyzer, R.TEMPLATE),), (measured, amount),
            changes_molecule=False, source='Published Methods, Sequencing')
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independent analytical material.'))
    x, kapa = qc(g, 'kapaqc', x, 'Allocate a KAPA amplifiability assay aliquot')
    g.mark_terminal(Terminal(kapa.id, Disposition.QC, 'Independent analytical material.'))
    other=g.input('other_libraries','Otherfivelibrariesfortheactualsix-libraryrun;identities/amountsunassigned',K.LIBRARY,primary=True)
    pool = g.product('pooled', 'Six-library pool guided by Bioanalyzer quantities',
                     K.MOLECULAR, state=x.state)
    g.react('pool', 'Combine six libraries using Bioanalyzer-determined amounts',
            S.POOL, ((x,R.TEMPLATE),(other,R.TEMPLATE),(amount,R.CONDITION)), (pool,),
            changes_molecule=False)
    phix=g.input('phix','IndependentdiversePhiXlibrary;sourcefractionunassigned',K.LIBRARY,primary=True);mixed=g.product('with_phix','PhysicalcircTAIL/PhiXloadingmixture',K.LIBRARY,state=pool.state)
    g.react('spike','SourcePhiXadditiontounderclusteredrun',S.POOL,((pool,R.TEMPLATE),(phix,R.TEMPLATE)),(mixed,))
    sequencing_source = 'Gazestani et al., published Methods: Sequencing and Read processing'
    instrument = g.input('miseq_v2', 'Illumina MiSeq, MiSeq v2 kit', K.CONDITION,
                         source=sequencing_source)
    submitted = g.product('submitted_mix', 'circTAIL-seq and PhiX mixture at acquisition',
                          K.LIBRARY, state=mixed.state)
    g.react('submit_mix', 'Submit the PhiX-supplemented library to the MiSeq',
            S.GENERIC, ((mixed, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((instrument.id, 'submit_mix', submitted.id), sequencing_source)
    library = Construct(duplex.strands['top'].segs, name='INFERRED — circTAIL-seq amplicon')
    g.sequence(submitted, SequencingPlan(
        library=library, primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        limitation='MiSeq v2 paired-end 150-base run. Reads are sorted by the primer-borne sample '
                   'barcode; the 4–6 nt diversity offsets are clipped from both mates. The index-read '
                   'settings are not reported. TruSeq Read 1 and Read 2 land on the printed primer tails.'))
    g.declare_reviewed_scope(('bioanalyzer', 'measure_bioanalyzer', 'kapaqc', 'other_libraries', 'pool',
                              'phix', 'spike', 'with_phix'), sequencing_source)
    g.add_source_item(SourceItem(
        'pending', 'Native transcript/circle and primer occupancy, PCR optimization allocations, '
                   'index acquisition, remaining run members and predecessor scope',
        'The private graph covers the selected paper route only. Source Tables and read processing '
        'do not establish full native junction or complete run assignments.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'recombined',
        'Reviewed 2026-12-21: the defining article, Supplementary Method steps 1–12 and Table S1 '
        'specify the drawn route; Riley et al. 2014 and Slomovic and Schuster 2013 were read; the '
        'Perrin et al. 2004 citations are introductory parallels with no procedural delegation. '
        'The junction and tail bases are the measured variable and stay placeholders. Optimization '
        'allocations, other run members and index-read settings are unreported study details, '
        'kept as labelled open values.'))
    g.declare_reviewed_scope((
        'rna', 'circle', 'circle_reagent', 'circle_condition', 'rna_aqueous', 'rna_aqueous_condition',
        'rna_precipitate', 'rna_precipitate_condition', 'rna_pellet_wash', 'rna_pellet_wash_condition',
        'rna_resuspension_water', 'resuspend_rna', 'rt_input', 'rt_co1', 'rt_co3p', 'rt', 'rt_reagent',
        'size_selection_gel', 'page', 'gel_eluent', 'elute_dna', 'gel_recovery', 'gel_recovery_condition',
        'dna_precipitation', 'dna_precipitation_condition', 'dna_resuspension_water', 'resuspend_dna',
    ), SOURCE)
    return g


def protocol_graph():return protocol_graph_for()
def render_page():
    from page import head, info
    from protocol_views import assemble_page, SequencingReadout, WorkflowSection

    graph = protocol_graph()
    return assemble_page(graph, (
        head('circTAIL-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>circTAIL-seq</h1>'
        '<p>Circularizing an RNA joins its 3′ tail to its own 5′ end. Gene-specific RT and PCR '
        'across that junction read the 3′ end and its non-templated tail in one amplicon.</p>'
        '<p><a href="https://doi.org/10.1261/rna.054494.115">Gazestani et al., RNA 2016</a></p>',
        info('The route follows the co1 replicate-a primer pair from Supplementary Table 1. '
             'All five PCR aliquots contribute to the recombined product. The junction interval is '
             'the measured 3′ end, tail and 5′ end and is drawn as a placeholder.'),
        '<h2>Circle-to-amplicon route</h2>',
        workflow_panel(walkthrough(graph)),
        SequencingReadout(
            'submitted_mix',
            caption='INFERRED — amplicon ends built by the printed primers; TruSeq Read 1 and Read 2 land on their tails.',
            note='Each mate first reads its 4–6-nt diversity offset, then the gene-specific primer and the '
                 'circle junction. Paired mates are merged to call the tail.'),
        '<details><summary>Full preparation with workups, PCR aliquots and pooling</summary>',
        WorkflowSection('Full circTAIL-seq preparation'), '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ))


def walkthrough(graph):
    from chemdraw import MolecularState, Workflow
    start = scene('Total RNA', '[transcript with 3′ tail]')
    route = Workflow(MolecularState('DNase-treated total T. brucei RNA', tuple(start.rows())),
                     track_graph=False)
    for key, action, note in (
        ('circle_product', 'T4 RNA ligase joins each RNA 3′ end to its own 5′ end',
         'The tail now sits directly upstream of the transcript 5′ end.'),
        ('rt_product', 'A gene-specific primer copies across the circle junction', ''),
        ('recombined', 'INFERRED — PCR adds both primer-derived ends',
         'The printed primers add P5/Read 1 and P7/index/Read 2 tails around the junction.'),
    ):
        route.react(action, graph.materials[key].state.rows(), name=action, note=note)
    return route


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();primer_scenes('co3p','b')
    c('ProductionaliquotsrecombinedonlyafterPCR',len(g.steps['recombine'].inputs),5)
    c('PCRtemplateisonephysicalreaction',g.steps['pcr_0'].inputs[0].material,'reaction_0')
    c('ProductionpoolfollowsindependentQCfractions',g.steps['pool'].inputs[0].material,'kapaqc_kept')
    c('PhiXisindependentphysicalspike',g.steps['spike'].inputs[1].material,'phix')
    c('RNAremainderretained',g.terminals['rt_input_rest'].disposition,Disposition.UNRESOLVED)
    c('Selected route is publishable',g.publication_problems(),[])
    lib=g.sequencing['submitted_mix'].library
    c('Amplicon carries both flow-cell ends',(lib.top()[:len(P5)],lib.top()[-len(P7):]),(P5,__import__('chemdraw').revcomp(P7)))
    src=Source(sources_root()/'circtail-seq__10.1261+rna.054494.115'/'rna.054494.115_supp_supp_054494.115_SuppMaterial.pdf.txt','get_sources --slugs circtail-seq__10.1261+rna.054494.115')
    if have(c,src,label='publishedTableS1'):
        t=''.join(src.path.read_text().split()).upper()
        for gene in RT:c('WholeRTprimer'+gene,RT[gene]in t,True)
        for gene in RT:
            for rep in ('a','b'):
                whole=P7+INDEX[gene,rep]+TRUSEQ_READ2+'N'*(4 if rep=='a' else 6)+FWD[gene]
                c('Wholeindexedprimer'+gene+rep,whole in t,True)
    c.report()
if __name__=='__main__':selftest()
