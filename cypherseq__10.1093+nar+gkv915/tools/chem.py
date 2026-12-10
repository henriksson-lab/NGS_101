from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import Scene,Segment,Construct,MolecularState,Workflow,feature,panel,workflow_from_protocol_graph,workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from page import head,info
from protocol_model import role
import seqprimers as sp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from chemdraw import revcomp
PAGE_FILE='chem.html'

class Operations:
    def __init__(self,g):self.g=g
    def op(self,key,x,label,reagent=None,state=None,chemical_state=None,*,kind=S.GENERIC):
        g=self.g;inputs=[(x,R.TEMPLATE)]
        if reagent:
            y=g.input(key+'_condition',reagent,K.CONDITION);inputs.append((y,R.CONDITION))
        y=g.product(key+'_out',label+'; preparation includes unremoved companion species',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,kind,inputs,(y,));return y
    def join(self,key,inputs,label,state=None,chemical_state=None,*,kind=S.GENERIC):
        g=self.g;y=g.product(key+'_out',label+'; reaction components remain until an explicit separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
        g.react(key,label,kind,tuple((x,R.TEMPLATE if i==0 or kind is S.POOL else R.STRUCTURAL)
                                    for i,x in enumerate(inputs)),(y,));return y
    def clean(self,key,x,label,*,state=None):
        g=self.g;z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Source physically retained fraction: '+label,K.MOLECULAR,
                    state=x.state if state is None else state)
        w=g.product(key+'_removed','Source physically removed fractions; exact composition/purity unassigned',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Only the source physical separation; no perfect selectivity asserted.');return y
    def split(self,key,x,label,other_label,other=Disposition.UNRESOLVED):
        g=self.g;y=g.product(key+'_production',label,K.MOLECULAR)
        z=g.product(key+'_other',other_label,K.MOLECULAR)
        g.react(key,'Source physical allocation: '+label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.terminals[z.id]=Terminal(z.id,other,other_label);return y,z
    def qc(self,key,x,label):
        g=self.g;y=g.product(key+'_production','Production preparation retained independently from analytical aliquot',K.MOLECULAR,state=x.state)
        z=g.product(key+'_assay',label,K.QC)
        g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,z));g.terminals[z.id]=Terminal(z.id,Disposition.QC,'Analytical aliquot does not become the sequencing substrate.');return y
    def opaque(self,key,x,label):
        g=self.g;y=g.product(key+'_out',label,K.MOLECULAR)
        g.react(key,label,S.MAGIC,((x,R.TEMPLATE),),(y,),reason='Selected originals establish this operational continuation; full molecular inventory/geometry remains unassembled.');return y

def finish(g,x,readout):
    g.sequence(x, SequencingPlan(library=cassette_readout_reference(), primers=READ_PRIMERS,
                                 acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
                                 limitation=readout))
    g.declare_reviewed_scope(tuple(g.materials)+tuple(g.steps),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unassembled source inputs, molecular geometry and directly linked targets',LIMIT));return g

def render_page():
    graph = protocol_graph()
    plan = graph.sequencing[ENDPOINT]
    first, reciprocal = library_copy_reference(
        graph.materials['ddpcr_production'].state,
        graph.materials['library_f'].state, graph.materials['library_r'].state)
    start = graph.materials['spike_out'].state
    route = Workflow(MolecularState('Prepared human analytical circles for the target enrichment assay',
                                     tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('rca_out', 'Rolling circle copying repeats the paired molecular tags',
         'Each copied unit contributes the same pair of seven-base tags and the adjacent insert. '
         'The new strand receives one biotin from its initiating primer.'),
        ('affinity_kept', 'Affinity recovery selects the biotin-bearing strands',
         'The selected copied strands remain separate from the original circles.'),
        ('shear1kb_out', 'Shearing releases fragments of the captured concatemers',
         'The example spans an N701-type sequencing cassette. Native fragmentation boundaries vary.'),
        (ENDPOINT, 'Limited PCR enriches fragments with compatible library arms',
         'The reverse primer lands on the reference fragment. A complete copy creates the forward-primer site. '
         'Complete native product geometry and assigned index remain open.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        sp.diagram(plan.library, plan.primers,
                   caption='INFERRED — read entries into one cassette-spanning human library reference'),
        sp.read_spec_table((
            sp.read_spec('Read 1', 'Unassigned', 'First seven-base molecular tag and adjoining insert sequence.', 'extract_then_include'),
            sp.read_spec('Read 2', 'Unassigned', 'Opposite seven-base molecular tag and adjoining insert sequence.', 'extract_then_include'),
            sp.read_spec('Index 1 (i7)', 'Unassigned', 'Sample index. The displayed N701 member is a cassette example.', 'demultiplex'),
        ), plan.limitation),
        info('The two molecular tags group reads from the same original insert. The separate sample '
             'index assigns the library. The human RCA experiment uses the reported target-directed copy.'),
        '<h2>From the recovered human circles to the analytical library</h2>', workflow_panel(route),
        '<details><summary>Conditional first and reciprocal PCR contacts</summary>',
        panel(first.rows(), caption='INFERRED — SI4 reverse primer on the cassette-spanning RCA reference'),
        panel(reciprocal.rows(), caption='INFERRED — SI4 forward primer on the first PCR daughter'),
        '</details>',
        '<details><summary>Human analytical enrichment, aliquots and library finishing</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, ENDPOINT, stop_steps={'spike'})), '</details>',
        '</main>',
    ))


from checks import Source,have
from storage import sources_root
import illumina as il
TITLE='CypherSeq — barcoded circular vector and targeted RCA route'
SOURCE='PublishedPMC4756847 Methods57–100/Fig1; publishedFile012SIworkbookTablesSI1/4/6/8,File007captionsS1–S2'
LIMIT='Private incomplete source graph. Source195ntcassetteN501/N701orN702sampleindexes differfromtwo7ntmoleculartags;pairedtagsidentifyduplexfamilies computationally. SelectedgraphmodelsCaOV3RCAenrichmentroute,notallTP53calibration/yeastinputs. DetailedMethodsalternativeT/AtailingusesKlenow whereasFig1caption saysTaq;thisdifferentvariantisnotmergedintogenomicblunt-endpreparationwithunassignedcloning/amplificationroute. Fullbackbone/genomic/covalentend/readgeometry andentrylibrarycloningbranchallocationunassembled;no perfectclonecapture/errorcorrection/yield.'
READ_PRIMERS = (
    sp.custom('Read 1', 'Nextera v1.0 Read 1 primer', 'GCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG', SOURCE),
    sp.custom('Read 2', 'Nextera v1.0 Read 2 primer', 'GCCTTGCCAGCCCGCTCAGAGATGTGTATAAGAGACAG', SOURCE),
    sp.custom('Index 1 (i7)', 'Nextera v1.0 Index Read primer', 'CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCG', SOURCE),
)
ENDPOINT='load_out'
@dataclass(frozen=True)
class TaggedCircleClass:
    left:str='N'*7
    right:str='N'*7
    insert:str|None=None
    def __post_init__(self):
        if any(len(x)!=7 or set(x)-set('ACGTN') for x in (self.left,self.right)):raise ValueError('Bothsource7nucleotidebarcodesrequired')
    @property
    def pair(self):return self.left,self.right
    def rca_copy(self):return RCAClass(self)
@dataclass(frozen=True)
class RCAClass:
    original:TaggedCircleClass
    new_strand_biotin_at_primer:bool=True
    biotin_per_repeat:bool=False
    original_circle_remains:bool=True
    def __post_init__(self):
        if self.biotin_per_repeat:raise ValueError('Biotincomesfromprimer,notNTPincorporationeachrepeat')

def cassette_inventory():
    sc=Scene();sc.strand('cassette',[Segment('unassembledlegacyNextera5arm','[legacy Nextera v1 arm]',placeholder=True),Segment('sourceleftmoleculartag','N'*7,placeholder=True,feature=feature('cypher.left','umi','random',note='Pairedwithright7nttagfor14basefamilyidentity')),Segment('sourceSmaIsite','CCCGGG'),Segment('sourcerightmoleculartag','N'*7,placeholder=True,feature=feature('cypher.right','umi','random',note='Pairedwithleft7nttag')),Segment('unassembledlegacyNextera3arm','[legacy Nextera v1 arm]',placeholder=True)],label='Sourcecassettecomponentinventory;sampleindexes/full195ntgeometryunassembled')
    return sc

def rca_primer():
    sc=Scene();sc.strand('primer',[Segment('sourcep53RCAprimer','GTGCAGCTGTGGGTTGATT')],mod5='biotin');return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);o=Operations(g)
    cassette=g.input('ultramer','Source195ntPAGEUltramerN701orN702;actualRCAindexallocationunreviewed',K.OLIGO,state=cassette_inventory())
    x=o.op('cassette_ds',cassette,'SourcePfuUltratwocyclesmakesdsDNAsequencingcassette;originalssDNA/primersremain','PfuUltra/Nexteraprimerpair')
    x=o.qc('smai_diagnostic',x,'SeparatesourceSmaIdigest/gelverificationaliquot;productioncassettecontinues')
    x=o.clean('cassette_clean',x,'ZymoDNAclean/concentrator5purification')
    x=o.op('cassette_cut',x,'SourceEcoRI-HF/BamHI-HFrestrictiondigestcreatescloning-readycassetteends','EcoRI-HF/BamHI-HF')
    vec=g.input('puc19','SourcepUC19backboneinventory;completeversion/sequenceunassembled',K.MOLECULAR)
    vec=o.op('vector_cut',vec,'SourcepUC19EcoRI/BamHIrestrictiondigest','EcoRI/BamHI')
    x=o.clean('cassette_gel',x,'Source1.5percentlowmeltagarosecassettebandextraction/Zymoclean')
    vec=o.clean('vector_gel',vec,'SourcepUC19backbonebandextraction/Zymoclean')
    x=o.join('empty_ligate',(vec,x),'SourceT4DNAligase1:6backbone/cassette16°Covernight;fullsealedgeometryunassembled')
    x=o.clean('empty_ethanol',x,'Sourceethanolprecipitationthenwaterresuspension')
    x=o.op('empty_transform',x,'SourceDH10Belectroporation,carbenicillinplates37°Covernight,scrapecolonies;newcellularcopiesnotsameinputmolecules')
    x=o.clean('empty_miniprep',x,'SourceQIAquickSpinMiniprepplasmidrecovery')
    x=o.qc('empty_measure',x,'Separatesourcespectrophotometry/diversitysequencingQC;productionemptyvectorsretained')
    x=o.op('insert_site',x,'SourceSmaIopensinsertionsite;actualRCAinputbranchblunt-versusT/Aprepallocationunassembled','SmaI')
    x=o.opaque('vector_prepare',x,'Sourcecloningpreparationallocationunassembled:blunt/phosphatase+bacterialrouteversusnondephosphorylatedT/A-PCRalternative;nohybridrecipe')
    dna=g.input('genomic','SourceCaOV3genomicDNAforRCAexperiment;independentp53WTspikelibrarypreparedseparately',K.MOLECULAR,primary=True)
    dna=o.op('shear150',dna,'CovarisS220targets150bpCaOV3fragments','CovarisS220')
    dna=o.clean('genomic_gel',dna,'SourcegelisolationofCaOV3fragmentpopulation')
    dna=o.op('blunt',dna,'SourceQuickBluntingKitendpreparation;completegenomicendgeometryunassembled','QuickBluntingKit')
    x=o.join('insert_ligate',(dna,x),'SourcecloneCaOV3genomicfragmentsintoCypherSeqvector;selectedRCAparagraphdoesnotreassignspecificcloning/amplificationbranch')
    x=o.opaque('cloned_library',x,'SourcepreparedcircularCaOV3genomiclibraryaftercloning;actualbacterialversusPCRroute/physicalworkupallocationunassembled')
    spike=g.input('wt_p53','IndependentpreviouslypreparedSKOV3WTp53exon5CypherSeqlibrary;calibrationconstruct/TOPOmanufactureoutsidethisRCAentryscope',K.MOLECULAR)
    starting_view = Scene()
    starting_view.strand('selected human circle', (role('Prepared circular human DNA with paired tags'),),
                         label='Selected human target-bearing template')
    x=o.join('spike',(x,spike),'Source analytical combination of two prepared human DNA libraries',
             state=starting_view, kind=S.POOL)
    p=g.input('rca_primer','PublishedSI6p53RCAprimer5biotin',K.OLIGO,state=rca_primer(),chemical_state='Source5primebiotin;newRCAstrandprimerincorporation,notbiotinoneveryrepeat')
    x=o.join('denature',(x,p),'Anneal the reported biotinylated target primer after heat denaturation',
             kind=S.HYBRIDIZATION)
    x,rest=o.split('rca_allocate',x,'Source4µLdenaturedDNAinto16µLprewarmedRCAmixture','OtherdenaturedDNA/primerpreparation;laterfateunassigned')
    cassette_parts = cassette_readout_reference().segments
    copied_units = tuple(role(label) for label in ('Copied target and tag pair', 'Continued copied circle',
                                                   'Copied target and repeated tag pair'))
    concatemer = Scene()
    concatemer.strand('retained copy', copied_units, mod5='biotin',
                      label='Representative new single-stranded RCA product')
    concatemer.strand('original circles', (role('Independent original circular templates'),))
    catalyst = g.input('rca_bst_activity', 'Source Bst polymerase activity', K.CATALYST, source=SOURCE)
    nucleotides = g.input('rca_nucleotides', 'Source deoxynucleotide supply for circular copying',
                         K.MOLECULAR, source=SOURCE)
    copied = g.product('rca_out', 'Selected biotin-bearing copy and companion material', K.MOLECULAR,
                       state=concatemer, chemical_state=TaggedCircleClass().rca_copy())
    g.react('rca', 'Copy the selected human target-bearing template', S.EXTENSION,
            ((x, R.TEMPLATE), (catalyst, R.CATALYST), (nucleotides, R.NUCLEOTIDES)), (copied,),
            source=SOURCE)
    retained = Scene()
    retained.strand('retained copy', copied_units, mod5='biotin',
                    label='Biotin-bearing new RCA strand')
    x=o.clean('affinity', copied, 'Enrich the captured RCA product by the reported affinity workup', state=retained)
    precursor = Scene()
    precursor.strand('cassette-spanning fragment', cassette_parts,
                     label='INFERRED — selected cassette-bearing RCA strand')
    x=o.op('shear1kb', x, 'Separate copied regions by shearing', 'Source Covaris S220',
           state=precursor, kind=S.FRAGMENTATION)
    x=o.qc('ddpcr',x,'Separatesourcep53/totalconstructddPCRanalyticalaliquots;productionmaterialretained')
    f=g.input('library_f','PublishedSI4LibraryPrimer1',K.OLIGO,state=Construct([Segment('P5sourceportion',il.P5[:20])]))
    r=g.input('library_r','PublishedSI4LibraryPrimer2',K.OLIGO,state=Construct([Segment('P7sourceportion',il.P7[:21])]))
    catalyst = g.input('library_pcr_enzyme', 'Polymerase for the reported limited PCR',
                       K.CATALYST)
    _, reciprocal = library_copy_reference(x.state, f.state, r.state)
    reference = reciprocal.product('Conditional reciprocal PCR daughter')
    copied_arm = Scene.duplex(list(reference), unpaired=tuple(seg.name+"'" for seg in reference if seg.is_role_token()),
                              label='INFERRED — conditional two-ended analytical PCR library')
    amplified = g.product('library_pcr_out', 'Limited PCR product and accompanying DNA',
                          K.MOLECULAR, state=copied_arm, inferred=True)
    geometry = StrandPCRGeometry(x.state, (
        PCRStrandContact('cassette-spanning fragment', r.id, r.state, len(il.P7[:21])),
    ), 'The representative cassette-spanning strand supports the full SI4 reverse primer footprint. '
       'Native fragment edges and opposite first-copy occupancy remain open.')
    g.react('library_pcr', 'Amplify the retained sheared RCA preparation with the SI4 primers',
            S.PCR, ((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(catalyst,R.CATALYST)),
            (amplified,), geometry=geometry)
    run_source = 'Published PMC4756847, human RCA enrichment and Illumina MiSeq sequencing Methods'
    cartridge = g.input('miseq_cartridge', 'MiSeq cartridge with the reported Nextera v1.0 primer additions',
                        K.CONDITION, source=run_source)
    loaded = g.product(ENDPOINT, 'Human RCA library submitted for MiSeq sequencing',
                       K.LIBRARY, state=amplified.state)
    g.react('load', 'Submit the human RCA library for MiSeq sequencing', S.GENERIC,
            ((amplified, R.TEMPLATE), (cartridge, R.CONDITION)), (loaded,),
            changes_molecule=False, source=run_source,
            reason='The source reports acquisition. Intervening cleanup and physical loading geometry remain open.')
    return finish(g, loaded, 'The human RCA libraries were sequenced with the reported Nextera v1.0 '
                  'primer additions. Exact primer landing, any post-PCR workup and the human RCA run '
                  'cycle settings remain open. The separate yeast reference-genome run has its own settings.')

def library_copy_reference(precursor, forward, reverse):
    template = Construct(precursor.strands['cassette-spanning fragment'].segs,
                         name='Cassette-spanning RCA strand')
    first = PrimerExtension(template, reverse, len(reverse),
                            'Conditional complete copy of the retained N701 reference.')
    reciprocal = PrimerExtension(first.product('Conditional first PCR daughter'), forward,
                                 len(forward), 'Conditional reciprocal copy of the first daughter.')
    return first, reciprocal


def cassette_readout_reference():
    # SI1 N701 cassette after clipping to the two SI4 primer ends.
    return Construct([
        Segment('P5 and N501-side cassette', 'AATGATACGGCGACCACCGAGATCTACACTAGATCGCGCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG'),
        Segment('First molecular barcode', 'N' * 7, placeholder=True,
                feature=feature('cypher_tag_a', 'umi', 'random')),
        Segment('Selected cloned genomic region', 'XXX...XXX', placeholder=True),
        Segment('Second molecular barcode', 'N' * 7, placeholder=True,
                feature=feature('cypher_tag_b', 'umi', 'random')),
        Segment('Distal cassette and index-primer tract', 'CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCG'),
        Segment('N701-side index window', 'TAAGGCGA',
                feature=feature('cypher_i7', 'sample_index', 'fixed')),
        Segment('P7-side arm', revcomp(il.P7[:21])),
    ], name='Conditional N701 cassette-derived amplicon')


def selftest():
    from checks import Check
    c=Check();g=protocol_graph();original=TaggedCircleClass('ACGTACG','TGCATGC');copy=original.rca_copy()
    c('RCAcopypreservestagpair',(copy.original.left,copy.original.right),original.pair)
    c('Primerbiotinnotcopiedoneveryconcatemerrepeat',copy.biotin_per_repeat,False)
    c('Originalcirclekeptdistinctfromnewstrand',copy.original_circle_remains,True)
    c.raises('Wrongpairedtagwidthrejected',lambda:TaggedCircleClass('N'*6,'N'*7))
    c.raises('Chemicalbiotinoneveryrepeatnotallowed',lambda:RCAClass(original,biotin_per_repeat=True))
    c('DNAfragmentationoccursafteractualcapture',g.steps['shear1kb'].inputs[0].material,'affinity_kept')
    c('ProductionlibraryexcludesddPCRmeasurement',g.steps['library_pcr'].inputs[0].material,'ddpcr_production')
    c('SourceRCAreceivesactual4µLallocation',g.steps['rca'].inputs[0].material,'rca_allocate_production')
    first, reciprocal = library_copy_reference(
        g.materials['ddpcr_production'].state,
        g.materials['library_f'].state, g.materials['library_r'].state)
    reference = cassette_readout_reference()
    c('Conditional reciprocal copy recovers the cassette bases and feature positions',
      (reciprocal.product().top(), reciprocal.product().feature_axis()),
      (reference.top(), reference.feature_axis()))
    src=Source(sources_root()/'cypherseq__10.1093+nar+gkv915'/'nar_gkv915_supp_supp_gkv915_nar-01384-met-k-2015-File012.xlsx.txt','PublishedSI4/SI6originalworkbook')
    if have(c,src,label='SourceCypherSeqprimertranscription'):
        t=src.path.read_text();rows=dict(x.split('	',1) for x in t.splitlines() if x.startswith(('Library Primer 1	','Library Primer 2	')));c('WholeSI4libraryprimerbodiesmatchsource',(il.P5[:20],il.P7[:21]),(rows['Library Primer 1'],rows['Library Primer 2']))
        c('WholeSI6biotinprimerretained','5’-biotin-GTGCAGCTGTGGGTTGATT-3’' in t,True)
    c('Fullgeometry/sourceallocationpreventfinishedclaim',g.publishable,False);c.report()
