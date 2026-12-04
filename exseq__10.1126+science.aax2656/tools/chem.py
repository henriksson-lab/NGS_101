"""Published-main-qualified ExSeq page; detailed preparation remains unresolved."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from chemdraw import MolecularState, Scene, Segment
from circular import CircularizationGeometry

SUPPLEMENT = 'https://synthneuro.org/wp-content/uploads/2021/08/21-01-alon-FULL.pdf'
AUTHORITY = ('Published Science 371, eaax2656 (29 January 2021), Figure 1 and '
             'supplementary Methods for the 50 µm mouse hippocampal specimen.')
RT_FIXED_ARM = 'TCTCGGGAACGCTGAAGA'


def rt_state(copied=False):
    segments = [Segment('Published fixed RT arm', RT_FIXED_ARM),
                Segment('Random priming octamer', 'N' * 8, placeholder=True)]
    label = 'Phosphorylated random RT primer'
    if copied:
        segments.append(Segment('Copied mouse RNA', '…', placeholder=True))
        label = 'Linear cDNA before size restriction'
    scene = Scene()
    scene.strand('cDNA' if copied else 'RT primer', segments, label=label, mod5='P')
    return MolecularState(label, tuple(scene.rows()))


class B:
    def __init__(self):
        self.g=ProtocolGraph('ExSeq selecteduntargeted expandedRNA→in-situ/ex-situreadout',authority=AUTHORITY,representation='published_instance');self.x=self.g.input('source','Sourceintactbiologicaltissue withnativeRNA; selecteduntargetedworkflow, sample-specificconditionsunassembled',K.BIOLOGICAL,primary=True)
    def stock(self,k,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(k,label,kind,**kw),role)
    def cond(self,k,label):return self.stock(k,label,K.CONDITION,R.CONDITION)
    def op(self,k,label,kind=S.MAGIC,ins=(),product='Actualsourcepreparation; wholeoccupiedmolecules/conditions/yieldunassembled',**kw):
        y=self.g.product(k+'_product',product,K.MOLECULAR)
        if kind==S.MAGIC:kw.setdefault('reason','Positivepublishedmainboundary; Detailed molecular products for this reaction remain unassembled.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(k,label,kind,((self.x,R.TEMPLATE),)+tuple(ins),(y,),**kw);self.x=y


# Fixed target inventory independently checked against the printed published article.
PREPARATION_SCOPE = ('source', 'fix', 'fixation_supplies', 'labelx', 'labelx_reagent', 'polymerize', 'swellable_gel', 'digest', 'digestion_supplies', 'expand', 'expansion_water', 'reembed', 'uncharged_gel', 'passivate', 'passivation_supplies', 'library_inventory', 'library_components', 'reverse_transcribe', 'size_restrict', 'size_supplies', 'circularize', 'rca_components', 'rca')
READOUT_SCOPE = ('in_situ_sequencing', 'in_situ_oligos', 'in_situ_other', 'extract_amplicons', 'elution_supplies', 'ex_situ_library', 'ex_situ_oligos', 'ex_situ_supplies', 'loading_allocate', 'load', 'library')
def reviewed_inventory(g):
    g.declare_reviewed_scope(PREPARATION_SCOPE,'PrintedpublishedScience371eaax2656/29Jan2021, finalauthor-hostedPDF: MethodsSummary2136–2148/2329–2342, Results224–240/565–572, actualFig1PDFp3. LabelX/gel/passivationclasses and actualfunctionalenzymaticinventory; published supplementary Methods identify the selected RT primer; whole downstream structures remain unassembled.')
    g.declare_reviewed_scope(READOUT_SCOPE,'SamepublishedMethodsSummary/actualFig1C: opticalin-situreadout thenphysicalampliconrecovery/ex-situIlluminaresequencing. The supplementary Ex situ sequencing section reports NextSeq 500 paired-end 2 × 150 for this specimen. Whole finishing molecules and stock packaging remain unassembled; no physicaloperationsinferredfromcomputationalmatching.')
    g.cover_source_item(SourceCoverage('source_scope','modelled','library'))
    g.cover_source_item(SourceCoverage('computational_matching','modelled','extract_amplicons'))

def protocol_graph():
    b=B();g=b.g
    b.op('fix','Sourcefixedtissue; actualfixationrecipeunassembled',ins=(b.stock('fixation_supplies','Actualsourcefixationmolecularsupplies; identity/doseunassembled, notassumedPFAdefault'),))
    b.op('labelx','SourceRNAanchoringLabelX treatment',ins=(b.stock('labelx_reagent','ActualsourceLabelXRNAanchoringreagent; exactstructure/preparation/dose/occupiedRNAadductunassembled'),),product='SourceLabelX-treatedRNA/tissuepreparation; anchoringclassknown, wholeadductsunassembled')
    b.op('polymerize','SourceRNAanchoredintoswellablegel; chargedcarboxylic-acidgroupspresent',ins=(b.stock('swellable_gel','Actualswellablegelmolecularsupplies, chargedcarboxylicacidclasssource-positive; wholemonomers/crosslinker/formulationunassembled'),),product='RNA-bearingchargedhydrogel/tissuepreparation; exactpolymer/adductarchitectureunassembled')
    b.op('digest','Sourcemechanicalsoftening/digestionbeforeexpansion',ins=(b.stock('digestion_supplies','Actualsourcesoftening/digestionsupplies; enzymeidentity/compositionunassembled, no borrowedProteinaseK'),))
    b.op('expand','Sourceexpandswithwater; RNAremainsgelanchored',S.GENERIC,(b.cond('expansion_water','Actualwaterexpansionconditions; sampleexpansionfactor/volumeunassigned'),),product='ActualexpandedRNA-bearinggel, notnewtranscripts/sequenceconversion')
    b.op('reembed','SourcestabilizesexpandedmaterialbyreembeddinginUNCHARGEDgel',ins=(b.stock('uncharged_gel','Actualsourceunchargedreembeddingpolymerinventory; preciseformulationunassembled'),))
    b.op('passivate','Sourcechemicalpassivationenablesenzymaticreactionsinneutralchargeenvironment',ins=(b.stock('passivation_supplies','Actualchemicalpassivationcontributors; exactidentity/dose/atommapunassembled'),),product='ActualpassivatedreembeddedexpandedRNApreparation; notassumedcompletechargeconversion/yield')
    # Aggregate functional inventory is NOT evidence that these supplies were one premix or separately fresh doses.
    inv=g.input('library_inventory','Aggregateactualuntargetedin-situlibrarysupplies; physicalpackaging/stockcounts/internalallocationsunassigned',K.MOLECULAR)
    specs=[('rt_primer',K.OLIGO,'Published phosphorylated random RT primer for the 50 µm mouse slice',R.STRUCTURAL),('rt_enzyme',K.CATALYST,'SuperScript IV reverse transcriptase',R.CATALYST),('rt_nt',K.MOLECULAR,'dNTPs, inosine and aminoallyl-dUTP in the selected RT',R.STRUCTURAL),('circle_supplies',K.CATALYST,'CircLigase II circularization mixture; exact substrate junction unassembled',R.CATALYST),('rca_supplies',K.MOLECULAR,'Actualrolling-circle-amplificationfunctionalreactioninventory; nucleotide/polymeraseallocationsandidentitiesunassembled',R.STRUCTURAL),('rca_priming',K.OLIGO,'Phosphorothioate-protected RCA primer complementary to the fixed RT arm',R.STRUCTURAL)]
    out=[g.product(k, label, kind, state=rt_state() if k == 'rt_primer' else None) for k, kind, label, role in specs];g.react('library_components','Functionalinventorybookkeeping; notphysicalseparation/premixorclaimoffreshduplicateadditions',S.GENERIC,((inv,R.TEMPLATE),),tuple(out),changes_molecule=False)
    g.react('reverse_transcribe','Reverse transcribe endogenous RNA in the expanded, passivated 50 µm mouse slice',S.REVERSE_TRANSCRIPTION,((b.x,R.TEMPLATE),(out[0],R.STRUCTURAL),(out[1],R.CATALYST),(out[2],R.STRUCTURAL)),(g.product('cdna','Linear cDNA with the primer-derived arm and a variable copied tract',K.MOLECULAR, state=rt_state(copied=True)),));b.x=g.materials['cdna']
    b.op('size_restrict','PublishedResultsrestrictcDNAfragmentstoapproximately100basestoimprovecircularization',ins=(b.stock('size_supplies','Supplementary Methods identify Endonuclease V processing; resulting molecular ends remain unassembled'),),product='Sourceapproximately100basecDNAfragmentpreparation; observedmean76isnotimposedselectionlength')
    b.op('circularize','SourcecDNAcircularization; wholemolecularends/ligationgeometryandproductsunassembled',kind=S.CIRCULARIZATION,ins=((out[3],R.CATALYST),),
         geometry=CircularizationGeometry.unavailable(
             'The source establishes cDNA circularization. The processed ends and closure junction remain unassigned.'),product='ActualcircularizedcDNApreparationincludingunreactedclasses; processed end identities and exact circle junction unassembled')
    rcapol=g.product('rca_polymerase','Phi29 DNA polymerase from the RCA inventory',K.CATALYST);rcant=g.product('rca_nucleotides','NucleotidefunctionalcomponentofSAMEactualRCAinventory; composition/doseunassigned',K.MOLECULAR)
    g.react('rca_components','Copresentfunctionalcomponents ofaggregateRCAinventory, notnewstocks/premixorphysicalseparation',S.GENERIC,((out[4],R.TEMPLATE),),(rcapol,rcant),changes_molecule=False)
    b.op('rca','SourceinsituRCAofcDNAcircles',kind=S.EXTENSION,ins=((rcapol,R.CATALYST),(rcant,R.STRUCTURAL),(out[5],R.STRUCTURAL)),product='Actualin-situampliconconcatemerpreparation; wholecircle/primer/repeatsequenceandchemicalmods unassembled')
    b.op('in_situ_sequencing','Sourceiterativefluorescentsequencingchemistryandopticalimagingrounds',ins=(b.stock('in_situ_oligos','Actualfluorescentsequencingoligoinventory; wholeorderings/mods/roundscheduleunassembled',K.OLIGO),b.stock('in_situ_other','Otheractualin-situsequencingchemicalsupplies; identity/packagingunassembled')),product='SAMEexpandedfixedsampleafterin-situopticalsequencing; imagingdoesnotremoveaphysicalDNAaliquot')
    # Optical sequence reads/data matching do not physically alter DNA/RNA molecules.
    released=g.product('ex_situ_amplicons','ActualcDNAampliconselutedfromexpandedsequencedsampleforex-situresequencing',K.MOLECULAR);residual=g.product('residual_sample','Residualgel/tissue/ampliconpreparationafterelution; completeness/fateunassigned',K.MOLECULAR)
    g.react('extract_amplicons','Sourcephysicalpostin-situcDNAampliconelution; no computationalmatchingstepmisclassifiedasextraction',S.MAGIC,((b.x,R.TEMPLATE),b.stock('elution_supplies','Actualampliconelutioncontributors; exactreaction/recoveryunassembled')),(released,residual),reason='PublishedFig1C/MethodsSummaryestablishactualampliconrecovery; detailedSMmechanismandmolecularendsunassembled.');g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residualphysicalsample; no inventedcompletedigestion/discard.'));b.x=released
    b.op('ex_situ_library','Prepare the ex-situ library from recovered amplicons using second-strand synthesis and Nextera XT',ins=(b.stock('ex_situ_oligos','ActualNGSlibraryoligocontributors; wholebodies/indexstatusandprimerlandingunassembled',K.OLIGO),b.stock('ex_situ_supplies','Otheractualex-situlibrarymolecularsupplies; completekit/enzymes/NTs/physicalstocksunassembled')),product='Actualex-situampliconsequencinglibrary; completeconstruction/fragmentation/indexingchemistryunassembled')
    selected=g.product('selected_loading','Actualselectedex-situsequencingloadingallocation; amountunassigned',K.MOLECULAR);rem=g.product('loading_remainder','Untransferredex-situlibrarystock; fateunassigned',K.MOLECULAR);g.react('loading_allocate','Actualsequencingallocationseparatefromwholestock',S.SPLIT,((b.x,R.TEMPLATE),),(selected,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferredsequencingstockretained.'))
    lib=g.product('library','Sourceex-situIlluminaresequencinglibrary; wholemolecularconstructunassembled',K.LIBRARY);g.react('load','Sequence the selected library on NextSeq 500 with paired-end 2 × 150 reads',S.GENERIC,((selected,R.TEMPLATE),),(lib,),changes_molecule=False);g.sequence(lib,SequencingPlan(limitation='PublishedFig1in-situ17roundexample,variablein-situ5–30basestypically; ex-situIlluminareadscontainedcDNArepeats. The 50 µm mouse hippocampal sample used a NextSeq 500 Mid Output v2 paired-end 2 × 150 run. Ex-situ adaptor bodies and primer landing remain unassigned.'))
    g.add_source_item(SourceItem('source_scope',AUTHORITY,'Mainarticle-supporteduntargetedpreparationonly. ActualLabelX/unchargedreembed/passivationandampliconrecoveryboundariessupportidentitybeyondphysicalresolution/software. Supplementary Methods support the selected 50 µm specimen RT primer.'))
    g.add_source_item(SourceItem('computational_matching','SourceFig1C/MethodsSummaryusesrecoveredampliconsequenceasdictionaryanduniquematchesin-situreads.','Matching/segmentation/barcode-likeendogenoussequenceidentificationarecomputational, notnewwetligation or syntheticUMIinstallation.'))
    reviewed_inventory(g)
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('LabelXbeforegel',g.steps['polymerize'].inputs[0].material,'labelx_product')
    c('Reembedafterexpansion',g.steps['reembed'].inputs[0].material,'expand_product')
    c('RTafterunchargedreembedandpassivation',g.steps['reverse_transcribe'].inputs[0].material,'passivate_product')
    c('Selected mouse-slice RT primer appears in the RT reaction',
      g.materials[g.steps['reverse_transcribe'].inputs[1].material].state, rt_state())
    c('Sizeprocessingbeforecircle',g.steps['circularize'].inputs[0].material,'size_restrict_product')
    c('RCAcatalystfromsameaggregateinventory',g.producer_of('rca_polymerase').id,'rca_components')
    c('RCAnucleotidescontributewithoutfreshsecondstock',any(i.material=='rca_nucleotides' and i.role==R.STRUCTURAL for i in g.steps['rca'].inputs),True)
    c('Ampliconrecoveryafteropticalseq',g.steps['extract_amplicons'].inputs[0].material,'in_situ_sequencing_product')
    c('Residualgelnotautomaticallydiscarded',g.terminals['residual_sample'].disposition,Disposition.UNRESOLVED)
    c('Exsitupreparationusesactualrecoveredmolecules',g.steps['ex_situ_library'].inputs[0].material,'ex_situ_amplicons')
    c('Finalloadingallocationretainsstock',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('NoexperimentalNGSkitinvented',g.materials['library'].state,None)
    c('OpticalreadoutnotphysicalQCaliquot',any(t.disposition==Disposition.QC for t in g.terminals.values()),False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'3a64da_132e82c78d884323a15c487cb07fbf01.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1126/science.aax2656')):
        t=''.join(p.read_text().split());c('Printedpublishedidentity','Science371,eaax2656(2021)'in t,True);c('Actualunchargedreembedding','re-embeddingtheminunchargedgels'in t,True);c('ActualLabelXsource','RNAanchoringreagentLabelX'in t,True)
    c('Endpointretainsprimarybiologicalprovenance',any('lacks primary-template provenance' in x for x in g.publication_problems()),False)
    c('Source-mappedpublicationinventory',g.publication_problems(),[])
    g.input('unreviewed_added_stock','Regression-only unreviewed input',K.CONDITION)
    c('Unreviewedadditioncannotautopublish',any('unreviewed_added_stock' in p and 'source-inventory' in p for p in g.publication_problems()),True);c.report()

PAGE_FILE = 'exseq.html'
def render_page():
    from page import head,info
    from protocol_views import assemble_page,WorkflowSection,PlanLimitationSection
    g=protocol_graph().require_publishable()
    return assemble_page(g,[head('ExSeq — expansion sequencing'),'<div class="wrap" data-protocol-complete="true"><h1>ExSeq</h1>',
      '<p>Sequence RNA in physically expanded tissue, then recover its cDNA amplicons for longer ex-situ reads. The selected untargeted workflow couples RNA retention and gel chemistry to in-situ sequencing and a matching ex-situ reference.</p>',
      info(f'This page follows the untargeted 50 µm mouse hippocampal slice in '
           f'<a href="https://doi.org/10.1126/science.aax2656">Alon et al.</a> and its '
           f'<a href="{SUPPLEMENT}">published supplementary Methods</a>.'),
      '<h2>Make expanded RNA accessible to enzymes</h2><p>LabelX anchors RNA in a swellable, charged gel. After digestion and water expansion, the preparation is stabilized in an uncharged gel and chemically passivated. These retention and chemical-environment steps allow enzymatic library preparation after expansion. The graph leaves precise anchoring adducts and whole hydrogel reaction products unassembled.</p>',
      '<h2>Generate and read localized amplicons</h2><p>Random-primed reverse transcription produces cDNA. The article reports restricting cDNA fragments to approximately 100 bases to improve circularization, followed by circularization and RCA. The observed mean of 76 bases is not a selection target. The supplementary Methods give the phosphorylated primer for this slice. Its random octamer is the RNA-priming region. Processed cDNA ends and the circle junction remain unassembled.</p>',
      '<p>Iterative fluorescent sequencing and imaging read the localized products. Amplicons are then physically eluted from the sample and used for ex-situ Illumina resequencing. Residual sample material and the untransferred sequencing stock remain explicit physical outcomes in the graph.</p>',
      '<h2>How the readouts connect</h2><p>In-situ reads are computationally matched to longer ex-situ reads from the recovered amplicons. This extends sequence interpretation while retaining spatial localization. Endogenous sequence fingerprints are not automatically synthetic UMIs or predefined barcodes. The 17-round illustration is not assigned as a universal run length.</p>',PlanLimitationSection('library'),
      info('The ex-situ library uses second-strand synthesis and Nextera XT. Complete adapter and index assignments and primer landing remain open.'),
      WorkflowSection('Untargeted ExSeq preparation'),
      '<p><a href="01_exseq.html">Source notes and remaining questions</a></p></div>'])

if __name__=='__main__':selftest()
