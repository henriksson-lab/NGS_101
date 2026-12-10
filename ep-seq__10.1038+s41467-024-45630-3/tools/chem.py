from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Row, Scene, Segment, feature, revcomp
from protocol_model import Drawing, role
import seqprimers as sp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition

def add(g,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):
    return (g.input(key,label,kind,**kw),role)
def condition(g,key,label):return add(g,key,label,K.CONDITION,R.CONDITION)
def opaque(g,key,label,x,ins=(),kind=S.MAGIC,state=None):
    y=g.product(key+'_product',label+'; whole molecular identities/junctions unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source-positive operation; whole kit composition, substrate context or product geometry unassembled, not publication absence.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);return y
def cleanup(g,key,label,x,carrier=None):
    y=g.product(key+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_removed','Source workup fraction',K.WASTE)
    ins=((x,R.TEMPLATE),condition(g,key+'_condition',label))
    if carrier is not None:ins+=(add(g,key+'_carrier',carrier),)
    g.react(key,label,S.CLEANUP,ins,(y,w));g.discard(w,'Physical workup, not perfect molecular selectivity.');return y
def aliquot(g,key,label,x,remainder_label='Untransferred source stock; later fate unassigned'):
    y=g.product(key+'_chosen',label,K.MOLECULAR,state=x.state);r=g.product(key+'_remainder',remainder_label,K.MOLECULAR,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder_label));return y
def qc(g,key,label,x):
    a=g.product(key+'_analytical',label,K.QC);k=g.product(key+'_kept','Retained production stock',K.MOLECULAR,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,k));g.mark_terminal(Terminal(a.id,Disposition.QC,'Analytical aliquot not returned; amount unassigned.'));return k
from nextera import ADAPTOR_S5,ADAPTOR_S7
from pcr import PCRGeometry, PCRPrimer
TITLE='EP-Seq: published selected activity-label/FACS-bin sequencing preparation'
AUTHORITY='Published PMC10902396 Methods 176–206, Supplementary Table 3 and authors’ Zenodo v2 Illumina reference (8388902, ill_ref.fa).'
F_TARGET='GGCCTTTTGCCCTGCAGGC';R_TARGET='GGAGGAGAGTCTTCCTTCGGAGGG'
FORWARDS=[ADAPTOR_S5+x+F_TARGET for x in ('','T','AT','CAT')]
REVERSES=[ADAPTOR_S7+x+R_TARGET for x in ('','T','AT','GAT')]
SOURCE_PRIMERS={**{'F'+str(i+3):v for i,v in enumerate(FORWARDS)},**{'R'+str(i+3):v for i,v in enumerate(REVERSES)}}
def primer_pool(which):
    s=Scene();arr=FORWARDS if which=='F'else REVERSES
    for i,v in enumerate(arr):s.strand(which+str(i+3),[Segment(which+'_source_'+str(i),v,note='Sourcefixed0–3ntread-diversitystagger, NOTamolecularidentifier')])
    return s
# Author-deposited Illumina reference, Zenodo v2 record 8388902, ill_ref.fa.
REFERENCE_LEFT = 'GGCCGCGCGGCCTTTTGCCCTGCAGGCC'
REFERENCE_RIGHT = 'AGGGAACAAAAGCTGGCTAGTACGGATTAGAAGCCGCCGAGCGGGTGACAGCCCTCCGAAGGAAGACTCTCCTCCGTGC'
TAG = Segment('source_clone_id', 'N' * 15, placeholder=True,
              feature=feature('ep.variant_tag', 'feature_barcode', 'random',
                              note='Authors’ 15-base clone/variant tag, shared across clone descendants.'))


def clone_tag_class():
    return Construct((role('upstream plasmid context'), Segment('left_flank', REFERENCE_LEFT),
                      TAG, Segment('right_flank', REFERENCE_RIGHT),
                      role('downstream plasmid context')), name='clone-tag reference interval')


def representative_pcr(template):
    forward = PCRPrimer('F3 representative', FORWARDS[0], anneal_nt=len(F_TARGET))
    reverse = PCRPrimer('R3 representative', REVERSES[0], anneal_nt=len(R_TARGET))
    return PCRGeometry.exact(
        template, forward, reverse,
        statement='All four forward and four reverse primers share their respective 3′ landing '
                  'sequences. F3 and R3 show the no-stagger member of each equimolar pool.')


def representative_amplicon():
    start = REFERENCE_LEFT.index(F_TARGET)
    reverse_site = revcomp(R_TARGET)
    end = REFERENCE_RIGHT.index(reverse_site) + len(reverse_site)
    return Construct((Segment('F3 Nextera-compatible tail', ADAPTOR_S5),
                      Segment('left captured flank', REFERENCE_LEFT[start:]), TAG,
                      Segment('right captured flank', REFERENCE_RIGHT[:end]),
                      Segment('R3-derived Nextera-compatible tail', revcomp(ADAPTOR_S7))),
                     name='representative F3/R3 amplicon before indexing')



def indexed_reference(amplicon):
    scene = Scene.duplex(amplicon.segments[1:-1],
                         label='Representative internal EP-Seq library interval')
    scene.note('top', 'The study adds unique Nextera indexes before pooling. '
               'Indexed termini and index reads are unassigned.')
    return scene

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('induced_library','SourcebarcodedDAOxyeastlibraryafter48h20Csurfaceexpression; exactmutant/barcodefactoryandpoolsizeallocationunassembled',K.BIOLOGICAL,primary=True,chemical_state={'identifier_meaning':'Upstream15Nclone/variantbarcodecalledUMIbyauthors; notfreshNGSmoleculeUMI','display':'SourcegeneticallyencodedAga2DAOxenzyme,notafreshenzymestockaddition'})
    x=opaque(g,'primary_stain','Sourceanti6His1:50030minRT inPBS.1percentBSA; productiontubeallocation20Mcellspertube/6tubebatchunassembled',x,(add(g,'anti_his','Sourceanti6HisMA1-21315antibodyphysicalstock'),add(g,'primary_bsa','Actual.1percentBSAcopresentinstainingbuffer; notanotherunrecordedaddition'),condition(g,'primary_conditions','SourcePBS/30minRT')),S.BINDING)
    x=cleanup(g,'primary_wash','Source2xicecoldPBS.1percentBSA; molecularcarrieroftheactualwashstock',x,carrier='Actualfresh0.1percentBSAinprimarywashbuffer')
    x=opaque(g,'secondary_stain','SourceAlexa594goatantimouse1:50030min4C',x,(add(g,'secondary_af594','SourceactualAlexa594-antibodyconjugateA11005,notfreefluorophore'),add(g,'secondary_bsa','Actual.1percentBSAof freshstainingbuffer'),condition(g,'secondary_conditions','Source4C30min')),S.BINDING)
    x=cleanup(g,'secondary_wash','Source2xPBS.1percentBSA/resuspend20Mcellsperml; carriedBSAcompositionknown, recoveryunassigned',x,carrier='Actualfresh0.1percentBSAinsecondarywashbuffer')
    chosen=g.product('activity_25m','Source25millionselectedstainedcells foractivitylabeling',K.MOLECULAR);rest=g.product('stained_stock_remainder','Untransferredstainedyeaststock; parallel expression/negativecontrol/replicate allocationunassembled',K.MOLECULAR);g.react('activity_input','Source25Mactivityassayaliquotfrompreparedstainedstock',S.SPLIT,((x,R.TEMPLATE),),(chosen,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Otherstocknotautomaticallysequencedinselectedactivitybranch.'));x=chosen
    x = opaque(g, 'activity_label', 'Label stained yeast through the tyramide–peroxidase reaction',
               x, (add(g, 'tyramide_488', 'Alexa 488 tyramide molecular label'),
                   add(g, 'hrp', 'Horseradish peroxidase catalyst', K.CATALYST, R.CATALYST),
                   add(g, 'd_alanine', 'D-alanine substrate for cell-displayed DAOx'),
                   add(g, 'alginate', 'Sodium alginate in the same labeling suspension'),
                   condition(g, 'activity_conditions', '500 cells/µL in PBS, 20 minutes at 25 °C')),
               S.CHEMICAL_CONVERSION)
    x = cleanup(g, 'activity_pellet', 'Collect the activity-labeled yeast at 13,000 × g for 3 minutes', x)
    x = cleanup(g, 'activity_wash', 'Wash the collected yeast twice before flow sorting', x,
                carrier='BSA in the PBS and Tween wash buffer')
    bins=[g.product('bin'+str(i),'SourceactualactivityFACSgate'+str(i)+'cellpopulation; notpureactivityclass',K.MOLECULAR)for i in range(1,5)];reject=g.product('facs_uncollected','Sourceuncollected/nonsinglet/lostevents; count/fateunassigned',K.MOLECULAR)
    g.react('facs','SourceactivityFACS4bins; samegatedpopulationmergedacrosssortingcycles, cyclecountunassembled',S.SPLIT,((x,R.TEMPLATE),add(g,'facs_receiving','Actualreceivingtube medium percycle:each.5ml2x-Trp/4percentglucose/1percentBSA, totalpreparedtubeallocationunassigned'),condition(g,'gates','SourceFACSMelody488/561nm; firstbin99percentnegativecontrolrange,other3equalfractionsofhigherfluorescence; thresholdvaluesunassigned')),tuple(bins)+(reject,));g.mark_terminal(Terminal(reject.id,Disposition.UNRESOLVED,'PhysicalFACSnotcomputationalreadfilter.'))
    outputs=[]
    for i,part in enumerate(bins,1):
        k='bin'+str(i)
        part=cleanup(g,k+'_pellet','Source4000g10minpellet/supernatantdiscard',part)
        part=opaque(g,k+'_regrow','Source10ml-Trp2percentglucose/100ugmlPenstrep48h30C200rpmregrowth',part,(add(g,k+'_growth_medium','Actualfreshsourcegrowthmedium/nutrientstock; DNAreplication/metabolites/cellcountsnotmodeled'),))
        part=aliquot(g,k+'_50m','Source50millionselectedcells storedin25percentglycerolforDNAprep',part)
        part=cleanup(g,k+'_thaw','SourceRT5min/13000g1minsupernatantdiscard',part)
        part=opaque(g,k+'_wall','Source250ulGeneJETresuspension+20UZymolyase37C2h900rpm',part,(add(g,k+'_zymolyase','Source20UZymolyasewallhydrolysis',K.CATALYST,R.CATALYST),condition(g,k+'_wall_buffer','Source250ulresuspensionbuffer')),S.PERMEABILIZATION)
        part=opaque(g,k+'_plasmid','SourceGeneJETplasmidminiprep/elute15ulwater; wholeplasmid/kitfractionsunassembled',part,(add(g,k+'_miniprep_stock','ActualGeneJETDNAextractionpreparationmolecularstock; fullformulationunassembled'),),state=clone_tag_class())
        bulk=g.input(k+'_pcr_stock','ActualPCRreagentpreparation:25ulNEBNextUltraIIQ5MasterMix+5uleach1uMequimolarF3–6/R3–6pool; sourceDNA15ul separatelycontributes',K.MOLECULAR)
        cat=g.product(k+'_pcr_enzyme','SamepreparedPCRcatalystcomponent',K.CATALYST);nt=g.product(k+'_pcr_nt','SamepreparedPCRnucleotidecomponent',K.MOLECULAR);f=g.product(k+'_forward_pool','Samepreparedsource4-memberforwardpool',K.OLIGO,state=primer_pool('F'));r=g.product(k+'_reverse_pool','Samepreparedsource4-memberreversepool',K.OLIGO,state=primer_pool('R'));buf=g.product(k+'_pcr_buffer','SamepreparedPCRbuffer',K.CONDITION)
        g.react(k+'_pcr_components','Copresentcomponentsofonepreparedreagentstock, notfreshduplicateadditions',S.GENERIC,((bulk,R.TEMPLATE),),(cat,nt,f,r,buf),changes_molecule=False)
        amplified=g.product(k+'_amplicon','Sourceclone-tagampliconmixture; representative F3/R3 product with other stagger classes and unresolved residuals',K.MOLECULAR,state=representative_amplicon(),chemical_state={'identifier_meaning':'Source15NclonevariantID preserved; fixedstaggerbasesnotUMI'})
        g.react(k+'_pcr','SourceENTIRE15ulDNAelute+35ulPCRreagents,18cycles98C10s/72C30s/72C2minthenfinal72C2min, literalprogramme',S.PCR,((part,R.TEMPLATE),(cat,R.CATALYST),(nt,R.STRUCTURAL),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(buf,R.CONDITION)),(amplified,),geometry=representative_pcr(part.state));part=amplified
        agarose = g.input(k+'_agarose', '1% agarose gel for visualizing sequencing amplicons',
                          K.SELECTION)
        selected_band = g.product(k+'_gel_band', 'Source-selected amplicon gel material',
                                  K.MOLECULAR,state=part.state)
        gel_remainder = g.product(k+'_gel_remainder', 'Gel material outside the collected amplicon fraction',
                                   K.WASTE)
        g.react(k+'_gel_select', 'Separate the amplicon fraction by agarose electrophoresis',
                S.SELECTION, ((part,R.TEMPLATE),(agarose,R.SELECTION)), (selected_band,gel_remainder),
                changes_molecule=False)
        g.discard(gel_remainder, 'Gel material outside the collected fraction; exact fragment recovery unassigned.')
        part=cleanup(g,k+'_gel','Recover amplicons using the source gel DNA purification kit',selected_band)
        part=qc(g,k+'_quant','Source DNA concentration measurement; method and volume unassigned',part)
        clean_reference = ('Zymo DNA Clean & Concentrator-5 manufacturer guide v1.2.1, p. 6, '
                           'PCR products. Study kit revision and elution volume remain unassigned.')
        for suffix, label in (
            ('_dna_bind', 'INFERRED — bind the retained amplicons on the DNA cleanup column'),
            ('_dna_wash', 'INFERRED — wash retained column DNA twice'),
            ('_dna_clean', 'INFERRED — elute purified amplicons for indexing'),
        ):
            part = cleanup(g, k + suffix, label, part)
            g.declare_reviewed_scope((k + suffix, k + suffix + '_condition'), clean_reference)
        part=opaque(g,k+'_index','SourceuniqueNexteraindexaddition; notinventedTn5tagmentation',part,(add(g,k+'_index_preparation','ActualsourceNexteraindexingpreparedmolecularstock; enzyme/wholeprimers/indexvaluesunassembled'),),
                    state=indexed_reference(part.state))
        outputs.append(aliquot(g,k+'_pool_input','Selectedindexedbinlibraryaliquot foractualmultiplexpool; amountsunassigned',part))
    run_source = 'Published PMC10902396, Methods: DNA prep for Illumina sequencing, line 206'
    pool_rows = []
    for bin_number, contribution in enumerate(outputs, 1):
        pool_rows.append(Row(chunks=[(f'Bin {bin_number} representative internal interval', None, False)]))
        pool_rows.extend(contribution.state.rows())
    pool = g.product('indexed_pool', 'Multiplexed activity-bin library pool',
                     K.MOLECULAR, state=Drawing(tuple(pool_rows)), inferred=True)
    g.react('pool_bins', 'Pool the independently indexed activity-bin contributions',
            S.POOL, tuple((p, R.TEMPLATE) for p in outputs), (pool,),
            changes_molecule=False, source=run_source)
    instrument = g.input('novaseq', 'Illumina NovaSeq 6000', K.CONDITION, source=run_source)
    lib = g.product('library', 'Activity-bin EP-Seq library pool at submission',
                    K.LIBRARY, state=pool.state, inferred=True)
    g.react('load', 'Load the indexed pool for NovaSeq 6000 sequencing', S.GENERIC,
            ((pool, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('pool_bins', instrument.id, 'load'), run_source)
    for number in range(1, 5):
        prefix = f'bin{number}'
        g.declare_reviewed_scope(
            tuple(prefix + suffix for suffix in (
                '_50m', '_thaw', '_thaw_condition', '_wall', '_wall_buffer',
                '_zymolyase', '_miniprep_stock', '_plasmid')),
            'Published PMC10902396 Methods line 206, selected stored yeast aliquots, '
            'Zymolyase and GeneJET extraction for Illumina readout.')
        g.declare_reviewed_scope(
            tuple(prefix + suffix for suffix in ('_pcr_stock', '_pcr_components', '_pcr')),
            'Published PMC10902396 Methods line 206 and Supplementary Table 3, '
            'F3–F6 and R3–R6 pools with Q5 master mix for the existing clone-tag readout.')
        g.declare_reviewed_scope(
            tuple(prefix + suffix for suffix in (
                '_agarose', '_gel_select', '_gel', '_gel_condition', '_quant',
                '_index_preparation', '_index', '_pool_input')),
            'Published PMC10902396 Methods line 206, gel recovery, concentration assessment, '
            'second purification and unique Nextera indexing before pooling; precise indexing stock remains open.')
    g.declare_reviewed_scope((lib.id,), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 100},
        read_uses={'Read 1': 'Sequence containing the pre-existing 15-base clone tag'},
        limitation='The activity Results refer to the SE100 NovaSeq 6000 acquisition described '
                   'for the expression bins. Exact index reads and the primer used remain open.',
    ))
    g.add_source_item(SourceItem('unassembled','Upstream clone library preparation and PacBio lookup, exact sample indexes and study pool members remain unassembled. The Zenodo Illumina target is covered independently.','Proximityfluorescencenotquantitativechemicalyieldproof.'));return g

PAGE_FILE = 'ep-seq.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    selected = graph.materials['bin1_pool_input_chosen']
    pooled = workflow_from_protocol_graph(
        graph, 'indexed_pool',
        stop_steps={f'bin{number}_pool_input' for number in range(1, 5)})
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_ep-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec('Read 1', 100,
                                        'Sequence spanning the inherited 15-base clone tag.',
                                        'extract'),),
                           'The activity results refer to the NovaSeq 6000 single-end acquisition. '
                           'The clone tag is used to look up the variant associated with each read. '
                           'Nextera sample indexes identify bin contributions. The acquired index '
                           'cycles and actual sequencing primer remain unassigned.'),
        panel(selected.state.rows(), caption='INFERRED — representative internal interval in one '
              'indexed bin contribution, based on the deposited Illumina reference'),
        '<h2>From indexed barcode amplicons to the sequencing pool</h2>',
        '<p>Each contribution carries the same clone-tag interval and its bin-specific sample '
        'index. Pooling preserves those identifiers.</p>',
        workflow_panel(pooled),
        '<details><summary>Pre-index F3/R3 amplicon and candidate read-primer contact</summary>',
        sp.diagram(representative_amplicon(), (sp.NEXTERA['R1'],),
                   caption='INFERRED — candidate Nextera Read 1 site on the F3/R3 amplicon'),
        info('The contact is computed on the recovered amplicon before indexing. The observed '
             'acquisition leaves the actual sequencing primer and index order unassigned.'),
        '</details>',
        '<details><summary>Sequencing platform and pool submission</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'pool_bins'})),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import re
    c=Check();g=protocol_graph();c('No freshDAOxenzymestock',any('freshDAOx'in m.label for m in g.materials.values()),False);c('Physicaltyramidelabelcontributes',g.materials['tyramide_488'].kind,K.MOLECULAR);c('Actual4FACSbinsplusuncollected',len(g.steps['facs'].outputs),5);c('Cloneidentityroleisfeaturebarcode',TAG.feature.role,'feature_barcode')
    for i in range(1,5):
        k='bin'+str(i);c('Wallhydrolysisnotnucleicacidcleavage '+k,g.steps[k+'_wall'].kind,S.PERMEABILIZATION);c('PCRuseswhole15ulsourceelute '+k,g.steps[k+'_pcr'].inputs[0].material,k+'_plasmid_product');c('SourcePCRNTsamepreparedstock '+k,g.producer_of(k+'_pcr_nt').id,k+'_pcr_components')
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-024-45630-3_supp_41467_2024_45630_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-024-45630-3')):
        t=re.sub(r'\s+','',p.read_text())
        for k,v in SOURCE_PRIMERS.items():c('OriginalwholeTable3 '+k,v in t,True)
    reference = p.with_name('ill_ref.fa')
    if have(c, Source(reference, 'Zenodo v2 record 8388902, authors’ Illumina reference')):
        lines = reference.read_text().splitlines()
        c('Deposited Illumina reference and clone-tag position match',
          ''.join(lines[1:]), REFERENCE_LEFT + TAG.top + REFERENCE_RIGHT)
    c('The representative amplicon preserves the clone identifier',
      [segment.feature.id for segment in representative_amplicon() if segment.feature],
      [TAG.feature.id])
    c('Indexing and sampling preserve the chosen internal barcode reference',
      g.materials['bin1_pool_input_chosen'].state, g.materials['bin1_index_product'].state)
    c('Privatepartial', bool(g.publication_problems()), True)
    c.report()
if __name__=='__main__':selftest()
