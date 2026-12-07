"""Published D-seq WT borohydride/RT-stop route; source-owned private partial graph."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene,Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,Terminal,Disposition,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
SOURCE='PublishedPMC9129914 mainMethods155/159–164,Results108,actualFig1PDFp3. Oneoriginal; SIoriginals/vendor/manuals unreviewed, no confirmedabsence.'
NOTICE='PUBLISHEDSOURCE DIFFERENCE: Fig1D saysRNA100–120nt selection, mainMethods159says70–80nt. ModelselectsexplicitMethods70–80nt; exact relation between figurescale andMethodsRNAwindowunresolved. Full-length90–100ntcDNAselection belongs separateRNA-seqcontrol.'

def unknown(label):
 sc=Scene();sc.strand('unassembled',[Segment('unassembled','['+label+']',placeholder=True)]);return sc

def selected_rna_acceptor():
    sc = Scene()
    sc.strand('rna', [Segment('RNA', '[selected RNA fragment]', placeholder=True, inferred=True)],
              label='INFERRED — selected RNA 3′ acceptor', mod3='OH')
    sc.ligation_end('rna', 'RNA', kind='single-strand', polarity='3-prime', owner='substrate')
    return sc


def source_rna_adapter():
    sc = Scene()
    sc.strand('adapter', [Segment('RNA adapter', '[source RNA adapter]', placeholder=True)],
              label='Source preadenylated adapter', mod5='App')
    sc.ligation_end('adapter', 'RNA adapter', kind='single-strand', polarity='5-prime', owner='adapter')
    return sc


def stop_cdna(*, ligated=False):
 sc = Scene()
 parts = [
  Segment('RT primer region', '[RT primer]', placeholder=True),
  Segment('truncated RNA copy', '[truncated cDNA]', placeholder=True),
 ]
 if ligated:
  parts.append(Segment('linker at RT stop', '[stop-side linker]', placeholder=True, inferred=True))
 sc.strand('stop product', parts, label='Representative truncated cDNA')
 if ligated:
  sc.junction('stop product', 'truncated RNA copy', 'linker at RT stop',
              'INFERRED stop-side junction from Figure 1D')
 return sc

def protocol_graph():
 g=ProtocolGraph('D-seq selectedWTmRNA borohydrideroute',authority=SOURCE,representation='published_instance')
 x=g.input('total_rna','WT yeast total RNA recovered before poly(A) selection',
           K.MOLECULAR,primary=True)
 tail_source = 'Published PLOS Biology D-seq Methods, yeast RNA isolation'
 polyadenylated = Scene()
 tail = Segment('Internal poly(A) binding window', 'AAAAAA',
                note='Local bases only. Total tail length and binding register are unassigned.')
 polyadenylated.strand('selected RNA', [Segment('Source RNA body', '[RNA]', placeholder=True), tail],
                       label='Representative poly(A)-enriched yeast RNA')
 dT_contact = Segment('Local oligo(dT) window', 'TTTTTT', inferred=True)
 capture_view = Scene()
 capture_view.strand('oligo(dT) cellulose contact', [dT_contact],
                     label='Regional capture oligo, complete order and tether unassigned')
 for repeat in (1, 2):
  beads=g.input(f'polya_beads_{repeat}',f'Source oligo-dT cellulose for round {repeat}',K.SELECTION,
               state=capture_view, source=tail_source)
  selected=g.product(f'polya_selected_{repeat}',f'Poly(A)-enriched RNA after selection {repeat}',
                     K.MOLECULAR, state=polyadenylated, source=tail_source)
  rejected=g.product(f'polya_rejected_{repeat}','Nonretained selection and wash fractions',K.WASTE)
  g.react(f'polya_capture_{repeat}',f'Recover poly(A)-enriched RNA by oligo-dT selection {repeat}',
          S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(selected,rejected))
  g.discard(rejected,'Physical selection fractions; recovery by species is unassigned.')
  x=selected
 def op(key,label,kind,items,product,geometry=None,reason=None,extra=(),state=None):
  nonlocal x
  ins=[(x,R.TEMPLATE)]
  for ident,text,mk,role in items:ins.append((g.input(ident,text,mk),role))
  y=g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
  if geometry is not None:kw['geometry']=geometry
  if reason:kw['reason']=reason
  g.react(key,label,kind,ins+list(extra),(y,),**kw);x=y
 def c(key,text):return(key,text,K.CONDITION,R.CONDITION)
 def e(key,text):return(key,text,K.CATALYST,R.CATALYST)
 def clean(key,label):
  nonlocal x
  b=g.input(key+'_condition',label,K.CONDITION);kept=g.product(key+'_kept','Sourcephysicallyretainedpreparation;actualrecovery/carryoverunassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Physicalprecipitation/cleanupfractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(kept,w));g.discard(w,'Physicalworkup,notcomputationalfilterorperfectselection.');x=kept
 def size_select(key,label):
  nonlocal x
  gel=g.input(key+'_gel',label,K.SELECTION);kept=g.product(key+'_kept','Sourcegel-selectedmaterial; exactrecoveryandallcompanionstatesunassembled',K.MOLECULAR,state=x.state);w=g.product(key+'_outside','Physicalothergelregions/workupfractions',K.WASTE);g.react(key,label,S.SELECTION,((x,R.TEMPLATE),(gel,R.SELECTION)),(kept,w));g.discard(w,'Sourcephysicalsizefractionation; notsequencereadfiltering.');x=kept
 op('fragment','Source10mMZnCl2,94C1min',S.FRAGMENTATION,(c('zinc_condition','Sourcezincfragmentationconditions;initialendsunassembled'),),'SourcefragmentedRNAandchemicalcompanions;exactenddistributionunassembled');clean('fragment_precip','Sourceprecipitationafterzincfragmentation')
 op('reduce','Source18ulRNAwater+2ul10mgmlNaBH4in500mMTrispH7.5stock,0C1h',S.CHEMICAL_CONVERSION,(c('bh4','Sourceborohydride/Trisstock;500mMnotfinal20ulbufferconcentration'),),'SourceD→tetrahydrouridine-treatedRNA,unconvertedDandotherreactivebases/sideproducts; noabsoluteDselectivityorcompleteconversion')
 op('quench','Source4ul6Naceticacid',S.QUENCHING,(c('acid','SourceCH3COOHquench'),),'SourcequenchedRNAreaction; degradationproductsnotphysicallygone');clean('reduce_precip','Sourceprecipitationafterborohydridequench')
 op('end_process', 'Dephosphorylate and repair RNA ends with CIP and PNK', S.END_REPAIR,
    (e('cip', 'Source CIP'), e('pnk', 'Source PNK')),
    'Processed and residual RNA end classes. Enzyme order, ATP and exact end distributions unassigned.',
    state=selected_rna_acceptor())
 size_select('rna_select', 'Excise the Methods 70–80 nt RNA interval on 8% urea–TBE PAGE. '
             'Figure 1D depicts a different interval of 100–120 nt.')
 clean('rna_gel_elute', 'Elute RNA from the selected gel slices overnight at 4 °C in '
       '400 µL of 300 mM sodium acetate pH 5.5, 1 mM EDTA and 100 U/mL RNasin')
 clean('rna_precip','SourceprecipitationafterRNAgelelution')
 a=g.input('three_adapter','SourcepreadenylatedIDTRNA3adapter;wholebody/modificationsunassembled',K.ADAPTER,state=source_rna_adapter(),chemical_state={'source_activation':'preadenylated','terminal_blocking':'unassigned'})
 acceptor = x.state.strands['rna'].segs[0]
 donor = a.state.strands['adapter'].segs[0]
 adapted = Scene()
 adapted.strand('selected tagged RNA', [acceptor, donor], label='INFERRED — RNA joined to its 3′ adapter')
 adapted.junction('selected tagged RNA', acceptor.name, donor.name,
                  'RNA 3′ end to adapter 5′ end')
 geom=AdapterLigationGeometry.known('single-strand',x.state,a.state,statement='SourceRNA3adapterligation/preactivationknown;ligatableRNA3OHclassisinferredandpartial. Exact adapter body and distal blocking remain unassigned.')
 op('rna_ligate','SourceT4RNAligaseinATP-freebuffer50mMTris7.8/10mMMg/10mMDTT,22C2.5h',S.LIGATION,(e('rna_ligase','First T4 RNA ligase; BY4741 rep1 GEO record identifies ligase I'),c('rna_lig_buffer','SourceATP-freebuffer')),'RNA3adapterligationmixture,unligatedRNA/adapterandbyproductsretained',geometry=geom,extra=((a,R.STRUCTURAL),),state=adapted)
 g.declare_reviewed_scope(
     ('rna_ligase', 'rna_ligate'),
     'Published D-seq library Methods line 160 and GEO GSM5341468 extraction protocol.')
 clean('rna_ligate_precip','SourceprecipitationafterRNAadapterligation')
 primer=g.input('rt_primer','SourceRTprimer,wholeordering/modificationsunassembled',K.OLIGO);b=g.input('rt_anneal_condition','Source95C5minthenice5minRNA/primeranneal',K.CONDITION);template=g.product('rt_template','Same-tube adapter-ligated RNA template component after annealing',K.MOLECULAR,state=x.state);ret=g.product('rt_retained_primer','Co-retainedexternalRTprimercomponent;notanotherstockaddition',K.OLIGO);g.react('rt_anneal','SourceRNA/primerannealing',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(primer,R.STRUCTURAL),(b,R.CONDITION)),(template,ret))
 rt=g.input('ssiii','Source1ulSSIII',K.CATALYST);nts=g.input('rt_dntps','Source1ul10mMdNTPsubstrates',K.MOLECULAR);buf=g.input('rt_conditions','Source1ul.1MDTT/1ulRNasin/3ul5xFirstStrandBuffer',K.CONDITION);y=g.product('rt_product','SourcecDNA/RNA/primerreactionincludingD-associatedstopsandfull-lengthproducts;notallstopsassignedtoD',K.MOLECULAR,state=stop_cdna());g.react('rt','Source50C1hSSIII',S.REVERSE_TRANSCRIPTION,((template,R.TEMPLATE),(ret,R.STRUCTURAL),(nts,R.STRUCTURAL),(rt,R.CATALYST),(buf,R.CONDITION)),(y,));x=y
 size_select('cdna_select', 'Excise the 50–80 nt truncated cDNA fraction from 8% urea–TBE PAGE')
 clean('cdna_gel_elute', 'Elute the selected cDNA overnight at room temperature in '
       '400 µL of 300 mM NaCl and 10 mM Tris pH 8.0')
 clean('cdna_precipitate', 'Recover the selected cDNA by precipitation before linker ligation')
 g.declare_reviewed_scope(
     ('cdna_select_gel', 'cdna_select', 'cdna_gel_elute_condition', 'cdna_gel_elute',
      'cdna_precipitate_condition', 'cdna_precipitate'),
     'Published D-seq library preparation, PMC9129914 Methods line 160.')
 used=g.product('cdna_5ul','Source5ulelutedcDNAselectedforlinkerligation',K.MOLECULAR,state=x.state);rest=g.product('cdna_remainder','UntransferredDNAeluate;actualrecoveredvolumeunassigned',K.MOLECULAR);g.react('cdna_aliquot','Source5ulactualtransferfromgel-elutedstock',S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No400ulperfectrecovery/395ulremainderassumed.'));x=used
 linker_view = unknown('IDT cDNA linker; molecular ends unassigned')
 linker = g.input('cdna_linker', 'Source 0.8 µL of 80 µM IDT linker called the 5′ adapter',
                  K.ADAPTER, state=linker_view)
 mix = g.input('linker_anneal_condition', 'Source 1 µL DMSO, 75 °C for 2 minutes, then ice for 2 minutes', K.CONDITION)
 bound = g.product('linker_preparation', 'Selected cDNA in the prepared linker mixture',
                   K.MOLECULAR, state=x.state)
 link = g.product('retained_linker', 'The same IDT linker carried in the mixture',
                  K.ADAPTER, state=linker.state)
 g.react('linker_prepare', 'Prepare the selected cDNA and linker with DMSO and heat',
         S.THERMAL_TREATMENT, ((x,R.TEMPLATE),(linker,R.STRUCTURAL),(mix,R.CONDITION)),
         (bound,link))
 lig = g.input('cdna_ligase', 'Source 0.5 µL T4 RNA ligase 2; variant unassigned', K.CATALYST)
 buff = g.input('cdna_lig_condition', 'Source 2 µL ligase buffer, 0.2 µL of 0.1 M ATP, 6.5 µL PEG8000 and 3.6 µL water; overnight at 22 °C',
                K.CONDITION)
 y = g.product('cdna_ligate_product', 'Source cDNA/linker ligation mixture with unligated and off-product classes',
               K.MOLECULAR, state=stop_cdna(ligated=True))
 g.react('cdna_ligate', 'Ligate the reported 5′ adapter to the selected RT-stop cDNA',
         S.LIGATION, ((bound,R.TEMPLATE),(link,R.STRUCTURAL),(lig,R.CATALYST),(buff,R.CONDITION)),
         (y,), geometry=AdapterLigationGeometry.unavailable(
             'The study calls this a 5′ adapter. Its chemical joining end and exact junction remain open.',
             bound.state, link.state))
 x = y
 # The original guide supports the material transfers. The study's
 # cleanup buffer formulation and exact guide revision remain unassigned.
 silane_source = 'Invitrogen Dynal MyOne SILANE 370.02D/05D, Rev. 001, May 2008, §2 and Fig. 1'
 beads = g.input('silane_beads', 'Dynabeads MyOne Silane magnetic silica-like surface',
                 K.SELECTION, source=silane_source)
 bound = g.product('silane_bound', 'Bead-bound DNA fraction including ligated cDNA',
                   K.MOLECULAR, state=x.state)
 unbound = g.product('silane_unbound', 'Unbound supernatant from magnetic separation', K.WASTE)
 g.react('silane_capture', 'Capture DNA on MyOne Silane and remove unbound material',
         S.CLEANUP, ((x,R.TEMPLATE),(beads,R.SELECTION)), (bound,unbound), source=silane_source)
 g.discard(unbound, 'Removed on the magnet; composition and DNA loss unresolved.')
 wash = g.input('silane_wash_conditions', 'Silane wash conditions; study formulation unassigned',
                K.CONDITION, source=silane_source)
 washed = g.product('silane_washed', 'Ligated cDNA in the retained washed bead fraction',
                    K.MOLECULAR, state=bound.state)
 washes = g.product('silane_washes', 'Separated Silane wash fractions', K.WASTE)
 g.react('silane_wash', 'Wash the bead-bound cDNA and remove the wash fractions',
         S.CLEANUP, ((bound,R.TEMPLATE),(wash,R.CONDITION)), (washed,washes), source=silane_source)
 g.discard(washes, 'The guide separates the washes from the retained beads.')
 elution = g.input('silane_elution_conditions', 'DNA release conditions; study formulation unresolved',
                   K.CONDITION, source=silane_source)
 eluate = g.product('silane_kept', 'Recovered ligated cDNA-containing eluate', K.MOLECULAR,
                    state=washed.state)
 residual = g.product('silane_waste', 'Beads and retained material after elution', K.WASTE)
 g.react('silane', 'Elute the cDNA from the washed MyOne Silane beads', S.CLEANUP,
         ((washed,R.TEMPLATE),(elution,R.CONDITION)), (eluate,residual), source=silane_source)
 g.discard(residual, 'Excluded from the recovered PCR input.')
 g.declare_reviewed_scope(
     ('silane_beads', 'silane_capture', 'silane_wash_conditions', 'silane_wash',
      'silane_elution_conditions', 'silane'), silane_source)
 x = eluate
 reporter = x.state.strands['stop product']
 amplified_view = Scene.duplex(
  [replace(part, top=width) for part, width in zip(reporter.segs, ('XXXX', 'X' * 24, 'XXXX'), strict=True)],
  label='Representative copied interval of the two-linker RT-stop cDNA',
 )
 amplified_view.junction('top', 'truncated RNA copy', 'linker at RT stop',
                         'INFERRED copied RT-stop boundary from Figure 1D')
 amplified_view.note('top', 'The library copies the represented RT-stop boundary. '
                     'Exact PCR-defined termini and placement of the UMI remain unassigned.')
 p1=g.input('pcr_forward','SourcePCRforwardprimerwholeorderingunassembled',K.OLIGO);p2=g.input('pcr_reverse','SourcePCRreverseprimerwholeorderingunassembled',K.OLIGO);pol=g.input('phusion','SourcePhusionDNApolymerase',K.CATALYST);y=g.product('pcr_product','Sourceampliconandoriginaltemplate/freeprimer/backgroundmixture;wholeproductunassembled',K.MOLECULAR,state=amplified_view);g.react('pcr','SourcePhusionPCRfrombothlinkers;cycles/unassignedsampleindexesnotinvented',S.PCR,((x,R.TEMPLATE),(p1,R.STRUCTURAL),(p2,R.STRUCTURAL),(pol,R.CATALYST)),(y,),geometry=PCRGeometry.unavailable(x.state, reason='PCR receives recovered linker-ligated cDNA. Figure 1D places the added linker at the RT-stop end and supports a two-linker substrate, but the ordered primers and exact contacts remain open.'),source=SOURCE);x=y
 size_select('pcr_gel','SourcePCRproductgelpurification;exactproductionwindowunassigned');clean('pcr_precip','SourceprecipitationafterPCRgelpurification')
 other=g.input('other_libraries','ActualotherPCRproductsinthestudypool;number/compositionunassembled',K.MOLECULAR);pool=g.product('pool','Sourcepooledsequencingpreparation',K.MOLECULAR,state=x.state);g.react('pooling','SourcephysicalPCRlibrarypool',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
 acquisition_source = 'Published PLOS Biology D-seq Methods PMC9129914 lines 160 and 168'
 sequencer = g.input('hiseq_2500', 'Illumina HiSeq 2500', K.CONDITION, source=acquisition_source)
 lib = g.product('library', 'The retained wild-type D-seq library pool on the instrument', K.LIBRARY,
                 state=pool.state)
 g.react('loading', 'Submit the gel-purified PCR library pool for acquisition', S.GENERIC,
         ((pool, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,), changes_molecule=False,
         source=acquisition_source)
 g.declare_reviewed_scope(
     ('pcr_gel', 'pcr_precip', 'pooling', sequencer.id, 'loading', lib.id), acquisition_source)
 g.sequence(lib, SequencingPlan(
     limitation='The published library preparation names Illumina HiSeq 2500. Mate layout, cycles, '
                'index acquisition and exact loaded primers remain open. After acquisition, '
                'demultiplexed reads are adapter-trimmed, deduplicated with the UMI, and UMI-trimmed '
                'before mapping. The strand-specific read end is called on uniquely mapped reads. '
                'The reported RT stops 1 nt downstream of D are the measured readout. ' + NOTICE))
 g.declare_reviewed_scope(
     ('zinc_condition', 'fragment', 'fragment_precip_condition', 'fragment_precip',
      'bh4', 'reduce', 'acid', 'quench', 'reduce_precip_condition', 'reduce_precip',
      'cip', 'pnk', 'end_process', 'rna_select_gel', 'rna_select',
      'rna_gel_elute_condition', 'rna_gel_elute', 'rna_precip_condition', 'rna_precip'),
     'Published D-seq Methods, PMC9129914 line 160, yeast RNA fragmentation through gel recovery. '
     'The Methods window is preserved and the distinct Figure 1D window remains documented.',
 )
 g.declare_reviewed_scope(
     ('cdna_aliquot', 'cdna_linker', 'linker_anneal_condition', 'linker_prepare',
      'cdna_ligase', 'cdna_lig_condition', 'cdna_ligate',
      'pcr_forward', 'pcr_reverse', 'phusion', 'pcr',
      'pcr_gel_gel', 'pcr_precip_condition', 'other_libraries'),
     'Published D-seq Methods, PMC9129914 line 160, cDNA recovery, linker attachment and PCR. '
     'The complete linker and primer orders are still unassigned.',
 )
 g.add_source_item(SourceItem('pending', 'Whole adapter/RT/PCR ends, junctions, purification and read layout',
                              'Selected published main Methods and dataset identity GEO GSE175549 / BioProject PRJNA732699. Remaining procedural sources and the selected run layout are open.'))
 return g

PAGE_FILE = 'd-seq.html'


def render_page():
    graph = protocol_graph()
    terminal = 'library'
    return '\n'.join((
        head('D-seq (Draycott 2022)'), '<main class="wrap"><h1>D-seq (Draycott 2022)</h1>',
        '<p><a href="01_d-seq.html">Research notes</a></p>',
        info('Private schematic. Selected wild-type yeast library path. Inferred states preserve the cDNA stop end and its subsequent linkage. Full adapter orders and occupied primer sites remain open.'),
        info('The published Methods place fragmentation before borohydride treatment. '
             'GEO GSM5341468 describes treatment before fragmentation and identifies T4 RNA '
             'ligase I for the first adapter ligation. The workflow follows the article order. '
             'The order used for that deposited sample remains unresolved.'),
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        info(graph.sequencing[terminal].limitation),
        '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph()
 c('NoTAPorDUSgeneticconstructioninvented',not any('tap'in s or'dus'in s for s in g.steps),True)
 c('RNAendrepairkeepsbothsourceenzymes',[i.material for i in g.steps['end_process'].inputs if i.role==R.CATALYST],['cip','pnk'])
 c('Firstligationconsumesactualsourceadapter','three_adapter'in[i.material for i in g.steps['rna_ligate'].inputs if i.role==R.STRUCTURAL],True)
 c('RTconsumesproducedprimer',[i.material for i in g.steps['rt'].inputs if i.role==R.STRUCTURAL and g.materials[i.material].kind==K.OLIGO],['rt_retained_primer'])
 c('Actual5ulstockremainderretained','cdna_remainder'in g.terminals,True)
 c('Secondligationusesretainedlinker',[i.material for i in g.steps['cdna_ligate'].inputs if i.role==R.STRUCTURAL],['retained_linker'])
 c('Knownpartialfirstendandunassembledsecondend',(g.steps['rna_ligate'].geometry.availability,g.steps['cdna_ligate'].geometry.availability),('known','unavailable'))
 src=Source(sources_root()/'d-seq-draycott2022__10.1371+journal.pbio.3001622'/'journal.pbio.3001622_PMC9129914.xml.txt','PublishedmainMethods159/Fig1Doriginalp3')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('SourceRNAselectionMethods70to80','RNAfragments(70to80nt)'in t,True);c('SourcecDNAtruncationwindow50to80','TruncatedcDNAsweresizeselected(50to80nt)'in t,True)
 c('Privatepartialgraph',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
