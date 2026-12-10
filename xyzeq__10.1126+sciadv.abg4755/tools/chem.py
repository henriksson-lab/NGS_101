"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem
from pcr import PCRGeometry
from protocol_model import role
from seqprimers import read_spec, read_spec_table

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled', *, state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.DEPROTEINIZATION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind==S.MAGIC else {}
 if kind==S.GENERIC:
  kw['changes_molecule'] = False
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g, key, preparation, instrument, measurement):
 retained = g.product(key + '_0', 'Production library retained after QC allocation',
                      K.MOLECULAR, state=preparation.state)
 aliquot = g.product(key + '_1', 'Separate library QC aliquot', K.QC, state=preparation.state)
 g.react(key, 'Allocate a library aliquot for ' + instrument,
         S.SPLIT, ((preparation, R.TEMPLATE),), (retained, aliquot))
 device = g.input(key + '_instrument', instrument, K.CONDITION)
 analyzed = g.product(key + '_analyzed', measurement + ' measured', K.QC)
 g.react(key + '_measure', 'Measure ' + measurement + ' with ' + instrument,
         S.GENERIC, ((aliquot, R.TEMPLATE), (device, R.CONDITION)), (analyzed,),
         changes_molecule=False)
 g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'Separate analytical material.'))
 g.declare_reviewed_scope(
     (key, key + '_instrument', key + '_measure'),
     'Published PMC8059935 XYZeq methodology, line 222, final library QC')
 return retained

def pcr(g,key,x,label,primers,*,state=None,reason,mix_label=None):
 ps=[g.input(key+'_p'+str(i),lab,K.OLIGO,state=primer_state) for i,(lab,primer_state) in enumerate(primers)]
 additional = ()
 if mix_label is None:
  e=g.input(key+'_enzyme',label+' source catalyst',K.CATALYST)
 else:
  stock=g.input(key+'_mix',mix_label,K.MOLECULAR)
  e=g.product(key+'_enzyme','Polymerase in this master mix',K.CATALYST)
  components=g.product(key+'_mix_components','Other components in this master mix',K.MOLECULAR)
  g.react(key+'_mix_inventory','Identify co-present master mix contributions',S.GENERIC,
          ((stock,R.TEMPLATE),),(e,components),changes_molecule=False,
          source='Published XYZeq Methods PMC8059935 line 222')
  additional=((components,R.STRUCTURAL),)
 y=g.product(key+'_product','New DNA copies plus original DNA/free primers/reagents',K.MOLECULAR,state=state)
 geom=PCRGeometry.unavailable(x.state,reason=reason)
 g.react(key,label,S.PCR,((x,R.TEMPLATE),*((p,R.STRUCTURAL) for p in ps),(e,R.CATALYST),*additional),(y,),geometry=geom)
 return y

def finish(g,x,limitation):
 source = 'Published XYZeq tissue Methods, PMC8059935 line 222'
 platform = g.input('illumina_platform', 'Illumina NovaSeq or HiSeq 4000', K.CONDITION,
                    source=source)
 lib = g.product('library', 'Tissue library submitted for sequencing', K.LIBRARY, state=x.state)
 g.react('library_identity', 'Submit the recovered tissue library for sequencing',
         S.GENERIC, ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
         changes_molecule=False, source=source)
 g.declare_reviewed_scope((platform.id, 'library_identity', lib.id), source)
 g.sequence(lib, SequencingPlan(acquired_roles=('Read 1', 'Read 2', 'Index 1 (i7)', 'Index 2 (i5)'),
                               read_lengths={'Read 1': 26, 'Read 2': 98, 'Index 1 (i7)': 8, 'Index 2 (i5)': 8},
                               read_uses=READ_USES, deposited_reads=(L20T_ARCHIVE,),
                               limitation=limitation))
 g.cover_source_item(SourceCoverage('cell_assignment', 'modelled', lib.id))
 g.add_source_item(SourceItem('pending', 'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
                             'Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
 return g

from illumina import P5,TRUSEQ_READ1
SOURCE='Published XYZeq main PMC8059935, Results136/Fig1A-B and Methods210–222/238; rendered original Fig1B p3. Selected tissue route; The recovered DC1 supplement contains figures and gene-analysis tables. Exact template-switch and tagmentation geometry remains open.'
L20T_ARCHIVE = DepositedReadLayout(
    'SRR13381654', (('Read 1', 26), ('Read 2', 79)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR13381654')
READ_USES = {'Read 1': 'extract', 'Read 2': 'include', 'Index 1 (i7)': 'demultiplex',
             'Index 2 (i5)': 'extract_and_demultiplex'}
def rt_primer():
 s=Scene();s.strand('well_rt',[Segment('R1 3prime partial body',TRUSEQ_READ1[-22:]),Segment('UMI','N'*10,placeholder=True,feature=feature('xyz_umi','umi','random')),Segment('spatial microwell barcode','N'*16,placeholder=True,feature=feature('xyz_spatial','spatial_barcode','unknown')),Segment('oligo dT','T'*18)]);return s

def primer_derived_cdna():
    scene = Scene()
    primer_parts = rt_primer().strands["well_rt"].segs
    scene.strand("spatial copy", [
        *primer_parts, Segment("Transcript-derived sequence", "X" * 24, placeholder=True),
    ], label="Representative spatial first-strand cDNA")
    scene.junction("spatial copy", primer_parts[-1].name, "Transcript-derived sequence",
                   "Inferred extension boundary")
    return scene


def inferred_well_index_contact(retained):
    contact = retained.strands['spatial copy'].segs[0]
    primer = pcr_index_primer().strands['indexing_primer'].segs
    read_arm = primer[-1].top
    if not read_arm.endswith(contact.top):
        raise ValueError('The well-indexing primer must end with the spatial RT primer handle')
    scene = Scene()
    site = Segment('complementary spatial RT handle', revcomp(contact.top), inferred=True)
    paired = Segment('well-index primer 3′ tract', contact.top, inferred=True)
    scene.strand('candidate', (site,))
    scene.anneal('indexing_primer', (
        *primer[:-1], Segment('additional Read 1 bases', read_arm[:-len(contact.top)]), paired,
    ), to='candidate', pair=(paired.name, site.name),
        label='INFERRED — contact on a complementary copy of the spatial RT handle')
    return scene


PAGE_FILE = "xyzeq.html"


def render_page():
    title = "XYZeq — tissue transcriptome library"
    graph = protocol_graph()
    retained = graph.materials['second_rt_product'].state
    plan = graph.sequencing['library']
    rt_primer_state = graph.materials['spatial_rt_primer'].state
    selected_route = Workflow(
        MolecularState('Spatial RT primer in a microwell', tuple(rt_primer_state.rows())),
        track_graph=False,
    )
    for key, action, note in (
        ('spatial_rt_product', 'Copy tissue RNA with the spatial primer',
         'The first-strand cDNA carries the 10-base UMI and 16-base microwell barcode.'),
        ('well_index_pcr_product', 'Add the PCR-well index to the retained cDNA',
         'The model follows a copy with the index encoding the second physical well. '
         'The complementary daughter required for the displayed primer contact is conditional.'),
        ('tag_product', 'Retain the spatially indexed end during tagmentation',
         'The diagram follows one compatible barcode-bearing fragment. The transferred '
         'strand and gap geometry remain open.'),
        ('library', 'Recover a sequencing library with a sample index',
         'The final Nextera PCR adds the sample-level index on the P7 side. The selected '
         'molecule retains the spatial barcode, PCR-well index, UMI and transcript-derived insert.'),
    ):
        output = graph.materials[key]
        selected_route.react(action, output.state.rows(), name=action, note=note)
    return "\n".join((
        head(title), '<main class="wrap">', f"<h1>{title}</h1>",
        '<p><a href="01_xyzeq.html">Research notes</a></p>',
        '<p>The selected mouse liver tumor library links each transcript to its array position and PCR well.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'],
                      'Inferred from Figure 1B and the printed primer. The 10-base UMI precedes the 16-base spatial barcode.', plan.read_uses['Read 1']),
            read_spec('Read 2', plan.read_lengths['Read 2'],
                      'Transcript-derived insert for gene assignment.', plan.read_uses['Read 2']),
            read_spec('Index 1 (i7)', plan.read_lengths['Index 1 (i7)'],
                      'P7-side Nextera sample index.', plan.read_uses['Index 1 (i7)']),
            read_spec('Index 2 (i5)', plan.read_lengths['Index 2 (i5)'],
                      'P5-side PCR-well barcode. Together with the spatial barcode it distinguishes cells.', plan.read_uses['Index 2 (i5)']),
        ), 'The tissue Methods report the cycle counts below. The diagram follows the orientation in Figure 1B. '
           'Exact occupied sequencing primers and the physical index orders remain open.'),
        '<p>The matched mouse L20T archive stores 26 bases in Read 1 and 79 bases in Read 2 '
        'on NovaSeq 6000. The tissue Methods report 98 cycles for Read 2. '
        'The matched experiment leaves the reason for the shorter stored mate open. '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRX9804440">SRX9804440</a></p>',
        '<h2>From the spatial primer to the indexed library</h2>',
        workflow_panel(selected_route),
        '<details><summary>Conditional PCR-well primer contact</summary>',
        panel(inferred_well_index_contact(retained).rows(), caption="INFERRED — conditional well-index primer contact"),
        '</details>',
        '<details><summary>Full tissue library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library")), '</details>',
        '<details><summary>Matched liver tumor archive</summary>',
        '<p>The L20T example includes mouse liver from the MC38 tumor experiment with a '
        'HEK293T control. GEO records NovaSeq 6000. The stored per-read lengths remain open. '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5009532">GEO GSM5009532</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRX9804440">SRA SRX9804440</a></p></details>',
        "</main>",
    ))


def pcr_index_primer():
 s=Scene();s.strand('indexing_primer',[Segment('P5',P5),Segment('PCR well barcode i5; exact value and molecular length unassembled','[i5]',placeholder=True,feature=feature('xyz_pcr_well','cell_barcode','unknown')),Segment('R1',TRUSEQ_READ1)]);return s


def well_indexed_end(retained):
    p5, well, r1 = pcr_index_primer().strands['indexing_primer'].segs
    rt_handle, *spatial_product = retained.strands['spatial copy'].segs
    if not r1.top.endswith(rt_handle.top):
        raise ValueError('The retained cDNA handle must match the end of the well primer')
    parts = [
        p5,
        Segment('PCR-well i5', 'N' * 10, placeholder=True, feature=well.feature,
                note='Schematic width; molecular index length remains unresolved'),
        r1,
        *spatial_product,
    ]
    return Scene.duplex(parts, label='INFERRED — representative well-indexed cDNA duplex')


def barcode_end(retained, *, final=False):
    view = Scene()
    if final:
        view.strand('library strand', [
            *retained.strands['retained strand'].segs,
            role('Read 2 side; bases unresolved'),
            role('Nextera p7 sample index', molecular_feature=feature('xyz_sample', 'sample_index', 'unknown')),
            role('P7 flow-cell end; bases unresolved'),
        ], label='INFERRED — source Figure 1B library order')
        return view
    view.strand('retained strand', retained.strands['top'].segs,
                label='INFERRED — retained barcode end on one tagmented strand')
    view.note('retained strand', 'Companion strand, transferred oligo and gap positions remain unresolved.')
    return view


def protocol_graph():
 g=ProtocolGraph('XYZeq — source-qualified tissue route',authority=SOURCE,representation='published_instance')
 x=g.input('organ','Selected murine liver tissue preparation with representative resident-cell RNA',K.BIOLOGICAL,primary=True)
 x = op(g, 'prefreeze', x, 'Equilibrate tissue in ice-cold DMSO-free freezing medium',
        S.GENERIC, 'Source 30-minute medium incubation')
 dsp = g.input('dsp', 'DSP crosslinking reagent', K.MOLECULAR)
 fixation = g.input('dsp_conditions', 'Ice-cold fixation with 10% FCS for 30 minutes', K.CONDITION)
 fixed = g.product('fixed_tissue', 'DSP-fixed tissue', K.MOLECULAR)
 g.react('fix_tissue', 'Fix the equilibrated tissue with DSP', S.CROSS_LINKING,
         ((x, R.TEMPLATE), (dsp, R.STRUCTURAL), (fixation, R.CONDITION)), (fixed,))
 x = op(g, 'neutralize', fixed, 'Neutralize the fixative in ice-cold Tris-HCl',
        S.QUENCHING, 'Source 20 mM Tris-HCl, pH 7.5')
 x = op(g, 'freeze_tissue', x, 'Seal the tissue in a cryomold and freeze overnight',
        S.THERMAL_TREATMENT, 'Source slow freeze at −80 °C')
 x=op(g,'section',x,'Source25um tissue section placed on preloaded microwell array at−80C; orientation recorded and chamber gasket sealed',S.GENERIC,'Source preprintedspatial oligo array; distinct RT wells are physical partitions')
 rp=g.input('spatial_rt_primer','Source main214 oligo dT; UMI/spatial meaning verified Fig1B, no concrete spatial whitelist assigned',K.OLIGO,state=rt_primer())
 control=g.input('hek293t_control','Source DSP-fixed HEK293T cells,5ul at10x10^6cells/ml added to RT digestion mix for tissue experiments; actual per-well distribution variable',K.BIOLOGICAL)
 enz=g.input('rt1_cocktail','Source RT/digestion/permeabilization cocktail; complete enzyme/buffer identity not assembled from main',K.CATALYST)
 y=g.product('spatial_rt_product','Retained source cells/tissue/cDNA hybrids/free primers/cocktail and control cells; chemical products unassembled',K.MOLECULAR,state=primer_derived_cdna(),inferred=True)
 g.react('spatial_rt','INFERRED — retain the spatial primer in the first copy after stepwise warming and 20 min at 42 °C',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(rp,R.STRUCTURAL),(control,R.SPIKE_IN),(enz,R.CATALYST)),(y,))
 x=cleanup(g,'release',y,'Source chip in50ml1xSSC plus25%FCS,vortex,1000rcf10min,remove excess volume; collected cells retained, carryover not assumed zero')
 x = cleanup(g, 'filter_cells', x, 'Filter recovered cells before staining')
 stain = g.input('dapi', 'DAPI stain', K.MOLECULAR)
 stained = g.product('filter_dapi_product', 'Filtered cells stained with DAPI',
                     K.MOLECULAR, state=x.state)
 g.react('filter_dapi', 'Stain the filtered cells with DAPI before sorting', S.BINDING,
         ((x, R.TEMPLATE), (stain, R.STRUCTURAL)), (stained,))
 x = stained
 sorted_cells,unsorted=split(g,'sort_to_plate',x,('Source sorted cells partitioned to96wellplates preloaded5ul secondRT mix','Uncollected sorting material; exact source recovery/fate unassigned'))
 g.mark_terminal(Terminal(unsorted.id,Disposition.UNRESOLVED,'Source does not establish exact sort recovery here. This is a physical fraction, not computational count filtering.'))
 rp2=g.input('second_rt_primer','Source second RT primer(s), exact identities/geometry unassembled',K.OLIGO);e2=g.input('second_rt_catalyst','Source second RT enzyme/mix; identity unassembled',K.CATALYST);x=g.product('second_rt_product','Second RT preparation retaining original sorted material/reagents; complete product unassembled',K.MOLECULAR,state=sorted_cells.state,inferred=True);g.react('rt2','Source second RT42C1.5h in plate wells; full mix/lysis/template-switch chemistry unassembled',S.REVERSE_TRANSCRIPTION,((sorted_cells,R.TEMPLATE),(rp2,R.STRUCTURAL),(e2,R.CATALYST)),(x,))
 x=pcr(g,'well_index_pcr',x,'Source2xKapaHotStartReadyMix PCR with P5-i5-R1 indexing primer; companion primer/program unassembled',(('Main222 indexing primer; i5 identifies PCR well',pcr_index_primer()),('Source companion PCR primer not assembled',None)),
       state=well_indexed_end(x.state),
       reason='The carried first-strand view retains a handle that matches the indexing primer in the same orientation. '
              'The local reference requires a complementary daughter from the actual retained RT preparation. '
              'The source does not establish that daughter or the opposing primer contact.',
       mix_label='2× KAPA HotStart ReadyMix for PCR-well indexing')
 other_wells = g.input('other_indexed_wells', 'Independently indexed PCR products from other wells',
                       K.MOLECULAR, primary=True)
 pooled = g.product('pooled_pcr','Physical pool of indexed well contents',K.MOLECULAR,state=x.state)
 g.react('pool','Pool indexed PCR well contents into collection tubes',S.POOL,
         ((x,R.TEMPLATE),(other_wells,R.TEMPLATE)),(pooled,))
 x=pooled
 x=cleanup(g,'cdna_spri',x,'Source AMPureXP SPRI cDNA purification; exact ratio/elution not specified in selected main scope')
 enzyme=g.input('nextera_catalyst','Source tagmentation transposase, exact formulation/version unassembled',K.CATALYST);adapter=g.input('nextera_adapter','Source tagmentation adapter stock, exact loaded oligo/strand ends unassembled',K.ADAPTER)
 y=g.product('tag_product','Source tagmented cDNA/reagents; exact strand ends and retained molecules unassembled',K.MOLECULAR,
             state=barcode_end(x.state))
 g.react('tagmentation','Source cDNA tagmented before final Nextera-p7 index PCR',S.TAGMENTATION,((x,R.TEMPLATE),(enzyme,R.CATALYST),(adapter,R.STRUCTURAL)),(y,))
 x=pcr(g,'final_pcr',y,'Source amplified with Illumina Nextera library p7 index; full partner primer/cycles unknown in selected main scope',(('Source Nextera p7 index primer',None),('Source paired finalPCR primer',None)),
       state=barcode_end(y.state, final=True),
       reason='The transferred strand, gap geometry, full primer orders and occupied contacts remain unresolved.')
 x=assay(g, 'bioanalyzer_qc', x, 'BioAnalyzer', 'library fragment size profile')
 x=assay(g, 'qubit_qc', x, 'Qubit', 'library concentration')
 g.declare_reviewed_scope((
     'organ', 'prefreeze', 'prefreeze_stock', 'dsp', 'dsp_conditions', 'fix_tissue',
     'neutralize', 'neutralize_stock', 'freeze_tissue', 'freeze_tissue_stock',
 ), 'Published XYZeq PMC8059935 Methods, tissue preparation line 210.')
 g.declare_reviewed_scope((
     'section', 'section_stock', 'spatial_rt_primer', 'hek293t_control', 'spatial_rt',
     'rt1_cocktail', 'second_rt_primer', 'second_rt_catalyst',
     'release', 'release_condition', 'filter_cells', 'filter_cells_condition',
     'dapi', 'filter_dapi', 'sort_to_plate', 'rt2', 'well_index_pcr_p0',
     'well_index_pcr_mix', 'well_index_pcr_mix_inventory', 'well_index_pcr',
     'other_indexed_wells', 'pool', 'cdna_spri', 'cdna_spri_condition',
     'tagmentation', 'nextera_adapter', 'nextera_catalyst', 'final_pcr_p0',
     'final_pcr_p1', 'final_pcr_enzyme', 'well_index_pcr_p1', 'final_pcr',
 ), 'Published XYZeq PMC8059935 Figure 1A–B and Methods lines 214 and 222. '
    'Scoped named operations and reagent roles only; unordered primer and catalyst identities remain open.')
 g.add_source_item(SourceItem(
     'cell_assignment','Published XYZeq single-cell analysis Methods',
     'The second combinatorial index demultiplexes the paired sequencing output. '
     'The first combinatorial index enters computational cell assignment. '
     'Neither index separates the physical sequencing stock.',
 ))
 return finish(g,x,'Source NovaSeq/HiSeq4000 R1=26,R2=98,I1=8,I2=8. Fig1B cellular '
               'identifier combines spatial16 and PCRwelli5; UMI10 separate. Primer '
               'landing and feature positions across complete cycles remain open.')

def selftest():
 import xml.etree.ElementTree as ET
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph()
 c('Distinct indexed well preparations enter the physical pool',
   (g.steps['pool'].kind, [item.material for item in g.steps['pool'].inputs]),
   (S.POOL, ['well_index_pcr_product', 'other_indexed_wells']))
 c('SecondRT remains separate from arrayRT',all(k in g.steps for k in ('spatial_rt','rt2')),True)
 c('SourcePCRwelli5 has cell meaning',pcr_index_primer().strands['indexing_primer'].segs[1].feature.role,'cell_barcode')
 first_insert = g.materials['spatial_rt_product'].state.strands['spatial copy'].segs[1:]
 sequenced = g.materials['library'].state.strands['library strand'].segs
 c('Selected cDNA retains its UMI, spatial barcode, oligo(dT) and insert through the sequenced endpoint',
   sequenced[3:7], first_insert)
 c('Only the final PCR contributes the sample index on the selected strand',
   (len(g.materials['tag_product'].state.strands['retained strand'].segs),
    sequenced[-2].feature.role), (7, 'sample_index'))
 c('Complete unknown chemistry prevents public promotion',bool(g.publication_problems()),True)
 src=Source(sources_root()/'xyzeq__10.1126+sciadv.abg4755'/'sciadv.abg4755_PMC8059935.xml.txt','Publishedmain214/222 andFig1B renderedp3')
 if have(c,src,label='Publishedmain'):
  t=''.join(src.path.read_text().split());c('WholeRT fixed pieces and source16bp placeholder retained',TRUSEQ_READ1[-22:]+'N'*10+'[16–basepairuniquespatialbarcode]'+'T'*18 in t,True)
  c('Wholeindexprimer source body matches importedcanonicalparts',P5+'[i5]'+TRUSEQ_READ1 in t,True)
  c('Selected read cycles source transcription','read1:26cycles;read2:98cycles;index1:8cycles;index2:8cycles'in t,True)
 archive = Source(src.path.parent / 'sra-SRX9804440-full.xml', L20T_ARCHIVE.source_url)
 if have(c, archive):
  record = ET.parse(archive.path)
  runs = record.findall('.//RUN')
  layouts = {tuple((int(read.get('average')), float(read.get('stdev')))
                   for read in run.findall('./Statistics/Read')) for run in runs}
  c('Matched L20T archive stores a consistent mate layout across all 384 runs',
    (record.findtext('.//INSTRUMENT_MODEL'), len(runs), layouts),
    ('Illumina NovaSeq 6000', 384, {tuple((length, 0) for _, length in L20T_ARCHIVE.reads)}))
 c.report()
if __name__=='__main__':selftest()
