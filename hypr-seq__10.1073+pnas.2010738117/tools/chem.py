"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene,Segment,revcomp,feature
from pcr import PrimerExtension
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled'):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels,*,state=None):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g, key, x, label, *, source):
 retained = g.product(key + '_0', 'Retained preparation after analytical sampling',
                      K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
 analytical = g.product(key + '_1', label, K.QC, state=x.state, chemical_state=x.chemical_state)
 g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (retained, analytical),
         changes_molecule=False, source=source)
 g.mark_terminal(Terminal(analytical.id, Disposition.QC, 'Separate analytical material.'))
 g.declare_reviewed_scope((key,), source)
 return retained

def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

def finish(g,x,limitation):
 lib=g.product('library','Source recovered sequencing preparation; complete molecular state unassembled',K.LIBRARY);g.react('library_identity','Source recovered sequencing library',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False);g.sequence(lib, SequencingPlan(
     acquired_roles=('Read 1', 'Index 1', 'Index 2'),
     read_lengths={'Read 1': 35, 'Index 1': 8, 'Index 2': 12},
     read_uses={'Read 1': 'Identify the probe and reporter UMI.',
                'Index 1': 'The computational pipeline uses this for the bead barcode.',
                'Index 2': 'The computational pipeline demultiplexes by the well barcode.'},
     limitation=limitation + ' GSM4783936 links the high-expression K562 example to NextSeq 550 '
                'run SRR12646008, archived as paired with a mean of 53 bases per spot. The archive '
                'aggregate does not settle the disagreement about index assignments.'));g.add_source_item(SourceItem('pending','Full source-specific substrate/adapter/end/read geometry and historical kit originals','The published emulsion Methods delegates the soluble indexing primer to Dataset S3 '
 'pnas.2010738117.sd03.xlsx. Its linked workbook was inaccessible. The article’s '
 'protocols.io link redirects to version 1 without a readable body. Exact occupied '
 'droplet products and sample-to-platform assignment remain open.'));return g

from dataclasses import dataclass
from illumina import P7
SOURCE='Published PNAS2020 article primaryHTML Design of probes250–283/ExperimentalProtocol285–304/Computational310–320. Local generic/Cloud acquisition unavailable; primarybrowseroriginal read. SI Appendix unavailable, not confirmed absent. Not conventional HCR-chain or RNA-copy sequencing.'
INIT5='GGAGGGCAGCAAACGG'
INIT3='GAAGAGTCTTCCTTTACG'
PBS='CTCGACCGTTAGCAAAGCTC'
B1H1='CGTAAAGGAAGACTCTTCCCGTTTGCTGCCCTCCTCGCATTCTTTCTTGAGGAGGGCAGCAAACGGGAAGAG'
READOUT='CTTACGGATGTTGCACCAGCAAGAAAGAATGCGA'
BEAD_SUFFIX='GTTGGCACCAGGCTTACGGATGTTGCACCAGC'
READ1='GACACATGGGCGGAGCTTTGCTAACGGTCGAG'
INDEX1='GCTGGTGCAACATCCGTAAGCCTGGTGCCAAC'
INDEX2='CTCGACCGTTAGCAAAGCTCCGCCCATGTGTC'
INDEXING_NOTICE='Published sequencing paragraph says Index1=8/Index2=12, but custom bead has12J positions and computational demultiplexing calls Index1 bead barcode and Index2 well/sample barcode. ActualSI FigS2 andDatasetS3 unresolved. Keep both printed statements; no silently repaired mask.'


def reporter_initiator_parts():
    return [Segment('5′ initiator', INIT5), Segment('5′ spacer', 'AA'),
            Segment('target-specific probe arm', 'N' * 25, placeholder=True),
            Segment('10-nt event UMI', 'N' * 10, placeholder=True,
                    feature=feature('hypr_umi', 'umi', 'random')),
            Segment('primer binding site', PBS)]


def reporter_ligation_geometry():
    upstream = revcomp(INIT3) + revcomp(INIT5)
    if not B1H1.startswith(upstream):
        raise ValueError('Both HyPR initiators must occupy adjacent upstream B1H1 sites')
    downstream = B1H1[len(upstream):]
    footprint = max(n for n in range(1, len(READOUT) + 1)
                    if downstream.startswith(revcomp(READOUT[-n:])))
    scene = Scene()
    scene.strand('B1H1', [Segment('3′ initiator site', revcomp(INIT3), inferred=True),
                          Segment('5′ initiator site', revcomp(INIT5), inferred=True),
                          Segment('readout site', downstream[:footprint], inferred=True),
                          Segment('remaining B1H1 sequence', downstream[footprint:])],
                 label='INFERRED — regional opened B1H1 scaffold')
    scene.anneal('3′ probe', [Segment('3′ homology arm', 'N' * 25, placeholder=True),
                             Segment('3′ spacer', 'TA'), Segment('3′ initiator', INIT3)],
                 to='B1H1', pair=('3′ initiator', '3′ initiator site'),
                 unpaired=('3′ homology arm', '3′ spacer'), label='3′ initiator probe')
    five = reporter_initiator_parts()
    scene.anneal('5′ probe', five, to='B1H1', pair=('5′ initiator', '5′ initiator site'),
                 unpaired=tuple(part.name for part in five[1:]), label='5′ initiator probe', mod5='P')
    scene.anneal('readout', [Segment('readout 5′ tail', READOUT[:-footprint]),
                             Segment('readout 3′ arm', READOUT[-footprint:])], to='B1H1',
                 pair=('readout 3′ arm', 'readout site'), unpaired=('readout 5′ tail',),
                 label='readout oligo', mod3='OH')
    if scene.strands['5′ probe'].span('5′ initiator')[1] != scene.strands['readout'].span('readout 3′ arm')[0]:
        raise ValueError('HyPR reporter ends must meet at one ligatable nick')
    scene.ligation_end('5′ probe', '5′ initiator', kind='splinted', polarity='5-prime',
                       owner='substrate', text='initiator 5′ phosphate')
    scene.ligation_end('readout', 'readout 3′ arm', kind='splinted', polarity='3-prime',
                       text='readout 3′ hydroxyl meets the initiator at the nick')
    return AdapterLigationGeometry.known('splinted', scene,
        statement='The PNAS Methods print B1H1 and both ligating oligos. Their complementary spans place '
                  'the readout 3′ hydroxyl beside the initiator’s 5′ phosphate. The target-specific homologies are symbolic.')


def ligated_reporter():
    scene = Scene()
    scene.strand('reporter', [Segment('readout', READOUT), *reporter_initiator_parts()],
                 label='DNA reporter after nick sealing')
    scene.junction('reporter', 'readout', '5′ initiator', 'T4 DNA ligase joins the DNA reporter')
    scene.strand('associated species', [Segment('RNA, companion probes and free reagents',
                 '[source RNA and companion probes in the preparation]', placeholder=True)])
    return scene
@dataclass(frozen=True)
class SelectedProbePair:
 target_reference:str
 inferred:bool=True
 def __post_init__(self):
  if len(self.target_reference)!=52 or set(self.target_reference)-set('ACGT'):raise ValueError('Explicit caller-selected52nt target DNA-alphabet reference required')
 def probes(self):
  left,right=self.target_reference[:25],self.target_reference[27:]
  five=Scene();five.strand('selected 5prime initiator',[Segment('source initiator',INIT5,inferred=self.inferred),Segment('source spacer','AA',inferred=self.inferred),Segment('right25nt reference homology',revcomp(right),inferred=self.inferred),Segment('10nt source eventUMI','N'*10,placeholder=True,inferred=self.inferred,feature=feature('hypr_umi','umi','random')),Segment('source primer binding site',PBS,inferred=self.inferred)],mod5='5Phos')
  three=Scene();three.strand('selected3primeinitiator',[Segment('left25nt reference homology',revcomp(left),inferred=self.inferred),Segment('source spacer','TA',inferred=self.inferred),Segment('source initiator',INIT3,inferred=self.inferred)])
  return five,three

def bead_stock():
 s=Scene();s.strand('source custom68mer bead oligo',[Segment('source P7',P7),Segment('12position bead identifier','N'*12,placeholder=True,feature=feature('hypr_bead_barcode','cell_barcode','unknown',note='Source writes12Js; multiple bead barcodes may be coencapsulated and merged computationally.')),Segment('source bead primer tail',BEAD_SUFFIX)],mod5='bead-linker-PC-linker');return s

def bead_primer_reference():
    """Check the printed bead primer on a conditional first reporter copy."""
    reporter = Construct(ligated_reporter().strands["reporter"].segs,
                         name="Representative ligated reporter")
    site = Construct((Segment("Complement of the reporter primer site", revcomp(PBS),
                              inferred=True),), name="Conditional soluble primer contact")
    initial_copy = PrimerExtension(
        reporter, site, len(PBS),
        "The reference assumes a first copy primed at the reported primer-binding site.")
    bead = Construct(bead_stock().strands["source custom68mer bead oligo"].segs,
                     name="Photoreleased bead oligo")
    return PrimerExtension(
        initial_copy.product("Conditional first reporter copy"), bead, 20,
        "The last 20 bases of the source bead oligo pair to the copied readout. "
        "The selected index primer order and the actual occupied reporter population remain open.")


def hybrid(g,key,x,name,state,label,product_state=None):
 pr=g.input(key+'_probe',name,K.OLIGO,state=state);y=g.product(key+'_product','Source target/probe complexes plus unbound/free reagent and all biological companion classes',K.MOLECULAR,state=product_state);g.react(key,label,S.HYBRIDIZATION,((x,R.TEMPLATE),(pr,R.STRUCTURAL)),(y,));return y

def protocol_graph():
 g=ProtocolGraph('HyPR-seq — source reporter ligation and droplet readout',authority=SOURCE,representation='published_instance')
 x=g.input('cells','Source dissociated cells containing chosen RNA targets; actual target probe panel/biologicalspecimen unassigned',K.BIOLOGICAL,primary=True)
 x=op(g,'fix',x,'Source5Mcells example:4%formaldehyde/PBS0.1%Tween20,1Mcells/ml,1hRT rocking')
 x=cleanup(g,'pbstrinse',x,'Source2x5mlPBS0.2%Tween wash;postfixation850g5minRT')
 x=op(g,'ethanol',x,'Source70%icecoldEtOH5ml,4C10min permeabilization')
 x=cleanup(g,'post_ethanol',x,'Source2x5mlPBST wash and transfer to2ml round-bottom tubes')
 x=op(g,'prehybridize',x,'Source500ul5xSSC/30%formamide/0.1%Tween37C5min')
 x=hybrid(g,'initiators',x,'Source two25nt RNA-homology initiators20nM each;5prime5Phos/10ntUMI/PBS; actual wholeDatasetS1 target probes unassembled',unknown('Actual whole source target-specific two-probe panel'), 'Source500ul pooled initiator probes37C overnight')
 x=cleanup(g,'probe_washes',x,'Source4x500ulhybridizationbuffer washes10min37C;500ul5xSSCT equilibration5minRT')
 x=hybrid(g,'b1h1',x,'Source MolecularInstrumentsB1H1 hairpin; separate95C90s then30minRT stock cooling',oligo_scene('B1H1',B1H1),'Source200ul75nM cooledB1H1,37C1h')
 x=cleanup(g,'b1h1_wash',x,'Source2x200ul5xSSCT washes after first hairpin; no HCR-chain primer default')
 geometry=reporter_ligation_geometry()
 x=hybrid(g,'readout',x,'Source adapted B1H2 readout oligo, separately cooled at 95 °C for 90 s, then 30 min at room temperature',
          oligo_scene('readout',READOUT),'INFERRED — position the readout at the B1H1 nick (200 µl, 75 nM; 37 °C, 1 h)',
          product_state=geometry.scenes[0])
 x=cleanup(g,'readout_wash',x,'Source3x500ul5xSSCT wash and200ul1xT4ligasebuffer equilibration')
 ligase=g.input('reporter_ligase','T4 DNA ligase, 1:100 in 200 µl 1× ligase buffer; 1 h at room temperature',K.CATALYST)
 reporter=g.product('ligate_reporter_product','Covalently ligated single-stranded DNA reporter',K.MOLECULAR,state=ligated_reporter())
 g.react('ligate_reporter','Ligate the readout 3′ end to the phosphorylated 5′ initiator',S.NICK_SEALING,
         ((x,R.TEMPLATE),(ligase,R.CATALYST)),(reporter,),geometry=geometry)
 x=reporter
 x=cleanup(g,'ligated_cell_wash',x,'Source3x500ulPBST washes and20um filtration; retained cells carry ligatedDNA reporters, actualcellloss not predicted')
 x=assay(g, 'count_cells', x, 'Sample the ligated cells for counting and suspension QC',
         source='Published HyPR-seq, Experimental Protocol, p. 33410, before Generation of emulsions.')
 used,rest=split(g,'cell_allocation',x,('Source2000cells for25ul emulsionPCR premix','Unused source ligated-cell stock; amount/fate unassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No implicit whole-cell-stock consumption.'))
 beads=g.input('beads','Source20000custom68mer photocleavable primer beads per25ul premix',K.OLIGO,state=bead_stock());idx=g.input('indexing_primer','Source500nM indexing primer from actualDatasetS3; whole body/samplevalue unreviewed',K.OLIGO,state=unknown('Source DatasetS3 indexing primer'))
 mix=g.input('evagreen','Source12.5ul2xEvaGreenSupermix plus buffers/water to25ul premix; catalyst and droplets oil components not fully assembled',K.CONDITION);premix=g.product('pcr_premix','Source25ul cells+beads+indexingprimer+PCRreagents physical mixture',K.MOLECULAR,state=unknown("Co-loaded cell reporters, bead primer, soluble index primer and PCR reagent classes; exact co-occupancy unassigned"));g.react('premix' ,'Source co-loaded cell/bead/PCR mixture before emulsification',S.GENERIC,((used,R.TEMPLATE),(beads,R.STRUCTURAL),(idx,R.STRUCTURAL),(mix,R.CONDITION)),(premix,),changes_molecule=False)
 used,rest=split(g,'cartridge_load',premix,('Source20ul25ul premix loaded to cartridge','Source untransferred5ul premix; subsequentfate unassigned'),state=premix.state);g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Loaded aliquot, not entire25ul source reaction.'))
 emulsion_source = 'Published HyPR-seq Methods, Droplet PCR, p. 33410'
 oil = g.input('droplet_oil', 'QX200 droplet generation oil', K.MOLECULAR, source=emulsion_source)
 droplets = g.product('generated_droplets', 'Emulsion containing the co-loaded reporters and bead primers',
                      K.MOLECULAR,state=used.state)
 g.react('generate_droplets', 'Emulsify the loaded reporter PCR premix',
         S.GENERIC, ((used,R.TEMPLATE),(oil,R.STRUCTURAL)), (droplets,),
         changes_molecule=False, source=emulsion_source)
 uv = g.input('bead_primer_uv', 'Source 365 nm light exposure', K.CONDITION,
              source=emulsion_source)
 released_view = Scene()
 released_view.strand("co-loaded material", droplets.state.strands["preparation"].segs,
                      label="Reporter and soluble index-primer classes remain in the emulsion")
 released_view.strand("released bead primer", beads.state.strands["source custom68mer bead oligo"].segs,
                      label="Reporter PCR primer after photocleavage; occupancy unresolved")
 released = g.product('primer_released_droplets', 'Emulsion after photocleavable primer release',
                      K.MOLECULAR,state=released_view)
 g.react('release_bead_primers', 'Photocleave the bead-bound primers in the existing emulsion',
         S.CHEMICAL_CONVERSION, ((droplets,R.TEMPLATE),(uv,R.CONDITION)), (released,),
         source=emulsion_source)
 g.declare_reviewed_scope((oil.id, 'generate_droplets', uv.id, 'release_bead_primers'), emulsion_source)
 pcr_program = g.input('droplet_pcr_program', 'Source 30-cycle droplet PCR thermal program',
                       K.CONDITION, source=emulsion_source)
 x = g.product('droplet_uv_pcr_product', 'Amplified reporters in emulsion', K.MOLECULAR)
 g.react('droplet_uv_pcr', 'Amplify the reporter DNA in the transferred emulsion',
         S.MAGIC, ((released,R.TEMPLATE),(pcr_program,R.CONDITION)), (x,),
         reason='The primers and catalyst were loaded into the emulsion earlier. '
                'Native reporter/primer occupancy and exact PCR products remain open.',
         source=emulsion_source)

 reference = bead_primer_reference()
 g.annotate(DetailView("droplet_uv_pcr", "INFERRED — bead-primer contact on a copied reporter",
                       reference.statement, state=reference.rows()))
 # Primers/catalyst were already co-loaded and remain inside the input mixture.
 # Keep this known compound operation opaque until full operational PCR geometry is assembled;
 # adding the external stocks again merely to satisfy PCR ports would duplicate material.
 # Selected source-allowed one-well breakage case; two-to-four well pools are a separate option.
 pool=x
 x=cleanup(g,'break_emulsions',pool,'Source40ul97%PFO,vortex5s/1000g1min; recover TOPaqueous layer, separate oil/otherphase waste')
 x=cleanup(g,'spri',x,'Source1.8xSPRI cleanup of aqueous amplicons')
 qc_source = 'Published HyPR-seq, Experimental Protocol, p. 33410, Generation of emulsions.'
 x=assay(g, 'gel_qc', x, 'Check the library aliquot for the reported 206 bp band and primer dimers', source=qc_source)
 x=assay(g, 'qubit_qc', x, 'Sample the library for Qubit quantification', source=qc_source)
 return finish(g,x,'SourceMiSeq6pMorNextSeq5501.8pM;Read1=35bp customREAD1,customINDEX1,both;NextSeq also customINDEX2. '+INDEXING_NOTICE+' ReporterUMIs label hybridization/ligation events; many probes can bind sameRNA, not oneUMI-per-nativeRNA guarantee. Bead merging is computational, not chemical barcode fusion. UnselectedactualRNAvariant/modification is not directly sequenced.')

PAGE_FILE = 'hypr-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    graph = protocol_graph()
    workflow = workflow_from_protocol_graph(
        graph, 'library', stop_steps=frozenset(('readout_wash',)),
    )
    return "\n".join((
        head('HyPR-seq native transcript reporter readout'), '<main class="wrap"><h1>HyPR-seq native transcript reporter readout</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        info('Read 1 identifies the probe and the reporter UMI. The Methods list 35 bases for Read 1 '
             'and lengths of 8 and 12 bases for Index 1 and Index 2. The computational pipeline uses '
             'Index 1 for the bead barcode, which it treats as 12 bases, and Index 2 for the well barcode. '
             'The physical index cycle mask remains open.'),
        info('GEO GSM4783936 identifies a native K562 high-expression panel. Its linked NextSeq 550 '
             'run SRR12646008 is filed as paired with a mean of 53 archived bases per spot. The archive '
             'label alone leaves the biological read roles and the deposited index allocation open.'),
        '<h2>From the associated probe preparation to the recovered reporter library</h2>',
        info(
            'Private preview begins with the associated probe preparation for an endogenous host '
            'transcript. INFERRED — the ligation schematic shows local reporter contact. The full study '
            'probe panel, soluble indexing primer and exact emulsion products remain open.'
        ),
        workflow_panel(workflow),
        '<details><summary>Conditional copied-reporter contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>', '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();p=SelectedProbePair('ACGT'*13);five,three=p.probes();c('Caller-selected reference defaults inferred',p.inferred,True);c('Selected 5prime probe uses downstream target25',five.strands['selected 5prime initiator'].segs[2].top,revcomp(p.target_reference[27:]));c('Cell and PCR stock remainders retained',all(k in g.terminals for k in ('cell_allocation_1','cartridge_load_1')),True);c('Gel is separate QC, not invented preparative selection','gel_qc_1' in g.terminals,True);c('Exact index/read layout remains unassembled',bool(g.publication_problems()),True)
 c('PCR follows primer release in the originally loaded emulsion',
   tuple(tuple(port.material for port in g.steps[step].inputs) for step in
         ('generate_droplets', 'release_bead_primers', 'droplet_uv_pcr')),
   (('cartridge_load_0', 'droplet_oil'), ('generated_droplets', 'bead_primer_uv'),
    ('primer_released_droplets', 'droplet_pcr_program')))
 geometry=g.steps['ligate_reporter'].geometry
 c('B1H1 primer-binding register at the two ligating ends',
   [part.top for part in geometry.scenes[0].strands['B1H1'].segs[:3]],
   [revcomp(INIT3),revcomp(INIT5),revcomp(READOUT[-15:])])
 c('Ligase substrate retains the annealed nick through the wash',
   g.materials['readout_wash_kept'].state is geometry.scenes[0],True)
 reporter=g.materials['ligate_reporter_product'].state.strands['reporter'].segs
 c('Reporter starts with readout joined to the phosphorylated initiator sequence',
   [part.top for part in reporter[:2]],[READOUT,INIT5])
 src=Source(sources_root()/'hypr-seq__10.1073+pnas.2010738117'/'pnas.2010738117_PMC7776864.xml.txt','Publishedmainwholehairpin/readout/customsequencingprimers')
 if have(c,src,label='Locallycachedpublishedmain'):
  t=''.join(src.path.read_text().replace('\u200b','').split());c('Whole source B1H1/readout/readprimers verified',all(x in t for x in (B1H1,READOUT,READ1,INDEX1,INDEX2)),True)
 c.report()
if __name__=='__main__':selftest()
