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
 lib=g.product('library','Source recovered sequencing preparation; complete molecular state unassembled',K.LIBRARY,state=x.state);g.react('library_identity','Source recovered sequencing library',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
 g.declare_reviewed_scope(('library_identity', lib.id), 'Published HyPR-seq, Sequencing, p. 33410.')
 from seqprimers import custom

 figure_source = 'Published HyPR-seq SI Appendix, Figure S2, p. 14'
 primers = tuple(custom(role, 'Custom ' + role, sequence, figure_source)
                 for role, sequence in (('Read 1', READ1), ('Index 1 (i7)', INDEX1),
                                        ('Index 2 (i5)', INDEX2)))
 g.sequence(lib, SequencingPlan(
     library=Construct(x.state.strands['top'].segs, name='Figure S2-compatible reporter reference'),
     primers=primers,
     acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)'),
     read_lengths={'Read 1': 35, 'Index 1 (i7)': 12, 'Index 2 (i5)': 8},
     read_uses={'Read 1': 'extract', 'Index 1 (i7)': 'extract', 'Index 2 (i5)': 'demultiplex'},
     limitation=limitation + ' GSM4783936 links the high-expression K562 example to NextSeq 550 '
                'run SRR12646008. Two variable stored fields average 41.84 and 11.77 bases. '
                'The archive does not assign their read roles.'))
 g.add_source_item(SourceItem(
     'pending', 'Native droplet products, sample index assignment and platform acquisition',
     'Published Dataset S3 identifies the Ad1 primer family and supports one conditional reporter copy. '
     'Published Figure S2 establishes the schematic readout. The cited protocols.io v1 body, '
     'the exact occupied products, selected index member and native instrument layout stay open.'))
 return g

from dataclasses import dataclass
from illumina import P5, P7
SOURCE='Published PNAS2020 article primaryHTML Design of probes250–283/ExperimentalProtocol285–304/Computational310–320. Local generic/Cloud acquisition unavailable; primarybrowseroriginal read. Published SI Appendix Figure S2 and Dataset S3 justify the bead and soluble-index copy reference.'
INIT5='GGAGGGCAGCAAACGG'
INIT3='GAAGAGTCTTCCTTTACG'
PBS='CTCGACCGTTAGCAAAGCTC'
B1H1='CGTAAAGGAAGACTCTTCCCGTTTGCTGCCCTCCTCGCATTCTTTCTTGAGGAGGGCAGCAAACGGGAAGAG'
READOUT='CTTACGGATGTTGCACCAGCAAGAAAGAATGCGA'
BEAD_SUFFIX='GTTGGCACCAGGCTTACGGATGTTGCACCAGC'
READ1='GACACATGGGCGGAGCTTTGCTAACGGTCGAG'
INDEX1='GCTGGTGCAACATCCGTAAGCCTGGTGCCAAC'
INDEX2='CTCGACCGTTAGCAAAGCTCCGCCCATGTGTC'
INDEXING_NOTICE = ('The sequencing paragraph prints Index 1 = 8 and Index 2 = 12. The bead '
                   'primer contains 12 variable bases, and Dataset S3 gives an 8-base Ad1 well '
                   'index. The computational pipeline assigns the bead to Index 1 and well to '
                   'Index 2. Figure S2 agrees with the pipeline and primer structures. '
                   'The deposited instrument mask remains open.')
INDEXING_SOURCE = 'Published HyPR-seq Dataset S3, Table S3 - Indexing primers, Ad1.1'
INDEXING_EXAMPLE = Construct((
    Segment('P5', P5),
    Segment('Ad1.1 well index in the oligo orientation', 'TCGCCTTA',
            feature=feature('hypr_well_index', 'sample_index', 'whitelist',
                            whitelist='Published HyPR-seq Dataset S3 Ad1 family')),
    Segment('Source Read 1 handle', READ1),
), name='Published Ad1.1 indexing primer example')
SOURCE_OLIGO_EXCEPTIONS = {
    'b1h1_probe': 'Published PNAS Materials and Methods, Design of HyPR-Seq Probes, prints the whole '
                  'B1H1 order. The original was read on the publisher site and the binary is unavailable locally.',
    'readout_probe': 'Published PNAS Materials and Methods, Design of HyPR-Seq Probes, prints the whole '
                     'readout order. The original was read on the publisher site and the binary is unavailable locally.',
    'beads': 'Published PNAS Materials and Methods, Custom Barcoded Bead Design, prints the whole order '
             'with twelve J positions, shown as variable DNA bases. The original was read on the publisher site '
             'and the binary is unavailable locally.',
}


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

def bead_primer_reference(released):
    """Check the printed bead primer on a conditional first reporter copy."""
    reporter = Construct(released.strands["reporter"].segs,
                         name="Representative ligated reporter")
    indexing_primer = Construct(released.strands["soluble indexing primer"].segs,
                               name="Published Ad1.1 indexing primer example")
    initial_copy = PrimerExtension(
        reporter, indexing_primer, len(PBS),
        "The printed Ad1.1 3′ arm matches the reported primer-binding site. "
        "Ad1.1 is an example of the disclosed family; the actual selected member is unassigned.")
    bead = Construct(released.strands["released bead primer"].segs,
                     name="Photoreleased bead oligo")
    return PrimerExtension(
        initial_copy.product("Conditional first reporter copy"), bead, 20,
        "The last 20 bases of the source bead oligo pair to the copied readout. "
        "This example also retains the copied Ad1.1 well index. The selected "
        "index member and actual occupied reporter population remain open.")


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
 used,rest=split(g,'cell_allocation',x,('Source2000cells for25ul emulsionPCR premix','Unused source ligated-cell stock; amount/fate unassigned'),state=x.state);g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No implicit whole-cell-stock consumption.'))
 beads=g.input('beads','Source20000custom68mer photocleavable primer beads per25ul premix',K.OLIGO,state=bead_stock())
 emulsion_source = 'Published HyPR-seq, Generation of emulsions, p. 33410'
 idx = g.input('indexing_primer', 'Soluble indexing primer family; published Ad1.1 member shown',
               K.OLIGO, state=INDEXING_EXAMPLE, source=INDEXING_SOURCE)
 g.declare_reviewed_scope((idx.id,), INDEXING_SOURCE + '; representative order and role reviewed')
 mix=g.input('evagreen','Source12.5ul2xEvaGreenSupermix plus buffers/water to25ul premix; catalyst and droplets oil components not fully assembled',K.CONDITION);premix=g.product('pcr_premix','Source25ul cells+beads+indexingprimer+PCRreagents physical mixture',K.MOLECULAR,state=used.state);g.react('premix' ,'Source co-loaded cell/bead/PCR mixture before emulsification',S.GENERIC,((used,R.TEMPLATE),(beads,R.STRUCTURAL),(idx,R.STRUCTURAL),(mix,R.CONDITION)),(premix,),changes_molecule=False)
 used,rest=split(g,'cartridge_load',premix,('Source20ul25ul premix loaded to cartridge','Source untransferred5ul premix; subsequentfate unassigned'),state=premix.state);g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Loaded aliquot, not entire25ul source reaction.'))
 oil = g.input('droplet_oil', 'QX200 droplet generation oil', K.MOLECULAR, source=emulsion_source)
 droplets = g.product('generated_droplets', 'Emulsion containing the co-loaded reporters and bead primers',
                      K.MOLECULAR,state=used.state)
 g.react('generate_droplets', 'Emulsify the loaded reporter PCR premix',
         S.GENERIC, ((used,R.TEMPLATE),(oil,R.STRUCTURAL)), (droplets,),
         changes_molecule=False, source=emulsion_source)
 uv = g.input('bead_primer_uv', 'Source 365 nm light exposure', K.CONDITION,
              source=emulsion_source)
 released_view = Scene()
 released_view.strand("reporter", droplets.state.strands["reporter"].segs,
                      label="Ligated DNA reporter")
 released_view.strand("released bead primer", beads.state.strands["source custom68mer bead oligo"].segs,
                      label="Reporter PCR primer after photocleavage; occupancy unresolved")
 released_view.strand("soluble indexing primer", idx.state.segments,
                      label="Co-loaded soluble indexing primer; published Ad1.1 example")
 released = g.product('primer_released_droplets', 'Emulsion after photocleavable primer release',
                      K.MOLECULAR,state=released_view)
 g.react('release_bead_primers', 'Photocleave the bead-bound primers in the existing emulsion',
         S.CHEMICAL_CONVERSION, ((droplets,R.TEMPLATE),(uv,R.CONDITION)), (released,),
         source=emulsion_source)
 g.declare_reviewed_scope((oil.id, 'generate_droplets', uv.id, 'release_bead_primers'), emulsion_source)
 pcr_plate = g.input('droplet_pcr_plate', 'Sealed 96-well plate for emulsion PCR',
                     K.CONDITION, source=emulsion_source)
 transferred = g.product('transferred_droplets', 'Emulsion transferred to the sealed PCR plate',
                         K.MOLECULAR, state=released.state)
 untransferred = g.product('untransferred_emulsion', 'Possible emulsion that remains in the cartridge',
                           K.MOLECULAR)
 g.react('transfer_droplets', 'Transfer the released emulsion to the PCR plate and seal it',
         S.SPLIT, ((released,R.TEMPLATE),(pcr_plate,R.CONDITION)), (transferred, untransferred),
         changes_molecule=False, source=emulsion_source)
 g.mark_terminal(Terminal(untransferred.id, Disposition.UNRESOLVED,
                          'The source does not assign remaining cartridge emulsion.'))
 g.declare_reviewed_scope((pcr_plate.id, 'transfer_droplets'), emulsion_source)
 pcr_program = g.input('droplet_pcr_program', 'Source 30-cycle droplet PCR thermal program',
                       K.CONDITION, source=emulsion_source)
 reference = bead_primer_reference(released.state)
 copied = reference.product()
 selected_library = Scene.duplex(copied.segments,
                                 label='INFERRED — bead-indexed reporter interval')
 x = g.product('droplet_uv_pcr_product', 'Amplified reporters in emulsion', K.MOLECULAR,
               state=selected_library, inferred=True)
 g.react('droplet_uv_pcr', 'Amplify the reporter DNA in the transferred emulsion',
         S.MAGIC, ((transferred,R.TEMPLATE),(pcr_program,R.CONDITION)), (x,),
         reason='The primers and catalyst were loaded into the emulsion earlier. '
                'Native reporter/primer occupancy and exact PCR products remain open.',
         source=emulsion_source)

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
 g.declare_reviewed_scope(
     ('cells', 'fix', 'fix_stock', 'pbstrinse', 'pbstrinse_condition', 'ethanol', 'ethanol_stock',
      'post_ethanol', 'post_ethanol_condition', 'prehybridize', 'prehybridize_stock'),
     'Published HyPR-seq, Experimental Protocol, fixation and permeabilization, p. 33410.')
 g.declare_reviewed_scope(
     ('initiators', 'initiators_probe', 'probe_washes', 'probe_washes_condition', 'b1h1',
      'b1h1_probe', 'b1h1_wash', 'b1h1_wash_condition', 'readout', 'readout_probe',
      'readout_wash', 'readout_wash_condition', 'reporter_ligase', 'ligate_reporter',
      'ligated_cell_wash', 'ligated_cell_wash_condition'),
     'Published HyPR-seq, Design of probes and Experimental Protocol, pp. 33409–33410.')
 g.declare_reviewed_scope(
     ('cell_allocation', 'beads', 'evagreen', 'premix', 'cartridge_load', 'droplet_pcr_program',
      'droplet_uv_pcr', 'break_emulsions', 'break_emulsions_condition', 'spri', 'spri_condition'),
     'Published HyPR-seq, Custom Barcoded Bead Design and Generation of emulsions, pp. 33409–33410.')
 return finish(g,x,'SourceMiSeq6pMorNextSeq5501.8pM;Read1=35bp customREAD1,customINDEX1,both;NextSeq also customINDEX2. '+INDEXING_NOTICE+' ReporterUMIs label hybridization/ligation events; many probes can bind sameRNA, not oneUMI-per-nativeRNA guarantee. Bead merging is computational, not chemical barcode fusion. UnselectedactualRNAvariant/modification is not directly sequenced.')

PAGE_FILE = 'hypr-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import diagram, read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    retained = Workflow(MolecularState(
        'Reporter ends held at a ligatable nick on the DNA scaffold',
        tuple(graph.materials['readout_wash_kept'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('ligate_reporter_product', 'Join the readout oligo to the UMI-bearing initiator',
         'The DNA reporter gains a second amplification handle. The probe identity and UMI '
         'are already on the initiator.'),
        ('primer_released_droplets', 'Release the bead primer into the reporter compartment',
         'The released oligo supplies a 12-base bead barcode. It remains separate from the '
         'reporter until copying.'),
        ('library', 'Copy the reporter and retain the bead barcode',
         'The inferred copy keeps the reporter UMI, the bead barcode and an example well index from Dataset S3. '
         'The selected well-index member and instrument cycles remain open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return "\n".join((
        head('HyPR-seq native transcript reporter readout'), '<main class="wrap"><h1>HyPR-seq native transcript reporter readout</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<p>HyPR-seq counts DNA reporters that bind selected cellular RNAs. The UMI '
        'marks a probe hybridization and ligation event.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(role, plan.read_lengths[role], content, handling)
            for role, content, handling in (
                ('Read 1', 'Probe identity and ten-base reporter UMI', 'extract'),
                ('Index 1 (i7)', 'Bead barcode used to group reads by cell compartment', 'extract'),
                ('Index 2 (i5)', 'Well barcode used to demultiplex samples', 'demultiplex'),
            )
        ), 'Published Figure S2 shows this readout for a NextSeq 500 reference. The figure '
           'labels Read 2 optional. Its use in the selected deposit is unassigned.'),
        '<p>The sequencing paragraph lists Index 1 at 8 bases and Index 2 at 12. '
        'The printed bead oligo has 12 variable bases and Dataset S3 lists 8-base Ad1 well indexes. '
        'Figure S2 and the computational pipeline assign the 12-base bead barcode to Index 1 and the '
        '8-base well index to Index 2. '
        'The matched K562 NextSeq 550 run stores two variable fields averaging 41.84 and 11.77 bases. '
        'The archive does not resolve the index assignments.</p>',
        diagram(plan.library, plan.primers,
                caption='INFERRED — Figure S2-compatible final reporter copy with the representative Ad1.1 well index'),
        '<h2>From the DNA probe complex to the bead-indexed reporter</h2>',
        workflow_panel(retained),
        '<details><summary>Reporter processing and quality checks</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'library', stop_steps={'readout_wash'})), '</details>',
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
         ('generate_droplets', 'release_bead_primers', 'transfer_droplets', 'droplet_uv_pcr')),
   (('cartridge_load_0', 'droplet_oil'), ('generated_droplets', 'bead_primer_uv'),
    ('primer_released_droplets', 'droplet_pcr_plate'), ('transferred_droplets', 'droplet_pcr_program')))
 geometry=g.steps['ligate_reporter'].geometry
 c('B1H1 primer-binding register at the two ligating ends',
   [part.top for part in geometry.scenes[0].strands['B1H1'].segs[:3]],
   [revcomp(INIT3),revcomp(INIT5),revcomp(READOUT[-15:])])
 c('Ligase substrate retains the annealed nick through the wash',
   g.materials['readout_wash_kept'].state is geometry.scenes[0],True)
 reporter=g.materials['ligate_reporter_product'].state.strands['reporter'].segs
 c('Reporter starts with readout joined to the phosphorylated initiator sequence',
   [part.top for part in reporter[:2]],[READOUT,INIT5])
 selected=g.materials['library'].state.strands['top'].segs
 c('The selected copy retains distinct bead, reporter and well identifiers',
   tuple(part.feature.id for part in selected if part.feature),
   ('hypr_bead_barcode', 'hypr_umi', 'hypr_well_index'))
 from seqprimers import locate
 plan = g.sequencing['library']
 c('The Figure S2 primer positions identify the reporter, bead and representative well windows',
   tuple((role, locate(plan.library, primer, plan.read_lengths[role]).reads.upper())
         for role, primer in zip(plan.acquired_roles, plan.primers, strict=True)),
   (('Read 1', 'N' * 35), ('Index 1 (i7)', 'N' * 12), ('Index 2 (i5)', 'TAAGGCGA')))
 table = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'pnas.2010738117.sd03.xlsx.txt',
                'Published Dataset S3, Table S3 - Indexing primers')
 if have(c, table, label='Dataset S3 representative indexing primer'):
  expected = next(row for row in table.path.read_text().splitlines() if row.startswith('Ad1.1\t'))
  _, index, order = expected.split('\t')
  c('Ad1.1 exact order and its linked index match Dataset S3',
    (INDEXING_EXAMPLE.top(), revcomp(INDEXING_EXAMPLE.segments[1].top)),
    (''.join(order.split()), index))
 src=Source(sources_root()/'hypr-seq__10.1073+pnas.2010738117'/'pnas.2010738117_PMC7776864.xml.txt','Publishedmainwholehairpin/readout/customsequencingprimers')
 if have(c,src,label='Locallycachedpublishedmain'):
  t=''.join(src.path.read_text().replace('\u200b','').split());c('Whole source B1H1/readout/readprimers verified',all(x in t for x in (B1H1,READOUT,READ1,INDEX1,INDEX2)),True)
 c.report()
if __name__=='__main__':selftest()
