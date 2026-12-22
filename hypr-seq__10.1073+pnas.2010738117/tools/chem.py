"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene,Segment,revcomp,feature
from pcr import PrimerExtension
from protocol_graph import (DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,
                            SourceCoverage, SourceClaim, SourceDiscrepancy, AnnotationSlot)
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled'):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,condition=''):
 st=g.input(key+'_condition',condition or label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels,*,state=None,label=''):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=state) for i,lab in enumerate(labels)];g.react(key,label or key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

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
                'run SRR12646008. Its two stored fields average 41.84 and 11.77 bases. In a 2,000-spot '
                'sample the first field starts with 10 random bases followed by recurring probe sequence; '
                'the second is a random identifier of up to 12 bases, consistent with the bead barcode.'))
 for key, label, source, target in (
     ('protocol_v1', 'Cited protocols.io v1 reporter, emulsion PCR and read-structure procedure',
      PROTOCOL_V1, 'droplet_uv_pcr'),
     ('well_index_member', 'Soluble well-index primer family and representative member',
      INDEXING_SOURCE + '; ' + PROTOCOL_V1 + ' (EM PCR uses ad1.3–1.10)', 'indexing_primer'),
     ('acquisition_layout', 'Read and index acquisition lengths for the reporter library',
      'Published PNAS Sequencing p. 33410; SI Appendix Figure S2 p. 14; ' + PROTOCOL_V1
      + '; SRR12646008 SRA XML and bounded 2,000-spot read sample', 'library'),
     ('droplet_products', 'Occupied droplet PCR products',
      'Published PNAS Generation of emulsions p. 33410; ' + PROTOCOL_V1, 'droplet_uv_pcr_product'),
 ):
  g.add_source_item(SourceItem(key, label, source))
  g.cover_source_item(SourceCoverage(key, 'modelled', target))
 g.annotate(SourceDiscrepancy(
     'library', 'Published read and index cycle counts disagree',
     (SourceClaim('Published PNAS Materials and Methods, Sequencing, p. 33410',
                  'Read 1 35 cycles, Index 1 8 cycles and Index 2 12 cycles.'),
      SourceClaim('Published SI Appendix Figure S2, p. 14',
                  'Custom Read 1 35 bases (UMI plus probe), Index 1 the 12-base bead barcode, '
                  'Index 2 the eight-base well index; Read 2 optional.'),
      SourceClaim('Cited protocols.io HyPR Protocol v1, Illumina Read Structure',
                  'Read 1 42, Read 2 0, Index 1 14, Index 2 8.')),
     'Figure S2 windows: Read 1 35, Index 1 12 (bead barcode), Index 2 8 (well index).',
     'The printed bead oligo has 12 J positions and the Dataset S3 Ad1 indexes have 8 bases, '
     'as do the computational pipeline assignments. Deposit SRR12646008 stores a 42-base field '
     '(10 random bases, then recurring probe sequence) and a field of up to 12 random bases, '
     'consistent with the protocols.io run and a 12-base bead barcode in Index 1.',
     'The Methods index lengths look transposed. Exact cycle settings for each deposited run '
     'are not reported; bases after position 35 of the deposited Read 1 are not drawn.',
     slot=AnnotationSlot.INTRO))
 return g

from dataclasses import dataclass
from illumina import P5, P7
SOURCE=('Published PNAS 2020 article (local publisher PDF, read 2026-12-20): Design of HyPR-Seq Probes, '
        'Custom Barcoded Bead Design, HyPR-Seq Experimental Protocol and Sequencing, pp. 33409–33410. '
        'Published SI Appendix Figure S2 and Dataset S3 justify the bead and soluble-index copy reference.')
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
INDEXING_SOURCE = 'Published HyPR-seq Dataset S3, Table S3 - Indexing primers, Ad1.3'
PROTOCOL_V1 = ('Cited HyPR Protocol, protocols.io hypr-protocol-59rg956 = hypr-protocol-3byl42pq2vo5/v1, '
               'document integer ID 26641, PDF export last modified 6 Nov 2020, PCR and Illumina Read Structure sections')
INDEXING_EXAMPLE = Construct((
    Segment('P5', P5),
    Segment('Ad1.3 well index in the oligo orientation', 'TTCTGCCT',
            feature=feature('hypr_well_index', 'sample_index', 'whitelist',
                            whitelist='Published HyPR-seq Dataset S3 Ad1 family')),
    Segment('Source Read 1 handle', READ1),
), name='Published Ad1.3 indexing primer example')
SOURCE_OLIGO_EXCEPTIONS = {
    'b1h1_probe': 'Published PNAS Materials and Methods, Design of HyPR-Seq Probes, prints the whole B1H1 order; '
                  'matched verbatim in the local published PDF text (user_marshall-et-al-2020-...pdf.txt, line 1169) '
                  'on 2026-12-20. The guard DOI filter does not recognise that user-supplied filename.',
    'readout_probe': 'Published PNAS Materials and Methods, Design of HyPR-Seq Probes, prints the whole readout order; '
                     'matched verbatim in the local published PDF text on 2026-12-20. The guard DOI filter does not '
                     'recognise that user-supplied filename.',
    'beads': 'Published PNAS Materials and Methods, Custom Barcoded Bead Design, prints the whole order '
             'with twelve J positions, shown as variable DNA bases. The fixed flanks were matched in the '
             'local published PDF text (user_marshall-et-al-2020-...pdf.txt) on 2026-12-20.',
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
                               name="Published Ad1.3 indexing primer example")
    initial_copy = PrimerExtension(
        reporter, indexing_primer, len(PBS),
        "The printed Ad1.3 3′ arm matches the reported primer-binding site. "
        "Ad1.3 represents the Ad1.3–Ad1.10 emulsion family in the cited protocol; "
        "the member used for a given deposit is not reported.")
    bead = Construct(released.strands["released bead primer"].segs,
                     name="Photoreleased bead oligo")
    return PrimerExtension(
        initial_copy.product("Conditional first reporter copy"), bead, 20,
        "The last 20 bases of the source bead oligo pair to the copied readout. "
        "This example also retains the copied Ad1.3 well index. The member used "
        "for a given deposit and the occupied reporter population are not reported.")


def hybrid(g,key,x,name,state,label,product_state=None,condition=''):
 pr=g.input(key+'_probe',name,K.OLIGO,state=state);y=g.product(key+'_product','Source target/probe complexes plus unbound/free reagent and all biological companion classes',K.MOLECULAR,state=product_state)
 ports=((x,R.TEMPLATE),(pr,R.STRUCTURAL))
 if condition:
  ports+=((g.input(key+'_condition',condition,K.CONDITION),R.CONDITION),)
 g.react(key,label,S.HYBRIDIZATION,ports,(y,));return y

def protocol_graph():
 g=ProtocolGraph('HyPR-seq — source reporter ligation and droplet readout',authority=SOURCE,representation='published_instance')
 x=g.input('cells','Source dissociated cells containing chosen RNA targets; actual target probe panel/biologicalspecimen unassigned',K.BIOLOGICAL,primary=True)
 x=op(g,'fix',x,'Crosslink cells with formaldehyde',reagent='4% formaldehyde in PBS with 0.1% Tween-20 at 1 million cells/ml; 1 h at room temperature, rocking (5 million cell example)')
 x=cleanup(g,'pbstrinse',x,'Wash the fixed cells','Two 5 ml PBS 0.2% Tween-20 washes; 850 g, 5 min, room temperature')
 x=op(g,'ethanol',x,'Permeabilize the fixed cells with ethanol',reagent='5 ml ice-cold 70% ethanol; 4 °C, 10 min')
 x=cleanup(g,'post_ethanol',x,'Wash the permeabilized cells','Two 5 ml PBST washes, then transfer to 2 ml round-bottom tubes')
 x=op(g,'prehybridize',x,'Equilibrate cells in hybridization buffer',reagent='500 µl 5× SSC, 30% formamide, 0.1% Tween-20; 37 °C, 5 min')
 x=hybrid(g,'initiators',x,'Target-specific initiator probe pairs (5′-phosphorylated UMI probe and 3′ initiator probe); panel sequences in Dataset S1, not drawn',unknown('Target-specific two-probe panel'), 'Hybridize initiator probe pairs to the cellular RNA',condition='20 nM each probe in 500 µl hybridization buffer; 37 °C overnight')
 x=cleanup(g,'probe_washes',x,'Wash away unbound probes','Four 500 µl hybridization-buffer washes, 10 min at 37 °C; 500 µl 5× SSCT, 5 min at room temperature')
 x=hybrid(g,'b1h1',x,'Molecular Instruments B1H1 hairpin, snap-cooled separately',oligo_scene('B1H1',B1H1),'Open B1H1 on the adjacent initiators',condition='200 µl, 75 nM snap-cooled B1H1 (95 °C 90 s, 30 min room temperature); 37 °C, 1 h')
 x=cleanup(g,'b1h1_wash',x,'Wash away unbound B1H1','Two 200 µl 5× SSCT washes')
 geometry=reporter_ligation_geometry()
 x=hybrid(g,'readout',x,'Readout oligo adapted from B1H2, snap-cooled separately',
          oligo_scene('readout',READOUT),'INFERRED — position the readout at the B1H1 nick',
          product_state=geometry.scenes[0],condition='200 µl, 75 nM snap-cooled readout (95 °C 90 s, 30 min room temperature); 37 °C, 1 h')
 x=cleanup(g,'readout_wash',x,'Wash away unbound readout oligo','Three 500 µl 5× SSCT washes; 200 µl 1× T4 ligase buffer equilibration')
 ligase=g.input('reporter_ligase','T4 DNA ligase',K.CATALYST)
 ligation_condition=g.input('reporter_ligation_condition','T4 ligase 1:100 in 200 µl 1× ligase buffer; 1 h at room temperature',K.CONDITION)
 reporter=g.product('ligate_reporter_product','Covalently ligated single-stranded DNA reporter',K.MOLECULAR,state=ligated_reporter())
 g.react('ligate_reporter','Ligate the readout 3′ end to the phosphorylated 5′ initiator',S.NICK_SEALING,
         ((x,R.TEMPLATE),(ligase,R.CATALYST),(ligation_condition,R.CONDITION)),(reporter,),geometry=geometry)
 x=reporter
 x=cleanup(g,'ligated_cell_wash',x,'Wash and filter the reporter-bearing cells','Three 500 µl PBST washes; 20 µm filtration')
 x=assay(g, 'count_cells', x, 'Sample the ligated cells for counting and suspension QC',
         source='Published HyPR-seq, Experimental Protocol, p. 33410, before Generation of emulsions.')
 used,rest=split(g,'cell_allocation',x,('2,000 reporter-bearing cells for one 25 µl emulsion PCR premix','Unused reporter-bearing cells; fate not reported'),state=x.state,label='Take an aliquot of the reporter-bearing cells');g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No implicit whole-cell-stock consumption.'))
 beads=g.input('beads','Photocleavable bead primers (20,000 custom beads per 25 µl premix)',K.OLIGO,state=bead_stock())
 emulsion_source = 'Published HyPR-seq, Generation of emulsions, p. 33410'
 idx = g.input('indexing_primer', 'Soluble well-indexing primer family; published Ad1.3 member shown',
               K.OLIGO, state=INDEXING_EXAMPLE, source=INDEXING_SOURCE)
 g.declare_reviewed_scope((idx.id,), INDEXING_SOURCE + '; representative order and role reviewed')
 mix=g.input('evagreen','12.5 µl 2× EvaGreen Supermix with water to 25 µl',K.CONDITION);premix=g.product('pcr_premix','Cells, bead primers, indexing primer and PCR mix before emulsification',K.MOLECULAR,state=used.state);g.react('premix' ,'Combine cells, bead primers, indexing primer and PCR mix',S.GENERIC,((used,R.TEMPLATE),(beads,R.STRUCTURAL),(idx,R.STRUCTURAL),(mix,R.CONDITION)),(premix,),changes_molecule=False)
 used,rest=split(g,'cartridge_load',premix,('20 µl of the premix loaded into the droplet cartridge','Remaining 5 µl premix; fate not reported'),state=premix.state,label='Load part of the premix into the droplet cartridge');g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Loaded aliquot, not entire25ul source reaction.'))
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
                      label="Co-loaded soluble indexing primer; published Ad1.3 example")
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
 from dataclasses import replace as _replace
 clean_names = {'source P7': 'P7', '12position bead identifier': 'bead barcode',
                'source bead primer tail': 'bead primer arm', 'readout': 'readout',
                '5′ initiator': '5′ initiator', '5′ spacer': 'spacer',
                'target-specific probe arm': 'target-specific probe arm',
                '10-nt event UMI': 'reporter UMI', 'Source Read 1 handle': 'Read 1 primer site',
                'Ad1.3 well index in the oligo orientation': 'well index', 'P5': 'P5'}
 def tidy(name):
  core = name.replace('5′ / ', '').rstrip("'")
  return clean_names.get(core, core)
 selected_library = Scene.duplex([_replace(part, name=tidy(part.name)) for part in copied.segments],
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
 x=cleanup(g,'break_emulsions',pool,'Break the emulsion and recover the aqueous amplicons','40 µl 97% perfluorooctanol, vortex 5 s, 1000 g 1 min; keep the top aqueous layer')
 x=cleanup(g,'spri',x,'Purify the amplicons on SPRI beads','1.8× SPRI')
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
      'initiators_condition', 'b1h1_condition', 'readout_condition', 'reporter_ligation_condition',
      'ligated_cell_wash', 'ligated_cell_wash_condition'),
     'Published HyPR-seq, Design of probes and Experimental Protocol, pp. 33409–33410.')
 g.declare_reviewed_scope(
     ('cell_allocation', 'beads', 'evagreen', 'premix', 'cartridge_load', 'droplet_pcr_program',
      'droplet_uv_pcr', 'break_emulsions', 'break_emulsions_condition', 'spri', 'spri_condition'),
     'Published HyPR-seq, Custom Barcoded Bead Design and Generation of emulsions, pp. 33409–33410.')
 return finish(g,x,'The study sequenced on MiSeq or NextSeq 550 with custom Read 1 and Index 1 primers, and a '
               'custom Index 2 primer on NextSeq. The windows shown follow SI Figure S2; see the cycle-count '
               'discrepancy above. Each reporter UMI labels one hybridization and ligation event, and several '
               'probes can bind one RNA. Bead barcodes from one droplet are merged computationally.')

PAGE_FILE = 'hypr-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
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
         'The inferred copy keeps the reporter UMI, the bead barcode and a representative '
         'Ad1.3 well index from Dataset S3.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    title = 'HyPR-seq native transcript reporter readout'
    readout = SequencingReadout(
        'library',
        caption='INFERRED — Figure S2-compatible final reporter copy with the representative Ad1.3 well index',
        note='Figure S2 draws this readout for a NextSeq 500 reference and labels Read 2 optional; '
             'no Read 2 is assigned here.')
    return "\n".join((
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>HyPR-seq counts DNA reporters that bind selected cellular RNAs in fixed cells. '
        'The UMI marks a probe hybridization and ligation event. '
        '<a href="https://doi.org/10.1073/pnas.2010738117">Marshall et al. (2020)</a>. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the DNA probe complex to the bead-indexed reporter</h2>',
        workflow_panel(retained),
        '<details><summary>Fixation, probe hybridization and scaffold assembly in cells</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'readout_wash_kept')), '</details>',
        '<details><summary>Reporter processing, emulsion PCR and quality checks</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'library', stop_steps={'readout_wash'})), '</details>',
        '<details><summary>Conditional copied-reporter contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        readout.render(graph),
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '</main>',
    ))

def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();p=SelectedProbePair('ACGT'*13);five,three=p.probes();c('Caller-selected reference defaults inferred',p.inferred,True);c('Selected 5prime probe uses downstream target25',five.strands['selected 5prime initiator'].segs[2].top,revcomp(p.target_reference[27:]));c('Cell and PCR stock remainders retained',all(k in g.terminals for k in ('cell_allocation_1','cartridge_load_1')),True);c('Gel is separate QC, not invented preparative selection','gel_qc_1' in g.terminals,True);c('Reviewed source items are accounted for',g.publication_problems(),[])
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
   (('Read 1', 'N' * 35), ('Index 1 (i7)', 'N' * 12), ('Index 2 (i5)', 'AGGCAGAA')))
 table = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'pnas.2010738117.sd03.xlsx.txt',
                'Published Dataset S3, Table S3 - Indexing primers')
 if have(c, table, label='Dataset S3 representative indexing primer'):
  expected = next(row for row in table.path.read_text().splitlines() if row.startswith('Ad1.3\t'))
  _, index, order = expected.split('\t')
  c('Ad1.3 exact order and its linked index match Dataset S3',
    (INDEXING_EXAMPLE.top(), revcomp(INDEXING_EXAMPLE.segments[1].top)),
    (''.join(order.split()), index))
 src=Source(sources_root()/'hypr-seq__10.1073+pnas.2010738117'/'pnas.2010738117_PMC7776864.xml.txt','Publishedmainwholehairpin/readout/customsequencingprimers')
 if have(c,src,label='Locallycachedpublishedmain'):
  t=''.join(src.path.read_text().replace('\u200b','').split());c('Whole source B1H1/readout/readprimers verified',all(x in t for x in (B1H1,READOUT,READ1,INDEX1,INDEX2)),True)
 c.report()
if __name__=='__main__':selftest()
