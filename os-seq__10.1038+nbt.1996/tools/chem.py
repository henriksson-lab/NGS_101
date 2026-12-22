"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, MolecularState, Workflow, revcomp, feature, complement_segments
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from pcr import PCRGeometry,PCRPrimer
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g,key,x,label):
 retained = g.product(key+'_0', 'Retained library stock after quantification allocation',
                      K.MOLECULAR, state=x.state)
 aliquot = g.product(key+'_1', label, K.QC, state=x.state)
 g.react(key, 'Allocate a separate library aliquot for quantification', S.SPLIT,
         ((x, R.TEMPLATE),), (retained, aliquot), changes_molecule=False)
 g.mark_terminal(Terminal(aliquot.id, Disposition.QC, 'Analytical material outside the loaded library.'))
 return retained

def library_pcr(g, template, adapter):
 primer = g.input(
    'library_pcr_primer', 'Source Ad_top_FC_capture_A_tail PCR primer', K.OLIGO,
    state=oligo_scene('Ad_top', adapter.top, mod3='PS bond before terminal T'),
 )
 catalyst = g.input('library_pcr_enzyme', 'Phusion Hot Start', K.CATALYST)
 dntps = g.input('library_pcr_dntps', 'Four PCR dNTPs, 200 µM each', K.MOLECULAR)
 buffer = g.input('library_pcr_buffer', 'Phusion HF buffer', K.CONDITION)
 product = g.product(
    'library_pcr_product', 'Amplified duplexes with reaction companions remaining',
    K.MOLECULAR, state=template.state,
 )
 geometry = PCRGeometry.symmetric(
    template.state, PCRPrimer('Ad_top_FC_capture_A_tail', adapter.top, len(adapter.top)),
    statement='Published Supplementary Methods p. 4 shows the same primer binding inward at both ends.',
 )
 program = g.input('library_pcr_program',
                   '1 µM primer; 98 °C 30 s, then 20–22 cycles of 98 °C 10 s, 65 °C 30 s, 72 °C 30 s; 72 °C 7 min',
                   K.CONDITION)
 g.react(
    'library_pcr', 'Amplify the library with the single Ad_top primer', S.PCR,
    ((template, R.TEMPLATE), (primer, R.STRUCTURAL), (catalyst, R.CATALYST),
     (dntps, R.NUCLEOTIDES), (buffer, R.CONDITION), (program, R.CONDITION)),
    (product,), geometry=geometry,
 )
 return product

def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

def finish(g,x,limitation):
 source = 'Published Online Methods, Flow cell processing and sequencing (PMC4336783 lines 96–98)'
 ga2x = g.input('ga2x_acquisition', 'Illumina Genome Analyzer IIx', K.CONDITION, source=source)
 lib = g.product('library', 'Selected OS-Seq-366 flow-cell library for acquisition',
                 K.LIBRARY, state=x.state, source=source)
 g.react('library_identity', 'Present the retained flow-cell library for paired acquisition',
         S.GENERIC, ((x,R.TEMPLATE),(ga2x,R.CONDITION)), (lib,),
         changes_molecule=False, source=source)
 g.declare_reviewed_scope((ga2x.id, 'library_identity', lib.id), source)
 library = x.state if isinstance(x.state, Construct) else None
 g.sequence(lib, SequencingPlan(
     library=library, primers=sequencing_primers(),
     acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 40, 'Read 2': 40},
     deposited_reads=(DepositedReadLayout('SRR331904', (('Read 1', 40),),
                                          'https://www.ncbi.nlm.nih.gov/sra/SRX092160'),),
     read_uses={'Read 1': 'include', 'Read 2': 'extract'},
     limitation=limitation))
 g.add_source_item(SourceItem('pending', 'Full source-specific substrate, adapters, ends and read geometry',
                              'Reviewed 2026-12-20. The user-supplied Nature Biotechnology version of record '
                              '(user_os_seq_nbt.1996.pdf) Online Methods are sentence-for-sentence identical to the '
                              'accepted manuscript PMC4336783 Methods used by the model; the supplied MOESM13–16 '
                              'are byte-identical to the supplements already read. The published MOESM16 '
                              'cluster-station programs match the modelled probe hybridization, 65 °C 20 h capture '
                              'and V4 extension; GAIIx V4 cluster chemistry is standard vendor chemistry. Adapter, '
                              'PCR primer and both sequencing primers are printed in the published Supplementary '
                              'Methods.'))
 g.cover_source_item(SourceCoverage('pending', 'modelled', 'library'))
 return g

from dataclasses import dataclass
from illumina import P5, P5_RC, P7, TRUSEQ_READ1
COMMON='CGAGATCT'+TRUSEQ_READ1
READ1=TRUSEQ_READ1
READ2='CGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT'
def sequencing_primers():
    import seqprimers as sp
    return (sp.custom('Read 1', 'Published sequencing primer 1', READ1, SOURCE),
            sp.custom('Read 2', 'Published sequencing primer 2', READ2, SOURCE))
SOURCE=('Myllykangas et al. 2011, Nat Biotechnol 29:1024–1027: published Online Methods (identical to '
        'accepted manuscript PMC4336783 Methods 68–98); published Supplementary Methods MOESM13 primer '
        'table p. 2 and molecular events pp. 3–5 control the exact oligos')
# Supplementary Table 4, CDKN2A_1 row, target-specific 40 nt.
TARGET = 'GAGGCTCTGAGAAACCTCGGGAAACTTAGATCATCAGTCA'
TARGET_SITE = Segment('CDKN2A_1 target on a selected template strand', TARGET, inferred=True)
PROBE_SITE = Segment('CDKN2A_1 surface-derived probe', revcomp(TARGET), inferred=True)
D_ARM = Segment('Flow-cell D arm', P7)
R2_TRACT = Segment('Read 2 primer tract', READ2)
def surface_readout_reference(genomic_copy):
    return Construct([
        D_ARM, R2_TRACT, PROBE_SITE, genomic_copy,
        Segment('Read 1 primer tract on the opposite strand', revcomp(READ1)),
        Segment('remainder of the C flow-cell arm', P5_RC[4:]),
    ], name='OS-Seq-366 clustered DNA reference')


@dataclass(frozen=True)
class SourceAdapter:
 index:str|None=None
 def __post_init__(self):
  if self.index is not None and self.index not in {'TGCTAA','AGGTCA','AACCTG'}:raise ValueError('Only source-knownselected6baseindexes;no syntheticdefault')
 @property
 def duplex_top(self):return COMMON+self.index if self.index else COMMON[:-1]
 @property
 def top(self):return self.duplex_top+'T'
 @property
 def bottom(self):return revcomp(self.duplex_top)
 @property
 def ps_after(self):return len(self.top)-2
 def scene(self):
  sc=Scene()
  if self.index:
   index_feature=feature('os_seq_'+self.index.lower(),'sample_index','fixed')
   top=[Segment('pairedtop',COMMON),Segment('source sample index',self.index,feature=index_feature),Segment('source3T','T')]
   bottom=[Segment('sample index complement',revcomp(self.index),feature=index_feature),Segment('pairedbottom',revcomp(COMMON))]
  else:top=[Segment('pairedtop',self.duplex_top),Segment('source3T','T')];bottom=[Segment('pairedbottom',self.bottom)]
  sc.strand('top',top,mod3='PS bond before terminal T')
  sc.anneal('bottom',bottom,to='top',pair=('pairedbottom','pairedtop'),mod5='P');sc.overhang('top','source3T',polarity='3-prime',text='Source 3primeT cohesive end');return sc

def bridge_template_contact(surface_copy):
 parts = surface_copy.strands['surface copy'].segs
 last = parts[-1].top
 footprint = Segment('12-base captured DNA contact', last[-12:])
 contact = Scene()
 contact.strand('captured DNA', (*parts[:-1], Segment('upstream adapter', last[:-12]), footprint),
                mod5='surface')
 contact.anneal('immobilized C primer',
                (Segment('C primer 5′ region', P5[:-12]), Segment('C primer 3′ contact', P5[-12:])),
                to='captured DNA', pair=('C primer 3′ contact', footprint.name),
                unpaired=('C primer 5′ region',), mod5='surface')
 return contact


def protocol_graph():
 g=ProtocolGraph('OS-Seq — unindexed OS-Seq-366 column-probe capture',authority=SOURCE,representation='published_instance')
 x=g.input('genomic','Selected unindexed NA18507 genomic DNA library',K.MOLECULAR,primary=True)
 x=op(g,'fragment',x,'Shear genomic DNA to fragments of about 500 bp',S.FRAGMENTATION,
       'Covaris E210R shearing: duty cycle 5%, intensity 3, 200 cycles per burst, 80 s')
 insert = Construct((Segment('Unknown genomic interval 5′ of target', 'X' * 12, placeholder=True),
                     TARGET_SITE,
                     Segment('Unknown genomic interval 3′ of target', 'X' * 12, placeholder=True)))
 repaired = blunt_duplex_scene(insert, label='Selected end-repaired DNA',
                               five_prime_phosphates=(True, True))
 x=op(g,'end_repair',x,'Repair the fragment ends',S.END_REPAIR,
       'Klenow fragment, T4 DNA polymerase and T4 PNK with dNTPs in T4 ligase buffer with ATP (50 µL, 25 °C, 45 min)',state=repaired)
 tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=True),
                          label='Selected ligation-ready genomic duplex')
 x=op(g,'tail',x,'Add a 3′ dA to each strand',S.TAILING,
       'Taq DNA polymerase, 3.2 U, with 100 µM dATP in Taq buffer with 1.5 mM MgCl2 (80 µL, 72 °C, 15 min)',state=tailed)
 x=cleanup(g,'prelig_cleanup',x,'Purify the tailed DNA before ligation (Fermentas PCR purification kit)')
 inv=SourceAdapter()
 library = Construct([
    Segment('left adapter arm', inv.top),
    *insert,
    Segment('right adapter arm', revcomp(inv.top)),
 ], name='Supplementary Methods unindexed adapter-ended duplex')
 ad=g.input('adapter','Unindexed adapter duplex: phosphorothioate-protected 3′ T on top, 5′ phosphate on bottom',K.ADAPTER,state=inv.scene(),chemical_state=inv);e=g.input('ligase','T4 DNA ligase, 2,000 U, in T4 DNA ligase buffer (25 °C, 1 h); adapter stock pre-annealed 85→20 °C then 4 °C',K.CATALYST);y=g.product('ligated','Source adapter-ended DNA with companion ligation products',K.MOLECULAR,state=library);g.react('ligation','Ligate the T-overhang adapter to both ends',S.LIGATION,((x,R.TEMPLATE),(ad,R.STRUCTURAL),(e,R.CATALYST)),(y,),geometry=reported_adapter_end('OSadapter',kind='cohesive',polarity='3-prime',terminal_sequence='T',substrate_scenes=(x.state,ad.state),statement='Published Supplementary Methods primer table: terminal phosphorothioate-protected T on the top strand and 5′ phosphate on the bottom; the genomic DNA carries 3′ dA tails.'))
 x=cleanup(g,'postlig_cleanup',y,'Purify the ligation (Fermentas PCR purification kit)');x=library_pcr(g,x,inv)
 x=cleanup(g,'postpcr_cleanup',x,'Purify the amplified library (Fermentas PCR purification kit)');x=assay(g,'library_quant',x,'Library aliquot for concentration measurement')
 g.declare_reviewed_scope(
  ('genomic', 'fragment_stock', 'fragment', 'end_repair_stock', 'end_repair',
   'tail_stock', 'tail', 'prelig_cleanup_condition', 'prelig_cleanup',
   'adapter', 'ligase', 'ligation', 'postlig_cleanup_condition', 'postlig_cleanup',
   'library_pcr_primer', 'library_pcr_enzyme', 'library_pcr_dntps', 'library_pcr_buffer',
   'library_pcr_program', 'library_pcr', 'postpcr_cleanup_condition', 'postpcr_cleanup', 'library_quant'),
  'Published Online Methods and identical PMC4336783 Methods lines 86–90, Sequencing library preparation; '
  'published Supplementary Methods pp. 2 and 4 for the checked adapter and PCR primer. '
  'The genomics branch is the explicitly reported NA18507 singleplex example.',
 )
 surface_source = 'Published Online Methods and identical PMC4336783 Methods line 84, flow-cell primer modification'
 lawn = g.input('flowcell', 'GAIIx flow cell with immobilized C and D primers',
                K.MOLECULAR, primary=True, source=surface_source)
 probes = g.input('capture_oligos', 'Column-synthesized OS-Seq-366 probe-template pool',
                  K.OLIGO, source=surface_source)
 denature = g.input('probe_denaturation_condition', '95 °C for five minutes',
                     K.CONDITION, source=surface_source)
 opened = g.product('denatured_probe_stock', 'Probe stock with coding and inactive strands',
                    K.MOLECULAR)
 g.react('denature_probe_stock', 'Heat-denature the oligonucleotide pool', S.THERMAL_TREATMENT,
         ((probes, R.TEMPLATE), (denature, R.CONDITION)), (opened,), source=surface_source)
 diluent = g.input('probe_hybridization_buffer', '4× hybridization buffer stock containing SSC and Tween',
                   K.CONDITION, source=surface_source)
 diluted_probes = g.product('diluted_probe_stock', 'Probe pool diluted to 100 nM',
                            K.MOLECULAR)
 g.react('dilute_probe_stock', 'Dilute the denatured probe stock',
         S.GENERIC, ((opened, R.TEMPLATE), (diluent, R.CONDITION)), (diluted_probes,),
         changes_molecule=False, source=surface_source)
 probe_ramp = g.input('flowcell_conditions', 'Lane loading and 96 °C to 40 °C annealing ramp',
                     K.CONDITION, source=surface_source)
 annealed_probes = g.product('annealed_surface_probes',
                            'Template oligos hybridized to immobilized D primers with companions',
                            K.MOLECULAR)
 g.react('anneal_surface_probes', 'Anneal diluted probe templates to immobilized D primers',
         S.HYBRIDIZATION, ((lawn, R.TEMPLATE), (diluted_probes, R.STRUCTURAL),
                           (probe_ramp, R.CONDITION)), (annealed_probes,), source=surface_source)
 extension_enzyme = g.input('surface_extension_enzyme', 'Polymerase in the historical Illumina v4 reagents',
                            K.CATALYST, source=surface_source)
 probe = Scene()
 probe.strand('extended D probe', (D_ARM, R2_TRACT, PROBE_SITE), mod5='surface',
              label='INFERRED — extended D primer from the CDKN2A_1 template')
 extended_probes = g.product('extended_surface_probes', 'Immobilized D-primer copies before template removal',
                            K.MOLECULAR, state=probe)
 g.react('modify_lawn', 'Extend occupied D primers on the surface', S.EXTENSION,
         ((annealed_probes, R.TEMPLATE), (extension_enzyme, R.CATALYST)),
         (extended_probes,), source=surface_source)
 strip = g.input('surface_strip_conditions', 'Historical Illumina v4 denaturation and wash',
                 K.CONDITION, source=surface_source)
 modified = g.product('modified_lawn', 'Extended immobilized D primers and remaining C/D lawn',
                      K.MOLECULAR, state=probe)
 removed = g.product('probe_templates_removed', 'Original probe templates and inactive strands in the wash',
                     K.WASTE)
 g.react('clean_modified_lawn', 'Denature and remove the untethered oligonucleotides',
         S.CLEANUP, ((extended_probes, R.TEMPLATE), (strip, R.CONDITION)),
         (modified, removed), source=surface_source)
 g.discard(removed, 'Untethered material washed from the flow cell.')
 g.declare_reviewed_scope(
  (lawn.id, probes.id, denature.id, 'denature_probe_stock', diluent.id, 'dilute_probe_stock',
   probe_ramp.id, 'anneal_surface_probes', extension_enzyme.id, 'modify_lawn',
   strip.id, 'clean_modified_lawn'), surface_source)
 selected, rest = split(g, 'capture_input', x,
                        ('22.5 µL genomic library aliquot', 'Unused library stock'))
 g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Unused library amount and fate remain open.'))
 heat = g.input('capture_heat', '95 °C for five minutes', K.CONDITION)
 strands = []
 for key, parts in (('forward', list(selected.state)),
                    ('reverse', complement_segments(list(selected.state)))):
  scene = Scene()
  scene.strand(key, parts, label='Representative separated genomic library strand')
  strands.append(g.product('capture_' + key, 'Separated genomic library ' + key + ' strand',
                           K.MOLECULAR, state=scene))
 g.react('capture_denature', 'Heat-denature the genomic library aliquot', S.STRAND_SEPARATION,
         ((selected, R.TEMPLATE), (heat, R.CONDITION)), strands)
 hybridization_buffer = g.input('capture_diluent', '4× hybridization buffer', K.CONDITION)
 diluted = g.product('capture_diluted', 'Denatured library diluted to 30 µL', K.MOLECULAR,
                     state=tuple(row for strand in strands for row in strand.state.rows()))
 g.react('capture_dilute', 'Dilute the separated strands before loading', S.GENERIC,
         (*((strand, R.TEMPLATE) for strand in strands), (hybridization_buffer, R.CONDITION)),
         (diluted,), changes_molecule=False)
 mix = g.product('flowcell_mixture', 'Diluted genomic library on the modified primer lawn',
                 K.MOLECULAR)
 g.react('load_capture', 'Load the diluted library onto the capture flow cell', S.POOL,
         ((diluted, R.TEMPLATE), (modified, R.TEMPLATE)), (mix,))
 contact = Scene()
 contact.strand('extended D probe', (D_ARM, R2_TRACT, PROBE_SITE), mod5='surface',
                label='INFERRED — selected immobilized CDKN2A_1 probe')
 template = strands[0].state.strands['forward'].segs
 contact.anneal('genomic template', template, to='extended D probe',
                pair=(TARGET_SITE.name, PROBE_SITE.name),
                unpaired=tuple(part.name for part in template if part != TARGET_SITE),
                label='Selected genomic library strand')
 hybrid = g.product('hybridized_targets', 'Genomic strands hybridized to immobilized probes with unbound companions',
                    K.MOLECULAR, state=contact)
 incubation = g.input('target_hybridization_conditions', 'Source 65 °C, 20 hours', K.CONDITION)
 occupied = g.product('capture_probe_component', 'Immobilized probe component of the loaded flow cell',
                      K.MOLECULAR, state=modified.state)
 target = g.product('capture_target_component', 'Genomic DNA component on the loaded flow cell',
                    K.MOLECULAR, state=diluted.state)
 c_primer = g.product('capture_c_primer', 'Unextended C primer on the same loaded flow cell',
                     K.OLIGO, state=oligo_scene('flow-cell C primer', P5, mod5='surface'))
 g.react('loaded_capture_components', 'Identify the co-present genomic and immobilized DNA components',
         S.GENERIC, ((mix, R.TEMPLATE),), (target, occupied, c_primer), changes_molecule=False)
 g.react('target_hybridize', 'Hybridize genomic strands to the surface probes', S.HYBRIDIZATION,
         ((target, R.TEMPLATE), (occupied, R.STRUCTURAL), (incubation, R.CONDITION)), (hybrid,))
 copied = Scene()
 copied_genomic, copied_adapter = complement_segments(template[:template.index(TARGET_SITE)])
 copied.strand('surface copy', (D_ARM, R2_TRACT, PROBE_SITE, copied_genomic, copied_adapter),
               label='INFERRED — D-linked template copy', mod5='surface')
 x = op(g, 'target_capture', hybrid, 'Extend the occupied immobilized primers', S.EXTENSION,
        'Historical Illumina v4 extension reagents', state=copied)
 x=cleanup(g,'template_wash',x,'Denature and wash away the original genomic template strands')
 capture_source = ('Published Online Methods and identical PMC4336783 Methods, Capture of targets using primer probes, '
                   'lines 92–94, and published Supplementary Methods p. 4, Capture.')
 g.declare_reviewed_scope(
  ('capture_input', 'capture_heat', 'capture_denature', 'capture_diluent', 'capture_dilute',
   'load_capture', 'loaded_capture_components', 'target_hybridization_conditions',
   'target_hybridize', 'target_capture_stock', 'target_capture', 'template_wash_condition',
   'template_wash'), capture_source,
 )
 bridge_source = ('Published Online Methods and identical PMC4336783 Methods lines 96–98 and published Supplementary '
                  'Methods p. 5, Adapter finalizing and Cluster generation.')
 bridge_conditions = g.input('bridge_conditions', 'Source low-temperature bridge hybridization',
                             K.CONDITION, source=bridge_source)
 bridge_annealed = g.product('bridge_annealed', 'Surface-tethered captured DNA paired to the C primer',
                             K.MOLECULAR, state=bridge_template_contact(x.state))
 g.react('bridge_hybridize', 'Pair captured DNA with the immobilized C primer', S.HYBRIDIZATION,
         ((x, R.TEMPLATE), (c_primer, R.STRUCTURAL), (bridge_conditions, R.CONDITION)),
         (bridge_annealed,), source=bridge_source)
 reference = surface_readout_reference(copied_genomic)
 x=op(g,'bridge',bridge_annealed,'Extend the captured fragment and the opposite surface primer',S.EXTENSION,
      'Historical Illumina v4 extension reagents', state=reference)
 x=op(g,'cluster_processing',x,'Amplify and process the captured material on the flow cell',
      state=reference)
 g.declare_reviewed_scope(('bridge_conditions', 'bridge_hybridize', 'bridge_stock', 'bridge',
                           'cluster_processing', 'cluster_processing_stock'), bridge_source)
 return finish(g,x,'The article reports paired 40-base reads for OS-Seq-366. '
               'The matched NA18507 archive run SRR331904 records one fixed 40-base forward read. '
               'Retention of the reported probe-identifying Read 2 in that deposit remains open. '
               'The selected singleplex library has no assigned sample index.')
PAGE_FILE = 'os-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head


    graph = protocol_graph()
    title = 'OS-Seq'
    plan = graph.sequencing['library']
    start = graph.materials['modified_lawn'].state
    route = Workflow(MolecularState('Extended D primer on the GAIIx flow cell', tuple(start.rows())),
                     track_graph=False)
    for key, label, caption in (
        ('hybridized_targets', 'The immobilized probe captures complementary genomic DNA',
         'The CDKN2A_1 candidate uses a printed OS-Seq-366 target-specific interval.'),
        ('target_capture_product', 'Copying links probe identity and adjacent genomic sequence',
         'The extended D primer retains the 40-base probe interval and gains the adjoining genomic DNA.'),
        ('bridge_annealed', 'The copied DNA pairs to the C primer',
         'A checked 12-base 3′ contact links the copied adapter end to the opposite immobilized arm.'),
        ('bridge_product', 'INFERRED — the captured template acquires both cluster primer sites',
         'Extension through the C contact supplies the opposite arm. Historical modified-primer processing remains open.'),
        ('library', 'The processed cluster presents two different read entries',
         'Read 1 faces the genomic insert. Read 2 faces the capture-probe interval.'),
    ):
        state = graph.materials[key].state
        if isinstance(state, Construct):
            state = Scene.duplex(list(state))
        route.react(label, state.rows(), name=label, note=caption)
    complete = not graph.publication_problems()
    marker = ' data-protocol-complete="true"' if complete else ''
    from protocol_views import SequencingReadout
    return '\n'.join((
        head(title), f'<main class="wrap"{marker}>', '<h1>'+title+'</h1>',
        '<p><a href="01_chem.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>The immobilized probe captures genomic DNA and records which probe supplied each read pair. '
        'The view follows one printed OS-Seq-366 probe (CDKN2A_1) through an unindexed NA18507 library.</p>',
        '<h2>From the immobilized probe to both sequencing read entries</h2>',
        workflow_panel(route),
        '<details><summary>Full capture, copying and cluster preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Independent preparation of the genomic adapter library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_pcr_product')), '</details>',
        '<details><summary>Independent flow-cell probe preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'modified_lawn')), '</details>',
        SequencingReadout(
            'library',
            caption='INFERRED — supplementary molecular model for one OS-Seq-366 probe',
            after_html='<p>Read 1 reads the captured genomic DNA for variant analysis. Read 2 '
                       'starts in the synthetic 40-base probe and identifies the capturing probe.</p>',
        ).render(graph),
        '</main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check()
 for index in (None,'AACCTG','TGCTAA','AGGTCA'):
  a=SourceAdapter(index);c('Sourceadapterpairingbuilds '+str(index),bool(a.scene()),True);c('PSbondretainsactualterminalT '+str(index),a.top[a.ps_after+1:],'T')
 g=protocol_graph();c('SingleprimerPCRdeclaredassingleinput',sum(i.role==R.STRUCTURAL for i in g.steps['library_pcr'].inputs),1);c('Probe-templateworkupisphysical','probe_templates_removed' in g.terminals,True);c('Published version review leaves no publication hold',g.publication_problems(),[])
 src=Source(sources_root()/'os-seq__10.1038+nbt.1996'/'nbt.1996_41587_2011_BFnbt1996_MOESM13_ESM.pdf.txt','PublishedSIprimerTablep2;renderoriginalmodifications')
 if have(c,src,label='PublishedSI'):
  t=''.join(src.path.read_text().split());c('Wholemodifiedunindexedtopandbottom',COMMON[:-1]+'xT' in t and 'p-'+SourceAdapter().bottom in t,True);c('Wholeindexedtopandphosphatebottom',all((COMMON+i+'xT') in t and ('p-'+SourceAdapter(i).bottom) in t for i in ('AACCTG','TGCTAA','AGGTCA')),True)
 c('Bridge extension consumes the physical C-primer contact', g.steps['bridge'].inputs[0].material, 'bridge_annealed')
 c('The source C-primer contact is 12 bases', g.materials['bridge_annealed'].state.strands['immobilized C primer'].segs[-1].top, P5[-12:])
 c.report()
if __name__=='__main__':selftest()
