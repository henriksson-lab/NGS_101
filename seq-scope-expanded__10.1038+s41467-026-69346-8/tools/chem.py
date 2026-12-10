"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, panel, revcomp,feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from seqprimers import read_spec, read_spec_table
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,DepositedReadLayout,SourceItem
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end
from protocol_model import role
from protocol_views import deposited_read_layouts

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled',state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.DEPROTEINIZATION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,*,state=None):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state if state is None else state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g,key,x,label):
 y,a=split(g,key,x,('Retained preparation after source assay allocation; assay amount unassigned',label));g.mark_terminal(Terminal(a.id,Disposition.QC,'Separate analytical material; no implicit return to preparation.'));return y

def pcr(g, key, template, label, primers, *, mix_ul, water_ul):
 source = 'Published Seq-Scope-X Methods, proteome analysis, AT-PCR and AT-Indexing-PCR'
 primer_ports = tuple((g.input(f'{key}_p{i}', name, K.OLIGO, state=state), R.STRUCTURAL)
                      for i, (name, state) in enumerate(primers))
 mix = g.input(key + '_mix', f'{mix_ul} µL of 2× KAPA HiFi HotStart ReadyMix',
               K.MOLECULAR, source=source)
 enzyme = g.product(key + '_enzyme', 'Polymerase in the allocated ReadyMix', K.CATALYST)
 other = g.product(key + '_components', 'Other components of that same ReadyMix', K.MOLECULAR)
 g.react(key + '_inventory', 'Identify the co-present ReadyMix components', S.GENERIC,
         ((mix, R.TEMPLATE),), (enzyme, other), changes_molecule=False, source=source)
 water = g.input(key + '_water', f'{water_ul} µL separately added ultrapure water',
                 K.MOLECULAR, source=source)
 product = g.product(key + '_product', 'New DNA copies and co-carried reaction material',
                     K.MOLECULAR, state=unknown('Amplified DNA and reaction companions'))
 g.react(key, label, S.PCR,
         ((template, R.TEMPLATE), *primer_ports, (enzyme, R.CATALYST),
          (other, R.STRUCTURAL), (water, R.STRUCTURAL)), (product,),
         geometry=PCRGeometry.unavailable(template.state,
             reason='The transferred preparation enters PCR. Complete native occupied sites and products remain open.'),
         source=source)
 return product


def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

def finish(g, x, limitation, *, acquisition_source=None, archives=()):
    inputs = [(x, R.TEMPLATE)]
    label = 'Submit the recovered library for sequencing'
    if acquisition_source:
        instrument = g.input('novaseq_x', 'Illumina NovaSeq X', K.CONDITION,
                             source=acquisition_source)
        inputs.append((instrument, R.CONDITION))
        label = 'Submit the size-selected library to NovaSeq X'
    lib = g.product('library', 'Source recovered sequencing preparation', K.LIBRARY,
                    state=x.state or unknown('Study-specific endpoint geometry unassigned'))
    g.react('library_identity', label, S.GENERIC, inputs, (lib,),
            changes_molecule=False, source=acquisition_source)
    if acquisition_source:
        g.declare_reviewed_scope((instrument.id, 'library_identity', lib.id), acquisition_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2') if archives else (),
        deposited_reads=archives, limitation=limitation,
    ))
    g.add_source_item(SourceItem(
        'pending', 'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
        'Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
    return g

from dataclasses import dataclass, replace
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,TRUSEQ_SMALL_RNA_RA3
SOURCE = ('Published Nature Communications 17:2564 (10 February 2026), publisher PDF p. 15 '
          'and PMC13000175.1 Methods; selected RNA handoff checked in both. '
          'Potential subsequent revision equivalence remains open.')
LIVER_ARCHIVES = tuple(
    DepositedReadLayout(run, (('Read 1', r1), ('Read 2', r2)), 'https://www.ncbi.nlm.nih.gov/sra/' + run)
    for run, r1, r2 in (('SRR36871373', 40, 90), ('SRR36871374', 32, 86),
                        ('SRR36871375', 32, 98), ('SRR36871376', 32, 86))
)
ANCHOR_WRITTEN='/5Acryd/TT+TT+TT+TT+TT+TT+TT+T/3ATTO590N/'
@dataclass(frozen=True)
class SourceAnchor:
 written:str=ANCHOR_WRITTEN
 @property
 def lna_positions(self):
  seq=self.written.split('/')[2];positions=[];i=0
  for token in seq:
   if token=='+':positions.append(i)
   else:i+=1
  return tuple(positions)
 def parts(self):
  positions = self.lna_positions
  sequence = self.written.split('/')[2].replace('+', '')
  return [Segment(f'anchor dT {i+1}', base, note='Locked-nucleic-acid thymidine' if i in positions else '')
          for i, base in enumerate(sequence)]
 def scene(self):
  s=Scene();s.strand('source Anchor590ST',self.parts(),mod5='Acryd',mod3='ATTO590N');return s


def chip_parts():
    return [role('array TR1 region'),
            role('spatial HDMI', molecular_feature=feature('seqscopex_hdmi','spatial_barcode','unknown')),
            Segment('array 3′ dT30', 'T' * 30)]


def capture_scene(assay, *, array_capture=False, include_gel=False, include_chip=False):
    scene = Scene()
    target = 'RNA transcript' if assay == 'rna' else 'antibody-tag DNA'
    poly_a = role(f'{target} sequence and variable poly(A) flank')
    anchor = SourceAnchor().parts()
    n = len(chip_parts()[-1].top) if array_capture else len(anchor)
    scene.strand('target', [poly_a, Segment('poly(A) capture window', 'A' * n)],
                 label=f'representative {target}')
    if array_capture:
        parts = chip_parts()
        scene.anneal('array primer', parts, to='target', pair=(parts[-1].name,'poly(A) capture window'),
                     unpaired=tuple(part.name for part in parts[:-1]), mod5='array-bound', mod3='OH',
                     label='Seq-Scope array oligo-dT')
        if include_gel:
            scene.note('array primer', 'Target capture by the array precedes physical gel removal.')
            scene.strand('gel anchor', anchor, mod5='gel-bound acrydite', mod3='ATTO590N',
                         label='released pairing partner retained in the gel')
    else:
        scene.anneal('gel anchor', anchor, to='target', pair=(anchor[-1].name,'poly(A) capture window'),
                     mod5='gel-bound acrydite' if include_gel else 'Acryd', mod3='ATTO590N',
                     label='Anchor590ST LNA-dT capture strand')
        if include_chip:
            scene.note('gel anchor', 'Before heating, the target remains paired to the gel anchor.')
            scene.strand('array primer', chip_parts(), mod5='array-bound', mod3='OH',
                         label='independently prepared Seq-Scope array')
    return scene


def array_rt_product(*,include_rna=True):
    scene = Scene()
    parts = chip_parts()
    insert = role('copied transcript cDNA; extent varies')
    scene.strand('array-bound cDNA', [*parts, insert], mod5='array-bound',
                 label='array oligo-dT extended into RNA-derived cDNA')
    scene.junction('array-bound cDNA', parts[-1].name, insert.name, 'reverse-transcriptase extension')
    if include_rna:
        scene.strand('original RNA', [role('original RNA template; post-RT association unresolved')])
    return scene

def custom_antibody_tag():
 s=Scene();s.strand('source oYo custom tag',[Segment('sourceTR2body',TRUSEQ_READ2[11:]),Segment('source10ntAbbarcode','N'*10,placeholder=True,feature=feature('seqscopex_antibody','feature_barcode','unknown')),Segment('source10ntUMI N9B','N'*9+'B',placeholder=True,feature=feature('seqscopex_umi','umi','degenerate')),Segment('sourcepolyA32','A'*32,note='Source terminaltwo phosphorothioate bonds, ...A*A')]);return s

AT_F_WRITTEN='TCTTTCCCTACACGACGC*T*C'
AT_R_WRITTEN='CCTTGGCACCCGAGAATTC*C*A'
@dataclass(frozen=True)
class SourcePSPrimer:
 written:str
 @property
 def phosphorothioate_positions(self):
  positions=[];i=0
  for token in self.written:
   if token=='*':positions.append(i)
   else:i+=1
  return tuple(positions)
 def scene(self,name):
  s=Scene();s.strand(name,[Segment(name,self.written.replace('*',''),note='Source phosphorothioate ordering: '+self.written)]);return s
def psprimer(name,written):return SourcePSPrimer(written).scene(name)
def index_primer(name):
 if name=='P5TR1':left=P5;right=TRUSEQ_READ1[:27];written='AATGATACGGCGACCACCGAGATCTACAC [10-base index barcode] ACACTCTTTCCCTACACGACGCTCTT*C'
 else:left=P7;right=TRUSEQ_READ2[:12]+revcomp(TRUSEQ_SMALL_RNA_RA3);written='CAAGCAGAAGACGGCATACGAGAT [10-base index barcode] GTGACTGGAGTTCCTTGGCACCCGAGAATTCC*A'
 s=Scene();s.strand(name,[Segment('sourceflowcellhandle',left),Segment('10ntfixedsampleindex','N'*10,placeholder=True,feature=feature('seqscopex_'+name.lower(),'sample_index','fixed')),Segment('sourceprimerbody',right,note='Source terminal phosphorothioate bond: '+written)]);return s

def index_source_ordering(name):
 segs=index_primer(name).strands[name].segs
 return segs[0].top+'[10-baseindexbarcode]'+segs[2].top[:-1]+'*'+segs[2].top[-1]

def graph_for_assay(assay):
 if assay not in {'rna','totalseq_a'}:raise ValueError('Actual selected RNA orTotalSeq-A branchrequired;customoYo not silently substituted')
 g=ProtocolGraph('Seq-Scope-X — source '+assay+' expansion preparation',authority=SOURCE,representation='published_instance')
 x=g.input('section','Selected normal mouse liver tissue section' if assay=='rna' else 'Source10–16um frozen tissue section; actualspecimen unassigned',K.BIOLOGICAL,primary=True)
 if assay=='totalseq_a':
  x=op(g,'antibody_stain',x,'Sourcemethanol−20C20min,washes/block1h;TotalSeqA Human/Mousecocktail1:3overnight4C;3x37C10minwashes;4%formaldehyde10minpostfixation. ExactADToligos/vendorconjugatesunassembled')
 else:
  x=op(g,'fix',x,'Source4%formaldehyde10minRT;3xPBSwashes;icecoldmethanol−20C20–30min;3x2xSSCwashes')
 anchor=g.input('anchor','SourceAnchor590ST2mM printedstock;15mer LNAoligodT with5Acryd/3ATTO590N',K.OLIGO,state=SourceAnchor().scene());reag=g.input('anchor_conditions','Source2xSSC/30%formamide/yeasttRNA1mgml/dextransulfate10%/SUPERaseIn1%;37C48h after formamidepreincubation',K.CONDITION);y=g.product('anchored_section','Source anchor/polyA target complexes plus unboundRNA/probes/reagents and biologicalmatrix; no perfect capture prediction',K.MOLECULAR,state=capture_scene(assay));g.react('anchor_hybridize','Hybridize the 15-mer LNA-dT anchor to target poly(A)',S.HYBRIDIZATION,((x,R.TEMPLATE),(anchor,R.STRUCTURAL),(reag,R.CONDITION)),(y,));x=cleanup(g,'anchor_wash',y,'Source3x2xSSCwash beforegelembedding;unbound fractionsphysicallyremoved')
 x=op(g,'embed',x,'Source2MNaCl/12%sodiumacrylate/3%19:1acryl-bis/60mMTrismonomer;0.2%APS+0.2%TEMEDinitiation,no4hydroxyTEMPOdelay;1–2hRT polymerization;acrydite probesincorporated',state=capture_scene(assay,include_gel=True))
 x=op(g,'clear_tissue',x,'Source3–4.5ml2xSSC/2%SDS/0.5%Triton/1%ProteinaseK37C24h',S.DEPROTEINIZATION,'Source ProteinaseK/SDS clearing; target nucleic acids not asserted nuclease-digested',state=x.state)
 x=cleanup(g,'clear_wash',x,'Source digestionbufferremoved/1xSSCgelwash;RNA/protease/waste recovery notperfect')
 x=op(g,'expand',x,'Source0.1xSSC15minexchange/15minexchange/~30minplateau;DAPI final30min;notpurewater;expansionfactor/measuredgeometryunassigned',state=x.state)
 chip_stock=Scene();chip_stock.strand('array primer',chip_parts(),mod5='array-bound',mod3='OH')
 chip=g.input('chip','Independently prepared NovaSeq 6000 S4 chip from 2024 Seq-Scope reference 15',K.OLIGO,state=chip_stock)
 assembly=g.product('gel_chip','Source trimmed~7x7mm gel/SeqScopechip sandwich including all gel/array populations',K.MOLECULAR,state=capture_scene(assay,include_gel=True,include_chip=True));g.react('sandwich','Source expandedgeloverlaidontospatialarray',S.HYBRIDIZATION,((x,R.TEMPLATE),(chip,R.STRUCTURAL)),(assembly,))
 transfer=g.input('transfer_hold','Humid 45 °C hold for 30 min; source estimated anchor Tm ≈39 °C and array Tm >50 °C',K.CONDITION)
 switched=g.product('partner_switch_product','Poly(A) transferred to array dT30, with gel still present',K.MOLECULAR,state=capture_scene(assay,array_capture=True,include_gel=True))
 g.react('partner_switch','Release from LNA-dT and capture on array dT30',S.THERMAL_TREATMENT,
         ((assembly,R.TEMPLATE),(transfer,R.CONDITION)),(switched,))
 kept=g.product('captured_chip','Retrieved chip with captured target and possible carryover',K.MOLECULAR,state=capture_scene(assay,array_capture=True));gel=g.product('removed_gel','Physicalremovedgelwithanchors/residualuntransferredtargets/reagents;actualsubsequentfateunassigned',K.MOLECULAR);g.react('remove_gel','Sourcecarefulphysicalgelremovalaftercapture',S.SPLIT,((switched,R.TEMPLATE),),(kept,gel));g.mark_terminal(Terminal(gel.id,Disposition.UNRESOLVED,'Removedgelisnotdeclaredperfectlyemptyorautomaticallydiscarded.'));x=kept
 if assay=='rna':
  enzyme=g.input('rna_rt_enzyme','Reverse-transcription mix from 2024 Seq-Scope reference 15, Part 3',K.CATALYST)
  copied=g.product('array_rna_cdna','Array-bound first-strand cDNA from transferred RNA',K.MOLECULAR,state=array_rt_product())
  g.react('rna_rt','Extend the array oligo-dT 3′ end on the transferred RNA',S.REVERSE_TRANSCRIPTION,
          ((x,R.TEMPLATE),(x,R.SELF_PRIMER),(enzyme,R.CATALYST)),(copied,))
  delegate = 'Kim et al. 2024 Seq-Scope protocol, Part 3 steps 85–94; Seq-Scope-X Methods 313'
  washed = cleanup(g, 'rna_chip_wash', copied,
                   'Wash the array after RT, omitting the tissue proteinase step',
                   state=array_rt_product(include_rna=False))
  randomer = [
      Segment('Randomer v2 fixed arm', 'TCAGACGTGTGCTCTTCCGATCT'),
      Segment('Randomer v2 N8B', 'N' * 8 + 'B', placeholder=True,
              feature=feature('seqscopex_randomer', 'umi', 'degenerate')),
  ]
  primer_view = Scene()
  primer_view.strand('Randomer supply', [replace(randomer[0], inferred=True), randomer[1]],
                     label='Delegated Randomer v2 primer class')
  primer = g.input('rna_randomer', 'Cited-protocol Randomer v2', K.OLIGO,
                   state=primer_view, source=delegate)
  klenow = g.input('rna_klenow', 'Cited-protocol Klenow fragment (3′→5′ exo−)',
                   K.CATALYST, source=delegate)
  ss_mix = g.input('rna_ss_mix', 'Random priming and extension buffer and dNTPs; optional T-Stopper assignment open',
                   K.CONDITION, source=delegate)
  copy_view = Scene()
  copy_view.strand('second strand', [*randomer,
      role('copied cDNA interval', inferred=True),
      Segment('copied array dT30', 'A' * 30, inferred=True),
      role('copied HDMI', inferred=True, molecular_feature=chip_parts()[1].feature),
      role('copied TR1 region', inferred=True),
  ], label='INFERRED — representative full-extension secondary strand')
  secondary = g.product('array_rna_secondary', 'Array-associated secondary-strand reaction products',
                         K.MOLECULAR, state=copy_view, inferred=True)
  g.react('rna_sss', 'INFERRED — prime and copy the array-bound cDNA with Randomer v2',
          S.EXTENSION, ((washed,R.TEMPLATE),(primer,R.STRUCTURAL),(klenow,R.CATALYST),(ss_mix,R.CONDITION)),
          (secondary,), source=delegate)
  elution_source = 'Cited Seq-Scope Nat Protoc, PMC11896753 Part 3, secondary-strand extraction'
  alkali = g.input('rna_elution_buffer', 'Two sequential 50 µL applications of 0.1 N NaOH per unit',
                   K.CONDITION, source=elution_source)
  released = g.product('rna_secondary_eluate', 'Recovered secondary-strand solution',
                        K.MOLECULAR, state=copy_view, inferred=True)
  chip_rest = g.product('rna_spent_chip', 'Chip retaining array-bound originals and residual material',
                         K.MOLECULAR)
  g.react('rna_ss_elute', 'Collect the secondary-strand eluates and retain the array separately',
          S.STRAND_SEPARATION, ((secondary,R.TEMPLATE),(alkali,R.CONDITION)),
          (released,chip_rest), source=elution_source)
  g.mark_terminal(Terminal(chip_rest.id,Disposition.UNRESOLVED,
                           'Original array strands are outside the recovered cDNA fraction.'))
  neutral = op(g,'rna_ss_neutralize',released,'Neutralize the two collected eluates together',
               S.QUENCHING,'50 µL cited neutralization buffer per 100 µL alkaline eluate',
               state=released.state)
  g.declare_reviewed_scope((alkali.id, 'rna_ss_elute', released.id, chip_rest.id,
                             'rna_ss_neutralize_stock', 'rna_ss_neutralize'), elution_source)
  clean = cleanup(g,'rna_ss_clean',neutral,'Purify the recovered secondary strand with AMPure XP')
  indexed = Scene()
  indexed.strand('informative copy', [
      role('WTA reverse-primer sequencing region', inferred=True),
      role('sample index region', length_bp=8, inferred=True,
           molecular_feature=feature('seqscopex_sample', 'sample_index', 'unknown')),
      *clean.state.strands['second strand'].segs,
      role('opposite sequencing region', inferred=True),
  ], label='INFERRED — informative strand of the recovered spatial RNA library')
  indexed.note('informative copy', 'The cited indexing PCR puts the sample index on the Randomer side. '
               'Sample index membership and complete paired ends remain open.')
  x=op(g, 'cited_library', clean, 'Amplify and size-select the recovered secondary cDNA using the cited Seq-Scope protocol',
       reagent='Kim et al. 2024, DOI 10.1038/s41596-024-01065-0, Part 3 library amplification and indexing/gel selection; '
               'pre-amplification and indexing stocks described in Part 3; native assignment open', state=indexed)
  g.declare_reviewed_scope(
      ('section', 'fix_stock', 'fix', 'anchor', 'anchor_conditions', 'anchor_hybridize',
       'anchor_wash_condition', 'anchor_wash', 'embed_stock', 'embed', 'clear_tissue_stock',
       'clear_tissue', 'clear_wash_condition', 'clear_wash', 'expand_stock', 'expand',
       'chip', 'sandwich', 'transfer_hold', 'partner_switch', 'remove_gel'),
      'Published Seq-Scope-X PMC13000175, Methods, Tissue Sectioning through Probe Release and Capture.',
  )
  g.declare_reviewed_scope(
      ('rna_rt_enzyme', 'rna_rt', 'rna_chip_wash', 'rna_chip_wash_condition', 'rna_klenow',
       'rna_ss_mix', 'rna_randomer', 'rna_sss', 'rna_ss_clean', 'rna_ss_clean_condition',
       'cited_library', 'cited_library_stock'), delegate,
  )
  return finish(g,x,'The spatial RNA library carries a transcript interval, Randomer-derived UMI and array HDMI. '
                'Native complete library ends and liver-run index positions remain open. The cited RNA route '
                'starts with reverse transcription on the recovered chip and omits the cited Proteinase K '
                'tissue digestion step. Earlier clearing belongs to the expansion gel.',
                acquisition_source='GSM9460488 mouse liver original SRX31843185 XML; published PMC13000175 Methods.',
                archives=LIVER_ARCHIVES)
 x=op(g,'adt_copy',x,'SourceRTenzymeDNA-polymeraseactivity extendsADTDNAprimerfrompolyAtail usingCHIPDNAtemplate encodingoligodT/HDMI/TR1;notRNA reverse-transcriptionorordinarybeadprimerdirection',S.EXTENSION,'SourcealreadydeclaredSeqScopeRTenzyme/buffer;actualhistoricalidentity/geometryunassembled')
 x=cleanup(g,'adt_elute',x,'Source2x30ul0.1NNaOH5minelutions(total60ul),neutralize30ul3MKOAcpH5.5;OligoCleanConcentrator40uleluent. Sourcearrayretainedphysicalfractionnotperfecttargetrelease',
           state=unknown('Recovered primary antibody-tag DNA with native ends unresolved'))
 x=pcr(g,'at_pcr',x,'Source200ulATPCR:100ul2xKAPA+1uleachprinted100mMPSprimers+40ulprimarylibrary+58ulwater;95C3min;15x95C30s/60C1min/72C1min;72C2min',(('SourceRPEPCRF',psprimer('F',AT_F_WRITTEN)),('SourceSR2RPEPCRR',psprimer('R',AT_R_WRITTEN))), mix_ul=100, water_ul=58)
 x=cleanup(g,'at_clean',x,'Source1.8xAMPure,30ulelution')
 used,rest=split(g,'index_aliquot',x,('Source3ulATPCRproduct toindexPCR','Untransferred27ulATPCRstock;subsequentfateunassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actual3of30ultransferdoesnotconsumewholeATstock.'))
 x=pcr(g,'index_pcr',used,'Source40ulindexPCR:20ul2xKAPA/4uleachprinted10mMP5TR1andP7SR1/3ulproduct/9ulwater;source6–8cyclesbasedonconcentration,exactchosenbranchunassigned',(('SourceP5TR1PSprimer',index_primer('P5TR1')),('SourceP7SR1PSprimer',index_primer('P7SR1'))), mix_ul=20, water_ul=9)
 x=cleanup(g,'index_clean',x,'Purify the index PCR product with 1× AMPure XP and elute in 30 µL')
 x=cleanup(g,'index_size_recovery',x,'Excise and recover the 250 bp agarose band with Zymoclean')
 return finish(
     g, x,
     'Published TotalSeq-A library on the NovaSeq X. Under the reported NovaScope matching rule, '
     'Read 2 bases 1–15 supply the antibody tag and base 16 supplies the UMI. This is the '
     'computational assignment for the selected TotalSeq-A branch. The separate oYo-Link '
     'processing rule is 10 tag bases and 10 UMI bases. Actual sample index members, run cycles '
     'and full physical read geometry remain open.',
     acquisition_source='Published PMC13000175, proteome preparation and analysis, lines 321 and 373',
 )
def protocol_graph():return graph_for_assay('rna')


PAGE_FILE = 'seq-scope-expanded.html'


def render_page():
    graph = protocol_graph()
    start = graph.materials['gel_chip']
    retained = Workflow(MolecularState('Poly(A) RNA held by the expanded gel anchor', tuple(start.state.rows())),
                        track_graph=False)
    for key, action in (
        ('captured_chip', 'Transfer poly(A) RNA to the array and remove the gel'),
        ('array_rna_cdna', 'Extend the array primer to copy the captured RNA'),
        ('rna_secondary_eluate', 'Copy the barcode-bearing cDNA and recover the new strand'),
        ('library', 'Amplify and size-select the spatial cDNA library'),
    ):
        output = graph.materials[key]
        retained.react(action, output.state.rows(), name=output.label)
    return "\n".join((
        head('Seq-Scope-X'), '<main class="wrap"><h1>Seq-Scope-X</h1>',
        '<p>Native mouse liver RNA. An array barcode links each captured molecule to its position.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '32 used for HDMI', 'Match the array HDMI to its spatial coordinate.', 'extract'),
            read_spec('Read 2', 'Native cycles open', 'Extract the Randomer-derived molecule identifier '
                      'and align the transcript interval to the mouse genome.', 'extract_then_include'),
            read_spec('Index 1 (i7)', '8 in cited guide, if multiplexed', 'Read the separate sample index.', 'demultiplex'),
        ), 'Read roles follow the delegated Seq-Scope guide. Mouse liver GSM9460488 has four '
           'paired NovaSeq X deposits. The first mate stores 32 or 40 bases across runs and the '
           'second 86 to 98. The physical cycle mask and selected sample index remain open.'),
        panel(graph.materials['library'].state.rows(), cls='long',
              caption='INFERRED — retained informative strand with spatial and molecule identifiers'),
        '<h2>From the expanded gel to the indexed cDNA</h2>', workflow_panel(retained),
        '<details><summary>Matched stored read lengths for the mouse liver sample</summary>',
        deposited_read_layouts(graph.sequencing['library']), '</details>',
        '<details><summary>Expanded RNA preparation and separate material fractions</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details></main>',
    ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();r=protocol_graph();p=graph_for_assay('totalseq_a');c('Removedgelphysicalfateretained','removed_gel' in r.terminals,True);c('ATstockremainderretained','index_aliquot_1' in p.terminals,True);c('ProteinbranchusesDNAextension',p.steps['adt_copy'].kind,S.EXTENSION);c('No2021SeqScopeconstructimportorcompleteclaim',bool(r.publication_problems()),True);c('CustomUMIretainsconstrainedterminalB',custom_antibody_tag().strands['source oYo custom tag'].segs[2].top,'N'*9+'B')
 gel = r.materials['gel_chip'].state
 transferred = r.materials['partner_switch_product'].state
 c('array transfer changes which complementary strand binds poly(A)',
   (len(gel.strands['gel anchor'].segs), gel.strands['gel anchor'].partner,
    transferred.strands['gel anchor'].partner, transferred.strands['array primer'].partner,
    transferred.strands['array primer'].segs[-1].top), (15,'target',None,'target','T'*30))
 c('RNA RT extends the already captured array primer',
   [(port.material,port.role) for port in r.steps['rna_rt'].inputs[:2]],
   [('captured_chip',R.TEMPLATE),('captured_chip',R.SELF_PRIMER)])
 c('Array-derived first strand retains its spatial HDMI feature',
   r.materials['array_rna_cdna'].state.strands['array-bound cDNA'].segs[1].feature.role,'spatial_barcode')
 src=Source(sources_root()/'seq-scope-expanded__10.1038+s41467-026-69346-8'/'s41467-026-69346-8_PMC13000175.xml.txt','Publishedmainhybridization/TotalSeqAprimers;versionqualificationexplicit')
 if have(c,src,label='PublishedPMCmain'):
  t=''.join(src.path.read_text().split());c('Wholeanchororderingwithmodificationssourceexact',ANCHOR_WRITTEN in t,True);c('BothATPCRPSprimerbodiessourceexact',all(s in t for s in (AT_F_WRITTEN,AT_R_WRITTEN)),True);c('WholeP5TR1andP7SR1sourceorderallfixedbasesindexwindowandPS',all(index_source_ordering(name) in t for name in ('P5TR1','P7SR1')),True)
 c.report()
if __name__=='__main__':selftest()
