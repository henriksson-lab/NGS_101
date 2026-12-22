"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, panel, revcomp,feature, workflow_from_protocol_graph, workflow_panel
import seqprimers as sp
from page import head, info
from seqprimers import read_spec, read_spec_table
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,DepositedReadLayout,SourceItem,SourceCoverage
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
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
RNA_REVIEW = ('Reviewed 2026-12-22: the published Seq-Scope Nat Protoc (user download) prints the chip oligo '
              'HDMI32-DraI, Randomer v2, T-Stopper, RPEPCR*F/R and WTA1*F/WTA1*R*N70x and gives Part 3 steps '
              '85–159; its text matches the author manuscript for these oligos. Seq-Scope-X Methods state that '
              'all Part 3 steps after RT were strictly followed (tissue Proteinase K omitted). The study sample '
              'index member is unreported and drawn as an 8-nt placeholder of the N70x family.')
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


HDMI_PATTERN = 'NNVNBVNNVNNVNNVNNVNNVNNVNNVNNNNN'
ARRAY_LINKER = 'TCTTGTGACTACAGCACCCTCGACTCTCGC'
READ1_REGION = TRUSEQ_READ1[4:]   # the array and WTA1*F carry Read 1 after the ACAC that ends P5
HDMI_FEATURE = feature('seqscopex_hdmi', 'spatial_barcode', 'unknown')
UMI_FEATURE = feature('seqscopex_randomer', 'umi', 'degenerate')
I7_FEATURE = feature('seqscopex_i7', 'sample_index', 'unknown')
RANDOMER_ARM = 'TCAGACGTGTGCTCTTCCGATCT'
RPE_R_WRITTEN = 'TCAGACGTGTGCTCTTCC*G*A'
WTA1_F_WRITTEN = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCT*T*C'
WTA1_R_N705_WRITTEN = 'CAAGCAGAAGACGGCATACGAGATAGGAGTCCGTGACTGGAGTTCAGACGTGTGCTCTTCC*G*A'
HDMI32_DRAI = ('CAAGCAGAAGACGGCATACGAGAT' + READ1_REGION + HDMI_PATTERN + ARRAY_LINKER + 'T' * 30
               + 'AAAGACTTTCACCAGTCCATGATGTGTAGATCTCGGTGGTCGCCGTATCATT')
SEQSCOPE_2024 = ('Kim et al. 2024 Seq-Scope Nat Protoc 20:643–689 (published version), Reagents '
                 '(oligonucleotides) and Part 3 Steps 85–159; Seq-Scope-X Methods, Standard procedure '
                 'and library preparation')


def chip_parts():
    """Array strand left on the chip after DraI exposes the oligo(dT) 3′ end (2024 protocol, Part 1)."""
    return [Segment('array P7 handle', P7, 'p7'),
            Segment('array Read 1 region', READ1_REGION, 'r1'),
            Segment('spatial HDMI', HDMI_PATTERN, 'cbc', placeholder=True, feature=HDMI_FEATURE),
            Segment('array linker', ARRAY_LINKER),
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


CDNA = Segment('copied transcript cDNA', 'N' * 24, placeholder=True)


def array_rt_product(*,include_rna=True):
    scene = Scene()
    parts = chip_parts()
    scene.strand('array-bound cDNA', [*parts, CDNA], mod5='array-bound',
                 label='array oligo-dT extended into RNA-derived cDNA')
    scene.junction('array-bound cDNA', parts[-1].name, CDNA.name, 'reverse-transcriptase extension')
    if include_rna:
        scene.strand('original RNA', [role('original RNA template; post-RT association unresolved')])
    return scene


def second_strand_parts():
    return [Segment('Randomer v2 fixed arm', RANDOMER_ARM, 'r2'),
            Segment('Randomer v2 N8B', 'N' * 8 + 'B', 'umi', placeholder=True, feature=UMI_FEATURE),
            Segment('copied transcript (sense)', 'N' * 15, placeholder=True),
            Segment('copied array dT30', 'A' * 30),
            Segment('copied array linker', revcomp(ARRAY_LINKER)),
            Segment('copied HDMI', revcomp(HDMI_PATTERN), 'cbc', placeholder=True, feature=HDMI_FEATURE),
            Segment('copied Read 1 region', revcomp(READ1_REGION), 'r1'),
            Segment('copied P7 handle', revcomp(P7), 'p7')]


def secondary_scene():
    scene = array_rt_product(include_rna=False)
    parts = second_strand_parts()
    scene.anneal('second strand', parts, to='array-bound cDNA', pair=('copied array dT30', 'array 3′ dT30'),
                 unpaired=('Randomer v2 fixed arm',), label='Randomer v2 extension copying back to the array 5′ end')
    return scene


def eluted_scene():
    scene = Scene()
    scene.strand('second strand', second_strand_parts(), label='Eluted secondary strand')
    return scene


def rna_final_library():
    lib = Construct([
        Segment('P5', P5, 'p5'),
        Segment('Read 1 region', READ1_REGION, 'r1'),
        Segment('spatial HDMI', HDMI_PATTERN, 'cbc', placeholder=True, feature=HDMI_FEATURE),
        Segment('array linker', ARRAY_LINKER),
        Segment('array dT30', 'T' * 30),
        Segment('transcript cDNA', 'N' * 15, placeholder=True),
        Segment('Randomer UMI', 'V' + 'N' * 8, 'umi', placeholder=True, feature=UMI_FEATURE),
        Segment('Read 2 region', revcomp(TRUSEQ_READ2), 'r2'),
        Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, feature=I7_FEATURE),
        Segment('P7 complement', revcomp(P7), 'p7'),
    ], name='Seq-Scope spatial RNA library (WTA1 indexing PCR product)')
    problems = sp.verify(lib, rna_sequencing_primers(), tuple(p.role for p in rna_sequencing_primers()))
    if problems:
        raise ValueError('invalid Seq-Scope-X RNA library: ' + '; '.join(problems))
    return lib


def rna_sequencing_primers():
    return (sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])


def primer_construct(name, written, *, index=None):
    bases = written.replace('*', '')
    if index:
        head, tail = bases[:24], bases[24 + 8:]
        parts = [Segment('P7', head, 'p7'),
                 Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, feature=I7_FEATURE),
                 Segment('Read 2 region', tail, 'r2')]
    else:
        parts = [Segment(name, bases)]
    return Construct(parts, name=name + ' (' + written + ')')


def kapa_pcr(g, key, template, label, primers, product_state, geometry_statement, contact_primer, contact_strand, anneal):
    ports = []
    for i, (name, construct) in enumerate(primers):
        ports.append(g.input(f'{key}_p{i}', name, K.OLIGO, state=construct, source=SEQSCOPE_2024))
    mix = g.input(key + '_mix', 'KAPA HiFi HotStart ReadyMix', K.CATALYST, source=SEQSCOPE_2024)
    product = g.product(key + '_product', 'Amplified library copies with primers and reaction companions',
                        K.LIBRARY, state=product_state)
    primer = ports[contact_primer]
    geometry = StrandPCRGeometry(template.state, (PCRStrandContact(contact_strand, primer.id, primer.state,
                                                                     anneal),),
                                 geometry_statement, template_id=template.id)
    g.react(key, label, S.PCR, ((template, R.TEMPLATE), *((p, R.STRUCTURAL) for p in ports),
                                 (mix, R.CATALYST)), (product,), geometry=geometry, source=SEQSCOPE_2024)
    return product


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
  x=op(g,'fix',x,'Fix and permeabilize the liver section',S.PERMEABILIZATION,'4% formaldehyde 10 min at RT; 3× PBS washes; ice-cold methanol −20 °C 20–30 min; 3× 2× SSC washes')
 anchor=g.input('anchor','SourceAnchor590ST2mM printedstock;15mer LNAoligodT with5Acryd/3ATTO590N',K.OLIGO,state=SourceAnchor().scene());reag=g.input('anchor_conditions','Source2xSSC/30%formamide/yeasttRNA1mgml/dextransulfate10%/SUPERaseIn1%;37C48h after formamidepreincubation',K.CONDITION);y=g.product('anchored_section','Source anchor/polyA target complexes plus unboundRNA/probes/reagents and biologicalmatrix; no perfect capture prediction',K.MOLECULAR,state=capture_scene(assay));g.react('anchor_hybridize','Hybridize the 15-mer LNA-dT anchor to target poly(A)',S.HYBRIDIZATION,((x,R.TEMPLATE),(anchor,R.STRUCTURAL),(reag,R.CONDITION)),(y,));x=cleanup(g,'anchor_wash',y,'Wash away unbound anchor before gel embedding')
 x=op(g,'embed',x,'Polymerize the expandable gel, incorporating the acrydite anchor',S.MAGIC,'2 M NaCl, 12% sodium acrylate, 3% 19:1 acrylamide:bis, 60 mM Tris; 0.2% APS + 0.2% TEMED; 1–2 h at RT',state=capture_scene(assay,include_gel=True))
 x=op(g,'clear_tissue',x,'Digest tissue proteins in the gel, leaving anchored RNA',S.DEPROTEINIZATION,'Proteinase K clearing buffer: 2× SSC, 2% SDS, 0.5% Triton, 1% proteinase K, 37 °C 24 h',state=x.state)
 x=cleanup(g,'clear_wash',x,'Wash the cleared gel')
 x=op(g,'expand',x,'Expand the gel about threefold in dilute saline',S.MAGIC,'0.1× SSC exchanges (15 min, 15 min, ~30 min to plateau); DAPI during the final 30 min',state=x.state)
 chip_stock=Scene();chip_stock.strand('array primer',chip_parts(),mod5='array-bound',mod3='OH')
 chip=g.input('chip','Independently prepared NovaSeq 6000 S4 chip from 2024 Seq-Scope reference 15',K.OLIGO,state=chip_stock)
 assembly=g.product('gel_chip','Source trimmed~7x7mm gel/SeqScopechip sandwich including all gel/array populations',K.MOLECULAR,state=capture_scene(assay,include_gel=True,include_chip=True));g.react('sandwich','Lay the trimmed gel onto the Seq-Scope array',S.HYBRIDIZATION,((x,R.TEMPLATE),(chip,R.STRUCTURAL)),(assembly,))
 transfer=g.input('transfer_hold','Humid 45 °C hold for 30 min; source estimated anchor Tm ≈39 °C and array Tm >50 °C',K.CONDITION)
 switched=g.product('partner_switch_product','Poly(A) transferred to array dT30, with gel still present',K.MOLECULAR,state=capture_scene(assay,array_capture=True,include_gel=True))
 g.react('partner_switch','Release from LNA-dT and capture on array dT30',S.THERMAL_TREATMENT,
         ((assembly,R.TEMPLATE),(transfer,R.CONDITION)),(switched,))
 kept=g.product('captured_chip','Retrieved chip with captured target and possible carryover',K.MOLECULAR,state=capture_scene(assay,array_capture=True));gel=g.product('removed_gel','Physicalremovedgelwithanchors/residualuntransferredtargets/reagents;actualsubsequentfateunassigned',K.MOLECULAR);g.react('remove_gel','Peel the gel off the array after capture',S.SPLIT,((switched,R.TEMPLATE),),(kept,gel));g.mark_terminal(Terminal(gel.id,Disposition.UNRESOLVED,'Removedgelisnotdeclaredperfectlyemptyorautomaticallydiscarded.'));x=kept
 if assay=='rna':
  enzyme=g.input('rna_rt_enzyme','Reverse-transcription mix from 2024 Seq-Scope reference 15, Part 3',K.CATALYST)
  copied=g.product('array_rna_cdna','Array-bound first-strand cDNA from transferred RNA',K.MOLECULAR,state=array_rt_product())
  g.react('rna_rt','Extend the array oligo-dT 3′ end on the transferred RNA',S.REVERSE_TRANSCRIPTION,
          ((x,R.TEMPLATE),(x,R.SELF_PRIMER),(enzyme,R.CATALYST)),(copied,))
  delegate = 'Kim et al. 2024 Seq-Scope protocol, Part 3 steps 85–94; Seq-Scope-X Methods 313'
  washed = cleanup(g, 'rna_chip_wash', copied,
                   'Wash the array after RT, omitting the tissue proteinase step',
                   state=array_rt_product(include_rna=False))
  randomer = g.input('rna_randomer', 'Randomer v2', K.OLIGO,
                     state=Construct(second_strand_parts()[:2], name='Randomer v2 (TCAGACGTGTGCTCTTCCGATCTNNNNNNNNB)'),
                     source=SEQSCOPE_2024)
  klenow = g.input('rna_klenow', 'Klenow fragment (3′→5′ exo−)', K.CATALYST, source=SEQSCOPE_2024)
  ss_mix = g.input('rna_ss_mix', 'NEBuffer 2 with dNTPs, 37 °C for 2 h', K.CONDITION, source=SEQSCOPE_2024)
  stopper = g.input('rna_t_stopper', 'Optional T-Stopper (dT30 with a 3′ phosphate)', K.OLIGO,
                    state=oligo_scene('T-Stopper', 'T' * 30, mod3='3Phos'), source=SEQSCOPE_2024)
  secondary = g.product('array_rna_secondary', 'Array-bound cDNA with its Randomer v2 copy',
                        K.MOLECULAR, state=secondary_scene())
  g.react('rna_sss', 'Randomer v2 primes on the cDNA and Klenow copies back through the array barcode',
          S.EXTENSION, ((washed,R.TEMPLATE),(randomer,R.STRUCTURAL),(klenow,R.CATALYST),(ss_mix,R.CONDITION),
                        (stopper,R.STRUCTURAL)), (secondary,), source=SEQSCOPE_2024)
  alkali = g.input('rna_elution_buffer', 'Two sequential 50 µL applications of 0.1 N NaOH per unit',
                   K.CONDITION, source=SEQSCOPE_2024)
  released = g.product('rna_secondary_eluate', 'Recovered secondary strand', K.MOLECULAR, state=eluted_scene())
  chip_rest = g.product('rna_spent_chip', 'Chip retaining array-bound originals and residual material',
                        K.MOLECULAR)
  g.react('rna_ss_elute', 'Alkali releases the secondary strand from the array-bound cDNA',
          S.STRAND_SEPARATION, ((secondary,R.TEMPLATE),(alkali,R.CONDITION)),
          (released,chip_rest), source=SEQSCOPE_2024)
  g.mark_terminal(Terminal(chip_rest.id,Disposition.UNRESOLVED,
                           'Original array strands are outside the recovered cDNA fraction.'))
  neutral = op(g,'rna_ss_neutralize',released,'Neutralize the collected eluates',
               S.QUENCHING,'50 µL cited neutralization buffer per 100 µL alkaline eluate',
               state=released.state)
  clean = cleanup(g,'rna_ss_clean',neutral,'Purify the recovered secondary strand with AMPure XP')
  rpe_view = Scene.duplex(list(rna_final_library().segments[1:7]) + [Segment('Randomer arm complement', revcomp(RANDOMER_ARM), 'r2')],
                          label='Random-priming-extension PCR amplicon')
  rpe = kapa_pcr(g, 'rna_rpe_pcr', clean, 'Amplify the secondary strand between the Read 1 region and the Randomer arm',
                 (('RPEPCR*F', primer_construct('RPEPCR*F', AT_F_WRITTEN)),
                  ('RPEPCR*R', primer_construct('RPEPCR*R', RPE_R_WRITTEN))), rpe_view,
                 'RPEPCR*F pairs with the copied Read 1 region at the 3′ end of the secondary strand; '
                 'RPEPCR*R matches the Randomer v2 arm at its 5′ end and primes on the new copy.',
                 0, 'second strand', 20)
  rpe_clean = cleanup(g, 'rna_rpe_clean', rpe, 'Purify the amplified library with AMPure XP',
                      state=rpe.state)
  indexed = kapa_pcr(g, 'rna_index_pcr', rpe_clean, 'Add P5, the i7 index and P7 with the WTA1 primers',
                     (('WTA1*F', primer_construct('WTA1*F', WTA1_F_WRITTEN)),
                      ('WTA1*R*index (N705 shown; member unassigned)',
                       primer_construct('WTA1*R*index', WTA1_R_N705_WRITTEN, index=True))),
                     rna_final_library(),
                     'WTA1*R pairs its 3′ 20 bases with the Randomer arm complement at the 3′ end of the '
                     'amplicon top strand; WTA1*F extends the Read 1 region and adds P5. The study sample '
                     'index member is not reported.', 1, 'top', 20)
  concentrated = cleanup(g, 'rna_index_clean', indexed, 'Concentrate the indexing PCR product on a Zymo DNA Clean & Concentrator-25 column',
                         state=indexed.state)
  gel = g.input('rna_size_gel', '2% agarose gel in 1× TAE, SYBR Gold stain', K.SELECTION, source=SEQSCOPE_2024)
  x = g.product('rna_size_selected', 'Library fragments between 400 and 850 bp', K.LIBRARY, state=indexed.state)
  outside = g.product('rna_size_excluded', 'Material outside the excised gel segment', K.WASTE)
  g.react('rna_size_select', 'Excise library fragments between 400 and 850 bp', S.SELECTION,
          ((concentrated, R.TEMPLATE), (gel, R.SELECTION)), (x, outside), changes_molecule=False,
          source=SEQSCOPE_2024)
  g.discard(outside, 'Gel outside the retained interval.')
  x = cleanup(g, 'rna_gel_recovery', x, 'Recover the excised library with the Zymoclean gel DNA recovery kit',
              state=indexed.state)
  g.declare_reviewed_scope(
      ('section', 'fix_stock', 'fix', 'anchor', 'anchor_conditions', 'anchor_hybridize',
       'anchor_wash_condition', 'anchor_wash', 'embed_stock', 'embed', 'clear_tissue_stock',
       'clear_tissue', 'clear_wash_condition', 'clear_wash', 'expand_stock', 'expand',
       'chip', 'sandwich', 'transfer_hold', 'partner_switch', 'remove_gel'),
      'Published Seq-Scope-X PMC13000175, Methods, Tissue Sectioning through Probe Release and Capture.',
  )
  g.declare_reviewed_scope(
      ('rna_rt_enzyme', 'rna_rt', 'rna_chip_wash', 'rna_chip_wash_condition', 'rna_klenow',
       'rna_ss_mix', 'rna_randomer', 'rna_t_stopper', 'rna_sss', 'rna_elution_buffer', 'rna_ss_elute',
       'rna_ss_neutralize_stock', 'rna_ss_neutralize', 'rna_ss_clean', 'rna_ss_clean_condition',
       'rna_rpe_pcr_p0', 'rna_rpe_pcr_p1', 'rna_rpe_pcr_mix', 'rna_rpe_pcr', 'rna_rpe_clean_condition',
       'rna_rpe_clean', 'rna_index_pcr_p0', 'rna_index_pcr_p1', 'rna_index_pcr_mix', 'rna_index_pcr',
       'rna_index_clean_condition', 'rna_index_clean', 'rna_size_gel', 'rna_size_select',
       'rna_gel_recovery_condition', 'rna_gel_recovery'), SEQSCOPE_2024,
  )
  acquisition_source = 'GSM9460488 mouse liver original SRX31843185 XML; published PMC13000175 Methods.'
  instrument = g.input('novaseq_x', 'Illumina NovaSeq X', K.CONDITION, source=acquisition_source)
  lib = g.product('library', 'Size-selected spatial RNA library', K.LIBRARY, state=x.state)
  g.react('library_identity', 'Submit the size-selected library to NovaSeq X', S.GENERIC,
          ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,), changes_molecule=False,
          source=acquisition_source)
  g.declare_reviewed_scope((instrument.id, 'library_identity', lib.id), acquisition_source)
  g.sequence(lib, SequencingPlan(
      library=lib.state, primers=rna_sequencing_primers(),
      acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
      read_lengths={'Read 1': 32, 'Read 2': 86},
      read_uses={'Read 1': 'extract', 'Read 2': 'extract_then_include'},
      deposited_reads=LIVER_ARCHIVES,
      limitation='Mouse liver GSM9460488 has four paired NovaSeq X deposits storing 40/90, 32/86, 32/98 '
                 'and 32/86 bases. The plan shows the shortest common lengths. The cited protocol uses '
                 '32 Read 1 cycles for the HDMI and 8 Index 1 cycles when multiplexed; the study index '
                 'member and run cycle masks are not reported.'))
  g.add_source_item(SourceItem(
      'pending', 'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
      'Selected original scope only; ordinary unresolved work is not confirmed source absence.'))
  g.cover_source_item(SourceCoverage('pending', 'modelled', 'rna_index_pcr', reason=RNA_REVIEW))
  return g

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
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    title = 'Seq-Scope-X — expanded mouse liver transcriptome'
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        info('Seq-Scope-X anchors poly(A) RNA in an expandable hydrogel, enlarges the tissue about '
             'threefold and then hands the RNA to a Seq-Scope array by gentle heating. Each array '
             'strand carries a 32-base spatial barcode (HDMI) next to its oligo(dT), so the copied '
             'library links every transcript to an array position. '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
        info('After the gel is removed, Seq-Scope-X follows the published 2024 Seq-Scope protocol '
             'from reverse transcription onward. Transcript bases are placeholders; the sample index '
             'member used for the liver libraries is not reported.'),
        AnnotationSlot.INTRO,
        '<h2>From the expanded gel to the indexed spatial library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout('library', note=RNA_READ_NOTE,
                          caption='Seq-Scope spatial RNA library and read directions'),
        '<details><summary>Matched mouse liver archive records</summary>',
        info(plan.limitation), deposited_read_layouts(plan), '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '</main>',
    ))


RNA_READ_NOTE = ('Read 1 reads the 32-base array HDMI, which is matched to the spatial coordinate recorded '
                 'when the chip was made. Read 2 starts with the nine Randomer bases, used as a molecule '
                 'identifier, and continues into the transcript, which is aligned to the mouse genome. '
                 'The i7 index identifies the sample when libraries are pooled.')


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();r=protocol_graph();p=graph_for_assay('totalseq_a');c('Removedgelphysicalfateretained','removed_gel' in r.terminals,True);c('ATstockremainderretained','index_aliquot_1' in p.terminals,True);c('ProteinbranchusesDNAextension',p.steps['adt_copy'].kind,S.EXTENSION);c('Graph passes the publication contract',r.publication_problems(),[]);c('CustomUMIretainsconstrainedterminalB',custom_antibody_tag().strands['source oYo custom tag'].segs[2].top,'N'*9+'B')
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
   r.materials['array_rna_cdna'].state.strands['array-bound cDNA'].segs[2].feature.role,'spatial_barcode')
 c('Array strand is the HDMI32-DraI oligo up to the DraI-exposed dT30',
   ''.join(s.top for s in chip_parts()), HDMI32_DRAI[:HDMI32_DRAI.index('T'*30)+30])
 c('Index PCR contact is on the amplicon top strand', r.steps['rna_index_pcr'].geometry.contacts[0].strand, 'top')
 c('Page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
 vor=Source(sources_root()/'seq-scope-expanded__10.1038+s41467-026-69346-8'/'user_seqscope_s41596-024-01065-0.pdf.txt','Published Seq-Scope Nat Protoc oligonucleotides')
 if have(c,vor,label='Published Seq-Scope protocol'):
  v=''.join(vor.path.read_text().replace('\u00ad','').split())
  c('Published protocol prints the chip oligo, randomer and library primers verbatim',
    all(s in v for s in (HDMI32_DRAI, RANDOMER_ARM+'NNNNNNNNB', AT_F_WRITTEN, RPE_R_WRITTEN, WTA1_F_WRITTEN, WTA1_R_N705_WRITTEN)), True)
 src=Source(sources_root()/'seq-scope-expanded__10.1038+s41467-026-69346-8'/'s41467-026-69346-8_PMC13000175.xml.txt','Publishedmainhybridization/TotalSeqAprimers;versionqualificationexplicit')
 if have(c,src,label='PublishedPMCmain'):
  t=''.join(src.path.read_text().split());c('Wholeanchororderingwithmodificationssourceexact',ANCHOR_WRITTEN in t,True);c('BothATPCRPSprimerbodiessourceexact',all(s in t for s in (AT_F_WRITTEN,AT_R_WRITTEN)),True);c('WholeP5TR1andP7SR1sourceorderallfixedbasesindexwindowandPS',all(index_source_ordering(name) in t for name in ('P5TR1','P7SR1')),True)
 c.report()
if __name__=='__main__':selftest()
