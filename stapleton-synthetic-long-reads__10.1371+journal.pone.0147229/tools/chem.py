"""Source-local synthetic-long-read routes; variant identity and molecular gaps explicit."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from circular import CircularizationGeometry
from page import head
from protocol_views import sequencing_limitation
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'
TITLE='Stapleton synthetic long reads — source-specific barcode pairing'
SOURCE='Published PMC4720449 DOI10.1371/journal.pone.0147229 Methods183–212,S13Table and S1Note;no BAsE/Loop kit recipe inheritance'
TABLE='journal.pone.0147229_supp_pone.0147229.s030.docx.txt'
LIMIT=('Private partial model. Complete dU/USER-cut, circle and biotin-bound products and final '
       'sequencing-primer assembly remain unassembled. The human cDNA branch retains an '
       'Oligo 13 barcode region through the inferred Oligo 2 and Oligo 6 copies. '
       'Single-tube and two-tube routes are '
       'separate source variants. The genomic dT-tail drawing models one inferred 3′ dT on each strand.')

@dataclass(frozen=True)
class PhysicalOligo:
    name:str
    sequence:str
    source_notation:str
    phosphate5:bool=False
    deoxy_u:tuple[int,...]=()
    ribo:tuple[int,...]=()
    lna:tuple[int,...]=()
    ps_after:tuple[int,...]=()
    def __post_init__(self):
        for i in self.deoxy_u:
            if not 0<=i<len(self.sequence) or self.sequence[i]!='U':raise ValueError('deoxyU needs its physical uracil base')
        if any(not 0<=i<len(self.sequence) for i in self.ribo+self.lna):raise ValueError('Sugar annotation outside physical primer')
        if any(not 0<=i<len(self.sequence)-1 for i in self.ps_after):raise ValueError('PS linkage must join two existing bases')
    def as_scene(self):
        if self.name.startswith('Oligo12') or self.name.startswith('Oligo13'):
            a=self.sequence.index('N'*16)
            tail=self.sequence[a+16:];anchored=tail.endswith('VN')
            parts=[Segment(self.name+' 5primebody',self.sequence[:a]),Segment(self.name+' molecule barcode',self.sequence[a:a+16],placeholder=True,feature=feature('stapleton.rt_barcode' if self.name.startswith('Oligo12') else 'stapleton.tso_barcode','linked_read_barcode','random')),Segment(self.name+' 3primebody',tail[:-2] if anchored else tail)]
            if anchored:parts.append(Segment('source anchoredVN','VN',placeholder=True))
        else:parts=[Segment(self.name,self.sequence)]
        sc=Scene();sc.strand('oligo',parts,mod5='phosphate' if self.phosphate5 else '')
        sc.note('oligo','Source physical ordering: '+self.source_notation+';sugar/linkage annotations apply to this reagent,not polymerase copies.')
        sc.source_physical_oligo=self
        return sc
    def rows(self):return self.as_scene().rows()

@dataclass(frozen=True)
class IndexedPrimer:
    construct:Construct
    ps_after:tuple[int,...]=()
    def as_scene(self):
        sc=Scene();sc.strand('primer',self.construct.segments,label=self.construct.name)
        if self.ps_after:sc.note('primer','Source physical PS bond immediately before terminal T;not assigned to polymerase-made copies.')
        sc.source_index_primer=self
        return sc
    def rows(self):return self.as_scene().rows()

PRIMER2_SEQ='CCATTCATUAATGCACAUAACTATTCCUG'
PRIMER2=PhysicalOligo('Oligo2 selected unambiguous internal-dU variant',PRIMER2_SEQ,'CCATTCAT/ideoxyU/AATGCACA/ideoxyU/AACTATTCC/ideoxyU/G',deoxy_u=tuple(i for i,b in enumerate(PRIMER2_SEQ) if b=='U'))
OL3=PhysicalOligo('Oligo3','CCGAGAAT TCCAT'.replace(' ',''),'CCGAGAATTCCA*T',ps_after=(11,))
OL4=PhysicalOligo('Oligo4','TGGAATTCTCGGGTGCCAAGG','/5Phos/TGGAATTCTCGGGTGCCAAGG',True)
OL6_SEQ=il.P5+il.TRUSEQ_READ1[4:]
OL6=PhysicalOligo('Oligo6',OL6_SEQ,OL6_SEQ[:-1]+'*'+OL6_SEQ[-1],ps_after=(len(OL6_SEQ)-2,))
OL7=PhysicalOligo('Oligo7','ACACTCTTTCCCTACACGACGCTCTTCC','ACACTCTTTCCCTACACGACGCTCTTCC')
OL8=PhysicalOligo('Oligo8','ATCGGAAGAGCACACGTCT','/5Phos/A*TCGGAAGAGCACACGTCT',True,ps_after=(0,))
OL10=PhysicalOligo('Oligo10',il.P5+'GTTCAGAGTTCTACAGTCCGA',il.P5+'GTTCAGAGTTCTACAGTCCGA')
RT12_SEQ='CCATTCATTAATGCACATAACTATTCCTGG'+'N'*16+'GATCGTCGGACTGTAGAACTCTGAAC'+'T'*30+'VN'
RT12=PhysicalOligo('Oligo12 barcoded oligo-dT',RT12_SEQ,'CCATTCATTAATGCACATAACTATTCCTGG'+'N'*16+'GATCGTCGGACTGTAGAACTCTGAACT30VN')
TSO13_SEQ='GCGGCCATTCATTAATGCACATAACTATTCCTGT'+'N'*16+'AGATCGGAAGAGCGTCGTGTAGG'+'TGGG'
TSO13=PhysicalOligo('Oligo13 mixedDNA/rG/rG/LNAG',TSO13_SEQ,'GCGGCCATTCATTAATGCACATAACTATTCCTGT'+'N'*16+'AGATCGGAAGAGCGTCGTGTAGGTrGrG+G',ribo=(len(TSO13_SEQ)-3,len(TSO13_SEQ)-2),lna=(len(TSO13_SEQ)-1,))
TSO13_READ_SITE = 'AGATCGGAAGAGCGTCGTGTAGG'  # S13 fixed DNA tract after the barcode.

def barcode_adapter(alternate=False):
    return Construct([Segment('unassigned random3 window','N'*3,note='Source N3;not silently assigned a new identifier function'),
        Segment('source sequencing region','GTTCAGAGTTCTACAGTCCGACGATC' if alternate else 'CCTACACGACGCTCTTCCGATCT'),
        Segment('molecule barcode','N'*16,placeholder=True,feature=feature('stapleton.molecule','linked_read_barcode','random')),
        Segment('source adjacent spacer','CC' if alternate else 'AC'),Segment('PCR priming region','AGGAATAGTTATGTGCATTAATGAATGG'),Segment('source terminal sequence','CCGC')],
        'Oligo1 selected source adapter variant;5primephosphate')

def index_primer(pair=False):
    tail=il.TRUSEQ_READ2 if pair else 'GTGACTGGAGTTC'+'CTTGGCACCCGAGAATTCCA'
    return Construct([Segment('P7',il.P7),Segment('source sixbase index','N'*6,'idx',placeholder=True,
        feature=feature('stapleton.pair_index' if pair else 'stapleton.main_index','sample_index','unknown',note='Two-tube branch must choose a different index from main.')),
        Segment('source PCR body',tail)],'Oligo9 pairing index primer' if pair else 'Oligo5 main index primer')

def unknown_scene():
    sc=Scene();sc.strand('unknown',[Segment('source product unassembled','[unassembled molecular product/end geometry]',placeholder=True)])
    sc.note('unknown','This is an assembly boundary,not an accepted source-disclosure absence.');return sc

def genomic_end_state(tail=''):
    core = Segment('Genomic duplex', 'XXXXXXXX', placeholder=True)
    if not tail:
        return Scene.duplex([core], label='End-repaired genomic fragment')
    sc = Scene()
    overhang = Segment('3′ dT', tail, inferred=True)
    sc.strand('top', [core, overhang], label='dT-tailed genomic strand')
    sc.anneal('bottom', [*complement_segments([core]), overhang], to='top',
              pair=("Genomic duplex'", core.name), label='dT-tailed genomic strand')
    for strand in ('top', 'bottom'):
        sc.overhang(strand, overhang.name, polarity='3-prime', owner='substrate', text='3′ dT')
    return sc

def barcode_adapter_duplex(include_alternate=False, *, filled):
    """Derive the Ol1/Ol2 paired footprint and templated fill from S13."""
    sc = Scene()
    for alternate in (False, True) if include_alternate else (False,):
        prefix, read_site, barcode, spacer, priming, distal = barcode_adapter(alternate).segments
        contact = revcomp(PRIMER2.sequence.replace('U', 'T'))
        if spacer.top[-1:] + priming.top != contact:
            raise ValueError('Selected Oligo 1 and Oligo 2 lack the expected contact')
        copied = [prefix, read_site, barcode, Segment('Spacer base copied during fill', spacer.top[:-1])]
        suffix = '_alternate' if alternate else ''
        top, bottom = 'oligo1' + suffix, 'oligo2' + suffix
        sc.strand(top, [*copied, Segment('Oligo 2 footprint', contact), distal],
                  label='Source Oligo 1', mod5='phosphate')
        primer = Segment('Source Oligo 2 (U = deoxyuridine)', PRIMER2.sequence)
        daughter = [primer, *complement_segments(copied)] if filled else [primer]
        sc.anneal(bottom, daughter, to=top,
                  pair=(primer.name, 'Oligo 2 footprint'),
                  label='Oligo 2 with templated Klenow fill' if filled else 'Annealed Oligo 2 before fill')
        if filled:
            sc.note(bottom, 'Templated fill only; ligation-ready terminal chemistry remains unresolved.')
    return sc

def variant_graph(variant):
    if variant not in ('dna_two_tube','rna_two_tube','dna_single_tube'):raise ValueError('Choose an explicitly source-scoped variant')
    g=ProtocolGraph(TITLE+' / '+variant,authority=SOURCE)
    def inp(key,label,kind=K.CATALYST,state=None):return g.input(key,label,kind,state=state.as_scene() if hasattr(state,'as_scene') else state)
    def op(key,x,label,kind,reagents=(),geometry=None,*,state=None):
        y=g.product(key+'_product',label+';reaction products persist to workup',K.MOLECULAR,state=state);kw={} if geometry is None else {'geometry':geometry}
        g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(reagents),(y,),**kw);return y
    def clean(key,x,label,*,kind=K.MOLECULAR):
        sel=inp(key+'_selection',label,K.SELECTION);y=g.product(key+'_kept','Retained source DNA fraction',kind,state=x.state);w=g.product(key+'_waste','Removed physical workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(y,w));g.discard(w,'Physical source separation only;no perfect recovery or specificity assumed.');return y
    def pcr(key,x,primers,label,symmetric=False,enzyme=None,*,state=None,geometry=None):
        recipe = ()
        if enzyme is None:
            enzyme=inp(key+'_polymerase','Source Phusion HF for 18-cycle lcPCR')
            if variant.startswith('dna'):
                buffer = inp(key+'_buffer', 'Phusion HF buffer added to this reaction', K.CONDITION)
                water = inp(key+'_water', 'Water added to this reaction', K.CONDITION)
                recipe = ((buffer, R.CONDITION), (water, R.CONDITION))
                g.declare_reviewed_scope((buffer.id, water.id), SOURCE +
                    ', Main Methods: prepare the distinct main and two-tube barcode-pairing reactions')
        return op(key,x,label,S.PCR,tuple((p,R.STRUCTURAL) for p in primers)+((enzyme,R.CATALYST),)+recipe,geometry or PCRGeometry.unavailable(x.state or unknown_scene(),reason='Complete source strands/primer sites unassembled;physical primer inventory is source-specific.',symmetric_species=symmetric), state=state)
    def ligate(key,x,adapter,label,geometry=None,*,state=None):
        enzyme=inp(key+'_ligase','Source NEB TA/Blunt ligase master mix')
        scenes = (x.state, adapter.state) if key == 'barcode_ligation' else (unknown_scene(),)
        limitation = (
            'The retained genomic fragments have source-reported dT tails. The S13 '
            'Oligo 1 and Oligo 2 footprint establishes the adapter duplex after '
            'templated fill. The adapter tip and occupied seal remain unassigned.'
            if key == 'barcode_ligation' else
            'Complete ligation-ready adapter chemistry and the sealed product remain unassigned.'
        )
        return op(key, x, label, S.LIGATION, ((adapter, R.STRUCTURAL), (enzyme, R.CATALYST)),
                  geometry or AdapterLigationGeometry.unavailable(limitation, *scenes), state=state)
    oligo2_view = PRIMER2.as_scene()
    oligo2_order = Construct(oligo2_view.strands['oligo'].segs, name=PRIMER2.name)
    ol2 = g.input('oligo2', 'Physical dU-containing Oligo 2 selected variant', K.OLIGO,
                  state=oligo2_view, chemical_state=oligo2_order)
    if variant.startswith('rna'):
        starting_rna = Scene()
        starting_rna.strand('mRNA', (role('Human transcript'),
                                    Segment('Poly(A) tail', 'AAAAAA', placeholder=True)),
                            label='Polyadenylated human mRNA')
        rna=g.input('rna','Source mRNA;upstream extraction outside graph',K.MOLECULAR,
                    primary=True,state=starting_rna)
        rt=inp('rt12','Source barcoded oligo-dT Oligo12',K.OLIGO,RT12);tso=inp('tso13','Source mixed-sugar TSO Oligo13',K.OLIGO,TSO13)
        enzyme=inp('rt_reagents','SuperScript II in cited Picelli 2014 RT procedure; exact Stapleton formulation unassigned')
        rna_source = ('Stapleton et al., published mRNA Methods, PMC4720449 line 204; '
                      'Picelli et al. 2014 Nature Protocols pp. 174–175, steps 7–11, '
                      'with local Oligos 12 and 13 replacing both reference primers')
        founder = Scene()
        founder.strand('first cDNA', [*rt.state.strands['oligo'].segs,
                                     role('Copied endogenous mRNA interval')])
        first_rna_copy = g.product('rna_first_copy', 'Oligo 12-primed first-strand cDNA',
                                   K.MOLECULAR, state=founder, inferred=True)
        carried_tso = g.product('rna_carried_tso', 'Oligo 13 in the same RT reaction',
                                K.OLIGO, state=tso.state)
        carried_rt = g.product('rna_carried_rt', 'Reverse transcriptase in the same reaction',
                               K.CATALYST)
        g.react('rna_prime_and_copy', 'INFERRED — make the first copy from Oligo 12',
                S.REVERSE_TRANSCRIPTION, ((rna,R.TEMPLATE),(rt,R.STRUCTURAL),
                                          (tso,R.STRUCTURAL),(enzyme,R.CATALYST)),
                (first_rna_copy,carried_tso,carried_rt), source=rna_source)
        switched = Scene()
        tso_dna, tso_barcode, tso_tail = carried_tso.state.strands['oligo'].segs
        tso_site = Segment('Oligo 13 internal sequencing region', tso_tail.top[:len(TSO13_READ_SITE)])
        switched.strand('selected barcoded cDNA', [
            *first_rna_copy.state.strands['first cDNA'].segs,
            role('Switch junction and copied Oligo 13 terminal interval'),
            *complement_segments((tso_dna, tso_barcode, tso_site)),
        ], label='INFERRED — selected cDNA with both source barcode intervals')
        switched.strand('other products', [role('Original RNA, complementary cDNA and co-present material')],
                        label='Cofractions and exact duplex occupancy unassigned')
        x = g.product('rna_front_product', 'Barcoded human cDNA entering library quantification',
                      K.MOLECULAR, state=switched, inferred=True)
        g.react('rna_front', 'INFERRED — copy the Oligo 13 barcode during template switching',
                S.TEMPLATE_SWITCHING, ((first_rna_copy,R.TEMPLATE),(carried_tso,R.STRUCTURAL),
                                       (carried_rt,R.CATALYST)),(x,), source=rna_source,
                reason='The selected strand retains both barcode classes. The exact junction, '
                       'second-strand occupancy and full study reaction remain open.')
        g.declare_reviewed_scope(('rna_prime_and_copy',), rna_source)

    else:
        dna=g.input('dna','Source genomic DNA',K.MOLECULAR,primary=True)
        shear=inp('gtube','Source g-TUBE about10kb',K.CONDITION);x=op('input_shear',dna,'Fragment genomic DNA',S.FRAGMENTATION,((shear,R.CONDITION),))
        repair=inp('input_end_repair','NEBNext End Repair Module')
        x=op('input_repair',x,'End repair',S.END_REPAIR,((repair,R.CATALYST),),state=genomic_end_state())
        x=clean('input_column',x,'Zymo column purification')
        dt = inp('dt_tail_reagents', 'Klenow exo− polymerase')
        pnk = inp('dt_tail_pnk', 'Source polynucleotide kinase in the same dT tailing reaction')
        dttp = inp('dt_tail_dttp', 'Source dTTP supply', K.MOLECULAR)
        x = op('dt_tail', x, 'INFERRED — single-base geometry of the reported dT tails', S.TAILING,
               ((dt,R.CATALYST), (pnk,R.CATALYST), (dttp,R.STRUCTURAL)),state=genomic_end_state('T'))
        adapter_state=Scene();adapter_state.strand('adapter',barcode_adapter().segments,mod5='phosphate')
        if variant.endswith('single_tube'):
            adapter_state.strand('alternate_adapter',barcode_adapter(True).segments,label='Second source sequencing-region variant for single-tube barcode pairing',mod5='phosphate')
        # Reagent formation is not a second substrate genome or copied dU chemistry.
        source1=inp('oligo1','Source5primephosphorylated barcode adapter;selected sequence inventory',K.OLIGO,state=adapter_state)
        assembly_source = SOURCE + ', Methods: adapter preparation and Supplementary Table S13'
        alternate = variant.endswith('single_tube')
        anneal_conditions = g.input(
            'barcode_anneal_conditions', 'NEB buffer 2; heat to 95 °C and cool to 37 °C',
            K.CONDITION, source=assembly_source)
        annealed = g.product('barcode_annealed', 'Oligo 1 and Oligo 2 annealed before extension',
                             K.ADAPTER, state=barcode_adapter_duplex(alternate, filled=False))
        g.react('anneal_barcode_adapter', 'Anneal Oligo 1 and Oligo 2', S.HYBRIDIZATION,
                ((source1, R.TEMPLATE), (ol2, R.STRUCTURAL), (anneal_conditions, R.CONDITION)),
                (annealed,), source=assembly_source)
        assembly = inp('adapter_extension', 'Klenow exo− added to the annealed adapter mix')
        adapter_dntps = inp('adapter_dntps', 'Source dNTPs for adapter extension', K.MOLECULAR)
        made = g.product('assembled_adapter', 'Source extended barcode-adapter preparation',
                         K.ADAPTER, state=barcode_adapter_duplex(alternate, filled=True))
        g.react('make_adapter', 'Extend the annealed Oligo 2 with Klenow', S.EXTENSION,
                ((annealed, R.TEMPLATE), (assembly, R.CATALYST), (adapter_dntps, R.STRUCTURAL)),
                (made,), source=assembly_source)
        x=ligate('barcode_ligation',x,made,'Ligate source extended adapters to dT-tailed DNA')
        x=clean('barcoded_recovery',x,'Source optionalgel purification if necessary;elute inEB')
    # Both source front ends explicitly enter quantification/amplification here.
    pcr_input_state = x.state
    if not variant.startswith('rna'):
        pcr_input_state = Scene.duplex(
            [Segment('Doubly adapter-ligated genomic DNA', 'XXXXXXXX', placeholder=True)],
            label='Selected duplex; end junctions unresolved')
    quant_source = 'Stapleton et al., PMC4720449 JATS lines 184–185 and 200, library quantification'
    if variant.startswith('rna'):
        quant_source += '; line 204 delegates this boundary to the barcoded human cDNA'
    measurement_input = g.product('complexity_sample', 'Analytical doubly barcoded stock sample',
                                  K.QC, state=pcr_input_state)
    retained = g.product('complexity_retained', 'Doubly barcoded stock available for selection',
                         K.MOLECULAR, state=pcr_input_state)
    g.react('reserve_complexity_sample', 'Reserve analytical material for complexity estimation',
            S.SPLIT, ((x,R.TEMPLATE),), (measurement_input,retained),
            changes_molecule=False, source=quant_source)
    assay = g.input('complexity_assay', 'One source concentration-estimation method; selected assay unassigned',
                K.CONDITION, source=quant_source)
    measured = g.product('complexity_result', 'Analysed complexity sample', K.QC)
    estimate = g.product('complexity_estimate', 'Estimated doubly barcoded molecule concentration',
                         K.CONDITION)
    g.react('estimate_complexity', 'Estimate doubly barcoded molecule concentration',
            S.GENERIC, ((measurement_input,R.TEMPLATE),(assay,R.CONDITION)), (measured,estimate),
            changes_molecule=False, source=quant_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical contribution.'))
    g.declare_reviewed_scope(('reserve_complexity_sample', assay.id, 'estimate_complexity'),
                             quant_source)
    x = retained
    estimate_ports = ((estimate,R.CONDITION),)
    chosen = g.product('chosen', 'Approximately 100,000 doubly barcoded molecule input',
                       K.MOLECULAR, state=pcr_input_state)
    unused = g.product('untransferred', 'Untransferred quantified preparation', K.MOLECULAR)
    g.react('molecule_bottleneck','Dilute and select the reported molecule input',S.SPLIT,((x,R.TEMPLATE), *estimate_ports),(chosen,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Untransferred material not presumed disposed;no destructiveQC aliquot is returned to library.'))
    aliquots = tuple(g.product(f'long_pcr_input_{i}', f'Source LongAmp PCR tube {i + 1} input',
                               K.MOLECULAR, state=chosen.state) for i in range(8))
    g.react('long_pcr_split', 'Divide source material among eight physical LongAmp PCR tubes',
            S.SPLIT, ((chosen, R.TEMPLATE),), aliquots)
    longamp = inp('long_pcr_polymerase', 'Source LongAmp Taq allocation across the eight PCRs')
    long_pcr_ids = ('long_pcr', *(f'long_pcr_{i}' for i in range(1,8)))
    if variant.startswith('rna'):
        geometry = StrandPCRGeometry(
            chosen.state,
            (PCRStrandContact('selected barcoded cDNA', ol2.id, oligo2_order, len(oligo2_order),
                              primer_deoxyuridines=PRIMER2.deoxy_u),),
            'The full physical dU-containing Oligo 2 pairs to the copied Oligo 13 tract '
            'on this selected first cDNA. Full-length occupancy and the reciprocal site '
            'in the reaction remain unresolved.',
            symmetric_species=True,
        )
        founder, = geometry.bindings()
        rna_longamp = Scene()
        rna_longamp.strand('selected first extension', founder.product().segments,
                           label='INFERRED — Oligo 2-founded copy retaining both barcode intervals')
        rna_longamp.strand('prior barcoded cDNA', chosen.state.strands['selected barcoded cDNA'].segs,
                           label='Original cDNA template remains in the reaction')
        rna_longamp.strand('other species', [role('Other LongAmp products and templates')])
        reactions = tuple(pcr(key, material, (ol2,), 'INFERRED — Oligo 2 founds a LongAmp copy',
                              symmetric=True, enzyme=longamp, geometry=geometry, state=rna_longamp)
                          for key, material in zip(long_pcr_ids, aliquots))
    else:
        reactions = tuple(pcr(key, material, (ol2,), 'Single-primer LongAmp PCR',
                              symmetric=True, enzyme=longamp)
                          for key, material in zip(long_pcr_ids, aliquots))
    pooled = g.product('long_pcr_pool_product', 'LongAmp PCR products collected for source gel purification',
                       K.MOLECULAR, state=reactions[0].state)
    g.react('long_pcr_pool', 'Collect the eight PCR products for gel purification',
            S.POOL, tuple((product, R.TEMPLATE) for product in reactions), (pooled,))
    x = clean('long_pcr_gel', pooled, 'Qiagen gel purification')
    user=inp('user','USER enzyme37C30min');x=op('user_digest',x,'Remove dU-containing primer regions with USER;cleavage products remain',S.DIGESTION,((user,R.CATALYST),))
    frag=inp('fragmentase','Source double-stranded DNA fragmentase')
    bsa=inp('fragmentase_bsa','Actual BSA supplied before fragmentase',K.MOLECULAR)
    fragment_interior = Segment('Double-stranded fragment interior', 'N' * 24, placeholder=True)
    if variant == 'rna_two_tube':
        copies = pooled.state.strands['selected first extension'].segs
        barcode = next(part for part in copies if part.feature
                       and part.feature.id == 'stapleton.tso_barcode')
        site = next(part for part in copies if part.top == TSO13_READ_SITE)
        # A retained fragment can carry this sequencer region and its adjacent barcode.
        # The sequence before the barcode and the location of both fragment ends stay open.
        rna_interval = [Segment('Unresolved interval before the barcode', 'N' * 8, placeholder=True),
                        barcode, site, fragment_interior]
        fragments = Scene.duplex(rna_interval, label='INFERRED — fragment retaining the Oligo 13 barcode region')
    else:
        rna_interval = None
        fragments = Scene.duplex([fragment_interior], label='Selected fragment of the long PCR product')
    fragments.note('top', 'Both breakpoints and end structures are unassigned.')
    x=op('random_break',x,'Fragment the USER-treated preparation',S.FRAGMENTATION,
         ((frag,R.CATALYST),(bsa,R.STRUCTURAL)), state=fragments)
    stop=inp('edta','0.5MEDTA quench',K.CONDITION)
    x=op('stop_fragmentase',x,'Quench fragmentase',S.QUENCHING,((stop,R.CONDITION),), state=x.state)
    x=clean('fragment_cleanup',x,'0.8×AMPure cleanup')
    ecoli = inp('ecoli_ligase', 'Source E. coli DNA ligase for nick sealing')
    nick_buffer = inp('nick_repair_buffer', 'Source NEB Buffer 2 for the nick-sealing mixture', K.CONDITION)
    x = op('nick_repair', x, 'Treat the fragmented duplexes with DNA ligase', S.NICK_SEALING,
           ((ecoli, R.CATALYST), (nick_buffer, R.CONDITION)), state=x.state)
    fill = inp('biotin_fill_reagents', 'T4 DNA polymerase and Klenow fragment')
    biotin_dctp = inp('biotin_dctp', 'Source biotin-dCTP molecular supply', K.MOLECULAR)
    initial_fill = op('biotin_fill', x, 'Initial biotin-dCTP-only end treatment', S.END_REPAIR,
                      ((fill, R.CATALYST), (biotin_dctp, R.STRUCTURAL)), state=x.state)
    repaired = Scene.duplex(rna_interval or [Segment('Selected paired interior after end fill', 'N' * 24,
                                                     placeholder=True)],
                            label='Duplex after staged fill-in')
    repaired.note('top', 'Biotin-dC incorporation sites and the termini of individual products '
                  'are unassigned.')
    dntp = inp('remaining_dntps', 'Source dGTP, dTTP and dATP added to the same mixture', K.MOLECULAR)
    x = op('complete_fill', initial_fill, 'Add remaining three nucleotides to the same fill-in mixture',
           S.END_REPAIR, ((dntp, R.STRUCTURAL), (fill, R.CATALYST)), state=repaired)
    g.declare_reviewed_scope((nick_buffer.id,), 'Published Methods: post-USER fragmentation and end repair')
    x = clean('fill_cleanup', x, '1× AMPure cleanup')
    ligase=inp('circle_ligase','T4DNAligase,1ng/uL,roomtemperature16–48h')
    circular_region = None
    recovered_region = None
    if rna_interval:
        circular_region = Scene.duplex(rna_interval, label='INFERRED — retained interval within circular DNA')
        circular_region.note('top', 'The circle closure and biotin positions are outside the verified region.')
        recovered_region = Scene.duplex(rna_interval, label='INFERRED — sheared fragment carrying the barcode region')
    x=op('circularize',x,'Source intramolecular dsDNA circularization;heterogeneous products retained',S.CIRCULARIZATION,((ligase,R.CATALYST),),CircularizationGeometry.known('double-strand intramolecular ligation',statement='Published mainMethods specifies T4DNA ligase on preceding end-treated DNA;exact heterogeneous closure coordinates/unreacted molecules remain unassembled.'),state=circular_region)
    t5=inp('t5','T5exonuclease37C60min');x=op('t5_digest',x,'Digest accessible linear DNA;no complete purity assumed',S.DIGESTION,((t5,R.CATALYST),), state=circular_region);x=clean('circle_column',x,'Zymo column purification')
    covaris=inp('covaris','Covaris S2 to approximately 500 bp',K.CONDITION);x=op('circle_shear',x,'Fragment circular preparation',S.FRAGMENTATION,((covaris,R.CONDITION),), state=recovered_region)
    bead_stock=inp('streptavidin_stock','Source Dynabeads M-280 streptavidin',K.MOLECULAR)
    beads=clean('streptavidin_prepare',bead_stock,'Prewash Dynabeads in B&W buffer',kind=K.SELECTION)
    bound=g.product('bound','Retained biotin-DNA/bead complex',K.MOLECULAR,state=x.state);waste=g.product('unbound','UnboundDNA and source wash fractions',K.WASTE)
    g.react('capture','Source streptavidin capture and washes',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,waste));g.discard(waste,'Physical magnet/wash separation only;capture efficiency not predicted.')
    if variant.endswith('two_tube'):
        main=g.product('main_beads','Remaining approximately85% bead-bound fraction',K.MOLECULAR,state=bound.state);pair=g.product('pair_beads','Separate approximately15% bead-bound fraction',K.MOLECULAR)
        g.react('pair_split','Move15% beads to separate pairing tube',S.SPLIT,((bound,R.TEMPLATE),),(main,pair))
    else:main=bound;pair=None
    repair=inp('bead_repair_reagents','NEBNextEndRepair20C30min');main=op('bead_repair',main,'Bead-bound end repair',S.END_REPAIR,((repair,R.CATALYST),),state=main.state);main=clean('bead_repair_wash',main,'Magnet-retain beadDNA and wash')
    atail=inp('a_tail_reagents','Klenow exo− polymerase')
    datp=inp('a_tail_datp','Source dATP supply for bead-bound DNA',K.MOLECULAR)
    insert = Construct(rna_interval or [Segment('Unassigned bead-bound duplex interval', 'XXXXXXXX', placeholder=True)])
    tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=False),
                             label='Selected dA-tailed bead-bound DNA')
    main = op('a_tail', main, 'Bead-bound dA tailing', S.TAILING,
              ((atail,R.CATALYST),(datp,R.STRUCTURAL)), state=tailed)
    main = clean('a_tail_wash', main, 'Wash twice with B&W buffer and twice with EB')
    oligo3 = inp('oligo3_stock', 'Source Oligo 3', K.OLIGO, state=OL3)
    oligo4 = inp('oligo4_stock', 'Source phosphorylated Oligo 4', K.OLIGO, state=OL4)
    adapter_view = Scene()
    adapter_view.strand('Oligo 3', [Segment('Oligo 3 core', OL3.sequence[:-1]),
                                     Segment('Oligo 3 terminal T', OL3.sequence[-1:],
                                             note='Source phosphorothioate bond upstream of terminal T')])
    core_length = len(OL3.sequence) - 1
    adapter_view.anneal('Oligo 4', [Segment('Oligo 4 core', OL4.sequence[:core_length]),
                                     Segment('Oligo 4 unpaired arm', OL4.sequence[core_length:])],
                        to='Oligo 3', pair=('Oligo 4 core', 'Oligo 3 core'),
                        unpaired=('Oligo 4 unpaired arm',), mod5='p')
    adapter_view.overhang('Oligo 3', 'Oligo 3 terminal T', polarity='3-prime', owner='adapter')
    adapter34 = g.product('adapter34', 'Annealed Oligo 3 and Oligo 4 adapter', K.ADAPTER,
                          state=adapter_view)
    anneal_condition = inp('adapter34_conditions', 'Equimolar oligos in T4 ligase buffer; 95 °C for 2 min then cool over 30 min', K.CONDITION)
    g.react('anneal_adapter34', 'Anneal Oligo 3 and Oligo 4', S.HYBRIDIZATION,
            ((oligo3, R.TEMPLATE), (oligo4, R.STRUCTURAL), (anneal_condition, R.CONDITION)),
            (adapter34,))
    geometry = AdapterLigationGeometry.known(
        'cohesive', main.state, adapter34.state,
        statement='The S13 oligos form a 12-base core with a terminal 3′ dT compatible with the sample dA tail. '
                  'The complete sealed products remain unresolved.',
    )
    adapted_end = None
    if variant == 'dna_two_tube' or rna_interval:
        adapted_end = Scene()
        adapter_arm = Segment('Oligo 4 5′-phosphorylated arm', OL4.sequence, inferred=True)
        recipient = main.state.strands['top'].segs
        adapted_end.strand('Oligo 4-bearing strand', (*recipient, adapter_arm),
                           label='INFERRED — selected sealed Oligo 4 strand')
        adapted_end.junction('Oligo 4-bearing strand', recipient[-1].name, adapter_arm.name,
                            'Ligation of the fragment 3′ dA to the Oligo 4 5′ phosphate')
        adapted_end.strand('other species', [Segment('Other ligation states', '[unassembled]',
                                                    placeholder=True)])
    main = ligate('main_ligation', main, adapter34, 'Ligate Oligo 3 and Oligo 4 at room temperature for 15 min',
                  geometry=geometry, state=adapted_end)
    main = clean('main_ligation_wash', main, 'Magnet-retain bead DNA and wash')
    five=inp('oligo5','Source mainPCRindex primer;index6 not assigned',K.OLIGO,state=index_primer())
    six_order = Construct([Segment('Oligo 6 order', OL6.sequence)], name=OL6.name)
    six = g.input('oligo6', 'Source Oligo 6 with terminal PS bond', K.OLIGO,
                  state=OL6.as_scene(), chemical_state=six_order)
    primers=(five,six)
    if variant.endswith('single_tube'):
        ten=inp('oligo10','Additional source single-tube pairing primerOligo10',K.OLIGO,state=OL10);primers+=(ten,)
    indexed_duplex = Scene.duplex(
        [Segment('Amplified DNA interval with unassigned termini', 'XXXXXXXX', placeholder=True)],
        label='Selected main library duplex',
    )
    primer_geometry = None
    if rna_interval:
        primer_geometry = StrandPCRGeometry(
            main.state,
            (PCRStrandContact('Oligo 4-bearing strand', six.id, six_order, len(TSO13_READ_SITE)),),
            'INFERRED — Oligo 6 contacts the internal Oligo 13 tract and copies toward the '
            'adjacent molecule barcode. The complete reciprocal PCR product remains open.',
        )
        founder, = primer_geometry.bindings()
        indexed_duplex.strand('selected first extension', founder.product().segments,
                              label='INFERRED — Oligo 6-founded copy retaining the Oligo 13 barcode')
    elif adapted_end is not None:
        primer_geometry = StrandPCRGeometry(
            main.state, (PCRStrandContact('Oligo 4-bearing strand', five.id, five.state,
                                          len(OL4.sequence)),),
            'INFERRED — the Oligo 5 terminal arm pairs to Oligo 4 on the bead-washed '
            'selected ligation product. The reciprocal native site remains unassigned.')
        founder, = primer_geometry.bindings()
        indexed_duplex.strand('selected first extension', founder.product().segments,
                              label='INFERRED — Oligo 5-founded regional copy')
    main = pcr('main_pcr', main, primers, 'Source 18-cycle main library PCR',
               state=indexed_duplex, geometry=primer_geometry)
    main=clean('main_release',main,'Retain PCR supernatant;discard beads')
    main=clean('main_size',main,'Source0.7×AMPure OR500–900bpgel recovery;selection alternative not merged')
    def library_allocations(key, stock, size_method):
        size = g.product(key+'_size_sample', 'Analytical sample for fragment sizing', K.QC,
                         state=stock.state)
        quant = g.product(key+'_quant_sample', 'Analytical sample for cluster-forming DNA qPCR', K.QC,
                          state=stock.state)
        loading = g.product(key+'_loading', 'Source contribution to the sequencing run', K.LIBRARY,
                            state=stock.state)
        rest = g.product(key+'_stock', 'Untransferred library material, if any', K.LIBRARY,
                         state=stock.state)
        g.react(key+'_allocate', 'Allocate separate sample material for sizing, qPCR and sequencing',
                S.SPLIT, ((stock, R.TEMPLATE),), (size, quant, loading, rest))
        for sample, method, label in (
            (size, size_method, 'Fragment size distribution'),
            (quant, 'qPCR', 'Estimated concentration of cluster-forming DNA'),
        ):
            instrument = g.input(sample.id+'_method', method, K.CONDITION)
            result = g.product(sample.id+'_result', label, K.QC)
            g.react(sample.id+'_assay', 'Measure '+label.lower(), S.GENERIC,
                    ((sample, R.TEMPLATE), (instrument, R.CONDITION)), (result,),
                    changes_molecule=False, source=SOURCE)
            g.mark_terminal(Terminal(result.id, Disposition.QC, 'Result from a separate analytical sample.'))
            g.declare_reviewed_scope((instrument.id, sample.id+'_assay'), SOURCE)
        g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'Untransferred library stock.'))
        return loading

    main = library_allocations('main', main, 'Agilent Bioanalyzer')
    if pair is not None:
        sap=inp('sapi','SapI37C1h');pair=op('pair_sapi',pair,'Separate pairing tube SapI digest',S.DIGESTION,((sap,R.CATALYST),));pair=clean('pair_sapi_wash',pair,'Magnet-retain beadDNA and wash')
        oligo7 = inp('oligo7_stock', 'Source Oligo 7', K.OLIGO, state=OL7)
        oligo8 = inp('oligo8_stock', 'Source phosphorylated Oligo 8', K.OLIGO, state=OL8)
        pair_adapter = Scene()
        pair_adapter.strand('Oligo 7', [Segment('Oligo 7 arm', OL7.sequence[:-8]),
                                         Segment('Oligo 7 core', OL7.sequence[-8:])])
        pair_adapter.anneal(
            'Oligo 8', [Segment('Oligo 8 ATC tip', OL8.sequence[:3],
                                note='Source phosphorothioate bond after the first base'),
                        Segment('Oligo 8 core', OL8.sequence[3:11]),
                        Segment('Oligo 8 arm', OL8.sequence[11:])],
            to='Oligo 7', pair=('Oligo 8 core', 'Oligo 7 core'),
            unpaired=('Oligo 8 ATC tip', 'Oligo 8 arm'), mod5='p',
        )
        pair_adapter.overhang('Oligo 8', 'Oligo 8 ATC tip', polarity='5-prime', owner='adapter')
        adapter78 = g.product('adapter78', 'Annealed Oligo 7 and Oligo 8 pairing adapter',
                              K.ADAPTER, state=pair_adapter)
        cond78 = inp('adapter78_conditions', 'Equimolar oligos in T4 ligase buffer; 95 °C for 2 min then cool over 30 min', K.CONDITION)
        g.react('anneal_adapter78', 'Anneal Oligo 7 and Oligo 8', S.HYBRIDIZATION,
                ((oligo7, R.TEMPLATE), (oligo8, R.STRUCTURAL), (cond78, R.CONDITION)),
                (adapter78,))
        geometry78 = AdapterLigationGeometry.known(
            'cohesive', pair_adapter,
            statement='The printed adapter has an eight-base core and a 5′ ATC tip. '
                      'The native SapI substrate register and sealed junction remain unresolved.',
        )
        pair = ligate('pair_ligation', pair, adapter78, 'Ligate pairing adapter at 4 °C then 20 °C',
                      geometry=geometry78)
        pair = clean('pair_ligation_wash', pair, 'Magnet-retain bead DNA and wash')
        nine=inp('oligo9','Pairing index primer uses a DIFFERENT source6base index from Oligo5;terminalPS bond',K.OLIGO,state=IndexedPrimer(index_primer(True),(len(index_primer(True))-2,)))
        pair=pcr('pair_pcr',pair,(six,nine),'Pairing18cyclelcPCR')
        pair=clean('pair_release',pair,'Retain pairingPCR supernatant;discard beads');pair=clean('pair_size',pair,'1.8×AMPure pairing-library cleanup')
        pair = library_allocations('pair', pair, 'Agarose gel electrophoresis and Agilent Bioanalyzer')
        mixed = g.product('run_pool', 'Main and pairing libraries in the reported sequencing pool',
                          K.LIBRARY, state=main.state)
        g.react('run_pooling','Mix pairing and main libraries at source1–5% pairing abundance',S.POOL,((main,R.TEMPLATE),(pair,R.TEMPLATE)),(mixed,));main=mixed
    limitation = (LIMIT + ' The paper reports standard MiSeq, NextSeq and HiSeq primer mixtures. '
                  'Exact platform assignment, occupied contacts and read cycles remain open here. '
                  'The reported MG1655 150 × 150 acquisition applies to its single-tube example.')
    if not variant.startswith('rna'):
        limitation += (' For the genomic sample, the read-processing Methods describe trimming, '
                       'merging overlapping mates, sorting the reads by molecule barcode and '
                       'assembling each barcode group independently.')
    if variant.startswith('rna'):
        limitation = (LIMIT + ' For native human HCT 116 and C3A transcripts, the modified '
                      'Smart-seq2 preparation enters the downstream workflow at library '
                      'quantification. The paper does not assign that arm a specific platform '
                      'or read cycle count in its mRNA preparation section.')
    if variant.startswith('rna'):
        g.sequence(main, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_uses={'Read 1': 'First mate of the HCT 116 main transcript-fragment library.',
                       'Read 2': 'Second mate of the HCT 116 main transcript-fragment library.'},
            limitation=limitation + ' The authors’ HCT116 makefile uses both main-library '
                       'mates and Read 1 from the separate barcode-pairing library.',
        ))
    else:
        g.sequence(main, SequencingPlan(acquisition='unspecified', limitation=limitation))
    g.declare_reviewed_scope(COMMON_TARGETS, SOURCE)
    g.declare_reviewed_scope(RNA_TARGETS if variant.startswith('rna') else DNA_TARGETS, SOURCE)
    if pair is not None:
        g.declare_reviewed_scope(PAIR_TARGETS, SOURCE)
    else:
        g.declare_reviewed_scope(('oligo10', 'main_loading'), SOURCE)
    g.add_source_item(SourceItem('unassembled_source',
                                 'Remaining source/variant and exact polymer/read assembly', LIMIT))
    return g


# Published Methods 184–189: common bottleneck through main limited-cycle PCR.
COMMON_TARGETS = tuple("""
    oligo2 molecule_bottleneck long_pcr_split long_pcr_polymerase long_pcr long_pcr_pool
    long_pcr_gel_selection long_pcr_gel user user_digest fragmentase fragmentase_bsa
    random_break edta stop_fragmentase fragment_cleanup_selection fragment_cleanup
    ecoli_ligase nick_repair biotin_fill_reagents biotin_dctp biotin_fill remaining_dntps
    complete_fill fill_cleanup_selection fill_cleanup circle_ligase circularize t5 t5_digest
    circle_column_selection circle_column covaris circle_shear streptavidin_stock
    streptavidin_prepare_selection streptavidin_prepare capture
    bead_repair_reagents bead_repair bead_repair_wash_selection bead_repair_wash a_tail_reagents
    a_tail_datp a_tail a_tail_wash_selection a_tail_wash oligo3_stock oligo4_stock adapter34_conditions anneal_adapter34 adapter34 main_ligation_ligase
    main_ligation main_ligation_wash_selection main_ligation_wash oligo5 oligo6
    main_pcr_polymerase main_pcr main_release_selection main_release main_size_selection main_size
    main_allocate
""".split()) + tuple(f'long_pcr_{i}' for i in range(1, 8))
# One source genomic front end and the separate explicitly scoped RNA handoff.
DNA_TARGETS = tuple("""
    dna gtube input_shear input_end_repair input_repair input_column_selection input_column
    dt_tail_reagents dt_tail_dttp dt_tail_pnk dt_tail oligo1 adapter_extension adapter_dntps
    barcode_anneal_conditions anneal_barcode_adapter make_adapter barcode_ligation_ligase barcode_ligation barcoded_recovery_selection barcoded_recovery
""".split())
RNA_TARGETS = ('rna', 'rt12', 'tso13', 'rt_reagents', 'rna_front')
# Published Methods 191–193: separate barcode-pairing tube.
PAIR_TARGETS = tuple("""
    pair_split sapi pair_sapi pair_sapi_wash_selection pair_sapi_wash oligo7_stock oligo8_stock adapter78_conditions anneal_adapter78 adapter78
    pair_ligation_ligase pair_ligation pair_ligation_wash_selection pair_ligation_wash
    oligo9 pair_pcr_polymerase pair_pcr pair_release_selection pair_release pair_size_selection
    pair_size pair_allocate run_pooling run_pool
""".split())


def protocol_graph():return variant_graph('rna_two_tube')

def render_page():
    rna = protocol_graph()
    plan = rna.sequencing['run_pool']
    start = rna.materials['rna']
    workflow = Workflow(MolecularState('Human HCT 116 mRNA', tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('rna_first_copy', 'Copy human mRNA from the barcoded oligo-dT primer',
         'Oligo 12 contributes a 16-base molecule barcode to the first strand.'),
        ('rna_front_product', 'Copy the second barcode during template switching',
         'Oligo 13 contributes its barcode and an internal priming region at the other end.'),
        ('long_pcr_product', 'Amplify the cDNA from its primer-derived ends',
         'The inferred Oligo 2-founded copy retains both original barcode intervals.'),
        ('circularize_product', 'Circularize the end-treated DNA',
         'One selected interval retains the Oligo 13 barcode and its adjacent internal priming site. '
         'Exact fragmentation and closure positions remain open.'),
        ('bound', 'Retain the tagged fragment after shearing',
         'Streptavidin captures fragments with biotin introduced during end repair.'),
        ('main_ligation_product', 'Attach an asymmetric adapter to the main-library fraction',
         'The selected adapted strand still carries the internal Oligo 13 region.'),
        ('main_loading', 'Copy the retained barcode into the main sequencing library',
         'Oligo 6 primes from the internal region. The separately indexed pairing library follows its own route.'),
    ):
        output = rna.materials[key]
        workflow.react(action, output.state.rows(), name=action, note=note)
    parts = [
        head(TITLE), '<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p><a href="01_stapleton.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(read_spec(read, None, plan.read_uses[read], 'extract_then_include')
                              for read in plan.acquired_roles),
                        'Selected HCT 116 mRNA preparation. The authors’ makefile uses both '
                        'main-library mates and Read 1 of the pairing library.'),
        '<p>The main library supplies short transcript-fragment reads. The separately indexed '
        'pairing library reports the two end barcodes on the same starting molecule. Software '
        'uses those barcode links to build synthetic transcript reads. Acquisition cycles '
        'and native primer contacts remain open.</p>',
        '<h2>From barcoded human cDNA to the main library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full human cDNA library and barcode pairing</summary>',
        sequencing_limitation(rna.sequencing['run_pool']),
        workflow_panel(workflow_from_protocol_graph(rna, 'run_pool')),
        workflow_panel(workflow_from_protocol_graph(rna, 'pair_loading', stop_steps={'pair_split'}),
                       reference=True), '</details>',
    ]
    for variant, label in (
        ('dna_two_tube', 'Genomic DNA, two-tube barcode pairing'),
        ('dna_single_tube', 'Genomic DNA, single-tube barcode pairing'),
    ):
        graph = variant_graph(variant)
        endpoint = 'run_pool' if variant.endswith('two_tube') else 'main_loading'
        parts.extend((
            f'<details><summary>{label}</summary>',
            workflow_panel(workflow_from_protocol_graph(graph, endpoint)),
            '<details><summary>Analytical estimate of doubly barcoded molecules</summary>',
            workflow_panel(workflow_from_protocol_graph(
                graph, 'complexity_result', stop_steps={'reserve_complexity_sample'}), reference=True),
            '</details></details>',
        ))
    parts.append('</main>')
    return '\n'.join(parts)


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=variant_graph('dna_two_tube');single=variant_graph('dna_single_tube');rna=protocol_graph()
    c('Allvariants private',any(x.publishable for x in (g,single,rna)),False)
    c('No false completion marker','data-protocol-complete=' in render_page(),False)
    c('Initialsingle-primerPCR inputcount',len([x for x in g.steps['long_pcr'].inputs if x.role==R.STRUCTURAL]),1)
    c('LongAmp pool receives eight independently produced PCR products',
      len({g.producer_of(p.material).id for p in g.steps['long_pcr_pool'].inputs}), 8)
    c('Sequencing pool uses the separately allocated library contributions',
      tuple(p.material for p in g.steps['run_pooling'].inputs), ('main_loading', 'pair_loading'))
    c('USER precedes fragmentation',g.steps['random_break'].inputs[0].material,'user_digest_product')
    c('OtherdNTPs added after initial biotin-dCTP treatment',g.steps['complete_fill'].inputs[0].material,'biotin_fill_product')
    c('Pairing aliquot before main repair',g.steps['bead_repair'].inputs[0].material,'main_beads')
    c('Single-tube has no invented15% split','pair_split' in single.steps,False)
    c('Single-tube retains both source adapter sequence variants',len(single.materials['oligo1'].state.strands),2)
    c('RNA cDNA enters common library quantification',rna.steps['reserve_complexity_sample'].inputs[0].material,'rna_front_product')
    tso_state=rna.materials['tso13'].state.source_physical_oligo
    c('RNA TSO retains twoRNA and oneLNA residues',(len(tso_state.ribo),len(tso_state.lna)),(2,1))
    main_template = rna.materials['main_ligation_wash_kept'].state
    expected_contact, = rna.steps['main_pcr'].geometry.bindings()
    copied_barcode = [p for p in rna.materials['main_loading'].state.strands['selected first extension'].segs
                      if p.feature and p.feature.id == 'stapleton.tso_barcode']
    c('Oligo 6 copies the retained barcode from the actual washed input',
      (rna.steps['main_pcr'].geometry.template is main_template,
       expected_contact.anneal_nt, [len(part) for part in copied_barcode]),
      (True, len(TSO13_READ_SITE), [16]))
    p=sources_root()/Path(__file__).resolve().parents[1].name/TABLE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for o in (PRIMER2,OL3,OL4,OL6,OL7,OL8,OL10,RT12,TSO13):c('PublishedS13physicaloligo '+o.name,o.source_notation.upper() in source,True)
        import re
        definition=re.search(r'INDEX=([1-9][0-9]*)-BASEILLUMINATRUSEQSMALLRNAMULTIPLEXINGINDEXSEQUENCE',source)
        width=int(definition.group(1)) if definition else None
        for pair in (False,True):
            model_width=len(next(s.top for s in index_primer(pair).segments if s.feature is not None))
            c('Actual model index width matches printed S13 definition '+str(pair),model_width,width)
    else:c.skip('S13transcriptions','External original unavailable')
    c('Added dGTP/dTTP/dATP are physical nucleotide supply',(g.materials['remaining_dntps'].kind,next(p.role for p in g.steps['complete_fill'].inputs if p.material=='remaining_dntps')),(K.MOLECULAR,R.STRUCTURAL))
    c.report()
