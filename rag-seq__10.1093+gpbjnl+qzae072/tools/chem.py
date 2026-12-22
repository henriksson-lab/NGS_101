"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,revcomp,feature,complement_segments
from protocol_graph import DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_model import role
from illumina import P5,P7,TRUSEQ_READ1
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',state=None,chemical_state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,chemical_state=chemical_state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self, key, label, *, recovered_state=None):
        state = self.x.state if recovered_state is None else recovered_state
        y = self.g.product(key + '_kept', 'Recovered source fraction; carryover unassigned',
                           K.MOLECULAR, state=state)
        w = self.g.product(key + '_waste', 'Actual excluded workup fraction', K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock, amount/fate unassigned',qc=False):
        y=self.g.product(key+'_selected',kept,K.MOLECULAR,state=self.x.state,chemical_state=self.x.chemical_state);r=self.g.product(key+'_remainder',rest,K.MOLECULAR,state=self.x.state,chemical_state=self.x.chemical_state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
    def pcr(self,key,label,forward,reverse,*,first_copy=None,water_volume=None,**kw):
        # Source one bulk preparation: produced components are copresent, not physical fractions.
        chemicals=kw.pop('primer_chemicals',{})
        stock=self.g.input(key+'_stock','Actual source prepared PCR reagent stock; quantitative internal recipe specified in step, components same tube',K.MOLECULAR)
        specs=[('f',K.OLIGO,forward,R.STRUCTURAL),('r',K.OLIGO,reverse,R.STRUCTURAL),('enzyme',K.CATALYST,None,R.CATALYST),('nt',K.MOLECULAR,None,R.STRUCTURAL),('buffer',K.CONDITION,None,R.CONDITION)]
        out=[];ins=[]
        for suffix,kind,state,role in specs:
            z=self.g.product(key+'_'+suffix,'Same prepared PCR stock '+suffix,kind,state=state,chemical_state=chemicals.get(suffix));out.append(z);ins.append((z,role))
        if water_volume is not None:
            water = self.g.product(key + '_water', f'{water_volume} µL nuclease-free water in this mix',
                                   K.CONDITION)
            out.append(water)
            ins.append((water, R.CONDITION))
        self.g.react(key+'_components','Copresent components of ONE source PCR stock, not extra additions',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False)
        geometry=PCRGeometry.unavailable(self.x.state or unknown_scene(),reason='Whole occupied primer landing and heterogeneous amplicon products unassembled; source exact primers retained where assigned.')
        if first_copy is not None:
            copy=first_copy.product('Representative P7-initiated complement')
            paired=self.g.product(key+'_paired','Inferred locally paired molecule after the first P7 copy',
                                  K.MOLECULAR,state=first_copy.template,chemical_state=copy,inferred=True)
            carried = tuple(
                (self.g.product(part.id + '_carried', part.label + ' retained in the same PCR tube',
                                part.kind, state=part.state, chemical_state=part.chemical_state), role)
                for part, role in ins
            )
            self.g.react(key+'_first_copy','INFERRED — P7-mediated first copy exposes complementary P5',
                         S.EXTENSION, ((self.x, R.TEMPLATE), *ins),
                         (paired, *(part for part, _ in carried)),geometry=first_copy)
            ins = carried
            self.x=paired
            geometry=PCRGeometry.exact(
                first_copy.template,PCRPrimer('P5',FINAL_P5,len(FINAL_P5)),
                PCRPrimer('indexed P7',first_copy.primer.top(),first_copy.anneal_nt),
                statement='Footprints on the representative paired region created within this PCR. '
                          'The P7 index and flow-cell arm are the 5′ primer tail.')
            kw['state']=Construct(complement_segments(list(copy)),name='Inferred primer-derived RAG-seq library')
        return self.op(key,label,S.PCR,ins,geometry=geometry,**kw)


def primer_contact_view(library, primer, label):
    hit = sp.locate(library, primer)
    if hit is None or hit.strand != 'bottom':
        raise ValueError(f'{primer.name} no longer lands on the expected library strand')
    paired = Segment('Derived template contact', revcomp(primer.seq[hit.free5:]), inferred=True)
    oligo = Segment('Reference primer footprint', primer.seq[hit.free5:], inferred=True)
    scene = Scene()
    scene.strand('template', (paired,), label='Library template interval', mod5='…', mod3='…')
    scene.anneal('primer', (oligo,), to='template', pair=(oligo.name, paired.name),
                 label=label, mod5='…' if hit.free5 else '')
    return scene


def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('whole source preparation unassembled','[unassembled]',placeholder=True)]);return s

def oligo(seq,name='whole source oligo',mod5=None,mod3=None):
    import re
    parts=[Segment(name+' '+str(i),part,placeholder=bool(re.search('[NRYKMSWBDHV]',part))) for i,part in enumerate(re.split('([NRYKMSWBDHV]+)',seq)) if part]
    s=Scene();s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s

from nextera import ME,ME_RC
NSR='TCCGATCTGA'+'N'*7
CUSTOM_P5=TRUSEQ_READ1[-23:]+'CT'
OLIGODT=CUSTOM_P5+'T'*30+'VN'
T7_CUSTOM='GATCACTAATACGACTCACTATAGGGTCTCG'
T7_ME=T7_CUSTOM+'TGGGCTCGG'+ME
FINAL_P5=P5+TRUSEQ_READ1[4:]+'CT'
P7_FOOTPRINT='GTCTCGTGGGCTCGGAGATGT'
FINAL_P7=P7+'N'*8+P7_FOOTPRINT


def ivt_reference(*, primed=False):
    p5_contact = Segment('RNA contact for the P5 primer',
                         revcomp(CUSTOM_P5).replace('T', 'U'), inferred=True)
    transcript = Scene()
    transcript.strand('RNA', [
        Segment('T7-proximal RNA interval', P7_FOOTPRINT.replace('T', 'U'), inferred=True),
        role('RNA-derived insert and unassigned flanking sequences'),
        p5_contact,
    ], label='INFERRED — selected IVT RNA regions')
    if primed:
        arm = Segment('P5 terminal priming arm', CUSTOM_P5, inferred=True)
        tail = Segment('P5 unpaired 5′ tail', FINAL_P5[:-len(CUSTOM_P5)], inferred=True)
        if not FINAL_P5.endswith(CUSTOM_P5):
            raise ValueError('The Table S2 RT primer must end with the custom P5 arm')
        transcript.anneal('P5', [tail, arm], to='RNA',
                          pair=(arm.name, p5_contact.name), unpaired=(tail.name,))
    return transcript


def rt2_reference():
    if P7_FOOTPRINT not in T7_ME:
        raise ValueError('The P7 site must lie downstream of the T7 start in the transferred arm')
    return Construct([
        Segment('RT-incorporated full P5 primer',FINAL_P5,inferred=True),
        Segment('RNA-derived insert and remaining adapter tract; span schematic',
                'N' * 16, placeholder=True, inferred=True),
        Segment('copy of the T7-proximal adapter footprint',revcomp(P7_FOOTPRINT),inferred=True),
    ],name='Representative second RT cDNA')

SOURCE_ORDERINGS={'NSR':NSR,'oligodT':CUSTOM_P5+'T30VN','MErev':'/Phos/'+ME_RC,'T7ME':T7_ME,'customP5':CUSTOM_P5,'T7custom':T7_CUSTOM,'P5':FINAL_P5,'P7':FINAL_P7}
AUTHORITY='Published RAG mainPMC11658833Methods198/214–240, originalTableS2wholeoligos andTableS3guides. Selected3.0single-cell branch, not earlier1/2 orSmart3 comparator.'
def nsr_scene():
    s=Scene();s.strand('nsr',[Segment('source adapter portion','TCCGATCTGA'),Segment('source preceding N','N',placeholder=True,note='Source one N before six-underlined NSR positions; purpose unassigned'),Segment('source NSR six-class window','N'*6,placeholder=True,note='Source underlined non-rRNA priming classes; actual selected pool members unassembled, not a UMI')]);return s

def index_scene():
    s=Scene();s.strand('primer',[Segment('P7',P7),Segment('sample index','N'*8,placeholder=True,feature=feature('rag.i7','sample_index','unknown')),Segment('source right body',P7_FOOTPRINT)]);return s

def loaded_duplex():
    s=Scene();s.strand('top',[Segment('source T7 tail',T7_ME[:-len(ME)]),Segment('source ME',ME)])
    s.anneal('bottom',[Segment('source ME reverse',ME_RC)],to='top',pair=('source ME reverse','source ME'),mod5='P');return s

def protocol_graph():
    b=B('RAG-seq3.0 selected single-cell preparation',AUTHORITY,'Actual isolated selected cell transferred fromPBS/1%BSA; upstream dissociation outside graph',K.BIOLOGICAL);g=b.g
    # Independent loaded stock factory; not a second addition at tagmentation.
    a=g.input('tn5_upper','Source wholeT7-Tn5-MEB',K.OLIGO,state=oligo(T7_ME));r=g.input('tn5_lower','Source5PwholeMErev',K.OLIGO,state=oligo(ME_RC,mod5='P'),chemical_state={'source_ordering':'/Phos/'+ME_RC})
    pair=g.product('tn5_pair','Source annealed19bpMEpair',K.ADAPTER,state=loaded_duplex())
    g.react('tn5_anneal','Sourceequal100uM strands/annealingbuffer94C5min then1Cmin to10C',S.HYBRIDIZATION,((a,R.TEMPLATE),(r,R.STRUCTURAL),b.cond('annealbuffer','Source10mMTris/10mMNaCl')),(pair,))
    stock=g.product('loaded_tn5_stock','Source assembled Tn5 stock, loading formulation/stoichiometry/unbound classes unassembled',K.MOLECULAR)
    g.react('load_tn5','Source transposome loading delegates cited predecessor53; selected original loading unassembled',S.MAGIC,((pair,R.TEMPLATE),b.cat('tn5_enzyme','Actual Tn5 enzyme loading preparation, formulation unassembled')),(stock,),reason='Source loading positive; Picelli et al. 2014 supports the delegated transposome assembly; RAG-seq defines its own T7-Tn5B adapter. Exact loaded composition and hybrid product geometry remain open.')
    prior=b.x;b.x=stock;ta=b.aliquot('tn5_input','Source1ulselectedloadedtransposome','Actual1ulloadedtransposome','UntransferredloadedTn5stock, amount/fateunassigned');b.x=prior
    b.op('lysis','Source2ulTriton/RiboLock4U/DNaseI.4Ubuffer20C30min',inputs=(b.cat('dnase','Source.4UDNaseI'),b.cat('lysis_inhibitor','Source4URiboLock'),b.cond('lysis_buffer','Source2ul.5%Triton/1xDNasebuffer')))
    b.op('pk','Source1ul.12UulthermolabilePK25C30min/55C10min',S.DEPROTEINIZATION,(b.cat('pk_enzyme','Source.12UthermolabileProteinaseK'),b.cond('pk_program','Source25C30min then55C10min')))
    nsr=g.input('nsr','Source50pmolNSRclass',K.OLIGO,state=nsr_scene(),chemical_state={'source_ordering':NSR,'underlined_positions_one_based':(12,13,14,15,16,17),'meaning':'priming sequence class, not molecule UMI'})
    dt=g.input('oligodt','Source5fmolP5oligodT',K.OLIGO,state=oligo(OLIGODT),chemical_state={'source_ordering':SOURCE_ORDERINGS['oligodT']})
    b.op('rt_prepare','SourceRNA72C3min/ice withNSR/oligodT/dNTP',S.THERMAL_TREATMENT,((nsr,R.STRUCTURAL),(dt,R.STRUCTURAL),b.stock('rt_nt','Source.8ul25mMdNTP pool, total/perbase convention unassigned'),b.cond('rt_denature','Source72C3min/ice')))
    template=g.product('rt_template','Same preparedRNA/template component',K.MOLECULAR);n=g.product('retained_nsr','Same-tube retainedNSR component',K.OLIGO,state=nsr_scene());d=g.product('retained_dt','Same-tube retainedoligodTcomponent',K.OLIGO,state=oligo(OLIGODT))
    g.react('rt_components','Copresent preparedRNA and primers, not physical fractions or fresh primeradditions',S.GENERIC,((b.x,R.TEMPLATE),),(template,n,d),changes_molecule=False);b.x=template
    b.op('rt','SourceMaxima100U/5ulRTmix25C5/37C15/40C90/70C15min',S.REVERSE_TRANSCRIPTION,((n,R.STRUCTURAL),(d,R.STRUCTURAL),b.cat('maxima','Source100UMaximaHMinus'),b.cat('rt_inhibitor','Source10URiboLock'),b.cond('rt_buffer','Source2ul5xRTbuffer/2ul5Mbetaine/.25ulwater')))
    b.op('tagment','Source10ultagmentmix55C30min',inputs=((ta,R.STRUCTURAL),b.stock('tag_atp','ActualATPcomponent of4ul5xTDsource4.25mM descriptor'),b.cond('td','SameTD50mMTris/25mMMg/50%DMF/PEG4.5ul40%/.5ulwater')),product='Source tagmented RNA/cDNA mixture plus intact/off-target/free stocks; strand transfers and products unassembled')
    b.op('sds_stop','Source1ul.4%SDS55C7min',S.QUENCHING,(b.cond('sds','Source1ul.4%SDS'),))
    gapfill_view = Scene()
    gapfill_view.strand("preamp precursor", [role("gap-filled tagmented cDNA; native ends unresolved")])
    gap_source = 'Published RAG-seq 3.0 Methods, Tagmentation and preamplification'
    gap_mix = g.input('gap_q5', 'Q5 High-Fidelity Master Mix (M0494L) for gap filling',
                      K.MOLECULAR, source=gap_source)
    gap_enzyme = g.product('gap_q5_enzyme', 'Polymerase contribution in the gap-fill mix', K.CATALYST)
    gap_nts = g.product('gap_q5_nts', 'Nucleotide contribution in the gap-fill mix', K.MOLECULAR)
    g.react('gap_mix_components', 'Identify the co-present gap-fill mix components',
            S.GENERIC, ((gap_mix, R.TEMPLATE),), (gap_enzyme, gap_nts),
            changes_molecule=False, source=gap_source)
    b.op('gapfill', 'Fill gaps and extend the tagmented fragments',
         S.EXTENSION, (b.cat('bst', 'Separate Bst 3.0 DNA polymerase (M0374M) addition'),
                       (gap_enzyme, R.CATALYST), (gap_nts, R.STRUCTURAL)),
         state=gapfill_view, source=gap_source,
         reason='The Methods name the two preparations. Occupied polymerization footprints remain open.')
    b.op('finish_gapfill', 'Terminate the gap-fill reaction before adding the preamplification mix',
         S.THERMAL_TREATMENT, (b.cond('gap_stop', 'Source 80 °C for 5 minutes'),),
         state=b.x.state, source=gap_source, changes_molecule=False)
    g.declare_reviewed_scope(('gap_mix_components', 'gap_stop', 'finish_gapfill'), gap_source)
    b.pcr('preamp','Sourcefresh3ul2xQ5/4.5pmoleachT7customB+customP5;2low40+2at60+n11singlecell, incrementalextension',oligo(T7_CUSTOM),oligo(CUSTOM_P5))
    # Source guides are a prepared pool; guide-target-only table does not specify complete sgRNA.
    guides=g.input('guide_pool','Actualequal-pooledT7IVTsgRNAstocks forTableS3 27rRNA targets; whole scaffolds/provenance intermediates unassembled',K.OLIGO)
    rn=g.product('dash_rnp','Source Cas9/sgRNAprecomplex, target occupancy and free components unassigned',K.MOLECULAR)
    g.react('dash_assemble','SourceCas9:sgRNA1:2buffer3.137C15min',S.BINDING,((guides,R.TEMPLATE),b.stock('cas9','ActualsourceCas9proteinbindingstock'),b.cond('dash_buffer','Source1xbuffer3.1')),(rn,))
    prior=b.x;b.x=rn;rnp=b.aliquot('dash_input','Source5ulRNPmix selected','Actual5ulRNPmix','UntransferredRNPmix stock');b.x=prior
    b.aliquot('dash_dna','Source50ulPCRproductsselected, otherpreparedPCRvolumeunassigned','Actual50ulPCRproducts','Untransferredpreampstock, amount/fateunassigned')
    b.op('dash','Source5ulRNP+50ulPCR37C2h',inputs=((rnp,R.STRUCTURAL),),product='Source DASH-cleaved and surviving DNA classes, not guaranteed zero rRNA')
    b.op('dash_pk','Source1ulthermolabilePK37C15min/55C10min',S.DEPROTEINIZATION,(b.cat('dash_pk_stock','Source1ulthermolabileProteinaseK'),))
    b.clean('dash_cleanup','Source1xAMPure/elute5ul; RETAINbeads in tube forIVT')
    ivt_mixture = ivt_reference()
    ivt_mixture.strand('parental DNA', [role('Promoter-bearing PCR DNA')],
                       label='Parental DNA remains during IVT')
    b.op('ivt','INFERRED — selected IVT RNA from the source T7 reaction',S.TRANSCRIPTION,(b.cat('t7','Source1ul50UulT7RNApolymerase'),b.cat('yipp','Source.5ul.1UulYIPP'),b.cat('ivt_inhib','Source.5ulRNaseinhibitor'),b.stock('ivt_nt','Source2ul10mMNTPpool'),b.cond('ivt_buf','Source1ul10xIVTbuffer; 37 °C 10–16 h')),product='SourceIVTRNA plus retainedDNA/beads/freeNTPs/enzymes, products/yieldunassembled',state=ivt_mixture)
    b.clean('rna_cleanup', 'Sourceadd45ul10mMTris to55ultotal then55ulHXP20%PEG/2.5MNaCl; eluteRNA11ul',
            recovered_state=ivt_reference())
    b.op('rt2_prepare','INFERRED — anneal P5 before second RT',S.THERMAL_TREATMENT,(b.stock('rt2_nt','Source1ul10mMdNTP'),b.stock('rt2_primer','Source1ul10uMwholeP5primer',K.OLIGO,state=oligo(FINAL_P5)),b.cond('rt2_anneal','Source11 µL RNA at 65 °C for 5 min, then ice for at least 2 min')),state=ivt_reference(primed=True))
    tmp=g.product('rt2_template','Same-tube preparedRNAtemplate',K.MOLECULAR,state=b.x.state);pr=g.product('rt2_retained_primer','Same-tube retainedP5primer',K.OLIGO,state=oligo(FINAL_P5));g.react('rt2_components','CopresentRNA and retained externalprimer, not fractions',S.GENERIC,((b.x,R.TEMPLATE),),(tmp,pr),changes_molecule=False);b.x=tmp
    native=rt2_reference()
    native_scene=Scene()
    native_scene.strand('cDNA',list(native))
    b.op('rt2','SourceSSIII200U25C5min50C1h70C15min',S.REVERSE_TRANSCRIPTION,((pr,R.STRUCTURAL),b.cat('ssiii','Source1ul200UulSSIII'),b.cat('rt2_inhib','Source1ulRNaseinhibitor'),b.cond('rt2_buffer','Source4ul5xbuffer+1ulwater')),state=native_scene,chemical_state=native)
    b.aliquot('final_template','Selectsource10ulRTcDNA from20ultotal','Actual10ulRTcDNA','Untransferred10ulRTcDNA')
    p7_scene=index_scene()
    p7_primer=Construct(list(p7_scene.strands['primer'].segs),name='Table S2 indexed P7 primer family')
    first_copy=PrimerExtension(
        native,p7_primer,len(P7_FOOTPRINT),
        'Conditional first P7 extension on a full-length local RT copy of the T7-proximal adapter arm.')
    b.pcr('final_pcr','INFERRED — amplify the paired region in the source 3–5-cycle indexing PCR',
          oligo(FINAL_P5), p7_scene, first_copy=first_copy, water_volume=14,
          primer_chemicals={'r': p7_primer})
    b.clean('final_cleanup','Source.8xAMPure/elute20ulTE')
    acquisition_source = 'Published RAG-seq 3.0 Methods, PMC11658833 line 232'
    qc_sample = g.product('qubit_selected', 'Library aliquot for Qubit 3.0', K.QC, state=b.x.state)
    retained = g.product('qubit_remainder', 'Library retained for acquisition', K.MOLECULAR,
                         state=b.x.state)
    g.react('qubit', 'Allocate the purified library for quantification and acquisition', S.SPLIT,
            ((b.x, R.TEMPLATE),), (qc_sample, retained), source=acquisition_source)
    fluorometer = g.input('qubit_3', 'Qubit 3.0 Fluorometer', K.CONDITION,
                          source=acquisition_source)
    measured = g.product('qubit_measured_sample', 'Assayed library aliquot', K.QC,
                         state=qc_sample.state)
    concentration = g.product('qubit_concentration', 'Measured purified library concentration',
                              K.CONDITION)
    g.react('measure_qubit', 'Quantify an aliquot of the purified final library', S.GENERIC,
            ((qc_sample, R.TEMPLATE), (fluorometer, R.CONDITION)), (measured, concentration),
            changes_molecule=False, source=acquisition_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical aliquot.'))
    g.mark_terminal(Terminal(concentration.id, Disposition.UNRESOLVED,
                             'Numeric measurement and its use for loading are unassigned.'))
    g.declare_reviewed_scope((fluorometer.id, 'measure_qubit'), acquisition_source)
    sequencer = g.input('novaseq_6000', 'Illumina NovaSeq 6000', K.CONDITION,
                        source=acquisition_source)
    submitted = g.product('library', 'RAG-seq 3.0 sequencing library at acquisition',
                          K.LIBRARY, state=retained.state)
    g.react('library_load', 'Submit the quantified library for NovaSeq 6000 acquisition',
            S.GENERIC, ((retained, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((sequencer.id, 'library_load', submitted.id), acquisition_source)
    g.sequence(submitted, SequencingPlan(
        library=submitted.state, primers=(sp.TRUSEQ['R1'],),
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'include'},
        unplaced_reads=(sp.read_spec('Read 2', None, 'Host transcript sequence from the '
                                     'T7-proximal adapter end; entry primer unassigned', 'include'),),
        limitation='The published library protocol names NovaSeq 6000, and data processing '
                   'describes paired-end reads. Exact cycle counts, index acquisition and native primer contacts remain open.',
    ))
    library = g.materials['library'].state
    g.annotate(DetailView(
        'library', 'INFERRED — reference Read 1 footprint on the P5-derived end',
        'The representative Table S2 product pairs with the TruSeq Read 1 reference. '
        'Extension begins with two known primer-derived bases, CT, before the unresolved tract. '
        'This is a compatibility check for the reference primer.',
        state=primer_contact_view(library, sp.TRUSEQ['R1'], 'TruSeq Read 1 reference')))
    g.annotate(DetailView(
        'library', 'INFERRED — reference i7 footprint beside the P7-derived index',
        'The 3′ end of the Nextera Index 1 reference shares the P7-derived footprint and '
        'would extend into the eight-position index window. The actual loaded sequencing '
        'primers, Read 2 placement, and run cycles remain open.',
        state=primer_contact_view(library, sp.NEXTERA['I1'], 'Nextera Index 1 reference')))
    g.declare_reviewed_scope(
        ('rt2_prepare', 'rt2_components', 'rt2_nt', 'rt2_primer', 'rt2_anneal', 'rt2',
         'ssiii', 'rt2_inhib', 'rt2_buffer', 'final_template', 'final_pcr_stock',
         'final_pcr_components', 'final_pcr_first_copy', 'final_pcr', 'final_cleanup',
         'final_cleanup_condition', 'qubit'),
        'Published PMC11658833, Second RT, PCR amplification, and sequencing, with Supplementary '
        'Table S2 orders. The intermediate primer contacts are inferred.',
    )
    upstream = 'Published PMC11658833 Methods'
    g.declare_reviewed_scope(('source', 'lysis', 'dnase', 'lysis_inhibitor', 'lysis_buffer'),
                             upstream + ' line 196, single-cell picking and lysis with DNase I.')
    g.declare_reviewed_scope(('tn5_upper', 'tn5_lower', 'annealbuffer', 'tn5_anneal'),
                             upstream + ' line 210, Tn5 transposome assembly, and Supplementary Table S2 orders.')
    g.declare_reviewed_scope(('load_tn5', 'tn5_enzyme'),
                             upstream + ' line 210 and delegated reference 53, Picelli et al. 2014 '
                             '(Genome Res 24:2033), transposome assembly. Loaded composition remains open.')
    g.declare_reviewed_scope(('pk', 'pk_enzyme', 'pk_program', 'nsr', 'oligodt', 'rt_nt',
                              'rt_denature', 'rt_prepare', 'rt_components', 'rt', 'maxima',
                              'rt_inhibitor', 'rt_buffer'),
                             upstream + ' line 216, RAG-seq RT, and Supplementary Table S2 NSR and P5-oligo-dT orders.')
    g.declare_reviewed_scope(('tn5_input', 'tagment', 'tag_atp', 'td', 'sds', 'sds_stop',
                              'gap_q5', 'gapfill', 'bst', 'preamp', 'preamp_stock',
                              'preamp_components'),
                             upstream + ' line 220, Tagmentation and preamplification, and Supplementary '
                             'Table S2 T7 custom B and custom P5 orders.')
    g.declare_reviewed_scope(('guide_pool', 'dash_assemble', 'cas9', 'dash_buffer', 'dash_input',
                              'dash_dna', 'dash', 'dash_pk', 'dash_pk_stock', 'dash_cleanup',
                              'dash_cleanup_condition'),
                             upstream + ' line 224, rRNA depletion, Supplementary Table S3 guide targets, '
                             'and delegated DASH originals Gu et al. 2016 (PMC4778327, sgRNA template, RNP '
                             'and digestion Methods) and Loi et al. 2021 scDASH (PMC7812930, Methods and '
                             'Supplemental protocol). RAG-seq states its own RNP ratio, buffer, digestion, '
                             'Proteinase K and bead steps. The sgRNA scaffold it used is not stated; the two '
                             'delegated originals print different scaffolds, so whole guide sequences remain open.')
    g.declare_reviewed_scope(('ivt', 't7', 'yipp', 'ivt_inhib', 'ivt_nt', 'ivt_buf', 'rna_cleanup',
                              'rna_cleanup_condition'),
                             upstream + ' line 228, IVT and RNA purification.')

    return g

PAGE_FILE = 'rag-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, duplex_rows, workflow_from_protocol_graph, workflow_panel
    from page import head
    from page import info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    recovered = graph.materials['rna_cleanup_kept']
    workflow = Workflow(MolecularState('INFERRED selected host RNA after IVT',
                                       tuple(recovered.state.rows())), track_graph=False)
    workflow.react('Pair the P5 primer with the selected RNA',
                   graph.materials['rt2_prepare_product'].state.rows(),
                   name='INFERRED primer-bound RNA',
                   note='The terminal arm pairs with the RNA. The unpaired end is carried into cDNA.')
    workflow.react('Copy the RNA into cDNA', graph.materials['rt2_product'].state.rows(),
                   name='INFERRED P5-bearing cDNA',
                   note='Copying the selected T7-proximal adapter interval supplies the indexed P7 primer site.')
    workflow.react('Pair indexed P7 with the selected cDNA',
                   graph.steps['final_pcr_first_copy'].geometry.rows(),
                   name='INFERRED first PCR contact',
                   note='The complementary copy creates the P5 primer site within indexing PCR.')
    workflow.react('Recover the indexed library duplex', duplex_rows(graph.materials['library'].state),
                   name='INFERRED selected sequencing library',
                   note='The P7 primer carries the eight-position index in Table S2. '
                        'The barcode member for the selected preparation remains unassigned.')
    return assemble_page(graph, [
        head('RAG-seq 3.0'), '<main class="wrap" data-protocol-complete="true"><h1>RAG-seq 3.0</h1>',
        '<p>Strand-specific total RNA sequencing from single cells. Not-so-random and oligo-dT '
        'primers copy RNA, Tn5 tags the RNA/cDNA hybrids with a T7 adapter, Cas9 removes rRNA '
        'amplicons, and in vitro transcription amplifies the retained material before a second RT '
        'and indexing PCR. <a href="https://doi.org/10.1093/gpbjnl/qzae072">Published RAG-seq</a>. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        info('INFERRED regions: the selected IVT RNA, second-RT cDNA and indexed library are '
             'reconstructed from the Supplementary Table S2 primer orders. Inserts are symbolic and the '
             'selected index member, Read 2 entry and run cycles remain open.'),
        '<h2>From the recovered RNA to the indexed cDNA library</h2>', workflow_panel(workflow),
        '<details><summary>Full single-cell preparation from lysis to the sequenced library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Read 1 and index reference primer contacts</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library', caption='INFERRED RAG-seq 3.0 library with the TruSeq Read 1 reference contact',
            note='The two NovaSeq 6000 reads provide host transcript sequence for alignment and gene '
                 'counting. The P7 primer carries an eight-position sample index. Primer compatibility '
                 'supports the Read 1 entry. Read 2 entry, index acquisition and run cycles remain open.'),
        AnnotationSlot.SEQUENCING,
        '<p class="research-notes"><a href="01_rag-seq.html">Research notes</a></p></main>',
    ], collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('MEwholepair exact',revcomp(ME),ME_RC);loaded_duplex()
    c('RetainedRNAprimer not freshlyadded',g.steps['rt2'].inputs[1].material,'rt2_retained_primer')
    c('SinglecellDASHuses actual50ulallocation',g.steps['dash'].inputs[0].material,'dash_dna_selected')
    c('IVTretainsselectedDASHcleanup',g.steps['ivt'].inputs[0].material,'dash_cleanup_kept')
    c('HalfRTstockremains',g.terminals['final_template_remainder'].disposition,Disposition.UNRESOLVED)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'gpbjnl_qzae072_supp_qzae072_supplementary_data_Supplementary_Table_S2.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1093/gpbjnl/qzae072')):
        text=''.join(p.read_text().split())
        for name,seq in SOURCE_ORDERINGS.items():c('Wholeoriginalordering '+name,seq in text,True)
    c('Selected preparation is publishable',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
