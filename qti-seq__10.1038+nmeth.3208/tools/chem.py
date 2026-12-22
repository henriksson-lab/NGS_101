"""Source-qualified native QTI-seq library preparation and readout."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_views import render_annotations, sequencing_limitation
from seqprimers import custom, diagram, locate, read_spec, read_spec_table
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from circular import CircularizationGeometry, circularize_ssdna
from protocol_model import role
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Source preparation; the source does not resolve its individual molecular products',state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,*,state=None):
        y=self.g.product(key+'_kept','Retained fraction (recovery not quantified by the source)',K.MOLECULAR,state=self.x.state if state is None else state);w=self.g.product(key+'_waste','Excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Workup fraction excluded; no quantitative purification claim.');self.x=y;return y
    def recover_dna_band(self, key, size, gel, *, state=None):
        g = self.g
        selected = g.product(key + '_excised', f'Excised gel containing the {size} band',
                             K.MOLECULAR, state=self.x.state)
        excluded = g.product(key + '_excluded', 'Gel outside the excised interval', K.WASTE)
        g.react(key + '_select', f'Excise the approximately {size} band', S.SELECTION,
                ((self.x, R.TEMPLATE), self.stock(key + '_gel', gel, K.SELECTION, R.SELECTION)),
                (selected, excluded), changes_molecule=False)
        g.discard(excluded, 'Gel outside the selected interval does not enter recovery.')
        self.x = selected
        return self.clean(key, 'Recover DNA from the excised gel using NaCl/EDTA elution buffer', state=state)

    def aliquot(self,key,label,kept='Selected source aliquot',rest='Untransferred stock (amount and later use not stated by the source)',qc=False):
        y = self.g.product(key+'_selected', kept, K.QC if qc else K.MOLECULAR,
                           state=self.x.state)
        r = self.g.product(key+'_remainder', rest, K.MOLECULAR, state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r))
        if qc:self.g.mark_terminal(Terminal(y.id,Disposition.QC,kept));self.x=r;return r
        self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,rest));self.x=y;return y
    def pcr(self,key,label,forward,reverse,**kw):
        # Source one bulk preparation: produced components are copresent, not physical fractions.
        chemicals=kw.pop('primer_chemicals',{})
        program=kw.pop('program',None)
        geometry=kw.pop('geometry')
        stock=self.g.input(key+'_stock','Prepared PCR reagent stock (one tube)',K.MOLECULAR, source=kw.get('source'))
        specs=[('f',K.OLIGO,forward,R.STRUCTURAL),('r',K.OLIGO,reverse,R.STRUCTURAL),('enzyme',K.CATALYST,None,R.CATALYST),('nt',K.MOLECULAR,None,R.STRUCTURAL),('buffer',K.CONDITION,None,R.CONDITION)]
        out=[];ins=[]
        for suffix,kind,state,role in specs:
            names={'f':'forward primer','r':'reverse primer','enzyme':'polymerase','nt':'dNTPs','buffer':'buffer'}
            z=self.g.product(key+'_'+suffix,'PCR stock '+names[suffix],kind,state=state,chemical_state=chemicals.get(suffix));out.append(z);ins.append((z,role))
        if program:ins.append(self.cond(key+'_program',program))
        self.g.react(key+'_components','Identify the co-present components of the one PCR stock',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False,source=kw.get('source'))
        return self.op(key,label,S.PCR,ins,geometry=geometry,**kw)
    def finish(self, key, label, plan, run_inputs, source):
        library = self.g.product(key, label, K.LIBRARY, state=self.x.state)
        self.g.react(key + '_load', 'Submit the barcoded pool for sequencing', S.GENERIC,
                     ((self.x, R.TEMPLATE), *run_inputs), (library,),
                     changes_molecule=False, source=source)
        self.g.sequence(library, plan)
        return library

def oligo(seq,name='whole source oligo',mod5=None,mod3=None):
    import re
    parts=[Segment(name+' '+str(i),part,placeholder=bool(re.search('[NRYKMSWBDHV]',part))) for i,part in enumerate(re.split('([NRYKMSWBDHV]+)',seq)) if part]
    s=Scene();s.strand('oligo',parts,mod5=mod5,mod3=mod3);return s

from dataclasses import dataclass, replace
from illumina import TRUSEQ_SMALL_RNA_RA5
BC={'MCA02':'CAG','LGT03':'GTG','YAG04':'AGG','HTC05':'TCG'}
COMMON_LEFT=revcomp(TRUSEQ_SMALL_RNA_RA5)[1:-4]
RIGHT=P7[:-3]+'T'*20+'VN'
PCR_F=P5[:19]+'ACAG'+TRUSEQ_SMALL_RNA_RA5[:-3]
PCR_R=P7[:18]
READ_PRIMER='CGACAG'+TRUSEQ_SMALL_RNA_RA5
PAGE_FILE = 'qti-seq.html'
RT_GUIDE = 'Invitrogen SuperScript III Reverse Transcriptase 18080.pps, 7 December 2004, p. 2 steps 5–6'
READ_PROCESSING = ('Trim 10 bases and then the terminal adenosine stretch from the 3′ end. '
                   'Keep 25–35-base reads and assign the P-site at offset 12 from the 5′ end after unique mapping.')
AUTHORITY='Published Nature Methods Online Methods (UCSF institutional copy), cDNA library construction and Deep sequencing; associated PMC4344187 for prior method trace. Selected cultured-cell branch.'
READ_SOURCE = 'Gao et al., final published Online Methods, Deep sequencing'
APE_REFERENCE = 'NEB repair enzymes reference, APE1 incision position and product termini'
@dataclass(frozen=True)
class SourceRTPrimer:
    choice:str='MCA02'
    def __post_init__(self):
        if self.choice not in BC:raise ValueError('Select one actual source whole ordering')
    @property
    def left(self):return BC[self.choice]+COMMON_LEFT
    @property
    def right(self):return RIGHT
    @property
    def ordering(self):return 'p'+self.left+'Ø'+self.right
    @property
    def parts(self):return (('DNA',self.left),('abasic_residue','Ø','exact synthetic chemistry unassigned'),('DNA',self.right))
    @property
    def known_nucleotide_count(self):return len(self.left)+len(self.right)

def conditional_first_copy_contact():
    """Find the longest qNTI201 3′ match common to all printed left blocks."""
    blocks = [SourceRTPrimer(choice).left for choice in BC]
    for width in range(len(PCR_F), 0, -1):
        site = revcomp(PCR_F[-width:])
        if all(site in block for block in blocks):
            return site
    raise ValueError('qNTI201 lacks a shared 3′ match in the source RT primer blocks')


def conditional_pcr_contacts(recovered=None, *, choice='MCA02'):
    """Copy the DNA arc up to, but without including, the terminal AP residue."""
    if recovered is None:
        reference = SourceRTPrimer(choice)
        parts = [
            Segment('RT right arm', reference.right[:-2], inferred=True),
            Segment('VN priming bases', reference.right[-2:], placeholder=True),
            Segment('Native cDNA interval', 'N' * 28, placeholder=True),
            Segment('RT left arm', reference.left, inferred=True),
        ]
    else:
        parts = recovered.strands['reopened'].segs[1:]
    opened_dna = Construct(parts, name='Opened cDNA DNA interval downstream of the AP residue')
    site = conditional_first_copy_contact()
    first = PrimerExtension(
        opened_dna, Construct([Segment('qNTI201', PCR_F)]), len(site),
        'The qNTI201 3′ tract matches the RT left arm.',
    )
    second = PrimerExtension(
        first.product('Conditional qNTI201 daughter'),
        Construct([Segment('qNTI200', PCR_R)]), len(PCR_R),
        'The full qNTI200 primer matches the complement of the RT right-arm beginning.',
    )
    return first, second


def conditional_read_primer_view(loaded_library=None):
    if loaded_library is None:
        loaded_library = protocol_graph().materials['library'].state
    strand = Construct(loaded_library.strands['top'].segs)
    landing = locate(strand, READ_ONE)
    if (landing is None or landing.strand != 'top' or landing.free5
            or landing.start < 2 or landing.end - landing.start != len(READ_PRIMER)):
        raise ValueError('The selected library must contain the full top-strand read-primer footprint')
    sequence = strand.top()
    scene = Scene()
    prefix = sequence[landing.start - 2:landing.start]
    scene.strand('candidate template', [
        Segment('RT barcode bases adjacent to the read', prefix, inferred=True),
        Segment('Occupied interval in the representative duplex',
                sequence[landing.start:landing.end], inferred=True),
    ])
    scene.anneal('custom HiSeq primer', [Segment('source read primer', READ_PRIMER)],
                 to='candidate template',
                 pair=('source read primer', 'Occupied interval in the representative duplex'))
    return scene


READ_ONE = custom('Read 1', 'Printed QTI-seq primer', READ_PRIMER, READ_SOURCE)


def candidate_prefixes():
    prefixes = {}
    for choice in BC:
        _, second = conditional_pcr_contacts(choice=choice)
        prefixes[choice] = locate(second.product(), READ_ONE).reads[:2]
    return prefixes


ABASIC_LABEL = 'Ø abasic residue (Gao et al. print Ø without naming its synthetic chemistry)'


def rt_primer_parts(choice='MCA02'):
    p = SourceRTPrimer(choice)
    return [Segment('5′ primer DNA', p.left), role(ABASIC_LABEL),
            Segment('3′ primer DNA', p.right[:-2]),
            Segment('variable VN priming bases', p.right[-2:], placeholder=True)]


def primer_left_scene():
    """The whole printed MCA02 RT primer, 5′-phosphorylated, with its Ø residue."""
    s = Scene()
    s.strand('left', rt_primer_parts(), mod5='P',
             label='Printed MCA02 RT primer (one of four sample-barcoded primers)')
    return s

def protocol_graph():
    b=B('QTI-seq selectedLTMculturedcell footprint preparation',AUTHORITY,'Cultured cells from two 10-cm dishes',K.BIOLOGICAL);g=b.g
    b.op('lyse','Lyse the cells in polysome buffer containing lactimidomycin',S.EXTRACTION,(b.stock('ltm','Lactimidomycin (LTM)'),b.cond('lysis_buffer','400 µl ice-cold polysome buffer (10 mM HEPES pH 7.4, 100 mM KCl, 5 mM MgCl2) with 5 µM LTM; Lysing Matrix D, 6 × 20 s with 40 s on ice; no cycloheximide')))
    clear=g.product('lysate_supernatant','Clarified lysate supernatant',K.MOLECULAR);pel=g.product('lysate_pellet','Removed lysate pellet',K.MOLECULAR)
    g.react('clarify','Clarify the lysate by centrifugation and keep the supernatant',S.SPLIT,((b.x,R.TEMPLATE),b.cond('clarify_spin','12,000 × g, 4 °C, 10 min')),(clear,pel));g.mark_terminal(Terminal(pel.id,Disposition.UNRESOLVED,'Pellet not carried forward'));b.x=clear
    b.op('pmy','Release elongating ribosomes with puromycin',S.CHEMICAL_CONVERSION,inputs=(b.stock('puromycin','Puromycin (nascent-chain acceptor)'),b.stock('energy_atp','ATP'),b.stock('creatine_phosphate','Creatine phosphate'),b.cat('creatine_kinase','Creatine phosphokinase'),b.cond('pmy_buffer','25 µM puromycin, 0.8 mM ATP, 10 mM creatine phosphate, 40 µg/ml creatine phosphokinase in 16 mM HEPES pH 7.4, 0.1 mM spermidine; 15 min')),product='LTM/puromycin-treated ribosome, RNA and peptide populations (initiating-ribosome retention and elongator removal need not be complete)')
    pooled=g.product('gradient_selected','Pooled polysome gradient fractions (fraction numbers not printed)',K.MOLECULAR);other=g.product('gradient_other','Other gradient fractions',K.MOLECULAR)
    g.react('gradient','Separate ribosomes on a sucrose gradient and pool polysome fractions',S.SPLIT,((b.x,R.TEMPLATE),b.cond('gradient_buffer','15–45% sucrose in 10 mM HEPES pH 7.4, 100 mM KCl, 5 mM MgCl2, 100 µg/ml cycloheximide, 5 mM DTT, 20 U/ml SUPERase-In; SW41, 38,000 rpm, 100 min, 4 °C; 0.375 ml/min, 1-min fractions')),(pooled,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Other gradient fractions are not carried forward'));b.x=pooled
    b.op('rnase','Digest polysomes to monosome footprints with RNase I',S.DIGESTION,(b.cat('rnase_i','E. coli RNase I'),b.cond('rnase_program','750 U RNase I per 100 A260 units; 4 °C, 1 h')))
    b.op('rnase_stop','Stop digestion with SUPERase-In',S.QUENCHING,(b.stock('superase_stop','SUPERase-In RNase inhibitor'),b.cond('superase_ratio','50 U SUPERase-In per 100 U RNase I')))
    b.clean('rna_extract','Extract total RNA with TRIzol')
    b.op('dephos','Dephosphorylate the extracted RNA with T4 PNK',S.DEPHOSPHORYLATION,(b.cat('pnk','T4 polynucleotide kinase'),b.cat('dephos_inhib','SUPERase-In RNase inhibitor'),b.cond('pnk_buffer','20 U T4 PNK and 10 U SUPERase-In in 1× PNK buffer without added ATP')))
    b.op('stop_pnk', 'Heat-inactivate T4 PNK before gel separation', S.THERMAL_TREATMENT,
         (b.cond('pnk_stop_condition', '65 °C for 20 min'),),
         product='Dephosphorylated RNA mixture after heat inactivation', state=b.x.state)
    b.op('rna_gel','Separate RNA on a denaturing gel and stain with SYBR Gold',S.GENERIC,(b.stock('sybr','SYBR Gold nucleic acid stain'),b.cond('gel_buffer','2× Novex sample buffer; 15% denaturing TBE-urea PAGE')))
    band = g.product('excised_rna_band', 'Excised gel band at approximately 28 nt',
                     K.MOLECULAR)
    other_bands = g.product('excluded_rna_bands', 'Gel material outside the selected band',
                            K.WASTE)
    g.react('select_rna_band', 'Excise the approximately 28 nt RNA band', S.SELECTION,
            ((b.x, R.TEMPLATE), b.stock('rna_band_selection', 'Denaturing gel band selected by size',
                                       K.SELECTION, R.SELECTION)), (band, other_bands))
    g.discard(other_bands, 'Material outside the excised interval does not enter RNA recovery.')
    b.x = band
    b.op('elute_rna_band', 'Disrupt the excised gel and elute RNA overnight', S.EXTRACTION,
         (b.cond('rna_band_elution', 'Sodium acetate, EDTA and SUPERase-In'),),
         product='RNA eluate with gel debris before filtration')
    b.clean('rna_gel_filter', 'Remove gel debris with a Spin-X column')
    pap_source = 'Gao et al., final published Online Methods, cDNA library construction of ribosome-protected mRNA fragments, UCSF PDF pp. 8–9'
    footprint = role('Footprint RNA interior (variable ribosome-protected sequence)')
    substrate = Scene()
    substrate.strand('RNA', (footprint,), mod3='OH',
                     label='Footprint RNA end competent for PAP')
    b.clean('rna_band', 'Recover and resuspend purified RNA after ethanol precipitation', state=substrate)
    b.op('pap_denature', 'Denature the purified footprint RNA', S.THERMAL_TREATMENT,
         (b.cond('pap_denature_conditions', '10 mM Tris pH 8; 65 °C for 30 s'),),
         state=b.x.state, source=pap_source)
    tailed_footprint = Scene()
    tailed_footprint.strand('RNA', (footprint, role('Variable poly(A) extension'),
                                  Segment('3′ terminal rA', 'A')), mod3='OH',
                           label='RNA carrying a variable-length 3′ poly(A) tail')
    b.op('pap', 'Add a 3′ poly(A) tail to footprint RNA', S.TAILING,
         (b.cat('pap_enzyme', 'E. coli poly(A) polymerase'),
          b.stock('pap_atp', 'ATP'), b.cat('pap_inhib', 'SUPERase-In RNase inhibitor'),
          b.cond('pap_buffer', '3 U poly(A) polymerase, 1 mM ATP, 0.75 U/µL SUPERase-In in 1× poly(A) polymerase buffer; 37 °C for 45 min')),
         product='Tailed footprint RNA with variable tail lengths and reaction companions',
         state=tailed_footprint, source=pap_source)
    primer=g.input('rt_primer','MCA02 RT primer (representative of the four printed sample-barcoded RT primers)',K.OLIGO,state=primer_left_scene(),chemical_state={'source_ordering':SourceRTPrimer().ordering,'ordered_parts':SourceRTPrimer().parts,'five_prime':'P','sample_index_role':feature('qti.sample','sample_index','unknown'),'barcode_window':'unassembled; source variableleadingprefixes notmoleculeUMI','whole_primer_context':'Whole printed primer drawn; Ø residue chemistry not named by the source'})
    b.op('rt_prepare','Mix the tailed RNA with dNTPs and the RT primer, then heat-denature and chill',S.THERMAL_TREATMENT,((primer,R.STRUCTURAL),b.stock('rt_nt','dNTP mix'),b.cond('rt_anneal','0.5 mM dNTP and 2.5 mM primer as printed; 65 °C for 5 min, then ice for 5 min')),
         state=b.x.state, source=pap_source)
    tmp=g.product('rt_template','Same-tube footprint RNA with the applied 3′ poly(A) tail',
                  K.MOLECULAR, state=b.x.state);pr=g.product('retained_rt_primer','MCA02 RT primer carried in the same tube',K.OLIGO,state=primer_left_scene(),chemical_state={'source_ordering':SourceRTPrimer().ordering,'ordered_parts':SourceRTPrimer().parts})
    g.react('rt_components','Identify the tailed RNA and RT primer co-present in the same tube',S.GENERIC,((b.x,R.TEMPLATE),),(tmp,pr),changes_molecule=False);b.x=tmp
    primer_reference=SourceRTPrimer()
    cdna_parts=(*rt_primer_parts(primer_reference.choice),
                Segment('RT extension interval', 'N' * 28, placeholder=True,
                        note='Representative width of the selected footprint; sequence and actual lengths vary'))
    rt_view = Scene()
    rt_view.strand('new cDNA',cdna_parts,mod5='P',
                   label='Representative first cDNA strand including the source primer')
    rt_view.strand('RNA and free primer companions',[role('Original RNA and other RT material')],
                   label='Separate possible material in the RT mixture')
    rt_program = g.input(
        'rt_program_reference', 'SuperScript III manufacturer programme (Gao et al. follow the manufacturer\'s instructions without printing times or temperatures)',
        K.CONDITION, source=RT_GUIDE, inferred=True)
    b.op('rt', 'Reverse-transcribe the tailed footprint with the retained custom oligo',
         S.REVERSE_TRANSCRIPTION, (
             (pr, R.STRUCTURAL), b.cat('ssiii','SuperScript III reverse transcriptase'),
             b.cat('rt_inhib','RNaseOUT RNase inhibitor'),
             b.cond('rt_buffer','200 U SuperScript III and 40 U RNaseOUT in 20 mM Tris pH 8.4, 50 mM KCl, 5 mM MgCl2, 10 mM DTT'),
             (rt_program, R.CONDITION)),
         state=rt_view, source=pap_source)
    g.declare_reviewed_scope((rt_program.id,), RT_GUIDE)
    selected_view = Scene()
    selected_view.strand('retained cDNA',rt_view.strands['new cDNA'].segs,mod5='P',
                         label='Representative gel-recovered denatured first strand')
    retained = b.recover_dna_band('cdna_band', '100 nt', '10% denaturing TBE-urea polyacrylamide gel',
                                 state=selected_view)
    recovered_strand = retained.state.strands['retained cDNA']
    circle = circularize_ssdna(Construct(recovered_strand.segs, name='Representative QTI cDNA circle'),
                                five_prime_phosphate=recovered_strand.mod5 == 'P')
    b.op('circle','Circularize the recovered single-stranded cDNA with CircLigase II',
         S.CIRCULARIZATION,(b.cat('circligase','CircLigase II'),
                            b.cond('circle_buffer','CircLigase buffer, MnCl2 and betaine')),
         product='Circularized and co-carried unreacted cDNA classes',state=circle,
         geometry=CircularizationGeometry.known(
             'single-strand intramolecular ligation',
             statement='The source prints a 5′-phosphorylated RT primer and applies CircLigase II to the recovered extended strand.'))
    b.op('stop_circligase', 'Heat-inactivate CircLigase II before reopening the circle',
         S.THERMAL_TREATMENT, (b.cond('circle_stop_condition', '80 °C for 10 min'),),
         product='Circularized cDNA preparation after CircLigase inactivation', state=b.x.state)
    linear = Scene()
    # Open immediately 5′ of the abasic residue, retaining it in the local reference.
    parts = b.x.state.linear.segments
    incision = next(i for i, part in enumerate(parts) if 'abasic residue' in part.name)
    reopened = [replace(part, inferred=True) for part in (*parts[incision:], *parts[:incision])]
    linear.strand('reopened', reopened, mod5='P on Ø residue', mod3='OH',
                  label='INFERRED single strand opened before the abasic residue')
    b.op('linearize','INFERRED — reopen the cDNA circle at its abasic residue with APE1',S.DIGESTION,
         (b.cat('ape1','APE1 endonuclease'),b.cond('ape_buffer','Acetate, magnesium and DTT buffer')),
         product='Representative opened strand with the abasic residue at its 5′ end; other classes remain',
         state=linear, source=pap_source + '; ' + APE_REFERENCE)
    b.recover_dna_band('linear_band', '100 nt', 'Novex 10% denaturing TBE-urea gel')
    g.declare_reviewed_scope((
        'cdna_band_gel', 'cdna_band_select', 'cdna_band_condition', 'cdna_band',
        'circle_stop_condition', 'stop_circligase', 'linear_band_gel', 'linear_band_select', 'linear_band_condition', 'linear_band',
    ), 'Gao et al., Online Methods, Reverse transcription and cDNA circularization.')
    first_contact, second_contact = conditional_pcr_contacts(b.x.state)
    pcr_source = 'Gao et al., final published Online Methods, Deep sequencing, UCSF PDF p. 9'
    selected_duplex = Scene.duplex(
        tuple(second_contact.product()), label='INFERRED — representative daughter after both primer copies')
    pcr_contact = StrandPCRGeometry(
        b.x.state,
        (PCRStrandContact('reopened', 'pcr_f', first_contact.primer, first_contact.anneal_nt),),
        'Conditional qNTI201 contact on the retained opened strand. The copied span stops before '
        'the representative terminal AP residue. qNTI200 requires the selected first daughter.')
    b.pcr('pcr','Amplify the opened cDNA with qNTI201 and qNTI200',
          oligo(PCR_F, 'qNTI201'), oligo(PCR_R, 'qNTI200'), state=selected_duplex,
          source=pcr_source, geometry=pcr_contact,
          program='0.5 U Phusion in HF buffer, 0.2 mM dNTP, 0.5 µM each primer; 12 cycles of 98 °C 10 s, 60 °C 20 s, 72 °C 10 s',
          primer_chemicals={'f': first_contact.primer, 'r': second_contact.primer})
    g.annotate(DetailView('pcr', 'INFERRED — conditional qNTI200 contact on the selected daughter',
                          second_contact.statement, state=second_contact))
    g.declare_reviewed_scope(('pcr_stock', 'pcr_components', 'pcr', 'pcr_program'), pcr_source)
    b.recover_dna_band('pcr_band', '120 bp', '8% native TBE polyacrylamide gel')
    g.declare_reviewed_scope(('pcr_band_gel', 'pcr_band_select',
                              'pcr_band_condition', 'pcr_band'), pcr_source)
    run_source = READ_SOURCE
    sample = g.product('bioanalyzer_sample', 'Bioanalyzer DNA 1000 aliquot',
                       K.QC, state=b.x.state)
    stock = g.product('quantified_library_stock', 'Indexed DNA stock retained for pooling',
                      K.MOLECULAR, state=b.x.state)
    g.react('bioanalyzer', 'Allocate an aliquot for Bioanalyzer DNA 1000 quantification',
            S.SPLIT, ((b.x, R.TEMPLATE),), (sample, stock),
            changes_molecule=False, source=run_source)
    amount = g.product('dna_amount_estimate', 'DNA amount estimate used to set pool contributions',
                       K.CONDITION)
    analyzer = g.input('dna_1000_assay', 'Agilent Bioanalyzer DNA 1000 assay',
                       K.CONDITION, source=run_source)
    analyzed = g.product('bioanalyzer_analyzed_sample', 'Assayed post-gel library aliquot',
                         K.QC, state=sample.state)
    g.react('measure_dna_amount', 'Quantify the separate library aliquot', S.GENERIC,
            ((sample, R.TEMPLATE), (analyzer, R.CONDITION)), (analyzed, amount),
            changes_molecule=False, source=run_source)
    g.mark_terminal(Terminal(analyzed.id, Disposition.QC, 'Independent analytical material.'))
    g.declare_reviewed_scope((analyzer.id,), run_source)
    own = g.product('pool_input_selected', 'Selected indexed library contribution',
                    K.MOLECULAR, state=stock.state)
    remainder = g.product('pool_input_remainder', 'Untransferred indexed library',
                          K.MOLECULAR, state=stock.state)
    g.react('pool_input', 'Allocate the selected barcoded library contribution',
            S.SPLIT, ((stock, R.TEMPLATE), (amount, R.CONDITION)),
            (own, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred stock. Amount and fate remain open.'))
    others = g.input('other_barcoded_libraries', 'Other quantified barcoded library aliquots',
                     K.MOLECULAR)
    pool = g.product('barcoded_pool', 'Barcoded library pool with selected contribution shown',
                     K.MOLECULAR, state=own.state, inferred=True)
    g.react('pool', 'Pool equal amounts of barcoded libraries', S.POOL,
            ((own, R.TEMPLATE), (others, R.TEMPLATE), (amount, R.CONDITION)),
            (pool,), changes_molecule=False, source=run_source)
    b.x = pool
    cluster_input = g.input('cluster_input', 'Approximately 3–5 pM pooled DNA for cluster generation',
                            K.CONDITION, source=run_source)
    run_archive = 'ENA SRR1630828 in SRA160745, selected HEK293 control QTI-seq'
    device = g.input('hiseq', 'Illumina HiSeq 2000 in the selected HEK293 control run',
                     K.CONDITION, source=run_archive)
    primer = g.input('hiseq_read_primer', 'Printed custom QTI-seq read primer', K.OLIGO,
                     state=Construct([Segment('Custom read primer', READ_PRIMER)]), source=run_source)
    library = b.finish(
        'library', 'QTI-seq barcoded pool submitted to HiSeq',
        SequencingPlan(
            library=Construct(pool.state.strands['top'].segs,
                              name='Conditional QTI-seq library'),
            primers=(READ_ONE,),
            acquired_roles=('Read 1',),
            read_uses={'Read 1': 'include'},
            limitation='ENA SRR1630828 records one forward application read on HiSeq 2000. '
                       'The sampled deposited reads are 25–33 bases long. The study’s acquisition '
                       'cycles, native read-primer occupancy and index acquisition remain open.',
        ),
        ((device, R.CONDITION), (cluster_input, R.CONDITION), (primer, R.STRUCTURAL)), run_source,
    )
    g.declare_reviewed_scope((device.id,), run_archive)
    g.declare_reviewed_scope((cluster_input.id, primer.id, library.id), run_source)
    g.annotate(DetailView(
        library.id, 'INFERRED — conditional custom HiSeq primer contact',
        'The printed sequencing primer pairs across the representative duplex carried through gel '
        'recovery and pooling. The adjacent two barcode bases depend on the RT primer member.',
        state=conditional_read_primer_view(library.state)))
    g.declare_reviewed_scope((
        'bioanalyzer', 'measure_dna_amount', 'dna_amount_estimate', 'pool_input', 'other_barcoded_libraries', 'pool',
        'library_load',
    ), 'Gao et al., final Online Methods, Deep sequencing, PDF p. 9.')
    g.declare_reviewed_scope((
        'source', 'lyse', 'ltm', 'lysis_buffer', 'clarify', 'clarify_spin', 'pmy', 'puromycin',
        'energy_atp', 'creatine_phosphate', 'creatine_kinase', 'pmy_buffer',
        'gradient', 'gradient_buffer',
    ), 'Gao et al., final Online Methods, Preparation of cell lysates and Polysome profiling, PDF p. 8.')
    g.declare_reviewed_scope((
        'rnase', 'rnase_i', 'rnase_program', 'rnase_stop', 'superase_stop', 'superase_ratio',
        'rna_extract', 'rna_extract_condition', 'dephos', 'pnk', 'pnk_buffer', 'dephos_inhib',
        'stop_pnk', 'pnk_stop_condition', 'rna_gel', 'sybr', 'gel_buffer', 'select_rna_band',
        'rna_band_selection', 'elute_rna_band', 'rna_band_elution', 'rna_gel_filter',
        'rna_gel_filter_condition', 'rna_band', 'rna_band_condition', 'pap_denature',
        'pap_denature_conditions', 'pap', 'pap_enzyme', 'pap_atp', 'pap_inhib', 'pap_buffer',
        'rt_primer', 'rt_prepare', 'rt_nt', 'rt_anneal', 'rt_components', 'rt', 'ssiii',
        'rt_inhib', 'rt_buffer', 'circle', 'circligase', 'circle_buffer',
        'linearize', 'ape1', 'ape_buffer',
    ), pap_source)
    g.add_source_item(SourceItem(
        'selected_library_contacts', READ_SOURCE,
        'Reported oligos and the source-supported geometry of the selected library class.',
    ))
    g.cover_source_item(SourceCoverage(
        'selected_library_contacts', 'modelled', 'library_load',
        'The first PCR primer pairs to the recovered opened strand, the second pairs to its '
        'calculated daughter, and the complete read-primer footprint is checked on the duplex '
        'carried into loading. Native occupancies and the index acquisition remain unassigned.',
    ))
    return g

def render_page():
    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['library']
    prefixes = ', '.join(f'{name} <code>{seq}</code>' for name, seq in candidate_prefixes().items())
    workflow = Workflow(MolecularState('Recovered ribosome-protected RNA',
                                       tuple(graph.materials['rna_band_kept'].state.rows())),
                        track_graph=False)
    for material, title in (
        ('pap_product', 'The RNA footprint gains a 3′ poly(A) tail'),
        ('rt_product', 'The RT primer contributes a barcode to the cDNA'),
        ('circle_product', 'The recovered single-stranded cDNA circularizes'),
        ('linearize_product', 'INFERRED — the circle opens 5′ of the Ø residue'),
        ('pcr_product', 'INFERRED — PCR completes the library arms and custom Read 1 site'),
    ):
        workflow.react(title, graph.materials[material].state.rows())
    return "\n".join((
        head("QTI-seq"), '<main class="wrap" data-protocol-complete="true"><h1>QTI-seq</h1>',
        '<p>The selected cultured-cell preparation sequences RNA fragments protected by '
        'ribosomes. Mapping the recovered footprints and assigning P-sites locates '
        'translation initiation.</p>',
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', None, 'Ribosome-protected insert from the '
                                   'selected HEK293 QTI-seq library', 'include'),),
                        'Selected HiSeq 2000 archive run SRR1630828.'),
        diagram(plan.library, plan.primers,
                caption='INFERRED — the printed custom primer points toward the '
                        'ribosome-protected insert in the representative duplex. '
                        'The barcode member may contribute two bases before the insert.'),
        '<p>None of the modeled two-base barcode prefixes was invariant in the '
        'previously reviewed subset of this deposit. The acquisition mask and '
        'processing of that 5′ interval remain open.</p>',
        sequencing_limitation(plan),
        '</section><h2>Retained molecular route</h2>',
        '<p>Polyadenylation lets the barcoded RT primer copy the selected footprint. '
        'Circularization and reopening at the abasic spacer bring the regions used '
        'for PCR and sequencing into the retained arrangement. The amplified '
        'product is recovered by size before barcoded samples are pooled.</p>',
        workflow_panel(workflow),
        '<details><summary>Read trimming, P-site placement and archive evidence</summary>',
        info(READ_PROCESSING),
        info(f'Inferred primer registers predict two barcode bases before the footprint '
             f'({prefixes}). The previous review examined the first 2,048 deposited reads '
             'from the selected HEK293 control run.'),
        '</details>',
        '<details><summary>Full footprint recovery and sequencing preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Independent post-gel library assessment</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'bioanalyzer_analyzed_sample', stop_steps={'bioanalyzer'}), reference=True),
        '</details>',
        '<details><summary>Conditional PCR and sequencing contacts</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('PMYusesphysicalclarifiedlysate',g.steps['pmy'].inputs[0].material,'lysate_supernatant')
    c('Footprintingusesactualgradientselectedfractions',g.steps['rnase'].inputs[0].material,'gradient_selected')
    c('PAPnotfreshATPinthePNKstep',any(x.material=='pap_atp'for x in g.steps['dephos'].inputs),False)
    c('ExternalRTprimerretainednotreadmitted',g.steps['rt'].inputs[1].material,'retained_rt_primer')
    c('APE1followsactualcirclemixture',g.steps['linearize'].inputs[0].material,'stop_circligase_product')
    c('PCR uses the selected reopened single strand',g.steps['pcr'].inputs[0].material,'linear_band_kept')
    c('Conditional first-contact match across all source orderings',conditional_first_copy_contact(),'CGTCGGACTGTAGAACTCT')
    c('SourceØnotordinarybase',SourceRTPrimer().parts[1][0],'abasic_residue')
    c('DistinctprimerDNAblocksnotjoined',len(SourceRTPrimer().parts),3)
    c('Pool has two DNA contributions and the Bioanalyzer estimate',
      tuple(item.material for item in g.steps['pool'].inputs),
      ('pool_input_selected', 'other_barcoded_libraries', 'dna_amount_estimate'))
    library = g.materials['library'].state
    c('Sequencing contacts use the carried PCR duplex', library is g.materials['pcr_product'].state,
      True)
    c('Conditional read starts for all four ordered members', candidate_prefixes(),
      {'MCA02': 'TG', 'LGT03': 'AC', 'YAG04': 'CT', 'HTC05': 'GA'})
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nmeth.3208_PMC4344187.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/nmeth.3208')):
        t=''.join(p.read_text().split())
        for name in BC:c('Wholeoriginal5PØprimer '+name,SourceRTPrimer(name).ordering in t,True)
        for name,s in [('qNTI200',PCR_R),('qNTI201',PCR_F),('customread',READ_PRIMER)]:c('Wholeoriginalprimer '+name,s in t,True)
    c('Selected inferred library meets graph publication checks', g.publication_problems(), [])
    c.report()
if __name__=='__main__':selftest()
