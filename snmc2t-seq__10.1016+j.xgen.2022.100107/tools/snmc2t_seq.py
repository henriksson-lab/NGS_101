"""Luo2022 snmC2T nuclear RNA/methylome branch; selected human-brain RT conditions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp
from protocol_model import role
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, SequencingPlan, Terminal, Disposition
import seqprimers as sp
TITLE='snmC2T-seq — transcriptome and methylome in one bisulfite library'
NOTES='01_snmc2t-seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.xgen.2022.100107">Luo et al., Cell Genomics2022</a>, published PMC9004682 Results215/Methods540–554; nuclear finish explicitly inherits Luo2018 snmC-seq2.'
SUMMARY = ("The selected brain-nucleus library uses paired-end 150-base sequencing. "
           "One pool contains genomic DNA and transcript-derived DNA. Analysis uses "
           "non-CG methylation to assign reads to the methylome or transcriptome. "
           "Native index cycles and identifier offsets remain unassigned.")
CAVEAT='The broader snmCAT workflow adds NOMe marking; that accessibility front end is outside this snmC2T subworkflow. Whole cultured cells use the earlier snmC finish and12cDNA-PCR cycles; brain nuclei use14cycles and UDG without EndoVIII. Native 2018-family finishing order is inherited only for nuclear libraries. Study-specific random-primer/index members and Adaptase end geometry remain unassigned; no finished canonical duplex is substituted for an actual PCR input.'
DT30VN = "AAGCAGUGGUAUCAACGCAGAGUACUTTTTTUTTTTTUTTTTTUTTTTTUTTTTTVN"
N6 = "AAGCAGUGGUAUCAACGCAGAGUACNNNNNN"
TSO = "AAGCAGUGGUAUCAACGCAGAGUGAAUrGrG+G"
ISPCR23 = "AAGCAGUGGUAUCAACGCAGAGU"



RP_HANDLE='TTCCCTACACGACGCTCTTCCGATCT'
CELL_FEATURE=feature('snmc2t_inline','cell_barcode','unknown',group='cell_identity',note='2018 nuclear-finish inline family; experiment-specific member unassigned.')
I5_FEATURE=feature('snmc2t_i5','sample_index','unknown',group='cell_identity',note='Native dual-index family; selected member/cycle allocation unassigned.')
I7_FEATURE=feature('snmc2t_i7','sample_index','unknown',group='cell_identity',note='Native dual-index family; selected member/cycle allocation unassigned.')
def random_parts():
 return [Segment('2018 RP-H handle',RP_HANDLE),role('inline cell barcode; native member unassigned',molecular_feature=CELL_FEATURE),Segment('2018 RP-H random tract','H'*9,placeholder=True)]
FINAL_LIBRARY=Construct([role('native P5/indexed end; member/geometry unassigned',molecular_feature=I5_FEATURE),*random_parts()[1:],role('genomic-DNA-derived OR RNA-derived insert; methylation encoded in base sequence'),role('Adaptase-dependent span and native P7/index end; member/geometry unassigned',molecular_feature=I7_FEATURE)],name='snmC2T-seq mixed DNA/cDNA library')
SEQ_PRIMERS=()
FINAL_CAPTION='One pool of independent DNA and RNA-derived molecules; RNA/DNA identity is a read-level computation, not a covalent junction or extra modality barcode.'
SEQUENCING_INTRO='Selected brain nuclear finish: NovaSeq6000 S4 PE150. Index cycle allocation remains unassigned.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SHOW_READ_CONTENT=False
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
READ_USES = dict.fromkeys(READ_LENGTHS, "include")
READ_SPECS = (
    *(sp.read_spec(role, length, "Genomic or transcript-derived sequence in the shared pool",
                   READ_USES[role]) for role, length in READ_LENGTHS.items()),
    sp.read_spec("Index 1 (i7)", "unassigned", "Native index acquisition unassigned", "undetermined"),
    sp.read_spec("Index 2 (i5)", "unassigned", "Native index acquisition unassigned", "undetermined"),
)
READ_SPECS_NOTE = (
    "After common demultiplexing and read QC, Bismark maps the methylome view and STAR maps "
    "the transcriptome view. Read-level non-CG methylation filters assign the two views. Both "
    "come from the same paired acquisition. Native identifier cycle offsets remain unassigned."
)

def oligos():
 yield '<b>Brain dT30VN_4</b> — 5′-/5SpC3/'+DT30VN+'-3′'
 yield '<b>N6_2</b> — 5′-/5SpC3/'+N6+'-3′'
 yield '<b>TSO_3</b> — 5′-/5SpC3/'+TSO+'-3′'
 yield '<b>ISPCR23_2</b> — 5′-/5SpC3/'+ISPCR23+'-3′'

def source_oligo(sequence,label):
 sc=Scene()
 if sequence.endswith('rGrG+G'):
  parts=[Segment(label+' DNA/dU tract',sequence[:-6],placeholder=True,note='U is deoxyuridine in this DNA tract'),Segment('two terminal RNA guanosines','GG',note='two riboguanosine residues, written rGrG'),Segment('terminal LNA guanosine','G',note='source terminal +G is LNA')]
 else:
  parts=[Segment(label,sequence,placeholder=True,note='U is deoxyuridine in the DNA primer')]
 sc.strand('oligo',parts,label=label,mod5='SpC3')
 return sc

def mixture(stage):
 sc=Scene();sc.strand('genome',[role('genomic DNA; endogenous methylation')],label='independent genomic DNA population')
 sc.strand('RNA',[role('nuclear RNA')],label='independent RNA templates; later physical fate unassigned')
 if stage!='raw':
  ends='native primer-derived ends with dU/C3; terminal retention unassigned' if stage!='treated' else 'primer-derived end chemistry after UDG; abasic/cleavage boundary unassigned'
  sc.strand('cDNA',[role(ends),role('RNA-derived DNA body; newly synthesized cytosines are5mC'),role('TSO-derived end; '+ends if stage in ('switched','amplified','treated') else 'nascent3′ cDNA end')],label=('amplified double-strand cDNA population' if stage in ('amplified','treated') else 'single-strand cDNA'))
 return sc

def cdna_pcr_input():
 sc = mixture('raw')
 rt_handle = DT30VN[:len(ISPCR23)]
 tso_handle = TSO[:len(ISPCR23)]
 if rt_handle != ISPCR23 or N6[:len(ISPCR23)] != rt_handle or tso_handle != ISPCR23:
  raise ValueError('The selected source primers must share the ISPCR handle')
 copied_tso = revcomp(tso_handle.replace('U', 'T'))
 sc.strand('switched cDNA', [
  Segment('inherited RT handle', rt_handle, note='U represents physical deoxyuridine'),
  role('RT-primer continuation, RNA-derived cDNA and switched junction', inferred=True),
  Segment('copied TSO handle', copied_tso, inferred=True),
 ], mod5='SpC3', label='INFERRED switched cDNA')
 return sc


def later_ispcr_reference(template, primer):
 sc = Scene()
 rt_handle = template.strands['switched cDNA'].segs[0]
 copied_handle = Segment('copied RT handle', revcomp(rt_handle.top), inferred=True)
 sc.strand('daughter', [copied_handle], label='INFERRED first-copy RT interval')
 oligo = primer.strands['oligo']
 sc.anneal('later ISPCR', oligo.segs, to='daughter',
           pair=(oligo.segs[-1].name, copied_handle.name), mod5=oligo.mod5)
 return sc


def converted_state():
 sc=Scene()
 sc.strand('genome',[role('converted original genomic DNA: unmethylated C→physical U; methyl-C retained')],label='genomic DNA population')
 sc.strand('cDNA',[role('RNA-derived original cDNA body:5mC retained through bisulfite; primer-end abasic cleavage unassigned')],label='separate cDNA population; no covalent genomic/RNA join')
 return sc

def copied_state(*,adapted=False):
 sc=converted_state()
 for label in ('genomic DNA','RNA-derived DNA'):
  parts=[*random_parts(),role('new copy of '+label+'; base sequence encodes converted-parent methylation, new copies not assumed chemically methylated')]
  if adapted:parts.append(role('native Adaptase3′ end; sequence/extent unassigned'))
  sc.strand(label+' copy',parts,label='expected library-copy population; original/copy occupancy unassigned' if not adapted else 'single-strand native Adaptase/PCR precursor',mod5='SpC3')
 return sc

def post_pcr_state():
 sc=Scene.duplex(list(FINAL_LIBRARY),label='expected amplified library population',unpaired=tuple(p.name+"'" for p in FINAL_LIBRARY if p.is_role_token()))
 sc.strand('residual0',[role('possible co-carried original genomic DNA; U/C chemistry/integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual1',[role('possible co-carried original RNA-derived methylated cDNA; chemistry/integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual2',[role('possible co-carried5′C3 RP-H/Adaptase genomic-copy templates; integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 sc.strand('residual3',[role('possible co-carried5′C3 RP-H/Adaptase RNA-derived-copy templates; integrity/partition unassigned')],label='co-carried molecular lineage; no physical separation asserted')
 return sc

POST_PCR_STATE=post_pcr_state()

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nucleus=g.input('nucleus','brain nucleus; RNA/methylome subworkflow before optional NOMe front end',MaterialKind.BIOLOGICAL,state=mixture('raw'),primary=True)
 primer_sc=Scene();primer_sc.strand('dT',[Segment('dT30VN_4',DT30VN,placeholder=True,note='DNA deoxyuridines as printed')],label='brain dT primer',mod5='SpC3');primer_sc.strand('N6',[Segment('N6_2',N6,placeholder=True,note='DNA deoxyuridines and randomN6 as printed')],label='nuclear random RT primer',mod5='SpC3')
 primers=g.input('rt_primers','source dT30VN_4 plus nuclear N6_2',MaterialKind.OLIGO,state=primer_sc)
 rt=g.input('rt','10U SuperScriptII',MaterialKind.CATALYST)
 rt_nucleotides=g.input('methyl_dctp','RT nucleotide supply: 5-methyl-dCTP, dATP, dTTP and dGTP',
                         MaterialKind.MOLECULAR)
 first=g.product('first','methylated first-strand cDNA alongside RNA and genome',MaterialKind.MOLECULAR,state=mixture('first'))
 residual_nt=g.product('rt_nucleotide_remainder','Nucleotide supply remaining in the RT well',
                        MaterialKind.MOLECULAR)
 g.react('reverse_transcribe','Copy nuclear RNA with the methylated nucleotide supply',
         StepKind.REVERSE_TRANSCRIPTION,((nucleus,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),
                                         (rt,InputRole.CATALYST),(rt_nucleotides,InputRole.STRUCTURAL)),
         (first,residual_nt))
 tso=g.input('tso','source TSO_3 with5′C3 and rGrG+G tail',MaterialKind.OLIGO,state=source_oligo(TSO,'TSO_3 as written'))
 switched=g.product('switched','template-switched methylated cDNA reaction',MaterialKind.MOLECULAR,state=cdna_pcr_input())
 switched_nt=g.product('switched_nucleotide_remainder','Nucleotides remaining after template switching',
                        MaterialKind.MOLECULAR)
 g.react('template_switch','Template switch nascent cDNA during RT',StepKind.TEMPLATE_SWITCHING,
         ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),
          (residual_nt,InputRole.STRUCTURAL)),(switched,switched_nt))
 heat_rt=g.input('rt_terminal_heat','70 °C for 15 minutes after RT, then hold at 4 °C',
                  MaterialKind.CONDITION)
 treated_rt=g.product('heat_treated_rt','Heat-treated RT mixture before cDNA amplification',
                       MaterialKind.MOLECULAR,state=switched.state)
 carried_nt=g.product('carried_rt_nucleotides','Remaining RT nucleotide contribution for amplification',
                       MaterialKind.MOLECULAR)
 rt_source='Published PMC9004682 STAR Methods lines 542 and 546, RT and cDNA amplification'
 g.react('finish_rt_heating','Heat-treat the completed RT mixture before adding PCR mix',
         StepKind.THERMAL_TREATMENT,((switched,InputRole.TEMPLATE),(switched_nt,InputRole.STRUCTURAL),
                                     (heat_rt,InputRole.CONDITION)),(treated_rt,carried_nt),
         changes_molecule=False,source=rt_source)
 g.declare_reviewed_scope(('rt_terminal_heat','finish_rt_heating'),rt_source)
 ispcr_body = Construct([Segment('ISPCR23_2 DNA primer', ISPCR23,
                                 note='U represents physical deoxyuridine')], name='ISPCR23_2')
 ispcr_scene = Scene()
 ispcr_scene.strand('oligo', ispcr_body.segments, label='ISPCR23_2', mod5='SpC3')
 amplification_mix = g.input('cdna_amplification_mix', 'One dispensed cDNA amplification mixture',
                             MaterialKind.MOLECULAR, source=rt_source)
 ispcr=g.product('ispcr','ISPCR23_2 in the amplification mixture',MaterialKind.OLIGO,
                 state=ispcr_scene, chemical_state=ispcr_body)
 kapa2g=g.product('kapa2g','KAPA2G Robust HotStart in the same mix',MaterialKind.CATALYST)
 amp_buffer=g.product('cdna_amplification_buffer','KAPA 2G Buffer A in the same mix',
                      MaterialKind.CONDITION)
 g.react('cdna_amplification_components', 'Identify components in the same dispensed PCR mix',
         StepKind.GENERIC, ((amplification_mix, InputRole.TEMPLATE),), (ispcr, kapa2g, amp_buffer),
         changes_molecule=False, source=rt_source)
 g.declare_reviewed_scope((amplification_mix.id, 'cdna_amplification_components'), rt_source)
 amplified=g.product('amplified','amplified methylated cDNA beside genome/RNA',MaterialKind.MOLECULAR,state=mixture('amplified'))
 g.react('cdna_pcr','Brain nuclear cDNA amplification14cycles; cultured nuclei15 is a separate condition',StepKind.PCR,
         ((treated_rt,InputRole.TEMPLATE),(ispcr,InputRole.STRUCTURAL),(kapa2g,InputRole.CATALYST),
          (carried_nt,InputRole.STRUCTURAL),(amp_buffer,InputRole.CONDITION)),(amplified,),geometry=StrandPCRGeometry(
          treated_rt.state,
          (PCRStrandContact('switched cDNA', ispcr.id, ispcr_body, len(ISPCR23),
                            primer_deoxyuridines=tuple(i for i, base in enumerate(ISPCR23) if base == 'U'),
                            primer_mod5='SpC3'),),
          'The ISPCR23_2 DNA primer contacts the copied TSO handle beside the '
          'co-present genomic DNA and RNA. Its physical dU residues and blocked 5′ end '
          'are retained. The opposed contact depends on a later copy.',
          symmetric_species=True))
 g.annotate(DetailView(
     'cdna_pcr', 'INFERRED — ISPCR23 on the later copy',
     'The same source primer pairs to the complementary RT handle if the first copy reaches it.',
     state=later_ispcr_reference(treated_rt.state, ispcr.state)))
 udg=g.input('udg','brain UDG-only primer treatment; no added EndoVIII',MaterialKind.CATALYST)
 treated=g.product('treated','UDG-treated mixed genome/cDNA reaction',MaterialKind.MOLECULAR,state=mixture('treated'))
 abasic=g.product('abasic_oligos','unused-oligo abasic products; later alkaline cleavage',MaterialKind.MOLECULAR)
 g.react('udg_treat','Treat unused dU-containing DNA oligos with UDG',StepKind.DIGESTION,((amplified,InputRole.TEMPLATE),(udg,InputRole.CATALYST)),(treated,abasic))
 bs=g.input('bisulfite','25µl CT conversion reagent; nuclear modified2018 method',MaterialKind.CONDITION)
 converted=g.product('converted','mixed converted genomic DNA and protected methylated cDNA',MaterialKind.MOLECULAR,state=converted_state())
 carried=g.product('conversion_carryover','Abasic oligos and other material after conversion',
                   MaterialKind.MOLECULAR)
 g.react('convert','Bisulfite convert mixed DNA; original genome carries physical U',
         StepKind.CHEMICAL_CONVERSION,
         ((treated,InputRole.TEMPLATE),(abasic,InputRole.TEMPLATE),(bs,InputRole.CONDITION)),
         (converted,carried))
 binding=g.input('binding','90 µl M-Binding Buffer and initial M-Wash Buffer',MaterialKind.SELECTION)
 bound=g.product('bound_converted','Converted DNA retained on the binding plate',
                 MaterialKind.MOLECULAR,state=converted.state)
 binding_waste=g.product('binding_waste','Initial plate flow-through and wash',MaterialKind.WASTE)
 g.react('bind_converted','Bind converted material and wash the plate',StepKind.CLEANUP,
         ((converted,InputRole.TEMPLATE),(carried,InputRole.TEMPLATE),(binding,InputRole.SELECTION)),
         (bound,binding_waste))
 g.discard(binding_waste,'Physical flow-through and wash; species partition unassigned.')
 alkali=g.input('desulfonation_buffer','M-Desulphonation Buffer at room temperature',
                MaterialKind.CONDITION)
 desulfonated=g.product('desulfonated','Desulfonated DNA on the plate and any co-retained cleavage products',
                         MaterialKind.MOLECULAR,state=converted.state)
 g.react('desulfonate','Desulfonate DNA and cleave any co-retained abasic oligos',
         StepKind.CHEMICAL_CONVERSION,
         ((bound,InputRole.TEMPLATE),(alkali,InputRole.CONDITION)),(desulfonated,))
 wash=g.input('wash_elute','Two M-Wash Buffer washes followed by EB elution',
              MaterialKind.SELECTION)
 recovered=g.product('recovered','Recovered mixed original DNA',MaterialKind.MOLECULAR,
                     state=desulfonated.state)
 bs_waste=g.product('bs_waste','Post-desulfonation non-retained fractions',MaterialKind.WASTE)
 g.react('recover_bs','Wash and elute the desulfonated DNA',StepKind.CLEANUP,
         ((desulfonated,InputRole.TEMPLATE),(wash,InputRole.SELECTION)),(recovered,bs_waste))
 g.discard(bs_waste,'Physical wash fractions; exact species partition unassigned.')
 rp=g.input('random_primer','native2018 RP-H inline-indexed random primer; selected member unassigned',MaterialKind.OLIGO)
 heat=g.input('denature','inherited2018 denaturation95°C3min/ice2min',MaterialKind.CONDITION)
 primer_source = 'Luo et al. 2022 nuclear library methods; cited Luo et al. 2018 snmC-seq2 Supplementary Protocol RP-H order table'
 denatured_view = converted_state()
 denatured_view.strand('RP-H', random_parts(), mod5='SpC3',
                       label='Source inline-indexed RP-H stock mixed with denatured templates')
 denatured=g.product('denatured','Denatured mixed original DNA and separate RP-H primer stock',
                      MaterialKind.MOLECULAR,state=denatured_view,source=primer_source)
 g.react('denature_originals','Denature recovered DNA before native random extension',StepKind.THERMAL_TREATMENT,((recovered,InputRole.TEMPLATE),(rp,InputRole.STRUCTURAL),(heat,InputRole.CONDITION)),(denatured,))
 klenow=g.input('klenow','native2018 Klenow exo-minus extension mix',MaterialKind.CATALYST)
 finishing_source='Cited Luo et al. 2018 snmC-seq2 Supplementary Methods, random extension and Adaptase treatment'
 priming_program=g.input('priming_program','4 °C for 5 min, 25 °C for 5 min and 37 °C for 60 min',
                        MaterialKind.CONDITION,source=finishing_source)
 primed=g.product('primed','native RP-H copies of both molecule classes',MaterialKind.MOLECULAR,state=copied_state())
 g.react('random_prime','Extend RP-H to copy both template classes',StepKind.EXTENSION,
         ((denatured,InputRole.TEMPLATE),(klenow,InputRole.CATALYST),(priming_program,InputRole.CONDITION)),(primed,))
 exo=g.input('exo','ExonucleaseI',MaterialKind.CATALYST);rsap=g.input('rsap','rSAP',MaterialKind.CATALYST)
 exo_program=g.input('exo_program','37 °C for 30 min',MaterialKind.CONDITION,source=finishing_source)
 exo_treated=g.product('exo_treated','treated expected mixed DNA copies',MaterialKind.MOLECULAR,state=primed.state)
 products=g.product('exo_products','ExoI/rSAP chemical products; physical recovery unassigned',MaterialKind.MOLECULAR)
 g.react('exo_rsap','Treat the copies with Exonuclease I and rSAP',StepKind.DIGESTION,
         ((primed,InputRole.TEMPLATE),(exo,InputRole.CATALYST),(rsap,InputRole.CATALYST),
          (exo_program,InputRole.CONDITION)),(exo_treated,products))
 others=g.input('other_reactions','other native inline-indexed reactions for eight-way2018 pooling',MaterialKind.MOLECULAR)
 pooled=g.product('pooled','pooled mixed libraries; selected lineage shown',MaterialKind.MOLECULAR,state=exo_treated.state)
 g.react('pool_eight','Inherited2018 eight-way inline-indexed reaction pooling',StepKind.POOL,((exo_treated,InputRole.TEMPLATE),(products,InputRole.TEMPLATE),(others,InputRole.TEMPLATE)),(pooled,))
 spri=g.input('spri','SPRI beads',MaterialKind.SELECTION)
 spri_ratio=g.input('spri_ratio','0.8× SPRI bead recovery',MaterialKind.CONDITION,source=finishing_source)
 purified=g.product('purified','purified RP-H copies',MaterialKind.MOLECULAR,state=pooled.state)
 waste=g.product('priming_waste','SPRI non-retained fraction',MaterialKind.WASTE)
 g.react('purify_primed','Recover RP-H copies with SPRI beads',StepKind.CLEANUP,
         ((pooled,InputRole.TEMPLATE),(spri,InputRole.SELECTION),(spri_ratio,InputRole.CONDITION)),(purified,waste))
 g.discard(waste,'Physical source-method cleanup fraction.')
 adapt_heat=g.input('adapt_heat','95°C3min then ice2min',MaterialKind.CONDITION)
 ss=g.product('ss_copies','denatured copies before Adaptase',MaterialKind.MOLECULAR,state=purified.state)
 g.react('denature_copies','Denature recovered copies before Adaptase',StepKind.THERMAL_TREATMENT,((purified,InputRole.TEMPLATE),(adapt_heat,InputRole.CONDITION)),(ss,))
 adaptase=g.input('adaptase','native Adaptase module',MaterialKind.CATALYST);adapter=g.input('adapter','native Adaptase3′ completion end; bases unassigned',MaterialKind.ADAPTER)
 adapt_program=g.input('adapt_program','37 °C for 30 min followed by 95 °C for 2 min',
                       MaterialKind.CONDITION,source=finishing_source)
 adapted=g.product('adapted','native Adaptase-completed ss copies',MaterialKind.MOLECULAR,state=copied_state(adapted=True))
 g.react('adaptase_complete','Add the Adaptase completion end',StepKind.ADAPTER_ATTACHMENT,
         ((ss,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(adaptase,InputRole.CATALYST),
          (adapt_program,InputRole.CONDITION)),(adapted,))
 g.declare_reviewed_scope((priming_program.id,exo_program.id,spri_ratio.id,adapt_program.id),finishing_source)
 finish_source = 'Cited Luo et al. 2018 snmC-seq2 Supplementary Methods, Library amplification steps 14–16'
 primer_mix = g.input('pcr_index_mix','5 µL of the mixed P5L and P7L indexing primers',
                      MaterialKind.MOLECULAR, source=finish_source)
 f=g.product('pcr_forward','P5L member of the shared indexing mix; exact member unassigned',MaterialKind.OLIGO)
 r=g.product('pcr_reverse','P7L member of the shared indexing mix; exact member unassigned',MaterialKind.OLIGO)
 g.react('pcr_index_mix_inventory','Identify the two co-present members of the indexing mix',
         StepKind.GENERIC,((primer_mix,InputRole.TEMPLATE),),(f,r),source=finish_source,changes_molecule=False)
 kapa=g.input('kapa','25 µL of 2× KAPA HiFi PCR ReadyMix',MaterialKind.CATALYST,source=finish_source)
 pcr_program=g.input('pcr_program','95 °C for 2 min and 98 °C for 30 s; 15 cycles of 98 °C for 15 s, '
                     '64 °C for 30 s and 72 °C for 2 min; 72 °C for 5 min',
                     MaterialKind.CONDITION,source=finish_source)
 g.declare_reviewed_scope((primer_mix.id,'pcr_index_mix_inventory',pcr_program.id),finish_source)
 amp=g.product('library_amp','native indexed mixed-library pool',MaterialKind.LIBRARY,state=POST_PCR_STATE)
 g.react('library_pcr','Amplify and index the mixed library',StepKind.PCR,
         ((adapted,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
          (kapa,InputRole.CATALYST),(pcr_program,InputRole.CONDITION)),(amp,),source=finish_source,
         geometry=PCRGeometry.unavailable(adapted.state,reason='The inherited RP-H handle remains '
           'on the 5′ end of the genomic and transcript-derived copies. This strand does not supply '
           'the complementary RP-H interval for a matching primer. The Adaptase-created 3′ arm, '
           'first daughter and selected indexed primer members remain unassigned.'))
 paired_amp=g.input('paired_amp','Indexed library in the corresponding well of the other PCR plate',
                    MaterialKind.MOLECULAR)
 clean1=g.product('clean1','First recovered library pool',MaterialKind.LIBRARY,state=POST_PCR_STATE)
 w1=g.product('waste1','First cleanup non-retained fraction',MaterialKind.WASTE)
 g.react('cleanup1','Combine corresponding PCR wells from four plates into two with SPRI beads',
         StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(paired_amp,InputRole.TEMPLATE),
                           (spri,InputRole.SELECTION)),(clean1,w1))
 g.discard(w1,'Physical cleanup fraction.')
 paired_eluate=g.input('paired_eluate','First cleanup eluate from the corresponding well of the other plate',
                       MaterialKind.MOLECULAR)
 clean2=g.product('clean2','Second recovered library pool',MaterialKind.LIBRARY,state=POST_PCR_STATE)
 w2=g.product('waste2','Second cleanup non-retained fraction',MaterialKind.WASTE)
 g.react('cleanup2','Combine corresponding eluted wells from two plates into one with SPRI beads',
         StepKind.CLEANUP,((clean1,InputRole.TEMPLATE),(paired_eluate,InputRole.TEMPLATE),
                           (spri,InputRole.SELECTION)),(clean2,w2))
 g.discard(w2,'Physical cleanup fraction.')
 other_wells=g.input('other_column_wells','Seven other recovered well eluates from this column',
                     MaterialKind.MOLECULAR)
 column=g.product('column_pool','Eight column eluates combined in one tube',
                  MaterialKind.LIBRARY,state=POST_PCR_STATE)
 g.react('pool_column','Pool the recovered eluates by plate column',StepKind.POOL,
         ((clean2,InputRole.TEMPLATE),(other_wells,InputRole.TEMPLATE)),(column,))
 clean3=g.product('clean3','Third SPRI-recovered column pool',MaterialKind.LIBRARY,state=POST_PCR_STATE)
 w3=g.product('waste3','Third cleanup non-retained fraction',MaterialKind.WASTE)
 final_spri_ratio=g.input('final_spri_ratio','0.8× SPRI bead recovery',MaterialKind.CONDITION,source=SOURCE)
 g.react('cleanup3','Recover the pooled library with SPRI beads',StepKind.CLEANUP,
         ((column,InputRole.TEMPLATE),(spri,InputRole.SELECTION),
          (final_spri_ratio,InputRole.CONDITION)),(clean3,w3))
 g.declare_reviewed_scope((final_spri_ratio.id,),SOURCE)
 g.discard(w3,'Physical cleanup fraction.')
 measured=g.product('measured_pool','Column pool retained for sequencing',MaterialKind.LIBRARY,
                    state=POST_PCR_STATE)
 qc=g.product('qubit_qc','Qubit dsDNA BR concentration assay sample',MaterialKind.QC,
              state=clean3.state)
 g.react('quantify_pool','Sample the column pool for Qubit quantification',StepKind.SPLIT,
         ((clean3,InputRole.TEMPLATE),),(measured,qc),changes_molecule=False)
 qc_source = 'Luo et al. (2022), Bisulfite conversion and library preparation; cited snmC-seq2 Supplementary Methods Step 26'
 assay = g.input('qubit_assay', 'Qubit dsDNA BR concentration assay', MaterialKind.CONDITION,
                 source=qc_source)
 assayed = g.product('assayed_pool_sample', 'Measured analytical Qubit sample', MaterialKind.QC)
 concentration = g.product('column_pool_concentration', 'Measured concentration for normalization',
                           MaterialKind.CONDITION)
 g.react('measure_column_pool', 'Measure the Qubit sample and calculate pool concentration',
         StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
         (assayed, concentration), changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Analytical material outside the sequencing pool.'))
 g.declare_reviewed_scope((assay.id, 'measure_column_pool'), qc_source)
 siblings=g.input('other_measured_pools','Other column pools after Qubit measurement',MaterialKind.MOLECULAR)
 library=g.product('library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=measured.state)
 g.react('pool_sequencing','Normalize the column pools and combine for sequencing',StepKind.POOL,
         ((measured, InputRole.TEMPLATE), (siblings, InputRole.TEMPLATE),
          (concentration, InputRole.CONDITION)), (library,))
 g.sequence(library,SequencingPlan(library=FINAL_LIBRARY, acquired_roles=tuple(READ_LENGTHS),
                                   read_lengths=READ_LENGTHS, read_uses=READ_USES, limitation='Brain nuclear NovaSeq6000 S4 PE150; native sequencing primer/index allocation unassigned. RNA/DNA partitioning by mCH is computational.'))
 g.declare_reviewed_scope(('nucleus','rt_primers','rt','methyl_dctp','reverse_transcribe','first','tso','template_switch','switched','ispcr','kapa2g','cdna_pcr','amplified','udg','udg_treat','treated','bisulfite','convert','converted','binding','bind_converted','desulfonation_buffer','desulfonate','wash_elute','recover_bs','recovered','random_primer','denature','denature_originals','denatured','klenow','random_prime','primed','exo','rsap','exo_rsap','exo_treated','other_reactions','pool_eight','pooled','spri','purify_primed','purified','adapt_heat','denature_copies','ss_copies','adaptase','adapter','adaptase_complete','adapted','pcr_forward','pcr_reverse','kapa','library_pcr','library_amp','paired_amp','cleanup1','clean1','paired_eluate','cleanup2','clean2',
                           'other_column_wells','pool_column','cleanup3','quantify_pool',
                           'other_measured_pools','pool_sequencing','library'),SOURCE)
 return g.require_publishable()
