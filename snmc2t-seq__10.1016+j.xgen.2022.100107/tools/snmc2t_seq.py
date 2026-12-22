"""Luo2022 snmC2T nuclear RNA/methylome branch; selected human-brain RT conditions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from protocol_model import role
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, SequencingPlan, Terminal, Disposition
import seqprimers as sp
TITLE='snmC2T-seq — transcriptome and methylome in one bisulfite library'
NOTES='01_snmc2t-seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.xgen.2022.100107">Luo et al., Cell Genomics2022</a>, published PMC9004682 Results215/Methods540–554; nuclear finish explicitly inherits Luo2018 snmC-seq2.'
SUMMARY = ("The selected brain-nucleus library uses paired-end 150-base sequencing. "
           "One pool contains genomic DNA and transcript-derived DNA. Analysis uses "
           "non-CG methylation to assign reads to the methylome or transcriptome. "
           "The sources do not report index-read cycles.")
CAVEAT = ("The original brain branch uses the source 5′ C3 orders, 14 cDNA-PCR cycles and UDG. "
          "The newer author bench protocol describes 5′ biotin changes to the RT oligos. "
          "The selected library inherits the 2018 indexed finish. Its individual plate index "
          "members are not reported. Swift does not publish the Adaptase tail length or full adapter; "
          "the P7L-priming interval at that end is inferred from the printed P7L 3′ footprint.")
DT30VN = "AAGCAGUGGUAUCAACGCAGAGUACUTTTTTUTTTTTUTTTTTUTTTTTUTTTTTVN"
N6 = "AAGCAGUGGUAUCAACGCAGAGUACNNNNNN"
TSO = "AAGCAGUGGUAUCAACGCAGAGUGAAUrGrG+G"
ISPCR23 = "AAGCAGUGGUAUCAACGCAGAGU"



# Fixed regions of the inherited Luo 2018 Supplementary Table 2 oligo families.
# The published family has both 8- and 10-base variable intervals between its fixed flanks.
RP_HANDLE = "TTCCCTACACGACGCTCTTCCGATCT"
RP_H_AD001 = "ATCACG"
P5_UPSTREAM = "AATGATACGGCGACCACCGAGATCTACAC"
P5_FOOTPRINT = "ACACTCTTTCCCTACACGACGCTCT"
P7_UPSTREAM = "CAAGCAGAAGACGGCATACGAGAT"
P7_FOOTPRINT = "GTGACTGGAGTTCAGACGTGTGCTCTT"
P5_RP_OVERLAP = 18
ARCHIVE = "https://www.ebi.ac.uk/ena/browser/view/SRR10470251"
CELL_FEATURE = feature('snmc2t_inline', 'cell_barcode', 'fixed', group='cell_identity',
                       note='Selected AD001 barcode corroborated by the original mate prefixes.')
I5_FEATURE = feature('snmc2t_i5', 'sample_index', 'unknown', group='cell_identity',
                     note='The inherited oligos have 8- and 10-base variable i5 intervals. The selected member remains open.')
I7_FEATURE = feature('snmc2t_i7', 'sample_index', 'unknown', group='cell_identity',
                     note='The inherited oligos have 8- and 10-base variable i7 intervals. The selected member remains open.')
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
READ_USES = {"Read 1": "extract_then_include", "Read 2": "include"}
READ_2 = sp.read_spec(
    "Read 2", 150, "The Adaptase side enters the opposite end of the genomic or transcript-derived "
    "insert after the low-complexity tail. The exact primer landing is open.", "include",
)
SOURCE_OLIGO_EXCEPTIONS = {
    'random_primer': "Cited Luo 2018 Supplementary Methods print P5L_AD001_H with /5SpC3/, "
                     "ATCACG and nine H1 positions. The custom H1 mix notation is displayed "
                     "as variable H. Original SRR10470251 independently corroborates ATCACG.",
}


def random_parts():
 return [Segment('RP-H partial Read 1 handle', RP_HANDLE),
         Segment('AD001 inline barcode', RP_H_AD001, 'cbc', feature=CELL_FEATURE),
         Segment('RP-H A/C/T priming tract', 'H' * 9, placeholder=True)]


def indexing_primers():
 p5 = Construct((Segment('P5L fixed 5′ region', P5_UPSTREAM),
                 role('variable i5 index', molecular_feature=I5_FEATURE),
                 Segment('P5L fixed downstream arm', P5_FOOTPRINT)), name='2018 P5L primer family')
 p7 = Construct((Segment('P7L fixed 5′ region', P7_UPSTREAM),
                 role('variable i7 index complement'),
                 Segment('P7L 3′ footprint', P7_FOOTPRINT)), name='2018 P7L primer family')
 return p5, p7



def indexed_family_orders(order):
 left, index, right = order.segments
 return tuple(
     Construct((left, Segment(index.name, 'N' * width, placeholder=True,
                              feature=index.feature), right), name=order.name)
     for width in (8, 10)
 )


def library_from_rp_copy(adapted, source_copy, p5, p7):
 if not P5_FOOTPRINT.endswith(RP_HANDLE[:P5_RP_OVERLAP]):
  raise ValueError('The inherited P5L footprint must overlap the RP-H handle')
 rp_handle, *inner, _, _ = adapted.strands[source_copy].segs
 return Construct((
     *p5,
     Segment('Remaining RP-H Read 1 site', rp_handle.top[P5_RP_OVERLAP:]),
     *inner,
     role('Adaptase low-complexity tail and extra junction interval'),
     Segment('Copied P7L footprint', revcomp(p7.segments[-1].top)),
     role('variable i7 index', molecular_feature=I7_FEATURE),
     Segment('P7 side fixed terminus', revcomp(p7.segments[0].top)),
 ), name='Inferred snmC2T-seq library from the inherited indexing family')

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

def copied_ispcr_end():
 return Segment('Copied ISPCR23 interval', revcomp(ISPCR23.replace('U', 'T')), inferred=True,
                note='Illustrative DNA complement made with the methylated nucleotide supply')


def representative_pcr_strand(*, abasic=False):
 if abasic:
  handle = []
  for i, block in enumerate(ISPCR23.split('U')):
   if i:
    handle.append(role(f'UDG abasic site {i}', inferred=True))
   if block:
    handle.append(Segment(f'Unchanged ISPCR23 block {i + 1}', block, inferred=True))
 else:
  handle = [Segment('Incorporated ISPCR23_2 DNA primer', ISPCR23, inferred=True,
                    note='U represents physical deoxyuridine')]
 return [*handle, role('RNA-derived DNA body with methylated cytosines'), copied_ispcr_end()]


def mixture(stage):
 sc = Scene()
 sc.strand('genome', [role('genomic DNA with endogenous methylation')],
           label='Independent genomic DNA')
 sc.strand('RNA', [role('nuclear RNA')], label='Independent RNA templates')
 if stage == 'first':
  sc.strand('cDNA', (
      Segment('Inherited N6_2 DNA handle', N6[:-6], note='U represents physical deoxyuridine'),
      Segment('N6 priming tract', 'NNNNNN', placeholder=True),
      role('RNA-derived first-strand DNA with methylated cytosines'),
  ), mod5='SpC3', label='Representative random-primed first-strand cDNA')
 if stage == 'amplified':
  top = representative_pcr_strand()
  bottom = [Segment(part.name + ' on opposite strand', part.top, placeholder=part.placeholder,
                    inferred=part.inferred) for part in top]
  sc.strand('cDNA', top, mod5='SpC3', label='Representative methylated PCR duplex')
  sc.anneal('cDNA complement', bottom, to='cDNA',
            pair=(bottom[1].name, top[1].name), mod5='SpC3',
            unpaired=(bottom[1].name,), label='Opposite PCR daughter')
 if stage == 'treated':
  sc.strand('cDNA', representative_pcr_strand(abasic=True), mod5='SpC3',
            label='Illustrative accessible dU excision in a surviving PCR strand')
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


def converted_state(*, sulfonated=False):
 sc = Scene()
 outcome = "sulfonated uracil adducts" if sulfonated else "desulfonated uracil"
 sc.strand('genome', [role('Genomic DNA with ' + outcome + ' at converted sites')],
           label='Independent original genomic DNA')
 cdna_status = ('RNA-derived DNA after bisulfite' if sulfonated else
                'RNA-derived DNA after bisulfite and possible primer-end cleavage')
 sc.strand('cDNA', [role(cdna_status), copied_ispcr_end()],
           label='Representative retained cDNA interval. Exact terminal survival remains open.')
 return sc


def copied_state(*, incoming=None):
 sc=converted_state()
 for label in ('genomic DNA', 'RNA-derived DNA'):
  name = label + ' copy'
  if incoming is None:
   parts = (*random_parts(), role('Copied ' + label + ' insert'))
  else:
   parts = (*incoming.strands[name].segs,
            role('Variable low-complexity Adaptase tail'), adaptase_priming_interval())
  sc.strand(name, parts, label='RP-H copy of ' + label, mod5='SpC3')
 return sc


def adaptase_priming_interval():
 # Scoped inference: the published P7L primers prime from the Adaptase-attached end,
 # so that end must carry the reverse complement of their shared 3' footprint. Swift
 # does not publish the full adapter, the tail chemistry or the exact junction.
 return Segment('Adaptase adapter P7L-priming interval', revcomp(P7_FOOTPRINT), inferred=True,
                note='inferred from the published P7L 3′ footprint; full Swift adapter not published')


def post_pcr_state(libraries):
 sc = Scene()
 for label, library in libraries:
  paired = complement_segments(library.segments)
  sc.strand(label, library, label=label)
  sc.anneal(label + ' complement', paired, to=label,
            pair=(paired[-1].name, library.segments[0].name),
            unpaired=tuple(part.name for part in paired if part.is_role_token()),
            label='Complementary PCR daughter')
 sc.strand('residual0',[role('possible co-carried original genomic DNA')],label='Unresolved carryover')
 sc.strand('residual1',[role('possible co-carried original RNA-derived methylated DNA')],label='Unresolved carryover')
 sc.strand('residual2',[role('possible co-carried 5′ C3 RP-H/Adaptase genomic-copy template')],label='Unresolved carryover')
 sc.strand('residual3',[role('possible co-carried 5′ C3 RP-H/Adaptase RNA-derived template')],label='Unresolved carryover')
 return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nucleus=g.input('nucleus','brain nucleus entering reverse transcription',MaterialKind.BIOLOGICAL,state=mixture('raw'),primary=True)
 primer_sc=Scene();primer_sc.strand('dT',[Segment('dT30VN_4',DT30VN,placeholder=True,note='DNA deoxyuridines as printed')],label='brain dT primer',mod5='SpC3');primer_sc.strand('N6',[Segment('N6_2',N6,placeholder=True,note='DNA deoxyuridines and randomN6 as printed')],label='nuclear random RT primer',mod5='SpC3')
 primers=g.input('rt_primers','source dT30VN_4 plus nuclear N6_2',MaterialKind.OLIGO,state=primer_sc)
 rt=g.input('rt','10U SuperScriptII',MaterialKind.CATALYST)
 rt_nucleotides=g.input('methyl_dctp','RT nucleotide supply: 5-methyl-dCTP, dATP, dTTP and dGTP',
                         MaterialKind.MOLECULAR)
 first=g.product('first','methylated first-strand cDNA alongside RNA and genome',MaterialKind.MOLECULAR,state=mixture('first'),inferred=True)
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
 amplified=g.product('amplified','amplified methylated cDNA beside genome/RNA',MaterialKind.MOLECULAR,state=mixture('amplified'),inferred=True)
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
 treated=g.product('treated','UDG-treated mixed genome/cDNA reaction',MaterialKind.MOLECULAR,state=mixture('treated'),inferred=True)
 abasic=g.product('abasic_oligos','unused-oligo abasic products; later alkaline cleavage',MaterialKind.MOLECULAR)
 g.react('udg_treat','Treat unused dU-containing DNA oligos with UDG',StepKind.DIGESTION,((amplified,InputRole.TEMPLATE),(udg,InputRole.CATALYST)),(treated,abasic))
 bs=g.input('bisulfite','25µl CT conversion reagent; nuclear modified2018 method',MaterialKind.CONDITION)
 converted=g.product('converted','mixed converted genomic DNA and protected methylated cDNA',MaterialKind.MOLECULAR,state=converted_state(sulfonated=True))
 carried=g.product('conversion_carryover','Abasic oligos and other material after conversion',
                   MaterialKind.MOLECULAR)
 g.react('convert','Bisulfite-convert unmethylated genomic cytosines to uracil adducts',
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
                         MaterialKind.MOLECULAR,state=converted_state())
 g.react('desulfonate','Desulfonate DNA and cleave any co-retained abasic oligos',
         StepKind.CHEMICAL_CONVERSION,
         ((bound,InputRole.TEMPLATE),(alkali,InputRole.CONDITION)),(desulfonated,))
 wash = g.input('wash_elute', 'Two M-Wash Buffer washes and RP-H in M-Elution Buffer',
                MaterialKind.SELECTION)
 primer_source = 'Cited Luo 2018 snmC-seq2 Supplementary Methods, RP-H order and Bisulfite Conversion step 9'
 primer_view = Scene()
 primer_view.strand('RP-H', random_parts(), mod5='SpC3', label='Selected P5L_AD001_H')
 rp = g.input('random_primer', 'AD001 RP-H random primer in M-Elution Buffer',
              MaterialKind.OLIGO, state=primer_view, source=primer_source)
 denatured_view = converted_state()
 denatured_view.strand('RP-H', random_parts(), mod5='SpC3',
                       label='AD001 primer mixed with the recovered templates')
 recovered = g.product('recovered', 'Recovered mixed DNA and the AD001 elution primer',
                       MaterialKind.MOLECULAR, state=denatured_view)
 bs_waste = g.product('bs_waste', 'Post-desulfonation non-retained fractions', MaterialKind.WASTE)
 g.react('recover_bs', 'Wash and elute the converted DNA into indexed RP-H',
         StepKind.CLEANUP, ((desulfonated, InputRole.TEMPLATE), (wash, InputRole.SELECTION),
                            (rp, InputRole.STRUCTURAL)), (recovered, bs_waste), source=primer_source)
 g.discard(bs_waste, 'The washes are physically removed. Class-specific recovery remains open.')
 heat = g.input('denature', 'Inherited denaturation at 95 °C and cooling on ice', MaterialKind.CONDITION)
 denatured = g.product('denatured', 'Denatured templates with the same AD001 RP-H',
                       MaterialKind.MOLECULAR, state=recovered.state, source=primer_source)
 g.react('denature_originals', 'Denature recovered DNA before random extension',
         StepKind.THERMAL_TREATMENT, ((recovered, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
         (denatured,), source=primer_source)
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
 adaptase=g.input('adaptase','native Adaptase module',MaterialKind.CATALYST);adapter=g.input('adapter','Swift Adaptase adapter (P7L-priming interval inferred; full sequence not published by Swift)',MaterialKind.ADAPTER,state=Construct((adaptase_priming_interval(),),name='Adaptase adapter interval'),inferred=True)
 adapt_program=g.input('adapt_program','37 °C for 30 min followed by 95 °C for 2 min',
                       MaterialKind.CONDITION,source=finishing_source)
 adapted=g.product('adapted','native Adaptase-completed ss copies',MaterialKind.MOLECULAR,state=copied_state(incoming=ss.state))
 g.react('adaptase_complete','Add the Adaptase completion end',StepKind.ADAPTER_ATTACHMENT,
         ((ss,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(adaptase,InputRole.CATALYST),
          (adapt_program,InputRole.CONDITION)),(adapted,))
 g.declare_reviewed_scope((priming_program.id,exo_program.id,spri_ratio.id,adapt_program.id),finishing_source)
 finish_source = 'Cited Luo et al. 2018 snmC-seq2 Supplementary Methods, Library amplification steps 14–16'
 primer_mix = g.input('pcr_index_mix','5 µL of the mixed P5L and P7L indexing primers',
                      MaterialKind.MOLECULAR, source=finish_source)
 p5_order, p7_order = indexing_primers()
 f = g.product('pcr_forward', p5_order.name, MaterialKind.OLIGO, state=p5_order,
               chemical_state=indexed_family_orders(p5_order))
 r = g.product('pcr_reverse', p7_order.name, MaterialKind.OLIGO, state=p7_order,
               chemical_state=indexed_family_orders(p7_order))
 g.react('pcr_index_mix_inventory','Identify the two co-present members of the indexing mix',
         StepKind.GENERIC,((primer_mix,InputRole.TEMPLATE),),(f,r),source=finish_source,changes_molecule=False)
 kapa=g.input('kapa','25 µL of 2× KAPA HiFi PCR ReadyMix',MaterialKind.CATALYST,source=finish_source)
 pcr_program=g.input('pcr_program','95 °C for 2 min and 98 °C for 30 s; 15 cycles of 98 °C for 15 s, '
                     '64 °C for 30 s and 72 °C for 2 min; 72 °C for 5 min',
                     MaterialKind.CONDITION,source=finish_source)
 g.declare_reviewed_scope((primer_mix.id,'pcr_index_mix_inventory',pcr_program.id),finish_source)
 genomic = library_from_rp_copy(adapted.state, 'genomic DNA copy', f.state, r.state)
 transcript = library_from_rp_copy(adapted.state, 'RNA-derived DNA copy', f.state, r.state)
 post_pcr_pool = post_pcr_state((('Genomic DNA-derived library', genomic),
                                ('RNA-derived library', transcript)))
 amp = g.product('library_amp', 'Indexed genomic and RNA-derived library molecules',
                 MaterialKind.LIBRARY, state=post_pcr_pool, inferred=True)
 g.react('library_pcr','Amplify and index the mixed library',StepKind.PCR,
         ((adapted,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
          (kapa,InputRole.CATALYST),(pcr_program,InputRole.CONDITION)),(amp,),source=finish_source,
         geometry=PCRGeometry.single_contact(
             Construct(adapted.state.strands['genomic DNA copy'].segs, name='Adaptase-completed genomic DNA copy'),
             PCRPrimer('P7L family 3′ footprint', P7_FOOTPRINT, len(P7_FOOTPRINT)), strand='top', statement=
           'The P7L 3′ footprint pairs with the inferred Adaptase priming interval at the 3′ end '
           'of each RP-H copy. P5L pairs with the copied RP-H handle on the P7L-initiated daughter, '
           'which this input view does not contain. Swift does not publish the Adaptase tail length '
           'or the full adapter; Luo 2018 Supplementary Table 2 prints 768 P5L and 768 P7L members '
           'without stating which pair indexed the selected library.'))
 paired_amp=g.input('paired_amp','Indexed library in the corresponding well of the other PCR plate',
                    MaterialKind.MOLECULAR)
 clean1=g.product('clean1','First recovered library pool',MaterialKind.LIBRARY,state=post_pcr_pool)
 w1=g.product('waste1','First cleanup non-retained fraction',MaterialKind.WASTE)
 g.react('cleanup1','Combine corresponding PCR wells from four plates into two with SPRI beads',
         StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(paired_amp,InputRole.TEMPLATE),
                           (spri,InputRole.SELECTION)),(clean1,w1))
 g.discard(w1,'Physical cleanup fraction.')
 paired_eluate=g.input('paired_eluate','First cleanup eluate from the corresponding well of the other plate',
                       MaterialKind.MOLECULAR)
 clean2=g.product('clean2','Second recovered library pool',MaterialKind.LIBRARY,state=post_pcr_pool)
 w2=g.product('waste2','Second cleanup non-retained fraction',MaterialKind.WASTE)
 g.react('cleanup2','Combine corresponding eluted wells from two plates into one with SPRI beads',
         StepKind.CLEANUP,((clean1,InputRole.TEMPLATE),(paired_eluate,InputRole.TEMPLATE),
                           (spri,InputRole.SELECTION)),(clean2,w2))
 g.discard(w2,'Physical cleanup fraction.')
 other_wells=g.input('other_column_wells','Seven other recovered well eluates from this column',
                     MaterialKind.MOLECULAR)
 column=g.product('column_pool','Eight column eluates combined in one tube',
                  MaterialKind.LIBRARY,state=post_pcr_pool)
 g.react('pool_column','Pool the recovered eluates by plate column',StepKind.POOL,
         ((clean2,InputRole.TEMPLATE),(other_wells,InputRole.TEMPLATE)),(column,))
 clean3=g.product('clean3','Third SPRI-recovered column pool',MaterialKind.LIBRARY,state=post_pcr_pool)
 w3=g.product('waste3','Third cleanup non-retained fraction',MaterialKind.WASTE)
 final_spri_ratio=g.input('final_spri_ratio','0.8× SPRI bead recovery',MaterialKind.CONDITION,source=SOURCE)
 g.react('cleanup3','Recover the pooled library with SPRI beads',StepKind.CLEANUP,
         ((column,InputRole.TEMPLATE),(spri,InputRole.SELECTION),
          (final_spri_ratio,InputRole.CONDITION)),(clean3,w3))
 g.declare_reviewed_scope((final_spri_ratio.id,),SOURCE)
 g.discard(w3,'Physical cleanup fraction.')
 measured=g.product('measured_pool','Column pool retained for sequencing',MaterialKind.LIBRARY,
                    state=post_pcr_pool)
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
 library=g.product('library','Retained mixed snmC2T-seq library',MaterialKind.LIBRARY,state=measured.state)
 g.react('pool_sequencing','Normalize the column pools and combine for sequencing',StepKind.POOL,
         ((measured, InputRole.TEMPLATE), (siblings, InputRole.TEMPLATE),
          (concentration, InputRole.CONDITION)), (library,))
 g.sequence(library, SequencingPlan(
     library=genomic, primers=(sp.TRUSEQ['R1'],), acquired_roles=tuple(READ_LENGTHS),
     read_lengths={"Read 1": READ_LENGTHS["Read 1"]},
     read_uses={"Read 1": READ_USES["Read 1"]}, unplaced_reads=(READ_2,),
     limitation="Both molecular classes have the inherited fixed P5L and P7L ends. "
                "The original archive supports the AD001 start. Swift does not publish the "
                "Adaptase tail or full adapter, so the 3′ end of the Read 2 primer site past the "
                "inferred P7L-priming interval is not known. The sources print the P5L/P7L "
                "families but not the members used here, and report no index-read cycles.",
 ))
 g.declare_reviewed_scope(('nucleus','rt_primers','rt','methyl_dctp','reverse_transcribe','first','tso','template_switch','switched','ispcr','kapa2g','cdna_pcr','amplified','udg','udg_treat','treated','bisulfite','convert','converted','binding','bind_converted','desulfonation_buffer','desulfonate','wash_elute','recover_bs','recovered','random_primer','denature','denature_originals','denatured','klenow','random_prime','primed','exo','rsap','exo_rsap','exo_treated','other_reactions','pool_eight','pooled','spri','purify_primed','purified','adapt_heat','denature_copies','ss_copies','adaptase','adapter','adaptase_complete','adapted','pcr_forward','pcr_reverse','kapa','library_pcr','library_amp','paired_amp','cleanup1','clean1','paired_eluate','cleanup2','clean2',
                           'other_column_wells','pool_column','cleanup3','quantify_pool',
                           'other_measured_pools','pool_sequencing','library'),SOURCE)
 return g.require_publishable()
