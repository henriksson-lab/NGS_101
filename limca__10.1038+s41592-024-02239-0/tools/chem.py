"""LiMCA2024 native compartment-specific chemistry, cited pex2423v1 scope explicit."""
from copy import deepcopy
from chemdraw import Construct,Scene,Segment,feature,revcomp,complement_segments
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,Terminal,Disposition,SequencingPlan,MolecularRelation
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from tagmentation import compact_gapped_duplex, loaded_tn5_adapter
import illumina as il
import nextera as nx
import seqprimers as sp
TITLE='LiMCA — source-separated cytoplasm and nuclear contacts'
NOTES='01_limca.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-024-02239-0">Wu et al., Nature Methods2024</a>; directly cited pex2423v1 protocol and its original attachedLiMCAOligos workbook.'
SUMMARY='The 5 µl cytoplasmic supernatant and nuclear pellet from one cell follow distinct Smart-seq2/TruePrep and NlaIII/META20 routes. PE150 reads report transcript sequence from the cytoplasm and genomic contacts from the nucleus. Tube labels pair the libraries by cell. Native index acquisition is unassigned.'
CAVEAT='The 2024 Methods give a 72 °C oligo-dT preheat and 0.6× and 0.2× RNA selections. The cited v1 protocol gives 70 °C and 0.55× and 0.25× selections. The diagram follows the 2024 conditions and uses the v1 workbook orders. The printed META20 transfer strands pair over 13 bases with the 19-base mosaic-end companion. The loaded register and native insertion junctions remain open.'
RT_HANDLE='AAGCAGTGGTATCAACGCAGAGTAC'
TSO_DNA='AAGCAGTGGTATCAACGCAGAGTACAT'
ISPCR='AAGCAGTGGTATCAACGCAGAGT'
META20_1='AGAAGCCGTGTGCCGGTCTAAGATGTGTATAAG'
META20_2='ATCGTGCGGACGAGACAGCAAGATGTGTATAAG'
ME19='CTGTCTCTTATACACATCT'
META40_1='ACACTCTTTCCCTACACGACGCTCTTCCGATCT'+META20_1
META40_4='GACTGGAGTTCAGACGTGTGCTCTTCCGATCT'+META20_2
UDP5='AATGATACGGCGACCACCGAGATCTACACTCGTGGAGCGTCGTCGGCAGCGTC'
UDP7='CAAGCAGAAGACGGCATACGAGATCGCTCAGTTCGTCTCGTGGGCTCGG'
META_FEATURE=feature('limca.meta_family','inline_barcode','whitelist',whitelist='source20META amplification tagfamily',note='technical amplification tag family; not a sourcecellbarcode or UMI claim')
CELL_INDEX=feature('limca.cell_library','sample_index','whitelist',whitelist='Vazyme DM5xx',note='Eight-base i5 family, native member unassigned')
CELL_INDEX_OTHER=feature('limca.cell_library_other','sample_index','whitelist',whitelist='Vazyme DM7xx',note='Eight-base i7 family, native member unassigned')
RNA5=feature('limca.rna_i5','sample_index','whitelist',whitelist='sourceUDP family',note='UDP0001example10ntphysicalcode; acquisitionunassigned')
RNA7=feature('limca.rna_i7','sample_index','whitelist',whitelist='sourceUDP family',note='UDP0001example10ntphysicalcode; acquisitionunassigned')
TRUEPREP_SOURCE = 'Vazyme TruePrep DNA Library Prep Kit V2 v6.2, TD502 workflow and printed library structure, pp. 2–3'
UDP_SOURCE = 'Cited LiMCA Protocol Exchange v1, Part 1, step 3 and attached LiMCAOligos UDP0001 row'
RNA_READ_PRIMERS = (sp.NEXTERA['R1'], sp.NEXTERA['R2'])
META40_SOURCE = 'LiMCA Protocol Exchange v1, Part 2 step 4 and attached LiMCAOligos, META40 orders.'
DM_ORDERS_URL = 'https://www.topgen.com.tw/product_d.php?id=1629&amp;lang=tw&amp;tb=1'
DM_SOURCE = ('LiMCA Protocol Exchange v1, Part 2 step 5; Vazyme N321/N322 product inventory '
             'and Topgen VAHTS DM5xx/DM7xx generic primer orders.')
DNA_CANDIDATE_PRIMERS = (
 sp.custom('Read 1', 'Candidate TruSeq Read 1', sp.TRUSEQ['R1'].seq, DM_SOURCE,
           'The workbook and the DM5xx family specify this complementary interval.', min_anneal=33),
 sp.custom('Read 2', 'Candidate TruSeq Read 2', sp.TRUSEQ['R2'].seq, DM_SOURCE,
           'The DM7xx family adds the two outer bases missing from the META40 contact.', min_anneal=34),
)
SEQUENCING_ENDING='Published LiMCA PE150 onHiSeqX10/NovaSeq; native index acquisition unassigned. DNA/RNA tube labels link the cell, not molecular concatenation.'
READ_SPECS=tuple(sp.read_spec(r,150 if r.startswith('Read') else 'unassigned','Contact/transcript insert' if r.startswith('Read') else 'Native index acquisition allocation unassigned','include' if r.startswith('Read') else 'undetermined') for r in ('Read 1','Read 2','Index 1 (i7)','Index 2 (i5)'))
def rt_parts():return [Segment('source RT handle',RT_HANDLE),Segment('dT30','T'*30),Segment('VNanchor','VN',placeholder=True)]
def switched_reference():
 return Construct([
  *rt_parts(),
  role('transcript antisense cDNA; native extent unassigned'),
  role('native switch junction and terminal G-copy extent unassigned'),
  Segment('template-switch prefix outside the ISPCR contact', revcomp(TSO_DNA[len(ISPCR):])),
  Segment('copied TSO ISPCR contact', revcomp(TSO_DNA[:len(ISPCR)])),
 ],name='LiMCA switched single-strand cDNA')

def ss_cdna():
 sc=Scene()
 parts=[*rt_parts(),role('transcript antisense cDNA; native extent unassigned')]
 sc.strand('cDNA',parts,label='actual first ssDNA precursor')
 sc.strand('originals',[role('possible originalRNA/cytoplasmicDNA/oligos; recovery unresolved')],label='independent residualorigins')
 return sc

def nuclear_state(stage):
 sc = Scene()
 parts = [role('Nuclear outer boundary unresolved')]
 double_ended = stage in ('META preamp', 'META40')
 if stage == 'META40':
  parts.append(Segment('Representative META40 primer arm', META40_1[:-len(META20_1)], 'r1', inferred=True))
 parts.extend((Segment('Representative META20 tag', META20_1[:-13], 'cbc',
                       feature=META_FEATURE, inferred=True),
               Segment('Shared 13 bases of mosaic end', META20_1[-13:], 'me', inferred=True),
               role('Nuclear contact insert and the two mosaic-to-insert junctions')))
 if double_ended:
  reverse = [Segment('Opposite META20 tag', META20_2[:-13], 'cbc', feature=META_FEATURE, inferred=True),
             Segment('Opposite shared 13 mosaic bases', META20_2[-13:], 'me', inferred=True)]
  if stage == 'META40':
   reverse.insert(0, Segment('Opposite META40 primer arm', META40_4[:-len(META20_2)], 'r2', inferred=True))
  parts.extend(complement_segments(reverse))
 parts.append(role('Opposite nuclear boundary unresolved'))
 if stage == 'META40':
  sc = Scene.duplex(parts, label='Inferred META40 duplex',
                    unpaired=tuple(part.name + "'" for part in parts if part.is_role_token()))
 else:
  sc.strand('native DNA',parts,label=f'Inferred regional {stage} nuclear amplicon')
 sc.strand('residuals',[role('Possible starting molecules, primers and off-products')],
           label='Separate possible co-carried species')
 return sc


def cell_scene():
 sc=Scene();sc.strand('RNA',[role('cytoplasmicRNA population')],label='RNA in cell');sc.strand('DNA',[role('nuclear genomicDNA')],label='independent nuclear DNA');return sc

def fraction_scene(cytoplasm):
 sc=Scene();sc.strand('primary',[role('cytoplasmicRNA' if cytoplasm else 'nuclear genomicDNA')],label='source-enriched physical compartment')
 sc.strand('possible carryover',[role('possible cytoplasmicDNA/other material' if cytoplasm else 'possible retained nuclearRNA/other material')],label='independent residual population; amount/recovery unassigned')
 return sc

def cut_scene():
 sc=Scene()
 for k in ('A','B'):
  body=role(k+' NlaIIIfragment');tail=Segment(k+'3′CATG','CATG')
  sc.strand(k,[body,tail],mod5='p',label='NlaIII3′CATG end')
  opp=complement_segments([body]);sc.anneal(k+' opposite',[*opp,Segment(k+'opposed3′CATG','CATG')],to=k,pair=(opp[0].name,body.name),unpaired=(opp[0].name,),mod5='p')
  sc.overhang(k,tail.name,polarity='3-prime',owner='substrate',text='sourceNlaIII3′CATG')
 sc.strand('possible RNA',[role('possible retained nuclearRNA/other original material; recovery unassigned')],label='independent residualorigins')
 return sc

def contact_scene():
 parts=[role('locusA'),Segment('NlaIIIcohesive contact junction','CATG'),role('locusB')]
 sc=Scene.duplex(parts,label='original nuclear3CcontactDNA; no biotin fill',unpaired=tuple(p.name+"'" for p in parts if p.is_role_token()))
 sc.strand('possible RNA',[role('possible retained originalRNA/protein/other material; recovery unresolved')],label='independent residualorigins');return sc

def meta_adapter():
 core=META20_1[-13:]
 if revcomp(ME19[6:])!=core:raise ValueError('sourceMETA13bp overlap mismatch')
 sc=Scene();sc.strand('transfer',[Segment('METAamplifier tag',META20_1[:-13],feature=META_FEATURE),Segment('printedME13',core)],label='actual printedMETA20_1')
 sc.anneal('ME19',[Segment('ME5′overhang6',ME19[:6]),Segment('pairedME13',ME19[6:])],to='transfer',pair=('pairedME13','printedME13'),unpaired=('ME5′overhang6',),label='printed19bpME; no silent topstrandcompletion')
 return sc


def dipc_meta_adapter():
 """Tan 2019 Supplementary Note 3, representative full transfer duplex."""
 sc = Scene()
 sc.strand('transfer', [Segment('Dip-C META tag', META20_1[:-13], 'cbc'),
                        Segment('Dip-C 19-base mosaic end', META20_1[-13:] + 'AGACAG', 'me')],
           label='Printed Dip-C transfer arm')
 sc.anneal('ME19', [Segment('Dip-C mosaic-end complement', ME19, 'me')],
           to='transfer', pair=('Dip-C mosaic-end complement', 'Dip-C 19-base mosaic end'),
           label='5′-phosphorylated Dip-C companion')
 return sc
# Wu et al. 2022 PNAS (METATAC) Dataset S1, sheet "METATAC Oligos" (pnas.2206450119.sd01.xlsx),
# cited by the LiMCA protocol for transposome assembly. Printed as
# META transposon 5'-[META sequence]-AGATGTGTATAAGAGACAG-3', 19bp-ME 5'-/phos/-CTGTCTCTTATACACATCT-3',
# first PCR primers 5'-[META sequence]-AGATGTGTATAAG-3'. META16-2 is printed "CTCGGCGA TAAA".
METATAC_ME_TRANSFER = 'AGATGTGTATAAGAGACAG'
METATAC_PCR_ME = 'AGATGTGTATAAG'
METATAC_META16_2 = 'CTCGGCGATAAA'
METATAC_ADP1_ARM = 'CTTTCCCTACACGACGCTCTTCCGATCT'
METATAC_ADP2_ARM = 'GAGTTCAGACGTGTGCTCTTCCGATCT'


def metatac_meta_adapter():
 """METATAC Dataset S1 transposon convention with one representative META16 tag."""
 if revcomp(ME19) != METATAC_ME_TRANSFER or not METATAC_ME_TRANSFER.startswith(METATAC_PCR_ME):
  raise ValueError('METATAC transposon, PCR primer and 19-bp ME no longer interlock')
 sc = Scene()
 sc.strand('transfer', [Segment('METATAC META16-2 tag', METATAC_META16_2, 'cbc'),
                        Segment('METATAC 19-base mosaic end', METATAC_ME_TRANSFER, 'me')],
           label='METATAC transposon, META16-2 example')
 sc.anneal('ME19', [Segment('METATAC 19bp-ME complement', ME19, 'me')],
           to='transfer', pair=('METATAC 19bp-ME complement', 'METATAC 19-base mosaic end'),
           label='5′-phosphorylated METATAC 19bp-ME')
 return sc


def udp_primer(name, source_sequence, flow_cell, footprint, index_feature):
 return Construct([
  Segment('P5' if flow_cell == il.P5 else 'P7', source_sequence[:len(flow_cell)],
          'p5' if flow_cell == il.P5 else 'p7', inferred=True),
  Segment('UDP0001 index', source_sequence[len(flow_cell):-len(footprint)], 'cbc', feature=index_feature, inferred=True),
  Segment('Nextera contact', footprint),
 ], name=name)


RNA_I5_PRIMER = udp_primer('UDP0001 i5', UDP5, il.P5, nx.S5, RNA5)
RNA_I7_PRIMER = udp_primer('UDP0001 i7', UDP7, il.P7, nx.S7, RNA7)


def td502_arms():
 return tuple(
  (Segment(side, handle, side, inferred=True), Segment('Mosaic end', nx.ME, 'me', inferred=True))
  for side, handle in (('s5', nx.S5), ('s7', nx.S7))
 )


def td502_loaded_ends():
 s5, s7 = td502_arms()
 stock = loaded_tn5_adapter(list(s5), mosaic_end='Mosaic end', label='Inferred TD502 s5 transfer arm', mod5='')
 stock.strand('s7 transfer', s7, label='Inferred TD502 s7 transfer arm')
 stock.anneal('s7 mosaic complement', [Segment('Mosaic complement', nx.ME_RC, 'me', inferred=True)],
              to='s7 transfer', pair=('Mosaic complement', 'Mosaic end'))
 return stock


def rna_fragment():
 s5, s7 = td502_arms()
 gap = nx.TAGMENTATION_GAP
 left = Segment('Left insert stagger', 'X' * gap, placeholder=True)
 interior = Segment('Transcript-derived insert interior', 'X' * 24, placeholder=True,
                    note='Schematic span. Native fragment length varies.')
 right = Segment('Right insert stagger', 'X' * gap, placeholder=True)
 return s5, s7, left, interior, right


def td502_gapped_fragment():
 s5, s7, left, interior, right = rna_fragment()
 gapped = Scene()
 gapped.strand('s5 strand', [*s5, left, interior], label='Inferred s5 transfer at one 5′ end')
 gapped.anneal('s7 strand', [*s7, *complement_segments([interior, right])], to='s5 strand',
               pair=(interior.name + "'", interior.name), label='Inferred s7 transfer at the other 5′ end')
 for short, parent in (('left short adapter', 's5 strand'), ('right short adapter', 's7 strand')):
  gapped.anneal(short, [Segment('Mosaic complement', nx.ME_RC, 'me', inferred=True)],
                to=parent, pair=('Mosaic complement', 'Mosaic end'), above=parent == 's7 strand')
 return compact_gapped_duplex(gapped, top='s5 strand', bottom='s7 strand',
                               left_short='left short adapter', right_short='right short adapter',
                               gap_nt=nx.TAGMENTATION_GAP)


def rna_filled_duplex():
 s5, s7, left, interior, right = rna_fragment()
 return Construct([*s5, left, interior, right, *complement_segments(s7)],
                  name='Inferred gap-filled TD502 cDNA fragment')


RNA_FILLED = rna_filled_duplex()
RNA_LIB = Construct([*RNA_I5_PRIMER.segments[:-1], *RNA_FILLED,
                     *complement_segments(RNA_I7_PRIMER.segments[:-1])],
                    name='Representative UDP0001 cytoplasmic library')
META40_TEMPLATE = Construct(nuclear_state('META40').strands['top'].segs, name='META40 contact amplicon')
# The fixed parts follow the printed DM families. The selected index identities are unknown.
DM5_PRIMER = Construct([
 Segment('P5', il.P5, 'p5', inferred=True),
 Segment('DM i5', 'N' * 8, 'cbc', feature=CELL_INDEX, inferred=True),
 Segment('Representative META40 primer arm', il.TRUSEQ_READ1, 'r1', inferred=True),
], name='DM5xx inferred family')
DM7_PRIMER = Construct([
 Segment('P7', il.P7, 'p7', inferred=True),
 Segment('DM i7', 'N' * 8, 'cbc', feature=CELL_INDEX_OTHER, inferred=True),
 Segment('DM7xx read-arm extension', il.TRUSEQ_READ2[:2], 'r2', inferred=True),
 Segment('Opposite META40 primer arm', il.TRUSEQ_READ2[2:], 'r2', inferred=True),
], name='DM7xx inferred family')
DNA_LIB = Construct([*DM5_PRIMER, *META40_TEMPLATE.segments[2:-2],
                     *complement_segments(DM7_PRIMER.segments)],
                    name='LiMCA contact library with inferred DM ends')
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def op(i,l,k,x,extra,state,*,chemical_state=None):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state,chemical_state=chemical_state);g.react(i,l,k,((x,I.TEMPLATE),*extra),(y,));return y
 def extend_in_tube(i, label, template, forward, reverse, mix, state, *, setting, chemical_state=None):
  program = inp(i+'_program', setting)
  g.declare_reviewed_scope((program.id,), SOURCE)
  extended = g.product(i+'_out', label, M.MOLECULAR, state=state, chemical_state=chemical_state)
  carried_f = g.product(i+'_forward', 'Forward primer contribution in the same tube',
                        M.OLIGO, state=forward.state)
  carried_r = g.product(i+'_reverse', 'Reverse primer contribution in the same tube',
                        M.OLIGO, state=reverse.state)
  carried_mix = g.product(i+'_mix', 'Amplification mix in the same tube', M.CATALYST)
  g.react(i, label, K.EXTENSION,
          ((template,I.TEMPLATE),(forward,I.STRUCTURAL),(reverse,I.STRUCTURAL),
           (mix,I.CATALYST),(program,I.CONDITION)),
          (extended,carried_f,carried_r,carried_mix))
  return extended,carried_f,carried_r,carried_mix
 def clean(i,action,x,*,setting,retained='retained DNA fraction'):
  sel=inp(i+'_selection',setting,M.SELECTION)
  y=g.product(i+'_out',retained,x.kind,state=x.state)
  w=g.product(i+'_waste','physical nonretained fraction',M.WASTE)
  g.react(i,action,K.CLEANUP,((x,I.TEMPLATE),(sel,I.SELECTION)),(y,w))
  g.discard(w,'Source physical fraction. Class purity and recovery remain unassigned.')
  return y
 def pcr(i,l,x,f,r,pol,state,*,cycles,reason=None,chemical_state=None):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state,chemical_state=chemical_state)
  geometry=PCRGeometry.unavailable(
      x.state, reason=reason or 'The native precursor is shown. Full strand paths and primer sites remain open.')
  program=inp(i+'_program',f'{cycles} PCR cycles')
  g.declare_reviewed_scope((program.id,),SOURCE)
  g.react(i,l,K.PCR,((x,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),
                    (pol,I.CATALYST),(program,I.CONDITION)),(y,),geometry=geometry)
  return y
 cell=g.input('cell','one picked viable cell',M.BIOLOGICAL,state=cell_scene(),primary=True)
 soft=inp('soft_lysis','7µl0.45%IGEPAL30minice;vortex;500g5min4°C')
 cyt=g.product('cytoplasm','5µlsupernatant fraction; RNAenriched not provenpure',M.MOLECULAR,state=fraction_scene(True));nuc=g.product('nucleus','remaining2µlnuclearpellet; possibleRNAcarryover',M.MOLECULAR,state=fraction_scene(False))
 g.react('separate','Physicallytransfer5µlsupernatant aftersoftlysis/spin',K.SPLIT,((cell,I.TEMPLATE),(soft,I.CONDITION)),(cyt,nuc),changes_molecule=False)
 dt=inp('rt_primer','sourceoligo-dT30VN; preheat72°CprimaryMethods',M.OLIGO,Construct(rt_parts()));rt=inp('ssii','SSII/betaine/Mg/GTP;42°C90min+10×50/42°C',M.CATALYST)
 first=op('rt','Reverse-transcribe cytoplasmic RNA',K.REVERSE_TRANSCRIPTION,cyt,((dt,I.STRUCTURAL),(rt,I.CATALYST)),ss_cdna())
 tso_scene=Scene();tso_scene.strand('TSO',[Segment('TSODNAprefix',TSO_DNA),Segment('RNA/LNA GGG','GGG',note='source rGrG+G')]);tso=inp('tso','sourceTSO-LNA',M.OLIGO,tso_scene)
 native=switched_reference()
 switched_scene=Scene()
 switched_scene.strand('cDNA',list(native),label='Template-switched single-strand cDNA')
 switched=g.product('switch_out','Template-switched single-strand cDNA',M.MOLECULAR,
                    state=switched_scene,chemical_state=native)
 g.react('switch','Template-switch in same RT reaction',K.TEMPLATE_SWITCHING,
         ((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
 isp_body=Construct([Segment('ISPCR primer',ISPCR)],name='Published ISPCR primer')
 isp=inp('ispcr','source ISPCR single primer stock',M.OLIGO,isp_body)
 kapa=inp('kapa','KAPA HiFi HotStart, source 21-cycle program',M.CATALYST)
 initial=PrimerExtension(native,isp_body,len(ISPCR),
                         'ISPCR first lands on the copied TSO SMART end of the actual single strand.')
 copied_strand = initial.product("Representative first ISPCR copy")
 paired_scene = Scene()
 paired_scene.strand("switched", list(native), label=native.name)
 paired_scene.anneal("copy", list(copied_strand), to="switched",
                     pair=(isp_body.segments[0].name, "copied TSO ISPCR contact"),
                     unpaired=tuple(segment.name for segment in copied_strand if segment.is_role_token()),
                     label=copied_strand.name)
 paired=g.product('rna_preamp_duplex','Representative duplex after first copy',M.MOLECULAR,
                  state=paired_scene,chemical_state=copied_strand)
 g.react('rna_preamp_first','Copy the switched strand within the ISPCR program',
         K.EXTENSION,((switched,I.TEMPLATE),(isp,I.STRUCTURAL),(kapa,I.CATALYST)),
         (paired,),geometry=initial)
 rna=g.product('rna_preamp_out','Handle-flanked cytoplasmic cDNA amplicons',
               M.MOLECULAR,state=paired.state,chemical_state=paired.chemical_state)
 primer=PCRPrimer('ISPCR',ISPCR,anneal_nt=len(ISPCR))
 g.react('rna_preamp','Amplify the duplex with ISPCR',K.PCR,
         ((paired,I.TEMPLATE),(isp,I.STRUCTURAL),(kapa,I.CATALYST)),(rna,),
         geometry=PCRGeometry.symmetric(paired.chemical_state,primer,statement='The same printed ISPCR '
             'primer binds opposing SMART ends after the first copy. Both copies are '
             'within the same polymerase program; the RNA and junction remain symbolic.'))
 rna=clean('rna_pre_cleanup','Purify cytoplasmic cDNA',rna,setting='0.7× AMPure cleanup')
 rna_input_source = 'LiMCA cited Protocol Exchange v1, Part 1, steps 2.3 and 3.1'
 assay_sample = g.product('pre_tagment_qubit_sample','cDNA aliquot for Qubit',M.QC,state=rna.state)
 measured_stock = g.product('pre_tagment_stock','Purified cDNA retained for preparation',
                           M.MOLECULAR,state=rna.state)
 g.react('allocate_pre_tagment_qc','Sample purified cDNA for Qubit',
         K.SPLIT,((rna,I.TEMPLATE),),(assay_sample,measured_stock),
         changes_molecule=False,source=rna_input_source)
 instrument = inp('pre_tagment_qubit','Qubit fluorometer')
 measured_sample = g.product('pre_tagment_qubit_result','Measured cDNA aliquot',M.QC)
 concentration = g.product('pre_tagment_concentration','Measured cDNA concentration',M.CONDITION)
 g.react('measure_pre_tagment_cdna','Measure cDNA concentration',
         K.GENERIC,((assay_sample,I.TEMPLATE),(instrument,I.CONDITION)),
         (measured_sample,concentration),changes_molecule=False,source=rna_input_source)
 g.mark_terminal(Terminal(measured_sample.id,Disposition.QC,'Separate analytical sample.'))
 tagment_input = g.product('rna_tagment_input','Selected cDNA for TD502 tagmentation',
                           M.MOLECULAR,state=rna.state)
 unused = g.product('rna_tagment_remainder','Purified cDNA outside the selected input',
                     M.MOLECULAR,state=rna.state)
 g.react('allocate_rna_tagment_input','Select the cDNA input using its measured concentration',
         K.SPLIT,((measured_stock,I.TEMPLATE),(concentration,I.CONDITION)),(tagment_input,unused),
         changes_molecule=False,source=rna_input_source)
 g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'The source does not assign a downstream fate.'))
 g.declare_reviewed_scope(('allocate_pre_tagment_qc',instrument.id,'measure_pre_tagment_cdna',
                           'allocate_rna_tagment_input'),rna_input_source)
 tag=inp('rna_loaded','TD502 transferred s5/s7 arm architecture',M.ADAPTER,td502_loaded_ends())
 tn=inp('rna_tn5','TruePrep TTE/TTBL transposition system',M.CATALYST)
 rna=op('rna_tag','Transfer s5 and s7 arms at opposite 5′ ends of a cDNA fragment',K.TAGMENTATION,
        tagment_input,((tag,I.STRUCTURAL),(tn,I.CATALYST)),td502_gapped_fragment())
 stop=inp('rna_stop','TruePrep TS stop buffer')
 rna=op('rna_stop_step','Quench the TD502 transposition reaction',K.QUENCHING,rna,((stop,I.CONDITION),),rna.state)
 f=inp('rna_i5','UDP0001 i5 representative primer',M.OLIGO,RNA_I5_PRIMER)
 r=inp('rna_i7','UDP0001 i7 representative primer',M.OLIGO,RNA_I7_PRIMER)
 q=inp('rna_q5','Source Q5 master mix',M.CATALYST)
 filled_scene=Scene.duplex(list(RNA_FILLED), label='Inferred gap-filled cDNA fragment')
 rna,f,r,q=extend_in_tube('rna_extend','Fill both staggered gaps in the Q5 indexing mix',
                           rna,f,r,q,filled_scene,
                           setting='Author protocol v1 initial extension at 72 °C for 5 min',
                           chemical_state=RNA_FILLED)
 indexed=g.product('rna_index_out','Representative dual-indexed cytoplasmic library',M.MOLECULAR,
                   state=Scene.duplex(list(RNA_LIB),label=RNA_LIB.name),chemical_state=RNA_LIB)
 program=inp('rna_index_program','Nine cycles in the same Q5 indexing program')
 geometry=PCRGeometry.exact(
     RNA_FILLED, PCRPrimer(RNA_I5_PRIMER.name, UDP5, len(nx.S5), inferred=True),
     PCRPrimer(RNA_I7_PRIMER.name, UDP7, len(nx.S7), inferred=True),
     statement='INFERRED — the printed UDP primers contact opposite s5 and s7 arms. '
               'Their retained tails install both physical termini on the amplified library.',
     amplicon_id=indexed.id,
 )
 g.react('rna_index','Install the P5 and P7 ends by UDP indexing PCR',K.PCR,
         ((rna,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(q,I.CATALYST),(program,I.CONDITION)),
         (indexed,),geometry=geometry,source=UDP_SOURCE)
 g.declare_reviewed_scope(('rna_loaded','rna_tn5','rna_tag','rna_stop','rna_stop_step'), TRUEPREP_SOURCE + '; ' + UDP_SOURCE)
 g.declare_reviewed_scope(('rna_i5','rna_i7','rna_q5','rna_extend','rna_index',program.id), UDP_SOURCE)
 rna=indexed
 def pool_independent_libraries(key, library, label, provenance):
  peer_view = Scene()
  peer_view.strand("peer libraries", [role("Independently indexed " + label + " libraries; members unassigned")])
  peers = g.input(key + "_others", "Other independently indexed " + label + " libraries",
                  M.MOLECULAR, state=peer_view, source=provenance)
  view = deepcopy(library.state)
  peer_strand = peers.state.strands["peer libraries"]
  view.strand("peer libraries", peer_strand.segs, label="Separate library molecules in this pool")
  pooled = g.product(key + "_pool", "Pooled " + label + " cell libraries",
                     M.MOLECULAR, state=view)
  g.react(key + "_pooling", "Pool independently indexed " + label + " libraries",
          K.POOL, ((library,I.TEMPLATE),(peers,I.TEMPLATE)), (pooled,),
          changes_molecule=False, source=provenance)
  return pooled

 pool=pool_independent_libraries("rna", rna, "RNA",
                                 "Published Wu et al. LiMCA Methods, Library construction, JATS line 201")
 rna=clean('rna_dcc','Purify the pooled RNA library',pool,setting='DCC-5 purification')
 rna=clean('rna_size1','Select the RNA-library size fraction',rna,setting='Defining paper 0.6× selection')
 rna=clean('rna_size2','Recover the selected RNA library',rna,setting='Defining paper 0.2× recovery',
           retained='Size-selected cytoplasmic library')
 rna_qc=g.product('rna_library_qc','Purified RNA-library aliquot for Qubit',M.QC)
 rf=g.product('rna_library',RNA_LIB.name,M.LIBRARY,state=rna.state,chemical_state=RNA_LIB)
 g.react('rna_retain','Reserve a post-selection RNA-library aliquot for Qubit',K.SPLIT,
         ((rna,I.TEMPLATE),),(rna_qc,rf),changes_molecule=False,
         source='LiMCA cited Protocol Exchange v1, Part 1, step 3.8; 2024 paper selection retained.')
 qc_source = 'LiMCA cited Protocol Exchange v1, Part 1, step 3.8'
 quantifier = g.input('rna_library_qubit', 'Qubit fluorometer', M.CONDITION, source=qc_source)
 measured = g.product('rna_library_qc_measured', 'Post-selection library concentration measurement',
                      M.QC)
 g.react('measure_rna_library', 'Quantify the separate purified RNA-library aliquot',
         K.GENERIC, ((rna_qc,I.TEMPLATE),(quantifier,I.CONDITION)), (measured,),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(measured.id,Disposition.QC,'Post-selection cDNA-library quantification.'))
 g.declare_reviewed_scope((quantifier.id,'measure_rna_library'),qc_source)
 # Nuclear3C then source-defined META20/META40/index operations.
 fix=inp('pfa','8 µL 2.5% paraformaldehyde; 10 min at room temperature')
 nuc=op('fix','Fix the nuclear fraction',K.CROSS_LINKING,nuc,((fix,I.CONDITION),),nuc.state)
 glycine=inp('nuclear_glycine','10 µL 0.25 M glycine quench')
 quench_beads=inp('nuclear_quench_beads','0.2 µL magnetic beads in the glycine addition',M.MOLECULAR)
 nuc=op('quench_nuclear_fix','Quench fixation with the glycine and bead mixture',K.QUENCHING,nuc,
        ((glycine,I.CONDITION),(quench_beads,I.STRUCTURAL)),nuc.state)
 nuc=clean('recover_quenched_nucleus','Recover the quenched nucleus',nuc,
           setting='Pellet and remove 17 µL of supernatant')
 nuc=clean('nuc_wash','Wash and retain the nuclear pellet',nuc,
           setting='Wash with Hi-C lysis buffer, repellet and retain the 3 µL preparation')

 perm=inp('nuc_permeabilization','0.3%SDS62°C10min;Triton37°C15min');nuc=op('permeabilize','Permeabilize nuclearpellet',K.PERMEABILIZATION,nuc,((perm,I.CONDITION),),nuc.state)
 nl=inp('nlaiii','NlaIII37°C2h',M.CATALYST);nuc=op('digest','Cut with NlaIII to expose 3′ CATG ends',K.DIGESTION,nuc,((nl,I.CATALYST),),cut_scene())
 nuc=clean('digest_wash','Recover the digested nucleus',nuc,
           setting='Pellet, remove 17 µL of supernatant and wash with T4 buffer')
 lig=inp('ligase','T4DNA ligaseRT2.5h',M.CATALYST);nuc=op('ligate','Join contacting restriction fragments',K.PROXIMITY_LIGATION,nuc,((lig,I.CATALYST),),contact_scene())
 nuc=clean('ligate_wash','Recover the ligated nuclear material',nuc,
           setting='Pellet and remove 18 µL of supernatant')
 prot=inp('qp','QIAGENprotease/DTTTriton50°C1h65°C1h70°C15min',M.CATALYST);nuc=op('lyse','Release the nuclear contact DNA',K.DEPROTEINIZATION,nuc,((prot,I.CATALYST),),contact_scene())
 meta=inp('meta_adapter','equal20sourceMETAtransferoligos annealedwithME19; example13bpoverlap',M.ADAPTER,meta_adapter());tn=inp('meta_tn5','VazymeTn5assembledRT30min;transposition55°C10min',M.CATALYST)
 nuc=op('meta_tag','Tagment nuclear contact DNA with META20',K.TAGMENTATION,nuc,((meta,I.STRUCTURAL),(tn,I.CATALYST)),nuclear_state('META tagged'))
 remove=inp('meta_protease','NaCl/EDTA/QIAGENprotease50°C30min70°C15min',M.CATALYST);nuc=op('meta_remove','Remove Tn5 with protease',K.DEPROTEINIZATION,nuc,((remove,I.CATALYST),),nuc.state)
 meta20_examples=Scene()
 for name, sequence in (('META20-1', META20_1), ('META20-2', META20_2)):
  meta20_examples.strand(name, [Segment(name+' amplification tag', sequence[:-13], feature=META_FEATURE),
                                Segment(name+' common 3′ arm', sequence[-13:])],
                         label='Representative oligo in the META20 pool')
 m20=inp('meta20_primers','One source 20-member META20 primer pool',M.OLIGO,meta20_examples)
 q=inp('meta_q5','Q5/MgCl2 amplification mix',M.CATALYST)
 forward=g.product('meta20_forward','Forward-side primer contribution from the META20 pool',
                   M.OLIGO,state=m20.state)
 reverse=g.product('meta20_reverse','Reverse-side primer contribution from the META20 pool',
                   M.OLIGO,state=m20.state)
 g.react('meta20_roles','Show the two primer roles available from the same META20 addition',
         K.GENERIC,((m20,I.TEMPLATE),),(forward,reverse),changes_molecule=False)
 nuc,forward,reverse,q=extend_in_tube('meta_extend','Extend the META-tagged nuclear DNA',
        nuc,forward,reverse,q,nuclear_state('META extended'),setting='Initial extension at 72 °C')
 nuc=pcr('meta_pcr','Preamplify the extended nuclear DNA with META20',nuc,forward,reverse,q,
         nuclear_state('META preamp'),cycles=13,
         reason='The two primer contributions come from the same twenty-member pool. '
                'The physical template is the preceding extension product. Which pool members occupy '
                'individual tagged ends and the sequence of those first copies remain unresolved.')
 for n in (1,2):
  ex=inp('exo'+str(n),'ExoI37°C30min80°C20min',M.CATALYST)
  nuc=op('exo_step'+str(n),'Digest unused amplification primers',K.DIGESTION,nuc,((ex,I.CATALYST),),
         nuc.state,chemical_state=nuc.chemical_state)
  if n==1:
   pool_view = Scene()
   for name, sequence in (('META40-1', META40_1), ('META40-4', META40_4)):
    pool_view.strand(name, [Segment(name, sequence)], label='Example order from the META40 pool')
   meta40 = inp('meta40_mix','One source META40 primer pool',M.OLIGO,pool_view)
   mf = g.product('meta40_f','Forward-side member from the META40 pool',M.OLIGO,state=META40_1)
   mr = g.product('meta40_r','Reverse-side member from the same META40 pool',M.OLIGO,state=META40_4)
   g.react('allocate_meta40','Both META40 primer contributions come from the same mix',K.GENERIC,
           ((meta40,I.TEMPLATE),),(mf,mr),changes_molecule=False)
   meta40_q5=inp('meta40_q5','Fresh Q5 mix for META40 adaptor incorporation',M.CATALYST)
   g.declare_reviewed_scope((meta40_q5.id,), META40_SOURCE)
   nuc=pcr('meta40_pcr','Incorporate the META40 adapter arms',nuc,mf,mr,meta40_q5,nuclear_state('META40'),
           cycles=2,chemical_state=META40_TEMPLATE,
           reason='The printed META40 primer examples append a sequencing arm to each matching META20 member. The exact occupied native pair remains open.')
  else:
   df=inp('dm5','DM5xx family, member unassigned',M.OLIGO,DM5_PRIMER)
   dr=inp('dm7','DM7xx family, member unassigned',M.OLIGO,DM7_PRIMER)
   dm_q5=inp('dm_q5','Fresh Q5 mix for the DM indexing PCR',M.CATALYST)
   program=inp('dna_index_program','Two cycles in the DM indexing mix')
   indexed_scene=Scene.duplex(list(DNA_LIB),label=DNA_LIB.name,
                              unpaired=tuple(part.name + "'" for part in DNA_LIB if part.is_role_token()))
   indexed=g.product('dna_index_out',DNA_LIB.name,M.MOLECULAR,
                     state=indexed_scene,chemical_state=DNA_LIB)
   geometry=PCRGeometry.exact(
       nuc.chemical_state, PCRPrimer(DM5_PRIMER.name,DM5_PRIMER.top(),33,inferred=True),
       PCRPrimer(DM7_PRIMER.name,DM7_PRIMER.top(),32,inferred=True),
       statement='The named DM families have inferred 33- and 32-base contacts on the '
                 'printed META40 duplex. Their 5′ tails supply the fixed P5 and P7 ends.',
       amplicon_id=indexed.id)
   g.react('dna_index','Install the P5 and P7 ends by DM indexing PCR',K.PCR,
           ((nuc,I.TEMPLATE),(df,I.STRUCTURAL),(dr,I.STRUCTURAL),(dm_q5,I.CATALYST),(program,I.CONDITION)),
           (indexed,),geometry=geometry,source=DM_SOURCE,relations=(MolecularRelation.PCR_PRODUCT,))
   g.declare_reviewed_scope((dm_q5.id,program.id,df.id,dr.id,'dna_index'),DM_SOURCE)
   nuc=indexed
 nuc=clean('dna_dcc','Purify the indexed nuclear library',nuc,setting='Per-well DCC-5 cleanup with 20 µL elution')
 nuclear_pool_source = "LiMCA cited Protocol Exchange v1, Part 2 step 6 nuclear DNA purification"
 aliquot = g.product("dna_pool_qc_aliquot", "Analytical aliquot of the purified single-nucleus library",
                     M.QC, state=nuc.state)
 retained = g.product("dna_pool_retained", "Purified library available for nuclear pooling",
                      M.MOLECULAR, state=nuc.state)
 g.react("allocate_nuclear_pool_qc", "Withdraw a Qubit aliquot before pooling the nuclear libraries",
         K.SPLIT, ((nuc,I.TEMPLATE),), (aliquot,retained),
         changes_molecule=False, source=nuclear_pool_source)
 qubit = g.input("dna_pool_qubit", "Qubit fluorometer for the individual nuclear library",
                 M.CONDITION, source=nuclear_pool_source)
 measured = g.product("dna_pool_qc_measured", "Quantified individual nuclear library aliquot", M.QC)
 g.react("measure_nuclear_pool_qc", "Quantify the separate purified nuclear aliquot",
         K.GENERIC, ((aliquot,I.TEMPLATE),(qubit,I.CONDITION)), (measured,),
         changes_molecule=False, source=nuclear_pool_source)
 g.mark_terminal(Terminal(measured.id,Disposition.QC,"Analytical volume and pooling normalization are unassigned."))
 g.declare_reviewed_scope(("allocate_nuclear_pool_qc",qubit.id,"measure_nuclear_pool_qc"),
                          nuclear_pool_source)
 pool=pool_independent_libraries("dna", retained, "nuclear", nuclear_pool_source)
 nuc=clean('dna_cleanup','Recover the pooled nuclear library',pool,setting='0.8× AMPure cleanup after pooling',
           retained='Purified nuclear library pool')
 df=g.product('dna_library',DNA_LIB.name,M.LIBRARY,state=nuc.state);g.react('dna_retain','Retainnuclearfraction',K.GENERIC,((nuc,I.TEMPLATE),),(df,),changes_molecule=False)
 reads = {'Read 1': 150, 'Read 2': 150}
 g.sequence(rf, SequencingPlan(library=RNA_LIB, primers=RNA_READ_PRIMERS, acquired_roles=tuple(reads),
                               read_lengths=reads, read_uses={role: 'include' for role in reads},
                               limitation='UDP0001 illustrates the common RNA ends and ten-base index regions. '
                                          'Actual index members, index read cycles and the instrument-specific i5 read remain open.'))
 g.sequence(df, SequencingPlan(library=DNA_LIB, primers=DNA_CANDIDATE_PRIMERS,
                               acquired_roles=tuple(reads),read_lengths=reads,
                               limitation='The 150-base nuclear mates support genomic contact mapping. '
                                          'The DM family arms and eight-base index positions are inferred from the named '
                                          'primer families and their META40 contacts. Exact index members, occupied '
                                          'sequencing primers and acquired index cycles remain open.'))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('cell','soft_lysis','separate','rt_primer','ssii','rt','tso','switch','ispcr','kapa','rna_preamp_first','rna_preamp','rna_pre_cleanup','rna_pre_cleanup_selection','rna_others','rna_pooling','rna_dcc','rna_dcc_selection','rna_size1','rna_size1_selection','rna_size2','rna_size2_selection','rna_retain','rna_library','pfa','fix','nuclear_glycine','nuclear_quench_beads','quench_nuclear_fix',
          'recover_quenched_nucleus','recover_quenched_nucleus_selection','nuc_wash','nuc_wash_selection','nuc_permeabilization','permeabilize','nlaiii','digest','digest_wash','digest_wash_selection','ligase','ligate','ligate_wash','ligate_wash_selection','qp','lyse','meta_adapter','meta_tn5','meta_tag','meta_protease','meta_remove','meta20_primers','meta20_roles','meta_q5','meta_extend','meta_pcr','exo1','exo_step1','meta40_mix','allocate_meta40','meta40_pcr','exo2','exo_step2','dna_dcc','dna_dcc_selection','dna_others','dna_pooling','dna_cleanup','dna_cleanup_selection','dna_retain','dna_library')
def oligos():return ('oligo-dT—5′-'+RT_HANDLE+'T30VN-3′','TSO-LNA—5′-'+TSO_DNA+'rGrG+G-3′','ISPCR—5′-'+ISPCR+'-3′','META20-1—5′-'+META20_1+'-3′','META20-2—5′-'+META20_2+'-3′','19bpME—5′-'+ME19+'-3′','META40-1—5′-'+META40_1+'-3′','META40-4—5′-'+META40_4+'-3′','UDP0001i5—5′-'+UDP5+'-3′','UDP0001i7—5′-'+UDP7+'-3′')
