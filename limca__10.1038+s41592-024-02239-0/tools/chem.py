"""LiMCA2024 native compartment-specific chemistry, cited pex2423v1 scope explicit."""
from copy import deepcopy
from chemdraw import Construct,Scene,Segment,feature,revcomp,complement_segments
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,Terminal,Disposition,SequencingPlan
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
import seqprimers as sp
TITLE='LiMCA — source-separated cytoplasm and nuclear contacts'
NOTES='01_limca.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-024-02239-0">Wu et al., Nature Methods2024</a>; directly cited pex2423v1 protocol and its original attachedLiMCAOligos workbook.'
SUMMARY='The 5 µl cytoplasmic supernatant and nuclear pellet from one cell follow distinct Smart-seq2/TruePrep and NlaIII/META20 routes. PE150 reads report transcript sequence from the cytoplasm and genomic contacts from the nucleus. Tube labels pair the libraries by cell. Native index acquisition is unassigned.'
CAVEAT='Version scope: primary2024Methods oligo-dT preheat72°C5min and RNA0.6×/0.2×selection are selected; citedauthorprotocolv1 says70°C5min and0.55×/0.25×. These ordinary source-version differences are not silently merged. The v1 workbook supplies native Smartseq2/META/UDP components. Printed META20transfer strands end in13ntME sequence while the companion ME is19nt; the drawing preserves13bppairing and6ntcompanion overhang, without appending missing bases or proving loaded transposase geometry. The nuclear preamplification accounts for two opposing primer roles from one 20-member META20 pool. Native insertion, occupied PCR sites and DM5xx/DM7xx index assembly remain unassigned. Molecularindex widths are separate from acquisition; no generic8nt shell.'
RT_HANDLE='AAGCAGTGGTATCAACGCAGAGTAC'
TSO_DNA='AAGCAGTGGTATCAACGCAGAGTACAT'
ISPCR='AAGCAGTGGTATCAACGCAGAGT'
META20_1='AGAAGCCGTGTGCCGGTCTAAGATGTGTATAAG'
META20_2='ATCGTGCGGACGAGACAGCAAGATGTGTATAAG'
ME19='CTGTCTCTTATACACATCT'
META40_1='ACACTCTTTCCCTACACGACGCTCTTCCGATCT'+META20_1
META40_2='GACTGGAGTTCAGACGTGTGCTCTTCCGATCT'+META20_1
UDP5='AATGATACGGCGACCACCGAGATCTACACTCGTGGAGCGTCGTCGGCAGCGTC'
UDP7='CAAGCAGAAGACGGCATACGAGATCGCTCAGTTCGTCTCGTGGGCTCGG'
META_FEATURE=feature('limca.meta_family','inline_barcode','whitelist',whitelist='source20META amplification tagfamily',note='technical amplification tag family; not a sourcecellbarcode or UMI claim')
CELL_INDEX=feature('limca.cell_library','sample_index','unknown',note='percell tube/library indexmember, DNAindexwidth unassigned')
RNA5=feature('limca.rna_i5','sample_index','whitelist',whitelist='sourceUDP family',note='UDP0001example10ntphysicalcode; acquisitionunassigned')
RNA7=feature('limca.rna_i7','sample_index','whitelist',whitelist='sourceUDP family',note='UDP0001example10ntphysicalcode; acquisitionunassigned')
SEQ_PRIMERS=()
SHOW_READ_CONTENT=False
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

def native_state(kind,stage,indexed=False):
 sc=Scene()
 parts=[role('native '+stage+' endA'),role(kind+' DNA/contact/copy extent unassigned')]
 if kind=='nuclear':parts.insert(1,role('sourceMETA tagfamily; member/orientation unassigned',molecular_feature=META_FEATURE))
 if indexed:
  parts.extend([role('native i5libraryindex',molecular_feature=RNA5 if kind=='RNA' else CELL_INDEX),role('native i7libraryindex',molecular_feature=RNA7 if kind=='RNA' else CELL_INDEX)])
 sc.strand('native DNA',parts,label='actual '+kind+' population; '+stage)
 sc.strand('residuals',[role('possible sourceoriginalRNA/DNA, native primers, priorcopies and offproducts; physical recovery unassigned')],label='independent possible residual lineages');return sc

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
RNA_LIB=Construct([role('native RNAendA'),role('transcriptinsert'),role('native UDPi5',length_bp=10,molecular_feature=RNA5),role('native UDPi7',length_bp=10,molecular_feature=RNA7)],name='LiMCA RNA native endpoint')
DNA_LIB=Construct([role('native META/DMendA'),role('META amplificationtag',molecular_feature=META_FEATURE),role('NlaIIIcontactinsert'),role('native cell-libraryindexregion',molecular_feature=CELL_INDEX)],name='LiMCA nuclear native endpoint')
FINAL_LIBRARY=None
FINAL_LIBRARIES=(('RNA native reference',RNA_LIB,(),'Source components; complete nativeassembly unassigned.',SEQUENCING_ENDING),('Nuclear native reference',DNA_LIB,(),'Source META/DM assembly unassigned.',SEQUENCING_ENDING))
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def op(i,l,k,x,extra,state):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state);g.react(i,l,k,((x,I.TEMPLATE),*extra),(y,));return y
 def extend_in_tube(i, label, template, forward, reverse, mix, state, *, setting):
  program = inp(i+'_program', setting)
  g.declare_reviewed_scope((program.id,), SOURCE)
  extended = g.product(i+'_out', label, M.MOLECULAR, state=state)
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
 def pcr(i,l,x,f,r,pol,state,*,cycles,reason=None):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state)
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
 tag=inp('rna_loaded','nativeVazymeTD502loadedends; strandsunassigned',M.ADAPTER);tn=inp('rna_tn5','TruePrepTTE/TTBL55°C10min;selected5ng',M.CATALYST)
 rna=op('rna_tag','Tagment the cDNA amplicons',K.TAGMENTATION,tagment_input,((tag,I.STRUCTURAL),(tn,I.CATALYST)),native_state('RNA','tagged'))
 stop=inp('rna_stop','2.5µlTSstopbuffer');rna=op('rna_stop_step','Stop source transposition',K.QUENCHING,rna,((stop,I.CONDITION),),rna.state)
 f=inp('rna_i5','UDP0001i5 familyexample; selectedmemberunassigned',M.OLIGO,UDP5);r=inp('rna_i7','UDP0001i7 familyexample; selectedmemberunassigned',M.OLIGO,UDP7);q=inp('rna_q5','sourceQ5mastermix',M.CATALYST)
 rna,f,r,q=extend_in_tube('rna_extend','Extend the tagmented cDNA in the indexing mix',
                           rna,f,r,q,native_state('RNA','extended'),
                           setting='Author protocol v1 initial extension at 72 °C for 5 min')
 rna=pcr('rna_index','Index and amplify the cytoplasmic library',rna,f,r,q,native_state('RNA','indexed',True),
         cycles=9,reason='This PCR receives the product of the preceding extension in the same '
                'program. The shown UDP examples do not identify the study members or their '
                'occupied sites on the tagmented molecules.')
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
 rf=g.product('rna_library',RNA_LIB.name,M.LIBRARY,state=rna.state)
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
 nuc=op('meta_tag','Tagment nuclear contact DNA with META20',K.TAGMENTATION,nuc,((meta,I.STRUCTURAL),(tn,I.CATALYST)),native_state('nuclear','META tagged'))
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
        nuc,forward,reverse,q,native_state('nuclear','META extended'),setting='Initial extension at 72 °C')
 nuc=pcr('meta_pcr','Preamplify the extended nuclear DNA with META20',nuc,forward,reverse,q,
         native_state('nuclear','META preamp'),cycles=13,
         reason='The two primer contributions come from the same twenty-member pool. '
                'The physical template is the preceding extension product. Which pool members occupy '
                'individual tagged ends and the sequence of those first copies remain unresolved.')
 for n in (1,2):
  ex=inp('exo'+str(n),'ExoI37°C30min80°C20min',M.CATALYST)
  nuc=op('exo_step'+str(n),'Digest unused amplification primers',K.DIGESTION,nuc,((ex,I.CATALYST),),nuc.state)
  if n==1:
   mf=inp('meta40_f','META40-1example sourcepool',M.OLIGO,META40_1);mr=inp('meta40_r','META40-2example sourcepool',M.OLIGO,META40_2)
   nuc=pcr('meta40_pcr','Incorporate the META40 adapter arms',nuc,mf,mr,q,native_state('nuclear','META40'),cycles=2)
  else:
   df=inp('dm5','DM5xxnativeindexprimer; fullsource/memberunassigned',M.OLIGO);dr=inp('dm7','DM7xxnativeindexprimer; fullsource/memberunassigned',M.OLIGO)
   nuc=pcr('dna_index','Index the nuclear library with DM primers',nuc,df,dr,q,native_state('nuclear','indexed',True),cycles=2)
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
 for x,lib in ((rf,RNA_LIB),(df,DNA_LIB)):g.sequence(x,SequencingPlan(library=lib,acquired_roles=('Read 1','Read 2'),read_lengths={'Read 1':150,'Read 2':150},limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('cell','soft_lysis','separate','rt_primer','ssii','rt','tso','switch','ispcr','kapa','rna_preamp_first','rna_preamp','rna_pre_cleanup','rna_pre_cleanup_selection','rna_loaded','rna_tn5','rna_tag','rna_stop','rna_stop_step','rna_i5','rna_i7','rna_q5','rna_extend','rna_index','rna_others','rna_pooling','rna_dcc','rna_dcc_selection','rna_size1','rna_size1_selection','rna_size2','rna_size2_selection','rna_retain','rna_library','pfa','fix','nuclear_glycine','nuclear_quench_beads','quench_nuclear_fix',
          'recover_quenched_nucleus','recover_quenched_nucleus_selection','nuc_wash','nuc_wash_selection','nuc_permeabilization','permeabilize','nlaiii','digest','digest_wash','digest_wash_selection','ligase','ligate','ligate_wash','ligate_wash_selection','qp','lyse','meta_adapter','meta_tn5','meta_tag','meta_protease','meta_remove','meta20_primers','meta20_roles','meta_q5','meta_extend','meta_pcr','exo1','exo_step1','meta40_f','meta40_r','meta40_pcr','exo2','exo_step2','dm5','dm7','dna_index','dna_dcc','dna_dcc_selection','dna_others','dna_pooling','dna_cleanup','dna_cleanup_selection','dna_retain','dna_library')
def oligos():return ('oligo-dT—5′-'+RT_HANDLE+'T30VN-3′','TSO-LNA—5′-'+TSO_DNA+'rGrG+G-3′','ISPCR—5′-'+ISPCR+'-3′','META20-1—5′-'+META20_1+'-3′','19bpME—5′-'+ME19+'-3′','META40-1—5′-'+META40_1+'-3′','META40-2—5′-'+META40_2+'-3′','UDP0001i5—5′-'+UDP5+'-3′','UDP0001i7—5′-'+UDP7+'-3′')
