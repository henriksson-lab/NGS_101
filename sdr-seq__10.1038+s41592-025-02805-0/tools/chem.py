"""SDR-seq native V2 mixed droplets and source-specific library PCRs."""
from chemdraw import Construct, Scene, Segment, feature, complement_segments, revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
TITLE='SDR-seq — source V2 matched DNA/RNA libraries'
NOTES='01_sdr_seq.html'
SOURCE=('<a href="https://doi.org/10.1038/s41592-025-02805-0">'
        'Lindenhofer et al., Nature Methods (2025)</a>, Supplementary Tables 1–3, and '
        '<a href="https://doi.org/10.17504/protocols.io.6qpvr9q43vmk/v1">'
        'detailed protocol v1 (11 August 2025)</a>.')
SUMMARY='In situ barcoded RT precedes Tapestri v2 celllysis and mixed droplet multiplexPCR. The recoveredmixedDNA/cDNA population supplies both R2N-DNA and R2-RNA indexing reactions; aliquoting does not physicallypurify modalities.'
CAVEAT='SelectedV2 source design, not V1proof-of-concept which usedR2N onbothbranches. PublishedTable3 usesV2RTprimer names forPOP althoughTable1 suppliesV1 sequences withoutGACACGTC; actualPOP sequence remains unresolved. Detailedv1 RNAindexPCR table labels reverseprimerR2N whileits narrative and publishedV2Table2 specifyRNA R2; thismodel usesR2. MainMethods RTmix says500mMdNTPs whiledetailedprotocol table states500µM perbase; selecteddetailed500µM. MainMethods namesMaximaHMinus EP0752 whiledetailedprotocolMaterials listsEP0751; enzymefamilyisretainedwithoutresolvingcatalogidentity. NativeTapestribead sequences/linker topology/PCRpolymerase and unreadv2guide workups stayunassigned. Readlengths beloware explicitdetailedv1recommendations, not inferred from physicalindices. No geneediting experiment is partofthislibrary graph.'
CS='GTACTCGCAGTAGTC'
RNA_FORWARD=CS+'GACACGTC'
R2N='GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG'
R2='GTGACTGGAGTTCAGACGTGT'
P5='AATGATACGGCGACCACCGAGATCTACAC'
P7='CAAGCAGAAGACGGCATACGAGAT'
R1N_INDEX_ARM='TCGTCGGCAGCGTC'
R2N_INDEX_ARM='GTCTCGTGGGCTCGG'
RT_SAMPLE=feature('sdr.rt_sample','sample_index','whitelist',whitelist='publishedV2RTsamplebarcodefamily',note='representativeRT_primer1_8 TCGCCTTA')
UMI=feature('sdr.umi','umi','random')
CELL1=feature('sdr.cell1','cell_barcode','unknown',group='sdr.cell',part='1')
CELL2=feature('sdr.cell2','cell_barcode','unknown',group='sdr.cell',part='2')
I5=feature('sdr.i5','sample_index','whitelist',whitelist='sourceV2Nextera_R1N_S50x')
I7=feature('sdr.i7','sample_index','whitelist',whitelist='sourceV2N70x')
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SHOW_READ_CONTENT=False
SEQUENCING_ENDING='Detailedv1 recommendsDNA161/161/i5=8/i7=8 andRNA76/46/i5=8/i7=8; exactexperimentrunmask notuniversallyassigned. Gene/panelgenotype/qualityfilters arecomputational.'
READ_SPECS=(sp.read_spec('Read 1','161DNA /76RNA','dna:cellbarcode+amplicon;RNA:cellbarcode,RTsamplebarcode,N8UMI','extract_then_include'),sp.read_spec('Read 2','161DNA /46RNA','dna/RNAamplicon','include'),sp.read_spec('Index 1 (i7)',8,'librarysampleindex bothlibraries','demultiplex'),sp.read_spec('Index 2 (i5)',8,'librarysampleindex bothlibraries','demultiplex'))
def rt_parts():return [Segment('V2CS/amplificationhandle',RNA_FORWARD),Segment('sourceRTsamplebarcodeexample','TCGCCTTA',feature=RT_SAMPLE),Segment('N8UMI','N'*8,feature=UMI),Segment('dT16','T'*16),Segment('VNanchor','VN',placeholder=True)]
def cell_parts():
 return [role('Cell barcode 1; width unassigned', molecular_feature=CELL1),
         role('Variable linker, 14–17 bases'),
         role('Cell barcode 2; width unassigned', molecular_feature=CELL2),
         role('15-base constant linker; exact sequence unassigned', length_bp=15)]
def ss(name,parts):
 sc=Scene();sc.strand(name,parts,label='source5′→3′DNAoligo');return sc

def mixture(stage):
 sc=Scene()
 sc.strand('originalgenome',[role('original genomicDNA; sourcefixation/nativefragmentextentunassigned')],label='independentoriginalDNA')
 sc.strand('originalRNA',[role('originalpolyARNAwithphysicalU orretainedprocessingproducts; RNAfateunassigned')],label='independentRNA')
 if stage!='fixed':sc.strand('RTcDNA',[*rt_parts(),role('antisensetranscriptcDNA; actual firststrand')],label='originalRTprimer+newnormalDNAcDNA; possibleoriginal retained')
 if stage in ('dropletPCR','dnaindexed','rnaindexed'):
  d=[*cell_parts(), role('Genomic target and adjoining capture region; ends unassigned'),
     Segment('Copied gDNA R2N overhang', revcomp(R2N), inferred=True)]
  r=[*cell_parts(), role('Copied capture junction; exact boundary open'),
     role('Retained RT sample barcode', length_bp=8, molecular_feature=RT_SAMPLE),
     role('Retained UMI', length_bp=8, molecular_feature=UMI), role('Targeted cDNA'),
     Segment('Copied RNA R2 overhang', revcomp(R2), inferred=True)]
  if stage in ('dnaindexed','rnaindexed'):
   selected=d if stage=='dnaindexed' else r
   selected.insert(0, role('Installed i5 sample index', length_bp=8, molecular_feature=I5))
   selected.append(role('Installed i7 sample-index complement', length_bp=8, molecular_feature=I7))
  sc.strand('gDNAcopies',d,label='INFERRED — forward-derived gDNA strand; '+('preferentiallyDNAindexamplified' if stage=='dnaindexed' else 'co-carriedtargetclass'))
  sc.strand('rnacopies',r,label='INFERRED — forward-derived cDNA strand; '+('preferentiallyRNAindexamplified' if stage=='rnaindexed' else 'co-carriedtargetclass'))
 sc.strand('residualoligos',[role('independentfreeprimers/beadoligos/offtargetDNA orhydrolysates; noassumedphysicaldiscard')],label='independentpotentialcarryover')
 return sc

def oligos():
 return [f'<b>V2RT_primer1_8</b>:5′-{RNA_FORWARD}TCGCCTTANNNNNNNNTTTTTTTTTTTTTTTTVN-3′',f'<b>Droplet_amplification_fwd</b>:5′-{RNA_FORWARD}-3′',f'<b>gDNAforward</b>:5′-{CS}-gdna_specific-3′',f'<b>gDNAreverse</b>:5′-{R2N}-gdna_specific-3′',f'<b>Nextera_R1N_S502</b>:5′-{P5}CTCTCTAT{R1N_INDEX_ARM}-3′',f'<b>DNA_N701</b>:5′-{P7}TCGCCTTA{R2N_INDEX_ARM}-3′',f'<b>RNA_N701</b>:5′-{P7}TCGCCTTA{R2}-3′']
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def op(i,l,k,x,extra,state,reason=None):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state);g.react(i,l,k,((x,I.TEMPLATE),*extra),(y,),**({'reason':reason} if reason else {}),**({'changes_molecule':False} if k==K.GENERIC else {}));return y
 def clean(i,l,x):
  selection=inp(i+'_selection',l,M.SELECTION)
  retained=g.product(i+'_out',l+' retained fraction',M.MOLECULAR,state=x.state)
  waste=g.product(i+'_waste','Physical nonretained fraction; composition unassigned',M.WASTE)
  g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(selection,I.SELECTION)),(retained,waste))
  g.discard(waste,'Physical cleanup waste; the retained fraction may still contain other molecular classes.')
  return retained
 cell=g.input('fixed_cells','sourcefixed/permeabilizedcell input; selectedglyoxalroute',M.BIOLOGICAL,state=mixture('fixed'),primary=True)
 rtprimer=inp('rt_primer','sourceV2RT_primer1_8 representativefamily',M.OLIGO,ss('RTprimer',rt_parts()))
 rt=inp('rt_enzyme','MaximaHMinus;sourceprimaryEP0752; detailedmaterialsEP0751catalogdifference retainedunassigned',M.CATALYST)
 rtconditions=inp('rt_conditions','500µMdNTPeach;10min50°C,3cycles8/15/20/30/42/50°C,final50°C5min')
 x=op('rt','Copy RNA in situ with a barcoded poly(dT) primer',K.REVERSE_TRANSCRIPTION,cell,((rtprimer,I.STRUCTURAL),(rt,I.CATALYST),(rtconditions,I.CONDITION)),mixture('RT'))
 other=inp('other_rt_wells','independentRTwells pooledbeforeTapestri',M.MOLECULAR,mixture('RT'))
 pooled=g.product('pooled_rt','physicalpooledRTcells',M.MOLECULAR,state=x.state);g.react('pool_rt','PoolRTcells into10mlPBS/1%BSA',K.POOL,((x,I.TEMPLATE),(other,I.TEMPLATE)),(pooled,),changes_molecule=False)
 x=clean('rt_wash','500g5mincellpellet;resuspendMissionBioCellBuffer;count/dilute4000–8000cells/µl',pooled)
 device=inp('device','Tapestriv2 firstdropletencapsulation')
 enc=g.product('encapsulated','firstdropletpopulation; actualmixedcells',M.MOLECULAR,state=x.state)
 unused=g.product('unallocated_cells','possibleunallocatedsourcecells; amountunassigned',M.MOLECULAR,state=x.state)
 g.react('encapsulate','Encapsulate sourcecells in firstdropletpopulation',K.PARTITION,((x,I.TEMPLATE),(device,I.CONDITION)),(enc,unused));g.mark_terminal(Terminal(unused.id,Disposition.UNRESOLVED,'Unallocatedpopulation notassumedphysicallydestroyed.'));x=enc
 protease=inp('proteinase_k','sourceproteinaseK firstdropletlysis/digestion',M.CATALYST)
 x=op('lyse_digest','Lyse/digest firstdropletcells; nativeconditionsbounded',K.DEPROTEINIZATION,x,((protease,I.CATALYST),),x.state)
 f=inp('gdna_forward','CS–gdna_specific sourcepool',M.OLIGO,ss('gDNAforward',[Segment('sourceCS',CS),role('gDNAtargetspecific3arm')]))
 rf=inp('rna_forward','sourceDroplet_amplification_fwd',M.OLIGO,ss('rnaforward',[Segment('sourceV2forward',RNA_FORWARD)]))
 dr=inp('gdna_reverse','sourceR2N–gdna_specific',M.OLIGO,ss('gDNAreverse',[Segment('R2N',R2N),role('gDNAtargetspecific3arm')]))
 rr=inp('rna_reverse','sourceR2–cDNA_specific; panelmembersunassigned',M.OLIGO,ss('rnareverse',[Segment('knownRNAindexbindingprefix',R2),role('remainingnativeR2overhang/targetspecificarm; completepanelprimerunassigned')]))
 bead=inp('bead','MissionBiobarcodingbead; nativeorderedbases/photo-linkerunassigned',M.OLIGO,ss('beadnative',[role('sourcecellbarcode/nativeCScomplementcontext',molecular_feature=CELL1),role('secondcellbarcodecomponent',molecular_feature=CELL2)]))
 pcrpol=inp('droplet_polymerase','Tapestriv2 nativePCRpolymeraseunassigned',M.CATALYST)
 fuse=inp('fusion_conditions','Second dropletfusion addsforwardpools/PCRreagents/barcodingbead; nativefusionconditionsunassigned')
 x=op('fuse','Second droplet:addbarcodebead/forwardPCRmix toactualmixedlysate',K.GENERIC,x,((f,I.STRUCTURAL),(rf,I.STRUCTURAL),(dr,I.STRUCTURAL),(rr,I.STRUCTURAL),(bead,I.STRUCTURAL),(fuse,I.CONDITION)),x.state)
 release_source = 'SDR-seq cited protocols.io v1 step 9; Mission Bio Tapestri V2 PN 3354G, step 5'
 uv=g.input('uv_condition','UV exposure of the intact barcoding droplet',M.CONDITION,source=release_source)
 barcode_primer = g.product('released_barcode_primer', 'Cleaved barcode-bearing primer contribution',
                            M.OLIGO, state=bead.state, inferred=True)
 released = g.product('uv_out', 'Mixed droplets after barcode-primer release',
                      M.MOLECULAR, state=x.state)
 g.react('uv', 'Release bead barcode primers within the droplet before PCR', K.CHEMICAL_CONVERSION,
         ((x, I.TEMPLATE), (uv, I.CONDITION)), (released, barcode_primer), source=release_source,
         reason='The primer is a co-present product of photorelease. Its linker and exact '
                'native sequence remain open, and no separate primer recovery is asserted.')
 x = released
 y=g.product('mixed_amplicons','jointcellbarcodedgDNA/cDNAamplicons pluspossibleoriginals',M.MOLECULAR,state=mixture('dropletPCR'))
 g.react('droplet_pcr','Add the cell barcode to DNA and cDNA by targeted droplet PCR',K.PCR,((x,I.TEMPLATE),(f,I.STRUCTURAL),(rf,I.STRUCTURAL),(dr,I.STRUCTURAL),(rr,I.STRUCTURAL),(barcode_primer,I.STRUCTURAL),(pcrpol,I.CATALYST)),(y,),geometry=PCRGeometry.unavailable(x.state,reason='The actual droplets contain genomic DNA, first-strand cDNA, RNA and released barcode primers. Panel-specific first copies and full primer contacts remain unassigned.'))
 breaker=inp('breaker','Emulsion-breaking condition; native workup details outside the modeled scope')
 y=op('break_emulsion','Break the emulsion to release the mixed PCR products',K.GENERIC,y,((breaker,I.CONDITION),),y.state)
 y=clean('recover_amplicons','Clean up the mixed PCR products (Tapestri v2 guide, step 6)',y)
 dna=g.product('dna_aliquot','15µl recoveredmixedamplicons forDNAindexPCR',M.MOLECULAR,state=y.state)
 rna=g.product('rna_aliquot','15µl recoveredmixedamplicons forRNAindexPCR',M.MOLECULAR,state=y.state)
 rem=g.product('remaining_amplicons','unallocatedrecoveredmixedamplicons',M.MOLECULAR,state=y.state)
 rule=inp('split_rule','15µl inputeachindexPCR; allocationdoesnotpurifymodalities')
 g.react('split_index_inputs','Takephysicalmixedaliquots fordistinctoverhangPCRs',K.SAMPLING,((y,I.TEMPLATE),(rule,I.CONDITION)),(dna,rna,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Unallocatedmixedmaterialnotassumeddestroyed.'))
 i5=inp('index_i5','V2Nextera_R1N_S502 representative8ntfamily',M.OLIGO,ss('i5',[Segment('P5',P5),Segment('sourcei5example','CTCTCTAT',feature=I5),Segment('R1Narm',R1N_INDEX_ARM)]))
 di7=inp('dna_i7','V2Nextera_R2N_N701 representative8ntfamily',M.OLIGO,Construct([Segment('P7',P7),Segment('sourcei7example','TCGCCTTA',feature=I7),Segment('R2Narm',R2N_INDEX_ARM)], name='Representative DNA i7 primer'))
 ri7=inp('rna_i7','V2Illumina_R2_N701; selectR2 pertext/Table2, notdetailedRNA tableR2N',M.OLIGO,Construct([Segment('P7',P7),Segment('sourcei7example','TCGCCTTA',feature=I7),Segment('R2arm',R2)], name='Representative RNA i7 primer'))
 index_source = 'Cited SDR-seq protocols.io v1, step 10.1, pp. 16–17'
 dna_i5=g.product('dna_i5_aliquot','R1N-i5 aliquot for the DNA PCR',M.OLIGO,state=i5.state)
 rna_i5=g.product('rna_i5_aliquot','R1N-i5 aliquot for the RNA PCR',M.OLIGO,state=i5.state)
 g.react('allocate_i5','Use a separate portion of the common R1N-i5 stock in each PCR',
         K.SPLIT,((i5,I.TEMPLATE),),(dna_i5,rna_i5),changes_molecule=False,source=index_source)
 g.declare_reviewed_scope(('allocate_i5',),index_source)
 for name,input_,forward,reverse,stage,lens in [('dna',dna,dna_i5,di7,'dnaindexed',{'Read 1':161,'Read 2':161,'Index 1 (i7)':8,'Index 2 (i5)':8}),('rna',rna,rna_i5,ri7,'rnaindexed',{'Read 1':76,'Read 2':46,'Index 1 (i7)':8,'Index 2 (i5)':8})]:
  mix=g.input(name+'_index_mix','25 µL Mission Bio Library PCR MM (2×) for this indexing reaction',
              M.MOLECULAR,source=index_source)
  enzyme=g.product(name+'_index_enzyme','Polymerase in the allocated master mix',M.CATALYST)
  other=g.product(name+'_index_components','Other co-present components of the allocated mix',M.MOLECULAR)
  g.react(name+'_index_inventory','Identify contributions in the allocated master mix',K.GENERIC,
          ((mix,I.TEMPLATE),),(enzyme,other),changes_molecule=False,source=index_source)
  g.declare_reviewed_scope((mix.id,name+'_index_inventory'),index_source)
  output=g.product(name+'_indexed',name+'preferentialindexedcopies withpossibleotherclasses',M.MOLECULAR,state=mixture(stage))
  # Published Extended Data Fig. 3e assigns the R2N/R2 sites to the recovered amplicon classes.
  overhang_strand = 'gDNAcopies' if name == 'dna' else 'rnacopies'
  local_geometry = StrandPCRGeometry(
      input_.state,
      (PCRStrandContact(overhang_strand, reverse.id, reverse.state, len(reverse.state.segments[-1])),),
      'INFERRED — the printed reverse indexing arm pairs at the copied R2N/R2 tail of '
      'the selected amplicon class. The opposite site and population occupancy remain open.',
  )
  g.react(name+'_index_pcr',f'Index the {name.upper()} amplicon class in the mixed input',K.PCR,((input_,I.TEMPLATE),(forward,I.STRUCTURAL),(reverse,I.STRUCTURAL),(enzyme,I.CATALYST),(other,I.STRUCTURAL)),(output,),geometry=local_geometry,source=index_source)
  output=clean(name+'_cleanup','Clean up the indexed library (Tapestri v2 guide, step 7.7)',output)
  analytical=g.product(name+'_qc_sample','Analytical aliquot of the cleaned '+name+' library',M.QC)
  retained=g.product(name+'_qc_stock','Cleaned '+name+' library retained after QC sampling',M.MOLECULAR,state=output.state)
  g.react(name+'_allocate_qc','Reserve a separate library aliquot for the Bioanalyzer',K.SPLIT,
          ((output,I.TEMPLATE),),(analytical,retained),changes_molecule=False)
  instrument=g.input(name+'_bioanalyzer','Bioanalyzer analysis shown in source Step 10.3',M.CONDITION)
  trace=g.product(name+'_qc_trace','Measured '+name+' library size profile',M.QC)
  g.react(name+'_measure_qc','Measure the size profile of the indexed library aliquot',K.GENERIC,
          ((analytical,I.TEMPLATE),(instrument,I.CONDITION)),(trace,),changes_molecule=False)
  g.mark_terminal(Terminal(trace.id,Disposition.QC,'Source Step 10.3 shows this modality’s example trace.'))
  g.declare_reviewed_scope((name+'_allocate_qc',instrument.id,name+'_measure_qc'),SOURCE+'; protocols.io Step 10.3')
  lib=g.product(name+'_library',name+'sequencinglibrary; co-recoveredclassesnotassumedabsent',M.LIBRARY,state=output.state)
  g.react(name+'_retain','Retain'+name+'nativeindexedlibrary',K.GENERIC,((retained,I.TEMPLATE),),(lib,),changes_molecule=False)
  uses = {'Read 1': 'extract_then_include' if name == 'dna' else 'extract',
          'Read 2': 'include', 'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'}
  g.sequence(lib, SequencingPlan(read_lengths=lens, acquired_roles=tuple(lens),
                                 read_length_basis='recommended', read_uses=uses, limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('fixed_cells','rt_primer','rt_enzyme','rt_conditions','rt','other_rt_wells','pool_rt','rt_wash_selection','rt_wash','device','encapsulate','proteinase_k','lyse_digest','gdna_forward','rna_forward','gdna_reverse','rna_reverse','bead','droplet_polymerase','fusion_conditions','fuse','uv_condition','uv','droplet_pcr','breaker','break_emulsion','recover_amplicons_selection','recover_amplicons','split_rule','split_index_inputs','index_i5','dna_i7','rna_i7','dna_index_pcr','rna_index_pcr','dna_cleanup_selection','dna_cleanup','rna_cleanup_selection','rna_cleanup','dna_retain','rna_retain','dna_library','rna_library')
