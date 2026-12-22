"""Protocol-owned native declaration; source boundaries stay local."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry,PCRPrimer
import crispr as cr
import illumina as il
import seqprimers as sp
TITLE='lentiCRISPR v2 library construction and validation'
NOTES='01_lenticrispr-v2.html'
SOURCE='Sanjana,Shalem andZhang, <a href="https://doi.org/10.1038/nmeth.3047">NatureMethods2014</a>, published manuscriptPMC4486245 and published MOESM647 SupplementaryMethods286–340; depositedAddgene52961 map for invariantcassette components; July2014 GeCKO readout-primer workbook, sheet “GeCKO plasmid readout”, whose header names lentiCRISPRv2 and which prints the v2 adaptor pair and the barcoded Illumina pairs.'
SUMMARY='The original study builds a pooled plasmid library from synthesized guide oligos, then sequences duplicate barcoded validationPCRs. This is plasmid representation QC; a later screen genomicDNA readout is a separate protocol.'
CAVEAT='Native pooled-library chemistry follows the published supplement. An empty depositedvector map verifies only its invariant hU6/scaffold components; it is not an experimentally cloned guide member. Insert member sequences and exactGibsonjunctions remain unassigned, and representative clonedguide geometry is INFERRED. The QC readout is INFERRED: the publication prints neither its adapter-adding primers nor its barcodes, so the drawn library is the July2014 workbook pair for v2 plasmid readout — an author original of the same year whose header names lentiCRISPRv2 — rather than a primer set the publication itself states. The publication names one16cycle amplification and does not enumerate its reactions, while the workbook requires an initial v2 adaptorPCR; the drawn two-reaction route follows the workbook and the cycle split stays unassigned. Drawn barcode members stand for the source’s duplicate reactions. The two interior vector spans are measured placeholders from the deposited52961 map. A150-cycle kit does not establish the actualRead1/Read2/index allocation. The superseded preprint is not an active source.'
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_ENDING='Original source validation: MiSeq withv3 150-cycle kit and independent10%PhiX control; duplicate barcodedPCR populations assess bias. The distribution of150cycles over run roles remains unassigned, and loaded sequencing primers are the compatible standardTruSeq sites rather than verified loaded oligos. The workbook’s own “length in read” columns give33 bases ahead of the guide for its forward primers and26 for its reverse primers, which the drawn library reproduces. The separately sourced compatible screen readout has its own <a href="../joung-one-pcr-crispr-screen-readout__10.1038+nprot.2017.016/joung-one-pcr-crispr-screen-readout.html">Joung one-PCR page</a>.'
ARRAY_F = "TAACTTGAAAGTATTTCGATTTCTTGGCTTTATATATCTTGTGGAAAGGACGAAACACCG"
ARRAY_R = "ACTTTTTCAAGTTGATAACGGACTAGCCTTATTTTAACTTGCTATTTCTAGCTCTAAAAC"

# July 2014 GeCKO readout-primer workbook, sheet "GeCKO plasmid readout". Its header
# note covers plasmid sequencing and names lentiCRISPRv2 explicitly: v1 and
# lentiGuide-Puro take one PCR with the Illumina primers, while v2 takes "an initial
# PCR using the adaptor primers to add the needed sites for a second PCR".
ADAPTOR_F = "AATGGACTATCATATGCTTACCGTAACTTGAAAGTATTTCG"
ADAPTOR_R_TAIL = "TCTACTATTCTTTCCCCTGCACTGT"   # the reverse priming site it installs
ADAPTOR_R_SITE = "TGTGGGCGATGTGCGCTCTG"        # its own v2 vector footprint
# Workbook forward/reverse Illumina pairs; each pair shares one 8-nt barcode. Twelve
# are printed; the two drawn here stand for the source's duplicate QC reactions.
QC_STAGGERS = {1: ("T", "T"), 2: ("AT", "AT")}
QC_BARCODES = {1: "AAGTAGAG", 2: "ACACGATC"}
# Deposited 52961 spans between the printed footprints.
ADAPTOR_F_TO_U6_BP = 7
SCAFFOLD_TO_ADAPTOR_BP = 64

GUIDE=feature('guide','guide_barcode','unknown')
# Only these invariant hU6/scaffold components are reused; deposited original
# confirms both. The map's filler is not an experimentally cloned guide member.
U6=cr.U6_UPSTREAM+cr.U6_3PRIME
SCAFFOLD=cr.SCAFFOLD_V1

QC_INDEXES={n:feature('qc_replicate_'+str(n),'sample_index','whitelist',whitelist='July2014 GeCKO workbook forward/reverse pairs F01-F12 and R01-R12',note='source independently barcoded validation-PCR population; the drawn member is the workbook pair representing replicate '+str(n)) for n in (1,2)}
HU6_SITE=U6[-23:]+cr.U6_PLUS1
if not ARRAY_F.endswith(HU6_SITE[-len(HU6_SITE):]) and HU6_SITE not in ARRAY_F:raise ValueError('source hU6 readout site decomposition')
SEQ_PRIMERS=(sp.TRUSEQ['R1'],sp.TRUSEQ['R2'])

def adaptor_amplicon():
 """INFERRED workbook adaptor-PCR product; printed footprints, measured interior spans."""
 return Construct([Segment('v2Adaptor_F footprint',ADAPTOR_F),
  Segment('vector span to hU6','N'*ADAPTOR_F_TO_U6_BP,placeholder=True,inferred=True),
  Segment('hU6 component',U6),Segment('PolIII +1 G','G'),
  Segment('representative20ntguide','N'*20,placeholder=True,inferred=True,feature=GUIDE),
  Segment('scaffold component',SCAFFOLD),
  Segment('vector span to adaptor site','N'*SCAFFOLD_TO_ADAPTOR_BP,placeholder=True,inferred=True),
  Segment('v2Adaptor_R footprint',ADAPTOR_R_SITE),
  Segment('installed reverse priming site',revcomp(ADAPTOR_R_TAIL))],
  name='INFERRED v2 adaptor-PCR product')

def qc_library(n):
 """INFERRED barcoded QC daughter for replicate n; P5/P7 from the workbook pair."""
 fwd,rev=QC_STAGGERS[n];bc=QC_BARCODES[n]
 return Construct([Segment('P5',il.P5),Segment('Read1 arm',il.TRUSEQ_P5_FULL[len(il.P5):]),
  Segment('forward stagger',fwd),Segment('8nt barcode',bc,feature=QC_INDEXES[n]),
  Segment('hU6 site through +1 G',HU6_SITE),
  Segment('representative20ntguide','N'*20,placeholder=True,inferred=True,feature=GUIDE),
  Segment('scaffold component',SCAFFOLD),
  Segment('vector span to adaptor site','N'*SCAFFOLD_TO_ADAPTOR_BP,placeholder=True,inferred=True),
  Segment('v2Adaptor_R footprint',ADAPTOR_R_SITE),
  Segment('installed reverse priming site',revcomp(ADAPTOR_R_TAIL)),
  Segment('reverse stagger rc',revcomp(rev)),
  Segment('Read2 arm rc',revcomp(il.TRUSEQ_READ2)),
  Segment('same barcode at the i7 position',revcomp(bc)),
  Segment('P7 rc',il.P7_RC)],name='INFERRED barcodedQC library replicate'+str(n))

def qc_forward(n):
 fwd,_=QC_STAGGERS[n]
 return il.TRUSEQ_P5_FULL+fwd+QC_BARCODES[n]+HU6_SITE

def qc_reverse(n):
 _,rev=QC_STAGGERS[n]
 return il.P7+QC_BARCODES[n]+il.TRUSEQ_READ2+rev+ADAPTOR_R_TAIL

def guide_inventory(sc):
 sc.strand('guide_inventory',[role('source guide-identity inventory; native width/strand placement unassigned',molecular_feature=GUIDE)],label='unplaced identifier inventory; not another physical polymer')

def dna_state(stage):
 sc=Scene()
 if stage=='empty':
  sc.strand('vector',[role('native circular context with cPPT/CTS upstream of hU6'),Segment('hU6 component',U6),role('deposited cloning filler; native cut/end chemistry unassigned'),Segment('scaffold component',SCAFFOLD),role('remaining native vector context')],label='partial empty-vector molecular view; no inserted guide yet')
 elif stage in ('plasmid','genome','screen'):
  prefix=[role('native genomic leftflank; integration sites/copy number unassigned')] if stage!='plasmid' else [role('native circular vector leftcontext; cPPT/CTS upstreamofhU6')]
  suffix=[role('native genomic rightflank')] if stage!='plasmid' else [role('native circular vector rightcontext')]
  parts=prefix+[Segment('hU6 component',U6),Segment('representative extraG','G',inferred=True),Segment('representative20ntguide','N'*20,placeholder=True,inferred=True,feature=GUIDE),Segment('scaffold component',SCAFFOLD)]+suffix
  sc.strand('DNA',parts,label='INFERRED representative inserted-guide locus; integration/circular context not completed')
  sc.strand('other',[role('possible independent unreacted/original DNA, assemblyinsert/filler, oligos, RNA andcellular polymers; class recovery unassigned')])
 else:
  sc.strand('DNA',[role(stage+' native DNA population; full sequence and molecular ends unassigned')]);sc.strand('other',[role('possible independent co-carried DNA/RNA/oligos; class recovery unassigned')])
 if stage.startswith('nativeQC'):guide_inventory(sc)
 return sc

def bounded(g,x,why):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,why))

def oligos():
 yield 'ArrayF:5′-'+ARRAY_F+'-3′; construction primer'
 yield 'ArrayR:5′-'+ARRAY_R+'-3′; construction primer'

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def condition(i,label,kind=M.CONDITION,state=None):return g.input(i,label,kind,state=state)
 def process(i,label,kind,x,state,reagents=(),**kw):
  y=g.product(i+'_out',label,M.MOLECULAR,state=state);g.react(i,label,kind,((x,I.TEMPLATE),*reagents),(y,),**kw);return y
 def cleanup(i,label,x,state=None):
  medium=condition(i+'_selection',label,M.SELECTION);y=g.product(i+'_out','retained '+x.label,M.MOLECULAR,state=state or x.state);w=g.product(i+'_waste','physically unretained fraction',M.WASTE)
  g.react(i,label,K.CLEANUP,((x,I.TEMPLATE),(medium,I.SELECTION)),(y,w),changes_molecule=False);g.discard(w,'Physically unretained sourcefraction; no complete class-specific depletion asserted.');return y
 arraystate=Scene();arraystate.strand('native',[role('microarray-synthesized protected oligonucleotide population; sourcefull-length74nt class',length_bp=74)])
 guide_inventory(arraystate)
 array=g.input('array_oligos','source programmablemicroarray protectedguidepool',M.OLIGO,state=arraystate,primary=True)
 deprotect=condition('deprotection','28–30%ammoniumhydroxide overnight65°C')
 poolstate=Scene();poolstate.strand('pool',[role('released/deprotected single-strand guidepool; sequence/overhangs unassigned',length_bp=74)]);poolstate.strand('other',[role('possible shorter synthesisproducts anddeprotection constituents')])
 guide_inventory(poolstate)
 x=process('release','Cleave anddeprotect sourcearrayproducts',K.CHEMICAL_CONVERSION,array,poolstate,((deprotect,I.CONDITION),))
 dry=condition('dry_te','dry thenresuspend in30µlTE')
 x=process('dry_resuspend','Dry andresuspend synthesisproducts',K.GENERIC,x,x.state,((dry,I.CONDITION),),changes_molecule=False);x=cleanup('oligo_cleanup','SourceQIAquickspincolumn',x)
 f=condition('array_f','ArrayF',M.OLIGO,Construct([Segment('ArrayF',ARRAY_F)]));r=condition('array_r','ArrayR',M.OLIGO,Construct([Segment('ArrayR',ARRAY_R)]));pol=condition('array_pol','PhusionHSFlex; source63°C/15s/20cycles',M.CATALYST)
 ampstate=Scene();ampstate.strand('amplicon',[role('source140bp dsDNApoolPCRclass; native member sequence unassigned',length_bp=140)]);ampstate.strand('other',[role('possible unreacted originals/shorter oligos; subsequent recoveryunassigned')])
 guide_inventory(ampstate)
 amp=g.product('array_pcr_out','source poolPCRdaughters and possible originals',M.MOLECULAR,state=ampstate)
 g.react('array_pcr','Source74ntpool amplification;20cycles',K.PCR,((x,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST)),(amp,),geometry=PCRGeometry.unavailable(x.state,reason='Actual ss synthesispool and possible shortproducts enter PCR; no completed140bp product is used as its template. Native member sequences remain unassigned.'))
 insert=cleanup('insert_gel','Source2%E-GelEX;retain140bpband',amp)
 vector=g.input('vector','native emptylentiCRISPRv2 backbone',M.MOLECULAR,state=dna_state('empty'),primary=True)
 nuc=condition('bsmbi','sourceBsmBI(Fermentas)',M.CATALYST)
 digested=dna_state('BsmBI-opened backbone plus independent excisedfiller')
 digested.strand('filler',[role('independent excisedfiller fragment; stillpresent beforegel recovery')])
 opened=process('digest','Digest sourcevector withBsmBI',K.DIGESTION,vector,digested,((nuc,I.CATALYST),))
 phosph=condition('fastap','sourceFastAP37°C2h',M.CATALYST)
 dephos=Scene();dephos.strand('backbone',[role('native cutvector backbone with both strand5OH; overhangbases unassigned')],mod5='OH');dephos.strand('filler',[role('independent excisedfiller; dephosphorylated mixture, not yet gelremoved')],mod5='OH')
 opened=process('dephosphorylate','Dephosphorylate nativebackbone mixture',K.DEPHOSPHORYLATION,opened,dephos,((phosph,I.CATALYST),))
 retained=Scene();retained.strand('backbone',[role('gelretained nativebackbone, both strand5OH; cutgeometryunassigned')],mod5='OH');retained.strand('possible_carried',[role('possible co-migrating filler/otherDNA; sourcegeldoesnot establishcompletepurity')])
 opened=cleanup('backbone_gel','Source1%E-GelEX;retainbackbone',opened,state=retained)
 gibson=condition('gibson','source20µlNEBGibsonmixture;10nginsert+25ngbackbone',M.CATALYST)
 cloned=g.product('cloned','INFERRED representative pooledguide-bearing vector',M.MOLECULAR,state=dna_state('plasmid'),inferred=True)
 assembly_res=g.product('assembly_other','unassembled/other sourceassemblyclasses',M.MOLECULAR,state=opened.state)
 g.react('gibson_assembly','INFERRED — sourcepooledGibsonassembly',K.MAGIC,((opened,I.TEMPLATE),(insert,I.STRUCTURAL),(gibson,I.CATALYST)),(cloned,assembly_res),reason='Published source specifies pooledGibsonassembly. Individual synthesized74ntmember and nativeoverlap/junction states are not reconstructed; an individualguide-duplex ligation is not substituted.');bounded(g,assembly_res,'Assembly doesnotphysicallyremove unassembledvector/insert/otherproducts; recoveryunassigned.')
 rule=condition('transform_allocation','source0.5µlassembly into25µlelectrocompetentLucigencells')
 aliquot=g.product('transform_aliquot','0.5µlactualassembly aliquot',M.MOLECULAR,state=cloned.state);remainder=g.product('assembly_remainder','unsampledassembly remainder',M.MOLECULAR,state=cloned.state)
 g.react('sample_assembly','Allocate sourceassemblyaliquot',K.SAMPLING,((cloned,I.TEMPLATE),(rule,I.CONDITION)),(aliquot,remainder),changes_molecule=False);bounded(g,remainder,'Sourceunsampledassembly remainder is notprescribeddiscard.')
 selection=condition('bacteria','electrocompetentLucigencells/sourcecarbenicillinplates',M.SELECTION)
 colonies=g.product('colonies','INFERRED source selected colonyplasmidpopulations',M.MOLECULAR,state=dna_state('plasmid'),inferred=True)
 failed=g.product('not_recovered','unrecovered noncolonyfraction',M.WASTE)
 g.react('transform_select','INFERRED — sourceparalleltransformations andcolonyselection',K.SELECTION,((aliquot,I.TEMPLATE),(selection,I.SELECTION)),(colonies,failed),changes_molecule=False);g.discard(failed,'Physicalfraction not recovered withselectedcolonies; no statementthat plasmidfree cells/molecules arechemicallydestroyed.')
 prep=condition('maxiprep_reagent','sourceEndotoxinFreePlasmidMaxiprep(Qiagen)',M.SELECTION)
 library=g.product('plasmid_library','INFERRED source pooledmaxipreppedplasmidlibrary',M.MOLECULAR,state=dna_state('plasmid'),inferred=True);w=g.product('maxiprep_waste','physicallyunretainedextractionfraction',M.WASTE)
 g.react('maxiprep','INFERRED — scrape/combinecolonies andextractsourceplasmids',K.EXTRACTION,((colonies,I.TEMPLATE),(prep,I.SELECTION)),(library,w));g.discard(w,'Sourcephysicalnonretainedextractionfraction; classpurityunassigned.')
 duplicate_rule=condition('duplicate_rule','sourceindependentlybarcoded duplicatevalidationPCRs; aliquotvolumesunassigned')
 aliquots=[g.product('qc_input_'+str(n),'sourcevalidationPCRreplicate'+str(n),M.MOLECULAR,state=library.state) for n in (1,2)]
 rest=g.product('plasmid_rest','plasmidlibrary notallocatedtoQC',M.MOLECULAR,state=library.state)
 g.react('split_qc','Allocate independent sourceQCduplicateinputs',K.SPLIT,((library,I.TEMPLATE),(duplicate_rule,I.CONDITION)),(*aliquots,rest),changes_molecule=False);bounded(g,rest,'Plasmidlibraryremainder outsidevalidationQC; subsequentphysicalfateunassigned.')
 qc_pol=condition('qc_pol','sourcePhusionFlashHighFidelity16cycles',M.CATALYST)
 qc_libraries=[]
 adf=condition('v2_adaptor_f','workbook v2Adaptor_F; binds the vector7bp upstream ofhU6',M.OLIGO,Construct([Segment('v2Adaptor_F',ADAPTOR_F)]))
 adr=condition('v2_adaptor_r','workbook v2Adaptor_R; installs the reverse priming site downstream of the cassette',M.OLIGO,Construct([Segment('installed reverse priming site',ADAPTOR_R_TAIL),Segment('v2 vector footprint',ADAPTOR_R_SITE)]))
 for n,x in enumerate(aliquots,1):
  tag=str(n)
  adapted=Scene.duplex(list(adaptor_amplicon()),label='INFERRED adaptor-PCR product; the installed reverse site is the only non-vector end')
  adapted.strand('possible_plasmids',[role('possible co-carried original plasmidDNA and primers; recovery before the second reaction unassigned',molecular_feature=GUIDE)])
  amp=g.product('qc_adapted_'+tag,'INFERRED adaptor-PCR product forreplicate'+tag,M.MOLECULAR,state=adapted,inferred=True)
  plasmid_rest=g.product('qc_originals_'+tag,'nativeplasmidtemplates andnonselectedclasses',M.MOLECULAR,state=x.state)
  g.react('qc_adaptor_pcr_'+tag,'INFERRED — workbook initialv2 adaptorPCR installs the reverse priming site',K.PCR,((x,I.TEMPLATE),(adf,I.STRUCTURAL),(adr,I.STRUCTURAL),(qc_pol,I.CATALYST)),(amp,plasmid_rest),geometry=PCRGeometry.unavailable(x.state,reason='Actual nativeplasmidDNA is theinput. The publication names only a16cycle amplification "with primers to add adaptors" and does not enumerate its reactions; the July2014 workbook supplies this initial v2 adaptorPCR. Its forward primer is fully vector-matched, so only the reverse site is installed. Cycle split between the two reactions, and the first-cycle geometry on circular plasmid, remain unassigned.'));bounded(g,plasmid_rest,'PCR leavesoriginalplasmids/otherclasses chemicallypresent; subsequentphysicalrecoveryunassigned.')
  library=qc_library(n)
  f=condition('qc_f_'+tag,'workbook forward Illumina primerF0'+tag+'; adds P5, the Read1 arm, a stagger and the8nt barcode',M.OLIGO,Construct([Segment('P5',il.P5),Segment('Read1 arm',il.TRUSEQ_P5_FULL[len(il.P5):]),Segment('forward stagger',QC_STAGGERS[n][0]),Segment('8nt barcode',QC_BARCODES[n],feature=QC_INDEXES[n]),Segment('hU6 site through +1 G',HU6_SITE)]))
  r=condition('qc_r_'+tag,'workbook reverse Illumina primerR0'+tag+'; adds P7, the same8nt barcode at the i7 position and the Read2 arm',M.OLIGO,Construct([Segment('P7',il.P7),Segment('8nt barcode',QC_BARCODES[n]),Segment('Read2 arm',il.TRUSEQ_READ2),Segment('reverse stagger',QC_STAGGERS[n][1]),Segment('installed site',ADAPTOR_R_TAIL)]))
  daughter=Scene.duplex(list(library),label='INFERRED barcodedQC library; P5 and P7 from the workbook pair')
  daughter.strand('possible_adapted',[role('possible co-carried adaptor-PCR originals and primers; source states no cleanup between the reactions')])
  out=g.product('qc_library_'+tag,'INFERRED barcodedQC libraryreplicate'+tag,M.LIBRARY,state=daughter,inferred=True)
  g.react('qc_pcr_'+tag,'INFERRED — sourceindependent16cyclevalidationPCR attaches the Illumina arms and the replicate barcode',K.PCR,((amp,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(qc_pol,I.CATALYST)),(out,),geometry=PCRGeometry.exact(adaptor_amplicon(),PCRPrimer('F0'+tag,qc_forward(n),anneal_nt=len(HU6_SITE)),PCRPrimer('R0'+tag,qc_reverse(n),anneal_nt=len(ADAPTOR_R_TAIL)),statement='Both workbook sites are nested inside the adaptor-PCR product: the forward primer binds the hU6 3′ end through the PolIII +1 G, and the reverse binds the site the adaptor PCR installed. The two interior vector spans are measured placeholders from the deposited52961 map.'))
  qc_libraries.append(out)
 if True:
  library=qc_library(1)
  mixed=Scene.duplex(list(library),label='INFERRED loaded pool; replicate1 shown, both barcoded replicates present')
  mixed.strand('possible_other_replicate',[role('the independent replicate2 library, carrying its own8nt barcode at the same two positions',molecular_feature=GUIDE)])
  pool=g.product('loaded_library','INFERRED pooled barcodedQC libraries as loaded',M.LIBRARY,state=mixed,inferred=True)
  g.react('pool_qc','INFERRED — load both barcoded replicates together',K.POOL,tuple((x,I.TEMPLATE) for x in qc_libraries),(pool,),changes_molecule=False,reason='The publication barcodes the duplicate reactions "to allow quantification of bias introduced by PCR" and reports one MiSeq run, which is why they carry distinct barcodes; it does not state the pooling step or its ratio explicitly. Both replicate libraries remain physically present in the loaded material.')
  g.sequence(pool,SequencingPlan(library=library,primers=SEQ_PRIMERS,acquired_roles=('Read 1',),unassigned_roles=('Read 2',),limitation='Publishedsource duplicatebarcoded plasmidQC;MiSeqv3 150-cyclekit and10%PhiX, with no printed split of those cycles over read roles. The publication prints neither the adapter-adding primers nor the barcodes: this library is the July2014 workbook pair for v2 plasmid readout, an author original of the same year whose header names lentiCRISPRv2, not a primer set the publication itself states. Read1 crosses the stagger, the barcode and the24nt hU6 site before the guide. The same barcode also sits at the canonical i7 position, but the source reports no index read and demultiplexes computationally.'))
 reviewed=('array_oligos','deprotection','release','dry_te','dry_resuspend','oligo_cleanup_selection','oligo_cleanup','array_f','array_r','array_pol','array_pcr','insert_gel_selection','insert_gel','vector','bsmbi','digest','fastap','dephosphorylate','backbone_gel_selection','backbone_gel','gibson','gibson_assembly','transform_allocation','sample_assembly','bacteria','transform_select','maxiprep_reagent','maxiprep','plasmid_library','duplicate_rule','split_qc','qc_pol','v2_adaptor_f','v2_adaptor_r','qc_adaptor_pcr_1','qc_adapted_1','qc_f_1','qc_r_1','qc_pcr_1','qc_adaptor_pcr_2','qc_adapted_2','qc_f_2','qc_r_2','qc_pcr_2','qc_library_1','qc_library_2','pool_qc','loaded_library')
 g.declare_reviewed_scope(reviewed,SOURCE)
 return g.require_publishable()

EXTRA_MOLECULAR_STATES=(('Deposited empty-vector molecular components',Construct(list(dna_state('empty').strands['vector'].segs),name='deposited emptyvector context'),'Source-deposited empty-vector view; hU6/scaffold components and cPPT ordering are source-qualified. Unknown context/filler spans have no assigned length; this is not a cloned-guide member.'),)
