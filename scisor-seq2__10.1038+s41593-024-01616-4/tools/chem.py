"""Protocol-owned native molecules and source-bounded graph."""
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, revcomp, feature, oligo
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE=''
def population(*rows):
 sc=Scene()
 for key,parts,label in rows:sc.strand(key,tuple(parts),label=label)
 return sc
def recover(g,key,x,label):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+x.label,M.MOLECULAR,state=x.state)
 waste=g.product(key+'_waste','physical non-retained supernatant/washes',M.WASTE)
 g.react(key,label,K.CLEANUP,((x,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Actual non-retained fraction; complete species-specific depletion is not asserted.')
 return kept
def unresolved(g,x,reason):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,reason))
def op(g,key,x,label,kind,state,reagent,port=I.CATALYST):
 out=g.product(key+'_out',label,M.MOLECULAR,state=state)
 g.react(key,label,kind,((x,I.TEMPLATE),(reagent,port)),(out,),**({'changes_molecule':False} if kind in (K.GENERIC,K.QUENCHING) else {}))
 return out
def pcr(g,key,x,label,state,f,v,enzyme,*,geometry=None):
 out=g.product(key+'_out',label+' with co-carried material',
               M.MOLECULAR,state=state)
 if geometry is None:
  geometry=PCRGeometry.unavailable(
      x.state,reason='The recovered asymmetric mixture includes daughter and original molecules. '
      'Both source primer orders are known. Their occupied sites on this input remain unassigned.')
 g.react(key,label,K.PCR,((x,I.TEMPLATE),(f,I.STRUCTURAL),(v,I.STRUCTURAL),(enzyme,I.CATALYST)),(out,),
         geometry=geometry)
 return out
from endprep import EndPreparedDuplex,dA_tailed_scene
import pacbio
import nanopore_library as ont_lib
# INFERRED SMRTbell v3 overhang cap (lib/pacbio, 2026-12-20 standard-chemistry rule; kit
# named by the study: SMRTbell Express Template Prep Kit 2.0).
SMRTBELL_CAP=(Segment('INFERRED SMRTbell overhang-adapter body',pacbio.SMRTBELL_OVERHANG_BODY,inferred=True),
              Segment('adapter 3′ dT','T',inferred=True))
# INFERRED SQK-LSK110 Adapter Mix F DNA strands (ref/concepts/ont_adapter_disclosure.md):
# CCTGT start + 22-nt arm + dT from ONT's Dorado LSK110 template (class b); the 27-nt partner
# is the Kit 14 LA bottom strand printed in CHTD_500 rev AV section 15 (class a), assumed
# unchanged since LSK110.  ONT does not publish the AMX-F leader, spacers, motor protein, the
# "fuel fix" change or any tether-binding tail (class e).
ONT_AMXF=ont_lib.ligation_adapter('SQK-LSK110')
ONT_ARM=ont_lib.ADAPTER_ARM
def ont_adapter_strand():
 return tuple(ont_lib.adapter_top_segments(ONT_AMXF,prefix='AMX-F'))
def add_ont_adapter(sc,name,label):
 sc.strand(name,ont_adapter_strand(),label=label,mod5=ont_lib.MOTOR_NOT_PUBLISHED)
 sc.anneal(name+' partner',ont_lib.adapter_bottom_segments(ONT_AMXF,prefix='AMX-F'),to=name,
           pair=ont_lib.adapter_pair_names('AMX-F'),label='INFERRED AMX-F partner strand (Kit 14 LA bottom strand)')
 return sc
TITLE='ScISOr-seq2 — native LAP-CAP cDNA and separate long-read preparations'
NOTES='01_scisor-seq2.html'
SOURCE='Joglekar et al. NatureNeuroscience2024 doi:10.1038/s41593-024-01616-4; publishedPMC11156538 Methods LAP/CAP/PacBio/ONT and originalMOESM1TablesS1–3/MOESM2reportingsummary.'
SUMMARY='Actual native10x cDNA undergoes one-primer asymmetric amplification, then two-primer amplification and physical exome capture. Actual bead-bound DNA/probe mixtures feed on-bead PCR; amplified supernatant is physically recovered before downstream library preparation.'
CAVEAT='Graph independently instantiates PacBio-selected and ONT-selected experiments through LAP-CAP; it does not allocate a single unsupported aliquot to both platforms. Source10xRT/version-native fullstrands, cellbarcode/UMI widths and originalinput endgeometry are unassigned, rather than default16/12. Selectedmouse probe route; human/SnISOr andparallel10xshortread preparations are separate. Exome enrichment/amplification changes representation and does not physically eliminate every unbarcoded/unspliced molecule.'
PARTIAL_READ1='CTACACGACGCTCTTCCGATCT'
PARTIAL_TSO='AAGCAGTGGTATCAACGCAGAGTACAT'
CELL=feature('scisor_cell_barcode','cell_barcode','whitelist',whitelist='source10x3primev3; native members/width unassigned')
UMI=feature('scisor_umi','umi','random',note='native width unassigned in inspected originals')
LIMIT='The Kit 2.0 reference identifies the adapter dT contact. The hairpin body is the standard SMRTbell hairpin (inferred); the polymerase circuit is not drawn. ONTuses nativeSQK-LSK110/ACDE_9110_v110_revC_10Nov2020, not laterLSK114. Longread molecule length is not a fixed acquisitionwidth.'
SEQUENCING_ENDING=LIMIT
def cdna(stage='native input',captured=False,probe_present=True,*,on_beads=False):
 sc=population(('sourceA',(role('original native10xDNA strandA; '+stage),role('cellbarcode lineage; width/location unassigned',molecular_feature=CELL),role('UMIlineage; width/location unassigned',molecular_feature=UMI)),'native originalDNA/copy classA'),('sourceB',(role('opposite nativeDNA or carried original templates; '+stage),),'independent original/copy populationB'))
 if 'linear' in stage:
  partial = (Segment('PartialRead1-derived 5′ end', PARTIAL_READ1),
             role('Copied cDNA interval; extent unassigned'),
             role('Copied cell barcode; position unassigned', molecular_feature=CELL),
             role('Copied UMI; position unassigned', molecular_feature=UMI))
  sc.strand('asymmetricCopy', partial,
            label='Preferred one-primer product; final extent unassigned')
  sc.strand('TSO-complete asymmetric copy',
            (*partial, Segment('Copied PartialTSO site', revcomp(PARTIAL_TSO), inferred=True)),
            label='INFERRED — one-primer daughter if extension reaches the PartialTSO site')
 if 'amplified' in stage:sc.strand('daughter',(Segment('PartialRead1 end',PARTIAL_READ1),role('LAP-CAPdaughter cDNA; heterogeneous splice status'),role('retained cellbarcode',molecular_feature=CELL),role('retained UMI',molecular_feature=UMI),Segment('PartialTSO end reversecomplement',revcomp(PARTIAL_TSO))),label='new normalDNA amplification class; exact duplex geometry bounded')
 if captured:
  if probe_present:
   label = 'Exon probe in the bead-retained fraction' if on_beads else 'Exon probe before bead capture'
   sc.strand('probe',(role('Exon probe; hybrid geometry open'),),label=label)
  sc.strand('blockers',(Segment('PartialRead1 blocker',PARTIAL_READ1),),label='independent native blocking oligo; not covalently joined')
  sc.strand('blocker2',(Segment('PartialTSO blocker',PARTIAL_TSO),),label='independent native blocking oligo')
  if on_beads:
   sc.note('sourceA', 'The bead fraction retains probe-associated cDNA. Exact hybrid contacts are open.')
  elif probe_present:
   sc.note('sourceA', 'cDNA, probes and blockers before bead capture.')
  else:
   sc.note('sourceA', 'Blocked cDNA before probe addition.')
 return sc

def amplification_stocks(g,key,*,single=False):
 source='Joglekar et al., published PMC11156538 Methods lines 210–216'
 forward=Construct([Segment('PartialRead1',PARTIAL_READ1)],name='PartialRead1')
 f=g.product(key+'_partial_r1',forward.name,M.OLIGO,state=forward,source=source)
 v=None
 if not single:
  reverse=Construct([Segment('PartialTSO',PARTIAL_TSO)],name='PartialTSO')
  v=g.product(key+'_partial_tso',reverse.name,M.OLIGO,state=reverse,source=source)
 pol=g.product(key+'_polymerase','KAPA HiFi HotStart ReadyMix for this reaction',M.CATALYST,source=source)
 outputs=tuple(stock for stock in (f,v,pol) if stock is not None)
 stock=g.materials['amplification_supplies']
 g.react(key+'_stocks','Identify primer and ReadyMix contributions for this reaction',
         K.GENERIC,((stock,I.TEMPLATE),),outputs,changes_molecule=False,source=source)
 g.declare_reviewed_scope((key+'_stocks',*(item.id for item in outputs)),source)
 return f,v,pol

def enriched(g,prefix,source):
 f,_,pol=amplification_stocks(g,prefix+'_asymmetric',single=True)
 linear=g.product(prefix+'_linear','native one-primer ssDNA enrichment andoriginals',M.MOLECULAR,state=cdna('linear'))
 g.react(prefix+'_linear_amp','12asymmetric cycles withPartialRead1 only;95C3min;98C20s/64C30s/72C60s',K.EXTENSION,((source,I.TEMPLATE),(f,I.STRUCTURAL),(pol,I.CATALYST)),(linear,))
 x=recover(g,prefix+'_linear_spri',linear,'Source0.8XSPRIselect;two80%EtOHwashes')
 f,v,pol=amplification_stocks(g,prefix+'_exponential')
 second_contact = StrandPCRGeometry(
     x.state, (PCRStrandContact('TSO-complete asymmetric copy', v.id, v.state, len(PARTIAL_TSO)),),
     'The source PartialTSO primer can start copying the selected asymmetric daughter '
     'if the PartialRead1 extension reached this site. The other occupied contacts remain unresolved.',
 )
 x=pcr(g,prefix+'_exponential',x,'INFERRED — six exponential cycles after asymmetric amplification',
       cdna('amplified'),f,v,pol,geometry=second_contact)
 x=recover(g,prefix+'_exponential_spri',x,'Source0.6XSPRIselect;two80%EtOHwashes;30µlEB')
 cap_input=g.product(prefix+'_cap_input','5 µL purified cDNA at 100 ng/µL for capture',
                     M.MOLECULAR,state=x.state)
 reserve=g.product(prefix+'_cap_reserve','Other purified cDNA, if present',
                   M.MOLECULAR,state=x.state)
 allocation=g.input(prefix+'_cap_allocation','Source CAP input amount after dilution',M.CONDITION)
 g.react(prefix+'_allocate_capture','Allocate 500 ng of purified cDNA to CAP',K.SAMPLING,
         ((x,I.TEMPLATE),(allocation,I.CONDITION)),(cap_input,reserve),changes_molecule=False)
 unresolved(g,reserve,'Volume and later use of cDNA outside the capture input remain unassigned.')
 blockers=g.input(prefix+'_blockers','sourcePartialRead1/PartialTSOblockmix100ng/µl',M.OLIGO,state=(PARTIAL_READ1,PARTIAL_TSO))
 block=g.input(prefix+'_block_conditions','500ngcDNA;95C5min65C5min/hold',M.CONDITION)
 blocked=g.product(prefix+'_blocked','native blocked/denaturedDNA mixture',M.MOLECULAR,state=cdna('amplified',True,False))
 g.react(prefix+'_block','Bind independent blockers toactual enrichedcDNA',K.HYBRIDIZATION,((cap_input,I.TEMPLATE),(blockers,I.STRUCTURAL),(block,I.CONDITION)),(blocked,))
 probes=g.input(prefix+'_probes','sourceMouseAllExon5190-4641/HSQG9611A; native probe assembly unassigned',M.OLIGO)
 hyb=g.input(prefix+'_hyb_conditions','sourceprobe/HybridizationMix/RNaseBlock65C24h',M.CONDITION)
 hybrid=g.product(prefix+'_hybrid','native cDNA/probe/blocker hybrid mixture',M.MOLECULAR,state=cdna('amplified',True))
 g.react(prefix+'_hybridize','Hybridize native exon probes for24h',K.HYBRIDIZATION,((blocked,I.TEMPLATE),(probes,I.STRUCTURAL),(hyb,I.CONDITION)),(hybrid,))
 beads=g.input(prefix+'_beads','M270streptavidin beads prewashed3times;binding30minRT',M.SELECTION)
 captured=g.product(prefix+'_captured','actual on-bead cDNA/probe/blocker population',M.MOLECULAR,
                    state=cdna('amplified', True, on_beads=True))
 uncaptured=g.product(prefix+'_uncaptured','physically removed unbound capture supernatant',M.WASTE)
 g.react(prefix+'_capture','Physically capture native probe complexes onM270beads',K.AFFINITY_CAPTURE,((hybrid,I.TEMPLATE),(beads,I.SELECTION)),(captured,uncaptured));g.discard(uncaptured,'Actual unbound supernatant; complete depletion of all unspliced/unbarcoded species is not inferred.')
 x=recover(g,prefix+'_wb1',captured,'Source200µlWB1;RT15min;discardwashsupernatant')
 for n in range(1,4):x=recover(g,prefix+'_wb2_'+str(n),x,'SourceWB2wash'+str(n)+';65C10min each;replacefreshpreheatedWB2')
 water=g.input(prefix+'_resuspend_conditions','sourcewashremoved;resuspendbeads18µlwater',M.CONDITION)
 x=op(g,prefix+'_resuspend',x,'Resuspend washed capture beads in water',K.GENERIC,x.state,water,I.CONDITION)
 hold=g.input(prefix+'_hold_conditions','4 °C storage of the resuspended capture beads',M.CONDITION)
 x=op(g,prefix+'_hold',x,'Hold the bead-bound cDNA before on-bead PCR',K.GENERIC,x.state,hold,I.CONDITION)
 f,v,pol=amplification_stocks(g,prefix+'_capture')
 contact=StrandPCRGeometry(
     x.state,(PCRStrandContact('daughter',v.id,v.state,len(PARTIAL_TSO)),),
     'The selected previously amplified strand provides a checked PartialTSO footprint. '
     'Native bead or probe occupancy, the opposing contact and full amplification remain unresolved.')
 x=pcr(g,prefix+'_capture_pcr',x,'On-bead12cycles98C20s/64C60s/72C3min after95C3min',
       cdna('amplified on capture beads',captured=True,on_beads=True),f,v,pol,geometry=contact)
 supernatant=g.product(prefix+'_supernatant','physical amplifiedDNA supernatant fromM270beads',M.MOLECULAR,state=cdna('amplified supernatant; exact carryover unassigned'))
 remainder=g.product(prefix+'_bead_remainder','M270beads/probe/template retainedfraction; exact DNApartitionunassigned',M.WASTE)
 select=g.input(prefix+'_supernatant_rule','sourceisolateamplifiedsupernatant fromM270beads',M.SELECTION)
 g.react(prefix+'_release_supernatant','Physically isolate amplifiedsupernatant',K.CLEANUP,((x,I.TEMPLATE),(select,I.SELECTION)),(supernatant,remainder));g.discard(remainder,'Source retains supernatant, leaving actualbeadfraction; no species-specific completeness asserted.')
 return recover(g,prefix+'_capture_spri',supernatant,'Source0.8XSPRIselect aftersupernatant isolation')
def oligos():
 yield oligo('PartialRead1',[Segment('PartialRead1',PARTIAL_READ1)])
 yield oligo('PartialTSO',[Segment('PartialTSO',PARTIAL_TSO)])
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 g.input('amplification_supplies','Source primer and ReadyMix inventory for independent reactions',
         M.MOLECULAR,source='Joglekar et al., published PMC11156538 Methods lines 210–216')
 pac_source=g.input('pac_source','30ngnative10x3primev3cDNA; independentPacBio-directed experimentalpreparation',M.BIOLOGICAL,state=cdna(),primary=True)
 ont_source=g.input('ont_source','30ngnative10x3primev3cDNA; independentONT-directed experimentalpreparation, not same unsupportedaliquot',M.BIOLOGICAL,state=cdna(),primary=True)
 pac=enriched(g,'pb',pac_source)
 ont=enriched(g,'ont',ont_source)
 rule=g.input('pac_allocation','source~500ngLAPCAPcDNA forPacBiokit2.0',M.CONDITION)
 pac_aliquot=g.product('pac_aliquot','~500ngnativeenrichedcDNA forPacBio',M.MOLECULAR,state=pac.state)
 pac_remaining=g.product('pac_remaining','PacBioexperiment enrichedDNA notallocated',M.MOLECULAR,state=pac.state)
 g.react('sample_pac','Take actualPacBio-directed sourceamount',K.SAMPLING,((pac,I.TEMPLATE),(rule,I.CONDITION)),(pac_aliquot,pac_remaining),changes_molecule=False);unresolved(g,pac_remaining,'Sampling does not physicallydestroy leftoverCAPcDNA.')
 damage=g.input('damage_mix','SMRTbellExpressTemplatePrepKit2.0;37C30min damage repair',M.CATALYST)
 pac=op(g,'damage_repair',pac_aliquot,'Repair DNA damage onnativeLAPCAPDNA',K.END_REPAIR,pac.state,damage)
 endprep=g.input('end_mix','sourceKit2.0 endrepair/A-tailing20C30min65C30min',M.CATALYST)
 prepared=EndPreparedDuplex(Construct((role('nativebarcodedLAPCAPduplex;source-known3primeA'),)),five_prime_phosphate=False,three_prime_overhang='A',overhang_inferred=False)
 state=dA_tailed_scene(prepared,label='native3primeA;5primeidentityunassigned')
 state.strand('identifiers',(role('retained cellbarcode',molecular_feature=CELL),role('retained UMI',molecular_feature=UMI)),label='unplacedidentifierfeatures of thisDNA, notfreeoligos')
 pac=op(g,'end_prep',pac,'Sourceendrepair/A-tailing',K.END_REPAIR,state,endprep)
 hairpin_state=Scene();hairpin_state.strand('hairpin',SMRTBELL_CAP,label='INFERRED — SMRTbell overhang hairpin (stem self-pairs)')
 adapter=g.input('hairpins','SMRTbell Express 2.0 Overhang Adapter v3 (standard SMRTbell hairpin, inferred)',M.ADAPTER,state=hairpin_state,inferred=True)
 ligase=g.input('pb_ligase','nativeadapterligation20C60min',M.CATALYST)
 closed=cdna('amplified; originalKit2.0SMRTbell closed-template context')
 closed.strand('hairpin_context',SMRTBELL_CAP,label='INFERRED — one of the two identical hairpin caps closing the insert strands')
 library=g.product('pb_ligated','sourceSMRTbell ligationproduct',M.MOLECULAR,state=closed)
 off=g.product('pb_ligation_residual','unligated/partially ligated nativeDNA/offproducts',M.MOLECULAR,state=pac.state)
 g.react('pb_ligate','Ligate nativeKit2.0hairpinadapters',K.LIGATION,((pac,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)),(library,off),geometry=reported_adapter_end(
     'SMRTbell Express 2.0 Overhang Adapter v3', kind='cohesive', polarity='3-prime',
     terminal_sequence='T', substrate_scenes=(pac.state,),
     statement='The named kit original PN 101-742-500 v01 identifies the v3 adapter T overhang '
               'for single-dA-ended substrates. The cap body is the standard SMRTbell hairpin (inferred).'))
 spri=g.input('pb_final_spri_selection','0.6× SPRIselect beads',M.SELECTION)
 retained=g.product('pb_final_spri_retained','Post-ligation bead eluate containing closed SMRTbell templates',
                    M.MOLECULAR,state=closed)
 waste=g.product('pb_final_spri_waste','Unretained bead cleanup material',M.WASTE)
 g.react('pb_final_spri','Purify the post-ligation mixture with SPRIselect',K.CLEANUP,
         ((library,I.TEMPLATE),(off,I.TEMPLATE),(spri,I.SELECTION)),(retained,waste),
         changes_molecule=False)
 g.discard(waste,'Removed fraction; partition of native ligation off-products remains unresolved.')
 library=retained
 pblib=g.product('pacbio_library','nativeKit2.0closedSMRTbelllibrary',M.LIBRARY,state=library.state)
 g.react('retain_pacbio','RetainnativePacBiolibrary',K.GENERIC,((library,I.TEMPLATE),),(pblib,),changes_molecule=False)
 g.sequence(pblib, SequencingPlan(
     acquired_roles=("Polymerase read",), read_uses={"Polymerase read": "include"},
     limitation="PacBio polymerase subreads provide observations for downstream circular consensus "
                "and transcript analysis. The native SMRTbell closure is known; exact primer "
                "and polymerase circuit remain unassigned."))
 rule2=g.input('ont_allocation','source~75fmolLAPCAPcDNA forONT',M.CONDITION)
 ont_aliquot=g.product('ont_aliquot','~75fmol independentONTexperimentLAPCAPDNA',M.MOLECULAR,state=ont.state)
 ont_remaining=g.product('ont_remaining','ONTexperimentCAPDNA notallocated',M.MOLECULAR,state=ont.state)
 g.react('sample_ont','TakeactualsourceONTamount',K.SAMPLING,((ont,I.TEMPLATE),(rule2,I.CONDITION)),(ont_aliquot,ont_remaining),changes_molecule=False);unresolved(g,ont_remaining,'No physicaldestruction impliedby aliquoting.')
 ont_source = 'Published PMC11156538, Methods line 228; ONT ACDE_9110_v110_revC_10Nov2020'
 kit=g.input('ont_kit','Preparation supplies from the source SQK-LSK110 kit',M.CONDITION,source=ont_source)
 ready=g.product('ont_ready','LAP-CAP cDNA prepared for the delegated ONT ligation',
                 M.MOLECULAR,state=ont_aliquot.state,inferred=True)
 g.react('ont_boundary','Prepare the selected LAP-CAP aliquot for the named kit ligation',
         K.MAGIC,((ont_aliquot,I.TEMPLATE),(kit,I.CONDITION)),(ready,),
         reason='The exact ACDE_9110_v110_revC_10Nov2020 PromethION procedure remains open. '
                'The archived ACDE_9110_v110 Rev T copy dated 10 Nov 2020 is explicitly for '
                'MinION/GridION. Its shared kit and date leave the Rev C pretreatment, recovery '
                'and cDNA ends unverified.',
         source=ont_source)
 ont_adapter_state=add_ont_adapter(Scene(),'top','INFERRED — SQK-LSK110 adapter top strand')
 adapter=g.input('ont_adapter','SQK-LSK110 Adapter Mix F (DNA strands inferred)',M.ADAPTER,source=ont_source,state=ont_adapter_state,inferred=True)
 ligation_supply=g.input('ont_ligation_supply','Native kit ligation reagent, exact formulation unresolved',
                         M.CATALYST,source=ont_source)
 ont_state=deepcopy(ready.state)
 add_ont_adapter(ont_state,"ont_adapter_context",
                 "INFERRED — SQK-LSK110 adapter top strand; the cDNA end it joins is not modelled")
 ontlib=g.product('ont_library','Prepared SQK-LSK110 sequencing library',M.LIBRARY,state=ont_state,inferred=True)
 g.react('ont_ligate','Ligate the native SQK-LSK110 adapter',K.LIGATION,
         ((ready,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligation_supply,I.CATALYST)),(ontlib,),
         geometry=AdapterLigationGeometry.unavailable(
             'The original cited revision is required to place the native donor and recipient ends '
             'and verify post-ligation selection and recovery.', ready.state),source=ont_source)
 load_input=g.product('ont_load_input','Selected adapter-ligated contribution to PromethION',
                      M.LIBRARY,state=ontlib.state,inferred=True)
 unallocated=g.product('ont_unallocated_library','Any adapter-ligated material outside the final load',
                       M.LIBRARY,state=ontlib.state,inferred=True)
 g.react('allocate_ont_load','Select the retained library for the PromethION load',K.SPLIT,
         ((ontlib,I.TEMPLATE),),(load_input,unallocated),source=ont_source,
         changes_molecule=False,
         reason='The reported 75 fmol is the pre-kit input. The final loading amount and any remainder are unassigned.')
 unresolved(g,unallocated,'Unassigned post-preparation library material outside the sequenced load.')
 flow_cell=g.input('ont_flow_cell','Source PromethION flow cell FLO-PRO002',M.CONDITION)
 loaded=g.product('ont_loaded_library','Prepared ONT library loaded for sequencing',
                  M.LIBRARY,state=load_input.state,inferred=True)
 g.react('load_ont_flow_cell','Load the prepared library into the PromethION flow cell',K.GENERIC,
         ((load_input,I.TEMPLATE),(flow_cell,I.CONDITION)),(loaded,),
         changes_molecule=False,source=ont_source)
 g.declare_reviewed_scope(('allocate_ont_load',),ont_source)
 g.sequence(loaded, SequencingPlan(
     acquired_roles=("Nanopore strand",), read_uses={"Nanopore strand": "include"},
     limitation="The PromethION FLO-PRO002 run lasted 72 h. Basecalled strand reads are used for "
                "transcript analysis. Q > 7 is a computational filter; native adapter geometry is open."))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
# Reviewed operations are explicitly listed for both independent preparations.
_REVIEW_ENRICH=('linear_amp','linear_spri_selection','linear_spri','exponential','exponential_spri_selection','exponential_spri','cap_allocation','allocate_capture','blockers','block_conditions','block','probes','hyb_conditions','hybridize','beads','capture','wb1_selection','wb1','wb2_1_selection','wb2_1','wb2_2_selection','wb2_2','wb2_3_selection','wb2_3','resuspend_conditions','resuspend','hold_conditions','hold','capture_pcr','supernatant_rule','release_supernatant','capture_spri_selection','capture_spri')
REVIEWED=('amplification_supplies','pac_source','ont_source',*(p+'_'+k for p in('pb','ont') for k in _REVIEW_ENRICH),'pac_allocation','sample_pac','damage_mix','damage_repair','end_mix','end_prep','hairpins','pb_ligase','pb_ligate','pb_final_spri_selection','pb_final_spri','retain_pacbio','pacbio_library','ont_allocation','sample_ont','ont_kit','ont_boundary','ont_adapter','ont_ligation_supply','ont_ligate','ont_flow_cell','load_ont_flow_cell','ont_loaded_library')
