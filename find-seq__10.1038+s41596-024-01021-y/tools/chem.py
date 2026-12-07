"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from protocol_graph import DetailView
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
SEQ_PRIMERS=()
SEQUENCING_INTRO=''
SEQUENCING_ENDING='Illumina-compatible source kit endpoint; complete native primer geometry is unassigned.'
SHOW_READ_CONTENT=False
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,*,geometry,companions=()):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 inputs.extend(companions)
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product


from chemdraw import oligo
FINAL_LIBRARY=None
SEQUENCING_UNAVAILABLE=''
SOURCE_LIMITATION='Native selected kit/version/end geometry and complete sequencing-primer landing remain unassigned within this bounded pass.'
def population(*rows):
 sc=Scene()
 for key,parts,label in rows:sc.strand(key,tuple(parts),label=label)
 return sc
def mol(label,*parts):return population(('molecule',parts,label))
def op(g,key,label,kind,x,state,catalyst=None,condition=None):
 inputs=[(x,I.TEMPLATE)]
 if catalyst:inputs.append((catalyst,I.CATALYST))
 if condition:inputs.append((condition,I.CONDITION))
 out=g.product(key+'_out',label,M.MOLECULAR,state=state)
 g.react(key,label,kind,inputs,(out,),**({'changes_molecule':False} if kind==K.GENERIC else {}))
 return out
def unresolved(g,x,reason):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,reason))
def manual_scope(g):
 # This protocol-owned graph explicitly enumerates the inspected native stages.
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
TITLE='FIND-seq — native hydrogel capture and selected-cell transcriptomes'
NOTES='01_find-seq.html'
SOURCE='Shin et al. NatureProtocols2024 doi:10.1038/s41596-024-01021-y; publishedPMC11537836 oligonucleotides and procedure12–102. Selected demonstratedSmart-seq3 route.'
SUMMARY = ("The selected single-cell Smart-seq3 branch reads transcriptomes from sorted "
           "cells. The assay that selects cells and the transcriptome sequencing library "
           "are separate readouts. Native sequencing cycles, index acquisition and primer "
           "placements remain unassigned.")
CAVEAT='SourceSmart-seq2 alternatives, calibration reactions and bulk/single-cell allocations are distinct from the selected single-cellSmart3 experiment. NativeRNA, genomicDNA, marker-PCR products, matrix originals and possible internal cDNA classes have unresolved recovery unless a physical separation is specified. Illumina Nextera XT reference 15031942 v07 documents the kit workflow. The guide revision and index stocks used in the selected experiment remain unassigned.'
UMI=feature('find_umi','umi','random')
DT=(Segment('matrix spacer','TTTTTT'),Segment('Smart3 DT handle','ACGAGCATCAGCAGCATACGA'),Segment('oligo dT','T'*30),Segment('V anchor','V',bottom='B',placeholder=True))
TSO=(Segment('Smart3 TSO handle','AGAGACAGATTGCGCAATG'),Segment('Smart3 UMI','N'*8,placeholder=True,feature=UMI),Segment('physical terminal riboguanosines','GGG',note='rGrGrG, RNA residues'))
FWD='TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGATTGCGCAATG'
REV='ACGAGCATCAGCAGCATACG'
def bead_state():
 sc=population(('genome',(role('sterically retained genomicDNA'),),'independent genome'),('RNA',(role('polyA RNA hybridized to matrix oligo(dT); native association unplaced'),),'independent capturedRNA'),('matrixDT',DT,'actual matrix-linked oligo(dT), not free primer'))
 sc.strands['matrixDT'].mod5='acrydite covalently linked to agarose'
 return sc
def captured(switched=False):
 dna=(*DT,role('first-strand cDNA copied from capturedRNA'))
 if switched:dna=(*dna,*(Segment(p.name,p.top,p.tag,placeholder=p.placeholder,feature=p.feature,note='normalDNA copied from nativeTSO; original RNA/biotin modification not inherited') for p in complement_segments(TSO)))
 sc=population(('genome',(role('sterically retained genomicDNA'),),'independent genome'),('RNA',(role('captured polyA RNA and possible RNA-derived fragments'),),'independent RNA'),('cDNA',dna,'5′matrix-linked actual ss cDNA; not free WTA product'))
 sc.strands['cDNA'].mod5='acrydite covalently linked to agarose'
 return sc
def amplified(top, bottom):
 sc = population(
     ('daughter', top.segments, top.name),
     ('residual', (role('matrix-linked originals, RNA/genome, detection products and other cDNA; partition unresolved'),),
      'independent residual molecular populations'),
 )
 sc.anneal('daughter complement', bottom.segments, to='daughter',
           pair=(bottom.segments[0].name, top.segments[-1].name),
           unpaired=tuple(part.name for part in bottom if part.is_role_token()),
           label=bottom.name)
 return sc
READ_SPECS=(sp.read_spec('Sequencing output',None,'Native selected-cell transcriptomes; source kit/read acquisition remains unassigned','include'),)
def oligos():
 yield oligo('Smart3 matrix oligo(dT)',DT,mods='5′acrydite')
 yield oligo('Smart3 TSO',TSO,mods='5′biotin; terminal rGrGrG')
 yield oligo('Smart3 forward WTA',[Segment('forward',FWD)],mods='terminal A*T*G: two phosphorothioate bonds')
 yield oligo('Smart3 reverse WTA',[Segment('reverse',REV)],mods='source …AC*G*−3′; phosphorothioate markers preserved; terminal typography unresolved')
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cell=g.input('cell','one cell in independent experimental droplet',M.BIOLOGICAL,state=population(('DNA',(role('genomicDNA'),),'genome'),('RNA',(role('polyA RNA'),),'transcriptome')),primary=True)
 dt=g.input('matrix_dt','nativeSmart3 acrydite oligo(dT)',M.OLIGO,state=mol('5′acrydite oligo',*DT))
 agarose=g.input('agarose','allyl agarose/APS/TEMED; source conjugation12–34',M.MOLECULAR)
 matrix=g.product('matrix','covalently primer-functionalized agarose',M.MOLECULAR,state=mol('matrix primer',*DT))
 g.react('conjugate','Conjugate native acrydite oligo to allyl agarose',K.ADAPTER_ATTACHMENT,((dt,I.STRUCTURAL),(agarose,I.TEMPLATE)),(matrix,))
 captured_bead=g.product('captured','coencapsulated lysed genome/RNA bead',M.MOLECULAR,state=bead_state())
 lysis=g.input('lysis','molten agarose encapsulation;LiDS/ProteinaseK55C2h then4C hardening',M.CONDITION)
 g.react('encapsulate_lyse','Capture genome/RNA in functionalized bead',K.GENERIC,((cell,I.TEMPLATE),(matrix,I.STRUCTURAL),(lysis,I.CONDITION)),(captured_bead,),changes_molecule=False)
 x=captured_bead
 for key,label in [('break_emulsion','PFO break; remove oil; cold wash1'),('wash2a','First cold wash2 buffer'),('wash2b','Second cold wash2 buffer'),('rtwash1','First5XRTbuffer wash'),('rtwash2','Second5XRTbuffer wash;100µm filter')]:x=recover(g,key,x,label)
 rt=g.input('rt','MaximaHMinus;roomtemp30min then42C90min',M.CATALYST)
 tso=g.input('tso','nativeSmart3 biotin-TSO withphysicalrGrGrG/N8UMI',M.OLIGO,state=mol('5′biotinTSO',*TSO))
 first=g.product('first','actual matrix-extended cDNA plusRNA/genome',M.MOLECULAR,state=captured())
 g.react('rt_copy','Copy captured RNA from matrix-bound oligo(dT)',K.REVERSE_TRANSCRIPTION,((x,I.TEMPLATE),(matrix,I.STRUCTURAL),(rt,I.CATALYST)),(first,))
 switched=g.product('switched','native switched matrix-bound cDNA mixture',M.MOLECULAR,state=captured(True))
 g.react('switch','Template switch during native RT reaction',K.TEMPLATE_SWITCHING,((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
 stop=g.input('stop','EDTA stop;ice1h',M.CONDITION)
 x=op(g,'stop_rt','Stop/cool native RT',K.GENERIC,switched,switched.state,condition=stop)
 for n in range(1,4):x=recover(g,'tween'+str(n),x,'Tween wash'+str(n)+';source centrifugation; final100µm filter')
 markers=g.input('markers','native multiplex detection forward-primer pool; diagnostic species not library handles',M.OLIGO)
 reverse_markers=g.input('marker_reverse','native multiplex detection reverse-primer pool',M.OLIGO)
 probes=g.input('marker_probes','native FAM/VIC hydrolysis probes; diagnostic fluorophores not library identifiers',M.OLIGO)
 taq=g.input('taq','TaqPathProAmp detectionPCR;source55cycles88C denaturation',M.CATALYST)
 measured=g.product('measured','detection-amplified beads plusindependent marker products',M.MOLECULAR,state=captured(True))
 marker_products=g.product('marker_products','independent detectionPCR amplicons/hydrolysed probe products',M.MOLECULAR)
 g.react('marker_pcr','Generate marker fluorescence from actual bead-associated targetDNA/cDNA',K.PCR,((x,I.TEMPLATE),(markers,I.STRUCTURAL),(reverse_markers,I.STRUCTURAL),(probes,I.STRUCTURAL),(taq,I.CATALYST)),(measured,marker_products),geometry=PCRGeometry.unavailable(x.state,reason='Multiplex diagnostic primer/probe geometry unassigned; marker products are not transcriptome library.',symmetric_species=False))
 unresolved(g,marker_products,'Detection products may remain in sorted droplets; their physical recovery through later WTA/beads remains unassigned.')
 gate=g.input('gate','double-positive fluorescence droplet sorting',M.SELECTION)
 selected=g.product('selected','one sorted single-cell droplet',M.MOLECULAR,state=measured.state);reject=g.product('rejected','droplets outside gate',M.WASTE)
 g.react('sort','Physically sort selected single droplets into separate wells',K.SELECTION,((measured,I.TEMPLATE),(gate,I.SELECTION)),(selected,reject));g.discard(reject,'Not deflected into selected collection.')
 cond=g.input('melt','freeze−80C≥2h;thaw;60C10min;aqueous transfer',M.CONDITION)
 x=op(g,'recover_sorted','Melt agarose and transfer aqueous material; matrix linkage retained',K.EXTRACTION,selected,selected.state,condition=cond)
 f=g.input('wta_f','nativeSmart3forward twoPS bonds',M.OLIGO,state=Construct([Segment('forward',FWD,note='terminalA*T*G twoPSbonds')]));v=g.input('wta_r','nativeSmart3reverse protectedterminal sourceoligo',M.OLIGO,state=mol('native protectedreverse',Segment('reverse',REV,note='source terminalAC*G* typography;PSmarkers preserved')))
 wta_source = "FIND-seq Nature Protocols, steps 93 and 98–100, selected scFIND-seq recipe"
 stock = g.input('wta_pol', 'KAPA HiFi ReadyMix for single-cell WTA', M.MOLECULAR, source=wta_source)
 pol = g.product('wta_enzyme', 'Polymerase in the ReadyMix', M.CATALYST)
 other = g.product('wta_mix_other', 'Other constituents of the same ReadyMix', M.MOLECULAR)
 g.react('wta_components', 'Identify co-present ReadyMix contributions', K.GENERIC,
         ((stock, I.TEMPLATE),), (pol, other), changes_molecule=False, source=wta_source)
 cycles = g.input('wta_cycle_setting', 'Cycle count chosen empirically from a separate calibration',
                  M.CONDITION, source=wta_source)
 founding_contact = StrandPCRGeometry(
     x.state, (PCRStrandContact('cDNA', f.id, f.state, len(TSO[0].top)),),
     'The forward WTA primer pairs through its 3′ suffix with the copied Smart-seq3 '
     'switch handle on matrix-linked first-strand cDNA. The reverse primer requires '
     'a reciprocal daughter copy. Matrix recovery and full amplification remain unresolved.',
 )
 first_extension, = founding_contact.bindings()
 reverse_contact = PrimerExtension(
     first_extension.product('Representative free first WTA copy'),
     Construct(v.state.strands['molecule'].segs),
     len(REV),
     'The copied matrix oligo(dT) handle supplies this reverse-primer contact '
     'after forward extension reaches the handle.',
 )
 reverse_copy = reverse_contact.product('Representative free reverse-initiated WTA strand')
 completing_contact = PrimerExtension(
     reverse_copy, f.state, len(FWD),
     'The completed reverse-initiated strand carries the complement of the full forward primer.',
 )
 daughter = completing_contact.product('Representative free forward-initiated WTA strand')
 x = pcr(g, 'wta', x, amplified(daughter, reverse_copy),
         'Amplify actual matrix-linked ss cDNA into free WTA daughters', f, v, pol,
         geometry=founding_contact, companions=((other,I.STRUCTURAL),(cycles,I.CONDITION)))
 g.annotate(DetailView('wta', 'INFERRED — reverse-primer contact on a first copy',
                       reverse_contact.statement, state=reverse_contact))
 x=recover(g,'wta_cleanup',x,'0.8XAMPureXP;elute20µl; matrix/original class partition unassigned')
 source_qc = "Shin et al. Nature Protocols, step 101, host WTA quality assessment"
 using = g.product('xt_qualified_wta', 'WTA material retained for host transcriptome library preparation',
                   M.MOLECULAR, state=x.state)
 sample = g.product('xt_wta_qc', 'Analytical WTA sample', M.QC)
 g.react('allocate_xt_qc', 'Reserve a WTA sample for the reported quality checks',
         K.SPLIT, ((x,I.TEMPLATE),), (using,sample),source=source_qc,changes_molecule=False)
 instruments = g.input('xt_qc_instruments', 'Qubit dsDNA assay and Bioanalyzer trace',
                       M.CONDITION, source=source_qc)
 report = g.product('xt_wta_qc_result', 'Measured WTA quantity for library preparation', M.CONDITION)
 assay = g.product('xt_wta_measured', 'Analytical WTA sample after QC', M.QC)
 g.react('measure_xt_wta', 'Measure WTA quantity and assess the trace', K.GENERIC,
         ((sample,I.TEMPLATE),(instruments,I.CONDITION)),(report,assay),
         source=source_qc,changes_molecule=False)
 g.mark_terminal(Terminal(assay.id,Disposition.QC,'Separate analytical WTA sample.'))
 g.declare_reviewed_scope(('allocate_xt_qc',instruments.id,'measure_xt_wta'),source_qc)
 xt_source = ("Shin et al. step 102 delegates to Nextera XT; Illumina 15031942 v07, "
              "Tagment Genomic DNA, Amplify Libraries and Clean Up Libraries")
 kit = g.input('xt_kit','Nextera XT amplicon tagmentation mix',M.MOLECULAR,source=xt_source)
 tn5 = g.product('xt_tn5','Transposase contribution in the amplicon tagmentation mix',M.CATALYST)
 ends = g.product('xt_loaded_oligos','Co-present loaded oligos; actual order and occupancy open',M.ADAPTER)
 g.react('xt_tagment_stock','Identify co-present transposome components',K.GENERIC,
         ((kit,I.TEMPLATE),),(tn5,ends),source=xt_source,changes_molecule=False)
 tagged_state = mol('Selected tagmented host WTA class',
                    role('WTA daughter fragment and transferred end intervals; exact geometry open'))
 tagged = g.product('xt_tagged', 'Tagmented host WTA', M.MOLECULAR, state=tagged_state)
 g.react('xt_tagment','Tagment the selected host WTA',K.TAGMENTATION,
         ((using,I.TEMPLATE),(tn5,I.CATALYST),(ends,I.STRUCTURAL),(report,I.CONDITION)),(tagged,),source=xt_source)
 nt = g.input('xt_nt', 'Neutralize Tagment Buffer from the reference workflow', M.CONDITION,
              source=xt_source)
 stopped = g.product('xt_neutralized','Neutralized WTA tagmentation product',M.MOLECULAR,state=tagged.state)
 g.react('xt_neutralize','Neutralize the recovered tagmentation reaction',K.QUENCHING,
         ((tagged,I.TEMPLATE),(nt,I.CONDITION)),(stopped,),source=xt_source)
 index_a = g.input('xt_index_a','Nextera XT index-primer role A; member open',M.OLIGO,source=xt_source)
 index_b = g.input('xt_index_b','Nextera XT index-primer role B; member open',M.OLIGO,source=xt_source)
 mix = g.input('xt_pcr_mix','Nextera PCR Master Mix',M.CATALYST,source=xt_source)
 library_state = mol('Native library',role('native platform ends and index selection unassigned'),
                     role('selected-cell daughter cDNA'),
                     role('UMI-bearing tag population where retained',molecular_feature=UMI))
 indexed = g.product('xt_indexed','Indexed host WTA library before cleanup',M.MOLECULAR,state=library_state)
 g.react('xt_index_pcr','Amplify and index the neutralized WTA fragments',K.PCR,
         ((stopped,I.TEMPLATE),(index_a,I.STRUCTURAL),(index_b,I.STRUCTURAL),(mix,I.CATALYST)),
         (indexed,),source=xt_source,geometry=PCRGeometry.unavailable(
             stopped.state,reason="The delegated workflow gives the reaction order. The selected "
                                  "kit revision, loaded strands and primer contacts remain unassigned."))
 beads = g.input('xt_index_cleanup_beads','Post-index library bead cleanup',M.SELECTION,source=xt_source)
 library = g.product('library','Native Nextera XT-derived selected-cell library',M.LIBRARY,state=indexed.state)
 waste = g.product('xt_index_waste','Excluded post-index cleanup fractions',M.WASTE)
 g.react('xt_index_cleanup','Recover the indexed library from the bead workup',K.CLEANUP,
         ((indexed,I.TEMPLATE),(beads,I.SELECTION)),(library,waste),source=xt_source,changes_molecule=False)
 g.discard(waste,'Excluded cleanup fractions; species-specific recovery remains open.')
 g.declare_reviewed_scope((kit.id,'xt_tagment_stock','xt_tagment',nt.id,'xt_neutralize',index_a.id,index_b.id,
                           mix.id,'xt_index_pcr',beads.id,'xt_index_cleanup'),xt_source)
 g.sequence(library,SequencingPlan(limitation=SOURCE_LIMITATION))
 return manual_scope(g)
REVIEWED=('cell','matrix_dt','agarose','conjugate','lysis','encapsulate_lyse','break_emulsion_selection','break_emulsion','wash2a_selection','wash2a','wash2b_selection','wash2b','rtwash1_selection','rtwash1','rtwash2_selection','rtwash2','rt','tso','rt_copy','switch','stop','stop_rt','tween1_selection','tween1','tween2_selection','tween2','tween3_selection','tween3','markers','marker_reverse','marker_probes','taq','marker_pcr','gate','sort','melt','recover_sorted','wta_f','wta_r','wta_pol','wta_components','wta_cycle_setting','wta','wta_cleanup_selection','wta_cleanup','library')
