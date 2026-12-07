"""PAIso-seq2019 source-owned mixed RNA/DNA extension, ssPCR and nativeSMRTbell boundary."""
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from chemdraw import Construct,Scene,Segment,MolecularState,feature,revcomp,complement_segments,circle_rows
from protocol_model import role
from pcr import PCRGeometry,PCRPrimer,PrimerExtension
from protocol_graph import DetailView,ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,SourceClaim,SourceDiscrepancy
import seqprimers as sp
TITLE="PAIso-seq — poly(A)-inclusive full-length isoform sequencing"
NOTES="01_paiso-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1038/s41467-019-13228-9">Liu et al., <i>Nature Communications</i> (2019)</a>; detailed protocol <a href="https://doi.org/10.1038/s41596-022-00704-8">Nat. Protocols (2022)</a>.'
SUMMARY = ("PacBio Sequel polymerase reads yield repeated subreads for circular consensus. "
           "The consensus reports the transcript isoform, copied poly(A) tail and a 16-base "
           "inline sample barcode. The study generally retained consensus reads with at "
           "least ten passes. The deposited CCS reads represent the insert.")
CAVEAT=('The 2019 paper (Methods, “PAIso-seq library construction”) names a PacBio '
        'SMRTbell Template Prep Kit without its version. The later <a href="https://doi.org/10.1038/s41596-022-00704-8">'
        '2022 author protocol</a> specifies kit 1.0-SPv3 (Materials and step 29), '
        'but that does not establish the 2019 experiment\'s kit. The <a href="https://www.pacb.com/wp-content/uploads/2015/09/Insert-SMRTbell-Template-Prep-Kit-1.0.pdf">'
        'PacBio 1.0 insert, p. 1</a> lists a Blunt Adapter, while the <a href="https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf">'
        'Express 2.0 overview, pp. 6 and 8</a> specifies a T-overhang adapter and A/T ligation. '
        'The model preserves the closed SMRTbell topology but leaves this experiment\'s '
        'end-preparation and insert–adapter junction geometry unresolved. Native hairpin roles '
        'carry no assigned bases or molecular length. '
        'The later protocol also adds 5′ iCiGiC and 3′ amine blocking to its TSO '
        '(Table 2); this model uses the 2019 Supplementary Table 1 TSO instead.')

PCR_HANDLE="AAGCAGTGGTATCAACGCAGAGT"
GUIDE_LINKER="AC"
TSO_LINKER="ACAT"
TSO_ORDERING=PCR_HANDLE+TSO_LINKER+"rGrG+G"
RT_PRIMER=PCR_HANDLE+GUIDE_LINKER
PCR_PRIMER=PCR_HANDLE
BARCODES = (
    "TCAGACGATGCGTCAT", "CTATACATGACTCTGC", "TACTAGAGTAGCACTC",
    "TGTGTATCAGTACATG", "GATCTCTACTATATGC", "ACAGTCTATACTGCTG",
    "ATGATGTGCTACATCT", "CTGCGTGCTCTACGAC", "GCGCGATACGATGACT",
    "CGCGCTCAGCTGATCG", "GCGCACGCACTACAGA", "ACACTGACGTCGCGAC",
    "CGTCTATATACGTATA", "ATAGAGACTCAGAGCT", "TAGATGCGAGAGTAGA",
)
DU_TAIL="dUTTTTTTTTdUTTTTTTTT"
SAMPLE_BARCODE=feature("sample_barcode","sample_index","whitelist",whitelist="original2019TableS1 2dU-BC1..15")
REPRESENTATIVE_BARCODE=BARCODES[2]
def seg(name,seq,tag=None,**kw):return Segment(name,seq,tag,**kw)
def extension_oligo(sample):
 if not 1<=sample<=15:raise ValueError('sourceBCmember mustbe1..15')
 return RT_PRIMER+BARCODES[sample-1]+DU_TAIL

def extension_oligo_state(sample=3):
 return Construct([seg('RTprimerDNA',RT_PRIMER),seg('BC'+str(sample),BARCODES[sample-1],'cbc',feature=SAMPLE_BARCODE),seg('firstdU','U',note='DNAdeoxyuridine; USERsite'),seg('firstT8','T'*8),seg('seconddU','U',note='DNAdeoxyuridine; USERsite'),seg('secondT8','T'*8)],name='source2dUguideBC'+str(sample))
def tso_state():return Construct([seg('sourceTSODNAprefix',PCR_HANDLE+TSO_LINKER),seg('rG1','G',note='physicalRNA G'),seg('rG2','G',note='physicalRNA G'),seg('LNA-G','G',note='physical+G lockednucleicacid')],name='original2019TSO')

def first_parts(switched=False):
 parts=[seg('sourceRTprimer',RT_PRIMER),seg('copiedBC3',REPRESENTATIVE_BARCODE,'cbc',feature=SAMPLE_BARCODE),role('DNAcopyofnativeRNApolyAtail; nonAcontent/lengthretained'),role('antisense transcriptDNA')]
 if switched:parts += [role('native switchjunction/terminalC extentunassigned'),seg('copiedTSODNAprefix',revcomp(PCR_HANDLE+TSO_LINKER))]
 return parts
PCR_REFERENCE=Construct(first_parts(True),name='Representative switched cDNA')
PCR_BODY=Construct([seg('PCR primer',PCR_PRIMER)],name='Published PAIso-seq PCR primer')
FIRST_COPY=PrimerExtension(PCR_REFERENCE,PCR_BODY,len(PCR_PRIMER),
    'The printed PCR primer binds the copied TSO site on the native switched single strand.')
INSERT=FIRST_COPY.product('PAIso2019 BC3 representative PCR daughter')

FINAL_LIBRARY=None
SEQ_PRIMERS=()
SHOW_READ_CONTENT=False
SEQUENCING_ENDING = (
    'PacBio Sequel polymerase reads yield subreads for circular consensus. Sample '
    'identity comes from a 16-nt barcode in the consensus sequence. The study '
    'generally retained reads with at least ten passes for analysis. The deposited '
    'GV oocyte runs SRR8798075 and SRR9130368 are described by the authors as CCS '
    'reads. These cover a consensus insert, leaving the physical SMRTbell hairpin '
    'junction and sequencing-primer geometry unresolved.'
)
POLYMERASE_HANDLING = 'Yes — derive consensus and use the inline barcode for demultiplexing'
READ_SPECS = (sp.ReadContent('Polymerase read', 'not fixed',
                            'Repeated subreads of full-length cDNA and its copied RNA poly(A) tail',
                            POLYMERASE_HANDLING),)

def original_rna_parts(extended=False):
 parts = [role('original RNAtranscript; physicalU'),
          role('original RNApolyAtail; variablelength and nonAcontent')]
 if extended:
  parts += [seg('DNAcopiedBC3',revcomp(REPRESENTATIVE_BARCODE),'cbc',feature=SAMPLE_BARCODE),
            seg('DNAcopiedRTguide',revcomp(RT_PRIMER))]
 return parts

def native_state(stage, *, captured_duplex=None):
 sc=Scene()
 if stage in ('rna','extended','user'):
  parts = original_rna_parts(extended=stage != 'rna')
  sc.strand('originalRNA',parts,label='originalRNA'+(' with dNTP-derived DNA3′extension' if stage!='rna' else ''))
  if stage=='extended':sc.strand('guide',list(extension_oligo_state()),label='independent DNAguide; bothdUphysical, pairingextentunassigned')
  if stage=='user':sc.strand('guidefragments',[role('USER-cleaved dUguideDNA fragments; chemistrynotphysicalremoval')])
 elif stage in ('first','switched'):
  sc.strand('cDNA',first_parts(stage=='switched'),label='actual '+('switched' if stage=='switched' else 'first')+' ssDNA')
  sc.strand('originalRNA',original_rna_parts(extended=True),
            label='Original RNA with DNA extension; pairing and subsequent recovery unassigned')
 elif stage in ('amplified','selected'):
  parts=list(INSERT);sc.strand('daughter',parts,label='PCRdaughter DNA; originalRNA/dU/TSOrG/LNA modifications not copied')
  sc.anneal('daughteropposite',complement_segments(parts),to='daughter',pair=(parts[0].name+"'",parts[0].name),unpaired=tuple(p.name+"'" for p in parts if p.is_role_token()))
 elif stage=='smrtbell':
  parts=[*captured_duplex.strands['daughter'].segs,
         role('native hairpin A; bases and ligating termini unassigned'),
         *captured_duplex.strands['daughteropposite'].segs,
         role('native hairpin B; bases and ligating termini unassigned')]
  rows=list(circle_rows(Construct(parts,name='sourceclosedSMRTbell; topologyonly'),closure_label='two nativehairpins join oppositeinsertstrands; no fixedhairpinlength'))
  residual=Scene();residual.strand('residuals',[role('possible originalDNA/RNA/guide/TSO/PCR and unclosedclasses; kit-specific recoveryunassigned')]);rows.extend(residual.rows())
  return MolecularState('nativeSMRTbell closedcircuit; hairpinendgeometry unassigned',tuple(rows))
 sc.strand('otherlineages',[role('independent otherRNA species / possible guidefragments, residualoligos and originalcDNA; classrecoveryunassigned')])
 return sc

def oligos():
 return [f'TSO—5′-{TSO_ORDERING}-3′',f'RTprimer—5′-{RT_PRIMER}-3′',f'PCRprimer—5′-{PCR_PRIMER}-3′',*[f'2dU-BC{i}—5′-{extension_oligo(i)}-3′' for i in range(1,16)]]

def protocol_graph():
 graph=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CATALYST,state=None):return graph.input(i,l,k,state=state)
 def prod(i,l,stage,kind=M.MOLECULAR):return graph.product(i,l,kind,state=native_state(stage))
 def clean(i,l,x,state=None):
  sel=inp(i+'_selection',l,M.SELECTION);y=graph.product(i+'_out',l+'retained',x.kind,state=state or x.state);w=graph.product(i+'_waste','physicalnonretainedfraction',M.WASTE)
  graph.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(sel,I.SELECTION)),(y,w));graph.discard(w,'Sourcephysical nonretainedfraction; complete classpuritynotasserted.');return y
 rna=graph.input('rna','selectedbulkGV-oocyte totalRNA; BC3guide branch',M.BIOLOGICAL,state=native_state('rna'),primary=True)
 guide=inp('extension_oligo','originalTableS1BC3DNAguide with2dU/T8spacing',M.OLIGO,extension_oligo_state())
 kl = inp('extension_polymerase', 'Klenow fragment (exo−)')
 nucleotides = inp('extension_nucleotides', 'Source dNTP substrate for end extension', M.MOLECULAR)
 extension_heat = inp('extension_temperature', '37 °C for 1 hour', M.CONDITION)
 extended=prod('extended','RNA–DNA chimeric3′extension plus originalDNAguide','extended')
 graph.react('extend_tail','Template originalRNA3′end extension with dNTP-derivedDNA',K.EXTENSION,((rna,I.TEMPLATE),(guide,I.STRUCTURAL),(kl,I.CATALYST),
             (nucleotides,I.STRUCTURAL),(extension_heat,I.CONDITION)),(extended,))
 graph.declare_reviewed_scope((nucleotides.id, extension_heat.id),
                              'Published PAIso-seq Methods, PMC6876564 JATS 144')
 user = inp('user', 'USER enzyme (NEB)')
 cleavage_conditions = inp('user_incubation', '37 °C for 30 min', M.CONDITION)
 digested=prod('digested','endextendedRNA plus cleavedguideDNA fragments','user')
 graph.react('open_du','Cleave guideDNA at two physicaldU sites',K.DIGESTION,((extended,I.TEMPLATE),(user,I.CATALYST),(cleavage_conditions,I.CONDITION)),(digested,))
 graph.declare_reviewed_scope((cleavage_conditions.id,),
                              'Published PAIso-seq Methods, PMC6876564 JATS 144')
 binding_buffer = inp('rna_binding_buffer', '50 µL RNA-binding buffer', M.CONDITION)
 binding_ethanol = inp('rna_binding_ethanol', '50 µL absolute ethanol', M.MOLECULAR)
 binding_mix = graph.product('rna_binding_mix', 'End-extended and cleaved-guide RNAs in the column loading mix',
                             M.MOLECULAR, state=digested.state)
 graph.react('prepare_rna_column', 'Add RNA-binding buffer and ethanol before column loading',
             K.GENERIC, ((digested,I.TEMPLATE),(binding_buffer,I.CONDITION),
                         (binding_ethanol,I.STRUCTURAL)),
             (binding_mix,),changes_molecule=False)
 graph.declare_reviewed_scope((binding_buffer.id, binding_ethanol.id, 'prepare_rna_column'),
                              'Published PAIso-seq Methods, PMC6876564 JATS 144')
 column = inp('rna_column', 'Zymo-Spin IC column', M.SELECTION)
 bound_rna = graph.product('column_bound_rna', 'End-extended RNA retained on the loaded column',
                           M.MOLECULAR, state=binding_mix.state)
 flowthrough = graph.product('rna_column_flowthrough', 'Separated column load flow-through', M.WASTE)
 graph.react('bind_rna_column', 'Capture the selected RNA fraction on the Zymo column',
             K.AFFINITY_CAPTURE, ((binding_mix,I.TEMPLATE),(column,I.SELECTION)),
             (bound_rna,flowthrough), changes_molecule=False, source=SOURCE)
 graph.discard(flowthrough,'The Methods carry the column-bound fraction into washing.')
 washed_rna = clean('clean_rna','Wash the RNA-loaded Zymo column',bound_rna)
 elution_water=inp('rna_elution_water','6–8 µL nuclease-free water',M.CONDITION)
 released=graph.product('eluted_rna','End-extended RNA in the column eluate',M.MOLECULAR,state=washed_rna.state)
 spent_column=graph.product('spent_rna_column','Column after elution',M.WASTE)
 graph.react('elute_rna','Elute the washed column into nuclease-free water',K.EXTRACTION,
             ((washed_rna,I.TEMPLATE),(elution_water,I.CONDITION)),(released,spent_column),
             changes_molecule=False)
 graph.discard(spent_column,'The original carries the eluate forward.')
 graph.declare_reviewed_scope((column.id,'bind_rna_column',elution_water.id,'elute_rna'),SOURCE)
 rp=inp('rt_primer','TableS1RTprimer',M.OLIGO,Construct([seg('RTprimer',RT_PRIMER)]));rtase=inp('reverse_transcriptase','template-switchingRT; source sayssimilarlySmartseq2; exactpredecessorconditionsunread')
 first=prod('first','actualtail-inclusive firstssDNA plusoriginalRNA','first');graph.react('rt','Reverse-transcribe endextendedRNA withsourceRTprimer',K.REVERSE_TRANSCRIPTION,((released,I.TEMPLATE),(rp,I.STRUCTURAL),(rtase,I.CATALYST)),(first,))
 tso=inp('tso','original 2019 TSO with physical rGrG+G',M.OLIGO,tso_state())
 switched_scene=native_state('switched')
 switched=graph.product('switched','Switched ssDNA and co-present source templates',
                        M.MOLECULAR,state=MolecularState('Switched cDNA mixture',tuple(switched_scene.rows())),
                        chemical_state=PCR_REFERENCE)
 graph.react('switch','Template-switch at the reached RNA 5′ end',K.TEMPLATE_SWITCHING,
             ((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rtase,I.CATALYST)),(switched,))
 pp=inp('pcr_primer','original Table S1 single PCR primer stock',M.OLIGO,PCR_BODY)
 pol=inp('pcr_polymerase','KAPA HiFi HotStart ReadyMix; native cycle count unassigned')
 initial=graph.product('first_primer','Primer molecules contributing to the first copy',
                       M.OLIGO,state=PCR_BODY)
 later=graph.product('later_primer','Remaining molecules from the same primer addition',
                     M.OLIGO,state=PCR_BODY)
 graph.react('primer_allocation','Account for primer contributions within the source PCR',
             K.SPLIT,((pp,I.TEMPLATE),),(initial,later))
 paired=graph.product('paired_pcr_input','Representative paired cDNA within amplification',
                      M.MOLECULAR,state=native_state('amplified'),chemical_state=INSERT,inferred=True)
 graph.react('first_pcr_copy','Copy the switched strand within the source PCR',
             K.EXTENSION,((switched,I.TEMPLATE),(initial,I.STRUCTURAL),(pol,I.CATALYST)),
             (paired,),geometry=FIRST_COPY)
 amp=prod('amplified','Tail-inclusive PCR daughters plus residual templates','amplified')
 geometry=PCRGeometry.symmetric(paired.chemical_state,
    PCRPrimer('Published PCR primer',PCR_PRIMER,anneal_nt=len(PCR_PRIMER)),
    statement='The same printed PCR primer binds opposite sites after the first copy. '
              'The RT and TSO linker tracts, unresolved switch junction and source '
              'tail remain internal to the selected amplification reference.')
 graph.react('pcr','Amplify the resulting paired cDNA with the same primer',K.PCR,
             ((paired,I.TEMPLATE),(later,I.STRUCTURAL),(pol,I.CATALYST)),(amp,),geometry=geometry)
 a=graph.product('allocated_200','portion allocated to >200-bp selection',M.MOLECULAR,state=amp.state)
 b=graph.product('allocated_2000','independent portion allocated to >2-kb selection',M.MOLECULAR,state=amp.state)
 graph.react('allocate','Allocate source two portions forindependentbeadselections',K.SPLIT,((amp,I.TEMPLATE),),(a,b),changes_molecule=False)
 a=clean('select_200','PurePB1×;>200bp fraction',a);b=clean('select_2000','PurePB0.4×;>2kb fraction',b)
 molarity=inp("equimolar_rule","sourceequalmolarcontributions; takevolumesunassigned",M.CONDITION)
 chosen=[]
 for name,x in (('shortcutoff',a),('longcutoff',b)):
  take=graph.product(name+'_equimolar','equimolar contribution from '+name,M.MOLECULAR,state=x.state);left=graph.product(name+'_remainder','unallocatedfraction; physicalfateunassigned',M.MOLECULAR,state=x.state)
  graph.react(name+'_sample','Takeequimolarcontribution from'+name,K.SAMPLING,((x,I.TEMPLATE),(molarity,I.CONDITION)),(take,left),changes_molecule=False)
  from protocol_graph import Terminal,Disposition
  graph.mark_terminal(Terminal(left.id,Disposition.UNRESOLVED,'Not assignedtopooledSMRTbellinput; no physicaldisposalasserted.'));chosen.append(take)
 pool=graph.product('selected','Equimolar pool of independently selected cDNA populations',
                    M.MOLECULAR,state=chosen[0].state)
 graph.react('pool','Recombine two selectedpopulations at equalmolarity',K.POOL,tuple((x,I.TEMPLATE) for x in chosen),(pool,),changes_molecule=False)
 kit=inp('native_kit','SMRTbell Template Prep Kit; 2019 stock revision unassigned',M.CONDITION)
 native_stock = Scene()
 native_stock.strand('2019 kit hairpin', [role('Hairpin sequence and ligating termini unassigned')])
 adapter=inp('native_hairpin','SMRTbell hairpin adapter; exact sequence and end geometry unassigned',
             M.ADAPTER, state=native_stock)
 lib=graph.product('library','Closed SMRTbell template with possible original or unclosed classes',
                   M.LIBRARY,state=native_state('smrtbell',captured_duplex=pool.state))
 graph.react('native_smrtbell','Ligate circular adapters to the pooled cDNA',K.LIGATION,
             ((pool,I.TEMPLATE),(adapter,I.STRUCTURAL),(kit,I.CONDITION)),(lib,),
             geometry=AdapterLigationGeometry.unavailable(
                 '2019 Fig. 1a identifies circular adapter ligation. The selected pool carries the '
                 'source PCR duplex interior. Methods leaves kit revision, precursor end processing, '
                 'hairpin ends and nuclease workup unassigned. The PacBio 1.0 insert '
                 'lists a blunt adapter; the distinct Express 2.0 guide describes A/T '
                 'ligation. Neither document establishes the 2019 study stock.',
                 pool.state, adapter.state))
 reference_end = dA_tailed_scene(
     EndPreparedDuplex(Construct(pool.state.strands['daughter'].segs),
                       five_prime_phosphate=None, overhang_inferred=True),
     label='INFERRED — same insert in the Express 2.0 A/T comparator')
 tip = Segment('Express 2.0 Overhang Adapter v3 terminal dT', 'T', inferred=True)
 reference_end.anneal('reference hairpin tip', (tip,), to='top',
                      pair=(tip.name, 'top 3-prime dA'))
 reference_end.overhang('reference hairpin tip', tip.name, polarity='3-prime', owner='adapter',
                        text='Vendor T overhang paired to the comparator insert dA')
 graph.annotate(DetailView(
     'native_smrtbell', 'INFERRED — Express 2.0 adapter contact for comparison',
     'PacBio Express 2.0 overview pp. 6 and 8 identifies Overhang Adapter v3 with a T '
     'overhang and A/T ligation. The same selected PCR interior is shown as a comparison. '
     'The 2019 study did not specify this version or establish the native junction.',
     state=reference_end))
 anneal=inp('sequencing_primer','source sequencingprimer; sequence/memberunassigned',M.OLIGO);ann=graph.product('annealed_library','sequencing-primer-annealed SMRTbell',M.LIBRARY,state=lib.state)
 graph.react('anneal_sequencing','Anneal source sequencingprimer',K.HYBRIDIZATION,((lib,I.TEMPLATE),(anneal,I.STRUCTURAL)),(ann,))
 polymerase=inp('sequencing_polymerase','sourcePacBio polymerase',M.MOLECULAR);loaded=graph.product('polymerase_loaded','polymerase-bound SMRTbell',M.LIBRARY,state=ann.state)
 graph.react('bind_polymerase','Bind source sequencingpolymerase',K.BINDING,((ann,I.TEMPLATE),(polymerase,I.STRUCTURAL)),(loaded,))
 mag=inp('magbeads','sourceMagbeads',M.SELECTION);final=graph.product('sequencing_library','Magbead-bound PacBio Sequel template',M.LIBRARY,state=loaded.state)
 graph.react('load_magbeads','Bind polymerase–template toMagbeads',K.BINDING,((loaded,I.TEMPLATE),(mag,I.SELECTION)),(final,))
 instrument=graph.input('sequel','PacBio Sequel at Annoroad or Novogene',M.CONDITION,source=SOURCE)
 on_instrument=graph.product('loaded_smrtbell','Magbead-bound template presented for Sequel acquisition',
                            M.LIBRARY,state=final.state)
 graph.react('load_sequel','Present the bead-bound polymerase–template complex for Sequel acquisition',
             K.GENERIC,((final,I.TEMPLATE),(instrument,I.CONDITION)),(on_instrument,),
             changes_molecule=False,source=SOURCE)
 graph.declare_reviewed_scope(('sequel','load_sequel','loaded_smrtbell'),SOURCE)
 graph.sequence(on_instrument, SequencingPlan(
     acquired_roles=('Polymerase read',),
     read_uses={'Polymerase read': POLYMERASE_HANDLING},
     limitation=SEQUENCING_ENDING,
 ))
 graph.declare_reviewed_scope(('equimolar_rule','rna','extension_oligo','extension_polymerase','extend_tail','user','open_du','clean_rna_selection','clean_rna','rt_primer','reverse_transcriptase','rt','tso','switch','pcr_primer','pcr_polymerase','primer_allocation','first_pcr_copy','pcr','allocate','select_200_selection','select_200','select_2000_selection','select_2000','shortcutoff_sample','longcutoff_sample','pool','native_kit','native_hairpin','native_smrtbell','sequencing_primer','anneal_sequencing','sequencing_polymerase','bind_polymerase','magbeads','load_magbeads','sequencing_library'),SOURCE)
 graph.annotate(SourceDiscrepancy("extension_oligo","Guide-oligo dU/T spacing differs between Results and Supplementary Table 1",
     (SourceClaim("Results, first PAIso-seq paragraph (PMC6876564 JATS text line 54; article PDF text line 158)","3′ end 5′-dUTTTTTTTdUTTTTTTT-3′ (seven T after each dU)"),
         SourceClaim("Supplementary Table 1, rows 2dU-BC1–2dU-BC15","3′ end dUTTTTTTTTdUTTTTTTTT (eight T after each dU)")),
        "The drawn ordering strings use the Supplementary Table 1 oligos.",
        "The table is the base-level ordering list for every barcode member; the Results value is an in-text summary.",
        "The inspected 2019 article and supplement do not reconcile the two values; the later 2022 protocol was not used to settle it."))
 graph.annotate(SourceDiscrepancy("rt_primer","Primer handles described as 'TSO minus triple G'",
     (SourceClaim("Results, first PAIso-seq paragraph (JATS text line 54)","guide, RT and PCR primers carry the TSO sequence minus the triple G"),
         SourceClaim("Supplementary Table 1, rows TSO / RT primer / PCR primer","TSO …GAGTACATrGrG+G; RT primer ends …GAGTAC; PCR primer ends …GAGT")),
        "The exact Supplementary Table 1 primers are drawn.",
        "Removing rGrG+G from the TSO leaves …GAGTACAT, which neither printed primer matches.",
        "The Results wording is likely descriptive; no source states why the RT and PCR primers stop short of ACAT."))
 return graph.require_publishable()
