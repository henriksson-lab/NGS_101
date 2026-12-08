"""Original Ion Torrent emRiboSeq; RNaseH2 capture, no borrowed Illumina endpoint."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct,Scene,Segment,oligo,revcomp,complement_segments
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from protocol_model import molecule,role
import seqprimers as sp
PAGE_FILE='emriboseq.html';TITLE='emRiboSeq — original Ion Torrent RNaseH2 end capture';NOTES='01_emriboseq.html'
SOURCE='<a href="https://doi.org/10.1038/nature14183">Reijns et al. (2015)</a>, associated accepted manuscript PMC4374164, library preparation, adapter design and analysis Methods.'
RNASE_H2_PREPARATION = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3060506/'
RNASE_H2_SOURCE = ('Reijns et al. 2011, ref. 60, Experimental Procedures: Cloning, Protein '
                   'Expression, and Purification and Enzyme Activity Assays; '
                   'emRiboSeq Methods supplies the local digestion and heat inactivation.')
SUMMARY='Attach trP1, block old 3′ ends with ddATP, then nick with RNase H2. A phosphorylated adapter ligates new 3′-OH ends through a biotinylated random splint. Release the nonbiotinylated strand, copy with primer A, size-select and perform Ion Torrent emulsion PCR.'
CAVEAT='INFERRED — strand assemblies derive from printed original Ion adapters; genomic positions and run primers are unassigned. This is PGM/Proton with OneTouch emPCR,not a later Illumina EndoSeq recipe. No pre-sequencing library amplification is inserted before source second-strand synthesis and gel selection. Random6 is splint degeneracy,notUMI. The printed trP1 bottom has a blocked terminal base outside its maximal paired core; that base is retained rather than silently corrected. Full VOR and source-linked originals remain unreviewed.'
TRP1_CORE='CCTCTCTATGGGCAGTCGGTGAT';TRP1_TOP=TRP1_CORE+'T';TRP1_BOTTOM='ATCACCGACTGCCCATAGAGAGGC'
A_TOP='CTGAGTCGGAGACACGCAGGGATGAGATGG';A_BOTTOM=revcomp(A_TOP)+'N'*6;PRIMER_A='CCATCTCATCCCTGCGTGTCTCCGAC'
CAPTURED=Construct((Segment('trP1top',TRP1_TOP),role('captured upstream genomic DNA'),Segment('covalentA-top',A_TOP)),name='INFERRED — nonbiotinylated captured strand')
FINAL_CAPTION='INFERRED — newly synthesized complement of captured strand; no biotin or random-splint6 is covalently assigned to it. Source physical terminal chemistry and exact Ion run primers remain separately qualified.'
SEQ_PRIMERS=();SEQUENCING_UNAVAILABLE='Original Ion Torrent PGM 318 or Proton PI chip (published Supplementary Table 2) after OneTouch emulsion PCR. Exact flow and read-length configuration, loaded run primers and emPCR primer polymers remain unassembled.'
SEQUENCING_ENDING='The source maps the rNMP one base upstream and on the opposite strand from the read 5′ end. No library amplification preceded second-strand synthesis and selection; platform emulsion PCR remains separate. Reads were not deduplicated.'
READ_SPECS=(sp.read_spec('Read 1','unassigned','original Ion readout; source opposite-strand upstream coordinate assignment','include'),)
def state(label,*,debris=''):
 sc=Scene();sc.strand('dna',[role(label)],label='DNA target class')
 if debris:sc.strand('other',[role(debris)],label='separate material until cleanup')
 return sc

def trp1_scene():
 sc=Scene();sc.strand('top',[Segment('trP1core',TRP1_CORE),Segment('trP1T','T')],label='trP1 top; final bond phosphorothioate')
 sc.anneal('bottom',[Segment('bottomcore',TRP1_BOTTOM[:-1]),Segment('blockedterminalC',TRP1_BOTTOM[-1])],to='top',pair=('bottomcore','trP1core'),label='trP1-bottom',mod5='5Phos',mod3='dideoxy',unpaired=('blockedterminalC',))
 sc.ligation_end('top','trP1T',kind='cohesive',polarity='3-prime',owner='adapter');return sc

def trp1_joined_end(recipient: Scene, adapter: Scene) -> Scene:
    """Track one selected fragment end and both supplied adaptor strands."""
    top = recipient.strands["top"]
    bottom = recipient.strands["bottom"]
    donor_top = adapter.strands["top"]
    donor_bottom = adapter.strands["bottom"]
    scene = Scene()
    scene.strand("parent", [*donor_top.segs, *top.segs], mod5=donor_top.mod5,
                 label="INFERRED — adapter-to-genome strand")
    scene.anneal("opposite", [*bottom.segs, *donor_bottom.segs], to="parent",
                 pair=(donor_bottom.segs[0].name, donor_top.segs[0].name),
                 mod5=bottom.mod5, mod3=donor_bottom.mod3,
                 unpaired=(donor_bottom.segs[-1].name,),
                 label="INFERRED — genome-to-adapter strand")
    scene.junction("parent", donor_top.segs[-1].name, top.segs[0].name)
    scene.junction("opposite", bottom.segs[-1].name, donor_bottom.segs[0].name)
    scene.overhang("parent", top.segs[-1].name, polarity="3-prime",
                   owner="substrate", text="Untouched distal dA in this one-end view")
    scene.note("parent", "The source phosphorothioate bond remains immediately before the adapter T.")
    return scene


def a_scene():
 sc=Scene();sc.strand('top',[Segment('Atop',A_TOP)],label='A-top',mod5='5Phos',mod3='dideoxy')
 sc.anneal('bottom',[Segment('Abottomcore',revcomp(A_TOP)),Segment('random6','N'*6,placeholder=True,note='Source random splint degeneracy; not a UMI')],to='top',pair=('Abottomcore','Atop'),label='A-bottom',mod5='biotin',mod3='C3')
 sc.ligation_end('top','Atop',kind='splinted',polarity='5-prime',owner='adapter');return sc

def oligos():return tuple(oligo(n,[Segment(n,x)],mods=m) for n,x,m in [('trP1top',TRP1_TOP,'finalbondphosphorothioate'),('trP1bottom',TRP1_BOTTOM,'5Phos;3-prime dideoxy'),('Atop',A_TOP,'5Phos;3-prime dideoxy'),('Abottom',A_BOTTOM,'5-primebiotin;3-primeC3'),('primerA',PRIMER_A,'')])

def nick_classes(*,stage='before'):
 """Role-level site classes; no genomic bases or coordinates are assigned."""
 sc=Scene()
 if stage=='before':
  sc.strand('substrate',[role('upstream DNA',inferred=True),role('embedded rNMP',inferred=True),role('downstream DNA',inferred=True)],
            label='rNMP-containing strand',mod3='old end dd-blocked')
 else:
  sc.strand('upstream',[role('upstream DNA',inferred=True)],label='Upstream nick product',mod3='OH')
  sc.strand('downstream',[role('embedded rNMP / downstream DNA',inferred=True)],label='Downstream nick product',
            mod5='P' if stage=='nick' else 'OH',mod3='old end dd-blocked')
 sc.strand('opposite',[role('opposite genomic DNA',inferred=True)],label='Uncut opposite strand')
 if stage == 'sap':
  sc.ligation_end('upstream', 'upstream DNA', kind='splinted', polarity='3-prime',
                  owner='substrate')
 return sc


def captured_scene(*,splint=False):
 sc=Scene();sc.strand('captured',list(CAPTURED),label='INFERRED — captured genomic strand',mod3='dideoxy')
 sc.junction('captured', CAPTURED.segments[1].name, 'covalentA-top',
             'Genomic 3′ end joined to A-top')
 if splint:
  sc.anneal('splint',[Segment('splint A core',revcomp(A_TOP)),Segment('random splint tail','N'*6,placeholder=True)],
            to='captured',pair=('splint A core','covalentA-top'),unpaired=('random splint tail',),
            mod5='biotin',mod3='C3',label='Source noncovalent A-bottom')
  sc.note('splint','Random N6: noncovalent splint; not UMI')
 return sc


def second_strand_scene(retained, extension):
 sc=deepcopy(retained)
 parent=retained.strands['captured']
 copied=list(extension.product())
 adapter_end=parent.segs[-1]
 first_paired=copied[0]
 shift=extension.site()[0]-extension.template.span(adapter_end.name)[0]
 sc.anneal('copy',copied,to='captured',pair=(first_paired.name,adapter_end.name),
           shift=shift,unpaired=tuple(x.name for x in copied if x.is_role_token()),
           label='INFERRED — newly synthesized primer A complement')
 return sc


SOURCE_OLIGO_EXCEPTIONS={'trp1_top':'Source spells internal bond as -phosphorothioate-T; shared parser may not rejoin this English-word modification. Local source test checks full printed23base-phosphorothioate-T,retainingterminalT.'}

def inventory(g,key,label,nt_label):
 stock=g.input(key,label,K.MOLECULAR)
 enzyme=g.product(key+'_enzyme','Enzyme class from '+label,K.CATALYST)
 nts=g.product(key+'_nts',nt_label,K.MOLECULAR)
 buffer=g.product(key+'_buffer','Actual buffer/condition classes; full formulation unassembled',K.CONDITION)
 g.react(key+'_components','Copresent source supply classes; not physical separation or fresh duplicate additions',S.GENERIC,((stock,R.TEMPLATE),),(enzyme,nts,buffer),changes_molecule=False)
 return enzyme,nts,buffer

def allocation(g,key,x,label,qc=False):
 selected=g.product(key+'_selected',label,K.QC if qc else K.MOLECULAR,state=x.state,chemical_state=x.chemical_state)
 rest=g.product(key+'_remainder','Untransferred source DNA stock; amount/fate unassigned',K.MOLECULAR,state=x.state,chemical_state=x.chemical_state)
 g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(selected,rest))
 g.mark_terminal(Terminal(selected.id if qc else rest.id,Disposition.QC if qc else Disposition.UNRESOLVED,'Analytical allocation excluded from production'if qc else'Actual untransferred stock remains outside selected processing'))
 return rest if qc else selected

def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Reijns2015 associated manuscript original Ionlibrary Methods; all printed sourceoligos')
 dna=g.input('dna','purified yeast genomic DNA with embedded rNMP',K.MOLECULAR,state=state('genomic DNA;positionsunassigned'),primary=True)
 def op(i,label,kind,x,condition,outstate,*,rk=K.CONDITION,rr=R.CONDITION):
  if i in ('endprep','block'):
   enzyme,nts,buffer=inventory(g,i+'_reagent','Actual '+condition+' aggregate supplies; original stock packaging unassigned','Actual ddATP contribution'if i=='block'else'Actual end-repair/dA-tailing nucleotide classes; exact mixture unassembled')
   ports=((enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION))
  else:ports=((g.input(i+'_reagent',condition,rk),rr),)
  y=g.product(i+'_dna',label,K.MOLECULAR,state=outstate);g.react(i,label,kind,((x,R.TEMPLATE),)+ports,(y,));return y
 def clean(i,x,label,*,outstate=None,kind=K.MOLECULAR):
  r=g.input(i+'_condition',label,K.CONDITION);y=g.product(i+'_retained','recoveredDNA',kind,state=x.state if outstate is None else outstate,chemical_state=x.chemical_state);w=g.product(i+'_waste','purificationremovedfractions',K.WASTE)
  g.react(i,label,S.CLEANUP,((x,R.TEMPLATE),(r,R.CONDITION)),(y,w));g.discard(w,'Actualsourcepurification;noquantitativerecoveryassumption.');return y
 current=op('sonicate','Sonicate to about 400 bp',S.FRAGMENTATION,dna,'BioruptorPlus',state('sonicated genomic DNA'))
 current=clean('precipitate_sheared_dna',current,'Concentrate sheared DNA by ethanol precipitation')
 current=clean('fragment_cleanup',current,'Size-select the recovered DNA with 1.2 volumes of AMPure XP')
 current=allocation(g,'nanodrop_qc',current,'Actual NanoDrop analytical allocation before end preparation',qc=True)
 current=allocation(g,'endprep_input',current,'Actual up to 5 µg DNA selected for end preparation')
 current=op('endprep','NEBNext end repair and dA-tailing',S.END_REPAIR,current,'sourceNEBNextEndRepair/dA-Tailing',dA_tailed_scene(EndPreparedDuplex(
     Construct([Segment("Genomic duplex interval", "N" * 12, placeholder=True,
                        note="Display width only; genomic sequence and length vary")]),
     five_prime_phosphate=True)),rk=K.CATALYST,rr=R.CATALYST)
 current=clean('endprep_cleanup',current,'1.2xAMPure;subsequentbeadscaptureNaCl/PEG')
 top=g.input('trp1_top','trP1top;terminalbondphosphorothioate',K.OLIGO,state=Construct([Segment('trP1top',TRP1_TOP)]))
 bottom=g.input('trp1_bottom','trP1bottom;5Phos,3dideoxy',K.OLIGO,state=Construct([Segment('trP1bottom',TRP1_BOTTOM)]))
 trp1=g.product('trp1','sourceannealedtrP1adapterpair',K.ADAPTER,state=trp1_scene())
 g.react('anneal_trp1','AnnealprintedtrP1pair;95C5min,gradualcooling',S.HYBRIDIZATION,((top,R.TEMPLATE),(bottom,R.STRUCTURAL)),(trp1,))
 ligase,ligation_other,ligation_buffer=inventory(g,'ligation_mix','Actual NEBNext Quick Ligation aggregate supplies; stock packaging unassigned','Other actual ligation molecular supplies; identities/doses unassembled')
 joined=g.product('trp1_ligated','INFERRED — one trP1-ligated genomic end',K.MOLECULAR,
                  state=trp1_joined_end(current.state, trp1.state),inferred=True)
 g.react('trp1_ligate','INFERRED — ligate trP1 before end blocking',S.LIGATION,((current,R.TEMPLATE),(trp1,R.STRUCTURAL),(ligase,R.CATALYST),(ligation_other,R.STRUCTURAL),(ligation_buffer,R.CONDITION)),(joined,),geometry=AdapterLigationGeometry.known(
     'cohesive', trp1.state, current.state,
     contact_pairs=((trp1.state.overhangs[0], current.state.overhangs[1]),),
     statement='Source trP1 3′T pairs with the selected genomic 3′dA. The blocked bottom C is retained as printed.'))
 current=op('block','Block old free 3′ ends',S.TAILING,joined,'TdT/ddATP,20Uperµg,37C2h',nick_classes(),rk=K.CATALYST,rr=R.CATALYST)
 current=clean('block_cleanup',current,'AMPurepurification;removebeads',outstate=current.state)
 rnase_h2 = g.input('nick_reagent', 'Purified recombinant human RNase H2 heterotrimer', K.CATALYST,
                    source=RNASE_H2_SOURCE)
 nick_conditions = g.input('nick_conditions',
     'Cited RNase H2 reaction buffer; emRiboSeq uses 10 pmol enzyme per µg library at 37°C for 2 h',
     K.CONDITION, source=RNASE_H2_SOURCE)
 nicked = g.product('nick_dna', 'Nicked duplex class with new upstream 3′OH and downstream 5′ phosphate',
                    K.MOLECULAR, state=nick_classes(stage='nick'))
 g.react('nick', 'Nick immediately 5′ of an embedded ribonucleotide', S.DIGESTION,
         ((current,R.TEMPLATE),(rnase_h2,R.CATALYST),(nick_conditions,R.CONDITION)), (nicked,))
 current=op('nick_inactivation','Heat-inactivate RNase H2',S.THERMAL_TREATMENT,nicked,
            'Source 80°C for 20 min',nicked.state)
 current=clean('nick_cleanup',current,'1.8xAMPure')
 current=op('sap','Remove 5′ phosphates',S.DEPHOSPHORYLATION,current,'SAP5U,37C1hperµg;65C15min',nick_classes(stage='sap'),rk=K.CATALYST,rr=R.CATALYST)
 current=clean('sap_cleanup',current,'AMPurepurification',outstate=current.state)
 current=op('denature','Denature and snap-cool',S.THERMAL_TREATMENT,current,'95C5min;snapcool',current.state)
 adapter=g.input('a_adapter','sourceAadapter/biotinsplint',K.ADAPTER,state=a_scene())
 complex_state=captured_scene(splint=True)
 captured=g.product('captured','INFERRED — A-top-ligatedDNAwithbiotinylatedsplint',K.MOLECULAR,state=complex_state,inferred=True,chemical_state={'source_parent_end':'Original captured strand retains source A-top3prime dideoxy block; whole covalent junction context inferred'})
 g.react('a_ligate','INFERRED — A-top5-PjoinsnewDNA3-OH',S.LIGATION,((current,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),(ligation_other,R.STRUCTURAL),(ligation_buffer,R.CONDITION)),(captured,),geometry=AdapterLigationGeometry.known('splinted',adapter.state,current.state,statement='Source6randomAbottomsplintsnewDNA3-OHtoAtop5-P;Atop3-ddandAbottom3-C3blocked.'))
 beads=g.input('streptavidin','M280streptavidinbeads;sourcevendorguidelines',K.SELECTION)
 bound=g.product('bound','biotin-splint-associatedDNAcapturedonbeads',K.MOLECULAR,state=complex_state,chemical_state=captured.chemical_state)
 flow=g.product('flowthrough','nonretainedcapturematerial',K.MOLECULAR,state=state('unretained material;exactcompositionunassigned'))
 g.react('capture_beads','Capture biotinylated adapter complexes',S.AFFINITY_CAPTURE,((captured,R.TEMPLATE),(beads,R.SELECTION)),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Nonretainedfractionnotsequenced;detailedphysicaldispositionnotreconstructed.'))
 naoh=g.input('naoh','Actual 0.15 M NaOH strand-release reagent',K.MOLECULAR)
 released=g.product('released','INFERRED — releasednonbiotinylatedcapturedDNA',K.MOLECULAR,state=captured_scene(),inferred=True,chemical_state=captured.chemical_state)
 splint_state=Scene();splint_state.strand('splint',[Segment('Abottom',A_BOTTOM)],label='biotinylatedsplintretainedwithbeads',mod5='biotin',mod3='C3');splint_state.note('splint','Biotin-streptavidinassociation;beadattachmentnotacovalentDNAnucleotide.')
 splint=g.product('bead_splint','biotinylatedsplintretainedwithbeads',K.MOLECULAR,state=splint_state)
 g.react('release','Release nonbiotinylated strand; retain biotin splint',S.STRAND_SEPARATION,((bound,R.TEMPLATE),(naoh,R.STRUCTURAL),(g.input('release_conditions','Source 0.15 M NaOH denaturation; actual additional temperature/time unassigned',K.CONDITION),R.CONDITION)),(released,splint));g.mark_terminal(Terminal(splint.id,Disposition.UNRESOLVED,'SourceNaOHreleasesnonbiotinylatedstrand;retainedbiotin-beadfractionnotsequenced,finaldisposalunassigned.'))
 current=clean('release_cleanup',released,'ethanolprecipitationofreleasedssDNA')
 primer=g.input('primer_a','sourceprimerA',K.OLIGO,state=Construct([Segment('primerA',PRIMER_A)]))
 pol,flash_nt,flash_buffer=inventory(g,'phusion','Actual Phusion FLASH High-Fidelity PCR Master Mix for second-strand synthesis; amount unassigned','Nucleotides copresent in the same actual prepared Phusion FLASH stock')
 strand=current.state.strands['captured']
 extension=PrimerExtension(
     Construct(strand.segs,name='Retained A-top-ligated DNA'),
     primer.state,len(PRIMER_A),
     'The published primer A pairs within retained A-top and extends toward genomic DNA.',
     template_mod3=strand.mod3)
 copied=g.product('copied','INFERRED — second-strand duplex',K.MOLECULAR,
                  state=second_strand_scene(current.state,extension),inferred=True,
                  chemical_state={'original_strand_3prime':'A-top dideoxy block',
                                  'new_strand_5prime':'primer A order defines the start'})
 g.react('second_strand','INFERRED — primerAsecondstrandsynthesis,nopre-sequencingPCRseries',S.EXTENSION,((current,R.TEMPLATE),(primer,R.STRUCTURAL),(pol,R.CATALYST),(flash_nt,R.STRUCTURAL),(flash_buffer,R.CONDITION)),(copied,))
 g.annotate(DetailView('second_strand', 'INFERRED — primer A on the retained captured strand',
                       extension.statement, state=extension))
 current=clean('gel',copied,'2% E-Gel EX 200–300bp selection')
 qc_source = 'PMC4374164 Methods, line 155'
 aliquot = g.product('bioanalyzer_qc_selected', 'Analytical size-selected library aliquot',
                     K.QC, state=current.state, chemical_state=current.chemical_state)
 retained = g.product('bioanalyzer_qc_remainder', 'Size-selected library reserved for OneTouch',
                      K.MOLECULAR, state=current.state, chemical_state=current.chemical_state)
 g.react('bioanalyzer_qc', 'Reserve an analytical aliquot before OneTouch emulsion PCR',
         S.SPLIT, ((current, R.TEMPLATE),), (aliquot, retained), source=qc_source)
 current = retained
 analyzer = g.input('library_bioanalyzer', 'Agilent 2100 Bioanalyzer', K.CONDITION, source=qc_source)
 measured = g.product('library_qc_measured', 'Analytical library quality and quantity assessment', K.QC)
 g.react('measure_library', 'Check and quantify the size-selected library aliquot', S.GENERIC,
         ((aliquot, R.TEMPLATE), (analyzer, R.CONDITION)), (measured,),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical material.'))
 g.declare_reviewed_scope((analyzer.id, 'measure_library'), qc_source)
 current=allocation(g,'em_pcr_input',current,'Actual selected source library contribution for OneTouch emPCR')
 f=g.input('ion_bead_primer','OneTouchemPCRbeadprimer;exactpolymerunassigned',K.OLIGO,state=molecule('beadprimer',(role('exactIonbeadprimerunassigned'),)));r=g.input('ion_other_primer','OneTouchemPCRsecondprimer;exactpolymerunassigned',K.OLIGO,state=molecule('emPCRprimer',(role('exactsecondprimerunassigned'),)));mix,ion_nt,ion_buffer=inventory(g,'ion_mix','Actual OneTouch emPCR aggregate supplies; original stock packaging unassigned','Actual emPCR nucleotide class; whole formulation/doses unassembled')
 retained_copy = current.state.strands['copy']
 copied_interval = Construct(retained_copy.segs, name='INFERRED — retained primer-A daughter interval')
 library=g.product('ion_library','Representative OneTouch-amplified DNA interval',
                   K.LIBRARY,state=copied_interval,inferred=True,
                   chemical_state={'scope': 'Retained primer-A copy interval from the source input. '
                                             'OneTouch-added ends and bead configuration are unassigned.'})
 g.react('emulsion_pcr','Ion Torrent OneTouch emulsion PCR after library QC',S.PCR,((current,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(mix,R.CATALYST),(ion_nt,R.STRUCTURAL),(ion_buffer,R.CONDITION)),(library,),geometry=PCRGeometry.unavailable(
     current.state, reason='The size-selected duplex contains the captured strand and its primer-A-initiated complement. '
     'Primer A defines the 5′ end of the new strand during the earlier single copy. '
     'The gel-selected duplex goes to the OneTouch capture/amplification stage after analytical QC. '
     'The earlier primer-A copy therefore contributes a physical end to the incoming '
     'duplex. The separate bead-facing primer position and OneTouch primer orders remain open.'))
 g.sequence(library,SequencingPlan(library=copied_interval,limitation=SEQUENCING_UNAVAILABLE,acquired_roles=('Read 1',)))
 g.declare_reviewed_scope(('dna','sonicate_reagent','sonicate_dna','sonicate','precipitate_sheared_dna_condition','precipitate_sheared_dna',
                          'fragment_cleanup_condition','fragment_cleanup_retained','fragment_cleanup_waste','fragment_cleanup','endprep_reagent','endprep_dna','endprep','endprep_cleanup_condition','endprep_cleanup_retained','endprep_cleanup_waste','endprep_cleanup','trp1_top','trp1_bottom','trp1','anneal_trp1','ligation_mix','trp1_ligated','trp1_ligate','block_reagent','block_dna','block','block_cleanup_condition','block_cleanup_retained','block_cleanup_waste','block_cleanup','nick_reagent','nick_dna','nick','nick_cleanup_condition','nick_cleanup_retained','nick_cleanup_waste','nick_cleanup','sap_reagent','sap_dna','sap','sap_cleanup_condition','sap_cleanup_retained','sap_cleanup_waste','sap_cleanup','denature_reagent','denature_dna','denature','a_adapter','captured','a_ligate','streptavidin','bound','flowthrough','capture_beads','naoh','released','bead_splint','release','release_cleanup_condition','release_cleanup_retained','release_cleanup_waste','release_cleanup','primer_a','phusion','copied','second_strand','gel_condition','gel_retained','gel_waste','gel','ion_bead_primer','ion_other_primer','ion_mix','ion_library','emulsion_pcr'),g.authority)
 g.declare_reviewed_scope(('release_conditions','endprep_reagent_components', 'block_reagent_components', 'ligation_mix_components', 'phusion_components', 'ion_mix_components', 'nanodrop_qc', 'endprep_input', 'bioanalyzer_qc', 'em_pcr_input'),'Same accepted PMC4374164 Methods149–159: actual NanoDrop/up-to5ug contribution, TdT/ddATP, Quick Ligation supplies, Phusion FLASH prepared master mix, Bioanalyzer and OneTouch emPCR supply classes. Bookkeeping views do not invent stock packaging or extra doses.')
 g.declare_reviewed_scope(('nick_conditions','nick_inactivation_reagent','nick_inactivation_dna',
                           'nick_inactivation'),RNASE_H2_SOURCE)
 return g.require_publishable()
def render_page():
 from page import head,info
 from protocol_views import assemble_page
 from chemdraw import (panel, protocol_graph_panels, strand_row,
                       workflow_from_protocol_graph, workflow_panel)
 g=protocol_graph().require_publishable()
 plan=g.sequencing['ion_library']
 return assemble_page(g,(head(TITLE),'<main class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
 info(SOURCE), f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
 '<h2 id="sequencing-readout">Read layout</h2>',
 '<p><strong>Read 1</strong> maps the copy of the captured upstream strand. '
 'The reference position one base upstream of the mapped 5′ end on the opposite '
 'strand identifies the candidate embedded ribonucleotide. Exact Ion run primers '
 'and read lengths remain unassigned.</p>',
 panel([strand_row(plan.library)], caption=FINAL_CAPTION),
 info(plan.limitation),
 '<h2>From an RNase H2 nick to the Ion library</h2>',
 '<p>The trP1-bearing DNA starts with its old 3′ ends blocked. RNase H2 makes a new '
 '3′ hydroxyl on the upstream strand. The ribonucleotide stays on the downstream product. '
 'The upstream strand is captured and copied. The six random splint bases support '
 'annealing and have no assigned identifier role.</p>',
 workflow_panel(workflow_from_protocol_graph(
     g, 'ion_library', stop_steps=frozenset({'block_cleanup'}),
     omit_unchanged=frozenset({'nick_cleanup', 'sap_cleanup', 'release_cleanup',
                               'bioanalyzer_qc', 'em_pcr_input'})),
     caption='From blocked input DNA to the selected and templated Ion library'),
 '<details><summary>Full end blocking, library preparation and material outcomes</summary>',
 protocol_graph_panels(g, collapse_precursors=True), '</details>',
 '<details><summary>Read settings and reference offset</summary>',
 sp.read_spec_table(READ_SPECS, SEQUENCING_ENDING), '</details>',
 '<details><summary>Primer A contact on the retained captured strand</summary>',
 AnnotationSlot.AFTER_WORKFLOW, '</details>',
 '<details><summary>Printed trP1 and A adapter geometry</summary>',
 panel(trp1_scene().rows(),caption='Source printed trP1 pair: terminal T and unpaired blocked bottom C retained'),
 panel(a_scene().rows(),caption='Source A adapter and noncovalent biotinylated random splint; occupied genomic binding remains inferred'),
 '</details><details><summary>Detailed source scope</summary><p>The original trP1 bottom strand contains a blocked terminal base outside its maximal exact duplex. This page keeps that printed base and its separate unpaired position. Modifications on the original adapter/template are not copied onto newly synthesized DNA. The <a href="'+RNASE_H2_PREPARATION+'">cited RNase H2 preparation</a> identifies a purified human heterotrimer. The emRiboSeq manuscript supplies its library digestion and heat inactivation. The full methods of the 2015 Nature article remain under review. The later <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4876909/">Ding et al. protocol</a> describes a separate aliquot for verification PCR and a Bioanalyzer check before OneTouch (steps 79–84). Those later QC details remain a reference because the accepted study manuscript directly identifies Bioanalyzer QC without assigning that verification PCR to the selected preparation.</p>',
 '</details></main>'))
def selftest():
 import re
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();source=Source(sources_root()/HERE.parent.name/'nature14183_PMC4374164.xml.txt','originalIonOligonucleotidesandadapterdesign')
 if have(c,source,label='originalIonoligos'):
  t=re.sub(r'\s+','',source.path.read_text())
  for n,x in [('trP1top',TRP1_CORE+'-phosphorothioate-T'),('trP1bottom',TRP1_BOTTOM+'-dideoxy'),('Atop',A_TOP+'-dideoxy'),('Abottom',A_BOTTOM+'-C3'),('primerA',PRIMER_A)]:c('source '+n,x in t,True)
 g=protocol_graph();render_page()
 c('ddATP is a molecular contributor, not hidden in TdT',g.materials['block_reagent_nts'].kind,K.MOLECULAR)
 c('Phusion NT comes from actual master-mix stock',g.steps['phusion_components'].inputs[0].material,'phusion')
 c('Second strand uses same-stock nucleotides',any(i.material=='phusion_nts'for i in g.steps['second_strand'].inputs),True)
 c('Original captured3prime block retained through cleanup',g.materials['release_cleanup_retained'].chemical_state,g.materials['captured'].chemical_state)
 copied_strands=g.materials['em_pcr_input_selected'].state.strands
 c('Only the original strand retains its 3′ block through the OneTouch allocation',
   (copied_strands['captured'].mod3,copied_strands['copy'].mod3),('dideoxy',''))
 c('Bioanalyzer allocation excluded from production',g.terminals['library_qc_measured'].disposition,Disposition.QC)
 c('PlatformPCR gets actual selected library portion',g.steps['emulsion_pcr'].inputs[0].material,'em_pcr_input_selected')
 c('OneTouch NT class is explicit',any(i.material=='ion_mix_nts'for i in g.steps['emulsion_pcr'].inputs),True)
 c('Publication gate',g.publication_problems(),[])
 c.report()
