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
TITLE='lentiCRISPR v1 screening'
NOTES='01_lenticrispr-v1.html'
SOURCE='Shalem et al., <a href="https://doi.org/10.1126/science.1247005">Science2014, published manuscriptPMC4089965 Results53–69</a> and its SupplementaryInformation “GenomicDNA sequencing” (printedF1/R1/F2/R2, cycle counts and instrument); depositedAddgene49535 map for invariantcassette components and cPPT/CTS ordering.'
SUMMARY='The graph follows the original v1 pooled-screen lineage. Native vector DNA, particle-associated RNA and integrated genomic DNA are distinct molecular states; the harvested genomic DNA is read out by the published nested two-step PCR.'
CAVEAT='Representative inserted20ntguide/extraG geometry is INFERRED from the depositedempty-vector components; guide identity, exactclonedjunctions and integration sites remain unassigned. The two interior vector spans of the amplicon are drawn as measured placeholders, their lengths taken from the deposited49535 map between the printed primer footprints. The source prints neither the1–9bp stagger members nor the8bp barcode members, so both are placeholders and the drawn stagger length is representative. The later Joung one-PCR library is a separate protocol and is not substituted for this experiment; the July2014 GeCKO workbook describes plasmid readout and is a separately scoped comparator.'
SEQUENCING_ENDING='Source genomicDNA readout: a first PCR enriches the integrated guide cassette and a second PCR attaches the Illumina arms and the sample barcode, then gel-extracted, quantified and mixed amplicons are sequenced on aHiSeq2500. The8bp barcode is inline and is read inside Read1 ahead of the guide, not as a separate index read: the source demultiplexes withFASTX-Toolkit and trims to the guide before Bowtie alignment. The source prints no run length and does not state whether Read2 was acquired. A separate later compatible readout has its own <a href="../joung-one-pcr-crispr-screen-readout__10.1038+nprot.2017.016/joung-one-pcr-crispr-screen-readout.html">Joung one-PCR page</a>.'
GUIDE=feature('guide','guide_barcode','unknown')
BARCODE=feature('sample_barcode','sample_index','unknown',note='source 8bp barcode for multiplexing biological samples; members not printed, read inside Read1')
# Only these invariant hU6/scaffold components are reused; deposited original
# confirms both. The map's filler is not an experimentally cloned guide member.
U6=cr.U6_UPSTREAM+cr.U6_3PRIME
SCAFFOLD=cr.SCAFFOLD_V1
# Supplementary Information, "Genomic DNA sequencing", printed verbatim.
F1='AATGGACTATCATATGCTTACCGTAACTTGAAAGTATTTCG'
R1='CTTTAGTTTGTATGTCTGTTGCTATTATGTCTACTATTCTTTCC'
# The printed F2/R2 5' tails are the canonical Illumina arms; assert rather than retype.
F2_TAIL=il.TRUSEQ_P5_FULL
R2_TAIL=il.P7+il.TRUSEQ_READ2
# F2's 3' site is the hU6 3' end through the Pol III +1 G; R2's is inside cPPT/CTS.
HU6_SITE=U6[-23:]+cr.U6_PLUS1
CPPT_SITE='TCTACTATTCTTTCCCCTGCACTGT'
# R1 and R2 share this nested 3' contact; R2 reaches 10 bases further into cPPT/CTS.
_R1_OVERLAP=15
# Deposited 49535 spans between the printed footprints: F1 end -> hU6, scaffold -> cPPT site.
F1_TO_U6_BP=7
SCAFFOLD_TO_CPPT_BP=76
# The source prints "(1-9bp variable length sequence)"; this draws a mid-range member.
STAGGER_NT=5
if R1[-_R1_OVERLAP:]!=CPPT_SITE[:_R1_OVERLAP]:raise ValueError('source nested reverse decomposition')
if revcomp(CPPT_SITE)[-_R1_OVERLAP:]!=revcomp(R1)[:_R1_OVERLAP]:raise ValueError('source nested reverse footprint')
SEQ_PRIMERS=(sp.TRUSEQ['R1'],sp.TRUSEQ['R2'])

def first_amplicon():
 """Printed F1/R1 footprints with the deposited interior spans as placeholders."""
 return Construct([Segment('F1 footprint',F1),
  Segment('vector span to hU6','N'*F1_TO_U6_BP,placeholder=True,inferred=True),
  Segment('hU6 component',U6),Segment('PolIII +1 G','G'),
  Segment('representative20ntguide','N'*20,placeholder=True,inferred=True,feature=GUIDE),
  Segment('scaffold component',SCAFFOLD),
  Segment('vector span to cPPT/CTS','N'*SCAFFOLD_TO_CPPT_BP,placeholder=True,inferred=True),
  Segment('cPPT/CTS readout site',revcomp(CPPT_SITE)),
  Segment('R1 footprint tail',revcomp(R1)[_R1_OVERLAP:])],name='source first-PCR guide amplicon')

def final_library():
 """Second-PCR daughter: printed arms at both ends, inline barcode read in Read1."""
 return Construct([Segment('P5',il.P5),Segment('Read1 arm',F2_TAIL[len(il.P5):]),
  Segment('source stagger','N'*STAGGER_NT,placeholder=True,inferred=True),
  Segment('8bp barcode','N'*8,placeholder=True,feature=BARCODE),
  Segment('hU6 site through +1 G',HU6_SITE),
  Segment('representative20ntguide','N'*20,placeholder=True,inferred=True,feature=GUIDE),
  Segment('scaffold component',SCAFFOLD),
  Segment('vector span to cPPT/CTS','N'*SCAFFOLD_TO_CPPT_BP,placeholder=True,inferred=True),
  Segment('cPPT/CTS readout site',revcomp(CPPT_SITE)),
  Segment('Read2 arm rc',revcomp(il.TRUSEQ_READ2)),Segment('P7 rc',il.P7_RC)],
  name='source second-PCR screen library')
FINAL_LIBRARY=final_library()
F2_PRIMER=PCRPrimer('F2',F2_TAIL+'N'*STAGGER_NT+'N'*8+HU6_SITE,anneal_nt=len(HU6_SITE))
R2_PRIMER=PCRPrimer('R2',R2_TAIL+CPPT_SITE,anneal_nt=len(CPPT_SITE))

def guide_inventory(sc):
 sc.strand('guide_inventory',[role('source guide-identity inventory; native width/strand placement unassigned',molecular_feature=GUIDE)],label='unplaced identifier inventory; not another physical polymer')

def dna_state(stage):
 sc=Scene()
 if stage=='empty':
  sc.strand('vector',[role('native circular empty vector context'),Segment('hU6 component',U6),role('deposited cloning filler; native cut/end chemistry unassigned'),Segment('scaffold component',SCAFFOLD),role('cPPT/CTS downstream of sourcecassette; remainingvectorcontext')],label='partial empty-vector molecular view; no inserted guide yet')
 elif stage in ('plasmid','genome','screen'):
  prefix=[role('native genomic leftflank; integration sites/copy number unassigned')] if stage!='plasmid' else [role('native circular vector leftcontext')]
  suffix=[role('native genomic rightflank')] if stage!='plasmid' else [role('cPPT/CTS downstreamofcassette; native circular rightcontext')]
  parts=prefix+[Segment('hU6 component',U6),Segment('representative extraG','G',inferred=True),Segment('representative20ntguide','N'*20,placeholder=True,inferred=True,feature=GUIDE),Segment('scaffold component',SCAFFOLD)]+suffix
  sc.strand('DNA',parts,label='INFERRED representative inserted-guide locus; integration/circular context not completed')
  sc.strand('other',[role('possible independent unreacted/original DNA, assemblyinsert/filler, oligos, RNA andcellular polymers; class recovery unassigned')])
 else:
  sc.strand('DNA',[role(stage+' native DNA population; full sequence and molecular ends unassigned')]);sc.strand('other',[role('possible independent co-carried DNA/RNA/oligos; class recovery unassigned')])
 if stage not in ('empty','plasmid','genome','screen'):guide_inventory(sc)
 return sc

def bounded(g,x,why):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,why))

def oligos():
 yield 'F1:5′-'+F1+'-3′; first-PCR forward, binds upstream of hU6'
 yield 'R1:5′-'+R1+'-3′; first-PCR reverse, binds within cPPT/CTS'
 yield 'F2:5′-'+F2_TAIL+'(1-9bp variable length sequence)(8bp barcode)'+HU6_SITE.lower()+'-3′; second-PCR forward'
 yield 'R2:5′-'+R2_TAIL+CPPT_SITE.lower()+'-3′; second-PCR reverse'

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 vector=g.input('vector','empty lentiCRISPRv1 vector; deposited49535 molecular components',M.MOLECULAR,state=dna_state('empty'),primary=True)
 poolstate=Scene();poolstate.strand('oligos',[role('independent synthesized guide-pool members; source full-length74nt class with an added5′G for U6 transcription',length_bp=74)])
 guide_inventory(poolstate)
 pool=g.input('guide_pool','source GeCKO synthesized guide library',M.OLIGO,state=poolstate,primary=True)
 clone_condition=g.input('pool_construction','source pooled cloning: ArrayF/ArrayR amplification to a140bp insert, BsmBI-digested and alkaline-phosphatase-treated vector, 20µl Gibson with10ng insert and25ng vector, 36 parallel Lucigen transformations at166× coverage, then EndotoxinFreePlasmidMaxiprep',M.CONDITION)
 cloned=g.product('cloned','INFERRED representative guide-bearing native plasmid population',M.MOLECULAR,state=dna_state('plasmid'),inferred=True)
 g.react('construct_pool','INFERRED — original pooled-vector construction boundary',K.MAGIC,((vector,I.TEMPLATE),(pool,I.STRUCTURAL),(clone_condition,I.CONDITION)),(cloned,),reason='The SupplementaryInformation prints the pooled array-synthesis and Gibson cloning route, recorded on this step. This graph keeps it as one bounded construction boundary rather than reconstructing an individual synthesized74nt member and its exact Gibson junctions; the sibling v2 page models the same published route step by step. An individual-guide duplex-ligation recipe is not substituted.')
 packaging=g.input('packaging','source lentiviral delivery preparation; detailed chemistry unreviewed',M.CONDITION)
 particle_state=Scene();particle_state.strand('RNA',[role('particle-associated vectorRNA; exact genome ends and copy/assembly chemistry unassigned')]);particle_state.strand('other',[role('independent particle proteins/lipids and possible carried polymers; not a DNA/RNA concatemer')])
 guide_inventory(particle_state)
 particles=g.product('particles','native source delivery particles withRNA genome',M.MOLECULAR,state=particle_state)
 plasmid_rest=g.product('plasmid_remainder','original plasmidDNA/unincorporated classes',M.MOLECULAR,state=cloned.state)
 g.react('package','Source delivery-particle preparation boundary',K.MAGIC,((cloned,I.TEMPLATE),(packaging,I.CONDITION)),(particles,plasmid_rest),reason='Original intracellular transcription/packaging chemistry is unreviewed. ParticleRNA is not relabelled unchanged plasmidDNA; detailed strand transformations remain unresolved.');bounded(g,plasmid_rest,'Delivery-particle production doesnot chemically erase original plasmidDNA; subsequent physical recovery unassigned.')
 cellstate=Scene();cellstate.strand('genomes',[role('native A375 cellular genomes before guide delivery')]);cellstate.strand('other',[role('independent cellular RNA/proteins/other polymers')])
 cells=g.input('cells','source A375 screen-cell population',M.BIOLOGICAL,state=cellstate,primary=True)
 delivery=g.input('delivery','source low-copy delivery; exact intracellular RT/integration chemistry unreviewed',M.CONDITION)
 integrated=g.product('integrated','INFERRED representative guide-bearing cellular genomes',M.MOLECULAR,state=dna_state('genome'),inferred=True)
 unintegrated=g.product('unintegrated','nonintegrated particle/cellular molecular classes',M.MOLECULAR,state=particle_state)
 g.react('deliver','INFERRED — source transduction/integrated-guide lineage',K.MAGIC,((cells,I.TEMPLATE),(particles,I.STRUCTURAL),(delivery,I.CONDITION)),(integrated,unintegrated),reason='Main article establishes delivery and genome-integrated guide lineage; molecular RT/integration mechanism, sites and multiplicity distribution remain outside inspected Methods. No guarantee of one inserted cassette per cell.');bounded(g,unintegrated,'Unintegrated particleRNA/cDNA and untransduced cells are not equated with physical disposal; subsequent recovery unknown.')
 screen=g.input('screen_condition','published A375 screen selection/timepoint; biological cohort andguideabundance change',M.SELECTION)
 selected=g.product('selected','INFERRED guide-bearing screen cohort; abundance distribution unassigned',M.MOLECULAR,state=dna_state('screen'),inferred=True)
 nonharvested=g.product('nonharvested','other sourcecohort molecular classes',M.MOLECULAR,state=integrated.state)
 g.react('screen','INFERRED — propagate source screen cohort to harvest',K.SELECTION,((integrated,I.TEMPLATE),(screen,I.SELECTION)),(selected,nonharvested),changes_molecule=False);bounded(g,nonharvested,'Nonharvested biologicalcohort/classes; physicaldisposalnotassigned.')
 extract=g.input('extraction','source Blood&CellCultureMidi kit(Qiagen) extraction',M.CONDITION)
 gdna=g.product('genomic_dna','native screen genomicDNA andpossible co-extractedclasses',M.MOLECULAR,state=dna_state('genome'),inferred=True)
 g.react('extract','Extract native screen genomicDNA',K.EXTRACTION,((selected,I.TEMPLATE),(extract,I.CONDITION)),(gdna,))
 f1=g.input('f1','first-PCR forwardF1; binds upstream ofhU6',M.OLIGO,state=Construct([Segment('F1',F1)]))
 r1=g.input('r1','first-PCR reverseR1; binds withincPPT/CTS',M.OLIGO,state=Construct([Segment('R1',R1)]))
 pol1=g.input('herculase','HerculaseII FusionDNAPolymerase(Agilent); source18cycles',M.CATALYST)
 amp1=g.product('first_amplicon','source combined first-PCR guide amplicon',M.MOLECULAR,state=Scene.duplex(list(first_amplicon()),label='source first-PCR amplicon; printedF1/R1 footprints bracket the guide cassette'))
 gdna_rest=g.product('gdna_originals','native screen genomicDNA andother co-extractedclasses',M.MOLECULAR,state=gdna.state)
 g.react('pcr1','Source first PCR enriches the integrated guide cassette; 130µg gDNA per sample for300× coverage, 13 separate100µl reactions with10µg each, amplicons then combined',K.PCR,((gdna,I.TEMPLATE),(f1,I.STRUCTURAL),(r1,I.STRUCTURAL),(pol1,I.CATALYST)),(amp1,gdna_rest),geometry=PCRGeometry.unavailable(gdna.state,reason='Actual native screen genomicDNA is the input; a completed amplicon is not its own template. Both printed primers match the deposited49535 cassette, but the genomic flanks, integration coordinates and per-cell copy number stay unassigned.'));bounded(g,gdna_rest,'PCR leaves the original genomicDNA andother co-extracted classes chemically present; subsequent physical recovery unassigned.')
 alloc=g.input('second_pcr_allocation','source 5µl of the combined first-PCR product into a100µl second reaction',M.CONDITION)
 amp1_rest=g.product('first_amplicon_remainder','unsampled first-PCR product',M.MOLECULAR,state=amp1.state)
 amp1_in=g.product('second_pcr_input','first-PCR product allocated to the second reaction',M.MOLECULAR,state=amp1.state)
 g.react('split_second_pcr','Allocate the source second-PCR template',K.SAMPLING,((amp1,I.TEMPLATE),(alloc,I.CONDITION)),(amp1_in,amp1_rest),changes_molecule=False);bounded(g,amp1_rest,'Source unsampled first-PCR remainder is not prescribed discard.')
 f2=g.input('f2','second-PCR forwardF2; adds P5, the Read1 arm, the variable-length stagger and the8bp sample barcode',M.OLIGO,state=Construct([Segment('P5',il.P5),Segment('Read1 arm',F2_TAIL[len(il.P5):]),Segment('source stagger','N'*STAGGER_NT,placeholder=True,inferred=True),Segment('8bp barcode','N'*8,placeholder=True,feature=BARCODE),Segment('hU6 site through +1 G',HU6_SITE)]))
 r2=g.input('r2','second-PCR reverseR2; adds P7 and the Read2 arm',M.OLIGO,state=Construct([Segment('P7',il.P7),Segment('Read2 arm',il.TRUSEQ_READ2),Segment('cPPT/CTS site',CPPT_SITE)]))
 pol2=g.input('second_pcr_condition','source second PCR in100µl; 24cycles',M.CATALYST)
 daughter=Scene.duplex(list(FINAL_LIBRARY),label='source second-PCR daughter; Illumina arms at both ends')
 daughter.strand('possible_first_round',[role('possible co-carried first-PCR originals and primers; recovery before gel extraction unassigned')])
 lib_pre=g.product('second_amplicon','source second-PCR daughters and possible originals',M.MOLECULAR,state=daughter)
 g.react('pcr2','Source second PCR attaches the Illumina arms and the sample barcode; 24cycles',K.PCR,((amp1_in,I.TEMPLATE),(f2,I.STRUCTURAL),(r2,I.STRUCTURAL),(pol2,I.CATALYST)),(lib_pre,),geometry=PCRGeometry.exact(first_amplicon(),F2_PRIMER,R2_PRIMER,statement='Both printed second-PCR sites are nested inside the printed first-PCR amplicon: F2 binds the hU6 3′ end through the PolIII +1 G, and R2 binds10 bases further into cPPT/CTS than R1 reaches. The two interior vector spans are measured placeholders from the deposited49535 map.'))
 gel=g.input('gel_selection','source gel extraction, quantification and mixing before loading',M.SELECTION)
 lib=g.product('library','source screen sequencing library',M.LIBRARY,state=Scene.duplex(list(FINAL_LIBRARY),label='source screen library; P5 and P7 ends from the printed second-PCR primers'))
 gel_waste=g.product('gel_waste','physically unretained gel fraction',M.WASTE)
 g.react('gel_extract','Gel-extract, quantify and mix the source amplicons',K.CLEANUP,((lib_pre,I.TEMPLATE),(gel,I.SELECTION)),(lib,gel_waste),changes_molecule=False);g.discard(gel_waste,'Physically unretained source gel fraction; no complete class-specific depletion asserted.')
 g.sequence(lib,SequencingPlan(library=FINAL_LIBRARY,primers=SEQ_PRIMERS,acquired_roles=('Read 1',),unassigned_roles=('Read 2',),limitation='Source HiSeq2500 with no printed run length: Read1 must reach the1–9bp stagger, the8bp barcode and the24nt hU6 site before the guide, and the source does not state whether Read2 was acquired. Stagger and barcode members are not printed, so the drawn stagger length is representative and the guide start cycle varies by member. CompatibleJoung2017 and the July2014 plasmid workbook are separately scoped, not this terminal.'))
 g.declare_reviewed_scope(('vector','guide_pool','pool_construction','construct_pool','packaging','package','cells','delivery','deliver','screen_condition','screen','extraction','extract','f1','r1','herculase','pcr1','second_pcr_allocation','split_second_pcr','f2','r2','second_pcr_condition','pcr2','gel_selection','gel_extract','library'),SOURCE)
 return g.require_publishable()

EXTRA_MOLECULAR_STATES=(('Deposited empty-vector molecular components',Construct(list(dna_state('empty').strands['vector'].segs),name='deposited emptyvector context'),'Source-deposited empty-vector view; hU6/scaffold components and cPPT ordering are source-qualified. Unknown context/filler spans have no assigned length; this is not a cloned-guide member.'),)
