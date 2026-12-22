"""Published OTTR universal-adapter branch; native ordered relay and ss precursor."""
from chemdraw import Construct,Scene,Segment,feature,revcomp
import illumina as il
from protocol_model import molecule,role
from pcr import PCRGeometry,PCRStrandContact,StrandPCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
import seqprimers as sp
TITLE='OTTR-seq — Ordered Two-Template Relay'
NOTES='01_ottr_seq.html'
SOURCE='Upton et al., PNAS(2021), <a href="https://doi.org/10.1073/pnas.2107900118">doi:10.1073/pnas.2107900118</a>; published PMC8594491 Fig3/Methods186,194.'
SUMMARY='BoMoC adds one nonextendable ddR to RNA, then orders two template jumps: a +1Y DNA primer copies RNA, and its added dG recruits the terminating3′C adapter template.'
AT_REFERENCE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC11789487/#T5'
AT_DNA_ARM = il.TRUSEQ_READ1.removesuffix('GATCT')
# Published Fig. 3B: the DNA primer is the complement of Illumina R2 and the indexing PCR
# uses P5-i5 and P7-i7 primers.  The exact orders are in SI Appendix Table S1, which could
# not be retrieved.  INFERRED standard Illumina TruSeq parts (lib/illumina) fill the gap.
R2_PRIMER = il.TRUSEQ_READ2
PCR_ANNEAL = 20
def index_primer(name, outer, index_name, read_arm, ident):
 return Construct([Segment(f'{name} outer flow-cell end', outer, inferred=True),
                   Segment(index_name, 'N'*8, placeholder=True, inferred=True,
                           feature=feature(ident,'sample_index','unknown')),
                   Segment(f'{name} TruSeq read-site overlap', read_arm, inferred=True)], name=name)
P7_I7 = index_primer('P7-i7 indexing primer', il.P7, 'i7 sample index', R2_PRIMER[:PCR_ANNEAL], 'ottr_i7')
P5_I5 = index_primer('P5-i5 indexing primer', il.P5, 'i5 sample index', AT_DNA_ARM[:PCR_ANNEAL], 'ottr_i5')
CAVEAT=(f'Selected universal-adapter/Q5 branch. INFERRED — the terminating template DNA arm comes from the '
        f'<a href="{AT_REFERENCE}">original-attributed oligo in Ferguson et al., Table 5</a>. '
        'INFERRED — the R2 DNA primer and P5-i5/P7-i7 indexing primers are drawn as standard Illumina TruSeq parts; '
        'the study prints its orders only in SI Appendix Table S1, which could not be retrieved (HTTP 403). '
        'Blocking chemistries also await that table. '
        'Both relay phases occur within one reverse-transcription incubation.')
SEQ_PRIMERS=()
READ_LENGTHS=None
SEQUENCING_INTRO='The study used a MiniSeq 75-cycle high-output kit. The read and index cycle allocations remain unassigned.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE='Native sequencing-primer sites and acquired read/index mask have not been reconstructed.'
READ_SPECS=(sp.read_spec('Sequencing output', 'unassigned',
                         'RNA-derived cDNA in the indexed library', 'undetermined'),)

def copy_parts(*,relay=False):
 p=[Segment('INFERRED R2 DNA primer (TruSeq Read 2 site)',R2_PRIMER,inferred=True),Segment('primer terminalY','Y',placeholder=True,length_bp=1,note='source +1T/+1C mixture; not identifier'),role('input-RNA-derived cDNA excluding matched added ddR')]
 if relay:
  p += [Segment('single non-templated dG relay base','G'),
        role('copied terminating-template region adjacent to the relay base'),
        Segment('copied terminating-template DNA arm',revcomp(AT_DNA_ARM),inferred=True)]
 return p

def copy_scene(*,relay=False):
 sc=Scene();sc.strand('cDNA',copy_parts(relay=relay),label='actual ssDNA relay product' if relay else 'first-jump ssDNA intermediate',mod3='OH');return sc

def capped_rna():
 sc=Scene()
 for b in ('A','G'):
  sc.strand('dd'+b,[role('input RNA'),Segment('single dd'+b,b)],label='dd'+b+'-capped RNA population',mod3='dideoxy; no3′OH')
 return sc

def starter_scene():
 sc=Scene();sc.strand('DNA',[Segment('INFERRED R2 DNA primer (TruSeq Read 2 site)',R2_PRIMER,inferred=True),Segment('DNA +1Y','Y',placeholder=True,length_bp=1)],label='source DNA primer',mod3='OH')
 sc.strand('RNA',[role('RNA partner of starter duplex; sequence only in unretrieved SI Table S1')],label='independent primer-duplex RNA strand',mod3='blocked; identity only in unretrieved SI Table S1')
 sc.note('DNA','Source describes RNA/DNA duplex with1nt DNA3′Y overhang. Exact paired core and blocking chemistry await published TableS1; no fictitious pairing columns are assigned.')
 return sc

FINAL_LIBRARY=Construct([Segment('primer-side P7 end',il.P7,inferred=True),Segment('i7 sample index','N'*8,placeholder=True,inferred=True,feature=feature('ottr_i7','sample_index','unknown')),*copy_parts(relay=True),Segment('i5 complement','N'*8,placeholder=True,inferred=True,feature=feature('ottr_i5','sample_index','unknown')),Segment('AT-side P5 reverse complement',il.P5_RC,inferred=True)],name='OTTR universal-adapter source-limited PCR endpoint')
FINAL_CAPTION='Primer-oriented endpoint; actual PCR input is ss relay cDNA, not this expected amplified product.'
def oligos():return ()

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 rna=g.input('rna','10ng source small RNA; miRXplore, cellular orEV pools',MaterialKind.BIOLOGICAL,state=molecule('native RNA',(role('input RNA'),)),primary=True)
 bomoc=g.input('tailing_bomoc','BoMoC0.7µM,2mMMnCl2,ddATP250µM ±ddGTP;30°C1.5–2h',MaterialKind.CATALYST)
 capped=g.product('capped_rna','single-ddR capped RNA populations',MaterialKind.MOLECULAR,state=capped_rna())
 g.react('cap_end','Add one blocking ddA/ddG to each input3′end',StepKind.TAILING,((rna,InputRole.TEMPLATE),(bomoc,InputRole.CATALYST)),(capped,))
 phosph=g.input('sap','65°C5min then MgCl2/SAP0.5U;37°C15min,EGTA,65°C5min',MaterialKind.CATALYST)
 toggled=g.product('ddntp_depleted','capped RNA after free-ddNTP dephosphorylation',MaterialKind.MOLECULAR,state=capped.state)
 free=g.product('dephosphorylated_ddntp','dephosphorylated free ddNTP products',MaterialKind.MOLECULAR)
 g.react('deplete_ddntp','Inactivate free ddNTPs and toggle Mn/Mg conditions',StepKind.DEPHOSPHORYLATION,((capped,InputRole.TEMPLATE),(phosph,InputRole.CATALYST)),(toggled,free));g.mark_terminal(Terminal(free.id,Disposition.UNRESOLVED,'Chemical conversion does not physically remove nucleotide products.'))
 starter=g.input('starter','90nM RNA/DNA primer duplex,+1T/+1C',MaterialKind.OLIGO,state=starter_scene())
 rt=g.input('relay_bomoc','BoMoC0.5µM;200µMdGTP,40µMdTTP/dCTP,2µMdATP,150µMDAP;Mg/PEG conditions',MaterialKind.CATALYST)
 first=g.product('first_copy','first-jump cDNA intermediate',MaterialKind.MOLECULAR,state=copy_scene())
 residual=Scene();residual.strand('inputRNA',[role('ddR-capped input RNA templates')],label='original RNA remains',mod3='ddR');residual.strand('starterRNA',[role('blocked RNA starter partner')],label='independent starterRNA',mod3='blocked')
 rnas=g.product('rt_rnas','RNA templates/primer partner after copying',MaterialKind.MOLECULAR,state=residual)
 g.react('first_jump','RT phase1: +1Y engages ddR and copies inputRNA end to end',StepKind.TEMPLATE_SWITCHING,((toggled,InputRole.TEMPLATE),(starter,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(first,rnas))
 ats=Scene()
 ats.strand('AT',[Segment('terminating-template DNA arm',AT_DNA_ARM,inferred=True),
                  role('terminating-template tract adjacent to terminal C'),
                  Segment('AT terminal C','C',note='Source terminal base; exact original 3′ chemistry unresolved')],
            label='terminating adapter template',mod5='jump-blocking group; identity only in unretrieved SI Table S1')
 at=g.input('terminating_at','180nM terminating3′C adapter template',MaterialKind.OLIGO,state=ats)
 dual=g.product('dual_adapter_cdna','ssDNA after ordered second template jump',MaterialKind.MOLECULAR,state=copy_scene(relay=True))
 at_residual=g.product('at_residual','adapter templates after copying',MaterialKind.MOLECULAR,state=ats)
 g.react('second_jump','INFERRED DNA arm — second relay copies the terminating template',StepKind.TEMPLATE_SWITCHING,((first,InputRole.TEMPLATE),(at,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(dual,at_residual))
 rnase=g.input('rnase','Methods186/194 processed-as-above RNaseA0.5µg/µL and thermostableRNaseH0.5U',MaterialKind.CATALYST)
 digested=g.product('digested_cdna','ss relay cDNA target after RNA digestion',MaterialKind.MOLECULAR,state=dual.state)
 debris=g.product('rna_debris','RNA hydrolysis products',MaterialKind.MOLECULAR)
 g.react('digest_rna','Digest input/starterRNA; retain the cDNA target',StepKind.DIGESTION,((dual,InputRole.TEMPLATE),(rnas,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),(digested,debris))
 extraction=g.input('rt_recovery','PCI extraction/ethanol precipitation;resuspend10µL',MaterialKind.SELECTION)
 clean=g.product('purified_cdna','recovered ssDNA relay targets',MaterialKind.MOLECULAR,state=dual.state)
 waste=g.product('rt_recovery_waste','physically separated extraction/precipitation fractions',MaterialKind.WASTE)
 g.react('recover_cdna','Recover relay cDNA from the post-digestion composition before universal-adapter PCR',StepKind.CLEANUP,((digested,InputRole.TEMPLATE),(debris,InputRole.TEMPLATE),
      (at_residual,InputRole.TEMPLATE),(extraction,InputRole.SELECTION)),(clean,waste));g.discard(waste,'Source PCI phase separation and precipitation-supernatant removal; detailed partition unassigned.')
 aliquot=g.product('pcr_input','5µL of10µL purified RT product',MaterialKind.MOLECULAR,state=clean.state)
 rest=g.product('remaining_cdna','RT product not used in this PCR',MaterialKind.MOLECULAR,state=clean.state)
 sample=g.input('aliquot_rule','5µL of recovered10µL RT product',MaterialKind.CONDITION)
 g.react('aliquot','Use half of the recovered RT product for PCR',StepKind.SAMPLING,((clean,InputRole.TEMPLATE),(sample,InputRole.CONDITION)),(aliquot,rest),changes_molecule=False);g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Not used in the source PCR aliquot; physical disposal is unassigned.'))
 pcr_source = ('Upton et al. (2021), Figure 3B and OTTR Library Generation and Sequencing, '
               'PMC8594491 JATS lines 132–134 and 194')
 f=g.input('pcr_forward','INFERRED P7-i7 indexing primer (standard TruSeq P7/i7/Read 2 overlap)',
           MaterialKind.OLIGO,state=P7_I7,source=pcr_source,inferred=True)
 r=g.input('pcr_reverse','INFERRED P5-i5 indexing primer (standard TruSeq P5/i5/Read 1 overlap)',
           MaterialKind.OLIGO,state=P5_I5,source=pcr_source,inferred=True)
 q5=g.input('q5','Q5 high-fidelity polymerase (NEB M0491S)',MaterialKind.CATALYST,source=pcr_source)
 program=g.input('pcr_program','4–8 PCR cycles in the universal-adapter branch',MaterialKind.CONDITION,source=pcr_source)
 indexed = Construct((*FINAL_LIBRARY.segments[:2], *aliquot.state.strands['cDNA'].segs,
                      *FINAL_LIBRARY.segments[-2:]), name=FINAL_LIBRARY.name)
 amp=g.product('amplified_library','universal-adapter indexed PCR product',
               MaterialKind.MOLECULAR,state=indexed)
 g.react('library_pcr','Amplify actual ss universal-adapter relay cDNA',StepKind.PCR,((aliquot,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(q5,InputRole.CATALYST),(program,InputRole.CONDITION)),(amp,),geometry=StrandPCRGeometry(aliquot.state,(PCRStrandContact('cDNA',r.id,P5_I5,PCR_ANNEAL),),'INFERRED — the P5-i5 primer 3′ end pairs with the copied terminating-template arm at the 3′ end of the ss relay cDNA. The P7-i7 primer shares the R2 DNA-primer sequence and can pair only with the first copy, which is absent from this single-stranded input. Exact study orders are in the unretrieved SI Appendix Table S1.'))
 select=g.input('final_recovery','Column cleanup,7.5%ureaPAGE;37°C overnight diffusion,PCI/ethanol',MaterialKind.SELECTION)
 lib=g.product('library','purified universal-adapter OTTR library',MaterialKind.LIBRARY,state=amp.state)
 off=g.product('final_waste','column/PAGE excluded fractions including adapter dimer',MaterialKind.WASTE)
 g.react('purify_library','Remove adapter dimers and recover the amplified library',StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(select,InputRole.SELECTION)),(lib,off));g.discard(off,'Physically excluded column/gel and extraction fractions.')
 quant_source = "Upton et al. (2021), OTTR Library Generation and Sequencing, PMC8594491 JATS line 194"
 quant_sample = g.product('library_qpcr_sample', 'OTTR library aliquot for qPCR', MaterialKind.QC,
                          state=lib.state)
 retained = g.product('library_for_sequencing', 'OTTR library retained for sequencing',
                      MaterialKind.LIBRARY, state=lib.state)
 g.react('allocate_library_qpcr', 'Withdraw an analytical library aliquot',
         StepKind.SPLIT, ((lib, InputRole.TEMPLATE),), (quant_sample, retained),
         changes_molecule=False, source=quant_source)
 assay = g.input('library_qpcr_assay', 'P5/P7 qPCR with separate NEB E7630S reference standards',
                 MaterialKind.CONDITION, source=quant_source)
 measured = g.product('library_qpcr_measured', 'Assayed material and library concentration estimate',
                      MaterialKind.QC)
 g.react('measure_library_qpcr', 'Measure library concentration using the reference standards',
         StepKind.GENERIC, ((quant_sample, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
         (measured,), changes_molecule=False, source=quant_source)
 g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Assay volume and selected primer sequences remain open.'))
 g.declare_reviewed_scope(('allocate_library_qpcr', assay.id, 'measure_library_qpcr', retained.id),
                          quant_source)
 g.sequence(retained,SequencingPlan(library=retained.state,acquisition="unspecified",limitation=SEQUENCING_ENDING+' '+SEQUENCING_UNAVAILABLE))
 g.declare_reviewed_scope(('rna','tailing_bomoc','cap_end','sap','deplete_ddntp','starter','relay_bomoc','first_jump','terminating_at','second_jump','rnase','digest_rna','rt_recovery','recover_cdna','aliquot_rule','aliquot','pcr_forward','pcr_reverse','q5','pcr_program','library_pcr','final_recovery','purify_library','library'),SOURCE)
 return g.require_publishable()
