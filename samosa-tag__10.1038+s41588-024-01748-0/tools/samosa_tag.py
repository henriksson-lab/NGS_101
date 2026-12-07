"""Protocol-owned native molecules and source-bounded graph."""
from chemdraw import Scene, Segment, revcomp, feature, oligo
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE=''
SHOW_READ_CONTENT=False
import seqprimers as sp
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
import nextera as nx
from topology import HairpinTopology
TITLE='SAMOSA-Tag — native marked DNA and source hairpin transposition'
NOTES='01_samosa-tag.html'
SOURCE='Dennis et al. NatureGenetics2024 doi:10.1038/s41588-024-01748-0; publishedPMC11176058 Methods/Results/Fig1, originalSupplementaryTable5, MOESM1 repair/geometry notes.'
SUMMARY = ("The view starts with native DNA after hairpin transfer. Earlier EcoGII treatment "
           "marks accessible adenines, and Tn5 transfer supplies the hairpin sample barcode. "
           "Gap filling and nick sealing prepare closed templates. The view ends at the final "
           "cleanup before separate quality-control sampling and Sequel II submission.")
CAVEAT='Selected in-situ cellline methylated route. Reserved no-EcoGII control is a distinct allocation retaining any native marks; ex-situ andPDX experiments andoptional high/low-size selections remain separate. Native methylation positions/efficiency, exact original-to-repair junction coordinates and polymerase/primer binding polarity are unassigned. Full repair uses short unmodified daughter patches, not a replacement amplified genomic duplex. Published oligo does not establish proprietary sequencing-primer absence.'
BC='CGGAAGAA'
LOOP='ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT'
BARCODE=feature('samosa_sample_barcode','sample_index','whitelist',whitelist='publishedSupplementTable5',note='representativeSMRT-A_bc001; not short-read acquired index cycles')
ADAPTER=(revcomp(nx.ME)+revcomp(BC)+LOOP+BC+nx.ME)
STEM=len(nx.ME)+len(BC)
def adapter_parts():
 return (Segment('mosaic-end reversecomplement',revcomp(nx.ME)),Segment('samplebarcode reversecomplement',revcomp(BC),placeholder=False,feature=BARCODE),Segment('hairpinloop',LOOP),Segment('samplebarcode',BC,feature=BARCODE),Segment('mosaic-end',nx.ME))
def adapter_scene():
 sc=population(('hairpin',adapter_parts(),'actual source singleDNA oligo; intramolecularstem shown separately'))
 sc.strands['hairpin'].mod5='p'
 return sc
HAIRPIN_REFERENCE = (
    '<details><summary>Published native hairpin substrate</summary>'
    + HairpinTopology('SMRT-A_bc001', ADAPTER, 0, len(ADAPTER)-STEM, STEM).folded_panel(
        'Source 5′-phosphorylated oligo; stem and barcode folding derive from Table 5. '
        'The substrate precedes formation of the closed genomic template.')
    + '</details>'
)
LIMIT='Source closedDNA topology requires gapfill/nickseal after transfer. SourceSequelII8MSMRTcell30hmovies/2hpreextension/4himmobilization; polymerase2.1or2.2 library-size dependent. Native sequencing-primer/fullbinding geometry and which strand enters first are unassigned, not confirmed absent.'
SEQUENCING_ENDING=LIMIT
READ_SPECS = (sp.read_spec("Sequencing output", "variable length",
                           "Repeated native-template observations and methylation kinetics",
                           "include"),)
READ_SPECS_NOTE = ("The eight-base sample barcode is part of the hairpin. The source leaves "
                   "acquired index cycles, exact sequencing-primer placement and strand entry unassigned.")
def native(stage='unmarked native',tagged=False,closed=False,digested=False,*,filled=False):
 sc=population(('originalA',(role('original genomicDNAstrandA; '+stage+'; native/accessibility methylation positions unassigned'),),'original sideA of native duplex/template'),('originalB',(role('original genomicDNAstrandB; '+stage+'; independent native/accessibility methylation pattern'),),'original sideB; not a copied replacement'))
 if tagged:
  for side in ('left','right'):
   sc.strand(side+'hairpin',adapter_parts(),label='covalently transferred '+side+'hairpin component; native orientedjunction unassigned')
  if closed:
   sc.note('originalA','Selected closed topology incorporates both original DNA strands and both hairpins.')
  elif filled:
   sc.note('originalA','Selected gaps are filled. Sealing the residual nicks remains a separate transformation.')
  else:
   sc.note('originalA','Source 9-nt gaps remain at transfer boundaries.')
 if closed and not digested:sc.strand('openclasses',(role('possible incompletely filled/nick-bearing/open nativeDNA co-carried with candidatecircles; exact recovery unassigned'),),label='actual possible openDNA in mixed repair/recovery and ExoIII input; not a purified closed fraction')
 if filled or closed:sc.strand('repairpatches',(role('covalently incorporated unmodified repair DNA; exact junction sequence and patch extent unresolved'),),label='Repair patches within the represented template')
 if digested:sc.strand('digestclasses',(role('ExoIII hydrolysates and possible surviving incompletelyclosed DNA; subsequent bead partition unassigned'),),label='independent digestion/off-product classes')
 sc.strand('other',(role('RNA/protein/native fragments or their digestion products; physical recovery unassigned'),),label='independent possible carried constituents')
 return sc

def oligos():
 yield oligo('SMRT-A_bc001 sourceoligo',adapter_parts(),mods='/5Phos/')

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nuclei=g.input('nuclei','source permeabilizedOS152/E14 nuclei inBufferM; selectedOS152 route',M.BIOLOGICAL,state=native(),primary=True)
 mix=g.input('sam','1mMSAM; replenish1.16mM at15min inmarked/control',M.CONDITION)
 marked_input=g.product('marking_aliquot','200µl source methylation allocation',M.MOLECULAR,state=nuclei.state)
 control=g.product('control','200µl reserved no-EcoGIIcontrol allocation',M.MOLECULAR,state=nuclei.state)
 g.react('reserve_control','Reserve separate no-enzyme control before EcoGII',K.SPLIT,((nuclei,I.TEMPLATE),(mix,I.CONDITION)),(marked_input,control));unresolved(g,control,'Separate sourcecontrol experiment, not physically discarded or falsely assumed fullyunmethylated. Its later preparation is outside selectedmarked-route graph.')
 ecogii=g.input('ecogii','source250UEcoGII;37C30min',M.CATALYST)
 x=op(g,'mark',marked_input,'Mark accessible adenines on originalDNA',K.CHEMICAL_CONVERSION,native('EcoGII m6dAmarked native'),ecogii)
 x=recover(g,'pellet',x,'Sourcepellet600g10min25C; resuspendOmniATACbuffer;40µmfilter')
 aliquot=g.product('tagmentation_aliquot','10000–50000 markednuclei sourcealiquot',M.MOLECULAR,state=x.state)
 remainder=g.product('remaining_nuclei','remaining methylatednuclei allocation',M.MOLECULAR,state=x.state)
 rule=g.input('aliquot_rule','source10000–50000nuclei allocation',M.CONDITION)
 g.react('take_nuclei','Take physical markednuclei aliquot',K.SAMPLING,((x,I.TEMPLATE),(rule,I.CONDITION)),(aliquot,remainder),changes_molecule=False);unresolved(g,remainder,'Unallocatednuclei not destroyed by sampling.')
 adapter=g.input('hairpin','source5Pbarcodedhairpin annealed95C5min/25C30min',M.ADAPTER,state=adapter_scene())
 tn5=g.input('tn5','sourceTn5R27S,E54K,L372P;loaded23C55min;9.4–18.8pmol selectedtagmentation',M.CATALYST)
 tagged_view=native('EcoGII marked',True)
 tagged_view.strand('other_transfer',(role('Other transferred or unproductive DNA classes'),),
                    label='Co-present DNA before the source workup')
 tagged=g.product('tagged','Native hairpin-transferred DNA and co-present fragment classes',
                  M.MOLECULAR,state=tagged_view)
 g.react('tagment','Hairpin transfer/tagmentation55C45–60min inOmniATAC',K.TAGMENTATION,
         ((aliquot,I.TEMPLATE),(adapter,I.STRUCTURAL),(tn5,I.CATALYST)),(tagged,))
 rnase=g.input('rnase','10µgRNaseA37C15min',M.CATALYST)
 x=op(g,'rna_digest',tagged,'SourceRNaseA digestion beforeproteinase stop',K.DIGESTION,tagged.state,rnase)
 stop=g.input('stop','50µgProteinaseK/SDS/EDTA;60C1–2h',M.CATALYST)
 x=op(g,'deproteinize',x,'Stop transposition and deproteinize',K.DEPROTEINIZATION,tagged.state,stop)
 x=recover(g,'first_spri',x,'Source2XSPRI;two80%EtOHwashes;20µlEB37C15min')
 x=recover(g,'size_spri',x,'Separate0.6XSPRI enriches>500bp; no complete species purity inferred')
 repair_mix=g.input('repair_mix','Single prepared source Repair Mix',M.MOLECULAR)
 phusion=g.product('phusion','Phusion-HF in the same Repair Mix',M.CATALYST)
 ligase=g.product('taq_ligase','Taq DNA ligase in the same Repair Mix',M.CATALYST)
 nucleotides=g.product('repair_nucleotides','Unmodified dNTPs in the same Repair Mix',M.MOLECULAR)
 buffer=g.product('repair_buffer','Taq ligase buffer in the same Repair Mix',M.CONDITION)
 g.react('repair_components','Represent the actual components of one Repair Mix',
         K.GENERIC,((repair_mix,I.TEMPLATE),),(phusion,ligase,nucleotides,buffer),
         changes_molecule=False)
 filled=g.product('filled','Selected gap-filled DNA with residual nicks',M.MOLECULAR,
                  state=native('EcoGII original marks retained',True,filled=True))
 g.react('fill_gaps','Fill source 9-nt transposition gaps in the coupled repair reaction',
         K.EXTENSION,((x,I.TEMPLATE),(phusion,I.CATALYST),(nucleotides,I.STRUCTURAL),
                      (buffer,I.CONDITION)),(filled,))
 closed=g.product('closed','candidate closedtemplates and possible co-carried incomplete/open originalDNA',M.MOLECULAR,state=native('EcoGII marked',True,True))
 g.react('seal_nicks','Seal repaired nicks in the same coupled reaction',K.NICK_SEALING,
         ((filled,I.TEMPLATE),(ligase,I.CATALYST),(buffer,I.CONDITION)),(closed,))
 x=recover(g,'repair_spri',closed,'Separate source2XSPRI aftergaprepair;12µlEB')
 retained=g.product('exoiii_input','Retained repaired library for ExoIII treatment',
                    M.MOLECULAR,state=x.state)
 assay=g.product('before_exoiii_qc','1 µL pre-ExoIII Qubit repair assessment',M.QC)
 g.react('allocate_repair_qc','Separate the pre-ExoIII Qubit aliquot',K.SPLIT,
         ((x,I.TEMPLATE),),(retained,assay),changes_molecule=False)
 qc_source = "Published Methods, DNA quality control and PacBio sequencing, PMC11176058 JATS line 249"
 qubit=g.input('qubit_reagent','Qubit 1× High Sensitivity DNA Assay Q33230',
               M.CONDITION,source=qc_source)
 pre_quantity=g.product('pre_exoiii_measurement','DNA amount before exonuclease treatment',
                        M.CONDITION)
 g.react('measure_before_exoiii','Measure the pre-ExoIII analytical sample',
         K.GENERIC,((assay,I.TEMPLATE),(qubit,I.CONDITION)),(pre_quantity,),
         changes_molecule=False,source=qc_source)
 x=retained
 exo=g.input('exo','ExoIII100Uper160ng/NEBuffer2;37C1h',M.CATALYST)
 x=op(g,'exo_digest',x,'Digest susceptible openDNA; hydrolysates remain molecular',K.DIGESTION,native('EcoGII marked',True,True,True),exo)
 x=recover(g,'final_spri',x,'Separate final2XSPRI afterExoIII;12µlEB')
 after=g.product('after_exoiii_qc','Analytical material for post-ExoIII quantification and final QC',M.QC)
 production=g.product('production_library','Recovered native circular-template population retained for acquisition',
                      M.LIBRARY,state=x.state)
 g.react('allocate_final_qc','Reserve analytical material after ExoIII and retain the library',
         K.SPLIT,((x,I.TEMPLATE),),(after,production),
         changes_molecule=False,source=qc_source)
 after_quantity=g.product('post_exoiii_measurement','DNA amount after exonuclease treatment',M.CONDITION)
 chip=g.input('bioanalyzer','Agilent 2100 Bioanalyzer High Sensitivity DNA assay',
              M.CONDITION,source=qc_source)
 profile=g.product('final_qc_result','Final library concentration and size measurements',M.QC)
 g.react('measure_final_qc','Measure post-ExoIII DNA and assess final library size',
         K.GENERIC,((after,I.TEMPLATE),(qubit,I.CONDITION),(chip,I.CONDITION)),
         (after_quantity,profile),changes_molecule=False,source=qc_source,
         reason='The source does not identify whether the final concentration measurement reused the post-ExoIII draw.')
 g.mark_terminal(Terminal(profile.id,Disposition.QC,'Analytical measurement outside the retained production material.'))
 comparison=g.product('repair_assessment','Analytical comparison of the two repair measurements',M.QC)
 g.react('compare_repair_measurements','Compare the measurements before and after ExoIII',
         K.GENERIC,((pre_quantity,I.CONDITION),(after_quantity,I.CONDITION)),(comparison,),
         changes_molecule=False,source=qc_source)
 g.mark_terminal(Terminal(comparison.id,Disposition.QC,'Repair assessment from paired analytical measurements.'))
 instrument=g.input('sequel','PacBio Sequel II with 8 M SMRT Cell',M.CONDITION,source=qc_source)
 lib=g.product('library','Native closed SAMOSA-Tag library submitted for sequencing',M.LIBRARY,state=production.state)
 g.react('retain_library','Submit the retained library to the reported Sequel II run',
         K.GENERIC,((production,I.TEMPLATE),(instrument,I.CONDITION)),(lib,),
         changes_molecule=False,source=qc_source)
 g.declare_reviewed_scope((qubit.id,'measure_before_exoiii','allocate_final_qc',
                            'compare_repair_measurements',chip.id,'measure_final_qc',instrument.id),qc_source)
 g.sequence(lib,SequencingPlan(limitation=LIMIT))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('nuclei','sam','reserve_control','ecogii','mark','pellet_selection','pellet','aliquot_rule','take_nuclei','hairpin','tn5','tagment','rnase','rna_digest','stop','deproteinize','first_spri_selection','first_spri','size_spri_selection','size_spri','repair_mix','repair_components','phusion','taq_ligase','repair_nucleotides','repair_buffer','fill_gaps','seal_nicks','repair_spri_selection','repair_spri','allocate_repair_qc','before_exoiii_qc','exo','exo_digest','final_spri_selection','final_spri','retain_library','library')
