"""SurePlex15053626v02 and VeriSeq15052877v05 native molecular routes."""
from chemdraw import Scene, Segment, feature
from protocol_model import molecule,role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
import seqprimers as sp
TITLE='SurePlex with VeriSeq PGS library preparation'
NOTES='01_sureplex.html'
SOURCE='Illumina <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/veriseq-pgs/sureplex-protocol-reference-guide-15053626-02.pdf">SurePlex15053626v02, September2020</a>; <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/veriseq-pgs/veriseq-pgs-library-prep-reference-guide-15052877-05.pdf">VeriSeqPGS15052877v05, August2021</a>; <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/veriseq-pgs/veriseq-pgs-guidance-note-1000000138837-00.pdf">GuidanceNote1000000138837v00</a>.'
SUMMARY='Two commercial amplification stages precede native tagmentation/NT neutralization and indexPCR. Bead-normalized products are single-stranded before LNS1 transfer, pooling and HT1 preparation.'
CAVEAT='Source primer pools and native library ends are unassigned; The PCR view shows an inferred N701 example from the shared Illumina index identifier. Native flanks and the strand recovered by normalization remain unassigned. No-cell controls are parallel reactions. Nonproductive end classes, original templates and possible artifacts are molecular populations with unresolved recovery; unmapped-read filtering is computational.'
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_ENDING='GuidanceNote describes the36-cycle short-read assay with single- or dual-index options. This page selects the namedS503/S504 plusN701–N712 dual-index route; native primer sites and acquired index cycle counts remain unassigned.'
SOURCE_LIMITATION='Final library is source single-stranded normalization product. Exact native tagged-end/PCR/sequence-primer assembly is unassigned; no completed duplex is supplied as its physical state.'
SEQUENCING_UNAVAILABLE=''  # No duplicate duplex endpoint: final ssDNA is drawn by the graph.
SHOW_READ_CONTENT=False
READ_SPECS=(sp.read_spec('Read 1','36-cycle assay','SourceGuidanceNote fast short-read recipe; sample-derived genomic observations','include'),sp.read_spec('Index 1 (i7)','unassigned','NamedN701–N712 family; selectedmember/nativewidth/runmask unassigned','demultiplex'),sp.read_spec('Index 2 (i5)','unassigned','NamedS503/S504 family; selectedmember/nativewidth/runmask unassigned','demultiplex'))
I5=feature('sureplex_i5','sample_index','unknown',note='S503/S504 sourcefamily; nativewidth/member unassigned')
N701_BASES = 'TCGCCTTA'
N701 = feature('sureplex_i7_example', 'sample_index', 'fixed', note='N701 example; sample assignments and historical lot unverified')
I7=feature('sureplex_i7','sample_index','unknown',note='N701–N712 sourcefamily; nativewidth/member unassigned')

def ss(label,parts):return molecule(label,tuple(parts))
def native(stage,indexed=False,single=False,show_n701=False):
 sc=Scene()
 parts=[role('native left boundary; exactgeometry unassigned',molecular_feature=I5 if indexed else None),role('SurePlex-derived DNA fragment: '+stage),role('native opposite boundary; exactgeometry unassigned',molecular_feature=I7 if indexed else None)]
 if show_n701:
  parts[-1:] = [role('native i7-end inner flank'),
                Segment('representative N701 i7', N701_BASES, inferred=True, feature=N701),
                role('native i7-end outer flank')]
 sc.strand('strandA',parts,label='normalized ssDNA; nativeorientationunassigned' if single else 'nativeDNA strandA')
 if not single:sc.strand('strandB',[role('opposite native fragmentstrand: '+stage)],label='separate oppositeDNA strand; pairing/gap/extent unassigned')
 return sc

def cleanup(g,key,current,label,selection=False):
 beads=g.input(key+'_reagent',label,M.SELECTION)
 kept=g.product(key+'_retained','source recovered '+current.label,M.MOLECULAR,state=current.state)
 waste=g.product(key+'_waste','physically nonretained fraction and washes; exactcomposition unassigned',M.WASTE)
 g.react(key,label,K.SELECTION if selection else K.CLEANUP,((current,I.TEMPLATE),(beads,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physically removed source fraction; no species-specific complete depletion claimed.')
 return kept

def cocktail_allocations(g, key, label, table, *, with_water=False):
 source = f"Illumina SurePlex reference guide 15053626 v02, Table {table}"
 buffer = g.input(key + "_buffer", f"SurePlex {label} Buffer", M.MOLECULAR, source=source)
 enzyme = g.input(key + "_enzyme", f"SurePlex {label} Enzyme", M.CATALYST, source=source)
 inputs = ((buffer, I.TEMPLATE), (enzyme, I.CATALYST))
 if with_water:
  water = g.input(key + "_water", "Nuclease-free water", M.CONDITION, source=source)
  inputs += ((water, I.CONDITION),)
 stock = g.product(key + "_cocktail", f"Prepared SurePlex {label} Cocktail", M.MOLECULAR)
 g.react(key + "_mix", f"Mix the SurePlex {label} Cocktail", K.GENERIC, inputs,
         (stock,), changes_molecule=False, source=source)
 sample = g.product("sample_" + key + "_pool", f"{label} Cocktail for the sample", M.CONDITION)
 control = g.product("control_" + key + "_pool", f"{label} Cocktail for the no-cell control", M.CONDITION)
 g.react(key + "_allocate", f"Allocate {label} Cocktail to separate tubes", K.SPLIT,
         ((stock, I.TEMPLATE),), (sample, control), changes_molecule=False, source=source)
 g.declare_reviewed_scope((*[item.id for item, _ in inputs], key + "_mix", key + "_allocate"), source)
 return sample, control

def commercial_stages(g,key,template,pool,pool2):
 source = "Illumina SurePlex reference guide 15053626 v02, Pre-amplification and Amplification"
 pre_mix = g.product(key + "_preamp_mix", "Extraction mixture with added Pre-amp Cocktail",
                     M.MOLECULAR, state=template.state)
 g.react(key + "_add_preamp", "Add Pre-amp Cocktail to the extraction mixture", K.GENERIC,
         ((template,I.TEMPLATE),(pool,I.CONDITION)), (pre_mix,), changes_molecule=False, source=source)
 cold = g.input(key + "_cold_hold_conditions", "Source 4 °C block hold and storage on ice",
                M.CONDITION, source=source)
 def hold(product, stage):
  step = key + "_" + stage.replace("-", "_") + "_cold_hold"
  held = g.product(step + "_material", "Same " + product.label + " after the cold hold",
                   M.MOLECULAR, state=product.state)
  g.react(step, "Hold the " + stage + " reaction cold", K.THERMAL_TREATMENT,
          ((product,I.TEMPLATE),(cold,I.CONDITION)), (held,),
          changes_molecule=False, source=source)
  g.declare_reviewed_scope((step,), source)
  return held
 g.declare_reviewed_scope((cold.id,), source)
 pre = g.product(key+'_preamp','12-cycle '+key+' proprietarypreamp material',M.MOLECULAR,state=ss(key+' preamp',(role('possible no-cell amplificationproducts; identity unassigned' if key=='control' else 'genomicDNA-derived native12cycle preamp molecules; ends unassigned'),)))
 g.react(key+'_preamp_stage','Cycle the '+key+' preamplification mixture 12 times',K.MAGIC,
         ((pre_mix,I.TEMPLATE),),(pre,),source=source,
         reason='The primer species and first-copy geometry in the commercial mixture remain unassigned.')
 pre = hold(pre, "pre-amplification")
 amp_mix = g.product(key + "_amp_mix", "Pre-amplification reaction with added Amplification Cocktail",
                     M.MOLECULAR, state=pre.state)
 g.react(key + "_add_amp", "Add freshly prepared Amplification Cocktail to the same tube", K.GENERIC,
         ((pre,I.TEMPLATE),(pool2,I.CONDITION)), (amp_mix,), changes_molecule=False, source=source)
 g.declare_reviewed_scope((key + "_add_preamp", key + "_add_amp"), source)
 wga=g.product(key+'_wga','14-cycle '+key+' nativeWGA material',M.MOLECULAR,state=ss(key+' WGA',(role('possible no-cell/background artifact products; no genomicidentity assigned' if key=='control' else 'native genomicDNA-derived WGA population; exact primerjunctions unassigned'),)))
 if key=='sample':wga.state.strand('oppositeWGA',[role('opposite native WGA DNAstrand; terminal andpairing coordinatesunassigned')],label='source double-stranded WGA strandclass')
 g.react(key+'_wga_stage','NativeSurePlex '+key+' amplification14cycles',K.MAGIC,((amp_mix,I.TEMPLATE),),(wga,),source=source,
         reason='Native primer, copy architecture and occupied sites remain unassigned.')
 return hold(wga, "amplification")

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cell=g.input('cell','singlecell in2.5µlPBS; sourceSurePlexv02',M.BIOLOGICAL,state=ss('cell DNA',(role('cellular genomicDNA'),)),primary=True)
 lysis=g.input('lysis','CellExtractionBuffer andExtractionEnzyme/DilutionBuffer; sourceheatprogram',M.CONDITION)
 dna=g.product('released','released source genomicDNA',M.MOLECULAR,state=ss('released DNA',(role('native extracted genomicDNA'),)))
 g.react('extract','SurePlexcell lysis/extraction',K.EXTRACTION,((cell,I.TEMPLATE),(lysis,I.CONDITION)),(dna,))
 blank=g.input('no_cell','parallel1XPBS no-cell reaction; no samplemixing',M.MOLECULAR,state=ss('parallelno-cell control',(role('PBScontrol; possible backgroundtemplate unassigned'),)))
 sample_preamp, control_preamp = cocktail_allocations(g, "preamp", "Pre-amp", 8)
 sample_amp, control_amp = cocktail_allocations(g, "amp", "Amplification", 10, with_water=True)
 wga=commercial_stages(g,'sample',dna,sample_preamp,sample_amp)
 artifact=commercial_stages(g,'control',blank,control_preamp,control_amp)
 g.mark_terminal(Terminal(artifact.id,Disposition.UNRESOLVED,'GuidanceNote allows possible no-cell artifacts to generate unmapped sequencingreads which are computationally filtered. Their exact material/decision to sequence/recovery remains unassigned; this is not physical discard.'))
 amount=g.input('input_amount','5µl diluted0.2ng/µl unpurifiedSurePlex product;1nginput',M.CONDITION)
 chosen=g.product('chosen','1ngWGA aliquot',M.MOLECULAR,state=wga.state)
 rest=g.product('wga_remainder','WGA outside selected1nginput',M.MOLECULAR,state=wga.state)
 g.react('sample_input','Dilute/select1ng SurePlexinput',K.SAMPLING,((wga,I.TEMPLATE),(amount,I.CONDITION)),(chosen,rest),changes_molecule=False)
 g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Material outside selected libraryaliquot; disposition unassigned.'))
 donor=g.input('transposome','VeriSeqATM loaded adapters; nativeoligos unassigned',M.ADAPTER)
 tn5=g.input('tn5','nativeATM transposase;55C5min',M.CATALYST)
 tagged=g.product('tagged','native partially tagged SurePlexDNA',M.MOLECULAR,state=native('tagmented; nativegap andtransferredstrand geometry unassigned'))
 other=g.product('other_tagged','other nativeTn5 endclasses',M.MOLECULAR)
 g.react('tagment','Tagment SurePlexDNA withTD/ATM',K.TAGMENTATION,((chosen,I.TEMPLATE),(donor,I.STRUCTURAL),(tn5,I.CATALYST)),(tagged,other))
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Endeligibility is not physical removal orproof of zeroamplification; nativeclass recovery through beads unassigned.'))
 nt=g.input('nt','5µlNT;roomtemperature5min',M.CONDITION)
 neutral=g.product('neutralized','native NT-neutralized taggedDNA',M.MOLECULAR,state=tagged.state)
 g.react('neutralize','Neutralize tagmentation withNT',K.QUENCHING,((tagged,I.TEMPLATE),(nt,I.CONDITION)),(neutral,),changes_molecule=False)
 f=g.input('index5','namedS503/S504 primerfamily; nativewidth/member/strand unassigned',M.OLIGO)
 r=g.input('index7','namedN701–N712 primerfamily; nativewidth/member/strand unassigned',M.OLIGO)
 pol=g.input('npm','NexteraPCRMasterMix',M.CATALYST)
 extended=g.product('extended','native first-extension products before thermalPCR',M.MOLECULAR,state=native('72C3min nativeextension; exact gap/end derivation unassigned'))
 first_hold = ((f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST))
 carried = tuple((g.product('carried_'+stock.id, stock.label+' remaining in the same PCR mix',
                            stock.kind, state=stock.state), role) for stock,role in first_hold)
 g.react('initial_extension','Initial 72 °C extension in the indexing PCR program',K.EXTENSION,
         ((neutral,I.TEMPLATE),*first_hold),(extended,*(stock for stock,_ in carried)))
 amplified=g.product('amplified','sourceindexed double-stranded library population',M.MOLECULAR,state=native('indexed PCR product', indexed=True, show_n701=True))
 residual=g.product('pcr_residual','co-carriedoriginals and off-targetPCR products',M.MOLECULAR,state=extended.state)
 g.react('index_pcr','INFERRED — representative N701 indexing: 95 °C, 12 cycles at 95/55/72 °C, final 72 °C for 5 min',K.PCR,((extended,I.TEMPLATE),*carried),(amplified,residual),geometry=PCRGeometry.unavailable(extended.state,reason='The VeriSeq guide starts with the NT-neutralized tagged DNA, NPM and both primer stocks. Cycling uses the carried extension mixture. The staged reference index does not assign physical occupancy or the filled ends.'))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not erase originaltemplates or physically remove off-targets; later bead recovery unassigned.'))
 cleaned=cleanup(g,'ampure',amplified,'45µlAMPure per45µlPCR1:1; two80%EtOH washes andRSBelution')
 bound=cleanup(g,'norm_bind',cleaned,'LNA1/LNB1 normalizationbeads;30minbinding; discard unboundlibrary',True)
 washed1=cleanup(g,'norm_wash1',bound,'First45µlLNW1wash; discard washsolution')
 washed2=cleanup(g,'norm_wash2',washed1,'Second45µlLNW1wash; discard washsolution')
 alkali=g.input('naoh','30µl0.1NNaOH;5min normalizationelution',M.CONDITION)
 normalized=g.product('normalized_ss','alkaline-eluted source single-stranded library',M.MOLECULAR,state=native('normalized source library',indexed=True,single=True))
 bead_remaining=g.product('normalization_remaining','normalizationbead-associated/untransferredDNA; exactstrandclass unassigned',M.MOLECULAR)
 g.react('elute_ss','Elute source ssDNA fromnormalizationbeads withNaOH',K.STRAND_SEPARATION,((washed2,I.TEMPLATE),(alkali,I.CONDITION)),(normalized,bead_remaining))
 g.mark_terminal(Terminal(bead_remaining.id,Disposition.UNRESOLVED,'Source transferssupernatant; bead-associated counterpart/remainder molecularidentity unassigned.'))
 stop=g.input('lns1','25µlLNS1 innewplate',M.CONDITION)
 transferred=g.product('lns1_transferred','25µlnormalizationsupernatant transferredintoLNS1',M.MOLECULAR,state=normalized.state)
 untransferred=g.product('untransferred','source alkalineeluate outside25µltransfer',M.MOLECULAR,state=normalized.state)
 g.react('transfer_lns1','Transfer25µlss eluate into25µlLNS1',K.SAMPLING,((normalized,I.TEMPLATE),(stop,I.CONDITION)),(transferred,untransferred),changes_molecule=False)
 g.mark_terminal(Terminal(untransferred.id,Disposition.UNRESOLVED,'Outside source transfer; physicalfate unassigned.'))
 pool=g.input('pool_context','other independentlyprepared normalizedss libraries; equalvolumes/sample indices retained',M.MOLECULAR,state=native('other source-normalized libraries; members unassigned',indexed=True,single=True))
 pooled=g.product('pooled','equal-volume normalizedlibrary pool',M.MOLECULAR,state=transferred.state)
 g.react('pool','Pool equalvolumes of normalizedlibraries',K.POOL,((transferred,I.TEMPLATE),(pool,I.TEMPLATE)),(pooled,),changes_molecule=False)
 loading_source = "Illumina VeriSeq PGS Library Prep 15052877 v05, Pool Libraries, procedure 4–11"
 aliquot = g.product('loading_aliquot', 'Selected undiluted library-pool contribution',
                     M.MOLECULAR, state=pooled.state)
 remainder = g.product('undiluted_pool_stock', 'Undiluted library-pool remainder',
                       M.MOLECULAR, state=pooled.state)
 g.react('select_pool_aliquot', 'Transfer the selected pool volume to a PCR tube', K.SPLIT,
         ((pooled, I.TEMPLATE),), (aliquot, remainder), changes_molecule=False, source=loading_source)
 g.mark_terminal(Terminal(remainder.id, Disposition.STORED, 'Guide permits undiluted stock storage for a repeat run.'))
 ht1 = g.input('ht1', 'HT1 for the initial pool dilution', M.CONDITION, source=loading_source)
 diluted = g.product('diluted_pool', 'Freshly diluted normalized pool', M.MOLECULAR, state=pooled.state)
 g.react('dilute_pool', 'Dilute the selected pool contribution in HT1', K.GENERIC,
         ((aliquot, I.TEMPLATE), (ht1, I.CONDITION)), (diluted,), changes_molecule=False, source=loading_source)
 denature = g.input('denature_program', 'Guide DENATURE thermal program', M.CONDITION, source=loading_source)
 denatured = g.product('denatured_pool', 'Heat-treated normalized pool', M.MOLECULAR, state=pooled.state)
 g.react('prepare_loading', 'Heat treat the diluted pool immediately before loading', K.THERMAL_TREATMENT,
         ((diluted, I.TEMPLATE), (denature, I.CONDITION)), (denatured,), changes_molecule=False, source=loading_source)
 chilled = g.input('chilled_ht1', 'Chilled HT1 for the immediate final dilution', M.CONDITION, source=loading_source)
 library = g.product('library', 'Fresh normalized single-stranded pool for MiSeq',
                     M.LIBRARY, state=pooled.state)
 g.react('finish_loading', 'Dilute the heat-treated pool in chilled HT1 for MiSeq', K.GENERIC,
         ((denatured, I.TEMPLATE), (chilled, I.CONDITION)), (library,), changes_molecule=False, source=loading_source)
 g.declare_reviewed_scope(('select_pool_aliquot', 'dilute_pool', denature.id, chilled.id, 'finish_loading'),
                          loading_source)
 g.sequence(library,SequencingPlan(limitation=SOURCE_LIMITATION))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('cell','lysis','extract','no_cell','sample_preamp_pool','sample_preamp_stage','sample_amp_pool','sample_wga_stage','control_preamp_pool','control_preamp_stage','control_amp_pool','control_wga_stage','control_wga','input_amount','sample_input','transposome','tn5','tagment','nt','neutralize','index5','index7','npm','initial_extension','index_pcr','ampure_reagent','ampure','norm_bind_reagent','norm_bind','norm_wash1_reagent','norm_wash1','norm_wash2_reagent','norm_wash2','naoh','elute_ss','lns1','transfer_lns1','pool_context','pool','ht1','prepare_loading','library')
