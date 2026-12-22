"""SurePlex15053626v02 and VeriSeq15052877v05 native molecular routes."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import molecule,role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer
from tagmentation import compact_gapped_duplex
import illumina as il
import nextera as nx
import seqprimers as sp
TITLE='SurePlex with VeriSeq PGS library preparation'
NOTES='01_sureplex.html'
SOURCE='Illumina <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/veriseq-pgs/sureplex-protocol-reference-guide-15053626-02.pdf">SurePlex15053626v02, September2020</a>; <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/veriseq-pgs/veriseq-pgs-library-prep-reference-guide-15052877-05.pdf">VeriSeqPGS15052877v05, August2021</a>; <a href="https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/veriseq-pgs/veriseq-pgs-guidance-note-1000000138837-00.pdf">GuidanceNote1000000138837v00</a>.'
SUMMARY = ("Bead normalization yields the single-stranded genomic library. The guide "
           "describes a 36-cycle MiSeq read and separate index options. Exact acquired cycles "
           "for the selected dual-index preparation remain open.")
CAVEAT = (
    "The inferred library uses the manufacturer's S504/N701 compatible example. "
    "The actual well, ATM lot, normalized single-strand orientation and loaded "
    "sequencing-primer stocks remain open."
)
SEQUENCING_ENDING = ("The guidance note describes a 36-cycle MiSeq short-read assay. "
                    "The selected dual-index route uses the S503/S504 and N701–N712 families. "
                    "Exact index acquisition remains open.")
SOURCE_LIMITATION = (
    "The source identifies the alkaline eluate as single-stranded DNA. The two "
    "drawn orientations are possible individual strands of the compatible library. "
    "The stock present in an executed run and the exact read setup remain open."
)
SEQUENCING_UNAVAILABLE=''  # No duplicate duplex endpoint: final ssDNA is drawn by the graph.
SHOW_READ_CONTENT=False
READ_SPECS = (
    sp.read_spec('Read 1', '36-cycle assay', 'Sample genomic sequence', 'include'),
    sp.read_spec('Index 1 (i7)', 'unassigned', 'N701–N712 family', 'demultiplex'),
    sp.read_spec('Index 2 (i5)', 'unassigned', 'S503/S504 family', 'demultiplex'),
)
I5 = feature('sureplex_i5_example', 'sample_index', 'fixed',
             note='S504 example from Illumina’s named family; sample assignment open')
I7 = feature('sureplex_i7_example', 'sample_index', 'fixed',
             note='N701 example from Illumina’s named family; sample assignment open')


def ss(label, parts):
    return molecule(label, tuple(parts))


def nextera_precursor():
    """Compatible product from the guide's loaded ATM and Nextera primer family."""
    strand = Segment('SurePlex-derived insert', 'N' * 26, placeholder=True)
    left = Segment('Left insert stagger', 'N' * nx.TAGMENTATION_GAP, placeholder=True)
    right = Segment('Right insert stagger', 'N' * nx.TAGMENTATION_GAP, placeholder=True)
    me = Segment('Mosaic end', nx.ME, 'me', inferred=True)
    me_rc = Segment('Mosaic complement', nx.ME_RC, 'me', inferred=True)
    tagged = Scene()
    tagged.strand('left', [
        Segment('S5 handle', nx.S5, 'r1', inferred=True), me, left, strand,
    ], label='Inferred S5 transfer strand')
    tagged.anneal('right', [
        Segment('S7 handle', nx.S7, 'r2', inferred=True), me, right,
        *complement_segments((strand,)),
    ], to='left', pair=(strand.name+"'", strand.name), label='Inferred S7 transfer strand')
    tagged.anneal('left short', [me_rc], to='left', pair=(me_rc.name, me.name))
    tagged.anneal('right short', [me_rc], to='right', pair=(me_rc.name, me.name), above=True)
    compact_gapped_duplex(tagged, top='left', bottom='right', left_short='left short',
                          right_short='right short', gap_nt=nx.TAGMENTATION_GAP)
    copied = Construct([
        *tagged.strands['left'].segs,
        *complement_segments(tagged.strands['right'].segs[:-1]),
    ], name='Inferred copy-completed Tn5 sites')
    return tagged, copied


def index_primers():
    return (
        Construct([
            Segment('P5', il.P5, 'p5', inferred=True),
            Segment('S504', 'AGAGTAGA', 'cbc', feature=I5, inferred=True),
            Segment('S5 handle', nx.S5, 'r1', inferred=True),
        ], name='Illustrative S504 indexing primer'),
        Construct([
            Segment('P7', il.P7, 'p7', inferred=True),
            Segment('N701', 'TCGCCTTA', 'cbc', feature=I7, inferred=True),
            Segment('S7 handle', nx.S7, 'r2', inferred=True),
        ], name='Illustrative N701 indexing primer'),
    )


def loaded_atm():
    """INFERRED Nextera-type ATM adapters: S5–ME and S7–ME, each paired with the ME complement.

    Illumina does not print the ATM oligos. The guide's Nextera-family S5xx/N7xx index
    primers prime only on S5 and S7 handles, so the transferred strands must carry them.
    """
    sc = Scene()
    for name, prefix, tag in (('S5', nx.S5, 'r1'), ('S7', nx.S7, 'r2')):
        sc.strand(name, [Segment(name + ' handle', prefix, tag, inferred=True),
                         Segment('ME ' + name, nx.ME, 'me', inferred=True)],
                  label='INFERRED — ' + name + '–ME transferred strand')
        sc.anneal('ME complement ' + name, [Segment('ME complement ' + name, nx.ME_RC, 'me', inferred=True)],
                  to=name, pair=('ME complement ' + name, 'ME ' + name), mod5='phos',
                  label='INFERRED — non-transferred ME complement')
    return sc


def normalized_strands(indexed):
    state = Scene()
    state.strand('P5-first', indexed.segments, label='Possible isolated P5-first strand')
    state.strand('P7-first', complement_segments(indexed.segments),
                 label='Possible isolated P7-first strand')
    return state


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
 donor=g.input('transposome','VeriSeq ATM adapters (inferred Nextera-type S5/S7–ME; Illumina does not print the ATM oligos)',M.ADAPTER,state=loaded_atm(),inferred=True,source='Illumina Adapter Sequences 1000000002694 v22, Nextera Transposase Adapters (applied to ATM by inference)')
 tn5=g.input('tn5','ATM transposase',M.CATALYST)
 tag_program=g.input('tagment_program','55 °C 5 min',M.CONDITION)
 tagged_geometry, copied = nextera_precursor()
 tagged=g.product('tagged','Inferred S5/S7-tagged SurePlex DNA',M.MOLECULAR,state=tagged_geometry,
                  inferred=True)
 other=g.product('other_tagged','other nativeTn5 endclasses',M.MOLECULAR)
 g.react('tagment','Tagment SurePlexDNA withTD/ATM',K.TAGMENTATION,((chosen,I.TEMPLATE),(donor,I.STRUCTURAL),(tn5,I.CATALYST),(tag_program,I.CONDITION)),(tagged,other))
 g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Endeligibility is not physical removal orproof of zeroamplification; nativeclass recovery through beads unassigned.'))
 nt=g.input('nt','5µlNT;roomtemperature5min',M.CONDITION)
 neutral=g.product('neutralized','native NT-neutralized taggedDNA',M.MOLECULAR,state=tagged.state)
 g.react('neutralize','Neutralize tagmentation withNT',K.QUENCHING,((tagged,I.TEMPLATE),(nt,I.CONDITION)),(neutral,),changes_molecule=False)
 forward, reverse = index_primers()
 f = g.input('index5', forward.name, M.OLIGO, state=forward, inferred=True)
 r = g.input('index7', reverse.name, M.OLIGO, state=reverse, inferred=True)
 pol = g.input('npm', 'Nextera PCR Master Mix', M.CATALYST)
 extended = g.product('extended','Inferred copy-completed Tn5 ends', M.MOLECULAR,
                      state=Scene.duplex(copied.segments, label=copied.name), inferred=True)
 first_hold = ((f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST))
 carried = tuple((g.product('carried_'+stock.id, stock.label+' remaining in the same PCR mix',
                            stock.kind, state=stock.state), role) for stock,role in first_hold)
 ext_program = g.input('initial_extension_program', '72 °C initial extension of the indexing PCR program', M.CONDITION)
 g.react('initial_extension','Polymerase fills the Tn5 gaps and copies the adapter ends',K.EXTENSION,
         ((neutral,I.TEMPLATE),*first_hold,(ext_program,I.CONDITION)),(extended,*(stock for stock,_ in carried)))
 geometry = PCRGeometry.exact(
     copied, PCRPrimer(forward.name, forward.top(), len(nx.S5), inferred=True),
     PCRPrimer(reverse.name, reverse.top(), len(nx.S7), inferred=True),
     statement='Both compatible primer tips pair to the copied S5 and S7 arms. '
               'S504 and N701 are a manufacturer example; the actual library members remain open.',
     amplicon_id='amplified',
 )
 indexed = pcr_product(geometry, forward, reverse, name='Inferred P5/P7 SurePlex library',
                       whole_placeholders=True)
 amplified = g.product('amplified', 'Inferred indexed duplex before normalization', M.MOLECULAR,
                       state=Scene.duplex(indexed.segments, label=indexed.name), inferred=True)
 residual = g.product('pcr_residual','Co-carried original templates and off-target PCR products',
                      M.MOLECULAR,state=extended.state)
 g.react('index_pcr','Inferred — add P5 and P7 during indexing PCR',K.PCR,
         ((extended,I.TEMPLATE),*carried),(amplified,residual),geometry=geometry)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not erase originaltemplates or physically remove off-targets; later bead recovery unassigned.'))
 cleaned=cleanup(g,'ampure',amplified,'45µlAMPure per45µlPCR1:1; two80%EtOH washes andRSBelution')
 bound=cleanup(g,'norm_bind',cleaned,'LNA1/LNB1 normalizationbeads;30minbinding; discard unboundlibrary',True)
 washed1=cleanup(g,'norm_wash1',bound,'First45µlLNW1wash; discard washsolution')
 washed2=cleanup(g,'norm_wash2',washed1,'Second45µlLNW1wash; discard washsolution')
 alkali=g.input('naoh','30µl0.1NNaOH;5min normalizationelution',M.CONDITION)
 normalized=g.product('normalized_ss','alkaline-eluted source single-stranded library',M.MOLECULAR,state=normalized_strands(indexed), inferred=True)
 bead_remaining=g.product('normalization_remaining','normalizationbead-associated/untransferredDNA; exactstrandclass unassigned',M.MOLECULAR)
 g.react('elute_ss','Elute source ssDNA fromnormalizationbeads withNaOH',K.STRAND_SEPARATION,((washed2,I.TEMPLATE),(alkali,I.CONDITION)),(normalized,bead_remaining))
 g.mark_terminal(Terminal(bead_remaining.id,Disposition.UNRESOLVED,'Source transferssupernatant; bead-associated counterpart/remainder molecularidentity unassigned.'))
 stop=g.input('lns1','25µlLNS1 innewplate',M.CONDITION)
 transferred=g.product('lns1_transferred','25µlnormalizationsupernatant transferredintoLNS1',M.MOLECULAR,state=normalized.state)
 untransferred=g.product('untransferred','source alkalineeluate outside25µltransfer',M.MOLECULAR,state=normalized.state)
 g.react('transfer_lns1','Transfer25µlss eluate into25µlLNS1',K.SAMPLING,((normalized,I.TEMPLATE),(stop,I.CONDITION)),(transferred,untransferred),changes_molecule=False)
 g.mark_terminal(Terminal(untransferred.id,Disposition.UNRESOLVED,'Outside source transfer; physicalfate unassigned.'))
 pool=g.input('pool_context','other independentlyprepared normalizedss libraries; equalvolumes/sample indices retained',M.MOLECULAR,state=ss('Independent normalized libraries', (role('Library strands; members unassigned'),)))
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
 g.sequence(library, SequencingPlan(library=indexed,
                  acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)'),
                  limitation=SOURCE_LIMITATION))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('cell','lysis','extract','no_cell','sample_preamp_pool','sample_preamp_stage','sample_amp_pool','sample_wga_stage','control_preamp_pool','control_preamp_stage','control_amp_pool','control_wga_stage','control_wga','input_amount','sample_input','transposome','tn5','tagment_program','tagment','nt','neutralize','index5','index7','npm','initial_extension_program','initial_extension','index_pcr','ampure_reagent','ampure','norm_bind_reagent','norm_bind','norm_wash1_reagent','norm_wash1','norm_wash2_reagent','norm_wash2','naoh','elute_ss','lns1','transfer_lns1','pool_context','pool','ht1','prepare_loading','library')
