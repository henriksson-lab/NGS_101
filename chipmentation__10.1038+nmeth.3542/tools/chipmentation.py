"""Schmidl2015 native bead-bound ChIPmentation; actual tagged DNA before PCR."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
from tagmentation import compact_gapped_duplex
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, ProtocolGraph, InputRole as I, MaterialKind as M,
                            StepKind as K, Terminal, Disposition, SequencingPlan, DetailView)
import seqprimers as sp
import nextera as nx
from illumina import P5, P7
TITLE='ChIPmentation — bead-bound ChIP DNA tagmentation'
NOTES='01_chipmentation.html'
SOURCE='<a href="https://doi.org/10.1038/nmeth.3542">Schmidl et al., Nature Methods (2015)</a>, ChIPmentation Methods, ChIP version 2 and Supplementary Table 2.'
TDE_GUIDE = 'https://abcdocz.com/doc/262800/nextera-dna-sample-preparation-guide-%C2%AE'
SUMMARY=('The selected K562 H3K4me1 sample has a single 50-base genomic read on HiSeq 2000. '
         'ChIP version 2 tags the bead-bound chromatin before recovering DNA for indexed PCR. '
         'A separate qPCR aliquot selects the enrichment cycle count.')
CAVEAT=('The TDE1 transposome is drawn with the standard Nextera S5/S7 mosaic-end adapters '
        '(inferred; the article names the Nextera kit enzyme). The cited ATAC-seq Ad1_noMX and '
        'Ad2.x primers (Buenrostro et al. 2013, Supplementary Table 1) build the library ends; '
        'the article does not say which Ad2.x index each library used. '
        'Supplementary Table 2 lists single-end and paired-end runs. The readout follows the selected single-end deposit.')
SAMPLE=feature('chipmentation_sample','sample_index','unknown',
               note='Eight-base i7 index of the cited Ad2.x family; the member used per library is not reported')
# The cited ATAC table prints these common terminal primer segments.
ATAC_FORWARD_END = nx.S5 + nx.ME[:7]
ATAC_REVERSE_END = nx.S7 + nx.ME[:6]
AD1_NOMX = P5 + ATAC_FORWARD_END
AD2_FAMILY = P7 + 'N' * 8 + ATAC_REVERSE_END
INSERT = 'ChIP-selected DNA'


def nx_seg(name, top, tag=None):
    return Segment(name, top, tag, inferred=True)


def atac_primer_reference():
    scene = Scene()
    scene.strand('Ad1_noMX', [Segment('P5', P5, inferred=True),
                              Segment('Forward 3′ arm', ATAC_FORWARD_END, inferred=True)])
    scene.strand('Ad2 family', [
        Segment('P7', P7, inferred=True),
        Segment('Ad2.x i7 index', 'N' * 8, placeholder=True, feature=SAMPLE),
        Segment('Reverse 3′ arm', ATAC_REVERSE_END, inferred=True),
    ])
    return scene


def loaded_adapters():
    """INFERRED standard Nextera transposome adapters in TDE1 (both species)."""
    sc = Scene()
    for name, handle, tag in (('S5', nx.S5, 's5'), ('S7', nx.S7, 's7')):
        sc.strand(f'{name} adapter', [nx_seg(f'{name} handle', handle, tag),
                                      nx_seg(f'{name} mosaic end', nx.ME, 'me')],
                  label=f'INFERRED — Nextera {name} transferred strand')
        sc.anneal(f'{name} ME bottom', [nx_seg(f"{name} mosaic end'", nx.ME_RC, 'me')],
                  to=f'{name} adapter', pair=(f"{name} mosaic end'", f'{name} mosaic end'),
                  mod5='p', label=f'{name} non-transferred ME strand')
    return sc


def tagged_scene(label, context=''):
    """INFERRED canonical Tn5 product: S5 and S7 transferred, two 9-nt gaps."""
    gap = nx.TAGMENTATION_GAP
    core = Segment(INSERT, 'X' * 24, placeholder=True)
    top = [nx_seg('S5 handle', nx.S5, 's5'), nx_seg('left ME', nx.ME, 'me'),
           Segment('left genomic interval opposite gap', 'X' * gap, placeholder=True), core]
    bottom = [nx_seg('S7 handle', nx.S7, 's7'), nx_seg('right ME', nx.ME, 'me'),
              Segment('right genomic interval opposite gap', 'X' * gap, placeholder=True),
              *complement_segments([core])]
    sc = Scene()
    sc.strand('top', top, label=label)
    sc.anneal('bottom', bottom, to='top', pair=(INSERT + "'", INSERT), label=label)
    sc.anneal('left ME bottom', [nx_seg("left ME'", nx.ME_RC, 'me')], to='top',
              pair=("left ME'", 'left ME'), label='', mod5='p', above=True)
    sc.anneal('right ME bottom', [nx_seg("right ME'", nx.ME_RC, 'me')], to='bottom',
              pair=("right ME'", 'right ME'), label='', mod5='p')
    sc = compact_gapped_duplex(sc, top='top', bottom='bottom', left_short='left ME bottom',
                               right_short='right ME bottom', gap_nt=gap)
    if context:
        sc.strand('independent context', [role(context)], label='Independent molecular context')
    return sc


def filled_fragment(tagged):
    s5, left_me, left_gap, core = tagged.strands['top'].segs
    s7, right_me, right_gap, _ = tagged.strands['bottom'].segs
    return Construct([s5, left_me, left_gap, core,
                      *complement_segments([s7, right_me, right_gap])],
                     name='Gap-filled S5/S7 tagged fragment')


def atac_geometry(filled):
    return PCRGeometry.exact(
        filled,
        PCRPrimer('Ad1_noMX', AD1_NOMX, len(ATAC_FORWARD_END), inferred=True),
        PCRPrimer('Ad2.x family', AD2_FAMILY, len(ATAC_REVERSE_END), inferred=True),
        statement='INFERRED — the cited Ad1_noMX and Ad2.x 3′ arms pair with the S5 handle and '
                  'mosaic end on one side and the S7 handle and mosaic end on the other side '
                  'of the filled fragment.')


FINAL_LIBRARY=Construct([
    Segment('P5', P5, 'p5', inferred=True),
    nx_seg('S5 handle', nx.S5, 's5'), nx_seg('mosaic end', nx.ME, 'me'),
    Segment(INSERT, 'XXX...XXX', placeholder=True),
    nx_seg('mosaic end reverse complement', nx.ME_RC, 'me'),
    nx_seg('S7 handle reverse complement', nx.S7_RC, 's7'),
    Segment('Ad2.x i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True, feature=SAMPLE),
    Segment('P7 reverse complement', revcomp(P7), 'p7', inferred=True),
],name='ChIPmentation library (Ad1_noMX / Ad2.x ends)')
if sp.verify(FINAL_LIBRARY, (sp.NEXTERA['R1'],), ('Read 1',)):
    raise ValueError('Nextera Read 1 must land on the ChIPmentation library')
FINAL_CAPTION='INFERRED — selected H3K4me1 library with the cited ATAC-family finish'
SEQUENCING_ENDING = (
    "The selected K562 H3K4me1 replicate 1 deposit, GSM1782725 / SRR2085879, reports "
    "a single 50-base HiSeq 2000 read (Supplementary Table 2 ID 25). IDs 26 and 27 "
    "describe separate 100-base paired-end runs. The deposit holds only the genomic read; the "
    "paper does not report index reads or which Ad2.x index each library carried."
)
SHOW_READ_CONTENT = False
DEPOSIT = DepositedReadLayout("SRR2085879", (("Read 1", 50),),
                             "https://www.ebi.ac.uk/ena/browser/api/xml/SRR2085879")
READ_USES = {"Read 1": "include"}
READ_SPECS = (
    sp.read_spec("Read 1", f"{DEPOSIT.reads[0][1]} deposited bases",
                 "Genomic sequence from one end of an H3K4me1 ChIP-enriched fragment",
                 READ_USES["Read 1"]),
    sp.read_spec("Index 1 (i7)", "not in the deposit", "Eight-base Ad2.x i7 index (member not reported)", "undetermined"),
    sp.ReadContent("Index 2 (i5)", "—", "No i5 index: Ad1_noMX carries none", "No — not sequenced"),
    sp.ReadContent("Read 2", "—", "not acquired", "No — not sequenced"),
)
READ_SPECS_NOTE = (
    "After trimming, alignment and duplicate removal, the authors estimated the transposition "
    "center by shifting mapped 5′ starts by +4 reference bases on the plus strand and −5 "
    "on the minus strand. The shifts apply to mapped positions."
)
TAG_MINUTES=10
TAG_TEMP=37
QPCR_CYCLES=24

def chromatin_duplex(top, bottom, label, *, context=""):
    core = next(part for part in top if part.placeholder and not part.is_role_token())
    mate = next(part for part in bottom if part.placeholder and not part.is_role_token())
    scene = Scene()
    scene.strand('A', top, label=label)
    scene.anneal('B', bottom, to='A', pair=(mate.name, core.name), label=label,
                 unpaired=tuple(part.name for part in bottom if part.is_role_token()))
    if context:
        scene.strand('independent context', [role(context)], label='Independent molecular context')
    return scene


def chromatin_scene():
    core = Segment('paired genomic interior; native modifications retained', 'XXX...XXX', placeholder=True)
    return chromatin_duplex([core], complement_segments([core]), 'Native chromatin DNA duplex',
                            context="Chromatin proteins and other material")

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION):return g.input(i,l,k)
 def op(i,l,k,x,reagents,state):
  y=g.product(i+'_out',l,M.MOLECULAR,state=state);g.react(i,l,k,((x,I.TEMPLATE),*reagents),(y,));return y
 def recover(step_id, label, material):
  selection = inp(step_id+'_selection', label, M.SELECTION)
  retained = g.product(step_id+'_out', label+' retained fraction', M.MOLECULAR, state=material.state)
  waste = g.product(step_id+'_waste', 'physical nonretained fraction', M.WASTE)
  g.react(step_id, label, K.CLEANUP, ((material,I.TEMPLATE),(selection,I.SELECTION)),
          (retained,waste), changes_molecule=False)
  g.discard(waste, 'Physical source fraction; no complete molecular-class depletion assumed.')
  return retained
 x=g.input('chromatin','crosslinked chromatin',M.BIOLOGICAL,state=chromatin_scene(),primary=True)
 version2 = 'Schmidl et al., published Supplementary Note, ChIP version 2, sonication and immunoprecipitation.'
 son = g.input('sonication', 'Covaris S220 sonication of the RIPA lysate', M.CONDITION, source=version2)
 sheared_view = chromatin_scene()
 sheared_view.note('A', 'Representative sonicated chromatin fragment; lengths and ends vary between molecules.')
 x = op('sonicate', 'Sonicate the crosslinked chromatin in the lysate', K.FRAGMENTATION,
        x, ((son, I.CONDITION),), sheared_view)
 clarification = g.input('chromatin_clarification', 'Centrifuge the sonicated lysate for 5 minutes at 4 °C',
                         M.CONDITION, source=version2)
 soluble = g.product('sonicated_supernatant', 'Transferred supernatant containing sonicated chromatin',
                     M.MOLECULAR, state=x.state)
 sediment = g.product('sonication_sediment', 'Pellet left after transferring the supernatant', M.WASTE)
 g.react('clarify_chromatin', 'Transfer the sonicated chromatin supernatant before immunoprecipitation',
         K.CLEANUP, ((x, I.TEMPLATE), (clarification, I.CONDITION)), (soluble, sediment),
         changes_molecule=False, source=version2)
 g.discard(sediment, 'Material left in the original tube; its DNA content was not measured.')
 g.declare_reviewed_scope((clarification.id, 'clarify_chromatin'), version2)
 x = soluble
 ab=inp('antibody','H3K4me1 antibody on magnetic Protein A or Protein G beads (the paper allows either)',M.SELECTION);bound=g.product('bound','bead-bound ChIP selected chromatin',M.MOLECULAR,state=x.state);flow=g.product('flowthrough','IP supernatant',M.WASTE)
 g.react('chip','Immunoprecipitate target-associated chromatin',K.AFFINITY_CAPTURE,((x,I.TEMPLATE),(ab,I.SELECTION)),(bound,flow));g.discard(flow,'Removed ChIP flowthrough; no complete target/background partition assumed.')
 x=recover('chip_ripa','Wash the ChIP beads twice using RIPA',bound)
 x=recover('chip_ripa_500','Wash the retained ChIP beads twice using RIPA-500',x)
 x = recover('ripa_licl_wash', 'Wash immunoprecipitated chromatin in RIPA-LiCl', x)
 x = recover('pretag_wash', 'Wash twice in cold Tris-Cl before adding tagmentation buffer', x)
 stock=g.input('tde1_stock','Illumina Nextera Tagment DNA Enzyme (TDE1)',
               M.MOLECULAR,source='ChIPmentation Methods; Illumina 15027987 Rev. B pp. 9, 21–23 for kit-family component identity only: '+TDE_GUIDE)
 loaded=g.product('loaded_ends','Nextera S5 and S7 mosaic-end adapters loaded on Tn5 (standard Nextera, inferred)',
                  M.ADAPTER,state=loaded_adapters(),inferred=True,source=TDE_GUIDE)
 tn5=g.product('tn5','Tn5 catalyst in the same TDE1 stock',M.CATALYST)
 g.react('tde1_components','Identify the co-present transposome components',K.GENERIC,
         ((stock,I.TEMPLATE),),(loaded,tn5),changes_molecule=False)
 tag_buffer=inp('tag_buffer','30 µL tagmentation buffer: 10 mM Tris pH 8.0 and 5 mM MgCl₂, with 1 µL TDE1')
 tag_incubation=inp('tag_incubation',f'{TAG_TEMP} °C for {TAG_MINUTES} minutes on the beads')
 g.declare_reviewed_scope((tag_incubation.id,), SOURCE)
 x=op('tagment','Tn5 tags the DNA while the selected chromatin is bound to the beads',
      K.TAGMENTATION,x,((loaded,I.STRUCTURAL),(tn5,I.CATALYST),
                      (tag_buffer,I.CONDITION),(tag_incubation,I.CONDITION)),
      tagged_scene('INFERRED — S5/S7-tagged DNA on the ChIP beads',
                   'Beads, chromatin proteins and other tagmentation products'))
 x=recover('posttag_wash','Wash twice in 150 µL cold RIPA',x)
 x=recover('final_chip_wash','Resume version 2 with two TE pH 8 washes',x)
 elution=inp('chip_elution','Version 2 elution buffer, 70 µL, with 2 µL proteinase K')
 protease=inp('chip_protease','Proteinase K (ChIP version 2)',M.CATALYST)
 deproteinized_scene = tagged_scene('INFERRED — tagged DNA in the deproteinized elution mixture',
                                    'Residual beads and digested material')
 deproteinized=g.product('reverse_crosslinks_out','Tagged DNA in the deproteinized elution mixture',
                          M.MOLECULAR,state=deproteinized_scene)
 g.react('reverse_crosslinks','Elute and reverse crosslinks in the bead-containing mixture',K.DEPROTEINIZATION,
         ((x,I.TEMPLATE),(elution,I.CONDITION),(protease,I.CATALYST)),(deproteinized,),
         reason='Version 2 incubates for 1 hour at 55 °C and 8 hours at 65 °C.')
 transfer=inp('eluate_transfer_conditions','Transfer the Version 2 supernatant to a new tube')
 transferred = tagged_scene('INFERRED — tagged DNA retained in the transferred supernatant')
 recovered=g.product('tagged_eluate','Transferred tagged DNA supernatant',
                     M.MOLECULAR,state=transferred)
 spent_beads=g.product('spent_beads','Beads and material left after supernatant transfer',M.WASTE)
 g.react('transfer_eluate','Transfer the DNA-containing supernatant',K.CLEANUP,
         ((deproteinized,I.TEMPLATE),(transfer,I.CONDITION)),(recovered,spent_beads),
         changes_molecule=False)
 g.discard(spent_beads,'Source supernatant transfer leaves the beads behind. Residual DNA was not measured.')
 x=recover('dna_purification','Purify with 2× AMPure XP or Qiagen MinElute (the paper allows either)',recovered)
 qamount=inp('q_aliquot','1µl template for10µl qPCR; enrichment remainder separate')
 q=g.product('q_template','qPCR template aliquot',M.MOLECULAR,state=x.state);main=g.product('main_template','remaining native taggedDNA for enrichment',M.MOLECULAR,state=x.state)
 g.react('aliquot','Separate qPCR aliquot and enrichment input',K.PARTITION,((x,I.TEMPLATE),(qamount,I.CONDITION)),(q,main))
 primer_source = "Schmidl et al. amplification Methods; cited Buenrostro et al. Supplementary Table 1"
 primer_family = atac_primer_reference().strands
 f=g.input('forward','Ad1_noMX forward primer (cited ATAC-seq primer, inferred)',M.OLIGO,
           state=Construct(primer_family['Ad1_noMX'].segs),
           inferred=True,source=primer_source)
 r=g.input('reverse','Ad2.x indexed reverse primer (cited ATAC-seq family, inferred)',M.OLIGO,
           state=Construct(primer_family['Ad2 family'].segs),
           inferred=True,source=primer_source)
 kapa=inp('kapa','KAPA HiFi HotStart ReadyMix',M.MOLECULAR)
 heat=inp('preactivation_heat','98 °C for 45 seconds before PCR assembly')
 activated=g.product('activated_kapa','Preactivated KAPA ReadyMix',M.MOLECULAR)
 g.react('preactivate','Heat-activate ReadyMix before PCR assembly',K.THERMAL_TREATMENT,
         ((kapa,I.TEMPLATE),(heat,I.CONDITION)),(activated,),changes_molecule=False)
 q_mix=g.product('qpcr_kapa','Activated ReadyMix for analytical qPCR',M.MOLECULAR)
 main_mix=g.product('enrichment_kapa','Activated ReadyMix for production PCR',M.MOLECULAR)
 g.react('allocate_kapa','Allocate ReadyMix separately to qPCR and enrichment',K.SPLIT,
         ((activated,I.TEMPLATE),),(q_mix,main_mix))
 sybr=inp('qpcr_sybr','SYBR Green dye for analytical qPCR only',M.MOLECULAR)
 q_forward = g.product('q_forward_aliquot', 'Forward primer for analytical qPCR',
                       M.OLIGO, state=f.state, inferred=f.inferred)
 main_forward = g.product('main_forward_aliquot', 'Forward primer for library enrichment',
                          M.OLIGO, state=f.state, inferred=f.inferred)
 q_reverse = g.product('q_reverse_aliquot', 'Reverse primer for analytical qPCR',
                       M.OLIGO, state=r.state, inferred=r.inferred)
 main_reverse = g.product('main_reverse_aliquot', 'Reverse primer for library enrichment',
                          M.OLIGO, state=r.state, inferred=r.inferred)
 g.react('allocate_forward', 'Allocate forward primer to both reactions', K.SPLIT,
         ((f,I.TEMPLATE),),(q_forward,main_forward),changes_molecule=False)
 g.react('allocate_reverse', 'Allocate reverse primer to both reactions', K.SPLIT,
         ((r,I.TEMPLATE),),(q_reverse,main_reverse),changes_molecule=False)
 g.declare_reviewed_scope(('allocate_forward','allocate_reverse'), primer_source)
 mix_reference = ('KAPA HiFi HotStart ReadyMix PCR Kit technical data sheet, Product Description. '
                  'Current formulation reference for the named stock.')
 def nick_translation(key, label, template, mix, forward_aliquot, reverse_aliquot, conditions=(), *, dye=None):
  catalyst = g.product(key+'_mix_polymerase', 'Polymerase from this ReadyMix aliquot', M.CATALYST)
  nucleotides = g.product(key+'_mix_dntps', 'Nucleotides from this ReadyMix aliquot', M.MOLECULAR)
  buffer = g.product(key+'_mix_buffer', 'Reference buffer and magnesium in this ReadyMix aliquot',
                     M.CONDITION, source=mix_reference, inferred=True)
  inventory = key+'_mix_inventory'
  g.react(inventory, 'Identify the components of the allocated ReadyMix', K.GENERIC,
          ((mix,I.TEMPLATE),),(catalyst,nucleotides,buffer),changes_molecule=False,source=mix_reference)
  g.declare_reviewed_scope((inventory,), SOURCE)
  filled = filled_fragment(template.state)
  extended = g.product(key+'_out', label, M.MOLECULAR,
                       state=Scene.duplex(list(filled), label='INFERRED — gap-filled S5/S7 fragment'),
                       chemical_state=filled, inferred=True)
  forward = g.product(key+'_forward', 'Forward primer carried into cycling in the same tube', M.OLIGO, state=forward_aliquot.state, inferred=forward_aliquot.inferred)
  reverse = g.product(key+'_reverse', 'Reverse primer carried into cycling in the same tube', M.OLIGO, state=reverse_aliquot.state, inferred=reverse_aliquot.inferred)
  polymerase = g.product(key+'_polymerase', 'Activated ReadyMix carried into cycling in the same tube', M.CATALYST)
  carried_nt = g.product(key+'_dntps', 'Nucleotide supply carried into cycling in the same tube', M.MOLECULAR)
  carried_buffer = g.product(key+'_buffer', 'ReadyMix buffer carried into cycling in the same tube',
                             M.CONDITION, source=mix_reference, inferred=True)
  inputs = ((template,I.TEMPLATE),(forward_aliquot,I.STRUCTURAL),(reverse_aliquot,I.STRUCTURAL),
            (catalyst,I.CATALYST),(nucleotides,I.STRUCTURAL),(buffer,I.CONDITION),*conditions)
  outputs = (extended, forward, reverse, polymerase, carried_nt, carried_buffer)
  cycling_ports = ((extended,I.TEMPLATE),(forward,I.STRUCTURAL),(reverse,I.STRUCTURAL),
                   (polymerase,I.CATALYST),(carried_nt,I.STRUCTURAL),(carried_buffer,I.CONDITION))
  if dye is not None:
   carried_dye = g.product(key+'_dye', 'SYBR Green carried into analytical cycling', M.MOLECULAR)
   inputs += ((dye,I.STRUCTURAL),)
   outputs += (carried_dye,)
   cycling_ports += ((carried_dye,I.STRUCTURAL),)
  g.react(key, label, K.EXTENSION, inputs, outputs)
  return cycling_ports

 q_conditions=inp('qpcr_assembly','10 µL analytical reaction with 0.15 µM primers, 1× SYBR Green and 5 µL ReadyMix; 72 °C for 5 min')
 q_ports=nick_translation('q_nick','INFERRED — fill the 9-nt transposition gaps before qPCR',q,q_mix,q_forward,q_reverse,
                          ((q_conditions,I.CONDITION),), dye=sybr)
 qex=q_ports[0][0]
 qamp=g.product('qamp','qPCR products for cycle estimation',M.MOLECULAR,
                state=Scene.duplex(list(FINAL_LIBRARY), label='INFERRED — ATAC-primer amplicon'), inferred=True)
 choice=g.product('cycles','Production cycle count, determined by rounding up qPCR Cq',M.CONDITION)
 q_program=inp('qpcr_program',
               '98 °C for 30 s; then 98 °C for 10 s, 63 °C for 30 s and 72 °C for 30 s per cycle; final 72 °C for 1 min')
 g.react('qpcr',f'Continue with {QPCR_CYCLES} analytical qPCR cycles in the same tube',
         K.PCR,(*q_ports,(q_program,I.CONDITION)),(qamp,),
         geometry=atac_geometry(qex.chemical_state))
 assay = g.product('qpcr_assessment', 'Analytical qPCR result', M.QC, state=qamp.state,inferred=qamp.inferred)
 g.react('read_qpcr', 'Round up the measured Cq to select the production cycle count',
         K.GENERIC, ((qamp, I.TEMPLATE),), (assay, choice), changes_molecule=False,
         source='Published ChIPmentation Methods, PMC4589892 line 76.')
 g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical qPCR fraction.'))
 main_conditions=inp('production_assembly','50 µL enrichment reaction with 0.75 µM primers and 25 µL ReadyMix; 72 °C for 5 min')
 main_ports=nick_translation('main_nick','INFERRED — fill the 9-nt transposition gaps before library PCR',
                             main,main_mix,main_forward,main_reverse,((main_conditions,I.CONDITION),))
 ex=main_ports[0][0]
 candidate_library = FINAL_LIBRARY
 amp=g.product('amp','Enriched library with Ad1_noMX / Ad2.x ends',
               M.MOLECULAR,state=Scene.duplex(list(candidate_library), label='INFERRED — '+candidate_library.name),
               inferred=True)
 g.react('enrich','Amplify the gap-filled library with the ATAC-seq primers',K.PCR,(*main_ports,(choice,I.CONDITION)),(amp,),geometry=atac_geometry(ex.chemical_state))
 g.annotate(DetailView(
     'enrich', 'INFERRED — primer orders from the cited ATAC-seq family',
     'Buenrostro et al. (2013), Supplementary Table 1, prints the unindexed Ad1_noMX primer and '
     'the Ad2.x primers, each with an eight-base i7 index. The ChIPmentation paper cites these '
     '“custom Nextera primers” but does not say which Ad2.x index each library used.',
     state=atac_primer_reference()))
 upper=inp('size_upper_selection','0.7:1 AMPure XP beads to sample',M.SELECTION)
 supernatant=g.product('size_upper_out','DNA remaining in the first supernatant',M.MOLECULAR,state=amp.state,inferred=amp.inferred)
 long_fraction=g.product('size_upper_waste','First bead-bound fraction enriched for long DNA',M.WASTE)
 g.react('size_upper','Remove the long-fragment bead fraction and keep the supernatant',K.SELECTION,
         ((amp,I.TEMPLATE),(upper,I.SELECTION)),(supernatant,long_fraction))
 g.discard(long_fraction,'The source uses this cut to remove fragments longer than 600 bp.')
 lower=inp('size_lower_selection','2:1 AMPure XP recovery from the retained reaction DNA',M.SELECTION)
 bound=g.product('size_lower_bound','DNA retained on the second AMPure bead fraction',M.MOLECULAR,state=supernatant.state,inferred=supernatant.inferred)
 unretained=g.product('size_lower_waste','Nonretained fraction from the recovery step',M.WASTE)
 g.react('size_lower','Bind library DNA from the first supernatant to the second bead fraction',K.SELECTION,
         ((supernatant,I.TEMPLATE),(lower,I.SELECTION)),(bound,unretained))
 g.discard(unretained,'Outside the retained library after the second bead treatment.')
 recovery_source='Agencourt AMPure XP Protocol 000387v001, 96-well steps 6–9, conditional workup'
 wash=inp('size_lower_wash','Reference 70% ethanol wash',M.CONDITION)
 washed=g.product('size_lower_washed','Washed bead fraction retaining selected DNA',M.MOLECULAR,state=bound.state,inferred=True)
 wash_waste=g.product('size_lower_wash_waste','Removed ethanol wash',M.WASTE)
 g.react('wash_library_beads','INFERRED — wash retained library DNA on the beads',K.CLEANUP,
         ((bound,I.TEMPLATE),(wash,I.CONDITION)),(washed,wash_waste),source=recovery_source)
 g.discard(wash_waste,'Separated from the retained beads before elution.')
 eluent=inp('size_lower_eluent','Aqueous elution buffer (the paper does not name it)',M.CONDITION)
 lib=g.product('library',candidate_library.name,M.LIBRARY,state=washed.state,inferred=True)
 spent=g.product('size_lower_spent_beads','Separated recovery beads',M.WASTE)
 g.react('elute_library_beads','INFERRED — transfer the aqueous library eluate away from the beads',K.EXTRACTION,
         ((washed,I.TEMPLATE),(eluent,I.CONDITION)),(lib,spent),changes_molecule=False,source=recovery_source)
 g.discard(spent,'Library eluate proceeds to sequencing.')
 g.declare_reviewed_scope(('size_lower_wash','wash_library_beads','size_lower_eluent','elute_library_beads'),
                          recovery_source)
 sequencer_source = 'GEO GSM1782725 and ENA run descriptor SRR2085879, matched K562 single-end replicate.'
 sequencer = g.input('sequencing_platform', 'Illumina HiSeq 2000, selected K562 H3K4me1 replicate',
                     M.CONDITION, source=sequencer_source)
 loaded = g.product('loaded_library', 'Recovered indexed eluate presented for HiSeq sequencing',
                    M.LIBRARY, state=lib.state, inferred=lib.inferred)
 g.react('sequence_handoff', 'Present the retained library eluate to the reported HiSeq platform',
         K.GENERIC, ((lib,I.TEMPLATE),(sequencer,I.CONDITION)), (loaded,),
         source=sequencer_source, changes_molecule=False)
 g.declare_reviewed_scope((sequencer.id, 'sequence_handoff', loaded.id), sequencer_source)
 g.sequence(loaded,SequencingPlan(library=candidate_library,primers=(sp.NEXTERA['R1'],),
                            acquired_roles=('Read 1',),
                            read_uses=READ_USES,limitation=SEQUENCING_ENDING, deposited_reads=(DEPOSIT,)))
 g.declare_reviewed_scope(('chromatin','sonication','sonicate','antibody','chip','chip_ripa','chip_ripa_selection','chip_ripa_500','chip_ripa_500_selection','ripa_licl_wash','ripa_licl_wash_selection','pretag_wash','pretag_wash_selection','tde1_stock','tde1_components','loaded_ends','tn5','tag_buffer','tagment','posttag_wash','posttag_wash_selection','final_chip_wash','final_chip_wash_selection','chip_elution','chip_protease','reverse_crosslinks','eluate_transfer_conditions','transfer_eluate','dna_purification','dna_purification_selection','q_aliquot','aliquot','forward','reverse','kapa','preactivation_heat','preactivate','allocate_kapa','qpcr_sybr','qpcr_assembly','q_nick','qpcr_program','qpcr','qamp','read_qpcr','qpcr_assessment','production_assembly','main_nick','cycles','enrich','size_upper','size_upper_selection','size_lower','size_lower_selection','library'),SOURCE)
 return g.require_publishable()
