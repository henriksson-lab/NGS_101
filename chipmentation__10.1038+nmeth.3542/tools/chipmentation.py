"""Schmidl2015 native bead-bound ChIPmentation; actual tagged DNA before PCR."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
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
CAVEAT=('The cited ATAC-seq primers support the two inferred intervals in the amplified product. '
        'The native tag sequence, nick-translation register and study index remain unassigned. '
        'Supplementary Table 2 lists single-end and paired-end runs. The readout follows the selected single-end deposit.')
SAMPLE=feature('chipmentation_sample','sample_index','unknown',note='Native customNextera index count/member/width unassigned')
# The cited ATAC table prints these common terminal primer segments.
# Their placement represents one compatible product of the cited primer family.
ATAC_FORWARD_END = nx.S5 + nx.ME[:7]
ATAC_REVERSE_END = nx.S7 + nx.ME[:6]

def atac_primer_reference():
    scene = Scene()
    scene.strand('Ad1_noMX', [Segment('P5', P5, inferred=True),
                              Segment('Forward 3′ arm', ATAC_FORWARD_END, inferred=True)])
    scene.strand('Ad2 family', [
        Segment('P7', P7, inferred=True),
        Segment('ATAC reference index', 'N' * 8, placeholder=True,
                feature=feature('chipmentation.atac_reference_index', 'sample_index', 'unknown')),
        Segment('Reverse 3′ arm', ATAC_REVERSE_END, inferred=True),
    ])
    return scene

def conditional_atac_contacts():
    """Reference contacts on a fully copied S5/S7 fragment."""
    template = Construct([
        Segment('S5 handle and mosaic end', nx.ADAPTOR_S5, inferred=True),
        role('ChIP-selected DNA, sequence variable'),
        Segment('Opposite mosaic end and S7 handle', revcomp(nx.ADAPTOR_S7), inferred=True),
    ], name='Conditional filled S5/S7 reference fragment')
    return PCRGeometry.exact(
        template,
        PCRPrimer('Ad1_noMX reference', P5 + ATAC_FORWARD_END, inferred=True),
        PCRPrimer('Ad2 reference family', P7 + 'N' * 8 + ATAC_REVERSE_END, inferred=True),
        statement='Both segments face inward on this fully filled, canonical Nextera reference. '
                  'The equivalent region in the actual nick-translated ChIPmentation preparation '
                  'and the study-specific index remain unresolved.',
    )


def conditional_atac_product(geometry):
    primers = atac_primer_reference().strands
    reverse = PrimerExtension(
        geometry.template, Construct(primers['Ad2 family'].segs),
        geometry.reverse_hit.end - geometry.reverse_hit.start,
        'The cited Ad2 reference can copy the canonical filled fragment.',
    )
    forward = PrimerExtension(
        reverse.product(), Construct(primers['Ad1_noMX'].segs),
        geometry.forward_hit.end - geometry.forward_hit.start,
        'The cited Ad1 reference can copy the first Ad2 daughter.',
    )
    return Scene.duplex([
        replace(part, top='XXX...XXX', bottom=None, inferred=True)
        if part.is_role_token() else replace(part, inferred=True)
        for part in forward.product()
    ], label='Conditional ATAC-family library duplex')


FINAL_LIBRARY=Construct([
    role('forward primer upstream region'),
    Segment('ATAC forward primer-derived region', ATAC_FORWARD_END, inferred=True),
    Segment('remaining forward mosaic end', nx.ME[len(ATAC_FORWARD_END) - len(nx.S5):],
            inferred=True),
    Segment('ChIP-selected DNA copy', 'XXX...XXX', placeholder=True),
    Segment('remaining opposite mosaic end',
            revcomp(nx.ME[len(ATAC_REVERSE_END) - len(nx.S7):]), inferred=True),
    Segment('opposite ATAC reverse primer-derived region', revcomp(ATAC_REVERSE_END), inferred=True),
    role('native index-bearing end', molecular_feature=SAMPLE),
],name='representative ChIPmentation daughter library')
SEQ_PRIMERS=()
FINAL_CAPTION=('INFERRED — representative S5/S7 daughter from the cited ATAC primer family. '
               'The copied mosaic-end intervals and primer-derived regions are distinct. '
               'The native insert, end registers and index remain open.')
SEQUENCING_ENDING = (
    "The selected K562 H3K4me1 replicate 1 deposit, GSM1782725 / SRR2085879, reports "
    "a single 50-base HiSeq 2000 read (Supplementary Table 2 ID 25). IDs 26 and 27 "
    "describe separate 100-base paired-end runs. The selected run’s index acquisition remains unassigned."
)
SHOW_READ_CONTENT = False
DEPOSIT = DepositedReadLayout("SRR2085879", (("Read 1", 50),),
                             "https://www.ebi.ac.uk/ena/browser/api/xml/SRR2085879")
READ_USES = {"Read 1": "include"}
READ_SPECS = (
    sp.read_spec("Read 1", f"{DEPOSIT.reads[0][1]} deposited bases",
                 "Genomic sequence from one end of an H3K4me1 ChIP-enriched fragment",
                 READ_USES["Read 1"]),
    sp.read_spec("Index 1 (i7)", "unassigned", "Selected index acquisition unassigned", "undetermined"),
    sp.read_spec("Index 2 (i5)", "unassigned", "Selected index acquisition unassigned", "undetermined"),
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

def daughter_scene(template):
 parent_strand = template.strands['A']
 retained_insert = next(part for part in parent_strand.segs
                        if part.placeholder and not part.is_role_token())
 parts = [replace(retained_insert, name=part.name) if part.name == 'ChIP-selected DNA copy' else part
          for part in FINAL_LIBRARY]
 sc = Scene.duplex(parts, label='INFERRED representative daughter library',
                   unpaired=tuple(p.name+"'" for p in FINAL_LIBRARY if p.is_role_token()))
 original_mate = template.strands['B']
 retained_mate_insert = next(part for part in original_mate.segs
                             if part.placeholder and not part.is_role_token())
 sc.note('bottom', 'Possible original tagged DNA may co-occur with the daughter.')
 sc.strand('parent A', parent_strand.segs, mod5=parent_strand.mod5, mod3=parent_strand.mod3,
           label='Possible original tagged strand A')
 sc.anneal('parent B', original_mate.segs, to='parent A',
           pair=(retained_mate_insert.name, retained_insert.name),
           mod5=original_mate.mod5, mod3=original_mate.mod3,
           unpaired=tuple(part.name for part in original_mate.segs if part.is_role_token()),
           label='Possible original paired strand B')
 return sc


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
 sheared_view.note('A', 'Representative sonicated chromatin fragment; individual fragment length and ends are unassigned.')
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
 g.discard(sediment, 'Material left in the original tube; its DNA content is unassigned.')
 g.declare_reviewed_scope((clarification.id, 'clarify_chromatin'), version2)
 x = soluble
 ab=inp('antibody','H3K4me1 antibody on magnetic Protein A or Protein G beads; bead identity unassigned',M.SELECTION);bound=g.product('bound','bead-bound ChIP selected chromatin',M.MOLECULAR,state=x.state);flow=g.product('flowthrough','IP supernatant',M.WASTE)
 g.react('chip','Immunoprecipitate target-associated chromatin',K.AFFINITY_CAPTURE,((x,I.TEMPLATE),(ab,I.SELECTION)),(bound,flow));g.discard(flow,'Removed ChIP flowthrough; no complete target/background partition assumed.')
 x=recover('chip_ripa','Wash the ChIP beads twice using RIPA',bound)
 x=recover('chip_ripa_500','Wash the retained ChIP beads twice using RIPA-500',x)
 x = recover('ripa_licl_wash', 'Wash immunoprecipitated chromatin in RIPA-LiCl', x)
 x = recover('pretag_wash', 'Wash twice in cold Tris-Cl before adding tagmentation buffer', x)
 stock=g.input('tde1_stock','One 1 µL addition of Illumina Nextera Tagment DNA Enzyme',
               M.MOLECULAR,source='ChIPmentation Methods; Illumina 15027987 Rev. B pp. 9, 21–23 for kit-family component identity only: '+TDE_GUIDE)
 loaded=g.product('loaded_ends','Adapter ends loaded with the Tn5 from the same TDE1 stock; native strands unassigned',M.ADAPTER)
 tn5=g.product('tn5','Tn5 catalyst in the same TDE1 stock',M.CATALYST)
 g.react('tde1_components','Identify the co-present transposome components',K.GENERIC,
         ((stock,I.TEMPLATE),),(loaded,tn5),changes_molecule=False)
 tag_buffer=inp('tag_buffer','30 µL tagmentation buffer: 10 mM Tris pH 8.0 and 5 mM MgCl₂')
 tag_incubation=inp('tag_incubation',f'{TAG_TEMP} °C for {TAG_MINUTES} minutes on the beads')
 g.declare_reviewed_scope((tag_incubation.id,), SOURCE)
 tagged_scene = chromatin_duplex(
     [role('native transferred end A; exact structure unassigned'), *x.state.strands['A'].segs,
      role('opposite tagged boundary A')],
     [role('native transferred end B; exact structure unassigned'), *x.state.strands['B'].segs,
      role('opposite tagged boundary B')],
     'Tagged DNA on the ChIP beads', context="Beads, chromatin proteins and other tagmentation products")
 x=op('tagment','Tn5 tags the DNA while the selected chromatin is bound to the beads',
      K.TAGMENTATION,x,((loaded,I.STRUCTURAL),(tn5,I.CATALYST),
                      (tag_buffer,I.CONDITION),(tag_incubation,I.CONDITION)),tagged_scene)
 x=recover('posttag_wash','Wash twice in 150 µL cold RIPA',x)
 x=recover('final_chip_wash','Resume version 2 with two TE pH 8 washes',x)
 elution=inp('chip_elution','Version 2 elution buffer, 70 µL')
 protease=inp('chip_protease','Version 2 Proteinase K, 2 µL',M.CATALYST)
 deproteinized_scene = chromatin_duplex(
     x.state.strands['A'].segs, x.state.strands['B'].segs,
     'Tagged DNA in the deproteinized elution mixture', context="Residual beads and digested material")
 deproteinized=g.product('reverse_crosslinks_out','Tagged DNA in the deproteinized elution mixture',
                          M.MOLECULAR,state=deproteinized_scene)
 g.react('reverse_crosslinks','Elute and reverse crosslinks in the bead-containing mixture',K.DEPROTEINIZATION,
         ((x,I.TEMPLATE),(elution,I.CONDITION),(protease,I.CATALYST)),(deproteinized,),
         reason='Version 2 incubates for 1 hour at 55 °C and 8 hours at 65 °C.')
 transfer=inp('eluate_transfer_conditions','Transfer the Version 2 supernatant to a new tube')
 transferred = chromatin_duplex(
     deproteinized.state.strands['A'].segs, deproteinized.state.strands['B'].segs,
     'Tagged DNA retained in the transferred supernatant')
 recovered=g.product('tagged_eluate','Transferred tagged DNA supernatant',
                     M.MOLECULAR,state=transferred)
 spent_beads=g.product('spent_beads','Beads and material left after supernatant transfer',M.WASTE)
 g.react('transfer_eluate','Transfer the DNA-containing supernatant',K.CLEANUP,
         ((deproteinized,I.TEMPLATE),(transfer,I.CONDITION)),(recovered,spent_beads),
         changes_molecule=False)
 g.discard(spent_beads,'Source supernatant transfer leaves the beads behind. Residual DNA is unassigned.')
 x=recover('dna_purification','Purify with 2× AMPure XP or Qiagen MinElute; sample choice unassigned',recovered)
 qamount=inp('q_aliquot','1µl template for10µl qPCR; enrichment remainder separate')
 q=g.product('q_template','qPCR template aliquot',M.MOLECULAR,state=x.state);main=g.product('main_template','remaining native taggedDNA for enrichment',M.MOLECULAR,state=x.state)
 g.react('aliquot','Separate qPCR aliquot and enrichment input',K.PARTITION,((x,I.TEMPLATE),(qamount,I.CONDITION)),(q,main))
 primer_source = "Schmidl et al. amplification Methods; cited Buenrostro et al. Supplementary Table 1"
 f=g.input('forward','Custom ATAC/Nextera forward primer; native member unassigned',M.OLIGO,
           state=Construct([role('Upstream forward-primer region'),
                            Segment('Cited forward 3′ arm',ATAC_FORWARD_END,inferred=True)]),
           inferred=True,source=primer_source)
 r=g.input('reverse','Custom ATAC/Nextera reverse primer; native member unassigned',M.OLIGO,
           state=Construct([role('Native index-bearing primer region',molecular_feature=SAMPLE),
                            Segment('Cited reverse 3′ arm',ATAC_REVERSE_END,inferred=True)]),
           inferred=True,source=primer_source)
 kapa=inp('kapa','KAPA HiFi HotStart ReadyMix',M.MOLECULAR)
 heat=inp('preactivation_heat','98 °C for 45 seconds before PCR assembly')
 activated=g.product('activated_kapa','Preactivated KAPA ReadyMix',M.MOLECULAR)
 g.react('preactivate','Heat-activate ReadyMix before PCR assembly',K.THERMAL_TREATMENT,
         ((kapa,I.TEMPLATE),(heat,I.CONDITION)),(activated,),changes_molecule=False)
 q_mix=g.product('qpcr_kapa','5 µL activated ReadyMix for analytical qPCR',M.MOLECULAR)
 main_mix=g.product('enrichment_kapa','25 µL activated ReadyMix for production PCR',M.MOLECULAR)
 g.react('allocate_kapa','Allocate ReadyMix separately to qPCR and enrichment',K.SPLIT,
         ((activated,I.TEMPLATE),),(q_mix,main_mix))
 sybr=inp('qpcr_sybr','Separate SYBR Green dye for analytical qPCR only, 1× final',M.MOLECULAR)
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
  nick_translated = deepcopy(template.state)
  nick_translated.note('A', 'Nick translation acts at the tagged ends. The fill tract and primer register remain unassigned.')
  extended = g.product(key+'_out', label, M.MOLECULAR, state=nick_translated)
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

 q_conditions=inp('qpcr_assembly','10 µL analytical reaction with 0.15 µM primers')
 q_ports=nick_translation('q_nick','Initial qPCR nick translation at 72 °C for 5 min',q,q_mix,q_forward,q_reverse,
                          ((q_conditions,I.CONDITION),), dye=sybr)
 qex=q_ports[0][0]
 qamp=g.product('qamp','24-cycle qPCR products for cycle estimation',M.MOLECULAR,state=daughter_scene(qex.state), inferred=True)
 choice=g.product('cycles','Production cycle count, determined by rounding up qPCR Cq',M.CONDITION)
 q_program=inp('qpcr_program',
               '98 °C for 30 s; then 98 °C for 10 s, 63 °C for 30 s and 72 °C for 30 s per cycle; final 72 °C for 1 min')
 g.react('qpcr',f'Continue with {QPCR_CYCLES} analytical qPCR cycles in the same tube',
         K.PCR,(*q_ports,(q_program,I.CONDITION)),(qamp,),
         geometry=PCRGeometry.unavailable(qex.state,reason='Actual native nick-translated aliquot; the cited ATAC primer family is known. The study index member and initial footprints remain unresolved.'))
 assay = g.product('qpcr_assessment', 'Analytical qPCR result', M.QC, state=qamp.state,inferred=qamp.inferred)
 g.react('read_qpcr', 'Round up the measured Cq to select the production cycle count',
         K.GENERIC, ((qamp, I.TEMPLATE),), (assay, choice), changes_molecule=False,
         source='Published ChIPmentation Methods, PMC4589892 line 76.')
 g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical qPCR fraction.'))
 main_conditions=inp('production_assembly','50 µL enrichment reaction with 0.75 µM primers')
 main_ports=nick_translation('main_nick','Initial library nick translation; exact fill geometry unassigned',
                             main,main_mix,main_forward,main_reverse,((main_conditions,I.CONDITION),))
 ex=main_ports[0][0]
 amp=g.product('amp','N-cycle enriched library mixture',M.MOLECULAR,state=daughter_scene(ex.state), inferred=True)
 g.react('enrich','Continue amplification in the 50 µL reaction using the qPCR-selected cycle count',K.PCR,(*main_ports,(choice,I.CONDITION)),(amp,),geometry=PCRGeometry.unavailable(ex.state,reason='The source identifies the ATAC primer family, but the retained nick-translated ends lack verified occupied footprints. Both the exact study index and initial registers remain open.'))
 g.annotate(DetailView(
     'enrich', 'INFERRED — primer orders from the cited ATAC-seq family',
     'Buenrostro et al., Supplementary Table 1, lists unindexed Ad1_noMX and indexed Ad2 primers. '
     'The eight-base window describes that reference family. Its member and width in the '
     'selected ChIPmentation library, and both native annealing sites, remain unassigned.',
     state=atac_primer_reference()))
 reference = conditional_atac_contacts()
 g.annotate(DetailView(
     'enrich', 'INFERRED — where the cited primers bind on a filled S5/S7 reference',
     'The primer contacts are computed on a canonical, fully copied Nextera fragment. '
     'The schematic retains the source-native tagged DNA as the actual PCR input.',
     state=reference.rows()))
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
 eluent=inp('size_lower_eluent','Reference aqueous elution buffer; study formulation unassigned',M.CONDITION)
 lib=g.product('library',FINAL_LIBRARY.name,M.LIBRARY,state=washed.state,inferred=True)
 spent=g.product('size_lower_spent_beads','Separated recovery beads',M.WASTE)
 g.react('elute_library_beads','INFERRED — transfer the aqueous library eluate away from the beads',K.EXTRACTION,
         ((washed,I.TEMPLATE),(eluent,I.CONDITION)),(lib,spent),changes_molecule=False,source=recovery_source)
 g.discard(spent,'Library eluate proceeds to sequencing.')
 g.declare_reviewed_scope(('size_lower_wash','wash_library_beads','size_lower_eluent','elute_library_beads'),
                          recovery_source)
 g.annotate(DetailView(
     'size_lower', 'INFERRED — duplex calculated from the cited primers',
     'Two successive copies of the fully filled canonical fragment give this conditional '
     'duplex. The selected DNA insert and the reference Ad2 index are symbolic. '
     'Actual native templates and index members remain open.',
     state=conditional_atac_product(reference)))
 sequencer_source = 'GEO GSM1782725 and ENA run descriptor SRR2085879, matched K562 single-end replicate.'
 sequencer = g.input('sequencing_platform', 'Illumina HiSeq 2000, selected K562 H3K4me1 replicate',
                     M.CONDITION, source=sequencer_source)
 loaded = g.product('loaded_library', 'Recovered indexed eluate presented for HiSeq sequencing',
                    M.LIBRARY, state=lib.state, inferred=lib.inferred)
 g.react('sequence_handoff', 'Present the retained library eluate to the reported HiSeq platform',
         K.GENERIC, ((lib,I.TEMPLATE),(sequencer,I.CONDITION)), (loaded,),
         source=sequencer_source, changes_molecule=False)
 g.declare_reviewed_scope((sequencer.id, 'sequence_handoff', loaded.id), sequencer_source)
 g.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,acquired_roles=('Read 1',),
                            read_uses=READ_USES,limitation=SEQUENCING_ENDING, deposited_reads=(DEPOSIT,)))
 g.declare_reviewed_scope(('chromatin','sonication','sonicate','antibody','chip','chip_ripa','chip_ripa_selection','chip_ripa_500','chip_ripa_500_selection','ripa_licl_wash','ripa_licl_wash_selection','pretag_wash','pretag_wash_selection','tde1_stock','tde1_components','loaded_ends','tn5','tag_buffer','tagment','posttag_wash','posttag_wash_selection','final_chip_wash','final_chip_wash_selection','chip_elution','chip_protease','reverse_crosslinks','eluate_transfer_conditions','transfer_eluate','dna_purification','dna_purification_selection','q_aliquot','aliquot','forward','reverse','kapa','preactivation_heat','preactivate','allocate_kapa','qpcr_sybr','qpcr_assembly','q_nick','qpcr_program','qpcr','qamp','read_qpcr','qpcr_assessment','production_assembly','main_nick','cycles','enrich','size_upper','size_upper_selection','size_lower','size_lower_selection','library'),SOURCE)
 return g.require_publishable()
