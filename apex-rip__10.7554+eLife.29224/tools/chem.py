"""Protocol-owned source-qualified partial population graph, no finished marker."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import seqprimers as sp
from adapter_ligation import reported_adapter_end
from chemdraw import MolecularState, Construct, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene
from illumina import P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ2
from pcr import PCRGeometry
from protocol_graph import SourceClaim,SourceCoverage,SourceDiscrepancy,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition

def clean(g,key,x,procedure,retained='source-recovered preparation; exact molecular partition/carryover unquantified',
          *, source=None, state=None, kind=K.MOLECULAR):
    condition=g.input(key+'_condition',procedure,K.CONDITION,source=source)
    out=g.product(key+'_kept',retained,kind,source=source,state=state,inferred=source is not None)
    waste=g.product(key+'_separated','Source physically separated fractions; no perfect molecular recovery/removal claimed',K.WASTE,source=source)
    g.react(key,procedure,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(out,waste),source=source);g.discard(waste,'Actual source physical separation only.');return out

def op(g,key,x,label,kind,*,reagent=None,catalyst=False,product=None,reason='',changes_molecule=True,molecular=False):
    inputs=[(x,R.TEMPLATE)]
    if reagent:
        stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION);inputs.append((stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION))
    if molecular and kind in {S.CHEMICAL_CONVERSION,S.QUENCHING,S.CROSS_LINKING}:
        condition=g.input(key+'_conditions',label+'; source conditions, not an extra reagent dose',K.CONDITION);inputs.append((condition,R.CONDITION))
    out=g.product(key+'_product',product or label+'; reaction products/remnants/carryover remain unassigned',K.MOLECULAR)
    g.react(key,label,kind,inputs,(out,),reason=reason,changes_molecule=changes_molecule);return out
SOURCE='Kaewsapsak et al.2017 DOI10.7554/eLife.29224; publisher v1VOR MethodsPartsI–III516–540; SuppFile5construct/qPCRinventory. Selected optimizedBP-firstquench-crosslink route.'
@dataclass(frozen=True)
class CrosslinkedRNP:
    rna_id:str
    protein_ids:frozenset[str]
    biotinylated_proteins:frozenset[str]
    crosslinked_proteins:frozenset[str]
    def __post_init__(self):
        if not self.rna_id or not self.protein_ids or not self.biotinylated_proteins<=self.protein_ids or not self.crosslinked_proteins<=self.protein_ids:raise ValueError('explicit RNA/protein identities and source-qualified selected relationships required')
    def selected_capture_path(self):
        return bool(self.biotinylated_proteins&self.crosslinked_proteins)
    def proteolyzed(self):
        return {'rna_id':self.rna_id,'direct_rna_biotinylation':False,'possible_peptide_remnants':True,'original_protein_ids':self.protein_ids}

PAGE_FILE = 'apex-rip.html'
PCR_PRIMER_EXCEPTIONS = {
    'enrich_library': 'The Methods name the TruSeq RNA Sample Preparation Kit v2 (RS-122-2001), whose '
                      'enrichment uses the supplied PCR Primer Cocktail. Illumina documents that the '
                      'cocktail anneals to the ligated adapter ends but does not print its ordered '
                      'oligo sequences (Adapter Sequences v00 lists none for TruSeq v2).',
}
FINISHING_GUIDE = 'Illumina TruSeq RNA Sample Preparation v2 Guide 15026495 Rev F, pp. 26–42 and 66–85'
ADAPTER_SEQUENCE_SOURCE = 'Illumina Adapter Sequences 1000000002694 v00 (2015), pp. 16–17'


def reference_library(insert):
    """Vendor-qualified intervals with the study's variable portions unresolved."""
    return Construct(
        [Segment('Published TruSeq universal adapter arm', TRUSEQ_P5_FULL, inferred=True),
         insert,
         Segment('Published interval preceding the TruSeq sample index', revcomp(TRUSEQ_READ2),
                 inferred=True),
         Segment('Study sample index unassigned', 'N' * 6, placeholder=True,
                 feature=feature('apex_rip.i7', 'sample_index', 'unknown'), inferred=True),
         Segment('Member-specific index boundary', 'N', placeholder=True, note='Schematic width; exact boundary length unassigned',
                 inferred=True),
         Segment('Published P7-complement interval', P7_RC, inferred=True)],
        name='INFERRED — assembled TruSeq v2 library intervals')


def finish_library(g, second_cdna):
    """Model the common Rev F phases without assigning the study's kit variant."""
    insert = Segment('cDNA insert (symbolic length)', 'NNNNNNNN', placeholder=True)
    blunt = Scene.duplex([insert], label='Blunt cDNA')
    tailed = dA_tailed_scene(EndPreparedDuplex(
        Construct([insert]), five_prime_phosphate=None, overhang_inferred=True),
        label='dA-tailed cDNA')

    def reaction(key, label, kind, template, reagent, *, state):
        stock = g.input(key + '_mix', reagent, K.CATALYST, source=FINISHING_GUIDE)
        product = g.product(key + '_product', label, K.MOLECULAR, state=state,
                            source=FINISHING_GUIDE, inferred=True)
        g.react(key, 'INFERRED — ' + label, kind, ((template, R.TEMPLATE), (stock, R.CATALYST)),
                (product,), source=FINISHING_GUIDE)
        return product

    cdna = clean(g, 'purify_cdna', second_cdna, 'INFERRED — purify double-stranded cDNA',
                 source=FINISHING_GUIDE)
    repaired = reaction('repair_ends', 'Repair cDNA to blunt ends', S.END_REPAIR,
                        cdna, 'End Repair Mix', state=blunt)
    purified = clean(g, 'purify_repaired', repaired, 'INFERRED — purify end-repaired cDNA',
                     retained='Recovered blunt cDNA', source=FINISHING_GUIDE, state=blunt)
    adenylated = reaction('tail_ends', 'Add one dA to each cDNA 3′ end', S.TAILING,
                          purified, 'A-Tailing Mix', state=tailed)
    ligase = g.input('ligase_mix', 'DNA Ligase Mix', K.CATALYST, source=FINISHING_GUIDE)
    terminal_t = Segment('Adapter-derived dT', 'T', inferred=True)
    terminal_a = tailed.strands['top'].segs[-1]
    # Local window: the paired stem of the standard TruSeq forked adapter on both
    # sides of the insert (vendor chemistry, inferred; the forked arms lie outside).
    joined = Construct((
        Segment('TruSeq adapter paired stem', TRUSEQ_P5_FULL[-13:-1], inferred=True),
        terminal_t,
        insert,
        terminal_a,
        Segment('TruSeq adapter paired stem (opposite end)', revcomp(TRUSEQ_READ2)[1:13],
                inferred=True),
    ))
    adapted_view = ligation_product_scene(
        joined, insert.name, terminal_a.name,
        label='INFERRED — TruSeq v2 guide-compatible local dA/dT seals',
    )
    adapted_view.note('top', 'Window on the paired adapter stems; the forked arms and index member lie outside.')
    attached = g.product('adapted_cdna', 'Adapter ligation reaction products', K.MOLECULAR,
                         state=adapted_view, inferred=True, source=FINISHING_GUIDE)
    geometry = reported_adapter_end(
        'TruSeq v2 indexed adapter', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        substrate_scenes=(tailed,), inferred=True,
        statement='Rev F describes complementary dA/dT ligating ends. The indexed '
                  'member and full sealed junction sequences are unassigned.')
    adapter = g.input('indexed_adapter', 'TruSeq v2 indexed adapter; study member unassigned',
                      K.ADAPTER, state=geometry.scenes[0], inferred=True, source=FINISHING_GUIDE)
    g.react('ligate_adapters', 'INFERRED — ligate indexed adapters to dA-tailed cDNA',
            S.LIGATION, ((adenylated, R.TEMPLATE), (adapter, R.STRUCTURAL),
                         (ligase, R.CATALYST)), (attached,), geometry=geometry,
            source=FINISHING_GUIDE)
    ligation_workup = ('Illumina TruSeq RNA v2 15026495 Rev F, Clean Up ALP, '
                       'LS pp. 36–38 and HS pp. 78–80; conditional kit workup.')
    stop = g.input('ligation_stop_buffer', 'Reference Stop Ligation Buffer', K.CONDITION,
                   source=ligation_workup, inferred=True)
    stopped = g.product('stopped_ligation', 'Stopped ligation mixture with adapter-bearing DNA',
                        K.MOLECULAR, state=adapted_view, inferred=True)
    g.react('stop_ligation', 'INFERRED — stop the adapter ligation before cleanup',
            S.QUENCHING, ((attached,R.TEMPLATE),(stop,R.CONDITION)), (stopped,),
            source=ligation_workup)
    first_recovery = clean(
        g, 'first_ligation_cleanup', stopped,
        'INFERRED — first AMPure XP cleanup, then transfer the DNA eluate',
        retained='First ligation-cleanup eluate for the second bead recovery',
        source=ligation_workup, state=stopped.state)
    ligated = clean(
        g, 'purify_ligated', first_recovery,
        'INFERRED — second AMPure XP cleanup, then transfer the eluate for PCR',
        retained='Second ligation-cleanup eluate for PCR',
        source=ligation_workup, state=first_recovery.state)
    g.declare_reviewed_scope((
        'ligation_stop_buffer', 'stop_ligation', 'first_ligation_cleanup_condition',
        'first_ligation_cleanup', 'purify_ligated_condition', 'purify_ligated',
    ), ligation_workup)
    primers = g.input('primer_cocktail', 'Reference 5 µL TruSeq v2 PCR Primer Cocktail', K.MOLECULAR,
                      source=FINISHING_GUIDE)
    forward = g.product('primer_cocktail_forward', 'One adapter-binding role in the PCR Primer Cocktail',
                        K.OLIGO, source=FINISHING_GUIDE)
    reverse = g.product('primer_cocktail_reverse', 'Opposing adapter-binding role in the same cocktail',
                        K.OLIGO, source=FINISHING_GUIDE)
    g.react('describe_primer_cocktail', 'Represent both primer roles in the same cocktail',
            S.GENERIC, ((primers, R.TEMPLATE),), (forward, reverse), changes_molecule=False,
            source=FINISHING_GUIDE)
    master_mix = g.input('pcr_master_mix', 'Reference 25 µL PCR Master Mix', K.CATALYST, source=FINISHING_GUIDE)
    program = g.input(
        'reference_pcr_program',
        'Reference 15 cycles after 98 °C for 30 s; each cycle uses 98 °C for 10 s, '
        '60 °C for 30 s and 72 °C for 30 s; 72 °C for 5 min, then 10 °C hold',
        K.CONDITION, source=FINISHING_GUIDE, inferred=True,
    )
    left_arm, retained_insert, right_arm, *distal = reference_library(ligated.state.strands['top'].segs[2])
    if not left_arm.top.endswith(terminal_t.top) or not right_arm.top.startswith(terminal_a.top):
        raise ValueError('The TruSeq v2 library reference must preserve the two local ligation bases')
    indexed_arm = Scene.duplex(
        [replace(left_arm, top=left_arm.top[:-len(terminal_t.top)]), terminal_t, retained_insert,
         terminal_a, replace(right_arm, top=right_arm.top[len(terminal_a.top):]), *distal],
        label='INFERRED — assembled TruSeq v2 intervals with retained ligation boundaries')
    indexed_arm.junction('top', terminal_t.name, retained_insert.name, 'Copied adapter-to-insert boundary')
    indexed_arm.junction('top', terminal_a.name, right_arm.name, 'Copied insert-to-adapter boundary')
    amplified = g.product('amplified_cdna', 'Indexed cDNA after enrichment', K.MOLECULAR,
                          state=indexed_arm, inferred=True, source=ADAPTER_SEQUENCE_SOURCE)
    g.react('enrich_library', 'INFERRED — enrich cDNA with adapters on both ends',
            S.PCR, ((ligated, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (master_mix, R.CATALYST), (program, R.CONDITION)),
            (amplified,), source=FINISHING_GUIDE,
            geometry=PCRGeometry.unavailable(
                ligated.state, reason='Rev F describes PCR enrichment with a single supplied cocktail. '
                'The 2015 sequence appendix specifies adapter and library tracts. It does not '
                'identify the enrichment cocktail oligos or establish an occupied 3′ PCR footprint '
                'on either phosphodiester backbone in the ligation-cleanup eluate.'))
    library = clean(g, 'purify_amplified', amplified, 'INFERRED — clean up enriched cDNA',
                    retained='Source uniquely indexed RNA-derived library',
                    source=FINISHING_GUIDE, kind=K.LIBRARY, state=indexed_arm)
    g.declare_reviewed_scope(
        ('purify_cdna_condition', 'purify_cdna', 'repair_ends_mix', 'repair_ends',
         'purify_repaired_condition', 'purify_repaired', 'tail_ends_mix', 'tail_ends',
         'indexed_adapter', 'ligase_mix', 'ligate_adapters',
         'primer_cocktail',
         'describe_primer_cocktail', 'pcr_master_mix', program.id, 'enrich_library',
         'purify_amplified_condition', 'purify_amplified'),
        FINISHING_GUIDE + '; conditional kit implementation. ' + ADAPTER_SEQUENCE_SOURCE)
    return library


def protocol_graph():
    g=ProtocolGraph('APEX-RIP — optimized published route',authority=SOURCE,representation='published_instance')
    current=g.input('cells','Source stable targetedAPEX2expressingHEK293T cells; alternatives/compartments not physically pooled',K.BIOLOGICAL,primary=True)
    labeling_source = 'Published Methods Part I, optimized in situ biotinylation and crosslinking.'
    bp_medium = g.input('bp_stock', 'Biotin phenol in fresh growth medium',
                        K.MOLECULAR, source=labeling_source)
    preincubation = g.input('bp_conditions', 'Biotin phenol preincubation at 37 °C',
                             K.CONDITION, source=labeling_source)
    exposed = g.product('bp_product', 'Biotin phenol-exposed APEX2 cells and retained medium',
                        K.MOLECULAR, source=labeling_source)
    g.react('bp', 'Preincubate cells in biotin phenol-supplemented growth medium',
            S.GENERIC, ((current, R.TEMPLATE), (bp_medium, R.STRUCTURAL),
                        (preincubation, R.CONDITION)), (exposed,),
            changes_molecule=False, source=labeling_source,
            reason='Intracellular biotin phenol occupancy remains unassigned. '
                   'The medium is retained for the subsequent oxidant addition.')
    current = exposed
    current=op(g,'protein_label',current,'H2O2final1mM1min initiates source local proteinbiotinylation',S.CHEMICAL_CONVERSION,reagent='Actual source H2O2 oxidant;APEX2 retainedininputcells',molecular=True,product='Selected biotinylated proteins plus RNA/other cell material; not a declaration that RNA is directly biotinylated')
    current=clean(g,'remove_label_medium',current,'Source aspirateBP/H2O2labelingmedium beforequench')
    current=op(g,'radical_quench',current,'Source azide-free Trolox/ascorbatequench1min',S.QUENCHING,reagent='Actual source10mMascorbate/5mMTrolox quenchstock(noazide)',molecular=True)
    current=clean(g,'remove_quench',current,'Source aspirateliquidphase after1minradicalquench')
    current=op(g,'crosslink',current,'Source first0.1percentformaldehydecrosslinkquench1min',S.CROSS_LINKING,reagent='Actual first5mlformaldehyde/ascorbate/Trolox crosslinkquenchsolution',molecular=True,product='Sourcecrosslinkingcellmixture; firstdose retaineduntilstatedaspiration')
    current=clean(g,'remove_first_crosslink',current,'Source aspiratefirstcrosslinkquenchsolution after1min')
    current=op(g,'crosslink_second',current,'Source freshcrosslinkquench9minroomtemperature',S.CROSS_LINKING,reagent='Actual fresh5ml0.1percentformaldehyde/ascorbate/Trolox solution',molecular=True,product='SourceRNA-proteincomplexes, labeled/unlabeledproteins andbackground; nofullcrosslinkyieldassertion')
    current=op(g,'glycine',current,'Glycinefinal125mM5min',S.QUENCHING,reagent='Actual sourceglycine final125mM',molecular=True)
    current=clean(g,'harvest',current,'Source2PBSwashes/scrape/pellet')
    current = op(g, 'lyse', current, 'Lyse the crosslinked cell pellet in cold RIPA',
                 S.GENERIC, reagent='RIPA with ascorbate and Trolox, 5 min at 4 °C',
                 changes_molecule=False, product='Whole crosslinked cell lysate')
    current = op(g, 'shear_lysate', current, 'Shear the lysate on ice before clarification',
                 S.FRAGMENTATION,
                 reagent='Branson Digital Sonifier, 10% amplitude, three 30 s intervals',
                 product='Sheared lysate with unresolved fragment and debris distributions')
    current=clean(g,'clarify',current,'Source15,000g5min4°C clarifiedlysate transfer')
    current=op(g,'dilute',current,'Source1mlNLBdilution',S.GENERIC,reagent='source NLB/quenchers',reason='Buffer handling, no new covalent transformation assigned.',changes_molecule=False,molecular=True)
    control=g.product('input_control','Source20%inputaliquot; separately processed control route unassembled',K.MOLECULAR);rest=g.product('ip_input','Remaining sourcepreparation',K.MOLECULAR)
    g.react('split','Allocate20%input separately',S.SPLIT,((current,R.TEMPLATE),),(control,rest));g.mark_terminal(Terminal(control.id,Disposition.UNRESOLVED,'Independent source inputcontrol downstream preparation not fully assembled; not pooled by normalization.'))
    capture_source = 'Published Methods Part II, streptavidin bead enrichment.'
    bead = g.input('beads', 'Streptavidin magnetic beads equilibrated in 1:1 RIPA:NLB',
                   K.SELECTION, source=capture_source)
    captured = g.product('unwashed_capture', 'Captured crosslinked complexes and accompanying material',
                         K.MOLECULAR)
    flowthrough = g.product('capture_flowthrough', 'Lysate removed after bead capture', K.WASTE)
    g.react('capture', 'Capture biotinylated complexes on streptavidin beads', S.AFFINITY_CAPTURE,
            ((rest, R.TEMPLATE), (bead, R.SELECTION)), (captured, flowthrough), source=capture_source)
    g.discard(flowthrough, 'Flow-through outside the retained bead fraction.')
    wash_buffers = ('RIPA with Trolox and ascorbate', 'RIPA without radical quenchers',
                    'high-salt buffer', 'urea buffer', 'RIPA', '1:1 RIPA:NLB', 'NLB', 'TE')
    bound = captured
    for number, buffer in enumerate(wash_buffers, start=1):
        key = 'wash_capture' if number == len(wash_buffers) else f'wash_capture_{number}'
        bound = clean(g, key, bound, f'Wash with {buffer} ({number} of {len(wash_buffers)})',
                      retained='Retained bead-bound complexes with possible carryover',
                      source=capture_source)
        g.declare_reviewed_scope((key, f'{key}_condition'), capture_source)
    current=op(g,'proteolyze',bound,'ProteinaseK200µg42°C1h/55°C1h in sarcosidebuffer',S.DEPROTEINIZATION,reagent='source ProteinaseK',catalyst=True,product='Released RNA-containing mixture with possible crosslinked peptide remnants/protein fragments/beads; no direct transfer of proteinbiotin to RNA asserted')
    current=clean(g,'rna_clean1',current,'Clean released RNA with RNAClean XP; elute in water',
                  retained='85 µL RNA eluate for DNase treatment', source=capture_source)
    current=op(g,'dnase',current,'RQ1RNase-freeDNaseI5U37°C30min',S.DIGESTION,reagent='source DNaseI',catalyst=True,product='RNApreparation with DNA-digestion fragments retained until cleanup')
    current=clean(g,'rna_clean2',current,'Clean the DNase-treated RNA with RNAClean XP; elute in water',
                  retained='30 µL RNA eluate for library workup and QC', source=capture_source)
    sizing_source = 'Published eLife v1, Methods Part III, Ribo-Zero and RNA library preparation'
    qa = g.product('rna_qa', 'Analytical RNA contribution; amount unassigned', K.QC)
    stock = g.product('rna_qa_stock', 'RNA stock after analytical allocation', K.MOLECULAR)
    g.react('rna_qa_allocate', 'Allocate RNA for concentration and integrity measurements',
            S.SPLIT, ((current, R.TEMPLATE),), (qa, stock), source=sizing_source)
    instrument = g.input('rna_qa_instrument', 'Agilent 2100 Bioanalyzer RNA Pico or, where appropriate, RNA Nano',
                         K.CONDITION, source=sizing_source)
    qc_result = g.product('rna_qa_result', 'Measured RNA concentration and integrity', K.QC)
    g.react('rna_qa_measure', 'Measure analytical RNA before Ribo-Zero',
            S.GENERIC, ((qa, R.TEMPLATE), (instrument, R.CONDITION)), (qc_result,),
            changes_molecule=False, source=sizing_source)
    g.mark_terminal(Terminal(qc_result.id, Disposition.QC, 'Reported analytical RNA assay.'))
    g.declare_reviewed_scope((instrument.id, 'rna_qa_measure'), sizing_source)
    chosen=g.product('ribo_input','ActualsourceRiboZeroinputRNA, atmost17ul; selectedmass/volumeunassigned',K.MOLECULAR)
    remaining=g.product('rna_remainder','RNAstockoutsideselectedRiboZeroreaction; amount/presence/fateunassigned',K.MOLECULAR)
    g.react('ribo_input_allocate','Select actualRiboZerocontribution',S.SPLIT,((stock,R.TEMPLATE),),(chosen,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'UntransferredRNAstock'));current=chosen
    probes = g.input('ribo_mix_stock', 'Ribo-Zero removal probes in study reaction buffer',
                     K.OLIGO)
    conditions = g.input('ribo_hybridization_conditions', 'Study: 1 or 2 µL removal solution in 20 µL; 68 °C then 25 °C',
                         K.CONDITION)
    hybridized = g.product('ribo_hybridized',
                           'RNA with probe-bound rRNA and unbound RNA in the same tube',
                           K.MOLECULAR)
    g.react('ribo_mix', 'Hybridize Ribo-Zero probes to rRNA', S.BINDING,
            ((current, R.TEMPLATE), (probes, R.STRUCTURAL), (conditions, R.CONDITION)),
            (hybridized,), source='Illumina 15066012 v02 pp. 12–13; study Methods Part III')
    beads = g.input('ribo_beads', '32.5 µL Ribo-Zero magnetic beads prepared from the reported 90 µL slurry', K.SELECTION)
    capture_conditions = g.input('ribo_capture_conditions', 'Study bead-binding programme: room temperature and 50 °C',
                                 K.CONDITION)
    recovered_rna = Scene()
    recovered_rna.strand('RNA', [Segment('retained RNA population', 'XXXXXXXX',
                                         placeholder=True)],
                         label='RNA remaining in the supernatant; residual rRNA unassigned')
    sup = g.product('ribodepleted', 'Recovered RNA-containing supernatant', K.MOLECULAR,
                    state=recovered_rna)
    pellet = g.product('ribo_pellet', 'Bead-associated probes, captured RNA and carryover',
                       K.MOLECULAR)
    g.react('ribo_partition', 'Capture probe hybrids and recover the supernatant',
            S.AFFINITY_CAPTURE,
            ((hybridized, R.TEMPLATE), (beads, R.SELECTION), (capture_conditions, R.CONDITION)),
            (sup, pellet), source='Illumina 15066012 v02 p. 13; study Methods Part III')
    g.mark_terminal(Terminal(pellet.id, Disposition.UNRESOLVED,
                             'The companion bead fraction does not enter the library.'))
    cleanup_source = 'Published APEX-RIP Methods Part III, eLife.29224 v1 PDF, library preparation'
    water = g.input('ribo_dilution_water', 'Water for dilution of the recovered supernatant',
                    K.CONDITION, source=cleanup_source)
    diluted = g.product('ribo_diluted', 'rRNA-depleted RNA supernatant diluted to 50 µL',
                        K.MOLECULAR, state=sup.state, source=cleanup_source)
    g.react('ribo_dilution', 'Dilute the recovered supernatant to 50 µL',
            S.GENERIC, ((sup, R.TEMPLATE), (water, R.CONDITION)), (diluted,),
            changes_molecule=False, source=cleanup_source)
    g.declare_reviewed_scope(('ribo_dilution_water', 'ribo_dilution'), cleanup_source)
    current=clean(g,'ribo_cleanup',diluted,'Clean the diluted supernatant with 50 µL RNAClean XP beads',retained='RNA associated with RNAClean XP beads before EPF elution', state=diluted.state)
    epf=g.input('epf_mix','Actual19.5ulTruSeqv2 ElutePrimeFragmentmix; innerformulationunassembled',K.CONDITION)
    eluted = g.product('epf_rna', 'RNA recovered in the EPF eluate',
                       K.MOLECULAR, state=current.state)
    residual = g.product('epf_bead_residual', 'Residualbeadassociatedmaterial; exactcomposition/fateunassigned',
                         K.MOLECULAR)
    g.react('epf_elution','Elute captured RNA into the source EPF mix',S.EXTRACTION,((current,R.TEMPLATE),(epf,R.CONDITION)),(eluted,residual),changes_molecule=False,reason='Actualsourceelutionmix/volume, notanaddedfreshknownRTprimerrecipe.');g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residualcleanupmaterial'));current=eluted
    guide = 'Illumina TruSeq RNA Sample Preparation v2 Guide 15026495 Rev F, pp. 20–26 and 59–66'
    priming_mix = g.product('epf_primer_component','Random priming component of the RNA eluate',
                           K.OLIGO,inferred=True,source=guide)
    rfp_rna = g.product('rfp_rna','RNA with co-present EPF priming components',
                       K.MOLECULAR,inferred=True,source=guide)
    g.react('describe_epf','Represent the RNA and primer roles within the same eluate',
            S.GENERIC,((current,R.TEMPLATE),),(rfp_rna,priming_mix),changes_molecule=False,
            source=guide)
    incubation = g.input('rfp_incubation', 'Incubate RFP on the existing EPF eluate',
                         K.CONDITION, source=guide)
    fragments = g.product('rfp_fragments','Representative fragmented RNA in the EPF mixture',
                          K.MOLECULAR,inferred=True,source=guide)
    g.react('rfp_fragment','INFERRED — fragment RNA during the Incubate RFP phase',
            S.FRAGMENTATION,((rfp_rna,R.TEMPLATE),(incubation,R.CONDITION)),(fragments,),source=guide)
    primed = g.product('rfp_primed','Representative random-primed RNA',K.MOLECULAR,
                       inferred=True,source=guide)
    g.react('rfp_prime','INFERRED — prime fragmented RNA in the same RFP phase',
            S.HYBRIDIZATION,((fragments,R.TEMPLATE),(priming_mix,R.STRUCTURAL),
                             (incubation,R.CONDITION)),(primed,),source=guide)
    rt = g.input('first_cdna_stock','TruSeq v2 first-strand RT activity',K.CATALYST)
    current = g.product('first_cdna_product','Representative first-strand cDNA with RNA template',
                        K.MOLECULAR,inferred=True,source=guide)
    g.react('first_cdna','INFERRED — synthesize first-strand cDNA',S.REVERSE_TRANSCRIPTION,
            ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER), (rt, R.CATALYST)), (current,),
            source=guide)
    current=op(g,'second_cdna',current,'INFERRED — prepare double-stranded cDNA',
               S.EXTENSION,reagent='TruSeq v2 second-strand enzyme mixture',catalyst=True,
               product='Representative double-stranded cDNA before library finishing')
    lib = finish_library(g, current)
    dna_qc_source = 'Published eLife v1, Methods Part III, JATS line 536'
    qa = g.product('dna_qa', 'Indexed DNA library aliquot for quality control', K.QC,
                   state=lib.state, inferred=lib.inferred)
    stock = g.product('post_qa_library', 'Indexed library stock after analytical allocation',
                      K.LIBRARY, state=lib.state, inferred=True)
    g.react('dna_qa_allocate', 'Allocate indexed DNA for library quality control',
            S.SPLIT, ((lib, R.TEMPLATE),), (qa, stock), source=dna_qc_source)
    dna_qc = g.input('dna_qa_instrument', 'Agilent 2100 Bioanalyzer DNA High Sensitivity kit',
                     K.CONDITION, source=dna_qc_source)
    result = g.product('dna_qa_result', 'Analyzed library aliquot', K.QC, state=qa.state)
    concentration = g.product('indexed_concentration', 'Measured indexed-library concentration',
                              K.CONDITION)
    g.react('dna_qa_measure', 'Measure library concentration and check quality',
            S.GENERIC, ((qa, R.TEMPLATE), (dna_qc, R.CONDITION)), (result, concentration),
            source=dna_qc_source, changes_molecule=False)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material outside the sequencing pool.'))
    g.declare_reviewed_scope((dna_qc.id, 'dna_qa_measure'), dna_qc_source)
    selected=g.product('pool_aliquot','Sourcechosenlibrarycontribution forequimolarpool; volume/massunassigned',K.LIBRARY, state=stock.state, inferred=True)
    remainder=g.product('library_remainder','Untransferredindexedlibrarystock; amount/presence/fateunassigned',K.LIBRARY, state=stock.state, inferred=True)
    g.react('pool_allocate', 'Allocate the selected equimolar library contribution', S.SPLIT,
            ((stock, R.TEMPLATE), (concentration, R.CONDITION)), (selected, remainder),
            changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Library stock outside the pool.'))
    others=g.input('other_libraries','Actualselectedcontributionsfromothersourceseparatelypreparedindexedlibraries; equimolar<=10perpool, upstreamstocksunassembled',K.LIBRARY)
    acquisition_source = 'Published eLife v1, Methods Part III, line 540'
    pool = g.product('pool', 'Equimolar indexed library pool', K.LIBRARY, state=selected.state,
                     inferred=True)
    g.react('pool_libraries', 'Pool indexed libraries equimolarly',
            S.POOL, ((selected, R.TEMPLATE), (others, R.TEMPLATE)), (pool,),
            changes_molecule=False, source=acquisition_source)
    lane = g.input('rapid_run_lanes', 'Two HiSeq 2500 flow-cell lanes in rapid mode',
                   K.CONDITION, source=acquisition_source)
    loaded = g.product('loaded_pool', 'Indexed pool for the two-lane HiSeq 2500 rapid run',
                       K.LIBRARY, state=pool.state, inferred=True)
    g.react('loading_allocate', 'Transfer the indexed pool to the two-lane rapid run',
            S.GENERIC, ((pool, R.TEMPLATE), (lane, R.CONDITION)), (loaded,),
            changes_molecule=False, source=acquisition_source)
    reference = Construct(loaded.state.strands['top'].segs,
                          name='Representative intervals of the submitted pool')
    primers = tuple(sp.TRUSEQ[key] for key in ('R1', 'I1', 'R2'))
    g.sequence(loaded,SequencingPlan(library=reference, primers=primers,
        acquired_roles=('Read 1','Read 2','Index 1 (i7)'),
        read_lengths={'Read 1':50,'Read 2':50},
        limitation='Study HiSeq 2500 rapid paired-end 50 with index acquisition. The kit has a six-base sample index. '
                   'The number of index cycles and the study index member remain open.'))
    g.annotate(SourceDiscrepancy(
        'loaded_pool', 'Sequencing instrument differs between the Methods and the archive',
        (SourceClaim('Published Methods Part III (PMC5730372)', 'Paired 50-base reads on a HiSeq 2500 in rapid mode, followed by indexing.'),
         SourceClaim('GEO GSE106493 / SRA SRX3359948 and the replicate-1 runs SRR6253025–6 and SRR6253019–20',
                     'Illumina HiSeq 2000, two fixed 50-base reads per spot.')),
        model_choice='The page uses the Methods acquisition (paired 50-base reads plus index).',
        evidence='Both records agree on paired 50-base biological reads; only the instrument name differs.',
        uncertainty='Which instrument produced each deposited run, and the number of index cycles.'))
    g.declare_reviewed_scope(('cells','bp_stock','bp_conditions','bp','protein_label_stock','protein_label_conditions','protein_label','remove_label_medium_condition','remove_label_medium','radical_quench_stock','radical_quench_conditions','radical_quench','remove_quench_condition','remove_quench','crosslink_stock','crosslink_conditions','crosslink','remove_first_crosslink_condition','remove_first_crosslink','crosslink_second_stock','crosslink_second_conditions','crosslink_second','glycine_stock','glycine_conditions','glycine','harvest_condition','harvest','lyse_stock','lyse','shear_lysate_stock','shear_lysate','clarify_condition','clarify','dilute_stock','dilute','split','beads','capture','proteolyze_stock','proteolyze','rna_clean1_condition','rna_clean1','dnase_stock','dnase','rna_clean2_condition','rna_clean2','rna_qa_allocate','ribo_input_allocate','ribo_mix_stock','ribo_hybridization_conditions','ribo_mix','ribo_beads','ribo_capture_conditions','ribo_partition','ribo_cleanup_condition','ribo_cleanup','epf_mix','epf_elution','describe_epf','rfp_incubation','rfp_fragment','rfp_prime','first_cdna_stock','first_cdna','second_cdna_stock','second_cdna','dna_qa_allocate','pool_allocate','other_libraries','pool_libraries','rapid_run_lanes','loading_allocate'),SOURCE)
    g.declare_reviewed_scope(('post_qa_library', 'pool_aliquot', 'loaded_pool'),
                             'Published Methods Part III; indexed RNA libraries feed analytical QA, '
                             'equimolar pooling and PE50 followed by index acquisition.')
    g.add_source_item(SourceItem(
        'pending_library', 'Native TruSeq v2 stock assignments and acquisition geometry',
        'Published Methods Part III supplies the Ribo-Zero Gold retained supernatant, '
        'TruSeq v2 handoff at Incubate RFP, and HiSeq 2500 paired 50-cycle acquisition '
        'followed by indexing. The reviewed TruSeq v2 Rev. F guide and Illumina adapter '
        'table support the representative ligation and sequencing contacts. Actual '
        'study adapter/index members, native occupied contacts and the index recipe remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending_library', 'modelled', 'loaded_pool',
        reason='Reviewed 2026-12-20 under the standard-vendor-chemistry rule: the TruSeq RNA v2 '
               'adapters, PCR cocktail roles and sequencing primers are standard Illumina chemistry, '
               'drawn as inferred from Illumina Adapter Sequences v00 (index 13 row checked) with '
               'the study kit RS-122-2001 named. The per-sample index member stays a placeholder.'))
    return g

def render_page():
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page, SequencingReadout, SourceRead

    title = 'APEX-RIP'
    graph = protocol_graph()
    graph.require_publishable()
    plan = graph.sequencing['loaded_pool']
    index_primer = sp.TRUSEQ['I1']
    index_span, = sp.feature_spans(plan.library, (index_primer,), {index_primer.role: 6})
    if (index_span.feature.id, index_span.cycle_start, index_span.cycle_end) != ('apex_rip.i7', 1, 6):
        raise ValueError('The TruSeq index contact must lead into the six-base sample index')
    start = graph.materials['tail_ends_product']
    route = Workflow(MolecularState('Recovered dA-tailed cDNA (after rRNA capture, cDNA synthesis and end repair)',
                                    tuple(start.state.rows())), track_graph=False)
    for endpoint, action, caption in (
        ('adapted_cdna', 'Join the library adapters to the cDNA',
         'INFERRED — the 3′ dT of each standard TruSeq adapter meets the 3′ dA of the cDNA. '
         'The window shows the paired adapter stems; the forked arms lie outside.'),
        ('loaded_pool', 'Enrich and pool indexed DNA',
         'INFERRED — PCR copies the full adapter arms, including P5, P7 and the sample index, onto '
         'both ends. The study index member is unassigned.'),
    ):
        route.react(action, graph.materials[endpoint].state.rows(), name=action, note=caption)
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>Proximity biotinylation by organelle-targeted APEX2 labels nearby proteins; formaldehyde '
        'crosslinks them to RNA, and streptavidin recovers the crosslinked RNA for an RNA-seq library. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.7554/eLife.29224">Kaewsapsak et al. 2017, eLife</a></p>',
        caveat_html(),
        AnnotationSlot.INTRO,
        '<h2>Adapt and enrich the recovered cDNA</h2>',
        '<p>After rRNA probe capture, the RNA-containing supernatant is copied into double-stranded '
        'cDNA with the TruSeq RNA v2 kit. The open route follows one cDNA through adapter ligation '
        'and enrichment into the sequencing pool.</p>',
        workflow_panel(route),
        '<details><summary>Full host-cell RNA preparation and separate quality checks</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_pool')), '</details>',
        SequencingReadout(
            'loaded_pool',
            caption='INFERRED — standard TruSeq v2 library with read and index primer contacts.',
            note='Each read covers 50 bases from one end of an RNA-derived cDNA fragment. '
                 'Aligned reads support transcript abundance and enrichment comparisons; the index '
                 'identifies the sample.',
            reads=(SourceRead('Read 1', 50, 'One end of an RNA-derived cDNA fragment', 'include'),
                   SourceRead('Read 2', 50, 'Opposite end of the same fragment', 'include'),
                   SourceRead('Index 1 (i7)', 'unassigned', 'Sample index', 'demultiplex'))),
        AnnotationSlot.AFTER_WORKFLOW,
        '<p class="research-notes"><a href="01_apex_rip.html">Research notes</a></p></main>',
    ))


def caveat_html():
    from page import info
    return info('INFERRED — the library adapters, PCR primers and sequencing primers are standard '
                'Illumina TruSeq RNA v2 chemistry (kit RS-122-2001 named in the Methods), drawn from '
                'Illumina adapter documentation. The study index member and index-cycle count are unassigned.')


def selftest():
    from checks import Check
    c=Check();x=CrosslinkedRNP('rna1',frozenset({'p1','p2'}),frozenset({'p1'}),frozenset({'p1'}));p=x.proteolyzed()
    c('selected protein-label/crosslink path can recover linked RNA',x.selected_capture_path(),True)
    c('uncrosslinked labeled protein does not supply declared RNAcapture path',replace(x,crosslinked_proteins=frozenset({'p2'})).selected_capture_path(),False)
    c('protein digestion preserves RNAidentity',p['rna_id'],'rna1')
    c('proteinborne biotin is not silently transferred onto RNA',p['direct_rna_biotinylation'],False)
    c('peptide/remnantfates remain possible after proteolysis',p['possible_peptide_remnants'],True)
    c('selected route is publishable',protocol_graph().publication_problems(),[]);c('Freshcrosslinkdose follows firstsolutionremoval',protocol_graph().steps['crosslink_second'].inputs[0].material,'remove_first_crosslink_kept');c('Pool consumesselectedaliquotnotwholelibrary',protocol_graph().steps['pool_libraries'].inputs[0].material,'pool_aliquot');c.report()
if __name__=='__main__':selftest()
