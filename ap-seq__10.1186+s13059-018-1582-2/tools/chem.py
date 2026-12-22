"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (feature, revcomp, Construct, MolecularState, Scene, Segment, Workflow, complement_segments, panel,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import AnnotationSlot, SourceClaim, SourceCoverage, SourceDiscrepancy, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from endprep import dA_tailed_scene, ligation_product_scene, repair_and_dA_tail
from page import head, info
from illumina import P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ2
import seqprimers as sp

GENOMIC_UPSTREAM = Segment("Genomic flank upstream of the lesion", "XXXX", placeholder=True)
GENOMIC_DOWNSTREAM = Segment("Genomic flank downstream of the lesion", "XXXX", placeholder=True)
UNASSIGNED_REPAIRED_SITE = Segment("Former lesion interval with chemistry unassigned",
                                   "X", placeholder=True, inferred=True)
REPAIR_REGION = (GENOMIC_UPSTREAM, UNASSIGNED_REPAIRED_SITE, GENOMIC_DOWNSTREAM)

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    from protocol_views import assemble_page, SequencingReadout, SourceRead

    g = protocol_graph()
    g.require_publishable()
    start = g.materials['direct_dna']
    damage = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('direct_tagged', 'Attach biotin to DNA damage before fragmentation',
         'ARP forms an oxime with aldehydes at intact AP sites and beta-elimination products.'),
        ('direct_fragmented', 'Shear the tagged DNA and reserve the matched input',
         'The saved input and remaining enrichment stock both carry DNA from the same tagged preparation.'),
        ('direct_captured', 'Select biotin-tagged fragments with streptavidin',
         'The selected duplex is shown with its attached chemical label. Enrichment is measured relative to input.'),
        ('direct_recombined', 'Recombine the recovered soluble and bead-associated material after PreCR',
         'The retained library input includes both fractions. The exact fate of the AP adduct after treatment is open.'),
        ('direct_end_prepared', 'Prepare repaired DNA ends for adapter ligation',
         'The KK8504 end-repair and A-tailing step adds opposed 3′ dA ends to the repaired duplex.'),
    ):
        output = g.materials[key]
        rows = output.state.rows() if hasattr(output.state, 'rows') else output.state
        damage.react(action, rows, name=action, note=note)
    prepared = g.materials['direct_end_prepared']
    route = Workflow(MolecularState('End-prepared DNA from the recombined DirectAP pulldown',
                                    tuple(prepared.state.rows())), track_graph=False)
    for key, action, note in (
        ('direct_adapted', 'Join the adapters to the dA-tailed DNA',
         'INFERRED — each adapter 3′ dT meets a DNA 3′ dA. The window shows the paired adapter stems.'),
        ('direct_submitted', 'Finish the library for paired-end sequencing',
         'INFERRED — the finished library carries the standard P5/Read 1 and Read 2/P7 arms. '
         'Whether PCR was used and any sample index are unassigned.'),
    ):
        route.react(action, g.materials[key].state.rows(), name=action, note=note)
    reads = tuple(SourceRead(role, 125, 'One end of a genomic fragment. Aligned pairs support regional '
                             'coverage of the enriched and matched input libraries.', 'include')
                  for role in ('Read 1', 'Read 2'))
    parts = [head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + html.escape(TITLE) + '</h1>',
             '<p>AP-seq tags abasic (AP) sites in genomic DNA with a biotinylated aldehyde-reactive probe '
             '(ARP) before shearing, captures the tagged fragments on streptavidin and measures regional '
             'damage enrichment relative to a matched, tagged input library. '
             '<a href="#sequencing-readout">Sequencing readout</a></p>',
             '<p><a href="https://doi.org/10.1186/s13059-018-1582-2">Poetsch et al. 2018, Genome Biology</a></p>',
             info('INFERRED — the study names the KAPA Hyper Prep kit (KK8504) but not its adapters. '
                  'Standard HiSeq paired-end sequencing requires the Illumina P5/Read 1 and Read 2/P7 '
                  'interface, drawn here as the TruSeq-family interval. The adapter vendor, any sample '
                  'index and the optional amplification are unassigned.'),
             AnnotationSlot.INTRO,
             '<details><summary>Damage tagging, capture and PreCR repair (DirectAP)</summary>',
             workflow_panel(damage), '</details>',
             '<h2>From the recovered DirectAP DNA to the paired-end library</h2>',
             '<p>After ARP tagging, shearing, streptavidin capture and PreCR repair, the supernatant '
             'and bead fractions are recombined and the whole pool enters KAPA Hyper library preparation.</p>',
             workflow_panel(route)]
    for label, terminal in PREVIEWS:
        parts.extend(['<details><summary>' + html.escape(
            'Full DirectAP enriched preparation' if terminal == 'direct_submitted' else label) + '</summary>',
            workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>'])
    parts.extend([
        SequencingReadout('direct_submitted', reads=reads,
                          caption='INFERRED — TruSeq-family library interval with standard read primer contacts.',
                          note='Read pairs are aligned jointly to hg19 with Bowtie2; pairs separated by more '
                               'than 1 kb are excluded. The enriched and matched input libraries share this '
                               'structure.'),
        '<details><summary>Synthetic guanine pulldown control</summary>',
        panel(guanine_control_duplex().rows(), caption='Annealed control from Supplementary Table S1'),
        '</details>',
        '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p></main>'])
    return assemble_page(g, parts)

PAGE_FILE='ap-seq.html'
KAPA_GUIDE = ('KAPA Hyper Prep Kit Technical Data Sheet KR0961 v5.16 (June 2016), '
              'pp. 1–2 and Library Construction Protocol §§1–2')
KAPA_CLEANUP_GUIDE = 'KAPA Hyper Prep KR0961 v5.16, pp. 11–12, Step 3'
TITLE='AP-seq — ARP tagging before shearing and recombined PreCR fractions'
NOTES='01_ap-seq.html'
PREVIEWS=(
    ('DirectAP enriched preparation','direct_submitted'),
    ('DirectAP matched tagged input','direct_input_submitted'),
    ('OGG1-AP enriched preparation','ogg_submitted'),
    ('OGG1-AP matched tagged input','ogg_input_submitted'),
    ('Prepare affinity reagent','washed_beads'),
)
@dataclass(frozen=True)
class DamageHistory:
    stage:str
    ogg1_exposed:bool=False
    def __post_init__(self):
        if self.stage not in {'input','ogg1_products','tagged','fragmented','captured','precr_unknown','library'}:
            raise ValueError('unknown AP-seq preparation stage')
    def rows(self):
        sc=Scene()
        if self.stage=='library':
            sc.strand('library',[role('source unassembled KAPA end'),role('genomic sequence from selected/input preparation'),role('opposite original kit end')],label='source library roles')
            sc.strand('carryover',[role('possible background/template-derived material; exact preparation purity unassigned')],label='other possible physical classes')
        elif self.stage=='precr_unknown':
            sc = Scene.duplex(REPAIR_REGION, label='Representative retained PreCR-treated duplex')
            sc.note('top', 'The genomic flanks remain. Base replacement, the residual tag and '
                           'end chemistry at the original lesion interval are unassigned.')
            sc.strand('other',[role('possible repair/ARP-associated products; exact chemistry and fractionation unassigned')],label='physical reaction products, not assumed destroyed')
        else:
            tagged=self.stage in {'tagged','fragmented','captured'}
            site = Segment('Intact abasic sugar', 'X', placeholder=True)
            parts = (GENOMIC_UPSTREAM, site, GENOMIC_DOWNSTREAM)
            sc.strand('ap', parts, label='Representative intact AP-site duplex')
            opposite = complement_segments(parts)
            sc.anneal('ap_opposite', opposite, to='ap',
                      pair=(opposite[-1].name, GENOMIC_UPSTREAM.name), unpaired=(opposite[1].name,),
                      label='Opposite genomic strand; base identity unassigned')
            mark = 'ARP–biotin oxime' if tagged else 'Reactive AP aldehyde'
            if self.stage == 'captured':
                mark += ' retained by streptavidin'
            sc.mark('ap', site.name, mark)
            sc.strand('be',[role('AP beta-elimination intermediate DNA'+(';covalent ARP-biotin conjugate' if tagged else ';reactive carbonyl class'))],label='AP beta-elimination class')
            sc.strand('other',[role('other genomic DNA; complete lesion/selection distribution unassigned')],label='other DNA remains a physical population')
            if self.stage=='ogg1_products':sc.strand('products',[role('independent OGG1 reaction products; retained until source purification')],label='glycosylase reaction products')
        if self.ogg1_exposed:sc.note('library' if self.stage=='library' else 'top' if self.stage=='precr_unknown' else 'ap','OGG1 pretreatment recorded; residual8-oxoG/AP/other end-product fractions unassigned. NativeAP is not subtracted away.')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Published PMC6284305 Methods171–183,source directAP andOGG1-AP branches; publisherFigureS1 chemical classes')
    capture_source = "Published AP-seq, DNA extraction and AP-Seq, PMC6284305 Methods line 177"
    raw = g.input('raw_beads', 'MyOne streptavidin Dynabeads, source 120 µL stock for sample allocation', K.MOLECULAR)
    buffer = g.input('bead_buffer', '1 M NaCl in TE', K.CONDITION)
    prewashed = g.product('prewashed_beads', 'Streptavidin beads after three washes', K.MOLECULAR)
    bead_waste = g.product('bead_waste', 'Removed bead prewash liquid', K.WASTE)
    g.react('wash_beads', 'Wash the streptavidin beads before DNA addition', S.CLEANUP,
            ((raw, R.TEMPLATE), (buffer, R.CONDITION)),
            (prewashed, bead_waste), source=capture_source)
    g.discard(bead_waste, 'Removed before genomic DNA is added.')
    binding_buffer = g.input('bead_binding_buffer', '2 M NaCl in TE', K.CONDITION)
    beads = g.product('washed_beads', 'Washed bead stock suspended in binding buffer', K.MOLECULAR)
    g.react('resuspend_capture_beads', 'Suspend the prewashed beads in binding buffer',
            S.GENERIC, ((prewashed, R.TEMPLATE), (binding_buffer, R.CONDITION)),
            (beads,), changes_molecule=False, source=capture_source)
    capture_beads = {
        branch: g.product(branch + '_bead_aliquot', 'Prepared bead aliquot for ' + label,
                          K.SELECTION, source=capture_source)
        for branch, label in (('direct', 'DirectAP'), ('ogg', 'OGG1-AP'))
    }
    other_beads = g.product('other_bead_aliquots', 'Other sample bead aliquots or unassigned stock',
                            K.MOLECULAR, source=capture_source)
    g.react('allocate_capture_beads', 'Allocate aliquots from the prepared capture-bead stock',
            S.SPLIT, ((beads, R.TEMPLATE),), (*capture_beads.values(), other_beads),
            changes_molecule=False, source=capture_source)
    g.mark_terminal(Terminal(other_beads.id, Disposition.UNRESOLVED,
                             'Other allocations and residual prepared stock remain outside the selected two routes.'))
    recovery_buffer = g.input('capture_recovery_te', 'TE buffer for the DNA-bound bead suspension',
                              K.CONDITION)
    arp=g.input('arp','Aldehyde Reactive Probe with biotin',K.MOLECULAR)
    arp_condition=g.input('arp_condition','Source ARP tagging in PBS; exact branch scaling unassigned',K.CONDITION)
    end_mix = g.input('kapa_end_mix', 'KAPA KK8504 End Repair & A-Tailing enzyme mix',
                      K.CATALYST, source=KAPA_GUIDE)
    end_buffer = g.input('kapa_end_buffer', 'KK8504 End Repair & A-Tailing Buffer',
                         K.CONDITION, source=KAPA_GUIDE, inferred=True)
    kit=g.input('kapa','remaining KAPA KK8504 library preparation; study oligos unassigned',K.CONDITION)
    ligase = g.input('kapa_ligase', 'DNA ligase in the KK8504 adapter-ligation stage',
                     K.CATALYST, source=KAPA_GUIDE)
    ligation_buffer = g.input('kapa_ligation_buffer', 'Separate KK8504 Ligation Buffer stock',
                                  K.CONDITION, source=KAPA_GUIDE)
    reviewed=['raw_beads','bead_buffer','wash_beads','arp','arp_condition','kapa','kapa_end_mix',
              'kapa_ligase', 'kapa_ligation_buffer', end_buffer.id]
    for prefix,exposed in [('direct',False),('ogg',True)]:
        extraction_source = 'Published Methods, AP-site colorimetry and AP-Seq, PMC6284305 JATS line 173'
        sample = g.input(prefix + '_sample', 'Independent source sample for ' + ('OGG1-AP' if exposed else 'direct AP'),
                         K.MOLECULAR, primary=True, source=extraction_source)
        extraction = g.input(prefix + '_extraction_kit', 'Qiagen Blood and Tissue Kit 69506',
                             K.SELECTION, source=extraction_source)
        dna = g.product(prefix + '_dna', 'Recovered genomic DNA kept on ice', K.MOLECULAR,
                        state=DamageHistory('input'), source=extraction_source)
        remainder = g.product(prefix + '_extraction_remainder', 'Source extraction remainder',
                              K.MOLECULAR, source=extraction_source)
        g.react(prefix + '_extract', 'Recover genomic DNA before branch-specific treatment',
                S.CLEANUP, ((sample,R.TEMPLATE),(extraction,R.SELECTION)), (dna,remainder),
                source=extraction_source)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The study continues with recovered DNA. Remainder handling is unspecified.'))
        g.declare_reviewed_scope((sample.id, extraction.id, prefix + '_extract'), extraction_source)
        current=dna
        if exposed:
            ogg_source = 'Published Methods, OGG1 enrichment, PMC6284305 JATS line 179'
            ogg = g.input('ogg_enzyme', 'Recombinant OGG1, NEB M0241L, 0.1 μg per μg DNA',
                          K.CATALYST, source=ogg_source)
            bsa = g.input('ogg_bsa', 'Bovine serum albumin added to the OGG1 reaction',
                          K.MOLECULAR, source=ogg_source)
            buffer_2 = g.input('ogg_buffer', 'NEB buffer 2; 37 °C for one hour',
                               K.CONDITION, source=ogg_source)
            treated=g.product('ogg_treated','OGG1-treated genomicDNA and reaction products',K.MOLECULAR,state=DamageHistory('ogg1_products',True))
            g.react('ogg_digest', 'Treat genomic DNA with OGG1 before ARP labeling',
                    S.DIGESTION, ((dna, R.TEMPLATE), (ogg, R.CATALYST),
                                  (bsa, R.STRUCTURAL), (buffer_2, R.CONDITION)),
                    (treated,), source=ogg_source)
            g.declare_reviewed_scope((bsa.id, buffer_2.id), ogg_source)
            current=cleanup(g,'ogg_clean','Source AMPure cleanup after OGG1 treatment',treated,DamageHistory('input',True))
            reviewed.extend(('ogg_enzyme','ogg_digest','ogg_clean_condition','ogg_clean_step'))
        tagged=g.product(prefix+'_tagged','source ARP-biotin conjugated genomicDNA classes',K.MOLECULAR,state=DamageHistory('tagged',exposed))
        g.react(prefix+'_tag','ARP tags AP aldehydes and AP beta-elimination carbonyls BEFORE shearing',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(arp,R.STRUCTURAL),(arp_condition,R.CONDITION)),(tagged,))
        clean=cleanup(g,prefix+'_tag_clean','1.8xAMPure/two70%ethanol washes; do not dry beads',tagged,tagged.state)
        covaris=g.input(prefix+'_covaris','source Covaris in130µL,mean300bp',K.CONDITION)
        fragmented=g.product(prefix+'_fragmented','source tagged DNA fragments',K.MOLECULAR,state=DamageHistory('fragmented',exposed))
        g.react(prefix+'_shear','Fragment only after tagging and cleanup',S.FRAGMENTATION,((clean,R.TEMPLATE),(covaris,R.CONDITION)),(fragmented,))
        allocation=g.input(prefix+'_allocation','Reserve30µL/130µL matched input; remainingDNA for capture',K.CONDITION)
        input_dna=g.product(prefix+'_input','matched tagged/fragmented inputDNA',K.MOLECULAR,state=fragmented.state)
        enrich=g.product(prefix+'_enrich','remaining taggedDNA for enrichment',K.MOLECULAR,state=fragmented.state)
        g.react(prefix+'_split','Allocate source matched tagged input and capture preparation',S.SPLIT,((fragmented,R.TEMPLATE),(allocation,R.CONDITION)),(input_dna,enrich))
        capture_cond=g.input(prefix+'_capture_condition','source10h rotation room temperature',K.CONDITION)
        captured=g.product(prefix+'_captured','source bead-associated enriched DNA population',K.MOLECULAR,state=DamageHistory('captured',exposed))
        flow=g.product(prefix+'_flow','physically removed capture supernatant',K.WASTE)
        g.react(prefix+'_capture','Capture ARP-biotin DNA with prewashed beads',S.AFFINITY_CAPTURE,((enrich,R.TEMPLATE),(capture_beads[prefix],R.SELECTION),(capture_cond,R.CONDITION)),(captured,flow));g.discard(flow,'Source capture separation; no complete purity/specificity asserted.')
        washed = g.product(prefix + '_capture_wash', 'Washed DNA-bound beads',
                           K.MOLECULAR, state=captured.state)
        wash_waste = g.product(prefix + '_capture_wash_waste', 'Removed bead washes', K.WASTE)
        g.react(prefix + '_capture_wash_step', 'Wash captured DNA beads three times in salt buffer',
                S.CLEANUP, ((captured, R.TEMPLATE), (buffer, R.CONDITION)),
                (washed, wash_waste), source=capture_source)
        g.discard(wash_waste, 'Removed while captured DNA remains associated with the beads.')
        selected = g.product(prefix + '_capture_suspension', 'Captured DNA beads suspended in TE',
                             K.MOLECULAR, state=washed.state)
        g.react(prefix + '_resuspend_captured', 'Resuspend washed DNA-bound beads in TE',
                S.GENERIC, ((washed, R.TEMPLATE), (recovery_buffer, R.CONDITION)),
                (selected,), changes_molecule=False, source=capture_source)
        g.declare_reviewed_scope((prefix + '_capture_wash_step', prefix + '_resuspend_captured'),
                                 capture_source)
        precr_source = ('NEB M0309 kit inventory and Standard Reaction Protocol; '
                        'study formulation unassigned')
        repair_source = 'Poetsch et al., Published Methods, Library preparation and sequencing'
        def repair_precr(key, template, label):
            enzyme = g.input(key + '_precr', 'PreCR M0309L repair enzyme contribution',
                             K.CATALYST, source=repair_source)
            nad = g.input(key + '_precr_nad', 'Reference NAD⁺ contribution',
                          K.MOLECULAR, inferred=True, source=precr_source)
            nucleotides = g.input(key + '_precr_nts', 'Reference separately supplied dNTPs',
                                  K.MOLECULAR, inferred=True, source=precr_source)
            conditions = g.input(key + '_precr_buffer', 'Reference ThermoPol contribution',
                                 K.CONDITION, inferred=True, source=precr_source)
            out = g.product(key + '_repaired', 'PreCR-treated preparation for the indicated branch',
                            K.MOLECULAR, state=DamageHistory('precr_unknown', exposed))
            g.react(key + '_repair', label, S.CHEMICAL_CONVERSION,
                    ((template, R.TEMPLATE), (enzyme, R.CATALYST), (nad, R.STRUCTURAL),
                     (nucleotides, R.STRUCTURAL), (conditions, R.CONDITION)),
                    (out,), source=repair_source)
            g.declare_reviewed_scope((enzyme.id, key + '_repair'), repair_source)
            g.declare_reviewed_scope((nad.id, nucleotides.id, conditions.id), precr_source)
            return out

        repaired = repair_precr(prefix, selected, 'Treat the complete pulldown suspension with PreCR')
        history = ' after OGG1 pretreatment' if exposed else ' from the direct AP route'
        soluble_state = Scene.duplex(REPAIR_REGION, label='Retained soluble PreCR duplex' + history)
        soluble_state.note('top', 'Representative contiguous genomic interval. The study '
                                  'does not establish the residual AP tag or base at its site.')
        bound_state = mixture((
            'PreCR pulldown bead fraction' + history,
            (role('Bead-associated material with possible retained DNA; occupancy unassigned'),),
        ))
        soluble = g.product(prefix + '_repair_soluble', 'Soluble PreCR-treated pulldown DNA',
                            K.MOLECULAR, state=soluble_state)
        bound = g.product(prefix + '_repair_bound', 'Retained bead-associated material',
                          K.MOLECULAR, state=bound_state)
        g.react(prefix + '_separate_repair', 'Separate the supernatant for purification and retain the beads',
                S.SPLIT, ((repaired, R.TEMPLATE),), (soluble, bound), changes_molecule=False)
        purified=cleanup(g,prefix+'_soluble_clean','AMPure purification of pulldown supernatant',soluble,soluble.state)
        recombined=g.product(prefix+'_recombined','purified soluble pulldownDNA recombined with source beads',K.MOLECULAR,state=tuple(purified.state.rows()) + tuple(bound.state.rows()))
        g.react(prefix+'_recombine','Recombine recovered supernatantDNA with bead-associated material',S.POOL,((purified,R.TEMPLATE),(bound,R.TEMPLATE)),(recombined,))
        repaired_input = repair_precr(prefix + '_input', input_dna,
                                      'Treat the matched tagged input with a separate PreCR addition')
        clean_input=cleanup(g,prefix+'_input_clean','AMPure purification of PreCR-treated input',repaired_input,repaired_input.state)
        for suffix,x in [('',recombined),('_input',clean_input)]:
            branch = prefix + suffix
            insert = Construct(REPAIR_REGION)
            tail_state = dA_tailed_scene(repair_and_dA_tail(insert, inferred=True),
                                         label='Representative KK8504 end-prepared duplex')
            prepared = g.product(branch + '_end_prepared', 'End-repaired, 5′-phosphorylated and 3′-dA-tailed DNA',
                                 K.MOLECULAR, state=tail_state, inferred=True, source=KAPA_GUIDE)
            g.react(branch + '_end_prep', 'INFERRED — KK8504 combined end repair and A-tailing',
                    S.END_REPAIR, ((x, R.TEMPLATE), (end_mix, R.CATALYST), (end_buffer, R.CONDITION)),
                    (prepared,), source=KAPA_GUIDE)
            geometry = reported_adapter_end(
                'Representative adapter proximal strand', kind='cohesive', polarity='3-prime',
                terminal_sequence='T', inferred=True, substrate_scenes=(prepared.state,),
                statement='KR0961 specifies a 3′ dTMP overhang on compatible duplex adapters. '
                          'The study-supplied adapter body and stock identity remain open. The product shows the guide-compatible local contact.')
            adapter = g.input(branch + '_adapter', 'Separately supplied adapter for this library',
                              K.ADAPTER, state=geometry.scenes[0], inferred=True, source=KAPA_GUIDE)
            # Window on the paired stem of a TruSeq-family forked adapter (inferred).
            adapter_left = Segment('TruSeq-family adapter paired stem', TRUSEQ_P5_FULL[-13:-1],
                                   inferred=True)
            adapter_right = Segment('TruSeq-family adapter paired stem (opposite end)',
                                    revcomp(TRUSEQ_READ2)[1:13], inferred=True)
            donor = adapter.state.overhangs[0]
            geometry = replace(geometry,
                               contact_pairs=tuple((donor, end) for end in prepared.state.overhangs))
            d_t = adapter.state.strands[donor.strand].segs[-1]
            *insert_parts, d_a = prepared.state.strands['top'].segs
            local_product = Construct((adapter_left, d_t, *insert_parts, d_a, adapter_right))
            adapted_state = ligation_product_scene(
                local_product, insert_parts[0].name, d_a.name,
                label='INFERRED — guide-compatible sealed dA/dT contacts',
            )
            adapted_state.junction('bottom', d_a.name + "'", insert_parts[-1].name + "'",
                                   'Conditional opposite seal at the right end')
            adapted_state.junction('bottom', d_t.name + "'", adapter_left.name + "'",
                                   'Conditional opposite seal at the left end')
            adapted_state.note('top', 'Window on the paired adapter stems; the forked arms, '
                               'any index and the adapter vendor lie outside or are unassigned.')
            adapted = g.product(branch + '_adapted', 'Representative fragment with guide-compatible local seals',
                                K.MOLECULAR, state=adapted_state, inferred=True, source=KAPA_GUIDE)
            g.react(branch + '_ligation', 'INFERRED — ligate adapters to end-prepared DNA',
                    S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL),
                                 (ligase, R.CATALYST), (ligation_buffer, R.CONDITION)),
                    (adapted,), geometry=geometry, source=KAPA_GUIDE)
            reviewed.extend((branch + '_end_prep', branch + '_adapter', branch + '_ligation'))
            bead_stock = g.input(branch + '_post_ligation_beads',
                                 'KAPA Pure Beads in the guide; actual AP-seq bead stock unresolved',
                                 K.SELECTION, source=KAPA_CLEANUP_GUIDE)
            recovered = g.product(branch + '_post_ligation_library',
                                  'Representative ligation products in the cleared eluate',
                                  K.MOLECULAR, state=adapted.state, inferred=True, source=KAPA_CLEANUP_GUIDE)
            excluded = g.product(branch + '_post_ligation_rejects',
                                 'Excluded fractions of the guide cleanup', K.WASTE)
            g.react(branch + '_post_ligation_cleanup',
                    'INFERRED — elute bead-recovered DNA and transfer the cleared eluate',
                    S.CLEANUP, ((adapted, R.TEMPLATE), (bead_stock, R.SELECTION)),
                    (recovered, excluded), source=KAPA_CLEANUP_GUIDE, changes_molecule=False)
            g.discard(excluded, 'Physical cleanup fractions of this kit reference; native recovery unassigned.')
            g.declare_reviewed_scope((bead_stock.id, branch + '_post_ligation_cleanup'),
                                     KAPA_CLEANUP_GUIDE + '; reference only, native bead stock open.')
            library_state = Scene.duplex([
                Segment('P5 and Read 1 arm', TRUSEQ_P5_FULL[:-13], inferred=True),
                *recovered.state.strands['top'].segs,
                Segment('Read 2 arm', revcomp(TRUSEQ_READ2)[13:], inferred=True),
                Segment('Sample index if present (unassigned)', 'N' * 6, placeholder=True,
                        inferred=True, feature=feature(branch + '.i7', 'sample_index', 'unknown')),
                Segment('P7 arm', P7_RC, inferred=True),
            ], label='INFERRED — TruSeq-family library interval for standard HiSeq paired-end reads')
            library = g.product(
                branch + '_library', 'Library with TruSeq-family adapter arms',
                K.LIBRARY, state=library_state, inferred=True,
            )
            g.react(branch + '_kit', 'INFERRED — library finishing with unresolved amplification choice',
                    S.MAGIC, ((recovered, R.TEMPLATE), (kit, R.CONDITION)), (library,),
                    source=KAPA_GUIDE,
                    reason='KR0961 pp. 10–12 places the optional amplification after bead recovery. '
                           'The PCR-free reference requires adapters that already support cluster amplification '
                           'and sequencing. The amplification reference requires compatible PCR contacts; '
                           'the stock included with KK8504 is for full-length adapters. The study leaves '
                           'the adapter stock and amplification choice open. Both reference routes preserve '
                           'the local ligation contact shown here.')
            acquisition_source = 'Poetsch et al., Library preparation and sequencing, PMC6284305 line 183'
            instrument = g.input(branch + '_hiseq', 'Reported Illumina HiSeq 2000; kit-based assignment open', K.CONDITION,
                                 source=acquisition_source)
            submitted = g.product(branch + '_submitted', library.label + ' submitted for acquisition',
                                  K.LIBRARY, state=library.state)
            submit_id = branch + '_submit'
            g.react(submit_id, 'Submit the prepared library for paired-end acquisition',
                    S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)),
                    (submitted,), changes_molecule=False, source=acquisition_source)
            g.declare_reviewed_scope((instrument.id, submit_id, submitted.id), acquisition_source)
            control_metadata = ''
            if prefix == 'direct':
                control_metadata = (
                    ' GSE121005 assigns untreated AP-seq replicate 3 input to GSM3428222, '
                    'linked to SRA experiment SRX4894884 and HiSeq 2000 run SRR8066541 '
                    'with variable archive reads averaging 100.32 and 100.33 bases.'
                    if suffix else
                    ' GSE121005 assigns untreated AP-seq replicate 3 enrichment to '
                    'GSM3428234, linked to SRA experiment SRX4894896 and HiSeq 2000 run '
                    'SRR8066553 with two variable archive reads averaging 100.28 and 100.23 bases.'
                )
            g.sequence(submitted, SequencingPlan(
                library=Construct(submitted.state.strands['top'].segs, name='TruSeq-family library'),
                primers=tuple(sp.TRUSEQ[key] for key in ('R1', 'I1', 'R2')),
                acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
                read_lengths={'Read 1': 125, 'Read 2': 125},
                limitation='Published Methods state paired 125-base sequencing on HiSeq 2000, first in rapid mode and then in high-output mode. The study combined the resulting data. Methods and GEO name HiSeq 2000, but FC-401-4002 is listed for HiSeq 2500 high-output SBS v4. Library-to-run assignments and exact KAPA library assembly, '
                           'sequencing primer contacts and physical index acquisition remain open.' +
                           control_metadata))
        reviewed.extend(prefix+suffix for suffix in ('_dna','_tag','_tag_clean_condition','_tag_clean_step','_covaris','_shear','_allocation','_split','_capture_condition','_capture','_separate_repair','_soluble_clean_condition','_soluble_clean_step','_recombine','_input_clean_condition','_input_clean_step','_kit','_input_kit'))
    g.declare_reviewed_scope(('bead_binding_buffer', 'resuspend_capture_beads',
                              'allocate_capture_beads', 'capture_recovery_te'),
                             capture_source)
    g.declare_reviewed_scope(reviewed,g.authority)
    g.add_source_item(SourceItem('historical_reagent_and_library_assembly',
        'Historical PreCR reaction details and study-specific KAPA library assembly',
        'Published Methods 181–183 name PreCR M0309L and KAPA KK8504. The KK8504 data sheet supports the '
        'end-preparation and ligation-end geometry. Study-specific adapter molecules, cleanup, optional '
        'amplification, primer contacts and index acquisition remain open.'))
    g.cover_source_item(SourceCoverage(
        'historical_reagent_and_library_assembly', 'modelled', 'direct_submitted',
        reason='Reviewed 2026-12-20. PreCR follows the NEB M0309 standard reaction (study formulation '
               'unassigned). KAPA KR0961 v5.16 gives the end-repair/dA-tail and 3′-dT adapter ligation. '
               'The Methods report standard HiSeq paired-end sequencing with no custom primers, so the '
               'library must carry the standard Illumina P5/Read 1 and Read 2/P7 interface; under the '
               '2026-12-20 vendor-chemistry rule this TruSeq-family interval is drawn as inferred with '
               'the KK8504 kit named. Adapter vendor, index presence/member and the optional '
               'amplification remain unassigned and are labelled on the page.'))
    g.annotate(SourceDiscrepancy(
        'direct_submitted', 'Reported run and archived reads differ',
        (SourceClaim('Published Methods, Library preparation and sequencing (PMC6284305 line 183)',
                     '125-bp paired-end; Illumina HiSeq 2000, rapid then high-output run, catalogue FC-401-4002.'),
         SourceClaim('Illumina HiSeq 2500 high-output kit listing',
                     'FC-401-4002 is the HiSeq 2500 high-output SBS v4 kit, not a HiSeq 2000 kit.'),
         SourceClaim('SRA SRR8066553 and SRR8066541 (GSE121005, untreated replicate 3)',
                     'HiSeq 2000 runs with variable mates averaging about 100 bases.')),
        model_choice='The read table uses the Methods value of 125 cycles per mate.',
        evidence='All records agree on paired-end Illumina reads aligned as pairs to hg19.',
        uncertainty='Which instrument and cycle count produced each deposited run; the archived '
                    'lengths may reflect trimming or a different run.'))
    return g

def guanine_control_duplex():
    """Independent synthetic assay duplex from Supplementary Table S1."""
    forward = Segment('guanine-forward',
                      'GTAAAACGACGGCCAGAGCTTACTCTAGAAGAATTCTCACTCTTTG'
                      'TTTCTCACTGGATCCACAGATATCACACAGTCATAGCTGTTTCCTG')
    reverse = Segment('guanine-reverse',
                      'CAGGAAACAGCTATGACTGTGTGATATCTGTGGATCCAGTGAGAAA'
                      'CAAAGAGTGAGAATTCTTCTAGAGTAAGCTCTGGCCGTCGTTTTAC')
    duplex = Scene()
    duplex.strand('forward', [forward], mod5='P')
    duplex.anneal('reverse', [reverse], to='forward',
                  pair=(reverse.name, forward.name), mod5='P')
    return duplex

def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check, Source, have
    from storage import sources_root

    c=Check();g=protocol_graph()
    for prefix in ('direct','ogg'):
        producer=g.producer_of(prefix+'_fragmented')
        c(prefix+' input allocated only after tagging/shearing',g.steps[prefix+'_split'].inputs[0].material,prefix+'_fragmented')
        c(prefix+' repaired soluble DNA is recombined with retained bead fraction',tuple(p.material for p in g.steps[prefix+'_recombine'].inputs),(prefix+'_soluble_clean',prefix+'_repair_bound'))
    c('Selected route is publishable',g.publication_problems(),[])
    source = Source(sources_root() / HERE.parent.name / 'sra-SRX4894896-full.xml',
                    'Original matched untreated enrichment archive')
    if have(c, source, label='Matched AP-seq archive'):
        experiment = ET.parse(source.path)
        run = experiment.find(".//RUN[@accession='SRR8066553']")
        c('The matched archived mates are variable and shorter on average than the published run',
          (experiment.findtext('.//INSTRUMENT_MODEL'),
           [(r.get('average'), r.get('stdev')) for r in run.findall('Statistics/Read')]),
          ('Illumina HiSeq 2000', [('100.28', '3.91'), ('100.23', '3.85')]))
    matched_input = Source(source.path.with_name('sra-SRX4894884-full.xml'),
                           'Original matched untreated input archive')
    if have(c, matched_input, label='Matched AP-seq input archive'):
        experiment = ET.parse(matched_input.path)
        run = experiment.find(".//RUN[@accession='SRR8066541']")
        c('The separately deposited input is the same untreated replicate with variable mates',
          (experiment.findtext('.//SAMPLE/TITLE'), experiment.findtext('.//INSTRUMENT_MODEL'),
           [(r.get('average'), r.get('stdev')) for r in run.findall('Statistics/Read')]),
          ('03_APseq_control_rep3_input', 'Illumina HiSeq 2000',
           [('100.32', '2.91'), ('100.33', '2.77')]))
    c('PreCR-soluble DNA and both ligated flanks use the same local repair interval',
      (tuple(g.materials['direct_repair_soluble'].state.strands['top'].segs),
       tuple(g.materials['direct_post_ligation_library'].state.strands['top'].segs[2:5])),
      (REPAIR_REGION, REPAIR_REGION))
    c.report()
