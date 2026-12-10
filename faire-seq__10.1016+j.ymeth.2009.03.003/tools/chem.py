"""Source-owned bounded model; no inherited historical library recipe."""
from copy import deepcopy
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, complement_segments
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, SequencingPlan, SourceItem, Terminal, Disposition
from protocol_model import role, molecule
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tail_only, dA_tailed_scene
from illumina import TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('species_' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, x, state, *, library=False):
    condition = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident + '_dna', 'recovered DNA', K.LIBRARY if library else K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically removed fractions', K.WASTE)
    g.react(ident, source, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source-described physical separation; no complete-purity assumption.')
    return out

def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import render_annotations
    import html
    g = protocol_graph()
    terminal = next(iter(g.sequencing))
    plan = g.sequencing[terminal]
    start = g.materials['cleared_production'].state
    route = Workflow(MolecularState('Cleared sonicated human chromatin', tuple(start.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('chloroform_aqueous', 'The aqueous phase enriches the less crosslinked fragments',
         'Repeated extraction carries the aqueous DNA forward. Protein-crosslinked material is preferentially excluded.'),
        ('blunt', 'The recovered genomic fragments acquire blunt phosphorylated ends',
         'The purified aqueous DNA is the library input. End-It supplies blunt duplex ends.'),
        ('tailed', 'Both ends gain 3′ dA overhangs',
         'These are cohesive ends for the dT adapter.'),
        ('ligated', 'INFERRED — the reference T-overhang adapters join the DNA',
         'The study specifies stock 1000521. The compatible vendor oligos define these local junctions.'),
        ('gel_select_dna', 'Selection retains the 125–275 bp ligation products',
         'The size-selected, adapter-bearing fragments feed PCR.'),
        ('first_reference_copy', 'INFERRED — the reverse primer copies the first strand',
         'The inferred primer 2.1 contact includes the former insert dA and supplies the complementary template for primer 1.1.'),
        ('second_reference_copy', 'INFERRED — the paired daughter carries the GAII read entry',
         'Forward-primer copying creates the representative duplex for further PCR and acquisition.'),
    ):
        state = g.materials[key].state
        if isinstance(state, Construct):
            strand = Scene()
            strand.strand('reference daughter', list(state), label='Selected reverse-primer daughter')
            state = strand
        route.react(title, state.rows(), name=title, note=caption)
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p>',
             info(SUMMARY),
             '<h2>Sequencing readout</h2>',
             sp.diagram(plan.library, SEQ_PRIMERS, caption=FINAL_CAPTION),
             sp.read_spec_table(READ_SPECS, plan.limitation),
             '<h2>From the aqueous chromatin fraction to the GAII library</h2>',
             workflow_panel(route),
             '<details><summary>Study preparation and historical kit scope</summary>',
             info(SOURCE), info(CAVEAT), '</details>',
             '<details><summary>Full extraction and library preparation</summary>',
             workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>',
             '<details><summary>Original PCR strands and reference primer placement</summary>']
    parts.append(render_annotations(g, AnnotationSlot.AFTER_WORKFLOW))
    parts.extend([sp.section(plan.library, SEQ_PRIMERS,
                             heading='INFERRED — legacy GAII genomic read primer on the kit reference',
                             intro='The listed primer starts the read inside the representative '
                                   'genomic insert. The study run primer remains unverified.',
                             required_roles=plan.acquired_roles, show_read_content=False),
                  '</details></main>'])
    return '\n'.join(parts)

def selftest():
    g = protocol_graph(); page = render_page()
    assert g.publication_problems(), 'Incomplete source boundary must block finished publication'
    assert 'data-protocol-complete=' not in page, 'Partial preview must not advertise completion'
    print('PASS source-qualified graph and rendering; symbolic kit boundaries remain explicit')

PAGE_FILE = 'faire-seq.html'
TITLE = 'FAIRE-seq — formaldehyde/phenol enrichment with GAII readout'
NOTES = '01_faire-seq.html'
SOURCE = '<a href="https://doi.org/10.1016/j.ymeth.2009.03.003">Giresi and Lieb (2009)</a>; associated accepted manuscript PMC2710428, FAIRE and High-throughput sequencing Methods.'
SUMMARY = 'Recover nucleosome-depleted DNA preferentially in the aqueous phase of crosslinked chromatin, then prepare the source GAII A/T-overhang library.'
CAVEAT = ('Selected branch: human cultured cells and Illumina GAII, using the associated '
          'accepted manuscript. The legacy Illumina Genomic DNA kit supplies the reference '
          'oligo sequences. Assignment to the study lots and occupied contacts remains inferred. '
          'The original one-page cultured-cell protocol remains unavailable in this review.')
OLIGO_SOURCE = ('Illumina, legacy Genomic DNA oligo listing and Preparing Samples for '
                'Sequencing Genomic DNA (11251892 Rev. A, pp. 5–6 and 15)')
ADAPTER_P = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"
REVERSE_PRIMER = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"
INSERT = Segment("FAIRE genomic insert", "X" * 36, placeholder=True)


def adapter_arms():
    return (
        [Segment("dT strand fork", TRUSEQ_READ1[:-13], inferred=True),
         Segment("dT strand stem", TRUSEQ_READ1[-13:-1], inferred=True),
         Segment("adapter dT", TRUSEQ_READ1[-1], inferred=True)],
        [Segment("phosphorylated strand stem", ADAPTER_P[:12], inferred=True),
         Segment("phosphorylated strand fork", ADAPTER_P[12:], inferred=True)],
    )


def adapter_reference():
    long_arm, short_arm = adapter_arms()
    scene = Scene()
    scene.strand("dT strand", long_arm)
    scene.anneal("phosphorylated strand", short_arm, to="dT strand",
                 pair=(short_arm[0].name, long_arm[1].name), mod5="phosphate",
                 unpaired=(short_arm[1].name,))
    scene.ligation_end("dT strand", long_arm[-1].name, kind="cohesive", polarity="3-prime")
    return scene


def forked_reference(recipient=None, donor=None):
    if recipient is None:
        insert, tail = INSERT, Segment("insert 3′ dA", "A")
    else:
        insert, tail = recipient.strands["top"].segs
    if donor is None:
        long_arm, short_arm = adapter_arms()
    else:
        long_arm = donor.strands["dT strand"].segs
        short_arm = donor.strands["phosphorylated strand"].segs
    parts = [*long_arm, insert, tail, *short_arm]
    scene = Scene()
    scene.strand("top", parts, label="INFERRED adapter-ligated FAIRE DNA")
    scene.anneal("bottom", parts, to="top", pair=(insert.name, insert.name),
                 unpaired=(long_arm[0].name, short_arm[1].name), label="")
    for strand in ("top", "bottom"):
        scene.junction(strand, long_arm[-1].name, insert.name)
        scene.junction(strand, tail.name, short_arm[0].name)
    return scene


def pcr_reference(retained=None):
    if retained is None:
        retained = forked_reference()
    strand = Construct(retained.strands["top"].segs, name="Vendor-reference ligated strand")
    reverse = PrimerExtension(
        strand, Construct([Segment("Genomic reverse primer", REVERSE_PRIMER, inferred=True)],
                          name="Genomic reverse primer"),
        len(REVERSE_PRIMER), "The reverse primer pairs across the vendor adapter and adjacent insert dA.")
    forward = PrimerExtension(
        reverse.product("Reference first copy"),
        Construct([Segment("Genomic forward primer", TRUSEQ_P5_FULL, inferred=True)],
                  name="Genomic forward primer"),
        len(TRUSEQ_READ1), "The forward primer pairs with the copied Read 1 arm on the first copy.")
    return reverse, forward


FINAL_CAPTION = 'INFERRED — GAII library from the two checked primer extensions on the vendor reference.'
SEQ_PRIMERS = (
    sp.custom('Read 1', 'Legacy Genomic DNA sequencing primer', TRUSEQ_READ1, OLIGO_SOURCE),
)
READ_SPECS = (sp.read_spec('Read 1', '36 bases reported', 'Genomic end aligned for FAIRE mapping',
                          'include'),)
def chromatin(crosslinked=False, fragmented=False):
    sc = mixture(('genomic DNA', (role('fragmented genomic DNA' if fragmented else 'genomic DNA'),)), ('protein-associated genomic DNA', (role('protein-crosslinked genomic DNA' if crosslinked else 'chromatin-associated DNA'),)))
    sc.note('species_1', 'Source chromatin association; protein crosslinks are labelled, not base-resolved covalent structures.')
    return sc

def protocol_graph():
    g = ProtocolGraph(TITLE, authority='Giresi/Lieb 2009 associated manuscript: cultured human cell FAIRE and GAII sequencing Methods')
    cells = g.input('cells', 'human cultured-cell chromatin', K.MOLECULAR, state=chromatin(), primary=True)
    formal = g.input('formaldehyde', '1% formaldehyde, 5 min at room temperature', K.CONDITION)
    fixed = g.product('fixed', 'fixed chromatin mixture', K.MOLECULAR, state=chromatin(True))
    g.react('fix', 'Formaldehyde fixation of cultured human cells', S.CROSS_LINKING, ((cells, R.TEMPLATE), (formal, R.CONDITION)), (fixed,))
    gly = g.input('glycine', '125 mM glycine, 5 min', K.CONDITION)
    quenched = g.product('quenched', 'quenched fixed cells', K.MOLECULAR, state=chromatin(True))
    g.react('quench', 'Quench fixation', S.QUENCHING, ((fixed, R.TEMPLATE), (gly, R.CONDITION)), (quenched,))
    washed = cleanup(g, 'cell_wash', 'Source collection and two ice-cold PBS washes', quenched, chromatin(True))
    lysis_scope = g.authority + '; Cell lysis and Sonication'
    lysis_buffer = g.input(
        'lysis_buffer', 'Cultured-cell lysis buffer with Triton X-100, SDS, NaCl, Tris-Cl and EDTA',
        K.CONDITION, source=lysis_scope)
    glass_beads = g.input('lysis_beads', 'Glass beads used for mechanical disruption', K.CONDITION)
    lysed = g.product('lysed', 'Disrupted cells and chromatin lysate in the glass-bead tube',
                      K.MOLECULAR, state=chromatin(True))
    g.react('lysis', 'Disrupt the washed cells in lysis buffer with a bead beater',
            S.EXTRACTION, ((washed, R.TEMPLATE), (lysis_buffer, R.CONDITION),
                           (glass_beads, R.CONDITION)), (lysed,), source=lysis_scope)
    drained = g.product('initial_drain', 'First lysate drain in the ice-cooled receiver',
                        K.MOLECULAR, state=lysed.state)
    wet_beads = g.product('wet_lysis_beads', 'Glass beads with remaining lysate after drainage',
                          K.MOLECULAR, state=lysed.state)
    drain_tubes = g.input('cold_drain_receiver', 'Perforated lysis tube and cold lysate receiver',
                          K.CONDITION, source=lysis_scope)
    g.react('drain_lysate', 'Drain the perforated bead tube into the cold receiver',
            S.EXTRACTION, ((lysed, R.TEMPLATE), (drain_tubes, R.CONDITION)), (drained, wet_beads),
            changes_molecule=False, source=lysis_scope)
    rinsed = g.product('flushed_lysate', 'Lysate recovered in the bead flush',
                        K.MOLECULAR, state=wet_beads.state)
    residual = g.product('lysis_bead_remainder', 'Beads and undrained material after the flush',
                         K.WASTE)
    g.react('flush_lysis_beads', 'Recover additional lysate by flushing the bead tube',
            S.EXTRACTION, ((wet_beads, R.TEMPLATE), (lysis_buffer, R.CONDITION)),
            (rinsed, residual), changes_molecule=False, source=lysis_scope,
            reason='The cultured-cell Methods specify a further 500 µL of the same lysis buffer.')
    g.discard(residual, 'Excluded from the drained lysate transferred to sonication.')
    recovered = g.product('recovered_lysate', 'Recovered initial drain and buffer flush for sonication',
                          K.MOLECULAR, state=drained.state)
    g.react('recover_lysate', 'Combine the first lysate drain and subsequent flush',
            S.POOL, ((drained, R.TEMPLATE), (rinsed, R.TEMPLATE)), (recovered,),
            changes_molecule=False, source=lysis_scope)
    sonic = g.input('sonication', 'Bioruptor high: 15 min, 30s on/off, 4C; source alternative kept separate', K.CONDITION)
    tube_rule = g.input('sonication_tube_rule', '300 µL lysate per 1.5 mL tube', K.CONDITION)
    sonication_input = g.product('sonication_input', 'Representative 300 µL lysate tube',
                                 K.MOLECULAR, state=recovered.state)
    tube_peers = g.product('parallel_lysate_tubes', 'Other prepared lysate tubes',
                           K.MOLECULAR, state=recovered.state)
    g.react('allocate_sonication_tubes', 'Dispense the recovered lysate into 300 µL tubes',
            S.SAMPLING, ((recovered, R.TEMPLATE), (tube_rule, R.CONDITION)),
            (sonication_input, tube_peers), changes_molecule=False, source=lysis_scope)
    g.mark_terminal(Terminal(tube_peers.id, Disposition.UNRESOLVED,
        'Parallel aliquots are not followed through this representative tube.'))
    g.declare_reviewed_scope(('sonication_tube_rule', 'allocate_sonication_tubes'), lysis_scope)
    sheared = g.product('sheared', 'Sonicated chromatin before analytical sizing', K.MOLECULAR, state=chromatin(True, True))
    g.react('shear', 'Sonicate fixed chromatin', S.FRAGMENTATION, ((sonication_input, R.TEMPLATE), (sonic, R.CONDITION)), (sheared,))
    cleared = cleanup(g, 'clear', '15000g, 5 min, 4C; transfer supernatant from cellular debris', sheared, sheared.state)
    qc = g.product('sonication_qc', 'Agarose sizing aliquot equivalent to 500 ng total genomic DNA', K.QC,
                   state=cleared.state)
    production = g.product('cleared_production', 'Remaining cleared chromatin for extraction',
                           K.MOLECULAR, state=cleared.state)
    g.react('allocate_sonication_qc', 'Reserve a cleared-lysate aliquot for fragment-size QC',
            S.SPLIT, ((cleared, R.TEMPLATE),), (qc, production), source=lysis_scope)
    gel_conditions = g.input('sonication_qc_gel', '1% agarose gel', K.CONDITION,
                             source=lysis_scope)
    sized = g.product('sonication_qc_measurement', 'Cleared lysate fragment-size profile',
                      K.QC)
    g.react('measure_sonication_qc', 'Check the bulk 100–1,000 bp sonication fragment range',
            S.GENERIC, ((qc, R.TEMPLATE), (gel_conditions, R.CONDITION)), (sized,),
            changes_molecule=False, source=lysis_scope)
    g.mark_terminal(Terminal(sized.id, Disposition.QC, 'Separate analytical sample.'))
    g.declare_reviewed_scope(('lysis_buffer', 'lysis_beads', 'cold_drain_receiver', 'drain_lysate', 'flush_lysis_beads', 'recover_lysate',
                              'allocate_sonication_qc', 'sonication_qc_gel', 'measure_sonication_qc'),
                             lysis_scope)
    fraction_state = mixture(
        ('aqueous DNA', (role('genomic DNA preferentially depleted of nucleosome crosslinks'),)),
        ('RNA carryover', (role('independent RNA species'),)),
    )
    aqueous = production
    extraction_scope = []
    for key, label, composition in (
        ('extract', 'Transfer the aqueous phase after the first extraction',
         'Fresh phenol/chloroform/isoamyl alcohol (25:24:1)'),
        ('extract_again', 'Re-extract the transferred aqueous fraction',
         'Fresh phenol/chloroform/isoamyl alcohol (25:24:1)'),
        ('chloroform', 'Transfer the aqueous phase after the final chloroform extraction',
         'Fresh chloroform/isoamyl alcohol (24:1)'),
    ):
        solvent = g.input(key + '_solvent', composition, K.MOLECULAR)
        spin = g.input(key + '_spin', 'Phase-separation centrifugation', K.CONDITION)
        retained = g.product(key + '_aqueous', 'Transferred aqueous DNA and possible RNA carryover',
                             K.MOLECULAR, state=fraction_state)
        other = g.product(key + '_nonaqueous', 'Interphase and non-recovered fractions', K.WASTE)
        g.react(key, label, S.EXTRACTION, ((aqueous, R.TEMPLATE), (solvent, R.STRUCTURAL),
                                         (spin, R.CONDITION)), (retained, other))
        g.discard(other, 'Outside the transferred aqueous fraction in the selected standard path.')
        aqueous = retained
        extraction_scope.extend((key, solvent.id, spin.id))
    g.declare_reviewed_scope(extraction_scope, g.authority)
    sodium_acetate = g.input('precipitation_salt', 'Sodium acetate, pH 5.2', K.MOLECULAR)
    glycogen = g.input('precipitation_carrier', 'Glycogen carrier', K.MOLECULAR)
    ethanol = g.input('precipitate_condition', '95% ethanol addition and cold incubation', K.CONDITION)
    pellet = g.product('precipitate_dna', 'Pellet from the aqueous FAIRE fraction', K.MOLECULAR,
                       state=aqueous.state)
    precipitation_waste = g.product('precipitate_waste', 'Removed precipitation supernatant', K.WASTE)
    g.react('precipitate', 'Add sodium acetate, glycogen and ethanol, then collect the pellet',
            S.CLEANUP, ((aqueous, R.TEMPLATE), (sodium_acetate, R.STRUCTURAL),
                        (glycogen, R.STRUCTURAL), (ethanol, R.CONDITION)),
            (pellet, precipitation_waste))
    g.discard(precipitation_waste, 'Removed after centrifugation')
    washed_pellet = cleanup(g, 'wash_pellet', 'Wash the pellet with ice-cold 70% ethanol',
                            pellet, pellet.state)
    dryer = g.input('pellet_dryer', 'SpeedVac drying of the washed pellet', K.CONDITION)
    dried_pellet = g.product('dried_faire_pellet', 'Dried precipitate before Tris addition',
                             K.MOLECULAR, state=washed_pellet.state)
    g.react('dry_pellet', 'Remove residual wash solvent in a SpeedVac',
            S.GENERIC, ((washed_pellet, R.TEMPLATE), (dryer, R.CONDITION)),
            (dried_pellet,), changes_molecule=False)
    tris = g.input('redissolve_buffer', '50 µL of 10 mM Tris-HCl, pH 7.5', K.CONDITION)
    recovered = g.product('resuspended_faire', 'Resuspended FAIRE material before RNase A',
                          K.MOLECULAR, state=dried_pellet.state)
    g.react('resuspend_pellet', 'Resuspend the dried pellet in Tris',
            S.GENERIC, ((dried_pellet, R.TEMPLATE), (tris, R.CONDITION)),
            (recovered,), changes_molecule=False)
    g.declare_reviewed_scope(('precipitation_salt', 'precipitation_carrier', 'wash_pellet_condition',
                              'wash_pellet', 'pellet_dryer', 'dry_pellet', 'redissolve_buffer', 'resuspend_pellet'),
                             'PMC2710428 Methods, DNA precipitation, JATS line 69')
    rnase = g.input('rnase', '1 µL of 10 mg/mL RNase A, 1 h at 37 °C', K.CATALYST)
    digested = g.product('rnase_treated', 'DNA and RNA digestion products remain together', K.MOLECULAR, state=mixture(('DNA', (role('FAIRE genomic DNA'),)), ('RNA debris', (role('RNA digestion products; physically retained until next cleanup'),))))
    g.react('rna_digest', 'Digest RNA without prematurely discarding its products', S.DIGESTION, ((recovered, R.TEMPLATE), (rnase, R.CATALYST)), (digested,))
    insert = Segment('FAIRE-enriched genomic fragment', 'XXXX', placeholder=True)
    genomic_duplex = Scene.duplex([insert], label='Representative recovered genomic DNA duplex')
    genomic_duplex.note('top', 'Native termini and the sequence of the recovered fragments remain open.')
    dna = cleanup(g, 'dna_cleanup', 'Source spin-column cleanup capable of recovering 75–200 bp DNA',
                  digested, genomic_duplex)
    sizing_source = 'Giresi and Lieb, Methods, FAIRE DNA cleanup paragraph'
    sized_aliquot = g.product('optional_faire_gel_aliquot', 'Optional aliquot of purified FAIRE DNA', K.QC)
    library_stock = g.product('faire_library_stock', 'Purified DNA retained for library preparation',
                              K.MOLECULAR, state=dna.state)
    g.react('allocate_optional_faire_gel', 'If verifying fragment size, reserve an analytical aliquot',
            S.SPLIT, ((dna,R.TEMPLATE),), (sized_aliquot,library_stock),
            source=sizing_source, changes_molecule=False)
    sizing_gel = g.input('optional_faire_qc_gel', '1% agarose gel', K.CONDITION, source=sizing_source)
    sized = g.product('optional_faire_gel_result', 'Purified FAIRE DNA size distribution', K.QC)
    g.react('measure_optional_faire_gel', 'Optionally check the recovered FAIRE fragment distribution',
            S.GENERIC, ((sized_aliquot,R.TEMPLATE),(sizing_gel,R.CONDITION)), (sized,),
            source=sizing_source, changes_molecule=False)
    g.mark_terminal(Terminal(sized.id,Disposition.QC,'Optional measurement; the source often omits it.'))
    g.declare_reviewed_scope(('allocate_optional_faire_gel', sizing_gel.id, 'measure_optional_faire_gel'), sizing_source)
    quant_source = 'Giresi and Lieb, PMC2710428 Methods, DNA cleanup and High-throughput sequencing, lines 71 and 101'
    aliquot = g.product('faire_concentration_aliquot', 'Analytical material for spectrophotometry',
                        K.QC, state=library_stock.state)
    quantified_stock = g.product('faire_quantified_stock', 'Retained purified FAIRE DNA',
                                 K.MOLECULAR, state=library_stock.state)
    g.react('allocate_faire_quantification', 'Withdraw a separate concentration sample from recovered DNA',
            S.SPLIT, ((library_stock,R.TEMPLATE),), (aliquot,quantified_stock),
            source=quant_source, changes_molecule=False)
    spectrophotometer = g.input('faire_spectrophotometer', 'Spectrophotometric DNA measurement',
                                 K.CONDITION, source=quant_source)
    concentration = g.product('faire_concentration', 'Measured FAIRE DNA concentration', K.CONDITION)
    measured = g.product('faire_concentration_assayed', 'Measured analytical DNA aliquot', K.QC)
    g.react('measure_faire_concentration', 'Measure purified FAIRE DNA before library input selection',
            S.GENERIC, ((aliquot,R.TEMPLATE),(spectrophotometer,R.CONDITION)),
            (measured,concentration), source=quant_source, changes_molecule=False)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical aliquot. Volume unassigned.'))
    g.declare_reviewed_scope(('allocate_faire_quantification',spectrophotometer.id,
                              'measure_faire_concentration'),quant_source)
    dna = quantified_stock
    mass = g.input('library_starting_mass', 'Source 100–200 ng library input', K.CONDITION)
    library_dna = g.product('faire_library_input', 'Selected mass of purified FAIRE DNA',
                            K.MOLECULAR, state=dna.state)
    rest = g.product('faire_dna_remainder', 'Any purified FAIRE stock outside the library input',
                     K.MOLECULAR, state=dna.state)
    g.react('allocate_library_input', 'Select 100–200 ng of purified FAIRE DNA for library preparation',
            S.SAMPLING, ((dna, R.TEMPLATE), (mass, R.CONDITION), (concentration, R.CONDITION)),
            (library_dna, rest), changes_molecule=False)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'The total recovered mass and remaining stock fate are open.'))
    g.declare_reviewed_scope(('library_starting_mass', 'allocate_library_input'),
                             'Giresi and Lieb 2009, High-throughput sequencing')
    repair_source = ('Giresi and Lieb, High-throughput sequencing; '
                     'Epicentre End-It DNA End-Repair Kit ER0720, description and Figure 1')
    repair = g.input('end_repair_reagent', 'Epicentre End-It ER0720 enzyme mix',
                     K.CATALYST, source=repair_source)
    repair_buffer = g.input('end_repair_buffer', 'End-It reaction buffer',
                            K.CONDITION, source=repair_source)
    repair_nts = g.input('end_repair_dntps', 'End-It dNTP mix',
                         K.MOLECULAR, source=repair_source)
    repair_atp = g.input('end_repair_atp', 'End-It ATP phosphate donor',
                         K.MOLECULAR, source=repair_source)
    g.declare_reviewed_scope((repair_buffer.id, repair_nts.id, repair_atp.id), repair_source)
    fragment = Construct(library_dna.state.strands['top'].segs)
    top = list(fragment)
    bottom = complement_segments(top)
    repaired_view = Scene()
    repaired_view.strand('top', top, label='Representative blunt FAIRE duplex', mod5='p')
    repaired_view.anneal('bottom', bottom, to='top',
                         pair=(bottom[0].name, top[0].name),
                         label='Representative blunt FAIRE duplex', mod5='p')
    blunt = g.product('blunt', 'Blunt FAIRE DNA with 5′ phosphates', K.MOLECULAR,
                      state=repaired_view, source=repair_source)
    g.react('end_repair', 'Blunt the FAIRE DNA and phosphorylate its 5′ ends', S.END_REPAIR,
            ((library_dna, R.TEMPLATE), (repair, R.CATALYST), (repair_buffer, R.CONDITION),
             (repair_nts, R.STRUCTURAL), (repair_atp, R.STRUCTURAL)), (blunt,), source=repair_source)
    cleanup_source = ("November 2007 UMass Solexa genomic DNA protocol, p. 2, Blunting the Fragments; "
                      "actual FAIRE post-repair column workup unassigned")
    column = g.input('reference_blunt_column', 'Reference QIAquick column and elution buffers',
                     K.SELECTION, inferred=True, source=cleanup_source)
    recovered = g.product('reference_blunt_recovered', 'Reference recovered blunt DNA',
                          K.MOLECULAR, state=blunt.state, inferred=True, source=cleanup_source)
    separated = g.product('reference_blunt_separated', 'Reference column wash and other separated material',
                          K.WASTE, inferred=True, source=cleanup_source)
    g.react('reference_blunt_cleanup', 'INFERRED — recover the blunt duplex before A tailing',
            S.CLEANUP, ((blunt,R.TEMPLATE),(column,R.SELECTION)), (recovered,separated),
            source=cleanup_source, changes_molecule=False)
    g.discard(separated, 'The reference column method keeps its DNA eluates.')
    g.declare_reviewed_scope((column.id, 'reference_blunt_cleanup'), cleanup_source)
    tail_source = 'Giresi and Lieb, High-throughput sequencing; 2007 UMass Solexa protocol, A tailing p. 2'
    tail = g.input('a_tail_reagent', 'Epicentre KL06041K exonuclease-minus Klenow', K.CATALYST)
    d_atp = g.input('a_tail_datp', 'Reference separately added dATP', K.MOLECULAR,
                     inferred=True, source=tail_source)
    tail_buffer = g.input('a_tail_buffer', 'Reference Klenow reaction buffer', K.CONDITION,
                          inferred=True, source=tail_source)
    g.declare_reviewed_scope((d_atp.id,tail_buffer.id),tail_source)
    tail_view = dA_tailed_scene(dA_tail_only(fragment, top_five_prime_phosphate=True,
                                           bottom_five_prime_phosphate=True),
                                label='Representative FAIRE duplex with opposed 3′ dA tails')
    tailed = g.product('tailed', '3-prime A-tailed DNA', K.MOLECULAR, state=tail_view)
    g.react('a_tail', 'Add terminal A overhang', S.TAILING,
            ((recovered,R.TEMPLATE),(tail,R.CATALYST),(d_atp,R.STRUCTURAL),(tail_buffer,R.CONDITION)),
            (tailed,),source=tail_source)
    adapter_view = adapter_reference()
    contact = deepcopy(tailed.state)
    donor_tip = adapter_view.strands['dT strand'].segs[-1]
    contact.anneal('reference adapter tip', [donor_tip], to='top',
                   pair=(donor_tip.name, 'top 3-prime dA'),
                   label='INFERRED — reference adapter dT paired to substrate dA')
    geometry = AdapterLigationGeometry.known(
        "cohesive", adapter_view, tailed.state, contact,
        statement=f"The paper assigns #1000521 and a T overhang. The paired adapter sequence "
                  f"is the reference from {OLIGO_SOURCE}.")
    adapter = g.input('adapter', 'Illumina #1000521 double-stranded T-overhang adapters', K.ADAPTER,
                      state=adapter_view, inferred=True, source=OLIGO_SOURCE)
    liga_source = 'Published PMC2710428 Methods line 101, Illumina GAII library preparation'
    ligase = g.input('ligation_condition', 'DNA-adapter ligation activity; historical enzyme and formulation unassigned',
                     K.CATALYST, source=liga_source)
    ligated = g.product('ligated', 'adapter-bearing FAIRE DNA', K.MOLECULAR,
                        state=forked_reference(tailed.state, adapter.state), inferred=True)
    g.react('ligate', 'INFERRED adapter arms — ligate T-overhang adapters to A-tailed DNA', S.LIGATION,
            ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=geometry)
    gel = g.input('gel_select_condition', '2% agarose gel, select 125–275 bp ligation products',
                  K.SELECTION)
    gel_slice = g.product('gel_select_dna', 'Excised 125–275 bp gel slice',
                          K.MOLECULAR, state=ligated.state)
    off_band = g.product('gel_select_waste', 'Gel outside the excised interval', K.WASTE)
    g.react('gel_select', 'Excise the 125–275 bp region of the ligation-product gel',
            S.SELECTION, ((ligated, R.TEMPLATE), (gel, R.SELECTION)), (gel_slice, off_band))
    g.discard(off_band, 'Only the excised fraction feeds the library PCR.')
    selected = cleanup(g, 'gel_recovery',
                       'INFERRED reference — recover selected DNA from the excised agarose',
                       gel_slice, ligated.state)
    g.declare_reviewed_scope(
        ('gel_recovery_condition', 'gel_recovery'),
        'Illumina Genomic DNA 11251892 Rev. A, pp. 13–14, recovery procedure only. '
        'FAIRE reports a different interval and leaves the exact gel extraction kit unassigned.')
    reverse_copy, forward_copy = pcr_reference(selected.state)
    daughter_reference = forward_copy.product("Vendor-reference FAIRE GAII library")
    forward = g.input('forward', 'Illumina #1000537 primer', K.OLIGO,
                      state=forward_copy.primer, inferred=True, source=OLIGO_SOURCE)
    reverse = g.input('reverse', 'Illumina #1000538 primer', K.OLIGO,
                      state=reverse_copy.primer, inferred=True, source=OLIGO_SOURCE)
    pcr_source = 'Reference Agilent PfuUltra II #600670 manual 600670-12, Rev G0, PCR Protocol p. 1'
    pfu = g.input('pfu', 'PfuUltra II, Stratagene #600670', K.CATALYST)
    dntps = g.input('pfu_dntps', 'Separate reference dNTP mix; exact study stock unassigned',
                    K.MOLECULAR, inferred=True, source=pcr_source)
    buffer = g.input('pfu_buffer', 'Separate polymerase reaction buffer; actual study formulation open',
                     K.CONDITION, inferred=True, source=pcr_source)
    g.declare_reviewed_scope((dntps.id, buffer.id), pcr_source)
    denatured_view = Scene()
    denatured_view.strand('selected strand', list(reverse_copy.template),
                          label='INFERRED — one strand in the denatured PCR mixture')
    denatured = g.product('denatured_reference', 'One reference template in the denatured mixture',
                           K.MOLECULAR, state=denatured_view,
                           chemical_state=reverse_copy.template, inferred=True, source=OLIGO_SOURCE)
    denaturing_heat = g.input('reference_pcr_heat', 'PCR denaturation heat', K.CONDITION,
                               source=OLIGO_SOURCE)
    g.react('denature_reference', 'INFERRED — denature the selected ligation products in PCR',
            S.THERMAL_TREATMENT, ((selected,R.TEMPLATE),(denaturing_heat,R.CONDITION)), (denatured,),
            source=OLIGO_SOURCE,
            reason='Only the selected strand is used to establish the first checked primer contact.')
    denatured_mixture = deepcopy(denatured_view)
    denatured_mixture.strand('opposite original strand', selected.state.strands['bottom'].segs,
                            label='INFERRED — the other ligated strand after denaturation')
    g.annotate(DetailView(denatured.id, 'INFERRED — both original strands after denaturation',
                          'Both ligated polarities remain in the physical PCR mixture.',
                          state=denatured_mixture))
    reverse_dna = reverse_copy.product('Representative reverse-primer copy')
    first_copy_view = Scene()
    first_copy_view.strand('retained input strand', list(reverse_copy.template),
                           label='INFERRED — parental strand in the PCR mixture')
    first_copy_view.strand('selected daughter', list(reverse_dna),
                           label='INFERRED — reverse-primer daughter in the same mixture')
    first = g.product('first_reference_copy', 'Selected reverse-primer copy in the PCR mixture',
                      K.MOLECULAR, state=reverse_dna, inferred=True, source=OLIGO_SOURCE)
    g.react('copy_reverse', 'INFERRED — copy the selected ligated strand with primer 2.1',
            S.EXTENSION, ((denatured,R.TEMPLATE),(reverse,R.STRUCTURAL),(pfu,R.CATALYST),
             (dntps,R.STRUCTURAL),(buffer,R.CONDITION)),
            (first,), geometry=reverse_copy, source=OLIGO_SOURCE)
    g.annotate(DetailView(first.id, 'INFERRED — parental strand and first daughter',
                          'The daughter proceeds to the second copying view. Denaturation and '
                          'primer extension leave the parental DNA in the same PCR mixture.',
                          state=first_copy_view))
    daughter = g.product('second_reference_copy', 'Representative daughter duplex with both primer sites',
                         K.MOLECULAR, state=Scene.duplex(list(daughter_reference)),
                         chemical_state=daughter_reference, inferred=True, source=OLIGO_SOURCE)
    g.react('copy_forward', 'INFERRED — copy the complementary strand with primer 1.1',
            S.EXTENSION, ((first,R.TEMPLATE),(forward,R.STRUCTURAL),(pfu,R.CATALYST),
             (dntps,R.STRUCTURAL),(buffer,R.CONDITION)),
            (daughter,), geometry=forward_copy, source=OLIGO_SOURCE)
    library = g.product('library', 'PCR-amplified GAII library', K.LIBRARY,
                        state=daughter_reference, inferred=True)
    g.react('pcr', 'INFERRED — continue PCR on the representative daughter duplex', S.PCR,
            ((daughter,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
             (pfu,R.CATALYST),(dntps,R.STRUCTURAL),(buffer,R.CONDITION)),
            (library,), geometry=PCRGeometry.exact(
                daughter.chemical_state,
                PCRPrimer('Genomic primer 1.1',TRUSEQ_P5_FULL,len(TRUSEQ_P5_FULL)),
                PCRPrimer('Genomic primer 2.1',REVERSE_PRIMER,len(REVERSE_PRIMER)),
                statement='Both whole primers pair on the representative daughter. '
                          'Study lot identity and occupancy across the selected pool remain open.'))
    g.declare_reviewed_scope(('reference_pcr_heat','denature_reference','copy_reverse','copy_forward'),
                             OLIGO_SOURCE)
    acquisition_source = 'Giresi and Lieb, PMC2710428, High-throughput sequencing'
    loaded = g.product('ga2_acquisition_library', 'Library in the reported Genome Analyzer II sequencing context',
                       K.LIBRARY, state=library.state, inferred=True)
    instrument = g.input('ga2_instrument', 'Illumina Genome Analyzer II',
                         K.CONDITION, source=acquisition_source)
    g.react('ga2_acquisition', 'Submit the recovered library for Genome Analyzer II sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)),
            (loaded,), changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'ga2_acquisition', loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(
        library=loaded.state,
        limitation='The GAII methods describe sequencing 36 bases from either end of each '
                   'selected fragment. Each alignment represents one measured end. The analysis '
                   'extends the mapped interval to 200 bases and uses those intervals to estimate '
                   'FAIRE enrichment. The programmed cycles, loaded primer and mate acquisition '
                   'remain open.',
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
    ))
    g.declare_reviewed_scope(('cells','formaldehyde','fixed','fix','glycine','quenched','quench','cell_wash_condition','cell_wash_dna','cell_wash_waste','cell_wash','lysed','lysis','sonication','sheared','shear','clear_condition','clear_dna','clear_waste','clear','precipitate_condition','precipitate_dna','precipitate_waste','precipitate','rnase','rnase_treated','rna_digest','dna_cleanup_condition','dna_cleanup_dna','dna_cleanup_waste','dna_cleanup','end_repair_reagent','blunt','end_repair','a_tail_reagent','tailed','a_tail','adapter','ligation_condition','ligated','ligate','gel_select_condition','gel_select_dna','gel_select_waste','gel_select','forward','reverse','pfu','library','pcr'), g.authority)
    g.add_source_item(SourceItem('unreviewed_original', 'Original cultured-cell supplemental protocol',
                                 'The associated manuscript names this one-page bench protocol. '
                                 'The available associated manuscript specifies the intended 100–1,000 bp range '
                                 'for a separately measured cleared-lysate aliquot. The historical Solexa guide '
                                 'covers library preparation; it does not supply the separately named '
                                 'cultured-cell extraction attachment, which remains inaccessible.'))
    return g
