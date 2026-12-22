"""CIDER-Seq (Mehta et al. 2019, NAR): analytical circular-DNA enrichment and PacBio RS II readout.

Sources: published article PMC6344846 Methods (Size selection, Random circle amplification,
Phi29 debranching, DNA repair, SMRT barcoding/library preparation/sequencing) and the published
supplement (Tables S1-S2).  Standard PacBio parts (SMRTbell hairpin, binding/sequencing primer)
are drawn as inferred under the 2026-12-20 vendor-chemistry rule; the Thermo SO181 primer
description is the vendor product page (random mixture, two 3'-terminal phosphorothioates).
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            Terminal, Disposition, SourceItem, SourceCoverage)
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene
from dumbbell import Dumbbell, smrtbell_circuit, smrtbell_sequencing_plan
from page import head, info
import pacbio

PAGE_FILE = 'chem.html'
TITLE = 'CIDER-Seq — circular DNA enrichment and PacBio sequencing'
SOURCE = ('Mehta et al., Nucleic Acids Res. 2019, doi:10.1093/nar/gky914, PMC6344846 Methods '
          'and published supplement Tables S1-S2; analytical extracted-DNA route only')
VENDOR = ('PacBio SMRTbell Barcoded Adapter Complete Prep Kit-96 (100-514-900) and P6 DNA/Polymerase '
          'Binding Kit 2.0 (100-236-500), standard SMRTbell chemistry drawn as inferred (2026-12-20 rule)')
PRIMER_SOURCE = ('Thermo Fisher SO181 Exo-Resistant Random Primer product page: mixture of random '
                 'single-stranded oligonucleotides with two 3′-terminal phosphorothioates; '
                 'Results of the article calls them random hexameric primers')


def unknown(label, length=8):
    return Construct([Segment(label, 'X' * length, placeholder=True)], name=label)


def insert_segments():
    return (Segment('Circular or linear DNA interval', 'XXXX', placeholder=True),)


def smrtbell_template(insert_top):
    return Dumbbell(Construct(insert_top, name='Enriched DNA insert'),
                    pacbio.SMRTBELL_HAIRPIN, pacbio.SMRTBELL_HAIRPIN,
                    name='INFERRED — closed SMRTbell with standard hairpins',
                    insert_overhang='', adapter_overhang='',
                    left_stem_length=pacbio.SMRTBELL_STEM, right_stem_length=pacbio.SMRTBELL_STEM)


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    DNA = unknown('Extracted cassava total DNA (circular and linear molecules)')

    def cond(key, text):
        return g.input(key, text, K.CONDITION)

    def enzyme(key, text, **kw):
        return g.input(key, text, K.CATALYST, **kw)

    def cleanup(key, x, label, procedure, state=None):
        sel = g.input(key + '_selection', procedure, K.SELECTION)
        kept = g.product(key + '_kept', label, K.MOLECULAR, state=state or x.state)
        waste = g.product(key + '_waste', 'Material separated at ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (sel, R.SELECTION)), (kept, waste))
        g.discard(waste, 'Physical separation; recovery is not quantified.')
        return kept

    def aliquot(key, x, label, rest_label, state=None, rest_terminal=Disposition.UNRESOLVED):
        one = g.product(key + '_chosen', label, K.MOLECULAR, state=state or x.state)
        rest = g.product(key + '_remainder', rest_label, K.MOLECULAR, state=x.state)
        g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (one, rest), changes_molecule=False)
        g.mark_terminal(Terminal(rest.id, rest_terminal, 'Untransferred stock; not used further in this route.'))
        return one

    x = g.input('extracted', 'Total DNA extracted from cassava leaves', K.MOLECULAR,
                primary=True, state=DNA)
    x = aliquot('initial_allocate', x, '5 µg total nucleic acid for BluePippin selection',
                'Untransferred total DNA')
    x = cleanup('initial_size', x, 'Size-selected 0.8–5 kb DNA',
                'BluePippin 0.75% agarose cassette, 0.8–5 kb collected')
    x = aliquot('rca_allocate', x, '5 µL size-selected template for the RCA reaction',
                'Untransferred size-selected DNA')

    # Random circle amplification.
    primer_state = Construct([Segment('random hexamer', 'NNNNNN', placeholder=True),
                              Segment('PS-protected 3′ end', 'NN', placeholder=True)],
                             name='Exo-resistant random primer')
    primer = g.input('random_primer', 'Exo-resistant random primer SO181 (random hexamers, 3′ phosphorothioates)',
                     K.OLIGO, state=primer_state, source=PRIMER_SOURCE)
    phi = enzyme('phi29', 'Phi29 DNA polymerase (10 U)')
    ppase = enzyme('ppase', 'Inorganic pyrophosphatase (0.02 U)')
    nt = g.input('rca_nt', 'dNTPs (1 mM)', K.MOLECULAR)
    rca_cond = cond('rca_cond', '20 µL reaction in Phi29 buffer; 30 °C 18 h; 65 °C 2 min')
    rca = g.product('rca_mix', 'Branched random-primed copies plus original circles and linear DNA',
                    K.MOLECULAR, state=unknown('Branched random-primed Phi29 products'))
    g.react('rca', 'Amplify circles by random-primed strand-displacement synthesis', S.EXTENSION,
            ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (phi, R.CATALYST), (ppase, R.CATALYST),
             (nt, R.NUCLEOTIDES), (rca_cond, R.CONDITION)), (rca,))
    x = cleanup('rca_clean', rca, 'Precipitated amplified DNA', 'Sodium acetate/ethanol precipitation')
    x = aliquot('debranch_allocate', x, '10 µg amplified DNA for debranching', 'Untransferred amplified DNA')

    # Debranching, S1, repair.
    db_phi = enzyme('debranch_phi29', 'Phi29 DNA polymerase (5 U), no primer added')
    db_cond = cond('debranch_cond', '30 °C 2 h; 65 °C 2 min')
    deb = g.product('debranch_product', 'Phi29-treated DNA; branch topology resolved only partly',
                    K.MOLECULAR, state=unknown('Phi29-treated amplified DNA'))
    g.react('debranch', 'Remove displaced-strand branches with Phi29 and no added primer', S.EXTENSION,
            ((x, R.TEMPLATE), (db_phi, R.CATALYST), (db_cond, R.CONDITION)), (deb,))
    x = cleanup('debranch_clean', deb, 'Precipitated debranched DNA', 'Sodium acetate/ethanol precipitation')
    s1 = enzyme('s1_enzyme', 'S1 nuclease (50 U)')
    s1c = cond('s1_cond', '20 µL; 37 °C 30 min; stop with EDTA and 70 °C 10 min')
    s1p = g.product('s1_product', 'Branch-released DNA with digested nucleotides',
                    K.MOLECULAR, state=unknown('S1-treated DNA'))
    g.react('s1', 'Cut single-stranded branch points with S1 nuclease', S.DIGESTION,
            ((x, R.TEMPLATE), (s1, R.CATALYST), (s1c, R.CONDITION)), (s1p,))
    x = cleanup('s1_clean', s1p, 'Precipitated S1-treated DNA', 'Sodium acetate/ethanol precipitation')
    t4 = enzyme('repair_t4', 'T4 DNA polymerase (3 U) and E. coli DNA polymerase I (10 U)')
    rnt = g.input('repair_nt', 'dNTPs (1 mM)', K.MOLECULAR)
    rc = cond('repair_cond', '50 µL in NEBuffer 2; 25 °C 1 h; 75 °C 20 min')
    rep = g.product('repair_product', 'Repaired DNA', K.MOLECULAR, state=unknown('Repaired DNA'))
    g.react('repair', 'Fill and polish the DNA with T4 and E. coli DNA polymerases', S.END_REPAIR,
            ((x, R.TEMPLATE), (t4, R.CATALYST), (rnt, R.NUCLEOTIDES), (rc, R.CONDITION)), (rep,))
    ap = enzyme('dephos_enzyme', 'Alkaline phosphatase (5 U)')
    apc = cond('dephos_cond', '37 °C 10 min; 75 °C 5 min')
    dep = g.product('dephos_product', 'Dephosphorylated repaired DNA', K.MOLECULAR, state=unknown('Dephosphorylated DNA'))
    g.react('dephos', 'Remove 5′ phosphates', S.DEPHOSPHORYLATION,
            ((rep, R.TEMPLATE), (ap, R.CATALYST), (apc, R.CONDITION)), (dep,))
    x = cleanup('repair_clean', dep, 'Bead-purified repaired DNA', 'KAPA Pure Beads, 1.5× volume')
    qc = g.product('repair_qc', 'Qubit analytical aliquot', K.QC)
    prod = g.product('repair_production', 'Repaired DNA retained for the library', K.MOLECULAR, state=x.state)
    g.react('repair_qc_split', 'Take an aliquot for Qubit quantification', S.SPLIT,
            ((x, R.TEMPLATE),), (qc, prod), changes_molecule=False)
    g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Analytical quantification only.'))
    x = aliquot('library_allocate', prod, 'About 200 ng DNA for one barcoded SMRTbell library',
                'Repaired DNA not used for this library')

    # SMRTbell library.
    ins = insert_segments()
    blunt = blunt_duplex_scene(Construct(ins), label='Representative blunt end-repaired insert',
                               five_prime_phosphates=(True, True))
    for strand in ('top', 'bottom'):
        blunt.ligation_end(strand, blunt.strands[strand].segs[-1].name, kind='blunt',
                           polarity='3-prime', owner='substrate')
    pnk = enzyme('library_pnk', 'T4 DNA polymerase and T4 polynucleotide kinase (kit enzymes)', inferred=True, source=VENDOR)
    er = g.product('library_repaired', 'End-repaired DNA with 5′ phosphates', K.MOLECULAR,
                   state=blunt, inferred=True)
    g.react('library_end_repair', 'INFERRED — polish the ends and phosphorylate them for blunt ligation',
            S.END_REPAIR, ((x, R.TEMPLATE), (pnk, R.CATALYST)), (er,), source=VENDOR)
    stem = Segment('SMRTbell hairpin stem', pacbio.SMRTBELL_HAIRPIN[:pacbio.SMRTBELL_STEM], inferred=True)
    hp_view = Scene.duplex([stem], label='INFERRED — blunt end of the standard SMRTbell hairpin')
    hp_view.ligation_end('top', stem.name, kind='blunt', polarity='5-prime', owner='adapter')
    hp_view.note('top', 'The 27-base loop is outside this view; the 96-kit sample barcode is not drawn '
                        'because the study does not report which barcode each sample received.')
    adapter = g.input('barcoded_adapter', 'PacBio barcoded blunt hairpin adapter (kit, sample barcode not reported)',
                      K.ADAPTER, state=hp_view, inferred=True, source=VENDOR)
    ligase = enzyme('library_ligase', 'Kit ligase', inferred=True, source=VENDOR)
    closed = smrtbell_template(ins)
    lig = g.product('barcoded_library', 'Hairpin-ligated barcoded library and unligated DNA',
                    K.MOLECULAR, state=closed, inferred=True)
    g.react('ligate', 'INFERRED — ligate blunt barcoded hairpins to both insert ends', S.LIGATION,
            ((er, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (lig,), source=VENDOR,
            geometry=AdapterLigationGeometry.known(
                'blunt', blunt, hp_view,
                statement='The kit supplies blunt hairpins; the standard hairpin body is inferred.'))
    own = aliquot('own_pool_allocate', lig, 'Contribution of this barcoded library to the pool',
                  'Untransferred barcoded library')
    others = g.input('other_libraries', 'Eight other barcoded DNA preparations from other projects',
                     K.MOLECULAR, state=closed)
    pooled = g.product('pooled', 'Pool of nine barcoded libraries', K.MOLECULAR, state=closed, inferred=True)
    g.react('pool', 'Pool the nine barcoded libraries', S.POOL, ((own, R.TEMPLATE), (others, R.TEMPLATE)),
            (pooled,), changes_molecule=False)
    exo = enzyme('exo_enzymes', 'Kit exonucleases', inferred=True, source=VENDOR)
    digested = g.product('digested', 'Closed SMRTbell templates and digested open molecules', K.MOLECULAR,
                         state=closed, inferred=True)
    g.react('exonucleases', 'INFERRED — digest molecules with open ends to enrich closed SMRTbell templates',
            S.DIGESTION, ((pooled, R.TEMPLATE), (exo, R.CATALYST)), (digested,), source=VENDOR)

    # Size-selected and unselected fractions.
    ss_in = g.product('ss_aliquot', 'Pool aliquot for post-enrichment size selection', K.MOLECULAR, state=closed)
    nss = g.product('nss_aliquot', 'Pool aliquot without size selection (NSS)', K.MOLECULAR, state=closed)
    g.react('fraction_split', 'Divide the pool into size-selected and unselected fractions', S.SPLIT,
            ((digested, R.TEMPLATE),), (ss_in, nss), changes_molecule=False)
    ss = cleanup('post_size', ss_in, 'Library fraction above 3 kb (SS)', 'BluePippin, fragments above 3 kb collected', closed)

    def readout(prefix, x, name):
        prod = g.product(prefix + '_production', name + ' library retained for sequencing', K.MOLECULAR, state=closed)
        qc = g.product(prefix + '_qc', name + ' Bioanalyzer/Qubit aliquot', K.QC)
        g.react(prefix + '_qc_split', 'Take an aliquot for Bioanalyzer 12 kb chip and Qubit', S.SPLIT,
                ((x, R.TEMPLATE),), (prod, qc), changes_molecule=False)
        g.mark_terminal(Terminal(qc.id, Disposition.QC, 'Analytical quality inspection only.'))
        primer = g.input(prefix + '_seq_primer', 'Sequencing primer supplied with the P6 binding kit',
                         K.OLIGO, inferred=True, source=VENDOR)
        primed = g.product(prefix + '_primed', 'Primer-annealed SMRTbell', K.LIBRARY, state=closed, inferred=True)
        g.react(prefix + '_anneal', 'INFERRED — anneal the sequencing primer in a hairpin loop', S.HYBRIDIZATION,
                ((prod, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed,), source=VENDOR)
        pol = g.input(prefix + '_polymerase', 'P6 DNA polymerase (binding kit 2.0)', K.MOLECULAR)
        bound = g.product(prefix + '_bound', 'Polymerase-bound SMRTbell', K.LIBRARY, state=closed, inferred=True)
        g.react(prefix + '_bind', 'Bind P6 polymerase to the primed template', S.BINDING,
                ((primed, R.TEMPLATE), (pol, R.STRUCTURAL)), (bound,))
        run = cond(prefix + '_run', 'MagBead loading; one SMRT Cell v3.0 on the RS II; 360 min movie')
        loaded = g.product(prefix + '_library', name + ' library loaded on one SMRT Cell', K.LIBRARY,
                           state=closed, inferred=True)
        g.react(prefix + '_load', 'Load the polymerase complex onto a SMRT Cell', S.GENERIC,
                ((bound, R.TEMPLATE), (run, R.CONDITION)), (loaded,), changes_molecule=False)
        g.sequence(loaded, smrtbell_sequencing_plan(
            closed, smrtbell_circuit(closed),
            limitation='RS II run on SMRT Cell v3.0. Barcode sequences and the sequencing primer '
                       'are kit components not printed in the study; DeConcat/CCS processing is computational.'))
        return loaded

    readout('ss', ss, 'Size-selected')
    readout('nss', nss, 'Non-size-selected')
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)
    return g


def readout_html(g):
    from chemdraw import panel
    from protocol_views import sequencing_limitation
    from seqprimers import READ_USES, ReadContent, read_spec_table
    reads = read_spec_table((
        ReadContent('Polymerase read', 'Variable',
                    'Successive passes around the closed template copy both insert strands and the hairpins',
                    'Used to compute consensus'),
        ReadContent('Circular consensus sequence (CCS) of insert', 'Variable',
                    'Insert consensus after barcode demultiplexing; DeConcat then resolves concatemeric amplified copies computationally',
                    READ_USES['include'])),
        note='Read layout for the RS II SMRT Cell run.')
    return '\n'.join((
        '<section id="sequencing-readout" class="sequencing-run">', '<h2>Sequencing readout</h2>',
        '<p>The above-3 kb (SS) library is shown; the NSS library of the same pool is identical but was not '
        'size selected after enrichment. Reads are assigned to their sample by the kit barcode of the '
        'hairpin adapter, which the study does not print.</p>',
        panel(g.materials['ss_library'].state.rows(), cls='long',
              caption='INFERRED — closed SMRTbell with standard hairpins; the sequencing primer anneals in a hairpin loop'),
        reads, sequencing_limitation(g.sequencing['ss_library']), '</section>'))


def render_page():
    from protocol_views import assemble_page
    g = protocol_graph().require_publishable()
    route = workflow_from_protocol_graph(
        g, 'ss_library',
        omit_unchanged={'initial_allocate', 'rca_allocate', 'rca_clean', 'debranch_allocate', 'debranch_clean',
                        's1_clean', 'repair_clean', 'repair_qc_split', 'library_allocate',
                        'own_pool_allocate', 'pool', 'fraction_split', 'ss_qc_split', 'ss_load',
                        'initial_size', 'post_size'})
    return assemble_page(g, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>CIDER-Seq enriches circular DNA, such as geminivirus genomes, from total DNA. The DNA is size '
        'selected, amplified by random-primed Phi29 rolling-circle synthesis, debranched with Phi29 and S1 '
        'nuclease, repaired and made into barcoded PacBio SMRTbell libraries for long-read sequencing. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1093/nar/gky914">Mehta et al., Nucleic Acids Res. 2019</a> · '
        '<a href="01_cider_seq.html">Research notes</a></p>',
        info('INFERRED — the study names the SMRTbell Barcoded Adapter Complete Prep Kit-96 but prints neither '
             'the hairpin nor the barcodes; the standard SMRTbell hairpin is drawn and the sample barcode is '
             'not. The amplified DNA classes are drawn as unassigned intervals.'),
        '<h2>From total DNA to the sequenced SMRTbell library</h2>',
        workflow_panel(route),
        '<details><summary>Full preparation with fractions and quality controls</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'ss_library')), '</details>',
        readout_html(g),
        '</main>',
    ])


def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Publication gate passes', g.publication_problems(), [])
    c('Debranching adds no primer', len(g.steps['debranch'].inputs), 3)
    c('QC aliquot is analytical', g.terminals['repair_qc'].disposition, Disposition.QC)
    c('SS and NSS are both sequenced', sorted(g.sequencing), ['nss_library', 'ss_library'])
    c('Finished page carries the marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
