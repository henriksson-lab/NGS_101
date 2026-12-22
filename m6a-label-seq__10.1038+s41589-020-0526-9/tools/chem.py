"""m6A-label-seq: published HEK293T a6A-RIP, iodination and TruSeq library route."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_panel)
from endprep import dA_tail_only, dA_tailed_scene
from pcr import PCRGeometry
from protocol_model import role
from protocol_graph import (DepositedReadLayout, Disposition, Highlight, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceCoverage,
                            SourceItem, StepKind as S, Terminal)
from seqprimers import TRUSEQ

TITLE='m⁶A-label-seq'
NOTES='01_chem.html'
DOI_URL='https://doi.org/10.1038/s41589-020-0526-9'
METHODS=('Published Nature Chemical Biology main Methods (Shu et al. 2020, PDF pp. 8–9): '
         'a6A-RIP and its post-chemical treatment; HIV enzyme-mediated RT misincorporation; '
         'RIP assay; Library preparation and next-generation sequencing')
AUTHORITY=(METHODS+'; published Supplementary Information Figure S4 and Table 4; main Figure 5g; '
           'RefSeq NM_017730.4. TruSeq Stranded mRNA adapter and primer bases are inferred from '
           'the official Illumina Adapter Sequences document for the kit named by the study.')
PAGE_FILE = 'm6a-label-seq.html'
KIT='Illumina TruSeq Stranded mRNA library kit'
KIT_SCOPE=('Main Methods, Library preparation: both arms use the named TruSeq Stranded mRNA kit '
           '“following the manufacturer’s protocol with some modifications”, with RevertAid (a6A-RIP '
           'input/IP) or HIV RT (treated IP) replacing SuperScript II. Kit chemistry follows the '
           'standard vendor route; edition, index family and members are unassigned.')
PCR_PRIMER_EXCEPTIONS = dict.fromkeys(
    ('ip_pcr', 'treated_pcr'),
    'The study names the TruSeq Stranded mRNA kit. Its PCR Primer Cocktail anneals to the '
    'ligated adapter ends, but Illumina does not print the ordered cocktail strands; no '
    'primer sequence is assigned.')

# Figure 5g identifies the QRICH1 site at chr3:49057338 with the motif TGACA.
# SI Table 4 locates the same site on NM_017730. RefSeq NM_017730.4 positions
# 1094–1112 supply the depicted RNA context, with the site at position 1103.
UPSTREAM = 'GACUUACUG'
DOWNSTREAM = 'CAGUAGACA'
ARCHIVE = ('Matched treated HEK293T runs SRR11592064 and SRR11592065 each store two '
           'fixed 150-base reads per spot on HiSeq X Ten.')
DEPOSITS = tuple(DepositedReadLayout(accession, (('Read 1', 150), ('Read 2', 150)),
                                   'https://www.ncbi.nlm.nih.gov/sra/' + accession)
                 for accession in ('SRR11592064', 'SRR11592065'))


def selected_rna_window(modification):
    scene = Scene()
    scene.strand('rna', (
        role('upstream RNA context'),
        Segment('upstream reference interval', UPSTREAM),
        Segment('selected QRICH1 site', 'X', placeholder=True),
        Segment('downstream reference interval', DOWNSTREAM),
        role('downstream RNA context'),
    ), label='Human QRICH1 RNA')
    scene.mark('rna', 'selected QRICH1 site', modification)
    return scene


def cdna_window(copied_site):
    """First-strand DNA 5′→3′ across the selected site."""
    return (
        Segment('DNA opposite the downstream interval', revcomp(DOWNSTREAM.replace('U', 'T')), inferred=True),
        Segment('candidate first-strand base', copied_site, placeholder=copied_site == 'V', inferred=True),
        Segment('DNA opposite the upstream interval', revcomp(UPSTREAM.replace('U', 'T')), inferred=True),
    )


def selected_first_copy(modification, copied_site):
    scene = selected_rna_window(modification)
    dna = cdna_window(copied_site)
    scene.anneal('cDNA', dna, to='rna', pair=(dna[0].name, 'downstream reference interval'),
                 unpaired=(dna[1].name,), label='INFERRED — random-primed first-strand window')
    if copied_site == 'V':
        scene.mark('cDNA', dna[1].name, 'A/C/G candidates')
    return scene


def cdna_insert(copied_site):
    return (role('cDNA from the RNA 3′ side'), *cdna_window(copied_site),
            role('cDNA from the RNA 5′ side'))


def library(copied_site):
    """INFERRED TruSeq RNA CD reference around the antisense cDNA window."""
    return Construct([
        Segment('P5', il.P5, 'p5', inferred=True),
        role('i5 member', length_bp=8, inferred=True,
             molecular_feature=feature('m6a_label_i5', 'sample_index', 'unknown')),
        Segment('Read 1 adapter arm', il.TRUSEQ_READ1, 'r1', inferred=True),
        *cdna_insert(copied_site),
        Segment('insert dA junction', 'A'),
        Segment('i7 adapter arm', il.INDEX1_PRIMER, 'r2', inferred=True),
        role('i7 member', length_bp=8, inferred=True,
             molecular_feature=feature('m6a_label_i7', 'sample_index', 'unknown')),
        Segment('P7 reverse complement', il.P7_RC, 'p7', inferred=True),
    ], name='INFERRED — TruSeq stranded library around the copied site')


def library_scene(copied_site, label):
    lib = library(copied_site)
    unknown = tuple(s.name + "'" for s in lib if s.is_role_token())
    sc = Scene.duplex(list(lib), label=label, unpaired=unknown)
    sc.junction('top', 'Read 1 adapter arm', 'cDNA from the RNA 3′ side', 'ligation')
    sc.junction('top', 'insert dA junction', 'i7 adapter arm', 'ligation')
    return sc


def ligated_precursor(insert):
    """Forked TruSeq adapters on both strands; the marked strand is not amplified."""
    stem = 12

    def joined(parts):
        return [
            Segment('P5 fork', il.P5, 'p5', inferred=True),
            Segment('i5 member', 'J' * 8, 'cbc', placeholder=True, inferred=True,
                    feature=feature('m6a_label_i5', 'sample_index', 'unknown')),
            Segment('unpaired Read 1 arm', il.TRUSEQ_READ1[:-(stem + 1)], 'r1', inferred=True),
            Segment('i5 stem and terminal T', il.TRUSEQ_READ1[-(stem + 1):], inferred=True),
            *parts, Segment('insert dA', 'A'),
            Segment('i7 stem', il.INDEX1_PRIMER[:stem], inferred=True),
            Segment('unpaired i7 arm', il.INDEX1_PRIMER[stem:], 'r2', inferred=True),
            Segment('i7 member', 'I' * 8, 'cbc', placeholder=True, inferred=True,
                    feature=feature('m6a_label_i7', 'sample_index', 'unknown')),
            Segment('P7 complement fork', il.P7_RC, 'p7', inferred=True),
        ]

    top = list(insert)
    bottom = [replace(s, name='marked ' + s.name[:-1]) for s in complement_segments(top)]
    scene = Scene()
    scene.strand('antisense cDNA', joined(top), label='INFERRED — ligated antisense cDNA strand')
    scene.anneal('marked strand', joined(bottom), to='antisense cDNA',
                 pair=('insert dA', 'i5 stem and terminal T'), shift=stem,
                 label='INFERRED — ligated dUTP-marked strand',
                 unpaired=('P5 fork', 'i5 member', 'unpaired Read 1 arm', 'unpaired i7 arm',
                           'i7 member', 'P7 complement fork',
                           *(s.name for s in bottom if s.is_role_token())))
    scene.junction('antisense cDNA', 'i5 stem and terminal T', top[0].name, 'ligation')
    scene.junction('antisense cDNA', 'insert dA', 'i7 stem', 'ligation')
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=AUTHORITY, representation='published_instance')
    reviewed = {}

    def scope(source, *ids):
        reviewed.setdefault(source, []).extend(ids)

    x = g.input('labelled_mrna', 'a⁶A-labelled HEK293T mRNA (20 µg)', K.MOLECULAR, primary=True)
    condition = g.input('fragment_condition', 'Fragmentation to 100–300 nt; reagent for this step not restated',
                        K.CONDITION)
    frag = g.product('fragments', 'Fragmented a⁶A-labelled mRNA', K.MOLECULAR)
    g.react('fragment', 'Fragment the labelled mRNA', S.FRAGMENTATION,
            ((x, R.TEMPLATE), (condition, R.CONDITION)), (frag,))
    saved = g.product('saved_input', 'Saved input fragments', K.MOLECULAR)
    ip = g.product('ip_input', '5 µg fragments for one a⁶A-RIP', K.MOLECULAR)
    g.react('save_input', 'Save input and allocate fragments to the RIP', S.SPLIT,
            ((frag, R.TEMPLATE),), (saved, ip))
    g.mark_terminal(Terminal(saved.id, Disposition.UNRESOLVED,
                             'Main Methods: input fragments also receive a RevertAid TruSeq library for '
                             'peak calling. That route is not drawn; it does not report the mutation.'))
    ab = g.input('a6a_antibody', 'Anti-N⁶-isopentenyladenosine antibody (Agrisera AS09 415)', K.SELECTION)
    ip_buffer = g.input('ip_buffer', 'IP buffer with RNase inhibitor; 4 h, 4 °C', K.CONDITION)
    complex_ = g.product('antibody_complex', 'Antibody-bound a⁶A RNA fragments', K.MOLECULAR)
    g.react('ip', 'Bind a⁶A-bearing fragments with the antibody', S.BINDING,
            ((ip, R.TEMPLATE), (ab, R.SELECTION), (ip_buffer, R.CONDITION)), (complex_,))
    beads = g.input('protein_a_beads', 'BSA-blocked protein A beads', K.SELECTION)
    bound = g.product('bound', 'Bead-captured antibody–RNA complexes', K.MOLECULAR)
    unbound = g.product('ip_unbound', 'Unbound fragments and two washes', K.WASTE)
    g.react('capture', 'Capture the complexes on protein A beads and wash', S.AFFINITY_CAPTURE,
            ((complex_, R.TEMPLATE), (beads, R.SELECTION)), (bound, unbound))
    g.discard(unbound, 'Unbound supernatant and IP-buffer washes.')
    eluent = g.input('a6atp', 'a⁶ATP competitive elution buffer; 3 h, 4 °C', K.MOLECULAR)
    elu = g.product('eluate', 'Competitively eluted a⁶A RNA', K.MOLECULAR)
    residual = g.product('ip_residual', 'Beads after elution', K.WASTE)
    g.react('elute', 'Release enriched RNA by competition with a⁶ATP',
            S.CLEANUP, ((bound, R.TEMPLATE), (eluent, R.STRUCTURAL)), (elu, residual))
    g.discard(residual, 'Bead fraction outside the eluate.')
    precip = g.input('ip_precipitation', 'NaOAc, isopropanol and glycogen', K.CONDITION)
    ip_rna = g.product('ip_rna', 'Recovered a⁶A-enriched RNA', K.MOLECULAR, state=selected_rna_window('a⁶A'))
    supernatant = g.product('ip_supernatant', 'Precipitation supernatant', K.WASTE)
    g.react('precipitate_ip', 'Precipitate the eluted RNA', S.CLEANUP,
            ((elu, R.TEMPLATE), (precip, R.CONDITION)), (ip_rna, supernatant))
    g.discard(supernatant, 'Outside the recovered pellet.')
    untreated = g.product('untreated', '50 ng IP RNA for the a⁶A library', K.MOLECULAR,
                          state=selected_rna_window('a⁶A'))
    treated = g.product('treated', '100 ng IP RNA for iodination', K.MOLECULAR,
                        state=selected_rna_window('a⁶A'))
    leftover = g.product('ip_remainder', 'Unallocated IP RNA', K.MOLECULAR)
    g.react('comparison_split', 'Allocate IP RNA to the untreated and treated arms', S.SPLIT,
            ((ip_rna, R.TEMPLATE),), (untreated, treated, leftover))
    g.mark_terminal(Terminal(leftover.id, Disposition.UNRESOLVED, 'Remaining IP RNA; later use unreported.'))
    scope(METHODS + ', a6A-RIP and its post-chemical treatment, referring to the RIP assay ratios',
          'labelled_mrna', 'fragment_condition', 'fragment', 'save_input', 'a6a_antibody', 'ip_buffer',
          'ip', 'protein_a_beads', 'capture', 'a6atp', 'elute', 'ip_precipitation', 'precipitate_ip',
          'comparison_split')

    iodine = g.input('iodine', 'I₂ in KI', K.MOLECULAR)
    cond = g.input('iodination_conditions', '37 °C, 0.5 h', K.CONDITION)
    iodinated = g.product('iodinated', 'Iodine-treated a⁶A RNA', K.MOLECULAR,
                          state=selected_rna_window('I₂-treated a⁶A'))
    g.react('iodinate', 'Treat the allyl group with iodine', S.CHEMICAL_CONVERSION,
            ((treated, R.TEMPLATE), (iodine, R.STRUCTURAL), (cond, R.CONDITION)), (iodinated,))
    thio = g.input('thiosulfate', 'Na₂S₂O₃ until colourless', K.CONDITION)
    quenched = g.product('quenched', 'Iodine-quenched RNA', K.MOLECULAR, state=iodinated.state)
    g.react('quench_iodine', 'Quench excess iodine', S.QUENCHING,
            ((iodinated, R.TEMPLATE), (thio, R.CONDITION)), (quenched,), changes_molecule=False)
    base = g.input('carbonate', 'Na₂CO₃ pH 9.5; 37 °C, 0.5 h', K.CONDITION)
    cyc = g.product('cyc_rna', 'cyc-A RNA with unconverted classes', K.MOLECULAR,
                    state=selected_rna_window('cyc-A'))
    g.react('cyclize', 'Cyclize to N1,N6-cyclized adenosine', S.CHEMICAL_CONVERSION,
            ((quenched, R.TEMPLATE), (base, R.CONDITION)), (cyc,))
    scope(METHODS + ', HIV enzyme-mediated RT misincorporation (iodination recipe applied to '
          '100 ng IP RNA in 26 µL)', 'iodine', 'iodination_conditions', 'iodinate', 'thiosulfate',
          'quench_iodine', 'carbonate', 'cyclize')
    treated_source = ('Main Methods (purified cyclized product); matched HEK293T GEO GSM4491380 '
                      'and BioSample SAMN14674440 (isopropanol precipitation)')
    isopropanol = g.input('treated_isopropanol', 'Isopropanol', K.CONDITION)
    recovered = g.product('recovered_cyclized_rna', 'Recovered cyc-A RNA; 50 ng to library',
                          K.MOLECULAR, state=cyc.state)
    separated = g.product('cyclized_precipitation_remainder', 'Separated precipitation material',
                          K.WASTE)
    g.react('precipitate_cyclized_rna', 'Recover the cyclized RNA', S.CLEANUP,
            ((cyc, R.TEMPLATE), (isopropanol, R.CONDITION)), (recovered, separated))
    g.discard(separated, 'Outside the recovered cyclized RNA.')
    scope(treated_source, 'treated_isopropanol', 'precipitate_cyclized_rna')

    for arm, start, enzyme, site, modification in (
            ('ip', untreated, 'RevertAid reverse transcriptase', 'T', 'a⁶A'),
            ('treated', recovered, 'HIV reverse transcriptase (Worthington)', 'V', 'cyc-A')):
        ids = []

        def inp(mid, label, kind, **kw):
            ids.append(mid); return g.input(mid, label, kind, **kw)

        def react(mid, *args, **kw):
            ids.append(mid); return g.react(mid, *args, **kw)

        primer = inp(arm + '_rt_primer', 'Kit random-hexamer priming mix', K.OLIGO)
        prime = inp(arm + '_priming', 'Kit priming step; adaptation for prefragmented RNA unreported', K.CONDITION)
        primed = g.product(arm + '_primed', 'Random-primed RNA', K.MOLECULAR, state=start.state)
        react(arm + '_prime', 'Anneal random hexamers to the RNA', S.HYBRIDIZATION,
              ((start, R.TEMPLATE), (primer, R.STRUCTURAL), (prime, R.CONDITION)), (primed,))
        rt = inp(arm + '_rt_enzyme', enzyme + ' replacing SuperScript II', K.CATALYST)
        nts = inp(arm + '_rt_substrates', 'Kit first-strand mix with dNTPs', K.MOLECULAR)
        first = g.product(arm + '_first_copy', 'First-strand cDNA on the RNA', K.MOLECULAR,
                          state=selected_first_copy(modification, site), inferred=True)
        react(arm + '_rt', 'Copy across the ' + modification + ' site', S.REVERSE_TRANSCRIPTION,
              ((primed, R.TEMPLATE), (rt, R.CATALYST), (nts, R.STRUCTURAL)), (first,))
        smm = inp(arm + '_smm', 'Kit second-strand mix: RNase H, DNA polymerase I, dUTP', K.CATALYST)
        marked_state = Scene.duplex(list(cdna_insert(site)), mod5='p', mod3='OH',
                                    label='INFERRED — blunt cDNA; second strand dUTP-marked',
                                    unpaired=tuple(s.name + "'" for s in cdna_insert(site) if s.is_role_token()))
        marked_state.strands['top'].mod5 = 'p'
        marked_state.strands['top'].mod3 = 'OH'
        marked = g.product(arm + '_marked', 'Blunt dUTP-marked cDNA duplex', K.MOLECULAR, state=marked_state)
        removed = g.product(arm + '_rna_fragments', 'RNase H-cleaved RNA', K.MOLECULAR)
        react(arm + '_second_strand', 'Replace the RNA with a dUTP-marked second strand', S.EXTENSION,
              ((first, R.TEMPLATE), (smm, R.CATALYST)), (marked, removed))
        g.mark_terminal(Terminal(removed.id, Disposition.UNRESOLVED,
                                 'RNA fragments left after RNase H; removal by later cleanups not quantified.'))
        beads1 = inp(arm + '_cdna_beads', 'AMPure XP beads', K.SELECTION)
        clean = g.product(arm + '_clean_cdna', 'Purified blunt cDNA', K.MOLECULAR, state=marked_state)
        waste1 = g.product(arm + '_cdna_waste', 'Supernatant and washes', K.WASTE)
        react(arm + '_cdna_cleanup', 'Purify the double-stranded cDNA', S.CLEANUP,
              ((marked, R.TEMPLATE), (beads1, R.SELECTION)), (clean, waste1), changes_molecule=False)
        g.discard(waste1, 'Bead cleanup supernatant and washes.')
        atl = inp(arm + '_atl', 'Kit A-tailing mix', K.CATALYST)
        ends = dA_tail_only(Construct(list(cdna_insert(site)), name='blunt cDNA'),
                            top_five_prime_phosphate=True, bottom_five_prime_phosphate=True)
        tailed_state = dA_tailed_scene(ends, label='INFERRED — dA-tailed cDNA')
        tailed = g.product(arm + '_tailed', 'dA-tailed cDNA', K.MOLECULAR, state=tailed_state)
        react(arm + '_tail', 'Add one 3′ dA to each blunt end', S.TAILING,
              ((clean, R.TEMPLATE), (atl, R.CATALYST)), (tailed,))
        adapter_scene = Scene()
        adapter_scene.strand('adapter', [role('indexed TruSeq adapter duplex'), Segment('3-prime T', 'T')],
                             label='3′-T adapter end')
        adapter_scene.overhang('adapter', '3-prime T', polarity='3-prime', owner='adapter')
        adapter = inp(arm + '_adapter', 'TruSeq RNA indexed adapter; family and member unassigned',
                      K.ADAPTER, state=adapter_scene)
        ligase = inp(arm + '_ligase', 'Kit ligation mix', K.CATALYST)
        adapted = g.product(arm + '_adapted', 'Adapter-ligated cDNA', K.MOLECULAR,
                            state=ligated_precursor(cdna_insert(site)), inferred=True)
        react(arm + '_ligate', 'INFERRED — ligate TruSeq adapters to both cDNA ends', S.LIGATION,
              ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (adapted,),
              geometry=AdapterLigationGeometry.known(
                  'cohesive', tailed_state, adapter_scene,
                  statement='The named kit joins single 3′-dA cDNA ends to 3′-T adapters. '
                            'Adapter bases use the official TruSeq templates; members are unassigned.'))
        beads2 = inp(arm + '_ligation_beads', 'AMPure XP beads, two rounds', K.SELECTION)
        clean2 = g.product(arm + '_clean_ligation', 'Purified adapter-ligated cDNA', K.MOLECULAR,
                           state=adapted.state)
        waste2 = g.product(arm + '_ligation_waste', 'Free adapter and washes', K.WASTE)
        react(arm + '_ligation_cleanup', 'Remove free adapter', S.CLEANUP,
              ((adapted, R.TEMPLATE), (beads2, R.SELECTION)), (clean2, waste2), changes_molecule=False)
        g.discard(waste2, 'Bead cleanup supernatant and washes.')
        ppc_stock = inp(arm + '_ppc_stock', 'Kit PCR Primer Cocktail', K.MOLECULAR)
        fwd = g.product(arm + '_ppc_p5', 'P5-end priming role in the cocktail', K.OLIGO)
        rev = g.product(arm + '_ppc_p7', 'P7-end priming role in the same cocktail', K.OLIGO)
        react(arm + '_describe_ppc', 'Represent the two priming roles of the cocktail', S.GENERIC,
              ((ppc_stock, R.TEMPLATE),), (fwd, rev), changes_molecule=False)
        pmm = inp(arm + '_pmm', 'Kit PCR master mix; does not copy past dUTP', K.CATALYST)
        label = ('INFERRED — treated library: A, G or C opposite cyc-A' if arm == 'treated'
                 else 'INFERRED — untreated a⁶A comparison library')
        amplified = g.product(arm + '_library', 'Amplified stranded library', K.LIBRARY,
                              state=library_scene(site, label), inferred=True)
        blocked = g.product(arm + '_pcr_carryover', 'Unamplified marked strands and template', K.MOLECULAR)
        react(arm + '_pcr', 'INFERRED — amplify the antisense-strand library', S.PCR,
              ((clean2, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (pmm, R.CATALYST)),
              (amplified, blocked),
              geometry=PCRGeometry.unavailable(
                  library(site), reason='The cocktail strands are not printed. The dUTP-marked strand '
                                        'is not copied, so the antisense cDNA strand founds the library.'))
        g.mark_terminal(Terminal(blocked.id, Disposition.UNRESOLVED,
                                 'Unamplified material co-present after PCR; fate unassigned.'))
        submitted = g.product(arm + '_submission', 'Sequenced ' + arm + ' library', K.LIBRARY,
                              state=amplified.state, inferred=True)
        react(arm + '_load', 'Sequence the library paired-end', S.GENERIC,
              ((amplified, R.TEMPLATE),), (submitted,), changes_molecule=False)
        lib = library(site)
        g.sequence(submitted, SequencingPlan(
            library=lib, primers=(TRUSEQ['R1'], TRUSEQ['R2']),
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={'Read 1': 'include', 'Read 2': 'include'},
            deposited_reads=DEPOSITS if arm == 'treated' else (),
            limitation=('Main Methods: HiSeq X10, paired-end 2 × 150. ' + (ARCHIVE + ' ' if arm == 'treated' else '')
                        + 'The study does not report index reads or the adapter index family; the '
                          'TruSeq contacts are inferred from the named kit.'),
        ))
        scope(KIT_SCOPE, *ids, submitted.id)

    g.annotate(Highlight('treated_rt', 'The variant arises while copying cyc-A',
                         'HIV reverse transcriptase places A, G or C opposite cyc-A. In the RNA '
                         'orientation these appear as T, C or G instead of A at the labelled site.'))
    for source, ids in reviewed.items():
        g.declare_reviewed_scope(tuple(ids), source)
    g.add_source_item(SourceItem('pending','Actual final main Methods needed; SI31 validation oligos and analytical RT screens are not assigned to core library. Workflow-only source scope.','No confirmed absence or complete source review.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'treated_ligate'))
    return g


def render_page():
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, WorkflowSection, assemble_page

    graph = protocol_graph().require_publishable()
    start = graph.materials['ip_rna']
    route = Workflow(MolecularState('a⁶A-enriched RNA after RIP', tuple(start.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('cyc_rna', 'Convert a⁶A to cyc-A',
         'Iodine treatment followed by mild base cyclizes the allyl-modified base. The flanking '
         'QRICH1 sequence is unchanged.'),
        ('treated_first_copy', 'Copy across the cyclized site',
         'HIV reverse transcriptase places A, G or C opposite cyc-A instead of T.'),
        ('treated_tailed', 'Make the dUTP-marked duplex and add 3′ dA',
         'The second strand carries dUTP. Each blunt end receives one dA for adapter ligation.'),
        ('treated_adapted', 'Ligate TruSeq adapters',
         'INFERRED — the forked adapters join both ends; adapter bases follow the named kit.'),
        ('treated_submission', 'Amplify the antisense-strand library',
         'The polymerase does not copy past dUTP, so the first-strand cDNA founds the library.'),
    ):
        route.react(title, graph.materials[key].state.rows(), name=title, note=caption)
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>Cells fed Se-allyl-l-selenohomocysteine install N⁶-allyladenosine (a⁶A) where '
        'methyltransferases would make m⁶A. After a⁶A-RIP, iodination converts a⁶A to cyc-A, '
        'which reverse transcriptase misreads. '
        '<a href="' + DOI_URL + '">Shu et al. 2020</a>. <a href="#sequencing-readout">Readout</a>.</p>',
        '<p>INFERRED — adapter, index and primer-site bases follow the TruSeq Stranded mRNA kit '
        'named by the study, not a study-specific order. The QRICH1 window illustrates one site '
        '(Figure 5g, RefSeq NM_017730.4).</p>',
        '<h2>From the enriched RNA to the treated library</h2>',
        workflow_panel(route, cls='long'),
        '<details><summary>Full HEK293T preparation, including the untreated comparison library</summary>',
        WorkflowSection('Complete molecular preparation'),
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">\n<h2>Sequencing readout</h2>',
        SequencingReadout(
            'treated_submission',
            caption='INFERRED — treated library with TruSeq Read 1 and Read 2 contacts',
            note='Read 1 is antisense to the RNA and Read 2 sense. A site is called when its '
                 'mismatch rate is at least 5 percentage points higher and 3-fold above the '
                 'untreated a6A library. In RNA orientation the reference A appears as T, C or G. '
                 'Index reads are not reported.').render_library(graph),
        '<h3>Untreated a⁶A comparison library</h3>',
        SequencingReadout(
            'ip_submission',
            caption='INFERRED — untreated comparison library; T opposite a⁶A',
            note='This library supplies the baseline mismatch rate at each site. Its input '
                 'counterpart is used for a6A peak calling.').render_library(graph),
        '</section>',
        '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p></main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check(); g = protocol_graph()
    c('Saved input is not drawn as an invented library', g.terminals['saved_input'].disposition,
      Disposition.UNRESOLVED)
    c('Cyclization follows iodination and quenching',
      (g.steps['cyclize'].inputs[0].material, g.steps['quench_iodine'].inputs[0].material),
      ('quenched', 'iodinated'))
    c('Untreated IP is not cyclized', g.steps['ip_prime'].inputs[0].material, 'untreated')
    c('Treated arm starts from recovered cyclized RNA', g.steps['treated_prime'].inputs[0].material,
      'recovered_cyclized_rna')
    c('Each library carries its own first-strand base class',
      tuple(next(s.top for s in g.sequencing[a + '_submission'].library
                 if s.name == 'candidate first-strand base') for a in ('ip', 'treated')), ('T', 'V'))
    c('Archive lengths stay with the treated deposit',
      (g.sequencing['treated_submission'].deposited_reads, g.sequencing['ip_submission'].deposited_reads),
      (DEPOSITS, ()))
    c('Published route passes the normal publication gate', g.publication_problems(), [])
    src = Source(sources_root() / Path(__file__).resolve().parents[1].name / 's41589-020-0526-9_main.pdf.txt',
                 'Published main PDF via institutional access; see MANIFEST.tsv')
    if have(c, src, label='published main Methods'):
        t = ' '.join(src.path.read_text().split())
        c('Methods name the TruSeq stranded kit and both RT substitutions',
          all(s in t for s in ('TruSeq-stranded mRNA library construction kit',
                               'RevertAid (Thermo Scientific) was used as the RT enzyme instead of Superscript II',
                               'HIV RT enzyme (Worthington) was used')), True)
        c('Methods give the 50 ng / 100 ng IP allocation',
          ('IP products (50 ng) were used for library preparation' in t and '100 ng IP products' in t), True)
    html = render_page()
    c('Readout follows the workflow', html.index('Complete molecular preparation') < html.index('id="sequencing-readout"'), True)
    c.report()


if __name__=='__main__':selftest()
