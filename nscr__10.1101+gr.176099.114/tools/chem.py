"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import MolecularState, Scene, Segment, Construct, Workflow, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_views import deposited_read_layouts, render_annotations
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from page import head, info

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

def retained_route(graph):
    start = graph.materials['maleimide_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('bound', 'Capture the tagged RNA–DNA chain',
         'The selected chain binds through the RNA-side biotin. Tagged broken DNA can also bind.'),
        ('rnase_product', 'Cleave the RNA leader',
         'The selected DNA and tagged RNA remnants are now separate molecules in the same reaction.'),
        ('released', 'Collect the released nascent DNA',
         'Fraction R carries the selected DNA onward. The tagged RNA and bead-bound background have separate fates.'),
        ('wga_amplified', 'Copy and amplify a selected DNA interval',
         'The recurring interval has universal primer regions in the representative amplified duplex.'),
        ('wga_trim_clean', 'Remove universal primer regions',
         'Follow the paired genomic interval. Its exact end geometry remains open.'),
        ('chip_tailed', 'Prepare opposing 3′ dA ends',
         'The compatible NEBNext reference conditions create acceptor ends for a dT adapter.'),
        ('library', 'Recover the NEBNext reference library',
         'The same genomic interval remains visible. Historical terminal oligo orders and contacts remain open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return workflow_panel(retained)


def render_page():
    import html
    from seqprimers import read_spec, read_spec_table

    first, second = experiment_graph(1), experiment_graph(2)
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             '<p>Both mates map the copied nascent-strand DNA. Coverage describes the distribution '
             'of the selected material around replication origins.</p>',
             read_spec_table(tuple(read_spec(read, '50 reported', 'Mapped nascent DNA '
                                             'after SEQX and NEBNext preparation', 'include')
                                   for read in ('Read 1', 'Read 2')),
                             'Experiment 1. The matched wild-type run stores fixed 50-base mates.'),
             read_spec_table(tuple(read_spec(read, '72 reported', 'Mapped nascent DNA '
                                             'after SEQXE and PrepX preparation', 'include')
                                   for read in ('Read 1', 'Read 2')),
                             'Experiment 2. The matched wild-type run also stores fixed '
                             '50-base mates. The reason for the difference remains open.')]
    parts.extend(['<h2>From the tagged RNA–DNA chain to the experiment 1 library</h2>',
                  retained_route(first)])
    parts.extend(('<details><summary>Matched wild-type archive layouts and source limits</summary>',
                  deposited_read_layouts(first.sequencing['library'], 'Experiment 1'),
                  deposited_read_layouts(second.sequencing['library'], 'Experiment 2'),
                  info(READOUT), info(CAVEAT), '</details>'))
    for experiment, graph in ((1, first), (2, second)):
        parts.extend([f'<details><summary>Full experiment {experiment} preparation and references</summary>',
                      workflow_panel(workflow_from_protocol_graph(graph, 'library')),
                      render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>'])
    parts.append('</main>')
    return '\n'.join(parts)

def selftest():
    from checks import Check
    from storage import sources_root
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('T4PNK is an actual catalyst port',next(p.role for p in g.steps['thiophosphate'].inputs if p.material=='thiophosphate_stock'),R.CATALYST)
    c('Maleimide is an actual molecular reagent',next(p.role for p in g.steps['maleimide'].inputs if p.material=='maleimide_stock'),R.STRUCTURAL)
    c('Original historical assembly obligation stays uncovered','unreviewed_assembly' in g.source_coverage,False)
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())

    second=experiment_graph(2)
    c('RNase digestion retains molecular material until physicalcollection',g.steps['rnase'].outputs,('rnase_product',))
    c('ReleasedR derives from physically collected post-RNase mixture',g.steps['collect_r'].inputs[0].material,'rnase_product')
    c('Captured RNA tag remains upstream in residual fraction',
      g.materials['residual'].state.strands['tagged RNA'].mod5, 'biotin-linked')
    c('Experiment1 retains original NEBNext librarybranch','NEBNextChIPSeq' in g.steps['library_prep'].label,True)
    c('Experiment2 retains original IntegenX librarybranch','IntegenXPrepX' in second.steps['library_prep'].label,True)
    c('Original yield-onlyKlenow is not an NGSlibrary reaction',all('Klenow' not in s.id for s in g.steps.values()),True)
    c('Original unamplified control split precedesWGA',g.steps['wga'].inputs[0].material,'wga_input')
    c('Fraction C collection follows neutralization',g.steps['collect_c'].inputs[0].material,'neutralize_alkali_product')
    for experiment, graph in ((1, g), (2, second)):
        selected, = graph.materials['released'].state.strands['nascent DNA'].segs
        route = ('wga_amplified', 'wga_trim_clean', 'library')
        c(f'Experiment {experiment} carries the selected interval through WGA and library handoff',
          all(any(segment is selected for segment in graph.materials[key].state.strands['top'].segs)
              for key in route), True)
        layout, = graph.sequencing['library'].deposited_reads
        archive = sources_root() / HERE.parent.name / f'sra-{layout.accession}-full.xml'
        if not archive.is_file():
            c.skip(f'Experiment {experiment} archive metadata', 'External source absent')
            continue
        record = ET.parse(archive)
        c(f'{layout.accession} identifies wild-type experiment {experiment} and fixed mate lengths',
          (record.findtext('.//SAMPLE/TITLE'),
           [(int(read.get('average')), read.get('stdev')) for read in record.findall('.//Statistics/Read')]),
          (f'wt exp{experiment} NSCR-SNS 129Sv MEF', [(size, '0') for _, size in layout.reads]))
    c.report()
def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role)),(product,),**kw)
    return product


def seqplex(g, template, experiment):
    standard = experiment == 1
    kit = 'SEQX' if standard else 'SEQXE'
    source = f'Sigma-Aldrich {kit} technical bulletin, product description and procedure'
    primers = g.input('wga_stock', 'SeqPlex primers with a semi-degenerate 3′ end and universal 5′ end',
                      K.MOLECULAR)
    catalyst = g.input('wga_synthesis_enzyme', 'SeqPlex library preparation enzyme E0531', K.CATALYST)
    core, = template.state.strands['nascent DNA'].segs
    left = Segment('Left universal region', 'XXXX...XXXX', placeholder=True)
    right = Segment('Right universal region', 'XXXX...XXXX', placeholder=True)
    first_copy = mixture(
        ('Selected daughter copy', (left, core, role('other end and full WGA arrangement open'))),
        ('Possible original material', (role('Selected original and other overlapping copies'),)),
    )
    primed = g.product('wga_primed', 'overlapping copies flanked by universal priming regions',
                       K.MOLECULAR, state=first_copy)
    g.react('wga', f'{kit} primer extension and displacement', S.EXTENSION,
            ((template, R.TEMPLATE), (primers, R.STRUCTURAL), (catalyst, R.CATALYST)), (primed,))

    mix_name = 'SP200 Amplification Buffer' if standard else 'A5112 Amplification Mix'
    mix = g.input('wga_pcr_mix', f'SeqPlex {mix_name}', K.MOLECULAR, source=source)
    primer = g.product('wga_pcr_primer', 'Universal amplification primer in the kit amplification reagent',
                       K.OLIGO)
    buffer = g.product('wga_pcr_buffer', 'Other formulation components of the same reagent',
                       K.CONDITION)
    g.react('wga_pcr_components', 'Identify the universal primer in the amplification reagent',
            S.GENERIC, ((mix, R.TEMPLATE),), (primer, buffer), changes_molecule=False,
            source=source)
    polymerase = g.input('wga_pcr_enzyme', 'SeqPlex DNA polymerase SP300', K.CATALYST)
    amplified = g.product('wga_amplified', 'amplified SeqPlex DNA', K.MOLECULAR,
                          state=Scene.duplex((left, core, right), label='Selected amplified SeqPlex duplex'))
    geometry = PCRGeometry.unavailable(
        primed.state, reason='The bulletin identifies a single primer species and universal landing regions. Exact bases and binding spans remain unresolved.',
        symmetric_species=True)
    g.react('wga_amplify', f'{kit} universal single-primer PCR', S.PCR,
            ((primed, R.TEMPLATE), (primer, R.STRUCTURAL), (polymerase, R.CATALYST),
             (buffer, R.CONDITION)),
            (amplified,), geometry=geometry)
    recovered = cleanup(g, 'wga_pcr_clean', 'SeqPlex GenElute cleanup after amplification',
                        amplified, amplified.state)

    removal = g.input('wga_removal_enzyme', 'SeqPlex primer-removal enzyme ' +
                      ('SP401' if standard else 'SR402'), K.CATALYST)
    if standard:
        state = Scene.duplex((core,), label='Paired interior after SEQX primer removal')
        state.note('top', 'Exact end positions and any incompletely trimmed copies remain open.')
    else:
        state = Scene()
        end = Segment('2-nt 3′ overhang', 'XX', placeholder=True, inferred=True, length_bp=2)
        state.strand('top', [core, end], label='primer-removed DNA', mod5='p')
        state.anneal('bottom', [core, end], to='top', pair=(core.name, core.name), label='', mod5='p')
    state.strand('other', [role('Release fragments, residual untrimmed DNA and reaction remnants')],
                 label='Independent reaction companions')
    trimmed = g.product('wga_trimmed', 'primer-removal reaction products', K.MOLECULAR, state=state)
    caption = f'{kit} enzymatic primer removal'
    if not standard:
        caption = 'INFERRED — ' + caption + ' and expected end geometry'
    g.react('wga_trim', caption, S.DIGESTION,
            ((recovered, R.TEMPLATE), (removal, R.CATALYST)), (trimmed,))
    cleaned = cleanup(g, 'wga_trim_clean', 'SeqPlex GenElute cleanup after primer removal',
                      trimmed, state)
    g.declare_reviewed_scope((
        'wga_stock', 'wga_synthesis_enzyme', 'wga', 'wga_pcr_mix', 'wga_pcr_components',
        'wga_pcr_primer', 'wga_pcr_enzyme',
        'wga_amplify', 'wga_pcr_clean_condition', 'wga_pcr_clean_step',
        'wga_removal_enzyme', 'wga_trim', 'wga_trim_clean_condition', 'wga_trim_clean_step',
    ), source)
    return cleaned


def nebnext_reference(g, x):
    source = 'NEBNext ChIP-Seq Library Prep Reagent Set E6200, v6.0 June 2016, §§1.1–1.8'
    core = next(part for part in x.state.strands['top'].segs if part.name == 'Selected nascent DNA interval')
    blunt = Scene.duplex((core,), label='Inferred selected blunt repair product')
    repaired = op(g, 'chip_end_repair', 'INFERRED — polish the selected WGA duplex',
                  S.END_REPAIR, x, blunt, 'T4 DNA polymerase, PNK and DNA polymerase I',
                  K.CATALYST, R.CATALYST)
    recovered = cleanup(g, 'chip_repair_clean', 'INFERRED — bead cleanup after end repair',
                        repaired, repaired.state)
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct((core,)), five_prime_phosphate=True,
                                               overhang_inferred=True))
    tail_enzyme = g.input('chip_tail_stock', 'Klenow exo-minus in the E6200 reference', K.CATALYST,
                          inferred=True, source=source)
    tail_nt = g.input('chip_tail_datp', 'Kit dATP for A-tailing', K.MOLECULAR,
                      inferred=True, source=source)
    extended = g.product('chip_tailed', 'Inferred duplex with opposing 3′ dA ends',
                         K.MOLECULAR, state=tailed, inferred=True)
    g.react('chip_tail', 'INFERRED — add opposing 3′ dA ends', S.TAILING,
            ((recovered, R.TEMPLATE), (tail_enzyme, R.CATALYST), (tail_nt, R.STRUCTURAL)),
            (extended,), source=source)
    tail_clean = cleanup(g, 'chip_tail_clean', 'INFERRED — recover the dA-tailed DNA',
                         extended, extended.state)
    geometry = reported_adapter_end(
        'Reference NEBNext Adaptor', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', substrate_scenes=(tailed,), inferred=True,
        statement='E6200 v6.0 ligates a NEBNext adaptor to dA-tailed DNA. Study oligo choice is unknown.',
    )
    adapter = g.input('chip_adapter', 'Compatible NEBNext hairpin adapter family', K.ADAPTER,
                      state=geometry.scenes[0], inferred=True, source=source)
    ligase = g.input('chip_ligase', 'Quick T4 DNA Ligase in the E6200 reference', K.CATALYST,
                     inferred=True, source=source)
    reference_library = Scene.duplex((
        Segment('Left adapter region unresolved', 'XXXX...XXXX', placeholder=True, inferred=True),
        core,
        Segment('Right adapter region unresolved', 'XXXX...XXXX', placeholder=True, inferred=True),
    ), label='INFERRED — paired library interval in the NEBNext reference')
    reference_library.note('top', 'The retained insert is shown between candidate terminal regions. '
                           'Exact adapter structures and occupied bonds remain open.')
    ligated = g.product('chip_ligated', 'Adapter-bearing SeqPlex DNA in the candidate kit route',
                        K.MOLECULAR, state=reference_library,
                        inferred=True)
    g.react('chip_ligate', 'INFERRED — ligate adapters to the prepared DNA', S.LIGATION,
            ((tail_clean, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=geometry, source=source)
    opened_view = Scene.duplex(tuple(reference_library.strands['top'].segs),
                               label='INFERRED — library interval after reference adapter opening')
    opened_view.note('top', 'USER opens the attached adapter in this reference route. The selected '
                     'DNA interval persists and the opened adapter sequence remains unassigned.')
    opened = op(g, 'chip_user', 'INFERRED — open the attached NEBNext adapter with USER',
                S.DIGESTION, ligated, opened_view,
                'USER in the E6200 NEBNext-adapter option', K.CATALYST, R.CATALYST)
    ready = cleanup(g, 'chip_ligation_clean', 'INFERRED — clean the opened ligation product',
                    opened, opened.state)
    f = g.input('chip_forward', 'Unassigned NEBNext PCR primer component', K.OLIGO)
    r = g.input('chip_reverse', 'Unassigned NEBNext indexed primer component', K.OLIGO)
    enzyme = g.input('chip_pcr_enzyme', 'Reference NEBNext Q5 Hot Start HiFi PCR mix',
                     K.CATALYST, inferred=True, source=source)
    pcr = g.product('chip_pcr', 'Amplified reference library and remaining reaction species',
                    K.MOLECULAR, state=ready.state, inferred=True)
    g.react('library_prep', 'INFERRED — amplify the NEBNextChIPSeq experiment 1 library',
            S.PCR, ((ready, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (enzyme, R.CATALYST)),
            (pcr,), geometry=PCRGeometry.unavailable(
                ready.state, reason='The E6200 manual supports several oligo sets. The historical '
                                    'study set, index and occupied primer contacts remain unassigned.'),
            source=source)
    g.annotate(DetailView(
        'library_prep', 'NEBNext ChIP-seq kit identity',
        'The named kit family had both an E6200 reagent set and an E6240 master-mix set. '
        'The E6200 path shown is a historical reference. The study does not select a SKU '
        'or a separately supplied oligo set.',
        pcr.state,
    ))
    result = cleanup(g, 'chip_pcr_clean', 'INFERRED — recover the amplified library with beads',
                     pcr, pcr.state)
    g.declare_reviewed_scope((
        'chip_end_repair_stock', 'chip_end_repair', 'chip_repair_clean_condition',
        'chip_repair_clean_step', 'chip_tail_stock', 'chip_tail_datp', 'chip_tail', 'chip_tail_clean_condition',
        'chip_tail_clean_step', 'chip_adapter', 'chip_ligase', 'chip_ligate', 'chip_user_stock',
        'chip_user', 'chip_ligation_clean_condition', 'chip_ligation_clean_step',
        'chip_forward', 'chip_reverse', 'chip_pcr_enzyme', 'library_prep',
        'chip_pcr_clean_condition', 'chip_pcr_clean_step',
    ), source)
    return result


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))

PAGE_FILE='nscr.html'
TITLE='NSCR'
NOTES='01_nscr.html'
SOURCE='Published Methods151–157/Fig1 and Supplemental Methods49–54; 10.1101/gr.176099.114.'
CAVEAT='Original experiment1/2 library branches remain distinct; SeqPlex steps follow the catalog-matched bulletins. The study kit lots are unresolved, and the experiment 2 end geometry is inferred from SEQXE. Historical library adapters and primers remain unresolved. RNA-DNA chimeras and brokenDNA background can both enter affinity capture. No ideal RNA-specific recovery or tag transfer to releasedDNA is asserted.'
READOUT = (
    'The published Methods specify paired 50-cycle reads for experiment 1 and 72-cycle '
    'reads for experiment 2 on HiSeq 2000. The matched wild-type deposits for both '
    'experiments store two fixed 50-base reads. The reason for the experiment 2 '
    'difference remains open.'
)
DEPOSITED_LAYOUTS = {
    experiment: DepositedReadLayout(
        run, (('Read 1', 50), ('Read 2', 50)), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for experiment, run in ((1, 'SRR1553170'), (2, 'SRR1553213'))
}
def protocol_graph():
    return experiment_graph(1)

def experiment_graph(experiment):
    if experiment not in (1,2):raise ValueError('original experiment1 or2 required')
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    x=g.input('cells','individual source WT or MCM2-deficient MEF preparation',K.MOLECULAR,state=pop('genomicDNA, nascent RNA-DNA chains and other cellular material'),primary=True)
    lysis_buffer = g.input('lysis_buffer', 'Published high-salt SDS lysis buffer', K.CONDITION)
    protease = g.input('lysis_stock', 'Proteinase K in the lysis reaction', K.CATALYST)
    lysate = g.product('lysis_product', 'Nucleic acids with proteolysis products and other debris',
                       K.MOLECULAR, state=pop('DNA/RNA and proteolysis products'))
    g.react('lysis', 'Lyse cells and digest proteins in the same reaction', S.DEPROTEINIZATION,
            ((x, R.TEMPLATE), (protease, R.CATALYST), (lysis_buffer, R.CONDITION)),
            (lysate,), source=g.authority)
    x = lysate
    x=cleanup(g,'phenol','Source phenol/chloroform extraction',x,x.state)
    x=cleanup(g,'trizol','Source TRIzol DNA recovery and washes; no RNase destruction of RNA leaders',x,pop('recovered DNA with possible RNA-DNA chains/carryover'))
    heat = g.input('denature_stock', 'Source heat denaturation programme; exact settings unresolved',
                   K.CONDITION)
    nascent = g.product('denature_nascent', 'Denatured nascent strands retaining RNA leaders',
                        K.MOLECULAR, state=pop('single-stranded nascent RNA–DNA chains'))
    other = g.product('denature_other', 'Other denatured genomic DNA and companions',
                      K.MOLECULAR, state=pop('single-stranded genomic DNA including breakage products'))
    g.react('denature', 'Heat-denature the recovered DNA', S.STRAND_SEPARATION,
            ((x, R.TEMPLATE), (heat, R.CONDITION)), (nascent, other))
    gradient_source = 'NSCR Supplemental Methods, Nascent Strand Capture and Release, step III'
    gradient = g.input('gradient_condition', 'Sucrose gradient fractionation',
                       K.SELECTION, source=gradient_source)
    selected = g.product('gradient', 'Pooled 400–2000 nt fractions before precipitation',
                         K.MOLECULAR, state=pop('size-selected RNA–DNA chains and broken genomic DNA'))
    excluded = g.product('gradient_waste', 'Unpooled sucrose-gradient fractions', K.MOLECULAR)
    g.react('gradient_step', 'Select and pool the reported sucrose-gradient fractions',
            S.SELECTION, ((nascent, R.TEMPLATE), (other, R.TEMPLATE), (gradient, R.SELECTION)),
            (selected, excluded), changes_molecule=False, source=gradient_source)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             'These fractions do not enter labeling; their later fate is unassigned.'))
    x = cleanup(g, 'gradient_precipitation', 'Recover pooled fractions by ethanol precipitation',
                selected, selected.state)
    g.declare_reviewed_scope(('gradient_precipitation_condition', 'gradient_precipitation_step'),
                             gradient_source)
    kinase = g.input('thiophosphate_stock', 'T4 polynucleotide kinase', K.CATALYST)
    endtag = 'Vector Laboratories MB-9001 User Guide LBL02301, p. 1; catalog-matched reference'
    donor = g.input('thiophosphate_donor', 'ATPγS thiophosphate donor in the MB-9001 reference',
                    K.MOLECULAR, source=endtag)
    nascent_window = Segment('Selected nascent DNA interval', 'XXXX...XXXX',
                             placeholder=True, inferred=True)
    modified_ends = Scene()
    modified_ends.strand('chimera', [role('RNA leader'), nascent_window],
                         mod5='thiophosphate', label='Labeled nascent RNA–DNA chain')
    modified_ends.strand('background', [role('genomic breakage product')],
                         mod5='thiophosphate', label='Labeled broken DNA')
    modified_ends.strand('remaining', [role('other chains and reaction remnants')],
                         label='Other physical material')
    phosphorylated = g.product('thiophosphate_product', 'Population after 5′ thiophosphate transfer',
                              K.MOLECULAR, state=modified_ends)
    g.react('thiophosphate', 'Transfer thiophosphate to labelable 5′ ends', S.CHEMICAL_CONVERSION,
            ((x, R.TEMPLATE), (kinase, R.CATALYST), (donor, R.STRUCTURAL)),
            (phosphorylated,), source=SOURCE + ' Donor identity supported by ' + endtag)
    g.declare_reviewed_scope(('thiophosphate_donor',), endtag)
    x = phosphorylated
    maleimide=g.input('maleimide_stock','Actual source biotin-maleimide SP1501 molecular supply; dose and whole covalent adduct unassembled',K.MOLECULAR)
    coupling=g.input('maleimide_conditions','Source MB9001 coupling conditions remain under historical-kit review; no numerical defaults',K.CONDITION)
    tagged_view = Scene()
    tagged_view.strand('chimera', [role('RNA leader'), nascent_window],
                       mod5='biotin-linked', label='Selected tagged RNA–DNA chain')
    tagged_view.strand('background', [role('Directly tagged broken DNA')],
                       mod5='biotin-linked', label='Separate candidate background')
    tagged_view.strand('remaining', [role('Possible uncoupled chains and reaction companions')],
                       label='Other physical material')
    tagged=g.product('maleimide_product','Source5primebiotin-linked RNA-DNA/brokenDNA classes and possible uncoupled molecules',K.MOLECULAR,state=tagged_view)
    g.react('maleimide','Source biotin-maleimide coupling, not a buffer-only condition',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(maleimide,R.STRUCTURAL),(coupling,R.CONDITION)),(tagged,))
    x=tagged
    beads=g.input('beads','source NEBS1420S streptavidin beads',K.SELECTION)
    bound=g.product('bound','captured tagged chains; possible background/carryover',K.MOLECULAR,state=x.state)
    flow=g.product('flowthrough','source collected F flowthrough fraction',K.MOLECULAR,state=pop('unbound molecules and carryover; composition unquantified'))
    g.react('capture','Source1hRT BufferA streptavidin capture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.STORED,'Source F comparison fraction is collected, not physically discarded.'))
    bound=cleanup(g,'wash','Source BufferA/B then4Murea70C5min,20xSSC twice70C10min,TE/RNB washes',bound,bound.state)
    condition=g.input('mock_condition','source200µl RNB15minRT without RNase',K.CONDITION)
    b=g.product('mock_retained','retained beads after mock wash',K.MOLECULAR,state=bound.state)
    w=g.product('mock_w','source collected W mock-wash supernatant',K.MOLECULAR,state=pop('mock released molecules/background; composition unquantified'))
    g.react('mock','Source15minRT mock wash then physical supernatant collection',S.CLEANUP,((bound,R.TEMPLATE),(condition,R.CONDITION)),(b,w));g.mark_terminal(Terminal(w.id,Disposition.STORED,'Source W comparison fraction.'))
    release_source = 'Published NSCR Supplemental Methods, step VI, RNase I and collection of fractions R and C'
    release_mixture = Scene()
    release_mixture.strand('nascent DNA', (nascent_window,),
                          label='Candidate DNA released by cleavage of its RNA leader')
    release_mixture.strand('tagged RNA', (role('Cleaved RNA leader, retaining the upstream tag'),),
                          mod5='biotin-linked', label='Independent bead-associated candidate')
    release_mixture.strand('background', (role('Directly tagged broken DNA and other retained material'),),
                          label='Separate bead-associated background')
    b=op(g,'rnase','Digest RNA leaders without yet collecting the supernatant',
         S.DIGESTION,b,release_mixture,'Source RNase I (Fermentas EN0601) in RNB',K.CATALYST,R.CATALYST)
    recovered_view = Scene()
    recovered_view.strand('nascent DNA', release_mixture.strands['nascent DNA'].segs,
                          label='Selected single-stranded DNA in the R supernatant')
    recovered_view.strand('carryover', (role('Possible co-recovered RNA, DNA and reagent companions'),))
    bead_view = Scene()
    for name in ('tagged RNA','background'):
        item = release_mixture.strands[name]
        bead_view.strand(name, item.segs, mod5=item.mod5, label=item.label)
    sep=g.input('release_condition','Physical collection of RNase supernatant',K.CONDITION,
                source=release_source)
    released=g.product('released','Source R supernatant',K.MOLECULAR,state=recovered_view,
                       source=release_source)
    residual=g.product('residual','Post-R retained beads',K.MOLECULAR,state=bead_view,
                       source=release_source)
    g.react('collect_r','Collect source R supernatant after RNase reaction',S.CLEANUP,((b,R.TEMPLATE),(sep,R.CONDITION)),(released,residual),source=release_source)
    residual=cleanup(g,'residual_tewash','Source residual-bead1mlTEwash before alkali',residual,residual.state)
    alkaline = op(g, 'alkali', 'Treat the retained bead fraction with alkali',
                   S.CHEMICAL_CONVERSION, residual,
                   pop('alkaline bead suspension, released material and unresolved remnants'),
                   '100 µL of 0.4 N NaOH for 5 min at room temperature')
    residual = op(g, 'neutralize_alkali', 'Neutralize the bead suspension before collecting fraction C',
                  S.QUENCHING, alkaline,
                  pop('neutralized suspension with released and bead-associated material'),
                  '100 µL of 0.4 N HCl')
    ccond=g.input('column_collection','Source post-neutralization supernatant collection',K.CONDITION)
    column=g.product('column_c','source collected C supernatant',K.MOLECULAR,state=pop('alkali-recovered column supernatant; exact DNA/RNA/remnant recovery and bead carryover unquantified'))
    column_beads=g.product('column_beads','retained column beads after C collection',K.MOLECULAR,state=pop('retained bead-associated material after alkali; recovery unquantified'))
    g.react('collect_c','Source physical C-supernatant recovery after NaOH/HCl',S.CLEANUP,((residual,R.TEMPLATE),(ccond,R.CONDITION)),(column,column_beads))
    g.mark_terminal(Terminal(column.id,Disposition.STORED,'Source collected C comparison fraction.'))
    g.mark_terminal(Terminal(column_beads.id,Disposition.UNRESOLVED,'Physical residual beads; downstream disposition unassigned.'))
    splitcond=g.input('aliquot_condition','Source save unamplified fractionR aliquot before WGA',K.CONDITION)
    control=g.product('unamplified_control','saved unamplified R control',K.MOLECULAR,state=released.state)
    wga_input=g.product('wga_input','remaining R selected for WGA',K.MOLECULAR,state=released.state)
    g.react('split_r','Source unamplified R control aliquot separation before amplification',S.SPLIT,((released,R.TEMPLATE),(splitcond,R.CONDITION)),(control,wga_input),changes_molecule=False,reason='Physical source aliquot division, exact fraction unassigned.')
    g.mark_terminal(Terminal(control.id,Disposition.STORED,'Source saved unamplified R control; no synthetic library route assigned.'))
    x = seqplex(g, wga_input, experiment)
    if experiment == 1:
        x = nebnext_reference(g, x)
    else:
        prep_x_window = Scene.duplex((nascent_window,), label='Paired insert region of the selected PrepX library')
        prep_x_window.note('top', 'Native adapter, insert ends and primer contacts remain open.')
        x = op(g, 'library_prep', 'Source IntegenXPrepXDNAChIP experiment2 library preparation',
               S.MAGIC, x, prep_x_window,
               'Aggregate historical PrepX reagent allocations', K.MOLECULAR, R.STRUCTURAL)
        g.declare_reviewed_scope(('library_prep', 'library_prep_stock'),
                                 'Published NSCR Results, experiment 2 names the PrepX DNA ChIP kit. '
                                 'The declaration covers the kit role only.')
        prep_x_reference = dA_tailed_scene(EndPreparedDuplex(
            Construct((role('Comparator duplex insert; bases and length unassigned'),)),
            overhang_inferred=True,
        ), label='INFERRED — same-named PrepX ChIP-seq comparator')
        g.annotate(DetailView(
            'library_prep', 'INFERRED — PrepX ChIP-seq adenylation reference',
            'Koronowski et al. (2019), STAR Methods, ChIP-Sequencing, explicitly describes the '
            'PrepX Illumina ChipSeq kit on Apollo 324 with PrepX Complete ILMN DNA barcodes. '
            'Its end-repaired and adenylated DNA is recovered before ligation of barcoded adapters. '
            'The NSCR kit revision, actual adapter and bead-selection route remain open.',
            prep_x_reference))
    final=g.product('library','source sequencing library handoff',K.LIBRARY,state=x.state)
    sequencing_mode = 'high output' if experiment == 1 else 'rapid sequencing'
    cond=g.input('handoff_condition',
                 f'Illumina HiSeq 2000, {sequencing_mode} mode, at the Harvard Medical School Biopolymers Facility',
                 K.CONDITION, source='Published Results, experiment 1 and experiment 2; Methods, Illumina sequencing')
    g.react('handoff','Original source library endpoint',S.GENERIC,((x,R.TEMPLATE),(cond,R.CONDITION)),(final,),changes_molecule=False,reason='Typed acquisition handoff only; not a new chemical operation.')
    reads = ('Read 1', 'Read 2')
    cycles = 50 if experiment == 1 else 72
    g.sequence(final, SequencingPlan(
        acquired_roles=reads,
        read_lengths={read: cycles for read in reads},
        read_uses={read: 'Align to the mouse mm9 reference for coverage profiles and peak calling.'
                   for read in reads},
        deposited_reads=(DEPOSITED_LAYOUTS[experiment],),
        limitation=f'The published Results identify {sequencing_mode} mode, and the Methods '
                   'specify paired-end cycles on HiSeq 2000. The defining article deposits '
                   'sequence data under PRJNA258088 and processed coverage tracks under '
                   'GSE64933. The corresponding wild-type archived run stores two fixed 50-base '
                   'reads. The relationship between the experiment 2 Methods '
                   'cycle counts and deposited bases remains open. The later detailed protocol '
                   'recommends paired 100-base reads '
                   'for subsequent experiments. Historical primer-binding sites and '
                   'index acquisition remain open.'))
    # Actual reviewed six-step/control/WGA scope; exact historical library
    # manufacturing and its supplier applicability remain unaccounted.
    g.declare_reviewed_scope(('cells','lysis_stock','lysis_buffer','lysis','phenol_condition','phenol_step','trizol_condition','trizol_step','denature_stock','denature','gradient_condition','gradient_step','thiophosphate_stock','thiophosphate','maleimide_stock','maleimide_conditions','maleimide','beads','capture','wash_condition','wash_step','mock_condition','mock','rnase_stock','rnase','release_condition','collect_r','residual_tewash_condition','residual_tewash_step','alkali_stock','alkali','neutralize_alkali_stock','neutralize_alkali','column_collection','collect_c','aliquot_condition','split_r','handoff_condition','handoff','library'),g.authority)
    pending(g,'Exact SeqPlex primers and study revisions, historical NEBNextChIPSeq and IntegenXPrepX documents, and detailed NSCR method. Supplemental Mbd3 locus primers serve the artificial RNA–DNA control, with no demonstrated contact on native recovered strands.')
    return g
