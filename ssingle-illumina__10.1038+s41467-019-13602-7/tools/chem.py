"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, iupac_complement, oligo,
                      panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                           InputRole as R, MaterialKind as K, ProtocolGraph,
                           SequencingPlan, SourceCoverage, SourceItem, StepKind as S, Terminal)
from pcr import PCRGeometry, PrimerExtension
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, *, kind=K.MOLECULAR):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', kind, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def retained_route(graph):
    start = graph.materials['tailing_input']
    workflow = Workflow(MolecularState('Fragmented K562 DNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('cap_a_product', 'Mark the accessible native 3′ end with poly(A)',
         'TdT tags accessible 3′ hydroxyls, and a dideoxynucleotide caps the tail. '
         'MNase-created 3′ phosphates lack the hydroxyl required for tagging.'),
        ('linear', 'Copy the tagged strand',
         'The mixed-sugar primer binds the A tail. The copy retains the primer and ends '
         'in a new DNA 3′ hydroxyl.'),
        ('cap_c_product', 'Add a poly(C) tract to the new DNA end',
         'The C tract creates a binding window for P5G10. The dideoxy cap remains at the '
         'end of the tailed parent.'),
        ('first_pcr_copy_mix', 'Copy from the C-tailed end',
         'P5G10 starts the first daughter. A copy that reaches the linear primer’s dT block '
         'creates the dA window used by P7T12.'),
        ('second_pcr_copy_mix', 'Add the second sequencing arm',
         'P7T12 initiates a complementary copy. A daughter that reaches the far end also '
         'carries the complement of the fixed P5G10 region.'),
        ('library_loading', 'Recover the amplified library',
         'The two primer-derived regions are carried into the recovered stock. The exact '
         'register of the degenerate anchors and the full insert pairing remain open.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    from protocol_views import deposited_read_layouts, render_annotations

    g = protocol_graph()
    endpoint = 'library_loading'
    plan = g.sequencing[endpoint]
    return '\n'.join((
        head(TITLE), '<main class="wrap"' + (' data-protocol-complete="true"' if g.publishable else '') + '><h1>SSiNGLe-ILM</h1>',
        f'<p><a href="{NOTES}">Research notes</a></p>',
        '<p>The K562 Illumina library maps accessible genomic DNA 3′ ends.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                         'The analysis selects a 10-G prefix and aligns both mates.', 'include'),
            sp.read_spec('Read 2', plan.read_lengths['Read 2'],
                         'The analysis selects a 12-T prefix and calls the break at the first base after it.',
                         'include'),
        ), 'The Methods describe paired-end 150-base sequencing and the prefixes used for break calling.'),
        '<p>The matched K562 imatinib replicate lists HiSeq X Ten and stores mates '
        'of 140 and 138 bases. A prior bounded sample of those files rarely showed the '
        'published prefixes. The file processing stage, native read-primer sites '
        'and index acquisition remain open.</p>',
        '<h2>Mark native DNA ends and build the library</h2>',
        retained_route(g),
        '<details><summary>Full K562 library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, endpoint)), '</details>',
        '<details><summary>Source oligos and reference primer contacts</summary>', *oligos(),
        panel(linear_primer_contact().rows(),
              caption='INFERRED — the terminal ribothymidines pair in a local poly(A) window. '
                      'Tail length, cap position and full primer register remain open.'),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Read filtering and K562 archive evidence</summary>',
        deposited_read_layouts(plan), info(plan.limitation),
        '<p>The released filter uses explicit prefix arguments. With the published '
        '10-G and 12-T flags, it requires a different base immediately after each flag, '
        'then clips the flags before alignment. The example wrapper leaves those arguments '
        'unspecified. The processing history of the archived mates remains open. '
        '<a href="https://github.com/huifencao/DB-Nature_Communications-2019/blob/master/1_filter_paired.flags.pl">Author filter</a></p>',
        info(f'<a href="{GEO_EXAMPLE}">K562 sample GSM4126144</a>'), '</details>',
        '<details><summary>Parallel no-MNase DNA quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'hmw_dna_clean'), reference=True), '</details>',
        '<details><summary>Final library concentration check</summary>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'library_qa', stop_steps={'library_qa_allocate'}), reference=True),
        '</details></main>',
    ))

import illumina as il
import seqprimers as sp
PAGE_FILE='ssingle-illumina.html'
TITLE='SSiNGLe-ILM — native3-prime-OH tails and chimeric-primer copying'
NOTES='01_ssingle-illumina.html'
SOURCE='<a href="https://doi.org/10.1038/s41467-019-13602-7">Cao et al. (2019)</a>; published PMC6925131 principle77/rationale93 and preparationMethods203–223.'
GEO_EXAMPLE = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4126144'
K562_DEPOSIT = DepositedReadLayout(
    'SRR10298718', (('Read 1', 140), ('Read 2', 138)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR10298718',
)
P5G10=il.NEBNEXT_UNIVERSAL_PRIMER+'G'*10+'HN'
P7T12=il.P7+'CGTGAT'+il.TRUSEQ_READ2+'T'*12+'VN'
SOURCE_OLIGO_EXCEPTIONS={'linear_primer':'Defining source specifies oligo-d(T)50-r(T)3 in prose, not a literal53T sequence. Model retains53physical thymine nucleotides with50deoxy/3ribo sugars; exactsourceprose, backbonewidth and sugarblocks checked locally. Narrow quantified mixed-sugar transcription exception, not replacement ofrTbyDNA-TorRNA-U.'}
@dataclass(frozen=True)
class ChimericPrimerState:
    deoxy_count:int=50
    ribo_count:int=3
    base:str='T'
    def __post_init__(self):
        if (self.deoxy_count,self.ribo_count,self.base)!=(50,3,'T'):raise ValueError('sourcechimericprimer requires50deoxyT plus3riboT')
    @property
    def backbone(self):return self.base*(self.deoxy_count+self.ribo_count)
    @property
    def sugar_blocks(self):return((0,50,'2-deoxyribose'),(50,53,'ribose'))

def chimeric_primer():
    p=ChimericPrimerState();sc=Scene();sc.strand('primer',[Segment('source50deoxythymidines',p.backbone[:50]),Segment('source3RIBOthymidines',p.backbone[50:],note='Thymine bases on RIBOSE, notDNA-T orRNA-U')],label='Source dT50-rT3: two distinct sugar tracts',mod3='RNA3OH; source free-primer TdT resistance is substrate-class behavior, not a missing3OH');return sc

def linear_primer_contact():
    source_primer = ChimericPrimerState()
    terminal = Segment('terminal ribothymidines', source_primer.backbone[-source_primer.ribo_count:],
                       note='Thymine bases on ribose')
    template = Segment('window within the native DNA polyA tail', revcomp(terminal.top),
                       inferred=True)
    scene = Scene()
    scene.strand('native tail', [template], label='Local window within the variable polyA tail')
    scene.anneal('chimeric primer', [terminal], to='native tail',
                 pair=(terminal.name, template.name), mod3='RNA 3′ OH')
    return scene


def primer_parts(name,seq):
    return [Segment(name+' fixed body',seq[:-2]),Segment(name+' degenerate anchor',seq[-2:],placeholder=True)]

def read_primer_reference(library, strand, primer, expected_prefix):
    """Check a canonical sequencing primer against the retained regional end."""
    retained = library.strands[strand].segs[0]
    offset = retained.top.index(primer.seq)
    reference = Construct((
        Segment('Compatible primer site', retained.top[offset:offset + len(primer.seq)], inferred=True),
        Segment('First bases after the primer', retained.top[offset + len(primer.seq):], inferred=True),
    ))
    hit = sp.locate(reference, primer)
    if hit is None or hit.free5 or hit.reads != expected_prefix:
        raise ValueError(f'{primer.name} must land directly before the reported {expected_prefix} prefix')
    view = Scene.duplex(list(reference), label='INFERRED — representative complementary sequencing region')
    view.anneal('reference primer', [Segment(primer.name, primer.seq, inferred=True)],
                to='bottom', pair=(primer.name, "Compatible primer site'"),
                label='INFERRED — compatible sequencing primer')
    return view

def p5g10_contact():
    """Compatible junction class for the G tract and printed HN anchor."""
    scene = Scene()
    g_run = P5G10[-12:-2]
    primer = Segment('P5G10 G tract', g_run)
    anchor = Segment('P5G10 HN anchor', P5G10[-2:], placeholder=True)
    boundary = Segment('Compatible pre-tail bases', iupac_complement(anchor.top)[::-1],
                       placeholder=True, inferred=True)
    tail = Segment('complementary window within variable polyC tail', revcomp(g_run), inferred=True)
    scene.strand('polyC template', [boundary, tail], label='Compatible copy-to-tail boundary')
    scene.anneal('P5G10 contact', [primer, anchor], to='polyC template',
                 pair=(primer.name, tail.name), label='P5G10 tract and 3′ anchor')
    scene.note('P5G10 contact', 'At this boundary H pairs to a non-C base immediately '
                                 'before the C tract. The occupied native register and tail extent remain open.')
    return scene



def p7t12_contact(first_copy, primer):
    """Compatible junction class for the T tract and printed VN anchor."""
    copied_interval = first_copy[-1]
    anchor = Segment('P7T12 VN anchor', P7T12[-2:], placeholder=True)
    boundary = Segment('Compatible bases before copied dA', iupac_complement(anchor.top)[::-1],
                       placeholder=True, inferred=True)
    scene = Scene()
    scene.strand('first copy', [*first_copy[:-1], boundary, copied_interval],
                 label='Compatible boundary on the P5G10-initiated daughter')
    scene.anneal('P7T12 contact', [primer, anchor], to='first copy',
                 pair=(primer.name, copied_interval.name), label='P7T12 tract and 3′ anchor')
    scene.note('first copy', 'This case requires copying into the original deoxy-T block. '
               'V pairs to a non-A base immediately before the copied dA tract.')
    return scene

def oligos():
    return [oligo('P5G10',primer_parts('P5G10',P5G10)),oligo('P7T12',primer_parts('P7T12',P7T12)),'<p>Chimeric linear primer as written: oligo-d(T)50-r(T)3; three terminal ribothymidines are preserved as RNA chemistry.</p>']
@dataclass(frozen=True)
class EndHistory:
    stage:str
    def __post_init__(self):
        if self.stage not in {'nuclei','fragmented','denatured','polya','blocked_A','linear','polyc','blocked_C','library'}:
            raise ValueError('unsupported SSiNGLe stage')
    def rows(self):
        sc=Scene()
        if self.stage in {'nuclei','fragmented','denatured','polya','blocked_A'}:
            parts=[role('native break-bearing genomic DNA')]
            if self.stage in {'polya','blocked_A'}:
                parts.extend((
                    role('Remainder of the variable TdT poly(A) tail'),
                    Segment('Local poly(A) window', 'A' * ChimericPrimerState().ribo_count,
                            inferred=True),
                ))
            if self.stage == 'blocked_A':
                parts.append(Segment('Terminal dideoxynucleotide', 'N', placeholder=True,
                                     note='One of four reported bases, sample identity open.'))
            sc.strand('native', parts, label='Native eligible break end',
                      mod3='ddN; lacks 3′ OH' if self.stage == 'blocked_A' else '3′ OH')
            if self.stage!='nuclei':sc.strand('mnase',[role('MNase fragment end; exact sequence unassigned')],label='artificial fragmentation-end class',mod3='phosphate; not a TdT3OH substrate in selected source route')
        else:
            if self.stage=='library':
                sc.strand('library',[role('source P5G10-derived end'),role('genomic copied sequence'),role('P7T12-derived end; complete assembly and index meaning unassigned')],label='source PCR library roles')
            else:
                primer = ChimericPrimerState()
                parts = [
                    Segment('primer-derived 50 deoxythymidines', primer.backbone[:primer.deoxy_count]),
                    Segment('primer-derived 3 ribothymidines', primer.backbone[primer.deoxy_count:],
                            note='Thymine bases on ribose, internal after DNA extension'),
                    role('newly copied genomic DNA'),
                ]
                if self.stage in {'polyc','blocked_C'}:
                    parts.extend((
                        role('Remainder of the variable TdT poly(C) tail'),
                        Segment('Local poly(C) window for the fixed P5G10 tract',
                                revcomp(P5G10[-12:-2]), inferred=True),
                    ))
                if self.stage == 'blocked_C':
                    parts.append(Segment('Terminal dideoxycytidine', 'C', inferred=True,
                                         note='A represented capped product has a terminal ddC.'))
                sc.strand('copy', parts, label='Extended DNA/RNA chimeric product',
                          mod3='ddC; lacks 3′ OH' if self.stage == 'blocked_C' else 'DNA 3′ OH')
            sc.strand('originals',[role('original genomic strands retain polya/ddN caps or MNase3P; no new polyc assigned')],label='original DNA remains a distinct physical class')
            sc.strand('free_primer',[role('possible residual free dT50-rT3 primer; terminal RNA, no polyc assigned')],label='RNA-ended free-primer class; recovery unquantified')
        return sc.rows()

def step(g,i,label,kind,x,reagent,typ,port,state,extra=()):
    r=g.input(i+'_reagent',reagent,typ);y=g.product(i+'_product',label,K.MOLECULAR,state=state);g.react(i,label,kind,((x,R.TEMPLATE),(r,port))+tuple(extra),(y,));return y

def million_nucleus_aliquot(g, key, nuclei, operation):
    selected = g.product(key + '_selected', f'One million nuclei for {operation}',
                         K.MOLECULAR, state=nuclei.state)
    other = g.product(key + '_other', 'Other million-nucleus aliquots, when present',
                      K.MOLECULAR, state=nuclei.state)
    g.react(key, f'Prepare separate million-nucleus aliquots before {operation}', S.SPLIT,
            ((nuclei, R.TEMPLATE),), (selected, other))
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Sibling aliquots outside this representative preparation.'))
    return selected


def recover_dna(g, prefix, template, state, *, kind=K.MOLECULAR):
    protein = step(g, prefix + 'proteinase', 'Proteinase K at 55 °C and 65 °C',
                   S.DEPROTEINIZATION, template, 'source proteinase K',
                   K.CATALYST, R.CATALYST, template.state)
    pellet = cleanup(g, prefix + 'dna_precipitate',
                     'Recover the KCl/isopropanol DNA pellet by centrifugation',
                     protein, state)
    washed = cleanup(g, prefix + 'dna_ethanol_wash',
                     'Wash the DNA pellet in cold 70% ethanol and vacuum-dry',
                     pellet, state)
    water = g.input(prefix + 'dna_resuspend_water', '40 µl water', K.CONDITION)
    dissolved = g.product(prefix + 'dna_resuspended', 'Dissolved DNA pellet before bead cleanup',
                          K.MOLECULAR, state=state)
    g.react(prefix + 'dna_resuspend', 'Dissolve the DNA pellet in 40 µl water', S.GENERIC,
            ((washed, R.TEMPLATE), (water, R.CONDITION)), (dissolved,), changes_molecule=False)
    g.declare_reviewed_scope(
        tuple(prefix + suffix for suffix in (
            'dna_precipitate_condition', 'dna_precipitate_step', 'dna_ethanol_wash_condition',
            'dna_ethanol_wash_step', 'dna_resuspend_water', 'dna_resuspend')),
        'Published Methods, MNase fragmentation and DNA purification.')
    return cleanup(g, prefix + 'dna_clean',
                   'Purify dissolved DNA with two sample volumes of VAHTS DNA Clean Beads',
                   dissolved, state, kind=kind)


def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Published PMC6925131 native-break K562 Illumina branch; preparation203–223,rationale77/93')
    cells=g.input('cells','source K562 cells; native-break branch without optional nuclease/SAP controls',K.MOLECULAR,state=EndHistory('nuclei'),primary=True)
    fixed=step(g,'fix','1%formaldehyde10min',S.CROSS_LINKING,cells,'source formaldehyde fixation',K.CONDITION,R.CONDITION,cells.state)
    stopped=step(g,'quench','Source prints1.375Mglycine5min; no concentration correction invented',S.QUENCHING,fixed,'source glycine quench',K.CONDITION,R.CONDITION,fixed.state)
    nuclei=cleanup(g,'nuclei','Cell collection/PBSwash;PIPES/KCl/NP40lysis;MNase-buffer nuclear washes',stopped,stopped.state)
    nuclei = million_nucleus_aliquot(g, 'sds_aliquot', nuclei, 'SDS permeabilization')
    permeabilized = step(g, 'sds', 'Permeabilize the selected cell-line nuclei in 0.3% SDS at 37 °C for 1 h',
                         S.PERMEABILIZATION, nuclei, 'SDS', K.CONDITION, R.CONDITION, nuclei.state)
    triton_treated = step(g, 'sds_triton', 'Add Triton X-100 to 1.8% and incubate for 5 min at room temperature',
                          S.QUENCHING, permeabilized, 'Triton X-100', K.CONDITION, R.CONDITION,
                          permeabilized.state)
    nuclei = cleanup(g, 'sds_clean', 'Collect the treated nuclei and wash twice with MNase buffer',
                     triton_treated, triton_treated.state)
    control = g.product('hmw_nuclei', 'Parallel nuclei for no-MNase HMW DNA preparation',
                        K.MOLECULAR, state=nuclei.state)
    production = g.product('production_nuclei', 'Nuclei for the selected MNase preparation',
                           K.MOLECULAR, state=nuclei.state)
    g.react('preparation_paths', 'Represent parallel fragmented and no-MNase DNA preparations',
            S.SPLIT, ((nuclei, R.TEMPLATE),), (production, control))
    nuclei = million_nucleus_aliquot(g, 'mnase_aliquot', production, 'MNase digestion')
    digested=step(g,'mnase','MNase/RNAIf30min on ice; source150–500bp preparation',S.DIGESTION,nuclei,'source1200–3000U MNase and200U RNAIf',K.CATALYST,R.CATALYST,EndHistory('fragmented'))
    stopped=step(g,'stop_mnase','EDTA/SDS stop; products remain until DNA recovery',S.QUENCHING,digested,'source EDTA and nuclei lysis buffer',K.CONDITION,R.CONDITION,digested.state)
    dna = recover_dna(g, '', stopped, EndHistory('fragmented'))
    hmw_lysis = step(g, 'hmw_lysis', 'EDTA/SDS lytic permeabilization without MNase', S.PERMEABILIZATION, control,
                     'source EDTA and nuclei lysis buffer', K.CONDITION, R.CONDITION, control.state)
    hmw = recover_dna(g, 'hmw_', hmw_lysis, molecule(
        'recovered unfragmented source DNA', (role('parallel high-molecular-weight DNA'),)), kind=K.QC)
    g.mark_terminal(Terminal(hmw.id, Disposition.QC,
                             'Source parallel HMW check, separate from the selected 100 ng MNase product.'))
    qc_source = 'Published SSiNGLe Methods, MNase fragmentation and DNA purification, PMC6925131 line 211'
    gel_input = g.product('dna_gel_aliquot', 'Separate purified DNA aliquot for agarose sizing', K.QC)
    qubit_input = g.product('dna_qubit_aliquot', 'Separate purified DNA aliquot for Qubit', K.QC)
    selected = g.product('tailing_input', '100 ng selected fragmented DNA for tailing',
                         K.MOLECULAR, state=dna.state)
    reserve = g.product('dna_stock', 'Untransferred purified DNA stock',
                        K.MOLECULAR, state=dna.state)
    g.react('dna_allocate', 'Allocate purified fragmented DNA to the assays and the tailing reaction',
            S.SPLIT, ((dna,R.TEMPLATE),), (gel_input,qubit_input,selected,reserve), source=qc_source)
    for key, aliquot, assay, result in (
        ('input_gel', gel_input, '1% agarose gel', 'Fragment size distribution checked'),
        ('input_qubit', qubit_input, 'Qubit 3.0 with dsDNA HS Assay kit', 'DNA concentration measured'),
    ):
        instrument = g.input(key + '_assay', assay, K.CONDITION, source=qc_source)
        measured = g.product(key + '_measured', result, K.QC)
        g.react(key + '_measure', result, S.GENERIC,
                ((aliquot,R.TEMPLATE),(instrument,R.CONDITION)), (measured,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
        g.declare_reviewed_scope((instrument.id,key + '_measure'),qc_source)
    g.mark_terminal(Terminal(reserve.id,Disposition.UNRESOLVED,'Untransferred DNA stock.'))
    dna = selected
    denatured=step(g,'denature_a','95C5min then ice before TdT',S.THERMAL_TREATMENT,dna,'source TdTbuffer/CoCl2',K.CONDITION,R.CONDITION,EndHistory('denatured'))
    tailed=step(g,'polya','TdT/dATP37C30min; only eligible native3OH class shown',S.TAILING,denatured,'Actual5U TdT forA-tailing',K.CATALYST,R.CATALYST,EndHistory('polya'),extra=((g.input('datp','Actual2µl10mMdATP forILM',K.MOLECULAR),R.STRUCTURAL),))
    ddnt=g.input('ddntp','Actual2µl10mMddNTP; sourcechoiceamongfourmembersunassigned',K.MOLECULAR)
    capped=g.product('cap_a_product','ActualA-tail blocking with carriedTdT; residualuncappedfractionunassigned',K.MOLECULAR,state=EndHistory('blocked_A'))
    g.react('cap_a','ActualddNTPaddition37°C30min; carriedA-tailTdT, nofreshenzyme',S.TAILING,((tailed,R.TEMPLATE),(g.materials['polya_reagent'],R.CATALYST),(ddnt,R.STRUCTURAL)),(capped,))
    stopped=step(g,'stop_a','70C10min TdT inactivation',S.THERMAL_TREATMENT,capped,'70C10min',K.CONDITION,R.CONDITION,capped.state)
    dna=cleanup(g,'tail_clean','Recover poly(A)-tailed DNA with two sample volumes of VAHTS beads; use all 16.2 µl eluate for linear copying',stopped,stopped.state)
    primer=g.input('linear_primer','source dT50-rT3 chimeric primer',K.OLIGO,state=chimeric_primer(),chemical_state=ChimericPrimerState())
    taq=g.input('taq_linear','Tiangen Taq;10source primer-extension cycles94/55/72C',K.CATALYST)
    linear_source = 'Cao et al., Published Methods, Linear amplification, PMC6925131 line 219'
    linear_nts = g.input('linear_nts', 'Deoxynucleotides in the linear reaction', K.MOLECULAR)
    linear_buffer = g.input('linear_buffer', 'Linear reaction PCR buffer', K.CONDITION)
    linear_heat = g.input('linear_initial_heat', 'Initial 94 °C denaturation for 30 s', K.CONDITION,
                          source=linear_source)
    heated = g.product('linear_initial_product', 'Initial denatured linear reaction mixture',
                       K.MOLECULAR, state=dna.state)
    formulation = ((primer, R.STRUCTURAL), (taq, R.CATALYST), (linear_nts, R.STRUCTURAL),
                   (linear_buffer, R.CONDITION))
    retained = tuple(
        (g.product(stock.id + '_heated', stock.label + ' carried in the same tube',
                   stock.kind, state=stock.state, chemical_state=stock.chemical_state), role)
        for stock, role in formulation
    )
    g.react('linear_initial_denaturation', 'Denature the assembled linear reaction at 94 °C',
            S.THERMAL_TREATMENT, ((dna, R.TEMPLATE), *formulation, (linear_heat, R.CONDITION)),
            (heated, *(stock for stock, _ in retained)), source=linear_source)
    extension_program = g.input(
        'linear_extension_program',
        'Ten cycles of 94 °C for 1 min, 55 °C for 30 s and 72 °C for 30 s',
        K.CONDITION, source=linear_source,
    )
    linear = g.product('linear', 'Extended products, genomic templates and residual free primer',
                       K.MOLECULAR, state=EndHistory('linear'))
    g.react('linear_copy', 'Run ten primer-extension cycles in the same linear reaction',
            S.EXTENSION, ((heated, R.TEMPLATE), *retained, (extension_program, R.CONDITION)),
            (linear,), source=linear_source)
    g.declare_reviewed_scope((linear_heat.id, 'linear_initial_denaturation', extension_program.id), linear_source)
    dna=cleanup(g,'linear_clean','Clean the linear-copy preparation with two sample volumes of VAHTS beads; elute in 15 µl water',linear,linear.state)
    denatured=step(g,'denature_c','95C5min then ice before polyc tailing',S.THERMAL_TREATMENT,dna,'source TdTbuffer/CoCl2',K.CONDITION,R.CONDITION,dna.state)
    ctailed=step(g,'polyc','TdT/dCTP37C30min on new DNA3OH; no polyc on old ddN/3P or RNA-ended free primer',S.TAILING,denatured,'Actualfresh5UTdT forC-tailing',K.CATALYST,R.CATALYST,EndHistory('polyc'),extra=((g.input('dctp','Actual2µl10mMdCTP',K.MOLECULAR),R.STRUCTURAL),))
    ddc=g.input('ddctp','Actual2µl10mMddCTP capaddition',K.MOLECULAR)
    capped=g.product('cap_c_product','ActualC-tail cap with carriedC-tailTdT, nofreshenzyme',K.MOLECULAR,state=EndHistory('blocked_C'))
    g.react('cap_c','ActualddCTPaddition37°C30min; carriedC-tailTdT',S.TAILING,((ctailed,R.TEMPLATE),(g.materials['polyc_reagent'],R.CATALYST),(ddc,R.STRUCTURAL)),(capped,))
    stopped=step(g,'stop_c','70C10min TdT inactivation',S.THERMAL_TREATMENT,capped,'70C10min',K.CONDITION,R.CONDITION,capped.state)
    dna=cleanup(g,'c_tail_clean','Clean poly(C)-tailed DNA with two sample volumes of VAHTS beads; use all 15.2 µl eluate in PCR',stopped,stopped.state)
    forward=g.input('p5g10','source P5G10 primer; HN not an assigned UMI',K.OLIGO,state=molecule('P5G10',tuple(primer_parts('P5G10',P5G10))))
    reverse=g.input('p7t12','source P7T12 primer; VN anchoring, no UMI assignment',K.OLIGO,state=molecule('P7T12',tuple(primer_parts('P7T12',P7T12))))
    pcr_source = 'Published PMC6925131, Library construction, Methods line 223'
    taq = g.input('taq_pcr', '1 U Tiangen Taq DNA polymerase', K.CATALYST, source=pcr_source)
    nts = g.input('pcr_nts', '0.4 µL of 10 mM dNTP mix in the 20 µL PCR',
                  K.MOLECULAR, source=pcr_source)
    buffer = g.input('pcr_buffer', '1× buffer in the assembled 20 µL PCR',
                     K.CONDITION, source=pcr_source)
    supplies = ((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(taq,R.CATALYST),
                (nts,R.STRUCTURAL),(buffer,R.CONDITION))
    def carried_pcr(stage, ports):
        roles = ('p5', 'p7', 'taq', 'nts', 'buffer')
        return tuple((g.product(f'{stage}_{name}', stock.label + ' in the same PCR tube',
                                stock.kind, state=stock.state), role)
                     for name, (stock, role) in zip(roles, ports, strict=True))
    denatured_pcr = g.product('pcr_initial_denaturation_product', 'Denatured PCR mixture',
                              K.MOLECULAR, state=dna.state)
    initial_heat = g.input('pcr_initial_denaturation_reagent','Initial PCR heat program',K.CONDITION)
    denatured_ports = carried_pcr('denatured_pcr', supplies)
    g.react('pcr_initial_denaturation','Denature the assembled PCR at 94 °C for 3 min',
            S.THERMAL_TREATMENT, ((dna,R.TEMPLATE), *supplies, (initial_heat,R.CONDITION)),
            (denatured_pcr, *(stock for stock, _ in denatured_ports)), source=pcr_source)
    first_program = g.input('first_copy_program', 'First copy: 94 °C for 30 s, 55 °C for 1 min, 72 °C for 1 min',
                            K.CONDITION, source=pcr_source)
    first_view = Scene()
    first_view.strand('parent class', [role('C-tailed parent templates and retained reaction material')])
    p5_parts = denatured_ports[0][0].state.strands['molecule'].segs
    p7_parts = denatured_ports[1][0].state.strands['molecule'].segs
    p7_tail = Segment('P7T12 dT tract', p7_parts[0].top[-12:])
    linear_primer = ChimericPrimerState()
    deoxy_block = linear_primer.backbone[:linear_primer.deoxy_count]
    copied_daughter_interval = Segment('Conditional copy of the dT block',
                                       revcomp(deoxy_block[-len(p7_tail.top):]), inferred=True)
    first_daughter = (*p5_parts,
                     role('Copied DNA interval; exact traversal unresolved', inferred=True),
                     copied_daughter_interval)
    first_view.strand('candidate first copy', first_daughter,
                      label='INFERRED — selected daughter reaching the later P7T12 contact')
    first_view.note('candidate first copy', 'This source-compatible class reaches the copied deoxy-T region. '
                    'It does not establish that all first copies reach this interval.')
    first = g.product('first_pcr_copy_mix', 'PCR mixture after the first initiation cycle',
                      K.MOLECULAR, state=first_view)
    first_ports = carried_pcr('after_first_pcr_copy', denatured_ports)
    g.react('first_pcr_copy', 'Run the first initiation cycle after initial denaturation',
            S.EXTENSION, ((denatured_pcr,R.TEMPLATE), *denatured_ports, (first_program,R.CONDITION)),
            (first, *(stock for stock, _ in first_ports)),
            source=pcr_source)
    second_program = g.input('second_copy_program', 'Second copy: 94 °C for 30 s, 37 °C for 1 min, ramp at 2 °C/min to 72 °C and hold for 2 min',
                             K.CONDITION, source=pcr_source)
    second_view = Scene()
    second_view.strand('retained first daughter',first.state.strands['candidate first copy'].segs,
                       label='Retained first-copy class')
    p5_fixed = first.state.strands['candidate first copy'].segs[0]
    source_g_run = p5_fixed.top[-10:]
    copied_g_run = Segment('Copied P5G10 dG tract', revcomp(source_g_run), inferred=True)
    copied_p5_fixed = Segment('Copied P5G10 adapter body', revcomp(p5_fixed.top[:-len(source_g_run)]),
                              inferred=True)
    second_view.strand('candidate second copy', [
        *first_ports[1][0].state.strands['molecule'].segs,
        role('Copied intervening interval and unresolved HN register', inferred=True),
        copied_g_run, copied_p5_fixed,
    ], label='INFERRED — second-copy class reaching the fixed P5G10 body')
    second_view.note('candidate second copy', 'A copy reaching the first daughter’s 5′ end '
                     'retains the fixed P5G10 complement. The HN register remains unresolved.')
    second_view.strand('retained parent candidates', [
        role('Original TdT-tailed and dideoxy-C-capped DNA; survival unassigned'),
    ], label='Independent original template class carried in the same PCR')
    second_view.strand('other retained material', [role('Other initiation products and reaction components')])
    second = g.product('second_pcr_copy_mix', 'Same PCR preparation after the second initiation cycle',
                       K.MOLECULAR, state=second_view)
    second_ports = carried_pcr('after_second_pcr_copy', first_ports)
    g.react('second_pcr_copy', 'Run the second initiation cycle in the same PCR preparation',
            S.EXTENSION, ((first,R.TEMPLATE), *first_ports, (second_program,R.CONDITION)),
            (second, *(stock for stock, _ in second_ports)),
            source=pcr_source)
    program=g.input('pcr_thermal_program','30 cycles of 94 °C for 30 s and 72 °C for 1 min', K.CONDITION, source=pcr_source)
    library_regions = Scene()
    for name in ('retained first daughter', 'candidate second copy'):
        strand = second.state.strands[name]
        library_regions.strand(
            name, strand.segs,
            label='INFERRED — retained regional initiation product in amplified library',
        )
        library_regions.note(name, 'The same represented primer-derived region is carried to the '
                             'selected library. The insert and full reciprocal pairing stay unresolved.')
    library_regions.strand('other molecules', [
        role('Original templates, incomplete copies and other retained species'),
    ], label='Separate reaction populations')
    amplified=g.product('amplified','Source library PCR products plus unassigned residual classes',
                        K.MOLECULAR,state=library_regions,inferred=True)
    g.react('pcr','Continue bulk amplification after both initiation cycles', S.PCR,
            ((second,R.TEMPLATE), *second_ports, (program,R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(
                second.state, reason='The stock follows both reported initiation cycles. Figure 1 '
                                     'supports the copied P5G10 body when a second daughter reaches the far end. '
                                     'That body does not determine the position of the terminal HN pair '
                                     'on the original tail junction or the VN pair beside the first-copy dA tract. '
                                     'Both occupied 3′ registers and the complete product remain unresolved.'), source=pcr_source)
    g.declare_reviewed_scope(('pcr_initial_denaturation_reagent','pcr_initial_denaturation',
                              'first_copy_program','first_pcr_copy','second_copy_program',
                              'second_pcr_copy'), pcr_source)
    g.annotate(DetailView(dna.id, 'INFERRED — compatible P5G10 anchor at the C-tail boundary',
                          'Figure 1 places the guanines within the variable polyC tail. The '
                          'depicted HN pairing gives one compatible boundary class. The exact '
                          'occupied register, full tail and 3′ cap position remain open.', p5g10_contact()))
    g.annotate(DetailView('second_pcr_copy', 'INFERRED — compatible P7T12 anchor on the first copy',
                          'The dT tract pairs to dA copied from the linear primer’s deoxy-T block. '
                          'The depicted VN pairing constrains a compatible boundary. Native '
                          'occupancy and whole-library geometry remain open.',
                          p7t12_contact(first.state.strands['candidate first copy'].segs, p7_tail)))
    recovered_regions = Scene()
    for name in ('retained first daughter', 'candidate second copy'):
        strand = amplified.state.strands[name]
        recovered_regions.strand(name, strand.segs,
                                 label='INFERRED — regional copy in the recovered library eluate')
    recovered_regions.note('retained first daughter',
                           'The PCR products supply the retained library. Recovery of original, '
                           'incomplete and other DNA classes remains unassigned.')
    library=cleanup(g,'library','Clean the PCR product with two sample volumes of VAHTS beads; elute in 20 µl water',
                    amplified,recovered_regions,kind=K.LIBRARY)
    aliquot = g.product('library_qa_aliquot', 'Analytical fraction of the final library eluate',
                        K.MOLECULAR, state=library.state)
    stock = g.product('library_stock', 'Library stock retained after analytical allocation',
                      K.LIBRARY, state=library.state)
    g.react('library_qa_allocate', 'Allocate an analytical fraction from the final eluate',
            S.SPLIT, ((library, R.TEMPLATE),), (aliquot, stock), changes_molecule=False)
    dye = g.input('library_qa_dye', 'Qubit dsDNA HS assay reagent', K.MOLECULAR)
    assay_material = g.product('library_qa_assayed', 'Final library DNA and bound dye in the Qubit tube', K.QC,
                               state=aliquot.state)
    g.react('library_assay_binding', 'Add the dsDNA HS dye to the analytical aliquot',
            S.BINDING, ((aliquot, R.TEMPLATE), (dye, R.STRUCTURAL)), (assay_material,),
            changes_molecule=False, source=SOURCE)
    qubit = g.input('library_qa_instrument', 'Qubit 3.0 fluorometer', K.CONDITION, source=SOURCE)
    qa = g.product('library_qa', 'Qubit fluorescence concentration measurement', K.QC)
    g.react('library_measure', 'Measure fluorescence in the separate assay tube', S.GENERIC,
            ((assay_material, R.TEMPLATE), (qubit, R.CONDITION)), (qa,),
            changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(qa.id, Disposition.QC, 'Assayed material remains outside the sequencing stock.'))
    sequencing_source = 'Published PMC6925131, Library construction, Methods line 223'
    provider = g.input('illumina_provider', 'Novogene Illumina sequencing service',
                       K.CONDITION, source=sequencing_source)
    loading = g.product('library_loading', 'Cleaned and quantified library sent to Novogene',
                        K.LIBRARY, state=stock.state)
    g.react('library_provider_transfer', 'Send the quantified library for outsourced sequencing',
            S.GENERIC, ((stock, R.TEMPLATE), (provider, R.CONDITION)), (loading,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((provider.id,), sequencing_source)
    first_fixed = loading.state.strands['retained first daughter'].segs[0]
    opposite_fixed = loading.state.strands['candidate second copy'].segs[-2:]
    recovered_pair = Scene()
    recovered_pair.strand('P5G10-derived end', (first_fixed,),
                          label='Fixed P5G10 body including the G tract')
    recovered_pair.anneal('Copied P5G10 end', opposite_fixed, to='P5G10-derived end',
                          pair=(opposite_fixed[-1].name, first_fixed.name))
    g.annotate(DetailView(
        'library_provider_transfer', 'INFERRED — fixed P5G10 end of the recovered duplex',
        'The retained second copy can pair to the first copy across the fixed P5G10 end. '
        'This window ends before the HN anchor and leaves the rest of the register open.',
        recovered_pair,
    ))
    read1 = sp.TRUSEQ['R1']
    second_daughter = Construct(loading.state.strands['candidate second copy'].segs,
                               name='Retained representative second-copy strand')
    sequencing_reference = PrimerExtension(
        second_daughter, Construct((Segment(read1.name, read1.seq, inferred=True),)),
        len(read1.seq),
        'The canonical Read 1 reference contacts the actual modeled second strand and begins '
        'by copying the C tract inherited from P5G10.',
    )
    g.annotate(DetailView('library_provider_transfer', 'INFERRED — Read 1 contact on the retained second copy',
                          sequencing_reference.statement + ' Native run primer occupancy remains open.',
                          state=sequencing_reference.rows()))
    read2 = sp.TRUSEQ['R2']
    g.annotate(DetailView(
        'library_provider_transfer', f'INFERRED — compatible {read2.name} contact',
        'This local complement of the reported primer-derived region places the analysis '
        'prefix immediately downstream. The Novogene run primer and complete native duplex remain open.',
        read_primer_reference(loading.state, 'candidate second copy', read2, 'T' * 12),
    ))
    g.sequence(loading, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(K562_DEPOSIT,),
        read_uses={
            'Read 1': 'Require a 10 G prefix and Phred >20 at every base. Map both mates with BWA-MEM to hg19 for the human route and retain uniquely aligned pairs of appropriate spacing and orientation.',
            'Read 2': 'Require a 12 T prefix and Phred >20 at every base. Exclude alignments with more than 40% T in the upstream 20 bases, then call the break at the first base after the prefix.',
        },
        limitation='The raw-read filters define read-relative landmarks for selected pairs. '
                   'The cleaned production stock sent to Novogene is the method input for PE150. The '
                   'instrument loading allocation remains unassigned. '
                   'The K562 imatinib example GSM4126144 links to paired HiSeq X Ten run SRR10298718. '
                   'The full SRA metadata report two fixed lengths of 140 and 138. '
                   'The published G/T filtering tracts '
                   'were uncommon at the start of those sampled archive records. The trimming '
                   'stage, physical primers and native assembly remain open. No index acquisition is assigned for the selected run.'))
    g.declare_reviewed_scope(('cells','fix_reagent','fix','quench_reagent','quench','nuclei_condition','nuclei_step','sds_reagent','sds','sds_triton_reagent','sds_triton','sds_clean_condition','sds_clean_step','mnase_reagent','mnase','stop_mnase_reagent','stop_mnase','proteinase_reagent','proteinase','dna_clean_condition','dna_clean_step','denature_a_reagent','denature_a','polya_reagent','polya','cap_a','stop_a_reagent','stop_a','tail_clean_condition','tail_clean_step','linear_primer','taq_linear','linear_copy','linear_clean_condition','linear_clean_step','denature_c_reagent','denature_c','polyc_reagent','polyc','cap_c','stop_c_reagent','stop_c','c_tail_clean_condition','c_tail_clean_step','p5g10','p7t12','taq_pcr','pcr_thermal_program','pcr','library_condition','library_step'),g.authority)
    g.declare_reviewed_scope(('dna_allocate','tailing_input','dna_stock','datp','ddntp','linear_nts','linear_buffer','dctp','ddctp','pcr_nts','pcr_buffer','library_qa_allocate','library_qa_dye','library_assay_binding','library_qa_instrument','library_measure','library_qa','library_stock','library_provider_transfer','library_loading'),g.authority)
    g.declare_reviewed_scope((
        'preparation_paths', 'sds_aliquot', 'mnase_aliquot', 'hmw_lysis_reagent', 'hmw_lysis',
        'hmw_proteinase_reagent', 'hmw_proteinase', 'hmw_dna_clean_condition', 'hmw_dna_clean_step',
    ), g.authority)
    g.add_source_item(SourceItem(
        'native_copying_geometry', 'Native DNA copying topology and selected PCR-footprint geometry',
        'Published Figure 1 and Methods line 223 provide anchored primer orders. They do '
        'not establish occupied templates during the RNA/DNA linear primer-to-PCR handoff '
        'or the complete reciprocal product. The compatibility calculation is local.'))
    g.add_source_item(SourceItem(
        'selected_run_mask', 'Selected K562 run configuration and file transformation',
        'The Methods describe PE150. The linked paired run SRR10298718 reports deposited '
        'lengths that do not establish the as-run instrument mask or trimming stage. '
        'The original instrument configuration and submitted-file transformation would '
        'address the acquisition discrepancy.'))
    g.cover_source_item(SourceCoverage('native_copying_geometry', 'modelled', 'pcr', reason=(
        'Reviewed 2026-12-20: ILM Methods (linear amplification, polyC tailing, library '
        'construction) cite no further procedural source; SI MOESM1 and data workbooks hold '
        'analysis only. Published P5G10/P7T12 orders are modelled; the G10:polyC, T12:polyA and '
        'terminal rT contacts are drawn as labelled local inferences, with tail length, cap '
        'position, HN/VN register and the full reciprocal product left open on the page.')))
    g.cover_source_item(SourceCoverage('selected_run_mask', 'modelled', 'library_loading', reason=(
        'Reviewed 2026-12-20: the published Methods PE150 run is modelled as the acquisition. '
        'The SRA XML for SRR10298718 stores fixed 140/138-base mates, and the author pipeline '
        'starts from provider clean.fq files; the processing stage is stated as open on the page. '
        'It does not change the Read 1 G10 / Read 2 T12 assignments.')))
    return g

def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check,Source,have
    from storage import sources_root
    c=Check();source=Source(sources_root()/HERE.parent.name/'s41467-019-13602-7_PMC6925131.xml.txt','Published SSiNGLe Methods219–223')
    if have(c,source):
        text=source.path.read_text();upper=text.upper()
        c('P5G10 transcribed from defining original',P5G10 in upper)
        c('P7T12 transcribed from defining original',P7T12 in upper)
        c('Terminal ribothymidine chemistry retained from source','oligo-d(T)50-r(T)3' in text)
    g=protocol_graph();c('Reviewed selected route is publishable',g.publication_problems(),[]);c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True)
    mixed=g.materials['linear_primer'].chemical_state
    c('Source physicalT backbone and distinct sugar tracts',(len(mixed.backbone),mixed.sugar_blocks),(53,((0,50,'2-deoxyribose'),(50,53,'ribose'))))
    c('A-cap carries the actual originalTdT',g.steps['cap_a'].inputs[1].material,'polya_reagent')
    c('C-cap carries the actual C-tailTdT',g.steps['cap_c'].inputs[1].material,'polyc_reagent')
    c('Actual100ngsourceallocation precedes denaturation',g.steps['denature_a'].inputs[0].material,'tailing_input')
    c('Actual libraryQAfraction separate',g.terminals['library_qa'].disposition,Disposition.QC)
    c('MNase digests one prepared million-nucleus aliquot',
      g.steps['mnase'].inputs[0].material, 'mnase_aliquot_selected')
    c('Parallel HMW check bypasses MNase and has a QC terminal',
      (g.steps['hmw_lysis'].inputs[0].material, g.terminals['hmw_dna_clean'].disposition),
      ('hmw_nuclei', Disposition.QC))
    end = g.materials['library_loading'].state.strands
    c('Recovered complementary copy preserves the complete fixed P5G10 end',
      ''.join(part.top for part in end['candidate second copy'].segs[-2:]),
      revcomp(end['retained first daughter'].segs[0].top))
    first_copy = g.materials['first_pcr_copy_mix'].state.strands['candidate first copy'].segs
    p7_view = p7t12_contact(first_copy, Segment('P7T12 dT tract', P7T12[-14:-2]))
    c('Each conditional junction places the complementary anchor before its homopolymer',
      (p5g10_contact().strands['polyC template'].segs[0].top,
       p7_view.strands['first copy'].segs[-2].top),
      ('ND', 'NB'))
    archive = Source(source.path.parent / 'sra-SRX7011527-full.xml', 'Official SRA XML for SRX7011527')
    if have(c, archive, label='Matched K562 archive'):
        record = ET.parse(archive.path)
        c('Archive links the K562 imatinib sample and HiSeq X Ten',
          (record.findtext('.//EXPERIMENT/TITLE').split(':', 1)[0],
           record.findtext('.//INSTRUMENT_MODEL')), ('GSM4126144', 'HiSeq X Ten'))
        read_stats = record.findall(f".//RUN[@accession='{K562_DEPOSIT.accession}']/Statistics/Read")
        c('Archived mates have fixed lengths distinct from the method',
          [(read.get('average'), read.get('stdev')) for read in read_stats],
          [(str(length), '0') for _, length in K562_DEPOSIT.reads])
    c.report(exit_on_fail=True)
