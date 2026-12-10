"""Protocol-owned source-qualified partial model; no completed-publication claim."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
SOURCE = ('Li et al. (2016), doi:10.1038/nchembio.2040, published Supplementary Figures 4–5 '
          'and author-deposited WT-IP and demethylated sample metadata.')
PAGE_FILE = 'm1a-id-seq.html'
TITLE = 'm1A-ID-seq — reverse-transcription comparison'
NATIVE_ARCHIVE = 'Untreated archive run SRR2636907 stores two fixed 101-base reads per spot on HiSeq 2500.'
NATIVE_DEPOSIT = DepositedReadLayout(
    'SRR2636907', (('Read 1', 101), ('Read 2', 101)), 'https://www.ncbi.nlm.nih.gov/sra/SRR2636907')
# Source SI Figures 4–5 designate position 1322. The base window is from
# human 28S RefSeq NR_003287.4 positions 1313–1331 (1-based).
UPSTREAM = 'CCCGUCUUG'
DOWNSTREAM = 'AACACGGAC'
NATIVE = (*UPSTREAM, 'm1A', *DOWNSTREAM)


def rna_window(center):
    return (
        Segment('upstream reference interval', UPSTREAM),
        role('m1A1322') if center == 'm1A' else Segment('A1322 after selected demethylation', 'A'),
        Segment('downstream reference interval', DOWNSTREAM),
    )


def molecular_window(center, *, stage='input'):
    scene = Scene()
    upstream, site, downstream = rna_window(center)
    scene.strand('rna', (role('upstream RNA context'), upstream, site, downstream,
                        role('downstream RNA context')), label='Human 28S model interval')
    downstream_context = role('downstream DNA context')
    if stage == 'selected stop':
        first_dna = SelectedRNA(NATIVE).selected_stop(len(UPSTREAM))
        copied = Segment('copied downstream interval', first_dna, inferred=True)
        scene.anneal('cdna', (downstream_context, copied), to='rna',
                     pair=(copied.name, downstream.name), unpaired=(downstream_context.name,),
                     label='Selected cDNA that stops before m1A1322')
    if stage == 'selected copy':
        demethylated = SelectedRNA(NATIVE).demethylated({len(UPSTREAM)})
        first_dna = revcomp(''.join(demethylated.residues).replace('U', 'T'))
        downstream_count = len(DOWNSTREAM)
        copied = Segment('copied downstream interval', first_dna[:downstream_count], inferred=True)
        copied_site = Segment('DNA opposite demethylated A1322', first_dna[downstream_count], inferred=True)
        copied_upstream = Segment('copied upstream interval', first_dna[downstream_count+1:], inferred=True)
        upstream_context = role('upstream DNA context')
        scene.anneal('cdna', (downstream_context, copied, copied_site, copied_upstream,
                             upstream_context), to='rna', pair=(copied.name, downstream.name),
                     unpaired=(downstream_context.name, upstream_context.name),
                     label='Selected first-strand cDNA across A1322')
    return scene


def render_page():
    from page import head, info
    from seqprimers import read_spec, read_spec_table
    comparison = comparison_graph()
    native = protocol_graph()
    demethylated = library_graph('demethylated', 'GSM1906565')
    plan = native.sequencing['native_submission']
    start = native.materials['native_rt_preparation']
    route = Workflow(MolecularState('Untreated IP RNA prepared for reverse transcription',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('native_first_copy', 'Copy the enriched RNA into cDNA',
         'Reverse transcription can terminate at native m¹A. The 28S comparison '
         'shows how this changes the endpoint of a cDNA.'),
        ('native_submission', 'Recover the cDNA sequencing library',
         'The deposit names NEB library preparation modules. The exact kit, primer '
         'footprints and complete library ends remain open.'),
    ):
        output = native.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_m1a_id_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(role, length, plan.read_uses[role], 'include')
            for role, length in NATIVE_DEPOSIT.reads
        ), 'These lengths are the stored untreated-sample mates. Exact instrument cycles, '
           'index acquisition and primer footprints remain open. The sample records report '
           'removal of two artificial 5′ bases during processing.'),
        '<p>' + NATIVE_ARCHIVE + ' <a href="https://www.ncbi.nlm.nih.gov/sra/SRR2636907">Matched archive</a></p>',
        '<p>The assay compares IP enrichment and whether the cDNA stop signal weakens after '
        'demethylation. In the published 28S reference, reverse transcription approaches '
        'm¹A1322 from the RNA downstream side.</p>',
        panel(comparison.materials['native_hybrid'].state.rows(),
              caption='INFERRED — selected stop on the published 28S reference comparison'),
        '<h2>From the recovered untreated RNA to the retained library</h2>',
        workflow_panel(route),
        '<details><summary>Full deposited native IP-RNA library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(native, 'native_submission')),
        '</details>',
        '<details><summary>Deposited demethylated IP-RNA library</summary>',
        workflow_panel(workflow_from_protocol_graph(demethylated, 'demethylated_submission')),
        '</details>',
        '<details><summary>28S reverse-transcription comparison</summary>',
        info('Private preview of the 28S rRNA comparison in Supplementary Figures 4–5. '
             'The cDNA sequences are inferred selected outcomes for reference positions 1313–1331. Fragment ends and full '
             'library assembly remain unassigned.'),
        info(SOURCE),
        info('The Supplementary Information footer prints 10.1038/nbt.2040. The '
             'matching title, authors and publisher attachment identify 10.1038/nchembio.2040. '
             'Supplementary Table 1 lists validation primers. The production library '
             'oligo identities remain unresolved.'),
        workflow_panel(workflow_from_protocol_graph(comparison, 'native_hybrid'), reference=True),
        workflow_panel(workflow_from_protocol_graph(comparison, 'hybrid'), reference=True),
        '</details></main>',
    ))


@dataclass(frozen=True)
class SelectedRNA:
    residues:tuple[str,...]
    def __post_init__(self):
        if not self.residues or any(x not in {'A','C','G','U','m1A','m6A'} for x in self.residues):raise ValueError('explicit supported RNA chemical residues required')
    def demethylated(self,positions):
        positions=frozenset(positions)
        if any(type(i)is not int or not 0<=i<len(self.residues) or self.residues[i]!='m1A' for i in positions):raise ValueError('selected demethylation requires actual m1A sites')
        return replace(self,residues=tuple('A' if i in positions else x for i,x in enumerate(self.residues)))
    def selected_stop(self,index):
        if type(index)is not int or not 0<=index<len(self.residues) or self.residues[index]!='m1A':raise ValueError('selected m1A-mediated stop only, not a universal stall prediction')
        suffix=self.residues[index+1:]
        if any(x not in {'A','C','G','U'} for x in suffix):raise ValueError('other modified-site copying choices must be supplied, not predicted')
        return revcomp(''.join(suffix).replace('U','T'))

def comparison_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    rna = g.input('ip_rna', 'IP-enriched RNA prepared for the demethylation comparison',
                  K.MOLECULAR, primary=True, state=molecular_window('m1A'))
    native = g.input('native_ip_rna', 'Untreated IP-enriched RNA from the native comparison',
                     K.MOLECULAR, primary=True, state=molecular_window('m1A'))
    enzyme = g.input('demethylase', 'Source demethylase; stock identity/cofactors remain unassigned',
                     K.CATALYST)
    treated = g.product('treated', 'Selected demethylated 28S RNA; residual RNA remains possible',
                        K.MOLECULAR, state=molecular_window('A'))
    g.react('demethylate', 'Remove the methyl group at the selected m1A1322 site',
            S.CHEMICAL_CONVERSION, ((rna, R.TEMPLATE), (enzyme, R.CATALYST)), (treated,))
    primer = g.input('rt_primer', 'Source AMV priming reagent; exact oligo and geometry unassigned',
                     K.OLIGO)
    rt = g.input('amv', 'AMV reverse transcriptase', K.CATALYST)
    dntp = g.input('dntp', 'Source 0.2 mM dNTP substrate', K.MOLECULAR)
    magnesium = g.input('magnesium', 'Source 10 mM Mg²⁺ condition', K.CONDITION)
    reagents = ((primer, R.STRUCTURAL), (dntp, R.NUCLEOTIDES), (rt, R.CATALYST),
                (magnesium, R.CONDITION))
    hybrid = g.product('hybrid', 'Selected complementary copy across demethylated A1322',
                       K.QC, state=molecular_window('A', stage='selected copy'))
    native_hybrid = g.product('native_hybrid', 'Native RNA with selected pre-m1A RT-stop product',
                              K.QC, state=molecular_window('m1A', stage='selected stop'))
    g.react('rt', 'INFERRED — selected AMV copy across demethylated A1322',
            S.REVERSE_TRANSCRIPTION, ((treated, R.TEMPLATE), *reagents), (hybrid,))
    g.react('native_rt', 'INFERRED — selected AMV stop before native m1A1322',
            S.REVERSE_TRANSCRIPTION, ((native, R.TEMPLATE), *reagents), (native_hybrid,))
    for material in (hybrid, native_hybrid):
        g.mark_terminal(Terminal(material.id, Disposition.QC,
                                 'Selected analytical 28S reverse-transcription comparison.'))
    g.declare_reviewed_scope(
        ('ip_rna', 'native_ip_rna', 'demethylase', 'demethylate', 'rt_primer', 'amv', 'dntp',
         'magnesium', 'rt', 'native_rt'), SOURCE)
    return g


def protocol_graph():
    return library_graph('native', 'GSM1906563')


def library_graph(name, accession):
    g = ProtocolGraph(TITLE, authority=SOURCE, representation='published_instance')
    source = 'Author-deposited RNA library preparation and run metadata, ' + accession
    condition = (
        'Untreated wild-type HEK293T immunoprecipitated RNA'
        if name == 'native' else 'Demethylated wild-type HEK293T immunoprecipitated RNA'
    )
    rna = Scene()
    rna.strand('submitted RNA class', [
        Segment('IP RNA population', '[immunoprecipitated transcript fragments]', placeholder=True),
    ], label=condition)
    precursor = g.input(name + '_deposited_rna', condition,
                        K.MOLECULAR, state=rna, primary=True, source=source)
    modules = g.input(name + '_library_modules', 'NEB library modules with unresolved exact kit',
                      K.CONDITION, source=source)
    ready = g.product(name + '_rt_preparation', 'IP RNA prepared for AMV copying',
                      K.MOLECULAR, state=rna)
    g.react(name + '_prepare_rt', 'Prepare enriched RNA for reverse transcription',
            S.MAGIC, ((precursor, R.TEMPLATE), (modules, R.CONDITION)), (ready,),
            reason='The deposited sample does not specify which library operations precede priming.',
            source=source)
    rt = g.input(name + '_amv', 'AMV reverse transcriptase', K.CATALYST, source=source)
    rt_primer = g.input(name + '_rt_primer', 'RT primer with unresolved study-specific sequence',
                        K.OLIGO)
    nt = g.input(name + '_rt_nt', '0.2 mM dNTP substrate in the deposited preparation',
                 K.MOLECULAR, source=source)
    amv_source = 'Published m1A-ID-seq Supplementary Figure 5b, AMV library conditions'
    mg = g.input(name + '_rt_mg', '10 mM Mg²⁺ for the selected AMV conditions',
                 K.CONDITION, source=amv_source)
    copied = Segment('RNA-derived DNA interval', '[RNA-derived cDNA]', placeholder=True)
    first_view = Scene()
    first_view.strand('cDNA', [copied], label='Selected cDNA from the IP RNA')
    parental = rna.strands['submitted RNA class']
    first_view.strand('parental RNA', parental.segs, label='Original RNA in the reaction')
    first = g.product(name + '_first_copy', 'First-strand cDNA and reaction companions',
                      K.MOLECULAR, state=first_view)
    g.react(name + '_copy', 'Copy the prepared IP RNA with AMV',
            S.REVERSE_TRANSCRIPTION, ((ready, R.TEMPLATE), (rt, R.CATALYST),
                                       (rt_primer, R.STRUCTURAL), (nt, R.NUCLEOTIDES),
                                       (mg, R.CONDITION)),
            (first,), source=source + '; ' + amv_source)
    g.declare_reviewed_scope((mg.id,), amv_source)
    retained_view = Scene()
    retained_view.strand('library interval', [copied], label='RNA-derived library interval; complete ends unresolved')
    library = g.product(name + '_sequencing_library', 'Reported ' + name + ' sequencing library',
                        K.LIBRARY, state=retained_view)
    g.react(name + '_assemble_library', 'Prepare the independent ' + name + ' library',
            S.MAGIC, ((first,R.TEMPLATE), (modules,R.CONDITION)), (library,),
            reason='The sample metadata refers to manufacturer instructions after AMV copying. '
                   'The exact NEB kit, adapter geometry and subsequent operations remain open.',
            source=source)
    instrument = g.input(name + '_hiseq_2500', 'Illumina HiSeq 2500',
                         K.CONDITION, source=source)
    submitted = g.product(name + '_submission', 'Reported library submitted for paired acquisition',
                          K.LIBRARY, state=library.state)
    submission_step = name + '_submit_library'
    g.react(submission_step, 'Submit the reported library for paired acquisition',
            S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=source)
    accession_scope = 'Sample metadata describes paired reads on HiSeq 2500. '
    if accession == 'GSM1906563':
        accession_scope += NATIVE_ARCHIVE + ' '
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Map one end of the RNA-derived cDNA fragment.',
                   'Read 2': 'Map the opposite end; analysis retains properly mapped pairs.'},
        deposited_reads=(NATIVE_DEPOSIT,) if accession == 'GSM1906563' else (),
        limitation=accession_scope + 'Read-cycle allocation, indexing and occupied primer sites remain unknown.'))
    g.declare_reviewed_scope((precursor.id, modules.id, name + '_prepare_rt', rt.id,
                              rt_primer.id, nt.id, name + '_copy', name + '_assemble_library',
                              library.id, instrument.id, submission_step, submitted.id), source)
    g.add_source_item(SourceItem('blocked_main', 'Defining main Methods and full library order',
                                 'The publisher PDF link returns the article landing page, '
                                 'which omits the detailed library Methods. GEO GSE73941 '
                                 'confirms sample identity and HiSeq 2500 but leaves the kit '
                                 'sequence and occupied primer sites open. The later Li et al. 2017 '
                                 'm1A-MAP paper independently changes the library procedure to an eCLIP-based route. '
                                 'Its citation to this work is scoped to the immunoprecipitation method.'))
    return g


def selftest():
    from checks import Check
    c=Check();x=SelectedRNA(('C','m1A','G','U'))
    c('selected demethylation retains RNA positions and converts m1A to A',x.demethylated({1}).residues,('C','A','G','U'))
    c('native selected stop copies downstream suffix in firstDNA orientation',x.selected_stop(1),'AC')
    c('selected copy does not physically truncate RNA',x.residues,('C','m1A','G','U'))
    try:x.demethylated({0});bad=False
    except ValueError:bad=True
    c('demethylation cannot silently convert ordinary C',bad,True)
    native = protocol_graph()
    demethylated = library_graph('demethylated', 'GSM1906565')
    c('Both deposit workflows copy the RNA prepared for their own library',
      (native.steps['native_copy'].inputs[0].material,
       demethylated.steps['demethylated_copy'].inputs[0].material),
      ('native_rt_preparation', 'demethylated_rt_preparation'))
    c('AMV copying receives distinct nucleotide and magnesium contributions',
      tuple(port.role for port in native.steps['native_copy'].inputs[-2:]),
      (R.NUCLEOTIDES, R.CONDITION))
    c('Exact archived mate lengths are scoped to the untreated sample',
      (native.sequencing['native_submission'].deposited_reads,
       demethylated.sequencing['demethylated_submission'].deposited_reads,
       native.sequencing['native_submission'].read_lengths),
      ((NATIVE_DEPOSIT,), (), {}))
    c('source-blocked graph prevents finished publication',bool(native.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
