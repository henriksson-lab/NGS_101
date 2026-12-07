"""Protocol-owned source-qualified partial model; no completed-publication claim."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
SOURCE = ('Li et al. (2016), doi:10.1038/nchembio.2040, published Supplementary Figures 4–5 '
          'and author-deposited WT-IP and demethylated sample metadata.')
PAGE_FILE = 'm1a-id-seq.html'
TITLE = 'm1A-ID-seq — reverse-transcription comparison'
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
    from protocol_views import sequencing_limitation
    comparison = comparison_graph()
    native = protocol_graph()
    demethylated = library_graph('demethylated', 'GSM1906565')
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_m1a_id_seq.html">Research notes and remaining source review</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>The authors sequenced untreated and demethylated IP RNA as separate paired libraries. '
        'The sample records describe removing two artificial 5′ bases during data processing.</p>',
        sequencing_limitation(native.sequencing['native_submission'], 'untreated IP RNA'),
        sequencing_limitation(demethylated.sequencing['demethylated_submission'], 'demethylated IP RNA'),
        '<h2>Deposited native IP-RNA library</h2>',
        workflow_panel(workflow_from_protocol_graph(native, 'native_submission')),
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
    reagents = ((primer, R.STRUCTURAL), (dntp, R.STRUCTURAL), (rt, R.CATALYST),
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
    library = g.product(name + '_sequencing_library', 'Reported ' + name + ' sequencing library',
                        K.LIBRARY)
    g.react(name + '_assemble_library', 'Prepare the independent ' + name + ' library',
            S.MAGIC, ((precursor,R.TEMPLATE), (modules,R.CONDITION)), (library,),
            reason='Sample metadata names NEB library preparation modules. The exact kit, '
                   'module catalogue and the input to each module remain open. The AMV comparison '
                   'in the defining Supplementary Figures is an optimization experiment. Its conditions '
                   'do not establish the reaction order for this deposited preparation.',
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
        accession_scope += 'The native IP example links to SRX1331382 and paired run SRR2636907. '
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        limitation=accession_scope + 'Read-cycle allocation, indexing and occupied primer sites remain unknown.'))
    g.declare_reviewed_scope((precursor.id, modules.id, name + '_assemble_library',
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
    c('source-blocked graph prevents finished publication',bool(protocol_graph().publication_problems()),True);c.report()
if __name__=='__main__':selftest()
