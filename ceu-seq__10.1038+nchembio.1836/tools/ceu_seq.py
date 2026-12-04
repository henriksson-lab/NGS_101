"""CeU-seq probe chemistry and partial production-library review."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_model import role
from restriction import RestrictionEnzyme
from pcr import PCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
PAGE_FILE = 'ceu-seq.html'
TITLE = 'CeU-seq — probe chemistry and cDNA linearization'
GEO = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1554813'
BAMHI_REFERENCE = 'https://www.neb.com/en-au/products/r0136-bamhi'
BAMHI = RestrictionEnzyme('BamHI', 'GGATCC', 1, 5)
SOURCE='Li et al.2015 DOI10.1038/nchembio.1836; publisher SI FigS2(b), S3 caption, Supplementary NoteS21–S22; main procedure gated'

@dataclass(frozen=True)
class ProbeSite:
    residue: str
    n3_cmc: bool=False
    biotin_clicked: bool=False
    rna_backbone_retained: bool=True
    def __post_init__(self):
        if self.residue not in {'Psi','U','I'}:raise ValueError('only source probe classes represented')
        if self.n3_cmc and self.residue!='Psi':raise ValueError('selected FigS2 probe path has no U/I cross-reactive adduct')
        if self.biotin_clicked and not self.n3_cmc:raise ValueError('click requires azido-CMC-bearing probe in this selected path')
        if not self.rna_backbone_retained:raise ValueError('label/click does not delete RNA residue')
    def label_selected(self):return replace(self,n3_cmc=self.residue=='Psi')
    def click_selected(self):
        if not self.n3_cmc:raise ValueError('selected RNA-associated click requires N3-CMC adduct')
        return replace(self,biotin_clicked=True)

def protocol_graph():
    g=ProtocolGraph(TITLE, authority=SOURCE + '; author-deposited GSM1554813 extraction and library metadata',
                    representation='published_instance')
    prior=g.input('rna_probe','Published model RNA probe classes Ψ/U/I; exact sequence/procedure not reviewed',K.MOLECULAR,primary=True,chemical_state=tuple(ProbeSite(x) for x in ('Psi','U','I')))
    condition=g.input('unreviewed_conditions','Actual FigS2 experimental conditions are unreviewed; no buffer, time or temperature assigned',K.CONDITION,inferred=True)
    reagent=g.input('n3_cmc','N3-CMC azido carbodiimide; synthesized in source Supplementary Note',K.MOLECULAR)
    labelled=g.product('labelled','Selected FigS2 Ψ–N3-CMC adduct; U/I probe classes unmodified in this illustrated relation',K.MOLECULAR,chemical_state=tuple(ProbeSite(x).label_selected() for x in ('Psi','U','I')))
    g.react('label','Source FigS2 probe-labeling relation; no unreviewed buffer/rate/yield assignment',S.CHEMICAL_CONVERSION,((prior,R.TEMPLATE),(reagent,R.STRUCTURAL),(condition,R.CONDITION)),(labelled,))
    biotin=g.input('dbco_biotin','DBCO–biotin (printed FigS2b)',K.MOLECULAR)
    clicked=g.product('clicked','Selected Ψ–CMC–biotin adduct; RNA backbone and residue identity retained; unreacted fractions unassigned',K.MOLECULAR,chemical_state=(ProbeSite('Psi').label_selected().click_selected(),ProbeSite('U'),ProbeSite('I')))
    g.react('click','Source FigS2 DBCO–biotin conjugation; no copper catalyst inferred',S.CHEMICAL_CONVERSION,((labelled,R.TEMPLATE),(biotin,R.STRUCTURAL),(condition,R.CONDITION)),(clicked,))
    g.mark_terminal(Terminal(clicked.id,Disposition.UNRESOLVED,'Main article chemistry/workup, reaction order/conditions, RNA enrichment, actual RT termination/cDNA adaptation and sequencing/read layout require defining full text. FigS3 supports pulldown/stop signal but is not sufficient to reconstruct that library.'))
    g.declare_reviewed_scope(['rna_probe','n3_cmc','label','dbco_biotin','click'],SOURCE)
    add_linearization(g)
    g.add_source_item(SourceItem(
        'defining_library_methods', 'Defining CeU-seq Methods and modified iCLIP assembly',
        'The defining full text and exact procedural delegate remain open. The deposited '
        'sample describes the downstream operations and run, but does not establish '
        'the intervening physical assembly or ordered primers.',
    ))
    return g


def add_linearization(graph):
    # The deposited WT pulldown sample describes annealing a cut oligo to
    # a cDNA circle and BamHI linearization. Only the enzyme-defined window
    # is inferred. The termini outside that window are not assigned.
    circle = graph.input('polished_circle', 'Circular CeU-seq cDNA after CircLigase II',
                         K.MOLECULAR)
    cut_oligo = graph.input('cut_oligo', 'Cut oligo, full sequence unresolved', K.OLIGO)
    bamhi = graph.input('bamhi', 'BamHI', K.CATALYST)
    cdna_site = Segment('cDNA recognition site', BAMHI.site, inferred=True)
    oligo_site = Segment('complementary cut-oligo site', revcomp(BAMHI.site), inferred=True)
    duplex = Scene()
    duplex.strand('cDNA', (cdna_site,), label='Local cDNA circle window')
    duplex.anneal('cut', (oligo_site,), to='cDNA', pair=(oligo_site.name, cdna_site.name),
                  label='Local cut-oligo window')
    hybrid = graph.product('hybrid', 'Local duplex across BamHI site', K.MOLECULAR,
                           state=duplex)
    graph.react('cut_oligo_annealing', 'INFERRED — cut-oligo pairing across the BamHI site',
                S.HYBRIDIZATION, ((circle, R.TEMPLATE), (cut_oligo, R.STRUCTURAL)), (hybrid,))

    linear_view = Scene()
    linear_view.strand('cDNA', (
        Segment('site bases at the new 5′ side', BAMHI.site[BAMHI.top_cut:], inferred=True),
        role('remaining cDNA'),
        Segment('site base at the new 3′ side', BAMHI.site[:BAMHI.top_cut], inferred=True),
    ), label='Linear cDNA')
    linear = graph.product('linear_cdna', 'Opened cDNA circle, selected cut-site geometry',
                           K.MOLECULAR, state=linear_view)
    graph.react('linearize', 'INFERRED — BamHI opens the cDNA circle', S.DIGESTION,
                ((hybrid, R.TEMPLATE), (bamhi, R.CATALYST)), (linear,))
    forward = graph.input('pcr_forward', 'Forward PCR primer; original order unassigned', K.OLIGO)
    reverse = graph.input('pcr_reverse', 'Reverse PCR primer; original order unassigned', K.OLIGO)
    polymerase = graph.input('pcr_polymerase', 'PCR polymerase; original stock unassigned', K.CATALYST)
    amplified = graph.product('amplified_cdna', 'CeU-seq PCR product; complete strands unassigned',
                              K.MOLECULAR)
    graph.react('pcr', 'Amplify the opened cDNA preparation', S.PCR,
                ((linear, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    linear.state, reason='The deposited sample describes PCR after BamHI linearization. '
                                         'The ordered primers and occupied contacts remain open.'))
    gel = graph.input('library_gel', 'Final library gel purification', K.SELECTION)
    retained = graph.product('purified_cdna', 'Gel-purified CeU-seq PCR product', K.LIBRARY)
    excluded = graph.product('library_gel_reject', 'Excluded gel material and cleanup fractions', K.WASTE)
    graph.react('purify_pcr', 'Gel-purify the amplified cDNA', S.CLEANUP,
                ((amplified, R.TEMPLATE), (gel, R.SELECTION)), (retained, excluded),
                changes_molecule=False)
    graph.discard(excluded, 'Physical gel purification; excluded composition and recovery remain open.')
    graph.sequence(retained, SequencingPlan(
        limitation='GSM1554813 reports 50-base single-end acquisition. The full product, '
                   'sequencing primer site and index acquisition remain open.',
    ))
    graph.declare_reviewed_scope(
        ['polished_circle', 'cut_oligo', 'bamhi', 'cut_oligo_annealing', 'linearize',
         'pcr_forward', 'pcr_reverse', 'pcr_polymerase', 'pcr', 'library_gel', 'purify_pcr', 'purified_cdna'],
        GEO + ' (WT_Pulldown_Rep1); BamHI recognition and cut positions from ' + BAMHI_REFERENCE,
    )


def render_page():
    from page import head, info
    graph = protocol_graph()
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        info('Private partial preview. The inferred bases show the local BamHI '
             'recognition duplex and the two cDNA ends of the reported circular-library '
             'opening. The full cut oligo, the preceding cDNA assembly and sequencing '
             'library sequence remain unresolved. The deposited wild-type sample has a '
             '50-base single-end read.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'purified_cdna')),
        '<p><a href="01_ceu_seq.html">Research notes and remaining source review</a></p></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=ProbeSite('Psi').label_selected().click_selected()
    c('click appends biotin while preserving labelled RNA residue',(p.residue,p.n3_cmc,p.biotin_clicked,p.rna_backbone_retained),('Psi',True,True,True))
    c('selected source U/I controls preserve original identity',tuple(ProbeSite(x).label_selected().n3_cmc for x in ('U','I')),(False,False))
    try:ProbeSite('Psi').click_selected();bad=False
    except ValueError:bad=True
    c('biotin is not attached before selected azido handle',bad,True)
    original=Source(sources_root()/'ceu-seq__10.1038+nchembio.1836'/'nchembio.1836_41589_2015_BFnchembio1836_MOESM157_ESM.pdf.txt','publisher FigS2 caption; image separately inspected')
    if have(c,original,label='source figure caption'):
        text=' '.join(original.path.read_text().split())
        c('source distinguishes click conjugation from RNA deletion','Biotin can be conjugated by click chemistry.' in text,True)
    c.report()
if __name__=='__main__':selftest()
