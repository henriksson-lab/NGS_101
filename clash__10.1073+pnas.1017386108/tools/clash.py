"""CLASH original: source-limited selected RNA-arm joining, no inferred library recipe."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from chemdraw import MolecularState, Scene, Segment, Workflow, revcomp
from pcr import PCRGeometry
from protocol_model import role
from seqprimers import ReadContent, read_spec_table
SOURCE = ('Kudla et al. 2011 doi:10.1073/pnas.1017386108, published PMC3116431 '
          'Figure 1, Results 1129–1151 and Methods 1218–1220. Cited CRAC main article checked.')

@dataclass(frozen=True)
class SelectedJoin:
    first: str
    second: str
    donor5: str
    acceptor3: str
    joined: bool=False
    def __post_init__(self):
        if not self.first or not self.second or set(self.first+self.second)-set('ACGU'):raise ValueError('two explicit RNA arms required')
        if self.donor5 not in {'phosphate','unassigned','consumed'} or self.acceptor3 not in {'OH','unassigned','consumed'}:raise ValueError('invalid end state')
        if self.joined and (self.donor5,self.acceptor3)!=('consumed','consumed'):raise ValueError('joined junction consumes selected end functionalities')
    def ligate(self):
        if (self.donor5,self.acceptor3)!=('phosphate','OH') or self.joined:raise ValueError('selected ligation requires explicitly compatible ends; source workup unreviewed')
        return replace(self,donor5='consumed',acceptor3='consumed',joined=True)
    @property
    def product(self):
        if not self.joined:raise ValueError('unjoined arms do not constitute a chimeric molecule')
        return self.first+self.second

def paired_arm_reference():
    """Possible arm topology supported by the source's snR55–18S example."""
    target_first = Segment('RDN18 1266–1270', 'UGGUG')
    target_wobble = Segment('RDN18 1271', 'G')
    target_last = Segment('RDN18 1272–1277', 'UGCAUG')
    guide_first = Segment('snR55 80–85', 'CAUGCA')
    guide_wobble = Segment('snR55 86', 'U')
    guide_last = Segment('snR55 87–91', 'CACCA')
    scene = Scene()
    scene.strand('18S target', [target_first, target_wobble, target_last],
                 label='RDN18 target, printed Figure 2A')
    scene.anneal('snR55 guide', [guide_first, guide_wobble, guide_last], to='18S target',
                 pair=(guide_first.name, target_last.name), unpaired=(guide_wobble.name,),
                 label='snR55 guide, printed Figure 2A')
    scene.mark('snR55 guide', guide_wobble.name, 'Published G–U wobble')
    scene.note('18S target', 'Figure 2A shows this native interaction and examples with different '
               'chimera flanks. The ligated termini and recovered register remain open.')
    return scene



def protocol_graph():
    g=ProtocolGraph('CLASH — nickel-immobilized hybrid ligation boundary',authority=SOURCE,representation='published_instance')
    contact = paired_arm_reference()
    rdn18 = contact.strands['18S target'].segs
    snr55 = contact.strands['snR55 guide'].segs
    unresolved = lambda name: Segment(name, '[RNA flank]', placeholder=True)
    first = [unresolved('RDN18 distal flank'), *rdn18, unresolved('RDN18 joining flank')]
    second = [unresolved('snR55 joining flank'), *snr55, unresolved('snR55 distal flank')]
    incoming = Scene()
    incoming.strand("first arm", first, label="Representative RDN18 arm on an immobilized complex")
    incoming.strand("second arm", second, label="Representative snR55 partner arm")
    left_linker = Segment("5′ library linker contribution", "[5′ linker]", placeholder=True)
    right_linker = Segment("3′ library linker contribution", "[3′ linker]", placeholder=True)
    joined = Scene()
    joined.strand("hybrid RNA", [left_linker, *first, *second, right_linker],
                  label="INFERRED — selected RDN18–snR55 chimera from Figure 2A")
    joined.junction("hybrid RNA", first[-1].name, second[0].name, "Reported RNA–RNA join")
    joined.note("hybrid RNA", "The leftmost recovered example in Figure 2A contains both printed "
                "paired intervals in this order. Exact adjoining flank bases and outer linker "
                "orders are unassigned.")
    extract = g.input('crosslinked_yeast_extract', 'Yeast extract with UV-crosslinked protein–RNA complexes',
                      K.MOLECULAR, primary=True, state=incoming)
    igg = g.input('igg_resin', 'IgG Sepharose affinity resin', K.SELECTION)
    captured = g.product('igg_captured_rnp', 'IgG-bound crosslinked complexes',
                         K.MOLECULAR, state=incoming)
    unbound_igg = g.product('igg_unbound_rnp', 'Material outside the retained IgG fraction', K.MOLECULAR)
    g.react('capture_igg', 'Capture crosslinked yeast complexes on IgG Sepharose',
            S.AFFINITY_CAPTURE, ((extract,R.TEMPLATE),(igg,R.SELECTION)), (captured,unbound_igg))
    g.mark_terminal(Terminal(unbound_igg.id, Disposition.UNRESOLVED, 'Outside the selected preparation.'))
    tev = g.input('tev_protease', 'Source TEV protease', K.CATALYST)
    released = g.product('tev_released_rnp', 'Released crosslinked protein–RNA complexes',
                         K.MOLECULAR, state=incoming)
    g.react('release_igg', 'Release complexes by TEV cleavage', S.DEPROTEINIZATION,
            ((captured,R.TEMPLATE),(tev,R.CATALYST)), (released,))
    guanidine = g.input('guanidine', '6 M guanidine denaturing condition', K.CONDITION)
    nickel = g.input('nickel_resin', 'Nickel affinity resin', K.SELECTION)
    rna = g.product(
        'nickel_complex', 'UV-crosslinked protein–RNA complexes immobilized on nickel resin',
        K.MOLECULAR, state=incoming,
        chemical_state={'RNA_arms': 'possibly paired; sequences and ends unresolved', 'covalent_RNP': 'retained'})
    unbound_nickel = g.product('nickel_unbound_rnp', 'Material outside the retained nickel fraction',
                              K.MOLECULAR)
    g.react('capture_nickel', 'Capture released complexes on nickel resin under denaturing conditions',
            S.AFFINITY_CAPTURE, ((released,R.TEMPLATE),(guanidine,R.CONDITION),(nickel,R.SELECTION)),
            (rna,unbound_nickel))
    g.mark_terminal(Terminal(unbound_nickel.id, Disposition.UNRESOLVED, 'Outside the selected preparation.'))
    linker_source = 'Kudla et al. 2011, Materials and Methods, Cross-Linking and Library Construction'
    condition = g.input('ligation_conditions', 'Reported linker ligation at 16 °C or 25 °C',
                        K.CONDITION, source=linker_source)
    linker_views = Scene()
    linker_views.strand('5′ linker stock', [left_linker],
                        label='5′ library linker, native end and ordering unresolved')
    linker_views.strand('3′ linker stock', [right_linker],
                        label='3′ library linker, native end and ordering unresolved')
    linkers = g.input('library_linkers', 'Outer oligonucleotide linker contributions; ordering unresolved',
                      K.ADAPTER, state=linker_views)
    ligase = g.input('unreviewed_ligase', 'Source ligase; exact identity unresolved', K.CATALYST, inferred=True)
    hybrid = g.product('hybrid', 'Selected on-bead hybrid and linker-bearing RNA class',
                       K.MOLECULAR, state=joined, inferred=True)
    other = g.product('ligation_companions', 'Possible co-present unjoined RNA, linkers and complexes', K.MOLECULAR)
    g.react('hybrid_ligation', 'INFERRED — represent the direct hybrid and attached outer linkers',
            S.PROXIMITY_LIGATION,
            ((rna,R.TEMPLATE),(linkers,R.STRUCTURAL),(condition,R.CONDITION),(ligase,R.CATALYST)),
            (hybrid,other), source=linker_source, geometry=AdapterLigationGeometry.unavailable(
                'The defining article supports direct RNA joining and states those temperatures for the '
                'linker reactions. It does not assign a separate program to the direct hybrid junction. '
                'The conditional snR55–18S view illustrates the paired region and flanks described '
                'in Results and Fig. 2A. Exact register at ligation, chemical ends, order and '
                'retained species remain unresolved. CRAC Fig. 1C depicts an adenylated linker '
                'after 3′ dephosphorylation as a predecessor reference. The CLASH hybrid-library '
                'linker activation and order remain open.',
                rna.state, paired_arm_reference(), linkers.state))
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Selected-hybrid projection does not establish recovery or disposal of companions.'))
    release_source = 'Cited Granneman et al. CRAC 2009, Figure 1C and Discussion p. 9618'
    proteinase = g.input('release_proteinase_k', 'Cited CRAC proteinase K release',
                         K.CATALYST, inferred=True, source=release_source)
    released = g.product('released_hybrid', 'Linker-bearing RNA after conditional proteinase release',
                         K.MOLECULAR, state=hybrid.state, inferred=True)
    g.react('release_hybrid', 'INFERRED — digest crosslinked protein before copying the selected RNA',
            S.DEPROTEINIZATION, ((hybrid, R.TEMPLATE), (proteinase, R.CATALYST)), (released,),
            source=release_source,
            reason='The cited CRAC procedure establishes the release mechanism. Exact CLASH '
                   'workup and residual crosslink-derived peptide occupancy remain open.')
    g.declare_reviewed_scope(('release_proteinase_k', 'release_hybrid'), release_source)
    rt_primer = g.input('rt_primer', 'RT primer for the linker-bearing RNA; order unresolved',
                        K.OLIGO, inferred=True)
    rt_enzyme = g.input('rt_enzyme', 'Reverse transcriptase; source stock unresolved',
                        K.CATALYST, inferred=True)
    copied_arms = [
        role('Copy of ' + part.name, inferred=True) if part.placeholder else
        Segment('Copy of ' + part.name, revcomp(part.top.replace('U', 'T')), inferred=True)
        for part in reversed((*first, *second))
    ]
    cdna_parts = [role('Primed 3′ linker side'), *copied_arms, role('Copy of 5′ linker side')]
    second_flank, first_flank = copied_arms[len(second) - 1:len(second) + 1]
    cdna_view = Scene()
    cdna_view.strand("first-strand cDNA", cdna_parts,
                     label="INFERRED — first strand if RT spans both linked RNA arms")
    cdna_view.junction("first-strand cDNA", second_flank.name, first_flank.name,
                       "Copy of the direct RNA junction")
    cdna_view.note("first-strand cDNA", "Release conditions, residual crosslink material and the exact RT "
                   "primer placement remain unresolved.")
    cdna = g.product('first_cdna', 'RT mixture containing a representative first-strand cDNA contribution',
                     K.MOLECULAR, state=cdna_view, inferred=True)
    g.react('cdna_library', 'INFERRED — copy the selected linker-bearing RNA by RT',
            S.REVERSE_TRANSCRIPTION,
            ((released, R.TEMPLATE), (rt_primer, R.STRUCTURAL), (rt_enzyme, R.CATALYST)),
            (cdna,), reason='This source-bounded handoff groups unreviewed workup '
                            'before RT. The view tracks only the copied strand in the RT mixture. '
                            'RNA removal or second-strand purification before PCR is unverified.')

    pcr_fwd = g.input('pcr_fwd', 'PCR primer contribution at one library end; order unresolved',
                      K.OLIGO, inferred=True)
    pcr_rev = g.input('pcr_rev', 'PCR primer contribution at the opposite end; order unresolved',
                      K.OLIGO, inferred=True)
    pcr_enzyme = g.input('pcr_enzyme', 'PCR polymerase; source stock unresolved',
                         K.CATALYST, inferred=True)
    duplex_parts = [replace(part, top='XXXX') if part.is_role_token() else part
                    for part in cdna_parts]
    duplex = Scene.duplex(duplex_parts, on=copied_arms[1].name,
                          label='INFERRED — selected cDNA duplex spanning both RNA arms')
    duplex.junction('top', second_flank.name, first_flank.name, 'Copied RNA–RNA junction')
    duplex.note('top', 'Both recorded RNA intervals are complemented in the selected first-strand view. '
                'The actual primer- and linker-derived termini remain open.')
    library = g.product('library', 'Reported Illumina–Solexa cDNA library',
                        K.LIBRARY, state=duplex, inferred=True)
    g.react('amplify_library', 'Amplify hybrid-derived cDNA',
            S.PCR, ((cdna, R.TEMPLATE), (pcr_fwd, R.STRUCTURAL), (pcr_rev, R.STRUCTURAL),
                    (pcr_enzyme, R.CATALYST)), (library,),
            geometry=PCRGeometry.unavailable(
                cdna_view, reason='The defining article and cited CRAC main article '
                                  'establish the RT-to-amplification handoff. The Solexa '
                                  'primer orders and occupied contacts remain unresolved.'))
    run_source = 'Published PMC3116431 Results, Chimeric Reads in CLASH Data'
    instrument = g.input('solexa', 'Illumina–Solexa sequencing', K.CONDITION, source=run_source)
    acquired = g.product('sequenced_library', 'Recovered CLASH library at Solexa acquisition',
                         K.LIBRARY, state=library.state, inferred=True)
    g.react('submit_library', 'Submit the hybrid-derived cDNA library for sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)),
            (acquired,), changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_library', acquired.id), run_source)
    g.sequence(acquired, SequencingPlan(acquisition='unspecified',
                                       limitation='The source reports 50-nt Illumina–Solexa reads. '
                                                  'The run layout and primer landings remain unresolved.'))
    g.declare_reviewed_scope(
        ('crosslinked_yeast_extract','igg_resin','capture_igg','tev_protease','release_igg',
         'guanidine','nickel_resin','capture_nickel','ligation_conditions', 'library_linkers', 'hybrid_ligation',
         'cdna_library', 'amplify_library', 'library'), SOURCE)
    g.add_source_item(SourceItem('unreviewed_chemistry','CLASH SI Materials/Methods and CRAC deep-sequencing supplement, including ligase, RNA ends and linker variants','PMC3116431 SI link; DOI10.1073/pnas.0901997106'))
    return g

PAGE_FILE = 'clash.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    terminal = next(iter(graph.sequencing))
    start = graph.materials['nickel_complex']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('hybrid', 'Recover a selected molecule with joined RNA arms',
         'Figure 2A provides both known RNA intervals. The exact flanks and native joined ends remain open.'),
        ('released_hybrid', 'Release the selected RNA before copying',
         'The cited CRAC comparator supports proteinase release. Exact residual peptide '
         'occupancy and CLASH workup remain open.'),
        ('first_cdna', 'INFERRED — copy the RNA chimera into cDNA',
         'The represented first strand copies the two arms and their direct junction.'),
        ('sequenced_library', 'Amplify and recover the hybrid-derived cDNA',
         'The selected duplex retains the same two intervals. The Solexa primer landings remain open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head('CLASH'), '<main class="wrap"><h1>CLASH</h1>',
        '<p><a href="01_clash.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((ReadContent('Reported Solexa read', '50 bases',
                                    'cDNA spanning two RNA-derived intervals',
                                    'Map both intervals within the same read to infer the RNA pairing.'),),
                        'The mapping allows a short gap or overlap between the two hits. '
                        'Native linker identity, the run layout and sequencing-primer positions remain open.'),
        '<h2>From the recovered RNA complex to the sequenced cDNA</h2>',
        workflow_panel(retained),
        '<details><summary>Full yeast complex recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        '</details>',
        '<details><summary>Reported RNA pairing reference</summary>',
        panel(paired_arm_reference().rows(), caption='Reported RDN18–snR55 paired intervals'),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=SelectedJoin('ACGU','UGCA','phosphate','OH').ligate()
    c('selected direct ligation retains both complete RNA arms',p.product,'ACGUUGCA')
    c('selected junction consumes compatible end groups',(p.donor5,p.acceptor3),('consumed','consumed'))
    try:SelectedJoin('ACGU','UGCA','unassigned','unassigned').ligate();bad=False
    except ValueError:bad=True
    c('unknown source ends cannot silently ligate in constructor',bad,True)
    original=Source(sources_root()/'clash__10.1073+pnas.1017386108'/'pnas.1017386108_PMC3116431.html.txt','published Methods1218–1220')
    if have(c,original,label='published library method summary'):
        text=' '.join(original.path.read_text().split())
        c('source retains hybrid ligation on immobilized protein complexes','Protein–RNA complexes were immobilized on nickel beads' in text,True)
    graph = protocol_graph()
    c('Library cDNA production consumes the linker-bearing hybrid class',
      graph.steps['cdna_library'].inputs[0].material, 'released_hybrid')
    c('All known RNA-arm sequences are copied in the order of the selected first strand',
      [seg.top for seg in graph.materials['sequenced_library'].state.strands['top'].segs if not seg.placeholder],
      [revcomp(seg.top.replace('U', 'T')) for seg in
       reversed(graph.materials['hybrid'].state.strands['hybrid RNA'].segs) if not seg.placeholder])
    duplex = graph.materials['sequenced_library'].state
    c('Unknown duplex regions remain paired across the copied junction',
      (duplex.strands['bottom'].partner, duplex.strands['bottom'].unpaired,
       duplex.strands['top'].cells().keys() == duplex.strands['bottom'].cells().keys()),
      ('top', (), True))
    c('Unreviewed chemistry remains a publication blocker',
      any('unreviewed_chemistry' in issue for issue in graph.publication_problems()), True)
    c.report()
if __name__=='__main__':selftest()
