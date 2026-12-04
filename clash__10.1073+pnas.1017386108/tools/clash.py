"""CLASH original: source-limited selected RNA-arm joining, no inferred library recipe."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment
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

def protocol_graph():
    g=ProtocolGraph('CLASH — nickel-immobilized hybrid ligation boundary',authority=SOURCE,representation='published_instance')
    first = Segment("first RNA arm", "XXXXX", placeholder=True)
    second = Segment("second RNA arm", "XXXXX", placeholder=True)
    incoming = Scene()
    incoming.strand("first arm", [first], label="RNA arm on immobilized complex")
    incoming.strand("second arm", [second], label="Partner RNA arm; pairing register and ends unresolved")
    left_linker = Segment("5′ library linker contribution", "[5′ linker]", placeholder=True)
    right_linker = Segment("3′ library linker contribution", "[3′ linker]", placeholder=True)
    joined = Scene()
    joined.strand("hybrid RNA", [left_linker, first, second, right_linker],
                  label="INFERRED — Selected direct chimera with both outer linkers")
    joined.junction("hybrid RNA", first.name, second.name, "Schematic direct RNA–RNA junction")
    joined.note("hybrid RNA", "The source describes outer linker ligation during the same "
                "library-preparation stage. Linker bodies, linked ends and their timing remain open.")
    rna = g.input(
        'nickel_complex', 'UV-crosslinked His-tagged protein/RNA complex immobilized on nickel resin',
        K.MOLECULAR, primary=True, state=incoming,
        chemical_state={'RNA_arms': 'possibly paired; sequences and ends unresolved', 'covalent_RNP': 'retained'})
    condition = g.input('ligation_conditions', 'Source linker ligation at 16 °C or 25 °C', K.CONDITION)
    linkers = g.input('library_linkers', 'Outer oligonucleotide linker contributions; ordering unresolved', K.ADAPTER)
    ligase = g.input('unreviewed_ligase', 'Source ligase; exact identity unresolved', K.CATALYST, inferred=True)
    hybrid = g.product('hybrid', 'Selected on-bead hybrid and linker-bearing RNA class',
                       K.MOLECULAR, state=joined, inferred=True)
    other = g.product('ligation_companions', 'Possible co-present unjoined RNA, linkers and complexes', K.MOLECULAR)
    g.react('hybrid_ligation', 'INFERRED — represent the direct hybrid and attached outer linkers',
            S.PROXIMITY_LIGATION,
            ((rna,R.TEMPLATE),(linkers,R.STRUCTURAL),(condition,R.CONDITION),(ligase,R.CATALYST)),
            (hybrid,other), geometry=AdapterLigationGeometry.unavailable(
                'The defining article supports direct RNA joining and library linker attachment. '
                'Individual strand contacts, end preparation, event order and retained species '
                'remain unresolved.', rna.state))
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Selected-hybrid projection does not establish recovery or disposal of companions.'))
    library_state = Scene()
    library_state.strand("hybrid cDNA", [
        Segment("Hybrid-derived DNA", "[library ends · copied hybrid RNA · library ends]", placeholder=True),
    ], label="Representative sequencing-library contribution")
    library = g.product('library', 'Reported Illumina–Solexa cDNA library',
                        K.LIBRARY, state=library_state)
    g.react('cdna_library', 'Prepare sequenceable cDNA from linker-bearing RNA',
            S.MAGIC, ((hybrid,R.TEMPLATE),), (library,),
            reason='The defining article reports cDNA generation and amplification. Protein '
                   'release, the actual linker variants, reverse transcription, primers and '
                   'physical workup remain unresolved.')
    g.sequence(library, SequencingPlan(acquisition='unspecified',
                                       limitation='The source reports 50-nt Illumina–Solexa reads. '
                                                  'The run layout and primer landings remain unresolved.'))
    g.declare_reviewed_scope(
        ('nickel_complex', 'ligation_conditions', 'library_linkers', 'hybrid_ligation',
         'cdna_library', 'library'), SOURCE)
    g.add_source_item(SourceItem('unreviewed_chemistry','CLASH SI Materials/Methods and CRAC deep-sequencing supplement, including ligase, RNA ends and linker variants','PMC3116431 SI link; DOI10.1073/pnas.0901997106'))
    return g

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
      graph.steps['cdna_library'].inputs[0].material, 'hybrid')
    c('Unreviewed chemistry remains a publication blocker',
      any('unreviewed_chemistry' in issue for issue in graph.publication_problems()), True)
    c.report()
if __name__=='__main__':selftest()
