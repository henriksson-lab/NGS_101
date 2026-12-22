"""BAsE-Seq HBV route from barcode assignment to the custom-primer MiSeq library."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      duplex_rows, feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SequencingPlan, SourceCoverage, SourceItem, Terminal, Disposition)
from protocol_model import closed_circle, role
from protocol_views import SequencingReadout, assemble_page
from tagmentation import compact_gapped_duplex
from endprep import blunt_duplex_scene
from pcr import PCRGeometry, PCRPrimer
from circular import CircularizationGeometry
from page import head,info
PAGE_FILE='base-seq.html'
SOURCE='Hong et al.2014 DOI10.1186/s13059-014-0517-9; published PMC4269956 Methods356; Additionalfile2,2July2014,Steps1–9 and oligo tablep3'
HBV_F='ACTGTTCAAGCCTCCAAGCTG'
HBV_R='AAAAGTTGCATGGTGCTGGTGA'
UNIA='ATGCTGCCTGCAGGATGTCG'
UNIB='GTTCGGTAACTGGAGCTGAC'
SBFI='CCTGCAGG'
CUSTOM_R2_HEAD='GAACCGCTCTTCCGATCT'
CUSTOM_R2=CUSTOM_R2_HEAD+revcomp(HBV_F)
FINAL_F=il.P5+'TAGATCGC'+nx.S5
FINAL_R=il.P7+CUSTOM_R2
FEATURE=feature('base_seq.genome_barcode','linked_read_barcode','degenerate')

def assignment_primer(*,internal_standard=False):
    return Construct([Segment('UniA/SbfI',UNIA),*([Segment('internal-standard insertion','AT')] if internal_standard else []),Segment('genome barcode','N'*20,'umi',placeholder=True,feature=FEATURE),Segment('HBV forward priming site',HBV_F)])

@dataclass(frozen=True)
class ModifiedPrimer:
    """Source physical modifications, not modifications of polymerase-made copies."""
    name:str
    sequence:str
    biotin_at:int|None=None
    ps_after:tuple[int,...]=()
    def __post_init__(self):
        if self.biotin_at is not None and (not 0<=self.biotin_at<len(self.sequence) or self.sequence[self.biotin_at]!='T'):
            raise ValueError('Source internal biotin must occupy a real dT')
        if len(set(self.ps_after))!=len(self.ps_after) or any(not 0<=i<len(self.sequence)-1 for i in self.ps_after):
            raise ValueError('Phosphorothioates join actual adjacent bases')
    def ordering(self):
        return ''.join(('/iBiodT/' if i==self.biotin_at else b)+('*' if i in self.ps_after else '') for i,b in enumerate(self.sequence))
    def rows(self):
        sc=Scene()
        sc.strand('primer',[Segment(self.name,self.sequence)],label=self.name)
        sc.note('primer','Physical ordering: '+self.ordering())
        return sc.rows()

UNI_A_BIO=ModifiedPrimer('Uni-A-SbfI-Bio',UNIA,UNIA.index('T',15),tuple(range(len(UNIA)-6,len(UNIA)-1)))
R2_PRIMER=ModifiedPrimer('Illumina_PE2 SVS.SeqPrimer',CUSTOM_R2,ps_after=(len(CUSTOM_R2)-3,len(CUSTOM_R2)-2))

# ---------------------------------------------------------------------------
# Molecular states.  The top strand is the barcode-assignment (A-SbfI-ID20)
# strand throughout: 5' UniA - N20 - HBV forward site - genome - HBV reverse site
# - UniB 3'.  HBV genome interiors are placeholders; every primer, the SbfI
# remnant and the final flow-cell ends are source sequence.
# ---------------------------------------------------------------------------
SBFI_CUT = UNIA.index(SBFI) + 6            # CCTGCA^GG on both strands
SBFI_REMNANT = UNIA[SBFI_CUT:]              # GGATGTCG retained beside the barcode
SBFI_OVERHANG = UNIA[SBFI_CUT - 4:SBFI_CUT] # TGCA, 3' overhang on the bottom strand
FINAL_R2_PRIMER = R2_PRIMER.sequence


def ph(name, n=12, inferred=False):
    """Paired placeholder for HBV sequence of unspecified length."""
    return Segment(name, 'X' * n, placeholder=True, inferred=inferred)


def barcode():
    return Segment('genome barcode', 'N' * 20, 'umi', placeholder=True, feature=FEATURE)


def hbv_proximal():
    return ph('HBV genome retained after nested deletion')


def hbv_distal():
    return ph('barcode-distal HBV genome')


def hbv_genome():
    return Construct([Segment('HBV forward priming site', HBV_F),
                      ph('HBV genome interior', 16),
                      Segment('HBV reverse priming site', revcomp(HBV_R))],
                     name='Full-length HBV genome')


def tagged_genome(biotin=False):
    unia = Segment('Uni-A with SbfI site', UNIA,
                   note='Internal biotin-dT and five phosphorothioates on the primer-derived top strand'
                   if biotin else '')
    return Construct([unia, barcode(), Segment('HBV forward priming site', HBV_F),
                      hbv_proximal(), hbv_distal(),
                      Segment('HBV reverse priming site', revcomp(HBV_R)),
                      Segment('Uni-B', revcomp(UNIB))],
                     name='Biotin-labelled barcode-tagged HBV genome' if biotin
                     else 'Barcode-tagged HBV genome')


def sbfi_cut_scene():
    top = [Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
           Segment('HBV forward priming site', HBV_F), hbv_proximal(), hbv_distal(),
           Segment('HBV reverse priming site', revcomp(HBV_R)), Segment('Uni-B', revcomp(UNIB))]
    sc = Scene()
    sc.strand('top', top, label='SbfI-cut barcode-tagged genome', mod5='p')
    overhang = Segment('SbfI 3′ overhang', SBFI_OVERHANG)
    sc.anneal('bottom', [*complement_segments(top), overhang], to='top',
              pair=("SbfI-cut Uni-A remnant'", 'SbfI-cut Uni-A remnant'),
              label='protected barcode-proximal end')
    sc.overhang('bottom', overhang.name, polarity='3-prime', owner='substrate', text='3′ TGCA')
    return sc


def exo3_scene():
    """ExoIII shortens the top strand from its barcode-distal 3' end."""
    kept = [Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
            Segment('HBV forward priming site', HBV_F), hbv_proximal()]
    exposed = [hbv_distal(), Segment('HBV reverse priming site', revcomp(HBV_R)),
               Segment('Uni-B', revcomp(UNIB))]
    sc = Scene()
    sc.strand('top', kept, label='top strand shortened from the distal 3′ end', mod5='p')
    bottom = complement_segments(kept + exposed)
    overhang = Segment('SbfI 3′ overhang', SBFI_OVERHANG)
    sc.anneal('bottom', [*bottom, overhang], to='top',
              pair=("SbfI-cut Uni-A remnant'", 'SbfI-cut Uni-A remnant'),
              unpaired=tuple(part.name for part in bottom[:len(exposed)]),
              label='intact bottom strand; distal region single-stranded')
    sc.overhang('bottom', overhang.name, polarity='3-prime', owner='substrate', text='3′ TGCA')
    return sc


def s1_scene():
    kept = [Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
            Segment('HBV forward priming site', HBV_F), hbv_proximal()]
    sc = Scene()
    sc.strand('top', kept, label='nested-deletion fragment', mod5='p')
    overhang = Segment('SbfI 3′ overhang', SBFI_OVERHANG)
    sc.anneal('bottom', [*complement_segments(kept), overhang], to='top',
              pair=("SbfI-cut Uni-A remnant'", 'SbfI-cut Uni-A remnant'),
              label='distal end trimmed to a blunt end')
    sc.overhang('bottom', overhang.name, polarity='3-prime', owner='substrate', text='3′ TGCA')
    return sc


def repaired_construct():
    return Construct([Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
                      Segment('HBV forward priming site', HBV_F), hbv_proximal()],
                     name='Blunt 5′-phosphorylated nested-deletion fragment')


def circle_state():
    return closed_circle('Circle joining the deletion end to the barcode end', (
        Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
        Segment('HBV forward priming site', HBV_F), hbv_proximal()),
        closure_label='blunt deletion end ligated to the Uni-A remnant')


def circle_core():
    """Barcode-carrying stretch of a circle between two Tn5 insertion sites."""
    return [ph('HBV genome from the Tn5 site to the deletion end', inferred=True),
            Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
            Segment('HBV forward priming site', HBV_F),
            ph('HBV genome after the forward priming site', inferred=True)]


def nx_seg(name, seq, tag):
    return Segment(name, seq, tag, inferred=True)


def loaded_adapters():
    """INFERRED standard Nextera XT transposome adapters (both species)."""
    sc = Scene()
    for name, handle, tag in (('S5', nx.S5, 's5'), ('S7', nx.S7, 's7')):
        sc.strand(f'{name} adapter', [nx_seg(f'{name} handle', handle, tag),
                                      nx_seg(f'{name} mosaic end', nx.ME, 'me')],
                  label=f'INFERRED — Nextera {name} transferred strand')
        sc.anneal(f'{name} ME bottom', [nx_seg(f"{name} mosaic end'", nx.ME_RC, 'me')],
                  to=f'{name} adapter', pair=(f"{name} mosaic end'", f'{name} mosaic end'),
                  mod5='p', label=f'{name} non-transferred ME strand')
    return sc


def tagmented_scene():
    """INFERRED canonical Tn5 product carrying the barcode; two 9-nt gaps."""
    gap = nx.TAGMENTATION_GAP
    core = circle_core()
    top = [nx_seg('S5 handle', nx.S5, 's5'), nx_seg('left ME', nx.ME, 'me'),
           Segment('left HBV interval opposite gap', 'X' * gap, placeholder=True), *core]
    bottom = [nx_seg('S7 handle', nx.S7, 's7'), nx_seg('right ME', nx.ME, 'me'),
              Segment('right HBV interval opposite gap', 'X' * gap, placeholder=True),
              *complement_segments(core)]
    sc = Scene()
    sc.strand('top', top, label='INFERRED — barcode-carrying tagmented fragment')
    sc.anneal('bottom', bottom, to='top', pair=(core[-1].name + "'", core[-1].name),
              label='INFERRED — barcode-carrying tagmented fragment')
    sc.anneal('left ME bottom', [nx_seg("left ME'", nx.ME_RC, 'me')], to='top',
              pair=("left ME'", 'left ME'), label='', mod5='p', above=True)
    sc.anneal('right ME bottom', [nx_seg("right ME'", nx.ME_RC, 'me')], to='bottom',
              pair=("right ME'", 'right ME'), label='', mod5='p')
    return compact_gapped_duplex(sc, top='top', bottom='bottom', left_short='left ME bottom',
                                 right_short='right ME bottom', gap_nt=gap)


def filled_construct():
    gap = nx.TAGMENTATION_GAP
    return Construct([nx_seg('S5 handle', nx.S5, 's5'), nx_seg('left ME', nx.ME, 'me'),
                      Segment('left HBV interval opposite gap', 'X' * gap, placeholder=True),
                      *circle_core(),
                      Segment('right HBV interval copied across gap', 'X' * gap, placeholder=True),
                      nx_seg('right ME', nx.ME_RC, 'me'), nx_seg('S7 handle', nx.S7_RC, 's7')],
                     name='INFERRED — gap-filled barcode-carrying fragment')


def final_library():
    return Construct([
        Segment('P5', il.P5, 'p5'),
        Segment('i5-position bases from NexteraXT-PE1', 'TAGATCGC'),
        nx_seg('S5 handle', nx.S5, 's5'), nx_seg('Read 1 mosaic end', nx.ME, 'me'),
        ph('HBV genome from the Tn5 site to the deletion end', inferred=True),
        Segment('SbfI-cut Uni-A remnant', SBFI_REMNANT), barcode(),
        Segment('HBV forward priming site', HBV_F),
        Segment('custom Read 2 primer tail', revcomp(CUSTOM_R2_HEAD)),
        Segment('P7', il.P7_RC, 'p7'),
    ], name='BAsE-Seq library')


READ_PRIMERS = (
    sp.NEXTERA['R1'],
    sp.custom('Read 2', 'Illumina_PE2 SVS.SeqPrimer', FINAL_R2_PRIMER, SOURCE,
              'Custom Read 2 primer; anneals to the HBV forward priming site so Read 2 starts at the barcode.'),
)
READOUT = ('Read 1 uses the standard Nextera Read 1 primer site '
           'installed by the XT transposome (INFERRED standard kit chemistry) and reads HBV '
           'sequence inward from the Tn5 insertion. Read 2 uses the printed custom primer, so its '
           'first 20 bases report the genome barcode, followed by the Uni-A remnant and the HBV '
           'sequence at the deletion end. No index read is reported; the TAGATCGC bases come from '
           'the printed forward PCR primer.')


def protocol_graph():
    g = ProtocolGraph('BAsE-Seq — published HBV route', authority=SOURCE,
                      representation='published_instance')
    scope = []

    def inp(key, label, kind, **kw):
        scope.append(key)
        return g.input(key, label, kind, **kw)

    def step(key, label, kind, inputs, outlabel, state, out_kind=K.MOLECULAR, **kw):
        out = g.product(key + '_product', outlabel, out_kind, state=state)
        g.react(key, label, kind, inputs, (out,), **kw)
        scope.extend((key, out.id))
        return out

    def cleanup(key, material, label, procedure):
        reagent = inp(key + '_beads', procedure, K.SELECTION)
        kept = g.product(key, label, K.MOLECULAR, state=material.state)
        waste = g.product(key + '_reject', 'Removed supernatant and washes', K.WASTE)
        g.react(key + '_step', 'Recover DNA with ' + procedure, S.CLEANUP,
                ((material, R.TEMPLATE), (reagent, R.SELECTION)), (kept, waste))
        scope.extend((key, key + '_step', key + '_reject'))
        g.discard(waste, 'Physical source separation; no perfect recovery or purity asserted.')
        return kept

    def pcr(key, label, material, f, r, fseq, rseq, template, product, outlabel,
            program_label, anneal=None, statement=''):
        poly = inp(key + '_polymerase', 'Long PCR Enzyme Mix', K.CATALYST)
        program = inp(key + '_program', program_label, K.CONDITION)
        fp = PCRPrimer(f.label, fseq, anneal_nt=anneal or len(fseq))
        rp = PCRPrimer(r.label, rseq)
        return step(key, label, S.PCR,
                    ((material, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                     (poly, R.CATALYST), (program, R.CONDITION)), outlabel, product,
                    geometry=PCRGeometry.exact(template, fp, rp, statement=statement))

    hbv = inp('hbv', 'Full-length HBV genomes (10⁶ copies)', K.MOLECULAR,
              state=hbv_genome(), primary=True)
    f = inp('barcode_f', 'A-SbfI-ID20-HBV_For', K.OLIGO, state=assignment_primer())
    r = inp('barcode_r', 'B-HBV_Rev', K.OLIGO,
            state=Construct([Segment('Uni-B', UNIB), Segment('HBV reverse arm', HBV_R)]))
    cur = pcr('assignment', 'Two PCR cycles attach a random barcode to each genome',
              hbv, f, r, assignment_primer().top(), UNIB + HBV_R, hbv_genome(), tagged_genome(),
              'Barcode-tagged HBV genomes',
              '94 °C 5 min; 2 cycles of 94 °C 45 s, 60 °C 4 min, 68 °C 7 min', anneal=len(HBV_F),
              statement='The HBV-specific 3′ arms of the two printed assignment primers pair to the '
                        'genome ends; two cycles give each copied strand its own 20-base barcode.')
    exo = inp('assignment_exoi', 'Exonuclease I', K.CATALYST)
    exo_condition = inp('assignment_exoi_condition', 'Exonuclease I incubation and heat inactivation',
                        K.CONDITION)
    cur = step('primer_digest', 'Digest unused single-stranded assignment primers', S.DIGESTION,
               ((cur, R.TEMPLATE), (exo, R.CATALYST), (exo_condition, R.CONDITION)),
               'Barcode-tagged genomes without free assignment primers', tagged_genome())
    cur = cleanup('assignment_recovered', cur, 'Recovered barcode-tagged genomes', 'AMPure XP (1×)')
    a = inp('unia_bio', 'Uni-A-SbfI-Bio (internal biotin-dT, five phosphorothioates)', K.OLIGO,
            state=UNI_A_BIO)
    b = inp('unib', 'Uni-B', K.OLIGO, state=Construct([Segment('Uni-B', UNIB)]))
    cur = pcr('pcr1', 'Clonal amplification, first stage', cur, a, b, UNIA, UNIB,
              tagged_genome(), tagged_genome(biotin=True),
              'Biotin-labelled copies of each barcoded genome',
              'More than 20 cycles; number set at the log-linear midpoint by real-time PCR',
              statement='Uni-A-SbfI-Bio and Uni-B prime on the universal ends added at barcode '
                        'assignment; the internal biotin lies 3′ of the SbfI cut site.')
    cur = cleanup('pcr1_recovered', cur, 'Recovered first-stage amplicons', 'AMPure XP (0.7×)')
    cur = pcr('pcr2', 'Clonal amplification, second stage in eight pooled wells', cur, a, b, UNIA, UNIB,
              tagged_genome(biotin=True), tagged_genome(biotin=True),
              'Pooled biotin-labelled barcoded genomes',
              'Fewer than 10 cycles set by real-time PCR; eight wells pooled',
              statement='The same universal primers re-amplify the first-stage product.')
    cur = cleanup('pcr2_recovered', cur, 'Recovered pooled amplicons', 'AMPure XP (0.7×)')
    sbfi = inp('sbfi', 'SbfI-HF', K.CATALYST)
    sbfi_condition = inp('sbfi_condition', 'SbfI digestion and heat inactivation', K.CONDITION)
    released = g.product('sbfi_released', 'Released Uni-A end fragment without the biotin',
                         K.WASTE)
    cut = g.product('sbfi_product', 'SbfI-cut genome with a protected barcode-proximal 3′ overhang',
                    K.MOLECULAR, state=sbfi_cut_scene())
    g.react('sbfi_digest', 'Cut at SbfI to protect the barcode-proximal end', S.DIGESTION,
            ((cur, R.TEMPLATE), (sbfi, R.CATALYST), (sbfi_condition, R.CONDITION)), (cut, released))
    scope.extend(('sbfi_digest', 'sbfi_product', 'sbfi_released'))
    cur = cleanup('sbfi_recovered', cut, 'Recovered SbfI-cut genomes', 'AMPure XP (1.8×)')
    g.discard(released, 'The short Uni-A end lacks the biotin and is removed by the following 1.8× AMPure cleanup.')
    exo3 = inp('exo3', 'Exonuclease III', K.CATALYST)
    exo3_condition = inp('exo3_condition', 'Exonuclease III time course: aliquots at 1, 3, 5, 7 and 9 min',
                         K.CONDITION)
    cur = step('nested_deletion', 'Shorten the top strand from the unprotected distal end', S.DIGESTION,
               ((cur, R.TEMPLATE), (exo3, R.CATALYST), (exo3_condition, R.CONDITION)),
               'Nested deletions with a single-stranded distal region', exo3_scene())
    s1 = inp('s1', 'S1 nuclease', K.CATALYST)
    s1_condition = inp('s1_condition', 'Each aliquot into S1 nuclease mix', K.CONDITION)
    cur = step('s1_digest', 'Trim the single-stranded distal region', S.DIGESTION,
               ((cur, R.TEMPLATE), (s1, R.CATALYST), (s1_condition, R.CONDITION)),
               'Nested-deletion fragments with a blunt distal end', s1_scene())
    stop = inp('s1_stop', 'S1 stop buffer (EDTA) and heat inactivation; aliquots pooled', K.CONDITION)
    cur = step('stop_s1', 'Stop S1 and pool the time-course aliquots', S.QUENCHING,
               ((cur, R.TEMPLATE), (stop, R.CONDITION)), 'Pooled nested-deletion fragments', s1_scene())
    cur = cleanup('s1_recovered', cur, 'Recovered nested-deletion fragments', 'AMPure XP (1.8×)')
    beads = inp('streptavidin', 'Streptavidin Dynabeads', K.SELECTION)
    bound = g.product('bound_biotin', 'Bead-bound biotinylated barcode fragments', K.MOLECULAR,
                      state=s1_scene())
    unbound = g.product('unbound_biotin', 'Unbound fraction and washes', K.WASTE)
    g.react('capture_biotin', 'Capture barcode-carrying fragments by their biotin', S.AFFINITY_CAPTURE,
            ((cur, R.TEMPLATE), (beads, R.SELECTION)), (bound, unbound))
    scope.extend(('capture_biotin', 'bound_biotin', 'unbound_biotin'))
    g.discard(unbound, 'Magnetic separation and washes remove fragments without the biotin label.')
    pbi = inp('pbi_release', 'Two PB buffer elutions at 50 °C onto one MinElute column', K.CONDITION)
    cur = step('release_biotin', 'Release the captured fragments from the beads', S.GENERIC,
               ((bound, R.TEMPLATE), (pbi, R.CONDITION)), 'Released barcode-carrying fragments',
               s1_scene(), changes_molecule=False)
    repair = inp('end_repair', 'T4 DNA polymerase and T4 polynucleotide kinase with dNTPs', K.CATALYST)
    repair_condition = inp('end_repair_condition', 'End repair incubation and heat inactivation', K.CONDITION)
    cur = step('repair', 'Blunt the SbfI end and phosphorylate both 5′ ends', S.END_REPAIR,
               ((cur, R.TEMPLATE), (repair, R.CATALYST), (repair_condition, R.CONDITION)),
               'Blunt 5′-phosphorylated barcode fragments',
               blunt_duplex_scene(repaired_construct(), label='blunt barcode fragment',
                                  five_prime_phosphates=(True, True)))
    cur = cleanup('repair_recovered', cur, 'Recovered blunt fragments', 'AMPure XP (0.7×)')
    ligase = inp('t4ligase', 'T4 DNA ligase', K.CATALYST)
    dilute = inp('circle_condition', 'Dilute ligation: ≤100 ng in 45 ml at 10 °C for 16 h', K.CONDITION)
    closure = CircularizationGeometry.known(
        'double-strand intramolecular ligation',
        statement='Additional file 2 Step 7 joins the blunt 5′-phosphorylated deletion end to the '
                  'blunt Uni-A remnant with T4 DNA ligase at high dilution.')
    cur = step('circularize', 'Join the deletion end to the barcode end', S.CIRCULARIZATION,
               ((cur, R.TEMPLATE), (ligase, R.CATALYST), (dilute, R.CONDITION)),
               'Circles placing HBV sequence from the deletion end next to the barcode',
               circle_state(), geometry=closure)
    cur = cleanup('circles_precipitated', cur, 'Precipitated circle preparation',
                  'isopropanol precipitation with GlycoBlue')
    enz = inp('circle_exonucleases', 'Lambda exonuclease and Exonuclease I', K.CATALYST)
    enz_condition = inp('circle_exonucleases_condition', 'Exonuclease digestion and heat inactivation',
                        K.CONDITION)
    cur = step('remove_linear', 'Digest DNA that was not circularized', S.DIGESTION,
               ((cur, R.TEMPLATE), (enz, R.CATALYST), (enz_condition, R.CONDITION)),
               'Circle-enriched DNA', circle_state())
    cur = cleanup('circle_recovered', cur, 'Recovered circles (1 ng to tagmentation)', 'AMPure XP (1.8×)')
    xt = inp('nextera_xt', 'INFERRED — Nextera XT transposome adapters (standard kit)', K.ADAPTER,
             state=loaded_adapters(), inferred=True)
    tn5 = inp('nextera_xt_tn5', 'Nextera XT Tn5 transposase', K.CATALYST)
    tagmented = g.product('tagmented', 'INFERRED — tagmented fragment carrying the barcode',
                          K.MOLECULAR, state=tagmented_scene(), inferred=True)
    others = g.product('tagmented_others', 'Tagmented fragments without the barcode-proximal HBV site',
                       K.MOLECULAR)
    g.react('tagment', 'Fragment the circles and attach Nextera adapters', S.TAGMENTATION,
            ((cur, R.TEMPLATE), (xt, R.STRUCTURAL), (tn5, R.CATALYST)), (tagmented, others))
    g.mark_terminal(Terminal(others.id, Disposition.UNRESOLVED,
                             'These fragments lack the HBV forward site used by the reverse PCR primer; '
                             'they remain in the PCR but are not exponentially amplified.'))
    scope.extend(('tagment', 'tagmented', 'tagmented_others'))
    npm = inp('npm', 'Nextera PCR Master Mix', K.CATALYST)
    fill = inp('fill_condition', '72 °C, 3 min before denaturation', K.CONDITION)
    filled = step('gap_fill', 'INFERRED — Fill the 9-base gaps and copy the adapters', S.EXTENSION,
                  ((tagmented, R.TEMPLATE), (npm, R.CATALYST), (fill, R.CONDITION)),
                  'INFERRED — gap-filled barcode-carrying fragment', filled_construct())
    pf = inp('final_f', 'NexteraXT-PE1', K.OLIGO, state=Construct([Segment('NexteraXT-PE1', FINAL_F)]))
    pr = inp('final_r', 'Illumina-PE2_HBV-For.RevComp', K.OLIGO,
             state=Construct([Segment('Illumina-PE2_HBV-For.RevComp', FINAL_R)]))
    program = inp('final_pcr_program', '14 cycles (more if input is below 1 ng)', K.CONDITION)
    amplified = step('final_pcr', 'Add flow-cell ends and select barcode-carrying fragments', S.PCR,
                     ((filled, R.TEMPLATE), (pf, R.STRUCTURAL), (pr, R.STRUCTURAL),
                      (npm, R.CATALYST), (program, R.CONDITION)),
                     'BAsE-Seq library before size selection', final_library(), out_kind=K.LIBRARY,
                     geometry=PCRGeometry.exact(
                         filled_construct(), PCRPrimer('NexteraXT-PE1', FINAL_F, anneal_nt=len(nx.S5)),
                         PCRPrimer('Illumina-PE2_HBV-For.RevComp', FINAL_R, anneal_nt=len(HBV_F)),
                         statement='NexteraXT-PE1 primes on the S5 handle; the reverse primer pairs '
                                   'with the HBV forward priming site next to the barcode and copies '
                                   'through the circle junction to the Tn5 end.'))
    beads065 = inp('size_select_beads', 'AMPure XP (0.65×)', K.SELECTION)
    library = g.product('library', 'Size-selected BAsE-Seq library', K.LIBRARY, state=final_library())
    small = g.product('library_small', 'Short fragments and primers removed by size selection', K.WASTE)
    g.react('size_select', 'Keep the longer library fragments', S.SELECTION,
            ((amplified, R.TEMPLATE), (beads065, R.SELECTION)), (library, small), changes_molecule=False)
    g.discard(small, 'Removed by 0.65× bead size selection.')
    scope.extend(('size_select', 'library', 'library_small'))
    g.sequence(library, SequencingPlan(
        library=final_library(), primers=READ_PRIMERS, acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'extract_then_include'},
        limitation=READOUT))
    g.declare_reviewed_scope(scope, SOURCE)
    g.add_source_item(SourceItem(
        'pending_geometry', 'Full HBV product, source enzyme/end chemistry, historical NexteraXT guide and sequencing-primer declarations',
        'Actual linked historical kit original needs version identification; all exact full-strand/substrate geometry not yet assembled. No source nondisclosure claim.'))
    g.cover_source_item(SourceCoverage(
        'pending_geometry', 'modelled', 'library',
        'Reviewed 2026-12-22. Every strand from barcode assignment to the final library is modelled '
        'from Additional file 2 (oligo table p3, Steps 1–9): primer-derived ends, SbfI cut and its '
        '3′ TGCA overhang, ExoIII/S1 nested deletion, T4 polymerase/PNK blunting, dsDNA '
        'circularization, Nextera XT tagmentation, gap filling and the custom-primer PCR. The Nextera '
        'XT adapters, gap fill and Read 1 primer are standard vendor chemistry drawn as inferred with '
        'the kit named (user rule 2026-12-20); Step 8 replaces the kit index primers with the printed '
        'custom primers and Step 9 names the custom Read 2 primer.'))
    return g


def retained_route(g):
    start = g.materials['hbv']
    workflow = Workflow(MolecularState('Full-length HBV genome',
                                       tuple(duplex_rows(start.state, label=start.state.name))),
                        track_graph=False)
    for key, title, caption in (
        ('assignment_product', 'Attach a random barcode',
         'Two PCR cycles copy each genome with a primer carrying Uni-A, the SbfI site and 20 random bases.'),
        ('pcr2_product', 'Amplify each barcoded genome',
         'Uni-A-SbfI-Bio and Uni-B make many copies; the biotin sits beside the barcode.'),
        ('sbfi_product', 'Protect the barcode end',
         'SbfI leaves a 4-base 3′ overhang that Exonuclease III cannot attack.'),
        ('nested_deletion_product', 'Delete from the distal end',
         'Exonuclease III removes the top strand from the unprotected end for a timed interval.'),
        ('s1_digest_product', 'Trim to a blunt deletion end',
         'S1 nuclease removes the single-stranded region left by Exonuclease III.'),
        ('bound_biotin', 'Keep the barcode-carrying fragments',
         'Streptavidin beads hold the biotin beside the barcode; the released Uni-A ends and other DNA wash away.'),
        ('repair_product', 'Blunt and phosphorylate both ends',
         'T4 DNA polymerase removes the SbfI overhang; T4 PNK adds 5′ phosphates.'),
        ('circularize_product', 'Bring the deletion end next to the barcode',
         'Dilute ligation closes each fragment. Different deletion lengths place different HBV regions beside the barcode.'),
        ('tagmented', 'INFERRED — Tagment the circle',
         'Nextera XT transposition opens the circle and leaves the S5 or S7 adapter at each new end.'),
        ('final_pcr_product', 'Copy from the HBV primer site to the Tn5 end',
         'The reverse primer reads out through the barcode and junction; the forward primer adds P5.'),
    ):
        output = g.materials[key]
        state = output.state
        rows = state.rows() if hasattr(state, 'rows') and not isinstance(state, Construct) \
            else duplex_rows(state, label=state.name)
        workflow.react(title, rows, name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    g = protocol_graph().require_publishable()
    return assemble_page(g, [
        head('BAsE-Seq'), '<main class="wrap" data-protocol-complete="true"><h1>BAsE-Seq</h1>',
        '<p>BAsE-Seq gives each full-length HBV genome a random 20-base barcode, then uses nested '
        'deletion and circularization to bring different parts of that genome next to the barcode. '
        'Reads sharing a barcode are assembled into one viral haplotype. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1186/s13059-014-0517-9">Hong et al., Genome Biology (2014)</a> · '
        '<a href="01_base-seq.html">Research notes</a></p>',
        info('All primers come from the Additional file 2 oligo table. HBV genome interiors are drawn '
             'as placeholders. The Nextera XT transposome adapters and gap filling are standard kit '
             'chemistry and are marked INFERRED; the study replaces the kit index primers with its '
             'own PCR primers.'),
        '<h2>From the HBV genome to the sequencing library</h2>',
        retained_route(g),
        '<details><summary>Full preparation with cleanups and inputs</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'library')),
        '</details>',
        SequencingReadout(
            'library',
            caption='BAsE-Seq library: Nextera Read 1 (INFERRED standard primer) and the printed custom Read 2 primer'),
        '</main>',
    ])


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();p=sources_root()/HERE.parent.name/'s13059-014-0517-9_supp_13059_2014_517_MOESM2_ESM.pdf.txt'
    if p.exists():
        txt=''.join(p.read_text().split()).upper()
        for name,written in [('assignmentF',assignment_primer().top()),('standardF',assignment_primer(internal_standard=True).top()),('assignmentR',UNIB+HBV_R),('UniAmodified',UNI_A_BIO.ordering()),('UniB',UNIB),('finalF',FINAL_F),('finalR',FINAL_R),('customR2modified',R2_PRIMER.ordering())]:
            c('Detailed original transcription '+name,written.upper() in txt,True)
    else:c.skip('Original transcription','External source unavailable')
    g=protocol_graph()
    c('Every authoritative source item is accounted for', g.publication_problems(), [])
    c('Read 2 begins with the genome barcode',
      sp.locate(final_library(), READ_PRIMERS[1]).reads_from, 'genome barcode')
    c('Publishable page carries the graph-complete marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
