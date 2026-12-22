"""CLASH original (yeast snoRNP CRAC data): RNA–RNA hybrids joined during on-bead linker ligation."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import (AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
                            SequencingPlan, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from pcr import PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
import seqprimers as sp
SOURCE = ('Kudla et al. 2011 doi:10.1073/pnas.1017386108, published PMC3116431 '
          'Figure 1, Results 1129–1151 and Methods 1218–1220.')
SI = ('Kudla et al. 2011, published SI (pnas.201017386si.pdf), SI Materials and Methods: '
      'Cross-Linking, Library Preparation, and Sequencing; Bioinformatic Analyses.')
CRAC_SI = ('Granneman et al. 2009 SI (0901997106si.pdf), the detailed protocol cited by the CLASH SI: '
           'Extract Preparation and Affinity Purifications; Cloning of Cross-Linked RNA Fragments; Table S5.')
PCR_PRIMER_EXCEPTIONS = {}
# Oligonucleotides printed in the CLASH SI (verbatim). The CLASH SI prints the
# Solexa 5′ linker without marking RNA; the DNA/RNA boundary (GTT | CAG…) is
# taken from the italics of the cited CRAC Table S5, which prints the same oligo.
SOLEXA3 = 'TCGTATGCCGTCTTCTGCTTGT'                                   # 5′ rApp, 3′ ddC
SOLEXA5_PRINTED = 'GTTCAGAGUUCUACAGUCCGACGAUC'                     # 5′ InvddT
SOLEXA5_DNA_PART, SOLEXA5_RNA_PART = SOLEXA5_PRINTED[:3], SOLEXA5_PRINTED[3:]
SOLEXA_RT = 'CAAGCAGAAGACGGCATAC'
SOLEXA_PCR_FORW = 'AATGATACTGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'
SOLEXA_PCR_REV = 'CAAGCAGAAGACGGCATACGA'
SOLEXA5_AS_DNA = SOLEXA5_PRINTED.replace('U', 'T')
SMALL_RNA_SEQ_PRIMER = 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC'          # Illumina, inferred
L5_DNA = Segment('Solexa 5′ linker DNA', SOLEXA5_DNA_PART, 'r1')
L5_RNA = Segment('Solexa 5′ linker RNA', SOLEXA5_RNA_PART, 'r1')
L3_LEAD = Segment('Solexa 3′ linker 5′ bases', SOLEXA3[:2], 'p7')
L3_CONTACT = Segment('Solexa 3′ linker RT site', SOLEXA3[2:21], 'p7')
L3_TAIL = Segment('Solexa 3′ linker 3′ base', SOLEXA3[21:], 'p7')
if L3_CONTACT.top != revcomp(SOLEXA_RT) or SOLEXA_PCR_FORW[-21:] != SOLEXA5_AS_DNA[:21] \
        or revcomp(SOLEXA_PCR_REV) != SOLEXA3[:21]:
    raise ValueError('CLASH SI primers no longer pair with the CLASH SI linkers')
RT_PRIMER = Segment('Solexa RT primer', SOLEXA_RT, 'p7')
RT_LEAD_COPY = Segment('Copy of 3′ linker 5′ bases', revcomp(L3_LEAD.top), 'p7')
FORW_TAIL = Segment('Solexa PCR Forw 5′ tail', SOLEXA_PCR_FORW[:23], 'p5')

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



def arms():
    contact = paired_arm_reference()
    rdn18 = contact.strands['18S target'].segs
    snr55 = contact.strands['snR55 guide'].segs
    flank = lambda name: Segment(name, '[RNA flank]', placeholder=True)
    first = [flank('RDN18 distal flank'), *rdn18, flank('RDN18 joining flank')]
    second = [flank('snR55 joining flank'), *snr55, flank('snR55 distal flank')]
    return first, second


def as_dna(parts):
    return [Segment(p.name + ' (DNA)', 'XXXX', placeholder=True) if p.placeholder
            else Segment(p.name + ' (DNA)', p.top.replace('U', 'T')) for p in parts]


def library():
    first, second = arms()
    return Construct([FORW_TAIL, Segment('Solexa 5′ linker copy', SOLEXA5_AS_DNA, 'r1'),
                      *as_dna(first), *as_dna(second),
                      Segment('Solexa 3′ linker copy', SOLEXA3[:21], 'p7')],
                     name='CLASH Solexa library (RDN18–snR55 chimera)')


def linker_state(*, five_prime=False):
    view = Scene()
    if five_prime:
        view.strand('Solexa 5′ linker', [L5_DNA, L5_RNA], mod5='invddT', mod3='OH',
                    label='Solexa 5′ linker (DNA–RNA)')
        view.ligation_end('Solexa 5′ linker', L5_RNA.name, kind='single-strand',
                          polarity='3-prime', owner='adapter', text='Acceptor 3′ hydroxyl')
    else:
        view.strand('Solexa 3′ linker', [L3_LEAD, L3_CONTACT, L3_TAIL], mod5='rApp', mod3='ddC',
                    label='Solexa 3′ linker (preadenylated DNA)')
        view.ligation_end('Solexa 3′ linker', L3_LEAD.name, kind='single-strand',
                          polarity='5-prime', owner='adapter', text='Preadenylated 5′ donor')
    return view


def arm_state(stage):
    """Two crosslinked RNA arms through end repair, 3′ linker, PNK and the joining reaction."""
    first, second = arms()
    view = Scene()
    if stage in ('digested', 'repaired', 'linked3', 'phosphorylated'):
        ends = {'digested': ('OH', 'p'), 'repaired': ('OH', 'OH'),
                'linked3': ('OH', 'OH'), 'phosphorylated': ('p', 'OH')}[stage]
        view.strand('first arm', first, mod5=ends[0], mod3=ends[1] if stage != 'digested' else '>p',
                    label='RDN18 arm (pre-rRNA)')
        tail = [L3_LEAD, L3_CONTACT, L3_TAIL] if stage in ('linked3', 'phosphorylated') else []
        # snR55 guide 80–85 pairs with RDN18 1272–1277 (Figure 2A); flanks stay unpaired.
        view.anneal('second arm', [*second, *tail], to='first arm', pair=(second[1].name, first[3].name),
                    unpaired=tuple(x.name for x in (second[0], second[2], second[4], *tail)),
                    mod5=ends[0], mod3='ddC' if tail else ('>p' if stage == 'digested' else 'OH'),
                    label='snR55 arm (snoRNA guide)')
        if tail:
            view.junction('second arm', second[-1].name, L3_LEAD.name, '3′ ligation')
        if stage == 'repaired':
            view.ligation_end('second arm', second[-1].name, kind='single-strand', polarity='3-prime',
                              owner='substrate', text='snR55 arm 3′ hydroxyl')
        if stage == 'phosphorylated':
            view.ligation_end('first arm', first[0].name, kind='single-strand', polarity='5-prime',
                              owner='substrate', text='RDN18 arm 5′ phosphate')
        return view
    joined = [L5_DNA, L5_RNA, *first, *second, L3_LEAD, L3_CONTACT, L3_TAIL]
    view.strand('hybrid RNA', joined, mod5='invddT', mod3='ddC',
                label='Linker-flanked RDN18–snR55 chimera')
    view.junction('hybrid RNA', L5_RNA.name, first[0].name, '5′ ligation')
    view.junction('hybrid RNA', first[-1].name, second[0].name, 'RNA–RNA join')
    view.junction('hybrid RNA', second[-1].name, L3_LEAD.name, '3′ ligation')
    if stage in ('primed', 'copied'):
        product = [RT_PRIMER, RT_LEAD_COPY] if stage == 'copied' else [RT_PRIMER]
        view.anneal('RT primer', product, to='hybrid RNA', pair=(RT_PRIMER.name, L3_CONTACT.name),
                    label='Solexa RT primer' + (' and first copied bases' if stage == 'copied' else ''))
        if stage == 'copied':
            copies = [role('Copy of ' + p.name) if p.placeholder
                      else Segment('Copy of ' + p.name, revcomp(p.top.replace('U', 'T')))
                      for p in reversed((*first, *second))]
            view.strand('First-strand cDNA',
                        [RT_PRIMER, RT_LEAD_COPY, *copies,
                         Segment('Copy of Solexa 5′ linker', revcomp(SOLEXA5_AS_DNA), 'r1')],
                        label='Complete first strand when copying reaches the 5′ linker')
    return view


def protocol_graph():
    g = ProtocolGraph('CLASH — yeast snoRNP hybrids', authority=SOURCE, representation='published_instance')
    cells = g.input('yeast', 'HTP-tagged Nop1, Nop56 or Nop58 yeast strains (BY4741)', K.BIOLOGICAL,
                    primary=True, source=SI)
    uv = g.input('uv_conditions', 'In vivo UV in a Stratalinker; CLASH SI 1.6 mJ/cm², CRAC SI 1.6 J/cm²',
                 K.CONDITION, source=SI)
    crosslinked = g.product('crosslinked_cells', 'Yeast cells with covalent RNA–protein complexes',
                            K.MOLECULAR)
    g.react('crosslink', 'Crosslink RNA–protein complexes in intact yeast', S.CROSS_LINKING,
            ((cells, R.TEMPLATE), (uv, R.CONDITION)), (crosslinked,), source=SI)
    lysis = g.input('lysis_conditions', 'Zirconia-bead lysis and clarifying spins (CRAC SI)', K.CONDITION,
                    source=CRAC_SI)
    extract = g.product('crosslinked_yeast_extract', 'Clarified extract with crosslinked complexes', K.MOLECULAR)
    debris = g.product('lysis_debris', 'Cell debris removed by centrifugation', K.WASTE)
    g.react('extract_cells', 'Lyse the cells and clarify the extract', S.EXTRACTION,
            ((crosslinked, R.TEMPLATE), (lysis, R.CONDITION)), (extract, debris), source=CRAC_SI)
    g.discard(debris, 'Pellets from the clarifying spins.')
    igg = g.input('igg_resin', 'IgG Sepharose, washed in lysis buffer', K.SELECTION, source=SOURCE)
    captured = g.product('igg_captured_rnp', 'IgG-bound crosslinked complexes', K.MOLECULAR)
    unbound_igg = g.product('igg_unbound_rnp', 'Unbound extract and washes', K.WASTE)
    g.react('capture_igg', 'Capture crosslinked yeast complexes on IgG Sepharose',
            S.AFFINITY_CAPTURE, ((extract, R.TEMPLATE), (igg, R.SELECTION)), (captured, unbound_igg))
    g.discard(unbound_igg, 'Unbound extract and washes.')
    tev = g.input('tev_protease', 'GST-TEV protease', K.CATALYST, source=CRAC_SI)
    released = g.product('tev_released_rnp', 'Released crosslinked protein–RNA complexes', K.MOLECULAR)
    g.react('release_igg', 'Release complexes by TEV cleavage', S.DEPROTEINIZATION,
            ((captured, R.TEMPLATE), (tev, R.CATALYST)), (released,))
    rnase = g.input('rnase', 'RNace-IT RNase A/T1 mixture, 1 unit, 5 min at 37 °C', K.CATALYST, source=SI)
    digested = g.product('partial_digest', 'Protected, base-paired RNA fragments on the complexes',
                         K.MOLECULAR, state=arm_state('digested'))
    g.react('trim_rna', 'Partially digest the RNA; base-paired fragments stay together', S.DIGESTION,
            ((released, R.TEMPLATE), (rnase, R.CATALYST)), (digested,), source=SI)
    guanidine = g.input('guanidine', 'Guanidine-HCl to 6 M, 300 mM NaCl, 10 mM imidazole',
                        K.MOLECULAR, source=CRAC_SI)
    nickel = g.input('nickel_resin', 'Nickel agarose, then wash buffer I and PNK-buffer washes',
                     K.SELECTION, source=CRAC_SI)
    rna = g.product('nickel_complex', 'Crosslinked complexes with paired RNA arms on nickel beads',
                    K.MOLECULAR, state=digested.state)
    unbound_nickel = g.product('nickel_unbound_rnp', 'Unbound material and washes', K.WASTE)
    g.react('capture_nickel', 'Capture the denatured complexes on nickel; RNA duplexes persist',
            S.AFFINITY_CAPTURE, ((digested, R.TEMPLATE), (guanidine, R.STRUCTURAL), (nickel, R.SELECTION)),
            (rna, unbound_nickel), source=SOURCE)
    g.discard(unbound_nickel, 'Unbound material and guanidine washes.')
    ap = g.input('phosphatase', 'TSAP alkaline phosphatase with RNasin, 30 min at 37 °C', K.CATALYST,
                 source=CRAC_SI)
    repaired = g.product('repaired', 'Paired RNA arms with 3′ hydroxyl ends', K.MOLECULAR,
                         state=arm_state('repaired'))
    g.react('repair3', 'Remove the 3′ phosphates left by RNase cleavage', S.DEPHOSPHORYLATION,
            ((rna, R.TEMPLATE), (ap, R.CATALYST)), (repaired,), source=CRAC_SI)
    ligase = g.input('rna_ligase', 'T4 RNA ligase (NEB)', K.CATALYST, source=CRAC_SI)
    a3 = g.input('solexa_adapter3', 'Solexa 3′ linker (CLASH SI)', K.ADAPTER, state=linker_state(), source=SI)
    l3_conditions = g.input('ligate3_conditions', '1× PNK buffer without ATP, 6 h at 25 °C (CRAC SI)',
                            K.CONDITION, source=CRAC_SI)
    linked3 = g.product('linked3', 'snR55 arm carrying the Solexa 3′ linker', K.MOLECULAR,
                        state=arm_state('linked3'))
    g.react('ligate3', 'Join the preadenylated 3′ linker to the 3′ end of one arm', S.LIGATION,
            ((repaired, R.TEMPLATE), (a3, R.STRUCTURAL), (ligase, R.CATALYST), (l3_conditions, R.CONDITION)),
            (linked3,), source=SI,
            geometry=AdapterLigationGeometry.known(
                'single-strand', repaired.state, a3.state,
                statement='Without ATP only the preadenylated linker can be joined. The RNA 5′ ends are '
                          'still hydroxyls, so the two arms cannot yet be ligated to each other.'))
    pnk = g.input('pnk', 'T4 polynucleotide kinase with [γ-32P]ATP, then cold ATP', K.CATALYST, source=CRAC_SI)
    phosphorylated = g.product('labelled', 'Both arms carry 5′ phosphates', K.MOLECULAR,
                               state=arm_state('phosphorylated'))
    g.react('label5', 'Phosphorylate and radiolabel the RNA 5′ ends', S.PHOSPHORYLATION,
            ((linked3, R.TEMPLATE), (pnk, R.CATALYST)), (phosphorylated,), source=CRAC_SI)
    a5 = g.input('solexa_adapter5', 'Solexa 5′ linker (CLASH SI)', K.ADAPTER,
                 state=linker_state(five_prime=True), source=SI)
    l5_conditions = g.input('ligate5_conditions', '1 mM ATP, overnight at 16 °C (CRAC SI)', K.CONDITION,
                            source=CRAC_SI)
    hybrid = g.product('hybrid', 'Linker-flanked RDN18–snR55 chimera', K.MOLECULAR,
                       state=arm_state('joined'))
    others = g.product('ligation_companions', 'Unjoined arms with or without linkers', K.MOLECULAR)
    g.react('ligate5', 'INFERRED — join the paired arms and the 5′ linker in the ATP-containing ligation',
            S.LIGATION,
            ((phosphorylated, R.TEMPLATE), (a5, R.STRUCTURAL), (ligase, R.CATALYST),
             (l5_conditions, R.CONDITION)), (hybrid, others), source=SI,
            geometry=AdapterLigationGeometry.known(
                'single-strand', phosphorylated.state, a5.state,
                statement='INFERRED — the 5′ linker joins the 5′ phosphate of the RDN18 arm. The CLASH SI '
                          'says chimeras formed during the linker ligations. The arm-to-arm join needs a '
                          '5′ phosphate, which the RNA has only after PNK, so it is placed in this reaction.'))
    g.mark_terminal(Terminal(others.id, Disposition.UNRESOLVED,
                             'Nonchimeric products continue as ordinary CRAC library molecules.'))
    imidazole = g.input('imidazole', 'Elution buffer with 150 mM imidazole', K.MOLECULAR, source=CRAC_SI)
    eluate = g.product('eluate', 'Eluted radiolabelled RNPs', K.MOLECULAR, state=hybrid.state)
    g.react('elute', 'Elute the RNPs from the nickel beads', S.GENERIC,
            ((hybrid, R.TEMPLATE), (imidazole, R.STRUCTURAL)), (eluate,), changes_molecule=False,
            reason='Affinity elution; recovery is not calculated.', source=CRAC_SI)
    gel = g.input('rnp_gel', 'TCA precipitation, 4–12% NuPAGE, nitrocellulose transfer, autoradiography',
                  K.SELECTION, source=CRAC_SI)
    slice_ = g.product('membrane_slice', 'Membrane slice at and above the tagged protein band', K.MOLECULAR,
                       state=hybrid.state)
    gel_rest = g.product('gel_rest', 'Rest of the gel lane and membrane', K.WASTE)
    g.react('select_rnp', 'Select the crosslinked RNPs by size on a membrane', S.SELECTION,
            ((eluate, R.TEMPLATE), (gel, R.SELECTION)), (slice_, gel_rest), source=CRAC_SI)
    g.discard(gel_rest, 'Outside the excised slice.')
    proteinase = g.input('release_proteinase_k', 'Proteinase K in SDS/EDTA; phenol–chloroform, ethanol precipitation',
                         K.CATALYST, source=CRAC_SI)
    released_rna = g.product('released_hybrid', 'Linker-flanked chimeric RNA released from the protein',
                             K.MOLECULAR, state=hybrid.state)
    g.react('release_hybrid', 'Digest the crosslinked protein and recover the RNA', S.DEPROTEINIZATION,
            ((slice_, R.TEMPLATE), (proteinase, R.CATALYST)), (released_rna,), source=CRAC_SI)
    rt_primer_state = Scene()
    rt_primer_state.strand('Solexa RT primer', [RT_PRIMER])
    rt_primer = g.input('rt_primer', 'Solexa RT oligo (CLASH SI)', K.OLIGO, state=rt_primer_state, source=SI)
    primed = g.product('primed_rna', 'RT primer annealed to the 3′ linker', K.MOLECULAR,
                       state=arm_state('primed'))
    carried = g.product('primed_rt_oligo', 'Annealed RT primer carried into the reaction', K.OLIGO,
                        state=rt_primer_state)
    g.react('anneal_rt_primer', 'Anneal the RT primer to the 3′ linker', S.HYBRIDIZATION,
            ((released_rna, R.TEMPLATE), (rt_primer, R.STRUCTURAL)), (primed, carried), source=SI)
    rt_enzyme = g.input('rt_enzyme', 'SuperScript III, manufacturer’s procedure (CRAC SI)', K.CATALYST,
                        source=CRAC_SI)
    rt_nt = g.input('rt_nts', 'dNTPs for reverse transcription', K.MOLECULAR, source=CRAC_SI)
    cdna = g.product('first_cdna', 'First-strand cDNA across the RNA–RNA junction', K.MOLECULAR,
                     state=arm_state('copied'), chemical_state={'RNA_retained': True})
    g.react('cdna_library', 'Copy the chimera from the 3′ linker through the 5′ linker',
            S.REVERSE_TRANSCRIPTION,
            ((primed, R.TEMPLATE), (carried, R.STRUCTURAL), (rt_enzyme, R.CATALYST), (rt_nt, R.NUCLEOTIDES)),
            (cdna,), source=SI)
    pcr_fwd = g.input('pcr_fwd', 'Solexa PCR Forw (CLASH SI)', K.OLIGO, source=SI,
                      state=Construct([FORW_TAIL, Segment('Forw 5′-linker match', SOLEXA_PCR_FORW[23:], 'r1')],
                                      name='Solexa PCR Forw'))
    pcr_rev = g.input('pcr_rev', 'Solexa PCR Rev (CLASH SI)', K.OLIGO, source=SI,
                      state=Construct([Segment('Solexa PCR Rev', SOLEXA_PCR_REV, 'p7')], name='Solexa PCR Rev'))
    pcr_enzyme = g.input('pcr_enzyme', 'LA Taq polymerase (CRAC SI)', K.CATALYST, source=CRAC_SI)
    pcr_nt = g.input('pcr_nts', 'dNTPs, 0.25 mM', K.MOLECULAR, source=CRAC_SI)
    pcr_conditions = g.input('pcr_conditions', '0.2 µM each primer; 20–30 cycles of 98 °C 20 s, 52 °C 20 s, '
                             '68 °C 20 s (CRAC SI)', K.CONDITION, source=CRAC_SI)
    contact = StrandPCRGeometry(
        cdna.state, (PCRStrandContact('First-strand cDNA', 'pcr_fwd',
                                      Construct([Segment('Solexa PCR Forw', SOLEXA_PCR_FORW)],
                                                name='Solexa PCR Forw'), 21),),
        'Solexa PCR Forw pairs over its 3′ 21 bases with the copied 5′ linker at the 3′ end of the first '
        'strand. Solexa PCR Rev then pairs with the copied RT primer and the two 3′-linker bases beyond it.',
        template_id=cdna.id)
    first_binding, = contact.bindings()
    second = PrimerExtension(first_binding.product('Forw-primed copy'),
                             Construct([Segment('Solexa PCR Rev', SOLEXA_PCR_REV)], name='Solexa PCR Rev'),
                             21, 'Solexa PCR Rev completes the P7-side end.')
    amplified = g.product('library', 'Amplified chimeric cDNA', K.MOLECULAR,
                          state=Scene.duplex(list(library()), label='Amplified CLASH cDNA'))
    g.react('amplify_library', 'Amplify the cDNA and add the flow-cell ends', S.PCR,
            ((cdna, R.TEMPLATE), (pcr_fwd, R.STRUCTURAL), (pcr_rev, R.STRUCTURAL), (pcr_enzyme, R.CATALYST),
             (pcr_nt, R.NUCLEOTIDES), (pcr_conditions, R.CONDITION)), (amplified,), geometry=contact,
            source=SI)
    g.annotate(DetailView('amplify_library', 'Solexa PCR Rev on the Forw-primed copy', second.statement,
                          state=second.rows()))
    gel_select = g.input('pcr_gel', '3% MetaPhor agarose; products above 60 bp (CRAC)', K.SELECTION,
                         source=CRAC_SI)
    final = g.product('gel_library', 'Gel-purified Solexa library', K.LIBRARY,
                      state=Scene.duplex(list(library()), label='CLASH Solexa library'))
    gel_waste = g.product('pcr_gel_waste', 'Primer dimers and other gel fractions', K.WASTE)
    g.react('gel_purify', 'Gel-purify the amplified library', S.SELECTION,
            ((amplified, R.TEMPLATE), (gel_select, R.SELECTION)), (final, gel_waste), source=CRAC_SI)
    g.discard(gel_waste, 'Outside the excised gel band.')
    instrument = g.input('solexa', 'Illumina–Solexa, single-end 50-nt reads', K.CONDITION, source=SI)
    acquired = g.product('sequenced_library', 'CLASH library at Solexa sequencing', K.LIBRARY,
                         state=final.state)
    g.react('submit_library', 'Sequence the library on the Solexa platform', S.GENERIC,
            ((final, R.TEMPLATE), (instrument, R.CONDITION)), (acquired,), changes_molecule=False, source=SI)
    read1 = sp.custom('Read 1', 'Small RNA sequencing primer', SMALL_RNA_SEQ_PRIMER,
                      'Illumina Small RNA Sequencing Primer, inferred: the SI names only the '
                      'Illumina–Solexa platform')
    g.sequence(acquired, SequencingPlan(
        library=library(), primers=(read1,), acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'include'},
        limitation='The CLASH SI reports single-end 50-nt Illumina–Solexa reads. The read primer is the '
                   'Illumina Small RNA Sequencing Primer, inferred. Read 1 starts at the 5′ arm of the '
                   'chimera; reads can end in the 3′ linker.'))
    g.annotate(SourceDiscrepancy(
        'crosslink', 'UV dose reported for the same Nop1/Nop56/Nop58 CRAC experiments',
        (SourceClaim('CLASH SI, Cross-Linking, Library Preparation, and Sequencing', '1.6 mJ/cm²'),
         SourceClaim('CRAC SI (Granneman et al. 2009), Extract Preparation and Affinity Purifications',
                     '1.6 J/cm²')),
        'The model does not compute with the dose and shows both values on the crosslinking condition.',
        'CLASH reanalysed the Nop1, Nop56 and Nop58 CRAC data and cites the CRAC SI for the procedure.',
        'Which unit is correct is not stated by either source.', slot=AnnotationSlot.INTRO))
    g.annotate(SourceDiscrepancy(
        'pcr_fwd', 'Solexa PCR Forw differs from the Illumina P5 sequence',
        (SourceClaim('CLASH SI and CRAC Table S5, Solexa PCR Forw', 'AATGATACTGCGACCACCGA… (T at position 9)'),
         SourceClaim('Illumina Adapter Sequences, P5 / Small RNA PCR Primer 1',
                     'AATGATACGGCGACCACCGA… (G at position 9)')),
        'The model uses the printed sequence.',
        'Both supplements print the same 44-mer. The rest of it matches the Illumina small RNA PCR primer.',
        'It is not known whether the ordered primer carried T or whether the sequence contains a typing '
        'error. The read primer site is unaffected.', slot=AnnotationSlot.INTRO))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), SI)
    g.add_source_item(SourceItem(
        'unreviewed_chemistry',
        'CLASH SI Materials/Methods and CRAC deep-sequencing supplement, including ligase, RNA ends and linker variants',
        'Read 2026-12-22: CLASH SI (pnas.201017386si.pdf) and the cited CRAC SI with Table S5 '
        '(0901997106si.pdf), both user-supplied published originals.'))
    g.cover_source_item(SourceCoverage('unreviewed_chemistry', 'modelled', 'ligate5'))
    return g

PAGE_FILE = 'clash.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    readout = SequencingReadout(
        'sequenced_library', caption='CLASH Solexa library with one chimera and the Read 1 primer (read primer inferred)',
        note='A 50-base read covers both arms of a short chimera. Reads with two BLAST hits that are adjacent '
             'or within 4 nt of each other are called chimeras; extra sequence at the read end is usually '
             'the 3′ linker.')
    return '\n'.join((
        head('CLASH'), f'<div class="wrap"{complete}><h1>CLASH</h1>',
        '<p><a href="01_clash.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('CLASH looks for chimeric reads in yeast CRAC libraries. Base-paired RNA fragments on a '
             'crosslinked snoRNP protein can be joined to each other during the on-bead linker ligations. '
             'The linkers and primers are printed in the CLASH SI and match the cited CRAC Table S5. The '
             'RDN18–snR55 chimera of Figure 2A is shown as the example. INFERRED: the arm-to-arm join is '
             'placed in the ATP-containing 5′ linker ligation, and the Read 1 primer is the Illumina small '
             'RNA primer.'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>From paired RNA arms to the Solexa library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'sequenced_library', stop_steps={'capture_nickel'},
            omit_unchanged={'elute', 'submit_library'})),
        '<details><summary>Yeast crosslinking and affinity purification</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'nickel_complex')),
        '</details>',
        '<details><summary>Reported RDN18–snR55 paired intervals</summary>',
        panel(paired_arm_reference().rows(), caption='Reported RDN18–snR55 paired intervals (Figure 2A)'),
        '</details>',
        '<details><summary>Second PCR primer contact</summary>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        readout.render(g),
        '</div>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    p = SelectedJoin('ACGU', 'UGCA', 'phosphate', 'OH').ligate()
    c('selected direct ligation retains both complete RNA arms', p.product, 'ACGUUGCA')
    try:
        SelectedJoin('ACGU', 'UGCA', 'unassigned', 'unassigned').ligate(); bad = False
    except ValueError:
        bad = True
    c('unknown ends cannot silently ligate in constructor', bad, True)
    g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    hybrid = g.materials['hybrid'].state.strands['hybrid RNA'].segs
    known = [s.top.replace('U', 'T') for s in hybrid if not s.placeholder and 'linker' not in s.name]
    lib = [s.top for s in library().segments if not s.placeholder][2:-1]
    c('Both printed RNA intervals reach the library in chimera order', lib, known)
    plan = g.sequencing['sequenced_library']
    c('Read 1 primer lands on the library', sp.locate(plan.library, plan.primers[0]) is not None, True)
    si = Source(sources_root() / 'clash__10.1073+pnas.1017386108' / 'user_pnas.201017386si.pdf.txt',
                'published CLASH SI; MANIFEST moredocs6')
    if have(c, si, label='published CLASH SI'):
        text = ' '.join(si.path.read_text().split())
        for name, seq in (('Solexa 5′', '/InvddT/' + SOLEXA5_PRINTED), ('Solexa 3′', 'rApp' + SOLEXA3 + '/ddC/'),
                          ('Solexa RT', SOLEXA_RT), ('Solexa PCR Forw', SOLEXA_PCR_FORW),
                          ('Solexa PCR Rev', SOLEXA_PCR_REV)):
            c(f'CLASH SI transcription: {name}', seq in text, True)
        c('CLASH SI reports single-end 50-nt reads', 'single-end 50-nt reads' in text, True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
