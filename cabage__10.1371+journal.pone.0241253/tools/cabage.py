"""Published native-DNA CaBagE branch; no quantitative nuclease prediction."""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, Scene, Segment, complement_segments, protocol_graph_panels, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
import nanopore_library as ont
from endprep import repair_and_dA_tail, dA_tailed_scene
from protocol_graph import InputRole as R, MaterialKind as K, StepKind as S, ProtocolGraph, SequencingPlan, Terminal, Disposition
from page import head, info

PAGE_FILE = 'cabage.html'
SOURCE = 'https://doi.org/10.1371/journal.pone.0241253; published Methods and Results overview'
AUTHOR_PROTOCOL = ('https://github.com/adw222/CaBagE-manuscript/blob/'
                   'daea5339e6c0291461c683c8ca9ca616865a5022/CaBagE-Protocol.md')
REPAIR_PROTOCOL = ('https://web.archive.org/web/20200927015409id_/https://international.neb.com/'
                   'protocols/2015/01/16/protocol-for-use-with-nebnext-ffpe-dna-repair-mix-m6630-'
                   'and-other-user-supplied-library-construction-reagents')
GUIDES = {
    'c9orf72_for': 'TAACGTAGAATAGAACCCGA',
    'c9orf72_rev': 'GTTCCCTGGGTGTGAGTCAA',
}
# S1 Table prints the C9 spacers; the forward guide matches the + strand and the reverse guide
# the - strand, facing each other in the PAM-in geometry of the source. SpCas9 cleaves 3 bp from
# an NGG PAM, so each retained end carries the last three spacer bases and the PAM. The PAM N is
# a genomic base the source does not print, and a blunt cut is assumed; both are inferred.
_CUT_NOTE = ('Representative end: last three spacer bases at the Cas9 cut, assuming a blunt cut '
             '3 bp from an NGG PAM.')
TARGET = Construct([
    Segment('left cut-side spacer bases', GUIDES['c9orf72_for'][17:], inferred=True, note=_CUT_NOTE),
    Segment('left PAM N', 'N', placeholder=True),
    Segment('left PAM GG', 'GG', inferred=True),
    Segment('native region between flanking Cas9 cuts', 'X'*45, placeholder=True, inferred=True, note='Display width only; not a forty-five-base target or a genomic coordinate claim.'),
    Segment('right PAM CC', 'CC', inferred=True),
    Segment('right PAM N', 'N', placeholder=True),
    Segment('right cut-side spacer bases', revcomp(GUIDES['c9orf72_rev'][17:]), inferred=True, note=_CUT_NOTE),
], name='CaBagE target (length and internal sequence are locus dependent)')

@dataclass(frozen=True)
class ProtectedTarget:
    """Local source-declared end occupancy, not an exonuclease simulator.

    No base-exact cut coordinate or protected footprint is implied by this class.
    """
    duplex: Construct
    bound_ends: tuple[str, str] = ('left', 'right')
    protein: str = 'guide-directed Cas9'
    pam_orientation: str = 'PAM-in'
    basis: str = 'Published Results, Fig. 1 and Methods Guide RNA design'

    def __post_init__(self):
        if self.bound_ends != ('left', 'right') or self.pam_orientation != 'PAM-in':
            raise ValueError('This local CaBagE declaration requires both ends occupied in PAM-in geometry')

    def scene(self):
        sc = Scene.duplex(list(self.duplex), label='native target')
        sc.note('top', 'Cas9 remains bound at both flanking cut sites; qualitative survival is source-declared')
        return sc

PROTECTED = ProtectedTarget(TARGET)
DA_TARGET = repair_and_dA_tail(TARGET)


# INFERRED SQK-LSK109 AMX DNA strands (ref/concepts/ont_adapter_disclosure.md, class b).
# ONT's Dorado SQK-LSK109 templates are the front motif AATGTACTTCGTTCAGTTACGTATTGCT at read
# starts and the rear motif AGCAATACGTAACTGAACGAAGT at read ends (vendor recognition
# templates, not oligo orders).  The last front base is the adapter dT and the first rear base
# the insert dA.  The top strand is therefore AATGT + the 22-nt duplex arm + dT; the partner
# strand is the 22-nt arm complement.  A bounded sample of the study's own run SRR13294979
# (first 10,000 reads) shows the arm followed by TTGCT and genomic DNA at 95 read starts; most
# archived reads appear adapter-trimmed.  The motor, leader, spacers and the partner strand's
# 3' continuation stay unpublished (class e).
ADAPTER_FIVE_PRIME = ont.MOTOR_NOT_PUBLISHED
DORADO_LSK109_EXAMPLE = 'https://software-docs.nanoporetech.com/dorado/2.1.0/barcoding/custom_primers/'
AMX = ont.ligation_adapter('SQK-LSK109')
AMX_ARM = ont.ADAPTER_ARM
DORADO_FRONT = ont.LSK109_FRONT
DORADO_REAR = ont.LSK109_REAR
READ_SAMPLE = ('SRR13294979 (c9orf72_rep1, MinION), first 10,000 reads of the ENA FASTQ: 95 reads carry '
               'TTCGTTCAGTTACGTA within 200 bases of the start, followed by TTGCT and genomic DNA; '
               'none carries its reverse complement near the end.')


def amx_adapter_scene():
    sc = Scene()
    sc.strand('adapter top', ont.adapter_top_segments(AMX, prefix='AMX'),
              label='INFERRED AMX top strand with 3′ dT (motor-bearing strand)', mod5=ADAPTER_FIVE_PRIME)
    sc.anneal('adapter bottom', ont.adapter_bottom_segments(AMX, prefix='AMX'),
              to='adapter top', pair=ont.adapter_pair_names('AMX'),
              label='INFERRED 22-nt partner strand (3′ continuation not published)')
    sc.ligation_end('adapter top', 'AMX 3′ dT', kind='cohesive', polarity='3-prime', owner='adapter')
    return sc


def library_scene(tailed=None):
    """Draw each strand from the adapter AATG start through the dT seam to the dA end.

    The motor and leader 5' of AATG are not published, so they stay in the 5' label. The
    partner strand's 3' continuation is not published either, so the AATGT lead is drawn
    without a paired partner.
    """
    if tailed is None:
        tailed = dA_tailed_scene(DA_TARGET)
    left = ont.adapter_top_segments(AMX, prefix='left AMX', dT=False)
    seam = Segment('adapter dT seam', 'T', inferred=True)
    right = ont.adapter_bottom_segments(AMX, prefix='right AMX')
    top = [*left, seam, *tailed.strands['top'].segs, *right]
    right_lead = ont.adapter_top_segments(AMX, prefix='right AMX', dT=False)[0]
    bottom = [right_lead, *complement_segments(top)[:-1]]
    sc = Scene()
    sc.strand('library', top, label='INFERRED — representative native adapted fragment',
              mod5=ADAPTER_FIVE_PRIME)
    sc.anneal('insert complement', bottom, to='library',
              pair=(left[1].name + "'", left[1].name), label='Paired native insert interval',
              mod5=ADAPTER_FIVE_PRIME)
    sc.note('library', 'Figure 1E shows motor-associated adapters. INFERRED AMX strands from ONT\'s '
            'Dorado LSK109 templates; genomic interval length is locus dependent.')
    return sc


def protocol_graph():
    g = ProtocolGraph('CaBagE — native-DNA branch', authority=SOURCE, representation='published_instance')
    dna = g.input('genomic_dna', 'Native genomic DNA', K.BIOLOGICAL, primary=True)
    repair = g.input('repair_mix', 'NEB FFPE Repair Mix M6630S; manufacturer protocol for user-supplied library reagents', K.CATALYST)
    repaired = g.product('repaired_dna', 'Nick-repaired genomic DNA; kit substrate effects not resolved', K.MOLECULAR)
    g.react('repair', 'Repair nicks before exonuclease challenge', S.END_REPAIR,
            ((dna,R.TEMPLATE),(repair,R.CATALYST)), (repaired,))
    repair_beads = g.input('repair_beads', 'AMPure XP for recovery after FFPE repair', K.SELECTION,
                           source=REPAIR_PROTOCOL)
    repaired_eluate = g.product('repaired_eluate', 'Repaired genomic DNA recovered from the beads',
                                K.MOLECULAR)
    repair_waste = g.product('repair_waste', 'Beads and washes separated from repaired DNA', K.WASTE)
    g.react('recover_repaired_dna', 'Recover the repaired DNA before target protection', S.CLEANUP,
            ((repaired, R.TEMPLATE), (repair_beads, R.SELECTION)), (repaired_eluate, repair_waste),
            changes_molecule=False, source=REPAIR_PROTOCOL)
    g.discard(repair_waste, 'The eluate is separated from the beads and washes.')
    spacer_components = Scene()
    for name, sequence in GUIDES.items():
        spacer_components.strand(name, [Segment(name, sequence)],
                                 label='Printed spacer component; rest of guide unassembled')
    guides = g.input('guides', 'C9 reference guide pair; source spacer sequences known, full crRNA/tracrRNA constructs unassembled', K.OLIGO, state=spacer_components, chemical_state={'source_spacers':GUIDES,'whole_guide_polymers':'unassembled; no scaffold/end-modification import'})
    cas = g.input('cas9', 'Cas9 protein supply for RNP preassembly', K.MOLECULAR)
    rnp = g.product('rnp', 'Source Cas9/guide RNP collection; target pairing/occupancy quantitative details unassembled', K.CATALYST,
                    state=spacer_components)
    preassembly = g.input('rnp_conditions', '25°C10min in1xCutSmart; source23.5uL preassembly', K.CONDITION)
    g.react('assemble_rnp', 'Preassemble the source guide/Cas9 RNPs', S.BINDING,
            ((cas,R.TEMPLATE),(guides,R.STRUCTURAL),(preassembly,R.CONDITION)), (rnp,))
    target = g.product('protected_target', 'Cut target occupied by Cas9 at both flanks', K.MOLECULAR,
                       state=PROTECTED.scene(), chemical_state=PROTECTED)
    background = g.product('background', 'Other DNA fragments remain in the reaction', K.MOLECULAR)
    g.react('cas9_cut', 'INFERRED target geometry — Cas9 cleavage at 37°C for 15 min; retain bound complexes', S.DIGESTION,
            ((repaired_eluate,R.TEMPLATE),(rnp,R.CATALYST)), (target,background))
    exo = g.input('exonucleases', 'Exo I 40 U + Exo III 200 U + lambda 20 U', K.CATALYST)
    surviving = g.product('surviving_target', 'Qualitatively protected target after exonuclease challenge', K.MOLECULAR,
                          state=PROTECTED.scene(), chemical_state=PROTECTED)
    debris = g.product('digestion_products', 'Digested background and residual off-target material, still in tube', K.MOLECULAR)
    g.react('background_digestion', 'INFERRED target geometry — Incubate exonuclease mixture at 37°C for 2 h', S.DIGESTION,
            ((target,R.TEMPLATE),(background,R.TEMPLATE),(exo,R.CATALYST)), (surviving,debris))
    heat = g.input('heat', '80°C for 20 min: exonuclease inactivation and Cas9 dissociation', K.CONDITION)
    released = g.product('released_target', 'Exposed target duplex after heat release', K.MOLECULAR, state=TARGET)
    protein_remnant = g.product('protein_remnant', 'Released/inactivated protein material remains in tube; composition and carryover unassigned', K.MOLECULAR)
    g.react('heat_release', 'INFERRED target geometry — Heat-release Cas9 and inactivate exonucleases', S.DEPROTEINIZATION,
            ((surviving,R.TEMPLATE),(heat,R.CONDITION)), (released,protein_remnant))
    taq = g.input('taq_datp', 'Taq DNA polymerase M0267S,1uL', K.CATALYST)
    datp = g.input('datp', 'Source1uL10mm dATP; printed concentration wording retained', K.MOLECULAR)
    tailed = g.product('a_tailed', 'dA-tailed target duplex', K.MOLECULAR, state=dA_tailed_scene(DA_TARGET))
    g.react('a_tail', 'INFERRED target geometry — A-tail at 72°C for 5 min', S.TAILING,
            ((released,R.TEMPLATE),(taq,R.CATALYST),(datp,R.STRUCTURAL)), (tailed,))
    adapter_stock = g.input(
        'lsk109', 'SQK-LSK109 Adapter Mix (AMX); inferred arm with 3′ dT',
        K.ADAPTER, state=amx_adapter_scene(), inferred=True,
    )
    ligase = g.input('ligase', 'Quick T4 ligase E6057', K.CATALYST)
    ligation_buffer = g.input('ligation_buffer', 'LSK109 Ligation Buffer and water', K.CONDITION)
    adapted_view = library_scene(tailed.state)
    ligated = g.product('ligated', 'LSK109-adapted target plus remaining reaction material', K.MOLECULAR, state=adapted_view, inferred=True)
    geometry = AdapterLigationGeometry.known(
        'cohesive', adapter_stock.state, tailed.state,
        statement='The study ligates SQK-LSK109 AMX to its dA-tailed target. INFERRED — the 3′ dT pairs '
                  'with the dA tail; the AATGT start, 22-nt arm and partner strand come from ONT\'s Dorado '
                  'SQK-LSK109 front and rear templates; read starts in SRR13294979 show the same arm. ONT '
                  'does not publish the motor protein, the leader 5′ of AATG or the partner strand\'s 3′ '
                  'continuation.')
    g.react('ligation', 'Ligate adapters for 10 min at room temperature', S.LIGATION,
            ((tailed, R.TEMPLATE), (debris, R.TEMPLATE), (protein_remnant, R.TEMPLATE),
             (adapter_stock, R.STRUCTURAL),
             (ligase, R.CATALYST), (ligation_buffer, R.CONDITION)),
            (ligated,), geometry=geometry)
    workup_source = "Wallace et al. 2021 Methods, PMC8031414 line 222, adapter ligation and cleanup"
    beads = g.input('beads', '0.3× AMPure XP for post-ligation bead recovery',
                    K.SELECTION, source=workup_source)
    diluent = g.input('ligation_diluent', 'IDTE added to the ligation mixture in the author protocol',
                      K.CONDITION, source=AUTHOR_PROTOCOL)
    diluted = g.product('diluted_ligation', 'Diluted ligation mixture containing the native library',
                        K.MOLECULAR, state=ligated.state, inferred=True)
    g.react('dilute_ligation', 'Dilute the ligation mixture before bead recovery', S.GENERIC,
            ((ligated, R.TEMPLATE), (diluent, R.CONDITION)), (diluted,),
            changes_molecule=False, source=AUTHOR_PROTOCOL)
    bead_fraction = g.product('bound_library', 'Native ligation product retained on AMPure XP beads',
                              K.MOLECULAR, state=ligated.state, inferred=True)
    waste = g.product('cleanup_waste', 'Separated bead-binding supernatant', K.WASTE)
    g.react('cleanup', 'Bind and recover adapter-bearing DNA with AMPure XP', S.CLEANUP,
            ((diluted, R.TEMPLATE), (beads, R.SELECTION)), (bead_fraction, waste),
            source=workup_source, changes_molecule=False)
    g.discard(waste, 'The binding supernatant is separated here; its composition is unassigned.')
    sfb = g.input('short_fragment_buffer', 'Two 200 µL Short Fragment Buffer washes',
                  K.CONDITION, source=workup_source)
    washed = g.product('washed_library', 'Washed bead-bound native library',
                       K.MOLECULAR, state=bead_fraction.state, inferred=True)
    washes = g.product('separated_sfb_washes', 'Separated Short Fragment Buffer washes', K.WASTE)
    g.react('wash_library', 'Wash the retained beads twice with Short Fragment Buffer', S.CLEANUP,
            ((bead_fraction, R.TEMPLATE), (sfb, R.CONDITION)), (washed, washes),
            source=workup_source, changes_molecule=False)
    g.discard(washes, 'Removed during the two reported washes.')
    eb = g.input('library_elution_buffer', '16.6 µL Elution Buffer',
                 K.CONDITION, source=workup_source)
    library = g.product('library', 'Native CaBagE eluate; possible residual off-targets',
                        K.LIBRARY, state=washed.state, inferred=True)
    spent = g.product('spent_library_beads', 'Beads outside the recovered eluate', K.WASTE)
    g.react('elute_library', 'Recover the native library in Elution Buffer', S.CLEANUP,
            ((washed, R.TEMPLATE), (eb, R.CONDITION)), (library, spent),
            source=workup_source, changes_molecule=False)
    g.discard(spent, 'Separated from the retained eluate.')
    g.declare_reviewed_scope((sfb.id, 'wash_library', eb.id, 'elute_library'), workup_source)
    g.declare_reviewed_scope((repair_beads.id, 'recover_repaired_dna', repaired_eluate.id), REPAIR_PROTOCOL)
    g.declare_reviewed_scope((diluent.id, 'dilute_ligation', diluted.id), AUTHOR_PROTOCOL)
    retained = g.product('retained_library', 'Source15.8uL library retained for loading', K.LIBRARY, state=library.state, inferred=True)
    remainder = g.product('eluate_remainder', 'Untransferred0.8uL eluate; subtraction-derived amount',
                          K.LIBRARY,state=library.state)
    g.react('select_library', 'Retain15.8uL of16.6uL eluate', S.SPLIT, ((library,R.TEMPLATE),),(retained,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Source16.6uL elution/15.8uL retained; remainder fate not specified by selected scope.'))
    load_supply = g.input('load_supply', 'Actual source loading mixture:26uLSequencingBuffer,9.5uLLoadingBeads,0.5uLSequencingTether; packaging/whole molecular composition unassembled', K.MOLECULAR)
    priming = g.input('flowcell_priming', 'SourceR9.4.1 QC>800pores;800uLFlushBuffer then70uLeachSequencingBuffer/water/FlushBuffer priming; no upstream nCATS import', K.CONDITION)
    mixed = g.product('prepared_library', 'Retained native library mixed with loading supplies',
                      K.LIBRARY, state=retained.state, inferred=True)
    g.react('prepare_loading', 'Mix the retained native library with the loading supplies', S.GENERIC,
            ((retained, R.TEMPLATE), (load_supply, R.STRUCTURAL)), (mixed,), changes_molecule=False)
    loaded = g.product('loaded_library', 'Native library loaded on the primed R9.4.1 flow cell',
                       K.LIBRARY, state=mixed.state, inferred=True)
    g.react('load_flowcell', 'Load the library on the primed flow cell for the MinION run', S.GENERIC,
            ((mixed, R.TEMPLATE), (priming, R.CONDITION)), (loaded,), changes_molecule=False)
    g.sequence(loaded, SequencingPlan(acquired_roles=('Sequencing output',),
        read_uses={'Sequencing output':'include'},
        limitation='R9.4.1 MinION, 48 h; primer-free native-DNA reads. The AMX strands are inferred from ONT Dorado LSK109 templates; ONT does not publish the motor protein, and per-molecule read lengths vary.'))
    g.declare_reviewed_scope((
        'rnp_conditions','assemble_rnp','protein_remnant','datp','select_library','eluate_remainder',
        'load_supply','flowcell_priming','prepare_loading','prepared_library','load_flowcell',
        'loaded_library','genomic_dna','repair_mix','repaired_dna','repair','guides','cas9',
        'protected_target','background','cas9_cut','exonucleases','surviving_target',
        'digestion_products','background_digestion','heat','released_target','heat_release',
        'taq_datp','a_tailed','a_tail','lsk109','ligase','ligation_buffer','ligated','ligation','beads',
        'library','cleanup_waste','cleanup'), SOURCE)
    return g.require_publishable()

def render_page():
    from protocol_views import assemble_page, OligoSection, OligoEntry, SequencingReadout, SourceRead

    graph = protocol_graph()
    readout = SequencingReadout(
        "loaded_library",
        caption="INFERRED — representative C9orf72 target ends with AMX strands (AATGT start, arm and 3′ dT) inferred from ONT's Dorado LSK109 templates; ONT does not publish the motor protein or the leader 5′ of AATG",
        reads=(SourceRead("Sequencing output", "Variable length",
                          "Native target DNA and residual background fragments", "include"),),
        after_html=("<p>The healthy-donor C9orf72 MinION runs SRR13294979 and SRR13294978 "
                    "contain single reads. The published alignment shows reads from both genomic "
                    "strands. In the first 10,000 reads of SRR13294979, 95 reads start with the "
                    "AMX arm and dT followed by genomic DNA; most archived reads appear adapter-trimmed.</p>"),
    )
    return assemble_page(graph, (
        head("CaBagE — Cas9-protected native DNA"),
        '<div class="wrap" data-protocol-complete="true"><h1>CaBagE</h1>',
        '<p class="research-notes"><a href="01_cabage.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('<a href="https://doi.org/10.1371/journal.pone.0241253">Published CaBagE article</a>'),
        '<h2>From the released target to the loaded MinION library</h2>',
        info("INFERRED — the displayed target width is illustrative. The source supports qualitative "
             "target protection. The three bases at each end come from the printed C9 spacers, "
             "assuming a blunt SpCas9 cut 3 bp from an NGG PAM. The AMX strands, including the "
             "AATGT start, are inferred from ONT's Dorado LSK109 templates. The PAM N, the interior bases and the motor protein stay open."),
        protocol_graph_panels(graph, first_view=(("loaded_library", "released_target"),)),
        '<h2>Source guide components supplying target protection</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, "rnp"),
                       caption="Source guide spacer components of the production reagent"),
        readout.render(graph),
        '<details><summary>Guide annotations and source context</summary>',
        OligoSection(
            "C9 reference spacers as printed in S1 Table",
            tuple(OligoEntry(name, (Segment(name, sequence),)) for name, sequence in GUIDES.items()),
            note_html="The source identifies the spacer components. The whole guide constructs "
                      "and genomic pairing remain unresolved.",
        ),
        '<p>S1 Table reports C9 forward at GRCh38 chr9:27572027 (+) and reverse at '
        'chr9:27576071 (−). The table gives target positions. Exact cleavage coordinates '
        'remain unassigned.</p>',
        '</details>',
        '</div>',
    ))

def selftest():
    from checks import Check
    c = Check()
    g = protocol_graph()
    c('Protected target does not disappear during digestion', g.materials['surviving_target'].chemical_state, PROTECTED)
    c('Digestion products remain with the ligation reaction', g._consumers['digestion_products'], ['ligation'])
    c('No dephosphorylation imported from nCATS', any(s.kind is S.DEPHOSPHORYLATION for s in g.steps.values()), False)
    c('AMX adapter end is an inferred cohesive 3′ dT', g.steps['ligation'].geometry.availability, 'known')
    c('Graph publication contract for represented branch', g.publication_problems(), [])
    from storage import sources_root
    source = sources_root() / Path(__file__).resolve().parents[1].name / 'journal.pone.0241253_supp_pone.0241253.s004.xlsx.txt'
    if source.exists():
        text = source.read_text()
        for name, seq in GUIDES.items():
            c('S1 Table transcription: '+name, name+'\t'+seq in text)
    else:
        c.skip('S1 Table source transcription', 'External published workbook text unavailable')
    c('Retained ends carry the last three bases of each printed spacer, in PAM-in orientation',
      (TARGET.segments[0].top, TARGET.segments[-1].top), ('CGA', 'TTG'))
    c('dATP is a molecular contribution distinct from Taq',any(p.material=='datp' and p.role is R.STRUCTURAL for p in g.steps['a_tail'].inputs),True)
    c('The recovered repair eluate receives the preassembled RNP',
      [p.material for p in g.steps['cas9_cut'].inputs], ['repaired_eluate', 'rnp'])
    c('Released protein remains with the ligation reaction', g._consumers['protein_remnant'], ['ligation'])
    c('Complete ligation reaction reaches cleanup via dilution',
      (g._consumers['ligated'], g._consumers['diluted_ligation']), (['dilute_ligation'], ['cleanup']))
    c('Dilution carries the same adapter-bearing molecule',
      g.materials['diluted_ligation'].state is g.materials['ligated'].state, True)
    c('untransferred eluate survives loading',g.terminals['eluate_remainder'].disposition,Disposition.UNRESOLVED)
    c('sequencing uses the selected loading preparation',tuple(g.sequencing),('loaded_library',))
    c('MinION loading follows preparation of the retained eluate',
      tuple(port.material for port in g.steps['load_flowcell'].inputs),
      ('prepared_library', 'flowcell_priming'))
    c.report()
