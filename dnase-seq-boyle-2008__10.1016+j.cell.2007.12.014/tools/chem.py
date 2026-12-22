"""Source-owned bounded model; no inherited historical library recipe."""
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, panel, oligo, revcomp
from protocol_graph import AnnotationSlot, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, SequencingPlan, SourceItem, SourceCoverage, Terminal, Disposition
from protocol_model import role, molecule
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('species_' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, x, state, *, library=False):
    condition = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident + '_dna', 'recovered DNA', K.LIBRARY if library else K.MOLECULAR,
                    state=state, chemical_state=x.chemical_state)
    waste = g.product(ident + '_waste', 'physically removed fractions', K.WASTE)
    g.react(ident, source, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source-described physical separation; no complete-purity assumption.')
    return out

def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, assemble_page
    import html
    g = protocol_graph()
    terminal = next(iter(g.sequencing))
    plan = g.sequencing[terminal]
    start = g.materials['solexa_trimmed']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, label, caption in (
        ('tagged', 'Attach biotinylated linker I at the trimmed DNase end',
         'Trimming produces a blunt ligation face in the Figure S11 reference.'),
        ('retained', 'Cut with MmeI and enrich the linker-bearing fragment',
         'The nominal cut leaves 18 paired genomic bases and a two-base 3′ overhang. '
         'MmeI can shift its cut by one base, so the insert length is schematic.'),
        ('adapted', 'Add linker II at the nominal two-base overhang',
         'A complementary member of the degenerate linker II end can contact the genomic overhang. '
         'The native terminal states and sealed junctions remain open.'),
        ('first_pcr_duplex', 'Copy from the printed linker primers',
         'The two reference copies retain the DNase-adjacent tag and the sequencing-primer site.'),
    ):
        material = g.materials[endpoint]
        workflow.react(label, material.state.rows(), name=material.label, note=caption)
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    return assemble_page(g, (
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + html.escape(TITLE) + '</h1>',
        '<p>The selected human CD4+ Solexa library records where DNase cleaved accessible chromatin. '
        + SOURCE + ' <a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<h2>From the DNase end to the sequenced tag</h2>',
        info('The linker seals and PCR products are inferred from the printed oligos and the '
             'representative trimmed and MmeI-cut ends. The initiating strand in the original '
             'PCR remains open.'), workflow_panel(workflow),
        '<details><summary>Full DNase tag preparation and original oligos</summary>',
        workflow_panel(workflow_from_protocol_graph(g, terminal)),
        '<h2>Source oligos</h2>', *oligos(),
        *(item for title, content in TOPOLOGY_PANELS for item in
          ('<h2>' + html.escape(title) + '</h2>', content)),
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            terminal, caption=FINAL_CAPTION,
            note='The printed sequencing primer reads into the genomic tag adjacent to the DNase cut. '
                 'The alignment uses 20 genomic bases per tag. The original acquisition cycles remain open.'),
        '<p class="research-notes"><a href="' + NOTES + '">Research notes</a></p>', '</main>',
    ))

PAGE_FILE = 'dnase-seq-boyle-2008.html'
TITLE = 'DNase-seq — Boyle 2008 Solexa MmeI tag branch'
NOTES = '01_dnase-seq-boyle-2008.html'
SOURCE = '<a href="https://doi.org/10.1016/j.cell.2007.12.014">Boyle et al. (2008)</a>; <a href="https://boylelab.org/pubs/Cell_2008_Boyle.pdf#page=10">published Cell version, p. 320</a>, Experimental Procedures.'
SUMMARY = 'Biotinylated linker I marks DNase ends; MmeI digestion, streptavidin enrichment, linker II ligation, linker PCR and PAGE yield the source Solexa library, read with the printed linker-I primer.'
CAVEAT = 'Source-limited preview: the final article and associated manuscript agree on the printed Solexa library oligos. Supplemental Figure S11 establishes the 3′ overhang and its trimming before linker addition. Exact MmeI tag-end geometry, intervening wash/release conditions and full strand assembly are unresolved. Computed linker pairing is a sequence relation, not proof of genomic-end ligation chemistry. The 454 and array branches are not merged. No degenerate NN window is labelled a UMI or sample index.'
LINKER_I_TOP = 'ACAGGTTCAGAGTTCTACAGTCCGAC'
LINKER_I_BOTTOM = 'GTCGGACTGTAGAACTCTGAAC'
LINKER_II_TOP = 'TCGTATGCCGTCTTCTGCTTG'
LINKER_II_BOTTOM = 'CAAGCAGAAGACGGCATACGANN'
PCR_REVERSE = 'CAAGCAGAAGACGGCATACGA'
PCR_FORWARD = 'AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'
SEQUENCING_PRIMER = 'CCACCGACAGGTTCAGAGTTCTACAGTCCGAC'
MMEI_TOP_OFFSET, MMEI_BOTTOM_OFFSET = 20, 18  # NEB R0637 nominal cleavage offsets
TAG_REGION = 'Nominal genomic tag'
OLIGOS = (('Linker I top', LINKER_I_TOP, '5′ Bio-'), ('Linker I bottom', LINKER_I_BOTTOM, '5′ P-'), ('Linker II top', LINKER_II_TOP, '5′ P-'), ('Linker II bottom', LINKER_II_BOTTOM, '5′-'), ('PCR reverse', PCR_REVERSE, '5′-'), ('PCR forward', PCR_FORWARD, '5′-'), ('Sequencing primer', SEQUENCING_PRIMER, '5′-'))
def oligos():
    return [oligo(name, [Segment(name, seq)], five=mod, three='-3′') for name, seq, mod in OLIGOS]

def linker_i():
    # Fully source-written strands; the matching core and its placement are computed.
    core = revcomp(LINKER_I_BOTTOM)
    if not LINKER_I_TOP.endswith(core):
        raise ValueError('source linker I strands do not have the expected terminal core')
    overhang = LINKER_I_TOP[:-len(core)]
    sc = Scene()
    sc.strand('top', [Segment('linker I exposed end', overhang), Segment('linker I core', core)], label='Linker I top', mod5='biotin')
    sc.anneal('bottom', [Segment('linker I core complement', LINKER_I_BOTTOM)], to='top', pair=('linker I core complement','linker I core'), label='Linker I bottom', mod5='phosphate')
    sc.ligation_end('top', 'linker I core', kind='blunt', polarity='3-prime', owner='adapter')
    sc.note('top', 'The end opposite the biotin-bearing extension is blunt.')
    return sc

def linker_ii():
    core = revcomp(LINKER_II_TOP)
    if not LINKER_II_BOTTOM.startswith(core):
        raise ValueError('source linker II strands do not have the expected paired core')
    sc = Scene()
    sc.strand('top', [Segment('linker II core', LINKER_II_TOP)], label='Linker II top', mod5='phosphate')
    sc.anneal('bottom', [Segment('linker II core complement', core), Segment('degenerate ligation end', LINKER_II_BOTTOM[len(core):])], to='top', pair=('linker II core complement','linker II core'), label='Linker II bottom')
    sc.ligation_end('bottom', 'degenerate ligation end', kind='cohesive',
                    polarity='3-prime', owner='adapter')
    sc.note('bottom', 'NN is source degeneracy across the linker pool.')
    return sc
def mmei_precursor_reference(trimmed, linker):
    """Place the consumed blunt linker face beside the trimmed genomic duplex."""
    linker_top = linker.strands['top'].segs
    linker_bottom = linker.strands['bottom'].segs
    core = linker_top[-1]
    opposite_core, = linker_bottom
    genomic, = trimmed.strands['top'].segs
    opposite_genomic, = trimmed.strands['bottom'].segs
    site = Segment('MmeI recognition site', core.top[-6:], inferred=True)
    genomic = replace(genomic, name='Trimmed genomic duplex')
    opposite_genomic = replace(opposite_genomic, name='Opposite trimmed genomic strand')
    upstream_core = replace(core, top=core.top[:-6], inferred=True)
    scene = Scene()
    scene.strand('linker-directed strand', [*linker_top[:-1], upstream_core, site, genomic],
                 mod5='biotin', label='INFERRED — linker I beside the trimmed duplex')
    scene.anneal('opposite strand', [opposite_genomic, opposite_core],
                 to='linker-directed strand', pair=(opposite_genomic.name, genomic.name))
    scene.junction('linker-directed strand', site.name, genomic.name,
                   'Conditional linker I–genomic junction at the blunt face')
    scene.note('linker-directed strand', 'The published trim and linker orders locate the '
                                        'junction beside the terminal MmeI site. The display '
                                        'assumes a continuous seal; the extent of native sealing '
                                        'and the genomic length remain open.')
    return scene


def mmei_cut_reference(precursor):
    """Local reference for the linker-anchored cut using vendor offsets."""
    *prefix, site, genomic = precursor.strands['linker-directed strand'].segs
    opposite_genomic, opposite_core = precursor.strands['opposite strand'].segs
    if site.top not in ('TCCAAC', 'TCCGAC'):
        raise ValueError('printed linker I must end at an MmeI recognition site')
    width = len(site.top)
    if opposite_core.top[:width] != revcomp(site.top):
        raise ValueError('The printed linker I bottom must pair at the MmeI site')
    if len(genomic) < MMEI_TOP_OFFSET or len(opposite_genomic) < MMEI_BOTTOM_OFFSET:
        raise ValueError('The reference must contain both nominal MmeI cut positions')
    paired_tag = replace(genomic, name='Unknown paired genomic tag',
                         top=genomic.top[:MMEI_BOTTOM_OFFSET])
    overhang = replace(genomic, name='Two-base genomic overhang',
                       top=genomic.top[MMEI_BOTTOM_OFFSET:MMEI_TOP_OFFSET])
    opposite_tag = replace(opposite_genomic, name='Unknown paired genomic tag complement',
                           top=opposite_genomic.top[-MMEI_BOTTOM_OFFSET:])
    opposite_site = replace(opposite_core, name='Opposite MmeI site', top=opposite_core.top[:width])
    bottom_prefix = replace(opposite_core, name='Remaining opposite linker I tract',
                            top=opposite_core.top[width:])
    scene = Scene()
    scene.strand('linker-directed strand', [*prefix, site, paired_tag, overhang], mod5='biotin',
                 label='INFERRED — local retained cut-end reference')
    scene.anneal('opposite strand', [opposite_tag, opposite_site, bottom_prefix],
                 to='linker-directed strand', pair=(opposite_site.name, site.name))
    scene.junction('linker-directed strand', site.name, paired_tag.name,
                   'Conditional linker I–genomic junction')
    scene.overhang('linker-directed strand', overhang.name, polarity='3-prime',
                   owner='substrate', text='3′ overhang')
    scene.note('linker-directed strand', 'Nominal 20/18 cut if the terminal site abuts the genomic insert. '
                                       'The enzyme reference also permits neighboring cut positions.')
    return scene


TOPOLOGY_PANELS = (
    ('Printed linker oligos — computed overlap only', panel(linker_i().rows())),
    ('Linker II — computed overlap only', panel(linker_ii().rows())),
)


def pcr_reference_copies(template=None):
    """Compute one possible copy route on a continuous, conditional precursor."""
    # The terminal degenerate linker II dinucleotide pairs with two tag bases.
    # It is included in the tag below, where the base identities are unknown.
    template = template or Construct([
        Segment('Linker II bottom core', LINKER_II_BOTTOM[:-2], inferred=True),
        Segment(TAG_REGION, 'X' * MMEI_TOP_OFFSET, placeholder=True),
        Segment('Linker I bottom', LINKER_I_BOTTOM, inferred=True),
    ], name='Conditional continuous linker II–tag–linker I strand')
    forward = PrimerExtension(
        template, Construct([Segment('Forward PCR primer', PCR_FORWARD)],
                            name='Printed forward PCR primer'),
        len(LINKER_I_BOTTOM) - 1,
        'Conditional copy from the linker I contact on the continuous strand.')
    first_copy = forward.product('Conditional forward PCR copy')
    reverse = PrimerExtension(
        first_copy, Construct([Segment('Reverse PCR primer', PCR_REVERSE)],
                              name='Printed reverse PCR primer'),
        len(PCR_REVERSE),
        'Conditional reverse contact on the copied linker II end.')
    if reverse.product().top() != revcomp(first_copy.top()):
        raise ValueError('conditional PCR copies must produce opposing library strands')
    return forward, reverse


def amplicon_reference(forward=None):
    if forward is None:
        forward, _ = pcr_reference_copies()
    # Make the inferred assignment visible across the conditional product.
    library = Construct([
        replace(part, name=TAG_REGION if part.placeholder else part.name, inferred=True)
        for part in forward.product()
    ], name='Conditional Solexa DNase amplicon')
    landing = sp.locate(library, SEQ_PRIMERS[0])
    if landing is None or landing.strand != 'bottom' or landing.reads_from != TAG_REGION:
        raise ValueError('the full printed sequencing primer must read into the reference genomic tag')
    return library


SEQ_PRIMERS = (sp.custom('Read 1', 'Boyle linker I sequencing primer', SEQUENCING_PRIMER,
                         'Boyle et al. (2008), p. 320 Experimental Procedures',
                         min_anneal=len(SEQUENCING_PRIMER)),)
FINAL_LIBRARY = amplicon_reference()
FINAL_CAPTION = 'INFERRED — the printed sequencing primer on the conditional amplicon. The first sequenced base lies in the DNase-adjacent tag.'
SEQUENCING_UNAVAILABLE = 'The source reports 20 bp Illumina tags used for alignment. Raw Solexa cycle counts are unresolved. The displayed landing follows from the nominal MmeI cut and the retained linker strands in the reference. Actual tag termini and full native-product geometry remain open.'
READ_SPECS = (sp.read_spec('Read 1',20,'DNase-adjacent genomic tag','include'),)
def protocol_graph():
    g = ProtocolGraph(TITLE, authority='Boyle 2008 published Cell, p. 320 Preparation of DNase I-Treated DNA; associated manuscript confirms the local order')
    nuclei = g.input('nuclei', 'intact primary human CD4+ T-cell nuclei', K.MOLECULAR, state=molecule('nuclear genomic DNA', (role('chromatin genomic DNA; sequence and accessible loci unspecified'),)), primary=True)
    dnase = g.input('dnase', 'DNase I; exact nuclei preparation and titration unresolved', K.CATALYST)
    native_core = Segment('Genomic duplex interior', 'X' * 24, placeholder=True,
                          inferred=True, note='Schematic span; fragment length remains open.')
    offset = Segment('Example unpaired interval', 'XXX', placeholder=True, inferred=True)
    cut_view = Scene()
    cut_view.strand('genomic strand', [native_core, offset], mod5='…',
                    label='INFERRED — one staggered DNase end')
    cut_view.anneal('opposite genomic strand',
                    [Segment('opposite interior', 'x' * 24, placeholder=True, inferred=True)],
                    to='genomic strand', pair=('opposite interior', native_core.name), mod3='…')
    cut_view.overhang('genomic strand', offset.name, polarity='3-prime', owner='substrate')
    cut_view.note('genomic strand', 'Three positions illustrate the average stagger in Figure S11. '
                  'Individual overhang lengths and bases remain open.')
    cut = g.product('cut', 'DNase-digested genomic DNA; fragments still together',
                    K.MOLECULAR, state=cut_view, inferred=True)
    magnesium = g.input('dnase_magnesium', 'Magnesium in the DNase I digestion',
                        K.CONDITION, source='Boyle et al. 2008 published Supplemental Figure S11')
    g.declare_reviewed_scope((magnesium.id,), 'Boyle et al. 2008 published Supplemental Figure S11')
    g.react('dnase_digest', 'INFERRED regional offset — digest intact nuclei with DNase I',
            S.DIGESTION, ((nuclei, R.TEMPLATE), (dnase, R.CATALYST), (magnesium, R.CONDITION)), (cut,),
            source='Boyle 2008 published Figure 5C and Supplemental Figure S11')
    split_source = 'Boyle et al., published Cell (2008), Experimental Procedures pp. 319–320, DNase I sample scope'
    solexa_input = g.product('solexa_dnase_input', 'Digested CD4+ DNA allocated to the Solexa library',
                             K.MOLECULAR,state=cut.state, inferred=True)
    other_input = g.product('companion_dnase_input', 'Same DNase I sample material for separate analyses',
                            K.MOLECULAR,state=cut.state, inferred=True)
    g.react('allocate_dnase_material', 'Allocate digested material to the selected Solexa preparation',
            S.SPLIT, ((cut,R.TEMPLATE),), (solexa_input,other_input),
            source=split_source, changes_molecule=False)
    g.mark_terminal(Terminal(other_input.id,Disposition.UNRESOLVED,
                             'The study describes separate 454 and DNase-chip routes. The allocation amounts and their finishing geometry remain open.'))
    g.declare_reviewed_scope(('allocate_dnase_material',),split_source)
    end_source = 'Boyle et al. 2008 published Supplemental Figure S11'
    trim_enzyme = g.input('dnase_overhang_trimmer', 'T4 DNA polymerase', K.CATALYST, source=end_source)
    trimmed_view = Scene.duplex([native_core], label='Selected duplex after the overhang is trimmed')
    trimmed_view.ligation_end('bottom', native_core.name + "'", kind='blunt',
                              polarity='3-prime', owner='substrate')
    trimmed = g.product('solexa_trimmed', 'Blunt DNase fragment class for linker I',
                        K.MOLECULAR, state=trimmed_view, inferred=True, source=end_source)
    g.react('trim_dnase_overhang', 'Trim DNase-generated 3′ overhangs before linker addition',
            S.END_REPAIR, ((solexa_input, R.TEMPLATE), (trim_enzyme, R.CATALYST)),
            (trimmed,), source=end_source)
    g.declare_reviewed_scope(('dnase_overhang_trimmer', 'trim_dnase_overhang', 'solexa_trimmed'), end_source)
    linker1 = g.input('linker1', 'biotin/phosphorylated linker I oligos as printed', K.OLIGO, state=linker_i())
    ligation1 = g.input('ligation1_condition', 'Linker I ligation activity; preparation, enzyme and conditions unresolved',
                        K.CATALYST)
    tagged = g.product('tagged', 'Linker-I-tagged genomic DNA with a conditional MmeI substrate view',
                       K.MOLECULAR, state=mmei_precursor_reference(trimmed.state, linker1.state), inferred=True)
    ligation_source = 'Boyle et al. 2008 Experimental Procedures p. 320 and Supplemental Figure S11'
    g.react('ligate_linker1', 'INFERRED substrate view — ligate biotinylated linker I to DNase ends', S.LIGATION, ((trimmed,R.TEMPLATE),(linker1,R.STRUCTURAL),(ligation1,R.CATALYST)), (tagged,),
            source=ligation_source,
            geometry=AdapterLigationGeometry.known(
                'blunt', trimmed.state, linker1.state,
                statement='Figure S11 places trimming before linker addition. The published linker has a '
                          'computed blunt face. The genomic phosphate state and exact sealed junction remain open.'))
    mme = g.input('mmei', 'MmeI; recognition site at source linker-I 3-prime end', K.CATALYST)
    tagged_cut = mmei_cut_reference(tagged.state)
    cut_mixture = deepcopy(tagged_cut)
    cut_mixture.strand('other cleavage products', [role('untagged genomic DNA cleavage products')],
                       label='Co-present DNA before affinity capture')
    cleaved = g.product('cleaved', 'MmeI cleavage mixture retains tagged DNA and untagged genomic products',
                        K.MOLECULAR, state=cut_mixture, inferred=True)
    g.react('mmei_digest', 'INFERRED — nominal MmeI stagger on the tagged fragment class', S.DIGESTION,
            ((tagged,R.TEMPLATE),(mme,R.CATALYST)), (cleaved,))
    capture_source = 'Boyle et al. 2008 published Cell, p. 320, Preparation of DNase I-Treated DNA'
    streptavidin = g.input('streptavidin', 'Invitrogen streptavidin beads for the Solexa preparation',
                           K.SELECTION, source=capture_source)
    retained = g.product('retained', 'bead-enriched DNase tag population', K.MOLECULAR,
                         state=tagged_cut, inferred=True)
    excluded_view = Scene()
    excluded_view.strand('other cleavage products',
                         cleaved.state.strands['other cleavage products'].segs,
                         label='Representative cleavage products outside the retained bead fraction')
    wash = g.product('wash', 'material excluded by affinity enrichment', K.WASTE,
                     state=excluded_view, inferred=True)
    g.react('capture', 'Enrich DNase ends on streptavidin beads', S.AFFINITY_CAPTURE,
            ((cleaved, R.TEMPLATE), (streptavidin, R.SELECTION)), (retained, wash),
            changes_molecule=False, source=capture_source,
            reason='The Solexa Methods specify Invitrogen beads. The streptavidin column in '
                   'the same paragraph belongs to the separate DNase-chip procedure.')
    g.discard(wash, 'The reported bead enrichment separates unretained products. The reviewed article leaves the wash and recovery procedure unresolved.')
    linker2 = g.input('linker2', 'phosphorylated/NN linker II oligos as printed', K.OLIGO, state=linker_ii())
    ligation2 = g.input('ligation2_condition', 'Linker II ligation activity; enzyme, conditions and workup unresolved',
                        K.CATALYST)
    *_, genomic_overhang = retained.state.strands['linker-directed strand'].segs
    opposite_tag, opposite_site, opposite_linker = retained.state.strands['opposite strand'].segs
    linker_ii_core, _ = linker2.state.strands['bottom'].segs
    selected_tag = replace(opposite_tag, name=TAG_REGION,
                           top=revcomp(genomic_overhang.top) + opposite_tag.top)
    linker_i_core = Segment('Linker I bottom', opposite_site.top + opposite_linker.top,
                           inferred=True)
    conditional_seal = (replace(linker_ii_core, name='Linker II bottom core', inferred=True),
                        selected_tag, linker_i_core)
    sealed_reference = Scene()
    sealed_reference.strand('conditional ligated strand', conditional_seal,
                            label='INFERRED — linker II–tag–linker I reference strand')
    i_core = Segment('Opposite linker I paired core', revcomp(LINKER_I_BOTTOM), inferred=True)
    i_prefix = Segment('Opposite linker I biotin-bearing prefix',
                       LINKER_I_TOP[:-len(LINKER_I_BOTTOM)], inferred=True)
    sealed_reference.anneal('retained linker I top interval', [i_prefix, i_core],
                            to='conditional ligated strand', pair=(i_core.name, 'Linker I bottom'),
                            unpaired=(i_prefix.name,), mod5='biotin', mod3='…')
    ii_core = Segment('Opposite linker II core', LINKER_II_TOP, inferred=True)
    sealed_reference.anneal('retained linker II top interval', [ii_core],
                            to='conditional ligated strand', pair=(ii_core.name, 'Linker II bottom core'),
                            mod5='…')
    sealed_reference.note('retained linker II top interval',
                          'The interval carries the printed linker II top sequence. Its extension '
                          'through the other genomic backbone remains open.')
    sealed_reference.junction('conditional ligated strand', 'Linker II bottom core', TAG_REGION,
                              'Conditional linker II seal at the MmeI tag end')
    sealed_reference.junction('conditional ligated strand', TAG_REGION, 'Linker I bottom',
                              'Conditional linker I seal at the DNase tag end')
    adapted = g.product('adapted', 'Linker-ligated preparation with one conditional reference strand',
                        K.MOLECULAR, state=sealed_reference, inferred=True)
    g.react('ligate_linker2', 'INFERRED — linker II and nominal MmeI ends after streptavidin enrichment', S.LIGATION, ((retained,R.TEMPLATE),(linker2,R.STRUCTURAL),(ligation2,R.CATALYST)), (adapted,), source=ligation_source, geometry=AdapterLigationGeometry.known(
        'cohesive', linker2.state, retained.state,
        statement='The printed linker II has a degenerate 3′ dinucleotide end compatible with the nominal '
                  'MmeI two-base 3′ stagger. The later DNase protocol corroborates this local end class. '
                  'Exact original tag bases and bonds sealed in this preparation remain open.'))
    native_projection = Construct(adapted.state.strands['conditional ligated strand'].segs,
                                  name='Conditional denatured linker-bearing strand')
    first_contact, later_contact = pcr_reference_copies(native_projection)
    forward = g.input('forward', 'printed linker-specific forward PCR primer',
                      K.OLIGO, state=first_contact.primer)
    reverse = g.input('reverse', 'printed linker-specific reverse PCR primer',
                      K.OLIGO, state=later_contact.primer)
    pcr = g.input('pcr_condition', 'PCR conditions; exact program remains open', K.CONDITION)
    polymerase = g.input('pcr_polymerase', 'PCR polymerase; exact source identity remains open',
                         K.CATALYST)
    amplicon = amplicon_reference(first_contact)
    library_duplex = Scene.duplex(list(amplicon), label=amplicon.name)
    pcr_source = 'Boyle et al. published Cell p. 320, conditional PCR path using the printed primers'
    denatured_view = molecule(native_projection.name, tuple(native_projection))
    template = g.product('pcr_founder', native_projection.name, K.MOLECULAR,
                         state=denatured_view, chemical_state=native_projection, inferred=True)
    alternatives = g.product('pcr_founder_companions', 'Other template strands in the PCR mixture',
                             K.MOLECULAR)
    g.react('pcr_denature', 'INFERRED — expose the selected conditional strand in PCR',
            S.STRAND_SEPARATION, ((adapted, R.TEMPLATE), (pcr, R.CONDITION)),
            (template, alternatives),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(alternatives.id, Disposition.UNRESOLVED,
                             'Other companion strands can remain in the reaction. Their copy paths are unassigned.'))
    first_forward, later_forward = tuple(
        g.product(key, label, K.OLIGO, state=forward.state)
        for key, label in (
            ('forward_first', 'Forward primer for the first illustrated copy'),
            ('forward_later', 'Forward primer available for later cycles'),
        ))
    first_reverse, later_reverse = tuple(
        g.product(key, label, K.OLIGO, state=reverse.state)
        for key, label in (
            ('reverse_first', 'Reverse primer for the complementary copy'),
            ('reverse_later', 'Reverse primer available for later cycles'),
        ))
    g.react('forward_pool', 'Account for uses of the same forward primer stock',
            S.SPLIT, ((forward, R.TEMPLATE),), (first_forward, later_forward),
            changes_molecule=False, source=pcr_source)
    g.react('reverse_pool', 'Account for uses of the same reverse primer stock',
            S.SPLIT, ((reverse, R.TEMPLATE),), (first_reverse, later_reverse),
            changes_molecule=False, source=pcr_source)
    daughter = first_contact.product('Conditional first PCR daughter')
    first_copy = g.product('first_pcr_copy', daughter.name, K.MOLECULAR,
                           state=molecule(daughter.name, tuple(daughter)),
                           chemical_state=daughter, inferred=True)
    retained_template = g.product('first_copy_template', 'Original conditional strand after copying',
                                  K.MOLECULAR, state=denatured_view, inferred=True)
    g.react('copy_linker_i', 'INFERRED — extend from the printed linker I primer',
            S.EXTENSION, ((template, R.TEMPLATE), (first_forward, R.STRUCTURAL),
                          (polymerase, R.CATALYST)), (first_copy, retained_template),
            geometry=first_contact, source=pcr_source)
    opposite = later_contact.product('Conditional second PCR daughter')
    founder = g.product('first_pcr_duplex', 'Conditional duplex from the two printed primers',
                        K.MOLECULAR, state=library_duplex, chemical_state=opposite, inferred=True)
    g.react('copy_linker_ii', 'INFERRED — extend from the linker II site on the first copy',
            S.EXTENSION, ((first_copy, R.TEMPLATE), (first_reverse, R.STRUCTURAL),
                          (polymerase, R.CATALYST)), (founder,),
            geometry=later_contact, source=pcr_source)
    pcr_mixture = deepcopy(library_duplex)
    pcr_mixture.strand('original linker-bearing region', list(native_projection),
                       label='INFERRED — representative original template retained in the PCR mixture')
    pcr_mixture.blank('original linker-bearing region')
    amplified = g.product('amplified', 'Linker-PCR mixture with an original template and copies',
                          K.MOLECULAR, state=pcr_mixture,
                          chemical_state=amplicon, inferred=True)
    g.react('pcr', 'INFERRED — selected product of PCR with the printed linker-specific primers',
            S.PCR, ((founder,R.TEMPLATE),(retained_template,R.TEMPLATE),
                    (later_forward,R.STRUCTURAL),(later_reverse,R.STRUCTURAL),
                    (polymerase,R.CATALYST),(pcr,R.CONDITION)), (amplified,),
            geometry=StrandPCRGeometry(
                founder.state,
                (PCRStrandContact('bottom', later_forward.id, forward.state, first_contact.anneal_nt),
                 PCRStrandContact('top', later_reverse.id, reverse.state, later_contact.anneal_nt)),
                'Both printed primers contact the conditional duplex created by the two copies. '
                'Native ligation sealing and the initiating strand in the original experiment remain open.',
                template_id=founder.id),
            source=pcr_source)
    g.declare_reviewed_scope(('pcr_denature', 'forward_pool', 'reverse_pool', 'copy_linker_i',
                              'copy_linker_ii'), pcr_source)
    page_source = 'Boyle et al., published Cell p. 320, Experimental Procedures'
    gel = g.input('page_selection_gel', 'Source PAGE separation matrix', K.SELECTION,
                  source=page_source)
    selected_band = g.product('page_selected_band', 'PCR library material selected from PAGE',
                              K.MOLECULAR, state=library_duplex,
                              chemical_state=amplified.chemical_state, inferred=True)
    excluded = g.product('page_excluded_fraction', 'Gel fractions outside the selected material',
                         K.WASTE)
    g.react('page_select', 'Separate the PCR material and select the library fraction',
            S.SELECTION, ((amplified, R.TEMPLATE), (gel, R.SELECTION)), (selected_band, excluded),
            changes_molecule=False, source=page_source)
    g.discard(excluded, 'Gel fractions outside the selected library material.')
    library = cleanup(g, 'page_cleanup', 'Recover library DNA from the selected PAGE fraction',
                      selected_band, selected_band.state, library=True)
    g.declare_reviewed_scope(('page_selection_gel', 'page_select'), page_source)
    acquisition_source = 'GSE8486 / GSM252783, CD4+ Solexa sequencing, and Cell Experimental Procedures'
    sequencing_primer = g.input(
        'solexa_seq_primer', 'Printed Solexa linker-I sequencing primer',
        K.OLIGO, state=molecule('Solexa linker-I sequencing primer',
                                (Segment('Printed primer', SEQUENCING_PRIMER),)),
        source=acquisition_source)
    loaded = g.product('solexa_acquisition_library', 'Library in the reported Solexa sequencing context',
                       K.LIBRARY, state=library.state, chemical_state=library.chemical_state, inferred=True)
    solexa = g.input('solexa_instrument', 'Illumina Solexa sequencing platform',
                     K.CONDITION, source=acquisition_source)
    g.react('solexa_acquisition', 'Submit the recovered library for Solexa sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (sequencing_primer, R.STRUCTURAL),
                        (solexa, R.CONDITION)), (loaded,), changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope((sequencing_primer.id, solexa.id, 'solexa_acquisition', loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(
        library=loaded.chemical_state, primers=SEQ_PRIMERS,
        limitation='Study GEO GSE8486 identifies GSM252783 as the CD4+ Solexa sample. '
                   'The final article reports that Illumina and 454 used the same DNase I sample. '
                   'This pathway shows the Solexa context; the 454 finishing interface is unresolved. '
                   + SEQUENCING_UNAVAILABLE + ' The analysis aligns tags with MUMmer and retains '
                   'unique placements against human genome build 35. The strand-specific 5′ '
                   'starts are counted once at each mapped coordinate before hotspot analysis. '
                   'The separate 454 library yielded roughly 108-base tags.',
        acquired_roles=('Read 1',),
        unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)', 'Read 2'),
        read_uses={'Read 1': 'include'}))
    g.declare_reviewed_scope(('nuclei','dnase','cut','dnase_digest','linker1','ligation1_condition','tagged','ligate_linker1','mmei','cleaved','mmei_digest','streptavidin','retained','wash','capture','linker2','ligation2_condition','adapted','ligate_linker2','forward','reverse','pcr_condition','pcr_polymerase','amplified','pcr','page_cleanup_condition','page_cleanup_dna','page_cleanup_waste','page_cleanup'),g.authority)
    g.add_source_item(SourceItem(
        'native_linker_geometry', 'Native linker junctions and workup',
        'The recovered published Supplemental Figure S11 confirms T4 trimming and the '
        'representative blunt precursor; the three-base stagger is an average. '
        'Reviewed 2026-12-20: GEO GSM252783 delegates nuclei preparation, DNase digestion and '
        'DNase-seq preparation to Crawford et al. 2006a, 2004 and 2006b. Crawford 2006b '
        '(Genome Res 16:123, PMC1356136 Methods) was read: DNase ends are blunted in agarose '
        'with T4 DNA polymerase, a blunt biotinylated MmeI linker is ligated, MmeI leaves a '
        '2-base overhang that receives an NN linker, followed by streptavidin capture, PCR and '
        'PAGE. Crawford 2004 (PNAS, PMC327130; nuclei and DNase digestion) and Crawford 2006a '
        '(Nat Methods, PMC2698431; DNase-chip) remain unread: neither is in the PMC open-access '
        'bucket and the PMC host is in fetcher cool-down. The DNase digestion step stays open '
        'until they are inspected.'))
    g.add_source_item(SourceItem(
        'solexa_run_assignment', 'Selected Solexa acquisition cycles',
        'The original Methods and GSM252783 identify the Solexa run class. The sample has no '
        'SRA relation or per-sample supplementary file in its GEO text record. The series '
        'bundle lists GFF and PAIR files. The reported 20-base alignment tags leave actual '
        'Solexa cycles and other mate and index acquisition unassigned.'))
    g.cover_source_item(SourceCoverage('solexa_run_assignment', 'not applicable', reason=(
        'Reviewed 2026-12-20: the Cell Experimental Procedures, GEO GSM252783 (platform '
        'GPL6314, no supplementary file, no SRA relation) and its data table were checked. The '
        'table reports counts of 20-base tag sequences, matching the 20-base alignment tags. '
        'No reviewed record states the instrument cycle count, so Read 1 is declared with its '
        'printed primer and the cycle count stays a stated read limitation, not a source claim.')))
    return g

def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    source = Source(sources_root() / 'dnase-seq-boyle-2008__10.1016+j.cell.2007.12.014' / 'j.cell.2007.12.014_PMC2669738.html.txt', 'https://pmc.ncbi.nlm.nih.gov/articles/PMC2669738/ ; get_sources.py --slugs dnase-seq-boyle-2008__10.1016+j.cell.2007.12.014')
    if have(c,source):
        text = source.path.read_text()
        for name, sequence, modification in OLIGOS:
            c(name + ' transcription from DNase Sample Preparation', sequence in text)
    graph = protocol_graph()
    c('Linker II primer copies the first PCR daughter',
      graph.steps['copy_linker_ii'].inputs[0].material, 'first_pcr_copy')
    c('Both primer contacts use the copied duplex',
      graph.steps['pcr'].geometry.template is graph.materials['first_pcr_duplex'].state, True)
    c('Incomplete source boundary blocks publication', bool(graph.publication_problems()))
    c('Partial preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c.report()
