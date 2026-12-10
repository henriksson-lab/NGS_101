"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      oligo, panel, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, AnnotationSlot, DepositedReadLayout, DetailView, Terminal, Disposition, SequencingPlan, SourceItem

HELA_RUN_RECORD = 'https://www.ebi.ac.uk/ena/browser/api/xml/ERR2777659'
HELA_RUN_STATS = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
                  '?db=sra&id=ERR2777659&rettype=full&retmode=xml')
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import render_annotations
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import html
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    g = protocol_graph()
    plan = g.sequencing['library_loading']
    retained = Workflow(MolecularState(
        'Adapter-bearing DNA retained by the first affinity capture',
        tuple(g.materials['cold_retained'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('hot_eluted', 'Release the selected genomic fragment at the AP boundary',
         'Hot cleavage releases a fragment that begins one nucleotide after the AP site. '
         'The tagged residue remains associated with the first beads.'),
        ('supernatant', 'Retain the unbound fragment after the second capture',
         'The selected AP-derived fragment stays in the supernatant as the beads remove '
         'still-biotinylated DNA.'),
        ('copied', 'Copy toward the new genomic 5′ boundary',
         'The source P7-derived end supplies the priming region. The inferred local '
         'copy depicts the terminal dA shown in Figure 2c. Its installation remains open.'),
        ('p5_ligated', 'Seal the P5 adapter beside the first retained genomic base',
         'The depicted dA/dT contact places P5 beside the AP-derived phosphate. '
         'The selected covalent junction tracks the start of the genomic read.'),
        ('library_loading', 'Amplify the recovered boundary-bearing DNA',
         'The conditional duplex retains that first genomic position and the separate P7-side sample index. '
         'Exact native sequencing-primer placement and index acquisition remain open.'),
    ):
        state = g.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>',
             '<p>This HeLa library reports fragment starts generated at endogenous DNA abasic sites.</p>',
             '<h2 id="sequencing-readout">Sequencing readout</h2>',
             read_spec_table((
                 read_spec('Read 1', 75, 'Strand-specific genomic start used to locate the preceding AP site',
                           'include'),
                 read_spec('Read 2', 75, 'Paired mate outside the published AP-site tracks', 'not_used'),
             ), 'Stored mate lengths for the four HeLa control-siRNA enrichments on NextSeq 500.'),
             '<p>The published genomic tracks use Read 1 and place each candidate AP site one '
             'nucleotide upstream of its aligned start. The adapter carries a sample index '
             'whose acquisition remains open.</p>',
             '<h2>From the captured AP-containing DNA to the selected library</h2>',
             workflow_panel(retained),
             '<details><summary>Full HeLa preparation, source oligos and analytical routes</summary>']
    parts.append(info(SOURCE + ' ' + CAVEAT))
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend(['<h2>Analytical library quantification</h2>',
                  workflow_panel(workflow_from_protocol_graph(
                      g, 'qa_result', stop_steps={'qa_allocate'},
                  ), reference=True),
                  '<h3>Separate reference wells</h3>',
                  workflow_panel(workflow_from_protocol_graph(g, 'qa_standard_curve'), reference=True),
                  '</details>', '<details><summary>Matched stored read lengths</summary>',
                  deposited_read_layouts(plan),
                  f'<p>The <a href="{HELA_RUN_RECORD}">exact Lib141 run record</a> links ERR2777659 '
                  f'to ERX2789734. Its <a href="{HELA_RUN_STATS}">NCBI read statistics</a> '
                  'record two fixed 75-base mates. The other three matched enrichments use the '
                  'study SDRF read positions.</p></details>',
                  render_annotations(g, AnnotationSlot.AFTER_WORKFLOW,
                                                   collapse_detail_views=True), '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c.report()

import illumina as il
PAGE_FILE='snap-seq.html'
TITLE='snAP-seq — hot AP-site cleavage followed by negative biotin selection'
NOTES='01_snap-seq.html'
SOURCE='<a href="https://doi.org/10.1038/s41557-019-0279-9">Liu et al. (2019)</a>; associated accepted manuscriptPMC6589398 Methods105–115 and publisherSI Table1/adapter and extraction Methods.'
CAVEAT='Native HeLa AP route; glycosylase pretreatments, syntheticN10 controls and TruSeq input route remain separate. HIPS/CuAAC reacts with source aldehyde classes before selection; no perfect reaction yield/specificity asserted. Room-temperature alkali washes away complementary DNA, while HOT alkali releases AP-cleavage products. The second capture keeps the UNBOUND supernatant. Me notation and source P5top leadingG are preserved; full chemical structures, historical kit revision, sealed junctions and final strand/run geometry remain open. The pre-ligation substrate ends are inferred from the documented Ultra II kit-family chemistry. INFERRED — the AP-facing dA/dT contact follows Figure 2c and Supplementary Table 1; the route that installs the A is unresolved. A separate P7 adapter reference illustrates a conditional reverse PCR contact.'
PREVIEWS=(('Native HeLa AP enrichment and library route','library_loading'),('Prepare first capture beads','first_beads'),('Prepare negative-selection beads','second_ready'))
P7_TOP=il.TRUSEQ_READ2
P7_CORE=revcomp(P7_TOP)[1:]
INDEX=feature('snap_sample_index','sample_index','unknown')
P7_BOTTOM=P7_CORE+'N'*6+revcomp(il.P7)
P5_TOP='G'+il.NEBNEXT_UNIVERSAL_PRIMER
P5_BOTTOM='GATCGGAAGAGCG'
PCR_FORWARD=il.NEBNEXT_UNIVERSAL_PRIMER[:44]
PCR_REVERSE=il.P7

def p7_adapter():
    core=revcomp(P7_CORE)
    if P7_TOP != core + 'T':
        raise ValueError('published P7 oligos do not leave a terminal 3′ T')
    sc=Scene();sc.strand('top',[Segment('P7 paired body',core),Segment('P7 source terminal base',P7_TOP[len(core):])],label='source P7top',mod5='Me(source notation; chemistry unassigned)')
    sc.anneal('bottom',[Segment('P7 body complement',P7_CORE),Segment('source TruSeqLT index','N'*6,placeholder=True,length_bp=6,feature=INDEX),Segment('P7 reverse flowcell sequence',revcomp(il.P7))],to='top',pair=('P7 body complement','P7 paired body'),label='source P7bottom',mod5='phosphate',mod3='C3 spacer')
    sc.overhang('top', 'P7 source terminal base', polarity='3-prime',
                text='P7 3′ dT overhang')
    sc.note('top', 'Adapter end derived from the published oligos. The sealed genomic junction remains unresolved.')
    return sc

def p5_adapter():
    core = revcomp(P5_BOTTOM)
    if not P5_TOP.endswith(core + 'T'):
        raise ValueError('published P5 oligos do not leave a terminal 3′ T')
    scene = Scene()
    scene.strand('top', [Segment('P5 unpaired arm', P5_TOP[:-len(core)-1]),
                         Segment('P5 paired body', core), Segment('P5 terminal dT', P5_TOP[-1])],
                 label='source P5top')
    scene.anneal('bottom', [Segment('P5 body complement', P5_BOTTOM)], to='top',
                 pair=('P5 body complement', 'P5 paired body'), label='source P5bottom',
                 mod5='phosphate')
    scene.overhang('top', 'P5 terminal dT', polarity='3-prime', text='P5 3′ dT overhang')
    scene.note('top', 'Adapter end derived from the published oligos. Figure 2c depicts a corresponding A on the selected extension product. The sealed junction remains unresolved.')
    return scene


def ap_facing_copy_end(p7_bottom):
    """Retain the P7 order on the selected Figure 2c template and its copy."""
    sc = Scene()
    copied = Segment("Internal genomic copy", "XXX", placeholder=True)
    copied_start = Segment("Copy of the first retained genomic base", "X", placeholder=True)
    original = Segment("First retained genomic base", "x", placeholder=True)
    interior = Segment("Original genomic interval beyond the start", "xxx", placeholder=True)
    terminal_a = Segment("Figure 2c terminal A", "A", inferred=True)
    sc.strand("copy", (copied, copied_start, terminal_a),
              label="INFERRED — AP-facing interval of the P7-initiated copy")
    sc.anneal("original", (original, interior, *p7_bottom.segs), to="copy",
              pair=(original.name, copied_start.name), mod5="phosphate", mod3=p7_bottom.mod3,
              label="AP-cleaved original retaining the P7-bottom region")
    sc.note("original", "The AP-facing register is the checked window. The distal P7 junction is unresolved.")
    sc.overhang("copy", terminal_a.name, polarity="3-prime", owner="substrate",
                text="3′ dA depicted in Figure 2c")
    return sc


def ap_facing_p5_seal(precursor, adapter):
    """Trace the one seal supported by the AP-derived 5′ phosphate."""
    original, *p7_end = precursor.strands['original'].segs
    copy = precursor.strands['copy'].segs
    top = adapter.strands['top'].segs
    bottom = adapter.strands['bottom'].segs
    product = Scene()
    product.strand('sealed original', (*top, original, *p7_end), mod3=precursor.strands['original'].mod3,
                   label='INFERRED — P5 seal and retained P7-bottom region on the original strand')
    product.anneal('P7-initiated copy', copy, to='sealed original',
                    pair=(copy[-2].name, original.name),
                    label='Copy terminates in the Figure 2c dA')
    product.anneal('P5bottom', bottom, to='sealed original',
                    pair=('P5 body complement', 'P5 paired body'), mod5='phosphate')
    product.junction('sealed original', 'P5 terminal dT', original.name,
                     'P5top 3′ hydroxyl to the AP-derived genomic 5′ phosphate')
    product.note('P5bottom', 'The opposing backbone is left unsealed in this reference view.')
    return product


def reagent(name,seq,*,mod5='',mod3=''):
    sc=Scene();sc.strand('oligo',[Segment(name,seq)],label=name,mod5=mod5,mod3=mod3);return sc

def oligos():
    return [oligo('P7top/extension primer',[Segment('P7top',P7_TOP)],five='5′-Me-'),
            oligo('P7bottom',[Segment('P7body',P7_CORE),Segment('source index','N'*6,placeholder=True,length_bp=6,feature=INDEX),Segment('P7tail',revcomp(il.P7))],five='5′-p-',three='-spacerC3-3′'),
            oligo('P5top',[Segment('source P5top includes initialG',P5_TOP)]),oligo('P5bottom',[Segment('P5bottom',P5_BOTTOM)],five='5′-p-'),
            oligo('PCR forward',[Segment('PCR forward',PCR_FORWARD)]),oligo('PCR reverse',[Segment('PCR reverse',PCR_REVERSE)])]
@dataclass(frozen=True)
class APHistory:
    stage:str
    representative_copy: Construct | None = None
    forward_copy: Construct | None = None
    def __post_init__(self):
        if self.stage not in {'input','hips','biotin','p7','sap','captured','cold','hot_eluent','bead_residue','second_bound','supernatant','primed','copied','p5_ligated','library'}:
            raise ValueError('unsupported snAP-seq stage')
    def rows(self):
        sc=Scene()
        if self.stage in {'input','hips','biotin','p7','sap','captured','cold'}:
            for key,label in [('ap','AP-site DNA'),('offtarget','possible competing aldehyde classes such as5-fU;5-fC reaction condition-dependent')]:
                sc.strand(key,[role(label+(';HIPS-conjugated' if self.stage=='hips' else ';HIPS/CuAAC-biotin conjugate' if self.stage not in {'input','hips'} else ';reaction state unassigned'))],label=label)
            if self.stage not in {'cold'}:sc.strand('complement',[role('independent complementary DNA strands; association geometry unassigned')],label='other DNA strands, not covalent appendages')
            if self.stage in {'sap', 'captured', 'cold'}:
                sc.note('ap', 'SAP-treated external 5′ end class: accessible phosphates become 5′ OH. '
                        'The occupied terminus and its strand are unassigned.')

        elif self.stage=='bead_residue':
            sc.strand('residue',[role('bead-retained biotin/tag-bearing AP-cleavage residue and other retained material; exact chemistry unassembled')],label='physical bead-associated products')
        elif self.stage=='second_bound':
            sc.strand('retained',[role('still-biotinylated off-target DNA and other second-bead-associated material')],label='negative-selection bound fraction, not library substrate')
        elif self.stage in {'hot_eluent','supernatant','primed'}:
            sc.strand('target',[role('AP-cleavage-derived genomic fragment with source P7-derived end; AP/tag region not retained here')],label='source selected DNA',mod5='phosphate from AP-cleavage route')
            sc.strand('background',[role('other eluted/unbound DNA; purity and tag state not quantitative')],label='possible background class')
            if self.stage == 'primed':
                sc.strand('primer', [Segment('Source P7 primer', P7_TOP)],
                          label='Primer in the heat-annealed mixture; exact template footprint unresolved',
                          mod5='Me(source notation)')
        elif self.stage=='copied':
            sc.strand('template',[role('AP-cleavage-derived genomic template; source P7 end context unassembled'),role('source P7 sample index; full strand position unassembled',molecular_feature=INDEX)],label='original template retained during copying',mod5='source AP-cleavage5-prime phosphate')
            sc.strand('new_copy', [Segment('Retained P7 primer', P7_TOP),
                                   role('New genomic copy; extent and duplex geometry unassigned'),
                                   Segment('AP-facing terminal A depicted in Figure 2c', 'A', inferred=True)],
                      label='Klenow product before custom P5 ligation', mod5='Me(source primer notation)')
        elif self.forward_copy is not None:
            sc = Scene.duplex(
                tuple(replace(part, inferred=True) for part in self.forward_copy),
                label='INFERRED — reciprocal library duplex with retained AP-facing boundary',
                unpaired=tuple(part.name + "'" for part in self.forward_copy if part.is_role_token()),
            )
            sc.strand('carryover', [role('possible residual templates and off-target DNA')],
                      label='Independent carryover classes')
        else:
            sc.strand('library',[role('source P5-derived end; full geometry unassembled'),role('AP-boundary-derived genomic DNA'),role('P7-derived end with source6nt index; exact placement unassigned',length_bp=None,molecular_feature=INDEX)],label='source copied/PCR library roles')
            if self.representative_copy is not None:
                sc.strand('reverse primer copy', [replace(part, inferred=True) for part in self.representative_copy],
                          label='INFERRED — conditional reverse-primer daughter strand', mod3='OH')
            sc.strand('carryover',[role('residual templates/off-target DNA; complete removal not asserted')],label='possible physical carryover')
        if self.stage in {'captured','cold','hot_eluent','supernatant','second_bound','primed','copied','p5_ligated','library'}:
            sc.strand('blocker',[role('possible poly(dI:dC) blocking DNA carryover; partition/recovery unquantified')],label='independent blocking DNA, not joined to genomic sequence')
        return sc.rows()

def wash_beads(g,prefix,label):
    raw=g.input(prefix+'_raw',label,K.MOLECULAR)
    buffer=g.input(prefix+'_wash_buffer','Three source1xBindingBuffer washes; resuspend in source2xbuffer',K.CONDITION)
    ready=g.product(prefix+'_beads','physically prewashed source streptavidin beads',K.SELECTION)
    waste=g.product(prefix+'_wash_waste','removed prewash fractions',K.WASTE)
    g.react(prefix+'_wash','Prewash source streptavidin beads before DNA addition',S.CLEANUP,((raw,R.TEMPLATE),(buffer,R.CONDITION)),(ready,waste));g.discard(waste,'Actual reagent prewash, before genomic DNA addition.')
    return ready

def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Associated PMC6589398 Methods105–115 plus publisherSI custom adapters/native-HeLa extraction; no complete VOR comparison')
    prep_source = 'Published Supplementary Information, DNA isolation for snAP-seq, p. 4'
    genomic = g.input('hela_genomic_stock', 'Quick-DNA HeLa genomic eluate in Tris-HCl',
                      K.MOLECULAR, state=APHistory('input'), primary=True, source=prep_source)
    measured = g.product('hela_qubit_aliquot', 'Qubit 2.0 DNA concentration aliquot',
                         K.QC, state=genomic.state)
    sonication_input = g.product('hela_sonication_input', 'Quantified genomic DNA for Covaris shearing',
                                  K.MOLECULAR, state=genomic.state)
    g.react('allocate_hela_dna', 'Reserve analytical material and allocate up to 5 µg for sonication',
            S.SPLIT, ((genomic, R.TEMPLATE),), (measured, sonication_input),
            changes_molecule=False, source=prep_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Qubit 2.0 measurement of genomic stock.'))
    sonicator = g.input('hela_covaris', 'Covaris M220 sonication', K.CONDITION, source=prep_source)
    dna = g.product('dna', 'HeLa genomic fragments averaging 450 bp for direct snAP-seq',
                    K.MOLECULAR, state=APHistory('input'))
    g.react('fragment_hela_dna', 'Shear the quantified HeLa DNA before HIPS labeling',
            S.FRAGMENTATION, ((sonication_input, R.TEMPLATE), (sonicator, R.CONDITION)),
            (dna,), source=prep_source)
    g.declare_reviewed_scope(('hela_genomic_stock', 'allocate_hela_dna', 'hela_covaris',
                              'fragment_hela_dna'), prep_source)
    hips=g.input('hips','Actual molecular HIPS probe1,10mM',K.MOLECULAR)
    hips_buffer=g.input('hips_buffer','Actual40mMNaPi pH7.4/roomtemperature2h',K.CONDITION)
    tagged=g.product('hips_tagged','source HIPS-treated aldehyde classes',K.MOLECULAR,state=APHistory('hips'))
    g.react('hips_tag','HIPS reaction with source aldehyde DNA classes',S.CHEMICAL_CONVERSION,((dna,R.TEMPLATE),(hips,R.STRUCTURAL),(hips_buffer,R.CONDITION)),(tagged,))
    clean=cleanup(g,'hips_clean','Mini-quick spin oligo column purification',tagged,tagged.state)
    click=g.input('click','Actual CuBr catalyst contribution,250µM',K.CATALYST)
    thpta=g.input('thpta','Actual molecular THPTA ligand,1.25mM',K.MOLECULAR)
    azide=g.input('biotin_azide','Actual molecular biotin-PEG3-azide,500µM',K.MOLECULAR)
    click_condition=g.input('click_condition','Actual source CuAAC37°C2h',K.CONDITION)
    biotin=g.product('biotin','CuAAC-biotinylated DNA classes',K.MOLECULAR,state=APHistory('biotin'))
    g.react('biotinylate','CuAAC installs biotin on reacted probe-bearing DNA',S.CHEMICAL_CONVERSION,((clean,R.TEMPLATE),(click,R.CATALYST),(thpta,R.STRUCTURAL),(azide,R.STRUCTURAL),(click_condition,R.CONDITION)),(biotin,))
    clean=cleanup(g,'click_clean','Prewashed10kDaAmicon filter; water/Tris washes and elution',biotin,biotin.state)
    kit = g.input('kit', 'NEBNext Ultra II end-prep enzyme mix, identified by kit-family documentation', K.CATALYST)
    end_buffer = g.input('kit_buffer', 'NEBNext Ultra II end-prep reaction buffer', K.CONDITION)
    insert = Construct([Segment('labeled genomic duplex, sequence unspecified', 'XXX...XXX',
                                placeholder=True)])
    end_product = repair_and_dA_tail(insert, inferred=True)
    ready = dA_tailed_scene(end_product, label='Labeled genomic duplex')
    prepared = g.product('prepared', 'End-prepared DNA for custom P7 ligation',
                         K.MOLECULAR, state=ready, chemical_state=end_product)
    g.react('kit_prepare', 'INFERRED — Ultra II end repair, phosphorylation and dA-tailing',
            S.END_REPAIR, ((clean, R.TEMPLATE), (kit, R.CATALYST),
                           (end_buffer, R.CONDITION)), (prepared,))
    p7_source = 'PMCID PMC6589398, Methods: P7 adapter ligation'
    p7=g.input('p7_adapter','2.5 µL custom P7 duplex with six-base TruSeqLT index',
               K.ADAPTER,state=p7_adapter(),source=p7_source)
    lig=g.input('p7_ligation','source kit P7 ligation conditions; original kit revision unreviewed',K.CONDITION)
    adapted=g.product('p7_adapted','customP7-bearing labeled DNA',K.MOLECULAR,state=APHistory('p7'))
    g.react('ligate_p7','Attach source customP7 duplex',S.LIGATION,((prepared,R.TEMPLATE),(p7,R.STRUCTURAL),(lig,R.CONDITION)),(adapted,),geometry=AdapterLigationGeometry.known(
        'cohesive', prepared.state, p7.state, statement='Publisher SI Table 1 and adapter '
        'annealing establish P7 3′ dT. Ultra II kit-family instructions support the '
        'inferred complementary 3′ dA genomic ends. The sealed junction remains open.'))
    sap = g.input('sap', '3 U shrimp alkaline phosphatase', K.CATALYST, source=p7_source)
    sap_buffer = g.input('sap_buffer', 'CutSmart buffer for SAP at 37 °C for 30 minutes',
                         K.CONDITION, source=p7_source)
    dephos = g.product('dephosphorylated', 'SAP-treated preparation before AP-specific hot cleavage',
                       K.MOLECULAR, state=APHistory('sap'))
    g.react('dephosphorylate', 'Treat the retained custom P7 ligation product with SAP',
            S.DEPHOSPHORYLATION,
            ((adapted, R.TEMPLATE), (sap, R.CATALYST), (sap_buffer, R.CONDITION)),
            (dephos,), source=p7_source)
    g.declare_reviewed_scope((sap_buffer.id,), p7_source)
    recovered_beads=cleanup(g,'p7_clean','Retain SAP-treated DNA with 1.4× AMPure XP',
                            dephos,dephos.state)
    p7_elution = g.input('p7_elution_buffer', '48 µL of 10 mM Tris–HCl pH 7.4',
                          K.CONDITION, source=p7_source)
    clean = g.product('p7_eluate', 'Recovered P7-bearing DNA in elution buffer',
                      K.MOLECULAR, state=recovered_beads.state)
    p7_spent = g.product('p7_spent_beads', 'AMPure beads after transferring the P7 eluate',
                         K.WASTE)
    g.react('p7_elute', 'Elute the P7-bearing DNA before streptavidin capture', S.CLEANUP,
            ((recovered_beads,R.TEMPLATE),(p7_elution,R.CONDITION)),(clean,p7_spent),
            changes_molecule=False,source=p7_source)
    g.discard(p7_spent, 'Removed after transfer of the P7 eluate.')
    g.declare_reviewed_scope(('p7_elution_buffer','p7_elute'),p7_source)
    beads=wash_beads(g,'first','50µL source Magnesphere streptavidin beads')
    blocker=g.input('first_blocker','2µg poly(dI:dC) added to source ligatedDNA',K.MOLECULAR,state=molecule('blocking DNA',(role('poly(dI:dC) reagent DNA'),)))
    captured=g.product('captured','source first-bead-retained DNA and possible associated blocker',K.MOLECULAR,state=APHistory('captured'))
    unbound = g.product('capture_waste', 'Binding supernatant removed after first capture', K.WASTE)
    capture_time = g.input('first_capture_condition', '15 min at room temperature', K.CONDITION)
    g.react('first_capture', 'Capture biotin-bearing aldehyde-tagged DNA', S.AFFINITY_CAPTURE,
            ((clean, R.TEMPLATE), (blocker, R.SPIKE_IN), (beads, R.SELECTION),
             (capture_time, R.CONDITION)), (captured, unbound))
    g.discard(unbound, 'Separated binding supernatant.')
    washed = cleanup(g, 'first_capture_washes', 'Wash retained beads six times with 1× binding buffer',
                     captured, captured.state)
    cold=g.input('cold_naoh','100mMNaOH,room temperature10min',K.CONDITION)
    retained=g.product('cold_retained','tagged strands remain bead-associated after cold alkali',K.MOLECULAR,state=APHistory('cold'))
    cold_eluate=g.product('cold_eluate','complementary DNA and other cold-eluted/wash material',K.WASTE)
    g.react('cold_release','Remove complementary strands with room-temperature alkali',S.STRAND_SEPARATION,((washed,R.TEMPLATE),(cold,R.CONDITION)),(retained,cold_eluate));g.discard(cold_eluate,'Source cold-alkali fraction is removed before the hotAP-elution fraction; not a chemical destruction of complementary DNA.')
    alkali_washed = cleanup(g, 'cold_alkali_wash', 'Wash beads again with 100 mM NaOH',
                            retained, retained.state)
    ready = cleanup(g, 'cold_washes', 'Wash beads three times with 1× binding buffer',
                    alkali_washed, alkali_washed.state)
    hot=g.input('hot_naoh','100mMNaOH70C15min',K.CONDITION)
    eluted=g.product('hot_eluted','source hotAP-cleavage eluate; new5-prime phosphate',K.MOLECULAR,state=APHistory('hot_eluent'))
    residue=g.product('hot_beads','tag-bearing residue and other bead-retained material',K.MOLECULAR,state=APHistory('bead_residue'))
    g.react('hot_release','Hot alkali cleaves tagged AP sites; recover source eluate separately from bead residue',S.CHEMICAL_CONVERSION,((ready,R.TEMPLATE),(hot,R.CONDITION)),(eluted,residue))
    g.mark_terminal(Terminal(residue.id,Disposition.UNRESOLVED,'Original capture beads/tag residues are not the recovered hot eluate; exact final disposal/chemical constitution unassembled.'))
    tris=g.input('tris','Immediately25µL500mMTrisHCl pH7.0',K.CONDITION)
    neutral=g.product('neutral','neutralized hot-cleavage eluate',K.MOLECULAR,state=eluted.state)
    g.react('quench','Neutralize hot eluate immediately',S.QUENCHING,((eluted,R.TEMPLATE),(tris,R.CONDITION)),(neutral,))
    beads=wash_beads(g,'second','75µL fresh source streptavidin beads')
    blocker=g.input('second_blocker','2µg poly(dI:dC) used with fresh capture beads',K.MOLECULAR,state=molecule('fresh blocking DNA',(role('poly(dI:dC) reagent DNA'),)))
    blocked_beads=g.product('second_ready','fresh prewashed beads prepared with blocker',K.SELECTION)
    g.react('prepare_negative','Prepare source negative-selection bead/blocker reagent',S.BINDING,((blocker,R.TEMPLATE),(beads,R.SELECTION)),(blocked_beads,),changes_molecule=False)
    bound=g.product('second_bound','still-biotinylated off-target/other bound material',K.MOLECULAR,state=APHistory('second_bound'))
    supernatant=g.product('supernatant','KEEP unbound AP-cleavage-derived DNA population',K.MOLECULAR,state=APHistory('supernatant'))
    g.react('negative_selection','Second streptavidin capture15min; retain UNBOUND supernatant',S.AFFINITY_CAPTURE,((neutral,R.TEMPLATE),(blocked_beads,R.SELECTION)),(bound,supernatant))
    g.mark_terminal(Terminal(bound.id,Disposition.UNRESOLVED,'Second-bead bound fraction is not the source library substrate; complete background partition and disposal unassigned.'))
    zymo_reference = ('Published-associated PMC6589398 Methods line 109; '
                      'Zymo D7010/D7011 manual, §II ssDNA/RNA Clean-up')
    clean=cleanup(g,'ss_clean',
                  'Recover the unbound ssDNA; omit the upstream Zymo-Spin IIC separation',
                  supernatant,supernatant.state)
    g.annotate(DetailView('ss_clean', 'Zymo cleanup scope',
                          'The study omits the IIC column. The D7010/D7011 reference separates '
                          'that depletion stage from the downstream IC bind, wash and elution '
                          'which recover the ssDNA fraction. Exact study revision remains open.'))
    g.declare_reviewed_scope(('ss_clean_condition', 'ss_clean_step'), zymo_reference)
    primer=g.input('p7_primer','source P7top also used as extension primer; Me notation retained',K.OLIGO,state=reagent('P7 primer',P7_TOP,mod5='Me(source notation)'))
    extension_nts=g.input('extension_nts','Actual200µMdNTP in30µlextensionmixture',K.MOLECULAR)
    extension_buffer=g.input('extension_buffer','Actual NEBuffer2/30µlpreparation before delayedKlenowaddition',K.CONDITION)
    annealed = g.product('p7_primed_mix', 'P7-primed DNA preparation before polymerase addition',
                         K.MOLECULAR, state=APHistory('primed'))
    g.react('prime_p7', 'Denature, anneal P7 primer, and hold before adding polymerase',
            S.HYBRIDIZATION, ((clean, R.TEMPLATE), (primer, R.STRUCTURAL),
                              (extension_nts, R.NUCLEOTIDES), (extension_buffer, R.CONDITION)),
            (annealed,), source='Liu et al. Methods, Primer extension: 95 °C for 1 min, 65 °C for 30 s, '
                               'then hold 37 °C for 30 min before Klenow addition.')
    extension_source = 'Associated PMC6589398, Methods, Primer extension, line 111'
    primed = g.product('p7_primed_template', 'P7-primed substrate in the same reaction tube',
                       K.MOLECULAR, state=annealed.state)
    retained_nts = g.product('p7_primed_nts', 'dNTPs retained in the primed mixture', K.MOLECULAR)
    retained_buffer = g.product('p7_primed_buffer', 'NEBuffer 2 retained in the primed mixture',
                                K.CONDITION)
    g.react('p7_primed_inventory', 'Identify the template, dNTPs and buffer in the primed mixture',
            S.GENERIC, ((annealed, R.TEMPLATE),), (primed, retained_nts, retained_buffer),
            changes_molecule=False, source=extension_source)
    g.declare_reviewed_scope(('p7_primed_inventory',), extension_source)
    klenow = g.input('klenow', '2 U Klenow fragment (3′–5′ exo−) added to the primed mixture', K.CATALYST)
    copied = g.product('copied', 'P7-initiated DNA copies and possible template/background carryover',
                       K.MOLECULAR, state=ap_facing_copy_end(p7.state.strands['bottom']),
                       inferred=True)
    g.react('copy', 'INFERRED end view — extend the P7 primer with Klenow exo−', S.EXTENSION,
            ((primed, R.TEMPLATE), (klenow, R.CATALYST), (retained_nts, R.NUCLEOTIDES),
             (retained_buffer, R.CONDITION)), (copied,),
            source='Liu et al. Methods, Primer extension and Fig. 2c; the selected AP-facing end '
                   'is shown. Its complete geometry and the extension time after enzyme addition are open.')
    clean=cleanup(g,'ds_clean','Zymo DNAclean&concentrator5 purification',copied,copied.state)
    top=g.input('p5_top','source customP5top retains leadingG',K.OLIGO,state=reagent('P5top',P5_TOP))
    bottom=g.input('p5_bottom','source customP5bottom5-phosphate',K.OLIGO,state=reagent('P5bottom',P5_BOTTOM,mod5='phosphate'))
    p5 = g.product('p5_adapter', 'Annealed custom P5 adapter', K.ADAPTER, state=p5_adapter())
    g.react('anneal_p5', 'Anneal published P5 top and bottom strands', S.HYBRIDIZATION,
            ((top, R.TEMPLATE), (bottom, R.STRUCTURAL)), (p5,))
    lig_stock=g.input('p5_ligase','Actual25µlBlunt/TA ligase master stock,22.5µlDNA/2.5µladapter;20°C30min',K.MOLECULAR)
    lig=g.product('p5_mix_enzyme','Actual ligase component of the same prepared master stock',K.CATALYST)
    lig_buffer=g.product('p5_mix_buffer','Copresent master-stock reaction-buffer components; exact formulation unassembled',K.CONDITION)
    g.react('p5_mix_inventory','Same prepared Blunt/TA stock components; no extra independent dose',S.GENERIC,((lig_stock,R.TEMPLATE),),(lig,lig_buffer),changes_molecule=False)
    ligated=g.product('p5_ligated','source customP5-bearing DNA; full sealed geometry unassembled',K.MOLECULAR,state=ap_facing_p5_seal(clean.state, p5.state))
    g.react('ligate_p5', 'INFERRED — ligate P5 at the depicted AP-facing dA/dT contact', S.LIGATION,
            ((clean, R.TEMPLATE), (p5, R.STRUCTURAL), (lig, R.CATALYST), (lig_buffer, R.CONDITION)),
            (ligated,), geometry=AdapterLigationGeometry.known(
                'cohesive', clean.state, p5.state,
                statement='Figure 2c depicts a terminal A opposite the original AP-derived 5′ phosphate '
                          'after primer extension. Publisher Supplementary Table 1 establishes the '
                          'complementary 3′ dT on P5. A selected seal is shown. Exact installation of the A, opposite-backbone completion '
                          'and other product classes remain unresolved.'))
    bead_recovered = cleanup(g, 'p5_clean', 'Retain P5 ligation products with 1.5× AMPure XP',
                             ligated, ligated.state)
    elution = g.input('p5_elution_buffer', '10 mM Tris–HCl, pH 7.4', K.CONDITION)
    clean = g.product('p5_eluate', 'Recovered P5-bearing DNA in PCR input buffer',
                      K.MOLECULAR, state=bead_recovered.state)
    spent_beads = g.product('p5_spent_beads', 'Bead fraction after elution', K.WASTE)
    g.react('p5_elute', 'Elute recovered DNA from the cleanup beads before Q5 PCR',
            S.CLEANUP, ((bead_recovered, R.TEMPLATE), (elution, R.CONDITION)),
            (clean, spent_beads), changes_molecule=False,
            source='PMCID PMC6589398, Methods: P5 adapter ligation')
    g.discard(spent_beads, 'The eluate supplies amplification; bead carryover remains unquantified.')
    forward=g.input('pcr_forward','source library forwardPCR primer',K.OLIGO,state=reagent('ForwardPCR',PCR_FORWARD))
    reverse_state = reagent('ReversePCR', PCR_REVERSE)
    reverse_primer = Construct(next(iter(reverse_state.strands.values())).segs,
                               name='Published reverse PCR primer')
    reverse = g.input('pcr_reverse', 'Source library reverse PCR primer', K.OLIGO,
                      state=reverse_state, chemical_state=reverse_primer)
    q5stock=g.input('q5','Actual Q5HotStart high-fidelity master mix allocation; sourceamountunassigned',K.MOLECULAR)
    q5=g.product('q5_enzyme','Copresent Q5 polymerase in the actual master stock',K.CATALYST)
    q5nts=g.product('q5_nts','Copresent source master-stock dNTP component; no extra dose',K.MOLECULAR)
    q5buffer=g.product('q5_buffer','Copresent source master-stock buffer component',K.CONDITION)
    g.react('q5_inventory','Same actual Q5 master-stock components; not physical separation',S.GENERIC,((q5stock,R.TEMPLATE),),(q5,q5nts,q5buffer),changes_molecule=False)
    retained_original = Construct(clean.state.strands['sealed original'].segs,
                                   name='Selected recovered strand after P5 ligation')
    local_reverse = PrimerExtension(
        retained_original, reverse_primer,
        len(PCR_REVERSE),
        'The source reverse primer places its 3′ end on the retained P7-bottom interval. '
        'The opposite native end and complete product remain unresolved.',
    )
    reverse_daughter = local_reverse.product('Conditional reverse-primer daughter')
    forward_reference = PrimerExtension(
        reverse_daughter,
        Construct(next(iter(forward.state.strands.values())).segs, name='Published forward PCR primer'),
        len(PCR_FORWARD),
        'The full forward primer pairs on the daughter computed from the conditional '
        'reverse copy. This does not establish a second contact on the original precursor.',
    )
    paired_product = forward_reference.product('Representative product after both founding copies')
    library=g.product('library','source amplified library roles',K.LIBRARY,
                      state=APHistory('library', reverse_daughter, paired_product), inferred=True)
    g.react('pcr', 'Amplify the recovered P5-bearing DNA', S.PCR,
            ((clean, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (q5, R.CATALYST), (q5nts, R.STRUCTURAL), (q5buffer, R.CONDITION)),
            (library,), geometry=StrandPCRGeometry(
                clean.state,
                (PCRStrandContact('sealed original', reverse.id, reverse_primer,
                                  local_reverse.anneal_nt),),
                local_reverse.statement))
    g.annotate(DetailView('pcr', 'INFERRED — forward primer on the conditional daughter',
                          forward_reference.statement, state=forward_reference))
    contact_template = library.state.forward_copy
    qa_view = Scene.duplex(
        contact_template.segments,
        label='INFERRED — terminal intervals in a selected library duplex',
        unpaired=tuple(part.name + "'" for part in contact_template if part.is_role_token()),
    )
    qa=g.product('library_qa','Actual KAPA library-quantification analytical allocation; amountunassigned',K.QC,state=qa_view)
    stock=g.product('library_stock','Actual source library stock after analytical allocation',K.LIBRARY,state=library.state)
    g.react('qa_allocate','Actual quantitative QA allocation separate from production stock',S.SPLIT,((library, R.TEMPLATE),),(qa,stock))
    kapa_source = 'KAPA Library Quantification Kit for Illumina, KR0405 v9.17, September 2017, pp. 1–2 and 6–7'
    qa_kit = g.input('qa_kit', 'KAPA library quantification kit for Illumina libraries',
                     K.MOLECULAR, source=kapa_source)
    qa_polymerase = g.product('qa_polymerase', 'KAPA SYBR FAST qPCR master-mix component',
                              K.CATALYST)
    qa_primers = []
    for arm, library_order, period_order in (
        ('P5', PCR_FORWARD, il.P5[:20]),
        ('P7', PCR_REVERSE, il.P7[:21]),
    ):
        if not library_order.startswith(period_order):
            raise ValueError(f'The snAP-seq {arm} amplification primer no longer carries the KAPA target')
        qa_primers.append(g.product('qa_' + arm.lower(), 'KAPA ' + arm + ' quantification primer',
                                    K.OLIGO, state=Construct([Segment('KAPA ' + arm, period_order, inferred=True)]),
                                    inferred=True, source=kapa_source))
    standard_mix = g.product('qa_standard_mix', 'KAPA reagents allocated to separate standard wells',
                             K.MOLECULAR, source=kapa_source, inferred=True)
    g.react('qa_kit_inventory', 'Identify KAPA components for sample and standard wells',
            S.GENERIC, ((qa_kit, R.TEMPLATE),), (*qa_primers, qa_polymerase, standard_mix),
            changes_molecule=False, source=kapa_source)
    assayed = g.product('qa_amplified_material', 'Analytical qPCR mixture', K.QC)
    signal = g.product('qa_signal', 'Measured signal from the analytical library wells', K.QC)
    standards = g.input('qa_standards', 'Reference kit DNA standards for separate qPCR wells',
                        K.MOLECULAR, source=kapa_source, inferred=True)
    curve = g.product('qa_standard_curve', 'Reference standard curve', K.CONDITION,
                      inferred=True)
    g.react('calibrate_library_quantification', 'INFERRED — establish the reference standard curve',
            S.GENERIC, ((standards,R.TEMPLATE), (standard_mix,R.STRUCTURAL)),
            (curve,), changes_molecule=False, source=kapa_source)
    analytical_geometry = StrandPCRGeometry(
        qa.state,
        (PCRStrandContact('bottom', qa_primers[0].id, qa_primers[0].state, len(il.P5[:20])),
         PCRStrandContact('top', qa_primers[1].id, qa_primers[1].state, len(il.P7[:21]))),
        'Both period KAPA primer termini contact the library ends derived from the printed '
        'amplification orders. The exact study assay kit revision and full library population remain open.',
    )
    g.react('library_quantify', 'INFERRED — period KAPA contacts on the separate qPCR aliquot',
            S.PCR, ((qa, R.TEMPLATE), (qa_primers[0], R.STRUCTURAL),
                    (qa_primers[1], R.STRUCTURAL), (qa_polymerase, R.CATALYST)), (assayed, signal),
            geometry=analytical_geometry, source=kapa_source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Analytical material is separate from the sequenced stock.'))
    measured = g.product('qa_result', 'Calibrated analytical library quantification', K.QC,
                         inferred=True)
    g.react('interpret_library_quantification', 'INFERRED — compare the sample signal with the reference curve',
            S.GENERIC, ((signal,R.TEMPLATE), (curve,R.CONDITION)), (measured,),
            changes_molecule=False, source=kapa_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical measurement outside loading stock.'))
    g.declare_reviewed_scope((standards.id, 'calibrate_library_quantification',
                              'interpret_library_quantification'), kapa_source)
    acquisition_source = ('Associated manuscript PMC6589398, P5 adapter ligation Methods; '
                          'E-MTAB-7152 and ENA PRJEB28471 for ERR2777659–ERR2777662; '
                          'exact ENA and NCBI ERR2777659 Lib141 run records')
    nextseq = g.input('nextseq', 'Illumina NextSeq 500', K.CONDITION, source=acquisition_source)
    loading = g.product('library_loading', 'Selected HeLa library submitted for NextSeq 500 sequencing',
                        K.LIBRARY, state=stock.state)
    g.react('submit_library', 'Submit the quantified library for NextSeq 500 sequencing',
            S.GENERIC, ((stock, R.TEMPLATE), (nextseq, R.CONDITION)), (loading,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((nextseq.id, 'submit_library', loading.id), acquisition_source)
    g.sequence(loading, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=tuple(
            DepositedReadLayout(
                run, (('Read 1', 75), ('Read 2', 75)),
                HELA_RUN_STATS if run == 'ERR2777659' else
                'https://www.ebi.ac.uk/biostudies/files/E-MTAB-7152/E-MTAB-7152.sdrf.txt',
            )
            for run in ('ERR2777659', 'ERR2777660', 'ERR2777661', 'ERR2777662')
        ),
        read_uses={
            'Read 1': 'Trim 3′ adapters, exclude reads shorter than 15 bases after trimming '
                      'and reads with residual 5′ P7 prefixes, then split filtered R1 alignments '
                      'by strand for the genomic AP-site tracks',
            'Read 2': 'Acquire with Read 1; the published strand-specific genomic tracks select Read 1',
        },
        limitation='ArrayExpress E-MTAB-7152 and ENA PRJEB28471 identify the four HeLa '
                   'control-siRNA enrichments as ERR2777659–ERR2777662 on a NextSeq 500. '
                   'The reported 150-base spot with the second read starting at base 76 '
                   'establishes the deposited 75-base mate lengths. Instrument cycle masks, '
                   'loading allocation, complete primer sites and physical index acquisition remain unresolved.'))
    g.declare_reviewed_scope(('dna','hips','hips_tag','hips_clean_condition','hips_clean_step','click','biotinylate','click_clean_condition','click_clean_step','kit','kit_buffer','kit_prepare','p7_adapter','p7_ligation','ligate_p7','sap','dephosphorylate','p7_clean_condition','p7_clean_step','first_raw','first_wash_buffer','first_wash','first_blocker','first_capture','first_capture_condition','first_capture_washes_condition','first_capture_washes_step','cold_naoh','cold_release','cold_alkali_wash_condition','cold_alkali_wash_step','cold_washes_condition','cold_washes_step','hot_naoh','hot_release','tris','quench','second_raw','second_wash_buffer','second_wash','second_blocker','prepare_negative','negative_selection','p7_primer','prime_p7','klenow','copy','ds_clean_condition','ds_clean_step','p5_top','p5_bottom','anneal_p5','p5_ligase','ligate_p5','p5_clean_condition','p5_clean_step','p5_elution_buffer','p5_elute','pcr_forward','pcr_reverse','q5','pcr'),g.authority)
    g.declare_reviewed_scope(('hips_buffer','thpta','biotin_azide','click_condition','extension_nts','extension_buffer','p5_mix_inventory','p5_mix_enzyme','p5_mix_buffer','q5_inventory','q5_enzyme','q5_nts','q5_buffer','qa_allocate','library_qa','library_stock','qa_kit','qa_kit_inventory','library_quantify','qa_amplified_material','qa_result'),g.authority)
    g.add_source_item(SourceItem(
        'published_procedure', 'Version-of-record human workflow',
        'The associated manuscript and published supplement support the selected human route. '
        'The publisher landing page confirms E-MTAB-7152 and exposes the supplement, '
        'which refers back to the article Methods for the full selected preparation. '
        'The version-of-record procedural text remains unverified.'))
    g.add_source_item(SourceItem(
        'historical_ultra_ii_assembly', 'Historical Ultra II stock and occupied library contacts',
        'The local adapter and copying views do not establish native kit revision, actual '
        'stock-wide strand assembly or occupied amplification sites.'))
    g.add_source_item(SourceItem(
        'native_run_mask', 'Native read and index acquisition configuration',
        'The matched E-MTAB-7152 deposit identifies the selected samples and two 75-base mates. '
        'Programmed cycles, loading and index acquisition remain unassigned.'))
    return g

def selftest():
    import re
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();source=Source(sources_root()/HERE.parent.name/'s41557-019-0279-9_41557_2019_279_MOESM1_ESM.pdf.txt','PublisherSI Table1 oligos')
    if have(c,source):
        text=re.sub(r'\s+','',source.path.read_text())
        for name,seq in [('P7top',P7_TOP),('P5top-leadingG',P5_TOP),('P5bottom',P5_BOTTOM),('ForwardPCR',PCR_FORWARD),('ReversePCR',PCR_REVERSE)]:c(name+' source transcription',seq in text)
        c('P7bottom6-base index and terminalC3 preserved',P7_CORE+'-NNNNNN-'+revcomp(il.P7)+'spacerC3' in text)
    g=protocol_graph();c('Negative selection keeps source supernatant',g.steps['ss_clean_step'].inputs[0].material,'supernatant')
    c('Extension receives dNTPs and buffer from the once-primed reaction',
      (g.steps['copy'].inputs[2].material, g.steps['copy'].inputs[3].material,
       g.producer_of('p7_primed_nts').inputs[0].material,
       g.producer_of('p7_primed_buffer').inputs[0].material),
      ('p7_primed_nts', 'p7_primed_buffer', 'p7_primed_mix', 'p7_primed_mix'))
    recovered_copy = g.materials['ds_clean'].state
    c('P5 is supplied at ligation, after the recovered copy',
      (tuple(recovered_copy.strands), g.steps['ligate_p5'].geometry.scenes[0] is recovered_copy),
      (('copy', 'original'), True))
    c('Cold and hot alkali fractions are separate',g.steps['hot_release'].inputs[0].material,'cold_washes')
    c('Source incomplete geometry blocks finished publication',bool(g.publication_problems()))
    c('Private page lacks finished marker','data-protocol-complete=' not in render_page())
    c('HIPS is a molecular reactant',g.materials['hips'].kind,K.MOLECULAR)
    c('CuAAC catalyst is separate from azide reagent',g.materials['click'].kind,K.CATALYST)
    c('Prepared Q5 nucleotide component provenance',g.producer_of('q5_nts').id,'q5_inventory')
    representative = g.materials['library_stock'].state.representative_copy
    c('Recovered library retains the conditional reverse-primer copy',
      representative.segments[0].top, PCR_REVERSE)
    boundary = g.materials['ds_clean'].state.strands['original'].segs[0]
    c('The first genomic base after AP cleavage persists through the P5 seal and PCR',
      (g.materials['p5_ligated'].state.strands['sealed original'].segs[3] is boundary,
       any(boundary.name in part.name for part in g.materials['library_stock'].state.forward_copy)),
      (True, True))
    c('Actual KAPA fraction terminates as QC',g.terminals['qa_result'].disposition,Disposition.QC)
    c.report(exit_on_fail=True)
