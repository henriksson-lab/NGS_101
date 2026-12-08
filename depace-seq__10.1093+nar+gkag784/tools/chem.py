"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, complement_segments, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry
from page import head, info
import illumina as il
RHP5_SEQUENCE=il.TRUSEQ_READ2[2:]
P5_BOTTOM = "GATCGGAAGAGCACACGTCTGAACTCCAGTC"
ND607_URL = "https://cellagentech.com/content/product_files/Vazyme/ND607_VAHTS_Universal_Library_Prep-Kit_V3.pdf"
ND607_SCOPE = "Vazyme ND607 manufacturer manual, Fig. 2 and Standard Protocol step 1; study revision unverified"
PAB_FRAGMENT = Construct([Segment("PAB-treated genomic fragment (symbolic interval)",
                                  "X" * 24, placeholder=True)], name="Selected reworked genomic fragment")
PAB_ENDS = repair_and_dA_tail(PAB_FRAGMENT, inferred=True)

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
    from seqprimers import read_spec, read_spec_table
    g = protocol_graph()
    plan = g.sequencing['l_library']
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             '<h2>Sequencing readout</h2>',
             read_spec_table((
                 read_spec('Read 1', plan.read_lengths['Read 1'], 'Cleavage-proximal alignment for the genomic AP-site call', 'include'),
                 read_spec('Read 2', plan.read_lengths['Read 2'], 'Second acquired mate', 'not_used'),
             ), 'The genomic AP-site caller uses filtered Read 1 from each library. '
                'Acquisition is paired on HiSeq 2000 or DNBSEQ-T7. The sample-specific platform remains open.'),
             info(READOUT),
             info('The Methods define forward alignments by the orientation of Read 1. '
                  'The <a href="https://doi.org/10.5281/zenodo.21493391">deposited v2 script</a> '
                  'selects its forward group by the mate-reverse flag. The diagram follows the '
                  'Methods for the coordinate interpretation. The effect of that filter difference '
                  'on the reported calls remains open.'),
             panel(g.materials['l_library'].state.rows(),
                   caption='Left library recovered from the alkaline eluate. Index roles are known; '
                           'their native contacts remain unassigned.'),
             panel(g.materials['r_library'].state.rows(),
                   caption='Right library recovered from the residual pellet. The native '
                           'cleavage-proximal adapter junction remains unresolved.'),
             '<h2>Release Left DNA and add its terminal adapter</h2>',
             workflow_panel(workflow_from_protocol_graph(g, 'left', stop_steps={'capture'})),
             workflow_panel(workflow_from_protocol_graph(g, 'l_p7_product',
                                                         stop_steps={'l_denature'})),
             '<h2>Right extension from the residual pellet</h2>',
             workflow_panel(workflow_from_protocol_graph(g, 'r_extended', stop_steps={'l_release'})),
             '<details><summary>Full Left and Right preparations and oligo orders</summary>',
             info('Private incomplete model. ' + CAVEAT),
             info(f'<a href="{ND607_URL}">Vazyme ND607 manual</a>. {ND607_SCOPE}.')]
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend(['</details>', '</main>'])
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every physical DNA output has a declared downstream operation or terminal', not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('R release consumes residual pellet after L rather than an independent aliquot',g.steps['r_pellet_wash_step'].inputs[0].material=='residual_pellet')
    c('RNaseH2/Q5 remnants remain molecular until column cleanup', all(g.materials[mid].kind is not K.WASTE for mid in g.steps['r_activation_extension'].outputs))
    c('L/R amplified libraries remain separate physical outputs', 'l_library' in g.terminals and 'r_library' in g.terminals)
    rh=g.materials['rhp5'];base=''.join(seg.top for seg in rh.state.strands['rhp5'].segs)
    c('rhP5 physicalnucleotides preserve actual riboguanosine',base,rhp5_chemistry()['sequence'])
    from checks import Source,have
    from storage import sources_root
    import re
    source=Source(sources_root()/HERE.parent.name/'nar_gkag784_PMC13443447.xml.txt','Published main106 wholemodifiedrhP5')
    if have(c,source):
        match=re.search(r'5′NH2C6-([ACGT]+)/rG/([ACGT]+)-3′C3 Spacer',source.path.read_text())
        c('Original modifiedrhP5 ordering located',match is not None,True)
        if match:
            c('Whole modeled rhP5 matches source including riboG',base,match.group(1)+'G'+match.group(2))
            c('RNA sugar coordinate follows original rG position',rh.chemical_state['sugar_blocks'][1]['start'],len(match.group(1)))
    c.report()

PAGE_FILE='depace-seq.html'
TITLE='DEPACE-seq'
NOTES='01_depace-seq.html'
SOURCE='<a href="https://doi.org/10.1093/nar/gkag784">Defining article</a>; Published main Methods94–120; SI Adapter preparationp7, genomic control validationpp13–14, rendered TableS1pp17–18. Conditional cleavage chemistry from <a href="https://doi.org/10.1186/1472-6750-11-80">Dobosy et al., Figure 1</a>.'
CAVEAT='INFERRED — ND607 end preparation and the printed adapters support the selected P5 junction. The local rhP5 alignment and products after a compatible RNase H2 cut are shown. Actual occupancy and cleavage on the R-library preparation remain open. Selected published main genomic route. PAB conjugates AP sites; cleavage does not remove fragments from the tube. SI control experiments use NEB/NextSeq conditions and do not replace main VAHTS/HiSeq-or-DNBSEQ recipe. Left/right release identity and exact adduct-bearing end geometry require further assembly; no ideal molecular partition assumed.'
READOUT = ('The AP coordinate is inferred from the reference base adjacent to the cleavage-proximal '
           'Read 1 alignment boundary. The analysis pairs Left-forward with Right-reverse alignments for negative-strand '
           'AP calls and Left-reverse with Right-forward for positive-strand calls. '
           'One-library putative calls have a separate analysis path.')
PREVIEWS=(("L-library route","l_library"),("Sequential residual-pellet R-library route","r_library"))

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    current=g.input('dna','source genomic DNA for selected main route; genomic bases unassigned',K.MOLECULAR,state=molecule('source DNA',(role('genomic DNA; coordinates and sequence unassigned'),)),primary=True)
    reagent=g.input('shear_reagent','Sonicate genomicDNA200–500bp',K.CONDITION)
    product=g.product('shear_product','Sonicate genomicDNA200–500bp',K.MOLECULAR,state=molecule('source product classes',(role('fragmented genomicDNA with AP sites at unassigned positions'),)))
    g.react('shear','Sonicate genomicDNA200–500bp',S.FRAGMENTATION,((current,R.TEMPLATE),(reagent,R.CONDITION)),(product,))
    current=product
    reagent=g.input('label_reagent','Source2mMPAB molecular AP-site conjugation reagent; occupancyunassigned',K.MOLECULAR)
    label_conditions=g.input('label_conditions','Source4xPBS overnight20-25C; no reactionyieldassumption',K.CONDITION)
    product=g.product('label_product','PAB2mM4xPBS overnight room temperature',K.MOLECULAR,state=molecule('source product classes',(role('PAB-AP covalent conjugates on DNA plus unlabelled/background DNA'),)))
    g.react('label','PAB2mM4xPBS overnight room temperature',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(reagent,R.STRUCTURAL),(label_conditions,R.CONDITION)),(product,))
    current=product
    current=cleanup(g,'label_clean_product','Source Zymo-Spin cleanup after PAB',current,molecule('recovered DNA',(role('recovered PAB-conjugated and background DNA'),)))
    kit = g.input('end_repair_kit', 'VAHTS ND607 v3 End Prep Mix 4',
                  K.CATALYST, source=ND607_SCOPE, inferred=True)
    prepared = g.product('prepared', 'PAB-treated input after end repair and dA tailing',
                         K.MOLECULAR, state=dA_tailed_scene(PAB_ENDS, label="Selected prepared fragment"),
                         inferred=True)
    g.react('end_repair', 'INFERRED — repair, 5′-phosphorylate, and dA-tail genomic DNA',
            S.END_REPAIR, ((current, R.TEMPLATE), (kit, R.CATALYST)), (prepared,), source=ND607_SCOPE,
            reason='The manual supports the selected end geometry. AP-site location, repair of actual '
                   'individual molecules, and reaction-level product distribution remain open.')
    current = source_ligation(g, 'p5', 'INFERRED — attach custom P5 at 20 °C for 3 h as reported',
                             prepared, p5_scene())
    current=cleanup(g,'p5_cleanup','Main1xVAHTS DNA Clean Beads after P5 ligation',current,current.state)
    cleavage_source = 'Published DEPACE-seq Methods, PMC13443447, Endonuclease IV treatment'
    reagent=g.input('cleave_reagent','Source Endonuclease IV',K.CATALYST,source=cleavage_source)
    cleavage_buffer=g.input('cleavage_buffer','Endonuclease IV reaction buffer, 1× final',
                            K.CONDITION,source=cleavage_source)
    product=g.product('cleave_product','EndoIV37C30min at source PAB-labelled sites',K.MOLECULAR,state=molecule('source product classes',(role('source free3′OH cleavage class and corresponding PAB-associated end fragments, complementary DNA and possible uncleaved DNA; all retained'),)))
    g.react('cleave','Endonuclease IV cleavage at PAB-labelled sites',
            S.DIGESTION,((current,R.TEMPLATE),(reagent,R.CATALYST),(cleavage_buffer,R.CONDITION)),
            (product,),source=cleavage_source)
    g.declare_reviewed_scope((cleavage_buffer.id,),cleavage_source)
    current=product
    current=cleanup(g,'cleave_clean_product','Source Zymo-Spin cleanup after EndoIV',current,molecule('recovered DNA',(role('recovered cleaved/uncleaved DNA population; fragment recovery unquantified'),)))
    reagent=g.input('capture_reagent','Prewashed streptavidin beads, binding buffer and six source washes',K.SELECTION)
    blocker=g.input('capture_blocker','Source2ugpoly dI:dC DNAblocker contribution; boundcarryoverunquantified',K.MOLECULAR)
    product=g.product('captured','Prewashed streptavidin beads, binding buffer and six source washes',K.MOLECULAR,state=molecule('source product classes',(role('captured biotin-associated DNA complexes and possible blocker/background carryover'),)))
    other=g.product('capture_other','physically separated source flowthrough/washes; partition unquantified',K.WASTE)
    g.react('capture','Prewashed streptavidin beads, binding buffer and six source washes',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(reagent,R.SELECTION),(blocker,R.STRUCTURAL)),(product,other))
    g.discard(other,'Actual source isolation/washes; no perfect specificity asserted.')
    current=product
    alkali=g.input('alkali','100mMNaOH roomtemperature5min; source magnetic separation',K.CONDITION)
    left=g.product('left','L-source supernatant after alkaline release',K.MOLECULAR,state=downstream_state('source L-eluate DNA; exact cleavage-side strand/end identity unassembled'))
    pellet=g.product('residual_pellet','residual bead-associated DNA after L release',K.MOLECULAR,state=downstream_state('source residual biotin-associated DNA; possible residual complementary/background DNA'))
    g.react('l_release','Sequential L-release: alkaline denaturation then collect supernatant; retain residual pellet for R',S.STRAND_SEPARATION,((current,R.TEMPLATE),(alkali,R.CONDITION)),(left,pellet))
    l_source = 'Published DEPACE-seq L-library Methods, PMC13443447 line 104'
    acid = g.input('l_neutralization_acid', 'HCl for neutralizing the collected alkaline eluate',
                   K.CONDITION, source=l_source)
    neutralized = g.product('l_neutralized', 'Neutralized L eluate before column purification',
                            K.MOLECULAR, state=left.state, source=l_source)
    g.react('l_neutralize', 'Neutralize the collected L eluate with HCl', S.QUENCHING,
            ((left,R.TEMPLATE),(acid,R.CONDITION)), (neutralized,), source=l_source)
    left = cleanup(g, 'l_column_recovery', 'Recover neutralized L DNA on a Zymo-Spin IC column',
                   neutralized, neutralized.state)
    g.declare_reviewed_scope((
        acid.id, 'l_neutralize', 'l_column_recovery_condition', 'l_column_recovery_step',
    ), l_source)
    heat=g.input('l_heat_condition','95C5min then immediate ice',K.CONDITION)
    denatured=g.product('l_denatured','denatured L-eluate DNA',K.MOLECULAR,state=left.state)
    g.react('l_denature','Denature L DNA before customP7 ligation',S.THERMAL_TREATMENT,((left,R.TEMPLATE),(heat,R.CONDITION)),(denatured,))
    left=source_ligation(g,'l_p7','L-P7 Instant Sticky-End ligase25Covernight',denatured,p7_scene())
    left=cleanup(g,'l_ligation_cleanup','Main1xVAHTS DNA Clean Beads after L ligation',left,left.state)
    left=source_pcr(g,'l_pcr','Main VAHTSHiFi/i5/i7PCR15cycles',left)
    selected_left = cleanup(g, 'l_size_selected', 'Size-select L amplicons with VAHTS DNA Clean Beads',
                            left, left.state)
    qc = g.product('l_qubit_aliquot', 'L library aliquot for Qubit concentration measurement', K.QC)
    left = g.product('l_library', 'L library retained for sequencing', K.LIBRARY,
                     state=selected_left.state)
    g.react('l_qubit_allocation', 'Allocate L library material for the Qubit measurement',
            S.SPLIT, ((selected_left, R.TEMPLATE),), (qc, left))
    qubit = g.input('l_qubit_3', 'Qubit 3.0 fluorometer (Thermo Fisher Scientific)',
                    K.CONDITION, source=l_source)
    concentration = g.product('l_concentration', 'Measured L library concentration', K.QC)
    g.react('l_measure_concentration', 'Determine L library concentration', S.GENERIC,
            ((qc, R.TEMPLATE), (qubit, R.CONDITION)), (concentration,),
            changes_molecule=False, source=l_source)
    g.mark_terminal(Terminal(concentration.id, Disposition.QC,
                             'Analytical material outside the retained L library.'))
    washed=cleanup(g,'r_pellet_wash','Residual pellet1xBufferI wash after L release',pellet,pellet.state)
    formamide=g.input('formamide','95%formamide10mMEDTA90C3min; magnetic separation',K.CONDITION)
    right=g.product('r_eluted','R-source formamide-eluted DNA',K.MOLECULAR,state=downstream_state('source R-eluate DNA; tagged-end/adduct partition unassembled'))
    residual=g.product('final_pellet','residual bead-associated material after R elution',K.MOLECULAR,state=downstream_state('possible residual DNA/blocker/adduct material; final disposal not source-resolved'))
    g.react('r_release','Formamide release from residual pellet after L',S.STRAND_SEPARATION,((washed,R.TEMPLATE),(formamide,R.CONDITION)),(right,residual))
    g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Do not assume complete elution or disposal of residual material.'))
    right=cleanup(g,'r_elution_cleanup','Recover the formamide eluate on a Zymo-Spin IC column',right,right.state)
    primer=g.input('rhp5','source5amine/rG/3C3 blocked rhP5',K.OLIGO,state=rhp5_scene(),chemical_state=rhp5_chemistry())
    activation_source = 'Published DEPACE R-library Methods, PMC13443447, primer extension'
    rnase_h2 = g.input('r_extension_enzymes', 'Thermostable RNase H2 activation catalyst',
                       K.CATALYST, source=activation_source)
    q5 = g.input('r_q5_extension', 'Q5 High-Fidelity polymerase in the same reaction tube',
                 K.CATALYST, source=activation_source)
    program = g.input('r_extension_program', 'Shared Q5 buffer and R-extension thermal program',
                      K.CONDITION, source=activation_source)
    activated_view = rhp5_activation_products(primer.state)
    activated_view.strand('co-carried template', right.state.strands['s0'].segs,
                          label='Formamide-recovered R template; occupied register unresolved')
    activated = g.product('r_activation_mixture', 'Conditional activated primer complexes with remnants',
                          K.MOLECULAR, state=activated_view, inferred=True)
    g.react('r_activate', 'INFERRED — activate compatible rhP5 complexes in the shared reaction',
            S.DIGESTION, ((right, R.TEMPLATE), (primer, R.STRUCTURAL),
                          (rnase_h2, R.CATALYST), (program, R.CONDITION)),
            (activated,), source=activation_source)
    extension_nt = g.input('r_extension_dntps', 'Source R-extension dNTPs; per-base or total convention unassigned',
                           K.MOLECULAR, source=activation_source)
    extension_view = Scene()
    prefix = activated.state.strands['activated primer']
    extension_view.strand('s0', [*prefix.segs, role('R extension interval; extent unassigned', inferred=True)],
                          label='INFERRED — activated rhP5 extension subclass', mod5=prefix.mod5)
    extension_view.strand('template and remnants', right.state.strands['s0'].segs,
                          label='Unextended R template and possible reaction companions')
    extension_view.note('s0', 'The source does not establish a native occupied rhP5 or terminal P7 contact.')
    extension = g.product('r_extended', 'R-extension mixture with cleaved primer remnants',
                          K.MOLECULAR, state=extension_view, inferred=True)
    g.react('r_activation_extension', 'Extend activated primer complexes with Q5 in the same tube',
            S.EXTENSION, ((activated, R.TEMPLATE), (q5, R.CATALYST),
                          (extension_nt, R.STRUCTURAL), (program, R.CONDITION)),
            (extension,), source=activation_source)
    g.declare_reviewed_scope(('r_activate', q5.id, program.id), activation_source)
    right=cleanup(g,'r_extension_cleanup','Recover R-extension DNA on a Zymo-Spin IC column after extension',
                  extension,extension.state)
    g.declare_reviewed_scope((
        'r_elution_cleanup_condition', 'r_elution_cleanup_step',
        'r_extension_cleanup_condition', 'r_extension_cleanup_step',
    ), 'Published R-library Methods, PMC13443447 PDF lines 316–340.')
    right=source_ligation(g,'r_p7','R-P7 Instant Sticky-End ligase25Covernight',right,p7_scene())
    right=cleanup(g,'r_ligation_cleanup','Main1xVAHTS DNA Clean Beads after R ligation',right,right.state)
    right=source_pcr(g,'r_pcr','Main R-PCR15cycles followsLcyclingprogram; exactRformulationunassigned',
                     right, product_id='r_library')
    for library in (left, right):
        g.sequence(library, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={'Read 1': 'include', 'Read 2': 'not_used'},
            limitation='Main Methods reports paired-end 150 bp on HiSeq 2000 or DNBSEQ-T7. '
                       'The genomic AP-site caller uses only filtered Read 1 alignments. '
                       'The platform allocation, primer landing and index acquisition remain open.'))
    g.declare_reviewed_scope(('dna','shear_reagent','shear','label_reagent','label_conditions','label','end_repair_kit','end_repair','capture_reagent','capture_blocker','capture','rhp5','r_extension_enzymes','r_extension_dntps','r_activation_extension'),SOURCE)
    g.declare_reviewed_scope((
        'l_size_selected_condition', 'l_size_selected_step', 'l_qubit_allocation',
        'l_library', 'r_library', 'l_qubit_3', 'l_measure_concentration',
    ), 'Published Methods, L-library, R-library and Sequencing.')
    g.declare_reviewed_scope(
        ('label_clean_product_condition', 'label_clean_product_step'),
        'Published DEPACE-seq Fragmentation of genomic DNA and PAB-treatment, PMC13443447 line 94.')
    g.declare_reviewed_scope(
        ('p5_ligase', 'p5', 'p5_cleanup_condition', 'p5_cleanup_step'),
        'Published DEPACE-seq P5-ligation Methods, PMC13443447 line 96; catalyst stock unassigned.')
    g.declare_reviewed_scope(
        ('cleave_reagent', 'cleave', 'cleave_clean_product_condition', 'cleave_clean_product_step'),
        'Published DEPACE-seq Endonuclease IV treatment, PMC13443447 line 98.')
    g.declare_reviewed_scope(
        ('alkali', 'l_release', 'l_heat_condition', 'l_denature',
         'l_ligation_cleanup_condition', 'l_ligation_cleanup_step',
         'l_pcr_forward', 'l_pcr_reverse', 'l_pcr_supplies', 'l_pcr_inventory', 'l_pcr'),
        l_source)
    g.declare_reviewed_scope(
        ('r_pellet_wash_condition', 'r_pellet_wash_step', 'formamide', 'r_release',
         'r_ligation_cleanup_condition', 'r_ligation_cleanup_step',
         'r_pcr_forward', 'r_pcr_reverse', 'r_pcr_supplies', 'r_pcr_inventory', 'r_pcr'),
        'Published DEPACE-seq R-library Methods, PMC13443447 line 106; R-PCR program only.')
    g.add_source_item(SourceItem(
        'native_terminal_assembly', 'Native P5, P7 and rhP5 molecular occupancy',
        'The original specifies custom oligos and the ND607 kit family. The selected kit '
        'revision, occupied adapter and activation register, and complete native assembly remain open.'))
    g.add_source_item(SourceItem(
        'capture_strand_partition', 'Native strand and end partition at L and R elution',
        'The original establishes sequential collection of the alkaline eluate and residual '
        'bead-associated formamide eluate. Precise molecular assignment and carryover between '
        'the two populations remain unresolved.'))
    g.add_source_item(SourceItem(
        'native_read_geometry', 'Native selected-platform read and index geometry',
        'The Methods describe acquisition platform alternatives. Exact sample allocation, '
        'occupied read primers and index acquisition remain open.'))
    return g

def downstream_state(label):
    return mixture(('source-derived DNA',(role(label),)),('possible carryover',(role('background DNA, residual templates and reaction components; exact recovery unquantified'),)))

def source_ligation(g,ident,label,template,adapter):
    p7 = ident != 'p5'
    donor=g.input(ident+'_adapter','Custom P7 adapter' if p7 else 'Custom P5 adapter',
                  K.ADAPTER,state=adapter,chemical_state=p7_chemistry() if p7 else
                  {'scope':'Source P5 modified strand inventory; complete junction unassembled'})
    if p7:
        source = 'Published DEPACE-seq dual-elution Methods, PMC13443447 lines 104–106'
        ligase_label = 'NEB Instant Sticky-End Ligase Master Mix (M0370L)'
    else:
        source = 'Published DEPACE-seq P5-ligation Methods, PMC13443447 line 96'
        ligase_label = 'P5 ligation catalyst; specific stock unassigned'
    ligase=g.input(ident+'_ligase',ligase_label,K.CATALYST,source=source)
    g.declare_reviewed_scope((donor.id,), SOURCE + " Supplementary Information, adapter preparation and Table S1")
    if ident == "p5":
        state = p5_joined_view(template.state, donor.state)
        geometry = AdapterLigationGeometry.known(
            "cohesive", template.state, donor.state,
            statement="The prepared DNA has 5′ phosphates and 3′ dA overhangs. The printed "
                      "P5 duplex exposes a complementary dT and has a 5′-phosphorylated partner. "
                      "The diagram shows one compatible junction.")
    else:
        recipient = ('Denatured, column-recovered L eluate' if ident == 'l_p7'
                     else 'Column-recovered R primer-extension preparation')
        state = mixture(
            ('source adapter-ligated DNA', template.state.strands['s0'].segs),
            ('possible unchanged recipient', template.state.strands['s0'].segs),
            ('other reaction material', (role('Possible free P7 adapter and other reagents'),)),
        )
        state.note('s0',
                   'The carried recipient interval belongs to the ligation-product class. '
                   'The attached P7 strand and position remain unassigned.')
        geometry = AdapterLigationGeometry.unavailable(
            recipient + ' receives the separately prepared P7 adapter. '
            'The fixed P7 interval pairs in the supplied adapter. Its occupied degenerate '
            'register, the substrate end and the sealed junction remain unresolved.',
            template.state, donor.state)
    out = g.product(ident + '_product', label, K.MOLECULAR, state=state,
                    inferred=ident == "p5")
    g.react(ident, label, S.LIGATION, ((template, R.TEMPLATE), (donor, R.STRUCTURAL),
                                       (ligase, R.CATALYST)), (out,), geometry=geometry, source=source)
    if p7:
        g.declare_reviewed_scope((ligase.id, ident), source)
        g.annotate(DetailView(
            ident, 'Fixed P7 duplex interval and degenerate donor window',
            'Supplementary Table S1 fixes the adapter stem and terminal modifications. '
            'The degenerate window is shown free because neither the matching recipient '
            'sequence nor the ligated register is assigned.',
            state=donor.state))
    return out

def source_pcr(g,ident,label,template,*,product_id=None):
    left_library = ident == "l_pcr"
    primer_names = ("2.5 µL Vazyme i5", "2.5 µL Vazyme i7") if left_library else (
        "R-library first primer role", "R-library second primer role")
    intervals = (
        tuple(role(f'{index} sample index member; order unassigned',
                   molecular_feature=feature(f'depace.left.{index}', 'sample_index', 'unknown'))
              for index in ('i5', 'i7'))
        if left_library else (role('exact study primer unassigned'),) * 2
    )
    forward, reverse = (
        g.input(ident + "_" + direction, name + "; exact ordered member unassigned",
                K.OLIGO, state=molecule(name, (interval,)))
        for direction, name, interval in zip(("forward", "reverse"), primer_names, intervals)
    )
    setting_source = 'Published DEPACE-seq Methods, PMC13443447 lines 104 and 106'
    mix_label = ('25 µL VAHTS HiFi Amplification Mix (ND607)' if left_library else
                 'R-library PCR supplies; formulation and dose unassigned')
    supplies = g.input(ident + '_supplies', mix_label, K.MOLECULAR, source=setting_source)
    polymerase = g.product(ident + '_enzyme', 'Catalyst in these PCR supplies', K.CATALYST)
    nts = g.product(ident + '_nts', 'Nucleotides from the same PCR supplies', K.MOLECULAR)
    g.react(ident + '_inventory', 'Identify the co-present PCR supply components',
            S.GENERIC, ((supplies, R.TEMPLATE),), (polymerase, nts),
            changes_molecule=False, source=setting_source)
    program = g.input(ident + '_program', '95 °C for 3 min; 15 cycles of 98 °C for 20 s, '
                      '60 °C for 15 s and 72 °C for 30 s; 72 °C for 5 min',
                      K.CONDITION, source=setting_source)
    g.declare_reviewed_scope((program.id,), setting_source)
    amp_state = downstream_state('Source amplicon library with unassigned primer sites')
    if left_library:
        for index, interval in zip(('i5', 'i7'), intervals):
            amp_state.strand(f'L-library {index} region', (interval,),
                             label='Index role in the selected daughter; position unassigned')
    amp_state.strand('possible original PCR template',
                     template.state.strands['s0'].segs,
                     label='Pre-PCR recipient interval carried into reaction; recovery unassigned')
    out = g.product(product_id or ident + '_product', label, K.LIBRARY, state=amp_state)
    g.react(ident, label, S.PCR,
            ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (nts, R.STRUCTURAL), (program, R.CONDITION)),
            (out,), geometry=PCRGeometry.unavailable(
                template.state, reason='The L Methods identify Vazyme i5/i7 roles without exact '
                'orders. The R Methods carry over the L thermal program. Native occupied '
                'contacts and the actual R primer formulation remain unresolved.'),
            source=setting_source)
    return out

def p7_scene():
    bottom_fixed = "CTACACGACGCTCTTCCGATCT"
    top = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCG"
    stem_length = len(bottom_fixed)
    sc = Scene()
    sc.strand("top", [
        Segment("P7 fixed paired interval", top[:stem_length], inferred=True),
        Segment("P7 top continuation", top[stem_length:]),
    ], label="P7 adapter top", mod5="phosphate", mod3="C3 spacer")
    sc.anneal("bottom", [
        Segment("P7 bottom fixed", bottom_fixed, inferred=True),
        Segment("six-base degenerate ligation window", "NNNNNN", placeholder=True),
    ], to="top", pair=("P7 bottom fixed", "P7 fixed paired interval"),
       unpaired=("six-base degenerate ligation window",),
       label="P7 adapter bottom", mod5="C3 spacer",
       mod3="C6 amino; source phosphorothioate between final two Ns")
    sc.note("bottom", "Only the fixed complementary interval is paired here. The occupied "
            "degenerate register and substrate junction remain unresolved.")
    return sc


def rhp5_scene():
    sc=Scene()
    sc.strand('rhp5',[Segment('rhP5DNAbody',RHP5_SEQUENCE[:-5]),Segment('source riboguanosine','G',note='Source/rG/ sugar isRNA; structuredsugarblocks retained oninputchemistry'),Segment('rhP5DNAtail',RHP5_SEQUENCE[-4:])],label='source rhP5',mod5='C6 amino',mod3='C3 spacer')
    return sc

def rhp5_contact_scene():
    """Conditional contact to the printed P5 bottom before rhP5 activation."""
    template = p5_scene().strands['bottom'].segs[0]
    scene = Scene()
    scene.strand('rhp5', (
        Segment('rhP5 DNA prefix', RHP5_SEQUENCE[:-5], inferred=True),
        Segment('rhP5 ribo-G', RHP5_SEQUENCE[-5], inferred=True),
        Segment('rhP5 downstream DNA', RHP5_SEQUENCE[-4:-1], inferred=True),
        Segment('rhP5 unpaired terminal dT', RHP5_SEQUENCE[-1], inferred=True),
    ), mod5='C6 amino', mod3='C3 spacer',
        label='INFERRED — sequence-compatible alignment before activation')
    downstream_length = 4
    scene.anneal('p5_bottom', (
        Segment('printed P5 downstream interval', template.top[:downstream_length], inferred=True),
        Segment('printed P5 prefix partner', template.top[downstream_length:], inferred=True),
    ), to='rhp5', pair=('printed P5 prefix partner', 'rhP5 DNA prefix'),
        mod5='phosphate', mod3='C3 spacer')
    return scene


def rhp5_activation_products(primer=None):
    """Conditional RNase H2 cut 5′ of the embedded rG on a compatible duplex."""
    primer = rhp5_scene() if primer is None else primer
    DNA, ribo_g, tail = primer.strands['rhp5'].segs
    sc=Scene()
    sc.strand('activated primer',[
        replace(DNA, name='rhP5 DNA prefix', inferred=True),
    ], label='Activated primer', mod5='C6 amino', mod3='OH')
    sc.strand('released tail',[
        replace(ribo_g, name='riboguanosine', inferred=True),
        replace(tail, name='blocked DNA tail', inferred=True),
    ], label='Separate released tail', mod5='phosphate', mod3='C3 spacer')
    return sc


def p5_scene():
    sc = Scene()
    sc.strand("top", [Segment("P5 paired stem", RHP5_SEQUENCE[:-1]),
                      Segment("P5 3′ dT", RHP5_SEQUENCE[-1])],
              label="P5 adapter top", mod5="C6 amino")
    sc.anneal("bottom", [Segment("P5 bottom", P5_BOTTOM)],
              to="top", pair=("P5 bottom", "P5 paired stem"), label="P5 adapter bottom",
              mod5="phosphate", mod3="C3 spacer")
    sc.ligation_end("top", "P5 3′ dT", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def p5_joined_view(prepared, adapter):
    coding = prepared.strands["top"]
    complement = prepared.strands["bottom"]
    *insert, tail = coding.segs
    *opposite, unused_tail = complement.segs
    adapter_coding = adapter.strands["top"]
    adapter_complement = adapter.strands["bottom"]
    bottom_adapter, adapter_tail = (replace(part, inferred=True) for part in adapter_coding.segs)
    top_adapter, = (replace(part, inferred=True) for part in adapter_complement.segs)
    sc = Scene()
    sc.strand("joined genomic strand", [*insert, tail, top_adapter],
              mod5=coding.mod5, mod3=adapter_complement.mod3,
              label="Selected genomic-to-P5 product at one end")
    sc.anneal("joined complementary strand", [bottom_adapter, adapter_tail, *opposite, unused_tail],
              to="joined genomic strand", pair=(adapter_tail.name, tail.name), mod5=adapter_coding.mod5,
              label="Complementary genomic strand and P5 continuation")
    sc.junction("joined genomic strand", tail.name, top_adapter.name, "Inferred seal")
    sc.junction("joined complementary strand", adapter_tail.name, opposite[0].name, "Inferred seal")
    sc.note("joined genomic strand", "The view tracks one compatible end; other-end occupancy, "
            "partial ligation and PAB-adduct location are unassigned.")
    return sc


def oligos():
    return [panel(p5_scene().rows(), caption="Source P5 duplex and computed 3′ dT overhang"),
            panel(p7_scene().rows(), caption="Source P7 inventory; degenerate window not assigned UMI"),
            panel(rhp5_scene().rows(), caption="Source blocked rhP5 inventory"),
            panel(rhp5_contact_scene().rows(), caption="INFERRED — local rhP5–P5 bottom alignment"),
            panel(rhp5_activation_products().rows(),
                  caption="INFERRED — cleavage products after activation on a compatible duplex")]


def rhp5_chemistry():
    body=RHP5_SEQUENCE[:-5]
    return {'polymer':'mixed DNA/RNA','sequence':body+'G'+'ATCT','five_prime':'C6 amino','three_prime':'C3 spacer','sugar_blocks':({'start':0,'end':len(body),'sugar':'DNA'},{'start':len(body),'end':len(body)+1,'sugar':'RNA'},{'start':len(body)+1,'end':len(body)+5,'sugar':'DNA'}),'source_ordering':'5NH2C6-'+body+'/rG/ATCT-3C3Spacer'}

def p7_chemistry():
    bottom='CTACACGACGCTCTTCCGATCT'+'N'*6
    return {'source':'PublishedSI TableS1p17','top':{'five_prime':'P','three_prime':'C3 spacer'},'bottom':{'sequence':bottom,'five_prime':'C3 spacer','three_prime':'C6 amino','phosphorothioate_after':(len(bottom)-2,)},'scope':'Knownsourcephysicalstrands/modifications only; no wholeligationjunction'}

if __name__=='__main__':selftest()
