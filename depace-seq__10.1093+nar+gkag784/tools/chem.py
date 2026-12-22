"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, complement_segments, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SourceCoverage, SourceClaim, SourceDiscrepancy, AnnotationSlot, SequencingPlan
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry, PCRPrimer
from page import head, info
import illumina as il
RHP5_SEQUENCE=il.TRUSEQ_READ2[2:]
P5_BOTTOM = "GATCGGAAGAGCACACGTCTGAACTCCAGTC"
ND607_URL = "https://cellagentech.com/content/product_files/Vazyme/ND607_VAHTS_Universal_Library_Prep-Kit_V3.pdf"
ND607_SCOPE = "Vazyme ND607 manufacturer manual, Fig. 2 and Standard Protocol step 1; study revision unverified"
GUP = Segment("Upstream genomic interval", "X" * 10, placeholder=True)
AP_SITE = Segment("PAB-labelled AP site", "X", placeholder=True,
                  note="Abasic deoxyribose conjugated to the biotinylated PAB probe")
GDN = Segment("Downstream genomic interval", "X" * 10, placeholder=True)
PAB_FRAGMENT = Construct([GUP, AP_SITE, GDN], name="Selected PAB-labelled genomic fragment")
P7_TOP = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCG"
P7_BOTTOM_FIXED = "CTACACGACGCTCTTCCGATCT"
I5_PRIMER = il.nebnext_i5_primer("N" * 8)
I7_PRIMER = il.nebnext_i7_primer("N" * 8)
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
    from protocol_views import SequencingReadout, render_annotations
    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    left = SequencingReadout('l_library', caption='INFERRED — Left library, Read 1 starts next to the AP site')
    right = SequencingReadout('r_library', caption='INFERRED — Right library, Read 1 starts next to the AP site')
    parts = [head(TITLE), '<main class="wrap"' + complete + '><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a> · '
             '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>', info(SOURCE),
             '<p>DEPACE-seq tags AP sites with a biotinylated probe (PAB), cuts each labelled strand '
             'next to the AP site with Endonuclease IV, captures the labelled DNA, and makes two '
             'libraries from the two sides of the cut. The Left library keeps the fragment upstream '
             'of the cut; the Right library copies the biotinylated fragment downstream of it. '
             'In both, the P7 adapter is joined to the new 3′ end, so Read 1 begins at the base '
             'next to the AP site.</p>',
             info(CAVEAT),
             '<h2>Labelled fragments to the Left library</h2>',
             workflow_panel(workflow_from_protocol_graph(g, 'l_library')),
             '<h2>Bead-bound downstream fragment to the Right library</h2>',
             workflow_panel(workflow_from_protocol_graph(g, 'r_library', stop_steps={'l_release'})),
             '<section id="sequencing-readout" class="sequencing-run">',
             '<h2>Sequencing readout</h2>',
             info(READOUT),
             '<p>Naming note: the study calls its adapters “P5” and “P7” by their place in the '
             'protocol. The custom “P5” adapter carries the Read 2 / i7 side of the final library '
             'and the custom “P7” adapter carries the Read 1 / i5 side.</p>',
             '<h3>Left library</h3>', left.render_library(g),
             '<h3>Right library</h3>', right.render_library(g),
             render_annotations(g, AnnotationSlot.SEQUENCING),
             '</section>',
             '<details><summary>Source oligo orders and the rhP5 activation contact</summary>',
             info(f'<a href="{ND607_URL}">Vazyme ND607 manual</a>. {ND607_SCOPE}.'),
             *oligos(), '</details>',
             '</main>']
    return '\n'.join(parts)

def selftest():
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Graph is publishable', g.publishable, True)
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    c('Only the Left fragment (3′-OH) receives P7 in the L ligation',
      g.materials['l_p7_product'].state.strands['unligated'].mod3, 'C3 spacer')
    c('rhP5 prefix plus re-copied end restores the P5 top sequence',
      RH_PREFIX.top + RH_COPY.top, RHP5_SEQUENCE)
    lib = final_library(LEFT_STRAND)
    c('Left library Read 1 site directly precedes the copied upstream interval',
      [seg.name for seg in lib][2:4], ['Read 1 site', GUP_C.name])
    c('P5 adapter end equals the TruSeq Read 2 adapter end', 'A' + P5_BOTTOM + 'AC', revcomp(il.TRUSEQ_READ2))
    c('P7 top contains the reverse complement of the TruSeq Read 1 site',
      revcomp(il.TRUSEQ_READ1) in P7_TOP, True)
    c('Every physical DNA output has a declared downstream operation or terminal', not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('R release consumes residual pellet after L rather than an independent aliquot',g.steps['r_pellet_wash_step'].inputs[0].material=='residual_pellet')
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
CAVEAT=('INFERRED — the adapter junctions are assembled from the printed Table S1 oligos, the ND607 '
        'end-preparation geometry and the Methods. The Vazyme i5/i7 primers are not identified and are '
        'drawn as standard TruSeq-type dual-index primers. Which base, if any, Q5 places opposite the '
        'PAB-AP end, how the Right strand is made available to the P7 splint without a stated '
        'denaturation, the carryover between the two eluates, and the index reads are not reported.')
READOUT = ('The AP coordinate is inferred from the reference base adjacent to the cleavage-proximal '
           'Read 1 alignment boundary. The analysis pairs Left-forward with Right-reverse alignments for negative-strand '
           'AP calls and Left-reverse with Right-forward for positive-strand calls. '
           'One-library putative calls have a separate analysis path.')
PREVIEWS=(("L-library route","l_library"),("Sequential residual-pellet R-library route","r_library"))

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    current=g.input('dna','source genomic DNA for selected main route; genomic bases unassigned',K.MOLECULAR,state=molecule('source DNA',(role('genomic DNA; coordinates and sequence unassigned'),)),primary=True)
    reagent=g.input('shear_reagent','Qsonica sonication to 200–500 bp',K.CONDITION)
    product=g.product('shear_product','Sonicated genomic DNA fragments',K.MOLECULAR,state=molecule('source product classes',(role('fragmented genomicDNA with AP sites at unassigned positions'),)))
    g.react('shear','Sonicate genomic DNA into fragments',S.FRAGMENTATION,((current,R.TEMPLATE),(reagent,R.CONDITION)),(product,))
    current=product
    reagent=g.input('label_reagent','Source2mMPAB molecular AP-site conjugation reagent; occupancyunassigned',K.MOLECULAR)
    label_conditions=g.input('label_conditions','Source4xPBS overnight20-25C; no reactionyieldassumption',K.CONDITION)
    product=g.product('label_product','PAB-labelled DNA',K.MOLECULAR,state=molecule('source product classes',(role('PAB-AP covalent conjugates on DNA plus unlabelled/background DNA'),)))
    g.react('label','Conjugate the biotinylated PAB probe to AP sites',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(reagent,R.STRUCTURAL),(label_conditions,R.CONDITION)),(product,))
    current=product
    current=cleanup(g,'label_clean_product','Zymo-Spin column cleanup after PAB labelling',current,molecule('recovered DNA',(role('recovered PAB-conjugated and background DNA'),)))
    kit = g.input('end_repair_kit', 'VAHTS ND607 v3 End Prep Mix 4',
                  K.CATALYST, source=ND607_SCOPE, inferred=True)
    prepared = g.product('prepared', 'PAB-treated input after end repair and dA tailing',
                         K.MOLECULAR, state=dA_tailed_scene(PAB_ENDS, label="Selected prepared fragment"),
                         inferred=True)
    g.react('end_repair', 'INFERRED — repair, 5′-phosphorylate, and dA-tail genomic DNA',
            S.END_REPAIR, ((current, R.TEMPLATE), (kit, R.CATALYST)), (prepared,), source=ND607_SCOPE,
            reason='The manual supports the selected end geometry. AP-site location, repair of actual '
                   'individual molecules, and reaction-level product distribution remain open.')
    current = p5_ligation(g, prepared)
    current=cleanup(g,'p5_cleanup','Main1xVAHTS DNA Clean Beads after P5 ligation',current,current.state)
    cleavage_source = 'Published DEPACE-seq Methods, PMC13443447, Endonuclease IV treatment'
    reagent=g.input('cleave_reagent','Source Endonuclease IV',K.CATALYST,source=cleavage_source)
    cleavage_buffer=g.input('cleavage_buffer','Endonuclease IV reaction buffer, 1× final',
                            K.CONDITION,source=cleavage_source)
    product=g.product('cleave_product','Strand cut 5′ of the PAB-labelled AP site',K.MOLECULAR,
                      state=cleaved_scene(),inferred=True,source=cleavage_source)
    g.react('cleave','Endonuclease IV cuts 5′ of the PAB-labelled AP site, leaving a 3′-OH',
            S.DIGESTION,((current,R.TEMPLATE),(reagent,R.CATALYST),(cleavage_buffer,R.CONDITION)),
            (product,),source=cleavage_source)
    g.declare_reviewed_scope((cleavage_buffer.id,),cleavage_source)
    current=cleanup(g,'cleave_clean_product','Source Zymo-Spin cleanup after EndoIV',product,product.state)
    reagent=g.input('capture_reagent','Prewashed streptavidin beads, binding buffer and six source washes',K.SELECTION)
    blocker=g.input('capture_blocker','Source2ugpoly dI:dC DNAblocker contribution; boundcarryoverunquantified',K.MOLECULAR)
    captured_view = cleaved_scene(label='INFERRED — biotin-PAB complex held on streptavidin beads')
    product=g.product('captured','Biotin-PAB-bearing duplexes on streptavidin beads',K.MOLECULAR,
                      state=captured_view,inferred=True)
    other=g.product('capture_other','physically separated source flowthrough/washes; partition unquantified',K.WASTE)
    g.react('capture','Capture biotin-PAB-bearing DNA on streptavidin beads',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(reagent,R.SELECTION),(blocker,R.STRUCTURAL)),(product,other))
    g.discard(other,'Actual source isolation/washes; no perfect specificity asserted.')
    current=product
    alkali=g.input('alkali','100mMNaOH roomtemperature5min; source magnetic separation',K.CONDITION)
    left=g.product('left','Alkaline eluate: Left fragment and released complementary strand',K.MOLECULAR,
                   state=left_eluate_scene(),inferred=True)
    pellet=g.product('residual_pellet','Bead-bound downstream fragment after alkaline release',K.MOLECULAR,
                     state=downstream_scene('INFERRED — biotin-PAB downstream fragment left on the beads'),
                     inferred=True)
    g.react('l_release','Denature with alkali: collect the unbiotinylated strands, keep the beads',S.STRAND_SEPARATION,((current,R.TEMPLATE),(alkali,R.CONDITION)),(left,pellet))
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
    left=p7_ligation(g,'l_p7',denatured,LEFT_STRAND,
                     'INFERRED — splint-ligate P7 to the 3′-OH left at the cleavage site')
    left=cleanup(g,'l_ligation_cleanup','Main1xVAHTS DNA Clean Beads after L ligation',left,left.state)
    left=index_pcr(g,'l_pcr',left,LEFT_STRAND)
    selected_left = cleanup(g, 'l_size_selected', 'Size-select L amplicons with VAHTS DNA Clean Beads',
                            left, left.state)
    qc = g.product('l_qubit_aliquot', 'L library aliquot for Qubit concentration measurement', K.QC)
    left = g.product('l_library', 'L library retained for sequencing', K.LIBRARY,
                     state=selected_left.state, inferred=True)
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
    washed=cleanup(g,'r_pellet_wash','Wash the residual pellet once with Buffer I',pellet,pellet.state)
    formamide=g.input('formamide','95%formamide10mMEDTA90C3min; magnetic separation',K.CONDITION)
    right=g.product('r_eluted','Formamide-released downstream fragment',K.MOLECULAR,
                    state=downstream_scene('INFERRED — released biotin-PAB downstream fragment'),inferred=True)
    residual=g.product('final_pellet','residual bead-associated material after R elution',K.MOLECULAR,state=molecule('residual beads',(role('possible residual DNA/blocker/adduct material; final disposal not source-resolved'),)))
    g.react('r_release','Release the biotinylated fragment from the beads with hot formamide',S.STRAND_SEPARATION,((washed,R.TEMPLATE),(formamide,R.CONDITION)),(right,residual))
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
    activated = g.product('r_activation_mixture', 'rhP5 annealed to the P5 end and cut 5′ of its rG',
                          K.MOLECULAR, state=rhp5_on_template_scene(), inferred=True)
    g.react('r_activate', 'INFERRED — RNase H2 cuts annealed rhP5 5′ of the rG, removing the blocked tail',
            S.DIGESTION, ((right, R.TEMPLATE), (primer, R.STRUCTURAL),
                          (rnase_h2, R.CATALYST), (program, R.CONDITION)),
            (activated,), source=activation_source)
    extension_nt = g.input('r_extension_dntps', 'Source R-extension dNTPs; per-base or total convention unassigned',
                           K.MOLECULAR, source=activation_source)
    extension = g.product('r_extended', 'Right strand copied up to the AP site',
                          K.MOLECULAR, state=r_extended_scene(), inferred=True)
    g.react('r_activation_extension', 'INFERRED — Q5 extends the activated primer up to the PAB-AP end',
            S.EXTENSION, ((activated, R.TEMPLATE), (q5, R.CATALYST),
                          (extension_nt, R.NUCLEOTIDES), (program, R.CONDITION)),
            (extension,), source=activation_source)
    g.declare_reviewed_scope(('r_activate', q5.id, program.id), activation_source)
    right=cleanup(g,'r_extension_cleanup','Recover R-extension DNA on a Zymo-Spin IC column after extension',
                  extension,extension.state)
    g.declare_reviewed_scope((
        'r_elution_cleanup_condition', 'r_elution_cleanup_step',
        'r_extension_cleanup_condition', 'r_extension_cleanup_step',
    ), 'Published R-library Methods, PMC13443447 PDF lines 316–340.')
    right=p7_ligation(g,'r_p7',right,RIGHT_STRAND,
                      'INFERRED — splint-ligate P7 to the 3′ end of the copied Right strand')
    right=cleanup(g,'r_ligation_cleanup','Main1xVAHTS DNA Clean Beads after R ligation',right,right.state)
    right=index_pcr(g,'r_pcr',right,RIGHT_STRAND,product_id='r_library')
    for library, strand in ((left, LEFT_STRAND), (right, RIGHT_STRAND)):
        g.sequence(library, SequencingPlan(
            library=final_library(strand),
            primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
            acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={'Read 1': 'include', 'Read 2': 'not_used'},
            limitation='Main Methods reports paired-end 150 bp on HiSeq 2000 or DNBSEQ-T7. '
                       'The genomic AP-site caller uses only filtered Read 1 alignments. '
                       'Read 1 starts at the base next to the AP site. Index reads, the '
                       'platform used for each library and any DNBSEQ conversion are not reported.'))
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
    g.cover_source_item(SourceCoverage('native_terminal_assembly', 'modelled', 'l_library'))
    g.add_source_item(SourceItem(
        'capture_strand_partition', 'Native strand and end partition at L and R elution',
        'The original establishes sequential collection of the alkaline eluate and residual '
        'bead-associated formamide eluate. Precise molecular assignment and carryover between '
        'the two populations remain unresolved.'))
    g.cover_source_item(SourceCoverage('capture_strand_partition', 'modelled', 'l_release'))
    g.add_source_item(SourceItem(
        'native_read_geometry', 'Native selected-platform read and index geometry',
        'The Methods describe acquisition platform alternatives. Exact sample allocation, '
        'occupied read primers and index acquisition remain open.'))
    g.cover_source_item(SourceCoverage('native_read_geometry', 'modelled', 'r_library'))
    g.annotate(SourceDiscrepancy(
        'r_library', 'Read 1 forward-strand filter differs between the Methods and the deposited script',
        (SourceClaim('Published Methods, Precise localization of AP sites (PMC13443447 line 116)',
                     'Forward-strand reads are alignments without SAM flag 16 (read reverse strand).'),
         SourceClaim('Authors’ deposit Zenodo 10.5281/zenodo.21493391, Upstreamanalysis-v2/'
                     'step1-9_UpstreamAnalysis_v1120.sh lines 185–187 and 498–500',
                     'The forward Read 1 groups are selected with SAM flag 32 (mate reverse strand).')),
        'The page interprets AP coordinates by the Methods definition.',
        'Both statements come from the authors; the script is the deposited v2 analysis.',
        'How much the two filters change the selected alignments and calls was not quantified.',
        slot=AnnotationSlot.SEQUENCING))
    return g

P5_STEM = Segment("P5 adapter top", RHP5_SEQUENCE[:-1], inferred=True)
P5_T = Segment("P5 adapter 3′ dT", RHP5_SEQUENCE[-1], inferred=True)
JOINED_DA = Segment("joined 3′ dA", "A", inferred=True)
P5_BOT = Segment("P5 adapter bottom", P5_BOTTOM, inferred=True)
AP_STRAND = [P5_STEM, P5_T, GUP, AP_SITE, GDN, JOINED_DA, P5_BOT]
GUP_C, AP_C, GDN_C = complement_segments([GDN, AP_SITE, GUP])[::-1]
COMPLEMENT = [Segment("P5 adapter top (opposite end)", RHP5_SEQUENCE[:-1], inferred=True),
              Segment("P5 adapter 3′ dT (opposite end)", "T", inferred=True),
              GDN_C, AP_C, GUP_C,
              Segment("joined 3′ dA (opposite end)", "A", inferred=True),
              Segment("P5 adapter bottom (opposite end)", P5_BOTTOM, inferred=True)]
LEFT_STRAND = (P5_STEM, P5_T, GUP)
DOWNSTREAM = (AP_SITE, GDN, JOINED_DA, P5_BOT)
RH_PREFIX = Segment("activated rhP5 DNA prefix", RHP5_SEQUENCE[:-5], inferred=True)
RH_COPY = Segment("copied P5 end (DNA G)", RHP5_SEQUENCE[-5:], inferred=True)
RIGHT_STRAND = (RH_PREFIX, RH_COPY, GDN_C)
P7T_A = Segment("P7 adapter top paired interval", P7_TOP[:len(P7_BOTTOM_FIXED)], inferred=True)
P7T_B = Segment("P7 adapter top continuation", P7_TOP[len(P7_BOTTOM_FIXED):], inferred=True)
P7_FIXED = Segment("P7 adapter bottom", P7_BOTTOM_FIXED, inferred=True)
P7_N6 = Segment("P7 bottom N6 splint", "NNNNNN", placeholder=True, inferred=True)
AP_MOD = "PAB-deoxyribose (biotin)"


def p5_ligated_scene():
    sc = Scene()
    sc.strand("AP strand", AP_STRAND, mod5="C6 amino", mod3="C3 spacer",
              label="INFERRED — P5 adapters joined at both ends; AP site on this strand")
    sc.anneal("complementary strand", COMPLEMENT, to="AP strand", pair=(GUP_C.name, GUP.name),
              mod5="C6 amino", mod3="C3 spacer", label="Complementary strand with its own P5 ends")
    sc.mark("AP strand", AP_SITE.name, "PAB-labelled AP site")
    return sc


def cleaved_scene(label="INFERRED — cut 5′ of the AP site"):
    sc = Scene()
    sc.strand("complementary strand", COMPLEMENT, mod5="C6 amino", mod3="C3 spacer",
              label="Intact complementary strand")
    sc.anneal("downstream fragment", DOWNSTREAM, to="complementary strand",
              pair=(GDN.name, GDN_C.name), above=True, mod5=AP_MOD, mod3="C3 spacer",
              label="Downstream fragment with the biotin-PAB AP end")
    sc.anneal("Left fragment", LEFT_STRAND, to="complementary strand",
              pair=(GUP.name, GUP_C.name), above=True, mod5="C6 amino", mod3="OH", label=label)
    sc.same_line("Left fragment", "downstream fragment", inner_ends=False)
    return sc


def left_eluate_scene():
    sc = Scene()
    sc.strand("Left fragment", LEFT_STRAND, mod5="C6 amino", mod3="OH",
              label="INFERRED — Left fragment, 3′-OH at the cut")
    sc.strand("complementary strand", COMPLEMENT, mod5="C6 amino", mod3="C3 spacer",
              label="Released complementary strand; 3′ C3 blocks P7 ligation")
    return sc


def downstream_scene(label):
    sc = Scene()
    sc.strand("downstream fragment", DOWNSTREAM, mod5=AP_MOD, mod3="C3 spacer", label=label)
    return sc


def rhp5_on_template_scene():
    sc = downstream_scene("INFERRED — released downstream fragment")
    sc.anneal("activated primer", [RH_PREFIX], to="downstream fragment",
              pair=(RH_PREFIX.name, P5_BOT.name), shift=4, mod5="C6 amino", mod3="OH",
              label="Activated rhP5 prefix")
    tail = rhp5_scene().strands["rhp5"].segs
    sc.strand("released tail", [replace(tail[1], name="released riboguanosine", inferred=True),
                                replace(tail[2], name="released blocked tail", inferred=True)],
              mod5="phosphate", mod3="C3 spacer", label="Released rG–ATCT tail")
    return sc


def r_extended_scene():
    sc = downstream_scene("Downstream fragment template")
    sc.anneal("Right strand", RIGHT_STRAND, to="downstream fragment", pair=(GDN_C.name, GDN.name),
              mod5="C6 amino", mod3="OH", label="INFERRED — copied Right strand ending next to the AP site")
    return sc


def p7_ready_scene(strand):
    sc = Scene()
    sc.strand("P7 top", [P7T_A, P7T_B], mod5="phosphate", mod3="C3 spacer", label="P7 adapter top")
    sc.anneal("P7 bottom", [P7_FIXED, P7_N6], to="P7 top", pair=(P7_FIXED.name, P7T_A.name),
              mod5="C3 spacer", mod3="C6 amino; phosphorothioate between the last two N",
              label="P7 adapter bottom")
    last = strand[-1]
    sc.anneal("recipient", list(strand), to="P7 bottom", pair=(last.name, P7_N6.name),
              shift=-(len(last.top) - len(P7_N6.top)), mod5="C6 amino", mod3="OH",
              label="INFERRED — recipient 3′ end on the N6 splint")
    sc.same_line("P7 top", "recipient", inner_ends=False)
    sc.ligation_end("P7 top", P7T_A.name, kind="splinted", polarity="5-prime", owner="adapter",
                    text="5′-phosphate next to the recipient 3′-OH")
    sc.ligation_end("recipient", last.name, kind="splinted", polarity="3-prime", owner="substrate",
                    text="recipient 3′-OH")
    return sc


def p7_ligated_scene(strand, extra=None):
    sc = Scene()
    sc.strand("ligated strand", [*strand, P7T_A, P7T_B], mod5="C6 amino", mod3="C3 spacer",
              label="INFERRED — P5 end, genomic copy, P7 joined at the 3′ end")
    sc.anneal("P7 bottom", [P7_FIXED, P7_N6], to="ligated strand", pair=(P7_FIXED.name, P7T_A.name),
              mod5="C3 spacer", mod3="C6 amino", label="P7 adapter bottom (not joined)")
    sc.junction("ligated strand", strand[-1].name, P7T_A.name, "ligation")
    if extra is not None:
        sc.strand("unligated", extra, mod5="C6 amino", mod3="C3 spacer",
                  label="Complementary strand left unligated (3′ C3)")
    return sc


def library_insert(strand):
    return [GUP_C] if strand is LEFT_STRAND else [GDN]


def pcr_template(strand):
    """The ligated strand's complement orientation, P7 end first (P5 orientation)."""
    return Construct([Segment("P7 adapter top (complement)", revcomp(P7_TOP), inferred=True),
                      *library_insert(strand),
                      Segment("P5 adapter end", "A" + P5_BOTTOM, inferred=True)],
                     name="Ligated strand in sequencing orientation")


def final_library(strand):
    side = "left" if strand is LEFT_STRAND else "right"
    return Construct([
        Segment("P5", il.P5, "p5", inferred=True),
        Segment("i5 index", "N" * 8, "cbc", placeholder=True, inferred=True,
                feature=feature(f"depace.{side}.i5", "sample_index", "unknown")),
        Segment("Read 1 site", il.TRUSEQ_READ1, "r1", inferred=True),
        *library_insert(strand),
        Segment("Read 2 site (P5 adapter end)", revcomp(il.TRUSEQ_READ2), "r2", inferred=True),
        Segment("i7 index", "N" * 8, "cbc", placeholder=True, inferred=True,
                feature=feature(f"depace.{side}.i7", "sample_index", "unknown")),
        Segment("P7", il.P7_RC, "p7", inferred=True),
    ], name=f"INFERRED — {side.capitalize()} library")


def p5_ligation(g, prepared):
    source = 'Published DEPACE-seq P5-ligation Methods, PMC13443447 line 96'
    donor = g.input('p5_adapter', 'Custom P5 adapter', K.ADAPTER, state=p5_scene(),
                    chemical_state={'scope': 'Source P5 modified strand inventory (Table S1)'})
    ligase = g.input('p5_ligase', 'P5 ligation catalyst; specific stock unassigned', K.CATALYST, source=source)
    g.declare_reviewed_scope((donor.id,), SOURCE + " Supplementary Information, adapter preparation and Table S1")
    geometry = AdapterLigationGeometry.known(
        "cohesive", prepared.state, donor.state,
        statement="The prepared DNA has 5′ phosphates and 3′ dA overhangs. The printed "
                  "P5 duplex exposes a complementary dT and has a 5′-phosphorylated bottom strand.")
    out = g.product('p5_product', 'P5 adapters joined at both ends', K.MOLECULAR,
                    state=p5_ligated_scene(), inferred=True)
    g.react('p5', 'INFERRED — ligate the custom P5 adapter to both dA-tailed ends', S.LIGATION,
            ((prepared, R.TEMPLATE), (donor, R.STRUCTURAL), (ligase, R.CATALYST)), (out,),
            geometry=geometry, source=source)
    return out


def p7_ligation(g, ident, template, strand, label):
    source = 'Published DEPACE-seq dual-elution Methods, PMC13443447 lines 104–106'
    donor = g.input(ident + '_adapter', 'Custom P7 adapter', K.ADAPTER, state=p7_scene(),
                    chemical_state=p7_chemistry())
    ligase = g.input(ident + '_ligase', 'NEB Instant Sticky-End Ligase Master Mix (M0370L)',
                     K.CATALYST, source=source)
    g.declare_reviewed_scope((donor.id,), SOURCE + " Supplementary Information, adapter preparation and Table S1")
    geometry = AdapterLigationGeometry.known(
        "splinted", p7_ready_scene(strand),
        statement="Table S1 prints a 5′-phosphorylated P7 top strand paired with a bottom strand "
                  "ending in six random bases. The random bases can pair with the 3′ end of "
                  "any single strand, placing it next to the P7 5′-phosphate. Strands ending in "
                  "the P5 adapter's 3′ C3 spacer cannot be joined.")
    extra = COMPLEMENT if strand is LEFT_STRAND else None
    out = g.product(ident + '_product', 'P7 joined to the free 3′ end', K.MOLECULAR,
                    state=p7_ligated_scene(strand, extra), inferred=True)
    g.react(ident, label, S.LIGATION, ((template, R.TEMPLATE), (donor, R.STRUCTURAL),
                                       (ligase, R.CATALYST)), (out,), geometry=geometry, source=source)
    g.declare_reviewed_scope((ligase.id, ident), source)
    return out


def index_pcr(g, ident, template, strand, *, product_id=None):
    setting_source = 'Published DEPACE-seq Methods, PMC13443447 lines 104 and 106'
    vendor = ('Vazyme i5/i7 primers named without catalogue number; drawn as standard '
              'TruSeq-type dual-index primers (user rule 2026-12-20)')
    forward = g.input(ident + '_forward', 'Vazyme i5 index primer (P5–i5–Read 1)', K.OLIGO,
                      state=molecule('i5 primer', (Segment('P5', il.P5, 'p5', inferred=True),
                                                    Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True),
                                                    Segment('Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True))),
                      source=vendor, inferred=True)
    reverse = g.input(ident + '_reverse', 'Vazyme i7 index primer (P7–i7–Read 2)', K.OLIGO,
                      state=molecule('i7 primer', (Segment('P7', il.P7, 'p7', inferred=True),
                                                    Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True),
                                                    Segment('Read 2 site', il.TRUSEQ_READ2, 'r2', inferred=True))),
                      source=vendor, inferred=True)
    mix_label = ('25 µL VAHTS HiFi Amplification Mix (ND607)' if ident == 'l_pcr' else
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
    library = final_library(strand)
    out = g.product(product_id or ident + '_product', 'Indexed library', K.LIBRARY,
                    state=Scene.duplex(list(library), label=library.name), inferred=True)
    g.react(ident, 'INFERRED — add P5/i5 and P7/i7 ends by index PCR', S.PCR,
            ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (nts, R.NUCLEOTIDES), (program, R.CONDITION)),
            (out,), geometry=PCRGeometry.exact(
                pcr_template(strand), PCRPrimer('i5 primer', I5_PRIMER), PCRPrimer('i7 primer', I7_PRIMER),
                statement='The i5 primer 3′ end pairs with the P7 adapter top (Read 1 site); the i7 '
                          'primer 3′ end matches the P5 adapter top (Read 2 site). Index members are unassigned.'),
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
