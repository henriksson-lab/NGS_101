"""Published selected preparation; private partial molecular model, not a complete audit."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import AnnotationSlot,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceClaim,SourceDiscrepancy,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, P5_RC, P7, P7_RC
from page import head, info
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_model import molecule, role

TITLE='Methyl-CODEC selected hydroxy-dCTP route'
AUTHORITY='Published2025 PMC12135180 main75–99/111/141;publishedSI Methodsfirstpage andoriginalTableS1p9 inspected; originalp8FigS7 viewed while locating table, no chemistry adopted;2originals. No genericCODEC constructor inherited.'
INITIAL='SourceNA12878genomicDNA;20ngfragmentedDNAusedforlibrary; selected5hydroxymethyl-dCTP-copy route, otheranalogues/HCT116controls independent'
READOUT = ('The NA12878 Methods report two 169-base mates with no index cycles. '
           'Read classification and adapter UMIs support duplex calls and deduplication. '
           'The paired SRR32914310 record for the selected hydroxy-dCTP preparation has no per-read statistics, and the enclosing run set reports zero spots and bases. '
           'The separately archived 5mC library confirms a compatible read length and supports '
           'a candidate three-base UMI interval. Exact UMI placement in the '
           'selected preparation remains open.')

PAGE_FILE = "methyl-codec.html"
ADAP5_1_INDEX_ARM = "CTTGAACGGACTGTCCAC"


def tailed_insert():
    insert = Construct([Segment("Genomic duplex", "X" * 36, placeholder=True)])
    return dA_tailed_scene(EndPreparedDuplex(insert), label="Source dA-tailed genomic DNA")


def local_ligation(substrate):
    adapter = Scene()
    adapter.strand("adap5-1", [
        Segment("adap5-1 index-side arm", ADAP5_1_INDEX_ARM),
        Segment("3′ dT", "T", note="Preceding phosphorothioate bond"),
    ], label="Representative Table S1 adap5-1 terminal arm")
    adapter.ligation_end("adap5-1", "3′ dT", kind="cohesive", polarity="3-prime", owner="adapter")
    return AdapterLigationGeometry.known(
        "cohesive", adapter, substrate,
        statement="Figure S1A shows the dT-tailed quadruplex. Table S1 confirms the "
                  "terminal phosphorothioate-linked T of the adap5-1 reference arm.")


def render_page():
    from model_completeness import markup
    from seqprimers import unresolved_read_content_table
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['library']
    states = graph.materials
    copied = states['copy_product']
    retained = Workflow(MolecularState(copied.label, tuple(copied.state.rows())), track_graph=False)
    for key, action, note in (
        ('protect_product', 'Protect the copies and modified cytosines',
         'Each carried molecule still links a native strand to the reverse copy of the other strand.'),
        ('denature_product', 'Separate the linked strands',
         'Each single strand keeps both the native DNA and the conversion-resistant copy.'),
        ('converted_pcr_template', 'Convert unmodified cytosine to uracil',
         'The example follows one unmodified C in each orientation. The protected copy retains its sequence.'),
        ('library', 'Amplify and submit the retained library',
         'The displayed T is copied from template uracil. Actual amplification and sequencing-primer sites remain open.'),
    ):
        material = states[key]
        retained.react(action, material.state.rows(), name=material.label, note=note)
    return "\n".join((
        head(TITLE), '<main class="wrap">', f"<h1>{TITLE}</h1>",
        '<p class="research-notes"><a href="01_methyl-codec.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The NA12878 library reports two 169-base mates with no index cycles. '
        'In product 1, Read 1 supplies the protected sequence and Read 2 the converted '
        'sequence. Product 2 swaps those roles. Each valid pair reports opposing '
        'strands of one original duplex. The linked copies make that comparison possible.</p>',
        '<p>The protected read supplies the base identity. In the aligned overlap, the '
        'specific changes below identify an unmethylated cytosine. Both 5mC and 5hmC '
        'contribute to the methylated class.</p>',
        '<table><caption>Cytosine calls in the aligned overlap</caption><thead><tr>'
        '<th scope="col">Product</th><th scope="col">Protected base</th>'
        '<th scope="col">Unmethylated</th><th scope="col">Methylated</th>'
        '</tr></thead><tbody>'
        '<tr><th scope="row">1</th><td>C</td><td>Converted T</td><td>Converted C</td></tr>'
        '<tr><th scope="row">2</th><td>G</td><td>Converted A</td><td>Converted G</td></tr>'
        '</tbody></table>',
        panel(states['library'].state.rows(), cls='long',
              caption='INFERRED — two independent library product classes after amplification'),
        info("Private preview. INFERRED — the two representative product classes show U before PCR and copied T afterward. The "
             "converted strands carry the Figure S1A flow-cell arms. The full quadruplex fold, USER cleavage and final library geometry remain unresolved."),
        '<h2>From the linked copies to the sequenced pair</h2>',
        workflow_panel(retained, cls='long'),
        '<p>Supplementary Methods give 16 µL of converted eluate. Main Methods '
        'give 20 µL into PCR. The intervening transfer remains unresolved.</p>',
        '<details><summary>Mate assignments and archive scope</summary>',
        unresolved_read_content_table(plan.library, plan.limitation, plan.read_lengths,
                                      plan.acquired_roles, declared_only=True,
                                      read_uses=plan.read_uses),
        '</details>',
        '<details><summary>Candidate UMI position in the separate 5mC preparation</summary>',
        '<p>RunInfo assigns the separate NA12878 5mC library to SRR32914307, '
        'with 338 mean deposited bases per paired spot. The earlier 2,000-spot '
        'subset contained 169 bases per mate. '
        'Read 1 showed <code>CTTGAACGGACTGTCCACT</code> at cycles 4–22 '
        '(1,783 exact matches), and Read 2 showed <code>CACCGAGCGTTAGACTACT</code> '
        'at the same cycles (1,496 exact matches). The variable preceding bases '
        'were mostly A, C or T, consistent with the complementary HHH of the '
        'Table S1 DDD UMI. This supports a candidate UMI at cycles 1–3 on each '
        'mate of the 5mC preparation. The current <a href="https://www.ncbi.nlm.nih.gov/sra/SRR32914310">SRR32914310 record</a> '
        'for the selected hydroxy-dCTP preparation supplies no per-read statistics. Exact loaded sequencing primers and covalent adapter '
        'geometry remain open.</p>',
        '</details>',
        info('The article reports 25 µL of Q5U and cites NEB M0515. The manufacturer '
             '<a href="https://www.neb.com/en/protocols/pcr-using-q5u-hot-start-high-fidelity-dna-polymerase-neb-m0515">'
             'lists M0515 as an enzyme supplied with a separate buffer</a>. '
             'The formulation and transfer used in the study remain unresolved.'),
        '<details><summary>Full library preparation and quantitative checks</summary>',
        markup(graph), workflow_panel(workflow_from_protocol_graph(graph, "library")),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details></main>',
    ))


def inventory_state(label):return None

def linked_strands(bridge_umis, *, protected=False):
    """Selected Figure S1A strand classes after Phi29 and before APOBEC."""
    native_first = Segment("Original first strand interval", "XXXXXX", placeholder=True)
    native_second = Segment("Original second strand interval", "XXXXXX", placeholder=True)
    copy_note = ("Copy made with 5-hydroxymethyl-dCTP and subsequently protected by TET2/BGT"
                 if protected else "Copy made with 5-hydroxymethyl-dCTP")
    copied_first = Segment("Reverse copy of the first strand", "xxxxxx", placeholder=True, note=copy_note)
    copied_second = Segment("Reverse copy of the second strand", "xxxxxx", placeholder=True, note=copy_note)
    first_link = role("Linking adapter")
    second_link = role("Linking adapter")
    first = (native_first, bridge_umis["first"], first_link, copied_second)
    second = (native_second, bridge_umis["second"], second_link, copied_first)
    scene = Scene()
    scene.strand("first", first, label="Original first strand linked to the copy of the second")
    scene.anneal("second", second, to="first", pair=(copied_first.name, native_first.name),
                 unpaired=(bridge_umis["second"].name, second_link.name),
                 label="Original second strand linked to the copy of the first")
    scene.note("first", "The paired insert intervals follow Figure S1A. "
                        "Bridge UMIs are shown in their source roles with their mutual pairing unresolved.")
    return scene


def separated_strands(bridge_umis, *, deaminated):
    scene = Scene()
    for native, protected, prefix, suffix in (
        ('first', 'second', P5, P7_RC), ('second', 'first', P7, P5_RC),
    ):
        regions = (
            role('native ' + native + ' strand fragment'),
            Segment('representative unmodified site', 'U' if deaminated else 'C', inferred=True),
            role('remaining native strand interval'),
            role('adapter linking native and copied intervals'),
            role('protected reverse copy of the ' + protected + ' strand'),
        )
        regions = (
            Segment('native adapter flow-cell arm', prefix, inferred=True),
            role('native-side adapter interval'),
            *regions[:3],
            bridge_umis[native],
            *regions[3:],
            role('copied-side adapter interval'),
            Segment('copied opposite flow-cell arm', suffix, inferred=True),
        )
        scene.strand(native, regions,
                     label='INFERRED representative product containing the ' + native + ' native strand')
    return scene


def _conditional_first_contacts(converted):
    """Check reference oligos complementary to the two depicted 3′ flow-cell arms."""
    for strand, arm_name, reference in (("first", "P7", P7), ("second", "P5", P5)):
        template = Construct(converted.strands[strand].segs,
                             name=f"Selected converted strand with 3′ {arm_name}-derived site")
        primer = Construct([Segment(
            f"Canonical {arm_name} reference oligo", reference, inferred=True,
        )], name=f"Canonical {arm_name} reference")
        first = PrimerExtension(
            template, primer, len(reference),
            statement=f"The reference oligo pairs across the depicted {arm_name}-derived end.",
        )
        other_name, other = ("P5", P5) if arm_name == "P7" else ("P7", P7)
        other_primer = Construct([Segment(
            f"Canonical {other_name} reference oligo", other, inferred=True,
        )], name=f"Canonical {other_name} reference")
        second = PrimerExtension(
            first.product(f"Conditional first copy from {arm_name}"), other_primer,
            len(other), statement=f"The {other_name} reference binds the copied opposite arm.",
        )
        yield arm_name, first, second



def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,oligos=(), *, state=None, geometry=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.LIGATION,S.DEPROTEINIZATION,S.TAGMENTATION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a));inputs.append((o,R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind==S.LIGATION:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR,state=x.state);q=g.product(key+'_assay',label,K.QC,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    op('shear','Covarismean150bp',S.FRAGMENTATION,'Source ultrasonication','DNAfragments with unfragmentedDNA/endsunassigned')
    clean('shear_clean','SourceAMPurecleanup/elutelowTE')
    end_source = 'Published Methyl-CODEC Supplementary Methods, End-repair/dA-tailing and ligation, lines 2–6'
    end_buffer = g.input('endprep_buffer', 'E7645 End Prep Reaction Buffer', K.CONDITION,
                         source=end_source)
    end_enzyme = g.input('endprep_reagent', 'E7645 End Prep Enzyme Mix', K.CATALYST,
                         source=end_source)
    ended = g.product('endprep_product', 'Source end-repaired and dA-tailed DNA mixture',
                      K.MOLECULAR, state=tailed_insert(), source=end_source)
    g.react('endprep', 'Repair and dA-tail recovered genomic DNA in the same kit reaction',
            S.END_REPAIR, ((x, R.TEMPLATE), (end_buffer, R.CONDITION), (end_enzyme, R.CATALYST)),
            (ended,), source=end_source)
    g.declare_reviewed_scope((end_buffer.id, end_enzyme.id, 'endprep'), end_source)
    x = ended
    clean('end_clean','Source1.8xAMPure/elute60ul')
    # Figure S1A retains the native duplex within the loop-shaped adapter product.
    # Expose that duplex while keeping the four adapter arms and exact seals open.
    insert = x.state.strands["top"].segs[0]
    opposite = x.state.strands["bottom"].segs[0]
    ligation_product = Scene()
    ligation_product.strand("original first", (insert, role("Quadruplex path from the first end")),
                            label="Native genomic duplex in the loop-shaped product")
    ligation_product.anneal("original second", (opposite, role("Quadruplex path from the opposite end")),
                            to="original first", pair=(opposite.name, insert.name),
                            unpaired=("Quadruplex path from the opposite end",),
                            label="Opposite genomic strand in the same representative product")
    ligation_product.note("original first", "The adapter routes around the insert in Figure S1A. "
                          "The two views label its paths without assigning individual strand seals.")
    op('ligate','20C1h',S.LIGATION,'30ulLigationMasterMix/1ulEnhancer/3ul5primeDeadenylase','Sourcequadruplexadapter-ligatedandunligatedDNA; fullgeometryunassembled',('2.5ul500nMMethylCODECquadruplex;eacholigo5uM40ullowTE100mMNaCl85C3min→20C→RT12h; sourceTableS1mC/5P/terminalPS/DDD preserved as knownunassembled inventory',),geometry=local_ligation(x.state),state=ligation_product)
    bridge = Scene()
    bridge.strand("brid5-1", [Segment("brid5 paired terminal tract",
                                     "GCTAGACTCTGACGTGTTGATCCTCGAAGC", inferred=True)])
    bridge.anneal("brid7-1", [
        Segment("brid7 adjacent tract", "GTT", inferred=True),
        Segment("brid7 paired terminal tract", "GCTTCGAGGATCAACACGTCAGAGTCTAGC",
                inferred=True),
    ], to="brid5-1", pair=("brid7 paired terminal tract", "brid5 paired terminal tract"),
        unpaired=("brid7 adjacent tract",))
    g.annotate(DetailView(
        "ligate", "INFERRED — paired terminal tracts of the bridge oligos",
        "Figure S1A shows the central bridge interval as a duplex. Table S1 supplies "
        "the two complementary terminal tracts. GTT is adjacent on brid7-1 and lies "
        "outside this checked contact. The remaining fold and USER action stay open.",
        state=bridge,
    ))
    clean('ligation_clean','Source0.9xAMPure/elute40ul')
    user_source = 'Methyl-CODEC Supplementary Methods, NEB USER M5505 product information'
    user_mix = g.input('user_stock', 'One USER M5505 enzyme aliquot', K.MOLECULAR, source=user_source)
    udg = g.product('user_udg', 'Uracil DNA glycosylase in the supplied USER aliquot', K.CATALYST)
    endoviii = g.product('user_endoviii', 'Endonuclease VIII in the supplied USER aliquot', K.CATALYST)
    g.react('user_components', 'Identify the two enzymes in the same USER aliquot',
            S.GENERIC, ((user_mix, R.TEMPLATE),), (udg, endoviii),
            changes_molecule=False, source=user_source)
    cleaved_insert = Scene.duplex((insert,), label='Native duplex retained through adapter cleavage')
    cleaved_insert.note('top', 'USER cleavage is in the adapter. The cut adapter fragments and exact termini are unassigned.')
    cleaved = g.product('user_product', 'USER-treated adapter DNA with cleavage fragments and unprocessed classes',
                        K.MOLECULAR, state=cleaved_insert)
    g.react('user', 'Excise dU and cleave the backbone before Phi29 extension',
            S.DIGESTION, ((x, R.TEMPLATE), (udg, R.CATALYST), (endoviii, R.CATALYST)),
            (cleaved,), source=user_source)
    g.declare_reviewed_scope(('user_stock', 'user_components', 'user'), user_source)
    x = cleaved
    extension_source = 'Methyl-CODEC Methods, Phi29 strand displacing extension.'
    phi29 = g.input('copy_stock', 'Phi29 DNA polymerase (NEB M0269L)', K.CATALYST,
                    source=extension_source)
    copy_buffer = g.input('copy_buffer', 'Phi29 buffer and nuclease-free water', K.CONDITION,
                          source=extension_source)
    nucleotides = g.input('copy_nt_mix', 'Customized dNTP mix for the selected 5-hmdCTP route',
                          K.MOLECULAR, source=extension_source)
    bases = ('dATP', 'dTTP', 'dGTP', '5-hydroxymethyl-dCTP')
    components = tuple(g.product(f'copy_nt_{i}', base, K.MOLECULAR, source=extension_source)
                       for i, base in enumerate(bases))
    g.react('copy_nt_components', 'Identify the nucleotide substrates in the same dNTP mix',
            S.GENERIC, ((nucleotides, R.TEMPLATE),), components,
            changes_molecule=False, source=extension_source)
    bridge_umis = {
        strand: Segment("Adapter UMI", "DDD", "umi", placeholder=True, inferred=True,
                        bottom="HHH", feature=feature(f"bridge_{strand}_umi", "umi", "random"),
                        note="Supplementary Table S1: D = A, G or T; molecular deduplication")
        for strand in ("first", "second")
    }
    extended = g.product('copy_product', 'Selected annealed products with linked copies and native DNA',
                         K.MOLECULAR, state=linked_strands(bridge_umis))
    g.react('copy', 'Extend the linked copies with Phi29 at 30 °C for 20 min', S.EXTENSION,
            ((x, R.TEMPLATE), (phi29, R.CATALYST), (copy_buffer, R.CONDITION),
             *((component, R.NUCLEOTIDES) for component in components)),
            (extended,), source=extension_source)
    x = extended
    clean('copy_clean','Source0.75xAMPure/elute28ul')
    tet2 = g.input('protect_stock', 'TET2 enzyme from the oxidation reaction', K.CATALYST)
    bgt = g.input('protect_bgt', 'BGT oxidation enhancer in the same reaction', K.CATALYST)
    oxidation = g.input('protect_conditions', 'TET2 buffer, oxidation supplement, diluted iron(II) sulfate and DTT (printed unit unresolved), 37 °C for one hour',
                        K.CONDITION)
    protected = g.product('protect_product', 'Selected protected DNA classes within the oxidation mixture',
                          K.MOLECULAR, state=linked_strands(bridge_umis, protected=True))
    g.react('protect', 'Oxidize and glucosylate modified cytosines in one TET2/BGT reaction',
            S.CHEMICAL_CONVERSION, ((x, R.TEMPLATE), (tet2, R.CATALYST), (bgt, R.CATALYST),
                                    (oxidation, R.CONDITION)), (protected,))
    x = protected
    op('stop', 'Stop the shared oxidation reaction', S.QUENCHING, 'Source Stop Reagent',
       'Stopped oxidation mixture', state=x.state)
    clean('oxidation_clean','Source0.75xAMPure/elute16ul')
    op('denature', 'Denature the purified DNA with formamide and heat', S.THERMAL_TREATMENT,
       '4 µL formamide added to the 16 µL oxidation eluate, 85 °C for ten minutes, then ice',
       'Two separated strand classes with covalently linked native and copy intervals',
       state=separated_strands(bridge_umis, deaminated=False))
    op('deaminate','Add68ulwater/10ulbuffer/1ulAPOBEC/1ulBSA;37C3h',S.CHEMICAL_CONVERSION,'SourceAPOBEC/E7125S','SourceconvertednativeDNAcontaininguracil and protectedcopyclasses; conversionfractions/offproducts unassigned',state=separated_strands(bridge_umis, deaminated=True))
    clean('converted_clean', 'Purify converted DNA with 0.75× AMPure XP and elute in 16 µL')
    conversion_handoff = g.input(
        'converted_pcr_volume', 'Reported PCR input: 20 µL converted library',
        K.CONDITION, source='Published Library amplification Methods, PMC12135180 line 95')
    pcr_template = g.product(
        'converted_pcr_template', 'Converted DNA carried from the eluate into PCR',
        K.MOLECULAR, state=x.state)
    g.react('allocate_converted_pcr_template', 'Carry the recovered converted DNA into PCR',
            S.GENERIC, ((x, R.TEMPLATE), (conversion_handoff, R.CONDITION)), (pcr_template,),
            changes_molecule=False, source=conversion_handoff.source,
            reason='The supplement reports a 16 µL eluate. The main Methods report 20 µL into '
                   'PCR. An intervening volume adjustment is unassigned.')
    g.declare_reviewed_scope((conversion_handoff.id, 'allocate_converted_pcr_template'),
                             'Published Supplementary Methods, APOBEC deamination, line 24, '
                             'and Library amplification Methods, PMC12135180 line 95.')
    x = pcr_template
    primer_source = 'Roche KAPA KR0408 v8.17, pp. 1–2 and 5, KK2623 (07958994001)'
    primer_mix = g.input('pcr_primer_mix', 'One KAPA KK2623 library-amplification primer mix',
                         K.MOLECULAR, source=primer_source)
    p5 = g.product('pcr_oligo_0', 'P5-targeting primer in the KK2623 mix', K.OLIGO)
    p7 = g.product('pcr_oligo_1', 'P7-targeting primer in the KK2623 mix', K.OLIGO)
    g.react('pcr_primer_components', 'Identify the two primer components in the same stock',
            S.GENERIC, ((primer_mix, R.TEMPLATE),), (p5, p7),
            changes_molecule=False, source=primer_source)
    q5u_source = ('Methyl-CODEC Library amplification and NEB M0515 product instructions. '
                  'The article specifies 25 µL with M0515; the vendor supplies an enzyme '
                  'and separate reaction buffer. The study reaction formulation remains open.')
    q5u_stock = g.input('pcr_stock', 'Q5U-containing contribution reported as 25 µL',
                        K.MOLECULAR, source=q5u_source)
    polymerase = g.product('pcr_polymerase', 'Source Q5U Hot Start DNA polymerase contribution',
                           K.CATALYST)
    g.react('pcr_stock_inventory', 'Identify the catalyst contribution from the reported Q5U supply',
            S.GENERIC, ((q5u_stock, R.TEMPLATE),), (polymerase,), changes_molecule=False,
            source=q5u_source)
    g.declare_reviewed_scope(('pcr_stock_inventory',), q5u_source)
    amplified_view = Scene()
    for name in ('first', 'second'):
        strand = x.state.strands[name]
        daughter = [
            replace(part, top='T', name='representative thymine in an amplified descendant')
            if part.name == 'representative unmodified site' else part
            for part in strand.segs
        ]
        amplified_view.strand(name, daughter,
                              label=f'INFERRED — same-polarity amplified descendant of the {name} class')
        amplified_view.note(name, 'The template-derived UMI is preserved in the represented '
                                  'descendant. Exact commercial primer boundaries remain open.')
    amplified = g.product('pcr_product', 'Amplified DNA reporting copied uracil as thymine',
                          K.MOLECULAR, state=amplified_view)
    g.react('pcr', 'Amplify the converted library', S.PCR,
            ((x, R.TEMPLATE), (polymerase, R.CATALYST), (p5, R.STRUCTURAL), (p7, R.STRUCTURAL)),
            (amplified,), source=q5u_source,
            geometry=PCRGeometry.unavailable(
                x.state, reason='Figure S1A and Table S1 locate the P5 and P7-derived regions on the '
                                'selected converted single strands. The Roche KK2623 data sheet '
                                'names those targets. Exact primer lengths, sequences and occupied '
                                'first-copy contacts remain unresolved.'))
    g.annotate(SourceDiscrepancy(
        'pcr', 'Volume of the converted DNA supplied to library amplification',
        (SourceClaim('Published Library amplification Methods, PMC12135180 line 95',
                     '20 µL Methyl-CODEC library molecules enter PCR.'),
         SourceClaim('Published Supplementary Methods, APOBEC deamination, line 24',
                     'The converted library is eluted in 16 µL after cleanup.')),
        'Carry the recovered converted DNA forward to PCR.',
        'Both amounts refer to the transition from post-conversion purification to amplification.',
        'Any intervening dilution, pooling, or additional transfer remains unassigned.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    for arm, extension, reciprocal in _conditional_first_contacts(x.state):
        g.annotate(DetailView(
            "pcr", f"INFERRED — conditional {arm} contact on a converted single strand",
            "The canonical full-arm oligo checks the depicted Figure S1A/Table S1 terminal region. "
            "The Roche KK2623 data sheet identifies the target class; the exact primer footprint "
            "in that stock has not been assigned.",
            state=extension,
        ))
        g.annotate(DetailView(
            "pcr", f"INFERRED — reciprocal contact after the {arm} reference extension",
            "The opposite arm is present on the computed first copy, which retains the "
            "template-derived UMI and copies uracil as the complementary base A. "
            "The commercial primer footprint and the study product remain unresolved.",
            state=reciprocal,
        ))
    x = amplified
    clean('pcr_clean_first', 'First 0.65× AMPure XP purification after PCR')
    clean('pcr_clean', 'Second 0.65× AMPure XP purification, with 20 µL final elution')
    qc('qubit','SourceQubitdsDNAHSQC')
    qc('agilent','SourceAgilentHighSensitivityDNAQC')
    qc_source = 'Published PMC12135180, Library amplification Methods, line 95'
    g.declare_reviewed_scope(('qubit', 'agilent'), qc_source)
    run_source = 'Published PMC12135180, Sequencing Methods, line 99, NA12878 samples'
    sequencer = g.input('novaseq_s4', 'NovaSeq S4, no index cycles',
                        K.CONDITION, source=run_source)
    library = g.product('library', 'Selected NA12878 library submitted for paired acquisition',
                        K.LIBRARY, state=x.state)
    g.react('loading', 'Submit the retained NA12878 library to the NovaSeq S4',
            S.GENERIC, ((x, R.TEMPLATE), (sequencer, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'loading', library.id), run_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 169, 'Read 2': 169},
        read_uses={
            'Read 1': 'Classify the mate as protected for product 1 or converted for product 2.',
            'Read 2': 'Classify the mate as converted for product 1 or protected for product 2.',
        },
        limitation=READOUT,
    ))
    g.declare_reviewed_scope(
        ('input', 'shear_stock', 'shear', 'shear_clean_condition', 'shear_clean'),
        'Published Methyl-CODEC Methods, PMC12135180 line 77, NA12878 DNA, Covaris and AMPure workup.')
    g.declare_reviewed_scope(
        ('end_clean_condition', 'end_clean', 'ligate_stock', 'ligate_oligo_0', 'ligate',
         'ligation_clean_condition', 'ligation_clean'),
        'Published Supplementary Methods, End-repair/dA-tailing and ligation, and Table S1, '
        'kit reagents, quadruplex oligos and cleanup; native seals remain open.')
    g.declare_reviewed_scope(
        ('copy', 'copy_buffer', 'copy_nt_components', 'copy_nt_mix', 'copy_stock',
         'copy_clean_condition', 'copy_clean'),
        'Published Methods, PMC12135180 line 87, Phi29 strand-displacing extension and cleanup.')
    g.declare_reviewed_scope(
        ('protect', 'protect_bgt', 'protect_conditions', 'protect_stock', 'stop', 'stop_stock',
         'oxidation_clean_condition', 'oxidation_clean', 'denature', 'denature_stock',
         'deaminate', 'deaminate_stock', 'converted_clean_condition', 'converted_clean'),
        'Published Supplementary Methods, enzymatic methyl conversion, TET2/BGT, '
        'formamide and APOBEC with their specified workups.')
    g.declare_reviewed_scope(
        ('pcr_primer_mix', 'pcr_primer_components', 'pcr_stock', 'pcr',
         'pcr_clean_first', 'pcr_clean_first_condition', 'pcr_clean', 'pcr_clean_condition'),
        'Published Methods, PMC12135180 line 95 and Supplementary Methods, Library amplification; '
        'Roche KR0408 v8.17 pp. 1–2 and 5 for KK2623 primer roles. Exact occupied contacts remain open.')
    g.add_source_item(SourceItem(
        'pending', 'Native adapter assembly, post-conversion PCR handoff and occupied contacts',
        'Supplementary Figure S1 and Table S1 support representative terminal and bridge '
        'contacts. Exact native quadruplex seals, USER products and occupied PCR contacts '
        'remain open. Supplementary Methods give a 16 µL converted eluate and Main Methods '
        'give 20 µL into PCR. The intervening allocation and Q5U assembly are unassigned. '
        'The selected NA12878 Methods establish two 169-base mates with no index cycles. '
        'Exact loaded sequencing-primer contacts remain open.'))
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('USERafterligationcleanup',g.steps['user'].inputs[0].material,'ligation_clean_kept')
    c('Phi29usesUSERproduct',g.steps['copy'].inputs[0].material,'user_product')
    c('Oxidationbeforedeamination',g.steps['denature'].inputs[0].material,'oxidation_clean_kept')
    c('PCRusesconvertedDNA',g.steps['pcr'].inputs[0].material,'converted_pcr_template')
    for name in ('first', 'second'):
        separated = g.materials['denature_product'].state.strands[name].segs
        converted = g.materials['converted_pcr_template'].state.strands[name].segs
        amplified = g.materials['library'].state.strands[name].segs
        c(f'Only the representative native site changes from C to U to T in {name}',
          [(before.top, after.top, daughter.top)
           for before, after, daughter in zip(separated, converted, amplified)
           if before.top != after.top or after.top != daughter.top],
          [('C', 'U', 'T')])
    c('QCisindependent',g.terminals['agilent_assay'].disposition,Disposition.QC)
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
