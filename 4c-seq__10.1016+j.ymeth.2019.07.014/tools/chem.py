"""Protocol-owned representative two-step 4C-seq declaration."""
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Segment, Scene, circle_rows, feature, oligo, revcomp
from circular import CircularizationGeometry
from pcr import PCRGeometry, PCRPrimer
from restriction import RestrictionEnzyme
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import Drawing, molecule, role

PCR_PRIMER_EXCEPTIONS={('inverse_pcr' if i==1 else f'inverse_pcr_{i}'):('Krijger et al. Section 3.4 prints only the universal reading and non-reading tails; their 3′ viewpoint arms (and optional spacer) are designed for each viewpoint, so no single primer sequence applies to the representative template.') for i in range(1,5)}
TITLE='4C-seq — two-step inverse-PCR contact libraries'
NOTES='01_4c_seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.ymeth.2019.07.014">Krijger et al., Methods (2020)</a>, original author-hosted protocol, Sections 3–6 and Table 1.'
SUMMARY='Primary restriction/proximity ligation creates 3C contacts. A second digest and dilute ligation make circles; outward viewpoint PCR followed by indexed universal PCR prepares sequencing libraries.'
CAVEAT=('INFERRED — the diagram represents the published DpnII/Csp6I example combination and the Table 1 index 1–12 primer architecture. These are explicit representative choices, not a universal enzyme pair or an assigned experiment. Viewpoint genomic arms and the optional spacer are designed per viewpoint, and the six-base index is chosen per sample from Table 1; none of these is fixed in this representative drawing. '
        'Other printed reverse primers 13–27 contain two extra physical bases that are not index cycles; those variants are not silently collapsed into this endpoint. '
        'The selected secondary digest and circle show the local Csp6I ends and restored site. Genomic restriction-site positions and inverse-PCR contacts remain open. Self-ligation and undigested products can amplify; their analytical exclusion is not physical removal.')
READING_TAIL='TACACGACGCTCTTCCGATCT'
NONREADING_TAIL='ACTGGAGTTCAGACGTGTGCTCTTCCGATCT'
FORWARD2=il.P5+il.TRUSEQ_READ1[4:]
REVERSE2_ARM=il.TRUSEQ_READ2[:23]
INDEX=Segment('six-base sample i7 index','N'*6,'cbc',placeholder=True,feature=feature('sample_i7','sample_index','unknown'),inferred=True)
FORWARD1=Construct((Segment('published reading tail',READING_TAIL,'r1'),role('optional 0–5-base design spacer'),role('viewpoint reading genomic arm')),name='reading inverse-PCR oligo')
REVERSE1=Construct((Segment('published non-reading tail',NONREADING_TAIL,'r2'),role('viewpoint non-reading genomic arm')),name='non-reading inverse-PCR oligo')
FIRST_AMPLICON=Construct((Segment('reading tail',READING_TAIL,'r1'),role('optional 0–5-base design spacer'),role('viewpoint reading genomic arm'),role('captured contact DNA'),role('opposite viewpoint genomic region'),Segment('non-reading tail reverse complement',revcomp(NONREADING_TAIL),'r2')),name='INFERRED — representative-viewpoint first inverse-PCR product')
FORWARD2_OLIGO=Construct((Segment('source second-round forward',FORWARD2,'p5'),),name='source universal PCR2 forward')
REVERSE2=Construct((Segment('P7',il.P7,'p7'),INDEX,Segment('source reverse primer arm',REVERSE2_ARM,'r2')),name='Table 1 index 1–12 reverse family (one six-base index per sample)')
FINAL_LIBRARY=Construct((Segment('source forward completion',FORWARD2,'p5',inferred=True),*FIRST_AMPLICON.segments[1:-1],Segment('complete read2-side reverse complement',revcomp(il.TRUSEQ_READ2),'r2',inferred=True),INDEX,Segment('P7 reverse complement',il.P7_RC,'p7',inferred=True)),name='INFERRED — representative single-index 4C library')
FINAL_CAPTION='INFERRED — representative library completed by the Table 1 universal forward and index 1–12 reverse family. Read 1 (TruSeq Read 1 primer) enters the optional spacer, viewpoint genomic primer and captured reporter; the TruSeq index primer reads the six-base i7 index.'
# Table 1 names the TruSeq Read 1 and TruSeq index sequencing-primer hybridization
# sites carried by the second-round primers; the standard primers are located by sequence.
SEQ_PRIMERS=sp.standard_primers(FINAL_LIBRARY,('Read 1','Index 1 (i7)'))
SEQUENCING_ENDING='Section 6 describes single-read 50-base HiSeq or 75-base MiniSeq/NextSeq runs as generally sufficient, depending on viewpoint primer placement. The index is six bases in Table 1.'
SEQUENCING_LIMITATION=('Table 1 names the TruSeq Read 1 and TruSeq index sequencing-primer sites; the standard Illumina primers are shown on them. '
                       'Section 6 gives 50- or 75-base single reads as examples and does not state the number of index cycles; the physical Table 1 index is six bases.')
READ_LENGTHS={'Read 1':75}
READ_USES={'Read 1':'include','Index 1 (i7)':'demultiplex'}

def oligos():
    return ('Reading inverse-PCR tail: 5′-'+READING_TAIL+'-[optional 0–5-base spacer]-[viewpoint arm]-3′',
            'Non-reading inverse-PCR tail: 5′-'+NONREADING_TAIL+'-[viewpoint arm]-3′',
            'Table 1 second-round universal forward: 5′-'+FORWARD2+'-3′',
            'Table 1 index 1–12 reverse family: 5′-'+il.P7+'-[6-base index]-'+REVERSE2_ARM+'-3′')

def separate_classes(label, names):
    sc=Scene()
    for i,name in enumerate(names): sc.strand(str(i),[role(name)],label=name)
    return sc

def contact_scene():
    return molecule('INFERRED — representative 3C contact',(role('viewpoint fragment'),role('reporter fragment')),junctions=(('viewpoint fragment','reporter fragment','primary proximity-ligation junction'),))

CSP6I = RestrictionEnzyme("Csp6I", "GTAC", 1, 3)


def secondary_digest_reference():
    """Selected contact-bearing duplex between two Csp6I sites."""
    def strand(insert):
        return [
            Segment("Csp6I 5′ cohesive end", CSP6I.overhang),
            Segment("Paired left edge", CSP6I.site[CSP6I.bottom_cut:]),
            insert,
            Segment("Paired right edge", CSP6I.site[:CSP6I.top_cut]),
        ]

    scene = Scene()
    scene.strand("top", strand(Segment("Contact DNA", "X" * 24, placeholder=True)),
                 label="INFERRED Csp6I-trimmed contact fragment", mod5="P")
    scene.anneal("bottom", strand(Segment("Opposite contact DNA", "x" * 24, placeholder=True)),
                 to="top", pair=("Opposite contact DNA", "Contact DNA"), mod5="P")
    for name in ("top", "bottom"):
        scene.overhang(name, "Csp6I 5′ cohesive end", polarity=CSP6I.end, owner="substrate")
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority='Krijger original Sections 3–6/Table 1; representative DpnII/Csp6I and index 1–12 branch')
    fixed=g.input('fixed_chromatin','formaldehyde-fixed chromatin',MaterialKind.BIOLOGICAL,state=separate_classes('fixed chromatin',('viewpoint region','proximally crosslinked chromatin')),primary=True)
    re1=g.input('primary_restriction','DpnII, representative source example',MaterialKind.CATALYST)
    dig=g.product('digested','primary restriction fragments',MaterialKind.MOLECULAR,state=separate_classes('digested chromatin',('viewpoint restriction fragment','other restriction fragments')))
    g.react('primary_digest','Digest fixed chromatin with chosen primary enzyme',StepKind.DIGESTION,((fixed,InputRole.TEMPLATE),(re1,InputRole.CATALYST)),(dig,))
    lig=g.input('ligase','source T4 DNA ligase',MaterialKind.CATALYST)
    contact=g.product('contact','representative proximity-ligated 3C DNA',MaterialKind.MOLECULAR,state=contact_scene(),inferred=True)
    g.react('proximity_ligation','INFERRED — representative contact after source proximity ligation',StepKind.PROXIMITY_LIGATION,((dig,InputRole.TEMPLATE),(lig,InputRole.CATALYST)),(contact,))
    reversal=g.input('crosslink_reversal','source Proteinase K for crosslink reversal',MaterialKind.CATALYST)
    free=g.product('deproteinized','de-crosslinked 3C DNA',MaterialKind.MOLECULAR,state=contact.state)
    g.react('reverse_crosslinks','Reverse crosslinks',StepKind.DEPROTEINIZATION,((contact,InputRole.TEMPLATE),(reversal,InputRole.CATALYST)),(free,))
    beads=g.input('template_cleanup','source P-bead template purification',MaterialKind.SELECTION)
    clean=g.product('clean_3c','purified 3C DNA',MaterialKind.MOLECULAR,state=free.state)
    wash=g.product('template_wash','template purification wash material',MaterialKind.WASTE)
    g.react('purify_3c','Purify de-crosslinked 3C DNA',StepKind.CLEANUP,((free,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(clean,wash));g.discard(wash,'Source P-bead procedure discards washes before DNA elution.')
    re2=g.input('secondary_restriction','Csp6I, representative source example',MaterialKind.CATALYST)
    trimmed=g.product('secondary_fragments','secondary-digested 3C DNA',MaterialKind.MOLECULAR,state=secondary_digest_reference(),inferred=True)
    g.react('secondary_digest','Trim 3C DNA with chosen second enzyme',StepKind.DIGESTION,((clean,InputRole.TEMPLATE),(re2,InputRole.CATALYST)),(trimmed,))
    heat = g.input('secondary_heat_inactivation', 'Section 4.7 Csp6I heat inactivation',
                   MaterialKind.CONDITION)
    inactivated = g.product('secondary_inactivated', 'Secondary digest after enzyme inactivation',
                            MaterialKind.MOLECULAR, state=trimmed.state)
    g.react('inactivate_secondary', 'Heat-inactivate the secondary restriction enzyme',
            StepKind.THERMAL_TREATMENT, ((trimmed, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
            (inactivated,), changes_molecule=False)
    closure_source = g.authority + ", Section 4.7 steps 2–3"
    aliquot = g.product('second_ligation_qc_sample', 'Analytical template aliquot for Qubit',
                        MaterialKind.QC, state=inactivated.state)
    retained = g.product('second_ligation_stock', 'Template retained for dilute ligation',
                         MaterialKind.MOLECULAR, state=inactivated.state, inferred=True)
    g.react('allocate_second_ligation_qc', 'Take a template portion for Qubit quantification',
            StepKind.SPLIT, ((inactivated, InputRole.TEMPLATE),), (aliquot, retained),
            changes_molecule=False, source=closure_source)
    assay = g.input('second_ligation_qubit', 'Qubit dsDNA BR assay', MaterialKind.CONDITION)
    measured = g.product('assayed_second_ligation_qc', 'Assayed analytical material',
                         MaterialKind.QC)
    concentration = g.product('second_ligation_concentration', 'Measured DNA concentration',
                               MaterialKind.CONDITION)
    g.react('measure_second_ligation_stock', 'Quantify the analytical aliquot',
            StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
            (measured, concentration), changes_molecule=False, source=closure_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Assayed material remains outside ligation.'))
    second_ligase = g.input('second_ligase', 'Fresh ligase for the second ligation',
                            MaterialKind.CATALYST)
    dilution = g.input('second_ligation_diluent', 'Ligation buffer and water for dilute closure',
                       MaterialKind.CONDITION)
    circle_parts=Construct((role('viewpoint-side region'),role('primary contact junction'),role('reporter region'),Segment('Restored Csp6I junction',CSP6I.site,inferred=True)),name='INFERRED — representative 4C circle')
    circ=g.product('circle','INFERRED — representative recircularized 4C template',MaterialKind.MOLECULAR,state=Drawing(tuple(circle_rows(circle_parts))),inferred=True)
    g.react('recircularize', 'INFERRED — close selected fragments in the dilute ligation',
            StepKind.CIRCULARIZATION, ((retained, InputRole.TEMPLATE),
                                       (second_ligase, InputRole.CATALYST),
                                       (dilution, InputRole.CONDITION),
                                       (concentration, InputRole.CONDITION)), (circ,),
            geometry=CircularizationGeometry.known(
                'double-strand intramolecular ligation',
                statement='Section 4.7 dilute-ligates secondary fragments. For two selected '
                          'Csp6I ends, the 5′ TA overhangs pair and sealing restores GTAC. '
                          'Genomic flanking bases depend on the chosen viewpoint and are not drawn.'), source=closure_source)
    g.declare_reviewed_scope(('allocate_second_ligation_qc', assay.id, 'measure_second_ligation_stock',
                              second_ligase.id, dilution.id), closure_source)
    ready=g.product('clean_circle','purified 4C circle template',MaterialKind.MOLECULAR,state=circ.state,inferred=True)
    wash2=g.product('circle_wash','circle purification wash material',MaterialKind.WASTE)
    g.react('purify_circle','Purify 4C template',StepKind.CLEANUP,((circ,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(ready,wash2));g.discard(wash2,'Source Section 4.8 repeats template purification.')
    f1=g.input('reading_primer','reading inverse-PCR primer: printed tail plus viewpoint-specific arm',MaterialKind.OLIGO,state=FORWARD1)
    r1=g.input('nonreading_primer','non-reading inverse-PCR primer: printed tail plus viewpoint-specific arm',MaterialKind.OLIGO,state=REVERSE1)
    pol=g.input('polymerase','Expand Long Template Polymerase mix',MaterialKind.CATALYST)
    first_pcr_source = g.authority + ", Section 5.2, Step 1, typical four-reaction preparation"
    first_buffer = g.input('first_pcr_buffer', '5 µL of 10× PCR buffer I per tube',
                           MaterialKind.CONDITION, source=first_pcr_source)
    first_dntp = g.input('first_pcr_dntp', '1 µL of 10 mM dNTP per tube',
                         MaterialKind.MOLECULAR, source=first_pcr_source)
    first_water = g.input('first_pcr_water', 'Milli-Q water to 50 µL per tube',
                          MaterialKind.CONDITION, source=first_pcr_source)
    first_program = g.input(
        'first_pcr_program',
        '94 °C for 2 min; 16 cycles of 94 °C for 10 s, primer-specific annealing '
        'for 1 min and 68 °C for 3 min; 68 °C for 5 min',
        MaterialKind.CONDITION, source=first_pcr_source,
    )
    g.declare_reviewed_scope(
        (first_buffer.id, first_dntp.id, first_water.id, first_program.id),
        first_pcr_source,
    )
    aliquots = [
        g.product(f'first_pcr_template_{number}', f'200 ng of purified 4C template for first PCR {number}',
                  MaterialKind.MOLECULAR, state=ready.state, inferred=ready.inferred)
        for number in range(1, 5)
    ]
    unallocated = g.product('first_pcr_template_remainder', 'Source template outside the four selected aliquots',
                            MaterialKind.MOLECULAR, state=ready.state)
    g.react('allocate_inverse_pcrs', 'Allocate four independent first-PCR templates', StepKind.SPLIT,
            ((ready, InputRole.TEMPLATE),), (*aliquots, unallocated), source=first_pcr_source)
    g.mark_terminal(Terminal(unallocated.id, Disposition.UNRESOLVED, 'The protocol does not state the amount or later use of this remainder.'))
    g.declare_reviewed_scope(('allocate_inverse_pcrs',), first_pcr_source)
    first_pcr_view = Scene.duplex(
        FIRST_AMPLICON.segments, label=FIRST_AMPLICON.name,
        unpaired=tuple(part.name + "'" for part in FIRST_AMPLICON if part.is_role_token()),
    )
    first_pcr_view.strand("PCR companions", [
        role("possible self-ligation products, alternative amplicons and unused primers")
    ], label="Other molecular classes in a first-PCR mixture")
    amplicons = []
    geometry = PCRGeometry.unavailable(
        ready.state, reason='Figure 2 establishes outward orientation on the circular precursor. Table 3 gives one '
        'demultiplexing primer per example. A read-demultiplexing sequence alone does not determine '
        'the complete order and occupied sites of the matched primer pair.')
    for number, template in enumerate(aliquots, 1):
        suffix = '' if number == 1 else f'_{number}'
        product = g.product('first_amplicon' + suffix, f'First-PCR mixture {number}',
                            MaterialKind.MOLECULAR, state=first_pcr_view, inferred=True)
        amplicons.append(product)
        step = 'inverse_pcr' + suffix
        g.react(step, f'INFERRED — outward viewpoint PCR {number}', StepKind.PCR,
                ((template, InputRole.TEMPLATE), (f1, InputRole.STRUCTURAL),
                 (r1, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
                 (first_buffer, InputRole.CONDITION), (first_dntp, InputRole.STRUCTURAL),
                 (first_water, InputRole.CONDITION), (first_program, InputRole.CONDITION)),
                (product,),
                geometry=geometry, source=first_pcr_source)
        g.declare_reviewed_scope((step,), first_pcr_source)
    pooled = g.product('first_pcr_pool', 'Physical pool of first-PCR products',
                       MaterialKind.MOLECULAR, state=first_pcr_view, inferred=True)
    g.react('pool_first_pcr', 'Pool all completed first-PCR reactions', StepKind.POOL,
            tuple((product, InputRole.TEMPLATE) for product in amplicons), (pooled,),
            changes_molecule=False, source=first_pcr_source)
    g.declare_reviewed_scope(('pool_first_pcr',), first_pcr_source)
    # A branch through the representative target class within the actual pool.
    # The source split allocates material by volume, not by product identity.
    cleanup_aliquot = g.product('first_pcr_cleanup_aliquot', '50 μL first-PCR pool aliquot',
                                MaterialKind.MOLECULAR, state=pooled.state, inferred=True)
    stored = g.product('first_pcr_stored', 'Remaining pooled first-PCR product',
                       MaterialKind.MOLECULAR, state=pooled.state, inferred=True)
    g.react('allocate_first_pcr', 'Allocate an aliquot from the pooled first-PCR reactions',
            StepKind.SPLIT, ((pooled, InputRole.TEMPLATE),), (cleanup_aliquot, stored))
    g.mark_terminal(Terminal(stored.id, Disposition.STORED,
                             'Section 5.2 stores the remaining pooled PCR product at −20 °C.'))
    ampure=g.input('ampure','source 0.8x AMPure first-PCR cleanup',MaterialKind.SELECTION)
    ampclean=g.product('first_clean','purified first-PCR amplicon',MaterialKind.MOLECULAR,state=FIRST_AMPLICON,inferred=True)
    pw=g.product('first_pcr_wash','first-PCR cleanup wash material',MaterialKind.WASTE)
    g.react('cleanup_first_pcr','Clean first-PCR products',StepKind.CLEANUP,((cleanup_aliquot,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),(ampclean,pw));g.discard(pw,'Source Section 5.2 performs AMPure cleanup; no selective removal of every byproduct asserted.')
    second_pcr_source = g.authority + ", Section 5.2, Step 4"
    second_input = g.product('second_pcr_input', '5 µL purified first-PCR product for second PCR',
                             MaterialKind.MOLECULAR, state=ampclean.state, inferred=True)
    purified_remainder = g.product('first_clean_remainder', 'Untransferred purified first-PCR product',
                                   MaterialKind.MOLECULAR, state=ampclean.state, inferred=True)
    g.react('allocate_second_pcr', 'Withdraw purified first-PCR product for the second PCR',
            StepKind.SPLIT, ((ampclean,InputRole.TEMPLATE),), (second_input,purified_remainder),
            changes_molecule=False, source=second_pcr_source)
    g.mark_terminal(Terminal(purified_remainder.id, Disposition.UNRESOLVED,
                             'The remaining purified material has no assigned use in Section 5.2.'))
    g.declare_reviewed_scope(('allocate_second_pcr',), second_pcr_source)
    f2=g.input('forward2','source universal second-PCR forward',MaterialKind.OLIGO,state=FORWARD2_OLIGO,inferred=True)
    r2=g.input('reverse2','source index 1–12 second-PCR reverse family',MaterialKind.OLIGO,state=REVERSE2,inferred=True)
    lib=g.product('library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY,inferred=True)
    geom=PCRGeometry.exact(second_input.state,PCRPrimer('second forward',FORWARD2,anneal_nt=len(READING_TAIL)),PCRPrimer('second reverse family',REVERSE2.top(),anneal_nt=20),statement='Source universal tails/Table 1; inward binding recomputed on the representative-viewpoint first amplicon, with the per-sample index drawn as six N.')
    g.react('second_pcr','INFERRED — source second PCR completes representative index 1–12 library',StepKind.PCR,((second_input,InputRole.TEMPLATE),(f2,InputRole.STRUCTURAL),(r2,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(lib,),geometry=geom)
    column=g.input('final_cleanup','source QIAquick PCR purification',MaterialKind.SELECTION)
    out=g.product('purified_library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY,inferred=True)
    cw=g.product('final_wash','column flow-through/washes',MaterialKind.WASTE)
    g.react('purify_library','Purify completed library',StepKind.CLEANUP,((lib,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(out,cw));g.discard(cw,'Source second-PCR purification discards column flow-through/washes.')
    g.sequence(out,SequencingPlan(library=FINAL_LIBRARY,primers=SEQ_PRIMERS,acquired_roles=('Read 1','Index 1 (i7)'),read_lengths=READ_LENGTHS,read_uses=READ_USES,read_length_basis='recommended',limitation=SEQUENCING_LIMITATION))
    g.declare_reviewed_scope(('fixed_chromatin','primary_restriction','primary_digest','ligase','proximity_ligation','crosslink_reversal','reverse_crosslinks','template_cleanup','purify_3c','secondary_restriction','secondary_digest','secondary_heat_inactivation','inactivate_secondary','recircularize','purify_circle','reading_primer','nonreading_primer','polymerase','allocate_first_pcr','ampure','cleanup_first_pcr','forward2','reverse2','second_pcr','library','final_cleanup','purify_library','purified_library'),g.authority)
    return g.require_publishable()
