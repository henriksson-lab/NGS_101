"""Photoselective sequencing: photocaged tagmentation through the sequenced library."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from nextera import ADAPTOR_S5,ADAPTOR_S7,ME,ME_RC,TAGMENTATION_GAP
from tagmentation import compact_gapped_duplex
from illumina import P5,P7
from page import head, info
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (AnnotationSlot, Disposition, InputRole, MaterialKind, ProtocolGraph, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, SequencingPlan, StepKind, Terminal)
from protocol_model import role
import seqprimers as sp
TITLE='Photoselective sequencing (PSS)'
PAGE_FILE = 'pss.html'
SOURCE = 'Mangiameli et al. 2023, doi:10.1038/s41592-023-01845-8, Methods: Library amplification and quantification'
FINAL_KAPA_SOURCE = ('Roche KR0405 v9.17, September 2017, pp. 1–2 and 6–7; '
                     'PSS Methods, Library amplification and quantification')
READ_PRIMERS = tuple(sp.NEXTERA[key] for key in ('R1', 'R2', 'I1'))
READ_LENGTHS = {'Read 1': 60, 'Read 2': 60, 'Index 1 (i7)': 20}
ARCHIVE_NOTE = (
    'The matched dentate gyrus replicate 1 archive SRR23613189 reports variable stored mates '
    'averaging 51.12 and 51.13 bases on NextSeq 500. The published acquisition uses '
    '60 bases per mate. The archive index mask and cause of the length difference remain open.'
)

SOURCE_ORDERINGS={
'PSS1':'/5Alex546N//iSpPC/TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG',
'PSS2':'/5Alex546N//iSpPC/GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG',
'PSS3':'/5phos/C*T*G*T*C*T*C*T*T*A*T*A*C*A*/3ddC/',
'PSS4':'AATGATACGGCGACCACCGAGATCTACACCTCTCTAT',
'PSS5':'CAAGCAGAAGACGGCATACGAGATBBBBBBBBCGACTGACTCT',
'PSS6':'TGCCGACGAATAGAGAGGTGTAG/3ddC/',
'PSS7':'CCCACGAGACAGAGTCAGTCG/3ddC/',
'PSS8':'AATGATACGGCGACCACCGAGAT',
'PSS9':'CAAGCAGAAGACGGCATACGAGAT'}

def seq(name):
    return {'PSS1':ADAPTOR_S5,'PSS2':ADAPTOR_S7,'PSS3':ME_RC[:15],'PSS4':P5+'CTCTCTAT','PSS5':P7+'B'*8+'CGACTGACTCT','PSS6':'TGCCGACGAATAGAGAGGTGTAGC','PSS7':'CCCACGAGACAGAGTCAGTCGC','PSS8':P5[:23],'PSS9':P7}[name]

def inventory(name):
    sc=Scene();parts=[] if name=='PSS5' else [Segment(name,seq(name))]
    if name=='PSS5':parts=[Segment('P7',P7),Segment('source_known_index_placeholder','B'*8,placeholder=True,feature=feature('pss_sample','sample_index','unknown'),note='Bmeansknownsamplebarcode,notIUPACnonA;exactindexnotselected'),Segment('source_tail','CGACTGACTCT')]
    sc.strand(name,parts,mod5='Alexa546/photocleavable linker'if name in {'PSS1','PSS2'}else'P'if name=='PSS3'else'',mod3='ddC'if name in {'PSS3','PSS6','PSS7'}else'')
    return sc

def source_blocked_adapter(name):
    """Inventory pairing only; no claim of actual loaded Tn5 stoichiometry."""
    if name not in {'PSS1','PSS2'}:raise ValueError('Only two source tagmentation oligos')
    sc=Scene();body=seq(name);sc.strand('long',[Segment('handle',body[:-19]),Segment('ME',body[-19:-15]),Segment('ME_paired',body[-15:])],mod5='Alexa546/photocleavable linker')
    sc.anneal('short',[Segment('source_short',seq('PSS3'),note='First14sourcepositionsPS;lastCis/3ddC/modifiednucleotide')],to='long',pair=('source_short','ME_paired'),mod5='P',mod3='ddC')
    return sc

def ligation_interface(side):
    """Source oligo complementarity only; no ordered preparation/product claim.

    Terminal ddC is an explicit extra base outside the two tested splint arms;
    its pairing/occupancy is not asserted against an upstream handle/barcode.
    """
    if side not in {'P5','P7'}:raise ValueError('P5 or P7')
    substrate,adapter,splint,n=('PSS1','PSS4','PSS6',9)if side=='P5'else('PSS2','PSS5','PSS7',10)
    a=seq(adapter);spl=seq(splint);tail=len(spl)-n-1
    sc=Scene();sc.strand('splint',[Segment('substrate_arm',spl[:n]),Segment('adapter_arm',spl[n:-1]),Segment('terminal_ddC','C',note='Source/3ddC/;outsideassertedpairedarms')],mod3='ddC')
    sc.anneal('substrate',[Segment('cleaved_handle',seq(substrate)[:n]),Segment('handle_remainder',seq(substrate)[n:]),Segment('DNA_remainder','[DNA context unassembled]',placeholder=True)],to='splint',pair=('cleaved_handle','substrate_arm'),mod5='P')
    parts=([Segment('P7',P7),Segment('sample_code','B'*8,placeholder=True,feature=feature('pss_sample','sample_index','unknown'))]if side=='P7'else[Segment('adapter_prefix',a[:-tail])])+[Segment('ligation_tail',a[-tail:])]
    sc.anneal('adapter',parts,to='splint',pair=('ligation_tail','adapter_arm'),unpaired=('P7','sample_code')if side=='P7'else('adapter_prefix',))
    if sc.strands['substrate'].span('cleaved_handle')[1]!=sc.strands['adapter'].span('ligation_tail')[0]:raise ValueError('Source complementary arms must meet at adjacent nick')
    return sc

UPSTREAM_SOURCE = ('Mangiameli et al. 2023, published Methods: Anneal adapters, Load Tn5 transposase, '
                   'In situ library preparation, Photoselection, Reverse crosslinking and library '
                   'purification (Nature Methods 20:686–694, publisher PDF; text identical to the '
                   'author-archived version of record, lines 1572–1705); Results '
                   'lines 164–185 and Fig. 1a; Extended Data Table 1 (PSS1–PSS3)')
CAGED = 'Alexa546-iSpPC'


def caged_adapter_pair():
    """Both annealed tagmentation adapters as separate groups; PSS3 pairs ME bases 5–19."""
    sc = Scene()
    for name, body in (('PSS1', seq('PSS1')), ('PSS2', seq('PSS2'))):
        sc.strand(name, [Segment(name + ' handle', body[:-len(ME)]), Segment('ME 5′ bases', ME[:4]),
                         Segment('ME paired by PSS3', ME[4:])], mod5=CAGED, label=name)
        sc.anneal(name + ' PSS3', [Segment('PSS3', seq('PSS3'))], to=name,
                  pair=('PSS3', 'ME paired by PSS3'), mod5='P', mod3='ddC', label='PSS3')
    return sc


def tagmented_fragment(*, uncaged):
    """Selected PSS1/PSS2-ended Tn5 product with both nine-base gaps preserved.

    The transferred strands carry the photocaged 5′ heads until targeted illumination
    reveals a 5′ phosphate (published Results and Fig. 1a). PSS3 pairs only the last
    15 ME bases, so each recessed genomic 3′ end still faces a nine-base gap.
    """
    stagger = Segment('Tn5 9-bp duplication', 'N' * TAGMENTATION_GAP, 'insert', placeholder=True)
    insert = Segment('Accessible mouse genomic DNA', 'N' * 12, 'insert', placeholder=True)
    shared, = complement_segments((insert,))
    head = 'P' if uncaged else CAGED
    sc = Scene()
    sc.strand('PSS1 strand', [Segment('PSS1 handle', seq('PSS1')[:-len(ME)]), Segment('ME 5′ bases', ME[:4]),
                              Segment('ME paired by PSS3', ME[4:]), stagger, insert],
              mod5=head, label='PSS1-transferred strand')
    sc.anneal('PSS2 strand', [Segment('PSS2 handle', seq('PSS2')[:-len(ME)]), Segment('ME 5′ bases', ME[:4]),
                              Segment('ME paired by PSS3', ME[4:]), stagger, shared],
              to='PSS1 strand', pair=(shared.name, insert.name), mod5=head,
              label='PSS2-transferred strand')
    for short, partner in (('PSS3 left', 'PSS1 strand'), ('PSS3 right', 'PSS2 strand')):
        sc.anneal(short, [Segment('PSS3', seq('PSS3'))], to=partner,
                  pair=('PSS3', 'ME paired by PSS3'), mod5='P', mod3='ddC', label='')
    return compact_gapped_duplex(sc, top='PSS1 strand', bottom='PSS2 strand',
                                 left_short='PSS3 left', right_short='PSS3 right',
                                 gap_nt=TAGMENTATION_GAP)


def add_upstream(graph):
    """Photocaged in situ tagmentation through recovery of the uncaged fragment library."""
    src = UPSTREAM_SOURCE
    oligos = [graph.input(name.lower(), name + ' (Extended Data Table 1)', MaterialKind.OLIGO,
                          state=inventory(name), source=src) for name in ('PSS1', 'PSS2', 'PSS3')]
    anneal = graph.input('adapter_annealing', '25 µM PSS1, 25 µM PSS2, 50 µM PSS3 in 10 mM Tris, '
                         '50 mM NaCl; 85→20 °C over about 1 h', MaterialKind.CONDITION, source=src)
    adapters = graph.product('caged_adapters', 'Annealed photocaged tagmentation adapters',
                             MaterialKind.ADAPTER, state=caged_adapter_pair(), source=src)
    graph.react('anneal_adapters', 'Anneal the blocked mosaic end to both photocaged adapters',
                StepKind.HYBRIDIZATION, ((oligos[0], InputRole.TEMPLATE), (oligos[1], InputRole.TEMPLATE),
                                         (oligos[2], InputRole.STRUCTURAL), (anneal, InputRole.CONDITION)),
                (adapters,), source=src)
    section = graph.input('brain_section', 'Fixed, permeabilized mouse brain section '
                          '(dentate gyrus experiment)', MaterialKind.BIOLOGICAL, primary=True, source=src)
    tn5 = graph.input('tn5', 'In-house purified Tn5 transposase', MaterialKind.CATALYST, source=src)
    tagment_conditions = graph.input(
        'tagmentation_conditions', 'Adapters loaded into 16.8 µM Tn5 (2:1:1 with dilution buffer, '
        '30 min RT); loaded Tn5 diluted 1:12 in reaction buffer; 37 °C 3 h, protected from light',
        MaterialKind.CONDITION, source=src)
    caged = graph.product('caged_fragments', 'Photocaged in situ fragment library',
                          MaterialKind.MOLECULAR, state=tagmented_fragment(uncaged=False),
                          source=src, inferred=True)
    graph.react('tagment', 'Tagment accessible chromatin with photocaged adapters in situ',
                StepKind.TAGMENTATION, ((section, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                                        (tn5, InputRole.CATALYST), (tagment_conditions, InputRole.CONDITION)),
                (caged,), source=src)
    stop = graph.input('tagmentation_stop', '50 mM EDTA in PBS, 37 °C 30 min; 5 µM DRAQ5 nuclear '
                       'stain and PBS wash', MaterialKind.CONDITION, source=src)
    stopped = graph.product('stopped_fragments', 'Stopped, stained in situ fragment library',
                            MaterialKind.MOLECULAR, state=caged.state, source=src, inferred=True)
    graph.react('stop_tagmentation', 'Stop transposition and stain nuclei for imaging',
                StepKind.QUENCHING, ((caged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), changes_molecule=False, source=src)
    light = graph.input('targeted_illumination', '405 nm laser targeted to the selected regions '
                        '(1 mW at the objective)', MaterialKind.CONDITION, source=src)
    selected = graph.product('photoselected_fragments', 'Fragments uncaged in the illuminated region; '
                             'fragments outside it stay caged in the same sample',
                             MaterialKind.MOLECULAR, state=tagmented_fragment(uncaged=True),
                             source=src, inferred=True)
    graph.react('photoselect', 'Cleave the photocaged heads in the selected region, revealing 5′ phosphates',
                StepKind.CHEMICAL_CONVERSION, ((stopped, InputRole.TEMPLATE), (light, InputRole.CONDITION)),
                (selected,), source=src)
    protease = graph.input('reverse_crosslink_protease', 'Proteinase K (1:50)', MaterialKind.CATALYST,
                           source=src)
    digestion = graph.input('reverse_crosslink_buffer', '50 mM Tris pH 8, 50 mM NaCl, 0.2% SDS; '
                            '55 °C for 8–16 h, protected from light', MaterialKind.CONDITION, source=src)
    released = graph.product('released_fragments', 'DNA released from the digested sample',
                             MaterialKind.MOLECULAR, state=selected.state, source=src, inferred=True)
    graph.react('reverse_crosslink', 'Digest the sample and reverse crosslinks to release the fragments',
                StepKind.DEPROTEINIZATION, ((selected, InputRole.TEMPLATE), (protease, InputRole.CATALYST),
                                            (digestion, InputRole.CONDITION)), (released,), source=src)
    column = graph.input('fragment_column', 'NucleoSpin Gel and PCR Clean-Up column; two elutions '
                         '(20 µL then 16 µL) in 10 mM Tris pH 8', MaterialKind.SELECTION, source=src)
    recovered = graph.product('uncaged_fragments', 'Recovered photoselected fragment library',
                              MaterialKind.MOLECULAR, state=selected.state, source=src, inferred=True)
    column_waste = graph.product('fragment_column_waste', 'Column flow-through and wash fractions',
                                 MaterialKind.WASTE)
    graph.react('purify_fragments', 'Recover the released fragments on a silica column',
                StepKind.CLEANUP, ((released, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (recovered, column_waste), changes_molecule=False, source=src)
    graph.discard(column_waste, 'Outside the recovered eluate.')
    graph.declare_reviewed_scope(tuple(o.id for o in oligos) + (
        anneal.id, 'anneal_adapters', section.id, tn5.id, tagment_conditions.id, 'tagment', stop.id,
        'stop_tagmentation', light.id, 'photoselect', protease.id, digestion.id, 'reverse_crosslink',
        column.id, 'purify_fragments'), src)
    return recovered


def partial_amplicon():
    return Construct([
        Segment('PSS4 side of the partial amplicon', seq('PSS4')),
        Segment('PSS1 handle', seq('PSS1')),
        role('mouse chromatin-accessibility insert'),
        Segment('Complement of PSS2 handle', revcomp(seq('PSS2'))),
        Segment('Complement of PSS5 tail', revcomp('CGACTGACTCT')),
        Segment('Complement of sample index', 'B' * 8, placeholder=True,
                feature=feature('pss_sample', 'sample_index', 'unknown')),
        Segment('Complement of PSS9 binding site', revcomp(seq('PSS9'))),
    ], name='Selected duplex after partial amplification')


def ligated_end_candidates():
    """Conditional sealed termini derived from the two locally checked splint registers."""
    scene = Scene()
    for side in ('P5', 'P7'):
        paired = ligation_interface(side)
        adapter = paired.strands['adapter'].segs
        fragment = paired.strands['substrate'].segs
        scene.strand(side, (*adapter, *fragment),
                     label=f'INFERRED — selected {side} end at intended splinted junction')
        scene.junction(side, adapter[-1].name, fragment[0].name, 'inferred secondary adapter seal')
    return scene


def protocol_graph():
    graph = ProtocolGraph('PSS photoselected chromatin library',
                          authority=SOURCE, representation='published_instance')
    duplex = partial_amplicon()
    precursor = ligated_end_candidates()
    ligation_source = 'Mangiameli et al. published Adapter ligation Methods, text lines 1720–1724'
    selected = add_upstream(graph)
    adapters = graph.input('secondary_adapters', 'Secondary adapter stock referred to as PSS4/PSS5',
                           MaterialKind.ADAPTER, source=ligation_source)
    splints = graph.input('secondary_splints', 'Splint stock referred to as PSS6/PSS7',
                          MaterialKind.OLIGO, source=ligation_source)
    ligase = graph.input('secondary_t7_ligase', 'Source T7 DNA ligase',
                         MaterialKind.CATALYST, source=ligation_source)
    ligated = graph.product('ligation_products', 'Selected mouse-brain chromatin ligation mixture',
                            MaterialKind.MOLECULAR, state=precursor, source=ligation_source, inferred=True)
    graph.react('ligate_secondary_adapters', 'Ligate secondary adapters to the uncaged fragments',
                StepKind.LIGATION,
                ((selected, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (splints, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (ligated,),
                source=ligation_source, geometry=AdapterLigationGeometry.unavailable(
                    'Extended Data Table 1 supports the two splint contacts shown in the closed '
                    'reference: each splint pairs the uncaged 5′-phosphorylated PSS1 or PSS2 '
                    'handle with the 3′ end of PSS4 or PSS5. The Methods label the stocks ISS4–ISS6 '
                    '(a published naming discrepancy), so the occupied ends in the reaction are '
                    'not drawn as an assigned junction.',
                    selected.state))
    graph.declare_reviewed_scope((adapters.id, splints.id, ligase.id,
                                  'ligate_secondary_adapters'), ligation_source)
    beads = graph.input('ligation_cleanup_beads', 'AMPure XP for post-ligation recovery',
                        MaterialKind.SELECTION, source=ligation_source)
    tris = graph.input('ligation_elution_tris', '10 mM Tris used for post-ligation elution',
                       MaterialKind.CONDITION, source=ligation_source)
    recovered = graph.product('recovered_ligation_products', 'Post-ligation AMPure eluate',
                              MaterialKind.MOLECULAR, state=ligated.state)
    wash = graph.product('ligation_cleanup_waste', 'Material outside the retained eluate',
                         MaterialKind.WASTE)
    graph.react('recover_ligated_dna', 'Recover ligated DNA by AMPure cleanup and Tris elution',
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
                                   (tris, InputRole.CONDITION)),
                (recovered, wash), changes_molecule=False, source=ligation_source)
    graph.discard(wash, 'Bead and wash fractions outside the recovered eluate.')
    eluate = graph.product('ligation_eluate', 'Transferred 20 µL eluate for the initial PCR',
                           MaterialKind.MOLECULAR, state=recovered.state)
    remainder = graph.product('ligation_eluate_remainder', 'Eluate outside the 20 µL transfer',
                              MaterialKind.MOLECULAR, state=recovered.state)
    graph.react('transfer_ligation_eluate', 'Transfer 20 µL to a fresh PCR tube',
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (eluate, remainder),
                changes_molecule=False, source=ligation_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The study describes only the transferred volume.'))
    graph.declare_reviewed_scope((ligated.id, beads.id, tris.id, 'recover_ligated_dna',
                                  'transfer_ligation_eluate'), ligation_source)
    forward = graph.input('forward', 'PSS8 production primer', MaterialKind.OLIGO, state=inventory('PSS8'))
    reverse = graph.input('reverse', 'PSS9 production primer', MaterialKind.OLIGO, state=inventory('PSS9'))
    mix = graph.input('mix', 'NEBNext High-Fidelity 2× PCR Master Mix', MaterialKind.MOLECULAR)
    polymerase = graph.product('mix_polymerase', 'Polymerase from the production master mix',
                               MaterialKind.CATALYST)
    mix_components = graph.product('mix_components', 'Other constituents of the same master mix',
                                   MaterialKind.MOLECULAR)
    graph.react('mix_inventory', 'Identify the co-present production master mix contributions',
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (polymerase, mix_components),
                changes_molecule=False, source=SOURCE)
    production_reagents = (
        (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
        (polymerase, InputRole.CATALYST), (mix_components, InputRole.STRUCTURAL),
    )
    # The 72 °C hold displaces the 3′-blocked PSS3 and extends each recessed genomic 3′ end
    # across the nine-base gap, the mosaic end, the handle and the ligated secondary adapter.
    filled = graph.product('gap_filled', 'Gap-filled full-length duplex in the initial PCR mixture',
                           MaterialKind.MOLECULAR, state=duplex, inferred=True)
    graph.react('gap_fill', 'INFERRED — fill both gaps across the ligated adapters during the initial hold', StepKind.EXTENSION,
                ((eluate, InputRole.TEMPLATE), *production_reagents), (filled,),
                source=SOURCE)
    partial = graph.product('partial', 'Partially amplified ATAC library after five initial cycles',
                            MaterialKind.MOLECULAR, state=duplex)
    graph.react('initial_pcr', 'Perform five PCR cycles in the same initial mixture',
                StepKind.PCR, ((filled, InputRole.TEMPLATE), *production_reagents), (partial,),
                geometry=PCRGeometry.unavailable(
                    filled.state, reason='The named primers and master mix are present during the preceding hold. '
                    'The first occupied contacts on individual gap-filled molecules remain open. '
                    'Both sites are checked on the duplex recovered after these initial cycles.'))

    retained = graph.product('retained_preamp', 'Original partially amplified library retained for continuation',
                             MaterialKind.MOLECULAR, state=duplex)
    sample = graph.product('qpcr_aliquots', 'Portions supplied to separate analytical qPCR reactions',
                           MaterialKind.QC, state=duplex)
    graph.react('sample_qpcr', 'Take aliquots for qPCR from the partial amplification',
                StepKind.SPLIT, ((partial, InputRole.TEMPLATE),), (retained, sample))
    geometry = PCRGeometry.exact(
        duplex, PCRPrimer(forward.label, seq('PSS8')), PCRPrimer(reverse.label, seq('PSS9')),
        statement='Both exact PSS8/PSS9 sites lie on the adapter arms of a selected previously amplified duplex.')
    assay_primers = tuple(
        graph.input('qpcr_'+name.lower(), name+' added to the analytical qPCR reactions',
                    MaterialKind.OLIGO, state=inventory(name))
        for name in ('PSS8', 'PSS9')
    )
    assay_mix = graph.input('qpcr_mix', 'NEBNext High-Fidelity 2× PCR Master Mix for analytical replicates',
                            MaterialKind.CATALYST)
    sybr = graph.input('qpcr_sybr', 'SYBR Green for separate cycle-estimation qPCR', MaterialKind.CONDITION)
    assay_water = graph.input('qpcr_water', 'Water added separately to the analytical qPCR',
                              MaterialKind.CONDITION, source=SOURCE)
    analytical = graph.product('qpcr_products', 'DNA and reagents in the analytical qPCR products',
                               MaterialKind.QC, state=duplex)
    cycles = graph.product('cycle_count', 'Additional cycle count from the analytical fluorescence trace',
                           MaterialKind.CONDITION)
    graph.react('estimate_cycles', 'Run the separate technical qPCR replicates to estimate additional cycles',
                StepKind.PCR, ((sample, InputRole.TEMPLATE),
                               *((primer, InputRole.STRUCTURAL) for primer in assay_primers),
                               (assay_mix, InputRole.CATALYST), (sybr, InputRole.CONDITION),
                               (assay_water, InputRole.CONDITION)),
                (analytical, cycles), geometry=geometry, source=SOURCE)
    graph.mark_terminal(Terminal(analytical.id, Disposition.QC,
                                 'The original partially amplified library remains separate.'))

    amplified = graph.product('amplified', 'Library after additional amplification cycles',
                              MaterialKind.MOLECULAR, state=duplex)
    graph.react('resume_pcr', 'Return the original partially amplified library to the thermocycler',
                StepKind.PCR,
                ((retained, InputRole.TEMPLATE), *production_reagents, (cycles, InputRole.CONDITION)),
                (amplified,), geometry=geometry)
    beads = graph.input('beads', 'AMPure XP post-PCR cleanup', MaterialKind.CONDITION)
    library = graph.product('library', 'Eluted library for quantification and sequencing',
                            MaterialKind.LIBRARY, state=duplex)
    waste = graph.product('cleanup_remainder', 'Physically separated cleanup fraction', MaterialKind.WASTE)
    graph.react('cleanup', 'Recover the final library eluate', StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.CONDITION)), (library, waste))
    graph.discard(waste, 'Outside the recovered library eluate.')
    quantification = graph.product('final_quantification_aliquot', 'Aliquot for final KAPA library quantification',
                                   MaterialKind.QC, state=duplex)
    sizing = graph.product('final_size_aliquot', 'Aliquot for final Bioanalyzer sizing',
                           MaterialKind.QC, state=duplex)
    sequencing_stock = graph.product('sequencing_stock', 'Quantified and size-checked sequencing stock',
                                     MaterialKind.LIBRARY, state=duplex)
    graph.react('allocate_final_qc', 'Reserve analytical aliquots and retain the sequenceable library',
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),),
                (quantification, sizing, sequencing_stock), changes_molecule=False, source=SOURCE)
    kit = graph.input('final_quant_kit', 'KAPA Library Quantification Kit KK4835 / 07960204001',
                      MaterialKind.MOLECULAR, source=FINAL_KAPA_SOURCE)
    primer_stock = graph.product('final_quant_primer_stock', 'Kit quantification primer premix',
                                 MaterialKind.MOLECULAR)
    qpcr_master = graph.product('final_quant_master', 'ABI Prism SYBR FAST qPCR master mix',
                                MaterialKind.CATALYST)
    standards = graph.product('final_quant_standards', 'Reference kit DNA standards for separate wells',
                              MaterialKind.MOLECULAR, inferred=True)
    graph.react('final_quant_inventory', 'Identify the primer premix, master mix and standards',
                StepKind.GENERIC, ((kit, InputRole.TEMPLATE),),
                (primer_stock, qpcr_master, standards), changes_molecule=False, source=FINAL_KAPA_SOURCE)
    analytical_primers = (PCRPrimer('KAPA Primer 1', P5[:20]), PCRPrimer('KAPA Primer 2', P7[:21]))
    primer_materials = []
    for number, primer in enumerate(analytical_primers, 1):
        order = Scene()
        order.strand(primer.name, [Segment(primer.name, primer.sequence)])
        primer_materials.append(graph.product(
            f'final_quant_primer_{number}', primer.name, MaterialKind.OLIGO, state=order,
        ))
    graph.react('final_quant_primers', 'Identify the two oligos in the analytical primer premix',
                StepKind.GENERIC, ((primer_stock, InputRole.TEMPLATE),), tuple(primer_materials),
                changes_molecule=False, source=FINAL_KAPA_SOURCE)
    reagents = tuple((primer, InputRole.STRUCTURAL) for primer in primer_materials) + (
        (qpcr_master, InputRole.CATALYST),
    )
    assayed = graph.product('final_quant_assayed', 'Final sample-well qPCR products and reagents',
                            MaterialKind.QC)
    signal = graph.product('final_quant_signal', 'Final library qPCR sample-well signal',
                           MaterialKind.CONDITION)
    graph.react('final_quantify', 'Measure an aliquot of the purified library by KAPA qPCR',
                StepKind.PCR, ((quantification, InputRole.TEMPLATE), *reagents), (assayed, signal),
                geometry=PCRGeometry.exact(
                    duplex, *analytical_primers,
                    statement='Both vendor oligos pair on the selected final PSS duplex. The '
                              'order and pairing use the reference kit specification.'),
                source=FINAL_KAPA_SOURCE)
    standard_wells = graph.product('final_quant_standard_wells', 'Separate standard-well material',
                                  MaterialKind.QC, inferred=True)
    curve = graph.product('final_quant_curve', 'Reference standard curve', MaterialKind.CONDITION,
                          inferred=True)
    graph.react('final_quant_calibrate', 'INFERRED — assay the kit standards in separate wells',
                StepKind.GENERIC, ((standards, InputRole.TEMPLATE), *reagents), (standard_wells, curve),
                changes_molecule=False, source=FINAL_KAPA_SOURCE)
    result = graph.product('final_library_concentration', 'Analytical library concentration estimate',
                           MaterialKind.QC)
    graph.react('final_quant_result', 'Read the final library concentration against the reference curve',
                StepKind.GENERIC, ((signal, InputRole.CONDITION), (curve, InputRole.CONDITION)),
                (result,), changes_molecule=False, source=FINAL_KAPA_SOURCE)
    for material in (assayed, standard_wells, result):
        graph.mark_terminal(Terminal(material.id, Disposition.QC, 'Separate from the sequencing stock.'))
    graph.declare_reviewed_scope((kit.id, 'final_quant_inventory', 'final_quant_primers',
                                  'final_quantify', 'final_quant_calibrate', 'final_quant_result'),
                                 FINAL_KAPA_SOURCE)
    sizing_source = 'Published PSS Methods, Library quantification and Sequencing'
    bioanalyzer = graph.input('bioanalyzer', 'Bioanalyzer fragment sizing',
                              MaterialKind.CONDITION, source=sizing_source)
    sized = graph.product('measured_fragment_sizes', 'Measured size profile of the library aliquot',
                          MaterialKind.QC, source=sizing_source)
    graph.react('size_library_aliquot', 'Measure the fragment sizes using the analytical aliquot',
                StepKind.GENERIC, ((sizing, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
                (sized,), changes_molecule=False, source=sizing_source)
    graph.mark_terminal(Terminal(sized.id, Disposition.QC, 'Separate analytical sizing result.'))
    nextseq = graph.input('nextseq_500', 'Illumina NextSeq 500', MaterialKind.CONDITION,
                          source=sizing_source)
    submitted = graph.product('library_at_acquisition', 'Retained library for standard Nextera readout',
                              MaterialKind.LIBRARY, state=sequencing_stock.state, source=sizing_source)
    graph.react('submit_library', 'Submit the retained library for sequencing',
                StepKind.GENERIC, ((sequencing_stock, InputRole.TEMPLATE), (nextseq, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=sizing_source)
    graph.declare_reviewed_scope((bioanalyzer.id, 'size_library_aliquot', nextseq.id,
                                  'submit_library', submitted.id), sizing_source)
    graph.sequence(submitted, SequencingPlan(
        library=duplex, primers=READ_PRIMERS, acquired_roles=tuple(READ_LENGTHS),
        read_lengths=READ_LENGTHS,
        limitation='The published Methods specify standard Nextera sequencing primers and '
                   'NextSeq 500 reads. Sites are computed for the selected duplex; the '
                   'study sample-index member and insert are unassigned. ' + ARCHIVE_NOTE))
    graph.declare_reviewed_scope(
        ('ligation_eluate','gap_fill','gap_filled','initial_pcr','sample_qpcr','forward','reverse','mix','mix_inventory','qpcr_pss8','qpcr_pss9','qpcr_mix','qpcr_sybr','qpcr_water','estimate_cycles','cycle_count','resume_pcr','beads','cleanup','library','allocate_final_qc','sequencing_stock'), SOURCE,
    )
    graph.add_source_item(SourceItem(
        'selected_uncaging_and_native_ends', 'Selected mouse-brain uncaging and native end occupancy',
        'Published Photoselection and Adapter ligation Methods identify uncaged substrate. '
        'The opening graph takes this recovered fraction as input. Native paired ends and '
        'the complete assembly before that handoff remain open.'))
    graph.add_source_item(SourceItem(
        'iss_stock_mapping', 'Actual ISS oligo stock assignments',
        'Adapter ligation names PSS4–PSS7 and then uses ISS identifiers, with ISS5 appearing '
        'twice. Extended Data Table 1 establishes the PSS orders and pairable splint arms.'))
    graph.add_source_item(SourceItem(
        'selected_pss5', 'Selected mouse-brain sample-to-PSS5 index assignment',
        'Supplementary Table 1 groups study samples. Supplementary Table 2 enumerates '
        'indexed ordering variants. Their sample-specific linkage remains open.'))
    graph.cover_source_item(SourceCoverage(
        'selected_uncaging_and_native_ends', 'modelled', 'photoselect',
        'Reviewed 2026-12-20: published Methods (Anneal adapters, Load Tn5 transposase, In situ '
        'library preparation, Photoselection, Reverse crosslinking and library purification) and '
        'Results lines 164–185 with Fig. 1a. The graph now starts at the fixed brain section and '
        'models PSS1/PSS2/PSS3 annealing, in situ Tn5 transfer with both nine-base gaps, the 405 nm '
        'cleavage that reveals 5′ phosphates and column recovery. Insert bases and the fraction of '
        'same-adapter end classes stay unassigned.'))
    graph.cover_source_item(SourceCoverage(
        'iss_stock_mapping', 'modelled', 'ligate_secondary_adapters',
        'The Adapter ligation paragraph names PSS4/PSS5 adapters and PSS6/PSS7 splints, then lists '
        'ISS4, ISS5 and ISS6 in the annealing mix and adds indexed ISS5 separately. The model uses '
        'the four Extended Data Table 1 oligos named in the same paragraph and declares the label '
        'conflict as a published discrepancy.'))
    graph.cover_source_item(SourceCoverage(
        'selected_pss5', 'excluded', reason=(
            'Reviewed 2026-12-20: Supplementary Table 1 (all four sheets) lists samples, SRA '
            'experiments and scripts without a PSS5 index column; Supplementary Table 2 lists the '
            'indexed PSS5 orders. No source links a sample to an index, so the eight-base sample '
            'barcode stays a placeholder with an explicit open-value label.')))
    graph.annotate(SourceDiscrepancy(
        'ligate_secondary_adapters', 'Secondary adapter stocks carry two naming schemes',
        (SourceClaim('Published Methods, Adapter ligation, first sentence',
                     'Secondary adapters PSS4 and PSS5 are ligated using splints PSS6 and PSS7 '
                     '(Extended Data Table 1, Supplementary Table 2)'),
         SourceClaim('Published Methods, Adapter ligation, annealing master mix',
                     'the mix lists ISS4, ISS5 and ISS6; uniquely indexed ISS5 is then added '
                     'per sample')),
        'The model uses PSS4, indexed PSS5, PSS6 and PSS7 from Extended Data Table 1.',
        'Only the PSS names have printed sequences, and their splint arms pair with the uncaged '
        'PSS1/PSS2 handles and the PSS4/PSS5 3′ ends. ISS5 appears twice, once in the shared mix '
        'and once as the indexed per-sample stock.',
        'Which ISS label denotes PSS7, and whether the shared-mix ISS5 is a splint, is not stated.'))
    return graph


def render_page():
    from protocol_views import SequencingReadout, assemble_page
    graph = protocol_graph()
    route = workflow_from_protocol_graph(
        graph, 'library_at_acquisition',
        omit_unchanged={'stop_tagmentation', 'purify_fragments', 'recover_ligated_dna',
                        'transfer_ligation_eluate', 'sample_qpcr', 'cleanup',
                        'allocate_final_qc', 'submit_library'})
    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>Photoselective sequencing</h1>',
        '<p>Photoselective sequencing (PSS) tagments chromatin in a tissue section with Tn5 '
        'adapters whose 5′ ends are blocked by a photocleavable fluorophore. Illuminating chosen '
        'regions with 405 nm light removes the block and leaves a 5′ phosphate. After the DNA is '
        'purified, only those uncaged fragments can accept splinted secondary adapters, so only '
        'they are amplified and sequenced. <a href="#sequencing-readout">Jump to the sequencing '
        'readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/s41592-023-01845-8">Mangiameli et al., Nature Methods '
        '(2023)</a> · <a href="01_chem.html">Research notes and source evidence</a></p>',
        info('All oligos are printed in Extended Data Table 1. The Tn5 end geometry, the splint '
             'contacts and the PCR contacts are inferred from those orders. The page follows one '
             'PSS1/PSS2-ended fragment from the dentate gyrus experiment; its insert bases and '
             'eight-base sample index are not assigned.'),
        AnnotationSlot.INTRO,
        '<h2>From the brain section to the selected library</h2>',
        workflow_panel(route),
        '<details><summary>Full preparation, adapter annealing and amplification</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_at_acquisition')),
        '</details>',
        '<details><summary>Source splint contacts at the two adapter ends</summary>',
        *(panel(ligation_interface(side).rows(), caption=f'{side} ligation contact reference') for side in ('P5', 'P7')),
        '</details>',
        '<details><summary>Final KAPA library quantification</summary>',
        info('The article prints Roche catalog number 0796020400. Roche lists the matching '
             'Illumina/ABI kit as 07960204001, KK4835. The graph follows the September 2017 '
             'reference sheet. The study lot and standard-well layout remain unassigned.'),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'final_quant_assayed', stop_steps={'allocate_final_qc'},
        )),
        '</details>',
        SequencingReadout(
            'library_at_acquisition',
            caption='INFERRED — selected PSS library with standard Nextera read and index primers',
            after_html=('<p>' + ARCHIVE_NOTE + ' <a href="https://www.ncbi.nlm.nih.gov/sra/'
                        'SRR23613189">Archive record</a></p>')),
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    c=Check()
    c('WholePSS1','/5Alex546N//iSpPC/'+seq('PSS1'),SOURCE_ORDERINGS['PSS1'])
    c('WholePSS2','/5Alex546N//iSpPC/'+seq('PSS2'),SOURCE_ORDERINGS['PSS2'])
    c('WholemodifiedshortME','/5phos/'+'*'.join(seq('PSS3')[:-1])+'*/3ddC/',SOURCE_ORDERINGS['PSS3'])
    c('WholePSS4',seq('PSS4'),SOURCE_ORDERINGS['PSS4'])
    c('WholePSS5pattern',seq('PSS5'),SOURCE_ORDERINGS['PSS5'])
    c('WholePSS6',seq('PSS6')[:-1]+'/3ddC/',SOURCE_ORDERINGS['PSS6'])
    c('WholePSS7',seq('PSS7')[:-1]+'/3ddC/',SOURCE_ORDERINGS['PSS7'])
    c('WholePSS8',seq('PSS8'),SOURCE_ORDERINGS['PSS8'])
    c('WholePSS9',seq('PSS9'),SOURCE_ORDERINGS['PSS9'])
    for n in ('PSS1','PSS2'):c(n+'sourceblockedshortpairs',source_blocked_adapter(n).strands['short'].mod3,'ddC')
    for side in ('P5','P7'):
        sc=ligation_interface(side)
        c(side+'sourcecomplementaryarmsadjacent',sc.strands['substrate'].span('cleaved_handle')[1],sc.strands['adapter'].span('ligation_tail')[0])
        c(side+'ddCretainedoutsidepairedarms',(sc.strands['splint'].segs[-1].top,sc.strands['splint'].mod3),('C','ddC'))
    c('Barcodeplaceholderstructured',inventory('PSS5').strands['PSS5'].segs[1].feature.role,'sample_index')
    graph = protocol_graph()
    c('Analytical products terminate in QC', graph.terminals['qpcr_products'].disposition, Disposition.QC)
    c('The original library, not the analytical aliquot, reenters PCR',
      graph.steps['resume_pcr'].inputs[0].material, 'retained_preamp')
    c('Final recovery consumes the resumed-PCR output', graph.steps['cleanup'].inputs[0].material, 'amplified')
    index_span, = sp.feature_spans(graph.materials['library'].state, READ_PRIMERS, READ_LENGTHS)
    c('The Nextera Index 1 read covers the shifted PSS5 sample barcode',
      (index_span.read, index_span.cycle_start, index_span.cycle_end), ('Index 1 (i7)', 12, 19))
    ends = graph.materials['ligation_products'].state.strands
    c('Conditional ligated P7 arm preserves the eight-base sample region',
      tuple((part.feature.id, len(part.top)) for part in ends['P7'].segs if part.feature),
      (('pss_sample', 8),))
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'sra-SRX19498041-full.xml',
                     'Original SRA XML for mouse dentate gyrus replicate 1')
    if have(c, archive):
        import xml.etree.ElementTree as ET
        record = ET.parse(archive.path)
        reads = record.findall(".//RUN[@accession='SRR23613189']/Statistics/Read")
        c('Matched archive varies in both mate lengths',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [('51.12', '5.58'), ('51.13', '5.57')])
    c('Publication gate accounts for every source item', graph.publication_problems(), [])
    c('Uncaging reveals 5′ phosphates on both transferred strands',
      tuple(graph.materials['uncaged_fragments'].state.strands[s].mod5 for s in ('PSS1 strand', 'PSS2 strand')),
      ('P', 'P'))
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()
if __name__=='__main__':selftest()
