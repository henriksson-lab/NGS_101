"""Private HybriSeq reporter preparation; published source-owned probe/barcode inventory."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from assembly_geometry import pcr_product
from page import head
TITLE='HybriSeq: selected standard96well DNA-probe reporter preparation'
AUTHORITY='Published PMC12365068 lines 125–190, published MOESM3 Data 1/2/6–9 selected oligos and MOESM1 Supplementary Figure 4 validation. Native production PCR orders remain open.'
ARCHIVE = DepositedReadLayout('SRR32763745', (('Read 1', 81), ('Read 2', 69)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR32763745')
LEFT=TRUSEQ_READ2[14:]
RIGHT='GCTTTAAGGCCGGTCCTAGC'
L='CAGAAATGCTGCTGCAAGAGTTAGAGCGCC';RGT='TATGTAGCTGTGGCTGGCTCATGAGTTGCT'
LINK1='CGAATGCTCTGGCCTGCTAGGACCGGCCTT';LINK2='CTCAAGCACGTGGATAGTCGTACGCCGATG'
Q1=revcomp(LINK1[15:]);Q2=revcomp(LINK2[15:])
BC1='AGGCCAGAGCATTCG'+'CAGAAGA'+'CATCGGCGTACGACT'
BC2='ATCCACGTGCTTGAG'+'CAGAAGA'+'GTGGCCGATGTTTCG'
BC3=TRUSEQ_READ1[9:]+'GACCAAA'+'CGAAACATCGGCCAC'
# Standard Illumina adapter primers (user rule 2026-12-20): the study names a P5 reverse and a
# P7 forward primer without printing them. Both extend the partial Read 1 / Read 2 sites
# that the published round 3 primers and left probe handle carry.
P5_PRIMER = Construct([Segment('P5 flow-cell arm', P5, inferred=True),
                       Segment('Read 1 site', TRUSEQ_READ1[4:], inferred=True)], name='P5 reverse primer')
P7_PRIMER = Construct([Segment('P7 flow-cell arm', P7, inferred=True),
                       Segment('Read 2 site', TRUSEQ_READ2, inferred=True)], name='P7 forward primer')
READ1_PRIMER = sp.custom('Read 1', 'TruSeq Read 1 (inferred contact)', TRUSEQ_READ1,
                         'Illumina Adapter Sequences 1000000002694; contact inferred')
READ2_PRIMER = sp.custom('Read 2', 'TruSeq Read 2 (inferred contact)', TRUSEQ_READ2,
                         'Illumina Adapter Sequences 1000000002694; contact inferred')
PCR_PRIMER_EXCEPTIONS = {
    'round3': 'The published Cell barcoding Methods add a forward primer with KAPA ReadyMix '
              'to each round 3 well. Neither the Methods nor Supplementary Data 1–10 print its '
              'sequence; the well-specific reverse primers are modelled.',
}
SOURCE_ORDERINGS={'left_common':LEFT,'right_common':'N'*8+RIGHT,'linker1':LINK1+'/3Phos/','linker2':LINK2+'/3Phos/','quencher1':Q1,'quencher2':Q2,'bc1_A1':BC1,'bc2_A1':BC2,'bc3_A1':BC3}
def probe_scene():
    s=Scene();s.strand('left',[Segment('left_handle',LEFT),Segment('left_target',L)])
    s.anneal('rna',[Segment('rna_right',revcomp(RGT).replace('T','U'),inferred=True),Segment('rna_left',revcomp(L).replace('T','U'),inferred=True)],to='left',pair=('rna_left','left_target'),unpaired=('rna_right',))
    s.anneal('right',[Segment('right_target',RGT),Segment('probe_umi','N'*8,placeholder=True,feature=feature('hybri_probe_umi','umi','random')),Segment('right_handle',RIGHT)],to='rna',pair=('right_target','rna_right'),unpaired=('probe_umi','right_handle'),mod5='P')
    s.ligation_end('left','left_target',kind='splinted',polarity='3-prime',owner='substrate',text='SourceadjacentDNAprobe3OH; RNAcomplement is inferredfromprovidedprobe arms')
    s.ligation_end('right','right_target',kind='splinted',polarity='5-prime',owner='adapter',text='SourcePNKrightprobe5P; wholebiologicaltarget/junctionunassembled');return s

def barcode_scene(n):
    pre,tail,link=('AGGCCAGAGCATTCG','CATCGGCGTACGACT',LINK1)if n==1 else('ATCCACGTGCTTGAG','GTGGCCGATGTTTCG',LINK2)
    s=Scene();s.strand('barcode',[Segment('bc_prefix',pre),Segment('cbc','N'*7,placeholder=True,feature=feature('hybri_bc'+str(n),'cell_barcode','unknown')),Segment('bc_tail',tail)],mod5='P')
    s.anneal('linker',[Segment('link_stem',link[:15]),Segment('link_overhang',link[15:])],to='barcode',pair=('link_stem','bc_prefix'),unpaired=('link_overhang',),mod3='P')
    s.ligation_end('barcode','bc_prefix',kind='splinted',polarity='5-prime',owner='adapter',text='SourcePNK5P donor; linker3P blocks its own3end, partialacceptorcontextunassembled')
    return s

def barcode_join(n, retained):
    donor = BC1 if n == 1 else BC2
    linker = LINK1 if n == 1 else LINK2
    recipient_key = "selected reporter" if n == 1 else "reporter"
    recipient_parts = retained.strands[recipient_key].segs
    recipient = "".join(part.top for part in recipient_parts)
    stem = 15
    ready = Scene()
    ready.strand('linker', [Segment('donor splint arm', linker[:stem]),
                            Segment('recipient splint arm', linker[stem:])], mod3='phosphate')
    recipient_tip = Segment('reporter 3′ arm', recipient[-len(linker[stem:]):])
    donor_tip = Segment('barcode 5′ arm', donor[:stem])
    ready.anneal('reporter', [recipient_tip], to='linker',
                 pair=(recipient_tip.name, 'recipient splint arm'), mod3='OH')
    ready.anneal('barcode', [donor_tip], to='linker',
                 pair=(donor_tip.name, 'donor splint arm'), mod5='phosphate')
    ready.ligation_end('reporter', recipient_tip.name, kind='splinted', polarity='3-prime',
                       owner='substrate')
    ready.ligation_end('barcode', donor_tip.name, kind='splinted', polarity='5-prime')
    donor_prefix = Segment(f'Round {n} barcode donor proximal arm', donor_tip.top)
    result = Scene()
    result.strand('reporter', [*recipient_parts, donor_prefix,
                  Segment(f'Round {n} A1 cell barcode', donor[stem:stem+7], 'cbc',
                          feature=feature('hybri_bc'+str(n),'cell_barcode','unknown')),
                  Segment(f'Round {n} barcode donor distal arm', donor[stem+7:])],
                  label='INFERRED — conditional A1 reporter example')
    result.junction('reporter', recipient_parts[-1].name, donor_prefix.name,
                    'reporter 3′ hydroxyl to barcode 5′ phosphate')
    return ready, result


def unknown():
    s=Scene();s.strand('unassembled',[Segment('unassembled','[unassembled]',placeholder=True)]);return s

def protocol_graph(*, gel_purification=True):
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('cells','Sourcefilteredcellpreparation for standard96wellHybriseq; exactsampleandprobe-panelallocationunassigned',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(k,label,kind,**kw),role)
    def cond(k,label):return inp(k,label,K.CONDITION,R.CONDITION)
    def op(k,label,kind,ins=(),geometry=None,*,state=None):
        nonlocal x
        y=g.product(k+'_product','Sourcecopresentcells/RNA/DNAreporters/reagents, residualclasses retained untilworkup',K.MOLECULAR,state=state);kw={}
        if geometry is not None:kw['geometry']=geometry
        if kind==S.MAGIC:kw['reason']='Publishedoperationpositive; completeplateallocation/sourcepoolmembers/junctions or stockcomposition unassembled, notabsence.'
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(k,label,*,state=None,condition=None):
        nonlocal x
        y=g.product(k+'_kept','Sourcephysicallyretainedpreparation;recovery/carryoverunassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Sourcephysicalworkupfractions',K.WASTE);g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),cond(k+'_condition',condition or label)),(y,w));g.discard(w,'Physicalwashing,notperfectmolecularspecificity.');x=y
    op('fix','Fix the cells with formaldehyde',S.CROSS_LINKING,(cond('pfa','4% paraformaldehyde, 30 min at room temperature, 0.5 million cells/ml'),));clean('fix_wash','Wash, filter and count the fixed cells',condition='PBS washes, 40 µm filter and cell count')
    probes=inp('prepared_probes','Source10nMperprobe preparedleft/rightDNApool; rightPNK5P/column preparationknown, fullpanelmembershipunassembled;KIF23pair islocalinventoryexample only',K.ADAPTER,R.STRUCTURAL,chemical_state={'source_representative_left':LEFT+L,'source_representative_right_5P':RGT+'N'*8+RIGHT,'umi':'rightprobe8nt','source_pool_scope':'otherpanelstrands/selectedcellRNAcontextunassembled'})
    ready = probe_scene()
    op('hybridize','Hybridize the DNA probe pairs to cellular RNA',S.HYBRIDIZATION,(probes,cond('hyb_buffer','30% formamide, BSA, Tween, 2× SSC and RNasin; 37 °C for 10 min, then 10 nM per probe at 37 °C for 18–24 h')),state=ready)
    clean('hyb_wash','Wash away unbound probes',state=x.state,condition='Two 20% formamide washes at 37 °C for 5 min, then a ligation-buffer wash')
    # Explicit same-tube retained reporter component, not fresh probes after washing.
    t=g.product('cell_component','Same-tubecellularRNAcomponent',K.MOLECULAR,state=x.state);p=g.product('retained_probes','RetainedhybridizedDNAprobecomponents;occupancyunassigned',K.ADAPTER);g.react('probe_components','Identify the retained probes in the same tube',S.GENERIC,((x,R.TEMPLATE),),(t,p),changes_molecule=False);x=t
    ready = x.state
    left = ready.strands['left'].segs
    right = ready.strands['right'].segs
    reporter = Scene()
    reporter.strand('selected reporter', (*left, *right),
                    label='INFERRED — joined published probe pair')
    reporter.junction('selected reporter', left[-1].name, right[0].name,
                      'Left probe 3′ end to right probe 5′ end')
    op('probe_ligate','Join adjacent probes on the RNA splint',S.LIGATION,((p,R.STRUCTURAL),inp('splintr','SplintR ligase, 2 µM'),cond('probe_lig_buffer','T4 ligase buffer, 0.4 mM ATP and RNasin; 37 °C for 1 h')),AdapterLigationGeometry.known('splinted',ready,statement='Source DNA probe ends and adjacent targeting arms; inferred native RNA splint.'),state=reporter)
    for n in (1,2):
        adapters=inp('round'+str(n)+'_adapters','Source96wellprepared5Pbarcode/linkerplate,2.31ul5.4uMperwell; drawnfamilycomponent,fullpooldistributionunassembled',K.ADAPTER,R.STRUCTURAL,state=barcode_scene(n),chemical_state={'representative_A1':BC1 if n==1 else BC2,'linker_3P':LINK1 if n==1 else LINK2,'cell_barcode_nt':7,'source_linker_geometry':'barcode_scene('+str(n)+') localfamilyinterface,notwholeplatemixture'})
        prep=inp('round'+str(n)+'_preparation','Source ligation and quench preparations; well allocation unresolved',K.MOLECULAR,R.STRUCTURAL)
        ready, joined = barcode_join(n, x.state)
        op('round'+str(n),'Partition and ligate the current round barcode before quenching',
           S.LIGATION,(adapters,prep,),
           AdapterLigationGeometry.known(
               'splinted', ready,
               statement='Representative A1 donor paired with the retained reporter end through '
                         'the published blocked linker. Complete plate allocations remain open.'),
           state=joined)
        g.annotate(DetailView(x.id, f'INFERRED — round {n} A1 ligation input',
                              'Local A1 windows check adjacent reporter and barcode termini on the blocked linker.',
                              state=ready))
        g.annotate(DetailView(x.id, f'INFERRED — round {n} A1 ligation product',
                              'Representative local product conditional on ligation.',
                              state=joined))
        clean('round'+str(n)+'_recovery',
              'Recover the pooled cells after quench and wash', state=x.state)
        # These are real pool-wide operations; individual96well/remainingstock fractions are unassembled, not falsely one-input POOL claims.
    round3_stock = g.input('round3_stock', 'Source KAPA ReadyMix and forward primer preparation',
                           K.MOLECULAR)
    round3_forward = g.product('round3_forward', 'Forward primer in the same round 3 preparation',
                               K.OLIGO)
    round3_readymix = g.product('round3_readymix', 'KAPA ReadyMix in the same round 3 preparation',
                                K.CATALYST)
    g.react('round3_components', 'Identify the co-present round 3 primer and ReadyMix',
            S.GENERIC, ((round3_stock, R.TEMPLATE),), (round3_forward, round3_readymix),
            changes_molecule=False)
    a1_primer = Construct([
        Segment('Round 3 read handle', BC3[:-22]),
        Segment('Round 3 A1 barcode', BC3[-22:-15], 'cbc',
                feature=feature('hybri_bc3', 'cell_barcode', 'unknown')),
        Segment('Round 3 primer contact', BC3[-15:])
    ], name='Round 3 A1 reverse primer')
    round3_reverse = inp('round3_reverse', 'Well-specific round 3 reverse primer family (A1 shown)',
                         K.OLIGO, R.STRUCTURAL, state=a1_primer)
    landing = StrandPCRGeometry(
        x.state, (PCRStrandContact('reporter', 'round3_reverse', a1_primer, 15),),
        'The published A1 reverse primer pairs with the distal barcode arm on the '
        'retained, inferred A1 reporter. Forward contacts, other wells and complete products remain open.')
    reverse_extension, = landing.bindings()
    copied = reverse_extension.product()
    round3_view = Scene.duplex(list(copied),
        label='INFERRED — complementary region after round 3 copying')
    round3_view.note('top', 'The modeled reverse-primer copy carries the third barcode and copies '
                             'the two ligated barcodes, probe-derived sequence and UMI. The source '
                             'orders supply the A1 example. Full forward primer and sample assignments remain open.')
    round3_source = 'Published PMC12365068 Cell barcoding Methods, line 168'
    round3_program = inp('round3_program', 'Source 20-cycle well-barcoding PCR program',
                         K.CONDITION, R.CONDITION, source=round3_source)
    op('round3','INFERRED — round 3 PCR contact in the selected well preparation',S.PCR,
       ((round3_forward, R.STRUCTURAL), (round3_readymix, R.CATALYST), round3_reverse,
        round3_program), landing, state=round3_view)
    g.declare_reviewed_scope((round3_program[0].id,), round3_source)
    supern=g.product('round3_supernatant','SourcecollectedPCRreactionDNA solutionsfromallround3wells; fullpoolallocationunassembled',K.MOLECULAR,state=x.state);pellet=g.product('round3_cells','Source500g1mincellpelletfraction; laterfateunassigned',K.MOLECULAR);g.react('round3_collect','Pellet the cells and collect the PCR solutions',S.SPLIT,((x,R.TEMPLATE),),(supern,pellet));g.mark_terminal(Terminal(pellet.id,Disposition.UNRESOLVED,'Separatedcellsnotsequencingreads.'));x=supern
    one_well = g.product('round3_one_solution', 'PCR solution collected from one well',
                         K.MOLECULAR,state=x.state)
    other_wells = g.product('round3_peer_solutions', 'Separately collected PCR solutions from '
                            'the other wells', K.MOLECULAR)
    g.react('round3_collection_inventory', 'Identify the collected solutions by well',
            S.GENERIC, ((x, R.TEMPLATE),), (one_well, other_wells), changes_molecule=False)
    x = g.product('round3_pooled', 'Physical pool of round 3 PCR solutions', K.MOLECULAR,state=one_well.state)
    g.react('round3_pool', 'Pool all collected round 3 PCR solutions',
            S.POOL, ((one_well, R.TEMPLATE), (other_wells, R.TEMPLATE)), (x,),
            changes_molecule=False, source='Published single-cell library preparation Methods.')
    clean('round3_clean', 'Column-purify the pooled solutions with Zymo DNA Clean & Concentrator', state=x.state)
    source = 'Published single-cell library preparation Methods, round 3 product QC.'
    sample = g.product('tapestation', 'TapeStation analytical aliquot', K.QC,state=x.state)
    retained = g.product('qc_kept', 'Retained pooled PCR stock', K.MOLECULAR,state=x.state)
    g.react('qc', 'Withdraw a separate TapeStation QC aliquot', S.SPLIT,
            ((x, R.TEMPLATE),), (sample, retained), changes_molecule=False, source=source)
    instrument = inp('tapestation_d1000', 'Agilent TapeStation with D1000 assay', K.CONDITION, R.CONDITION)
    measured = g.product('tapestation_measured', 'Analyzed DNA size profile', K.QC)
    assay_outputs = (measured,)
    if gel_purification:
        band_profile = g.product('band_profile', 'Measured band size and relative signal for gel selection',
                                 K.CONDITION)
        assay_outputs += (band_profile,)
    g.react('measure_round3_dna', 'Measure product size and relative band signal',
            S.GENERIC, ((sample, R.TEMPLATE), instrument), assay_outputs,
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material outside the retained stock.'))
    x = retained
    if gel_purification:
        gel = inp('gel_choice', '3% TAE agarose gel, 200 V for 20 min', K.CONDITION, R.CONDITION)
        separated = g.product('separated_gel', 'Round 3 DNA separated into gel bands', K.MOLECULAR,state=x.state)
        g.react('separate_round3_dna', 'Separate the retained DNA on the gel when the expected '
                'band is predominant and represents less than 90% of the library',
                S.GENERIC, ((x,R.TEMPLATE),gel,(band_profile,R.CONDITION)), (separated,),
                changes_molecule=False, source=source)
        excision = inp('gel_excision', 'Excise the band at the expected size', K.SELECTION, R.SELECTION)
        selected = g.product('selected_gel_band', 'Excised band at the size specified for the left probe',
                             K.MOLECULAR,state=separated.state)
        excluded = g.product('outside_gel_band', 'Gel regions outside the chosen band', K.WASTE)
        g.react('conditional_gel', 'Excise the expected 252 ± 2 bp or 232 ± 2 bp band',
                S.SELECTION, ((separated,R.TEMPLATE),excision), (selected, excluded),
                changes_molecule=False, source=source)
        g.discard(excluded, 'Gel regions outside the excised interval.')
        x = selected
        clean('gel_recovery', 'Recover DNA from the excised band with Zymo D4002', state=x.state)
    a=g.product('adapter_pcr_input','Source.5ngpooledround3productforadapterPCR',K.MOLECULAR,state=x.state);r=g.product('pcr_stock_remainder','Untransferredround3DNAstock,fateunassigned',K.MOLECULAR,state=x.state);g.react('adapter_pcr_aliquot','Take a 0.5 ng aliquot for adapter PCR',S.SPLIT,((x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Actualstocknotallconsumed.'));x=a
    adapter_source = 'Published PMC12365068 single-cell library preparation Methods line 176'
    p7_forward = inp('adapter_p7_forward', 'INFERRED — P7 forward primer (0.4 µM), standard P7 arm and Read 2 site',
                     K.OLIGO, R.STRUCTURAL, state=P7_PRIMER, source=adapter_source)
    p5_reverse = inp('adapter_p5_reverse', 'INFERRED — P5 reverse primer (0.4 µM), standard P5 arm and Read 1 site',
                     K.OLIGO, R.STRUCTURAL, state=P5_PRIMER, source=adapter_source)
    adapter_mix = inp('adapter_pcr_readymix', '1× KAPA HiFi HotStart ReadyMix')
    program = inp('adapter_pcr_program', 'Source ten-cycle adapter addition program',
                  K.CONDITION, R.CONDITION, source=adapter_source)
    template = Construct(x.state.strands['top'].segs, name='Retained round 3 A1 reporter copy')
    geometry = PCRGeometry.exact(
        template,
        PCRPrimer('P5 reverse primer (inferred)', P5_PRIMER.top(), len(BC3[:-22]), inferred=True),
        PCRPrimer('P7 forward primer (inferred)', P7_PRIMER.top(), len(LEFT), inferred=True),
        statement='The published round 3 primers end in the 3′ 24 bases of the Illumina Read 1 '
                  'site and the left probe handle is the 3′ 20 bases of the Read 2 site. '
                  'Standard Illumina P5 and P7 adapter primers extend both partial sites. '
                  'The study does not print its primer orders.')
    library_construct = pcr_product(geometry, P5_PRIMER, P7_PRIMER,
                                    name='INFERRED — A1 HybriSeq library', whole_placeholders=True)
    library_view = Scene.duplex(list(library_construct),
                               label='INFERRED — A1 reporter with standard Illumina ends')
    adapter_product = g.product('adapter_pcr_product', 'Illumina adapter PCR product',
                                K.MOLECULAR, state=library_view, chemical_state=library_construct,
                                inferred=True)
    g.react('adapter_pcr', 'Illumina adapter addition PCR', S.PCR,
            ((x, R.TEMPLATE), p7_forward, p5_reverse, adapter_mix, program), (adapter_product,),
            geometry=geometry)
    g.declare_reviewed_scope(
        (program[0].id, p7_forward[0].id, p5_reverse[0].id, adapter_mix[0].id, 'adapter_pcr'),
        adapter_source + '; reported reagent roles and program. Primer orders inferred from '
        'standard Illumina adapter sequences (user rule 2026-12-20).')
    x = adapter_product
    clean('final_clean', '0.8× AMPure XP cleanup of the adapter PCR product', state=x.state)
    lib = g.product('library', 'Illumina-compatible HybriSeq DNA reporter library',
                    K.LIBRARY, state=x.state)
    run_source = 'Published PMC12365068 Methods, Sequencing and data processing, line 190'
    instrument = g.input('miseq', 'Illumina MiSeq, v3 150-cycle kit', K.CONDITION, source=run_source)
    concentration = g.input('loading', '15 pM library concentration', K.CONDITION, source=run_source)
    g.react('load', 'Load the adapter-bearing library on the MiSeq', S.GENERIC,
            ((x, R.TEMPLATE), (concentration, R.CONDITION), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, concentration.id, 'load', lib.id), run_source)
    g.declare_reviewed_scope(('cells', 'fix', 'pfa', 'fix_wash', 'fix_wash_condition',
                              'prepared_probes', 'hybridize', 'hyb_buffer', 'hyb_wash',
                              'hyb_wash_condition', 'probe_components', 'probe_ligate',
                              'splintr', 'probe_lig_buffer'),
                             'Published PMC12365068, lines 140–156, probe preparation through ligand mixture.')
    g.declare_reviewed_scope(('round1', 'round1_adapters', 'round1_preparation',
                              'round1_recovery', 'round1_recovery_condition', 'round2',
                              'round2_adapters', 'round2_preparation', 'round2_recovery',
                              'round2_recovery_condition', 'round3', 'round3_stock',
                              'round3_components', 'round3_reverse'),
                             'Published PMC12365068, lines 168–172, and Supplementary Data 6–9, '
                             'barcoding and retained example contacts.')
    finishing = ('round3_collect', 'round3_collection_inventory', 'round3_pool', 'round3_clean',
                 'round3_clean_condition', 'qc', 'tapestation_d1000', 'measure_round3_dna',
                 'adapter_pcr_aliquot', 'final_clean', 'final_clean_condition')
    if gel_purification:
        finishing += ('gel_choice', 'separate_round3_dna', 'gel_excision', 'conditional_gel',
                      'gel_recovery', 'gel_recovery_condition')
    g.declare_reviewed_scope(finishing, adapter_source)
    g.sequence(lib, SequencingPlan(
        library=library_construct, primers=(READ1_PRIMER, READ2_PRIMER),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        read_uses={'Read 1': 'extract', 'Read 2': 'extract_then_include'},
        deposited_reads=(ARCHIVE,),
        limitation='MiSeq v3 paired-end reads, 75 bases each. The Read 1 and Read 2 contacts '
                   'are inferred from the partial Illumina sites carried by the published '
                   'round 3 primers and left probe handle. Whether the native P7 primer '
                   'carries an i7 index is not reported.'))
    g.add_source_item(SourceItem(
        'pending', 'Native plate pooling, reporter and sequencing-adapter contacts',
        'The published Methods cover the retained barcode sequence and representative reporter. '
        'Supplementary Figure 4 demonstrates barcode extraction and sequencing validation. '
        'Native P5/P7 primer orders, full occupied contacts and actual plate allocation remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'adapter_pcr',
        'Reviewed 2026-12-20: published Methods lines 125–190, Supplementary Data 1 and 6–10 '
        'and Supplementary Information pp. 1–8. The P5/P7 adapter primers are standard '
        'Illumina sequences, drawn as inferred. The A1 wells represent the plate allocation. '
        'The round 3 forward primer is an explicit primer exception.'))
    g.annotate(SourceDiscrepancy(
        'prepared_probes', 'Left probe handle named Nextera Read 2',
        (SourceClaim('Published Methods, probe design (PMC12365068 line 126)',
                     'The left-probe 20-nt priming region is “a partial Illumina Nextara read 2”.'),
         SourceClaim('Published Supplementary Data 1, left common sequence',
                     'The printed handle is GACGTGTGCTCTTCCGATCT, the 3′ end of the TruSeq Read 2 site.')),
        'The model uses the printed sequence and the TruSeq Read 2 primer.',
        'The printed bases match the TruSeq Read 2 site and do not match the Nextera Read 2 site.',
        'The name in the Methods may be a typographical slip. The study does not print its sequencing primers.'))
    return g

PAGE_FILE = 'hybriseq.html'
PREVIEW_TITLE = 'HybriSeq'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
    terminal, = graph.sequencing
    plan = graph.sequencing[terminal]
    start = graph.materials['cell_component']
    retained = Workflow(MolecularState('DNA probes paired on a target RNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('probe_ligate_product', 'Join the adjacent DNA probes',
         'The target RNA positions the two probes. The DNA reporter retains the eight-base probe UMI.'),
        ('round1_product', 'Ligate the first well barcode',
         'The first linker holds the reporter and barcode donor ends together.'),
        ('round2_product', 'Ligate the second well barcode',
         'The retained reporter acquires a second well barcode and a site for the round 3 reverse primer.'),
        ('round3_product', 'Copy the reporter with the third well barcode',
         'The derived copy carries the third primer barcode along with the two ligated barcodes and the probe UMI.'),
        ('adapter_pcr_product', 'INFERRED — add the Illumina flow-cell ends',
         'Standard P5 and P7 primers extend the partial Read 1 and Read 2 sites, so the reporter gains both flow-cell arms.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=title, note=caption)
    readout = SequencingReadout(
        terminal,
        caption='INFERRED — representative A1 library with standard Illumina read contacts',
        note='Read 1 crosses the three well barcodes, which together identify the cell. '
             'Read 2 crosses the two probe target arms and the eight-base probe UMI. '
             'The study locates the barcodes by their flanking linker sequences, because '
             'staggered round 3 primers shift read 1 by up to three bases.',
        after_html=('<p>The matched HEK293/Do-11-10 replicate archive stores 81 bases in Read 1 '
                    'and 69 in Read 2. The reason for the difference from the paper remains open.</p>'))
    return '\n'.join((
        head(PREVIEW_TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>' + PREVIEW_TITLE + '</h1>',
        '<p><a href="01_hybriseq.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>HybriSeq uses target-specific DNA probes to count RNA molecules in individual cells. '
        'Adjacent probes on a target RNA are joined, and the joined DNA reporter collects three '
        'well barcodes by split-pool ligation and PCR before Illumina adapters are added.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the target RNA to the indexed DNA reporter</h2>',
        workflow_panel(retained),
        '<details><summary>Full library preparation and conditional gel recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        '</details>',
        '<details><summary>Representative ligation contacts and products</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        readout.render(graph),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('ReporterbranchdoesnotinventRT',all(s.kind!=S.REVERSE_TRANSCRIPTION for s in g.steps.values()),True)
    c('Ligaseusesretainedprobes',any(p.material=='retained_probes'for p in g.steps['probe_ligate'].inputs),True)
    c('RNApairingcandidateisinferred',all(x.inferred for x in probe_scene().strands['rna'].segs),True)
    c('The round 3 well-barcoding program stays distinct from the final adapter PCR program',
      tuple(g.steps[key].inputs[-1].material for key in ('round3','adapter_pcr')),
      ('round3_program','adapter_pcr_program'))
    c('AdapterPCRretainsstock',g.terminals['pcr_stock_remainder'].disposition,Disposition.UNRESOLVED)
    c('Cellpelletnotsequencingreadfilter',g.terminals['round3_cells'].disposition,Disposition.UNRESOLVED)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s42003-025-08702-8_supp_42003_2025_8702_MOESM3_ESM.xlsx.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s42003-025-08702-8')):
        text=p.read_text()
        for name,seq in SOURCE_ORDERINGS.items():c('Originalwholeinventory '+name,seq in text,True)
        c('OriginalKIF23wholepair',L+' ,'+RGT in text,True)
    html = render_page()
    c('Each ligation state appears in its own figure',
      tuple(html.count(f'data-graph-target="round{n}_product"') for n in (1, 2, 3)),
      (2, 2, 0))
    c('The round 3 reverse primer is paired in the PCR figure',
      'Contact on reporter' in html, True)
    copied = g.materials['round3_product'].state.strands['top'].segs
    c('Round 3 copy retains all four identifiers in molecular order',
      tuple(part.feature.id for part in copied if part.feature),
      ('hybri_bc3', 'hybri_bc2', 'hybri_bc1', 'hybri_probe_umi'))
    c('Adapter PCR keeps the copied reporter between the inferred ends',
      tuple(part.feature.id for part in g.sequencing['library'].library if part.feature),
      ('hybri_bc3', 'hybri_bc2', 'hybri_bc1', 'hybri_probe_umi'))
    archive = Source(p.parent / 'sra-SRX28048512-full.xml', 'Official SRA XML for the matched HEK293/Do-11-10 replicate')
    if have(c, archive):
        import xml.etree.ElementTree as ET
        record = ET.parse(archive.path)
        reads = record.findall(f".//RUN[@accession='{ARCHIVE.accession}']/Statistics/Read")
        c('Matched archive records the stored mate lengths',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [(str(length), '0') for _, length in ARCHIVE.reads])
    lib = g.sequencing['library'].library
    c('Standard read contacts land on the library',
      sp.verify(lib, (READ1_PRIMER, READ2_PRIMER), required_roles=('Read 1', 'Read 2')), [])
    c('Graph is publishable', g.publication_problems(), [])
    c.report()
if __name__=='__main__':selftest()
