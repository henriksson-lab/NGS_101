"""Protocol-owned source-qualified incomplete molecular graph."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
from copy import deepcopy
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceCoverage, SourceItem, SequencingPlan
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end

def clean(g,key,x,label,*,kind=K.MOLECULAR,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered preparation; exact carryover unquantified',kind,state=state)
    rest=g.product(key+'_rest','Actual physically separated workup fractions; no perfect molecular partition inferred',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,rest));g.discard(rest,'Actual source workup separation.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; precise geometry unassembled',catalyst=False,product=None,product_kind=K.MOLECULAR,state=None,reason='Source operation known; internal molecular geometry and remnant fates unassembled.'):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; accompanying physical reaction remnants retained',product_kind,state=state)
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),reason=reason);return out

def oligo_scene(name,sequence,*,mod5='',mod3=''):
    sc=Scene();sc.strand(name,[Segment(name,sequence)],mod5=mod5,mod3=mod3);return sc

from protocol_graph import Terminal,Disposition
SOURCE='Brannan et al. DOI10.1038/s41592-021-01128-0; associated accepted manuscript PMC8148648 Methods124–202, final-VOR procedural applicability unverified; published oligoTableS11 workbook identity confirmed by manifestMD5.'
ISOSEQ_FORWARD = 'GGCAATGAAGTCGCAGGGTTG'
ISOSEQ_REVERSE = 'AAGCAGTGGTATCAACGCAGAG'
ISOSEQ_GUIDE = 'https://pacbio.cn/wp-content/uploads/Procedure-Checklist-Iso-Seq-Express-Template-Preparation-for-Sequel-and-Sequel-II-Systems.pdf'


def isoseq_first_copy():
    first = Construct([
        Segment('RT side forward-primer arm', ISOSEQ_FORWARD, inferred=True),
        Segment('poly(T) and copied transcript', '[interior unassembled]', placeholder=True, inferred=True),
        Segment('template-switch side reverse-primer site', revcomp(ISOSEQ_REVERSE), inferred=True),
    ], 'INFERRED post-template-switch first-strand cDNA')
    primer = Construct([Segment('Study reverse primer', ISOSEQ_REVERSE)])
    return PrimerExtension(first, primer, len(ISOSEQ_REVERSE),
                           'Conditional first copy in the same PCR using the study reverse oligo.')


def isoseq_pcr_geometry(first_copy):
    duplex = first_copy.product('INFERRED first-copy duplex with unassembled transcript')
    return PCRGeometry.exact(
        duplex, PCRPrimer('Study reverse primer', ISOSEQ_REVERSE, len(ISOSEQ_REVERSE)),
        PCRPrimer('Study forward primer', ISOSEQ_FORWARD, len(ISOSEQ_FORWARD)),
        statement='INFERRED full-length first-copy class. The study reverse primer first copies the '
                  'RT-derived strand. Both study primers can then bind the corresponding ends. '
                  'Terminal context outside the two primer sites remains unassigned.',
    )


@dataclass(frozen=True)
class EditedRNA:
    original:str
    edited_positions:frozenset[int]
    def __post_init__(self):
        if not self.original or set(self.original)-set('ACGU') or any(type(i)is not int or not 0<=i<len(self.original) or self.original[i]!='C' for i in self.edited_positions):raise ValueError('APOBEC-selected editing needs supplied actual C-origin RNA positions')
    @property
    def physical_rna(self):return ''.join('U' if i in self.edited_positions else b for i,b in enumerate(self.original))
    def selected_first_dna(self):return ''.join({'A':'T','C':'G','G':'C','U':'A'}[b] for b in self.physical_rna[::-1])

def handoff(g,key,x,label,*,product_kind=K.MOLECULAR):return op(g,key,x,label,product_kind=product_kind,reagent='source named historical kit/procedure; internal molecular recipe and remnant fates unassembled')
def acquire(g,x,limitation):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=limitation+' Complete molecular end/primer/index/run geometry and final-VOR applicability unassembled.'))

def bulk_rna_allocation(g, rna):
    """AM136: analytical material and actual 500ng input; no assay dose inferred."""
    qa = g.product('rna_qa', 'RNA material used for source Agilent TapeStation quantification; amount unassembled', K.QC)
    remaining = g.product('rna_after_qa', 'RNA stock following analytical allocation; amount and assay recovery unassembled', K.MOLECULAR)
    g.react('rna_qa_allocation', 'Source TapeStation RNA analytical allocation; no volume inferred', S.SPLIT, ((rna, R.TEMPLATE),), (qa, remaining))
    source = 'Associated manuscript PMC8148648, Methods: Bulk RNA-seq'
    instrument = g.input('rna_qa_instrument', 'Agilent TapeStation', K.CONDITION, source=source)
    measured = g.product('rna_qa_amount', 'RNA concentration measurement', K.CONDITION)
    assayed = g.product('rna_qa_assayed', 'RNA material in the analytic assay', K.QC)
    g.react('measure_rna', 'Quantify a separate RNA aliquot before library allocation', S.GENERIC,
            ((qa, R.TEMPLATE), (instrument, R.CONDITION)), (measured, assayed),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical RNA material.'))
    selected = g.product('rna_500ng', 'Actual 500ng RNA input for the selected source bulk library route', K.MOLECULAR)
    stock = g.product('rna_untransferred', 'Untransferred RNA stock; amount and subsequent use unassembled', K.MOLECULAR)
    g.react('rna_library_allocation', 'Source 500ng RNA library allocation', S.SPLIT, ((remaining, R.TEMPLATE), (measured, R.CONDITION)), (selected, stock))
    g.mark_terminal(Terminal(stock.id, Disposition.UNRESOLVED, 'No source-supported amount or disposition assigned.'))
    g.declare_reviewed_scope(('rna_qa_allocation', 'rna_qa_instrument', 'measure_rna',
                              'rna_library_allocation'), source)
    return selected

PACBIO_METHODS = ('Published Brannan et al. Direct cDNA PacBio sequencing, '
                  'https://yeolab.github.io/papers/2021/brannan_2021.pdf#page=15')
BOA_REFERENCE = ('PacBio PN 101-742-600 v04 (November 2021), SMRTbell Express Template Prep Kit 2.0 '
                 'multiplexing technical overview: workflow (damage repair, end repair/A-tailing, '
                 'barcoded adapter ligation, pooling), Barcoded Overhang Adapter Kits 8A/8B '
                 '(bc1001–bc1022, Sequencing Primer v4 included) and the Sequel_16_Barcodes_v3 '
                 'listing of 16-base barcodes followed by the adapter T overhang. Standard vendor '
                 'chemistry drawn as inferred; the study does not assign barcode members to samples.')
PACBIO_DEPOSIT = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5070701'


def smrtbell_ligation(graph, amplified):
    guide_scope = PACBIO_METHODS + '; PN 101-763-800 v02, End Repair/A-Tailing and Ligation'
    insert = Construct(amplified.state.strands['top'].segs, name='Selected amplified cDNA')
    duplex = Scene.duplex(insert.segments, label='Selected amplified cDNA duplex',
                          unpaired=tuple(part.name + "'" for part in insert if part.is_role_token()))
    state = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphates=(None, None),
                                            overhang_inferred=True),
                            label='INFERRED dA-tailed selected cDNA reference')
    tail = state.strands['top'].segs[-1]
    damage_repair = graph.input('smrtbell_damage_repair_mix', 'Guide DNA Damage Repair Mix v2',
                                K.CATALYST)
    repaired = graph.product('smrtbell_damage_repaired', 'Damage-repair-treated cDNA preparation',
                             K.MOLECULAR,state=duplex)
    graph.react('smrtbell_damage_repair', 'INFERRED — prepare cDNA with the guide damage-repair mix',
                S.END_REPAIR, ((amplified, R.TEMPLATE), (damage_repair, R.CATALYST)), (repaired,),
                source=guide_scope)
    prep = graph.input('smrtbell_end_prep', 'SMRTbell Express Template Prep 2.0 End Prep Mix',
                       K.CATALYST)
    prepared = graph.product('smrtbell_end_prepared', 'End-prepared and A-tailed cDNA class',
                             K.MOLECULAR, state=state, inferred=True)
    graph.react('smrtbell_end_repair', 'INFERRED — end-repair and A-tail cDNA for SMRTbell ligation',
                S.END_REPAIR, ((repaired, R.TEMPLATE), (prep, R.CATALYST)), (prepared,),
                source=guide_scope)
    geometry = reported_adapter_end(
        'Barcoded Overhang Adapter', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', substrate_scenes=(state,), inferred=True,
        statement=BOA_REFERENCE)
    adapter_state = geometry.scenes[0]
    adapter = graph.input('smrtbell_adapter', 'Sample-specific PacBio Barcoded Overhang Adapter',
                          K.ADAPTER, state=adapter_state, inferred=True, source=BOA_REFERENCE)
    ligase = graph.input('smrtbell_ligase', 'SMRTbell Template Prep 2.0 Ligation Mix', K.CATALYST)
    retained_view = Scene.duplex(insert.segments, label='INFERRED — retained cDNA interior of the SMRTbell library',
                                 unpaired=tuple(part.name + "'" for part in insert if part.is_role_token()))
    retained_view.note('top', 'The selected cDNA interior is unchanged. The two hairpin adapter '
                       'junctions and assigned barcode member remain outside this view.')
    result = graph.product('smrtbell_product', 'Barcoded SMRTbell preparation and companion material',
                           K.MOLECULAR,state=retained_view,inferred=True)
    graph.react('smrtbell', 'Ligate a sample-specific barcoded overhang adapter',
                S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
                (result,), source=guide_scope, geometry=geometry)
    conditional = deepcopy(prepared.state)
    donor_tip = Segment('Overhang Adapter v3 terminal dT', 'T', inferred=True)
    conditional.anneal('reference donor tip', [donor_tip], to='top',
                       pair=(donor_tip.name, tail.name),
                       label='INFERRED — generic Overhang Adapter v3 contact')
    conditional.ligation_end('reference donor tip', donor_tip.name, kind='cohesive',
                             polarity='3-prime', owner='adapter')
    graph.annotate(DetailView(
        'smrtbell', 'INFERRED — adapter dT contact on the dA-tailed cDNA',
        'The Barcoded Overhang Adapter barcode listing ends each member in the T overhang. '
        'This view shows that T pairing with one cDNA 3′ dA. The study does not state '
        'which barcode member each sample received.',
        state=conditional))
    recovered = clean(graph, 'smrtbell_cleanup', result, 'INFERRED — recover the ligated SMRTbell preparation by bead cleanup',
                      kind=K.LIBRARY,state=result.state)
    graph.declare_reviewed_scope(('smrtbell_adapter', 'smrtbell'),
                                 PACBIO_METHODS + '; sample-to-barcode assignment open.')
    graph.declare_reviewed_scope(('smrtbell_damage_repair_mix', 'smrtbell_damage_repair',
                                  'smrtbell_end_prep', 'smrtbell_end_repair', 'smrtbell_ligase',
                                  'smrtbell_cleanup', 'smrtbell_cleanup_condition'),
                                 PACBIO_METHODS + '; ' + BOA_REFERENCE)
    return recovered


def sequence_smrtbell_pool(graph, selected):
    other = graph.input('other_smrtbell_libraries', 'Other independently barcoded STAMP libraries',
                        K.LIBRARY, source=PACBIO_METHODS)
    initial, retained = [], []
    for stock in (selected, other):
        trial = graph.product(stock.id + '_initial', 'Contribution to the initial equimolar pool',
                              K.LIBRARY,state=stock.state)
        remaining = graph.product(stock.id + '_retained', 'Stock available for rebalanced pooling',
                                  K.LIBRARY,state=stock.state)
        graph.react(stock.id + '_pool_allocate', 'Allocate a contribution to the initial pool',
                    S.SPLIT, ((stock, R.TEMPLATE),), (trial, remaining), source=PACBIO_METHODS)
        initial.append((trial, R.TEMPLATE))
        retained.append((remaining, R.TEMPLATE))
    pooled = graph.product('pool_product', 'Initial equimolar SMRTbell pool', K.LIBRARY,
                           state=selected.state)
    graph.react('pool', 'Pool the initially allocated barcoded libraries', S.POOL,
                tuple(initial), (pooled,), changes_molecule=False, source=PACBIO_METHODS)
    assayed = graph.product('initial_pool_assayed', 'SMRTbell material used for initial sequencing', K.QC)
    counts = graph.product('initial_barcode_counts', 'Demultiplexed barcode counts from initial sequencing',
                           K.CONDITION)
    graph.react('measure_barcodes', 'Sequence the initial pool and count its barcodes',
                S.GENERIC, ((pooled, R.TEMPLATE),), (assayed, counts),
                changes_molecule=False, source=PACBIO_METHODS)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Initial sequencing material.'))
    contributions = []
    for stock, _ in retained:
        portion = graph.product(stock.id + '_contribution', 'Contribution selected using barcode counts',
                                K.LIBRARY, state=stock.state)
        remainder = graph.product(stock.id + '_untransferred', 'Untransferred barcoded stock',
                                  K.LIBRARY, state=stock.state)
        graph.react(stock.id + '_allocate', 'Allocate a contribution for rebalanced pooling',
                    S.SPLIT, ((stock, R.TEMPLATE), (counts, R.CONDITION)), (portion, remainder),
                    changes_molecule=False, source=PACBIO_METHODS)
        graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     'Untransferred quantity and fate remain open.'))
        graph.declare_reviewed_scope((stock.id + '_allocate',), PACBIO_METHODS)
        contributions.append((portion, R.TEMPLATE))
    rebalanced = graph.product('rebalanced_pool', 'Rebalanced pool for further sequencing',
                               K.LIBRARY,state=selected.state)
    graph.react('rebalance_pool', 'Pool the selected barcoded contributions',
                S.POOL, tuple(contributions), (rebalanced,),
                changes_molecule=False, source=PACBIO_METHODS)
    graph.declare_reviewed_scope((other.id, selected.id + '_pool_allocate', other.id + '_pool_allocate',
                                  'pool', 'measure_barcodes', 'rebalance_pool', rebalanced.id),
                                 PACBIO_METHODS)
    graph.sequence(rebalanced, SequencingPlan(
        acquired_roles=('Circular consensus read',),
        read_uses={'Circular consensus read': 'Assign the barcoded sample, identify the full-length '
                  'cDNA isoform and report RNA-oriented editing at aligned transcript positions.'},
        limitation='The published Sequel II protocol uses an initial barcoded pool and a later '
                   'rebalanced pool. The matched GSM5070701/SRX10055416 archive contains '
                   'variable-length reads. Adapter member and native occupied junctions remain open.'))


def graph_for_branch(branch='bulk_kapa'):
    if branch not in {'bulk_kapa','bulk_truseq','nanopore_cdna','pacbio_cdna','single_cell'}:raise ValueError('source-defined library branch required')
    g=ProtocolGraph('STAMP — '+branch,authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source cells expressing selected RBP/ribosomal-protein–APOBEC1 fusion; editing sites supplied per molecular example, not predicted from binding',K.MOLECULAR,primary=True)
    x=op(g,'editing',x,'Source in-vivo APOBEC1-mediated RNA C-to-U editing; expression duration and fusion choice branch-dependent',S.CHEMICAL_CONVERSION,reagent='source expressed RBP/ribosome–APOBEC1 and cellular substrates',product='Selected U-edited and unedited RNA plus original cell material; RNA editing is distinct from reference-oriented T calls')
    if branch=='single_cell':
        x=handoff(g,'cells_prepare',x,'Source72h1µg/ml doxycycline, TrypLE, count/resuspend1000cells/µl in0.04%BSA/PBS')
        x=handoff(g,'gems',x,'Source Chromium3primev3 GEM partition, cell lysis and barcoded reverse transcription')
        x=handoff(g,'amplify_cdna',x,'Source cDNA amplification; mixedRBFOX2:TIA1 includes FeaturecDNAprimers1')
        expression=g.product('expression_preparation','Source gene-expression preparation from cDNA workup; exact molecular partition unassembled',K.MOLECULAR)
        featureprep=g.product('saved_feature_supernatant','Source saved Ampure cleanup supernatant for3primeFeatureBarcode libraries; composition unassembled',K.MOLECULAR)
        companion=g.product('cleanup_companion','Other physical cleanup material/remnants, exact disposition unassembled',K.MOLECULAR)
        condition=g.input('ampure','Source post-cDNA Ampure cleanup; exact historical geometry unreviewed',K.CONDITION)
        g.react('branch_cleanup','Source gene-expression continuation and SAVED feature supernatant',S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(expression,featureprep,companion));g.mark_terminal(Terminal(companion.id,Disposition.UNRESOLVED,'No ideal recovery or source-unsupported disposal assigned.'))
        expression=op(g,'fragment',expression,'Source gene-expression fragmentation',S.FRAGMENTATION,reagent='source Chromium3primev3 preparation')
        expression=op(g,'end_repair',expression,'Source gene-expression end repair',S.END_REPAIR,catalyst=True,reagent='source historical end-repair enzyme mixture')
        expression=op(g,'a_tail',expression,'Source gene-expression A-tailing',S.TAILING,catalyst=True,reagent='source historical tailing enzymes/nucleotides')
        expression=handoff(g,'expression_adapt',expression,'Source5prime-adapter and sample-index attachment; exact ligation geometry unassembled')
        featureprep=handoff(g,'feature_amplify',featureprep,'Source saved-supernatant amplification using Feature and TemplateSwitchOligo primers')
        featureprep=handoff(g,'feature_index',featureprep,'Source feature-library indexing')
        acquire(g,expression,'AssociatedAMMethods202:3primepolyA library sequenced on NovaSeq6000.')
        acquire(g,featureprep,'AssociatedAMMethods202:3primefeature library sequenced on NovaSeq6000.')
    else:
        x=handoff(g,'extraction',x,'Source TRIzol/DirectZol RNA extraction'+(' withDNase treatment in stated long-read preparation' if branch in {'nanopore_cdna','pacbio_cdna'} else ' following manufacturer procedure'))
        if branch in {'bulk_kapa','bulk_truseq'}:
            x=bulk_rna_allocation(g,x)
            if branch == 'bulk_kapa':
                guide = 'KAPA RNA HyperPrep with RiboErase HMR KR1351 v1.16, steps 2–5; conditional kit comparator.'
                probes = g.input('kapa_hybridization_probes', 'Comparator HMR DNA hybridization oligos',
                                 K.OLIGO, source=guide)
                hybrid = g.product('kapa_hybrid', 'Comparator RNA with hybridized depletion probes',
                                   K.MOLECULAR, inferred=True)
                g.react('kapa_hybridize', 'INFERRED — hybridize RiboErase depletion probes',
                        S.HYBRIDIZATION, ((x, R.TEMPLATE), (probes, R.STRUCTURAL)),
                        (hybrid,), source=guide, changes_molecule=False)
                x = op(g, 'kapa_rnase', hybrid, 'INFERRED — digest probe-bound rRNA',
                       S.DIGESTION, reagent='Comparator RNase H', catalyst=True)
                x = clean(g, 'kapa_rnase_cleanup', x,
                          'INFERRED — retain comparator RNA through the first bead cleanup')
                dnase_mix = g.input('kapa_dnase_mix', 'Comparator DNase elution mixture',
                                    K.MOLECULAR, source=guide)
                liquid = g.product('kapa_dnase_liquid', 'RNA and DNA probe remnants in transferred liquid',
                                   K.MOLECULAR, inferred=True)
                dnase = g.product('kapa_dnase_in_liquid', 'DNase carried in the transferred liquid',
                                  K.CATALYST, inferred=True)
                beads = g.product('kapa_dnase_old_beads', 'Separated first cleanup beads', K.WASTE)
                g.react('kapa_dnase_elution',
                        'INFERRED — elute into DNase mixture and transfer liquid off the beads',
                        S.CLEANUP, ((x, R.TEMPLATE), (dnase_mix, R.STRUCTURAL)),
                        (liquid, dnase, beads), source=guide)
                g.discard(beads, 'The first bead fraction does not enter the digestion incubation.')
                x = g.product('kapa_dnase_digest', 'Comparator RNA with digested DNA probe remnants',
                              K.MOLECULAR, inferred=True)
                g.react('kapa_dnase', 'INFERRED — digest depletion DNA probes in transferred liquid',
                        S.DIGESTION, ((liquid, R.TEMPLATE), (dnase, R.CATALYST)), (x,), source=guide)
                x = clean(g, 'kapa_dnase_cleanup', x,
                          'INFERRED — recover the RNA on fresh beads before fragmentation')
                x = handoff(g, 'library', x, 'Remaining KAPA cDNA, adapter and library preparation',
                            product_kind=K.LIBRARY)
            else:
                guide = 'Illumina TruSeq Stranded mRNA reference guide 1000000040498 v00, pp. 8–12'
                captured = g.product('truseq_polya_rna', 'Poly(A)-selected RNA in the standard-kit comparator',
                                     K.MOLECULAR, inferred=True, source=guide)
                beads = g.input('truseq_polyt_beads', 'Comparator poly(T) magnetic beads', K.SELECTION,
                                inferred=True, source=guide)
                removed = g.product('truseq_uncaptured_rna', 'Material outside the retained poly(A) fraction',
                                    K.WASTE)
                g.react('truseq_capture', 'INFERRED — standard TruSeq enrichment before fragmentation',
                        S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)),
                        (captured, removed), source=guide)
                g.discard(removed, 'Removed on the standard-kit comparator route.')
                x = handoff(g, 'library', captured,
                            'Source 500 ng RNA TruSeq Stranded mRNA preparation; comparator poly(A) entry shown',
                            product_kind=K.LIBRARY)
            g.sequence(x, SequencingPlan(acquired_roles=('Read 1',),
                read_lengths={'Read 1': 100},
                limitation='Version of record, RNA-seq analysis: bulk RNA sequencing used single-end '
                           '100-nt reads. Trimming and repeat filtering precede human-reference '
                           'alignment and candidate C-to-U calls. The platform, occupied read '
                           'primer and index acquisition for this specific library remain open.'))
        elif branch=='nanopore_cdna':
            x=handoff(g,'polya',x,'Source20µgRNA NEBE7490L polyA magnetic-resin selection')
            qc=g.product('polya_tapestation_sample','Poly(A)-selected RNA for high-sensitivity TapeStation',K.QC)
            retained=g.product('polya_production','Poly(A)-selected RNA retained for library preparation',
                               K.MOLECULAR,state=x.state)
            g.react('allocate_polya_qc','Sample poly(A)-selected RNA for TapeStation',S.SPLIT,
                    ((x,R.TEMPLATE),),(qc,retained),changes_molecule=False)
            qc_source = 'Published Brannan et al. RNA isolation and poly(A) selection, author-hosted version of record lines 3046–3051'
            instrument = g.input('polya_tapestation', 'Agilent High Sensitivity RNA ScreenTape',
                                 K.CONDITION, source=qc_source)
            measured = g.product('polya_tapestation_result', 'Analytical RNA quality profile', K.QC)
            g.react('measure_polya_qc', 'Assess the sampled RNA for poly(A) selection and quality',
                    S.GENERIC, ((qc, R.TEMPLATE), (instrument, R.CONDITION)), (measured,),
                    changes_molecule=False, source=qc_source)
            g.mark_terminal(Terminal(measured.id, Disposition.QC, 'TapeStation analytical sample.'))
            g.declare_reviewed_scope(('allocate_polya_qc', instrument.id, 'measure_polya_qc'), qc_source)
            selected=g.product('polya_cdna_input','100 ng poly(A)-selected RNA for SQK-DCS109',
                               K.MOLECULAR,state=x.state)
            stock=g.product('polya_remaining','Any remaining poly(A)-selected RNA stock',
                            K.MOLECULAR,state=x.state)
            g.react('allocate_direct_cdna','Select the reported RNA contribution for direct cDNA',
                    S.SPLIT,((retained,R.TEMPLATE),),(selected,stock),changes_molecule=False)
            g.mark_terminal(Terminal(stock.id,Disposition.UNRESOLVED,
                                     'The amount and fate of any remaining stock are unreported.'))
            x=handoff(g,'cdna',selected,'Source SQK-DCS109 direct cDNA library preparation')
            acquire(g,x,'AssociatedAMMethods176–178:PromethION FLO-PRO002 flowcells approximately48h, real-time high-accuracy Guppy.')
        else:
            first_copy = isoseq_first_copy()
            precursor = Scene()
            precursor.strand('first cDNA strand', first_copy.template.segments)
            x=op(g,'isoseq',x,'Source Iso-Seq Express first-strand cDNA preparation',
                 reagent='PacBio Iso-Seq Express RT and template-switch procedure',
                 state=precursor)
            f=g.input('forward','Source IsoSeq forward primer',K.OLIGO,state=oligo_scene('forward',ISOSEQ_FORWARD),
                      source=PACBIO_METHODS)
            r=g.input('reverse','Source IsoSeq reverse primer',K.OLIGO,state=oligo_scene('reverse',ISOSEQ_REVERSE),
                      chemical_state=first_copy.primer,source=PACBIO_METHODS)
            cat=g.input('pcr_enzyme','Source IsoSeqExpress amplification reagent, edition-specific internal details unreviewed',K.CATALYST)
            later_geometry = isoseq_pcr_geometry(first_copy)
            founder_geometry = StrandPCRGeometry(
                x.state, (PCRStrandContact('first cDNA strand', r.id, first_copy.primer, len(ISOSEQ_REVERSE)),),
                'INFERRED — the printed reverse oligo pairs on the selected first cDNA strand. '
                'The later two-ended contacts apply only after the founding copy.')
            cycle_program = g.input('isoseq_pcr_program', 'Published 13–15-cycle amplification',
                                    K.CONDITION, source=PACBIO_METHODS)
            insert_copy = later_geometry.template
            product_view = Scene.duplex(
                insert_copy.segments, label='INFERRED — representative first-copy duplex',
                unpaired=tuple(part.name + "'" for part in insert_copy if part.is_role_token()),
            )
            product_view.strand('possible original cDNA', precursor.strands['first cDNA strand'].segs,
                                label='Possible original first strand retained in the PCR mixture')
            amp=g.product('amplified','Source 13–15-cycle amplified dsDNA plus original cDNA and remnants',
                          K.MOLECULAR,state=product_view, inferred=True)
            g.react('pcr','Amplify the first-strand cDNA with the two study primers',S.PCR,
                    ((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),
                     (cycle_program,R.CONDITION)), (amp,),geometry=founder_geometry, source=PACBIO_METHODS)
            g.declare_reviewed_scope(('isoseq_reagent', 'isoseq', f.id, r.id, cat.id,
                                      cycle_program.id, 'pcr'), PACBIO_METHODS)
            g.annotate(DetailView('pcr', 'INFERRED — two contacts on the duplex after the first copy',
                                  later_geometry.statement, state=later_geometry))
            g.add_source_item(SourceItem(
                'isoseq_guide', f'PacBio PN 101-763-800 v02, pp. 2, 4–5 and appendix 2: {ISOSEQ_GUIDE}',
                'The published Methods specify the 21-base study reverse primer. Appendix 2 gives '
                'a 22-base constant region ending in T in its barcoded reverse examples. The model '
                'uses the study oligo and leaves adjacent template context unresolved.',
            ))
            g.cover_source_item(SourceCoverage(
                'isoseq_guide', 'modelled', 'pcr',
                'The published study oligo supplies the founding contact. The named guide provides '
                'a separately scoped compatibility reference for the template-switch handle.'))
            x=smrtbell_ligation(g,amp)
            sequence_smrtbell_pool(g, x)
    g.declare_reviewed_scope(tuple(t for t in ('cells', 'editing', 'editing_reagent', 'extraction',
                                               'extraction_reagent') if t in g.materials or t in g.steps),
                             VOR_EDITING)
    if branch == 'pacbio_cdna':
        pacbio_source_items(g)
    else:
        g.add_source_item(SourceItem('pending','Historical library kit workflows and occupied sequencing geometry','Named TruSeq,KAPARiboErase,Chromiumv3 and SQK-DCS109 vendor procedures unreviewed for this branch; eCLIP comparator not imported into STAMP.'))
    return g


VOR_EDITING = ('Published Brannan et al. 2021 (author-hosted version of record), Methods: '
               'Generation of STAMP stable cell lines, STAMP editing and Direct cDNA PacBio '
               'sequencing (HEK293T control– or RBFOX2–STAMP, 72 h 1 µg/ml doxycycline, '
               'Direct-zol RNA extraction)')


def pacbio_source_items(g):
    """Record the 2026-12-20 review of the vendor procedures behind the PacBio route."""
    for item, label, source, coverage in (
        ('isoseq_express_procedure', 'PacBio Iso-Seq Express cDNA preparation',
         PACBIO_METHODS + '. The VOR names the Iso-Seq Express protocol, 300 ng total RNA '
         'and prints both PCR primers. The period guide URL now returns 404.',
         SourceCoverage('isoseq_express_procedure', 'modelled', 'pcr',
                        'Standard vendor chemistry (user rule 2026-12-20). The model uses only '
                        'the study-printed primers; template-switch and RT internals stay '
                        'placeholders, and no kit-internal oligo is drawn.')),
        ('smrtbell_express_boa', 'SMRTbell Express 2.0 with Barcoded Overhang Adapters',
         BOA_REFERENCE,
         SourceCoverage('smrtbell_express_boa', 'modelled', 'smrtbell',
                        'Standard vendor chemistry drawn as inferred: dA-tailed cDNA meets the '
                        'adapter 3′ dT. Sample-to-barcode assignment is an open study value.')),
        ('other_branch_kits', 'TruSeq, KAPA RiboErase, Chromium 3′ v3 and SQK-DCS109 kits',
         'VOR Methods: bulk, single-cell and nanopore branches of STAMP.',
         SourceCoverage('other_branch_kits', 'not applicable',
                        reason='These kits belong to separately described STAMP library '
                               'branches. This page and graph show only the PacBio cDNA route.')),
        ('eclip_comparator', 'eCLIP validation experiments',
         'VOR Methods: eCLIP experiments and analysis.',
         SourceCoverage('eclip_comparator', 'not applicable',
                        reason='eCLIP is an independent validation assay, not part of the '
                               'STAMP PacBio library preparation.')),
    ):
        g.add_source_item(SourceItem(item, label, source))
        g.cover_source_item(coverage)

def protocol_graph():
    return graph_for_branch('pacbio_cdna')
PAGE_FILE = 'stamp.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from chemdraw import panel
    from protocol_views import assemble_page
    from seqprimers import ReadContent, read_spec_table

    graph = protocol_graph().require_publishable()
    terminal = next(iter(graph.sequencing))
    plan = graph.sequencing[terminal]
    start = graph.materials['isoseq_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('amplified', 'Amplify the recovered transcript cDNA',
         'The reverse oligo first contacts the selected first strand. The later PCR duplex carries both study primer regions.'),
        ('smrtbell_end_prepared', 'INFERRED — prepare the amplified cDNA ends',
         'The standard SMRTbell Express 2.0 end treatment preserves the same cDNA interval and adds opposing 3′ dA overhangs.'),
        (terminal, 'Attach barcoded SMRTbell adapters and recover the pool contribution',
         'Each 3′ dA meets the T overhang of a Barcoded Overhang Adapter. The selected interior persists through pooling.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return assemble_page(graph, (
        head('STAMP'), '<main class="wrap" data-protocol-complete="true"><h1>STAMP PacBio cDNA library</h1>',
        '<p>STAMP fuses APOBEC1 to an RNA-binding protein or ribosomal protein. The fusion edits '
        'C to U in RNAs it contacts inside cells. Full-length cDNA reads report those edits on '
        'individual transcript isoforms.</p>',
        info('<a href="https://doi.org/10.1038/s41592-021-01128-0">Brannan et al. (2021)</a> · '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        info('INFERRED — SMRTbell Express 2.0 end preparation and the Barcoded Overhang Adapter '
             'T overhang are standard PacBio chemistry, drawn from a vendor overview. The study '
             'does not assign barcode members to samples, and Iso-Seq Express template-switch '
             'internals stay unassigned.'),
        '<h2>From recovered transcript cDNA to the PacBio library</h2>',
        workflow_panel(retained),
        '<details><summary>Full cDNA preparation, barcode measurement and SMRTbell pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal, stop_steps={'isoseq'})),
        '</details><details><summary>PCR primer and adapter contact views</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        panel(graph.materials[terminal].state.rows(), caption='Selected cDNA interior of the barcoded SMRTbell library'),
        read_spec_table((ReadContent('Circular consensus read', 'Variable', 'One cDNA isoform and '
                                     'RNA-oriented changes across its aligned sequence',
                                     plan.read_uses['Circular consensus read']),),
                        plan.limitation),
        info('The adapter barcode next to each insert end identifies the sample after '
             'consensus. Sequencing Primer v4 from the adapter kit enters the hairpin loop; '
             'its contact on these adapters is not drawn.'),
        info(f'The matched PacBio archive spans 15 deposited run records for the selected sample. '
             f'<a href="{PACBIO_DEPOSIT}">GSM5070701 / SRX10055416</a>'),
        '</section>',
        '<p class="research-notes"><a href="01_stamp.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();r=EditedRNA('ACCG',frozenset({1}));first=r.selected_first_dna()
    c('selected C-to-U changes physical RNA',r.physical_rna,'AUCG')
    c('complementary firstDNA distinct from RNA-oriented report',(first,revcomp(first)),('CGAT','ATCG'))
    c('RNA editing retains original transcript identity',r.original,'ACCG')
    try:EditedRNA('ACCG',frozenset({0}));bad=False
    except ValueError:bad=True
    c('cytidine deamination cannot silently edit adenosine',bad,True)
    c('unpublished source branches retain explicit publication limits',all(graph_for_branch(b).publication_problems() for b in ('bulk_kapa','bulk_truseq','nanopore_cdna','single_cell')),True)
    c('PacBio route passes the source gate',graph_for_branch('pacbio_cdna').publication_problems(),[])
    bulk=graph_for_branch('bulk_kapa')
    c('KAPA preparation receives the selected 500ng RNA and carries its recovered RNA into library construction',
      (bulk.steps['kapa_hybridize'].inputs[0].material, bulk.steps['library'].inputs[0].material),
      ('rna_500ng', 'kapa_dnase_cleanup_kept'))
    c('source analytical RNA and stock have distinct fates',(bulk.terminals['rna_qa_assayed'].disposition,bulk.terminals['rna_untransferred'].disposition),(Disposition.QC,Disposition.UNRESOLVED))
    c('known bulk DNA endpoint kind does not waive historical source gate',(bulk.materials['library_product'].kind,any("'pending'" in p for p in bulk.publication_problems())),(K.LIBRARY,True))
    g=graph_for_branch('single_cell');c('feature-library path consumes saved cleanup supernatant',g.steps['feature_amplify'].inputs[0].material,'saved_feature_supernatant')
    long_read=graph_for_branch('pacbio_cdna')
    pcr=long_read.steps['pcr']
    c('Founding PCR contact uses the actual first-strand input',
      (pcr.geometry.template is long_read.materials['isoseq_product'].state,
       pcr.geometry.contacts[0].primer_id), (True, 'reverse'))
    later = isoseq_pcr_geometry(isoseq_first_copy())
    c('Both reported study oligos pair on the conditional later duplex',
      ((later.forward.name,later.forward_hit.strand),(later.reverse.name,later.reverse_hit.strand)),
      (('Study reverse primer','bottom'),('Study forward primer','top')))
    c('Rebalanced production pool retains the same amplified cDNA interior',
      long_read.materials['rebalanced_pool'].state.strands['top'].segs,
      long_read.materials['amplified'].state.strands['top'].segs)
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/'stamp__10.1038+s41592-021-01128-0'/'s41592-021-01128-0_PMC8148648.xml.txt',"python3 tools/get_sources.py --slugs stamp__10.1038+s41592-021-01128-0; inspected original selected chemistry sections")
    if have(c,source,label="local original transcription guard"):
        c('associated main transcribes IsoSeq forward',ISOSEQ_FORWARD in source.path.read_text(),True)
        c('associated main transcribes exact IsoSeq reverse without vendor terminal T',
          any(f' {ISOSEQ_REVERSE} ' in line for line in source.path.read_text().splitlines()
              if line.startswith('Reverse:')),True)
    c.report()
if __name__=='__main__':selftest()
