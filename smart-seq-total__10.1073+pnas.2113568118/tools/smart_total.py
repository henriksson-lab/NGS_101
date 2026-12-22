"""Smart-seq-total v1/v2: artificial RNA tails and typed degradable TSO chemistry."""
from dataclasses import dataclass,replace
from copy import deepcopy
from pathlib import Path
import re,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,feature
import nextera as nx
import illumina as il
from assembly_geometry import pcr_product
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceDiscrepancy,SourceClaim,Highlight
UDG_CATALYSIS='NEB M0280 official current product description,2026-10-29: monofunctional glycosylase hydrolyzes deoxyuridine N-glycosidic bond; current formulation/units not substituted for2021 reagent'
CAP_AUTHORITY = ('NEB M2080 Product Information, '
                 'https://www.neb.com/en/products/m2080-vaccinia-capping-system '
                 '(selected 5′ triphosphate substrate and Cap-0 product only)')
SOURCE='Isakova et al.2021 DOI10.1073/pnas.2113568118; published PMC8713755 Methods111–133, SI FigS2/TableS2 and Supplementary Protocol'
PAGE_FILE = "smart_total.html"
MAIN_V2_READ1 = 'TCGTCGGCAGCGTCAGTTGTATCAACTCAGAC'
TABLE_V2_READ1 = 'TCGGCAGCGTCAGTTGTATCAACTCAGACATGGG'
V2_INDEX2 = 'GTCTGAGTTGATACAACTGACGCTGCCGACGA'
TSO_WRITTEN={1:'dUCGdUCGGCAGCGdUCAGdUdUGdUAdUCAACdUCAGACAdUrGrG+G',2:'AdUGGCdUCGGAGAdUGdUGdUAdUAAGAGACAGdUCdUrGrG+G'}

@dataclass(frozen=True)
class Residue:
    base: str
    sugar: str
    abasic: bool=False
    def __post_init__(self):
        if self.base not in 'ACGTU' or self.sugar not in {'DNA','RNA','LNA'}:raise ValueError('invalid nucleotide')
        if self.abasic and (self.base,self.sugar)!=('U','DNA'):raise ValueError('only selected dU glycosylase product represented')
    def udg(self):return replace(self,abasic=True) if (self.base,self.sugar)==('U','DNA') else self

@dataclass(frozen=True)
class TSO:
    residues: tuple[Residue,...]
    biotin5: bool=True
    backbone_retained: bool=True
    def __post_init__(self):
        if not self.residues or not self.backbone_retained:raise ValueError('TSO backbone cannot disappear through base excision')
    @classmethod
    def source(cls,version):
        raw=TSO_WRITTEN[version];tokens=re.findall(r'dU|rG|\+G|[ACGT]',raw)
        if ''.join(tokens)!=raw:raise ValueError('unparsed source modification')
        return cls(tuple(Residue('U','DNA') if t=='dU' else Residue('G','RNA') if t=='rG' else Residue('G','LNA') if t=='+G' else Residue(t,'DNA') for t in tokens))
    def udg(self):return replace(self,residues=tuple(r.udg() for r in self.residues))
    @property
    def abasic_positions(self):return tuple(i for i,r in enumerate(self.residues) if r.abasic)
    def complementary_copy(self):
        if self.abasic_positions:raise ValueError('abasic-template traversal requires a separate specified path')
        comp={'A':'T','C':'G','G':'C','T':'A','U':'A'}
        return ''.join(comp[r.base] for r in reversed(self.residues))

@dataclass(frozen=True)
class TailPath:
    rna: str
    endogenous_tail: int=0
    added_tail: int=0
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or self.endogenous_tail<0 or self.added_tail<0:raise ValueError('explicit RNA and nonnegative tail lengths required')
    def extend_selected(self,number):
        if not isinstance(number,int) or number<=0:raise ValueError('selected positive addition length required; source yield distribution unknown')
        return replace(self,added_tail=self.added_tail+number)
    @property
    def tailed_rna(self):return self.rna+'A'*(self.endogenous_tail+self.added_tail)

def oligo_dt(version):
    if version==1:
        return Construct([Segment('v1 handle','CATA'+nx.ADAPTOR_S7),Segment('dT30','T'*30),Segment('anchor','VN',placeholder=True)])
    if version!=2:raise ValueError('source versions1/2 only')
    return Construct([Segment('v2 handle',nx.S5+'AGTTGTATCAACTCAGAC'),Segment('constrained UMI','NNNHNNNHNNHNNHNN',placeholder=True,feature=feature('smart_total_v2_umi','umi','degenerate')),
       Segment('local linker','GCTGTAAC'),Segment('dT22','T'*22),Segment('anchor','VN',placeholder=True)])

def first_strand_reference(version, *, switched=False):
    parts = [*oligo_dt(version), Segment('Variable cDNA insert', 'X' * 24, placeholder=True)]
    if switched:
        parts.append(Segment('Copied TSO DNA', TSO.source(version).complementary_copy(),
                             inferred=True))
    return Construct(parts, name='Representative first-strand cDNA')


def first_strand_view(version, *, switched=False, udg=False):
    state = Scene()
    state.strand('cDNA', list(first_strand_reference(version, switched=switched)),
                 label='INFERRED — selected cDNA copy', mod5='biotin')
    state.strand('RNA template', [Segment('Remaining RNA template', '[RNA]', placeholder=True)])
    if udg:
        processed = TSO.source(version).udg()
        segments = [Segment(f'Position {i}', 'X' if residue.abasic else residue.base,
                            placeholder=residue.abasic, note='Abasic site' if residue.abasic else '')
                    for i, residue in enumerate(processed.residues, start=1)]
        state.strand('TSO', segments, label='TSO after selected dU excision', mod5='biotin')
        state.note('TSO', 'The TSO backbone retains the abasic positions. Uracil is released separately.')
    return state


def graph_for_version(version=2,collection=False):
    if version not in {1,2}:raise ValueError('versions1/2 only')
    g=ProtocolGraph('Smart-seq-total v'+str(version)+' — RNA/TSO prefix',authority=SOURCE,representation='published_instance')
    if collection:
        raw=g.input('sorted_cells','Actual sorted single-cell collection across source eight384-well plates; occupied well counts/identities unassigned',K.BIOLOGICAL,primary=True)
        lysis=g.input('lysis_allocations','Per-well0.3ul source lysis buffer allocations:4U RRI/0.12percentTriton/TE; total quantity/occupied well multiplicity unassigned. Biotin oligo(dT) component declared separately below from same lysis inventory.',K.MOLECULAR)
        ercc=g.input('ercc','Actual per-well0.1ul1:300000 ERCC spike allocations, total occupied well count unassigned',K.MOLECULAR)
        heat = g.input('lysis_heat', '72 °C for 3 min in each well', K.CONDITION)
        heated = g.product('heated_cell_rna', 'Heated lysates and ERCC spike-ins in their source wells',
                           K.MOLECULAR)
        g.react('cell_lysis', 'Heat the plates to lyse cells and denature RNA',
                S.THERMAL_TREATMENT,
                ((raw, R.TEMPLATE), (lysis, R.STRUCTURAL), (ercc, R.SPIKE_IN), (heat, R.CONDITION)),
                (heated,), source=SOURCE)
        ice = g.input('lysis_ice', 'Immediately place the plates on ice', K.CONDITION)
        prior = g.product('cell_rna', 'Cooled lysates in their source wells; native RNA ends unassigned',
                          K.MOLECULAR)
        g.react('cool_lysate', 'Cool each lysate on ice before adding the tailing mix',
                S.THERMAL_TREATMENT, ((heated, R.TEMPLATE), (ice, R.CONDITION)), (prior,),
                changes_molecule=False, source=SOURCE)
        g.declare_reviewed_scope(('sorted_cells', 'lysis_allocations', 'ercc', 'lysis_heat',
                                  'cell_lysis', 'lysis_ice', 'cool_lysate'), SOURCE)
    else:
        prior=g.input('cell_rna','Single-cell total RNA after source72°C3min lysis; original RNA ends/circular species retained as unassigned populations',K.MOLECULAR,primary=True)
    polya=g.input('polya','E.coli poly(A) polymerase, source version-specific activity,37°C15min',K.CATALYST)
    atp=g.input('atp','ATP source version-specific concentration; incorporation length unassigned',K.MOLECULAR)
    cap_inputs = ()
    selected_product = None
    chemical_state = {'added_tail': 'unassigned length', 'native_RNA_retained': True}
    action = 'Source polyadenylation'
    if version == 2:
        cap = g.input('capping_enzyme', 'Vaccinia capping enzyme, 0.1 U in the reported simultaneous mix',
                      K.CATALYST)
        donors = g.input('cap_donors', 'Reported GTP (0.05 mM) and SAM (2.5 nM) in the same well mixture',
                         K.MOLECULAR)
        cap_inputs = ((cap, R.CATALYST), (donors, R.STRUCTURAL))
        selected_product = Scene()
        selected_product.strand('selected tailed and capped RNA', [
            Segment('RNA body', '[RNA]', placeholder=True),
            Segment('added 3′ tail', '[poly(A)]', placeholder=True),
        ], label='Selected linear RNA with a capped 5′ end and added poly(A)',
            mod5='m⁷G(5′)-ppp-(5′)')
        selected_product.note('selected tailed and capped RNA',
                              'Cap-0 is inferred for a selected eligible 5′ triphosphate RNA. '
                              'Other input end classes remain in the preparation with unspecified fates.')
        chemical_state['selected_5prime_relation'] = ('5′ triphosphate RNA', 'Cap-0')
        action += ' with simultaneous capping'
    tailed = g.product('tailed', 'Poly(A)-treated well RNA; native versus added tail length unresolved',
                       K.MOLECULAR, state=selected_product, chemical_state=chemical_state,
                       inferred=version == 2)
    g.react('tail', action if version == 1 else 'INFERRED — ' + action, S.TAILING,
            ((prior, R.TEMPLATE), (polya, R.CATALYST), (atp, R.STRUCTURAL)) + cap_inputs,
            (tailed,), source=SOURCE if version == 1 else SOURCE + '; ' + CAP_AUTHORITY,
            reason='Selected linear RNA contributes the illustrated product. Original end classes, '
                   'circular RNA fates and the extent of treatment across the wells remain open.')
    primer=g.input('oligo_dt','Source biotinylated anchored oligo-dT'+(' with constrained16baseUMI' if version==2 else ''),K.OLIGO,state=oligo_dt(version),chemical_state={'modification':'source5primebiotin; present in initial lysis allocations, not freshly added after tailing'})
    rt=g.input('ssii','Actual source SuperScriptII15U per-well allocations,42°C90min; same reaction across template switching',K.CATALYST)
    extra_rt=()
    if collection:
        rtnt=g.input('rt_dntp','Actual per-well source RT dNTP allocations1.5mM; component of source1ul RT mix, not a fresh additional dose',K.MOLECULAR)
        rtri=g.input('rt_rri','Actual per-well4U RRI allocation within same source1ul RT mixture',K.CATALYST)
        rtb=g.input('rt_buffer','Actual per-well RT allocation components:1.5xFirstStrand,7.5mMDTT,1.5Mbetaine,10mMMgCl2; same1ul source RT mix. Packaging/total volume unassigned.',K.MOLECULAR)
        extra_rt=((rtnt,R.STRUCTURAL),(rtb,R.STRUCTURAL),(rtri,R.CATALYST))
        g.declare_reviewed_scope(('rt_dntp','rt_buffer','rt_rri'),SOURCE)
    cdna=g.product('firststrand','Selected oligo-dT-primed cDNA with RNA template retained; actual priming sites and residual RNA classes unassigned',K.MOLECULAR, state=first_strand_view(version), inferred=True,
                   chemical_state={'RNA_retained':True,'primer':oligo_dt(version)})
    tso=g.input('tso','Source5′biotin TSO; TableS2 dU/RNA/LNA identity retained',K.OLIGO,chemical_state=TSO.source(version))
    carried_rt = g.product('rt_for_switch', 'SuperScript II already present in the first-strand reaction',
                           K.CATALYST)
    carried_tso = g.product('tso_for_switch', 'Co-present template-switch oligo from the same RT mix',
                            K.OLIGO, chemical_state=TSO.source(version))
    g.react('rt','INFERRED — selected first-strand cDNA and retained RNA', S.REVERSE_TRANSCRIPTION,
            ((tailed,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST),(tso,R.STRUCTURAL))+extra_rt,
            (cdna,carried_rt,carried_tso), source=SOURCE)
    switched=g.product('switched','Conditional TSO-templated cDNA extension; original RNA and free/extended TSO populations retained',K.MOLECULAR, state=first_strand_view(version, switched=True), inferred=True,
                       chemical_state={'RNA_retained':True,'tso':TSO.source(version),'copied_TSO_DNA':TSO.source(version).complementary_copy(),'copy_scope':'selected complete TSO-templated path, efficiency/truncation unassigned'})
    g.react('switch','INFERRED — extend the selected cDNA across the TSO in the same reaction',
            S.TEMPLATE_SWITCHING,((cdna,R.TEMPLATE),(carried_tso,R.STRUCTURAL),(carried_rt,R.CATALYST)),
            (switched,),source=SOURCE)
    heat = g.input('rt_stop_heat', '85 °C for 5 min', K.CONDITION)
    stopped = g.product('rt_stopped', 'Heat-terminated reverse transcription mixture',
                        K.MOLECULAR, state=switched.state, chemical_state=switched.chemical_state)
    g.react('stop_rt', 'Heat-terminate reverse transcription before UDG digestion',
            S.THERMAL_TREATMENT, ((switched, R.TEMPLATE), (heat, R.CONDITION)),
            (stopped,), changes_molecule=False)
    udg = g.input('udg', '1 U UDG (NEB M0280S)' if version == 1 else '2 U UDG (NEB M0280S)',
                  K.CATALYST)
    udg_digestion = g.input('udg_digestion_buffer', 'Source TSO digestion buffer', K.CONDITION)
    udg_temperature = g.input('udg_temperature',
                              '37 °C for 30 min' if version == 1 else '37 °C for 60 min',
                              K.CONDITION)
    excised=g.product('abasic_tso','Selected dU base-excision products; TSO backbone retained with AP sites and liberated uracil; cDNA/RNA remain in reaction',K.MOLECULAR, state=first_strand_view(version, switched=True, udg=True), inferred=True,
                      chemical_state={'tso':TSO.source(version).udg(),'liberated_bases':'uracil from selected dU sites; not yet physically removed','cDNA':'copied canonical DNA retained','RNA_retained':True})
    g.react('udg_excision','INFERRED — excise TSO uracil bases while retaining copied cDNA',S.DIGESTION,((stopped, R.TEMPLATE), (udg, R.CATALYST), (udg_digestion, R.CONDITION),
             (udg_temperature, R.CONDITION)), (excised,))
    endpoint = excised
    if version == 1:
        from pcr import PrimerExtension

        v1_source = 'Published PMC8713755 Materials and Methods line 117 and Supplementary Table S2'
        forward = g.input('v1_pcr_forward', 'Printed v1 cDNA amplification forward primer',
                          K.OLIGO, state=Construct([Segment('v1 forward', 'TCGTCGGCAGCGTCAGTTGTATCAACT')]),
                          source=v1_source)
        reverse = g.input('v1_pcr_reverse', 'Printed v1 cDNA amplification reverse primer',
                          K.OLIGO, state=Construct([Segment('v1 reverse', 'GTCTCGTGGGCTCGGAGATGTG')]),
                          source=v1_source)
        mix = g.input('v1_pcr_mix', 'KAPA HiFi PCR mix from the v1 cDNA amplification',
                      K.CATALYST, source=v1_source)
        retained_cdna = Construct(excised.state.strands['cDNA'].segs,
                                  name='Retained v1 switched cDNA after UDG')
        first = PrimerExtension(retained_cdna, forward.state,
                                len(forward.state), 'Forward primer pairs to the copied v1 TSO.')
        second = PrimerExtension(first.product(), reverse.state, len(reverse.state),
                                 'Reverse primer pairs to the copied v1 oligo-dT handle.')
        endpoint = g.product('v1_pcr_product', 'Selected v1 cDNA duplex after preamplification',
                             K.MOLECULAR, state=second.product('INFERRED — v1 cDNA PCR duplex'),
                             inferred=True)
        g.react('v1_preamplify', 'INFERRED — v1 cDNA preamplification immediately after UDG',
                S.PCR, ((excised, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                        (mix, R.CATALYST)), (endpoint,), source=v1_source,
                geometry=StrandPCRGeometry(
                    excised.state, (PCRStrandContact('cDNA', forward.id, forward.state, first.anneal_nt),),
                    'The printed forward primer has a checked contact on the copied TSO on '
                    'the retained v1 first strand. The reverse primer contacts its conditional '
                    'daughter. Native well occupancy remains open.',
                ))
        g.annotate(DetailView('v1_preamplify', 'INFERRED — second v1 PCR copy',
                              second.statement, second.rows()))
        g.declare_reviewed_scope((forward.id, reverse.id, mix.id, 'v1_preamplify'), v1_source)
        cleanup_source = 'Published PMC8713755 Materials and Methods line 117, v1 post-preamplification workup'
        beads = g.input('v1_cleanup_beads', '1× AMPure bead allocation on the Bravo liquid handler',
                        K.SELECTION, source=cleanup_source)
        recovered = g.product('v1_clean_cdna', 'Purified v1 cDNA used for concentration measurement',
                              K.MOLECULAR, state=endpoint.state)
        discarded = g.product('v1_cleanup_discarded', 'Physically separated AMPure fractions', K.WASTE)
        g.react('v1_cleanup', 'Recover v1 cDNA after preamplification',
                S.CLEANUP, ((endpoint, R.TEMPLATE), (beads, R.SELECTION)), (recovered, discarded),
                changes_molecule=False, source=cleanup_source)
        g.discard(discarded, 'Excluded by AMPure workup; exact class-specific recovery remains open.')
        g.declare_reviewed_scope((beads.id, 'v1_cleanup'), cleanup_source)
        assay = g.product('v1_picogreen_aliquot', 'Analytical material for PicoGreen measurement',
                          K.QC, state=recovered.state)
        retained = g.product('v1_measured_stock', 'Separate retained v1 cDNA', K.MOLECULAR,
                             state=recovered.state)
        g.react('v1_split_for_measurement', 'Allocate cDNA for separate fluorescence measurement',
                S.SPLIT, ((recovered, R.TEMPLATE),), (assay, retained),
                changes_molecule=False, source=cleanup_source)
        dye = g.input('v1_picogreen', 'Quant-iT PicoGreen Q33120', K.MOLECULAR)
        reader = g.input('v1_reader', 'SpectraMax i3x fluorescence reader', K.CONDITION)
        result = g.product('v1_concentration', 'Measured per-well cDNA concentration', K.CONDITION)
        measured = g.product('v1_assayed_dna', 'Measured analytical aliquot', K.QC)
        g.react('v1_measure_cdna', 'Measure the analytical aliquot in the fluorescence assay',
                S.GENERIC, ((assay, R.TEMPLATE), (dye, R.STRUCTURAL), (reader, R.CONDITION)),
                (result, measured), changes_molecule=False, source=cleanup_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analytical material outside the indexed library.'))
        diluent = g.input('v1_dilution', 'Dilution to 0.2 ng/µL', K.CONDITION)
        diluted = g.product('v1_diluted', 'Normalized v1 cDNA for indexing', K.MOLECULAR,
                            state=retained.state)
        g.react('v1_normalize', 'Dilute the retained cDNA to the reported concentration', S.GENERIC,
                ((retained, R.TEMPLATE), (result, R.CONDITION), (diluent, R.CONDITION)),
                (diluted,), changes_molecule=False, source=cleanup_source)
        aliquot = g.product('v1_index_input', '1.5 µL v1 cDNA selected for indexing', K.MOLECULAR,
                            state=diluted.state)
        reserve = g.product('v1_untransferred_cdna', 'Remaining normalized cDNA', K.MOLECULAR)
        g.react('v1_index_allocate', 'Allocate the selected 1.5 µL cDNA input', S.SPLIT,
                ((diluted, R.TEMPLATE),), (aliquot, reserve), changes_molecule=False, source=cleanup_source)
        g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED, 'Later fate unassigned.'))
        i5 = g.input('v1_i5', '0.4 µL of 5 µM i5 indexing primer; order unassigned', K.OLIGO)
        i7 = g.input('v1_i7', '0.4 µL of 5 µM i7 indexing primer; order unassigned', K.OLIGO)
        master = g.input('v1_index_master', 'Polymerase in the reported 2× KAPA master mix', K.CATALYST)
        program = g.input('v1_index_program', 'Source 5 µL indexing PCR with eight cycles', K.CONDITION)
        indexed_state = Scene()
        indexed_state.strand('v1 indexed library class', [
            Segment('Unassigned outer arm and index', '[index arm]', placeholder=True),
            *[replace(part, inferred=True) for part in aliquot.state],
            Segment('Unassigned opposite outer arm and index', '[opposite index arm]', placeholder=True),
        ], label='INFERRED — representative indexed copy retaining both preamplification handles')
        index_reference = PCRGeometry.exact(
            aliquot.state, PCRPrimer('Nextera-family i7 contact', nx.S7, len(nx.S7)),
            PCRPrimer('Nextera-family i5 contact', nx.S5, len(nx.S5)),
            statement='The source-derived v1 preamplified cDNA has both inward-facing '
                      'Nextera-family terminal tracts. This compatibility supports '
                      'the shown reference contacts. The actual primer orders are unassigned.',
        )
        endpoint = g.product('v1_indexed', 'v1 indexed cDNA; final molecular structure unresolved',
                             K.MOLECULAR, state=indexed_state)
        g.react('v1_index', 'INFERRED — retain the cDNA interval during direct v1 indexing', S.PCR,
                ((aliquot, R.TEMPLATE), (i5, R.STRUCTURAL), (i7, R.STRUCTURAL),
                 (master, R.CATALYST), (program, R.CONDITION)), (endpoint,),
                geometry=PCRGeometry.unavailable(
                    aliquot.state, reason='The defining v1 Methods specify direct PCR indexing, '
                                         'with no selected i5/i7 orders or occupied contact on this copy.'),
                source=cleanup_source)
        g.annotate(DetailView('v1_index', 'INFERRED — compatible v1 indexing-primer contact tracts',
                              index_reference.statement, state=index_reference.rows()))
        g.declare_reviewed_scope((dye.id, reader.id, 'v1_split_for_measurement', 'v1_measure_cdna',
                                  diluent.id, 'v1_normalize', 'v1_index_allocate',
                                  i5.id, i7.id, master.id, program.id, 'v1_index'), cleanup_source)
        pool_source = 'Published PMC8713755 Library Pooling, Ribosomal Sequence Digestion, and Sequencing, lines 129–131'
        other_wells = g.input('v1_other_plate_wells', 'Other prepared library wells on the same plate',
                              K.MOLECULAR, source=pool_source)
        pool = g.product('v1_plate_pool', 'Pooled v1 plate library, before AMPure recovery',
                         K.MOLECULAR, state=endpoint.state)
        g.react('v1_pool_plate', 'Combine the indexed well with other plate libraries', S.POOL,
                ((endpoint, R.TEMPLATE), (other_wells, R.TEMPLATE)), (pool,),
                changes_molecule=False, source=pool_source)
        pool_beads = g.input('v1_pool_ampure', '0.8× AMPure bead allocation for the plate pool',
                             K.SELECTION, source=pool_source)
        endpoint = g.product('v1_clean_plate_pool', 'Recovered v1 plate library pool',
                             K.MOLECULAR, state=pool.state)
        rejected = g.product('v1_plate_pool_removed', 'Separated plate-pool AMPure fractions', K.WASTE)
        g.react('v1_clean_pool', 'Recover the first AMPure-purified plate pool', S.CLEANUP,
                ((pool, R.TEMPLATE), (pool_beads, R.SELECTION)), (endpoint, rejected),
                changes_molecule=False, source=pool_source)
        g.discard(rejected, 'Removed during purification. Individual library recoveries are unassigned.')
        g.declare_reviewed_scope((other_wells.id, 'v1_pool_plate', pool_beads.id, 'v1_clean_pool'),
                                  pool_source)
    remaining = ('Downstream v1 DASH handling and sequencing geometry remain unassembled.' if version == 1
                 else 'Remaining TSO/AP processing, PCR/indexing, DASH and sequencing remain unassembled.')
    g.mark_terminal(Terminal(endpoint.id, Disposition.UNRESOLVED, remaining))
    g.declare_reviewed_scope(['cell_rna','polya','atp','tail','oligo_dt','ssii','rt','tso','switch','rt_stop_heat','stop_rt','udg','udg_digestion_buffer','udg_temperature','udg_excision'],SOURCE)
    if version==2:g.declare_reviewed_scope(['capping_enzyme','cap_donors'],SOURCE)
    if version == 1:
        source_gap = 'Native v1 indexing contacts, ensuing workup and acquired read geometry'
        source_detail = 'Published Methods 115–133, Supplementary Protocol and Table S2.'
    else:
        source_gap = 'v2 indexing, pooling, DASH and readout after the cDNA prefix'
        source_detail = (
            'Published Methods 125–133, SI Fig. S2a library scheme, Supplementary Protocol and '
            'Table S2 p. 37; Illumina adapter and NextSeq custom-primer documentation; '
            'GSM5211026/SRR14068615. Reviewed 2026-12-20: the selected representative molecule '
            'is modelled through the dual-indexed library; whole-well RNA end occupancy and the '
            'loaded Read 1 stock remain stated limits.'
        )
    g.add_source_item(SourceItem('unreviewed_remaining_preparation', source_gap, source_detail))
    if version==1:
        g.annotate(Highlight('tso','Source TSO notation: explicit dU table used',
            'Published main Methods117/PDFp6 prints UCGUCGGCAGCGUCAGUUGUAUCAACUCAGACAUrGrG+G, whereas SI TableS2p37 explicitly marks internal deoxyU as dU. Bare U in the main oligo string does not by itself specify RNA sugar and can abbreviate dU; no RNA-versus-DNA conflict or publication error is established. Local ordered residues follow the explicit TableS2 notation, without claiming an independently verified order sheet.'))
    return g

def protocol_graph():return full_v2_graph().require_publishable()
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();t=TSO.source(2);u=t.udg()
    c('UDG preserves backbone residue positions and terminal RNA/LNA', (len(u.residues),u.residues[-3:]),(len(t.residues),t.residues[-3:]))
    c('only DNA uracils become abasic',all((r.base,r.sugar)==('U','DNA') for r in u.residues if r.abasic),True)
    c('RNA uracil is not silently made UDG-susceptible',Residue('U','RNA').udg().abasic,False)
    try:u.complementary_copy();bad=False
    except ValueError:bad=True
    c('AP traversal cannot masquerade as ordinary complete copying',bad,True)
    a=TailPath('CGU',2).extend_selected(3);b=TailPath('CGU',0).extend_selected(5)
    c('same acquired tail cannot determine endogenous polyA status',(a.tailed_rna==b.tailed_rna,a.endogenous_tail!=b.endogenous_tail),(True,True))
    c('v2 UMI keeps constrainedH synthesis',next(s.top for s in oligo_dt(2) if s.feature),'NNNHNNNHNNHNNHNN')
    original=Source(sources_root()/'smart-seq-total__10.1073+pnas.2113568118'/'pnas.2113568118_supp_pnas.2113568118.sapp.pdf.txt','SI TableS2, rendered originalp37 inspected')
    if have(c,original,label='original oligos'):
        text=''.join(original.path.read_text().split())
        for v in (1,2):c('sourceTSOv'+str(v)+' full modification spelling',TSO_WRITTEN[v] in text,True)
        c('sourcev2 anchored UMI primer sequence',''.join(s.top for s in oligo_dt(2)) in text,True)
        c('Table S2 custom Index 2 primer matches the complete order', V2_INDEX2 in text, True)
    full=protocol_graph()
    # TableS2 v2 FW/RV cDNA Amp and index Amp are produced reagent components,
    # so the external-input oligo guard does not inspect them.
    if have(c,original,label='Produced v2 PCR reagent source transcription'):
        text=''.join(original.path.read_text().split())
        for key,written in (('preamplify_fw','GCTCGGAGATGTGTATAAGAGACAG'),
                            ('preamplify_rv','TCGTCGGCAGCGTCAGTTG'),
                            ('index_pcr_fw','GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTC')):
            actual=''.join(segment.top for segment in full.materials[key].state)
            c('TableS2 whole produced '+key,(actual,written in text),(written,True))
    indexed = full.materials['index_pcr_product']
    c('The indexed library carries the IndexAmp tail after the i7 entry',
      indexed.state.top().upper().find(full.materials['index_pcr_fw'].state.top()),
      len(il.P7) + 12)
    c('Fig. S2a orientation: UMI is read first by the Methods Read 1 primer',
      [(span.read, span.segment, span.cycle_start, span.cycle_end) for span in
       sp.feature_spans(full.sequencing['loading_selected'].library,
                        full.sequencing['loading_selected'].primers,
                        full.sequencing['loading_selected'].read_lengths)],
      [('Read 1', 'UMI', 1, 16), ('Index 1 (i7)', 'i7', 1, 12), ('Index 2 (i5)', 'i5', 1, 12)])
    c('Selected v2 route is publishable', full.publication_problems(), [])
    c('Eight distinct normalized source plate aliquots enter final pool',tuple(p.material for p in full.steps['eight_plate_pooling'].inputs),tuple('plate'+str(i)+'_pool_aliquot_selected' for i in range(1,9)))
    c('Independent PhiX control enters the final sample pool',tuple(p.material for p in full.steps['phix_mix'].inputs),
      ('eight_plate_pool','phix_aliquot_selected'))
    c('Loading samples the pool after PhiX addition',full.steps['loading'].inputs[0].material,'phix_mix_product')
    c('The reported v2 instrument receives the PhiX-containing pool', tuple(port.material for port in full.steps['loading'].inputs), ('phix_mix_product', 'nextseq_500'))
    c('ERCC stock contributes through physical primary preparation','ercc' in full._contributing_origins('loading_selected'),True)
    c('UDG treated mixture reaches PCR before physical removal',full._consumers['abasic_tso'],['preamplify'])
    c.report()



def v2_preamplification_geometry(first_strand, forward, reverse):
    from pcr import PCRGeometry, PCRPrimer, PrimerExtension

    first = PrimerExtension(first_strand, forward, len(forward),
                            "Table S2 forward primer pairs to the copied TSO DNA.")
    daughter = first.product("Representative first PCR copy")
    second = PrimerExtension(daughter, reverse, len(reverse),
                             "The reverse primer pairs to the copied oligo-dT handle.")
    duplex = second.product("Representative v2 cDNA amplification duplex")
    geometry = PCRGeometry.exact(
        duplex, PCRPrimer("Table S2 cDNA Amp RV", reverse.top()),
        PCRPrimer("Table S2 cDNA Amp FW", forward.top()),
        statement="Both primers face inward on the representative duplex derived "
                  "from successive copies. The native insert remains variable.")
    return first, second, geometry



def full_v2_graph():
    from protocol_graph import DepositedReadLayout, DetailView, SequencingPlan, SourceCoverage
    from pcr import PCRGeometry, PCRPrimer, PrimerExtension
    g=graph_for_version(2,collection=True)
    # The prefix represents the complete reaction collection, not one cell copied eight times.
    del g.terminals['abasic_tso']
    def inp(k,label,kind=K.MOLECULAR):return g.input(k,label,kind)
    def op(k,label,x,extras,kind,geometry=None,*,state=None):
        out=g.product(k+'_product',label+'; whole occupied library molecules and recovery distributions unassembled',K.MOLECULAR, state=state, inferred=state is not None)
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(extras),(out,),geometry=geometry,source=SOURCE)
        return out
    def clean(k,x,ratio):
        b=inp(k+'_beads',ratio+' source AMPure allocations per corresponding compartment',K.SELECTION)
        out=g.product(k+'_kept','Recovered DNA collection after '+ratio+' cleanup',K.MOLECULAR,state=x.state);w=g.product(k+'_removed','Corresponding physically removed bead/wash fractions',K.WASTE)
        g.react(k,'Source '+ratio+' cleanup of corresponding compartment collection',S.CLEANUP,((x,R.TEMPLATE),(b,R.SELECTION)),(out,w));g.discard(w,'Physical removed fractions, not catalytic disappearance.');return out
    def select(k,x,label):
        take=g.product(k+'_selected',label,x.kind,state=x.state);rest=g.product(k+'_remainder','Remaining source stock in matching compartments; volume unassigned',x.kind,state=x.state)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest),changes_molecule=False)
        g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferred source stock, no full-stock loading inference.'));return take
    def pcr(k,x,programme,fw,rv,index=False):
        stock=inp(k+'_supplies',('Actual per-well IndexAmp, i5 and i7 aliquots plus KAPA mix; final 4 µL includes 1.5 µL cDNA' if index else 'Actual per-well3.2ul source PCR mix allocations, final1x KAPA HiFi plus0.5uM forward/reverse primers; occupied well count/total supply unassigned'))
        polymerase=g.product(k+'_enzyme','KAPA HiFi polymerase component from actual source KAPA supply allocations',K.CATALYST)
        nt=g.product(k+'_nt','Nucleotide component of same actual KAPA supply allocations',K.MOLECULAR);buf=g.product(k+'_buf','Buffer component of same actual KAPA supply allocations',K.CONDITION)
        f=g.product(k+'_fw','Source forward/IndexAmp primer component',K.OLIGO,state=Construct([Segment('source primer',fw)]))
        if index:
            # The paper dispenses the three primer stocks separately; the inventory
            # groups the allocations across wells without implying a shared cocktail.
            # INFERRED (2026-12-20 standard-vendor rule): SI Fig. S2a labels Illumina
            # adapter 1-i5 on the oligo(dT) handle and Illumina adapter 2-i7 on the
            # IndexAmp end. The printed handles start with the Nextera S5/S7 entry
            # tracts, so the index primers are drawn as Nextera-form P5/P7 primers
            # with the 12-base index windows reported by the Methods.
            def index_primer(side, arm, arm_tag, entry, entry_name, entry_tag):
                return Construct([
                    Segment(arm_tag.upper() + ' flow-cell arm', arm, arm_tag, inferred=True),
                    Segment(side + ' well index', 'N' * 12, 'cbc', placeholder=True, inferred=True,
                            feature=feature('smart_total_v2_' + side, 'sample_index', 'unknown')),
                    Segment(entry_name, entry, entry_tag, inferred=True)],
                    name='INFERRED — Nextera-form ' + side + ' indexing primer')
            i5_oligo = index_primer('i5', il.P5, 'p5', nx.S5, 'S5 primer entry', 's5')
            i7_oligo = index_primer('i7', il.P7, 'p7', nx.S7, 'S7 primer entry', 's7')
            i5 = g.product(k + '_i5', 'INFERRED — i5 indexing primer: P5 arm, 12-base index, S5 entry',
                           K.OLIGO, state=i5_oligo, inferred=True)
            i7 = g.product(k + '_i7', 'INFERRED — i7 indexing primer: P7 arm, 12-base index, S7 entry',
                           K.OLIGO, state=i7_oligo, inferred=True)
            primer_components=(f,i5,i7)
        else:
            reverse=g.product(k+'_rv','Source reverse primer component',K.OLIGO,
                              state=Construct([Segment('source primer',rv)]))
            primer_components=(f,reverse)
        g.react(k+'_components','Identify components of the source PCR allocations',S.GENERIC,
                ((stock,R.TEMPLATE),),(polymerase,nt,buf,*primer_components),
                changes_molecule=False,source=SOURCE)
        inputs = (*((primer,R.STRUCTURAL) for primer in primer_components),
                  (polymerase,R.CATALYST),(nt,R.NUCLEOTIDES),(buf,R.CONDITION))
        if index:
            extension = PrimerExtension(
                x.state, f.state, anneal_nt=27,
                statement="The 27-base terminal tract pairs to the TSO-derived end of the "
                          "representative duplex. Extension would copy the opposite end "
                          "including the UMI. Other index-primer contacts remain open.",
            )
            copy = extension.product("Representative IndexAmp copy")
            copy_view = Scene()
            copy_view.strand("copy", [replace(part, inferred=True) for part in copy], label=copy.name)
            g.annotate(DetailView(x.id, 'INFERRED — IndexAmp extension on the representative duplex',
                                  extension.statement, state=extension.rows()))
            main_read1 = sp.custom("Read 1", "Main Methods Read 1", MAIN_V2_READ1, SOURCE)
            table_read1 = sp.custom("Read 1", "Table S2 Read 1", TABLE_V2_READ1, SOURCE)
            main_contact = PCRGeometry.single_contact(
                x.state, PCRPrimer(main_read1.name, main_read1.seq, len(main_read1.seq)),
                strand="bottom", statement="The full main Methods primer matches the "
                "oligo(dT)-derived handle of the representative cDNA.",
            )
            umi, = sp.feature_spans(x.state, (main_read1,), {"Read 1": 30})
            table_sites = sp.locate_all(x.state, table_read1, min_anneal=1)
            table_footprint = max(
                (len(table_read1.seq) - hit.free5 for hit in table_sites), default=0,
            )
            g.annotate(DetailView(
                x.id, 'INFERRED — Compare the two printed Read 1 primers',
                f"The main Methods candidate would read the UMI in cycles {umi.cycles}. "
                f"The longest exact Table S2 3′ suffix anywhere on this reference has "
                f"{table_footprint} paired bases. This comparison uses the representative "
                "pre-indexing cDNA; the loaded primer and final library remain unresolved.",
                state=main_contact.rows(),
            ))
            index2 = sp.custom("Index 2 (i5)", "Published custom Index 2 primer", V2_INDEX2, SOURCE)
            index2_hit = sp.locate(x.state, index2, min_anneal=len(index2.seq))
            if index2_hit is None or index2_hit.strand == main_contact.forward_hit.strand:
                raise ValueError("The published Index 2 primer must land opposite the main Methods Read 1 primer")
            index2_contact = PCRGeometry.single_contact(
                x.state, PCRPrimer(index2.name, index2.seq, len(index2.seq)),
                strand=index2_hit.strand,
                statement="The published Index 2 primer pairs across the full opposite strand of "
                          "the same handle on this pre-indexing cDNA reference.",
            )
            g.annotate(DetailView(
                x.id, 'INFERRED — Custom Index 2 primer on the opposite handle strand',
                index2_contact.statement + " This orientation extends away from the UMI. "
                "The index itself and occupied site on the final library remain open.",
                state=index2_contact.rows(),
            ))
            outer = PCRGeometry.exact(
                copy,
                PCRPrimer('i7 indexing primer', i7_oligo.top(), len(nx.S7), inferred=True),
                PCRPrimer('i5 indexing primer', i5_oligo.top(), len(nx.S5), inferred=True),
                statement='INFERRED — the S7 entry of the i7 primer pairs with the IndexAmp-installed '
                          'end and the S5 entry of the i5 primer pairs with the copied oligo(dT) handle. '
                          'Both face inward on the IndexAmp daughter, so the amplicon carries P7, i7, '
                          'the retained cDNA interval with its UMI, i5 and P5.')
            library = pcr_product(outer, i7_oligo, i5_oligo, whole_placeholders=True,
                                  name='INFERRED — dual-indexed v2 library, representative well')
            names = {'source primer': 'IndexAmp mosaic-end tract', "Copied TSO DNA'''": 'TSO-derived end',
                     "Variable cDNA insert'''": 'cDNA insert', "anchor'''": 'VN anchor copy',
                     "dT22'''": 'poly(A) copy of dT22', "local linker'''": 'oligo(dT) linker copy',
                     "constrained UMI'''": 'UMI', "v2 handle'''": 'custom Read 1 handle',
                     "source primer'": 'cDNA Amp handle end', "S5 primer entry'": 'S5 entry',
                     "i5 well index'": 'i5', "P5 flow-cell arm'": 'P5 arm',
                     'P7 flow-cell arm': 'P7 arm', 'i7 well index': 'i7', 'S7 primer entry': 'S7 entry'}
            library = Construct([replace(part, name=names[part.name.split(': ', 1)[1].split(' / ')[-1]],
                                         inferred=True) for part in library], name=library.name)
            g.annotate(DetailView(x.id, 'INFERRED — i7 and i5 indexing primers on the IndexAmp daughter',
                                  outer.statement + ' The study index members and the precise '
                                  'junction lengths of its ordered primers are not printed.',
                                  state=outer.rows()))
            geometry = PCRGeometry.single_contact(
                x.state, PCRPrimer('Source IndexAmp', f.state.top(), extension.anneal_nt),
                strand='top', statement='The IndexAmp 3′ tract pairs on the selected retained '
                                        'cDNA duplex. The i5 and i7 contacts are on its daughter '
                                        'strand and are shown in the indexing-primer detail.')
            indexed = op(k, programme, x, inputs, S.PCR, geometry=geometry, state=library)
            g.annotate(DetailView(k, 'INFERRED — IndexAmp daughter before the outer indexing primers act',
                                  'The IndexAmp daughter is an intermediate of the same PCR. '
                                  'Its ends carry the S7 and S5 entry tracts used by the index primers.',
                                  state=copy_view))
            return indexed
        retained_cdna = Construct(x.state.strands['cDNA'].segs,
                                  name='Retained v2 switched cDNA after UDG')
        first, second, geom = v2_preamplification_geometry(retained_cdna, f.state, reverse.state)
        out = g.product(k+'_product', 'Amplified cDNA collection; representative duplex shown',
                        K.MOLECULAR, state=geom.template, inferred=True, source=SOURCE)
        geometry = StrandPCRGeometry(
            x.state, (PCRStrandContact('cDNA', f.id, f.state, first.anneal_nt),),
            'The printed v2 forward primer contacts the copied TSO on the retained first strand '
            'after UDG. The reverse site is on a conditional daughter. Whole-well composition '
            'and paired product occupancy remain open.',
        )
        g.react(k, 'INFERRED — ' + programme, S.PCR, ((x,R.TEMPLATE), *inputs), (out,), geometry=geometry)
        g.annotate(DetailView(out.id, 'INFERRED — reverse primer on the first PCR copy',
                              second.statement, state=second.rows()))
        g.annotate(DetailView(out.id, 'INFERRED — paired primer sites on the derived duplex',
                              geom.statement, state=geom.rows()))
        return out
    x=pcr('preamplify',g.materials['abasic_tso'],'Per-well95°C3min;21cycles98°C20s/65°C15s/72°C5min;72°C5min; AP-TSO/RNA remains until actual cleanup','GCTCGGAGATGTGTATAAGAGACAG','TCGTCGGCAGCGTCAGTTG')
    x=clean('cdna_cleanup',x,'1.8x')
    assay = g.product('picogreen_selected', 'Per-well cDNA aliquots for fluorescence measurement',
                      K.MOLECULAR, state=x.state)
    remainder = g.product('picogreen_remainder', 'Retained cDNA in the corresponding wells',
                          K.MOLECULAR, state=x.state)
    g.react('picogreen', 'Reserve analytical aliquots of the cleaned cDNA', S.SPLIT,
            ((x, R.TEMPLATE),), (assay, remainder), changes_molecule=False, source=SOURCE)
    dye = inp('picogreen_dye', 'Quant-iT PicoGreen dsDNA fluorescence reagent Q33120')
    dye_bound = g.product('picogreen_assay_mix', 'PicoGreen-containing analytical aliquots',
                          K.QC, state=assay.state)
    g.react('prepare_picogreen', 'Combine analytical cDNA aliquots with PicoGreen dye',
            S.BINDING, ((assay, R.TEMPLATE), (dye, R.STRUCTURAL)), (dye_bound,),
            changes_molecule=False, source=SOURCE)
    reader = inp('picogreen_reader', 'SpectraMax i3x fluorescence plate reader', K.CONDITION)
    concentrations = g.product('measured_cdna_concentrations', 'Fluorescence-derived cDNA concentration per well',
                               K.CONDITION)
    measured = g.product('measured_picogreen_aliquots', 'PicoGreen assay mixtures',
                         K.QC, state=dye_bound.state)
    g.react('measure_cdna', 'Measure per-well dsDNA with the SpectraMax i3x',
            S.GENERIC, ((dye_bound, R.TEMPLATE), (reader, R.CONDITION)),
            (measured, concentrations), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Assayed material remains separate from indexing.'))
    x = remainder
    dilution=inp('dilution_water','Source dilution supplies to0.2ng/ul in corresponding wells',K.CONDITION)
    diluted = g.product('dilute_product', 'Diluted per-well cDNA collection; representative duplex shown',
                        K.MOLECULAR, state=x.state)
    g.react('dilute', 'Dilute measured cDNA stocks to 0.2 ng/µL in their wells',
            S.GENERIC, ((x, R.TEMPLATE), (concentrations, R.CONDITION), (dilution, R.CONDITION)),
            (diluted,),
            changes_molecule=False, source=SOURCE)
    x = diluted
    x=select('index_template',x,'Actual1.5ul diluted cDNA selected per occupied well,0.3ng calculated template')
    x=pcr('index_pcr',x,'Per-well source direct-index4ul PCR:95°C3min;10cycles98°C20s/62°C15s/72°C5min;72°C5min','GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGTC','',True)
    # Explicit actual eight-plate collection boundary, not a physical split of one pooled molecule.
    plates=tuple(g.product('plate_'+str(i),'Distinct per-well indexed reaction products belonging to actual plate '+str(i)+'; occupied well count/index assignments unassigned',K.MOLECULAR, state=x.state, inferred=True) for i in range(1,9))
    g.react('plate_array', 'Identify the eight existing plate groups in the indexed well collection',
            S.GENERIC, ((x,R.TEMPLATE),), plates, changes_molecule=False, source=SOURCE)
    finished=[]
    for i,p in enumerate(plates,1):
        key='plate'+str(i)
        p=select(key+'_contributions',p,'Selected per-well library contributions for actual within-plate pool; amounts unassigned')
        example_well = g.product(key+'_example_well', 'Selected library contribution from one well',
                                 K.MOLECULAR, state=p.state, inferred=True)
        peer_wells = g.product(key+'_peer_wells', 'Selected contributions from the other wells on the same plate',
                               K.MOLECULAR)
        g.react(key+'_pool_inventory', 'Identify distinct same-plate inputs to pooling',
                S.GENERIC, ((p,R.TEMPLATE),), (example_well,peer_wells), changes_molecule=False)
        pooled_plate = g.product(key+'_pool_product', 'Physical within-plate library pool',
                                  K.MOLECULAR, state=example_well.state, inferred=True)
        handler = inp(key+'_liquid_handler', 'Mosquito liquid handler for within-plate pooling',
                      K.CONDITION)
        g.react(key+'_pool', 'Pool indexed well contributions using the Mosquito liquid handler',
                S.POOL, ((example_well,R.TEMPLATE),(peer_wells,R.TEMPLATE),(handler,R.CONDITION)),
                (pooled_plate,), changes_molecule=False, source=SOURCE)
        p = pooled_plate
        p=clean(key+'_pool_cleanup',p,'0.8x')
        guides = inp(key+'_guides','DASH guide RNA pool targeting 45S pre-rRNA and other abundant transcripts', K.OLIGO)
        tracr = inp(key+'_tracr','Source tracrRNA contribution to the DASH complexes', K.OLIGO)
        cas = inp(key+'_cas9','Source Cas9 allocation', K.CATALYST)
        active = g.product(key+'_dash_complexes', 'Assembled DASH guide–tracrRNA–Cas9 complexes',
                           K.CATALYST)
        assembly = key + '_assemble_dash'
        g.react(assembly, 'Assemble the guide RNAs and tracrRNA with Cas9 before adding the library',
                S.BINDING, ((guides, R.TEMPLATE), (tracr, R.STRUCTURAL), (cas, R.CATALYST)),
                (active,), source=SOURCE)
        g.declare_reviewed_scope((tracr.id, assembly), SOURCE)
        cb = inp(key+'_cas9_buffer','Source 1× Cas9 buffer in the plate-pool reaction', K.CONDITION)
        survivor = Construct(list(p.state), name='INFERRED — uncleaved dual-indexed library')
        unknown = tuple(part.name + "'" for part in survivor if part.is_role_token())
        after_dash = Scene.duplex(list(survivor), label='INFERRED — uncleaved indexed library class',
                                  unpaired=unknown)
        after_dash.strand('cleaved', [Segment('DASH cut product classes',
                                              '[possible separate cleavage fragments]', placeholder=True)],
                          label='Separate cleaved library material')
        p=op(key+'_dash','INFERRED — DASH leaves cleaved and uncleaved library classes in the same tube',
             p,((active,R.CATALYST),(cb,R.CONDITION)),S.DIGESTION,state=after_dash)
        pk=inp(key+'_proteinase_supply','Actual source proteinase K allocation',K.CATALYST)
        p=op(key+'_proteinase','Inactivate Cas9 with proteinase K before physical cleanup',
             p,((pk,R.CATALYST),),S.DEPROTEINIZATION,state=p.state)
        p=clean(key+'_dash_cleanup',p,'1.2x')
        gel=inp(key+'_pippin','Actual source 2% Pippin gel selection of 210–600 bp',K.SELECTION)
        kept=g.product(key+'_size_kept','Size-selected DNA from actual plate pool',
                       K.MOLECULAR,state=survivor,inferred=True)
        reject=g.product(key+'_size_removed','Physical size-selection rejects',K.WASTE)
        g.react(key+'_size_select','Pippin 210–600 bp physical selection',S.SELECTION,
                ((p,R.TEMPLATE),(gel,R.SELECTION)),(kept,reject),changes_molecule=False)
        g.discard(reject,'Actual size-selection fraction.')
        p=kept
        fragment_qc = g.product(key+'_fragment_qc', 'Fragment Analyzer capillary electrophoresis aliquot', K.QC)
        quantification = g.product(key+'_qpcr', 'KAPA qPCR quantification aliquot', K.QC)
        remaining = g.product(key+'_qc_remainder', 'Plate pool remaining for normalization', p.kind, state=p.state)
        g.react(key+'_library_qc', 'Allocate aliquots for library QC and quantification',
                S.SPLIT, ((p, R.TEMPLATE),), (fragment_qc, quantification, remaining),
                changes_molecule=False)
        analyzer = inp(key+'_fragment_analyzer', 'AATI Fragment Analyzer capillary electrophoresis',
                       K.CONDITION)
        trace = g.product(key+'_fragment_trace', 'Analytical fragment-size profile', K.QC)
        g.react(key+'_measure_fragments', 'Assess the library fragment distribution',
                S.GENERIC, ((fragment_qc, R.TEMPLATE), (analyzer, R.CONDITION)),
                (trace,), changes_molecule=False, source=SOURCE)
        g.mark_terminal(Terminal(trace.id, Disposition.QC, 'Assay aliquot remains separate.'))
        kit = g.input(key+'_kapa', 'KAPA KK4923 Universal qPCR master mix and Illumina primer premix',
                  K.CONDITION, source='Roche KR0405 v8.17, pp. 1–2; DNA standards supplied separately')
        concentration = g.product(key+'_measured_concentration',
                                  'Plate-specific concentration estimated by analytical qPCR',
                                  K.CONDITION)
        assay_waste = g.product(key+'_qpcr_waste', 'Consumed analytical qPCR aliquot and reagents',
                                K.WASTE)
        g.react(key+'_measure_concentration', 'Quantify the analytical aliquot on the CFX96',
                S.GENERIC, ((quantification, R.TEMPLATE), (kit, R.CONDITION)),
                (concentration, assay_waste), changes_molecule=False, source=SOURCE)
        g.discard(assay_waste, 'Analytical material is separate from the normalized plate pool.')
        p = remaining
        norm=inp(key+'_normalization','Source normalization dilution supplies to2nM',K.CONDITION)
        normalized = g.product(key+'_normalize_product', 'Normalized DNA pool from the same plate',
                               K.MOLECULAR, state=p.state)
        g.react(key+'_normalize', 'Dilute the measured plate pool to 2 nM',
                S.GENERIC, ((p, R.TEMPLATE), (concentration, R.CONDITION), (norm, R.CONDITION)),
                (normalized,), changes_molecule=False, source=SOURCE)
        contribution = select(key+'_pool_aliquot', normalized,
                              'Equal-volume contribution from plate '+str(i)+'; volume unassigned')
        finished.append(contribution)
    example_pool = g.materials['plate1_pool_cleanup_kept']
    g.annotate(DetailView(
        example_pool.id, 'INFERRED — one pre-DASH IndexAmp-derived interval',
        'The per-well example identifies one molecular interval in this pool. '
        'Completed index sequences and other well occupancies remain unassigned. '
        'Retention of the interval through DASH depends on whether the insert is targeted.',
        state=example_pool.state,
    ))
    pool = g.product('eight_plate_pool', 'Physical pool of equal volumes from eight plate pools',
                     K.LIBRARY, state=finished[0].state, inferred=True)
    g.react('eight_plate_pooling', 'Mix the eight normalized plate-pool aliquots', S.POOL,
            tuple((p, R.TEMPLATE) for p in finished), (pool,), changes_molecule=False, source=SOURCE)
    phix = inp('phix', 'Independent PhiX control library', K.LIBRARY)
    phix = select('phix_aliquot', phix, 'PhiX contribution spiked in at the reported nominal 10%')
    with_control = g.product('phix_mix_product', 'Study DNA libraries and independent PhiX control',
                             K.LIBRARY, state=pool.state, inferred=True)
    g.react('phix_mix', 'Spike PhiX control into the sequencing pool', S.POOL,
            ((pool, R.TEMPLATE), (phix, R.TEMPLATE)), (with_control,),
            changes_molecule=False, source=SOURCE)
    sequencer = inp('nextseq_500', 'Illumina NextSeq 500, published v2 acquisition', K.CONDITION)
    pool = g.product('loading_selected', 'Pooled v2 libraries submitted with PhiX',
                     K.LIBRARY, state=with_control.state)
    g.react('loading', 'Submit the v2 pool to the NextSeq 500', S.GENERIC,
            ((with_control, R.TEMPLATE), (sequencer, R.CONDITION)), (pool,),
            changes_molecule=False, source=SOURCE)
    g.sequence(pool, SequencingPlan(
        library=pool.state,
        primers=(
            sp.custom('Read 1', 'Main Methods custom Read 1', MAIN_V2_READ1, SOURCE,
                      'Published Methods line 133. Table S2 prints a different order; see the discrepancy.'),
            sp.NEXTERA['I1'],
            sp.custom('Index 2 (i5)', 'Published custom Index 2', V2_INDEX2, SOURCE,
                      'Published Methods line 133 and Table S2 p. 37.'),
            sp.NEXTERA['R2'],
        ),
        acquired_roles=('Read 1', 'Index 1 (i7)', 'Index 2 (i5)', 'Read 2'),
        read_lengths={'Read 1': 30, 'Index 1 (i7)': 12, 'Index 2 (i5)': 12, 'Read 2': 112},
        deposited_reads=(DepositedReadLayout(
            'SRR14068615', (('Read 1', 30), ('Read 2', 112)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR14068615',
        ),),
        read_uses={'Read 1': 'extract', 'Read 2': 'include',
                   'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'},
        limitation='INFERRED outer arms: SI Fig. S2a places Illumina adapter 1 and i5 beyond the '
                   'custom Read 1 handle and Illumina adapter 2 and i7 beyond the IndexAmp end; the '
                   'P5/P7 and Nextera Index 1/Read 2 sequences come from Illumina documentation and the '
                   'study i5/i7 orders are not printed. The Main Methods Read 1 candidate is drawn because '
                   'it pairs across the custom handle; the Table S2 order does not. Sampled Read 1 records of '
                   'GSM5211026/SRR14068615 show the fixed linker from cycle 17, matching the 16-base UMI read '
                   'first. The authors attach the first 16 Read 1 bases to Read 2 before mapping. The archived '
                   'mate files do not contain the index payloads.'))
    g.declare_reviewed_scope(('preamplify_supplies','preamplify_components','preamplify','cdna_cleanup_beads','cdna_cleanup','picogreen','picogreen_dye','prepare_picogreen','picogreen_reader','measure_cdna','dilution_water','dilute','index_template','index_pcr_supplies','index_pcr_components','index_pcr','plate_array','eight_plate_pooling','phix','phix_aliquot','phix_aliquot_selected','phix_mix','nextseq_500','loading','loading_selected'),SOURCE)
    # Fixed source-declared eight plate groups, independently reviewed preparation inventory.
    for i in range(1,9):
        k='plate'+str(i)
        g.declare_reviewed_scope(tuple(k+s for s in ('_contributions','_pool_inventory','_liquid_handler','_pool','_pool_cleanup_beads','_pool_cleanup','_guides','_cas9','_cas9_buffer','_dash','_proteinase_supply','_proteinase','_dash_cleanup_beads','_dash_cleanup','_pippin','_size_select','_library_qc','_fragment_analyzer','_measure_fragments','_kapa','_measure_concentration','_normalization','_normalize','_pool_aliquot')),SOURCE)
    g.annotate(SourceDiscrepancy('loading_selected', 'Published v2 custom Read 1 orders differ',
        (SourceClaim('Published main Methods line 133, PDF p. 7', MAIN_V2_READ1),
         SourceClaim('Published SI Table S2, original p. 37', TABLE_V2_READ1)),
        'The readout uses the Methods order. It pairs across the full custom Read 1 handle of the '
        'v2 oligo(dT) primer and places the UMI in cycles 1–16. The Table S2 v2 row repeats the v1 '
        'primer, which has at most a four-base exact 3′ contact on the v2 library.',
        'Both original PDF locations were inspected. Sampled Read 1 records of SRR14068615 carry the '
        'fixed oligo(dT) linker from cycle 17, as the Methods primer predicts.',
        'The order of the loaded Read 1 stock is not separately documented.'))
    g.cover_source_item(SourceCoverage('unreviewed_remaining_preparation', 'modelled', 'loading_selected'))
    g.annotate(SourceDiscrepancy('plate1_dash', 'Main Methods and SI DASH protocol differ',
        (SourceClaim('Published main Methods, Library Pooling, Ribosomal Sequence Digestion, and Sequencing',
                     'Proteinase K for 15 min at 50 °C, then 1.2× AMPure cleanup'),
         SourceClaim('Published SI Supplementary Protocol, steps 4 and 10–11',
                     'Proteinase K for 10 min at 56 °C, then 0.8× or 1× SPRIselect; guide duplex table '
                     'lists 88 + 88 + 704 µL with a printed total of 1140 µL (the entries sum to 880 µL)')),
        'The selected v2 route uses the main Methods conditions. The SI bulk guide-duplex stock '
        'volumes are not adopted.',
        'Both original PDF passages were inspected. The difference affects Cas9 release and cleanup '
        'conditions, not the retained library sequence.',
        'Which DASH settings and guide stock were used for each v2 plate is not separately recorded.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    return g

def render_page():
    from protocol_graph import AnnotationSlot
    from page import head, info
    from chemdraw import MolecularState, Workflow, duplex_rows, workflow_from_protocol_graph, workflow_panel
    from protocol_views import assemble_page, OligoSection, OligoEntry, SequencingReadout, render_annotations
    graph = protocol_graph()
    v1 = graph_for_version(1)
    states = graph.materials
    route = Workflow(MolecularState(
        'Selected first-strand preparation after UDG',
        tuple(states['abasic_tso'].state.rows())), track_graph=False)

    def duplex(state, name):
        return duplex_rows(state, name, unpaired=tuple(part.name + "'" for part in state
                                                      if part.is_role_token()))
    route.react('Copy the cDNA with its retained UMI and transcript interval',
                duplex(states['preamplify_product'].state, ''),
                name='INFERRED — preamplified cDNA')
    route.react('IndexAmp installs the S7 end; the i7 and i5 primers add the indexes and flow-cell arms',
                duplex(states['index_pcr_product'].state, ''),
                name='INFERRED — one dual-indexed well library')
    route.react('Retain uncleaved library molecules through DASH and 210–600 bp selection',
                duplex(states['plate1_size_kept'].state, ''),
                name='INFERRED — retained indexed library')
    return assemble_page(graph,(head('Smart-seq-total v2'),
      '<div class="wrap" data-protocol-complete="true"><h1>Smart-seq-total v2</h1>',
      info('Smart-seq-total v2 adds poly(A) tails and 5′ caps to total cellular RNA, primes reverse '
           'transcription with a UMI-bearing oligo(dT) and removes the uracil-containing template-switch '
           'oligo before cDNA amplification. Each well is indexed directly, plate pools are depleted of '
           'abundant sequences with DASH and sequenced on a NextSeq 500. '
           '<a href="#sequencing-readout">Jump to the sequencing readout</a>.'),
      info('INFERRED regions: the P5/P7 arms, the 12-base i5/i7 windows and the Nextera Index 1 and Read 2 '
           'primers follow the SI Fig. S2a library scheme and Illumina documentation; the study index primer '
           'orders are not printed. The diagram follows one representative capped and tailed linear RNA.'),
      AnnotationSlot.INTRO,
      '<p class="research-notes"><a href="01_smart_total.html">Research notes</a></p>',
      '<h2>v2 RNA-to-library workflow</h2>',
      workflow_panel(route),
      '<details><summary>Full v2 preparation and physical pooling</summary>',
      workflow_panel(workflow_from_protocol_graph(graph, 'loading_selected')), '</details>',
      '<details><summary>Per-well cDNA fluorescence measurement</summary>',
      workflow_panel(workflow_from_protocol_graph(graph, 'measured_picogreen_aliquots')),
      '</details>',
      AnnotationSlot.AFTER_WORKFLOW,
      SequencingReadout('loading_selected',
                        caption='INFERRED — size-selected dual-indexed v2 library and sequencing primers'),
      '<details><summary>v2 oligos: anchored RT primer and modified template-switch oligo</summary>',
      OligoSection('Source v2 anchored RT primer', (OligoEntry('5′ biotinylated v2 oligo(dT)',tuple(oligo_dt(2))),),note_html='The ordered primer has a5′biotin. NNNHNNNHNNHNNHNN is the source constrained16-base UMI, followed by source linker andT22VN. Modification is not an extra nucleotide.'),
      '<h3>Modified template-switch oligo</h3><p>Source v2 TSO:5′biotin-AdUGGCdUCGGAGAdUGdUGdUAdUAAGAGACAGdUCdUrGrG+G-3′. Internal dU is DNA uracil. Terminal rG/rG/+G retains RNA/RNA/LNA sugar identities. Base excision preserves backbone positions.</p>',
      '</details>',
      '<details><summary>Smart-seq-total v1 reference workflow</summary>',
      info('The v1 reference shows indexing-primer contact tracts supported by the preamplified cDNA. '
           'The exact i5 and i7 primer orders and acquired sequence geometry remain open.'),
      workflow_panel(workflow_from_protocol_graph(v1, 'v1_clean_plate_pool')),
      render_annotations(v1, AnnotationSlot.AFTER_WORKFLOW),
      '</details>',
      '</div>'), collapse_detail_views=True)

if __name__=='__main__':selftest()
