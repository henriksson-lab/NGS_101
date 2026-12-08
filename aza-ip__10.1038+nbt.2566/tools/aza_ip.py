"""Aza-IP selected covalent trap and inferred ring-open copying explanation."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import AnnotationSlot,DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from chemdraw import (Construct, MolecularState, Scene, Segment, complement_segments, panel,
                      protocol_graph_panels, revcomp, workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from illumina import P7, P7_RC, TRUSEQ_SMALL_RNA_RA5
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
from page import head,info
from protocol_views import render_annotations, sequencing_limitation
from seqprimers import ReadContent, read_spec_table
PUBLISHED = ('https://go.gale.com/ps/i.do?id=GALE%7CA331007014&it=r&p=AONE')
SOURCE = ('Khoddami and Cairns 2013, DOI 10.1038/nbt.2566, published Online Methods, '
          'hDNMT2 and hNSUN2 Aza-IP recovery and library preparation; ' + PUBLISHED)

VENDOR_CARD = ('https://www.encodeproject.org/documents/570c06c7-644e-4046-bf9e-bf92b76aff9a/'
               '%40%40download/attachment/Directional-RNA-Seq-Experienced-User-Card.pdf')
VENDOR_GUIDE = ('https://www.bu.edu/iscf/files/2010/08/'
                'Directional_mRNA-Seq_SamplePrep_Guide_15018460_A.pdf#page=19')


@dataclass(frozen=True)
class Site:
    origin: str='RNA_5azaC'
    stage: str='enzyme_bound'
    inferred: bool=False
    first_dna: str|None=None
    def __post_init__(self):
        if self.origin!='RNA_5azaC' or self.stage not in {'enzyme_bound','processed_unassigned','ring_open_hypothesis'}:raise ValueError('RNA5azaC-selected lineage only; not DNA5aza-dC or genericm5C')
        if self.stage=='ring_open_hypothesis' and not self.inferred:raise ValueError('proposed RNA ring opening must retain inference qualification')
        if self.first_dna is not None and (self.stage!='ring_open_hypothesis' or self.first_dna!='C'):raise ValueError('only selected hypothesized C-pairing explanation represented; other outcomes unassigned')
    def processed(self):return replace(self,stage='processed_unassigned')
    def proposed_ring_open(self):return replace(self,stage='ring_open_hypothesis',inferred=True)
    def copy_selected(self):
        if self.stage!='ring_open_hypothesis':raise ValueError('cannot assert selected copying identity of unknown/closed processed substrate')
        return replace(self,first_dna='C')
    @property
    def reported(self):
        if self.first_dna is None:raise ValueError('DNA/reference report requires copying first')
        return 'G'

OLIGO_REFERENCE = 'Illumina Adapter Sequences #1000000002694 v01, p. 36, v1.5 Small RNA 3′ Adapter.'


def protocol_graph():
    g=ProtocolGraph('Aza-IP — RNA recovery and directional library preparation',authority=SOURCE,representation='published_instance')
    prior=g.input('bound_rnp','Source washed antiV5-IP beads with covalent RNA5azaC–RMT complexes; input/bound/free proportions unassigned',K.MOLECULAR,primary=True,chemical_state=Site())
    fragmentation=g.input('fragmentation_reagent','Ambion fragmentation reagent94°C5min then ice1min',K.CONDITION)
    mixture=g.product('fragmented','Fragmented/processed RNA, beads/RMT and released molecular material; site bond state and release fractions unassigned',K.MOLECULAR,chemical_state=Site().processed())
    g.react('fragment','Source bead-associated RNA fragmentation; no universal complete adduct release inferred',S.FRAGMENTATION,((prior,R.TEMPLATE),(fragmentation,R.CONDITION)),(mixture,))
    stop=g.input('stop_solution','Source diluted Ambion fragmentation stop solution',K.CONDITION)
    stopped=g.product('stopped','Stopped fragmentation mixture; all material retained before separation',K.MOLECULAR,chemical_state=Site().processed())
    g.react('stop','Source stop addition after cooling',S.QUENCHING,((mixture,R.TEMPLATE),(stop,R.CONDITION)),(stopped,))
    collect=g.input('supernatant_collection','Source transfer of soluble fractions from IP samples within each replicate',K.SELECTION)
    supernatant=g.product('supernatant','Collected RNA-containing soluble population; exact site/adduct chemistry unassigned',K.MOLECULAR,chemical_state=Site().processed())
    remaining=g.product('remaining_beads','Untransferred bead/RMT-associated material; exact remaining RNA fraction and final fate unassigned',K.MOLECULAR)
    g.react('collect','Collect one representative IP-tube supernatant',S.SELECTION,((stopped,R.TEMPLATE),(collect,R.SELECTION)),(supernatant,remaining))
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Final fate of remaining bead-associated material is not assigned by this scoped model.'))
    pool_source = SOURCE + '; immunoprecipitation and ethanol precipitation, associated manuscript pp. 8–9'
    peers = g.input('same_ip_supernatants', 'Other recovered supernatants from the same IP replicate',
                    K.MOLECULAR, source=pool_source)
    pooled = g.product('replicate_supernatant_pool', 'Pooled soluble RNA from the selected IP replicate',
                       K.MOLECULAR, chemical_state=Site().processed())
    g.react('pool_ip_supernatants', 'Pool soluble material within this IP replicate',
            S.POOL, ((supernatant,R.TEMPLATE),(peers,R.TEMPLATE)), (pooled,), source=pool_source)
    g.declare_reviewed_scope((peers.id,'pool_ip_supernatants'),pool_source)
    precipitation_carrier = g.input(
        'precipitation_carrier', 'GlycoBlue and sodium acetate for the pooled supernatant',
        K.CONDITION)
    aliquots = [
        g.product(f'precipitation_aliquot_{i}', f'Precipitation aliquot {i} from one IP sample',
                  K.MOLECULAR, chemical_state=Site().processed())
        for i in range(1, 4)
    ]
    g.react('split_for_precipitation', 'Add carrier and divide the pooled supernatant into three tubes',
            S.SPLIT, ((pooled, R.TEMPLATE), (precipitation_carrier, R.CONDITION)),
            aliquots, changes_molecule=False)
    precipitation = g.input('precipitation_reagents', 'Absolute ethanol for precipitation',
                            K.SELECTION, source=pool_source)
    wash_ethanol = g.input('pellet_wash_ethanol', 'Cold 70% ethanol for each pellet wash',
                           K.SELECTION, source=pool_source)
    air_dry = g.input('pellet_air_dry', 'Air drying after removal of wash ethanol',
                      K.CONDITION, source=pool_source)
    water = g.input('pellet_water', 'RNase-free water shared across all three recovered fractions',
                    K.CONDITION, source=pool_source)
    eluates = []
    reviewed = [wash_ethanol.id, air_dry.id, water.id]
    for i, aliquot in enumerate(aliquots, start=1):
        pellet = g.product(f'pellet_{i}', f'Precipitated RNA pellet {i}',
                           K.MOLECULAR, chemical_state=Site().processed())
        waste = g.product(f'ethanol_waste_{i}', f'Precipitation supernatant {i}', K.WASTE)
        g.react(f'precipitate_{i}', f'Precipitate recovered RNA from aliquot {i}',
                S.CLEANUP, ((aliquot, R.TEMPLATE), (precipitation, R.SELECTION)), (pellet, waste),
                changes_molecule=False)
        g.discard(waste, 'Outside the recovered RNA pellet.')
        washed = g.product(f'washed_pellet_{i}', f'Washed RNA pellet {i}',
                           K.MOLECULAR, chemical_state=pellet.chemical_state)
        wash = g.product(f'pellet_wash_waste_{i}', f'Removed ethanol wash {i}', K.WASTE)
        wash_step = f'wash_pellet_{i}'
        g.react(wash_step, f'Wash pellet {i} separately',
                S.CLEANUP, ((pellet, R.TEMPLATE), (wash_ethanol, R.SELECTION)), (washed, wash),
                changes_molecule=False, source=pool_source)
        g.discard(wash, 'Outside the retained RNA pellet.')
        dried = g.product(f'dried_pellet_{i}', f'Air-dried RNA pellet {i}',
                          K.MOLECULAR, chemical_state=washed.chemical_state)
        dry_step = f'dry_pellet_{i}'
        g.react(dry_step, f'Air dry the retained pellet {i}', S.GENERIC,
                ((washed, R.TEMPLATE), (air_dry, R.CONDITION)), (dried,),
                changes_molecule=False, source=pool_source)
        eluate = g.product(f'redissolved_rna_{i}', f'Redissolved recovered RNA fraction {i}',
                           K.MOLECULAR, chemical_state=dried.chemical_state)
        dissolve = f'dissolve_pellet_{i}'
        g.react(dissolve, f'Redissolve pellet {i} before pooling', S.GENERIC,
                ((dried, R.TEMPLATE), (water, R.CONDITION)), (eluate,),
                changes_molecule=False, source=pool_source)
        eluates.append(eluate)
        reviewed.extend((wash_step, dry_step, dissolve))
    g.declare_reviewed_scope(reviewed, pool_source)
    pellet = g.product('pellet', 'Pooled redissolved RNA from the three tubes of one IP sample',
                       K.MOLECULAR, chemical_state=Site().processed())
    g.react('pool_redissolved_rna', 'Recombine the three recovered RNA fractions from one IP sample',
            S.POOL, tuple((fraction, R.TEMPLATE) for fraction in eluates), (pellet,),
            changes_molecule=False)
    trizol=g.input('trizol','Source Trizol RNA extraction procedure',K.SELECTION)
    rna=g.product('recovered_rna','Physically extracted RNA-containing material; residual adduct chemistry/purity unassigned',K.MOLECULAR,chemical_state=Site().processed())
    extract_waste=g.product('extraction_waste','Physical source extraction rejects',K.WASTE)
    g.react('extract','Source RNA extraction after fragmentation/precipitation',S.EXTRACTION,((pellet,R.TEMPLATE),(trizol,R.SELECTION)),(rna,extract_waste));g.discard(extract_waste,'Physical source extraction rejects; no perfect depletion asserted')
    guide = 'Illumina Directional mRNA-Seq guide 15018460 Rev. A, pp. 19–21'
    insert = Segment('fragmented RNA', 'X' * 12, placeholder=True, inferred=True)
    # The vendor's v1.5 adapter body matches P7_RC. Its role here is RNA ligation.
    tag3 = Segment('v1.5 small RNA 3′ adapter DNA', P7_RC, inferred=True)
    five_oligo_reference = 'Illumina Adapter Sequences #1000000002694 v22, Small RNA v1/v1.5 5′ RNA Adapter'
    tag5 = Segment('Reference SRA 5′ RNA adapter', TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'),
                   inferred=True)
    substrate = rna
    parts = [insert]
    for end, key, tag, catalyst in (
        ('3′', 'three', tag3, 'truncated T4 RNA ligase 2'),
        ('5′', 'five', tag5, 'T4 RNA ligase'),
    ):
        adapter_view = Scene()
        adapter_view.strand('adapter', [tag], mod5='rApp' if key == 'three' else '',
                            mod3='ddC' if key == 'three' else '')
        if key == 'three':
            adapter_view.ligation_end('adapter', tag.name, kind='single-strand', polarity='5-prime')
            target = Scene()
            target.strand('eligible RNA', [insert], mod3='OH')
            target.ligation_end('eligible RNA', insert.name, kind='single-strand', polarity='3-prime',
                                owner='substrate')
            geometry = AdapterLigationGeometry.known(
                'single-strand', target, adapter_view,
                statement='The period guide names this v1.5 adapter. The vendor oligo table supplies '
                          'its rApp activation and distal ddC. The study guide revision and '
                          'occupancy remain open.')
        else:
            adapter_view.ligation_end('adapter', tag.name, kind='single-strand', polarity='3-prime')
            target = Scene()
            target.strand('eligible RNA', [insert, tag3], mod5='P', mod3='ddC')
            target.ligation_end('eligible RNA', insert.name, kind='single-strand', polarity='5-prime',
                                owner='substrate')
            geometry = AdapterLigationGeometry.known(
                'single-strand', target, adapter_view,
                statement='The guide names SRA 5′ adapter. Compatible RNA carries a 5′ phosphate; '
                          'the vendor reference order and eligible ends do not identify the study stock.')
        order_source = OLIGO_REFERENCE if key == 'three' else five_oligo_reference
        adapter = g.input(f'{key}_adapter', f'Reference {end} adapter', K.ADAPTER,
                          state=adapter_view, inferred=True, source=guide + '; ' + order_source)
        ligation_inputs = ()
        if key == 'five':
            heat = g.input('five_adapter_heat', 'Reference adapter heat treatment and cooling',
                           K.CONDITION, inferred=True, source=guide)
            heated = g.product('five_heated_adapter', 'Reference separately heat-treated SRA adapter',
                               K.ADAPTER, state=adapter_view, inferred=True)
            g.react('heat_five_adapter', 'INFERRED — Heat and cool the 5′ adapter separately',
                    S.THERMAL_TREATMENT, ((adapter, R.TEMPLATE), (heat, R.CONDITION)),
                    (heated,), changes_molecule=False, source=guide)
            adapter = heated
            atp = g.input('five_ligation_atp', 'Reference ATP added for 5′ adapter ligation',
                          K.MOLECULAR, inferred=True, source=guide)
            ligation_inputs = ((atp, R.STRUCTURAL),)
        ligase = g.input(f'{key}_ligase', catalyst, K.CATALYST, inferred=True, source=guide)
        parts = [*parts, tag] if key == 'three' else [tag, *parts]
        output_view = Scene()
        output_view.strand('RNA', parts, label='INFERRED — selected ligated RNA in the guide reference',
                           mod3='ddC')
        for left, right in zip(parts, parts[1:]):
            output_view.junction('RNA', left.name, right.name)
        adapted = g.product(f'{key}_adapted_rna', f'Reference {end}-ligated RNA and companions',
                            K.MOLECULAR, state=output_view, inferred=True)
        g.react(f'{key}_ligation', f'INFERRED — attach the {end} directional adapter',
                S.LIGATION, ((substrate, R.TEMPLATE), (adapter, R.STRUCTURAL),
                             (ligase, R.CATALYST), *ligation_inputs), (adapted,),
                geometry=geometry, source=guide + '; ' + order_source)
        substrate = adapted

    rt_source = 'Illumina Directional mRNA-Seq guide 15018460 Rev. A, pp. 21–23'
    rt_aliquot = g.product('rt_aliquot', 'Selected reference aliquot of the adapter-ligation mixture',
                           K.MOLECULAR, state=adapted.state, inferred=True)
    rt_remainder = g.product('rt_remainder', 'Ligation stock outside the chosen RT reaction',
                              K.MOLECULAR, inferred=True)
    g.react('allocate_rt', 'INFERRED — Allocate an aliquot of adapter-ligated RNA for RT',
            S.SPLIT, ((adapted, R.TEMPLATE),), (rt_aliquot, rt_remainder),
            changes_molecule=False, source=rt_source)
    g.mark_terminal(Terminal(rt_remainder.id, Disposition.UNRESOLVED,
                             'The guide stores the remainder. The study does not assign a fate.'))
    primer_reference = (
        'Llorens et al. 2013, PMC3680220, Illumina miRNA sequencing; '
        'compatibility reference for the named SRA RT primer, not the Aza-IP stock.'
    )
    primer_segment = Segment('Reference SRA RT primer', P7[:20], inferred=True)
    paired_adapter = revcomp(primer_segment.top)
    if not tag3.top.endswith(paired_adapter):
        raise ValueError('The reference SRA RT primer must pair at the v1.5 adapter suffix')
    adapter_start = Segment('3′ adapter bases upstream of reference contact',
                            tag3.top[:-len(paired_adapter)], inferred=True)
    adapter_contact = Segment('v1.5 3′ adapter contact', paired_adapter, inferred=True)
    annealed_view = Scene()
    annealed_view.strand('RNA template', (tag5, insert, adapter_start, adapter_contact), mod3='ddC')
    annealed_view.anneal('reference primer', (primer_segment,), to='RNA template',
                         pair=(primer_segment.name, adapter_contact.name),
                         label='INFERRED — compatible 20-base SRA contact')
    primer_view = Scene()
    primer_view.strand('reference primer', (primer_segment,))
    rt_primer = g.input('rt_primer', 'Reference SRA RT primer; study order unassigned',
                        K.OLIGO, state=primer_view, inferred=True, source=primer_reference)
    annealed = g.product('rt_annealed', 'Reference primer-annealed RNA and reaction companions',
                         K.MOLECULAR, state=annealed_view, inferred=True)
    carried_primer = g.product('annealed_rt_primer', 'SRA RT primer carried from annealing',
                               K.OLIGO, state=primer_view, inferred=True, source=primer_reference)
    pretreatment = g.input('rt_anneal_conditions', 'Reference heating and cooling before RT',
                           K.CONDITION, inferred=True, source=rt_source)
    g.react('anneal_rt_primer', 'INFERRED — Anneal the SRA RT primer before adding enzyme',
            S.HYBRIDIZATION, ((rt_aliquot, R.TEMPLATE), (rt_primer, R.STRUCTURAL),
                              (pretreatment, R.CONDITION)), (annealed, carried_primer), source=rt_source)
    rt = g.input('rt_enzyme', 'Reference SuperScript II reverse transcriptase',
                 K.CATALYST, inferred=True, source=rt_source)
    cdna_state = Scene()
    cdna_state.strand('rna', (tag5, insert, adapter_start, adapter_contact),
                      label='INFERRED — RNA template in the first-strand preparation', mod3='ddC')
    adapter_copy, copied = complement_segments((insert, adapter_start))
    cdna_state.anneal('cdna', (primer_segment, adapter_copy, copied), to='rna',
                      pair=(primer_segment.name, adapter_contact.name),
                      label='INFERRED — primer carried into the cDNA and copied insert')
    cdna_state.note('cdna', 'Partial reference view. Study primer order, full adapter copying '
                    'and cDNA termini remain open.')
    cdna = g.product('first_strand_cdna', 'RNA and first-strand cDNA preparation',
                     K.MOLECULAR, state=cdna_state, inferred=True)
    g.react('first_strand', 'INFERRED contact — reverse transcribe adapter-ligated RNA',
            S.REVERSE_TRANSCRIPTION,
            ((annealed, R.TEMPLATE), (carried_primer, R.STRUCTURAL), (rt, R.CATALYST)),
            (cdna,), source=rt_source)

    pcr_stock_source = ('Illumina Directional mRNA-Seq 15018460 Rev. A, p. 23, and Small RNA v1.5 '
                        'guide 15002615 Rev. E kit contents, p. 9; reference stock only')
    pcr_stock = g.input('directional_pcr_stock', 'Premixed GX1, GX2, Phusion, buffer and dNTPs',
                        K.MOLECULAR, inferred=True, source=pcr_stock_source)
    forward = g.product('pcr_forward', 'Reference GX1 (Illumina 1000591) in the same mix', K.OLIGO, inferred=True)
    reverse = g.product('pcr_reverse', 'Reference GX2 (Illumina 1000592) in the same mix', K.OLIGO, inferred=True)
    pcr_mix = g.product('pcr_mix', 'Reference Phusion polymerase in the same mix', K.CATALYST, inferred=True)
    pcr_nts = g.product('directional_pcr_nts', 'Reference nucleotide contribution in the same mix',
                       K.MOLECULAR, inferred=True)
    pcr_buffer = g.product('directional_pcr_buffer', 'Reference buffer and water in the same mix',
                          K.CONDITION, inferred=True)
    g.react('directional_pcr_inventory', 'INFERRED — identify the components of one prepared PCR mixture',
            S.GENERIC, ((pcr_stock, R.TEMPLATE),), (forward, reverse, pcr_mix, pcr_nts, pcr_buffer),
            changes_molecule=False, source=pcr_stock_source)
    g.declare_reviewed_scope(('directional_pcr_stock', 'directional_pcr_inventory'), pcr_stock_source)
    amplification_source = SOURCE + ' Library preparation and high-throughput sequencing, line 100.'
    retained_window = cdna.state.strands['cdna'].segs
    amplified_duplex = Scene.duplex(
        list(retained_window), label='INFERRED — library copy of the retained first-strand interval')
    amplified_duplex.note(
        'top', 'The copied interval retains the reference primer-derived sequence. '
               'The native directional kit and complete primer-bounded ends remain unassigned.',
    )
    amplified_view = MolecularState(
        'Amplicon duplex and possible original RNA and cDNA',
        tuple(amplified_duplex.rows()) + tuple(cdna.state.rows()),
    )
    amplified = g.product('amplified_cdna', 'Amplified directional library and possible original templates',
                          K.MOLECULAR, state=amplified_view)
    g.react('library_pcr', 'Amplify the cDNA library', S.PCR,
            ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (pcr_mix, R.CATALYST), (pcr_nts, R.STRUCTURAL), (pcr_buffer, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(cdna.state,
                reason='Native cDNA ends and actual forward and reverse primer contacts remain unresolved.'),
            source=amplification_source)
    # Llorens et al. print these GX orders for their legacy miRNA-seq preparation.
    # This contact pair is a compatibility example for that preparation only.
    gx2 = Construct([Segment('Reference GX2', 'AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA',
                             inferred=True)])
    gx1 = Construct([Segment('Reference GX1', primer_segment.top, inferred=True)])
    copied_tag = Segment('Copied reference SRA 5′ adapter', revcomp(tag5.top.replace('U', 'T')),
                         inferred=True)
    complete_copy = Construct([primer_segment, adapter_copy, copied, copied_tag])
    first_copy = PrimerExtension(complete_copy, gx2, 21,
                                 'GX2 pairs when the 5′ adapter has been copied in the reference cDNA.')
    second_copy = PrimerExtension(first_copy.product(), gx1, len(gx1),
                                  'GX1 pairs to the copied SRA RT primer on the reciprocal strand.')
    for primer_label, extension in (('GX2', first_copy), ('GX1', second_copy)):
        g.annotate(DetailView('library_pcr', 'INFERRED — legacy ' + primer_label + ' contact',
                              extension.statement + ' Llorens et al. 2013, PMC3680220, '
                              'Illumina miRNA sequencing. The native Aza-IP stock remains unassigned.',
                              state=extension.rows()))
    daughter = Scene.duplex(list(second_copy.product()),
                            label='INFERRED — legacy GX1/GX2 reference duplex')
    g.annotate(DetailView('library_pcr', 'INFERRED — reference daughter duplex after both GX copies',
                          'The representative daughter derives from the two legacy primer contacts. '
                          'The study products and occupied sites remain unresolved.', state=daughter))
    read_order = Construct([Segment(
        'Legacy Small RNA sequencing primer', 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC',
        inferred=True,
    )])
    read_contact = PrimerExtension(
        second_copy.product(), read_order, len(read_order),
        'The vendor Read 1 primer covers the GX2-derived junction and the entire 5′ '
        'adapter-derived interval. Its extension would enter the RNA-derived insert.',
    )
    g.annotate(DetailView(
        'library_pcr', 'INFERRED — legacy Small RNA Read 1 contact',
        read_contact.statement + ' Illumina 15018460 Rev. A lists single-read chemistry '
        'with this primer family. The 2013 Aza-IP stock and occupied primer remain open.',
        state=read_contact.rows(),
    ))
    cleanup_source = 'Illumina Directional mRNA-Seq guide 15018460 Rev. A, pp. 24–26; study revision unassigned.'
    library = amplified
    for number, bead_id, step_id, output_id in (
        (1, 'ampure', 'ampure_cleanup', 'first_ampure_eluate'),
        (2, 'ampure_second', 'ampure_second_cleanup', 'loaded_library'),
    ):
        beads = g.input(bead_id, f'AMPure XP for reference cleanup {number}', K.SELECTION,
                        inferred=True, source=cleanup_source)
        recovered = g.product(output_id, f'Directional library eluate after cleanup {number}',
                              K.LIBRARY, state=amplified_duplex, inferred=True, source=cleanup_source)
        excluded = g.product(step_id + '_excluded', 'Excluded physical cleanup fractions',
                             K.WASTE, inferred=True)
        g.react(step_id, f'INFERRED — recover the retained DNA from cleanup {number}',
                S.CLEANUP, ((library, R.TEMPLATE), (beads, R.SELECTION)), (recovered, excluded),
                source=cleanup_source)
        g.discard(excluded, 'Reference cleanup removes these fractions.')
        g.declare_reviewed_scope((bead_id, step_id), cleanup_source)
        library = recovered
    validation_source = 'Illumina Directional mRNA-Seq guide 15018460 Rev. A, p. 27; study revision unassigned'
    assay = g.product('bioanalyzer_check', 'Representative 1 µL DNA-chip validation aliquot',
                      K.QC, state=library.state, inferred=True, source=validation_source)
    retained = g.product('sequencing_stock', 'Directional library retained for sequencing',
                         K.LIBRARY, state=library.state, inferred=True)
    g.react('allocate_library_validation', 'INFERRED — allocate the guide Bioanalyzer validation aliquot',
            S.SPLIT, ((library, R.TEMPLATE),), (assay, retained),
            changes_molecule=False, source=validation_source)
    instrument = g.input('reference_dna_chip', 'Agilent 2100 Bioanalyzer with a DNA chip',
                         K.CONDITION, inferred=True, source=validation_source)
    profile = g.product('reference_library_qc', 'Reference library size, purity and concentration assessment',
                        K.QC, inferred=True)
    assayed = g.product('reference_library_assayed', 'Assayed reference library aliquot',
                        K.QC, state=assay.state, inferred=True)
    g.react('measure_library_validation', 'INFERRED — assess the QC aliquot with a DNA chip',
            S.GENERIC, ((assay, R.TEMPLATE), (instrument, R.CONDITION)), (profile, assayed),
            changes_molecule=False, source=validation_source)
    g.mark_terminal(Terminal(profile.id, Disposition.QC, 'Analytical result from the reference guide.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Physical analytical material in the guide.'))
    g.declare_reviewed_scope((instrument.id, 'measure_library_validation'), validation_source)

    g.declare_reviewed_scope(('allocate_library_validation', retained.id), validation_source)
    acquisition_source = SOURCE + ' Library preparation and high-throughput sequencing, line 100.'
    instrument = g.input('hiseq_2000', 'Illumina HiSeq 2000', K.CONDITION, source=acquisition_source)
    submitted = g.product('submitted_library', 'Directional library submitted for sequencing',
                          K.LIBRARY, state=retained.state)
    g.react('submit_library', 'Submit the directional library for single-end acquisition',
            S.GENERIC, ((retained, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), acquisition_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'Map to the human reference and candidate splice junctions '
                            'to identify enriched RNAs and assess the C-to-G signal'},
        limitation='HiSeq 2000 single-end 50 cycles. NCBI RunInfo for the matching NSUN2 IP replicate '
                   'SRR727006 reports SINGLE and a 50-base mean. The published analysis aligns '
                   'the sequenced reads to the human reference and candidate splice junctions '
                   'before defining enriched regions. The supplementary variant tables use C for forward and G for reverse reference orientation. Workbook 6 combines NSUN2 replicate results for comparison with IgG. Primer landing and index acquisition remain open.'))
    g.declare_reviewed_scope(['bound_rnp','fragmentation_reagent','fragment','stop_solution','stop','supernatant_collection','collect','precipitation_carrier','split_for_precipitation','precipitation_reagents',
                              'precipitate_1','precipitate_2','precipitate_3','pool_redissolved_rna','trizol','extract'],SOURCE)
    g.declare_reviewed_scope(
        ('three_adapter', 'three_ligase', 'three_ligation', 'five_adapter', 'five_adapter_heat',
         'heat_five_adapter', 'five_ligation_atp', 'five_ligase', 'five_ligation'),
        guide)
    g.declare_reviewed_scope(
        ('allocate_rt', 'rt_aliquot', 'rt_remainder', 'rt_primer', 'rt_anneal_conditions',
         'anneal_rt_primer', 'rt_annealed', 'annealed_rt_primer', 'rt_enzyme', 'first_strand',
         ), rt_source)
    g.declare_reviewed_scope(
        ('library_pcr', 'loaded_library'),
        SOURCE + ' Library preparation and high-throughput sequencing.')
    g.add_source_item(SourceItem('unreviewed_full_library','Complete directional mRNA library polymers/read plan and proposed ring-open mechanism applicability','The published Online Methods name the historical Illumina directional mRNA-Seq protocol without identifying its exact revision. The matching NSUN2 deposit also names the kit without a revision. The cited ring-opening original and the full text of the later 2014 protocol remain follow-up sources.'))
    return g

PAGE_FILE = 'aza_ip.html'
TITLE = 'Aza-IP RNA recovery and directional library preparation'


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['submitted_library']
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_aza_ip.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>A single 50-base read maps enriched RNA-derived cDNA to the '
        'human reference and candidate splice junctions. The reported '
        'C-to-G signature is interpreted in transcript orientation and '
        'the RNA residue itself remains a separate chemical assignment. '
        'Read 1 has archived support for the selected NSUN2 IP replicate. '
        'Index acquisition and the native sequencing-primer position remain open.</p>',
        panel(graph.materials['submitted_library'].state.rows(), cls='long',
              caption='INFERRED — regional directional-library model. Historical '
                      'adapter and PCR stocks remain unassigned.'),
        info('Private preview using the published Online Methods. '
             'Adapter ligation, reverse transcription, PCR and AMPure cleanup follow RNA recovery. '
             'The inferred ligations, RT aliquot and primer annealing follow the period guide. '
             'The v1.5 3′ adapter reference shows the vendor’s DNA body and terminal '
             'modifications and a conditional SRA RT contact. The study stock and PCR primer contacts remain open.'),
        info(f'The period <a href="{VENDOR_CARD}">Illumina directional library card</a> '
             'supports the order of the library stages. The study does not identify its exact kit revision.'),
        '<h2>From the recovered RNA to the directional sequencing library</h2>',
        '<p>The inferred library route follows adapter ligation, reverse '
        'transcription and amplification. Cleanup recovers the submitted '
        'library. Guide-specific material allocations remain conditional.</p>',
        protocol_graph_panels(graph, private_preview=True, collapse_precursors=True,
                              annotations=False, first_view=(
            ('five_adapted_rna', 'recovered_rna'),
            ('first_strand_cdna', 'rt_annealed'),
            ('loaded_library', 'first_strand_cdna'),
        )),
        '<details><summary>Read table and NSUN2 acquisition evidence</summary>',
        read_spec_table(
            (ReadContent('Read 1', str(plan.read_lengths['Read 1']), 'Enriched human RNA-derived cDNA',
                         plan.read_uses['Read 1']),),
            'Single-end HiSeq 2000. The study evaluates the C-to-G signal in transcript orientation.',
        ),
        sequencing_limitation(plan),
        '</details>',
        '<details><summary>Historical guide reference for library validation</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'reference_library_qc', stop_steps={'allocate_library_validation'}),
                       reference=True),
        f'<p><a href="{VENDOR_GUIDE}">Illumina Directional mRNA-Seq 15018460 Rev. A, pp. 19–20</a></p>',
        '</details>',
        '<details><summary>Historical adapter, PCR and Read 1 primer comparisons</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();s=Site().processed();p=s.proposed_ring_open().copy_selected()
    c('physical RNA origin remains distinct from DNA/referenceG signal',(p.origin,p.stage,p.first_dna,p.reported,p.inferred),('RNA_5azaC','ring_open_hypothesis','C','G',True))
    try:s.copy_selected();bad=False
    except ValueError:bad=True
    c('unassigned processed RNA cannot silently become proposed ring-open copy',bad,True)
    try:Site(stage='ring_open_hypothesis',inferred=False);bad=False
    except ValueError:bad=True
    c('inference qualification enforced by molecular constructor',bad,True)
    c('remaining bead material is not silently discarded',protocol_graph().terminals['remaining_beads'].disposition,Disposition.UNRESOLVED)
    original=Source(sources_root()/'aza-ip__10.1038+nbt.2566'/'nbt.2566_PMC3791587.xml.txt','associated manuscript Methods96/100')
    if have(c,original,label='source recovery/readout'):
        text=' '.join(original.path.read_text().split());c('source library route follows recovered RNA','50-cycle single-end' in text,True)
    c.report()
if __name__=='__main__':selftest()
