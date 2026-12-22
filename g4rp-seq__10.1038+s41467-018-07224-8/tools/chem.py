"""Protocol-owned source-qualified partial model; no completed-publication claim."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (feature, revcomp, Construct, MolecularState, Row, Scene, Segment, Workflow, panel,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P5, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2
import seqprimers as sp
from pcr import PCRGeometry
from protocol_graph import AnnotationSlot, SourceCoverage, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition

PAGE_FILE = 'g4rp-seq.html'
_PPC = ('The published Methods and GEO records name the Illumina TruSeq RNA Library Prep kit, whose '
        'enrichment PCR uses the supplied PCR Primer Cocktail. Illumina documents that the cocktail '
        'anneals to the ligated adapter ends but does not print its ordered oligo sequences.')
PCR_PRIMER_EXCEPTIONS = {'library_prep': _PPC, 'input_library_prep': _PPC}
TITLE = 'G4RP-seq'
NOTES = '01_g4rp_seq.html'
HPRT1_QPCR_PRIMERS = ('ACCAGTCAACAGGGGACATAA', 'CTTCGTGGGGTCCTTTTCACC')


SOURCE='Yang et al.2018 DOI10.1038/s41467-018-07224-8; published non-manuscript PMC6226477 Methods138–148, limitations116 and SI Fig6/7. Historical kit editions unresolved; reviewed manuals supply conditional references.'
RIBO_ZERO = 'Illumina Ribo-Zero rRNA Removal Kit 15066012 v02 (August 2016), pp. 11–14.'
TRIZOL = 'Thermo Fisher TRIzol Reagent User Guide MAN0001271 Rev. A.0, pp. 2–3.'
TRUSEQ_ARM_SOURCE = ('Illumina Adapter Sequences 1000000002694 v00 pp. 16–17; '
                     'a common TruSeq RNA v2 and Stranded Total RNA LT reference')
ARCHIVE_STATS = {
    'library_submitted': (
        ('SRR6973955', '75.47 ± 1.50', '75.43 ± 1.48'),
        ('SRR6973956', '75.46 ± 1.67', '75.40 ± 1.68'),
    ),
    'input_library_submitted': (('SRR6973961', '75.45 ± 1.61', '75.42 ± 1.65'),),
}
@dataclass(frozen=True)
class SelectedPartition:
    inputs:tuple[str,...]
    retained:frozenset[str]
    def __post_init__(self):
        if not self.inputs or len(set(self.inputs))!=len(self.inputs) or not self.retained<=set(self.inputs):raise ValueError('explicit unique molecular identities and selected binding outcome required')
    @property
    def flowthrough(self):return frozenset(self.inputs)-self.retained
    def recovered(self,retained_out):
        if not retained_out<=self.retained:raise ValueError('release cannot invent molecular identities')
        return retained_out,self.retained-retained_out


def truseq_library(seal_segs, name, label):
    """Standard TruSeq LT single-index library around one adapter-sealed cDNA strand.

    Vendor chemistry (inferred): P5 and the TruSeq universal adapter on the left,
    the indexed adapter strand on the right. The index member is unassigned.
    """
    if ''.join(s.top for s in seal_segs[:2]) != TRUSEQ_READ1 or seal_segs[-1].top != 'A':
        raise ValueError('library must start at the Read 1 arm and end at the cDNA 3′ dA')
    return Scene.duplex([
        Segment('P5 flow-cell arm', P5, inferred=True, note=TRUSEQ_ARM_SOURCE),
        *seal_segs,
        Segment('Read 2 arm of the indexed adapter', revcomp(TRUSEQ_READ2)[1:], inferred=True,
                note=TRUSEQ_ARM_SOURCE),
        Segment('Sample index (member unassigned)', 'N' * 6, placeholder=True, inferred=True,
                feature=feature(name + '.i7', 'sample_index', 'unknown')),
        Segment('P7 flow-cell arm', P7_RC, inferred=True, note=TRUSEQ_ARM_SOURCE),
    ], label=label)


def truseq_first_strand(*, copied=False):
    """Common first-strand contact in two period TruSeq guides."""
    sc = Scene()
    upstream = Segment("RNA upstream of the priming site", "XXXXXX", placeholder=True)
    site = Segment("Selected RNA priming interval", "NNNNNN", placeholder=True)
    primer = Segment("Random hexamer", "nnnnnn", placeholder=True)
    sc.strand("RNA", (upstream, site), label="INFERRED — fragment from the depleted RNA preparation")
    parts = [primer]
    if copied:
        parts.append(Segment("First cDNA copy", "xxxxxx", placeholder=True))
    sc.anneal("cDNA" if copied else "hexamer", parts, to="RNA", pair=(primer.name, site.name),
              label="First-strand cDNA retaining its hexamer" if copied else "One compatible hexamer")
    return sc


def protocol_graph():
    g=ProtocolGraph('G4RP-seq — source baseline MCF7 route',authority=SOURCE,representation='published_instance')
    current=g.input('cells','Source baseline MCF7 cells; optional drug-treated experiments remain separate inputs, no ligand exposure inferred',K.MOLECULAR,primary=True)
    fa=g.input('formaldehyde','Actual source 1% formaldehyde/PBS molecular crosslinking contribution',K.MOLECULAR)
    fixation_environment=g.input('fixation_environment','Source 5min25°C fixation environment',K.CONDITION)
    out=g.product('crosslinked','Crosslinked cellular RNA/protein/nucleic acid complexes; no guarantee all folds trapped or direct interactions only',K.MOLECULAR)
    g.react('crosslink','Source formaldehyde crosslink before BioTASQ exposure',S.CROSS_LINKING,((current,R.TEMPLATE),(fa,R.STRUCTURAL),(fixation_environment,R.CONDITION)),(out,))
    gly=g.input('glycine','Actual source0.125M glycine molecular quencher',K.MOLECULAR);quench_environment=g.input('quench_environment','Source glycine quench5min; exact stoichiometry unassembled',K.CONDITION);quenched=g.product('quenched','Quenched crosslinked material plus residual reagents/products',K.MOLECULAR)
    g.react('quench','Source glycine quench',S.QUENCHING,((out,R.TEMPLATE),(gly,R.STRUCTURAL),(quench_environment,R.CONDITION)),(quenched,),reason='Reaction product identities and exact quench stoichiometry unassembled.')
    buffer=g.input('lysis_buffer','Actual source G4RP working-buffer aliquot for scraped/resuspended cells; totalvolume unassembled',K.MOLECULAR)
    components=[]
    for key,label in (('kcl','150mM KCl'),('tris','25mM Tris pH7.4'),('edta','5mM EDTA'),('dtt','0.5mM DTT'),('np40','0.5% NP40'),('rnase_inhibitor','Roche RNase inhibitor; dose unassembled'),('protease_inhibitors','Homebrew protease inhibitor cocktail; components/dose unassembled')):
        components.append(g.product('g4rp_'+key,'Co-present '+label+' from actual G4RP buffer, not a fresh addition',K.MOLECULAR))
    g.react('buffer_components','Expose source working-buffer co-components; no extra doses or invented cocktail',S.GENERIC,((buffer,R.STRUCTURAL),),tuple(components),changes_molecule=False)
    suspension = g.product('resuspended_cells', 'Scraped crosslinked cells in G4RP buffer',
                           K.MOLECULAR)
    g.react('resuspend', 'Scrape cells and resuspend them in G4RP buffer', S.GENERIC,
            ((quenched, R.TEMPLATE), *((component, R.STRUCTURAL) for component in components)),
            (suspension,), changes_molecule=False)
    sonication = g.input('sonication_settings', 'Covaris m220, 10% duty for 2 minutes',
                         K.CONDITION)
    lysate = g.product('lysate', 'Sonicated extract containing crosslinked complexes and debris',
                       K.MOLECULAR)
    g.react('sonicate', 'Sonicate the resuspended cells', S.FRAGMENTATION,
            ((suspension, R.TEMPLATE), (sonication, R.CONDITION)), (lysate,),
            reason='Fragment sizes, disrupted complexes and retention remain unresolved.')
    input_control = g.product('input_control', 'Source 5% sonicate input-control aliquot; '
                              'its exposure to BioTASQ is unassigned', K.MOLECULAR)
    remaining = g.product('remaining', 'Remaining sonicate used for affinity capture', K.MOLECULAR)
    g.react('aliquot', 'Track the sonicate input control and the pull-down share', S.SPLIT,
            ((lysate, R.TEMPLATE),), (input_control, remaining),
            reason='Allocation diagram only. Exact input-control withdrawal timing and probe exposure remain open.')
    probe = g.input('biotasq', 'Source 100 µM BioTASQ; noncovalent G4-associated binding', K.MOLECULAR)
    association = g.product('probe_associated',
                           'BioTASQ-associated RNA complexes with free probe and background material', K.MOLECULAR)
    probe_incubation = g.input('probe_incubation', 'Overnight at 4 °C before magnetic bead addition',
                               K.CONDITION)
    g.react('probe_binding', 'Incubate the pull-down preparation with BioTASQ', S.BINDING,
            ((remaining, R.TEMPLATE), (probe, R.STRUCTURAL), (probe_incubation, R.CONDITION)),
            (association,))
    beads = g.input('beads', '10 µg streptavidin magnetic beads', K.SELECTION)
    capture_conditions = g.input('capture_conditions', '2 h at 4 °C', K.CONDITION)
    bound = g.product('captured', 'Bead-associated BioTASQ complexes and possible carryover', K.MOLECULAR)
    flow = g.product('flowthrough', 'Separated capture flow-through', K.WASTE)
    g.react('capture', 'Capture BioTASQ-associated material on streptavidin beads', S.AFFINITY_CAPTURE,
            ((association, R.TEMPLATE), (beads, R.SELECTION), (capture_conditions, R.CONDITION)),
            (bound, flow))
    g.discard(flow, 'Separated capture flow-through.')
    buffer = g.input('capture_wash_buffer', 'G4RP buffer', K.CONDITION)
    washed = g.product('capture_washed', 'Washed bead-associated complexes', K.MOLECULAR)
    waste = g.product('capture_wash_waste', 'Separated bead washes', K.WASTE)
    g.react('capture_wash', 'Wash the captured beads four times for 5 min each', S.CLEANUP,
            ((bound, R.TEMPLATE), (buffer, R.CONDITION)), (washed, waste))
    g.discard(waste, 'Separated wash solutions.')
    heat=g.input('release_heat','Source70°C1h reverse-crosslink incubation',K.CONDITION)
    released=g.product('released','Heat-treated capture material, released RNA plus beads/probe/protein/nucleic acid remnants; no complete crosslink reversal assumed',K.MOLECULAR)
    g.react('reverse_crosslink','Source heated reversal on beads; no physical removal at heat alone',S.THERMAL_TREATMENT,((washed,R.TEMPLATE),(heat,R.CONDITION)),(released,))
    trizol = g.input('trizol_reagent', 'Source TRIzol extraction reagent', K.MOLECULAR)
    chloroform = g.input('trizol_chloroform', 'Chloroform specified for phase separation', K.MOLECULAR)
    phase_spin = g.input('trizol_phase_spin', 'Manufacturer phase-separation centrifugation', K.CONDITION)
    aqueous = g.product('trizol_aqueous', 'Transferred RNA-containing aqueous phase', K.MOLECULAR)
    residual = g.product('trizol_residual', 'Interphase, organic phase and untransferred material', K.MOLECULAR)
    g.react('trizol', 'Separate the TRIzol phases and transfer the RNA-containing aqueous phase',
            S.EXTRACTION, ((released, R.TEMPLATE), (trizol, R.STRUCTURAL),
                           (chloroform, R.STRUCTURAL), (phase_spin, R.CONDITION)),
            (aqueous, residual),
            source='Main Methods, G4RP experimental procedures; ' + TRIZOL)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'These fractions do not feed the RNA route. Study disposition is open.'))
    isopropanol = g.input('trizol_isopropanol', 'Isopropanol for RNA precipitation', K.CONDITION,
                          source=TRIZOL)
    pellet = g.product('trizol_rna_pellet', 'Precipitated RNA pellet', K.MOLECULAR,
                       inferred=True, source=TRIZOL)
    precipitation_waste = g.product('trizol_precipitation_supernatant', 'Precipitation supernatant',
                                    K.WASTE, inferred=True, source=TRIZOL)
    g.react('trizol_precipitate', 'TRIzol reference — precipitate RNA and retain the pellet',
            S.CLEANUP, ((aqueous, R.TEMPLATE), (isopropanol, R.CONDITION)),
            (pellet, precipitation_waste), source=TRIZOL)
    g.discard(precipitation_waste, 'The reference workup removes the precipitation supernatant.')
    ethanol = g.input('trizol_ethanol', '75% ethanol pellet wash', K.CONDITION, source=TRIZOL)
    washed_pellet = g.product('trizol_washed_pellet', 'Washed RNA pellet', K.MOLECULAR,
                              inferred=True, source=TRIZOL)
    wash = g.product('trizol_ethanol_wash', 'Separated ethanol wash', K.WASTE,
                     inferred=True, source=TRIZOL)
    g.react('trizol_wash', 'TRIzol reference — wash the pellet and remove the wash liquid',
            S.CLEANUP, ((pellet, R.TEMPLATE), (ethanol, R.CONDITION)),
            (washed_pellet, wash), source=TRIZOL)
    g.discard(wash, 'The reference workup removes the ethanol wash.')
    dry = g.input('trizol_dry_conditions', 'Brief air or vacuum drying of the washed pellet',
                  K.CONDITION, source=TRIZOL, inferred=True)
    dried_pellet = g.product('trizol_dried_pellet', 'Dried RNA pellet in the guide reference',
                             K.MOLECULAR, inferred=True, source=TRIZOL)
    g.react('trizol_dry', 'TRIzol reference — dry the washed RNA pellet',
            S.GENERIC, ((washed_pellet, R.TEMPLATE), (dry, R.CONDITION)), (dried_pellet,),
            changes_molecule=False, source=TRIZOL)
    solvent = g.input('trizol_solvent', 'Enzyme-compatible RNA resuspension solution; study choice open',
                      K.CONDITION, source=TRIZOL)
    current = g.product('trizol_kept', 'Recovered RNA following TRIzol aqueous-phase workup',
                        K.MOLECULAR, inferred=True, source=TRIZOL)
    g.react('trizol_recovery', 'TRIzol reference — resuspend the dried RNA pellet',
            S.GENERIC, ((dried_pellet, R.TEMPLATE), (solvent, R.CONDITION)), (current,),
            changes_molecule=False, source=TRIZOL,
            reason='Study carrier, solvent and specific recovery settings remain open.')
    dnase=g.input('dnase','Source DNase treatment, exact preparation/workup unreviewed',K.CATALYST)
    treated=g.product('dnase_product','Source RNA-containing DNase-treated mixture with DNA digestion debris retained',K.MOLECULAR)
    g.react('dnase_digest','Source DNAase treatment before thermal fragmentation',S.DIGESTION,((current,R.TEMPLATE),(dnase,R.CATALYST)),(treated,))
    frag=g.input('fragment_condition','Source brief thermal fragmentation; exact conditions unreviewed',K.CONDITION)
    fragments=g.product('fragmented','RNA fragments and reaction products retained; no exact ends/size distribution assigned',K.MOLECULAR)
    g.react('fragment','Source thermal RNA fragmentation',S.FRAGMENTATION,((treated,R.TEMPLATE),(frag,R.CONDITION)),(fragments,))
    probes = g.input('ribozero', 'Ribo-Zero removal probes; exact variant and sequences unassigned',
                     K.OLIGO, source=RIBO_ZERO)
    hybrid_mixture = Scene()
    hybrid_mixture.strand('hybrid class', [
        Segment('hybrid inventory', '[rRNA–removal probe hybrids]', placeholder=True,
                inferred=True),
    ])
    hybrid_mixture.strand('unbound RNA', [
        Segment('free RNA inventory', '[unbound RNA]', placeholder=True, inferred=True),
    ])
    hybrids = g.product('ribo_hybrids', 'Mixture containing rRNA–probe hybrids and unbound RNA',
                        K.MOLECULAR, state=hybrid_mixture, inferred=True, source=RIBO_ZERO)
    g.react('ribozero_hybridize', 'Ribo-Zero reference mechanism — hybridize removal probes to rRNA',
            S.HYBRIDIZATION, ((fragments, R.TEMPLATE), (probes, R.STRUCTURAL)),
            (hybrids,), source=RIBO_ZERO)
    depletion_beads = g.input('ribozero_beads', 'Prepared Ribo-Zero magnetic beads',
                              K.SELECTION, source=RIBO_ZERO)
    depleted_view = Scene()
    depleted_view.strand('recovered RNA', [
        Segment('RNA fragments retained in the supernatant', '[RNA, sequence and ends unassigned]',
                placeholder=True, inferred=True),
    ])
    captured_view = Scene()
    captured_view.strand('bead-bound RNA class', [
        Segment('RNA–probe hybrids and captured probe material', '[bound molecular classes]',
                placeholder=True, inferred=True),
    ])
    supernatant = g.product('ribozero_supernatant', 'Transferred rRNA-depleted RNA supernatant',
                            K.MOLECULAR, state=depleted_view, inferred=True, source=RIBO_ZERO)
    bead_fraction = g.product('ribozero_bead_fraction', 'Beads with captured probes and RNA hybrids',
                              K.MOLECULAR, state=captured_view, inferred=True, source=RIBO_ZERO)
    g.react('ribodeplete', 'Ribo-Zero reference mechanism — collect the supernatant after bead capture',
            S.AFFINITY_CAPTURE, ((hybrids, R.TEMPLATE), (depletion_beads, R.SELECTION)),
            (bead_fraction, supernatant), source=RIBO_ZERO)
    g.mark_terminal(Terminal(bead_fraction.id, Disposition.UNRESOLVED,
                             'Physical bead fraction excluded from this library. Study disposal is unassigned.'))
    cleanup_reference = RIBO_ZERO + ' Ethanol Precipitation, pp. 14–15.'
    precipitant = g.input('ribozero_precipitation_stock',
                          'Guide-reference sodium acetate, glycogen carrier and ethanol',
                          K.SELECTION, inferred=True, source=cleanup_reference)
    pellet = g.product('ribozero_rna_pellet', 'Precipitated RNA pellet in the reference workup',
                       K.MOLECULAR, state=supernatant.state, inferred=True, source=cleanup_reference)
    precipitation_waste = g.product('ribozero_precipitation_waste', 'Separated precipitation supernatant',
                                    K.WASTE, inferred=True)
    g.react('ribozero_precipitate', 'INFERRED — precipitate depleted RNA and retain the pellet',
            S.CLEANUP, ((supernatant, R.TEMPLATE), (precipitant, R.SELECTION)),
            (pellet, precipitation_waste), source=cleanup_reference)
    g.discard(precipitation_waste, 'The guide-reference precipitation removes the supernatant.')
    wash = g.input('ribozero_ethanol_wash', 'Guide-reference 70% ethanol pellet wash',
                   K.SELECTION, inferred=True, source=cleanup_reference)
    washed = g.product('ribozero_washed_pellet', 'Washed and dried reference RNA pellet',
                       K.MOLECULAR, state=supernatant.state, inferred=True, source=cleanup_reference)
    wash_waste = g.product('ribozero_wash_waste', 'Separated pellet wash liquid', K.WASTE)
    g.react('ribozero_wash', 'INFERRED — wash and dry the depleted RNA pellet',
            S.CLEANUP, ((pellet, R.TEMPLATE), (wash, R.SELECTION)), (washed, wash_waste),
            source=cleanup_reference)
    g.discard(wash_waste, 'The reference pellet wash is removed.')
    solvent = g.input('ribozero_resuspension_stock', 'Kit-compatible RNA resuspension liquid',
                      K.CONDITION, inferred=True, source=cleanup_reference)
    depleted = g.product('ribodepleted', 'Resuspended rRNA-depleted RNA for library preparation',
                         K.MOLECULAR, state=supernatant.state, inferred=True, source=cleanup_reference)
    g.react('ribozero_cleanup', 'INFERRED — resuspend the RNA for library preparation',
            S.GENERIC, ((washed, R.TEMPLATE), (solvent, R.CONDITION)), (depleted,),
            changes_molecule=False, source=cleanup_reference,
            reason='Ethanol precipitation is one of several guide options. The study-selected cleanup remains unassigned.')
    g.declare_reviewed_scope(('ribozero_precipitation_stock', 'ribozero_precipitate',
                              'ribozero_ethanol_wash', 'ribozero_wash',
                              'ribozero_resuspension_stock', 'ribozero_cleanup'), cleanup_reference)
    end_reference = ("Illumina TruSeq RNA v2 15026495 Rev. F pp. 27–38 and "
                     "TruSeq Stranded Total RNA 15031048 Rev. E pp. 70–74")
    transfer_source = 'Published G4RP-seq and analysis Methods, PMC6226477 line 148'
    library_rna = g.product('rna_for_truseq', 'Transferred rRNA-depleted RNA for library preparation',
                            K.MOLECULAR, state=depleted.state, source=transfer_source)
    g.react('transfer_to_truseq', 'Use the recovered rRNA-depleted fraction for TruSeq preparation',
            S.GENERIC, ((depleted, R.TEMPLATE),), (library_rna,),
            changes_molecule=False, source=transfer_source)
    g.declare_reviewed_scope(('transfer_to_truseq', library_rna.id), transfer_source)
    kit = g.input('truseq', 'Source TruSeq RNA Library Prep kit; study edition unassigned',
                  K.CONDITION, source=transfer_source)
    first_reference = ("Illumina TruSeq RNA v2 15026495 Rev. F pp. 20–22 and "
                       "TruSeq Stranded Total RNA 15031048 Rev. E pp. 24–27")
    hexamers = g.input("truseq_hexamers", "TruSeq vendor-reference random hexamer pool",
                       K.OLIGO, inferred=True, source=first_reference)
    primed = g.product("truseq_primed", "Representative hexamer-primed RNA fragment",
                       K.MOLECULAR, state=truseq_first_strand(), inferred=True)
    g.react("truseq_prime", "INFERRED — show the random-hexamer contact on depleted RNA",
            S.HYBRIDIZATION, ((library_rna, R.TEMPLATE), (hexamers, R.STRUCTURAL)),
            (primed,), source=first_reference)
    rt = g.input("truseq_rt", "SuperScript II in both vendor references", K.CATALYST,
                 inferred=True, source=first_reference)
    first = g.product("truseq_first_cdna", "Reference first cDNA with retained RNA template",
                      K.MOLECULAR, state=truseq_first_strand(copied=True), inferred=True)
    g.react("truseq_first_strand", "INFERRED — copy the RNA from its already bound random primer",
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER),
                                      (rt, R.CATALYST)), (first,), source=first_reference)
    g.declare_reviewed_scope(("truseq_hexamers", "truseq_prime", "truseq_rt", "truseq_first_strand"),
                             first_reference)
    stop_reference = ('Illumina TruSeq RNA v2 15026495 Rev. F p. 23 and '
                      'TruSeq Stranded Total RNA 15031048 Rev. E, Synthesize First Strand cDNA')
    heat = g.input('truseq_rt_heat_stop', 'Reference 70 °C for 15 minutes, then hold at 4 °C',
                   K.CONDITION, inferred=True, source=stop_reference)
    stopped = g.product('truseq_first_cdna_stopped', 'Reference heat-treated first-strand preparation',
                        K.MOLECULAR, state=first.state, inferred=True)
    g.react('truseq_stop_first_strand', 'INFERRED — heat-treat first-strand cDNA before second-strand synthesis',
            S.THERMAL_TREATMENT, ((first,R.TEMPLATE),(heat,R.CONDITION)), (stopped,),
            source=stop_reference)
    g.declare_reviewed_scope((heat.id,'truseq_stop_first_strand'),stop_reference)
    insert_region = Segment('Unknown cDNA duplex interval', 'X' * 24, placeholder=True,
                            note='Sequence and length vary')
    insert = Construct([insert_region])
    duplex_reference = ('Illumina TruSeq RNA v2 15026495 Rev. F, Synthesize Second Strand cDNA '
                        'and Perform End Repair; Stranded Total RNA 15031048 Rev. E, '
                        'Synthesize Second Strand cDNA')
    duplex_view = Scene.duplex(list(insert), label='Paired cDNA interior; terminal geometry outside view')
    blunt_view = Scene.duplex(list(insert), label='Reference blunt-ended cDNA')
    second = g.input('truseq_second_mix', 'Reference TruSeq Second Strand Master Mix',
                     K.CATALYST, inferred=True, source=duplex_reference)
    duplex = g.product('truseq_duplex_cdna', 'Representative second-strand cDNA duplex',
                       K.MOLECULAR, state=duplex_view, inferred=True)
    g.react('prepare_cdna', 'INFERRED — synthesize the complementary cDNA strand',
            S.EXTENSION, ((stopped, R.TEMPLATE), (second, R.CATALYST), (kit, R.CONDITION)),
            (duplex,), source=duplex_reference,
            reason='Both guide routes replace the RNA template with cDNA. Second-strand nucleotide identity '
                   'and whether blunting is integrated or performed later depend on the exact edition.')
    duplex_beads = g.input('truseq_duplex_beads', 'Guide-reference AMPure XP recovery',
                           K.SELECTION, inferred=True, source=duplex_reference)
    recovered = g.product('truseq_recovered_duplex', 'Bead-recovered double-stranded cDNA',
                          K.MOLECULAR, state=duplex_view, inferred=True)
    duplex_waste = g.product('truseq_duplex_waste', 'Excluded second-strand workup fractions', K.WASTE)
    g.react('truseq_duplex_cleanup', 'INFERRED — recover the second-strand cDNA duplex',
            S.CLEANUP, ((duplex, R.TEMPLATE), (duplex_beads, R.SELECTION)), (recovered, duplex_waste),
            changes_molecule=False, source=duplex_reference)
    g.discard(duplex_waste, 'Outside the recovered cDNA duplex preparation.')
    end_mix = g.input('truseq_end_repair_mix', 'RNA v2 reference End Repair Mix',
                      K.CATALYST, inferred=True, source=duplex_reference)
    blunt = g.product('blunt_cdna', 'Reference blunt-ended cDNA before A-tailing',
                      K.MOLECULAR, state=blunt_view, inferred=True)
    g.react('truseq_end_repair', 'INFERRED RNA v2 example — prepare blunt duplex ends',
            S.END_REPAIR, ((recovered, R.TEMPLATE), (end_mix, R.CATALYST)), (blunt,),
            source=duplex_reference,
            reason='The RNA v2 reference has a separate end-repair operation. The stranded reference '
                   'can supply blunt ends during second-strand preparation. The study edition stays open.')
    end_beads = g.input('truseq_end_repair_beads', 'RNA v2 reference end-repair AMPure XP recovery',
                        K.SELECTION, inferred=True, source=duplex_reference)
    blunt_recovered = g.product('truseq_blunt_recovered', 'Recovered blunt-ended cDNA',
                                K.MOLECULAR, state=blunt_view, inferred=True)
    end_waste = g.product('truseq_end_repair_waste', 'Excluded end-repair workup fractions', K.WASTE)
    g.react('truseq_end_repair_cleanup', 'INFERRED RNA v2 example — recover the end-repaired duplex',
            S.CLEANUP, ((blunt, R.TEMPLATE), (end_beads, R.SELECTION)), (blunt_recovered, end_waste),
            changes_molecule=False, source=duplex_reference)
    g.discard(end_waste, 'Outside the recovered end-prepared duplex.')
    g.declare_reviewed_scope(('truseq_second_mix', 'prepare_cdna', 'truseq_duplex_beads',
                              'truseq_duplex_cleanup', 'truseq_end_repair_mix', 'truseq_end_repair',
                              'truseq_end_repair_beads', 'truseq_end_repair_cleanup'), duplex_reference)
    enzyme = g.input('truseq_tail_mix', 'TruSeq reference A-tailing enzyme mix',
                     K.CATALYST, inferred=True, source=end_reference)
    tailed = EndPreparedDuplex(insert, five_prime_phosphate=None, overhang_inferred=True)
    prepared = g.product('tailed_cdna', 'Reference A-tailed cDNA',
                         K.MOLECULAR, state=dA_tailed_scene(tailed), inferred=True)
    g.react('tail_cdna', 'INFERRED — add one dA to each 3′ end', S.TAILING,
            ((blunt_recovered, R.TEMPLATE), (enzyme, R.CATALYST)), (prepared,), source=end_reference)
    adapter_body = Segment('Common TruSeq LT adapter arm beside dT', TRUSEQ_READ1[:-1],
                           inferred=True, note=TRUSEQ_ARM_SOURCE)
    adapter_end = Segment('Adapter 3′ dT', 'T', inferred=True)
    adapter_view = Scene()
    adapter_view.strand('adapter', [adapter_body, adapter_end], label='INFERRED — TruSeq adapter end')
    adapter_view.ligation_end('adapter', adapter_end.name, kind='cohesive', owner='adapter',
                              polarity='3-prime')
    adapter = g.input('truseq_adapter', 'TruSeq reference T-overhang adapter',
                      K.ADAPTER, state=adapter_view, inferred=True, source=end_reference)
    ligase = g.input('truseq_ligase', 'TruSeq reference DNA ligase',
                      K.CATALYST, inferred=True, source=end_reference)
    def joined_reference(template):
        source_strand = template.strands['top'].segs
        partner = template.strands['bottom'].segs
        joined = Scene()
        joined.strand('selected seal', [adapter_body, adapter_end, *source_strand],
                      label='INFERRED — selected adapter-to-cDNA junction')
        joined.anneal('retained cDNA partner', partner, to='selected seal',
                      pair=(partner[0].name, source_strand[0].name))
        joined.overhang('selected seal', source_strand[-1].name,
                        polarity='3-prime', owner='substrate',
                        text='Opposite cDNA 3′ dA in this one-junction view')
        joined.junction('selected seal', adapter_end.name, source_strand[0].name,
                        text='Selected adapter 3′ end joined to cDNA')
        return joined

    joined_view = joined_reference(prepared.state)
    ligated = g.product('truseq_ligated', 'Representative adapter-ligated cDNA',
                        K.MOLECULAR, state=joined_view, inferred=True, source=end_reference)
    g.react('truseq_ligation', 'INFERRED — ligate the dT adapter to dA-tailed cDNA',
            S.LIGATION, ((prepared,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),
            (ligated,), source=end_reference, geometry=AdapterLigationGeometry.known(
                'cohesive', adapter_view, prepared.state,
                statement='Both vendor references support the dA/dT contact. The named families share '
                          'the depicted common arm in the Illumina reference. Chosen stock, complete '
                          'strand bodies and opposite seal remain open.'))
    finishing_source = ('Illumina TruSeq RNA v2 15026495 Rev. F pp. 36–42 and '
                        'TruSeq Stranded Total RNA 15031048 Rev. E pp. 39–46')
    pre_pcr_beads = g.input('truseq_pre_pcr_beads', 'Guide-reference post-ligation SPRI cleanup',
                            K.SELECTION, inferred=True, source=finishing_source)
    pcr_template = g.product('truseq_pcr_template', 'Recovered ligated cDNA for enrichment PCR',
                             K.MOLECULAR, state=ligated.state, inferred=True)
    ligation_waste = g.product('truseq_ligation_waste', 'Excluded ligation workup fractions', K.WASTE)
    g.react('truseq_ligation_cleanup', 'INFERRED — recover the ligated cDNA for enrichment PCR',
            S.CLEANUP, ((ligated, R.TEMPLATE), (pre_pcr_beads, R.SELECTION)),
            (pcr_template, ligation_waste), source=finishing_source)
    g.discard(ligation_waste, 'Removed guide-reference ligation workup fractions.')
    primer_mix = g.input('truseq_pcr_primers', 'One guide-reference PCR Primer Cocktail',
                         K.MOLECULAR, inferred=True, source=finishing_source)
    forward = g.product('truseq_forward', 'Forward contribution in that primer cocktail', K.OLIGO)
    reverse = g.product('truseq_reverse', 'Reverse contribution in that primer cocktail', K.OLIGO)
    g.react('truseq_pcr_primer_inventory', 'Identify the two copresent PCR primer contributions',
            S.GENERIC, ((primer_mix, R.TEMPLATE),), (forward, reverse), changes_molecule=False,
            source=finishing_source)
    polymerase = g.input('truseq_pcr_mix', 'PCR Master Mix catalytic contribution',
                         K.CATALYST, inferred=True, source=finishing_source)
    captured_library_view = truseq_library(
        pcr_template.state.strands['selected seal'].segs, 'g4rp_pulldown',
        'INFERRED — TruSeq LT library from the captured RNA')
    captured_pcr_mix = MolecularState(
        'Representative copies and possible original captured-template molecules',
        tuple(captured_library_view.rows()) + (Row(),) + tuple(pcr_template.state.rows()),
    )
    amplified = g.product('truseq_amplicons', 'Amplified cDNA and all co-present PCR material',
                          K.MOLECULAR, state=captured_pcr_mix, inferred=True)
    g.react('library_prep', 'INFERRED — amplify the recovered adapter-bearing fragments',
            S.PCR, ((pcr_template, R.TEMPLATE), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL), (polymerase, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                pcr_template.state, reason='The two guide versions support enrichment after '
                'adapter ligation and recovery. The captured-RNA preparation has no assigned '
                'study cocktail version or verified founding contact.'),
            source=finishing_source)
    final_beads = g.input('truseq_post_pcr_beads', 'Guide-reference post-PCR AMPure cleanup',
                          K.SELECTION, inferred=True, source=finishing_source)
    library = g.product('library', 'Recovered RNA-derived sequencing library', K.LIBRARY,
                        state=captured_library_view, inferred=True)
    pcr_waste = g.product('truseq_pcr_waste', 'Excluded post-PCR workup fractions', K.WASTE)
    g.react('truseq_pcr_cleanup', 'INFERRED — recover the amplified library',
            S.CLEANUP, ((amplified, R.TEMPLATE), (final_beads, R.SELECTION)),
            (library, pcr_waste), source=finishing_source)
    g.discard(pcr_waste, 'Removed guide-reference PCR workup fractions.')
    g.declare_reviewed_scope(('truseq_pre_pcr_beads', 'truseq_ligation_cleanup', 'truseq_pcr_primers',
                              'truseq_pcr_primer_inventory', 'truseq_pcr_mix', 'truseq_post_pcr_beads',
                              'truseq_pcr_cleanup'), finishing_source)
    g.declare_reviewed_scope(('truseq_tail_mix', 'tail_cdna', 'truseq_adapter',
                              'truseq_ligase', 'truseq_ligation'), end_reference)
    input_source = 'GEO GSM3090949, Extract protocol for the untreated MCF7 input.'
    input_workup = input_source + ' Conditional phase and pellet workup from ' + TRIZOL
    input_trizol = g.input('input_trizol', 'TRIzol for the independent input extraction',
                           K.MOLECULAR, source=input_source)
    input_aqueous = g.product('input_aqueous', 'Input-control RNA in the transferred aqueous phase',
                              K.MOLECULAR, inferred=True, source=input_workup)
    input_residual = g.product('input_trizol_residual', 'Input-control organic phase and interphase',
                               K.MOLECULAR, inferred=True, source=input_workup)
    g.react('extract_input_rna', 'INFERRED — partition the independent input sonicate with TRIzol',
            S.EXTRACTION, ((input_control, R.TEMPLATE), (input_trizol, R.STRUCTURAL),
                           (chloroform, R.STRUCTURAL), (phase_spin, R.CONDITION)),
            (input_aqueous, input_residual), source=input_workup)
    g.mark_terminal(Terminal(input_residual.id, Disposition.UNRESOLVED,
                             'Excluded from the RNA path; study handling is unassigned.'))
    input_rna = g.product('input_rna', 'RNA resuspended after input-control pellet recovery',
                          K.MOLECULAR, inferred=True, source=input_workup)
    input_waste = g.product('input_pellet_workup_waste', 'Input precipitation supernatant and pellet wash',
                            K.MOLECULAR, inferred=True, source=input_workup)
    g.react('recover_input_rna', 'INFERRED — precipitate, wash and resuspend independent input RNA',
            S.CLEANUP, ((input_aqueous, R.TEMPLATE), (isopropanol, R.CONDITION),
                        (ethanol, R.CONDITION), (solvent, R.CONDITION)),
            (input_rna, input_waste), source=input_workup,
            reason='Guide-reference workup; input-specific settings and reagent choices remain open.')
    g.mark_terminal(Terminal(input_waste.id, Disposition.UNRESOLVED,
                             'Excluded from the RNA path; study handling is unassigned.'))
    input_depletion = g.input('input_depletion', 'Input rRNA-depletion supplies; exact stock unassigned',
                              K.CONDITION, source=input_source)
    input_depleted = g.product('input_depleted', 'rRNA-depleted input RNA', K.MOLECULAR,
                               source=input_source)
    excluded = g.product('input_depletion_excluded', 'Material excluded during input rRNA depletion',
                         K.MOLECULAR, source=input_source)
    g.react('deplete_input_rna', 'Deplete rRNA before input library preparation', S.CLEANUP,
            ((input_rna, R.TEMPLATE), (input_depletion, R.CONDITION)),
            (input_depleted, excluded), source=input_source)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             'The excluded material and its disposition are unassigned.'))
    input_hexamers = g.input('input_truseq_hexamers', 'Conditional random hexamer stock for input RNA',
                             K.OLIGO, inferred=True, source=first_reference)
    input_primed = g.product('input_truseq_primed', 'Representative primed input RNA fragment',
                             K.MOLECULAR, state=truseq_first_strand(), inferred=True)
    g.react('input_truseq_prime', 'INFERRED — prime the independently recovered input RNA',
            S.HYBRIDIZATION, ((input_depleted, R.TEMPLATE), (input_hexamers, R.STRUCTURAL)),
            (input_primed,), source=first_reference)
    input_rt = g.input('input_truseq_rt', 'SuperScript II from the guide-reference input preparation',
                       K.CATALYST, inferred=True, source=first_reference)
    input_first_strand = g.product('input_truseq_first_cdna', 'Representative input cDNA and RNA template',
                                   K.MOLECULAR, state=truseq_first_strand(copied=True), inferred=True)
    g.react('input_truseq_first_strand', 'INFERRED — reverse-transcribe the primed input RNA',
            S.REVERSE_TRANSCRIPTION, ((input_primed, R.TEMPLATE), (input_hexamers, R.STRUCTURAL),
                                      (input_rt, R.CATALYST)),
            (input_first_strand,), source=first_reference)
    input_second_mix = g.input('input_second_mix', 'Guide-reference input second-strand enzyme mixture',
                               K.CATALYST, inferred=True, source=duplex_reference)
    input_duplex = g.product('input_duplex', 'Representative double-stranded input-control cDNA',
                             K.MOLECULAR, state=duplex_view, inferred=True)
    g.react('input_second_strand', 'INFERRED — make the input-control cDNA duplex',
            S.EXTENSION, ((input_first_strand, R.TEMPLATE), (input_second_mix, R.CATALYST)),
            (input_duplex,), source=duplex_reference)
    input_beads = g.input('input_duplex_beads', 'Guide-reference input duplex recovery beads',
                          K.SELECTION, inferred=True, source=duplex_reference)
    input_recovered = g.product('input_recovered_duplex', 'Recovered input-control cDNA duplex',
                               K.MOLECULAR, state=input_duplex.state, inferred=True)
    input_removed = g.product('input_duplex_waste', 'Excluded input duplex workup liquid', K.WASTE)
    g.react('input_duplex_cleanup', 'INFERRED — recover the input-control DNA duplex',
            S.CLEANUP, ((input_duplex, R.TEMPLATE), (input_beads, R.SELECTION)),
            (input_recovered, input_removed), source=duplex_reference)
    g.discard(input_removed, 'Outside the input-control duplex preparation.')
    g.declare_reviewed_scope(('input_second_mix', 'input_second_strand', 'input_duplex_beads',
                              'input_duplex_cleanup'), duplex_reference)
    input_end_mix = g.input('input_end_mix', 'RNA v2 reference end repair mixture',
                            K.CATALYST, inferred=True, source=duplex_reference)
    input_blunt = g.product('input_blunt', 'Reference end-repaired input cDNA',
                            K.MOLECULAR, state=blunt_view, inferred=True)
    g.react('input_end_repair', 'INFERRED RNA v2 example — prepare the input cDNA ends',
            S.END_REPAIR, ((input_recovered, R.TEMPLATE), (input_end_mix, R.CATALYST)),
            (input_blunt,), source=duplex_reference)
    def clean_input(key, material, name, reference, *, kind=K.MOLECULAR, output_id=None, state=None):
        beads = g.input(key + '_beads', 'Guide-reference bead cleanup', K.SELECTION,
                        inferred=True, source=reference)
        kept = g.product(output_id or key + '_kept', name, kind, state=material.state if state is None else state, inferred=True)
        lost = g.product(key + '_removed', 'Excluded input-control workup fractions', K.WASTE)
        g.react(key, 'INFERRED — recover the retained input-control preparation', S.CLEANUP,
                ((material, R.TEMPLATE), (beads, R.SELECTION)), (kept, lost), source=reference)
        g.discard(lost, 'Outside the recovered preparation.')
        g.declare_reviewed_scope((beads.id, key), reference)
        return kept
    input_blunt = clean_input('input_blunt_cleanup', input_blunt, 'Recovered blunt-ended input cDNA',
                              duplex_reference)
    input_tail_mix = g.input('input_tail_mix', 'TruSeq reference A-tailing mix',
                             K.CATALYST, inferred=True, source=end_reference)
    input_insert = Construct(input_blunt.state.strands['top'].segs,
                             name='Retained input-control cDNA interval')
    input_tailed_view = dA_tailed_scene(EndPreparedDuplex(input_insert, overhang_inferred=True),
                                       label='INFERRED — input-control cDNA dA ends')
    input_tailed = g.product('input_tailed', 'Reference dA-tailed input cDNA',
                             K.MOLECULAR, state=input_tailed_view, inferred=True)
    g.react('input_tail', 'INFERRED — add 3′ dA to the input cDNA ends',
            S.TAILING, ((input_blunt, R.TEMPLATE), (input_tail_mix, R.CATALYST)),
            (input_tailed,), source=end_reference)
    input_adapter = g.input('input_adapter', 'Guide-reference input adapter with terminal dT',
                            K.ADAPTER, state=adapter_view, inferred=True, source=end_reference)
    input_ligase = g.input('input_ligase', 'Guide-reference input DNA ligase',
                           K.CATALYST, inferred=True, source=end_reference)
    input_ligated = g.product('input_ligated', 'Selected reference input adapter junction',
                               K.MOLECULAR, state=joined_reference(input_tailed.state),
                               inferred=True)
    g.react('input_ligate', 'INFERRED — attach the candidate adapters to input cDNA',
            S.LIGATION, ((input_tailed, R.TEMPLATE), (input_adapter, R.STRUCTURAL),
                         (input_ligase, R.CATALYST)), (input_ligated,), source=end_reference,
            geometry=AdapterLigationGeometry.known('cohesive', adapter_view, input_tailed.state,
                statement='Both vendor references support the dA/dT contact. Input study stock is unassigned.'))
    input_template = clean_input('input_ligation_cleanup', input_ligated, 'Recovered input PCR precursor',
                                 finishing_source)
    input_pcr_mix = g.input('input_pcr_mix', 'Guide-reference input PCR catalyst',
                            K.CATALYST, inferred=True, source=finishing_source)
    input_primers = g.input('input_primer_cocktail', 'One guide-reference input PCR Primer Cocktail',
                            K.MOLECULAR, inferred=True, source=finishing_source)
    input_forward = g.product('input_forward', 'Forward contribution in that cocktail', K.OLIGO)
    input_reverse = g.product('input_reverse', 'Reverse contribution in that cocktail', K.OLIGO)
    g.react('input_primer_inventory', 'Identify the two copresent input PCR primer roles',
            S.GENERIC, ((input_primers, R.TEMPLATE),), (input_forward, input_reverse),
            changes_molecule=False, source=finishing_source)
    input_library_view = truseq_library(
        input_template.state.strands['selected seal'].segs, 'g4rp_input',
        'INFERRED — TruSeq LT library from the input RNA')
    input_pcr_mixture = MolecularState(
        'Representative copies and possible original input-control molecules',
        tuple(input_library_view.rows()) + tuple(input_template.state.rows()),
    )
    input_amplified = g.product('input_amplified', 'Reference amplified input-control molecules',
                                K.MOLECULAR, state=input_pcr_mixture, inferred=True)
    g.react('input_library_prep', 'INFERRED — enrich the independent input-control library by PCR',
            S.PCR, ((input_template, R.TEMPLATE), (input_forward, R.STRUCTURAL),
                    (input_reverse, R.STRUCTURAL), (input_pcr_mix, R.CATALYST)), (input_amplified,),
            geometry=PCRGeometry.unavailable(input_template.state,
                reason='This reaction takes the independently recovered input-control ligation. '
                       'The guide establishes enrichment, while the control’s study primer '
                       'stock and positions remain unassigned.'),
            source=finishing_source)
    input_library = clean_input('input_final_cleanup', input_amplified, 'Untreated input-control sequencing library',
                                finishing_source, kind=K.LIBRARY, output_id='input_library', state=input_library_view)
    g.declare_reviewed_scope(('input_end_mix', 'input_end_repair'), duplex_reference)
    g.declare_reviewed_scope(('input_tail_mix', 'input_tail', 'input_adapter', 'input_ligase', 'input_ligate'),
                             end_reference)
    g.declare_reviewed_scope(('input_pcr_mix', 'input_primer_cocktail', 'input_primer_inventory', 'input_library_prep',
                              input_library.id), finishing_source)
    g.declare_reviewed_scope(('input_truseq_hexamers', 'input_truseq_prime', 'input_truseq_rt',
                              'input_truseq_first_strand'), first_reference)
    g.declare_reviewed_scope(('input_trizol', 'input_depletion', 'deplete_input_rna'), input_source)
    g.declare_reviewed_scope(('extract_input_rna', 'recover_input_rna'), input_workup)
    acquisition_source = 'Published PMC6226477 Methods, G4RP sequencing and analysis, line 148'
    instrument = g.input('sequencing_nextseq', 'Illumina NextSeq 500', K.CONDITION,
                         source=acquisition_source)
    for output in (library, input_library):
        submission = g.product(output.id + '_submitted', 'Source library supplied for paired-end acquisition',
                               K.LIBRARY, state=output.state)
        step = 'submit_' + output.id
        g.react(step, 'Submit library for NextSeq acquisition', S.GENERIC,
                ((output, R.TEMPLATE), (instrument, R.CONDITION)), (submission,),
                changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((step, submission.id), acquisition_source)
        archive = ('GSM3090943/SRR6973955 and GSM3090944/SRR6973956 are the two '
                   'untreated pull-downs.' if output is library else
                   'GSM3090949/SRR6973961 is the separately prepared untreated input.')
        g.sequence(submission, SequencingPlan(
            library=Construct(submission.state.strands['top'].segs, name='TruSeq LT library'),
            primers=tuple(sp.TRUSEQ[key] for key in ('R1', 'I1', 'R2')),
            acquired_roles=('Read 1', 'Read 2'),
            unassigned_roles=('Index 1 (i7)',),
            read_lengths={'Read 1': 75, 'Read 2': 75},
            limitation='The published Methods specify NextSeq 500 paired-end 2 × 75. '
                       f'{archive} NCBI SRA reports variable deposited mate lengths. The author GEO '
                       'extract protocols identify TruSeq RNA Library Prep for all three '
                       'samples. Kit edition, read-to-transcript strand assignment and '
                       'exact adapter, primer and index geometry remain open.'))
    g.declare_reviewed_scope((instrument.id,), acquisition_source)
    g.declare_reviewed_scope((
        'cells', 'formaldehyde', 'fixation_environment', 'crosslink', 'glycine',
        'quench_environment', 'quench', 'lysis_buffer', 'buffer_components', 'resuspend', 'sonication_settings', 'sonicate',
        'biotasq', 'probe_incubation', 'probe_binding', 'aliquot', 'beads', 'capture_conditions', 'capture', 'capture_wash_buffer', 'capture_wash', 'release_heat',
        'reverse_crosslink', 'trizol', 'trizol_reagent', 'trizol_chloroform', 'trizol_phase_spin', 'dnase', 'dnase_digest',
        'fragment_condition', 'fragment', 'ribozero', 'ribozero_hybridize', 'ribozero_beads',
        'ribodeplete', 'truseq',
        'library_prep', 'library',
    ), SOURCE)
    g.declare_reviewed_scope((
        'trizol_isopropanol', 'trizol_precipitate', 'trizol_ethanol', 'trizol_wash',
        'trizol_dry_conditions', 'trizol_dry', 'trizol_solvent', 'trizol_recovery',
    ), TRIZOL)
    g.add_source_item(SourceItem(
        'unreviewed_kit', 'Historical Ribo-Zero and TruSeq editions',
        'Published PMC6226477 Methods line 148 identifies thermal fragmentation followed '
        'by Ribo-Zero depletion and then TruSeq RNA Library Prep. The author extraction '
        'records for GSM3090943, GSM3090944 and GSM3090949 independently distinguish the '
        'pull-downs from the untreated input and name TruSeq RNA Library Prep for each. '
        'The Ribo-Zero variant, TruSeq edition and read-to-transcript strand assignment remain open.'))
    g.cover_source_item(SourceCoverage(
        'unreviewed_kit', 'modelled', 'library_submitted',
        reason='Reviewed 2026-12-20 under the standard-vendor-chemistry rule. The published Methods '
               '(PMC6226477 line 148) and all three GEO extract protocols name the Illumina TruSeq '
               'RNA Library Prep kit (non-stranded); its adapters, PCR cocktail roles and read and '
               'index primers are standard Illumina TruSeq LT chemistry drawn as inferred from '
               'Illumina Adapter Sequences v00. Ribo-Zero probes are removed, not library components. '
               'The non-stranded kit gives no read-to-transcript strand assignment; the sample index '
               'member is unassigned.'))
    return g


def validation_graph():
    assay_source = 'Published PMC6226477 Methods line 144 and Supplementary Table 4'
    g = ProtocolGraph('Independent G4RP HPRT1 quantification', authority=assay_source)
    assay_template = Scene()
    assay_template.strand('cDNA', [Segment('Source HPRT1 cDNA', '…', placeholder=True)])
    assay_input = g.input('validation_cdna', 'Independently prepared HPRT1 validation cDNA',
                          K.MOLECULAR, state=assay_template, primary=True, source=assay_source)
    assay_forward, assay_reverse = (
        g.input('validation_' + direction, 'HPRT1 ' + direction, K.OLIGO,
                state=Construct([Segment('HPRT1 ' + direction, bases)]), source=assay_source)
        for direction, bases in zip(('forward', 'reverse'), HPRT1_QPCR_PRIMERS)
    )
    assay_mix = g.input('validation_sybr', 'Source SYBR Green qPCR mix',
                        K.CATALYST, source=assay_source)
    product = Scene.duplex(
        [Segment('Unmapped HPRT1 amplicon interval', 'X' * 24, placeholder=True)],
        label='Representative analytical PCR duplex',
    )
    spent = g.product('validation_qpcr_result', 'Separate HPRT1 quantification reaction',
                      K.QC, state=product)
    signal = g.product('validation_hprt1_ct', 'HPRT1 Ct measurement', K.QC)
    g.react('measure_hprt1', 'Amplify and quantify the separate validation cDNA',
            S.PCR, ((assay_input, R.TEMPLATE), (assay_forward, R.STRUCTURAL),
                    (assay_reverse, R.STRUCTURAL), (assay_mix, R.CATALYST)), (spent, signal),
            geometry=PCRGeometry.unavailable(
                assay_input.state, reason='Table 4 establishes the HPRT1 primers, but the exact '
                                          'occupied cDNA spans remain unresolved.'),
            source=assay_source)
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'Independent validation experiment.'))
    g.mark_terminal(Terminal(signal.id, Disposition.QC, 'Analytical Ct readout.'))
    g.declare_reviewed_scope(('validation_cdna', 'validation_forward', 'validation_reverse',
                              'validation_sybr', 'measure_hprt1'), assay_source)
    return g


def render_page():
    from page import head, info
    from protocol_views import assemble_page, SequencingReadout, SourceRead

    graph = protocol_graph()
    graph.require_publishable()
    states = graph.materials
    start = states['tailed_cdna']
    route = Workflow(MolecularState('dA-tailed cDNA copied from the rRNA-depleted pull-down RNA',
                                    tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('truseq_pcr_template', 'Attach the TruSeq adapters',
         'INFERRED — the 3′ dT of the TruSeq adapter joins the cDNA 3′ dA. One sealed junction is shown.'),
        ('library_submitted', 'Amplify and recover the sequencing library',
         'INFERRED — enrichment PCR copies the full adapter arms, including P5, P7 and the sample index, '
         'onto both ends.'),
    ):
        output = states[key]
        route.react(action, output.state.rows(), name=output.label, note=note)

    def archive_table(endpoint):
        rows = ''.join(
            f'<tr><td><a href="https://www.ncbi.nlm.nih.gov/sra/{run}">{run}</a></td>'
            f'<td>{forward}</td><td>{reverse}</td></tr>'
            for run, forward, reverse in ARCHIVE_STATS[endpoint])
        return ('<p>NCBI SRA length mean ± standard deviation in bases for each mate.</p>'
                '<div class="tw"><table><tr><th>Run</th><th>Read 1</th><th>Read 2</th></tr>'
                + rows + '</table></div>')

    reads = (SourceRead('Read 1', 75, 'Transcript-derived sequence from one fragment end', 'include'),
             SourceRead('Read 2', 75, 'Mate from the opposite end, used with Read 1 for gene-level counting',
                        'include'))
    input_readout = SequencingReadout(
        'input_library_submitted', reads=reads,
        caption='INFERRED — TruSeq LT library from the separately prepared input RNA.')
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>The biotinylated G-quadruplex ligand BioTASQ captures RNA from formaldehyde-crosslinked '
        'MCF7 cells. In the untreated comparison, the two pull-down libraries and their separate input '
        'provide exon counts grouped by gene; their relative enrichment describes the recovered RNA '
        'population. Individual fold locations remain unresolved. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1038/s41467-018-07224-8">Yang et al. 2018, Nature Communications</a></p>',
        info('INFERRED — library adapters, PCR primers and sequencing primers are standard Illumina '
             'TruSeq LT chemistry from the TruSeq RNA Library Prep kit named in the Methods, drawn from '
             'Illumina adapter documentation. The kit is not strand-specific; the sample-index member '
             'is unassigned.'),
        '<h2>From the recovered pull-down RNA to the cDNA library</h2>',
        '<p>Captured RNA is released, extracted, fragmented, depleted of rRNA and copied into '
        'double-stranded cDNA with random hexamers (see the full preparation below). '
        'The open route follows one dA-tailed cDNA into the library.</p>',
        workflow_panel(route),
        '<details><summary>Full baseline pull-down preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library_submitted')),
        '</details>',
        '<details><summary>Baseline input-control preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'input_library_submitted')),
        info('The aliquot diagram tracks each material’s destination. Exact '
             'input-control timing and BioTASQ exposure are unassigned.'),
        '</details>',
        SequencingReadout(
            'library_submitted', reads=reads,
            caption='INFERRED — TruSeq LT library from the captured RNA, with read and index primer contacts.',
            note='NextSeq 500 paired-end 2 × 75. Read pairs are mapped to hg19 and counted per gene. '
                 'Index acquisition is not reported.'),
        '<details><summary>Input-control library readout</summary>',
        input_readout.render_library(graph), '</details>',
        '<details><summary>Deposited mate lengths</summary>',
        '<h3>Pull-down libraries</h3>', archive_table('library_submitted'),
        '<h3>Input-control library</h3>', archive_table('input_library_submitted'),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<details><summary>Independent RT-qPCR validation</summary>',
        workflow_panel(workflow_from_protocol_graph(validation_graph(), 'validation_qpcr_result'),
                       reference=True),
        '</details>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check
    c=Check();x=SelectedPartition(('foldedRNA','indirectRNA','backgroundDNA'),frozenset({'foldedRNA','indirectRNA'}))
    c('selected capture preserves molecular input identities across fractions',x.retained|x.flowthrough,frozenset(x.inputs))
    c('selected capture does not assert direct-G4-only specificity',x.retained,frozenset({'foldedRNA','indirectRNA'}))
    c('release retains unreleased material explicitly',x.recovered(frozenset({'foldedRNA'})),(frozenset({'foldedRNA'}),frozenset({'indirectRNA'})))
    try:x.recovered(frozenset({'inventedRNA'}));bad=False
    except ValueError:bad=True
    c('release cannot invent RNA identities',bad,True)
    g=protocol_graph()
    c('Actual formaldehyde and glycine are molecular contributors',(g.materials['formaldehyde'].kind,g.materials['glycine'].kind),(K.MOLECULAR,K.MOLECULAR))
    c('Source glycine has typed quenching operation',g.steps['quench'].kind,S.QUENCHING)
    c('Known G4RP co-components derive from one working buffer',all(g.producer_of(x).id=='buffer_components' for x in ('g4rp_kcl','g4rp_tris','g4rp_edta','g4rp_dtt','g4rp_np40','g4rp_rnase_inhibitor','g4rp_protease_inhibitors')),True)
    c('TRIZOL extraction reagent is not a selection matrix',(g.materials['trizol_reagent'].kind,g.steps['trizol'].inputs[1].role),(K.MOLECULAR,R.STRUCTURAL))
    c('Pull-down and input have separate sequencing endpoints',
      set(g.sequencing), {'library_submitted', 'input_library_submitted'})
    c('Conditional recovered library preserves the full common arm with the dT junction',
      ''.join(part.top for part in g.materials['library_submitted'].state.strands['top'].segs[1:3]),
      TRUSEQ_READ1)
    c('Selected route is publishable', g.publication_problems(), [])
    c.report()
if __name__=='__main__':selftest()
