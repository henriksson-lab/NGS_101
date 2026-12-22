"""MAZTER-seq: source-qualified cleavage events and library preparation.

The selected ACA event is not a population cleavage or methylation predictor.
Library oligo orders come from the publisher workbook cited in the STAR Methods.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from illumina import P7, TRUSEQ_READ2
import seqprimers
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SourceItem, SourceCoverage, SequencingPlan)

PAGE_FILE = 'mazter-seq.html'
SOURCE = ('Garcia-Campos et al. 2019, DOI10.1016/j.cell.2019.06.013; published '
          'Results p732 and STAR Methods pp e3–e4, institutional VOR PDF')
ORIGINAL = ('https://weizmann.elsevierpure.com/ws/portalfiles/portal/111306132/'
            'ss_Cell_DecipheringThe-m6ACode_PV2019.pdf')
PCR_CYCLES = 13
OLIGO_URL = 'https://ars.els-cdn.com/content/image/1-s2.0-S0092867419306762-mmc7.xlsx'
OLIGO_SOURCE = 'Publisher workbook mmc7, TableS6 worksheet, library preparation rows 2–6'
RT_GUIDE = 'https://www.thermofisher.com/TFS-Assets/LSG/manuals/superscriptIII_man.pdf'
ACA = 'ACA'
ARCHIVE = DepositedReadLayout('SRR8903048', (('Read 1', 42), ('Read 2', 42)),
                              'https://www.ebi.ac.uk/ena/browser/api/xml/SRR8903048')
RT_SOURCE = ('Cell STAR Methods, Library preparation and Invitrogen standalone '
             'SuperScript III 18080-093 instructions, First-Strand cDNA Synthesis')
RNA_ADAPTER_TAIL = 'AGAUCGGAAGAGCACACGUCU'
RT_PRIMER = 'AGACGTGTGCTCTTCCG'
DNA_ADAPTER = 'AGATCGGAAGAGCGTCGTGTAG'
PCR_F = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
IVT1 = ('GUCGGUCGCGUUCGUGCUUGCGCUUUGCUUCGGUCGCGUGGACAUCGUGCUUGCCGUUUUCGGGGUGC'
        'UUUUCGUGGUGCUUGCUCGC')  # mmc7 TableS6, IVT1 row
PCR_R = 'CAAGCAGAAGACGGCATACGAGATCCTGGTAGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'


def sequencing_primers(duplex):
    """INFERRED standard Illumina primers; each must pair over its full length."""
    roles = ('Read 1', 'Read 2')
    return tuple(replace(primer, min_anneal=len(primer.seq))
                 for primer in (*seqprimers.standard_primers(duplex, roles), seqprimers.TRUSEQ['I1']))


@dataclass(frozen=True)
class SelectedCut:
    """One caller-selected unmodified ACA scission, preserving every RNA base.

    Ends are deliberately unassigned. Unmodified ACA is not guaranteed to cleave,
    and non-ACA scission is not ruled out; the source discusses both limitations.
    """
    rna: str
    position: int
    first_a_methylated: bool = False

    def __post_init__(self):
        if not self.rna or set(self.rna) - set('ACGU'):
            raise ValueError('An explicit RNA substrate must use A/C/G/U')
        if not isinstance(self.position, int) or not 0 < self.position <= len(self.rna) - 3:
            raise ValueError('A selected internal ACA cut must leave both RNA fragments')
        if self.rna[self.position:self.position + 3] != 'ACA':
            raise ValueError('This selected-event model represents an ACA site only')
        if self.first_a_methylated:
            raise ValueError('Do not model a protected first-A m6A site as this susceptible event')

    @property
    def fragments(self):
        return self.rna[:self.position], self.rna[self.position:]


def selected_event_scene():
    """Symbolic source event; no study transcript or quantitatively complete digest."""
    scene = Scene()
    scene.strand('upstream', [Segment('RNA before selected ACA', '[upstream RNA]', placeholder=True)],
                 label='upstream RNA; new 3′ end chemistry unassigned')
    scene.strand('downstream', [Segment('recognition motif', ACA),
                               Segment('remaining RNA', '[downstream RNA]', placeholder=True)],
                 label='downstream RNA; new 5′ end chemistry unassigned')
    scene.strand('uncut', [Segment('uncut molecules', '[uncut RNA]', placeholder=True)],
                 label='uncut/protected RNA remains in the reaction mixture')
    scene.note('downstream', 'Selected cleavage lies immediately before ACA; all RNA bases are retained across the two fragments.')
    return tuple(scene.rows())


def single_strand_view(label, *regions, mod5='', mod3=''):
    view = Scene()
    view.strand(label, [Segment(region, f'[{region}]', placeholder=True)
                        for region in regions], mod5=mod5, mod3=mod3)
    return view


def single_strand_ligation(substrate, adapter):
    return AdapterLigationGeometry.known(
        "single-strand", substrate, adapter,
        statement="NEB M0437M joins a single-stranded 3′ hydroxyl acceptor to a 5′ phosphoryl donor. "
                  "The depicted successful class is inferred from the reported reaction. "
                  "The adapter donor phosphate is printed in the published oligo order.",
    )


def rna_adapter_prefix():
    return [Segment('3ILL 5′ variable DNA base', 'N', placeholder=True),
            Segment('3ILL variable RNA tract', 'N' * 9, placeholder=True)]


def first_strand_regions():
    upstream = RNA_ADAPTER_TAIL[:-len(RT_PRIMER)]
    return [Segment('Published rTd DNA primer', RT_PRIMER),
            Segment('Copied upstream adapter RNA', revcomp(upstream), inferred=True),
            Segment('Copied variable adapter tract', 'N' * 10, placeholder=True, inferred=True),
            Segment('Copied insert region', 'N' * 24, placeholder=True, inferred=True),
            Segment('Copied MazF-generated fragment boundary', revcomp(ACA), inferred=True)]


def rt_hybrid_view():
    """Pair the published DNA primer to the terminal interval of 3ILL."""
    rna_region = Segment('Selected RNA insert interval', 'N' * 24, placeholder=True)
    prefix = rna_adapter_prefix()
    contact = Segment('3ILL terminal RNA contact', RNA_ADAPTER_TAIL[-len(RT_PRIMER):])
    flank = Segment('3ILL RNA upstream of the contact', RNA_ADAPTER_TAIL[:-len(RT_PRIMER)])
    copied = first_strand_regions()
    view = Scene()
    view.strand('adapter-tagged RNA', [Segment('Selected downstream ACA boundary', ACA), rna_region,
                                     *prefix, flank, contact], mod3='C3 spacer')
    view.anneal('cDNA', copied, to='adapter-tagged RNA', pair=(copied[0].name, contact.name),
                label='INFERRED — representative first-strand extension')
    return view


def protocol_graph():
    g = ProtocolGraph('MAZTER-seq — published no-IP library branch', authority=SOURCE,
                      representation='published_instance')
    total = g.input('total_rna', 'Extracted total RNA; source-specific extraction is upstream of this route', K.MOLECULAR, primary=True)
    beads = g.input('polya_selection', 'Source oligo(dT) mRNA enrichment; small-input mRNA-DIRECT or large-input GenElute', K.SELECTION)
    rna = g.product('mrna', 'Poly(A)-selected RNA containing modification/sequence/structure-dependent populations', K.MOLECULAR)
    reject = g.product('polya_reject', 'Physical mRNA-selection reject and washes', K.WASTE)
    g.react('select_mrna', 'Select polyadenylated RNA using the source input-dependent kit', S.SELECTION,
            ((total, R.TEMPLATE), (beads, R.SELECTION)), (rna, reject))
    capture = Scene()
    capture_tail = Segment('Selected poly(A) RNA contact', 'A' * 25, inferred=True)
    capture_probe = Segment('Bead-tethered oligo(dT)25', 'T' * 25, inferred=True)
    capture.strand('mRNA', (Segment('Upstream RNA', 'XXXXXXXX', placeholder=True),
                            capture_tail), label='Selected RNA with sufficient poly(A)')
    capture.anneal('bead probe', (capture_probe,), to='mRNA',
                   pair=(capture_probe.name, capture_tail.name), label='61012 capture probe')
    g.annotate(DetailView(
        'select_mrna', 'INFERRED — mRNA-DIRECT capture on a selected poly(A) tail',
        'The cited 61012 product guide identifies bead-bound oligo(dT)25. '
        'This small-input reference requires a tail long enough for the shown contact. '
        'Sample-specific kit, tail length and capture occupancy remain unassigned.',
        state=capture,
    ))
    g.discard(reject, 'Physical selection fractions; no claim of perfect depletion')
    heat = g.input('heat', '70°C for 2 min, then ice; source 100 ng poly(A) RNA', K.CONDITION)
    denatured_view = Scene()
    denatured_view.strand('selected transcript', [
        Segment('RNA before selected ACA', '[upstream RNA]', placeholder=True),
        Segment('recognition motif', ACA),
        Segment('remaining RNA', '[downstream RNA]', placeholder=True),
    ], label='Representative RNA with an internal ACA')
    denatured = g.product('denatured', 'Heat-treated mRNA; subsequent structure and cleavage probabilities unassigned',
                           K.MOLECULAR, state=denatured_view, inferred=True)
    g.react('denature', 'Heat-denature before MazF', S.THERMAL_TREATMENT,
            ((rna, R.TEMPLATE), (heat, R.CONDITION)), (denatured,))
    digestion_source = 'Published MAZTER-seq STAR Methods, MazF digestion, p. e3'
    mazf = g.input('mazf', 'Takara 2415A MazF, 20 U', K.CATALYST, source=digestion_source)
    digestion_buffer = g.input('mazf_buffer', 'Source 5× digestion buffer', K.CONDITION,
                               source=digestion_source)
    dmso = g.input('mazf_dmso', 'Source DMSO supplement', K.CONDITION, source=digestion_source)
    inhibitor = g.input('mazf_rnase_inhibitor', 'Source NEB M0314L RNase inhibitor', K.CONDITION,
                        source=digestion_source)
    digest = g.product('digest', 'Cleaved plus uncut/protected RNA population', K.MOLECULAR,
                       state=selected_event_scene())
    g.react('cleave', '37°C for 30 min; one ACA event shown, not a complete digest prediction', S.DIGESTION,
            ((denatured, R.TEMPLATE), (mazf, R.CATALYST), (digestion_buffer, R.CONDITION),
             (dmso, R.CONDITION), (inhibitor, R.CONDITION)), (digest,), source=digestion_source)
    g.declare_reviewed_scope((digestion_buffer.id, dmso.id, inhibitor.id), digestion_source)

    def cleanup(identifier, template, label):
        retained = g.product(identifier, label, K.MOLECULAR, state=template.state,
                             chemical_state=template.chemical_state, inferred=template.inferred)
        waste = g.product(identifier + '_waste', 'Physical purification supernatant and washes', K.WASTE)
        g.react(identifier + '_cleanup', 'Source MyOne SILANE/RLT/ethanol purification', S.CLEANUP,
                ((template, R.TEMPLATE),), (retained, waste))
        g.discard(waste, 'Physical cleanup; exact population recovery not predicted')
        return retained

    silane_source = SOURCE + '; RNA cleanup in MazF digestion and RNA barcoding'
    silane = g.input('rna_silane_beads', 'MyOne SILANE Dynabeads for RNA cleanup',
                     K.SELECTION, source=silane_source)
    wash = g.input('rna_silane_wash', '80% ethanol for two washes', K.CONDITION,
                   source=silane_source)
    water = g.input('rna_silane_eluent', 'Water for RNA elution', K.CONDITION,
                    source=silane_source)
    g.declare_reviewed_scope((silane.id, wash.id, water.id), silane_source)

    def cleanup_rna(identifier, template, label, ethanol_volumes):
        def retained(suffix, description):
            return g.product(identifier + suffix, description, K.MOLECULAR,
                             state=template.state, chemical_state=template.chemical_state,
                             inferred=template.inferred)

        binding = g.input(identifier + '_binding_solution',
                          f'Buffer RLT and ethanol for this RNA capture (3 and {ethanol_volumes} sample volumes)',
                          K.CONDITION, source=silane_source)
        bound = retained('_bound', 'RNA associated with the cleared SILANE beads')
        supernatant = g.product(identifier + '_supernatant', 'Removed binding supernatant', K.WASTE)
        g.react(identifier + '_capture', 'Recover RNA on SILANE beads and remove the supernatant',
                S.SELECTION, ((template, R.TEMPLATE), (silane, R.SELECTION), (binding, R.CONDITION)),
                (bound, supernatant), changes_molecule=False, source=silane_source)
        g.discard(supernatant, 'Separated liquid fraction after capture.')
        washed = retained('_washed', 'RNA retained on washed SILANE beads')
        wash_waste = g.product(identifier + '_wash_waste', 'Separated ethanol washes', K.WASTE)
        g.react(identifier + '_wash', 'Wash the captured RNA twice with ethanol',
                S.CLEANUP, ((bound, R.TEMPLATE), (wash, R.CONDITION)),
                (washed, wash_waste), changes_molecule=False, source=silane_source)
        g.discard(wash_waste, 'Separated wash solutions.')
        eluate = retained('', label)
        spent = g.product(identifier + '_spent', 'SILANE beads after water elution', K.WASTE)
        g.react(identifier + '_cleanup', 'Recover RNA in the aqueous eluate',
                S.EXTRACTION, ((washed, R.TEMPLATE), (water, R.CONDITION)),
                (eluate, spent), changes_molecule=False, source=silane_source)
        g.discard(spent, 'Separated solid phase after elution.')
        g.declare_reviewed_scope((binding.id, identifier + '_capture', identifier + '_wash'),
                                 silane_source)
        return eluate

    clean_rna = cleanup_rna('clean_rna', digest, 'Purified RNA including both fragments and uncut molecules', '1')
    repair_source = 'Published STAR Methods, RNA barcoding, p. e3'
    phosphatase = g.input('repair_fastap', 'FastAP thermosensitive alkaline phosphatase',
                          K.CATALYST, source=repair_source)
    kinase = g.input('repair_pnk', 'T4 polynucleotide kinase',
                     K.CATALYST, source=repair_source)
    dnase = g.input('repair_dnase', 'Turbo DNase',
                    K.CATALYST, source=repair_source)
    repair_buffer = g.input('repair_buffer', 'FastAP and T4 PNK buffers in the same reaction',
                            K.CONDITION, source=repair_source)
    repaired = g.product('repaired', 'Dephosphorylated RNA with a selected 3′ hydroxyl acceptor; other termini unassigned',
                         K.MOLECULAR, state=single_strand_view('repaired RNA', 'selected RNA fragment', mod3='OH'),
                         chemical_state={'selected_three_prime': 'OH', 'five_prime': 'unassigned'})
    repaired.state.ligation_end('repaired RNA', 'selected RNA fragment', kind='single-strand',
                                polarity='3-prime', owner='substrate')
    g.react('repair', 'End-repair RNA to expose a selected 3′ acceptor before ligation', S.END_REPAIR,
            ((clean_rna, R.TEMPLATE), (phosphatase, R.CATALYST), (kinase, R.CATALYST),
             (dnase, R.CATALYST), (repair_buffer, R.CONDITION)), (repaired,),
            source=repair_source)
    g.declare_reviewed_scope((phosphatase.id, kinase.id, dnase.id, repair_buffer.id), repair_source)
    repaired = cleanup_rna('repair_clean', repaired, 'Purified end-repaired RNA', '1')
    rna_adapter = Scene()
    rna_adapter.strand('3ILL stock', [*rna_adapter_prefix(), Segment('3ILL fixed RNA', RNA_ADAPTER_TAIL)],
                       mod5='P', mod3='C3 spacer')
    rna_adapter.ligation_end('3ILL stock', '3ILL 5′ variable DNA base', kind='single-strand',
                            polarity='5-prime', owner='adapter')
    adapter = g.input('rna_adapter', 'Published 3ILL mixed DNA/RNA adapter',
                      K.ADAPTER, state=rna_adapter, source=OLIGO_SOURCE)
    preligation_heat = g.input('preligation_heat', 'RNA plus 3iLL: 70°C for 2 min, then snap-cool on ice', K.CONDITION)
    heated_rna = g.product('preligation_rna', 'Heat-treated RNA in the adapter-containing mixture; no isolation or binding geometry asserted', K.MOLECULAR, state=repaired.state)
    heated_adapter = g.product('preligation_adapter', 'Heat-treated 3iLL in the same mixture; no isolation or binding geometry asserted', K.ADAPTER, state=adapter.state)
    g.react('preligation_denature', 'Heat and snap-cool RNA together with its adapter before adding ligase', S.THERMAL_TREATMENT,
            ((repaired, R.TEMPLATE), (adapter, R.STRUCTURAL), (preligation_heat, R.CONDITION)),
            (heated_rna, heated_adapter))
    ligase = g.input('rna_ligase', 'T4 RNA ligase 1, NEB M0437M', K.CATALYST)
    tagged_view = Scene()
    tagged_view.strand('Selected 3ILL-tagged RNA', [
        Segment('Selected downstream ACA boundary', ACA),
        Segment('Selected RNA fragment', 'N' * 24, placeholder=True),
        *rna_adapter_prefix(), Segment('3ILL fixed RNA', RNA_ADAPTER_TAIL),
    ], mod3='C3 spacer')
    tagged_view.junction('Selected 3ILL-tagged RNA', 'Selected RNA fragment',
                         '3ILL 5′ variable DNA base', 'RNA 3′ end to 3ILL 5′ end')
    tagged = g.product('rna_tagged', 'RNA ligated at its 3′ end to source 3iLL adapter; possible unligated populations unquantified',
                       K.MOLECULAR, state=tagged_view, inferred=True)
    g.react('rna_ligation', 'INFERRED — attach 3iLL to a selected repaired RNA 3′ end, 23°C for 75 min', S.LIGATION,
            ((heated_rna, R.TEMPLATE), (heated_adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (tagged,),
            geometry=single_strand_ligation(heated_rna.state, heated_adapter.state))
    tagged = cleanup_rna('rna_ligation_clean', tagged, 'Purified adapter-ligated RNA population', '0.85')
    others = g.input('other_barcoded_rna', 'Corresponding source adapter-ligated samples for pooling; exact barcode membership unassigned', K.MOLECULAR)
    pooled = g.product('pooled_rna', 'Pooled source barcoded RNA, no-IP branch',
                       K.MOLECULAR, state=tagged.state, inferred=tagged.inferred)
    g.react('pool', 'Pool ligated RNA; proceed directly to library preparation for no-IP route', S.POOL,
            ((tagged, R.TEMPLATE), (others, R.TEMPLATE)), (pooled,), changes_molecule=False,
            source=SOURCE)
    primer = g.input('rt_primer', 'Published rTd cDNA primer', K.OLIGO,
                     state=Construct([Segment('rTd', RT_PRIMER)]), source=OLIGO_SOURCE)
    rt = g.input('rt', 'SuperScript III, 50°C for 1 h; omit heat inactivation',
                 K.CATALYST, source=RT_SOURCE)
    rt_bases = g.input('rt_nucleotides', 'dNTPs from the cited first-strand procedure',
                       K.MOLECULAR, source=RT_SOURCE)
    rt_conditions = g.input('rt_buffer', 'First-strand buffer, DTT and RNase inhibitor from the cited procedure',
                            K.CONDITION, source=RT_SOURCE)
    hybrid = g.product('hybrid', 'RNA/cDNA hybrids plus residual primers; full geometry unassembled',
                       K.MOLECULAR, state=rt_hybrid_view(), inferred=True)
    g.react('reverse_transcribe', 'Adapter-primed reverse transcription; preserve RNA/cDNA hybrid', S.REVERSE_TRANSCRIPTION,
            ((pooled, R.TEMPLATE), (primer, R.STRUCTURAL), (rt, R.CATALYST),
             (rt_bases, R.NUCLEOTIDES), (rt_conditions, R.CONDITION)),
            (hybrid,), source=RT_SOURCE)
    g.declare_reviewed_scope((rt_bases.id, rt_conditions.id), RT_SOURCE)
    exosap = g.input('exosap', 'ExoSAP-IT, 37°C for 12 min', K.CATALYST)
    treated = g.product('primer_digested', 'RNA/cDNA hybrid plus primer-digestion products; no physical debris removal yet',
                        K.MOLECULAR, state=hybrid.state)
    g.react('digest_primers', 'Digest remaining primers without heat denaturation', S.DIGESTION,
            ((hybrid, R.TEMPLATE), (exosap, R.CATALYST)), (treated,))
    edta = g.input('edta_stop', 'EDTA for the ExoSAP stop', K.CONDITION)
    stopped = g.product('stopped_primer_digest', 'Primer digest after EDTA addition',
                        K.MOLECULAR, state=treated.state)
    g.react('stop_primer_digest', 'Stop ExoSAP activity with EDTA', S.GENERIC,
            ((treated, R.TEMPLATE), (edta, R.CONDITION)), (stopped,), changes_molecule=False)
    alkali = g.input('alkali', 'Source NaOH, 70°C for 12 min', K.CONDITION)
    cDNA_view = Scene()
    cDNA_view.strand('Selected cDNA', first_strand_regions(), mod3='OH')
    cDNA_view.ligation_end('Selected cDNA', 'Copied MazF-generated fragment boundary', kind='single-strand',
                           polarity='3-prime', owner='substrate')
    hydrolysed = g.product('hydrolysed', 'Single-stranded cDNA plus hydrolysed RNA and primer-derived products',
                           K.MOLECULAR, state=cDNA_view)
    g.react('remove_rna', 'Hydrolyse RNA in the stopped primer digest', S.CHEMICAL_CONVERSION,
            ((stopped, R.TEMPLATE), (alkali, R.CONDITION)), (hydrolysed,))
    acid = g.input('hcl_neutralization', 'HCl for neutralization', K.CONDITION)
    neutralized = g.product('neutralized_cdna', 'Neutralized cDNA mixture with hydrolysis products',
                            K.MOLECULAR, state=hydrolysed.state)
    g.react('neutralize_cdna', 'Neutralize the RNA hydrolysate with HCl', S.GENERIC,
            ((hydrolysed, R.TEMPLATE), (acid, R.CONDITION)), (neutralized,), changes_molecule=False)
    cdna = cleanup('clean_cdna', neutralized, 'Purified single-stranded cDNA')
    dna_adapter_view = Scene()
    dna_adapter_view.strand('5ILL stock', [Segment('5ILL DNA', DNA_ADAPTER)],
                            mod5='P', mod3='ddC')
    dna_adapter_view.ligation_end('5ILL stock', '5ILL DNA', kind='single-strand',
                                 polarity='5-prime', owner='adapter')
    dna_adapter = g.input('dna_adapter', 'Published 5ILL DNA adapter (5iLL-22 in Methods)',
                          K.ADAPTER, state=dna_adapter_view, source=OLIGO_SOURCE)
    ligation_source = SOURCE + ' STAR Methods, Library preparation.'
    cdna_ligase = g.input('cdna_ligase', 'T4 RNA Ligase 1 (NEB M0437M)',
                          K.CATALYST, source=ligation_source)
    cdna_atp = g.input('cdna_ligation_atp', '1 mM ATP cofactor', K.CONDITION, source=ligation_source)
    cdna_conditions = g.input('cdna_ligation_conditions', '4% DMSO and 21% PEG8000',
                              K.CONDITION, source=ligation_source)
    adapted_construct = Construct([*first_strand_regions(), Segment('5ILL DNA', DNA_ADAPTER)],
                                  name='Selected dual-adapter cDNA')
    adapted_view = Scene()
    adapted_view.strand('Selected dual-adapter cDNA', list(adapted_construct), mod3='ddC')
    adapted_view.junction('Selected dual-adapter cDNA', 'Copied MazF-generated fragment boundary',
                          '5ILL DNA', 'Source-described cDNA-to-adapter attachment')
    adapted = g.product('adapted_cdna', 'Representative cDNA with the second adapter at its 3′ end',
                        K.MOLECULAR, state=adapted_view, chemical_state=adapted_construct, inferred=True)
    g.react('cdna_ligation', 'INFERRED — attach 5iLL-22 to a selected cDNA 3′ end, 23°C for 3 h', S.LIGATION,
            ((cdna, R.TEMPLATE), (dna_adapter, R.STRUCTURAL), (cdna_ligase, R.CATALYST),
             (cdna_atp, R.CONDITION), (cdna_conditions, R.CONDITION)), (adapted,),
            geometry=single_strand_ligation(cdna.state, dna_adapter.state), source=ligation_source)
    g.declare_reviewed_scope((cdna_atp.id, cdna_conditions.id), ligation_source)
    adapted = cleanup('adapted_clean', adapted, 'Purified dual-adapter cDNA population')
    forward = g.input('pcr_f', 'Published library PCR primer F', K.OLIGO,
                      state=Construct([Segment('PCR F', PCR_F)]), source=OLIGO_SOURCE)
    if not (PCR_R.startswith(P7) and PCR_R.endswith(TRUSEQ_READ2)):
        raise ValueError('The published PCR R must bound the internal index-like interval')
    reference_index = PCR_R[len(P7):-len(TRUSEQ_READ2)]
    reverse = g.input('pcr_r', 'Published library PCR primer R', K.OLIGO,
                      state=Construct((
                          Segment('PCR R outer P7', P7),
                          Segment('PCR R internal index-like interval', reference_index, inferred=True,
                                  feature=feature('mazter.pcr_r_example_index', 'sample_index', 'fixed'),
                                  note='Internal interval in the published oligo. Sample identity and acquisition remain unassigned.'),
                          Segment('PCR R priming region', TRUSEQ_READ2),
                      )), source=OLIGO_SOURCE)
    kapa = g.input('kapa', 'KAPA HiFi HotStart ReadyMix KK2601', K.CATALYST)
    f_copy = PrimerExtension(adapted_construct, forward.state, len(DNA_ADAPTER),
                             'PCR F pairs to the published 5ILL adapter body on the cDNA.',
                             template_mod3='ddC')
    f_strand = f_copy.product('First copy from PCR F')
    r_copy = PrimerExtension(f_strand, reverse.state, len(RNA_ADAPTER_TAIL),
                             'PCR R pairs across the reciprocal copy of rTd and the adjoining four bases.')
    r_strand = r_copy.product('Second copy from PCR R')
    full_f = PrimerExtension(r_strand, forward.state, len(PCR_F),
                             'The full PCR F order now pairs to its copied complement.')
    full_f_strand = full_f.product('Reciprocal full PCR F daughter')
    if full_f_strand.top().upper() != revcomp(r_strand.top()).upper():
        raise ValueError('The complementary PCR daughter must reproduce the selected duplex')

    daughter_template = adapted
    for key, oligo, geometry, strand in (
        ('pcr_f_copy', forward, f_copy, f_strand),
        ('pcr_r_copy', reverse, r_copy, r_strand),
    ):
        view = Scene()
        view.strand(strand.name, list(strand))
        daughter = g.product(key + '_strand', strand.name, K.MOLECULAR, state=view,
                             chemical_state=strand, inferred=True)
        g.react(key, 'INFERRED — within library PCR, ' + geometry.statement, S.EXTENSION,
                ((daughter_template, R.TEMPLATE), (oligo, R.STRUCTURAL),
                 (kapa, R.CATALYST)), (daughter,), geometry=geometry, source=OLIGO_SOURCE)
        daughter_template = daughter

    duplex_view = Scene.duplex(list(full_f_strand), label='Selected primer-bounded duplex')
    seed = g.product('pcr_seed', 'Selected duplex after reciprocal primer extension',
                     K.MOLECULAR, state=duplex_view, chemical_state=full_f_strand, inferred=True)
    g.react('pcr_reciprocal_copy', 'INFERRED — within library PCR, copy the reciprocal strand',
            S.EXTENSION, ((daughter_template, R.TEMPLATE), (forward, R.STRUCTURAL), (kapa, R.CATALYST)),
            (seed,), geometry=full_f, source=OLIGO_SOURCE)
    amplified = g.product('amplified', 'Amplified library with representative primer-bounded duplex',
                          K.MOLECULAR, state=duplex_view, chemical_state=seed.chemical_state,
                          inferred=True)
    g.react('pcr', f'INFERRED — amplify descendants within the same {PCR_CYCLES}-cycle library PCR',
            S.PCR, ((seed, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (kapa, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.exact(
                seed.chemical_state, PCRPrimer('PCR F', PCR_F, len(PCR_F)),
                PCRPrimer('PCR R', PCR_R, len(PCR_R)),
                statement='Both full primer orders pair inward on the inferred primer-bounded descendant.',
            ))
    cleaned = g.product('cleaned_library', 'AMPure XP-purified source library', K.LIBRARY,
                        state=amplified.state, chemical_state=amplified.chemical_state, inferred=True)
    pcr_waste = g.product('pcr_waste', 'Physical AMPure supernatant and washes', K.WASTE)
    finishing_source = 'Garcia-Campos et al., STAR Methods, MAZTER-seq library preparation, p. e4'
    beads = g.input('final_ampure', 'AMPure XP beads, Agencourt A63881',
                    K.SELECTION, source=finishing_source)
    g.react('final_cleanup', 'AMPure XP cleanup',
            S.CLEANUP, ((amplified, R.TEMPLATE), (beads, R.SELECTION)), (cleaned, pcr_waste),
            source=finishing_source)
    g.discard(pcr_waste, 'Physical cleanup fractions.')
    qubit = g.product('qubit', 'Qubit concentration-measurement aliquot', K.QC,
                      state=cleaned.state, chemical_state=cleaned.chemical_state, inferred=True)
    tape = g.product('tapestation', 'TapeStation size-measurement aliquot', K.QC,
                     state=cleaned.state, chemical_state=cleaned.chemical_state, inferred=True)
    library = g.product('library', 'Library allocation for NextSeq 500', K.LIBRARY,
                        state=cleaned.state, chemical_state=cleaned.chemical_state, inferred=True)
    g.react('allocate_qc', 'Allocate cleaned library for QC and sequencing', S.SPLIT,
            ((cleaned, R.TEMPLATE),), (qubit, tape, library),
            changes_molecule=False, source=finishing_source)
    qubit_instrument = g.input('qubit_instrument', 'Qubit fluorometer', K.CONDITION,
                               source=finishing_source)
    tape_instrument = g.input('tapestation_instrument', 'Agilent TapeStation', K.CONDITION,
                              source=finishing_source)
    measured = g.product('qubit_measured', 'Assayed Qubit material', K.QC,
                         state=qubit.state, chemical_state=qubit.chemical_state)
    sized = g.product('tapestation_measured', 'Assayed TapeStation material', K.QC,
                      state=tape.state, chemical_state=tape.chemical_state)
    concentration = g.product('qubit_concentration', 'Measured library concentration',
                              K.CONDITION)
    distribution = g.product('tapestation_distribution', 'Measured library size distribution',
                             K.CONDITION)
    g.react('measure_library_concentration', 'Quantify the analytical library aliquot',
            S.GENERIC, ((qubit, R.TEMPLATE), (qubit_instrument, R.CONDITION)), (measured, concentration),
            changes_molecule=False, source=finishing_source)
    g.react('measure_library_size', 'Measure the analytical library size distribution',
            S.GENERIC, ((tape, R.TEMPLATE), (tape_instrument, R.CONDITION)), (sized, distribution),
            changes_molecule=False, source=finishing_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analyzed material stays outside sequencing.'))
    g.mark_terminal(Terminal(sized.id, Disposition.QC, 'Sizing result has no stated production threshold.'))
    g.mark_terminal(Terminal(concentration.id, Disposition.UNRESOLVED,
                             'No loading calculation is stated.'))
    g.mark_terminal(Terminal(distribution.id, Disposition.UNRESOLVED,
                             'No library acceptance threshold is stated.'))
    nextseq = g.input('nextseq', 'Illumina NextSeq 500', K.CONDITION, source=finishing_source)
    loaded = g.product('submitted_library', 'Purified MAZTER-seq library submitted for sequencing',
                       K.LIBRARY, state=library.state, chemical_state=library.chemical_state, inferred=True)
    g.react('submit_library', 'Submit the reserved library to the NextSeq 500',
            S.GENERIC, ((library, R.TEMPLATE), (nextseq, R.CONDITION)), (loaded,),
            changes_molecule=False, source=finishing_source)
    g.declare_reviewed_scope(('qubit_instrument', 'tapestation_instrument', 'measure_library_concentration',
                              'measure_library_size', 'nextseq', 'submit_library', loaded.id), finishing_source)
    g.sequence(loaded, SequencingPlan(
        library=loaded.chemical_state, primers=sequencing_primers(loaded.chemical_state),
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=(seqprimers.TRUSEQ['I1'].role,),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=(ARCHIVE,),
        limitation='INFERRED — the published PCR F and PCR R orders are the standard TruSeq '
                   'universal and indexed P7 primers. On the NextSeq 500 the standard Illumina '
                   'Read 1, Read 2 and Index 1 primers therefore pair across their full lengths '
                   'on the amplified duplex. Instrument cycle counts are not published; ENA '
                   'SRR8903048 stores two 42-base application reads and no index read. Index 1 '
                   'acquisition and the sample assignment of the PCR R index interval remain open.'))
    g.declare_reviewed_scope(('total_rna', 'polya_selection', 'select_mrna', 'heat', 'denature',
                             'mazf', 'cleave', 'clean_rna_cleanup', 'repair',
                             'repair_clean_cleanup', 'rna_adapter', 'preligation_heat', 'preligation_denature', 'rna_ligase', 'rna_ligation',
                             'rna_ligation_clean_cleanup', 'other_barcoded_rna', 'pool',
                             'rt_primer', 'rt', 'reverse_transcribe', 'exosap', 'digest_primers',
                             'edta_stop', 'stop_primer_digest', 'alkali', 'remove_rna',
                             'hcl_neutralization', 'neutralize_cdna', 'clean_cdna_cleanup', 'dna_adapter',
                             'cdna_ligase', 'cdna_ligation', 'adapted_clean_cleanup',
                             'pcr_f', 'pcr_r', 'kapa', 'pcr_f_copy', 'pcr_r_copy', 'pcr_reciprocal_copy', 'pcr', 'final_cleanup', 'final_ampure',
                             'allocate_qc', 'library'), SOURCE)
    g.add_source_item(SourceItem(
        'sequencing_geometry', 'Study-specific sequencing entry and acquisition',
        'STAR Methods Library preparation and Table S7 establish the PCR primer stocks, '
        'library cleanup and NextSeq 500 endpoint. STAR Methods Read Alignment defines '
        'coverage using aligned mate boundaries. In SRR8903048, 42 bases per mate describe '
        'deposited application reads. The compatible reference contacts on the selected PCR '
        'product support a reference readout with actual stocks, cycle recipe and index acquisition open.'))
    g.cover_source_item(SourceCoverage(
        'sequencing_geometry', 'modelled', loaded.id,
        'Reviewed 2026-12-20: STAR Methods Library preparation (e3–e4) and the mmc7 Library '
        'Preparation rows show that PCR F and PCR R are standard TruSeq universal and indexed '
        'P7 primers, and the library was sequenced on a NextSeq 500. Under the standard vendor '
        'chemistry rule the standard Illumina Read 1, Read 2 and Index 1 primers are drawn as '
        'inferred. The archive fixes stored read lengths; cycles and Index 1 acquisition stay '
        'declared as open on the sequencing plan.'))
    return g


def bias_control_panel():
    """Show one selected ACA event on the separate published bias-control RNA."""
    left = [Segment('Published 5′ flank', 'CAAAAGGAAGGUGGAAAAGA'),
            Segment('Variable upstream bases', 'NNNN', placeholder=True)]
    flank = 'AAAAGCAAAAUGACUUGCUAGAUCUUGGC'
    primer = 'CACGACGCTCTTCCGATCTCGGCCAAGATCTAGCAAGTCA'
    flank_dna = flank.replace('U', 'T')
    contact = next((flank[-length:] for length in range(len(flank), 0, -1)
                    if primer.endswith(revcomp(flank_dna[-length:]))), '')
    if not contact:
        raise ValueError('The published bias-control primer must match the RNA 3′ flank')
    rna_site = Segment('RNA primer contact', contact)
    primer_site = Segment('Primer 3′ pairing interval', primer[-len(contact):])
    right = [Segment('ACA', 'ACA'),
             Segment('Variable downstream bases', 'NNNN', placeholder=True),
             Segment('Published 3′ flank outside contact', flank[:-len(contact)]), rna_site]
    intact = Scene()
    intact.strand('synthetic RNA', left + right)
    cut = Scene()
    cut.strand('5′ fragment', left, label='5′ fragment with unresolved new 3′ end')
    cut.strand('3′ fragment', right, label='3′ fragment with unresolved new 5′ end')
    workflow = Workflow(MolecularState('Published sequence-bias substrate', tuple(intact.rows())),
                        track_graph=False)
    workflow.react('Selected cleavage before the fixed ACA', cut.rows(),
                   name='One possible pair of RNA fragments',
                   note='This in vitro control is a separate experiment. Variable positions '
                        'retain the printed N symbols. Other products and uncut RNA are possible.')
    primed = Scene()
    primed.strand('5′ fragment', left, label='Other selected cleavage fragment')
    primed.strand('3′ fragment', right)
    primed.anneal('RT primer', [Segment('Primer 5′ tail', primer[:-len(contact)]), primer_site],
                  to='3′ fragment', pair=(primer_site.name, rna_site.name))
    workflow.react('INFERRED — RT primer binding on the selected 3′ fragment', primed.rows(),
                   name='Bias-control RNA with its published RT primer',
                   note='The fixed RNA flank and the primer order define the local contact. '
                        'Occupancy and extension extent remain open.')
    return workflow_panel(workflow, caption='Synthetic RNA from the published sequence-bias control')


def render_page():
    from protocol_views import AnnotationSlot, SequencingReadout, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    duplex = graph.materials['submitted_library'].chemical_state
    plan = graph.sequencing['submitted_library']
    roles = plan.acquired_roles
    read1_site, read2_site = (seqprimers.locate(duplex, primer) for primer in plan.primers[:2])
    read1_region = next(part for part in duplex if part.name == read1_site.reads_from)
    read2_region = next(part for part in duplex if part.name == read2_site.reads_from)
    if ('Copied MazF-generated fragment boundary' not in read1_region.name or
            'Copied variable adapter tract' not in read2_region.name):
        raise ValueError('Reference read contacts must lead into the selected insert and 3ILL tract')
    read_reference = seqprimers.section(
        duplex, plan.primers, heading='INFERRED — standard TruSeq read primer contacts',
        intro=('These standard Illumina primers pair across their full lengths on the '
               'selected PCR duplex. Read 1 begins at the modeled ACA '
               f'boundary. Read 2 first traverses the {len(read2_region)}-base variable '
               '3ILL tract before reaching the insert in the opposite direction. '
               'The Index 1 primer pairs on the PCR R arm next to its internal index interval. '
               'Instrument cycles and index acquisition are not published.'),
        required_roles=roles, show_read_content=False,
    )
    qc_panels = ''.join(
        workflow_panel(workflow_from_protocol_graph(
            graph, endpoint, stop_steps=frozenset({'allocate_qc'})))
        for endpoint in ('qubit_measured', 'tapestation_measured'))
    start = graph.materials['denatured']
    retained = Workflow(MolecularState('Selected denatured RNA with an ACA site', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('digest', 'Create RNA fragment ends at susceptible ACA sites',
         'The selected downstream fragment begins with ACA. Cleavage also depends on local sequence and '
         'structure, so protected or uncut RNA can remain.'),
        ('rna_tagged', 'Attach the 3ILL adapter to the selected RNA',
         'The illustrated ligation retains the RNA fragment’s ACA boundary and adds a variable adapter tract and an RT-primer site.'),
        ('hybrid', 'Copy the RNA and its adapter into cDNA',
         'The published rTd primer copies from the 3ILL end. The selected full-length extension preserves '
         'the complement of the ACA boundary at its distal end.'),
        ('adapted_cdna', 'Attach the second sequencing arm',
         'After RNA hydrolysis, the selected cDNA receives the 5ILL adapter at its 3′ end.'),
        ('submitted_library', 'Amplify and recover the paired-end library',
         'PCR F adds P5 and the Read 1 site; PCR R adds the Read 2 site, an index interval and P7. '
         'The selected duplex keeps the ACA boundary.'),
    ):
        state = graph.materials[key].state
        retained.react(title, state if isinstance(state, tuple) else state.rows(), name=title, note=caption)
    return assemble_page(graph, (
        head('MAZTER-seq'), '<main class="wrap" data-protocol-complete="true"><h1>MAZTER-seq</h1>',
        '<p>MAZTER-seq measures RNA cleavage at ACA sites to infer methylation context. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info(f'<a href="https://doi.org/10.1016/j.cell.2019.06.013">Garcia-Campos et al. (2019)</a>. '
             f'Library oligos follow the published <a href="{OLIGO_URL}">mmc7 workbook</a>. '
             'The sequencing primers are INFERRED standard Illumina TruSeq primers for the NextSeq 500.'),
        '<h2>From the selected RNA cleavage to the paired-end library</h2>',
        workflow_panel(retained),
        '<details><summary>Full retained no-IP preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')), '</details>',
        '<details><summary>Poly(A) capture contact</summary>', AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            'submitted_library',
            caption='INFERRED — selected MAZTER-seq duplex with standard TruSeq primer contacts',
            note=('Read 1 starts at the copied ACA boundary of the selected fragment. Read 2 first '
                  'reads the variable 3ILL tract and then the insert from the opposite end. The '
                  'analysis compares fragment ends at each ACA site with coverage across that site; '
                  'reduced cleavage can support methylation inference, with sequence and structure '
                  'also affecting cleavage. Index 1 acquisition is not reported.'),
        ),
        '<details><summary>Primer-site positions and matched archive</summary>',
        read_reference, deposited_read_layouts(plan), '</details>',
        '<details><summary>Independent library quality and sequence-bias controls</summary>',
        qc_panels, bias_control_panel(),
        info('Published discrepancy: the STAR Methods describe the IVT1 and IVT2 calibration RNAs '
             'as 103 nt, whereas the Results call them 88 nt and the printed mmc7 orders are each '
             f'{len(IVT1)} nt. The calibration experiment is not modelled here, so no length is used.'),
        '</details>',
        '<p class="research-notes"><a href="01_mazter-seq.html">Research notes</a></p>',
        '</main>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    c = Check()
    cut = SelectedCut('GGGACAUU', 3)
    c('selected internal cut preserves RNA order and begins downstream with ACA',
      (''.join(cut.fragments), cut.fragments[1]), (cut.rna, 'ACAUU'))
    for label, values in [('protected m6A', ('GGGACAUU', 3, True)),
                          ('non-ACA event', ('GGGACAUU', 2)),
                          ('empty upstream fragment', ('ACAUU', 0)),
                          ('DNA substituted for RNA', ('GGGACATT', 3))]:
        try:
            SelectedCut(*values)
        except ValueError:
            rejected = True
        else:
            rejected = False
        c('selected-event boundary rejects ' + label, rejected, True)
    graph = protocol_graph()
    duplex = graph.materials['submitted_library'].chemical_state
    read1 = seqprimers.locate(duplex, replace(seqprimers.TRUSEQ['R1'], min_anneal=len(seqprimers.TRUSEQ['R1'].seq)))
    c('The modeled Read 1 starts at the same ACA preserved from cleavage in the selected duplex',
      read1.reads[:len(ACA)], ACA)
    archive = Source(sources_root() / HERE.parent.name / 'sra-SRX5688890-full.xml',
                     'Original SRA XML for hESC wild-type replicate 3')
    if have(c, archive):
        import xml.etree.ElementTree as ET
        record = ET.parse(archive.path)
        reads = record.findall(f".//RUN[@accession='{ARCHIVE.accession}']/Statistics/Read")
        c('Matched hESC WT archive stores fixed 42-base mates',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [(str(length), '0') for _, length in ARCHIVE.reads])
    workbook = Source(sources_root() / HERE.parent.name / '1-s2.0-S0092867419306762-mmc7.xlsx.txt',
                      'Publisher mmc7 workbook text')
    if have(c, workbook):
        text = workbook.path.read_text()
        c('Printed IVT1 order is the 88-nt calibration RNA (Methods print 103 nt)',
          (IVT1 in text, len(IVT1)), (True, 88))
        c('Printed library PCR primers', (PCR_F in text, PCR_R in text), (True, True))
    c('Source gate passes after the sequencing-geometry review', graph.publication_problems(), [])
    plan = graph.sequencing['submitted_library']
    c('Index 1 primer pairs on the PCR R arm', seqprimers.locate(duplex, plan.primers[2]) is not None, True)
    c.report()


if __name__ == '__main__':
    selftest()
