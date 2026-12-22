"""Source-scoped HydraPsiSeq cleavage, end repair and actual library finishing."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, MolecularState, Workflow, complement_segments, feature, revcomp, workflow_panel
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, Terminal, Disposition, SequencingPlan
SOURCE='Marchand et al. 2020 doi:10.1093/nar/gkaa769, published Methods and Supplementary Figure S1'
import illumina as il
import seqprimers as sp
PAGE_FILE='hydrapsiseq.html'

# Published Fig. 1C/D x-axis labels 89–105, rendered as RNA.
# U98 is an unmodified site in the figure, upstream of Ψ106.
REFERENCE_WINDOW = "GCGAAUGGCUCAUUAAA"
CUT_OFFSET = 98 - 89
UPSTREAM = Segment("yeast 18S rRNA positions 89–97", REFERENCE_WINDOW[:CUT_OFFSET])
DOWNSTREAM = Segment("yeast 18S rRNA positions 99–105", REFERENCE_WINDOW[CUT_OFFSET + 1:])
REFERENCE_U = REFERENCE_WINDOW[CUT_OFFSET]

@dataclass(frozen=True)
class CleavageEvent:
    """One source-described U scission event, not a deterministic population predictor."""
    upstream_three_prime: str='phosphate'
    downstream_five_prime: str='phosphate'
    removed_residue: str='U'
    debris: str='released residue-derived molecular products present'
    def __post_init__(self):
        if self.removed_residue != REFERENCE_U or REFERENCE_U != 'U':
            raise ValueError('only a selected U-cleavage event is modelled; Ψ is relatively protected')
        if self.upstream_three_prime not in {'phosphate','OH'} or self.downstream_five_prime!='phosphate':
            raise ValueError('event must retain the source-specified downstream 5-prime phosphate')
    def dephosphorylate(self):
        return replace(self,upstream_three_prime='OH')
    def scene(self):
        sc=Scene()
        sc.strand('upstream', [role('earlier RNA omitted'), UPSTREAM],
                  label='N−1 fragment',mod3=self.upstream_three_prime)
        sc.strand('downstream', [DOWNSTREAM, role('later RNA omitted')],
                  label='N+1 fragment',mod5=self.downstream_five_prime)
        sc.note('downstream','The excised U is absent from both RNA fragments; '+self.debris+'.')
        return sc


def selected_substrate(*,abasic=False):
    residue = (role('abasic ribose/backbone site', inferred=True, length_bp=1)
               if abasic else Segment('selected yeast 18S U98', REFERENCE_U))
    sc = Scene()
    sc.strand('rna', [role('earlier RNA omitted'), UPSTREAM, residue, DOWNSTREAM,
                      role('later RNA omitted')],
              label='INFERRED — representative yeast 18S U98 event')
    if abasic:sc.note('rna','Released base-derived products remain copresent')
    return sc


def fragment_scene(*,repaired=False,debris='present before physical recovery'):
    event=CleavageEvent(debris=debris)
    if repaired:event=event.dephosphorylate()
    return event.scene()


SR_ADAPTER = 'AGATCGGAAGAGCACACGTCT'
SR_RT_PRIMER = 'AGACGTGTGCTCTTCCGATCT'
SR_OLIGO_REFERENCE = 'NEB E7300 v5.0 (May 2018), pp. 6–9, 18 and 20; kit-family reference'
SR_5_DNA = "GTTCAGAGTTCTACAGTCCGACGATC"
SR_5_ADAPTER = Segment("NEBNext 5′ SR RNA adapter", SR_5_DNA.replace("T", "U"), inferred=True)
SR_FOOTPRINT = SR_5_DNA[:21]
SAMPLE_INDEX = Segment("i7 sample-index complement", "N" * 6, "cbc", placeholder=True,
                       inferred=True, feature=feature("hydrapsi.nebnext.sample_index", "sample_index", "fixed"))
SR_PCR_PRIMER = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("SR PCR primer footprint", SR_FOOTPRINT, inferred=True,
            note="The terminal internucleotide bond is phosphorothioate."),
), name="NEBNext SR PCR primer")
INDEX_PCR_PRIMER = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    SAMPLE_INDEX,
    Segment("Index PCR primer arm", il.TRUSEQ_READ2, "r2", inferred=True,
            note="The terminal internucleotide bond is phosphorothioate."),
), name="NEBNext index PCR primer family")
READ_PRIMER = sp.custom("Read 1", "Inferred insert-adjacent 5′ SR contact", SR_5_DNA, SR_OLIGO_REFERENCE,
                        "The full loaded sequencing primer order remains open.")


def three_prime_ligation_reference(substrate):
    """Compare the historical donor with the RNA end carried into ligation."""
    upstream = substrate.strands['upstream']
    if upstream.mod3 != 'OH':
        raise ValueError('The retained upstream RNA needs a free 3′ hydroxyl for ligation')
    scene = Scene()
    adapter = Segment('3′ SR adapter family reference', SR_ADAPTER, inferred=True)
    scene.strand('upstream RNA', upstream.segs, mod3=upstream.mod3)
    scene.strand('kit adapter', [adapter], mod5='rApp', mod3='NH₂')
    scene.ligation_end('upstream RNA', upstream.segs[-1].name, kind='single-strand',
                       polarity='3-prime', owner='substrate')
    scene.ligation_end('kit adapter', adapter.name, kind='single-strand',
                       polarity='5-prime', owner='adapter')
    return AdapterLigationGeometry.known(
        'single-strand', scene,
        statement='The selected upstream cleavage fragment has a repaired 3′ hydroxyl. '
                  'The named kit-family reference supplies a 5′ adenylated donor with a '
                  'blocked 3′ end. Exact study adapter and ligation occupancy remain open.',
    )


def three_prime_ligation_product(substrate, *, primed=False, five_prime=False):
    sc = Scene()
    adapter = Segment('3′ SR adapter family reference', SR_ADAPTER, inferred=True)
    parts = [*substrate.strands['upstream'].segs, adapter]
    sc.strand('ligated fragment', parts,
              label='INFERRED 3′-adaptor junction on the selected RNA fragment', mod3='NH₂')
    sc.junction('ligated fragment', UPSTREAM.name, adapter.name, 'RNA 3′ end–adapter junction')
    downstream = substrate.strands['downstream']
    downstream_parts = [*downstream.segs, adapter]
    if five_prime:
        downstream_parts.insert(0, SR_5_ADAPTER)
    sc.strand('downstream ligated fragment', downstream_parts,
              mod5='' if five_prime else downstream.mod5, mod3='NH₂',
              label='INFERRED — N+1 fragment if its other end also supplies a 3′ hydroxyl')
    sc.junction('downstream ligated fragment', downstream.segs[-1].name, adapter.name,
                'Conditional ligation at the unplaced downstream 3′ end')
    if five_prime:
        sc.junction('downstream ligated fragment', downstream_parts[0].name, downstream.segs[0].name,
                    'Conditional 5′ adapter–N+1 RNA junction')
    else:
        sc.ligation_end('downstream ligated fragment', downstream.segs[0].name,
                        kind='single-strand', polarity='5-prime', owner='substrate',
                        text='N+1 RNA 5′ phosphate retained from cleavage')
    excess = replace(adapter, name='Free 3′ adapter family reference')
    sc.strand('possible excess 3′ adapter', [excess], mod5='rApp', mod3='NH₂',
              label='INFERRED — unligated adapter from the same reaction')
    if primed:
        primer = Segment('SR RT primer family reference', SR_RT_PRIMER, inferred=True)
        sc.anneal('SR RT primer', [primer], to='ligated fragment', pair=(primer.name, adapter.name))
        sc.anneal('downstream SR RT primer', [primer], to='downstream ligated fragment',
                  pair=(primer.name, adapter.name))
        sc.anneal('excess SR RT primer', [primer], to='possible excess 3′ adapter',
                  pair=(primer.name, excess.name), label='Conditional excess adapter blocked by RT primer')
        sc.note('possible excess 3′ adapter', 'The kit-family guide describes this duplex as '
                'ineligible for subsequent 5′ adapter ligation. No complete depletion is assigned.')
    return sc


def protocol_graph():
    g=ProtocolGraph('HydraPsiSeq — hydrazine/aniline cleavage and end repair',authority=SOURCE,
                    representation='published_instance')
    rna=g.input('rna','Source50–300ngRNA population: Ucleavage stochastic; Ψ relatively protected',
                MaterialKind.MOLECULAR,state=selected_substrate(),primary=True)
    hydrazine=g.input('hydrazine','Actualhydrazine supply, source50percentfinal',MaterialKind.MOLECULAR)
    hydro_program=g.input('hydrazine_program','Sourceice30–60min; selectedtime/sampleorigin unassigned',MaterialKind.CONDITION)
    abasic=g.product('abasic_mixture','RNA abasic sites plus released base-derived molecular products',MaterialKind.MOLECULAR,
                     state=selected_substrate(abasic=True))
    g.react('hydrazinolysis','Hydrazine ring opening/abasic-site formation at susceptible U sites',
            StepKind.CHEMICAL_CONVERSION,((rna,InputRole.TEMPLATE),(hydrazine,InputRole.STRUCTURAL),(hydro_program,InputRole.CONDITION)),(abasic,))
    precip=g.product('hydrazine_pellet','RNA-containing ethanol precipitate; exact debris partition unquantified',MaterialKind.MOLECULAR,state=abasic.state)
    waste=g.product('hydrazine_supernatant','ethanol supernatant and washes',MaterialKind.WASTE)
    glycoblue=g.input('glycoblue','ActualGlycoblue carrier supply for sourcehydrazine/aniline precipitations; allocationsunassigned',MaterialKind.MOLECULAR)
    precipitation=g.input('precipitation_program','Source0.3MNaOAc,pH5.2/ethanol;−80C30min;centrifuge/two80percentEtOHwashes',MaterialKind.CONDITION)
    g.react('precipitate_hydrazine','NaOAc/Glycoblue ethanol precipitation and washes',StepKind.CLEANUP,
            ((abasic,InputRole.TEMPLATE),(glycoblue,InputRole.STRUCTURAL),(precipitation,InputRole.CONDITION)),(precip,waste))
    g.discard(waste,'Physical supernatant/wash separation; no exact composition or quantitative recovery claimed')
    aniline=g.input('aniline','Actualsource1Maniline supply,pH4.5',MaterialKind.MOLECULAR)
    aniline_program=g.input('aniline_program','Source60C15min in dark',MaterialKind.CONDITION)
    event=CleavageEvent(debris='released residue-derived products; prior hydrazine debris partition unquantified')
    cleaved=g.product('cleavage_mixture','N−1 RNA3′p + N+1 RNA5′p + released nonpolymeric products',
                      MaterialKind.MOLECULAR,state=event.scene(),chemical_state=event)
    g.react('aniline_scission','Aniline decomposes abasic sites by β/δ elimination',
            StepKind.CHEMICAL_CONVERSION,((precip,InputRole.TEMPLATE),(aniline,InputRole.STRUCTURAL),(aniline_program,InputRole.CONDITION)),(cleaved,))
    cleaned=replace(event,debris='partition of released products after precipitation unresolved')
    fragments=g.product('recovered_fragments','ethanol-recovered RNA-fragment population',
                        MaterialKind.MOLECULAR,state=cleaned.scene(),chemical_state=cleaned)
    rejected=g.product('aniline_supernatant','aniline-stage precipitation supernatant/washes',MaterialKind.WASTE)
    g.react('precipitate_aniline','Ethanol precipitation after aniline; retain RNA fragments',StepKind.CLEANUP,
            ((cleaved,InputRole.TEMPLATE),(glycoblue,InputRole.STRUCTURAL),(precipitation,InputRole.CONDITION)),(fragments,rejected))
    g.discard(rejected,'Physical supernatant/wash fraction; released products were molecular material before separation')
    pnk=g.input('pnk','Actualsource10UT4PNK3primephosphatase,ATP-free',MaterialKind.CATALYST)
    end_source = 'Marchand et al. 2020, RNA 3′-end dephosphorylation, PMC7641733'
    pnk_buffer = g.input('pnk_buffer', '100 mM Tris–HCl pH 6.5 and 100 mM magnesium acetate; 37 °C for 6 h',
                         MaterialKind.CONDITION, source=end_source)
    beta_me = g.input('beta_me', '5 mM β-mercaptoethanol contribution', MaterialKind.MOLECULAR)
    repaired = cleaned.dephosphorylate()
    ends = g.product('repaired_fragments', 'RNA fragment with 3′ OH and retained downstream 5′ phosphate',
                     MaterialKind.MOLECULAR, state=repaired.scene(), chemical_state=repaired)
    g.react('dephosphorylate', 'Remove the RNA 3′ phosphate with ATP-free T4 PNK',
            StepKind.DEPHOSPHORYLATION, ((fragments, InputRole.TEMPLATE), (pnk, InputRole.CATALYST),
            (beta_me, InputRole.STRUCTURAL), (pnk_buffer, InputRole.CONDITION)), (ends,), source=end_source)
    heat = g.input('pnk_inactivation', '65 °C for 20 min', MaterialKind.CONDITION,
                   source=end_source)
    heated = g.product('heat_inactivated_fragments', 'RNA after T4 PNK inactivation',
                       MaterialKind.MOLECULAR, state=ends.state, chemical_state=repaired)
    g.react('inactivate_pnk', 'Heat-inactivate T4 PNK', StepKind.THERMAL_TREATMENT,
            ((ends, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (heated,), source=end_source)
    extraction = g.input('extraction_supply', 'Phenol/chloroform', MaterialKind.CONDITION,
                         source=end_source)
    aqueous = g.product('extracted_fragments', 'RNA in the retained aqueous fraction',
                        MaterialKind.MOLECULAR, state=heated.state, chemical_state=repaired)
    extraction_waste = g.product('extraction_waste', 'Excluded phenol/chloroform extraction fractions',
                                 MaterialKind.WASTE)
    g.react('extract_ends', 'Retain RNA after phenol/chloroform extraction', StepKind.EXTRACTION,
            ((heated, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
            (aqueous, extraction_waste), source=end_source)
    g.discard(extraction_waste, 'The recovered aqueous RNA supplies the precipitation.')
    kit_input_scene = repaired.scene()
    kit_input_scene.ligation_end('upstream', UPSTREAM.name, kind='single-strand',
                                polarity='3-prime', owner='substrate',
                                text='RNA 3′ OH after PNK')
    recovery = g.input('end_recovery_supply', 'Ethanol precipitation and water resuspension',
                       MaterialKind.SELECTION, source=end_source)
    extract = g.product('kit_input', 'Recovered RNA pellet resuspended for ligation',
                        MaterialKind.MOLECULAR, state=kit_input_scene, chemical_state=repaired)
    rejected_ends = g.product('end_recovery_waste', 'Unretained precipitation fraction',
                              MaterialKind.WASTE)
    g.react('recover_ends', 'Precipitate extracted RNA and resuspend the pellet', StepKind.CLEANUP,
            ((aqueous, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
            (extract, rejected_ends), source=end_source)
    g.discard(rejected_ends, 'Physical precipitation reject. Exact recovery remains open.')
    g.declare_reviewed_scope((heat.id, 'inactivate_pnk', 'extract_ends', recovery.id), end_source)
    kit=g.input('kit_supply','ActualsourceNEBNextSmallRNAlibrarykit reagentcollection; historicaledition,individualstocks/oligos unassembled, notapremix',MaterialKind.MOLECULAR)
    guide = SR_OLIGO_REFERENCE + '; family procedure, NEB 14 April 2020 export'
    adapter_state = Scene()
    adapter3_segment = Segment('3′ SR adapter family reference', SR_ADAPTER, inferred=True)
    adapter_state.strand('kit adapter', [adapter3_segment], mod5='rApp', mod3='NH₂')
    adapter_state.ligation_end('kit adapter', adapter3_segment.name, kind='single-strand',
                               polarity='5-prime', owner='adapter')
    adapter = g.product('kit_3prime_adapter','3′ adapter contribution of the reference kit',
                        MaterialKind.ADAPTER, state=adapter_state, inferred=True, source=SR_OLIGO_REFERENCE)
    ligase = g.product('kit_3prime_ligase','3′ ligation enzyme mix contribution',MaterialKind.CATALYST)
    buffer_source = 'NEB E7300/E7330/E7560/E7580 family manual, steps 1.3 and 3.4; conditional kit reference'
    buffer3 = g.product('kit_3prime_buffer', 'Separate reference 3′ ligation reaction buffer',
                       MaterialKind.CONDITION, source=buffer_source, inferred=True)
    rt_reference = Construct(
        [Segment('SR RT primer family reference', SR_RT_PRIMER, inferred=True)],
        name='Conditional NEB SR RT primer')
    primer = g.product('kit_rt_primer','SR RT-primer contribution',MaterialKind.OLIGO,
                       state=rt_reference, inferred=True, source=SR_OLIGO_REFERENCE)
    other_kit = g.product('remaining_kit_supply','Remaining kit reagents for later library construction',
                          MaterialKind.MOLECULAR)
    g.react('kit_components','Identify separately supplied components of the kit collection',
            StepKind.GENERIC,((kit,InputRole.TEMPLATE),),(adapter,ligase,buffer3,primer,other_kit),
            changes_molecule=False,source=guide)
    joined = g.product('kit_3prime_ligated','Representative adapter-ligated RNA and free adaptor',
                       MaterialKind.MOLECULAR,state=three_prime_ligation_product(extract.state),inferred=True)
    g.react('kit_3prime_ligation','INFERRED — ligate the 3′ adapter to the repaired RNA',
            StepKind.LIGATION,((extract,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                              (ligase,InputRole.CATALYST),(buffer3,InputRole.CONDITION)),
            (joined,),source=guide + "; " + SR_OLIGO_REFERENCE,
            geometry=three_prime_ligation_reference(extract.state))
    primed = g.product('kit_rt_primer_annealed','RNA–adapter mixture after addition of the RT primer',
                       MaterialKind.MOLECULAR,state=three_prime_ligation_product(extract.state, primed=True),inferred=True)
    carried_primer = g.product('kit_carried_rt_primer', 'RT primer retained from the annealing addition',
                               MaterialKind.OLIGO, state=primer.state, inferred=True)
    g.react('kit_anneal_rt_primer','INFERRED — anneal RT primer before 5′ adapter ligation',
            StepKind.HYBRIDIZATION,((joined,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL)),
            (primed, carried_primer),source=guide + '; ' + SR_OLIGO_REFERENCE)
    finishing_guide = SR_OLIGO_REFERENCE + ', steps 3–5. Exact study revision remains unassigned.'
    adapter5_view = Scene()
    adapter5_view.strand('5′ adapter stock', [SR_5_ADAPTER], mod3='OH')
    adapter5_view.ligation_end('5′ adapter stock', SR_5_ADAPTER.name, kind='single-strand',
                               polarity='3-prime', owner='adapter')
    adapter5 = g.product('kit_5prime_adapter', '5′ SR RNA adapter of the reference kit',
                         MaterialKind.ADAPTER, state=adapter5_view, inferred=True, source=SR_OLIGO_REFERENCE)
    ligase5 = g.product('kit_5prime_ligase', '5′ ligation enzyme mix contribution', MaterialKind.CATALYST)
    buffer5 = g.product('kit_5prime_buffer', 'Separate reference 5′ ligation reaction buffer',
                       MaterialKind.CONDITION, source=buffer_source, inferred=True)
    rt = g.product('kit_reverse_transcriptase', 'Reverse-transcriptase contribution', MaterialKind.CATALYST)
    forward = g.product('kit_pcr_forward', 'Reference NEBNext SR PCR primer', MaterialKind.OLIGO,
                        state=SR_PCR_PRIMER, inferred=True, source=finishing_guide)
    reverse = g.product('kit_pcr_reverse', 'Reference NEBNext index PCR primer family', MaterialKind.OLIGO,
                        state=INDEX_PCR_PRIMER, inferred=True, source=finishing_guide)
    pcr_mix = g.product('kit_pcr_mix', 'Kit amplification master mix contribution', MaterialKind.CATALYST)
    g.react('kit_finishing_components', 'Identify the remaining separately packaged kit components',
            StepKind.GENERIC, ((other_kit, InputRole.TEMPLATE),),
            (adapter5, ligase5, buffer5, rt, forward, reverse, pcr_mix),
            changes_molecule=False, source=finishing_guide)
    adapted = g.product('kit_doubly_adapted', 'Doubly adapter-bearing RNA preparation',
                        MaterialKind.MOLECULAR,
                        state=three_prime_ligation_product(extract.state, primed=True, five_prime=True), inferred=True)
    g.react('kit_5prime_ligation', 'INFERRED — ligate the 5′ adapter to the primed preparation',
            StepKind.LIGATION, ((primed, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL),
                                (ligase5, InputRole.CATALYST), (buffer5, InputRole.CONDITION)), (adapted,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', primed.state, adapter5.state,
                statement='The selected downstream 5′ phosphate accepts the reference 5′ RNA adapter’s '
                          '3′ hydroxyl. Upstream fragment 5′ ends remain unassigned.'), source=finishing_guide)
    adapted_downstream = adapted.state.strands['downstream ligated fragment']
    conditional_rna = Construct((
        replace(part, top=part.top.replace('U', 'T')) if not part.is_role_token() else part
        for part in adapted_downstream.segs
    ), name='Doubly adapted N+1 RNA in DNA notation')
    rt_copy = PrimerExtension(
        conditional_rna, carried_primer.state, len(SR_ADAPTER),
        'The retained SR RT primer pairs to the reference 3′ adapter. Extension copies the '
        'selected RNA and the attached 5′ SR adapter.', template_mod3='NH₂')
    first_strand = rt_copy.product('Inferred first-strand cDNA')
    strand = Scene()
    strand.strand('cDNA', list(first_strand), label=first_strand.name)
    cdna = g.product('kit_first_strand', 'First-strand cDNA reaction preparation',
                     MaterialKind.MOLECULAR, state=strand, inferred=True)
    g.react('kit_reverse_transcription', 'INFERRED — reverse-transcribe the adapter-bearing RNA',
            StepKind.REVERSE_TRANSCRIPTION,
            ((adapted, InputRole.TEMPLATE), (carried_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
            (cdna,), source=finishing_guide)
    forward_copy = PrimerExtension(first_strand, SR_PCR_PRIMER, len(SR_FOOTPRINT),
        'The SR PCR primer binds the copied 5′ adapter and supplies P5. Its daughter carries '
        'the complete 5′ adapter and the selected N+1 fragment through to the copied RT primer.')
    index_copy = PrimerExtension(forward_copy.product('SR-primer daughter'), INDEX_PCR_PRIMER,
        len(SR_RT_PRIMER), 'The index primer binds the copied RT-primer interval. Its extension '
                          'supplies the opposite P7 arm and i7 sample index.')
    indexed_strand = index_copy.product('Inferred index-primer daughter')
    downstream_dna = Segment('Yeast 18S N+1 cDNA (positions 99–105)', DOWNSTREAM.top.replace('U', 'T'),
                             inferred=True)
    distal_insert = adapted_downstream.segs[-2]
    final_library = Construct((
        SR_PCR_PRIMER.segments[0], Segment('5′ SR adapter copy', SR_5_DNA, 'r1', inferred=True),
        downstream_dna, distal_insert, *complement_segments(INDEX_PCR_PRIMER.segments),
    ), name='Inferred NEBNext library from the selected N+1 fragment')
    if final_library.top().upper() != Construct(complement_segments(indexed_strand.segments)).top().upper():
        raise ValueError('The two inferred PCR copies must account for the selected library')
    library_duplex = Scene.duplex(final_library.segments, label=final_library.name,
                                 unpaired=(distal_insert.name + "'",))
    library = g.product('library', 'Amplified kit-derived DNA library preparation',
                        MaterialKind.LIBRARY, state=library_duplex, inferred=True)
    g.react('kit_pcr', 'INFERRED — amplify and index the first-strand preparation',
            StepKind.PCR, ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                           (reverse, InputRole.STRUCTURAL), (pcr_mix, InputRole.CATALYST)),
            (library,), geometry=StrandPCRGeometry(
                cdna.state, (PCRStrandContact('cDNA', forward.id, SR_PCR_PRIMER, len(SR_FOOTPRINT)),),
                'The SR primer binds first-strand cDNA. Its daughter supplies the index-primer contact.'),
            source=finishing_guide)
    for target, label, extension in (
        ('kit_reverse_transcription', 'RT primer contact on the 3′ SR adapter', rt_copy),
        ('kit_pcr', 'SR PCR primer contact on the first strand', forward_copy),
        ('kit_pcr', 'Index primer contact on the SR-primer daughter', index_copy),
    ):
        g.annotate(DetailView(target, label, extension.statement, state=extension))
    qc_source = "Marchand et al. 2020, Library preparation, PMC7641733 JATS line 97"
    sizing=g.product('library_sizing_aliquot','Analytical library material for sizing',MaterialKind.QC,
                     state=library.state)
    quantity=g.product('library_quantity_aliquot','Analytical library material for quantification',
                       MaterialKind.QC,state=library.state)
    retained=g.product('retained_library','Production library retained after analytical allocation',
                       MaterialKind.LIBRARY,state=library.state)
    g.react('select_qc','Reserve separate analytical material for library sizing and quantification',
            StepKind.SPLIT,((library,InputRole.TEMPLATE),),(sizing,quantity,retained),
            changes_molecule=False,source=qc_source)
    bioanalyzer=g.input('bioanalyzer','Bioanalyzer 2100 High Sensitivity DNA chip',
                        MaterialKind.CONDITION,source=qc_source)
    qubit=g.input('qubit','Qubit 3.0 fluorometer',MaterialKind.CONDITION,source=qc_source)
    sized=g.product('library_qc','Analytical library size profile',MaterialKind.QC,state=sizing.state)
    quantified=g.product('library_quantified','Analytical library quantity',MaterialKind.QC,state=quantity.state)
    g.react('assess_size','Assess library size on the High Sensitivity DNA chip',StepKind.GENERIC,
            ((sizing,InputRole.TEMPLATE),(bioanalyzer,InputRole.CONDITION)),(sized,),
            changes_molecule=False,source=qc_source)
    g.react('assess_quantity','Quantify library DNA by fluorometry',StepKind.GENERIC,
            ((quantity,InputRole.TEMPLATE),(qubit,InputRole.CONDITION)),(quantified,),
            changes_molecule=False,source=qc_source)
    for result in (sized,quantified):
        g.mark_terminal(Terminal(result.id,Disposition.QC,'Separate analytical material.'))
    g.declare_reviewed_scope((buffer3.id, buffer5.id), buffer_source)
    g.declare_reviewed_scope((bioanalyzer.id,qubit.id,'assess_size','assess_quantity',quantified.id),qc_source)
    contribution=g.product('pool_contribution','Selected librarycontribution for source multiplexing; amountunassigned',MaterialKind.LIBRARY,state=retained.state)
    stock_rest=g.product('library_remainder','Untransferred library stock; amountunassigned',MaterialKind.LIBRARY,state=retained.state)
    g.react('select_contribution','Select source library contribution for multiplexing',StepKind.SPLIT,((retained,InputRole.TEMPLATE),),(contribution,stock_rest),changes_molecule=False)
    g.mark_terminal(Terminal(stock_rest.id,Disposition.UNRESOLVED,'No whole-library consumption assumed.'))
    other=g.input('other_libraries','Other source libraries for actualmultiplexedrun; identities,indexmembers,countsunassigned',MaterialKind.LIBRARY)
    pool=g.product('multiplex_pool','Actualsource multiplexed librarypool; compositionunassigned',MaterialKind.LIBRARY,state=contribution.state)
    g.react('multiplex','Combine distinct source library contributions',StepKind.POOL,((contribution,InputRole.TEMPLATE),(other,InputRole.TEMPLATE)),(pool,),changes_molecule=False)
    aliquot = g.product('sequencing_input', 'Selected multiplexed library aliquot before flow-cell loading',
                        MaterialKind.LIBRARY,state=pool.state)
    pool_rest=g.product('pool_remainder','Untransferred multiplexpool stock; amountunassigned',MaterialKind.LIBRARY,state=pool.state)
    g.react('select_loading','Select actualsource pool loadingaliquot',StepKind.SPLIT,((pool,InputRole.TEMPLATE),),(aliquot,pool_rest),changes_molecule=False)
    g.mark_terminal(Terminal(pool_rest.id,Disposition.UNRESOLVED,'Sourceflowcell loading doesnot imply consumption of the entire multiplexpool.'))
    loading_condition = g.input('loading_concentration', 'Published final flow-cell load of 10–12 pM',
                                MaterialKind.CONDITION, source=SOURCE)
    hiseq = g.input('hiseq_1000', 'Illumina HiSeq 1000',
                    MaterialKind.CONDITION, source=SOURCE)
    loaded = g.product('loaded_at_run_concentration', 'Sequencing contribution at the reported concentration',
                       MaterialKind.LIBRARY,state=aliquot.state)
    g.react('load_at_run_concentration', 'Load the selected multiplexed aliquot at 10–12 pM',
            StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE), (loading_condition, InputRole.CONDITION),
                               (hiseq, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope(('loading_concentration', hiseq.id, 'load_at_run_concentration', 'loaded_at_run_concentration'), SOURCE)
    g.sequence(loaded, SequencingPlan(
        library=final_library, primers=(READ_PRIMER,), acquired_roles=('Read 1',),
        read_lengths={'Read 1': 50}, read_uses={'Read 1': 'include'},
        limitation='The published multiplexed HiSeq 1000 run reports a 50-base single read. '
                   'The library diagram uses the contemporary NEBNext E7300 reference. '
                   'The deployed kit revision, primer stock, sample index and separate index acquisition '
                   'remain open.'))
    g.declare_reviewed_scope(('rna','hydrazine','hydrazine_program','hydrazinolysis','glycoblue','precipitation_program','precipitate_hydrazine','aniline','aniline_program','aniline_scission','precipitate_aniline','pnk','pnk_buffer','beta_me','dephosphorylate','extraction_supply','recover_ends','kit_supply','kit_components','kit_3prime_ligation','kit_anneal_rt_primer','kit_finishing_components','kit_5prime_ligation','kit_reverse_transcription','kit_pcr','select_qc','library_qc','select_contribution','library_remainder','other_libraries','multiplex','select_loading','pool_remainder','sequencing_input'),SOURCE)
    return g.require_publishable()


def retained_route(graph):
    start = graph.materials["rna"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, note in (
        ("abasic_mixture", "Create an abasic site at susceptible U",
         "The selected yeast 18S U98 event illustrates the chemical change. Ψ is relatively protected."),
        ("cleavage_mixture", "Cleave at the abasic site",
         "Backbone scission leaves the upstream 3′ phosphate and downstream 5′ phosphate."),
        ("repaired_fragments", "Remove the 3′ phosphate",
         "ATP-free T4 PNK retains the 5′ phosphate from scission and provides a 3′ hydroxyl."),
        ("kit_3prime_ligated", "Add the RNA 3′ adapter",
         "The named kit family supports ligation to the repaired 3′ hydroxyl."),
        ("kit_rt_primer_annealed", "Anneal the SR RT primer",
         "The primer binds the attached 3′ adapter. It also masks excess free 3′ adapter before 5′ ligation."),
        ("kit_doubly_adapted", "Join the 5′ adapter to the N+1 phosphate",
         "The selected downstream fragment now has both adapters, assuming its distal end supplies a 3′ hydroxyl."),
        ("kit_first_strand", "Copy the adapted RNA",
         "The copied fragment preserves the end later counted in the alignments."),
        ("library", "PCR installs the flow-cell arms and sample index",
         "The SR primer supplies P5. The indexed primer copies its daughter and supplies P7 and the sample index."),
    ):
        material = graph.materials[endpoint]
        workflow.react(title, material.state.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    from page import head
    from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, (
        head("HydraPsiSeq — pseudouridine protection from cleavage"),
        '<div class="wrap" data-protocol-complete="true" data-check-reaction-output-sequence="true"><h1>HydraPsiSeq</h1>',
        '<p>Map pseudouridine protection from cleavage in native RNA. '
        '<a href="https://doi.org/10.1093/nar/gkaa769">Marchand et al. (2020)</a>.</p>',
        '<h2>From the selected RNA cleavage to a sequencing library</h2>',
        '<p>The yeast 18S U98 example shows how the downstream 5′ phosphate becomes a library '
        'junction. Library assembly follows the inferred contemporary NEBNext E7300 family path.</p>',
        retained_route(graph),
        '<details><summary>Full RNA preparation, library workup and material outcomes</summary>',
        WorkflowSection("Complete molecular preparation"), '</details>',
        '<details><summary>RNA adapter and PCR primer contacts</summary>',
        AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            "loaded_at_run_concentration", caption="Inferred NEBNext library for the yeast 18S U98 example",
            note="Read 1 enters at C99, one base after the selected U98 cleavage site. The study counts mapped "
                 "5′ starts to estimate protection. RNA structure and other modifications can also affect cleavage.",
            reads=(SourceRead("Read 1", 50, "The mapped 5′ end reports the downstream RNA cleavage endpoint",
                              "include"),),
        ),
        AnnotationSlot.SEQUENCING,
        '<p class="research-notes"><a href="01_hydrapsiseq.html">Research notes</a></p></div>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    c=Check();event=CleavageEvent();repaired=event.dephosphorylate()
    c('ATP-free repair preserves5p while removing3p',
      (repaired.upstream_three_prime,repaired.downstream_five_prime),('OH','phosphate'))
    try: CleavageEvent(removed_residue='Ψ')
    except ValueError: rejected=True
    else: rejected=False
    c('U event is not silently reused as a Ψ cleavage prediction',rejected,True)
    g=protocol_graph()
    c('source actualkitconversion supports qualified publication',g.publication_problems(),[])
    c('the source kit produces DNA-library material',g.materials['library'].kind,MaterialKind.LIBRARY)
    c('sequencing uses selected library, not repairedRNA',tuple(g.sequencing),('loaded_at_run_concentration',))
    c('source carrier is molecular material at precipitation',any(p.material=='glycoblue' and p.role is InputRole.STRUCTURAL for p in g.steps['precipitate_hydrazine'].inputs),True)
    c('analytical material terminates separately',g.terminals['library_qc'].disposition,Disposition.QC)
    c('multiplexpool remainder survives loading',g.terminals['pool_remainder'].disposition,Disposition.UNRESOLVED)
    downstream = g.materials['kit_doubly_adapted'].state.strands['downstream ligated fragment']
    plan = g.sequencing['loaded_at_run_concentration']
    c('the selected N+1 fragment receives the 5′ adapter while the upstream 5′ end remains open',
      (tuple(downstream.segs[:2]),
       g.materials['kit_doubly_adapted'].state.strands['ligated fragment'].segs[0].is_role_token()),
      ((SR_5_ADAPTER, DOWNSTREAM), True))
    c('P5 and P7 ends persist through pooling and loading',
      (plan.library.top().startswith(il.P5), plan.library.top().endswith(revcomp(il.P7)),
       g.materials['library'].state is g.materials['loaded_at_run_concentration'].state), (True, True, True))
    r1 = sp.locate(plan.library, plan.primers[0])
    c('Read 1 contact leads directly into the copied N+1 interval',
      (r1.free5, r1.reads_from), (0, 'Yeast 18S N+1 cDNA (positions 99–105)'))
    c('the physical six-base index stays separate from the reported read',
      (len(SAMPLE_INDEX), plan.acquired_roles), (6, ('Read 1',)))
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkaa769_PMC7641733.xml.txt','PublishedHydraPsiSeqMethods')
    if have(c,source,label='source actuallibrary/readout'):
        text=' '.join(source.path.read_text().split())
        c('source explicitly converts RNA to library','RNA was converted to library using NEBNext Small RNA Library kit' in text,True)
        c('source single-read50 is actualsequencing','50 bp single-read runs' in text,True)
        c('source DNAchip supports DNA-library product','High Sensitivity DNA chip' in text,True)
    c.report()

if __name__=='__main__': selftest()
