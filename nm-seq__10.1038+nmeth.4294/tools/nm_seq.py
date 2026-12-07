"""Source-selected Nm-seq chemistry with qualified actual library finishing."""
from copy import deepcopy
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan
from chemdraw import Scene,Segment,MolecularState,Workflow,workflow_panel
from protocol_model import role
from protocol_handoff import declare_input_origin
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from illumina import TRIM_SEEN_IN_READ1
SOURCE='Dai et al.2017 DOI10.1038/nmeth.4294; published SupplementaryProtocol1 steps1–19 controls the selected preparation; associated manuscript NIHMS922173 supplies qualified mechanism/sequencing context, not final procedural equivalence.'
PAGE_FILE='nm-seq.html'
TRIM_SOURCE = 'Associated manuscript PMC5712428, Identification of Nm sites in the transcriptome, line 133'

@dataclass(frozen=True)
class EndPath:
    rna: str
    methylated: frozenset[int]=frozenset()
    end3: str='OH'
    released: tuple[str,...]=()
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU'):raise ValueError('nonempty RNA required')
        if any(not 0<=p<len(self.rna) for p in self.methylated):raise ValueError('methylated site out of range')
        if self.end3 not in {'OH','dialdehyde','phosphate'}:raise ValueError('unknown terminal chemistry')
        if self.end3=='dialdehyde' and len(self.rna)-1 in self.methylated:raise ValueError('selected terminal Nm cannot have the vicinal-diol oxidation product')
    def oxidize(self):
        if self.end3!='OH':raise ValueError('vicinal-diol path requires dephosphorylated end')
        return self if len(self.rna)-1 in self.methylated else replace(self,end3='dialdehyde')
    def eliminate(self):
        if self.end3=='OH' and len(self.rna)-1 in self.methylated:return self
        if self.end3!='dialdehyde' or len(self.rna)==1:raise ValueError('selected elimination requires oxidized terminal ribose and surviving upstream RNA')
        return replace(self,rna=self.rna[:-1],end3='phosphate',released=self.released+(self.rna[-1],))
    def dephosphorylate(self):
        if self.end3=='dialdehyde':raise ValueError('eliminate before phosphatase')
        return replace(self,end3='OH')
    def cycle(self):return self.oxidize().eliminate().dephosphorylate()
    @property
    def ligatable3(self):return self.end3=='OH'
    def cleanup(self):return replace(self,released=())

def _clean(g,key,template,label):
    reagent=g.input(key+'_column',label,K.SELECTION)
    kept=g.product(key+'_rna','Source column-recovered RNA; purity/yield unassigned',K.MOLECULAR,state=template.state,chemical_state=template.chemical_state)
    waste=g.product(key+'_waste','Actual column reject/wash fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((template,R.TEMPLATE),(reagent,R.SELECTION)),(kept,waste))
    g.discard(waste,'Physical column separation, not removal by the preceding chemical reaction. Exact debris partition and recovery unassigned.')
    return kept


def end_classes(substrate=None, adapter=None):
    sc = Scene()
    ligated = substrate is not None
    nm_parts = list(substrate.strands["nm"].segs) if ligated else [role("RNA ending in Nm", inferred=True)]
    if ligated:
        nm_parts.extend(adapter.strands["3′ SR adapter"].segs)
    sc.strand("nm", nm_parts, mod5=substrate.strands["nm"].mod5 if ligated else "phosphate",
              label="INFERRED — representative ligated class" if ligated else "Selected Nm-ended class",
              mod3="adapter end unassigned" if ligated else "OH")
    if ligated:
        sc.junction("nm", nm_parts[0].name, nm_parts[1].name,
                    "INFERRED bond from the retained RNA 3′ end to the adapter 5′ end")
    blocked = substrate.strands["n"] if ligated else None
    sc.strand("n", blocked.segs if blocked else [role("shortened susceptible RNA", inferred=True)],
              label="Selected blocked end class", mod5=blocked.mod5 if blocked else "phosphate",
              mod3=blocked.mod3 if blocked else "phosphate")
    if ligated:
        candidate = substrate.strands["nm"]
        sc.strand("unoccupied eligible RNA", candidate.segs, mod5=candidate.mod5,
                  mod3=candidate.mod3, label="Possible unligated RNA with an eligible 3′ end")
    if not ligated:
        sc.ligation_end("nm", nm_parts[0].name, kind="single-strand", polarity="3-prime",
                        owner="substrate", text="Ligation-eligible RNA 3′ hydroxyl")
    sc.note("nm", "Conditional classes only. Molecule identities, ligation occupancy and yields remain unassigned.")
    return sc


def _finish_small_rna_kit(g, ligated, remainder, *, prefix, library_id):
    guide = 'NEB E7330 small RNA manual v9.0 (July 2025), §§2–3, later kit reference'
    rt_primer = g.product(prefix + 'kit_rt_primer', 'NEBNext SR RT primer class', K.OLIGO, source=guide)
    adapter5_state = Scene()
    adapter5_state.strand('5′ SR adapter', (role('Historical strand order and ligating end unassigned'),))
    adapter5 = g.product(prefix + 'kit_adapter5', 'NEBNext 5′ SR adaptor class', K.ADAPTER,
                         state=adapter5_state, source=guide)
    ligase5 = g.product(prefix + 'kit_ligase5', 'Kit T4 RNA ligase 1 class', K.CATALYST, source=guide)
    finishing_supplies = g.product(prefix + 'kit_finishing_supplies', 'Other kit finishing supplies', K.MOLECULAR)
    g.react(prefix + 'kit_5prime_inventory', 'Identify the subsequent supplies in the kit collection',
            S.GENERIC, ((remainder, R.TEMPLATE),),
            (rt_primer, adapter5, ligase5, finishing_supplies), changes_molecule=False, source=guide)
    annealed = g.product(prefix + 'kit_annealed', 'Ligation material with free 3′ adapter and primer complexes',
                         K.MOLECULAR, state=ligated.state)
    carried_primer = g.product(prefix + 'kit_carried_rt_primer',
                               'RT primer retained in the annealed preparation', K.OLIGO,
                               state=rt_primer.state, source=guide)
    g.react(prefix + 'kit_anneal', 'Hybridize the RT primer before 5′ adapter ligation',
            S.HYBRIDIZATION, ((ligated, R.TEMPLATE), (rt_primer, R.STRUCTURAL)),
            (annealed, carried_primer), source=guide)
    adapted_view = Scene()
    ligation_input = annealed.state
    if "nm" in annealed.state.strands:
        ligation_input = deepcopy(annealed.state)
        ligation_input.ligation_end("nm", annealed.state.strands["nm"].segs[0].name,
                                    kind="single-strand", polarity="5-prime", owner="substrate",
                                    text="RNA 5′ monophosphate from earlier kinase treatment")
        selected = annealed.state.strands["nm"]
        blocked = annealed.state.strands["n"]
        donor_body = role("5′ adapter body; exact oligo open", inferred=True)
        adapted_view.strand("nm", (donor_body, *selected.segs), mod3=selected.mod3,
                            label="INFERRED — conditional 5′ and 3′ adapter-bearing RNA")
        adapted_view.junction("nm", donor_body.name, selected.segs[0].name,
                              "Conditional 5′ adapter-to-RNA junction")
        adapted_view.junction("nm", selected.segs[0].name, selected.segs[-1].name,
                              "Retained conditional RNA-to-3′ adapter junction")
        adapted_view.strand("n", blocked.segs, mod5=blocked.mod5, mod3=blocked.mod3,
                            label="Susceptible RNA class; ligation occupancy at 5′ is unassigned")
        unoccupied = annealed.state.strands["unoccupied eligible RNA"]
        adapted_view.strand("eligible without 3′ adaptor", unoccupied.segs, mod3=unoccupied.mod3,
                            label="Possible RNA lacking its 3′ adapter; 5′ status unassigned")
    else:
        retained = next(iter(annealed.state.strands.values()))
        adapted_view.strand("retained control preparation", retained.segs,
                            label="Untreated-input molecules after the reference 5′ ligation")
        adapted_view.note("retained control preparation",
                          "The dual-adapter control class is expected. Exact end assignments and occupancy remain open.")
    adapted = g.product(prefix + 'kit_adapted', 'Selected dual-adapter RNA and residual reaction material',
                        K.MOLECULAR, state=adapted_view, inferred=True)
    priming_component = g.product(prefix + 'kit_ligated_rt_primer',
                                  'RT primer carried through the 5′ ligation', K.OLIGO,
                                  state=carried_primer.state, source=guide)
    g.react(prefix + 'kit_ligate5', 'Ligate the 5′ adapter in the retained mixture', S.LIGATION,
            ((annealed, R.TEMPLATE), (adapter5, R.STRUCTURAL), (ligase5, R.CATALYST),
             (carried_primer, R.STRUCTURAL)),
            (adapted, priming_component), geometry=AdapterLigationGeometry.unavailable(
                'The later guide gives the order and reagent classes. Historical adapter bodies '
                'and occupied junctions remain open.', ligation_input, adapter5.state), source=guide)
    finishing_guide = 'NEB E7330 small RNA manual v9.0 (July 2025), §§4–5, later kit reference'
    polymerase = g.product(prefix + 'kit_reverse_transcriptase', 'Kit reverse-transcriptase contribution', K.CATALYST)
    forward = g.product(prefix + 'kit_pcr_forward', 'Kit universal PCR primer class', K.OLIGO)
    reverse = g.product(prefix + 'kit_pcr_reverse', 'One index-primer contribution per reaction in the later guide; member open', K.OLIGO)
    guide_program = g.input(
        prefix + 'kit_pcr_program_reference',
        'Later guide reference: 94 °C for 30 s, 12–15 cycles at 94 °C for 15 s, '
        '62 °C for 30 s and 70 °C for 15 s, then 70 °C for 5 min. Study cycle count open.',
        K.CONDITION, inferred=True, source=finishing_guide,
    )
    pcr_mix = g.product(prefix + 'kit_pcr_mix', 'Kit PCR master mix contribution', K.CATALYST)
    g.react(prefix + 'kit_finish_inventory', 'Identify the separately supplied RT and PCR components',
            S.GENERIC, ((finishing_supplies, R.TEMPLATE),),
            (polymerase, forward, reverse, pcr_mix), changes_molecule=False, source=finishing_guide)
    precursor = Scene()
    precursor.strand('first-strand cDNA', [
        role('RT-primer region', inferred=True), role('RNA-derived DNA insert', inferred=True),
        role('region copied from 5′ adapter', inferred=True),
    ], label='INFERRED — representative first-strand preparation')
    cdna = g.product(prefix + 'kit_first_strand', 'First-strand cDNA from selected adapter-bearing RNA',
                     K.MOLECULAR, state=precursor, inferred=True)
    g.react(prefix + 'kit_reverse_transcription', 'INFERRED — copy the selected adapter-bearing RNA',
            S.REVERSE_TRANSCRIPTION,
            ((adapted, R.TEMPLATE), (priming_component, R.STRUCTURAL), (polymerase, R.CATALYST)),
            (cdna,), source=finishing_guide)
    library_view = Scene()
    library_view.strand('read-oriented strand', (
        Segment('Candidate Read 1 adapter interval', TRIM_SEEN_IN_READ1, inferred=True),
    ), label='INFERRED — read-oriented regional DNA evidence')
    library_view.note('read-oriented strand',
                      'Associated manuscript Read 1 trimming target. Its exact physical '
                      'boundary, occupancy and correspondence to a stock oligo are open.')
    library = g.product(library_id, 'Amplified DNA-library material from the named kit',
                        K.LIBRARY, state=library_view, source=TRIM_SOURCE, inferred=True)
    g.react(prefix + 'kit_pcr', 'INFERRED — amplify the first-strand preparation',
            S.PCR, ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL), (pcr_mix, R.CATALYST),
                    (guide_program, R.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(
                cdna.state, reason='The later guide establishes the reference template class. The candidate forward side is the copied 5′ adapter; the source does not qualify its historical sequence. '
                                   'The historical primer identities, contacts and product geometry remain open.'),
            source=finishing_guide)
    g.declare_reviewed_scope((prefix + 'kit_rt_primer', prefix + 'kit_adapter5', prefix + 'kit_ligase5', prefix + 'kit_5prime_inventory',
                              prefix + 'kit_anneal', prefix + 'kit_ligate5'), guide)
    g.declare_reviewed_scope((prefix + 'kit_finish_inventory', prefix + 'kit_reverse_transcription', guide_program.id, prefix + 'kit_pcr'),
                             finishing_guide)
    g.declare_reviewed_scope((library_id,), TRIM_SOURCE)
    return library


def shortening_classes(*, phosphate=False):
    scene = Scene()
    scene.strand('protected', [role('RNA ending in exposed Nm', inferred=True)],
                 label='INFERRED — protected end class', mod3='OH')
    scene.strand('susceptible', [role('Susceptible RNA, shortening extent unassigned', inferred=True)],
                 label='INFERRED — susceptible end class',
                 mod3='phosphate' if phosphate else 'OH')
    return scene


def protocol_graph():
    g=ProtocolGraph('Nm-seq — selected enriched-RNA preparation',authority=SOURCE,representation='published_instance')
    total=g.input('total_rna','Source10ugDNase-treated totalRNA',K.MOLECULAR,primary=True)
    fragmentation=g.input('fragmentation_supply','Source2uL10xRNAfragmentationreagent in20uL reaction;95C5min then2uLSTOP/ice',K.CONDITION)
    fragmented=g.product('fragmented','Source fragmented totalRNA; size/site distribution unassigned',K.MOLECULAR)
    g.react('fragment','Fragment source totalRNA',S.FRAGMENTATION,((total,R.TEMPLATE),(fragmentation,R.CONDITION)),(fragmented,))
    fragments=_clean(g,'fragment_cleanup',fragmented,'SourceRNA-Clean-and-Concentrator5; elute15uL')
    antarctic=g.input('antarctic','Source2uLAntarcticPhosphatase,10U',K.CATALYST)
    repair_buffer=g.input('repair_buffer','Source5uL10xreactionbuffer;RNA/water43uL,total50uL,37C30min',K.CONDITION)
    repaired=g.product('repaired','RNA3OH end class; internal Nm and conversionfractions unassigned',K.MOLECULAR,state=shortening_classes(),chemical_state={'RNA_ends3':('OH',),'scope':'sourceexpected endclass, not completeconversion guarantee'})
    g.react('repair3','Source3prime-end repair before OED',S.DEPHOSPHORYLATION,((fragments,R.TEMPLATE),(antarctic,R.CATALYST),(repair_buffer,R.CONDITION)),(repaired,))
    prior=_clean(g,'repair_cleanup',repaired,'PublishedProtocol1step6column; elute15uL')
    for n in (1,2,3,4,5,6,7,8,9):
        final=n==9
        periodate=g.input(f'periodate_{n}','Actual4uL200mMNaIO4,source20mM final in40uL',K.MOLECULAR)
        lysine=g.input(f'lysine_{n}','Actual4uL2MlysineHCl,pH8.5,source200mM final',K.MOLECULAR)
        condition=g.input(f'oe_program_{n}','RNA/water32uL;total40uL;37C30min withshaking/lightprotection',K.CONDITION)
        oe=g.product(f'oe_{n}','Nm-ended3OH class plus susceptible shortenedRNA3P and released residue products; mixture unquantified',K.MOLECULAR,state=shortening_classes(phosphate=True),chemical_state={'RNA_ends3':('OH','phosphate'),'Nm_path':'3OH; selected oxidation-resistant class','susceptible_path':'shortenedRNA3P plus released residue-derived products','yields':'unassigned'})
        g.react(f'oxidation_elimination_{n}','Final OE; no dephosphorylation follows' if final else f'Source OEDcycle{n}: oxidation/elimination',S.CHEMICAL_CONVERSION,((prior,R.TEMPLATE),(periodate,R.STRUCTURAL),(lysine,R.STRUCTURAL),(condition,R.CONDITION)),(oe,))
        glycol=g.input(f'ethylene_glycol_{n}','Actual2uLethylene-glycol quench reagent',K.MOLECULAR)
        quench_program=g.input(f'quench_program_{n}','SourceStep9mix/spin after ethylene-glycol addition; kinetics unassigned',K.CONDITION)
        quenched=g.product(f'quenched_{n}','Quenched source RNA/reagent/debris mixture',K.MOLECULAR,state=oe.state,chemical_state=oe.chemical_state)
        g.react(f'quench_{n}','Quench before enzyme or column processing',S.QUENCHING,((oe,R.TEMPLATE),(glycol,R.STRUCTURAL),(quench_program,R.CONDITION)),(quenched,))
        prior=quenched
        if not final:
            sap=g.input(f'rsap_{n}','Source2uLrSAP,2U',K.CATALYST)
            sap_buffer=g.input(f'rsap_buffer_{n}','Source5uL10xCutSmart plus1uLwater;50uLtotal,37C30min',K.CONDITION)
            deph=g.product(f'deph_{n}','SourceexpectedRNA3OH class with copresent released material; completenessunassigned',K.MOLECULAR,state=shortening_classes(),chemical_state={'RNA_ends3':('OH',),'scope':'selected reactionclass, conversion/debrispartitionunassigned'})
            g.react(f'dephosphorylate_{n}','Dephosphorylate directly after quench; no intervening cleanup',S.DEPHOSPHORYLATION,((prior,R.TEMPLATE),(sap,R.CATALYST),(sap_buffer,R.CONDITION)),(deph,));prior=deph
        prior=_clean(g,f'cleanup_{n}',prior,'SourceStep15column,elute32uL; final3OH/3P distinction retained' if final else 'SourceStep12RNAcolumn,elute32uL before nextcycle')
    pnk=g.input('pnk','Source1uLT4PNK3primephosphatase-minus,10U',K.CATALYST)
    atp=g.input('atp','Source5uL10mMATP,1mM final',K.MOLECULAR)
    preparation_source = 'Published Supplementary Protocol 1, MOESM3 steps 15–17'
    water = g.input('pnk_rna_water', 'Water to bring the RNA contribution to 39 µL',
                    K.CONDITION, source=preparation_source)
    pnk_input = g.product('pnk_rna_input', 'Adjusted-volume column-recovered RNA stock',
                          K.MOLECULAR, state=prior.state, chemical_state=prior.chemical_state)
    g.react('adjust_pnk_input', 'Adjust the recovered RNA volume before adding the kinase mix',
            S.GENERIC, ((prior, R.TEMPLATE), (water, R.CONDITION)), (pnk_input,),
            changes_molecule=False, source=preparation_source)
    g.declare_reviewed_scope((water.id, 'adjust_pnk_input'), preparation_source)
    pnk_buffer=g.input('pnk_buffer','Source PNK reaction buffer; 50 µL final kinase reaction',K.CONDITION)
    ready=g.product('prepared','Source5primephosphorylated RNA with final3OH/3P classes retained',K.MOLECULAR,state=end_classes(),chemical_state={'RNA_ends3':prior.chemical_state['RNA_ends3'],'end5_expected':'phosphate','scope':'selected endclasses, no completeconversion/purityclaim'})
    g.react('phosphorylate5','Source5primephosphorylation, not removal of final3primeP',S.PHOSPHORYLATION,((pnk_input,R.TEMPLATE),(pnk,R.CATALYST),(atp,R.STRUCTURAL),(pnk_buffer,R.CONDITION)),(ready,))
    kit_rna=_clean(g,'post_pnk_cleanup',ready,'ActualpublishedStep18RNAcolumn;elute8uL forlibraryprep')
    kit = g.input('kit_supply', 'Historical NEBNext E7330S small-RNA library reagent collection',
                  K.MOLECULAR, source='Published Supplementary Protocol 1, Materials and '
                  'steps 18–19. The local column eluate is the RNA template; the E7330S '
                  'collection supplies the ligation reagents.')
    adapter3_state = Scene()
    adapter3_state.strand('3′ SR adapter', (role('Historical strand order and ligating end unassigned'),))
    adapter=g.product('kit_adapter3','Sourcekit3prime-adapter class; wholepolymer/modifications/geometry unassembled',
                      K.ADAPTER,state=adapter3_state)
    ligase=g.product('kit_ligase3','Source3prime-ligation catalystclass; identity/formulation unassigned',K.CATALYST)
    remainder=g.product('kit_remaining','Remaining actualkit reagentcollection; stockcount/composition/ordering unassembled',K.MOLECULAR)
    g.react('kit_inventory', 'View co-present ligation supplies from the same kit collection', S.GENERIC,
            ((kit,R.TEMPLATE),), (adapter,ligase,remainder), changes_molecule=False)
    ligation_condition=g.input('ligation3_condition','PublishedStep19override:3prime-adapterligation overnight16C',K.CONDITION)
    ligated=g.product('ligation3_mixture','Source3prime-ligated RNA classes plus nonproductive/copresent material; occupancy/yield unassigned',K.MOLECULAR,state=end_classes(kit_rna.state, adapter.state),inferred=True,source=SOURCE)
    geometry=AdapterLigationGeometry.unavailable(
        'The retained RNA contains the reported 3′ hydroxyl and 3′ phosphate classes. '
        'The historical adapter order and occupied junctions remain open.', kit_rna.state, adapter.state)
    g.react('ligation3','Source overnight3prime-adapter ligation',S.LIGATION,((kit_rna,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),(ligation_condition,R.CONDITION)),(ligated,),geometry=geometry)
    library = _finish_small_rna_kit(g, ligated, remainder, prefix='', library_id='library')
    selected=g.product('selected_library','SelectedDNA-library contribution for source clusterpreparation; volume unassigned',K.LIBRARY,state=library.state)
    stored=g.product('library_remainder','Untransferred library stock; amount unassigned',K.LIBRARY,state=library.state)
    g.react('select_loading','Select actuallibrary-to-run contribution',S.SPLIT,((library,R.TEMPLATE),),(selected,stored),changes_molecule=False)
    g.mark_terminal(Terminal(stored.id,Disposition.UNRESOLVED,'No whole-library consumption, specific samplepool or untreated-input-control preparation is inferred.'))
    run=g.input('run_supply','Reported TruSeq Rapid PE cluster, SBS and Multiplex Sequencing Primer kit context',
                K.CONDITION)
    run_condition=g.input('run_condition','Associated-manuscript sourceHiSeq2500,10pMtemplatepersample; readlength/indexmask unassigned',K.CONDITION)
    loading=g.product('sequencing_input','Actual selectedDNA-library cluster/sequencing preparation interface',K.LIBRARY,state=selected.state)
    g.react('cluster_prep','Supply the independently selected library for HiSeq 2500 cluster generation',
            S.GENERIC,((selected,R.TEMPLATE),(run,R.CONDITION),(run_condition,R.CONDITION)),
            (loading,),changes_molecule=False,
            reason='Physical sample handoff. The manuscript gives 10 pM per sample; template hybridization and primer loading are outside the resolved geometry.')
    g.sequence(loading,SequencingPlan(acquired_roles=('Read 1','Read 2'),limitation='Associated manuscript reports pairedreads/HiSeq2500 and10pMtemplate. Exact rawlengths, sampleindexes, loadedprimers and wholelibrary geometry unassigned; R2start is sourceanalysis of capturedRNA3ends, not a derived primerlanding here.'))
    control_precursor = Scene()
    control_precursor.strand('untreated fragments', (role('Untreated RNA fragments; terminal classes open'),))
    control_rna = g.input('control_rna', 'Untreated input fragments allocated to the control library',
                          K.MOLECULAR, primary=True, state=control_precursor)
    declare_input_origin(
        g, control_rna, stage='Fragmented untreated input RNA at the small-RNA library entry',
        title='Dai et al. 2017, Nm-seq Methods', url='https://pmc.ncbi.nlm.nih.gov/articles/PMC5712428/',
        version='Associated manuscript NIHMS922173',
        source='Nm-seq Methods, PMC5712428 line 125',
        limitation='The manuscript explicitly assigns untreated input fragments to a separate kit preparation '
                   'with overnight 3′ ligation. The exact branch point from the fragmented sample and '
                   'any control-specific end handling remain unassigned.',
    )
    control_kit = g.input('control_kit_supply',
                          'Separately allocated small-RNA library kit supplies for the untreated input',
                          K.MOLECULAR)
    control_adapter_state = Scene()
    control_adapter_state.strand('control 3′ SR adapter', (
        role('Historical control adapter order and ligating end unassigned'),
    ))
    control_adapter = g.product('control_adapter3', 'Untreated-input 3′ adapter contribution',
                                K.ADAPTER, state=control_adapter_state)
    control_ligase = g.product('control_ligase3', 'Untreated-input 3′ ligation catalyst', K.CATALYST)
    control_remaining = g.product('control_kit_remaining', 'Remaining untreated-input kit supplies',
                                  K.MOLECULAR)
    g.react('control_kit_inventory', 'Identify the independent control kit contributions',
            S.GENERIC, ((control_kit, R.TEMPLATE),),
            (control_adapter, control_ligase, control_remaining), changes_molecule=False)
    control_condition = g.input('control_condition',
                                'Source overnight 3′ adapter ligation; earlier end handling remains open',
                                K.CONDITION)
    control_product = Scene()
    control_product.strand('control ligation mixture', (
        role('Untreated-input RNA, including possible adaptor-bearing molecules; junctions open'),
    ))
    control_ligated = g.product('control_ligated', 'Untreated-input 3′ ligation mixture', K.MOLECULAR,
                                state=control_product)
    g.react('control_kit_prep', 'Ligate the 3′ adapter to the untreated input overnight', S.LIGATION,
            ((control_rna, R.TEMPLATE), (control_adapter, R.STRUCTURAL),
             (control_ligase, R.CATALYST), (control_condition, R.CONDITION)),
            (control_ligated,), geometry=AdapterLigationGeometry.unavailable(
                'The manuscript reports overnight ligation. Control end handling, '
                'adapter orders and occupied contacts remain open.', control_rna.state, control_adapter.state))
    control_lib = _finish_small_rna_kit(g, control_ligated, control_remaining,
                                        prefix='control_', library_id='control_library')
    control_aliquot=g.product('control_loading_aliquot','Selected untreatedcontrol library-to-run contribution; volumeunassigned',K.LIBRARY,state=control_lib.state)
    control_rest=g.product('control_remainder','Untransferred untreatedcontrol library stock; amountunassigned',K.LIBRARY,state=control_lib.state)
    g.react('control_select_loading','Select actualcontrol library contribution',S.SPLIT,((control_lib,R.TEMPLATE),),(control_aliquot,control_rest),changes_molecule=False)
    g.mark_terminal(Terminal(control_rest.id,Disposition.UNRESOLVED,'No completecontrol endhandling or whole-stock loading is inferred.'))
    control_loading=g.product('control_sequencing_input','Actualcontrol DNA-library clusterpreparation interface',K.LIBRARY,state=control_aliquot.state)
    g.react('control_cluster_prep','Supply the independently selected untreated library for cluster generation',
            S.GENERIC, ((control_aliquot,R.TEMPLATE),(run,R.CONDITION),(run_condition,R.CONDITION)),
            (control_loading,),changes_molecule=False,
            reason='Physical sample handoff. The manuscript leaves instrument loading route and sample pooling unresolved.')
    g.sequence(control_loading,SequencingPlan(acquired_roles=('Read 1','Read 2'),limitation='Associated-manuscript untreatedinput control: pairedreads andHiSeq2500 context. Earliercontrolendhandling, exactcycle/indexmask, finalstrand and actualrun/poolgrouping unassembled.'))
    g.declare_reviewed_scope(SOURCE_INVENTORY,SOURCE)
    return g.require_publishable()


# Curator-selected source counts: eight OED rounds plus one final OE, not graph enumeration.
SOURCE_INVENTORY=('control_rna','control_kit_supply','control_kit_inventory','control_condition','control_kit_prep','control_select_loading','control_remainder','control_cluster_prep','control_sequencing_input','total_rna','fragmentation_supply','fragment','fragment_cleanup_column','fragment_cleanup','antarctic','repair_buffer','repair3','repair_cleanup_column','repair_cleanup',
 'pnk','atp','pnk_buffer','phosphorylate5','post_pnk_cleanup_column','post_pnk_cleanup','kit_supply','kit_inventory','ligation3_condition','ligation3','select_loading','library_remainder','run_supply','run_condition','cluster_prep','sequencing_input')+tuple(prefix+str(n)for n in (1,2,3,4,5,6,7,8,9)for prefix in ('periodate_','lysine_','oe_program_','oxidation_elimination_','ethylene_glycol_','quench_program_','quench_'))+tuple('cleanup_'+str(n)+suffix for n in (1,2,3,4,5,6,7,8,9)for suffix in ('','_column'))+tuple(prefix+str(n)for n in (1,2,3,4,5,6,7,8)for prefix in ('rsap_','rsap_buffer_','dephosphorylate_'))


# Source model assay, not a genomic template or the RNA-library input.
MODEL_RNA='ACGCGCACCCCCU'


def mechanism_workflow():
    protected=EndPath(MODEL_RNA,frozenset({len(MODEL_RNA)-1}))
    susceptible=EndPath(MODEL_RNA)
    def scene(p,q):
        sc=Scene()
        for key,path,label in (('protected',p,'Source model: terminal Um'),('susceptible',q,'Source model: terminal U')):
            parts=[Segment('source model RNA',path.rna,'insert',inferred=True)]
            sc.strand(key,parts,label=label,mod3=path.end3)
            if key=='protected':sc.note(key,'Terminal U retains 2′-O-methyl; no vicinal-diol oxidation in this selected path')
            if path.released:sc.note(key,'Released terminal-residue-derived material remains copresent until physical cleanup')
        return sc
    w=Workflow(MolecularState('INFERRED — one conditional cycle on the published synthetic 13-mers',tuple(scene(protected,susceptible).rows())),track_graph=False)
    protected,susceptible=protected.oxidize(),susceptible.oxidize()
    w.react('Oxidation: susceptible terminal ribose → dialdehyde',scene(protected,susceptible).rows(),
            name='INFERRED — mechanistic intermediate, not a separate new reagent addition',
            note='Terminal Um lacks the required 2′,3′ vicinal diol. The unmodified terminal U can enter the periodate oxidation path. This reference shows conditional chemistry, not quantitative conversion or the source tissue library.')
    protected,susceptible=protected.eliminate(),susceptible.eliminate()
    w.react('Elimination: remove one terminal residue; leave RNA 3′phosphate',scene(protected,susceptible).rows(),
            name='INFERRED — shortened RNA retains a nonligatable 3′end',
            note='EndPath carries the released residue record; shortening does not mean its products have already been physically removed. Oxidation and elimination occur within the source incubation rather than requiring another fictional enzyme addition.')
    protected,susceptible=protected.dephosphorylate(),susceptible.dephosphorylate()
    w.react('Dephosphorylation: restore 3′OH for another cycle',scene(protected,susceptible).rows(),
            name='INFERRED — protected RNA unchanged; susceptible RNA one residue shorter',
            note='Phosphatase enables another OED round. The preparative final OE deliberately omits this step. The published synthetic assay uses 10 mM periodate; this does not change the main library recipe’s 20 mM periodate condition.')
    return w


def render_page():
    from page import head,info
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection
    return assemble_page(protocol_graph(),(head('Nm-seq — terminal enrichment of2prime-O-methylatedRNA'),'<div class="wrap" data-protocol-complete="true"><h1>Nm-seq</h1>',
      '<p class="research-notes"><a href="01_nm_seq.html">Research notes</a></p>',info('<a href="https://doi.org/10.1038/nmeth.4294">Published SupplementaryProtocol1 and associated Nm-seq manuscript</a>'),
      '<h2>Expose protected RNA ends, then build a DNA library</h2>',
      '<p>The selected preparation fragments10µg totalRNA and repairs3′ends. Eight oxidation–elimination–dephosphorylation cycles progressively remove susceptible terminal residues. A final oxidation/elimination omits dephosphorylation, leaving different3′end classes. PNK adds5′phosphate without removing the final3′block, followed by actual column cleanup, overnight3′adapterligation and the source smallRNA-kit library workflow.</p>',
      info('INFERRED — molecular classes below do not assign biological RNA sequences, Nm sites or complete reaction conversion. The separate 13-mer demonstration uses source synthetic model oligos, not the preparative RNA library. Exact historical kit polymers and run masks remain unassembled.'),
      WorkflowSection('Preparation, molecule by molecule'),
      '<h2>Why terminal methylation stops shortening</h2>',workflow_panel(mechanism_workflow()),
      panel(end_classes().rows(),caption='Source end classes after finalOE/PNK: selected Nm-ended3′OH versus susceptible shortened3′P. This is not a literal genomic sequence or a prediction of perfect enrichment/ligation.'),
      '<h2>Source wording and version boundaries</h2>',
      '<p>The published protocol controls the preparation:20mMperiodate and30minPNK. Its section heading says5′phosphorylation, whileStep16calls the ATP/PNK reaction5′dephosphorylation. The model uses the heading and ATP-supported kinase direction; the printed wording difference is retained. The associated manuscript uses10mMperiodate in a synthetic-model assay and describes60minPNK for Nm-seq. These values are not imported into the selected supplementary route. Different experimental contexts and unreconciled versions are not declared errors in a reconciled final paper.</p>',
      '<h2>Known finishing stages, unassembled kit geometry</h2>',
      '<p>PublishedStep18purifies the PNKreaction and elutes8µL before Step19libraryconstruction with NEBNextE7330S. The3′ligation override is16°Covernight. The sequencing library is a source-positive DNA product; individual historical adapters, later RT/PCR/workups and whole-library geometry remain unassembled. The fluorescent synthetic ligation-control adapter is not substituted for sequencing reagents. Kit inventories are collections, not invented premixes.</p>',
      '<p>The <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC6397781/#S6">later optimized Nm-seq protocol</a> specifies randomized adapter ends, an ATCACG interval on the 3′ adapter and a distinct SR RT primer dilution. Copying that interval can distinguish adapter-primed cDNA in the optimized workflow. The selected original Step 19 workflow supplies the kit and the overnight 3′ ligation override. The later orders and dilution describe their own workflow.</p>',
      '<p>The associated manuscript reports HiSeq2500 pairedreads with10pMtemplate. The candidate Read 1 adapter interval is the associated manuscript’s trimming target in read orientation. Its physical position and complete oligo remain open. Raw cycle/index masks and exact runprimers remain unassigned. The associated manuscript separately reports untreated input libraries. Their independent kit workflow shows the reported overnight 3′ ligation and later guide-reference steps. Earlier control end handling, historical reagent identity and run grouping remain open. Enrichment and a read-end pileup do not directly establish modification stoichiometry, site identity, specificity or yield.</p>',
      '</div>'))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=EndPath('ACGU',frozenset({1}));q=p.cycle().cycle()
    c('two cycles expose internal Nm and conserve released sequence',(q.rna,q.released,q.end3),('AC',('U','G'),'OH'))
    c('terminal Nm halts selected progressive shortening',q.cycle(),q)
    unmodified=EndPath('ACGU').oxidize().eliminate()
    c('final OE without phosphatase leaves unligatable RNA3′p',(unmodified.rna,unmodified.end3,unmodified.ligatable3),('ACG','phosphate',False))
    c('physical cleanup removes released material only',unmodified.cleanup().rna,unmodified.rna)
    try:unmodified.oxidize();bad=False
    except ValueError:bad=True
    c('3′phosphate cannot enter next diol oxidation without repair',bad,True)
    original=Source(sources_root()/'nm-seq__10.1038+nmeth.4294'/'nmeth.4294_41592_2017_BFnmeth4294_MOESM3_ESM.pdf.txt','publisher Supplementary Protocol1')
    if have(c,original,label='original protocol checks'):
        text=' '.join(original.path.read_text().split())
        c('source repeats OED seven additional times','Repeat steps 7-12 seven more times.' in text,True)
        c('source explicitly excludes final dephosphorylation','not perform dephosphorylation (steps 10-11)' in text,True)
        c('actual publishedfinishing explicitly constructs smallRNAlibrary','Use RNA from step 18 to construct a small RNA library using NEBNext' in text,True)
    model_source=Source(sources_root()/'nm-seq__10.1038+nmeth.4294'/'nmeth.4294_PMC5712428.xml.txt','Associated manuscript, synthetic13-mer oxidation assay')
    if have(c,model_source,label='source model RNA transcription'):
        c('mechanism reference RNA is the source synthetic13-mer',MODEL_RNA in model_source.path.read_text(),True)
        trim_method = next((line for line in model_source.path.read_text().splitlines()
                            if 'removed from R1 (forward)' in line), '')
        c('Read 1 interval matches the manuscript trim target',
          TRIM_SEEN_IN_READ1 in ''.join(trim_method.split()), True)
    g=protocol_graph()
    c('eight rounds repair and final ninthOE preserves blocking',sum(k.startswith('dephosphorylate_')for k in g.steps),8)
    c('source post-PNK purification feeds actual ligation',[p.material for p in g.steps['ligation3'].inputs if p.role is R.TEMPLATE],['post_pnk_cleanup_rna'])
    c('sourceATP is separate from PNKcatalyst',any(p.material=='atp' and p.role is R.STRUCTURAL for p in g.steps['phosphorylate5'].inputs),True)
    c('post-PNK cleanup preserves blocked3P RNAclass',g.materials['post_pnk_cleanup_rna'].chemical_state['RNA_ends3'],('OH','phosphate'))
    c("Cleanup preserves the modeled ligation precursor",
      g.materials["post_pnk_cleanup_rna"].state is g.materials["prepared"].state, True)
    c("Blocked class retains its phosphate after the conditional ligation",
      g.materials["ligation3_mixture"].state.strands["n"].mod3, "phosphate")
    c('sourcekitfinishing produces actual libraryclass',g.materials['library'].kind,K.LIBRARY)
    c('sequencingdoesnot target preparedRNA',tuple(g.sequencing),('sequencing_input','control_sequencing_input'))
    c('untreatedcontrol doesnot pass through OED',g.steps['control_kit_prep'].inputs[0].material,'control_rna')
    c('untransferred library remains explicit',g.terminals['library_remainder'].disposition,Disposition.UNRESOLVED)
    c.report()
if __name__=='__main__':selftest()
