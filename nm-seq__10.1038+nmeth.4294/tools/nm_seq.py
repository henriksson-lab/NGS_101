"""Source-selected Nm-seq chemistry with qualified actual library finishing."""
from copy import deepcopy
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan
from chemdraw import Construct,Scene,Segment,MolecularState,Workflow,workflow_panel,feature,revcomp
from protocol_model import role
from protocol_handoff import declare_input_origin
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PCRPrimer
from illumina import TRIM_SEEN_IN_READ1,P5,P7,P7_RC,TRUSEQ_READ2
SOURCE='Dai et al.2017 DOI10.1038/nmeth.4294; published SupplementaryProtocol1 steps1–19 controls the selected preparation; associated manuscript NIHMS922173 supplies qualified mechanism/sequencing context, not final procedural equivalence.'
PAGE_FILE='nm-seq.html'
TRIM_SOURCE = 'Associated manuscript PMC5712428, Identification of Nm sites in the transcriptome, line 133'
READ2_TRIM = "GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT"
# INFERRED standard NEBNext small-RNA oligos. Supplementary Protocol 1 step 19 names
# E7330S; the E7300 v5.0 manual (May 2018) component table prints the shared SR oligos.
# The manuscript prints the same 3′ adaptor body (rApp...-Alexa488) for its gel assay,
# and both published trimming targets equal the resulting library ends.
KIT_ORDERS = 'NEB E7300 manual v5.0 (May 2018), oligo table; SR oligos shared with E7330S'
SR_ADAPTER_3 = "AGATCGGAAGAGCACACGTCT"          # 5′-rApp ... -NH2-3′
SR_RT_PRIMER = "AGACGTGTGCTCTTCCGATCT"
SR_ADAPTER_5_DNA = "GTTCAGAGTTCTACAGTCCGACGATC"    # supplied as RNA
SR_PRIMER = P5 + SR_ADAPTER_5_DNA[:21]             # final A after a phosphorothioate
SAMPLE_INDEX = feature("nmseq.nebnext.sample_index", "sample_index", "unknown")


def adapter3_scene():
    sc = Scene()
    sc.strand('3′ SR adapter', (Segment('NEBNext 3′ SR adaptor', SR_ADAPTER_3, inferred=True),),
              mod5='rApp', mod3='NH2', label='INFERRED — NEBNext 3′ SR adaptor')
    sc.ligation_end('3′ SR adapter', 'NEBNext 3′ SR adaptor', kind='single-strand',
                    polarity='5-prime', owner='adapter', text='preadenylated 5′ end')
    return sc


def adapter5_segment():
    return Segment('NEBNext 5′ SR adaptor (RNA)', SR_ADAPTER_5_DNA.replace('T', 'U'), inferred=True)


def adapter5_scene():
    sc = Scene()
    sc.strand('5′ SR adapter', (adapter5_segment(),), mod3='OH',
              label='INFERRED — NEBNext 5′ SR RNA adaptor')
    sc.ligation_end('5′ SR adapter', adapter5_segment().name, kind='single-strand',
                    polarity='3-prime', owner='adapter', text='3′ hydroxyl')
    return sc


def rt_primer_segment():
    return Segment('NEBNext SR RT primer', SR_RT_PRIMER, inferred=True)


def index_primer():
    return Construct((Segment('P7', P7, 'p7', inferred=True),
                      Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                              feature=SAMPLE_INDEX),
                      Segment('index primer arm', TRUSEQ_READ2, 'r2', inferred=True)),
                     name='NEBNext index primer family')


def final_library():
    return Construct((
        Segment('P5', P5, 'p5', inferred=True),
        Segment('5′ SR adaptor-derived DNA', SR_ADAPTER_5_DNA, inferred=True),
        Segment('RNA-derived insert', 'X' * 20, placeholder=True, inferred=True),
        Segment('3′ SR adaptor-derived DNA', SR_ADAPTER_3, inferred=True),
        Segment('index primer arm (copy)', revcomp(TRUSEQ_READ2)[len(SR_ADAPTER_3):], 'r2', inferred=True),
        Segment('i7 sample index (copy)', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                feature=SAMPLE_INDEX),
        Segment('P7 (copy)', P7_RC, 'p7', inferred=True)),
        name='Nm-seq NEBNext small-RNA library')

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
              mod3="NH2" if ligated else "OH")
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
    rt_primer = g.product(prefix + 'kit_rt_primer', 'NEBNext SR RT primer', K.OLIGO,
                          state=Construct((rt_primer_segment(),), name='NEBNext SR RT primer'),
                          inferred=True, source=KIT_ORDERS)
    adapter5 = g.product(prefix + 'kit_adapter5', 'NEBNext 5′ SR adaptor', K.ADAPTER,
                         state=adapter5_scene(), inferred=True, source=KIT_ORDERS)
    ligase5 = g.product(prefix + 'kit_ligase5', 'Kit T4 RNA ligase 1 class', K.CATALYST, source=guide)
    finishing_supplies = g.product(prefix + 'kit_finishing_supplies', 'Other kit finishing supplies', K.MOLECULAR)
    g.react(prefix + 'kit_5prime_inventory', 'Identify the subsequent supplies in the kit collection',
            S.GENERIC, ((remainder, R.TEMPLATE),),
            (rt_primer, adapter5, ligase5, finishing_supplies), changes_molecule=False, source=guide)
    selected_name = 'nm' if 'nm' in ligated.state.strands else next(iter(ligated.state.strands))
    hybrid = deepcopy(ligated.state)
    hybrid.anneal('SR RT primer', (rt_primer_segment(),), to=selected_name,
                  pair=('NEBNext SR RT primer', 'NEBNext 3′ SR adaptor'),
                  label='INFERRED — SR RT primer on the 3′ adaptor')
    annealed = g.product(prefix + 'kit_annealed', 'Ligation material with the RT primer hybridized to the 3′ adapter',
                         K.MOLECULAR, state=hybrid, inferred=True)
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
        donor_body = adapter5_segment()
        adapted_view.strand("nm", (donor_body, *selected.segs), mod3=selected.mod3,
                            label="INFERRED — 5′ and 3′ NEBNext adaptor-bearing RNA")
        adapted_view.anneal('SR RT primer', (rt_primer_segment(),), to='nm',
                            pair=('NEBNext SR RT primer', 'NEBNext 3′ SR adaptor'))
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
        retained = annealed.state.strands[selected_name]
        donor_body = adapter5_segment()
        adapted_view.strand("retained control preparation", (donor_body, *retained.segs),
                            mod3=retained.mod3,
                            label="INFERRED — 5′ and 3′ NEBNext adaptor-bearing input RNA")
        adapted_view.junction("retained control preparation", donor_body.name, retained.segs[0].name,
                              "5′ adapter-to-RNA junction")
        adapted_view.anneal('SR RT primer', (rt_primer_segment(),), to="retained control preparation",
                            pair=('NEBNext SR RT primer', 'NEBNext 3′ SR adaptor'))
        adapted_view.note("retained control preparation",
                          "Representative class with a ligatable 3′ hydroxyl; occupancy remains open.")
    adapted = g.product(prefix + 'kit_adapted', 'Selected dual-adapter RNA and residual reaction material',
                        K.MOLECULAR, state=adapted_view, inferred=True)
    priming_component = g.product(prefix + 'kit_ligated_rt_primer',
                                  'RT primer carried through the 5′ ligation', K.OLIGO,
                                  state=carried_primer.state, source=guide)
    g.react(prefix + 'kit_ligate5', 'Ligate the 5′ adapter in the retained mixture', S.LIGATION,
            ((annealed, R.TEMPLATE), (adapter5, R.STRUCTURAL), (ligase5, R.CATALYST),
             (carried_primer, R.STRUCTURAL)),
            (adapted, priming_component), geometry=AdapterLigationGeometry.known(
                'single-strand', ligation_input, adapter5.state,
                statement='T4 RNA ligase 1 joins the 5′ SR adaptor 3′ hydroxyl to the RNA 5′ '
                          'monophosphate. INFERRED: the NEBNext 5′ SR adaptor printed in the E7300 '
                          'v5.0 oligo table, shared by the E7330S set named in step 19.'), source=guide)
    finishing_guide = 'NEB E7330 small RNA manual v9.0 (July 2025), §§4–5, later kit reference'
    polymerase = g.product(prefix + 'kit_reverse_transcriptase', 'Kit reverse-transcriptase contribution', K.CATALYST)
    forward = g.product(prefix + 'kit_pcr_forward', 'NEBNext SR primer for Illumina', K.OLIGO,
                        state=Construct((Segment('P5', P5, 'p5', inferred=True),
                                         Segment('SR primer footprint', SR_ADAPTER_5_DNA[:21], inferred=True,
                                                 note='Phosphorothioate before the 3′ A.')),
                                        name='NEBNext SR primer'), inferred=True, source=KIT_ORDERS)
    reverse = g.product(prefix + 'kit_pcr_reverse', 'One NEBNext index primer per reaction; member not reported',
                        K.OLIGO, state=index_primer(), inferred=True, source=KIT_ORDERS)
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
        rt_primer_segment(), role('RNA-derived DNA insert', inferred=True),
        Segment('copy of 5′ SR adaptor', revcomp(SR_ADAPTER_5_DNA), inferred=True),
    ], label='INFERRED — representative first-strand cDNA')
    cdna = g.product(prefix + 'kit_first_strand', 'First-strand cDNA from selected adapter-bearing RNA',
                     K.MOLECULAR, state=precursor, inferred=True)
    g.react(prefix + 'kit_reverse_transcription', 'INFERRED — copy the selected adapter-bearing RNA',
            S.REVERSE_TRANSCRIPTION,
            ((adapted, R.TEMPLATE), (priming_component, R.STRUCTURAL), (polymerase, R.CATALYST)),
            (cdna,), source=finishing_guide)
    final = final_library()
    library_view = Scene.duplex(list(final), label='INFERRED — NEBNext small-RNA library')
    library = g.product(library_id, 'Amplified DNA-library material from the named kit',
                        K.LIBRARY, state=library_view, chemical_state=final, source=TRIM_SOURCE, inferred=True)
    g.react(prefix + 'kit_pcr', 'INFERRED — amplify the first-strand preparation',
            S.PCR, ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL), (pcr_mix, R.CATALYST),
                    (guide_program, R.CONDITION)), (library,),
            geometry=PCRGeometry.exact(
                final, PCRPrimer('NEBNext SR primer', SR_PRIMER, anneal_nt=21, inferred=True),
                PCRPrimer('NEBNext index primer', index_primer().top(), anneal_nt=len(SR_RT_PRIMER), inferred=True),
                statement='INFERRED NEBNext SR and index primers. The SR primer pairs with the copied '
                          '5′ adaptor; the index primer arm pairs with the RT-primer interval. Both '
                          'published trimming targets equal the resulting library ends.'),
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
    adapter=g.product('kit_adapter3','NEBNext 3′ SR adaptor (inferred standard kit oligo)',
                      K.ADAPTER,state=adapter3_scene(),inferred=True,source=KIT_ORDERS)
    ligase=g.product('kit_ligase3','Source3prime-ligation catalystclass; identity/formulation unassigned',K.CATALYST)
    remainder=g.product('kit_remaining','Remaining actualkit reagentcollection; stockcount/composition/ordering unassembled',K.MOLECULAR)
    g.react('kit_inventory', 'View co-present ligation supplies from the same kit collection', S.GENERIC,
            ((kit,R.TEMPLATE),), (adapter,ligase,remainder), changes_molecule=False)
    ligation_condition=g.input('ligation3_condition','PublishedStep19override:3prime-adapterligation overnight16C',K.CONDITION)
    ligated=g.product('ligation3_mixture','Source3prime-ligated RNA classes plus nonproductive/copresent material; occupancy/yield unassigned',K.MOLECULAR,state=end_classes(kit_rna.state, adapter.state),inferred=True,source=SOURCE)
    geometry=AdapterLigationGeometry.known(
        'single-strand', kit_rna.state, adapter.state,
        statement='Only the retained 3′ hydroxyl class can accept the preadenylated adaptor; the 3′ '
                  'phosphate class is blocked. INFERRED: the NEBNext 3′ SR adaptor '
                  '(5′-rApp, 3′-NH2), whose body the manuscript also prints for its gel assay.')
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
    control_adapter = g.product('control_adapter3', 'Untreated-input NEBNext 3′ SR adaptor contribution',
                                K.ADAPTER, state=adapter3_scene(), inferred=True, source=KIT_ORDERS)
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
    control_insert = role('Untreated input RNA with a 3′ hydroxyl', inferred=True)
    control_adapter_seg = adapter3_scene().strands['3′ SR adapter'].segs[0]
    control_product.strand('control ligation mixture', (control_insert, control_adapter_seg),
                           mod3='NH2', label='INFERRED — 3′-adaptor-bearing input class')
    control_product.junction('control ligation mixture', control_insert.name, control_adapter_seg.name,
                             'RNA 3′–adaptor 5′ bond')
    control_product.note('control ligation mixture', 'Input molecules with other 3′ ends remain unligated; '
                         'control end handling is not reported.')
    control_ligated = g.product('control_ligated', 'Untreated-input 3′ ligation mixture', K.MOLECULAR,
                                state=control_product, inferred=True)
    g.react('control_kit_prep', 'Ligate the 3′ adapter to the untreated input overnight', S.LIGATION,
            ((control_rna, R.TEMPLATE), (control_adapter, R.STRUCTURAL),
             (control_ligase, R.CATALYST), (control_condition, R.CONDITION)),
            (control_ligated,), geometry=AdapterLigationGeometry.known(
                'single-strand', control_rna.state, control_adapter.state,
                statement='The manuscript reports overnight ligation. INFERRED: the NEBNext 3′ SR '
                          'adaptor joins input RNA with a 3′ hydroxyl; control end handling is not reported.'))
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
    from page import head, info
    from chemdraw import panel, protocol_graph_panels
    from protocol_views import HandoffSection, assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["sequencing_input"]
    reads = (
        read_spec("Read 1", plan.read_lengths.get("Read 1"),
                  "RNA-derived library read with a published adapter trim target", "include"),
        read_spec("Read 2", plan.read_lengths.get("Read 2"),
                  "The start is used to locate captured RNA 3′ ends", "include"),
    )
    return assemble_page(graph, (
        head("Nm-seq — RNA 2′-O-methylation"),
        '<div class="wrap" data-protocol-complete="true"><h1>Nm-seq</h1>',
        '<p><a href="https://doi.org/10.1038/nmeth.4294">Published protocol and manuscript</a> · '
        '<a href="01_nm_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(reads, "Paired-end HiSeq 2500. For the selected enriched library, "
                        "the first aligned base of Read 2 identifies the captured RNA 3′ end. "
                        "Exact cycles, the index member and loaded sequencing primers are not reported."),
        panel(graph.materials["library"].state.rows(),
              caption="INFERRED — NEBNext small-RNA library ends from the E7300 v5.0 oligo table. "
                      "Both published trimming targets match these ends; the index member is not reported."),
        '<p>The <a href="https://doi.org/10.1038/nmeth0318-226c">2018 corrigendum</a> reports '
        'that mispriming in this original library produced false-positive mRNA calls and the '
        'reported AGAUC motif. It describes revised adapters for mRNA analysis. The original '
        'preparation shown here retains its published rRNA application.</p>',
        '<h2>How terminal methylation changes what enters the library</h2>',
        '<p>Eight shortening cycles progressively expose resistant RNA ends. A final '
        'oxidation and elimination step leaves a 3′ phosphate on susceptible ends. '
        'The retained 3′ hydroxyl marks the class that can accept the adapter.</p>',
        info('The published phosphorylation heading and Step 16 use opposite words '
             'for the ATP/PNK reaction. The model follows the heading and adds a 5′ '
             'phosphate. Manuscript assay conditions describe a separate context.'),
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("oe_9", "cleanup_8_rna"),
            ("prepared", "pnk_rna_input"),
            ("ligation3_mixture", "post_pnk_cleanup_rna"),
            ("kit_adapted", "kit_annealed"),
            ("library", "kit_adapted"),
        )),
        '<details><summary>Untreated control library source</summary>',
        HandoffSection(), '</details>',
        '<details><summary>Terminal methylation mechanism</summary>',
        workflow_panel(mechanism_workflow()),
        panel(end_classes().rows(), caption="INFERRED — resistant 3′ hydroxyl and susceptible 3′ phosphate classes."),
        '</details>',
        '<details><summary>Historical kit and later protocol</summary>',
        '<p>The published protocol uses 20 mM periodate and 30 min PNK. The manuscript '
        'uses 10 mM periodate in the synthetic assay and describes 60 min PNK for Nm-seq. '
        'Step 19 specifies E7330S with overnight 3′ adapter ligation at 16 °C. '
        'The <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC6397781/#S6">optimized protocol</a> '
        'describes randomized adapter ends, an ATCACG interval on the 3′ adapter and '
        'a distinct SR RT primer dilution for its own workflow.</p>',
        '</details></div>',
    ))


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
        trim_targets = trim_method.split('adaptor sequences ', 1)[-1].split(' were removed', 1)[0]
        c('Both read intervals match the manuscript trimming targets in order',
          tuple(''.join(target.split()) for target in trim_targets.split(' and ')),
          (TRIM_SEEN_IN_READ1, READ2_TRIM))
    lib=final_library().top()
    c('Read 1 trimming target follows the insert in the inferred library',
      lib.split('X'*20,1)[1].startswith(TRIM_SEEN_IN_READ1),True)
    c('Read 2 trimming target is the reverse complement of the inferred 5′ library end',
      revcomp(lib.split('X'*20,1)[0]),READ2_TRIM)
    manual=Source(sources_root()/'nm-seq__10.1038+nmeth.4294'/'source_pdf_6eacc5a50f5893acd9df.pdf.txt','NEB E7300 manual v5.0 oligo table')
    if have(c,manual,label='NEBNext SR oligo transcription'):
        flat=''.join(manual.path.read_text().split())
        c('3′ SR adaptor order','5´-rApp'+SR_ADAPTER_3+'-NH2-3´' in flat,True)
        c('SR RT primer order','5´-'+SR_RT_PRIMER+'-3´' in flat,True)
        c('5′ SR adaptor order','5´-'+''.join('r'+b for b in SR_ADAPTER_5_DNA.replace('T','U'))+'-3´' in flat,True)
        c('SR primer order','5´-'+SR_PRIMER[:-1]+'-s-'+SR_PRIMER[-1]+'-3´' in flat,True)
        c('index primer family arm','GAGAT'+'CGTGAT'+TRUSEQ_READ2[:-1]+'-s-T-3´' in flat,True)
    if have(c,model_source,label='manuscript 3′ adaptor body'):
        c('manuscript gel-assay adaptor shares the 3′ SR body','rApp'+SR_ADAPTER_3+'-Alexa488' in ''.join(model_source.path.read_text().split()),True)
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
