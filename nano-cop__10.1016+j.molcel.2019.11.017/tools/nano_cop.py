"""nano-COP native-RNA tail and supportive-cDNA states, qualified to inspected manuscript."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph, MaterialKind, InputRole, StepKind, Terminal, Disposition
from adapter_ligation import AdapterLigationGeometry
SOURCE = ('Drexler et al. 2020, doi:10.1016/j.molcel.2019.11.017, accepted manuscript JATS 54–56, 160, 176; '
          'published STAR Methods p. e4 and published Table S4.')
NATIVE_PREP = 'Drexler et al. 2020, published STAR Methods p. e4, Oxford Nanopore direct RNA library preparation and sequencing.'


@dataclass(frozen=True)
class NativeRNA:
    artificial_tail: str='none'
    supporting_cdna: bool=False
    splint: str='none'
    def __post_init__(self):
        if self.artificial_tail not in {'none','A','I'}: raise ValueError('native tail identity must remain A or inosine, never generic DNA')
        if self.splint not in {'none','T10','C10'}: raise ValueError('unknown source splint')
        if self.splint=='C10' and self.artificial_tail!='I': raise ValueError('C10 branch requires the explicitly selected poly(I) RNA')
    @property
    def sequenced_polymer(self): return 'RNA'
    def tailed(self,kind):
        if self.artificial_tail!='none' or kind not in {'A','I'}: raise ValueError('select one explicit source tail route')
        return replace(self,artificial_tail=kind)
    def ligated(self):
        if self.artificial_tail=='none': raise ValueError('unassigned endogenous tail in no-tailing control is not a universally ligatable substrate')
        return replace(self,splint='C10' if self.artificial_tail=='I' else 'T10')
    def reverse_transcribed(self):
        if self.splint=='none': raise ValueError('source RT follows adapter ligation')
        return replace(self,supporting_cdna=True)


def tailed_rna_view(tail):
    from chemdraw import Scene
    from protocol_model import role

    scene = Scene()
    parts = poly_i_reference_parts() if tail == "I" else [
        role("native transcript"), role(f"poly({tail}) tail; length unknown"),
    ]
    scene.strand("tailed RNA", parts, label="Native RNA with the source-reported 3′ tail",
                 mod3="OH" if tail == "I" else "")
    return scene


def splint_region_view(tail):
    from chemdraw import Scene, Segment

    base = "C" if tail == "I" else "T"
    scene = Scene()
    scene.strand("splint", [Segment("recognition tract", base * 10)],
                 label=f"Local {base}10 tract; stock flanks and pairing extent open")
    return scene


def deplete_rrna(graph, purified):
    reference = ('Drexler et al., library preparation; Illumina Ribo-Zero 15066012 v02, '
                 'Hybridize Probes and Remove rRNA; Thermo Fisher MAN0007159 Rev. 4.0, pp. 5–6.')
    probes = graph.input('rrna_probes', 'rRNA-depletion probes from the selected named kit',
                         MaterialKind.OLIGO)
    hybrid = graph.product('rrna_hybrid', 'RNA after selective hybridization to depletion probes',
                           MaterialKind.MOLECULAR)
    graph.react('rrna_hybridize', 'Hybridize the rRNA-depletion probes',
                StepKind.HYBRIDIZATION,
                ((purified, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL)),
                (hybrid,), source=reference)
    beads = graph.input('rrna_kit', 'Magnetic capture beads from Ribo-Zero Gold or RiboMinus v2',
                        MaterialKind.SELECTION)
    depleted = graph.product('depleted', 'Retained supernatant enriched for non-ribosomal RNA',
                             MaterialKind.MOLECULAR, chemical_state=NativeRNA())
    removed = graph.product('rrna_material', 'Excluded bead-bound material containing rRNA–probe complexes',
                            MaterialKind.WASTE)
    graph.react('rrna_deplete', 'Recover the unbound RNA after magnetic depletion',
                StepKind.AFFINITY_CAPTURE,
                ((hybrid, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (depleted, removed), source=reference)
    graph.discard(removed, 'Excluded by magnetic separation. Capture completeness remains open.')
    graph.declare_reviewed_scope(('rrna_probes', 'rrna_hybridize', 'rrna_kit', 'rrna_deplete'),
                                 reference)
    return depleted


def recover_biotinylated_rna(graph, tagged):
    source = "Drexler et al., STAR Methods, 4sU-labeled RNA purification, JATS line 160"
    organic = graph.input("tag_recovery", "Chloroform/isoamyl alcohol in the phase-lock extraction",
                          MaterialKind.MOLECULAR, source=source)
    spin = graph.input("tag_phase_spin", "Phase-lock centrifugation", MaterialKind.CONDITION)
    aqueous = graph.product("tagged_aqueous", "RNA-containing aqueous fraction", MaterialKind.MOLECULAR)
    phases = graph.product("tagging_phases", "Excluded organic phase and interphase", MaterialKind.WASTE)
    graph.react("extract_tagged", "Transfer the aqueous RNA fraction after phase separation",
                StepKind.EXTRACTION, ((tagged, InputRole.TEMPLATE), (organic, InputRole.STRUCTURAL),
                                      (spin, InputRole.CONDITION)), (aqueous, phases), source=source)
    graph.discard(phases, "Outside the transferred aqueous fraction")
    alcohol = graph.input("tag_isopropanol", "Isopropanol for RNA precipitation", MaterialKind.CONDITION)
    recovered = graph.product("clean_tagged_rna", "Recovered RNA before affinity capture", MaterialKind.MOLECULAR)
    supernatant = graph.product("tagging_waste", "Excluded precipitation liquid", MaterialKind.WASTE)
    graph.react("recover_tagged", "Precipitate and recover the transferred RNA",
                StepKind.CLEANUP, ((aqueous, InputRole.TEMPLATE), (alcohol, InputRole.CONDITION)),
                (recovered, supernatant), source=source)
    graph.discard(supernatant, "Outside the recovered RNA fraction")
    graph.declare_reviewed_scope(("tag_recovery", "tag_phase_spin", "extract_tagged",
                                  "tag_isopropanol", "recover_tagged"), source)
    return recovered


def graph_for_tail(tail):
    if tail not in {'A','I','none'}: raise ValueError('source branches are A,I,none')
    g=ProtocolGraph('nano-COP — '+tail+' tail branch',authority=SOURCE,representation='published_instance')
    rna=g.input('labelled_chr_rna','chromatin-associated RNA after8min4sU pulse and fractionation',MaterialKind.MOLECULAR,primary=True)
    reagent=g.input('biotin_hpdp','EZ-Link Biotin-HPDP reaction24°C1.5h',MaterialKind.CONDITION)
    tagged=g.product('biotin_mixture','biotinylated RNA plus soluble reaction products',MaterialKind.MOLECULAR)
    g.react('biotinylate','4sU-dependent biotinylation; retain reaction mixture before separation',StepKind.CHEMICAL_CONVERSION,
            ((rna,InputRole.TEMPLATE),(reagent,InputRole.CONDITION)),(tagged,))
    clean = recover_biotinylated_rna(g, tagged)
    beads=g.input('streptavidin','μMACS streptavidin beads',MaterialKind.SELECTION)
    bound=g.product('bound_rna','biotinylated4sU RNA on streptavidin',MaterialKind.MOLECULAR)
    unbound = g.product('unbound', 'Affinity flow-through', MaterialKind.WASTE)
    g.react('capture', 'Capture biotin-treated RNA on streptavidin', StepKind.AFFINITY_CAPTURE,
            ((clean, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (bound, unbound))
    g.discard(unbound, 'Separated affinity flow-through.')
    washed = g.product('washed_rna', 'Washed bead-bound RNA', MaterialKind.MOLECULAR)
    wash_waste = g.product('wash_waste', 'Separated column washes', MaterialKind.WASTE)
    g.react('wash_capture', 'Wash three times at 65 °C and three times at room temperature',
            StepKind.CLEANUP, ((bound, InputRole.TEMPLATE),), (washed, wash_waste))
    g.discard(wash_waste, 'Separated column washes.')
    dtt=g.input('dtt','0.1M DTT elution',MaterialKind.CONDITION)
    eluate=g.product('released_rna','DTT-eluted RNA-containing mixture; no RNA-base rewrite',MaterialKind.MOLECULAR)
    g.react('release','DTT release of selected RNA',StepKind.CHEMICAL_CONVERSION,
            ((washed,InputRole.TEMPLATE),(dtt,InputRole.CONDITION)),(eluate,))
    purified=g.product('purified_rna','miRNeasy-purified RNA with on-column DNase',MaterialKind.MOLECULAR,chemical_state=NativeRNA())
    reject=g.product('purification_waste','column and cleanup reject',MaterialKind.WASTE)
    g.react('purify','miRNeasy cleanup after elution',StepKind.CLEANUP,((eluate,InputRole.TEMPLATE),),(purified,reject));g.discard(reject,'Physical column reject')
    depleted = deplete_rrna(g, purified)
    endpoint=depleted
    if tail!='none':
        enzyme=g.input('pap','yeast poly(A) polymerase37°C30min' if tail=='I' else 'E.coli PAP/NEB37°C1h (unperturbed branch)',MaterialKind.CATALYST)
        ntp=g.input('ntp','ITP' if tail=='I' else 'ATP required for poly(A) synthesis; exact buffer not curated',MaterialKind.MOLECULAR,inferred=tail=='A')
        tailed_state=NativeRNA().tailed(tail)
        tailed=g.product('tailed','native RNA with artificial poly('+tail+') tail; tail length unassigned',MaterialKind.MOLECULAR,chemical_state=tailed_state,state=tailed_rna_view(tail))
        g.react('tail','Source enzymatic RNA tailing',StepKind.TAILING,
                ((depleted,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST),(ntp,InputRole.STRUCTURAL)),(tailed,))
        ligation_input = g.product('ligation_input', '500 ng RNA selected for adapter ligation',
                                   MaterialKind.MOLECULAR, state=tailed.state,
                                   chemical_state=tailed_state)
        remainder = g.product('tail_stock_remainder', 'Any untransferred tailed RNA stock',
                              MaterialKind.MOLECULAR, state=tailed.state,
                              chemical_state=tailed_state)
        g.react('ligation_allocate', 'Select RNA from the tailed stock for adapter ligation',
                StepKind.SPLIT, ((tailed, InputRole.TEMPLATE),), (ligation_input, remainder),
                changes_molecule=False, source=NATIVE_PREP)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The original does not give the total recovered mass or any remaining stock fate.'))
        adapter=g.input('adapter','custom C10 splinted adapter (TableS4)' if tail=='I' else 'SQK-RNA001/002 T10 splinted adapter',MaterialKind.ADAPTER,state=splint_region_view(tail))
        ligase=g.input('ligase','T4 DNA ligase',MaterialKind.CATALYST)
        joined_state=tailed_state.ligated()
        joined=g.product('adapter_rna','RNA with source splinted3′adapter; full adapter sequence unreviewed',MaterialKind.MOLECULAR,chemical_state=joined_state)
        g.react('ligate','Source3′ adapter ligation15min at room temperature',StepKind.LIGATION,
                ((ligation_input,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(joined,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The source reports tail recognition. Full adapter oligos, joining ends and the occupied register remain open.',
                    ligation_input.state,adapter.state), source=NATIVE_PREP)
        rt=g.input('rt','SuperScript III',MaterialKind.CATALYST)
        rt_primer=g.input('rt_primer','source RT primer role; exact kit oligo identity unreviewed',MaterialKind.OLIGO,inferred=True)
        endpoint=g.product('supported_rna','native RNA with supportive cDNA; RNA is the sequenced polymer',MaterialKind.MOLECULAR,chemical_state=joined_state.reverse_transcribed())
        g.react('supportive_rt','Source supportive RT; resulting cDNA is not sequenced',StepKind.REVERSE_TRANSCRIPTION,
                ((joined,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(endpoint,))
    g.mark_terminal(Terminal(endpoint.id,Disposition.UNRESOLVED,'Source SQK-RNA001/002 motor-adapter attachment, complete chemical state and acquisition geometry remain unreviewed; no current ONT kit substituted.'))
    g.declare_reviewed_scope(('labelled_chr_rna','biotin_hpdp','biotinylate','streptavidin','capture','dtt','release','purify'),SOURCE)
    return g

def protocol_graph(): return selected_graph()

def selftest():
    from checks import Check
    c=Check();s=NativeRNA().tailed('I').ligated().reverse_transcribed()
    c('inosine tail retains C10 recognition and native RNA readout after supportive RT',
      (s.artificial_tail,s.splint,s.supporting_cdna,s.sequenced_polymer),('I','C10',True,'RNA'))
    try: NativeRNA().ligated()
    except ValueError: rejected=True
    else: rejected=False
    c('no-tail control does not invent universal adapter-compatible native ends',rejected,True)
    c('poly(A) branch retains separate T10 state',graph_for_tail('A').materials['supported_rna'].chemical_state.splint,'T10')
    c.report()



PAGE_FILE='nano_cop.html'
SELECTED_SCOPE=('labelled_chr_rna','hpdp','tag_conditions','biotinylate','streptavidin','capture_conditions','capture','capture_hot_buffer','capture_hot_wash','capture_ambient_buffer','capture_ambient_wash','dtt','release_conditions','release','column_reagents','bind_column','column_dnase','digest_column_dna','purify','pap','itp','tail_conditions','tail','ligation_allocate','custom_adapter_stock','adapter_inventory','adapter_buffer','adapter_prepare','ligase','ligation_supplies','ligation_conditions','ligate','ssiii','rt_supplies','supportive_rt','first_xp','support_clean','loaded_motor_adapter','motor_inventory','motor_ligation_supplies','motor_ligate','second_xp','motor_clean','elution_buffer','elute','running_buffer','mix_running','loading_allocate','flowcell','loaded_rna')

TABLE_S4 = ("Drexler et al. (2020), published Table S4, "
            "https://dhmg.amu.edu.pl/uploads/molcell2022.pdf#page=44")
OLIGO_A = "GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC"
OLIGO_C10_BODY = "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCC"
C10_LENGTH = 10


def custom_adapter_parts():
    from chemdraw import Segment, revcomp

    stem = max(length for length in range(1, len(OLIGO_A) + 1)
               if OLIGO_C10_BODY.endswith(revcomp(OLIGO_A[:length])))
    ligating = [
        Segment("Oligo A paired 5′ core", OLIGO_A[:stem]),
        Segment("Oligo A 3′ overhang (RMX ligation contact, inferred)", OLIGO_A[stem:]),
    ]
    splint = [
        Segment("C10 oligo 5′ tail (probable tether site, inferred)", OLIGO_C10_BODY[:-stem]),
        Segment("C10 oligo paired core", OLIGO_C10_BODY[-stem:]),
        Segment("C10 recognition tract", "C" * C10_LENGTH),
    ]
    return ligating, splint


def poly_i_reference_parts():
    from chemdraw import Segment
    from protocol_model import role

    return [
        role("native transcript"),
        role("remaining poly(I) tail, length unassigned"),
        Segment("terminal poly(I) reference window", "I" * C10_LENGTH,
                placeholder=True, inferred=True),
    ]


def c10_adapter_scene(*, acceptor=False, sealed=False, retained_rna=None):
    from chemdraw import Scene

    ligating, splint = custom_adapter_parts()
    transcript = (poly_i_reference_parts() if retained_rna is None
                  else retained_rna.strands["tailed RNA"].segs)
    scene = Scene()
    a_name = "native RNA–oligo A" if sealed else "oligo A"
    scene.strand(a_name, [*transcript, *ligating] if sealed else ligating,
                 label="Native RNA sealed to oligo A" if sealed else "5′-phosphorylated oligo A",
                 mod5="" if sealed else "p")
    scene.anneal("C10 oligo", splint, to=a_name,
                 pair=(splint[1].name, ligating[0].name),
                 unpaired=(splint[0].name, splint[-1].name),
                 label="C10 splint")
    if acceptor and not sealed:
        scene.anneal("native RNA", transcript, to="C10 oligo",
                     pair=(transcript[-1].name, splint[-1].name), mod3="OH",
                     unpaired=(transcript[-1].name,), above=True,
                     label="INFERRED terminal window on the poly(I) RNA")
        scene.ligation_end(a_name, ligating[0].name, kind="splinted", polarity="5-prime")
        scene.ligation_end("native RNA", transcript[-1].name, kind="splinted",
                           polarity="3-prime", owner="substrate")
    if sealed:
        scene.junction(a_name, transcript[-1].name, ligating[0].name,
                       "INFERRED RNA 3′ to oligo A 5′ bond")
    if acceptor or sealed:
        scene.note("C10 oligo", "Inferred poly(I)/C10 contact. Native register and tail length are unknown.")
    return scene


def prepared_rna_scene(*, supportive_cdna=False, motor_donor=None, retained=None):
    from protocol_model import role

    scene = c10_adapter_scene(sealed=True) if retained is None else deepcopy(retained)
    if supportive_cdna:
        scene.strand('supportive cDNA', [role('RNA-templated cDNA; copied span unspecified')],
                     label='Supportive cDNA region; priming connectivity unassigned', rev=True)
    if motor_donor is not None:
        adapter = motor_donor.strands['sequencing adapter']
        scene.strand('sequencing adapter', adapter.segs, label='Attached motor-adapter component')
        scene.component('sequencing adapter', adapter.segs[0].name, adapter.segs[-1].name,
                        'Preloaded motor carried with this adapter')
        scene.note('sequencing adapter', 'Reactive ends and the joined strand are unresolved.')
    return scene


def motor_ligation_geometry(retained, donor):
    return AdapterLigationGeometry.unavailable(
        'The source reports ligation to the cleaned RT preparation. Garalde et al. show '
        'attachment at the first adapter overhang in their reference design. The selected '
        'poly(I) preparation still has unassigned motor-adapter ends and covalent register.',
        retained, donor)



def selected_graph():
    from protocol_graph import MaterialKind as K,InputRole as R,StepKind as S,SequencingPlan
    g=ProtocolGraph('nano-COP — source poly(I) native-RNA sequencing',authority=SOURCE,representation='published_instance')
    def inp(k,label,kind=K.MOLECULAR,**kw):return g.input(k,label,kind,**kw)
    def clean(k,x,supply,label):
        keep=g.product(k+'_kept',label+' retained RNA-containing material; recovery/carryover unassigned',K.MOLECULAR,
                       state=x.state, chemical_state=x.chemical_state)
        waste=g.product(k+'_waste','Actual '+label+' physical rejects',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),(supply,R.CONDITION if supply.kind is K.CONDITION else R.SELECTION)),(keep,waste));g.discard(waste,'Actual source physical workup; no perfect molecular depletion asserted');return keep
    rna=inp('labelled_chr_rna','Source prepared4sU-labelled chromatin-associated RNA;8min pulse/fractionation upstream of this boundary',primary=True)
    hpdp=inp('hpdp','Actual EZ-Link Biotin-HPDP molecular contribution:20percent stock1mg/ml inDMF; occupancy unassigned')
    cond=inp('tag_conditions','Source1ugRNA/10ul,10percent biotinylation buffer100mMTris7.5/10mMEDTA;24C1.5h800rpm dark',K.CONDITION)
    tagged=g.product('tagged','Biotin-treated4sU RNA with freeHPDP/reaction products; detailed adduct occupancy unassembled',K.MOLECULAR)
    g.react('biotinylate','Source4sU-dependent biotin treatment',S.CHEMICAL_CONVERSION,((rna,R.TEMPLATE),(hpdp,R.STRUCTURAL),(cond,R.CONDITION)),(tagged,))
    x = recover_biotinylated_rna(g, tagged)
    bead=inp('streptavidin','Source microMACS streptavidin bead contribution at2:1volume relation',K.SELECTION)
    capture_conditions = inp('capture_conditions', 'Mix for 15 min at 24 °C and 800 rpm', K.CONDITION)
    kept = g.product('bound_rna', 'Streptavidin-associated biotin-treated RNA', K.MOLECULAR)
    waste = g.product('capture_waste', 'Separated affinity flow-through', K.WASTE)
    g.react('capture', 'Capture biotin-treated RNA and transfer the bead mixture to the µMACS column',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (bead, R.SELECTION),
                                 (capture_conditions, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Separated affinity flow-through.')
    hot_wash = inp('capture_hot_buffer', 'µMACS wash buffer at 65 °C', K.CONDITION)
    kept = clean('capture_hot_wash', kept, hot_wash, 'Wash the captured beads three times at 65 °C')
    ambient_wash = inp('capture_ambient_buffer', 'µMACS wash buffer at room temperature', K.CONDITION)
    kept = clean('capture_ambient_wash', kept, ambient_wash, 'Wash the beads three times at room temperature')
    dtt=inp('dtt','Source0.1MDTT molecular reductant forRNA release; detailed reducedadduct unassembled')
    release_conditions=inp('release_conditions','Source0.1MDTT elution; exact time/temperature unassigned',K.CONDITION)
    released=g.product('released','DTT-releasedRNA andreaction components; no RNA-base rewrite to unmodifiedU',K.MOLECULAR)
    residual=g.product('capture_residual','Residual bead-associated material after sourceelution; amount/finalfate unassigned',K.MOLECULAR)
    g.react('release','Source DTT release from captured preparation',S.CHEMICAL_CONVERSION,((kept,R.TEMPLATE),(dtt,R.STRUCTURAL),(release_conditions,R.CONDITION)),(released,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residual affinity material outside represented RNA continuation'))
    column = inp('column_reagents', 'Source miRNeasy Micro column supplies', K.SELECTION)
    column_bound = g.product('column_bound', 'Nucleic acids retained on the column', K.MOLECULAR)
    g.react('bind_column', 'Bind the recovered nucleic acids to the column', S.BINDING,
            ((released, R.TEMPLATE), (column, R.SELECTION)), (column_bound,))
    dnase = inp('column_dnase', 'Source on-column DNase I', K.CATALYST)
    digested = g.product('column_digested', 'Column-associated RNA and DNA digestion products',
                         K.MOLECULAR)
    g.react('digest_column_dna', 'Treat the bound material with DNase I', S.DIGESTION,
            ((column_bound, R.TEMPLATE), (dnase, R.CATALYST)), (digested,))
    purified = g.product('purified', 'Recovered RNA; residual material unquantified', K.MOLECULAR)
    reject = g.product('column_reject', 'Excluded column material and wash fractions', K.WASTE)
    g.react('purify', 'Recover RNA from the column', S.CLEANUP,
            ((digested, R.TEMPLATE),), (purified, reject))
    g.discard(reject, 'Physical column rejects.')
    depleted = deplete_rrna(g, purified)
    pap=inp('pap','Actual source yeast poly(A)polymerase forpoly(I)route',K.CATALYST);itp=inp('itp','Actual source inosine triphosphate substrate; dose unassigned')
    tc=inp('tail_conditions','Source37C30min; historical manufacturer-internal recipe not reconstructed',K.CONDITION)
    tailed=g.product('tailed','NativeRNA withartificialpoly(I)tail plusreactioncomponents; length/occupancy unassigned',K.MOLECULAR,chemical_state=NativeRNA().tailed('I'),state=tailed_rna_view('I'))
    g.react('tail','Source poly(I)tailing',S.TAILING,((depleted,R.TEMPLATE),(pap,R.CATALYST),(itp,R.STRUCTURAL),(tc,R.CONDITION)),(tailed,))
    chosen=g.product('ligation_input','Actual source500ngRNA contribution foradapterligation; amount relative totailingstock unassigned',K.MOLECULAR,state=tailed.state)
    rest=g.product('rna_stock','Untransferred RNA stock class; amount/presence/finalfate unassigned',K.MOLECULAR)
    g.react('ligation_allocate','Select source500ngRNA forligation without assumingwhole-stock transfer',S.SPLIT,((tailed,R.TEMPLATE),),(chosen,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'RNA stock outside selectedligationcontribution'))
    from chemdraw import Construct
    oligos = inp('custom_adapter_stock', 'Source oligo A and C10 oligo supplies; packaging unassigned',
                 K.ADAPTER, source=TABLE_S4)
    ab=inp('adapter_buffer','Source adapter1.4uM,10mMTris7.5/50mMNaCl;95Cthen slowcool toroomtemperature',K.CONDITION)
    a_parts, c10_parts = custom_adapter_parts()
    oa = g.product('oligo_a_component', 'Table S4 ONT_oligoA, supplied with 5′ phosphate',
                   K.OLIGO, state=Construct(a_parts), source=TABLE_S4)
    ob = g.product('oligo_b_component', 'Table S4 ONT_oligoC_C10, called ONT_oligoB_C10 in Methods',
                   K.OLIGO, state=Construct(c10_parts), source=TABLE_S4)
    g.react('adapter_inventory','Named oligo components; stockcount and packagingunassigned, notextra freshaddition',S.GENERIC,((oligos,R.TEMPLATE),),(oa,ob),changes_molecule=False)
    adapter = g.product('custom_adapter', 'Annealed custom C10-splinted adapter',
                        K.ADAPTER, state=c10_adapter_scene(), source=TABLE_S4)
    g.react('adapter_prepare','Source custom adapter annealing',S.HYBRIDIZATION,((oa,R.TEMPLATE),(ob,R.STRUCTURAL),(ab,R.CONDITION)),(adapter,))
    ligase=inp('ligase','Actual source T4DNA ligaseM0202M; exactligationstockvolume unassigned',K.CATALYST)
    ligsup=inp('ligation_supplies','Actual source ligation molecular supplies; internal recipe and stockpackaging unassigned')
    lc=inp('ligation_conditions','Source15min roomtemperature',K.CONDITION)
    geometry = AdapterLigationGeometry.known(
        "splinted", c10_adapter_scene(acceptor=True, retained_rna=chosen.state),
        statement="Published Table S4 and the RNA002 sequence-specific RTA reference "
        "support the inferred RNA 3′-OH to oligo A 5′-phosphate interface. The full "
        "native occupied poly(I)/C10 register remains unassigned.")
    joined=g.product('adapter_rna','Adapter-ligated native RNA mixture with an inferred local junction',K.MOLECULAR,
                     state=c10_adapter_scene(sealed=True, retained_rna=chosen.state),
                     chemical_state=NativeRNA().tailed('I').ligated())
    g.react('ligate','INFERRED junction — ligate the C10 adapter to poly(I) RNA',S.LIGATION,((chosen,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),(ligsup,R.STRUCTURAL),(lc,R.CONDITION)),(joined,),geometry=geometry)
    ssiii=inp('ssiii','Actual source SuperScriptIII supportive RT',K.CATALYST)
    rtsup = inp('rt_supplies', 'RT supplies, including unassigned priming and nucleotide contributions',
                source=NATIVE_PREP)
    supported = g.product('supported_rna', 'Adapter-bearing native RNA with supportive cDNA',
                          K.MOLECULAR, state=prepared_rna_scene(supportive_cdna=True, retained=joined.state),
                          chemical_state=joined.chemical_state.reverse_transcribed())
    g.react('supportive_rt', 'Copy native RNA into supportive cDNA', S.REVERSE_TRANSCRIPTION,
            ((joined, R.TEMPLATE), (ssiii, R.CATALYST), (rtsup, R.STRUCTURAL)),
            (supported,), source=NATIVE_PREP)
    x=clean('support_clean',supported,inp('first_xp','Actual first AgencourtRNACleanXP purification',K.SELECTION),'Source cleanup aftersupportiveRT')
    from chemdraw import Scene
    from protocol_model import role
    motor_donor = Scene()
    adapter_region = role('ONT RNA Adapter (RMX) kit component; ONT publishes no RMX strand sequence; it ligates at the Oligo A 3′ overhang (inferred)')
    motor_donor.strand('sequencing adapter', [adapter_region],
                      label='Adapter component of the preloaded sequencing stock')
    loaded_stock = deepcopy(motor_donor)
    loaded_stock.component('sequencing adapter', adapter_region.name, adapter_region.name,
                           'Preloaded motor carried with the adapter')
    loaded=inp('loaded_motor_adapter','Actual source sequencing-adapter preparation with preloaded motor; RNA001/002 sample assignment unassigned',
               K.ADAPTER, state=loaded_stock, source=NATIVE_PREP)
    ad=g.product('motor_adapter_component','Adapter component of same actual preloaded stock; ordered strands unresolved',
                 K.ADAPTER, state=motor_donor, source=NATIVE_PREP)
    motor=g.product('motor_component','Copresent preloadedmotorprotein component ofsameactualstock; identity/stoichiometry unassembled',K.MOLECULAR)
    g.react('motor_inventory','Inventory components ofONEsourcepreloadedmotor-adapterstock, notfreshseparateproteinaddition',S.GENERIC,((loaded,R.TEMPLATE),),(ad,motor),changes_molecule=False)
    ms=inp('motor_ligation_supplies','Actual source motor-adapter ligation supplies; freshenzymeidentity/dose/packaging not assigned')
    prepared = g.product('motor_rna', 'Motor-adapter-ligated native RNA with supportive cDNA',
                         K.MOLECULAR, state=prepared_rna_scene(motor_donor=ad.state, retained=x.state),
                         chemical_state={'polymer': 'RNA', 'sequenced_polymer': 'RNA',
                                         'supporting_cDNA': 'copresent, not sequenced',
                                         'motor': 'preloaded protein; exact occupied junction unassigned'})
    g.react('motor_ligate', 'Ligate the sequencing adapter carrying its preloaded motor', S.LIGATION,
            ((x, R.TEMPLATE), (ad, R.STRUCTURAL), (motor, R.STRUCTURAL), (ms, R.STRUCTURAL)),
            (prepared,), source=NATIVE_PREP, geometry=motor_ligation_geometry(x.state, ad.state))
    x=clean('motor_clean',prepared,inp('second_xp','Actual second AgencourtRNACleanXP purification',K.SELECTION),'Source secondRNAcleanup')
    eb=inp('elution_buffer','Actual source ElutionBuffer contribution; exactvolume/composition unassigned')
    eluted=g.product('eluted','RNA sequencing preparation resuspended in Elution Buffer',
                     K.MOLECULAR,state=x.state,chemical_state=x.chemical_state)
    g.react('elute','Source resuspension inElutionBuffer',S.GENERIC,((x,R.TEMPLATE),(eb,R.STRUCTURAL)),(eluted,),changes_molecule=False)
    rb=inp('running_buffer','Actual source RNA RunningBuffer; exactvolume/composition unassigned')
    library=g.product('rna_library','Prepared native RNA library with motor adapter and supportive cDNA',
                      K.LIBRARY,state=eluted.state,chemical_state=eluted.chemical_state)
    g.react('mix_running','Source RNA RunningBuffer mixing',S.GENERIC,((eluted,R.TEMPLATE),(rb,R.STRUCTURAL)),(library,),changes_molecule=False)
    load=g.product('loaded_rna','Selected contribution of motor-prepared RNA library',
                   K.LIBRARY,state=library.state,chemical_state=library.chemical_state)
    rem=g.product('library_stock','Any untransferred library stock',
                  K.LIBRARY,state=library.state,chemical_state=library.chemical_state)
    g.react('loading_allocate','Select actual flowcellloadingcontribution',S.SPLIT,((library,R.TEMPLATE),),(load,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Stock outside selectedload'))
    flow=inp('flowcell','Actual primedFLO-MIN106 flowcell; primingvolume/kitrecipe unassigned',K.CONDITION)
    # Flowcell is an acquisition condition, not an additional biochemical molecule or new copy.
    on_flowcell=g.product('sequencing_rna','Native RNA library applied to the flow cell',
                          K.LIBRARY,state=load.state,chemical_state=load.chemical_state)
    g.react('load_flowcell','Apply the RNA library to the primed FLO-MIN106 flow cell',
            S.GENERIC,((load,R.TEMPLATE),(flow,R.CONDITION)),(on_flowcell,),changes_molecule=False)
    g.sequence(on_flowcell, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Variable-length native RNA read from the RNA 3′ end toward its 5′ end'},
        limitation='The study reports 48 hours of MinKNOW direct RNA acquisition on FLO-MIN106. '
                   'Historical kit assignment and exact native read-start chemistry remain open.',
    ))
    g.declare_reviewed_scope(SELECTED_SCOPE+('load_flowcell','sequencing_rna'),SOURCE)
    return g.require_publishable()

def render_page():
    from chemdraw import panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["sequencing_rna"]
    final = graph.materials["sequencing_rna"].state
    retained = workflow_from_protocol_graph(
        graph, "motor_rna", stop_steps={"rrna_deplete"},
        omit_unchanged={"ligation_allocate", "support_clean"},
    )
    return assemble_page(graph, (
        head('nano-COP'),
        '<main class="wrap" data-protocol-complete="true"><h1>nano-COP</h1>'
        '<p>The poly(I) branch directly sequences 4sU-selected chromatin RNA.</p>'
        '<p><a href="https://doi.org/10.1016/j.molcel.2019.11.017">Drexler et al. (2020)</a> '
        '· <a href="01_nano_cop.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The pore feeds the <strong>native RNA</strong> from its tailed 3′ end '
        'toward its 5′ end. At the boundary with the artificial tail, the mapped '
        'nascent RNA 3′ end estimates the polymerase position. The upstream '
        'RNA sequence records which introns have been spliced. The cDNA supports '
        'RNA threading. Exact read-start chemistry remains open.</p>',
        panel(final.rows(), cls="long", caption="Native RNA and its sequencing complex"),
        '<h2>From the RNA 3′ end to the motor-bearing complex</h2>',
        '<p>Affinity selection retains RNA carrying the 4sU mark. After rRNA '
        'depletion, poly(I) tailing provides a contact for the C10 splint, which brings '
        'the custom oligo to the tailed RNA’s 3′ end.</p>',
        '<p>Table S4 names the splint ONT_oligoC_C10. STAR Methods calls it '
        'ONT_oligoB_C10. The local ligation register is inferred from the printed order.</p>',
        workflow_panel(retained, cls="long"),
        '<details><summary>Run settings and the native read start</summary>',
        read_spec_table((
            read_spec('Sequencing output', 'variable', plan.read_uses["Read 1"], 'include'),
        ), 'FLO-MIN106 records native RNA during the reported 48-hour run. '
           'The supportive cDNA remains a separate strand. Exact native '
           'read-start chemistry is open.'),
        '</details>',
        '<details><summary>Full affinity selection, library workup and flow-cell loading</summary>',
        protocol_graph_panels(graph, collapse_precursors=True),
        '</details>',
        '<details><summary>Published oligo table and historical kit scope</summary>',
        info('The accepted manuscript and published STAR Methods agree on the selected poly(I) '
             'library-preparation steps. The <a href="https://dhmg.amu.edu.pl/uploads/molcell2022.pdf#page=44">'
             'published Table S4</a> gives the oligo orders. Sample-specific kit assignments, '
             'supportive-cDNA priming and motor-adapter reactive ends remain open. The production '
             'route shown uses poly(I); alternatives are documented in the research notes.'),
        '</details></main>',
    ))


_prefix_selftest=selftest
def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    _prefix_selftest()
    c=Check();g=protocol_graph()
    c('Source preparation produces an RNA library, not sequenced supportingDNA',tuple(g.materials[k].chemical_state['polymer'] for k in g.sequencing),('RNA',))
    c('Cleanup follows supportiveRT',g.steps['support_clean'].inputs[0].material,'supported_rna')
    c('First source ligation consumes selected500ngcontribution',g.steps['ligate'].inputs[0].material,'ligation_input')
    c('Motor adapter andprotein derivefromthe samepreloadedstock',g.steps['motor_inventory'].outputs,('motor_adapter_component','motor_component'))
    c('Second cleanup follows motoradapterattachment',g.steps['motor_clean'].inputs[0].material,'motor_rna')
    c('Library stock retained outside acquisition',g.terminals['library_stock'].disposition,Disposition.UNRESOLVED)
    c('Normal publicationgate',g.publication_problems(),[])
    source=Source(sources_root()/'nano-cop__10.1016+j.molcel.2019.11.017'/'j.molcel.2019.11.017_PMC7060811.xml.txt','AssociatedAM176')
    if have(c,source):
        text=' '.join(source.path.read_text().split())
        for label,needle in [('Actualmotoradapter','sequencing adapter with preloaded motor protein'),('PhysicalRNAreadout','The resulting cDNA does not get sequenced'),('Acquisition48h','sequenced using MINKNOW software for 48 hours')]:c(label,needle in text,True)
    c.report()
if __name__=='__main__':selftest()
