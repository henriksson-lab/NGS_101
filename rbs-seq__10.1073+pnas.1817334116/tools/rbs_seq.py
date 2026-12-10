"""Provisional RBS-seq main/SI model: physical RNA versus complementary copying."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene,Segment,Workflow,revcomp,workflow_from_protocol_graph,workflow_panel
from illumina import P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from page import head, info
from protocol_graph import DepositedReadLayout, SourceClaim, SourceCoverage, SourceDiscrepancy, AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from protocol_views import deposited_read_layouts, render_annotations
from protocol_model import role
from seqprimers import ReadContent, read_spec_table
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
SOURCE='Khoddami et al.2019 DOI10.1073/pnas.1817334116; published main/SI Methodspp3–6/9–11; correction 10.1073/pnas.1905628116 adds a funding acknowledgment'


PAGE_FILE = 'rbs-seq.html'
TITLE = 'RBS-seq — RNA bisulfite sequencing'
LEGACY_GUIDE = 'Illumina Small RNA v1.5 Sample Prep Guide 15002615 Rev. E, September 2010'
FIVE_PRIME_ADAPTER = Segment('Candidate Illumina 5′ RNA adapter',
                             TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), inferred=True)


def five_prime_adapter_scene():
    scene = Scene()
    scene.strand('5′ adapter', [FIVE_PRIME_ADAPTER], mod3='OH')
    scene.ligation_end('5′ adapter', FIVE_PRIME_ADAPTER.name,
                       kind='single-strand', polarity='3-prime', owner='adapter')
    return scene


def selected_ligated_rna():
    scene = Scene()
    insert = Segment('RNA insert', '[RNA fragment]', placeholder=True)
    adapter3 = Segment('3′ adapter', '[3′ adapter identity unresolved]', placeholder=True)
    scene.strand('Selected ligated RNA', [FIVE_PRIME_ADAPTER, insert, adapter3])
    scene.junction('Selected ligated RNA', FIVE_PRIME_ADAPTER.name, insert.name, '5′ adapter junction')
    return scene


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['adapter3_prepared']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('linked3', 'Attach the 3′ adapter to the recovered RNA',
         'The Methods describe the junction. The printed kit and trimming evidence leave the native adapter identity open.'),
        ('linked5', 'Attach the candidate 5′ RNA adapter',
         'The candidate bases match the reverse complement of the second published trimming string.'),
        ('hybrid', 'Copy the modified RNA into cDNA',
         'The selected full copy retains the candidate 5′ adapter interval. A pseudouridine-associated deletion is a copied read outcome.'),
        ('ampure_kept', 'Amplify and recover the cDNA library',
         'The selected duplex retains the candidate adapter copy and the RNA-derived interval. PCR contacts remain open.'),
        ('library', 'Separate the duplex strands for sequencing',
         'Both strand classes remain in the loaded library. Both acquired mates supply transcript-derived sequence.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_rbs_seq.html">Research notes</a></p>',
        info('Private preview of the bisulfite-treated poly(A) RNA route. '
             'INFERRED — the displayed 5′ RNA adapter matches the legacy Illumina '
             'sequence and the reverse complement of the source’s second trimming string. '
             'The full study oligo order remains unresolved.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both mates supply RNA-derived sequence. After bisulfite treatment, retained C '
        'supports candidate m⁵C, and a copied deletion supports candidate pseudouridine. '
        'The m¹A analysis compares mismatches in treated and untreated libraries.</p>',
        read_spec_table(
            (ReadContent(role, str(plan.read_lengths[role]), 'Poly(A)-RNA-derived cDNA',
                         plan.read_uses[role]) for role in plan.acquired_roles),
            'The SI describes paired 101-cycle sequencing. Primer contacts and index '
            'acquisition remain unresolved.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<p>The preparative SI names the v1.5 3′ adapter. The first trimming string '
        'matches the distinct TruSeq RA3 prefix. The selected RNA 3′ junction is shown '
        'with its native adapter sequence open.</p>',
        '<h2>Library preparation from end-repaired RNA</h2>',
        workflow_panel(retained),
        '<details><summary>Matched bisulfite-treated poly(A) RNA archive</summary>',
        deposited_read_layouts(plan), '</details>',
        '<details><summary>Full poly(A) RNA preparation and separate lane loading</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Separate Bioanalyzer measurements</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'initial_rna_measured',
                                                    stop_steps={'initial_rna_qc_split'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(graph, 'library_qc_assayed',
                                                    stop_steps={'library_qc_allocate'}), reference=True),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        info('The poly(A) analysis trims adapter sequence before Novoalign mapping against '
             'standard and bisulfite hg19 indexes that include scaffolds and splice junctions. '
             'A separate reference is used when realigning reads from classes of repetitive small RNAs.'),
        '</main>',
    ))

@dataclass(frozen=True)
class RNA:
    residues: tuple[str,...]
    origins: tuple[str,...]=()
    heat_mg_conditioned: bool=False
    def __post_init__(self):
        if not self.origins:object.__setattr__(self,'origins',self.residues)
        allowed={'A':{'A'},'C':{'C','U'},'G':{'G'},'U':{'U'},'m5C':{'m5C'},'m1A':{'m1A','m6A'},'m6A':{'m6A'},'Psi':{'Psi','PsiBS'}}
        if not self.residues or len(self.residues)!=len(self.origins) or any(o not in allowed or n not in allowed[o] for o,n in zip(self.origins,self.residues)):raise ValueError('explicit retained RNA residue lineage and selected source chemistry required')
    def bs_processed(self):
        changes={'C':'U','m1A':'m6A','Psi':'PsiBS'}
        return replace(self,residues=tuple(changes.get(r,r) for r in self.residues))
    def condition_heat_mg(self):return replace(self,heat_mg_conditioned=True)
    def copy_selected(self,*,skip=frozenset(),native_m1a_choices=None):
        if not isinstance(skip,frozenset):raise ValueError('explicit immutable skipped template positions required')
        if any(type(i) is not int or not 0<=i<len(self.residues) or self.residues[i]!='PsiBS' for i in skip):raise ValueError('this selected bypass class concerns explicit adduct positions only')
        if skip and not self.heat_mg_conditioned:raise ValueError('selected source bypass explanation requires post-BS heat/Mg qualification; other assay regimes outside model')
        choices={} if native_m1a_choices is None else native_m1a_choices
        comp={'A':'T','C':'G','G':'C','U':'A','m5C':'G','m6A':'T','Psi':'A','PsiBS':'A'};bases=[]
        for i,r in enumerate(self.residues):
            if i in skip:continue
            if r=='m1A':
                if choices.get(i) not in {'A','C','G','T'}:raise ValueError('native m1A first-strand choice must be explicit, not predicted')
                bases.append(choices[i])
            else:bases.append(comp[r])
        return Copy(self,''.join(reversed(bases)),skip)

@dataclass(frozen=True)
class Copy:
    template: RNA
    dna5to3: str
    skipped: frozenset[int]
    def __post_init__(self):
        if set(self.dna5to3)-set('ACGT') or len(self.dna5to3)+len(self.skipped)!=len(self.template.residues):raise ValueError('selected complementary copy must retain template-coordinate accounting')
    @property
    def reference_oriented(self):return revcomp(self.dna5to3)

POLYA_SPIN = 'https://www.neb.com/en-us/protocols/isolation-of-mrna-s1560'


def prepare_rna(g, fraction, bs):
    source = 'Published SI, Preparation of RNA samples, pp. 4–5'
    total = g.input('dnase_treated_rna', 'HeLa total RNA after source DNase treatment and QC',
                    K.MOLECULAR, primary=True)
    branches = {
        label: g.product('allocated_'+label.lower(), label+' preparation aliquot', K.MOLECULAR)
        for label in ('polyA', 'ribo_depleted', 'small')
    }
    g.react('allocate_total_rna', 'Allocate DNase-treated RNA to three independent preparations',
            S.SPLIT, ((total,R.TEMPLATE),), tuple(branches.values()), source=source)
    for label, material in branches.items():
        if label != fraction:
            g.mark_terminal(Terminal(material.id, Disposition.UNRESOLVED,
                                     'Distinct source preparation outside the selected trace.'))
    prior = branches[fraction]

    if fraction == 'polyA':
        dt = Segment('Cellulose-bound oligo(dT)25', 'T'*25)
        capture_view = Scene()
        capture_view.strand('mRNA', [
            Segment('RNA body','[mRNA body]',placeholder=True),
            Segment('Selected poly(A) binding window','A'*25,
                    note='Regional view; actual tail length remains open'),
        ])
        capture_view.anneal('oligo(dT)25',[dt],to='mRNA',
                            pair=(dt.name,'Selected poly(A) binding window'),
                            label='Cellulose-bound oligo(dT)25')
        resin = g.input('polya_resin', 'PolyA Spin oligo(dT)25-cellulose', K.SELECTION,
                        source=POLYA_SPIN)
        retained = g.product('polya_retained', 'Resin-associated RNA and possible carryover',
                             K.MOLECULAR, state=capture_view)
        unbound = g.product('polya_unbound', 'Material in the excluded PolyA Spin fraction',K.WASTE)
        g.react('polya_capture', 'Capture polyadenylated RNA on the oligo(dT) resin',
                S.AFFINITY_CAPTURE, ((prior,R.TEMPLATE),(resin,R.SELECTION)), (retained,unbound),
                source=POLYA_SPIN)
        g.discard(unbound,'Physically excluded fraction; composition unspecified.')
        elution = g.input('polya_elution_supply', 'PolyA Spin kit elution buffer',K.CONDITION)
        recovered = g.product('polya_eluted','Eluted poly(A)-enriched RNA',K.MOLECULAR)
        resin_used = g.product('polya_resin_used','Removed resin and companion material',K.WASTE)
        g.react('polya_elute','Recover poly(A)-enriched RNA from the resin', S.CLEANUP,
                ((retained,R.TEMPLATE),(elution,R.CONDITION)), (recovered,resin_used),
                source=POLYA_SPIN)
        g.discard(resin_used,'Excluded from the recovered RNA preparation.')
    else:
        kit_label = ('RiboMinus Transcriptome Isolation Kit' if fraction=='ribo_depleted'
                     else 'mirVana small-RNA isolation kit')
        kit = g.input('fractionation_kit',kit_label,K.SELECTION)
        recovered = g.product('selected_rna_fraction','Recovered '+fraction+' RNA',K.MOLECULAR)
        removed = g.product('fractionation_removed','Excluded source kit fraction',K.WASTE)
        g.react('select_rna_fraction','Recover the selected RNA fraction',S.SELECTION,
                ((prior,R.TEMPLATE),(kit,R.SELECTION)), (recovered,removed),source=source)
        g.discard(removed,'Removed by the named source preparation; exact composition open.')
    if fraction != 'small':
        fragmentation = g.input('fragmentation_reagent','Source Ambion RNA Fragmentation Reagent',
                                K.CONDITION)
        fragmented = g.product('fragmented_rna','Selected 60–200 bp RNA-fragment preparation',
                               K.MOLECULAR)
        g.react('fragment_rna','Fragment selected RNA before treatment allocation',
                S.FRAGMENTATION,((recovered,R.TEMPLATE),(fragmentation,R.CONDITION)),(fragmented,),
                source=source)
        recovered = fragmented
    selected = g.product('prepared_rna','Selected RNA aliquot for the traced treatment branch',
                         K.MOLECULAR)
    other = g.product('other_treatment_aliquot','Companion RNA for the other treatment branch',
                      K.MOLECULAR)
    label = 'bisulfite-treated' if bs else 'non-bisulfite-treated'
    g.react('allocate_treatment','Select '+label+' RNA aliquot',S.SPLIT,
            ((recovered,R.TEMPLATE),), (selected,other),source=source)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                             'Independent treatment branch outside this trace.'))
    g.declare_reviewed_scope(('dnase_treated_rna','allocate_total_rna','allocate_treatment'),source)
    if fraction == 'polyA':
        g.declare_reviewed_scope(('polya_resin','polya_capture','polya_elution_supply','polya_elute'),
                                 POLYA_SPIN)
    else:
        g.declare_reviewed_scope(('fractionation_kit','select_rna_fraction'),source)
    if fraction != 'small':
        g.declare_reviewed_scope(('fragmentation_reagent','fragment_rna'),source)
    return selected

def graph_for_sample(fraction='polyA',bs=True):
    if fraction not in {'polyA','ribo_depleted','small'}:raise ValueError('three source RNA fractions only')
    g=ProtocolGraph('RBS-seq — '+fraction+(' BS' if bs else ' NBS'),authority=SOURCE,representation='published_instance')
    prior=prepare_rna(g,fraction,bs)
    scope=['prepared_rna']
    def clean(key,x,label,procedure,kind=K.MOLECULAR,*,state=None):
        reagent=g.input(key+'_reagent',procedure,K.SELECTION);out=g.product(key+'_kept',label,kind,state=state);waste=g.product(key+'_waste','Physical '+key+' rejects; exact composition/recovery unassigned',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(reagent,R.SELECTION)),(out,waste));g.discard(waste,'Actual physical purification fractions');scope.extend([key+'_reagent',key]);return out
    if bs:
        formamide=g.input('formamide_heat','45µlRNA+240µlformamide,95°C5min then ice',K.CONDITION)
        formamide=g.input('formamide','Actual240µldeionizedformamide molecular contribution',K.MOLECULAR)
        den=g.product('denatured','Source denatured RNA; refolding/survival fractions unassigned',K.MOLECULAR)
        g.react('denature','Source RNA denaturation before BS',S.THERMAL_TREATMENT,((prior,R.TEMPLATE),(formamide,R.STRUCTURAL),(g.materials['formamide_heat'],R.CONDITION)),(den,));scope+=['formamide_heat','formamide','denature']
        bisulfite=g.input('bisulfite','312µl5Mbisulfite stock+3µl100mMhydroquinone,600µltotal;50°C16h',K.CONDITION)
        bs_reagent=g.input('bs_reagent','Actual312µlfresh5Msodiumbisulfite stock,pH5',K.MOLECULAR)
        hydroquinone=g.input('hydroquinone','Actual3µl100mMhydroquinone',K.MOLECULAR)
        changed=g.product('bs_reaction','RNA and reaction products; sulfonated/deaminated/adduct intermediates and survival fractions unresolved',K.MOLECULAR)
        g.react('bs_treat','Source BS reaction; no physical RNA deletion assigned',S.CHEMICAL_CONVERSION,((den,R.TEMPLATE),(bisulfite,R.CONDITION),(bs_reagent,R.STRUCTURAL),(hydroquinone,R.STRUCTURAL)),(changed,));scope+=['bisulfite','bs_reagent','hydroquinone','bs_treat']
        prior=clean('nap10',changed,'NAP-10-recovered RNA population','Source equilibrated NAP-10 column and water elution')
        portions=tuple(g.product('des_portion_'+str(i),'Actual0.5mlportion of1mlNAP10eluate for separate desulfonation',K.MOLECULAR)for i in range(2))
        g.react('des_allocate','Actual1ml eluate splits into two0.5ml tubes BEFORE desulfonation',S.SPLIT,((prior,R.TEMPLATE),),portions)
        recovered=[]
        for i,portion in enumerate(portions):
            k='tube_'+str(i)
            tris=g.input(k+'_tris','Actual0.5ml2MTris pH9 stock added to this0.5mlRNA portion',K.MOLECULAR)
            conditions=g.input(k+'_condition','Actual37°C2h desulfonation',K.CONDITION)
            ds=g.product(k+'_desulfonated','Source surviving RNA C→U,m5Cretained,m1A→m6A,ΨBS selected classes; actual rates/residuals unassigned',K.MOLECULAR)
            g.react(k+'_desulfonate','Actual independent desulfonation tube',S.CHEMICAL_CONVERSION,((portion,R.TEMPLATE),(tris,R.STRUCTURAL),(conditions,R.CONDITION)),(ds,))
            acetate=g.input(k+'_acetate','Actual111µl3Msodiumacetate pH5.5',K.MOLECULAR)
            glycoblue=g.input(k+'_glycoblue','Actual20µl15mg/mlGlycoBlue carrier',K.MOLECULAR)
            mix=g.product(k+'_mix','Actual1mlRNA/Tris+111µlacetate+20µlGlycoBlue preparation',K.MOLECULAR)
            g.react(k+'_mix_prepare','Actual precipitation reagents added before three-way split',S.GENERIC,((ds,R.TEMPLATE),(acetate,R.STRUCTURAL),(glycoblue,R.STRUCTURAL)),(mix,),changes_molecule=False)
            precip=tuple(g.product(k+'_part_'+str(j),'Actual377µlprecipitation portion, not a cloned reaction product',K.MOLECULAR)for j in range(3))
            g.react(k+'_split','Actual independent377µl portions; three tubes from each desulfonated preparation',S.SPLIT,((mix,R.TEMPLATE),),precip)
            for j,part in enumerate(precip):
                q=k+'_precip_'+str(j)
                ethanol=g.input(q+'_ethanol','Actual950µlabsoluteethanol then1ml70%ethanolwash for this tube',K.MOLECULAR)
                environment=g.input(q+'_condition','Actual≥30min−80°C;21,000g20min4°C;wash/airdry;resuspend10µlwater',K.CONDITION)
                keep=g.product(q+'_kept','Actual10µl recoveredRNA from this independent precipitation tube',K.MOLECULAR)
                waste=g.product(q+'_waste','Actual precipitation/washsupernatants from this tube',K.WASTE)
                g.react(q,'Actual independent source precipitation and recovery',S.CLEANUP,((part,R.TEMPLATE),(ethanol,R.STRUCTURAL),(environment,R.CONDITION)),(keep,waste));g.discard(waste,'Actual removed precipitation/wash fractions');recovered.append(keep)
        prior=g.product('ethanol_pooled','Actual six10µl recoveredRNA contributions pooled to60µl stock',K.MOLECULAR)
        g.react('ethanol_pool','Pool actual six physically produced RNA fractions after recovery',S.POOL,tuple((x,R.TEMPLATE)for x in recovered),(prior,))
        g.declare_reviewed_scope(TUBE_TARGETS,SOURCE)
    input_source = 'Published RBS-seq SI Appendix, Sequencing-library preparation, lines 232–240'
    initial_qc = g.product('end_repair_qc_aliquot', 'Concentrated RNA aliquot for Bioanalyzer', K.QC)
    reserve = g.product('rna_after_initial_qc', 'RNA stock outside the analytical aliquot',
                        K.MOLECULAR,state=prior.state)
    g.react('initial_rna_qc_split','Reserve concentrated RNA for sizing and quantitation',
            S.SPLIT,((prior,R.TEMPLATE),),(initial_qc,reserve),source=input_source)
    instrument = g.input('initial_rna_bioanalyzer','Agilent 2100 Bioanalyzer',K.CONDITION,
                         source=input_source)
    analyzed = g.product('initial_rna_measured','RNA profile and concentration measurement',K.QC)
    concentration = g.product('initial_rna_concentration','Concentration used to select the RNA mass',
                              K.CONDITION)
    g.react('measure_initial_rna','Measure concentrated RNA before end repair',S.GENERIC,
            ((initial_qc,R.TEMPLATE),(instrument,R.CONDITION)),(analyzed,concentration),
            changes_molecule=False,source=input_source)
    g.mark_terminal(Terminal(analyzed.id,Disposition.QC,'Separate analytical RNA.'))
    selected = g.product('selected_end_repair_rna','75–100 ng RNA for Antarctic phosphatase',
                         K.MOLECULAR,state=prior.state)
    remaining = g.product('rna_end_repair_reserve','Untransferred RNA stock',K.MOLECULAR,
                          state=prior.state)
    g.react('allocate_end_repair','Use measured concentration to allocate and dilute the selected RNA',
            S.SPLIT,((reserve,R.TEMPLATE),(concentration,R.CONDITION)),(selected,remaining),
            source=input_source)
    g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Untransferred RNA from this sample.'))
    g.declare_reviewed_scope(('initial_rna_qc_split',instrument.id,'measure_initial_rna','allocate_end_repair'),input_source)
    prior = selected
    ap=g.input('antarctic_phosphatase','Source Antarctic phosphatase37°C30min,65°C5min',K.CATALYST)
    repaired=g.product('dephosphorylated','Source RNA after phosphatase/heat; exact end/site class fractions unassigned',K.MOLECULAR)
    g.react('repair3','Source end repair starts with phosphatase',S.DEPHOSPHORYLATION,((prior,R.TEMPLATE),(ap,R.CATALYST)),(repaired,));scope+=['antarctic_phosphatase','repair3']
    pnk=g.input('pnk','Source PNK37°C60min',K.CATALYST);atp=g.input('atp','Source ATP phosphate donor',K.MOLECULAR)
    phosphorylated=g.product('phosphorylated','Source end-repaired RNA with reagent/carryover material retained',K.MOLECULAR)
    g.react('repair5','Source PNK+ATP treatment',S.PHOSPHORYLATION,((repaired,R.TEMPLATE),(pnk,R.CATALYST),(atp,R.STRUCTURAL)),(phosphorylated,));scope+=['pnk','atp','repair5']
    minelute_source = ('Published SI Appendix p. 5 and QIAGEN RNeasy MinElute Cleanup '
                       'handbook 01/2020, RNA cleanup; kit-revision applicability unresolved')
    membrane = g.input('rna_cleanup_membrane', 'Guide-reference MinElute membrane binding supplies',
                       K.SELECTION, inferred=True)
    retained_rna = g.product('rna_membrane_fraction', 'RNA retained on the MinElute membrane',
                             K.MOLECULAR, inferred=True)
    flowthrough = g.product('rna_cleanup_flowthrough', 'Excluded binding flowthrough', K.WASTE)
    g.react('rna_cleanup_bind', 'INFERRED — load end-repaired RNA onto the MinElute membrane',
            S.CLEANUP, ((phosphorylated, R.TEMPLATE), (membrane, R.SELECTION)),
            (retained_rna, flowthrough), source=minelute_source)
    g.discard(flowthrough, 'Separate from the guide-reference RNA fraction.')
    prior=clean('rna_cleanup',retained_rna,'Recover end-repaired RNA in the reported 14 µL water eluate',
                'MinElute membrane wash and RNase-free water elution')
    scope += ['rna_cleanup_membrane', 'rna_cleanup_bind']
    stock3_view = Scene()
    stock3_view.strand('3′ adapter stock', [
        Segment('Historical adapter interval', '[ordered bases and modifications unassigned]',
                placeholder=True),
    ])
    a3 = g.input('adapter3', 'Illumina v1.5 small RNA 3′ adapter', K.ADAPTER,
                 state=stock3_view)
    recipient3_view = Scene()
    recipient3 = Segment('Recovered RNA fragment', '[RNA]', placeholder=True)
    recipient3_view.strand('recipient RNA', [recipient3], mod3='OH',
                           label='Selected ligation-eligible end-repaired RNA')
    recipient3_view.ligation_end('recipient RNA', recipient3.name, kind='single-strand',
                                 polarity='3-prime', owner='substrate',
                                 text='RNA receiving 3′ end')
    a3_heat = g.input('adapter3_heat', '70 °C for two minutes, then ice', K.CONDITION)
    a3_mix = g.product('adapter3_prepared', 'RNA carried forward from joint heating', K.MOLECULAR,
                       state=recipient3_view)
    a3_carried = g.product('adapter3_carried', 'Same 3′ adapter carried forward from joint heating',
                           K.ADAPTER, state=a3.state)
    g.react('heat_adapter3', 'Heat the RNA and 3′ adapter together', S.THERMAL_TREATMENT,
            ((prior, R.TEMPLATE), (a3, R.STRUCTURAL), (a3_heat, R.CONDITION)), (a3_mix,a3_carried))
    lig2 = g.input('ligase2', 'Truncated T4 RNA ligase 2', K.CATALYST)
    mg = g.input('ligase2_mg', 'Added MgCl₂ from the source stock', K.MOLECULAR)
    buf3 = g.input('ligase2_buffer', 'Truncated T4 RNA ligase 2 reaction buffer', K.CONDITION)
    ligate3_hold = g.input('ligate3_hold', 'Hold at 22 °C for 1 hour, then place on ice',
                           K.CONDITION, source=SOURCE)
    scope.append(ligate3_hold.id)
    inhibitor = g.input('ligase2_rnase_inhibitor', 'RNase inhibitor added to the 3′ ligation',
                        K.CONDITION, source=SOURCE)
    scope.append(inhibitor.id)
    previously_linked = Scene()
    adapter_region = Segment('Attached 3′ adapter; exact order unassigned', '[adapter]', placeholder=True)
    previously_linked.strand('RNA and attached adapter', (recipient3, adapter_region),
                            label='Selected 3′-adapted RNA class')
    previously_linked.junction('RNA and attached adapter', recipient3.name, adapter_region.name,
                               'Reported RNA–adapter bond')
    previously_linked.strand('possible unligated RNA', a3_mix.state.strands['recipient RNA'].segs,
                            label='Possible original RNA carried into the 5′ ligation', mod3='OH')
    previously_linked.strand('possible free 3′ adapter',
                            a3_carried.state.strands['3′ adapter stock'].segs,
                            label='Possible free adapter in the same tube')
    linked3 = g.product('linked3', '3′ adapter-ligated RNA and residual substrates',
                        K.MOLECULAR, state=previously_linked)
    # The structural port identifies the same 3′ adapter already in the heated mix.
    g.react('ligate3', 'Add MgCl₂ and ligate the 3′ adapter after preheating', S.LIGATION,
            ((a3_mix, R.TEMPLATE), (a3_carried, R.STRUCTURAL), (lig2, R.CATALYST),
             (mg, R.STRUCTURAL), (buf3, R.CONDITION), (inhibitor, R.CONDITION),
             (ligate3_hold, R.CONDITION)), (linked3,), source=SOURCE,
            geometry=AdapterLigationGeometry.unavailable(
                'The recovered RNA 3′ end receives the co-heated adapter. The exact study '
                'stock modifications and occupied junction remain unresolved.',
                a3_mix.state, a3_carried.state))
    legacy_3 = Scene()
    legacy_3.strand('Illumina v1.5 reference adapter', [
        Segment('Fixed v1.5 adapter DNA', 'ATCTCGTATGCCGTCTTCTGCTTG'),
        Segment('Terminal dideoxycytidine', 'C'),
    ], mod5='rApp', mod3='no 3′ OH')
    legacy_3.ligation_end('Illumina v1.5 reference adapter', 'Fixed v1.5 adapter DNA',
                          kind='single-strand', polarity='5-prime', owner='adapter')
    g.annotate(DetailView(
        'ligate3', 'Illumina v1.5 reference 3′ adapter',
        LEGACY_GUIDE + ' identifies the named reagent as part 15000263. The vendor '
        'oligo table prints its 5′ preadenylation and terminal dideoxycytidine. '
        'The study SI names that reagent, with a different trimming motif. '
        'The native ligated strand remains unresolved.', state=legacy_3))
    candidate_rna = a3_mix.state.strands['recipient RNA'].segs[0]
    candidate_adapter = Segment('Copied vendor v1.5 adapter body',
                                legacy_3.strands['Illumina v1.5 reference adapter'].segs[0].top,
                                inferred=True)
    candidate_seal = Scene()
    terminal = Segment('Terminal dideoxycytidine', 'C', inferred=True)
    candidate_seal.strand('candidate RNA and adapter', [candidate_rna, candidate_adapter, terminal],
                          mod3='no 3′ OH', label='INFERRED — candidate covalent v1.5 junction')
    candidate_seal.junction('candidate RNA and adapter', candidate_rna.name, candidate_adapter.name,
                            'RNA 3′ end to adapter 5′ end')
    g.annotate(DetailView(
        'ligate3', 'INFERRED — selected product of the vendor v1.5 adapter ligation',
        'This representative product retains the vendor ddC block after joining its activated '
        '5′ end to a compatible RNA 3′ hydroxyl. The transcriptome-wide trimming motif differs.',
        state=candidate_seal))
    adapter5_state = five_prime_adapter_scene()
    a5 = g.input('adapter5', 'Source Illumina 5′ adapter; candidate sequence inferred',
                 K.ADAPTER, state=adapter5_state)
    a5_heat = g.input('adapter5_heat', '70 °C for two minutes, then ice', K.CONDITION)
    a5_ready = g.product('adapter5_prepared', '5′ adapter heated in its own tube', K.ADAPTER,
                         state=adapter5_state)
    g.react('heat_adapter5', 'Heat the 5′ adapter alone', S.THERMAL_TREATMENT,
            ((a5, R.TEMPLATE), (a5_heat, R.CONDITION)), (a5_ready,))
    lig1 = g.input('ligase1', 'T4 RNA ligase', K.CATALYST)
    ligation_atp = g.input('ligase1_atp', 'ATP for the 5′ adapter ligation', K.MOLECULAR)
    acceptor = Scene()
    acceptor_interval = Segment('Selected 5′-phosphorylated RNA', 'X' * 24, placeholder=True,
                                inferred=True)
    acceptor.strand('eligible RNA', [acceptor_interval], mod5='P')
    acceptor.ligation_end('eligible RNA', acceptor_interval.name, kind='single-strand',
                          owner='substrate', polarity='5-prime')
    linked5 = g.product('linked5', 'Doubly ligated RNA and residual substrates', K.MOLECULAR,
                        state=selected_ligated_rna())
    g.react('ligate5', 'INFERRED — ligate the separately heated 5′ adapter at 20 °C', S.LIGATION,
            ((linked3, R.TEMPLATE), (a5_ready, R.STRUCTURAL), (lig1, R.CATALYST),
             (ligation_atp, R.STRUCTURAL)), (linked5,), geometry=AdapterLigationGeometry.known(
                 'single-strand', linked3.state, a5_ready.state, acceptor,
                 statement='The selected RNA 5′ end ligates to the 3′ hydroxyl of the '
                           'candidate Illumina 5′ RNA adapter.'))
    scope += ['adapter3', 'adapter3_heat', 'heat_adapter3', 'adapter3_carried', 'ligase2', 'ligase2_mg',
              'ligase2_buffer', 'ligate3', 'adapter5', 'adapter5_heat', 'heat_adapter5',
              'ligase1', 'ligase1_atp', 'ligate5']
    rt_input = g.product('selected_rt_input','Source 4 µL of 3′- and 5′-adapter-ligated RNA',
                         K.MOLECULAR,state=linked5.state)
    rt_input_rest = g.product('untransferred_ligation_stock','Remaining ligation stock',
                              K.MOLECULAR,state=linked5.state)
    g.react('allocate_rt_input','Allocate an aliquot of the ligation mixture to reverse transcription',
            S.SPLIT,((linked5,R.TEMPLATE),),(rt_input,rt_input_rest),source=SOURCE)
    g.mark_terminal(Terminal(rt_input_rest.id,Disposition.UNRESOLVED,
                             'Outside the selected reverse-transcription reaction.'))
    scope += ['allocate_rt_input','selected_rt_input']
    rt_source = 'Published RBS-seq SI Appendix pp. 5–6, first-strand library cDNA synthesis'
    primer = g.input('rt_primer', 'Illumina barcoded RT primer supplied to the selected 4 µL',
                     K.OLIGO, source=rt_source)
    rt = g.input('ssii', 'SuperScript II for the adapter-ligated RNA library', K.CATALYST,
                 source=rt_source)
    rna_strand = rt_input.state.strands['Selected ligated RNA']
    masked_rt = role('Barcoded RT primer and unassigned 3′ adapter-side DNA')
    library_interval = Segment('RNA-derived DNA interval', 'X' * 24, placeholder=True)
    copied_adapter = Segment('Copy of the candidate 5′ RNA adapter',
                             revcomp(rna_strand.segs[0].top.replace('U', 'T')), inferred=True)
    selected_first = (masked_rt, library_interval, copied_adapter)
    rt_view = Scene()
    rt_view.strand("cDNA class", selected_first, label='INFERRED — first strand copied through the candidate 5′ adapter')
    rt_view.strand("RNA template class", rna_strand.segs)
    rt_view.junction("RNA template class", rna_strand.segs[0].name, rna_strand.segs[1].name,
                     '5′ adapter junction retained')
    rt_view.note("RNA template class", "Copresent material. Pairing and occupancy remain unresolved.")
    hybrid=g.product('hybrid','Source cDNA with original RNA retained; conditional Psi bypass changes cDNA only, native m1A copy distribution unassigned',K.MOLECULAR,state=rt_view,chemical_state={'RNA_retained':True,'copy_scope':'selected classes; no RNA residue deletion','Psi_mechanism':'heat/Mg-qualified bypass explanation; exact library exposure/conformation unassembled'})
    g.react('rt','Source first-strand synthesis; copying outcomes not physical RNA base substitution',S.REVERSE_TRANSCRIPTION,((rt_input,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),(hybrid,),source=rt_source);scope+=['rt_primer','ssii','rt']
    reference_primer = Segment('Small RNA v1.5 reference RT primer', P7[:20], inferred=True)
    reference_adapter = legacy_3.strands['Illumina v1.5 reference adapter'].segs[0]
    paired_suffix = revcomp(reference_primer.top)
    if not reference_adapter.top.endswith(paired_suffix):
        raise ValueError('The reference RT primer must pair at the v1.5 adapter suffix')
    contact = Segment('Reference adapter pairing region', paired_suffix, inferred=True)
    rt_reference = Scene()
    rt_reference.strand('adapter-bearing RNA', [
        Segment('RNA insert', 'X' * 24, placeholder=True),
        Segment('Reference adapter prefix', reference_adapter.top[:-len(paired_suffix)], inferred=True),
        contact,
        Segment('Terminal dideoxycytidine', 'C', inferred=True),
    ], mod3='no 3′ OH')
    rt_reference.anneal('reference RT primer', [reference_primer], to='adapter-bearing RNA',
                        pair=(reference_primer.name, contact.name))
    g.annotate(DetailView('rt', 'INFERRED — reference v1.5 RNA library RT contact',
                          'Illumina Adapter Sequences #1000000002694 v22 prints the reference '
                          'primer and adapter. The bound interval belongs to that pair. The '
                          'study specifies a barcoded primer and leaves its sequence open.',
                          state=rt_reference))
    truseq_reference = Scene()
    ra3 = Segment('RA3 sequence matching the first SI trim prefix', TRUSEQ_SMALL_RNA_RA3, inferred=True)
    rtp = Segment('Vendor TruSeq Small RNA RT primer', revcomp(TRUSEQ_SMALL_RNA_RA3), inferred=True)
    truseq_reference.strand('adapter-side reference', [
        Segment('RNA insert', 'X' * 24, placeholder=True),
        ra3,
        Segment('Continuation beyond the matching sequence', 'XXXX', placeholder=True),
    ])
    truseq_reference.anneal('reference RT primer', [rtp], to='adapter-side reference',
                            pair=(rtp.name, ra3.name))
    g.annotate(DetailView('rt', 'INFERRED — TruSeq Small RNA reference compatible with the SI trim prefix',
                          'The SI first trimming string begins with the full TruSeq RA3 sequence. '
                          'The vendor table supplies the matching RTP sequence. This comparison '
                          'does not identify the native barcoded RT primer or adapter junction.',
                          state=truseq_reference))
    pcr_template = g.product('pcr_input', '10 µL of source first-strand preparation',
                             K.MOLECULAR, state=hybrid.state)
    remainder = g.product('rt_stock_remainder', 'Unassigned remainder of first-strand preparation',
                          K.MOLECULAR, state=hybrid.state)
    g.react('allocate_pcr_input', 'Take the preparative PCR aliquot', S.SPLIT,
            ((hybrid, R.TEMPLATE),), (pcr_template, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Outside the selected preparative PCR; fate unspecified.'))
    pcr_source = 'Published RBS-seq Supplementary Information Appendix, pp. 5–6'
    f = g.input('pcr_forward', '1 µL of 25 µM Illumina forward primer; order unresolved',
                K.OLIGO, source=pcr_source)
    r = g.input('pcr_reverse', '1 µL of 25 µM Illumina reverse primer; order unresolved',
                K.OLIGO, source=pcr_source)
    poly = g.input('phusion', '0.5 µL Phusion high-fidelity DNA polymerase',
                   K.CATALYST, source=pcr_source)
    nucleotides = g.input('pcr_nucleotides', '1 µL of 10 mM dNTP mix',
                          K.MOLECULAR, source=pcr_source)
    buffer = g.input('pcr_buffer', '10 µL of 5× Phusion HF buffer', K.CONDITION,
                     source=pcr_source)
    water = g.input('pcr_water', '26.5 µL nuclease-free water for a 50 µL reaction',
                    K.CONDITION, source=pcr_source)
    program = g.input('pcr_program', '98 °C for 30 s; 15 cycles of 98 °C for 30 s, '
                      '60 °C for 30 s and 72 °C for 15 s; 72 °C for 10 min; hold at 4 °C',
                      K.CONDITION, source=pcr_source)
    duplex = Scene.duplex(selected_first, on=copied_adapter.name, unpaired=(masked_rt.name + "'",),
                          label='INFERRED — selected indexed library duplex with retained 5′ adapter copy')
    pcr_mixture = MolecularState(
        'New indexed library duplex and possible retained first-strand preparation',
        tuple(duplex.rows()) + tuple(pcr_template.state.rows()),
    )
    amplified=g.product('amplified','Source amplified cDNA plus original/carryover molecular material',
                        K.MOLECULAR,state=pcr_mixture)
    g.react('pcr', 'Preparative PCR; exact template and primer geometry unassembled', S.PCR,
            ((pcr_template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
             (poly, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION),
             (water, R.CONDITION), (program, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(
                pcr_template.state, reason='Historical adapters and barcoded RT/PCR sites remain unassembled.'),
            source=pcr_source)
    scope += ['allocate_pcr_input', 'pcr_input', 'pcr_forward', 'pcr_reverse',
              'phusion', 'pcr_nucleotides', 'pcr_buffer', 'pcr_water', 'pcr_program', 'pcr']
    purified=clean('ampure',amplified,'Source AMPure-recovered library','Source AMPureXP cleanup',
                   K.LIBRARY,state=duplex)
    qa = g.product('library_qc', 'Library DNA aliquot for the Bioanalyzer DNA chip',
                   K.MOLECULAR, state=purified.state)
    stock = g.product('library_stock', 'Library stock for lane loading following quality control',
                      K.LIBRARY, state=purified.state)
    g.react('library_qc_allocate', 'Allocate Bioanalyzer quality-control and sequencing material',
            S.SPLIT, ((purified, R.TEMPLATE),), (qa, stock), changes_molecule=False)
    chip = g.input('bioanalyzer_dna_chip', 'Bioanalyzer DNA chip', K.CONDITION)
    qc_signal = g.product('library_qc_result', 'Analytical library concentration and quality result', K.CONDITION)
    qc_material = g.product('library_qc_assayed', 'Measured Bioanalyzer aliquot', K.QC)
    g.react('library_qc_measure', 'Assess the library aliquot on the Bioanalyzer DNA chip',
            S.GENERIC, ((qa, R.TEMPLATE), (chip, R.CONDITION)), (qc_material, qc_signal),
            changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(qc_material.id, Disposition.QC, 'Outside the library stock loaded on the lane.'))

    alkali = g.input('naoh', 'NaOH denaturation condition', K.CONDITION)
    first = Scene()
    first.strand('first', duplex.strands['top'].segs, label='Single strand of indexed library')
    second = Scene()
    second.strand('second', duplex.strands['bottom'].segs,
                  label='Complementary single strand of indexed library')
    strand_a = g.product('denatured_library_a', 'One strand class in the same loading preparation',
                         K.MOLECULAR, state=first)
    strand_b = g.product('denatured_library_b', 'Complementary strands in the same loading preparation',
                         K.MOLECULAR, state=second)
    g.react('flowcell_denature', 'Denature the library strands with NaOH',
            S.STRAND_SEPARATION, ((stock, R.TEMPLATE), (alkali, R.CONDITION)),
            (strand_a, strand_b))
    condition = g.input('lane_condition', 'Adjust to reported 15 pmol; buffer and volume unassigned',
                        K.CONDITION)
    singles = Scene()
    singles.strand('first', strand_a.state.strands['first'].segs,
                   label='Single strand of indexed library')
    singles.strand('second', strand_b.state.strands['second'].segs,
                   label='Complementary single strand of indexed library')
    lane_stock = g.product('adjusted_lane_stock', 'Adjusted denatured library stock for this lane',
                           K.LIBRARY, state=singles)
    g.react('adjust_lane_input', 'Adjust both strand classes in the same preparation for lane loading',
            S.GENERIC, ((strand_a, R.TEMPLATE), (strand_b, R.TEMPLATE), (condition, R.CONDITION),
                        (qc_signal, R.CONDITION)),
            (lane_stock,), changes_molecule=False)
    sequencing_scope = 'Published SI Appendix, High-throughput sequencing, lines 271–274'
    lane = g.input('sequence_lane', 'Separate Illumina HiSeq flow-cell v3 lane', K.CONDITION,
                   source=sequencing_scope)
    acquisition_kit = g.input('truseq_v3_sbs', 'Illumina v3 TruSeq SBS acquisition kit',
                              K.CONDITION, source=sequencing_scope)
    final = g.product('library', 'Adjusted denatured library loaded on its separate lane',
                      K.LIBRARY, state=lane_stock.state, source=sequencing_scope)
    g.react('load_separate_lane', 'Load the adjusted library on its own flow-cell lane',
            S.GENERIC, ((lane_stock, R.TEMPLATE), (lane, R.CONDITION),
                        (acquisition_kit, R.CONDITION)), (final,),
            changes_molecule=False, source=sequencing_scope)
    g.declare_reviewed_scope((lane.id, acquisition_kit.id, 'load_separate_lane', final.id),
                             sequencing_scope)
    scope += ['library_qc_allocate', 'bioanalyzer_dna_chip', 'library_qc_measure', 'naoh', 'lane_condition', 'flowcell_denature',
              'adjust_lane_input']
    small_rna_seq = 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC'
    suffix = small_rna_seq[-len(TRUSEQ_SMALL_RNA_RA5):]
    if suffix != TRUSEQ_SMALL_RNA_RA5:
        raise ValueError('The reference sequencing primer does not match the 5′ adapter copy interval')
    library_read_ref = Scene()
    contact = Segment('Complement of the 5′ adapter interval', revcomp(suffix), inferred=True)
    library_read_ref.strand('reference library strand', [
        Segment('RNA-derived DNA', 'X' * 24, placeholder=True),
        contact,
        Segment('Unassigned outer sequence', 'XXXXXX', placeholder=True),
    ])
    flank = Segment('Reference sequencing primer 5′ prefix', small_rna_seq[:-len(suffix)], inferred=True)
    binding = Segment('Reference sequencing primer 3′ contact', suffix, inferred=True)
    library_read_ref.anneal('reference sequencing primer', [flank, binding],
                            to='reference library strand', pair=(binding.name, contact.name),
                            unpaired=(flank.name,))
    g.annotate(DetailView('library', 'INFERRED — legacy sequencing primer 3′ contact',
                          'The Illumina v1/v1.5 order contains the same 5′ adapter interval '
                          'indicated by the second SI trimming string. Only the paired 25 '
                          'bases are checked. The acquired read primers remain open.',
                          state=library_read_ref))
    if fraction == 'polyA':
        deposited = 'SRR5058078' if bs else 'SRR5058084'
        archive_evidence = ('NCBI SRA full experiment metadata for ' if bs else
                            'Archived run metadata as mirrored by Yeo Lab for ') + deposited
        g.annotate(SourceDiscrepancy(
            'library', 'Library sequencing instrument for the poly(A) preparation',
            (SourceClaim('Published SI Appendix, High-throughput sequencing', 'HiSeq 2000'),
             SourceClaim(archive_evidence, 'HiSeq 2500')),
            'The readout keeps the published paired 101-cycle layout and records both platform claims.',
            'The matched bisulfite-treated poly(A) archive reports two fixed 101-base reads per spot.'
            if bs else 'The matched poly(A) archive reports two reads and averages 202 deposited bases per spot.',
            'The original instrument assignment and index acquisition remain open.',
            slot=AnnotationSlot.INTRO,
        ))
    g.sequence(final, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                    read_lengths={'Read 1': 101, 'Read 2': 101},
                                    deposited_reads=(DepositedReadLayout('SRR5058078',
                                        (('Read 1', 101), ('Read 2', 101)),
                                        'https://www.ncbi.nlm.nih.gov/sra/SRR5058078'),)
                                        if fraction == 'polyA' and bs else (),
                                    read_uses={
                                        'Read 1': 'Trim adapters and align to the standard and bisulfite reference',
                                        'Read 2': 'Trim adapters and align to the standard and bisulfite reference',
                                    },
                                    limitation='Published HiSeq 2000 PE101 with one lane per preparation. '
                                               'Reads assigned to selected small or repetitive RNA classes are '
                                               'realigned to a representative custom reference. The separate '
                                               'candidate-site validation used nested amplicons pooled by cell type '
                                               'for separate MiSeq library preparation. Its random-hexamer RT '
                                               'does not assign the pooled PE101 library primer. '
                                               'Historical library and index primer geometry remains unresolved.'))
    g.declare_reviewed_scope(scope, SOURCE)
    g.add_source_item(SourceItem(
        'superscript_ii_validation_reference', 'Invitrogen SuperScript II MAN0001342 (20 May 2010)',
        'The supplied insert is a reagent-family reference for both source RT branches. SI Appendix p. 6 '
        'uses the manufacturer procedure with a barcoded primer on adapter-ligated RNA. Page 7 uses it '
        'with random hexamers for targeted validation. The insert establishes neither the historical '
        'revision nor the barcode, pairing site or exact recipe of the selected library. '))
    g.cover_source_item(SourceCoverage(
        'superscript_ii_validation_reference', 'modelled', 'rt',
        'The reference establishes the enzyme family and generic first-strand synthesis. '
        'SI Appendix pp. 6–7 assigns the study-specific primer class: barcoded Illumina '
        'primer for the library and random hexamers for separate validation.',
    ))
    g.add_source_item(SourceItem(
        'unreviewed_library_geometry', 'Historical library adapter, primer and read geometry',
        'The legacy Illumina table and SI processing strings support selected candidate '
        'contacts but leave the complete native ligation product, occupied sequencing '
        'primers and index acquisition open. The cached original SRR5058078 full XML '
        'reports HiSeq 2500 and fixed 101-base mates. The SI reports HiSeq 2000, '
        'so the device discrepancy remains visible.'))
    return g

# Independent curator inventory: actual two desulfonation and six precipitation source tubes.
TUBE_TARGETS=tuple("""des_allocate des_portion_0 des_portion_1
 tube_0_tris tube_0_condition tube_0_desulfonate tube_0_desulfonated tube_0_acetate tube_0_glycoblue tube_0_mix_prepare tube_0_mix tube_0_split tube_0_part_0 tube_0_part_1 tube_0_part_2
 tube_1_tris tube_1_condition tube_1_desulfonate tube_1_desulfonated tube_1_acetate tube_1_glycoblue tube_1_mix_prepare tube_1_mix tube_1_split tube_1_part_0 tube_1_part_1 tube_1_part_2
 tube_0_precip_0_ethanol tube_0_precip_0_condition tube_0_precip_0 tube_0_precip_0_kept tube_0_precip_0_waste
 tube_0_precip_1_ethanol tube_0_precip_1_condition tube_0_precip_1 tube_0_precip_1_kept tube_0_precip_1_waste
 tube_0_precip_2_ethanol tube_0_precip_2_condition tube_0_precip_2 tube_0_precip_2_kept tube_0_precip_2_waste
 tube_1_precip_0_ethanol tube_1_precip_0_condition tube_1_precip_0 tube_1_precip_0_kept tube_1_precip_0_waste
 tube_1_precip_1_ethanol tube_1_precip_1_condition tube_1_precip_1 tube_1_precip_1_kept tube_1_precip_1_waste
 tube_1_precip_2_ethanol tube_1_precip_2_condition tube_1_precip_2 tube_1_precip_2_kept tube_1_precip_2_waste ethanol_pool ethanol_pooled""".split())

def protocol_graph():return graph_for_sample()
def selftest():
    from checks import Check
    c=Check();rna=RNA(('C','m5C','m1A','Psi','G'));treated=rna.bs_processed().condition_heat_mg();copied=treated.copy_selected(skip=frozenset({3}))
    c('one RNA can retain distinct treated chemical classes',treated.residues,('U','m5C','m6A','PsiBS','G'))
    c('physical RNA stays intact while selected cDNA is shorter',(len(copied.template.residues),len(copied.dna5to3)),(5,4))
    c('complementary firstDNA and reference-oriented report differ',(copied.dna5to3,copied.reference_oriented),('CTGA','TCAG'))
    c('RNA modification origin preserved through copying',copied.template.origins,rna.origins)
    try:rna.bs_processed().copy_selected(skip=frozenset({3}));bad=False
    except ValueError:bad=True
    c('selected bypass path requires explicit heat/Mg qualification',bad,True)
    try:rna.copy_selected();bad=False
    except ValueError:bad=True
    c('native m1A copying outcome is not silently predicted',bad,True)
    c('explicit native m1A choice permits a selected mismatch',RNA(('m1A',)).copy_selected(native_m1a_choices={0:'C'}).reference_oriented,'G')
    g=protocol_graph()
    c('Actual two RNA portions before desulfonation',tuple(g.steps['des_allocate'].outputs),('des_portion_0','des_portion_1'))
    c('Six physically produced10µl fractions pooled',len(g.steps['ethanol_pool'].inputs),6)
    c('Each pooled component has its own source precipitation producer',len({g.producer_of(x.material).id for x in g.steps['ethanol_pool'].inputs}),6)
    c('Bisulfite is a molecular reactant',g.materials['bs_reagent'].kind,K.MOLECULAR)
    c('Mg is supplied only after the RNA and 3′ adapter heat step',
      (g.steps['ligate3'].inputs[0].material, g.steps['ligate3'].inputs[3].material),
      ('adapter3_prepared', 'ligase2_mg'))
    c('RT retains the same adapted RNA intervals as the selected input',
      g.materials['hybrid'].state.strands['RNA template class'].segs,
      g.materials['selected_rt_input'].state.strands['Selected ligated RNA'].segs)
    c('Candidate 5′ adapter copy survives first-strand synthesis and lane denaturation',
      g.materials['hybrid'].state.strands['cDNA class'].segs[-1],
      g.materials['library'].state.strands['first'].segs[-1])
    c('Actual full geometry source item remains uncovered','unreviewed_library_geometry' in g.source_coverage,False)
    c.report(exit_on_fail=True)
if __name__=='__main__':selftest()
