"""Provisional RBS-seq main/SI model: physical RNA versus complementary copying."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
import illumina as il
from illumina import P7, TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
import seqprimers as sp
from page import head, info
from protocol_graph import DepositedReadLayout, SourceClaim, SourceCoverage, SourceDiscrepancy, AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page
from protocol_model import role
from seqprimers import ReadContent, read_spec_table
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
SOURCE='Khoddami et al.2019 DOI10.1073/pnas.1817334116; published main/SI Methodspp3–6/9–11; correction 10.1073/pnas.1905628116 adds a funding acknowledgment'


PAGE_FILE = 'rbs-seq.html'
TITLE = 'RBS-seq — RNA bisulfite sequencing'
LEGACY_GUIDE = 'Illumina Small RNA v1.5 Sample Prep Guide 15002615 Rev. E, September 2010'
TRUSEQ_SOURCE = 'Illumina Adapter Sequences #1000000002694, TruSeq Small RNA (RA5, RA3, RTP, RP1, RPI)'
FIVE_PRIME_ADAPTER = Segment('Illumina 5′ RNA adapter (RA5)',
                             TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), inferred=True)
# The SI trimming string begins with RA3 followed by the RPI arm, and the published
# paired 101-cycle run needs a Read 2 site that the single-read v1.5 3′ adapter lacks.
RA3_ADAPTER = Segment('TruSeq Small RNA RA3', TRUSEQ_SMALL_RNA_RA3, inferred=True)
RTP_FLANK = Segment('RTP 5′ G', 'G', inferred=True)
RTP_CONTACT = Segment('RTP contact on RA3', revcomp(TRUSEQ_SMALL_RNA_RA3), inferred=True)
RTP = Construct((RTP_FLANK, RTP_CONTACT), name='Inferred TruSeq Small RNA RTP')
RP1_FOOTPRINT = TRUSEQ_SMALL_RNA_RA5[:21]
SAMPLE_INDEX = Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True,
                       feature=feature('rbs.sample_index', 'sample_index', 'fixed'))
RP1 = Construct((Segment('P5', il.P5, 'p5', inferred=True),
                 Segment('RP1 3′ footprint', RP1_FOOTPRINT, inferred=True)),
                name='Inferred TruSeq Small RNA RP1')
RPI = Construct((Segment('P7', il.P7, 'p7', inferred=True), SAMPLE_INDEX,
                 Segment('RPI 3′ arm', il.TRUSEQ_SMALL_RNA_PCR_ARM, 'r2', inferred=True)),
                name='Inferred TruSeq Small RNA RPI family')
READ_PRIMERS = (
    sp.custom('Read 1', 'Inferred RA5-derived Read 1 primer', TRUSEQ_SMALL_RNA_RA5, TRUSEQ_SOURCE,
              'Reads into the RNA 5′ end of the insert.'),
    sp.custom('Read 2', 'Inferred RPI-arm Read 2 primer', il.TRUSEQ_SMALL_RNA_PCR_ARM, TRUSEQ_SOURCE,
              'Reads into the RNA 3′ end of the insert from the RA3 side.'),
)


def five_prime_adapter_scene():
    scene = Scene()
    scene.strand('5′ adapter', [FIVE_PRIME_ADAPTER], mod3='OH')
    scene.ligation_end('5′ adapter', FIVE_PRIME_ADAPTER.name,
                       kind='single-strand', polarity='3-prime', owner='adapter')
    return scene


def selected_ligated_rna():
    scene = Scene()
    insert = Segment('RNA insert', '[RNA fragment]', placeholder=True)
    scene.strand('Selected ligated RNA', [FIVE_PRIME_ADAPTER, insert, RA3_ADAPTER])
    scene.junction('Selected ligated RNA', FIVE_PRIME_ADAPTER.name, insert.name, '5′ adapter junction')
    scene.junction('Selected ligated RNA', insert.name, RA3_ADAPTER.name, '3′ adapter junction')
    return scene


def render_page():
    graph = protocol_graph()
    start = graph.materials['adapter3_prepared']
    retained = Workflow(MolecularState('End-repaired, bisulfite-treated poly(A) RNA fragment',
                                       tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('linked3', 'Attach the RA3 adapter to the RNA 3′ end',
         'INFERRED — the activated RA3 DNA adapter joins the RNA 3′ hydroxyl. Unligated RNA and free '
         'adapter remain in the same tube.'),
        ('linked5', 'Attach the RA5 RNA adapter to the RNA 5′ end',
         'The RNA now carries RA5 at its 5′ end and RA3 at its 3′ end.'),
        ('hybrid', 'Copy the modified RNA into cDNA',
         'INFERRED — the RT primer pairs to RA3. Copying converts bisulfite-made U to A in cDNA, keeps '
         'm⁵C as G and can skip a pseudouridine adduct; the RNA itself is unchanged.'),
        ('ampure_kept', 'Amplify with RP1 and the indexed RPI primer',
         'INFERRED — RP1 adds P5 at the RA5 end; RPI adds the sample index and P7 at the RA3 end.'),
        ('library', 'Separate the duplex strands for sequencing',
         'Both strands of each library are loaded on its own lane.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    readout = SequencingReadout(
        'library', caption='Bisulfite-treated poly(A) RNA library in the inferred TruSeq Small RNA layout',
        reads=(
            SourceRead('Read 1', 101, 'RNA-derived insert from its 5′ end, then RA3 read-through on short inserts',
                       graph.sequencing['library'].read_uses['Read 1']),
            SourceRead('Read 2', 101, 'RNA-derived insert from its 3′ end, in the antisense orientation',
                       graph.sequencing['library'].read_uses['Read 2']),
        ))
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>Bisulfite treats RNA before library preparation. Unmodified C becomes U, m⁵C stays C, m¹A '
        'rearranges to m⁶A and pseudouridine forms a stable adduct that reverse transcriptase can skip. '
        'The same RNA without bisulfite is a control. This page follows the bisulfite-treated '
        'poly(A) RNA library, one of the six libraries in the study.</p>',
        '<p><a href="https://doi.org/10.1073/pnas.1817334116">Khoddami et al. (2019)</a> · '
        '<a href="01_rbs_seq.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        info('INFERRED — the adapters and primers are drawn as Illumina TruSeq Small RNA chemistry. '
             'The SI names the Illumina v1.5 3′ adapter, but its trimming string and paired-end run '
             'fit TruSeq RA3 and RPI; see the source discrepancy below.'),
        AnnotationSlot.INTRO,
        '<h2>Library preparation from end-repaired RNA</h2>',
        workflow_panel(retained),
        '<details><summary>Adapter, RT primer and PCR primer contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full poly(A) RNA preparation and separate lane loading</summary>',
        WorkflowSection('Source preparation and physical fates'), '</details>',
        '<details><summary>Separate Bioanalyzer measurements</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'initial_rna_measured',
                                                    stop_steps={'initial_rna_qc_split'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(graph, 'library_qc_assayed',
                                                    stop_steps={'library_qc_allocate'}), reference=True),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both mates carry RNA-derived sequence. Reads are adapter-trimmed and aligned to standard and '
        'bisulfite references. A retained C in treated reads supports m⁵C, a copied deletion supports '
        'pseudouridine, and m¹A is called by comparing mismatches with the untreated library. The '
        'sample index is carried but not read; each library had its own lane.</p>',
        readout.render_library(graph), '</section></main>',
    ), collapse_detail_views=True)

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
    stock3_view.strand('3′ adapter stock', [RA3_ADAPTER], mod5='rApp',
                       label='INFERRED — RA3 sequence from the SI trimming string; 5′ adenylation '
                             'required by truncated T4 RNA ligase 2')
    stock3_view.ligation_end('3′ adapter stock', RA3_ADAPTER.name, kind='single-strand',
                             polarity='5-prime', owner='adapter',
                             text='Activated adapter 5′ end joins the RNA 3′ hydroxyl')
    a3 = g.input('adapter3', 'Illumina small RNA 3′ adapter (SI names v1.5; RA3 sequence inferred)',
                 K.ADAPTER, state=stock3_view, inferred=True)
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
    previously_linked.strand('RNA and attached adapter', (recipient3, RA3_ADAPTER),
                            label='INFERRED — selected 3′-adapted RNA class')
    previously_linked.junction('RNA and attached adapter', recipient3.name, RA3_ADAPTER.name,
                               'RNA 3′ end to RA3 5′ end')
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
            geometry=AdapterLigationGeometry.known(
                'single-strand', a3_carried.state, a3_mix.state,
                statement='INFERRED — the activated 5′ end of the RA3 adapter joins the 3′ '
                          'hydroxyl of the recovered RNA. The adapter 3′ block is not printed.'))
    legacy_3 = Scene()
    legacy_3.strand('Illumina v1.5 reference adapter', [
        Segment('Fixed v1.5 adapter DNA', 'ATCTCGTATGCCGTCTTCTGCTTG'),
        Segment('Terminal dideoxycytidine', 'C'),
    ], mod5='rApp', mod3='no 3′ OH')
    legacy_3.ligation_end('Illumina v1.5 reference adapter', 'Fixed v1.5 adapter DNA',
                          kind='single-strand', polarity='5-prime', owner='adapter')
    g.annotate(DetailView(
        'ligate3', 'Illumina v1.5 reference 3′ adapter',
        LEGACY_GUIDE + ' identifies the reagent named in the SI as part 15000263. Its '
        'sequence is the P7 arm itself and the guide restricts these libraries to single-read '
        'flow cells. The SI trimming string and paired 101-cycle run instead fit the RA3 '
        'adapter drawn in the main route.', state=legacy_3))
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
    primer = g.input('rt_primer', 'Illumina RT primer (SI: barcoded); inferred TruSeq RTP contact on RA3',
                     K.OLIGO, source=rt_source + '; ' + TRUSEQ_SOURCE, state=RTP, inferred=True)
    rt = g.input('ssii', 'SuperScript II for the adapter-ligated RNA library', K.CATALYST,
                 source=rt_source)
    rna_strand = rt_input.state.strands['Selected ligated RNA']
    library_interval = Segment('RNA-derived DNA interval', 'X' * 24, placeholder=True)
    copied_adapter = Segment('Copy of the 5′ RNA adapter',
                             revcomp(rna_strand.segs[0].top.replace('U', 'T')), inferred=True)
    selected_first = (RTP_FLANK, RTP_CONTACT, library_interval, copied_adapter)
    rt_view = Scene()
    rt_view.strand("cDNA class", selected_first,
                   label='INFERRED — first strand primed on RA3 and copied through the 5′ adapter')
    rt_view.strand("RNA template class", rna_strand.segs)
    rt_view.junction("RNA template class", rna_strand.segs[0].name, rna_strand.segs[1].name,
                     '5′ adapter junction retained')
    rt_view.note("RNA template class", "Template RNA stays in the tube; its modified residues are not changed by copying.")
    hybrid=g.product('hybrid','Source cDNA with original RNA retained; conditional Psi bypass changes cDNA only, native m1A copy distribution unassigned',K.MOLECULAR,state=rt_view,chemical_state={'RNA_retained':True,'copy_scope':'selected classes; no RNA residue deletion','Psi_mechanism':'heat/Mg-qualified bypass explanation; exact library exposure/conformation unassembled'})
    g.react('rt','Source first-strand synthesis; copying outcomes not physical RNA base substitution',S.REVERSE_TRANSCRIPTION,((rt_input,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),(hybrid,),source=rt_source);scope+=['rt_primer','ssii','rt']
    rt_contact = Scene()
    rt_contact.strand('adapter-bearing RNA', [Segment('RNA insert', 'X' * 24, placeholder=True), RA3_ADAPTER])
    rt_contact.anneal('RT primer', list(RTP), to='adapter-bearing RNA',
                      pair=(RTP_CONTACT.name, RA3_ADAPTER.name), unpaired=(RTP_FLANK.name,))
    g.annotate(DetailView('rt', 'INFERRED — TruSeq RTP contact on the RA3 adapter',
                          'The vendor RTP pairs to all 21 RA3 bases; its 5′ G lies beyond the adapter. '
                          'The SI calls the RT primer barcoded. In the TruSeq Small RNA kit the sample '
                          'index enters with the RPI PCR primer, which gives the same final library.',
                          state=rt_contact))
    pcr_template = g.product('pcr_input', '10 µL of source first-strand preparation',
                             K.MOLECULAR, state=hybrid.state)
    remainder = g.product('rt_stock_remainder', 'Unassigned remainder of first-strand preparation',
                          K.MOLECULAR, state=hybrid.state)
    g.react('allocate_pcr_input', 'Take the preparative PCR aliquot', S.SPLIT,
            ((hybrid, R.TEMPLATE),), (pcr_template, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Outside the selected preparative PCR; fate unspecified.'))
    pcr_source = 'Published RBS-seq Supplementary Information Appendix, pp. 5–6'
    f = g.input('pcr_forward', '1 µL of 25 µM Illumina forward primer; inferred TruSeq Small RNA RP1',
                K.OLIGO, source=pcr_source + '; ' + TRUSEQ_SOURCE, state=RP1, inferred=True)
    r = g.input('pcr_reverse', '1 µL of 25 µM Illumina reverse primer; inferred indexed RPI family',
                K.OLIGO, source=pcr_source + '; ' + TRUSEQ_SOURCE, state=RPI, inferred=True)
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
    first_strand = Construct(selected_first, name='Selected first-strand cDNA')
    forward_copy = PrimerExtension(
        first_strand, RP1, len(RP1_FOOTPRINT),
        'RP1 binds the copied RA5 sequence at the cDNA 3′ end, adds P5 and copies the insert, '
        'RA3 and the base opposite the RTP 5′ G.')
    forward_daughter = forward_copy.product('RP1 daughter')
    reverse_copy = PrimerExtension(
        forward_daughter, RPI, len(TRUSEQ_SMALL_RNA_RA3),
        'RPI binds the RA3 copy on the RP1 daughter and adds the sample index and P7. '
        'The base copied from the RTP 5′ G lies beyond the RPI footprint.')
    insert = Segment('RNA-derived insert', 'X' * 24, placeholder=True)
    final_library = Construct((
        RP1.segments[0], Segment('RA5 copy', TRUSEQ_SMALL_RNA_RA5, 'r1', inferred=True),
        insert, *complement_segments(RPI.segments),
    ), name='Inferred TruSeq Small RNA library')
    reciprocal = Construct(complement_segments(reverse_copy.product('RPI daughter').segments))
    if final_library.top().upper()[-60:] != reciprocal.top().upper()[-60:]:
        raise ValueError('The RPI daughter must account for the library P7 end')
    if not forward_daughter.top().startswith(final_library.top()[:len(il.P5) + len(TRUSEQ_SMALL_RNA_RA5)]):
        raise ValueError('The RP1 daughter must account for the library P5 end')
    duplex = Scene.duplex(final_library.segments,
                          label='INFERRED — indexed TruSeq Small RNA library duplex')
    pcr_mixture = MolecularState(
        'New indexed library duplex and possible retained first-strand preparation',
        tuple(duplex.rows()) + tuple(pcr_template.state.rows()),
    )
    amplified=g.product('amplified','Source amplified cDNA plus original/carryover molecular material',
                        K.MOLECULAR,state=pcr_mixture)
    g.react('pcr', 'INFERRED — amplify with RP1 and the indexed RPI family', S.PCR,
            ((pcr_template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
             (poly, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION),
             (water, R.CONDITION), (program, R.CONDITION)), (amplified,),
            geometry=StrandPCRGeometry(
                pcr_template.state, (PCRStrandContact('cDNA class', f.id, RP1, len(RP1_FOOTPRINT)),),
                'RP1 binds the first strand. Its daughter provides the separate RPI contact.'),
            source=pcr_source)
    for title, extension in (('RP1 contact on first-strand cDNA', forward_copy),
                             ('RPI contact on the RP1 daughter', reverse_copy)):
        g.annotate(DetailView('pcr', 'INFERRED — ' + title, extension.statement, state=extension))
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
    g.annotate(SourceDiscrepancy(
        'ligate3', 'Identity of the 3′ RNA adapter',
        (SourceClaim('Published SI Appendix p. 5, Sequencing-library preparation',
                     'v1.5 sRNA 3′ adapter (Illumina); Illumina guide 15002615 prints it as the '
                     'P7-arm sequence ATCTCGTATGCCGTCTTCTGCTTG and limits such libraries to single-read flow cells'),
         SourceClaim('Published SI Appendix p. 8, Alignment parameters, and p. 6, High-throughput sequencing',
                     'Trimmed adaptor TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC (TruSeq Small RNA RA3 followed by the '
                     'RPI arm) and paired 101-cycle sequencing')),
        'The model draws the TruSeq Small RNA RA3 adapter, RTP, RP1 and RPI as inferred vendor chemistry, '
        'because the reads were trimmed for RA3 and the paired run needs the Read 2 site that RA3 and RPI provide.',
        'The two statements name different 3′ adapters. Only the RA3 layout fits the trimming string and the paired run.',
        'The exact kit lot, the barcoded RT primer named in the SI and the sample-index sequences remain unreported.',
        slot=AnnotationSlot.INTRO,
    ))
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
    g.sequence(final, SequencingPlan(library=final_library, primers=READ_PRIMERS,
                                    acquired_roles=('Read 1', 'Read 2'),
                                    read_lengths={'Read 1': 101, 'Read 2': 101},
                                    deposited_reads=(DepositedReadLayout('SRR5058078',
                                        (('Read 1', 101), ('Read 2', 101)),
                                        'https://www.ncbi.nlm.nih.gov/sra/SRR5058078'),)
                                        if fraction == 'polyA' and bs else (),
                                    read_uses={
                                        'Read 1': 'include',
                                        'Read 2': 'include',
                                    },
                                    limitation='Published HiSeq 2000 PE101 with one lane per preparation. '
                                               'Reads assigned to selected small or repetitive RNA classes are '
                                               'realigned to a representative custom reference. The separate '
                                               'candidate-site validation used nested amplicons pooled by cell type '
                                               'for separate MiSeq library preparation. Its random-hexamer RT '
                                               'does not assign the pooled PE101 library primer. '
                                               'The sample index is carried by the library but no index read is '
                                               'reported; each library had its own lane.'))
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
    g.cover_source_item(SourceCoverage(
        'unreviewed_library_geometry', 'modelled', 'library',
        'Reviewed 2026-12-22: SI pp. 5–6 and 8, Illumina guide 15002615 Rev. E and the Illumina '
        'small RNA and TruSeq Small RNA oligo tables. Under the 2026-12-20 standard-chemistry rule the '
        'library is drawn as inferred TruSeq Small RNA chemistry (RA5, RA3, RTP, RP1, RPI) with the '
        'conflicting v1.5 3′ adapter declared as a source discrepancy; no study-modified oligo is involved.'))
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
    plan=g.sequencing['library']
    c('cDNA ends with the copied RA5 that RP1 binds',
      g.materials['hybrid'].state.strands['cDNA class'].segs[-1].top, revcomp(TRUSEQ_SMALL_RNA_RA5))
    c('library carries P5, RA5, RA3 and the P7 arm in order',
      (plan.library.top().startswith(il.P5 + TRUSEQ_SMALL_RNA_RA5),
       TRUSEQ_SMALL_RNA_RA3 + revcomp(il.TRUSEQ_SMALL_RNA_PCR_ARM[:12]) in plan.library.top(),
       plan.library.top().endswith(revcomp(il.P7))), (True, True, True))
    r1, r2 = (sp.locate(plan.library, primer) for primer in plan.primers)
    c('both read primers read into the RNA-derived insert', (r1.reads_from, r2.reads_from),
      ('RNA-derived insert', 'RNA-derived insert'))
    from checks import Source, have
    from storage import sources_root
    si = Source(sources_root()/'rbs-seq__10.1073+pnas.1817334116'/'pnas.1817334116_supp_pnas.1817334116.sapp.pdf.txt',
                'Published SI Appendix')
    if have(c, si, label='SI trimming strings'):
        text = si.path.read_text()
        c('SI first trimming string is RA3 followed by the RPI arm',
          'TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC' in text and
          'TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC' == TRUSEQ_SMALL_RNA_RA3 + revcomp(il.TRUSEQ_SMALL_RNA_PCR_ARM[:12]), True)
        c('SI second trimming string is the reverse complement of RA5',
          revcomp(TRUSEQ_SMALL_RNA_RA5) in text, True)
        c('SI names the v1.5 3′ adapter in the wet method', 'v1.5 sRNA 3′ adapter' in text, True)
    c('Library geometry hold reviewed and covered','unreviewed_library_geometry' in g.source_coverage,True)
    c('Normal publication gate', g.publication_problems(), [])
    c.report(exit_on_fail=True)
if __name__=='__main__':selftest()
