"""Original CRAC NGS operation order; original Sanger linkers are separate inventory."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from protocol_views import render_annotations
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
PAGE_FILE = 'crac.html'
TITLE = 'CRAC — in vivo yeast Solexa route'
from protocol_model import role
SOURCE = 'Granneman et al. 2009, published PMC2688437 Figure 1, Methods and Solexa Results.'
SUPPLEMENT = 'https://pmc.ncbi.nlm.nih.gov/articles/instance/2701050/bin/0901997106_0901997106SI.pdf'


@dataclass(frozen=True)
class NucleotideBlock:
    base: str
    sugar: str
    orientation: str
    def __post_init__(self):
        if (self.base,self.sugar,self.orientation) not in {('C','2,3-dideoxy','normal'),('T','2,3-dideoxy','reported_inverted')}:raise ValueError('only source-reported original linker blocks represented')

@dataclass(frozen=True)
class OriginalLinker:
    role: str
    body_polymer: str
    block_end: str
    block: NucleotideBlock
    def __post_init__(self):
        expected={'three_prime':('DNA','3-prime','C','normal'),'five_prime':('DNA–RNA hybrid','5-prime','T','reported_inverted')}
        if self.role not in expected or (self.body_polymer,self.block_end,self.block.base,self.block.orientation)!=expected[self.role]:raise ValueError('source linker role/polymer/block identity must agree')
    def ordinary_linear_dna(self):raise ValueError('source body and noncanonical terminal linkage unassembled; cannot flatten block into ordinary DNA')

def original_sanger_linkers():
    return (OriginalLinker('three_prime','DNA','3-prime',NucleotideBlock('C','2,3-dideoxy','normal')),
            OriginalLinker('five_prime','DNA–RNA hybrid','5-prime',NucleotideBlock('T','2,3-dideoxy','reported_inverted')))

LINKER_ATTRIBUTION = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC2892368/'
HISTORICAL_REFERENCE = (
    'Daniela Hahn thesis, Table 2.16 and §2.12.11, Edinburgh Research Archive; '
    'Granneman et al. 2010 explicitly associate the two linker names with the original CRAC. '
    'Sequence assignment to the 2009 study remains inferred.'
)
MIRCAT_BODY = Segment('miRCat33 DNA body', 'TGGAATTCTCGGGTGCCAAGG', inferred=True)
SOLEXA_DNA = Segment('Solexa linker DNA', 'GTTCA', inferred=True)
SOLEXA_RNA = Segment('Solexa linker RNA', 'GAGUUCUACAGUCCGACGAUC', inferred=True)
RT_PRIMER = Segment('miRCat33 RT primer', 'CCTTGGCACCCGAGAATT', inferred=True)
MIRCAT_CONTACT = Segment('miRCat33 RT contact', revcomp(RT_PRIMER.top), inferred=True)
MIRCAT_LEADER = Segment('miRCat33 upstream bases',
                        MIRCAT_BODY.top[:-len(MIRCAT_CONTACT.top)], inferred=True)
if MIRCAT_LEADER.top + MIRCAT_CONTACT.top != MIRCAT_BODY.top:
    raise ValueError('Historical miRCat33 RT primer does not pair with the linker suffix')
RNA_INSERT = Segment('Selected RNA fragment', '[RNA insert]', placeholder=True)
WLOTZKA_SOLEXA_FORWARD = 'AATGATACTGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'
WLOTZKA_MIRCAT_REVERSE = 'CAAGCAGAAGACGGCATACGACCTTGGCACCCGAGAATTCC'


def historical_pcr_reference():
    """Local contacts on a cDNA duplex conditional on copying both historical linkers."""
    template = Construct([
        Segment('candidate Solexa linker copy',
                SOLEXA_DNA.top + SOLEXA_RNA.top.replace('U', 'T'), inferred=True),
        Segment('unassigned insert', 'N' * 24, placeholder=True),
        Segment('candidate miRCat33 linker copy', MIRCAT_BODY.top, inferred=True),
    ], name='Conditional historical-linker cDNA duplex')
    return PCRGeometry.exact(
        template, PCRPrimer('Thesis 5′ Solexa primer', WLOTZKA_SOLEXA_FORWARD, 21),
        PCRPrimer('Thesis miRCat-to-Solexa primer', WLOTZKA_MIRCAT_REVERSE, 20),
        statement='Local matches on the candidate historical linker copies. The reverse primer '
                  'is attributed to personal communication in the thesis. The original Table S5 '
                  'orders and occupied sites remain unresolved.',
    )


def candidate_adapter(*, five_prime=False):
    view = Scene()
    if five_prime:
        view.strand('Historical 5′ linker', [SOLEXA_DNA, SOLEXA_RNA], mod5='invddT', mod3='OH')
        view.ligation_end('Historical 5′ linker', SOLEXA_RNA.name, kind='single-strand',
                          polarity='3-prime', owner='adapter', text='Candidate acceptor 3′ hydroxyl')
    else:
        view.strand('Historical 3′ linker', [MIRCAT_BODY], mod5='rApp', mod3='ddC')
        view.ligation_end('Historical 3′ linker', MIRCAT_BODY.name, kind='single-strand',
                          polarity='5-prime', owner='adapter', text='Candidate preadenylated donor')
    return view


def candidate_repaired_rna():
    view = Scene()
    view.strand('Selected RNA', [RNA_INSERT], mod3='OH')
    view.ligation_end('Selected RNA', RNA_INSERT.name, kind='single-strand',
                      polarity='3-prime', owner='substrate', text='Selected repaired RNA 3′ hydroxyl')
    return view


def selected_rna(*, five_prime=False, phosphorylated=False, primed=False, copied=False):
    view = Scene()
    segments = [RNA_INSERT, MIRCAT_LEADER, MIRCAT_CONTACT]
    if five_prime:
        segments[:0] = [SOLEXA_DNA, SOLEXA_RNA]
    view.strand('Candidate selected RNA', segments,
                mod5='invddT' if five_prime else 'p' if phosphorylated else '', mod3='ddC')
    view.junction('Candidate selected RNA', RNA_INSERT.name, MIRCAT_LEADER.name, '3′ ligation')
    if phosphorylated and not five_prime:
        view.ligation_end('Candidate selected RNA', RNA_INSERT.name, kind='single-strand',
                          polarity='5-prime', owner='substrate', text='5′ phosphate installed by PNK')
    if five_prime:
        view.junction('Candidate selected RNA', SOLEXA_RNA.name, RNA_INSERT.name, '5′ ligation')
    if primed or copied:
        view.note('Candidate selected RNA', 'Possible peptide or amino-acid remnant at the '
                  'crosslink after proteinase K, as discussed in the original article. '
                  'The retained residue and its location are unassigned.')
        product = [RT_PRIMER]
        label = 'Candidate RT primer'
        if copied:
            product.append(Segment('Conditional first bases added', revcomp(MIRCAT_LEADER.top),
                                   inferred=True))
            label = 'Candidate first-strand DNA window'
        view.anneal(label, product, to='Candidate selected RNA',
                    pair=(RT_PRIMER.name, MIRCAT_CONTACT.name))
        if copied:
            view.note(label, 'Local window of the first-strand product if copying spans the '
                      'linker leader. Extension through a particular RNA insert and actual occupancy remain open.')
            copied_insert = role('Conditional copied yeast RNA insert', inferred=True)
            copied_5p = Segment(
                'DNA copy of candidate 5′ Solexa linker',
                revcomp(SOLEXA_DNA.top + SOLEXA_RNA.top.replace('U', 'T')),
                inferred=True,
            )
            view.strand(
                'Conditional complete first strand',
                [*product, copied_insert, copied_5p],
                label='INFERRED — separate candidate if RT reaches the 5′ linker',
            )
    return view


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells = g.input('yeast', 'Source budding yeast cells from the in vivo CRAC experiment',
                    K.BIOLOGICAL, primary=True)
    uv = g.input('uv_conditions', 'Source in vivo UV crosslinking conditions', K.CONDITION)
    crosslinked = g.product('crosslinked_cells', 'Yeast cells with covalent RNA–protein complexes',
                            K.MOLECULAR)
    g.react('crosslink', 'Crosslink RNA–protein complexes in intact yeast', S.CROSS_LINKING,
            ((cells, R.TEMPLATE), (uv, R.CONDITION)), (crosslinked,))
    extract = g.product('extract', 'Source cell extract for IgG capture', K.MOLECULAR)
    g.react('extract_cells', 'Prepare cell extracts for the first affinity step',
            S.MAGIC, ((crosslinked, R.TEMPLATE),), (extract,),
            reason='Figure 1A establishes the extract input; exact historical workup remains open.')
    igg = g.input('igg_beads', 'IgG bead affinity resin used in the original CRAC route', K.SELECTION)
    retained = g.product('igg_retained', 'Bead-bound complexes after IgG capture', K.MOLECULAR)
    capture_other = g.product('igg_other', 'Unretained IgG-capture material', K.MOLECULAR)
    g.react('capture_igg', 'Capture tagged RNPs on IgG beads', S.AFFINITY_CAPTURE,
            ((extract, R.TEMPLATE), (igg, R.SELECTION)), (retained, capture_other))
    g.mark_terminal(Terminal(capture_other.id, Disposition.UNRESOLVED,
                             'The detailed disposal and recovery accounting remain open.'))
    tev = g.input('tev_protease', 'Source TEV protease', K.CATALYST)
    prior = g.product('tev_eluate', 'Released in vivo crosslinked RNPs in the TEV eluate',
                      K.MOLECULAR)
    g.react('release_tev', 'Release affinity-captured complexes by TEV cleavage',
            S.DEPROTEINIZATION, ((retained, R.TEMPLATE), (tev, R.CATALYST)), (prior,))

    qc_source = 'Published CRAC Figure 2B, Northern analysis of Rrp9 preparations'
    northern = g.product('tev_northern_aliquot', '2% TEV eluate for RNA extraction and Northern analysis',
                         K.QC)
    production = g.product('tev_production', 'TEV eluate retained for CRAC workup', K.MOLECULAR)
    g.react('allocate_tev_northern', 'Separate the reported 2% analytical TEV-eluate aliquot',
            S.SPLIT, ((prior, R.TEMPLATE),), (production, northern),
            changes_molecule=False, source=qc_source)
    extraction = g.input('tev_northern_extraction', 'RNA extraction for the Northern assay',
                         K.SELECTION, source=qc_source)
    extracted = g.product('tev_northern_rna', 'RNA extracted from the TEV aliquot', K.MOLECULAR)
    rejects = g.product('tev_northern_rejects', 'Other extraction fractions', K.WASTE)
    g.react('extract_tev_assay_rna', 'Recover RNA from the analytical TEV eluate', S.CLEANUP,
            ((northern, R.TEMPLATE), (extraction, R.SELECTION)), (extracted, rejects), source=qc_source)
    g.discard(rejects, 'Material outside the recovered assay RNA.')
    assay = g.input('tev_northern_assay', 'Northern analysis of U3 RNA', K.CONDITION,
                    source=qc_source)
    signal = g.product('tev_northern_signal', 'U3 Northern observation for the TEV eluate', K.QC)
    assayed = g.product('tev_northern_assayed', 'Assayed RNA from the TEV eluate', K.QC)
    g.react('read_tev_northern', 'Analyze the recovered RNA by Northern blot', S.GENERIC,
            ((extracted, R.TEMPLATE), (assay, R.CONDITION)), (signal, assayed),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(signal.id, Disposition.QC, 'Figure 2B Northern signal.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical RNA.'))
    g.declare_reviewed_scope(('allocate_tev_northern', extraction.id, 'extract_tev_assay_rna',
                              assay.id, 'read_tev_northern'), qc_source)
    rnase=g.input('rnases','Source RNaseA/T1 partial RNA digestion',K.CATALYST)
    dig=g.product('partial_digest','RNP-protected RNA fragments plus other cleaved/uncut RNA/protein material; no physical discard',K.MOLECULAR)
    g.react('trim_rna','Source partial RNA digestion before denaturing nickel capture',S.DIGESTION,((production,R.TEMPLATE),(rnase,R.CATALYST)),(dig,))
    denaturant=g.input('guanidine','Actual6Mguanidine-HCl molecular denaturant; covalentRNA-crosslinks not broken by this declaration',K.MOLECULAR)
    denatured=g.product('denatured','Denatured mixture retains covalent protein–RNA classes; noncovalent particles disrupted, purity unassigned',K.MOLECULAR)
    g.react('denature','Source denaturing condition; no covalent crosslink breaking inferred',S.GENERIC,((dig,R.TEMPLATE),(denaturant,R.STRUCTURAL)),(denatured,),changes_molecule=False,reason='Known denaturing operation, with uncomputed conformation/mixture composition')
    def select(key,x,label,procedure,kind=K.MOLECULAR,*,state=None):
        reagent=g.input(key+'_reagent',procedure,K.MOLECULAR if key=='tca_recovery' else K.SELECTION);keep=g.product(key+'_kept',label,kind,state=state);waste=g.product(key+'_waste','Physical '+key+' rejects; exact composition unassigned',K.WASTE)
        g.react(key,label,S.CLEANUP if key=='tca_recovery' else S.SELECTION,((x,R.TEMPLATE),(reagent,R.STRUCTURAL if key=='tca_recovery' else R.SELECTION)),(keep,waste));g.discard(waste,'Actual physical selection rejects only');return keep
    bound = select('nickel_capture', denatured, 'His-tagged complexes bound to nickel resin',
                   'Source nickel affinity resin')
    wash = g.input('nickel_wash_solution', 'Source guanidine-removing wash solution',
                   K.CONDITION)
    captured = g.product('nickel_washed', 'Washed nickel resin retaining covalently linked RNA–protein complexes',
                         K.MOLECULAR)
    wash_effluent = g.product('nickel_wash_effluent', 'Removed wash fractions containing guanidine',
                               K.WASTE)
    g.react('nickel_wash', 'Wash bound complexes to remove guanidine before on-bead end repair',
            S.CLEANUP, ((bound, R.TEMPLATE), (wash, R.CONDITION)), (captured, wash_effluent),
            source=SOURCE)
    g.discard(wash_effluent, 'Removed wash fractions; exact composition remains unresolved.')
    ap=g.input('phosphatase','Source alkaline phosphatase for terminal2′/3′phosphates',K.CATALYST)
    repaired=g.product('repaired','Dephosphorylated RNA-containing RNP population; end fractions and exact structures unassigned',
                       K.MOLECULAR, state=candidate_repaired_rna())
    g.react('repair3','Source on-bead RNA-end dephosphorylation',S.DEPHOSPHORYLATION,((captured,R.TEMPLATE),(ap,R.CATALYST)),(repaired,))
    ligase=g.input('ligation_enzyme','Source on-bead RNA-linker ligation enzyme; exact original Solexa formulation unreviewed',K.CATALYST)
    a3=g.input('solexa_adapter3','Candidate miRCat33 linker; study assignment inferred',K.ADAPTER,
               state=candidate_adapter())
    linked3=g.product('linked3','3′linker-bearing source RNA/RNP and residual substrate classes',K.MOLECULAR,
                      state=selected_rna())
    g.react('ligate3','INFERRED — candidate 3′ linker ligation',S.LIGATION,((repaired,R.TEMPLATE),(a3,R.STRUCTURAL),(ligase,R.CATALYST)),(linked3,),geometry=AdapterLigationGeometry.known(
        'single-strand', repaired.state, a3.state,
        statement='INFERRED — the Figure 1C RNA 3′ hydroxyl receives the historical candidate '
                  '5′-adenylated miRCat33 donor. The 2009 Solexa oligo assignment remains open.'))
    pnk=g.input('pnk','T4polynucleotide kinase',K.CATALYST);atp=g.input('gamma_atp','Source[γ-32P]ATP phosphate donor',K.MOLECULAR)
    labelled=g.product('labelled','5′phosphorylated/radiolabelled RNA-containing RNP; free nucleotide material retained until workup',
                       K.MOLECULAR, state=selected_rna(phosphorylated=True))
    g.react('label5','Source5′phosphorylation/radiolabelling between linker ligations',S.PHOSPHORYLATION,((linked3,R.TEMPLATE),(pnk,R.CATALYST),(atp,R.STRUCTURAL)),(labelled,))
    a5=g.input('solexa_adapter5','Candidate 5′ Solexa linker; study assignment inferred',K.ADAPTER,
               state=candidate_adapter(five_prime=True))
    linked5=g.product('linked5','Both-linker-bearing RNP population; exact geometry/unreacted classes unassigned',
                      K.MOLECULAR, state=selected_rna(five_prime=True))
    g.react('ligate5','INFERRED — candidate 5′ linker ligation on nickel beads',S.LIGATION,((labelled,R.TEMPLATE),(a5,R.STRUCTURAL),(ligase,R.CATALYST)),(linked5,),geometry=AdapterLigationGeometry.known(
        'single-strand', labelled.state, a5.state,
        statement='INFERRED — the source PNK step provides the RNA 5′ phosphoryl donor. The '
                  'historical Solexa linker provides the candidate 3′ hydroxyl acceptor '
                  'and retains its inverted ddT at the opposite end. The 2009 order remains open.'))
    imidazole=g.input('imidazole','Actual molecular imidazole contribution forsource RNPelution; doseunreviewed',K.MOLECULAR)
    eluate=g.product('eluate','Eluted source RNP mixture, including unassigned soluble carryover',K.MOLECULAR,state=linked5.state)
    g.react('elute','Source nickel elution before TCA',S.GENERIC,((linked5,R.TEMPLATE),(imidazole,R.STRUCTURAL)),(eluate,),changes_molecule=False,reason='Reported affinity elution; complete recovery and binding changes not calculated')
    precip=select('tca_recovery',eluate,'TCA-precipitated protein/RNA complexes',
                  'Source TCA precipitation and recovery',state=eluate.state)
    gel_conditions = g.input('rnp_electrophoresis_conditions', 'Source Bis-Tris NuPAGE gel',
                             K.CONDITION)
    bands = g.product('rnp_gel_bands', 'RNPs resolved in gel bands', K.MOLECULAR, state=precip.state)
    g.react('rnp_electrophoresis', 'Resolve the radiolabelled RNPs by electrophoresis',
            S.GENERIC, ((precip, R.TEMPLATE), (gel_conditions, R.CONDITION)), (bands,),
            changes_molecule=False)
    membrane = g.input('nitrocellulose', 'Source nitrocellulose membrane', K.CONDITION)
    transferred = g.product('rnp_membrane', 'Transferred RNP bands on nitrocellulose',
                            K.MOLECULAR, state=bands.state)
    g.react('rnp_transfer', 'Transfer resolved RNPs to nitrocellulose', S.GENERIC,
            ((bands, R.TEMPLATE), (membrane, R.CONDITION)), (transferred,), changes_molecule=False)
    selected = select('gel_membrane', transferred, 'Excised radiolabelled membrane region',
                      'Select bands at and above the free target protein', state=transferred.state)
    pk=g.input('proteinase','Source proteinaseK release from membrane slices',K.CATALYST)
    release=g.product('released','RNA-containing proteolysis mixture; peptide/crosslink remnants not silently removed',K.MOLECULAR,state=selected.state)
    g.react('proteolyze','Source proteinaseK treatment',S.DEPROTEINIZATION,((selected,R.TEMPLATE),(pk,R.CATALYST)),(release,))
    ready=g.product('recovered_rna','Source recovered RNA for RT; exact SI extraction/workup unassembled',K.MOLECULAR,
                    state=release.state)
    rna_source = SOURCE + ' Fig. 1C and Results, excision of radiolabelled membrane bands.'
    recovery = g.input('rna_fraction_recovery', 'Recovery of released RNA from the excised membrane preparation',
                       K.CONDITION, source=rna_source)
    remaining_matrix = g.product('remaining_membrane_matrix', 'Remaining membrane and proteolysis material',
                                 K.MOLECULAR)
    g.react('rna_recovery', 'Recover the released RNA fraction for reverse transcription',
            S.EXTRACTION, ((release,R.TEMPLATE), (recovery,R.CONDITION)), (ready, remaining_matrix),
            changes_molecule=False, source=rna_source,
            reason='Exact extraction chemistry, recovery and peptide carryover remain unassigned.')
    g.mark_terminal(Terminal(remaining_matrix.id, Disposition.UNRESOLVED,
                             'Material outside the recovered RNA; exact partition is open.'))
    g.declare_reviewed_scope((recovery.id,), rna_source)
    primer_state = Scene()
    primer_state.strand('Candidate RT primer', [RT_PRIMER])
    primer=g.input('rt_primer','Candidate miRCat33 RT primer; study assignment inferred',K.OLIGO,
                   state=primer_state)
    primed = g.product('primed_rna','Candidate primed 3′ linker on recovered RNA',
                       K.MOLECULAR, state=selected_rna(five_prime=True, primed=True))
    carried_primer = g.product('primed_rt_oligo', 'Previously annealed RT-primer component of the reaction',
                               K.OLIGO, state=primer.state, inferred=True)
    g.react('anneal_rt_primer', 'INFERRED — candidate RT-primer contact', S.HYBRIDIZATION,
            ((ready, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed, carried_primer))
    rt=g.input('rt_enzyme','Source reverse transcriptase; exact SI identity/conditions unreviewed',K.CATALYST)
    rt_supplies=g.input('rt_supplies','Actual RT aggregate functional supplies; sourceSolexaidentity/amounts/stockpackaging remainunreviewed',K.MOLECULAR)
    rt_nt=g.product('rt_nts','Copresent DNA nucleotide functional component, not an extra dose',K.MOLECULAR)
    rt_buffer=g.product('rt_buffer','Copresent RT buffer functional component; exact recipe unreviewed',K.CONDITION)
    g.react('rt_inventory','Actual copying-supply bookkeeping; not physical separation or claimed premix',S.GENERIC,((rt_supplies,R.TEMPLATE),),(rt_nt,rt_buffer),changes_molecule=False)
    rt_view = selected_rna(five_prime=True, copied=True)
    hybrid=g.product('hybrid','Source cDNA with RNA template/carryover retained; observed mutation/deletion signatures are copying outcomes',K.MOLECULAR,state=rt_view,chemical_state={'RNA_retained':True,'cDNA_effect':'crosslink-associated errors inferred, no DNA mutation assigned to RNA'})
    g.react('rt','INFERRED — candidate local product of linker-primed cDNA synthesis',S.REVERSE_TRANSCRIPTION,((primed,R.TEMPLATE),(carried_primer,R.STRUCTURAL),(rt,R.CATALYST),(rt_nt,R.STRUCTURAL),(rt_buffer,R.CONDITION)),(hybrid,))
    f=g.input('pcr_forward','Original Solexa-compatible PCR forward primer; unreviewed TableS5',K.OLIGO);r=g.input('pcr_reverse','Original Solexa-compatible PCR reverse primer; unreviewed TableS5',K.OLIGO);poly=g.input('polymerase','Source PCR enzyme/formulation; exact SI details unreviewed',K.CATALYST)
    pcr_supplies=g.input('pcr_supplies','Actual PCR aggregate functional supplies; sourceSolexaformulation/stockpackaging remainunreviewed',K.MOLECULAR)
    pcr_nt=g.product('pcr_nts','Copresent actual PCR nucleotide functional class',K.MOLECULAR)
    pcr_buffer=g.product('pcr_buffer','Copresent actual PCR buffer functional class',K.CONDITION)
    g.react('pcr_inventory','Actual amplification-supply bookkeeping; no independent fresh component doses',S.GENERIC,((pcr_supplies,R.TEMPLATE),),(pcr_nt,pcr_buffer),changes_molecule=False)
    retained_window = hybrid.state.strands['Conditional complete first strand'].segs
    left = role('Native external left boundary unresolved', inferred=True)
    right = role('Native external right boundary unresolved', inferred=True)
    selected_library_view = Scene.duplex(
        [left, *retained_window, right],
        unpaired=(left.name + "'", right.name + "'",
                  *(part.name + "'" for part in retained_window if part.is_role_token())),
        label='INFERRED — product conditionally retaining the historical-linker cDNA interval',
    )
    mixture = MolecularState(
        'Amplified cDNA and candidate residual RT material',
        tuple(selected_library_view.rows()) + tuple(hybrid.state.rows()),
    )
    amplified=g.product('amplified','Source amplified cDNA plus original templates and other reaction material',
                        K.MOLECULAR, state=mixture)
    g.react('pcr','Source PCR; no inferred cycle count or full primer geometry',S.PCR,((hybrid,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST),(pcr_nt,R.STRUCTURAL),(pcr_buffer,R.CONDITION)),(amplified,),geometry=PCRGeometry.unavailable(hybrid.state,reason='Original Solexa template/primer polymers and strand assembly unreviewed.'))
    reference = historical_pcr_reference()
    g.annotate(DetailView('pcr', 'INFERRED — historical Solexa primer contact reference',
                          reference.statement, state=reference.rows()[:-1]))
    final=select('pcr_gel',amplified,'Source gel-purified PCR material for Solexa; applicable NGS size window unassembled','Source PCR-product gel purification; Sanger>60bp criterion not silently assigned to NGS',
                 K.LIBRARY, state=selected_library_view)
    acquisition_source = 'Granneman et al. 2009, PMC2688437, Results, mapping U3 cross-linking sites'
    solexa = g.input('solexa_sequencing_platform', 'Illumina Solexa, single-end yeast RNA library',
                     K.CONDITION, source=acquisition_source)
    loaded = g.product('solexa_library', 'Gel-purified CRAC library at direct Solexa acquisition', K.LIBRARY,
                       state=final.state)
    g.react('submit_solexa_library', 'Submit the retained cDNA library for direct Solexa sequencing',
            S.GENERIC, ((final, R.TEMPLATE), (solexa, R.CONDITION)), (loaded,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((solexa.id, 'submit_solexa_library', loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Map single-end cDNA reads with Novoalign, including substitutions and deletions.'},
        limitation='Direct Solexa single-end readout. The published Results report average mapped '
                   'insert lengths of 22–34 nt after excluding linkers. The 15–18 nt subset '
                   'is a downstream analysis selection. Actual run cycles and full library '
                   'and run-primer geometry remain unreviewed.'))
    g.declare_reviewed_scope(['yeast','uv_conditions','crosslink','extract_cells','igg_beads','capture_igg',
        'tev_protease','release_tev','tev_eluate','rnases','trim_rna','guanidine','denature','nickel_capture_reagent','nickel_capture','nickel_wash_solution','nickel_wash','phosphatase','repair3','ligation_enzyme','solexa_adapter3','ligate3','pnk','gamma_atp','label5','solexa_adapter5','ligate5','imidazole','elute','tca_recovery_reagent','tca_recovery','rnp_electrophoresis_conditions','rnp_electrophoresis','nitrocellulose','rnp_transfer','gel_membrane_reagent','gel_membrane','proteinase','proteolyze','pcr','pcr_gel_reagent','pcr_gel'],SOURCE)
    g.declare_reviewed_scope(('rt_supplies','rt_inventory','rt_nts','rt_buffer','pcr_supplies','pcr_inventory','pcr_nts','pcr_buffer','rna_recovery','rt_enzyme','rt_primer','pcr_forward','pcr_reverse','polymerase','pcr_gel_kept'),SOURCE)
    g.declare_reviewed_scope(('anneal_rt_primer', 'rt'), SOURCE + ' ' + HISTORICAL_REFERENCE)
    g.add_source_item(SourceItem(
        'unreviewed_original_si', 'Original SI Text and Table S5 Solexa orders',
        'The published Methods delegates the detailed library procedure and orders to '
        'SI Text and Table S5. The PMC associated-data listing identifies the combined '
        'supplement PDF, but the linked file could not be inspected: ' + SUPPLEMENT
        + '. Figure 1 and the Edinburgh version-of-record mirror support the preparation '
        'overview. The native Solexa adapter and primer orders, and the detailed operations '
        'delegated to that original, remain open.'))
    return g

def render_page():
    from page import head

    graph = protocol_graph()
    plan = graph.sequencing['solexa_library']
    start = graph.materials['linked3']
    route = Workflow(MolecularState('Protein-associated RNA carrying its 3′ linker',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('linked5', 'Attach the 5′ linker to the phosphorylation product',
         'The recovered RNA fragment lies between two linkers. The drawn bodies are a historical inference.'),
        ('recovered_rna', 'Select the crosslinked complexes and release their RNA',
         'Gel selection and protein digestion leave the linker-bearing RNA for copying. '
         'A peptide remnant can remain at the crosslink.'),
        ('hybrid', 'Copy the RNA from its 3′ linker',
         'The candidate primer pairs to the historical linker. Copying can introduce the '
         'substitution or deletion signatures used in the analysis.'),
        ('solexa_library', 'Recover the amplified cDNA library',
         'The inferred duplex preserves the candidate copied-linker regions. Native PCR '
         'contacts and terminal bases await the original Solexa oligo table.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_crac.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Solexa readout</h2>',
        sp.read_spec_table((sp.read_spec(
            'Read 1', None, plan.read_uses['Read 1'], 'include'),),
            'Direct single-end sequencing of cDNA copied from protein-associated yeast RNA. '
            'The reported averages of 22–34 nt describe inserts after linker trimming. '
            'The original Table S5 and exact run cycle count remain open.'),
        '<h2>From linker-bearing RNA to the Solexa library</h2>',
        workflow_panel(route),
        '<details><summary>Full yeast preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'solexa_library')),
        '</details>',
        '<details><summary>Separate TEV eluate Northern analysis</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'tev_northern_signal', stop_steps={'allocate_tev_northern'}), reference=True),
        '</details>',
        '<details><summary>Historical Solexa primer reference and original supplement</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        f'<p>The <a href="{SUPPLEMENT}">linked original supplement</a> is required for '
        f'the Solexa oligos and detailed preparation. A <a href="{LINKER_ATTRIBUTION}">'
        '2010 follow-up</a> attributes the candidate linker names to the 2009 method.</p>',
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a,b=original_sanger_linkers()
    c('original inverted endpoint remains a thymidine nucleotide',(b.block.base,b.block.orientation,b.block_end),('T','reported_inverted','5-prime'))
    try:b.ordinary_linear_dna();bad=False
    except ValueError:bad=True
    c('inverted/body-unknown linker cannot silently flatten into ordinary DNA',bad,True)
    g=protocol_graph();c('RNA remains present after modeled copying',g.materials['hybrid'].chemical_state['RNA_retained'],True)
    c('NGS adapter material does not adopt separate Sanger inventory',g.materials['solexa_adapter5'].chemical_state,None)
    source=Source(sources_root()/'crac__10.1073+pnas.0901997106'/'pnas.0901997106_PMC2688437.html.txt','published main1147/1171')
    if have(c,source,label='source platform distinction'):
        text=' '.join(source.path.read_text().split());c('original explicitly changes linkers for Solexa','linkers that are compatible with Illumina Solexa' in text,True)
    c('Guanidine is a molecular contribution',g.materials['guanidine'].kind,K.MOLECULAR)
    c('TCA is a molecular precipitation reagent',g.materials['tca_recovery_reagent'].kind,K.MOLECULAR)
    c('The original Solexa-specific SI remains a required publication item',
      g.publication_problems(), ["authoritative source item 'unreviewed_original_si' is not accounted for"])
    c('Copying NT components have actual supply provenance',g.producer_of('rt_nts').id,'rt_inventory')
    c.report(exit_on_fail=True)
if __name__=='__main__':selftest()
