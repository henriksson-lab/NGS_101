"""Native 3P-seq with source-qualified representative molecules."""
from dataclasses import dataclass
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, workflow_from_protocol_graph, workflow_panel
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from illumina import TRUSEQ_READ1
from seqprimers import custom, locate

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None,condition=None):
    if condition is None:
        condition = g.input(key + '_condition', label, K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g, key, x, label, kind, *, reagent, catalyst=False, product, state=None):
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    output = g.product(key + '_product', product, K.MOLECULAR, state=state)
    g.react(key, label, kind, ((x, R.TEMPLATE),
                             (stock, R.CATALYST if catalyst else R.CONDITION)), (output,))
    return output

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Jan et al., final 3P-Seq Libraries and Distal mRNA cleavage sites. The linked Bartel Lab November 2010 protocol supplies the finishing oligos and reference workup.'
RNA_ARM='AGCGUGUAGGGCACCAU'
DNA_ARM='GCACATAC'
SPLINT='ATGGTGCCCTACACGCTTTTTTTTT'
RT_PRIMER='GTATGTGCATGGTGCCCTACACGCT'
GDNA_PRIMER = custom(
    'Read 1', 'Illumina gDNA sequencing primer', TRUSEQ_READ1,
    'Bartel Lab November 2010 3P-seq protocol step 6 and Illumina genomic DNA oligo table')
READ_PROCESSING = ('Reverse-complement before genomic alignment. Keep uniquely aligned tags '
                   'with at least two terminal adenylates, including at least one untemplated base.')
from illumina import INDEX2_PRIMER_RC
SECOND=INDEX2_PRIMER_RC
@dataclass(frozen=True)
class MixedAdapter:
    rna:str=RNA_ARM
    dna:str=DNA_ARM
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or not self.dna or set(self.dna)-set('ACGT'):raise ValueError('OrderedRNAandDNAblocksrequired')
    def scene(self):
        sc=Scene();sc.strand('adapter',[Segment('RNAarm',self.rna),Segment('DNAarm',self.dna)],mod5='phosphate',mod3='biotin');return sc
    def flatten_dna(self):raise ValueError('ActualRNAarmcannotbecomeordinaryDNA')
    def selected_rt_extension(self,polyA_length):
        if type(polyA_length)is not int or polyA_length<0:raise ValueError('ExplicitpolyAlengthrequired')
        return RT_PRIMER+'T'*polyA_length
def poly_a_acceptor(adapter=None):
    adapter = MixedAdapter() if adapter is None else adapter
    tail = Segment('terminal poly(A)', 'A' * (len(SPLINT) - len(adapter.rna)), inferred=True)
    view = Scene()
    view.strand('mRNA', [tail], label='INFERRED — representative native terminal poly(A) window',
                mod3='OH')
    return view


def capture_ligation_geometry(adapter, substrate=None):
    """Check a representative local poly(A) end against the printed splint."""
    adapter_site, tail_site = SPLINT[:len(adapter.rna)], SPLINT[len(adapter.rna):]
    substrate = poly_a_acceptor(adapter) if substrate is None else substrate
    tail = substrate.strands['mRNA'].segs[0]
    rna_arm = Segment('RNAarm', adapter.rna)
    dna_arm = Segment('DNAarm', adapter.dna)
    sc = Scene()
    sc.strand('mRNA', [tail], mod3='OH')
    sc.anneal('splint', [Segment('adapter site', adapter_site),
                         Segment('tail site', tail_site)],
              to='mRNA', pair=('tail site', tail.name))
    sc.anneal('adapter', [rna_arm, dna_arm], to='splint',
              pair=(rna_arm.name, 'adapter site'), mod5='phosphate', mod3='biotin')
    sc.ligation_end('mRNA', tail.name, kind='splinted', polarity='3-prime',
                    owner='substrate', text='Terminal RNA 3′ hydroxyl')
    sc.ligation_end('adapter', rna_arm.name, kind='splinted', polarity='5-prime',
                    owner='adapter', text='Adapter RNA 5′ phosphate')
    return AdapterLigationGeometry.known(
        'splinted', substrate, sc, statement='Representative terminal poly(A) register on the printed DNA splint. '
        'Full native tails and the occupied fraction remain variable.',
    )


def tail_copy_view(adapter, *, extended):
    """Draw the adapter contact and a representative terminal tail window."""
    tail = Segment('illustrated terminal poly(A) window', 'A' * 8, inferred=True)
    rna_arm = Segment('RNA arm', adapter.rna)
    dna_arm = Segment('DNA arm', adapter.dna)
    primer_5 = Segment('primer paired to DNA arm', RT_PRIMER[:len(dna_arm.top)])
    primer_3 = Segment('primer paired to RNA arm', RT_PRIMER[len(dna_arm.top):])
    copied = [Segment('copied dT window', 'T' * len(tail.top), inferred=True)] if extended else []
    sc = Scene()
    sc.strand('captured RNA', [Segment('upstream RNA', '[RNA]', placeholder=True),
                              tail, rna_arm, dna_arm], mod3='biotin')
    sc.junction('captured RNA', tail.name, rna_arm.name)
    sc.anneal('DNA copy' if extended else 'tail-copy primer', [primer_5, primer_3, *copied],
              to='captured RNA', pair=(primer_3.name, rna_arm.name))
    return sc


@dataclass(frozen=True)
class SelectedRNaseHRelease:
    upstream:str
    original_tail:int
    retained_tail:int
    def __post_init__(self):
        if not self.upstream or set(self.upstream)-set('ACGU') or type(self.original_tail)is not int or type(self.retained_tail)is not int or not 0<=self.retained_tail<=self.original_tail:raise ValueError('ExplicitselectedRNA/tailcleavageboundaryrequired;notyieldprediction')
    @property
    def released_rna(self):return self.upstream+'A'*self.retained_tail
    @property
    def tail_residues(self):return 'A'*(self.original_tail-self.retained_tail)
def protocol_graph():
    g=ProtocolGraph('3P-seq — selected native nematode library',authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','30 µg extracted nematode total RNA',K.MOLECULAR,primary=True,
              source='Jan et al., final 3P-Seq Libraries; Lau et al. 2001 Supplementary Methods, p. 3')
    selection = g.input('oligo_dt_beads', 'Dynabeads Oligo(dT)25', K.SELECTION)
    enriched = g.product('poly_a_enriched', 'Recovered poly(A)-enriched RNA', K.MOLECULAR,
                         state=poly_a_acceptor(), inferred=True)
    excluded = g.product('poly_a_excluded', 'Material excluded by poly(A) enrichment', K.WASTE)
    g.react('poly_a', 'Poly(A) RNA enrichment', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (selection, R.SELECTION)), (enriched, excluded))
    g.discard(excluded, 'Physically excluded fraction with unassigned composition.')
    enrichment_guide = 'Bartel Lab November 2010 3P-Seq protocol, step 1 p. 3'
    wash_buffer = g.input('poly_a_wash_buffer', 'Low-salt Buffer B from the lab protocol',
                          K.CONDITION, source=enrichment_guide, inferred=True)
    washed = clean(g, 'poly_a_wash', enriched, 'INFERRED — wash retained beads twice with Buffer B',
                   condition=wash_buffer, state=enriched.state)
    elution = g.input('poly_a_elution_buffer', 'Prewarmed Tris elution buffer from the lab protocol',
                      K.CONDITION, source=enrichment_guide, inferred=True)
    eluted = clean(g, 'poly_a_elute', washed, 'INFERRED — warm and collect poly(A) RNA supernatant',
                   condition=elution, state=washed.state)
    x = clean(g, 'poly_a_precipitate', eluted,
              'INFERRED — precipitate recovered poly(A) RNA before adapter ligation', state=eluted.state)
    g.declare_reviewed_scope(('poly_a_wash_buffer', 'poly_a_wash', 'poly_a_elution_buffer',
                             'poly_a_elute', 'poly_a_precipitate_condition',
                             'poly_a_precipitate'), enrichment_guide)
    a=MixedAdapter();adapter=g.input('capture_adapter','Source5P-RNA/DNAchimera-3biotin',K.ADAPTER,state=a.scene(),chemical_state=a);splint=g.input('splint','SourceDNApolydTsplint',K.OLIGO,state=Scene());g.materials[splint.id].state.strand('splint',[Segment('sourceSplint',SPLINT)])
    enzyme = g.input('rnl2', 'Source Rnl II RNA ligase, 1 U for 16 hours', K.CATALYST)
    tail = x.state.strands['mRNA'].segs[0]
    adapter_parts = adapter.state.strands['adapter'].segs
    sealed = Scene()
    sealed.strand('selected tagged RNA', (tail, *adapter_parts), mod3='biotin',
                  label='INFERRED — local RNA–adapter product')
    sealed.junction('selected tagged RNA', tail.name, adapter_parts[0].name,
                    'RNA 3′ end to capture adapter 5′ end')
    mix = g.product('ligated', 'Adapter-bearing RNA, unligated RNA, adapter and splint',
                    K.MOLECULAR, state=sealed, inferred=True)
    g.react('splint_ligate','SourcepolyAendsplintligation',S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(splint,R.STRUCTURAL),(enzyme,R.CATALYST)),(mix,),geometry=capture_ligation_geometry(a, x.state))
    extracted = clean(g, 'ligation_phenol_extract', mix,
                      'Recover the RNA fraction by phenol extraction', state=mix.state)
    x = clean(g, 'ligation_workup', extracted,
              'Precipitate recovered RNA before partial RNase T1 digestion', state=extracted.state)
    x=op(g,'t1',x,'SourcepartialRNaseT122C20min',S.DIGESTION,reagent='SourceRNaseT1cutsafterG',catalyst=True,product='Adapter-bearing3terminalRNAfragmentsplusotherRNApieces/splint/adapter/remnants;nodigestiondiscard')
    primary_methods = "Jan et al., final 3P-Seq Libraries, Bartel Lab publisher PDF"
    beads = g.input('capture_beads', 'Dynabeads M-280 streptavidin', K.SELECTION)
    b_buffer = g.input('b_buffer', 'B buffer (5 mM Tris-Cl pH 7.5, 0.5 mM EDTA, 1 M NaCl)',
                       K.CONDITION)
    w_buffer = g.input('w_buffer', 'W buffer (10 mM Tris-Cl pH 7.5, 1 mM EDTA, 50 mM NaCl)',
                       K.CONDITION)
    bound = g.product('bound', 'Bead-bound biotin-adapter RNA and unquantified carryover',
                      K.MOLECULAR)
    other = g.product('capture_other', 'Physically separated unbound fraction', K.WASTE)
    g.react('capture', 'Capture tagged RNA on streptavidin beads in B buffer',
            S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (beads, R.SELECTION), (b_buffer, R.CONDITION)),
            (bound, other), source=primary_methods)
    g.discard(other, 'Material outside the physically selected bead fraction.')
    b_washed = clean(g, 'wash_bound_b', bound, 'Wash the captured beads once with B buffer',
                     condition=b_buffer)
    first_wash = clean(g, 'wash_bound_w_first', b_washed,
                       'Wash captured beads with W buffer at 50 °C', condition=w_buffer)
    w_washed = clean(g, 'wash_bound_w', first_wash,
                     'Repeat the W-buffer wash at 50 °C', condition=w_buffer)
    rt_buffer = g.input('tail_rt_buffer', 'Invitrogen reverse-transcription buffer', K.CONDITION)
    x = g.product('equilibrated_beads', 'Captured RNA on beads equilibrated for reverse transcription',
                  K.MOLECULAR)
    g.react('equilibrate_beads', 'Equilibrate the washed beads in reverse-transcription buffer',
            S.GENERIC, ((w_washed, R.TEMPLATE), (rt_buffer, R.CONDITION)), (x,),
            changes_molecule=False)
    tail_source = 'Jan et al., final 3P-Seq Libraries and Figure 1a, step 4'
    primer_view = Scene()
    primer_view.strand('primer', [Segment('tail-copy primer', RT_PRIMER)])
    primer = g.input('tail_rt_primer', 'Source adapter-complementary RT primer', K.OLIGO,
                     state=primer_view, source=tail_source)
    primed = g.product('tail_primed', 'Bead-bound preparation with a representative primed RNA',
                       K.MOLECULAR, state=tail_copy_view(a, extended=False))
    g.react('tail_anneal', 'INFERRED — show the RT primer paired to the mixed adapter',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed,),
            source=tail_source)
    dttp = g.input('dttp', 'dTTP, the sole nucleotide supplied for tail copying', K.MOLECULAR)
    cat = g.input('ssiii', 'SuperScript III', K.CATALYST)
    rt = g.product('tail_hybrid', 'Copied tail hybrids, retained bead-bound RNA and other '
                   'reaction material', K.MOLECULAR, state=tail_copy_view(a, extended=True))
    g.react('tail_rt', 'INFERRED — extend the bound primer with reverse transcriptase and dTTP',
            S.EXTENSION, ((primed, R.TEMPLATE), (dttp, R.NUCLEOTIDES), (cat, R.CATALYST)), (rt,),
            source=tail_source)
    x=op(g,'rnase_h',rt,'SourceRNaseH37C25minreleasetail-shortenedRNA',S.DIGESTION,reagent='SourceRNaseH',catalyst=True,product='ReleasedRNAclassespluscleavedRNAresidues,DNAprimer,mixedadapter/biotin/beadsandremnantsbeforephysicalcollection')
    rna_body = Segment("Released genomic RNA and any upstream tail residue",
                       "N" * 12, placeholder=True,
                       note="Unknown transcript interval and residual tail length.")
    terminal_a = Segment("Terminal adenylate of selected 3P class", "A")
    rna_regions = [rna_body, terminal_a]
    ready = Scene()
    ready.strand("released RNA", rna_regions, mod5="OH", mod3="OH",
                 label="Selected released 3P substrate with a terminal adenylate")
    ready.ligation_end("released RNA", terminal_a.name, kind="single-strand", polarity="3-prime",
                       owner="substrate")
    released = g.product("released", "Collected RNA including the terminal-A 3P class",
                         K.MOLECULAR, state=ready)
    remain = g.product("bead_residue", "Bead-associated mixed adapter, primer and RNA remnants",
                       K.MOLECULAR)
    g.react("collect_release", "Collect the RNA released by RNase H", S.CLEANUP,
            ((x, R.TEMPLATE),), (released, remain), changes_molecule=False)
    g.mark_terminal(Terminal(remain.id, Disposition.UNRESOLVED, "Later bead and remnant fate is unassigned."))
    x = clean(g, "rna_precip", released, "Precipitate the released RNA", state=released.state)
    adapter_body = Segment("second adapter body", SECOND)
    adapter_view = Scene()
    adapter_view.strand("second_adapter", [adapter_body], mod5="App", mod3="C3 spacer")
    adapter_view.ligation_end("second_adapter", adapter_body.name, kind="single-strand", polarity="5-prime")
    activation_source = (
        "Jan et al., final 3P-Seq Libraries and ref. 29; Bartel Lab November 2010 "
        "oligo list; Lau et al. 2001 Supplementary Methods, p. 3."
    )
    adapter_precursor = Scene()
    adapter_precursor.strand("second_adapter", [adapter_body], mod5="P", mod3="C3 spacer")
    precursor = g.input("second_adapter_precursor", "5′-phosphorylated, C3-blocked Solexa donor",
                        K.ADAPTER, state=adapter_precursor, source=activation_source, inferred=True)
    reagent = g.input("second_adapter_activator", "Adenosine 5′-phosphorimidazolide",
                      K.CONDITION, source=activation_source, inferred=True)
    activated = g.product("second_adapter_activated", "Adenylated adapter and activation mixture",
                          K.MOLECULAR, state=adapter_view, inferred=True)
    g.react("activate_second_adapter", "INFERRED — adenylate the separate 3′ Solexa adapter",
            S.CHEMICAL_CONVERSION, ((precursor, R.TEMPLATE), (reagent, R.CONDITION)),
            (activated,), source=activation_source)
    a = g.product("second_adapter", "Gel-purified 5′ App DNA adapter with 3′ C3 spacer",
                  K.ADAPTER, state=adapter_view, inferred=True)
    adapter_waste = g.product("second_adapter_other", "Separated adapter purification fractions",
                              K.WASTE)
    g.react("purify_second_adapter", "Gel-purify the activated adapter", S.CLEANUP,
            ((activated, R.TEMPLATE),), (a, adapter_waste), source=activation_source)
    g.discard(adapter_waste, "Fractions not selected for ligation.")
    g.declare_reviewed_scope(
        (precursor.id, reagent.id, "activate_second_adapter", "purify_second_adapter", a.id),
        activation_source)
    cat = g.input("t4rnl1", "Source T4 RNA ligase 1", K.CATALYST)
    product_view = Scene()
    released_regions = x.state.strands["released RNA"].segs
    donor_regions = a.state.strands["second_adapter"].segs
    product_view.strand("regional ligated RNA", [*released_regions, *donor_regions],
                        mod5="OH", mod3="C3 spacer")
    product_view.junction("regional ligated RNA", released_regions[-1].name, donor_regions[0].name)
    y = g.product("second_ligated", "RNA with second adapter plus free adapter and other remnants",
                  K.MOLECULAR, state=product_view)
    g.react("second_ligation", "Ligate the preadenylated DNA adapter", S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (cat, R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", x.state, a.state,
                statement="The source ligates the 5′ preadenylated adapter to the released RNA. "
                          "The active RNA 3′ hydroxyl is drawn without assigning the residual A count."))
    gel_source = 'Jan et al., 3P-Seq Libraries, associated PMC3057491 PDF p. 7'
    gel = g.input('rna_gel_condition', 'RNA size-selection gel', K.SELECTION,
                  source=gel_source)
    excised = g.product('rna_gel_selected', 'Excised gel containing the 75–300 nt RNA fraction',
                        K.MOLECULAR, state=y.state, source=gel_source)
    excluded = g.product('rna_gel_excluded', 'Gel outside the excised interval', K.WASTE,
                         source=gel_source)
    g.react('rna_gel', 'Excise the 75–300 nt RNA interval', S.SELECTION,
            ((y, R.TEMPLATE), (gel, R.SELECTION)), (excised, excluded),
            changes_molecule=False, source=gel_source)
    g.discard(excluded, 'Gel outside the excised RNA interval does not enter recovery.')
    x = clean(g, 'rna_gel_recovery', excised, 'Recover RNA from the excised gel',
              state=y.state)
    g.declare_reviewed_scope(('rna_gel_recovery', 'rna_gel_recovery_condition'), gel_source)
    finishing_source = (
        "Bartel Lab November 2010 3P-Seq protocol, oligonucleotide list and steps 5b–5d; "
        "linked by the defining Methods."
    )
    phosphorylated = Scene()
    phosphorylated.strand("preadapted RNA", [*rna_regions, adapter_body],
                           mod5="P", mod3="C3 spacer")
    phosphorylated.ligation_end("preadapted RNA", rna_body.name,
                                kind="single-strand", polarity="5-prime", owner="substrate")
    kinase = g.input("finishing_phosphate_reagent", "T4 polynucleotide kinase",
                     K.CATALYST, source=finishing_source)
    prepared = g.product("finishing_phosphate_product",
                         "Selected 5′-phosphorylated RNA bearing the 3′ adapter",
                         K.MOLECULAR, state=phosphorylated)
    g.react("finishing_phosphate", "Phosphorylate the RNA 5′ end", S.END_REPAIR,
            ((x, R.TEMPLATE), (kinase, R.CATALYST)), (prepared,), source=finishing_source)

    extracted = clean(g, "finishing_phosphate_extract", prepared,
                      "Recover kinase-treated RNA by phenol–chloroform extraction",
                      state=phosphorylated)
    pellet = clean(g, "finishing_phosphate_pellet", extracted,
                   "Precipitate the kinase-treated RNA before 5′ adapter ligation",
                   state=phosphorylated)
    ligation_buffer = g.input("finishing_five_prime_buffer", "Source ATP-containing T4 RNA ligase 1 buffer",
                              K.CONDITION, source=finishing_source)
    g.declare_reviewed_scope((
        "finishing_phosphate_extract", "finishing_phosphate_extract_condition",
        "finishing_phosphate_pellet", "finishing_phosphate_pellet_condition",
        "finishing_five_prime_buffer",
    ), finishing_source)

    five_prime = Segment("Solexa 5′ RNA adapter", "GUUCAGAGUUCUACAGUCCGACGAUC")
    five_prime_view = Scene()
    five_prime_view.strand("Solexa adapter", [five_prime], mod3="OH")
    five_prime_view.ligation_end("Solexa adapter", five_prime.name, kind="single-strand",
                               polarity="3-prime", owner="adapter")
    adapter = g.input("finishing_five_prime_adapter", "Bartel Lab Solexa 5′ RNA adapter",
                      K.ADAPTER, state=five_prime_view, source=finishing_source)
    ligase = g.input("finishing_five_prime_reagent", "T4 RNA ligase 1",
                     K.CATALYST, source=finishing_source)
    retained_regions = pellet.state.strands["preadapted RNA"].segs
    first_adapter_regions = adapter.state.strands["Solexa adapter"].segs
    two_adapter = Scene()
    two_adapter.strand("template", [*first_adapter_regions, *retained_regions],
                       label="Representative RNA flanked by the two source adapters", mod3="C3 spacer")
    two_adapter.junction("template", first_adapter_regions[-1].name, retained_regions[0].name)
    two_adapter.junction("template", retained_regions[-2].name, retained_regions[-1].name)
    joined = g.product("finishing_five_prime_product",
                       "RNA bearing both adapters and accompanying reaction material",
                       K.MOLECULAR, state=two_adapter)
    g.react("finishing_five_prime", "Ligate the Solexa 5′ RNA adapter", S.LIGATION,
            ((pellet, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (ligation_buffer, R.CONDITION)),
            (joined,), source=finishing_source,
            geometry=AdapterLigationGeometry.known(
                "single-strand", pellet.state, adapter.state,
                statement="The adapter 3′ hydroxyl joins the phosphorylated RNA 5′ end. "
                          "The RNA already carries the DNA adapter at its 3′ end."))
    x = clean(g, "finishing_rna_gel", joined, "Gel-purify the doubly adapted RNA",
              state=two_adapter)
    rt_sequence = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACG"
    rt_primer = Segment("Source Solexa RT primer", rt_sequence)
    contact = Scene()
    paired = Segment("3′ adapter binding interval", revcomp(rt_sequence[-18:]))
    start = adapter_body.top.index(paired.top)
    prefix = Segment("3′ adapter before the binding interval", adapter_body.top[:start])
    contact.strand("template", [five_prime, *rna_regions, prefix, paired], mod3="C3 spacer")
    contact.anneal("primer", [Segment("RT primer 5′ extension", rt_sequence[:-18]),
                              Segment("RT primer paired 3′ tract", rt_sequence[-18:])],
                   to="template", pair=("RT primer paired 3′ tract", paired.name))
    primer_view = Scene()
    primer_view.strand("primer", [rt_primer])
    primer = g.input("finishing_rt_primer", "Bartel Lab Solexa RT primer", K.OLIGO,
                     state=primer_view, source=finishing_source)
    polymerase = g.input("finishing_rt_enzyme", "SuperScript III", K.CATALYST, source=finishing_source)
    forward_sequence = "CAAGCAGAAGACGGCATACGAGTTCAGAGTTCTACAGTCCGA"
    forward_arm = Segment("Solexa forward primer 3′ arm", forward_sequence[-21:])
    adapter_dna = five_prime.top.replace("U", "T")
    complete_copy = Construct([
        rt_primer,
        Segment("Copy of the remaining 3′ adapter", revcomp(prefix.top), inferred=True),
        Segment("Copy of the first RNA nucleotide reached", revcomp(terminal_a.top), inferred=True),
        Segment("Further RNA-derived cDNA", "N" * len(rna_body.top), placeholder=True),
        Segment("Copy of the remaining 5′ adapter bases", revcomp(adapter_dna[len(forward_arm.top):]),
                inferred=True),
        Segment("Complement of source 5′ adapter prefix", revcomp(adapter_dna[:len(forward_arm.top)]),
                inferred=True),
    ], name="Conditional full first strand across both adapter junctions")
    recovered_strand = Scene()
    recovered_strand.strand("adapter-complete first strand", complete_copy.segments,
                            label="INFERRED — cDNA extended across the entire 5′ adapter")
    recovered_strand.note("adapter-complete first strand",
                          "The polymerase can also make shorter copies. Their extent is open.")
    retained_rt = Scene()
    retained_rt.strand("RNA template", [five_prime, *rna_regions, prefix, paired], mod3="C3 spacer")
    retained_rt.anneal("cDNA", [Segment("RT primer 5′ extension", rt_sequence[:-18]),
                               Segment("RT primer paired 3′ tract", rt_sequence[-18:]),
                               *complete_copy.segments[1:]], to="RNA template",
                       pair=("RT primer paired 3′ tract", paired.name),
                       unpaired=("RT primer 5′ extension",),
                       label="INFERRED — selected adapter-complete cDNA")
    output = g.product("finishing_rt_product", "cDNA plus original RNA and RT reaction material",
                       K.MOLECULAR, state=retained_rt)
    from protocol_graph import DetailView
    g.annotate(DetailView(x.id, "INFERRED — Solexa RT primer on the 3′ adapter",
                          "The 18-base primer tract pairs to the matching 3′ adapter interval.",
                          state=contact.rows()))
    rt_nucleotides = g.input("finishing_rt_dntps", "Solexa RT dNTP mix", K.MOLECULAR,
                             source=finishing_source)
    rt_buffer = g.input("finishing_rt_buffer", "SuperScript RT buffer and DTT", K.CONDITION,
                        source=finishing_source)
    no_rt = g.product("finishing_no_rt_control", "Frozen 3 µL no-RT control",
                      K.MOLECULAR, state=contact)
    prepared = g.product("finishing_rt_prepared", "Production RNA, primer and nucleotide mixture",
                         K.MOLECULAR, state=contact)
    g.react("finishing_rt_allocate", "Prepare the RT mixture and reserve the no-RT control",
            S.SPLIT, ((x, R.TEMPLATE), (primer, R.STRUCTURAL),
                      (rt_nucleotides, R.NUCLEOTIDES), (rt_buffer, R.CONDITION)),
            (prepared, no_rt), source=finishing_source)
    g.mark_terminal(Terminal(no_rt.id, Disposition.STORED,
                             "Reserved before SuperScript addition for a separate control PCR."))
    g.react("finishing_rt", "Reverse-transcribe the adapter-flanked RNA", S.REVERSE_TRANSCRIPTION,
            ((prepared, R.TEMPLATE), (prepared, R.SELF_PRIMER), (polymerase, R.CATALYST)),
            (output,), source=finishing_source)
    x = output
    hydrolyzed_view = deepcopy(recovered_strand)
    hydrolyzed_view.strand("RNA-derived material", [
        Segment("Hydrolyzed RNA and possible residual template", "[RNA-derived material]", placeholder=True),
    ],
                          label="RNA-derived products remain in the tube until physical workup")
    x = op(g, "finishing_hydrolysis", x, "INFERRED — hydrolyze the RNA template",
           S.CHEMICAL_CONVERSION, reagent="Cited alkaline hydrolysis",
           product="cDNA and hydrolyzed RNA remnants", state=hydrolyzed_view)
    neutralized = op(g, "finishing_neutralize", x, "Neutralize the hydrolyzed RT mixture",
                     S.QUENCHING, reagent="Source HEPES pH 7",
                     product="Neutralized cDNA mixture with hydrolysis products", state=x.state)
    for_desalting = g.product("finishing_desalt_input", "30 µL selected for G-25 desalting",
                              K.MOLECULAR, state=neutralized.state, inferred=True)
    frozen = g.product("finishing_rt_frozen", "Remainder of the neutralized RT mixture",
                       K.MOLECULAR, state=neutralized.state, inferred=True)
    g.react("finishing_desalt_allocate", "Allocate the G-25 input and freeze the rest",
            S.SPLIT, ((neutralized, R.TEMPLATE),), (for_desalting, frozen), source=finishing_source)
    g.mark_terminal(Terminal(frozen.id, Disposition.STORED, "Frozen remainder outside this PCR."))
    desalted = clean(g, "finishing_workup", for_desalting, "Desalt the selected RT material on G-25",
                     state=recovered_strand)
    x = g.product("finishing_pcr_aliquot", "10 µL desalted RT preparation for selected PCR",
                  K.MOLECULAR, state=desalted.state, inferred=True)
    excess = g.product("finishing_desalted_remainder", "Other desalted RT material",
                       K.MOLECULAR, state=desalted.state, inferred=True)
    g.react("finishing_pcr_allocate", "Select the reported desalted PCR input",
            S.SPLIT, ((desalted, R.TEMPLATE),), (x, excess), source=finishing_source, changes_molecule=False)
    g.mark_terminal(Terminal(excess.id, Disposition.UNRESOLVED, "Remainder fate unassigned."))
    forward_construct = Construct([
        Segment("Solexa forward 5′ tail", forward_sequence[:-len(forward_arm.top)]), forward_arm,
    ], name="Source Solexa PCR forward primer")
    forward_extension = PrimerExtension(
        complete_copy, forward_construct, len(forward_arm.top),
        "The first strand must reach the entire 5′ RNA adapter before the forward primer can extend.")
    forward_daughter = forward_extension.product("Conditional Solexa forward daughter")
    forward = g.input("pcr_primer_f", "Solexa PCR forward primer", K.OLIGO,
                      state=forward_construct, source=finishing_source)
    reverse_sequence = "AATGATACGGCGACCACCGA"
    reverse_construct = Construct([Segment("Solexa reverse", reverse_sequence)])
    reverse = g.input("pcr_primer_r", "Solexa PCR reverse primer", K.OLIGO,
                      state=reverse_construct, source=finishing_source)
    reverse_extension = PrimerExtension(
        forward_daughter, reverse_construct, len(reverse_sequence),
        "The original reverse primer can extend on the conditional forward daughter.")
    g.annotate(DetailView(
        x.id, 'INFERRED — Solexa reverse primer on the conditional forward daughter',
        f'The original reverse primer pairs across all {len(reverse_sequence)} bases on the '
        'forward daughter calculated from a complete first strand. The occupancy and '
        'composition of the native PCR population remain open.',
        state=reverse_extension.rows(),
    ))
    enzyme = g.input("pcr_reagent", "Phusion Hot Start DNA polymerase", K.CATALYST, source=finishing_source)
    nucleotides = g.input("pcr_dntps", "PCR dNTP stock", K.MOLECULAR, source=finishing_source)
    buffer = g.input("pcr_buffer", "Phusion PCR buffer", K.CONDITION, source=finishing_source)
    pcr_program = g.input(
        "finishing_pcr_program",
        "November 2010 reference: 98 °C for 1 min; 16–20 cycles of 98 °C for 15 s, "
        "60 °C for 30 s and 72 °C for 30 s; 72 °C for 10 min, then 4 °C hold",
        K.CONDITION, source=finishing_source, inferred=True)
    g.declare_reviewed_scope((pcr_program.id,), finishing_source)
    conditional_copy = reverse_extension.product("Conditional full PCR copy")
    duplex_parts = [
        Segment(part.name, "N" * 12, placeholder=True, inferred=True)
        if part.placeholder else part
        for part in conditional_copy
    ]
    duplex_view = Scene.duplex(duplex_parts, label="Conditional full PCR duplex")
    amplified = g.product("pcr_product", "Amplified DNA library with a conditional representative duplex",
                          K.MOLECULAR, state=duplex_view, inferred=True)
    g.react("pcr", "Amplify the cDNA library with the named Solexa primers", S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (enzyme, R.CATALYST), (nucleotides, R.NUCLEOTIDES), (buffer, R.CONDITION),
             (pcr_program, R.CONDITION)),
            (amplified,), source=finishing_source,
            geometry=StrandPCRGeometry(
                x.state,
                (PCRStrandContact("adapter-complete first strand", forward.id,
                                  forward_construct, len(forward_arm.top)),),
                "The source Solexa primer contacts the carried adapter-complete cDNA class. "
                "The opposite primer requires a subsequent copy. The actual fraction of each class "
                "and complete PCR output remain unresolved."))
    x = amplified
    x = clean(g, "finishing_pcr_precipitation", x, "Precipitate amplified DNA with ethanol", state=x.state)
    gel = g.input("finishing_pcr_gel", "2% agarose gel with SYBR Gold visualization",
                  K.SELECTION, source=finishing_source)
    selected = g.product("finishing_pcr_gel_band", "Excised interval containing 150–375 bp DNA",
                         K.MOLECULAR, state=x.state)
    excluded = g.product("finishing_pcr_gel_excluded", "Gel outside the excised interval", K.WASTE)
    g.react("select_finishing_pcr_band", "Select the reported 150–375 bp DNA interval",
            S.SELECTION, ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, excluded),
            changes_molecule=False, source=finishing_source)
    g.discard(excluded, "Outside the selected library interval.")
    x = clean(g, "finishing_gel", selected, "Recover selected DNA using the MinElute gel kit", state=selected.state)
    from protocol_graph import SourceCoverage
    g.add_source_item(SourceItem(
        "finishing_sources", finishing_source, "Solexa finishing oligo identities and orders.",
    ))
    g.cover_source_item(SourceCoverage(
        "finishing_sources", "modelled", "pcr",
        "The verified forward primer lands on the represented full RT copy. The reverse primer "
        "lands on the computed forward daughter. Both orders are explicit inputs.",
    ))
    g.annotate(DetailView(
        x.id, 'INFERRED — both primer-derived ends on a conditional PCR product',
        'This duplex follows two successive extensions from a first strand that copied both adapter '
        'junctions. The unknown insert remains paired but unspecified. Native product composition '
        'is unassigned.',
        state=Scene.duplex(duplex_parts, label='Conditional full PCR duplex').rows(),
    ))
    lib=g.product('library','Gel-selected 3P-seq DNA library',K.LIBRARY,state=x.state);g.react('identity','Retain the selected 3P-seq library',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    paired_seq = revcomp(TRUSEQ_READ1)
    retained_complement = Construct(lib.state.strands['bottom'].segs)
    retained_sequence = retained_complement.top()
    primer_start = retained_sequence.index(paired_seq)
    if primer_start == 0:
        raise ValueError("The selected sequencing-primer site needs an adjacent insert base")
    rna_boundary = retained_sequence[primer_start - 1:primer_start]
    footprint = Segment('Complementary gDNA primer footprint', paired_seq, inferred=True)
    boundary = Segment('RNA-derived nucleotide immediately upstream', rna_boundary, inferred=True)
    gdna_view = Scene()
    gdna_view.strand('conditional library strand', [boundary, footprint],
                     label='INFERRED — complementary strand containing the adapter–insert boundary')
    gdna_view.anneal('gDNA sequencing primer', [Segment('Published Illumina gDNA primer', TRUSEQ_READ1)],
                     to='conditional library strand',
                     pair=('Published Illumina gDNA primer', footprint.name))
    g.annotate(DetailView(
        'identity', 'INFERRED — Illumina gDNA primer at the RNA-derived boundary',
        'The November 2010 protocol names the Illumina gDNA primer. Its entire reference '
        'sequence pairs on the retained conditional library complement, directly beside the '
        'first RNA-derived nucleotide. Occupancy of the native final pool remains open.',
        state=gdna_view.rows()))
    run_source = 'Original GEO GSM612875 and ENA SRX029176, selected run SRR070087'
    instrument = g.input('genome_analyzer_ii', 'Illumina Genome Analyzer II', K.CONDITION,
                         source=run_source)
    sequencing_primer = g.input(
        'gdna_sequencing_primer', GDNA_PRIMER.name, K.OLIGO,
        state=Construct([Segment(GDNA_PRIMER.name, GDNA_PRIMER.seq)]),
        source=GDNA_PRIMER.source)
    submitted = g.product('submitted_library', 'Selected L2 wild-type 3P-seq library at acquisition',
                          K.LIBRARY, state=lib.state)
    g.react('submit_library', 'Submit the selected library for single-read acquisition',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION),
                        (sequencing_primer, R.STRUCTURAL)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), run_source)
    g.declare_reviewed_scope((sequencing_primer.id,), GDNA_PRIMER.source)
    g.sequence(submitted, SequencingPlan(
        library=Construct(lib.state.strands['top'].segs, name='Conditional 3P-seq library'),
        primers=(GDNA_PRIMER,),
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        deposited_reads=(DepositedReadLayout(
            'SRR070087', (('Read 1', 36),), 'https://www.ebi.ac.uk/ena/browser/view/SRR070087',
        ),),
        limitation='Selected original C. elegans L2 wild-type run SRR070087 '
                   '(GSE24924, SRX029176) used Illumina Genome Analyzer II. '
                   'The gDNA primer lands exactly on this inferred product. The cycle schedule, '
                   'native occupancy and applicability to other runs remain open.',
    ))
    g.declare_reviewed_scope((
        'total_rna', 'poly_a', 'oligo_dt_beads', 'capture_adapter', 'splint', 'rnl2',
        'splint_ligate', 'ligation_phenol_extract',
        'ligation_phenol_extract_condition', 'ligation_workup', 'ligation_workup_condition',
        't1', 't1_reagent', 'capture', 'capture_beads', 'b_buffer', 'w_buffer',
        'wash_bound_b', 'wash_bound_w_first', 'wash_bound_w',
        'equilibrate_beads', 'tail_rt_buffer', 'tail_anneal', 'tail_rt_primer',
        'tail_rt', 'dttp', 'ssiii', 'rnase_h', 'rnase_h_reagent',
        'collect_release', 'rna_precip', 'rna_precip_condition',
        'second_ligation', 't4rnl1', 'rna_gel', 'rna_gel_condition',
    ), primary_methods)
    g.declare_reviewed_scope((
        'finishing_phosphate', 'finishing_phosphate_reagent', 'finishing_five_prime',
        'finishing_five_prime_adapter', 'finishing_five_prime_reagent',
        'finishing_rna_gel', 'finishing_rna_gel_condition',
    ), 'Bartel Lab November 2010 3P-Seq protocol, reagent list and steps 5b–5c, PDF p. 7.')
    g.declare_reviewed_scope((
        'finishing_rt_allocate', 'finishing_rt', 'finishing_rt_buffer', 'finishing_rt_dntps',
        'finishing_rt_enzyme', 'finishing_rt_primer', 'finishing_hydrolysis',
        'finishing_hydrolysis_reagent', 'finishing_neutralize', 'finishing_neutralize_reagent',
        'finishing_desalt_allocate', 'finishing_workup', 'finishing_workup_condition',
        'finishing_pcr_allocate', 'pcr_buffer', 'pcr_dntps', 'pcr_primer_f', 'pcr_primer_r',
        'pcr_reagent', 'finishing_pcr_precipitation', 'finishing_pcr_precipitation_condition',
        'finishing_pcr_gel', 'select_finishing_pcr_band', 'finishing_gel',
        'finishing_gel_condition', 'identity',
    ), 'Bartel Lab November 2010 3P-Seq protocol, oligonucleotide orders and step 5d, PDF p. 8.')
    return g


PAGE_FILE = '3p-seq.html'


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations, sequencing_limitation
    from seqprimers import diagram, read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing['submitted_library']
    first_base = locate(plan.library, GDNA_PRIMER).reads[0]
    workflow = Workflow(MolecularState('Recovered polyadenylated RNA',
                                       tuple(graph.materials['poly_a_precipitate_kept'].state.rows())),
                        track_graph=False)
    for material, title, note in (
        ('ligated', 'Mark the original poly(A) RNA end',
         'The splint aligns the biotinylated adapter with the poly(A) tail for ligation.'),
        ('released', 'Recover a selected RNA 3′ end from the captured tail',
         'After tag selection and tail copying, RNase H releases the selected RNA class with a terminal A.'),
        ('second_ligated', 'Add the 3′ DNA adapter',
         'The selected released RNA receives the separately prepared, preadenylated adapter.'),
        ('finishing_five_prime_product', 'Add the opposite RNA adapter',
         'The 5′ adapter and the previous 3′ adapter delimit the template copied into the library.'),
        ('finishing_hydrolysis_product', 'Copy the adapted RNA and recover cDNA',
         'After reverse transcription, the original RNA is hydrolyzed and the cDNA is retained.'),
        ('submitted_library', 'Amplify and size-select the inferred library',
         'The modeled sequencing primer points from the copied RNA 3′ end into the transcript.'),
    ):
        workflow.react(title, graph.materials[material].state.rows(), note=note)
    return '\n'.join((
        head('3P-seq'), '<main class="wrap" data-protocol-complete="true"><h1>3P-seq</h1>',
        '<p>Map native <i>C. elegans</i> RNA cleavage and polyadenylation sites. '
        '<a href="https://doi.org/10.1038/nature09616">Jan et al. (2011)</a>.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', None, 'Antisense sequence starting '
                                   'at the RNA 3′ end and proceeding into the transcript',
                                   'include'),), 'Selected Genome Analyzer II run.'),
        diagram(plan.library, plan.primers, caption='INFERRED — final library and Read 1 direction'),
        info(f'The inferred read starts with <code>{first_base}</code>, the complement of the '
             'terminal RNA adenylate. In a bounded check of deposit SRR070087, T was the most '
             'frequent first base.'),
        info(READ_PROCESSING),
        sequencing_limitation(plan),
        '<details><summary>Stored read length for the selected run</summary>',
        deposited_read_layouts(plan),
        '</details>',
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow),
        '<p>The Bartel Lab protocol gives two different 10× nucleotide-stock volumes '
        'for the finishing RT. The retained route uses the reported stock with its volume open.</p>',
        '<details><summary>Full capture, release and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')),
        '</details>',
        '<details><summary>Independent preparation of the preadenylated adapter</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'second_adapter'), reference=True),
        '</details>',
        '<details><summary>Conditional adapter, PCR and sequencing contacts</summary>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '</main>',
    ))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=MixedAdapter();c('SourcechimeraactuallycontainsRNAandDNA',(a.rna[-1],a.dna),('U','GCACATAC'))
    try:a.flatten_dna();bad=False
    except ValueError:bad=True
    c('CannoteraseRNAarmtoordinaryDNA',bad,True)
    c('Tail-onlycopyretainssourceprimerandlimiteddTTPextension',a.selected_rt_extension(4),RT_PRIMER+'TTTT')
    r=SelectedRNaseHRelease('ACGU',12,2);c('Selectedreleaseconservestailresidueinventory',(r.released_rna+r.tail_residues),'ACGU'+'A'*12)
    g=protocol_graph();c('RNaseHmixtureretaineduntilphysicalcollection',g.steps['collect_release'].inputs[0].material,'rnase_h_product')
    c('Unassignedbeadresidueunresolved',g.terminals['bead_residue'].disposition,Disposition.UNRESOLVED)
    c('Cited library PCR consumes the selected desalted aliquot', g.steps['pcr'].inputs[0].material, 'finishing_pcr_aliquot')
    rt_state = g.materials['finishing_rt_product'].state
    c('Complete RT class persists into the selected desalted material',
      Construct(rt_state.strands['cDNA'].segs).top(),
      Construct(g.materials['finishing_pcr_aliquot'].state.strands['adapter-complete first strand'].segs).top())
    c('RNA 3′ ligation consumes the separately purified App adapter',
      g.steps['second_ligation'].inputs[1].material, 'second_adapter')
    c('First read base complements the selected terminal adenylate',
      locate(g.sequencing['submitted_library'].library, GDNA_PRIMER).reads[0], 'T')
    c('Inferred selected route satisfies graph publication checks', g.publication_problems(), [])
    src=Source(sources_root()/'3p-seq__10.1038+nature09616'/'nature09616_PMC3057491.xml.txt','get_sources --slugs3p-seq__10.1038+nature09616')
    if have(c,src,label='associatedAMMethods'):
        t=src.path.read_text();c('Actualmixedoligowrittenwithsugarcase','p-agcguguagggcaccauGCACATAC-Biotin' in t and SPLINT in t and RT_PRIMER in t,True)
    c.report()
if __name__=='__main__':selftest()
