"""Source-owned iMARGI linker, strand transfer and circle relinearization."""
from chemdraw import Construct,Scene,Segment,MolecularState,feature,revcomp,complement_segments,circle_rows
from protocol_model import role
from protocol_graph import InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp
import illumina as il
TITLE="iMARGI — in situ RNA–genome interaction mapping"
NOTES="01_imargi.html"
SOURCE='<a href="https://doi.org/10.1073/pnas.1819788116">Yan et al.,PNAS2019</a>; directly linked <a href="https://doi.org/10.1038/s41596-019-0229-4">Wu et al.,NatProtocols2019</a>.'
SUMMARY="In situ RNA–linker–DNA ligation, on-bead copying and strand release yield a single-stranded contact chimera. Circularization and BamHI relinearization reverse the readable RNA/DNA end order before PCR."
TOP='NNAGATCGGAAGAGCGTCGTGTAGGGAGGATCCGTTCAGACGTGTGCTCTTCCGATCT'
BOTTOM='GATCGGAAGAGCACACGTCTGAACGGATCCTCCCTACACGACGCTCT'
CUT='TCGTGTAGGGAGGATCCGTTCAGACGTGTGCTCT'
UNIVERSAL='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
INDEX_PREFIX='CAAGCAGAAGACGGCATACGAGAT'
INDEX_SUFFIX='GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'
SAMPLE=feature('imargi.sample','sample_index','unknown',note='Wu et al. print the index primer as a six-base [barcode] slot in the NEBNext E7335 family; neither paper reports which member each library used or the index-read cycles')
NOT_REPORTED = 'Neither Yan et al. nor Wu et al. report which NEBNext E7335 six-base index each library used'
SEQ_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "R2", "I1"))
RELINEARIZED_ELUATE_UL = 25
PILOT_ALIQUOT_UL = 5
PRODUCTION_ALIQUOT_UL = 5
READ_LENGTHS = {"Read 1": 100, "Read 2": 100}
READ_USES = dict.fromkeys(READ_LENGTHS, "include")
READ_CONTENT = {
    "Read 1": "RNA-derived end with two leading random linker bases, removed before alignment",
    "Read 2": "Genomic DNA end; the expected CT is checked before alignment",
}
def primer(name,seq):
 sc=Scene();sc.strand(name,[Segment(name,seq[:-1]),Segment('terminalT',seq[-1])],label='sourcePCR DNA oligo');sc.junction(name,name,'terminalT',text='source terminalC–T phosphorothioate bond');return sc

def top_oligo(activated=False):
 sc=Scene();sc.strand('TOP',[Segment('TOPthroughPS_C',TOP[:-5]),Segment('GAafterPS','GA'),Segment('physicalinternalbiotinT','T'),Segment('TOPterminalCT','CT')],mod5='App' if activated else 'p',label='sourceTOP internalbiotin attached to physicalT')
 sc.junction('TOP','TOPthroughPS_C','GAafterPS',text='source C–G phosphorothioate bond');return sc

def bottom_oligo():
 sc=Scene();sc.strand('BOTTOM',[Segment('sourceBOTTOM',BOTTOM)],mod5='p',label='source5′PBOTTOM; no assignedPS');return sc

def cut_binding():
 start=BOTTOM.index(revcomp(CUT))
 sc=Scene();sc.strand('circlelocalBOTTOM',[Segment('BOTTOMprefix',BOTTOM[:start]),Segment('cutbinding',BOTTOM[start:start+len(CUT)]),Segment('BOTTOMsuffix',BOTTOM[start+len(CUT):])],label='localpiece of samecircle; full fold not asserted')
 sc.anneal('blockedCut',[Segment('sourceCUT',CUT),Segment('additionalinvertedT','T')],to='circlelocalBOTTOM',pair=('sourceCUT','cutbinding'),unpaired=('additionalinvertedT',),label='sourceadditional3′InvdT; nonextendable')
 return sc

def index_primer():
    sc = Scene()
    sc.strand('index primer', (
        Segment('P7', INDEX_PREFIX, 'p7'),
        Segment('Six-base sample index', 'N' * 6, 'cbc', placeholder=True, feature=SAMPLE),
        Segment('Read 2 arm', INDEX_SUFFIX[:-1], 'r2'),
        Segment('terminal dT', INDEX_SUFFIX[-1], 'r2'),
    ), label='Source Index primer family')
    sc.junction('index primer', 'Read 2 arm', 'terminal dT',
                text='Source terminal C–T phosphorothioate bond')
    return sc


def cut_primer():
 sc=Scene();sc.strand('Cut_oligo',[Segment('sourcecutoligo',CUT),Segment('additional physical inverted terminaldT','T')],label='3′inverted dT blocks extension; not copied');return sc

def linker_scene(*, linked_to_rna=False):
 sc = Scene()
 rna = role('linked RNA 3′ end')
 bias = Segment('ligationbiasNN', 'NN')
 parts = [bias, Segment('unpairedRNA-side tail', TOP[2:10]),
          Segment('pairedcore', TOP[10:-1]), Segment('3primeT', 'T')]
 sc.strand('top', [rna, *parts] if linked_to_rna else parts,
           mod5='' if linked_to_rna else 'App',
           label=('RNA-linked top strand' if linked_to_rna else 'Activated linker top strand')
           + '; original phosphorothioate and internal biotin retained')
 sc.anneal('bottom', [Segment('pairedBOTTOM', BOTTOM)], to='top',
           pair=('pairedBOTTOM', 'pairedcore'), mod5='p', label='Source 5′ P bottom strand')
 sc.ligation_end('top', '3primeT', kind='cohesive', polarity='3-prime',
                 owner='adapter', text='Source 3′ T DNA-ligation end')
 if linked_to_rna:
  sc.junction('top', rna.name, bias.name, 'Sealed RNA–linker junction')
 else:
  sc.ligation_end('top', bias.name, kind='single-strand', polarity='5-prime',
                  owner='adapter', text='Source activated 5′ App RNA-ligation end')
 return sc

def alui_end():
    return Segment('AluI-side genomic AG', 'AG', inferred=True)


def released_parts():
    return [
        role('original genomic DNA'), alui_end(),
        Segment('original genomic 3′ dA tail', 'A'), Segment('BOTTOM', BOTTOM),
        Segment('copied RNA-side linker tail', revcomp(TOP[2:10])),
        Segment('Two random linker bases', 'NN', placeholder=True),
        role('RNA-derived cDNA'),
    ]


def native_state(stage):
 if stage in ('released','linear','circle','annealed'):
  parts=released_parts()
  if stage=='linear':
   cut=BOTTOM.index('GGATCC')+1
   parts=[Segment('BamHIright halfBOTTOM',BOTTOM[cut:]),*parts[4:],*parts[:3],Segment('BamHIleft halfBOTTOM',BOTTOM[:cut])]
  if stage in ('circle','annealed'):
   rows=list(circle_rows(Construct(parts,name='source5′P single strand circle'),closure_label='ssDNA covalent closure; sourceCircLigase'))
   if stage=='annealed':rows.extend(cut_binding().rows())
   residual=Scene();residual.strand('residuals',[role('unreactedlinearSS, possibleRNAhydrolysates/oligofragments; no physicalseparation atcircleclosure')],label='independent residualpopulations');rows.extend(residual.rows())
   return MolecularState('single-strand contact circle'+(' plus localCutoligo; BamHIsite paired, globalfoldunassigned' if stage=='annealed' else ''),tuple(rows))
  sc=Scene();sc.strand('SS contact',parts,mod5='p',label='actual single-strand '+stage+' precursor');residues='possible originalRNA/oligo fragments; hydrolysis/recovery bounded by physical purification' if stage=='released' else 'possible uncircularizedSS, residualcircle/Cutfragments, RNA/oligofragments; physicalrecovery unassigned';sc.strand('possible residues',[role(residues)],label='independent residualclass');return sc
 sc = linker_scene(linked_to_rna=True) if stage == 'rna_joined' else Scene()
 if stage in ('tailed', 'rna_joined'):
  genomic_end = [role('genomic DNA'), alui_end()]
  sc.strand('DNA', [*genomic_end, Segment('3primeA','A')], label='AluI-cut genomic DNA with 3′ dA')
  opposite = complement_segments(genomic_end)
  sc.anneal('DNAopposite', opposite, to='DNA', pair=(opposite[0].name, genomic_end[-1].name),
            unpaired=(opposite[-1].name,))
  sc.overhang('DNA', '3primeA', polarity='3-prime', owner='substrate', text='Source 3′ dA')
 elif stage in ('cut', 'fragmented', 'rna_oh'):
  genomic_end = [role('genomic DNA'), alui_end()]
  sc.strand('DNA', genomic_end, label='Representative AluI-cut genomic DNA')
  opposite = complement_segments(genomic_end)
  sc.anneal('DNAopposite', opposite, to='DNA', pair=(opposite[0].name, genomic_end[-1].name),
            unpaired=(opposite[-1].name,))
 elif stage == 'raw':
  sc.strand('DNA', [role('native genomic DNA')], label='Independent genomic DNA')
 if stage in ('joined','rt','phosphorylated'):
  sc.strand('RNA-top',[role('originalfragmentedRNA; physicalU'),Segment('TOPoriginal PS/internalbiotin retained',TOP),*([role('originalgenomicDNA joined throughdA/Tend')] if stage in ('joined','rt','phosphorylated') else [])],label='original RNA–linker'+('–DNA' if stage in ('joined','rt','phosphorylated') else ''))
  if stage in ('rt','phosphorylated'):sc.strand('copiedstrand',released_parts(),mod5='p' if stage=='phosphorylated' else '',label='oppositeoriginalgenomicDNA–BOTTOM–copiedtail–cDNA; '+('source5′P installed' if stage=='phosphorylated' else '5′P installed later'))
  else:sc.strand('BOTTOM',[Segment('BOTTOM',BOTTOM)],mod5='p',label='independent annealedbottomstrand; global extentunassigned')
 elif stage != 'rna_joined':sc.strand('RNA',[role('nativeRNA withphysicalU; '+('3′OH' if stage in ('rna_oh','tailed') else 'sourcefragmentendunassigned'))],label='independentRNA')
 sc.strand('otherclasses',[role('incompleteRNA-linkers/freeDNA/RNA/oligos; sourcewash-specific recovery unresolved')],label='independent offproducts, not automatically discarded');return sc

def primer_copy(template, primer, statement):
    """Use only the longest source-explicit suffix on the physical strand."""
    sequence = primer.top()
    for count in range(len(sequence), 0, -1):
        suffix = sequence[-count:]
        if set(suffix) <= set("ACGT") and revcomp(suffix) in template.top().upper():
            return PrimerExtension(template, primer, count, statement=statement)
    raise ValueError(f"{primer.name} has no annealing site on {template.name}")


def staged_amplification(graph, key, template, universal, index, polymerase):
    """Lay out founding synthesis in the PCR tube before exponential amplification."""
    first = primer_copy(template.chemical_state, index.chemical_state,
                        "The Index primer copies the first strand from the native BamHI half-linker.")
    first_copy = first.product("first Index-primed copy")
    second = primer_copy(first_copy, universal.chemical_state,
                         "The Universal primer can now land on the newly copied opposite linker.")
    mature_top = second.product("Universal-primed strand with both primer regions")
    third = PrimerExtension(mature_top, index.chemical_state, len(INDEX_SUFFIX),
                            statement="The retained Index primer arm supports synthesis of the complete opposite strand.")
    mature_bottom = third.product("completed opposite strand")
    if not PrimerExtension.matches_reference(
            mature_bottom, Construct(complement_segments(mature_top.segments))):
        raise ValueError("the completed Index copy does not match the Universal strand")
    library = Construct((
        Segment('P5 extension', UNIVERSAL[:-len(il.TRUSEQ_READ1)], 'p5', inferred=True),
        Segment('Read 1 arm', il.TRUSEQ_READ1, 'r1', inferred=True),
        Segment('Two random linker bases', 'NN', placeholder=True),
        role('RNA-derived cDNA'),
        role('original genomic DNA'),
        alui_end(),
        Segment('Read 2 arm', revcomp(INDEX_SUFFIX), 'r2', inferred=True),
        Segment('Six-base sample index', 'N' * 6, 'cbc', placeholder=True, feature=SAMPLE),
        Segment('P7', revcomp(INDEX_PREFIX), 'p7', inferred=True),
    ), name='Inferred iMARGI PCR duplex')
    if not PrimerExtension.matches_reference(mature_top, library):
        raise ValueError("the mature iMARGI duplex must come from the retained PCR copying path")
    duplex = Scene.duplex(list(library), label=library.name,
                          unpaired=tuple(part.name + "'" for part in library if part.is_role_token()))
    steps = (
        ("index_first", first, index, first_copy, copying_state(first_copy),
         "Index primer copies the BamHI-relinearized strand"),
        ("universal_copy", second, universal, mature_top, copying_state(mature_top),
         "Universal primer copies the new Index-primed strand"),
        ("index_complete", third, index, mature_bottom, duplex,
         "Index primer completes the representative duplex"),
    )
    for stage, geometry, primer, product, state, label in steps:
        output = graph.product(f"{key}_{stage}_product", product.name, MaterialKind.MOLECULAR,
                               chemical_state=product, state=state, inferred=True)
        graph.react(f"{key}_{stage}", "INFERRED within PCR — " + label, StepKind.EXTENSION,
                    ((template, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL),
                     (polymerase, InputRole.CATALYST)), (output,), geometry=geometry)
        template = output
    paired = graph.product(f"{key}_paired_template", library.name, MaterialKind.MOLECULAR,
                           state=duplex, chemical_state=library, inferred=True)
    view = f"{key}_identify_paired_template"
    graph.react(view, "Track the paired template after the completed Index copy",
                StepKind.GENERIC, ((template, InputRole.TEMPLATE),), (paired,),
                changes_molecule=False)
    geometry = PCRGeometry.exact(
        paired.chemical_state,
        PCRPrimer(universal.chemical_state.name, universal.chemical_state.top(),
                  anneal_nt=len(UNIVERSAL)),
        PCRPrimer(index.chemical_state.name, index.chemical_state.top(),
                  anneal_nt=len(INDEX_SUFFIX)),
        statement="Subsequent amplification of a representative completed duplex. "
                  f"{NOT_REPORTED}. Off-target species are not modelled.")
    return paired, geometry


def copying_state(product):
    sc = Scene()
    sc.strand("tracked copy", list(product), label=product.name)
    return sc


def rna_ligation_geometry():return AdapterLigationGeometry.known('single-strand',linker_scene(),statement='Source activated5′App linker joins RNA3′OH viaRnl2trKQ; original linker3′T remains available.')
def dna_ligation_geometry(substrate, linker):
 recipient, = (end for end in substrate.overhangs if end.owner == "substrate")
 donor, = linker.overhangs
 return AdapterLigationGeometry.known(
     "cohesive", substrate, linker, contact_pairs=((donor, recipient),),
     statement="The RNA-linked bridge’s disclosed 3′ dT pairs with the retained "
               "genomic 3′ dA class. The RNA-side attachment and complete sealed strand "
               "are outside the local cohesive check.")
FINAL_CAPTION = (
    "Inferred iMARGI duplex for the endogenous HEK/HFF method. The paired read contacts "
    "follow the printed PCR arms. " + NOT_REPORTED + "."
)

CAVEAT = 'The author protocol prints the modified bivalent linker, cut oligo and PCR primers. The workflow follows Yan et al. 2019 Methods and the Wu et al. 2019 Procedure (Steps 73–114): exonuclease biotin removal, streptavidin capture, on-bead RT, 5′ phosphorylation, NaOH release, CircLigase circularization, Cut_oligo/BamHI relinearization, PCR and gel size selection. Native copied-linker tail and BamHI strand order are derived from source oligos. The staged PCR view derives the first productive Index and Universal primer footprints from the physical strands. The staged panels trace the productive lineage within each PCR tube. Residual and off-target species can remain. Global fold, selected index member and full acquisition remain bounded; original PS/biotin and blocked Cut_oligo are not silently copied. Published citation discrepancy: Yan et al. 2019 reference 10 cites <a href="https://doi.org/10.1016/j.cub.2017.01.068">DOI 10.1016/j.cub.2017.01.068</a> for Sridhar et al. MARGI, but that DOI is the erratum; the <a href="https://doi.org/10.1016/j.cub.2017.01.011">original article</a> has DOI 10.1016/j.cub.2017.01.011. The model uses the iMARGI detailed-protocol oligos. Original Sridhar 2017 MARGI Document S1 (Supplemental Experimental Procedures, lines 204–215) prints a top linker ending ...TCCGA/BiodT/CT without a C* mark; later Wu 2019 iMARGI Nature Protocols (JATS lines 275–285) prints ...TCC*GA/iBiodT/CT and defines C* as phosphorothioated C. The bases agree, but the printed modifications differ. This model uses the later iMARGI-specific C* oligo; the 2019 PNAS paper\'s statement that it reused the MARGI linker sequence does not establish which modification was in its experimental oligo. Apparent reagent typo in Wu et al. 2019 detailed protocol: stock-preparation text (extracted JATS lines 395–397) says ATP for a reagent labeled 10 mM dATP, while its dA-tailing reaction table (lines 673–685) and Yan et al. 2019 Methods (line 203) specify dATP. This model uses a 3′-dA tail from the reaction descriptions; the reagent actually used in the experiment remains unverified. Wu et al. 2019 also names the PCR master mix inconsistently: Step 104 (pilot PCR, JATS line 1159) says “2× NEBNext HC PCR Master Mix”, whereas Step 106 (line 1173 table) and the reagent list (line 259) give NEBNext High-Fidelity 2× PCR Master Mix (M0541). The model uses the High-Fidelity mix; “HC” appears to be a typo.'
def oligos():
    return ['<b>bivalent linker top</b> — 5′-/Phos/NNAGATCGGAAGAGCGTCGTGTAGGGAGGATCCGTTCAGACGTGTGCTCTTCC*GA/iBiodT/CT-3′ (C* is phosphorothioated)', '<b>bivalent linker bottom</b> — 5′-/Phos/GATCGGAAGAGCACACGTCTGAACGGATCCTCCCTACACGACGCTCT-3′', '<b>BamHI cut oligo</b> — 5′-TCGTGTAGGGAGGATCCGTTCAGACGTGTGCTCT/3InvdT/-3′', '<b>NEBNext universal PCR</b> — 5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T-3′', '<b>NEBNext index PCR</b> — 5′-CAAGCAGAAGACGGCATACGAGAT[6 bp barcode]GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC-S-T-3′']
REVIEWED=('chromatin', 'restriction_enzyme', 'alui_cut_chromatin', 'fragmentation', 'rnase_i', 'fragmented_contacts', 'rna_fragmentation', 't4_pnk_phosphatase', 'rna_3oh', 'rna_3_dephosphorylation', 'klenow_exo_minus', 'da_tailed_contacts', 'dna_a_tailing', 'bivalent_linker', 'rna_ligase', 'rna_joined', 'rna_ligation', 'washed_rna_joined', 'free_linker', 'free_linker_wash', 'dna_ligase', 'contact_chimera', 'dna_ligation', 'proteinase_k', 'decrosslinked', 'reverse_crosslinks', 'phenol_chloroform', 'purified_nucleic_acids', 'extract_nucleic_acids', 'exo_i_t4_dna_polymerase', 'biotin_removed', 'remove_unligated_biotin', 'streptavidin_c1', 'captured_chimera', 'unbound_nucleic_acids', 'streptavidin_pulldown', 'reverse_transcriptase', 'cdna_chimera', 'reverse_transcription', 't4_pnk_kinase', 'phosphorylated_cdna', 'phosphorylate_5_ends', 'denaturing_buffer', 'released_ssdna', 'bead_bound_strand', 'release_ssdna', 'purified_ssdna', 'hydrolysed_rna', 'hydrolyse_and_purify', 'circligase', 'circular_ssdna', 'circularize', 'cut_oligo', 'cut_oligo_annealed', 'anneal_cut_oligo', 'bamhi', 'relinearized_ssdna', 'bamhi_relinearize', 'p5_primer', 'p7_primer', 'polymerase', 'pilot_aliquot', 'production_aliquot', 'pilot_split', 'pilot_pcr_product', 'pilot_pcr', 'amplified_library', 'library_pcr', 'library', 'size_rejected', 'size_selection')
REVIEWED += ('recovered_linear','post_bamhi_waste','post_bamhi_silane','linker_5p_top','linker_bottom','adenylation_enzyme','activated_top','activate_top','anneal_linker','washed_rt','rt_wash_waste','rt_washes','washed_phos','phos_binding_buffer','phos_wash_1','phos_wash_2')

def protocol_graph():
    source = 'Defining source: https://doi.org/10.1073/pnas.1819788116; detailed protocol: https://doi.org/10.1038/s41596-019-0229-4'
    graph = ProtocolGraph('iMARGI', authority=source)
    chromatin = graph.input('chromatin', 'formaldehyde-cross-linked, SDS-permeabilized nuclei', MaterialKind.BIOLOGICAL, primary=True, state=native_state('raw'))
    nuclease = graph.input('restriction_enzyme', 'AluI (with RNasinPlus, CutSmart)', MaterialKind.CATALYST)
    cut = graph.product('alui_cut_chromatin', 'AluI-digested chromatin in nuclei', MaterialKind.MOLECULAR, state=native_state('cut'))
    graph.react('fragmentation', 'Digest chromatin with AluI overnight at 37 °C', StepKind.DIGESTION, ((chromatin, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)), (cut,))
    rnase = graph.input('rnase_i', 'RNase I (1:10, 3 min, 37 °C)', MaterialKind.CATALYST)
    fragmented = graph.product('fragmented_contacts', 'fragmented RNA and AluI-cut chromatin', MaterialKind.MOLECULAR, state=native_state('fragmented'))
    graph.react('rna_fragmentation', 'Briefly fragment chromatin-associated RNA with RNase I', StepKind.FRAGMENTATION, ((cut, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)), (fragmented,))
    pnk = graph.input('t4_pnk_phosphatase', 'T4 PNK in pH 6.5 phosphatase buffer', MaterialKind.CATALYST)
    rna_oh = graph.product('rna_3oh', 'RNA fragments with 3′-OH ends', MaterialKind.MOLECULAR, state=native_state('rna_oh'))
    graph.react('rna_3_dephosphorylation', 'Remove RNA 3′ phosphates in situ', StepKind.DEPHOSPHORYLATION, ((fragmented, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (rna_oh,))
    klenow = graph.input('klenow_exo_minus', 'Klenow fragment (3′→5′ exo−) with 0.1 mM dATP', MaterialKind.CATALYST)
    tailed = graph.product('da_tailed_contacts', 'RNA 3′-OH ends and dA-tailed genomic DNA ends', MaterialKind.MOLECULAR, state=native_state('tailed'))
    graph.react('dna_a_tailing', 'Add a 3′-dA tail to AluI-cut genomic DNA in situ', StepKind.TAILING, ((rna_oh, InputRole.TEMPLATE), (klenow, InputRole.CATALYST)), (tailed,))
    raw_top=graph.input('linker_5p_top','printed5′P TOP oligo withoriginalPS/internalbiotin',MaterialKind.OLIGO,state=top_oligo())
    raw_bottom=graph.input('linker_bottom','printed5′P BOTTOM oligo',MaterialKind.OLIGO,state=bottom_oligo())
    linker_source = ("Wu et al., doi:10.1038/s41596-019-0229-4, steps 34–47; "
                     "Sridhar et al., doi:10.1016/j.cub.2017.01.011, Document S1, Linker preparation")
    adenylation = graph.input('adenylation_enzyme', 'Mth RNA ligase', MaterialKind.CATALYST)
    atp = graph.input('adenylation_atp', 'ATP for the linker adenylation reaction', MaterialKind.MOLECULAR)
    activated = graph.product('activated_top', '5′-adenylated top oligo with original PS and biotin',
                              MaterialKind.OLIGO, state=top_oligo(True))
    graph.react('activate_top', 'Adenylate the phosphorylated linker top strand',
                StepKind.CHEMICAL_CONVERSION,
                ((raw_top, InputRole.TEMPLATE), (atp, InputRole.STRUCTURAL),
                 (adenylation, InputRole.CATALYST)), (activated,), source=linker_source)
    heat = graph.input('adenylation_heat', 'Heat inactivation after linker adenylation',
                       MaterialKind.CONDITION)
    prepared = graph.product('heat_treated_top', 'Activated top strand after enzyme inactivation',
                              MaterialKind.OLIGO, state=activated.state)
    graph.react('inactivate_adenylase', 'Heat-inactivate Mth RNA ligase before annealing',
                StepKind.THERMAL_TREATMENT, ((activated, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (prepared,), source=linker_source)
    duplex = graph.product('bivalent_linker', 'Annealed 5′App top and 5′P bottom linker',
                           MaterialKind.ADAPTER, state=linker_scene())
    graph.react('anneal_linker', 'Anneal the activated top and phosphorylated bottom strands',
                StepKind.HYBRIDIZATION, ((prepared, InputRole.TEMPLATE), (raw_bottom, InputRole.STRUCTURAL)),
                (duplex,), source=linker_source)
    beads = graph.input('linker_silane_beads', 'Dynabeads SILANE for the annealed linker',
                        MaterialKind.SELECTION)
    linker = graph.product('purified_bivalent_linker', 'Recovered annealed bivalent linker',
                           MaterialKind.ADAPTER, state=duplex.state)
    linker_waste = graph.product('linker_cleanup_waste', 'Excluded linker cleanup fractions',
                                 MaterialKind.WASTE)
    graph.react('purify_annealed_linker', 'Recover the annealed linker by SILANE cleanup',
                StepKind.CLEANUP, ((duplex, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (linker, linker_waste), source=linker_source)
    graph.discard(linker_waste, 'Removed cleanup fractions; exact recovery remains open.')
    graph.declare_reviewed_scope((
        'adenylation_atp', 'adenylation_heat', 'inactivate_adenylase',
        'linker_silane_beads', 'purify_annealed_linker',
    ), linker_source)
    rna_ligase = graph.input('rna_ligase', 'T4 RNA ligase 2, truncated KQ (20% PEG 8000)', MaterialKind.CATALYST)
    rna_joined = graph.product('rna_joined', 'RNA-end-ligated bivalent linker contacts', MaterialKind.MOLECULAR, state=native_state('rna_joined'))
    graph.react('rna_ligation', 'Ligate the RNA end of the bivalent linker in situ', StepKind.LIGATION, ((tailed, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL), (rna_ligase, InputRole.CATALYST)), (rna_joined,), geometry=AdapterLigationGeometry.known(
        'single-strand', tailed.state, linker.state, statement=rna_ligation_geometry().statement))
    washed = graph.product('washed_rna_joined', 'washed nuclei with RNA-ligated linker', MaterialKind.MOLECULAR, state=rna_joined.state)
    carried_linker = graph.product('carried_rna_linker', 'RNA-linked DNA-ligation end on washed nuclei',
                                   MaterialKind.ADAPTER, state=linker_scene(linked_to_rna=True))
    free_linker = graph.product('free_linker', 'excess unligated linker', MaterialKind.WASTE)
    graph.react('free_linker_wash', 'Wash nuclei five times to remove excess free linker', StepKind.CLEANUP, ((rna_joined, InputRole.TEMPLATE),), (washed, carried_linker, free_linker))
    graph.discard(free_linker, 'removed in PNK-buffer washes of intact nuclei')
    dna_ligase = graph.input('dna_ligase', 'T4 DNA ligase (2 mL proximity-ligation volume)', MaterialKind.CATALYST)
    chimera = graph.product('contact_chimera', 'RNA–linker–DNA chimeras plus incomplete RNA–linker products', MaterialKind.MOLECULAR, state=native_state('joined'))
    graph.react('dna_ligation', 'Ligate the bridge DNA end to nearby genomic DNA', StepKind.LIGATION, ((washed, InputRole.TEMPLATE), (carried_linker, InputRole.STRUCTURAL), (dna_ligase, InputRole.CATALYST)), (chimera,), geometry=dna_ligation_geometry(washed.state, carried_linker.state))
    protease = graph.input('proteinase_k', 'Proteinase K extraction buffer (1% SDS, 65 °C, 3 h)', MaterialKind.CATALYST)
    reversed_ = graph.product('decrosslinked', 'cross-link-reversed nucleic acids', MaterialKind.MOLECULAR, state=chimera.state)
    graph.react('reverse_crosslinks', 'Lyse nuclei and reverse cross-links', StepKind.DEPROTEINIZATION, ((chimera, InputRole.TEMPLATE), (protease, InputRole.CATALYST)), (reversed_,))
    phenol = graph.input('phenol_chloroform', 'phenol:chloroform:isoamyl alcohol, ethanol precipitation', MaterialKind.CONDITION)
    nucleic = graph.product('purified_nucleic_acids', 'purified DNA and RNA', MaterialKind.MOLECULAR, state=reversed_.state)
    graph.react('extract_nucleic_acids', 'Extract and precipitate DNA and RNA', StepKind.EXTRACTION, ((reversed_, InputRole.TEMPLATE), (phenol, InputRole.CONDITION)), (nucleic,))
    exo = graph.input('exo_i_t4_dna_polymerase', 'Exonuclease I, then T4 DNA polymerase with dATP/dGTP at 12 °C', MaterialKind.CATALYST)
    debiotinylated = graph.product('biotin_removed', 'chimeras keep biotin; biotin cleaved from linkers not ligated to DNA', MaterialKind.MOLECULAR, state=native_state('joined'))
    graph.react('remove_unligated_biotin', 'Remove biotin from linkers not ligated to DNA', StepKind.DIGESTION, ((nucleic, InputRole.TEMPLATE), (exo, InputRole.CATALYST)), (debiotinylated,))
    streptavidin = graph.input('streptavidin_c1', 'Dynabeads MyOne Streptavidin C1, high-salt biotin washes', MaterialKind.SELECTION)
    captured = graph.product('captured_chimera', 'bead-bound biotinylated RNA–linker–DNA chimeras', MaterialKind.MOLECULAR, state=native_state('joined'))
    unbound = graph.product('unbound_nucleic_acids', 'de-biotinylated RNA–linker, unligated RNA/DNA and washed-off nucleic acids', MaterialKind.WASTE)
    graph.react('streptavidin_pulldown', 'Pull down biotinylated chimeras', StepKind.AFFINITY_CAPTURE, ((debiotinylated, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)), (captured, unbound))
    graph.discard(unbound, 'supernatant and high-salt washes of the streptavidin capture')
    rt = graph.input('reverse_transcriptase', 'SuperScript III, 50 °C, on beads', MaterialKind.CATALYST)
    cdna = graph.product('cdna_chimera', 'bead-bound duplex with cDNA extended from the linker bottom strand', MaterialKind.MOLECULAR, state=native_state('rt'))
    graph.react('reverse_transcription', 'Reverse-transcribe the RNA from the linker bottom strand', StepKind.REVERSE_TRANSCRIPTION, ((captured, InputRole.TEMPLATE), (captured, InputRole.SELF_PRIMER), (rt, InputRole.CATALYST)),
                (cdna,), source='Wu et al., detailed iMARGI protocol, on-bead RT from the linker bottom strand')
    rt_wash=graph.product('washed_rt','magnetically recoveredonbead RTproducts;2BW+PNKwash',MaterialKind.MOLECULAR,state=cdna.state)
    rt_waste=graph.product('rt_wash_waste','RTsupernatant andwash fractions',MaterialKind.WASTE)
    graph.react('rt_washes','Magnetically recoverbeads; removeRTsupernatant;2BW+PNKwash',StepKind.CLEANUP,((cdna,InputRole.TEMPLATE),),(rt_wash,rt_waste));graph.discard(rt_waste,'Physicalsupernatant/washes; molecularclasspurity not presumed.')
    kinase = graph.input('t4_pnk_kinase', 'T4 PNK with 1 mM ATP (pH 7.6)', MaterialKind.CATALYST)
    phos = graph.product('phosphorylated_cdna', 'bead-bound duplex with 5′-phosphorylated DNA ends', MaterialKind.MOLECULAR, state=native_state('phosphorylated'))
    graph.react('phosphorylate_5_ends', 'Phosphorylate DNA 5′ ends on beads', StepKind.PHOSPHORYLATION, ((rt_wash, InputRole.TEMPLATE), (kinase, InputRole.CATALYST)), (phos,))
    binding_buffer = graph.input('phos_binding_buffer', '1× binding and wash buffer',
                                 MaterialKind.SELECTION)
    phos_wash = phos
    for repeat, retained_id in ((1, 'once_washed_phos'), (2, 'washed_phos')):
        retained = graph.product(retained_id, f'Phosphorylated bead-associated products after wash {repeat}',
                                 MaterialKind.MOLECULAR, state=phos.state)
        phos_waste = graph.product(f'phos_wash_waste_{repeat}', f'Excluded binding-buffer wash {repeat}',
                                   MaterialKind.WASTE)
        graph.react(f'phos_wash_{repeat}', f'Wash the phosphorylated beads (pass {repeat})',
                    StepKind.CLEANUP,
                    ((phos_wash, InputRole.TEMPLATE),(binding_buffer, InputRole.SELECTION)),
                    (retained,phos_waste),changes_molecule=False)
        graph.discard(phos_waste,'Physical binding-buffer wash fraction.')
        phos_wash = retained
    naoh = graph.input('denaturing_buffer', '0.1 M NaOH, 0.1 mM EDTA', MaterialKind.CONDITION)
    released = graph.product('released_ssdna', 'released ssDNA: genomic DNA–linker bottom strand–cDNA', MaterialKind.MOLECULAR, state=native_state('released'))
    bead_strand = graph.product('bead_bound_strand', 'biotinylated top-strand/RNA side retained on beads', MaterialKind.WASTE)
    graph.react('release_ssdna', 'Release the cDNA-containing strand with NaOH', StepKind.STRAND_SEPARATION, ((phos_wash, InputRole.TEMPLATE), (naoh, InputRole.CONDITION)), (released, bead_strand))
    graph.discard(bead_strand, 'beads magnetically removed; supernatant kept')
    ssdna = graph.product('purified_ssdna', 'purified single-stranded chimera DNA', MaterialKind.MOLECULAR, state=native_state('released'))
    hydrolysate = graph.product('hydrolysed_rna', 'alkali-hydrolysed RNA and SILANE flow-through', MaterialKind.WASTE)
    graph.react('hydrolyse_and_purify', 'Hydrolyse residual RNA at 98 °C, neutralize and purify on SILANE beads', StepKind.CLEANUP, ((released, InputRole.TEMPLATE),), (ssdna, hydrolysate))
    graph.discard(hydrolysate, 'not retained by SILANE bead purification')
    circligase = graph.input('circligase', 'CircLigase ssDNA ligase, 60 °C 4 h', MaterialKind.CATALYST)
    circle = graph.product('circular_ssdna', 'circularized single-stranded chimera', MaterialKind.MOLECULAR, state=native_state('circle'))
    graph.react('circularize', 'Circularize the released ssDNA', StepKind.CIRCULARIZATION, ((ssdna, InputRole.TEMPLATE), (circligase, InputRole.CATALYST)), (circle,), geometry=CircularizationGeometry.known('single-strand intramolecular ligation', statement='Wu et al. 2019 Steps 89–98: the released ssDNA is 5′-phosphorylated on beads and circularized with CircLigase ssDNA ligase.'))
    cut_oligo = graph.input('cut_oligo', 'BamHI Cut_oligo with 3′ inverted dT', MaterialKind.OLIGO, state=cut_primer())
    annealed = graph.product('cut_oligo_annealed', 'circle with a local Cut_oligo duplex over the linker BamHI site', MaterialKind.MOLECULAR, state=native_state('annealed'))
    graph.react('anneal_cut_oligo', 'Anneal the Cut_oligo across the linker BamHI site', StepKind.HYBRIDIZATION, ((circle, InputRole.TEMPLATE), (cut_oligo, InputRole.STRUCTURAL)), (annealed,))
    bamhi = graph.input('bamhi', 'BamHI, 37 °C 1 h; SILANE bead purification', MaterialKind.CATALYST)
    linear_state = native_state('linear')
    linear_reference = Construct(linear_state.strands['SS contact'].segs,
                                 name='BamHI-relinearized contact strand')
    linear = graph.product('relinearized_ssdna', 'BamHI-relinearized ssDNA: half bottom linker–copied linker tail–cDNA–genomicDNA–other half', MaterialKind.MOLECULAR, state=linear_state, chemical_state=linear_reference)
    graph.react('bamhi_relinearize', 'Relinearize the circle with BamHI, splitting the linker', StepKind.DIGESTION, ((annealed, InputRole.TEMPLATE), (bamhi, InputRole.CATALYST)), (linear,))
    recovered_linear=graph.product('recovered_linear','SILANE-recovered relinearized ssDNA and possible co-recovered material',MaterialKind.MOLECULAR,state=linear.state, chemical_state=linear.chemical_state)
    digest_waste=graph.product('post_bamhi_waste','SILANEflowthrough/washfractions',MaterialKind.WASTE)
    graph.react('post_bamhi_silane', 'The relinearized contact strand is recovered for PCR',
                StepKind.CLEANUP, ((linear, InputRole.TEMPLATE),), (recovered_linear, digest_waste))
    graph.discard(digest_waste, 'Nonretained fractions with unassigned composition.')
    p5 = graph.input('p5_primer', 'NEBNext Universal PCR primer', MaterialKind.OLIGO, state=primer('universal', UNIVERSAL),
                     chemical_state=Construct([Segment('universal', UNIVERSAL)],
                                              name='NEBNext Universal PCR primer'))
    index_scene = index_primer()
    p7 = graph.input('p7_primer', 'NEBNext Index PCR primer (E7335 family; per-library 6-nt index not reported by Yan et al. or Wu et al.)', MaterialKind.OLIGO, state=index_scene, chemical_state=Construct((
                     Segment('P7', INDEX_PREFIX, 'p7'),
                     Segment('Six-base sample index', 'N' * 6, 'cbc', placeholder=True, feature=SAMPLE),
                     Segment('Read 2 arm', INDEX_SUFFIX, 'r2'),
                 ), name='NEBNext Index PCR primer'))
    polymerase = graph.input('polymerase', 'NEBNext High-Fidelity 2× PCR Master Mix',
                             MaterialKind.CATALYST)
    aliquot_view = tuple(linear.state.rows())
    pilot = graph.product('pilot_aliquot', f'{PILOT_ALIQUOT_UL} µL for pilot PCR',
                          MaterialKind.MOLECULAR, state=aliquot_view, chemical_state=linear_reference)
    production = graph.product('production_aliquot', f'{PRODUCTION_ALIQUOT_UL} µL for production PCR',
                               MaterialKind.MOLECULAR, state=aliquot_view, chemical_state=linear_reference)
    remainder_ul = RELINEARIZED_ELUATE_UL - PILOT_ALIQUOT_UL - PRODUCTION_ALIQUOT_UL
    remainder = graph.product('relinearized_remainder', f'{remainder_ul} µL residual eluate',
                              MaterialKind.MOLECULAR, state=aliquot_view, chemical_state=linear_reference)
    graph.react('pilot_split', f'Allocate two separate PCR aliquots of the {RELINEARIZED_ELUATE_UL} µL eluate',
                StepKind.PARTITION, ((recovered_linear, InputRole.TEMPLATE),),
                (pilot, production, remainder), changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'The detailed protocol assigns the two aliquots and leaves the residual eluate fate open.'))
    pilot_duplex, pilot_geometry = staged_amplification(graph, "pilot", pilot, p5, p7, polymerase)
    pilot_product = graph.product('pilot_pcr_product', 'pilot amplified DNA for cycle titration', MaterialKind.QC, state=pilot_duplex.state, chemical_state=pilot_duplex.chemical_state, inferred=True)
    graph.react('pilot_pcr', 'Pilot amplification: sample at 10/13/15/18/22 cycles',
                StepKind.PCR, ((pilot_duplex, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                               (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (pilot_product,), geometry=pilot_geometry)
    pilot_source = "Wu et al. 2019, iMARGI procedure steps 104–107"
    pilot_gel = graph.input('pilot_gel','Reference 1% precast agarose E-gel',MaterialKind.CONDITION,
                            source=pilot_source)
    pilot_results = graph.product('pilot_gel_result','Pilot size distributions used to select cycle count',
                                  MaterialKind.QC)
    graph.react('assess_pilot_pcr','Compare the pilot PCR products by agarose sizing',StepKind.GENERIC,
                ((pilot_product,InputRole.TEMPLATE),(pilot_gel,InputRole.CONDITION)),(pilot_results,),
                changes_molecule=False,source=pilot_source,
                reason='The model represents the independently cycled products as a comparison set. '
                       'The guide also permits Bioanalyzer sizing.')
    graph.mark_terminal(Terminal(pilot_results.id,Disposition.QC,
                                'The recommended production programme uses one fewer cycle than the pilot optimum.'))
    graph.declare_reviewed_scope((pilot_gel.id,'assess_pilot_pcr'),pilot_source)
    production_duplex, production_geometry = staged_amplification(
        graph, "production", production, p5, p7, polymerase)
    mature_library = production_duplex.chemical_state
    amplified = graph.product('amplified_library', 'Amplified contact duplex before size selection',
                              MaterialKind.LIBRARY, state=production_duplex.state,
                              chemical_state=mature_library, inferred=True)
    graph.react('library_pcr', 'Amplify the completed contact duplex in the production PCR',
                StepKind.PCR, ((production_duplex, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                               (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=production_geometry)
    # Wu et al. Steps 108–111 describe the iMARGI-specific workup.
    purified_pcr = graph.product('purified_pcr', 'MinElute-purified PCR product',
                                 MaterialKind.MOLECULAR, state=amplified.state, chemical_state=mature_library, inferred=True)
    pcr_waste = graph.product('pcr_wash', 'PCR purification flow-through and washes', MaterialKind.WASTE)
    graph.react('minelute_pcr', 'Purify PCR product on MinElute before gel selection',
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),), (purified_pcr, pcr_waste))
    graph.discard(pcr_waste, 'Nonretained PCR purification fractions.')
    gel_slice = graph.product('gel_slice', 'Library in the excised 250–1000 bp gel slice',
                              MaterialKind.MOLECULAR, state=amplified.state, chemical_state=mature_library, inferred=True)
    out_of_range = graph.product('size_rejected', 'gel outside the 250–1000 bp interval', MaterialKind.WASTE)
    gel = graph.input('egel', 'Precast 2% agarose E-gel', MaterialKind.SELECTION)
    graph.react('size_selection', 'Excise 250–1000 bp from the 2% agarose E-gel',
                StepKind.SELECTION, ((purified_pcr, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (gel_slice, out_of_range))
    graph.discard(out_of_range, 'Gel outside the excised interval.')
    library = graph.product('library', mature_library.name, MaterialKind.LIBRARY, state=amplified.state, chemical_state=mature_library, inferred=True)
    gel_waste = graph.product('gel_extraction_waste', 'Gel extraction residues and wash fractions',
                              MaterialKind.WASTE)
    graph.react('minelute_gel', 'Recover size-selected DNA with MinElute Gel Extraction',
                StepKind.CLEANUP, ((gel_slice, InputRole.TEMPLATE),), (library, gel_waste))
    graph.discard(gel_waste, 'Nonretained gel extraction fractions.')
    graph.sequence(library, SequencingPlan(
        library=library.chemical_state, primers=SEQ_PRIMERS, read_lengths=READ_LENGTHS,
        acquired_roles=tuple(READ_LENGTHS), read_uses=READ_USES,
        unassigned_roles=("Index 1 (i7)",),
        limitation=("The compatible sequencer contacts are inferred from the source PCR arms. " +
                    NOT_REPORTED + ", or the index-read cycles."),
    ))
    synthesis = tuple(f"{branch}_{stage}{suffix}"
                      for branch in ("pilot", "production")
                      for stage in ("index_first", "universal_copy", "index_complete")
                      for suffix in ("", "_product"))
    founder_views = tuple(f"{branch}_identify_paired_template" for branch in ("pilot", "production"))
    graph.declare_reviewed_scope((*REVIEWED, *synthesis, *founder_views, 'purified_pcr', 'pcr_wash', 'minelute_pcr',
                                  'egel', 'gel_slice', 'gel_extraction_waste', 'minelute_gel', 'relinearized_remainder'), source)
    return graph.require_publishable()
