"""Yu2012 TAB-seq: source-owned protection/oxidation and native WGBS boundary."""
from dataclasses import replace
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
from endprep import ligation_product_scene
from protocol_model import role
from base_conversion import BasePath
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import DepositedReadLayout, DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind
import seqprimers as sp

def tab_path(base):
 paths={'5hmC':('5hmC','5gmC','5gmC','5gmC','C'),
        '5mC':('5mC','5mC','5caC','U','T'),
        'C':('C','C','C','U','T')}
 if base not in paths:raise ValueError('TAB-seq input must be C,5mC or5hmC')
 return BasePath(paths[base])
GLUCOSYLATION_MIN=60
OXIDATION_2012_MIN=90
H1_DEPOSIT = 'GSE36173 GSM882246, H1 human ES cells (paired-end), Extraction protocol'
H1_LIBRARY_SOURCE = 'Yu et al., Cell 2012 Extended Experimental Procedures, Library Generation, p. S3'
H1_CPG_WINDOW = 'AAGCGAT'
H1_REFERENCE_SOURCE = 'UCSC hg18 chr6:31,244,091–31,244,097 within the published H1 Fig. 2A region'

# INFERRED standard vendor chemistry (user rule 2026-12-20). The published Extended
# Experimental Procedures (Library Generation, p. S3) ligate methylated (5mC)
# "Illumina TruSeq Genomic DNA adapters" by standard Illumina protocols and amplify
# with PfuTurbo Cx. Illumina Adapter Sequences #1000000002694 prints the TruSeq
# universal adapter and single-index adapter body; the H1 index member is not
# reported, so its six-base window stays a whitelist feature. Every adapter C is
# 5mC in the methylated adapters, so adapter cytosines survive bisulfite unchanged.
TRUSEQ_OLIGOS = ('Illumina Adapter Sequences #1000000002694, TruSeq Single Indexes: '
                 'TruSeq Universal Adapter and TruSeq Adapter, Index 1–12')
P5_ARM = Segment('P5 extension', il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], 'p5', inferred=True)
R1_ARM = Segment('TruSeq Read 1 arm', il.TRUSEQ_READ1[:-1], 'r1', inferred=True,
                 note='Methylated adapter: each C is 5mC and is retained through bisulfite.')
ADAPTER_DT = Segment('Adapter terminal dT', 'T', inferred=True)
INSERT_DA = Segment('Insert terminal dA', 'A', inferred=True)
R2_ARM = Segment('TruSeq Read 2 arm', revcomp(il.TRUSEQ_READ2)[1:], 'r2', inferred=True,
                 note='Methylated adapter: each C is 5mC and is retained through bisulfite.')
I7 = Segment('i7 sample index', 'N' * 6, 'cbc', inferred=True, feature=feature(
    'tab_seq.truseq.i7', 'sample_index', 'whitelist', whitelist=TRUSEQ_OLIGOS))
P7_ARM = Segment('P7 complement', revcomp(il.P7), 'p7', inferred=True)
# Illumina does not print the TruSeq PCR Primer Cocktail orders. Full-length
# products need the outer P5 and P7 ends; the drawn primers use the P5/P7 windows
# of the printed KAPA library-quantification primers named by the study.
PPC_P5 = PCRPrimer('Inferred P5-end library primer', il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[0], inferred=True)
PPC_P7 = PCRPrimer('Inferred P7-end library primer', il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[1], inferred=True)
LEFT_ADAPTER = (P5_ARM, R1_ARM, ADAPTER_DT)
RIGHT_ADAPTER = (INSERT_DA, R2_ARM, I7, P7_ARM)
TITLE='TAB-seq — TET-assisted bisulfite sequencing'
NOTES='01_tab_seq.html'
SOURCE=('<a href="https://doi.org/10.1016/j.cell.2012.04.027">Yu et al., Cell 2012</a>, Experimental '
        'Procedures and published Extended Experimental Procedures; the authors\' 2012 Nature Protocols '
        'method (PMC3641661) is a separately scoped companion reference.')
SUMMARY='βGT protects5hmC as5gmC; mTet1 oxidizes5mC to5caC. After bisulfite conversion and DNA copying, original5hmC positions preferentially reportC while C/5mC positions reportT.'
CAVEAT=('Physical 5gmC-bearing originals are distinct from the ordinary C copied into daughter DNA. '
        'Conversion is not assumed complete. INFERRED TruSeq arms: the published Extended '
        'Experimental Procedures name methylated Illumina TruSeq Genomic DNA adapters ligated by '
        'standard Illumina protocols; the drawn universal and single-index adapter strands are the '
        'vendor-printed TruSeq sequences (Illumina Adapter Sequences #1000000002694). The H1 index '
        'member is not reported. Illumina does not print the PCR Primer Cocktail orders, so the '
        'drawn outer primers cover the P5 and P7 ends that full-length products require. '
        'The authors’ later whole-genome protocol cites Illumina guide 15021861 Rev A; the '
        'standard methylated TruSeq geometry is drawn from Rev B under the standard-vendor rule.')
FINAL_LIBRARY=Construct([*LEFT_ADAPTER,role('daughter DNA: original 5hmC reads C; original C and 5mC read T'),*RIGHT_ADAPTER],name='INFERRED — TruSeq single-index TAB-seq library')
FINAL_CAPTION='INFERRED TruSeq arms — the glucose group is not copied onto daughter DNA.'
SEQ_PRIMERS=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2'])
SEQUENCING_INTRO='The study deposit GSM882246 identifies its H1 sample as paired-end on HiSeq 2000.'
ENA_RUNS = ('SRR449066', 'SRR449067')
ENA_RUN_XML = 'https://www.ebi.ac.uk/ena/browser/api/xml/'
H1_SRA_XML = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
              '?db=sra&id=SRX131673&rettype=full&retmode=xml')
SEQUENCING_UNAVAILABLE=(
 'The two HiSeq 2000 runs in SRX131673 each deposit fixed 50-base forward and reverse reads. '
 'ENA places the application read starts at bases 1 and 51. NCBI SRA independently reports '
 '50 bases for both reads with zero length standard deviation. The published Extended '
 'Experimental Procedures describe 2 × 101 sequencing for the study. The stored H1 reads '
 'may be trimmed; the index acquisition for the H1 lanes is not reported.'
)
SEQUENCING_ENDING=SEQUENCING_UNAVAILABLE
SHOW_READ_CONTENT=False
READ_SPECS = (
    sp.read_spec('Read 1', '50 deposited', 'Genomic bisulfite sequence for cytosine calls', 'include'),
    sp.read_spec('Read 2', '50 deposited', 'Bisulfite sequence from the opposite end of the paired library fragment', 'include'),
)


def sites(stage, context=False, include_controls=True, *, ends=None):
    """Draw conditional physical CpG states on an H1 reference window."""
    reaction = ("initial", "protected", "oxidized", "converted", "copied").index(stage)
    scene = Scene()
    populations = ["genomic DNA"]
    if include_controls:
        populations.append("independent spike-in control DNA")
    for population in populations:
        for origin in ("C", "5mC", "5hmC"):
            state = tab_path(origin).after(reaction)
            symbol = state if state in ("C", "U", "T") else "C"
            genomic = population == 'genomic DNA'
            context_seq = (H1_CPG_WINDOW[:3] + symbol + H1_CPG_WINDOW[4:]
                           if genomic else symbol + "G")
            base = Segment(f"CpG site originally {origin}", context_seq, inferred=genomic,
                           note=f"Selected CpG base state: {state}")
            paired = stage in ("initial", "protected", "oxidized", "copied")
            if paired:
                parts = [Segment("upstream flank", "X" * 8, placeholder=True),
                         base, Segment("downstream flank", "X" * 8, placeholder=True)]
            else:
                parts = [role("upstream flank"), base, role("downstream flank")]
            paired_insert = parts
            if context:
                parts = [role("unassigned WGBS end A"), *parts, role("unassigned WGBS end B")]
            name = f"{population}, original {origin}"
            end_class = {"blunt": "; blunt reference", "tailed": "; 3′ dA-tailed reference"}.get(ends, "")
            tail = [Segment("3′ dA", "A", inferred=True)] if ends == "tailed" else []
            scene.strand(name, [*parts, *tail], label=f"{name} → {state}{end_class}")
            if paired:
                opposite = complement_segments(paired_insert)
                opposite_base = opposite[1]
                partner = name + ", opposite strand"
                scene.anneal(partner, [*opposite, *tail], to=name,
                             pair=(opposite_base.name, base.name),
                             label="Representative paired PCR daughter window" if stage == "copied"
                             else "Representative paired genomic window")
                if context:
                    scene.note(name, "The genomic core remains paired after adapter ligation. "
                               "The outer adapter junctions and opposite arms remain unassigned.")
                if tail:
                    for strand in (name, partner):
                        scene.overhang(strand, "3′ dA", polarity="3-prime", owner="substrate")
    return scene

def truseq_methylated_adapter():
    """INFERRED TruSeq Y adapter: universal and indexed strands paired over 12 bases."""
    core_bases = il.TRUSEQ_READ1[-13:-1]
    core = Segment('Paired adapter core', core_bases, inferred=True)
    universal = Segment('Universal fork arm', il.TRUSEQ_P5_FULL[:-13], 'r1', inferred=True)
    indexed_core = Segment('Indexed paired core', R2_ARM.top[:len(core_bases)], inferred=True)
    indexed_fork = Segment('Indexed fork arm', R2_ARM.top[len(core_bases):], 'r2', inferred=True)
    scene = Scene()
    scene.strand('universal', [universal, core, ADAPTER_DT],
                 label='INFERRED — methylated TruSeq universal adapter strand')
    scene.anneal('indexed', [indexed_core, indexed_fork, I7, P7_ARM], to='universal',
                 pair=(indexed_core.name, core.name), mod5='P',
                 label='INFERRED — methylated TruSeq indexed adapter strand',
                 unpaired=(indexed_fork.name, I7.name, P7_ARM.name))
    scene.ligation_end('universal', ADAPTER_DT.name, kind='cohesive',
                       polarity='3-prime', owner='adapter')
    scene.note('universal', 'Every adapter C is 5mC, so the adapter sequence survives bisulfite.')
    return scene


def _opposite_adapted(insert_parts):
    """Opposite strand of a forked-adapter product, written 5′ to 3′."""
    k = 12
    rename = lambda seg, name, top=None: replace(seg, name=name, top=seg.top if top is None else top)
    return [rename(P5_ARM, 'P5 extension, opposite strand'),
            rename(R1_ARM, 'Read 1 fork, opposite strand', R1_ARM.top[:-k]),
            rename(R1_ARM, 'Read 1 paired core, opposite strand', R1_ARM.top[-k:]),
            rename(ADAPTER_DT, 'Adapter terminal dT, opposite strand'),
            *complement_segments(insert_parts),
            rename(INSERT_DA, 'Insert terminal dA, opposite strand'),
            rename(R2_ARM, 'Read 2 paired core, opposite strand', R2_ARM.top[:k]),
            rename(R2_ARM, 'Read 2 fork, opposite strand', R2_ARM.top[k:]),
            Segment('i7 sample index, opposite strand', I7.top, 'cbc', inferred=True,
                    feature=feature('tab_seq.truseq.i7', 'sample_index', 'whitelist',
                                    whitelist=TRUSEQ_OLIGOS)),
            rename(P7_ARM, 'P7 complement, opposite strand')]


FORKS = ('P5 extension, opposite strand', 'Read 1 fork, opposite strand',
         'Read 2 fork, opposite strand', 'i7 sample index, opposite strand',
         'P7 complement, opposite strand')


def adapted(stage, *, duplex=False):
    """Adapter-bearing H1 strands carrying each conditional CpG state."""
    reaction = ("initial", "protected", "oxidized", "converted", "copied").index(stage)
    scene = Scene()
    for origin in ("C", "5mC", "5hmC"):
        state = tab_path(origin).after(reaction)
        symbol = state if state in ("C", "U", "T") else "C"
        window = Segment(f"CpG site originally {origin}", H1_CPG_WINDOW[:3] + symbol + H1_CPG_WINDOW[4:],
                         inferred=True, note=f"Selected CpG base state: {state}")
        insert = [Segment("upstream flank", "X" * 8, placeholder=True), window,
                  Segment("downstream flank", "X" * 8, placeholder=True)]
        name = f"original {origin}"
        scene.strand(name, [*LEFT_ADAPTER, *insert, *RIGHT_ADAPTER],
                     label=f"H1 strand, original {origin} → {state}")
        if duplex and stage == "copied":
            opposite = complement_segments([*LEFT_ADAPTER, *insert, *RIGHT_ADAPTER])
            partner = next(seg for seg in opposite if seg.name == window.name + "'")
            scene.anneal(name + ", copied strand", opposite, to=name,
                         pair=(partner.name, window.name), label="Fully copied complementary strand")
        elif duplex:
            opposite = _opposite_adapted(insert)
            scene.anneal(name + ", opposite strand", opposite, to=name,
                         pair=(opposite[5].name, window.name), unpaired=FORKS,
                         label="Opposite strand with its own forked adapter ends")
    if not duplex and stage == "converted":
        scene.strand('opposite', [role('converted opposite strands, separate single-stranded molecules')],
                     label='Opposite strands after denaturation')
    if stage != "copied":
        scene.strand('controls', [role('independent spike-in control DNA with the same adapters')],
                     label='Spike-in controls (separate molecules)')
    return scene


def clean(g,key,template,label):
 reagent=g.input(key+'_reagent',label,MaterialKind.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,MaterialKind.MOLECULAR,state=template.state)
 waste=g.product(key+'_waste','source physical removed fraction; composition unassigned',MaterialKind.WASTE)
 g.react(key,label,StepKind.CLEANUP,((template,InputRole.TEMPLATE),(reagent,InputRole.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Source physical column/wash fractions; modification-specific recovery not assumed complete.')
 return kept

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('dna','Human H1 genomic DNA',MaterialKind.BIOLOGICAL,state=sites('initial',include_controls=False),primary=True)
 shear=g.input('shear','Source sonication; native fragment-size distribution unassigned',MaterialKind.CONDITION)
 fragmented=g.product('fragmented','Sonicated genomic DNA and calibration material',MaterialKind.MOLECULAR,state=sites('initial'))
 controls=g.input('controls','Source C/5mC/5hmC calibration DNA',MaterialKind.MOLECULAR)
 combined=g.product('genomic_and_controls','H1 genomic DNA with the documented control contribution',
                    MaterialKind.MOLECULAR,state=sites('initial'),source=H1_LIBRARY_SOURCE)
 g.react('add_control','Add the calibration material before fragmenting the H1 sample',StepKind.POOL,
         ((dna,InputRole.TEMPLATE),(controls,InputRole.TEMPLATE)),(combined,),changes_molecule=False,
         source=H1_LIBRARY_SOURCE)
 g.react('sonicate','Sonicate genomic DNA before treatment',StepKind.FRAGMENTATION,
         ((combined,InputRole.TEMPLATE),(shear,InputRole.CONDITION)),(fragmented,))
 g.declare_reviewed_scope(('add_control',), 'Yu et al., Extended Experimental Procedures, H1 controls, p. S2')
 g.declare_reviewed_scope(('dna', 'shear', 'sonicate'),
                         'Yu et al. (2012), Results, Generation of Base-Resolution Maps of 5hmC in Embryonic Stem Cells, and '
                         'Experimental Procedures, Glucosylation and Oxidation of Genomic DNA. '
                         'Selected human H1 genomic DNA is sonicated before the modification reactions.')
 bgt=g.input('beta_gt','Wild-type βGT',MaterialKind.CATALYST)
 glucosylation_time=g.input('glucosylation_conditions',f'1 µM βGT at 37 °C for {GLUCOSYLATION_MIN} min',MaterialKind.CONDITION)
 udp=g.input('udp_glucose','UDP-glucose, source glucose donor',MaterialKind.MOLECULAR)
 glucosylation_buffer=g.input('glucosylation_buffer','Source HEPES/MgCl2 reaction buffer',MaterialKind.CONDITION)
 protected=g.product('protected','glucosylated genomic/control DNA',MaterialKind.MOLECULAR,state=sites('protected'))
 g.react('glucosylate','Protect original 5hmC as 5gmC',StepKind.CHEMICAL_CONVERSION,
         ((fragmented,InputRole.TEMPLATE),(bgt,InputRole.CATALYST),
          (udp,InputRole.STRUCTURAL),(glucosylation_buffer,InputRole.CONDITION),
          (glucosylation_time,InputRole.CONDITION)),(protected,))
 protected=clean(g,'glucose_cleanup',protected,'Remove nucleotides with the QIAquick Nucleotide Removal Kit')
 tet=g.input('mtet1','Recombinant mTet1',MaterialKind.CATALYST)
 oxidation_time=g.input('oxidation_conditions',f'3 µM mTet1 at 37 °C for {OXIDATION_2012_MIN} min',MaterialKind.CONDITION)
 oxidation_source = "Yu et al. (2012), Experimental Procedures, Glucosylation and Oxidation of Genomic DNA"
 iron = g.input('tet_iron', 'Ammonium iron(II) sulfate, Fe(II) cofactor', MaterialKind.MOLECULAR,
                source=oxidation_source)
 ketoglutarate = g.input('tet_ketoglutarate', 'α-Ketoglutarate co-substrate',
                         MaterialKind.MOLECULAR, source=oxidation_source)
 cofactors = g.input('tet_cofactors', 'HEPES, ascorbate, DTT, NaCl and ATP',
                     MaterialKind.CONDITION, source=oxidation_source)
 oxidized=g.product('oxidized','protected DNA after5mC oxidation to5caC',MaterialKind.MOLECULAR,state=sites('oxidized'))
 g.react('oxidize','Oxidize 5mC while protected 5gmC remains',StepKind.CHEMICAL_CONVERSION,
         ((protected,InputRole.TEMPLATE),(tet,InputRole.CATALYST),
          (iron,InputRole.STRUCTURAL),(ketoglutarate,InputRole.STRUCTURAL),
          (cofactors,InputRole.CONDITION),(oxidation_time,InputRole.CONDITION)),(oxidized,),source=oxidation_source)
 g.declare_reviewed_scope(('tet_iron', 'tet_ketoglutarate'), oxidation_source)
 protease=g.input('proteinase','source proteinaseK treatment; exact2012 conditions unassigned',MaterialKind.CATALYST)
 deprot=g.product('deproteinized','deproteinized oxidized DNA',MaterialKind.MOLECULAR,state=oxidized.state)
 g.react('proteolyse','Digest mTet1 with proteinase K after oxidation',StepKind.DEPROTEINIZATION,((oxidized,InputRole.TEMPLATE),(protease,InputRole.CATALYST)),(deprot,))
 purified=clean(g,'biospin',deprot,'Desalt the DNA through Micro Bio-Spin 30 columns')
 purified=clean(g,'qiagen',purified,'Purify the DNA with the QIAquick PCR Purification Kit')
 repair=g.input('wgbs_repair_mix','End repair supply for the H1 library reference',MaterialKind.CATALYST,
                inferred=True,source=H1_LIBRARY_SOURCE)
 repaired=g.product('wgbs_repaired','End-repaired genomic and spike-in DNA',
                    MaterialKind.MOLECULAR,state=sites("oxidized", ends="blunt"),
                    inferred=True,source=H1_LIBRARY_SOURCE)
 g.react('wgbs_repair','INFERRED — end-repair treated human DNA before bisulfite',
         StepKind.END_REPAIR,((purified,InputRole.TEMPLATE),(repair,InputRole.CATALYST)),
         (repaired,),source=H1_LIBRARY_SOURCE)
 tail=g.input('wgbs_tail_mix','Adenylation supply for the H1 library reference',MaterialKind.CATALYST,
              inferred=True,source=H1_LIBRARY_SOURCE)
 tailed=g.product('wgbs_tailed','Adenylated pre-conversion fragments',
                  MaterialKind.MOLECULAR,state=sites("oxidized", ends="tailed"),
                  inferred=True,source=H1_LIBRARY_SOURCE)
 g.react('wgbs_tail','INFERRED — adenylate the ends of the repaired DNA',
         StepKind.TAILING,((repaired,InputRole.TEMPLATE),(tail,InputRole.CATALYST)),
         (tailed,),source=H1_LIBRARY_SOURCE)
 adapter=g.input('wgbs_adapter','Methylated TruSeq adapter; H1 index member unassigned',
                 MaterialKind.ADAPTER,state=truseq_methylated_adapter(),inferred=True,
                 source=H1_LIBRARY_SOURCE+'; '+TRUSEQ_OLIGOS)
 ligase=g.input('wgbs_ligase','Ligation supply for the H1 library reference',
                MaterialKind.CATALYST,inferred=True,source=H1_LIBRARY_SOURCE)
 ligated=g.product('wgbs_ligated','Adapter-bearing pre-conversion fragments',
                   MaterialKind.MOLECULAR,state=adapted('oxidized',duplex=True),inferred=True)
 g.react('wgbs_ligate','INFERRED — attach methylated sequencing adapters',
         StepKind.LIGATION,((tailed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),
                            (ligase,InputRole.CATALYST)),(ligated,),
         geometry=AdapterLigationGeometry.known(
             'cohesive', tailed.state, adapter.state,
             statement='Standard Illumina genomic library construction pairs the adapter 3′ dT '
                       'with each fragment 3′ dA. The adapter strands are the vendor-printed '
                       'TruSeq universal and indexed strands, synthesized with 5mC.'),
         source=H1_LIBRARY_SOURCE)
 prepared=clean(g,'wgbs_gel',ligated,
                'Gel-select ligated fragments with 200–600 bp inserts before bisulfite')
 g.declare_reviewed_scope(('wgbs_repair_mix','wgbs_repair','wgbs_tail_mix','wgbs_tail',
                           'wgbs_adapter','wgbs_ligase','wgbs_ligate','wgbs_gel_reagent','wgbs_gel'),
                          H1_LIBRARY_SOURCE)
 bisulfite=g.input('bisulfite','Invitrogen MethylCode kit in the H1 library reference',
                   MaterialKind.CONDITION,inferred=True,source=H1_LIBRARY_SOURCE)
 converted=g.product('converted','Converted single-stranded library strands: U/U/5gmC at the CpG site',MaterialKind.MOLECULAR,state=adapted('converted'))
 g.react('bisulfite_convert','INFERRED — Bisulfite-convert treated DNA in the H1 reference',
         StepKind.CHEMICAL_CONVERSION,((prepared,InputRole.TEMPLATE),(bisulfite,InputRole.CONDITION)),
         (converted,),source=H1_LIBRARY_SOURCE)
 analytical = g.product('qpcr_aliquot', 'Analytical aliquot for KAPA Illumina library qPCR',
                        MaterialKind.MOLECULAR, state=converted.state, inferred=True)
 retained = g.product('pcr_template', 'Converted adapter-bearing DNA retained for production PCR',
                      MaterialKind.MOLECULAR, state=converted.state, inferred=True)
 g.react('allocate_qpcr', 'INFERRED — Allocate an analytical aliquot to select PCR cycle count',
         StepKind.SPLIT, ((converted, InputRole.TEMPLATE),), (retained, analytical),
         changes_molecule=False, source=H1_LIBRARY_SOURCE)
 qkit = g.input('library_qpcr_stock', 'KAPA Illumina library qPCR kit',
                MaterialKind.CONDITION, inferred=True, source=H1_LIBRARY_SOURCE)
 result = g.product('library_qpcr_result', 'Library qPCR measurement', MaterialKind.QC,
                    inferred=True)
 cycles = g.product('library_cycles', 'Sample-specific cycle count selected by library qPCR',
                    MaterialKind.CONDITION, inferred=True)
 g.react('measure_library_qpcr', 'INFERRED — choose the production cycle count from the library qPCR',
         StepKind.GENERIC, ((analytical, InputRole.ANALYTE), (qkit, InputRole.CONDITION)),
         (result, cycles), changes_molecule=False, source=H1_LIBRARY_SOURCE)
 g.mark_terminal(Terminal(result.id, Disposition.QC,
                         'Separate cycle-selection measurement. The KAPA Illumina family guide '
                         'requires both P5 and P7 contacts. The exact pre-amplification contacts '
                         'on converted H1 DNA and the assigned cycles remain open.'))
 g.declare_reviewed_scope(('allocate_qpcr', 'library_qpcr_stock', 'measure_library_qpcr'),
                          H1_LIBRARY_SOURCE)
 f=g.input('forward','INFERRED P5-end primer of the TruSeq PCR Primer Cocktail',MaterialKind.OLIGO,inferred=True,
           state=Construct([Segment(PPC_P5.name,PPC_P5.sequence,'p5',inferred=True)],name=PPC_P5.name))
 r=g.input('reverse','INFERRED P7-end primer of the TruSeq PCR Primer Cocktail',MaterialKind.OLIGO,inferred=True,
           state=Construct([Segment(PPC_P7.name,PPC_P7.sequence,'p7',inferred=True)],name=PPC_P7.name))
 pol=g.input('polymerase','PfuTurbo Cx Hotstart DNA polymerase in the H1 whole-genome library reference',
             MaterialKind.CATALYST, inferred=True, source=H1_LIBRARY_SOURCE)
 library=g.product('library','Amplified H1 library before gel purification',MaterialKind.LIBRARY,state=adapted('copied',duplex=True),inferred=True)
 originals=g.product('originals','Modified original DNA and spike-in templates from the production aliquot',
                     MaterialKind.MOLECULAR,state=retained.state)
 g.react('library_pcr','INFERRED — Amplify converted adapter-bearing templates in the H1 reference',
         StepKind.PCR,((retained,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
                       (pol,InputRole.CATALYST),(cycles,InputRole.CONDITION)),(library,originals),
         geometry=PCRGeometry.exact(
             Construct([*LEFT_ADAPTER, role('converted insert'), *RIGHT_ADAPTER],
                       name='Converted TruSeq library strand pair'),
             PPC_P5, PPC_P7,
             statement='INFERRED — outer P5/P7 primers on the methylated TruSeq adapter ends. '
                       'Illumina does not print the PCR Primer Cocktail orders.'),
         source=H1_LIBRARY_SOURCE)
 g.mark_terminal(Terminal(originals.id,Disposition.UNRESOLVED,'PCR readout doesnot establish destruction/removal of modified original strands or spike controls.'))
 gel = g.input('post_pcr_gel_stock', '2% agarose gel purification',
                MaterialKind.SELECTION, source=H1_DEPOSIT)
 purified = g.product('purified_library', 'Gel-purified H1 library',
                      MaterialKind.LIBRARY, state=library.state)
 gel_waste = g.product('post_pcr_gel_waste', 'Fractions outside the recovered gel product',
                       MaterialKind.WASTE)
 selected_gel = g.product('selected_pcr_gel_fraction', 'Gel fraction selected for H1 library recovery',
                          MaterialKind.MOLECULAR, state=library.state)
 g.react('select_pcr_gel_fraction', 'Separate amplified DNA on 2% agarose', StepKind.SELECTION,
         ((library, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
         (selected_gel, gel_waste), source=H1_DEPOSIT)
 extraction_waste = g.product('post_pcr_recovery_waste', 'Gel matrix and excluded recovery fractions',
                              MaterialKind.WASTE)
 g.react('purify_pcr_library', 'Recover amplified library from the selected gel fraction', StepKind.CLEANUP,
         ((selected_gel, InputRole.TEMPLATE),), (purified, extraction_waste), source=H1_DEPOSIT)
 g.discard(extraction_waste, 'The recovered library DNA supplies qPCR and the sequencer.')
 g.discard(gel_waste, 'The recovered library proceeds to quantification and sequencing.')
 final_qc = g.product('final_qpcr_aliquot', 'Analytical material for final KAPA library qPCR',
                      MaterialKind.QC, state=purified.state)
 final = g.product('sequencing_library', 'Quantified H1 library retained for paired-end sequencing',
                   MaterialKind.LIBRARY, state=purified.state)
 g.react('allocate_final_qpcr', 'Allocate an aliquot for final library quantification',
         StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (final, final_qc),
         changes_molecule=False, source=H1_DEPOSIT)
 qpcr_kit = g.input('final_qpcr_kit', 'KAPA library quantification assay for the purified H1 library',
                    MaterialKind.CONDITION, source=H1_DEPOSIT)
 assay_result = g.product('final_qpcr_result', 'Analytical library concentration measurement',
                           MaterialKind.QC)
 g.react('measure_final_qpcr', 'Measure the concentration of the analytical library aliquot',
         StepKind.GENERIC, ((final_qc, InputRole.TEMPLATE), (qpcr_kit, InputRole.CONDITION)),
         (assay_result,), changes_molecule=False, source=H1_DEPOSIT)
 g.mark_terminal(Terminal(assay_result.id, Disposition.QC, 'The qPCR assay remains separate from the library.'))
 g.declare_reviewed_scope(('post_pcr_gel_stock', 'select_pcr_gel_fraction', 'purify_pcr_library', 'allocate_final_qpcr',
                           'final_qpcr_kit', 'measure_final_qpcr', 'sequencing_library'), H1_DEPOSIT)
 instrument = g.input('h1_hiseq', 'Illumina HiSeq 2000', MaterialKind.CONDITION,
                      source=H1_DEPOSIT)
 submitted = g.product('h1_submission', 'Paired-end H1 TAB-seq library submitted to HiSeq',
                       MaterialKind.LIBRARY, state=final.state)
 g.react('submit_h1_library', 'Submit the retained H1 library to the HiSeq',
         StepKind.GENERIC, ((final, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
         (submitted,), changes_molecule=False, source=H1_DEPOSIT)
 g.declare_reviewed_scope((instrument.id, 'submit_h1_library', submitted.id), H1_DEPOSIT)
 g.sequence(submitted, SequencingPlan(
     library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=('Read 1', 'Read 2'),
     unassigned_roles=('Index 1 (i7)',),
     read_lengths={'Read 1': 101, 'Read 2': 101},
     read_uses={'Read 1': 'include', 'Read 2': 'include'},
     deposited_reads=tuple(DepositedReadLayout(run, (('Read 1', 50), ('Read 2', 50)), H1_SRA_XML)
                           for run in ENA_RUNS),
     limitation=SEQUENCING_UNAVAILABLE,
 ))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 g.add_source_item(SourceItem(
     'original_supplements_and_wgbs_oligos', 'Original spike-in and WGBS library orders',
     'The published Cell Extended Experimental Procedures (mmc1) establish the H1 library '
     'preparation and control timing. Exact study adapter and primer orders are not printed.'))
 g.cover_source_item(SourceCoverage(
     'original_supplements_and_wgbs_oligos', 'modelled', 'wgbs_ligate',
     'Reviewed 2026-12-21: the published Extended Experimental Procedures (Library Generation) '
     'name methylated Illumina TruSeq Genomic DNA adapters and standard Illumina protocols. '
     'Under the standard-vendor-chemistry rule the vendor-printed TruSeq adapter strands and '
     'outer P5/P7 primer ends are drawn as inferred; the H1 index member stays a whitelist window.'))
 return g

REVIEWED=('controls','beta_gt','glucosylation_conditions','oxidation_conditions','udp_glucose','glucosylation_buffer','glucosylate','glucose_cleanup_reagent','glucose_cleanup','mtet1','tet_cofactors','oxidize','proteinase','proteolyse','biospin_reagent','biospin','qiagen_reagent','qiagen','bisulfite','bisulfite_convert','forward','reverse','polymerase','library_pcr','library')
SPEC=SimpleNamespace(**{k:v for k,v in globals().copy().items() if k.isupper()},protocol_graph=protocol_graph,oligos=lambda:())
