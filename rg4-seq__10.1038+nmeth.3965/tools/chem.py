"""Protocol-owned source-qualified rG4-seq model."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, duplex_rows, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from assembly_geometry import dna_window
from page import head, info
from protocol_model import role
import illumina as il
import seqprimers as sp
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,AnnotationSlot,DetailView,SourceItem, SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_views import render_annotations

def state(label):
    sc=Scene();sc.strand('population',[Segment(label,'['+label+']',placeholder=True)]);return sc

def clean(g,key,current,procedure,*,state=None,kind=K.MOLECULAR,chemical_state=None):
    reagent=g.input(key+'_reagent',procedure,K.SELECTION)
    kept=g.product(key+'_kept','Recovered '+procedure+'; exact molecular recovery/carryover unquantified',kind,state=state,chemical_state=chemical_state)
    waste=g.product(key+'_waste','Physical separation fractions; no complete target specificity assumed',K.WASTE)
    g.react(key,procedure,S.CLEANUP,((current,R.TEMPLATE),(reagent,R.SELECTION)),(kept,waste));g.discard(waste,'Actual source physical separation only.');return kept
def recover_cdna_slice(graph, key, material, interval, *, chemical_state=None):
    gel = graph.input(key + "_reagent", "10% denaturing TBE gel", K.SELECTION)
    selected = graph.product(key + "_slice", f"Excised {interval} cDNA-containing gel slice",
                             K.MOLECULAR, state=material.state)
    rest = graph.product(key + "_outside", "Gel material outside the cut interval", K.WASTE)
    graph.react(key, f"Excise the {interval} cDNA interval", S.SELECTION,
                ((material, R.TEMPLATE), (gel, R.SELECTION)), (selected, rest),
                changes_molecule=False)
    graph.discard(rest, "The material outside the excised interval stays in the gel.")
    extracted = clean(graph, key + "_extract", selected,
                      "Crush gel and extract in 1× TEN 250 at 80 °C for 30 min",
                      state=material.state, chemical_state=chemical_state)
    recovered = clean(graph, key + "_concentrate", extracted,
                      "Purify and concentrate the recovered cDNA with RNA Clean & Concentrator",
                      state=material.state, chemical_state=chemical_state)
    graph.declare_reviewed_scope((key + "_concentrate", key + "_concentrate_reagent"),
                                 "Kwok et al., accepted Online Methods, rG4-seq library preparation, pp. 12–13")
    return recovered

from adapter_ligation import AdapterLigationGeometry
PAGE_FILE = "rg4-seq.html"
TITLE = "rG4-seq — original human RNA library"
MAIN_PDF = "https://www.researchgate.net/publication/307441036_rG4-seq_reveals_widespread_formation_of_G-quadruplex_structures_in_the_human_transcriptome"
DETAILED_PROTOCOL = "https://www.researchsquare.com/article/nprot-5051/latest.pdf"
SOURCE = "Kwok et al. (2016), final Online Methods, cited Protocol Exchange 10.1038/protex.2016.060, and published Supplementary Table 1"
K_REPLICATE_URL = 'https://www.ncbi.nlm.nih.gov/sra/SRX1549460'
K_REPLICATE_RUNS = (
    ('SRR3129247', '69.88', '32.89'),
    ('SRR3129248', '69.53', '32.50'),
    ('SRR3129249', '69.85', '32.81'),
    ('SRR3129250', '69.58', '32.57'),
)

A3='AGATCGGAAGAGCACACGTCTG'
RT='CAGACGTGTGCTCTTCCGATCT'
A5='AGATCGGAAGAGCGTCGTGTAGCTCTTCCGATCT'
@dataclass(frozen=True)
class FoldedRNA:
    sequence:str
    condition:str
    selected_stall:int|None=None
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU') or self.condition not in {'Li+','K+','K++PDS'}:raise ValueError('explicit RNA and source folding condition required')
        if self.selected_stall is not None and (type(self.selected_stall)is not int or not 0<=self.selected_stall<len(self.sequence)):raise ValueError('selected stall must identify a template position; no fold prediction')
    def first_dna(self):
        start=0 if self.selected_stall is None else self.selected_stall+1
        return revcomp(self.sequence[start:].replace('U','T'))

def adapter_scene(which):
    sc=Scene()
    if which=='3':sc.strand('a3',[Segment('source DNA3adapter',A3)],label='DNA3′adapter',mod5='rApp',mod3='C3 spacer')
    elif which=='5':sc.strand('a5',[Segment('source DNA5adapter',A5),Segment('source six random nucleotides','NNNNNN',placeholder=True)],label='DNA5′adapter; random sequence not assigned identifier meaning',mod5='phosphate',mod3='C3 spacer')
    else:raise ValueError('source adapter3 or5 only')
    return sc

PCR_INDEXES = {'I2':'ACATCG','I4':'TGGTCA','I5':'CACTGT','I6':'ATTGGC','I7':'GATCTG','I12':'TACAAG'}

def pcr_primer_scene(which, member=None):
    sc=Scene()
    if which=='forward':
        sc.strand('primer',[Segment('source forward primer',il.NEBNEXT_UNIVERSAL_PRIMER)])
    elif which=='reverse':
        if member is not None and member not in PCR_INDEXES:raise ValueError('actual published Table1 index member required')
        index='N'*6 if member is None else PCR_INDEXES[member]
        sc.strand('primer',[Segment('source P7 prefix',il.P7),Segment('unassigned source sample index' if member is None else 'source '+member+' index',index,placeholder=member is None,feature=feature('rg4.sample_index','sample_index','whitelist',whitelist='Published Table1 I2/I4/I5/I6/I7/I12',note='No index member is assigned to an experimental library.')),Segment('source reverse primer arm',il.TRUSEQ_READ2)])
    else:raise ValueError('forward or reverse primer required')
    return sc

FORWARD = PCRPrimer("Table 1 forward primer", il.NEBNEXT_UNIVERSAL_PRIMER, anneal_nt=22)
REVERSE = PCRPrimer("Table 1 reverse primer I2", il.P7 + PCR_INDEXES["I2"] + il.TRUSEQ_READ2,
                    anneal_nt=len(RT))
RNA_INSERT = role("variable RNA fragment")
CDNA_INSERT = role("variable cDNA copied up to actual RT endpoint")
A3_PART = Segment("DNA3′ adapter", A3)
A5_PART = Segment("DNA5′ adapter", A5)
RT_PART = Segment("RT-primer sequence", RT)


def ligation_ready(which):
    adapter = adapter_scene(which)
    fragment = Scene()
    if which == "3":
        fragment.strand("substrate", (RNA_INSERT,), label="Dephosphorylated RNA", mod3="OH")
        adapter_strand, adapter_region, fragment_region = "a3", "source DNA3adapter", RNA_INSERT.name
    else:
        fragment.strand("substrate", (RT_PART, CDNA_INSERT), label="Gel-cleaned first strand", mod3="OH")
        adapter_strand, adapter_region, fragment_region = "a5", "source DNA5adapter", CDNA_INSERT.name
    adapter.ligation_end(adapter_strand, adapter_region, kind="single-strand", polarity="5-prime")
    fragment.ligation_end("substrate", fragment_region, kind="single-strand", polarity="3-prime",
                          owner="substrate")
    return AdapterLigationGeometry.known(
        "single-strand", fragment, adapter,
        statement="Source ligation joins the substrate 3′ hydroxyl to the adapter 5′ end. "
                  "Exact transient annealing geometry is unassigned.")


def linked_strand(name, parts, boundary, *, mod3=""):
    scene = Scene()
    scene.strand("strand", parts, label=name, mod3=mod3)
    scene.junction("strand", *boundary, text="sealed ligation junction")
    return scene


def pcr_duplex():
    """PCR reference restricted to the region between the two primer sites."""
    f_site = FORWARD.sequence[-FORWARD.anneal_nt:]
    if not A5.startswith(revcomp(f_site)) or not REVERSE.sequence.endswith(RT):
        raise ValueError("the Table 1 PCR primers do not land on the modelled cDNA ends")
    return Construct((Segment("forward primer site", f_site),
                      Segment("RNA-sense insert copy", "X" * 24, placeholder=True),
                      Segment("reverse primer site", revcomp(RT))),
                     name="Duplex after the first extension from source ssDNA")


def first_copy_scene(copied):
    """Show the selected first copy alongside the original blocked strand."""
    primer_tail, footprint, _, rt_copy = copied.segments
    insert = Segment(CDNA_INSERT.name, "XXX...XXX", placeholder=True)
    insert_copy = Segment("RNA-sense insert copy", insert.top, placeholder=True)
    target = Segment("DNA5′ adapter contact", A5[:len(footprint.top)])
    distal = Segment("remaining DNA5′ adapter", A5[len(footprint.top):])
    scene = Scene()
    scene.strand("ligated cDNA", (
        RT_PART, insert, target, distal,
        Segment("source six random nucleotides", "NNNNNN", placeholder=True),
    ), mod3="C3 spacer")
    scene.junction("ligated cDNA", CDNA_INSERT.name, target.name, text="sealed ligation junction")
    scene.anneal("first copy", (primer_tail, footprint, insert_copy, rt_copy), to="ligated cDNA",
                 pair=(footprint.name, target.name), unpaired=(primer_tail.name,))
    return scene


def final_library():
    return Construct((Segment("forward PCR primer", FORWARD.sequence),
                      *pcr_duplex().segments[1:],
                      Segment("copied reverse primer arm", revcomp(il.TRUSEQ_READ2[:-len(RT)])),
                      Segment("I2 library-index example", revcomp(PCR_INDEXES["I2"]), "idx",
                              feature=feature("rg4.sample_index","sample_index","whitelist",
                                              whitelist="Published Table 1 primer members")),
                      Segment("P7 complement", il.P7_RC)),
                     name="Derived rG4-seq library, I2 example")


def graph_for_condition(condition='K+'):
    if condition not in {'Li+','K+','K++PDS'}:
        raise ValueError('source conditions kept separate')
    g=ProtocolGraph(TITLE + " · " + condition, authority=SOURCE, representation='published_instance')
    cells=g.input("cells", "Authenticated HeLa cells", K.BIOLOGICAL, primary=True)
    total=clean(g, "extract", cells, "Extract total RNA using RNeasy Plus Mini and gDNA elimination")
    mrna=clean(g, "enrich", total, "Enrich polyadenylated RNA in two Poly(A)Purist rounds")
    salt=g.input("fragmentation_buffer", "Tris pH 8.2, LiCl and MgCl₂", K.CONDITION)
    fragments=g.product("fragments", "Fragmented RNA", K.MOLECULAR, state=state("variable RNA fragments"))
    g.react("fragment","Fragment RNA at 95 °C for 90 s",S.CHEMICAL_CONVERSION,
            ((mrna,R.TEMPLATE),(salt,R.CONDITION)),(fragments,))
    fragments=clean(g,"fragment_cleanup",fragments,"Clean and concentrate fragmented RNA",state=fragments.state)
    pnk=g.input("pnk","T4 PNK in buffer without added ATP",K.CATALYST)
    end_ready=g.product("end_ready","RNA with ligation-compatible 3′ OH",K.MOLECULAR,
                        state=state("RNA fragments with eligible 3′ hydroxyl termini"))
    g.react("dephosphorylate","Remove RNA 3′ phosphates",S.DEPHOSPHORYLATION,
            ((fragments,R.TEMPLATE),(pnk,R.CATALYST)),(end_ready,))
    a3=g.input("adapter3","5′ rApp, 3′ C3-blocked DNA3′ adapter",K.ADAPTER,state=adapter_scene("3"))
    lig=g.input("ligase3","T4 RNA ligase 2 K227Q",K.CATALYST)
    ligation_buffer = g.input("ligate3_buffer", "T4 RNA ligase buffer", K.CONDITION, source=SOURCE)
    peg = g.input("ligate3_peg", "PEG 8000 for RNA adapter ligation", K.CONDITION, source=SOURCE)
    linked3_state=linked_strand("RNA joined to DNA3′ adapter", (RNA_INSERT,A3_PART),
                                (RNA_INSERT.name,A3_PART.name),mod3="C3 spacer")
    linked3=g.product("linked3","RNA ligation mixture, selected linked strand shown",K.MOLECULAR,state=linked3_state)
    g.react("ligate3","Ligate the preadenylated adapter to the RNA 3′ end",S.LIGATION,
            ((end_ready,R.TEMPLATE),(a3,R.STRUCTURAL),(lig,R.CATALYST),
             (ligation_buffer,R.CONDITION),(peg,R.CONDITION)),(linked3,),
            geometry=ligation_ready("3"))
    cleaned=clean(g,"ligate3_cleanup",linked3,"Clean and concentrate adapter-ligated RNA",state=linked3.state)
    aliquots = {
        label: g.product(key, f"Adapter-ligated RNA allocated to {label}",
                         K.MOLECULAR, state=cleaned.state)
        for label, key in (("Li+", "aliquot_li"), ("K+", "aliquot_k"), ("K++PDS", "aliquot_k_pds"))
    }
    g.react("allocate_folding_conditions", "Divide adapter-ligated RNA among the three folding conditions",
            S.SPLIT, ((cleaned, R.TEMPLATE),), tuple(aliquots.values()), changes_molecule=False)
    for label, aliquot in aliquots.items():
        if label != condition:
            g.mark_terminal(Terminal(aliquot.id, Disposition.UNRESOLVED,
                                     "Parallel condition represented in its own condition graph."))
    fold=g.input("fold_condition",("150 mM LiCl" if condition=="Li+" else "150 mM KCl") +
               "; 95 °C 1.5 min, 4 °C 1.5 min, 37 °C 15 min",K.CONDITION)
    folded=g.product("folded","Representative "+condition+" folding aliquot",K.MOLECULAR,state=linked3_state)
    fold_inputs=((aliquots[condition],R.TEMPLATE),(fold,R.CONDITION))
    if condition=="K++PDS":
        pds=g.input("pds","Pyridostatin, 5 µM final",K.MOLECULAR)
        fold_inputs+=((pds,R.STRUCTURAL),)
    g.react("fold","Fold RNA under "+condition,S.GENERIC,fold_inputs,(folded,),changes_molecule=False,
            reason="Comparison uses independently allocated conditions; the retained structure varies by RNA.")
    primer=g.input("rt_primer","Table 1 library RT primer",K.OLIGO,state=Construct((RT_PART,)))
    rt=g.input("rt_enzyme","SuperScript III",K.CATALYST)
    retained = folded.state.strands["strand"]
    contact = Scene()
    contact.strand("RNA", retained.segs, label="Retained RNA and its joined adapter",
                   mod3=retained.mod3)
    contact.anneal("primer", list(primer.state), to="RNA", pair=(RT_PART.name,A3_PART.name))
    hybrid_state=Scene()
    hybrid_state.strand("RNA",retained.segs,label="RNA and its joined adapter",mod3=retained.mod3)
    hybrid_state.anneal("cDNA",(RT_PART,CDNA_INSERT),to="RNA",pair=(RT_PART.name,A3_PART.name),
                        unpaired=(CDNA_INSERT.name,),label="Selected RT endpoint; genomic pairing unassigned")
    hybrid=g.product("hybrid","RT products with RNA still present",K.MOLECULAR,state=hybrid_state)
    g.react("rt","Prime at the RNA adapter and reverse-transcribe",S.REVERSE_TRANSCRIPTION,
            ((folded,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST)),(hybrid,))
    g.annotate(DetailView("rt", "Table 1 RT primer on the retained RNA",
                          "The primer pairs to the recovered RNA's joined adapter in the selected "
                          "folding condition. The native RNA sequence and copy extent are open.",
                          state=contact))
    alkali=g.input("naoh","NaOH for RNA degradation",K.MOLECULAR)
    heat=g.input("hydrolysis_conditions","95 °C for 10 minutes",K.CONDITION)
    ss_state = Scene()
    copied_strand = hybrid.state.strands['cDNA'].segs
    ss_state.strand('substrate', copied_strand, label='Retained first-strand cDNA', mod3='OH')
    ss_state.ligation_end('substrate', copied_strand[-1].name, kind='single-strand',
                          polarity='3-prime', owner='substrate')
    cDNA=g.product("ss_cdna","Single-strand cDNA and RNA hydrolysis products",K.MOLECULAR,state=ss_state)
    g.react("hydrolyze_rna","Degrade the RNA after RT",S.CHEMICAL_CONVERSION,
            ((hybrid,R.TEMPLATE),(alkali,R.STRUCTURAL),(heat,R.CONDITION)),(cDNA,))
    cDNA=recover_cdna_slice(g, "first_cdna_gel", cDNA, "35–500 nt")
    a5=g.input("adapter5","5′ phosphorylated, 3′ C3-blocked DNA5′ adapter",K.ADAPTER,state=adapter_scene("5"))
    heat_source = 'Kwok et al., published Online Methods, rG4-seq library preparation, cDNA adapter ligation'
    heat = g.input("cdna_adapter_heat","95 °C for 3 minutes, then cool to room temperature",
                   K.CONDITION, source=heat_source)
    heated_cdna = g.product("preheated_cdna", "Purified cDNA in the jointly heated mixture",
                            K.MOLECULAR, state=cDNA.state)
    heated_adapter = g.product("preheated_adapter5", "Same adapter carried through the heating step",
                               K.ADAPTER, state=a5.state)
    g.react("preheat_cdna_adapter","Heat and cool the cDNA and DNA5′ adapter before adding ligase",
            S.THERMAL_TREATMENT, ((cDNA,R.TEMPLATE),(a5,R.STRUCTURAL),(heat,R.CONDITION)),
            (heated_cdna,heated_adapter), source=heat_source)
    g.declare_reviewed_scope((heat.id,"preheat_cdna_adapter"),heat_source)
    lig5=g.input("ligase5","Quick T4 DNA Ligase",K.CATALYST)
    lig5_buffer = g.input("ligase5_buffer", "Separately added 2× Quick T4 ligation buffer",
                          K.CONDITION, source=heat_source)
    lig5_temperature = g.input("ligase5_temperature", "20 °C overnight", K.CONDITION,
                               source=heat_source)
    retained_adapter = heated_adapter.state.strands["a5"]
    adapter_end = Scene()
    adapter_end.strand("a5", retained_adapter.segs, label=retained_adapter.label,
                       mod5=retained_adapter.mod5, mod3=retained_adapter.mod3)
    adapter_end.ligation_end("a5", retained_adapter.segs[0].name,
                            kind="single-strand", polarity="5-prime")
    retained_cdna = heated_cdna.state.strands["substrate"]
    geometry = AdapterLigationGeometry.known(
        "single-strand", heated_cdna.state, adapter_end,
        statement="The gel-recovered cDNA 3′ hydroxyl meets the heated adapter 5′ end. "
                  "Transient pairing remains unassigned.",
    )
    linked5_state = linked_strand(
        "Adapter-ligated cDNA", (*retained_cdna.segs, *retained_adapter.segs),
        (retained_cdna.segs[-1].name, retained_adapter.segs[0].name),
        mod3=retained_adapter.mod3,
    )
    linked5=g.product("linked5","Ligated cDNA mixture, selected linked strand shown",K.MOLECULAR,
                      state=linked5_state)
    g.react("ligate5","Join the 5′-phosphorylated DNA5′ adapter to the cDNA 3′ end",S.LIGATION,
            ((heated_cdna,R.TEMPLATE),(heated_adapter,R.STRUCTURAL),(lig5,R.CATALYST),
             (lig5_buffer,R.CONDITION),(lig5_temperature,R.CONDITION)),
            (linked5,),geometry=geometry)
    original = Construct(linked5_state.strands["strand"].segs, name="Gel-recovered adapter-ligated cDNA")
    ready=recover_cdna_slice(g, "second_cdna_gel", linked5, "75–500 nt", chemical_state=original)
    reverse=g.input("reverse","Table 1 reverse PCR primer, I2 example",K.OLIGO,state=pcr_primer_scene("reverse","I2"))
    polymerase=g.input("polymerase","KAPA HiFi ReadyMix; nine cycles after initial 95 °C hold",K.CATALYST)
    library=g.product("library","Amplified double-stranded library",K.LIBRARY,state=final_library())
    forward_parts = Construct((
        Segment("Forward primer 5′ tail", FORWARD.sequence[:-FORWARD.anneal_nt]),
        Segment("Forward primer 3′ contact", FORWARD.sequence[-FORWARD.anneal_nt:]),
    ), name=FORWARD.name)
    first = PrimerExtension(
        original, forward_parts, FORWARD.anneal_nt,
        statement="The Table 1 forward primer pairs to the insert-proximal adapter tract "
                  "and extends toward the RT-primer-derived sequence.", template_mod3="C3 spacer")
    forward = g.input("forward", "Table 1 forward PCR primer", K.OLIGO,
                      state=pcr_primer_scene("forward"), chemical_state=forward_parts)
    forward_remaining = g.product("forward_remaining", "Forward primer carried in the same PCR",
                                  K.OLIGO, state=forward.state, chemical_state=forward_parts)
    reverse_remaining = g.product("reverse_remaining", "Reverse primer carried in the same PCR",
                                  K.OLIGO, state=reverse.state)
    polymerase_remaining = g.product("polymerase_remaining", "ReadyMix polymerase carried in the same PCR",
                                     K.CATALYST)
    copied = first.product("Representative completed forward-primer copy")
    duplex = g.product(
        "first_copy_duplex", "Original C3-blocked strand and its forward-primer copy",
        K.MOLECULAR, state=first_copy_scene(copied), chemical_state=copied, inferred=True)
    g.react("first_pcr_copy", "INFERRED — make the first copy from adapter-ligated cDNA",
            S.EXTENSION, ((ready,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                          (polymerase,R.CATALYST)),
            (duplex, forward_remaining, reverse_remaining, polymerase_remaining), geometry=first)
    paired_region = Construct(copied.segments[1:], name="Paired region of the first-copy duplex")
    geometry = PCRGeometry.exact(
        paired_region, FORWARD, REVERSE,
        statement="The forward primer contacts the original strand and the reverse primer "
                  "contacts the first copy. This view is restricted to their shared paired "
                  "interval. The distal adapter and forward-primer 5′ tail remain outside it.")
    g.react("pcr","INFERRED — amplify the representative two-site DNA within the same PCR",
            S.PCR, ((duplex, R.TEMPLATE), (forward_remaining, R.STRUCTURAL),
                    (reverse_remaining, R.STRUCTURAL), (polymerase_remaining, R.CATALYST)),
            (library,), geometry=geometry)
    agarose = g.input("library_agarose", "1.8% agarose library size selection", K.SELECTION)
    selected_band = g.product("library_band", "Excised 150–500 bp library gel fraction",
                              K.MOLECULAR, state=library.state)
    rest = g.product("library_other_bands", "Material outside the excised interval", K.WASTE)
    g.react("select_library_band", "Excise the 150–500 bp agarose interval", S.SELECTION,
            ((library, R.TEMPLATE), (agarose, R.SELECTION)), (selected_band, rest),
            changes_molecule=False)
    g.discard(rest, "Outside the selected interval.")
    library = clean(g, "library_gel", selected_band, "Recover the DNA with GeneJET",
                    state=library.state, kind=K.LIBRARY)
    assay=g.product("qpcr_aliquot","Separate library DNA aliquot for KAPA Universal Quant",
                    K.MOLECULAR,state=library.state)
    stock=g.product("sequencing_stock","Library retained after QC sampling",K.LIBRARY,state=library.state)
    quant_source = ('Published rG4-seq Online Methods, native library preparation; '
                    'linked Kwok et al. Protocol Exchange, DOI 10.1038/protex.2016.060, step 31.')
    g.react("sample_qpcr","Take a separate sample for library quantification",S.SPLIT,
            ((library,R.TEMPLATE),),(assay,stock),changes_molecule=False,source=quant_source)
    kit = g.input('qpcr_kit', 'KAPA Universal Quant Kit KK4824', K.MOLECULAR,
                  source=quant_source)
    kit_reference = ('KAPA KR0405 v6.14, July 2014, pp. 1–2 and 5–7, '
                     'Illumina Universal configuration KK4824')
    primer_stock = g.product('qpcr_primer_stock', 'Primer premix in the reference kit', K.MOLECULAR,
                             inferred=True)
    master_mix = g.product('qpcr_master_mix', 'SYBR FAST reaction mix in the reference kit',
                           K.MOLECULAR, inferred=True)
    standards = g.product('qpcr_standards', 'Reference kit DNA standards for separate wells',
                          K.MOLECULAR, inferred=True)
    g.react('qpcr_inventory', 'INFERRED — identify primer premix, SYBR FAST mix and standards',
            S.GENERIC, ((kit, R.TEMPLATE),), (primer_stock, master_mix, standards),
            changes_molecule=False, source=kit_reference)
    combined = g.product('qpcr_reagent_premix', 'Prepared reference qPCR reagent premix',
                         K.MOLECULAR, inferred=True)
    g.react('qpcr_prepare_mix', 'INFERRED — combine the primer premix and SYBR FAST mix',
            S.GENERIC, ((primer_stock, R.STRUCTURAL), (master_mix, R.STRUCTURAL)),
            (combined,), changes_molecule=False, source=kit_reference)
    library_mix = g.product('qpcr_library_mix', 'Reference mix allocated to the library wells',
                            K.MOLECULAR, inferred=True)
    standard_mix = g.product('qpcr_standard_mix', 'Reference mix allocated to the standard wells',
                             K.MOLECULAR, inferred=True)
    g.react('qpcr_allocate_mix', 'INFERRED — dispense the prepared mix into separate wells',
            S.SPLIT, ((combined, R.TEMPLATE),), (library_mix, standard_mix),
            changes_molecule=False, source=kit_reference)
    primer_orders = tuple(PCRPrimer(f'KAPA Primer {number}', sequence)
                          for number, sequence in enumerate(il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS, 1))
    well_inputs = {}
    for branch, mix in (('library', library_mix), ('standard', standard_mix)):
        primers = tuple(
            g.product(f'qpcr_{branch}_{end}', order.name + ' in the allocated premix',
                      K.OLIGO, inferred=True,
                      state=Construct([Segment(order.name, order.sequence, inferred=True)]),
                      source=kit_reference)
            for end, order in zip(('forward', 'reverse'), primer_orders)
        )
        polymerase = g.product(f'qpcr_{branch}_polymerase', 'Polymerase in the allocated premix',
                               K.CATALYST, inferred=True)
        dye = g.product(f'qpcr_{branch}_dye', 'SYBR dye in the allocated premix',
                        K.MOLECULAR, inferred=True)
        inventory = f'qpcr_{branch}_inventory'
        g.react(inventory, 'INFERRED — identify the contributions in this premix',
                S.GENERIC, ((mix, R.TEMPLATE),), (*primers, polymerase, dye),
                changes_molecule=False, source=kit_reference)
        g.declare_reviewed_scope((inventory,), kit_reference)
        well_inputs[branch] = (*((primer, R.STRUCTURAL) for primer in primers),
                               (polymerase, R.CATALYST), (dye, R.STRUCTURAL))
    g.declare_reviewed_scope(('qpcr_prepare_mix', 'qpcr_allocate_mix'), kit_reference)
    quant_reference = PCRGeometry.exact(
        assay.state, *primer_orders,
        statement='The KR0405 v6.14 reference primers pair on the representative I2 duplex. '
                  'The actual study kit revision and assayed library mixture remain open.')
    amplicon = Construct(dna_window(assay.state, quant_reference.forward_hit.start,
                                   quant_reference.reverse_hit.end, prefix='', whole_placeholders=True),
                         name='Conditional qPCR amplicon, outside the sequencing stock')
    measured = g.product('quantified_aliquot', 'Analytical material after qPCR', K.QC,
                         state=amplicon, inferred=True, source=kit_reference)
    g.react('quantify_library', 'INFERRED — copy the selected assay interval using the reference pair',
            S.PCR, ((assay, R.TEMPLATE), *well_inputs['library']), (measured,),
            geometry=quant_reference, source=kit_reference)
    standard_wells = g.product('qpcr_standard_wells', 'Separate standard-well material',
                               K.QC, inferred=True)
    curve = g.product('qpcr_curve', 'Reference standard curve', K.CONDITION, inferred=True)
    g.react('qpcr_calibrate', 'INFERRED — assay kit standards in separate wells',
            S.GENERIC, ((standards, R.TEMPLATE), *well_inputs['standard']), (standard_wells, curve),
            changes_molecule=False, source=kit_reference)
    g.mark_terminal(Terminal(standard_wells.id, Disposition.QC, 'Outside the library stock.'))
    g.declare_reviewed_scope(('qpcr_calibrate',), kit_reference)
    assayed = g.product('qpcr_reaction', 'Analyzed qPCR material outside the sequencing stock', K.QC)
    estimate = g.product('library_concentration', 'Library concentration estimate', K.CONDITION)
    g.react('read_qpcr', 'Record the library concentration from the qPCR assay',
            S.GENERIC, ((measured, R.TEMPLATE), (curve, R.CONDITION)), (assayed, estimate),
            changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Analytical material from library quantification.'))
    own = g.product('selected_pool_aliquot', 'Library contribution selected using its concentration',
                    K.LIBRARY, state=stock.state)
    remainder = g.product('remaining_pool_stock', 'Untransferred library stock',
                          K.LIBRARY, state=stock.state)
    pooling_source = 'Kwok et al., Protocol Exchange DOI 10.1038/protex.2016.060, step 31.'
    g.react('allocate_pool_input', 'Select a pooling aliquot using the qPCR estimate',
            S.SPLIT, ((stock, R.TEMPLATE), (estimate, R.CONDITION)), (own, remainder),
            changes_molecule=False, source=pooling_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred stock. Amount and fate remain open.'))
    other = g.input('other_libraries', 'Selected contributions from independently indexed libraries',
                    K.MOLECULAR)
    pool = g.product('quantified_pool', 'Quantified sequencing pool with one library contribution shown',
                     K.LIBRARY, state=own.state, inferred=True)
    g.react('pool', 'Pool selected independently indexed libraries', S.POOL,
            ((own, R.TEMPLATE), (other, R.TEMPLATE)), (pool,),
            changes_molecule=False, source=pooling_source)
    g.declare_reviewed_scope(('allocate_pool_input', own.id, remainder.id, 'pool'), pooling_source)
    run_source = ('Kwok et al., Protocol Exchange DOI 10.1038/protex.2016.060, step 32; '
                  'deposited GEO series GSE77282, Overall design.')
    sequencer = g.input("nextseq", "Illumina NextSeq 500", K.CONDITION, source=run_source)
    submitted = g.product("sequencing_pool", "Pool submitted for single-end acquisition", K.LIBRARY,
                          state=pool.state)
    g.react("submit_pool", "Submit the quantified library pool to the NextSeq 500", S.GENERIC,
            ((pool, R.TEMPLATE), (sequencer, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((sequencer.id, "submit_pool"), run_source)
    g.sequence(submitted,SequencingPlan(library=submitted.state,acquired_roles=("Read 1",),read_lengths={"Read 1":150},
               read_uses={"Read 1": "Trim adapters and low-quality ends and map the RNA-derived insert. "
                                    "Compare aligned coverage drops against the Li⁺ control."},
               limitation="The study reports single-end 150-base sequencing on NextSeq 500. "
                          "The four archived runs for the K⁺ replicate GSM2047247 store variable "
                          "read lengths. The difference between the acquisition setting and archived "
                          "files, the loaded index, and the index cycles remain open."))
    g.declare_reviewed_scope((
       "cells", "extract_reagent", "extract", "enrich_reagent", "enrich", "fragmentation_buffer",
       "fragment", "fragment_cleanup_reagent", "fragment_cleanup", "pnk", "dephosphorylate",
       "adapter3", "ligase3", ligation_buffer.id, peg.id, "ligate3", "ligate3_cleanup_reagent", "ligate3_cleanup",
       "allocate_folding_conditions", "fold_condition", "fold", "rt_primer", "rt_enzyme", "rt", "naoh", "hydrolysis_conditions",
       "hydrolyze_rna", "first_cdna_gel_reagent", "first_cdna_gel", "first_cdna_gel_extract_reagent",
       "first_cdna_gel_extract", "adapter5", "ligase5", "ligase5_buffer", "ligase5_temperature", "ligate5",
       "second_cdna_gel_reagent", "second_cdna_gel", "second_cdna_gel_extract_reagent",
       "second_cdna_gel_extract", "forward", "reverse", "polymerase",
       "first_pcr_copy", "pcr",
       "library_agarose", "select_library_band", "library_gel_reagent", "library_gel", "sample_qpcr", "qpcr_kit", "qpcr_inventory", "quantify_library",
       "read_qpcr", "other_libraries", "sequencing_pool",
    ), SOURCE)
    if condition=="K++PDS":
        g.declare_reviewed_scope(("pds",),SOURCE)
    g.add_source_item(SourceItem("blocked_main","Remaining cited kit originals and physical index assignments",
                                  "GSE77282 assigns four biological replicates per condition and "
                                  "reports the single-end 150-base sequencing setting. "
                                  "The selected conditional I2 structure does not identify a deposited "
                                  "library's physical index. Delegated kit originals, physical indices, "
                                  "and the instrument's index program remain open."))
    g.cover_source_item(SourceCoverage(
        "blocked_main", "modelled", "pcr",
        "Reviewed 2026-12-20. Online Methods (Oxford author manuscript pp. 12–13) name the "
        "RNeasy Plus Mini Kit with gDNA Eliminator columns, two Poly(A)Purist rounds, RNA Clean "
        "& Concentrator, GeneJET gel extraction and KAPA Universal Quant. The vendor originals "
        "read (RNeasy Plus Mini Handbook 09/2020, Principle and procedure; Poly(A)Purist AM1916 "
        "protocol, Overview and procedure; Zymo R1013–R1016 Rev. 3.1.3; GeneJET MAN0012661; "
        "KAPA KR0405 v6.14) describe RNA, poly(A) RNA or DNA retention and quantification only. "
        "None changes a drawn sequence, end or junction, so the standard-kit rule of 2026-12-20 "
        "applies without exact historical revisions. The Methods give the reverse primer as "
        "'e.g. index 2', so the page shows that printed example and leaves the per-library "
        "index and the unreported index-read setting open."))
    return g


def retained_route(graph):
    start = graph.materials['end_ready']
    workflow = Workflow(MolecularState('RNA fragments with 3′ hydroxyl termini',
                                        tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('linked3', 'Add the reverse-transcription landing site',
         'The preadenylated adapter joins the RNA 3′ end and supplies the RT primer contact.'),
        ('hybrid', 'Copy the selected K⁺-folded RNA',
         'Reverse transcription starts at the attached adapter. A stop can mark a condition-dependent '
         'feature of the RNA. The pictured copy has an unspecified native endpoint.'),
        ('first_cdna_gel_concentrate_kept', 'Recover the first-strand cDNA',
         'Alkali degrades the original RNA. Gel selection and extraction retain eligible cDNA copies.'),
        ('linked5', 'Join the second adapter at the copied end',
         'The other adapter supplies the forward PCR site. Its six random bases and the '
         'sample index supplied later by the PCR primer are distinct regions.'),
        ('first_copy_duplex', 'Build the second PCR primer site',
         'The forward primer copies the strand through its RT-primer-derived region. '
         'The complementary copy provides the reverse primer site.'),
        ('sequencing_pool', 'Recover the sample contribution to the sequencing pool',
         'PCR adds the sample index. The illustrated library uses published I2 as a model for the '
         'index position. Replicate-to-index assignments remain open.'),
    ):
        output = graph.materials[key]
        rows = output.state.rows() if isinstance(output.state, Scene) else duplex_rows(
            output.state, label=output.state.name)
        workflow.react(title, rows, name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing["sequencing_pool"]
    index_primer = sp.TRUSEQ['I1']
    hit = sp.locate(plan.library, index_primer)
    index_prefix = revcomp(PCR_INDEXES['I2'])
    if hit is None or hit.free5 or not hit.reads.startswith(index_prefix):
        raise ValueError('The standard index primer should read the I2 example in its library orientation')
    return "\n".join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>rG4-seq</h1>',
        '<p><a href="01_rg4_seq.html">Research notes</a></p>',
        '<p>The K⁺ library maps reverse-transcription stops in an in vitro folding comparison. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        '<h2>From the RNA fragment to the recovered library</h2>', retained_route(graph),
        '<details><summary>Full selected K⁺ preparation</summary>',
        info(f'<a href="{MAIN_PDF}">Final article Online Methods</a> and '
             f'<a href="{DETAILED_PROTOCOL}">cited Protocol Exchange</a>.'),
        workflow_panel(workflow_from_protocol_graph(graph, "sequencing_pool")),
        '</details>',
        '<details><summary>Library quantification</summary>',
        info("The library aliquot and conditional kit-reference standards occupy separate wells. "
             "The concentration estimate informs the pool made from retained library stocks."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "qpcr_reaction", stop_steps={"sample_qpcr"}), reference=True),
        "<h3>Separate kit-reference calibration wells</h3>",
        workflow_panel(workflow_from_protocol_graph(
            graph, "qpcr_standard_wells", stop_steps={"qpcr_inventory"}), reference=True),
        '</details>',
        '<details><summary>Reverse-transcription primer contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        sp.diagram(plan.library, (sp.TRUSEQ["R1"], index_primer),
                   caption='INFERRED — standard Read 1 and Index 1 primer contacts on the K⁺ library. '
                           'The Methods print index 2 as an example reverse primer; it yields '
                           + index_prefix + ' in the index orientation shown. The primers loaded '
                           'in the study, the index read and replicate-by-index assignments are not reported.'),
        sp.read_spec_table(
            (sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                          plan.read_uses['Read 1'], 'include'),),
            plan.limitation),
        '<p>A folded structure can stop copying before the reverse transcriptase reaches '
        'the RNA fragment’s 5′ end. The analysis looks for a reproducible drop in '
        'alignment coverage in the stabilizing condition relative to the matched Li⁺ control.</p>',
        '<details><summary>Standard Read 1 footprint</summary>',
        sp.section(
            plan.library,
            (sp.TRUSEQ["R1"],),
            heading="INFERRED — Standard Read 1 footprint on the representative library",
            intro="The published forward PCR oligo supplies a compatible standard TruSeq site. "
                  "The inferred binding view marks where a standard primer would begin copying "
                  "the RNA-sense insert. The primer loaded in the study remains unverified.",
            required_roles=plan.acquired_roles,
            show_read_content=False,
        ),
        '</details>',
        '<details><summary>K⁺ replicate sequencing archive</summary>',
        f'<p><a href="{K_REPLICATE_URL}">SRA experiment SRX1549460</a> records four runs '
        'for one biological library on NextSeq 500.</p>',
        '<ul>' + ''.join(f'<li>{run}, mean {mean} bases, standard deviation {stdev}.</li>'
                         for run, mean, stdev in K_REPLICATE_RUNS) + '</ul></details>',
        '</section></main>',
    ))


def protocol_graph():return graph_for_condition()
def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check,Source,have
    from storage import sources_root
    c=Check();x=FoldedRNA('ACGGGUA','K+',3)
    c('RT selected stall copies downstream RNA suffix in complementary orientation',x.first_dna(),'TAC')
    c('RT stall does not truncate physical RNA',x.sequence,'ACGGGUA')
    c('source condition does not automatically guarantee a stall',FoldedRNA('ACGGGUA','K+').first_dna(),'TACCCGT')
    c('nonstabilizing Li is a comparison, not an enforced no-stall law',FoldedRNA('ACGGGUA','Li+',3).first_dna(),'TAC')
    c('source RTprimer complementary to complete3adapter',revcomp(RT),A3)
    c('PDS is an actual molecular contributor only on its source branch',('pds' in graph_for_condition('K++PDS').materials,'pds' in graph_for_condition('K+').materials),(True,False))
    c('Unassigned sample index is a placeholder, not synthesized N6',pcr_primer_scene('reverse').strands['primer'].segs[1].placeholder,True)
    c('all three condition graphs are publishable',[graph_for_condition(v).publication_problems() for v in ('Li+','K+','K++PDS')],[[],[],[]])
    src=Source(sources_root()/'rg4-seq__10.1038+nmeth.3965'/'nmeth.3965_41592_2016_BFnmeth3965_MOESM356_ESM.xlsx.txt','Published Table1')
    if have(c,src,label='modified adapter source transcription'):
        t=src.path.read_text();c('Both PCR primer families transcribe actual source whole bodies',il.NEBNEXT_UNIVERSAL_PRIMER in t and all(il.P7+x+il.TRUSEQ_READ2 in t for x in PCR_INDEXES.values()),True);c('source adapters preserve5rApp/5phosphate and both3C3 blocks',all(v in t for v in ('/5rApp/'+A3+'/3SpC3/','/5Phos/'+A5+'NNNNNN/3SpC3/')),True)
    graph = protocol_graph()
    c('Library amplification receives only the carried primer and polymerase stocks',
      tuple(item.material for item in graph.steps['pcr'].inputs[1:]),
      ('forward_remaining', 'reverse_remaining', 'polymerase_remaining'))
    geometry = graph.steps['quantify_library'].geometry
    c('Quantification checks the selected analytical aliquot',
      geometry.template is graph.materials['qpcr_aliquot'].state, True)
    c('Pooling uses the retained library stock',
      graph.steps['allocate_pool_input'].inputs[0].material, 'sequencing_stock')
    guide = Source(src.path.parent / 'KAPA_Biosystems_KAPA_Library_Quantification_Illumina_Manual_July2014.pdf.txt',
                   'KAPA KR0405 v6.14, product description')
    if have(c, guide, label='Original KAPA quantification primer sequences'):
        import re
        printed = re.findall(r"Primer [12]: 5['’]-([ACGT ]+)-3", guide.path.read_text())
        c('Quantification primer orders match both printed guide sequences',
          tuple(''.join(order.split()) for order in printed),
          (geometry.forward.sequence, geometry.reverse.sequence))
    archive = Source(src.path.parent / 'sra-SRX1549460-full.xml', 'Official SRA SRX1549460 metadata')
    if have(c, archive, label='Matched K⁺ replicate archive'):
        record = ET.parse(archive.path)
        runs = [(run.get('accession'), read.get('average'), read.get('stdev'))
                for run in record.findall('.//RUN') for read in run.findall('./Statistics/Read')
                if read.get('index') == '0']
        c('Matched archive identity, platform and variable stored lengths',
          (record.findtext('.//EXPERIMENT/TITLE').split(':', 1)[0],
           record.findtext('.//INSTRUMENT_MODEL'), sorted(runs)),
          ('GSM2047247', 'NextSeq 500', list(K_REPLICATE_RUNS)))
    c.report()
if __name__=='__main__':selftest()
