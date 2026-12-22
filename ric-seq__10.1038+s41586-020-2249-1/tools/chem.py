"""Native2020 RIC-seq molecular populations, labelled junction and USER precursor."""
from dataclasses import replace
from chemdraw import Construct,Scene,Segment,feature,oligo,revcomp,complement_segments
from protocol_model import molecule,role
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,dA_tailed_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,
                            InputRole, MaterialKind, SourceClaim, SourceDiscrepancy,
                            StepKind, SequencingPlan, Terminal, Disposition)
import illumina as il
import seqprimers as sp
TITLE='RIC-seq — RNA in situ conformation sequencing'
SOURCE='<a href="https://doi.org/10.1038/s41586-020-2249-1">Cai et al., Nature (2020)</a>, Methods and Supplementary Table 9.'
NOTES='01_ric_seq.html'
PE1='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT'
INDEXES=('AACGTGAT','ACAGGAGC','ACCGAGCT','ACCTTGAA','ACACATCG','ACGCCTAA','ACTGGTCA','CGAAAC','GATCTG','TTGACT','GGAACT','TGACAT')
INDEX_FEATURE=feature('ric_sample','sample_index','whitelist',whitelist='2020Table9 indexprimers1–12;7x8nt/5x6nt;selectedmemberunassigned')
REVERSE_ARM = "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"

def reverse_primer(index):
    return Construct([
        Segment("P7", il.P7),
        Segment("source index", index, feature=INDEX_FEATURE),
        Segment("source reverse annealing arm", REVERSE_ARM),
    ], name=f"2020 index primer {INDEXES.index(index) + 1}")

# INFERRED standard Illumina TruSeq-style Y adapter (2026-12-20 standard-chemistry
# rule). Cai 2020 names "Illumina Y-shaped adaptors" without bases. The printed
# PCR primers end in the full TruSeq Read 1 (PE1.0) and Read 2 (index primer arm)
# sequences, so the adapter arms are drawn as the TruSeq universal (Read 1) strand
# ending in the ligating dT and the 5′-phosphorylated Read 2-side strand, paired
# over the shared 12-base stem (Illumina Adapter Sequences #1000000002694).
R1_FORK = Segment('TruSeq Read 1 fork arm', il.TRUSEQ_READ1[:-1 - len(il.STEM_COMPLEMENT)], 'r1', inferred=True)
R1_STEM = Segment('TruSeq Read 1 stem', il.STEM_COMPLEMENT, 'r1', inferred=True)
R2_STEM = Segment('TruSeq Read 2 stem', il.STEM, 'r2', inferred=True)
R2_FORK = Segment('TruSeq Read 2 fork arm', il.CANONICAL_ARM_READ2[len(il.STEM):], 'r2', inferred=True)
if il.TRUSEQ_READ1 != R1_FORK.top + R1_STEM.top + 'T' or revcomp(REVERSE_ARM) != 'A' + R2_STEM.top + R2_FORK.top:
    raise ValueError('Y-adapter arms no longer match the printed RIC-seq PCR primer arms')


def y_adapter(tip):
    sc = Scene()
    sc.strand('universal', [R1_FORK, R1_STEM, tip], label='INFERRED TruSeq universal (Read 1) strand')
    sc.anneal('read2', [R2_STEM, R2_FORK], to='universal', pair=(R2_STEM.name, R1_STEM.name),
              unpaired=(R2_FORK.name,), mod5='P', label='INFERRED 5′-phosphorylated Read 2-side strand')
    mark = sc.ligation_end('universal', tip.name, kind='cohesive', polarity='3-prime', owner='adapter')
    return sc, mark


def index_primer_family():
    return Construct([
        Segment("P7", il.P7),
        Segment("source index (6 or 8 nt)", "N" * 8, placeholder=True, feature=INDEX_FEATURE),
        Segment("source reverse annealing arm", REVERSE_ARM),
    ], name="2020 index primer family")


FINAL_LIBRARY = Construct([
    Segment("PE1.0-derived PCR end", PE1, inferred=True),
    role("RNA-derived DNA; chimera or singleton"),
    Segment("Index-primer common arm, reverse complement", revcomp(REVERSE_ARM), inferred=True),
    role("Selected six- or eight-base index complement; member unassigned",
         molecular_feature=INDEX_FEATURE),
    Segment("P7 reverse complement", il.P7_RC, inferred=True),
], name="RIC-seq 2020 successful PCR product class")
SEQUENCING_LIMITATION = (
    'The 2020 article gives paired-end HiSeq X Ten. Run SRR8632820 supplies the deposited HeLa mate lengths. '
    'The article prints no cycle settings or index-read length, and the deposited run reports only the two mates.'
)
READ_SPECS = (
    sp.read_spec('Read 1', None, 'RNA-derived sequence from one end of the insert', 'include'),
    sp.read_spec('Read 2', None, 'RNA-derived sequence from the opposite end', 'include'),
    sp.read_spec('Index 1 (i7)', None, 'Six- or eight-base sample index in the printed primer family',
                 'undetermined'),
)
HELA_DEPOSIT = DepositedReadLayout(
    'SRR8632820', (('Read 1', 150), ('Read 2', 150)),
    'https://www.ebi.ac.uk/ena/browser/api/xml/SRR8632820')
FINAL_CAPTION=('INFERRED — a compatible PCR copy incorporates the PE1.0 and index-primer '
               'ends around the retained chimera interval, through the inferred TruSeq-style '
               'Y-adapter arms. Insert orientation and the index member used are not reported.')
def oligos():return (oligo('2020Table9 PE1.0',[Segment('PE1.0',PE1)]),*(oligo(x.name,list(x)) for x in map(reverse_primer,INDEXES)))
def rnp_scene(stage='native'):
 sc=Scene()
 for name in ('A','B'):
  parts=[role('independent RNA'+name+' fragment; length unassigned')]
  if stage in ('labelled','cp_oh','kinased'):parts.append(Segment('RNA'+name+' added biotinC','C',note='pCp–biotin cytidine; attachment atom unassigned'))
  sc.strand('RNA'+name,parts,label='fixed RNP RNA'+name,mod5='P' if stage=='kinased' else 'OH/heterogeneous',mod3='P' if stage in ('mnase','labelled') else ('OH' if stage in ('dephos','cp_oh','kinased') else 'native'))
  sc.note('RNA'+name,'Shared formaldehyde-fixed RNP neighbourhood; proximity does not establish RNA–RNA base pairing.')
 return sc

def labelled_products(kinased):
    a = kinased.strands['RNAA']
    b = kinased.strands['RNAB']
    if (a.mod3, b.mod5) != ('OH', 'P'):
        raise ValueError('The representative RNA join needs a 3′ hydroxyl and 5′ phosphate')
    junction = a.segs[-1]
    sc = Scene()
    sc.strand('chimera', [*a.segs, *b.segs], label='Proximity-ligated RNA chimera',
              mod5=a.mod5, mod3=b.mod3)
    sc.junction('chimera', junction.name, b.segs[0].name, 'RNA proximity ligation')
    sc.mark('chimera', junction.name, 'Internal pCp–biotin affinity label')
    sc.strand('singleton', a.segs, label='Separate labelled RNA that did not ligate',
              mod5=a.mod5, mod3=a.mod3)
    return sc


def fragmented_products(joined):
    _, junction, _, _ = joined.strands['chimera'].segs
    singleton_end = joined.strands['singleton'].segs[-1]
    sc = Scene()
    sc.strand('chimera', [role('fragmented RNA A interval'), junction,
                          role('fragmented RNA B interval')],
              label='Labelled junction-bearing target; fragment ends vary')
    sc.strand('singleton', [role('fragmented labelled singleton RNA'), singleton_end],
              label='Independent terminal-labelled singleton', mod3='P/OH/cyclicP; heterogeneous')
    return sc


def first_strand_dna(enriched, primer):
    junction = enriched.strands['chimera'].segs[1]
    sc = Scene()
    sc.strand('chimera', [replace(primer, name='random N6 primer'),
                          role('RNA B-derived cDNA interval'),
                          Segment('copied internal cytidine complement', revcomp(junction.top)),
                          role('RNA A-derived cDNA interval')],
              label='First-strand chimera crossing the junction', mod3='OH')
    sc.strand('singleton', [replace(primer, name='singleton random N6 primer'),
                            role('singleton RNA-derived cDNA')],
              label='Independent singleton first-strand target', mod3='OH')
    return sc


def second_strand_dna(template):
    sc = Scene()
    for name, strand in template.strands.items():
        parts = strand.segs
        sc.strand(name, parts, label=strand.label, mod3=strand.mod3)
        bottom = complement_segments(parts)
        sc.anneal(name + '_second', bottom, to=name, pair=(bottom[-1].name, parts[0].name),
                  unpaired=tuple(seg.name for seg in bottom if seg.is_role_token()),
                  label='dUTP-marked second-strand population')
        sc.note(name + '_second', 'Exact uracil positions remain unassigned.')
    return sc


def a_tailed_scenes(paired):
 return tuple(dA_tailed_scene(EndPreparedDuplex(Construct(paired.strands[name].segs, name=name)),
                              name+' dA-tailed duplex')
              for name in ('chimera', 'singleton'))


def adapted_targets(scenes, adapter_tip):
 sc = Scene()
 for name, recipient in zip(('chimera', 'singleton'), scenes):
  *first_insert, first_tail = recipient.strands['top'].segs
  *second_insert, second_tail = recipient.strands['bottom'].segs
  first_donor = replace(adapter_tip, name=name+' upstream adapter dT')
  second_donor = replace(adapter_tip, name=name+' opposite adapter dT')
  arm1 = (replace(R1_FORK, name=name+' Read 1 fork arm'), replace(R1_STEM, name=name+' Read 1 stem'))
  arm2 = (replace(R2_STEM, name=name+' Read 2 stem'), replace(R2_FORK, name=name+' Read 2 fork arm'))
  opp1 = (replace(R1_FORK, name=name+' opposite Read 1 fork arm'), replace(R1_STEM, name=name+' opposite Read 1 stem'))
  opp2 = (replace(R2_STEM, name=name+' opposite Read 2 stem'), replace(R2_FORK, name=name+' opposite Read 2 fork arm'))
  first = [*arm1, first_donor, *first_insert, first_tail, *arm2]
  second = [*opp1, second_donor, *second_insert, second_tail, *opp2]
  sc.strand(name, first, label='INFERRED '+name+' ligated first-strand class')
  sc.anneal(name+'_second', second, to=name, pair=(second_insert[-1].name, first_insert[0].name),
            unpaired=tuple(part.name for part in second if part.is_role_token())
                     + (opp1[0].name, opp2[1].name),
            label='INFERRED accompanying dUTP-marked strand')
  sc.junction(name, first_donor.name, first_insert[0].name, 'inferred adapter–cDNA boundary')
  sc.junction(name, first_tail.name, arm2[0].name, 'inferred cDNA–adapter boundary')
  sc.note(name+'_second', 'Only the carried insert and local terminal contributions are modeled. '
                         'The precise dUTP positions are not determined by the source.')
 return sc


def a_tailed_targets(scenes):
 from protocol_model import Drawing
 return Drawing(tuple(row for scene in scenes for row in scene.rows()))

def pcp_oligo():
 sc=Scene();sc.strand('pcp',[Segment('biotin-cytidine','C',note='Biotin attachment atom unassigned')],label='pCp–biotin reagent',mod5='P',mod3='P');return sc

def pcp_geometry(template, adaptor):
 sc=Scene()
 strand = template.strands['RNAA']
 sc.strand('RNA', strand.segs, label='Representative dephosphorylated RNA', mod3=strand.mod3)
 sc.ligation_end('RNA', strand.segs[-1].name, kind='single-strand', polarity='3-prime',
                 owner='substrate')
 donor, = adaptor.strands.values()
 sc.strand('pcp', donor.segs, label=donor.label, mod5=donor.mod5, mod3=donor.mod3)
 sc.ligation_end('pcp', donor.segs[0].name, kind='single-strand', polarity='5-prime',
                 owner='adapter', text='The 5′ phosphate joins RNA 3′-OH and the donor 3′ phosphate remains.')
 return AdapterLigationGeometry.known('single-strand',sc,statement='Published Methods specify the RNA 3′-OH and pCp–biotin 5′ phosphate termini.')

def index_inventory():
 sc=Scene()
 for i,index in enumerate(INDEXES,1):sc.strand('index'+str(i),list(reverse_primer(index)),label='source Table9 index primer'+str(i))
 return sc

def protocol_graph():
    source = SOURCE
    graph = ProtocolGraph(TITLE, authority=source)
    cells = graph.input("cells", "cells containing spatially proximal RNA–protein assemblies",
                        MaterialKind.BIOLOGICAL,
                        state=rnp_scene(), primary=True)
    formaldehyde = graph.input("crosslinker", "1% formaldehyde in PBS, 10 min room temperature; 0.125 M glycine quench "
                               "(Cai 2020 Methods; GEO GSE127188 GSM3629915 treatment protocol)",
                               MaterialKind.CONDITION)
    fixed = graph.product("fixed", "crosslinked RNA–protein neighbourhoods",
                          MaterialKind.MOLECULAR, state=rnp_scene())
    graph.react("crosslink", "Crosslink RNA–protein assemblies in situ",
                StepKind.CROSS_LINKING,
                ((cells, InputRole.TEMPLATE), (formaldehyde, InputRole.CONDITION)), (fixed,))
    permeabilization = graph.input("permeabilization", "permeabilization buffer (NP-40, Triton X-100, "
                                   "Tween 20, SUPERase In), 15 min on ice; PNK-buffer washes "
                                   "(GEO GSE127188 GSM3629915 treatment protocol)", MaterialKind.CONDITION)
    permeable = graph.product("permeabilized", "permeabilized crosslinked cells",
                              MaterialKind.MOLECULAR, state=rnp_scene())
    graph.react("permeabilize", "Permeabilize the crosslinked cells", StepKind.PERMEABILIZATION,
                ((fixed, InputRole.TEMPLATE), (permeabilization, InputRole.CONDITION)), (permeable,))
    fragmentation = graph.input("mnase", "micrococcal nuclease 0.03 U/µl, 10 min 37 °C; stopped by "
                                "EGTA washes (GEO GSE127188 GSM3629915 treatment protocol)",
                                MaterialKind.CATALYST)
    fragments = graph.product("fragments", "fragmented fixed RNA neighbourhoods",
                              MaterialKind.MOLECULAR, state=rnp_scene("mnase"))
    graph.react("fragment", "Fragment RNA in situ with micrococcal nuclease", StepKind.FRAGMENTATION,
                ((permeable, InputRole.TEMPLATE), (fragmentation, InputRole.CATALYST)), (fragments,))
    meth = "Cai 2020 Methods, 'pCp–biotin labelling and proximity ligation'"
    fastap1 = graph.input("fastap_1", f"FastAP alkaline phosphatase 10 U, 37 °C 15 min; PNK+EGTA, high-salt "
                          f"and PNK washes ({meth})", MaterialKind.CATALYST)
    dephos = graph.product("dephosphorylated", "fixed RNA fragments with 3′-OH ends (3′ phosphates removed)",
                           MaterialKind.MOLECULAR, state=rnp_scene("dephos"))
    graph.react("dephosphorylate_3p", "Remove MNase-generated 3′ phosphates", StepKind.DEPHOSPHORYLATION,
                ((fragments, InputRole.TEMPLATE), (fastap1, InputRole.CATALYST)), (dephos,))
    pcp = graph.input("pcp_biotin", "pCp–biotin 4 µl of 1 mM (Thermo Fisher 20160)", MaterialKind.OLIGO, state=pcp_oligo())
    pcp_ligase = graph.input("pcp_ligase", f"T4 RNA ligase 100 U, RNA ligase buffer, RNase inhibitor, "
                             f"15% PEG 20000, overnight 16 °C; PNK washes ({meth})", MaterialKind.CATALYST)
    labelled = graph.product("labelled", "fixed RNA fragments with 3′-terminal pCp–biotin (3′ phosphate)",
                             MaterialKind.MOLECULAR, state=rnp_scene("labelled"))
    graph.react("label_ends", "pCp–biotin joins the RNA 3′ end",
                StepKind.LIGATION,
                ((dephos, InputRole.TEMPLATE), (pcp, InputRole.STRUCTURAL), (pcp_ligase, InputRole.CATALYST)),
                (labelled,), geometry=pcp_geometry(dephos.state, pcp.state))
    fastap2 = graph.input("fastap_2", f"FastAP alkaline phosphatase 10 U, 15 min ({meth})", MaterialKind.CATALYST)
    cp_oh = graph.product("cp_biotin_oh", "fixed RNA fragments ending in Cp–biotin with a 3′-OH",
                          MaterialKind.MOLECULAR, state=rnp_scene("cp_oh"))
    graph.react("dephosphorylate_pcp", "Remove the 3′ phosphate of the added pCp–biotin",
                StepKind.DEPHOSPHORYLATION,
                ((labelled, InputRole.TEMPLATE), (fastap2, InputRole.CATALYST)), (cp_oh,))
    pnk = graph.input("pnk", f"T4 polynucleotide kinase (EK0032) with 1.5 mM ATP in PNK buffer A, 37 °C 45 min; "
                      f"PNK+EGTA and PNK washes ({meth})", MaterialKind.CATALYST)
    kinased = graph.product("kinased", "fixed RNA fragments with 5′-phosphate and 3′ Cp–biotin-OH ends",
                            MaterialKind.MOLECULAR, state=rnp_scene("kinased"))
    graph.react("phosphorylate_5p", "Phosphorylate RNA 5′ ends", StepKind.PHOSPHORYLATION,
                ((cp_oh, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (kinased,))
    ligase = graph.input("proximity_ligase", f"T4 RNA ligase 100 U (Thermo Fisher EL0021), RNA ligase buffer, "
                         f"RNase inhibitor, 0.1 mg/ml BSA in 200 µl, overnight 16 °C ({meth})", MaterialKind.CATALYST)
    chimera = graph.product("chimera", "in-situ proximity-ligated RNA chimera with internal C–biotin at the junction",
                            MaterialKind.MOLECULAR, state=labelled_products(kinased.state))
    graph.react("ligate", "Proximal RNAs join and carry the first biotin label at the junction",
                StepKind.PROXIMITY_LIGATION,
                ((kinased, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (chimera,))
    reversal = graph.input("reversal", "proteinase K in 0.5% SDS buffer, 37 °C 60 min then 56 °C 15 min; "
                           "TRIzol LS/chloroform extraction (GEO GSE127188 GSM3629915 extract protocol)",
                           MaterialKind.CONDITION)
    purified = graph.product("purified", "de-crosslinked RNA chimeras",
                             MaterialKind.MOLECULAR, state=chimera.state)
    graph.react("reverse_crosslinks", "Reverse crosslinks and recover RNA chimeras",
                StepKind.DEPROTEINIZATION,
                ((chimera, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)), (purified,))
    dnase = graph.input("dnase", "RQ1 DNase I, 37 °C 20 min; acid phenol:chloroform, ethanol "
                        "precipitation (GEO GSE127188 GSM3629915 extract protocol)", MaterialKind.CATALYST)
    dnased = graph.product("dnase_treated", "DNase-treated total RNA including chimeras",
                           MaterialKind.MOLECULAR, state=purified.state)
    dna_waste = graph.product("dna_digested", "digested DNA, including RNA–DNA ligation by-products",
                              MaterialKind.MOLECULAR)
    graph.react("dnase_digest", "Digest DNA and RNA–DNA ligation by-products", StepKind.DIGESTION,
                ((purified, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (dnased, dna_waste))
    graph.mark_terminal(Terminal(dna_waste.id,Disposition.UNRESOLVED,"DNase produces molecular fragments; their partition through source acid-phenol/ethanol recovery is unresolved, not physical discard by digestion."))
    depletion = graph.input("rrna_depletion", "Ribo-off rRNA Depletion Kit (Vazyme N406-01); optional "
                            "per GEO — GSE127188 holds rRNA_depleted and Total libraries",
                            MaterialKind.SELECTION)
    depleted = graph.product("depleted", "rRNA-depleted total RNA including chimeras",
                             MaterialKind.MOLECULAR, state=dnased.state)
    rrna = graph.product("rrna_removed", "depleted rRNA", MaterialKind.WASTE)
    graph.react("deplete_rrna", "Optionally deplete rRNA (ED Fig. 1a, top; GEO extract protocol)",
                StepKind.SELECTION,
                ((dnased, InputRole.TEMPLATE), (depletion, InputRole.SELECTION)), (depleted, rrna))
    graph.discard(rrna, "removed by rRNA depletion")
    refrag = graph.input("rna_fragmentation", "94 °C for 5 min in 1× first-strand buffer (Mg2+), then ice "
                         "(GEO GSE127188 GSM3629915 extract protocol)", MaterialKind.CONDITION)
    sized = graph.product("sized", "fragmented rRNA-depleted RNA", MaterialKind.MOLECULAR,
                          state=fragmented_products(depleted.state))
    graph.react("fragment_rna", "Fragmentation produces shorter RNA with the retained label",
                StepKind.FRAGMENTATION,
                ((depleted, InputRole.TEMPLATE), (refrag, InputRole.CONDITION)), (sized,))
    beads = graph.input("c1_beads", "MyOne Streptavidin C1 beads in TWB, 30 min room temperature; "
                        "eluted 3× at 95 °C in PK buffer (GEO GSE127188 GSM3629915 extract protocol)",
                        MaterialKind.SELECTION)
    enriched = graph.product("enriched", "pCp–biotin-labelled RNA fragments after C1 pull-down",
                             MaterialKind.MOLECULAR, state=sized.state)
    unbound = graph.product("unbound", "unlabelled RNA fragments in C1 flow-through",
                            MaterialKind.WASTE)
    graph.react("c1_pulldown", "Streptavidin retains labelled chimeras and singletons",
                StepKind.AFFINITY_CAPTURE,
                ((sized, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (enriched, unbound))
    graph.discard(unbound, "not retained by streptavidin C1 beads")
    rt_primer = graph.input("library_rt_primer", "N6 random primer (Cai 2020 Methods; GEO GSE127188 GSM3629915)",
                            MaterialKind.OLIGO,state=molecule("randomN6 primer",(Segment("N6","N"*6,placeholder=True,length_bp=6),)))
    rt = graph.input("library_rt_enzyme", "SuperScript II reverse transcriptase", MaterialKind.CATALYST)
    cdna = graph.product("library_cdna", "RIC-seq chimera cDNA", MaterialKind.MOLECULAR,
                         state=first_strand_dna(enriched.state, rt_primer.state.strands["molecule"].segs[0]))
    rt_rna=graph.product("rt_template_rna","RNA templates after RT",MaterialKind.MOLECULAR,state=enriched.state)
    graph.react("library_rt", "The first cDNA copies the RNA junction cytidine as G", StepKind.REVERSE_TRANSCRIPTION,
                ((enriched, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (cdna,rt_rna))
    second_source = "Cai et al. 2020, Methods, second-strand synthesis, and GEO GSM3629915"
    rnase_h = graph.input("library_rnase_h", "RNase H in the second-strand reaction",
                           MaterialKind.CATALYST, source=second_source)
    second = graph.input("library_second_strand", "E. coli DNA polymerase I",
                         MaterialKind.CATALYST, source=second_source)
    nucleotides = graph.input("library_second_strand_nucleotides",
                              "Second-strand nucleotide mix with 80% of dTTP replaced by dUTP",
                              MaterialKind.MOLECULAR, source=second_source)
    copy_template = graph.product("library_second_strand_template", "First-strand cDNA retained during RNase H processing",
                                   MaterialKind.MOLECULAR, state=cdna.state)
    priming_rna = graph.product("retained_rna_fragments", "Co-present RNA fragments that can prime DNA polymerase I",
                                MaterialKind.MOLECULAR)
    graph.react("library_rnase_h_processing", "Hydrolyse RNA in the RNA–cDNA hybrids during second-strand synthesis",
                StepKind.DIGESTION, ((rt_rna, InputRole.TEMPLATE), (cdna, InputRole.TEMPLATE),
                                     (rnase_h, InputRole.CATALYST)), (copy_template, priming_rna),
                source=second_source)
    ds = graph.product("library_ds_cdna", "double-stranded cDNA with dUTP-marked second strand",
                       MaterialKind.MOLECULAR, state=second_strand_dna(copy_template.state))
    rna_debris = graph.product("rt_rna_debris", "Remaining RNA and RNA hydrolysis products",
                               MaterialKind.MOLECULAR)
    graph.react("library_second_strand_synthesis", "Copy the retained cDNA in the same dUTP second-strand reaction",
                StepKind.EXTENSION, ((copy_template, InputRole.TEMPLATE), (priming_rna, InputRole.STRUCTURAL),
                                     (nucleotides, InputRole.STRUCTURAL), (second, InputRole.CATALYST)),
                (ds, rna_debris), source=second_source,
                reason="The original specifies RNase H and DNA polymerase I in one reaction. "
                       "RNA priming sites and final hydrolysate distribution remain open.")
    graph.mark_terminal(Terminal(rna_debris.id, Disposition.UNRESOLVED,
                                 "Precise RNA recovery through subsequent bead cleanups is unassigned."))
    graph.declare_reviewed_scope(("library_rnase_h", "library_rnase_h_processing",
                                  "library_second_strand_nucleotides"), second_source)
    ds_clean_rule=graph.input("ds_clean_rule","1.8×AMPure recovery after second-strand synthesis",MaterialKind.SELECTION)
    ds_clean=graph.product("ds_clean","1.8×AMPure recovery after second-strand synthesis targetDNA",MaterialKind.MOLECULAR,state=ds.state)
    ds_clean_waste=graph.product("ds_clean_waste","source bead supernatant/wash fractions",MaterialKind.WASTE)
    graph.react("ds_clean_step","1.8×AMPure recovery after second-strand synthesis",StepKind.CLEANUP,((ds,InputRole.TEMPLATE),(ds_clean_rule,InputRole.SELECTION)),(ds_clean,ds_clean_waste));graph.discard(ds_clean_waste,"Physically excluded source bead supernatant and wash fractions; detailed hydrolysate partition remains unassigned.")
    repair = graph.input("library_end_repair", "T4 DNA polymerase, Klenow DNA polymerase and T4 PNK "
                         "after 1.8× AMPure (GEO extract protocol)", MaterialKind.CATALYST)
    repaired = graph.product("library_repaired", "end-repaired ds cDNA", MaterialKind.MOLECULAR,
                             state=ds.state)
    graph.react("library_end_repair_step", "End-repair the ds cDNA", StepKind.END_REPAIR,
                ((ds_clean, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,))
    repair_clean_rule=graph.input("repair_clean_rule","1.8×AMPure recovery after end repair",MaterialKind.SELECTION)
    repair_clean=graph.product("repair_clean","1.8×AMPure recovery after end repair targetDNA",MaterialKind.MOLECULAR,state=repaired.state)
    repair_clean_waste=graph.product("repair_clean_waste","source bead supernatant/wash fractions",MaterialKind.WASTE)
    graph.react("repair_clean_step","1.8×AMPure recovery after end repair",StepKind.CLEANUP,((repaired,InputRole.TEMPLATE),(repair_clean_rule,InputRole.SELECTION)),(repair_clean,repair_clean_waste));graph.discard(repair_clean_waste,"Physically excluded source bead supernatant and wash fractions; detailed hydrolysate partition remains unassigned.")
    klenow = graph.input("library_a_tailing", "Klenow exo− (GEO extract protocol)", MaterialKind.CATALYST)
    ligation_substrates = a_tailed_scenes(repair_clean.state)
    tailed = graph.product("library_a_tailed", "3′-A-tailed ds cDNA", MaterialKind.MOLECULAR,
                           state=a_tailed_targets(ligation_substrates))
    graph.react("library_a_tail", "Add 3′ adenines", StepKind.TAILING,
                ((repair_clean, InputRole.TEMPLATE), (klenow, InputRole.CATALYST)), (tailed,))
    donor_tip = Segment("Adapter 3′ dT", "T", inferred=True)
    donor_view, donor_mark = y_adapter(donor_tip)
    adaptors = graph.input("library_adapters", "INFERRED TruSeq-style Illumina Y adapter",
                           MaterialKind.ADAPTER, state=donor_view, inferred=True)
    adapter_amount = graph.input("library_adapter_amount", "2 pmol Y adapter per ligation (Cai 2020 Methods)",
                                 MaterialKind.CONDITION)
    ligase_dna = graph.input("library_adapter_ligase", "Quick T4 DNA ligase (GEO extract protocol)",
                             MaterialKind.CATALYST)
    ligation_condition = graph.input("library_adapter_ligation_condition",
                                     "20 °C for 15 min (GEO extract protocol)", MaterialKind.CONDITION)
    adapted = graph.product("library_adapted", "adapter-flanked chimera cDNA", MaterialKind.MOLECULAR,
                            state=adapted_targets(ligation_substrates, donor_tip), inferred=True)
    graph.react("library_adapter_install", "INFERRED — ligate compatible Y adapters to the A-tailed cDNA",
                StepKind.LIGATION, ((tailed, InputRole.TEMPLATE), (adaptors, InputRole.STRUCTURAL),
                                    (ligase_dna, InputRole.CATALYST),
                                    (adapter_amount, InputRole.CONDITION),
                                    (ligation_condition, InputRole.CONDITION)),
                (adapted,), geometry=AdapterLigationGeometry.known(
                    "cohesive", donor_view, ligation_substrates[0],
                    contact_pairs=tuple((donor_mark, end) for end in ligation_substrates[0].overhangs),
                    statement="The 2020 preparation ligates Illumina Y adapters after dA-tailing. "
                              "Cai 2020 does not print the adapter bases; the TruSeq-style arms are "
                              "inferred from the printed PE1.0 and index-primer arms, which match "
                              "the TruSeq Read 1 and Read 2 adapter sequences in full."))
    graph.annotate(DetailView(
        "library_adapter_install", "INFERRED — independent singleton ligation substrate",
        "This dA-tailed singleton continues as a separate library class. Its ends are "
        "outside the representative chimera contact check.",
        state=ligation_substrates[1]))
    adapted_clean = adapted
    for pass_number in (1, 2):
        prefix = f"adapted_cleanup_{pass_number}"
        beads = graph.input(prefix + "_beads", "AMPure beads", MaterialKind.SELECTION)
        eluate = graph.product(prefix + "_eluate", f"Adapter-ligated DNA after cleanup {pass_number}",
                               MaterialKind.MOLECULAR, state=adapted.state)
        excluded = graph.product(prefix + "_excluded", "Excluded bead supernatant and washes",
                                 MaterialKind.WASTE)
        graph.react(prefix, f"Recover adapter-ligated DNA by AMPure cleanup {pass_number}",
                    StepKind.CLEANUP, ((adapted_clean, InputRole.TEMPLATE),
                                       (beads, InputRole.SELECTION)), (eluate, excluded))
        graph.discard(excluded, "Excluded during bead recovery; recovery by class is unassigned.")
        graph.declare_reviewed_scope((prefix, beads.id), SOURCE)
        adapted_clean = eluate
    user = graph.input("library_user", "USER enzyme, 37 °C 15 min in the PCR mix to digest the dUTP "
                       "strand (GEO extract protocol)", MaterialKind.CATALYST)
    forward = graph.input("library_forward", "Illumina PE1.0 primer (Supplementary Table 9)",
                          MaterialKind.OLIGO,state=PE1)
    reverse = graph.input("library_reverse", "Index primer 1–12 (Supplementary Table 9)",
                          MaterialKind.OLIGO,state=index_inventory(),chemical_state=index_primer_family())
    pcr_source = "Cai et al. 2020, Methods: Paired-end library construction"
    polymerase = graph.input("library_polymerase", "Platinum Pfx DNA polymerase",
                             MaterialKind.CATALYST, source=pcr_source)
    magnesium = graph.input("library_pcr_magnesium", "Separately added magnesium sulfate",
                            MaterialKind.MOLECULAR, source=pcr_source)
    buffer = graph.input("library_pcr_buffer", "Separately added Pfx buffer",
                         MaterialKind.CONDITION, source=pcr_source)
    nucleotides = graph.input("library_pcr_dntps", "Separately added dNTPs",
                              MaterialKind.MOLECULAR, source=pcr_source)
    same_tube = (
        (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
        (polymerase, InputRole.CATALYST), (magnesium, InputRole.STRUCTURAL),
        (buffer, InputRole.CONDITION), (nucleotides, InputRole.STRUCTURAL),
    )
    carried = tuple(
        (graph.product(material.id + "_carried", material.label + " in the same PCR tube",
                       material.kind, state=material.state,
                       chemical_state=material.chemical_state), role)
        for material, role in same_tube
    )
    surviving_view = Scene()
    for name in ("chimera", "singleton"):
        retained = adapted_clean.state.strands[name]
        surviving_view.strand(name, retained.segs, label="Retained first strand after USER")
    surviving = graph.product("user_surviving", "Surviving first-strand targets after USER",
                              MaterialKind.MOLECULAR, state=surviving_view)
    user_debris = graph.product("user_debris", "Degraded uracil-strand products", MaterialKind.MOLECULAR)
    graph.react("user_digest", "Digest the dU strand in the assembled PCR mixture",
                StepKind.DIGESTION,
                ((adapted_clean, InputRole.TEMPLATE), (user, InputRole.CATALYST), *same_tube),
                (surviving, user_debris, *(material for material, _ in carried)), source=pcr_source)
    graph.mark_terminal(Terminal(user_debris.id, Disposition.UNRESOLVED,
        "Hydrolysed dU-strand products remain molecular; subsequent gel recovery is not mapped molecule by molecule."))
    chimera_insert = cdna.state.strands["chimera"].segs
    if surviving.state.strands["chimera"].segs[3:-3] != chimera_insert:
        raise ValueError("The USER-treated chimera must retain the first-strand insert")
    final = Construct(
        (FINAL_LIBRARY.segments[0], *chimera_insert, *FINAL_LIBRARY.segments[2:]),
        name="INFERRED — chimera PCR copy in one compatible adapter orientation")
    amplified = graph.product("library_amplified", "PCR-amplified RIC-seq library",
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react("library_pcr", "PCR copies the surviving first-strand targets with indexed ends",
                StepKind.PCR, ((surviving, InputRole.TEMPLATE), *carried), (amplified,),
                geometry=StrandPCRGeometry(
                    surviving.state,
                    (PCRStrandContact("chimera", "library_reverse_carried", index_primer_family(),
                                      len(REVERSE_ARM)),),
                    "INFERRED — the index-primer arm anneals over the inferred TruSeq Read 2 "
                    "adapter arm and dA of the surviving first strand. PE1.0 then anneals to "
                    "the copied Read 1 arm on that daughter strand."), source=pcr_source)
    graph.declare_reviewed_scope((magnesium.id, buffer.id, nucleotides.id), pcr_source)
    gel = graph.input("gel", "agarose gel, 200–450 bp products, MinElute Gel Extraction (Qiagen 28606) "
                      "(Cai 2020 Methods; ED Fig. 1b,c)",
                      MaterialKind.SELECTION)
    library = graph.product("library_library", "RIC-seq sequencing library", MaterialKind.LIBRARY,
                            state=final)
    off_size = graph.product("gel_excluded", "library fragments outside the excised gel region",
                             MaterialKind.WASTE)
    graph.react("gel_purify", "The published gel window retains the selected library",
                StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (library, off_size))
    graph.discard(off_size, "outside excised gel region")
    graph.sequence(library, SequencingPlan(library=library.state,
                                           acquired_roles=('Read 1', 'Read 2'),
                                           read_uses={'Read 1': 'include', 'Read 2': 'include'},
                                           limitation=SEQUENCING_LIMITATION,
                                           deposited_reads=(HELA_DEPOSIT,)))
    graph.annotate(SourceDiscrepancy(
        "gel_purify", "The article and the archived HeLa library protocol give different preparation details",
        (
            SourceClaim("Cai et al. 2020, Methods, RNA fragmentation and strand-specific library preparation",
                        "Vazyme Ribo-off for optional rRNA depletion, 80% replacement of dTTP in the second-strand mix, "
                        "USER in the assembled PCR mixture and a 200–450 bp gel window."),
            SourceClaim("SRX5431514, ENA experiment XML, library construction protocol",
                        "Illumina Ribo-Zero, dUTP replacement without a stated fraction, USER followed by PCR "
                        "setup and a 200–500 bp gel window."),
        ),
        model_choice="The molecular route follows the published Methods; run SRR8632820 supplies the archived read layout.",
        evidence="The article gives the displayed wet-preparation sequence. The run XML links to the HeLa GEO sample "
                 "and contains two application reads with start coordinates.",
        uncertainty="The exact implementation for the deposited replicate remains open.",
        slot=AnnotationSlot.INTRO))
    graph.declare_reviewed_scope(('cells','crosslinker','crosslink','permeabilization','permeabilize','mnase','fragment','fastap_1','dephosphorylate_3p','pcp_biotin','pcp_ligase','label_ends','fastap_2','dephosphorylate_pcp','pnk','phosphorylate_5p','proximity_ligase','ligate','reversal','reverse_crosslinks','dnase','dnase_digest','rrna_depletion','deplete_rrna','rna_fragmentation','fragment_rna','c1_beads','c1_pulldown','library_rt_primer','library_rt_enzyme','library_rt','library_second_strand','library_second_strand_synthesis','ds_clean_rule','ds_clean_step','library_end_repair','library_end_repair_step','repair_clean_rule','repair_clean_step','library_a_tailing','library_a_tail','library_adapters','library_adapter_amount','library_adapter_ligase','library_adapter_ligation_condition','library_adapter_install','library_user','user_digest','library_forward','library_reverse','library_polymerase','library_pcr','gel','gel_purify','library_library'),SOURCE)
    return graph.require_publishable()
