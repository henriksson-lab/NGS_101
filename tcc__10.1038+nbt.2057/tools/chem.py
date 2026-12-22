"""TCC: protocol-owned graph of the corrected 2012 HindIII route with standard Illumina PE ends."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      protocol_graph_panels, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
import illumina as il
from protocol_graph import DepositedReadLayout,DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from restriction import Digest, RestrictionEnzyme


def filled_hindiii_parts():
    digest = Digest(RestrictionEnzyme("HindIII", "AAGCTT", 1, 5), "X" * 12, "X" * 12)
    filled = digest.fill_in(biotin_base="C")
    split = digest.enzyme.bottom_cut
    return (
        Segment("left genomic interval", digest.left_flank, placeholder=True),
        Segment("left filled end", filled.junction[:split], inferred=True),
        Segment("right filled end", filled.junction[split:], inferred=True),
        Segment("right genomic interval", digest.right_flank, placeholder=True),
    )


def unjoined_hindiii_fragments():
    parts = filled_hindiii_parts()
    view = Scene()
    for side, segments, end in (("left", parts[:2], parts[1]), ("right", parts[2:], parts[2])):
        top, bottom = side + " top", side + " bottom"
        label = "INFERRED — " + side + " filled HindIII duplex before ligation"
        view.strand(top, segments, label=label)
        view.anneal(bottom, complement_segments(segments), to=top,
                    pair=(end.name + "'", end.name), label=label)
        modified = top if side == "left" else bottom
        modified_end = end.name if side == "left" else end.name + "'"
        view.mark(modified, modified_end, "Local fill-in region")
        view.note(modified, "This strand carries the incorporated biotin-dC and phosphorothioate bond.")
    return view


def hindiii_contact():
    view = Scene.duplex(filled_hindiii_parts(), label="Representative filled HindIII contact")
    return mark_hindiii_junction(view)


def mark_hindiii_junction(view, *, copied=False):
    view.junction("top", "left filled end", "right filled end", "Proximity ligation")
    view.junction("bottom", "left filled end'", "right filled end'", "Proximity ligation")
    if copied:
        view.note("top", "The copy retains the HindIII junction bases. The nucleotide biotin and "
                  "phosphorothioate bonds belonged to the original substrate.")
    else:
        view.note("top", "Conditional junction from two filled HindIII ends. The source "
                  "describes biotin-dC and phosphorothioate bonds introduced by fill-in.")
    return view

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind is S.MAGIC else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,output_kind=K.MOLECULAR,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',output_kind,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

def qc(g,key,x,label):
    keep=g.product(key+'_retained','Sourceproductionremainder; analyticalaliquotamountnotinvented',K.MOLECULAR,state=x.state);test=g.product(key+'_assay','Separateanalyticalaliquotforthe sourceassay',K.QC)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(keep,test));g.mark_terminal(Terminal(test.id,Disposition.QC,'Analyticalmaterialdoesnotbecomethepreparativesequencingtemplate.'));return keep

PE_REFERENCE = "Illumina obsolete Paired End DNA oligos, document 1000000002694 v22"
# 5'-phosphorylated PE adapter strand: the reverse complement of the PE Read 2 sequencing
# primer without its terminal A (Illumina document 1000000002694).
PE_LIGATED_ARM = revcomp(il.PE_READ2_PRIMER)[1:33]


def historical_pe_parts(insert_marker):
    return [
        Segment("PE Read 1 fork", il.TRUSEQ_READ1[:-13], inferred=True),
        Segment("PE stem complement", il.TRUSEQ_READ1[-13:-1], inferred=True),
        Segment("adapter dT", il.TRUSEQ_READ1[-1:], inferred=True),
        Segment("sheared TCC DNA", insert_marker * 36, placeholder=True),
        Segment("fragment dA", "A"),
        Segment("PE stem", PE_LIGATED_ARM[:12], inferred=True),
        Segment("PE Read 2 fork", PE_LIGATED_ARM[12:], inferred=True),
    ]


def historical_pe_copying():
    """Compute copying on a physical vendor-reference strand and its first copy."""
    template = Construct(historical_pe_parts("X"), name="candidate PE-ligated TCC strand")
    primer2 = Construct([Segment("PE PCR Primer 2.0", il.PE_PCR_PRIMER_2, inferred=True)],
                        name="candidate PE PCR Primer 2.0")
    first = PrimerExtension(template, primer2, 1 + len(PE_LIGATED_ARM),
                            "PE 2.0 pairs to the candidate PE arm and junction dA.")
    primer1 = Construct([Segment("PE PCR Primer 1.0", il.TRUSEQ_P5_FULL, inferred=True)],
                        name="candidate PE PCR Primer 1.0")
    second = PrimerExtension(first.product("candidate PE 2.0 first copy"), primer1,
                             len(il.TRUSEQ_READ1),
                             "PE 1.0 binds the copied Read 1 adapter arm.")
    return first, second


def pe_parts(insert):
    """One strand of a TCC fragment between the two standard Illumina PE adapter arms."""
    return [
        Segment("PE Read 1 fork", il.TRUSEQ_READ1[:-13], inferred=True),
        Segment("PE stem complement", il.TRUSEQ_READ1[-13:-1], inferred=True),
        Segment("adapter dT", il.TRUSEQ_READ1[-1:], inferred=True),
        *insert,
        Segment("fragment dA", "A"),
        Segment("PE stem", PE_LIGATED_ARM[:12], inferred=True),
        Segment("PE Read 2 fork", PE_LIGATED_ARM[12:], inferred=True),
    ]


def pe_adapter_scene():
    """INFERRED standard Illumina PE adapter duplex with its single 3' dT overhang."""
    a = [Segment("PE Read 1 fork", il.TRUSEQ_READ1[:-13], inferred=True),
         Segment("PE stem complement", il.TRUSEQ_READ1[-13:-1], inferred=True),
         Segment("adapter dT", il.TRUSEQ_READ1[-1:], inferred=True)]
    b = [Segment("PE stem", PE_LIGATED_ARM[:12], inferred=True),
         Segment("PE Read 2 fork", PE_LIGATED_ARM[12:], inferred=True)]
    sc = Scene()
    sc.strand("PE adapter 1", a, label="INFERRED — Illumina PE adapter, Read 1 strand")
    sc.anneal("PE adapter 2", b, to="PE adapter 1", pair=("PE stem", "PE stem complement"),
              unpaired=("PE Read 2 fork",), mod5="P",
              label="INFERRED — Illumina PE adapter, 5′-phosphorylated strand")
    sc.ligation_end("PE adapter 1", "adapter dT", kind="cohesive", polarity="3-prime",
                    owner="adapter")
    return sc


def pe_ligated_scene(insert, label):
    """Both strands of the bead-bound fragment after PE adapter ligation; forks stay unpaired."""
    top = pe_parts(insert)
    lower = [Segment(s.name + " (lower)", s.top, inferred=s.inferred)
             for s in top[:3]]
    lower += complement_segments(insert)
    lower += [Segment(s.name + " (lower)", s.top, inferred=s.inferred) for s in top[-3:]]
    sc = Scene()
    sc.strand("top", top, label=label)
    sc.anneal("bottom", lower, to="top", pair=("PE stem complement (lower)", "PE stem"),
              unpaired=("PE Read 1 fork (lower)", "PE Read 2 fork (lower)"), label=label)
    sc.junction("top", "adapter dT", insert[0].name, "ligation")
    sc.junction("top", "fragment dA", "PE stem", "ligation")
    mark_hindiii_junction(sc, copied=True)
    return sc


def pe_library(insert):
    return Construct([
        Segment("P5 (PE PCR Primer 1.0 tail)", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5",
                inferred=True),
        *pe_parts(insert),
        Segment("PE PCR Primer 2.0 tail and P7 (rc)",
                revcomp(il.PE_PCR_PRIMER_2)[1 + len(PE_LIGATED_ARM):], "p7", inferred=True),
    ], name="INFERRED — TCC library with standard Illumina PE ends")


PE_PRIMER_1 = PCRPrimer("PE PCR Primer 1.0", il.TRUSEQ_P5_FULL, len(il.TRUSEQ_READ1), inferred=True)
PE_PRIMER_2 = PCRPrimer("PE PCR Primer 2.0", il.PE_PCR_PRIMER_2, 1 + len(PE_LIGATED_ARM),
                        inferred=True)
SEQ_PRIMERS = (
    sp.custom("Read 1", "PE Read 1 sequencing primer", il.TRUSEQ_READ1, PE_REFERENCE,
              "Standard Illumina PE chemistry; the study names Illumina PE adapters and primers."),
    sp.custom("Read 2", "PE Read 2 sequencing primer", il.PE_READ2_PRIMER, PE_REFERENCE,
              "Standard Illumina PE chemistry; the study names Illumina PE adapters and primers."),
)


def preparative_pcr(g, template, insert):
    f = g.input("pcr_f", "Illumina PE PCR Primer 1.0 (inferred standard order)", K.OLIGO,
                inferred=True, source=PE_REFERENCE,
                state=Construct([Segment("PE PCR Primer 1.0", il.TRUSEQ_P5_FULL, "p5", inferred=True)]))
    r = g.input("pcr_r", "Illumina PE PCR Primer 2.0 (inferred standard order)", K.OLIGO,
                inferred=True, source=PE_REFERENCE,
                state=Construct([Segment("PE PCR Primer 2.0", il.PE_PCR_PRIMER_2, "p7", inferred=True)]))
    enzyme = g.input("pcr_enzyme", "Platinum Pfx with dNTPs and MgSO4", K.CATALYST)
    program = g.input("pcr_program", "94 °C 3 min; 15 cycles of 94 °C 20 s, 65 °C 30 s, "
                      "72 °C 45 s; 72 °C 10 min", K.CONDITION)
    library = pe_library(insert)
    copy = mark_hindiii_junction(Scene.duplex(list(library), label=library.name), copied=True)
    products = deepcopy(copy)
    products.strand("original template", [Segment("Original template carryover",
                    "[possibly bead-associated biotin-labelled input]", placeholder=True)])
    out = g.product("pcr_product", "PCR copies and possible original template carryover",
                    K.MOLECULAR, state=products, inferred=True)
    ligated = Construct(pe_parts(insert), name="INFERRED — PE-adapter-ligated TCC strand")
    geometry = PCRGeometry.exact(
        ligated, PE_PRIMER_1, PE_PRIMER_2,
        statement="INFERRED — the corrected Methods name Illumina PE adapters and both Illumina "
                  "PE PCR primers. The standard orders from " + PE_REFERENCE + " pair with the "
                  "33-base Read 1 arm and with the dA-junction plus 32-base phosphorylated arm.")
    g.react("pcr", "Amplify the bead-bound adapter-ligated DNA with both Illumina PE primers",
            S.PCR, ((template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (enzyme, R.CATALYST), (program, R.CONDITION)), (out,), geometry=geometry)
    return out, copy


MAIN_SOURCE = 'Kalhor et al. 2012, version of record, Figure 1 and Online Methods, TCC'
SOURCE = ('Kalhor et al. 2012, doi:10.1038/nbt.2057; version-of-record Figure 1 and Online Methods, '
          'TCC. Corrected July 3 2012 supplementary Methods pp. 38–45 govern the detailed HindIII recipe.')
HINDIII_DEPOSIT = DepositedReadLayout(
    "SRR071231", (("Read 1", 40), ("Read 2", 40)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR071231",
)
@dataclass(frozen=True)
class MarkedStrand:
    sequence:str
    biotin_c:tuple=()
    ps_bonds:tuple=()
    inferred:bool=True
    def __post_init__(self):
        if set(self.sequence)-set('ACGT') or len(set(self.biotin_c))!=len(self.biotin_c) or any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='C' for i in self.biotin_c):raise ValueError('Selectedbiotin-dCmustidentifyactualC')
        if len(set(self.ps_bonds))!=len(self.ps_bonds) or any(type(i)is not int or not 0<=i<len(self.sequence)-1 or self.sequence[i+1]!='G' for i in self.ps_bonds):raise ValueError('Source dGTPalphaS installsPSbond5primetoactualG')
    def selected_3prime_resection(self,keep):
        if type(keep)is not int or not 0<=keep<=len(self.sequence) or any(i>=keep-1 for i in self.ps_bonds):raise ValueError('Callerselected3primeresectioncannotcrossorcleaveprotectedPSbond')
        return (MarkedStrand(self.sequence[:keep],tuple(i for i in self.biotin_c if i<keep),self.ps_bonds),MarkedStrand(self.sequence[keep:],tuple(i-keep for i in self.biotin_c if i>=keep),()))
@dataclass(frozen=True)
class ProteinBiotin:
    protein_id:str
    cysteine_sites:tuple
    @property
    def dna_direct_biotin(self):return ()
    def proteolysis_inventory(self):return {'protein_id':self.protein_id,'peptide_biotin_sites':self.cysteine_sites,'dna_biotin_from_protein':()}
def bind(g,key,x,reagent,label):
    out=g.product(key+'_mixture','Sourcebindingmixturewithassociatedandunboundmaterial;notyetphysicallyseparated',K.MOLECULAR)
    g.react(key,label,S.BINDING,((x,R.TEMPLATE),(reagent,R.STRUCTURAL)),(out,));return out
def protocol_graph():
    g=ProtocolGraph('TCC — corrected2012HindIIIprotocol',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source25millionGM12878cells;noMboI/HiCcontrolrecipeimport',K.MOLECULAR,primary=True)
    x=op(g,'fix',x,'Source1%formaldehydeRT10min',S.CROSS_LINKING,reagent='Sourceformaldehyde/medium')
    x=op(g,'quench',x,'SourceglycineRT15min',S.QUENCHING,reagent='Sourceglycine')
    x=cleanup(g,'cell_pellet',x,'Sourcepellet/supernatantdiscard,flashfreeze/storage')
    x=op(g,'lyse',x,'Sourceonice15minlysis/Dounce20strokes',S.EXTRACTION,reagent='SourceHEPES/NaCl/IGEPAL/proteaseinhibitors')
    x=cleanup(g,'nuclei_wash',x,'Source2500gpellet/twoicecoldwashes')
    x = op(g, 'solubilize', x, 'Heat the washed nuclear suspension with SDS',
           S.THERMAL_TREATMENT,
           reagent='250 µL wash buffer plus 95 µL of 2% SDS, 65 °C for 10 min',
           product='Heated crosslinked chromatin suspension; no fraction removed')
    cooling = g.input('chromatin_cooling', 'Cool to room temperature before adding IPB',
                      K.CONDITION)
    cooled = g.product('cooled_chromatin', 'Cooled whole chromatin suspension', K.MOLECULAR)
    g.react('cool_chromatin', 'Cool the suspension before cysteine labelling',
            S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (cooling, R.CONDITION)),
            (cooled,), changes_molecule=False)
    x = cooled
    ipb=g.input('ipb','SourceIodoacetyl-PEG2-biotin(IPB)protein-cysteinealkylationreagent',K.MOLECULAR);y=g.product('protein_labeled','Sourceprotein-cysteinebiotinylatedchromatinplusunreactedIPB/reagents;notdirectDNA-biotintransfer',K.MOLECULAR)
    label_condition=g.input('label_condition','SourceRT60minIPBalkylationconditions',K.CONDITION)
    g.react('protein_label','SourceIPBRT60minproteinbiotinylation',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(ipb,R.STRUCTURAL),(label_condition,R.CONDITION)),(y,))
    x = op(g, 'dilute_sds', y, 'Dilute the labelled mixture in digestion buffer on ice', S.GENERIC,
           reagent='1,300 µL 1× NEBuffer 2, 5 min on ice')
    x = op(g, 'neutralize_sds', x, 'Add Triton X-100 to reduce SDS inhibition before digestion',
           S.QUENCHING, reagent='225 µL of 10% Triton X-100, 10 min on ice then 10 min at 37 °C',
           product='SDS and Triton remain in the mixture entering HindIII digestion')
    x=op(g,'hindiii',x,'SourceHindIII/DTT37Covernightdigestion',S.DIGESTION,reagent='SourceHindIII/NEBuffer2/DTT',catalyst=True,product='Crosslinkedprotein-biotinDNAfragmentsplusuncutDNA/freeDNA/reagents;cleavagenotphysicalselection')
    x=cleanup(g,'dialysis',x,'Source20kDcutoffdialysis4hRT/bufferrenewal3h;excessIPBremovedwithoutperfectpurityclaim')
    g.declare_reviewed_scope((
        'cells', 'fix', 'fix_stock', 'quench', 'quench_stock', 'cell_pellet', 'cell_pellet_condition',
        'lyse', 'lyse_stock', 'nuclei_wash', 'nuclei_wash_condition', 'solubilize', 'solubilize_stock',
        'chromatin_cooling', 'cool_chromatin', 'ipb', 'label_condition', 'protein_label',
        'dilute_sds', 'dilute_sds_stock', 'neutralize_sds', 'neutralize_sds_stock',
        'hindiii', 'hindiii_stock', 'dialysis', 'dialysis_condition',
    ), 'Corrected TCC supplementary protocol, pp. 38–39, crosslinking through dialysis')
    aliquots=[]
    for i in range(5):aliquots.append(g.product('aliquot_'+str(i),'Sourceoneoffiveequaldialyzedaliquots,approximately500uleach',K.MOLECULAR))
    g.react('five_aliquots','Sourcefiveseparateequalaliquotsforparallelhandling',S.SPLIT,((x,R.TEMPLATE),),tuple(aliquots))
    t1=g.input('t1_stock','Source400ulMyOneT1physicalbeadstock',K.MOLECULAR);t1=cleanup(g,'prepare_t1',t1,'SourceT1stockthreePBSTwashesthenresuspend2mlbeforealiquotallocation')
    bead_parts=[g.product('t1_part_'+str(i),'Source400ulonefifthofwashed2mlT1suspension',K.MOLECULAR) for i in range(5)]
    g.react('allocate_t1','SourcefivealiquotsofpreviouslywashedT1suspension',S.SPLIT,((t1,R.TEMPLATE),),tuple(bead_parts))
    g.declare_reviewed_scope(('five_aliquots', 't1_stock', 'prepare_t1_condition', 'prepare_t1', 'allocate_t1'),
                             'Corrected TCC supplementary protocol, pp. 39–40, T1 immobilization')
    recovered=[]
    filled_end = unjoined_hindiii_fragments()
    for i,a in enumerate(aliquots):
        k='a'+str(i)+'_';beads=bead_parts[i]
        z=bind(g,k+'tether',a,beads,'Sourceproteinbiotin-streptavidintether30minRT;unboundchromatinstillintube')
        blocker=g.input(k+'blocker','SourceIPBneutralizedequimolar2-mercaptoethanol;5ulperaliquot',K.MOLECULAR);z=bind(g,k+'block',z,blocker,'Source15minRTblocksremainingbeadbiotinsitesbeforeDNA-biotinfill')
        z=cleanup(g,k+'wash_tether',z,'SourceTPBS/washbufferphysicalremovalofunboundchromatin/reagents')
        g.declare_reviewed_scope(tuple(k + suffix for suffix in (
            'tether', 'blocker', 'block', 'wash_tether_condition', 'wash_tether',
        )), 'Corrected TCC supplementary protocol, p. 40, tethering and pre-fill washes')
        z=op(g,k+'fill',z,'SourceKlenowRT40minbluntfillusingdATP/dTTP/dGTPalphaS/Biotin14dCTP',S.EXTENSION,reagent='SourceKlenow/SpdGTPalphaS/Biotin14dCTP;selectednewDNAmarkpositionsunassembled',catalyst=True,product='SelectedDNAcopieswithPSbond5primetoGandbiotinC3primetoPSplusoriginalDNA/uncopiedends/nucleotides/beads/proteins',state=filled_end)
        z=op(g,k+'stop_fill',z,'SourceEDTAquench',S.QUENCHING,reagent='SourceEDTA',state=z.state)
        z=cleanup(g,k+'wash_fill',z,'Sourcetwowashes/resuspend500ul/transfernew15mltube',state=z.state)
        lig = g.input(k+'ligase', 'Source T4 DNA ligase and ligation mix', K.CATALYST)
        out = g.product(k+'ligated', 'Bead-tethered contact mixture', K.MOLECULAR,
                        state=hindiii_contact(), inferred=True)
        g.react(k+'ligate', 'INFERRED contact — blunt ligation of tethered fragments',
                S.PROXIMITY_LIGATION, ((z,R.TEMPLATE),(lig,R.CATALYST)), (out,))
        z=op(g,k+'stop_lig',out,'SourceEDTAstopsbeforemagnetcollection',S.QUENCHING,reagent='SourceEDTA;preventsnewligationduringcollection',state=out.state);z=cleanup(g,k+'aspirate',z,'Sourceaspiratesupernatantafterligationquench',state=z.state)
        z = op(g, k+'pk', z, 'Digest tethering proteins with proteinase K',
               S.DEPROTEINIZATION, reagent='Proteinase K in SDS extraction buffer, overnight at 65 °C',
               catalyst=True, product='DNA, beads and digestion products after the first incubation', state=z.state)
        z = op(g, k+'pk_second', z, 'Add fresh proteinase K and continue digestion at 65 °C',
               S.DEPROTEINIZATION, reagent='Additional proteinase K', catalyst=True,
               product='Released DNA with beads and digestion products before separation', state=z.state)
        z = cleanup(g, k+'collect_dna', z, 'Transfer DNA-containing supernatant from the beads', state=z.state)
        z = cleanup(g, k+'extract_dna', z, 'Extract the recovered supernatant with PCI and chloroform', state=z.state)
        z=cleanup(g,k+'ethanol',z,'SourceEtOHminus20Covernight/pellet80%wash/resuspend20ul',state=z.state);recovered.append(z)
        g.declare_reviewed_scope(tuple(k + suffix for suffix in (
            'fill', 'fill_stock', 'stop_fill', 'stop_fill_stock', 'wash_fill', 'wash_fill_condition',
            'ligase', 'ligate', 'stop_lig', 'stop_lig_stock', 'aspirate', 'aspirate_condition',
            'pk', 'pk_stock', 'pk_second', 'pk_second_stock', 'collect_dna', 'collect_dna_condition',
            'extract_dna', 'extract_dna_condition', 'ethanol', 'ethanol_condition',
        )), 'Corrected TCC supplementary protocol, pp. 40–42, filling, ligation and DNA extraction')

    x=g.product('pooled','Sourceallfiverecoveredaliquotspooled100ul',K.MOLECULAR,state=recovered[0].state);g.react('pool_five','Sourceactualpooloffiveparallelpreparations',S.POOL,tuple((z,R.TEMPLATE) for z in recovered),(x,))
    x=op(g,'rnase',x,'SourceRNaseA37C30min',S.DIGESTION,reagent='SourceRNaseA',catalyst=True,product='DNAplusdigestedRNAproductsuntilQIAquickcleanup',state=x.state);x=cleanup(g,'qiaquick',x,'SourceQIAquickelute50ul',state=x.state)
    x=qc(g,'quant',x,'Sourceconcentrationmeasurementanalyticalallocation')
    selected=g.product('exo_input','Source5ugpurifiedDNAforExoIII',K.MOLECULAR,state=x.state);rest=g.product('mass_remainder','UnallocatedpurifiedDNAremainder;amount/laterfateunassigned',K.MOLECULAR);g.react('allocate_exo','Source5ugallocationwithoutinventedtotalyield',S.SPLIT,((x,R.TEMPLATE),),(selected,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Sourceunallocatedmassnotimplicitlylost.'))
    x=op(g,'exo',selected,'Source300UExoIII37C1h3primetrimmingofnonligatedends',S.DIGESTION,reagent='SourceExoIII/NEBuffer1;PSprotectionselectednotperfectspecificity',catalyst=True,product='Selectedjunction-biotinDNAplusend-debiotinylatedDNA,biotinylatedmononucleotide/remnantproductsandreagents;noinstantphysicaldiscard',state=selected.state)
    x=op(g,'stop_exo',x,'SourceEDTA/NaClthen70C20min',S.QUENCHING,reagent='SourceEDTA/NaCl/heat',state=x.state)
    recovered_core = hindiii_contact()
    recovered_core.note("top", "Selected post-shear junction-bearing molecule; positions of the "
                              "physical fragment ends remain open.")
    x=op(g,'shear',x,'SourceCovarisS2100–500bp/180s',S.FRAGMENTATION,reagent='SourceCovarisconditions',
         product='ShearedDNAclassesplusallExoIIIremnantsandreagentsuntilQIAquick',state=recovered_core)
    x=cleanup(g,'qiaquick_shear',x,'SourceQIAquickafterCovariselute50ul',state=recovered_core)
    insert = Construct(x.state.strands['top'].segs)
    blunt = mark_hindiii_junction(blunt_duplex_scene(
        insert, label="Selected blunt end-repaired TCC fragment",
        five_prime_phosphates=(True, True),
    ))
    x=op(g,'end_repair',x,'SourceKlenow/T4DNApolymerase/PNK20C30min',S.END_REPAIR,
         reagent='Sourceenzymes/dNTPs',catalyst=True,state=blunt)
    x=cleanup(g,'qiaquick_repair',x,'SourceQIAquickelute40ul',state=x.state)
    tailed = mark_hindiii_junction(dA_tailed_scene(
        repair_and_dA_tail(insert), label="Selected TCC fragment after dA-tailing"))
    x=op(g,'a_tail',x,'SourceKlenowexo-/dATP37C30min',S.TAILING,
         reagent='SourceKlenowexo-/dATP',catalyst=True,state=tailed)
    x=op(g,'stop_tail',x,'SourceEDTAquench',S.QUENCHING,reagent='SourceEDTA',state=x.state)
    g.declare_reviewed_scope((
        'pool_five', 'rnase', 'rnase_stock', 'qiaquick', 'qiaquick_condition', 'quant',
        'allocate_exo', 'exo', 'exo_stock', 'stop_exo', 'stop_exo_stock',
        'shear', 'shear_stock', 'qiaquick_shear', 'qiaquick_shear_condition',
        'end_repair', 'end_repair_stock', 'qiaquick_repair', 'qiaquick_repair_condition',
        'a_tail', 'a_tail_stock', 'stop_tail', 'stop_tail_stock',
    ), 'Corrected TCC supplementary protocol, pp. 42–43, pooling, ExoIII and end preparation')

    beads=g.input('c1','Source10ulMyOneC1physicalbeadstock',K.MOLECULAR);beads=cleanup(g,'prepare_c1',beads,'SourceC1twowashesB&W/resuspend50ul2xB&W',output_kind=K.SELECTION)
    bound=g.product('junction_bound','SourceDNA-nucleotide-biotinassociatedC1complexespluspossiblebackground',K.MOLECULAR,state=x.state);no=g.product('junction_unbound','Sourceexcludedunboundcapturefraction',K.WASTE)
    g.react('capture_junction','Capture sheared contact DNA through its nucleotide biotin',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,no),source=MAIN_SOURCE+'; corrected supplement p. 43');g.discard(no,'Sourcephysicalboundfractionselection,notperfectjunctionclassification.')
    detergent_washed = cleanup(g, 'wash_junction_bw', bound,
                                'Retain the C1 beads through the B&W/Triton wash',
                                state=bound.state)
    x = cleanup(g, 'wash_junction', detergent_washed,
                'Retain the same C1 beads through the Tris wash before ligation',
                state=detergent_washed.state)
    adapter = g.input("adapter", "Illumina paired-end adapters (inferred standard PE adapter), "
                      "3 µM in the ligation suspension", K.ADAPTER, state=pe_adapter_scene(),
                      inferred=True, source=PE_REFERENCE)
    ligation_source = "Kalhor et al. Supplementary Methods, pp. 43–44"
    ligase = g.input("adapter_ligase", "Enzymatics T4 DNA ligase", K.CATALYST,
                      source=ligation_source)
    ligation_buffer = g.input("adapter_ligation_buffer", "Enzymatics 1× rapid ligation buffer",
                               K.CONDITION, source=ligation_source)
    insert = x.state.strands['top'].segs[:-1]
    bead_contacts = pe_ligated_scene(
        insert, 'INFERRED — bead-bound TCC fragment with standard Illumina PE adapter arms')
    original_top = x.state.strands['top']
    original_bottom = x.state.strands['bottom']
    bead_contacts.strand('possible original top', original_top.segs,
                         label='Possible unligated fragment left on the C1 beads',
                         mod5=original_top.mod5)
    bead_contacts.anneal(
        'possible original bottom', original_bottom.segs, to='possible original top',
        pair=(original_bottom.segs[-2].name, original_top.segs[0].name),
        unpaired=tuple(part.name for part in original_bottom.segs if part.is_role_token()),
        mod5=original_bottom.mod5)
    bead_contacts.overhang('possible original top', original_top.segs[-1].name,
                           polarity='3-prime', owner='substrate', text='3′ dA')
    bead_contacts.overhang('possible original bottom', original_bottom.segs[-1].name,
                           polarity='3-prime', owner='substrate', text='3′ dA')
    bead_contacts.note('possible original top', 'Fragments that do not ligate keep both 3′ dA '
                       'overhangs on the beads. They lack the adapter arms used by the PCR.')
    ligated = g.product("adapter_product", "C1-bound contact DNA with PE adapters",
                        K.MOLECULAR, state=bead_contacts, inferred=True)
    g.react("adapter_ligate", "Ligate Illumina PE adapters to the bead-bound dA-tailed DNA",
            S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (ligation_buffer, R.CONDITION)), (ligated,), source=ligation_source,
            geometry=AdapterLigationGeometry.known(
                "cohesive", x.state, adapter.state,
                statement="INFERRED — Supplementary Methods pp. 43–44 give the bead-bound 3′ dA "
                          "fragment and name Illumina paired-end adapters. The standard PE "
                          "adapter carries a single 3′ dT on its Read 1 strand and a "
                          "5′-phosphorylated partner strand (" + PE_REFERENCE + ")."))
    quenched = op(g, "stop_adapter", ligated, "Quench the same ligation mixture before the bead washes", S.QUENCHING,
                  reagent="6 µL of 0.5 M EDTA", state=bead_contacts)
    x = quenched
    for key, buffer in (("bw", "1× B&W"), ("te", "TE")):
        for repeat in (1, 2):
            x = cleanup(g, f"wash_adapter_{key}_{repeat}", x,
                        f"Wash the ligated C1 beads with {buffer} (pass {repeat})",
                        state=bead_contacts)
    water = g.input("pcr_resuspension_water", "30 µL water for bead resuspension", K.CONDITION)
    resuspended = g.product("resuspended_pcr_beads", "Washed C1 beads resuspended in water",
                            K.MOLECULAR,state=bead_contacts)
    g.react("resuspend_pcr_beads", "Resuspend the washed C1 beads in water", S.GENERIC,
            ((x,R.TEMPLATE),(water,R.CONDITION)),(resuspended,),changes_molecule=False)
    x = resuspended
    chosen = g.product("pcr_input", "20 µL bead suspension for preparative PCR",
                       K.MOLECULAR, state=bead_contacts)
    rest = g.product("bead_remainder", "Remaining 10 µL bead suspension",
                     K.MOLECULAR, state=bead_contacts)
    g.react("allocate_pcr", "Allocate part of the bead suspension to preparative PCR", S.SPLIT,
            ((x, R.TEMPLATE),), (chosen, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             "Optional pilot and later fate are unassigned."))
    x, selected_copy = preparative_pcr(g, chosen, insert)
    g.declare_reviewed_scope((
        'c1', 'prepare_c1_condition', 'prepare_c1', 'capture_junction', 'wash_junction_bw_condition',
        'wash_junction_bw', 'wash_junction_condition', 'wash_junction',
        'adapter', 'adapter_ligase', 'adapter_ligation_buffer', 'adapter_ligate',
        'stop_adapter_stock', 'stop_adapter', 'wash_adapter_bw_1_condition', 'wash_adapter_bw_1',
        'wash_adapter_bw_2_condition', 'wash_adapter_bw_2', 'wash_adapter_te_1_condition',
        'wash_adapter_te_1', 'wash_adapter_te_2_condition', 'wash_adapter_te_2',
        'pcr_resuspension_water', 'resuspend_pcr_beads', 'allocate_pcr',
        'pcr_f', 'pcr_r', 'pcr_enzyme', 'pcr_program', 'pcr',
    ), 'Corrected TCC supplementary protocol, pp. 43–44, C1 capture, named ligation stocks '
       'and the preparative PCR. Primer and adapter roles only.')
    run_source = 'Corrected published TCC Supplementary Information, pp. 44–45'
    matrix = g.input('preparative_gel', '2% low-range agarose gel',
                     K.SELECTION, source=run_source)
    separated = g.product('separated_library_gel', 'Library separated in preparative agarose',
                          K.MOLECULAR, state=x.state)
    g.react('separate_library_gel', 'Separate the PCR library by agarose electrophoresis',
            S.GENERIC, ((x, R.TEMPLATE), (matrix, R.SELECTION)), (separated,),
            changes_molecule=False, source=run_source)
    stain = g.input('gel_stain', 'SYBR Safe', K.CONDITION, source=run_source)
    stained = g.product('stained_library_gel', 'Stained preparative library gel',
                        K.MOLECULAR, state=separated.state)
    g.react('stain_library_gel', 'Stain the gel after electrophoresis',
            S.GENERIC, ((separated, R.TEMPLATE), (stain, R.CONDITION)), (stained,),
            changes_molecule=False, source=run_source)
    imager = g.input('gel_imager', 'Bio-Rad Gel Doc 1000', K.CONDITION, source=run_source)
    inspected = g.product('inspected_library_gel', 'Inspected sample gel before band excision',
                          K.MOLECULAR, state=stained.state)
    band_location = g.product('library_band_location', 'Observed 350–550 bp band region',
                              K.SELECTION)
    g.react('locate_library_band', 'Locate the target band region on the stained gel',
            S.GENERIC, ((stained, R.TEMPLATE), (imager, R.CONDITION)),
            (inspected, band_location), changes_molecule=False, source=run_source)
    excised = g.product('excised_library_band', 'Excised 350–550 bp TCC band',
                        K.MOLECULAR, state=selected_copy)
    rest = g.product('unselected_gel', 'Gel outside selected size interval', K.WASTE)
    g.react('select_library_band', 'Excise the target region of the stained TCC gel',
            S.SELECTION, ((inspected, R.TEMPLATE), (band_location, R.SELECTION)), (excised, rest),
            changes_molecule=False, source=run_source)
    g.discard(rest, 'Gel regions left outside the extracted band.')
    g.declare_reviewed_scope(
        (matrix.id, 'separate_library_gel', stain.id, 'stain_library_gel', imager.id,
         'locate_library_band', 'select_library_band'),
        run_source)
    x = cleanup(g, 'gel', excised, 'Extract the excised TCC band with QIAgel and elute in EB',
                state=excised.state)
    g.declare_reviewed_scope(('gel_condition', 'gel'), run_source)
    keep = g.product('library_qpcr_retained', 'Size-selected production stock', K.LIBRARY, state=x.state)
    aliquot = g.product('library_qpcr_assay', 'Separate library aliquot for quantification', K.QC)
    g.react('library_qpcr', 'Allocate a separate library aliquot for quantification', S.SPLIT,
            ((x, R.TEMPLATE),), (keep, aliquot), changes_molecule=False, source=run_source)
    measurement_source = run_source + '; Quail et al. 2008, Quantitative PCR'
    method = g.input('quantification_method', 'Real-time quantification of amplifiable library',
                     K.CONDITION, source=measurement_source)
    measured = g.product('library_concentration', 'Amplifiable library concentration estimate', K.CONDITION)
    spent = g.product('library_qpcr_spent', 'Analyzed library aliquot', K.QC)
    g.react('quantify_library', 'Measure amplifiable library concentration by real-time PCR',
            S.GENERIC, ((aliquot, R.TEMPLATE), (method, R.CONDITION)), (spent, measured),
            changes_molecule=False, source=measurement_source,
            reason='Analytical readout only; complete assay orders and local PCR geometry remain unresolved.')
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'Separate analytical material.'))
    assay_view = Scene()
    assay_view.strand('c_qPCR', (Segment('c_qPCR_v2.1', il.P5[:24]),))
    assay_view.strand('PE_qPCR', (Segment('PE_qPCR_v2.2', il.P7 + 'C'),))
    assay_view.strand('DLP', (Segment('DLP', il.TRUSEQ_READ1[-24:]),),
                      mod5='6FAM', mod3='TAMRA')
    g.annotate(DetailView(
        'quantify_library', 'Quail Supplementary Protocol 11 assay oligos',
        'The corrected TCC supplement delegates the analytical quantification to Quail et al. '
        'The primer and probe orders refer to that assay. The occupied contacts in the TCC '
        'library and the retained production stock’s preparation primers remain open.',
        assay_view,
    ))
    sequencer = g.input('ga2x', 'Illumina Genome Analyzer IIx with paired-end module',
                         K.CONDITION, source=run_source)
    lib = g.product('library', 'Size-selected TCC library submitted for paired acquisition',
                    K.LIBRARY, state=keep.state)
    g.react('library_identity', 'Submit the quantified library to the GAIIx', S.GENERIC,
            ((keep, R.TEMPLATE), (measured, R.CONDITION), (sequencer, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('library_qpcr', sequencer.id, 'library_identity', lib.id), run_source)
    g.declare_reviewed_scope((method.id, 'quantify_library'), measurement_source)
    g.sequence(lib, SequencingPlan(
        library=pe_library(insert), primers=SEQ_PRIMERS,
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 40, 'Read 2': 40},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=(HINDIII_DEPOSIT,),
        limitation='The corrected supplement reports paired-end 40-base acquisition. '
                   'The matched GM12878 HindIII archive also records fixed 40-base mates. '
                   'It labels the instrument Genome Analyzer II, and the supplement names '
                   'Genome Analyzer IIx. The PE Read 1 and Read 2 primer sites are inferred from the '
                   'standard Illumina PE adapter; the non-indexed PE adapter carries no index read.'))
    g.add_source_item(SourceItem('pending','Historical Illumina kit identity, exact HindIII-route TCC primer/adapter selection and sequencing geometry','The version of record confirms GM12878 TCC, the nucleotide-marked HindIII path and paired sequencing. The corrected supplementary recipe governs the selected route. Actual historical library stocks and occupied end configurations remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'library',
        'Reviewed 2026-12-20: corrected SI pp. 43–45 name unmodified Illumina paired-end '
        'adapters, Illumina PE primers and a GAIIx paired-end run. Under the 2026-12-20 '
        'standard-vendor-chemistry rule the PE adapter, PE PCR Primers 1.0/2.0 and PE read '
        'primers are drawn inferred from ' + PE_REFERENCE + '; no exact kit revision is needed.'))
    return g
PAGE_FILE = 'tcc.html'


READ_USE_TEXT = ('Genomic sequence from one side of the TCC contact. Bases after the midpoint '
                 'of a detected AAGCTAGCTT junction are trimmed; each mate is mapped '
                 'independently and pairs with two unambiguous positions become contacts.')


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    plan = graph.sequencing['library']
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return assemble_page(graph, (
        head('TCC'), f'<main class="wrap"{complete}><h1>TCC</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        info('Tethered conformation capture (Kalhor et al. 2012) biotinylates chromatin proteins, '
             'tethers HindIII-digested chromatin to streptavidin beads, marks the cut ends with '
             'biotin-dC during fill-in, and joins nearby ends on the beads. After shearing, '
             'only junction-marked DNA is captured for an Illumina paired-end library. '
             'The graph follows the corrected July 2012 GM12878 HindIII recipe.'),
        info('INFERRED — the supplement names Illumina paired-end adapters and PE PCR primers '
             'without printing them. The adapter, PCR primer and sequencing primer sequences are '
             'the standard Illumina PE orders (' + PE_REFERENCE + ').'),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From the tethered HindIII junction to the sequencing library</h2>',
        protocol_graph_panels(graph, private_preview=not graph.publishable,
                              first_view=(('library', 'a0_wash_fill_kept'),),
                              collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            'library',
            note='INFERRED — selected HindIII TCC library with standard Illumina PE ends. '
                 'Read 1 and Read 2 each start in the genomic DNA next to an adapter arm.',
            caption='INFERRED — TCC library and PE sequencing primers',
            reads=tuple(SourceRead(role, plan.read_lengths[role], READ_USE_TEXT, 'include')
                        for role in plan.acquired_roles)),
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();a=MarkedStrand('AGCT',(2,),(0,));kept,debris=a.selected_3prime_resection(2)
    c('selectedExoIIIretainsphysicalDNAinventory',kept.sequence+debris.sequence,a.sequence)
    c('biotinreleasedontoDNAremnantnoterased',(kept.biotin_c,debris.biotin_c),((),(0,)))
    c('PSbondretained5primetoG',kept.ps_bonds,(0,))
    try:a.selected_3prime_resection(1);bad=False
    except ValueError:bad=True
    c('resectioncannotcrosssourcePSbarrier',bad,True)
    c('proteinIPBdoesnotbecomeDNA-biotin',ProteinBiotin('protein',('cys1',)).proteolysis_inventory()['dna_biotin_from_protein'],())
    g=protocol_graph();c('allfiveparallelaliquotsphysicallypooled',len(g.steps['pool_five'].inputs),5)
    c('ExoIIIdebrisreachesshearingbeforecleanup',g.steps['shear'].inputs[0].material,'stop_exo_product')
    c('twoindependentbeadpreparationsretainphysicalwashes','prepare_t1' in g.steps and 'prepare_c1' in g.steps,True)
    c('prepPCRdoesnotconsumeentirebeadstock',{i.material for i in g.steps['pcr'].inputs if i.role==R.TEMPLATE},{'pcr_input'})
    c('Band excision consumes the inspected gel and its visualization result',
      tuple(port.material for port in g.steps['select_library_band'].inputs),
      ('inspected_library_gel', 'library_band_location'))
    library = g.materials['library'].state
    before_pcr = g.materials['pcr_input'].state.strands['top'].segs
    c('The same selected genomic interval reaches the sequenced PCR copy',
      tuple(library.strands['top'].segs[1:-1]), tuple(before_pcr))
    c('The selected band keeps the filled HindIII junction in the PCR copy',
      ''.join(s.top for s in library.strands['top'].segs if 'filled end' in s.name), 'AAGCTAGCTT')
    separate = g.materials['a0_wash_fill_kept'].state.strands
    c('Separate filled blunt ends supply the two halves of the selected junction',
      (separate['left top'].segs[-1].top + separate['right top'].segs[0].top,
       separate['left bottom'].partner, separate['right bottom'].partner),
      ('AAGCTAGCTT', 'left top', 'right top'))
    c('Original template carryover is represented separately before band selection',
      (g.materials['pcr_product'].state.strands['original template'].partner,
       'original template' in library.strands), (None, False))
    archive = sources_root() / Path(__file__).resolve().parents[1].name / 'sra-SRX030110-full.xml'
    if archive.is_file():
        record = ET.parse(archive)
        c('Archive identifies the GM12878 tethered HindIII preparation and platform',
          (record.findtext('.//EXPERIMENT/TITLE'), record.findtext('.//SAMPLE/TITLE').split()[0],
           record.findtext('.//INSTRUMENT_MODEL')),
          ('Tethered HindIII Catalogue (TCC-HindIII)', 'GM12878', 'Illumina Genome Analyzer II'))
        runs = record.findall('.//RUN')
        c('Matched archive runs have two fixed 40-base reads',
          (len(runs), {tuple((read.get('average'), read.get('stdev')) for read in run.findall('.//Statistics/Read'))
                       for run in runs}), (4, {(('40', '0'), ('40', '0'))}))
    else:
        c.skip('Matched HindIII archive metadata', 'External source absent')
    first, second = historical_pe_copying()
    c("historical PE2 copies from the adapter and junction dA",
      first.template.top()[first.site()[0]:first.site()[1]], "A" + PE_LIGATED_ARM)
    c("historical PE1 copies from the PE2 product",
      second.product().top().startswith(il.TRUSEQ_P5_FULL), True)
    c('Standard Illumina PE chemistry discharges the reviewed source hold', g.publication_problems(), [])
    c.report()
if __name__=='__main__':selftest()
