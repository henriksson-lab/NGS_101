"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
import illumina as il
from protocol_graph import DetailView,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from endprep import blunt_duplex_scene, dA_tailed_scene, repair_and_dA_tail
from restriction import Digest, RestrictionEnzyme


def hindiii_contact():
    digest = Digest(RestrictionEnzyme("HindIII", "AAGCTT", 1, 5), "X" * 12, "X" * 12)
    filled = digest.fill_in(biotin_base="C")
    split = digest.enzyme.bottom_cut
    view = Scene.duplex([
        Segment("left genomic interval", digest.left_flank, placeholder=True),
        Segment("left filled end", filled.junction[:split], inferred=True),
        Segment("right filled end", filled.junction[split:], inferred=True),
        Segment("right genomic interval", digest.right_flank, placeholder=True),
    ], label="Representative filled HindIII contact")
    return mark_hindiii_junction(view)


def mark_hindiii_junction(view):
    view.junction("top", "left filled end", "right filled end", "Proximity ligation")
    view.junction("bottom", "left filled end'", "right filled end'", "Proximity ligation")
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
PE_LIGATED_ARM = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"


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


def preparative_pcr(g, template):
    f = g.input("pcr_f", "Illumina paired-end PCR primer, forward species", K.OLIGO)
    r = g.input("pcr_r", "Illumina paired-end PCR primer, reverse species", K.OLIGO)
    enzyme = g.input("pcr_enzyme", "Platinum Pfx with dNTPs and MgSO4", K.CATALYST)
    out = g.product("pcr_product", "PCR copies and template/reagent carryover", K.MOLECULAR)
    geometry = PCRGeometry.unavailable(
        template.state,
        reason="The corrected Methods assign the washed C1 bead suspension and both Illumina PE "
               "primers but leave the stock revision and occupied sites unassigned. The separate "
               "candidate models a vendor-reference strand and its daughter, from " + PE_REFERENCE + ".")
    g.react("pcr", "Platinum Pfx amplification with both Illumina PE primers (printed 15-cycle profile)",
            S.PCR, ((template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (enzyme, R.CATALYST)), (out,), geometry=geometry)
    return out


MAIN_SOURCE = 'Kalhor et al. 2012, version of record, Figure 1 and Online Methods, TCC'
SOURCE = ('Kalhor et al. 2012, doi:10.1038/nbt.2057; version-of-record Figure 1 and Online Methods, '
          'TCC. Corrected July 3 2012 supplementary Methods pp. 38–45 govern the detailed HindIII recipe.')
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
    aliquots=[]
    for i in range(5):aliquots.append(g.product('aliquot_'+str(i),'Sourceoneoffiveequaldialyzedaliquots,approximately500uleach',K.MOLECULAR))
    g.react('five_aliquots','Sourcefiveseparateequalaliquotsforparallelhandling',S.SPLIT,((x,R.TEMPLATE),),tuple(aliquots))
    t1=g.input('t1_stock','Source400ulMyOneT1physicalbeadstock',K.MOLECULAR);t1=cleanup(g,'prepare_t1',t1,'SourceT1stockthreePBSTwashesthenresuspend2mlbeforealiquotallocation')
    bead_parts=[g.product('t1_part_'+str(i),'Source400ulonefifthofwashed2mlT1suspension',K.MOLECULAR) for i in range(5)]
    g.react('allocate_t1','SourcefivealiquotsofpreviouslywashedT1suspension',S.SPLIT,((t1,R.TEMPLATE),),tuple(bead_parts))
    recovered=[]
    filled_end = blunt_duplex_scene(
        Construct([Segment("Selected filled HindIII fragment", "X" * 16, placeholder=True,
                           note="Representative interval; genomic length and sequence unassigned")]),
        label="Selected blunt tethered DNA after fill-in",
    )
    filled_end.note("top", "The supplement reports biotin-dC and an adjacent phosphorothioate bond. "
                    "The individual modified termini in the preparation remain unassigned.")
    for i,a in enumerate(aliquots):
        k='a'+str(i)+'_';beads=bead_parts[i]
        z=bind(g,k+'tether',a,beads,'Sourceproteinbiotin-streptavidintether30minRT;unboundchromatinstillintube')
        blocker=g.input(k+'blocker','SourceIPBneutralizedequimolar2-mercaptoethanol;5ulperaliquot',K.MOLECULAR);z=bind(g,k+'block',z,blocker,'Source15minRTblocksremainingbeadbiotinsitesbeforeDNA-biotinfill')
        z=cleanup(g,k+'wash_tether',z,'SourceTPBS/washbufferphysicalremovalofunboundchromatin/reagents')
        z=op(g,k+'fill',z,'SourceKlenowRT40minbluntfillusingdATP/dTTP/dGTPalphaS/Biotin14dCTP',S.EXTENSION,reagent='SourceKlenow/SpdGTPalphaS/Biotin14dCTP;selectednewDNAmarkpositionsunassembled',catalyst=True,product='SelectedDNAcopieswithPSbond5primetoGandbiotinC3primetoPSplusoriginalDNA/uncopiedends/nucleotides/beads/proteins',state=filled_end)
        z=op(g,k+'stop_fill',z,'SourceEDTAquench',S.QUENCHING,reagent='SourceEDTA',state=z.state)
        z=cleanup(g,k+'wash_fill',z,'Sourcetwowashes/resuspend500ul/transfernew15mltube',state=z.state)
        lig = g.input(k+'ligase', 'Source T4 DNA ligase and ligation mix', K.CATALYST)
        out = g.product(k+'ligated', 'Bead-tethered contact mixture', K.MOLECULAR,
                        state=hindiii_contact(), inferred=True)
        g.react(k+'ligate', 'INFERRED contact — blunt ligation of tethered fragments',
                S.PROXIMITY_LIGATION, ((z,R.TEMPLATE),(lig,R.CATALYST)), (out,))
        z=op(g,k+'stop_lig',out,'SourceEDTAstopsbeforemagnetcollection',S.QUENCHING,reagent='SourceEDTA;preventsnewligationduringcollection',state=out.state);z=cleanup(g,k+'aspirate',z,'Sourceaspiratesupernatantafterligationquench',state=z.state)
        z = op(g, k+'pk', z, 'Digest with proteinase K overnight at 65 °C',
               S.DEPROTEINIZATION, reagent='Proteinase K in SDS extraction buffer',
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
    adapter_view = scene("Historical Illumina PE adapter stock; native strands unassigned")
    adapter = g.input("adapter", "Historical Illumina paired-end adapters, 3 µM in the ligation suspension",
                      K.ADAPTER, state=adapter_view)
    reference = deepcopy(x.state)
    donor_tip = Segment("Conditional paired-end adapter tip", "T", inferred=True)
    reference.anneal("compatible adapter end", [donor_tip], to="top",
                     pair=(donor_tip.name, "top 3-prime dA"),
                     label="Conditional 3′ dT donor for the retained bead-bound DNA")
    reference.ligation_end("compatible adapter end", donor_tip.name, kind="cohesive",
                           polarity="3-prime", owner="adapter")
    ligation_source = "Kalhor et al. Supplementary Methods, pp. 43–44"
    ligase = g.input("adapter_ligase", "Enzymatics T4 DNA ligase", K.CATALYST,
                      source=ligation_source)
    ligation_buffer = g.input("adapter_ligation_buffer", "Enzymatics 1× rapid ligation buffer",
                               K.CONDITION, source=ligation_source)
    top = x.state.strands['top'].segs[:-1]
    opposite = x.state.strands['bottom'].segs[:-1]
    adapter_region = Segment("Adapter-bearing interval", "[strand and seal unassigned]", placeholder=True)
    bead_contacts = Scene()
    bead_contacts.strand('top', [*top, adapter_region],
                        label='Selected bead-bound adapter-bearing class')
    bead_contacts.anneal('opposite', opposite, to='top',
                         pair=(opposite[-1].name, top[0].name),
                         label='Paired genomic interval; ends unassigned')
    bead_contacts.note('top', 'One adapter region is indicated. Native adapter bodies, occupied ends and sealed junctions remain open.')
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
    bead_contacts.note('possible original top', 'Both original 3′ dA overhangs remain possible '
                       'on bead-bound fragments that do not ligate. The source does not assign their recovery.')
    reaction_mix = deepcopy(bead_contacts)
    reaction_mix.strand("liquid", [Segment("Liquid fraction",
                        "[Ligation buffer and possible free adapter]", placeholder=True)])
    ligated = g.product("adapter_product", "C1-bound contact DNA in the ligation mixture",
                        K.MOLECULAR, state=reaction_mix)
    g.react("adapter_ligate", "Ligate adapters on C1 beads", S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (ligation_buffer, R.CONDITION)), (ligated,), source=ligation_source,
            geometry=AdapterLigationGeometry.unavailable(
                "Supplementary Methods pp. 43–44 identify the retained bead-bound fragment "
                "with 3′ dA ends and name an Illumina paired-end adapter. A 3′ dT candidate "
                "pairs to that source-defined end. Native adapter stock and occupied seals "
                "remain unassigned.",
                x.state, adapter.state))
    g.annotate(DetailView("adapter_ligate", "INFERRED — conditional donor on the retained TCC fragment",
                          "The candidate 3′ dT illustrates pairing to a source-defined overhang. "
                          "The Illumina stock order and any sealed junction remain open.",
                          state=reference))
    quenched = op(g, "stop_adapter", ligated, "Quench the same ligation mixture before the bead washes", S.QUENCHING,
                  reagent="6 µL of 0.5 M EDTA", state=reaction_mix)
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
    g.react("allocate_pcr", "Allocate 20 µL of the 30 µL bead suspension to PCR", S.SPLIT,
            ((x, R.TEMPLATE),), (chosen, rest))
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             "Optional pilot and later fate are unassigned."))
    x = preparative_pcr(g, chosen)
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
                        K.MOLECULAR, state=x.state)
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
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 40, 'Read 2': 40},
        read_uses={role: 'Trim beyond any detected ligation-junction midpoint and align each '
                         'mate independently before grouping both positions into a contact.'
                   for role in ('Read 1', 'Read 2')},
        limitation='The corrected supplement reports paired-end 40-base acquisition. '
                   'Exact GAIIx read-primer footprints and any index acquisition remain open.'))
    g.add_source_item(SourceItem('pending','Historical Illumina kit identity, exact HindIII-route TCC primer/adapter selection and sequencing geometry','The version of record confirms GM12878 TCC, the nucleotide-marked HindIII path and paired sequencing. The corrected supplementary recipe governs the selected route. Actual historical library stocks and occupied end configurations remain open.'))
    return g
PAGE_FILE = 'tcc.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    return '\n'.join((
        head('TCC'), '<main class="wrap"><h1>TCC</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        info('Private schematic. ' + 'This depicts the tethered HindIII path for human chromatin. The inferred filled contact and late library views are regional. Exact native junction populations and study PCR stocks remain open.'),
        '<h2>Sequencing readout</h2>',
        read_spec_table(
            (read_spec(role, plan.read_lengths[role], plan.read_uses[role], 'include')
             for role in plan.acquired_roles),
            'Illumina GAIIx, paired 40-base reads. Exact run-primer footprints and '
            'any index acquisition remain open.',
        ),
        '<h2>Library preparation</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def selftest():
    from checks import Check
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
    first, second = historical_pe_copying()
    c("historical PE2 copies from the adapter and junction dA",
      first.template.top()[first.site()[0]:first.site()[1]], "A" + PE_LIGATED_ARM)
    c("historical PE1 copies from the PE2 product",
      second.product().top().startswith(il.TRUSEQ_P5_FULL), True)
    c('sourcegeometrylimitsremainprivate',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
