"""Source-qualified Chem-seq page; historical library finishing remains unassembled."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,SourceCoverage
from chemdraw import Construct, Scene, Segment, complement_segments
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from illumina import TRUSEQ_READ1
from pcr import PCRGeometry
from protocol_model import role
AUTHORITY='AssociatedAMPMC4189815/NIHMS616754 titledGenome-wide determination of drug localization, Methods114–120/Results60–64/actualFig1PDFp14; publishedSI5actualp3ligandscheme. FinalpublishedmainGenome-wide localization of small molecules fullbodyunread, nofullversionequivalence. Source-qualifiedJQ1routesonly.'
LIBRARY_SOURCE = ("Marson et al. 2008 Experimental Procedures, ChIP-seq; "
                  "Illumina Adapter Sequences 1000000002694 v00, Legacy Genomic DNA")
READ1_INTERVAL = Segment("Solexa genomic DNA adapter Read 1 interval", TRUSEQ_READ1, inferred=True)
PROBE={'source_name':'bio-JQ1(S)','ligand_class':'active-enantiomerBETbromodomainligand','capture_handle':'biotin','probe_covalent_linkage':'sourcePEG-linkedamideclass','probe_target_binding':'sourceaffinity/noncovalentclass','not_an_identifier':'NoDNAbarcode, UMI orgenomicsequenceencodedbybiotin','full_atommap':'unassembled'}
IN_VIVO={'cells_per_sample':200000000,'probe_uM':5,'formaldehyde_percent':1,'minutes':20,'simultaneous':True}
IN_VITRO={'formaldehyde_percent':1,'fix_minutes':20,'probe_on_beads_uM':200,'bead_loading_hours':6,'bead_loading_washes':4}
RECOVERY={'elution_SDS_percent':10,'elution_C':65,'elution_minutes':15,'crosslink_reversal':'overnight65C'}

class Trace:
    def __init__(self,g,x):self.g=g;self.x=x
    def inp(self,key,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.inp(key,label,K.CATALYST,R.CATALYST)
    def op(self,key,label,ports=(),kind=S.MAGIC,product=None,chemical_state=None):
        y=self.g.product(key+'_product',product or 'Sourcepreparation; wholeoccupiedmolecules/yields/atommaps/offproductsunassembled',K.MOLECULAR,**({'chemical_state':chemical_state}if chemical_state else{}))
        kw={'reason':'Sourcepositiveoperation; fulloccupiedsubstrates/products/atommaps/conversionunassembled, notsourceabsence.'}if kind==S.MAGIC else({'changes_molecule':False}if kind==S.GENERIC else{})
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(ports),(y,),**kw);self.x=y
    def cleanup(self,key,label,ports=()):
        y=self.g.product(key+'_kept','Actualretainedsourcefraction; exactrecovery/carryoverunassigned',K.MOLECULAR);w=self.g.product(key+'_excluded','Actualexcludedsourceworkupfraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),)+tuple(ports)+(self.inp(key+'_conditions',label),),(y,w));self.g.discard(w,'Actualsourceexcludedworkupfraction; noquantitativepurityclaim');self.x=y
    def allocation(self,key,label):
        a=self.g.product(key+'_selected','ActualsourceDNAcontributionforsequencing; amountunassigned',K.MOLECULAR);r=self.g.product(key+'_remainder','UntransferredsourceDNAstock; amount/fateunassigned',K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(a,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'No inventedstockquantityorconsumptionofentireeluate'));self.x=a


# Explicitly reviewed source inventory: fixed target groups, NOT derived from graph keys.
REVIEWED_COMMON = ('cells', 'bio_jq1', 'quench', 'tris_quench', 'quench_conditions', 'cell_pellet', 'cell_pellet_conditions', 'pellet_wash', 'pellet_wash_conditions', 'cell_lysis', 'cell_lysis_conditions', 'nuclei', 'nuclei_conditions', 'sonication', 'sonication_conditions', 'clarification', 'clarify_conditions', 't1_beads', 'bead_bsa', 'bead_preparation_conditions', 'prepare_beads', 'capture', 'elute', 'elution_conditions', 'reverse_crosslinks', 'reverse_conditions', 'rnase', 'rnase_enzyme', 'pk', 'proteinase_k', 'sequencing_allocation', 'ngs_finishing_inventory', 'ngs_finishing', 'library_forward', 'library_reverse', 'library_polymerase', 'library_pcr', 'library')
REVIEWED_IN_VIVO = ('drug_fix', 'fa', 'drug_fix_conditions')
REVIEWED_IN_VITRO = ('fix', 'fa', 'fix_conditions', 'bead_loading_wash', 'loading_wash_bsa', 'loading_wash_conditions')
def reviewed_inventory(g, route):
    g.declare_reviewed_scope(REVIEWED_COMMON, 'AssociatedAMPMC4189815Methods114–116 JQ1capture/recovery and namedpreparedligand; publishedSI5p3 supportsbio-JQ1componentclass. The cited sequencing method identifies the Solexa genomic DNA family. Exact stock and first-copy geometry remain open.')
    g.declare_reviewed_scope(REVIEWED_IN_VIVO if route=='in_vivo' else REVIEWED_IN_VITRO, 'AssociatedAMMethods114 versus116 independently reviewed selectedroute: simultaneouscellprobe/fix versusfixedchromatin/preloadedwashedbeads; recipes notmerged.')
    g.cover_source_item(SourceCoverage('source_version','modelled','library'))
    g.cover_source_item(SourceCoverage('molecular_relations','modelled','capture'))
    g.cover_source_item(SourceCoverage('finishing_scope','modelled','ngs_finishing'))

def protocol_graph():return preparation_graph('in_vivo')

def preparation_graph(route='in_vivo'):
    if route not in ('in_vivo','in_vitro'):raise ValueError('Select a sourceJQ1route, notAT7519/psoralenrecipeinheritance')
    g=ProtocolGraph('Chem-seq sourcequalifiedMM1S/bio-JQ1 '+route,authority=AUTHORITY,representation='published_instance')
    cells=g.input('cells','ActualsourceexponentiallygrowingMM1.S cells; in-vivo2x10^8/sample, upstreamcultureoutsidegraph',K.BIOLOGICAL,primary=True);b=Trace(g,cells)
    g.add_source_item(SourceItem('source_version','PublishedfinaltitleGenome-wide localization of small molecules; actualassociatedAMtitleGenome-wide determination of drug localization.','FinalmainPDFreturnedHTML. RecipequalifiedtoAMMethods; publishedSIligandsynthesisreadasnamedcomponentauthority, no fullfinal/AMequivalence orpublicationerrorclaim.'))
    g.add_source_item(SourceItem('molecular_relations','Bio-JQ1hascovalentPEG-linkedbiotin; BETbindingretrieveschromatinassociatedviaprotein/DNAformaldehydefixation; streptavidincaptureisaffinity.','Drug–DNAcovalentadductnotinferred; occupancy/bindingstoichiometry/crosslinkatommap andallwholeDNAfragmentsunassembled. No perfectcompound-specificcapture.'))
    g.add_source_item(SourceItem('finishing_scope','Manuscript Methods references 34 for DNA purification and 33 for sequencing.','Reference 33 describes modified Solexa genomic DNA preparation and linker-mediated PCR. The inferred common adapter interval is rendered in the library.'))
    probe=g.input('bio_jq1','Actualsourcepreparedbio-JQ1(S) contribution; synthesisoutsidecapturegraph',K.MOLECULAR,chemical_state=PROBE.copy())
    if route=='in_vivo':
        b.op('drug_fix','AMsource5uMbio-JQ1AND1percentFA20minSIMULTANEOUSLY',ports=((probe,R.STRUCTURAL),b.inp('fa','Actual1percentformaldehyde',K.MOLECULAR,R.STRUCTURAL),b.inp('drug_fix_conditions','Actualcellmedium20minprogramme')),kind=S.CROSS_LINKING,product='Sourcecell/ligand/protein/chromatinfixationclasses; occupiedcomplexesandunreactedmaterialunassembled',chemical_state={'probe':PROBE.copy(),'protein_DNA':'Sourceformaldehyde-crosslinkedclasses','drug_target':'Noncovalentaffinityclass, notdrugDNAbond'})
    else:b.op('fix','AMsourceuntreatedcells1percentFA20min',ports=(b.inp('fa','Actual1percentformaldehyde',K.MOLECULAR,R.STRUCTURAL),b.inp('fix_conditions','Actualsource20minmediumfixation')),kind=S.CROSS_LINKING,product='Sourcefixedcell/chromatinclassesbeforeex-vivoprobeaddition; noinvivoprobeaddition')
    b.op('quench','AMsourceTRISpH7.5final300mM',ports=(b.inp('tris_quench','ActualTRISchemicalquenchcontribution',K.MOLECULAR,R.STRUCTURAL),b.inp('quench_conditions','Actualfinal300mMTRISpH7.5')),kind=S.QUENCHING)
    b.cleanup('cell_pellet', 'Harvest cells and retain the pellet after centrifugation')
    b.cleanup('pellet_wash', 'Wash the retained cell pellet three times with PBS')
    b.op('cell_lysis','AMsourceHEPES7.5/140mMNaCl/EDTA/glycerol/NP40/Triton/PIC',ports=(b.inp('cell_lysis_conditions','Actualsourcecelllysisbuffer'),),kind=S.EXTRACTION)
    b.cleanup('nuclei','Sourceactualretainednuclei/washonceTris8/200mMNaCl/EDTA/EGTA/PIC')
    b.op('sonication','AMsource18W/10x30sice/30sintervals',ports=(b.inp('sonication_conditions','ActualHEPES7.5/140mMNaCl/EDTA/EGTA/1percentTriton/.1percentdeoxycholate/.1percentSDS/PIC'),),kind=S.FRAGMENTATION,product='Sourceshearedfixedchromatin/nucleicacidclasses; fragmentsequences/enddistributionunassembled')
    supernatant=g.product('clarified_sonicate','Actualclearednuclearsonicatesupernatant',K.MOLECULAR);pellet=g.product('clarification_pellet','Actualexcludedinsolublefraction',K.WASTE)
    g.react('clarification','Sourcecentrifugeclearedsonicate/retainsupernatant',S.CLEANUP,((b.x,R.TEMPLATE),b.inp('clarify_conditions','Sourcecentrifugationparametersunassigned')),(supernatant,pellet));g.discard(pellet,'Actualexcludedsourcefraction');b.x=supernatant
    raw=g.input('t1_beads','ActualMyOneStreptavidinT1beadpreparation; amountunassigned',K.MOLECULAR);bsa=g.input('bead_bsa','Actual0.5percentBSAmolecularproteinblocker inPBS',K.MOLECULAR)
    prepared=g.product('capture_beads','ActualsourcepreparedT1selectionbeadstock; occupiedbiotin/probe/blockingclassesunassembled',K.SELECTION,chemical_state={'support':'StreptavidinT1','BSA':'Actual0.5percentblocker','probe':PROBE.copy()if route=='in_vitro'else'Bindsbio-JQ1fromsourcechromatinpreparation, notfreshbeadloadingdose'})
    prep_ports=((raw,R.TEMPLATE),(bsa,R.STRUCTURAL),b.inp('bead_preparation_conditions','ActualPBS/0.5percentBSA sourcebeadpreparation'))+(((probe,R.STRUCTURAL),)if route=='in_vitro'else())
    if route=='in_vitro':
        loaded=g.product('probe_loaded_beads','Actual6h200uMbio-JQ1/0.5percentBSA/T1beadloadingpreparation',K.MOLECULAR)
        g.react('prepare_beads','AMsourceinvitro6h200uMprobepreloading',S.BINDING,prep_ports,(loaded,),changes_molecule=False)
        unbound=g.product('unbound_loading_probe','Actualexcludedfreeprobebeadloadingwashfractions',K.WASTE)
        g.react('bead_loading_wash','Source4xPBS/0.5percentBSAwashBEFOREchromatincapture',S.CLEANUP,((loaded,R.TEMPLATE),b.inp('loading_wash_bsa','ActualBSAproteininthe4sourcewashbuffers',K.MOLECULAR,R.STRUCTURAL),b.inp('loading_wash_conditions','ActualPBSsourcewashconditions')),(prepared,unbound));g.discard(unbound,'Actualunbounddrug/loadingwashfractionexcluded, no quantitativebindingclaim')
    else:g.react('prepare_beads','AMsourcePBS/0.5percentBSApreblock; nopreblockwashasserted',S.BINDING,prep_ports,(prepared,),changes_molecule=False)
    bound=g.product('captured_chromatin','ActualselectedT1/biotinligand/protein/chromatinheterogeneouscomplexpreparation',K.MOLECULAR,chemical_state={'biotin_streptavidin':'Affinitycaptureclass','probe_target':'NoncovalentBETbindingclass','protein_DNA':'Sourcefixedchromatinclasses','exact_occupancy':'unassembled'});unbound=g.product('unbound_chromatin','Actualexcludedunboundsonicatefraction',K.WASTE)
    g.react('capture','AMsource16to20h4Cchemicalaffinitychromatincapture',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),(prepared,R.SELECTION)),(bound,unbound));g.discard(unbound,'Sourceunboundcapturefractionexcluded, notperfectspecificity');b.x=bound
    wash_source = 'Associated PMC4189815 Methods, in vivo and in vitro JQ1 bead recovery'
    capture_washes = (
        ('capture_sonication_wash_1', 'First sonication-buffer wash', 'Sonication buffer'),
        ('capture_sonication_wash_2', 'Second sonication-buffer wash', 'Sonication buffer'),
        ('capture_high_salt_wash', 'High-salt sonication-buffer wash', 'Sonication buffer with 500 mM NaCl'),
        ('capture_licl_wash', 'LiCl wash', 'LiCl wash buffer'),
        ('capture_tris_wash', 'Final Tris–EDTA wash', 'Tris with 0.1 mM EDTA'),
    )
    for key, label, buffer in capture_washes:
        conditions = g.input(key + '_buffer', buffer, K.CONDITION)
        retained = g.product(key + '_kept', 'Bead-associated preparation after ' + label.lower(),
                             K.MOLECULAR, chemical_state=bound.chemical_state)
        excluded = g.product(key + '_excluded', 'Removed liquid from ' + label.lower(), K.WASTE)
        g.react(key, label, S.CLEANUP, ((b.x, R.TEMPLATE), (conditions, R.CONDITION)),
                (retained, excluded), source=wash_source, changes_molecule=False)
        g.discard(excluded, 'Separated wash liquid; molecular recovery remains unassigned.')
        g.declare_reviewed_scope((key, conditions.id), wash_source)
        b.x = retained
    eluate=g.product('protein_dna_eluate','Actualsourceprotein-DNAeluate; fullprobe/beadcarryoverunassembled',K.MOLECULAR);residual=g.product('residual_beads','ActualresidualT1beads/retainedmaterial',K.MOLECULAR)
    g.react('elute','AMsourceTris8/10mMEDTA/10percentSDS65C15min',S.EXTRACTION,((b.x,R.TEMPLATE),b.inp('elution_conditions','Actualsource10percentSDSnotAT7519onepercent')),(eluate,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residualbead/ligandmaterialfateunassigned'));b.x=eluate
    b.op('reverse_crosslinks','AMsourceeluateovernight65Ccrosslinkreversal',ports=(b.inp('reverse_conditions','Actualsourceovernight65C'),),kind=S.CHEMICAL_CONVERSION,product='Sourceintendedcrosslink-reversedDNA/protein/ligandclasses; exactbondchanges/completenessunassembled')
    b.op('rnase','AMsourceRNasedigestion; exactdose/subtypeunassigned',ports=(b.cat('rnase_enzyme','ActualsourceRNase'),),kind=S.DIGESTION)
    b.op('pk','AMsourceProteinaseKdigestion; doseunassigned',ports=(b.cat('proteinase_k','ActualsourceProteinaseK'),),kind=S.DEPROTEINIZATION)
    purification_source = 'Chem-seq Methods reference 34; Lee et al. 2006, Purification of DNA, steps 36–40'
    solvent = b.inp('dna_workup_supplies', 'Phenol, chloroform and isoamyl alcohol',
                    K.MOLECULAR, R.STRUCTURAL, inferred=True, source=purification_source)
    b.cleanup('dna_aqueous', 'INFERRED — extract and transfer the DNA-containing aqueous phase',
              ports=(solvent,))
    additives = b.inp('dna_precipitation_supplies', 'Salt, glycogen carrier and ethanol',
                      K.MOLECULAR, R.STRUCTURAL, inferred=True, source=purification_source)
    b.cleanup('dna_precipitation', 'INFERRED — precipitate DNA and retain the pellet',
              ports=(additives,))
    ethanol_wash = b.inp('dna_wash_ethanol', 'Ethanol wash solution',
                         inferred=True, source=purification_source)
    b.cleanup('dna_pellet_wash', 'INFERRED — wash the DNA pellet and remove the wash liquid',
              ports=(ethanol_wash,))
    resuspension = b.inp('dna_resuspension_buffer', 'Tris-HCl resuspension buffer',
                         inferred=True, source=purification_source)
    b.op('dna_resuspension', 'INFERRED — briefly dry and resuspend the washed pellet',
         ports=(resuspension,), kind=S.GENERIC, product='Resuspended purified DNA')
    g.declare_reviewed_scope(('dna_workup_supplies', 'dna_aqueous', 'dna_aqueous_conditions',
                              'dna_precipitation_supplies', 'dna_precipitation',
                              'dna_precipitation_conditions', 'dna_wash_ethanol',
                              'dna_pellet_wash', 'dna_pellet_wash_conditions',
                              'dna_resuspension_buffer', 'dna_resuspension'), purification_source)
    b.allocation('sequencing_allocation','ActualpurifiedDNAallocationforNGSlibrarypreparation; amountunassigned')
    end_reference = "Marson et al. 2008 Experimental Procedures and WO2010017518A2 §166"
    insert = Construct([Segment("Selected captured genomic fragment", "XXXX", placeholder=True)])
    repaired = g.product("repaired_precursor", "Representative blunt repaired fragment",
                         K.MOLECULAR, state=Scene.duplex(tuple(insert)), inferred=True)
    repair_enzymes = g.input("library_end_enzymes", "Solexa end-repair enzyme contribution", K.CATALYST)
    g.react("library_end_repair", "INFERRED — polish the selected captured DNA ends",
            S.END_REPAIR, ((b.x, R.TEMPLATE), (repair_enzymes, R.CATALYST)),
            (repaired,), source=end_reference)
    tail_polymerase = g.input("library_tail_polymerase", "Polymerase role for terminal dA addition",
                              K.CATALYST)
    datp = g.input("library_datp", "dATP for the single-base tail", K.MOLECULAR)
    tailed = g.product("tailed_precursor", "Representative genomic DNA with opposed 3′ dA overhangs",
                       K.MOLECULAR, inferred=True, state=dA_tailed_scene(EndPreparedDuplex(
                           insert, five_prime_phosphates=(None, None), overhang_inferred=True)))
    g.react("library_a_tail", "INFERRED — add the dA ends described for directional ligation",
            S.TAILING, ((repaired, R.TEMPLATE), (tail_polymerase, R.CATALYST), (datp, R.STRUCTURAL)),
            (tailed,), source=end_reference)
    adaptor_stock = Scene()
    adaptor_stock.strand("Solexa adaptor stock", [role("Historical adaptor strands and termini unassigned")])
    finishing = g.input("ngs_finishing_inventory", "Solexa adaptor oligo mix; native strands unassigned",
                        K.ADAPTER, state=adaptor_stock, source=end_reference)
    ligase = g.input("library_ligase", "Library ligase role", K.CATALYST)
    recipient = tailed.state.strands["top"]
    opposite = tailed.state.strands["bottom"]
    ligated_view = Scene()
    ligated_view.strand("top", [
        role("historical left Solexa arm", inferred=True), *recipient.segs,
        role("historical right Solexa arm", inferred=True),
    ], label="INFERRED — adapter-bearing genomic fragment")
    ligated_view.anneal("bottom", opposite.segs, to="top",
                        pair=(opposite.segs[0].name, recipient.segs[0].name),
                        unpaired=(opposite.segs[-1].name,),
                        label="Retained opposite genomic strand and dA contribution")
    ligated_view.note("top", "The end-prep-derived dA bases are preserved in this example. "
                      "Native adaptor bodies, paired ends and sealed junctions remain unresolved.")
    template = g.product("ligated_precursor", "Linker-ligated DNA entering library PCR",
                         K.MOLECULAR, state=ligated_view, inferred=True)
    g.react("ngs_finishing", "Ligate the Solexa adaptors to the end-prepared DNA", S.LIGATION,
            ((tailed, R.TEMPLATE), (finishing, R.STRUCTURAL), (ligase, R.CATALYST)),
            (template,), source=end_reference, geometry=AdapterLigationGeometry.unavailable(
                "The cited procedure gives the selected dA end class and names the adaptor mix. "
                "Historical adapter ends and occupied junctions remain open.",
                tailed.state, finishing.state))
    g.declare_reviewed_scope(("library_end_enzymes", "library_end_repair", "library_tail_polymerase",
                              "library_datp", "library_a_tail", "library_ligase"), end_reference)
    forward = g.input("library_forward", "Solexa forward PCR oligo role", K.OLIGO)
    reverse = g.input("library_reverse", "Solexa reverse PCR oligo role", K.OLIGO)
    polymerase = g.input("library_polymerase", "Library amplification enzyme; study-specific formulation open",
                         K.CATALYST)
    amplicon = Scene()
    amplicon.strand("amplicon reference strand",
                    [role("outer adapter arm"), READ1_INTERVAL, *insert.segments,
                     role("opposite arm")])
    core_complement = complement_segments(insert.segments)
    amplicon.anneal("amplicon duplex core", core_complement, to="amplicon reference strand",
                    pair=(core_complement[0].name, insert.segments[0].name))
    amplicon.note("amplicon reference strand",
                  "Only the genomic core is drawn as paired. Historical adapter and primer-derived arm boundaries remain open.")
    amplified = g.product("amplified_library", "Chem-seq amplified DNA before size selection",
                         K.LIBRARY, state=amplicon, inferred=True)
    sample = "GEO GSM1078906, InVivo_Chemseq_JQ1S_20mins, extraction protocol"
    matched = route == 'in_vivo'
    amplification = "amplify the captured DNA library with 18 cycles of LM-PCR" if matched else "amplify the captured DNA library"
    g.react("library_pcr", f"INFERRED Solexa adapter interval — {amplification}", S.PCR,
            ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (amplified,), source=sample if matched else LIBRARY_SOURCE,
            geometry=PCRGeometry.unavailable(template.state,
                reason=("The matched native chromatin sample identifies linker-mediated PCR on adaptor-ligated DNA. "
                        if matched else "The cited preparation supports amplification after adaptor ligation. ")
                       + "The exact orders and founding contacts remain open."))
    selection_source = sample if matched else "Marson et al. 2008, published Experimental Procedures, ChIP-seq, p. 530"
    window = "150–300 bp agarose band" if matched else "size-selected agarose band"
    gel = g.input("library_size_gel", f"Select DNA in the {window}", K.SELECTION,
                  source=selection_source)
    selected_band = g.product("selected_library_band", "Agarose band containing the selected DNA",
                              K.MOLECULAR, state=amplified.state, inferred=True)
    excluded = g.product("library_size_excluded", "Fractions outside the selected gel band", K.WASTE)
    g.react("library_size_selection", f"Isolate amplified DNA in the {window}" if matched else
            f"INFERRED — isolate amplified DNA in the {window}",
            S.SELECTION, ((amplified, R.TEMPLATE), (gel, R.SELECTION)), (selected_band, excluded),
            changes_molecule=False, source=selection_source)
    g.discard(excluded, "Only the selected band proceeds to purification.")
    library = g.product("library", "Representative purified size-selected DNA library", K.LIBRARY,
                        state=selected_band.state, inferred=True)
    recovery_waste = g.product("library_recovery_excluded", "Removed gel and purification fractions", K.WASTE)
    g.react("library_band_recovery", "Purify DNA from the isolated band" if matched else
            "INFERRED — purify DNA from the isolated band",
            S.CLEANUP, ((selected_band, R.TEMPLATE),), (library, recovery_waste),
            changes_molecule=False, source=selection_source)
    g.discard(recovery_waste, "Gel purification waste; DNA recovery and its distribution are unassigned.")
    g.declare_reviewed_scope(("amplified_library", "library_size_gel", "library_size_selection",
                              "library_band_recovery"), selection_source)
    if matched:
        acquisition_source = "Original GEO GSM1078906 and SRA SRX226004/SRR675382"
        platform = g.input("hiseq_2000", "Illumina HiSeq 2000", K.CONDITION,
                           source=acquisition_source)
        loaded = g.product("loaded_library", "Recovered DNA presented for the matched source run",
                           K.LIBRARY,state=library.state,inferred=library.inferred)
        g.react("load_library", "Present the size-selected library for acquisition", S.GENERIC,
                ((library,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
                changes_molecule=False,source=acquisition_source)
        g.declare_reviewed_scope((platform.id,"load_library",loaded.id),acquisition_source)
        library = loaded
    if matched:
        plan = SequencingPlan(acquired_roles=("Read 1",), read_lengths={"Read 1": 40},
                              limitation="SRX226004/SRR675382 records single-end 40-base average "
                                         "HiSeq 2000 acquisition. Index acquisition and the exact "
                                         "historical sequencing-primer landing remain open.")
    else:
        plan = SequencingPlan(limitation="The selected sample's gel window, instrument, run length "
                              "and index acquisition remain open. The 26-base acquisition in Marson "
                              "et al. describes that precedent's run.")
    g.sequence(library, plan)
    reviewed_inventory(g,route)
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=protocol_graph();v=preparation_graph('in_vitro')
    c.raises('Rejectsourcebranchmerging',lambda:preparation_graph('psoralen'))
    c('In-vivodrugentersactualsimultaneousfix',a.steps['drug_fix'].inputs[1].material,'bio_jq1')
    c('Noexvivodrugloadingininvivo',any(x.material=='bio_jq1'for x in a.steps['prepare_beads'].inputs),False)
    c('Invitrodrugentersbeadloading',any(x.material=='bio_jq1'for x in v.steps['prepare_beads'].inputs),True)
    c('Invitronofreshdrugincellfix',any(x.material=='bio_jq1'for x in v.steps['fix'].inputs),False)
    c('Actualpreloadedbeadswashedbeforecapture',v.steps['bead_loading_wash'].inputs[0].material,'probe_loaded_beads')
    c('Noimaginedinvivopreblockwash','bead_loading_wash'in a.steps,False)
    c('BSAismolecularnotcondition',a.materials['bead_bsa'].kind,K.MOLECULAR)
    c('Captureusesproducedselectionstock',a.steps['capture'].inputs[1].material,'capture_beads')
    c('Crosslinkreversalusesactualeluate',a.steps['reverse_crosslinks'].inputs[0].material,'protein_dna_eluate')
    c('Residualbeadfateexplicit','residual_beads'in a.terminals,True)
    c('NGSusesactualDNAallocation',a.steps['library_end_repair'].inputs[0].material,'sequencing_allocation_selected')
    c('Noimaginedpool',any(s.kind==S.POOL for s in a.steps.values()),False)
    c('Delegated PCR uses pre-PCR linker-ligated DNA',a.steps['library_pcr'].inputs[0].material,'ligated_precursor')
    p=sources_root()/HERE.parent.name/'nbt.2776_PMC4189815.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/nbt.2776')):
        t=p.read_text()
        c('ActualAMtitlediffers','Genome-wide determination of drug localization'in t,True)
        c('Source10percentSDSliteral','10% SDS at 65'in t,True)
        c('Sourceactual2x10power8sample','2×108 cells per sample'in t,True)
        c('Source200uMbeadloading','200 μM biotinylated drug'in t,True)
    c('Reviewedin-vivopublicationinventory',a.publication_problems(),[])
    c('Reviewedin-vitropublicationinventory',v.publication_problems(),[])
    a.input('unreviewed_added_stock','Regression-only unreviewed input',K.CONDITION)
    c('Unreviewedinventorycannotautopublish',any('unreviewed_added_stock' in issue and 'source-inventory' in issue for issue in a.publication_problems()),True)
    c.report()

PAGE_FILE = 'chem_seq.html'
def render_page():
    from html import escape
    from page import head,info
    from protocol_views import assemble_page,WorkflowSection,PlanLimitationSection
    g=protocol_graph().require_publishable()
    return assemble_page(g,[head('Chem-seq — bio-JQ1 chromatin capture'),'<div class="wrap" data-protocol-complete="true"><h1>Chem-seq</h1>',
      '<p>Map chromatin associated with a biotinylated small-molecule ligand. The selected in-vivo bio-JQ1 route combines ligand treatment with formaldehyde fixation, captures chromatin on streptavidin beads, and recovers DNA for sequencing.</p>',
      info('Source scope: <a href="https://doi.org/10.1038/nbt.2776">Anders et al., 2014</a>. Operational recipe: associated manuscript PMC4189815/NIHMS616754, titled <em>Genome-wide determination of drug localization</em>; published title: <em>Genome-wide localization of small molecules</em>. Published supplement supports the ligand component. Full final/manuscript equivalence remains unverified.'),
      '<h2>Preparation</h2><p>MM1.S cells receive 5 µM bio-JQ1 and 1% formaldehyde together for 20 min. Nuclei are isolated and sonicated; BSA-blocked streptavidin T1 beads capture the biotin-linked ligand and associated chromatin. Washing precedes eluate recovery, crosslink reversal, RNase/proteinase K treatment and DNA purification.</p>',
      '<h2>Molecular relationships</h2><p>Biotin is covalently linked to the prepared ligand through a PEG-linked amide class. Ligand–BET binding and biotin–streptavidin capture are affinity interactions. The model does not assign a covalent drug–DNA bond, binding occupancy or perfect capture specificity. No DNA barcode or UMI is encoded by biotin.</p>',
      info('The selected manuscript specifies <strong>10% SDS, 65°C for 15 min</strong> for JQ1 eluate recovery. The separate AT7519 branch uses different conditions and is not substituted. In vitro Chem-seq instead fixes untreated cells and preloads beads with 200 µM ligand for 6 h, washing four times before capture; it is not a second dose added to the in-vivo sample.'),
      '<h2>Library and reads</h2><p>Actual DNA sequencing is reported, with purification and sequencing delegated to references 34 and 33. The cited method supports the inferred blunt and dA-tailed precursors and a Solexa adapter interval in the amplified library. Exact oligo stocks, PCR settings and run configuration remain open.</p>',PlanLimitationSection('loaded_library'),
      WorkflowSection('In-vivo bio-JQ1 preparation'),
      '<p><a href="01_chem-seq.html">Source notes and remaining questions</a></p></div>'])

if __name__=='__main__':selftest()
