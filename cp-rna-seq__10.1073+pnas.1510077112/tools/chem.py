"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from illumina import TRUSEQ_SMALL_RNA_RA3, TRUSEQ_SMALL_RNA_RA5
from page import head, info
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=()):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.LIGATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = PCRGeometry.unavailable(Scene(), reason='Exact template/primer endpoint geometry unassembled; selected oligos do not establish whole amplicon.')
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    if kind == S.LIGATION:
        kwargs['geometry'] = AdapterLigationGeometry('unavailable', 'unavailable', (scene(key + '_ends', '[source ligation; complete substrate/end geometry unassembled]'),), 'This incomplete model does not claim publication absence.')
        if not structural:
            inputs.append((g.input(key + '_adapter', 'Source ligating adapter; full geometry unassembled', K.ADAPTER, state=scene(key + '_adapter', '[source adapter]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR,
                  state=x.state if kind is S.QUENCHING else None)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

SOURCE='2016detailedprotocol associatedacceptedmanuscriptPMC4852555 Introduction/Proceduresteps11–66;2015definingmain/SIunavailable. Noequivalenceorversionmergingclaimed.'
def split(g,key,x,label,used,remaining):
    a=g.product(key+'_used',used,K.MOLECULAR);b=g.product(key+'_remainder',remaining,K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.UNRESOLVED,'Actualremainingfraction;fatenotassigned'));return a

PAGE_FILE = "cp-rna-seq.html"
ADAPTER_SOURCE = ("Illumina Adapter Sequences #1000000002694 v22, TruSeq Small RNA RA3 and RA5. "
                  "The 2016 manuscript names the same components in kit RS-200-0012; "
                  "the published vendor sequences are a conditional historical reconstruction.")


def add_rna_adapter(graph, template, key, label, reagent, *, incoming, adapter, at_five_prime):
    adapter_scene = Scene()
    adapter_scene.strand("adapter", [adapter], label=adapter.name)
    boundary = "3-prime" if at_five_prime else "5-prime"
    adapter_scene.ligation_end("adapter", adapter.name, kind="single-strand",
                               polarity=boundary, owner="adapter", text="Ligating terminus")
    donor = graph.input(key + "_adapter", adapter.name, K.ADAPTER,
                        state=adapter_scene, source=ADAPTER_SOURCE, inferred=True)
    ligase = graph.input(key + "_reagent", reagent, K.CATALYST)
    parts = [adapter, *incoming] if at_five_prime else [*incoming, adapter]
    product = Scene()
    product.strand("target", parts, label="Representative adapted target RNA")
    adjacent = incoming[0] if at_five_prime else incoming[-1]
    product.junction("target", adapter.name, adjacent.name, "Inferred adapter junction")
    if at_five_prime:
        product.junction("target", incoming[-2].name, incoming[-1].name,
                         "Inferred RA3 junction retained")
    product.strand("background", [Segment("background", "[independent residual species]",
                                          placeholder=True)], label="Other RNA and adapters")
    out = graph.product(key + "_product", label, K.MOLECULAR, state=product,
                        source=ADAPTER_SOURCE, inferred=True)
    graph.react(key, label, S.LIGATION, ((template, R.TEMPLATE), (donor, R.STRUCTURAL),
                (ligase, R.CATALYST)), (out,),
                geometry=AdapterLigationGeometry.known("single-strand", adapter_scene,
                                                       statement=ADAPTER_SOURCE))
    return out


def render_page():
    graph = protocol_graph()
    title = "cP-RNA-seq — private 2016 procedure preview"
    return "\n".join((
        head(title), '<main class="wrap">', f"<h1>{title}</h1>",
        '<p><a href="01_chem.html">Research notes</a></p>',
        info("The preview follows the associated 2016 manuscript. The vendor RA3 and RA5 "
             "sequences are shown as inferred for this procedure. The 2015 experiment and "
             "full PCR and sequencing geometry remain unresolved."),
        workflow_panel(workflow_from_protocol_graph(graph, "library")), "</main>",
    ))


def protocol_graph():
    g=ProtocolGraph('cP-RNA-seq —2016associateddetailedprotocol, not2015reconstruction',authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','SourceextractedtotalRNA;targetsizeclassesstillmixedbyterminalchemistry',K.MOLECULAR,primary=True)
    x=clean(g,'rna_page',x,'Source15percentdenaturingPAGEtargetlengthwindow/elution/isopropanolprecipitation;50ulexample')
    x=split(g,'cip_input',x,'20ulof50ulexamplepurifiedRNA','20ulCIPinput','30ulremainingRNA')
    x=op(g,'cip',x,'CIP37C40min;removesaccessible5prime/3primephosphates,not3primecP',S.DEPHOSPHORYLATION,reagent='CIP/CutSmart/RNasin',product='RNAterminalclasseswithCIP-removedphosphates;3primecPclassesretained; no physicalclassdisappearance')
    x=clean(g,'cip_clean',x,'Acidphenol-chloroform/ethanolprecipitation;45ulelution')
    x=op(g,'periodate',x,'FreshNaIO4final10mM40minoniceindark',S.CHEMICAL_CONVERSION,reagent='NaIO4',product='Oxidized3primecis-diolRNAclasses plusprotectedcP/otherresistantends;notperfectspecificityorphysicaldepletion')
    x=clean(g,'periodate_clean',x,'Ethanolprecipitation;10ulelution')
    x=op(g,'pnk',x,'T4PNK/ATP37C40min restores5primeP/opens3primecP',S.END_REPAIR,reagent='T4PNK/ATP/RNasin',product='LigationcompetentcP-derivedRNAclasses plusoxidized/resistant/nontargetRNAclasses/reagents;efficiencyunpredicted')
    x=clean(g,'pnk_clean',x,'Phenol-chloroform/ethanolprecipitation;10ulelution')
    x=split(g,'ligation_input',x,'5ulof10ulPNK-treatedRNA','5ulRA3ligationinput','5ulremainingPNK-treatedRNA')
    target = Segment("cP-derived RNA", "X" * 24, placeholder=True)
    ra3 = Segment("RA3", TRUSEQ_SMALL_RNA_RA3, "r2", inferred=True)
    ra5 = Segment("RA5", TRUSEQ_SMALL_RNA_RA5.replace("T", "U"), "r1", inferred=True)
    x = add_rna_adapter(g, x, "ra3", "INFERRED — anneal RA3 at 70 °C for 2 min, chill 1 min, and ligate at 28 °C for 1 h and 4 °C overnight",
                        "HML/RNase inhibitor/truncated T4 RNA ligase 2",
                        incoming=[target], adapter=ra3, at_five_prime=False)
    x=op(g,'stop',x,'STP28C15min;nointerveningcleanup',S.QUENCHING,reagent='SourceSTPstopbuffer',product='StoppedRA3reactionincludingunligatedRNAs/adapters/reagents')
    x = add_rna_adapter(g, x, "ra5", "INFERRED — condition RA5 separately, add 3 µL of the ligation mix, and ligate at 28 °C for 1 h and 4 °C overnight",
                        "RA5/ATP/T4 RNA ligase mix", incoming=[target, ra3],
                        adapter=ra5, at_five_prime=True)
    x=split(g,'rt_input',x,'Source6ulofadapterligationreaction','6ulRTinput','Remainingligationreaction;allocationunassigned')
    x=op(g,'rt',x,'RTPprimer70C2minthenSSIII50C60min',S.REVERSE_TRANSCRIPTION,reagent='SSIII/DTT/dNTP/RNaseinhibitor')
    x=op(g,'pcr',x,'Add37.5ulPCRmixtotheRTreaction;11–15cycles',S.PCR,reagent='TruSeqPML/RP1/RPIX;RPIXissampleindex,notUMI')
    x=clean(g,'native_page',x,'8percentnativePAGE;imageandselecttargetcDNAbands;finalrecoverydetailunassembled')
    lib=g.product('library','SelectedcP-RNA-seqcDNAclasses;exactkitadapters/junctionsnotassembled',K.LIBRARY)
    g.react('library_identity','Partialphysicalsequencinginterface',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib,SequencingPlan(limitation='2016detailedprotocolcallsIlluminaNGSbutacquisition/bioinformaticsoutsidescope;2015actualrununreviewed. Noinstrument/readcyclesinferred.'))
    g.add_source_item(SourceItem('pending','2015original/SI;final2016article;TruSeqcomponentrevision;nativePAGEfinalrecovery/acquisition','AM-qualifiedpartialmodel,notpublishedabsence.'));return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('PeriodateactsafterCIPcleanup',g.steps['periodate'].inputs[0].material,'cip_clean_kept')
    c('PNKactsafterperiodatecleanup',g.steps['pnk'].inputs[0].material,'periodate_clean_kept')
    c('RA3usesphysicalhalfinput',g.steps['ra3'].inputs[0].material,'ligation_input_used')
    c('RA5retainsstoppedRA3reaction',g.steps['ra5'].inputs[0].material,'stop_product')
    c('RTuses6ulphysicalaliquot',g.steps['rt'].inputs[0].material,'rt_input_used')
    c('PCRdirectlyreceivesRTreaction',g.steps['pcr'].inputs[0].material,'rt_product')
    c('RemainingPNKRNAexplicit',g.terminals['ligation_input_remainder'].disposition,Disposition.UNRESOLVED)
    c('Incompletegraphnotpublishable',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
