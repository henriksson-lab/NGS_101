from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState,Scene,Segment,Workflow,revcomp,feature,complement_segments
from protocol_graph import AnnotationSlot, DetailView, SourceClaim, SourceDiscrepancy, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from pcr import PCRGeometry
from illumina import P5, P7
import nextera as nx
PAGE_FILE = 'spatial-hi-c-rna.html'

class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=state is not None);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state,inferred=self.x.inferred);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self, key, label, selected, remainder, disposition=Disposition.UNRESOLVED):
        kept = self.g.product(key + '_selected', selected, K.MOLECULAR, state=self.x.state, inferred=self.x.inferred)
        remainder_kind = K.QC if disposition is Disposition.QC else K.MOLECULAR
        rest = self.g.product(key + '_remainder', remainder, remainder_kind, state=self.x.state, inferred=self.x.inferred)
        self.g.react(key, label, S.SPLIT, ((self.x, R.TEMPLATE),), (kept, rest))
        self.g.mark_terminal(Terminal(rest.id, disposition, remainder))
        self.x = kept
        return kept

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('source products unassembled','[unassembled]',placeholder=True)]);return s
AUTHORITY='AssociatedAMNIHMS2201910/PMC13509204main238–286 and issue-version Table S7, Primers worksheet. No olderSpatialATACRNA/final-body inheritance.'
def mix(b,key,label,parts,*,states=None):
    stock=b.g.input(key+'_stock',label,K.MOLECULAR);return components(b,key,stock,parts,states=states)
def components(b,key,stock,parts,*,states=None):
    states = states or {}
    out=[];ins=[]
    for suffix,kind,role,text in parts:
        x=b.g.product(key+'_'+suffix,text,kind,state=states[suffix] if suffix in states else (unknown_oligo_scene(text) if kind==K.OLIGO else None),chemical_state={'spatial_identifier':feature('spatial_hic_rna.axis_'+key[-1],'spatial_barcode','unknown',group='spatial_hic_rna.coordinate',part=key[-1]),'whole_coordinate':'Unassembled, same per-channel array'}if key.startswith('channel_')and suffix=='barcode'else{});out.append(x);ins.append((x,role))
    b.g.react(key+'_components','CopresentcomponentsfromONEactualphysicalpremix, notfreshadditions',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ins)
def pcrmix(b,key,label):
    return mix(b,key,label,[('enzyme',K.CATALYST,R.CATALYST,'Same-source-premixDNApolymerase'),('nt',K.MOLECULAR,R.STRUCTURAL,'Same-source-premixdNTPs, amountsunassembled'),('buffer',K.CONDITION,R.CONDITION,'Same-source-premixbuffer, fullformulationunassembled'),('forward',K.OLIGO,R.STRUCTURAL,'Sourcefirstexternalprimerofsamepreparedmix; bodyunassembled'),('reverse',K.OLIGO,R.STRUCTURAL,'Sourcesecondexternalprimerofsamepreparedmix; bodyunassembled')])
def unknown_oligo_scene(label):
    s=Scene();s.strand('source',[Segment(label,'[whole oligo unassembled]',placeholder=True)]);return s
TABLE_S7 = "https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008718-mmc8.xlsx"
MOUSE_BRAIN_RUNS = {
    "hic": ("SRX31223591", "SRR36186249"),
    "rna": ("SRX31223592", "SRR36186246"),
}
P5_MEA_HANDLE = "AAGCAGTGGTATCAACGCAGAGT"
P5_SL = "ACTCTGCGTTGATACCACTGCTT"


def rt_primer_scene():
    scene = Scene()
    scene.strand("RT primer", (
        Segment("Universal linker", "CATCGGCGTACGACT"),
        Segment("UMI", "N" * 10, placeholder=True,
                feature=feature("spatial_hic_rna.rna_umi", "umi", "random")),
        Segment("Biotin-dT", "T", note="Table S7 internal biotin-dT"),
        Segment("Poly(dT)", "T" * 15),
        Segment("VN anchor", "VN", placeholder=True),
    ), mod5="P")
    return scene


def tso_primer_scene():
    scene = Scene()
    scene.strand("TSO", (
        Segment("DNA template-switching handle", "AAGCAGTGGTATCAACGCAGAGTGAAT"),
        Segment("Template-switching terminus", "GGG", note="Table S7 terminal order rGrG+G"),
    ))
    return scene


def p5_splint_stock():
    """The preannealed stock, with the DNA-binding register still open."""
    scene = Scene()
    scene.strand("S5MEA_N10", (
        Segment("P5 stock handle", P5_MEA_HANDLE),
        Segment("N10", "N" * 10, placeholder=True),
    ), mod5="AmMC12", mod3="AmMO")
    scene.anneal("SL_P5_rc", (Segment("P5 splint complement", P5_SL),),
                 to="S5MEA_N10", pair=("P5 splint complement", "P5 stock handle"),
                 mod5="P", mod3="AmMO")
    scene.note("SL_P5_rc", "Table S7 supplies a 5′ phosphate. The ligated partner remains open.")
    return scene


SPATIAL_BARCODE_ORDERS = {
    "a": ("AGGCCAGAGCATTCG", "AACGTGAT", "GTGGCCGATGTTTCG", "P"),
    "b": ("CAAGCGTTGGCTTCTCGCATCT", "AACGTGAT", "ATCCACGTGCTTGAG", ""),
}
LIGATION_LINKERS = {
    "a": "AGTCGTACGCCGATGCGAAACATCGGCCAC",
    "b": "CGAATGCTCTGGCCTCTCAAGCACGTGGAT",
}


def spatial_barcode_stock(axis):
    """One named Table S7 member as a view of its separate channel family."""
    head, barcode, contact, mod5 = SPATIAL_BARCODE_ORDERS[axis]
    linker = LIGATION_LINKERS[axis]
    suffix_length = len(contact)
    barcode_parts = (
        Segment("5′ handle", head),
        Segment("Spatial barcode", barcode, feature=feature(
            "spatial_hic_rna.axis_" + axis, "spatial_barcode", "fixed",
            group="spatial_hic_rna.coordinate", part=axis,
        )),
        Segment("Linker contact", contact),
    )
    linker_parts = (
        Segment("Free linker region", linker[:-suffix_length]),
        Segment("Barcode contact", linker[-suffix_length:]),
    )
    barcode_name = f"Barcode {axis.upper()}-1"
    scene = Scene()
    scene.strand(barcode_name, barcode_parts, mod5=mod5)
    scene.anneal("Ligation linker", linker_parts, to=barcode_name,
                 pair=("Barcode contact", "Linker contact"),
                 unpaired=("Free linker region",))
    scene.note(barcode_name, "Table S7 example member. No observed tissue coordinate is assigned.")
    return scene


def oligo_view(stock, name):
    strand = stock.strands[name]
    scene = Scene()
    scene.strand(name, strand.segs, mod5=strand.mod5, mod3=strand.mod3)
    return scene


def indexed_primer_scene(family, library_branch):
    """The common parts of the Table S7 indexed families."""
    if family == "N50X":
        flowcell, role = P5, "i5"
        contacts = (Segment("N50X adapter-facing sequence", nx.ADAPTOR_S5),)
    elif family == "N70X":
        flowcell, role = P7, "i7"
        contacts = (
            Segment("Read 2 region and mosaic end", nx.S7 + nx.ME),
            Segment("Source i7 handle primer sequence", SPATIAL_BARCODE_ORDERS["b"][0]),
        )
    else:
        raise ValueError(f"Unknown indexed family {family!r}")
    scene = Scene()
    scene.strand(family, (
        Segment(f"{role} flow-cell handle", flowcell),
        Segment(f"{role} sample index", "N" * 8, placeholder=True,
                feature=feature(f"spatial_hic_rna.{library_branch}.{role}", "sample_index",
                                "whitelist", whitelist=f"Table S7 {family} family")),
        *contacts,
    ), label=f"Table S7 {family}; individual member unassigned")
    return scene


def primer_bounded_product(forward_stock, reverse_stock, interior):
    """Selected duplex bounded by the two actual primer families."""
    forward = forward_stock.strands["N50X"].segs
    reverse = reverse_stock.strands["N70X"].segs
    bounded = (
        *forward,
        Segment("Unassigned join to the forward end", "X" * 6, placeholder=True),
        *interior,
        Segment("Unassigned join to the reverse end", "X" * 6, placeholder=True),
        *complement_segments(reverse, suffix=" (rc)"),
    )
    scene = Scene.duplex(
        [replace(part, inferred=True) for part in bounded],
        label="INFERRED — selected product of both reported primer families",
    )
    scene.note("top", "Primer-derived ends on a selected product. The native insert, "
               "junctions and occupied precursor sites remain open.")
    return scene


def protocol_graph():
    b=B('Spatial Hi-C-RNA wholeROIandphysicalDNA/RNApartition',AUTHORITY,'Actual10umfrozentissue; adjacentH&Esectiondifferent/outsideproduction');g=b.g
    b.op('fa','Thaw37C1min/1percentFA+inhibitor5min',S.CROSS_LINKING,(b.cond('fa_condition','ActualsourceFA/inhibitor'),))
    b.op('qfa','1.25Mglycine5min',S.QUENCHING,(b.cond('glycine1','Actualglycine'),))
    b.op('dsg','3mMDSG/inhibitor40min',S.CROSS_LINKING,(b.cond('dsg_condition','ActualsourceDSG/inhibitor'),))
    b.op('qdsg','1.25Mglycine5min',S.QUENCHING,(b.cond('glycine2','Actualglycine'),));b.clean('fix_wash','Waterwash/10xbrightfield')
    b.op('permeabilize', 'Permeabilize the fixed tissue with NP-40 lysis buffer',
         S.PERMEABILIZATION,
         (b.cond('lysis', 'Source IGEPAL, Tris, NaCl, protease and RNase inhibitors, 15 min'),))
    b.op('stop_permeabilization', 'Stop permeabilization with DPBS and RNase inhibitor',
         S.QUENCHING, (b.cond('perm_stop_buffer', '1× DPBS with 0.05 U/µL RNase inhibitor'),))
    b.op('sds_heat', 'Heat the tissue in SDS', S.THERMAL_TREATMENT,
         (b.cond('sds_heat_buffer', '0.5% SDS at 65 °C for 10 min'),))
    b.op('sds_quench', 'Quench SDS with Triton X-100', S.QUENCHING,
         (b.cond('sds_quench_buffer', '1% Triton X-100 and 0.05 U/µL RNase inhibitor for 5 min'),))
    b.clean('perm_wash', 'Wash in 0.5× DPBS with RNase inhibitor for 5 min')
    rt=mix(b,'initial_rt','OneactualRTpremix12.5ul5xbuffer/6.2ulMaxima/20.3ulDPBS/9.6ulwater/.8ulinhibitor/10ul100uMprimer; NTinventoryunassembled',[('enzyme',K.CATALYST,R.CATALYST,'ActualMaximaHMinus'),('primer',K.OLIGO,R.STRUCTURAL,'Table S7 biotinylated poly(T) RT primer bearing a UMI and universal ligation linker'),('inhibitor',K.CATALYST,R.CATALYST,'ActualRNaseinhibitor'),('buffer',K.CONDITION,R.CONDITION,'Sourcebuffer/DPBS/water; noextraNTdoseinvented')], states={'primer': rt_primer_scene()})
    primer_derived = rt_primer_scene().strands["RT primer"].segs
    cdna_insert = Segment("Native cDNA transcript interval", "X" * 24, placeholder=True)
    cdna_prefix = (*primer_derived, cdna_insert)
    initial_copy = Scene()
    initial_copy.strand("Primer-bearing cDNA", cdna_prefix,
                        label="INFERRED — cDNA retaining its biotinylated UMI-bearing primer", mod5="P")
    initial_copy.note("Primer-bearing cDNA", "Native spatial-barcode junctions remain outside this local view.")
    b.op('rt', 'Reverse-transcribe captured mRNA in situ before contact chemistry',
         S.REVERSE_TRANSCRIPTION, rt,
         product='Tissue containing primer-derived biotinylated cDNA and other retained material',
         state=initial_copy)
    b.clean('rt_wash', 'Wash in NEBuffer 3.1 with RNase inhibitor')
    b.op('digest','200ulDpnII/DdeI/HinfIeach1Uul37Cnight',S.DIGESTION,(b.stock('dpnii','DpnII'),b.stock('ddei','DdeI'),b.stock('hinfi','HinfI'),b.cond('digest_buffer','NEBr3.1/Triton/inhibitor')));b.clean('digest_wash','NEBr2.1/inhibitor5min')
    b.op('fill', 'Fill the restriction ends to blunt duplexes', S.END_REPAIR,
         (b.stock('pol_i', 'DNA polymerase I'),
          b.stock('fill_nt', 'Study dNTP mix; exact formulation unresolved', K.MOLECULAR, R.STRUCTURAL),
          b.cond('fill_buffer', 'NEBuffer 2.1')),
         product='Blunted contact-DNA ends alongside incompletely repaired material')
    b.clean('fill_wash', 'Wash in T4 DNA ligase buffer with RNase inhibitor')
    b.op('contact', 'Ligate proximal blunted fragments before tagmentation',
         S.PROXIMITY_LIGATION,
         (b.stock('contact_ligase', 'Source T4 DNA ligase'),
          b.cond('contact_buffer', 'T4 ligase buffer, Triton and RNase inhibitor')),
         product='Proximity-ligated DNA alongside unjoined fragments, with junction sequences unassigned')
    b.op('post_sds', 'Heat the tissue in SDS after proximity ligation', S.THERMAL_TREATMENT,
         (b.cond('post_sds_condition', '0.1% SDS, 55 °C for 1 hour'),))
    b.op('post_sds_quench', 'Quench the post-ligation SDS with Triton X-100', S.QUENCHING,
         (b.cond('post_sds_quench_buffer', '1% Triton X-100 and RNase inhibitor for 5 min'),))
    wash=mix(b,'pre_tn5_washmix','ONEactualwashbuffer1percentBSA/Tris/NaCl/MgCl2/Tween/inhibitor',[('bsa',K.MOLECULAR,R.STRUCTURAL,'Copresent1percentBSA ofsamewashbuffer'),('buffer',K.CONDITION,R.CONDITION,'Copresentsalts/detergent/inhibitorofsamewashbuffer')])
    keep=g.product('pre_tn5_wash_kept','Actualwashedtissue, BSA/carryoverunassigned',K.MOLECULAR);waste=g.product('pre_tn5_wash_other','Actualremovedwashfractions',K.WASTE)
    g.react('pre_tn5_wash','Source2xwash5min withBSA-containingbuffer',S.CLEANUP,((b.x,R.TEMPLATE),)+wash,(keep,waste));g.discard(waste,'Actualwashfraction, noperfectBSAremovalclaimed.');b.x=keep

    loaded=mix(b,'loaded_tn5','ONEactual5ulB-onlyloadedtransposomestock; componentsremainloadedcomplex, notfreshfreeadditions',[('enzyme',K.CATALYST,R.CATALYST,'CopresentTn5catalystinloadedcomplex'),('rev',K.OLIGO,R.STRUCTURAL,'SourceMErevcomponentofSAMEloadedcomplex, bodyunassembled'),('b',K.OLIGO,R.STRUCTURAL,'SourceME-BcomponentofSAMEloadedcomplex, bodyunassembled')])
    tissue_barcode_state = Scene()
    tissue_barcode_state.strand("tissue DNA/cDNA recipient",
                                [Segment("Unassigned in-tissue barcode substrate", "[receiving ends unassigned]", placeholder=True)])
    b.op('tn5','50ulmix/5ulMErev-ME-BONLYtransposome55C1h',S.MAGIC,(*loaded,b.cond('tn5_buffer','Sourcewater/DPBS/2xbuffer/digitonin/Tween/inhibitor')),reason='B-onlyHiC source; ATACA+Bbranchnotmerged; exactends/gaps/productsunassembled.',state=tissue_barcode_state)
    b.op('tn5_stop','40mMEDTA/inhibitor5min',S.QUENCHING,(b.cond('edta','ActualEDTA'),),state=b.x.state);b.clean('tn5_wash','2xDPBS/inhibitor5min')
    for axis in ("a", "b"):
        stock_view = spatial_barcode_stock(axis)
        prep = g.input(
            f"barcode_{axis}_stock", f"Separate prepared barcode {axis.upper()} channel stocks",
            K.MOLECULAR, state=stock_view, source=TABLE_S7,
            chemical_state={"allocation": "5.5 µL preparation per channel",
                            "representative_member": f"Barcode {axis.upper()}-1",
                            "source_recipe": "1.5 µL annealed barcode with 4 µL ligation mixture",
                            "annealing": "1:1 barcode and linker in 2× annealing buffer"},
        )
        load = g.product(f"barcode_{axis}_loaded", "Selected 4.5 µL per channel",
                         K.MOLECULAR, state=prep.state)
        rest = g.product(f"barcode_{axis}_rest", "Untransferred separate channel stocks",
                         K.MOLECULAR, state=prep.state)
        g.react(f"select_barcode_{axis}", "Allocate 4.5 µL from each prepared channel",
                S.SPLIT, ((prep, R.TEMPLATE),), (load, rest))
        g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 "Untransferred channel stocks; subsequent use unassigned."))
        channel = components(b, f"channel_{axis}", load, [
            ("barcode", K.OLIGO, R.STRUCTURAL, "Barcode oligo contribution from the selected channels"),
            ("linker", K.OLIGO, R.STRUCTURAL, "Annealed linker contribution from the same channels"),
            ("enzyme", K.CATALYST, R.CATALYST, "T4 DNA ligase in the same mixtures"),
            ("buffer", K.CONDITION, R.CONDITION, "Buffer and inhibitor in the same mixtures"),
        ], states={"barcode": oligo_view(load.state, f"Barcode {axis.upper()}-1"),
                   "linker": oligo_view(load.state, "Ligation linker")})
        barcoded_state = Scene()
        barcoded_state.strand("tissue DNA/cDNA recipient", [
            Segment("Unassembled barcode-bearing class", "[receiving ends and barcode joins unassigned]",
                    placeholder=True),
        ], label=f"After the chip {axis.upper()} ligation")
        b.op(f"barcode_{axis}", f"Ligate the spatial barcodes from chip {axis.upper()}",
             S.LIGATION, channel,
             geometry=AdapterLigationGeometry.unavailable(
                 "Table S7 supplies the example barcode and linker. The binding register "
                 "on tissue-derived DNA or cDNA and the sealed junction remain open.",
                 b.x.state, load.state,
             ),
             state=barcoded_state,
             )
        b.clean(f"wash_barcode_{axis}", "Remove the chip and wash the retained tissue")
    b.op('dapi','300nMDAPI10min/2xwaterwash/images',S.GENERIC,(b.stock('dapi_stock','ActualDAPIstain',K.MOLECULAR,R.STRUCTURAL),))
    b.op('roi_lyse', 'Digest the tissue region with proteinase K', S.DEPROTEINIZATION,
         (b.stock('pk', 'Source proteinase K'), b.cond('roi_lysis', 'EDTA, Tris, NaCl and SDS lysis buffer')),
         product='Tissue lysate with DNA and cDNA before collection')
    b.op('collect_roi_lysate', 'Transfer the lysate from the tissue reservoir to a tube', S.GENERIC,
         product='Collected lysate before the overnight hold')
    b.op('hold_roi_lysate', 'Incubate the collected lysate overnight at 60 °C', S.THERMAL_TREATMENT,
         (b.cond('roi_overnight_condition', '60 °C overnight'),),
         product='Incubated lysate for column purification')
    b.clean('lysate_purify', 'Purify incubated lysate on the Zymo column')
    cdna=g.product('bound_cdna','C1-retained cDNA bearing primer-derived biotin; recovery unassigned',
                   K.MOLECULAR,state=initial_copy,inferred=True)
    retained_genome = Scene.duplex(
        [Segment("Genomic contact-DNA interior", "X" * 24, placeholder=True)],
        label="Selected genomic DNA duplex recovered in the supernatant")
    gdna=g.product('gdna_supernatant','Genomic DNA supernatant retained for the Hi-C library',
                   K.MOLECULAR,state=retained_genome)
    g.react('partition','40ulC1in100ul2xB&W+100ulDNA RT1h/magnet',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('c1','Actual40ulC1',K.SELECTION,R.SELECTION),b.cond('c1_buffer','Source2xB&W/inhibitor')),(cdna,gdna))
    b.x=gdna;b.clean('gdna_purify','ActualsupernatantZymopurify/elute20ul')
    denatured = Scene()
    denatured.strand("denatured genomic DNA", gdna.state.strands["top"].segs,
                     label="Selected strand after heating and rapid cooling")
    denatured.note("denatured genomic DNA", "Strand identity and native ends remain open.")
    b.op('gdna_denature','96C5min/ice2min',S.THERMAL_TREATMENT,
         (b.cond('dna_denature_condition','Actualheatprogramme'),),state=denatured)
    stock_scene = p5_splint_stock()
    adapter=g.input('p5_splint_stock','ActualSL_P5_rc/S5MEA_N10P5splintstock12uMthen.75uMworkingstock',K.MOLECULAR,state=stock_scene,source=TABLE_S7,chemical_state={'source_recipe':'30.6ulwater/6ul100uMSL_P5_rc/8.4ul100uMS5MEA_N10/5ul10xRNA-ligasebuffer;95C1min/cool.1Cs to10C/5min','whole_bodies_ends':'Table S7 whole orders; the role of the N10 interval remains unassigned'})
    selected=g.product('p5_splint_10','Actual10ul.75uMadapterinput',K.MOLECULAR,state=adapter.state,source=TABLE_S7);remaining=g.product('p5_splint_rest','Actualuntransferredadapterworkingstock',K.MOLECULAR,state=adapter.state,source=TABLE_S7);g.react('select_adapter','Source10ulselectedworkingstock',S.SPLIT,((adapter,R.TEMPLATE),),(selected,remaining));g.mark_terminal(Terminal(remaining.id,Disposition.UNRESOLVED,'Untransferredstock.'))
    lig=mix(b,'p5_master','ONEsource80ulP5ligationmasterdescriptor40ulPEG/12.5ulSCR/10ulDTT/10mMATP/1.25ulPNK/6.25ulT4ligase; ATPvolume/closureunassembled',[('pnk',K.CATALYST,R.CATALYST,'Actualsame-masterPNK'),('ligase',K.CATALYST,R.CATALYST,'Actualsame-masterT4ligase'),('atp',K.MOLECULAR,R.STRUCTURAL,'Actualsame-masterATP'),('buffer',K.CONDITION,R.CONDITION,'Actualsame-masterSCR/PEG/DTT/buffer')])
    ad = components(b, 'p5_adapter', selected, [
        ('sl', K.OLIGO, R.STRUCTURAL, 'SL_P5_rc contribution from the selected P5 stock'),
        ('mea', K.OLIGO, R.STRUCTURAL, 'S5MEA_N10 contribution from the selected P5 stock'),
        ('buffer', K.CONDITION, R.CONDITION, 'Buffer in the same selected adapter stock'),
    ], states={'sl': oligo_view(selected.state, "SL_P5_rc"),
               'mea': oligo_view(selected.state, "S5MEA_N10")})
    p5_product_view = Scene()
    p5_product_view.strand("retained genomic interval",
                          denatured.strands["denatured genomic DNA"].segs,
                          label="Selected genomic interval in the P5 ligation product")
    p5_product_view.note("retained genomic interval",
                         "The P5 attachment site and sealed junction lie outside this view.")
    b.op('p5_ligate', 'Attach the P5 splint adapter to the denatured genomic DNA',
         S.LIGATION, ad + lig,
         geometry=AdapterLigationGeometry.unavailable(
             'The Table S7 oligos pair in the preannealed stock, with a 5′ phosphate on '
             'SL_P5_rc. The register '
             'on the denatured genomic DNA and the occupied bond remain open.',
             b.x.state, selected.state,
         ),
         product='P5 ligation reaction containing adapter-bearing DNA and other material',
         state=p5_product_view)
    gdna_pcr = mix(b, 'gdna_pcr_mix', 'One published 200 µL Hi-C PCR mixture', [
        ('enzyme', K.CATALYST, R.CATALYST, 'DNA polymerase in the High-Fidelity PCR master mix'),
        ('nt', K.MOLECULAR, R.STRUCTURAL, 'Nucleotides from the same PCR master mix'),
        ('buffer', K.CONDITION, R.CONDITION, 'Buffer from the same PCR master mix and added water'),
        ('n70x', K.OLIGO, R.STRUCTURAL, 'N70X primer contribution to the Hi-C PCR mixture'),
        ('n50x', K.OLIGO, R.STRUCTURAL, 'N50X primer contribution to the Hi-C PCR mixture'),
    ], states={
        "n50x": indexed_primer_scene("N50X", "hic"),
        "n70x": indexed_primer_scene("N70X", "hic"),
    })
    b.op('gdna_pcr', 'Amplify the Hi-C ligation reaction with N70X and N50X (10–18 cycles)',
         S.PCR, gdna_pcr,
         geometry=PCRGeometry.unavailable(
             b.x.state,
             reason='Table S7 establishes both primer families. The assigned members and occupied '
                    'contacts on the P5-adapted genomic DNA remain open.',
         ),
         product='Amplified Hi-C library reaction before SPRI purification',
        state=primer_bounded_product(g.materials['gdna_pcr_mix_n50x'].state,
                                     g.materials['gdna_pcr_mix_n70x'].state,
                                     p5_product_view.strands['retained genomic interval'].segs))
    b.clean('hic_library_clean', '0.7× SPRI, elute the Hi-C library')
    hic = b.x
    b.x = cdna
    b.clean('cdna_wash', 'Wash the captured cDNA beads twice with B&W, Tween and RNase inhibitor')
    b.clean('cdna_tris_wash', 'Wash the retained cDNA beads with Tris, Tween and RNase inhibitor')
    b.clean('cdna_water_wash', 'Wash the retained cDNA beads with RNase-free water before template switching')
    tso=mix(b,'tso','ONEsourceTSOpremixdescribed200ul, listed22+44+44+88+5.5+11+5.5=220ul; exactdoseunassembled',[('enzyme',K.CATALYST,R.CATALYST,'Actual11ulMaximaHMinus'),('nt',K.MOLECULAR,R.STRUCTURAL,'Actual22ul10mMdNTP'),('oligo',K.OLIGO,R.STRUCTURAL,'Table S7 template-switching oligo from this premix'),('inhibitor',K.CATALYST,R.CATALYST,'Actual5.5ulinhibitor'),('buffer',K.CONDITION,R.CONDITION,'Actual44ul5xbuffer/44ulFicoll/88ulwater')], states={'oligo': tso_primer_scene()})
    switched = Scene()
    switch_end = role("Template-switch-derived end; copied register unresolved")
    switched.strand("Bead-bound cDNA", (*cdna_prefix, switch_end),
                    label="INFERRED — selected on-bead template-switched cDNA")
    sequence_copy = tuple(replace(segment, note="Sequence copied from the original primer's biotin-dT")
                          if segment.name == "Biotin-dT" else segment for segment in cdna_prefix)
    copied_span = Scene.duplex([*sequence_copy, switch_end], on=cdna_insert.name,
                               unpaired=(switch_end.name + "'",),
                               label="INFERRED — amplified cDNA interval carrying the RT-derived UMI")
    copied_span.note("top", "Biotin marks the original primer. The displayed sequence interval "
                     "does not place biotin on copied PCR strands.")
    b.op('tso', 'Template-switch the recovered bead-bound cDNA', S.TEMPLATE_SWITCHING, tso,
         product='Selected switched cDNA still on the same beads', state=switched)
    g.annotate(SourceDiscrepancy(
        'tso', 'Volume of the on-bead template-switching mixture',
        (SourceClaim('Associated STAR Methods, RNA library generation, PMC13509204 line 284',
                     'The written resuspension volume is 200 µL.'),
         SourceClaim('Same Methods paragraph, listed component volumes',
                     'The listed reagent volumes sum to 220 µL.')),
        'Represent one preparation containing the named components and the retained beads.',
        'Both values describe the mixture before the on-bead reaction.',
        'The actual mixture volume and transferred amounts of its components remain unassigned.',
        slot=AnnotationSlot.AFTER_WORKFLOW,
    ))
    b.clean('tso_wash','400ulTris/Tweenthenwater')
    b.op('prepare_cdna_pcr','220ulbeadPCRstock110ul2xKAPAHiFiHotStart/8.8ul10uMprimer1and2/92.4ulwater',S.GENERIC,pcrmix(b,'cdna_pcr_mix','ONEactualsource220ulKAPApreparedPCRstock;8.8uleachprimerinterpretationunassembled'), state=b.x.state)
    b.split('cdna_50ul','Source50ulbeadPCRmixturepertube, selectedone','Actual50ulPCRinput','ActualotherbeadPCRallocations/stock, number/poolingscheduleunassembled')
    initial_pcr_source = 'Associated STAR Methods, RNA library generation, PMC13509204 line 284'
    selected = b.x
    initial_ports = components(b, 'cdna_pcr5_inventory', selected, [
        ('forward', K.OLIGO, R.STRUCTURAL, 'Primer 1 in the selected aliquot'),
        ('reverse', K.OLIGO, R.STRUCTURAL, 'Primer 2 in the selected aliquot'),
        ('enzyme', K.CATALYST, R.CATALYST, 'KAPA polymerase in the selected aliquot'),
        ('dntps', K.MOLECULAR, R.STRUCTURAL, 'dNTPs in the selected aliquot'),
        ('template', K.MOLECULAR, R.TEMPLATE, 'Bead-bound cDNA in the selected aliquot'),
    ], states={'template': selected.state})
    initial_template = initial_ports[-1][0]
    b.x = initial_template
    b.op('cdna_pcr5', 'Amplify the selected cDNA aliquot for five cycles',
         S.PCR, (*initial_ports[:-1], b.cond('cdna_pcr5_program', 'Published five-cycle program')),
         geometry=PCRGeometry.unavailable(
             initial_template.state, reason='The selected aliquot still contains the bead-bound switched cDNA. '
                                             'The two supplied primers are identified by role, while their '
                                             'orders and occupied contacts remain unresolved.'),
         product='Amplified cDNA and reaction remnants before the beads are removed',
         state=copied_span)
    g.declare_reviewed_scope(('cdna_pcr5_inventory_components', 'cdna_pcr5_program', 'cdna_pcr5'),
                             initial_pcr_source)
    free=g.product('free_cdna_pcr','ActualPCRproductseparatedfrombeads, carriedreactioncomponents',
                   K.MOLECULAR,state=b.x.state,inferred=True)
    beads=g.product('post_pcr_beads','Actualseparatedbeads/residualclasses',K.MOLECULAR)
    g.react('release_pcr','SourcePCRproductseparatedfrombeads BEFOREqPCR',S.SPLIT,((b.x,R.TEMPLATE),),(free,beads));g.mark_terminal(Terminal(beads.id,Disposition.UNRESOLVED,'BeadsnotimplicitlyreturnedtoqPCR.'));b.x=free
    b.op('sybr','AddSYBRGreen1xfinal',S.GENERIC,(b.stock('sybr_stock','ActualSYBRGreen',K.MOLECULAR,R.STRUCTURAL),),state=b.x.state)
    qpcr_source = 'Associated STAR Methods, RNA library generation after the initial five PCR cycles'
    stock = b.x
    qpcr_template = g.product('cdna_qpcr_template', 'Post-bead cDNA pool carrying the initial PCR mixture',
                              K.MOLECULAR,state=stock.state)
    contributors = [
        ('forward', K.OLIGO, R.STRUCTURAL, 'Carried first cDNA primer species'),
        ('reverse', K.OLIGO, R.STRUCTURAL, 'Carried second cDNA primer species'),
        ('polymerase', K.CATALYST, R.CATALYST, 'Carried KAPA polymerase'),
        ('dntps', K.MOLECULAR, R.STRUCTURAL, 'Carried dNTPs'),
    ]
    supplied = [
        (g.product('cdna_qpcr_' + suffix, label, kind), role)
        for suffix, kind, role, label in contributors
    ]
    g.react('cdna_qpcr_inventory', 'Identify the already-present amplification components',
            S.GENERIC, ((stock, R.TEMPLATE),),
            (qpcr_template, *(material for material, _ in supplied)),
            changes_molecule=False, source=qpcr_source)
    b.x = qpcr_template
    qpcr_conditions = b.cond('cdna_qpcr_program',
        'Source 15-cycle maximum with fluorescence plateau stop and final extension')
    b.op('cdna_qpcr', 'Amplify the recovered cDNA with SYBR monitoring and stop at plateau',
         S.PCR, (*supplied, qpcr_conditions), geometry=PCRGeometry.unavailable(
             qpcr_template.state, reason='The cDNA primer orders and occupied contacts remain open.'),
         product='Amplified cDNA pool for Nextera XT preparation',state=copied_span)
    b.clean('cdna_amplicon_clean', '0.6× SPRI recovery of the amplified cDNA')
    b.split('xt_2ng','Actual2ngcDNAstockaliquot/diluteto5ul','Actual2ngXTinput','ActualuntransferredcDNAstock/otherPCRallocations')
    umi = b.x.state.strands['top'].segs[1]
    tag_view = Scene()
    tag_view.strand("Selected tagmented cDNA", [
        role("Inserted tag arm; occupied sequence unresolved"),
        umi,
        Segment("Unassigned interval adjacent to the retained UMI", "X" * 6, placeholder=True),
        cdna_insert,
        role("Opposite arm; strand and gap unresolved"),
    ], label="INFERRED — selected cDNA fragment retaining its RT-primer UMI")
    xt_stock = g.input('xt_mix', 'Source Nextera XT Amplicon Tagment Mix', K.MOLECULAR)
    loaded = components(b, 'xt_mix_inventory', xt_stock, [
        ('transposase', K.CATALYST, R.CATALYST, 'Catalytic contribution of the loaded stock'),
        ('adapter', K.ADAPTER, R.STRUCTURAL, 'Loaded adapter contribution of the same stock'),
    ])
    b.op('xt_tagment', 'Tagment the selected native cDNA using the named Nextera XT mix',
         S.TAGMENTATION, (*loaded, b.cond('xt_buffer','Source Tagment DNA buffer')),
         product='Tagmented cDNA and co-present reagent mixture', state=tag_view)
    xt_source = 'Published-associated STAR Methods, PMC13509204 JATS line 284, RNA library generation'
    nt = g.input('xt_nt', '5 µL Nextera XT neutralization buffer, 5 min at room temperature',
                 K.CONDITION, source=xt_source)
    stopped = g.product('xt_stop_product', 'Neutralized tagmentation mixture retained for indexing',
                        K.MOLECULAR, state=b.x.state, inferred=True)
    g.react('xt_stop', 'Stop tagmentation and retain the whole mixture for indexing',
            S.QUENCHING, ((b.x, R.TEMPLATE), (nt, R.CONDITION)), (stopped,),
            changes_molecule=False, source=xt_source)
    b.x = stopped
    xt_primers = mix(b, 'xt_pcr_mix', 'One published 25 µL XT PCR mixture', [
        ('enzyme', K.CATALYST, R.CATALYST, 'DNA polymerase carried in 15 µL PCR master mix'),
        ('nt', K.MOLECULAR, R.STRUCTURAL, 'Nucleotides carried in the same PCR master mix'),
        ('buffer', K.CONDITION, R.CONDITION, 'Buffer carried in the same PCR master mix and added water'),
        ('n50x', K.OLIGO, R.STRUCTURAL, 'N50X primer contribution to the prepared PCR mixture'),
        ('n70x', K.OLIGO, R.STRUCTURAL, 'N70X primer contribution to the prepared PCR mixture'),
    ], states={
        "n50x": indexed_primer_scene("N50X", "rna"),
        "n70x": indexed_primer_scene("N70X", "rna"),
    })
    xt_program = g.input(
        'xt_index_program', '95 °C for 30 s, then 12 cycles with 95 °C for 10 s, '
        '55 °C for 30 s and 72 °C for 30 s. The source also gives a 5 min 72 °C hold.',
        K.CONDITION, source=xt_source,
    )
    b.op('xt_pcr', 'Amplify the stopped Nextera XT cDNA tagmentation reaction', S.PCR, (*xt_primers, (xt_program, R.CONDITION)),
         geometry=PCRGeometry.unavailable(
             b.x.state,
             reason='Table S7 establishes both primer families. The assigned members and occupied '
                    'contacts on the actual tagmented cDNA remain open.',
         ),
         product='Amplified RNA-library reaction mixture before SPRI purification',
         state=primer_bounded_product(g.materials['xt_pcr_mix_n50x'].state,
                                      g.materials['xt_pcr_mix_n70x'].state,
                                      complement_segments(tag_view.strands['Selected tagmented cDNA'].segs[1:-1])))
    b.clean('rna_library_clean', '0.7× SPRI final RNA library')
    rna = b.x
    g.declare_reviewed_scope(
        ('cdna_amplicon_clean_condition', 'cdna_amplicon_clean', 'xt_2ng', 'xt_mix', 'xt_mix_inventory_components', 'xt_buffer',
         'xt_tagment', 'xt_nt', 'xt_stop', 'xt_pcr_mix_stock', 'xt_pcr_mix_components',
         xt_program.id, 'xt_pcr', 'rna_library_clean_condition', 'rna_library_clean'), xt_source,
    )
    methods = 'Associated PMC13509204 STAR Methods, '
    g.declare_reviewed_scope(
        ('source', 'fa_condition', 'fa', 'glycine1', 'qfa', 'dsg_condition', 'dsg',
         'glycine2', 'qdsg', 'fix_wash_condition', 'fix_wash', 'lysis', 'permeabilize',
         'perm_stop_buffer', 'stop_permeabilization', 'sds_heat_buffer', 'sds_heat',
         'sds_quench_buffer', 'sds_quench', 'perm_wash_condition', 'perm_wash'),
        methods + 'Sample handling and fixation/permeabilization, lines 250 and 258.',
    )
    g.declare_reviewed_scope(
        ('initial_rt_stock', 'initial_rt_components', 'rt', 'rt_wash_condition', 'rt_wash'),
        methods + 'In situ reverse transcript, line 262, with the Table S7 RT primer order.',
    )
    g.declare_reviewed_scope(
        ('dpnii', 'ddei', 'hinfi', 'digest_buffer', 'digest', 'digest_wash_condition',
         'digest_wash', 'pol_i', 'fill_nt', 'fill_buffer', 'fill', 'fill_wash_condition',
         'fill_wash', 'contact_ligase', 'contact_buffer', 'contact', 'post_sds_condition',
         'post_sds', 'post_sds_quench_buffer', 'post_sds_quench'),
        methods + 'In situ Hi-C, line 266. Scope covers the reported preparations and sequence '
        'of operations. Exact genomic junctions remain open.',
    )
    g.declare_reviewed_scope(
        ('pre_tn5_washmix_stock', 'pre_tn5_washmix_components', 'pre_tn5_wash',
         'loaded_tn5_stock', 'loaded_tn5_components', 'tn5_buffer', 'tn5', 'edta',
         'tn5_stop', 'tn5_wash_condition', 'tn5_wash'),
        methods + 'In situ Hi-C, line 268, and transposome assembly, line 246. '
        'The scope covers the named B-only loaded stock and workup.',
    )
    for axis in ('a', 'b'):
        g.declare_reviewed_scope(
            (f'barcode_{axis}_stock', f'select_barcode_{axis}', f'channel_{axis}_components',
             f'barcode_{axis}', f'wash_barcode_{axis}_condition', f'wash_barcode_{axis}'),
            methods + 'In situ barcoding, line 272, with the Table S7 barcode orders. '
            'The annealed stock remains distinct from the unresolved occupied tissue junction.',
        )
    g.declare_reviewed_scope(
        ('dapi_stock', 'dapi'), methods + 'In situ barcoding and DAPI staining, line 272.',
    )
    g.declare_reviewed_scope(
        ('pk', 'roi_lysis', 'roi_lyse', 'collect_roi_lysate', 'roi_overnight_condition',
         'hold_roi_lysate', 'lysate_purify_condition', 'lysate_purify', 'c1', 'c1_buffer',
         'partition', 'gdna_purify_condition', 'gdna_purify'),
        methods + 'Tissue lysis and gDNA/cDNA separation, line 276.',
    )
    g.declare_reviewed_scope(
        ('dna_denature_condition', 'gdna_denature', 'p5_splint_stock', 'select_adapter',
         'p5_master_stock', 'p5_master_components', 'p5_adapter_components', 'p5_ligate',
         'gdna_pcr_mix_stock', 'gdna_pcr_mix_components', 'gdna_pcr',
         'hic_library_clean_condition', 'hic_library_clean'),
        methods + 'Hi-C library generation, line 280, and issue-version Table S7. '
        'The exact splint register and assigned index members remain open.',
    )
    g.declare_reviewed_scope(
        ('cdna_wash_condition', 'cdna_wash', 'cdna_tris_wash_condition', 'cdna_tris_wash',
         'cdna_water_wash_condition', 'cdna_water_wash', 'tso_stock', 'tso_components', 'tso',
         'tso_wash_condition', 'tso_wash', 'cdna_pcr_mix_stock', 'cdna_pcr_mix_components',
         'prepare_cdna_pcr', 'cdna_50ul', 'release_pcr', 'sybr_stock', 'sybr',
         'cdna_qpcr_inventory', 'cdna_qpcr_program', 'cdna_qpcr'),
        initial_pcr_source + '. Reagent presence and operation order only; the reported '
        'mixture quantities and actual primer contacts retain their stated limits.',
    )
    qc_source = 'Published spatial Hi-C/RNA Methods, Sequencing, PMC13509204'
    d5000 = g.input('d5000_screentape', 'Agilent D5000 ScreenTape assay',
                    K.CONDITION, source=qc_source)
    g.declare_reviewed_scope((d5000.id,), qc_source)
    run_source = 'Published PMC13509204 Methods, library QC and NGS, JATS line 288'
    platform = g.input('novaseq_x_plus', 'Illumina NovaSeq X Plus', K.CONDITION, source=run_source)
    g.declare_reviewed_scope((platform.id,), run_source)
    for name, start in (('hic', hic), ('rna', rna)):
        kept = g.product(name + '_qc_selected', 'Production stock after analytical allocation',
                         K.MOLECULAR, state=start.state, inferred=start.inferred)
        aliquot = g.product(name + '_qc_remainder', 'Separate aliquot for D5000 analysis',
                            K.QC, state=start.state, inferred=start.inferred)
        g.react(name + '_qc', 'Allocate a separate library aliquot for sizing and quantification',
                S.SPLIT, ((start, R.TEMPLATE),), (kept, aliquot),
                changes_molecule=False, source=qc_source)
        result = g.product(name + '_qc_result', 'Measured size distribution and concentration',
                           K.QC)
        g.react(name + '_qc_measure', 'Measure the analytical aliquot by D5000 ScreenTape',
                S.GENERIC, ((aliquot, R.TEMPLATE), (d5000, R.CONDITION)), (result,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material is used for QC.'))
        g.declare_reviewed_scope((name + '_qc', name + '_qc_measure'), qc_source)
        lib = g.product(name + '_library', 'Separate ' + name + ' sequencing library', K.LIBRARY,
                        state=kept.state, inferred=kept.inferred)
        load_step = name + '_load'
        g.react(load_step, 'Submit the retained library to NovaSeq X Plus',
                S.GENERIC, ((kept, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((load_step, lib.id), run_source)
        read_uses = {
            'hic': {
                'Read 1': 'Genomic sequence for contact mapping.',
                'Read 2': 'For linker-filtered reads, the authors’ splitter takes spatial '
                          'barcodes B and A from bases 23–30 and 61–68, and the second '
                          'genomic sequence from base 118 onward.',
            },
            'rna': {
                'Read 1': 'Transcript-derived sequence for expression mapping.',
                'Read 2': 'For linker-filtered reads, the authors’ splitter takes spatial '
                          'barcodes B and A from bases 23–30 and 61–68, and the RNA UMI '
                          'from bases 99–108.',
            },
        }[name]
        experiment, run = MOUSE_BRAIN_RUNS[name]
        g.sequence(lib, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses=read_uses,
            limitation=f'The manuscript reports paired 150-base acquisition. Mouse-brain replicate 1 '
                       f'archive {experiment} ({run}) confirms the paired library and instrument. '
                       'Exact primer sites, index reads and replicate pooling remain unassigned.',
        ))
    for step, prefix in (("gdna_pcr", "gdna_pcr_mix"), ("xt_pcr", "xt_pcr_mix")):
        for family in ("N50X", "N70X"):
            stock = g.materials[f"{prefix}_{family.lower()}"]
            g.annotate(DetailView(
                step, f"{family} primer family in the prepared mixture",
                "Table S7 provides the ordered family members. The sample assignment "
                "and occupied template site remain open.",
                state=stock.state,
            ))
    g.add_source_item(SourceItem(
        'mixture_limits', 'Unresolved TSO, reverse-transcription and P5 ligation formulations',
        'The TSO paragraph gives a different resuspension volume from its component sum. '
        'The reverse-transcription nucleotide convention and the P5 master mix ATP allocation '
        'remain open. The listed non-ATP components account for 70 µL of the reported '
        '80 µL P5 master. This leaves 10 µL unassigned. Table S7 supplies the stock '
        'orders, and the P5 splint N10 function remains unassigned.',
    ))
    return g

def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    page_title = "Spatial Hi-C-RNA"
    hic = graph.sequencing["hic_library"]
    rna = graph.sequencing["rna_library"]
    start = graph.materials["gdna_supernatant"]
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ("gdna_denature_product", "Separate the recovered DNA duplex strands",
         "The selected genomic strand feeds the P5 splint reaction."),
        ("p5_ligate_product", "Attach the supplied P5 splint adapter",
         "The stock has a phosphorylated end. The occupied genomic position and sealed bond remain open."),
        ("hic_library", "Amplify and recover the Hi-C library",
         "The selected duplex ends come from the printed primer families. Exact precursor contacts and index members remain open."),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    rna_start = graph.materials["bound_cdna"]
    retained_rna = Workflow(MolecularState(rna_start.label, tuple(rna_start.state.rows())), track_graph=False)
    for key, title, caption in (
        ("tso_product", "Template-switch the captured cDNA",
         "The selected first strand retains the 5′ UMI-bearing RT primer."),
        ("free_cdna_pcr", "Amplify the cDNA and separate copies from the beads",
         "The drawn copies retain the RT-primer sequence interval. The monitored PCR uses these products."),
        ("xt_tagment_product", "Tagment the selected amplified cDNA",
         "The selected class carries the original RT-primer UMI and a transcript-derived interval. Its tag junctions remain open."),
        ("rna_library", "Amplify and recover the RNA library",
         "Expression reads use the transcript. Read 2 identifies the extracted RNA UMI and spatial barcodes."),
    ):
        output = graph.materials[key]
        retained_rna.react(title, output.state.rows(), name=output.label, note=caption)
    hic_experiment, hic_run = MOUSE_BRAIN_RUNS["hic"]
    rna_experiment, rna_run = MOUSE_BRAIN_RUNS["rna"]
    return "\n".join((
        head(page_title),
        f'<main class="wrap"><h1>{page_title}</h1>',
        '<p><a href="01_spatial-hi-c-rna.html">Research notes</a></p>',
        info("The two workflows follow the separate DNA and RNA fractions. Table S7 establishes the P5 stock. Occupied contacts and sequencing-primer geometry remain open."),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The chromatin contact and expression libraries use paired 150-base reads '
        'on NovaSeq X Plus.</p>',
        '<p>The mouse-brain replicate 1 archive records both libraries as paired NovaSeq X Plus. '
        f'<a href="https://www.ncbi.nlm.nih.gov/sra/{hic_run}">Hi-C ({hic_experiment})</a> has eight run records. '
        f'<a href="https://www.ncbi.nlm.nih.gov/sra/{rna_run}">RNA ({rna_experiment})</a> has one. '
        'The archive metadata leave the stored field lengths open.</p>',
        '<h3>Hi-C readout</h3>',
        read_spec_table((
            read_spec("Read 1", hic.read_lengths["Read 1"], hic.read_uses["Read 1"], "include"),
            read_spec("Read 2", hic.read_lengths["Read 2"], hic.read_uses["Read 2"], "extract_then_include"),
        ), hic.limitation),
        '<h3>RNA readout</h3>',
        read_spec_table((
            read_spec("Read 1", rna.read_lengths["Read 1"], rna.read_uses["Read 1"], "include"),
            read_spec("Read 2", rna.read_lengths["Read 2"], rna.read_uses["Read 2"], "extract"),
        ), rna.limitation),
        "<h2>Hi-C library from the genomic DNA supernatant</h2>",
        workflow_panel(retained),
        '<details><summary>Full Hi-C library preparation and loading</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "hic_library", stop_steps={"partition"})),
        '</details>',
        '<details><summary>Shared tissue preparation and separation of the two fractions</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "gdna_supernatant")), '</details>',
        '<details><summary>RNA library from the captured cDNA</summary>',
        workflow_panel(retained_rna),
        '</details><details><summary>Full RNA library preparation and loading</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "rna_library", stop_steps={"partition"})),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('RTbeforecontactdigest',g.steps['digest'].inputs[0].material,'rt_wash_kept');c('ContactbeforeTn5',g.steps['post_sds'].inputs[0].material,'contact_product');c('ActualC1twofractions',set(g.steps['partition'].outputs),{'bound_cdna','gdna_supernatant'});c('HiCusesactualsupernatant',g.steps['gdna_purify'].inputs[0].material,'gdna_supernatant');c('RNAusesactualbeads',g.steps['cdna_wash'].inputs[0].material,'bound_cdna');c('PCR uses template from the selected 50 µL tube',g.steps['cdna_pcr5_inventory_components'].inputs[0].material,'cdna_50ul_selected');c('SYBRafterbeadseparation',g.steps['sybr'].inputs[0].material,'free_cdna_pcr');c('XTusesselected2ng',g.steps['xt_tagment'].inputs[0].material,'xt_2ng_selected');c('Barcodeloadselectedstock',g.steps['channel_a_components'].inputs[0].material,'barcode_a_loaded');c('TwophysicalNGSclasses',set(g.sequencing),{'hic_library','rna_library'});c('OneactualKAPAstock',g.steps['cdna_pcr_mix_components'].inputs[0].material,'cdna_pcr_mix_stock');
    qpcr_inventory = g.steps['cdna_qpcr_inventory']
    c('RT primer UMI is retained in the captured, switched and released cDNA classes',
      tuple(g.materials[material].state.strands[strand].segs[1].feature.id
            for material, strand in (('rt_product', 'Primer-bearing cDNA'),
                                     ('bound_cdna', 'Primer-bearing cDNA'),
                                     ('tso_product', 'Bead-bound cDNA'),
                                     ('free_cdna_pcr', 'top'))),
      ('spatial_hic_rna.rna_umi',) * 4)
    c('The retained genomic strand continues from the duplex through P5 ligation',
      g.materials['gdna_supernatant'].state.strands['top'].segs,
      g.materials['p5_ligate_product'].state.strands['retained genomic interval'].segs)
    template = g.materials['free_cdna_pcr'].state.strands['top'].segs[1]
    c('The selected RT UMI persists through tagmentation and indexing',
      [segment.feature.id for material, strand in (
          ('xt_tagment_product', 'Selected tagmented cDNA'), ('rna_library', 'top'))
       for segment in g.materials[material].state.strands[strand].segs
       if segment.feature and segment.feature.role == 'umi'],
      [template.feature.id, template.feature.id])
    c('Monitored amplification uses only carried components and its thermal program',
      (qpcr_inventory.inputs[0].material,
       {port.material for port in g.steps['cdna_qpcr'].inputs if port.role != R.CONDITION}),
      ('sybr_product', set(qpcr_inventory.outputs)))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.cell.2026.07.039_PMC13509204.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.cell.2026.07.039')):
        t=p.read_text();c('OriginalgDNAfraction','supernatant (containing gDNA)'in t,True);c('OriginalBonlytransposome','For Hi-C, Tn5 was assembled with Tn5MErev/ME-B only'in t,True);c('Originalbeadproductseparation','product was separated from beads'in t,True)
    workbook = p.with_name("1-s2.0-S0092867426008718-mmc8.xlsx.txt")
    if have(c, Source(workbook, TABLE_S7)):
        orders = {name.strip(): order for name, order in
                  (line.split("\t", 1) for line in workbook.read_text().splitlines()
                   if "\t" in line)}
        rt_order = rt_primer_scene().strands["RT primer"].segs
        c("Table S7 RT primer modified order", "".join(orders["RT Primer"].split()),
          "/5Phos/" + rt_order[0].top + rt_order[1].top + "/iBiodT/"
          + rt_order[3].top + rt_order[4].top)
        tso_order = tso_primer_scene().strands["TSO"].segs
        c("Table S7 TSO modified order", orders["TSO Primer"],
          tso_order[0].top + "rGrG+G")
        c("Table S7 S5MEA_N10 modified order", orders["S5MEA_N10"],
          "/5AmMC12/" + P5_MEA_HANDLE + "N" * 10 + "/3AmMO/")
        c("Table S7 SL_P5_rc modified order", orders["SL_P5_rc"],
          "/5Phos/" + P5_SL + "/3AmMO/")
        for family, side, members in (
                ("N50X", 5, range(501, 505)), ("N70X", 7, range(701, 707))):
            lane = indexed_primer_scene(family, "hic").strands[family]
            for member in members:
                key = f"P{side} (N{member}) (index i{side})"
                ordered = orders[key]
                start = len(lane.segs[0].top)
                index = ordered[start:start + len(lane.segs[1].top)]
                c(f"Table S7 N{member} shared regions", ordered,
                  lane.segs[0].top + index + "".join(segment.top for segment in lane.segs[2:]))
        for axis, linker_number in (("a", 1), ("b", 2)):
            member = f"Barcode {axis.upper()}-1"
            barcode = spatial_barcode_stock(axis).strands[member]
            modification = "/5Phos/" if barcode.mod5 == "P" else ""
            c(f"Table S7 {member} modified order", orders[member],
              modification + "".join(segment.top for segment in barcode.segs))
            c(f"Table S7 linker {linker_number}", orders[f"Ligation linker {linker_number}"],
              LIGATION_LINKERS[axis])

    c('P5oligosfromactualselected10ul',g.steps['p5_adapter_components'].inputs[0].material,'p5_splint_10');c('BSAfromonewashbufferstock',g.steps['pre_tn5_washmix_components'].inputs[0].material,'pre_tn5_washmix_stock');c('LoadedTn5componentsfromonephysicalstock',g.steps['loaded_tn5_components'].inputs[0].material,'loaded_tn5_stock');c('NamedRTTSOandP5inventorytypedoligo',all(g.materials[k].kind==K.OLIGO for k in ('initial_rt_primer','tso_oligo','p5_adapter_sl','p5_adapter_mea')),True);c('Partialnotpublicready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
