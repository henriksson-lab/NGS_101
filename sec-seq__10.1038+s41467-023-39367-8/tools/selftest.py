#!/usr/bin/env python3
"""SEC-seq source transcription checks; absent source originals skip cleanly."""
from pathlib import Path
import re
import sys
H = Path(__file__).resolve().parent
ROOT = H.parents[1]
sys.path[:0] = [str(H), str(ROOT / "lib")]
from storage import data_root
import sec_seq as M
from checks import Check, Source, have

c = Check()
bundle = data_root() / "sources" / "sec-seq__10.1101+2022.08.25.505190"
guide = Source(bundle / "10x_CG000317_ChromiumNextGEMSingleCell3_v3.1_CellSurfaceProtein_RevE.pdf.txt", M.GUIDE)
article = Source(bundle / "s41467-023-39367-8_PMC10272111.xml.txt", M.SOURCE)
if have(c, guide, label="CG000317 complete final-product transcription"):
    text = re.sub(r"\s+", "", guide.path.read_text())
    products = re.findall(r"5[′’']-([A-Za-z0-9_-]+)-3[′’']", text)
    expanded = []
    for product in products:
        product = product.replace("cDNA_Insert", "X" * 40)
        product = re.sub(r"N(\d+)", lambda m: "N" * int(m[1]), product)
        expanded.append(product.replace("-", ""))
    start = text.index("ProtocolStep3.3–AdaptorLigation")
    end = text.index("LigationProduct", start)
    pn2000094 = text[start:end]
    c("PN-2000094 long strand matches the guide",
      f"5’-{M.GEX_ADAPTER_LONG}-3’" in pn2000094)
    c("PN-2000094 short strand matches the guide's reversed orientation",
      f"3’-{M.GEX_ADAPTER_SHORT[::-1]}-5’" in pn2000094)
    c("GEX endpoint matches a complete original guide product", M.RNA.top().replace("B", "N") in expanded)
    c("secretion endpoint matches a complete original guide product", M.SEC.top().replace(M.revcomp(M.ANTI_PE_BARCODE), "N" * len(M.ANTI_PE_BARCODE)).replace("B", "N") in expanded)
if have(c, article, label="published human ASC read lengths"):
    text = " ".join(article.path.read_text().split())
    match = re.search(r"(\d+) bp Read1, (\d+) bp i7 Index, (\d+) bp i5 Index, and (\d+) bp Read2", text)
    c("published complete four-read run located", match is not None)
    if match:
        run = tuple(map(int, match.groups()))
        for heading, *_ in M.FINAL_LIBRARIES:
            c(heading + " follows the source run", tuple(M.READ_LENGTHS[heading][role] for role in M.ROLES), run)
vendor = Source(data_root() / "sources" / H.parent.name / "totalseq-b-antibodies.html.txt",
                M.BIOLEGEND_BARCODE_URL)
if have(c, vendor, label="BioLegend TotalSeq-B0911 barcode table"):
    text = vendor.path.read_text()
    row = re.search(r"408113\s+0911\s+Phycoerythrin\s+PE001\s+"
                    r"([ACGT]{15})\s+10/28/2020", text)
    c("catalog 408113 row and dated barcode located", row is not None)
    if row:
        barcode = next(s for s in M.SEC if s.feature and s.feature.id == "sec_antibody")
        c("copied feature barcode is complementary to the vendor order", M.revcomp(barcode.top), row.group(1))
        spans = M.sp.feature_spans(M.SEC, M.SEC_SEQ_PRIMERS, M.READ_LENGTHS["Secretion-tag library"])
        c("the fixed vendor barcode sits at Read 2 cycles 11–25",
          [(span.read, span.cycle_start, span.cycle_end, span.feature.encoding)
           for span in spans if span.feature.id == "sec_antibody"],
          [("Read 2", 11, 25, "fixed")])
c.report()
