"""Reviewed BindingDB assay IDs and conservative fallbacks for unreviewed variants."""
import re

# Keep assay mechanism separate from eligibility for the single-mutant dataset.
REVIEW = {
    "10560_1": ("exchange", "G12C/C118A description conflicts with G12D target"),
    "10844_2": ("binding", "GDP-loaded G12D, Cy5 tracer displacement"),
    "11110_1": ("covalent", "Covalent labeling; G12C protocol"),
    "11445_1": ("cellular", "AGS cells, ERK phosphorylation"),
    "12166_1": ("exchange", "SOS and fluorescent GDP exchange"),
    "12197_1": ("binding", "GTP-Red binding kit"),
    "12223_2": ("exchange", "C118A plus G12C or G12D"),
    "12318_1": ("binding", "G12D, KRPep-2d TR-FRET"),
    "12318_2": ("exchange", "G12D with C118A"),
    "12940_1": ("binding", "G12D, KRPep-2d TR-FRET"),
    "12940_2": ("exchange", "G12D with C118A"),
    "12946_2": ("interaction", "KRAS-BRAF interaction with CYPA"),
}
HOLD = {"10560_1", "12223_2", "12318_2", "12940_2"}


def classify(assay_id, text):
    if assay_id in REVIEW:
        return REVIEW[assay_id][0]
    s = text.lower()
    if re.search(r'\bp[- ]?erk(?:1|2|1/2)?\b|phosphorylation of erk|\bcells?\b|proliferation|viability', s):
        return "cellular"
    if "covalent" in s:
        return "covalent"
    if any(k in s for k in ("nucleotide exchange", "gdp exchange", "sos1-mediated",
                             "sos-mediated", "bodipy")):
        return "exchange"
    if any(k in s for k in ("binding", "tr-fret", "trfret", "htrf")):
        return "binding"
    return "biochem_unspecified" if "biochemical" in s else "unknown"


def annotate(df):
    text = df.ASSAY_NAME.fillna("") + " | " + df.DESCRIPTION.fillna("")
    df["assay_class"] = [classify(k, s) for k, s in zip(df.ENTRYID_ASSAYID, text)]
    df["eligible"] = (~df.ENTRYID_ASSAYID.isin(HOLD) &
                      df.assay_class.isin(["binding", "exchange", "cellular"]))
