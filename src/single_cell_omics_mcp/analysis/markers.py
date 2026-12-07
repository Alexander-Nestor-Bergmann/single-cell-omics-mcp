"""Marker genes for cell types of the adult human kidney cortex. Keys are the Cell Ontology names used
in the dataset.
"""

KIDNEY_CORTEX_PANEL: dict[str, list[str]] = {
    "epithelial cell of proximal tubule": ["LRP2", "CUBN", "SLC34A1", "ALDOB", "GATM"],
    "kidney loop of Henle cortical thick ascending limb epithelial cell": [
        "UMOD",
        "SLC12A1",
        "CLDN16",
    ],
    "kidney loop of Henle descending limb epithelial cell": [
        "SLC14A2",
        "CRYAB",
        "TACSTD2",
        "SH3GL3",
    ],
    "kidney distal convoluted tubule epithelial cell": ["SLC12A3", "TRPM6", "PVALB"],
    "kidney connecting tubule epithelial cell": ["CALB1", "SLC8A1"],
    "renal principal cell": ["AQP2", "AQP3", "SCNN1G", "FXYD4"],
    "renal alpha-intercalated cell": ["SLC4A1", "ADGRF5", "KIT", "ATP6V0D2"],
    "renal beta-intercalated cell": ["SLC26A4", "INSRR", "ATP6V1B1"],
    "podocyte": ["NPHS1", "NPHS2", "PODXL", "WT1"],
    "parietal epithelial cell": ["CLDN1", "CFH", "ALDH1A2"],
    "mesangial cell": ["PDGFRB", "ITGA8", "ACTA2", "TAGLN"],
    "kidney capillary endothelial cell": ["PECAM1", "EMCN", "KDR", "FLT1"],
    "T cell": ["CD3D", "CD3E", "TRAC", "IL7R"],
    "natural killer cell": ["NKG7", "GNLY", "KLRD1", "KLRF1"],
    "B cell": ["MS4A1", "CD79A", "CD79B"],
    "mononuclear phagocyte": ["CD68", "LYZ", "C1QB", "CD14"],
}
