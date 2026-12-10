# Data for Figure 1B

## `TNNT2_HUMAN_P45379-6.fasta`

The amino acid sequence of human cardiac troponin T (gene *TNNT2*), UniProt accession [P45379](https://www.uniprot.org/uniprotkb/P45379), isoform 6 (`P45379-6`). One sequence, 288 residues, in FASTA format with 60 residues per line. The header is the UniProt header.

This is the adult cardiac isoform, and it is the sequence the paper's residue numbers refer to. The initiator methionine is residue 1. In this numbering:

- the linker shown in Fig. 1B is residues 150–213;
- the two labelling sites of the TnT<sub>153,213</sub> construct, A153 and A213, are both alanine in the wild type;
- the glutamate removed in the ΔE160 variant is residue 160, the first of four consecutive glutamates (160–163).

The notebook checks these residues when it reads the file, so a different isoform cannot be swapped in by accident. The UniProt canonical sequence (`P45379-1`, 298 residues) carries ten extra residues in the N-terminal region, which shifts every residue number after them by ten.

## How the prediction is made

Disorder is predicted with [metapredict](https://github.com/idptools/metapredict) using the V3 network (`metapredict.predict_disorder(sequence, version="V3", return_domains=True)`), with every other setting left at its default. The per-residue score is the line in the panel. The shaded regions are the disordered domains metapredict returns, which it finds by thresholding and smoothing the score, and by discarding disordered stretches shorter than 12 residues.

The prediction is for the isolated chain. It knows nothing about troponin I, troponin C, tropomyosin or actin.

## References

- Emenecker, R. J., Griffith, D. & Holehouse, A. S. Metapredict: a fast, accurate, and easy-to-use predictor of consensus disorder and structure. *Biophys. J.* **120**, 4312–4319 (2021).
- Emenecker, R. J., Griffith, D. & Holehouse, A. S. Metapredict V2: An update to metapredict, a fast, accurate, and easy-to-use predictor of consensus disorder and structure. *bioRxiv* 2022.06.06.494887 (2022).
