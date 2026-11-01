# Deep analyses of steady state 5'-capped RNA stoichiometries reveal parsimonious TSS co-deployments and their disruption in cancers

> Meduri Ruthwick, Aditi Lakshmi Satish, Umashankar Singh*
>
> HoMeCell Lab, Department of Biological Sciences and Engineering,
> Indian Institute of Technology Gandhinagar, Gujarat 382055, India.
>
> \* Correspondence: [usingh@iitgn.ac.in](mailto:usingh@iitgn.ac.in)

---

## Abstract

Selective deployments of multiple transcription start sites is a major regulatory feature of human transcriptomes. CAGE and PRO-cap data exhibit a near-universal energy-conserving TSS usage pattern which is disrupted in cancers. TSS usages seem selectively sensitive to gene function, futile upstream transcription, and cellular biosynthetic states. We propose that the resource optimization in transcription initiation is an outcome of coordination between deployed sets of TSSs. Patterns in TSS usage can reveal mechanisms underlying TSS co-deployments. We test the possibility that some TSSs act like co-varying hubs of transcriptional activities for multiple other TSSs. Using deep analysis of CAGE data implemented through neural networks, we show that non-cancers implement transcription co-deployments through cores of TSSs which are relatively proximal to their start codons. These TSSs show enhancer-like transcription factor binding sites (TFBSs) profiles. A comparison with cancer CAGE data shows that this concentrated TSS core is disrupted in cancers with multiple distal TSSs replacing the proximal ones. We provide evidence that the non-cancer core TSSs are rich in YY1 and CTCF binding sites and associated with genes coding for transcription factors. The absence of these CAGE-derived patterns in otherwise highly similar PRO-cap data additionally suggests a cytoplasmic process intermediate between core and covariant TSSs. Our findings show that (i) the covariance of TSS deployment is sensitive to transcriptional resource cost, including futile upstream transcription, and (ii) the parsimonic design of TSS co-deployments depends on low futile upstream transcription for core TSSs in non-cancers, a mechanism grossly disrupted in cancers.

---

## Data Availability

| Resource | Availability |
|---|---|
| FANTOM CAGE data | Publicly available via [FANTOM5](https://fantom.gsc.riken.jp/5/) |
| CAGE scaled scores & derivatives | Satish et al., 2025 (unpublished; DOI: [10.64898/2025.12.22.696121](https://doi.org/10.64898/2025.12.22.696121)) |
| Autoencoder weights | Available upon request to the corresponding author |
| Latent vectors | Available upon request to the corresponding author |
| Exclusive TSS pair sets (N•N, N•C, C•C, C•N) | Supplementary Tables S5–S8 |

> **Note:** CURATED_CAGE_PEAKS, NORMAL_CAGE_DERIVATIVES, and
> CANCER_CAGE_DERIVATIVES are not distributed in this repository.
> Pre-trained model weights and latent vectors will be shared upon
> reasonable request.

---
## Implementation

All analyses are implemented in Python and organized as Jupyter notebooks for
reproducibility and transparency. The notebooks are ordered to follow the
analytical workflow described in the manuscript, from data preprocessing and analysis. For any another pipeline related queries please send a request to the corresponding author. 

---

## Keywords

`CAGE` `Transcription Start Site` `Transcriptional Covariance` `CTCF` `YY1` `Cancer`
`Denoising Autoencoder` `FANTOM5` `ePromoters` `CoPTrS`

---

## License

Code in this repository is released under the [MIT License](LICENSE).
Data and notebooks are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

---

## Contact

**Dr. Umashankar Singh** — [usingh@iitgn.ac.in](mailto:usingh@iitgn.ac.in)
HoMeCell Lab, IIT Gandhinagar
