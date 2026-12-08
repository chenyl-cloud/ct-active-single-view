# Dataset, integrity, and attribution

## Source

Alexander Meaney, Fernando Silva de Moura, Markus Juvonen, and Samuli Siltanen (2023). *Helsinki Tomography Challenge 2022 (HTC2022) open tomographic dataset*, version 1.4.0. Zenodo. DOI `10.5281/zenodo.8041800`. [Dataset record](https://doi.org/10.5281/zenodo.8041800) · [Challenge and dataset paper](https://doi.org/10.3934/ammc.2023010)

| Official archive | MD5 from the release record | Use |
|---|---|---|
| `htc2022_teaching_data.zip` | `185a0ad518e4c6cd9c4153f6060ef327` | The five teaching discs, a geometry reference, and scoring masks |
| `htc2022_test_data.zip` | `d3ec3cac33ee3872329a466b19ae8146` | Measured projections and the full-angle masks for 21 competition discs |

The recorded test archive was 109,762,897 bytes with SHA-256 `8a19e3ef853a96d21bdf411e4846012218a7258bc5260fc8cf5aa908f395f9bf`. The holdout importer decodes each `htc2022_<disc>_full.mat` sinogram. It keeps the test archive intact for the later scoring step. The score process uses the full-angle `htc2022_<disc>_recon_fbp_seg.mat` member for each disc. [Teaching data manifest](../results/G1-001/teaching-manifest.tsv) · [Holdout import record](../results/G3-001/ingest.json)

## Data and figure attribution

The teaching and competition case figures are adaptations of HTC2022 v1.4.0 by Meaney, Silva de Moura, Juvonen, and Siltanen. The adaptations include limited-angle reconstruction, local crop and overlay, model fitting, angle selection, and plotting of the measured projection and residuals. The result tables derive from these measurements and full-angle reference labels. Both the source dataset and these derived figures and tables are attributed under Creative Commons Attribution 4.0 International. [Teaching-disc figure](../figures/g2_ta_case.png) · [Competition-disc figure](../figures/g3_01a_case.png) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

The [MIT license](../LICENSE) covers the original software in this repository. The dataset bibliography is separate from the software's [citation metadata](../CITATION.cff).
