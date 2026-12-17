# Cancer study profiles

These 33 TCGA profiles are templates for separate research projects. Each provides a catalogue link and a design check. The files contain no study cohort, endpoint assignment or fitted model. A project code alone cannot confirm data availability, comparable outcomes or enough collection sites for the analysis.

## Choose a local workflow

With the [dependencies](../requirements.txt) installed, run the following from the project root. The example uses LUAD. Use any code in the table below and choose new destinations outside the checkout.

```sh
python -B -m genedock studies show LUAD
python -B -m genedock studies demo LUAD ../luad-demo
python -B -m genedock studies demo LUAD ../luad-demo-adaptive --adaptive
```

Open `index.html` in the chosen demo folder. The default compares four fixed models at five synthetic sites. The adaptive example uses eight synthetic sites to demonstrate selection among 13 candidates. All codes use the same 160 fictional profiles. The scores illustrate software behaviour and give no evidence for a particular cancer.

For your own cohort, follow the [local study guide](../docs/STUDIES.md) to specify the outcome, prepare and seal the inputs, configure the graph and check support. Use `studies run` for the four-model comparison or add `--adaptive` for the two selection rules. Open `share/index.html` after a research run. Review the share files before distribution and keep the receipt and the rest of `private/` local.

The [original breast benchmark](../results/index.html) and [published adaptive results](../adaptive/results/index.html) stay separate from local projects.

## Project catalogue

| Code | Project | Data catalogue |
| --- | --- | --- |
| [ACC](ACC.json) | Adrenocortical carcinoma | [TCGA-ACC](https://portal.gdc.cancer.gov/projects/TCGA-ACC) |
| [BLCA](BLCA.json) | Bladder urothelial carcinoma | [TCGA-BLCA](https://portal.gdc.cancer.gov/projects/TCGA-BLCA) |
| [BRCA](BRCA.json) | Breast invasive carcinoma | [TCGA-BRCA](https://portal.gdc.cancer.gov/projects/TCGA-BRCA) |
| [CESC](CESC.json) | Cervical squamous cell carcinoma and endocervical adenocarcinoma | [TCGA-CESC](https://portal.gdc.cancer.gov/projects/TCGA-CESC) |
| [CHOL](CHOL.json) | Cholangiocarcinoma | [TCGA-CHOL](https://portal.gdc.cancer.gov/projects/TCGA-CHOL) |
| [COAD](COAD.json) | Colon adenocarcinoma | [TCGA-COAD](https://portal.gdc.cancer.gov/projects/TCGA-COAD) |
| [DLBC](DLBC.json) | Diffuse large B-cell lymphoma | [TCGA-DLBC](https://portal.gdc.cancer.gov/projects/TCGA-DLBC) |
| [ESCA](ESCA.json) | Esophageal carcinoma | [TCGA-ESCA](https://portal.gdc.cancer.gov/projects/TCGA-ESCA) |
| [GBM](GBM.json) | Glioblastoma multiforme | [TCGA-GBM](https://portal.gdc.cancer.gov/projects/TCGA-GBM) |
| [HNSC](HNSC.json) | Head and neck squamous cell carcinoma | [TCGA-HNSC](https://portal.gdc.cancer.gov/projects/TCGA-HNSC) |
| [KICH](KICH.json) | Kidney chromophobe | [TCGA-KICH](https://portal.gdc.cancer.gov/projects/TCGA-KICH) |
| [KIRC](KIRC.json) | Kidney renal clear cell carcinoma | [TCGA-KIRC](https://portal.gdc.cancer.gov/projects/TCGA-KIRC) |
| [KIRP](KIRP.json) | Kidney renal papillary cell carcinoma | [TCGA-KIRP](https://portal.gdc.cancer.gov/projects/TCGA-KIRP) |
| [LAML](LAML.json) | Acute myeloid leukemia | [TCGA-LAML](https://portal.gdc.cancer.gov/projects/TCGA-LAML) |
| [LGG](LGG.json) | Brain lower grade glioma | [TCGA-LGG](https://portal.gdc.cancer.gov/projects/TCGA-LGG) |
| [LIHC](LIHC.json) | Liver hepatocellular carcinoma | [TCGA-LIHC](https://portal.gdc.cancer.gov/projects/TCGA-LIHC) |
| [LUAD](LUAD.json) | Lung adenocarcinoma | [TCGA-LUAD](https://portal.gdc.cancer.gov/projects/TCGA-LUAD) |
| [LUSC](LUSC.json) | Lung squamous cell carcinoma | [TCGA-LUSC](https://portal.gdc.cancer.gov/projects/TCGA-LUSC) |
| [MESO](MESO.json) | Mesothelioma | [TCGA-MESO](https://portal.gdc.cancer.gov/projects/TCGA-MESO) |
| [OV](OV.json) | Ovarian serous cystadenocarcinoma | [TCGA-OV](https://portal.gdc.cancer.gov/projects/TCGA-OV) |
| [PAAD](PAAD.json) | Pancreatic adenocarcinoma | [TCGA-PAAD](https://portal.gdc.cancer.gov/projects/TCGA-PAAD) |
| [PCPG](PCPG.json) | Pheochromocytoma and paraganglioma | [TCGA-PCPG](https://portal.gdc.cancer.gov/projects/TCGA-PCPG) |
| [PRAD](PRAD.json) | Prostate adenocarcinoma | [TCGA-PRAD](https://portal.gdc.cancer.gov/projects/TCGA-PRAD) |
| [READ](READ.json) | Rectal adenocarcinoma | [TCGA-READ](https://portal.gdc.cancer.gov/projects/TCGA-READ) |
| [SARC](SARC.json) | Sarcoma | [TCGA-SARC](https://portal.gdc.cancer.gov/projects/TCGA-SARC) |
| [SKCM](SKCM.json) | Skin cutaneous melanoma | [TCGA-SKCM](https://portal.gdc.cancer.gov/projects/TCGA-SKCM) |
| [STAD](STAD.json) | Stomach adenocarcinoma | [TCGA-STAD](https://portal.gdc.cancer.gov/projects/TCGA-STAD) |
| [TGCT](TGCT.json) | Testicular germ cell tumors | [TCGA-TGCT](https://portal.gdc.cancer.gov/projects/TCGA-TGCT) |
| [THCA](THCA.json) | Thyroid carcinoma | [TCGA-THCA](https://portal.gdc.cancer.gov/projects/TCGA-THCA) |
| [THYM](THYM.json) | Thymoma | [TCGA-THYM](https://portal.gdc.cancer.gov/projects/TCGA-THYM) |
| [UCEC](UCEC.json) | Uterine corpus endometrial carcinoma | [TCGA-UCEC](https://portal.gdc.cancer.gov/projects/TCGA-UCEC) |
| [UCS](UCS.json) | Uterine carcinosarcoma | [TCGA-UCS](https://portal.gdc.cancer.gov/projects/TCGA-UCS) |
| [UVM](UVM.json) | Uveal melanoma | [TCGA-UVM](https://portal.gdc.cancer.gov/projects/TCGA-UVM) |

Project names follow the [GDC abbreviation table](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tcga-study-abbreviations). Review [NCI project descriptions](https://www.cancer.gov/ccg/research/genome-sequencing/tcga/studied-cancers) and provider terms before selecting data.
