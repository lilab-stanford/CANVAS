# CANVAS

<table>
<tr>
<td width="60%" valign="top">

### A cross-modality AI framework for ecological habitat reconstruction from histopathology

**CANVAS** (***C**ellular **A**rchitecture and **N**eighborhood-informed **V**irtual **A**I-driven **S**patial profiling*) is a biologically grounded, cross-modality AI framework that integrates high-dimensional spatial proteomics with routine histopathology to reconstruct tumor ecological habitats from H&E-stained tissue sections. By transferring CODEX-defined cellular neighborhoods (CNs) onto native histology through vision–language foundation modeling, CANVAS enables scalable and interpretable spatial habitat profiling across whole-slide images.
</td>
<td width="60%" align="center" valign="middle">

<img src="https://github.com/lilab-stanford/CANVAS/blob/main/Abstract_figure/CANVAS_image.png">

</td>
</tr>
</table>


### 🔧 Key Modules
#### (1) Cellular neighborhood generation from single-cell spatial proteomics data

CANVAS first constructs CNs from single-cell spatial proteomics data to define biologically interpretable tumor ecological habitats. This module uses cell-level spatial and phenotypic profiles to identify recurrent multicellular neighborhoods based on local microenvironmental composition and spatial organization. This module integrates:

- Prepare cell-level inputs and infer spatial motifs from fixed-radius local neighborhoods using spatial-LDA.
- Cluster spatial motif profiles with K-means to define recurrent CNs.

**Run:**

```bash
python run_spatial_lda_and_cn.py
```

#### (2) CN-to-habitat prediction via a foundation model

CANVAS uses a histopathology foundation-model backbone and supervised training on co-registered CODEX–H&E data to infer CN-defined ecological habitats from H&E image patches. This module integrates:

- Co-register CODEX and H&E images at single-cell resolution and map CODEX-defined cellular neighborhoods onto histology.
- Use cn_assignment to generate habitat labels for training and validation.
- Train a model to predict habitat classes from H&E images based on the co-registered CNs.

**Run:**

```bash
python cn_assignment.py
python habitat_training.py
```

**Output:** Patch-level maps of predicted habitat classes across whole-slide H&E images.

---

### 📦 Installation and Basic Usage

We recommend using `conda` to manage environments for CANVAS.

```bash
# Please install MUSK first (required)
conda create -n canvas_env python=3.8
conda activate canvas_env
pip install -r requirements.txt
```

### Quick Smoke Test
1. Load the model
```python
from Habitat_prediction.api import load_model, predict_folder

model, device = load_model(
    # weights=str(WEIGHTS_PATH),  # provide a trained checkpoint for real inference
    musk_source=MUSK_SOURCE,
    allow_random_head=True,       # smoke-test mode
)
print("Loaded model on:", device)
```
2. Run inference on all images under the folder
```python
from pathlib import Path

df = predict_folder(
    model, device, DEMO_DIR,
    img_size=384, batch_size=64,
)

OUT_DIR = Path("Demo_data"); OUT_DIR.mkdir(exist_ok=True)
out_csv = OUT_DIR / "smoke_test_output.csv"
df.to_csv(out_csv, index=False)
print("Saved")
```

### 📄 Citation

Li Y. et al. Cellular Architecture and Neighborhood-informed Virtual Spatial Tumor Profiling from Histopathology. (2026).

---

### License
This code is released under the CC-BY-NC-ND 4.0 license for non-commercial academic research only. Commercial use or monetization of CANVAS or any derivative models, outputs, or datasets is prohibited without prior approval.
